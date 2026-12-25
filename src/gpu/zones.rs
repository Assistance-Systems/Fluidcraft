// SPDX-License-Identifier: AGPL-3.0-or-later
//! The volumes in which something acts on the fluid (`solver/zones.rs`) on the GPU: the tables the step reads
//! (`zones.wgsl`, `law.wgsl`) and the pass that sums up what each zone does to the flow.

use super::{entry, storage, RING, WG};
use crate::solver::{Solver, ZoneLoad};
use std::sync::mpsc;

/// Storage buffers the step binds where something acts on the fluid.
const STEP_BUFFERS: u32 = 11;

pub(crate) struct ZoneGpu {
    /// Per cell the place of its law, and the laws.
    of: wgpu::Buffer,
    laws: wgpu::Buffer,
    sums_pipe: wgpu::ComputePipeline,
    /// [current population buffer]
    bg: [wgpu::BindGroup; 2],
    sums: wgpu::Buffer,
    /// read-back buffers, one per slot of the ring
    staging: Vec<wgpu::Buffer>,
    /// per slot: the map request of a chunk not yet read
    mapped: Vec<Option<mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>>>,
    parts: Vec<Part>,
}

/// How one zone is summed up.
struct Part {
    /// The workgroups over its cells, and those over its surface after them.
    cells: usize,
    openings: usize,
    /// The fluid's volume in it, cells.
    volume: f64,
}

/// Marks the cell of a piece of a zone's surface (`zones.wgsl`).
const PIECE: u32 = 1 << 31;

/// What the zone shaders add to the kernel of a run in which something acts on the fluid, and the functions
/// that do nothing in their place in any other.
pub(super) fn step_source(zones: bool) -> &'static str {
    if zones {
        concat!(include_str!("../law.wgsl"), "\n", include_str!("../zones.wgsl"), "\n")
    } else {
        "fn leaving(idx: u32, v: vec3<real>) -> vec3<real> { return v; }\n\
         fn shown(idx: u32, v: vec3<real>) -> vec3<real> { return v; }\n\
         fn accelerate(g: ptr<function, array<real, Q>>, idx: u32) {}\n\n"
    }
}

/// The same for the kernels that couple two grid levels.
pub(super) fn refine_source(zones: bool) -> &'static str {
    if zones {
        concat!(include_str!("../law.wgsl"), "\n", include_str!("../refine_zones.wgsl"), "\n")
    } else {
        "fn parent_shown(idx: u32, v: vec3<real>) -> vec3<real> { return v; }\n\
         fn child_shown(idx: u32, v: vec3<real>) -> vec3<real> { return v; }\n\
         fn parent_after(idx: u32, u: vec3<real>) -> vec3<real> { return u; }\n\
         fn child_after(idx: u32, u: vec3<real>) -> vec3<real> { return u; }\n\n"
    }
}

impl ZoneGpu {
    /// Upload what `cpu`'s zones do and set up their sums over the cells `counted` says yes to. `f` are the two
    /// population buffers. `None` without zones.
    pub(super) fn new(
        device: &wgpu::Device,
        limits: &wgpu::Limits,
        module: &wgpu::ShaderModule,
        cpu: &Solver,
        params: &wgpu::Buffer,
        f: &[wgpu::Buffer; 2],
        counted: &dyn Fn(usize) -> bool,
    ) -> Result<Option<ZoneGpu>, String> {
        let t = &cpu.zones;
        if t.of.is_empty() {
            return Ok(None);
        }
        if limits.max_storage_buffers_per_shader_stage < STEP_BUFFERS {
            return Err(format!(
                "zones that act on the fluid need {STEP_BUFFERS} storage buffers in a shader, the adapter allows {}: run on the CPU",
                limits.max_storage_buffers_per_shader_stage
            ));
        }
        // each zone's cells and the pieces of its surface, each filled up to whole workgroups
        let mut list: Vec<[u32; 4]> = vec![];
        let fill = |list: &mut Vec<[u32; 4]>| {
            list.resize(list.len().next_multiple_of(WG as usize), [0; 4]);
            list.len() / WG as usize
        };
        let mut parts = vec![];
        for (cells, openings) in t.cells.iter().zip(&t.openings) {
            let first = fill(&mut list);
            let mut volume = 0.0;
            for c in cells.iter().filter(|c| counted(c.cell as usize)) {
                list.push([c.cell, c.law, c.share.to_bits(), 0]);
                volume += c.share as f64;
            }
            let middle = fill(&mut list);
            list.extend(openings.iter().filter(|o| counted(o.cell as usize)).map(|o| [o.cell | PIECE, o.area[0].to_bits(), o.area[1].to_bits(), o.area[2].to_bits()]));
            let last = fill(&mut list);
            parts.push(Part { cells: middle - first, openings: last - middle, volume });
        }
        let cap = limits.max_storage_buffer_binding_size.min(limits.max_buffer_size);
        let bytes = 16 * list.len() as u64;
        if bytes > cap {
            return Err(format!("the cells of the zones need {} MB, adapter allows {} MB", bytes >> 20, cap >> 20));
        }
        let none = wgpu::BufferUsages::empty();
        let of = storage(device, "zone laws of the cells", bytemuck::cast_slice(&t.of), none);
        // at least one law, so the binding holds a whole one
        let laws = if t.laws.is_empty() { vec![0u8; 64] } else { bytemuck::cast_slice(&t.laws).to_vec() };
        let laws = storage(device, "zone laws", &laws, none);
        let cells = storage(device, "zone cells", bytemuck::cast_slice(&list), none);
        let size = 32 * (list.len() as u64 / WG as u64).max(1);
        let buffer = |label: &str, usage: wgpu::BufferUsages| device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage, mapped_at_creation: false });
        let sums = buffer("zone sums", wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
        let staging = (0..RING).map(|_| buffer("zone read-back", wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST)).collect();
        let sums_pipe = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("zone_sums"),
            layout: None,
            module,
            entry_point: Some("zone_sums"),
            compilation_options: Default::default(),
            cache: None,
        });
        let bg = [0usize, 1].map(|c| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("zones"),
                layout: &sums_pipe.get_bind_group_layout(0),
                entries: &[entry(0, params), entry(1, &f[c]), entry(14, &of), entry(15, &laws), entry(16, &cells), entry(17, &sums)],
            })
        });
        Ok(Some(ZoneGpu { of, laws, sums_pipe, bg, sums, staging, mapped: (0..RING).map(|_| None).collect(), parts }))
    }

    /// What a kernel reads to know what acts in a cell, as its bindings `first` and `first` + 1.
    pub(crate) fn tables(&self, first: u32) -> [wgpu::BindGroupEntry<'_>; 2] {
        [entry(first, &self.of), entry(first + 1, &self.laws)]
    }

    /// Take over the laws of `cpu`'s zones after their disks' loads changed: steps submitted from now on read
    /// them.
    pub(crate) fn set_laws(&self, queue: &wgpu::Queue, cpu: &Solver) {
        if !cpu.zones.laws.is_empty() {
            queue.write_buffer(&self.laws, 0, bytemuck::cast_slice(&cpu.zones.laws));
        }
    }

    /// At the end of a chunk: sum up what each zone does to the flow in the populations of buffer `cur`, and copy
    /// the sums to the read-back buffer of the chunk's `slot`.
    pub(crate) fn encode(&self, encoder: &mut wgpu::CommandEncoder, cur: usize, slot: usize) {
        let groups: usize = self.parts.iter().map(|p| p.cells + p.openings).sum();
        if groups == 0 {
            return;
        }
        let groups = groups as u32;
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("zones"), timestamp_writes: None });
            pass.set_pipeline(&self.sums_pipe);
            pass.set_bind_group(0, &self.bg[cur], &[]);
            pass.dispatch_workgroups(groups.min(65535), groups.div_ceil(65535), 1);
        }
        encoder.copy_buffer_to_buffer(&self.sums, 0, &self.staging[slot], 0, 32 * groups as u64);
    }

    /// After the chunk was submitted: ask for its sums in `slot`.
    pub(crate) fn map(&mut self, slot: usize) {
        let (tx, rx) = mpsc::channel();
        self.staging[slot].slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        self.mapped[slot] = Some(rx);
    }

    /// What each zone did to the flow at the end of the chunk in `slot`, once its submission was waited for.
    pub(crate) fn read(&mut self, slot: usize) -> Vec<ZoneLoad> {
        let Some(rx) = self.mapped[slot].take() else { return vec![] };
        rx.recv().expect("map callback").expect("map failed");
        let mut out = vec![];
        {
            let view = self.staging[slot].slice(..).get_mapped_range().expect("mapped range");
            let mut rows = bytemuck::cast_slice::<u8, [f32; 8]>(&view).iter();
            for p in &self.parts {
                let mut l = ZoneLoad { volume: p.volume, ..Default::default() };
                for r in rows.by_ref().take(p.cells) {
                    for a in 0..3 {
                        l.force[a] += r[a] as f64;
                        l.velocity[a] += r[4 + a] as f64;
                    }
                    l.power += r[3] as f64;
                    l.speed += r[7] as f64;
                }
                l.inflow = rows.by_ref().take(p.openings).map(|r| r[0] as f64).sum();
                out.push(l);
            }
        }
        self.staging[slot].unmap();
        out
    }
}
