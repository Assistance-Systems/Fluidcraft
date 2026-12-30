// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow over time ([`crate::solver::means`]) on the graphics card: at each look one pass over the cells of a grid, right after the step
//! that it looks at (`means.wgsl`).

use super::carried::{over, Pass};
use super::zones::ZoneGpu;
use super::{entry, enough_buffers, from_soa, shader_source, storage, to_soa};
use crate::solver::means::Means;
use crate::solver::{Looks, Solver};
use wgpu::{Buffer, BufferUsages};

/// Storage buffers that a look binds in fluid with zones that carries something, the most there are.
const LOOK_BUFFERS: u32 = 7;

/// The means of the cells of one grid on the card.
pub(crate) struct MeansGpu {
    /// Adds the look to those there have been.
    count: Pass,
    look: Pass,
    /// Copies what some cells have.
    tell: wgpu::ComputePipeline,
    params: Buffer,
    /// How many looks there have been.
    looks: Buffer,
    /// [`Means::sums`], one part of all cells after the other.
    sums: Buffer,
    /// How many looks there are when all that is queued is done, after which step the first was, and when there are more.
    so_far: Means,
}

/// The kernels of `cpu`'s grid.
pub(super) fn source(cpu: &Solver, soa: bool) -> String {
    let things = cpu.cargo.what.len();
    let carries = if things > 0 {
        "@group(0) @binding(31) var<storage, read> now: array<real>;\n\
         fn carries(cell: u32, k: u32) -> real {\n    if (SOA) { return now[k * P.n + cell]; }\n    return now[cell * THINGS + k];\n}\n"
    } else {
        "fn carries(cell: u32, k: u32) -> real { return 0.0; }\n"
    };
    shader_source(cpu, soa) + &format!("\nconst THINGS: u32 = {things}u;\n{carries}\n") + include_str!("../means.wgsl")
}

impl MeansGpu {
    /// Those of `cpu`, as far as it has them: None where it keeps none. `params`, `flags` and the populations `f` are those of the grid,
    /// `amounts` what its fluid carries, and `groups` the workgroups over its cells.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn new(
        device: &wgpu::Device,
        limits: &wgpu::Limits,
        cpu: &Solver,
        soa: bool,
        [params, flags]: [&Buffer; 2],
        f: &[Buffer; 2],
        zones: Option<&ZoneGpu>,
        amounts: Option<&[Buffer; 2]>,
        groups: (u32, u32),
    ) -> Result<Option<MeansGpu>, String> {
        let m = &cpu.means;
        if m.sums.is_empty() {
            return Ok(None);
        }
        enough_buffers(limits, LOOK_BUFFERS, "the mean of the flow")?;
        let (bytes, most) = (4 * m.sums.len() as u64, limits.max_storage_buffer_binding_size.min(limits.max_buffer_size));
        if bytes > most {
            return Err(format!("the mean of the flow needs {} MB, the adapter allows {} MB: turn the time statistics off, or run on the CPU", bytes >> 20, most >> 20));
        }
        let usage = BufferUsages::STORAGE | BufferUsages::COPY_SRC | BufferUsages::COPY_DST;
        let sums = if m.looks > 0 {
            storage(device, "mean of the flow", bytemuck::cast_slice(&to_soa(&m.sums, cpu.grid.n(), m.each)), BufferUsages::empty())
        } else {
            // (a new buffer holds zeros)
            device.create_buffer(&wgpu::BufferDescriptor { label: Some("mean of the flow"), size: bytes, usage, mapped_at_creation: false })
        };
        let looks = storage(device, "looks at the flow", bytemuck::cast_slice(&[m.looks as u32, 0, 0, 0]), BufferUsages::empty());
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("means.wgsl"), source: wgpu::ShaderSource::Wgsl(source(cpu, soa).into()) });
        let count = Pass::new(device, &module, "count", (1, 1), |_| vec![entry(51, &looks)]);
        let look = Pass::new(device, &module, "look", groups, |cur| {
            let mut e = vec![entry(0, params), entry(1, &f[cur]), entry(3, flags), entry(50, &sums), entry(51, &looks)];
            e.extend(zones.iter().flat_map(|z| z.tables(14)));
            e.extend(amounts.filter(|_| !cpu.cargo.what.is_empty()).map(|a| entry(31, &a[cur])));
            e
        });
        let tell = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("tell of the mean"),
            layout: None,
            module: &module,
            entry_point: Some("tell"),
            compilation_options: Default::default(),
            cache: None,
        });
        let so_far = Means { when: m.when, looks: m.looks, since: m.since, told: m.told, each: m.each, sums: vec![] };
        Ok(Some(MeansGpu { count, look, tell, params: params.clone(), looks, sums, so_far }))
    }

    /// When there is a look at the flow.
    pub fn when(&self) -> Looks {
        self.so_far.when
    }

    /// How many looks there have been when all that is queued is done.
    pub fn looks(&self) -> u64 {
        self.so_far.looks
    }

    /// The first look comes after the step `from`.
    pub fn look_from(&mut self, from: usize) {
        self.so_far.when.from = from;
    }

    /// Whether the cells that a chunk brings back have theirs with them.
    pub fn tell(&mut self, told: bool) {
        self.so_far.told = told;
    }

    /// The bytes that [`MeansGpu::encode_tell`] takes for so many cells.
    pub fn telling(&self, cells: usize) -> u64 {
        if self.so_far.told { 4 * (cells * self.so_far.each + 1) as u64 } else { 0 }
    }

    /// Copy what `cells` have to `out` from `at` on, all numbers of one after the other, and then the bits of how many looks are in them.
    pub fn encode_tell(&self, device: &wgpu::Device, encoder: &mut wgpu::CommandEncoder, cells: (&Buffer, usize), (out, at): (&Buffer, u64)) {
        let Some(bytes) = self.telling(cells.1).checked_sub(4) else { return };
        let told = device.create_buffer(&wgpu::BufferDescriptor { label: Some("told of the mean"), size: bytes, usage: BufferUsages::STORAGE | BufferUsages::COPY_SRC, mapped_at_creation: false });
        let bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("tell of the mean"),
            layout: &self.tell.get_bind_group_layout(0),
            entries: &[entry(0, &self.params), entry(50, &self.sums), entry(52, cells.0), entry(53, &told)],
        });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("tell of the mean"), timestamp_writes: None });
            pass.set_pipeline(&self.tell);
            pass.set_bind_group(0, &bg, &[]);
            let (x, y) = over(cells.1);
            pass.dispatch_workgroups(x, y, 1);
        }
        encoder.copy_buffer_to_buffer(&told, 0, out, at, bytes);
        encoder.copy_buffer_to_buffer(&self.looks, 0, out, at + bytes, 4);
    }

    /// Look at the flow as it is after the step `step`, whose populations are in the buffer `cur`.
    pub fn encode(&mut self, encoder: &mut wgpu::CommandEncoder, cur: usize, step: usize) {
        self.so_far.counted(step);
        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("look at the flow"), timestamp_writes: None });
        self.count.encode(&mut pass, cur);
        self.look.encode(&mut pass, cur);
    }

    /// The means as they are on the card, with `read` for the bytes of a buffer, to those of `cpu`.
    pub fn download(&self, cpu: &mut Solver, read: impl Fn(&Buffer, u64) -> Vec<u8>) {
        let m = &mut cpu.means;
        (m.looks, m.since) = (self.so_far.looks, self.so_far.since);
        if m.looks > 0 {
            let raw = read(&self.sums, 4 * m.sums.len() as u64);
            from_soa(bytemuck::cast_slice(&raw), &mut m.sums, cpu.grid.n(), m.each);
        }
    }
}
