// SPDX-License-Identifier: AGPL-3.0-or-later
//! Walls that take the friction of the law of the wall (`solver/wall_law.rs`) on the GPU: before each step a few passes write
//! the velocities of the links to them, and one after it gives the fluid what it gets along them (`wall_law.wgsl`).

use super::carried::Pass;
use super::{entry, lattice_header, storage, RING};
use crate::geometry::{Grid, V3};
use crate::solver::surface::{SurfLink, NO_SECOND};
use crate::solver::wall_law::{taken, Part};
use crate::solver::{Solver, FLUID};
use std::sync::mpsc;
use wgpu::util::DeviceExt;

/// Cells a workgroup of `wall_law.wgsl` takes.
const CELLS: u32 = 64;

/// Those before the step, in their order.
pub(super) const PASSES: [&str; 5] = ["look", "push", "level", "follow", "slide"];
/// The one after it.
pub(super) const GIVE: &str = "give";
/// Numbers per cell of what they work on (`Now` in `wall_law.wgsl`), and where in them the speed along the wall is, how much the
/// law counts, the friction velocity, and what the wall slides with.
pub(super) const NOW: usize = 21;
const SPEED: usize = 13;
pub(super) const SHARE: usize = 16;
pub(super) const FRICTION: usize = 17;
const SLIDES: usize = 18;
/// Numbers per cell of the momentum its fluid got: three sums over the steps of a chunk, and their Kahan compensations.
const GIVEN: usize = 6;

/// The passes that let the walls of one grid slide.
pub(crate) struct LawGpu {
    pipes: Vec<wgpu::ComputePipeline>,
    /// [current population buffer]
    bg: [wgpu::BindGroup; 2],
    /// the one after the step, with the populations that it leaves
    give: wgpu::ComputePipeline,
    bg_give: [wgpu::BindGroup; 2],
    groups: (u32, u32),
    /// Their uniform block, the cells and the openings between those.
    tables: [wgpu::Buffer; 3],
    /// What they work on. The speeds along the walls stay there from step to step.
    pub now: wgpu::Buffer,
    /// What the fluid got in the chunk under way and in those before it that it goes on from ([`crate::sim::Sim::submit_picking`]),
    /// and what the walls take of that on the measured bodies.
    given: wgpu::Buffer,
    staging: Vec<wgpu::Buffer>,
    mapped: Vec<Option<mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>>>,
    parts: Vec<Part>,
    /// Named surfaces, the grid, and the point the moments are about, in cells.
    rows: usize,
    grid: Grid,
    mr: V3,
}

/// How much of their speed the walls have in the step being taken, of a start-up ramp of `steps`: `ramp_now` of `lbm.wgsl`,
/// for shaders that have the steps before it in `clock`.
fn ramp(steps: usize) -> String {
    format!(
        "const RAMP: u32 = {steps}u;\nfn ramp_now() -> f32 {{\n    if (RAMP == 0u) {{ return 1.0; }}\n    \
         let s = sin(1.5707964 * min(f32(clock[0] + 1u) / f32(RAMP), 1.0));\n    return s * s;\n}}\n\n"
    )
}

/// The kernels of those passes for the walls of `cpu`.
pub(super) fn source(cpu: &Solver, soa: bool) -> String {
    lattice_header(cpu, soa) + &ramp(cpu.ramp_steps) + include_str!("../wall_law.wgsl")
}

/// The same with the one that takes along what the fluid carries.
pub(super) fn carrying(cpu: &Solver, soa: bool) -> String {
    source(cpu, soa) + &format!("\nconst THINGS: u32 = {}u;\n\n", cpu.cargo.what.len().max(1)) + include_str!("../carried_walls.wgsl")
}

/// What the motion of a wall adds to a link in the kernel of the forces per surface (`surface.wgsl`), of a run whose walls
/// have other velocities in every step (`Some`, with the steps of its start-up ramp); in any other `gpu.rs` adds it to the
/// sums.
pub(super) fn surface_source(changes: Option<usize>) -> String {
    match changes {
        Some(steps) => ramp(steps) + include_str!("../surface_walls.wgsl"),
        None => "fn from_wall(k: u32) -> f32 { return 0.0; }\n\n".into(),
    }
}

/// What the kernels that couple two grid levels read of what the sides of the domain slide with, where they take the friction
/// of the law, and the same without it.
pub(super) fn refine_source(law: bool) -> &'static str {
    if law {
        concat!(include_str!("../refine_walls.wgsl"), "\n")
    } else {
        "const SAID: u32 = 16u;\n\
         fn parent_slide(idx: u32) -> vec3<real> { return vec3<real>(0.0); }\n\
         fn child_slide(idx: u32) -> vec3<real> { return vec3<real>(0.0); }\n\n"
    }
}

/// How the walls' part of a link follows from its velocity in `uv`: where that is, and what each component of it adds.
pub(super) fn gains(cpu: &Solver, links: &[SurfLink]) -> Vec<[u32; 4]> {
    let gain = |l: &SurfLink| {
        let i = cpu.lat.opp[l.d as usize];
        let row = cpu.bnd[l.cell as usize];
        if row == u32::MAX {
            return [0; 4];
        }
        let w = 6.0 * cpu.lat.w64[i] * if l.q < 0.5 { 1.0 } else { 0.5 / f64::from(l.q) };
        let [x, y, z] = cpu.lat.c[i].map(|c| ((f64::from(c) * w) as f32).to_bits());
        [(row * cpu.lat.q as u32 + i as u32) * 3, x, y, z]
    };
    links.iter().map(gain).collect()
}

impl LawGpu {
    /// That of `cpu`, whose links have their velocities in the buffer `uv`: None where no wall takes the friction of the law.
    /// `f` are the two population buffers, and `clock` counts the steps of the start-up ramp.
    pub fn new(device: &wgpu::Device, cpu: &Solver, soa: bool, f: &[wgpu::Buffer; 2], uv: &wgpu::Buffer, clock: &wgpu::Buffer) -> Option<LawGpu> {
        let law = &cpu.law;
        if law.cells.is_empty() {
            return None;
        }
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("wall_law.wgsl"), source: wgpu::ShaderSource::Wgsl(source(cpu, soa).into()) });
        let binding = |(binding, ty): (usize, wgpu::BufferBindingType)| wgpu::BindGroupLayoutEntry {
            binding: binding as u32,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let [reads, writes] = [true, false].map(|read_only| wgpu::BufferBindingType::Storage { read_only });
        let entries: Vec<_> = [wgpu::BufferBindingType::Uniform, reads, reads, reads, writes, reads, reads, writes].into_iter().enumerate().map(binding).collect();
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("wall law"), entries: &entries });
        let whole = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("wall law"), bind_group_layouts: &[Some(&layout)], immediate_size: 0 });
        let pipe = |name: &str, layout: Option<&wgpu::PipelineLayout>| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("wall law"),
                layout,
                module: &module,
                entry_point: Some(name),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let pipes = PASSES.iter().map(|name| pipe(name, Some(&whole))).collect();
        let give = pipe(GIVE, None);
        let most = device.limits().max_compute_workgroups_per_dimension;
        let n = (law.cells.len() as u32).div_ceil(CELLS);
        let groups = (n.min(most), n.div_ceil(most));
        let head = [law.cells.len() as u32, groups.0, cpu.grid.n() as u32, u32::from(cpu.relax.inc), (cpu.nu as f32).to_bits(), law.levels.to_bits(), 0, 0];
        let head = device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("wall law"), contents: bytemuck::cast_slice(&head), usage: wgpu::BufferUsages::UNIFORM });
        let link = |(l, own): (&SurfLink, &[f32; 3])| {
            let second = if l.k2 == NO_SECOND { u32::MAX } else { u32::from(l.k2) };
            [u32::from(l.d), l.other, second, l.q.to_bits(), own[0].to_bits(), own[1].to_bits(), own[2].to_bits()]
        };
        let links: Vec<[u32; 7]> = law.links.iter().zip(&law.own).map(link).collect();
        let none = wgpu::BufferUsages::empty();
        let cells = storage(device, "cells beside walls", bytemuck::cast_slice(&law.cells), none);
        let links = storage(device, "links to walls", bytemuck::cast_slice(&links), none);
        let near = storage(device, "openings between cells beside walls", bytemuck::cast_slice(&law.near), none);
        let mut start = vec![0f32; NOW * law.cells.len()];
        for ((at, c), speed) in start.chunks_exact_mut(NOW).zip(&law.cells).zip(&law.speeds) {
            at[SPEED..SPEED + 3].copy_from_slice(speed);
            at[SLIDES..SLIDES + 3].copy_from_slice(&cpu.uv[c.row as usize][0]);
        }
        let now = storage(device, "flow beside walls", bytemuck::cast_slice(&start), none);
        let bg = [0usize, 1].map(|c| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("wall law"),
                layout: &layout,
                entries: &[entry(0, &head), entry(1, &f[c]), entry(2, &cells), entry(3, &links), entry(4, uv), entry(5, clock), entry(6, &near), entry(7, &now)],
            })
        });
        let bytes = (4 * GIVEN * law.cells.len()) as u64;
        let buffer = |label, usage| device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: bytes, usage, mapped_at_creation: false });
        let given = buffer("what the fluid beside walls got", wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST);
        let bg_give = [1usize, 0].map(|c| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("wall law"),
                layout: &give.get_bind_group_layout(0),
                entries: &[entry(0, &head), entry(2, &cells), entry(7, &now), entry(8, &f[c]), entry(9, &given)],
            })
        });
        // (a cell the step skips, in the ghost layer of a refined level, exchanges nothing)
        let parts: Vec<Part> = law.parts.iter().filter(|p| cpu.flags[p.cell as usize] == FLUID).copied().collect();
        let slots = if parts.is_empty() { 0 } else { RING };
        let staging = (0..slots).map(|_| buffer("read-back of what the fluid beside walls got", wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST)).collect();
        let mapped = (0..slots).map(|_| None).collect();
        Some(LawGpu { pipes, bg, give, bg_give, groups, tables: [head, cells, near], now, given, staging, mapped, parts, rows: cpu.surf.groups(), grid: cpu.grid, mr: cpu.moment_ref_cells() })
    }

    /// Let the walls slide as they must in the step that `pass` takes after this from the populations in the buffer `cur`.
    pub fn encode(&self, pass: &mut wgpu::ComputePass, cur: usize) {
        pass.set_bind_group(0, &self.bg[cur], &[]);
        for pipe in &self.pipes {
            pass.set_pipeline(pipe);
            pass.dispatch_workgroups(self.groups.0, self.groups.1, 1);
        }
    }

    /// Give the fluid beside the walls what it gets along them, after that step from the populations in the buffer `cur`.
    pub fn give(&self, pass: &mut wgpu::ComputePass, cur: usize) {
        pass.set_pipeline(&self.give);
        pass.set_bind_group(0, &self.bg_give[cur], &[]);
        pass.dispatch_workgroups(self.groups.0, self.groups.1, 1);
    }

    /// After the step: take along what the fluid carries through the openings between the cells beside the walls. `f` are the
    /// population buffers of `cpu`, and `amounts` have how much there is of each thing.
    pub fn brings(&self, device: &wgpu::Device, cpu: &Solver, soa: bool, f: &[wgpu::Buffer; 2], amounts: &[wgpu::Buffer; 2]) -> Pass {
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("carried_walls.wgsl"), source: wgpu::ShaderSource::Wgsl(carrying(cpu, soa).into()) });
        let [head, cells, near] = &self.tables;
        Pass::new(device, &module, "bring", self.groups, |c| {
            vec![entry(0, head), entry(2, cells), entry(6, near), entry(7, &self.now), entry(8, &f[1 - c]), entry(10, &amounts[c]), entry(11, &amounts[1 - c])]
        })
    }

    /// At the end of a chunk: copy what the fluid got in it to the read-back buffer of its `slot` and, after a `whole` one,
    /// start again, as the sums of what goes through the links do.
    pub fn encode_copy(&self, encoder: &mut wgpu::CommandEncoder, slot: usize, whole: bool) {
        if let Some(to) = self.staging.get(slot) {
            encoder.copy_buffer_to_buffer(&self.given, 0, to, 0, to.size());
            if whole {
                encoder.clear_buffer(&self.given, 0, None);
            }
        }
    }

    /// After the chunk was submitted: ask for that.
    pub fn map(&mut self, slot: usize) {
        if let Some(buffer) = self.staging.get(slot) {
            let (tx, rx) = mpsc::channel();
            buffer.slice(..).map_async(wgpu::MapMode::Read, move |r| {
                let _ = tx.send(r);
            });
            self.mapped[slot] = Some(rx);
        }
    }

    /// What the walls took for that in the chunk in `slot`, once its submission was waited for: a row for each named surface,
    /// and the last for the measured bodies as a whole ([`taken`]). None where nothing is measured.
    pub fn read(&mut self, slot: usize) -> Option<Vec<[f64; 6]>> {
        let rx = self.mapped.get_mut(slot)?.take()?;
        rx.recv().expect("map callback").expect("map failed");
        let rows = {
            let view = self.staging[slot].slice(..).get_mapped_range().expect("mapped range");
            let v: &[f32] = bytemuck::cast_slice(&view);
            let gets = |k: usize| [0, 1, 2].map(|a| f64::from(v[GIVEN * k + a]) - f64::from(v[GIVEN * k + 3 + a]));
            taken(self.parts.iter(), self.rows, &self.grid, self.mr, gets)
        };
        self.staging[slot].unmap();
        Some(rows)
    }

    /// Bring what the walls go on with from step to step into `cpu`, from what was read back of `now`: the speeds along them
    /// ([`crate::solver::wall_law::WallLaw::speeds`]), and what they slide with, which counts for the shear beside them.
    pub fn bring_back(now: &[f32], cpu: &mut Solver) {
        let three = |at: &[f32], k: usize| [at[k], at[k + 1], at[k + 2]];
        for ((at, c), speed) in now.chunks_exact(NOW).zip(&cpu.law.cells).zip(&mut cpu.law.speeds) {
            *speed = three(at, SPEED);
            cpu.uv[c.row as usize][0] = three(at, SLIDES);
        }
    }
}
