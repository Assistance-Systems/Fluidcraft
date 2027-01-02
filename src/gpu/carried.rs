// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the fluid carries (`solver/carried.rs`) on the GPU: after each step a few passes take it along with the populations that
//! streamed in it (`carried.wgsl`), and the grids of a refined run pass it on to each other (`carried_levels.wgsl`). And the mouths
//! in walls that draw fluid in (`solver/walls.rs`).

use super::{downloaded, entry, shader_source, storage, uploaded, wall_law, LawGpu, ZoneGpu};
use crate::refine::Level;
use crate::solver::carried::{Carried, Source, Toll, LIGHTEST, NONE, SIEVE, TRACE};
use crate::solver::{Pops, Solver};
use std::collections::BTreeMap;
use wgpu::util::DeviceExt;
use wgpu::{BindGroupEntry, Buffer, BufferUsages};

/// The solver's own buffers that the passes here take, and the workgroups of a pass over every cell.
#[derive(Clone)]
pub(super) struct Of {
    pub params: Buffer,
    pub f: [Buffer; 2],
    pub flags: Buffer,
    pub bnd: Buffer,
    pub uv: Buffer,
    pub eddies: Buffer,
    pub pres: Buffer,
    pub clock: Buffer,
    pub groups: (u32, u32),
}

/// A pass, with what it reads and writes in a step from each of the two population buffers.
pub(crate) struct Pass {
    pipe: wgpu::ComputePipeline,
    bg: [wgpu::BindGroup; 2],
    groups: (u32, u32),
}

/// The workgroups of a pass over a list of `n` (`number` in `carried.wgsl`).
pub(super) fn over(n: usize) -> (u32, u32) {
    let groups = (n as u32).div_ceil(64);
    (groups.min(65535), groups.div_ceil(65535))
}

impl Pass {
    /// That of the entry point `name`, whose buffers are `of(cur)` where the populations are in the buffer `cur`.
    pub(super) fn new<'b>(device: &wgpu::Device, module: &wgpu::ShaderModule, name: &str, groups: (u32, u32), of: impl Fn(usize) -> Vec<BindGroupEntry<'b>>) -> Pass {
        let pipe = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some(name),
            layout: None,
            module,
            entry_point: Some(name),
            compilation_options: Default::default(),
            cache: None,
        });
        let bg = [0, 1].map(|cur| device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some(name), layout: &pipe.get_bind_group_layout(0), entries: &of(cur) }));
        Pass { pipe, bg, groups }
    }

    pub fn encode(&self, pass: &mut wgpu::ComputePass, cur: usize) {
        pass.set_pipeline(&self.pipe);
        pass.set_bind_group(0, &self.bg[cur], &[]);
        pass.dispatch_workgroups(self.groups.0, self.groups.1, 1);
    }
}

/// `values` as the shader's `real`.
fn reals(values: impl Iterator<Item = f64>, double: bool) -> Vec<u8> {
    if double { values.flat_map(f64::to_le_bytes).collect() } else { values.flat_map(|v| (v as f32).to_le_bytes()).collect() }
}

/// So many of them that are 0.
fn zeros(n: usize, double: bool) -> Vec<u8> {
    vec![0; n * if double { 8 } else { 4 }]
}

/// The kernels for what the fluid of `cpu` carries.
pub(super) fn source(cpu: &Solver, soa: bool) -> String {
    let (things, sources, nu, weighed) = (cpu.cargo.what.len().max(1), cpu.cargo.sources.len(), cpu.nu as f32, cpu.cargo.weighs());
    let own = format!(
        "\nconst THINGS: u32 = {things}u;\nconst SOURCES: u32 = {sources}u;\nconst NU: f32 = {nu:?};\nconst TRACE: f32 = {TRACE:?};\nconst SHARE: u32 = {}u;\nconst FRICTION: u32 = {}u;\nconst WEIGHED: bool = {weighed};\nconst LIGHTEST: f32 = {LIGHTEST:?};\nconst SIEVE: f32 = {SIEVE:?};\n\n",
        wall_law::SHARE,
        wall_law::FRICTION
    );
    shader_source(cpu, soa) + &own + include_str!("../carried.wgsl") + "\n" + include_str!("../carried_levels.wgsl")
}

fn module(device: &wgpu::Device, cpu: &Solver, soa: bool) -> wgpu::ShaderModule {
    device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("carried.wgsl"), source: wgpu::ShaderSource::Wgsl(source(cpu, soa).into()) })
}

/// Before a step from the populations in a buffer: the mouths that draw take out what goes with the pressure before them. None
/// where none draws.
pub(super) fn draws(device: &wgpu::Device, cpu: &Solver, soa: bool, of: &Of) -> Option<Pass> {
    if cpu.drawn.is_empty() {
        return None;
    }
    let drawn = storage(device, "links of mouths that draw", bytemuck::cast_slice(&cpu.drawn), BufferUsages::empty());
    let module = module(device, cpu, soa);
    Some(Pass::new(device, &module, "draw", over(cpu.drawn.len()), |cur| vec![entry(0, &of.params), entry(1, &of.f[cur]), entry(41, &drawn), entry(42, &of.uv)]))
}

/// Storage buffers that the pass `carry` binds, the most of those in one grid.
pub(super) const STEP_BUFFERS: u32 = 10;

/// The passes that take along what the fluid of one grid carries.
pub(crate) struct CarriedGpu {
    module: wgpu::ShaderModule,
    /// How much there is of each thing in each cell: before a step in the one with the number of the populations it begins from,
    /// and after it in the other.
    pub amounts: [Buffer; 2],
    stirs: Buffer,
    things: Buffer,
    /// How much of the step each source is on for, there and as it was last put there.
    on_for: Buffer,
    on: Vec<f32>,
    sources: Vec<Source>,
    passes: Vec<Pass>,
    /// What goes over the edge of the box in this grid, and over that of the one that it fills in a coarser grid.
    tolls: [Option<Pass>; 2],
    /// Those after it: what the sources give, what goes through the walls and the sides, and what it does to the fluid.
    then: Vec<Pass>,
    /// Things for each cell.
    n: usize,
    soa: bool,
    tell: wgpu::ComputePipeline,
    of: Of,
}

impl CarriedGpu {
    /// Those of `cpu`: None where its fluid carries nothing.
    pub(super) fn new(device: &wgpu::Device, cpu: &Solver, soa: bool, of: Of, zones: Option<&ZoneGpu>, law: Option<&LawGpu>) -> Option<CarriedGpu> {
        let cargo = &cpu.cargo;
        let now = cargo.now.as_ref()?;
        let n = cargo.what.len().max(1);
        let double = matches!(now, Pops::Double(_));
        let module = module(device, cpu, soa);
        let none = BufferUsages::empty();
        let cells = cpu.grid.n();
        let weighed = cargo.weighs();
        let start = if cargo.what.is_empty() { zeros(cells, double) } else { uploaded(now, cells, n, soa) };
        let amounts = [0, 1].map(|_| storage(device, "what the fluid carries", &start, none));
        let stirs = storage(device, "eddies and speeds", &zeros(if weighed { 10 } else { 2 } * cells, double), none);
        // (a shader need not know what has no end)
        let ends = |w: &Carried| w.range.map(|v| v.clamp(-1e30, 1e30));
        let rates = cargo.what.iter().flat_map(|w| [w.still, 1.0 / w.schmidt, w.level, w.lifts[0], w.lifts[1], w.lifts[2], ends(w)[0], ends(w)[1], w.lighter]);
        let things = storage(device, "things carried", &reals(rates.chain(std::iter::repeat_n(0.0, 9 * (n - cargo.what.len()))), double), none);
        let on = vec![0.0; cargo.sources.len()];
        let on_for = storage(device, "sources on", bytemuck::cast_slice(&on), none);

        // what each cell has of the sources and of the mouths, whose numbers come after those
        let mut has: BTreeMap<u32, Vec<[u32; 2]>> = BTreeMap::new();
        for (k, out) in cargo.outlets.iter().enumerate() {
            out.cells.iter().for_each(|(cell, part)| has.entry(*cell).or_default().push([k as u32, ((part / out.whole) as f32).to_bits()]));
        }
        for (k, mouth) in cpu.mouths.iter().enumerate().filter(|(k, _)| cargo.mouths.get(*k).is_some()) {
            let from = (cargo.sources.len() + k) as u32;
            mouth.cells.iter().filter(|c| c.1 > 0.0).for_each(|(cell, comes)| has.entry(*cell).or_default().push([from, (*comes as f32).to_bits()]));
        }
        let mut parts: Vec<[u32; 2]> = vec![];
        let mut spots: Vec<[u32; 4]> = vec![];
        for (cell, of) in has {
            spots.push([cell, 0, parts.len() as u32, of.len() as u32]);
            parts.extend(of);
        }
        let by_source = cargo.sources.iter().map(|s| {
            let thing = |k: usize| {
                let has = s.has.get(k).copied().flatten();
                [has.unwrap_or(0.0), f64::from(u8::from(has.is_some())), s.gives.get(k).copied().unwrap_or(0.0)]
            };
            std::iter::once(s.fluid).chain((0..n).flat_map(thing)).collect::<Vec<f64>>()
        });
        let by_mouth = cargo.mouths.iter().map(|m| std::iter::once(1.0).chain((0..n).flat_map(|k| [m.get(k).copied().unwrap_or(0.0), 1.0, 0.0])).collect::<Vec<f64>>());
        let lets: Vec<f32> = by_source.chain(by_mouth).flatten().map(|v| v as f32).collect();
        // the walls that something goes through, those of one cell for one thing after each other
        let mut held: Vec<[u32; 4]> = vec![];
        let mut holds: Vec<[u32; 8]> = vec![];
        for (k, walls) in cargo.holds.iter().enumerate() {
            for of in walls.chunk_by(|a, b| a.cell == b.cell) {
                held.push([of[0].cell, k as u32, holds.len() as u32, of.len() as u32]);
                holds.extend(of.iter().map(|h| {
                    let (at, y) = cpu.law.cells.get(h.law as usize).map_or((0, 0.0), |c| (c.from, c.y));
                    let law = if h.law == NONE { NONE } else { h.law * wall_law::NOW as u32 };
                    [law, at, y.to_bits(), h.links.to_bits(), h.far.to_bits(), h.area.to_bits(), h.value.to_bits(), h.resists.to_bits()]
                }));
            }
        }
        let table = |label: &str, bytes: &[u8]| storage(device, label, bytes, none);
        let (n_spots, n_held) = (spots.len(), held.len());
        let (parts, spots) = (table("parts of sources", bytemuck::cast_slice(&parts)), table("cells of sources", bytemuck::cast_slice(&spots)));
        let lets = table("sources", bytemuck::cast_slice(&lets));
        let (holds, held) = (table("walls that things go through", bytemuck::cast_slice(&holds)), table("cells beside them", bytemuck::cast_slice(&held)));
        let outside = table("what comes in through pressure sides", &reals(cargo.open.iter().copied(), double));
        let nothing = table("no law of the wall", &[]);
        let felt = law.map_or(&nothing, |l| &l.now);

        let mut passes = vec![];
        if cargo.sources.iter().any(|s| s.fluid != 0.0) && n_spots > 0 {
            passes.push(Pass::new(device, &module, "let_out", over(n_spots), |c| {
                vec![entry(0, &of.params), entry(2, &of.f[1 - c]), entry(34, &spots), entry(35, &parts), entry(36, &lets), entry(37, &on_for)]
            }));
        }
        passes.push(Pass::new(device, &module, "stir", of.groups, |c| vec![entry(0, &of.params), entry(1, &of.f[c]), entry(3, &of.flags), entry(7, &of.eddies), entry(33, &stirs)]));
        if weighed {
            passes.push(Pass::new(device, &module, "weigh", of.groups, |c| vec![entry(0, &of.params), entry(2, &of.f[1 - c]), entry(3, &of.flags), entry(33, &stirs)]));
        }
        passes.push(Pass::new(device, &module, "carry", of.groups, |c| {
            let mut e = carries(&of, c, &things, &amounts, &stirs);
            e.extend([entry(2, &of.f[1 - c]), entry(32, &amounts[1 - c])]);
            e
        }));
        let mut then = vec![];
        if n_spots > 0 {
            then.push(Pass::new(device, &module, "give_out", over(n_spots), |c| {
                vec![
                    entry(0, &of.params),
                    entry(2, &of.f[1 - c]),
                    entry(10, &of.clock),
                    entry(31, &amounts[c]),
                    entry(32, &amounts[1 - c]),
                    entry(34, &spots),
                    entry(35, &parts),
                    entry(36, &lets),
                    entry(37, &on_for),
                ]
            }));
        }
        then.extend(law.map(|l| l.brings(device, cpu, soa, &of.f, &amounts)));
        if n_held > 0 {
            then.push(Pass::new(device, &module, "hold", over(n_held), |c| {
                vec![
                    entry(0, &of.params),
                    entry(2, &of.f[1 - c]),
                    entry(30, &things),
                    entry(31, &amounts[c]),
                    entry(32, &amounts[1 - c]),
                    entry(33, &stirs),
                    entry(34, &held),
                    entry(38, &holds),
                    entry(39, felt),
                ]
            }));
        }
        if weighed {
            then.push(Pass::new(device, &module, "lift_weighed", of.groups, |c| {
                vec![entry(0, &of.params), entry(2, &of.f[1 - c]), entry(3, &of.flags), entry(30, &things), entry(32, &amounts[1 - c]), entry(33, &stirs)]
            }));
        } else if cargo.what.iter().any(|w| w.lifts != [0.0; 3]) {
            then.push(Pass::new(device, &module, "lift", of.groups, |c| vec![entry(0, &of.params), entry(2, &of.f[1 - c]), entry(3, &of.flags), entry(30, &things), entry(32, &amounts[1 - c])]));
        }
        // (what it lifts beside an open side with fluid at rest outside comes back from there with it)
        if cpu.calm && weighed | cargo.what.iter().any(|w| w.lifts != [0.0; 3]) && !cpu.bcs.is_empty() {
            then.push(Pass::new(device, &module, "pressure", over(cpu.bcs.len()), |c| vec![entry(0, &of.params), entry(2, &of.f[1 - c]), entry(3, &of.flags), entry(9, &of.pres)]));
        }
        if !cpu.bcs.is_empty() {
            then.push(Pass::new(device, &module, "open", over(cpu.bcs.len()), |c| {
                let mut e = vec![entry(0, &of.params), entry(2, &of.f[1 - c]), entry(9, &of.pres), entry(32, &amounts[1 - c]), entry(40, &outside)];
                e.extend(zones.iter().flat_map(|z| z.tables(14)));
                e
            }));
        }
        let tell = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("tell"),
            layout: None,
            module: &module,
            entry_point: Some("tell"),
            compilation_options: Default::default(),
            cache: None,
        });
        Some(CarriedGpu { module, amounts, stirs, things, on_for, on, sources: cargo.sources.clone(), passes, tolls: [None, None], then, n: cargo.what.len(), soa, tell, of })
    }

    /// Before the step from the time `time`: let the sources be on for as much of it as they are.
    pub fn at(&mut self, device: &wgpu::Device, encoder: &mut wgpu::CommandEncoder, time: usize) {
        let on: Vec<f32> = self.sources.iter().map(|s| s.on(time) as f32).collect();
        if on != self.on {
            let from = device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("sources on"), contents: bytemuck::cast_slice(&on), usage: BufferUsages::COPY_SRC });
            encoder.copy_buffer_to_buffer(&from, 0, &self.on_for, 0, from.size());
            self.on = on;
        }
    }

    /// Take along what the fluid carries in the step from the populations in the buffer `cur`, which `pass` has just done.
    pub fn encode(&self, pass: &mut wgpu::ComputePass, cur: usize) {
        self.passes.iter().chain(self.tolls.iter().flatten()).chain(&self.then).for_each(|p| p.encode(pass, cur));
    }

    /// Things in each cell.
    pub fn things(&self) -> usize {
        self.n
    }

    /// Copy what there is of each thing in `cells` to `out` from `at` on, from the buffer `cur`.
    pub fn encode_tell(&self, device: &wgpu::Device, encoder: &mut wgpu::CommandEncoder, cells: (&Buffer, usize), cur: usize, (out, at): (&Buffer, u64)) {
        if self.n == 0 {
            return;
        }
        let bytes = (cells.1 * self.n * 4) as u64;
        let told = device.create_buffer(&wgpu::BufferDescriptor { label: Some("told"), size: bytes, usage: BufferUsages::STORAGE | BufferUsages::COPY_SRC, mapped_at_creation: false });
        let bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("tell"),
            layout: &self.tell.get_bind_group_layout(0),
            entries: &[entry(0, &self.of.params), entry(31, &self.amounts[cur]), entry(46, cells.0), entry(47, &told)],
        });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("tell"), timestamp_writes: None });
            pass.set_pipeline(&self.tell);
            pass.set_bind_group(0, &bg, &[]);
            let (x, y) = over(cells.1);
            pass.dispatch_workgroups(x, y, 1);
        }
        encoder.copy_buffer_to_buffer(&told, 0, out, at, bytes);
    }

    /// Take over what was read back of the amounts.
    pub fn download(&self, cpu: &mut Solver, raw: &[u8]) {
        let (cells, n) = (cpu.grid.n(), self.n);
        if let Some(now) = cpu.cargo.now.as_mut().filter(|_| n > 0) {
            downloaded(raw, now, cells, n, self.soa);
        }
    }
}

/// What the kernels read that work out what goes along the links (`along` in `carried.wgsl`).
fn carries<'a>(of: &'a Of, c: usize, things: &'a Buffer, amounts: &'a [Buffer; 2], stirs: &'a Buffer) -> Vec<BindGroupEntry<'a>> {
    vec![
        entry(0, &of.params),
        entry(1, &of.f[c]),
        entry(3, &of.flags),
        entry(4, &of.bnd),
        entry(6, &of.uv),
        entry(10, &of.clock),
        entry(30, things),
        entry(31, &amounts[c]),
        entry(33, stirs),
    ]
}

/// The passes between a grid and the box with finer cells in it.
pub(crate) struct LevelsGpu {
    /// What the ghosts of the box have after the parent's present state: at the start of its step, and at its end.
    look: [Pass; 2],
    /// The ghosts at the start of the parent's step, half-way, and at its end.
    fill: [Pass; 3],
    /// The parent's cells under the box, for each of the buffers that the box may have its populations in.
    sum_up: [Pass; 2],
    settle: [Pass; 2],
    /// The push of light fluid beside the box, where what is carried makes the fluid lighter or heavier.
    push: Option<[Pass; 2]>,
}

impl LevelsGpu {
    /// Storage buffers that the passes `toll_theirs` and `toll_own` bind, the most of them all.
    pub const BUFFERS: u32 = 12;

    /// Those between the grid of `parent` and `level`, whose fluid the passes of `p` and `c` take along.
    pub fn new(device: &wgpu::Device, parent: &Solver, level: &Level, p: &mut CarriedGpu, c: &mut CarriedGpu) -> LevelsGpu {
        let none = BufferUsages::empty();
        let n = p.n.max(1);
        let double = matches!(parent.cargo.now, Some(Pops::Double(_)));
        let table = |label: &str, bytes: &[u8]| storage(device, label, bytes, none);
        let ghosts: Vec<[u32; 2]> = level.rim_cells().map(|(cell, parent, far)| [cell as u32, parent as u32 | far << 29]).collect();
        let under: Vec<[u32; 9]> = level.covered.iter().map(|cv| std::array::from_fn(|k| if k == 0 { cv.cell } else { cv.children[k - 1] } as u32)).collect();
        let (n_ghosts, n_under) = (ghosts.len(), under.len());
        let rim = table("what the ghosts have", &zeros(2 * n * n_ghosts, double));
        let (ghosts, under) = (table("ghosts", bytemuck::cast_slice(&ghosts)), table("cells under a box", bytemuck::cast_slice(&under)));
        let time = [0.0f32, 0.5, 1.0].map(|t| {
            let head = [level.solver.grid.n() as u32, t.to_bits(), 0, 0];
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("time of the ghosts"), contents: bytemuck::cast_slice(&head), usage: BufferUsages::UNIFORM })
        });
        // what goes over the edge between the two
        let [theirs, own] = [&parent.cargo.tolls[1], &level.solver.cargo.tolls[0]];
        let places = |t: &Toll| -> Vec<[u32; 2]> { t.first.iter().enumerate().map(|(k, first)| [t.at.get(k).copied().unwrap_or(0), *first]).collect() };
        let ways = |t: &Toll| -> Vec<[u32; 3]> { t.links.iter().map(|w| [w.cell, u32::from(w.dir), w.part.to_bits()]).collect() };
        let n_places = theirs.at.len();
        let tolls = table("what goes over the edge of a box", &zeros(4 * n * n_places, double));
        let of_theirs = [table("places beside a box", bytemuck::cast_slice(&places(theirs))), table("links into a box", bytemuck::cast_slice(&ways(theirs)))];
        let of_own = [table("places beside the box", bytemuck::cast_slice(&places(own))), table("links out of the box", bytemuck::cast_slice(&ways(own)))];
        let toll = |s: &CarriedGpu, name: &str, [places, ways]: &[Buffer; 2]| {
            Pass::new(device, &s.module, name, over(n_places), |cur| {
                let mut e = carries(&s.of, cur, &s.things, &s.amounts, &s.stirs);
                e.extend([entry(43, ways), entry(44, places), entry(45, &tolls)]);
                e
            })
        };
        let passes = (n_places > 0).then(|| (toll(p, "toll_theirs", &of_theirs), toll(c, "toll_own", &of_own)));
        let (theirs, own) = passes.unzip();
        let (pa, ca, m) = (&p.amounts, &c.amounts, &p.module);
        let look = ["look_first", "look_last"].map(|name| {
            Pass::new(device, m, name, over(n_ghosts), |cur| vec![entry(0, &p.of.params), entry(3, &p.of.flags), entry(31, &pa[cur]), entry(51, &ghosts), entry(52, &rim)])
        });
        let fill = [0, 1, 2].map(|t| Pass::new(device, m, "fill", over(n_ghosts), |cur| vec![entry(50, &time[t]), entry(51, &ghosts), entry(52, &rim), entry(53, &ca[cur])]));
        let sum_up = [0, 1].map(|box_cur| {
            Pass::new(device, m, "sum_up", over(n_under), |cur| {
                vec![entry(0, &p.of.params), entry(3, &p.of.flags), entry(50, &time[0]), entry(53, &ca[box_cur]), entry(54, &pa[cur]), entry(55, &under), entry(56, &c.of.flags)]
            })
        });
        let settle = [
            Pass::new(device, m, "reckon", over(n_places), |cur| {
                vec![entry(0, &p.of.params), entry(1, &p.of.f[cur]), entry(3, &p.of.flags), entry(31, &pa[cur]), entry(44, &of_theirs[0]), entry(45, &tolls)]
            }),
            Pass::new(device, m, "settle", over(n_places), |cur| vec![entry(0, &p.of.params), entry(44, &of_theirs[0]), entry(45, &tolls), entry(54, &pa[cur])]),
        ];
        let push = level.solver.cargo.weighs().then(|| {
            [
                Pass::new(device, m, "weigh_beside", over(n_places), |cur| {
                    let of = [entry(0, &p.of.params), entry(2, &p.of.f[cur]), entry(3, &p.of.flags)];
                    of.into_iter().chain([entry(30, &p.things), entry(32, &pa[cur]), entry(33, &p.stirs), entry(44, &of_theirs[0])]).collect()
                }),
                Pass::new(device, m, "push_beside", over(n_places), |cur| {
                    vec![entry(0, &p.of.params), entry(2, &p.of.f[cur]), entry(33, &p.stirs), entry(44, &of_theirs[0])]
                }),
            ]
        });
        p.tolls[0] = theirs;
        c.tolls[1] = own;
        LevelsGpu { look, fill, sum_up, settle, push }
    }

    /// Whether what is carried makes the fluid lighter or heavier.
    pub fn weighs(&self) -> bool {
        self.push.is_some()
    }

    /// The push of the light fluid in the parent's cells beside the box, in its buffer `cur`, once the cells under the box have what their
    /// children say.
    pub fn push(&self, pass: &mut wgpu::ComputePass, cur: usize) {
        self.push.iter().flatten().for_each(|p| p.encode(pass, cur));
    }

    /// What the ghosts have after the state that the parent has in the buffer `cur`: at the start of its step, or at its `end`.
    pub fn look(&self, pass: &mut wgpu::ComputePass, cur: usize, end: bool) {
        self.look[usize::from(end)].encode(pass, cur);
    }

    /// The ghosts `halves` of the parent's step after its start, in the box's buffer `cur`.
    pub fn fill(&self, pass: &mut wgpu::ComputePass, cur: usize, halves: usize) {
        self.fill[halves].encode(pass, cur);
    }

    /// At the end of the parent's step: its cells under the box and those beside it, in its buffer `cur`, from what the box has in
    /// its own buffer `box_cur`.
    pub fn end(&self, pass: &mut wgpu::ComputePass, cur: usize, box_cur: usize) {
        self.sum_up[box_cur].encode(pass, cur);
        self.settle.iter().for_each(|p| p.encode(pass, cur));
    }
}
