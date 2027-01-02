// SPDX-License-Identifier: AGPL-3.0-or-later
//! Nested grid levels on the GPU: one [`GpuSolver`] per level on a shared device, coupled by
//! the kernels of `refine.wgsl` exactly as [`crate::refine::Refined`] couples them on the CPU.
//! A coarse step is encoded as one recursion (level l takes one step, level l+1 two, with the
//! ghost layer filled before each and the parent restricted after), so a chunk of coarse
//! steps is one queue submission and the GPU never waits for the CPU.

use crate::gpu::{coupling_source, enough_buffers, entry, steps_at_a_time, storage, GpuContext, GpuSolver, LevelsGpu, PendingPick, RING};
use crate::refine::{shares, Refined};
use crate::sim::RESIDUAL_EVERY;
use crate::solver::{Face, Residuals, Solver, ZoneLoad};
use std::collections::VecDeque;
use std::sync::mpsc;
use wgpu::util::DeviceExt;

/// Storage buffers the coupling binds where sides of the domain take the friction of the law of the wall.
const WITH_LAW: u32 = 11;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct RefineParams {
    pn: u32,
    cn: u32,
    n_list: u32,
    n_ghost: u32,
    pnx: u32,
    pny: u32,
    pnz: u32,
    n_cover: u32,
    cnx: u32,
    cny: u32,
    cnz: u32,
    inc: u32,
    ples: u32,
    cles: u32,
    /// The sides of the parent's and of the child's grid that are a mirror and those that move ([`sides`]).
    psides: u32,
    csides: u32,
}

/// The coupling of level l (child) to level l−1 (parent).
struct Link {
    sample: wgpu::ComputePipeline,
    ghost: wgpu::ComputePipeline,
    moments: wgpu::ComputePipeline,
    restrict: wgpu::ComputePipeline,
    /// [parent's current buffer][start or end of the parent's step]
    bg_sample: [[wgpu::BindGroup; 2]; 2],
    /// [child's current buffer][t = 0, ½, 1]
    bg_ghost: [[wgpu::BindGroup; 3]; 2],
    /// [child's current buffer]
    bg_moments: [wgpu::BindGroup; 2],
    /// [parent's current buffer]
    bg_restrict: [wgpu::BindGroup; 2],
    n_list: u32,
    n_ghost: u32,
    n_child: u32,
    n_cover: u32,
    /// the same for what the fluid carries; `None` when it carries nothing
    carried: Option<LevelsGpu>,
}

struct Pending {
    index: wgpu::SubmissionIndex,
    slot: usize,
    steps: usize,
    over: usize,
    /// [`GpuSolver::squares`] of the finest level's
    squares: f64,
    force: mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>,
    residual: Option<mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>>,
    picks: Vec<Option<PendingPick>>,
}

/// One chunk of coarse steps on all levels.
pub struct LevelChunk {
    /// Force on the measured bodies (finest level, its lattice units), summed over the last
    /// `over` coarse steps, each the mean over that step's finest-level steps.
    pub force: [f64; 3],
    /// Its moment about the finest level's `moment_ref`, averaged the same way.
    pub torque: [f64; 3],
    pub steps: usize,
    /// The coarse steps the sums are over ([`crate::sim::Chunk::over`]).
    pub over: usize,
    /// Change of the coarsest level over its last step, every [`RESIDUAL_EVERY`] steps.
    pub residual: Option<Residuals>,
    /// Per level: the cells asked for and their populations at the chunk's end.
    pub picked: Vec<Option<(Vec<u32>, Vec<f32>)>>,
    /// Per named surface of the measured bodies, then one row for wall links on none: the gauge force and
    /// moment `[Fx, Fy, Fz, Tx, Ty, Tz]` (finest level), summed and averaged like `force` and `torque`.
    /// Empty when the bodies name no surfaces.
    pub surf: Vec<[f64; 6]>,
    /// What each zone does to the flow after the chunk's last step ([`Refined::zone_loads`]). Empty without zones.
    pub zones: Vec<ZoneLoad>,
}

pub struct GpuRefined {
    pub levels: Vec<GpuSolver>,
    links: Vec<Link>,
    pending: VecDeque<Pending>,
    ready: VecDeque<LevelChunk>,
    next_slot: usize,
    since_res: usize,
    /// steps the sums on the device are over, those queued included
    over: usize,
    pub adapter_name: String,
    ctx: GpuContext,
}

/// The sides of the grid of `s` that are a mirror, a bit for each: −x, +x, −y and so on; and from bit 8 those that move.
fn sides(s: &Solver) -> u32 {
    let bits = |of: &dyn Fn(usize, usize) -> bool| (0..6).filter(|i| of(i / 2, i % 2)).map(|i| 1u32 << i).sum::<u32>();
    bits(&|a, side| s.faces[a][side] == Face::Symmetry) | bits(&|a, side| s.walls.sides[a][side].is_some()) << 8
}

/// How each of those sides moves, as `motions` in `refine.wgsl` has it.
fn motions(s: &Solver) -> Vec<f32> {
    let motion = |i: usize| {
        let (axis, side) = (i / 2, i % 2);
        let m = s.walls.sides[axis][side].unwrap_or_default();
        // the wall beside the cell (0, 0, 0)
        let mut x = s.grid.origin;
        x[axis] += [-0.5, 0.5][side] * s.grid.dx;
        let (u, turn) = (m.at(x), m.turn.map(|v| v * s.grid.dx));
        [u[0], u[1], u[2], 0.0, turn[0], turn[1], turn[2], s.ramp_steps as f64].map(|v| v as f32)
    };
    (0..6).flat_map(motion).collect()
}

fn dispatch(enc: &mut wgpu::CommandEncoder, pipe: &wgpu::ComputePipeline, bg: &wgpu::BindGroup, count: u32) {
    if count == 0 {
        return;
    }
    let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("refine"), timestamp_writes: None });
    pass.set_pipeline(pipe);
    pass.set_bind_group(0, bg, &[]);
    let groups = count.div_ceil(64);
    pass.dispatch_workgroups(groups.min(65535), groups.div_ceil(65535), 1);
}

/// Record what `encode` does as one pass.
fn together(enc: &mut wgpu::CommandEncoder, encode: impl FnOnce(&mut wgpu::ComputePass)) {
    encode(&mut enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("carried between levels"), timestamp_writes: None }));
}

impl GpuRefined {
    /// Upload every level of `cpu` (two or more) to one GPU and set up their coupling.
    pub fn new(cpu: &Refined) -> Result<GpuRefined, String> {
        if cpu.levels.len() < 2 {
            return Err("GpuRefined needs two or more grid levels".into());
        }
        Self::on(GpuContext::new()?, cpu)
    }

    /// As [`GpuRefined::new`] on an existing device.
    pub fn on(ctx: GpuContext, cpu: &Refined) -> Result<GpuRefined, String> {
        if cpu.levels.len() < 2 {
            return Err("GpuRefined needs two or more grid levels".into());
        }
        let aos = std::env::var("FLUIDCRAFT_GPU_LAYOUT").is_ok_and(|v| v.eq_ignore_ascii_case("aos"));
        let soa = !aos;
        // a cell under a finer level, or in a finer level's rim, is counted on the other level
        let mut levels = cpu.levels.iter().enumerate().map(|(l, lv)| GpuSolver::on(&ctx, &lv.solver, soa, &|i| cpu.answers(l, lv.solver.grid.coords3(i)))).collect::<Result<Vec<_>, _>>()?;
        // whether sides of the domain take the friction of the law of the wall
        let law = cpu.levels.iter().any(|l| l.solver.sliding_sides().next().is_some());
        // whether the strain counts by what it has more than its mean
        let steady = !cpu.levels[0].solver.steady.strain.is_empty();
        if law {
            enough_buffers(&ctx.limits, WITH_LAW + u32::from(steady), "sides of the domain that are walls, on more than one grid level,")?;
        }
        let module = ctx.device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("refine.wgsl"),
            source: wgpu::ShaderSource::Wgsl(coupling_source(&cpu.levels[0].solver, soa, law, steady).into()),
        });
        let mut links = vec![];
        for l in 1..cpu.levels.len() {
            let (parent, level) = (&cpu.levels[l - 1].solver, &cpu.levels[l]);
            let mut link = Self::link(&ctx.device, &module, parent, level, &levels[l - 1], &levels[l], law);
            let (head, tail) = levels.split_at_mut(l);
            let both = head[l - 1].carried.as_mut().zip(tail[0].carried.as_mut()).filter(|(p, _)| p.things() > 0);
            if both.is_some() {
                enough_buffers(&ctx.limits, LevelsGpu::BUFFERS, "smoke, gas and heat on more than one grid level")?;
            }
            link.carried = both.map(|(p, c)| LevelsGpu::new(&ctx.device, parent, level, p, c));
            links.push(link);
        }
        Ok(GpuRefined {
            levels,
            links,
            pending: Default::default(),
            ready: Default::default(),
            next_slot: 0,
            since_res: RESIDUAL_EVERY,
            over: 0,
            adapter_name: ctx.adapter_name.clone(),
            ctx,
        })
    }

    fn link(device: &wgpu::Device, module: &wgpu::ShaderModule, ps: &Solver, child: &crate::refine::Level, pg: &GpuSolver, cg: &GpuSolver, law: bool) -> Link {
        let cs = &child.solver;
        let pipe = |e: &str| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(e),
                layout: None,
                module,
                entry_point: Some(e),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let (sample, ghost, moments, restrict) = (pipe("sample_macro"), pipe("fill_ghost"), pipe("child_moments"), pipe("restrict_down"));
        let plist: Vec<u32> = child.near.iter().map(|&c| c as u32).collect();
        let mut gdata: Vec<u32> = Vec::with_capacity(child.ghosts.len() * 12);
        for g in &child.ghosts {
            gdata.push(g.cell as u32);
            gdata.extend(g.t.map(|t| (t as f32).to_bits()));
            gdata.extend(g.from);
        }
        let cover: Vec<u32> = child.covered.iter().flat_map(|c| std::iter::once(c.cell as u32 | u32::from(c.edge) << 31).chain(c.children.iter().map(|&k| k as u32))).collect();
        let (pd, cd) = (ps.grid.dims(), cs.grid.dims());
        let (pr, cr) = (ps.relax, cs.relax);
        let rp = RefineParams {
            pn: ps.grid.n() as u32,
            cn: cs.grid.n() as u32,
            n_list: plist.len() as u32,
            n_ghost: child.ghosts.len() as u32,
            pnx: pd[0] as u32,
            pny: pd[1] as u32,
            pnz: pd[2] as u32,
            n_cover: child.covered.len() as u32,
            cnx: cd[0] as u32,
            cny: cd[1] as u32,
            cnz: cd[2] as u32,
            inc: pr.inc as u32,
            ples: pr.les as u32,
            cles: cr.les as u32,
            psides: sides(ps),
            csides: sides(cs),
        };
        let double = ps.precision() == crate::case::Precision::Double;
        let w = if double { 8 } else { 4 };
        // (of a level with a turbulence model the kernel finds them itself, from the eddy viscosity)
        let ([podd, peven], [codd, ceven]) = (shares(pr.tau0, &pr), shares(cr.tau0, &cr));
        let rp = crate::gpu::uniform_bytes(&rp, &[pr.tau0, pr.cs2, cr.tau0, cr.cs2, podd, peven, codd, ceven], double);
        let uni = |label: &str, bytes: &[u8]| device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::UNIFORM });
        let rp_buf = uni("refine params", &rp);
        let t_buf = [0.0f32, 0.5, 1.0].map(|t| uni("ghost time", bytemuck::cast_slice(&[t, 0.0, 0.0, 0.0])));
        let none = wgpu::BufferUsages::empty();
        let plist_buf = storage(device, "sampled parent cells", bytemuck::cast_slice(&plist), none);
        // (SAID of refine.wgsl)
        let said = if law { 19 } else { 16 };
        let steady = !cs.steady.strain.is_empty();
        let mac = [0, 1].map(|_| storage(device, "parent macro", &vec![0u8; ((plist.len() + 1) * said + if steady { plist.len() } else { 0 }) * w], none));
        let ghosts_buf = storage(device, "ghosts", bytemuck::cast_slice(&gdata), none);
        let cmom = storage(device, "child moments", &vec![0u8; cs.grid.n() * 4 * w], none);
        let cover_buf = storage(device, "covered", bytemuck::cast_slice(&cover), none);
        let motions = storage(device, "moving sides", bytemuck::cast_slice(&[motions(ps), motions(cs)].concat()), none);
        // what acts on the parent's fluid and on the child's
        let acts_p: Vec<_> = pg.zones.iter().flat_map(|z| z.tables(12)).collect();
        let acts_c: Vec<_> = cg.zones.iter().flat_map(|z| z.tables(14)).collect();
        // and what the walls beside them slide with
        let (mut of_p, mut of_both) = (acts_p.clone(), acts_p);
        if law {
            of_p.extend([entry(19, &pg.bnd_buf), entry(20, &pg.uv_buf)]);
            of_both.extend([entry(21, &cg.bnd_buf), entry(22, &cg.uv_buf)]);
        }
        // and the means of the strain
        let mut of_c = acts_c.clone();
        if steady {
            of_p.push(entry(23, &pg.eddies));
            of_c.push(entry(24, &cg.eddies));
            of_both.push(entry(24, &cg.eddies));
        }
        let bg = |label: &str, p: &wgpu::ComputePipeline, e: &[wgpu::BindGroupEntry], acts: &[wgpu::BindGroupEntry]| {
            device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some(label), layout: &p.get_bind_group_layout(0), entries: &[e, acts].concat() })
        };
        let bg_sample = [0usize, 1].map(|pc| {
            [0usize, 1].map(|t| bg("sample", &sample, &[entry(0, &rp_buf), entry(1, &pg.f[pc]), entry(3, &pg.flags_buf), entry(5, &plist_buf), entry(6, &mac[t]), entry(16, &motions), entry(17, &pg.clock)], &of_p))
        });
        let bg_ghost = [0usize, 1].map(|cc| {
            [0usize, 1, 2].map(|t| bg("ghost", &ghost, &[entry(0, &rp_buf), entry(2, &cg.f[cc]), entry(6, &mac[0]), entry(7, &mac[1]), entry(8, &ghosts_buf), entry(11, &t_buf[t]), entry(16, &motions)], &of_c))
        });
        let bg_moments = [0usize, 1].map(|cc| bg("moments", &moments, &[entry(0, &rp_buf), entry(2, &cg.f[cc]), entry(4, &cg.flags_buf), entry(9, &cmom)], &acts_c));
        let bg_restrict = [0usize, 1].map(|pc| {
            let cells = [entry(0, &rp_buf), entry(1, &pg.f[pc]), entry(3, &pg.flags_buf), entry(4, &cg.flags_buf), entry(9, &cmom), entry(10, &cover_buf), entry(16, &motions), entry(18, &cg.clock)];
            bg("restrict", &restrict, &cells, &of_both)
        });
        Link {
            sample,
            ghost,
            moments,
            restrict,
            bg_sample,
            bg_ghost,
            bg_moments,
            bg_restrict,
            n_list: plist.len() as u32,
            n_ghost: child.ghosts.len() as u32,
            n_child: cs.grid.n() as u32,
            n_cover: child.covered.len() as u32,
            carried: None,
        }
    }

    /// Encode one step of level `l` and the two steps of every finer level inside it.
    fn encode_level(&mut self, enc: &mut wgpu::CommandEncoder, l: usize) {
        let finer = l + 1 < self.levels.len();
        if finer {
            let k = &self.links[l];
            dispatch(enc, &k.sample, &k.bg_sample[self.levels[l].cur][0], k.n_list);
            if let Some(c) = &k.carried {
                together(enc, |pass| c.look(pass, self.levels[l].cur, false));
            }
        }
        self.levels[l].encode_steps(enc, 1);
        if finer {
            {
                let k = &self.links[l];
                dispatch(enc, &k.sample, &k.bg_sample[self.levels[l].cur][1], k.n_list);
                if let Some(c) = &k.carried {
                    together(enc, |pass| c.look(pass, self.levels[l].cur, true));
                }
            }
            for sub in 0..2 {
                let (k, cur) = (&self.links[l], self.levels[l + 1].cur);
                dispatch(enc, &k.ghost, &k.bg_ghost[cur][sub], k.n_ghost);
                if let Some(c) = &k.carried {
                    together(enc, |pass| c.fill(pass, cur, sub));
                    if c.weighs() {
                        // (what is round a cell when its step is over, as in src/refine.rs)
                        dispatch(enc, &k.ghost, &k.bg_ghost[1 - cur][sub + 1], k.n_ghost);
                    }
                }
                self.encode_level(enc, l + 1);
            }
            let k = &self.links[l];
            dispatch(enc, &k.ghost, &k.bg_ghost[self.levels[l + 1].cur][2], k.n_ghost);
            dispatch(enc, &k.moments, &k.bg_moments[self.levels[l + 1].cur], k.n_child);
            dispatch(enc, &k.restrict, &k.bg_restrict[self.levels[l].cur], k.n_cover);
            if let Some(c) = &k.carried {
                together(enc, |pass| {
                    c.push(pass, self.levels[l].cur);
                    c.fill(pass, self.levels[l + 1].cur, 2);
                    c.end(pass, self.levels[l].cur, self.levels[l + 1].cur);
                });
            }
        }
    }

    /// Queue `k` coarse steps; `picks[l]` are cells of level l whose populations come back
    /// with the chunk (empty or missing: none). The sums of a chunk that is not `whole` go on in the
    /// next one ([`crate::sim::Sim::submit_picking`]).
    pub fn submit(&mut self, k: usize, picks: &[Vec<u32>], whole: bool) {
        if k == 0 {
            return;
        }
        if self.pending.len() == RING {
            let r = self.finish_oldest();
            self.ready.push_back(r);
        }
        let nl = self.levels.len();
        let ramps = self.levels[nl - 1].ramps(self.over << (nl - 1), k << (nl - 1));
        let squares = self.levels[nl - 1].squares(self.over << (nl - 1), k << (nl - 1));
        // short submissions, so that others get to the device in between: 200 of the finest steps at the most, and fewer where each is more work
        let effort = self.levels[0].effort();
        let per = steps_at_a_time(self.levels.iter().enumerate().map(|(l, g)| g.n << l).sum(), effort).min((200 >> (nl - 1)) / effort).max(1);
        let device = self.levels[0].device.clone();
        let queue = self.levels[0].queue.clone();
        let mut left = k;
        while left > 0 {
            let batch = left.min(per);
            let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("refined steps") });
            for _ in 0..batch {
                self.encode_level(&mut enc, 0);
                // (all levels are at the same moment now)
                let step = self.levels[0].time;
                if self.levels[0].looks_after(step) {
                    self.levels.iter_mut().for_each(|g| g.encode_look(&mut enc, step));
                }
            }
            left -= batch;
            if left > 0 {
                queue.submit(Some(enc.finish()));
                continue;
            }
            let slot = self.next_slot;
            self.next_slot = (slot + 1) % RING;
            let fin = &self.levels[nl - 1];
            let fbytes = fin.n_groups as u64 * crate::gpu::FACC as u64 * 4;
            enc.copy_buffer_to_buffer(&fin.facc, 0, &fin.staging[slot], 0, fbytes);
            if whole {
                enc.clear_buffer(&fin.facc, 0, None);
            }
            // only the finest level has bodies, so only it has wall links
            fin.encode_surface_copy(&mut enc, slot, whole);
            for g in &self.levels {
                if let Some(z) = &g.zones {
                    z.encode(&mut enc, g.cur, slot);
                }
            }
            self.over += k;
            let over = if whole { std::mem::take(&mut self.over) } else { self.over };
            self.since_res += k;
            let residual = whole && self.since_res >= RESIDUAL_EVERY;
            if residual {
                self.since_res = 0;
                let c = &self.levels[0];
                {
                    let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("residual"), timestamp_writes: None });
                    pass.set_pipeline(&c.residual);
                    pass.set_bind_group(0, &c.bg_res[c.cur], &[]);
                    pass.dispatch_workgroups(c.groups.0, c.groups.1, 1);
                }
                let b = c.n_groups as u64 * crate::gpu::FACC as u64 * 4;
                enc.copy_buffer_to_buffer(&c.racc, 0, &c.staging[slot], b, c.n_groups as u64 * 32);
            }
            let picks: Vec<Option<(Vec<u32>, wgpu::Buffer)>> =
                (0..nl).map(|l| picks.get(l).filter(|c| !c.is_empty()).map(|c| (c.clone(), self.levels[l].encode_gather(&mut enc, c)))).collect();
            let index = queue.submit(Some(enc.finish()));
            let map = |buf: &wgpu::Buffer| {
                let (tx, rx) = mpsc::channel();
                buf.slice(..).map_async(wgpu::MapMode::Read, move |r| {
                    let _ = tx.send(r);
                });
                rx
            };
            let force = map(&self.levels[nl - 1].staging[slot]);
            self.levels[nl - 1].map_surface(slot, ramps);
            self.levels.iter_mut().filter_map(|g| g.zones.as_mut()).for_each(|z| z.map(slot));
            let res = residual.then(|| map(&self.levels[0].staging[slot]));
            let picks = picks
                .into_iter()
                .map(|p| {
                    p.map(|(cells, buf)| {
                        let mapped = map(&buf);
                        PendingPick { cells, buf, mapped }
                    })
                })
                .collect();
            self.pending.push_back(Pending { index, slot, steps: k, over, squares, force, residual: res, picks });
        }
    }

    fn finish_oldest(&mut self) -> LevelChunk {
        let p = self.pending.pop_front().expect("a pending chunk");
        let nl = self.levels.len();
        let _ = self.levels[0].device.poll(wgpu::PollType::Wait { submission_index: Some(p.index), timeout: None });
        p.force.recv().expect("map callback").expect("map failed");
        let fin = &self.levels[nl - 1];
        let (mut f, mut t);
        {
            let view = fin.staging[p.slot].slice(..).get_mapped_range().expect("mapped range");
            let v: &[f32] = bytemuck::cast_slice(&view);
            (f, t) = crate::gpu::force_sums(v, fin.n_groups as usize);
        }
        fin.staging[p.slot].unmap();
        let mut surf = self.levels[nl - 1].read_surface(p.slot, &mut f, &mut t);
        self.levels[nl - 1].less_own(p.squares, &mut f, &mut t, &mut surf);
        // each coarse step's force is the mean over its finest-level steps
        let sub = (1u64 << (nl - 1)) as f64;
        let (f, t) = (f.map(|v| v / sub), t.map(|v| v / sub));
        for r in &mut surf {
            for v in r.iter_mut() {
                *v /= sub;
            }
        }
        // each level's part, in the coarsest level's units
        let mut zones: Vec<ZoneLoad> = vec![];
        for (l, z) in self.levels.iter_mut().enumerate().filter_map(|(l, g)| Some((l, g.zones.as_mut()?))) {
            let part = z.read(p.slot);
            zones.resize(part.len(), ZoneLoad::default());
            zones.iter_mut().zip(&part).for_each(|(s, p)| s.add(&p.from_finer(l as u32)));
        }
        let residual = p.residual.map(|rx| {
            rx.recv().expect("map callback").expect("map failed");
            let c = &self.levels[0];
            let mut sum = [0f64; 5];
            {
                let view = c.staging[p.slot].slice(..).get_mapped_range().expect("mapped range");
                let v: &[f32] = bytemuck::cast_slice(&view);
                for g in v[c.n_groups as usize * crate::gpu::FACC..].chunks_exact(8) {
                    for k in 0..5 {
                        sum[k] += g[k] as f64;
                    }
                }
            }
            c.staging[p.slot].unmap();
            Residuals::from_sums(sum)
        });
        let picked = p
            .picks
            .into_iter()
            .map(|k| {
                k.map(|k| {
                    k.mapped.recv().expect("map callback").expect("map failed");
                    let v: Vec<f32> = bytemuck::cast_slice(&k.buf.slice(..).get_mapped_range().expect("mapped range")).to_vec();
                    k.buf.unmap();
                    (k.cells, v)
                })
            })
            .collect();
        LevelChunk { force: f, torque: t, steps: p.steps, over: p.over, residual, picked, surf, zones }
    }

    /// Take over what `cpu`'s zones do after their disks' loads changed: steps submitted from now on read it.
    pub(crate) fn set_laws(&self, cpu: &Refined) {
        self.levels.iter().zip(&cpu.levels).for_each(|(g, lv)| g.set_laws(&lv.solver));
    }

    /// The oldest chunk not yet collected, waiting for it; `None` when none is in flight.
    pub fn collect(&mut self) -> Option<LevelChunk> {
        if let Some(r) = self.ready.pop_front() {
            return Some(r);
        }
        if self.pending.is_empty() {
            return None;
        }
        Some(self.finish_oldest())
    }

    pub fn in_flight(&self) -> usize {
        self.pending.len() + self.ready.len()
    }

    /// Copy every level's current populations into `cpu`.
    pub fn download(&self, cpu: &mut Refined) {
        self.download_levels(cpu, self.levels.len());
    }

    /// Copy the current populations of the `n` coarsest levels into `cpu`.
    pub fn download_levels(&self, cpu: &mut Refined, n: usize) {
        for (g, lv) in self.levels.iter().zip(cpu.levels.iter_mut()).take(n) {
            g.download(&mut lv.solver);
        }
    }

    /// Upload `cpu` again after its grids changed (a regrid), on the same device. The old
    /// buffers are freed first so the device never holds both.
    pub fn rebuild(&mut self, cpu: &Refined) -> Result<(), String> {
        assert!(self.pending.is_empty() && self.ready.is_empty(), "rebuild with chunks in flight");
        self.links.clear();
        self.levels.clear();
        let since_res = self.since_res;
        *self = Self::on(self.ctx.clone(), cpu)?;
        // the next residual comes when it would have come on the old grids, as on the CPU
        self.since_res = since_res;
        Ok(())
    }
}
