//! Runs a set-up [`Solver`] on the CPU, or on the GPU when the `gpu` feature is built and
//! [`USE_GPU`] is set. Validation cases and the tunnel go through this, so every case runs on
//! either backend.

use crate::refine::Refined;
use crate::solver::{Load, Solver, ZoneLoad};
use std::sync::atomic::{AtomicBool, Ordering};

/// Run on the GPU (set from the `--gpu` command-line flag).
pub static USE_GPU: AtomicBool = AtomicBool::new(false);

/// Use the cumulant collision on D3Q27 (set from the `--cumulant` command-line flag).
pub static USE_CUMULANT: AtomicBool = AtomicBool::new(false);

/// Store and compute the populations in double precision (set from the `--double` flag).
pub static USE_DOUBLE: AtomicBool = AtomicBool::new(false);

/// Precision chosen on the command line.
pub fn precision() -> crate::case::Precision {
    if USE_DOUBLE.load(Ordering::Relaxed) {
        crate::case::Precision::Double
    } else {
        crate::case::Precision::Single
    }
}

/// Collision model chosen on the command line.
pub fn collision() -> crate::solver::Collision {
    if USE_CUMULANT.load(Ordering::Relaxed) {
        crate::solver::Collision::Cumulant
    } else {
        crate::solver::Collision::Trt
    }
}

/// The result of one chunk of steps (see [`Sim::submit`]).
pub struct Chunk {
    /// Force on the measured bodies summed over the last `over` steps (lattice units).
    pub force: [f64; 3],
    /// Its moment about the finest level's `moment_ref`, summed the same way (lattice units,
    /// force times finest cells).
    pub torque: [f64; 3],
    /// Per named surface of the measured bodies, then one row for wall links on none: the gauge force and
    /// moment `[Fx, Fy, Fz, Tx, Ty, Tz]` ([`crate::solver::Solver::surface_loads`]), summed like `force`
    /// and `torque`, in the same units. Empty when the bodies name no surfaces.
    pub surf: Vec<[f64; 6]>,
    pub steps: usize,
    /// The steps the sums are over: the chunk's own, and those of the chunks before it that it goes
    /// on from (see [`Sim::submit_picking`]).
    pub over: usize,
    /// The cells asked for in [`Sim::submit_picking`] and their populations at the chunk's
    /// last step (Q per cell).
    pub picked: Option<(Vec<u32>, Vec<f32>)>,
    /// Change of the flow over the chunk's last step, measured about every
    /// [`RESIDUAL_EVERY`] steps.
    pub residual: Option<crate::solver::Residuals>,
    /// What each zone does to the flow after the chunk's last step ([`Refined::zone_loads`]). Empty without zones.
    pub zones: Vec<ZoneLoad>,
}

/// Steps between residual measurements: each costs about one step, so measuring at most
/// every 32 steps keeps the cost near 3 % even when GPU chunks are a few steps long.
pub const RESIDUAL_EVERY: usize = 32;

/// What the steps of a sample add up to: force, moment, the rows of [`Chunk::surf`] and how many.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Sums {
    pub force: [f64; 3],
    pub torque: [f64; 3],
    pub surf: Vec<[f64; 6]>,
    pub steps: usize,
}

#[cfg(feature = "gpu")]
impl Sums {
    fn add(&mut self, o: &Sums) {
        let of = |a: &mut [f64], b: &[f64]| a.iter_mut().zip(b).for_each(|(a, b)| *a += b);
        of(&mut self.force, &o.force);
        of(&mut self.torque, &o.torque);
        of(self.surf.as_flattened_mut(), o.surf.as_flattened());
        self.steps += o.steps;
    }
}

pub struct Sim {
    /// The grid levels; level 0 is the whole domain (one level when not refined).
    cpu: Refined,
    /// CPU backend: results of submitted chunks (force sum, steps)
    done: std::collections::VecDeque<Chunk>,
    /// CPU backend: steps since the last residual measurement
    since_res: usize,
    /// the sums over the steps since the last chunk that ended a sample; GPU backend: as far as collected
    sums: Sums,
    /// GPU backend: what the sums on the device leave out, the steps of the sample from before a restart
    #[cfg(feature = "gpu")]
    before: Sums,
    #[cfg(feature = "gpu")]
    gpu: Option<crate::gpu::GpuSolver>,
    /// several grid levels on the GPU
    #[cfg(feature = "gpu")]
    gpu_levels: Option<crate::gpu_refine::GpuRefined>,
    #[cfg_attr(not(feature = "gpu"), allow(dead_code))]
    synced: bool,
}

impl Sim {
    /// Pick the backend from the global [`USE_GPU`] flag (command-line tools). A GPU that was asked for (`--gpu`)
    /// and cannot be used ends the program with an error message and exit code 1.
    pub fn new(cpu: Solver) -> Sim {
        let gpu = USE_GPU.load(Ordering::Relaxed);
        match Sim::with_backend(cpu, gpu) {
            Ok(s) => {
                #[cfg(feature = "gpu")]
                if let Some(g) = s.gpu.as_ref() {
                    eprintln!("   running on GPU: {}", g.adapter_name);
                }
                s
            }
            Err(e) => {
                eprintln!("error: the GPU cannot be used: {e}");
                std::process::exit(1);
            }
        }
    }

    /// Run on the GPU when `gpu` is true, else on the CPU. Fails if the GPU is requested but
    /// this build has no GPU support or no adapter is found.
    pub fn with_backend(cpu: Solver, gpu: bool) -> Result<Sim, String> {
        Sim::with_levels(Refined::single(cpu), gpu)
    }

    /// As [`Sim::with_backend`] with nested grid levels (all levels on one GPU when `gpu`).
    pub fn with_levels(cpu: Refined, gpu: bool) -> Result<Sim, String> {
        if gpu && cpu.levels.len() > 1 {
            #[cfg(feature = "gpu")]
            {
                let g = crate::gpu_refine::GpuRefined::new(&cpu)?;
                return Ok(Sim {
                    cpu,
                    done: Default::default(),
                    since_res: RESIDUAL_EVERY,
                    sums: Sums::default(),
                    before: Sums::default(),
                    gpu: None,
                    gpu_levels: Some(g),
                    synced: true,
                });
            }
            #[cfg(not(feature = "gpu"))]
            return Err("built without the `gpu` feature".into());
        }
        if gpu {
            #[cfg(feature = "gpu")]
            {
                let g = crate::gpu::GpuSolver::new(&cpu.levels[0].solver)?;
                return Ok(Sim {
                    cpu,
                    done: Default::default(),
                    since_res: RESIDUAL_EVERY,
                    sums: Sums::default(),
                    before: Sums::default(),
                    gpu: Some(g),
                    gpu_levels: None,
                    synced: true,
                });
            }
            #[cfg(not(feature = "gpu"))]
            return Err("built without the `gpu` feature".into());
        }
        Ok(Sim {
            cpu,
            done: Default::default(),
            since_res: RESIDUAL_EVERY,
            sums: Sums::default(),
            #[cfg(feature = "gpu")]
            before: Sums::default(),
            #[cfg(feature = "gpu")]
            gpu: None,
            #[cfg(feature = "gpu")]
            gpu_levels: None,
            synced: true,
        })
    }

    /// Name of the device the solver runs on.
    pub fn device_name(&self) -> String {
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu.as_ref() {
            return format!("GPU: {}", g.adapter_name);
        }
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu_levels.as_ref() {
            return format!("GPU: {}", g.adapter_name);
        }
        format!("CPU: {} threads", rayon::current_num_threads())
    }

    pub fn is_gpu(&self) -> bool {
        #[cfg(feature = "gpu")]
        return self.gpu.is_some() || self.gpu_levels.is_some();
        #[cfg(not(feature = "gpu"))]
        false
    }

    /// Advance `k` steps and return the mean force on measured bodies over those steps
    /// (lattice units). Waits for anything submitted earlier too.
    pub fn advance(&mut self, k: usize) -> [f64; 3] {
        self.submit(k);
        let (mut sum, mut n) = ([0f64; 3], 0);
        while let Some(c) = self.collect() {
            for a in 0..3 {
                sum[a] += c.force[a];
            }
            n += c.steps;
        }
        sum.map(|v| v / n.max(1) as f64)
    }

    /// Start `k` steps without waiting for the result (on the GPU they are queued, so the
    /// next chunk is already running while the CPU looks at the last one). Pair each with a
    /// [`Sim::collect`].
    pub fn submit(&mut self, k: usize) {
        self.submit_picking(k, None, true);
    }

    /// As [`Sim::submit`], also reading back the populations of `cells` at the chunk's end.
    ///
    /// A chunk that is not `whole` is a part of a sample that goes on: the next chunk adds to its
    /// sums, step by step as one long chunk would, so the sample comes out the same however it is cut
    /// up. Residuals are measured at the end of a whole one only.
    pub fn submit_picking(&mut self, k: usize, cells: Option<&[u32]>, whole: bool) {
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu_levels.as_mut() {
            g.submit(k, &[cells.map(|c| c.to_vec()).unwrap_or_default()], whole);
            self.synced = false;
            return;
        }
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu.as_mut() {
            g.submit_picking(k, cells, whole);
            self.synced = false;
            return;
        }
        let sums = &mut self.sums;
        for _ in 0..k {
            self.cpu.step();
            for a in 0..3 {
                sums.force[a] += self.cpu.force[a];
                sums.torque[a] += self.cpu.torque[a];
            }
            if !self.cpu.surf.is_empty() {
                sums.surf.resize(self.cpu.surf.len(), [0.0; 6]);
                for (s, r) in sums.surf.iter_mut().zip(&self.cpu.surf) {
                    for a in 0..6 {
                        s[a] += r[a];
                    }
                }
            }
        }
        sums.steps += k;
        let Sums { force, torque, surf, steps: over } = if whole { std::mem::take(sums) } else { sums.clone() };
        let base = &self.cpu.levels[0].solver;
        let q = base.lat.q;
        let picked = cells.map(|c| (c.to_vec(), c.iter().flat_map(|&i| (i as usize * q..(i as usize + 1) * q).map(|k| base.src.at(k) as f32)).collect()));
        self.since_res += k;
        let residual = (k > 0 && whole && self.since_res >= RESIDUAL_EVERY).then(|| {
            self.since_res = 0;
            self.cpu.levels[0].solver.residuals()
        });
        self.done.push_back(Chunk { force, torque, surf, steps: k, over, picked, residual, zones: self.cpu.zone_loads() });
    }

    /// How hard each zone's disk pushes from the next steps submitted on ([`Refined::set_disk_loads`]).
    pub fn set_disk_loads(&mut self, loads: &[Load]) {
        self.cpu.set_disk_loads(loads);
        #[cfg(feature = "gpu")]
        if let Some(g) = &self.gpu_levels {
            g.set_laws(&self.cpu);
        }
        #[cfg(feature = "gpu")]
        if let Some(g) = &self.gpu {
            g.set_laws(&self.cpu.levels[0].solver);
        }
    }

    /// As [`Sim::submit_picking`] on a refined grid, bringing the populations of `picks[l]`
    /// (cells of level l) into [`Sim::levels_cached`] when the chunk is collected. On the CPU
    /// the levels are always current and the picks are not needed.
    pub fn submit_level_picks(&mut self, k: usize, picks: Vec<Vec<u32>>, whole: bool) {
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu_levels.as_mut() {
            g.submit(k, &picks, whole);
            self.synced = false;
            return;
        }
        let _ = picks;
        self.submit_picking(k, None, whole);
    }

    /// The oldest submitted chunk, waiting for it; `None` when none is in flight.
    pub fn collect(&mut self) -> Option<Chunk> {
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu_levels.as_mut() {
            let c = g.collect()?;
            let mut first = None;
            for (l, p) in c.picked.into_iter().enumerate() {
                if let Some((cells, pops)) = p {
                    crate::gpu::scatter(&mut self.cpu.levels[l].solver, &cells, &pops);
                    if l == 0 {
                        first = Some((cells, pops));
                    }
                }
            }
            return Some(Chunk { force: c.force, torque: c.torque, surf: c.surf, steps: c.steps, over: c.over, picked: first, residual: c.residual, zones: c.zones });
        }
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu.as_mut() {
            let c = g.collect()?;
            // the picked cells (pictures, probes) are current on the CPU copy too
            if let Some((cells, pops)) = &c.picked {
                crate::gpu::scatter(&mut self.cpu.levels[0].solver, cells, pops);
            }
            let mut sums = Sums { force: c.force, torque: c.torque, surf: c.surf, steps: c.over };
            sums.add(&self.before);
            if c.whole {
                self.before = Sums::default();
            }
            self.sums = if c.whole { Sums::default() } else { sums.clone() };
            let Sums { force, torque, surf, steps: over } = sums;
            return Some(Chunk { force, torque, surf, steps: c.steps, over, picked: c.picked, residual: c.residual, zones: c.zones });
        }
        self.done.pop_front()
    }

    /// Chunks submitted and not yet collected.
    pub fn in_flight(&self) -> usize {
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu_levels.as_ref() {
            return g.in_flight();
        }
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu.as_ref() {
            return g.in_flight();
        }
        self.done.len()
    }

    /// The solver with the latest state in the given cells only (everything else may be
    /// stale): what pictures of one plane need, without reading the whole field back.
    pub fn state_of(&mut self, cells: &[usize]) -> &Solver {
        #[cfg(feature = "gpu")]
        if let (Some(g), false) = (self.gpu_levels.as_ref(), self.synced) {
            let c: Vec<u32> = cells.iter().map(|&c| c as u32).collect();
            g.levels[0].download_cells(&mut self.cpu.levels[0].solver, &c);
        }
        #[cfg(feature = "gpu")]
        if let (Some(g), false) = (self.gpu.as_ref(), self.synced) {
            let c: Vec<u32> = cells.iter().map(|&c| c as u32).collect();
            g.download_cells(&mut self.cpu.levels[0].solver, &c);
        }
        let _ = cells;
        &self.cpu.levels[0].solver
    }

    /// The CPU solver holding the latest state (downloads from the GPU when needed).
    pub fn state(&mut self) -> &Solver {
        #[cfg(feature = "gpu")]
        if let (Some(g), false) = (self.gpu_levels.as_ref(), self.synced) {
            g.download(&mut self.cpu);
            self.synced = true;
        }
        #[cfg(feature = "gpu")]
        if let (Some(g), false) = (self.gpu.as_ref(), self.synced) {
            g.download(&mut self.cpu.levels[0].solver);
            self.synced = true;
        }
        &self.cpu.levels[0].solver
    }

    /// All grid levels with the latest state.
    pub fn levels(&mut self) -> &Refined {
        let _ = self.state();
        &self.cpu
    }

    /// All grid levels as last brought to the CPU: current on the CPU backend; on the GPU the
    /// cells picked with [`Sim::submit_level_picks`] are current, the rest may be stale.
    pub fn levels_cached(&self) -> &Refined {
        &self.cpu
    }

    /// Number of grid levels (1 when not refined).
    pub fn level_count(&self) -> usize {
        self.cpu.levels.len()
    }

    /// Move the refinement boxes to follow the flow ([`Refined::regrid`]). Needs every
    /// submitted chunk collected. On the GPU only the coarser levels are read back to decide;
    /// when a box changes, everything is read back, regridded on the CPU and uploaded again.
    pub fn regrid(&mut self, a: &crate::refine::Adapt) -> Result<crate::refine::RegridReport, String> {
        if self.in_flight() > 0 {
            return Err("regrid with chunks in flight".into());
        }
        #[cfg(feature = "gpu")]
        if let (Some(g), false) = (self.gpu_levels.as_ref(), self.synced) {
            let n = self.cpu.levels.len();
            g.download_levels(&mut self.cpu, n - 1);
        }
        let (mut report, grids) = self.cpu.plan_regrid(a)?;
        let Some(grids) = grids else {
            return Ok(report);
        };
        let _ = self.state();
        self.cpu.apply_regrid(&grids)?;
        report.cells_after = self.cpu.cells().0;
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu_levels.as_mut() {
            g.rebuild(&self.cpu)?;
        }
        Ok(report)
    }

    /// The sums of the sample under way ([`Sim::submit_picking`]) once every submitted chunk is collected: what
    /// [`Sim::go_on_with`] takes after a restart. Not kept for a refined grid on the GPU, which cannot be restarted.
    pub fn sums(&self) -> &Sums {
        &self.sums
    }

    /// The next steps go on with a sample whose steps before a restart add up to `sums`.
    pub fn go_on_with(&mut self, sums: Sums) {
        #[cfg(feature = "gpu")]
        if self.gpu.is_some() {
            self.before = sums.clone();
        }
        self.sums = sums;
    }

    /// Change the state on the CPU (e.g. restart from a checkpoint) and send it to the GPU. A new sample starts.
    pub fn replace_state(&mut self, f: impl FnOnce(&mut Solver)) -> Result<(), String> {
        if self.cpu.levels.len() > 1 {
            return Err("restarting a refined grid from a checkpoint is not supported yet".into());
        }
        let _ = self.state();
        f(&mut self.cpu.levels[0].solver);
        #[cfg(feature = "gpu")]
        if self.gpu.is_some() {
            self.gpu = Some(crate::gpu::GpuSolver::new(&self.cpu.levels[0].solver)?);
        }
        self.go_on_with(Sums::default());
        self.synced = true;
        Ok(())
    }

    /// How many looks at the flow there have been for its means ([`Solver::looks`]).
    pub fn looks(&self) -> u64 {
        #[cfg(feature = "gpu")]
        if let Some(g) = self.gpu.as_ref().or(self.gpu_levels.as_ref().map(|g| &g.levels[0])) {
            return g.means.as_ref().map_or(0, |m| m.looks());
        }
        self.cpu.levels[0].solver.looks().0
    }

    /// Whether the cells that a chunk brings back bring what they are in the mean over time too. On the processor that is there anyway.
    pub(crate) fn tell_means(&mut self, told: bool) {
        self.cpu.levels.iter_mut().for_each(|l| l.solver.means.told = told);
        #[cfg(feature = "gpu")]
        for g in self.gpu.iter_mut().chain(self.gpu_levels.iter_mut().flat_map(|g| &mut g.levels)) {
            if let Some(m) = &mut g.means {
                m.tell(told);
            }
        }
    }

    /// The first of them comes after the step `from`.
    pub(crate) fn look_from(&mut self, from: usize) {
        self.cpu.levels.iter_mut().for_each(|l| l.solver.look_from(from));
        #[cfg(feature = "gpu")]
        for g in self.gpu.iter_mut().chain(self.gpu_levels.iter_mut().flat_map(|g| &mut g.levels)) {
            if let Some(m) = &mut g.means {
                m.look_from(from);
            }
        }
    }

    /// The solver as set up (geometry, flags, parameters); its state may be stale on the GPU.
    pub fn setup(&self) -> &Solver {
        &self.cpu.levels[0].solver
    }
}
