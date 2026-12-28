//! Benchmark: SIMPLEC iterations of an incompressible flow, laminar or with k-ω SST, on the CPU and on the
//! GPU, on n³ hexahedral meshes (the flat plate: 2n × n cells).
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_simple_bench -- 16 24 32
//! ```
//!
//! Each argument `n` is a mesh of n³ cells. `--case cavity` (default) is the lid-driven cube at
//! Re 100; `--case channel` a duct four times as long as it is wide with a uniform inlet, walls and a
//! pressure outlet (Re 100 on the width). With k-ω SST (the all-y+ wall treatment): `--case sst-channel` is a
//! half duct (a wall at the bottom, symmetry planes on the other sides, cells graded towards the wall,
//! Re 4·10⁵ on its length) and `--case sst-plate` TMR's flat plate as `examples/flatplate.rs` has it on
//! 2n × n cells (Re 10⁷ on its length, y+ about 0.5 at n = 80). Options: `--iters N` (the iterations timed, 10; one more
//! is run first to make the pipelines and the AMG hierarchy), `--tight` (both solvers take every linear
//! solve to a normalised residual of 1e-10, 1e-5 in 32 bits, instead of the case's production controls
//! of a tenth for momentum and a hundredth for pressure, and for the turbulence equations a tenth), `--reps R` (repetitions of each kernel in the
//! per-kernel timing, 20), `--no-cpu`, `--no-f32`, `--no-f64`, `--no-kernels`, `--unfused` (the
//! solvers' programs without the fused Krylov kernels and the fused coarse part of the AMG cycle: the
//! dispatch counts of the unfused programs, for comparison; the answers are the same), `--mixed` (one more GPU row in
//! 64-bit numbers, "GPU F64 mixed": the pressure solves with the mixed-precision `DeviceMethod::PcgAmgMixed`, the CG and
//! the residual in 64-bit numbers and only the multigrid cycle in 32-bit numbers, the same tolerances; the host's counts
//! of its iteration are printed for both, and the memory and the model of the bytes of one cycle of the pressure hierarchy).
//!
//! Output: the device and the CPU threads, then per mesh one row for the CPU's iteration and one for each
//! precision of the GPU: milliseconds per iteration (the mean over the timed iterations), the first
//! iteration's (pipelines, hierarchy), the linear iterations of the last (momentum x, y, z / pressure
//! correctors), the continuity residual, and the difference of the fields (U, p and with SST k, ω, ν_t) after
//! the iterations from the CPU's. The device's iteration is split into its phases (each waited for, in one extra iteration), and a
//! table gives the time of every kernel of the iteration's plans (each run `--reps` times in one
//! submission so that the cost of a submission is spread out; the solves are the rest). On a software
//! device (lavapipe) the times mean nothing: the point there is that the answers agree.
//!
//! `--transient` times time steps instead of steady iterations: `--steps N` steps (5; one more is run first
//! to make the pipelines and the AMG hierarchy), each with `--outer M` outer iterations (4; the tolerance is
//! zero, so every step runs all of them, on both solvers), of `--dt` (0.05) with `--scheme euler|bdf2`
//! (bdf2), from the case's start state (the cavity from rest; the SST cases from the free stream). One row per
//! engine: milliseconds per step and per outer iteration, the first step's, and for the device the host's cost
//! of a step (submissions, waits for read-backs, compute passes, dispatches, buffer writes: per step and per
//! outer iteration) and the difference of the fields from the CPU's after the steps.

use fluidcraft_fv::gpu::{self, GpuSimple, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::{Controls, SymSolver};
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::collections::BTreeMap;
use std::time::Instant;

#[derive(Clone, Copy, PartialEq)]
enum Case {
    Cavity,
    Channel,
    SstChannel,
    SstPlate,
}

impl Case {
    fn name(self) -> &'static str {
        match self {
            Case::Cavity => "cavity",
            Case::Channel => "channel",
            Case::SstChannel => "sst-channel",
            Case::SstPlate => "sst-plate",
        }
    }

    fn cells(self, n: usize) -> usize {
        match self {
            Case::SstPlate => (3 * n / 2) * n,
            _ => n * n * n,
        }
    }
}

/// Velocity components, pressure and turbulence fields.
type Fields = (Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>);

fn make(case: Case, n: usize) -> Simple {
    match case {
        Case::Cavity => {
            let mesh = BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3])
                .side(0, "walls", PatchKind::Wall)
                .side(1, "walls", PatchKind::Wall)
                .side(2, "walls", PatchKind::Wall)
                .side(3, "lid", PatchKind::Wall)
                .side(4, "walls", PatchKind::Wall)
                .side(5, "walls", PatchKind::Wall)
                .build()
                .unwrap();
            let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
            Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap()
        }
        Case::Channel => {
            let mesh = BlockMesh::new([n, n, n], [0.0; 3], [4.0, 1.0, 1.0])
                .side(0, "inlet", PatchKind::Patch)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "walls", PatchKind::Wall)
                .side(3, "walls", PatchKind::Wall)
                .side(4, "walls", PatchKind::Wall)
                .side(5, "walls", PatchKind::Wall)
                .build()
                .unwrap();
            let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
            Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap()
        }
        Case::SstChannel => {
            let (l, h, nu) = (4.0, 0.5, 1e-5);
            let mesh = BlockMesh::new([n, n, n], [0.0; 3], [l, h, 0.5])
                .grading([1.0, 40.0, 1.0])
                .side(0, "inlet", PatchKind::Patch)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "wall", PatchKind::Wall)
                .side(3, "top", PatchKind::Symmetry)
                .side(4, "sym", PatchKind::Symmetry)
                .side(5, "sym", PatchKind::Symmetry)
                .build()
                .unwrap();
            let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("wall", FlowBc::Wall([0.0; 3]))];
            let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
            s.set_velocity(|_| [1.0, 0.0, 0.0]);
            s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.05, 10.0, nu), &[]).unwrap();
            s
        }
        Case::SstPlate => {
            let (u, nu, l, h) = (1.0, 1e-7, 2.0, 1.0);
            // first cell height for y+ about 0.5 at x = 1 for n = 80, then geometric growth (as examples/flatplate.rs)
            let gy = 1.0e4 * (80.0 / n as f64).powi(2);
            let mesh = BlockMesh::new_2d(3 * n / 2, n, [0.0, 0.0], [l, h], 0.01)
                .grading([10.0, gy, 1.0])
                .side(0, "inlet", PatchKind::Patch)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "plate", PatchKind::Wall)
                .side(3, "top", PatchKind::Symmetry)
                .build()
                .unwrap();
            let bcs = [("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("plate", FlowBc::Wall([0.0; 3]))];
            let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
            s.set_velocity(|_| [u, 0.0, 0.0]);
            let a2 = (u / 0.2f64).powi(2);
            s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow { k: 9e-9 * a2, omega: 1e-6 * a2 / nu }, &[]).unwrap();
            s
        }
    }
}

/// The name of a row of the GPU's: its precision, and "mixed" for the 64-bit one with the 32-bit multigrid cycle.
fn engine_name(p: Precision, mixed_cycle: bool) -> String {
    format!("GPU {p:?}{}", if mixed_cycle { " mixed" } else { "" })
}

/// The pressure solves of `g` with the mixed-precision solve (the multigrid cycle in 32-bit numbers, the CG in 64-bit
/// numbers) of the same multigrid settings.
fn mix_pressure(g: &mut GpuSimple) {
    if let gpu::DeviceMethod::PcgAmg(s) = g.options.pressure {
        g.options.pressure = gpu::DeviceMethod::PcgAmgMixed(s);
    }
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

fn main() {
    let mut sizes = Vec::new();
    let (mut iters, mut reps) = (10usize, 20usize);
    let (mut cpu_on, mut f32_on, mut f64_on, mut kernels_on, mut tight, mut mixed) = (true, true, true, true, false, false);
    let mut case = Case::Cavity;
    let mut unfused = false;
    let (mut transient, mut steps, mut outer, mut dt, mut scheme) = (false, 5usize, 4usize, 0.05f64, TimeScheme::Bdf2);
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--iters" => {
                iters = val(i).parse().expect("--iters N");
                i += 1
            }
            "--reps" => {
                reps = val(i).parse().expect("--reps R");
                i += 1
            }
            "--case" => {
                case = match val(i).as_str() {
                    "cavity" => Case::Cavity,
                    "channel" => Case::Channel,
                    "sst-channel" => Case::SstChannel,
                    "sst-plate" => Case::SstPlate,
                    s => panic!("--case cavity|channel|sst-channel|sst-plate, not {s}"),
                };
                i += 1
            }
            "--transient" => transient = true,
            "--steps" => {
                steps = val(i).parse().expect("--steps N");
                i += 1
            }
            "--outer" => {
                outer = val(i).parse().expect("--outer M");
                i += 1
            }
            "--dt" => {
                dt = val(i).parse().expect("--dt SECONDS");
                i += 1
            }
            "--scheme" => {
                scheme = match val(i).as_str() {
                    "euler" => TimeScheme::Euler,
                    "bdf2" => TimeScheme::Bdf2,
                    s => panic!("--scheme euler|bdf2, not {s}"),
                };
                i += 1
            }
            "--tight" => tight = true,
            "--no-cpu" => cpu_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            "--no-kernels" => kernels_on = false,
            "--unfused" => unfused = true,
            "--mixed" => mixed = true,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a mesh size, not {n}"))),
        }
        i += 1;
    }
    if sizes.is_empty() {
        sizes = match case {
            Case::SstPlate => vec![40, 80, 160],
            Case::SstChannel => vec![16, 24, 32],
            _ => vec![12, 16, 24],
        };
    }
    let t = Instant::now();
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            println!("no GPU device ({e}); nothing to compare. Try WGPU_BACKEND=vulkan.");
            return;
        }
    };
    println!(
        "GPU: {} (f64 {}, max binding {} MiB, {} storage buffers per stage), opened in {:.2} s; CPU threads {}; {} case, {iters} iterations timed after the first, linear solves {}",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        ctx.limits.max_storage_buffers_per_shader_stage,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads(),
        case.name(),
        if tight { "tight" } else { "with the production controls" }
    );
    let precisions: Vec<Precision> = [(Precision::F64, f64_on && ctx.f64), (Precision::F32, f32_on)].into_iter().filter(|(_, on)| *on).map(|(p, _)| p).collect();
    // the engines: a precision, and with `--mixed` the 64-bit one again with the mixed-precision pressure solve
    let mut engines: Vec<(Precision, bool)> = precisions.iter().map(|&p| (p, false)).collect();
    if mixed {
        match engines.iter().position(|e| e.0 == Precision::F64) {
            Some(at) => engines.insert(at + 1, (Precision::F64, true)),
            None => println!("--mixed needs the 64-bit rows (a device with 64-bit floats, without --no-f64)"),
        }
    }
    if transient {
        let run = Transient { case, sizes: &sizes, steps, outer, dt, scheme, tight, cpu_on, unfused };
        run.go(&ctx, &engines);
        return;
    }
    println!("{:>9} {:>4}  {:<10} {:>10} {:>10} {:>9} {:>14} {:>10} {:>10}   split per iteration (ms)", "cells", "n", "engine", "ms/iter", "1st ms", "setup s", "linear iters", "continuity", "diff");
    for &n in &sizes {
        let controls = |p: Option<Precision>| match (tight, p) {
            (false, _) => None,
            (true, Some(Precision::F32)) => Some(Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 3000 }),
            (true, _) => Some(Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 3000 }),
        };
        // the CPU's fields after the iterations: velocity components, pressure, and k, ω, ν_t with a turbulence model
        // the turbulence equations' matrices hold values over many orders of magnitude (ω of 10⁶ at the wall, 10²
        // outside), which the normalised residual weighs by the large ones: they are solved tighter
        let turb_controls = |p: Option<Precision>| match (tight, p) {
            (false, _) => None,
            (true, Some(Precision::F32)) => Some(Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 }),
            (true, _) => Some(Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }),
        };
        let mut reference: Option<Fields> = None;
        let nc = case.cells(n);
        if cpu_on {
            let mut s = make(case, n);
            if let Some(c) = controls(None) {
                s.linear.momentum = c;
                s.linear.pressure = c;
            }
            let mut times = Vec::new();
            let mut last = None;
            for _ in 0..=iters {
                let t = Instant::now();
                let mut run = || fluidcraft_fv::solve::with_sym_solver(SymSolver::Auto, || s.iterate());
                last = Some(match turb_controls(None) {
                    Some(c) => turbulence::with_transport_controls(c, run),
                    None => run(),
                });
                times.push(t.elapsed().as_secs_f64());
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>10.2} {:>10.2} {:>9} {:>14} {:>10.1e} {:>10}",
                "CPU",
                mean * 1e3,
                times[0] * 1e3,
                "-",
                "-",
                last.unwrap().continuity,
                "-"
            );
            let turb = s.turbulence.as_ref().map(|t| vec![t.k().unwrap().to_vec(), t.omega().unwrap().to_vec(), t.nut().to_vec()]).unwrap_or_default();
            reference = Some(((0..3).map(|i| s.u[i].cells.clone()).collect(), s.p.cells.clone(), turb));
        }
        for &(p, mixed_cycle) in &engines {
            let name = engine_name(p, mixed_cycle);
            let t = Instant::now();
            let mut s = make(case, n);
            if let Some(c) = controls(Some(p)) {
                s.linear.momentum = c;
                s.linear.pressure = c;
            }
            let mut g = match GpuSimple::new(&ctx, &s, p) {
                Ok(g) => g,
                Err(e) => {
                    println!("{nc:>9} {n:>4}  {name:<10} not run: {e}");
                    continue;
                }
            };
            if mixed_cycle {
                mix_pressure(&mut g);
            }
            if unfused {
                g.dev.set_fuse(gpu::Fuse { krylov: false, coarse_rows: 0 });
            }
            if let (Some(c), Some(t)) = (turb_controls(Some(p)), g.turb.as_mut()) {
                t.controls = c;
            }
            let setup = t.elapsed().as_secs_f64();
            let mut times = Vec::new();
            let mut last = None;
            let mut host = gpu::GpuStats::default();
            for k in 0..=iters {
                let before = gpu::stats();
                let t = Instant::now();
                let r = g.try_iterate().expect("iteration");
                times.push(t.elapsed().as_secs_f64());
                if k > 0 {
                    let d = gpu::stats().since(before);
                    host = gpu::GpuStats {
                        submits: host.submits + d.submits,
                        packets: host.packets + d.packets,
                        readbacks: host.readbacks + d.readbacks,
                        passes: host.passes + d.passes,
                        dispatches: host.dispatches + d.dispatches,
                        writes: host.writes + d.writes,
                    };
                }
                last = Some(r);
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            let info = g.last_iteration();
            let diff = reference.as_ref().map(|(u, pr, turb)| {
                let uu = g.velocity().unwrap();
                let du = (0..3).map(|i| maxdiff(&uu[i], &u[i])).fold(0.0, f64::max);
                let dp = maxdiff(&g.pressure().unwrap(), pr);
                let mut d = du.max(dp);
                if let (Some(tg), false) = (g.turb.as_ref(), turb.is_empty()) {
                    d = d.max(maxdiff(&tg.k.cells.download().unwrap(), &turb[0])).max(maxdiff(&tg.omega.cells.download().unwrap(), &turb[1])).max(maxdiff(&tg.eddy_viscosity().unwrap(), &turb[2]));
                }
                format!("{:.1e}", d)
            });
            // the phases, waited for, in one more iteration
            g.profile = true;
            g.iterate();
            let ph = g.phase_times();
            g.profile = false;
            let lin = format!("{:?}/{:?}", info.momentum_iterations, &info.pressure_iterations[..info.pressure_solves]).replace(' ', "");
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>10.2} {:>10.2} {:>9.2} {:>14} {:>10.1e} {:>10}   momentum matrices {:.2}, momentum solves {:.2}, HbyA {:.2}, pressure matrices {:.2}, pressure solves {:.2}, correction {:.2}, turbulence {:.2}",
                name,
                mean * 1e3,
                times[0] * 1e3,
                setup,
                lin,
                last.unwrap().continuity,
                diff.unwrap_or_else(|| "-".into()),
                ph.momentum_assembly * 1e3,
                ph.momentum_solve * 1e3,
                ph.coefficients * 1e3,
                ph.pressure_assembly * 1e3,
                ph.pressure_solve * 1e3,
                ph.correction * 1e3,
                ph.turbulence * 1e3
            );
            let per = |v: u64| v as f64 / iters.max(1) as f64;
            println!(
                "          host per iteration: {:.1} submits, {:.1} read-backs, {:.1} compute passes, {:.0} dispatches, {:.1} buffer writes",
                per(host.submits),
                per(host.readbacks),
                per(host.passes),
                per(host.dispatches),
                per(host.writes)
            );
            if let Some(w) = &g.dev.work {
                let mib = |b: u64| b as f64 / 1048576.0;
                if mixed_cycle {
                    println!(
                        "          AMG: {} dispatches per CG iteration (cycle, conversions and CG); hierarchy {:.2} MiB (+ {:.2} MiB of 32-bit matrix and vectors) in 32-bit numbers, a cycle moves {:.2} MiB (model)",
                        w.mixed_dispatches(),
                        mib(w.mixed_hierarchy_bytes()),
                        mib(w.mixed_workspace_bytes()),
                        mib(w.mixed_cycle_bytes())
                    );
                } else {
                    println!(
                        "          AMG: {} dispatches per CG iteration (cycle and CG); hierarchy {:.2} MiB, a cycle moves {:.2} MiB (model)",
                        w.damg_dispatches(),
                        mib(w.damg_hierarchy_bytes()),
                        mib(w.damg_cycle_bytes())
                    );
                }
                let a = w.amg_times;
                println!(
                    "          last AMG solve: structure {:.2} ms, fill and set-up {:.2}, coarsest inverse {:.2}, iterations {:.2} ms",
                    a.setup * 1e3,
                    a.fill * 1e3,
                    a.inverse * 1e3,
                    a.solve * 1e3
                );
            }
            if kernels_on {
                let mut by_kernel: BTreeMap<String, (f64, usize)> = BTreeMap::new();
                for (_, plan) in g.plans() {
                    for (name, t) in g.dev.time_steps(&plan, reps) {
                        let e = by_kernel.entry(name).or_insert((0.0, 0));
                        e.0 += t;
                        e.1 += 1;
                    }
                }
                let total: f64 = by_kernel.values().map(|v| v.0).sum();
                println!("          kernels of an iteration, {p:?}, {nc} cells (each of {reps} runs in one submission; wall time; the pressure matrix of one corrector):");
                let mut rows: Vec<_> = by_kernel.into_iter().collect();
                rows.sort_by(|a, b| b.1 .0.partial_cmp(&a.1 .0).unwrap());
                for (name, (t, k)) in rows {
                    println!("          {name:<16} {k:>2} x {:>9.3} ms total {:>9.3} ms  ({:.0} %)", t * 1e3 / k as f64, t * 1e3, 100.0 * t / total);
                }
                println!("          {:<16}      {:>9} total {:>9.3} ms", "all but the solves", "", total * 1e3);
            }
        }
    }
}

/// The `--transient` mode: time steps on the CPU and on the device.
struct Transient<'a> {
    case: Case,
    sizes: &'a [usize],
    steps: usize,
    outer: usize,
    dt: f64,
    scheme: TimeScheme,
    tight: bool,
    cpu_on: bool,
    unfused: bool,
}

impl Transient<'_> {
    fn go(&self, ctx: &std::sync::Arc<gpu::GpuContext>, engines: &[(Precision, bool)]) {
        println!(
            "transient: {} steps of {} after the first, {} outer iterations each (no early exit), {:?} time stepping, linear solves {}",
            self.steps,
            self.dt,
            self.outer,
            self.scheme,
            if self.tight { "tight" } else { "with the production controls" }
        );
        println!("{:>9} {:>4}  {:<10} {:>10} {:>12} {:>9} {:>9}  host per step (per outer iteration): submits, read-backs, passes, dispatches, writes", "cells", "n", "engine", "ms/step", "ms/outer", "1st ms", "diff");
        for &n in self.sizes {
            let nc = self.case.cells(n);
            let controls = |p: Option<Precision>| match (self.tight, p) {
                (false, _) => None,
                (true, Some(Precision::F32)) => Some(Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 3000 }),
                (true, _) => Some(Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 3000 }),
            };
            let turb_controls = |p: Option<Precision>| match (self.tight, p) {
                (false, _) => None,
                (true, Some(Precision::F32)) => Some(Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 }),
                (true, _) => Some(Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }),
            };
            let mut reference: Option<Fields> = None;
            if self.cpu_on {
                let mut s = make(self.case, n);
                s.start_transient(self.dt, self.scheme);
                if let Some(c) = controls(None) {
                    s.linear.momentum = c;
                    s.linear.pressure = c;
                }
                let mut times = Vec::new();
                for _ in 0..=self.steps {
                    let t = Instant::now();
                    let mut run = || fluidcraft_fv::solve::with_sym_solver(SymSolver::Auto, || s.step(self.outer, 0.0));
                    match turb_controls(None) {
                        Some(c) => turbulence::with_transport_controls(c, run),
                        None => run(),
                    };
                    times.push(t.elapsed().as_secs_f64());
                }
                let mean = times[1..].iter().sum::<f64>() / self.steps.max(1) as f64;
                println!("{nc:>9} {n:>4}  {:<10} {:>10.2} {:>12.2} {:>9.1} {:>9}  -", "CPU", mean * 1e3, mean * 1e3 / self.outer as f64, times[0] * 1e3, "-");
                let turb = s.turbulence.as_ref().map(|t| vec![t.k().unwrap().to_vec(), t.omega().unwrap().to_vec(), t.nut().to_vec()]).unwrap_or_default();
                reference = Some(((0..3).map(|i| s.u[i].cells.clone()).collect(), s.p.cells.clone(), turb));
            }
            for &(p, mixed_cycle) in engines {
                let name = engine_name(p, mixed_cycle);
                let mut s = make(self.case, n);
                s.start_transient(self.dt, self.scheme);
                if let Some(c) = controls(Some(p)) {
                    s.linear.momentum = c;
                    s.linear.pressure = c;
                }
                let mut g = match GpuSimple::new(ctx, &s, p) {
                    Ok(g) => g,
                    Err(e) => {
                        println!("{nc:>9} {n:>4}  {name:<10} not run: {e}");
                        continue;
                    }
                };
                if mixed_cycle {
                    mix_pressure(&mut g);
                }
                if self.unfused {
                    g.dev.set_fuse(gpu::Fuse { krylov: false, coarse_rows: 0 });
                }
                if let (Some(c), Some(t)) = (turb_controls(Some(p)), g.turb.as_mut()) {
                    t.controls = c;
                }
                let mut times = Vec::new();
                let mut host = gpu::GpuStats::default();
                let mut last = None;
                for k in 0..=self.steps {
                    let before = gpu::stats();
                    let t = Instant::now();
                    last = Some(g.step(self.outer, 0.0).expect("step"));
                    times.push(t.elapsed().as_secs_f64());
                    if k > 0 {
                        let d = gpu::stats().since(before);
                        host = gpu::GpuStats {
                            submits: host.submits + d.submits,
                            packets: host.packets + d.packets,
                            readbacks: host.readbacks + d.readbacks,
                            passes: host.passes + d.passes,
                            dispatches: host.dispatches + d.dispatches,
                            writes: host.writes + d.writes,
                        };
                    }
                }
                let mean = times[1..].iter().sum::<f64>() / self.steps.max(1) as f64;
                let diff = reference.as_ref().map(|(u, pr, turb)| {
                    let uu = g.velocity().unwrap();
                    let du = (0..3).map(|i| maxdiff(&uu[i], &u[i])).fold(0.0, f64::max);
                    let mut d = du.max(maxdiff(&g.pressure().unwrap(), pr));
                    if let (Some(tg), false) = (g.turb.as_ref(), turb.is_empty()) {
                        d = d.max(maxdiff(&tg.k.cells.download().unwrap(), &turb[0])).max(maxdiff(&tg.omega.cells.download().unwrap(), &turb[1])).max(maxdiff(&tg.eddy_viscosity().unwrap(), &turb[2]));
                    }
                    format!("{d:.1e}")
                });
                let per_step = |v: u64| v as f64 / self.steps.max(1) as f64;
                let per_outer = |v: u64| per_step(v) / self.outer as f64;
                println!(
                    "{nc:>9} {n:>4}  {:<10} {:>10.2} {:>12.2} {:>9.1} {:>9}  {:.1} ({:.1}), {:.1} ({:.1}), {:.1} ({:.1}), {:.0} ({:.0}), {:.1} ({:.1}); Courant {:.2}",
                    name,
                    mean * 1e3,
                    mean * 1e3 / self.outer as f64,
                    times[0] * 1e3,
                    diff.unwrap_or_else(|| "-".into()),
                    per_step(host.submits),
                    per_outer(host.submits),
                    per_step(host.readbacks),
                    per_outer(host.readbacks),
                    per_step(host.passes),
                    per_outer(host.passes),
                    per_step(host.dispatches),
                    per_outer(host.dispatches),
                    per_step(host.writes),
                    per_outer(host.writes),
                    last.unwrap().courant
                );
            }
        }
    }
}
