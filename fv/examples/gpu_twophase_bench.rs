//! Benchmark: time steps of the two-phase free-surface flow (`TwoPhase::step`: the phase fraction, the mixture, the
//! momentum equations, the PISO pressure correctors, with k-ω SST on the walls when asked) on the CPU and on the GPU,
//! in 64-bit and 32-bit numbers, on a dam-break tank in two or three dimensions.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_twophase_bench -- 100 224
//! ```
//!
//! Each argument `n` is a mesh: with `--case tank2d` (default) `2n × n` cells (n = 224 is 100 000 cells, n = 700 is 1 million),
//! with `--case tank3d` `n × n × n` (n = 46 is 100 000, n = 100 is 1 million), with `--case kcs` the KCS pattern of the
//! `gpu_twophase_kcs` tests: a box body in a tank (octree mesh: hexahedra and polyhedra, refined at the hull and in a band at the free
//! surface, two prism layers on the hull, a wet and a dry hull patch), an inlet, a hydrostatic outlet, slip floor and sides,
//! damping zones, level gravity, k-ω SST with the all-y+ wall treatment and the non-orthogonal corrector, like the `kcs`
//! example (`n` is the number of base cells over the height of the tank: 4 is the test's 2 000 cells, a cell size of a
//! fifth at the base, 12 is about 60 000; the cells of the layers and the band follow). The tank is closed at the sides and the
//! floor and open to the atmosphere on the top, a column of water at the left wall (0.4 of the length, 0.6 of the height)
//! collapses, with the plain gravity flux on both solvers (`Settings::level_gravity` off) or, with `--level`, the level
//! gravity (the CPU's `level_gravity_flux`, `GpuLevelGravity` on the device). The time step is the one a gravity-wave Courant number of `--co` (0.3) gives. Options:
//! `--steps N` (the steps timed, 5; one more is run first to make the pipelines and the multigrid hierarchy), `--sst` (k-ω SST
//! with the wall law on the walls), `--predictor`, `--correctors K` (3), `--non-orth K` (0), `--scheme euler|bdf2` (bdf2),
//! `--tight` (both solvers take every linear solve to a normalised residual of 1e-10, 1e-5 in 32 bits, instead of the
//! production controls: the pressure correctors before the last and the predictor stop at a hundredth of the
//! residual they started from, the last corrector at the tolerance, the turbulence equations at a tenth), `--cg` (the
//! pressure equation with the Jacobi-preconditioned CG instead of the multigrid cycle), `--no-cpu`, `--no-f32`,
//! `--no-f64`, `--des sst-des|sst-ddes|sst-iddes` (a detached-eddy simulation on the k-ω SST model in place of the plain
//! SST: its hybrid convection scheme, `TwoPhase::enable_turbulence_with`; the time scale of that scheme is the tank's height
//! over the speed a column of that height falls with, the hull's length over the speed in the KCS pattern), `--kernels` (after the timed steps, the counts of a step kernel by kernel: the dispatches and the modelled
//! bytes of every phase and of every kernel in the plans of a profiled step, and, with the replay method of `gpu_simple_bench`, the
//! wall time of each kernel: every dispatch of the plans a step runs is repeated `--reps` times (20) in one
//! submission and the time is divided, then multiplied by how often a step runs the plan; `--no-timing` leaves the
//! replay out), `--mixed` (one more GPU row in 64-bit numbers, "GPU F64 mixed": the pressure solves with the mixed-precision
//! `DeviceMethod::PcgAmgMixed`, the CG and the residual in 64-bit numbers and only the multigrid cycle in 32-bit numbers, the
//! same tolerances; its row has, besides the counts, the memory of the pressure hierarchy and the model of the bytes of one
//! cycle for both; ignored with `--cg`).
//!
//! Output: the device and the CPU threads, then per mesh one row for the CPU's step and one for each precision of
//! the GPU: milliseconds per step (the mean over the timed steps), the first step's (pipelines, hierarchy), the linear
//! iterations of the pressure solves of the last step, the difference of the fields (U, p_rgh, α) after the steps from the
//! CPU's, the host's cost of a step (submissions, waits for read-backs, compute passes, dispatches, buffer writes) and the
//! phases of one more step, each waited for (so the sum is longer than a step: the merged submissions overlap them). On a
//! software device (lavapipe) the times mean nothing: the point there is that the answers agree.

use fluidcraft_fv::gpu::{self, DeviceMethod, GpuTwoPhase, GpuTwoPhaseOptions, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{self, des, Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{DampingZone, Phases, Settings};
use fluidcraft_fv::vof::scale::ScaleSettings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, FreeSurfaceBand, OctreeSpec, Surface};
use fluidcraft_mesh::{PatchKind, PolyMesh, V3};
use std::collections::BTreeMap;
use std::time::Instant;

#[derive(Clone, Copy, PartialEq)]
enum Case {
    Tank2d,
    Tank3d,
    Kcs,
}

impl Case {
    /// The cells of the mesh `n` asks for (the KCS mesh is counted by making it).
    fn cells(self, n: usize) -> usize {
        match self {
            Case::Tank2d => 2 * n * n,
            Case::Tank3d => n * n * n,
            Case::Kcs => kcs_mesh(n).n_cells(),
        }
    }
}

struct Options {
    case: Case,
    steps: usize,
    co: f64,
    sst: bool,
    /// a detached-eddy simulation on the SST model (its variant) in place of the plain SST
    des: Option<(Model, &'static str)>,
    predictor: bool,
    correctors: usize,
    non_orth: usize,
    scheme: TimeScheme,
    tight: bool,
    cg: bool,
    level: bool,
    kernels: bool,
    timing: bool,
    reps: usize,
}

const G: f64 = 9.81;

// ---- the KCS pattern (as in tests/gpu_twophase_kcs.rs) ------------------------------------------------------------

const KCS_LEVEL: f64 = 0.5;
const KCS_SPEED: f64 = 0.5;

/// The triangles of the box `lo..hi`, normals out.
fn box_triangles(lo: V3, hi: V3) -> Vec<[V3; 3]> {
    let c = |x: usize, y: usize, z: usize| [[lo[0], hi[0]][x], [lo[1], hi[1]][y], [lo[2], hi[2]][z]];
    let faces: [([V3; 4], V3); 6] = [
        ([c(0, 0, 0), c(0, 1, 0), c(0, 1, 1), c(0, 0, 1)], [-1.0, 0.0, 0.0]),
        ([c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], [1.0, 0.0, 0.0]),
        ([c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], [0.0, -1.0, 0.0]),
        ([c(0, 1, 0), c(1, 1, 0), c(1, 1, 1), c(0, 1, 1)], [0.0, 1.0, 0.0]),
        ([c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0)], [0.0, 0.0, -1.0]),
        ([c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], [0.0, 0.0, 1.0]),
    ];
    let mut t = Vec::new();
    for (q, out) in faces {
        let (a, b, d) = (q[0], q[1], q[3]);
        let n = [(b[1] - a[1]) * (d[2] - a[2]) - (b[2] - a[2]) * (d[1] - a[1]), (b[2] - a[2]) * (d[0] - a[0]) - (b[0] - a[0]) * (d[2] - a[2]), (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0])];
        let q = if n[0] * out[0] + n[1] * out[1] + n[2] * out[2] > 0.0 { q } else { [q[3], q[2], q[1], q[0]] };
        t.push([q[0], q[1], q[2]]);
        t.push([q[0], q[2], q[3]]);
    }
    t
}

/// A tank 2.4 x 0.8 x 0.8 m with a box body 0.6 x 0.4 x 0.4 m that pierces the water surface at `KCS_LEVEL`, base cells of
/// `0.8 / n` m (the test's 0.2 m for n = 4), the hull refined to half of it, a band of a quarter of it in height at the free
/// surface, two prism layers on the wet hull.
fn kcs_mesh(n: usize) -> PolyMesh {
    let base = 0.8 / n as f64;
    let tris = box_triangles([0.8, 0.2, 0.2], [1.4, 0.6, 0.6]);
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [2.4, 0.8, 0.8], base);
    spec.buffer_layers = 1;
    spec.surfaces.push(Surface { name: "hull".into(), triangles: tris, size: Some(base / 2.0), remove_inside: true });
    spec.band = Some(FreeSurfaceBand { z: KCS_LEVEL, half_thickness: base / 2.0, dz: base / 4.0, dx: base / 2.0, horizontal: None, wave_height: 0.0 });
    spec.band_flat_outside = true;
    let mesh = generate(&spec).expect("octree mesh").mesh;
    let mesh = mesh.split_patch("hull", "hull-dry", |c| c[2] > KCS_LEVEL + 0.02).expect("split the hull");
    let spec = LayerSpec { patches: vec!["hull".into()], layers: 2, first: 0.004 * base / 0.2, ratio: 1.3, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 89.0 };
    match add_layers(&mesh, &spec) {
        Ok((m, _)) => m,
        Err(e) => {
            eprintln!("no prism layers: {e}");
            mesh
        }
    }
}

fn kcs_case(o: &Options, n: usize, p: Option<Precision>) -> (TwoPhase, f64) {
    let phases = Phases { rho_water: 999.5, rho_air: 1.225, mu_water: 1e-6 * 999.5, mu_air: 1.79e-5 };
    let mut settings = Settings {
        phases,
        gravity: [0.0, 0.0, -9.80665],
        level_gravity: o.level,
        time_scheme: o.scheme,
        correctors: o.correctors,
        non_orth_correctors: o.non_orth,
        momentum_predictor: o.predictor,
        ..Settings::default()
    };
    if o.tight {
        settings.pressure_tolerance = if p == Some(Precision::F32) { 2e-6 } else { 1e-12 };
        settings.corrector_rel_tol = 0.0;
        settings.predictor_rel_tol = 0.0;
        settings.pressure_final_rel_tol = 0.0;
    }
    let u = [-KCS_SPEED, 0.0, 0.0];
    let bcs = [
        ("domain/x+", FreeSurfaceBc::InletLevel { velocity: u, level: KCS_LEVEL }),
        ("domain/x-", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: KCS_LEVEL }),
        ("domain/y-", FreeSurfaceBc::Slip),
        ("domain/y+", FreeSurfaceBc::Slip),
        ("domain/z-", FreeSurfaceBc::Slip),
        ("domain/z+", FreeSurfaceBc::Atmosphere(0.0)),
        ("hull", FreeSurfaceBc::Wall([0.0; 3])),
        ("hull-dry", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut s = TwoPhase::new(FvMesh::new(kcs_mesh(n)), &bcs, settings).expect("the case");
    s.set_calm_water(KCS_LEVEL);
    s.set_patch_velocity("domain/x+", u);
    s.set_damping_target(u);
    s.add_damping_zone(DampingZone { start: [0.8, 0.0, 0.0], direction: [-1.0, 0.0, 0.0], length: 0.8, strength: 4.0 });
    s.add_damping_zone(DampingZone { start: [0.0, 0.5, 0.0], direction: [0.0, 1.0, 0.0], length: 0.3, strength: 4.0 });
    let inflow = Inflow::from_intensity(KCS_SPEED, 0.01, 10.0, 1e-6);
    match o.des {
        // the hull's length over the speed is the flow's time scale for the blend of the DES's convection
        Some((m, _)) => s.enable_turbulence_with(m, WallTreatment::AllYPlus, inflow, &[], &ScaleSettings { time_scale: Some(0.6 / KCS_SPEED), ..Default::default() }).expect("DES"),
        None => s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, inflow, &[]).expect("SST"),
    }
    // the time step of a flow Courant number of `co` at the hull's cells (a quarter of the base cell) at the inlet speed
    // and the waves' speed
    let dx = 0.8 / n as f64 / 4.0;
    (s, o.co * dx / (KCS_SPEED + (9.80665f64 * 0.1).sqrt()))
}

fn make(o: &Options, n: usize, p: Option<Precision>) -> (TwoPhase, f64) {
    if o.case == Case::Kcs {
        return kcs_case(o, n, p);
    }
    let (lx, ly) = (2.0, 1.0);
    let mesh = match o.case {
        Case::Kcs => unreachable!(),
        Case::Tank2d => BlockMesh::new_2d(2 * n, n, [0.0, 0.0], [lx, ly], lx / (2 * n) as f64)
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "atmosphere", PatchKind::Patch),
        Case::Tank3d => BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3])
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "atmosphere", PatchKind::Patch)
            .side(4, "walls", PatchKind::Wall)
            .side(5, "walls", PatchKind::Wall),
    }
    .build()
    .unwrap();
    let dx = match o.case {
        Case::Tank2d => ly / n as f64,
        _ => 1.0 / n as f64,
    };
    let mut settings = Settings {
        level_gravity: o.level,
        time_scheme: o.scheme,
        correctors: o.correctors,
        non_orth_correctors: o.non_orth,
        momentum_predictor: o.predictor,
        ..Settings::default()
    };
    if o.tight {
        settings.pressure_tolerance = if p == Some(Precision::F32) { 1e-5 } else { 1e-10 };
        settings.corrector_rel_tol = 0.0;
        settings.predictor_rel_tol = 0.0;
        settings.pressure_final_rel_tol = 0.0;
    }
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    let (cx, cy) = match o.case {
        Case::Tank2d => (0.4 * lx, 0.6 * ly),
        _ => (0.4, 0.6),
    };
    s.set_water(|x| x[0] < cx && x[1] < cy);
    if let Some((m, _)) = o.des {
        // the column's height over the speed it falls with is the flow's time scale for the blend of the DES's convection
        let settings = ScaleSettings { time_scale: Some(ly / (G * ly).sqrt()), ..Default::default() };
        s.enable_turbulence_with(m, WallTreatment::AllYPlus, Inflow { k: 1e-4, omega: 50.0 }, &[], &settings).unwrap();
    } else if o.sst {
        s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow { k: 1e-4, omega: 50.0 }, &[]).unwrap();
    }
    // the time step of a gravity-wave Courant number: dt = co dx / sqrt(g H)
    let dt = o.co * dx / (G * ly).sqrt();
    (s, dt)
}

/// The CPU's state after the steps: u, p_rgh, α.
type Reference = (Vec<Vec<f64>>, Vec<f64>, Vec<f64>);

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

fn transport_controls(tight: bool, p: Option<Precision>) -> Option<Controls> {
    match (tight, p) {
        (false, _) => None,
        (true, Some(Precision::F32)) => Some(Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 }),
        (true, _) => Some(Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }),
    }
}

fn main() {
    let mut sizes = Vec::new();
    let mut o = Options { case: Case::Tank2d, steps: 5, co: 0.3, sst: false, des: None, predictor: false, correctors: 3, non_orth: 0, scheme: TimeScheme::Bdf2, tight: false, cg: false, level: false, kernels: false, timing: true, reps: 20 };
    let (mut cpu_on, mut f32_on, mut f64_on, mut mixed) = (true, true, true, false);
    let (mut plain, mut non_orth_given) = (false, false);
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut value = |what: &str| args.next().unwrap_or_else(|| panic!("{what} needs a value"));
        match a.as_str() {
            "--case" => {
                o.case = match value("--case").as_str() {
                    "tank2d" => Case::Tank2d,
                    "tank3d" => Case::Tank3d,
                    "kcs" => Case::Kcs,
                    c => panic!("unknown case {c}: tank2d, tank3d or kcs"),
                }
            }
            "--steps" => o.steps = value("--steps").parse().unwrap(),
            "--co" => o.co = value("--co").parse().unwrap(),
            "--correctors" => o.correctors = value("--correctors").parse().unwrap(),
            "--non-orth" => {
                o.non_orth = value("--non-orth").parse().unwrap();
                non_orth_given = true;
            }
            "--plain" => plain = true,
            "--kernels" => o.kernels = true,
            "--no-timing" => o.timing = false,
            "--reps" => o.reps = value("--reps").parse().unwrap(),
            "--level" => o.level = true,
            "--scheme" => {
                o.scheme = match value("--scheme").as_str() {
                    "euler" => TimeScheme::Euler,
                    "bdf2" => TimeScheme::Bdf2,
                    c => panic!("unknown scheme {c}: euler or bdf2"),
                }
            }
            "--sst" => o.sst = true,
            "--des" => {
                o.des = Some(match value("--des").as_str() {
                    "sst-des" => (Model::SstDes(des::Variant::Des), "SST-DES"),
                    "sst-ddes" => (Model::SstDes(des::Variant::Ddes), "SST-DDES"),
                    "sst-iddes" => (Model::SstDes(des::Variant::Iddes), "SST-IDDES"),
                    other => panic!("--des wants sst-des, sst-ddes or sst-iddes (the others stay on the CPU under a free surface), not {other:?}"),
                });
                o.sst = true;
            }
            "--predictor" => o.predictor = true,
            "--tight" => o.tight = true,
            "--cg" => o.cg = true,
            "--mixed" => mixed = true,
            "--no-cpu" => cpu_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("unknown argument {n}"))),
        }
    }
    if sizes.is_empty() {
        sizes = if o.case == Case::Kcs { vec![4] } else { vec![32, 64] };
    }
    if o.case == Case::Kcs {
        // the kcs example's settings: SST, level gravity (unless --plain), one non-orthogonal corrector
        o.sst = true;
        o.level = !plain;
        if !non_orth_given {
            o.non_orth = 1;
        }
    }
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            println!("no GPU adapter: {e}");
            return;
        }
    };
    println!("GPU: {} (f64 {}); CPU threads: {}", ctx.adapter_name, ctx.f64, std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    let mut precisions = Vec::new();
    if f64_on && ctx.f64 {
        precisions.push(Precision::F64);
    }
    if f32_on {
        precisions.push(Precision::F32);
    }
    println!(
        "{} steps of a gravity-wave Courant number {} after the first, {:?} time stepping, {} correctors, {} non-orthogonal, predictor {}, SST {}{}, linear solves {}, pressure {}",
        o.steps,
        o.co,
        o.scheme,
        o.correctors,
        o.non_orth,
        o.predictor,
        o.sst,
        o.des.map(|d| format!(" ({})", d.1)).unwrap_or_default(),
        if o.tight { "tight" } else { "with the production controls" },
        if o.cg { "Jacobi CG" } else { "CG with the multigrid cycle" }
    );
    // the engines: a precision, and with `--mixed` the 64-bit one again with the mixed-precision pressure solve
    let mut engines: Vec<(Precision, bool)> = precisions.iter().map(|&p| (p, false)).collect();
    if mixed && o.cg {
        println!("--mixed has no effect with --cg: the mixed-precision solve is a multigrid one");
    } else if mixed && precisions.contains(&Precision::F64) {
        let at = engines.iter().position(|e| e.0 == Precision::F64).unwrap();
        engines.insert(at + 1, (Precision::F64, true));
    } else if mixed {
        println!("--mixed needs the 64-bit rows (a device with 64-bit floats, without --no-f64)");
    }
    println!("{:>9} {:>5}  {:<10} {:>10} {:>9} {:>14} {:>9}  host per step: submits, read-backs, passes, dispatches, writes; phases of a waited step (ms)", "cells", "n", "engine", "ms/step", "1st ms", "p iterations", "diff");
    for &n in &sizes {
        let nc = o.case.cells(n);
        let mut reference: Option<Reference> = None;
        if cpu_on {
            let (mut s, dt) = make(&o, n, None);
            let mut times = Vec::new();
            let mut iters = 0;
            for _ in 0..=o.steps {
                let t = Instant::now();
                let mut run = || s.step(dt);
                let r = match transport_controls(o.tight, None) {
                    Some(c) => turbulence::with_transport_controls(c, run),
                    None => run(),
                };
                iters = r.pressure_iterations;
                times.push(t.elapsed().as_secs_f64());
            }
            let mean = times[1..].iter().sum::<f64>() / o.steps.max(1) as f64;
            println!("{nc:>9} {n:>5}  {:<10} {:>10.2} {:>9.1} {:>14} {:>9}", "CPU", mean * 1e3, times[0] * 1e3, iters, "-");
            reference = Some(((0..3).map(|i| s.u[i].cells.clone()).collect(), s.p_rgh.cells.clone(), s.alpha.cells.clone()));
        }
        for &(p, mixed_cycle) in &engines {
            let (s, dt) = make(&o, n, Some(p));
            let pressure = if o.cg { DeviceMethod::Pcg } else { DeviceMethod::amg(mixed_cycle) };
            let name = format!("GPU {p:?}{}", if mixed_cycle { " mixed" } else { "" });
            let mut g = match GpuTwoPhase::with_options(&ctx, &s, p, GpuTwoPhaseOptions { pressure, ..GpuTwoPhaseOptions::default() }) {
                Ok(g) => g,
                Err(e) => {
                    println!("{nc:>9} {n:>5}  {name:<10} not run: {e}");
                    continue;
                }
            };
            if let (Some(c), Some(t)) = (transport_controls(o.tight, Some(p)), g.turb.as_mut()) {
                t.controls = c;
            }
            let mut times = Vec::new();
            let mut host = gpu::GpuStats::default();
            let mut iters = 0;
            for k in 0..=o.steps {
                let before = gpu::stats();
                let t = Instant::now();
                let r = g.step(dt);
                times.push(t.elapsed().as_secs_f64());
                iters = r.pressure_iterations;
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
            let mean = times[1..].iter().sum::<f64>() / o.steps.max(1) as f64;
            let diff = reference.as_ref().map(|(u, pr, a)| {
                // the components against the largest of any (the cross-flow of a symmetric case is round-off)
                let uu = g.velocity().unwrap();
                let scale = u.iter().flat_map(|c| c.iter().map(|v| v.abs())).fold(1e-300, f64::max);
                let du = (0..3).map(|i| uu[i].iter().zip(&u[i]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
                let dp = maxdiff(&g.pressure().unwrap(), pr);
                let da = g.alpha_cells().unwrap().iter().zip(a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
                format!("{:.1e}", du.max(dp).max(da))
            });
            // the phases, waited for, in one more step
            g.profile = true;
            let before = gpu::stats();
            g.step(dt);
            let profiled = gpu::stats().since(before);
            let ph = g.phase_times();
            g.profile = false;
            let per = |v: u64| v as f64 / o.steps.max(1) as f64;
            println!(
                "{nc:>9} {n:>5}  {:<10} {:>10.2} {:>9.1} {:>14} {:>9}  {:.1}, {:.1}, {:.1}, {:.0}, {:.1}; α {:.2}, momentum matrices {:.2}, momentum solves {:.2}, pressure matrices {:.2}, pressure solves {:.2}, correction {:.2}, turbulence {:.2}",
                name,
                mean * 1e3,
                times[0] * 1e3,
                iters,
                diff.unwrap_or_else(|| "-".into()),
                per(host.submits),
                per(host.readbacks),
                per(host.passes),
                per(host.dispatches),
                per(host.writes),
                ph.alpha * 1e3,
                ph.momentum_assembly * 1e3,
                ph.momentum_solve * 1e3,
                ph.pressure_assembly * 1e3,
                ph.pressure_solve * 1e3,
                ph.correction * 1e3,
                ph.turbulence * 1e3
            );
            if o.kernels {
                kernel_report(&mut g, &o, nc, &name, profiled);
            }
            if !o.cg && p == Precision::F64 {
                // the pressure hierarchy: its memory and the model of the bytes one cycle reads and writes
                if let Some(w) = g.dev.work.as_ref() {
                    let mib = |b: u64| b as f64 / 1048576.0;
                    if mixed_cycle {
                        println!(
                            "{:>9} {:>5}  {:<10} pressure hierarchy {:.2} MiB (+ {:.2} MiB of 32-bit matrix and vectors) in 32-bit numbers, a cycle moves {:.2} MiB (model), {} dispatches an iteration",
                            "", "", "", mib(w.mixed_hierarchy_bytes()), mib(w.mixed_workspace_bytes()), mib(w.mixed_cycle_bytes()), w.mixed_dispatches()
                        );
                    } else {
                        println!(
                            "{:>9} {:>5}  {:<10} pressure hierarchy {:.2} MiB in 64-bit numbers, a cycle moves {:.2} MiB (model), {} dispatches an iteration",
                            "", "", "", mib(w.damg_hierarchy_bytes()), mib(w.damg_cycle_bytes()), w.damg_dispatches()
                        );
                    }
                }
            }
        }
    }
}

/// The kernels of a step: the dispatches and the modelled bytes of each phase and each kernel of the profiled step's plans,
/// and the wall time of each kernel by the replay method (every dispatch of the plans a step runs repeated `--reps` times in
/// one submission, the time divided and multiplied by how often a step runs the plan).
fn kernel_report(g: &mut GpuTwoPhase, o: &Options, nc: usize, name: &str, profiled: gpu::GpuStats) {
    let mib = |b: u64| b as f64 / 1048576.0;
    let phases = g.phase_kernels();
    println!("          kernels of a step, {name}, {nc} cells (a profiled step; the bytes are the model of `FvDevice::traffic`: every bound array once, no cache):");
    let (mut plan_dispatches, mut plan_bytes, mut plan_copies) = (0u64, 0u64, 0u64);
    let mut by_kernel: BTreeMap<&'static str, gpu::KernelStat> = BTreeMap::new();
    for (phase, ks) in &phases {
        let (mut d, mut b, mut c) = (0u64, 0u64, 0u64);
        for (kn, st) in ks {
            if *kn == gpu::COPY_NAME {
                c += st.dispatches;
            } else {
                d += st.dispatches;
            }
            b += st.bytes();
            let e = by_kernel.entry(kn).or_default();
            e.dispatches += st.dispatches;
            e.read += st.read;
            e.written += st.written;
        }
        println!("          {phase:<20} {d:>6} dispatches {c:>4} copies {:>10.1} MiB", mib(b));
        plan_dispatches += d;
        plan_copies += c;
        plan_bytes += b;
    }
    println!(
        "          {:<20} {plan_dispatches:>6} dispatches {plan_copies:>4} copies {:>10.1} MiB; the step's dispatches in all: {} (so {} are the pressure solves' programs)",
        "all plans",
        mib(plan_bytes),
        profiled.dispatches,
        profiled.dispatches.saturating_sub(plan_dispatches)
    );
    // the replay
    let mut time: BTreeMap<String, f64> = BTreeMap::new();
    if o.timing {
        match g.plans() {
            Ok(plans) => {
                for (_, plan, runs) in plans {
                    for (kn, t) in g.dev.time_steps(&plan, o.reps) {
                        *time.entry(kn).or_insert(0.0) += t * runs as f64;
                    }
                }
            }
            Err(e) => println!("          no replay: {e}"),
        }
    }
    let total_t: f64 = time.values().sum();
    let mut rows: Vec<(&'static str, gpu::KernelStat)> = by_kernel.into_iter().collect();
    if total_t > 0.0 {
        rows.sort_by(|a, b| time.get(b.0).unwrap_or(&0.0).partial_cmp(time.get(a.0).unwrap_or(&0.0)).unwrap());
    } else {
        rows.sort_by_key(|r| std::cmp::Reverse(r.1.bytes()));
    }
    println!("          {:<18} {:>6} {:>10} {:>10} {:>9} {:>6} {:>9}", "kernel", "n", "MiB model", "ms replay", "% time", "GB/s", "us each");
    for (kn, st) in rows {
        let t = time.get(kn).copied().unwrap_or(0.0);
        let gbs = if t > 0.0 { st.bytes() as f64 / t / 1e9 } else { 0.0 };
        let each = if t > 0.0 && st.dispatches > 0 { t / st.dispatches as f64 * 1e6 } else { 0.0 };
        println!("          {kn:<18} {:>6} {:>10.1} {:>10.3} {:>8.1}% {:>6.0} {:>9.1}", st.dispatches, mib(st.bytes()), t * 1e3, if total_t > 0.0 { 100.0 * t / total_t } else { 0.0 }, gbs, each);
    }
    if total_t > 0.0 {
        println!("          {:<18} {:>6} {:>10.1} {:>10.3}  (all kernels of the plans; the solvers' programs not included)", "total", plan_dispatches + plan_copies, mib(plan_bytes), total_t * 1e3);
    }
}
