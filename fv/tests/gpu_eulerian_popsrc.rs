// SPDX-License-Identifier: AGPL-3.0-or-later
//! The break-up and coalescence of the population balance on the device (`GpuTwoFluid`, work package E7) against the CPU's (`PopBal::sources`,
//! `TwoFluid::population_step`): the dissipation rate from the turbulence model's fields, Prince and Blanch's and the constant coalescence, Luo and
//! Svendsen's and the constant break-up, the adaptive inner loop and the fixed-pivot distribution of the new bubbles.
//!
//! * S1, the kernel alone, cell by cell, from the same classes, dissipation rate and step (`GpuTwoFluid::sources_sweep` and `PopBal::sources`): each
//!   kernel alone and the two turbulent ones together, 6 to 40 classes, dissipation rates from 1e-4 to 50 W/kg, volume fractions from 1e-9 to 0.4,
//!   steps from 1e-4 to 1 s, classes of random shares, with cells whose volume sits in one end class, cells of volume fractions below the 1e-12
//!   under which the host leaves a cell alone, cells without a dissipation rate (left alone where a turbulent kernel needs one), classes smaller than
//!   Luo and Svendsen's eddies (their break-up is off), the inner loop's guard of 400 steps (rates that ask for thousands), the floor of the
//!   dissipation rate and the volume scale of the bubbles (the hook of the expansion of the gas, work package E9);
//! * S2, the stage: the state of the CPU's column after some steps loaded onto the device, then `population_sources` against the host's
//!   `population_step` (the dissipation rate from the turbulence's k and eddy viscosity, the sources, the Sauter diameter);
//! * the exact solutions again, on the device: the gas volume and the growth of the bubbles by coalescence alone and the number and the size of the
//!   bubbles by break-up alone (the second round's tests), Smoluchowski's constant kernel and McCoy and Madras's constant frequency (the validation
//!   cases), each also against the CPU's run;
//! * S3, runs on both sides: the k-omega SST column with both turbulent kernels and a sparger whose bubbles fall between two classes;
//! * what the sources cost: the submissions and read-backs of a step are those of the column without them, and the dispatches they add;
//! * the 32-bit decision of the work package.
//!
//! Skipped (with a message) where there is no adapter; the tests that need 64-bit floats in shaders are skipped where there are none. On a machine
//! without a GPU run them on a software Vulkan device, in release mode (the CPU solver they are compared with is slow in debug mode):
//! `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv --features gpu --test
//! gpu_eulerian_popsrc -- --test-threads=1 --nocapture`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian_pop::{Breakup, Coalescence};
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::popbal::{self, PopBal, PopSettings};
use fluidcraft_fv::eulerian::{Ledger, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{
    self, widest_kernel, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS,
};
use fluidcraft_fv::solve::{AmgSettings, Controls};
use fluidcraft_fv::turbulence::with_transport_controls;
use fluidcraft_fv::ScalarField;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::{Arc, Mutex, MutexGuard};

// ---- the cases ----------------------------------------------------------------------------------------------------------------------------

/// A 2-D box `w` x `h` m of `nx` x `ny` cells: sides "left", "right", "bottom", "top", all walls.
fn column(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// The bubble columns' mesh: 8 x 32 cells, 8 x 10 mm each, 256 cells.
fn column_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 32, 0.08, 0.32)
}

/// The mesh of the stage tests: 8 x 16 cells of 10 mm.
fn stage_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 16, 0.08, 0.16)
}

/// The closed box of the exact solutions: 4 x 4 cells of 10 mm, walls all round.
fn closed_box() -> fluidcraft_mesh::PolyMesh {
    column(4, 4, 0.04, 0.04)
}

/// Water at rest under gravity `gravity` with the Eulerian model `eulerian` and the boundaries `boundaries`, with the turbulence model `turbulence`.
fn setup_with(eulerian: Value, boundaries: Value, turbulence: &str, gravity: [f64; 3]) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": turbulence,
                     "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

/// `initial` of 3 mm air bubbles in the water to start with and the population `population` (the lift and the wall lubrication none unless `lateral`).
fn air(initial: f64, population: Value, lateral: bool) -> Value {
    let mut phase = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": initial});
    if !lateral {
        phase["interaction"] = json!({"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}});
    }
    json!({"phases": [phase], "population": population})
}

/// The superficial gas velocity of the sparger.
const JG: f64 = 0.005;

/// A sparger in the floor: gas only, at `jg`, with bubbles of `diameter` m when it has its own.
fn sparger(jg: f64, diameter: Option<f64>) -> Value {
    let mut gas = json!({"phase": "Air", "fraction": 1.0, "velocity": [0.0, jg, 0.0]});
    if let Some(d) = diameter {
        gas["diameter"] = json!(d);
    }
    json!({"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0], "eulerian": {"type": "inflow", "phases": [gas]}})
}

fn outlet_top() -> Value {
    json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
}

fn side_walls() -> Value {
    json!({"name": "Walls", "surfaces": ["left", "right"], "type": "wall"})
}

/// The sparger's bubbles of the columns: 7 mm, between classes 7 (6.04 mm) and 8 (7.37 mm) of the ten classes from 1.5 to 9 mm.
const SPARGER_DIAMETER: f64 = 0.007;

/// The population of the columns: `classes` classes from 1.5 to 9 mm, the kernels `breakup` and `coalescence`, the floor of the dissipation rate.
fn population(classes: usize, breakup: Value, coalescence: Value, floor: f64) -> Value {
    json!({"classes": classes, "smallest": 0.0015, "largest": 0.009, "breakup": breakup, "coalescence": coalescence, "dissipation_floor": floor})
}

/// The k-omega SST column of the fourth work package (the lift force and Antal's lubrication automatic, 1 % of 3 mm bubbles to start with, the sparger of
/// 7 mm bubbles, a pressure outlet) with the population `pop`.
fn sst_column(pop: Value) -> Setup {
    setup_with(air(0.01, pop, true), json!([sparger(JG, Some(SPARGER_DIAMETER)), side_walls(), outlet_top()]), "k_omega_sst", [0.0, -9.80665, 0.0])
}

/// The laminar bubble column with the population `pop`.
fn laminar_column(pop: Value) -> Setup {
    setup_with(air(0.02, pop, false), json!([sparger(JG, Some(SPARGER_DIAMETER)), side_walls(), outlet_top()]), "laminar", [0.0, -9.80665, 0.0])
}

/// The closed box without gravity of the exact solutions: walls all round, laminar.
fn still_box(eulerian: Value) -> Setup {
    setup_with(eulerian, json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]), "laminar", [0.0, 0.0, 0.0])
}

// ---- the device ---------------------------------------------------------------------------------------------------------------------------

/// One test at a time on the device (the cases share it, and software Vulkan has few cores).
fn serial() -> MutexGuard<'static, ()> {
    static LOCK: Mutex<()> = Mutex::new(());
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) => {
            println!("GPU: {} (64-bit numbers in shaders: {})", c.adapter_name, c.f64);
            Some(c)
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

/// The device, when it has 64-bit floats in shaders (for the tests of the 64-bit path).
fn device64() -> Option<Arc<GpuContext>> {
    let c = device()?;
    if c.f64 {
        Some(c)
    } else {
        println!("skipped: {} has no 64-bit floats in shaders (SHADER_F64)", c.adapter_name);
        None
    }
}

type KernelPair = (Arc<FvKernels>, Arc<Kernels>);

/// The compiled kernels of a precision, shared between the cases of this file.
fn kernels(ctx: &Arc<GpuContext>, prec: Precision) -> KernelPair {
    static KERNELS: Mutex<Option<HashMap<Precision, KernelPair>>> = Mutex::new(None);
    let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
    g.get_or_insert_with(HashMap::new).entry(prec).or_insert_with(|| (Arc::new(FvKernels::new(ctx, prec).unwrap()), Arc::new(Kernels::new(ctx, prec).unwrap()))).clone()
}

fn gpu_with(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision) -> Result<GpuTwoFluid, String> {
    gpu_with_options(ctx, s, prec, GpuTwoFluidOptions::default())
}

fn gpu_with_options(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
    let (fk, k) = kernels(ctx, prec);
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m)?);
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, prec)?);
    GpuTwoFluid::from_device(FvDevice::from_parts(ctx, fk, k, mesh, geom)?, s, options)
}

/// A device solver to run the kernel sweeps on (any case will do: the sweep's own constants are its arguments).
fn sweeper(ctx: &Arc<GpuContext>, prec: Precision) -> GpuTwoFluid {
    let (run, _) = eulerian_run(&laminar_column(population(10, json!({"type": "none"}), json!({"type": "none"}), 0.0)), "Column", stage_mesh()).unwrap();
    gpu_with(ctx, &run.solver, prec).unwrap_or_else(|e| panic!("{e}"))
}

/// The turbulence's linear solves at the tightest tolerance 64-bit numbers allow (both sides of the 64-bit comparisons).
fn tight() -> Controls {
    Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }
}

/// The turbulence's solves of the device in the comparisons: the tightest tolerance in 64-bit numbers, an absolute 1e-7 in 32-bit ones.
fn tight_for(prec: Precision) -> Controls {
    match prec {
        Precision::F64 => tight(),
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

// ---- comparing ----------------------------------------------------------------------------------------------------------------------------

/// The largest difference of `a` from `b` over the largest entry of `b` (an absolute difference where `b` is all zeros).
fn rel(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "lengths");
    let scale = b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let diff = a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    if scale > 0.0 {
        diff / scale
    } else {
        diff
    }
}

/// The largest difference of `a` from `b` over `scale`.
fn rel_to(a: &[f64], b: &[f64], scale: f64) -> f64 {
    assert_eq!(a.len(), b.len(), "lengths");
    a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs())) / scale.max(1e-300)
}

/// The largest entry (in size) of the arrays.
fn largest(v: &[&[f64]]) -> f64 {
    v.iter().flat_map(|x| x.iter()).fold(0.0f64, |m, x| m.max(x.abs()))
}

fn cat(f: &[ScalarField; 3]) -> Vec<f64> {
    f.iter().flat_map(|c| c.cells.iter().copied()).collect()
}

/// The differences of a pair of states, by the name of the field.
type Errors = Vec<(&'static str, f64)>;

/// The turbulence model's fields of a solver: the eddy viscosity, k and omega (none of them, a laminar case).
fn turbulence_fields(s: &TwoFluid) -> [Vec<f64>; 3] {
    match s.turbulence.as_ref() {
        Some(t) => [t.nut().to_vec(), t.k().expect("k").to_vec(), t.omega().expect("omega").to_vec()],
        None => [vec![], vec![], vec![]],
    }
}

/// The fields of `a` (the device's, on the host) against `b` (the CPU's): the volume fraction, both velocities, the pressure, the flux arrays, the
/// bubble-induced viscosity and the turbulence (the eddy viscosity, k and omega) where the case has it.
fn state_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let fscale = largest(&[&b.phi_c, &b.phi_d]);
    let mut e = vec![
        ("alpha", rel(&a.alpha, &b.alpha)),
        ("uc", rel(&cat(&a.uc), &cat(&b.uc))),
        ("ud", rel(&cat(&a.ud), &cat(&b.ud))),
        ("p", rel(&a.p.cells, &b.p.cells)),
        ("phi_c", rel(&a.phi_c, &b.phi_c)),
        ("phi_d", rel(&a.phi_d, &b.phi_d)),
        // the mixture's flux nearly cancels where the phases go opposite ways: measured against the phases' fluxes
        ("flux", rel_to(&a.flux, &b.flux, fscale)),
        ("gd", rel_to(&a.gd, &b.gd, fscale)),
        ("nu_bit", rel(&a.nu_bit, &b.nu_bit)),
    ];
    let (ta, tb) = (turbulence_fields(a), turbulence_fields(b));
    if !ta[0].is_empty() {
        e.push(("nut", rel(&ta[0], &tb[0])));
        e.push(("k", rel(&ta[1], &tb[1])));
        e.push(("omega", rel(&ta[2], &tb[2])));
    }
    e
}

fn pop_of(s: &TwoFluid) -> &PopBal {
    s.pop.as_ref().expect("the case has a population balance")
}

/// The population balance of `a` (the device's, on the host) against `b` (the CPU's): the classes' fractions (the largest difference of any class over
/// the largest volume fraction of `b`), the Sauter mean diameter (over its largest) and, in `a`, how far the classes' sum is from the cell's volume
/// fraction (the largest absolute difference over the cells).
fn pop_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let (pa, pb) = (pop_of(a), pop_of(b));
    assert_eq!(pa.n_classes(), pb.n_classes());
    let scale = b.alpha.iter().fold(0.0f64, |m, x| m.max(*x));
    let frac = (0..pb.n_classes()).fold(0.0f64, |m, i| m.max(rel_to(&pa.frac[i], &pb.frac[i], scale)));
    vec![("classes", frac), ("d32", rel(&pa.d32_ref, &pb.d32_ref)), ("sum", class_sum_error(a))]
}

/// The largest difference over the cells of the classes' sum from the dispersed fraction.
fn class_sum_error(s: &TwoFluid) -> f64 {
    let p = pop_of(s);
    (0..s.alpha.len()).fold(0.0f64, |m, c| m.max(((0..p.n_classes()).map(|i| p.frac[i][c]).sum::<f64>() - s.alpha[c]).abs()))
}

fn worst(e: &[(&str, f64)]) -> f64 {
    e.iter().fold(0.0f64, |m, (_, v)| m.max(*v))
}

fn show(label: &str, e: &[(&str, f64)]) {
    let items: Vec<String> = e.iter().map(|(n, v)| format!("{n} {v:.1e}")).collect();
    println!("{label}: {}", items.join(", "));
}

/// The ledger's entries of `a` against `b`'s, each to `tol` of the largest of what crossed the boundaries; returns the worst.
fn ledger_errors(a: &Ledger, b: &Ledger, tol: f64) -> f64 {
    let sd = b.dispersed_in.max(b.dispersed_out).max(1e-300);
    let sc = b.continuous_in.max(b.continuous_out).max(b.level_in).max(b.level_out).max(1e-300);
    let e = [
        ("dispersed_in", (a.dispersed_in - b.dispersed_in).abs() / sd),
        ("dispersed_out", (a.dispersed_out - b.dispersed_out).abs() / sd),
        ("continuous_in", (a.continuous_in - b.continuous_in).abs() / sc),
        ("continuous_out", (a.continuous_out - b.continuous_out).abs() / sc),
        ("level_in", (a.level_in - b.level_in).abs() / sc),
        ("level_out", (a.level_out - b.level_out).abs() / sc),
        ("clipped", (a.clipped - b.clipped).abs() / sd),
        ("dispersed0", (a.dispersed0 - b.dispersed0).abs() / sd.max(b.dispersed0)),
        ("continuous0", (a.continuous0 - b.continuous0).abs() / sc.max(b.continuous0)),
    ];
    let w = e.iter().fold(0.0f64, |m, (_, v)| m.max(*v));
    for (k, v) in e {
        assert!(v <= tol, "ledger entry {k}: {v:e} of the CPU's (a {a:?}, b {b:?})");
    }
    w
}

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

// ---- S1. the kernel alone, cell by cell ---------------------------------------------------------------------------------------------------

/// Water: the density, the kinematic viscosity and the surface tension of the sweeps.
const RHO_C: f64 = 998.2;
const NU_C: f64 = 1.0e-6;
const SIGMA: f64 = 0.0728;

/// `classes` diameters from 0.5 to 12 mm in a geometric progression, the kernels given, the floor of the dissipation rate `floor`.
fn kernel_settings(classes: usize, breakup: Breakup, coalescence: Coalescence, floor: f64) -> PopSettings {
    kernel_settings_between(classes, 0.5e-3, 12.0e-3, breakup, coalescence, floor)
}

/// [`kernel_settings`] with the diameters from `lo` to `hi` m.
fn kernel_settings_between(classes: usize, lo: f64, hi: f64, breakup: Breakup, coalescence: Coalescence, floor: f64) -> PopSettings {
    let diameters = (0..classes).map(|i| lo * (hi / lo).powf(i as f64 / (classes - 1) as f64)).collect();
    PopSettings { diameters, breakup, coalescence, eps_floor: floor, diameter: 0.003 }
}

/// The cells of a sweep: the volume fraction of each, the classes' fractions `[class][cell]`, the dissipation rate and the volume scale.
struct Cells {
    alpha: Vec<f64>,
    frac: Vec<Vec<f64>>,
    eps: Vec<f64>,
    scale: Vec<f64>,
}

/// `n` cells with random classes: the volume fraction from 1e-9 to 0.4 (log-uniform), the class shares exp(2.5 r) with r in [-1, 1] and the
/// dissipation rate from 1e-4 to 50 W/kg (log-uniform), some with the cases at the edges: below 1e-12 of volume fraction (the host leaves them
/// alone), none at all, all of it in the first class and in the last class, no dissipation rate; `scaled` gives every cell a volume scale of its
/// bubbles between 0.5 and 1.5 (the expansion of the gas), else 1.
#[allow(clippy::needless_range_loop)]
fn random_cells(seed: u64, n: usize, nc: usize, scaled: bool) -> Cells {
    let mut seed = seed;
    let (mut alpha, mut eps, mut scale) = (Vec::new(), Vec::new(), Vec::new());
    let mut frac = vec![vec![0.0; n]; nc];
    let (a_lo, a_hi) = (1e-9f64.ln(), 0.4f64.ln());
    let (e_lo, e_hi) = (1e-4f64.ln(), 50.0f64.ln());
    for c in 0..n {
        let mut a = (a_lo + (a_hi - a_lo) * 0.5 * (1.0 + noise(&mut seed))).exp();
        let mut e = (e_lo + (e_hi - e_lo) * 0.5 * (1.0 + noise(&mut seed))).exp();
        let w: Vec<f64> = (0..nc).map(|_| (2.5 * noise(&mut seed)).exp()).collect();
        let mut share: Vec<f64> = w.iter().map(|x| x / w.iter().sum::<f64>()).collect();
        match c % 47 {
            3 => a = 5e-13,
            4 => a = 0.0,
            5 => share = (0..nc).map(|i| f64::from(i == 0)).collect(),
            6 => share = (0..nc).map(|i| f64::from(i == nc - 1)).collect(),
            7 => e = 0.0,
            8 => a = 0.4,
            _ => {}
        }
        alpha.push(a);
        eps.push(e);
        scale.push(if scaled { 1.0 + 0.5 * noise(&mut seed) } else { 1.0 });
        for i in 0..nc {
            frac[i][c] = a * share[i];
        }
    }
    Cells { alpha, frac, eps, scale }
}

/// What a sweep found: the largest difference of the device's classes from the host's relative to the cell's volume fraction (and its cell), how many
/// cells the host's sources changed by more than 1e-8 of the volume fraction and how many it left alone, and the cells of the sweep.
struct Sweep {
    worst: f64,
    cell: usize,
    changed: usize,
    alone: usize,
    cells: usize,
    /// The difference of every cell (of its volume fraction), the number of cells above 1e-4 and the largest difference of a cell's classes' sum from its
    /// input's, over the sum.
    diffs: Vec<f64>,
    over: usize,
    volume: f64,
}

/// The host's `PopBal::sources` and the device's kernel on the same cells; the device's classes are compared with the host's per cell, against the cell's
/// volume fraction (or 1e-12 where it is smaller: those cells must be left as they were, to the bit).
#[allow(clippy::needless_range_loop)]
fn sweep(g: &GpuTwoFluid, prec: Precision, ps: &PopSettings, cells: &Cells, dt: f64) -> Sweep {
    let n = cells.alpha.len();
    let nc = ps.diameters.len();
    let mut host = PopBal::new(ps.clone(), &cells.alpha, 0);
    let mut input = PopBal::new(ps.clone(), &cells.alpha, 0);
    host.frac = cells.frac.clone();
    input.frac = cells.frac.clone();
    let device = g.sources_sweep(&input, dt, &cells.eps, &cells.scale, RHO_C, NU_C, SIGMA).unwrap();
    // (a difference that is not a number would not show in the largest of the differences: `f64::max` skips it)
    assert!(device.iter().all(|class| class.iter().all(|v| v.is_finite() && *v >= 0.0)), "the device's classes are numbers of zero or more");
    host.sources(dt, &cells.eps, &cells.scale, RHO_C, NU_C, SIGMA);
    let mut r = Sweep { worst: 0.0, cell: 0, changed: 0, alone: 0, cells: n, diffs: Vec::new(), over: 0, volume: 0.0 };
    for c in 0..n {
        let total: f64 = (0..nc).map(|i| cells.frac[i][c]).sum();
        let scale = total.max(1e-12);
        let diff = (0..nc).fold(0.0f64, |m, i| m.max((device[i][c] - host.frac[i][c]).abs())) / scale;
        let moved = (0..nc).fold(0.0f64, |m, i| m.max((host.frac[i][c] - cells.frac[i][c]).abs())) / scale;
        if moved > 1e-8 {
            r.changed += 1;
        }
        if (0..nc).all(|i| host.frac[i][c] == cells.frac[i][c]) {
            r.alone += 1;
        }
        // the cells the rules leave alone (a volume fraction below 1e-12, no dissipation rate where a kernel needs one) are left alone to the bit
        if total < 1e-12 || (cells.eps[c].max(ps.eps_floor) <= 0.0 && ps.needs_dissipation()) {
            // (in 32-bit numbers the classes the device holds are the host's rounded to them)
            let held = |x: f64| if prec == Precision::F32 { f64::from(x as f32) } else { x };
            assert!(
                (0..nc).all(|i| device[i][c] == held(cells.frac[i][c])),
                "cell {c}: the rules leave it alone and the device changed it (total {total:e}, eps {:e})",
                cells.eps[c]
            );
        }
        if diff > r.worst {
            r.worst = diff;
            r.cell = c;
        }
        r.diffs.push(diff);
        r.over += usize::from(diff > 1e-4);
        if total > 0.0 {
            let after: f64 = (0..nc).map(|i| device[i][c]).sum();
            r.volume = r.volume.max((after - total).abs() / total);
        }
    }
    r
}

/// One line of the table of the sweeps, and the bounds: the device agrees to `bound` of the cell's volume fraction in every cell, and the sources
/// changed a good part of the cells (the sweep is not a comparison of two things that did nothing).
fn report(label: &str, prec: Precision, nc: usize, dt: f64, r: &Sweep, bound: f64, min_changed: usize) {
    println!(
        "TABLE | {label} | {prec:?} | {nc} classes | dt {dt:e} s | worst {:.1e} of the cell's volume fraction (cell {}) | the sources changed {} of {} cells and left {} alone",
        r.worst, r.cell, r.changed, r.cells, r.alone
    );
    assert!(r.worst < bound, "{label}, {prec:?}, {nc} classes, dt {dt}: {:e} in cell {} (bound {bound:e})", r.worst, r.cell);
    assert!(r.changed >= min_changed, "{label}, {prec:?}, {nc} classes, dt {dt}: the sources changed only {} of {} cells", r.changed, r.cells);
}

const CELLS: usize = 256;

/// The constant kernels alone (coalescence at a constant rate, break-up at a constant frequency, and the two together), 6 to 40 classes and steps from
/// 1e-4 to 1 s, the rates from ones that move little in a step to ones whose inner loop runs out its 400 steps (a frequency of 3000 per second asks for
/// 15000 steps of 0.2 over the rate in a second, a rate of 1e-6 m3/s in a cell of 0.4 of small bubbles for 800), 64-bit numbers: the classes of every
/// cell to 1e-10 of its volume fraction.
#[test]
fn the_constant_kernels_agree_with_the_cpu_cell_by_cell() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F64);
    let rates = [(1e-8, 0.7), (1e-7, 20.0), (1e-6, 3000.0)];
    for (k, &nc) in [6usize, 12, 25, 40].iter().enumerate() {
        for (j, &dt) in [1e-4, 1e-2, 1.0].iter().enumerate() {
            let (rate, frequency) = rates[(j + k) % 3];
            let cells = random_cells(100 + (10 * k + j) as u64, CELLS, nc, false);
            for (label, breakup, coalescence) in [
                ("constant coalescence", Breakup::None, Coalescence::Constant { rate }),
                ("constant break-up", Breakup::Constant { frequency }, Coalescence::None),
                ("constant coalescence and break-up", Breakup::Constant { frequency }, Coalescence::Constant { rate }),
            ] {
                let ps = kernel_settings(nc, breakup, coalescence, 0.0);
                let r = sweep(&g, Precision::F64, &ps, &cells, dt);
                report(label, Precision::F64, nc, dt, &r, 1e-10, CELLS / 8);
            }
        }
    }
}

/// Prince and Blanch's coalescence alone (the published film thicknesses, and a factor of 30 that makes the rates large), 6 to 40 classes, steps from
/// 1e-3 to 1 s, dissipation rates from 1e-4 to 50 W/kg: the classes of every cell to 1e-10 of its volume fraction. Cells without a dissipation rate are
/// left alone, as are the cells below 1e-12 of volume fraction.
#[test]
fn prince_and_blanchs_coalescence_agrees_with_the_cpu_cell_by_cell() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F64);
    for (k, &nc) in [6usize, 10, 25, 40].iter().enumerate() {
        for (j, &dt) in [1e-3, 0.1, 1.0].iter().enumerate() {
            let factor = if (j + k) % 2 == 0 { 1.0 } else { 30.0 };
            let cells = random_cells(200 + (10 * k + j) as u64, CELLS, nc, false);
            let ps = kernel_settings(nc, Breakup::None, Coalescence::PrinceBlanch { initial_film: 1e-4, final_film: 1e-8, factor }, 0.0);
            let r = sweep(&g, Precision::F64, &ps, &cells, dt);
            report(&format!("Prince and Blanch, factor {factor}"), Precision::F64, nc, dt, &r, 1e-10, CELLS / 10);
        }
    }
}

/// Luo and Svendsen's break-up alone, 6 to 40 classes, steps from 1e-3 to 1 s, dissipation rates from 1e-4 to 50 W/kg (at the low ones the classes under
/// 11.4 Kolmogorov lengths do not break, at the highest all do): the classes of every cell to 1e-10 of its volume fraction.
#[test]
fn luo_and_svendsens_break_up_agrees_with_the_cpu_cell_by_cell() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F64);
    for (k, &nc) in [6usize, 10, 25, 40].iter().enumerate() {
        for (j, &dt) in [1e-3, 0.1, 1.0].iter().enumerate() {
            let cells = random_cells(300 + (10 * k + j) as u64, CELLS, nc, false);
            let ps = kernel_settings(nc, Breakup::LuoSvendsen { coefficient: 0.923, beta: 2.0 }, Coalescence::None, 0.0);
            let r = sweep(&g, Precision::F64, &ps, &cells, dt);
            report("Luo and Svendsen", Precision::F64, nc, dt, &r, 1e-10, CELLS / 10);
        }
    }
}

/// Both turbulent kernels together (the case's defaults), with a floor on the dissipation rate (cells without one are no longer left alone) and
/// with every cell's bubbles of another volume than the reference (the scale of the expansion of the gas: the diameters of the kernels' rates change,
/// the shares of a new bubble between the classes are those of the reference volumes), 10, 17 and 40 classes: 1e-10 of the cell's volume fraction.
#[test]
fn both_turbulent_kernels_with_a_floor_and_a_volume_scale_agree_with_the_cpu_cell_by_cell() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F64);
    for (k, &nc) in [10usize, 17, 40].iter().enumerate() {
        for (j, &(dt, floor, scaled)) in [(0.1, 0.0, false), (1.0, 0.02, false), (0.1, 0.0, true), (1.0, 0.5, true)].iter().enumerate() {
            let cells = random_cells(400 + (10 * k + j) as u64, CELLS, nc, scaled);
            let ps =
                kernel_settings(nc, Breakup::LuoSvendsen { coefficient: 0.923, beta: 2.0 }, Coalescence::PrinceBlanch { initial_film: 1e-4, final_film: 1e-8, factor: 1.0 }, floor);
            let r = sweep(&g, Precision::F64, &ps, &cells, dt);
            let what = format!("Prince and Blanch with Luo and Svendsen, floor {floor}{}", if scaled { ", scaled bubbles" } else { "" });
            report(&what, Precision::F64, nc, dt, &r, 1e-10, CELLS / 8);
        }
    }
}

/// The inner loop's guard of 400 steps: a constant break-up frequency of 3000 per second takes steps of 0.2 over the rate, 67 microseconds (every cell
/// that has volume fraction has a class that breaks at the rate, so the fastest loss is the frequency), and a second asks for 15000 of them, so the
/// 400th takes what is left of the second in one go (an explicit step far past stability, the classes clipped at zero and scaled back to the cell's
/// volume fraction). The same for a constant coalescence rate of 1e-6 m3/s in the cells of 0.4 of volume fraction, in classes of 0.5 mm bubbles (6e9
/// bubbles per m3, 6000 per second), and a frequency that asks for 500 steps (100 per second). The device takes the same steps: the classes to the bit.
#[test]
fn the_guard_of_400_steps_is_reached_and_the_device_takes_the_same_last_step() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F64);
    for (label, frequency, rate) in [("break-up at 3000 per second", 3000.0, 0.0), ("break-up at 100 per second", 100.0, 0.0), ("coalescence at 1e-6 m3/s", 0.0, 1e-6)] {
        let (breakup, coalescence) = (Breakup::Constant { frequency }, Coalescence::Constant { rate });
        let ps = match (frequency > 0.0, rate > 0.0) {
            (true, _) => kernel_settings(12, breakup, Coalescence::None, 0.0),
            _ => kernel_settings(12, Breakup::None, coalescence, 0.0),
        };
        let cells = random_cells(7, CELLS, 12, false);
        let r = sweep(&g, Precision::F64, &ps, &cells, 1.0);
        // the steps the second asks for (the guard is 400): 5 per second for every unit of the fastest loss rate
        let fastest = if frequency > 0.0 { frequency } else { rate * 0.4 / (PI / 6.0 * 0.5e-3f64.powi(3)) };
        let asked = 5.0 * fastest;
        println!("{label}: the second asks for {asked:.0} steps of the inner loop, the guard allows 400");
        assert!(asked > 400.0, "{label}: {asked}");
        report(label, Precision::F64, 12, 1.0, &r, 1e-13, CELLS / 2);
    }
}

// ---- S2. the stage ------------------------------------------------------------------------------------------------------------------------

/// The host's `population_step` (crate-private) from outside: the dissipation rate of the cells from the turbulence model's k and eddy viscosity, the
/// sources over `dt` s in every cell, the Sauter mean diameters (`PopBal::sources` ends with them).
fn host_population_step(s: &mut TwoFluid, dt: f64) {
    let eps = popbal::dissipation(s);
    let n = s.m.n_cells();
    let pr = s.settings.pair;
    let mut pop = s.pop.take().expect("a population balance");
    pop.sources(dt, &eps, &vec![1.0; n], pr.rho_c, pr.mu_c / pr.rho_c, pr.surface_tension);
    s.pop = Some(pop);
}

/// `run` advanced by `steps` of the CPU's own time steps (at most `cap`); returns the last step.
fn advance_cpu(run: &mut EulerianRun, steps: usize, cap: f64) -> f64 {
    let mut dt = cap;
    for _ in 0..steps {
        dt = run.solver.max_dt().min(cap);
        with_transport_controls(tight(), || run.solver.step(dt)).unwrap();
    }
    dt
}

/// The state of the CPU's column after 8 steps loaded onto the device in `prec`, then the population's sources over one more step on both sides (the
/// device's `population_sources`, the host's `population_step`): the classes, the Sauter mean diameter and the classes' sum within `bounds` (of the
/// largest volume fraction, of the largest diameter, of the volume fraction); the sources changed the classes (by more than 1e-5 of the largest
/// volume fraction) and the dissipation rate the device took is the host's within `eps_bound`. The SST column with both turbulent kernels, each alone,
/// and with the dissipation rate floored, and the laminar column with the floor and with the constant kernels. Returns the worst of the three errors.
fn stage_against_the_host(ctx: &Arc<GpuContext>, prec: Precision, bounds: [f64; 3], eps_bound: f64) -> f64 {
    let ls = json!({"type": "luo_svendsen"});
    let pb = json!({"type": "prince_blanch"});
    let none = json!({"type": "none"});
    let cases = [
        ("SST, Luo and Svendsen with Prince and Blanch", sst_column(population(10, ls.clone(), pb.clone(), 0.0)), true),
        ("SST, Prince and Blanch alone", sst_column(population(10, none.clone(), pb.clone(), 0.0)), true),
        ("SST, Luo and Svendsen alone with a floor of 0.3 W/kg", sst_column(population(10, ls.clone(), none.clone(), 0.3)), true),
        ("SST, both with a floor of 0.3 W/kg", sst_column(population(12, ls.clone(), pb.clone(), 0.3)), true),
        ("laminar, both with a floor of 0.3 W/kg", laminar_column(population(10, ls, pb, 0.3)), false),
        ("laminar, the constant kernels", laminar_column(population(10, json!({"type": "constant", "frequency": 0.8}), json!({"type": "constant", "rate": 2e-7}), 0.0)), false),
    ];
    let mut worst_error = 0.0f64;
    for (name, setup, turbulent) in cases {
        let (mut cpu, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
        let (mut host, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
        let dt = advance_cpu(&mut cpu, 8, 0.02);
        let mut g = gpu_with(ctx, &cpu.solver, prec).unwrap_or_else(|e| panic!("{name}: {e}"));
        let start = pop_of(&cpu.solver).frac.clone();
        let amax = cpu.solver.alpha.iter().fold(0.0f64, |m, x| m.max(*x));
        host_population_step(&mut cpu.solver, dt);
        g.population_sources(dt).unwrap();
        g.to_host(&mut host.solver).unwrap();
        let p = pop_errors(&host.solver, &cpu.solver);
        show(&format!("the stage, {name}, {prec:?} (dt {dt:.4} s)"), &p);
        let moved = (0..start.len()).fold(0.0f64, |m, i| m.max(rel_to(&pop_of(&cpu.solver).frac[i], &start[i], amax)));
        println!(
            "TABLE | the sources stage | {name} | {prec:?} | the sources moved the classes by {moved:.1e} of the largest volume fraction | classes {:.1e}, d32 {:.1e}, sum {:.1e}",
            get(&p, "classes"),
            get(&p, "d32"),
            get(&p, "sum")
        );
        assert!(moved > 1e-5, "{name}: the sources moved the classes by {moved:e}");
        assert!(get(&p, "classes") < bounds[0] && get(&p, "d32") < bounds[1] && get(&p, "sum") < bounds[2], "{name}: {p:?}");
        worst_error = worst_error.max(get(&p, "classes"));
        if turbulent {
            // the dissipation rate the device took is the host's (k and the eddy viscosity of the turbulence model): it is in the array
            let eps = popbal::dissipation(&cpu.solver);
            let dev_eps = g.internal("popeps").unwrap();
            let n = eps.len();
            let e = rel(&dev_eps[..n], &eps);
            println!("the dissipation rate: {e:.1e} of the host's largest ({:.3e} W/kg)", eps.iter().fold(0.0f64, |m, x| m.max(*x)));
            assert!(e < eps_bound && eps.iter().any(|x| *x > 0.0), "the dissipation rate: {e:e}");
        }
    }
    worst_error
}

/// The stage in 64-bit numbers: the classes to 1e-10 of the largest volume fraction, the Sauter mean diameter to 1e-12, the classes' sum to 1e-13 of
/// the volume fraction, the dissipation rate to 1e-13.
#[test]
fn the_sources_stage_from_a_cpu_state_agrees_with_the_hosts_population_step() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    stage_against_the_host(&ctx, Precision::F64, [1e-10, 1e-12, 1e-13], 1e-13);
}

/// The stage in 32-bit numbers (the CPU's 64-bit state rounded to 32 bits when it is loaded): the classes within 1e-4 of the largest volume fraction
/// (the work package's own criterion), the Sauter diameter within 1e-4, the classes' sum within 1e-5 of the volume fraction, the dissipation rate
/// within 1e-5.
#[test]
fn the_sources_stage_in_32_bit_numbers_agrees_with_the_hosts_population_step_to_what_the_numbers_hold() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    stage_against_the_host(&ctx, Precision::F32, [1e-4, 1e-4, 1e-5], 1e-5);
}

fn get(e: &[(&'static str, f64)], name: &str) -> f64 {
    e.iter().find(|(k, _)| *k == name).map(|(_, v)| *v).unwrap_or_else(|| panic!("no entry {name}"))
}

// ---- the exact solutions, on the device -----------------------------------------------------------------------------------------------------

/// A number of a validation case's `reference.csv` (the third column of the row with this metric).
fn reference(case: &str, metric: &str) -> f64 {
    let path = format!("{}/../validation/{case}/reference.csv", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).skip(1) {
        let mut f = line.splitn(4, ',');
        let (_, m, v) = (f.next().unwrap(), f.next().unwrap(), f.next().unwrap());
        if m == metric {
            return v.parse().unwrap_or_else(|_| panic!("{path}: {metric}: {v}"));
        }
    }
    panic!("{path}: no row for {metric}");
}

/// Moments of the bubble volumes in the whole box: the number of bubbles, the dispersed volume, the second moment and the area-like moment, with the
/// number in the largest class.
#[derive(Clone, Copy, Debug)]
struct Moments {
    number: f64,
    volume: f64,
    second: f64,
    area: f64,
    top: f64,
}

fn moments(s: &TwoFluid) -> Moments {
    let pop = pop_of(s);
    let vol = s.m.mesh.cell_volumes();
    let nc = pop.n_classes();
    let mut m = Moments { number: 0.0, volume: 0.0, second: 0.0, area: 0.0, top: 0.0 };
    for (c, v) in vol.iter().enumerate() {
        for i in 0..nc {
            let (a, x) = (pop.frac[i][c] * v, pop.x[i]);
            m.number += a / x;
            m.volume += a;
            m.second += a * x;
            m.area += a * x.powf(-1.0 / 3.0);
            if i == nc - 1 {
                m.top += a / x;
            }
        }
    }
    m
}

impl Moments {
    /// Sauter mean diameter of the box: 6 V / (pi sum n d^2) with d^2 = (6x/pi)^(2/3).
    fn d32(&self) -> f64 {
        6.0 * self.volume / (PI * self.area * (6.0 / PI).powf(2.0 / 3.0))
    }
}

/// A box run on both sides in lockstep: the CPU's solver, the device's solver and a host solver to read the device's state into.
struct Pair {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
}

fn pair_of(ctx: &Arc<GpuContext>, setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh) -> Pair {
    let (cpu, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    let (host, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    let gpu = gpu_with(ctx, &cpu.solver, Precision::F64).unwrap_or_else(|e| panic!("{e}"));
    Pair { cpu, host, gpu }
}

impl Pair {
    /// `steps` steps of `dt` s on both sides; the device's alone where `device_only`.
    fn advance(&mut self, steps: usize, dt: f64, device_only: bool) {
        for _ in 0..steps {
            assert!(self.gpu.max_dt().unwrap() >= dt, "the run's own limit on the step is below {dt} s");
            self.gpu.step(dt).unwrap();
            if !device_only {
                self.cpu.solver.step(dt).unwrap();
            }
        }
    }

    /// The device's state on the host (`self.host`), and how far its classes and Sauter diameter are from the CPU's (the classes over the largest volume
    /// fraction).
    fn compare(&mut self) -> Errors {
        self.gpu.to_host(&mut self.host.solver).unwrap();
        pop_errors(&self.host.solver, &self.cpu.solver)
    }
}

/// Sauter mean diameter of the whole box from the cells' diameters, m.
fn mean_d32(s: &TwoFluid) -> f64 {
    let d = &pop_of(s).d32_ref;
    let vol = s.m.mesh.cell_volumes();
    let (num, den): (f64, f64) = (0..d.len()).fold((0.0, 0.0), |(n, m), c| (n + s.alpha[c] * vol[c], m + s.alpha[c] * vol[c] / d[c]));
    num / den
}

/// The number of bubbles in the box.
fn number_of(s: &TwoFluid) -> f64 {
    moments(s).number
}

/// The second round's coalescence test on the device: coalescence alone (Prince and Blanch's) in a closed box without gravity at a held dissipation rate
/// of 0.1 W/kg (the floor: the flow is laminar), 40 steps of 10 ms. The gas volume stays what it was to 1e-12, the Sauter mean diameter of the box grows
/// by more than 30 percent (it is 1.9 times the start's in the run), and the device's classes are the CPU's to 1e-10 of the largest volume fraction.
#[test]
fn coalescence_alone_keeps_the_gas_volume_and_grows_the_bubbles_on_the_device() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let s = still_box(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.05}],
                             "population": {"breakup": {"type": "none"}, "dissipation_floor": 0.1}}));
    let mut p = pair_of(&ctx, &s, closed_box);
    let (v0, d0) = (p.gpu.volumes().unwrap().0, mean_d32(&p.cpu.solver));
    p.advance(40, 0.01, false);
    let (v1, e) = (p.gpu.volumes().unwrap().0, p.compare());
    let d1 = mean_d32(&p.host.solver);
    println!("coalescence alone on the device: gas volume {v0} -> {v1} ({:+.1e}), d32 {d0} -> {d1} ({:.2} times); against the CPU's run:", v1 / v0 - 1.0, d1 / d0);
    show("coalescence alone, device against CPU", &e);
    assert!((v1 / v0 - 1.0).abs() < 1e-12, "{v0} {v1}");
    assert!(d1 > 1.3 * d0, "{d0} {d1}");
    assert!(get(&e, "classes") < 1e-10 && get(&e, "d32") < 1e-12 && get(&e, "sum") < 1e-13, "{e:?}");
}

/// The second round's break-up test on the device: break-up alone (Luo and Svendsen's) of 6 mm bubbles at 2 percent in a closed box at a held dissipation
/// rate of 1 W/kg, 40 steps of 10 ms: the number of bubbles grows by more than 20 percent, the Sauter mean diameter falls by more than 10 percent and
/// the gas volume stays to 1e-12; the classes are the CPU's to 1e-10.
#[test]
fn break_up_alone_makes_more_and_smaller_bubbles_of_the_same_volume_on_the_device() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let s = still_box(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.006, "initial": 0.02}],
                             "population": {"coalescence": {"type": "none"}, "dissipation_floor": 1.0}}));
    let mut p = pair_of(&ctx, &s, closed_box);
    let (v0, n0, d0) = (p.gpu.volumes().unwrap().0, number_of(&p.cpu.solver), mean_d32(&p.cpu.solver));
    p.advance(40, 0.01, false);
    let (v1, e) = (p.gpu.volumes().unwrap().0, p.compare());
    let (n1, d1) = (number_of(&p.host.solver), mean_d32(&p.host.solver));
    println!(
        "break-up alone on the device: gas volume {v0} -> {v1} ({:+.1e}), bubbles {n0:.4e} -> {n1:.4e} ({:.2} times), d32 {d0} -> {d1} ({:.2} times)",
        v1 / v0 - 1.0,
        n1 / n0,
        d1 / d0
    );
    show("break-up alone, device against CPU", &e);
    assert!((v1 / v0 - 1.0).abs() < 1e-12, "{v0} {v1}");
    assert!(n1 > 1.2 * n0 && d1 < 0.9 * d0, "{n0} {n1} {d0} {d1}");
    assert!(get(&e, "classes") < 1e-10 && get(&e, "d32") < 1e-12 && get(&e, "sum") < 1e-13, "{e:?}");
}

const D0: f64 = 2.0e-3;
const ALPHA0: f64 = 0.01;

/// A box of monodisperse bubbles of 2 mm (class 0) at a gas fraction of 0.01 that coalesce at the constant rate beta with beta N0 = 1 per second, on
/// `classes` classes whose volumes grow by `ratio` each (the validation case `eulerian-pb-smoluchowski-constant`).
fn smoluchowski_box(classes: usize, ratio: f64) -> Setup {
    let n0 = ALPHA0 / (PI / 6.0 * D0.powi(3));
    let beta = 1.0 / n0;
    let largest = D0 * ratio.powf((classes - 1) as f64 / 3.0);
    still_box(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": D0, "initial": ALPHA0}],
                     "population": {"classes": classes, "smallest": D0, "largest": largest, "breakup": {"type": "none"},
                                    "coalescence": {"type": "constant", "rate": beta}}}))
}

/// The explicit Euler recursion of dN/dt = -beta N^2 / 2 with the scheme's step (the number of the discrete system whatever the classes are).
fn euler_number(tau: f64, dt: f64) -> f64 {
    let mut n = 1.0;
    for _ in 0..((2.0 * tau / dt).round() as usize) {
        n -= 0.5 * n * n * dt;
    }
    n
}

/// Smoluchowski's constant kernel (the validation case `eulerian-pb-smoluchowski-constant`, which the CPU's `eulerian_pop_exact` follows to what the
/// scheme gives) on the device: monodisperse bubbles at the constant rate with 21 classes of volume ratio 2, steps of 10 ms to tau = 1, 3 and 10 (2000
/// steps; the box is closed and still, so every step is the sources and a pressure solve of nothing). At each tau the number of bubbles is the explicit
/// Euler recursion's to 1e-9, the volume stays to 1e-12, and the number, the volume-weighted mean volume and the Sauter diameter are within the CPU test's
/// bounds of the reference (0.3, 27 and 3 percent); the device's classes are the CPU's run to 1e-10 at every tau.
#[test]
fn constant_kernel_coalescence_follows_smoluchowski_on_the_device() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let dt = 0.01;
    let mut p = pair_of(&ctx, &smoluchowski_box(21, 2.0), closed_box);
    let m0 = moments(&p.cpu.solver);
    let x0 = PI / 6.0 * D0.powi(3);
    let (mut worst_n, mut worst_second, mut worst_d32, mut worst_classes) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut done = 0.0f64;
    for tau in [1.0f64, 3.0, 10.0] {
        p.advance(((tau - done) * 2.0 / dt).round() as usize, dt, false);
        done = tau;
        let e = p.compare();
        let m = moments(&p.host.solver);
        let case = "eulerian-pb-smoluchowski-constant";
        let key = |name: &str| format!("{name}_tau{tau}");
        let (n_exact, second_exact, d32_exact) = (reference(case, &key("number_ratio")), reference(case, &key("mean_volume_over_x0")), reference(case, &key("sauter_over_d0")));
        let (n, mean_volume, d32) = (m.number / m0.number, m.second / m.volume / x0, m.d32() / D0);
        let (e_n, e_vol, e_second, e_d32) = (n / n_exact - 1.0, m.volume / m0.volume - 1.0, mean_volume / second_exact - 1.0, d32 / d32_exact - 1.0);
        let euler = euler_number(tau, dt);
        println!(
            "tau {tau}: N/N0 {n:.6} (exact {n_exact:.6}, {:+.3} %, the Euler recursion's {euler:.6}), volume {e_vol:+.1e}, mean volume/x0 {mean_volume:.4} ({second_exact}, {:+.2} %), d32/d0 {d32:.5} ({d32_exact:.5}, {:+.2} %); the CPU's classes: {:.1e}",
            100.0 * e_n,
            100.0 * e_second,
            100.0 * e_d32,
            get(&e, "classes")
        );
        assert!((n / euler - 1.0).abs() < 1e-9, "tau {tau}: {n} against the Euler recursion {euler}");
        assert!(e_vol.abs() < 1e-12, "tau {tau}: the volume changed by {e_vol}");
        assert!(get(&e, "classes") < 1e-10 && get(&e, "d32") < 1e-12 && get(&e, "sum") < 1e-13, "tau {tau}: {e:?}");
        worst_n = worst_n.max(e_n.abs());
        worst_second = worst_second.max(e_second.abs());
        worst_d32 = worst_d32.max(e_d32.abs());
        worst_classes = worst_classes.max(get(&e, "classes"));
    }
    println!(
        "worst |error|: number {:.3} %, mean volume {:.2} %, Sauter diameter {:.2} %; the device's classes against the CPU's {worst_classes:.1e}",
        100.0 * worst_n,
        100.0 * worst_second,
        100.0 * worst_d32
    );
    assert!(worst_n < 0.003 && worst_second < 0.27 && worst_d32 < 0.03, "{worst_n} {worst_second} {worst_d32}");
}

const D_TOP: f64 = 6.0e-3;

/// Bubbles of 6 mm (the largest class) at a gas fraction of 0.02 that break at the constant frequency 1 per second into uniformly distributed
/// daughters, on 40 classes over a volume range of 1e5 (the validation case `eulerian-pb-breakage-constant`).
fn breakage_box() -> Setup {
    let smallest = D_TOP / 1.0e5f64.powf(1.0 / 3.0);
    still_box(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": D_TOP, "initial": 0.02}],
                     "population": {"classes": 40, "smallest": smallest, "largest": D_TOP, "breakup": {"type": "constant", "frequency": 1.0},
                                    "coalescence": {"type": "none"}}}))
}

/// McCoy and Madras's constant break-up frequency (the validation case `eulerian-pb-breakage-constant`) on the device: 40 classes, 400 steps of 5 ms to
/// gamma t = 2. The number, the second moment, the Sauter diameter and the number in the largest class are within the CPU test's bounds of the reference
/// (2.5, 3, 1 and 5 percent), the volume stays to 1e-12, and the device's classes are the CPU's run to 1e-10 per class.
#[test]
fn constant_frequency_breakage_follows_mccoy_and_madras_on_the_device() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let dt = 0.005;
    let mut p = pair_of(&ctx, &breakage_box(), closed_box);
    let m0 = moments(&p.cpu.solver);
    p.advance((2.0 / dt) as usize, dt, false);
    let e = p.compare();
    let m = moments(&p.host.solver);
    let case = "eulerian-pb-breakage-constant";
    let (n_exact, second_exact, d32_exact, top_exact) =
        (reference(case, "number_ratio_gt2"), reference(case, "second_moment_ratio_gt2"), reference(case, "sauter_ratio_gt2"), reference(case, "top_class_ratio_gt2"));
    let (n, second, d32, top) = (m.number / m0.number, m.second / m0.second, m.d32() / m0.d32(), m.top / m0.top);
    let e_vol = m.volume / m0.volume - 1.0;
    println!(
        "gamma t = 2: N/N0 {n:.4} (exact {n_exact:.4}, {:+.2} %), M2 ratio {second:.5} ({second_exact:.5}, {:+.2} %), d32 ratio {d32:.5} ({d32_exact:.5}, {:+.2} %), top class {top:.5} ({top_exact:.5}, {:+.2} %), volume {e_vol:+.1e}",
        100.0 * (n / n_exact - 1.0),
        100.0 * (second / second_exact - 1.0),
        100.0 * (d32 / d32_exact - 1.0),
        100.0 * (top / top_exact - 1.0)
    );
    show("McCoy and Madras, device against CPU", &e);
    // the device against the CPU per class, over the class's own largest value (the classes of the tail hold very little)
    let (pa, pb) = (pop_of(&p.host.solver), pop_of(&p.cpu.solver));
    let per_class = (0..pb.n_classes()).fold(0.0f64, |w, i| {
        let top = pb.frac[i].iter().fold(0.0f64, |m, x| m.max(*x));
        w.max(rel_to(&pa.frac[i], &pb.frac[i], top))
    });
    println!("per class, over the class's own largest fraction: {per_class:.1e}");
    assert!(e_vol.abs() < 1e-12, "the volume changed by {e_vol}");
    assert!(
        (top / top_exact - 1.0).abs() < 0.05 && (n / n_exact - 1.0).abs() < 0.025 && (second / second_exact - 1.0).abs() < 0.03 && (d32 / d32_exact - 1.0).abs() < 0.01,
        "{n} {second} {d32} {top}"
    );
    assert!(get(&e, "classes") < 1e-10 && get(&e, "d32") < 1e-12 && get(&e, "sum") < 1e-13 && per_class < 1e-10, "{e:?} {per_class:e}");
}

// ---- S3. runs on both sides ---------------------------------------------------------------------------------------------------------------

/// A case to run on both sides: `steps` steps on the CPU's time steps (`max_dt` capped at `cap`), compared at the steps in `at` and the last.
struct Case {
    name: &'static str,
    setup: Setup,
    steps: usize,
    cap: f64,
    at: Vec<usize>,
}

impl Case {
    fn new(name: &'static str, setup: Setup, steps: usize, cap: f64, at: &[usize]) -> Case {
        Case { name, setup, steps, cap, at: at.to_vec() }
    }
}

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver, the time steps taken, the errors of the fields
/// and of the population at the steps asked for and the statistics of both sides' steps.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dts: Vec<f64>,
    checks: Vec<(usize, Errors, Errors)>,
    stats: Vec<(StepStats, StepStats)>,
}

impl Drive {
    fn volume(&self) -> f64 {
        self.cpu.solver.m.mesh.cell_volumes().iter().sum()
    }
}

/// Run `case` on both sides in `prec` with the device's `options`, the turbulence's solves at `tight_for(prec)` on the device and `tight()` on the CPU.
/// `each` sees the device after every step.
fn drive(ctx: &Arc<GpuContext>, prec: Precision, options: GpuTwoFluidOptions, case: &Case, mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats)) -> Drive {
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", column_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", column_mesh()).unwrap();
    let mut gpu = gpu_with_options(ctx, &host.solver, prec, options).unwrap_or_else(|e| panic!("{e}"));
    if let Some(t) = gpu.turb.as_mut() {
        t.controls = tight_for(prec);
    }
    let (mut dts, mut checks, mut stats) = (Vec::new(), Vec::new(), Vec::new());
    for k in 1..=case.steps {
        let dt = cpu.solver.max_dt().min(case.cap);
        let sc = with_transport_controls(tight(), || cpu.solver.step(dt)).unwrap();
        let sg = gpu.step(dt).unwrap();
        each(k, &gpu, &sg);
        dts.push(dt);
        stats.push((sg, sc));
        if case.at.contains(&k) || k == case.steps {
            gpu.to_host(&mut host.solver).unwrap();
            let e = state_errors(&host.solver, &cpu.solver);
            let p = pop_errors(&host.solver, &cpu.solver);
            let label = format!("{} {prec:?}, step {k} (dt {dt:.4} s, {} and {} sub-steps)", case.name, sg.substeps, sc.substeps);
            show(&label, &e);
            show(&format!("{label}, the population"), &p);
            checks.push((k, e, p));
        }
    }
    Drive { cpu, host, gpu, dts, checks, stats }
}

/// The bounds of a run's agreement: `fields` for the fields (`alpha` and `turbulence` for the volume fraction and the eddy viscosity, k and omega),
/// `classes` for the classes' fractions (of the largest volume fraction) and the Sauter mean diameter, `sum` for the classes' sum against the volume
/// fraction, `stats` for the ledger, the hold-up and the volumes.
struct Bounds {
    fields: f64,
    alpha: f64,
    turbulence: f64,
    classes: f64,
    sum: f64,
    stats: f64,
}

impl Bounds {
    fn of(&self, name: &str) -> f64 {
        match name {
            "alpha" => self.alpha,
            "nut" | "k" | "omega" => self.turbulence,
            "sum" => self.sum,
            "classes" | "d32" => self.classes,
            _ => self.fields,
        }
    }
}

/// The run against the CPU's: every field and every population error at every check within its bound, the count of sub-steps within `slack` of the
/// CPU's in every step, the device's hold-up within `stats` of the CPU's (relative), each phase's volume within `stats` of what the start and the
/// boundary fluxes say (of the domain's volume) and the ledger's entries within `stats` of the CPU's. Prints the line of the table. Returns the worst of
/// the classes' and the Sauter diameter's errors.
fn check_run(label: &str, prec: Precision, d: &Drive, b: &Bounds, slack: usize) -> f64 {
    let (mut fields, mut alpha, mut turbulence, mut classes, mut d32, mut sum) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (k, e, p) in &d.checks {
        for (name, v) in e.iter().chain(p.iter()) {
            assert!(*v < b.of(name), "{label}, {prec:?}: step {k}: {name}: {v:e} (bound {:e})", b.of(name));
            match *name {
                "alpha" => alpha = alpha.max(*v),
                "nut" | "k" | "omega" => turbulence = turbulence.max(*v),
                "classes" => classes = classes.max(*v),
                "d32" => d32 = d32.max(*v),
                "sum" => sum = sum.max(*v),
                _ => fields = fields.max(*v),
            }
        }
    }
    let mut differ = 0;
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert!(g.substeps.abs_diff(c.substeps) <= slack, "{label}, {prec:?}: sub-steps of step {}: {} against the CPU's {}", k + 1, g.substeps, c.substeps);
        differ += usize::from(g.substeps != c.substeps);
    }
    let ledger = ledger_errors(&d.gpu.ledger, &d.cpu.solver.ledger, b.stats);
    let (hg, hc) = (d.gpu.holdup().unwrap(), d.cpu.solver.holdup());
    let holdup = if hc > 1e-12 { (hg / hc - 1.0).abs() } else { (hg - hc).abs() };
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let imbalance = ed.abs().max(ec.abs()) / d.volume();
    println!(
        "TABLE | {label} | {prec:?} | {} steps | fields {fields:.1e} | alpha {alpha:.1e} | turbulence {turbulence:.1e} | classes {classes:.1e} | d32 {d32:.1e} | sum {sum:.1e} | ledger {ledger:.1e} | hold-up {holdup:.1e} | imbalance {imbalance:.1e} | sub-steps differ in {differ} steps",
        d.checks.last().map_or(0, |c| c.0)
    );
    assert!(holdup < b.stats, "{label}, {prec:?}: the hold-up {hg} against the CPU's {hc}");
    assert!(imbalance < b.stats, "{label}, {prec:?}: the volumes are off by {ed:e} and {ec:e} m3");
    classes.max(d32)
}

/// The bound of 32-bit runs on the volumes, the hold-up and the ledger (the design's).
const STATS_32: f64 = 1e-5;

/// `setup` run on the device alone for the time steps `dts`, its state on the host.
fn device_only(ctx: &Arc<GpuContext>, prec: Precision, setup: &Setup, dts: &[f64]) -> EulerianRun {
    let (mut host, _) = eulerian_run(setup, "Column", column_mesh()).unwrap();
    let mut g = gpu_with(ctx, &host.solver, prec).unwrap_or_else(|e| panic!("{e}"));
    if let Some(t) = g.turb.as_mut() {
        t.controls = tight_for(prec);
    }
    for dt in dts {
        g.step(*dt).unwrap();
    }
    g.to_host(&mut host.solver).unwrap();
    host
}

/// The smallest and largest Sauter mean diameter of the cells, m.
fn d32_range(s: &TwoFluid) -> (f64, f64) {
    let d = &pop_of(s).d32_ref;
    (d.iter().fold(f64::INFINITY, |m, x| m.min(*x)), d.iter().fold(0.0f64, |m, x| m.max(*x)))
}

/// The sources change the device's own run: the same case with no break-up and no coalescence, on the same time steps, ends elsewhere than the case
/// with them by far more than the agreement with the CPU (the classes by more than 1e-3 of the largest volume fraction and the Sauter diameter of
/// some cell by more than 0.3 percent, where the two sides agree to 1e-9 and better), so a device that left the sources out could not have passed.
/// Returns the differences of the two device runs by field.
fn sources_matter(ctx: &Arc<GpuContext>, prec: Precision, d: &Drive, without: &Setup) -> Errors {
    let (lo, hi) = d32_range(&d.host.solver);
    println!("the Sauter mean diameter of the cells at the end: {:.3} to {:.3} mm", lo * 1e3, hi * 1e3);
    let other = device_only(ctx, prec, without, &d.dts);
    let mut e = state_errors(&d.host.solver, &other.solver);
    e.extend(pop_errors(&d.host.solver, &other.solver));
    show("the device with the sources against the device without them", &e);
    assert!(get(&e, "classes") > 1e-3 && get(&e, "d32") > 3e-3, "the sources move the device's run by {e:?} only");
    e
}

/// The k-omega SST column with a sparger whose 7 mm bubbles fall between two classes (7 and 8 of ten: the inlet brings two class shares) and 3 mm
/// ones to start with (between classes 3 and 4) with both turbulent kernels, 30 steps on the CPU's time steps (at most 20 ms: the plume rises
/// 15 cm) in 64-bit numbers, the dissipation rate from the SST's own k and eddy viscosity and again with the floor of 0.3 W/kg: at steps 1, 5, 15
/// and 30 the fields, the classes' fractions, the Sauter diameter, the eddy viscosity, k and omega against the CPU's, the sub-steps of every step,
/// the hold-up and the ledger; and the sources are in the run (the device's run without them is far from it).
#[test]
fn the_sst_column_with_both_turbulent_kernels_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (ls, pb, none) = (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}), json!({"type": "none"}));
    for (name, floor) in [("SST, Luo and Svendsen with Prince and Blanch", 0.0), ("SST, Luo and Svendsen with Prince and Blanch, floor 0.3 W/kg", 0.3)] {
        let case = Case::new(name, sst_column(population(10, ls.clone(), pb.clone(), floor)), 30, 0.02, &[1, 5, 15]);
        let mut eps_max = 0.0f64;
        let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, g, st| {
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
            let eps = g.internal("popeps").unwrap();
            eps_max = eps[..eps.len() / 2].iter().fold(eps_max, |m, x| m.max(*x));
        });
        let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-9, sum: 1e-13, stats: 1e-9 };
        check_run(name, Precision::F64, &d, &b, 0);
        let nut = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
        println!("the largest eddy viscosity {nut:.3e} m2/s, the largest dissipation rate of the SST in the run {eps_max:.3e} W/kg");
        assert!(nut > 1e-6 && eps_max > 0.0, "the turbulence has developed: {nut:e} {eps_max:e}");
        sources_matter(&ctx, Precision::F64, &d, &sst_column(population(10, none.clone(), none.clone(), floor)));
    }
}

/// The laminar column with both turbulent kernels (the dissipation rate is the floor's, 0.3 W/kg, everywhere there is gas: the cells without gas and
/// the transport's own clips keep the host's skip rules busy), 30 steps in 64-bit numbers: the same bounds as the SST column's.
#[test]
fn the_laminar_column_with_both_turbulent_kernels_and_a_floor_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (ls, pb, none) = (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}), json!({"type": "none"}));
    let name = "laminar, Luo and Svendsen with Prince and Blanch, floor 0.3 W/kg";
    let case = Case::new(name, laminar_column(population(10, ls, pb, 0.3)), 30, 0.02, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |_, _, _| {});
    let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-9, sum: 1e-13, stats: 1e-9 };
    check_run(name, Precision::F64, &d, &b, 0);
    sources_matter(&ctx, Precision::F64, &d, &laminar_column(population(10, none.clone(), none, 0.3)));
}

/// The constant kernels in a run, with the mixed-precision pressure solve (a 64-bit state, the multigrid cycle in 32-bit numbers as the preconditioner of
/// a 64-bit conjugate gradient): the laminar column with a constant break-up and coalescence, 20 steps, to the bounds of the pressure solve of the
/// sixth work package.
#[test]
fn the_constant_kernels_with_the_mixed_pressure_solve_agree_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let mixed = GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() };
    let name = "constant kernels, mixed solve";
    let pop = population(10, json!({"type": "constant", "frequency": 0.8}), json!({"type": "constant", "rate": 2e-7}), 0.0);
    let case = Case::new(name, laminar_column(pop), 20, 0.02, &[1, 5]);
    let d = drive(&ctx, Precision::F64, mixed, &case, |_, _, _| {});
    let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-9, sum: 1e-13, stats: 1e-9 };
    check_run(name, Precision::F64, &d, &b, 0);
    println!("the last step's pressure solves: {:?}", d.gpu.pressure_report());
}

/// The SST column in 32-bit numbers (20 steps, both turbulent kernels, the SST's own dissipation rate and with the floor): the fields, the eddy
/// viscosity, k and omega within 1e-3 (the bound of the fifth work package's SST column; the run measures 1e-5), the classes and the Sauter diameter
/// within 1e-4 (the work package's criterion; the run measures 3e-7), the classes' sum within 1e-5 of the volume fraction (it measures 5e-9), the
/// hold-up, the volumes and the ledger within 1e-5.
#[test]
fn the_sst_column_with_both_turbulent_kernels_in_32_bit_numbers() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (ls, pb) = (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}));
    for (name, floor) in [("SST, Luo and Svendsen with Prince and Blanch", 0.0), ("SST, Luo and Svendsen with Prince and Blanch, floor 0.3 W/kg", 0.3)] {
        let case = Case::new(name, sst_column(population(10, ls.clone(), pb.clone(), floor)), 20, 0.02, &[1, 5]);
        let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &case, |k, _, st| {
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        });
        let b = Bounds { fields: 1e-3, alpha: 1e-3, turbulence: 1e-3, classes: 1e-4, sum: 1e-5, stats: STATS_32 };
        check_run(name, Precision::F32, &d, &b, 1);
    }
}

/// The plan that rides on the first corrector's can run again in a step: a multigrid solve that is refused after its assembly has run and before
/// its first iteration makes the pressure ladder queue the assembly, with the sources in front of it, in the next attempt's submission once more,
/// and the sources are not repeatable (the flag that stops that is the next test's). The refusal that a test can make is the early one, the
/// topology of the host's copy of the mesh being that of another mesh, which comes before the first submission, so the plan runs once, in the
/// fallback attempt, and this test does not prove the flag (taking the flag's reading out of the kernel leaves it green). What it shows is that the
/// run through a refusal agrees with the CPU's to 1e-9 over 6 steps, the step with the refusal included, on the laminar column with both turbulent
/// kernels and a floor of 0.3 W/kg.
#[test]
fn the_sources_agree_with_the_cpu_through_a_refused_multigrid_set_up() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let pop = population(10, json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}), 0.3);
    let setup = laminar_column(pop);
    let (mut cpu, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
    let (other, _) = eulerian_run(&setup, "Column", stage_mesh()).unwrap();
    let mut g = gpu_with(&ctx, &host.solver, Precision::F64).unwrap();
    g.dev.attach_topology(&other.solver.m);
    let mut first = None;
    for k in 0..6 {
        let dt = cpu.solver.max_dt().min(0.02);
        cpu.solver.step(dt).unwrap();
        g.step(dt).unwrap();
        if k == 0 {
            first = Some(g.pressure_report());
        }
    }
    let first = first.unwrap();
    println!("the first step's pressure solves: {first:?}; the reason: {:?}", g.pressure_fallback);
    assert!(g.pressure_fallback.as_ref().is_some_and(|r| r.contains("topology")), "{:?}", g.pressure_fallback);
    assert_eq!(first.fallbacks, 1, "the multigrid solve was refused once, in the first step: {first:?}");
    g.to_host(&mut host.solver).unwrap();
    let p = pop_errors(&host.solver, &cpu.solver);
    show("the run with a refused multigrid solve, the population", &p);
    assert!(get(&p, "classes") < 1e-9 && get(&p, "d32") < 1e-9 && get(&p, "sum") < 1e-13, "{p:?}");
}

/// The plan of the sources queued twice after one clearing of the flag (what a refusal of the multigrid set-up after the assembly has run makes of
/// the first corrector's plan) is the plan queued once, bit for bit in 64-bit numbers, on the CPU's SST column after 8 steps with both turbulent
/// kernels and a floor of 0.3 W/kg, and the sources moved the classes (by 4.6e-2 of the largest volume fraction); a second call of the stage (the next
/// step's, which clears the flag) takes the next step of the sources, which moves them again.
#[test]
fn the_plan_of_the_sources_queued_twice_in_a_step_takes_effect_once() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup = sst_column(population(10, json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}), 0.3));
    let (mut cpu, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
    let dt = advance_cpu(&mut cpu, 8, 0.02);
    let start = pop_of(&cpu.solver).frac.clone();
    let amax = cpu.solver.alpha.iter().fold(0.0f64, |m, x| m.max(*x));
    let mut states = Vec::new();
    for (runs, calls) in [(1usize, 1usize), (2, 1), (3, 1), (1, 2)] {
        let mut g = gpu_with(&ctx, &cpu.solver, Precision::F64).unwrap();
        for _ in 0..calls {
            g.population_sources_runs(dt, runs).unwrap();
        }
        let (mut host, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
        g.to_host(&mut host.solver).unwrap();
        states.push(pop_of(&host.solver).frac.clone());
    }
    let differ = |a: &[Vec<f64>], b: &[Vec<f64>]| (0..a.len()).fold(0.0f64, |m, i| m.max(rel_to(&a[i], &b[i], amax)));
    let moved = differ(&states[0], &start);
    println!(
        "the sources moved the classes by {moved:.1e} of the largest volume fraction; queued twice and three times against once: {:.1e} and {:.1e}; two steps against one: {:.1e}",
        differ(&states[1], &states[0]),
        differ(&states[2], &states[0]),
        differ(&states[3], &states[0])
    );
    assert!(moved > 1e-2, "{moved:e}");
    assert_eq!(differ(&states[1], &states[0]), 0.0);
    assert_eq!(differ(&states[2], &states[0]), 0.0);
    assert!(differ(&states[3], &states[0]) > 1e-3, "the next step's sources act again");
}

/// The kernels of the sources bind 3 (`k_eu_popeps`), 9 (`k_eu_pop_src`) and 1 (`k_eu_popdone`) arrays: after a step of the SST column with both
/// turbulent kernels, in both precisions, the widest kernel this process has built is within the limit of storage buffers every device has.
#[test]
fn no_kernel_binds_more_arrays_than_the_limit_with_the_sources() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let setup = sst_column(population(10, json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}), 0.3));
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        let (run, _) = eulerian_run(&setup, "Column", column_mesh()).unwrap();
        let mut g = gpu_with(&ctx, &run.solver, prec).unwrap();
        g.step(0.01).unwrap();
        let (n, name) = widest_kernel();
        println!("{prec:?}: the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
        assert!(n <= MAX_BOUND_ARRAYS, "{name} binds {n} arrays");
    }
}

// ---- what the sources cost ----------------------------------------------------------------------------------------------------------------

/// The population balance at the phase's own diameter: the smallest class is the 3 mm of the phase (the sparger's bubbles too), so all the dispersed
/// volume is in the one class and the Sauter diameter is the phase's, to round-off; with a break-up at a constant frequency of zero (`kernel`: the
/// device runs the dissipation rate, the sources and the Sauter diameters of the cells in every step and they change nothing) or with no kernel
/// at all. The two cases are the same flow: the cost comparisons need them to take the same pressure iterations.
fn neutral_column(kernel: bool, sst: bool) -> Setup {
    let breakup = if kernel { json!({"type": "constant", "frequency": 0.0}) } else { json!({"type": "none"}) };
    let pop = json!({"classes": 10, "smallest": 0.003, "largest": 0.009, "breakup": breakup, "coalescence": {"type": "none"}});
    let sparger = sparger(JG, None);
    setup_with(air(0.02, pop, false), json!([sparger, side_walls(), outlet_top()]), if sst { "k_omega_sst" } else { "laminar" }, [0.0, -9.80665, 0.0])
}

/// What one step took and cost: its sub-steps, the pressure iterations of all its solves (`GpuTwoFluid::pressure_report`) and the host's submissions,
/// read-backs, dispatches and buffer writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct StepCost {
    substeps: usize,
    solver_iterations: usize,
    submits: u64,
    readbacks: u64,
    dispatches: u64,
    writes: u64,
}

/// What a step costs the host: the submissions, read-backs, dispatches and buffer writes per step over `steps` steps of 10 ms after three of warming
/// up, the submissions of the first step, the sub-steps of every step, the pressure iterations of the steps counted (the last corrector's of each step)
/// and the cost of every step by itself.
struct Cost {
    submits: f64,
    readbacks: f64,
    dispatches: f64,
    writes: f64,
    first: f64,
    substeps: Vec<usize>,
    iterations: usize,
    total_dispatches: u64,
    per_step: Vec<StepCost>,
}

/// The step the counting starts at: after the first and two steps of warming up.
const COUNTED_FROM: usize = 3;

/// One step of 10 ms, what it cost, and the pressure iterations of its last corrector.
fn one_step(g: &mut GpuTwoFluid) -> (StepCost, usize) {
    let before = gpu::stats();
    let st = g.step(0.01).unwrap();
    let d = gpu::stats().since(before);
    let cost = StepCost {
        substeps: st.substeps,
        solver_iterations: g.pressure_report().iterations,
        submits: d.submits,
        readbacks: d.readbacks,
        dispatches: d.dispatches,
        writes: d.writes,
    };
    (cost, st.pressure_iterations)
}

fn cost_of(ctx: &Arc<GpuContext>, prec: Precision, s: &Setup, steps: usize) -> Cost {
    let (run, _) = eulerian_run(s, "Column", column_mesh()).unwrap();
    let mut g = gpu_with(ctx, &run.solver, prec).unwrap();
    let mut per_step = Vec::new();
    for _ in 0..COUNTED_FROM {
        per_step.push(one_step(&mut g).0);
    }
    let mut iterations = 0;
    for _ in 0..steps {
        let (cost, last) = one_step(&mut g);
        per_step.push(cost);
        iterations += last;
    }
    let counted = &per_step[COUNTED_FROM..];
    let n = steps as f64;
    let sum = |f: fn(&StepCost) -> u64| counted.iter().map(f).sum::<u64>();
    Cost {
        submits: sum(|c| c.submits) as f64 / n,
        readbacks: sum(|c| c.readbacks) as f64 / n,
        dispatches: sum(|c| c.dispatches) as f64 / n,
        writes: sum(|c| c.writes) as f64 / n,
        first: per_step[0].submits as f64,
        substeps: per_step.iter().map(|c| c.substeps).collect(),
        iterations,
        total_dispatches: sum(|c| c.dispatches),
        per_step,
    }
}

/// The counted steps whose solves the two cases took the same way: the same sub-steps and the same pressure iterations (all the correctors') in the step
/// and in the step before it (the first block of iterations of a solve is sized by what the step before needed, so a step after one that took another
/// count may submit and dispatch differently).
fn clean_steps(a: &Cost, b: &Cost) -> Vec<usize> {
    let same = |k: usize| a.per_step[k].substeps == b.per_step[k].substeps && a.per_step[k].solver_iterations == b.per_step[k].solver_iterations;
    (COUNTED_FROM..a.per_step.len()).filter(|&k| same(k) && same(k - 1)).collect()
}

/// The steps the two cases took the same way are found as they should be.
#[test]
fn the_steps_with_the_same_solves_are_picked_out() {
    let step = |substeps: usize, solver_iterations: usize| StepCost { substeps, solver_iterations, submits: 7, readbacks: 7, dispatches: 400, writes: 20 };
    let cost = |steps: Vec<StepCost>| Cost {
        submits: 7.0,
        readbacks: 7.0,
        dispatches: 400.0,
        writes: 20.0,
        first: 7.0,
        substeps: steps.iter().map(|c| c.substeps).collect(),
        iterations: 0,
        total_dispatches: 0,
        per_step: steps,
    };
    // 3 warming-up steps and 6 counted ones, 12 solver iterations in each
    let a = cost((0..9).map(|_| step(2, 12)).collect());
    assert_eq!(clean_steps(&a, &a), vec![3, 4, 5, 6, 7, 8]);
    // one step of the second case takes another iteration: that step and the one after it are not clean, the first counted ones stay clean
    let mut other: Vec<StepCost> = (0..9).map(|_| step(2, 12)).collect();
    other[5] = step(2, 13);
    assert_eq!(clean_steps(&a, &cost(other)), vec![3, 4, 7, 8]);
    // a step of the warming-up that took another sub-step spoils the first counted step too
    let mut other: Vec<StepCost> = (0..9).map(|_| step(2, 12)).collect();
    other[2] = step(3, 12);
    assert_eq!(clean_steps(&a, &cost(other)), vec![4, 5, 6, 7, 8]);
}

/// The host's cost of a step with the sources of the population balance on (design R2, work package E7): the same submissions and read-backs per step
/// as the case with the transport of the classes alone (7 laminar and 8 turbulent in this column, at most the 8 and 9 of the fifth work package), in
/// both precisions, and only dispatches more: the dissipation rate of the cells, the sources, the flag that says they ran and one for the Sauter
/// diameters of each chunk of eight classes, that is `3 + chunks` per step whatever the number of sub-steps and pressure iterations, which is what
/// the difference of the two cases' dispatches comes to exactly (the cases take the same sub-steps and pressure iterations: the kernel moves
/// nothing, so the flow is the same). That holds for the 8 steps together in 64-bit numbers. In 32-bit numbers the two flows are the same only to
/// round-off, and on a card a pressure solve may take an iteration more or less in a step, so there the counts are checked in each step whose solves
/// (and those of the step before) were the same in both cases, and those have to be at least half of the steps.
#[test]
fn the_sources_add_dispatches_to_a_step_and_no_submission_or_read_back() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let chunks = 2u64;
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, sst, limit, dispatch_limit) in [("laminar", false, 8.0, 784.0), ("SST", true, 9.0, 924.0)] {
            let steps = 8;
            let with = cost_of(&ctx, prec, &neutral_column(true, sst), steps);
            let without = cost_of(&ctx, prec, &neutral_column(false, sst), steps);
            let extra = with.total_dispatches as i64 - without.total_dispatches as i64;
            let expected = (steps as u64 * (3 + chunks)) as i64;
            let clean = clean_steps(&with, &without);
            let solver_iterations = |c: &Cost| c.per_step[COUNTED_FROM..].iter().map(|s| s.solver_iterations).collect::<Vec<_>>();
            println!(
                "TABLE | cost of a step with the sources | {name} | {prec:?} | {:.2} submissions and {:.2} read-backs per step (without: {:.2} and {:.2}), {:.0} dispatches per step (without: {:.0}), {:.1} buffer writes (without {:.1}); the first step {} submissions (without {}); {extra} more dispatches in {steps} steps ({expected} expected from 3 + {chunks} chunks per step); sub-steps {:?}; {} of the {steps} steps took the same solves in both cases ({:?} pressure iterations, without: {:?})",
                with.submits,
                with.readbacks,
                without.submits,
                without.readbacks,
                with.dispatches,
                without.dispatches,
                with.writes,
                without.writes,
                with.first,
                without.first,
                &with.substeps[COUNTED_FROM..],
                clean.len(),
                solver_iterations(&with),
                solver_iterations(&without)
            );
            if prec == Precision::F64 {
                assert_eq!(
                    (&with.substeps, with.iterations),
                    (&without.substeps, without.iterations),
                    "{name}, {prec:?}: the two cases take the same sub-steps and pressure iterations"
                );
                assert_eq!(with.submits, without.submits, "{name}, {prec:?}: submissions per step");
                assert_eq!(with.readbacks, without.readbacks, "{name}, {prec:?}: read-backs per step");
                assert_eq!(with.writes, without.writes, "{name}, {prec:?}: buffer writes per step");
                assert_eq!(extra, expected, "{name}, {prec:?}: the sources' dispatches");
            } else {
                // In 32-bit numbers the flows of the two cases are the same only to round-off (the kernel with a break-up frequency of zero moves nothing,
                // but its renormalisation of the classes is made in 32-bit numbers, and a device's division need not be the correctly rounded one: 2.5 units
                // in the last place in WGSL), so the flow moves by 1e-7 and a pressure solve may take one iteration more or less in a step (on the 4070 Ti the
                // laminar case's 8 steps took 37 against 36 iterations). The accounting holds step by step in the steps whose solves were the same in both
                // cases, and those are most of them.
                assert!(
                    clean.len() * 2 >= steps,
                    "{name}, {prec:?}: only {} of the {steps} steps took the same solves in both cases ({:?} pressure iterations, without: {:?}; sub-steps {:?}, without: {:?})",
                    clean.len(),
                    solver_iterations(&with),
                    solver_iterations(&without),
                    &with.substeps[COUNTED_FROM..],
                    &without.substeps[COUNTED_FROM..]
                );
                for &k in &clean {
                    let (a, b) = (with.per_step[k], without.per_step[k]);
                    assert_eq!(a.submits, b.submits, "{name}, {prec:?}: submissions of step {k}");
                    assert_eq!(a.readbacks, b.readbacks, "{name}, {prec:?}: read-backs of step {k}");
                    assert_eq!(a.writes, b.writes, "{name}, {prec:?}: buffer writes of step {k}");
                    assert_eq!(a.dispatches as i64 - b.dispatches as i64, 3 + chunks as i64, "{name}, {prec:?}: the sources' dispatches in step {k}");
                }
            }
            assert!(with.first <= without.first + 1.0 && with.first <= 16.0, "{name}, {prec:?}: the first step costs {} submissions (without: {})", with.first, without.first);
            assert!(
                with.submits <= limit && with.readbacks <= limit,
                "{name}, {prec:?}: {} submissions and {} read-backs per step (at most {limit})",
                with.submits,
                with.readbacks
            );
            assert!(with.dispatches <= dispatch_limit, "{name}, {prec:?}: {} dispatches per step (at most {dispatch_limit}, the fifth work package's limit)", with.dispatches);
        }
    }
}

/// The sources stage alone, in a column of `classes` classes with both turbulent kernels and with none: one submission, no read-back, and `3 + chunks`
/// dispatches (the dissipation rate, the sources, the flag and the Sauter diameters of the chunks) against `chunks` for the case without a kernel
/// (the Sauter diameters alone); in both precisions.
#[test]
fn the_sources_stage_is_one_submission_of_three_dispatches_and_one_per_chunk() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (ls, pb, none) = (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}), json!({"type": "none"}));
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for classes in [2usize, 8, 9, 17, 40] {
            let chunks = classes.div_ceil(8) as u64;
            for (name, bu, co, expected) in [("both kernels", ls.clone(), pb.clone(), 3 + chunks), ("no kernel", none.clone(), none.clone(), chunks)] {
                let (run, _) = eulerian_run(&laminar_column(population(classes, bu, co, 0.3)), "Column", stage_mesh()).unwrap();
                let mut g = gpu_with(&ctx, &run.solver, prec).unwrap();
                let before = gpu::stats();
                g.population_sources(0.01).unwrap();
                let d = gpu::stats().since(before);
                println!(
                    "TABLE | the sources stage | {prec:?} | {classes} classes | {chunks} chunks | {name}: {} submissions, {} read-backs, {} dispatches ({expected} expected)",
                    d.submits, d.readbacks, d.dispatches
                );
                assert_eq!((d.submits, d.readbacks, d.dispatches), (1, 0, expected), "{prec:?}, {classes} classes, {name}");
            }
        }
    }
}

/// `phase_times()` with the sources: the population's share holds them (the run of the plan in a submission of its own in a profiled step), is positive
/// and a part of the step; the phases add up to the step's time; and a profiled run gives the unprofiled run's classes, Sauter diameters and fields
/// (to what the order of the submissions leaves: nothing in 64-bit numbers on this device) with both turbulent kernels, the laminar column with a
/// floor and the SST column.
#[test]
fn the_phase_times_have_the_sources_in_the_population_share_and_the_run_is_the_same() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (ls, pb) = (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"}));
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, s) in [("laminar", laminar_column(population(10, ls.clone(), pb.clone(), 0.3))), ("SST", sst_column(population(10, ls.clone(), pb.clone(), 0.0)))] {
            let (run, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
            let mut plain = gpu_with(&ctx, &run.solver, prec).unwrap();
            let mut timed = gpu_with(&ctx, &run.solver, prec).unwrap();
            timed.profile = true;
            for k in 0..5 {
                plain.step(0.01).unwrap();
                timed.step(0.01).unwrap();
                let t = timed.phase_times();
                let sum = t.transport + t.population + t.assembly + t.pressure_solve + t.correction + t.turbulence;
                println!("{name} {prec:?} step {k}: {t:?} (phases add up to {sum:.4} s)");
                assert!(t.transport > 0.0 && t.population > 0.0 && t.assembly > 0.0 && t.pressure_solve > 0.0 && t.correction > 0.0 && t.step > 0.0, "{t:?}");
                assert!(sum <= t.step * 1.0001 + 1e-6 && sum >= 0.8 * t.step, "the phases are most of the step: {sum} against {}", t.step);
            }
            let (mut ha, mut hb) = (eulerian_run(&s, "Column", column_mesh()).unwrap().0, eulerian_run(&s, "Column", column_mesh()).unwrap().0);
            plain.to_host(&mut ha.solver).unwrap();
            timed.to_host(&mut hb.solver).unwrap();
            let mut e = state_errors(&hb.solver, &ha.solver);
            e.extend(pop_errors(&hb.solver, &ha.solver));
            show(&format!("{name} {prec:?}: profiled run against the unprofiled"), &e);
            let bound = if prec == Precision::F64 { 1e-9 } else { 2e-3 };
            assert!(worst(&e) < bound, "{name} {prec:?}: {e:?}");
        }
    }
}

// ---- the 32-bit decision ------------------------------------------------------------------------------------------------------------------

/// `PopBal::cell_sources` for both turbulent kernels with every number of the type `$t` (`f32` or `f64`) on the host: the host's own expressions, to
/// tell what 32-bit arithmetic does to the scheme from what the device's kernel does. Returns the classes and the steps the inner loop took.
macro_rules! cell_sources_in {
    ($name:ident, $t:ident) => {
        #[allow(clippy::too_many_arguments, clippy::excessive_precision)]
        fn $name(x: &[f64], d: &[f64], a: &[f64], dt: f64, eps: f64, rho_c: f64, nu_c: f64, sigma: f64) -> (Vec<f64>, usize) {
            use std::$t::consts::PI;
            let nc = x.len();
            let conv = |v: &[f64]| -> Vec<$t> { v.iter().map(|&q| q as $t).collect() };
            let (x, d, mut a) = (conv(x), conv(d), conv(a));
            let (dt, eps, rho_c, nu_c, sigma) = (dt as $t, eps as $t, rho_c as $t, nu_c as $t, sigma as $t);
            let alpha: $t = a.iter().sum();
            let gl: [($t, $t); 5] = [
                (0.148_874_338_981_631_2 as $t, 0.295_524_224_714_752_9 as $t),
                (0.433_395_394_129_247_2 as $t, 0.269_266_719_309_996_4 as $t),
                (0.679_409_568_299_024_4 as $t, 0.219_086_362_515_982 as $t),
                (0.865_063_366_688_984_5 as $t, 0.149_451_349_150_580_6 as $t),
                (0.973_906_528_517_171_7 as $t, 0.066_671_344_308_688_14 as $t),
            ];
            let gauss = |lo: $t, hi: $t| {
                let (h, m) = (0.5 * (hi - lo), 0.5 * (lo + hi));
                let mut v = vec![];
                for (q, w) in gl {
                    v.push((m - h * q, h * w));
                    v.push((m + h * q, h * w));
                }
                v
            };
            let nodes = gauss(0.0, 0.5);
            let distribute = |v: $t| -> Vec<(usize, $t)> {
                if v <= x[0] {
                    vec![(0, v / x[0])]
                } else if v >= x[nc - 1] {
                    vec![(nc - 1, v / x[nc - 1])]
                } else {
                    let i = x.partition_point(|&xi| xi <= v) - 1;
                    let hi = (v - x[i]) / (x[i + 1] - x[i]);
                    vec![(i, 1.0 - hi), (i + 1, hi)]
                }
            };
            let ln_film = ((1e-4 as $t) / (1e-8 as $t)).ln();
            let mut hjk = vec![vec![0.0 as $t; nc]; nc];
            for j in 0..nc {
                for k in j..nc {
                    let (dj, dk) = (d[j], d[k]);
                    let u = |q: $t| 1.4 * eps.cbrt() * q.cbrt();
                    let theta = 0.25 * PI * (dj + dk).powi(2) * (u(dj).powi(2) + u(dk).powi(2)).sqrt();
                    let r = 0.5 / (1.0 / (0.5 * dj) + 1.0 / (0.5 * dk));
                    let t_drain = (r.powi(3) * rho_c / (16.0 * sigma.max(1e-12))).sqrt() * ln_film;
                    let tau = r.powf(2.0 / 3.0) / eps.cbrt();
                    let lam = (-(t_drain / tau)).exp();
                    hjk[j][k] = theta * lam;
                    hjk[k][j] = hjk[j][k];
                }
            }
            let mut brk: Vec<Vec<($t, $t)>> = vec![vec![]; nc];
            let eta = (nu_c.powi(3) / eps).powf(0.25);
            for k in 0..nc {
                let xi_min = 11.4 * eta / d[k];
                if xi_min >= 1.0 {
                    continue;
                }
                let pre = 0.923 * (1.0 - alpha).max(0.0) * (eps / (d[k] * d[k])).cbrt();
                let chi = 12.0 * sigma / (2.0 * rho_c * eps.powf(2.0 / 3.0) * d[k].powf(5.0 / 3.0));
                let inner = gauss(xi_min.ln(), 0.0);
                for &(f, w) in &nodes {
                    let cf = f.powf(2.0 / 3.0) + (1.0 - f).powf(2.0 / 3.0) - 1.0;
                    let integral: $t = inner
                        .iter()
                        .map(|&(t, wt)| {
                            let xi = t.exp();
                            wt * xi * (1.0 + xi).powi(2) * xi.powf(-11.0 / 3.0) * (-chi * cf * xi.powf(-11.0 / 3.0)).exp()
                        })
                        .sum();
                    brk[k].push((f, w * pre * integral));
                }
            }
            let any_brk = brk.iter().any(|b| !b.is_empty());
            let any_coal = hjk.iter().any(|r| r.iter().any(|&v| v > 0.0));
            if !any_brk && !any_coal {
                return (a.iter().map(|&v| v as f64).collect(), 0);
            }
            let (mut t, mut guard) = (0.0 as $t, 0usize);
            let mut dn = vec![0.0 as $t; nc];
            while t < dt && guard < 400 {
                guard += 1;
                let n: Vec<$t> = (0..nc).map(|i| a[i] / x[i]).collect();
                dn.iter_mut().for_each(|v| *v = 0.0);
                let mut loss = vec![0.0 as $t; nc];
                for j in 0..nc {
                    for k in j..nc {
                        let r = hjk[j][k] * n[j] * n[k] * if j == k { 0.5 } else { 1.0 };
                        if r <= 0.0 {
                            continue;
                        }
                        dn[j] -= r;
                        dn[k] -= r;
                        for (i, w) in distribute(x[j] + x[k]) {
                            dn[i] += r * w;
                        }
                    }
                    loss[j] += (0..nc).map(|k| hjk[j][k] * n[k]).sum::<$t>();
                }
                for k in 0..nc {
                    for &(f, g) in &brk[k] {
                        let r = g * n[k];
                        if r <= 0.0 {
                            continue;
                        }
                        dn[k] -= r;
                        for v in [f * x[k], (1.0 - f) * x[k]] {
                            for (i, w) in distribute(v) {
                                dn[i] += r * w;
                            }
                        }
                        loss[k] += g;
                    }
                }
                let fastest = loss.iter().copied().fold(0.0, $t::max);
                let h = if fastest > 0.0 { (0.2 / fastest).min(dt - t) } else { dt - t };
                let h = if guard == 400 { dt - t } else { h };
                for i in 0..nc {
                    a[i] = (a[i] + h * dn[i] * x[i]).max(0.0);
                }
                t += h;
            }
            let after: $t = a.iter().sum();
            if after > 0.0 {
                let k = alpha / after;
                a.iter_mut().for_each(|v| *v *= k);
            }
            (a.iter().map(|&v| v as f64).collect(), guard)
        }
    };
}
cell_sources_in!(host_sources_32, f32);
cell_sources_in!(host_sources_64, f64);

/// The kernels in 32-bit numbers (both turbulent ones with Prince and Blanch's published constants and Luo and Svendsen's 0.923 and 2, the constant ones,
/// each alone and together) against the host's 64-bit sources, cell by cell, in the steps a run takes (1 ms to 100 ms) with 6 to 40 classes: how far the
/// classes are from the host's in a cell (of its volume fraction), the cells above 1e-4, and the sum of a cell's classes against what went in. The
/// measurement behind the decision table of `gpu`.
#[test]
fn the_kernels_in_32_bit_numbers_agree_with_the_cpu_cell_by_cell_to_what_the_numbers_hold() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F32);
    let pb = Coalescence::PrinceBlanch { initial_film: 1e-4, final_film: 1e-8, factor: 1.0 };
    let ls = Breakup::LuoSvendsen { coefficient: 0.923, beta: 2.0 };
    let (mut worst, mut over, mut cells, mut volume) = (0.0f64, 0usize, 0usize, 0.0f64);
    for (k, &nc) in [6usize, 10, 25, 40].iter().enumerate() {
        for (j, &dt) in [1e-3, 1e-2, 0.1].iter().enumerate() {
            let sample = random_cells(500 + (10 * k + j) as u64, CELLS, nc, false);
            for (label, breakup, coalescence) in [
                ("constant coalescence", Breakup::None, Coalescence::Constant { rate: 1e-8 }),
                ("constant break-up", Breakup::Constant { frequency: 0.7 }, Coalescence::None),
                ("constant break-up and coalescence", Breakup::Constant { frequency: 20.0 }, Coalescence::Constant { rate: 1e-7 }),
                ("Prince and Blanch", Breakup::None, pb),
                ("Luo and Svendsen", ls, Coalescence::None),
                ("Prince and Blanch with Luo and Svendsen", ls, pb),
            ] {
                let ps = kernel_settings(nc, breakup, coalescence, 0.0);
                let r = sweep(&g, Precision::F32, &ps, &sample, dt);
                println!(
                    "TABLE | {label} | F32 | {nc} classes | dt {dt:e} s | worst {:.1e} of the cell's volume fraction (cell {}), {} of {} cells above 1e-4 | classes' sum {:.1e} of the input's",
                    r.worst, r.cell, r.over, r.cells, r.volume
                );
                (worst, over, cells, volume) = (worst.max(r.worst), over + r.over, cells + r.cells, volume.max(r.volume));
            }
        }
    }
    println!("32-bit sweeps: worst {worst:.1e} of the cell's volume fraction, {over} of {cells} cells above 1e-4, the classes' sum within {volume:.1e} of the input's");
    assert!(worst < 3e-3 && volume < 1e-6 && over * 500 < cells, "{worst:e} {over} {cells} {volume:e}");
}

/// The brief's worry about 32-bit numbers: the number of bubbles in a cubic metre of a cell and the products of two of them grow as the bubbles
/// shrink (1e9 for 1 mm bubbles, 1e15 for 10 microns at a volume fraction of 0.4, whose squares 1e30 are still below the 3e38 of the largest 32-bit
/// number), so the kernel keeps the counts as they are, without a scaling by the smallest class's volume. Classes from 10 microns to 1 mm (10 and
/// 25 of them), the six kernel sets and steps of 1 ms to 0.1 s against the host's 64-bit sources, 32-bit numbers: every class is a number, the classes'
/// sum is the input's to 1e-6, and the classes are within 1e-3 of the cell's volume fraction (the bound of the sweeps of the larger bubbles).
#[test]
fn the_kernels_in_32_bit_numbers_need_no_scaling_of_the_counts_down_to_bubbles_of_ten_microns() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F32);
    let pb = Coalescence::PrinceBlanch { initial_film: 1e-4, final_film: 1e-8, factor: 1.0 };
    let ls = Breakup::LuoSvendsen { coefficient: 0.923, beta: 2.0 };
    let (mut worst, mut over, mut cells, mut volume, mut changed) = (0.0f64, 0usize, 0usize, 0.0f64, 0usize);
    for (k, &nc) in [10usize, 25].iter().enumerate() {
        for (j, &dt) in [1e-3, 1e-2, 0.1].iter().enumerate() {
            let sample = random_cells(700 + (10 * k + j) as u64, CELLS, nc, false);
            for (label, breakup, coalescence) in [
                ("constant coalescence", Breakup::None, Coalescence::Constant { rate: 1e-12 }),
                ("constant break-up", Breakup::Constant { frequency: 0.7 }, Coalescence::None),
                ("constant break-up and coalescence", Breakup::Constant { frequency: 20.0 }, Coalescence::Constant { rate: 1e-11 }),
                ("Prince and Blanch", Breakup::None, pb),
                ("Luo and Svendsen", ls, Coalescence::None),
                ("Prince and Blanch with Luo and Svendsen", ls, pb),
            ] {
                let ps = kernel_settings_between(nc, 10e-6, 1e-3, breakup, coalescence, 0.0);
                let r = sweep(&g, Precision::F32, &ps, &sample, dt);
                println!(
                    "TABLE | {label}, bubbles of 10 microns to 1 mm | F32 | {nc} classes | dt {dt:e} s | worst {:.1e} of the cell's volume fraction (cell {}), {} of {} cells above 1e-4 | classes' sum {:.1e} of the input's | the sources changed {} cells",
                    r.worst, r.cell, r.over, r.cells, r.volume, r.changed
                );
                (worst, over, cells, volume, changed) = (worst.max(r.worst), over + r.over, cells + r.cells, volume.max(r.volume), changed + r.changed);
            }
        }
    }
    println!("32-bit sweeps of small bubbles: worst {worst:.1e} of the cell's volume fraction, {over} of {cells} cells above 1e-4, the classes' sum within {volume:.1e} of the input's, {changed} cells changed");
    assert!(worst < 3e-3 && volume < 1e-6 && over * 200 < cells && changed > cells / 10, "{worst:e} {over} {cells} {volume:e} {changed}");
}

/// What the cells that disagree by more than 1e-4 in the 32-bit sweeps have in common: the host's inner loop runs out its 400 steps there (the last step
/// takes what is left of the step in one go: an explicit step of several times the stable one, which turns the round-off of the 32-bit classes into a
/// difference of 1e-3 to 1e-4), and the host's own 32-bit arithmetic (the same expressions in `f32`) is as far from its 64-bit result as the device is, in
/// the same cell: it is the 32-bit numbers, not the kernel. Every such cell of the sweeps of both turbulent kernels together, bubbles of 0.5 to 12 mm
/// (steps of 10 ms, where there are two of them in 6 sweeps of 256 cells) and of 10 microns to 1 mm (steps of 10 ms and 0.1 s: 24 of 9216 cells in
/// the sweeps of the test above), is checked: 400 steps of the host's loop in 64-bit and in 32-bit numbers, and the host's 32-bit result as far from
/// its 64-bit one as the device's, within a factor of ten (three held on the software device; on the 4070 Ti, whose rounding of the same expressions
/// is another, one cell was a factor of 3.08 off).
#[test]
fn the_cells_that_disagree_in_32_bit_numbers_run_out_the_inner_loops_400_steps_in_either_precision() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let g = sweeper(&ctx, Precision::F32);
    let pb = Coalescence::PrinceBlanch { initial_film: 1e-4, final_film: 1e-8, factor: 1.0 };
    let ls = Breakup::LuoSvendsen { coefficient: 0.923, beta: 2.0 };
    let (mut found, mut worst_ratio) = (0, 1.0f64);
    for (label, lo, hi, nc, seed, dt) in [
        ("0.5 to 12 mm", 0.5e-3, 12e-3, 25usize, 521u64, 1e-2f64),
        ("0.5 to 12 mm", 0.5e-3, 12e-3, 40, 531, 1e-2),
        ("10 microns to 1 mm", 10e-6, 1e-3, 10, 701, 1e-2),
        ("10 microns to 1 mm", 10e-6, 1e-3, 10, 702, 0.1),
        ("10 microns to 1 mm", 10e-6, 1e-3, 25, 711, 1e-2),
        ("10 microns to 1 mm", 10e-6, 1e-3, 25, 712, 0.1),
    ] {
        let sample = random_cells(seed, CELLS, nc, false);
        let ps = kernel_settings_between(nc, lo, hi, ls, pb, 0.0);
        let r = sweep(&g, Precision::F32, &ps, &sample, dt);
        let host = PopBal::new(ps.clone(), &sample.alpha, 0);
        let mut here = 0;
        for c in (0..r.diffs.len()).filter(|&c| r.diffs[c] > 1e-4) {
            let a: Vec<f64> = (0..nc).map(|i| sample.frac[i][c]).collect();
            let total: f64 = a.iter().sum();
            let (want, steps64) = host_sources_64(&host.x, &ps.diameters, &a, dt, sample.eps[c], RHO_C, NU_C, SIGMA);
            let exact = host.cell_sources(a.clone(), dt, sample.eps[c], 1.0, total, RHO_C, NU_C, SIGMA);
            let (got, steps32) = host_sources_32(&host.x, &ps.diameters, &a, dt, sample.eps[c], RHO_C, NU_C, SIGMA);
            let e64 = (0..nc).fold(0.0f64, |m, i| m.max((want[i] - exact[i]).abs())) / total;
            let e32 = (0..nc).fold(0.0f64, |m, i| m.max((got[i] - exact[i]).abs())) / total;
            println!(
                "{label}, nc {nc}, dt {dt}: cell {c} (volume fraction {total:.2e}, {:.2e} W/kg): the device is {:.2e} off the host's 64-bit result; the host's 64-bit copy of the sources is {e64:.1e} off it ({steps64} steps), the host's own 32-bit arithmetic {e32:.2e} ({steps32} steps)",
                sample.eps[c], r.diffs[c]
            );
            assert!(e64 < 1e-13 && steps64 == 400 && steps32 == 400, "cell {c}: {e64:e} {steps64} {steps32}");
            // Both are the round-off of 32-bit numbers through the 400 steps of the loop, so they are of one size, but they are not equal: another rounding of the
            // same expressions (the device's fused multiply-add and its division, 2.5 units in the last place in WGSL) is off by another multiple of it. A factor of three
            // either way held on the software device; on the 4070 Ti one cell (158) was 1.2e-4 off where the host's 32-bit copy was 3.8e-4 off, a factor of 3.08, so the
            // bound is a factor of ten.
            let ratio = e32 / r.diffs[c];
            assert!(ratio > 0.1 && ratio < 10.0, "cell {c}: the host's 32-bit arithmetic is {e32:e} off, the device {:e} (a factor of {ratio:.2})", r.diffs[c]);
            worst_ratio = worst_ratio.max(ratio).max(1.0 / ratio);
            here += 1;
        }
        assert_eq!(here, r.over, "every cell above 1e-4 was looked at");
        found += here;
    }
    println!("{found} cells above 1e-4 looked at; the host's 32-bit arithmetic and the device are within a factor of {worst_ratio:.2} of each other in all of them");
    assert!(found >= 4, "the sweeps have cells that disagree: {found}");
}
