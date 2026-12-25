// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian two-fluid solver on the device in 32-bit numbers, with the mixed-precision pressure solve, and the robustness of its pressure
//! solve (`GpuTwoFluid`, work package E5), against the CPU's `TwoFluid::step` on the CPU's own time steps (`max_dt`, capped):
//!
//! * 32-bit numbers: the uniform swarm and the settling sand of the first work package, the bubble columns of the second (a sparger, a degassing
//!   top, a pressure outlet), the third's lift and lubrication and an unstable plume, the fourth's SST column, and a packed bed of 400 cells. The
//!   fields agree to the bounds asserted below (what a 32-bit run keeps of the 64-bit one: the decision table of the `gpu` module's documentation is
//!   made of these runs, each prints a `TABLE |` line), the volumes, the hold-up and the ledger to 1e-5. The pressure's stopping rule in 32-bit
//!   numbers is an absolute 1e-7 (`GpuTwoFluid::default_pressure_controls`); a relative one is shown to do worse in a packed bed. The turbulence's
//!   linear solves are compared at an absolute 1e-7 with no relative part (what 32-bit numbers resolve in fields of order one), at an absolute 1e-18
//!   (the tolerance of the 64-bit comparisons, which 32-bit solves reach as well) and with the production controls (a tenth of the initial residual
//!   above a floor of 1e-7, what the device comes with);
//! * the mixed-precision pressure solve (`DeviceMethod::PcgAmgMixed`: the 64-bit state with the multigrid cycle as a 32-bit preconditioner): its
//!   pressure against the 64-bit multigrid solve's (both at a tolerance of 1e-13, the pressures within 1e-8) on meshes of 256 and 400 cells, and
//!   20-step runs against the CPU (within 1e-9);
//! * the multigrid structure's rebuilds (design risk R2): how often the host builds the structure in a step (never after the first in a bubble column
//!   or in packed sand, in either precision), what a change of the settings does, the cells that make the strong and weak connections flip, and the
//!   ladder of pressure solvers (the multigrid solve, Jacobi-preconditioned CG, BiCGStab) with a first choice that runs out of iterations, one that
//!   is refused before its first iteration, and a solve nothing can finish (flagged in `PressureReport`, the step completes);
//! * the cost of a step for the host (submissions and read-backs from `gpu::stats()`, within the 8 laminar and 9 turbulent of the fourth work
//!   package; 7 and 8 are what is measured) in both precisions, and `phase_times()`.
//!
//! Skipped (with a message) where there is no adapter; the tests that need 64-bit floats in shaders are skipped where there are none. On a machine
//! without a GPU run them on a software Vulkan device: `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test -p
//! fluidcraft-fv --features gpu --test gpu_eulerian_f32 -- --test-threads=1 --nocapture`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::Pair;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::{Ledger, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, PressureReport};
use fluidcraft_fv::solve::{AmgSettings, Controls};
use fluidcraft_fv::turbulence::with_transport_controls;
use fluidcraft_fv::ScalarField;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, MutexGuard};

// ---- the cases (those of the other work packages' tests) ---------------------------------------------------------------------------------

/// A 2-D column `w` x `h` m of `nx` x `ny` cells: sides "left", "right", "bottom", "top".
fn column(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Water at rest under gravity with the Eulerian model `eulerian` and the boundaries `boundaries`, with the turbulence model `turbulence`.
fn setup_with(eulerian: Value, boundaries: Value, turbulence: &str) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": turbulence,
                     "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

fn setup(eulerian: Value, boundaries: Value) -> Setup {
    setup_with(eulerian, boundaries, "laminar")
}

/// The drag law and the properties of the first dispersed phase of the case (the laws the CPU test's assertions use).
fn pair_of(s: &Setup) -> Pair {
    let phys = s.physics.by_name("Water").unwrap();
    let mut e = phys.eulerian.clone().unwrap();
    e.refresh(s, phys);
    e.phases[0].pair(s, phys).unwrap()
}

/// The first work package's uniform swarm: 2 % of 3 mm bubbles, symmetry sides, walls above and below (2 x 60 cells).
fn swarm_with(diameter_cells: Value) -> Setup {
    setup(
        diameter_cells,
        json!([{"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
               {"name": "Ends", "surfaces": ["bottom", "top"], "type": "wall"}]),
    )
}

fn uniform_air(initial: f64) -> Value {
    json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": initial,
                       "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]})
}

fn swarm() -> Setup {
    swarm_with(uniform_air(0.02))
}

fn swarm_mesh() -> fluidcraft_mesh::PolyMesh {
    column(2, 60, 0.02, 0.6)
}

/// Sand (0.3 mm, 2650 kg/m3) of 10 % in the box above the height `y`, in a closed column.
fn sand_above(y: f64) -> Setup {
    setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003,
                           "start": [{"region": {"type": "box", "min": [-1.0, y, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.1}]}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]),
    )
}

fn sand() -> Setup {
    sand_above(0.05)
}

fn sand_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 20, 0.03, 0.1)
}

/// The packed bed: 400 cells, the sand of the upper 60 % of the column settles into a bed whose volume fraction passes 0.6 (the packing limit
/// is 0.64): the matrix of the pressure solve has the strongest variation of its coefficients of all the cases here.
fn packed_mesh() -> fluidcraft_mesh::PolyMesh {
    column(10, 40, 0.025, 0.1)
}

fn packed() -> Setup {
    sand_above(0.04)
}

/// The superficial gas velocity of the sparger of the bubble columns.
const JG: f64 = 0.005;

fn air(initial: f64) -> Value {
    uniform_air(initial)
}

fn sparger_at(jg: f64) -> Value {
    json!({"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
           "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, jg, 0.0]}]}})
}

fn sparger() -> Value {
    sparger_at(JG)
}

fn degassing_top() -> Value {
    json!({"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}})
}

fn outlet_top() -> Value {
    json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
}

fn side_walls() -> Value {
    json!({"name": "Walls", "surfaces": ["left", "right"], "type": "wall"})
}

fn degassing_column(initial: f64) -> Setup {
    setup(air(initial), json!([sparger(), side_walls(), degassing_top()]))
}

fn outlet_column(initial: f64) -> Setup {
    setup(air(initial), json!([sparger(), side_walls(), outlet_top()]))
}

/// The bubble columns' mesh: 8 x 32 cells, 8 x 10 mm each, 256 cells.
fn column_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 32, 0.08, 0.32)
}

/// The column with 6 mm bubbles, Ishii and Zuber's drag, a degassing top and the superficial gas velocity `jg`; `lateral` leaves Tomiyama's lift
/// and Antal's lubrication automatic, else they are none.
fn drift_column(jg: f64, lateral: bool) -> Setup {
    let interaction =
        if lateral { json!({"drag": {"type": "ishii_zuber"}}) } else { json!({"drag": {"type": "ishii_zuber"}, "lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}) };
    setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.006, "interaction": interaction}]}),
        json!([sparger_at(jg), side_walls(), degassing_top()]),
    )
}

/// The k-omega SST column of the fourth work package (air through the floor, walls, an outlet at the top).
fn turbulent_column(lateral: bool) -> Setup {
    let mut phase = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.0});
    if !lateral {
        phase["interaction"] = json!({"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}});
    }
    setup_with(json!({"phases": [phase]}), json!([sparger(), side_walls(), outlet_top()]), "k_omega_sst")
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

/// The device, when it has 64-bit floats in shaders (for the tests of the 64-bit and mixed-precision paths).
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

fn gpu_with(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
    let (fk, k) = kernels(ctx, prec);
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m)?);
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, prec)?);
    GpuTwoFluid::from_device(FvDevice::from_parts(ctx, fk, k, mesh, geom)?, s, options)
}

fn options_with(pressure: DeviceMethod, rule: Option<Controls>) -> GpuTwoFluidOptions {
    GpuTwoFluidOptions { pressure, pressure_controls: rule, ..GpuTwoFluidOptions::default() }
}

fn amg() -> DeviceMethod {
    DeviceMethod::PcgAmg(AmgSettings::gpu())
}

fn mixed() -> DeviceMethod {
    DeviceMethod::PcgAmgMixed(AmgSettings::gpu())
}

/// The turbulence's linear solves at the tightest tolerance 64-bit numbers allow (both sides of the 64-bit comparisons).
fn tight() -> Controls {
    Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }
}

/// The turbulence's solves of the device in the comparisons: the tightest tolerance in 64-bit numbers, an absolute 1e-7 with no relative part in 32-bit
/// ones (what 32-bit numbers resolve in fields of order one; the SST test runs the tightest tolerance in 32-bit numbers as well).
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

/// The turbulence model's fields of a solver: the eddy viscosity, k and omega (none of them, a laminar case).
fn turbulence_fields(s: &TwoFluid) -> [Vec<f64>; 3] {
    match s.turbulence.as_ref() {
        Some(t) => [t.nut().to_vec(), t.k().expect("k").to_vec(), t.omega().expect("omega").to_vec()],
        None => [vec![], vec![], vec![]],
    }
}

/// The differences of a pair of states, by the name of the field.
type Errors = Vec<(&'static str, f64)>;

/// The function that makes a case's mesh.
type MeshFn = fn() -> fluidcraft_mesh::PolyMesh;

/// A device solver of the packed-bed run with its pressure rule: the solver, its pressure reports added up, and its differences from the CPU's at the
/// steps checked.
type Side = (GpuTwoFluid, PressureReport, Vec<(usize, f64)>);

/// The fields of `a` (the device's, on the host) against `b` (the CPU's): the volume fraction, both velocities, the pressure, the three flux
/// arrays, the dispersed phase's face flux, and the turbulence (the eddy viscosity, k and omega) where the case has it.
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
    ];
    let (ta, tb) = (turbulence_fields(a), turbulence_fields(b));
    if !ta[0].is_empty() {
        e.push(("nut", rel(&ta[0], &tb[0])));
        e.push(("k", rel(&ta[1], &tb[1])));
        e.push(("omega", rel(&ta[2], &tb[2])));
    }
    e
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

// ---- running both sides -------------------------------------------------------------------------------------------------------------------

/// A case to run on both sides: `steps` steps on the CPU's time steps (`max_dt` capped at `cap`), compared at the steps in `at` and the last.
struct Case {
    name: &'static str,
    setup: Setup,
    mesh: MeshFn,
    steps: usize,
    cap: f64,
    at: Vec<usize>,
}

impl Case {
    fn new(name: &'static str, setup: Setup, mesh: MeshFn, steps: usize, cap: f64, at: &[usize]) -> Case {
        Case { name, setup, mesh, steps, cap, at: at.to_vec() }
    }
}

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver, the errors at the steps asked for, the
/// statistics of both sides' steps and the device's pressure report of every step.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    checks: Vec<(usize, Errors)>,
    stats: Vec<(StepStats, StepStats)>,
    reports: Vec<PressureReport>,
}

impl Drive {
    /// The pressure reports of all the steps added up.
    fn total(&self) -> PressureReport {
        self.reports.iter().fold(PressureReport::default(), |t, r| t.plus(r))
    }

    fn volume(&self) -> f64 {
        self.cpu.solver.m.mesh.cell_volumes().iter().sum()
    }
}

/// Run `case` on both sides in `prec` with the device's `options`. The turbulence's solves are at `tight_for(prec)` on the device and `tight()` on
/// the CPU unless `production` leaves the device's at what they come with. `each` sees the device after every step.
fn drive(ctx: &Arc<GpuContext>, prec: Precision, options: GpuTwoFluidOptions, case: &Case, production: bool, each: impl FnMut(usize, &GpuTwoFluid, &StepStats)) -> Drive {
    drive_with(ctx, prec, options, case, if production { None } else { Some(tight_for(prec)) }, each)
}

/// [`drive`] with the device's turbulence controls given: `None` leaves what the device comes with.
fn drive_with(
    ctx: &Arc<GpuContext>,
    prec: Precision,
    options: GpuTwoFluidOptions,
    case: &Case,
    turbulence: Option<Controls>,
    mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats),
) -> Drive {
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    let mut gpu = gpu_with(ctx, &host.solver, prec, options).unwrap_or_else(|e| panic!("{e}"));
    if let (Some(t), Some(c)) = (gpu.turb.as_mut(), turbulence) {
        t.controls = c;
    }
    let (mut checks, mut stats, mut reports) = (Vec::new(), Vec::new(), Vec::new());
    for k in 1..=case.steps {
        let dt = cpu.solver.max_dt().min(case.cap);
        let sc = with_transport_controls(tight(), || cpu.solver.step(dt)).unwrap();
        let sg = gpu.step(dt).unwrap();
        reports.push(gpu.pressure_report());
        each(k, &gpu, &sg);
        stats.push((sg, sc));
        if case.at.contains(&k) || k == case.steps {
            gpu.to_host(&mut host.solver).unwrap();
            let e = state_errors(&host.solver, &cpu.solver);
            show(
                &format!(
                    "{} {prec:?}, step {k} (dt {dt:.4} s, {} and {} sub-steps, {} pressure iterations on the device)",
                    case.name, sg.substeps, sc.substeps, sg.pressure_iterations
                ),
                &e,
            );
            checks.push((k, e));
        }
    }
    Drive { cpu, host, gpu, checks, stats, reports }
}

/// The run against the CPU's: every field at every check within `fields`, the count of sub-steps within `slack` of the CPU's in every step, the
/// device's hold-up within `stats` of the CPU's (relative), each phase's volume within `stats` of what the start and the boundary fluxes say (of the
/// domain's volume) and, with `open` boundaries, the ledger's entries within `stats` of the CPU's. Prints the line of the decision table and
/// returns the volumes' imbalance (of the domain's volume).
fn check_run(label: &str, prec: Precision, d: &Drive, fields: f64, stats: f64, slack: usize, open: bool) -> f64 {
    let mut worst_fields = 0.0f64;
    for (k, e) in &d.checks {
        for (name, v) in e {
            assert!(*v < fields, "{label}, {prec:?}: step {k}: {name}: {v:e} (bound {fields:e})");
            worst_fields = worst_fields.max(*v);
        }
    }
    let mut differ = 0;
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert!(g.substeps.abs_diff(c.substeps) <= slack, "{label}, {prec:?}: sub-steps of step {}: {} against the CPU's {}", k + 1, g.substeps, c.substeps);
        differ += usize::from(g.substeps != c.substeps);
    }
    let ledger = if open { ledger_errors(&d.gpu.ledger, &d.cpu.solver.ledger, stats) } else { 0.0 };
    let (hg, hc) = (d.gpu.holdup().unwrap(), d.cpu.solver.holdup());
    let holdup = if hc > 1e-12 { (hg / hc - 1.0).abs() } else { (hg - hc).abs() };
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let imbalance = ed.abs().max(ec.abs()) / d.volume();
    println!(
        "TABLE | {label} | {prec:?} | {} steps | fields {worst_fields:.1e} | ledger {ledger:.1e} | hold-up {holdup:.1e} | imbalance {imbalance:.1e} | sub-steps differ in {differ} steps",
        d.checks.last().map_or(0, |c| c.0)
    );
    assert!(holdup < stats, "{label}, {prec:?}: the hold-up {hg} against the CPU's {hc}");
    assert!(imbalance < stats, "{label}, {prec:?}: the volumes are off by {ed:e} and {ec:e} m3");
    imbalance
}

/// The bound of 32-bit runs on the volumes, the hold-up and the ledger (the design's).
const STATS_32: f64 = 1e-5;

// ---- 1. 32-bit numbers --------------------------------------------------------------------------------------------------------------------

/// The default stopping rules of the pressure solves (no device needed): the CPU's in 64-bit numbers, an absolute 1e-7 in 32-bit ones.
#[test]
fn the_default_pressure_rules_are_the_cpus_in_64_bit_and_an_absolute_one_in_32_bit() {
    let c64 = GpuTwoFluid::default_pressure_controls(Precision::F64);
    assert_eq!((c64.tolerance, c64.rel_tol, c64.max_iter), (1e-12, 0.0, 2000));
    let c32 = GpuTwoFluid::default_pressure_controls(Precision::F32);
    assert_eq!((c32.tolerance, c32.rel_tol, c32.max_iter), (1e-7, 0.0, 1000));
    let o = GpuTwoFluidOptions::default();
    assert!(matches!(o.pressure, DeviceMethod::PcgAmg(_)) && o.pressure_controls.is_none() && o.first_choice_iterations.is_none(), "{o:?}");
}

/// The first work package's uniform swarm (2 x 60 cells, 40 steps of at most 10 ms) in 32-bit numbers: the fields within 1e-4 of the CPU's at steps
/// 1, 5 and 40, the swarm in the middle rising at the slip of its drag law (to 1e-5), the volumes of both phases kept.
#[test]
fn a_uniform_swarm_in_32_bit_numbers_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let case = Case::new("uniform swarm", swarm(), swarm_mesh, 40, 0.01, &[1, 5]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &case, false, |_, _, _| {});
    check_run(case.name, Precision::F32, &d, 1e-4, STATS_32, 1, false);
    let total = d.total();
    assert_eq!((total.unconverged, total.fallbacks), (0, 0), "{total:?}");
    // the CPU test's assertions, on the device's state
    let pair = pair_of(&case.setup);
    let cc = d.host.solver.m.mesh.cell_centres();
    let mid = (0..cc.len()).min_by(|&a, &b| dist(&cc[a], [0.005, 0.3, 0.005]).total_cmp(&dist(&cc[b], [0.005, 0.3, 0.005]))).unwrap();
    let sv = &d.host.solver;
    let a = sv.alpha[mid];
    let slip = sv.ud_at(mid)[1] - sv.uc_at(mid)[1];
    let exact = pair.uniform_slip(a);
    let cpu_slip = d.cpu.solver.ud_at(mid)[1] - d.cpu.solver.uc_at(mid)[1];
    println!("device 32-bit: alpha {a}, slip {slip} m/s, drag law's {exact} m/s, the CPU's {cpu_slip} m/s");
    assert!((a - 0.02).abs() < 1e-6, "the middle is still the starting swarm: {a}");
    assert!((slip / exact - 1.0).abs() < 1e-5, "{slip} against {exact}");
    assert!((slip / cpu_slip - 1.0).abs() < 1e-5, "{slip} against the CPU's {cpu_slip}");
    let net = (1.0 - a) * sv.uc_at(mid)[1] + a * sv.ud_at(mid)[1];
    println!("net volume flux through the swarm {net:e} m/s (slip {slip})");
    assert!(net.abs() < 1e-4 * slip, "{net}");
}

fn dist(a: &[f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

/// The first work package's settling sand (6 x 20 cells, 100 steps of at most 20 ms) in 32-bit numbers: the fields within 2e-3 of the CPU's, each
/// phase's volume kept to 1e-5 at every step, the volume fraction between 0 and the packing limit (to what a 32-bit number holds) at every step.
#[test]
fn settling_sand_in_32_bit_numbers_agrees_with_the_cpu_and_keeps_each_phase() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let case = Case::new("settling sand", sand(), sand_mesh, 100, 0.02, &[1, 5, 50]);
    let (probe, _) = eulerian_run(&case.setup, "Column", sand_mesh()).unwrap();
    let vol: Vec<f64> = probe.solver.m.mesh.cell_volumes().to_vec();
    let total: f64 = vol.iter().sum();
    let (d0, c0) = probe.solver.volumes();
    let packing = probe.solver.settings.pair.packing;
    let mut worst_change = 0.0f64;
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &case, false, |k, g, st| {
        let a = g.alpha.download().unwrap();
        let dv: f64 = a.iter().zip(&vol).map(|(a, v)| a * v).sum();
        let cv: f64 = a.iter().zip(&vol).map(|(a, v)| (1.0 - a) * v).sum();
        worst_change = worst_change.max(((dv - d0) / d0).abs()).max(((cv - c0) / c0).abs());
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= packing + 1e-6, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    let imbalance = check_run(case.name, Precision::F32, &d, 2e-3, STATS_32, 1, false);
    println!("sand, 32-bit: worst relative change of a phase's volume {worst_change:e}, clipped {:e} m3 of {total:e}", d.gpu.ledger.clipped);
    assert!(worst_change < STATS_32, "{worst_change}");
    assert!(d.gpu.ledger.clipped.abs() < STATS_32 * total, "{}", d.gpu.ledger.clipped);
    assert!(imbalance < STATS_32);
    let t = d.total();
    assert_eq!((t.unconverged, t.fallbacks), (0, 0), "{t:?}");
    let bottom = d.host.solver.m.mesh.cell_centres().iter().position(|c| (c[0] - 0.015).abs() < 0.0026 && c[1] < 0.005).unwrap();
    assert!(d.host.solver.alpha[bottom] > 0.0, "sand has gathered at the bottom");
}

/// The second work package's bubble columns (8 x 32 cells, a sparger below) in 32-bit numbers: with a degassing top from water with no gas and with 5 %
/// gas, and with a pressure outlet: 60 steps of at most 20 ms. The fields within 5e-3 (the outlet column's plume is unstable: a difference in the
/// last bits grows by a factor of ten in 20 steps, so that is the bound of the pointwise fields at 60 steps, not of the solver), the ledger of what
/// crossed the boundaries, the hold-up and the volumes to 1e-5.
#[test]
fn bubble_columns_with_open_boundaries_in_32_bit_numbers_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let cases = [
        Case::new("degassing column", degassing_column(0.0), column_mesh, 60, 0.02, &[1, 20]),
        Case::new("degassing column with gas", degassing_column(0.05), column_mesh, 60, 0.02, &[1, 20]),
        Case::new("column with an outlet", outlet_column(0.0), column_mesh, 60, 0.02, &[1, 20]),
    ];
    for case in &cases {
        let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), case, false, |_, _, _| {});
        check_run(case.name, Precision::F32, &d, 5e-3, STATS_32, 1, true);
        let t = d.total();
        assert_eq!(t.unconverged, 0, "{}: {t:?}", case.name);
        let l = d.gpu.ledger;
        assert!(l.dispersed_in > 0.0 && (l.dispersed_out > 0.0 || l.level_out > 0.0), "gas went in and the column breathes out: {l:?}");
    }
}

/// The third work package's forces in 32-bit numbers: Tomiyama's lift and Antal's lubrication in a column of 6 mm bubbles (jg 0.01 m/s, 100 steps),
/// fields within 1e-4; and the unstable plume of the same column without them (jg 0.02 m/s, 100 steps), which amplifies what 32-bit numbers change in
/// the last bits, so its pointwise fields are held to 1e-2 and its hold-up and ledger (the statistics a column is run for) to 1e-5.
#[test]
fn lift_lubrication_and_an_unstable_plume_in_32_bit_numbers() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let forces = Case::new("lift and lubrication, 6 mm", drift_column(0.01, true), column_mesh, 100, 0.02, &[1, 20, 50]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &forces, false, |_, _, _| {});
    check_run(forces.name, Precision::F32, &d, 1e-4, STATS_32, 1, true);
    let plume = Case::new("unstable plume, jg 0.02", drift_column(0.02, false), column_mesh, 100, 0.02, &[1, 20, 50]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &plume, false, |_, _, _| {});
    check_run(plume.name, Precision::F32, &d, 1e-2, STATS_32, 1, true);
}

/// The fourth work package's SST column in 32-bit numbers (40 steps of at most 20 ms): with the turbulence's solves at an absolute 1e-7 the fields, the
/// eddy viscosity, k and omega are within 1e-3 of the CPU's (with the lift force and the lubrication too); with the production controls of the
/// turbulence's solves (a tenth of the initial residual above the same floor) and with the 64-bit comparisons' tolerance (an absolute 1e-18, which the
/// 32-bit solves reach as well: the residual a solve reports is its recurrence's) within 1e-3 as well. A tight rule is possible and buys little.
#[test]
fn an_sst_column_in_32_bit_numbers_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let plain = Case::new("SST column", turbulent_column(false), column_mesh, 40, 0.02, &[1, 5, 20]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &plain, false, |_, _, _| {});
    check_run(plain.name, Precision::F32, &d, 1e-3, STATS_32, 1, true);
    let nut = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    assert!(nut > 1e-6, "the turbulence has developed: {nut:e}");
    let lateral = Case::new("SST column with lift and lubrication", turbulent_column(true), column_mesh, 40, 0.02, &[1, 20]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &lateral, false, |_, _, _| {});
    check_run(lateral.name, Precision::F32, &d, 1e-3, STATS_32, 1, true);
    // the production controls: what the device comes with in 32-bit numbers
    let production = Case::new("SST column, production controls", turbulent_column(false), column_mesh, 40, 0.02, &[1, 20]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &production, true, |_, _, _| {});
    let c = d.gpu.turb.as_ref().unwrap().controls;
    println!("the device's controls of the turbulence solves in 32-bit numbers: {c:?}");
    assert!(c.tolerance >= 1e-7 && c.rel_tol > 0.0, "the floor of the arithmetic, the production fraction: {c:?}");
    check_run(production.name, Precision::F32, &d, 1e-3, STATS_32, 1, true);
    // the CPU's own rule (an absolute 1e-14 with a tenth of the initial residual): the relative part decides in this column, so the floor of the
    // device's tolerance changes nothing and the two runs end in the same state
    let cpu_rule = Case::new("SST column, the CPU's production rule", turbulent_column(false), column_mesh, 40, 0.02, &[]);
    let d_cpu_rule = drive_with(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &cpu_rule, Some(Controls { tolerance: 1e-14, rel_tol: 0.1, max_iter: 200 }), |_, _, _| {});
    let same = worst(&state_errors(&d_cpu_rule.host.solver, &d.host.solver));
    println!("TABLE | SST column | F32 | the CPU's production rule against the floored one: the fields differ by {same:.1e}");
    assert!(same < 1e-12, "the floor of 1e-7 changes nothing in this column: {same:e}");
    // the tolerance of the 64-bit comparisons
    let strict = Case::new("SST column, absolute 1e-18", turbulent_column(false), column_mesh, 40, 0.02, &[1, 5, 20]);
    let d = drive_with(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &strict, Some(tight()), |_, _, _| {});
    check_run(strict.name, Precision::F32, &d, 1e-3, STATS_32, 1, true);
}

/// The packed bed (400 cells, volume fractions past 0.6, 150 steps of at most 20 ms) in 32-bit numbers with the default pressure rule (absolute 1e-7):
/// the fields within 2e-3 of the CPU's at 60 steps and 5e-3 at 150, the multigrid structure built once, every solve meeting its rule. The same run
/// with other rules shows why that is the default: the residual a 32-bit conjugate-gradient solve reports is the recurrence's, which goes on falling
/// below what 32-bit numbers resolve, so an absolute 1e-12 is reached (at more than one and a half times the iterations) and agrees no better with the
/// CPU's result, and a rule relative to the initial residual (a thousandth) stops the solves where the velocities of the packed cells are still wrong:
/// it ends clearly worse (several times the difference of the absolute rule).
#[test]
fn a_packed_bed_in_32_bit_numbers_needs_the_absolute_pressure_rule() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = packed();
    let (mut cpu, _) = eulerian_run(&s, "Column", packed_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&s, "Column", packed_mesh()).unwrap();
    let rules: [(&str, Option<Controls>); 4] = [
        ("absolute 1e-7 (the default)", None),
        ("absolute 1e-9", Some(Controls { tolerance: 1e-9, rel_tol: 0.0, max_iter: 1000 })),
        ("absolute 1e-12", Some(Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 1000 })),
        ("relative 1e-3", Some(Controls { tolerance: 1e-7, rel_tol: 1e-3, max_iter: 1000 })),
    ];
    let mut sides: Vec<Side> =
        rules.iter().map(|(_, rule)| (gpu_with(&ctx, &host.solver, Precision::F32, options_with(amg(), *rule)).unwrap(), PressureReport::default(), Vec::new())).collect();
    let mut alpha_max = 0.0f64;
    for k in 1..=150 {
        let dt = cpu.solver.max_dt().min(0.02);
        cpu.solver.step(dt).unwrap();
        for (g, t, e) in sides.iter_mut() {
            let st = g.step(dt).unwrap();
            alpha_max = alpha_max.max(st.alpha_max);
            *t = t.plus(&g.pressure_report());
            if [1, 60, 150].contains(&k) {
                g.to_host(&mut host.solver).unwrap();
                e.push((k, worst(&state_errors(&host.solver, &cpu.solver))));
            }
        }
    }
    for ((name, _), (_, t, e)) in rules.iter().zip(&sides) {
        println!(
            "packed bed, 32-bit, pressure rule {name}: {} iterations in {} solves, unconverged {}, worst residual {:.1e}, differences {e:?}",
            t.iterations, t.solves, t.unconverged, t.worst_residual
        );
        println!("TABLE | packed bed, 32-bit pressure rule | {name} | iterations {} | 60 steps {:.1e} | 150 steps {:.1e}", t.iterations, e[1].1, e[2].1);
    }
    let (default, rest) = (&sides[0], &sides[1..]);
    assert!(alpha_max > 0.6, "the bed packs: {alpha_max}");
    assert!(default.2[1].1 < 2e-3 && default.2[2].1 < 5e-3, "absolute rule: {:?}", default.2);
    assert_eq!((default.1.unconverged, default.1.fallbacks), (0, 0), "{:?}", default.1);
    assert_eq!(default.1.amg_builds, 1, "the structure is built once: {:?}", default.1);
    assert!(rest[1].1.iterations as f64 > 1.5 * default.1.iterations as f64, "the tighter rule costs iterations: {:?} against {:?}", rest[1].1, default.1);
    assert!(rest[1].2[2].1 > 0.25 * default.2[2].1, "and gives no better agreement: {:?} against {:?}", rest[1].2, default.2);
    assert!(rest[2].2[2].1 > 5.0 * default.2[2].1, "the relative rule is worse by a wide margin: {:?} against {:?}", rest[2].2, default.2);
}

/// A column of 2000 cells (the multigrid hierarchy has more than one level: the coarsest has at most 128 unknowns) with sand settling out of its
/// upper half, in 32-bit numbers, 10 steps of at most 20 ms: the fields within 2e-3 of the CPU's, and the absolute pressure rule of 1e-7 is
/// reachable on a mesh of this size (every solve meets it, none goes down the ladder).
#[test]
fn a_column_of_two_thousand_cells_in_32_bit_numbers_meets_the_pressure_rule_and_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    fn mesh() -> fluidcraft_mesh::PolyMesh {
        column(20, 100, 0.1, 0.5)
    }
    let case = Case::new("two thousand cells of sand", sand_above(0.25), mesh, 10, 0.02, &[1, 5]);
    let d = drive(&ctx, Precision::F32, GpuTwoFluidOptions::default(), &case, false, |_, _, _| {});
    check_run(case.name, Precision::F32, &d, 2e-3, STATS_32, 1, false);
    let t = d.total();
    println!("pressure solves of the 2000-cell column in 32-bit numbers: {t:?}");
    assert_eq!((t.unconverged, t.fallbacks), (0, 0), "{t:?}");
    assert!(t.iterations < 40 * t.solves, "{t:?}");
}

// ---- 2. the mixed-precision pressure solve ------------------------------------------------------------------------------------------------

/// The mixed-precision solve (64-bit state, the multigrid cycle in 32-bit numbers as the preconditioner of a 64-bit flexible CG) against the 64-bit
/// multigrid solve in the same steps, both at a tight tolerance (1e-13): the pressure agrees to 1e-8 of its largest entry on a bubble column of 256
/// cells and the packed bed of 400, after every one of six steps; the solves are the mixed ones (`mixed_solves`) and the others' hierarchy is the
/// 64-bit one. In a 32-bit workspace `PcgAmgMixed` is `PcgAmg`: the same pressure to the last bit.
#[test]
fn the_mixed_pressure_solve_gives_the_pressure_of_the_64_bit_multigrid_solve() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let rule = Some(Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 4000 });
    let cases: [(&str, Setup, MeshFn); 2] = [("degassing column, 256 cells", degassing_column(0.0), column_mesh), ("packed bed, 400 cells", packed(), packed_mesh)];
    for (name, s, mesh) in cases {
        let (run, _) = eulerian_run(&s, "Column", mesh()).unwrap();
        assert!(run.solver.m.n_cells() >= 160);
        let mut a = gpu_with(&ctx, &run.solver, Precision::F64, options_with(amg(), rule)).unwrap();
        let mut b = gpu_with(&ctx, &run.solver, Precision::F64, options_with(mixed(), rule)).unwrap();
        let mut worst_p = 0.0f64;
        let mut worst_alpha = 0.0f64;
        for k in 1..=6 {
            let dt = a.max_dt().unwrap().min(0.02);
            a.step(dt).unwrap();
            let sb = b.step(dt).unwrap();
            let (pa, pb) = (a.p.cells.download().unwrap(), b.p.cells.download().unwrap());
            let e = rel(&pb, &pa);
            let ea = rel(&b.alpha.download().unwrap(), &a.alpha.download().unwrap());
            println!(
                "{name}, step {k}: the mixed solve's pressure differs from the 64-bit solve's by {e:.2e}, volume fraction {ea:.2e}, {} against {} iterations",
                sb.pressure_iterations, a.last.pressure_iterations
            );
            assert!(e < 1e-8, "{name}, step {k}: {e:e}");
            worst_p = worst_p.max(e);
            worst_alpha = worst_alpha.max(ea);
        }
        let (wa, wb) = (a.dev.work.as_ref().unwrap(), b.dev.work.as_ref().unwrap());
        println!(
            "TABLE | mixed pressure solve vs 64-bit multigrid | {name} | p {worst_p:.1e} | alpha {worst_alpha:.1e} | mixed solves {} (64-bit solves {})",
            wb.mixed_solves(),
            wa.damg_solves()
        );
        assert!(wb.mixed_solves() > 0 && wb.damg_solves() == 0, "the mixed solves ran in the mixed hierarchy: {} {}", wb.mixed_solves(), wb.damg_solves());
        assert!(wa.damg_solves() > 0 && wa.mixed_solves() == 0, "and the others in the 64-bit one: {} {}", wa.damg_solves(), wa.mixed_solves());
    }
    // a 32-bit workspace has no mixed cycle to use: the same solve as PcgAmg, bit for bit
    let (run, _) = eulerian_run(&degassing_column(0.0), "Column", column_mesh()).unwrap();
    let mut a = gpu_with(&ctx, &run.solver, Precision::F32, options_with(amg(), None)).unwrap();
    let mut b = gpu_with(&ctx, &run.solver, Precision::F32, options_with(mixed(), None)).unwrap();
    for _ in 0..3 {
        a.step(0.01).unwrap();
        b.step(0.01).unwrap();
    }
    let (pa, pb) = (a.p.cells.download().unwrap(), b.p.cells.download().unwrap());
    assert_eq!(pa, pb, "in a 32-bit workspace PcgAmgMixed is PcgAmg");
}

/// Full runs with the mixed-precision pressure solve against the CPU's, 20 steps of at most 20 ms: a bubble column with a degassing top, one with
/// an outlet, and the packed bed. Fields within 1e-9 (the bound of the 64-bit runs of the other work packages), the ledger of the boundaries within
/// 1e-9 and the volumes within 1e-12 of the domain's: the mixed solve does not cost accuracy.
#[test]
fn runs_with_the_mixed_pressure_solve_agree_with_the_cpu_to_1e_9() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let cases = [
        (Case::new("degassing column, mixed solve", degassing_column(0.0), column_mesh, 20, 0.02, &[1, 5]), true),
        (Case::new("column with an outlet, mixed solve", outlet_column(0.0), column_mesh, 20, 0.02, &[1, 5]), true),
        (Case::new("packed bed, mixed solve", packed(), packed_mesh, 20, 0.02, &[1, 5]), false),
    ];
    for (case, open) in &cases {
        let d = drive(&ctx, Precision::F64, options_with(mixed(), None), case, false, |_, _, _| {});
        let imbalance = check_run(case.name, Precision::F64, &d, 1e-9, 1e-9, 0, *open);
        assert!(imbalance < 1e-12, "{}: {imbalance:e}", case.name);
        let t = d.total();
        assert_eq!((t.unconverged, t.fallbacks, t.with_multigrid), (0, 0, t.solves), "{}: {t:?}", case.name);
        assert!(d.gpu.dev.work.as_ref().unwrap().mixed_solves() >= t.solves);
    }
}

// ---- 3. the multigrid structure's rebuilds and the ladder of solvers -----------------------------------------------------------------------

/// Run a case on the device alone with the device's own time steps (`max_dt` capped), returning the pressure report of every step.
fn run_alone(ctx: &Arc<GpuContext>, prec: Precision, options: GpuTwoFluidOptions, case: &Case) -> (GpuTwoFluid, EulerianRun, Vec<PressureReport>) {
    let (run, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    let mut g = gpu_with(ctx, &run.solver, prec, options).unwrap();
    let mut reports = Vec::new();
    for _ in 0..case.steps {
        let dt = g.max_dt().unwrap().min(case.cap);
        g.step(dt).unwrap();
        reports.push(g.pressure_report());
    }
    (g, run, reports)
}

/// How often the host builds the multigrid structure (the first solve of a run builds one, the strong and weak connections of the matrix turning to
/// the other kind in more than 3 percent build another): once in a run of the bubble columns and of the packed bed, in both precisions. The packed
/// bed's pressure matrix is the hard case; the factor between the largest and the smallest face coefficient of its inner faces stays small (drag
/// couples the phases, so the mixture's mobility follows the density of the mixture), which is why the structure does not change.
#[test]
fn the_multigrid_structure_is_built_once_in_bubble_columns_and_in_packed_sand() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let precs = [Precision::F64, Precision::F32];
    let packed_case = Case::new("packed bed", packed(), packed_mesh, 150, 0.02, &[]);
    let (g, run, reports) = run_alone(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &packed_case);
    let builds: Vec<usize> = reports.iter().map(|r| r.amg_builds).collect();
    let total = reports.iter().fold(PressureReport::default(), |t, r| t.plus(r));
    let gamma = g.internal("gamma").unwrap();
    let ni = run.solver.m.n_internal();
    let (lo, hi) = gamma[..ni].iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &x| (lo.min(x.abs()), hi.max(x.abs())));
    let (d, c) = g.volumes().unwrap();
    println!(
        "TABLE | structure builds | packed bed 150 steps | F64 | builds {} (all in step 1: {}) | face coefficient from {lo:.3e} to {hi:.3e} (factor {:.1})",
        builds.iter().sum::<usize>(),
        builds[0] == 1,
        hi / lo
    );
    assert_eq!(builds[0], 1, "the first step builds the structure");
    assert_eq!(builds.iter().sum::<usize>(), 1, "and no other step does: {builds:?}");
    assert_eq!((total.unconverged, total.fallbacks, total.with_multigrid), (0, 0, total.solves), "{total:?}");
    assert!(hi / lo < 20.0, "the face coefficients of the packed bed vary by a small factor: {}", hi / lo);
    assert!(d > 0.0 && c > 0.0);
    let columns = [
        Case::new("degassing column", degassing_column(0.0), column_mesh, 40, 0.02, &[]),
        Case::new("column with an outlet", outlet_column(0.0), column_mesh, 40, 0.02, &[]),
        Case::new("lift and lubrication", drift_column(0.01, true), column_mesh, 40, 0.02, &[]),
        Case::new("SST column", turbulent_column(true), column_mesh, 40, 0.02, &[]),
    ];
    for case in &columns {
        for prec in precs {
            let (_, _, reports) = run_alone(&ctx, prec, GpuTwoFluidOptions::default(), case);
            let builds: Vec<usize> = reports.iter().map(|r| r.amg_builds).collect();
            let total = reports.iter().fold(PressureReport::default(), |t, r| t.plus(r));
            println!(
                "TABLE | structure builds | {} 40 steps | {prec:?} | builds {} | pressure iterations {} in {} solves",
                case.name,
                builds.iter().sum::<usize>(),
                total.iterations,
                total.solves
            );
            assert_eq!(builds.iter().sum::<usize>(), 1, "{}, {prec:?}: {builds:?}", case.name);
            assert_eq!(builds[0], 1, "{}, {prec:?}: {builds:?}", case.name);
            assert_eq!((total.unconverged, total.fallbacks), (0, 0), "{}, {prec:?}: {total:?}", case.name);
        }
    }
}

/// A change of the multigrid settings (the strength threshold) makes the host build the structure again: a positive control for the counter, and
/// for the run that goes on with the new structure. The packed bed, 12 steps with the threshold alternating between steps: one build in every step
/// (the first corrector's, the next two correctors reuse it), the fields within 1e-9 of the CPU's.
#[test]
fn a_change_of_the_multigrid_settings_builds_the_structure_again_and_the_run_agrees() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let case = Case::new("packed bed, alternating threshold", packed(), packed_mesh, 12, 0.02, &[]);
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", packed_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", packed_mesh()).unwrap();
    let mut g = gpu_with(&ctx, &host.solver, Precision::F64, GpuTwoFluidOptions::default()).unwrap();
    let mut builds = Vec::new();
    for k in 0..case.steps {
        g.options.pressure = DeviceMethod::PcgAmg(AmgSettings { theta: if k % 2 == 0 { 0.25 } else { 0.1 }, ..AmgSettings::gpu() });
        let dt = cpu.solver.max_dt().min(case.cap);
        cpu.solver.step(dt).unwrap();
        g.step(dt).unwrap();
        builds.push(g.pressure_report().amg_builds);
    }
    g.to_host(&mut host.solver).unwrap();
    let e = state_errors(&host.solver, &cpu.solver);
    show("alternating threshold, last step", &e);
    println!("structure builds per step with the threshold alternating: {builds:?}");
    assert_eq!(builds, vec![1; case.steps], "one build in every step");
    assert!(worst(&e) < 1e-9, "{e:?}");
}

/// The cells that make strong and weak connections flip. In cells twice as tall as wide (12 x 24 cells on 0.08 x 0.32 m) the coupling across a
/// face of the long side is a quarter of the other's, which is the strength threshold (0.25) of the multigrid aggregation: the smallest change of the
/// face coefficients moves connections over it, and the structure is built again in most steps (at most once for each pressure solve of a step) of a
/// uniform swarm and of the same column with gas loaded into it in layers in the middle of the run (0.4 in the top quarter, rows of 0.5 beside 0.001,
/// bands four cells thick of 0.5 beside none). The run still agrees with the CPU's to 1e-9. In cells as tall as wide (10 x 40 cells), or with the
/// threshold off the edge (0.15), the same run builds the structure once. The device's pressure solve decides when to rebuild, nothing the caller does.
#[test]
fn layers_of_gas_in_tall_cells_build_the_structure_again_and_the_run_agrees_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    fn tall() -> fluidcraft_mesh::PolyMesh {
        column(12, 24, 0.08, 0.32)
    }
    fn square() -> fluidcraft_mesh::PolyMesh {
        column(10, 40, 0.08, 0.32)
    }
    let layers = |s: &mut TwoFluid, pattern: usize, dy: f64| {
        let cc = s.m.mesh.cell_centres();
        for (c, x) in cc.iter().enumerate() {
            let row = (x[1] / dy) as usize;
            s.alpha[c] = match pattern {
                0 => {
                    if row * 4 >= 3 * (0.32 / dy) as usize {
                        0.4
                    } else {
                        0.0
                    }
                }
                1 => {
                    if row.is_multiple_of(2) {
                        0.5
                    } else {
                        0.001
                    }
                }
                _ => {
                    if (row / 4).is_multiple_of(2) {
                        0.5
                    } else {
                        0.0
                    }
                }
            };
        }
    };
    let mut result = Vec::new();
    let cases = [
        ("tall cells, 12 x 24", tall as MeshFn, 0.32 / 24.0, 0.25),
        ("square cells, 10 x 40", square, 0.32 / 40.0, 0.25),
        ("tall cells, 12 x 24, threshold 0.15", tall, 0.32 / 24.0, 0.15),
    ];
    for (name, mesh, dy, theta) in cases {
        let s = swarm_with(uniform_air(0.02));
        let (mut cpu, _) = eulerian_run(&s, "Column", mesh()).unwrap();
        let (mut host, _) = eulerian_run(&s, "Column", mesh()).unwrap();
        let options = options_with(DeviceMethod::PcgAmg(AmgSettings { theta, ..AmgSettings::gpu() }), None);
        let mut g = gpu_with(&ctx, &cpu.solver, Precision::F64, options).unwrap();
        let mut worst_err = 0.0f64;
        let mut seq = Vec::new();
        for _ in 0..3 {
            let dt = 0.005;
            cpu.solver.step(dt).unwrap();
            g.step(dt).unwrap();
            seq.push(g.pressure_report().amg_builds);
        }
        for pattern in 0..3 {
            layers(&mut cpu.solver, pattern, dy);
            g.load(&cpu.solver).unwrap();
            for _ in 0..3 {
                let dt = 0.002;
                cpu.solver.step(dt).unwrap();
                g.step(dt).unwrap();
                seq.push(g.pressure_report().amg_builds);
            }
            g.to_host(&mut host.solver).unwrap();
            let e = state_errors(&host.solver, &cpu.solver);
            show(&format!("{name}, layers {pattern}"), &e);
            worst_err = worst_err.max(worst(&e));
            // The gas's velocity where there is next to no gas (the edges of the bands) is a momentum divided by the smallest fraction, 1e-6, so
            // that the stop of the pressure solves, 1e-12, shows there as 1e-8 of the velocities (2e-10 with the stop at 1e-14 on both sides).
            for (n, v) in &e {
                let bound = if matches!(*n, "ud" | "phi_c" | "phi_d") { 1e-7 } else { 1e-9 };
                assert!(*v < bound, "{name}, layers {pattern}: {n} {v:e}");
            }
        }
        println!("TABLE | structure builds per step | gas layers, {name} | F64 | the swarm's three steps, then three steps in each of three layered patterns: {seq:?} | fields {worst_err:.1e}");
        result.push((name, seq));
    }
    assert!(result[0].1[0] >= 1, "the first step builds the structure: {result:?}");
    assert!(result[0].1[1..].iter().sum::<usize>() >= 3, "connections flip in tall cells: {result:?}");
    assert!(result[0].1.iter().all(|&b| b <= 4), "at most one build for each pressure solve of a step (four in the first, with the projection): {result:?}");
    assert_eq!(result[1].1.iter().sum::<usize>(), 1, "and never in square ones: {result:?}");
    assert_eq!(result[2].1.iter().sum::<usize>(), 1, "nor in tall ones with the threshold off the edge: {result:?}");
}

/// The first choice of the ladder runs out of iterations (the multigrid solve is given one iteration): every solve falls back to
/// Jacobi-preconditioned CG from where the multigrid left the pressure, and the step still agrees with the CPU: 10 steps of the packed bed in 64-bit
/// numbers to 1e-9, in 32-bit numbers to 2e-3. The fallbacks are counted in `PressureReport`, none of the solves is flagged.
#[test]
fn a_multigrid_solve_that_runs_out_of_iterations_falls_back_to_jacobi_cg_and_the_step_agrees() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (prec, bound) in [(Precision::F64, 1e-9), (Precision::F32, 2e-3)] {
        if !ctx.supports(prec) {
            continue;
        }
        let options = GpuTwoFluidOptions { first_choice_iterations: Some(1), ..GpuTwoFluidOptions::default() };
        let case = Case::new("packed bed, multigrid given one iteration", packed(), packed_mesh, 10, 0.02, &[]);
        let d = drive(&ctx, prec, options, &case, false, |_, _, _| {});
        let t = d.total();
        println!("{prec:?}: {t:?}");
        assert!(t.solves >= 30, "{t:?}");
        assert_eq!(t.fallbacks, t.solves, "every solve fell back once: {t:?}");
        assert_eq!((t.with_cg, t.with_multigrid, t.with_bicgstab, t.unconverged), (t.solves, 0, 0, 0), "{t:?}");
        check_run(case.name, prec, &d, bound, if prec == Precision::F64 { 1e-9 } else { STATS_32 }, usize::from(prec == Precision::F32), false);
    }
}

/// The ladder's last rung: Jacobi-preconditioned CG as the first choice with ten iterations cannot finish the packed bed's solve, BiCGStab takes it
/// on from the pressure CG left and does (64-bit numbers, 10 steps, 1e-9 of the CPU's).
#[test]
fn a_cg_solve_that_runs_out_of_iterations_goes_on_with_bicgstab() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let options = GpuTwoFluidOptions { pressure: DeviceMethod::Pcg, first_choice_iterations: Some(10), ..GpuTwoFluidOptions::default() };
    let case = Case::new("packed bed, CG given ten iterations", packed(), packed_mesh, 10, 0.02, &[]);
    let d = drive(&ctx, Precision::F64, options, &case, false, |_, _, _| {});
    let t = d.total();
    println!("{t:?}");
    assert_eq!(t.fallbacks, t.solves, "every solve went down one rung: {t:?}");
    assert_eq!((t.with_bicgstab, t.with_cg, t.with_multigrid, t.unconverged), (t.solves, 0, 0, 0), "{t:?}");
    check_run(case.name, Precision::F64, &d, 1e-9, 1e-9, 0, false);
}

/// A solve that no method can finish (the multigrid solve given one iteration, 30 iterations at most for the others): the step does not fail, as the
/// CPU's does not when its solve ends at its iteration limit; the result is flagged: every solve of the step is counted unconverged and went
/// through all the rungs, the worst residual says how far it was, and the fields stay finite.
#[test]
fn a_solve_that_no_method_can_finish_is_flagged_and_the_step_completes() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&packed(), "Column", packed_mesh()).unwrap();
    let rule = Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 30 };
    let options = GpuTwoFluidOptions { pressure_controls: Some(rule), first_choice_iterations: Some(1), ..GpuTwoFluidOptions::default() };
    let mut g = gpu_with(&ctx, &run.solver, Precision::F64, options).unwrap();
    let mut t = PressureReport::default();
    for _ in 0..10 {
        let dt = g.max_dt().unwrap().min(0.02);
        let st = g.step(dt).unwrap();
        assert!(st.pressure_final > 1e-12, "the solve did not meet its rule: {}", st.pressure_final);
        t = t.plus(&g.pressure_report());
    }
    println!("{t:?}");
    assert_eq!(t.unconverged, t.solves, "every solve is flagged: {t:?}");
    assert_eq!(t.fallbacks, 2 * t.solves, "each went through the three rungs: {t:?}");
    assert!(t.worst_residual > 1e-12);
    let a = g.alpha.download().unwrap();
    assert!(a.iter().all(|x| x.is_finite() && *x >= 0.0), "the fractions stay in range");
}

/// A multigrid solve that is refused before its first iteration (here: the host's copy of the mesh topology is that of another mesh, so the hierarchy
/// cannot be made) is a failure the ladder takes over for the rest of the run: the step does not fail, `pressure_fallback` says why, the solves go on
/// with Jacobi-preconditioned CG, and the run agrees with the CPU's to 1e-9 in 10 steps of the packed bed.
#[test]
fn a_refused_multigrid_set_up_falls_back_for_the_rest_of_the_run_and_the_run_agrees() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let case = Case::new("packed bed, multigrid refused", packed(), packed_mesh, 10, 0.02, &[]);
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", packed_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", packed_mesh()).unwrap();
    let (other, _) = eulerian_run(&sand(), "Column", sand_mesh()).unwrap();
    let mut g = gpu_with(&ctx, &host.solver, Precision::F64, GpuTwoFluidOptions::default()).unwrap();
    g.dev.attach_topology(&other.solver.m);
    let mut first = None;
    let mut later = PressureReport::default();
    for k in 0..case.steps {
        let dt = cpu.solver.max_dt().min(case.cap);
        cpu.solver.step(dt).unwrap();
        g.step(dt).unwrap();
        if k == 0 {
            first = Some(g.pressure_report());
        } else {
            later = later.plus(&g.pressure_report());
        }
    }
    let first = first.unwrap();
    println!("first step {first:?}; the others {later:?}; the reason: {:?}", g.pressure_fallback);
    assert!(g.pressure_fallback.as_ref().is_some_and(|r| r.contains("topology")), "{:?}", g.pressure_fallback);
    assert_eq!(first.fallbacks, 1, "refused once: {first:?}");
    assert_eq!((first.with_cg, first.with_multigrid), (first.solves, 0), "{first:?}");
    assert_eq!((later.fallbacks, later.with_cg, later.unconverged), (0, later.solves, 0), "the rest of the run starts with CG: {later:?}");
    g.to_host(&mut host.solver).unwrap();
    let e = state_errors(&host.solver, &cpu.solver);
    show("multigrid refused, last step", &e);
    assert!(worst(&e) < 1e-9, "{e:?}");
}

// ---- 4. the cost of a step ----------------------------------------------------------------------------------------------------------------

/// What a step costs the host: the submissions, read-backs, dispatches and buffer writes per step over `steps` steps after three of warming up, and
/// the submissions of the first step (it builds the multigrid structure and projects the starting velocities).
fn cost_of(ctx: &Arc<GpuContext>, prec: Precision, s: &Setup, steps: usize) -> (f64, f64, f64, f64, f64) {
    let (run, _) = eulerian_run(s, "Column", column_mesh()).unwrap();
    let mut g = gpu_with(ctx, &run.solver, prec, GpuTwoFluidOptions::default()).unwrap();
    let start = gpu::stats();
    g.step(0.01).unwrap();
    let first = gpu::stats().since(start).submits as f64;
    for _ in 0..2 {
        g.step(0.01).unwrap();
    }
    let before = gpu::stats();
    for _ in 0..steps {
        g.step(0.01).unwrap();
    }
    let d = gpu::stats().since(before);
    let n = steps as f64;
    (d.submits as f64 / n, d.readbacks as f64 / n, d.dispatches as f64 / n, d.writes as f64 / n, first)
}

/// The host's cost of a step (design R2, work package E5): the submissions and read-backs per step of the 8 x 32 column with an outlet, in both
/// precisions, at most the 8 of the laminar step and the 9 of the turbulent one of the fourth work package, and the dispatches at most 864 and 1016
/// (784 and 924 before 2026-12-24: with the velocities of both phases from one mixed solve the correctors start further from the answer, 57 iterations a
/// step where it was 50, so 803 and 956 dispatches in 64-bit numbers where it was 724 and 869).
/// A step is a submission for the transport and two for each of the three pressure solves (the set-up of the multigrid solve and its iterations,
/// the assembly in the first and the correction in the last), plus the turbulence's: 7 and 8 when every solve's first block of iterations is enough,
/// which the number of iterations each corrector of the step needed the step before sizes. The first step (the projection of the starting fluxes and
/// the build of the multigrid structure, with no iteration counts to go by) costs at most 16 submissions.
#[test]
fn a_step_costs_at_most_eight_submissions_laminar_and_nine_turbulent_in_both_precisions() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, s, submits, dispatches) in [("laminar", outlet_column(0.0), 8.0, 864.0), ("SST", turbulent_column(false), 9.0, 1016.0)] {
            let (sub, rb, disp, writes, first) = cost_of(&ctx, prec, &s, 8);
            println!("TABLE | cost of a step | {name} | {prec:?} | {sub:.2} submissions, {rb:.2} read-backs, {disp:.0} dispatches, {writes:.1} buffer writes; the first step {first} submissions");
            assert!(first <= 16.0, "{name}, {prec:?}: the first step costs {first} submissions");
            assert!(sub <= submits, "{name}, {prec:?}: {sub} submissions per step (at most {submits})");
            assert!(rb <= submits, "{name}, {prec:?}: {rb} read-backs per step (at most {submits})");
            assert!(disp <= dispatches, "{name}, {prec:?}: {disp} dispatches per step (at most {dispatches})");
        }
    }
}

/// `phase_times()`: the wall time of the phases of a step run with `profile` set (transport, assembly, pressure solve, correction, turbulence) are
/// finite and not negative, add up to the step's time (to the host's own work between them: a few percent), the turbulence's is zero in a laminar
/// step and positive in a turbulent one, and a profiled run gives the unprofiled run's results (to the pressure solves' tolerance). Before a profiled
/// step they are all zero.
#[test]
fn the_phase_times_add_up_to_the_step_and_profiling_does_not_change_the_result() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, s) in [("laminar", outlet_column(0.0)), ("SST", turbulent_column(false))] {
            let (run, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
            let mut plain = gpu_with(&ctx, &run.solver, prec, GpuTwoFluidOptions::default()).unwrap();
            let mut timed = gpu_with(&ctx, &run.solver, prec, GpuTwoFluidOptions::default()).unwrap();
            let zero = timed.phase_times();
            assert_eq!((zero.step, zero.transport, zero.assembly, zero.pressure_solve, zero.correction, zero.turbulence), (0.0, 0.0, 0.0, 0.0, 0.0, 0.0));
            timed.profile = true;
            for k in 0..5 {
                plain.step(0.01).unwrap();
                timed.step(0.01).unwrap();
                let t = timed.phase_times();
                let sum = t.transport + t.assembly + t.pressure_solve + t.correction + t.turbulence;
                println!("{name} {prec:?} step {k}: {t:?} (phases add up to {sum:.4} s)");
                for v in [t.transport, t.assembly, t.pressure_solve, t.correction, t.turbulence, t.step] {
                    assert!(v.is_finite() && v >= 0.0, "{t:?}");
                }
                assert!(t.transport > 0.0 && t.assembly > 0.0 && t.pressure_solve > 0.0 && t.correction > 0.0 && t.step > 0.0, "{t:?}");
                assert!(sum <= t.step * 1.0001 + 1e-6, "the phases are inside the step: {sum} against {}", t.step);
                assert!(sum >= 0.8 * t.step, "the phases are most of the step: {sum} against {}", t.step);
                if name == "laminar" {
                    assert_eq!(t.turbulence, 0.0, "{t:?}");
                } else {
                    assert!(t.turbulence > 0.0, "{t:?}");
                }
            }
            let (mut ha, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
            let (mut hb, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
            plain.to_host(&mut ha.solver).unwrap();
            timed.to_host(&mut hb.solver).unwrap();
            let e = state_errors(&hb.solver, &ha.solver);
            show(&format!("{name} {prec:?}: profiled run against the unprofiled"), &e);
            let bound = if prec == Precision::F64 { 1e-9 } else { 2e-3 };
            assert!(worst(&e) < bound, "{name} {prec:?}: {e:?}");
        }
    }
}
