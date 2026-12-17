// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian two-fluid solver on the device with open boundaries (`GpuTwoFluid`, work package E2: inlets, pressure outlets, degassing
//! surfaces and the ledger of what crosses them) against the CPU's (`TwoFluid::step`), in 64-bit numbers, at the levels of the design's
//! agreement strategy:
//!
//! * the runs, on the same time steps (`TwoFluid::max_dt` of the CPU run, capped): the bubble column of `a_bubble_column_holds_up_what_the_slip_says`
//!   (8 x 32 cells, a sparger in the floor, a degassing top) and the same column open through a pressure outlet (the laminar form of
//!   `a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`), fields to 1e-9 at steps 1, 5 and the last, the hold-up, the ledger's six
//!   entries and the level flux of the degassing faces to 1e-9 of the CPU's, the ledger's imbalance to 1e-12 of what came in, and the
//!   CPU tests' own assertions on the device's state;
//! * the stages from one common state: the transport with the boundary fluxes of both signs (the count of sub-steps, the fractions, the
//!   mean fluxes and the six ledger entries to 1e-13) and one correction per kind of boundary (the corrected fluxes of the boundary faces, the
//!   level flux and the five sums it comes from to 1e-13 of the formulas of the CPU, the fields to 1e-9);
//! * three dimensions: a distorted box under a tilted gravity with all three kinds of boundary at once;
//! * the state goes back to the host and the CPU goes on from it (the level flux and the ledger with it), the widest kernel, and what a step
//!   costs the host.
//!
//! Skipped (with a message) where there is no adapter or no 64-bit floats in shaders; on a machine without a GPU run them on a software
//! Vulkan device: `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv
//! --features gpu --test gpu_eulerian_open`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::{column_holdup, Pair};
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::{Ledger, PatchBc, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{self, widest_kernel, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS};
use fluidcraft_fv::ScalarField;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::sync::{Arc, Mutex, MutexGuard};

// ---- the cases (the CPU tests' own) --------------------------------------------------------------------------------------------------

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

fn setup_with_gravity(eulerian: Value, boundaries: Value, gravity: [f64; 3]) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

/// Water at rest under gravity with the Eulerian model `eulerian` and the boundaries `boundaries`.
fn setup(eulerian: Value, boundaries: Value) -> Setup {
    setup_with_gravity(eulerian, boundaries, [0.0, -9.80665, 0.0])
}

fn pair_of(s: &Setup) -> Pair {
    let phys = s.physics.by_name("Water").unwrap();
    let mut e = phys.eulerian.clone().unwrap();
    e.refresh(s, phys);
    e.phases[0].pair(s, phys).unwrap()
}

/// The 3 mm air bubbles of the CPU tests' column (the lift and the wall lubrication none: the device has neither), with `initial` of them
/// in the water to start with.
fn air(initial: f64) -> Value {
    json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": initial,
                       "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]})
}

/// The superficial gas velocity of the sparger.
const JG: f64 = 0.005;

fn sparger() -> Value {
    json!({"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
           "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, JG, 0.0]}]}})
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

/// The bubble column of `a_bubble_column_holds_up_what_the_slip_says`: air comes in through the whole floor and leaves through a degassing top.
fn degassing_column(initial: f64) -> Setup {
    setup(air(initial), json!([sparger(), side_walls(), degassing_top()]))
}

/// The same column open at the top through a pressure outlet instead (the laminar form of `a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`).
fn outlet_column(initial: f64) -> Setup {
    setup(air(initial), json!([sparger(), side_walls(), outlet_top()]))
}

fn column_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 32, 0.08, 0.32)
}

// ---- the device ---------------------------------------------------------------------------------------------------------------------------

/// One test at a time on the device (the cases share it, and software Vulkan has few cores).
fn serial() -> MutexGuard<'static, ()> {
    static LOCK: Mutex<()> = Mutex::new(());
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) if c.f64 => {
            println!("GPU: {} (64-bit numbers in shaders)", c.adapter_name);
            Some(c)
        }
        Ok(c) => {
            println!("skipped: {} has no 64-bit floats in shaders (SHADER_F64)", c.adapter_name);
            None
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

type KernelPair = (Arc<FvKernels>, Arc<Kernels>);

/// The compiled kernels, shared between the cases of this file.
fn kernels(ctx: &Arc<GpuContext>) -> KernelPair {
    static KERNELS: Mutex<Option<KernelPair>> = Mutex::new(None);
    let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
    g.get_or_insert_with(|| (Arc::new(FvKernels::new(ctx, Precision::F64).unwrap()), Arc::new(Kernels::new(ctx, Precision::F64).unwrap()))).clone()
}

fn gpu_with(ctx: &Arc<GpuContext>, s: &TwoFluid, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
    let (fk, k) = kernels(ctx);
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m)?);
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, Precision::F64)?);
    GpuTwoFluid::from_device(FvDevice::from_parts(ctx, fk, k, mesh, geom)?, s, options)
}

fn gpu_for(ctx: &Arc<GpuContext>, s: &TwoFluid) -> GpuTwoFluid {
    gpu_with(ctx, s, GpuTwoFluidOptions::default()).unwrap_or_else(|e| panic!("{e}"))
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

/// The fields of `a` (the device's, on the host) against `b` (the CPU's): alpha, both velocities, pressure and the three flux arrays, and
/// the level flux of the degassing faces.
fn state_errors(a: &TwoFluid, b: &TwoFluid) -> Vec<(&'static str, f64)> {
    let fscale = largest(&[&b.phi_c, &b.phi_d]);
    vec![
        ("alpha", rel(&a.alpha, &b.alpha)),
        ("uc", rel(&cat(&a.uc), &cat(&b.uc))),
        ("ud", rel(&cat(&a.ud), &cat(&b.ud))),
        ("p", rel(&a.p.cells, &b.p.cells)),
        ("phi_c", rel(&a.phi_c, &b.phi_c)),
        ("phi_d", rel(&a.phi_d, &b.phi_d)),
        // the mixture's flux nearly cancels where the phases go opposite ways: measured against the phases' fluxes
        ("flux", rel_to(&a.flux, &b.flux, fscale)),
        ("gd", rel_to(&a.gd, &b.gd, fscale)),
        ("gc", rel_to(&a.gc, &b.gc, fscale)),
        ("level", rel_to(&a.level, &b.level, largest(&[&b.level]).max(1e-300))),
    ]
}

fn show(label: &str, e: &[(&str, f64)]) {
    let items: Vec<String> = e.iter().map(|(n, v)| format!("{n} {v:.1e}")).collect();
    println!("{label}: {}", items.join(", "));
}

fn worst(e: &[(&str, f64)]) -> f64 {
    e.iter().fold(0.0, |m, (_, v)| m.max(*v))
}

/// The ledger's entries of `a` against `b`'s, each to `tol` of the largest of what crossed the boundaries (the dispersed phase's entries
/// against the dispersed phase's, the continuous phase's and the level's against theirs); returns the worst.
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
        ("dispersed0", (a.dispersed0 - b.dispersed0).abs() / sd),
        ("continuous0", (a.continuous0 - b.continuous0).abs() / sc.max(b.continuous0)),
    ];
    let w = e.iter().fold(0.0f64, |m, (_, v)| m.max(*v));
    for (k, v) in e {
        assert!(v <= tol, "ledger entry {k}: {v:e} of the CPU's (a {a:?}, b {b:?})");
    }
    w
}

// ---- the runs -----------------------------------------------------------------------------------------------------------------------------

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver and the errors at the steps asked for.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dts: Vec<f64>,
    checks: Vec<(usize, Vec<(&'static str, f64)>)>,
    stats: Vec<(StepStats, StepStats)>,
}

/// `steps` steps of the case on both sides with the CPU's time steps (`max_dt` capped at `cap`), comparing at the steps in `at` and the last;
/// `each` sees the device after every step.
fn drive(
    ctx: &Arc<GpuContext>,
    s: &Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    steps: usize,
    cap: f64,
    at: &[usize],
    mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats),
) -> Drive {
    let (mut cpu, _) = eulerian_run(s, "Column", mesh()).unwrap();
    let (mut host, _) = eulerian_run(s, "Column", mesh()).unwrap();
    let mut gpu = gpu_for(ctx, &host.solver);
    let (mut dts, mut checks, mut stats) = (Vec::new(), Vec::new(), Vec::new());
    for k in 1..=steps {
        let dt = cpu.solver.max_dt().min(cap);
        let sc = cpu.solver.step(dt).unwrap();
        let sg = gpu.step(dt).unwrap();
        each(k, &gpu, &sg);
        dts.push(dt);
        stats.push((sg, sc));
        if at.contains(&k) || k == steps {
            gpu.to_host(&mut host.solver).unwrap();
            let e = state_errors(&host.solver, &cpu.solver);
            show(&format!("step {k} (dt {dt:.4} s, {} and {} sub-steps, {} pressure iterations on the device)", sg.substeps, sc.substeps, sg.pressure_iterations), &e);
            checks.push((k, e));
        }
    }
    Drive { cpu, host, gpu, dts, checks, stats }
}

/// The mirror of `a_bubble_column_holds_up_what_the_slip_says` (8 x 32 cells, a sparger in the floor and a degassing top), 60 steps of at most
/// 20 ms: the device's state agrees with the CPU's to 1e-9 at steps 1, 5 and 60, the hold-up is the CPU's to 1e-9, the ledger's six entries
/// and the level flux are the CPU's, the ledger balances to round-off (1e-12 of what came in) and the volume fraction stays in [0, 1].
#[test]
fn a_bubble_column_with_a_sparger_and_a_degassing_top_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = degassing_column(0.0);
    let d = drive(&ctx, &s, column_mesh, 60, 0.02, &[1, 5], |k, g, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        assert!(g.last.alpha_max == st.alpha_max);
    });
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let t: f64 = d.dts.iter().sum();
    let (hc, hd) = (d.cpu.solver.holdup(), d.gpu.holdup().unwrap());
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let l = d.gpu.ledger;
    println!("t = {t:.2} s: hold-up {hd:.8} (host {hc:.8}, relative difference {:.1e}), ledger {l:?}, imbalance {ed:e} {ec:e} m3", (hd / hc - 1.0).abs());
    let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
    println!("the ledger against the host's: worst {w:.1e} of what crossed");
    assert!((hd / hc - 1.0).abs() < 1e-9, "hold-up {hd} against the host's {hc}");
    assert!(ed.abs() < 1e-12 * l.dispersed_in, "{ed:e}");
    assert!(ec.abs() < 1e-12 * l.continuous0, "{ec:e}");
    // the device's volumes are the host's
    let (dv, cv) = d.gpu.volumes().unwrap();
    let (hdv, hcv) = d.host.solver.volumes();
    assert!((dv / hdv - 1.0).abs() < 1e-14 && (cv / hcv - 1.0).abs() < 1e-14, "{dv} {hdv} {cv} {hcv}");
    // the sparger's gas came in and the continuous phase left through the surface (the column swelled) and nothing the other way
    assert!(l.dispersed_in > 0.0 && l.level_out > 0.0 && l.continuous_in == 0.0 && l.continuous_out == 0.0, "{l:?}");
}

/// The same column with a little gas in the water to start with, so that the dispersed phase leaves through the degassing top from the first step
/// on (the ledger's dispersed-out entry and its sign split are in play) while the sparger's gas comes in: 60 steps against the CPU's.
#[test]
fn a_column_with_gas_in_it_degasses_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = degassing_column(0.05);
    let d = drive(&ctx, &s, column_mesh, 60, 0.02, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let l = d.gpu.ledger;
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
    println!("ledger {l:?}: against the host's worst {w:.1e}; imbalance {ed:e} {ec:e} m3");
    assert!(l.dispersed_in > 0.0 && l.dispersed_out > 0.0, "{l:?}");
    assert!(ed.abs() < 1e-12 * l.dispersed_in.max(l.dispersed_out) && ec.abs() < 1e-12 * l.continuous0, "{ed:e} {ec:e}");
}

/// The column of the CPU's checkpoint test (closed but for a degassing top, with gas in the water to start with and no inlet): the gas leaves
/// through the surface and the liquid's level settles (the level flux only goes one way), 60 steps against the CPU's.
#[test]
fn a_column_closed_but_for_a_degassing_top_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = setup(air(0.05), json!([{"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"}, degassing_top()]));
    let d = drive(&ctx, &s, column_mesh, 60, 0.02, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let l = d.gpu.ledger;
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
    println!("ledger {l:?}: worst against the host's {w:.1e}; imbalance {ed:e} {ec:e} m3");
    assert!(l.dispersed_in == 0.0 && l.dispersed_out > 0.0 && l.level_in > 0.0, "{l:?}");
    assert!(ed.abs() < 1e-12 * l.dispersed_out && ec.abs() < 1e-12 * l.continuous0, "{ed:e} {ec:e}");
}

/// The same column open through a pressure outlet at the top (laminar: the device has no turbulence yet): 60 steps against the CPU's, to
/// 1e-9 at steps 1, 5 and 60; the outlet takes the dispersed phase out with the flow (its entry of the ledger) and what the sparger brings in
/// leaves through it: nothing is booked as a level flux (a boundary holds the pressure).
#[test]
fn a_bubble_column_open_through_a_pressure_outlet_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = outlet_column(0.02);
    let d = drive(&ctx, &s, column_mesh, 60, 0.02, &[1, 5], |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let l = d.gpu.ledger;
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let (hc, hd) = (d.cpu.solver.holdup(), d.gpu.holdup().unwrap());
    let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
    println!("hold-up {hd:.8} (host {hc:.8}, relative difference {:.1e}); ledger {l:?}: against the host's worst {w:.1e}; imbalance {ed:e} {ec:e} m3", (hd / hc - 1.0).abs());
    assert!((hd / hc - 1.0).abs() < 1e-9, "hold-up {hd} against the host's {hc}");
    assert!(l.level_in == 0.0 && l.level_out == 0.0, "{l:?}");
    assert!(l.dispersed_in > 0.0 && l.continuous_out > 0.0, "{l:?}");
    assert!(ed.abs() < 1e-12 * l.dispersed_in && ec.abs() < 1e-12 * l.continuous0.max(l.continuous_out), "{ed:e} {ec:e}");
}

// ---- the stages ---------------------------------------------------------------------------------------------------------------------------

/// A 2-D column with every kind of boundary at once: a sparger in the floor (40 % gas at 0.1 m/s), a degassing surface on the right, a pressure
/// outlet on the left that takes back in water with 30 % gas, and a second outlet at the top (what the water has in it to start with comes back).
fn mixed_open() -> Setup {
    setup(
        air(0.05),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.4, "velocity": [0.0, 0.1, 0.0]}]}},
               {"name": "Surface", "surfaces": ["right"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}},
               {"name": "Drain", "surfaces": ["left"], "type": "outlet", "pressure": 0.0,
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.3}]}},
               outlet_top()]),
    )
}

fn mixed_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 16, 0.08, 0.16)
}

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

/// The mixed case with a varied volume fraction and fluxes of both signs on every face (inner and boundary): a state to move the
/// fractions from, which no run would reach but which each kind of boundary face sees both ways.
fn stirred(seed: u64, amplitude: f64) -> EulerianRun {
    let (mut run, _) = eulerian_run(&mixed_open(), "Column", mixed_mesh()).unwrap();
    let cc = run.solver.m.mesh.cell_centres().to_vec();
    for (c, x) in cc.iter().enumerate() {
        run.solver.alpha[c] = (0.25 + 0.2 * (40.0 * x[0]).sin() * (25.0 * x[1]).cos()).clamp(0.0, 1.0);
    }
    let mut seed = seed;
    for f in 0..run.solver.m.mesh.n_faces() {
        run.solver.phi_c[f] = amplitude * noise(&mut seed);
        run.solver.phi_d[f] = amplitude * noise(&mut seed);
        run.solver.flux[f] = amplitude * noise(&mut seed);
    }
    run
}

/// `TwoFluid::transport` from a state whose boundary fluxes go both ways (an inlet that lets the gas out again, outlets that take water in,
/// a degassing face that lets the liquid in as well as out), for steps of one to thirty times the Courant step so that the volume fraction
/// moves in one to many sub-steps, and twice in a row (the second time the device's guess of the count is the first time's): the same
/// count of sub-steps, the fractions and the mean fluxes of every face (the boundary faces' too) and the six entries of the ledger to 1e-13.
#[test]
fn the_transport_stage_books_every_kind_of_boundary_face_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mut counts = Vec::new();
    for (k, factor) in [1.0, 3.0, 10.0, 30.0].into_iter().enumerate() {
        let mut run = stirred(7 + k as u64, 2.0e-5);
        let dt = 0.01 * factor;
        let mut g = gpu_for(&ctx, &run.solver);
        for round in 0..2 {
            let n_cpu = run.solver.transport(dt);
            let n_gpu = g.transport(dt).unwrap();
            let (ea, egd, egc) =
                (rel(&g.alpha.download().unwrap(), &run.solver.alpha), rel(&g.gd.download().unwrap(), &run.solver.gd), rel(&g.gc.download().unwrap(), &run.solver.gc));
            let w = ledger_errors(&g.ledger, &run.solver.ledger, 1e-13);
            println!("dt {dt:.3} s, round {round}: {n_cpu} sub-steps on the host, {n_gpu} on the device; alpha {ea:.1e}, gd {egd:.1e}, gc {egc:.1e}, ledger {w:.1e}");
            assert_eq!(n_gpu, n_cpu, "the count of sub-steps");
            assert!(ea < 1e-13 && egd < 1e-13 && egc < 1e-13, "{ea:e} {egd:e} {egc:e}");
            counts.push(n_cpu);
        }
        // every entry of the ledger is in play (else agreement would say nothing about it) and each came out of the same booking as the host's
        let l = g.ledger;
        assert!(l.dispersed_in > 0.0 && l.dispersed_out > 0.0 && l.continuous_in > 0.0 && l.continuous_out > 0.0 && l.level_in > 0.0 && l.level_out > 0.0, "{l:?}");
        println!("ledger after the two rounds: {l:?}");
    }
    assert!(counts.iter().any(|&n| n >= 6), "the larger steps use many sub-steps: {counts:?}");
}

/// The five sums of the level flux (the dispersed phase's outflow through the degassing faces, the inlets' inflow, the level weight, the
/// degassing area, the expansion of the gas) and the level flux of the whole surface, formed on the host from the CPU's formulas and a state.
fn level_sums(s: &TwoFluid) -> [f64; 6] {
    let m = &s.m;
    let (ni, nf) = (m.n_internal(), m.mesh.n_faces());
    let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
    let (mut degas_out, mut boundary_in, mut level_weight, mut total_area) = (0.0, 0.0, 0.0, 0.0);
    for f in ni..nf {
        let p = own[f];
        match &s.bcs[m.face_patch[f - ni]] {
            PatchBc::Inlet { uc, ud, alpha } => boundary_in += (1.0 - alpha) * dot(*uc, sf[f]) + alpha * dot(*ud, sf[f]),
            PatchBc::Degassing => {
                degas_out += s.alpha[p] * dot(s.ud_at(p), sf[f]).max(0.0);
                level_weight += (1.0 - s.alpha[p]) * norm(sf[f]);
                total_area += norm(sf[f]);
            }
            _ => {}
        }
    }
    let has_degassing = s.bcs.contains(&PatchBc::Degassing);
    let has_outlet = s.bcs.iter().any(|b| matches!(b, PatchBc::Outlet { .. }));
    let level_total = if !has_outlet && has_degassing { 0.0 - (boundary_in + degas_out) } else { 0.0 };
    [degas_out, boundary_in, level_weight, total_area, 0.0, level_total]
}

/// The state of `case` after `steps` steps of the CPU's solver, with the boundary fluxes of the outlets turned round on every second face
/// (and the phases' mean fluxes there with them) so that the outlets are fed both ways, and the step it would take next.
fn after_with_backflow(case: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, flip: bool) -> (EulerianRun, f64) {
    let (mut run, _) = eulerian_run(case, "Column", mesh()).unwrap();
    for _ in 0..steps {
        let dt = run.solver.max_dt().min(0.02);
        run.solver.step(dt).unwrap();
    }
    if flip {
        let sv = &mut run.solver;
        let ni = sv.m.n_internal();
        for f in ni..sv.m.mesh.n_faces() {
            if matches!(sv.bcs[sv.m.face_patch[f - ni]], PatchBc::Outlet { .. }) && f % 2 == 0 {
                sv.flux[f] = -sv.flux[f].abs() - 1e-7;
                sv.gd[f] = -sv.gd[f].abs();
                sv.gc[f] = -sv.gc[f].abs();
            }
        }
    }
    let dt = run.solver.max_dt().min(0.02);
    (run, dt)
}

/// Settling sand in a box that is open at the top through a pressure outlet (the sand has the whole upper half to start with): the water comes
/// in through the outlet where the sand's wake drags it (a backflow, with the patch's fraction), a heavy dispersed phase whose boundary
/// fluxes are mostly into the domain.
fn sand_with_an_outlet() -> Setup {
    setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003,
                           "start": [{"region": {"type": "box", "min": [-1.0, 0.05, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.1}]}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"}, {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
    )
}

fn sand_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 20, 0.03, 0.1)
}

/// One `correct` from the state of `run` on both sides, the velocities as the old ones: the corrected fluxes of every face (1e-10), the pressure and
/// the velocities (1e-9), the pressure on the boundary faces, the level flux of each degassing face (1e-12 of its largest) and the five sums of
/// the level flux with the level flux of the whole surface (1e-13 of the CPU's formulas, formed in this file).
fn check_correction(ctx: &Arc<GpuContext>, name: &str, run: &mut EulerianRun, dt: f64) {
    let mut g = gpu_for(ctx, &run.solver);
    let sums = level_sums(&run.solver);
    let now_c: [Vec<f64>; 3] = [0, 1, 2].map(|i| run.solver.uc[i].cells.clone());
    let now_d: [Vec<f64>; 3] = [0, 1, 2].map(|i| run.solver.ud[i].cells.clone());
    let mut st = StepStats::default();
    run.solver.correct(dt, &now_c, &now_d, &mut st).unwrap();
    let sg = g.correct(dt).unwrap();
    let get = |a: &gpu::GpuArray| a.download().unwrap();
    let (hc, hd) = (&run.solver.phi_c, &run.solver.phi_d);
    let fscale = largest(&[hc, hd]);
    let mut e = vec![
        ("phi_c", rel(&get(&g.phi_c), hc)),
        ("phi_d", rel(&get(&g.phi_d), hd)),
        ("flux", rel_to(&get(&g.flux), &run.solver.flux, fscale)),
        ("p", rel(&get(&g.p.cells), &run.solver.p.cells)),
        ("p boundary", rel(&get(&g.p.boundary), &run.solver.p.boundary)),
    ];
    let (gc_u, gd_u) = ([0, 1, 2].map(|i| get(&g.uc[i].cells)), [0, 1, 2].map(|i| get(&g.ud[i].cells)));
    let (hc_u, hd_u) = (cat(&run.solver.uc), cat(&run.solver.ud));
    e.push(("uc", rel_to(&gc_u.concat(), &hc_u, largest(&[&hc_u]))));
    e.push(("ud", rel_to(&gd_u.concat(), &hd_u, largest(&[&hd_u]))));
    show(name, &e);
    println!("{name}: pressure iterations {} (host {}), residual {:e} (host {:e})", sg.pressure_iterations, st.pressure_iterations, sg.pressure_final, st.pressure_final);
    for (k, v) in &e {
        // the floor under the continuous fraction multiplies the level flux by up to a million in the continuous phase's flux
        let tol = if k.starts_with("phi") || *k == "flux" { 1e-10 } else { 1e-9 };
        assert!(*v < tol, "{name}: {k}: {v:e}");
    }
    // the level flux of the degassing faces and the sums it comes from
    let level_scale = largest(&[&run.solver.level]);
    let el = rel_to(&g.internal("level").unwrap(), &run.solver.level, level_scale.max(1e-300));
    let ctl = g.internal("ctl").unwrap();
    let got = &ctl[23..29];
    let scale = [sums[0].abs().max(1e-300), sums[1].abs().max(1e-300), sums[2].abs().max(1e-300), sums[3].abs().max(1e-300), 1e-300, sums[0].abs().max(sums[1].abs()).max(1e-300)];
    let es: Vec<f64> = (0..6).map(|i| (got[i] - sums[i]).abs() / scale[i]).collect();
    println!(
        "{name}: level flux {el:.1e}, sums (degassing outflow, inflow, level weight, area, expansion, level flux of the surface) {:?} against the host's {:?}, relative {:?}",
        got,
        sums,
        es.iter().map(|x| format!("{x:.0e}")).collect::<Vec<_>>()
    );
    assert!(el < 1e-12, "{name}: the level flux: {el:e}");
    for (i, v) in es.iter().enumerate() {
        assert!(*v < 1e-13, "{name}: sum {i}: device {} host {} ({v:e})", got[i], sums[i]);
    }
    if run.solver.bcs.contains(&PatchBc::Degassing) {
        assert!(sums[3] > 0.0, "{name}: the degassing surface is in play");
    }
}

/// One `correct` from the same state on both sides for every kind of boundary (a sparger and a degassing top: the pinned pressure and the level
/// flux; a sparger and an outlet; an outlet fed both ways; sand with an outlet; all kinds at once).
#[test]
fn one_pressure_correction_agrees_for_every_kind_of_boundary() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    type Case = (&'static str, Setup, fn() -> fluidcraft_mesh::PolyMesh, bool);
    let cases: Vec<Case> = vec![
        ("sparger and degassing top", degassing_column(0.05), column_mesh, false),
        ("sparger and outlet", outlet_column(0.02), column_mesh, false),
        ("sparger and outlet, fed both ways", outlet_column(0.02), column_mesh, true),
        ("sand under an outlet, fed both ways", sand_with_an_outlet(), sand_mesh, true),
        ("all kinds at once", mixed_open(), mixed_mesh, true),
    ];
    for (name, case, mesh, flip) in cases {
        let (mut run, dt) = after_with_backflow(&case, mesh, 5, flip);
        let ni = run.solver.m.n_internal();
        if flip {
            let backwards = (ni..run.solver.m.mesh.n_faces())
                .filter(|&f| matches!(run.solver.bcs[run.solver.m.face_patch[f - ni]], PatchBc::Outlet { .. }) && run.solver.flux[f] < 0.0)
                .count();
            assert!(backwards > 0, "{name}: no outlet face is fed");
        }
        check_correction(&ctx, name, &mut run, dt);
    }
}

/// A degassing surface whose cells are all gas (no continuous phase to share the level flux by: it is shared by area) and one whose cells have a
/// billionth of water (below the floor of the continuous fraction that the face's continuous flux divides by): one `correct` against the CPU's.
#[test]
fn the_level_flux_of_a_surface_of_gas_is_shared_as_on_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, top) in [("surface of gas", 1.0), ("a trace of water", 1.0 - 1e-9)] {
        let (mut run, dt) = after_with_backflow(&degassing_column(0.05), column_mesh, 3, false);
        let cc = run.solver.m.mesh.cell_centres().to_vec();
        let mut row = 0;
        for (c, x) in cc.iter().enumerate() {
            if x[1] > 0.32 - 0.01 {
                run.solver.alpha[c] = top;
                row += 1;
            }
        }
        assert_eq!(row, 8, "the top row");
        check_correction(&ctx, name, &mut run, dt);
        // the surface's level flux is shared by area (or by the trace of water, which is the same in every cell of the row)
        let mut shares =
            run.solver.level.iter().enumerate().filter(|(b, _)| run.solver.bcs[run.solver.m.face_patch[*b]] == PatchBc::Degassing && run.solver.level[*b] != 0.0).map(|(_, l)| *l);
        let first = shares.next().expect("a level flux on the surface");
        assert!(shares.all(|l| (l / first - 1.0).abs() < 1e-6), "{name}: the faces share the level flux equally (their areas are equal)");
    }
}

// ---- three dimensions ---------------------------------------------------------------------------------------------------------------------

/// Bubbles in a distorted three-dimensional box of 160 hexahedra under a tilted gravity (so the faces are not aligned with the axes, the gas drifts
/// sideways and the boundaries' normals have all three components): a sparger in the floor (30 % gas with a velocity that is not normal to it),
/// a degassing side to which the tilt drives the gas, walls on three sides, and `top`.
fn tilted_open(top: Value) -> Setup {
    setup_with_gravity(
        air(0.03),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.3, "velocity": [0.01, 0.06, 0.02]}]}},
               {"name": "Surface", "surfaces": ["left"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}},
               top,
               {"name": "Walls", "surfaces": ["right", "front", "back"], "type": "wall"}]),
        [0.4, -9.7, 0.6],
    )
}

fn tilted_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([4, 5, 8], [0.0; 3], [0.04, 0.05, 0.08])
        .distort(0.25)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .side(4, "front", PatchKind::Wall)
        .side(5, "back", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Three dimensions: the distorted box with a sparger, a degassing side and a pressure outlet at the top (the pressure is held by the outlet, the
/// degassing side carries no level flux), and the same box closed at the top (the pinned pressure and the level flux over a degassing side whose
/// faces are not parallel): 20 steps against the CPU's, to 1e-9 at steps 1, 5 and 20, the ledger to 1e-9 and the volumes to round-off.
#[test]
fn a_distorted_box_with_open_sides_agrees_with_the_cpu_in_three_dimensions() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let closed_top = json!({"name": "Top", "surfaces": ["top"], "type": "wall"});
    for (name, s) in [("outlet at the top", tilted_open(outlet_top())), ("closed top", tilted_open(closed_top))] {
        let d = drive(&ctx, &s, tilted_mesh, 20, 0.01, &[1, 5], |k, _, st| {
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "{name}: alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        });
        for (k, e) in &d.checks {
            assert!(worst(e) < 1e-9, "{name}: step {k}: {e:?}");
        }
        for (k, (g, c)) in d.stats.iter().enumerate() {
            assert_eq!(g.substeps, c.substeps, "{name}: sub-steps of step {}", k + 1);
        }
        // the case really is three-dimensional: both phases move in z, and the gas has been let out through the side
        let umax: Vec<f64> = (0..3).map(|i| d.cpu.solver.ud[i].cells.iter().fold(0.0f64, |m, x| m.max(x.abs()))).collect();
        let l = d.gpu.ledger;
        let (ed, ec) = d.gpu.imbalance().unwrap();
        let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
        println!("{name}: largest |u_d| components {umax:?}, ledger {l:?}: worst against the host's {w:.1e}; imbalance {ed:e} {ec:e} m3");
        assert!(umax.iter().all(|&u| u > 1e-6), "{name}: {umax:?}");
        assert!(l.dispersed_in > 0.0 && l.dispersed_out > 0.0, "{name}: {l:?}");
        assert!(ed.abs() < 1e-12 * l.dispersed_in.max(l.dispersed0) && ec.abs() < 1e-12 * l.continuous0, "{name}: {ed:e} {ec:e}");
        if name == "closed top" {
            assert!(l.level_out > 0.0 || l.level_in > 0.0, "{name}: the level flux is in play: {l:?}");
        } else {
            // the pressure outlet holds the pressure, so the degassing side carries no level flux of its own: what the ledger books there is
            // the difference between the fraction the correction saw and the one the sub-steps move (the host's ledger has it too)
            assert!(l.level_out + l.level_in < 1e-3 * l.dispersed_out, "{name}: {l:?}");
        }
    }
}

// ---- sand under an outlet -----------------------------------------------------------------------------------------------------------------

/// A heavy dispersed phase and an outlet that is fed both ways: settling sand (6 x 20 cells) with a pressure outlet in the top, 40 steps against the
/// CPU's to 1e-9 at steps 1, 5 and 40; the sand that leaves with the water, the water that comes back in with none, and each phase's volume
/// balanced to round-off.
#[test]
fn settling_sand_under_a_pressure_outlet_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = sand_with_an_outlet();
    let d = drive(&ctx, &s, sand_mesh, 40, 0.02, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let l = d.gpu.ledger;
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
    println!("ledger {l:?}: worst against the host's {w:.1e}; imbalance {ed:e} {ec:e} m3");
    assert!(l.continuous_in > 0.0 && l.continuous_out > 0.0, "the water goes both ways: {l:?}");
    assert!(ed.abs() < 1e-12 * l.dispersed0 && ec.abs() < 1e-12 * l.continuous0, "{ed:e} {ec:e}");
}

// ---- a larger column ----------------------------------------------------------------------------------------------------------------------

/// A column of 2000 cells (the pressure matrix has more than one multigrid level there: the coarsest has at most 128 unknowns) with a sparger
/// and a degassing top, and the same with a pressure outlet (a matrix whose pressure is held by the boundary instead of a pin): the CPU's run and
/// the device's agree to 1e-9 over 10 steps, the multigrid-preconditioned solve does not fall back to Jacobi, and it takes more than one iteration.
#[test]
fn a_column_of_two_thousand_cells_with_open_boundaries_agrees_with_the_cpu_with_the_multigrid_cycle() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    fn mesh() -> fluidcraft_mesh::PolyMesh {
        column(20, 100, 0.1, 0.5)
    }
    for (name, s) in [("degassing top", degassing_column(0.05)), ("outlet", outlet_column(0.02))] {
        let d = drive(&ctx, &s, mesh, 10, 0.02, &[1, 5], |_, _, _| {});
        for (k, e) in &d.checks {
            assert!(worst(e) < 1e-9, "{name}: step {k}: {e:?}");
        }
        let iterations: Vec<usize> = d.stats.iter().map(|(g, _)| g.pressure_iterations).collect();
        println!(
            "{name}: pressure iterations of the last corrector per step on the device: {iterations:?}; on the host: {:?}",
            d.stats.iter().map(|(_, c)| c.pressure_iterations).collect::<Vec<_>>()
        );
        assert!(d.gpu.pressure_fallback.is_none(), "{name}: {:?}", d.gpu.pressure_fallback);
        assert!(iterations.iter().any(|&n| n > 1), "{name}: {iterations:?}");
        for (k, (g, c)) in d.stats.iter().enumerate() {
            assert_eq!(g.substeps, c.substeps, "{name}: sub-steps of step {}", k + 1);
        }
        let w = ledger_errors(&d.gpu.ledger, &d.cpu.solver.ledger, 1e-9);
        let (ed, ec) = d.gpu.imbalance().unwrap();
        println!("{name}: the ledger against the host's: worst {w:.1e}; imbalance {ed:e} {ec:e} m3");
        assert!(ed.abs() < 1e-12 * d.gpu.ledger.continuous0 && ec.abs() < 1e-12 * d.gpu.ledger.continuous0, "{name}: {ed:e} {ec:e}");
    }
}

// ---- the host and the device --------------------------------------------------------------------------------------------------------------

/// The state goes back to the host and the CPU goes on from it, with the level flux and the ledger: after a few device steps `to_host` fills a
/// `TwoFluid`, which the CPU steps on from there with the same result (1e-9) as the device's next steps (the ledger's entries and the level flux
/// included); and `load` takes a CPU state back to the device with its ledger and level flux.
#[test]
fn a_state_with_open_boundaries_goes_back_to_the_host_and_the_cpu_goes_on_from_it() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, s) in [("degassing top", degassing_column(0.05)), ("outlet", outlet_column(0.02)), ("all kinds", mixed_open())] {
        let mesh = if name == "all kinds" { mixed_mesh } else { column_mesh };
        let (mut a, _) = eulerian_run(&s, "Column", mesh()).unwrap();
        let mut g = gpu_for(&ctx, &a.solver);
        for _ in 0..6 {
            g.step(0.01).unwrap();
        }
        g.to_host(&mut a.solver).unwrap();
        assert!((a.solver.time - 0.06).abs() < 1e-15, "{}", a.solver.time);
        // the host's state has what the device booked
        assert_eq!(a.solver.ledger, g.ledger);
        let (hd, hc) = a.solver.volumes();
        let (dd, dc) = g.volumes().unwrap();
        assert!((dd / hd - 1.0).abs() < 1e-14 && (dc / hc - 1.0).abs() < 1e-14, "{name}: {dd} {hd} {dc} {hc}");
        for _ in 0..4 {
            a.solver.step(0.01).unwrap();
            g.step(0.01).unwrap();
        }
        let (mut b, _) = eulerian_run(&s, "Column", mesh()).unwrap();
        g.to_host(&mut b.solver).unwrap();
        let e = state_errors(&b.solver, &a.solver);
        show(&format!("{name}: after the host went on from the device's state"), &e);
        assert!(worst(&e) < 1e-9, "{name}: {e:?}");
        let w = ledger_errors(&b.solver.ledger, &a.solver.ledger, 1e-9);
        println!("{name}: the ledger {:?} against the host's: worst {w:.1e}", b.solver.ledger);
        // load the host's state back on the device: the next step is the same on both, the ledger and the level flux go on
        g.load(&a.solver).unwrap();
        assert_eq!(g.ledger, a.solver.ledger);
        let (sc, sg) = (a.solver.step(0.01).unwrap(), g.step(0.01).unwrap());
        g.to_host(&mut b.solver).unwrap();
        let e = state_errors(&b.solver, &a.solver);
        show(&format!("{name}: after a state was loaded"), &e);
        assert!(worst(&e) < 1e-9, "{name}: {e:?}");
        assert_eq!(sc.substeps, sg.substeps);
        let w = ledger_errors(&b.solver.ledger, &a.solver.ledger, 1e-9);
        println!("{name}: the ledger against the host's after the loaded step: worst {w:.1e}");
        assert!(a.solver.ledger.dispersed_in > 0.0, "{name}: {:?}", a.solver.ledger);
    }
}

/// No kernel of the solver binds more than `MAX_BOUND_ARRAYS` arrays, with the open boundaries' kernels (the ones of every kind of boundary at once).
#[test]
fn no_kernel_binds_more_arrays_than_the_limit_with_open_boundaries() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&mixed_open(), "Column", mixed_mesh()).unwrap();
    let mut g = gpu_for(&ctx, &run.solver);
    // the sub-step ops are made when a step first needs them: run one, so that the boundary faces' sub-step kernel is among the widest candidates
    g.step(0.01).unwrap();
    let (n, name) = widest_kernel();
    println!("the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
    assert!(n > 0 && n <= MAX_BOUND_ARRAYS, "{name}: {n}");
}

/// What a step costs the host with open boundaries: the submissions and read-backs per step (the transport's one, the pressure solves' own); the
/// ledger and the level flux are summed on the device and come back with the control block the transport reads anyway.
#[test]
fn a_step_with_open_boundaries_costs_the_solves_own_submissions_and_the_transports_one() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, s, mesh) in
        [("sparger and degassing top", degassing_column(0.05), column_mesh as fn() -> fluidcraft_mesh::PolyMesh), ("sparger and outlet", outlet_column(0.02), column_mesh)]
    {
        let (run, _) = eulerian_run(&s, "Column", mesh()).unwrap();
        let mut g = gpu_for(&ctx, &run.solver);
        for _ in 0..3 {
            g.step(0.01).unwrap();
        }
        let steps = 5;
        let before = gpu::stats();
        let mut iterations = 0;
        for _ in 0..steps {
            iterations += g.step(0.01).unwrap().pressure_iterations;
        }
        let d = gpu::stats().since(before);
        let per = |x: u64| x as f64 / steps as f64;
        println!(
            "{name}: per step {:.1} submissions, {:.1} read-backs, {:.0} dispatches, {:.1} writes; the last pressure solve took {:.1} iterations on average",
            per(d.submits),
            per(d.readbacks),
            per(d.dispatches),
            per(d.writes),
            iterations as f64 / steps as f64
        );
        assert!(per(d.readbacks) >= 4.0 && per(d.readbacks) <= 60.0, "{name}: {} read-backs per step", per(d.readbacks));
        // the ledger is read from the control block of the transport: no read-back of its own
        let before = gpu::stats();
        let l0 = g.ledger;
        g.step(0.01).unwrap();
        let one = gpu::stats().since(before);
        assert!(g.ledger.dispersed_in > l0.dispersed_in, "{name}: the sparger's gas is booked");
        let before = gpu::stats();
        g.volumes().unwrap();
        let v = gpu::stats().since(before);
        println!("{name}: a step {} read-backs, the volumes {} read-back, {} submission", one.readbacks, v.readbacks, v.submits);
        assert!(v.readbacks == 1 && v.submits == 1, "the volumes cost one submission and one read-back: {} {}", v.submits, v.readbacks);
    }
}

// ---- a longer run on the device -----------------------------------------------------------------------------------------------------------

/// The CPU test's own run on the device alone (`a_bubble_column_holds_up_what_the_slip_says`: 8 x 32 cells, to t = 4 s, steps of at most 20 ms, lift and
/// wall lubrication none): the hold-up comes close to the 1-D drift-flux balance, what came in left or is held up to round-off (at every 40th step
/// and at the end), and the volume fraction stays in [0, 1].
#[test]
fn a_bubble_column_on_the_device_holds_up_what_the_slip_says() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = degassing_column(0.0);
    let pair = pair_of(&s);
    let expected = column_holdup(&pair, JG);
    let (probe, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
    // the CPU's time step for the start of the run (at most 20 ms): the column's own speeds keep it about there
    let dt = probe.solver.max_dt().min(0.02);
    let mut g = gpu_for(&ctx, &probe.solver);
    let (mut t, mut steps) = (0.0, 0);
    while t < 4.0 {
        let st = g.step(dt).unwrap();
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at t = {t}", st.alpha_min, st.alpha_max);
        t += dt;
        steps += 1;
        if steps % 40 == 0 {
            let (ed, ec) = g.imbalance().unwrap();
            let l = g.ledger;
            assert!(ed.abs() < 1e-12 * l.continuous0 && ec.abs() < 1e-12 * l.continuous0, "t = {t}: {ed:e} {ec:e}");
        }
    }
    let holdup = g.holdup().unwrap();
    let (ed, ec) = g.imbalance().unwrap();
    let l = g.ledger;
    println!("{steps} steps of {dt:.4} s to t = {t:.2} s: hold-up {holdup:.5}, 1-D estimate {expected:.5}; imbalance {ed:e} {ec:e} m3; ledger {l:?}");
    assert!((holdup / expected - 1.0).abs() < 0.15, "{holdup} against {expected}");
    assert!(ed.abs() < 1e-12 * l.dispersed_in.max(1e-12), "{ed}");
    assert!(ec.abs() < 1e-12 * l.continuous0, "{ec}");
}
