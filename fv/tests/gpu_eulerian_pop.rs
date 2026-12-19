// SPDX-License-Identifier: AGPL-3.0-or-later
//! The population balance's size classes on the device (`GpuTwoFluid`, work package E6) against the CPU's (`TwoFluid`): the transport of the classes
//! with the dispersed phase's volume flux, their renormalisation to the cell's volume fraction, the Sauter mean diameter of every cell in the interphase
//! forces, the inlets' own class shares and the default share. Break-up and coalescence are the device's since work package E7 (their own test file,
//! `gpu_eulerian_popsrc`): the runs here have a population with neither kernel, the transport of the classes alone.
//!
//! * the transport stage from one common state (a stirred one, whose boundary fluxes go both ways through two inlets that bring bubbles of other
//!   diameters than the default, through outlets and a degassing face): the count of sub-steps, the volume fraction, every class's fraction and the Sauter
//!   mean diameter after one transport, in 64-bit numbers (1e-13 and 1e-12) and in 32-bit ones, and with 2, 8, 9, 17 and 64 classes (the chunks of 8
//!   classes the device keeps them in: one of two, one full, one of nine, a last chunk of one, eight full chunks);
//! * runs on the CPU's own time steps (bubble column of 8 x 32 cells, a sparger with its own bubble size, a degassing top and a pressure outlet; the
//!   population with no sources): the classes and the Sauter diameter to 1e-10, the fields to 1e-9, the classes adding up to the cell's fraction to 1e-13,
//!   the ledger; the Sauter diameter varies and the population changes the run; the same in 32-bit numbers (the bounds of the decision table in the module
//!   documentation of `gpu`); with the mixed-precision pressure solve; with the k-omega SST turbulence, the lift force, the lubrication and Lopez de
//!   Bertodano's dispersion; in a distorted three-dimensional box under a tilted gravity;
//! * the state: to the host and back (`to_host`, `load`) in both precisions, the host going on from a device state, the Sauter diameter and
//!   interfacial area fields of the host's solver, a state with other classes refused by name;
//! * the refusals by name (more classes than the device carries, and than its break-up and coalescence kernels take) and the kernels taken;
//! * what the population costs: the submissions and read-backs of a step are those of the column without it (7 and 7 laminar, 8 and 8 with SST), the
//!   dispatches it adds (three per chunk of classes and planned sub-step, one per chunk and run of the diameter, counted exactly), the phase times, and
//!   a population whose volume sits in the one class of the phase's own diameter, which changes nothing in the flow.
//!
//! Skipped (with a message) where there is no adapter; the tests that need 64-bit floats in shaders are skipped where there are none. On a machine
//! without a GPU run them on a software Vulkan device, in release mode (the CPU solver they are compared with is slow in debug mode):
//! `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv --features gpu --test
//! gpu_eulerian_pop -- --test-threads=1 --nocapture`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::TurbulentDispersion;
use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::popbal::{PopBal, PopSettings};
use fluidcraft_fv::eulerian::{Ledger, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, NC_MAX, POP_SRC_MAX};
use fluidcraft_fv::solve::{AmgSettings, Controls};
use fluidcraft_fv::turbulence::with_transport_controls;
use fluidcraft_fv::ScalarField;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, MutexGuard};

// ---- the cases ----------------------------------------------------------------------------------------------------------------------------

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

/// The bubble columns' mesh: 8 x 32 cells, 8 x 10 mm each, 256 cells.
fn column_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 32, 0.08, 0.32)
}

/// The mesh of the stage tests: 8 x 16 cells of 10 mm.
fn stage_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 16, 0.08, 0.16)
}

/// Water at rest under gravity with the Eulerian model `eulerian` and the boundaries `boundaries`, with the turbulence model `turbulence`.
fn setup_with(eulerian: Value, boundaries: Value, turbulence: &str) -> Setup {
    setup_with_gravity(eulerian, boundaries, turbulence, [0.0, -9.80665, 0.0])
}

/// [`setup_with`] under the gravity `gravity`, m/s2.
fn setup_with_gravity(eulerian: Value, boundaries: Value, turbulence: &str, gravity: [f64; 3]) -> Setup {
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

/// The classes of the tests: 10 diameters from 1.5 to 9 mm in a geometric progression (1.50, 1.83, 2.23, 2.73, 3.33, 4.06, 4.95, 6.04, 7.37, 9.00 mm),
/// with no break-up and no coalescence. The phase's own diameter, 3 mm, lies between classes 3 and 4.
fn population() -> Value {
    json!({"classes": 10, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "none"}, "coalescence": {"type": "none"}})
}

/// 3 mm air bubbles with `initial` of them in the water to start with; with a `population` of size classes or without; the lift and the wall
/// lubrication none unless `lateral`.
fn air(initial: f64, with_population: bool, lateral: bool) -> Value {
    let mut phase = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": initial});
    if !lateral {
        phase["interaction"] = json!({"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}});
    }
    let mut e = json!({"phases": [phase]});
    if with_population {
        e["population"] = population();
    }
    e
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

fn degassing_top() -> Value {
    json!({"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}})
}

fn outlet_top() -> Value {
    json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
}

fn side_walls() -> Value {
    json!({"name": "Walls", "surfaces": ["left", "right"], "type": "wall"})
}

/// The sparger's bubbles: 5.5 mm, between classes 6 and 7 (the phase's 3 mm bubbles are between 3 and 4).
const SPARGER_DIAMETER: f64 = 0.0055;

/// The bubble column with 2 % of 3 mm bubbles in the water to start with and a sparger with its own bubble size, with the degassing top (`degassing`) or a
/// pressure outlet, with or without the population (without it the sparger's bubbles are 3 mm too).
fn bubble_column(with_population: bool, degassing: bool) -> Setup {
    let top = if degassing { degassing_top() } else { outlet_top() };
    let d = if with_population { Some(SPARGER_DIAMETER) } else { None };
    setup_with(air(0.02, with_population, false), json!([sparger(JG, d), side_walls(), top]), "laminar")
}

/// The k-omega SST column of the fourth work package with the lift force and Antal's lubrication automatic (the third's), 1 % of 3 mm bubbles to
/// start with and a sparger of 7 mm bubbles (between classes 7 and 8, where Tomiyama's lift has turned negative).
fn turbulent_column(with_population: bool) -> Setup {
    let d = if with_population { Some(0.007) } else { None };
    setup_with(air(0.01, with_population, true), json!([sparger(JG, d), side_walls(), outlet_top()]), "k_omega_sst")
}

/// A box with two inlets that bring bubbles of other sizes (a sparger in the floor, 5.5 mm, and an injector in the left side, 2 mm), a degassing
/// surface on the right and a pressure outlet at the top: every kind of boundary face the classes see.
fn two_inlets() -> Setup {
    setup_with(
        air(0.05, true, false),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.4, "velocity": [0.0, 0.1, 0.0], "diameter": 0.0055}]}},
               {"name": "Injector", "surfaces": ["left"], "type": "inlet", "speed": 0.0, "direction": [1.0, 0.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.3, "velocity": [0.05, 0.0, 0.0], "diameter": 0.002}]}},
               {"name": "Surface", "surfaces": ["right"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}},
               outlet_top()]),
        "laminar",
    )
}

/// A distorted three-dimensional box of 4 x 5 x 8 cells (the faces are not normal to the lines between the cell centres): sides "left", "right",
/// "bottom", "top", "front", "back".
fn distorted_box() -> fluidcraft_mesh::PolyMesh {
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

/// The case of [`distorted_box`] under a tilted gravity: 3 % of 3 mm bubbles to start with, a sparger of 5.5 mm bubbles whose gas goes in all three
/// directions, a pressure outlet at the top, a symmetry side and walls, the lift force and the wall lubrication automatic (all components of both
/// velocities move).
fn distorted_box_case(with_population: bool) -> Setup {
    let mut gas = json!({"phase": "Air", "fraction": 0.3, "velocity": [0.01, 0.06, 0.02]});
    if with_population {
        gas["diameter"] = json!(SPARGER_DIAMETER);
    }
    setup_with_gravity(
        air(0.03, with_population, true),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0], "eulerian": {"type": "inflow", "phases": [gas]}},
               outlet_top(),
               {"name": "Side", "surfaces": ["left"], "type": "symmetry"},
               {"name": "Walls", "surfaces": ["right", "front", "back"], "type": "wall"}]),
        "laminar",
        [0.4, -9.7, 0.6],
    )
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

/// The smallest and largest Sauter mean diameter of the cells, m.
fn d32_range(s: &TwoFluid) -> (f64, f64) {
    let d = &pop_of(s).d32_ref;
    (d.iter().fold(f64::INFINITY, |m, x| m.min(*x)), d.iter().fold(0.0f64, |m, x| m.max(*x)))
}

// ---- 1. the transport stage ---------------------------------------------------------------------------------------------------------------

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

/// `run`'s classes made to vary from cell to cell and sum to the cell's volume fraction: class i of a cell has the weight exp(3 sin(0.9 i + 37 x + 21 y)),
/// so that the cells' Sauter diameters differ a lot.
fn varied_classes(run: &mut EulerianRun) {
    let cc = run.solver.m.mesh.cell_centres().to_vec();
    let alpha = run.solver.alpha.clone();
    let pop = run.solver.pop.as_mut().unwrap();
    let nc = pop.n_classes();
    for (c, x) in cc.iter().enumerate() {
        let w: Vec<f64> = (0..nc).map(|i| (3.0 * (0.9 * i as f64 + 37.0 * x[0] + 21.0 * x[1]).sin()).exp()).collect();
        let t: f64 = w.iter().sum();
        for (frac, wi) in pop.frac.iter_mut().zip(&w) {
            frac[c] = alpha[c] * wi / t;
        }
    }
    pop.update_d32();
}

/// A state to move the classes from, which no run would reach: the two-inlet box with a varied volume fraction and classes (and fluxes of both signs
/// on every face, inner and boundary: each inlet sees its own shares come in and the owner's go out, the outlet and the degassing face their
/// default share and the owner's), `classes` of them when given (the population is then made again from `classes` diameters from 1 to 12 mm).
/// Some cells are made to test the rules at their edges: three with a volume fraction of 1e-14 (below the 1e-12 where a donor's own shares stop
/// counting), one with a volume fraction and no classes in it that no flux touches (the default shares are put in; it is cell `n / 2 - 3`), one
/// without any dispersed phase, three that are full (what flows into them is clipped).
fn stirred(seed: u64, amplitude: f64, classes: Option<usize>) -> EulerianRun {
    let (mut run, _) = eulerian_run(&two_inlets(), "Column", stage_mesh()).unwrap();
    if let Some(n) = classes {
        make_classes(&mut run.solver, n, 0.001);
    }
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
    let n = cc.len();
    for c in [n / 3, n / 3 + 1, n / 2 + 5] {
        run.solver.alpha[c] = 1e-14;
    }
    run.solver.alpha[2 * n / 3] = 0.0;
    // full cells: what flows into them past a volume fraction of one is clipped, and the classes are renormalised to the clipped fraction
    for c in [n / 5, n / 5 + 3, 3 * n / 4] {
        run.solver.alpha[c] = 1.0;
    }
    varied_classes(&mut run);
    // the cell without classes that no flux touches: the classes' total is nothing after the sub-steps and its volume fraction is not
    let lone = n / 2 - 3;
    run.solver.alpha[lone] = 0.3;
    {
        let (ni, nf) = (run.solver.m.n_internal(), run.solver.m.mesh.n_faces());
        let (own, nb) = (run.solver.m.mesh.owner().to_vec(), run.solver.m.mesh.neighbour().to_vec());
        for f in 0..nf {
            if own[f] == lone || (f < ni && nb[f] == lone) {
                run.solver.phi_c[f] = 0.0;
                run.solver.phi_d[f] = 0.0;
                run.solver.flux[f] = 0.0;
            }
        }
        let pop = run.solver.pop.as_mut().unwrap();
        for i in 0..pop.n_classes() {
            pop.frac[i][lone] = 0.0;
        }
        pop.update_d32();
    }
    run
}

/// `s`'s population made again from `n` classes with diameters from `smallest` to twelve times that in a geometric progression, the shares of its
/// inlets as the case makes them (their bubbles keep their diameters), no break-up and no coalescence.
fn make_classes(s: &mut TwoFluid, n: usize, smallest: f64) {
    let diameters: Vec<f64> = (0..n).map(|i| smallest * 12.0f64.powf(i as f64 / (n - 1) as f64)).collect();
    let ps = PopSettings {
        diameters,
        breakup: fluidcraft_case::eulerian_pop::Breakup::None,
        coalescence: fluidcraft_case::eulerian_pop::Coalescence::None,
        eps_floor: 0.0,
        diameter: 0.003,
    };
    let mut pop = PopBal::new(ps.clone(), &s.alpha, s.m.mesh.patches().len());
    for (k, p) in s.m.mesh.patches().iter().enumerate() {
        if let Some((_, d)) = s.settings.inlet_diameters.iter().find(|(name, _)| *name == p.name) {
            pop.inlet[k] = PopBal::share_of(&pop.x, *d);
        }
    }
    s.settings.population = Some(ps);
    s.pop = Some(pop);
}

/// The result of the transport stage: the worst differences over all the steps of the volume fraction, the classes and the Sauter mean diameter, the
/// largest count of sub-steps, and the clipping of the volume fraction at one.
struct StageResult {
    alpha: f64,
    classes: f64,
    d32: f64,
    sum: f64,
    substeps: usize,
    /// The largest volume the CPU's transports clipped (of the domain's volume), and how far the device's ledger of it is from the CPU's.
    clipped: f64,
    clip_diff: f64,
}

/// `TwoFluid::transport` from `run`'s state on the host and on the device, for steps of one to thirty times the Courant step (so that the classes move in
/// one to many sub-steps) and twice in a row (the second time the device's guess of the count is the first time's): the count of sub-steps, the volume
/// fraction, every class and the Sauter mean diameter (the host's `update_d32` after its transport, which the device's transport makes by itself).
fn transport_stage(ctx: &Arc<GpuContext>, prec: Precision, classes: Option<usize>, factors: &[f64]) -> StageResult {
    let mut result = StageResult { alpha: 0.0, classes: 0.0, d32: 0.0, sum: 0.0, substeps: 0, clipped: 0.0, clip_diff: 0.0 };
    for (k, factor) in factors.iter().enumerate() {
        let mut run = stirred(7 + k as u64, 2.0e-5, classes);
        let mut host = stirred(7 + k as u64, 2.0e-5, classes);
        let start = pop_of(&run.solver).frac.clone();
        let scale = run.solver.alpha.iter().fold(0.0f64, |m, x| m.max(*x));
        let lone = run.solver.alpha.len() / 2 - 3;
        let dt = 0.01 * factor;
        let mut g = gpu_with(ctx, &run.solver, prec).unwrap_or_else(|e| panic!("{e}"));
        for round in 0..2 {
            let n_cpu = run.solver.transport(dt);
            run.solver.pop.as_mut().unwrap().update_d32();
            let n_gpu = g.transport(dt).unwrap();
            g.to_host(&mut host.solver).unwrap();
            // the transport moves the classes (else agreement would say nothing), and the cell with no classes and nothing flowing has the default shares
            let moved = (0..start.len()).fold(0.0f64, |m, i| m.max(rel_to(&pop_of(&host.solver).frac[i], &start[i], scale)));
            assert!(moved > 1e-4, "the classes moved by {moved:e} of the largest volume fraction");
            let ph = pop_of(&host.solver);
            for i in 0..ph.n_classes() {
                let want = host.solver.alpha[lone] * ph.default_share[i];
                assert!((ph.frac[i][lone] - want).abs() <= 1e-6 * want.max(1e-12), "class {i} of the lone cell: {} against the default share's {want}", ph.frac[i][lone]);
            }
            let ea = rel(&host.solver.alpha, &run.solver.alpha);
            let e = pop_errors(&host.solver, &run.solver);
            println!(
                "{prec:?}, {} classes, dt {dt:.3} s, round {round}: {n_cpu} sub-steps on the host, {n_gpu} on the device; alpha {ea:.1e}, classes {:.1e}, d32 {:.1e}, classes' sum {:.1e}",
                pop_of(&run.solver).n_classes(),
                e[0].1,
                e[1].1,
                e[2].1
            );
            assert_eq!(n_gpu, n_cpu, "the count of sub-steps");
            let volume: f64 = run.solver.m.mesh.cell_volumes().iter().sum();
            result.clipped = result.clipped.max(run.solver.ledger.clipped.abs() / volume);
            result.clip_diff = result.clip_diff.max((host.solver.ledger.clipped - run.solver.ledger.clipped).abs() / volume);
            result.alpha = result.alpha.max(ea);
            result.classes = result.classes.max(e[0].1);
            result.d32 = result.d32.max(e[1].1);
            result.sum = result.sum.max(e[2].1);
            result.substeps = result.substeps.max(n_cpu);
        }
        let (lo, hi) = d32_range(&host.solver);
        assert!(hi > 1.5 * lo, "the Sauter diameter varies a lot in the state: {lo} to {hi} m");
    }
    result
}

/// The transport stage in 64-bit numbers with the ten classes: the count of sub-steps, the volume fraction and every class to 1e-13 and the Sauter mean
/// diameter to 1e-12, the classes adding up to the volume fraction to 1e-13, from a stirred state with two inlets of their own bubble sizes (a diameter
/// between classes 6 and 7, one between 1 and 2, the default between 3 and 4), an outlet, a degassing face, cells with no dispersed phase worth the
/// name and one whose classes are put in by the default shares.
#[test]
fn the_transport_stage_carries_the_classes_like_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let r = transport_stage(&ctx, Precision::F64, None, &[1.0, 3.0, 10.0, 30.0]);
    println!(
        "TABLE | transport stage | F64 | 10 classes | alpha {:.1e} | classes {:.1e} | d32 {:.1e} | sum {:.1e} | up to {} sub-steps | clipped {:.1e} of the volume, ledger {:.1e} off",
        r.alpha, r.classes, r.d32, r.sum, r.substeps, r.clipped, r.clip_diff
    );
    assert!(r.alpha < 1e-13 && r.classes < 1e-13 && r.d32 < 1e-12 && r.sum < 1e-13, "{} {} {} {}", r.alpha, r.classes, r.d32, r.sum);
    assert!(r.substeps >= 6, "the larger steps use many sub-steps: {}", r.substeps);
    assert!(r.clipped > 1e-9 && r.clip_diff < 1e-13, "the full cells were clipped ({:e} of the volume) and the ledger has it: {:e} off", r.clipped, r.clip_diff);
}

/// The transport stage with 2, 8, 9, 17 and 64 classes, the chunks of 8 the device keeps them in (a chunk of two classes, one full chunk, a chunk
/// of 8 and one of 1, eight full chunks), and the most classes the device carries.
#[test]
fn the_classes_are_carried_in_chunks_of_eight_up_to_the_most_the_device_has() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    assert_eq!(NC_MAX, 64);
    for n in [2usize, 8, 9, 17, 64] {
        let r = transport_stage(&ctx, Precision::F64, Some(n), &[3.0, 30.0]);
        println!(
            "TABLE | transport stage | F64 | {n} classes | alpha {:.1e} | classes {:.1e} | d32 {:.1e} | sum {:.1e} | up to {} sub-steps",
            r.alpha, r.classes, r.d32, r.sum, r.substeps
        );
        assert!(r.alpha < 1e-13 && r.classes < 1e-13 && r.d32 < 1e-12 && r.sum < 1e-13, "{n} classes: {} {} {} {}", r.alpha, r.classes, r.d32, r.sum);
        assert!(r.clipped > 1e-9 && r.clip_diff < 1e-13, "{n} classes: clipped {:e}, ledger {:e} off", r.clipped, r.clip_diff);
    }
}

/// The transport stage in 32-bit numbers: the same state, the volume fraction, the classes (of the largest volume fraction) and the Sauter mean diameter
/// within 1e-5 (the design's bound of the volumes in 32-bit numbers), the classes' sum within 1e-5 of the volume fraction, the count of sub-steps the
/// CPU's (the stage compares the counts).
#[test]
fn the_transport_stage_in_32_bit_numbers_is_the_cpus_to_what_the_numbers_hold() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let r = transport_stage(&ctx, Precision::F32, None, &[1.0, 3.0, 10.0]);
    println!(
        "TABLE | transport stage | F32 | 10 classes | alpha {:.1e} | classes {:.1e} | d32 {:.1e} | sum {:.1e} | up to {} sub-steps | clipped {:.1e} of the volume, ledger {:.1e} off",
        r.alpha, r.classes, r.d32, r.sum, r.substeps, r.clipped, r.clip_diff
    );
    assert!(r.clipped > 1e-9 && r.clip_diff < STATS_32, "clipped {:e}, ledger {:e} off", r.clipped, r.clip_diff);
    assert!(r.alpha < STATS_32 && r.classes < STATS_32 && r.d32 < STATS_32 && r.sum < STATS_32, "{} {} {} {}", r.alpha, r.classes, r.d32, r.sum);
}

// ---- 2. runs on both sides ----------------------------------------------------------------------------------------------------------------

/// A case to run on both sides: `steps` steps on the CPU's time steps (`max_dt` capped at `cap`), compared at the steps in `at` and the last. `tweak`
/// changes the settings of both solvers before the run.
struct Case {
    name: &'static str,
    setup: Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    tweak: fn(&mut TwoFluid),
    steps: usize,
    cap: f64,
    at: Vec<usize>,
}

impl Case {
    fn new(name: &'static str, setup: Setup, steps: usize, cap: f64, at: &[usize]) -> Case {
        Case { name, setup, mesh: column_mesh, tweak: |_| {}, steps, cap, at: at.to_vec() }
    }

    /// The case on the mesh `mesh` (the 8 x 32 column is the default).
    fn on(mut self, mesh: fn() -> fluidcraft_mesh::PolyMesh) -> Case {
        self.mesh = mesh;
        self
    }

    fn with(mut self, tweak: fn(&mut TwoFluid)) -> Case {
        self.tweak = tweak;
        self
    }
}

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver, the time steps taken, the errors of the fields
/// and of the population at the steps asked for and the statistics of both sides' steps.
struct Drive {
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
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

/// Run `case` on both sides in `prec`, the turbulence's solves at `tight_for(prec)` on the device and `tight()` on the CPU. `each` sees the device
/// after every step.
fn drive(ctx: &Arc<GpuContext>, prec: Precision, case: &Case, each: impl FnMut(usize, &GpuTwoFluid, &StepStats)) -> Drive {
    drive_with(ctx, prec, GpuTwoFluidOptions::default(), case, each)
}

/// [`drive`] with the device's options (the pressure solve) given.
fn drive_with(ctx: &Arc<GpuContext>, prec: Precision, options: GpuTwoFluidOptions, case: &Case, mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats)) -> Drive {
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    (case.tweak)(&mut cpu.solver);
    (case.tweak)(&mut host.solver);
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
    Drive { mesh: case.mesh, cpu, host, gpu, dts, checks, stats }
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
/// boundary fluxes say (of the domain's volume) and the ledger's entries within `stats` of the CPU's. Prints the line of the decision table.
fn check_run(label: &str, prec: Precision, d: &Drive, b: &Bounds, slack: usize) {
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
}

/// The bound of 32-bit runs on the volumes, the hold-up and the ledger (the design's).
const STATS_32: f64 = 1e-5;

/// `setup` run on the device alone for the time steps `dts` (with whatever population it has, none for the cases without), its state on the host.
fn device_only(ctx: &Arc<GpuContext>, prec: Precision, setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, tweak: fn(&mut TwoFluid), dts: &[f64]) -> EulerianRun {
    let (mut host, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    tweak(&mut host.solver);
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

/// The Sauter mean diameter varies over the cells of the run's end state (a population of bubbles of two sizes mixes in the column), and the
/// population changes the device's own run: the same case without a population balance, on the same time steps, ends elsewhere than the case with
/// it by far more than the agreement with the CPU (the volume fraction by more than 1e-3 of its largest, where the two sides agree to 1e-9 and
/// better), so a device that left the Sauter diameter out of the forces could not have passed. Returns the differences of the two device runs by field.
fn population_matters(ctx: &Arc<GpuContext>, prec: Precision, d: &Drive, without: &Setup, tweak: fn(&mut TwoFluid)) -> Errors {
    let (lo, hi) = d32_range(&d.host.solver);
    println!("the Sauter mean diameter of the cells at the end: {:.3} to {:.3} mm", lo * 1e3, hi * 1e3);
    assert!(hi > 1.05 * lo, "the Sauter diameter varies over the cells: {lo} to {hi} m");
    let other = device_only(ctx, prec, without, d.mesh, tweak, &d.dts);
    let e = state_errors(&d.host.solver, &other.solver);
    show("the device with the population against the device without it", &e);
    assert!(worst(&e) > 1e-6 && get(&e, "alpha") > 1e-3, "the population moves the device's run by {:e} (the volume fraction by {:e}) only", worst(&e), get(&e, "alpha"));
    e
}

fn get(e: &[(&'static str, f64)], name: &str) -> f64 {
    e.iter().find(|(k, _)| *k == name).map(|(_, v)| *v).unwrap_or_else(|| panic!("no entry {name}"))
}

/// The bubble column of 8 x 32 cells with a sparger whose bubbles (5.5 mm) are larger than the 3 mm ones in the water to start with, 10 classes with
/// no break-up and no coalescence, in 64-bit numbers: with a degassing top and with a pressure outlet, 30 steps on the CPU's time steps (at most 20 ms,
/// the plume rises 15 cm). At steps 1, 5 and 30 the classes' fractions (of the largest volume fraction) and the Sauter mean diameter are the CPU's to
/// 1e-10, the fields (the volume fraction, the velocities, the pressure, the fluxes) to 1e-9, the classes add up to the volume fraction of every
/// cell to 1e-13, the count of sub-steps of every step, the hold-up and the ledger are the CPU's; the Sauter diameter varies over the cells and the
/// population changes the device's run (by more than 1e-6 of some field).
#[test]
fn bubble_columns_with_a_population_agree_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    for (name, degassing) in [("population, degassing column", true), ("population, column with an outlet", false)] {
        let case = Case::new(name, bubble_column(true, degassing), 30, 0.02, &[1, 5]);
        let d = drive(&ctx, Precision::F64, &case, |k, _, st| {
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        });
        let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-7, classes: 1e-10, sum: 1e-13, stats: 1e-9 };
        check_run(name, Precision::F64, &d, &b, 0);
        let l = d.gpu.ledger;
        assert!(l.dispersed_in > 0.0 && (l.dispersed_out > 0.0 || l.level_out > 0.0), "gas went in and the column breathes out: {l:?}");
        population_matters(&ctx, Precision::F64, &d, &bubble_column(false, degassing), |_| {});
    }
}

/// The same two columns in 32-bit numbers (30 steps of at most 20 ms): the fields within 5e-3 (the plume of the outlet column is unstable: a
/// difference in the last bits grows by a factor of ten in 20 steps, the bound of the pointwise fields), the classes' fractions and the Sauter
/// diameter within 2e-3, the classes' sum within 1e-5 of the volume fraction, the hold-up, the volumes and the ledger within 1e-5.
#[test]
fn bubble_columns_with_a_population_in_32_bit_numbers_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, degassing) in [("population, degassing column", true), ("population, column with an outlet", false)] {
        let case = Case::new(name, bubble_column(true, degassing), 30, 0.02, &[1, 5]);
        let d = drive(&ctx, Precision::F32, &case, |k, _, st| {
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        });
        let b = Bounds { fields: 5e-3, alpha: 5e-3, turbulence: 5e-3, classes: 2e-3, sum: 1e-5, stats: STATS_32 };
        check_run(name, Precision::F32, &d, &b, 1);
        population_matters(&ctx, Precision::F32, &d, &bubble_column(false, degassing), |_| {});
    }
}

/// The same columns with the mixed-precision pressure solve (64-bit state, the multigrid cycle in 32-bit numbers as the preconditioner of a 64-bit
/// conjugate gradient) in 64-bit numbers, 20 steps: the pressure solve is not the population's, and what the CPU is compared on is the same: every
/// field, the classes and the Sauter diameter to 1e-9, the classes adding up to the volume fraction to 1e-13.
#[test]
fn a_population_with_the_mixed_pressure_solve_agrees_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let mixed = GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() };
    for (name, degassing) in [("population, mixed solve, degassing column", true), ("population, mixed solve, column with an outlet", false)] {
        let case = Case::new(name, bubble_column(true, degassing), 20, 0.02, &[1, 5]);
        let d = drive_with(&ctx, Precision::F64, mixed, &case, |_, _, _| {});
        let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-9, sum: 1e-13, stats: 1e-9 };
        check_run(name, Precision::F64, &d, &b, 0);
        let r = d.gpu.pressure_report();
        println!("the last step's pressure solves: {r:?}");
    }
}

/// A population in a distorted three-dimensional box under a tilted gravity (the faces are not normal to the lines between the cell centres, every
/// component of both velocities moves, the lift force and the wall lubrication are on, an inlet whose bubbles are larger than the water's, a pressure
/// outlet and a symmetry side), 12 steps in 64-bit numbers: the classes and the Sauter mean diameter to 1e-10, the fields to 1e-9, the classes adding
/// up to the volume fraction to 1e-13, the count of sub-steps, the hold-up and the ledger the CPU's; the population changes the device's run.
#[test]
fn a_population_in_a_distorted_box_in_three_dimensions_agrees_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "population, distorted box";
    let case = Case::new(name, distorted_box_case(true), 12, 0.01, &[1, 4]).on(distorted_box);
    let d = drive(&ctx, Precision::F64, &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-10, sum: 1e-13, stats: 1e-9 };
    check_run(name, Precision::F64, &d, &b, 0);
    for (phase, u) in [("continuous", &d.cpu.solver.uc), ("dispersed", &d.cpu.solver.ud)] {
        let umax: Vec<f64> = (0..3).map(|i| u[i].cells.iter().fold(0.0f64, |m, x| m.max(x.abs()))).collect();
        println!("the distorted box: the largest components of the {phase} velocity {umax:?}");
        assert!(umax.iter().all(|&x| x > 1e-6), "{phase}: {umax:?}");
    }
    population_matters(&ctx, Precision::F64, &d, &distorted_box_case(false), |_| {});
}

/// Lopez de Bertodano's dispersion with a coefficient above the default (0.1) so that it matters (it uses the pair's drag per fraction, which has the
/// Sauter diameter in), and the eddy viscosity in the dispersed phase on.
fn lopez_de_bertodano(s: &mut TwoFluid) {
    s.settings.pair.dispersion = TurbulentDispersion::LopezDeBertodano { coefficient: 1.0 };
    s.settings.dispersed_turbulent = true;
}

/// The population with everything that has the bubble diameter in it: the k-omega SST column of the fourth work package with Sato's bubble-induced
/// viscosity (the diameter), Tomiyama's lift (the diameter and the Eotvos number of its horizontal extent: the sparger's 7 mm bubbles are past the
/// size where it turns negative) and Antal's lubrication (the diameter), and Lopez de Bertodano's dispersion (the drag per fraction), 20 steps on the
/// CPU's time steps (at most 20 ms) in 64-bit numbers. Everything agrees to 1e-9: the classes, the Sauter diameter, the fields, and the volume
/// fraction, the eddy viscosity, k and omega too, for which the fourth work package's longer SST runs needed 1e-8 and 1e-7.
#[test]
fn a_population_with_the_sst_model_lift_lubrication_and_dispersion_agrees_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "population, SST with lift, lubrication and Lopez de Bertodano";
    let case = Case::new(name, turbulent_column(true), 20, 0.02, &[1, 5]).with(lopez_de_bertodano);
    let d = drive(&ctx, Precision::F64, &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    let b = Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-9, sum: 1e-13, stats: 1e-9 };
    check_run(name, Precision::F64, &d, &b, 0);
    let nut = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    println!("the largest eddy viscosity {nut:.3e} m2/s");
    assert!(nut > 1e-6, "the turbulence has developed: {nut:e}");
    assert!(d.host.solver.nu_bit.iter().any(|x| *x > 0.0), "Sato's viscosity is above zero somewhere");
    population_matters(&ctx, Precision::F64, &d, &turbulent_column(false), lopez_de_bertodano);
}

/// The same column in 32-bit numbers (20 steps): the fields, the eddy viscosity, k and omega within 1e-3 (the bound of the fifth work package's SST
/// column), the classes and the Sauter diameter within 1e-3, the classes' sum within 1e-5 of the volume fraction.
#[test]
fn a_population_with_the_sst_model_lift_lubrication_and_dispersion_in_32_bit_numbers() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let name = "population, SST with lift, lubrication and Lopez de Bertodano";
    let case = Case::new(name, turbulent_column(true), 20, 0.02, &[1, 5]).with(lopez_de_bertodano);
    let d = drive(&ctx, Precision::F32, &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    let b = Bounds { fields: 1e-3, alpha: 1e-3, turbulence: 1e-3, classes: 1e-3, sum: 1e-5, stats: STATS_32 };
    check_run(name, Precision::F32, &d, &b, 1);
}

// ---- 3. the state -------------------------------------------------------------------------------------------------------------------------

/// The Sauter mean diameter of every cell from the classes of `p`, by the CPU's own sums (in its order).
fn sauter(p: &PopBal) -> Vec<f64> {
    (0..p.d32_ref.len())
        .map(|c| {
            let (mut v, mut a) = (0.0, 0.0);
            for i in 0..p.n_classes() {
                v += p.frac[i][c];
                a += p.frac[i][c] / p.s.diameters[i];
            }
            if a > 1e-300 {
                v / a
            } else {
                p.s.diameter
            }
        })
        .collect()
}

/// The index of the patch called `name` of `s`'s mesh.
fn patch_named(s: &TwoFluid, name: &str) -> usize {
    s.m.mesh.patches().iter().position(|p| p.name == name).unwrap_or_else(|| panic!("no patch {name}"))
}

/// A fresh run of the degassing column with a population (what a state is loaded into or copied from).
fn fresh() -> EulerianRun {
    eulerian_run(&bubble_column(true, true), "Column", column_mesh()).unwrap().0
}

/// The limits of the state tests (the fourth work package's): the classes and the Sauter diameter 1e-9 like the fields, the classes' sum 1e-13.
fn check_state(label: &str, a: &TwoFluid, b: &TwoFluid) {
    let e = state_errors(a, b);
    let p = pop_errors(a, b);
    show(label, &e);
    show(&format!("{label}, the population"), &p);
    for (k, v) in e.iter().chain(p.iter()) {
        let bound = if *k == "sum" { 1e-13 } else { 1e-9 };
        assert!(*v < bound, "{label}: {k}: {v:e} (bound {bound:e})");
    }
}

/// The state with its population balance goes back to the host (the classes, the Sauter mean diameter of every cell, and with them the host's
/// fields "Sauter mean diameter" and "Interfacial area density"), and the CPU goes on from it with the device's own result; a CPU state with a
/// population is loaded onto the device and the next step is the same on both, also with other class shares at an inlet than the device was made
/// with (the shares are rebuilt from the CPU state by `load`); loading a state and bringing it back changes nothing.
#[test]
fn a_state_with_a_population_goes_back_to_the_host_and_the_cpu_goes_on_from_it() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (mut a, mut a2) = (fresh(), fresh());
    let mut g = gpu_with(&ctx, &a.solver, Precision::F64).unwrap();
    let start = pop_of(&a.solver).frac.clone();
    let scale = a.solver.alpha.iter().fold(0.0f64, |m, x| m.max(*x));
    for _ in 0..8 {
        g.step(0.01).unwrap();
    }
    g.to_host(&mut a.solver).unwrap();
    assert!((a.solver.time - 0.08).abs() < 1e-15, "{}", a.solver.time);
    // the classes came back, moved from where they started, adding up to the volume fraction, and the Sauter mean diameter is made from them
    let moved = (0..start.len()).fold(0.0f64, |m, i| m.max(rel_to(&pop_of(&a.solver).frac[i], &start[i], scale)));
    println!("the classes moved by {moved:.1e} of the largest volume fraction in 8 steps; their sum is off the volume fraction by {:.1e}", class_sum_error(&a.solver));
    assert!(moved > 1e-3, "{moved:e}");
    assert!(class_sum_error(&a.solver) < 1e-13);
    let remade = sauter(pop_of(&a.solver));
    assert!(rel(&pop_of(&a.solver).d32_ref, &remade) < 1e-14, "the Sauter diameter is made from the classes: {:e}", rel(&pop_of(&a.solver).d32_ref, &remade));
    let (lo, hi) = d32_range(&a.solver);
    assert!(hi > 1.05 * lo, "the Sauter diameter varies: {lo} to {hi}");
    // the host's fields of the Sauter mean diameter and the interfacial area follow the classes
    let names: Vec<String> = FieldSource::names(&a, 0).into_iter().map(|f| f.name).collect();
    assert!(names.iter().any(|n| n == "Sauter mean diameter") && names.iter().any(|n| n == "Interfacial area density"), "{names:?}");
    let d32 = FieldSource::cell_values(&a, 0, "Sauter mean diameter").expect("the Sauter mean diameter").to_vec();
    let area = FieldSource::cell_values(&a, 0, "Interfacial area density").expect("the interfacial area density").to_vec();
    let want_area: Vec<f64> = (0..d32.len()).map(|c| 6.0 * a.solver.alpha[c] / remade[c]).collect();
    println!(
        "the field of the Sauter mean diameter against the classes': {:.1e}, the interfacial area's against 6 alpha / d32: {:.1e}",
        rel(&d32, &remade),
        rel(&area, &want_area)
    );
    assert!(rel(&d32, &remade) < 1e-14 && rel(&area, &want_area) < 1e-14);
    assert!(d32.iter().any(|d| (d - 0.003).abs() > 1e-5), "the field is not the phase's diameter everywhere");
    // the same state twice: the host's copy to go on with and a copy to compare with
    g.to_host(&mut a2.solver).unwrap();
    // the host goes on from the device's state, and so does the device
    for _ in 0..4 {
        with_transport_controls(tight(), || a.solver.step(0.01)).unwrap();
        g.step(0.01).unwrap();
    }
    let mut b = fresh();
    g.to_host(&mut b.solver).unwrap();
    check_state("after the host went on from the device's state", &b.solver, &a.solver);
    // load the host's state back on the device: it comes back unchanged, and the next step is the same on both
    g.load(&a.solver).unwrap();
    g.to_host(&mut b.solver).unwrap();
    let e = pop_errors(&b.solver, &a.solver);
    show("after a state was loaded and brought back, the population", &e);
    assert!(e[0].1 == 0.0 && e[1].1 == 0.0, "the classes and the Sauter diameter make the round trip unchanged: {e:?}");
    let (sc, sg) = (with_transport_controls(tight(), || a.solver.step(0.01)).unwrap(), g.step(0.01).unwrap());
    g.to_host(&mut b.solver).unwrap();
    check_state("after a state was loaded", &b.solver, &a.solver);
    assert_eq!(sc.substeps, sg.substeps);
    // other shares at the inlet in the host's state: loading rebuilds the device's table, the step is the CPU's and differs from the step with the
    // device's own shares by far more than that agreement
    let bottom = patch_named(&a.solver, "bottom");
    g.to_host(&mut a.solver).unwrap();
    g.to_host(&mut a2.solver).unwrap();
    {
        let pop = a.solver.pop.as_mut().unwrap();
        let before = pop.inlet[bottom].clone();
        pop.inlet[bottom] = PopBal::share_of(&pop.x, 0.0025);
        assert!(before.iter().zip(&pop.inlet[bottom]).any(|(x, y)| (x - y).abs() > 0.1), "the inlet shares are other ones now: {before:?} to {:?}", pop.inlet[bottom]);
    }
    g.load(&a.solver).unwrap();
    let (sc, sg) = (with_transport_controls(tight(), || a.solver.step(0.01)).unwrap(), g.step(0.01).unwrap());
    with_transport_controls(tight(), || a2.solver.step(0.01)).unwrap();
    g.to_host(&mut b.solver).unwrap();
    check_state("after a state with other inlet shares was loaded", &b.solver, &a.solver);
    assert_eq!(sc.substeps, sg.substeps);
    let effect = pop_errors(&a.solver, &a2.solver);
    show("the other inlet shares against the device's own, on the CPU", &effect);
    assert!(effect[0].1 > 1e-6 && effect[1].1 > 1e-6, "the inlet shares matter: {effect:?}");
    // a state from the very start put on a device that has run: the classes are the start's again
    let start_run = fresh();
    g.load(&start_run.solver).unwrap();
    g.to_host(&mut b.solver).unwrap();
    let e = pop_errors(&b.solver, &start_run.solver);
    assert!(e[0].1 == 0.0 && e[1].1 == 0.0 && b.solver.time == 0.0, "{e:?}");
}

/// The round trip in both precisions: a state run on the device, brought to the host, loaded again and brought back is the same bit for bit
/// (the classes, the Sauter diameter, the volume fraction), and the sum of the classes is the volume fraction to the precision's own limit.
#[test]
fn the_population_makes_the_round_trip_to_the_host_and_back_unchanged_in_both_precisions() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        let (mut a, mut b) = (fresh(), fresh());
        let mut g = gpu_with(&ctx, &a.solver, prec).unwrap();
        for _ in 0..6 {
            g.step(0.01).unwrap();
        }
        g.to_host(&mut a.solver).unwrap();
        g.load(&a.solver).unwrap();
        g.to_host(&mut b.solver).unwrap();
        let (pa, pb) = (pop_of(&a.solver), pop_of(&b.solver));
        let same = (0..pa.n_classes()).all(|i| pa.frac[i] == pb.frac[i]) && pa.d32_ref == pb.d32_ref && a.solver.alpha == b.solver.alpha;
        let sum = class_sum_error(&a.solver);
        println!("{prec:?}: the classes' sum is off the volume fraction by {sum:.1e}; the round trip is unchanged: {same}");
        assert!(same, "{prec:?}: the round trip changed the state");
        assert!(sum < if prec == Precision::F64 { 1e-13 } else { 1e-5 }, "{prec:?}: {sum:e}");
        // and the device goes on from the loaded state like from the one it had: the classes keep adding up
        g.step(0.01).unwrap();
        g.to_host(&mut b.solver).unwrap();
        assert!(class_sum_error(&b.solver) < if prec == Precision::F64 { 1e-13 } else { 1e-5 });
    }
}

/// A state with other classes than the device's, or with a population balance where the device has none (or the other way round), is refused by
/// name before anything is written; the device with the same classes takes it.
#[test]
fn a_state_with_other_classes_is_refused_by_name_and_the_same_classes_are_taken() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let run = fresh();
    let mut g = gpu_with(&ctx, &run.solver, Precision::F32).unwrap();
    g.step(0.01).unwrap();
    let before = g.internal("popdia").unwrap();
    // another number of classes
    let mut other = fresh();
    make_classes(&mut other.solver, 12, 0.001);
    let e = g.load(&other.solver).expect_err("a state with 12 classes is refused");
    println!("12 classes: {e}");
    assert!(e.contains("12 size classes") && e.contains("10") && e.contains("new GpuTwoFluid"), "{e}");
    // the same number with other diameters
    let mut other = fresh();
    make_classes(&mut other.solver, 10, 0.0011);
    let e = g.load(&other.solver).expect_err("a state with other diameters is refused");
    println!("other diameters: {e}");
    assert!(e.contains("class diameters") && e.contains("new GpuTwoFluid"), "{e}");
    // no population in the host's state, or none in the device
    let mut none = eulerian_run(&bubble_column(false, true), "Column", column_mesh()).unwrap().0;
    let e = g.load(&none.solver).expect_err("a state without a population is refused");
    println!("no population in the state: {e}");
    assert!(e.contains("the device has a population balance") && e.contains("none"), "{e}");
    let mut plain = gpu_with(&ctx, &none.solver, Precision::F32).unwrap();
    let e = plain.load(&run.solver).expect_err("a state with a population is refused by a device without one");
    println!("no population in the device: {e}");
    assert!(e.contains("has a population balance") && e.contains("the device has none"), "{e}");
    // the refusals wrote nothing: the Sauter diameters the device holds are the ones it had
    assert_eq!(g.internal("popdia").unwrap(), before);
    plain.to_host(&mut none.solver).unwrap();
    // the same classes are taken
    g.load(&run.solver).unwrap();
}

// ---- 4. what the device refuses ----------------------------------------------------------------------------------------------------------

/// The break-up and coalescence kernels are the device's since work package E7 (their agreement with the CPU is the business of `gpu_eulerian_popsrc`):
/// every kernel, alone and together, is taken in both precisions with the number of classes the case file takes, the model's defaults too; what is
/// refused is what the CPU's `gpu_blockers()` names: more size classes than the device carries (64) and, where the population has a kernel, more than
/// the sources take (40), before it builds anything; the transport of the classes alone takes up to 64 and the sources up to 40, in a step that keeps
/// the classes adding up to the volume fraction.
#[test]
fn the_device_takes_the_break_up_and_coalescence_kernels_and_refuses_more_classes_than_it_carries_by_name() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let cases = [
        (json!({"type": "luo_svendsen"}), json!({"type": "none"})),
        (json!({"type": "constant", "frequency": 0.5}), json!({"type": "none"})),
        (json!({"type": "none"}), json!({"type": "prince_blanch"})),
        (json!({"type": "none"}), json!({"type": "constant", "rate": 1e-6})),
        (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"})),
    ];
    for (breakup, coalescence) in cases {
        let mut e = air(0.02, false, false);
        e["population"] = json!({"classes": 10, "smallest": 0.0015, "largest": 0.009, "breakup": breakup, "coalescence": coalescence});
        let s = setup_with(e, json!([sparger(JG, None), side_walls(), outlet_top()]), "laminar");
        let (run, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
        assert!(run.solver.gpu_blockers().is_empty(), "{breakup} and {coalescence}: {:?}", run.solver.gpu_blockers());
        for prec in [Precision::F32, Precision::F64] {
            if !ctx.supports(prec) {
                continue;
            }
            GpuTwoFluid::new(&ctx, &run.solver, prec).unwrap_or_else(|e| panic!("{breakup} and {coalescence} ({prec:?}): {e}"));
        }
    }
    // the defaults of the case's population (Luo and Svendsen's break-up, Prince and Blanch's coalescence) are taken too
    let mut e = air(0.02, false, false);
    e["population"] = json!({"classes": 10});
    let s = setup_with(e, json!([sparger(JG, None), side_walls(), outlet_top()]), "laminar");
    let (run, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
    GpuTwoFluid::new(&ctx, &run.solver, Precision::F32).unwrap_or_else(|e| panic!("the defaults: {e}"));
    // more classes than the device carries
    let mut many = fresh();
    make_classes(&mut many.solver, NC_MAX + 1, 0.001);
    let err = GpuTwoFluid::new(&ctx, &many.solver, Precision::F32).err().expect("more classes than the device carries are refused");
    println!("{err}");
    assert!(err.contains("a population balance of more than 64 size classes") && err.contains("CPU"), "{err}");
    // more classes than the sources take, with a kernel (the transport alone takes them)
    let mut many = fresh();
    make_classes(&mut many.solver, POP_SRC_MAX + 1, 0.001);
    GpuTwoFluid::new(&ctx, &many.solver, Precision::F32).unwrap_or_else(|e| panic!("{} classes, no kernel: {e}", POP_SRC_MAX + 1));
    let kernel = fluidcraft_case::eulerian_pop::Breakup::Constant { frequency: 0.5 };
    many.solver.settings.population.as_mut().unwrap().breakup = kernel;
    many.solver.pop.as_mut().unwrap().s.breakup = kernel;
    let err = GpuTwoFluid::new(&ctx, &many.solver, Precision::F32).err().expect("more classes than the sources take are refused");
    println!("{err}");
    assert!(err.contains("break-up or coalescence with more than 40 size classes") && err.contains("CPU"), "{err}");
    // the most it carries, and the fewest: the transport alone up to 64, the sources up to 40
    for (n, with_kernels) in [(2, false), (NC_MAX, false), (2, true), (POP_SRC_MAX, true)] {
        let mut some = fresh();
        make_classes(&mut some.solver, n, 0.001);
        if with_kernels {
            let (b, c) = (kernel, fluidcraft_case::eulerian_pop::Coalescence::Constant { rate: 1e-7 });
            for ps in [some.solver.settings.population.as_mut().unwrap(), &mut some.solver.pop.as_mut().unwrap().s] {
                ps.breakup = b;
                ps.coalescence = c;
            }
        }
        let mut g = GpuTwoFluid::new(&ctx, &some.solver, Precision::F32).unwrap_or_else(|e| panic!("{n} classes: {e}"));
        g.step(0.01).unwrap();
        g.to_host(&mut some.solver).unwrap();
        assert!(class_sum_error(&some.solver) < 1e-5, "{n} classes: {:e}", class_sum_error(&some.solver));
    }
}

// ---- 5. the cost of a step ----------------------------------------------------------------------------------------------------------------

/// The population balance at the phase's own diameter: the smallest class is the 3 mm of the phase (the sparger's bubbles too), so all the dispersed
/// volume is in the one class and the Sauter diameter is the phase's, to round-off. The same case without a population balance is the same flow:
/// the cost comparisons need the two to take the same pressure iterations.
fn neutral_column(with_population: bool, sst: bool) -> Setup {
    let mut e = air(0.02, false, false);
    if with_population {
        e["population"] = json!({"classes": 10, "smallest": 0.003, "largest": 0.009, "breakup": {"type": "none"}, "coalescence": {"type": "none"}});
    }
    setup_with(e, json!([sparger(JG, None), side_walls(), outlet_top()]), if sst { "k_omega_sst" } else { "laminar" })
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

/// What a step costs the host: the submissions, read-backs, dispatches and buffer writes per step over `steps` steps of 10 ms after three of warming up,
/// the submissions of the first step, the sub-steps of every step (the first, the two of warming up and the steps counted), the pressure iterations
/// of the steps counted (the last corrector's of each step) and the cost of every step by itself.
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
/// and in the step before it (the first block of iterations of a solve is sized by what the step before needed, and the plan of the transports by its
/// sub-steps, so a step after one that took another count may submit and dispatch differently).
fn clean_steps(a: &Cost, b: &Cost) -> Vec<usize> {
    let same = |k: usize| a.per_step[k].substeps == b.per_step[k].substeps && a.per_step[k].solver_iterations == b.per_step[k].solver_iterations;
    (COUNTED_FROM..a.per_step.len()).filter(|&k| same(k) && same(k - 1)).collect()
}

/// The dispatches the population balance adds to the transports of step `k` of a run whose steps took the sub-steps `ns`, with `chunks` chunks of
/// eight classes: three per chunk for every sub-step the transport plans (the donors' shares, the advection, the renormalisation; the plan holds the
/// sub-steps of the step before plus one, or all those the step needs when that is more, and a sub-step the step does not need stops at its first
/// line) and one per chunk for every run of the plan with the Sauter diameter in it (the plan of the first guess, and the second plan of a step that
/// needed more sub-steps than the guess).
fn population_dispatches_in_step(chunks: u64, ns: &[usize], k: usize) -> u64 {
    let guess = if k == 0 { 1 } else { ns[k - 1] + 1 };
    let planned = guess.max(ns[k]) as u64;
    let runs = 1 + u64::from(ns[k] > guess);
    3 * chunks * planned + chunks * runs
}

/// The dispatches the population balance adds to the transports of the steps `from..` of a run whose steps took the sub-steps `ns`
/// (see [`population_dispatches_in_step`]).
fn population_dispatches(chunks: u64, ns: &[usize], from: usize) -> u64 {
    (from..ns.len()).map(|k| population_dispatches_in_step(chunks, ns, k)).sum()
}

/// The steps the two cases took the same way are found as they should be, and the dispatches of a step are counted from its sub-steps and the one before.
// the expected numbers are written as the formula (3 per chunk and planned sub-step, one per chunk and run), also where a factor is 1
#[allow(clippy::identity_op)]
#[test]
fn the_steps_with_the_same_solves_are_picked_out_and_the_population_dispatches_counted_per_step() {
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
    // one step of the second case takes another iteration: that step and the one after it are not clean, the first counted one stays clean
    let mut other: Vec<StepCost> = (0..9).map(|_| step(2, 12)).collect();
    other[5] = step(2, 13);
    assert_eq!(clean_steps(&a, &cost(other)), vec![3, 4, 7, 8]);
    // a step of the warming-up that took another sub-step spoils the first counted step too
    let mut other: Vec<StepCost> = (0..9).map(|_| step(2, 12)).collect();
    other[2] = step(3, 12);
    assert_eq!(clean_steps(&a, &cost(other)), vec![4, 5, 6, 7, 8]);
    // the dispatches of one step: the guess of the plan is the step before's sub-steps plus one
    assert_eq!(population_dispatches_in_step(2, &[1, 2, 2, 3, 1], 0), 3 * 2 * 1 + 2 * 1);
    assert_eq!(population_dispatches_in_step(2, &[1, 2, 2, 3, 1], 1), 3 * 2 * 2 + 2 * 1);
    assert_eq!(population_dispatches_in_step(2, &[1, 2, 2, 3, 1], 3), 3 * 2 * 3 + 2 * 1);
    assert_eq!(population_dispatches_in_step(2, &[1, 2, 2, 3, 1], 4), 3 * 2 * 4 + 2 * 1);
    assert_eq!(population_dispatches_in_step(2, &[1, 4, 2], 1), 3 * 2 * 4 + 2 * 2);
    assert_eq!(population_dispatches(2, &[1, 2, 2, 3, 1], 3), 3 * 2 * 3 + 2 + 3 * 2 * 4 + 2);
}

/// The host's cost of a step with the population balance (design R2, work package E6): the same submissions and read-backs per step as the case
/// without it (7 laminar and 8 turbulent in this column, at most the 8 and 9 of the fifth work package), in both precisions, and only dispatches
/// more: per planned sub-step three for each chunk of eight classes and one per chunk for the Sauter diameter of the step's end, which is what the
/// difference of the two cases' dispatches comes to exactly (the cases take the same sub-steps and pressure iterations: the population is at the
/// phase's own diameter, so the flow is the same). That holds for the 8 steps together in 64-bit numbers. In 32-bit numbers the two flows are the same
/// only to round-off, and on a card a pressure solve may take an iteration more or less in a step, so there the counts are checked in each step whose
/// solves (and those of the step before) were the same in both cases, and those have to be at least half of the steps.
#[test]
fn the_population_adds_dispatches_to_a_step_and_no_submission_or_read_back() {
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
            let expected = population_dispatches(chunks, &with.substeps, COUNTED_FROM) as i64;
            let clean = clean_steps(&with, &without);
            let solver_iterations = |c: &Cost| c.per_step[COUNTED_FROM..].iter().map(|s| s.solver_iterations).collect::<Vec<_>>();
            println!(
                "TABLE | cost of a step with a population | {name} | {prec:?} | {:.2} submissions and {:.2} read-backs per step (without: {:.2} and {:.2}), {:.0} dispatches per step (without: {:.0}), {:.1} buffer writes (without {:.1}); the first step {} submissions (without {}); {extra} more dispatches in {steps} steps ({expected} expected from the chunks and the planned sub-steps of {:?}); {} of the {steps} steps took the same solves in both cases ({:?} pressure iterations, without: {:?})",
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
                assert_eq!(extra, expected, "{name}, {prec:?}: the population's dispatches");
            } else {
                // In 32-bit numbers the flows of the two cases are the same only to round-off: the Sauter diameter v / (v / d) is the phase's diameter to a few
                // units in the last place, and a device's division need not be the correctly rounded one (2.5 units in the last place in WGSL), so the flow
                // moves by 1e-7 and a pressure solve may take one iteration more or less in a step (on the 4070 Ti the laminar case's 8 steps took 37 against
                // 36 iterations, and the one iteration is 9 dispatches). The accounting holds step by step in the steps whose solves were the same in both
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
                    assert_eq!(
                        a.dispatches as i64 - b.dispatches as i64,
                        population_dispatches_in_step(chunks, &with.substeps, k) as i64,
                        "{name}, {prec:?}: the population's dispatches in step {k}"
                    );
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

/// The population at the phase's own diameter changes nothing in the flow: the device's run with it (all the volume in the smallest class, the
/// 3 mm of the phase) is the device's run without a population balance, to what the Sauter diameter's own round-off moves (v / (v / d) is d to
/// the last bit or two), in 64-bit numbers over 30 steps of the column with the pressure outlet.
#[test]
fn a_population_at_the_phases_own_diameter_changes_nothing_in_the_flow() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let dts = vec![0.02; 30];
    let with = device_only(&ctx, Precision::F64, &neutral_column(true, false), column_mesh, |_| {}, &dts);
    let without = device_only(&ctx, Precision::F64, &neutral_column(false, false), column_mesh, |_| {}, &dts);
    let e = state_errors(&with.solver, &without.solver);
    show("a population at the phase's diameter against none", &e);
    assert!(worst(&e) < 1e-11, "{e:?}");
    let p = pop_of(&with.solver);
    let (lo, hi) = d32_range(&with.solver);
    println!("the Sauter mean diameter of the cells: {lo:.9e} to {hi:.9e} m");
    assert!((lo - 0.003).abs() < 1e-15 && (hi - 0.003).abs() < 1e-15, "{lo} {hi}");
    // all the volume is in the smallest class
    let rest: f64 = (1..p.n_classes()).map(|i| p.frac[i].iter().fold(0.0f64, |m, x| m.max(*x))).sum();
    assert!(rest < 1e-15, "{rest:e}");
}

/// The dispatches the population adds to the transport alone, from one common state (the stirred one, 8 x 16 cells, with its two inlets), with 2, 8, 9,
/// 17 and 64 classes, in two transports in a row (the first has to ask for more sub-steps than its guess of one, the second plans one more than the
/// first needed): three per chunk of eight classes for every planned sub-step and one per chunk for every run of the Sauter diameter's plan, no
/// submission and no read-back more than the transport without a population has; in both precisions.
#[test]
fn the_transport_stage_adds_three_dispatches_per_chunk_and_planned_sub_step_and_one_per_chunk() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for classes in [2usize, 8, 9, 17, NC_MAX] {
            let run = stirred(11, 2.0e-5, Some(classes));
            let mut twin = stirred(11, 2.0e-5, Some(classes));
            twin.solver.pop = None;
            twin.solver.settings.population = None;
            let mut with = gpu_with(&ctx, &run.solver, prec).unwrap();
            let mut without = gpu_with(&ctx, &twin.solver, prec).unwrap();
            let dt = 0.1;
            let chunks = classes.div_ceil(8) as u64;
            let mut ns = Vec::new();
            for round in 0..2 {
                let before = gpu::stats();
                let na = with.transport(dt).unwrap();
                let a = gpu::stats().since(before);
                let before = gpu::stats();
                let nb = without.transport(dt).unwrap();
                let b = gpu::stats().since(before);
                ns.push(na);
                let expected = population_dispatches(chunks, &ns, round);
                println!(
                    "TABLE | the transport's dispatches | {prec:?} | {classes} classes | {chunks} chunks | round {round}, {na} sub-steps | {} dispatches with the population, {} without: {} more, {expected} expected | {} and {} submissions, {} and {} read-backs",
                    a.dispatches,
                    b.dispatches,
                    a.dispatches as i64 - b.dispatches as i64,
                    a.submits,
                    b.submits,
                    a.readbacks,
                    b.readbacks
                );
                assert_eq!(na, nb, "the same sub-steps");
                assert_eq!(a.dispatches - b.dispatches, expected, "{classes} classes, round {round}: dispatches more");
                assert_eq!((a.submits, a.readbacks), (b.submits, b.readbacks), "{classes} classes, round {round}: submissions and read-backs");
            }
        }
    }
}

// ---- 6. the phase times --------------------------------------------------------------------------------------------------------------------

/// `phase_times()` with a population balance: the population's share of the transport is positive and a part of it, the phases (the transport without
/// the population's share, the population's, the assembly, the pressure solve, the correction, the turbulence) add up to the step's time (to the
/// host's own work between them), the share is zero without a population balance and before a profiled step, and a profiled run gives the unprofiled
/// run's results (the classes and the Sauter diameter too).
#[test]
fn the_phase_times_have_a_population_share_and_add_up_to_the_step() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, s) in [("laminar", bubble_column(true, false)), ("SST", turbulent_column(true))] {
            let (run, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
            let mut plain = gpu_with(&ctx, &run.solver, prec).unwrap();
            let mut timed = gpu_with(&ctx, &run.solver, prec).unwrap();
            let zero = timed.phase_times();
            assert_eq!((zero.step, zero.transport, zero.population, zero.assembly, zero.pressure_solve, zero.correction, zero.turbulence), (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0));
            timed.profile = true;
            for k in 0..5 {
                plain.step(0.01).unwrap();
                timed.step(0.01).unwrap();
                let t = timed.phase_times();
                let sum = t.transport + t.population + t.assembly + t.pressure_solve + t.correction + t.turbulence;
                println!("{name} {prec:?} step {k}: {t:?} (phases add up to {sum:.4} s)");
                for v in [t.transport, t.population, t.assembly, t.pressure_solve, t.correction, t.turbulence, t.step] {
                    assert!(v.is_finite() && v >= 0.0, "{t:?}");
                }
                assert!(t.transport > 0.0 && t.population > 0.0 && t.assembly > 0.0 && t.pressure_solve > 0.0 && t.correction > 0.0 && t.step > 0.0, "{t:?}");
                assert!(sum <= t.step * 1.0001 + 1e-6, "the phases are inside the step: {sum} against {}", t.step);
                assert!(sum >= 0.8 * t.step, "the phases are most of the step: {sum} against {}", t.step);
                if name == "laminar" {
                    assert_eq!(t.turbulence, 0.0, "{t:?}");
                } else {
                    assert!(t.turbulence > 0.0, "{t:?}");
                }
            }
            let (mut ha, mut hb) = (eulerian_run(&s, "Column", column_mesh()).unwrap().0, eulerian_run(&s, "Column", column_mesh()).unwrap().0);
            plain.to_host(&mut ha.solver).unwrap();
            timed.to_host(&mut hb.solver).unwrap();
            let e = state_errors(&hb.solver, &ha.solver);
            let p = pop_errors(&hb.solver, &ha.solver);
            show(&format!("{name} {prec:?}: profiled run against the unprofiled"), &e);
            show(&format!("{name} {prec:?}: profiled run against the unprofiled, the population"), &p);
            let bound = if prec == Precision::F64 { 1e-9 } else { 2e-3 };
            assert!(worst(&e) < bound && worst(&p) < bound, "{name} {prec:?}: {e:?} {p:?}");
        }
        // no population balance, no share
        let (run, _) = eulerian_run(&bubble_column(false, false), "Column", column_mesh()).unwrap();
        let mut timed = gpu_with(&ctx, &run.solver, prec).unwrap();
        timed.profile = true;
        timed.step(0.01).unwrap();
        let t = timed.phase_times();
        assert!(t.transport > 0.0 && t.population == 0.0, "{t:?}");
    }
}
