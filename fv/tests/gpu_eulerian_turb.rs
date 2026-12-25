// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian two-fluid solver on the device with turbulence (`GpuTwoFluid`, work package E4: the k-omega SST model of the continuous phase,
//! Sato's bubble-induced viscosity, the turbulent dispersion of Burns and of Lopez de Bertodano, and the continuous phase's eddy viscosity in the
//! dispersed phase) against the CPU's (`TwoFluid::step`), in 64-bit numbers, at the levels of the design's agreement strategy:
//!
//! * the dispersion diffusivity of the cells, from a table of volume fractions, eddy viscosities, kinetic energies and slip speeds, for both models
//!   (1e-12 of the CPU's, on the cells and on the faces with the geometry factor), and the transport stage that uses it (the count of
//!   sub-steps, the fractions and the mean fluxes to 1e-13);
//! * the stages from one common state of a developed column: the viscosities, the face viscosities (the wall treatment's on no-slip walls) and
//!   the momentum operators (1e-12 of the largest entry), one pressure correction (the fluxes, the pressure and the velocities) and one
//!   turbulence update (k, omega and the eddy viscosity);
//! * the runs, on the CPU's time steps (`max_dt`, capped): the turbulent bubble column of `a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`
//!   (8 x 32 cells, a sparger, walls, an outlet), the same with Lopez de Bertodano's dispersion and with the lift force and Antal's lubrication, and
//!   a distorted three-dimensional box (the faces are not normal to the lines from the cells);
//! * the state goes back to the host and the CPU goes on from it, a CPU state with turbulence is loaded, what a step costs the host, the widest
//!   kernel, and what the device refuses.
//!
//! The linear solves of k and omega are taken to the tightest tolerance on both sides here (the production controls stop at a tenth of the
//! initial residual, which the two sides do not reach at the same iterate): the comparison is of the equations, not of the stopping rule.
//!
//! Skipped (with a message) where there is no adapter or no 64-bit floats in shaders; on a machine without a GPU run them on a software
//! Vulkan device: `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv
//! --features gpu --test gpu_eulerian_turb -- --test-threads=1`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::TurbulentDispersion;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::{Ledger, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{self, widest_kernel, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS};
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::with_transport_controls;
use fluidcraft_fv::{Bc, ScalarField};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::dot;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::sync::{Arc, Mutex, MutexGuard};

// ---- the cases (the CPU test's own) ----------------------------------------------------------------------------------------------------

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

fn column_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 32, 0.08, 0.32)
}

/// Water at rest under gravity with the Eulerian model `eulerian` and the boundaries `boundaries`, k-omega SST in the water.
fn setup_with_gravity(eulerian: Value, boundaries: Value, gravity: [f64; 3], turbulence: &str) -> Setup {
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

fn setup(eulerian: Value, boundaries: Value) -> Setup {
    setup_with_gravity(eulerian, boundaries, [0.0, -9.80665, 0.0], "k_omega_sst")
}

/// The 3 mm air bubbles of the CPU test's column with `initial` of them in the water to start with. The turbulence models of the interaction
/// (Burns' dispersion, Sato's bubble-induced viscosity) are the automatic ones; `lateral` leaves Tomiyama's lift and Antal's lubrication automatic
/// too, else they are none (as in the laminar tests of the other work packages: what this file adds is the turbulence).
fn air(initial: f64, lateral: bool) -> Value {
    let mut phase = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": initial});
    if !lateral {
        phase["interaction"] = json!({"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}});
    }
    json!({"phases": [phase]})
}

/// The superficial gas velocity of the sparger.
const JG: f64 = 0.005;

fn sparger() -> Value {
    json!({"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
           "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, JG, 0.0]}]}})
}

fn outlet_top() -> Value {
    json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
}

fn side_walls() -> Value {
    json!({"name": "Walls", "surfaces": ["left", "right"], "type": "wall"})
}

/// The CPU test's turbulent column (`a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`): air through the floor, walls, an outlet at the top.
fn turbulent_column(lateral: bool) -> Setup {
    setup(air(0.0, lateral), json!([sparger(), side_walls(), outlet_top()]))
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

/// The device solver of the case with the turbulence's linear solves taken as tight as 64-bit numbers allow (as the CPU's are here).
fn gpu_for(ctx: &Arc<GpuContext>, s: &TwoFluid) -> GpuTwoFluid {
    let mut g = gpu_with(ctx, s, GpuTwoFluidOptions::default()).unwrap_or_else(|e| panic!("{e}"));
    if let Some(t) = g.turb.as_mut() {
        t.controls = tight();
    }
    g
}

/// The controls of the turbulence equations' solves of this file, on both sides.
fn tight() -> Controls {
    Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }
}

/// One CPU step with the turbulence's solves taken to `tight()`.
fn cpu_step(s: &mut TwoFluid, dt: f64) -> Result<StepStats, String> {
    with_transport_controls(tight(), || s.step(dt))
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

/// The largest relative difference of an entry of `a` from the same entry of `b` (an absolute difference over 1e-300 where `b` is zero).
fn rel_each(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "lengths");
    a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs() / y.abs().max(1e-300)))
}

/// The largest entry (in size) of the arrays.
fn largest(v: &[&[f64]]) -> f64 {
    v.iter().flat_map(|x| x.iter()).fold(0.0f64, |m, x| m.max(x.abs()))
}

fn cat(f: &[ScalarField; 3]) -> Vec<f64> {
    f.iter().flat_map(|c| c.cells.iter().copied()).collect()
}

fn show(label: &str, e: &[(&str, f64)]) {
    let items: Vec<String> = e.iter().map(|(n, v)| format!("{n} {v:.1e}")).collect();
    println!("{label}: {}", items.join(", "));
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

/// The fields of `a` (the device's, on the host) against `b` (the CPU's): alpha, both velocities, pressure and the three flux arrays, the
/// level flux, and the turbulence: the eddy viscosity, k, omega, and the bubble-induced viscosity.
fn state_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let fscale = largest(&[&b.phi_c, &b.phi_d]);
    let (ta, tb) = (turbulence_fields(a), turbulence_fields(b));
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
        ("nut", rel(&ta[0], &tb[0])),
        ("k", rel(&ta[1], &tb[1])),
        ("omega", rel(&ta[2], &tb[2])),
        ("nu_bit", rel(&a.nu_bit, &b.nu_bit)),
    ]
}

/// The limit of each entry of [`state_errors`]: the volume fraction 1e-8 and the turbulence 1e-7 (the models' equations amplify the CPU's own
/// stopping tolerance of the pressure solves), the rest 1e-9.
fn limit(name: &str) -> f64 {
    match name {
        "alpha" => 1e-8,
        "nut" | "k" | "omega" => 1e-7,
        _ => 1e-9,
    }
}

fn check_limits(label: &str, e: &[(&'static str, f64)]) {
    for (k, v) in e {
        assert!(*v < limit(k), "{label}: {k}: {v:e} (limit {:e})", limit(k));
    }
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

// ---- 1. the dispersion diffusivity ------------------------------------------------------------------------------------------------------------

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

/// An entry of `table`, picked at random.
fn pick(seed: &mut u64, table: &[f64]) -> f64 {
    table[(((noise(seed) + 1.0) / 2.0 * table.len() as f64) as usize).min(table.len() - 1)]
}

/// The table of the dispersion's inputs: volume fractions from none to the packing limit and past the floor of the continuous fraction (0.2: 0.8 and
/// the numbers next to it), eddy viscosities and kinetic energies from none to far above what a column has, slip speeds from none to 20 m/s.
const ALPHAS: [f64; 14] = [0.0, 1e-6, 0.02, 0.1, 0.3, 0.55, 0.79, 0.8 - 1e-12, 0.8, 0.8 + 1e-12, 0.85, 0.95, 0.999, 1.0];
const NUTS: [f64; 7] = [0.0, 1e-9, 1e-6, 1e-4, 1e-3, 2e-2, 0.5];
const KS: [f64; 7] = [0.0, 1e-12, 1e-8, 1e-4, 1e-2, 0.3, 4.0];
const SLIPS: [f64; 9] = [0.0, 1e-12, 1e-6, 0.01, 0.1, 0.25, 1.0, 3.0, 20.0];

/// A turbulent column of 16 x 12 cells whose volume fractions, velocities, eddy viscosities and kinetic energies are the table's (a random pick for
/// every cell), with the dispersion `dispersion`: the cells' slip speeds (the largest 20 m/s) are along directions that are not the axes.
fn table_case(dispersion: TurbulentDispersion, seed: u64) -> (EulerianRun, Vec<f64>) {
    let (mut run, _) =
        eulerian_run(&setup(air(0.0, false), json!([side_walls(), {"name": "Ends", "surfaces": ["bottom", "top"], "type": "wall"}])), "Column", column(16, 12, 0.16, 0.12))
            .unwrap();
    run.solver.settings.pair.dispersion = dispersion;
    let n = run.solver.m.n_cells();
    let mut seed = seed;
    let mut slip = vec![0.0; n];
    for (c, slip_c) in slip.iter_mut().enumerate() {
        run.solver.alpha[c] = pick(&mut seed, &ALPHAS);
        let ur = pick(&mut seed, &SLIPS);
        *slip_c = ur;
        let (ax, ay) = (noise(&mut seed), noise(&mut seed));
        let len = (ax * ax + ay * ay).sqrt().max(1e-300);
        let u0 = [0.05 * noise(&mut seed), 0.05 * noise(&mut seed)];
        for (i, d) in [ax / len, ay / len].into_iter().enumerate() {
            run.solver.uc[i].cells[c] = u0[i];
            run.solver.ud[i].cells[c] = u0[i] + ur * d;
        }
    }
    let t = run.solver.turbulence.as_mut().unwrap();
    for c in 0..n {
        t.model.nut_mut()[c] = pick(&mut seed, &NUTS);
    }
    for c in 0..n {
        t.model.fields_mut()[0].cells[c] = pick(&mut seed, &KS);
    }
    (run, slip)
}

/// The cells' diffusivity of both models, alone: the kernel of the transport against the CPU's formulas (`Pair::drag_per_fraction` for the drag law
/// Lopez de Bertodano's model divides by), 1e-12 of the CPU's in every entry, over a table that covers the floor of the continuous fraction, the
/// absent phase, kinetic energies of 1e-12 and 4 m2/s2 and slips from 0 to 20 m/s; and the faces' (the weighted mean times the geometry factor)
/// from the state loaded onto the device against `TwoFluid::dispersion_diffusivity` itself.
#[test]
fn the_dispersion_diffusivity_of_both_models_matches_the_cpu_on_a_table() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let models = [
        ("Burns, 0.9", TurbulentDispersion::Burns { prandtl: 0.9 }),
        ("Burns, 0.5", TurbulentDispersion::Burns { prandtl: 0.5 }),
        ("Lopez de Bertodano, 0.1", TurbulentDispersion::LopezDeBertodano { coefficient: 0.1 }),
        ("Lopez de Bertodano, 0.37", TurbulentDispersion::LopezDeBertodano { coefficient: 0.37 }),
    ];
    for (name, model) in models {
        let (run, slip) = table_case(model, 12345);
        let s = &run.solver;
        let pr = s.settings.pair;
        let n = s.m.n_cells();
        let t = s.turbulence.as_ref().unwrap();
        let (nut, k) = (t.nut().to_vec(), t.k().unwrap().to_vec());
        let g = gpu_for(&ctx, s);
        // the cells: the kernel against the formula of the CPU
        let cells = g.dispersion_sweep(&pr, &s.alpha, &nut, &k, &slip).unwrap();
        let expect: Vec<f64> = (0..n)
            .map(|c| match model {
                TurbulentDispersion::Burns { prandtl } => nut[c] / prandtl / (1.0 - s.alpha[c]).max(0.2),
                TurbulentDispersion::LopezDeBertodano { coefficient } => {
                    let ur = (0..2).map(|i| (s.ud[i].cells[c] - s.uc[i].cells[c]).powi(2)).sum::<f64>().sqrt();
                    coefficient * pr.rho_c * k[c] / pr.drag_per_fraction(s.alpha[c], ur).max(1e-300)
                }
                TurbulentDispersion::None => 0.0,
            })
            .collect();
        // (the sweep's slip speed is along x only: the drag law sees the speed, which is what Lopez de Bertodano's model uses, so compare it with the
        // CPU's formula at the same speed)
        let expect_sweep: Vec<f64> = (0..n)
            .map(|c| match model {
                TurbulentDispersion::Burns { prandtl } => nut[c] / prandtl / (1.0 - s.alpha[c]).max(0.2),
                TurbulentDispersion::LopezDeBertodano { coefficient } => coefficient * pr.rho_c * k[c] / pr.drag_per_fraction(s.alpha[c], slip[c]).max(1e-300),
                TurbulentDispersion::None => 0.0,
            })
            .collect();
        let e_sweep = rel_each(&cells, &expect_sweep);
        println!("{name}: the cells' diffusivity: largest {:.3e}, the kernel against the CPU's formula {e_sweep:.1e} of each entry", largest(&[&expect_sweep]));
        assert!(e_sweep < 1e-12, "{name}: {e_sweep:e}");
        assert!(expect_sweep.iter().any(|x| *x > 0.0) && expect_sweep.contains(&0.0), "the table has zeros and non-zeros");

        // the faces: the device's `dcf` (D |S|^2/(d.S) of the inner faces, made in the transport's first kernels) against the CPU's own function
        let mut g = g;
        let face = s.dispersion_diffusivity().expect("the model is on");
        let ni = s.m.n_internal();
        let (sf, delta) = (s.m.mesh.face_areas(), &s.m.delta);
        let coef: Vec<f64> = (0..ni).map(|f| dot(sf[f], sf[f]) / dot(delta[f], sf[f])).collect();
        let want: Vec<f64> = (0..ni).map(|f| face[f] * coef[f]).collect();
        g.transport(1e-5).unwrap();
        let dcell = g.internal("dcell").unwrap();
        let dcf = g.internal("dcf").unwrap();
        let e_cells = rel_each(&dcell, &expect);
        let e_faces = rel_each(&dcf, &want);
        println!("{name}: the device's cells {e_cells:.1e} and faces {e_faces:.1e} of the CPU's, each entry; the faces' largest {:.3e}", largest(&[&want]));
        assert!(e_cells < 1e-12 && e_faces < 1e-12, "{name}: cells {e_cells:e}, faces {e_faces:e}");
    }
}

/// The transport stage with the dispersion from a state of large differences between neighbours (the table's): the count of sub-steps (the
/// dispersion is in the rate), the volume fractions after them, the mean flux of every face and the volume the clipping booked against the CPU's,
/// 1e-13, for steps of one to a few dozen sub-steps, and the second time with the device's guess of the count made.
#[test]
fn the_transport_stage_with_dispersion_counts_the_sub_steps_and_moves_the_fractions_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, model) in [("Burns", TurbulentDispersion::Burns { prandtl: 0.9 }), ("Lopez de Bertodano", TurbulentDispersion::LopezDeBertodano { coefficient: 0.1 })] {
        for dt in [2e-6, 3e-5, 4e-4] {
            let (mut run, _) = table_case(model, 777);
            // every cell holds some of both phases and the fluxes are those of a still liquid: the dispersion is all that moves the gas
            for a in run.solver.alpha.iter_mut() {
                *a = a.clamp(0.02, 0.9);
            }
            let mut g = gpu_for(&ctx, &run.solver);
            let mut counts = Vec::new();
            for repeat in 0..2 {
                let nc = run.solver.transport(dt);
                let ng = g.transport(dt).unwrap();
                counts.push((nc, ng));
                assert_eq!(nc, ng, "{name}, dt {dt}: the count of sub-steps");
                let (alpha, gd, gc) = (g.alpha.download().unwrap(), g.gd.download().unwrap(), g.gc.download().unwrap());
                let fscale = largest(&[&run.solver.gd]).max(1e-300);
                let e = [
                    ("alpha", rel_to(&alpha, &run.solver.alpha, 1.0)),
                    ("gd", rel_to(&gd, &run.solver.gd, fscale)),
                    ("gc", rel_to(&gc, &run.solver.gc, fscale)),
                    ("clipped", (g.ledger.clipped - run.solver.ledger.clipped).abs() / run.solver.volumes().0.max(1e-300)),
                ];
                show(&format!("{name}, dt {dt:e}, pass {repeat} ({nc} sub-steps)"), &e);
                for (k, v) in &e {
                    assert!(*v < 1e-13, "{name}, dt {dt}: {k}: {v:e}");
                }
            }
            println!("{name}, dt {dt:e}: sub-steps {counts:?}");
        }
    }
}

// ---- 2. the stages from one state -------------------------------------------------------------------------------------------------------

/// What the CPU's formulas make of the viscosities and the momentum operators of the state of `s` with the velocities as the old ones (the
/// arrays the device keeps, by name): the viscosities of the cells with the eddy viscosity of the turbulence and Sato's, the faces' (the CPU's
/// `viscous`, the wall treatment's on no-slip walls), the diagonal, the off-diagonals and H of each phase.
struct Reference {
    nu_c: Vec<f64>,
    nu_d: Vec<f64>,
    nu_bit: Vec<f64>,
    gam_c: Vec<f64>,
    gam_d: Vec<f64>,
    e2: Vec<f64>,
    upper_c: Vec<f64>,
    lower_c: Vec<f64>,
    upper_d: Vec<f64>,
    lower_d: Vec<f64>,
    h6: Vec<f64>,
}

fn reference_operators(s: &TwoFluid, dt: f64) -> Reference {
    let m = &s.m;
    let (n, nf, ni) = (m.mesh.n_cells(), m.mesh.n_faces(), m.mesh.n_internal_faces());
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let vol = m.mesh.cell_volumes();
    let pr = s.settings.pair;
    let (rc, rd) = (pr.rho_c, pr.rho_d);
    let nut: Vec<f64> = s.turbulence.as_ref().map_or_else(|| vec![0.0; n], |t| t.nut().to_vec());
    let ac: Vec<f64> = s.alpha.iter().map(|a| (1.0 - a).max(1e-6)).collect();
    let ad: Vec<f64> = s.alpha.iter().map(|a| a.max(1e-6)).collect();
    let (mut cvc, mut cvd, mut nu_c, mut nu_d, mut nu_bit) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for c in 0..n {
        let ur = [s.ud[0].cells[c] - s.uc[0].cells[c], s.ud[1].cells[c] - s.uc[1].cells[c], s.ud[2].cells[c] - s.uc[2].cells[c]];
        let urm = dot(ur, ur).sqrt();
        let a = s.alpha[c];
        cvd[c] = pr.virtual_mass * rc / rd;
        cvc[c] = pr.virtual_mass * a / ac[c];
        nu_bit[c] = s.settings.bit * a * pr.diameter * urm;
        nu_c[c] = pr.mu_c / rc + nut[c] + nu_bit[c];
        nu_d[c] = pr.mu_d / rd + if s.settings.dispersed_turbulent { nut[c] } else { 0.0 };
    }
    let (gam_c, gam_d) = s.viscous(&nu_c, &nu_d);
    let coef: Vec<f64> = (0..nf).map(|f| dot(sf[f], sf[f]) / dot(m.delta[f], sf[f])).collect();
    let operator = |gflux: &[f64], gamma: &[f64], cv: &[f64], a: &[f64], u: &[ScalarField; 3]| {
        let mut e: Vec<f64> = vol.iter().map(|v| v / dt).collect();
        let (mut upper, mut lower) = (vec![0.0; ni], vec![0.0; ni]);
        let mut src = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        for f in 0..nf {
            let p = own[f];
            if f < ni {
                let q = nb[f];
                let d = gamma[f] * coef[f];
                let (cp, cq) = if gflux[f] >= 0.0 { (0.0, gflux[f]) } else { (-gflux[f], 0.0) };
                let tp = ((1.0 + cv[p]) * cp + d) / a[p];
                let tq = ((1.0 + cv[q]) * cq + d) / a[q];
                e[p] += tp;
                e[q] += tq;
                upper[f] -= tp;
                lower[f] -= tq;
                continue;
            }
            let b = f - ni;
            if u[0].bcs[m.face_patch[b]] == Bc::Empty {
                continue;
            }
            let inflow = (-gflux[f]).max(0.0) * (1.0 + cv[p]);
            let d = if u[0].bcs[m.face_patch[b]] == Bc::Fixed { gamma[f] * coef[f] } else { 0.0 };
            let t = (inflow + d) / a[p];
            e[p] += t;
            for (i, sc) in src.iter_mut().enumerate() {
                sc[p] += t * u[i].boundary[b];
            }
        }
        let h: Vec<Vec<f64>> = (0..3)
            .map(|i| {
                let mut h = src[i].clone();
                for f in 0..ni {
                    h[own[f]] -= upper[f] * u[i].cells[nb[f]];
                    h[nb[f]] -= lower[f] * u[i].cells[own[f]];
                }
                h
            })
            .collect();
        (e, upper, lower, h)
    };
    let (e_c, upper_c, lower_c, h_c) = operator(&s.gc, &gam_c, &cvc, &ac, &s.uc);
    let (e_d, upper_d, lower_d, h_d) = operator(&s.gd, &gam_d, &cvd, &ad, &s.ud);
    Reference {
        nu_c,
        nu_d,
        nu_bit,
        gam_c,
        gam_d,
        e2: e_c.iter().chain(e_d.iter()).copied().collect(),
        upper_c,
        lower_c,
        upper_d,
        lower_d,
        h6: h_c.iter().chain(h_d.iter()).flat_map(|x| x.iter().copied()).collect(),
    }
}

/// A developed state of the turbulent column: `steps` CPU steps (the turbulence's solves tight) of at most 20 ms, and the step it would take next.
fn developed(setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize) -> (EulerianRun, f64) {
    let (mut run, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    for _ in 0..steps {
        let dt = run.solver.max_dt().min(0.02);
        cpu_step(&mut run.solver, dt).unwrap();
    }
    let dt = run.solver.max_dt().min(0.02);
    (run, dt)
}

/// The assembly of a corrector of the developed turbulent column (with an outlet, a sparger and no-slip walls) from the CPU's state: the
/// viscosities of the cells, the face viscosities of the boundary (the wall treatment's on the walls, the cell's elsewhere), the diagonal, the
/// off-diagonals and H of both phases, 1e-12 of each array's largest entry, against the CPU's formulas with the eddy viscosity, Sato's and
/// the dispersed phase's share in; then one pressure correction and one turbulence update against the CPU's.
#[test]
fn the_assembly_one_correction_and_one_turbulence_update_agree_from_a_common_state() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, lateral, dispersed_turbulent) in [("Burns and Sato", false, true), ("with the lift force and Antal's lubrication, the dispersed phase laminar", true, false)] {
        let (mut run, dt) = developed(&turbulent_column(lateral), column_mesh, 12);
        run.solver.settings.dispersed_turbulent = dispersed_turbulent;
        let nut = run.solver.turbulence.as_ref().unwrap().nut().to_vec();
        assert!(nut.iter().any(|x| *x > 1e-7), "{name}: the eddy viscosity is in play: {:e}", largest(&[&nut]));
        assert!(run.solver.settings.bit > 0.0 && run.solver.nu_bit.iter().any(|x| *x > 0.0), "{name}: Sato's viscosity is in play");
        let mut g = gpu_for(&ctx, &run.solver);

        // the assembly alone, from the loaded state
        let reference = reference_operators(&run.solver, dt);
        g.assemble(dt).unwrap();
        let get = |name: &str| g.internal(name).unwrap();
        let n = run.solver.m.n_cells();
        let pair8 = get("pair8");
        let (ni, nb) = (run.solver.m.n_internal(), run.solver.m.mesh.n_faces() - run.solver.m.n_internal());
        // the viscosities of the boundary faces the operators use: the continuous phase's (1 - afb) times the face's (the wall treatment's on walls), the dispersed phase's
        let afb = get("afb");
        let nub = get("nub");
        let gam_c_boundary: Vec<f64> = (0..nb).map(|i| (1.0 - afb[i]) * nub[i]).collect();
        let gam_d_boundary: Vec<f64> = (0..nb).map(|i| afb[i] * pair8[5 * n + run.solver.m.mesh.owner()[ni + i]]).collect();
        let wall_faces: Vec<usize> = (0..nb).filter(|&i| run.solver.bcs[run.solver.m.face_patch[i]] == fluidcraft_fv::eulerian::PatchBc::Wall).collect();
        assert!(!wall_faces.is_empty());
        // the wall treatment's viscosity differs from the cell's on the walls (the wall functions or the viscous sublayer's value)
        let differs = wall_faces.iter().any(|&i| (nub[i] - pair8[4 * n + run.solver.m.mesh.owner()[ni + i]]).abs() > 1e-9 * nub[i].abs());
        let scale_h = largest(&[&reference.h6]);
        let e = vec![
            ("nu_c", rel(&pair8[4 * n..5 * n], &reference.nu_c)),
            ("nu_d", rel(&pair8[5 * n..6 * n], &reference.nu_d)),
            ("nu_bit", rel(&pair8[6 * n..7 * n], &reference.nu_bit)),
            ("face viscosity c (boundary)", rel(&gam_c_boundary, &reference.gam_c[ni..])),
            ("face viscosity d (boundary)", rel(&gam_d_boundary, &reference.gam_d[ni..])),
            ("e2", rel(&get("e2"), &reference.e2)),
            ("upper_c", rel(&get("upper_c"), &reference.upper_c)),
            ("lower_c", rel(&get("lower_c"), &reference.lower_c)),
            ("upper_d", rel(&get("upper_d"), &reference.upper_d)),
            ("lower_d", rel(&get("lower_d"), &reference.lower_d)),
            ("h6", rel_to(&get("h6"), &reference.h6, scale_h)),
        ];
        show(&format!("{name}: the assembly (the walls' viscosity differs from the cell's: {differs})"), &e);
        for (k, v) in &e {
            assert!(*v < 1e-12, "{name}: {k}: {v:e}");
        }
        assert!(differs, "{name}: the wall treatment changes the viscosity on the walls, or the test sees nothing of it");

        // one correction and one update of the turbulence, the velocities as the old ones, the turbulence's solves tight on both sides
        let now_c: [Vec<f64>; 3] = [0, 1, 2].map(|i| run.solver.uc[i].cells.clone());
        let now_d: [Vec<f64>; 3] = [0, 1, 2].map(|i| run.solver.ud[i].cells.clone());
        let mut st = StepStats::default();
        run.solver.turbulence.as_mut().unwrap().store_old();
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
        show(&format!("{name}: one correction"), &e);
        println!("{name}: pressure iterations {} (host {}), residual {:e} (host {:e})", sg.pressure_iterations, st.pressure_iterations, sg.pressure_final, st.pressure_final);
        for (k, v) in &e {
            let tol = if k.starts_with("phi") || *k == "flux" { 1e-10 } else { 1e-9 };
            assert!(*v < tol, "{name}: {k}: {v:e}");
        }
        // the turbulence update: the same mixture flux and velocity, Euler, the solves tight
        with_transport_controls(tight(), || run.solver.update_turbulence(dt));
        g.update_turbulence(dt).unwrap();
        let t = run.solver.turbulence.as_ref().unwrap();
        let tb = g.turb.as_ref().unwrap();
        let (nut_h, k_h, w_h) = (t.nut().to_vec(), t.k().unwrap().to_vec(), t.omega().unwrap().to_vec());
        let e = vec![
            ("nut", rel(&tb.nut.download().unwrap(), &nut_h)),
            ("k", rel(&tb.k.cells.download().unwrap(), &k_h)),
            ("omega", rel(&tb.omega.cells.download().unwrap(), &w_h)),
            ("nut (each entry)", rel_each(&tb.nut.download().unwrap(), &nut_h)),
        ];
        show(&format!("{name}: one turbulence update (residuals k {:e} omega {:e})", tb.residuals[0], tb.residuals[1]), &e);
        assert!(nut_h != nut, "{name}: the update moved the eddy viscosity");
        for (k, v) in &e {
            let tol = if k.contains("each") { 1e-5 } else { 1e-7 };
            assert!(*v < tol, "{name}: {k}: {v:e}");
        }
        // the wall state of the update: the walls' viscosity of the momentum flux
        let wall_nu = tb.wall_nu.download().unwrap();
        let nu_w: Vec<f64> = (0..nb).map(|i| t.wall_nu(i, run.solver.settings.pair.mu_c / run.solver.settings.pair.rho_c)).collect();
        let e_w = rel(&wall_nu, &nu_w);
        println!("{name}: the wall state's viscosity of the momentum flux, device against CPU {e_w:.1e}");
        assert!(e_w < 1e-6, "{name}: {e_w:e}");
    }
}

// ---- 3. runs ------------------------------------------------------------------------------------------------------------------------------

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver and the errors at the steps asked for.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dts: Vec<f64>,
    checks: Vec<(usize, Errors)>,
    stats: Vec<(StepStats, StepStats)>,
}

/// `steps` steps of the case on both sides with the CPU's time steps (`max_dt` capped at `cap`) and the turbulence's solves tight, comparing at the
/// steps in `at` and the last; `init` changes the settings of both solvers first, `each` sees the device after every step.
#[allow(clippy::too_many_arguments)]
fn drive(
    ctx: &Arc<GpuContext>,
    s: &Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    init: &dyn Fn(&mut TwoFluid),
    steps: usize,
    cap: f64,
    at: &[usize],
    mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats),
) -> Drive {
    let (mut cpu, _) = eulerian_run(s, "Column", mesh()).unwrap();
    let (mut host, _) = eulerian_run(s, "Column", mesh()).unwrap();
    init(&mut cpu.solver);
    init(&mut host.solver);
    let mut gpu = gpu_for(ctx, &host.solver);
    let (mut dts, mut checks, mut stats) = (Vec::new(), Vec::new(), Vec::new());
    for k in 1..=steps {
        let dt = cpu.solver.max_dt().min(cap);
        let sc = cpu_step(&mut cpu.solver, dt).unwrap();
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

/// What every run has to show at the end: the sub-steps of every step the CPU's, the hold-up the CPU's to 1e-9, the ledger the CPU's and balanced
/// to round-off, the volume fraction in [0, 1].
fn check_run(name: &str, d: &Drive) {
    for (k, e) in &d.checks {
        check_limits(&format!("{name}, step {k}"), e);
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "{name}: sub-steps of step {}", k + 1);
    }
    let (hc, hd) = (d.cpu.solver.holdup(), d.gpu.holdup().unwrap());
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let l = d.gpu.ledger;
    let w = ledger_errors(&l, &d.cpu.solver.ledger, 1e-9);
    println!(
        "{name}: t = {:.2} s, hold-up {hd:.8} (host {hc:.8}, relative difference {:.1e}), ledger against the host's {w:.1e}, imbalance {ed:e} {ec:e} m3, sub-steps {:?}",
        d.dts.iter().sum::<f64>(),
        (hd / hc - 1.0).abs(),
        d.stats.iter().map(|(g, _)| g.substeps).collect::<Vec<_>>()
    );
    assert!((hd / hc - 1.0).abs() < 1e-9, "{name}: hold-up {hd} against the host's {hc}");
    assert!(ed.abs() < 1e-12 * l.dispersed_in, "{name}: {ed:e}");
    assert!(ec.abs() < 1e-12 * l.continuous0.max(l.continuous_out), "{name}: {ec:e}");
    assert!(l.dispersed_in > 0.0 && l.continuous_out > 0.0, "{name}: {l:?}");
    // the bubble-induced viscosity is in play, and the eddy viscosity (the CPU test's own assertions)
    if let Some(t) = d.host.solver.turbulence.as_ref() {
        assert!(t.nut().iter().all(|x| x.is_finite() && *x >= 0.0), "{name}: the eddy viscosity is finite and not negative");
    }
    assert!(d.host.solver.nu_bit.iter().any(|x| *x > 0.0), "{name}: Sato's viscosity is above zero somewhere");
}

/// The mirror of `a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas` (8 x 32 cells, k-omega SST, a sparger, walls and an outlet; Burns'
/// dispersion and Sato's viscosity as the case sets them; the lift and the lubrication none): 40 steps on the CPU's time steps (at most 20 ms). The
/// device's fields agree with the CPU's at steps 1, 5, 20 and 40 (the volume fraction to 1e-8, the eddy viscosity, k and omega to 1e-7, the rest
/// to 1e-9), the count of sub-steps of every step is the CPU's, and the hold-up (1e-9), the ledger (1e-9, balanced to 1e-12) are the CPU's.
#[test]
fn a_turbulent_column_with_an_outlet_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = turbulent_column(false);
    let d = drive(&ctx, &s, column_mesh, &|_| {}, 40, 0.02, &[1, 5, 20], |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    let pr = d.host.solver.settings.pair;
    assert!(matches!(pr.dispersion, TurbulentDispersion::Burns { .. }), "{:?}", pr.dispersion);
    assert!(d.host.solver.settings.bit > 0.0 && d.host.solver.settings.dispersed_turbulent);
    check_run("turbulent column, Burns and Sato", &d);
    // the sub-steps went beyond one in some steps (the dispersion and the drift are in the count), and the eddy viscosity grew from nothing
    let nut_max = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    println!("the largest eddy viscosity {nut_max:.3e} m2/s");
    assert!(nut_max > 1e-6);
}

/// What a model of the runs is worth to the comparison: the CPU's own result with it and without it, on the same time steps (those of the run with it),
/// as the differences [`state_errors`] measures. The device agrees with the CPU to far less than these, so a device without the model could not pass.
fn effect_of(s: &Setup, steps: usize, cap: f64, with: &dyn Fn(&mut TwoFluid), without: &dyn Fn(&mut TwoFluid)) -> Errors {
    let (mut a, _) = eulerian_run(s, "Column", column_mesh()).unwrap();
    let (mut b, _) = eulerian_run(s, "Column", column_mesh()).unwrap();
    with(&mut a.solver);
    without(&mut b.solver);
    for _ in 0..steps {
        let dt = a.solver.max_dt().min(cap);
        cpu_step(&mut a.solver, dt).unwrap();
        cpu_step(&mut b.solver, dt).unwrap();
    }
    state_errors(&a.solver, &b.solver)
}

/// Lopez de Bertodano's dispersion with a coefficient above the default (0.1) so that it matters, and the eddy viscosity in the dispersed phase on.
fn lopez_de_bertodano(s: &mut TwoFluid) {
    s.settings.pair.dispersion = TurbulentDispersion::LopezDeBertodano { coefficient: 1.0 };
    s.settings.dispersed_turbulent = true;
}

/// The models the run tests are about (Burns' dispersion, Sato's viscosity, the eddy viscosity of the dispersed phase, Lopez de Bertodano's
/// dispersion) each move the CPU's result by far more than the tolerance of the comparisons (1e-8 of the volume fraction, which each of them moves by
/// at least a hundred times that), so a device that left one of them out would fail the run tests. The CPU alone, no device needed.
#[test]
fn each_model_of_the_run_tests_moves_the_cpus_result_by_more_than_the_tolerance() {
    let s = turbulent_column(false);
    let get = |e: &[(&'static str, f64)], name: &str| e.iter().find(|(k, _)| *k == name).map(|(_, v)| *v).unwrap();
    let full = |_: &mut TwoFluid| {};
    let rows: Vec<(&str, &str, Errors)> = vec![
        ("Burns' dispersion", "alpha", effect_of(&s, 30, 0.02, &full, &|s| s.settings.pair.dispersion = TurbulentDispersion::None)),
        ("Sato's viscosity", "uc", effect_of(&s, 30, 0.02, &full, &|s| s.settings.bit = 0.0)),
        ("the dispersed phase's eddy viscosity", "ud", effect_of(&s, 30, 0.02, &full, &|s| s.settings.dispersed_turbulent = false)),
        (
            "Lopez de Bertodano's dispersion",
            "alpha",
            effect_of(&s, 30, 0.02, &lopez_de_bertodano, &|s| {
                lopez_de_bertodano(s);
                s.settings.pair.dispersion = TurbulentDispersion::None
            }),
        ),
    ];
    for (name, field, e) in &rows {
        show(&format!("without {name}"), e);
        let v = get(e, field);
        assert!(v > 1e-5 && get(e, "alpha") > 1e-6, "without {name} the CPU's {field} moves by {v:e} only (the volume fraction by {:e})", get(e, "alpha"));
    }
}

/// A longer run of the same column (120 steps, 2.3 s: the turbulence has grown to several times what it was at step 40 and the plume reaches the
/// outlet), to see that the agreement does not drift: the same limits as the short run.
#[test]
fn a_longer_turbulent_run_keeps_agreeing_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = turbulent_column(false);
    let d = drive(&ctx, &s, column_mesh, &|_| {}, 120, 0.02, &[1, 40, 80], |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run("turbulent column, 120 steps", &d);
    let nut_max = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    println!("the largest eddy viscosity {nut_max:.3e} m2/s after {:.2} s", d.dts.iter().sum::<f64>());
    assert!(nut_max > 1e-6);
}

/// The same column as the 40-step run with the turbulence's solves at their production stopping rule on both sides (the residual down to a tenth of
/// its initial value, which the CPU's solver and the device's reach at different iterates): the turbulence's fields differ by what the solves leave
/// undone and the flow by what that moves, and the count of sub-steps is still the CPU's in every step. The bounds are those of that stopping rule
/// (the volume fraction 1e-6, the turbulence 1e-3, the rest 1e-3), not of the equations: the tight runs above are the comparison of those.
#[test]
fn with_the_production_stopping_rule_of_the_turbulence_solves_the_run_agrees_to_the_solves_tolerance() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = turbulent_column(false);
    let (mut cpu, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
    let mut gpu = gpu_with(&ctx, &host.solver, GpuTwoFluidOptions::default()).unwrap();
    let controls = gpu.turb.as_ref().unwrap().controls;
    println!("the device's controls of the turbulence solves {controls:?}");
    assert!(controls.rel_tol > 0.0, "the production controls stop at a fraction of the initial residual: {controls:?}");
    for k in 1..=40 {
        let dt = cpu.solver.max_dt().min(0.02);
        let sc = cpu.solver.step(dt).unwrap();
        let sg = gpu.step(dt).unwrap();
        assert_eq!(sc.substeps, sg.substeps, "sub-steps of step {k}");
        if [1, 5, 20, 40].contains(&k) {
            gpu.to_host(&mut host.solver).unwrap();
            let e = state_errors(&host.solver, &cpu.solver);
            show(&format!("production controls, step {k}"), &e);
            for (name, v) in &e {
                let bound = match *name {
                    "alpha" => 1e-6,
                    _ => 1e-3,
                };
                assert!(*v < bound, "production controls, step {k}: {name}: {v:e} (bound {bound:e})");
            }
        }
    }
}

/// Lopez de Bertodano's dispersion (its coefficient above the default so that it matters) with the eddy viscosity in the dispersed phase on, 30 steps
/// of the same column; and Burns' with the eddy viscosity left out of the dispersed phase, 20 steps.
#[test]
fn lopez_de_bertodanos_dispersion_and_the_dispersed_phases_eddy_viscosity_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = turbulent_column(false);
    let d = drive(&ctx, &s, column_mesh, &lopez_de_bertodano, 30, 0.02, &[1, 5, 15], |_, _, _| {});
    check_run("turbulent column, Lopez de Bertodano with the dispersed phase's eddy viscosity", &d);
    let off = |s: &mut TwoFluid| {
        s.settings.pair.dispersion = TurbulentDispersion::Burns { prandtl: 0.7 };
        s.settings.dispersed_turbulent = false;
    };
    let d = drive(&ctx, &s, column_mesh, &off, 20, 0.02, &[1, 10], |_, _, _| {});
    check_run("turbulent column, Burns with a laminar dispersed phase", &d);
}

/// Sato's bubble-induced viscosity in a laminar column (the case may set it without a turbulence model: the CPU adds it to the liquid's viscosity all
/// the same), with a dispersion model and the eddy viscosity of the dispersed phase set, which a laminar case has nothing to give (the CPU's
/// dispersion needs the turbulence): 15 steps against the CPU's, and the viscosity moves the CPU's own result.
#[test]
fn sato_s_viscosity_in_a_laminar_column_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = setup_with_gravity(air(0.0, false), json!([sparger(), side_walls(), outlet_top()]), [0.0, -9.80665, 0.0], "laminar");
    let on = |s: &mut TwoFluid| {
        s.settings.bit = 0.6;
        s.settings.pair.dispersion = TurbulentDispersion::Burns { prandtl: 0.9 };
        s.settings.dispersed_turbulent = true;
    };
    let d = drive(&ctx, &s, column_mesh, &on, 15, 0.02, &[1, 5], |_, _, _| {});
    assert!(d.host.solver.turbulence.is_none() && d.gpu.turb.is_none());
    check_run("laminar column with Sato's viscosity", &d);
    let off = effect_of(&s, 15, 0.02, &on, &|s| {
        on(s);
        s.settings.bit = 0.0
    });
    show("a laminar column without Sato's viscosity, the CPU's own result", &off);
    let (alpha, uc) = (off.iter().find(|(k, _)| *k == "alpha").unwrap().1, off.iter().find(|(k, _)| *k == "uc").unwrap().1);
    assert!(alpha > 1e-6 && uc > 1e-6, "Sato's viscosity moves the laminar column's volume fraction by {alpha:e} and the liquid's velocity by {uc:e}");
}

/// The lift force and Antal's wall lubrication with the turbulence (work packages E3 and E4 together: the case's automatic interaction models, Tomiyama's
/// lift, Antal's lubrication, Burns' dispersion and Sato's viscosity): 30 steps against the CPU's.
#[test]
fn the_lift_force_and_wall_lubrication_with_the_turbulence_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = turbulent_column(true);
    let d = drive(&ctx, &s, column_mesh, &|_| {}, 30, 0.02, &[1, 5, 15], |_, _, _| {});
    let pr = d.host.solver.settings.pair;
    assert!(!matches!(pr.lift, fluidcraft_case::eulerian::LiftModel::None) && matches!(pr.lubrication, fluidcraft_case::eulerian::WallLubrication::Antal { .. }), "{pr:?}");
    check_run("turbulent column with the lift force and the wall lubrication", &d);
}

/// A distorted three-dimensional box (the faces are not normal to the lines from the cell centres: the velocity's boundary values at the outlet and
/// the gradients of the velocity the turbulence takes depend on how the update treats the faces), k-omega SST, a sparger, a pressure outlet at the top,
/// walls and a symmetry side, under a tilted gravity: 12 steps against the CPU's.
#[test]
fn a_distorted_box_with_turbulence_agrees_with_the_cpu_in_three_dimensions() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = setup_with_gravity(
        air(0.03, false),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.3, "velocity": [0.01, 0.06, 0.02]}]}},
               outlet_top(),
               {"name": "Side", "surfaces": ["left"], "type": "symmetry"},
               {"name": "Walls", "surfaces": ["right", "front", "back"], "type": "wall"}]),
        [0.4, -9.7, 0.6],
        "k_omega_sst",
    );
    fn mesh() -> fluidcraft_mesh::PolyMesh {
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
    let d = drive(&ctx, &s, mesh, &|_| {}, 12, 0.01, &[1, 4], |_, _, _| {});
    for (k, e) in &d.checks {
        check_limits(&format!("distorted box, step {k}"), e);
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let umax: Vec<f64> = (0..3).map(|i| d.cpu.solver.ud[i].cells.iter().fold(0.0f64, |m, x| m.max(x.abs()))).collect();
    let nut_max = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    println!("the distorted box: largest |u_d| components {umax:?}, largest eddy viscosity {nut_max:.3e}");
    assert!(umax.iter().all(|&u| u > 1e-6) && nut_max > 1e-7, "{umax:?} {nut_max:e}");
    let (ed, ec) = d.gpu.imbalance().unwrap();
    let l = d.gpu.ledger;
    assert!(ed.abs() < 1e-12 * l.dispersed_in.max(l.dispersed0) && ec.abs() < 1e-12 * l.continuous0, "{ed:e} {ec:e}");
}

// ---- 4. the state --------------------------------------------------------------------------------------------------------------------------

/// The state with its turbulence goes back to the host (k, omega, the eddy viscosity, the wall state and the bubble-induced viscosity) and the
/// CPU goes on from it with the same result as the device's next steps; a CPU state with turbulence is loaded onto the device and the next step is
/// the same on both.
#[test]
fn a_state_with_turbulence_goes_back_to_the_host_and_the_cpu_goes_on_from_it() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = turbulent_column(false);
    let (mut a, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
    let mut g = gpu_for(&ctx, &a.solver);
    for _ in 0..8 {
        g.step(0.01).unwrap();
    }
    g.to_host(&mut a.solver).unwrap();
    assert!((a.solver.time - 0.08).abs() < 1e-15, "{}", a.solver.time);
    let nut = a.solver.turbulence.as_ref().unwrap().nut().to_vec();
    assert!(largest(&[&nut]) > 1e-7, "the turbulence came back: {:e}", largest(&[&nut]));
    assert!(a.solver.nu_bit.iter().any(|x| *x > 0.0));
    // the host goes on from the device's state, and so does the device
    for _ in 0..4 {
        cpu_step(&mut a.solver, 0.01).unwrap();
        g.step(0.01).unwrap();
    }
    let (mut b, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
    g.to_host(&mut b.solver).unwrap();
    let e = state_errors(&b.solver, &a.solver);
    show("after the host went on from the device's state", &e);
    check_limits("after the host went on", &e);
    // load the host's state back on the device: the next step is the same on both
    g.load(&a.solver).unwrap();
    let (sc, sg) = (cpu_step(&mut a.solver, 0.01).unwrap(), g.step(0.01).unwrap());
    g.to_host(&mut b.solver).unwrap();
    let e = state_errors(&b.solver, &a.solver);
    show("after a state was loaded", &e);
    check_limits("after a state was loaded", &e);
    assert_eq!(sc.substeps, sg.substeps);
    // the turbulence's wall state came back too: the host's walls have the device's viscosity of the momentum flux
    let ni = b.solver.m.n_internal();
    let mu = b.solver.settings.pair.mu_c / b.solver.settings.pair.rho_c;
    let (tb, ta) = (b.solver.turbulence.as_ref().unwrap(), a.solver.turbulence.as_ref().unwrap());
    let nb = b.solver.m.mesh.n_faces() - ni;
    let (wb, wa): (Vec<f64>, Vec<f64>) = (0..nb).map(|i| (tb.wall_nu(i, mu), ta.wall_nu(i, mu))).unzip();
    let e_w = rel(&wb, &wa);
    println!("the wall state's viscosity after the round trip: {e_w:.1e} of the host's");
    assert!(e_w < 1e-6, "{e_w:e}");
}

// ---- 5. the cost and the limits ----------------------------------------------------------------------------------------------------------------

/// No kernel of the solver binds more than `MAX_BOUND_ARRAYS` arrays with the turbulence, the dispersion and the wall viscosity in.
#[test]
fn no_kernel_binds_more_arrays_than_the_limit_with_turbulence() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&turbulent_column(true), "Column", column_mesh()).unwrap();
    let mut g = gpu_for(&ctx, &run.solver);
    g.step(0.01).unwrap();
    g.step(0.01).unwrap();
    let (n, name) = widest_kernel();
    println!("the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
    assert!(n > 0 && n <= MAX_BOUND_ARRAYS, "{name}: {n}");
}

/// What a turbulent step costs the host beyond a laminar one: the turbulence's own solve (one submission and one read-back), nothing else. The
/// statistics of the end of the step and the control block's read-back ride on the turbulence's linear solves, and `max_dt` costs no read-back
/// after a step.
#[test]
fn a_turbulent_step_costs_the_turbulence_solves_own_submissions_and_nothing_else() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let per_step = |s: &Setup, steps: usize| {
        let (run, _) = eulerian_run(s, "Column", column_mesh()).unwrap();
        // the production controls of the turbulence's solves (a tenth of the initial residual), not the tight ones of the comparisons
        let mut g = gpu_with(&ctx, &run.solver, GpuTwoFluidOptions::default()).unwrap();
        for _ in 0..3 {
            g.step(0.01).unwrap();
        }
        let before = gpu::stats();
        for _ in 0..steps {
            g.step(0.01).unwrap();
        }
        let d = gpu::stats().since(before);
        // the time step control after a step: no read-back of its own
        let before = gpu::stats();
        g.max_dt().unwrap();
        let m = gpu::stats().since(before);
        assert_eq!(m.readbacks, 0, "max_dt after a step reads nothing back");
        (d, g)
    };
    let steps = 5;
    let (turbulent, g) = per_step(&turbulent_column(false), steps);
    let mut laminar_case = turbulent_column(false);
    laminar_case.physics.0[0].turbulence = fluidcraft_case::setup::Turbulence::Laminar;
    let (laminar, _) = per_step(&laminar_case, steps);
    let per = |x: u64| x as f64 / steps as f64;
    println!(
        "per step: laminar {:.1} submissions, {:.1} read-backs, {:.0} dispatches; turbulent {:.1} submissions, {:.1} read-backs, {:.0} dispatches, {:.1} writes (the turbulence solves took {:?} iterations)",
        per(laminar.submits),
        per(laminar.readbacks),
        per(laminar.dispatches),
        per(turbulent.submits),
        per(turbulent.readbacks),
        per(turbulent.dispatches),
        per(turbulent.writes),
        g.turb.as_ref().unwrap().solves.iter().map(|s| s.map(|i| i.iterations)).collect::<Vec<_>>()
    );
    // the extra: the k and omega solves run side by side in one submission, with the assembly of both matrices before them and the floors and
    // the eddy viscosity after them, and the statistics of the end of the step ride on their read-back: the turbulence adds that one
    // submission and that one wait to a step and nothing else
    let extra_reads = per(turbulent.readbacks) - per(laminar.readbacks);
    let extra_submits = per(turbulent.submits) - per(laminar.submits);
    let mut g = g;
    let before = gpu::stats();
    g.update_turbulence(0.01).unwrap();
    let alone = gpu::stats().since(before);
    println!(
        "the turbulence update alone: {} submissions, {} read-backs, {} dispatches; a turbulent step has {extra_submits:.1} submissions and {extra_reads:.1} read-backs more than a laminar one",
        alone.submits, alone.readbacks, alone.dispatches
    );
    assert_eq!((alone.submits, alone.readbacks), (1, 1), "the k and omega solves of the update take one submission and one wait when their first block is enough");
    assert!(
        (extra_reads - 1.0).abs() < 1e-9 && (extra_submits - 1.0).abs() < 1e-9,
        "a turbulent step costs {extra_submits} submissions and {extra_reads} read-backs more than a laminar one, not one of each"
    );
}

/// The device solver refuses the turbulence models it does not have by the name the CPU gives them (the k-epsilon family and Wilcox's k-omega),
/// before it builds anything, and what it does have (k-omega SST with its dispersion and bubble-induced viscosity) is accepted.
#[test]
fn the_device_refuses_the_other_turbulence_models_by_name() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for model in ["standard_k_epsilon", "realizable_k_epsilon", "rng_k_epsilon", "k_omega"] {
        let s = setup_with_gravity(air(0.0, false), json!([sparger(), side_walls(), outlet_top()]), [0.0, -9.80665, 0.0], model);
        let (run, _) = eulerian_run(&s, "Column", column_mesh()).unwrap();
        let e = gpu_with(&ctx, &run.solver, GpuTwoFluidOptions::default()).err().unwrap_or_else(|| panic!("{model} is refused"));
        println!("{model}: {e}");
        assert!(e.contains("the turbulence model") && e.contains("k-ω SST") && e.contains("CPU"), "{model}: {e}");
    }
    let (run, _) = eulerian_run(&turbulent_column(true), "Column", column_mesh()).unwrap();
    assert!(run.solver.gpu_blockers().is_empty());
    gpu_with(&ctx, &run.solver, GpuTwoFluidOptions::default()).map(|_| ()).expect("k-omega SST with its models is on the device");
    // what is not on the device by any case: a device built for one turbulence setting does not take a state with another
    let (laminar_run, _) = {
        let mut laminar = turbulent_column(true);
        laminar.physics.0[0].turbulence = fluidcraft_case::setup::Turbulence::Laminar;
        eulerian_run(&laminar, "Column", column_mesh()).unwrap()
    };
    let mut g = gpu_with(&ctx, &run.solver, GpuTwoFluidOptions::default()).unwrap();
    let e = g.load(&laminar_run.solver).expect_err("a state without the turbulence is refused");
    println!("{e}");
    assert!(e.contains("differs") || e.contains("turbulence"), "{e}");
}
