// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian two-fluid solver on the device with the lateral forces and the time-step control (`GpuTwoFluid`, work package E3: the lift
//! force with its three models, Antal's wall lubrication, `max_dt` and `courant`) against the CPU's (`TwoFluid::step`), in 64-bit numbers,
//! at the levels of the design's agreement strategy:
//!
//! * the lift coefficient (`k_eu_liftsweep`): none, a constant and Tomiyama's model over bubble sizes, liquids and slip speeds from 0 to
//!   100 m/s against `Pair::lift_coefficient`, to 1e-12;
//! * the stages from one common state, a swirling flow between no-slip walls (and in a box without walls, and in a distorted three-dimensional
//!   box under a tilted gravity): the forces, the momentum operators, H, the elimination and the pressure matrix (every array to 1e-12 of its
//!   largest entry, against a reference formed in this file from the CPU's formulas) and one `correct` (fluxes 1e-10, pressure and velocities
//!   1e-9);
//! * the runs on the CPU's time steps: the bubble column of `eulerian_drift_flux.rs` with and without the lateral forces (the hold-up and its
//!   profile to 1e-8, the fields to 1e-9 at steps 1, 5 and the last, every field of the case's list and the force on the walls), and a
//!   distorted box under a tilted gravity with a constant lift coefficient and with Tomiyama's;
//! * the time-step control: `max_dt` and `courant` of the device equal the CPU's on a state at rest with an inlet, a developed column and a
//!   state with large fluxes on the empty faces, and cost no read-back between steps.
//!
//! Skipped (with a message) where there is no adapter or no 64-bit floats in shaders; on a machine without a GPU run them on a software
//! Vulkan device: `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test -p fluidcraft-fv --features gpu
//! --test gpu_eulerian_forces -- --test-threads=1`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::{LiftModel, Pair, WallLubrication};
use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::{Ledger, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{self, widest_kernel, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS};
use fluidcraft_fv::grad;
use fluidcraft_fv::{Bc, ScalarField, V3};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{cross, dot, norm, scale, sub};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Instant;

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

/// Water at rest under gravity with the Eulerian model `eulerian` and the boundaries `boundaries`.
fn setup(eulerian: Value, boundaries: Value) -> Setup {
    setup_with_gravity(eulerian, boundaries, [0.0, -9.80665, 0.0])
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

fn pair_of(s: &Setup) -> Pair {
    let phys = s.physics.by_name("Water").unwrap();
    let mut e = phys.eulerian.clone().unwrap();
    e.refresh(s, phys);
    e.phases[0].pair(s, phys).unwrap()
}

/// The bubble column of `eulerian_drift_flux.rs` (8 x 32 cells, 0.08 m x 0.32 m): air through the whole floor at `jg` m/s, no-slip side walls, a
/// degassing top, bubbles of 6 mm with the Ishii-Zuber drag law. With `lateral` the lift force and wall lubrication of the pair's own defaults
/// (Tomiyama's lift, which pushes bubbles of this size towards the middle, and Antal's lubrication), without them none.
fn drift_column(jg: f64, lateral: bool) -> Setup {
    let interaction =
        if lateral { json!({"drag": {"type": "ishii_zuber"}}) } else { json!({"drag": {"type": "ishii_zuber"}, "lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}) };
    setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.006, "interaction": interaction}]}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, jg, 0.0]}]}},
               {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
               {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
    )
}

fn drift_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 32, 0.08, 0.32)
}

/// The drag law's own one-dimensional balance of the hold-up at the superficial gas velocity `jg` (`fluidcraft_case::eulerian::column_holdup`).
fn column_holdup_of(pair: &Pair, jg: f64) -> f64 {
    fluidcraft_case::eulerian::column_holdup(pair, jg)
}

/// A closed box of water with bubbles of `diameter` (4 % to start with), the lift model `lift` and Antal's wall lubrication, `boundaries` on its
/// four sides ("left", "right", "bottom", "top") and, with `sticky`, bubbles that stick to the walls as the water does.
fn bubbles_in_a_box(diameter: f64, lift: Value, sticky: bool, boundaries: Value) -> Setup {
    let mut phases = json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": diameter, "initial": 0.04,
                                        "interaction": {"lift": lift, "wall_lubrication": {"type": "antal"}}}]});
    if sticky {
        phases["dispersed_at_walls"] = json!("no_slip");
    }
    setup(phases, boundaries)
}

fn four_walls() -> Value {
    json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}])
}

fn four_symmetry_planes() -> Value {
    json!([{"name": "Planes", "surfaces": ["left", "right", "bottom", "top"], "type": "symmetry"}])
}

/// The box of the stage tests: 8 x 24 = 192 cells (more than the 128 unknowns up to which a matrix is solved directly).
fn box_mesh() -> fluidcraft_mesh::PolyMesh {
    column(8, 24, 0.06, 0.18)
}

/// Bubbles in a distorted three-dimensional box under a tilted gravity (the lateral force of a swirl has all three components and no cell or face
/// is aligned with an axis), the lift model `lift`, the wall lubrication `lubrication` and no-slip walls on every side.
fn tilted_bubbles(lift: Value, lubrication: Value) -> Setup {
    setup_with_gravity(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.03,
                           "interaction": {"lift": lift, "wall_lubrication": lubrication}}],
               "dispersed_at_walls": "no_slip"}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top", "front", "back"], "type": "wall"}]),
        TILT,
    )
}

const TILT: [f64; 3] = [0.4, -9.7, 0.6];

fn antal() -> Value {
    json!({"type": "antal"})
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

/// A swirl in both velocities and a volume fraction that varies from cell to cell, in a box of the extents `ext` (the lift force needs a curl to
/// act on, the wall lubrication a slip along the walls): the continuous phase's velocity is `amplitude` times a smooth field (with a third
/// component in three dimensions), the dispersed phase's is that plus `slip`.
fn stir(s: &mut TwoFluid, ext: [f64; 3], three_d: bool, amplitude: f64, slip: V3) {
    let cc = s.m.mesh.cell_centres().to_vec();
    let pi = std::f64::consts::PI;
    for (c, x) in cc.iter().enumerate() {
        let (a, b, d) = (pi * x[0] / ext[0], pi * x[1] / ext[1], pi * x[2] / ext[2]);
        let w = if three_d { 0.5 * amplitude * (a + d).sin() * (b - d).cos() } else { 0.0 };
        let u = [amplitude * a.sin() * b.cos(), -amplitude * ext[1] / ext[0] * a.cos() * b.sin(), w];
        for (i, ui) in u.iter().enumerate() {
            s.uc[i].cells[c] = *ui;
            s.ud[i].cells[c] = ui + slip[i];
        }
        s.alpha[c] = 0.04 * (1.0 + 0.5 * (3.0 * a).sin() * b.cos());
    }
    for u in s.uc.iter_mut().chain(s.ud.iter_mut()) {
        u.update_boundary(&s.m, None);
    }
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

/// The fields of `a` (the device's, on the host) against `b` (the CPU's): alpha, both velocities, pressure, the three flux arrays and the
/// phases' mean fluxes of the volume fraction's transport.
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
    ]
}

fn show(label: &str, e: &[(&str, f64)]) {
    let items: Vec<String> = e.iter().map(|(n, v)| format!("{n} {v:.1e}")).collect();
    println!("{label}: {}", items.join(", "));
}

fn worst(e: &[(&str, f64)]) -> f64 {
    e.iter().fold(0.0, |m, (_, v)| m.max(*v))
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
    ];
    let w = e.iter().fold(0.0f64, |m, (_, v)| m.max(*v));
    for (k, v) in e {
        assert!(v <= tol, "ledger entry {k}: {v:e} of the CPU's (a {a:?}, b {b:?})");
    }
    w
}

/// Every field of the case's list (`FieldSource::names`) of `a` (the device's state on the host) against `b`'s (the CPU's), each to `tol` of its
/// largest value, and the pressure force and moment on the no-slip walls to `tol` N and N m (plus `tol` of their size); returns the worst
/// difference and how many fields were compared.
fn fields_agree(a: &EulerianRun, b: &EulerianRun, tol: f64) -> (f64, usize) {
    let (na, nb) = (a.names(0), b.names(0));
    assert_eq!(na.iter().map(|f| f.name.clone()).collect::<Vec<_>>(), nb.iter().map(|f| f.name.clone()).collect::<Vec<_>>(), "the fields the case lists");
    let mut w = 0.0f64;
    let mut line = Vec::new();
    for info in &nb {
        let va = a.cell_values(0, &info.name).unwrap_or_else(|| panic!("the device's state has no values for {}", info.name));
        let vb = b.cell_values(0, &info.name).unwrap_or_else(|| panic!("the CPU's state has no values for {}", info.name));
        let e = rel(&va, &vb);
        assert!(vb.iter().all(|x| x.is_finite()), "{}: not finite", info.name);
        line.push(format!("{} {e:.1e}", info.name));
        assert!(e < tol, "{}: {e:e}", info.name);
        w = w.max(e);
    }
    println!("fields: {}", line.join(", "));
    let ((fa, ma), (fb, mb)) = (a.wall_force(&[], [0.0; 3]), b.wall_force(&[], [0.0; 3]));
    let (ef, em) = (norm(sub(fa, fb)), norm(sub(ma, mb)));
    println!("pressure force on the walls {fb:?} N and moment {mb:?} N m: the device's differ by {ef:.1e} N and {em:.1e} N m");
    assert!(ef <= tol * (1.0 + norm(fb)) && em <= tol * (1.0 + norm(mb)), "the force on the walls: {ef:e} N, {em:e} N m");
    (w.max(ef).max(em), nb.len())
}

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

// ---- 1. the lift coefficient --------------------------------------------------------------------------------------------------------------

/// The lift models on the device (the kernel of the correctors, alone) against `Pair::lift_coefficient`: none, constants of both signs, and
/// Tomiyama's over bubble sizes from 0.2 to 20 mm (Eo_d below 4, where the Reynolds number counts, between 4 and 10.7, where the polynomial
/// of the Eotvos number does, and above, where it is held), three viscosities and three surface tensions, with slip speeds from 0 and 1e-12
/// to 100 m/s (Reynolds numbers from 0 to 1e7): to 1e-12 relative.
#[test]
fn the_three_lift_models_on_the_device_match_the_host() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&drift_column(0.01, true), "Column", column(2, 4, 0.02, 0.04)).unwrap();
    let g = gpu_for(&ctx, &run.solver);
    let base = run.solver.settings.pair;
    let speeds = [0.0, 1e-12, 1e-9, 1e-7, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2, 0.3, 1.0, 3.0, 10.0, 100.0];
    let mut pairs = Vec::new();
    for coefficient in [-0.5, 0.0, 0.1, 1.0] {
        pairs.push(Pair { lift: LiftModel::Constant { coefficient }, ..base });
    }
    pairs.push(Pair { lift: LiftModel::None, ..base });
    for diameter in [2e-4, 5e-4, 1e-3, 2e-3, 3e-3, 4e-3, 4.5e-3, 4.8e-3, 5e-3, 5.8e-3, 6e-3, 8e-3, 1.2e-2, 2e-2] {
        for mu_c in [1e-3, 1e-4, 1e-2, 0.5] {
            for surface_tension in [0.072, 0.03, 0.2] {
                pairs.push(Pair { lift: LiftModel::Tomiyama, diameter, mu_c, surface_tension, ..base });
            }
        }
    }
    // each of Tomiyama's branches is in play: below Eo_d = 4 limited by the Reynolds number and by the polynomial, between 4 and 10.7, and above
    let (mut by_re, mut by_poly, mut mid, mut held) = (0, 0, 0, 0);
    let (mut worst, mut count) = (0.0f64, 0);
    for pair in &pairs {
        let got = g.lift_sweep(pair, &speeds).unwrap();
        for (i, &ur) in speeds.iter().enumerate() {
            let want = pair.lift_coefficient(ur);
            let e = (got[i] - want).abs() / want.abs().max(1e-300);
            assert!(
                e < 1e-12 || got[i] == want,
                "{:?} d {} mu {} sigma {}: |u_r| {ur}: device {} host {want} ({e:e})",
                pair.lift,
                pair.diameter,
                pair.mu_c,
                pair.surface_tension,
                got[i]
            );
            worst = worst.max(if got[i] == want { 0.0 } else { e });
            count += 1;
            if matches!(pair.lift, LiftModel::Tomiyama) {
                let eod = pair.eotvos_horizontal();
                if eod >= 10.7 {
                    held += 1;
                } else if eod >= 4.0 {
                    mid += 1;
                } else if want < 0.288 * (0.121 * pair.reynolds(ur)).tanh() * (1.0 - 1e-9) {
                    by_poly += 1;
                } else {
                    by_re += 1;
                }
            }
        }
    }
    println!("{count} lift coefficients, the device's against the host's: worst relative difference {worst:e}; Tomiyama's branches: Reynolds number {by_re}, polynomial below 4 {by_poly}, between 4 and 10.7 {mid}, held above 10.7 {held}");
    assert!(by_re > 100 && by_poly > 20 && mid > 100 && held > 100, "{by_re} {by_poly} {mid} {held}");
    // the model's sign: bubbles of 3 mm are pushed towards the wall, those of 8 mm away from it
    let small = Pair { lift: LiftModel::Tomiyama, diameter: 3e-3, ..base };
    let large = Pair { lift: LiftModel::Tomiyama, diameter: 8e-3, ..base };
    assert!(g.lift_sweep(&small, &[0.2]).unwrap()[0] > 0.2 && g.lift_sweep(&large, &[0.2]).unwrap()[0] < -0.05);
}

// ---- 2. the stages ------------------------------------------------------------------------------------------------------------------------

/// The explicit forces per unit mass of every cell (the continuous phase's, the dispersed phase's), formed on the host as the first loop of
/// `TwoFluid::correct` does: the convective parts of the virtual mass and, with `lateral`, the lift force and Antal's wall lubrication.
fn reference_forces(s: &TwoFluid, lateral: bool) -> (Vec<V3>, Vec<V3>) {
    let m = &s.m;
    let n = m.mesh.n_cells();
    let pr = s.settings.pair;
    let (rc, rd) = (pr.rho_c, pr.rho_d);
    let guc: Vec<Vec<V3>> = (0..3).map(|i| grad::least_squares(m, &s.uc[i])).collect();
    let gud: Vec<Vec<V3>> = (0..3).map(|i| grad::least_squares(m, &s.ud[i])).collect();
    let (mut fc, mut fd) = (vec![[0.0; 3]; n], vec![[0.0; 3]; n]);
    for c in 0..n {
        let (u_c, u_d) = ([s.uc[0].cells[c], s.uc[1].cells[c], s.uc[2].cells[c]], [s.ud[0].cells[c], s.ud[1].cells[c], s.ud[2].cells[c]]);
        let ur = sub(u_d, u_c);
        let a = s.alpha[c];
        let ac = (1.0 - a).max(1e-6);
        let (mut f_c, mut f_d) = ([0.0; 3], [0.0; 3]);
        if pr.virtual_mass > 0.0 {
            let conv = |u: V3, gr: &Vec<Vec<V3>>| [0, 1, 2].map(|i| dot(u, gr[i][c]));
            let (cvd, cvc) = (pr.virtual_mass * rc / rd, pr.virtual_mass * a / ac);
            f_d = [0, 1, 2].map(|i| f_d[i] + conv(u_c, &guc)[i] * cvd);
            f_c = [0, 1, 2].map(|i| f_c[i] + conv(u_d, &gud)[i] * cvc);
        }
        if lateral {
            let cl = pr.lift_coefficient(dot(ur, ur).sqrt());
            if cl != 0.0 {
                let gu = |i: usize, j: usize| guc[i][c][j];
                let w = [gu(2, 1) - gu(1, 2), gu(0, 2) - gu(2, 0), gu(1, 0) - gu(0, 1)];
                let lift = cross(ur, w);
                f_d = [0, 1, 2].map(|i| f_d[i] + lift[i] * (-cl * rc / rd));
                f_c = [0, 1, 2].map(|i| f_c[i] + lift[i] * (cl * a / ac));
            }
            if let WallLubrication::Antal { c1, c2 } = pr.lubrication {
                let (y, nw) = (s.wall_y[c], s.wall_n[c]);
                let strength = (c1 + c2 * pr.diameter / y.max(1e-300)).max(0.0);
                if strength > 0.0 && y.is_finite() {
                    let par = sub(ur, scale(nw, dot(ur, nw)));
                    let fw = scale(nw, dot(par, par) / pr.diameter * strength);
                    f_d = [0, 1, 2].map(|i| f_d[i] + fw[i] * (rc / rd));
                    f_c = [0, 1, 2].map(|i| f_c[i] + fw[i] * (-a / ac));
                }
            }
        }
        fc[c] = f_c;
        fd[c] = f_d;
    }
    (fc, fd)
}

/// The assembly of one corrector, formed on the host from the CPU's own formulas (the drag, virtual mass and explicit forces of the cells, the
/// face diffusivities, the momentum operators with their boundary shares, H, the partial elimination of drag, the predicted fluxes, the pressure
/// matrix with its source and the pin of the level, in a closed box), with the velocities as the old ones: the arrays the device keeps, by name.
/// With `lateral` false the lift force and the wall lubrication are left out (to see what they change).
fn reference_assembly(s: &TwoFluid, dt: f64, lateral: bool) -> HashMap<&'static str, Vec<f64>> {
    let m = &s.m;
    let (n, nf, ni) = (m.mesh.n_cells(), m.mesh.n_faces(), m.mesh.n_internal_faces());
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let vol = m.mesh.cell_volumes();
    let pr = s.settings.pair;
    let (rc, rd) = (pr.rho_c, pr.rho_d);
    let g = s.settings.gravity;
    let ac: Vec<f64> = s.alpha.iter().map(|a| (1.0 - a).max(1e-6)).collect();
    let ad: Vec<f64> = s.alpha.iter().map(|a| a.max(1e-6)).collect();
    let uc_at = |c: usize| [s.uc[0].cells[c], s.uc[1].cells[c], s.uc[2].cells[c]];
    let ud_at = |c: usize| [s.ud[0].cells[c], s.ud[1].cells[c], s.ud[2].cells[c]];
    let (mut bc, mut bd, mut cvc, mut cvd, mut nu_c, mut nu_d, mut nu_bit, mut kdv) =
        (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    let (fc, fdx) = reference_forces(s, lateral);
    for c in 0..n {
        let (u_c, u_d) = (uc_at(c), ud_at(c));
        let ur = [u_d[0] - u_c[0], u_d[1] - u_c[1], u_d[2] - u_c[2]];
        let urm = dot(ur, ur).sqrt();
        let a = s.alpha[c];
        let kd = pr.drag_per_fraction(a, urm);
        kdv[c] = kd;
        bd[c] = kd / rd;
        bc[c] = kd * a / ac[c] / rc;
        // the added mass, no more than the liquid there is
        let vm = pr.virtual_mass.min(ac[c] / a.max(1e-300));
        cvd[c] = vm * rc / rd;
        cvc[c] = vm * a / ac[c];
        nu_bit[c] = s.settings.bit * a * pr.diameter * urm;
        nu_c[c] = pr.mu_c / rc + nu_bit[c];
        nu_d[c] = pr.mu_d / rd;
    }
    // the face diffusivities
    let (mut gam_c, mut gam_d) = (vec![0.0; nf], vec![0.0; nf]);
    let face_alpha = |f: usize| if f < ni { m.weight[f] * s.alpha[own[f]] + (1.0 - m.weight[f]) * s.alpha[nb[f]] } else { s.alpha[own[f]] };
    for f in 0..nf {
        let a = face_alpha(f);
        let p = own[f];
        if f < ni {
            let (w, q) = (m.weight[f], nb[f]);
            gam_c[f] = (1.0 - a) * (w * nu_c[p] + (1.0 - w) * nu_c[q]);
            gam_d[f] = a * (w * nu_d[p] + (1.0 - w) * nu_d[q]);
        } else {
            gam_c[f] = (1.0 - a) * nu_c[p];
            gam_d[f] = a * nu_d[p];
        }
    }
    let coef: Vec<f64> = (0..nf).map(|f| dot(sf[f], sf[f]) / dot(m.delta[f], sf[f])).collect();
    // a phase's operator: e, upper, lower and the boundary sources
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
            // (on a slip plane the velocity along the normal has a value)
            let d = if u.iter().any(|c| c.bcs[m.face_patch[b]] == Bc::Fixed) { gamma[f] * coef[f] } else { 0.0 };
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
    let (e_c, up_c, lo_c, h_c) = operator(&s.gc, &gam_c, &cvc, &ac, &s.uc);
    let (e_d, up_d, lo_d, h_d) = operator(&s.gd, &gam_d, &cvd, &ad, &s.ud);
    // the partial elimination of drag: the velocities where the pressure carries the mixture, and what the net force on it does to them
    let mut hbya = vec![0.0; 6 * n];
    let mut d4 = vec![0.0; 4 * n];
    for c in 0..n {
        let v = vol[c];
        let b_c = v * (bc[c] + cvc[c] / dt);
        let b_d = v * (bd[c] + cvd[c] / dt);
        let (a_c, a_d) = (e_c[c] + b_c, e_d[c] + b_d);
        let det = b_c * e_d[c] + e_c[c] * b_d + e_c[c] * e_d[c];
        let (d_c, d_d) = (v * (a_d / rc + b_c / rd) / det, v * (a_c / rd + b_d / rc) / det);
        // the buoyancy (1 - rho_c / rho_d) g of the dispersed phase through the elimination, less what the pressure gradient that carries the
        // weight of the mixture beyond the continuous phase's does
        let a = s.alpha[c];
        let weight = a * (rd - rc);
        let s_c = v * b_c / det * (1.0 - rc / rd) - d_c * weight;
        let s_d = v * a_c / det * (1.0 - rc / rd) - d_d * weight;
        for i in 0..3 {
            let (oc, od) = (s.uc[i].cells[c], s.ud[i].cells[c]);
            let hc = h_c[i][c] + v * ((1.0 + cvc[c]) * oc / dt - cvc[c] * od / dt + fc[c][i]);
            let hd = h_d[i][c] + v * ((1.0 + cvd[c]) * od / dt - cvd[c] * oc / dt + fdx[c][i]);
            hbya[i * n + c] = (a_d * hc + b_c * hd) / det + s_c * g[i];
            hbya[(3 + i) * n + c] = (a_c * hd + b_d * hc) / det + s_d * g[i];
        }
        d4[c] = d_c;
        d4[n + c] = d_d;
        d4[2 * n + c] = (1.0 - a) * d_c + a * d_d;
        d4[3 * n + c] = weight;
    }
    // the predicted fluxes and the pressure equation
    let lerp = |w: f64, a: f64, b: f64| w * a + (1.0 - w) * b;
    let (mut star_c, mut star_d, mut phat) = (vec![0.0; nf], vec![0.0; nf], vec![0.0; nf]);
    let (mut diag, mut upper, mut lower, mut source) = (vec![0.0; n], vec![0.0; ni], vec![0.0; ni], vec![0.0; n]);
    for f in 0..ni {
        let (p, q, w) = (own[f], nb[f], m.weight[f]);
        // the volume and the slip through the face, each between what the two cells have of it
        let through = |k: usize| {
            let (c, d) = (dot([0, 1, 2].map(|i| hbya[i * n + k]), sf[f]), dot([0, 1, 2].map(|i| hbya[(3 + i) * n + k]), sf[f]));
            [(1.0 - s.alpha[k]) * c + s.alpha[k] * d, d - c]
        };
        let [volume, slip] = [0, 1].map(|i| lerp(w, through(p)[i], through(q)[i]));
        let (d, d_slip) = (lerp(w, d4[2 * n + p], d4[2 * n + q]), lerp(w, d4[n + p] - d4[p], d4[n + q] - d4[q]));
        let carried = lerp(w, d4[3 * n + p], d4[3 * n + q]) * dot(g, m.delta[f]);
        let af = face_alpha(f);
        star_c[f] = volume - af * slip + (d - af * d_slip) * coef[f] * carried;
        star_d[f] = volume + (1.0 - af) * slip + (d + (1.0 - af) * d_slip) * coef[f] * carried;
        let gamma = d * coef[f];
        let phi = volume + gamma * carried;
        phat[f] = phi;
        diag[p] += gamma;
        diag[q] += gamma;
        upper[f] -= gamma;
        lower[f] -= gamma;
        source[p] -= phi;
        source[q] += phi;
    }
    // (the boundary faces of the closed box carry nothing: the fixed fluxes are zero)
    let d0 = diag[0];
    diag[0] += d0;
    source[0] += d0 * s.p.cells[0];
    let mut out: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let planes = |v: &[&[f64]]| v.iter().flat_map(|x| x.iter().copied()).collect::<Vec<f64>>();
    out.insert("pair8", planes(&[&bd, &bc, &cvd, &cvc, &nu_c, &nu_d, &nu_bit, &kdv]));
    out.insert("e2", planes(&[&e_c, &e_d]));
    out.insert("upper_c", up_c);
    out.insert("lower_c", lo_c);
    out.insert("upper_d", up_d);
    out.insert("lower_d", lo_d);
    out.insert("h6", h_c.iter().chain(h_d.iter()).flat_map(|x| x.iter().copied()).collect());
    let mut f6 = Vec::with_capacity(6 * n);
    for f in [&fc, &fdx] {
        for i in 0..3 {
            f6.extend(f.iter().map(|v| v[i]));
        }
    }
    out.insert("f6", f6);
    out.insert("hbya6", hbya);
    out.insert("d4", d4);
    out.insert("star_c", star_c);
    out.insert("star_d", star_d);
    out.insert("phi", phat);
    out.insert("diag", diag);
    out.insert("upper", upper);
    out.insert("lower", lower);
    out.insert("source", source);
    out
}

/// One `correct` from the state of `run` on both sides, the velocities as the old ones: the corrected fluxes (1e-10), the pressure and the
/// velocities (1e-9), the pressure on the boundary faces; returns the worst error of each.
fn check_correction(ctx: &Arc<GpuContext>, name: &str, run: &mut EulerianRun, dt: f64) -> Vec<(&'static str, f64)> {
    let mut g = gpu_for(ctx, &run.solver);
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
    // a velocity against the phase's largest component
    let (gc_u, gd_u) = ([0, 1, 2].map(|i| get(&g.uc[i].cells)), [0, 1, 2].map(|i| get(&g.ud[i].cells)));
    let (hc_u, hd_u) = (cat(&run.solver.uc), cat(&run.solver.ud));
    e.push(("uc", rel_to(&gc_u.concat(), &hc_u, largest(&[&hc_u]))));
    e.push(("ud", rel_to(&gd_u.concat(), &hd_u, largest(&[&hd_u]))));
    show(name, &e);
    println!("{name}: pressure iterations {} (host {}), residual {:e} (host {:e})", sg.pressure_iterations, st.pressure_iterations, sg.pressure_final, st.pressure_final);
    for (k, v) in &e {
        let tol = if k.starts_with("phi") || *k == "flux" { 1e-10 } else { 1e-9 };
        assert!(*v < tol, "{name}: {k}: {v:e}");
    }
    e
}

/// The state of a box after a stir and five CPU steps (the state the stage tests start from) and the step it would take next; `patch` changes the
/// pair's settings first (the virtual mass, the lift model, the lubrication).
fn stirred_box(case: &Setup, mesh: fluidcraft_mesh::PolyMesh, ext: [f64; 3], three_d: bool, slip: V3, patch: &dyn Fn(&mut Pair)) -> (EulerianRun, f64) {
    let (mut run, _) = eulerian_run(case, "Column", mesh).unwrap();
    patch(&mut run.solver.settings.pair);
    stir(&mut run.solver, ext, three_d, 0.08, slip);
    for _ in 0..5 {
        let dt = run.solver.max_dt().min(0.01);
        run.solver.step(dt).unwrap();
    }
    let dt = run.solver.max_dt().min(0.01);
    (run, dt)
}

/// The assembly of one corrector and one pressure correction from a swirling flow, for Tomiyama's lift with bubbles of 3 mm (the lift coefficient
/// at its limit and below it, bubbles stuck to the walls) and of 6 mm (the sign reversed), a constant coefficient with bubbles that slip along
/// the walls, the lift model with the lubrication in a box without a no-slip wall (the lubrication has nothing to act on), and a distorted
/// three-dimensional box under a tilted gravity: every array of the assembly to 1e-12 of its largest entry, the forces among them, against a
/// reference formed in this file from the CPU's formulas; the wall distance and normal the device keeps are the host's; and one correction.
#[test]
fn the_assembly_and_a_correction_with_the_lateral_forces_agree_with_the_cpus_formulas() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let ext2 = [0.06, 0.18, 0.01];
    let slip2 = [0.02, 0.2, 0.0];
    let gn = (TILT[0] * TILT[0] + TILT[1] * TILT[1] + TILT[2] * TILT[2]).sqrt();
    let slip3 = [-0.2 * TILT[0] / gn, -0.2 * TILT[1] / gn, -0.2 * TILT[2] / gn];
    type Case = (&'static str, Setup, fn() -> fluidcraft_mesh::PolyMesh, [f64; 3], bool, V3, bool);
    let cases: Vec<Case> = vec![
        ("Tomiyama, 3 mm, stuck to the walls", bubbles_in_a_box(0.003, json!({"type": "tomiyama"}), true, four_walls()), box_mesh, ext2, false, slip2, true),
        ("Tomiyama, 6 mm, slipping", bubbles_in_a_box(0.006, json!({"type": "tomiyama"}), false, four_walls()), box_mesh, ext2, false, slip2, true),
        ("constant 0.5, slipping", bubbles_in_a_box(0.003, json!({"type": "constant", "coefficient": 0.5}), false, four_walls()), box_mesh, ext2, false, slip2, true),
        ("Tomiyama, no no-slip wall", bubbles_in_a_box(0.003, json!({"type": "tomiyama"}), false, four_symmetry_planes()), box_mesh, ext2, false, slip2, false),
        (
            "constant 0.4, tilted three-dimensional box",
            tilted_bubbles(json!({"type": "constant", "coefficient": 0.4}), antal()),
            tilted_mesh,
            [0.04, 0.05, 0.08],
            true,
            slip3,
            true,
        ),
        ("Tomiyama, tilted three-dimensional box", tilted_bubbles(json!({"type": "tomiyama"}), antal()), tilted_mesh, [0.04, 0.05, 0.08], true, slip3, true),
    ];
    for (name, case, mesh, ext, three_d, slip, walls) in cases {
        let (mut run, dt) = stirred_box(&case, mesh(), ext, three_d, slip, &|_| {});
        let mut g = gpu_for(&ctx, &run.solver);
        g.assemble(dt).unwrap();
        let want = reference_assembly(&run.solver, dt, true);
        let want_off = reference_assembly(&run.solver, dt, false);
        let mut names: Vec<&&str> = want.keys().collect();
        names.sort();
        let mut line = Vec::new();
        let mut worst_entry = 0.0f64;
        for k in names {
            let got = g.internal(k).unwrap();
            assert!(want[*k].iter().any(|x| *x != 0.0), "{name}: {k} is all zeros in the reference: the case says nothing about it");
            let e = rel(&got, &want[*k]);
            line.push(format!("{k} {e:.1e}"));
            worst_entry = worst_entry.max(e);
            assert!(e < 1e-12, "{name}: {k}: {e:e}");
        }
        println!("{name}: {}", line.join(", "));
        // the lateral forces are in play: the forces and what follows from them are not the virtual mass's alone
        let (e_f, e_h) = (rel(&want["f6"], &want_off["f6"]), rel(&want["hbya6"], &want_off["hbya6"]));
        println!("{name}: the lateral forces change the forces by {e_f:.1e} and HbyA by {e_h:.1e} of their largest entries; the assembly agrees to {worst_entry:.1e}");
        assert!(e_f > 1e-3 && e_h > 1e-8, "{name}: the lateral forces change nothing here: {e_f:e} {e_h:e}");
        // what the device keeps for the wall lubrication is the host's wall distance and normal (0 where there is no no-slip wall)
        let w4 = g.internal("wall4").unwrap();
        let n = g.dev.n_cells();
        assert_eq!(w4.len(), 4 * n);
        for c in 0..n {
            let y = run.solver.wall_y[c];
            assert!(w4[c] == if y.is_finite() { y } else { 0.0 }, "{name}: wall distance of cell {c}");
            for k in 0..3 {
                assert!(w4[(1 + k) * n + c] == run.solver.wall_n[c][k], "{name}: wall normal {k} of cell {c}");
            }
        }
        assert_eq!(walls, run.solver.wall_y.iter().all(|y| y.is_finite()), "{name}: the case has no-slip walls or not");
        let e = check_correction(&ctx, name, &mut run, dt);
        assert!(worst(&e) < 1e-9);
    }
}

/// Every combination of the three explicit forces (the virtual mass on or off, the lift force none, constant or Tomiyama's, the wall lubrication none
/// or Antal's) from a swirl between no-slip walls: the kernel always binds the same arrays, whatever it reads of them (the gradients of the
/// velocities exist only for the forces that need them), so each of the twelve combinations is run on its own, the assembly against the reference
/// of this file to 1e-12 of each array's largest entry (the forces' all zeros where nothing is on) and one correction.
#[test]
fn every_combination_of_virtual_mass_lift_and_wall_lubrication_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let case = bubbles_in_a_box(0.003, json!({"type": "tomiyama"}), true, four_walls());
    let ext = [0.06, 0.18, 0.01];
    let mut count = 0;
    for virtual_mass in [0.0, 0.5] {
        for lift in [LiftModel::None, LiftModel::Constant { coefficient: -0.3 }, LiftModel::Tomiyama] {
            for lubrication in [WallLubrication::None, WallLubrication::Antal { c1: -0.01, c2: 0.05 }] {
                let name = format!("virtual mass {virtual_mass}, lift {}, lubrication {}", lift.id(), lubrication.id());
                let patch = move |p: &mut Pair| {
                    p.virtual_mass = virtual_mass;
                    p.lift = lift;
                    p.lubrication = lubrication;
                };
                let (mut run, dt) = stirred_box(&case, box_mesh(), ext, false, [0.02, 0.2, 0.0], &patch);
                let mut g = gpu_for(&ctx, &run.solver);
                g.assemble(dt).unwrap();
                let want = reference_assembly(&run.solver, dt, true);
                let mut worst_entry = 0.0f64;
                for (k, w) in &want {
                    // the explicit forces are all zeros when none of the three is on
                    let none_on = virtual_mass == 0.0 && matches!(lift, LiftModel::None) && matches!(lubrication, WallLubrication::None);
                    assert!(w.iter().any(|x| *x != 0.0) || (*k == "f6" && none_on), "{name}: {k} is all zeros in the reference");
                    let e = rel(&g.internal(k).unwrap(), w);
                    worst_entry = worst_entry.max(e);
                    assert!(e < 1e-12, "{name}: {k}: {e:e}");
                }
                let e = check_correction(&ctx, &name, &mut run, dt);
                println!("{name}: assembly {worst_entry:.1e}, correction {:.1e}", worst(&e));
                count += 1;
            }
        }
    }
    assert_eq!(count, 12);
}

// ---- 3. the runs --------------------------------------------------------------------------------------------------------------------------

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver, the time steps taken, the errors at the
/// steps asked for, the two solvers' statistics of each step and their time-step controls after it.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dts: Vec<f64>,
    checks: Vec<(usize, Vec<(&'static str, f64)>)>,
    stats: Vec<(StepStats, StepStats)>,
    control: Vec<(f64, f64)>,
}

/// `steps` steps of the case on both sides (after `init` has set the starting state of both) with the CPU's time steps (`max_dt` capped at
/// `cap`), comparing at the steps in `at` and the last. After each step the device's `max_dt` is read (it costs nothing: no submission and no
/// read-back) and kept with the CPU's.
fn drive(ctx: &Arc<GpuContext>, s: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, init: &dyn Fn(&mut TwoFluid), steps: usize, cap: f64, at: &[usize]) -> Drive {
    let (mut cpu, _) = eulerian_run(s, "Column", mesh()).unwrap();
    let (mut host, _) = eulerian_run(s, "Column", mesh()).unwrap();
    init(&mut cpu.solver);
    init(&mut host.solver);
    let mut gpu = gpu_for(ctx, &host.solver);
    let (mut dts, mut checks, mut stats, mut control) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for k in 1..=steps {
        let dt = cpu.solver.max_dt().min(cap);
        let sc = cpu.solver.step(dt).unwrap();
        let sg = gpu.step(dt).unwrap();
        let before = gpu::stats();
        let next = gpu.max_dt().unwrap();
        let cost = gpu::stats().since(before);
        assert!(cost.submits == 0 && cost.readbacks == 0 && cost.dispatches == 0, "the time-step control after step {k} costs {cost}");
        control.push((next, cpu.solver.max_dt()));
        dts.push(dt);
        stats.push((sg, sc));
        if at.contains(&k) || k == steps {
            gpu.to_host(&mut host.solver).unwrap();
            let e = state_errors(&host.solver, &cpu.solver);
            show(&format!("step {k} (dt {dt:.4} s, {} and {} sub-steps, {} pressure iterations on the device)", sg.substeps, sc.substeps, sg.pressure_iterations), &e);
            checks.push((k, e));
        }
    }
    Drive { cpu, host, gpu, dts, checks, stats, control }
}

/// What the runs have to agree on besides the fields: the count of sub-steps, the Courant number of each step (1e-8: the two solvers' states
/// differ by the solves' tolerance), the time-step control after each step, and the stability of the volume fraction.
fn check_statistics(d: &Drive) {
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
        assert!((g.courant - c.courant).abs() <= 1e-8 * c.courant.max(1e-12), "Courant number of step {}: {} against {}", k + 1, g.courant, c.courant);
        assert!((g.alpha_max - c.alpha_max).abs() <= 1e-8 && (g.alpha_min - c.alpha_min).abs() <= 1e-8, "the range of the fraction at step {}", k + 1);
        assert!(g.alpha_min >= 0.0 && g.alpha_max <= 1.0, "alpha between {} and {} at step {}", g.alpha_min, g.alpha_max, k + 1);
        // the mixture's continuity error is round-off on both sides, the pressure equation's residuals are the solver's
        assert!(g.continuity.is_finite() && g.continuity < 1e-9 && c.continuity < 1e-9, "continuity at step {}: {:e} against {:e}", k + 1, g.continuity, c.continuity);
        assert!(
            g.pressure_initial.is_finite() && g.pressure_final.is_finite() && g.pressure_final <= 1.1e-12 + 1e-6 * g.pressure_initial,
            "pressure residuals at step {}: {:?}",
            k + 1,
            g
        );
    }
    let (ci, cc) = (d.stats.iter().map(|(g, _)| g.continuity).fold(0.0f64, f64::max), d.stats.iter().map(|(_, c)| c.continuity).fold(0.0f64, f64::max));
    println!("the continuity error of the steps: at most {ci:.1e} on the device, {cc:.1e} on the host");
    assert!(d.stats.iter().any(|(g, _)| g.pressure_iterations > 0 && g.pressure_initial > 0.0), "the pressure solves did work");
    let mut e_dt = 0.0f64;
    for (k, (dev, cpu)) in d.control.iter().enumerate() {
        let e = (dev - cpu).abs() / cpu;
        e_dt = e_dt.max(e);
        assert!(e < 1e-8, "max_dt after step {}: device {dev} host {cpu} ({e:e})", k + 1);
    }
    println!("max_dt of the device after each of the {} steps is the CPU's to {e_dt:.1e}", d.control.len());
}

/// The mean volume fraction in each of 5 x 8 bins of the drift-flux column: fifths of the height from the floor times eighths of the width.
fn profile(run: &EulerianRun) -> Vec<f64> {
    let cc = run.solver.m.mesh.cell_centres();
    let mut bins = vec![(0.0, 0.0); 40];
    for (c, p) in cc.iter().enumerate() {
        let (r, k) = (((p[1] / 0.32 * 5.0) as usize).min(4), ((p[0] / 0.08 * 8.0) as usize).min(7));
        bins[r * 8 + k].0 += run.solver.alpha[c];
        bins[r * 8 + k].1 += 1.0;
    }
    bins.iter().map(|(a, n)| a / n).collect()
}

/// The hold-up of the device's state and of the CPU's, and their 5 x 8 profiles: equal to `tol`; returns the profile's difference.
fn check_holdup(d: &Drive, tol: f64) -> f64 {
    let (hc, hg) = (d.cpu.solver.holdup(), d.gpu.holdup().unwrap());
    let (pc, pg) = (profile(&d.cpu), profile(&d.host));
    let e = rel(&pg, &pc);
    println!("hold-up {hg:.8} on the device, {hc:.8} on the host ({:.1e}); the 5 x 8 profile agrees to {e:.1e} of its largest bin ({:.4})", (hg / hc - 1.0).abs(), largest(&[&pc]));
    assert!((hg / hc - 1.0).abs() < tol && e < tol, "hold-up {hg} {hc}, profile {e:e}");
    e
}

/// The mirror of `a_bubble_column_holds_up_what_zuber_and_findlay_with_ishiis_constants_say` for its first 100 steps (at most 20 ms each, 2 s or less
/// of the 6 s the CPU's test runs: the 12 % window is asserted by the next test, on the device alone), both superficial velocities: the lift force and
/// wall lubrication are Tomiyama's and Antal's, the bubbles of 6 mm are pushed away from the walls by the one and towards the middle by the other,
/// the lateral profile develops. The device's state agrees with the CPU's to 1e-9 at steps 1, 5 and 100, the hold-up and the 5 x 8 profile to
/// 1e-8, the ledger, every field of the case's list and the force on the walls with them; and the forces are in play (a CPU run without them is
/// far from this one).
#[test]
fn a_bubble_column_with_the_lift_force_and_wall_lubrication_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for jg in [0.01, 0.02] {
        let s = drift_column(jg, true);
        let pair = pair_of(&s);
        assert!(matches!(pair.lift, LiftModel::Tomiyama) && matches!(pair.lubrication, WallLubrication::Antal { .. }), "{pair:?}");
        let start = Instant::now();
        let d = drive(&ctx, &s, drift_mesh, &|_| {}, 100, 0.02, &[1, 5]);
        println!("j_g {jg} m/s: 100 steps on both sides took {:.0} s; t = {:.3} s", start.elapsed().as_secs_f64(), d.cpu.solver.time);
        for (k, e) in &d.checks {
            assert!(worst(e) < 1e-9, "j_g {jg}, step {k}: {e:?}");
        }
        check_statistics(&d);
        check_holdup(&d, 1e-8);
        let w = ledger_errors(&d.gpu.ledger, &d.cpu.solver.ledger, 1e-9);
        println!("ledger agrees to {w:.1e}");
        let (imbalance_d, imbalance_c) = d.gpu.imbalance().unwrap();
        let l = d.gpu.ledger;
        assert!(imbalance_d.abs() < 1e-12 * l.dispersed_in.max(1e-12) && imbalance_c.abs() < 1e-12 * l.continuous0, "what came in left or is held up: {imbalance_d} {imbalance_c}");
        let (e_fields, count) = fields_agree(&d.host, &d.cpu, 1e-9);
        println!("{count} fields and the force on the walls agree to {e_fields:.1e}");
        assert_eq!(count, 9);
        // the lateral forces are in play: the same steps without them end somewhere else, by far more than the device and the host differ
        let (mut base, _) = eulerian_run(&drift_column(jg, false), "Column", drift_mesh()).unwrap();
        for &dt in &d.dts {
            base.solver.step(dt).unwrap();
        }
        let moved = rel(&profile(&base), &profile(&d.cpu));
        let moved_u = rel(&cat(&base.solver.uc), &cat(&d.cpu.solver.uc));
        println!("without the lateral forces the profile ends {moved:.1e} and the liquid's velocity {moved_u:.1e} of their largest values from this run");
        assert!(moved > 1e-5 && moved_u > 1e-3, "{moved:e} {moved_u:e}");
    }
}

/// The mirror of `without_the_lateral_forces_the_column_is_one_dimensional_and_holds_up_the_drag_balance` for its first 60 steps: with the lift force
/// and the wall lubrication none the device's column is one-dimensional (the same across the width to 2 %: the CPU's test asks 5 % after 6 s), and
/// it is the CPU's, the hold-up and the 5 x 8 profile to 1e-8, the fields to 1e-9.
#[test]
fn without_the_lateral_forces_the_device_column_is_one_dimensional_and_the_cpus() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let jg = 0.01;
    let s = drift_column(jg, false);
    let pair = pair_of(&s);
    assert!(matches!(pair.lift, LiftModel::None) && matches!(pair.lubrication, WallLubrication::None), "{pair:?}");
    let start = Instant::now();
    let d = drive(&ctx, &s, drift_mesh, &|_| {}, 60, 0.02, &[1, 5]);
    println!("60 steps on both sides took {:.0} s", start.elapsed().as_secs_f64());
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    check_statistics(&d);
    check_holdup(&d, 1e-8);
    // the width: the mean over each eighth of the width, on the device
    let cc = d.host.solver.m.mesh.cell_centres();
    let mut cols = [(0.0, 0.0); 8];
    for (c, p) in cc.iter().enumerate() {
        let k = ((p[0] / 0.08 * 8.0) as usize).min(7);
        cols[k] = (cols[k].0 + d.host.solver.alpha[c], cols[k].1 + 1.0);
    }
    let width: Vec<f64> = cols.iter().map(|(a, n)| a / n).collect();
    let (lo, hi) = width.iter().fold((f64::MAX, f64::MIN), |(l, h), a| (l.min(*a), h.max(*a)));
    println!("hold-up across the width on the device (eighths): {:?}; the largest over the smallest less one: {:.1e}", width, hi / lo - 1.0);
    assert!(hi / lo < 1.02, "uniform across the width: {width:?}");
    let (e_fields, count) = fields_agree(&d.host, &d.cpu, 1e-9);
    println!("{count} fields and the force on the walls agree to {e_fields:.1e}");
}

/// The state of the distorted box before the first step: a swirl in both velocities (all three components) and the dispersed phase's slip along
/// the rising direction of the tilted gravity.
fn tilted_start(s: &mut TwoFluid) {
    let gn = (TILT[0] * TILT[0] + TILT[1] * TILT[1] + TILT[2] * TILT[2]).sqrt();
    stir(s, [0.04, 0.05, 0.08], true, 0.05, [-0.2 * TILT[0] / gn, -0.2 * TILT[1] / gn, -0.2 * TILT[2] / gn]);
}

/// A constant lift coefficient and Tomiyama's through the same run in a distorted three-dimensional box of 160 hexahedra under a tilted gravity
/// (the lateral force has all three components and is along no mesh axis), 20 steps from a swirl: the device's state agrees with the CPU's to 1e-9
/// at steps 1, 5 and 20, the lateral force is in play (a CPU run without lift and lubrication is far from it), and the force on the walls agrees.
#[test]
fn a_constant_lift_and_tomiyamas_in_a_distorted_box_under_a_tilted_gravity_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, lift) in [("constant 0.4", json!({"type": "constant", "coefficient": 0.4})), ("Tomiyama", json!({"type": "tomiyama"}))] {
        let s = tilted_bubbles(lift, antal());
        let start = Instant::now();
        let d = drive(&ctx, &s, tilted_mesh, &tilted_start, 20, 0.01, &[1, 5]);
        println!("{name}: 20 steps on both sides took {:.0} s", start.elapsed().as_secs_f64());
        for (k, e) in &d.checks {
            assert!(worst(e) < 1e-9, "{name}, step {k}: {e:?}");
        }
        check_statistics(&d);
        let (e_fields, count) = fields_agree(&d.host, &d.cpu, 1e-9);
        println!("{name}: {count} fields and the force on the walls agree to {e_fields:.1e}");
        // the lateral force acts in all three directions: the sum of its size over the cells, per direction, against the total
        let (_, with) = reference_forces(&d.cpu.solver, true);
        let (_, without) = reference_forces(&d.cpu.solver, false);
        let mut share = [0.0f64; 3];
        for (a, b) in with.iter().zip(&without) {
            for i in 0..3 {
                share[i] += (a[i] - b[i]).abs();
            }
        }
        let total: f64 = share.iter().sum();
        let share = share.map(|x| x / total);
        println!("{name}: the lateral force on the bubbles by direction (x, y, z): {share:.3?}");
        assert!(share.iter().all(|&x| x > 0.05), "{name}: the lateral force is along an axis: {share:?}");
        // the same steps without the lift and the lubrication end somewhere else
        let off = json!({"type": "none"});
        let quiet = tilted_bubbles(off.clone(), off);
        let (mut base, _) = eulerian_run(&quiet, "Column", tilted_mesh()).unwrap();
        tilted_start(&mut base.solver);
        for &dt in &d.dts {
            base.solver.step(dt).unwrap();
        }
        let moved = rel(&cat(&base.solver.ud), &cat(&d.cpu.solver.ud));
        println!("{name}: without the lift and the lubrication the dispersed phase's velocity ends {moved:.1e} of its largest value from this run");
        assert!(moved > 1e-4, "{name}: {moved:e}");
    }
}

/// A number of the case's `reference.csv` (the CPU test's own reader).
fn reference(metric: &str) -> f64 {
    let path = format!("{}/../validation/eulerian-drift-flux-ishii/reference.csv", env!("CARGO_MANIFEST_DIR"));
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

/// The CPU test's own run on the device alone, with the device's own control of the time step (`a_bubble_column_holds_up_what_zuber_and_findlay_with_
/// ishiis_constants_say`: 8 x 32 cells, to t = 6 s, steps of at most 20 ms from `max_dt`): the hold-up is the correlation's within the 12 % the CPU test
/// allows and the drag law's own balance's within 15 %, what came in left or is held up to round-off, and the CPU's own run to the same time ends where
/// the device's does (to 1e-7 in the hold-up and the profile: 300 steps' worth of the solves' tolerance).
#[test]
fn a_bubble_column_on_the_device_holds_up_what_zuber_and_findlay_with_ishiis_constants_say() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mut worst_correlation: f64 = 0.0;
    for (jg, key) in [(0.01, "holdup_jg0.01"), (0.02, "holdup_jg0.02")] {
        let s = drift_column(jg, true);
        let pair = pair_of(&s);
        let (mut cpu, _) = eulerian_run(&s, "Column", drift_mesh()).unwrap();
        let (mut host, _) = eulerian_run(&s, "Column", drift_mesh()).unwrap();
        let mut g = gpu_for(&ctx, &host.solver);
        let start = Instant::now();
        let (mut t, mut steps, mut t_cpu) = (0.0, 0, 0.0);
        let mut dt_gap = 0.0f64;
        while t < 6.0 {
            let dt = g.max_dt().unwrap().min(0.02);
            let st = g.step(dt).unwrap();
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at t = {t}", st.alpha_min, st.alpha_max);
            t += dt;
            steps += 1;
            // the CPU's own control, on its own state
            let dt_cpu = cpu.solver.max_dt().min(0.02);
            cpu.solver.step(dt_cpu).unwrap();
            t_cpu += dt_cpu;
            dt_gap = dt_gap.max((dt - dt_cpu).abs() / dt_cpu);
        }
        assert!((t - t_cpu).abs() < 1e-6, "both controls reached 6 s together: {t} {t_cpu}");
        let holdup = g.holdup().unwrap();
        let (ed, ec) = g.imbalance().unwrap();
        let l = g.ledger;
        g.to_host(&mut host.solver).unwrap();
        let (published, own) = (reference(key), column_holdup_of(&pair, jg));
        let e = holdup / published - 1.0;
        let e_cpu = (holdup / cpu.solver.holdup() - 1.0).abs();
        let e_profile = rel(&profile(&host), &profile(&cpu));
        let e_state = worst(&state_errors(&host.solver, &cpu.solver));
        println!(
            "j_g {jg} m/s: {steps} steps ({:.0} s) to t = {t:.3} s: hold-up {holdup:.5}; Zuber-Findlay with Ishii's constants {published:.5} ({:+.1} %); the drag law's own balance {own:.5} ({:+.1} %); the CPU's run {:.5} ({e_cpu:.1e}), profile {e_profile:.1e}, state {e_state:.1e}; the time steps of the two controls differ by {dt_gap:.1e}; imbalance {ed:e} {ec:e} m3",
            start.elapsed().as_secs_f64(),
            100.0 * e,
            100.0 * (holdup / own - 1.0),
            cpu.solver.holdup()
        );
        worst_correlation = worst_correlation.max(e.abs());
        assert!((holdup / own - 1.0).abs() < 0.15, "against the drag law's own balance: {holdup} {own}");
        assert!(ed.abs() < 1e-12 * l.dispersed_in.max(1e-12) && ec.abs() < 1e-12 * l.continuous0, "what came in left or is held up: {ed} {ec}");
        assert!(dt_gap < 1e-7 && e_cpu < 1e-7 && e_profile < 1e-7, "{dt_gap:e} {e_cpu:e} {e_profile:e}");
    }
    println!("worst error against the correlation: {:.1} %", 100.0 * worst_correlation);
    assert!(worst_correlation < 0.12, "{worst_correlation}");
}

// ---- 4. the time-step control -------------------------------------------------------------------------------------------------------------

/// The Courant number of the host's fluxes at a step of 1 s counting every face, the empty ones too (what `courant` must not do).
fn courant_with_empty_faces(s: &TwoFluid) -> f64 {
    let (own, nb) = (s.m.mesh.owner(), s.m.mesh.neighbour());
    let ni = s.m.n_internal();
    let (mut sc, mut sd) = (vec![0.0; s.m.n_cells()], vec![0.0; s.m.n_cells()]);
    for f in 0..s.m.mesh.n_faces() {
        sc[own[f]] += s.phi_c[f].abs();
        sd[own[f]] += s.phi_d[f].abs();
        if f < ni {
            sc[nb[f]] += s.phi_c[f].abs();
            sd[nb[f]] += s.phi_d[f].abs();
        }
    }
    let vol = s.m.mesh.cell_volumes();
    (0..s.m.n_cells()).map(|c| 0.5 * sc[c].max(sd[c]) / vol[c]).fold(0.0, f64::max)
}

/// `max_dt` and `courant` of the device against the CPU's on the same state (the state of `host` loaded onto `g`), to 1e-12 relative; returns
/// whether the Courant number of the fluxes or the speed hint decided the time step.
fn check_control(name: &str, g: &mut GpuTwoFluid, host: &TwoFluid) -> &'static str {
    g.load(host).unwrap();
    let before = gpu::stats();
    let dev = g.max_dt().unwrap();
    let cost = gpu::stats().since(before);
    // a loaded state costs one submission and one read-back, once
    assert!(cost.submits == 1 && cost.readbacks == 1, "{name}: the first max_dt on a loaded state costs {cost}");
    let before = gpu::stats();
    let again = g.max_dt().unwrap();
    let cost = gpu::stats().since(before);
    assert!(cost.submits == 0 && cost.readbacks == 0 && again == dev, "{name}: the second costs {cost}");
    let cpu = host.max_dt();
    let e = (dev - cpu).abs() / cpu;
    let (c1, hint) = (host.courant(1.0), host.speed_hint / host.h_min.max(1e-300));
    let who = if c1 > hint { "the fluxes" } else { "the speed hint" };
    println!("{name}: max_dt {dev:.9e} s on the device, {cpu:.9e} s on the host ({e:.1e}); the Courant number at 1 s {c1:.6e} 1/s, the hint {hint:.6e} 1/s: {who} decide");
    assert!(e < 1e-12, "{name}: max_dt {dev} against {cpu}");
    for dt in [0.001, 0.02, 0.5] {
        let (cd, cc) = (g.courant(dt).unwrap(), host.courant(dt));
        assert!((cd - cc).abs() <= 1e-12 * cc.max(1e-300), "{name}: courant({dt}): {cd} against {cc}");
    }
    who
}

/// `max_dt` and `courant` of the device are the CPU's, to 1e-12 relative: on a state at rest with an inlet (nothing flows yet, the speed hint
/// decides), on a developed column with the hint in turn far below and far above what the fluxes say (each of the two decides in its turn), and on
/// a state with fluxes of both phases a few hundred times the real ones on the empty faces (which no sum may count: counting them would change
/// the result a hundredfold).
#[test]
fn the_time_step_control_of_the_device_is_the_cpus_on_three_kinds_of_state() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = drift_column(0.01, true);
    // 1. at rest, with an inlet
    let (rest, _) = eulerian_run(&s, "Column", drift_mesh()).unwrap();
    let mut g = gpu_for(&ctx, &rest.solver);
    // (the inlet's own flux is there from the start: a Courant number of the sparger's speed over a cell, far below what the hint says)
    let c1 = rest.solver.courant(1.0);
    assert!(c1 > 0.0 && c1 < 0.1 * rest.solver.speed_hint / rest.solver.h_min, "{c1}");
    assert_eq!(check_control("at rest with an inlet", &mut g, &rest.solver), "the speed hint");
    // the very first call on the device's own state (made from the host, not loaded again) gives the same
    let g2 = gpu_for(&ctx, &rest.solver);
    assert!((g2.max_dt().unwrap() - rest.solver.max_dt()).abs() <= 1e-12 * rest.solver.max_dt());

    // 2. a developed column: the device's steps, then its state on the host
    let (mut cpu, _) = eulerian_run(&s, "Column", drift_mesh()).unwrap();
    for _ in 0..25 {
        let dt = cpu.solver.max_dt().min(0.02);
        let sg = g.step(dt).unwrap();
        cpu.solver.step(dt).unwrap();
        assert!(sg.courant > 0.0);
    }
    // the time step the device takes after a step is the CPU's of its own state
    let cached = g.max_dt().unwrap();
    g.to_host(&mut cpu.solver).unwrap();
    let on_host = cpu.solver.max_dt();
    assert!((cached - on_host).abs() <= 1e-12 * on_host, "the step's own read-back: {cached} against {on_host}");
    let mut who = Vec::new();
    for (name, hint) in [("developed column", None), ("developed column, tiny hint", Some(1e-9)), ("developed column, huge hint", Some(1e6))] {
        let mut host = eulerian_run(&s, "Column", drift_mesh()).unwrap().0;
        g.to_host(&mut host.solver).unwrap();
        if let Some(h) = hint {
            host.solver.speed_hint = h;
        }
        who.push(check_control(name, &mut g, &host.solver));
    }
    assert_eq!(who[1], "the fluxes");
    assert_eq!(who[2], "the speed hint");

    // 3. large fluxes on the empty faces, noise on the others
    let mut host = eulerian_run(&s, "Column", drift_mesh()).unwrap().0;
    g.to_host(&mut host.solver).unwrap();
    let honest = host.solver.courant(1.0);
    let ni = host.solver.m.n_internal();
    let mut seed = 11;
    let mut empty = 0;
    for f in ni..host.solver.m.mesh.n_faces() {
        if host.solver.bcs[host.solver.m.face_patch[f - ni]] == fluidcraft_fv::eulerian::PatchBc::Empty {
            host.solver.phi_c[f] = 1e-2 * noise(&mut seed);
            host.solver.phi_d[f] = 1e-2 * noise(&mut seed);
            empty += 1;
        }
    }
    assert!(empty > 0, "the 2-D column has empty faces");
    let counted = courant_with_empty_faces(&host.solver);
    println!("empty faces: {empty}; the Courant number at 1 s {honest:.4e} 1/s without them, {counted:.4e} 1/s if they were counted");
    assert!(counted > 100.0 * honest, "{counted:e} {honest:e}");
    assert_eq!(host.solver.courant(1.0), honest, "the host skips the empty faces");
    check_control("empty faces with large fluxes", &mut g, &host.solver);
}

/// The time-step control costs no read-back of its own: a step reads the control block once (with the Courant number of the fluxes in it) and
/// `max_dt` after it reads nothing and submits nothing; on a state that was just loaded it costs one submission and one read-back, once, and
/// the step that follows costs what a step costs (the control block read once per step plus the solves' own).
#[test]
fn the_time_step_control_costs_no_read_back_of_its_own() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&drift_column(0.01, true), "Column", drift_mesh()).unwrap();
    let mut g = gpu_for(&ctx, &run.solver);
    let mut dt = g.max_dt().unwrap();
    let mut with_control = Vec::new();
    for _ in 0..6 {
        let before = gpu::stats();
        g.step(dt.min(0.02)).unwrap();
        let step_cost = gpu::stats().since(before);
        let before = gpu::stats();
        dt = g.max_dt().unwrap();
        let control_cost = gpu::stats().since(before);
        assert!(control_cost.submits == 0 && control_cost.readbacks == 0 && control_cost.writes == 0, "{control_cost}");
        with_control.push(step_cost);
    }
    println!("a step: {} (the control after it costs nothing)", with_control[5]);
    // a loaded state: one submission and one read-back, once
    g.load(&run.solver).unwrap();
    let before = gpu::stats();
    let _ = g.max_dt().unwrap();
    let _ = g.courant(0.01).unwrap();
    let cost = gpu::stats().since(before);
    assert!(cost.submits == 1 && cost.readbacks == 1, "{cost}");
}

// ---- 5. what the device binds -------------------------------------------------------------------------------------------------------------

/// No kernel of the solver binds more than `MAX_BOUND_ARRAYS` arrays, the lateral forces' and the Courant statistics' included.
#[test]
fn no_kernel_binds_more_arrays_than_the_limit_with_the_lateral_forces() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&drift_column(0.01, true), "Column", drift_mesh()).unwrap();
    let _solver = gpu_for(&ctx, &run.solver);
    let (n, name) = widest_kernel();
    println!("the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
    assert!(n > 0 && n <= MAX_BOUND_ARRAYS, "{name}: {n}");
}
