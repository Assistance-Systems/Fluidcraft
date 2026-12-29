// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian two-fluid solver on the device (`GpuTwoFluid`, work package E1: closed boxes of laminar flow, one bubble or particle size, the
//! five drag laws with the packing limit, virtual mass, the pinned pressure of a closed domain) against the CPU's (`TwoFluid::step`), in
//! 64-bit numbers, at the levels of the design's agreement strategy:
//!
//! * the drag laws (`k_eu_dragsweep`): five laws, bubbles and particles, with and without a packing limit, the dispersed fraction from 0
//!   to beyond the limit and the slip speed over twelve decades against `Pair::drag_per_fraction`, to 1e-12;
//! * the stages from one common state: `transport` from the sand's state after five CPU steps (sub-step count equal, fractions and
//!   mean fluxes to 1e-13), the assembly of one corrector (the momentum operators, H, the elimination, the pressure matrix: every array to
//!   1e-12 of its largest entry, against a reference formed in this file from the CPU's formulas) and one `correct` (fluxes 1e-10,
//!   pressure and velocities 1e-9);
//! * the runs, on the same time steps (`TwoFluid::max_dt` of the CPU run, capped): a uniform swarm of bubbles (the mirror of
//!   `a_uniform_swarm_rises_at_the_slip_of_its_drag_law`) and settling sand (the mirror of `settling_sand_keeps_each_phase_to_round_off`),
//!   fields to 1e-9 at steps 1, 5 and the last, and the CPU tests' own assertions on the device's state;
//! * the state goes back to the host (`to_host`) and the CPU goes on from it, and the cases the device refuses.
//!
//! Skipped (with a message) where there is no adapter or no 64-bit floats in shaders; on a machine without a GPU run them on a software
//! Vulkan device: `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv
//! --features gpu --test gpu_eulerian`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::{Contamination, DragLaw, Pair};
use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::{StepStats, TwoFluid};
use fluidcraft_fv::gpu::{
    self, widest_kernel, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS,
};
use fluidcraft_fv::grad;
use fluidcraft_fv::solve::{AmgSettings, Controls};
use fluidcraft_fv::{Bc, ScalarField, V3};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::dot;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, MutexGuard};

#[path = "common/folded.rs"]
mod folded;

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

fn cell_at(run: &EulerianRun, x: [f64; 3]) -> usize {
    let cc = run.solver.m.mesh.cell_centres();
    let d2 = |c: usize| (0..3).map(|i| (cc[c][i] - x[i]).powi(2)).sum::<f64>();
    (0..cc.len()).min_by(|&a, &b| d2(a).total_cmp(&d2(b))).unwrap()
}

/// Air bubbles of 3 mm at 2 % in still water, symmetry sides and wall ends; lift and wall lubrication none (as in `eulerian_drift_flux.rs`),
/// the drag Tomiyama's for a slightly contaminated liquid.
fn swarm() -> Setup {
    setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02,
                           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]}),
        json!([{"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
               {"name": "Ends", "surfaces": ["bottom", "top"], "type": "wall"}]),
    )
}

fn swarm_mesh() -> fluidcraft_mesh::PolyMesh {
    column(2, 60, 0.02, 0.6)
}

/// Sand (0.3 mm, 10 %) above the height `y` in a closed box of water.
fn sand_above(y: f64) -> Setup {
    setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003,
                           "start": [{"region": {"type": "box", "min": [-1.0, y, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.1}]}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]),
    )
}

/// Sand in the upper half of a closed box of water (the CPU test's).
fn sand() -> Setup {
    sand_above(0.05)
}

fn sand_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 20, 0.03, 0.1)
}

/// Bubbles that stick to the walls, as the water does (`dispersed_at_walls`), between walls on every side.
fn swarm_between_walls() -> Setup {
    setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.03,
                           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}],
               "dispersed_at_walls": "no_slip"}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]),
    )
}

fn walled_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 20, 0.06, 0.2)
}

/// Sand in a distorted three-dimensional box under a tilted gravity: every component of both velocities moves, and no cell or face is
/// aligned with an axis.
fn tilted_sand() -> Setup {
    setup_with_gravity(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003,
                           "start": [{"region": {"type": "box", "min": [-1.0, 0.02, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.1}]}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top", "front", "back"], "type": "wall"}]),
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

/// The fields of `a` (the device's, on the host) against `b` (the CPU's): alpha, both velocities, pressure and the three flux arrays.
fn state_errors(a: &TwoFluid, b: &TwoFluid) -> Vec<(&'static str, f64)> {
    vec![
        ("alpha", rel(&a.alpha, &b.alpha)),
        ("uc", rel(&cat(&a.uc), &cat(&b.uc))),
        ("ud", rel(&cat(&a.ud), &cat(&b.ud))),
        ("p", rel(&a.p.cells, &b.p.cells)),
        ("phi_c", rel(&a.phi_c, &b.phi_c)),
        ("phi_d", rel(&a.phi_d, &b.phi_d)),
        // the mixture's flux nearly cancels (the phases go opposite ways in a closed box): measured against the phases' fluxes
        ("flux", rel_to(&a.flux, &b.flux, largest(&[&b.phi_c, &b.phi_d]))),
    ]
}

fn show(label: &str, e: &[(&str, f64)]) {
    let items: Vec<String> = e.iter().map(|(n, v)| format!("{n} {v:.1e}")).collect();
    println!("{label}: {}", items.join(", "));
}

fn worst(e: &[(&str, f64)]) -> f64 {
    e.iter().fold(0.0, |m, (_, v)| m.max(*v))
}

// ---- 1. the drag laws ---------------------------------------------------------------------------------------------------------------------

/// All five drag laws on the device (the kernel of the correctors, alone) against `Pair::drag_per_fraction`: the three contaminations of
/// Tomiyama's law; bubbles and particles (Ishii and Zuber's inertial regime differs); no packing limit and 0.62; two sizes; the dispersed
/// fraction from 0 to beyond the packing limit (through the ramp where the drag grows without bound and past the switch of Gidaspow's law)
/// and the slip speed from 0 and 1e-9 to 100 m/s (Reynolds numbers from 0 to 3e5, both sides of 1000).
#[test]
fn the_five_drag_laws_on_the_device_match_the_host() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&swarm(), "Column", column(2, 4, 0.02, 0.04)).unwrap();
    let g = gpu_for(&ctx, &run.solver);
    let base = run.solver.settings.pair;
    let laws = [
        DragLaw::SchillerNaumann,
        DragLaw::IshiiZuber,
        DragLaw::Tomiyama { contamination: Contamination::Pure },
        DragLaw::Tomiyama { contamination: Contamination::Slightly },
        DragLaw::Tomiyama { contamination: Contamination::Fully },
        DragLaw::WenYu,
        DragLaw::Gidaspow,
    ];
    let fractions = [0.0, 1e-6, 1e-3, 0.02, 0.1, 0.3, 0.5, 0.55, 0.57, 0.595, 0.6, 0.61, 0.619, 0.62, 0.65, 0.79, 0.8, 0.81, 0.95, 1.0, 1.2, -0.1];
    let speeds = [0.0, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0];
    let (mut a, mut u) = (Vec::new(), Vec::new());
    for &x in &fractions {
        for &v in &speeds {
            a.push(x);
            u.push(v);
        }
    }
    let mut worst = 0.0f64;
    let mut count = 0;
    for law in laws {
        for fluid in [true, false] {
            for packing in [1.0, 0.62] {
                for diameter in [3e-3, 3e-4] {
                    let pair = Pair { drag: law, fluid, packing, diameter, ..base };
                    let got = g.drag_sweep(&pair, &a, &u).unwrap();
                    for i in 0..a.len() {
                        let want = pair.drag_per_fraction(a[i], u[i]);
                        let e = (got[i] - want).abs() / want.abs().max(1e-300);
                        assert!(e < 1e-12, "{law:?} fluid {fluid} packing {packing} d {diameter}: alpha {} |u_r| {}: device {} host {want} ({e:e})", a[i], u[i], got[i]);
                        worst = worst.max(e);
                        count += 1;
                    }
                }
            }
        }
    }
    println!("{count} drag values, the device's against the host's: worst relative difference {worst:e}");
}

// ---- 2. the stages ------------------------------------------------------------------------------------------------------------------------

/// The sand case after `steps` CPU steps (the state the stage tests start from) and the step it would take next.
fn sand_after(steps: usize) -> (EulerianRun, f64) {
    let (mut run, _) = eulerian_run(&sand(), "Column", sand_mesh()).unwrap();
    for _ in 0..steps {
        let dt = run.solver.max_dt().min(0.02);
        run.solver.step(dt).unwrap();
    }
    let dt = run.solver.max_dt().min(0.02);
    (run, dt)
}

fn swarm_after(steps: usize) -> (EulerianRun, f64) {
    let (mut run, _) = eulerian_run(&swarm(), "Column", swarm_mesh()).unwrap();
    for _ in 0..steps {
        let dt = run.solver.max_dt().min(0.01);
        run.solver.step(dt).unwrap();
    }
    let dt = run.solver.max_dt().min(0.01);
    (run, dt)
}

/// `TwoFluid::transport` from the CPU's state of settling sand after five steps, for steps of one to ten times the Courant step so that the
/// volume fraction moves in one to several sub-steps: the same count of sub-steps, the fractions and the dispersed phase's mean flux of the
/// step to 1e-13, nothing clipped on either.
#[test]
fn the_transport_stage_from_the_state_of_settling_sand_agrees_to_round_off() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mut counts = Vec::new();
    for factor in [1.0, 3.0, 10.0, 30.0] {
        let (mut run, dt) = sand_after(5);
        let dt = dt * factor;
        let mut g = gpu_for(&ctx, &run.solver);
        let before = run.solver.alpha.clone();
        let n_cpu = run.solver.transport(dt);
        let n_gpu = g.transport(dt).unwrap();
        let (ea, egd, egc) = (rel(&g.alpha.download().unwrap(), &run.solver.alpha), rel(&g.gd.download().unwrap(), &run.solver.gd), rel(&g.gc.download().unwrap(), &run.solver.gc));
        // the stage moves the fractions and the fluxes are not zero (else agreement would say nothing)
        let moved = before.iter().zip(&run.solver.alpha).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        let gd_max = run.solver.gd.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        println!(
            "dt {dt:.4} s ({factor}x): {n_cpu} sub-steps on the host, {n_gpu} on the device; alpha {ea:.1e}, gd {egd:.1e}, gc {egc:.1e}, clipped {} against {}; alpha moved by {moved:.1e}, largest gd {gd_max:.1e}",
            g.ledger.clipped, run.solver.ledger.clipped
        );
        assert!(moved > 1e-6 && gd_max > 0.0, "{moved:e} {gd_max:e}");
        assert_eq!(n_gpu, n_cpu, "the count of sub-steps");
        assert!(ea < 1e-13 && egd < 1e-13 && egc < 1e-13, "{ea:e} {egd:e} {egc:e}");
        assert_eq!(g.ledger.clipped, run.solver.ledger.clipped, "what was clipped");
        counts.push(n_cpu);
    }
    assert!(counts.iter().any(|&n| n >= 3), "the larger steps use several sub-steps: {counts:?}");
}

/// The assembly of one corrector, formed on the host from the CPU's own formulas (the drag and virtual mass of the cells, the face
/// diffusivities, the momentum operators with their boundary shares, H, the partial elimination of drag, the predicted fluxes, the pressure
/// matrix with its source and the pin of the level), with the velocities as the old ones: the arrays the device keeps, by name.
fn reference_assembly(s: &TwoFluid, dt: f64) -> HashMap<&'static str, Vec<f64>> {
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
    let guc: Vec<Vec<V3>> = (0..3).map(|i| grad::least_squares(m, &s.uc[i])).collect();
    let gud: Vec<Vec<V3>> = (0..3).map(|i| grad::least_squares(m, &s.ud[i])).collect();
    let uc_at = |c: usize| [s.uc[0].cells[c], s.uc[1].cells[c], s.uc[2].cells[c]];
    let ud_at = |c: usize| [s.ud[0].cells[c], s.ud[1].cells[c], s.ud[2].cells[c]];
    let (mut bc, mut bd, mut cvc, mut cvd, mut nu_c, mut nu_d, mut nu_bit, mut kdv) =
        (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    let (mut fc, mut fdx) = (vec![[0.0; 3]; n], vec![[0.0; 3]; n]);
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
        if pr.virtual_mass > 0.0 {
            let conv = |u: V3, gr: &Vec<Vec<V3>>| [0, 1, 2].map(|i| dot(u, gr[i][c]));
            let (cd, cc) = (conv(u_c, &guc), conv(u_d, &gud));
            fdx[c] = cd.map(|x| x * cvd[c]);
            fc[c] = cc.map(|x| x * cvc[c]);
        }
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

/// The assembly of one corrector on the device against the reference of this file, for sand after five steps and for a bubble swarm after
/// five (virtual mass with its convective parts, drag at a slip speed, the diffusion and the boundary shares of the walls and symmetry
/// sides): each array to 1e-12 of its largest entry.
#[test]
fn the_assembly_of_a_corrector_agrees_with_the_cpus_formulas_entry_by_entry() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, (run, dt)) in [("sand", sand_after(5)), ("swarm", swarm_after(5))] {
        let mut g = gpu_for(&ctx, &run.solver);
        g.assemble(dt).unwrap();
        let want = reference_assembly(&run.solver, dt);
        let mut names: Vec<&&str> = want.keys().collect();
        names.sort();
        let mut line = Vec::new();
        for k in names {
            let got = g.internal(k).unwrap();
            assert!(want[*k].iter().any(|x| *x != 0.0), "{name}: {k} is all zeros in the reference: the case says nothing about it");
            let e = rel(&got, &want[*k]);
            line.push(format!("{k} {e:.1e}"));
            assert!(e < 1e-12, "{name}: {k}: {e:e}");
        }
        println!("{name}: {}", line.join(", "));
        // the sign convention of the device's Laplacian against the host's matrix: diagonal the sum of the coefficients, off-diagonals minus them
        let (diag, upper) = (g.internal("diag").unwrap(), g.internal("upper").unwrap());
        assert!(diag.iter().all(|&d| d > 0.0) && upper.iter().all(|&u| u <= 0.0), "{name}: the pressure matrix's signs");
    }
}

/// One `correct` from the same state on both sides, the velocities as the old ones: the corrected fluxes (1e-10), the pressure and the
/// velocities (1e-9), the pressure on the boundary faces and the drag force.
#[test]
fn one_pressure_correction_from_a_common_state_agrees() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (name, (mut run, dt)) in [("sand", sand_after(5)), ("swarm", swarm_after(5))] {
        let mut g = gpu_for(&ctx, &run.solver);
        let now_c: [Vec<f64>; 3] = [0, 1, 2].map(|i| run.solver.uc[i].cells.clone());
        let now_d: [Vec<f64>; 3] = [0, 1, 2].map(|i| run.solver.ud[i].cells.clone());
        let mut st = StepStats::default();
        run.solver.correct(dt, &now_c, &now_d, &mut st).unwrap();
        let sg = g.correct(dt).unwrap();
        let (n, nf) = (g.dev.n_cells(), g.dev.n_faces());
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
        // a velocity against the phase's largest component (the lateral ones of a column are round-off)
        let (gc_u, gd_u) = ([0, 1, 2].map(|i| get(&g.uc[i].cells)), [0, 1, 2].map(|i| get(&g.ud[i].cells)));
        let (hc_u, hd_u) = (cat(&run.solver.uc), cat(&run.solver.ud));
        e.push(("uc", rel_to(&gc_u.concat(), &hc_u, largest(&[&hc_u]))));
        e.push(("ud", rel_to(&gd_u.concat(), &hd_u, largest(&[&hd_u]))));
        show(name, &e);
        println!(
            "{name}: {} cells, {nf} faces; pressure iterations {} (host {}), residual {:e} (host {:e})",
            n, sg.pressure_iterations, st.pressure_iterations, sg.pressure_final, st.pressure_final
        );
        for (k, v) in &e {
            let tol = if k.starts_with("phi") || *k == "flux" { 1e-10 } else { 1e-9 };
            assert!(*v < tol, "{name}: {k}: {v:e}");
        }
        // the drag force and the bubble-induced viscosity the host keeps are formed from the device's state
        let (case, mesh) = if name == "sand" { (sand(), sand_mesh()) } else { (swarm(), swarm_mesh()) };
        let mut host = eulerian_run(&case, "Column", mesh).unwrap().0;
        g.to_host(&mut host.solver).unwrap();
        let (a, b): (Vec<f64>, Vec<f64>) = (host.solver.drag.iter().flatten().copied().collect(), run.solver.drag.iter().flatten().copied().collect());
        let ed = rel(&a, &b);
        println!("{name}: drag force {ed:.1e}");
        assert!(ed < 1e-9, "{name}: drag {ed:e}");
    }
}

// ---- 3. the runs --------------------------------------------------------------------------------------------------------------------------

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver and the errors at the steps asked for.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dts: Vec<f64>,
    checks: Vec<(usize, Vec<(&'static str, f64)>)>,
    stats: Vec<(StepStats, StepStats)>,
}

/// `steps` steps of the case on both sides with the CPU's time steps (`max_dt` capped at `cap`), comparing at the steps in `at`; `each` sees
/// the device after every step.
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

/// The mirror of `a_uniform_swarm_rises_at_the_slip_of_its_drag_law` (2 x 60 cells, 40 steps of at most 10 ms): the device's state agrees with
/// the CPU's to 1e-9 at steps 1, 5 and 40, and its middle is the starting swarm rising at the slip of the drag law, to 1e-6.
#[test]
fn a_uniform_swarm_on_the_device_rises_at_the_slip_of_its_drag_law() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = swarm();
    let pair = pair_of(&s);
    let d = drive(&ctx, &s, swarm_mesh, 40, 0.01, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
        assert!((g.courant - c.courant).abs() <= 1e-8 * c.courant.max(1e-12), "Courant number of step {}: {} against {}", k + 1, g.courant, c.courant);
    }
    // the CPU test's assertions, on the device's state
    let mid = cell_at(&d.host, [0.005, 0.3, 0.005]);
    let sv = &d.host.solver;
    let a = sv.alpha[mid];
    let slip = sv.ud_at(mid)[1] - sv.uc_at(mid)[1];
    let exact = pair.uniform_slip(a);
    println!("device: alpha {a}, slip {slip} m/s, drag law's {exact} m/s, single bubble {} m/s", pair.terminal());
    assert!((a - 0.02).abs() < 1e-9, "the middle is still the starting swarm: {a}");
    assert!((slip / exact - 1.0).abs() < 1e-6, "{slip} against {exact}");
    let net = (1.0 - a) * sv.uc_at(mid)[1] + a * sv.ud_at(mid)[1];
    assert!(net.abs() < 1e-9 * slip, "{net}");
    let p = d.host.cell_values(0, "Pressure").unwrap();
    let (below, above) = (cell_at(&d.host, [0.005, 0.295, 0.005]), cell_at(&d.host, [0.005, 0.305, 0.005]));
    let cc = sv.m.mesh.cell_centres();
    let dpdy = (p[above] - p[below]) / (cc[above][1] - cc[below][1]);
    let rho_m = a * pair.rho_d + (1.0 - a) * pair.rho_c;
    assert!((dpdy / (-rho_m * 9.80665) - 1.0).abs() < 1e-6, "{dpdy} against {}", -rho_m * 9.80665);
    // and the CPU's own run came to the same
    let cpu_slip = d.cpu.solver.ud_at(mid)[1] - d.cpu.solver.uc_at(mid)[1];
    assert!((slip - cpu_slip).abs() < 1e-9 * slip.abs().max(1e-300), "{slip} against the host's {cpu_slip}");
}

/// Bubbles of 4 mm on the floor of a box of glycerol, 0.1 m wide and 0.2 m high.
fn bubbles_in_glycerol() -> Setup {
    let mut s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004,
                           "start": [{"region": {"type": "box", "min": [0.03, -1.0, -1.0], "max": [0.07, 0.06, 1.0]}, "fraction": 0.2}]}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]),
    );
    let glycerol: Setup = serde_json::from_value(json!({"materials": [{"name": "Water", "density": 1260.0, "viscosity": 1.4}]})).unwrap();
    s.materials = glycerol.materials;
    s
}

/// The device does not bring the friction in a thick liquid to its end after a long step, as the CPU does: it takes shorter ones by itself and
/// refuses a longer one, and with those it gives what the CPU gives.
#[test]
fn a_thick_liquid_takes_short_steps_on_the_device() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mesh = || column(20, 40, 0.1, 0.2);
    let (mut cpu, _) = eulerian_run(&bubbles_in_glycerol(), "Column", mesh()).unwrap();
    let (mut host, _) = eulerian_run(&bubbles_in_glycerol(), "Column", mesh()).unwrap();
    let mut gpu = gpu_for(&ctx, &host.solver);
    let refused = gpu.step(0.05).unwrap_err();
    assert!(refused.contains("so thick") && refused.contains("at most") && refused.contains("on the CPU"), "{refused}");
    let mut longest = 0.0f64;
    for k in 1..=40 {
        let dt = gpu.max_dt().unwrap();
        assert!(dt < 1.001 * cpu.solver.max_dt(), "step {k}: {dt} s where the CPU takes {}", cpu.solver.max_dt());
        longest = longest.max(dt);
        gpu.step(dt).unwrap();
        cpu.solver.step(dt).unwrap();
    }
    gpu.to_host(&mut host.solver).unwrap();
    let e = state_errors(&host.solver, &cpu.solver);
    show(&format!("bubbles in glycerol after 40 steps of up to {longest:.2e} s where the CPU would take {:.2e} s", cpu.solver.max_dt()), &e);
    assert!(worst(&e) < 1e-8, "{e:?}");
    // the friction sets the step, not the flow
    assert!(longest < 0.5 * cpu.solver.max_dt(), "{longest} s");
}

/// The mirror of `settling_sand_keeps_each_phase_to_round_off` (6 x 20 cells, 100 steps of at most 20 ms): each phase's volume stays what it
/// was to 1e-12, nothing is clipped, the volume fraction stays between 0 and the packing limit at every step, and the device's state agrees
/// with the CPU's to 1e-9 at steps 1, 5 and 100.
#[test]
fn settling_sand_on_the_device_keeps_each_phase_to_round_off() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = sand();
    let (probe, _) = eulerian_run(&s, "Column", sand_mesh()).unwrap();
    let vol: Vec<f64> = probe.solver.m.mesh.cell_volumes().to_vec();
    let total: f64 = vol.iter().sum();
    let (d0, c0) = probe.solver.volumes();
    assert!((d0 - 0.1 * total / 2.0).abs() < 1e-12 * total, "{d0}");
    let packing = probe.solver.settings.pair.packing;
    let mut worst_change: f64 = 0.0;
    let d = drive(&ctx, &s, sand_mesh, 100, 0.02, &[1, 5], |k, g, st| {
        let a = g.alpha.download().unwrap();
        let dv: f64 = a.iter().zip(&vol).map(|(a, v)| a * v).sum();
        let cv: f64 = a.iter().zip(&vol).map(|(a, v)| (1.0 - a) * v).sum();
        worst_change = worst_change.max(((dv - d0) / d0).abs()).max(((cv - c0) / c0).abs());
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= packing + 1e-9, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        let (lo, hi) = (a.iter().cloned().fold(f64::INFINITY, f64::min), a.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
        assert!((lo - st.alpha_min).abs() < 1e-15 && (hi - st.alpha_max).abs() < 1e-15, "the statistics: {lo} {hi} against {} {}", st.alpha_min, st.alpha_max);
    });
    let t: f64 = d.dts.iter().sum();
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    let sub: Vec<usize> = d.stats.iter().map(|(g, _)| g.substeps).collect();
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
    let (ed, ec) = d.host.solver.imbalance();
    println!(
        "t = {t:.3} s, worst relative volume change {worst_change:e}, ledger imbalance {ed:e} {ec:e} m3, clipped {}, sub-steps up to {}",
        d.gpu.ledger.clipped,
        sub.iter().max().unwrap()
    );
    assert!(worst_change < 1e-12, "{worst_change}");
    assert!(d.gpu.ledger.clipped == 0.0, "nothing clipped: {}", d.gpu.ledger.clipped);
    assert!(d.host.solver.ledger.clipped == 0.0 && d.cpu.solver.ledger.clipped == 0.0);
    assert!(ed.abs() < 1e-12 * total && ec.abs() < 1e-12 * total, "{ed:e} {ec:e}");
    // sand has gathered at the bottom
    let bottom = cell_at(&d.host, [0.015, 0.0025, 0.005]);
    println!("alpha at the bottom: {} (host {})", d.host.solver.alpha[bottom], d.cpu.solver.alpha[bottom]);
    assert!(d.host.solver.alpha[bottom] > 0.0);
}

/// Bubbles that stick to the walls on all four sides (both phases have fixed velocities there, so the diffusion's boundary share of the
/// dispersed phase is in the operator too): the assembly against the reference of this file and 30 steps against the CPU's.
#[test]
fn bubbles_between_no_slip_walls_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = swarm_between_walls();
    let (mut run, _) = eulerian_run(&s, "Column", walled_mesh()).unwrap();
    for _ in 0..5 {
        let dt = run.solver.max_dt().min(0.01);
        run.solver.step(dt).unwrap();
    }
    let dt = run.solver.max_dt().min(0.01);
    let mut g = gpu_for(&ctx, &run.solver);
    g.assemble(dt).unwrap();
    let want = reference_assembly(&run.solver, dt);
    let mut worst_entry = 0.0f64;
    for (k, w) in &want {
        assert!(w.iter().any(|x| *x != 0.0), "{k} is all zeros");
        let e = rel(&g.internal(k).unwrap(), w);
        worst_entry = worst_entry.max(e);
        assert!(e < 1e-12, "{k}: {e:e}");
    }
    println!("assembly between no-slip walls: worst array {worst_entry:.1e}");
    let d = drive(&ctx, &s, walled_mesh, 30, 0.01, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
}

/// Bubbles in a box with one folded cell, as a mesh from another program can hold one.
#[test]
fn bubbles_round_a_folded_cell_agree_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mesh = || folded::mesh([PatchKind::Wall; 4], folded::FOLDS[1]);
    let d = drive(&ctx, &swarm_between_walls(), mesh, 30, 0.01, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
}

/// Three dimensions: a distorted box of 160 hexahedra under a tilted gravity (so the z components of the velocities and of the buoyancy
/// are not zero, and the faces are not aligned with the axes): the assembly against the reference of this file and 20 steps against the CPU's.
#[test]
fn sand_in_a_distorted_box_under_a_tilted_gravity_agrees_with_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = tilted_sand();
    let (mut run, _) = eulerian_run(&s, "Column", tilted_mesh()).unwrap();
    for _ in 0..5 {
        let dt = run.solver.max_dt().min(0.01);
        run.solver.step(dt).unwrap();
    }
    let dt = run.solver.max_dt().min(0.01);
    // the case really is three-dimensional: the z velocity of the sand is not round-off
    let umax: Vec<f64> = (0..3).map(|i| run.solver.ud[i].cells.iter().fold(0.0f64, |m, x| m.max(x.abs()))).collect();
    println!("largest |u_d| components x, y, z after 5 steps: {umax:?}");
    assert!(umax.iter().all(|&u| u > 1e-6), "{umax:?}");
    let mut g = gpu_for(&ctx, &run.solver);
    g.assemble(dt).unwrap();
    let want = reference_assembly(&run.solver, dt);
    let mut worst_entry = 0.0f64;
    for (k, w) in &want {
        assert!(w.iter().any(|x| *x != 0.0), "{k} is all zeros");
        let e = rel(&g.internal(k).unwrap(), w);
        worst_entry = worst_entry.max(e);
        assert!(e < 1e-12, "{k}: {e:e}");
    }
    println!("assembly in 3-D: worst array {worst_entry:.1e}");
    let d = drive(&ctx, &s, tilted_mesh, 20, 0.01, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
}

/// A column of 2000 cells (the pressure matrix has more than one multigrid level there: the coarsest has at most 128 unknowns) with sand
/// settling out of its upper half: the CPU's run and the device's agree to 1e-9 over 10 steps, the multigrid-preconditioned solve does not
/// fall back to Jacobi, and it takes more than one iteration.
#[test]
fn a_column_of_two_thousand_cells_agrees_with_the_cpu_with_the_multigrid_cycle() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    fn mesh() -> fluidcraft_mesh::PolyMesh {
        column(20, 100, 0.1, 0.5)
    }
    let s = sand_above(0.25);
    let d = drive(&ctx, &s, mesh, 10, 0.02, &[1, 5], |_, _, _| {});
    for (k, e) in &d.checks {
        assert!(worst(e) < 1e-9, "step {k}: {e:?}");
    }
    let iterations: Vec<usize> = d.stats.iter().map(|(g, _)| g.pressure_iterations).collect();
    println!(
        "pressure iterations of the last corrector per step on the device: {iterations:?}; on the host: {:?}",
        d.stats.iter().map(|(_, c)| c.pressure_iterations).collect::<Vec<_>>()
    );
    assert!(d.gpu.pressure_fallback.is_none(), "{:?}", d.gpu.pressure_fallback);
    assert!(iterations.iter().any(|&n| n > 1), "{iterations:?}");
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert_eq!(g.substeps, c.substeps, "sub-steps of step {}", k + 1);
    }
}

/// The state goes back to the host and the CPU goes on from it: after a few device steps `to_host` fills a `TwoFluid`, which the CPU steps
/// on from there with the same result (1e-9) as the device's next steps; and `load` takes a CPU state back to the device.
#[test]
fn a_state_goes_back_to_the_host_and_the_cpu_goes_on_from_it() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let s = swarm();
    let (mut a, _) = eulerian_run(&s, "Column", swarm_mesh()).unwrap();
    let mut g = gpu_for(&ctx, &a.solver);
    for _ in 0..4 {
        let dt = 0.01;
        g.step(dt).unwrap();
    }
    g.to_host(&mut a.solver).unwrap();
    assert!((a.solver.time - 0.04).abs() < 1e-15, "{}", a.solver.time);
    for _ in 0..3 {
        a.solver.step(0.01).unwrap();
        g.step(0.01).unwrap();
    }
    let (mut b, _) = eulerian_run(&s, "Column", swarm_mesh()).unwrap();
    g.to_host(&mut b.solver).unwrap();
    let e = state_errors(&b.solver, &a.solver);
    show("after the host went on from the device's state", &e);
    assert!(worst(&e) < 1e-9, "{e:?}");
    // load the host's state back on the device: the next step is the same on both
    g.load(&a.solver).unwrap();
    let (sc, sg) = (a.solver.step(0.01).unwrap(), g.step(0.01).unwrap());
    g.to_host(&mut b.solver).unwrap();
    let e = state_errors(&b.solver, &a.solver);
    show("after a state was loaded", &e);
    assert!(worst(&e) < 1e-9, "{e:?}");
    assert_eq!(sc.substeps, sg.substeps);
    assert!((a.solver.time - b.solver.time).abs() < 1e-15);
}

/// What a step costs the host: the submissions and read-backs per step (the transport's one, the pressure solves' own), on the small column
/// and on one of 2000 cells whose pressure solve needs several blocks of iterations.
#[test]
fn a_step_costs_the_solves_own_submissions_and_the_transports_one() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    fn big() -> fluidcraft_mesh::PolyMesh {
        column(20, 100, 0.1, 0.5)
    }
    type MeshFn = fn() -> fluidcraft_mesh::PolyMesh;
    let cases: [(&str, Setup, MeshFn); 2] = [("sand 6 x 20", sand(), sand_mesh), ("sand 20 x 100", sand_above(0.25), big)];
    for (name, s, mesh) in cases {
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
        // the transport reads the control block once (twice when the count of sub-steps grew); the rest belongs to the three solves
        assert!(per(d.readbacks) >= 4.0 && per(d.readbacks) <= 60.0, "{name}: {} read-backs per step", per(d.readbacks));
    }
}

/// A solution that has gone wrong is reported as the host reports it (`the Eulerian solution diverged in cell N`), and the host does the same
/// from the same state.
#[test]
fn a_solution_that_diverges_is_reported_like_the_cpus() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (mut run, _) = eulerian_run(&swarm(), "Column", column(2, 6, 0.02, 0.06)).unwrap();
    run.solver.step(0.01).unwrap();
    run.solver.ud[1].cells[7] = f64::NAN;
    let mut g = gpu_for(&ctx, &run.solver);
    let host = run.solver.step(0.01).expect_err("the host sees the NaN");
    let device = g.step(0.01).expect_err("the device sees the NaN");
    println!("host: {host}\ndevice: {device}");
    assert!(host.contains("diverged"), "{host}");
    assert!(device.contains("diverged"), "{device}");
}

// ---- 4. what the device refuses -----------------------------------------------------------------------------------------------------------

/// The device solver refuses a case with what it lacks by name (`TwoFluid::gpu_blockers`) and options it cannot use, and it says so before it
/// builds anything. 32-bit numbers and the mixed-precision pressure solve are not refused since work package E5 (`gpu_eulerian_f32.rs` runs
/// them against the host); a stopping rule that cannot stop and a budget of no iterations are.
#[test]
fn the_device_solver_refuses_what_it_does_not_have_by_name() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (mut run, _) = eulerian_run(&swarm(), "Column", column(2, 6, 0.02, 0.06)).unwrap();
    GpuTwoFluid::new(&ctx, &run.solver, Precision::F32).map(|_| ()).expect("32-bit numbers are on the device");
    GpuTwoFluid::with_options(&ctx, &run.solver, Precision::F64, GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() })
        .map(|_| ())
        .expect("the mixed-precision pressure solve is on the device");
    gpu_with(&ctx, &run.solver, GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() })
        .map(|_| ())
        .expect("the mixed-precision pressure solve is on the device made from parts");
    let never = Controls { tolerance: 0.0, rel_tol: 0.0, max_iter: 10 };
    let e = gpu_with(&ctx, &run.solver, GpuTwoFluidOptions { pressure_controls: Some(never), ..GpuTwoFluidOptions::default() }).err().expect("a rule that cannot stop is refused");
    println!("{e}");
    assert!(e.contains("stopping rule"), "{e}");
    let e = gpu_with(&ctx, &run.solver, GpuTwoFluidOptions { first_choice_iterations: Some(0), ..GpuTwoFluidOptions::default() }).err().expect("no iterations is refused");
    println!("{e}");
    assert!(e.contains("at least one iteration"), "{e}");
    // the lift force is on the device since work package E3, the bubble-induced viscosity and the turbulent dispersion since E4: what is refused
    // is what is still missing (here a k-epsilon model; the population balance's break-up and coalescence, the heat and the gas expansion are named in
    // eulerian_gpu_blockers.rs)
    run.solver.settings.pair.lift = fluidcraft_case::eulerian::LiftModel::Constant { coefficient: 0.1 };
    run.solver.settings.pair.dispersion = fluidcraft_case::eulerian::TurbulentDispersion::Burns { prandtl: 0.9 };
    run.solver.settings.bit = 0.6;
    gpu_with(&ctx, &run.solver, GpuTwoFluidOptions::default()).map(|_| ()).expect("the lift force, the dispersion and the bubble-induced viscosity are on the device");
    let mut s = swarm();
    s.physics.0[0].turbulence = fluidcraft_case::setup::Turbulence::StandardKEpsilon;
    s.refresh_auto();
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    run.solver.settings.pair.lift = fluidcraft_case::eulerian::LiftModel::Constant { coefficient: 0.1 };
    let e = gpu_with(&ctx, &run.solver, GpuTwoFluidOptions::default()).err().expect("the k-epsilon model is refused");
    println!("{e}");
    assert!(e.contains("the turbulence model") && e.contains("k-ω SST") && e.contains("CPU") && !e.contains("lift force"), "{e}");
}

/// No kernel of the solver binds more than `MAX_BOUND_ARRAYS` arrays (the limit of storage buffers per shader stage that every device has).
#[test]
fn no_kernel_binds_more_arrays_than_the_limit() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (run, _) = eulerian_run(&swarm(), "Column", column(2, 6, 0.02, 0.06)).unwrap();
    let _solver = gpu_for(&ctx, &run.solver);
    let (n, name) = widest_kernel();
    println!("the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
    assert!(n > 0 && n <= MAX_BOUND_ARRAYS, "{name}: {n}");
}
