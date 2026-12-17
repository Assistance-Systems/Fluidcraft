// SPDX-License-Identifier: AGPL-3.0-or-later
//! Non-Newtonian (generalized Newtonian) laminar flow: plane channel flow of a power-law fluid
//! and of a Bingham plastic against their exact solutions (Bird, Armstrong & Hassager 1987,
//! *Dynamics of Polymeric Liquids*, vol. 1, ch. 4; Chhabra & Richardson 2008, *Non-Newtonian
//! Flow and Applied Rheology*, ch. 2 and 3).
//!
//! The channel is 0 ≤ y ≤ 2H with walls at y = 0 and y = 2H; the inlet gets the exact
//! profile, so the flow is fully developed everywhere and the pressure gradient G = −dp/dx is
//! the exact one. Validation case `fv-power-law-channel` and `fv-bingham-channel`.

use fluidcraft_case::rheology::{NonNewtonian, ViscosityLaw};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

const H: f64 = 0.5;
const L: f64 = 2.0;
const RHO: f64 = 1.0;

/// A plane channel of length L and height 2H, `nx` × `ny` cells, with the exact inlet profile
/// `exact(y)` and the law `law`; solved to steady state. Returns the solver.
fn channel(nx: usize, ny: usize, law: NonNewtonian, exact: impl Fn(f64) -> f64 + Send + Sync + 'static, alpha_u: f64, iterations: usize) -> Simple {
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [L, 2.0 * H], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let ex = std::sync::Arc::new(exact);
    let e2 = ex.clone();
    let bcs = [("inlet", FlowBc::inlet(move |x| [e2(x[1]), 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    // the reference viscosity: what a Newtonian model would take, here the law at 1/s
    let nu0 = law.viscosity(1.0) / RHO;
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: nu0, alpha_u, ..Default::default() }).unwrap();
    s.set_velocity(move |x| [ex(x[1]), 0.0, 0.0]);
    s.set_non_newtonian(law, RHO);
    let (it, r) = s.solve(1e-8, iterations, |_, _| {});
    println!("{}: {it} iterations, {r:?}", law.law.label());
    assert!(r.u[0] < 1e-5 && r.p < 1e-5, "did not converge: {r:?}");
    s
}

/// −dp/dx from a least-squares line through the cells of the middle half (Pa/m, the solver's
/// pressure is kinematic).
fn pressure_gradient(s: &Simple) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let mid: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.25 * L && cc[c][0] < 0.75 * L).collect();
    let n = mid.len() as f64;
    let xm = mid.iter().map(|&c| cc[c][0]).sum::<f64>() / n;
    let pm = mid.iter().map(|&c| s.p.cells[c]).sum::<f64>() / n;
    let (mut sxx, mut sxp) = (0.0, 0.0);
    for &c in &mid {
        sxx += (cc[c][0] - xm).powi(2);
        sxp += (cc[c][0] - xm) * (s.p.cells[c] - pm);
    }
    -RHO * sxp / sxx
}

/// Largest velocity error over the cells of the middle half, where the flow is fully developed,
/// relative to `scale`. (Next to the inlet the solver's pressure–velocity coupling leaves a
/// wiggle of a few per cent with any viscosity, Newtonian too.)
fn worst_error(s: &Simple, exact: impl Fn(f64) -> f64, scale: f64) -> f64 {
    let cc = s.m.mesh.cell_centres();
    (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.25 * L && cc[c][0] < 0.75 * L).map(|c| (s.u[0].cells[c] - exact(cc[c][1])).abs() / scale).fold(0.0, f64::max)
}

/// Power-law fluid: u(y) = U [1 − (|y − H|/H)^((n+1)/n)] with
/// U = n/(n+1) (G/K)^(1/n) H^((n+1)/n), so G = K (U (n+1)/n)ⁿ / H^(n+1).
#[test]
fn power_law_channel_matches_the_exact_profile() {
    for (index, ny) in [(0.5, 16), (1.5, 16)] {
        let k = 0.5;
        let u_max = 1.0;
        let e = (index + 1.0) / index;
        let exact = move |y: f64| u_max * (1.0 - ((y - H).abs() / H).powf(e));
        let g_exact = k * (u_max * e).powf(index) / H.powf(index + 1.0);
        let law = NonNewtonian { relaxation: Some(0.7), ..NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: k, index }) };
        let s = channel(8, ny, law, exact, 0.7, 3000);
        let err = worst_error(&s, exact, u_max);
        let g = pressure_gradient(&s);
        let v = s.laminar_viscosity.as_ref().unwrap();
        let (lo, hi) = v.at_bounds();
        println!(
            "n = {index}: worst velocity error {:.3} % of U, G {g:.5} against {g_exact:.5} ({:+.2} %), cells at bounds {lo:.3} {hi:.3}",
            100.0 * err,
            100.0 * (g / g_exact - 1.0)
        );
        assert!(err < 0.015, "n = {index}: velocity off by {:.2} % of U", 100.0 * err);
        assert!((g / g_exact - 1.0).abs() < 0.02, "n = {index}: pressure gradient {g} against {g_exact}");
        assert!(lo == 0.0 && hi == 0.0, "the bounds are not hit");
    }
}

/// Bingham plastic: plug |y − H| < y₀ = τ_y / G moving at U_p = G (H − y₀)² / (2 μ_p); outside
/// u = [G (H² − (y−H)²) − 2 τ_y (H − |y−H|)] / (2 μ_p). The mesh has square-ish cells (on
/// cells eight times longer than high the pressure of the Newtonian solver itself wiggles from
/// column to column) and puts the yield surface on a face.
#[test]
fn bingham_channel_has_the_exact_plug() {
    let (mu_p, tau_y) = (0.5, 1.0);
    // a plug half as wide as the channel: y₀ = H/2
    let y0 = 0.5 * H;
    let g = tau_y / y0;
    let exact = move |y: f64| {
        let r = (y - H).abs();
        if r < y0 {
            g * (H - y0).powi(2) / (2.0 * mu_p)
        } else {
            (g * (H * H - r * r) - 2.0 * tau_y * (H - r)) / (2.0 * mu_p)
        }
    };
    let u_plug = exact(H);
    let (nx, ny) = (16, 32);
    let law = NonNewtonian { relaxation: Some(0.5), ..NonNewtonian::new(ViscosityLaw::Bingham { yield_stress: tau_y, plastic_viscosity: mu_p }) };
    let s = channel(nx, ny, law, exact, 0.5, 1500);
    let err = worst_error(&s, exact, u_plug);
    let gc = pressure_gradient(&s);
    // the plug: cells whose stress μ γ̇ is below the yield stress, in one column of cells just
    // upstream of the middle
    let v = s.laminar_viscosity.as_ref().unwrap();
    let cc = s.m.mesh.cell_centres();
    let dx = L / nx as f64;
    let column: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.5 * L - dx && cc[c][0] < 0.5 * L).collect();
    let dy = 2.0 * H / ny as f64;
    let plug = column.iter().filter(|&&c| v.nu[c] * RHO * v.shear_rate[c] < tau_y).count() as f64 * dy;
    println!("Bingham: worst velocity error {:.3} % of the plug speed, G {gc:.4} against {g:.4}, plug {plug:.4} against {:.4}", 100.0 * err, 2.0 * y0);
    assert!(err < 0.01, "velocity off by {:.2} % of the plug speed", 100.0 * err);
    assert!((gc / g - 1.0).abs() < 0.02, "pressure gradient {gc} against {g}");
    assert!((plug - 2.0 * y0).abs() <= 1.01 * dy, "plug width {plug} against {}", 2.0 * y0);
}

/// Through the solver contract: a case whose material is a Carreau fluid (blood) runs, shows
/// its viscosity and shear rate, and restarts exactly from a checkpoint.
#[test]
fn a_non_newtonian_case_runs_through_the_contract() {
    use fluidcraft_case::checkpoint::{Reader, Writer};
    use fluidcraft_case::solver::{step_coupled, Solver};
    use fluidcraft_fv::solver::FvSolver;
    let mesh = || {
        BlockMesh::new_2d(12, 6, [0.0, 0.0], [0.03, 0.01], 0.001)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build()
            .unwrap()
    };
    let setup: fluidcraft_case::setup::Setup = serde_json::from_value(serde_json::json!({
        "materials": [{"name": "Blood", "density": 1050.0, "viscosity": 0.00471,
                       "non_newtonian": {"law": "carreau", "zero_shear": 0.056, "infinite_shear": 0.00345, "time_constant": 3.313, "index": 0.3568}}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Blood"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.05, 0.0, 0.0]}}],
        "regions": [{"name": "Vessel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": 0.05, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Vessel wall", "surfaces": ["walls"], "type": "wall"}]}]
    }))
    .unwrap();
    let make = || FvSolver::new(&setup, "Vessel", mesh()).unwrap();
    let mut a = make();
    for _ in 0..30 {
        step_coupled(&mut a, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let fs = a.fields();
    let mu = fs.cell_values(0, "Viscosity").expect("a viscosity field");
    let rate = fs.cell_values(0, "Shear rate").expect("a shear-rate field");
    assert_eq!(mu.len(), 72);
    // between the plateaus, and lower near the walls where the shear is highest
    assert!(mu.iter().all(|&m| (0.00345..=0.056).contains(&m)), "{mu:?}");
    let (lo, hi) = mu.iter().fold((f64::MAX, 0.0f64), |(l, h), &m| (l.min(m), h.max(m)));
    assert!(hi > 1.5 * lo, "the viscosity follows the shear rate: {lo} to {hi}");
    assert!(rate.iter().all(|&g| g.is_finite() && g >= 0.0));
    let walls = fs.boundary_values(0, "Wall shear stress");
    assert!(walls.is_some(), "wall shear stress on the walls");
    // restart: the next iteration is the same as without the checkpoint
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    for x in [&mut a, &mut b] {
        step_coupled(x, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let diff = (0..72).map(|c| (a.flow.u[0].cells[c] - b.flow.u[0].cells[c]).abs()).fold(0.0, f64::max);
    assert_eq!(diff, 0.0, "restart continues exactly");
    let nu = |x: &FvSolver| x.flow.laminar_viscosity.as_ref().unwrap().nu.clone();
    assert_eq!(nu(&a), nu(&b));
}

/// Smoke test of the power-law lid-driven cavity (validation case `fv-power-law-cavity`,
/// Neofytou 2005): a shear-thinning (n = 0.5) and a shear-thickening (n = 1.5) fluid at the
/// generalised Reynolds number Re = ρ U^(2−n) L^n / K = 100 converge on a 16 × 16 mesh, with
/// the primary vortex (backflow on the vertical centreline under the lid).
#[test]
fn power_law_cavity_runs() {
    for index in [0.5, 1.5] {
        // ρ = U = L = 1: Re = 1/K
        let k = 0.01;
        let mesh = BlockMesh::new_2d(16, 16, [0.0, 0.0], [1.0, 1.0], 0.1)
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "lid", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: k, alpha_u: 0.7, ..Default::default() }).unwrap();
        s.set_non_newtonian(NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: k, index }), 1.0);
        let (it, r) = s.solve(1e-7, 2000, |_, _| {});
        let cc = s.m.mesh.cell_centres();
        let u_min = (0..s.m.n_cells()).filter(|&c| (cc[c][0] - 0.5).abs() < 0.05).map(|c| s.u[0].cells[c]).fold(f64::INFINITY, f64::min);
        let (lo, hi) = s.laminar_viscosity.as_ref().unwrap().at_bounds();
        println!("power-law cavity n = {index}: {it} iterations, {r:?}, u_min {u_min:.4}, cells at bounds {lo:.3} {hi:.3}");
        assert!(r.u[0] < 1e-5 && r.p < 1e-5, "n = {index}: did not converge: {r:?}");
        assert!(u_min < -0.05 && u_min > -0.6, "n = {index}: primary vortex {u_min}");
    }
}

/// What keeps a case off the GPU solver (cargo feature `gpu`; `Simple::gpu_blockers` answers without it): a viscosity that follows
/// the shear rate does not, laminar or with k-ω SST (the device has the laws and gives the model the fluid's viscosity); the test switch
/// that holds the turbulence model at the reference viscosity does, and names itself in plain words.
#[test]
fn a_shear_rate_law_is_not_what_keeps_a_case_off_the_gpu() {
    let case = |turbulence: bool, reference: bool| {
        let mesh = BlockMesh::new_2d(8, 8, [0.0, 0.0], [1.0, 0.1], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
        let law = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 1.5e-5, index: 0.6 });
        let nu0 = law.viscosity(1.0);
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: nu0, ..Default::default() }).unwrap();
        s.set_non_newtonian(law, 1.0);
        if turbulence {
            s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.05, 10.0, nu0), &[]).unwrap();
        }
        s.turbulence_reference_viscosity = reference;
        s
    };
    assert!(case(false, false).gpu_blockers().is_empty(), "{:?}", case(false, false).gpu_blockers());
    assert!(case(true, false).gpu_blockers().is_empty(), "{:?}", case(true, false).gpu_blockers());
    let b = case(true, true).gpu_blockers();
    assert!(b.len() == 1 && b[0].contains("non-Newtonian") && b[0].contains("reference viscosity"), "{b:?}");
}
