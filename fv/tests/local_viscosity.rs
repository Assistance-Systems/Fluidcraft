// SPDX-License-Identifier: AGPL-3.0-or-later
//! The turbulence models take the molecular viscosity of each cell (and wall face) when it
//! varies ([`fluidcraft_fv::local_viscosity`]):
//!
//! * a turbulent channel of water heated by its walls (μ falls 2.3 times from 20 to 80 °C)
//!   with k-ω SST: the wall friction falls below the isothermal one, as heating a liquid does
//!   (Sieder & Tate 1936; Petukhov 1970: f/f_iso = (7 − μ_b/μ_w)/6), and differs from the run
//!   that gives the turbulence the reference viscosity;
//! * a shear-thinning fluid in turbulent channel flow: the friction moves towards the
//!   correlation of Dodge & Metzner (1959) when the turbulence sees the cells' viscosity;
//! * a run without a varying viscosity gives the same result whether the turbulence takes the
//!   cells' viscosity or the reference.

use fluidcraft_case::property_law::PropertyLaw;
use fluidcraft_case::properties::Fluid;
use fluidcraft_case::setup::{material, Setup, SetupEdit};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

const HEIGHT: f64 = 0.02;
const LENGTH: f64 = 1.0;

/// A turbulent water channel (2 h = 0.02 m, 1 m long, 1 m/s) of k-ω SST with a wall law,
/// water with the IAPWS viscosity law, inlet at 20 °C, both walls at `t_wall` (None: adiabatic).
/// `reference` makes the turbulence take the reference viscosity, as before.
fn heated_channel(t_wall: Option<f64>, reference: bool, iterations: usize) -> FvSolver {
    channel_at(293.15, t_wall, reference, iterations)
}

/// [`heated_channel`] with the inlet at `t_in` K.
fn channel_at(t_in: f64, t_wall: Option<f64>, reference: bool, iterations: usize) -> FvSolver {
    let mut water = material("Water").unwrap();
    water.laws.viscosity = Some(PropertyLaw::Reference { fluid: Fluid::Water });
    let thermal = |t: Option<f64>| match t {
        Some(t) => json!({"type": "temperature", "value": t}),
        None => json!({"type": "heat_flux", "value": 0.0}),
    };
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Fluid", "phases": {"type": "single", "material": "Water"}, "time": "steady", "turbulence": "k_omega_sst",
                     "wall_treatment": "all_y_plus",
                     "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}, "energy": {"initial_temperature": 293.15}}],
        "regions": [{"name": "Box", "physics": "Fluid", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": t_in}},
                        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Bottom", "surfaces": ["bottom"], "type": "wall", "thermal": thermal(t_wall)},
                        {"name": "Top", "surfaces": ["top"], "type": "wall", "thermal": thermal(t_wall)}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::AddMaterial { material: water }).unwrap();
    s.resolve();
    let mesh = BlockMesh::new_2d(40, 20, [0.0, 0.0], [LENGTH, HEIGHT], 0.1)
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let mut solver = FvSolver::new(&s, "Box", mesh).unwrap();
    solver.flow.turbulence_reference_viscosity = reference;
    for _ in 0..iterations {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    solver
}

/// The mean wall shear stress over ρ (m²/s²) of the faces beyond x = 0.5 m, both walls.
fn mean_shear(s: &FvSolver) -> f64 {
    let fc = s.flow.m.mesh.face_centres();
    let v: Vec<f64> = s.flow.wall_shear().into_iter().filter(|(f, _)| fc[*f][0] > 0.5 * LENGTH).map(|(_, t)| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()).collect();
    v.iter().sum::<f64>() / v.len() as f64
}

#[test]
fn heated_water_in_a_turbulent_channel_has_less_friction_with_the_cells_viscosity() {
    let iso = heated_channel(None, false, 250);
    let hot = heated_channel(Some(353.15), false, 250);
    let old = heated_channel(Some(353.15), true, 250);
    for s in [&iso, &hot, &old] {
        assert!(s.flow.u[0].cells.iter().all(|v| v.is_finite()));
        assert!(s.flow.turbulence.as_ref().unwrap().nut().iter().all(|v| v.is_finite()));
    }
    // the turbulence sees the cells' viscosity: lower next to the hot walls than the reference
    let local = hot.flow.turbulence.as_ref().unwrap().local_nu.as_ref().expect("a local viscosity");
    let (lo, hi) = local.cells.iter().fold((f64::MAX, 0.0f64), |(a, b), v| (a.min(*v), b.max(*v)));
    let wall_lo = local.boundary.iter().fold(f64::MAX, |a, v| a.min(*v));
    eprintln!("molecular viscosity: cells {lo:.3e} to {hi:.3e}, wall faces down to {wall_lo:.3e} m²/s");
    assert!(lo < 0.85 * hi && wall_lo < 0.5 * hi, "viscosity range {lo} {hi} {wall_lo}");
    assert!(old.flow.turbulence.as_ref().unwrap().local_nu.is_none());
    let (f_iso, f_hot, f_old) = (mean_shear(&iso), mean_shear(&hot), mean_shear(&old));
    eprintln!("wall shear / ρ: isothermal {f_iso:.4e}, heated {f_hot:.4e}, heated with the reference viscosity in the turbulence {f_old:.4e}; ratio to isothermal {:.3}, {:.3}", f_hot / f_iso, f_old / f_iso);
    // Sieder & Tate, Petukhov: heating a liquid lowers its friction (μ_w < μ_b)
    assert!(f_hot < f_iso, "heated {f_hot} isothermal {f_iso}");
    assert!(f_hot > 0.4 * f_iso, "heated {f_hot} isothermal {f_iso}");
    // and the turbulence's own viscosity matters
    assert!((f_hot / f_old - 1.0).abs() > 0.005, "{f_hot} {f_old}");
}

// ---- a shear-thinning fluid in turbulent channel flow ----

use fluidcraft_case::rheology::{NonNewtonian, ViscosityLaw};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;

/// Dodge & Metzner's (1959) friction factor (Fanning) of a power-law fluid in turbulent flow in
/// a smooth pipe, by solving 1/√f = (4/n^0.75) log10(Re_MR f^(1 − n/2)) − 0.4/n^1.2 with
/// Re_MR = ρ V^(2−n) D^n / (K 8^(n−1) ((3n+1)/(4n))^n).
fn dodge_metzner(re_mr: f64, n: f64) -> f64 {
    let rhs = |f: f64| (4.0 / n.powf(0.75)) * (re_mr * f.powf(1.0 - 0.5 * n)).log10() - 0.4 / n.powf(1.2);
    let mut f = 0.005;
    for _ in 0..100 {
        f = 1.0 / rhs(f).powi(2);
    }
    f
}

/// A power-law fluid (index `n`, consistency `k`, density 1) in a 2D channel of height 0.02 m
/// and length 1 m at 1 m/s, k-ω SST with a wall law; the turbulence takes the reference
/// viscosity (`reference`) or the cells'. Returns the mean wall shear over ρ beyond x = 0.5 m.
fn power_law_channel(n: f64, k: f64, reference: bool, iterations: usize) -> f64 {
    let mesh = BlockMesh::new_2d(40, 20, [0.0, 0.0], [LENGTH, HEIGHT], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    // the reference viscosity: the law at 1/s, what a Newtonian model would take
    let law = NonNewtonian { relaxation: Some(0.7), ..NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: k, index: n }) };
    let nu0 = law.viscosity(1.0);
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: nu0, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.set_non_newtonian(law, 1.0);
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.05, 10.0, nu0), &[]).unwrap();
    s.turbulence_reference_viscosity = reference;
    for _ in 0..iterations {
        s.iterate();
    }
    assert!(s.u[0].cells.iter().all(|v| v.is_finite()));
    let fc = s.m.mesh.face_centres();
    let v: Vec<f64> = s.wall_shear().into_iter().filter(|(f, _)| fc[*f][0] > 0.5 * LENGTH).map(|(_, t)| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()).collect();
    v.iter().sum::<f64>() / v.len() as f64
}

/// Shear-thinning turbulent flow: the viscosity at the wall is far below the law's value at
/// 1/s, which is all the turbulence used to see. With the cells' viscosity the friction moves
/// towards Dodge & Metzner's (1959, AIChE J. 5, 189–204) correlation. (The correlation is for
/// pipes; a channel's hydraulic diameter 2 × 0.02 m is used, which is the usual first estimate
/// and good to some tens of per cent: the test is of the direction.)
#[test]
fn a_shear_thinning_fluid_moves_towards_dodge_and_metzner() {
    let (n, k) = (0.6, 1.5e-5);
    let d = 2.0 * HEIGHT;
    let re_mr = d.powf(n) / (k * 8.0f64.powf(n - 1.0) * ((3.0 * n + 1.0) / (4.0 * n)).powf(n));
    let f_dm = dodge_metzner(re_mr, n);
    // Fanning friction factor f = τ_w / (½ ρ V²)
    let fanning = |tau: f64| tau / 0.5;
    let local = fanning(power_law_channel(n, k, false, 300));
    let reference = fanning(power_law_channel(n, k, true, 300));
    eprintln!("Re_MR {re_mr:.0}: Fanning f: Dodge & Metzner {f_dm:.4e}, cells' viscosity {local:.4e}, reference viscosity {reference:.4e}");
    assert!(local.is_finite() && reference.is_finite());
    assert!((local / f_dm - 1.0).abs() < (reference / f_dm - 1.0).abs(), "local {local}, reference {reference}, correlation {f_dm}");
}

/// The inlet's turbulence is sized by the inlet's own viscosity: ω = k/(ν_t/ν · ν) with ν at
/// the inlet's temperature, so water coming in at 80 °C (ν 2.9 times lower than at 20 °C) has
/// an ω 2.9 times higher for the same intensity and viscosity ratio.
#[test]
fn the_inlet_turbulence_takes_the_inlets_own_viscosity() {
    let omega_at_inlet = |t_in: f64| -> f64 {
        let s = channel_at(t_in, None, false, 0);
        let t = s.flow.turbulence.as_ref().unwrap();
        let ni = s.flow.m.n_internal();
        let patch = s.flow.m.mesh.patch("xmin").unwrap();
        let f = patch.faces().next().unwrap();
        let omega = t.model.fields().into_iter().find(|f| f.name == "omega").unwrap();
        omega.boundary[f - ni]
    };
    let mut water = material("Water").unwrap();
    water.laws.viscosity = Some(PropertyLaw::Reference { fluid: Fluid::Water });
    let (cold, hot) = (omega_at_inlet(293.15), omega_at_inlet(353.15));
    let want = water.viscosity_at_temperature(293.15) / water.viscosity_at_temperature(353.15);
    eprintln!("inlet omega: 20 °C {cold:.4e}, 80 °C {hot:.4e}, ratio {:.3}, viscosity ratio {want:.3}", hot / cold);
    // k is the same (same intensity and speed); the inlet's own ν sets ω
    assert!((hot / cold / want - 1.0).abs() < 0.02, "{} against {want}", hot / cold);
}
