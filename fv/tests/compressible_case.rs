// SPDX-License-Identifier: AGPL-3.0-or-later
//! The compressible gas of the pressure-based solver, from the case (step 1 of model 2): an ideal
//! gas on `FvSolver` takes its reference state, its boundaries and its heat from the setup, shows its
//! density, Mach number and total conditions, restarts from a checkpoint, and says what it does not
//! do yet in plain words with a one-click fix. The physics is tested against exact solutions in
//! `compressible_pb.rs`; this file tests that the case reaches it.

use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::Checkpointable;
use fluidcraft_fv::ops::Convection;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

const P_REF: f64 = 101_325.0;
const T_IN: f64 = 300.0;

/// A setup of air as an ideal gas in a region "Duct", laminar and steady, started at the speed
/// `speed` m/s along +X, with `boundaries` and the physics' own settings `extra` merged in.
fn setup(speed: f64, boundaries: Value, extra: Value) -> Setup {
    let mut physics = json!({
        "name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "laminar",
        "gravity": null, "initial": {"type": "uniform", "velocity": [speed, 0.0, 0.0]},
        "equation_of_state": {"type": "ideal_gas"}, "energy": {"initial_temperature": T_IN}
    });
    for (k, v) in extra.as_object().into_iter().flatten() {
        physics[k] = v.clone();
    }
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Duct", "physics": "Gas", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": boundaries}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// The boundaries of a duct with slip walls: an inlet of `speed` m/s at 300 K, an outlet at the gauge
/// pressure `p_out` Pa.
fn duct_boundaries(speed: f64, p_out: f64) -> Value {
    json!([
        {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": T_IN}},
        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": p_out},
        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}
    ])
}

fn duct_mesh(nx: usize, ny: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [1.0, 0.1], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap()
}

fn field(s: &FvSolver, name: &str) -> Vec<f64> {
    s.cell_values(0, name).unwrap_or_else(|| panic!("no field {name}")).to_vec()
}

fn gas_of(s: &Setup) -> fluidcraft_case::gas::IdealGas {
    s.gas(s.physics.by_name("Gas").unwrap()).unwrap().unwrap()
}

/// A uniform stream at Mach 0.5, at a gauge pressure of 5 kPa: the case's pressures are relative to
/// the reference pressure, the density is the gas's at the absolute pressure and the temperature, and
/// the Mach number, total temperature and total pressure follow from them.
#[test]
fn an_ideal_gas_case_runs_a_uniform_stream_with_its_reference_state_from_the_case() {
    let gas = gas_of(&setup(0.0, duct_boundaries(0.0, 0.0), json!({})));
    let speed = 0.5 * gas.sound_speed(T_IN);
    let p_out = 5_000.0;
    // (started at the outlet's pressure: the uniform stream is the solution from the first iteration)
    let st = setup(speed, duct_boundaries(speed, p_out), json!({"initial_pressure": p_out}));
    let mut s = FvSolver::new(&st, "Duct", duct_mesh(20, 4)).unwrap();
    // (the residuals of a solution that is uniform to rounding are rounding: they say nothing; the fields
    // stay uniform to rounding, about 1e-15 in the first run, and the bounds below are nine digits)
    let it = 100;
    for _ in 0..it {
        s.flow.iterate();
    }
    s.sync_fields();
    // the stream is uniform: the speed, the temperature and the pressure the case gave
    let u = field(&s, "Velocity");
    let temp = field(&s, "Temperature");
    let p = field(&s, "Pressure");
    let n = temp.len();
    let (mut e_u, mut e_t, mut e_p) = (0.0_f64, 0.0_f64, 0.0_f64);
    for c in 0..n {
        e_u = e_u.max((u[3 * c] / speed - 1.0).abs());
        e_t = e_t.max((temp[c] - T_IN).abs());
        e_p = e_p.max((p[c] - p_out).abs());
    }
    assert!(e_u < 1e-9, "speed differs by {e_u} (relative)");
    assert!(e_t < 1e-6, "temperature differs by {e_t} K");
    assert!(e_p < 1e-5, "pressure differs by {e_p} Pa");
    // the density of the ideal gas at the absolute pressure and the temperature
    let rho = P_REF + p_out;
    let rho = rho / (gas.gas_constant * T_IN);
    let density = field(&s, "Density");
    let mach = field(&s, "Mach number");
    let absolute = field(&s, "Absolute pressure");
    let total_t = field(&s, "Total temperature");
    let total_p = field(&s, "Absolute total pressure");
    let g = gas.gamma;
    let (mut e_rho, mut e_mach, mut e_abs, mut e_tt, mut e_pt) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for c in 0..n {
        e_rho = e_rho.max((density[c] / rho - 1.0).abs());
        e_mach = e_mach.max((mach[c] - 0.5).abs());
        e_abs = e_abs.max((absolute[c] - (P_REF + p_out)).abs());
        e_tt = e_tt.max((total_t[c] / (T_IN * (1.0 + 0.5 * (g - 1.0) * 0.25)) - 1.0).abs());
        e_pt = e_pt.max((total_p[c] / ((P_REF + p_out) * (1.0 + 0.5 * (g - 1.0) * 0.25).powf(g / (g - 1.0))) - 1.0).abs());
    }
    assert!(e_rho < 1e-9, "density differs by {e_rho} (relative) from {rho}");
    assert!(e_mach < 1e-9, "Mach number differs by {e_mach}");
    assert!(e_abs < 1e-5, "absolute pressure differs by {e_abs} Pa");
    assert!(e_tt < 1e-9, "total temperature differs by {e_tt} (relative)");
    assert!(e_pt < 1e-9, "total pressure differs by {e_pt} (relative)");
    // the total pressure is measured from the reference pressure, as the pressure is, in the cells and on the outlet's faces
    let expected = (P_REF + p_out) * (1.0 + 0.5 * (g - 1.0) * 0.25).powf(g / (g - 1.0)) - P_REF;
    let e_gauge = field(&s, "Total pressure").iter().fold(0.0_f64, |e, p| e.max((p - expected).abs()));
    assert!(e_gauge < 1e-4, "the total pressure differs by {e_gauge} Pa from {expected} Pa above the reference pressure");
    let on_faces = s.boundary_values(0, "Total pressure").expect("a boundary field of the total pressure");
    let outlet = s.flow.m.mesh.patches().iter().find(|p| p.name == "outlet").unwrap();
    let e_faces = outlet.faces().fold(0.0_f64, |e, f| e.max((on_faces[f - s.flow.m.n_internal()] - expected).abs()));
    assert!(e_faces < 1e-4, "the total pressure at the outlet differs by {e_faces} Pa from {expected} Pa");
    // the mass flow through the outlet is the density's, not the reference's
    let mass: f64 = {
        let ni = s.flow.m.n_internal();
        let outlet = s.flow.m.mesh.patches().iter().find(|p| p.name == "outlet").unwrap();
        let flux = s.boundary_values(0, "Mass flux").expect("a boundary field of the mass flux");
        outlet.faces().map(|f| flux[f - ni]).sum()
    };
    let expected = rho * speed * 0.1 * 0.1;
    let e_mass = (mass / expected - 1.0).abs();
    assert!(e_mass < 1e-9, "mass flow {mass} against {expected} kg/s");
    println!("uniform stream at Mach 0.5: {it} iterations, density {rho:.4} kg/m³, mass flow {mass:.4} kg/s");
    println!("worst errors: speed {e_u:.1e}, temperature {e_t:.1e} K, pressure {e_p:.1e} Pa, density {e_rho:.1e}, Mach {e_mach:.1e}, absolute pressure {e_abs:.1e} Pa, total temperature {e_tt:.1e}, total pressure {e_pt:.1e}, mass flow {e_mass:.1e}");
}

/// A converging nozzle through the case: a no-slip wall, an inlet at Mach 0.3 and 300 K, an outlet at
/// the pressure of the isentropic flow. The same numbers as the solver's own nozzle test: the Mach
/// number along the core follows the area–Mach relation, and so does the total pressure.
#[test]
fn a_converging_nozzle_from_the_case_follows_the_area_mach_relation() {
    let (nx, ny, grading, h_in, length, eps, m_in) = (40usize, 16usize, 30.0, 0.2, 2.0, 0.49, 0.3);
    let probe = setup(0.0, duct_boundaries(0.0, 0.0), json!({}));
    let gas = gas_of(&probe);
    let (g, r) = (gas.gamma, gas.gas_constant);
    let area_ratio = |m: f64| ((2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * m * m)).powf((g + 1.0) / (2.0 * (g - 1.0))) / m;
    let subsonic = |a: f64| {
        let (mut lo, mut hi) = (1e-6, 1.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if area_ratio(mid) > a {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let bump = move |x: f64| h_in * eps * (std::f64::consts::PI * x / (2.0 * length)).sin().powi(2);
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [length, h_in], 0.05)
        .grading([1.0, grading, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "axis", PatchKind::Symmetry)
        .build()
        .unwrap();
    let pts = mesh.points().iter().map(|p| [p[0], bump(p[0]) + p[1] * (h_in - bump(p[0])) / h_in, p[2]]).collect::<Vec<_>>();
    mesh.set_points(pts);
    let u_in = m_in * gas.sound_speed(T_IN);
    let a_star = 1.0 / area_ratio(m_in);
    let m_out = subsonic((1.0 - eps) / a_star);
    let ratio = ((1.0 + 0.5 * (g - 1.0) * m_in * m_in) / (1.0 + 0.5 * (g - 1.0) * m_out * m_out)).powf(g / (g - 1.0));
    let p_out = P_REF * ratio - P_REF;
    let boundaries = json!([
        {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": u_in, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": T_IN}},
        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": p_out},
        {"name": "Wall", "surfaces": ["wall"], "type": "wall"},
        {"name": "Axis", "surfaces": ["axis"], "type": "symmetry"}
    ]);
    let st = setup(u_in, boundaries, json!({}));
    let mut s = FvSolver::new(&st, "Duct", mesh).unwrap();
    // (the solver's own nozzle test: first-order momentum convection on this stretched mesh)
    s.flow.settings.convection = Convection::Upwind;
    let (it, res) = s.flow.solve(1e-9, 2500, |_, _| {});
    assert!(res.u[0] < 1e-5 && res.u[1] < 6e-5 && res.p < 1e-5, "the nozzle does not settle: {res:?}");
    // the air in the row at the wall speeds up evenly. (Two rules for the centres of thin cells, one of
    // them here and the other next door, made it go from 130 to 147 m/s from one cell to the next.)
    let u = |i: usize| s.flow.u[0].cells[i];
    for i in 1..nx - 3 {
        assert!((u(i + 1) - 2.0 * u(i) + u(i - 1)).abs() < 0.01 * u(i), "the speed along the wall has a step at column {i}: {:.1}, {:.1} and {:.1} m/s", u(i - 1), u(i), u(i + 1));
    }
    s.sync_fields();
    let mach = field(&s, "Mach number");
    let temp = field(&s, "Temperature");
    let total_p = field(&s, "Total pressure");
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    let flow_height = move |x: f64| h_in - bump(x);
    let t_t = T_IN * (1.0 + 0.5 * (g - 1.0) * m_in * m_in);
    let (first, last) = (nx * (ny - 1), nx - 1 + nx * (ny - 1));
    let p_of = |m: f64| P_REF * ((1.0 + 0.5 * (g - 1.0) * m_in * m_in) / (1.0 + 0.5 * (g - 1.0) * m * m)).powf(g / (g - 1.0));
    let m_ex = |c: usize| subsonic(flow_height(cc[c][0]) / h_in / a_star);
    let drop = p_of(m_ex(first)) - p_of(m_ex(last));
    let (mut em, mut et, mut ep) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..nx {
        let c = i + nx * (ny - 1);
        if cc[c][0] <= 0.95 * length {
            let t_ex = t_t / (1.0 + 0.5 * (g - 1.0) * m_ex(c).powi(2));
            em = em.max((mach[c] / m_ex(c) - 1.0).abs());
            et = et.max((temp[c] - t_ex).abs());
            ep = ep.max((total_p[c] - total_p[first]).abs() / drop);
        }
    }
    println!(
        "case nozzle 40 x 16: {it} iterations; Mach error {:.2} %, temperature {et:.2} K, total pressure {:.2} % of the drop (R = {r:.1}, γ = {g:.3})",
        100.0 * em,
        100.0 * ep
    );
    // the solver's own test: 1.75 %, 1.49 K and 2.65 % (the viscosity here is Sutherland's)
    assert!(em < 0.025 && et < 2.0 && ep < 0.04, "{em} {et} {ep}");
}

/// What the pressure-based gas does not do yet is refused in plain words, with the way out and a
/// one-click fix.
#[test]
fn what_the_gas_does_not_do_yet_is_refused_with_the_way_out() {
    let build = |boundaries: Value, extra: Value| FvSolver::new(&setup(100.0, boundaries, extra), "Duct", duct_mesh(8, 2)).err().expect("refused");
    let wall_sides = |inlet: Value| json!([inlet, {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}, {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]);
    let velocity_inlet = json!({"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": 100.0, "direction": [1.0, 0.0, 0.0]});
    // a total-pressure inlet is Bernoulli's incompressible relation
    let e = build(wall_sides(json!({"name": "In", "surfaces": ["inlet"], "type": "total_pressure_inlet", "total_pressure": 2000.0})), json!({}));
    assert!(e.message.contains("total-pressure inlet") && e.hint.as_deref().is_some_and(|h| h.contains("velocity inlet")), "{e:?}");
    // a flow-rate inlet takes the density at the reference state
    let e = build(wall_sides(json!({"name": "In", "surfaces": ["inlet"], "type": "mass_flow_inlet", "mass_flow_rate": 0.1})), json!({}));
    assert!(e.message.contains("flow-rate inlet"), "{e:?}");
    // the far field is the density-based solver's
    let e = build(
        wall_sides(json!({"name": "In", "surfaces": ["inlet"], "type": "free_stream", "mach": 0.5, "direction": [1.0, 0.0, 0.0], "pressure": 0.0, "temperature": 300.0})),
        json!({}),
    );
    assert!(e.message.contains("far-field"), "{e:?}");
    // gravity, a turbulence model that has not been run with the gas, a mixture
    let e = build(wall_sides(velocity_inlet.clone()), json!({"gravity": [0.0, -9.81, 0.0]}));
    assert!(e.message.contains("gravity") && e.fix.as_ref().is_some_and(|f| f.label.contains("gravity")), "{e:?}");
    let e = build(wall_sides(velocity_inlet.clone()), json!({"turbulence": "realizable_k_epsilon"}));
    assert!(e.message.contains("turbulence model") && e.fix.as_ref().is_some_and(|f| f.params["turbulence"] == "k_omega_sst"), "{e:?}");
    // every refusal can be answered by making the flow incompressible
    let e = build(wall_sides(velocity_inlet.clone()), json!({"gravity": [0.0, -9.81, 0.0]}));
    assert!(e.hint.is_some() && e.node.as_ref().is_some_and(|n| n.0 == "physics/Gas"), "{e:?}");
    // two density models at once
    let e = build(wall_sides(velocity_inlet.clone()), json!({"density": {"type": "ideal_gas", "reference_pressure": 101325.0}}));
    assert!(e.message.contains("density model of its own"), "{e:?}");
    // inviscid flow keeps the solver's own message: it needs viscosity
    let e = build(wall_sides(velocity_inlet.clone()), json!({"turbulence": "inviscid"}));
    assert!(e.message.contains("needs viscosity"), "{e:?}");
    // the same case with a constant density builds
    let mut incompressible = setup(10.0, wall_sides(velocity_inlet), json!({"equation_of_state": {"type": "constant_density"}}));
    incompressible.resolve();
    FvSolver::new(&incompressible, "Duct", duct_mesh(8, 2)).expect("the incompressible case builds");
}

/// A checkpoint of a gas restarts it with its density: the state of a run read into a new solver is
/// the same state, and the next iterations stay on it.
#[test]
fn a_gas_restarts_from_its_checkpoint_with_its_density() {
    let gas = gas_of(&setup(0.0, duct_boundaries(0.0, 0.0), json!({})));
    let speed = 0.4 * gas.sound_speed(T_IN);
    let st = setup(speed, duct_boundaries(speed, 3_000.0), json!({}));
    let mut a = FvSolver::new(&st, "Duct", duct_mesh(16, 4)).unwrap();
    for _ in 0..40 {
        a.flow.iterate();
    }
    a.sync_fields();
    let mut w = fluidcraft_case::Writer::new();
    a.save(&mut w);
    let mut b = FvSolver::new(&st, "Duct", duct_mesh(16, 4)).unwrap();
    b.load(&mut fluidcraft_case::Reader::new(w.finish()).unwrap()).unwrap();
    let mut after_reading = 0.0_f64;
    for name in ["Density", "Absolute pressure", "Mach number", "Temperature"] {
        let (x, y) = (field(&a, name), field(&b, name));
        let worst = x.iter().zip(&y).map(|(p, q)| (p - q).abs() / p.abs().max(1e-300)).fold(0.0, f64::max);
        assert!(worst < 1e-12, "{name} differs by {worst} after the restart");
        after_reading = after_reading.max(worst);
    }
    // both go on the same way
    for _ in 0..10 {
        a.flow.iterate();
        b.flow.iterate();
    }
    a.sync_fields();
    b.sync_fields();
    let (x, y) = (field(&a, "Density"), field(&b, "Density"));
    let worst = x.iter().zip(&y).map(|(p, q)| (p - q).abs() / p.abs()).fold(0.0, f64::max);
    // (the iteration's own memory, the limiter's start and the linear solvers' guesses, is not in the file)
    assert!(worst < 1e-7, "the density differs by {worst} ten iterations after the restart");
    println!("restart: worst relative difference {after_reading:.1e} right after reading, density {worst:.1e} ten iterations later");
}

/// A gas in time goes on from its restart file as if it had not stopped, to the last bit: the file has the density's
/// two levels before, which the next step's rate of change needs. (Without them that step took the change of mass by
/// Euler's formula and that of the momentum by the second-order one: a knock of pressure at every resume.)
#[test]
fn a_gas_in_time_goes_on_from_its_restart_file_as_if_it_had_not_stopped() {
    let gas = gas_of(&setup(0.0, duct_boundaries(0.0, 0.0), json!({})));
    let speed = 0.4 * gas.sound_speed(T_IN);
    // the outlet's pressure sends a wave up the duct
    let st = setup(speed, duct_boundaries(speed, 3_000.0), json!({"time": "transient"}));
    let make = || FvSolver::new(&st, "Duct", duct_mesh(32, 2)).unwrap();
    let go = |s: &mut FvSolver, steps: usize| (0..steps).for_each(|_| drop(fluidcraft_case::solver::step_coupled(s, &mut [], 1e-4, 6, 0.0).unwrap()));
    let mut a = make();
    go(&mut a, 6);
    let mut w = fluidcraft_case::Writer::new();
    a.save(&mut w);
    let mut b = make();
    b.load(&mut fluidcraft_case::Reader::new(w.finish()).unwrap()).unwrap();
    go(&mut a, 3);
    go(&mut b, 3);
    let worst = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
    let (p, q) = (field(&a, "Absolute pressure"), field(&b, "Absolute pressure"));
    println!("the pressures differ by {:.2e} Pa, in a wave of {:.0} Pa", worst(&p, &q), p.iter().fold(0.0_f64, |m, v| m.max(*v)) - p.iter().fold(f64::MAX, |m, v| m.min(*v)));
    let (da, db) = (a.flow.density.as_ref().unwrap(), b.flow.density.as_ref().unwrap());
    assert_eq!(p, q);
    assert_eq!(da.cells, db.cells);
    assert_eq!(da.mass_flux, db.mass_flux);
    assert_eq!(field(&a, "Temperature"), field(&b, "Temperature"));
}
