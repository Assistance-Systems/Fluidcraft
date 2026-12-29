// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a wall gives a fluid whose density or viscosity follows the temperature, with a turbulence
//! model: the heat and the friction the reports have are the ones of the equations, and a wall whose
//! sublayer is resolved conducts as the fluid at it does, however hot or cold it is.
//!
//! * A short channel whose lowest cells are thin (y⁺ below one) and whose highest are thick (y⁺ of some
//!   tens), each wall at a temperature, giving a heat flux or taking up heat from its surroundings, for
//!   air as an ideal gas (at low Mach number, and compressible), air of laws of the temperature, and an
//!   oil that thickens as it cools. At the thin cells the law of the wall is the conduction and the
//!   viscous shear themselves; at the thick ones it carries the heat and the shear, with the density at
//!   the wall. The heat of both walls is what the stream carries off.
//! * Water and oil heated and cooled by the walls of a long channel, whose viscosity changes three to
//!   seven times across the wall layer, against the correlation of Gnielinski (1976).

use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::{material, Material, Setup, SetupEdit};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::scalar::kader_t_plus;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// The channel's length, height and depth, m.
const SIZE: [f64; 3] = [0.1, 0.02, 0.05];
/// The temperature the stream comes in with, K.
const T_IN: f64 = 300.0;

/// A fluid of the test: its material, what it adds to the physics, the speed of the stream and the
/// temperature of the walls that have one.
struct Fluid {
    name: &'static str,
    material: Material,
    physics: Value,
    speed: f64,
    wall: f64,
}

fn fluids() -> Vec<Fluid> {
    let own = |name: &str, density: f64, viscosity: f64, thermal: Value, laws: Value| -> Material {
        serde_json::from_value(json!({"name": name, "density": density, "viscosity": viscosity, "thermal": thermal, "laws": laws})).unwrap()
    };
    let heat = json!({"specific_heat": 1005.0, "conductivity": 0.026, "expansion": 3.4e-3});
    let table = |points: Value| json!({"method": "table", "points": points});
    let correlation = json!({"method": "reference", "fluid": "air"});
    let laws = json!({"density": table(json!([[300.0, 1.18], [400.0, 0.88], [500.0, 0.71], [600.0, 0.59], [800.0, 0.44]])), "viscosity": correlation, "conductivity": correlation});
    let oil = json!({"specific_heat": 2000.0, "conductivity": 0.14, "expansion": 7e-4});
    let thickens = json!({"viscosity": table(json!([[270.0, 4.5e-3], [300.0, 9e-4], [330.0, 6e-4]]))});
    vec![
        Fluid { name: "an ideal gas", material: own("Gas", 1.18, 1.85e-5, heat.clone(), json!({})), physics: json!({"density": {"type": "ideal_gas"}}), speed: 6.0, wall: 600.0 },
        Fluid { name: "a compressible gas", material: material("Air").unwrap(), physics: json!({"equation_of_state": {"type": "ideal_gas"}}), speed: 6.0, wall: 600.0 },
        Fluid { name: "air of laws of the temperature", material: own("Real air", 1.18, 1.85e-5, heat, laws), physics: json!({}), speed: 6.0, wall: 600.0 },
        Fluid { name: "an oil that thickens as it cools", material: own("Oil", 900.0, 9e-4, oil, thickens), physics: json!({}), speed: 0.4, wall: 275.0 },
    ]
}

/// `f` in the channel with the thermal conditions `lower` and `upper` of its walls, run until the heat
/// stands still.
fn channel(f: &Fluid, lower: Value, upper: Value) -> FvSolver {
    let mut physics = json!({
        "name": "Stream", "phases": {"type": "single", "material": f.material.name}, "time": "steady",
        "turbulence": "k_omega_sst", "wall_treatment": "all_y_plus", "gravity": null,
        "initial": {"type": "uniform", "velocity": [f.speed, 0.0, 0.0]}, "energy": {"initial_temperature": T_IN}
    });
    f.physics.as_object().unwrap().iter().for_each(|(k, v)| physics[k] = v.clone());
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Channel", "physics": "Stream", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": f.speed, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": T_IN}},
                        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Lower", "surfaces": ["lower"], "type": "wall", "thermal": lower},
                        {"name": "Upper", "surfaces": ["upper"], "type": "wall", "thermal": upper}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::AddMaterial { material: f.material.clone() }).unwrap();
    s.resolve();
    // (the cells grow a hundredfold from the lower wall to the upper one)
    let mesh = BlockMesh::new([16, 20, 1], [0.0; 3], SIZE)
        .grading([1.0, 100.0, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "lower", PatchKind::Wall)
        .side(3, "upper", PatchKind::Wall)
        .side(4, "sides", PatchKind::Empty)
        .side(5, "sides", PatchKind::Empty)
        .build()
        .unwrap();
    let mut s = FvSolver::new(&s, "Channel", mesh).unwrap();
    for _ in 0..800 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    s.sync_fields();
    s
}

/// The largest differences of the wall fluxes of `s` from what the fluid at the wall gives (as fractions):
/// the reported heat and shear at the lower wall from conduction and viscous shear, those at the upper
/// wall from the law of the wall; and of the walls' heat from what the stream carries off.
struct Off {
    conduction: f64,
    viscous: f64,
    law_heat: f64,
    law_shear: f64,
    balance: f64,
    y_plus: [f64; 2],
}

fn compare(f: &Fluid, s: &FvSolver) -> Off {
    let flow = &s.flow;
    let m = &flow.m;
    let ni = m.n_internal();
    let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
    let t = flow.scalar_index("T").unwrap();
    let field = |name: &str| s.boundary_values(0, name).unwrap_or_else(|| panic!("no {name}")).to_vec();
    let (heat, shear, y_reported) = (field("Wall heat flux"), field("Wall shear stress"), field("Wall y+"));
    let cp = f.material.thermal.unwrap().specific_heat;
    // the viscosity and the conductivity of the fluid at `t` K (a compressible gas conducts with its Prandtl number)
    let compressible = flow.density.as_ref().and_then(|d| d.compressible);
    let at = |t: f64| {
        let mu = f.material.viscosity_at_temperature(t);
        (mu, compressible.map_or_else(|| f.material.conductivity_at_temperature(t).unwrap(), |c| mu * c.cp / c.prandtl))
    };
    let mut off = Off { conduction: 0.0, viscous: 0.0, law_heat: 0.0, law_shear: 0.0, balance: 0.0, y_plus: [0.0, f64::MAX] };
    let differs = |worst: &mut f64, got: f64, want: f64| *worst = worst.max((got / want - 1.0).abs());
    let wall = &flow.turbulence.as_ref().unwrap().wall;
    let mut given = 0.0;
    for (k, name) in ["lower", "upper"].iter().enumerate() {
        for face in m.mesh.patch(name).unwrap().faces() {
            let b = face - ni;
            let area = norm(sf[face]);
            let d = dot(m.delta[face], sf[face]) / area;
            let (tw, tc) = (flow.scalars[t].field.boundary[b], flow.scalars[t].field.cells[own[face]]);
            let (mu, k_w) = at(tw);
            let rho = flow.density.as_ref().map_or(f.material.density, |v| v.boundary[b] * v.rho_ref);
            let j = wall.position(b).unwrap();
            let (u_tau, y_plus) = (wall.u_tau[j], wall.y_plus[j]);
            let stress = norm([shear[3 * b], shear[3 * b + 1], shear[3 * b + 2]]);
            given += heat[b] * area;
            differs(&mut off.law_shear, stress, rho * u_tau * u_tau);
            if k == 0 {
                differs(&mut off.conduction, heat[b], k_w * (tw - tc) / d);
                differs(&mut off.viscous, stress, mu * flow.u[0].cells[own[face]] / d);
                off.y_plus[0] = off.y_plus[0].max(y_reported[b]);
            } else {
                // Kader's law of the fluid at the mean of its state at the wall and in the cell
                let (mu_c, k_c) = at(tc);
                let (mu_f, k_f) = (0.5 * (mu + mu_c), 0.5 * (k_w + k_c));
                let t_plus = kader_t_plus(y_plus * mu / mu_f, mu_f * cp / k_f);
                differs(&mut off.law_heat, heat[b], rho * cp * u_tau * (tw - tc) / t_plus);
                off.y_plus[1] = off.y_plus[1].min(y_reported[b]);
            }
            differs(&mut off.law_shear, y_reported[b], y_plus);
        }
    }
    let rho_ref = flow.density.as_ref().map_or(f.material.density, |v| v.rho_ref);
    differs(&mut off.balance, given, flow.scalar_outflow(t, &["inlet", "outlet"]) * rho_ref * cp);
    off
}

#[test]
fn a_wall_gives_the_heat_and_the_friction_that_its_report_has() {
    for f in fluids() {
        let away = f.wall - T_IN;
        let temperature = json!({"type": "temperature", "value": f.wall});
        // (as much heat as makes the walls about as hot, or cold, as the ones with a temperature)
        let (h, strong) = if f.speed < 1.0 { (4e3, 400.0) } else { (150.0, 25.0) };
        let flux = json!({"type": "heat_flux", "value": strong * away});
        let convection = json!({"type": "convection", "htc": h, "ambient": T_IN + 1.5 * away});
        for (lower, upper) in [(&temperature, &flux), (&flux, &convection), (&convection, &temperature)] {
            let s = channel(&f, lower.clone(), upper.clone());
            let off = compare(&f, &s);
            let t = &s.flow.scalars[s.flow.scalar_index("T").unwrap()].field.boundary;
            let span = t.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
            println!(
                "{} between a wall with a {} and one with a {}: y+ below {:.2} and above {:.0}, walls and ends {:.0} to {:.0} K; off by {:.1e} of the conduction, {:.1e} of the viscous shear, {:.1e} and {:.1e} of the law's heat and shear, heat balance {:.1e}",
                f.name,
                lower["type"].as_str().unwrap(),
                upper["type"].as_str().unwrap(),
                off.y_plus[0],
                off.y_plus[1],
                span.0,
                span.1,
                off.conduction,
                off.viscous,
                off.law_heat,
                off.law_shear,
                off.balance
            );
            assert!(off.y_plus[0] < 1.1 && off.y_plus[1] > 10.0, "{}: the wall cells are not the thin and the thick ones meant: y+ {:?}", f.name, off.y_plus);
            // measured: up to 9e-4 of a gas's conduction (Kader's law has left the straight line by that much at y+ of one), 2 % of
            // the oil's, whose Prandtl number is 64 at the wall; 1.5e-4, 7e-4, 6e-4 and 6e-4 of the others. With the reference
            // viscosity in the wall law's Prandtl number and no density in the reports: 1.0 to 1.4 of a gas's conduction (0.7 of a
            // compressible one's) and 3 to 4 of the oil's, up to 1.2 and 0.7 of the law's heat and shear, 0.3 of the balance.
            assert!(off.conduction < if f.speed < 1.0 { 0.03 } else { 2e-3 }, "{}: the wall in the sublayer is {} off the fluid's conduction", f.name, off.conduction);
            assert!(off.viscous < 1e-3, "{}: the shear in the sublayer is {} off the fluid's own", f.name, off.viscous);
            assert!(off.law_heat < 2e-3 && off.law_shear < 2e-3, "{}: the heat and the shear are {} and {} off the law of the wall", f.name, off.law_heat, off.law_shear);
            assert!(off.balance < 2e-3, "{}: the reported heat is {} off what the stream carries away", f.name, off.balance);
        }
    }
}

/// Nusselt number of developed turbulent flow at `re` and `pr` with the Prandtl number `pr_wall` at the wall: Gnielinski
/// (1976, *Int. Chem. Eng.* 16, 359–368), with the friction factor of Petukhov and the factor (Pr/Pr_w)^0.11 for liquids.
fn gnielinski(re: f64, pr: f64, pr_wall: f64) -> f64 {
    let f = (0.79 * re.ln() - 1.64).powi(-2) / 8.0;
    f * (re - 1000.0) * pr / (1.0 + 12.7 * f.sqrt() * (pr.powf(2.0 / 3.0) - 1.0)) * (pr / pr_wall).powf(0.11)
}

/// The Nusselt number (of the hydraulic diameter, four half heights) three quarters down a channel 1.6 m long and 0.01 m from its wall
/// at `t_wall` to its middle, ten cells across, where `fluid` comes in at `speed` and `t_in`; and Gnielinski's there.
fn developed(fluid: &Material, speed: f64, t_in: f64, t_wall: f64) -> (f64, f64, f64) {
    let (length, half, columns) = (1.6, 0.01, 40);
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Stream", "phases": {"type": "single", "material": fluid.name}, "time": "steady", "turbulence": "k_omega_sst", "wall_treatment": "all_y_plus", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [speed, 0.0, 0.0]}, "energy": {"initial_temperature": t_in}}],
        "regions": [{"name": "Channel", "physics": "Stream", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": t_in}},
                        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Wall", "surfaces": ["wall"], "type": "wall", "thermal": {"type": "temperature", "value": t_wall}},
                        {"name": "Middle", "surfaces": ["middle"], "type": "symmetry"}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::AddMaterial { material: fluid.clone() }).unwrap();
    s.resolve();
    let mesh = BlockMesh::new_2d(columns, 10, [0.0, 0.0], [length, half], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "middle", PatchKind::Symmetry)
        .build()
        .unwrap();
    let mut s = FvSolver::new(&s, "Channel", mesh).unwrap();
    for _ in 0..600 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let flow = &s.flow;
    let (cc, fc, vol) = (flow.m.mesh.cell_centres(), flow.m.mesh.face_centres(), flow.m.mesh.cell_volumes());
    let t = flow.scalar_index("T").unwrap();
    let there = |x: f64| (x / length * columns as f64) as usize == 3 * columns / 4;
    let (mut carried, mut stream) = (0.0, 0.0);
    for c in (0..cc.len()).filter(|&c| there(cc[c][0])) {
        carried += flow.u[0].cells[c] * vol[c] * flow.scalars[t].field.cells[c];
        stream += flow.u[0].cells[c] * vol[c];
    }
    let bulk = carried / stream;
    let cp = fluid.thermal.unwrap().specific_heat;
    let (_, q) = flow.scalar_wall_flux(t, &["wall"]).into_iter().find(|(f, _)| there(fc[*f][0])).unwrap();
    let state = |t: f64| (fluid.viscosity_at_temperature(t), fluid.conductivity_at_temperature(t).unwrap());
    let ((mu, k), (mu_w, k_w)) = (state(bulk), state(t_wall));
    let nusselt = q * fluid.density * cp / (t_wall - bulk) * 4.0 * half / k;
    let w = &flow.turbulence.as_ref().unwrap().wall;
    let y_plus = (0..w.faces.len()).find(|&j| there(fc[w.faces[j].face][0])).map(|j| w.y_plus[j]).unwrap();
    (nusselt, gnielinski(fluid.density * speed * 4.0 * half / mu, mu * cp / k, mu_w * cp / k_w), y_plus)
}

/// Water between 20 and 80 °C and an oil, heated and cooled, in cells whose first centre is in the log layer (y⁺ of 16 to
/// 100): the heat is within 20 % of the correlation. With the reference viscosity in the wall law's Prandtl number it was
/// 23 % and 25 % too low for the heated ones, 52 % and 72 % too high for the cooled.
#[test]
fn heated_and_cooled_liquids_give_the_heat_of_the_correlation() {
    let mut water = material("Water").unwrap();
    water.laws.viscosity = Some(serde_json::from_value(json!({"method": "reference", "fluid": "water"})).unwrap());
    let oil: Material = serde_json::from_value(json!({
        "name": "Oil", "density": 900.0, "viscosity": 9e-4, "thermal": {"specific_heat": 2000.0, "conductivity": 0.14, "expansion": 7e-4},
        "laws": {"viscosity": {"method": "table", "points": [[270.0, 4.5e-3], [285.0, 2.0e-3], [300.0, 9e-4], [330.0, 6e-4]]}}
    }))
    .unwrap();
    for (what, fluid, speed, t_in, t_wall) in [
        ("heated water", &water, 1.5, 293.15, 353.15),
        ("cooled water", &water, 1.0, 353.15, 293.15),
        ("heated oil", &oil, 3.0, 285.0, 330.0),
        ("cooled oil", &oil, 2.0, 300.0, 275.0),
    ] {
        let (got, want, y_plus) = developed(fluid, speed, t_in, t_wall);
        println!("{what}: Nusselt number {got:.0}, Gnielinski's {want:.0} ({:+.0} %), y+ {y_plus:.0}", 100.0 * (got / want - 1.0));
        assert!((got / want - 1.0).abs() < 0.2, "{what}: Nusselt number {got}, Gnielinski's {want}");
    }
}
