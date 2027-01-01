// SPDX-License-Identifier: AGPL-3.0-or-later
//! Fires as heat and smoke sources, through the case contract, on small 2D meshes:
//!
//! * a steady fire in a channel: the heat that leaves with the flow is (1 − χ_r) Q, the mass
//!   that leaves beyond what came in is the fuel, Q/ΔH_c, and the products leave as fast as the
//!   fire makes them;
//! * a transient fire in a room with a vent: the products in the room are exactly what the fire
//!   made, the room's mass gain and the vent's outflow add up to the fuel, the gas holds
//!   (1 − χ_r) Q t of heat, the fields (visibility, CO, FED, …) are there, and a checkpoint
//!   restart continues exactly;
//! * a burner takes the cells over it up to its flame height, and a t-squared fire burns at the
//!   mean of its curve over each step;
//! * smoke rises over a fire and gathers under the ceiling, and the run notes give its layer;
//! * the radiative part goes into P-1 and discrete-ordinates radiation: the radiation leaving
//!   through the walls and absorbed by the gas is what the gas emits plus χ_r Q;
//! * runs without fires give the same results as before, bit for bit.

mod golden;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

const T_AMB: f64 = 293.15;

/// A case with fire `fire` and boundaries `boundaries` in region "Room", resolved (the fire
/// brings heat, the ideal-gas density and gravity; gravity is given along −y for the 2D mesh).
fn case(time: &str, fire: Value, boundaries: Value, energy: Option<Value>) -> Setup {
    let mut physics = json!({"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                             "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                             "fires": [fire]});
    if let Some(e) = energy {
        physics["energy"] = e;
    }
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Room", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap();
    let changes = s.resolve();
    assert!(changes.iter().any(|(_, c)| c.field == "density"), "{changes:?}");
    let c = s.physics.by_name("Air").unwrap();
    assert!(c.energy.is_some() && c.density.is_variable());
    s
}

/// A 2D box mesh (0.1 m deep) with sides xmin, xmax, bottom, top.
fn mesh(nx: usize, ny: usize, size: [f64; 2], kinds: [PatchKind; 4]) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], size, 0.1).side(0, "xmin", kinds[0]).side(1, "xmax", kinds[1]).side(2, "bottom", kinds[2]).side(3, "top", kinds[3]).build().unwrap()
}

/// ρ_ref c_p of the run (air), J/(m³·K).
fn rho_cp(s: &FvSolver) -> f64 {
    s.flow.density.as_ref().unwrap().rho_ref * fluidcraft_case::species::library_gas("air").unwrap().properties.specific_heat
}

/// The products per kg of fuel of the default (C/VM2 design) fuel, and its heat of combustion.
fn design_fuel() -> (f64, f64) {
    let f =
        fluidcraft_case::fire::Fire::new("F", fluidcraft_case::fire::FireShape::Sphere { centre: [0.0; 3], radius: 1.0 }, fluidcraft_case::fire::HrrCurve::Constant { hrr: 1.0 });
    (f.products().unwrap().per_fuel(), f.fuel.heat_of_combustion.value)
}

/// A steady 2 kW fire on the floor of a channel with air at 1 m/s: what leaves is what the fire
/// put in.
#[test]
fn steady_fire_in_a_channel_balances_heat_and_mass() {
    let fire = json!({"name": "Fire", "shape": {"type": "box", "min": [0.9, 0.0, -1.0], "max": [1.1, 0.125, 1.0]},
                      "hrr": {"type": "constant", "hrr": 2000.0}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let setup = case("steady", fire, boundaries, None);
    let m = mesh(24, 8, [2.0, 0.5], [PatchKind::Patch, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall]);
    let mut s = FvSolver::new(&setup, "Room", m).unwrap();
    let mut last = None;
    for _ in 0..300 {
        last = Some(step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap());
    }
    let last = last.unwrap();
    println!("residuals {:?}", last.residuals);
    let open = ["xmin", "xmax"];
    let d = s.flow.density.as_ref().unwrap();
    let rho_ref = d.rho_ref;
    let net: f64 = open.iter().flat_map(|p| s.flow.m.mesh.patch(p).unwrap().faces()).map(|f| d.mass_flux[f]).sum();
    let t = s.flow.scalar_index("T").unwrap();
    let heat = rho_cp(&s) * (s.flow.scalar_outflow(t, &open) - T_AMB * net);
    let p = s.flow.scalar_index("Fire products mass fraction").unwrap();
    let products = rho_ref * s.flow.scalar_outflow(p, &open);
    let (per_fuel, dh) = design_fuel();
    let fuel = 2000.0 / dh;
    println!("heat out {heat:.2} W (fire 1300 W), mass out {:.4e} kg/s (fuel {fuel:.4e}), products {products:.4e} kg/s ({:.4e})", net * rho_ref, fuel * per_fuel);
    assert!((heat / 1300.0 - 1.0).abs() < 0.01, "heat {heat}");
    assert!((net * rho_ref / fuel - 1.0).abs() < 0.02, "mass {}", net * rho_ref);
    assert!((products / (fuel * per_fuel) - 1.0).abs() < 0.01, "products {products}");
    // the smoke's fields
    let fields = s.fields();
    let names: Vec<String> = fields.names(0).into_iter().map(|f| f.name).collect();
    for f in [
        "Temperature",
        "Soot mass fraction",
        "Smoke density",
        "Extinction coefficient",
        "Visibility",
        "CO concentration",
        "CO2 volume percent",
        "O2 volume percent",
        "Heat release rate per volume",
        "Fire products mass fraction",
    ] {
        assert!(names.iter().any(|n| n == f), "{f} missing from {names:?}");
    }
    assert!(!names.iter().any(|n| n == "Fractional effective dose"), "a steady run has no dose");
    let vis = fields.cell_values(0, "Visibility").unwrap();
    assert!(vis.iter().all(|v| *v > 0.0 && *v <= 30.0));
    let o2 = fields.cell_values(0, "O2 volume percent").unwrap();
    assert!(o2.iter().all(|x| *x <= 20.95 && *x > 15.0), "O2 from {:?}", o2.iter().cloned().fold(f64::MAX, f64::min));
    let lines = s.report_lines();
    println!("{lines:#?}");
    assert!(lines.iter().any(|l| l.starts_with("Fire Fire: heat release rate 2 kW")));
    assert!(lines.iter().any(|l| l.contains("hottest gas")));
}

/// The room of the transient tests: 2 m × 1 m, a vent on the right, walls elsewhere.
fn room(fire: Value, energy: Option<Value>) -> (Setup, impl Fn() -> PolyMesh) {
    let boundaries = json!([
        {"name": "Vent", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["xmin", "top"], "type": "wall"},
        {"name": "Floor", "surfaces": ["bottom"], "type": "wall"}]);
    let setup = case("transient", fire, boundaries, energy);
    (setup, || mesh(20, 10, [2.0, 1.0], [PatchKind::Wall, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall]))
}

/// Σ ρ V and Σ ρ Y V of scalar `i` (if any), kg; Σ ρ_ref c_p r (T − T∞) V, J.
fn contents(s: &FvSolver, i: Option<usize>) -> (f64, f64, f64) {
    let d = s.flow.density.as_ref().unwrap();
    let vol = s.flow.m.mesh.cell_volumes();
    let t = &s.flow.scalars[s.flow.scalar_index("T").unwrap()].field.cells;
    let (mut m, mut y, mut e) = (0.0, 0.0, 0.0);
    for c in 0..vol.len() {
        let rho = d.cells[c] * d.rho_ref;
        m += rho * vol[c];
        if let Some(i) = i {
            y += rho * s.flow.scalars[i].field.cells[c] * vol[c];
        }
        e += d.cells[c] * (t[c] - T_AMB) * vol[c];
    }
    (m, y, e * rho_cp(s))
}

/// What a BDF2 run (its first step BDF1) has gained over its steps, from the values `a` after
/// each step (a[0] at the start): (3 a_N − a_{N−1})/2 − (a_1 + a_0)/2, the sum of its discrete
/// time derivatives times Δt.
fn gained(a: &[f64]) -> f64 {
    let n = a.len() - 1;
    (3.0 * a[n] - a[n - 1]) / 2.0 - (a[1] + a[0]) / 2.0
}

/// A constant 1 kW fire in the room: products, mass and heat are what the fire put in, the
/// fields are there, and a restart continues exactly.
#[test]
fn transient_fire_in_a_room_puts_in_its_smoke_mass_and_heat() {
    use fluidcraft_case::checkpoint::{Reader, Writer};
    let fire = json!({"name": "Bin", "shape": {"type": "box", "min": [0.2, 0.0, -1.0], "max": [0.4, 0.1, 1.0]},
                      "hrr": {"type": "constant", "hrr": 1000.0}});
    let (setup, mesh) = room(fire, None);
    let mut a = FvSolver::new(&setup, "Room", mesh()).unwrap();
    let p = a.flow.scalar_index("Bin products mass fraction").unwrap();
    let vent: Vec<usize> = a.flow.m.mesh.patch("xmax").unwrap().faces().collect();
    let dt = 0.1;
    let (mut mass, mut heat, mut out) = (vec![], vec![], 0.0);
    let (m0, _, e0) = contents(&a, Some(p));
    mass.push(m0);
    heat.push(e0);
    for _ in 0..4 {
        step_coupled(&mut a, &mut [], dt, 30, 0.0).unwrap();
        let d = a.flow.density.as_ref().unwrap();
        out += vent.iter().map(|&f| d.mass_flux[f]).sum::<f64>() * d.rho_ref * dt;
        let (m, _, e) = contents(&a, Some(p));
        mass.push(m);
        heat.push(e);
    }
    let (per_fuel, dh) = design_fuel();
    let t = 0.4;
    let fuel = 1000.0 / dh * t;
    let (_, products, _) = contents(&a, Some(p));
    println!(
        "products {products:.6e} kg ({:.6e}), mass gained {:.4e} + out {out:.4e} kg (fuel {fuel:.4e}), heat {:.2} J ({})",
        fuel * per_fuel,
        gained(&mass),
        gained(&heat),
        650.0 * t
    );
    assert!((products / (fuel * per_fuel) - 1.0).abs() < 1e-5, "products {products}");
    assert!(((gained(&mass) + out) / fuel - 1.0).abs() < 0.02, "mass {}", gained(&mass) + out);
    assert!((gained(&heat) / (650.0 * t) - 1.0).abs() < 0.01, "heat {}", gained(&heat));
    // fields
    let fields = a.fields();
    let names: Vec<String> = fields.names(0).into_iter().map(|f| f.name).collect();
    assert!(names.iter().any(|n| n == "Fractional effective dose"), "{names:?}");
    let fed = fields.cell_values(0, "Fractional effective dose").unwrap();
    assert!(fed.iter().all(|x| *x >= 0.0) && fed.iter().any(|x| *x > 0.0));
    let co = fields.cell_values(0, "CO concentration").unwrap();
    assert!(co.iter().cloned().fold(0.0, f64::max) > 10.0);
    let lines = a.report_lines();
    println!("{lines:#?}");
    assert!(lines.iter().any(|l| l.contains("MJ released so far")));
    assert!(lines.iter().any(|l| l.contains("lowest visibility")));
    // a restart continues exactly
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    let ia = step_coupled(&mut a, &mut [], dt, 30, 0.0).unwrap();
    let mut b = FvSolver::new(&setup, "Room", mesh()).unwrap();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    let ib = step_coupled(&mut b, &mut [], dt, 30, 0.0).unwrap();
    assert_eq!(ia.outer_iters, ib.outer_iters);
    let diff = |p: &[f64], q: &[f64]| p.iter().zip(q).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(diff(&a.flow.u[1].cells, &b.flow.u[1].cells) < 1e-12);
    assert!(diff(&a.flow.scalars[p].field.cells, &b.flow.scalars[p].field.cells) < 1e-12);
    let (fa, fb) = (a.fields().cell_values(0, "Fractional effective dose").unwrap(), b.fields().cell_values(0, "Fractional effective dose").unwrap());
    assert!(diff(&fa, &fb) < 1e-15);
}

/// A burner on the floor with a flame 0.2 m tall heats the two rows of cells over it; a
/// t-squared fire burns at the mean of its curve over each step.
#[test]
fn burner_cells_and_t_squared_steps() {
    let fire = json!({"name": "Pool", "shape": {"type": "burner", "boundary": "Floor", "flame_height": 0.2},
                      "hrr": {"type": "t_squared", "growth": "ultra_fast", "peak": 5e5}, "fuel": {"preset": "heptane"}});
    let (setup, mesh) = room(fire, None);
    let mut s = FvSolver::new(&setup, "Room", mesh()).unwrap();
    let dt = 0.5;
    for _ in 0..3 {
        step_coupled(&mut s, &mut [], dt, 10, 0.0).unwrap();
    }
    let fields = s.fields();
    let q = fields.cell_values(0, "Heat release rate per volume").unwrap();
    let cc = s.flow.m.mesh.cell_centres();
    let hot: Vec<usize> = (0..q.len()).filter(|&c| q[c] > 0.0).collect();
    assert_eq!(hot.len(), 40, "two rows of 20 cells");
    assert!(hot.iter().all(|&c| cc[c][1] < 0.2));
    // the third step, 1.0 to 1.5 s: the mean of α t² over it
    let alpha = fluidcraft_case::fire::Growth::UltraFast.alpha();
    let mean = alpha * (1.5f64.powi(3) - 1.0) / 3.0 / dt;
    let vol = s.flow.m.mesh.cell_volumes();
    let total: f64 = hot.iter().map(|&c| q[c] * 1e3 * vol[c]).sum();
    assert!((total / mean - 1.0).abs() < 1e-9, "{total} against {mean}");
    let lines = s.report_lines();
    assert!(lines.iter().any(|l| l.contains("burner of") && l.contains("flame 0.20 m")), "{lines:#?}");
    // the floor burner runs up to the vent: its fixed pressure acts on the flames
    assert!(lines.iter().any(|l| l.contains("opening Vent is 0.00 m from the fire")), "{lines:#?}");
}

/// A 1 kW fire on the floor of the room fills it with smoke from the ceiling down: after 3 s the
/// gas under the ceiling is warmer than near the floor, the warmest gas outside the fire is over
/// it, and the run notes give a smoke layer between the floor and the ceiling (Janssens & Tran).
#[test]
fn smoke_rises_over_the_fire_and_gathers_under_the_ceiling() {
    let fire = json!({"name": "Bin", "shape": {"type": "box", "min": [0.6, 0.0, -1.0], "max": [0.8, 0.1, 1.0]},
                      "hrr": {"type": "constant", "hrr": 1000.0}});
    let (setup, mesh) = room(fire, None);
    let mut s = FvSolver::new(&setup, "Room", mesh()).unwrap();
    for _ in 0..30 {
        step_coupled(&mut s, &mut [], 0.1, 20, 0.0).unwrap();
    }
    let t = s.flow.scalars[s.flow.scalar_index("T").unwrap()].field.cells.clone();
    let cc = s.flow.m.mesh.cell_centres();
    let q = s.fields().cell_values(0, "Heat release rate per volume").unwrap();
    // the mean temperature of a row of cells outside the fire
    let row = |y: f64| {
        let v: Vec<f64> = (0..t.len()).filter(|&c| q[c] == 0.0 && (cc[c][1] - y).abs() < 1e-6).map(|c| t[c]).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let (top, bottom) = (row(0.95), row(0.05));
    println!("under the ceiling {top:.2} K, at the floor {bottom:.2} K");
    assert!(top > bottom + 3.0, "under the ceiling {top} K, at the floor {bottom} K");
    let hottest = (0..t.len()).filter(|&c| q[c] == 0.0).max_by(|&a, &b| t[a].total_cmp(&t[b])).unwrap();
    assert!((cc[hottest][0] - 0.7).abs() < 0.35, "the warmest gas is at {:?}", cc[hottest]);
    let lines = s.report_lines();
    println!("{lines:#?}");
    let layer = lines.iter().find(|l| l.contains("smoke layer") && l.contains("above the floor")).unwrap_or_else(|| panic!("no smoke layer in {lines:#?}"));
    let h: f64 = layer.split("smoke layer ").nth(1).and_then(|r| r.split(' ').next()).and_then(|x| x.parse().ok()).unwrap();
    assert!(h > 0.0 && h < 1.0, "{layer}");
}

/// The radiative part enters the radiation: with P-1 and with discrete ordinates, the radiation
/// that leaves through the walls plus what the gas absorbs beyond its own emission is χ_r Q.
#[test]
fn the_radiative_fraction_goes_into_the_radiation() {
    for model in ["p1", "discrete_ordinates"] {
        let fire = json!({"name": "Bin", "shape": {"type": "box", "min": [0.2, 0.0, -1.0], "max": [0.4, 0.1, 1.0]},
                          "hrr": {"type": "constant", "hrr": 1000.0}, "radiative_fraction": 0.3});
        let energy = json!({"initial_temperature": T_AMB, "radiation": {"model": model, "absorption": 0.5, "order": 4}});
        let (setup, mesh) = room(fire, Some(energy));
        let mut s = FvSolver::new(&setup, "Room", mesh()).unwrap();
        let t = s.flow.scalars[s.flow.scalar_index("T").unwrap()].field.cells.clone();
        let flow = &mut s.flow;
        let m = &flow.m;
        let rc = flow.radiation.as_mut().unwrap();
        let tw = rc.t_wall.iter().map(|x| if x.is_finite() { *x } else { T_AMB }).collect::<Vec<f64>>();
        rc.radiation.solve(m, &t, &tw);
        let r = &rc.radiation;
        let vol = m.mesh.cell_volumes();
        // ∫ ∇·q dV = −(net radiation into the fluid through the boundaries), and
        // ∇·q = κ (4σT⁴ − G) + e: so the sources e add up to −P_b − Σ κ (4σT⁴ − G) V
        let own: f64 = r.heat_source(&t).iter().zip(vol).map(|(h, v)| h * v).sum();
        let emitted = -r.boundary_power(m) + own;
        println!("{model}: fire's radiation {emitted:.3} W (300 W)");
        assert!((emitted / 300.0 - 1.0).abs() < 2e-3, "{model}: {emitted}");
        assert!(s.report_lines().iter().any(|l| l.contains("into the radiation")));
    }
}

fn quiet_mesh() -> PolyMesh {
    BlockMesh::new_2d(12, 6, [0.0, 0.0], [1.2, 0.6], 0.1)
        .side(0, "xmin", PatchKind::Wall)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// A room without a fire: a hot floor and a vent, with `extra` merged into the physics.
fn quiet_room(time: &str, extra: Value) -> Setup {
    let mut physics = json!({"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                             "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}});
    for (k, v) in extra.as_object().unwrap() {
        physics[k] = v.clone();
    }
    serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Room", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Vent", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["xmin", "top"], "type": "wall"},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall", "thermal": {"type": "temperature", "value": 400.0}}]}]
    }))
    .unwrap()
}

/// FNV-1a over the bits of every cell and boundary field the solver shows.
fn fingerprint(s: &FvSolver) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    let f = s.fields();
    // the Courant number every run in time shows, and the wall shear stress in the wall cells
    // (for the skin friction coefficient), shown since these fingerprints were taken, are left
    // out: the solver works them out from the same state, the time step and the wall shear on
    // the boundary faces, which stays in
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&f.cell_values(0, &info.name).unwrap());
    }
    // (less what it shows on the faces for reports, which it works out from the same state)
    for info in f.boundary_names(0).into_iter().filter(|i| !golden::for_reports(&i.name)) {
        eat(&f.boundary_values(0, &info.name).unwrap());
    }
    h
}

fn run_quiet(mut setup: Setup, steps: usize, dt: f64, outer: usize) -> u64 {
    setup.resolve();
    let mut s = FvSolver::new(&setup, "Room", quiet_mesh()).unwrap();
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], dt, outer, 0.0).unwrap();
    }
    fingerprint(&s)
}

/// Ideal-gas density with P-1 and with discrete-ordinates radiation (transient), Boussinesq
/// buoyancy (steady), and a helium mixture (transient).
fn fingerprints_without_fires() -> [u64; 4] {
    let p1 = quiet_room("transient", json!({"density": {"type": "ideal_gas"}, "energy": {"initial_temperature": 293.15, "radiation": {"model": "p1", "absorption": 0.5}}}));
    let dom = quiet_room(
        "transient",
        json!({"density": {"type": "ideal_gas"}, "energy": {"initial_temperature": 293.15, "radiation": {"model": "discrete_ordinates", "order": 4, "absorption": 0.5}}}),
    );
    let bq = quiet_room("steady", json!({"density": {"type": "boussinesq"}, "energy": {"initial_temperature": 293.15, "buoyancy": true}}));
    let he = quiet_room(
        "transient",
        json!({"density": {"type": "ideal_gas"}, "species": {"components": [{"gas": "helium", "initial": 0.01}]}, "energy": {"initial_temperature": 293.15}}),
    );
    [run_quiet(p1, 3, 0.05, 8), run_quiet(dom, 2, 0.05, 6), run_quiet(bq, 20, 1.0, 1), run_quiet(he, 3, 0.05, 8)]
}

/// The fingerprints of these runs before fires went in (computed with the code of 41b6370 on
/// the reference machine's floating point, see `golden/mod.rs`; the linear solvers reduce in
/// fixed chunks, so they do not depend on the thread count).
///
/// Taken again on 2026-12-24. The three rooms of ideal gas (they were 6959197255862917776,
/// 10180743666808408915 and, with helium, 7255480831422893532), when the reported wall shear stress and
/// y+ took the density of the gas at the wall: every other field was the same to the last bit. The
/// steady room (10432509133968047086), when the temperature was kept between what is round each cell
/// (`ops::transport_bounded`).
/// All four were taken again on 2026-12-25 (they were 5304819163337159511, 3215299968587736508,
/// 165935532037981994 and 12803928897614885740). The three in time, when the face fluxes took in what
/// the iterations of a step hold back, and kept what they have over the interpolated velocity for a
/// time that goes by the flow and not by the step: the speeds of the two rooms of ideal gas moved by up
/// to 1 %, and those of the helium mixture, 0.1 mm/s after these few steps, by up to 6 %. In the steady
/// room every field is the same within 10⁻⁹ of itself.
/// All four were taken again on 2027-01-01 (they were 534981467122291155, 4132008622585473014,
/// 15409246446239353940 and 3274305479098177483), when air that weighs came to be held by the pressure
/// through the faces of its cells, still air started from the balance at rest, what comes in through an
/// opening came from still surroundings, and the pressure on a wall came to count what the air beside
/// it does. In the three in time every field is within 3 % of what it was. In the steady room, over a
/// floor of 400 K, the air ran away: it was at 227 m/s after these twenty iterations and at 16 m/s
/// after four hundred. Now it goes at 1.7 m/s here and at 1.75 after eight hundred.
const WITHOUT_FIRES: [u64; 4] = [4208533989866194904, 9142180587781343282, 14914039331877738902, 7199650678259524268];

/// Runs without fires (ideal gas with P-1 and with discrete-ordinates radiation, Boussinesq,
/// a helium mixture) give the same results as before, bit for bit. Where the maths library is
/// not the reference machine's they give the same results twice.
#[test]
fn runs_without_fires_are_unchanged_bit_for_bit() {
    let now = fingerprints_without_fires();
    println!("fingerprints: {now:?}");
    golden::check("runs without fires", now, WITHOUT_FIRES, fingerprints_without_fires);
}
