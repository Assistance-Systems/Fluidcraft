// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the reports say that flows into a duct is what they say that flows out of it, for every solver and every kind of density:
//! the mass and the volume through a boundary are the solver's own (`api::surface_reports`), not made again from the velocity on the
//! face and the density of the cell beside it. So is the temperature on a wall.

use fluidcraft_api::{execute, Session};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// The sides of the duct, one boundary each, for a free surface asks that a wall with slip is plane.
const SIDES: [&str; 4] = ["left", "right", "floor", "lid"];

/// A duct of 1 m × 0.2 m × 0.2 m between the boundaries `in` and `out`, on an imported mesh, and a folder of its own to run in (the tests run side by side, and two of
/// them have the same kind of flow).
struct Duct {
    s: Session,
    dir: std::path::PathBuf,
}

impl Duct {
    fn new(name: &str, shape: CellShape, method: Value) -> Duct {
        static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("fluidcraft-balance-{}-{}-{n}", name.replace(' ', "-"), std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mesh = BlockMesh::new([15, 4, 4], [0.0; 3], [1.0, 0.2, 0.2]).shape(shape);
        let mesh = mesh.side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
        let mesh = SIDES.iter().zip(2..).fold(mesh, |m, (name, k)| m.side(k, name, PatchKind::Wall)).build().unwrap();
        let folder = dir.join("polyMesh");
        std::fs::create_dir_all(&folder).unwrap();
        fluidcraft_mesh::foam::write(&folder, &mesh).unwrap();
        let mut d = Duct { s: Session::default(), dir };
        d.ok("case.set", json!({"speed": 1.0, "out": d.dir.join("out")}));
        d.ok("mesh.import", json!({"path": folder, "unit": "m", "name": "Duct"}));
        d.ok("solver.set", json!({ "method": method }));
        d.ok("solver.use_mesh", json!({"mesh": "Duct"}));
        d.ok("boundary.type", json!({"region": d.region(), "name": "in", "type": "inlet"}));
        d.ok("boundary.type", json!({"region": d.region(), "name": "out", "type": "outlet"}));
        d
    }

    fn ok(&mut self, command: &str, params: Value) -> Value {
        execute(&mut self.s, command, params).unwrap_or_else(|e| panic!("{command}: {e:?}")).json
    }

    fn region(&self) -> String {
        self.s.case.setup.regions.0[0].name.clone()
    }

    fn physics(&self) -> String {
        self.s.case.setup.physics.0[0].name.clone()
    }

    /// Set something of the physics.
    fn set(&mut self, command: &str, mut params: Value) {
        params["physics"] = json!(self.physics());
        self.ok(command, params);
    }

    /// Change the physics itself.
    fn with_physics(&mut self, mut params: Value) {
        params["name"] = json!(self.physics());
        self.ok("physics.set", params);
    }

    /// Set something of the boundary `name`.
    fn on(&mut self, command: &str, name: &str, mut params: Value) {
        params["region"] = json!(self.region());
        params["name"] = json!(name);
        self.ok(command, params);
    }

    /// Set something of all four sides of the duct.
    fn on_the_sides(&mut self, command: &str, params: Value) {
        for side in SIDES {
            self.on(command, side, params.clone());
        }
    }

    /// Runs `steps` steps, and gives what the reports say of the boundaries `in` and `out`.
    fn flows(mut self, steps: usize) -> Flows {
        for b in ["in", "out"] {
            for statistic in ["mass_flow", "volume_flow"] {
                self.ok("report.add", json!({"report": {"name": format!("{statistic} {b}"), "type": "surface", "statistic": statistic, "parts": [b]}}));
            }
        }
        let v = self.run(steps);
        // (what flows is positive out of the fluid)
        let [mass, volume] = ["mass_flow", "volume_flow"].map(|s| [-v(&format!("{s} in")), v(&format!("{s} out"))]);
        Flows { mass, volume }
    }

    /// Runs `steps` steps, and gives what a report says at the end, by its name.
    fn run(mut self, steps: usize) -> impl Fn(&str) -> f64 {
        for c in self.s.case.stopping.iter().map(|c| c.name.clone()).collect::<Vec<_>>() {
            self.ok("object.delete", json!({"kind": "stop", "name": c}));
        }
        self.ok("stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": steps}}));
        let check = self.ok("case.check", json!({}));
        assert_eq!(check["can_run"], true, "{check}");
        self.ok("run.start", json!({}));
        let end = self.ok("run.status", json!({"wait_s": 300, "until_end": true}));
        assert_eq!(end["state"], "finished", "{end}");
        let r = self.ok("report.get", json!({}));
        let _ = std::fs::remove_dir_all(&self.dir);
        move |name| r["reports"][name]["latest"].as_f64().unwrap_or(f64::NAN)
    }
}

/// What flows in and what flows out, by the reports: kg/s and m³/s.
#[derive(Debug)]
struct Flows {
    mass: [f64; 2],
    volume: [f64; 2],
}

/// How much more flows out than in, as a share of what flows in.
fn more([came, left]: [f64; 2]) -> f64 {
    left / came - 1.0
}

/// Runs the duct with one of the kinds of flow of [`duct`] on every shape of cell.
fn on_every_shape(kind: &str, steps: usize) -> Vec<(CellShape, Flows)> {
    let shapes = [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly];
    let runs = shapes.map(|shape| (shape, duct(kind, shape).flows(steps)));
    for (shape, f) in &runs {
        println!("{kind}, {shape:?}: {:.6} kg/s in, {:+.1e} more out; {:.6} m³/s in, {:+.1e} more out", f.mass[0], more(f.mass), f.volume[0], more(f.volume));
    }
    runs.into()
}

/// The duct with one kind of flow in it.
fn duct(kind: &str, shape: CellShape) -> Duct {
    let rans = |time: &str| json!({"method": "fv_rans", "time": time, "turbulence": "laminar"});
    let heated = |density: Value| {
        let mut d = Duct::new(kind, shape, rans("steady"));
        d.set("energy.set", json!({"energy": {"initial_temperature": 300.0}}));
        d.on_the_sides("boundary.thermal", json!({"thermal": {"type": "temperature", "value": 600.0}}));
        d.on("boundary.thermal", "in", json!({"thermal": {"type": "temperature", "value": 300.0}}));
        d.set("density.set", json!({ "density": density }));
        d
    };
    let water = json!({"type": "single", "material": "Water"});
    match kind {
        "constant" => Duct::new(kind, shape, rans("steady")),
        "boussinesq" => heated(json!({"type": "boussinesq"})),
        "ideal gas" => heated(json!({"type": "ideal_gas", "reference_pressure": 101325.0})),
        "polynomial" => heated(json!({"type": "polynomial", "coefficients": [2.4, -4e-3, 2e-6]})),
        "gas on the pressure-based solver" => {
            let mut d = Duct::new(kind, shape, rans("steady"));
            d.ok("case.set", json!({"speed": 60.0}));
            d.with_physics(json!({"equation_of_state": {"type": "ideal_gas"}}));
            d.on_the_sides("boundary.thermal", json!({"thermal": {"type": "temperature", "value": 600.0}}));
            d
        }
        "gas on the density-based solver" => {
            let mut d = Duct::new(kind, shape, json!({"method": "fv_density", "flux": "hllc"}));
            d.on("boundary.type", "in", json!({"type": "free_stream"}));
            d
        }
        "sand in water" => {
            let mut d = Duct::new(kind, shape, rans("transient"));
            d.with_physics(json!({"time": "transient", "phases": water}));
            d.set("mixture.set", json!({"mixture": {"diameter": 1e-4, "dispersed": {"type": "particles", "name": "sand", "density": 2650.0}, "initial": 0.05}}));
            d
        }
        "bubbles in water" => {
            let mut d = Duct::new(kind, shape, rans("transient"));
            d.with_physics(json!({"time": "transient", "phases": water, "gravity": [0.0, 0.0, -9.81]}));
            d.set("eulerian.set", json!({"eulerian": {"phases": [{"name": "bubbles", "material": {"type": "bubbles", "gas": "Air"}, "diameter": 0.004, "initial": 0.05}]}}));
            d
        }
        // (the water is as high at both ends, and nothing holds the stream back, so it goes on as it starts)
        "water under air" => {
            let mut d = Duct::new(kind, shape, rans("transient"));
            let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air", "compressible_gas": false});
            d.with_physics(json!({"time": "transient", "gravity": [0.0, 0.0, -9.81], "phases": phases, "initial": {"type": "calm_water", "level": 0.1}}));
            d.on("boundary.water_level", "in", json!({"level": 0.1}));
            d.on("boundary.set", "out", json!({"kind": {"type": "calm_sea", "level": 0.1, "pressure": 0.0}}));
            d.on_the_sides("boundary.type", json!({"type": "slip_wall"}));
            d
        }
        _ => panic!("no kind called {kind}"),
    }
}

/// A fluid whose density does not change.
#[test]
fn as_much_mass_and_volume_flow_out_as_in() {
    for kind in ["constant", "boussinesq"] {
        for (shape, f) in on_every_shape(kind, 150) {
            assert!(more(f.mass).abs() < 1e-6 && more(f.volume).abs() < 1e-6, "{kind}, {shape:?}: {f:?}");
        }
    }
}

/// A fluid that the walls warm keeps its mass and takes more room.
#[test]
fn a_fluid_that_is_warmed_flows_out_with_its_mass_and_more_volume() {
    for kind in ["ideal gas", "polynomial", "gas on the pressure-based solver"] {
        for (shape, f) in on_every_shape(kind, 150) {
            assert!(more(f.mass).abs() < 1e-5 && more(f.volume) > 0.0, "{kind}, {shape:?}: {f:?}");
        }
    }
}

#[test]
fn a_gas_on_the_density_based_solver_flows_out_with_its_mass() {
    for (shape, f) in on_every_shape("gas on the density-based solver", 600) {
        assert!(more(f.mass).abs() < 1e-6, "{shape:?}: {f:?}");
    }
}

/// Several fluids in time. (The bubbles rise and gather under the lid as they go, and it takes 300 steps before as many go out as come in.)
#[test]
fn mixtures_and_free_surfaces_flow_out_with_their_mass() {
    for (kind, steps) in [("sand in water", 100), ("bubbles in water", 300), ("water under air", 60)] {
        for (shape, f) in on_every_shape(kind, steps) {
            assert!(more(f.mass).abs() < 1e-3 && more(f.volume).abs() < 1e-3, "{kind}, {shape:?}: {f:?}");
        }
    }
}

/// A wall that gives off heat is warmer than the fluid in the cells beside it, by what it takes to send the heat through the half of a cell. A report on the wall gave the
/// temperature of those cells.
#[test]
fn a_report_on_a_warm_wall_gives_the_temperature_of_the_wall() {
    let mut d = duct("constant", CellShape::Hex);
    d.set("energy.set", json!({"energy": {"initial_temperature": 300.0}}));
    d.on("boundary.thermal", "floor", json!({"thermal": {"type": "heat_flux", "value": 100.0}}));
    for (name, field) in [("floor", "Temperature"), ("its own", "Wall temperature")] {
        d.ok("report.add", json!({"report": {"name": name, "type": "surface", "statistic": "minimum", "field": field, "parts": ["floor"]}}));
    }
    let air = d.region();
    d.ok("report.add", json!({"report": {"name": "warmest air", "type": "volume", "statistic": "maximum", "field": "Temperature", "parts": [air]}}));
    let of_air = d.s.case.setup.material("Air").unwrap().thermal.unwrap().conductivity;
    let v = d.run(150);
    let (floor, own, air) = (v("floor"), v("its own"), v("warmest air"));
    println!("the floor {floor:.2} K, its own temperature {own:.2} K, the warmest air {air:.2} K");
    // (at the front of the duct, where the air beside the floor is as it came in, with the half of a cell 25 mm high)
    let sends = 100.0 * 0.025 / of_air;
    assert!((floor - own).abs() < 1e-6 && (floor - 300.0 - sends).abs() < 0.1 * sends, "{floor} K, {own} K, and {sends} K to send the heat");
    assert!(floor > air, "the coldest place on the floor has {floor} K, the warmest air {air} K");
}
