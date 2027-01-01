// SPDX-License-Identifier: AGPL-3.0-or-later
//! Every setting of a case does something in every run, or the check says that it does not.
//!
//! A case holds the same settings whichever solver runs it, and each solver reads its own part of them. Here every
//! setting is made alone, in a run of every solver on a tiny mesh, and must do one of these: change the run, stop it
//! with an error of the check before it starts, or be told by the check as left out. What is left is harmless and
//! stands in [`HARMLESS`] with the reason. A run that stops at its start after a check that found nothing fails the
//! test too, and so do a run that does not stop where the check says it will, and a setting that changes the run though
//! the check says it is left out. The fix of every error and message that a setting brings out is taken as well: it must
//! take that message away, and the fixes of the errors must lead to a case that runs. And who gets the report of the run
//! must see it there: a setting that changes the run changes what the report says of the case ([`UNSAID`] has the few that
//! do not, with the reason).
//!
//! A new setting goes into [`settings`] and a new solver into [`Kind`]; [`every_command_of_the_setup_is_tried`] finds a
//! new command that is in neither [`settings`] nor [`ELSEWHERE`]. `--nocapture` prints what each setting did.

use fluidcraft::case::Case;
use fluidcraft_api::fv::{self, FvJob};
use fluidcraft_api::run::{RunEvent, RunRequest};
use fluidcraft_api::session::Part;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::eulerian::{DragLaw, Interaction, PairKind};
use fluidcraft_case::setup::material;
use serde_json::{json, Value};
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::path::{Path, PathBuf};

/// A solver with a kind of flow.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Laminar,
    Turbulent,
    Transient,
    Eddies,
    Gas,
    GasTransient,
    FreeSurface,
    FreeSurfaceSst,
    TwoFluid,
    TwoFluidSst,
    DensityBased,
    DensityBasedSst,
    DensityBasedInviscid,
    DensityBasedTransient,
    Lattice,
}
use Kind::*;

const KINDS: [Kind; 15] = [
    Laminar,
    Turbulent,
    Transient,
    Eddies,
    Gas,
    GasTransient,
    FreeSurface,
    FreeSurfaceSst,
    TwoFluid,
    TwoFluidSst,
    DensityBased,
    DensityBasedSst,
    DensityBasedInviscid,
    DensityBasedTransient,
    Lattice,
];

impl Kind {
    fn free_surface(self) -> bool {
        matches!(self, FreeSurface | FreeSurfaceSst)
    }

    fn two_fluid(self) -> bool {
        matches!(self, TwoFluid | TwoFluidSst)
    }

    fn density_based(self) -> bool {
        matches!(self, DensityBased | DensityBasedSst | DensityBasedInviscid | DensityBasedTransient)
    }

    /// The density follows the pressure.
    fn gas(self) -> bool {
        self.density_based() || matches!(self, Gas | GasTransient)
    }

    fn water(self) -> bool {
        self.free_surface() || self.two_fluid()
    }

    fn in_time(self) -> bool {
        self.water() || matches!(self, Transient | Eddies | GasTransient | DensityBasedTransient)
    }

    fn steady(self) -> bool {
        !self.in_time() && self != Lattice
    }

    fn turbulence(self) -> &'static str {
        match self {
            Turbulent | Transient | FreeSurfaceSst | TwoFluidSst | DensityBasedSst => "k_omega_sst",
            Eddies => "les",
            DensityBasedInviscid => "inviscid",
            _ => "laminar",
        }
    }

    /// No turbulence model.
    fn smooth(self) -> bool {
        matches!(self.turbulence(), "laminar" | "inviscid")
    }
}

/// A command with its parameters.
type Edit = (&'static str, Value);

/// One setting: the edits that make it, after those it needs to mean anything (heat for a wall's temperature).
struct Setting {
    name: &'static str,
    needs: Vec<Edit>,
    edits: Vec<Edit>,
}

/// `more` with the fields of `base` in front.
fn with(base: Value, more: Value) -> Value {
    let mut j = base;
    j.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
    j
}

/// A command on boundary `name`.
fn on(command: &'static str, name: &str, more: Value) -> Edit {
    (command, with(json!({"region": "Tunnel", "name": name}), more))
}

/// The type of boundary `name`.
fn kind_of(name: &str, kind: Value) -> Edit {
    on("boundary.set", name, json!({"kind": kind}))
}

/// The number `field` of boundary `name` follows `expression`.
fn follows(name: &str, field: &str, expression: &str) -> Edit {
    on("boundary.function", name, json!({"field": field, "expression": expression}))
}

/// `physics.set` on the physics.
fn physics(more: Value) -> Edit {
    ("physics.set", with(json!({"name": "Fluid"}), more))
}

/// A command that names the physics it is for.
fn of(command: &'static str, more: Value) -> Edit {
    (command, with(json!({"physics": "Fluid"}), more))
}

fn value(node: &str, field: &str, value: Value) -> Edit {
    ("value.set", json!({"node": node, "field": field, "value": value}))
}

fn zone(shape: Value, model: Value) -> Edit {
    ("zone.add", json!({"region": "Tunnel", "zone": {"name": "Zone", "shape": shape, "model": model}}))
}

/// Every setting, as made in a run of `kind`. `dir` holds the files some of them read.
fn settings(kind: Kind, dir: &Path) -> Vec<Setting> {
    let file = |name: &str, text: &str| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path
    };
    let table = |name: &str, text: &str| ("table.import", json!({"path": file(&format!("{name}.csv"), text), "name": name}));
    let fluid = if kind.water() { "Water" } else { "Air" };
    let heat = of("energy.set", json!({"energy": {"initial_temperature": 293.15}}));
    let hot = on("boundary.thermal", "Ground", json!({"thermal": {"type": "temperature", "value": 350.0}}));
    let weight = physics(json!({"gravity": [0.0, 0.0, -9.81]}));
    let dye = |more: Value| of("scalar.add", json!({"scalar": with(json!({"name": "dye", "diffusivity": 1e-5, "initial": 0.1}), more)}));
    let dye_in = on("boundary.scalar", "Inlet", json!({"scalar": "dye", "value": 0.7}));
    let radiation = of("radiation.set", json!({"radiation": {"model": "p1", "absorption": 0.5}}));
    let sun = of(
        "solar.set",
        json!({"solar": {"irradiance": {"type": "fixed", "direct_normal": 800.0, "diffuse_horizontal": 100.0}, "sun": {"type": "direction", "towards_sun": [0.0, 0.0, 1.0]}, "up": [0.0, 0.0, 1.0]}}),
    );
    let total_pressure = |more: Value| kind_of("Inlet", with(json!({"type": "total_pressure_inlet", "total_pressure": 50.0}), more));
    let block = json!({"type": "box", "min": [-1.5, -1.5, -1.5], "max": [1.5, 1.5, 1.5]});
    let disc = json!({"type": "cylinder", "centre": [1.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 1.6, "length": 1.6});
    let blades = json!({"count": 3, "kind": "turbine", "sections": [{"r": 0.2, "chord": 0.2, "twist": 5.0}, {"r": 1.0, "chord": 0.1, "twist": 0.0}]});
    let away = |names: &[&str]| -> Vec<Edit> { names.iter().map(|n| ("setup.delete", json!({"kind": "boundary", "name": n, "region": "Tunnel"}))).collect() };
    let methane = of("species.set", json!({"species": {"components": [{"gas": "Methane", "initial": 0.1}]}}));
    let tension = of("surface_tension.set", json!({"surface_tension": {}}));
    let particles = |more: Value| of("particles.set", json!({"particles": more}));
    let injector = (
        "injector.add",
        json!({"injector": {"name": "Jet", "density": 2000.0, "diameter": {"type": "fixed", "diameter": 1e-4}, "mass_flow": 5.0, "shape": {"type": "point", "position": [0.0, 0.0, 0.0], "velocity": [0.0, 0.0, 5.0]}}}),
    );
    let burning = of("reactions.preset", json!({"mechanism": "methane_1step"}));
    let film = [of("film.set", json!({"film": {}})), on("boundary.film", "Ground", json!({"film": {"initial_thickness": 0.001}}))];
    let sand = of("mixture.set", json!({"mixture": {"diameter": 1e-4, "dispersed": {"type": "particles", "name": "sand", "density": 2650.0}, "initial": 0.05}}));
    // a flow that comes back in through the outlet and leaves by a side
    let push = match kind {
        _ if kind.density_based() => 2e4,
        Gas | GasTransient => 6e4,
        _ if kind.two_fluid() => 200.0,
        _ if kind.free_surface() => 3e3,
        _ => 10.0,
    };
    let back = vec![kind_of("Left", json!({"type": "outlet", "pressure": 0.0})), kind_of("Outlet", json!({"type": "outlet", "pressure": push}))];
    let wave = [of("waves.set", json!({"waves": {"wave": {"kind": "regular", "height": 0.2, "period": 2.0}}})), kind_of("Inlet", json!({"type": "wave_inlet"}))];
    let the_fluid = |change: &dyn Fn(&mut Value)| {
        let mut m = serde_json::to_value(material(fluid).unwrap()).unwrap();
        change(&mut m);
        ("material.set", json!({"material": m}))
    };
    let ball = json!({"name": "Ball", "surfaces": ["Part/surface"], "mass": 1.0, "cg": [0.0, 0.0, 0.0], "inertia": [0.1, 0.1, 0.1], "motion": {"type": "free", "dofs": [true, true, true, true, true, true]}});

    let mut v: Vec<Setting> = vec![];
    let mut set = |name: &'static str, needs: Vec<Edit>, edits: Vec<Edit>| v.push(Setting { name, needs, edits });
    let none = Vec::new;

    // what comes in
    let wind = on("boundary.wind", "Inlet", json!({"wind": {"reference_height": 1.0, "roughness_length": 0.01}}));
    set("inlet wind", none(), vec![wind.clone()]);
    let gusty = on("boundary.wind", "Inlet", json!({"wind": {"reference_height": 1.0, "roughness_length": 0.01, "gusts": {}}}));
    set("gusts in the wind", vec![wind.clone()], vec![gusty]);
    let profile = file("profile.csv", "x,y,z,u,v,w\n-2,-2,-2,1,0,0\n-2,2,-2,1,0,0\n-2,-2,2,3,0,0\n-2,2,2,3,0,0\n");
    set("inlet profile file", none(), vec![on("boundary.profile", "Inlet", json!({"profile": {"file": profile, "method": "nearest"}}))]);
    let speeds = table("speeds", "t,v\n0,3\n1,5\n");
    set("inlet speed in time", none(), vec![speeds, on("boundary.table", "Inlet", json!({"quantity": "speed", "table": {"name": "speeds", "time": "t", "value": "v"}}))]);
    set("inlet speed by a function", none(), vec![follows("Inlet", "speed", "value * (1 + 0.1 * z / 1 m)")]);
    set("inlet speed by a function of the time", none(), vec![follows("Inlet", "speed", "value * (1 + t / 1 s)")]);
    set("inlet mass flow", none(), vec![on("boundary.mass_flow", "Inlet", json!({"mass_flow": 5.0}))]);
    let turned = ("frame.add", json!({"frame": {"name": "turned", "origin": [0.0, 0.0, 0.0], "x": [0.8, 0.6, 0.0], "z": [0.0, 0.0, 1.0]}}));
    set("inlet direction in a frame", none(), vec![turned, on("boundary.direction_frame", "Inlet", json!({"frame": "turned"}))]);
    set("inlet normal to its faces", none(), vec![kind_of("Inlet", json!({"type": "inlet", "speed": 2.5, "direction": [0.0, 1.0, 0.0], "given": "normal"}))]);
    set("inlet temperature", vec![heat.clone()], vec![on("boundary.thermal", "Inlet", json!({"thermal": {"type": "temperature", "value": 330.0}}))]);
    set("inlet scalar", vec![dye(json!({}))], vec![dye_in.clone()]);
    set("inlet turbulence", none(), vec![value("regions/Tunnel/Inlet/turbulence", "intensity", json!(0.2))]);
    let gusts = table("gusts", "x,y,z,I\n-2,0,-2,0.01\n-2,0,2,0.2\n");
    set(
        "inlet turbulence table",
        none(),
        vec![
            gusts,
            on("boundary.turbulence_profile", "Inlet", json!({"profile": {"method": "nearest", "table": {"name": "gusts", "x": "x", "y": "y", "z": "z", "value": ["I"]}}})),
        ],
    );
    set("inlet radiation", vec![heat.clone(), radiation.clone()], vec![on("boundary.radiation", "Inlet", json!({"radiation": {"temperature": 600.0}}))]);
    set("inlet particles", none(), vec![on("boundary.particles", "Inlet", json!({"particles": {"type": "stick"}}))]);
    set("inlet water level", none(), vec![on("boundary.water_level", "Inlet", json!({"level": 0.4}))]);
    set("inlet by mass flow", none(), vec![kind_of("Inlet", json!({"type": "mass_flow_inlet", "mass_flow_rate": 60.0}))]);
    set("inlet by volume flow", none(), vec![kind_of("Inlet", json!({"type": "volume_flow_inlet", "volume_flow_rate": 60.0}))]);
    set("inlet by total pressure", none(), vec![total_pressure(json!({}))]);
    set("total temperature", vec![heat.clone(), total_pressure(json!({"temperature": 293.15}))], vec![total_pressure(json!({"temperature": 330.0}))]);
    set("total pressure by a function", vec![total_pressure(json!({}))], vec![follows("Inlet", "total_pressure", "value + 10 Pa * z / 1 m")]);
    set("total pressure at an angle", vec![total_pressure(json!({}))], vec![total_pressure(json!({"direction": [1.0, 1.0, 0.0]}))]);
    set("inlet with waves", none(), vec![kind_of("Inlet", json!({"type": "wave_inlet"}))]);
    set("inlet as a free stream", none(), vec![kind_of("Inlet", json!({"type": "free_stream", "mach": 0.4, "direction": [1.0, 0.0, 0.0], "temperature": 288.0}))]);

    // where it goes out
    set("no backflow", back.clone(), vec![on("boundary.backflow", "Outlet", json!({"backflow": "prevent"}))]);
    set("outlet target flow", none(), vec![on("boundary.target_mass_flow", "Outlet", json!({"target_mass_flow": 20.0}))]);
    set(
        "target flow of one of two outlets",
        vec![kind_of("Left", json!({"type": "outlet", "pressure": 0.0}))],
        vec![on("boundary.target_mass_flow", "Outlet", json!({"target_mass_flow": 20.0}))],
    );
    set("outlet pressure", none(), vec![kind_of("Outlet", json!({"type": "outlet", "pressure": 40.0}))]);
    set("outlet pressure by a function", none(), vec![follows("Outlet", "pressure", "value + 10 Pa * z / 1 m")]);
    set("outlet damping", none(), vec![on("boundary.set", "Outlet", json!({"damping": true}))]);
    set("outlet temperature", [vec![heat.clone()], back.clone()].concat(), vec![on("boundary.thermal", "Outlet", json!({"thermal": {"type": "temperature", "value": 330.0}}))]);
    set("outlet scalar", [vec![dye(json!({}))], back].concat(), vec![on("boundary.scalar", "Outlet", json!({"scalar": "dye", "value": 0.7}))]);
    set("outlet as an outflow", none(), vec![kind_of("Outlet", json!({"type": "outflow", "split": 1.0}))]);
    let share = |a: f64| vec![kind_of("Outlet", json!({"type": "outflow", "split": a})), kind_of("Left", json!({"type": "outflow", "split": 1.0 - a}))];
    set("shares of two outflows", share(0.5), share(0.2));
    set("outlet as a calm sea", none(), vec![kind_of("Outlet", json!({"type": "calm_sea", "level": 0.3, "pressure": 0.0}))]);
    set("outlet as a free stream", none(), vec![kind_of("Outlet", json!({"type": "free_stream", "mach": 0.4, "direction": [1.0, 0.0, 0.0], "temperature": 288.0}))]);

    // walls
    set("wall that slides", none(), vec![on("boundary.motion", "Ground", json!({"motion": {"type": "slides", "velocity": [5.0, 0.0, 0.0]}}))]);
    set(
        "wall that turns",
        none(),
        vec![on("boundary.motion", "Ground", json!({"motion": {"type": "rotating", "rpm": 100.0, "axis": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0]}}))],
    );
    set("wall with grains", none(), vec![on("boundary.roughness", "Ground", json!({"roughness": {"type": "sand_grain", "height": 0.02}}))]);
    set("wall roughness length", none(), vec![on("boundary.roughness", "Ground", json!({"roughness": {"type": "roughness_length", "length": 0.01}}))]);
    set("wall roughness of a pipe", none(), vec![on("boundary.roughness", "Ground", json!({"roughness": {"type": "colebrook", "height": 0.02}}))]);
    set("wall temperature", vec![heat.clone()], vec![hot.clone()]);
    set("wall temperature by a function", vec![heat.clone(), hot.clone()], vec![follows("Ground", "thermal.value", "value + 5 K * x / 1 m")]);
    set("wall heat flux", vec![heat.clone()], vec![on("boundary.thermal", "Ground", json!({"thermal": {"type": "heat_flux", "value": 500.0}}))]);
    set("wall convection", vec![heat.clone()], vec![on("boundary.thermal", "Ground", json!({"thermal": {"type": "convection", "htc": 20.0, "ambient": 350.0}}))]);
    set("wall with a layer", vec![heat.clone(), hot.clone()], vec![on("boundary.thin_wall", "Ground", json!({"thin_wall": {"thickness": 0.05, "conductivity": 0.04}}))]);
    let warmth = table("warmth", "x,y,z,T\n-2,0,-2,300\n6,0,-2,400\n");
    set(
        "wall temperature table",
        vec![heat.clone(), hot.clone()],
        vec![
            warmth,
            on("boundary.temperature_profile", "Ground", json!({"profile": {"method": "nearest", "table": {"name": "warmth", "x": "x", "y": "y", "z": "z", "value": ["T"]}}})),
        ],
    );
    let warming = table("warming", "t,v\n0,380\n1,400\n");
    set(
        "wall temperature in time",
        vec![heat.clone(), hot.clone()],
        vec![warming, on("boundary.table", "Ground", json!({"quantity": "temperature", "table": {"name": "warming", "time": "t", "value": "v"}}))],
    );
    set("wall emissivity", vec![heat.clone(), hot.clone(), radiation.clone()], vec![on("boundary.radiation", "Ground", json!({"radiation": {"emissivity": 0.2}}))]);
    set("wall in the sun", vec![heat.clone(), sun.clone()], vec![on("boundary.solar", "Ground", json!({"solar": {"absorptivity": 0.3}}))]);
    set("wall scalar", vec![dye(json!({}))], vec![on("boundary.scalar", "Ground", json!({"scalar": "dye", "value": 0.7}))]);
    set("wall scalar flux", vec![dye(json!({}))], vec![on("boundary.scalar", "Ground", json!({"scalar": "dye", "value": 0.001, "flux": true}))]);
    set("wall contact angle", vec![tension.clone()], vec![on("boundary.contact_angle", "Ground", json!({"angle": 30.0}))]);
    set("wall particles", none(), vec![on("boundary.particles", "Ground", json!({"particles": {"type": "escape"}}))]);
    set("wall as symmetry", none(), vec![kind_of("Ground", json!({"type": "symmetry"}))]);
    set("wall without friction", none(), vec![kind_of("Ground", json!({"type": "wall", "slip": true}))]);

    // the physics
    set("gravity", none(), vec![physics(json!({"gravity": [0.0, 0.0, -5.0]}))]);
    set("gravity off", none(), vec![physics(json!({"gravity_off": true}))]);
    set("turbulence model", none(), vec![physics(json!({"turbulence": "realizable_k_epsilon"}))]);
    set("inviscid flow", none(), vec![physics(json!({"turbulence": "inviscid"}))]);
    set("low y+ walls", none(), vec![physics(json!({"wall_treatment": "low_y_plus"}))]);
    set("wall functions", none(), vec![physics(json!({"wall_treatment": "wall_functions"}))]);
    set("reference pressure", none(), vec![physics(json!({"reference_pressure": 90000.0}))]);
    set("start velocity", none(), vec![physics(json!({"initial": {"type": "uniform", "velocity": [1.0, 0.5, 0.0]}}))]);
    set("start velocity by a formula", none(), vec![physics(json!({"initial": {"type": "field", "velocity": ["1 m/s * z / 1 m", "0", "0"]}}))]);
    set("start from calm water", none(), vec![physics(json!({"initial": {"type": "calm_water", "level": 0.6}}))]);
    set("start pressure", none(), vec![of("initial.set", json!({"pressure": 500.0}))]);
    set("start turbulence", none(), vec![of("initial.set", json!({"turbulence": {"intensity": 0.3, "viscosity_ratio": 100.0}}))]);
    set("start temperature", vec![heat.clone()], vec![of("energy.set", json!({"energy": {"initial_temperature": 320.0}}))]);
    set("start of the region", none(), vec![("region.initial", json!({"region": "Tunnel", "initial": {"type": "uniform", "velocity": [1.0, 0.5, 0.0]}}))]);
    set("start from potential flow", none(), vec![value("physics/Fluid", "start", json!("potential_flow"))]);
    set("start from uniform flow", none(), vec![value("physics/Fluid", "start", json!("uniform_velocity"))]);
    set("heat", none(), vec![heat.clone(), hot.clone()]);
    set("buoyancy", vec![heat.clone(), hot.clone(), weight.clone()], vec![of("energy.set", json!({"energy": {"initial_temperature": 293.15, "buoyancy": true}}))]);
    set("Boussinesq density", vec![heat.clone(), hot.clone(), weight.clone()], vec![of("density.set", json!({"density": {"type": "boussinesq"}}))]);
    set(
        "density of a gas at low speed",
        vec![heat.clone(), hot.clone(), weight.clone()],
        vec![of("density.set", json!({"density": {"type": "ideal_gas", "reference_pressure": 101325.0}}))],
    );
    set("constant density", none(), vec![physics(json!({"equation_of_state": {"type": "constant_density"}}))]);
    set("ideal gas", none(), vec![physics(json!({"equation_of_state": {"type": "ideal_gas"}}))]);
    set("turbulent Prandtl number", vec![heat.clone(), hot.clone()], vec![of("energy.set", json!({"energy": {"initial_temperature": 293.15, "turbulent_prandtl": 0.3}}))]);
    set("scalar", none(), vec![dye(json!({})), dye_in.clone()]);
    set("scalar that makes the fluid lighter", vec![dye(json!({})), dye_in, weight], vec![of("scalar.remove", json!({"name": "dye"})), dye(json!({"expansion": 0.5}))]);
    set("gases", none(), vec![methane.clone()]);
    set("gas at the inlet", vec![methane.clone()], vec![on("boundary.species", "Inlet", json!({"gas": "Methane", "mass_fraction": 0.3}))]);
    set("gas that leaks", vec![methane.clone()], vec![of("release.set", json!({"release": {"name": "Leak", "gas": "Methane", "mass_flow": 2.0, "shape": block}}))]);
    set(
        "how gases mix",
        vec![methane.clone(), on("boundary.species", "Inlet", json!({"gas": "Methane", "mass_fraction": 0.3}))],
        vec![of("species.transport", json!({"transport": {"diffusion": {"model": "schmidt", "schmidt": 0.05}}}))],
    );
    set("reactions", vec![heat.clone()], vec![burning.clone()]);
    // (fuel in the air, and some of what it burns to: eddies that mix them burn them, cold as they are)
    let gas = |name: &str| of("species.add", json!({"component": {"gas": name, "initial": 0.04}}));
    set(
        "rate of the reactions",
        vec![heat.clone(), burning.clone(), gas("Methane"), gas("Carbon dioxide"), gas("Water vapour")],
        vec![of("reactions.rate", json!({"rate": "eddy_dissipation"}))],
    );
    set("ignition", vec![heat.clone(), burning], vec![of("reactions.ignition", json!({"ignition": {"name": "Spark", "shape": block}}))]);
    set("radiation", vec![heat.clone(), hot.clone()], vec![radiation]);
    set("sun", vec![heat.clone()], vec![sun]);
    set("fire", none(), vec![of("fire.set", json!({"fire": {"name": "Fire", "hrr": {"type": "constant", "hrr": 5e4}, "shape": block}}))]);
    let airing = of("ventilation.set", json!({"ventilation": {}}));
    set("ventilation", none(), vec![airing.clone()]);
    set("comfort", vec![heat.clone(), airing.clone()], vec![of("comfort.set", json!({"comfort": {"metabolic_rate": 3.0}}))]);
    set("occupied part of a room", vec![airing], vec![of("occupied_zone.set", json!({"zone": {"type": "box", "min": [0.0, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}}))]);
    set("broadband noise", none(), vec![of("broadband_noise.set", json!({"broadband_noise": {}}))]);
    set("curvature correction", none(), vec![of("curvature_correction.set", json!({"on": true}))]);
    set("QCR", none(), vec![of("qcr.set", json!({"on": true}))]);
    set("Kato-Launder", none(), vec![of("kato_launder.set", json!({"on": true}))]);
    let eddies = of("scale_resolving.set", json!({"synthetic_inflow": true}));
    set("model of the small eddies", none(), vec![of("scale_resolving.set", json!({"subgrid": "smagorinsky"}))]);
    set("eddies at the inlet", none(), vec![eddies.clone()]);
    set("eddies at an inlet with wind", vec![wind], vec![eddies]);
    set("means of the flow", none(), vec![of("scale_resolving.set", json!({"statistics": "on", "statistics_start": 0.0}))]);
    set("surface tension", none(), vec![tension]);
    set("full viscous stress", none(), vec![of("full_viscous_stress.set", json!({"on": true}))]);
    set("damping at the surface", none(), vec![of("free_surface_turbulence.set", json!({"interface_damping": true}))]);
    set(
        "free surface",
        none(),
        vec![physics(json!({"phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.0}}))],
    );
    set(
        "two fluids in each other",
        none(),
        vec![of(
            "eulerian.set",
            json!({"eulerian": {"phases": [{"name": "grains", "material": {"type": "particles", "name": "sand", "density": 2650.0}, "diameter": 1e-3, "initial": 0.05}]}}),
        )],
    );
    set("cavitation", none(), vec![of("cavitation.set", json!({"cavitation": {}}))]);
    set("evaporation", vec![heat.clone()], vec![of("evaporation.set", json!({"evaporation": {}}))]);
    let oil = ("material.add", json!({"material": {"name": "Oil", "density": 900.0, "viscosity": 0.05}}));
    set(
        "more fluids",
        none(),
        vec![oil, of("multiphase.set", json!({"multiphase": {"fluids": ["Oil"], "start": [{"material": "Oil", "region": {"type": "layer", "from": 0.0, "to": 0.6}}]}}))],
    );
    set("mixture", none(), vec![sand.clone()]);
    set("mixture at the inlet", vec![sand.clone()], vec![on("boundary.dispersed", "Inlet", json!({"dispersed": {"type": "fraction", "value": 0.2}}))]);
    set(
        "mixture let in",
        vec![sand.clone()],
        vec![of("injection.set", json!({"injection": {"name": "Jet", "place": {"type": "zone", "shape": block}, "rate": {"mass_flow": 500.0}}}))],
    );
    set("waves", none(), wave.to_vec());
    set("wave theory", wave.to_vec(), vec![of("waves.theory", json!({"theory": "stokes5"}))]);
    set("film", none(), film.to_vec());
    let warm_film = [film.to_vec(), vec![heat.clone(), hot.clone(), of("film.heat", json!({"heat": {}}))]].concat();
    set("heat of a film", [film.to_vec(), vec![heat.clone(), hot.clone()]].concat(), vec![of("film.heat", json!({"heat": {}}))]);
    set(
        "film that dries",
        [warm_film.clone(), vec![of("species.add", json!({"component": {"gas": "Water vapour", "initial": 0.001}}))]].concat(),
        vec![of("film.evaporation", json!({"evaporation": {}}))],
    );
    set("film that freezes", warm_film, vec![of("film.icing", json!({"icing": {}}))]);
    set("particles", none(), vec![particles(json!({"coupling": "two_way"})), injector.clone()]);
    set("particles that do not push back", vec![particles(json!({"coupling": "two_way"})), injector], vec![particles(json!({"coupling": "one_way"}))]);
    set("viscosity", none(), vec![the_fluid(&|m| m["viscosity"] = json!(0.05))]);
    set("density", none(), vec![the_fluid(&|m| m["density"] = json!(1.5 * m["density"].as_f64().unwrap()))]);
    let laws = [
        ("density that follows the temperature", "density"),
        ("viscosity that follows the temperature", "viscosity"),
        ("conductivity that follows the temperature", "conductivity"),
        ("specific heat that follows the temperature", "specific_heat"),
    ];
    for (name, property) in laws {
        let law = the_fluid(&|m| m["laws"] = json!({property: {"method": "power_law", "temperature": 280.0, "exponent": 3.0}}));
        set(name, vec![heat.clone(), hot.clone()], vec![law]);
    }
    set("non-Newtonian fluid", none(), vec![("material.non_newtonian", json!({"material": fluid, "non_newtonian": {"law": "power_law", "consistency": 0.5, "index": 0.6}}))]);
    set(
        "melting",
        vec![heat.clone(), hot.clone()],
        vec![("material.phase_change", json!({"material": fluid, "phase_change": {"latent_heat": 3e5, "solidus": 290.0, "liquidus": 300.0}}))],
    );
    let body = ("body.add", json!({"body": ball}));
    set("body that is free to move", none(), vec![body.clone()]);
    let line = json!({"name": "Line", "type": "spring", "anchor": [-1.0, 0.0, -1.0], "fairlead": [0.0, 0.0, 0.0], "length": 0.5, "stiffness": 1e4});
    set("body on a mooring", vec![body], vec![("body.mooring_add", json!({"body": "Ball", "line": line}))]);
    set(
        "wall on springs",
        none(),
        vec![(
            "fsi.add",
            json!({"fsi": {"name": "Springs", "surfaces": ["domain/z-"], "structure": {"model": "spring_mount", "mass": 1.0, "free": [false, true, false], "stiffness": [0.0, 100.0, 0.0], "damping": [0.0, 0.0, 0.0]}}}),
        )],
    );

    // two fluids in each other
    let phase = |more: Value| with(json!({"name": "bubbles", "material": {"type": "bubbles", "gas": "Air"}, "diameter": 0.004, "initial": 0.05}), more);
    if kind.two_fluid() {
        set("bubbles at the inlet", none(), vec![on("boundary.eulerian", "Inlet", json!({"eulerian": {"type": "inflow", "phases": [{"phase": "bubbles", "fraction": 0.2}]}}))]);
        set("size of the bubbles", none(), vec![of("eulerian.phase", json!({"phase": phase(json!({"diameter": 0.002}))}))]);
        let mut own = Interaction::auto(PairKind::BubblesInLiquid, !kind.smooth());
        own.drag.set(DragLaw::SchillerNaumann);
        set("drag of the bubbles", none(), vec![of("eulerian.interaction", json!({"phase": "bubbles", "interaction": own}))]);
        set("bubbles that merge", none(), vec![of("eulerian.population", json!({"population": {}}))]);
        set("bubbles that grow as they rise", none(), vec![of("eulerian.expansion", json!({"enabled": true}))]);
        let warm = [heat.clone(), hot.clone(), of("eulerian.phase", json!({"phase": phase(json!({"temperature": 330.0}))}))].to_vec();
        // (a Nusselt number so small that the bubbles keep their heat; by the automatic one they lose it within a step)
        set("heat between the phases", warm, vec![of("eulerian.heat", json!({"heat": {"type": "constant", "value": 1e-4}}))]);
    }

    // solids that conduct heat
    let shell = |more: Value| {
        (
            "solid.add",
            json!({"solid": with(json!({"name": "Shell", "material": "Steel", "shape": {"type": "thin_wall", "surfaces": ["domain/z-"], "thickness": 0.05, "outside": {"type": "temperature", "value": 400.0}}}), more)}),
        )
    };
    set("solid wall that conducts", vec![heat.clone(), hot.clone()], vec![on("boundary.thermal", "Ground", json!({"thermal": null})), shell(json!({}))]);

    // zones and joins
    set("porous zone", none(), vec![zone(block.clone(), json!({"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [50.0, 50.0, 50.0]}))]);
    let bed = |shape: Value| json!({"region": "Tunnel", "zone": {"name": "Zone", "shape": shape, "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [50.0, 50.0, 50.0]}}});
    let straight = ("zone.add", bed(json!({"type": "box", "min": [-1.5, -0.8, -1.5], "max": [1.5, 0.8, 1.5]})));
    set("porous zone that is turned", vec![straight], vec![("zone.set", bed(json!({"type": "turned_box", "centre": [0.0, 0.0, 0.0], "size": [3.0, 1.6, 3.0], "turn": 40.0})))]);
    set("trees", none(), vec![zone(block.clone(), json!({"type": "vegetation", "leaf_area_density": 2.0}))]);
    set("net", none(), vec![zone(block, json!({"type": "net", "bar_length": 0.02, "twine_diameter": 0.003}))]);
    set("propeller disk", none(), vec![zone(disc.clone(), json!({"type": "actuator_disk", "thrust": 50.0}))]);
    set("propeller blades", none(), vec![zone(disc.clone(), json!({"type": "actuator_line", "rpm": 100.0, "hub_radius": 0.1, "blades": blades}))]);
    set("fan", none(), vec![zone(disc.clone(), json!({"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 100.0}, {"flow": 10.0, "pressure_rise": 50.0}]}))]);
    set("rotating zone", none(), vec![zone(disc, json!({"type": "rotating", "rpm": 200.0, "mode": "frozen_rotor"}))]);
    let pair = ("periodic.add", json!({"region": "Tunnel", "pair": {"name": "Pair", "side_a": ["domain/y-"], "side_b": ["domain/y+"], "transform": {"type": "translation"}}}));
    set("periodic pair", none(), [away(&["Left", "Right"]), vec![pair]].concat());

    // the solver
    let solver = |field: &str, x: Value| vec![value("solvers/solver", field, x)];
    set("first-order momentum", none(), solver("momentum_convection", json!("first")));
    set("first-order turbulence", none(), solver("turbulence_convection", json!("first")));
    set("first-order time", none(), solver("time_order", json!("first")));
    set("momentum relaxation", none(), solver("momentum_relaxation", json!(0.5)));
    set("pressure relaxation", none(), solver("pressure_relaxation", json!(0.5)));
    set("turbulence relaxation", none(), solver("turbulence_relaxation", json!(0.3)));
    set("energy relaxation", vec![heat.clone(), hot.clone()], solver("energy_relaxation", json!(0.4)));
    set("corrections for slanted cells", none(), solver("mesh_correction_passes", json!(3)));
    set("thin-layer pressure gradient", none(), solver("thin_layer_gradient", json!(1)));
    set("start iterations", none(), solver("start_iterations", json!(1)));
    set("pressure tolerance", none(), solver("pressure_tolerance", json!(0.5)));
    // (the equations of a fast gas in cells this large are solved in one sweep: a gas as thick as syrup asks for more)
    let thick = if kind.gas() { vec![the_fluid(&|m| m["viscosity"] = json!(20.0))] } else { none() };
    let exact = solver("momentum_tolerance", json!(1e-13));
    set("momentum tolerance", thick.clone(), exact.clone());
    set("pressure sweeps", none(), solver("pressure_max_iterations", json!(1)));
    set("momentum sweeps", [thick, exact].concat(), solver("momentum_max_iterations", json!(1)));
    set("pressure solver", none(), solver("linear_solver", json!("amg")));
    set("multigrid cycle", solver("linear_solver", json!("amg")), solver("amg_cycle", json!("W")));
    set("frozen flow", none(), solver("frozen", json!(["flow"])));
    set("steps per command", none(), solver("step_size", json!(2)));
    set("time step", none(), vec![value("physics/Fluid", "time_step", json!(0.002))]);
    set("adaptive time steps", none(), vec![value("physics/Fluid", "time_stepping", json!({"type": "adaptive", "target_max_courant": 0.01, "target_mean_courant": 0.005}))]);
    set("inner iterations", none(), vec![value("stopping/Maximum inner iterations", "iterations", json!(1))]);
    set("inner residuals", none(), vec![value("stopping/Inner residuals below", "below", json!(0.5))]);
    v
}

/// A setting, the runs it is meant for, and a reason.
type Reason = (&'static str, fn(Kind) -> bool, &'static str);

/// Settings that change nothing and need no word, with the runs this holds for and the reason.
const HARMLESS: &[Reason] = &[
    ("steps per command", |_| true, "it is for run.step"),
    ("inlet particles", |_| true, "there are no particles"),
    ("wall particles", |_| true, "there are no particles"),
    ("inlet turbulence", |k| k.smooth() && k != Lattice, "there is no turbulence model"),
    ("inlet turbulence table", |k| k.smooth() && k != Lattice, "there is no turbulence model"),
    ("start turbulence", |k| k.smooth() && k != Lattice, "there is no turbulence model"),
    ("turbulent Prandtl number", |k| k.smooth() && k != Lattice, "there is no turbulence model"),
    ("first-order turbulence", Kind::smooth, "there is no turbulence model"),
    ("turbulence relaxation", Kind::smooth, "there is no turbulence model"),
    ("low y+ walls", |k| k.smooth() && k != Lattice, "there is no turbulence model"),
    ("wall functions", |k| k.smooth() && k != Lattice, "there is no turbulence model"),
    ("low y+ walls", |k| k == Lattice, "its walls hold the fluid by themselves at so low a Reynolds number"),
    ("low y+ walls", |k| k == DensityBasedSst, "it solves the flow down to the wall as it is"),
    ("model of the small eddies", |k| k != Eddies, "it belongs to a model that resolves the large ones"),
    ("eddies at the inlet", |k| k != Eddies, "they belong to a model that resolves eddies"),
    ("eddies at an inlet with wind", |k| k != Eddies, "they belong to a model that resolves eddies"),
    ("reference pressure", |k| !k.gas(), "nothing follows the pressure"),
    ("first-order time", Kind::steady, "a steady run has no time steps"),
    ("time step", Kind::steady, "a steady run has no time steps"),
    ("adaptive time steps", Kind::steady, "a steady run has no time steps"),
    ("thin-layer pressure gradient", |_| true, "the meshes of this test have no prism layers, and the gradient changes only where a crushed stack meets a core cell"),
    ("start iterations", Kind::in_time, "they belong to a steady run"),
    ("start velocity", |k| k.steady() && k.density_based(), "a steady answer does not hang on its start"),
    ("start velocity by a formula", |k| k.steady() && k.density_based(), "a steady answer does not hang on its start"),
    ("start of the region", |k| k.steady() && k.density_based(), "a steady answer does not hang on its start"),
    ("start pressure", |k| k.steady() && k.density_based(), "a steady answer does not hang on its start"),
    ("start pressure", Kind::free_surface, "the water and the air at rest give it"),
    ("start from potential flow", |k| k.steady() && !k.density_based(), "it is the automatic start"),
    ("start from uniform flow", |k| !k.steady() || k.density_based(), "it is how these runs start"),
    ("wall that slides", |k| k == DensityBasedInviscid, "a wall without friction does not drag the gas along"),
    ("wall that turns", |k| k == DensityBasedInviscid, "a wall without friction does not drag the gas along"),
    ("wall as symmetry", |k| k == DensityBasedInviscid, "every wall is without friction"),
    ("wall without friction", |k| k == DensityBasedInviscid, "every wall is without friction"),
    ("viscosity", |k| k == DensityBasedInviscid, "the gas flows without friction"),
    ("outlet as an outflow", |k| k == DensityBasedInviscid, "the flow is the same everywhere, and leaves by either"),
    ("density", Kind::gas, "the gas law gives it"),
    ("energy relaxation", Kind::in_time, "a run in time takes the whole of its heat equation"),
    ("first-order turbulence", |k| k == Eddies, "the model has no equation for the turbulence"),
    ("turbulence relaxation", |k| k == Eddies, "the model has no equation for the turbulence"),
    ("occupied part of a room", |_| true, "it is where the numbers of the ventilation are taken"),
];

/// Settings that change the run and that the report does not tell, with the runs this holds for and the reason.
const UNSAID: &[Reason] = &[
    ("start velocity", Kind::steady, "a steady run ends in the same flow from every start"),
    ("start velocity by a formula", Kind::steady, "a steady run ends in the same flow from every start"),
    ("start of the region", Kind::steady, "a steady run ends in the same flow from every start"),
];

/// Rules of the check that say that a run leaves a setting out, though the setting changes the run: what they mean, and why it does.
const CHANGES_ALL_THE_SAME: &[(&str, &str)] = &[
    ("boundary.table_ignored", "a steady run takes the table's first value and leaves the rest of it out"),
    ("physics.calm_water_single", "there is no water to be calm, and the flow starts at rest"),
    ("body.motion_left_out", "a body that is free turns a steady run into one in time"),
    ("boundary.target_mass_flow_only_outlet", "the only outlet lets out what comes in, and the pressure there follows the target"),
    ("boundary.heat_left_out", "heat that no wall gives is still an equation of the run"),
    ("bp.reactions.ignored_by_lbm", "the gases that would react go with the fluid all the same"),
];

/// Commands of the setup that [`settings`] does not try, with the reason.
const ELSEWHERE: &[(&str, &str)] = &[
    ("acoustics.", "it listens to the flow; what records no noise says so (`acoustics.*`)"),
    ("panels.", "it reports the loads on a hull"),
    ("sea.set", "it sizes the mesh of a launch"),
    ("interface.", "it joins two meshes, which this one-block mesh has not"),
    (".remove", "it takes a setting away"),
    ("_remove", "it takes a setting away"),
    ("boundary.add", "it makes a boundary"),
    ("boundary.merge", "it makes a boundary"),
    ("boundary.split", "it makes boundaries, and every case here starts with it"),
    ("boundary.copy_conditions", "it makes settings of other boundaries"),
    ("boundary.type", "as boundary.set"),
    ("boundary.dem", "grains that collide are tried in the particles' tests"),
    ("boundary.erosion", "the wear of walls is tried in the particles' tests"),
    ("body.mooring_", "as body.mooring_add"),
    ("body.set", "as body.add"),
    ("frame.set", "as frame.add"),
    ("fsi.set", "as fsi.add"),
    ("injector.set", "as injector.add"),
    ("periodic.set", "as periodic.add"),
    ("zone.set", "as zone.add"),
    ("solid.", "as solid.add"),
    ("reactions.set", "as reactions.preset"),
    ("part.", "it is about the geometry"),
    ("parts.assign", "it is about the geometry"),
    ("physics.add", "it makes a physics"),
    ("region.add", "it makes a region"),
    ("region.open", "it makes boundaries, of kinds that boundary.set and boundary.backflow try"),
    ("region.set", "it gives a region its physics and its box"),
];

/// Rules of the check that say that a run leaves something out, besides those whose name does ([`leaves_out`]).
const ALSO_LEAVE_OUT: &[&str] = &[
    "boundary.function_steady",
    "boundary.mass_flow_free_surface",
    "boundary.target_mass_flow_only_outlet",
    "broadband.density_based",
    "bp.film.solver",
    "bp.mixture.solver",
    "bp.physics.gusts_solver",
    "bp.physics.rotation_solver",
    "bp.physics.roughness_solver",
    "bp.porous.solver",
    "bp.vegetation.solver",
    "lbm.boundary_unsupported",
    "phase_change.free_surface",
    "physics.calm_water_single",
    "properties.compressible",
    "properties.free_surface_density",
    "radiation.density_based",
    "solar.density_based",
    "solar.free_surface",
    "solver.zone_lattice",
    "ventilation.density_based",
];

/// A rule of the check that says that a run leaves something out.
fn leaves_out(rule: &str) -> bool {
    ["left_out", "_no_effect", "_unused", "_ignored", "ignored_by_lbm"].iter().any(|end| rule.ends_with(end)) || ALSO_LEAVE_OUT.contains(&rule)
}

/// One issue of the check.
#[derive(Clone, Debug)]
struct Said {
    rule: String,
    message: String,
    error: bool,
    fix: Option<(String, Value)>,
}

/// What the check says: whether the case can run, and its issues.
struct Checked {
    can_run: bool,
    issues: Vec<Said>,
}

impl Checked {
    fn says(&self, i: &Said) -> bool {
        self.issues.iter().any(|x| x.rule == i.rule && x.message == i.message)
    }
}

/// `v` without who made its objects, which every edit writes down.
fn bare(v: Value) -> Value {
    match v {
        Value::Object(m) => Value::Object(m.into_iter().filter(|(k, _)| k != "provenance").map(|(k, x)| (k, bare(x))).collect()),
        Value::Array(a) => Value::Array(a.into_iter().map(bare).collect()),
        _ => v,
    }
}

/// A case with its part, from which each command, check and run gets a session of its own.
#[derive(Clone)]
struct Made {
    case: Case,
    part: Option<Part>,
}

impl Made {
    fn session(&self) -> Session {
        let mut s = Session::default();
        s.case = self.case.clone();
        s.part = self.part.clone();
        s.record_results = false;
        s
    }

    /// The same case after `edits`, or the command that was refused.
    fn after(&self, edits: &[Edit]) -> Result<Made, String> {
        let mut s = self.session();
        for (command, params) in edits {
            execute(&mut s, command, params.clone()).map_err(|e| format!("{command}: {}", e.message))?;
        }
        Ok(Made { case: s.case.clone(), part: s.part.clone() })
    }

    /// The case after `fix` of an issue.
    fn fixed(&self, fix: &(String, Value)) -> Result<Made, String> {
        let mut s = self.session();
        execute(&mut s, &fix.0, fix.1.clone()).map_err(|e| format!("{} {}: {}", fix.0, fix.1, e.message))?;
        Ok(Made { case: s.case.clone(), part: s.part.clone() })
    }

    fn checked(&self) -> Checked {
        let r = execute(&mut self.session(), "run.preflight", json!({})).unwrap().json;
        let text = |i: &Value, key: &str| i[key].as_str().unwrap_or("").to_string();
        let said = |i: &Value| Said {
            rule: text(i, "rule"),
            message: text(i, "message"),
            error: i["severity"] == "error",
            fix: i["fix"]["command"].as_str().map(|c| (c.to_string(), i["fix"]["params"].clone())),
        };
        Checked { can_run: r["can_run"] == true, issues: r["issues"].as_array().unwrap().iter().map(said).collect() }
    }

    /// What is wrong with the fixes of the issues `new`: one that is refused, or whose issue is still there after it.
    fn faulty_fixes(&self, new: &[Said]) -> Vec<String> {
        let try_one = |i: &Said| -> Option<String> {
            let fix = i.fix.as_ref().filter(|_| i.error || leaves_out(&i.rule))?;
            match self.fixed(fix) {
                Err(e) => Some(format!("the fix of {} is refused: {e}", i.rule)),
                Ok(c) => c.checked().says(i).then(|| format!("the fix of {} does not take it away: {}", i.rule, i.message)),
            }
        };
        new.iter().filter_map(try_one).collect()
    }

    /// Take the fixes of the errors one after the other: where they lead, or what is wrong with them. (An error without
    /// a fix is left to you, and so is a case that goes to another solver or another mesh.)
    fn runs_after_its_fixes(&self) -> Result<String, String> {
        let mut c = self.clone();
        let mut taken: Vec<String> = vec![];
        while taken.len() < 10 {
            let now = c.checked();
            if now.can_run {
                return c.run().map(|_| format!("it runs after {}", taken.join(", "))).map_err(|e| format!("after {} the run stops: {e}", taken.join(", ")));
            }
            let Some((rule, fix)) = now.issues.iter().filter(|i| i.error).find_map(|i| Some((&i.rule, i.fix.clone()?))) else {
                return Ok(format!("no fix for {:?} after {}", now.issues.iter().filter(|i| i.error).map(|i| &i.rule).collect::<Vec<_>>(), taken.join(", ")));
            };
            taken.push(format!("{rule}: {}", fix.0));
            if fix.0 == "solver.set" || fix.0 == "solver.use_mesh" {
                return Ok(format!("another solver or mesh after {}", taken.join(", ")));
            }
            c = c.fixed(&fix)?;
        }
        Err(format!("the fixes lead to no run: {}", taken.join(", ")))
    }

    /// Why the finite-volume run stops at its start when nobody asks the check first (`run.start` does), or None.
    /// It is told to stop before its first step, so that a case it takes ends at once.
    fn stops_at_its_start(&self) -> Option<String> {
        let mut s = self.session();
        s.refresh_auto();
        let mut case = s.case.clone();
        case.resolve_frames();
        let (tx, rx) = std::sync::mpsc::channel();
        tx.send(RunRequest::Stop).unwrap();
        drop(tx);
        let error = RefCell::new(None);
        let heard = |e: RunEvent| {
            if let RunEvent::Error(m) = e {
                error.borrow_mut().get_or_insert(m);
            }
        };
        fv::run(FvJob { case: case.clone(), part_box: s.part_box() }, case.stopping.clone(), case.reports.clone(), None, &heard, rx);
        error.into_inner()
    }

    /// A number that stands for all the fields a run of three steps ends with, or why it did not end well.
    fn run(&self) -> Result<u64, String> {
        let mut s = self.session();
        execute(&mut s, "run.start", json!({})).map_err(|e| format!("run.start: {}", e.message))?;
        let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
        if st["state"] != "finished" {
            return Err(st["error"].as_str().map_or_else(|| st.to_string(), String::from));
        }
        let f = s.fields()?;
        let mut h = DefaultHasher::new();
        f.time.to_bits().hash(&mut h);
        for z in &f.zones {
            (&z.name, z.n_cells(), &z.mask).hash(&mut h);
            for x in &z.fields {
                (&x.name, &x.unit).hash(&mut h);
                x.values.iter().for_each(|v| v.to_bits().hash(&mut h));
            }
        }
        Ok(h.finish())
    }
}

/// The case of `kind` that every setting is made in: water or air through a box of 12 x 6 x 6 cells (a ball of
/// 1 m on the lattice) over a ground with friction, for three steps.
fn base(kind: Kind, dir: &Path) -> Made {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    let mut run = |edits: Vec<Edit>| {
        for (command, params) in edits {
            execute(&mut s, command, params.clone()).unwrap_or_else(|e| panic!("{kind:?}: {command} {params}: {}", e.message));
        }
    };
    let time = if kind.in_time() { "transient" } else { "steady" };
    let turbulence = kind.turbulence();
    let speed = match kind {
        Gas | GasTransient => 100.0,
        k if k.density_based() => 200.0,
        k if k.two_fluid() => 0.5,
        _ => 2.0,
    };
    let method = match kind {
        Lattice => json!({"method": "lbm", "collision": "cumulant", "gpu": false}),
        k if k.density_based() => json!({"method": "fv_density", "time": time, "flux": "hllc"}),
        // (a model that resolves eddies is set in the physics)
        _ => json!({"method": "fv_rans", "time": time, "turbulence": if kind == Eddies { "laminar" } else { turbulence }}),
    };
    run(vec![("geometry.import", json!({"path": stl, "unit": "m"})), ("solver.set", json!({"method": method})), ("case.set", json!({"speed": speed, "out": dir.join("out")}))]);
    if kind == Lattice {
        run(vec![("case.set", json!({"cells": 8}))]);
    } else {
        run(vec![
            ("mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [12, 6, 6]}})),
            ("solver.use_mesh", json!({"mesh": "Block"})),
            physics(json!({"time": time, "turbulence": turbulence})),
        ]);
    }
    let weight = json!([0.0, 0.0, -9.81]);
    match kind {
        k if k.free_surface() => {
            run(vec![physics(json!({"phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "gravity": weight, "initial": {"type": "calm_water", "level": 0.0}}))])
        }
        k if k.two_fluid() => run(vec![
            physics(json!({"phases": {"type": "single", "material": "Water"}, "gravity": weight})),
            of("eulerian.set", json!({"eulerian": {"phases": [{"name": "bubbles", "material": {"type": "bubbles", "gas": "Air"}, "diameter": 0.004, "initial": 0.05}]}})),
        ]),
        k if k.gas() => run(vec![physics(json!({"equation_of_state": {"type": "ideal_gas"}}))]),
        _ => {}
    }
    run(vec![on("boundary.split", "Tunnel sides", json!({}))]);
    let sides: Vec<(String, String)> =
        s.case.setup.regions.get(0).unwrap().boundaries.iter().filter(|b| b.surfaces.len() == 1).map(|b| (b.name.clone(), b.surfaces[0].clone())).collect();
    for (name, surface) in sides {
        let new = match surface.as_str() {
            "domain/z-" => "Ground",
            "domain/y-" => "Left",
            "domain/y+" => "Right",
            _ => continue,
        };
        execute(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": name, "new_name": new})).unwrap();
    }
    for (command, params) in [kind_of("Ground", json!({"type": "wall", "slip": false})), ("stopping.add", json!({"criterion": {"name": "Three", "type": "steps", "steps": 3}}))] {
        execute(&mut s, command, params).unwrap();
    }
    s.case.solver.numerics.threads = Some(1);
    Made { case: s.case.clone(), part: s.part.clone() }
}

/// What the report says that the case simulates and how: its key facts, the tables of its set-up and its settings.
fn told(case: &Case) -> Vec<String> {
    use fluidcraft_api::report::{build, Inputs};
    let page = build(Inputs {
        case,
        case_path: None,
        part_size: None,
        run: None,
        figures: vec![],
        lang: fluidcraft_report::Lang::En,
        title: None,
        hidden_plots: vec![],
        uncertainty: vec![],
    });
    let facts = page.summary.into_iter().map(|(name, value)| format!("{name}: {value}"));
    let tables = page.described.into_iter().flat_map(|g| g.rows).map(|r| format!("{}: {}", r.name, r.value));
    let settings = page.settings.into_iter().map(|s| format!("{}: {} {}", s.name, s.value.value, s.unit));
    facts.chain(tables).chain(settings).collect()
}

fn every_setting(kind: Kind) {
    let dir: PathBuf = std::env::temp_dir().join(format!("fluidcraft-left-out-{kind:?}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let plain = base(kind, &dir);
    let check = plain.checked();
    assert!(check.can_run, "{kind:?}: {:?}", check.issues);
    let same = plain.run().unwrap();
    assert_eq!(plain.run().unwrap(), same, "{kind:?}: two runs of the same case differ");
    let first: Vec<Said> = check.issues.clone();
    let mut wrong = vec![];
    // the runs the settings are compared with, by the edits they need
    let mut before: HashMap<String, Result<(Made, Checked, u64), String>> = HashMap::new();
    before.insert("[]".into(), Ok((plain.clone(), check, same)));
    for Setting { name, needs, edits } in settings(kind, &dir) {
        let harmless = HARMLESS.iter().find(|(n, of, _)| *n == name && of(kind)).map(|x| x.2);
        let made = before.entry(serde_json::to_string(&needs).unwrap()).or_insert_with(|| {
            let case = plain.after(&needs)?;
            let check = case.checked();
            if !check.can_run {
                return Err("the check stops what it needs".into());
            }
            let same = case.run().map_err(|e| format!("what it needs stops the run: {e}"))?;
            Ok((case, check, same))
        });
        let (case, check, same) = match made {
            Ok(x) => x,
            Err(e) => {
                println!("{kind:?} | {name} | {e}");
                if e.contains("stops the run") {
                    wrong.push(format!("{name}: {e}"));
                }
                continue;
            }
        };
        // a setting of a model that is left out as a whole needs no word of its own
        let of_a_model_left_out = check.issues.iter().any(|i| leaves_out(&i.rule) && !first.iter().any(|f| f.message == i.message));
        let changed = match case.after(&edits) {
            Ok(c) => c,
            Err(e) => {
                println!("{kind:?} | {name} | refused: {e}");
                if e.contains("unknown field") {
                    wrong.push(format!("{name}: this test does not write it right: {e}"));
                }
                continue;
            }
        };
        let json = |m: &Made| bare(json!([m.case.setup, m.case.solver, m.case.stopping]));
        if json(&changed) == json(case) {
            println!("{kind:?} | {name} | it is set so already");
            continue;
        }
        let now = changed.checked();
        let new: Vec<Said> = now.issues.iter().filter(|i| !check.says(i)).cloned().collect();
        wrong.extend(changed.faulty_fixes(&new).into_iter().map(|e| format!("{name}: {e}")));
        let rules = |of: &dyn Fn(&Said) -> bool| new.iter().filter(|i| of(i)).map(|i| i.rule.as_str()).collect::<BTreeSet<_>>();
        if !now.can_run {
            if kind != Lattice && new.iter().any(|i| i.error && i.message.contains("the run stops at its start")) && changed.stops_at_its_start().is_none() {
                wrong.push(format!("{name}: the check says that the run stops at its start, and it does not: {:?}", rules(&|i| i.error)));
            }
            let led = changed.runs_after_its_fixes().unwrap_or_else(|e| {
                wrong.push(format!("{name}: {e}"));
                format!("BUT {e}")
            });
            println!("{kind:?} | {name} | errors of the check {:?}: {led}", rules(&|i| i.error));
            continue;
        }
        let said = rules(&|i| leaves_out(&i.rule));
        let outcome = match changed.run() {
            Err(e) => {
                wrong.push(format!("{name}: the check has no error, and the run stopped: {e}"));
                format!("STOPPED: {e}")
            }
            Ok(f) if f != *same => {
                let all_the_same = |rule: &&str| CHANGES_ALL_THE_SAME.iter().any(|(r, _)| r == rule);
                if !said.iter().all(all_the_same) || harmless.is_some() {
                    wrong.push(format!("{name}: it changes the run, though it is said to be left out: {said:?} {harmless:?}"));
                }
                if told(&changed.case) == told(&case.case) && !UNSAID.iter().any(|(n, of, _)| *n == name && of(kind)) {
                    wrong.push(format!("{name}: it changes the run, and the report is the same with it and without it"));
                }
                format!("changes the run {said:?}")
            }
            Ok(_) if !said.is_empty() => format!("left out, and said: {said:?}"),
            Ok(_) if of_a_model_left_out => "left out, as the model it belongs to, which is said".into(),
            Ok(_) => match harmless {
                Some(why) => format!("harmless: {why}"),
                None => {
                    wrong.push(format!("{name}: left out without a word (new in the check: {:?})", rules(&|_| true)));
                    format!("SILENT {:?}", rules(&|_| true))
                }
            },
        };
        println!("{kind:?} | {name} | {outcome}");
    }
    std::fs::remove_dir_all(&dir).ok();
    assert!(wrong.is_empty(), "{kind:?}:\n{}", wrong.join("\n"));
}

/// The commands that change the setup are all among the settings tried here, or have a reason not to be.
#[test]
fn every_command_of_the_setup_is_tried() {
    let dir: PathBuf = std::env::temp_dir().join(format!("fluidcraft-left-out-names-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let tried: BTreeSet<&str> = KINDS.iter().flat_map(|k| settings(*k, &dir)).flat_map(|s| s.needs.into_iter().chain(s.edits)).map(|e| e.0).collect();
    std::fs::remove_dir_all(&dir).ok();
    let elsewhere =
        |id: &str| ELSEWHERE.iter().any(|(name, _)| id == *name || id.starts_with(name) && name.ends_with(['.', '_']) || id.ends_with(name) && name.starts_with(['.', '_']));
    let of_the_setup = fluidcraft_api::registry().iter().filter(|c| c.summary.contains("Changes the setup (what is simulated)")).map(|c| c.id);
    let missing: Vec<&str> = of_the_setup.filter(|id| !tried.contains(id) && !elsewhere(id)).collect();
    assert!(missing.is_empty(), "add these to `settings`, or to `ELSEWHERE` with the reason: {missing:?}");
}

#[test]
fn laminar() {
    every_setting(Laminar);
}

#[test]
fn turbulent() {
    every_setting(Turbulent);
}

#[test]
fn in_time() {
    every_setting(Transient);
}

#[test]
fn eddies() {
    every_setting(Eddies);
}

#[test]
fn ideal_gas() {
    every_setting(Gas);
}

#[test]
fn ideal_gas_in_time() {
    every_setting(GasTransient);
}

#[test]
fn free_surface() {
    every_setting(FreeSurface);
}

#[test]
fn turbulent_free_surface() {
    every_setting(FreeSurfaceSst);
}

#[test]
fn two_fluid() {
    every_setting(TwoFluid);
}

#[test]
fn turbulent_two_fluid() {
    every_setting(TwoFluidSst);
}

#[test]
fn density_based() {
    every_setting(DensityBased);
}

#[test]
fn turbulent_density_based() {
    every_setting(DensityBasedSst);
}

#[test]
fn inviscid_density_based() {
    every_setting(DensityBasedInviscid);
}

#[test]
fn density_based_in_time() {
    every_setting(DensityBasedTransient);
}

#[test]
fn lattice() {
    every_setting(Lattice);
}
