// SPDX-License-Identifier: AGPL-3.0-or-later
//! The properties of a node of the setup tree: what the object is set to, in plain words with
//! units, and its automatic values with where they come from ("Auto", or "set by you" with a
//! Reset). Every change is a command of the command layer (`physics.set`, `boundary.set`,
//! `value.set`, …, see [`edit_for`]), so it can be undone and an agent can make the same change.
//!
//! Numbers are typed in the unit shown, or with a unit of their own ("14 t", "12 kn", "15°"), or as
//! an expression ("${U_inf} * 1.2" makes the number follow a parameter), and take effect on Enter,
//! Tab or a click elsewhere; Esc puts the old value back. Dragging the unit beside a number
//! fine-tunes it. The field is [`crate::quantity::Num`].

use crate::setuptree::{boundary, boundary_type, choice_label, new_launch, phase_materials, rename_command, Model, SetupNode, BOUNDARY_TYPES};
use crate::tree::{Command, NodeId};
use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::Case;
use fluidcraft_api::changes::with_unit;
use fluidcraft_api::values::field_dim;
use fluidcraft_case::rheology::{label_of, NonNewtonian, ViscosityLaw};
use fluidcraft_case::fsi::{Acceleration, BeamSpec, CouplingScheme, Structure, Transport};
use fluidcraft_case::setup::{part_length, BoundaryKind, Domain, DomainUnit, FluidSide, Inflow, Initial, InletGiven, InletTurbulence, Phases, Setup, AXIS_SIDES, STANDARD_GRAVITY};
use crate::quantity::{shown_unit, sig6, with_fx, Num, Out, Range, Typed};
use fluidcraft_case::units::{parse_unit, written, Dim, In};
use serde_json::{json, Value};
use std::path::Path;

mod noise;
mod particles;
mod curvature;
mod turbulence_options;
mod periodic;
mod phase_change;
mod property_laws;
mod rotating;
mod fires;
mod gases;
mod reactions;
pub(crate) use reactions::rate_label;
mod roughness;
mod outlet;
mod ventilation;
mod broadband;
mod solar;
mod eulerian;
mod mixture;
mod zones;
mod mooring;
mod evaporation;
mod film;

/// What the panel asked for this frame.
#[derive(Default)]
pub struct Asked {
    /// Commands to run (changes, and nodes to go to).
    pub commands: Vec<Command>,
    /// Values typed that could not be read, to report.
    pub errors: Vec<String>,
    /// The surfaces a list of surfaces has the mouse over, for the 3D views to highlight.
    pub hovered: Option<Vec<String>>,
}

/// The part Studio has read: its file, its size in the file's units, its triangle count.
pub type Loaded<'a> = (&'a Path, [f64; 3], usize);

/// "Set by you": the colour of a value the user set.
const SET: Color32 = Color32::from_rgb(40, 110, 200);

/// Draw the properties of `node`; returns what the user asked for.
pub fn show(ui: &mut egui::Ui, case: &Case, loaded: Option<Loaded>, node: &SetupNode) -> Asked {
    let rows = fluidcraft_api::values::list(&case.setup, false)["values"].as_array().cloned().unwrap_or_default();
    // a physics model's numbers are its physics'
    let bind_node = match node {
        SetupNode::Model(n, _) => SetupNode::Physics(n.clone()).path(),
        n => n.path(),
    };
    let fx = crate::expr_input::Fx::of(case, &bind_node);
    let size = loaded.map(|(_, s, _)| s.map(|v| v * case.tunnel.scale));
    let mut p = Panel { s: &case.setup, c: case, fx, n: node.clone(), path: node.path(), rows, shown: vec![], size, out: Asked::default() };
    match node {
        SetupNode::Part(n) => p.part(ui, n, loaded),
        SetupNode::Material(n) => p.material(ui, n),
        SetupNode::Physics(n) => p.physics(ui, n, None),
        SetupNode::Model(n, m) => p.physics(ui, n, Some(*m)),
        SetupNode::Region(n) => p.region(ui, n),
        SetupNode::Boundary(r, b) => p.boundary(ui, r, b),
        SetupNode::Damping(_, b) => p.damping(ui, b),
        SetupNode::SeaMesh(r) => p.sea(ui, r),
        SetupNode::Body(n) => p.body(ui, n),
        SetupNode::Launch(n) => p.launch(ui, n),
        SetupNode::Mooring(n) => p.mooring(ui, n),
        SetupNode::Panels(n) => p.panels(ui, n),
        SetupNode::Frame(n) => p.frame(ui, n),
        SetupNode::Zone(r, z) => p.zone(ui, r, z),
        SetupNode::Periodic(r, x) => p.pair(ui, r, x),
        SetupNode::Interface(r, x) => p.interface(ui, r, x),
        SetupNode::Solid(n) => p.solid(ui, n),
        SetupNode::Fsi(n) => p.fsi(ui, n),
        SetupNode::Injector(n) => p.injector(ui, n),
        SetupNode::Acoustics => p.acoustics(ui),
        SetupNode::AcousticSource(n) => p.acoustic_source(ui, n),
        SetupNode::Receiver(n) => p.receiver(ui, n),
    }
    // automatic values at this node that its panel does not show in a place of their own
    let own = p.path.clone();
    let model = matches!(node, SetupNode::Model(..));
    if !model && p.rows.iter().any(|r| r["node"] == own.as_str() && !p.was_shown(&own, r)) {
        ui.add_space(6.0);
        ui.strong("Automatic values");
        p.grid(ui, "auto", |me, ui| me.values(ui, &own, None));
    }
    p.out
}

// ------------------------------------------------------------------ values in units

/// Typed values and how they are shown: the one number field of every panel.
pub use crate::quantity::{parse_in, show_in};

/// `drop_height` → "Drop height".
fn sentence(name: &str) -> String {
    let s = name.replace('_', " ");
    let mut c = s.chars();
    c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
}

/// The order automatic values are listed in (the rest follow, alphabetically).
const VALUE_ORDER: [&str; 18] = [
    "friction",
    "drag_area",
    "handoff_height",
    "size",
    "length",
    "strength",
    "time_step",
    "domain_length",
    "domain_width",
    "domain_depth",
    "domain_height",
    "band",
    "band_cell",
    "hull_zone",
    "hull_cell",
    "entry_radius",
    "entry_cell",
    "background_cell_at_hull_zone",
];

/// The label and unit of an automatic value.
pub fn value_label(field: &str) -> (String, String) {
    let (l, u) = match field {
        "friction" => ("Skid friction", ""),
        "drag_area" => ("Air drag area", "m²"),
        "handoff_height" => ("Hand-off height", "m"),
        "size" => ("Panel size", "m"),
        "length" => ("Damping zone", "m"),
        "strength" => ("Strength", "1/s"),
        "time_step" => ("Time step", "s"),
        "domain_length" => ("Sea length", "m"),
        "domain_width" => ("Sea width", "m"),
        "domain_depth" => ("Water depth", "m"),
        "domain_height" => ("Air height", "m"),
        "band" => ("Free-surface band", "m"),
        "band_cell" => ("Band cell", "m"),
        "hull_zone" => ("Hull zone", "m"),
        "hull_cell" => ("Hull cell", "m"),
        "entry_radius" => ("Entry radius", "m"),
        "entry_cell" => ("Entry cell", "m"),
        "background_cell_at_hull_zone" => ("Sea cell at hull zone", "m"),
        "pose" => ("Pose", ""),
        "body_mesh_motion" => ("Body mesh motion", ""),
        "sample_every" => ("Recording interval", "steps"),
        "reference_pressure" => ("Reference sound pressure", "Pa"),
        "mean_flow" => ("Wind tunnel stream", "m/s"),
        "start" => ("Start from", ""),
        "coefficient" => ("Surface tension coefficient", "N/m"),
        "latent_heat" => ("Latent heat of vaporisation", "J/kg"),
        "evaporation_coefficient" => ("Evaporation frequency", "1/s"),
        "condensation_coefficient" => ("Condensation frequency", "1/s"),
        other => return (sentence(other), field_dim(other).map(|d| d.si_unit()).unwrap_or_default()),
    };
    (l.into(), u.into())
}

/// The options of an automatic value that is a word.
fn value_choices(field: &str, current: &str) -> Vec<(String, String, Option<String>)> {
    let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
    match field {
        "pose" => vec![o("hand_off", "Hand-off pose"), o("drawn", "As drawn")],
        "body_mesh_motion" => vec![o("whole_domain", "Whole domain moves"), o("overset", "Overset hull zone")],
        "start" => fluidcraft_case::setup::FlowStart::ALL.iter().map(|f| o(f.id(), f.label())).collect(),
        _ => vec![o(current, &choice_label(current))],
    }
}

/// The label, unit and kind of a setting of a boundary type (`speed`, `pressure`, …).
fn kind_label(k: &str) -> (String, String, Dim) {
    match k {
        "speed" => ("Velocity".into(), "m/s".into(), Dim::VELOCITY),
        "mach" => ("Mach number".into(), String::new(), Dim::NONE),
        "temperature" => ("Static temperature".into(), "°C".into(), Dim::TEMPERATURE),
        "direction" => ("Direction".into(), String::new(), Dim::NONE),
        "pressure" => ("Gauge pressure".into(), "Pa".into(), Dim::PRESSURE),
        "level" => ("Water level".into(), "m".into(), Dim::LENGTH),
        "split" => ("Flow split".into(), String::new(), Dim::NONE),
        "slip" => ("Slip (no friction)".into(), String::new(), Dim::NONE),
        other => {
            let d = field_dim(other);
            (sentence(other), d.map(|d| d.si_unit()).unwrap_or_default(), d.unwrap_or(Dim::NONE))
        }
    }
}

const KIND_ORDER: [&str; 6] = ["mach", "speed", "direction", "level", "pressure", "temperature"];

fn vec3_of(v: &Value) -> Option<[f64; 3]> {
    let a = v.as_array().filter(|a| a.len() == 3)?;
    Some([a[0].as_f64()?, a[1].as_f64()?, a[2].as_f64()?])
}

fn word_of(v: Value) -> String {
    v.as_str().unwrap_or("").to_string()
}

/// A file's unit from its scale to metres.
fn units_of(scale: f64) -> String {
    match fluidcraft::parts::LengthUnit::of_metres(scale) {
        Some(u) => u.label().into(),
        None => format!("× {} to metres", sig6(scale)),
    }
}

/// The lattice Boltzmann solver's start (`case.set` `init`) with `key` changed: `mode` (rest,
/// freestream, precursor), `disturbance`, or the simplified run's `precursor.collision`,
/// `precursor.coarsen`, `precursor.max_reynolds` or `precursor.flow_throughs`.
pub fn lbm_init_edit(init: &fluidcraft::tunnel::InitOpts, key: &str, new: Value) -> Option<Value> {
    let mut j = serde_json::to_value(init).ok()?;
    match key {
        "mode" | "disturbance" => j[key] = new,
        // a grid picked from the drop-down comes as text
        "precursor.coarsen" => j["precursor"]["coarsen"] = json!(new.as_u64().or_else(|| new.as_str()?.parse().ok())?),
        k => {
            let k = k.strip_prefix("precursor.")?;
            j["precursor"].get(k)?;
            j["precursor"][k] = new;
        }
    }
    Some(j)
}

/// Domain `d` (as the panel shows it) with `key` changed: `automatic` (on: each solver sizes it
/// for itself; off: the lengths shown become yours), `unit` (`part_lengths` or `metres`, the
/// lengths converted for parts whose box is `size`, m), a side's free length (`x_min` …
/// `z_max`), or `ground` (on: `z_min` 0, the floor at the parts' lowest point; off: as far as
/// `z_max`). Any change but `automatic` on and `ground` of an automatic domain makes the lengths
/// yours: the ground of an automatic domain moves only its floor (the other sides stay each
/// solver's own). `fluid` moves the fluid `inside` the parts, where there are no lengths, or back
/// `around` them, in an automatic domain.
pub fn domain_edit(d: &Domain, key: &str, new: &Value, size: Option<[f64; 3]>) -> Option<Domain> {
    if key == "fluid" {
        return Some(match serde_json::from_value(new.clone()).ok()? {
            FluidSide::Inside => Domain::inside(),
            FluidSide::Around => Domain::automatic(),
        });
    }
    if key == "ground" && d.automatic {
        return Some(if new.as_bool()? { Domain::automatic_on_ground() } else { Domain::automatic() });
    }
    let mut d = Domain { automatic: false, ..d.clone() };
    match key {
        "automatic" if new.as_bool()? => return Some(Domain::automatic()),
        "automatic" => {}
        "unit" => {
            let unit: DomainUnit = serde_json::from_value(new.clone()).ok()?;
            if unit != d.unit {
                d = d.in_unit(unit, size.filter(|s| part_length(*s) > 0.0)?);
            }
        }
        "ground" => d.z_min = if new.as_bool()? { 0.0 } else { d.z_max },
        k => {
            let v = new.as_f64()?;
            let i = ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"].iter().position(|x| *x == k)?;
            let mut sides = d.sides();
            sides[i] = v;
            d = Domain { unit: d.unit, ..Domain::part_lengths(sides) };
        }
    }
    Some(d)
}

/// A velocity inlet `b` with `key` of its velocity changed: `given` (`speed_and_direction`,
/// `components` or `normal`; from normal, the direction becomes the one the flow came in
/// along), `velocity` (its X, Y and Z components, m/s: the speed and the direction follow),
/// `angles` (the angle of attack and the yaw angle, rad: the direction follows,
/// [`fluidcraft_case::setup::direction_from_angles`]), `speed` or `direction`. `None` for
/// anything else, or a boundary that is not an inlet.
pub fn inlet_edit(b: &fluidcraft_case::setup::Boundary, key: &str, new: &Value) -> Option<BoundaryKind> {
    let BoundaryKind::Inlet { mut speed, mut direction, mut given } = b.kind else { return None };
    match key {
        "given" => {
            let to: InletGiven = serde_json::from_value(new.clone()).ok()?;
            if given == InletGiven::Normal && to != given {
                direction = b.inflow_direction().unwrap_or(direction);
            }
            given = to;
        }
        "speed" => speed = new.as_f64()?,
        "direction" => direction = vec3_of(new)?,
        "velocity" => {
            let v = vec3_of(new)?;
            let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            // a zero velocity keeps its direction
            if s > 0.0 {
                direction = v.map(|c| c / s);
            }
            speed = s;
        }
        "angles" => {
            let a = new.as_array().filter(|a| a.len() == 2)?;
            direction = fluidcraft_case::setup::direction_from_angles(a[0].as_f64()?, a[1].as_f64()?);
        }
        _ => return None,
    }
    Some(BoundaryKind::Inlet { speed, direction, given })
}

/// A mass-flow, volume-flow or total-pressure inlet `b` with `key` of its kind changed:
/// `mass_flow_rate` (kg/s), `volume_flow_rate` (m³/s), `total_pressure` (Pa), `direction_on` (yes:
/// along a direction, starting from the way into the domain through its first side; no: normal to
/// the boundary), `direction`, `temperature_on` (the total temperature, for gas with heat; no:
/// the starting temperature) and `temperature` (K). `None` for anything else or another kind.
pub fn flow_inlet_edit(b: &fluidcraft_case::setup::Boundary, key: &str, new: &Value) -> Option<BoundaryKind> {
    let along = || b.surfaces.iter().find_map(|s| fluidcraft_case::setup::inward_normal(s)).unwrap_or([1.0, 0.0, 0.0]);
    let dir = |d: Option<[f64; 3]>| match key {
        "direction_on" => new.as_bool().map(|on| on.then(|| d.unwrap_or_else(along))),
        "direction" => vec3_of(new).map(Some),
        _ => None,
    };
    Some(match b.kind {
        BoundaryKind::MassFlowInlet { mass_flow_rate, direction } => match key {
            "mass_flow_rate" => BoundaryKind::MassFlowInlet { mass_flow_rate: new.as_f64()?, direction },
            _ => BoundaryKind::MassFlowInlet { mass_flow_rate, direction: dir(direction)? },
        },
        BoundaryKind::VolumeFlowInlet { volume_flow_rate, direction } => match key {
            "volume_flow_rate" => BoundaryKind::VolumeFlowInlet { volume_flow_rate: new.as_f64()?, direction },
            _ => BoundaryKind::VolumeFlowInlet { volume_flow_rate, direction: dir(direction)? },
        },
        BoundaryKind::TotalPressureInlet { total_pressure, direction, temperature } => match key {
            "total_pressure" => BoundaryKind::TotalPressureInlet { total_pressure: new.as_f64()?, direction, temperature },
            "temperature_on" => BoundaryKind::TotalPressureInlet { total_pressure, direction, temperature: new.as_bool()?.then(|| temperature.unwrap_or(293.15)) },
            "temperature" => BoundaryKind::TotalPressureInlet { total_pressure, direction, temperature: Some(new.as_f64()?) },
            _ => BoundaryKind::TotalPressureInlet { total_pressure, direction: dir(direction)?, temperature },
        },
        _ => return None,
    })
}

/// The columns a table gives a velocity profile: the ones named x, y, z and u, v, w (or
/// vx, vy, vz) when it has them, else its first six in order.
fn table_columns(c: &Case, table: &str) -> Value {
    let cols: Vec<String> = c.tables.by_name(table).map(|t| t.columns.iter().map(|c| c.name.clone()).collect()).unwrap_or_default();
    let find = |names: &[&str], i: usize| cols.iter().find(|c| names.contains(&c.to_lowercase().as_str())).or_else(|| cols.get(i)).cloned().unwrap_or_default();
    json!({"name": table, "x": find(&["x"], 0), "y": find(&["y"], 1), "z": find(&["z"], 2),
        "value": [find(&["u", "vx", "ux"], 3), find(&["v", "vy", "uy"], 4), find(&["w", "vz", "uz"], 5)]})
}

/// The command for a change of an inlet's profile file: `profile` (the file's path; null: take
/// the inlet's own speed again) and `profile.method` (`nearest` or `inverse_distance`).
pub fn profile_edit(b: &fluidcraft_case::setup::Boundary, region: &str, key: &str, new: &Value) -> Option<(&'static str, Value)> {
    let profile = match key {
        "profile" => match new.as_str().filter(|f| !f.trim().is_empty()) {
            Some(f) => json!({"file": f.trim(), "method": b.profile.as_ref().map(|p| p.method).unwrap_or_default()}),
            None => Value::Null,
        },
        "profile.method" => {
            let p = b.profile.as_ref()?;
            match &p.table {
                Some(t) => json!({"table": t, "method": new}),
                None => json!({"file": p.file, "method": new}),
            }
        }
        // a case table's columns (the panel sends the whole choice: name, x, y, z, value)
        "profile.table" => json!({"table": new, "method": b.profile.as_ref().map(|p| p.method).unwrap_or_default()}),
        _ => return None,
    };
    Some(("boundary.profile", json!({"region": region, "name": b.name, "profile": profile})))
}

/// The domain of region `r` as its panel shows it: an automatic domain in the lengths the solver
/// that runs takes, the lattice Boltzmann tunnel's own (in part lengths of parts whose box is
/// `size`, m) or the finite-volume mesh's.
pub fn shown_domain(c: &Case, r: &fluidcraft_case::setup::Region, size: Option<[f64; 3]>) -> Domain {
    c.shown_domain(r, size)
}

/// True when the lattice Boltzmann solver runs region `name`: the wind tunnel's region.
fn lattice_region(c: &Case, name: &str) -> bool {
    c.lattice_region(name)
}

// ------------------------------------------------------------------ commands

/// The command that sets `key` of the object at `node` to `new` (a number in SI units, three
/// numbers, a word, a yes/no or a list of surfaces): what each field of the panel runs. `None`
/// when the node has no such setting.
///
/// Keys: a material's `density`, `viscosity`, `thermal` (on/off) and `thermal.<x>`,
/// `sutherland` (on/off) and `sutherland.<x>`, `phase_change` (on/off) and `phase_change.<x>`; a physics' `phases`, `material`, `liquid`, `gas`,
/// `compressible_gas`, `time`, `turbulence`, `gravity` (on/off), `gravity_vector`, `initial`,
/// `velocity`, `level`; a region's `physics` and domain sizes; a boundary's `type`, `kind.<x>`,
/// `damping`, `surfaces`, `motion` and `motion.<x>` (a wall's motion); a sea mesh plan's `hull_length`, `drop_height`, `waves`, `level`; a
/// body's `mass`, `cg`, `inertia`, `motion`, `dof.<0-5>`, `initial_velocity`, `launch` (on/off),
/// `surfaces`; a launch's `ramp_angle`, `ramp_end_height`, `slide_length`; panels' `body`, `surfaces`; a frame's `body` ("" for fixed),
/// `origin`, `x`, `z`; a solid's settings, see [`solid_edit`]; an FSI coupling's, see
/// [`fsi_edit`].
pub fn edit_for(s: &Setup, node: &SetupNode, key: &str, new: Value) -> Option<(&'static str, Value)> {
    match node {
        SetupNode::Part(_) => None,
        SetupNode::Material(n) => {
            let m = s.material(n)?;
            let mut j = serde_json::to_value(&m).ok()?;
            j.as_object_mut()?.remove("provenance");
            match key {
                "density" | "viscosity" => j[key] = new,
                "vapour_pressure" => j[key] = if new.as_f64().is_some_and(|v| v > 0.0) { new } else { Value::Null },
                "thermal" if new.as_bool()? => j["thermal"] = json!({"specific_heat": 1005.0, "conductivity": 0.0253, "expansion": 1.0 / 288.15}),
                "thermal" => j["thermal"] = Value::Null,
                "sutherland" if new.as_bool()? => j["sutherland"] = serde_json::to_value(fluidcraft_case::setup::Sutherland::AIR).ok()?,
                "sutherland" => j["sutherland"] = Value::Null,
                k if k.starts_with("sutherland.") => {
                    let k = k.strip_prefix("sutherland.")?;
                    j["sutherland"].get(k)?;
                    j["sutherland"][k] = new;
                }
                // the viscosity law: a new one starts from its typical parameters at the
                // material's viscosity
                "non_newtonian" => match new.as_str()? {
                    "newtonian" => j["non_newtonian"] = Value::Null,
                    id => j["non_newtonian"] = serde_json::to_value(NonNewtonian::new(ViscosityLaw::starting(id, m.viscosity)?)).ok()?,
                },
                k if k.starts_with("non_newtonian.") => {
                    let k = k.strip_prefix("non_newtonian.")?;
                    // bounds, regularisation and relaxation are automatic until set (null: automatic again)
                    if !["min_viscosity", "max_viscosity", "regularisation", "relaxation"].contains(&k) {
                        j["non_newtonian"].get(k)?;
                    }
                    j["non_newtonian"].as_object()?;
                    j["non_newtonian"][k] = new;
                }
                // melting and solidification: switched on, it starts as a pure substance
                "phase_change" if new.as_bool()? => j["phase_change"] = serde_json::to_value(phase_change::starting(&m)).ok()?,
                "phase_change" => j["phase_change"] = Value::Null,
                k if k.starts_with("phase_change.") => phase_change::set(&mut j, k, new)?,
                k if k.starts_with("law.") => property_laws::set(&m, &mut j, k, new)?,
                k => {
                    let k = k.strip_prefix("thermal.")?;
                    j["thermal"].get(k)?;
                    j["thermal"][k] = new;
                }
            }
            Some(("material.set", json!({ "material": j })))
        }
        SetupNode::Physics(n) | SetupNode::Model(n, _) if key.starts_with("particles") => particles::particles_edit(s, n, key, new),
        SetupNode::Physics(n) | SetupNode::Model(n, _) => physics_edit(s, n, key, new),
        SetupNode::Region(n) => {
            let r = s.regions.by_name(n)?;
            if key == "physics" {
                return Some(("region.set", json!({"name": n, "physics": new})));
            }
            // one opening of the parts, which gets a boundary of its own where its boundary has others
            if let Some(surface) = key.strip_prefix("opening.") {
                let b = r.boundaries.iter().find(|b| b.surfaces.iter().any(|s| s == surface))?;
                return Some(("boundary.type", json!({"region": n, "name": b.name, "surface": surface, "type": new.as_str()?})));
            }
            // its own start, or its physics' again
            if key == "initial" && new.as_str() == Some("physics") {
                return Some(("region.initial", json!({"region": n, "initial": null})));
            }
            if matches!(key, "initial" | "velocity" | "level") || key.starts_with("field.") {
                let current = r.initial.clone().or_else(|| s.physics.by_name(&r.physics).map(|c| c.initial.clone()))?;
                return Some(("region.initial", json!({"region": n, "initial": start_edit(&current, key, new)?})));
            }
            let d = domain_edit(&r.domain, key.strip_prefix("domain.")?, &new, None)?;
            Some(("region.set", json!({"name": n, "domain": d})))
        }
        SetupNode::Boundary(r, b) if key.starts_with("particles") => particles::boundary_edit(s, r, b, key, new),
        SetupNode::Boundary(r, b) if film::is_key(key) => film::boundary_edit(s, r, b, key, new),
        SetupNode::Boundary(r, b) if key.starts_with("dispersed.") => mixture::boundary_edit(r, b, key, new),
        SetupNode::Boundary(r, b) if key.starts_with("eulerian.") => eulerian::boundary_edit(s, r, b, key, new),
        SetupNode::Boundary(r, b) => {
            let bd = boundary(s, r, b)?;
            let mut p = json!({"region": r, "name": b});
            if let Some(k) = key.strip_prefix("thin_wall") {
                let cur = serde_json::to_value(bd.thin_wall.unwrap_or(fluidcraft_case::setup::ThinWall { thickness: 0.005, conductivity: 1.0 })).ok()?;
                let thin = match k.strip_prefix('.') {
                    None if new.as_bool()? => cur,
                    None => Value::Null,
                    Some(f @ ("thickness" | "conductivity")) if bd.thin_wall.is_some() => {
                        let mut t = cur;
                        t[f] = new;
                        t
                    }
                    _ => return None,
                };
                return Some(("boundary.thin_wall", json!({"region": r, "name": b, "thin_wall": thin})));
            }
            if matches!(key, "thermal" | "thermal.value" | "thermal.htc" | "thermal.ambient") {
                let cur = serde_json::to_value(bd.thermal).ok()?;
                let thermal = match (key, new.as_str()) {
                    ("thermal", Some("default")) => Value::Null,
                    ("thermal", Some("adiabatic")) => json!({"type": "adiabatic"}),
                    ("thermal", Some(t @ ("temperature" | "heat_flux"))) => {
                        // keep the number when switching between the two
                        let v = cur["value"].as_f64().unwrap_or(if t == "temperature" { heat_start(s, r) } else { 0.0 });
                        json!({"type": t, "value": v})
                    }
                    ("thermal", Some("convection")) => {
                        json!({"type": "convection", "htc": cur["htc"].as_f64().unwrap_or(10.0), "ambient": cur["ambient"].as_f64().unwrap_or_else(|| heat_start(s, r))})
                    }
                    // the temperature of what flows in: as the physics starts until you give one
                    ("thermal.value", _) if bd.kind.lets_flow_in() && new.is_null() => Value::Null,
                    ("thermal.value", _) if bd.kind.lets_flow_in() => json!({"type": "temperature", "value": new}),
                    ("thermal.value", _) if cur["value"].is_number() => json!({"type": cur["type"], "value": new}),
                    ("thermal.htc" | "thermal.ambient", _) if cur["type"] == "convection" => {
                        let mut t = cur;
                        t[key.strip_prefix("thermal.")?] = new;
                        t
                    }
                    _ => return None,
                };
                return Some(("boundary.thermal", json!({"region": r, "name": b, "thermal": thermal})));
            }
            if key == "backflow" || key == "target_mass_flow" {
                return outlet::boundary_edit(r, b, key, new);
            }
            if key == "direction_frame" {
                let frame = new.as_str().filter(|f| !f.is_empty());
                return Some(("boundary.direction_frame", json!({"region": r, "name": b, "frame": frame})));
            }
            if key == "mass_flow" || key.starts_with("species.") {
                return gases::boundary_edit(r, b, key, new);
            }
            if key == "wind.from" {
                // the parts turn into it: the wind itself runs along +X
                let degrees = (new.as_f64()?.to_degrees() * 1e9).round() / 1e9;
                return Some(("case.set", json!({ "wind_from": degrees })));
            }
            if key == "angle_of_attack" {
                // of the flow round a section, wherever it comes in
                let degrees = (new.as_f64()?.to_degrees() * 1e9).round() / 1e9;
                return Some(("case.set", json!({ "angle_of_attack": degrees })));
            }
            if key == "wind" || key.starts_with("wind.") {
                let mut w = serde_json::to_value(bd.wind.unwrap_or_default()).ok()?;
                let wind = match key.strip_prefix("wind.") {
                    None if new.as_bool()? => w,
                    None => Value::Null,
                    Some(k) => {
                        let gusts = bd.wind?.gusts;
                        match k.strip_prefix("gusts.") {
                            Some(k @ ("intensity" | "length")) if gusts.is_some() => w["gusts"][k] = new,
                            Some(_) => return None,
                            None if k == "gusts" => w[k] = if new.as_bool()? { json!({}) } else { Value::Null },
                            None => {
                                w.get(k)?;
                                w[k] = new;
                            }
                        }
                        w
                    }
                };
                return Some(("boundary.wind", json!({"region": r, "name": b, "wind": wind})));
            }
            if let Some(k) = key.strip_prefix("radiation.") {
                let mut rad = bd.radiation.unwrap_or_default();
                match k {
                    "emissivity" => rad.emissivity = new.as_f64(),
                    "temperature" => rad.temperature = new.as_f64(),
                    _ => return None,
                }
                let rad = (rad != fluidcraft_case::radiation::SurfaceRadiation::default()).then_some(rad);
                return Some(("boundary.radiation", json!({"region": r, "name": b, "radiation": rad})));
            }
            if let Some(k) = key.strip_prefix("solar.") {
                return solar::boundary_edit(r, b, bd, k, new);
            }
            if key == "motion" || key.starts_with("motion.") {
                return rotating::motion_edit(s, r, b, key, new);
            }
            if key == "roughness" || key.starts_with("roughness.") {
                return roughness::roughness_edit(s, r, b, key, new);
            }
            if key == "profile" || key == "profile.method" || key == "profile.table" {
                return profile_edit(bd, r, key, &new);
            }
            if key == "contact_angle" {
                // the box gives radians; the case keeps degrees (None: 90°)
                let angle = new.as_f64().map(|x| (x.to_degrees() * 1e9).round() / 1e9);
                return Some(("boundary.contact_angle", json!({"region": r, "name": b, "angle": angle})));
            }
            if key == "water_level" {
                return Some(("boundary.water_level", json!({"region": r, "name": b, "level": new.as_f64()})));
            }
            if let Some(sc) = key.strip_prefix("scalar.") {
                let (name, flux) = match sc.strip_suffix(".flux") {
                    Some(n) => (n, true),
                    None => (sc, bd.scalars.iter().any(|c| c.scalar == sc && c.flux)),
                };
                let cur = bd.scalars.iter().find(|c| c.scalar == name).map(|c| c.value);
                let value = if sc.ends_with(".flux") { cur.map(|v| json!(v)).unwrap_or(json!(0.0)) } else { new.clone() };
                let flux = if sc.ends_with(".flux") { new.as_bool()? } else { flux };
                return Some(("boundary.scalar", json!({"region": r, "name": b, "scalar": name, "value": value, "flux": flux})));
            }
            match key {
                // the new type starts from values that suit, and the status bar says where from
                "type" => return Some(("boundary.type", json!({"region": r, "name": b, "type": new.as_str()?}))),
                "damping" => p["damping"] = json!(new.as_bool()?),
                "surfaces" => p["surfaces"] = new,
                k => {
                    let k = k.strip_prefix("kind.")?;
                    // a velocity inlet's velocity, as it is given
                    if let Some(kind) = inlet_edit(bd, k, &new).or_else(|| flow_inlet_edit(bd, k, &new)) {
                        p["kind"] = serde_json::to_value(kind).ok()?;
                    } else {
                        let mut kind = serde_json::to_value(&bd.kind).ok()?;
                        kind.get(k)?;
                        kind[k] = new;
                        p["kind"] = kind;
                    }
                }
            }
            Some(("boundary.set", p))
        }
        SetupNode::Damping(r, b) => (key == "remove").then(|| ("boundary.set", json!({"region": r, "name": b, "damping": false}))),
        SetupNode::SeaMesh(r) => {
            if !["hull_length", "drop_height", "waves", "level"].contains(&key) {
                return None;
            }
            let mut p = json!({ "region": r });
            p[key] = new;
            Some(("sea.set", p))
        }
        SetupNode::Body(n) => {
            let mut j = serde_json::to_value(s.bodies.by_name(n)?).ok()?;
            match key {
                "mass" | "cg" | "inertia" | "initial_velocity" | "surfaces" => j[key] = new,
                "motion" => j["motion"] = if new.as_str()? == "free" { json!({"type": "free", "dofs": [true, true, true, true, true, true]}) } else { json!({"type": "fixed"}) },
                "launch" if new.as_bool()? => j["launch"] = new_launch(s),
                "launch" => {
                    j.as_object_mut()?.remove("launch");
                }
                k => {
                    let i: usize = k.strip_prefix("dof.")?.parse().ok()?;
                    j["motion"]["dofs"].get(i)?;
                    j["motion"]["dofs"][i] = new;
                }
            }
            Some(("body.set", json!({ "body": j })))
        }
        SetupNode::Launch(n) => {
            let mut j = serde_json::to_value(s.bodies.by_name(n)?).ok()?;
            if !["ramp_angle", "ramp_end_height", "slide_length"].contains(&key) {
                return None;
            }
            j["launch"].get(key)?;
            j["launch"][key] = new;
            Some(("body.set", json!({ "body": j })))
        }
        SetupNode::Panels(n) => replaced(serde_json::to_value(s.panels.by_name(n)?).ok()?, key, new, &["body", "surfaces"]).map(|j| ("panels.set", json!({ "panels": j }))),
        SetupNode::Zone(r, z) => zones::zone_edit(s, r, z, key, new),
        SetupNode::Periodic(r, x) => periodic::pair_edit(s, r, x, key, new),
        SetupNode::Interface(r, x) => periodic::interface_edit(s, r, x, key, new),
        SetupNode::Injector(n) => particles::injector_edit(s, n, key, new),
        SetupNode::Frame(n) => {
            let new = if key == "body" && new.as_str() == Some("") { Value::Null } else { new };
            replaced(serde_json::to_value(s.frames.by_name(n)?).ok()?, key, new, &["kind", "body", "origin", "x", "z"]).map(|j| ("frame.set", json!({ "frame": j })))
        }
        SetupNode::Solid(n) => solid_edit(s, n, key, new),
        SetupNode::Fsi(n) => fsi_edit(s, n, key, new),
        SetupNode::Acoustics | SetupNode::AcousticSource(_) | SetupNode::Receiver(_) => noise::edit(s, node, key, new),
        SetupNode::Mooring(b) => mooring::edit(s, b, key, new),
    }
}

/// Settings of an FSI coupling that are whole numbers (a number typed is rounded).
const FSI_COUNTS: [&str; 7] = ["max_iterations", "flow_iterations", "reuse_steps", "elements", "modes", "load_steps", "newton_iterations"];

/// The `fsi.set` for a change of an FSI coupling's panel. Keys: `model` (beam, modal,
/// spring_mount, external: a new structure of that kind); a beam's (and a modal model's beam's)
/// `root`, `tip`, `normal`, `support`, `elements`, `youngs_modulus`, `density`, `area`,
/// `second_moment.<0-1>`, `damping_ratio`; a modal model's `modes_from` (beam/file), `file`,
/// `modes`, `damping_ratio`; a spring-mounted body's `mass`, `free.<0-2>`, `stiffness`,
/// `damping`; an external solver's `transport` (listen/connect/process), `address`, `command`,
/// `timeout`; a solid's `corner`, `size`, `divisions`, `clamped.<side>` (on/off), `plane_strain`
/// (none, x, y, z), `density`, `youngs_modulus`, `poisson_ratio`, `material`, `gravity`,
/// `damping_ratio`, `rho_inf`, `load_steps`, `newton_tolerance`, `newton_iterations`; the coupling's `surfaces`, `coupling`, `acceleration`, `relaxation`, `tolerance`,
/// `max_iterations`, `flow_iterations`, `reuse_steps`, `mapping`, `morphing_radius` (null:
/// automatic) and `monitor_point` (null: automatic).
fn fsi_edit(s: &Setup, n: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let mut j = serde_json::to_value(s.fsi.by_name(n)?).ok()?;
    let new = match new.as_f64() {
        Some(x) if FSI_COUNTS.contains(&key) => json!(x.round().max(0.0) as u64),
        _ => new,
    };
    match key {
        "surfaces" | "coupling" | "acceleration" | "relaxation" | "tolerance" | "max_iterations" | "flow_iterations" | "reuse_steps" | "mapping" | "monitor_point" => j[key] = new,
        "morphing_radius" => match new.as_f64() {
            Some(r) if r > 0.0 => j["morphing"]["radius"] = new,
            _ => {
                j["morphing"].as_object_mut()?.remove("radius");
            }
        },
        "model" => j["structure"] = serde_json::to_value(crate::setuptree::new_structure(new.as_str()?)?).ok()?,
        _ => {
            let st = j.get_mut("structure")?;
            let model = st["model"].as_str()?.to_string();
            match (model.as_str(), key) {
                ("modal", "modes_from") => {
                    let beam = serde_json::to_value(crate::setuptree::new_structure("modal")?).ok()?["beam"].clone();
                    let o = st.as_object_mut()?;
                    match new.as_str()? {
                        "file" => {
                            o.remove("beam");
                            o.insert("file".into(), json!("modes.json"));
                        }
                        "beam" => {
                            o.remove("file");
                            o.insert("beam".into(), beam);
                        }
                        _ => return None,
                    }
                }
                ("modal", "file") => {
                    st.get("file")?;
                    st["file"] = new;
                }
                ("modal", "modes" | "damping_ratio") | ("spring_mount", "mass" | "stiffness" | "damping") | ("external", "timeout") => st[key] = new,
                ("solid", "corner" | "size" | "density" | "youngs_modulus" | "poisson_ratio" | "material" | "gravity" | "damping_ratio" | "rho_inf" | "load_steps" | "newton_tolerance" | "newton_iterations") => st[key] = new,
                ("solid", "divisions") => {
                    let d = vec3_of(&new)?;
                    st["divisions"] = json!(d.map(|x| x.round().max(1.0) as u64));
                }
                ("solid", "plane_strain") => match new.as_str()? {
                    "none" => {
                        st.as_object_mut()?.remove("plane_strain");
                    }
                    a @ ("x" | "y" | "z") => st["plane_strain"] = json!(a),
                    _ => return None,
                },
                ("solid", k) if k.starts_with("clamped.") => {
                    let side = k.strip_prefix("clamped.")?;
                    let sides = st["clamped"].as_array()?.clone();
                    let has = sides.iter().any(|x| x.as_str() == Some(side));
                    let ok = ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"].contains(&side);
                    if !ok {
                        return None;
                    }
                    let mut list: Vec<Value> = sides.into_iter().filter(|x| x.as_str() != Some(side)).collect();
                    if new.as_bool()? {
                        list.push(json!(side));
                    } else if !has {
                        return None;
                    }
                    st["clamped"] = json!(list);
                }
                ("external", "transport") => {
                    let address = st["transport"]["address"].as_str().unwrap_or("127.0.0.1:50211").to_string();
                    st["transport"] = match new.as_str()? {
                        t @ ("listen" | "connect") => json!({"type": t, "address": address}),
                        "process" => json!({"type": "process", "command": "", "args": []}),
                        _ => return None,
                    };
                }
                ("external", "address" | "command") => {
                    st["transport"].get(key)?;
                    st["transport"][key] = new;
                }
                ("beam" | "modal" | "spring_mount", k) => {
                    let o = if model == "modal" { st.get_mut("beam")? } else { st };
                    match k.split_once('.') {
                        Some((a, i)) if ["second_moment", "free"].contains(&a) => {
                            let i: usize = i.parse().ok()?;
                            o.get(a)?.get(i)?;
                            o[a][i] = new;
                        }
                        None if model != "spring_mount" && ["root", "tip", "normal", "support", "elements", "youngs_modulus", "density", "area", "damping_ratio"].contains(&k) => o[k] = new,
                        _ => return None,
                    }
                }
                _ => return None,
            }
        }
    }
    Some(("fsi.set", json!({ "fsi": j })))
}

/// The density of the fluid of the case's first region, kg/m³, when it is one fluid.
fn fluid_density(s: &Setup) -> Option<f64> {
    let r = s.regions.get(0)?;
    match &s.physics.by_name(&r.physics)?.phases {
        Phases::Single { material, .. } => s.material(material).map(|m| m.density),
        _ => None,
    }
}

/// The starting temperature of solid `x` (K): its own, else the physics' of the first region.
fn solid_start(s: &Setup, x: &fluidcraft_case::solid::Solid) -> f64 {
    x.initial_temperature.unwrap_or_else(|| s.regions.get(0).map_or(288.15, |r| heat_start(s, &r.name)))
}

/// A `solid.*` command for a change of a solid's panel: `part`, `material` (the library's
/// values), `density`, `specific_heat`, `conductivity` (your own values, locked),
/// `orthotropic` (on/off) and `orthotropic_k` (three conductivities), `heat_source` (none,
/// per_volume, total) and `heat_source.value`, `initial_temperature` and `cell_size` (null:
/// the physics' and automatic); a thin wall's `thickness` and `surfaces`; `outside` (a condition
/// type) and `outside.<value, coefficient, ambient>`; a part's surface condition `bc:<surface>`
/// (a condition type, or `fluid` to exchange heat with what touches it) and
/// `bc.<value, coefficient, ambient>:<surface>`; its contact with another solid
/// `joint:<solid>` (perfect, resistance, layer, insulated) and
/// `joint.<value, thickness, conductivity>:<solid>`.
fn solid_edit(s: &Setup, n: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    use fluidcraft_case::solid::SolidShape;
    let x = s.solids.by_name(n)?;
    let mut p = x.properties.value;
    let own = |p: fluidcraft_case::solid::SolidProperties| Some(("solid.material", json!({"name": n, "material": x.material, "properties": p})));
    match key {
        "material" => return Some(("solid.material", json!({"name": n, "material": new}))),
        "density" => p.density = new.as_f64()?,
        "specific_heat" => p.specific_heat = new.as_f64()?,
        "conductivity" => p.conductivity = new.as_f64()?,
        "orthotropic" => p.orthotropic = new.as_bool()?.then_some([p.conductivity; 3]),
        "orthotropic_k" => p.orthotropic = Some(vec3_of(&new)?),
        "heat_source" => {
            let v = x.heat_source.map_or(0.0, |h| h.value());
            let h = match new.as_str()? {
                "none" => Value::Null,
                t @ ("per_volume" | "total") => json!({"type": t, "value": v}),
                _ => return None,
            };
            return Some(("solid.heat_source", json!({"name": n, "heat_source": h})));
        }
        "heat_source.value" => {
            let mut h = serde_json::to_value(x.heat_source?).ok()?;
            h["value"] = new;
            return Some(("solid.heat_source", json!({"name": n, "heat_source": h})));
        }
        _ => {
            if let Some((field, surface)) = key.strip_prefix("bc").and_then(|k| k.split_once(':')) {
                if !matches!(x.shape, SolidShape::Part { .. }) {
                    return None;
                }
                let c = condition_edit(x.condition_of(surface), field.strip_prefix('.'), new, solid_start(s, x))?;
                return Some(("solid.boundary", json!({"name": n, "surfaces": [surface], "condition": c})));
            }
            if let Some((field, other)) = key.strip_prefix("joint").and_then(|k| k.split_once(':')) {
                let c = joint_edit(fluidcraft_case::solid::joint(s, n, other), field.strip_prefix('.'), new)?;
                return Some(("solid.contact", json!({"solids": [n, other], "contact": c})));
            }
            if let (SolidShape::Part { .. }, Some(field)) = (&x.shape, key.strip_prefix("outside")) {
                let c = condition_edit(x.outside, field.strip_prefix('.'), new, solid_start(s, x))?;
                // (no heat is what a solid has until it is given something else)
                let c = if c["type"] == "adiabatic" { Value::Null } else { c };
                return Some(("solid.outside", json!({"name": n, "condition": c})));
            }
            let mut j = serde_json::to_value(x).ok()?;
            j.as_object_mut()?.remove("provenance");
            match (&x.shape, key) {
                (SolidShape::Part { .. }, "part") => j["shape"]["part"] = new,
                (SolidShape::ThinWall { .. }, "thickness" | "surfaces") => j["shape"][key] = new,
                (_, "initial_temperature" | "cell_size") => j[key] = new,
                (SolidShape::ThinWall { outside, .. }, k) => {
                    let field = k.strip_prefix("outside")?;
                    let c = condition_edit(Some(*outside), field.strip_prefix('.'), new, solid_start(s, x))?;
                    if c.is_null() {
                        return None;
                    }
                    j["shape"]["outside"] = c;
                }
                _ => return None,
            }
            return Some(("solid.set", json!({ "solid": j })));
        }
    }
    own(p)
}

/// A solid's surface condition after a change: its type (`field` None, `new` a type, or
/// `fluid` for none: heat crosses to the fluid), keeping its numbers where they carry over, or
/// one of its numbers. `start` is the solid's starting temperature, K.
fn condition_edit(cur: Option<fluidcraft_case::solid::SolidBc>, field: Option<&str>, new: Value, start: f64) -> Option<Value> {
    use fluidcraft_case::solid::SolidBc;
    if let Some(f) = field {
        let mut c = serde_json::to_value(cur?).ok()?;
        c.get(f)?;
        c[f] = new;
        return Some(c);
    }
    // the temperature a new condition starts from: the old one's, else the solid's start
    let t = match cur {
        Some(SolidBc::Temperature { value }) => value,
        Some(SolidBc::Convection { ambient, .. }) => ambient,
        _ => start,
    };
    Some(match new.as_str()? {
        "fluid" => Value::Null,
        "adiabatic" => json!({"type": "adiabatic"}),
        "temperature" => json!({"type": "temperature", "value": t}),
        "heat_flux" => json!({"type": "heat_flux", "value": 0.0}),
        "convection" => json!({"type": "convection", "coefficient": 10.0, "ambient": t}),
        _ => return None,
    })
}

/// The contact between two solids after a change: its kind (`field` None), with the numbers of a
/// common joint to start from, or one of its numbers.
fn joint_edit(cur: Option<fluidcraft_case::solid::Joint>, field: Option<&str>, new: Value) -> Option<Value> {
    if let Some(f) = field {
        let mut c = serde_json::to_value(cur?).ok()?;
        c.get(f)?;
        c[f] = new;
        return Some(c);
    }
    let was = cur.map(|j| j.resistance()).filter(|r| r.is_finite() && *r > 0.0);
    Some(match new.as_str()? {
        "perfect" => json!({"type": "perfect"}),
        // (the middle of what is measured of most joints)
        "resistance" => json!({"type": "resistance", "value": was.unwrap_or(5e-5)}),
        // thermal paste of 0.1 mm
        "layer" => json!({"type": "layer", "thickness": 1e-4, "conductivity": was.map_or(3.0, |r| 1e-4 / r)}),
        "insulated" => json!({"type": "insulated"}),
        _ => return None,
    })
}

/// The object (as JSON) with `key` set to `new`, for its `.set` command.
fn replaced(mut j: Value, key: &str, new: Value, keys: &[&str]) -> Option<Value> {
    if !keys.contains(&key) {
        return None;
    }
    j[key] = new;
    Some(j)
}

/// A `waves.set` for a change of the waves panel: `waves` (on/off), `waves.kind`
/// (regular/irregular), `waves.height`, `waves.period`, `waves.theory` ("auto" or a theory),
/// `waves.spectrum` (jonswap/pierson_moskowitz), `waves.hs`, `waves.tp`, `waves.gamma` (0 =
/// automatic), `waves.seed`, `waves.heading`, `waves.start`, `waves.depth` (0 = from the mesh).
fn waves_edit(c: &fluidcraft_case::setup::Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    use fluidcraft_case::setup::Waves;
    let set = |w: Option<Value>| Some(("waves.set", json!({"physics": c.name, "waves": w})));
    if key == "waves" {
        return set(new.as_bool()?.then(|| serde_json::to_value(Waves::regular(1.0, 8.0)).unwrap_or_default()));
    }
    let k = key.strip_prefix("waves.")?;
    let w = c.waves.as_ref()?;
    let mut j = serde_json::to_value(w).ok()?;
    let (h, t) = (w.height(), w.period());
    match k {
        "kind" => {
            j["wave"] = match new.as_str()? {
                "regular" => json!({"kind": "regular", "height": h, "period": t}),
                "irregular" => json!({"kind": "irregular", "spectrum": {"kind": "jonswap", "hs": h, "tp": t}}),
                _ => return None,
            }
        }
        "height" | "period" => j["wave"][k] = new,
        "theory" => j["wave"]["theory"] = if new.as_str() == Some("auto") { Value::Null } else { new },
        "spectrum" => {
            let g = j["wave"]["spectrum"]["gamma"].clone();
            j["wave"]["spectrum"] = json!({"kind": new.as_str()?, "hs": h, "tp": t});
            if new.as_str() == Some("jonswap") && !g.is_null() {
                j["wave"]["spectrum"]["gamma"] = g;
            }
        }
        "hs" | "tp" => j["wave"]["spectrum"][k] = new,
        "gamma" => j["wave"]["spectrum"]["gamma"] = if new.as_f64()? > 0.0 { new } else { Value::Null },
        "seed" => j["wave"]["seed"] = json!(new.as_f64()?.max(0.0) as u64),
        "depth" => j["depth"] = if new.as_f64()? > 0.0 { new } else { Value::Null },
        "heading" | "start" => j[k] = new,
        _ => return None,
    }
    set(Some(j))
}

/// The starting temperature of the physics of region `r` (K), or 15 °C.
fn heat_start(s: &Setup, r: &str) -> f64 {
    s.regions.by_name(r).and_then(|r| s.physics.by_name(&r.physics)).and_then(|c| c.energy.as_ref()).map_or(288.15, |e| e.initial_temperature)
}

/// An `energy.set` or `scalar.*` for a change of the heat panel: `energy` (on/off),
/// `energy.<field>` (initial_temperature, buoyancy, reference_temperature, turbulent_prandtl),
/// `scalar.add` (a new gas with a free name), `scalar.<name>.remove`, `scalar.<name>.<field>`.
fn heat_edit(c: &fluidcraft_case::setup::Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    use fluidcraft_case::setup::{Energy, PassiveScalar};
    if key == "energy" {
        let e = new.as_bool()?.then(|| serde_json::to_value(Energy::at(288.15)).unwrap_or_default());
        return Some(("energy.set", json!({"physics": c.name, "energy": e})));
    }
    if key == "energy.radiation" || key.starts_with("energy.radiation.") {
        return radiation_edit(c, key, new);
    }
    if let Some(k) = key.strip_prefix("energy.") {
        let mut j = serde_json::to_value(c.energy.as_ref()?).ok()?;
        match k {
            "initial_temperature" | "buoyancy" | "turbulent_prandtl" => j[k] = new,
            "reference_temperature" => j[k] = if new.as_f64().is_some_and(|v| v > 0.0) { new } else { Value::Null },
            _ => return None,
        }
        return Some(("energy.set", json!({"physics": c.name, "energy": j})));
    }
    let k = key.strip_prefix("scalar.")?;
    if k == "add" {
        let name = (1..).map(|i| if i == 1 { "Gas".to_string() } else { format!("Gas {i}") }).find(|n| !c.scalars.iter().any(|x| &x.name == n))?;
        return Some(("scalar.add", json!({"physics": c.name, "scalar": PassiveScalar::gas(&name)})));
    }
    let (name, field) = k.rsplit_once('.')?;
    let sc = c.scalars.iter().find(|x| x.name == name)?;
    if field == "remove" {
        return Some(("scalar.remove", json!({"physics": c.name, "name": name})));
    }
    let mut j = serde_json::to_value(sc).ok()?;
    match field {
        "diffusivity" | "turbulent_schmidt" | "initial" | "fraction" | "unit" => j[field] = new,
        "expansion" => j[field] = if new.as_f64().is_some_and(|v| v != 0.0) { new } else { Value::Null },
        _ => return None,
    }
    Some(("scalar.add", json!({"physics": c.name, "scalar": j})))
}

/// A `radiation.set` for a change of the heat panel's radiation: `energy.radiation` (on/off:
/// discrete ordinates through a clear gas), `energy.radiation.model` (an id),
/// `energy.radiation.order` ("4", "6" or "8"), `energy.radiation.absorption`, `.scattering`,
/// `.refractive_index`, `.every` (outer iterations per solve).
fn radiation_edit(c: &fluidcraft_case::setup::Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    use fluidcraft_case::radiation::{Radiation, RadiationModel};
    let e = c.energy.as_ref()?;
    let set = |r: Option<&Radiation>| Some(("radiation.set", json!({"physics": c.name, "radiation": r})));
    if key == "energy.radiation" {
        return set(new.as_bool()?.then(|| Radiation::new(RadiationModel::DiscreteOrdinates)).as_ref());
    }
    let mut r = e.radiation.clone()?;
    match key.strip_prefix("energy.radiation.")? {
        "model" => r.model = RadiationModel::ALL.into_iter().find(|m| Some(m.id()) == new.as_str())?,
        "order" => r.order = new.as_str()?.parse().ok()?,
        "absorption" => r.absorption = new.as_f64()?,
        "scattering" => r.scattering = new.as_f64()?,
        "refractive_index" => r.refractive_index = new.as_f64()?,
        "every" => r.every = Some(new.as_f64()?.round().max(1.0) as u32),
        _ => return None,
    }
    set(Some(&r))
}

/// A `cavitation.set` for a change of the cavitation panel: `cavitation` (on/off),
/// `cavitation.model` (a model id, with its default constants), `cavitation.<constant>` of the
/// model and `cavitation.reference_pressure`.
fn cavitation_edit(c: &fluidcraft_case::setup::Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    use fluidcraft_case::setup::{Cavitation, CavitationModel};
    let set = |cv: Option<Value>| Some(("cavitation.set", json!({"physics": c.name, "cavitation": cv})));
    if key == "cavitation" {
        return set(new.as_bool()?.then(|| serde_json::to_value(Cavitation::default()).unwrap_or_default()));
    }
    let k = key.strip_prefix("cavitation.")?;
    let mut j = serde_json::to_value(c.cavitation.as_ref()?).ok()?;
    match k {
        "model" => j["model"] = serde_json::to_value(CavitationModel::from_id(new.as_str()?)?).ok()?,
        "reference_pressure" => j[k] = new,
        _ => {
            j["model"].get(k)?;
            j["model"][k] = new;
        }
    }
    set(Some(j))
}

/// The calm-water level of a physics, or 0 m: where a new start layer goes.
fn calm_level(c: &fluidcraft_case::setup::Continuum) -> f64 {
    match c.initial {
        fluidcraft_case::setup::Initial::CalmWater { level } => level,
        _ => 0.0,
    }
}

/// A fluid to put between the liquid and the gas of `c` that is not one of its fluids yet: a
/// material lighter than the liquid and heavier than the gas, the setup's own first, or else
/// "Oil" (which the case check then asks to be added under materials).
fn next_fluid(s: &Setup, c: &fluidcraft_case::setup::Continuum, taken: &[String]) -> String {
    let mats = phase_materials(&c.phases);
    let rho = |m: &str| s.material(m).map(|x| x.density);
    let (top, bottom) = match &c.phases {
        Phases::FreeSurface { liquid, gas, .. } => (rho(liquid), rho(gas)),
        Phases::Single { material } => (rho(material), rho(fluidcraft_case::multiphase::DEFAULT_GAS)),
    };
    let free = |m: &String| !mats.contains(&m.as_str()) && !taken.contains(m);
    let between = |m: &fluidcraft_case::setup::Material| top.is_some_and(|t| m.density < t) && bottom.is_some_and(|b| m.density > b);
    let own = s.materials.iter().chain(fluidcraft_case::setup::materials().iter()).find(|m| free(&m.name) && between(m)).map(|m| m.name.clone());
    own.unwrap_or_else(|| (1..).map(|i| if i == 1 { "Oil".to_string() } else { format!("Oil {i}") }).find(|n| free(n)).unwrap_or_default())
}

/// A `multiphase.set` for a change of the more-fluids panel: `multiphase` (on/off: on puts one
/// fluid in a 0.1 m layer on the calm water), `multiphase.fluid.add`, `multiphase.fluid.<i>`
/// (another material for the i-th fluid in between; its starts follow),
/// `multiphase.fluid.<i>.remove` (with its starts), `multiphase.start.add` (a 0.1 m layer on
/// the highest one, for the first fluid that starts nowhere), `multiphase.start.<i>.<field>`
/// (material; type, layer or box; from and to of a layer; min and max of a box) and
/// `multiphase.start.<i>.remove`. A box made from a layer spans the layer's heights along z
/// and 1 m across; a layer made from a box its heights along z.
fn multiphase_edit(s: &Setup, c: &fluidcraft_case::setup::Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    use fluidcraft_case::setup::{Multiphase, PhaseStart, StartRegion};
    let set = |mp: Option<Multiphase>| Some(("multiphase.set", json!({"physics": c.name, "multiphase": mp})));
    let level = calm_level(c);
    if key == "multiphase" {
        return set(new.as_bool()?.then(|| Multiphase::layer(&next_fluid(s, c, &[]), level, level + 0.1)));
    }
    let mut mp = c.multiphase.clone()?;
    let index = |i: &str, len: usize| i.parse::<usize>().ok().filter(|&i| i < len);
    match key.strip_prefix("multiphase.")?.split('.').collect::<Vec<_>>().as_slice() {
        ["fluid", "add"] => {
            let f = next_fluid(s, c, &mp.fluids);
            mp.fluids.push(f);
        }
        ["fluid", i] => {
            let i = index(i, mp.fluids.len())?;
            let (old, name) = (mp.fluids[i].clone(), new.as_str()?.to_string());
            mp.fluids[i] = name.clone();
            mp.start.iter_mut().filter(|x| x.material == old).for_each(|x| x.material = name.clone());
        }
        ["fluid", i, "remove"] => {
            let i = index(i, mp.fluids.len())?;
            let old = mp.fluids.remove(i);
            mp.start.retain(|x| x.material != old);
        }
        ["start", "add"] => {
            let f = mp.fluids.iter().find(|f| !mp.start.iter().any(|x| &x.material == *f)).or(mp.fluids.first())?.clone();
            let top = mp.start.iter().filter_map(|x| if let StartRegion::Layer { to, .. } = x.region { Some(to) } else { None }).fold(level, f64::max);
            mp.start.push(PhaseStart { material: f, region: StartRegion::Layer { from: top, to: top + 0.1 } });
        }
        ["start", i, "remove"] => {
            let i = index(i, mp.start.len())?;
            mp.start.remove(i);
        }
        ["start", i, field] => {
            let i = index(i, mp.start.len())?;
            let st = &mut mp.start[i];
            let v3 = |v: &Value| -> Option<[f64; 3]> { serde_json::from_value(v.clone()).ok() };
            match (*field, &mut st.region) {
                ("material", _) => st.material = new.as_str()?.to_string(),
                ("type", r) => {
                    *r = match (new.as_str()?, *r) {
                        ("layer", StartRegion::Box { min, max }) => StartRegion::Layer { from: min[2], to: max[2] },
                        ("box", StartRegion::Layer { from, to }) => StartRegion::Box { min: [-0.5, -0.5, from], max: [0.5, 0.5, to] },
                        _ => return None,
                    }
                }
                ("from", StartRegion::Layer { from, .. }) => *from = new.as_f64()?,
                ("to", StartRegion::Layer { to, .. }) => *to = new.as_f64()?,
                ("min", StartRegion::Box { min, .. }) => *min = v3(&new)?,
                ("max", StartRegion::Box { max, .. }) => *max = v3(&new)?,
                _ => return None,
            }
        }
        _ => return None,
    }
    set(Some(mp))
}

/// A change to a start, a physics' or a region's own: the start it makes, as JSON. Keys:
/// `initial` (uniform, from_inlets, field, calm_water), `velocity`, `level`, `field.<0-2>` (the
/// expression of the X, Y or Z component).
fn start_edit(current: &Initial, key: &str, new: Value) -> Option<Value> {
    let mut i = serde_json::to_value(current).ok()?;
    match key {
        "initial" => {
            // expressions start from the uniform velocity there was
            let v = match current {
                Initial::Uniform { velocity } => *velocity,
                _ => [0.0; 3],
            };
            i = match new.as_str()? {
                "uniform" => json!({"type": "uniform", "velocity": [0.0, 0.0, 0.0]}),
                "calm_water" => json!({"type": "calm_water", "level": 0.0}),
                "from_inlets" => json!({"type": "from_inlets"}),
                "field" => json!({"type": "field", "velocity": v.map(|x| format!("{} m/s", sig6(x)))}),
                _ => return None,
            };
        }
        "velocity" | "level" => {
            i.get(key)?;
            i[key] = new;
        }
        k => {
            let c: usize = k.strip_prefix("field.")?.parse().ok()?;
            i["velocity"].as_array()?.get(c)?.as_str()?;
            i["velocity"][c] = json!(new.as_str()?);
        }
    }
    Some(i)
}

fn physics_edit(s: &Setup, n: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let c = s.physics.by_name(n)?;
    if key == "waves" || key.starts_with("waves.") {
        return waves_edit(c, key, new);
    }
    if key == "energy" || key.starts_with("energy.") || key.starts_with("scalar.") {
        return heat_edit(c, key, new);
    }
    if key == "curvature_correction" || key.starts_with("curvature_correction.") {
        return curvature::curvature_edit(c, key, new);
    }
    if turbulence_options::is_option_key(key) {
        return turbulence_options::options_edit(c, key, new);
    }
    // LES and DES settings and the time statistics: one field of scale_resolving.set
    if let Some(field) = key.strip_prefix("scale_resolving.") {
        let mut p = json!({ "physics": n });
        p[field] = new;
        return Some(("scale_resolving.set", p));
    }
    if key == "cavitation" || key.starts_with("cavitation.") {
        return cavitation_edit(c, key, new);
    }
    if key == "multiphase" || key.starts_with("multiphase.") {
        return multiphase_edit(s, c, key, new);
    }
    if gases::is_gas_key(key) {
        return gases::gases_edit(c, key, new);
    }
    if fires::is_fire_key(key) {
        return fires::fires_edit(s, c, key, new);
    }
    if reactions::is_key(key) {
        return reactions::edit(c, key, new);
    }
    if ventilation::is_key(key) {
        return ventilation::edit(c, key, new);
    }
    if broadband::is_key(key) {
        return broadband::edit(c, key, new);
    }
    if solar::is_key(key) {
        return solar::edit(c, key, new);
    }
    if mixture::is_mixture_key(key) {
        return mixture::mixture_edit(s, c, key, new);
    }
    if eulerian::is_key(key) {
        return eulerian::edit(s, c, key, new);
    }
    if let Some(e) = mixture::phases_edit(s, c, key, &new) {
        return Some(e);
    }
    if evaporation::is_key(key) {
        return evaporation::edit(c, key, new);
    }
    if film::is_key(key) {
        return film::edit(c, key, new);
    }
    if key == "surface_tension" {
        return Some(("surface_tension.set", json!({"physics": n, "surface_tension": new.as_bool()?.then(|| json!({}))})));
    }
    if key == "full_viscous_stress" {
        return Some(("full_viscous_stress.set", json!({"physics": n, "on": new.as_bool()?})));
    }
    let mut p = json!({ "name": n });
    let mats = phase_materials(&c.phases);
    match key {
        "phases" => {
            p["phases"] = match new.as_str()? {
                "single" => json!({"type": "single", "material": mats.first()?}),
                "free_surface" => {
                    let liquid = mats.iter().copied().find(|m| s.material(m).is_some_and(|x| x.density > 100.0)).unwrap_or("Water");
                    json!({"type": "free_surface", "liquid": liquid, "gas": "Air"})
                }
                _ => return None,
            }
        }
        "material" | "liquid" | "gas" | "compressible_gas" => {
            let mut ph = serde_json::to_value(&c.phases).ok()?;
            ph.get(key)?;
            ph[key] = new;
            p["phases"] = ph;
        }
        "time" | "turbulence" | "wall_treatment" => p[key] = new,
        "equation_of_state" => {
            p["equation_of_state"] = match new.as_str()? {
                "constant_density" => json!({"type": "constant_density"}),
                "ideal_gas" => serde_json::to_value(fluidcraft_case::setup::EquationOfState::air()).ok()?,
                _ => return None,
            }
        }
        "molar_mass" => {
            let mut e = serde_json::to_value(c.equation_of_state).ok()?;
            e.get(key)?;
            e[key] = new;
            p["equation_of_state"] = e;
        }
        "reference_pressure" => p["reference_pressure"] = new,
        "gravity" if new.as_bool()? => p["gravity"] = json!(c.gravity.unwrap_or(STANDARD_GRAVITY)),
        "gravity" => p["gravity_off"] = json!(true),
        "gravity_vector" => p["gravity"] = new,
        "initial" | "velocity" | "level" => p["initial"] = start_edit(&c.initial, key, new)?,
        k if k.starts_with("field.") => p["initial"] = start_edit(&c.initial, key, new)?,
        // the pressure and the turbulence it starts with
        "initial_pressure" => return Some(("initial.set", json!({"physics": n, "pressure": new}))),
        "initial_turbulence" => {
            let q = match new.as_str()? {
                "inlet" => json!({"physics": n, "turbulence_from_inlet": true}),
                "given" => json!({"physics": n, "turbulence": {"intensity": InletTurbulence::INTENSITY, "viscosity_ratio": InletTurbulence::VISCOSITY_RATIO}}),
                _ => return None,
            };
            return Some(("initial.set", q));
        }
        k if k.starts_with("initial_turbulence.") => {
            let f = k.strip_prefix("initial_turbulence.")?;
            let mut t = serde_json::to_value(c.initial_turbulence?).ok()?;
            t.get(f)?;
            t[f] = new;
            return Some(("initial.set", json!({"physics": n, "turbulence": t})));
        }
        _ => return None,
    }
    Some(("physics.set", p))
}

// ------------------------------------------------------------------ the panel

struct Panel<'a> {
    s: &'a Setup,
    c: &'a Case,
    /// The node's numbers that follow parameters (ƒx).
    fx: crate::expr_input::Fx,
    n: SetupNode,
    /// The node's tree path; the ids of its fields are made from it.
    path: String,
    /// The setup's automatic values (`value.list` rows).
    rows: Vec<Value>,
    /// The automatic values already shown, as (node, field): each is shown once.
    shown: Vec<(String, String)>,
    /// The size of the part Studio has read, m (for what follows from it: the lattice
    /// Boltzmann tunnel's size, the Reynolds number).
    size: Option<[f64; 3]>,
    out: Asked,
}

/// A viscosity law as a curve: μ (Pa·s) over the shear rate γ̇ (1/s) on logarithmic axes, from
/// 10⁻³ to 10⁵ 1/s, within its bounds.
fn viscosity_curve(ui: &mut egui::Ui, nn: &NonNewtonian, id: egui::Id) {
    use egui_plot::{Line, Plot, PlotPoints};
    let (a, b) = (-3.0f64, 5.0f64);
    let pts: Vec<[f64; 2]> = (0..=80)
        .map(|k| {
            let x = a + (b - a) * k as f64 / 80.0;
            [x, nn.viscosity(10f64.powf(x)).log10()]
        })
        .collect();
    let tick = |v: f64| format!("{:.0e}", 10f64.powf(v));
    Plot::new(id)
        .grid_spacing(crate::plotview::GRID)
        .height(120.0)
        .width(230.0)
        .allow_scroll(false)
        .allow_zoom(false)
        .allow_drag(false)
        .x_axis_label("shear rate [1/s]")
        .y_axis_label("μ [Pa·s]")
        .x_axis_formatter(move |m, _| tick(m.value))
        .y_axis_formatter(move |m, _| tick(m.value))
        .show(ui, |p| p.line(Line::new("viscosity", PlotPoints::from(pts))));
}

/// A read-only row.
fn text(ui: &mut egui::Ui, label: &str, value: impl Into<egui::WidgetText>) {
    crate::app::field(ui, label);
    // a long note (a wall's roughness help, the note under a turning wall) on one unbroken line
    // made the panel wider than the window and pushed it out of it
    crate::app::note(ui, value);
    ui.end_row();
}

impl Panel<'_> {
    fn id(&self, key: &str) -> egui::Id {
        egui::Id::unique(("setup props", &self.path, key))
    }

    fn change(&mut self, key: &str, new: Value) {
        // the lattice Boltzmann solver's start is the tunnel's (case.set init)
        if let Some(k) = key.strip_prefix("lbm_init.") {
            match lbm_init_edit(&self.c.tunnel.init, k, new) {
                Some(init) => self.out.commands.push(Command::Exec("case.set".into(), json!({ "init": init }))),
                None => self.out.errors.push(format!("{k} of the lattice Boltzmann start cannot be changed here")),
            }
            return;
        }
        // a region's domain as the panel shows it, converted with the part's size
        if let (SetupNode::Region(n), Some(k)) = (&self.n, key.strip_prefix("domain.")) {
            let d = self.s.regions.by_name(n).and_then(|r| domain_edit(&shown_domain(self.c, r, self.size), k, &new, self.size));
            match d {
                Some(d) => self.out.commands.push(Command::Exec("region.set".into(), json!({"name": n, "domain": d}))),
                None => self.out.errors.push(format!("{k} of the domain cannot be changed here (import the part to change the unit)")),
            }
            return;
        }
        match edit_for(self.s, &self.n, key, new) {
            Some((id, p)) => self.out.commands.push(Command::Exec(id.into(), p)),
            None => self.out.errors.push(format!("{key} of {} cannot be changed here", self.path)),
        }
    }

    fn go(&mut self, n: SetupNode) {
        self.out.commands.push(Command::Select(NodeId::Setup(n)));
    }

    fn grid(&mut self, ui: &mut egui::Ui, salt: &str, body: impl FnOnce(&mut Self, &mut egui::Ui)) {
        let id = self.id(salt);
        // a width at all is what makes a note in the second column wrap at the edge of the panel
        let wide = ui.clip_rect().width();
        egui::Grid::new(id).num_columns(2).max_col_width(wide).striped(true).spacing([10.0, 6.0]).show(ui, |ui| body(self, ui));
    }

    /// A text box that hands over what was typed once the user is done (Enter, Tab or a click
    /// elsewhere); Esc puts the old text back. `check` says what is wrong with the text so far,
    /// which turns it red.
    #[allow(clippy::too_many_arguments)]
    fn text_box(&mut self, ui: &mut egui::Ui, key: &str, what: &str, shown: &str, width: f32, hint: &str, check: &dyn Fn(&str) -> Result<(), String>) -> Option<String> {
        let id = self.id(key);
        // the text being typed lives in egui's memory while the box has the keyboard
        let mut buf = ui.data_mut(|d| d.get_temp::<String>(id)).unwrap_or_else(|| shown.to_string());
        let problem = if buf.trim() == shown.trim() { None } else { check(&buf).err() };
        let mut te = egui::TextEdit::singleline(&mut buf).id(id).desired_width(width).hint_text(hint.to_string());
        if problem.is_some() {
            te = te.text_color(crate::preflight::ERR);
        }
        let r = ui.add(te);
        let r = match &problem {
            Some(p) => r.on_hover_text(p),
            None => r,
        };
        if r.has_focus() {
            ui.data_mut(|d| d.insert_temp(id, buf));
            return None;
        }
        ui.data_mut(|d| d.remove::<String>(id));
        if !r.lost_focus() || ui.input(|i| i.key_pressed(egui::Key::Escape)) || buf.trim() == shown.trim() {
            return None;
        }
        match check(&buf) {
            Ok(()) => Some(buf.trim().to_string()),
            Err(e) => {
                self.out.errors.push(format!("{what}: {e}"));
                None
            }
        }
    }

    /// A number box in `unit` (the caller shows the unit); the new value in SI units once typed.
    /// `None` shows `hint`.
    #[allow(clippy::too_many_arguments)]
    fn num_box(&mut self, ui: &mut egui::Ui, key: &str, what: &str, si: Option<f64>, unit: &str, dim: Dim, width: f32, hint: &str) -> Option<f64> {
        let o = Num::new(self.id(key), si, unit, dim).width(width).hint(hint).show(ui);
        self.typed(what, o)
    }

    /// [`Props::num_box`] without its unit, for a row or a table that writes it once for all its
    /// numbers ([`shown_unit`]).
    #[allow(clippy::too_many_arguments)]
    fn bare_box(&mut self, ui: &mut egui::Ui, key: &str, what: &str, si: Option<f64>, unit: &str, dim: Dim, width: f32, hint: &str) -> Option<f64> {
        let o = Num::new(self.id(key), si, unit, dim).width(width).hint(hint).no_unit().show(ui);
        self.typed(what, o)
    }

    /// A number box in `unit` with the unit after it, which a drag fine-tunes; the new value in
    /// SI units once typed. `None` shows `hint`.
    #[allow(clippy::too_many_arguments)]
    fn unit_box(&mut self, ui: &mut egui::Ui, key: &str, what: &str, si: Option<f64>, unit: &str, dim: Dim, width: f32, hint: &str) -> Option<f64> {
        let o = Num::new(self.id(key), si, unit, dim).width(width).hint(hint).drag(0.0).show(ui);
        self.typed(what, o)
    }

    /// [`Self::unit_box`] with a number the case has, whose menu opens a parameter study of it ("Try several values…").
    fn varied_box(&mut self, ui: &mut egui::Ui, key: &str, what: &str, si: f64, unit: &str, dim: Dim) -> Option<f64> {
        let o = Num::new(self.id(key), Some(si), unit, dim).width(70.0).drag(0.0).vary(self.fx.node(), key).show(ui);
        self.typed(what, o)
    }

    /// "Given as" in the menu of number `f`: the function's row or the table's picker opens, and a
    /// function it followed goes when the number is to be given another way.
    fn given(&mut self, ui: &egui::Ui, f: &str, o: &Out) {
        use crate::given::Given;
        let Some(Typed::Given(way)) = &o.typed else { return };
        match way {
            Given::Function => crate::given::open_function(ui, self.fx.node(), f),
            Given::Table => crate::given::open_picker(ui, self.fx.node(), f),
            Given::Number if self.fx.function(f).1 => self.out.commands.push(crate::given::set_function(self.fx.node(), f, None)),
            _ => {}
        }
    }

    /// The new value field `o` handed over; what was wrong with a text typed goes to the
    /// panel's errors.
    fn typed(&mut self, what: &str, o: Out) -> Option<f64> {
        if let Some(e) = o.error {
            self.out.errors.push(format!("{what}: {e}"));
        }
        match o.typed {
            Some(Typed::Value(v)) => Some(v),
            _ => None,
        }
    }

    /// A number box of ƒx field `f` in `unit`, with the unit after it: an expression of the
    /// parameters typed in it makes the number follow them; the expression box takes its place
    /// when it does. The new value in SI units once typed.
    #[allow(clippy::too_many_arguments)]
    fn fx_box(&mut self, ui: &mut egui::Ui, key: &str, f: &str, what: &str, si: f64, unit: &str, dim: Dim, width: f32) -> Option<f64> {
        let id = self.id(key);
        // Given as > Function and Table (time), for the numbers that can follow one
        let table = crate::given::table_support(self.c, self.fx.node(), f);
        let (function, follows) = self.fx.function(f);
        let make = |values| Num::new(id, Some(si), unit, dim).width(width).drag(0.0).follows(values).table(table).function(function, follows);
        let o = with_fx(ui, Some(&self.fx), f, unit, &mut self.out.commands, make)?;
        self.given(ui, f, &o);
        self.typed(what, o)
    }

    /// The field of the node's binding that row `key` shows (ƒx): a boundary's settings are its
    /// own fields; a physics' gravity, starting velocity and water level are `gravity`,
    /// `initial.velocity` and `initial.level`; what a solid is made of is in its properties.
    fn bind_field(&self, key: &str) -> String {
        match (&self.n, key) {
            (SetupNode::Boundary(..), k) => k.strip_prefix("kind.").unwrap_or(k).to_string(),
            (SetupNode::Physics(_) | SetupNode::Model(..), "gravity_vector") => "gravity".into(),
            (SetupNode::Physics(_) | SetupNode::Model(..) | SetupNode::Region(_), "velocity" | "level") => format!("initial.{key}"),
            (SetupNode::Physics(_) | SetupNode::Model(..), "molar_mass") => format!("equation_of_state.{key}"),
            (SetupNode::Solid(_), "density" | "specific_heat" | "conductivity") => format!("properties.value.{key}"),
            (SetupNode::Solid(_), "thickness") => format!("shape.{key}"),
            (_, k) => k.to_string(),
        }
    }

    /// How the flow starts, a physics' or (`region`) a region's own, which is its physics'
    /// while `init` is None: the start picked, and its velocity, water level or expressions.
    fn start(&mut self, ui: &mut egui::Ui, init: Option<&Value>, calm: Option<String>, region: bool) {
        let mut o: Vec<(String, String, Option<String>)> = vec![];
        if region {
            o.push(("physics".into(), "As its physics".into(), None));
        }
        for (k, l) in [("uniform", "Uniform velocity"), ("from_inlets", "From the inlets"), ("field", "Expressions of x, y, z")] {
            o.push((k.into(), l.into(), None));
        }
        o.push(("calm_water".into(), "Calm water".into(), calm));
        let picked = init.and_then(|i| i["type"].as_str()).unwrap_or("physics");
        self.pick(ui, "initial", "Initial conditions", picked, &o);
        let Some(init) = init else { return };
        if let Some(v) = vec3_of(&init["velocity"]) {
            self.vec3(ui, "velocity", "Starting velocity", v, "m/s", Dim::VELOCITY);
        }
        if let Some(l) = init["level"].as_f64() {
            self.num(ui, "level", "Water level", l, "m", Dim::LENGTH);
        }
        if picked == "from_inlets" {
            ui.label("");
            ui.weak("the first inlet's velocity everywhere; at rest without an inlet");
            ui.end_row();
        }
        if picked == "field" {
            for (i, axis) in ["X", "Y", "Z"].into_iter().enumerate() {
                let t = init["velocity"][i].as_str().unwrap_or("").to_string();
                self.text_row(ui, &format!("field.{i}"), &format!("Velocity {axis}"), &t, "10 m/s * z / 2 m");
            }
        }
    }

    /// A row with a number in `unit`, or the expression it follows (ƒx).
    fn num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, si: f64, unit: &str, dim: Dim) {
        crate::app::field(ui, label);
        let f = self.bind_field(key);
        crate::app::in_row(ui, |ui| {
            // a number that follows a table (Given as: Table (time)) shows the table's row
            if crate::given::table_row(ui, self.c, self.fx.node(), &f, unit, &mut self.out.commands) {
                return;
            }
            if let Some(v) = self.fx_box(ui, key, &f, label, si, unit, dim, 90.0) {
                self.change(key, json!(v));
            }
        });
        ui.end_row();
        // the function it follows, which has the number as its value (Given as: Function)
        if crate::given::function_row(ui, self.c, self.fx.node(), &f, &mut self.out.commands) {
            ui.end_row();
        }
    }

    /// A row with a number the case keeps in `unit` itself rather than in SI units (a rotation
    /// rate in rpm), or the expression it follows (ƒx).
    pub(crate) fn num_in_unit(&mut self, ui: &mut egui::Ui, key: &str, label: &str, v: f64, unit: &str, dim: Dim) {
        crate::app::field(ui, label);
        let f = self.bind_field(key);
        crate::app::in_row(ui, |ui| {
            let si = fluidcraft_case::units::to_si(v, unit).unwrap_or(v);
            if let Some(x) = self.fx_box(ui, key, &f, label, si, unit, dim, 90.0) {
                self.change(key, json!(fluidcraft_case::units::from_si(x, unit).unwrap_or(x)));
            }
        });
        ui.end_row();
    }

    /// Where the wind of the wind tunnel's inlet comes from, as the parts stand: a bearing to type
    /// and the points of the compass to pick from.
    fn wind_from(&mut self, ui: &mut egui::Ui, region: &str, b: &fluidcraft_case::setup::Boundary) {
        let Some(from) = self.c.wind_from().filter(|_| self.c.tunnel_inlet() == Some((region, b.name.as_str()))) else { return };
        crate::app::field(ui, "Wind from");
        crate::app::in_row(ui, |ui| {
            if let Some(why) = self.c.wind_stays() {
                ui.label(fluidcraft_api::site::bearing(from)).on_hover_text(why);
                return;
            }
            let typed = self.varied_box(ui, "wind.from", "Wind from", from.to_radians(), "°", Dim::ANGLE);
            let points: Vec<(String, String, Option<String>)> = fluidcraft_api::site::COMPASS.iter().enumerate().map(|(i, p)| ((45 * i).to_string(), sentence(p), None)).collect();
            let now = if from % 45.0 == 0.0 { from.to_string() } else { "between two".into() };
            let picked = self.combo(ui, "wind.point", &now, &points, 100.0).and_then(|p| p.parse().ok()).map(f64::to_radians);
            if let Some(v) = typed.or(picked) {
                self.change("wind.from", json!(v));
            }
        });
        ui.end_row();
    }

    /// A row with three numbers (a point, a direction, three moments); a line for each of X, Y
    /// and Z when one follows an expression (ƒx).
    #[allow(clippy::too_many_arguments)]
    fn vec3(&mut self, ui: &mut egui::Ui, key: &str, label: &str, v: [f64; 3], unit: &str, dim: Dim) {
        self.vec3_hover(ui, key, label, "", v, unit, dim);
    }

    /// [`Self::vec3`] with a hover on its label.
    #[allow(clippy::too_many_arguments)]
    fn vec3_hover(&mut self, ui: &mut egui::Ui, key: &str, label: &str, hover: &str, v: [f64; 3], unit: &str, dim: Dim) {
        let r = crate::app::field(ui, label);
        if !hover.is_empty() {
            r.on_hover_text(hover);
        }
        let f = self.bind_field(key);
        let parts: Vec<String> = (0..3).map(|i| format!("{f}.{i}")).collect();
        if parts.iter().any(|p| self.fx.active(ui, p)) {
            ui.vertical(|ui| {
                for (i, p) in parts.iter().enumerate() {
                    crate::app::in_row(ui, |ui| {
                        ui.weak(["X", "Y", "Z"][i]);
                        if let Some(x) = self.fx_box(ui, &format!("{key}.{i}"), p, label, v[i], unit, dim, 70.0) {
                            let mut n = v;
                            n[i] = x;
                            self.change(key, json!(n));
                        }
                    });
                }
            });
            ui.end_row();
            return;
        }
        crate::app::in_row(ui, |ui| {
            ui.spacing_mut().item_spacing.x = 3.0;
            let font = egui::TextStyle::Body.resolve(ui.style());
            let shown = shown_unit(unit, dim);
            for (i, p) in parts.iter().enumerate() {
                // as wide as its number needs, so 100000 is never shown cut to 10000
                let w = ui.fonts_mut(|f| f.layout_no_wrap(show_in(v[i], shown), font.clone(), egui::Color32::PLACEHOLDER).size().x);
                // "${h}" typed in one of them makes that one follow it
                let values = self.fx.can_bind(p).then(|| self.fx.values());
                let o = Num::new(self.id(&format!("{key}.{i}")), Some(v[i]), unit, dim).width((w + 16.0).max(48.0)).no_unit().follows(values).show(ui);
                if let Some(Typed::Bind(e)) = &o.typed {
                    let c = self.fx.bind(p, e);
                    self.out.commands.push(c);
                }
                if let Some(x) = self.typed(label, o) {
                    let mut n = v;
                    n[i] = x;
                    self.change(key, json!(n));
                }
            }
            crate::app::unit_after(ui, shown);
            // its X first; then each component has its own
            if parts.iter().all(|p| self.fx.can_bind(p)) {
                self.fx.button(ui, &parts[0]);
            }
        });
        ui.end_row();
    }

    /// A yes/no row; `why_not` greys it out and says why. The box explains itself as its label
    /// does, from the glossary.
    fn check(&mut self, ui: &mut egui::Ui, key: &str, label: &str, on: bool, why_not: Option<&str>) {
        crate::app::field(ui, label);
        let mut v = on;
        let r = ui.add_enabled(why_not.is_none(), egui::Checkbox::without_text(&mut v));
        let r = match fluidcraft_api::glossary::lookup(label) {
            Some(t) => r.on_hover_text(fluidcraft_api::glossary::tooltip(t)),
            None => r,
        };
        if let Some(w) = why_not {
            r.on_disabled_hover_text(w);
        }
        if v != on {
            self.change(key, json!(v));
        }
        ui.end_row();
    }

    /// A drop-down of `options` (value, label, why it cannot be picked now); the value picked. It
    /// ends at the edge of a narrow panel, where a long choice takes two lines.
    fn combo(&mut self, ui: &mut egui::Ui, key: &str, current: &str, options: &[(String, String, Option<String>)], width: f32) -> Option<String> {
        let shown = options.iter().find(|o| o.0 == current).map(|o| o.1.clone()).unwrap_or_else(|| choice_label(current));
        let mut picked = None;
        egui::ComboBox::from_id_salt(self.id(key)).selected_text(shown).width(width.min(crate::app::room(ui).max(60.0))).show_ui(ui, |ui| {
            for (v, l, why) in options {
                let r = ui.add_enabled(why.is_none(), egui::Button::selectable(v == current, l.as_str()));
                let r = match why {
                    Some(w) => r.on_disabled_hover_text(w),
                    // an option named as a glossary term (a turbulence model) explains itself,
                    // with the STAR-CCM+ and Fluent names
                    None => match fluidcraft_api::glossary::lookup(l).filter(|t| t.term == l.as_str()) {
                        Some(t) => r.on_hover_text(fluidcraft_api::glossary::tooltip(t)),
                        None => r,
                    },
                };
                if r.clicked() && v != current {
                    picked = Some(v.clone());
                }
            }
        });
        picked
    }

    /// A row with a drop-down.
    fn pick(&mut self, ui: &mut egui::Ui, key: &str, label: &str, current: &str, options: &[(String, String, Option<String>)]) {
        crate::app::field(ui, label);
        if let Some(v) = self.combo(ui, key, current, options, 170.0) {
            self.change(key, json!(v));
        }
        ui.end_row();
    }

    /// A row of links to other nodes.
    fn links(&mut self, ui: &mut egui::Ui, label: &str, items: Vec<(String, SetupNode)>) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if items.is_empty() {
                ui.weak("none");
            }
            for (t, n) in items {
                if ui.link(t).clicked() {
                    self.go(n);
                }
            }
        });
        ui.end_row();
    }

    /// The name, for objects that can be renamed (`setup.rename`: what refers to it follows).
    fn name(&mut self, ui: &mut egui::Ui) {
        let n = self.n.clone();
        if n.object(self.s).is_none() {
            return;
        }
        crate::app::field(ui, "Name");
        let check = |t: &str| {
            if t.trim().is_empty() {
                Err("a name cannot be empty".to_string())
            } else if t.contains('/') {
                Err("a name cannot contain \"/\"".to_string())
            } else {
                Ok(())
            }
        };
        if let Some(new) = self.text_box(ui, "name", "Name", &n.label(), 170.0, "", &check) {
            if let Some(c) = rename_command(self.s, &n, &new) {
                self.out.commands.push(c);
            }
        }
        ui.end_row();
    }

    /// Whether the automatic value `row` of `vnode` is on the panel already.
    fn was_shown(&self, vnode: &str, row: &Value) -> bool {
        self.shown.iter().any(|(n, f)| n == vnode && row["field"] == f.as_str())
    }

    /// The automatic values at `vnode` (only `fields`, if given), each with "Auto" or "set by
    /// you" (and Reset), and why it is what it is on hover.
    fn values(&mut self, ui: &mut egui::Ui, vnode: &str, fields: Option<&[&str]>) {
        let mut rows: Vec<Value> = self
            .rows
            .iter()
            .filter(|r| r["node"] == vnode && fields.is_none_or(|f| f.contains(&r["field"].as_str().unwrap_or(""))) && !self.was_shown(vnode, r))
            .cloned()
            .collect();
        rows.sort_by_key(|r| {
            let f = r["field"].as_str().unwrap_or("").to_string();
            (VALUE_ORDER.iter().position(|x| *x == f).unwrap_or(VALUE_ORDER.len()), f)
        });
        // its numbers that follow parameters (ƒx)
        let fx = crate::expr_input::Fx::of(self.c, vnode);
        for r in rows {
            let field = r["field"].as_str().unwrap_or("").to_string();
            self.shown.push((vnode.to_string(), field.clone()));
            // a physics' reference pressure, not the far-field noise's reference sound pressure
            let (label, unit) = if field == "reference_pressure" && vnode.starts_with("physics/") { ("Reference pressure".to_string(), "Pa".to_string()) } else { value_label(&field) };
            let auto = r["auto"] == true && r["locked"] != true;
            let follows = r["value"].is_number() && fx.active(ui, &field);
            let explain = r["explain"].as_str().unwrap_or("").to_string();
            // a value of 0 that is known once the case runs, and what its box says until then
            let open = match field.as_str() {
                _ if r["value"].as_f64() != Some(0.0) => None,
                "time_step" => Some("chosen by the run"),
                // at an inlet with a flow rate or a total pressure, or a free stream, whose speed the run finds
                "viscosity_ratio" | "length_scale" if auto => Some("found by the run"),
                _ => None,
            };
            crate::app::field(ui, &label);
            crate::app::in_row(ui, |ui| {
                let key = format!("{vnode}:{field}");
                // Reset or Keep, from the number's right-click menu or the badge beside it
                let mut asked = None;
                let new = match &r["value"] {
                    Value::Number(x) => {
                        let v = x.as_f64().unwrap_or(0.0);
                        let dim = field_dim(&field).unwrap_or(Dim::NONE);
                        let id = self.id(&key);
                        let o = with_fx(ui, Some(&fx), &field, &unit, &mut self.out.commands, |values| {
                            let n = Num::new(id, open.is_none().then_some(v), &unit, dim).width(80.0).hint(open.unwrap_or_default()).drag(0.0).follows(values);
                            // (nothing to keep as yours yet)
                            if open.is_some() {
                                n
                            } else {
                                n.source(auto)
                            }
                        });
                        match o {
                            Some(Out { typed: Some(t @ (Typed::Reset | Typed::Keep)), .. }) => {
                                asked = Some(t);
                                None
                            }
                            o => o.and_then(|o| self.typed(&label, o)).map(|x| json!(x)),
                        }
                    }
                    // narrower when need be, so the Auto beside it stays in the panel
                    Value::String(t) => self.combo(ui, &key, t, &value_choices(&field, t), (ui.available_width() - 45.0).clamp(110.0, 170.0)).map(Value::String),
                    other => {
                        ui.label(other.to_string());
                        None
                    }
                };
                if !follows {
                    // the expression box says where it comes from when it follows one
                    asked = crate::quantity::source_with(ui, auto, &explain, open.is_none()).or(asked);
                }
                match (asked, new) {
                    (Some(Typed::Reset), _) => self.out.commands.push(Command::Exec("value.reset".into(), json!({"node": vnode, "field": field}))),
                    // FluidCraft's value, as yours
                    (Some(Typed::Keep), _) => self.out.commands.push(Command::Exec("value.set".into(), json!({"node": vnode, "field": field, "value": r["value"]}))),
                    (_, Some(v)) => self.out.commands.push(Command::Exec("value.set".into(), json!({"node": vnode, "field": field, "value": v}))),
                    _ => {}
                }
            });
            ui.end_row();
        }
    }

    /// Tick boxes for the surfaces an object covers. Surfaces it names that no part has are
    /// listed too, in red; `taken` names the other object that has a surface. An imported mesh the
    /// solver runs on has no sides of a region, so there they are not offered.
    fn surfaces(&mut self, ui: &mut egui::Ui, chosen: &[String], taken: &[(String, String)]) {
        // with the surfaces of the imported meshes
        let known = self.s.named_surfaces();
        let offered = |x: &&String| !self.s.file_mesh || !x.starts_with("domain/") || chosen.contains(x);
        let mut all: Vec<String> = known.iter().filter(offered).cloned().collect();
        all.extend(chosen.iter().filter(|c| !known.contains(c)).cloned());
        ui.add_space(4.0);
        let title = format!("Surfaces ({} of {})", chosen.len(), all.len());
        let id = self.id("surfaces");
        let r = egui::CollapsingHeader::new(RichText::new(title).strong()).id_salt(id).default_open(true).show(ui, |ui| {
            for x in &all {
                let mut on = chosen.contains(x);
                let missing = !known.contains(x);
                // a side of the region by its axis, a part's surface by its tree path
                let shown = if x.starts_with("domain/") { format!("Region side {}", fluidcraft_case::setup::surface_label(x)) } else { x.clone() };
                let t = if missing { RichText::new(&shown).color(crate::preflight::ERR) } else { RichText::new(&shown) };
                crate::app::in_row(ui, |ui| {
                    let r = ui.checkbox(&mut on, t);
                    if r.hovered() {
                        // the 3D views highlight the surface the mouse is over
                        self.out.hovered = Some(vec![x.clone()]);
                    }
                    let r = if missing { r.on_hover_text("No part has this surface: import the part, or untick it") } else { r.on_hover_text(x) };
                    if let Some((_, owner)) = taken.iter().find(|(s, _)| s == x) {
                        ui.weak(format!("also in {owner}"));
                    }
                    if r.changed() {
                        let new: Vec<&String> = all.iter().filter(|y| if *y == x { on } else { chosen.contains(y) }).collect();
                        self.change("surfaces", json!(new));
                    }
                });
            }
        });
        if r.header_response.hovered() {
            self.out.hovered = Some(chosen.to_vec());
        }
        if let Some(t) = fluidcraft_api::glossary::lookup("Surfaces") {
            r.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t));
        }
    }

    // ---------------------------------------------------------------- one panel per kind

    fn part(&mut self, ui: &mut egui::Ui, name: &str, loaded: Option<Loaded>) {
        let s = self.s;
        let Some(p) = s.parts.by_name(name) else { return };
        let same = |f: &Path| f == p.file || f.ends_with(&p.file) || p.file.ends_with(f);
        self.grid(ui, "part", |me, ui| {
            me.name(ui);
            crate::app::field(ui, "File");
            let file = p.file.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_else(|| "(none)".into());
            ui.label(file).on_hover_text(p.file.display().to_string());
            ui.end_row();
            // the case's one STL part of a wind tunnel set up here reads in the unit picked (a
            // body's hull keeps the one its mass properties are given in)
            let c = me.c;
            let own = c.tunnel.parts.is_empty() && c.is_tunnel_region() && c.setup.bodies.is_empty() && fluidcraft_api::commands::stl_part_name_of(c) == name;
            if own && !c.tunnel.stl.as_os_str().is_empty() {
                crate::app::field(ui, "Units");
                let now = fluidcraft::parts::LengthUnit::of_metres(p.scale);
                egui::ComboBox::from_id_salt(("setup part units", name)).selected_text(units_of(p.scale)).show_ui(ui, |ui| {
                    for u in fluidcraft::parts::LengthUnit::ALL {
                        if ui.selectable_label(now == Some(u), u.label()).clicked() && now != Some(u) {
                            me.out.commands.push(Command::Exec("case.set".into(), json!({"unit": u})));
                        }
                    }
                });
                ui.end_row();
            } else {
                text(ui, "Units", units_of(p.scale));
            }
            match loaded.filter(|(f, ..)| same(f)) {
                Some((_, size, tris)) => {
                    text(ui, "Size", crate::quantity::sides(size.map(|v| v * p.scale)));
                    text(ui, "Triangles", tris.to_string());
                }
                None => text(ui, "Size", RichText::new("not read: the file is not loaded").weak()),
            }
            text(ui, "Surfaces", p.surfaces.join(", "));
        });
        ui.add_space(4.0);
        if ui.button("Replace with another STL…").clicked() {
            self.out.commands.push(Command::ImportStl);
        }
        // where the case's one STL part sits: placed, it becomes a part of its own
        let c = self.c;
        if c.tunnel.parts.is_empty() && !c.tunnel.stl.as_os_str().is_empty() && fluidcraft_api::commands::stl_part_name_of(c) == name {
            ui.add_space(6.0);
            ui.strong("Placement");
            match fluidcraft_api::commands::stl_part_placeable(c) {
                Ok(()) => self.out.commands.extend(crate::partprops::file_part_placement(ui, name)),
                Err(why) => {
                    ui.weak(why);
                }
            }
        }
    }

    fn material(&mut self, ui: &mut egui::Ui, name: &str) {
        let s = self.s;
        let Some(m) = s.material(name) else { return };
        if s.materials.find(name).is_none() {
            ui.weak("A built-in material. Change a value and the case gets its own copy, which it then uses.");
            ui.add_space(4.0);
        }
        let users: Vec<(String, SetupNode)> =
            s.physics.iter().filter(|c| phase_materials(&c.phases).contains(&name)).map(|c| (c.name.clone(), SetupNode::Physics(c.name.clone()))).collect();
        self.grid(ui, "material", |me, ui| {
            me.name(ui);
            me.num(ui, "density", "Density", m.density, "kg/m³", Dim::DENSITY);
            // (a non-Newtonian material keeps one value for what needs a single number)
            let label = if m.non_newtonian.is_some() { "Reference viscosity" } else { "Dynamic viscosity" };
            me.num(ui, "viscosity", label, m.viscosity, "Pa·s", Dim::DYNAMIC_VISCOSITY);
            text(ui, "Kinematic viscosity", format!("{} m²/s", show_in(m.nu(), "m²/s")));
            me.viscosity_law(ui, m.non_newtonian);
            // the absolute pressure a liquid boils at, for cavitation (liquids only)
            if m.vapour_pressure.is_some() || m.density > 100.0 {
                crate::app::field(ui, "Vapour pressure");
                crate::app::in_row(ui, |ui| {
                    if let Some(v) = me.num_box(ui, "vapour_pressure", "Vapour pressure", m.vapour_pressure, "Pa", Dim::PRESSURE, 90.0, "not known") {
                        me.change("vapour_pressure", json!(v));
                    }
                });
                ui.end_row();
            }
            let heat_users = s.physics.iter().any(|c| c.energy.is_some() && phase_materials(&c.phases).contains(&name));
            me.check(ui, "thermal", "Heat properties", m.thermal.is_some(), (heat_users && m.thermal.is_some()).then_some("a physics with heat uses this material"));
            if let Some(t) = m.thermal {
                me.num(ui, "thermal.specific_heat", "Specific heat c_p", t.specific_heat, "J/(kg·K)", Dim::SPECIFIC_HEAT);
                me.num(ui, "thermal.conductivity", "Thermal conductivity", t.conductivity, "W/(m·K)", Dim::CONDUCTIVITY);
                me.num(ui, "thermal.expansion", "Thermal expansion β", t.expansion, "1/K", Dim::EXPANSION);
                if let Some(pr) = m.prandtl() {
                    text(ui, "Prandtl number", format!("{pr:.3}"));
                }
            }
            me.phase_change(ui, &m);
            // how density, viscosity, conductivity and specific heat follow the temperature
            let any_heat = s.physics.iter().any(|c| c.energy.is_some() && phase_materials(&c.phases).contains(&name));
            if any_heat || !m.laws.is_empty() {
                me.property_methods(ui, &m);
            }
            // how the viscosity rises with temperature: what compressible flow uses
            let gas_users = s.physics.iter().any(|c| !c.equation_of_state.is_constant_density() && phase_materials(&c.phases).contains(&name));
            me.check(ui, "sutherland", "Sutherland's law", m.sutherland.is_some(), None);
            if let Some(su) = m.sutherland {
                me.num(ui, "sutherland.temperature", "Viscosity holds at T₀", su.temperature, "K", Dim::TEMPERATURE);
                me.num(ui, "sutherland.constant", "Sutherland's constant S", su.constant, "K", Dim::TEMPERATURE);
                if gas_users {
                    text(ui, "Viscosity at 1000 K", format!("{} Pa·s", show_in(m.viscosity_law().at(1000.0), "Pa·s")));
                }
            }
            me.links(ui, "Used by", users);
        });
    }

    /// The material's viscosity law: Newtonian, or a law of the shear rate with its parameters,
    /// bounds, regularisation and relaxation, and its curve.
    fn viscosity_law(&mut self, ui: &mut egui::Ui, nn: Option<NonNewtonian>) {
        let laws: Vec<(String, String, Option<String>)> =
            std::iter::once("newtonian").chain(ViscosityLaw::IDS).map(|id| (id.to_string(), label_of(id).unwrap_or(id).to_string(), None)).collect();
        self.pick(ui, "non_newtonian", "Viscosity model", nn.map_or("newtonian", |n| n.law.id()), &laws);
        let Some(nn) = nn else { return };
        for (key, label, value, unit) in nn.law.parameters() {
            let dim = match unit {
                "Pa·s" => Dim::DYNAMIC_VISCOSITY,
                "Pa" => Dim::PRESSURE,
                "s" => Dim::TIME,
                _ => Dim::NONE,
            };
            self.num(ui, &format!("non_newtonian.{key}"), label, value, unit, dim);
        }
        let (lo, hi) = nn.bounds();
        self.auto_num(ui, "non_newtonian.min_viscosity", "Lowest viscosity", nn.min_viscosity, lo, "Pa·s", Dim::DYNAMIC_VISCOSITY);
        self.auto_num(ui, "non_newtonian.max_viscosity", "Highest viscosity", nn.max_viscosity, hi, "Pa·s", Dim::DYNAMIC_VISCOSITY);
        if nn.law.yield_stress().is_some() {
            self.auto_num(ui, "non_newtonian.regularisation", "Regularisation", nn.regularisation, nn.regularisation(), "s", Dim::TIME);
        }
        self.auto_num(ui, "non_newtonian.relaxation", "Viscosity relaxation", nn.relaxation, nn.relaxation(), "", Dim::NONE);
        crate::app::field(ui, "Viscosity curve");
        viscosity_curve(ui, &nn, self.id("viscosity curve"));
        ui.end_row();
    }

    /// A row with a number that is automatic until set: the value in use, and a button back to
    /// automatic once set (the key set to null).
    #[allow(clippy::too_many_arguments)]
    fn auto_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, set: Option<f64>, auto: f64, unit: &str, dim: Dim) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.unit_box(ui, key, label, Some(set.unwrap_or(auto)), unit, dim, 90.0, "") {
                self.change(key, json!(v));
            }
            if set.is_none() {
                ui.weak("automatic");
            } else if ui.small_button("Automatic").on_hover_text("Go back to the automatic value").clicked() {
                self.change(key, Value::Null);
            }
        });
        ui.end_row();
    }

    fn physics(&mut self, ui: &mut egui::Ui, name: &str, only: Option<Model>) {
        let s = self.s;
        let Some(c) = s.physics.by_name(name) else { return };
        let choices = self.c.physics_choices(c);
        let opts = |field: &str| -> Vec<(String, String, Option<String>)> {
            choices.iter().filter(|x| x.field == field).map(|x| (x.value.clone(), choice_label(&x.value), x.why_not.clone())).collect()
        };
        let want = |m: Model| only.is_none_or(|o| o == m);
        let mut mats: Vec<String> = s.materials.iter().map(|m| m.name.clone()).collect();
        for m in fluidcraft_case::setup::materials() {
            if !mats.contains(&m.name) {
                mats.push(m.name);
            }
        }
        let mats: Vec<(String, String, Option<String>)> = mats.into_iter().map(|m| (m.clone(), m, None)).collect();
        let vnode = SetupNode::Physics(name.into()).path();
        let users: Vec<(String, SetupNode)> = s.regions.iter().filter(|r| r.physics == name).map(|r| (r.name.clone(), SetupNode::Region(r.name.clone()))).collect();
        // the lattice Boltzmann solver takes this physics' fluid and its own models
        let lattice = self.c.lattice_runs(name);
        if lattice && only.is_none_or(|m| matches!(m, Model::Time | Model::Turbulence)) {
            ui.weak(
                "The lattice Boltzmann solver runs this physics with its material, its gravity, its heat and gases and the inlet's velocity: \
                 always in time, with its own Smagorinsky LES where the grid is too coarse for the flow. There its walls take the friction of \
                 the law of the wall from a Reynolds number of 500 000, or as the wall treatment says: at any one with wall functions, at none \
                 with low y+. The time model and the turbulence model are the finite-volume solver's.",
            );
            ui.add_space(4.0);
        }
        self.grid(ui, "physics", |me, ui| {
            if only.is_none() {
                me.name(ui);
            }
            if want(Model::Phases) {
                me.pick(ui, "phases", "Phases", mixture::phase_value(c), &mixture::phase_options(c, opts("phases")));
                match &c.phases {
                    Phases::Single { material, .. } => {
                        me.pick(ui, "material", "Material", material, &mats);
                        me.pick(ui, "equation_of_state", "Density", c.equation_of_state.id(), &opts("equation_of_state"));
                        if let fluidcraft_case::setup::EquationOfState::IdealGas { molar_mass, .. } = c.equation_of_state {
                            me.num(ui, "molar_mass", "Molar mass", molar_mass, "kg/mol", Dim::MOLAR_MASS);
                        }
                    }
                    Phases::FreeSurface { liquid, gas, compressible_gas, .. } => {
                        me.pick(ui, "liquid", "Liquid", liquid, &mats);
                        me.pick(ui, "gas", "Gas", gas, &mats);
                        me.check(ui, "compressible_gas", "Compressible gas", *compressible_gas, None);
                        me.surface_tension(ui, c);
                        me.full_viscous_stress(ui, c);
                    }
                }
            }
            if want(Model::Time) {
                me.pick(ui, "time", "Time model", &word_of(serde_json::to_value(c.time).unwrap_or_default()), &opts("time"));
                me.values(ui, &vnode, Some(&["time_step"]));
                me.time_stepping(ui, &vnode, c);
                me.statistics(ui, c);
            }
            if want(Model::Turbulence) {
                me.pick(ui, "turbulence", "Turbulence", &word_of(serde_json::to_value(c.turbulence).unwrap_or_default()), &opts("turbulence"));
                if lattice || c.turbulence.uses_wall_treatment() {
                    me.pick(ui, "wall_treatment", "Wall treatment", c.wall_treatment.id(), &opts("wall_treatment"));
                }
                me.scale_resolving(ui, c);
                me.curvature_correction(ui, c);
                me.turbulence_options(ui, c);
            }
            if want(Model::Gravity) {
                // "Reference values": the reference pressure (automatic 101 325 Pa, with Reset) and gravity
                ui.strong("Reference values");
                ui.end_row();
                me.values(ui, &vnode, Some(&["reference_pressure"]));
                let off = choices.iter().find(|x| x.field == "gravity" && x.value == "off").and_then(|x| x.why_not.clone());
                let on = c.gravity.is_some();
                me.check(ui, "gravity", "Gravity", on, if on { off.as_deref() } else { None });
                if let Some(g) = c.gravity {
                    me.vec3(ui, "gravity_vector", "Gravity vector", g, "m/s²", Dim::ACCELERATION);
                }
            }
            if want(Model::Heat) {
                me.heat(ui, c);
            }
            if want(Model::Particles) {
                me.particles(ui, c);
            }
            if want(Model::Film) {
                me.film(ui, c);
            }
            if want(Model::Gases) {
                me.gases(ui, c);
            }
            if want(Model::Reactions) {
                me.reactions(ui, c);
            }
            if want(Model::Fires) {
                me.fires(ui, c);
            }
            if want(Model::Ventilation) {
                me.ventilation(ui, c);
            }
            if want(Model::Broadband) {
                me.broadband_noise(ui, s, c);
            }
            if want(Model::Solar) {
                me.solar(ui, c);
            }
            if want(Model::Mixture) {
                me.mixture(ui, c, &mats);
            }
            if want(Model::Eulerian) {
                me.eulerian(ui, c, &mats);
            }
            if want(Model::Initial) && lattice {
                // the lattice Boltzmann solver's own start; the uniform velocity below is the
                // finite-volume solver's
                me.lattice_start(ui);
            } else if want(Model::Initial) {
                let init = serde_json::to_value(&c.initial).unwrap_or_default();
                let calm = (!c.free_surface()).then(|| "calm water needs a free surface (water and air)".to_string());
                me.start(ui, Some(&init), calm, false);
                // potential flow or the velocity as it is (the finite-volume solver), for every
                // start with a velocity
                if init["type"] != "calm_water" && me.c.solver.method.is_fv() {
                    me.values(ui, &vnode, Some(&["start"]));
                }
                // the pressure and the turbulence it starts with (the finite-volume solver's for
                // one incompressible fluid; a free surface starts hydrostatic)
                if !c.free_surface() && c.equation_of_state.is_constant_density() {
                    me.num(ui, "initial_pressure", "Initial pressure", c.initial_pressure, "Pa", Dim::PRESSURE);
                    if !matches!(c.turbulence, fluidcraft_case::setup::Turbulence::Laminar | fluidcraft_case::setup::Turbulence::Inviscid) {
                        let o = [("inlet", "As the first inlet's"), ("given", "Intensity and viscosity ratio")].map(|(k, l)| (k.to_string(), l.to_string(), None));
                        me.pick(ui, "initial_turbulence", "Initial turbulence", if c.initial_turbulence.is_some() { "given" } else { "inlet" }, &o);
                        if let Some(t) = c.initial_turbulence {
                            me.num(ui, "initial_turbulence.intensity", "Turbulence intensity", t.intensity, "%", Dim::NONE);
                            me.num(ui, "initial_turbulence.viscosity_ratio", "Turbulent viscosity ratio", t.viscosity_ratio, "", Dim::NONE);
                        }
                    }
                }
            }
            if want(Model::Waves) && c.free_surface() {
                me.waves(ui, c);
            }
            if want(Model::Cavitation) {
                me.cavitation(ui, c);
            }
            if want(Model::Multiphase) {
                me.multiphase(ui, c, &mats);
            }
            if only.is_none() {
                me.links(ui, "Used by", users);
            }
        });
        if only.is_none() {
            ui.add_space(4.0);
            ui.weak("Each model is also a node under the physics in the tree.");
        }
    }

    /// How the lattice Boltzmann solver starts the flow (`case.set` `init`): the free stream
    /// everywhere, at rest with the inlet speeding up, or from a simplified run first (laminar,
    /// on a coarser grid), with that run's settings and cost.
    fn lattice_start(&mut self, ui: &mut egui::Ui) {
        use fluidcraft::tunnel::InitMode;
        let init = self.c.tunnel.init.clone();
        let o = |v: &[(&str, &str)]| -> Vec<(String, String, Option<String>)> { v.iter().map(|(a, b)| (a.to_string(), b.to_string(), None)).collect() };
        let mode = serde_json::to_value(init.mode).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
        let modes = o(&[
            ("freestream", "Free stream: the inlet's velocity everywhere"),
            ("rest", "At rest: the inlet speeds up over half a flow-through"),
            ("precursor", "Simplified run first: laminar, on a coarser grid"),
        ]);
        self.pick(ui, "lbm_init.mode", "Start of the lattice Boltzmann run", &mode, &modes);
        self.num(ui, "lbm_init.disturbance", "Start disturbance", init.disturbance, "%", Dim::NONE);
        if init.mode != InitMode::Precursor {
            return;
        }
        let p = &init.precursor;
        let collision = serde_json::to_value(p.collision).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
        self.pick(ui, "lbm_init.precursor.collision", "   Collision model", &collision, &o(&[("trt", "TRT (D3Q19): cheapest"), ("cumulant", "Cumulant (D3Q27)")]));
        self.pick(ui, "lbm_init.precursor.coarsen", "   Grid", &p.coarsen.to_string(), &o(&[("1", "The run's grid"), ("2", "½ the cells across the part"), ("4", "¼ the cells across the part")]));
        self.num(ui, "lbm_init.precursor.max_reynolds", "   Reynolds number, at most", p.max_reynolds, "", Dim::NONE);
        self.num(ui, "lbm_init.precursor.flow_throughs", "   Flow-throughs", p.flow_throughs, "", Dim::NONE);
        // what it costs, against the full run
        let o = self.c.tunnel_opts();
        if let Some(size) = self.size {
            let cells = (o.cells / p.coarsen.max(1)).max(4);
            let l = size[1].max(size[2]);
            crate::app::field(ui, "   Reynolds number used");
            ui.label(format!("{:.0}", (o.speed * l / o.nu).min(o.precursor_re_cap(fluidcraft::tunnel::lattice_speed(&o, size)))));
            ui.end_row();
            let (d_pre, _) = fluidcraft::tunnel::layout(size, cells, o.domain.as_ref(), o.faces.as_ref());
            let (d_full, _) = fluidcraft::tunnel::layout(size, o.cells, o.domain.as_ref(), o.faces.as_ref());
            let work = |d: [usize; 3], ft: f64| fluidcraft::tunnel::cells_in(d) as f64 * ft * d[0] as f64;
            let mut share = work(d_pre, p.flow_throughs) / work(d_full, o.flow_throughs);
            if p.collision == fluidcraft::solver::Collision::Cumulant && o.collision == fluidcraft::solver::Collision::Trt {
                share *= 1.5;
            }
            crate::app::field(ui, "   Cost");
            ui.label(format!("about {:.0} % of the full run", 100.0 * share));
            ui.end_row();
        }
    }

    /// The LES subgrid model and its constant, or the DES formulation and the RANS model under
    /// it (`scale_resolving.set`).
    fn scale_resolving(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        use fluidcraft_case::scale_resolving::{DesBase, DesVariant, SubgridModel};
        use fluidcraft_case::setup::Turbulence;
        let sr = c.scale_resolving.clone().unwrap_or_default();
        let opts = |o: Vec<(&str, &str)>| -> Vec<(String, String, Option<String>)> { o.into_iter().map(|(v, l)| (v.to_string(), l.to_string(), None)).collect() };
        match c.turbulence {
            Turbulence::Les => {
                let models = opts(SubgridModel::ALL.iter().map(|m| (m.id(), m.label())).collect());
                self.pick(ui, "scale_resolving.subgrid", "Subgrid model", sr.subgrid.id(), &models);
                if sr.subgrid != SubgridModel::DynamicSmagorinsky {
                    self.num(ui, "scale_resolving.constant", "Subgrid model constant", sr.constant.value, "", Dim::NONE);
                }
            }
            Turbulence::Des => {
                let variants = opts(DesVariant::ALL.iter().map(|v| (v.id(), v.label())).collect());
                self.pick(ui, "scale_resolving.des", "DES formulation", sr.des.id(), &variants);
                let bases = opts(DesBase::ALL.iter().map(|b| (b.id(), b.label())).collect());
                self.pick(ui, "scale_resolving.des_base", "RANS model under DES", sr.des_base.id(), &bases);
            }
            _ => {}
        }
        if c.turbulence.is_scale_resolving() {
            self.check(ui, "scale_resolving.synthetic_inflow", "Synthetic inflow turbulence", sr.synthetic_inflow, None);
        }
    }

    /// Fixed or adaptive time steps of a transient run (the automatic value `time_stepping`),
    /// and an adaptive one's Courant targets and limits, and a free surface's most alpha
    /// sub-steps; each change is a `value.set` of it.
    fn time_stepping(&mut self, ui: &mut egui::Ui, vnode: &str, c: &fluidcraft_case::setup::Continuum) {
        use fluidcraft_case::setup::TimeStepping;
        self.shown.push((vnode.to_string(), "time_stepping".into()));
        if c.time != fluidcraft_case::setup::Time::Transient {
            return;
        }
        let set = |v: Value| Command::Exec("value.set".into(), json!({"node": vnode, "field": "time_stepping", "value": v}));
        let now = c.stepping();
        crate::app::field(ui, "Time stepping");
        crate::app::in_row(ui, |ui| {
            let kinds = [("fixed", "Fixed"), ("adaptive", "Adaptive (Courant)")].map(|(v, l)| (v.to_string(), l.to_string(), None));
            if let Some(v) = self.combo(ui, "time_stepping", if now.is_adaptive() { "adaptive" } else { "fixed" }, &kinds, 150.0) {
                self.out.commands.push(set(json!(v)));
            }
            match crate::quantity::source(ui, !c.time_stepping.locked, &c.time_stepping.explain("Time stepping")) {
                Some(Typed::Reset) => self.out.commands.push(Command::Exec("value.reset".into(), json!({"node": vnode, "field": "time_stepping"}))),
                // FluidCraft's choice, as yours
                Some(Typed::Keep) => self.out.commands.push(set(serde_json::to_value(now).unwrap_or_default())),
                _ => {}
            }
        });
        ui.end_row();
        let TimeStepping::Adaptive { target_mean_courant, target_max_courant, min_dt, max_dt, max_change_factor, max_alpha_substeps } = now else {
            return;
        };
        // (field, label, value, unit, a limit 0 is none)
        let rows = [
            ("target_mean_courant", "Target mean Courant number", target_mean_courant, "", false),
            ("target_max_courant", "Target largest Courant number", target_max_courant, "", false),
            ("min_dt", "Smallest time step", min_dt, "s", true),
            ("max_dt", "Largest time step", max_dt, "s", true),
            ("max_change_factor", "Largest growth a step", max_change_factor, "", false),
        ];
        for (key, label, v, unit, limit) in rows {
            crate::app::field(ui, label);
            crate::app::in_row(ui, |ui| {
                let dim = if unit == "s" { Dim::TIME } else { Dim::NONE };
                let shown = (!limit || v > 0.0).then_some(v);
                // a Courant number above 0, a limit of 0 (none) or more, a growth of 1 or more
                let range = match key {
                    "max_change_factor" => Range::at_least(1.0),
                    _ if limit => Range::at_least(0.0),
                    _ => Range::above(0.0),
                };
                let id = self.id(&format!("time_stepping.{key}"));
                let o = Num::new(id, shown, unit, dim).width(80.0).hint(if limit { "none" } else { "" }).range(range).drag(0.0).show(ui);
                if let Some(x) = self.typed(label, o) {
                    self.out.commands.push(set(json!({ key: x })));
                }
            });
            ui.end_row();
        }
        // a free surface may move its water surface in sub-steps of a flow step: the most it
        // takes, a whole number (1 is none), sent as an integer (the setting is a count, which
        // 4.0 does not read as)
        if c.free_surface() {
            crate::app::field(ui, "Alpha sub-steps");
            crate::app::in_row(ui, |ui| {
                let id = self.id("time_stepping.max_alpha_substeps");
                let o = Num::new(id, Some(max_alpha_substeps as f64), "", Dim::NONE).width(80.0).whole().range(Range::at_least(1.0)).drag(0.0).show(ui);
                if let Some(x) = self.typed("Alpha sub-steps", o) {
                    self.out.commands.push(set(json!({"max_alpha_substeps": x as u64})));
                }
            });
            ui.end_row();
        }
    }

    /// Time statistics of a transient run: on, off or automatic (on for LES and DES), and when
    /// the averaging starts (0: the solver waits two flow-through times).
    fn statistics(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        use fluidcraft_case::scale_resolving::Statistics;
        if c.time != fluidcraft_case::setup::Time::Transient {
            return;
        }
        let sr = c.scale_resolving.clone().unwrap_or_default();
        let label = |s: Statistics| match s {
            Statistics::Auto => "Automatic (LES, DES and SAS)",
            Statistics::On => "On",
            Statistics::Off => "Off",
        };
        let o: Vec<(String, String, Option<String>)> = Statistics::ALL.iter().map(|s| (s.id().to_string(), label(*s).to_string(), None)).collect();
        self.pick(ui, "scale_resolving.statistics", "Time statistics", sr.statistics.id(), &o);
        if sr.statistics_on(c.turbulence.is_scale_resolving()) {
            crate::app::field(ui, "Statistics start");
            crate::app::in_row(ui, |ui| {
                let given = sr.statistics_start();
                if let Some(v) = self.num_box(ui, "scale_resolving.statistics_start", "Statistics start", given, "s", Dim::TIME, 90.0, "chosen by the solver") {
                    self.change("scale_resolving.statistics_start", json!(v));
                }
            });
            ui.end_row();
        }
    }

    /// Cavitation of a physics: on or off, the model and its constants, the reference
    /// (absolute) pressure, the automatic vapour pressure, speed and length, and the cavitation
    /// number they give.
    fn cavitation(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        use fluidcraft_case::setup::CavitationModel;
        self.check(ui, "cavitation", "Cavitation", c.cavitation.is_some(), None);
        let Some(cv) = &c.cavitation else { return };
        let models: Vec<(String, String, Option<String>)> = CavitationModel::IDS.iter().map(|id| (id.to_string(), CavitationModel::label_of(id).to_string(), None)).collect();
        self.pick(ui, "cavitation.model", "Cavitation model", cv.model.id(), &models);
        match cv.model {
            CavitationModel::SchnerrSauer { bubble_density, nucleus_radius } => {
                self.num(ui, "cavitation.bubble_density", "Bubble density", bubble_density, "1/m³", Dim::NONE);
                self.num(ui, "cavitation.nucleus_radius", "Nucleus radius", nucleus_radius, "m", Dim::LENGTH);
            }
            CavitationModel::Zwart { nucleation_fraction, bubble_radius, evaporation, condensation } => {
                self.num(ui, "cavitation.nucleation_fraction", "Nucleation site fraction", nucleation_fraction, "", Dim::NONE);
                self.num(ui, "cavitation.bubble_radius", "Bubble radius", bubble_radius, "m", Dim::LENGTH);
                self.num(ui, "cavitation.evaporation", "Evaporation coefficient", evaporation, "", Dim::NONE);
                self.num(ui, "cavitation.condensation", "Condensation coefficient", condensation, "", Dim::NONE);
            }
            CavitationModel::Kunz { evaporation, condensation } | CavitationModel::Merkle { evaporation, condensation } => {
                self.num(ui, "cavitation.evaporation", "Evaporation coefficient", evaporation, "", Dim::NONE);
                self.num(ui, "cavitation.condensation", "Condensation coefficient", condensation, "", Dim::NONE);
            }
        }
        self.num(ui, "cavitation.reference_pressure", "Reference pressure", cv.reference_pressure, "Pa", Dim::PRESSURE);
        let node = SetupNode::Model(c.name.clone(), Model::Cavitation).path();
        self.values(ui, &node, Some(&["vapour_pressure", "reference_speed", "reference_length"]));
        let liquid = phase_materials(&c.phases).first().and_then(|m| self.s.material(m));
        let sigma = liquid.and_then(|m| cv.cavitation_number(m.density));
        text(ui, "Cavitation number", sigma.map_or("needs a speed and a vapour pressure".to_string(), |x| format!("σ = {x:.3}")));
    }

    /// Surface tension of a free surface: on or off (`surface_tension.set`), its coefficient
    /// (automatic for water and sea water under air; `value.set` with a unit) and the capillary
    /// length it gives. The contact angle is set on each wall boundary.
    fn surface_tension(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        let why_not = (c.surface_tension.is_none() && c.multiphase.is_some()).then_some("surface tension works on one liquid under one gas for now: switch more fluids off first");
        self.check(ui, "surface_tension", "Surface tension", c.surface_tension.is_some(), why_not);
        let Some(st) = &c.surface_tension else { return };
        let node = fluidcraft_case::NodePath::new(&["physics", &c.name, "surface_tension"]).0;
        self.values(ui, &node, Some(&["coefficient"]));
        let rho = |m: &str| self.s.material(m).map(|x| x.density);
        let lc = match &c.phases {
            Phases::FreeSurface { liquid, gas, .. } => match (rho(liquid), rho(gas), c.gravity) {
                (Some(l), Some(g), Some(v)) if st.coefficient.value > 0.0 && l > g => {
                    let gn = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    (gn > 0.0).then(|| fluidcraft_case::surface_tension::capillary_length(st.coefficient.value, l - g, gn))
                }
                _ => None,
            },
            Phases::Single { .. } => None,
        };
        text(ui, "Capillary length", lc.map_or("needs gravity and a coefficient".to_string(), |x| written(x * 1e3, "mm", sig6)));
        text(ui, "Contact angle", "set on each wall boundary (90° without one)".to_string());
    }

    /// The full viscous stress at the interface of a free surface: on or off (`full_viscous_stress.set`), with when it is
    /// worth switching on.
    fn full_viscous_stress(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        self.check(ui, "full_viscous_stress", "Full viscous stress at the interface", c.full_viscous_stress, None);
        let note = if c.full_viscous_stress {
            "The momentum equation takes the whole viscous stress where the viscosity jumps, so a wave on a viscous liquid is damped at its full rate. Explicit, and on the CPU only."
        } else {
            "For viscous liquids (oils, glycerol, melts), small waves and slow flows, where viscous damping of the surface matters; at the scale of ships and sea it changes nothing. Off: the run is as it was."
        };
        text(ui, "", RichText::new(note).weak());
    }

    /// More fluids of a physics: on or off, the fluids between the liquid and the gas (each a
    /// material), and where each fluid starts (a layer between two heights or a box).
    fn multiphase(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum, mats: &[(String, String, Option<String>)]) {
        use fluidcraft_case::setup::StartRegion;
        let why_not = if c.multiphase.is_some() {
            None
        } else if c.cavitation.is_some() {
            Some("more fluids do not go with cavitation yet: switch cavitation off first")
        } else if c.waves.is_some() {
            Some("more fluids do not go with waves yet: remove the waves first")
        } else if c.energy.is_some() {
            Some("more fluids do not go with heat yet: switch heat off first")
        } else {
            None
        };
        self.check(ui, "multiphase", "More fluids", c.multiphase.is_some(), why_not);
        let Some(mp) = &c.multiphase else { return };
        // every fluid, as the solver orders them, with its density
        let all = match &c.phases {
            Phases::FreeSurface { liquid, gas, .. } => mp.all(liquid, gas),
            Phases::Single { material } => mp.all(material, fluidcraft_case::multiphase::DEFAULT_GAS),
        };
        let rho = |m: &str| self.s.material(m).map_or("density unknown".to_string(), |x| format!("{} kg/m³", show_in(x.density, "kg/m³")));
        text(ui, "Fluids", all.iter().map(|f| format!("{f} ({})", rho(f))).collect::<Vec<_>>().join(", "));
        for (i, f) in mp.fluids.iter().enumerate() {
            crate::app::field(ui, &format!("Fluid in between {}", i + 1));
            crate::app::in_row(ui, |ui| {
                if let Some(v) = self.combo(ui, &format!("multiphase.fluid.{i}"), f, mats, 140.0) {
                    self.change(&format!("multiphase.fluid.{i}"), json!(v));
                }
                if ui.small_button("Remove").clicked() {
                    self.change(&format!("multiphase.fluid.{i}.remove"), Value::Null);
                }
            });
            ui.end_row();
        }
        crate::app::field(ui, "");
        if ui.button("Add a fluid").on_hover_text("Another fluid between the liquid and the gas, lighter than the liquid and heavier than the gas").clicked() {
            self.change("multiphase.fluid.add", Value::Null);
        }
        ui.end_row();
        let fluids: Vec<(String, String, Option<String>)> = all.iter().map(|f| (f.clone(), f.clone(), None)).collect();
        let kinds = vec![("layer".to_string(), "Layer".to_string(), None), ("box".to_string(), "Box".to_string(), None)];
        for (i, st) in mp.start.iter().enumerate() {
            let k = |f: &str| format!("multiphase.start.{i}.{f}");
            let (kind, label) = match st.region {
                StartRegion::Layer { .. } => ("layer", "Start layer"),
                StartRegion::Box { .. } => ("box", "Start box"),
            };
            crate::app::field(ui, label);
            crate::app::in_row(ui, |ui| {
                if let Some(v) = self.combo(ui, &k("material"), &st.material, &fluids, 110.0) {
                    self.change(&k("material"), json!(v));
                }
                if let Some(v) = self.combo(ui, &k("type"), kind, &kinds, 60.0) {
                    self.change(&k("type"), json!(v));
                }
                if ui.small_button("Remove").clicked() {
                    self.change(&k("remove"), Value::Null);
                }
            });
            ui.end_row();
            match st.region {
                StartRegion::Layer { from, to } => {
                    self.num(ui, &k("from"), "   From height", from, "m", Dim::LENGTH);
                    self.num(ui, &k("to"), "   To height", to, "m", Dim::LENGTH);
                }
                StartRegion::Box { min, max } => {
                    self.vec3(ui, &k("min"), "   Lower corner", min, "m", Dim::LENGTH);
                    self.vec3(ui, &k("max"), "   Upper corner", max, "m", Dim::LENGTH);
                }
            }
        }
        crate::app::field(ui, "");
        if ui.button("Add a start").on_hover_text("Where a fluid is at the start: a layer between two heights, or a box").clicked() {
            self.change("multiphase.start.add", Value::Null);
        }
        ui.end_row();
    }

    /// Heat (the energy equation and its buoyancy) and the passive scalars of a physics.
    fn heat(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        // heat with a free surface: two fluids, without cavitation or waves
        let vof = if !c.free_surface() {
            None
        } else if c.multiphase.is_some() {
            Some("heat with a free surface works with two fluids: switch more fluids off first")
        } else if c.cavitation.is_some() {
            Some("heat does not go with cavitation yet: switch cavitation off first")
        } else if c.waves.is_some() {
            Some("heat does not go with waves yet: remove the waves first")
        } else {
            None
        };
        // (the lattice's eddies are those of its own turbulence model)
        let eddies = c.turbulence.is_rans() || self.c.lattice_runs(&c.name);
        self.check(ui, "energy", "Heat (energy equation)", c.energy.is_some(), if c.energy.is_some() { None } else { vof });
        if let Some(e) = &c.energy {
            self.num(ui, "energy.initial_temperature", "Starting temperature", e.initial_temperature, "°C", Dim::TEMPERATURE);
            self.check(ui, "energy.buoyancy", "Buoyancy (warm fluid rises)", e.buoyancy, None);
            if e.buoyancy {
                self.num(ui, "energy.reference_temperature", "Reference temperature", e.reference(), "°C", Dim::TEMPERATURE);
            }
            if eddies {
                self.num(ui, "energy.turbulent_prandtl", "Turbulent Prandtl number", e.turbulent_prandtl, "", Dim::NONE);
            }
            // radiation is not available with a free surface (the case check says so)
            if !c.free_surface() || e.radiation.is_some() {
                self.radiation(ui, e);
            }
            self.melting(ui, c);
            if c.free_surface() {
                self.evaporation(ui, c);
            }
        }
        for sc in &c.scalars {
            crate::app::field(ui, &format!("Scalar \"{}\"", sc.name));
            if ui.small_button("Remove").clicked() {
                self.change(&format!("scalar.{}.remove", sc.name), Value::Null);
            }
            ui.end_row();
            let k = |f: &str| format!("scalar.{}.{f}", sc.name);
            self.num(ui, &k("diffusivity"), "   Diffusivity", sc.diffusivity, "m²/s", Dim::KINEMATIC_VISCOSITY);
            self.num(ui, &k("initial"), "   Starting value", sc.initial, &sc.unit, Dim::NONE);
            self.check(ui, &k("fraction"), "   A fraction (0 to 1)", sc.fraction, None);
            if eddies {
                self.num(ui, &k("turbulent_schmidt"), "   Turbulent Schmidt number", sc.turbulent_schmidt, "", Dim::NONE);
            }
            self.num(ui, &k("expansion"), "   Buoyancy: −Δρ/ρ per unit (0 = none)", sc.expansion.unwrap_or(0.0), "", Dim::NONE);
        }
        crate::app::field(ui, "Passive scalars");
        if ui.add_enabled(!c.free_surface(), egui::Button::new("Add a scalar")).on_hover_text("A gas or tracer the flow carries (a mass fraction in air to start with)").clicked() {
            self.change("scalar.add", Value::Null);
        }
        ui.end_row();
    }

    /// Thermal radiation of the heat: the model, its directions, the gas's absorption and
    /// scattering, and how often it is solved.
    fn radiation(&mut self, ui: &mut egui::Ui, e: &fluidcraft_case::setup::Energy) {
        use fluidcraft_case::radiation::{Radiation, RadiationModel};
        self.check(ui, "energy.radiation", "Radiation", e.radiation.is_some(), None);
        let Some(r) = &e.radiation else { return };
        let models: Vec<(String, String, Option<String>)> = RadiationModel::ALL
            .iter()
            .map(|m| {
                let why = (*m == RadiationModel::P1 && r.extinction() <= 0.0).then(|| "P-1 needs a gas that absorbs or scatters: give the absorption coefficient first".to_string());
                (m.id().to_string(), m.label().to_string(), why)
            })
            .collect();
        self.pick(ui, "energy.radiation.model", "Radiation model", r.model.id(), &models);
        if r.model == RadiationModel::DiscreteOrdinates {
            let orders: Vec<(String, String, Option<String>)> = Radiation::ORDERS.iter().map(|o| (o.to_string(), format!("S{o}: {} directions in 3D", o * (o + 2)), None)).collect();
            self.pick(ui, "energy.radiation.order", "Discrete ordinates order", &r.order.to_string(), &orders);
        }
        if r.model != RadiationModel::SurfaceToSurface {
            self.num(ui, "energy.radiation.absorption", "Absorption coefficient", r.absorption, "1/m", Dim::PER_LENGTH);
            self.num(ui, "energy.radiation.scattering", "Scattering coefficient", r.scattering, "1/m", Dim::PER_LENGTH);
            self.num(ui, "energy.radiation.refractive_index", "Refractive index", r.refractive_index, "", Dim::NONE);
        }
        self.num(ui, "energy.radiation.every", "Solve radiation every", r.every() as f64, "iterations", Dim::NONE);
    }

    /// The waves of a free-surface physics: regular or a sea state, and how they start.
    fn waves(&mut self, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
        use fluidcraft_waves::{Spectrum, Theory, WaveSpec};
        check_waves(self, ui, c);
        let Some(w) = &c.waves else { return };
        let regular = matches!(w.wave, WaveSpec::Regular { .. });
        let kinds = vec![("regular".to_string(), "Regular waves".to_string(), None), ("irregular".to_string(), "Irregular sea (spectrum)".to_string(), None)];
        self.pick(ui, "waves.kind", "Wave type", if regular { "regular" } else { "irregular" }, &kinds);
        match &w.wave {
            WaveSpec::Regular { height, period, theory, current } => {
                self.num(ui, "waves.height", "Wave height", *height, "m", Dim::LENGTH);
                self.num(ui, "waves.period", "Wave period", *period, "s", Dim::TIME);
                let mut opts = vec![("auto".to_string(), "Automatic".to_string(), None)];
                opts.extend(
                    Theory::ALL.iter().map(|t| (serde_json::to_value(t).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default(), t.label().to_string(), None)),
                );
                let cur = theory.and_then(|t| serde_json::to_value(t).ok()).and_then(|v| v.as_str().map(str::to_string)).unwrap_or_else(|| "auto".into());
                self.pick(ui, "waves.theory", "Wave theory", &cur, &opts);
                // What the automatic choice says for these numbers, and why.
                let g = c.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()).unwrap_or(9.80665);
                let depth = w.depth.unwrap_or(1e4);
                let note = match fluidcraft_waves::recommend(*height, *period, depth, *current, fluidcraft_waves::field::AUTO_TOLERANCE, g) {
                    Ok(r) => format!("{} ({}); λ = {:.1}, H/λ = {:.3}", r.theory.label(), r.reason, In(r.wave_length, "m"), r.steepness),
                    Err(e) => e,
                };
                text(ui, "Recommended", RichText::new(note).weak());
            }
            WaveSpec::Irregular(sp) => {
                let (kind, gamma) = match &sp.spectrum {
                    Spectrum::Jonswap { gamma, .. } => ("jonswap", Some(gamma.unwrap_or(0.0))),
                    Spectrum::PiersonMoskowitz { .. } => ("pierson_moskowitz", None),
                    Spectrum::Table { .. } => ("table", None),
                };
                let mut opts =
                    vec![("jonswap".to_string(), "JONSWAP (North Sea)".to_string(), None), ("pierson_moskowitz".to_string(), "Pierson–Moskowitz (open ocean)".to_string(), None)];
                if kind == "table" {
                    opts.push(("table".to_string(), "Tabulated (from the case file)".to_string(), None));
                }
                self.pick(ui, "waves.spectrum", "Spectrum", kind, &opts);
                if kind != "table" {
                    self.num(ui, "waves.hs", "Significant wave height Hs", sp.spectrum.hs(), "m", Dim::LENGTH);
                    self.num(ui, "waves.tp", "Peak period Tp", 2.0 * std::f64::consts::PI / sp.spectrum.peak(), "s", Dim::TIME);
                }
                if let Some(g) = gamma {
                    self.num(ui, "waves.gamma", "Peak enhancement γ (0 = from Hs, Tp)", g, "", Dim::NONE);
                }
                self.num(ui, "waves.seed", "Random seed", sp.seed as f64, "", Dim::NONE);
            }
        }
        self.vec3(ui, "waves.heading", "Direction of travel", w.heading, "", Dim::NONE);
        self.num(ui, "waves.depth", "Water depth (0 = from the mesh)", w.depth.unwrap_or(0.0), "m", Dim::LENGTH);
        let starts = vec![("waves".to_string(), "Waves in the whole domain".to_string(), None), ("calm".to_string(), "Calm water, waves come in".to_string(), None)];
        self.pick(ui, "waves.start", "Start", if w.start == fluidcraft_case::setup::WaveStart::Waves { "waves" } else { "calm" }, &starts);
    }

    fn region(&mut self, ui: &mut egui::Ui, name: &str) {
        let s = self.s;
        let Some(r) = s.regions.by_name(name) else { return };
        let physics: Vec<(String, String, Option<String>)> = s.physics.iter().map(|c| (c.name.clone(), c.name.clone(), None)).collect();
        let bounds: Vec<(String, SetupNode)> =
            r.boundaries.iter().map(|b| (format!("{} ({})", b.name, boundary_type(b).word.to_lowercase()), SetupNode::Boundary(name.into(), b.name.clone()))).collect();
        self.grid(ui, "region", |me, ui| {
            me.name(ui);
            me.pick(ui, "physics", "Physics", &r.physics, &physics);
            if r.sea_mesh.is_some() {
                crate::app::field(ui, "Domain size");
                if ui.link("set by the sea mesh plan").clicked() {
                    me.go(SetupNode::SeaMesh(name.into()));
                }
                ui.end_row();
            } else {
                me.domain(ui, r);
            }
            // its own start, in place of its physics' (a lattice Boltzmann tunnel's is the
            // solver's own)
            if !lattice_region(me.c, name) {
                let own = r.initial.as_ref().and_then(|i| serde_json::to_value(i).ok());
                let calm = s.physics.by_name(&r.physics).filter(|c| !c.free_surface()).map(|_| "calm water needs a free surface (water and air)".to_string());
                me.start(ui, own.as_ref(), calm, true);
            }
            me.links(ui, "Boundaries", bounds);
            // the parts in it (right-click a part, Assign to region..., to move one); a wind
            // tunnel's parts are its own nodes
            if crate::setuptree::is_setup_case(me.c) && me.c.tunnel.parts.is_empty() {
                let parts: Vec<(String, SetupNode)> = s.parts_in(name).into_iter().map(|p| (p.clone(), SetupNode::Part(p))).collect();
                me.links(ui, "Parts", parts);
            }
        });
    }

    /// A region's domain: sized by each solver or by you, its unit, the free length towards
    /// each side, and the floor at the parts' lowest point. An automatic domain shows the
    /// lengths of the solver that runs.
    fn domain(&mut self, ui: &mut egui::Ui, r: &fluidcraft_case::setup::Region) {
        if self.s.regions.get(0).is_some_and(|first| first.name == r.name) {
            let no_part = self.size.is_none().then(|| "import the pipe, the valve or the tank first".to_string());
            let sides = vec![("around".to_string(), "Around the parts".to_string(), None), ("inside".to_string(), "Inside the parts".to_string(), no_part)];
            self.pick(ui, "domain.fluid", "Where the fluid is", if r.domain.is_inside() { "inside" } else { "around" }, &sides);
        }
        if r.domain.is_inside() {
            return self.fluid_inside(ui, &r.name);
        }
        let d = shown_domain(self.c, r, self.size);
        let own = if lattice_region(self.c, &r.name) {
            "the lattice Boltzmann tunnel's own: 2 frontal sizes towards −X, 5 towards +X, 1.5 towards ±Y and ±Z"
        } else {
            "the finite-volume mesh's own: 6 part lengths towards +X, and 2 to the other sides, or as much more as a blunt part needs for them to raise its drag by at most 6 %"
        };
        self.check(ui, "domain.automatic", "Automatic domain", d.automatic, None);
        if d.automatic {
            ui.label("");
            // the floor at the part's lowest point is the one side that is not the solver's own
            let floor = if d.z_min == 0.0 { ", but for the floor (−Z), which is at the part's lowest point" } else { "" };
            ui.add(egui::Label::new(RichText::new(format!("{own}{floor}; change a length to set all six")).weak()).wrap());
            ui.end_row();
        }
        let units = vec![("part_lengths".to_string(), "part lengths".to_string(), None), ("metres".to_string(), "metres".to_string(), None)];
        let unit = serde_json::to_value(d.unit).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
        self.pick(ui, "domain.unit", "Domain unit", &unit, &units);
        let l = self.size.map(part_length).filter(|l| *l > 0.0);
        if let Some(l) = l {
            ui.label("");
            ui.add(egui::Label::new(RichText::new(format!("1 part length = {}: the largest size of the parts' box", written(l, "m", sig6))).weak()).wrap());
            ui.end_row();
        }
        let (unit, dim) = match d.unit {
            // in one piece where the row goes on below
            DomainUnit::PartLengths => ("part\u{a0}lengths", Dim::NONE),
            DomainUnit::Metres => ("m", Dim::LENGTH),
        };
        let sides = d.sides();
        // why each side is what it is (value.list): each solver's own, or yours
        let rows = fluidcraft_api::values::domain_rows(self.c, false);
        let node = format!("regions/{}", r.name);
        for (i, k) in ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"].into_iter().enumerate() {
            let label = AXIS_SIDES[i];
            crate::app::field(ui, label).on_hover_text(format!("Free length from the parts' box to the domain's {label} side"));
            crate::app::in_row(ui, |ui| {
                let key = format!("domain.{k}");
                // the unit after the box is its drag handle; in part lengths a length typed
                // ("3 m") is taken too, once the parts' size is known
                let mut n = Num::new(self.id(&key), Some(sides[i]), unit, dim).width(48.0).fit().range(Range::at_least(0.0)).drag(0.0).source(d.automatic);
                if dim == Dim::NONE && l.is_some() {
                    n = n.or_kind(Dim::LENGTH);
                }
                let o = n.show(ui);
                // Reset or Keep this value, from the number's right-click menu or the badge
                let asked = match &o.typed {
                    Some(t @ (Typed::Reset | Typed::Keep)) => Some(t.clone()),
                    _ => None,
                };
                if asked.is_none() {
                    if let Some(x) = self.domain_length(label, o, l) {
                        self.change(&key, json!(x));
                    }
                }
                let explain = rows.iter().find(|r| r["node"] == node.as_str() && r["field"] == key.as_str()).and_then(|r| r["explain"].as_str()).unwrap_or_default();
                match crate::quantity::source(ui, d.automatic, explain).or(asked) {
                    Some(Typed::Reset) => self.change("domain.automatic", json!(true)),
                    Some(Typed::Keep) => self.change("domain.automatic", json!(false)),
                    _ => {}
                }
            });
            ui.end_row();
        }
        self.check(ui, "domain.ground", "Ground at the part's lowest point", d.z_min == 0.0, None);
        // the floor far from the part: it floats free of it, which is not what a car or a building is
        if let (Some(l), Some(size)) = (l, self.size) {
            let gap = d.metres(size)[2][0] / l;
            if gap >= 0.5 {
                ui.label("");
                ui.add(egui::Label::new(RichText::new(format!("The floor (−Z) is {} part lengths from the part's lowest point, so the part floats free of it. For a car or a building, tick this: the floor then touches the part.", sig6(gap))).weak()).wrap());
                ui.end_row();
            }
        }
    }

    /// The fluid inside the parts: the openings it goes through, each with its boundary, and how much
    /// room it has.
    fn fluid_inside(&mut self, ui: &mut egui::Ui, region: &str) {
        let made = fluidcraft_api::inside::describe(self.c);
        if let Some(e) = made["error"].as_str() {
            ui.label("");
            ui.add(egui::Label::new(RichText::new(e).color(ui.visuals().warn_fg_color)).wrap());
            ui.end_row();
            return;
        }
        let size = |v: &Value, unit: &str| v.as_f64().map_or("–".into(), |x| fluidcraft_case::units::written(x, unit, fluidcraft_api::report_table::number));
        crate::app::field(ui, "Openings");
        ui.vertical(|ui| {
            let openings = made["openings"].as_array().map_or(&[][..], |a| a);
            let types = self.boundary_types(region, "");
            if openings.is_empty() {
                ui.add(egui::Label::new(RichText::new("none: every surface of the parts is a wall. A surface becomes an opening when you put it on an inlet or an outlet").weak()).wrap());
            }
            for o in openings {
                ui.horizontal_wrapped(|ui| {
                    let surface = o["surface"].as_str().unwrap_or_default();
                    match o["boundary"].as_str().and_then(|b| Some((b, boundary(self.s, region, b)?))) {
                        Some((b, bd)) => {
                            // which one it is, where a boundary has several: a report of what goes through one has its name
                            let opening = fluidcraft::model::short_name(surface);
                            if !opening.eq_ignore_ascii_case(b) {
                                ui.label(opening).on_hover_text(surface);
                            }
                            if ui.link(b).on_hover_text(surface).clicked() {
                                self.go(SetupNode::Boundary(region.into(), b.into()));
                            }
                            // what it is, and no other opening of its boundary
                            let key = format!("opening.{surface}");
                            if let Some(v) = self.combo(ui, &key, boundary_type(bd).key, &types, 150.0) {
                                self.change(&key, json!(v));
                            }
                            ui.weak(format!("{} wide", size(&o["hydraulic_diameter_m"], "m")));
                        }
                        None => {
                            ui.label(surface);
                            ui.weak("on no boundary: a wall");
                        }
                    }
                });
            }
        });
        ui.end_row();
        text(ui, "Volume of the fluid", size(&made["volume_m3"], "m³"));
        text(ui, "Wall area", size(&made["wall_area_m2"], "m²"));
        text(ui, "Hydraulic diameter", size(&made["hydraulic_diameter_m"], "m"));
    }

    /// The free length a domain side's field `o` handed over, in the domain's unit: a length
    /// typed into a side in part lengths comes in part lengths of parts `l` m long.
    fn domain_length(&mut self, what: &str, o: Out, l: Option<f64>) -> Option<f64> {
        match o.typed {
            Some(Typed::Other(q)) => match l {
                Some(l) if q.si >= 0.0 => Some(q.si / l),
                _ => {
                    self.out.errors.push(format!("{what}: it must be 0 or more"));
                    None
                }
            },
            _ => self.typed(what, o),
        }
    }

    /// The types a boundary of region `region` can have, with `current` among them: one that the region's physics cannot
    /// use is greyed out, with the reason.
    fn boundary_types(&self, region: &str, current: &str) -> Vec<(String, String, Option<String>)> {
        let choices = self.s.boundary_choices(region);
        let why_not = |key: &str| choices.iter().find(|c| c.value == key).and_then(|c| c.why_not.clone());
        BOUNDARY_TYPES.iter().filter(|x| (x.key != "other" && x.key != "slip_wall") || x.key == current).map(|x| (x.key.to_string(), x.label.to_string(), why_not(x.key))).collect()
    }

    fn boundary(&mut self, ui: &mut egui::Ui, region: &str, name: &str) {
        let s = self.s;
        let Some(b) = boundary(s, region, name) else { return };
        // slip is a setting of a wall (below), not a type of its own, as in STAR-CCM+ and Fluent
        let t = boundary_type(b);
        let t = if t.key == "slip_wall" { &BOUNDARY_TYPES[0] } else { t };
        let kind = serde_json::to_value(&b.kind).unwrap_or_default();
        let types = self.boundary_types(region, t.key);
        // a velocity inlet shows its velocity as it is given (below), the others their settings
        let inlet = match b.kind {
            BoundaryKind::Inlet { speed, direction, given } => Some((speed, direction, given)),
            _ => None,
        };
        let flow_inlet = matches!(b.kind, BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } | BoundaryKind::TotalPressureInlet { .. });
        let own = |k: &str| flow_inlet || (inlet.is_some() && ["speed", "direction", "given"].contains(&k));
        let mut keys: Vec<String> = kind.as_object().map(|o| o.keys().filter(|k| *k != "type" && !own(k.as_str())).cloned().collect()).unwrap_or_default();
        keys.sort_by_key(|k| (KIND_ORDER.iter().position(|x| x == k).unwrap_or(KIND_ORDER.len()), k.clone()));
        let damping = SetupNode::Damping(region.into(), name.into()).path();
        if !self.c.on_mesh(b) {
            ui.weak(format!("Not used now: the solver runs on mesh \u{201c}{}\u{201d}, which has none of its surfaces.", self.c.solver.mesh));
        }
        self.grid(ui, "boundary", |me, ui| {
            me.name(ui);
            me.pick(ui, "type", "Boundary type", t.key, &types);
            if let Some((speed, direction, given)) = inlet {
                me.inlet(ui, b, speed, direction, given);
                // the direction's axes: the global ones (Lab) or a frame of the case
                if given != InletGiven::Normal && (b.direction_frame.is_some() || !s.frames.is_empty()) {
                    let mut frames = vec![(String::new(), "Lab (global X, Y, Z)".to_string(), None)];
                    frames.extend(s.frames.iter().map(|f| (f.name.clone(), format!("{} ({})", f.name, f.kind.label().to_lowercase()), None)));
                    me.pick(ui, "direction_frame", "Direction in frame", b.direction_frame.as_deref().unwrap_or(""), &frames);
                }
            }
            if flow_inlet {
                me.flow_inlet(ui, b);
            }
            // the settings of this type; a setting a type gains later shows up here too
            for k in keys {
                let v = &kind[&k];
                let key = format!("kind.{k}");
                let (label, unit, dim) = kind_label(&k);
                if let Some(x) = v.as_f64() {
                    me.num(ui, &key, &label, x, &unit, dim);
                } else if let Some(x) = vec3_of(v) {
                    me.vec3(ui, &key, &label, x, &unit, dim);
                } else if let Some(on) = v.as_bool() {
                    me.check(ui, &key, &label, on, None);
                } else {
                    text(ui, &label, v.to_string());
                }
            }
            // wave damping is for a free surface (or to take off where it is)
            let waves = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)).is_some_and(|c| c.free_surface());
            if waves || b.damping.is_some() {
                me.check(ui, "damping", "Wave damping", b.damping.is_some(), None);
            }
            if b.damping.is_some() {
                me.values(ui, &damping, None);
            }
            if (waves && matches!(b.kind, fluidcraft_case::setup::BoundaryKind::Wall { .. })) || b.contact_angle.is_some() {
                me.contact_angle(ui, region, b);
            }
            if (waves && inlet.is_some()) || b.water_level.is_some() {
                me.inlet_water_level(ui, b);
            }
            if matches!(b.kind, fluidcraft_case::setup::BoundaryKind::Inlet { .. }) {
                me.inlet_profile(ui, b);
                // the speed above is then the wind at the reference height
                me.check(ui, "wind", "Atmospheric wind profile", b.wind.is_some(), None);
                if let Some(w) = b.wind {
                    me.num(ui, "wind.reference_height", "Wind given at height", w.reference_height, "m", Dim::LENGTH);
                    me.num(ui, "wind.roughness_length", "Roughness length (sea 0.0002)", w.roughness_length, "m", Dim::LENGTH);
                    me.wind_from(ui, region, b);
                    // for the solver that follows them; the finite volumes have them in their turbulence model
                    if w.gusts.is_some() || lattice_region(me.c, region) {
                        me.check(ui, "wind.gusts", "Gusts come in with the wind", w.gusts.is_some(), None);
                    }
                    if let Some(g) = w.gusts {
                        let land = fluidcraft_case::gusts::Gusts::default().of(&w, 1.0);
                        me.auto_num(ui, "wind.gusts.intensity", "How much it swings", g.intensity, land.along, "%", Dim::NONE);
                        me.auto_num(ui, "wind.gusts.length", "Length of the gusts", g.length, land.length, "m", Dim::LENGTH);
                    }
                }
            }
            me.boundary_heat(ui, region, b);
            me.boundary_solar(ui, region, b);
            me.wall_motion(ui, region, b);
            me.boundary_film(ui, region, b);
            me.boundary_particles(ui, region, b);
            me.boundary_gases(ui, region, b);
            me.outlet_rows(ui, b);
            me.wall_roughness(ui, b);
            me.boundary_mixture(ui, region, b);
            me.boundary_eulerian(ui, region, b);
        });
        // a surface belongs to one boundary of the region
        let taken: Vec<(String, String)> = s
            .regions
            .by_name(region)
            .map(|r| r.boundaries.iter().filter(|o| o.name != name).flat_map(|o| o.surfaces.iter().map(|x| (x.clone(), o.name.clone()))).collect())
            .unwrap_or_default();
        self.surfaces(ui, &b.surfaces, &taken);
    }

    /// A velocity inlet's velocity as it is given: its speed and the direction it flows in (with
    /// a button for each way along an axis, and the angles that write it), its X, Y and Z
    /// components, or its speed into the domain normal to the boundary.
    fn inlet(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary, speed: f64, direction: [f64; 3], given: InletGiven) {
        let modes: Vec<(String, String, Option<String>)> = [("speed_and_direction", "Speed and direction"), ("components", "Components"), ("normal", "Normal to the boundary")]
            .iter()
            .map(|(k, l)| (k.to_string(), l.to_string(), None))
            .collect();
        let cur = serde_json::to_value(given).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
        self.pick(ui, "kind.given", "Velocity given as", &cur, &modes);
        let e = fluidcraft_case::setup::unit(direction);
        match given {
            InletGiven::Components => {
                let v = e.unwrap_or([1.0, 0.0, 0.0]).map(|c| c * speed);
                self.vec3(ui, "kind.velocity", "Velocity", v, "m/s", Dim::VELOCITY);
                // (a function gives the speed, along the direction the components have)
                if crate::given::function_row(ui, self.c, self.fx.node(), "speed", &mut self.out.commands) {
                    ui.end_row();
                }
            }
            InletGiven::Normal => {
                self.num(ui, "kind.speed", "Velocity", speed, "m/s", Dim::VELOCITY);
                self.straight_in(ui, b, |f| format!("{}, {}", with_unit(f.volume, "m³/s"), with_unit(f.mass, "kg/s")));
            }
            InletGiven::SpeedAndDirection => {
                self.num(ui, "kind.speed", "Velocity", speed, "m/s", Dim::VELOCITY);
                self.vec3(ui, "kind.direction", "Direction", direction, "", Dim::NONE);
                // along an axis at a click (a 2D mesh has no flow along Z)
                let flat = self.c.two_d().is_some();
                ui.label("");
                crate::app::in_row(ui, |ui| {
                    for (k, a) in ["X", "Y", "Z"].iter().enumerate().take(if flat { 2 } else { 3 }) {
                        for (sign, s) in [(1.0, "+"), (-1.0, "\u{2212}")] {
                            let mut u = [0.0; 3];
                            u[k] = sign;
                            let on = e == Some(u);
                            if ui.selectable_label(on, format!("{s}{a}")).on_hover_text(format!("the flow along {s}{a}")).clicked() && !on {
                                self.change("kind.direction", json!(u));
                            }
                        }
                    }
                });
                ui.end_row();
                // the angles that write the direction: one round a section, in the plane of its mesh
                let of_the_case = self.c.angle_of_attack().is_some();
                let Some((alpha, beta)) = fluidcraft_case::setup::angles_of(direction) else { return };
                if flat {
                    let angle = direction[1].atan2(direction[0]);
                    crate::app::field(ui, "Angle of attack");
                    crate::app::in_row(ui, |ui| {
                        if of_the_case {
                            if let Some(x) = self.varied_box(ui, "angle_of_attack", "Angle of attack", angle, "°", Dim::ANGLE) {
                                self.change("angle_of_attack", json!(x));
                            }
                        } else if let Some(x) = self.unit_box(ui, "kind.angles.1", "Angle of attack", Some(angle), "°", Dim::ANGLE, 70.0, "") {
                            self.change("kind.direction", json!([x.cos(), x.sin(), 0.0]));
                        }
                        ui.weak("about Z, from +X towards +Y");
                    });
                    ui.end_row();
                    return;
                }
                for (i, label, hint, v) in [(0, "Angle of attack", "about Y, from +X towards +Z", alpha), (1, "Yaw angle", "about Z, from +X towards +Y", beta)] {
                    crate::app::field(ui, label);
                    crate::app::in_row(ui, |ui| {
                        // in degrees, or in any unit of an angle ("0.1 rad"); the ° is its drag handle
                        if let Some(x) = self.unit_box(ui, &format!("kind.angles.{i}"), label, Some(v), "°", Dim::ANGLE, 70.0, "") {
                            let mut a = [alpha, beta];
                            a[i] = x;
                            self.change("kind.angles", json!(a));
                        }
                        ui.weak(hint);
                    });
                    ui.end_row();
                }
            }
        }
    }

    /// That the flow comes in normal to the faces of inlet `b`, and `what` that comes to where it is known
    /// ([`Case::inflow`]): under a speed the flow, and under a flow the speed.
    fn straight_in(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary, what: impl Fn(Inflow) -> String) {
        ui.label("");
        ui.vertical(|ui| {
            ui.weak("into the domain, normal to each face of the boundary");
            if let Some(f) = self.c.inflow(b) {
                ui.weak(format!("{} through {}", what(f), with_unit(f.area, "m²")));
            }
        });
        ui.end_row();
    }

    /// The rows of a mass-flow, volume-flow or total-pressure inlet: the flow rate or the total
    /// pressure, the way the flow comes in (normal to the boundary, or along a direction) and, for
    /// the total-pressure inlet, the total temperature.
    fn flow_inlet(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary) {
        let (direction, temperature) = match b.kind {
            BoundaryKind::MassFlowInlet { mass_flow_rate, direction } => {
                self.num(ui, "kind.mass_flow_rate", "Mass flow rate", mass_flow_rate, "kg/s", Dim::MASS_FLOW);
                (direction, None)
            }
            BoundaryKind::VolumeFlowInlet { volume_flow_rate, direction } => {
                self.num(ui, "kind.volume_flow_rate", "Volume flow rate", volume_flow_rate, "m\u{b3}/s", Dim::VOLUME_FLOW);
                (direction, None)
            }
            BoundaryKind::TotalPressureInlet { total_pressure, direction, temperature } => {
                self.num(ui, "kind.total_pressure", "Total pressure", total_pressure, "Pa", Dim::PRESSURE);
                (direction, Some(temperature))
            }
            _ => return,
        };
        self.check(ui, "kind.direction_on", "Flow along a direction", direction.is_some(), None);
        match direction {
            Some(d) => self.vec3(ui, "kind.direction", "Direction", d, "", Dim::NONE),
            None => self.straight_in(ui, b, |f| format!("{} on average,", with_unit(f.speed, "m/s"))),
        }
        if let Some(t) = temperature {
            self.check(ui, "kind.temperature_on", "Total temperature given", t.is_some(), None);
            if let Some(t) = t {
                self.num(ui, "kind.temperature", "Total temperature", t, "\u{b0}C", Dim::TEMPERATURE);
            }
        }
    }

    /// An inlet's velocity from a profile file (`boundary.profile`): the file, with a button to
    /// choose it and one to take it off, and how a face takes its velocity from the points.
    fn inlet_profile(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary) {
        crate::app::field(ui, "Profile from file");
        crate::app::in_row(ui, |ui| {
            match &b.profile {
                Some(p) => {
                    ui.label(p.file.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()).on_hover_text(p.file.display().to_string());
                }
                None => {
                    ui.weak("none: the speed above");
                }
            }
            if ui.button("Choose file...").on_hover_text("A CSV with a header row x,y,z,u,v,w and a row for each point: positions in m, velocity in m/s").clicked() {
                if let Some(f) = rfd::FileDialog::new().set_title("Inlet profile").add_filter("CSV", &["csv", "txt"]).pick_file() {
                    self.change("profile", json!(f.to_string_lossy()));
                }
            }
            if b.profile.is_some() && ui.small_button("Remove").clicked() {
                self.change("profile", Value::Null);
            }
        });
        ui.end_row();
        self.profile_table(ui, b);
        if let Some(p) = &b.profile {
            let cur = serde_json::to_value(p.method).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
            let modes: Vec<(String, String, Option<String>)> =
                [("inverse_distance", "Inverse distance (four nearest points)"), ("nearest", "Nearest point")].iter().map(|(k, l)| (k.to_string(), l.to_string(), None)).collect();
            self.pick(ui, "profile.method", "Profile lookup", &cur, &modes);
        }
    }

    /// An inlet's velocity from a case table (`boundary.profile` with a `table`): the table and
    /// its X, Y, Z columns and the three velocity columns. Shown when the case has a table, or
    /// the inlet already reads one.
    fn profile_table(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary) {
        let tables: Vec<String> = self.c.tables.iter().map(|t| t.name.clone()).collect();
        let cur = b.profile.as_ref().and_then(|p| p.table.clone());
        if tables.is_empty() && cur.is_none() {
            return;
        }
        crate::app::field(ui, "Profile from table");
        crate::app::in_row(ui, |ui| {
            let name = cur.as_ref().map(|t| t.name.clone()).unwrap_or_default();
            let mut out = None;
            egui::ComboBox::from_id_salt(("profile.table", &b.name)).width(110.0).selected_text(if name.is_empty() { "none: the speed or file" } else { name.as_str() }).show_ui(ui, |ui| {
                for t in &tables {
                    if ui.selectable_label(*t == name, t).clicked() && *t != name {
                        out = Some(table_columns(self.c, t));
                    }
                }
            });
            if let Some(t) = cur {
                let cols: Vec<String> = self.c.tables.by_name(&t.name).map(|x| x.columns.iter().map(|c| c.name.clone()).collect()).unwrap_or_default();
                let mut t = t;
                let mut changed = false;
                let mut pick = |ui: &mut egui::Ui, label: &str, cell: &mut String| {
                    ui.label(egui::RichText::new(label).weak());
                    egui::ComboBox::from_id_salt(("profile.col", &b.name, label)).width(70.0).selected_text(cell.as_str()).show_ui(ui, |ui| {
                        for c in &cols {
                            if ui.selectable_label(c == cell, c).clicked() && c != cell {
                                *cell = c.clone();
                                changed = true;
                            }
                        }
                    });
                };
                pick(ui, "X", &mut t.x);
                pick(ui, "Y", &mut t.y);
                pick(ui, "Z", &mut t.z);
                for (i, l) in ["velocity X", "velocity Y", "velocity Z"].into_iter().enumerate() {
                    if let Some(cell) = t.value.get_mut(i) {
                        pick(ui, l, cell);
                    }
                }
                if changed {
                    out = Some(json!({"name": t.name, "x": t.x, "y": t.y, "z": t.z, "value": t.value}));
                }
            }
            if let Some(o) = out {
                self.change("profile.table", o);
            }
        });
        ui.end_row();
    }

    /// The contact angle of a wall with the free surface (`boundary.contact_angle`, degrees in
    /// the case): empty is 90°, the surface meets the wall square. It acts with surface tension.
    fn contact_angle(&mut self, ui: &mut egui::Ui, region: &str, b: &fluidcraft_case::setup::Boundary) {
        let s = self.s;
        let tension = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)).is_some_and(|c| c.surface_tension.is_some());
        crate::app::field(ui, "Contact angle");
        crate::app::in_row(ui, |ui| {
            let given = b.contact_angle.map(f64::to_radians);
            if let Some(v) = self.num_box(ui, "contact_angle", "Contact angle", given, "°", Dim::ANGLE, 70.0, "90 (square)") {
                self.change("contact_angle", json!(v));
            }
            if b.contact_angle.is_some() && ui.small_button("90°").on_hover_text("No wall adhesion: the free surface meets the wall square").clicked() {
                self.change("contact_angle", Value::Null);
            }
            if !tension {
                ui.weak("acts with surface tension");
            }
        });
        ui.end_row();
    }

    /// How high the liquid stands in a velocity inlet of a free surface, with gas above it (`boundary.water_level`): empty is liquid over
    /// the whole inlet.
    fn inlet_water_level(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary) {
        crate::app::field(ui, "Inlet water level");
        ui.horizontal(|ui| {
            if let Some(v) = self.num_box(ui, "water_level", "Inlet water level", b.water_level, "m", Dim::LENGTH, 90.0, "whole inlet") {
                self.change("water_level", json!(v));
            }
            if b.water_level.is_some() && ui.small_button("Whole inlet").on_hover_text("Water comes in over the whole height of the inlet").clicked() {
                self.change("water_level", Value::Null);
            }
        });
        ui.end_row();
    }

    /// Radiation at a boundary of a physics with radiation: a wall's emissivity, an opening's
    /// radiation temperature.
    fn boundary_radiation(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary, open: bool, wall: bool, start: f64) {
        let r = b.radiation.unwrap_or_default();
        let (key, label, value, unit, dim, hint) = if wall {
            ("radiation.emissivity", "Emissivity", r.emissivity, "", Dim::NONE, "1 (black)".to_string())
        } else if open {
            let own = match b.thermal {
                Some(fluidcraft_case::setup::ThermalBc::Temperature { value }) => value,
                _ => start,
            };
            ("radiation.temperature", "Radiation temperature", r.temperature, "°C", Dim::TEMPERATURE, show_in(own, shown_unit("°C", Dim::TEMPERATURE)))
        } else {
            return;
        };
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, value, unit, dim, 90.0, &hint) {
                self.change(key, json!(v));
            }
        });
        ui.end_row();
    }

    /// How warm what flows in through `b` is: as physics `physics` starts (`start`, K) until you give a temperature.
    fn inflow_temperature(&mut self, ui: &mut egui::Ui, b: &fluidcraft_case::setup::Boundary, physics: &str, start: f64) {
        let (key, label) = ("thermal.value", "Temperature");
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if crate::given::table_row(ui, self.c, self.fx.node(), key, "°C", &mut self.out.commands) {
                return;
            }
            let Some(set) = b.inflow_temperature() else {
                if let Some(v) = self.unit_box(ui, key, label, Some(start), "°C", Dim::TEMPERATURE, 90.0, "") {
                    self.change(key, json!(v));
                }
                ui.weak("automatic").on_hover_text(format!("The starting temperature of physics \u{201c}{physics}\u{201d}, until you give one"));
                return;
            };
            if let Some(v) = self.fx_box(ui, key, key, label, set, "°C", Dim::TEMPERATURE, 90.0) {
                self.change(key, json!(v));
            }
            if ui.small_button("Automatic").on_hover_text(format!("Go back to the starting temperature of physics \u{201c}{physics}\u{201d}")).clicked() {
                self.change(key, Value::Null);
            }
        });
        ui.end_row();
        if crate::given::function_row(ui, self.c, self.fx.node(), key, &mut self.out.commands) {
            ui.end_row();
        }
    }

    /// Heat and scalars at a boundary, when its region's physics has them.
    fn boundary_heat(&mut self, ui: &mut egui::Ui, region: &str, b: &fluidcraft_case::setup::Boundary) {
        use fluidcraft_case::setup::{BoundaryKind, ThermalBc};
        let s = self.s;
        let Some(c) = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)) else { return };
        let wall = matches!(b.kind, BoundaryKind::Wall { .. });
        let inlet = b.kind.lets_flow_in();
        if let Some(e) = c.energy.as_ref().filter(|_| inlet) {
            // (a total-pressure inlet can have its temperature with its pressure, which is the one used then)
            if b.heat_condition() == b.thermal {
                self.inflow_temperature(ui, b, &c.name, e.initial_temperature);
            }
            if e.radiation.is_some() {
                self.boundary_radiation(ui, b, true, false, e.initial_temperature);
            }
        } else if let Some(e) = &c.energy {
            let default = if wall { "Default: adiabatic".to_string() } else { "Default: heat passes through".to_string() };
            let mut opts = vec![("default".to_string(), default, None), ("temperature".to_string(), "Temperature".to_string(), None)];
            if wall {
                opts.push(("heat_flux".to_string(), "Heat flux".to_string(), None));
                opts.push(("adiabatic".to_string(), "Adiabatic".to_string(), None));
                opts.push(("convection".to_string(), "Convection to surroundings".to_string(), None));
            }
            let (cur, value, unit, dim) = match b.thermal {
                None => ("default", None, "", Dim::NONE),
                Some(ThermalBc::Temperature { value }) => ("temperature", Some(value), "°C", Dim::TEMPERATURE),
                Some(ThermalBc::HeatFlux { value }) => ("heat_flux", Some(value), "W/m²", Dim::NONE),
                Some(ThermalBc::Adiabatic) => ("adiabatic", None, "", Dim::NONE),
                Some(ThermalBc::Convection { .. }) => ("convection", None, "", Dim::NONE),
            };
            self.pick(ui, "thermal", "Heat", cur, &opts);
            if let Some(v) = value {
                self.num(ui, "thermal.value", if cur == "temperature" { "Temperature" } else { "Heat flux into the fluid" }, v, unit, dim);
            }
            if let Some(ThermalBc::Convection { htc, ambient }) = b.thermal {
                self.num(ui, "thermal.htc", "Heat transfer coefficient", htc, "W/(m²·K)", Dim::HEAT_TRANSFER_COEFFICIENT);
                self.num(ui, "thermal.ambient", "Ambient temperature", ambient, "°C", Dim::TEMPERATURE);
            }
            // a thin wall adds its resistance to a temperature or a convection condition on a wall
            if wall && matches!(b.thermal, Some(ThermalBc::Temperature { .. } | ThermalBc::Convection { .. })) {
                self.check(ui, "thin_wall", "Thin wall", b.thin_wall.is_some(), None);
                if let Some(t) = b.thin_wall {
                    self.num(ui, "thin_wall.thickness", "Wall thickness", t.thickness, "m", Dim::LENGTH);
                    self.num(ui, "thin_wall.conductivity", "Wall conductivity", t.conductivity, "W/(m·K)", Dim::CONDUCTIVITY);
                }
            }
            if e.radiation.is_some() {
                self.boundary_radiation(ui, b, matches!(b.kind, BoundaryKind::Outlet { .. }), wall, e.initial_temperature);
            }
        }
        for sc in &c.scalars {
            let cond = b.scalars.iter().find(|x| x.scalar == sc.name);
            let field = fluidcraft_case::function::scalar_field(&sc.name);
            let label = format!("{} ({})", sc.name, if cond.is_some_and(|x| x.flux) { "flux per m²" } else { "value" });
            crate::app::field(ui, &label);
            crate::app::in_row(ui, |ui| {
                let key = format!("scalar.{}", sc.name);
                let hint = if inlet { format!("{} (start value)", sig6(sc.initial)) } else { "none".to_string() };
                let (function, follows) = self.fx.function(&field);
                let o = Num::new(self.id(&key), cond.map(|x| x.value), &sc.unit, Dim::NONE).width(90.0).hint(&hint).function(function, follows).show(ui);
                self.given(ui, &field, &o);
                if let Some(v) = self.typed(&label, o) {
                    self.change(&key, json!(v));
                }
                if wall && cond.is_some() {
                    let mut f = cond.is_some_and(|x| x.flux);
                    if ui.checkbox(&mut f, "flux").changed() {
                        self.change(&format!("{key}.flux"), json!(f));
                    }
                }
            });
            ui.end_row();
            if crate::given::function_row(ui, self.c, self.fx.node(), &field, &mut self.out.commands) {
                ui.end_row();
            }
        }
    }

    fn damping(&mut self, ui: &mut egui::Ui, name: &str) {
        ui.weak(format!("Waves are calmed over this zone inward from {name}, so they leave without reflecting back at the boat."));
        ui.add_space(4.0);
        let path = self.path.clone();
        self.grid(ui, "damping", |me, ui| me.values(ui, &path, None));
        ui.add_space(4.0);
        if ui.button("Remove wave damping").clicked() {
            self.change("remove", Value::Null);
        }
    }

    fn sea(&mut self, ui: &mut egui::Ui, region: &str) {
        let s = self.s;
        let Some(m) = s.regions.by_name(region).and_then(|r| r.sea_mesh.as_ref()) else { return };
        ui.weak("The sea and its mesh are sized from these; every size below follows them until you set it.");
        ui.add_space(4.0);
        let levels: Vec<(String, String, Option<String>)> = ["draft", "standard", "final"].iter().map(|l| (l.to_string(), choice_label(l), None)).collect();
        self.grid(ui, "sea", |me, ui| {
            me.num(ui, "hull_length", "Hull length", m.hull_length, "m", Dim::LENGTH);
            me.num(ui, "drop_height", "Drop height", m.drop_height, "m", Dim::LENGTH);
            me.check(ui, "waves", "Waves", m.waves, None);
            me.pick(ui, "level", "Mesh level", &word_of(serde_json::to_value(m.level).unwrap_or_default()), &levels);
            text(ui, "Cell growth", sig6(m.growth));
        });
        ui.add_space(6.0);
        ui.strong("Sizes");
        let path = self.path.clone();
        self.grid(ui, "sea sizes", |me, ui| me.values(ui, &path, None));
    }

    fn body(&mut self, ui: &mut egui::Ui, name: &str) {
        let s = self.s;
        let Some(b) = s.bodies.by_name(name) else { return };
        let j = serde_json::to_value(b).unwrap_or_default();
        let free = j["motion"]["type"] == "free";
        let motion = [("fixed", "Fixed"), ("free", "Free to move")].map(|(v, l)| (v.to_string(), l.to_string(), None));
        let mut users: Vec<(String, SetupNode)> = s.panels.iter().filter(|x| x.body == name).map(|x| (x.name.clone(), SetupNode::Panels(x.name.clone()))).collect();
        users.extend(s.frames.iter().filter(|x| x.body.as_deref() == Some(name)).map(|x| (format!("frame {}", x.name), SetupNode::Frame(x.name.clone()))));
        self.grid(ui, "body", |me, ui| {
            me.name(ui);
            me.num(ui, "mass", "Mass", b.mass, "kg", Dim::MASS);
            me.vec3(ui, "cg", "Centre of gravity", b.cg, "m", Dim::LENGTH);
            me.vec3(ui, "inertia", "Moments of inertia", b.inertia, "kg·m²", Dim::INERTIA);
            me.pick(ui, "motion", "Motion", if free { "free" } else { "fixed" }, &motion);
            if free {
                crate::app::field(ui, "Degrees of freedom");
                // moving along the axes on the first line, turning about them on the second
                ui.vertical(|ui| {
                    for (row, names) in [(0, ["move X", "move Y", "move Z"]), (3, ["turn about X (roll)", "turn about Y (pitch)", "turn about Z (yaw)"])] {
                        crate::app::in_row(ui, |ui| {
                            for (k, l) in names.into_iter().enumerate() {
                                let i = row + k;
                                let mut on = j["motion"]["dofs"][i].as_bool().unwrap_or(true);
                                if ui.checkbox(&mut on, l).changed() {
                                    me.change(&format!("dof.{i}"), json!(on));
                                }
                            }
                        });
                    }
                });
                ui.end_row();
            }
            if b.launch.is_some() {
                text(ui, "Starting speed", RichText::new("given by the launch").weak());
            } else {
                me.vec3(ui, "initial_velocity", "Starting speed", b.initial_velocity, "m/s", Dim::VELOCITY);
            }
            crate::app::field(ui, "Launch");
            crate::app::in_row(ui, |ui| {
                if b.launch.is_some() {
                    if ui.link("from a ramp").clicked() {
                        me.go(SetupNode::Launch(name.into()));
                    }
                    if ui.small_button("Remove").clicked() {
                        me.change("launch", json!(false));
                    }
                } else {
                    ui.weak("none");
                    if ui.small_button("Add a launch from a ramp").clicked() {
                        me.change("launch", json!(true));
                    }
                }
            });
            ui.end_row();
            me.links(ui, "Used by", users);
        });
        let taken: Vec<(String, String)> = s.bodies.iter().filter(|o| o.name != name).flat_map(|o| o.surfaces.iter().map(|x| (x.clone(), o.name.clone()))).collect();
        self.surfaces(ui, &b.surfaces, &taken);
    }

    fn launch(&mut self, ui: &mut egui::Ui, body: &str) {
        let s = self.s;
        let Some(l) = s.bodies.by_name(body).and_then(|b| b.launch.as_ref()) else { return };
        ui.weak("The slide down the ramp and the fall through the air are worked out before the CFD starts; the CFD takes over just above the water.");
        ui.add_space(4.0);
        let path = self.path.clone();
        self.grid(ui, "launch", |me, ui| {
            me.num(ui, "ramp_angle", "Ramp angle", l.ramp_angle, "°", Dim::ANGLE);
            me.num(ui, "ramp_end_height", "Drop height", l.ramp_end_height, "m", Dim::LENGTH);
            me.num(ui, "slide_length", "Slide length", l.slide_length, "m", Dim::LENGTH);
            me.values(ui, &path, None);
        });
        ui.add_space(4.0);
        if ui.button("Remove the launch").clicked() {
            if let Some((id, p)) = edit_for(s, &SetupNode::Body(body.into()), "launch", json!(false)) {
                self.out.commands.push(Command::Exec(id.into(), p));
            }
        }
    }

    /// The bodies, to pick the one an object belongs to (and `current`, if it is not one).
    fn bodies(&self, current: &str) -> Vec<(String, String, Option<String>)> {
        let mut v: Vec<(String, String, Option<String>)> = self.s.bodies.iter().map(|b| (b.name.clone(), b.name.clone(), None)).collect();
        if !current.is_empty() && !v.iter().any(|o| o.0 == current) {
            v.push((current.into(), format!("{current} (not found)"), None));
        }
        v
    }

    fn panels(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(p) = self.s.panels.by_name(name) else { return };
        let bodies = self.bodies(&p.body);
        let path = self.path.clone();
        self.grid(ui, "panels", |me, ui| {
            me.name(ui);
            me.pick(ui, "body", "Body", &p.body, &bodies);
            me.values(ui, &path, None);
        });
        self.surfaces(ui, &p.surfaces, &[]);
    }

    fn frame(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(f) = self.s.frames.by_name(name) else { return };
        let mut with = vec![(String::new(), "Nothing (fixed)".to_string(), None)];
        with.extend(self.bodies(f.body.as_deref().unwrap_or("")));
        self.grid(ui, "frame", |me, ui| {
            me.name(ui);
            let kinds: Vec<(String, String, Option<String>)> = [("cartesian", "Cartesian (X, Y, Z)"), ("cylindrical", "Cylindrical (radial, tangential, axial)")].iter().map(|(k, l)| (k.to_string(), l.to_string(), None)).collect();
            me.pick(ui, "kind", "Kind", if f.kind == fluidcraft_case::setup::FrameKind::Cylindrical { "cylindrical" } else { "cartesian" }, &kinds);
            me.pick(ui, "body", "Moves with", f.body.as_deref().unwrap_or(""), &with);
            me.vec3(ui, "origin", "Origin", f.origin, "m", Dim::LENGTH);
            me.vec3(ui, "x", "X axis", f.x, "", Dim::NONE);
            me.vec3(ui, "z", "Z axis", f.z, "", Dim::NONE);
        });
    }

    /// A row with a surface condition of a solid: its type and its numbers. `fluid` names the
    /// choice of no condition of its own (heat crosses to the fluid), where there is one.
    fn condition(&mut self, ui: &mut egui::Ui, key: &str, label: &str, cur: Option<fluidcraft_case::solid::SolidBc>, fluid: Option<&str>) {
        use fluidcraft_case::solid::SolidBc;
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
            let mut opts = vec![];
            if let Some(f) = fluid {
                opts.push(o("fluid", f));
            }
            opts.extend([o("temperature", "Temperature"), o("heat_flux", "Heat flux"), o("convection", "Convection"), o("adiabatic", "Adiabatic")]);
            let t = match cur {
                None => "fluid",
                Some(SolidBc::Temperature { .. }) => "temperature",
                Some(SolidBc::HeatFlux { .. }) => "heat_flux",
                Some(SolidBc::Convection { .. }) => "convection",
                Some(SolidBc::Adiabatic) => "adiabatic",
            };
            if let Some(v) = self.combo(ui, key, t, &opts, 120.0) {
                self.change(key, json!(v));
            }
            // a number of the condition: `outside.value`, `bc.value:<surface>`
            let fk = |f: &str| match key.strip_prefix("bc:") {
                Some(surface) => format!("bc.{f}:{surface}"),
                None => format!("{key}.{f}"),
            };
            let num = |me: &mut Self, ui: &mut egui::Ui, f: &str, v: f64, unit: &str, dim: Dim, what: &str| {
                let k = fk(f);
                if let Some(x) = me.num_box(ui, &k, what, Some(v), unit, dim, 60.0, "") {
                    me.change(&k, json!(x));
                }
            };
            match cur {
                Some(SolidBc::Temperature { value }) => num(self, ui, "value", value, "°C", Dim::TEMPERATURE, "Temperature"),
                Some(SolidBc::HeatFlux { value }) => num(self, ui, "value", value, "W/m²", Dim::HEAT_FLUX, "Heat flux into the solid"),
                Some(SolidBc::Convection { coefficient, ambient }) => {
                    num(self, ui, "coefficient", coefficient, "W/(m²·K)", Dim::HEAT_TRANSFER_COEFFICIENT, "Heat transfer coefficient");
                    num(self, ui, "ambient", ambient, "°C", Dim::TEMPERATURE, "Ambient temperature");
                }
                _ => {}
            }
        });
        ui.end_row();
    }

    /// A row for the contact of the solid shown with solid `other`: how heat crosses where the two
    /// touch, and its numbers.
    fn joint(&mut self, ui: &mut egui::Ui, other: &str, cur: Option<fluidcraft_case::solid::Joint>) {
        use fluidcraft_case::solid::Joint;
        crate::app::field(ui, other);
        crate::app::in_row(ui, |ui| {
            let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
            let opts = [o("perfect", "One piece"), o("resistance", "Contact resistance"), o("layer", "Layer between them"), o("insulated", "No heat crosses")];
            let t = match cur {
                None | Some(Joint::Perfect) => "perfect",
                Some(Joint::Resistance { .. }) => "resistance",
                Some(Joint::Layer { .. }) => "layer",
                Some(Joint::Insulated) => "insulated",
            };
            let key = format!("joint:{other}");
            if let Some(v) = self.combo(ui, &key, t, &opts, 120.0) {
                self.change(&key, json!(v));
            }
            let num = |me: &mut Self, ui: &mut egui::Ui, f: &str, v: f64, unit: &str, dim: Dim, what: &str| {
                let k = format!("joint.{f}:{other}");
                if let Some(x) = me.num_box(ui, &k, what, Some(v), unit, dim, 60.0, "") {
                    me.change(&k, json!(x));
                }
            };
            match cur {
                Some(Joint::Resistance { value }) => num(self, ui, "value", value, "m²·K/W", Dim::THERMAL_RESISTANCE, "Contact resistance"),
                Some(Joint::Layer { thickness, conductivity }) => {
                    num(self, ui, "thickness", thickness, "mm", Dim::LENGTH, "Thickness of the layer");
                    num(self, ui, "conductivity", conductivity, "W/(m·K)", Dim::CONDUCTIVITY, "Conductivity of the layer");
                }
                _ => {}
            }
        });
        ui.end_row();
    }

    /// A row with a number that has an automatic value when not set: `hint` shows it, Reset
    /// hands it back.
    #[allow(clippy::too_many_arguments)]
    fn optional_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, si: Option<f64>, unit: &str, dim: Dim, hint: &str, reset: &str) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.unit_box(ui, key, label, si, unit, dim, 90.0, hint) {
                self.change(key, json!(v));
            }
            if si.is_some() && ui.small_button("Reset").on_hover_text(reset).clicked() {
                self.change(key, Value::Null);
            }
        });
        ui.end_row();
    }

    fn solid(&mut self, ui: &mut egui::Ui, name: &str) {
        use fluidcraft_case::solid::{library, library_material, HeatSource, SolidShape};
        let s = self.s;
        let Some(x) = s.solids.by_name(name) else { return };
        let p = x.properties.value;
        ui.weak(match &x.shape {
            SolidShape::Part { .. } => "Heat conducts inside the part and crosses to the fluid and to other solids where they touch it. A surface with a condition of its own keeps that.",
            SolidShape::ThinWall { .. } => "A thin wall on wall surfaces of the fluid: heat goes through its thickness, from the fluid to its outside, not along it.",
        });
        ui.add_space(4.0);
        self.grid(ui, "solid", |me, ui| {
            me.name(ui);
            match &x.shape {
                SolidShape::Part { part } => {
                    let mut parts: Vec<(String, String, Option<String>)> = s.parts.iter().map(|q| (q.name.clone(), q.name.clone(), None)).collect();
                    if s.parts.find(part).is_none() {
                        parts.push((part.clone(), format!("{part} (not found)"), None));
                    }
                    me.pick(ui, "part", "Part", part, &parts);
                    me.condition(ui, "outside", "Where nothing touches it", Some(x.outside.unwrap_or(fluidcraft_case::solid::SolidBc::Adiabatic)), None);
                }
                SolidShape::ThinWall { thickness, outside, .. } => {
                    me.num(ui, "thickness", "Wall thickness", *thickness, "mm", Dim::LENGTH);
                    me.condition(ui, "outside", "Outside", Some(*outside), None);
                }
            }
            let mut mats: Vec<(String, String, Option<String>)> = library().iter().map(|m| (m.name.to_string(), m.name.to_string(), None)).collect();
            if library_material(&x.material).is_none() {
                mats.push((x.material.clone(), format!("{} (your own)", x.material), None));
            }
            me.pick(ui, "material", "Material", &x.material, &mats);
            me.num(ui, "density", "Density", p.density, "kg/m³", Dim::DENSITY);
            me.num(ui, "specific_heat", "Specific heat c_p", p.specific_heat, "J/(kg·K)", Dim::SPECIFIC_HEAT);
            me.num(ui, "conductivity", "Thermal conductivity", p.conductivity, "W/(m·K)", Dim::CONDUCTIVITY);
            me.check(ui, "orthotropic", "Orthotropic conductivity", p.orthotropic.is_some(), None);
            if let Some(k) = p.orthotropic {
                me.vec3(ui, "orthotropic_k", "Conductivity along x, y, z", k, "W/(m·K)", Dim::CONDUCTIVITY);
            }
            crate::app::field(ui, "Values");
            crate::app::in_row(ui, |ui| match &x.properties.source {
                fluidcraft_case::Source::Auto { formula, .. } => {
                    ui.weak("Auto").on_hover_text(formula);
                }
                fluidcraft_case::Source::User => {
                    ui.colored_label(SET, "set by you");
                    if library_material(&x.material).is_some() && ui.small_button("Reset").on_hover_text("Take the library's values for this material again").clicked() {
                        me.change("material", json!(x.material));
                    }
                }
            });
            ui.end_row();
            text(ui, "Thermal diffusivity", format!("{} m²/s", show_in(p.diffusivity(), "m²/s")));
            let (cur, value, unit) = match x.heat_source {
                None => ("none", None, ""),
                Some(HeatSource::PerVolume { value }) => ("per_volume", Some(value), "W/m³"),
                Some(HeatSource::Total { value }) => ("total", Some(value), "W"),
            };
            let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
            me.pick(ui, "heat_source", "Heat source", cur, &[o("none", "None"), o("per_volume", "Per volume"), o("total", "Total")]);
            if let Some(v) = value {
                me.num(ui, "heat_source.value", if cur == "total" { "Heat made" } else { "Heat made per volume" }, v, unit, Dim::NONE);
            }
            let physics = s.regions.get(0).map_or(288.15, |r| heat_start(s, &r.name));
            let hint = format!("{} (the physics')", show_in(physics, shown_unit("°C", Dim::TEMPERATURE)));
            me.optional_num(ui, "initial_temperature", "Starting temperature", x.initial_temperature, "°C", Dim::TEMPERATURE, &hint, "Start at the physics' temperature");
            if matches!(x.shape, SolidShape::Part { .. }) {
                let hint = "Let FluidCraft choose: twice the fluid's cells on the part, four across it, and small enough for its fins";
                me.optional_num(ui, "cell_size", "Conduction cell size", x.cell_size, "mm", Dim::LENGTH, "automatic", hint);
            }
        });
        match &x.shape {
            SolidShape::Part { part } => {
                let surfaces: Vec<String> = s.parts.by_name(part).map(|q| q.surfaces.iter().map(|f| format!("{part}/{f}")).collect()).unwrap_or_default();
                if !surfaces.is_empty() {
                    ui.add_space(6.0);
                    ui.strong("Surfaces");
                    self.grid(ui, "solid surfaces", |me, ui| {
                        for f in &surfaces {
                            me.condition(ui, &format!("bc:{f}"), f, x.condition_of(f), Some("What touches it"));
                        }
                    });
                }
                let others: Vec<&str> = s.solids.iter().filter(|o| o.name != name && o.part_name().is_some()).map(|o| o.name.as_str()).collect();
                if !others.is_empty() {
                    ui.add_space(6.0);
                    ui.strong("Contact with other solids").on_hover_text("How heat crosses where this solid touches another. FluidCraft finds where they touch when the run starts; solids that do not touch pass each other no heat.");
                    self.grid(ui, "solid contacts", |me, ui| {
                        for o in others {
                            me.joint(ui, o, fluidcraft_case::solid::joint(s, name, o));
                        }
                    });
                }
            }
            SolidShape::ThinWall { surfaces, .. } => {
                let taken: Vec<(String, String)> = fluidcraft_case::solid::interface_surfaces(s).into_iter().filter(|(o, _)| o != name).map(|(o, f)| (f, format!("solid {o}"))).collect();
                self.surfaces(ui, surfaces, &taken);
            }
        }
    }

    /// A row with a line of text (a file, an address, a command).
    /// A text row whose text `check` accepts or refuses with a reason.
    fn text_row_checked(&mut self, ui: &mut egui::Ui, key: &str, label: &str, shown: &str, hint: &str, check: &dyn Fn(&str) -> Result<(), String>) {
        crate::app::field(ui, label);
        if let Some(t) = self.text_box(ui, key, label, shown, 170.0, hint, check) {
            self.change(key, json!(t));
        }
        ui.end_row();
    }

    fn text_row(&mut self, ui: &mut egui::Ui, key: &str, label: &str, shown: &str, hint: &str) {
        crate::app::field(ui, label);
        let check = |t: &str| if t.trim().is_empty() { Err("this cannot be empty".to_string()) } else { Ok(()) };
        if let Some(t) = self.text_box(ui, key, label, shown, 170.0, hint, &check) {
            self.change(key, json!(t));
        }
        ui.end_row();
    }

    /// The rows of a beam; `damping`: with its damping ratio (a modal model has its own).
    fn beam(&mut self, ui: &mut egui::Ui, b: &BeamSpec, damping: bool) {
        let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
        let supports = [o("cantilever", "Clamped root, free tip"), o("clamped_clamped", "Clamped at both ends"), o("pinned_pinned", "Pinned at both ends"), o("clamped_pinned", "Clamped root, pinned tip")];
        self.vec3(ui, "root", "Beam root", b.root, "m", Dim::LENGTH);
        self.vec3(ui, "tip", "Beam tip", b.tip, "m", Dim::LENGTH);
        self.vec3(ui, "normal", "Bending direction", b.normal, "", Dim::NONE);
        self.pick(ui, "support", "Supports", &word_of(serde_json::to_value(b.support).unwrap_or_default()), &supports);
        self.num(ui, "youngs_modulus", "Young's modulus", b.youngs_modulus, "Pa", Dim::PRESSURE);
        self.num(ui, "density", "Structure density", b.density, "kg/m³", Dim::DENSITY);
        self.num(ui, "area", "Cross-section area", b.area, "m²", Dim::AREA);
        self.num(ui, "second_moment.0", "Second moment of area", b.second_moment[0], "m⁴", Dim::SECOND_MOMENT);
        self.num(ui, "second_moment.1", "Second moment, sideways", b.second_moment[1], "m⁴", Dim::SECOND_MOMENT);
        self.num(ui, "elements", "Beam elements", b.elements as f64, "", Dim::NONE);
        if damping {
            self.num(ui, "damping_ratio", "Damping ratio", b.damping_ratio, "", Dim::NONE);
        }
    }

    fn fsi(&mut self, ui: &mut egui::Ui, name: &str) {
        let s = self.s;
        let Some(c) = s.fsi.by_name(name) else { return };
        let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
        let models: Vec<_> = crate::setuptree::FSI_MODELS.iter().map(|(v, l)| o(v, l)).collect();
        let model = word_of(serde_json::to_value(&c.structure).unwrap_or_default()["model"].clone());
        let unit_dim = |u: &str| parse_unit(u).map(|x| x.1).unwrap_or(Dim::NONE);
        ui.weak("The fluid's pressure and friction on the surfaces below load the structure; the surfaces, and the mesh around them, move with it.");
        ui.add_space(4.0);
        self.grid(ui, "fsi", |me, ui| {
            me.name(ui);
            me.pick(ui, "model", "Structure", &model, &models);
            match &c.structure {
                Structure::Beam(b) => me.beam(ui, b, true),
                Structure::Modal(m) => {
                    let from = if m.file.is_some() { "file" } else { "beam" };
                    me.pick(ui, "modes_from", "Modes from", from, &[o("beam", "a beam"), o("file", "a mode file")]);
                    if let Some(f) = &m.file {
                        me.text_row(ui, "file", "Mode file", &f.display().to_string(), "modes.json");
                    }
                    me.num(ui, "modes", "Modes kept", m.modes as f64, "", Dim::NONE);
                    me.num(ui, "damping_ratio", "Damping ratio", m.damping_ratio, "", Dim::NONE);
                    if let Some(b) = &m.beam {
                        me.beam(ui, b, false);
                    }
                }
                Structure::SpringMount(k) => {
                    me.num(ui, "mass", "Mass", k.mass, "kg", Dim::MASS);
                    crate::app::field(ui, "Free directions");
                    crate::app::in_row(ui, |ui| {
                        for (i, l) in ["X", "Y", "Z"].into_iter().enumerate() {
                            let mut on = k.free[i];
                            if ui.checkbox(&mut on, l).changed() {
                                me.change(&format!("free.{i}"), json!(on));
                            }
                        }
                    });
                    ui.end_row();
                    me.vec3(ui, "stiffness", "Spring stiffness", k.stiffness, "N/m", unit_dim("N/m"));
                    me.vec3(ui, "damping", "Spring damping", k.damping, "N·s/m", unit_dim("N·s/m"));
                }
                Structure::Solid(sd) => {
                    let n = |a: usize| sd.divisions[a] as f64;
                    me.vec3(ui, "corner", "Solid corner", sd.corner, "m", Dim::LENGTH);
                    me.vec3(ui, "size", "Solid size", sd.size, "m", Dim::LENGTH);
                    me.vec3(ui, "divisions", "Solid elements", [n(0), n(1), n(2)], "", Dim::NONE);
                    crate::app::field(ui, "Clamped sides");
                    crate::app::in_row(ui, |ui| {
                        for (side, l) in [("x_min", "x min"), ("x_max", "x max"), ("y_min", "y min"), ("y_max", "y max"), ("z_min", "z min"), ("z_max", "z max")] {
                            let mut on = serde_json::to_value(&sd.clamped).unwrap_or_default().as_array().is_some_and(|a| a.iter().any(|x| x.as_str() == Some(side)));
                            if ui.checkbox(&mut on, l).changed() {
                                me.change(&format!("clamped.{side}"), json!(on));
                            }
                        }
                    });
                    ui.end_row();
                    let ps = sd.plane_strain.map_or("none", |a| a.label());
                    me.pick(ui, "plane_strain", "Plane strain", ps, &[o("none", "No: a 3-D solid"), o("x", "Along x"), o("y", "Along y"), o("z", "Along z")]);
                    me.num(ui, "density", "Structure density", sd.density, "kg/m³", Dim::DENSITY);
                    me.num(ui, "youngs_modulus", "Young's modulus", sd.youngs_modulus, "Pa", Dim::PRESSURE);
                    me.num(ui, "poisson_ratio", "Poisson's ratio", sd.poisson_ratio, "", Dim::NONE);
                    me.pick(ui, "material", "Material law", &word_of(serde_json::to_value(sd.material).unwrap_or_default()), &[o("saint_venant_kirchhoff", "St. Venant–Kirchhoff"), o("neo_hookean", "Neo-Hookean (compressible)")]);
                    me.vec3(ui, "gravity", "Solid gravity", sd.gravity, "m/s²", Dim::ACCELERATION);
                    me.num(ui, "damping_ratio", "Damping ratio", sd.damping_ratio, "", Dim::NONE);
                    me.num(ui, "rho_inf", "Spectral radius", sd.rho_inf, "", Dim::NONE);
                    me.num(ui, "load_steps", "Load steps", sd.load_steps as f64, "", Dim::NONE);
                    me.num(ui, "newton_iterations", "Newton iterations", sd.newton_iterations as f64, "", Dim::NONE);
                    me.num(ui, "newton_tolerance", "Newton tolerance", sd.newton_tolerance, "", Dim::NONE);
                }
                Structure::External(e) => {
                    let ways = [o("listen", "It connects to FluidCraft"), o("connect", "FluidCraft connects to it"), o("process", "FluidCraft starts it")];
                    let t = word_of(serde_json::to_value(&e.transport).unwrap_or_default()["type"].clone());
                    me.pick(ui, "transport", "Connection", &t, &ways);
                    match &e.transport {
                        Transport::Listen { address } | Transport::Connect { address } => me.text_row(ui, "address", "Address", address, "127.0.0.1:50211"),
                        Transport::Process { command, .. } => me.text_row(ui, "command", "Start command", command, "the program to start"),
                    }
                    me.num(ui, "timeout", "Timeout", e.timeout, "s", Dim::TIME);
                }
            }
            if let Some(f) = c.structure.first_frequency() {
                text(ui, "Natural frequency", format!("{} Hz, in vacuum", show_in(f, "Hz")));
            }
            if let Some(r) = fluid_density(s).and_then(|rho| c.structure.added_mass_ratio(rho)) {
                text(ui, "Added mass", format!("about {} × the structure's own mass", show_in(r, "")));
            }
        });
        ui.add_space(6.0);
        ui.strong("Coupling");
        self.grid(ui, "fsi coupling", |me, ui| {
            let schemes = [o("implicit", "Implicit: iterate every step"), o("explicit", "Explicit: once per step")];
            me.pick(ui, "coupling", "Coupling scheme", &word_of(serde_json::to_value(c.coupling).unwrap_or_default()), &schemes);
            if c.coupling == CouplingScheme::Implicit {
                let ways = [o("iqn_ils", "IQN-ILS (quasi-Newton)"), o("aitken", "Aitken"), o("constant", "Constant relaxation")];
                me.pick(ui, "acceleration", "Coupling acceleration", &word_of(serde_json::to_value(c.acceleration).unwrap_or_default()), &ways);
                me.num(ui, "relaxation", "Relaxation factor", c.relaxation, "", Dim::NONE);
                me.num(ui, "tolerance", "Coupling tolerance", c.tolerance, "", Dim::NONE);
                me.num(ui, "max_iterations", "Coupling iterations", c.max_iterations as f64, "", Dim::NONE);
                if c.acceleration == Acceleration::IqnIls {
                    me.num(ui, "reuse_steps", "Reuse steps", c.reuse_steps as f64, "", Dim::NONE);
                }
            }
            me.num(ui, "flow_iterations", "Flow iterations", c.flow_iterations as f64, "", Dim::NONE);
            let maps = [o("rbf", "Radial basis functions"), o("nearest", "Nearest node")];
            me.pick(ui, "mapping", "Load mapping", &word_of(serde_json::to_value(c.mapping).unwrap_or_default()), &maps);
            crate::app::field(ui, "Morphing radius");
            crate::app::in_row(ui, |ui| {
                if let Some(v) = me.num_box(ui, "morphing_radius", "Morphing radius", c.morphing.radius, "m", Dim::LENGTH, 90.0, "automatic") {
                    me.change("morphing_radius", json!(v));
                }
                if c.morphing.radius.is_some() && ui.small_button("Auto").on_hover_text("Three times the size of the moving surfaces").clicked() {
                    me.change("morphing_radius", Value::Null);
                }
            });
            ui.end_row();
            match c.monitor_point {
                Some(p) => me.vec3(ui, "monitor_point", "Monitor point", p, "m", Dim::LENGTH),
                None => {
                    crate::app::field(ui, "Monitor point");
                    crate::app::in_row(ui, |ui| {
                        ui.weak("automatic");
                        if ui.small_button("Pick a point").on_hover_text("Record the structure's displacement at a point of your own").clicked() {
                            me.change("monitor_point", json!([0.0, 0.0, 0.0]));
                        }
                    });
                    ui.end_row();
                }
            }
        });
        let mut taken: Vec<(String, String)> = s.bodies.iter().flat_map(|b| b.surfaces.iter().map(|x| (x.clone(), b.name.clone()))).collect();
        taken.extend(s.fsi.iter().filter(|x| x.name != name).flat_map(|x| x.surfaces.iter().map(|y| (y.clone(), x.name.clone()))));
        self.surfaces(ui, &c.surfaces, &taken);
    }
}

/// The on/off row of the waves panel.
fn check_waves(p: &mut Panel<'_>, ui: &mut egui::Ui, c: &fluidcraft_case::setup::Continuum) {
    let why = matches!(c.initial, fluidcraft_case::setup::Initial::CalmWater { .. }).then_some(()).map_or(Some("waves need a calm-water start (a still water level)"), |_| None);
    p.check(ui, "waves", "Waves", c.waves.is_some(), if c.waves.is_none() { why } else { None });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setuptree::outline;

    /// The start of a lattice run is changed one thing at a time.
    #[test]
    fn one_thing_of_a_lattice_start_changes() {
        let init = fluidcraft::tunnel::InitOpts { disturbance: 0.02, ..Default::default() };
        let as_file = |key: &str, new: Value| lbm_init_edit(&init, key, new).map(|j| serde_json::from_value::<fluidcraft::tunnel::InitOpts>(j).unwrap());
        assert_eq!(as_file("disturbance", json!(0.05)).unwrap(), fluidcraft::tunnel::InitOpts { disturbance: 0.05, ..init.clone() });
        let coarse = as_file("precursor.coarsen", json!("4")).unwrap();
        assert_eq!((coarse.precursor.coarsen, coarse.disturbance), (4, 0.02));
        assert!(as_file("no.such.thing", json!(1.0)).is_none());
    }

    /// The region's domain rows: a length typed makes all six yours, the unit converts them with
    /// the part's size, the ground check moves the floor, and a lattice Boltzmann run shows its
    /// own tunnel while the domain is automatic.
    #[test]
    fn the_domain_rows_set_lengths_by_axis_in_either_unit() {
        let d = domain_edit(&Domain::automatic(), "x_max", &json!(8.0), None).unwrap();
        assert_eq!((d.sides(), d.automatic), ([2.0, 8.0, 2.0, 2.0, 2.0, 2.0], false));
        // in metres for a part 4 m long: the same box
        let m = domain_edit(&d, "unit", &json!("metres"), Some([4.0, 1.0, 2.0])).unwrap();
        assert_eq!((m.sides(), m.unit), ([8.0, 32.0, 8.0, 8.0, 8.0, 8.0], DomainUnit::Metres));
        assert!(domain_edit(&d, "unit", &json!("metres"), None).is_none(), "no part, nothing to convert with");
        // the ground at the part's lowest point, and off again
        let g = domain_edit(&m, "ground", &json!(true), None).unwrap();
        assert_eq!(g.z_min, 0.0);
        assert_eq!(domain_edit(&g, "ground", &json!(false), None).unwrap().z_min, 8.0);
        assert_eq!(domain_edit(&g, "automatic", &json!(true), None).unwrap(), Domain::automatic());
        // the ground of an automatic domain moves its floor only: it stays automatic, each solver's own
        // other sides (the lattice's tunnel shown in the panel does not become the finite-volume mesh's)
        let auto_ground = domain_edit(&Domain::automatic(), "ground", &json!(true), None).unwrap();
        assert_eq!((auto_ground.automatic, auto_ground.sides()), (true, [2.0, 6.0, 2.0, 2.0, 0.0, 2.0]));
        assert_eq!(domain_edit(&auto_ground, "ground", &json!(false), None).unwrap(), Domain::automatic());
        let c0 = Case::default();
        let lattice_shown = shown_domain(&c0, c0.setup.regions.get(0).unwrap(), Some([4.0, 1.0, 2.0]));
        assert_eq!(domain_edit(&lattice_shown, "ground", &json!(true), Some([4.0, 1.0, 2.0])).unwrap(), Domain::automatic_on_ground());
        assert!(domain_edit(&g, "upstream", &json!(1.0), None).is_none());
        // a lattice Boltzmann run's own tunnel, 2, 5 and 1.5 frontal sizes of 2 m, in part lengths
        // of 4 m; the finite-volume mesh's lengths are the domain's
        let mut c = Case::default();
        let shown = shown_domain(&c, c.setup.regions.get(0).unwrap(), Some([4.0, 1.0, 2.0]));
        assert_eq!((shown.sides(), shown.automatic), ([1.0, 2.5, 0.75, 0.75, 0.75, 0.75], true));
        c.solver.method = fluidcraft::case::SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst };
        assert_eq!(shown_domain(&c, c.setup.regions.get(0).unwrap(), Some([4.0, 1.0, 2.0])), Domain::automatic());
    }

    /// The rows of the mass-flow, volume-flow and total-pressure inlets and of an inlet's profile
    /// file write through boundary.set and boundary.profile.
    #[test]
    fn the_flow_rate_total_pressure_and_profile_rows_write_their_commands() {
        let mut session = fluidcraft_api::Session::default();
        let node = SetupNode::Boundary("Tunnel".into(), "Inlet".into());
        let kind = |session: &fluidcraft_api::Session| boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().kind.clone();
        let run = |session: &mut fluidcraft_api::Session, key: &str, v: Value| {
            let (id, p) = edit_for(&session.case.setup, &node, key, v).unwrap_or_else(|| panic!("{key}"));
            fluidcraft_api::execute(session, id, p).unwrap();
        };
        run(&mut session, "type", json!("mass_flow_inlet"));
        run(&mut session, "kind.mass_flow_rate", json!(0.75));
        assert_eq!(kind(&session), BoundaryKind::MassFlowInlet { mass_flow_rate: 0.75, direction: None });
        // along a direction: it starts along the way in through the inlet's side (+X on the tunnel's \u{2212}X side)
        run(&mut session, "kind.direction_on", json!(true));
        assert_eq!(kind(&session), BoundaryKind::MassFlowInlet { mass_flow_rate: 0.75, direction: Some([1.0, 0.0, 0.0]) });
        run(&mut session, "kind.direction", json!([0.0, 1.0, 0.0]));
        assert_eq!(kind(&session), BoundaryKind::MassFlowInlet { mass_flow_rate: 0.75, direction: Some([0.0, 1.0, 0.0]) });
        run(&mut session, "kind.direction_on", json!(false));
        assert_eq!(kind(&session), BoundaryKind::MassFlowInlet { mass_flow_rate: 0.75, direction: None });
        run(&mut session, "type", json!("volume_flow_inlet"));
        run(&mut session, "kind.volume_flow_rate", json!(0.002));
        assert_eq!(kind(&session), BoundaryKind::VolumeFlowInlet { volume_flow_rate: 0.002, direction: None });
        run(&mut session, "type", json!("total_pressure_inlet"));
        run(&mut session, "kind.total_pressure", json!(250.0));
        run(&mut session, "kind.temperature_on", json!(true));
        run(&mut session, "kind.temperature", json!(310.0));
        assert_eq!(kind(&session), BoundaryKind::TotalPressureInlet { total_pressure: 250.0, direction: None, temperature: Some(310.0) });
        run(&mut session, "kind.temperature_on", json!(false));
        assert_eq!(kind(&session), BoundaryKind::TotalPressureInlet { total_pressure: 250.0, direction: None, temperature: None });
        // the rows of another kind do not apply to a velocity inlet
        run(&mut session, "type", json!("inlet"));
        assert!(edit_for(&session.case.setup, &node, "kind.total_pressure", json!(1.0)).is_none());
        // a profile file, its lookup, and off again
        run(&mut session, "profile", json!("/tmp/profile.csv"));
        let p = boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().profile.clone().unwrap();
        assert_eq!(p.file, std::path::Path::new("/tmp/profile.csv"));
        run(&mut session, "profile.method", json!("nearest"));
        assert_eq!(boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().profile.as_ref().unwrap().method, fluidcraft_case::profile::ProfileMethod::Nearest);
        run(&mut session, "profile", Value::Null);
        assert!(boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().profile.is_none());
        // a case table's columns: the panel's choice is boundary.profile with a table
        let b = boundary(&session.case.setup, "Tunnel", "Inlet").unwrap();
        let choice = json!({"name": "Faces", "x": "X", "y": "Y", "z": "Z", "value": ["U", "V", "W"]});
        let (id, params) = profile_edit(b, "Tunnel", "profile.table", &choice).expect("a table choice is a command");
        assert_eq!(id, "boundary.profile");
        assert_eq!(params["profile"]["table"], choice);
    }

    /// An inlet's velocity given as its speed and direction, its components or normal to the
    /// boundary: each row writes the inlet's speed and direction through boundary.set, the
    /// angles write the direction, and from normal the direction is the one it came in along.
    #[test]
    fn an_inlet_takes_its_velocity_as_it_is_given() {
        let mut session = fluidcraft_api::Session::default();
        let node = SetupNode::Boundary("Tunnel".into(), "Inlet".into());
        let set = |session: &mut fluidcraft_api::Session, key: &str, v: Value| {
            let (id, p) = edit_for(&session.case.setup, &node, key, v).unwrap();
            fluidcraft_api::execute(session, id, p).unwrap();
            match boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().kind {
                BoundaryKind::Inlet { speed, direction, given } => (speed, direction, given),
                _ => unreachable!(),
            }
        };
        let speed = session.case.tunnel.speed;
        // its components: the speed and the direction follow
        let (s, d, g) = set(&mut session, "kind.given", json!("components"));
        assert_eq!((s, d, g), (speed, [1.0, 0.0, 0.0], InletGiven::Components));
        let (s, d, _) = set(&mut session, "kind.velocity", json!([3.0, 4.0, 0.0]));
        assert!((s - 5.0).abs() < 1e-12 && (d[0] - 0.6).abs() < 1e-12 && (d[1] - 0.8).abs() < 1e-12, "{s} {d:?}");
        // the angles write the direction: 10° of attack, 5° of yaw
        set(&mut session, "kind.given", json!("speed_and_direction"));
        let (_, d, _) = set(&mut session, "kind.angles", json!([10f64.to_radians(), 5f64.to_radians()]));
        let (a, b) = fluidcraft_case::setup::angles_of(d).unwrap();
        assert!((a.to_degrees() - 10.0).abs() < 1e-9 && (b.to_degrees() - 5.0).abs() < 1e-9 && d[2] > 0.0 && d[1] > 0.0, "{d:?}");
        // an axis button
        let (_, d, _) = set(&mut session, "kind.direction", json!([0.0, -1.0, 0.0]));
        assert_eq!(d, [0.0, -1.0, 0.0]);
        // normal to the boundary, and back: the direction is the −X side's normal, +X
        let (_, _, g) = set(&mut session, "kind.given", json!("normal"));
        assert_eq!(g, InletGiven::Normal);
        assert_eq!(session.case.tunnel_faces().velocity[0][0], [session.case.tunnel.speed, 0.0, 0.0]);
        let (_, d, g) = set(&mut session, "kind.given", json!("speed_and_direction"));
        assert_eq!((d, g), ([1.0, 0.0, 0.0], InletGiven::SpeedAndDirection));
        // undone, it is normal to the boundary again
        fluidcraft_api::execute(&mut session, "case.undo", json!({})).unwrap();
        assert!(matches!(boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().kind, BoundaryKind::Inlet { given: InletGiven::Normal, .. }));
        assert!(inlet_edit(boundary(&session.case.setup, "Tunnel", "Outlet").unwrap(), "speed", &json!(1.0)).is_none());
    }

    /// A domain side in part lengths also takes a length, in part lengths of the parts loaded; a
    /// side below 0 is refused in words. An inlet's angles take any unit of an angle.
    #[test]
    fn domain_sides_and_inlet_angles_take_units() {
        let mut session = fluidcraft_api::Session::default();
        let c = session.case.clone();
        let region = SetupNode::Region("Tunnel".into());
        // parts 4 m long: 8 m towards +X is 2 part lengths
        let loaded = Some((Path::new("part.stl"), [4.0, 1.0, 2.0], 1));
        let asked = typed_into_with(&c, loaded, &region, "domain.x_max", "8 m");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        let d: Domain = match &asked.commands[..] {
            [Command::Exec(id, p)] if id == "region.set" => serde_json::from_value(p["domain"].clone()).unwrap(),
            _ => panic!("one region.set: {:?}", asked.commands.len()),
        };
        assert_eq!((d.x_max, d.unit, d.automatic), (2.0, DomainUnit::PartLengths, false));
        for text in ["-1 m", "-1"] {
            let asked = typed_into_with(&c, loaded, &region, "domain.x_max", text);
            assert!(asked.commands.is_empty(), "{text}");
            assert_eq!(asked.errors, vec!["+X: it must be 0 or more".to_string()], "{text}");
        }
        // before the parts are loaded, a side in part lengths takes a number of them
        let asked = typed_into(&c, &region, "domain.x_max", "8 m");
        assert!(asked.commands.is_empty());
        assert_eq!(asked.errors, vec!["+X: a length was typed, a plain number is expected".to_string()]);
        // 0.1 rad of attack
        let inlet = SetupNode::Boundary("Tunnel".into(), "Inlet".into());
        let asked = typed_into(&c, &inlet, "kind.angles.0", "0.1 rad");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        for cmd in asked.commands {
            if let Command::Exec(id, p) = cmd {
                fluidcraft_api::execute(&mut session, &id, p).unwrap();
            }
        }
        let BoundaryKind::Inlet { direction, .. } = boundary(&session.case.setup, "Tunnel", "Inlet").unwrap().kind else { panic!("an inlet") };
        let (a, b) = fluidcraft_case::setup::angles_of(direction).unwrap();
        assert!((a - 0.1).abs() < 1e-12 && b.abs() < 1e-12, "{direction:?}");
    }

    fn lifeboat() -> Case {
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(json!({"template": "free_fall_lifeboat", "hull": "hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0})).unwrap();
        Case::from_template(&t)
    }

    /// Every setting the panels offer, with a value to set it to.
    fn settings(s: &Setup, n: &SetupNode) -> Vec<(&'static str, Value)> {
        match n {
            SetupNode::Part(_) | SetupNode::Damping(..) => vec![],
            SetupNode::Material(name) => {
                // Sutherland's law: switch it on, or change it where the material has it
                let sutherland = if s.material(name).is_some_and(|m| m.sutherland.is_some()) { ("sutherland.constant", json!(120.0)) } else { ("sutherland", json!(true)) };
                vec![("density", json!(1030.0)), ("viscosity", json!(1.2e-3)), ("thermal.conductivity", json!(0.03)), sutherland, ("vapour_pressure", json!(3000.0))]
            }
            SetupNode::Physics(_) => vec![
                ("compressible_gas", json!(true)),
                ("turbulence", json!("laminar")),
                ("gravity_vector", json!([0.0, 0.0, -9.81])),
                ("level", json!(0.5)),
                ("liquid", json!("Water")),
            ],
            SetupNode::Model(pn, m) => match m {
                Model::Phases => vec![("compressible_gas", json!(false)), ("surface_tension", json!(true)), ("surface_tension", json!(false)), ("full_viscous_stress", json!(true))],
                Model::Time => vec![("turbulence", json!("les")), ("scale_resolving.statistics", json!("on")), ("scale_resolving.statistics_start", json!(2.0))],
                Model::Turbulence => vec![
                    ("turbulence", json!("k_omega_sst")),
                    ("wall_treatment", json!("wall_functions")),
                    ("scale_resolving.subgrid", json!("smagorinsky")),
                    ("scale_resolving.constant", json!(0.12)),
                    ("scale_resolving.des", json!("iddes")),
                    ("scale_resolving.des_base", json!("spalart_allmaras")),
                    ("scale_resolving.synthetic_inflow", json!(true)),
                    ("curvature_correction", json!(true)),
                    ("curvature_correction.scale", json!(0.8)),
                    ("qcr", json!(true)),
                    ("qcr.variant", json!("qcr2013")),
                    ("kato_launder", json!(true)),
                ],
                Model::Gravity => vec![("gravity_vector", json!([0.0, 0.0, -9.80665]))],
                Model::Initial => vec![
                    ("level", json!(0.0)),
                    ("initial_pressure", json!(100.0)),
                    ("initial_turbulence", json!("given")),
                    ("initial_turbulence.intensity", json!(0.05)),
                    ("initial_turbulence", json!("inlet")),
                ],
                Model::Waves => vec![("waves", json!(true))],
                Model::Heat => vec![("energy", json!(true)), ("scalar.add", Value::Null)],
                Model::Particles => vec![("particles", json!(true))],
                Model::Cavitation => vec![
                    ("cavitation", json!(true)),
                    ("cavitation.model", json!("zwart")),
                    ("cavitation.bubble_radius", json!(2e-6)),
                    ("cavitation.reference_pressure", json!(2e5)),
                    ("cavitation", json!(false)),
                ],
                Model::Multiphase => vec![
                    ("multiphase", json!(true)),
                    ("multiphase.fluid.add", Value::Null),
                    ("multiphase.start.add", Value::Null),
                    ("multiphase.start.0.to", json!(40.0)),
                    ("multiphase.start.1.type", json!("box")),
                    ("multiphase.start.1.max", json!([1.0, 1.0, 50.0])),
                    ("multiphase.fluid.1", json!("Sea water")),
                    ("multiphase.fluid.1.remove", Value::Null),
                    ("multiphase", json!(false)),
                ],
                Model::Gases => vec![("species", json!(true)), ("species.add", json!("co2"))],
                // reactions burn in a gas: only on the one-fluid physics
                Model::Reactions if s.physics.by_name(pn).is_some_and(|c| c.free_surface()) => vec![],
                Model::Reactions => vec![("reactions", json!(true)), ("reactions.rate", json!("finite_rate")), ("reactions.ignition.add", Value::Null)],
                // a free surface takes no fires: only on the one-fluid physics
                Model::Fires if s.physics.by_name(pn).is_some_and(|c| c.free_surface()) => vec![],
                Model::Fires => vec![("fire.add", Value::Null), ("fire.Fire.hrr.peak", json!(5e5)), ("fire.Fire.remove", Value::Null)],
                Model::Ventilation => vec![
                    ("ventilation", json!(true)),
                    ("comfort", json!(true)),
                    ("comfort.activity", json!("standing_light")),
                    ("comfort.clothing", json!(0.5)),
                    ("comfort.radiant", json!("fixed")),
                    ("comfort.radiant.value", json!(300.0)),
                    ("occupied_zone", json!("room")),
                    ("occupied_zone.height", json!(1.1)),
                    ("ventilation.relative_humidity", json!(0.4)),
                    ("ventilation", json!(false)),
                ],
                Model::Broadband => vec![
                    ("broadband_noise", json!(true)),
                    ("broadband_noise.compressibility_correction", json!(true)),
                    ("broadband_noise.wall_pressure_ratio", json!(3.0)),
                    ("broadband_noise.sound_speed", json!(343.0)),
                    ("broadband_noise.sound_speed", Value::Null),
                    ("broadband_noise", json!(false)),
                ],
                Model::Solar => vec![
                    ("solar", json!(true)),
                    ("solar.city", json!("Oslo")),
                    ("solar.date", json!("2026-06-21")),
                    ("solar.time", json!("15:30")),
                    ("solar.tau_b", json!(0.4)),
                    ("solar.irradiance", json!("fixed")),
                    ("solar.direct_normal", json!(700.0)),
                    ("solar.sun", json!("direction")),
                    ("solar.north", json!([0.0, 1.0, 0.2])),
                    ("solar.shading", json!(false)),
                    ("solar", json!(false)),
                ],
                // a free surface has no dispersed phase (its own test covers one fluid)
                Model::Mixture if s.physics.iter().any(|c| c.free_surface()) => vec![],
                Model::Mixture => vec![("mixture", json!(true)), ("mixture.diameter", json!(0.002))],
                // the Eulerian model's own test covers it (it takes one fluid, in time)
                Model::Eulerian => vec![],
                // a free surface takes no liquid film
                Model::Film if s.physics.by_name(pn).is_some_and(|c| c.free_surface()) => vec![],
                Model::Film => vec![("film", json!(true)), ("film.viscosity", json!(2e-3)), ("film.courant", json!(0.3))],
            },
            // a sea's domain follows its sea mesh plan, which its panel shows instead
            SetupNode::Region(r) if s.regions.by_name(r).is_some_and(|r| r.sea_mesh.is_some()) => vec![
                ("domain.x_min", json!(3.5)),
                ("initial", json!("from_inlets")),
                ("initial", json!("field")),
                ("field.2", json!("1 m/s * z / 1 m")),
                ("initial", json!("physics")),
            ],
            SetupNode::Region(_) => vec![("domain.x_min", json!(3.5)), ("domain.ground", json!(true)), ("domain.automatic", json!(true)), ("initial", json!("uniform")), ("velocity", json!([2.0, 0.0, 0.0]))],
            SetupNode::Boundary(r, b) => {
                let bd = boundary(s, r, b).unwrap();
                let t = boundary_type(bd).key;
                let mut v = vec![("surfaces", if bd.surfaces.is_empty() { json!(["domain/z+"]) } else { json!([]) })];
                if bd.damping.is_none() {
                    v.push(("damping", json!(true)));
                }
                match t {
                    "calm_sea" => v.extend([("kind.level", json!(0.2)), ("kind.pressure", json!(10.0))]),
                    "outlet" => v.push(("kind.pressure", json!(5.0))),
                    "inlet" if bd.wind.is_some() => {
                        v.extend([("kind.speed", json!(2.0)), ("wind.roughness_length", json!(0.03)), ("wind.gusts", json!(true)), ("wind.gusts.intensity", json!(0.2))]);
                        v.extend([("wind.gusts.length", json!(60.0)), ("wind.gusts.length", Value::Null), ("wind.gusts", json!(false)), ("wind", json!(false))]);
                    }
                    "inlet" => v.extend([("kind.speed", json!(2.0)), ("wind", json!(true)), ("water_level", json!(0.5))]),
                    "wall" => v.extend([("contact_angle", json!(1.0)), ("solar.transmissivity", json!(0.7)), ("solar.absorptivity", json!(0.1)), ("solar.black", Value::Null), ("type", json!("slip_wall"))]),
                    "slip_wall" => v.extend([("contact_angle", json!(1.0)), ("type", json!("wall"))]),
                    _ => {}
                }
                v
            }
            SetupNode::SeaMesh(_) => vec![("hull_length", json!(9.0)), ("drop_height", json!(30.0)), ("waves", json!(true)), ("level", json!("draft"))],
            SetupNode::Body(_) => {
                vec![("mass", json!(15000.0)), ("cg", json!([4.1, 0.0, 1.2])), ("inertia", json!([3e4, 1e5, 1e5])), ("dof.1", json!(false)), ("surfaces", json!([]))]
            }
            SetupNode::Launch(_) => vec![("ramp_angle", json!(0.6)), ("ramp_end_height", json!(30.0)), ("slide_length", json!(5.5))],
            SetupNode::Mooring(_) => vec![("0.length", json!(120.0))],
            SetupNode::Panels(_) => vec![("surfaces", json!([]))],
            SetupNode::Frame(f) if f == "Earth" => vec![("origin", json!([1.0, 0.0, 0.0])), ("kind", json!("cylindrical"))],
            SetupNode::Frame(_) => vec![("body", json!("")), ("x", json!([0.0, 1.0, 0.0]))],
            SetupNode::Zone(..) => vec![("shape.radius", json!(0.7)), ("model.thrust", json!(20.0)), ("shape.type", json!("box"))],
            SetupNode::Periodic(..) => vec![("drive", json!("bulk_velocity")), ("drive.value", json!(2.0))],
            SetupNode::Interface(..) => vec![("side_a", json!([]))],
            SetupNode::Solid(n) => match &s.solids.by_name(n).unwrap().shape {
                fluidcraft_case::solid::SolidShape::Part { .. } => vec![
                    ("material", json!("Copper")),
                    ("conductivity", json!(300.0)),
                    ("orthotropic", json!(true)),
                    ("orthotropic_k", json!([300.0, 300.0, 30.0])),
                    ("heat_source", json!("total")),
                    ("heat_source.value", json!(5.0)),
                    ("initial_temperature", json!(320.0)),
                    ("cell_size", json!(0.004)),
                    ("bc:Ball/surface", json!("convection")),
                    ("bc.coefficient:Ball/surface", json!(25.0)),
                ],
                fluidcraft_case::solid::SolidShape::ThinWall { .. } => vec![
                    ("thickness", json!(0.003)),
                    ("outside", json!("convection")),
                    ("outside.coefficient", json!(30.0)),
                    ("outside.ambient", json!(300.0)),
                    ("surfaces", json!(["Ball/surface"])),
                ],
            },
            SetupNode::Fsi(x) => {
                let c = s.fsi.by_name(x).unwrap();
                let surfaces = if c.surfaces.is_empty() { json!(["domain/z+"]) } else { json!([]) };
                let mut v = vec![
                    ("surfaces", surfaces),
                    ("acceleration", json!("aitken")),
                    ("relaxation", json!(0.3)),
                    ("tolerance", json!(1e-3)),
                    ("max_iterations", json!(12.0)),
                    ("flow_iterations", json!(5.0)),
                    ("reuse_steps", json!(4.0)),
                    ("mapping", json!("nearest")),
                    ("morphing_radius", json!(2.0)),
                    ("monitor_point", json!([0.5, 0.0, 0.0])),
                    ("coupling", json!("explicit")),
                ];
                v.extend(match &c.structure {
                    Structure::Beam(_) => vec![
                        ("root", json!([0.0, 0.0, 1.0])),
                        ("tip", json!([2.0, 0.0, 0.0])),
                        ("normal", json!([0.0, 0.0, 1.0])),
                        ("support", json!("pinned_pinned")),
                        ("youngs_modulus", json!(7e10)),
                        ("density", json!(2700.0)),
                        ("area", json!(2e-3)),
                        ("second_moment.0", json!(1e-8)),
                        ("second_moment.1", json!(1e-6)),
                        ("elements", json!(10.0)),
                        ("damping_ratio", json!(0.01)),
                    ],
                    Structure::Modal(_) => vec![("modes", json!(4.0)), ("damping_ratio", json!(0.02)), ("density", json!(2700.0)), ("modes_from", json!("file")), ("file", json!("other.json"))],
                    Structure::SpringMount(_) => vec![("mass", json!(2.0)), ("free.0", json!(true)), ("stiffness", json!([50.0, 100.0, 0.0])), ("damping", json!([0.0, 0.5, 0.0]))],
                    Structure::Solid(_) => vec![
                        ("corner", json!([0.1, 0.0, 0.0])),
                        ("size", json!([0.5, 0.03, 0.04])),
                        ("divisions", json!([12.0, 3.0, 1.0])),
                        ("clamped.y_min", json!(true)),
                        ("clamped.x_min", json!(false)),
                        ("plane_strain", json!("z")),
                        ("density", json!(1100.0)),
                        ("youngs_modulus", json!(3e6)),
                        ("poisson_ratio", json!(0.3)),
                        ("material", json!("neo_hookean")),
                        ("gravity", json!([0.0, -9.81, 0.0])),
                        ("damping_ratio", json!(0.02)),
                        ("rho_inf", json!(0.9)),
                        ("load_steps", json!(5.0)),
                        ("newton_iterations", json!(30.0)),
                        ("newton_tolerance", json!(1e-8)),
                    ],
                    Structure::External(_) => vec![("timeout", json!(60.0)), ("address", json!("127.0.0.1:6000")), ("transport", json!("process")), ("command", json!("fieldcraft-fsi"))],
                });
                v
            }
            SetupNode::Injector(_) => vec![("density", json!(1000.0)), ("parcels", json!(50.0)), ("shape.type", json!("cone"))],
            SetupNode::Acoustics => vec![("method", json!("curle")), ("max_frequency", json!(800.0)), ("start", json!(0.05)), ("blocks", json!(4.0)), ("skip", json!(0.01))],
            SetupNode::AcousticSource(_) => vec![("type", json!("sphere")), ("radius", json!(1.5)), ("center", json!([0.5, 0.0, 0.0])), ("type", json!("walls"))],
            SetupNode::Receiver(_) => vec![("type", json!("arc")), ("radius", json!(20.0)), ("count", json!(12.0)), ("from_deg", json!(0.5)), ("type", json!("point"))],
        }
    }

    /// The text egui painted (it paints a warning when two widgets share an id).
    pub(super) fn painted_text(shapes: &[egui::epaint::ClippedShape]) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let mut out = vec![];
        shapes.iter().for_each(|c| walk(&c.shape, &mut out));
        out
    }

    #[test]
    fn every_panel_draws_each_value_once_without_clashing_widgets() {
        let c = lifeboat();
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        let nodes: Vec<SetupNode> = outline(&c.setup).into_iter().map(|(n, _)| n).collect();
        assert!(nodes.len() > 15, "{}", nodes.len());
        for n in &nodes {
            // two passes: the first lays out, the second draws with the sizes it found
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &c, None, n)));
                let text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
    }

    /// Every text of every panel of `c` ends in sight in the browser as it is when Studio starts.
    /// (A long label left no room for the value beside it, and the value was cut off at the edge.)
    pub(super) fn nothing_is_cut_off(c: &Case) {
        let cut: Vec<String> =
            outline(&c.setup).iter().flat_map(|(n, _)| crate::app::past_the_edge(|ui| drop(show(ui, c, None, n))).into_iter().map(|t| format!("{}: {t}", n.path()))).collect();
        assert!(cut.is_empty(), "{} things are cut off in a narrow panel:\n{}", cut.len(), cut.join("\n"));
    }

    #[test]
    fn a_narrow_panel_shows_the_whole_of_every_value() {
        nothing_is_cut_off(&lifeboat());
        nothing_is_cut_off(&with_fsi().0.case);
        nothing_is_cut_off(&conducting_ball().case);
        // a wind tunnel with walls around it and a zone of each kind
        let mut tunnel = fluidcraft_api::Session::default();
        let (air, region) = (tunnel.case.setup.physics.0[0].name.clone(), tunnel.case.setup.regions.0[0].name.clone());
        let mut run = |id: &str, p: Value| fluidcraft_api::execute(&mut tunnel, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        run("physics.set", json!({"name": air, "turbulence": "k_omega_sst"}));
        run("boundary.type", json!({"region": region, "name": "Tunnel sides", "type": "wall"}));
        for (_, z) in crate::setuptree::new_zones([0.0; 3], 1.0) {
            run("zone.add", json!({"region": region, "zone": z}));
        }
        // the wind from the columns of a table, and cells of a size of its own in each zone
        let csv = std::env::temp_dir().join(format!("fluidcraft_narrow_panel_{}.csv", std::process::id()));
        std::fs::write(&csv, "X [m],Y [m],Z [m],Ux [m/s],Uy [m/s],Uz [m/s]\n0,0,0,1,0,0\n0,1,0,2,0,0\n").unwrap();
        run("table.import", json!({"path": csv, "name": "Measured wind"}));
        run(
            "boundary.profile",
            json!({"region": region, "name": "Inlet", "profile": {"table": {"name": "Measured wind", "x": "X", "y": "Y", "z": "Z", "value": ["Ux", "Uy", "Uz"]}}}),
        );
        let _ = std::fs::remove_file(csv);
        nothing_is_cut_off(&tunnel.case);
        let zones: Vec<String> = tunnel.case.setup.regions.0[0].zones.iter().map(|z| z.name.clone()).collect();
        for z in zones {
            let (id, p) = zones::zone_edit(&tunnel.case.setup, &region, &z, "refine", json!({"size": 0.0125})).unwrap();
            fluidcraft_api::execute(&mut tunnel, id, p).unwrap_or_else(|e| panic!("{z}: {}", e.message));
        }
        nothing_is_cut_off(&tunnel.case);
        // the speed as a function instead: a long formula
        let formula = "value * (1 + 0.5 * sin(2 * pi * 1 Hz * t)) * (1 - (2 * radius / width)^2)";
        for (id, p) in [
            ("boundary.profile", json!({"region": region, "name": "Inlet", "profile": null})),
            ("boundary.function", json!({"region": region, "name": "Inlet", "field": "speed", "expression": formula})),
        ] {
            fluidcraft_api::execute(&mut tunnel, id, p).unwrap_or_else(|e| panic!("{id}: {}", e.message));
        }
        nothing_is_cut_off(&tunnel.case);
    }

    #[test]
    fn the_more_fluids_panel_draws_its_fluids_and_starts() {
        use fluidcraft_case::setup::{Multiphase, PhaseStart, SetupEdit, StartRegion};
        let mut c = lifeboat();
        let mut mp = Multiphase::layer("Oil", 0.0, 0.3);
        mp.fluids.push("Oil 2".into());
        mp.start.push(PhaseStart { material: "Oil 2".into(), region: StartRegion::Box { min: [0.0; 3], max: [1.0; 3] } });
        c.setup.apply(SetupEdit::SetMultiphase { physics: "Water and air".into(), multiphase: Some(mp), liquid: None, gas: None }).unwrap();
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        for n in [SetupNode::Model("Water and air".into(), Model::Multiphase), SetupNode::Physics("Water and air".into())] {
            for pass in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &c, None, &n)));
                let text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
                if pass == 1 {
                    for want in ["More fluids", "Fluid in between 2", "Start layer", "Start box", "Lower corner", "Add a fluid", "Add a start"] {
                        assert!(text.iter().any(|t| t.contains(want)), "{}: no \"{want}\" in {text:?}", n.path());
                    }
                }
            }
        }
    }

    #[test]
    fn surface_tension_shows_with_the_free_surface_and_the_contact_angle_on_walls() {
        use fluidcraft_case::setup::SetupEdit;
        let mut c = lifeboat();
        c.setup.apply(SetupEdit::SetSurfaceTension { physics: "Water and air".into(), surface_tension: Some(Default::default()) }).unwrap();
        c.setup.apply(SetupEdit::SetContactAngle { region: "Sea".into(), name: "Hull".into(), angle: Some(60.0) }).unwrap();
        c.setup.refresh_auto();
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        // the sea's water under air: about 2.7 mm of capillary length
        let phases = ["Surface tension", "Surface tension coefficient", "Capillary length", "2.7"];
        let nodes = [
            (SetupNode::Model("Water and air".into(), Model::Phases), &phases[..]),
            (SetupNode::Physics("Water and air".into()), &phases[..]),
            (SetupNode::Boundary("Sea".into(), "Hull".into()), &["Contact angle", "60", "90°"][..]),
            (SetupNode::Boundary("Sea".into(), "Sea floor".into()), &["Contact angle"][..]),
        ];
        for (n, wants) in nodes {
            for pass in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &c, None, &n)));
                let text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
                if pass == 1 {
                    for want in wants {
                        assert!(text.iter().any(|t| t.contains(want)), "{}: no \"{want}\" in {text:?}", n.path());
                    }
                }
            }
        }
        // the angle typed in degrees reaches the case in degrees; the button takes it back to 90°
        let (id, p) = edit_for(&c.setup, &SetupNode::Boundary("Sea".into(), "Hull".into()), "contact_angle", json!(30f64.to_radians())).unwrap();
        assert_eq!((id, p["angle"].as_f64()), ("boundary.contact_angle", Some(30.0)));
        let (_, p) = edit_for(&c.setup, &SetupNode::Boundary("Sea".into(), "Hull".into()), "contact_angle", Value::Null).unwrap();
        assert!(p["angle"].is_null());
    }

    /// A velocity inlet of a free surface shows how high the water stands in it; one of a single fluid does not, unless it was given.
    #[test]
    fn the_inlet_of_a_free_surface_has_a_water_level() {
        use fluidcraft_case::setup::{Phases, SetupEdit};
        let mut c = Case::default();
        let inlet = SetupNode::Boundary("Tunnel".into(), "Inlet".into());
        let rows = |c: &Case| {
            let ctx = egui::Context::default();
            let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
            let mut text = vec![];
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, c, None, &inlet)));
                text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(asked.is_some_and(|a| a.commands.is_empty() && a.errors.is_empty()), "drawing asked for something");
            }
            text
        };
        let has = |c: &Case, what: &str| rows(c).iter().any(|t| t.contains(what));
        assert!(!has(&c, "Inlet water level"));
        c.setup.physics.0[0].phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        assert!(has(&c, "Inlet water level") && has(&c, "whole inlet") && !has(&c, "Whole inlet"));
        c.setup.apply(SetupEdit::SetWaterLevel { region: "Tunnel".into(), name: "Inlet".into(), level: Some(0.25) }).unwrap();
        assert!(has(&c, "0.25") && has(&c, "Whole inlet"));
        let (id, p) = edit_for(&c.setup, &inlet, "water_level", Value::Null).unwrap();
        assert!(id == "boundary.water_level" && p["level"].is_null(), "{id} {p}");
    }

    #[test]
    fn a_typed_value_is_handed_over_when_a_click_elsewhere_takes_its_focus() {
        let c = lifeboat();
        let n = SetupNode::Body("Lifeboat".into());
        let mass = egui::Id::unique(("setup props", n.path(), "mass"));
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 1200.0));
        let frame = |events: Vec<egui::Event>| {
            let mut asked = None;
            let out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| asked = Some(show(ui, &c, None, &n)));
            out.drop_without_applying_deltas();
            asked.unwrap()
        };
        frame(vec![]);
        // the mass box has the keyboard, with "15 t" typed in it
        ctx.memory_mut(|m| m.request_focus(mass));
        frame(vec![]);
        ctx.data_mut(|d| d.insert_temp(mass, "15 t".to_string()));
        assert!(frame(vec![]).commands.is_empty(), "nothing is handed over while typing");
        // a click far from the box, as on a node of the tree
        let at = egui::pos2(300.0, 1150.0);
        let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        let asked = frame(vec![egui::Event::PointerMoved(at), button(true), button(false)]);
        let (id, p) = asked
            .commands
            .iter()
            .find_map(|c| match c {
                Command::Exec(id, p) => Some((id.clone(), p.clone())),
                _ => None,
            })
            .expect("the typed mass is handed over");
        assert_eq!(id, "body.set");
        assert_eq!(p["body"]["mass"], 15000.0);
    }

    /// The text typed into a box of the panel of `n` once it loses the keyboard (as on a click
    /// elsewhere): what the panel asks for then.
    fn typed_into(c: &Case, n: &SetupNode, key: &str, text: &str) -> Asked {
        typed_into_with(c, None, n, key, text)
    }

    /// [`typed_into`] with the parts loaded.
    fn typed_into_with(c: &Case, loaded: Option<Loaded>, n: &SetupNode, key: &str, text: &str) -> Asked {
        let id = egui::Id::unique(("setup props", n.path(), key));
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 1200.0));
        let frame = || {
            let mut asked = None;
            let out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| asked = Some(show(ui, c, loaded, n)));
            out.drop_without_applying_deltas();
            asked.unwrap()
        };
        frame();
        ctx.memory_mut(|m| m.request_focus(id));
        frame();
        ctx.data_mut(|d| d.insert_temp(id, text.to_string()));
        assert!(frame().commands.is_empty(), "nothing is handed over while typing");
        ctx.memory_mut(|m| m.surrender_focus(id));
        frame()
    }

    /// What the panel of node `n` says.
    fn panel_text(c: &Case, n: &SetupNode) -> Vec<String> {
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 1200.0));
        let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| drop(show(ui, c, None, n)));
        let text = painted_text(&std::mem::take(&mut out.shapes));
        out.drop_without_applying_deltas();
        text
    }

    /// The flow round a wing section has one angle, in the plane of its mesh, and the number typed for it turns the flow
    /// of the case. (Until 2026-12-25 the inlet had the two angles of a flow in space, and the first of them tilted the
    /// flow out of that plane.)
    #[test]
    fn a_wing_section_has_one_angle_of_attack() {
        let mut s = fluidcraft_api::Session::default();
        fluidcraft_api::execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 40, "radius_chords": 10})).unwrap();
        let inlet = s.case.tunnel_inlet().map(|(r, b)| SetupNode::Boundary(r.to_string(), b.to_string())).unwrap();
        let text = panel_text(&s.case, &inlet);
        let says = |t: &str| text.iter().filter(|x| *x == t).count();
        assert_eq!((says("Angle of attack"), says("about Z, from +X towards +Y"), says("Yaw angle"), says("+Y"), says("+Z")), (1, 1, 0, 1, 0), "{text:?}");
        nothing_is_cut_off(&s.case);
        let asked = typed_into(&s.case, &inlet, "angle_of_attack", "-4.5");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        let [Command::Exec(id, p)] = &asked.commands[..] else { panic!("one command, got {}", asked.commands.len()) };
        assert_eq!((id.as_str(), p), ("case.set", &json!({"angle_of_attack": -4.5})));
        fluidcraft_api::execute(&mut s, id, p.clone()).unwrap();
        assert_eq!(s.case.angle_of_attack(), Some(-4.5));
        nothing_is_cut_off(&s.case);
        // in a wind tunnel the flow has both
        let tunnel = fluidcraft_api::Session::default();
        let inlet = tunnel.case.tunnel_inlet().map(|(r, b)| SetupNode::Boundary(r.to_string(), b.to_string())).unwrap();
        let text = panel_text(&tunnel.case, &inlet);
        assert!(["Angle of attack", "Yaw angle", "+Z"].iter().all(|t| text.iter().any(|x| x == t)), "{text:?}");
    }

    /// `n` pipes beside each other, each with a bore of 100 × 100 mm and 1 m long, with water inside them at 2 m/s, and the
    /// folder their file is in.
    fn pipes_inside(tag: &str, n: usize) -> (fluidcraft_api::Session, std::path::PathBuf) {
        let dir = std::env::temp_dir().join(format!("fluidcraft-panel-of-{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (o, b) = (0.06, 0.05);
        let side = |[p, q, r, s]: [[f64; 3]; 4]| [[p, q, r], [p, r, s]];
        let pipe = |i: usize| {
            let at = move |r: f64, k: usize, x: f64| [x, 0.2 * i as f64 + r * [1.0, -1.0, -1.0, 1.0][k % 4], r * [1.0, 1.0, -1.0, -1.0][k % 4]];
            (0..4).flat_map(move |k| {
                [
                    [at(o, k, 0.0), at(o, k + 1, 0.0), at(o, k + 1, 1.0), at(o, k, 1.0)],
                    [at(b, k, 1.0), at(b, k + 1, 1.0), at(b, k + 1, 0.0), at(b, k, 0.0)],
                    [at(b, k, 0.0), at(b, k + 1, 0.0), at(o, k + 1, 0.0), at(o, k, 0.0)],
                    [at(o, k, 1.0), at(o, k + 1, 1.0), at(b, k + 1, 1.0), at(b, k, 1.0)],
                ]
            })
        };
        let tris: Vec<[[f64; 3]; 3]> = (0..n).flat_map(pipe).flat_map(side).collect();
        let stl = dir.join("pipe.stl");
        fluidcraft::stl::write_stl(&stl, &tris).unwrap();
        let mut s = fluidcraft_api::Session::default();
        fluidcraft_api::execute(&mut s, "template.apply", json!({"inputs": {"template": "internal_flow", "part": stl, "scale": 1.0, "speed": 2.0}})).unwrap();
        (s, dir)
    }

    /// The region's panel says what each opening of the parts does, and changes one without the others of its boundary.
    #[test]
    fn one_opening_is_changed_in_the_regions_panel() {
        let (mut s, dir) = pipes_inside("two-pipes", 2);
        let region = SetupNode::Region("Fluid volume".into());
        let boundaries = |s: &fluidcraft_api::Session| s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| (b.name.clone(), b.surfaces.len())).collect::<Vec<_>>();
        assert_eq!(boundaries(&s)[..2], [("Inlet".to_string(), 1), ("Outlet".into(), 3)]);
        let says = |c: &Case| {
            nothing_is_cut_off(c);
            let text = panel_text(c, &region);
            ["Inlet (velocity)", "Outlet (pressure)"].map(|t| text.iter().filter(|x| *x == t).count())
        };
        assert_eq!(says(&s.case), [1, 3]);
        let (id, p) = edit_for(&s.case.setup, &region, "opening.Part/Opening 3", json!("inlet")).unwrap();
        assert_eq!((id, &p), ("boundary.type", &json!({"region": "Fluid volume", "name": "Outlet", "surface": "Part/Opening 3", "type": "inlet"})));
        fluidcraft_api::execute(&mut s, id, p).unwrap();
        assert_eq!(boundaries(&s)[..3], [("Inlet".to_string(), 1), ("Outlet".into(), 2), ("Opening 3".into(), 1)]);
        assert_eq!(says(&s.case), [2, 2]);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// What comes in is as warm as the flow is at the start until you give another temperature, through every kind of inlet.
    #[test]
    fn an_inlet_says_how_warm_the_flow_comes_in() {
        use fluidcraft_case::setup::ThermalBc;
        use fluidcraft_case::units::{preferring, Preferred};
        let (mut s, dir) = pipes_inside("a-warm-inlet", 1);
        let inlet = SetupNode::Boundary("Fluid volume".into(), "Inlet".into());
        let run = |s: &mut fluidcraft_api::Session, (id, p): (&str, Value)| drop(fluidcraft_api::execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {}", e.message)));
        let text = |s: &fluidcraft_api::Session| preferring(Preferred::preset("SI (mm, km/h, °C, kN)").unwrap(), || panel_text(&s.case, &inlet));
        assert!(!text(&s).iter().any(|t| t == "Temperature"), "no heat, no temperature");
        run(&mut s, ("energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 298.15}})));
        for ty in ["volume_flow_inlet", "mass_flow_inlet", "inlet"] {
            let asked = edit_for(&s.case.setup, &inlet, "type", json!(ty)).unwrap();
            run(&mut s, asked);
            let text = text(&s);
            assert!(["Temperature", "25", "automatic"].iter().all(|w| text.iter().any(|t| t == w)), "{ty}: {text:?}");
            nothing_is_cut_off(&s.case);
        }
        // a temperature typed there is the inlet's own, and Automatic takes it back
        let asked = typed_into(&s.case, &inlet, "thermal.value", "60 °C");
        let [Command::Exec(id, p)] = &asked.commands[..] else { panic!("{:?}", asked.errors) };
        run(&mut s, (id, p.clone()));
        let own = |s: &fluidcraft_api::Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().thermal;
        assert!(matches!(own(&s), Some(ThermalBc::Temperature { value }) if (value - 333.15).abs() < 1e-9), "{:?}", own(&s));
        let said = text(&s);
        assert!(["60", "Automatic"].iter().all(|w| said.iter().any(|t| t == w)), "{said:?}");
        nothing_is_cut_off(&s.case);
        let asked = edit_for(&s.case.setup, &inlet, "thermal.value", Value::Null).unwrap();
        run(&mut s, asked);
        assert_eq!(own(&s), None);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// An inlet into a part says what comes in the other way too: under a speed the flow, and under a flow the speed.
    #[test]
    fn an_inlet_into_a_part_says_its_flow_and_its_speed() {
        use fluidcraft_case::units::{preferring, Preferred};
        let (mut s, dir) = pipes_inside("a-pipe", 1);
        let inlet = SetupNode::Boundary("Fluid volume".into(), "Inlet".into());
        let says = |c: &Case, words: &str| {
            let text = panel_text(c, &inlet);
            assert!(text.iter().any(|t| t == words), "{words}: {text:?}");
            nothing_is_cut_off(c);
        };
        says(&s.case, "0.02 m³/s, 19.96 kg/s through 0.01 m²");
        let (id, p) = edit_for(&s.case.setup, &inlet, "type", json!("volume_flow_inlet")).unwrap();
        fluidcraft_api::execute(&mut s, id, p).unwrap();
        says(&s.case, "2 m/s on average, through 0.01 m²");
        // in the units you prefer
        let mut litres = Preferred::preset("SI (mm, km/h, °C, kN)").unwrap();
        litres.set("volume flow", "L/min").unwrap();
        let (id, p) = edit_for(&s.case.setup, &inlet, "type", json!("inlet")).unwrap();
        fluidcraft_api::execute(&mut s, id, p).unwrap();
        preferring(litres, || says(&s.case, "1200 L/min, 19.96 kg/s through 0.01 m²"));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The surfaces a boundary can take are those of the mesh the solver runs on: the sides of the region on one made
    /// here, and not on an imported one.
    #[test]
    fn a_boundary_is_offered_the_surfaces_of_the_mesh_in_use() {
        let mut s = fluidcraft_api::Session::default();
        let of_the_inlet = |s: &fluidcraft_api::Session| {
            let inlet = s.case.tunnel_inlet().map(|(r, b)| SetupNode::Boundary(r.to_string(), b.to_string())).unwrap();
            let text = panel_text(&s.case, &inlet);
            (text.iter().filter(|t| t.starts_with("Region side ")).count(), text)
        };
        let (sides, text) = of_the_inlet(&s);
        assert!(sides == 6 && text.iter().any(|t| t.starts_with("Surfaces (1 of ")), "{text:?}");
        fluidcraft_api::execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 40, "radius_chords": 10})).unwrap();
        let (sides, text) = of_the_inlet(&s);
        assert!(sides == 0 && ["inlet", "outlet", "wall_airfoil"].iter().all(|x| text.iter().any(|t| t == x)), "{text:?}");
    }

    /// Where a wind comes from is a bearing on the inlet of a case that has one, and a bearing typed
    /// there turns the site.
    #[test]
    fn a_bearing_typed_on_the_inlet_turns_the_site() {
        let mut s = fluidcraft_api::Session::default();
        let mut run = |id: &str, p: Value| drop(fluidcraft_api::execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {}", e.message)));
        run("parts.add", json!({"name": "House", "source": {"type": "box", "size": [12.0, 8.0, 6.0]}, "placement": {"translate": [0.0, 0.0, 3.0]}}));
        let inlet = {
            let (region, name) = s.case.tunnel_inlet().map(|(r, b)| (r.to_string(), b.to_string())).unwrap();
            SetupNode::Boundary(region, name)
        };
        let told = |c: &Case| panel_text(c, &inlet);
        assert!(!told(&s.case).iter().any(|t| t == "Wind from"), "a flow without a wind profile comes from nowhere on a map");
        let (id, p) = edit_for(&s.case.setup, &inlet, "wind", json!(true)).unwrap();
        fluidcraft_api::execute(&mut s, id, p).unwrap();
        let text = told(&s.case);
        for of in ["Wind from", "270", "West"] {
            assert!(text.iter().any(|t| t == of), "{of}: {text:?}");
        }
        nothing_is_cut_off(&s.case);

        let asked = typed_into(&s.case, &inlet, "wind.from", "210");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        let [Command::Exec(id, p)] = &asked.commands[..] else { panic!("one command, got {}", asked.commands.len()) };
        assert_eq!((id.as_str(), p), ("case.set", &json!({"wind_from": 210.0})));
        fluidcraft_api::execute(&mut s, id, p.clone()).unwrap();
        assert_eq!(s.case.wind_from(), Some(210.0));
        assert!(told(&s.case).iter().any(|t| t == "Between two"), "{:?}", told(&s.case));
        nothing_is_cut_off(&s.case);
        // a wind that cannot turn is told, not asked for: here a study runs it from every direction
        fluidcraft_api::execute(&mut s, "wind_comfort.set", json!({})).unwrap();
        assert!(s.case.wind_stays().is_some() && told(&s.case).iter().any(|t| t == "210°"), "{:?}", told(&s.case));
    }

    /// An expression of the parameters typed into a number makes it follow them (value.bind);
    /// one without parameters is a value; a wrong one is said in words.
    #[test]
    fn an_expression_typed_into_a_number_binds_it() {
        let mut c = lifeboat();
        c.parameters.add(fluidcraft_case::params::Parameter::new("m", "7 t"));
        let n = SetupNode::Body("Lifeboat".into());
        let asked = typed_into(&c, &n, "mass", "${m} * 2");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        let binds: Vec<_> = asked.commands.iter().filter_map(|c| match c {
            Command::Exec(id, p) if id == "value.bind" => Some(p.clone()),
            _ => None,
        }).collect();
        assert_eq!(binds, vec![json!({"node": n.path(), "field": "mass", "expression": "${m} * 2"})]);
        let asked = typed_into(&c, &n, "mass", "2 * 7.5 t");
        assert!(matches!(&asked.commands[..], [Command::Exec(id, p)] if id == "body.set" && p["body"]["mass"] == 15000.0), "{:?}", asked.commands.len());
        let asked = typed_into(&c, &n, "mass", "3 m");
        assert!(asked.commands.is_empty());
        assert_eq!(asked.errors, vec!["Mass: a length was typed, a mass is expected (in kg)".to_string()]);
    }

    /// An adaptive time step's limits and targets are number fields: a limit typed with its unit
    /// sets that limit alone, a growth below 1 is refused with the range in words.
    #[test]
    fn adaptive_time_step_limits_take_units() {
        let c = lifeboat();
        let p = c.setup.physics.iter().next().expect("a physics").clone();
        assert!(p.stepping().is_adaptive(), "a free surface steps adaptively");
        let n = SetupNode::Physics(p.name.clone());
        let asked = typed_into(&c, &n, "time_stepping.max_dt", "50 ms");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        let set: Vec<_> = asked.commands.iter().filter_map(|c| match c {
            Command::Exec(id, v) if id == "value.set" => Some(v.clone()),
            _ => None,
        }).collect();
        assert_eq!(set, vec![json!({"node": n.path(), "field": "time_stepping", "value": {"max_dt": 0.05}})]);
        let asked = typed_into(&c, &n, "time_stepping.max_change_factor", "0.5");
        assert!(asked.commands.is_empty());
        assert_eq!(asked.errors, vec!["Largest growth a step: it must be 1 or more".to_string()]);
    }

    /// A free surface's most alpha sub-steps is a whole number: 4 typed into its row is one
    /// `value.set` of that value alone, sent as the integer 4 (the setting is a count, which 4.0
    /// does not read as); 0 and 2.5 are refused with the range in words; a physics without a free
    /// surface has the other adaptive rows and no such row.
    #[test]
    fn a_free_surfaces_alpha_sub_steps_are_a_whole_number() {
        let sets = |asked: &Asked| -> Vec<Value> {
            asked
                .commands
                .iter()
                .filter_map(|c| match c {
                    Command::Exec(id, v) if id == "value.set" => Some(v.clone()),
                    _ => None,
                })
                .collect()
        };
        let c = lifeboat();
        let p = c.setup.physics.iter().next().expect("a physics").clone();
        assert!(p.free_surface() && p.stepping().is_adaptive());
        let n = SetupNode::Physics(p.name.clone());
        let asked = typed_into(&c, &n, "time_stepping.max_alpha_substeps", "4");
        assert!(asked.errors.is_empty(), "{:?}", asked.errors);
        let set = sets(&asked);
        assert_eq!(set, vec![json!({"node": n.path(), "field": "time_stepping", "value": {"max_alpha_substeps": 4}})]);
        assert!(set[0]["value"]["max_alpha_substeps"].is_u64(), "an integer, not 4.0: {set:?}");
        for (text, why) in [("0", "it must be 1 or more"), ("2.5", "it must be a whole number"), ("-3", "it must be 1 or more")] {
            let asked = typed_into(&c, &n, "time_stepping.max_alpha_substeps", text);
            assert!(asked.commands.is_empty(), "{text}: {:?}", sets(&asked));
            assert_eq!(asked.errors, vec![format!("Alpha sub-steps: {why}")], "{text}");
        }
        // the row shows the value the physics has: 1 for the free surface's own steps, 8 once set
        let ctx = egui::Context::default();
        let text_of = |c: &Case| {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
            let mut text = vec![];
            for _ in 0..2 {
                let mut out = ctx.run_ui(input.clone(), |ui| {
                    show(ui, c, None, &n);
                });
                text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
            }
            text
        };
        assert!(text_of(&c).iter().any(|t| t == "Alpha sub-steps"), "the row has its label");
        let mut c8 = c.clone();
        let q = c8.setup.physics.0.first_mut().unwrap();
        q.time_stepping = fluidcraft_case::Resolved::user(match q.stepping() {
            fluidcraft_case::setup::TimeStepping::Adaptive { target_mean_courant, target_max_courant, min_dt, max_dt, max_change_factor, .. } => {
                fluidcraft_case::setup::TimeStepping::Adaptive { target_mean_courant, target_max_courant, min_dt, max_dt, max_change_factor, max_alpha_substeps: 8 }
            }
            other => other,
        });
        assert!(text_of(&c8).iter().any(|t| t == "8"), "{:?}", text_of(&c8));

        // without a free surface the same adaptive time steps have the Courant rows and no
        // sub-steps row
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut tunnel = Case { setup: fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air), ..Default::default() };
        let q = tunnel.setup.physics.0.first_mut().unwrap();
        q.time = fluidcraft_case::setup::Time::Transient;
        q.time_stepping = fluidcraft_case::Resolved::user(fluidcraft_case::setup::TimeStepping::adaptive());
        let n = SetupNode::Physics(tunnel.setup.physics.iter().next().unwrap().name.clone());
        let asked = typed_into(&tunnel, &n, "time_stepping.max_dt", "50 ms");
        assert_eq!(sets(&asked), vec![json!({"node": n.path(), "field": "time_stepping", "value": {"max_dt": 0.05}})]);
        let asked = typed_into(&tunnel, &n, "time_stepping.max_alpha_substeps", "4");
        assert!(asked.commands.is_empty() && asked.errors.is_empty(), "no such row: {:?}", asked.commands.len());
    }

    /// A rotation rate kept in rpm is shown and typed in rpm (not taken for rad/s).
    #[test]
    fn a_rotation_rate_is_shown_in_rpm() {
        use fluidcraft_case::setup::ZoneShape;
        use fluidcraft_case::zones::{PhysicsZone, Rotating, ZoneModel};
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut c = Case { setup: fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air), ..Default::default() };
        let r = c.setup.regions.0[0].name.clone();
        c.setup.regions.0[0].zones.add(PhysicsZone {
            name: "Rotor".into(),
            shape: ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 0.2 },
            model: ZoneModel::Rotating(Rotating { rpm: 100.0, origin: None, axis: None, mode: Default::default() }),
            refine: Default::default(),
            provenance: Default::default(),
        });
        let n = SetupNode::Zone(r, "Rotor".into());
        let ctx = egui::Context::default();
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 2000.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                show(ui, &c, None, &n);
            });
            text = painted_text(&std::mem::take(&mut out.shapes));
            out.drop_without_applying_deltas();
        }
        assert!(text.iter().any(|t| t == "100") && text.iter().any(|t| t == "rpm"), "{text:?}");
        let asked = typed_into(&c, &n, "model.rpm", "20 rad/s");
        let Some(Command::Exec(id, p)) = asked.commands.first() else { panic!("{:?}", asked.errors) };
        assert_eq!(id, "zone.set");
        assert!((p["zone"]["model"]["rpm"].as_f64().unwrap() - 20.0 * 60.0 / std::f64::consts::TAU).abs() < 1e-9, "{p}");
    }

    #[test]
    fn every_setting_is_a_command_the_api_takes() {
        let mut session = fluidcraft_api::Session::default();
        session.case = lifeboat();
        let nodes: Vec<SetupNode> = outline(&session.case.setup).into_iter().map(|(n, _)| n).collect();
        let mut ran = 0;
        for n in &nodes {
            for (key, v) in settings(&session.case.setup, n) {
                let before = session.case.setup.clone();
                let (id, p) = edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
                fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{}: {key} = {v}: {id} {p}: {}", n.path(), e.message));
                assert_ne!(session.case.setup, before, "{}: {key} = {v} changed nothing", n.path());
                ran += 1;
            }
        }
        assert!(ran >= 30, "{ran}");
        // switching models and launch on and off
        let c = SetupNode::Physics("Water and air".into());
        for (k, v) in [("initial", json!("uniform")), ("velocity", json!([1.0, 0.0, 0.0])), ("phases", json!("single")), ("material", json!("Air")), ("gravity", json!(false))] {
            let (id, p) = edit_for(&session.case.setup, &c, k, v).unwrap();
            fluidcraft_api::execute(&mut session, id, p).unwrap();
        }
        let ph = &session.case.setup.physics.by_name("Water and air").unwrap();
        assert!(matches!(&ph.phases, Phases::Single { material, .. } if material == "Air"));
        assert!(ph.gravity.is_none());
        let boat = SetupNode::Body("Lifeboat".into());
        for (k, v) in [("launch", json!(false)), ("motion", json!("fixed")), ("initial_velocity", json!([0.0, 0.0, -1.0])), ("launch", json!(true)), ("motion", json!("free"))] {
            let (id, p) = edit_for(&session.case.setup, &boat, k, v).unwrap();
            fluidcraft_api::execute(&mut session, id, p).unwrap_or_else(|e| panic!("{k}: {}", e.message));
        }
        assert!(session.case.setup.bodies.get(0).unwrap().launch.is_some());
        let rm = edit_for(&session.case.setup, &SetupNode::Damping("Sea".into(), "Open sea".into()), "remove", Value::Null).unwrap();
        fluidcraft_api::execute(&mut session, rm.0, rm.1).unwrap();
        assert!(boundary(&session.case.setup, "Sea", "Open sea").unwrap().damping.is_none());
        // and an automatic value through value.set, as its row does
        let r = fluidcraft_api::execute(&mut session, "value.set", json!({"node": "panels/Hull panels", "field": "size", "value": 0.4})).unwrap();
        assert!(r.json.is_object());
        assert!(edit_for(&session.case.setup, &boat, "colour", json!(1)).is_none());
    }

    /// A lifeboat with an FSI coupling of each kind of structure, added as the tree's menu adds
    /// them, and their nodes.
    fn with_fsi() -> (fluidcraft_api::Session, Vec<SetupNode>) {
        let mut session = fluidcraft_api::Session::default();
        session.case = lifeboat();
        for (model, _) in crate::setuptree::FSI_MODELS {
            let c = crate::setuptree::new_fsi(&session.case.setup, model).unwrap();
            let r = fluidcraft_api::execute(&mut session, "fsi.add", json!({ "fsi": c })).unwrap_or_else(|e| panic!("{model}: {}", e.message));
            assert!(r.json["node"].as_str().unwrap().starts_with("fsi/Structure"), "{}", r.json);
        }
        let nodes: Vec<SetupNode> = outline(&session.case.setup).into_iter().map(|(n, _)| n).filter(|n| matches!(n, SetupNode::Fsi(_))).collect();
        assert_eq!(nodes.len(), 5);
        (session, nodes)
    }

    #[test]
    fn fsi_panels_draw_and_every_setting_is_a_command_the_api_takes() {
        let (mut session, nodes) = with_fsi();
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        for n in &nodes {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, n)));
                let text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
        let mut ran = 0;
        for n in &nodes {
            for (key, v) in settings(&session.case.setup, n) {
                let before = session.case.setup.clone();
                let (id, p) = edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
                fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{}: {key} = {v}: {id} {p}: {}", n.path(), e.message));
                assert_ne!(session.case.setup, before, "{}: {key} = {v} changed nothing", n.path());
                ran += 1;
            }
        }
        assert!(ran >= 50, "{ran}");
        // a count typed is a whole number; the morphing radius goes back to automatic
        let beam = &nodes[0];
        let (_, p) = edit_for(&session.case.setup, beam, "max_iterations", json!(7.6)).unwrap();
        assert_eq!(p["fsi"]["max_iterations"], 8);
        let (id, p) = edit_for(&session.case.setup, beam, "morphing_radius", Value::Null).unwrap();
        fluidcraft_api::execute(&mut session, id, p).unwrap();
        assert!(session.case.setup.fsi.get(0).unwrap().morphing.radius.is_none());
        assert!(edit_for(&session.case.setup, beam, "free.0", json!(true)).is_none(), "a beam has no free directions");
        assert!(edit_for(&session.case.setup, beam, "mass", json!(1.0)).is_none(), "nor a mass of its own");
        // any structure can become any other
        for (model, _) in crate::setuptree::FSI_MODELS.iter().rev() {
            let (id, p) = edit_for(&session.case.setup, beam, "model", json!(model)).unwrap();
            fluidcraft_api::execute(&mut session, id, p).unwrap();
            assert_eq!(serde_json::to_value(&session.case.setup.fsi.get(0).unwrap().structure).unwrap()["model"], *model);
        }
    }

    #[test]
    fn fsi_labels_have_glossary_entries() {
        let labels = [
            "FSI coupling",
            "Structure",
            "Beam root",
            "Beam tip",
            "Bending direction",
            "Supports",
            "Young's modulus",
            "Structure density",
            "Cross-section area",
            "Second moment of area",
            "Second moment, sideways",
            "Beam elements",
            "Solid corner",
            "Solid size",
            "Solid elements",
            "Clamped sides",
            "Plane strain",
            "Material law",
            "Poisson's ratio",
            "Solid gravity",
            "Spectral radius",
            "Load steps",
            "Newton iterations",
            "Newton tolerance",
            "Damping ratio",
            "Modes from",
            "Mode file",
            "Modes kept",
            "Free directions",
            "Spring stiffness",
            "Spring damping",
            "Connection",
            "Address",
            "Start command",
            "Timeout",
            "Natural frequency",
            "Added mass",
            "Coupling scheme",
            "Coupling acceleration",
            "Relaxation factor",
            "Coupling tolerance",
            "Coupling iterations",
            "Reuse steps",
            "Flow iterations",
            "Load mapping",
            "Morphing radius",
            "Monitor point",
        ];
        for l in labels {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }

    #[test]
    fn radiation_settings_are_commands_the_api_takes_and_draw() {
        use fluidcraft_case::radiation::RadiationModel;
        use fluidcraft_case::setup::BoundaryKind;
        let mut session = fluidcraft_api::Session::default();
        let run = |session: &mut fluidcraft_api::Session, n: &SetupNode, k: &str, v: Value| {
            let (id, p) = edit_for(&session.case.setup, n, k, v.clone()).unwrap_or_else(|| panic!("{} has no setting {k}", n.path()));
            fluidcraft_api::execute(session, id, p.clone()).unwrap_or_else(|e| panic!("{k} = {v}: {id} {p}: {}", e.message));
        };
        let phys = session.case.setup.physics.get(0).unwrap().name.clone();
        let heat = SetupNode::Model(phys.clone(), Model::Heat);
        run(&mut session, &heat, "energy", json!(true));
        run(&mut session, &heat, "energy.radiation", json!(true));
        for (k, v) in [
            ("energy.radiation.order", json!("8")),
            ("energy.radiation.absorption", json!(2.0)),
            ("energy.radiation.scattering", json!(0.5)),
            ("energy.radiation.model", json!("p1")),
            ("energy.radiation.every", json!(5.0)),
        ] {
            run(&mut session, &heat, k, v);
        }
        let energy = |s: &fluidcraft_api::Session| s.case.setup.physics.get(0).unwrap().energy.clone().unwrap();
        let r = energy(&session).radiation.unwrap();
        assert_eq!((r.model, r.order, r.absorption, r.scattering, r.every), (RadiationModel::P1, 8, 2.0, 0.5, Some(5)));
        // a wall's emissivity and an inlet's radiation temperature
        let region = session.case.setup.regions.get(0).unwrap().clone();
        let named = |f: fn(&BoundaryKind) -> bool| region.boundaries.iter().find(|b| f(&b.kind)).unwrap().name.clone();
        let wall = SetupNode::Boundary(region.name.clone(), named(|k| matches!(k, BoundaryKind::Wall { .. })));
        let inlet = SetupNode::Boundary(region.name.clone(), named(|k| matches!(k, BoundaryKind::Inlet { .. })));
        run(&mut session, &wall, "radiation.emissivity", json!(0.7));
        run(&mut session, &inlet, "radiation.temperature", json!(500.0));
        let surface = |n: &SetupNode| match n {
            SetupNode::Boundary(r, b) => boundary(&session.case.setup, r, b).unwrap().radiation.unwrap(),
            _ => unreachable!(),
        };
        assert_eq!((surface(&wall).emissivity, surface(&inlet).temperature), (Some(0.7), Some(500.0)));
        // the heat panel and the boundaries draw their radiation rows without clashing widgets
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        for n in [&heat, &wall, &inlet] {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, n)));
                let text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", n.path());
                assert!(asked.unwrap().commands.is_empty(), "{}: drawing asked for something", n.path());
                if n == &heat {
                    assert!(text.iter().any(|t| t == "Absorption coefficient"), "{text:?}");
                }
            }
        }
        // and off again
        run(&mut session, &heat, "energy.radiation", json!(false));
        assert!(energy(&session).radiation.is_none());
        for l in ["Radiation", "Radiation model", "Discrete ordinates order", "Absorption coefficient", "Scattering coefficient", "Refractive index", "Solve radiation every", "Emissivity", "Radiation temperature"] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }

    #[test]
    fn labels_have_glossary_entries() {
        let labels = [
            "Units",
            "Surfaces",
            "Density",
            "Dynamic viscosity",
            "Kinematic viscosity",
            "Phases",
            "Material",
            "Liquid",
            "Gas",
            "Compressible gas",
            "Sutherland's law",
            "Time model",
            "Turbulence",
            "Wall treatment",
            "Subgrid model",
            "Subgrid model constant",
            "DES formulation",
            "RANS model under DES",
            "Synthetic inflow turbulence",
            "Time statistics",
            "Statistics start",
            "Time stepping",
            "Target mean Courant number",
            "Target largest Courant number",
            "Smallest time step",
            "Largest time step",
            "Largest growth a step",
            "Gravity",
            "Gravity vector",
            "Initial conditions",
            "Starting velocity",
            "Water level",
            "Velocity X",
            "Velocity Z",
            "Initial pressure",
            "Initial turbulence",
            "Turbulence intensity",
            "Turbulent viscosity ratio",
            "Physics",
            "Where the fluid is",
            "Openings",
            "Volume of the fluid",
            "Wall area",
            "Hydraulic diameter",
            "Domain size",
            "Automatic domain",
            "Domain unit",
            "Ground at the part's lowest point",
            "Boundaries",
            "Boundary type",
            "Velocity",
            "Velocity given as",
            "Direction",
            "Angle of attack",
            "Yaw angle",
            "Gauge pressure",
            "Wave damping",
            "Hull length",
            "Drop height",
            "Waves",
            "Mesh level",
            "Cell growth",
            "Mass",
            "Centre of gravity",
            "Moments of inertia",
            "Motion",
            "Degrees of freedom",
            "Starting speed",
            "Launch",
            "Ramp angle",
            "Slide length",
            "Body",
            "Position",
            "Moves with",
            "Origin",
            "X axis",
            "Z axis",
            "Cavitation",
            "Cavitation model",
            "Bubble density",
            "Nucleus radius",
            "Nucleation site fraction",
            "Bubble radius",
            "Evaporation coefficient",
            "Condensation coefficient",
            "Reference pressure",
            "Vapour pressure",
            "Reference speed",
            "Reference length",
            "Cavitation number",
            "More fluids",
            "Start layer",
            "Start box",
            "Density model",
            "Reference pressure",
            "Gas mixture",
            "Carrier gas",
            "Turbulent Schmidt number",
            "Gases",
            "Releases",
            "Mass flow",
        ];
        for l in labels {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
        // and every automatic value of a lifeboat
        let c = lifeboat();
        for r in fluidcraft_api::values::list(&c.setup, false)["values"].as_array().unwrap() {
            let (l, _) = value_label(r["field"].as_str().unwrap());
            assert!(fluidcraft_api::glossary::lookup(&l).is_some(), "\"{l}\" has no glossary entry");
        }
    }

    #[test]
    fn a_material_takes_property_methods_from_its_panel() {
        use fluidcraft_case::setup::PropertyLaw;
        let mut session = fluidcraft_api::Session::default();
        let water = SetupNode::Material("Water".into());
        let steps = [
            ("law.viscosity", json!("table")),
            ("law.viscosity.points", json!("280:1.4e-3; 300:8.5e-4; 360:3.2e-4")),
            ("law.conductivity", json!("polynomial")),
            ("law.conductivity.coefficients", json!("-0.58, 0.0063, -8e-6")),
            ("law.conductivity.t_min", json!(280.0)),
            ("law.conductivity.t_max", json!(370.0)),
            ("law.density", json!("polynomial")),
            ("law.density", json!("constant")),
        ];
        for (k, v) in steps {
            let (id, p) = edit_for(&session.case.setup, &water, k, v.clone()).unwrap_or_else(|| panic!("no edit for {k}"));
            fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{k} = {v}: {id} {p}: {}", e.message));
        }
        let m = session.case.setup.material("Water").unwrap();
        assert!(matches!(&m.laws.viscosity, Some(PropertyLaw::Table { points }) if points.len() == 3));
        assert!(matches!(&m.laws.conductivity, Some(PropertyLaw::Polynomial { coefficients, .. }) if coefficients.len() == 3));
        assert!(m.laws.density.is_none());
        // Sutherland's law is a method of the viscosity, which both solvers take
        let (id, p) = edit_for(&session.case.setup, &water, "law.viscosity", json!("sutherland")).unwrap();
        fluidcraft_api::execute(&mut session, id, p).unwrap();
        let m = session.case.setup.material("Water").unwrap();
        assert!(matches!(m.laws.viscosity, Some(PropertyLaw::Sutherland { constant, .. }) if constant == 110.4));
        // the published laws and the reference correlations, with their numbers
        let steps = [
            ("law.viscosity.constant", json!(120.0)),
            ("law.viscosity", json!("power_law")),
            ("law.viscosity.exponent", json!(0.7)),
            ("law.viscosity", json!("kinetic_theory")),
            ("law.viscosity.sigma", json!(3.7)),
            ("law.viscosity.epsilon", json!(100.0)),
            ("law.viscosity.molar_mass", json!(0.028)),
            ("law.conductivity", json!("eucken")),
            ("law.conductivity.molar_mass", json!(0.029)),
            ("law.conductivity", json!("prandtl")),
            ("law.conductivity.prandtl", json!(0.72)),
            ("law.specific_heat", json!("nasa")),
            ("law.specific_heat.gas", json!("co2")),
            ("law.density", json!("reference.water")),
            ("law.specific_heat", json!("reference.water")),
        ];
        for (k, v) in steps {
            let (id, p) = edit_for(&session.case.setup, &water, k, v.clone()).unwrap_or_else(|| panic!("no edit for {k}"));
            fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{k} = {v}: {id} {p}: {}", e.message));
        }
        let m = session.case.setup.material("Water").unwrap();
        assert!(matches!(m.laws.viscosity, Some(PropertyLaw::KineticTheory { molar_mass, sigma, epsilon }) if molar_mass == 0.028 && sigma == 3.7 && epsilon == 100.0));
        assert_eq!(m.laws.conductivity, Some(PropertyLaw::Prandtl { prandtl: 0.72 }));
        assert_eq!(m.laws.density, Some(PropertyLaw::Reference { fluid: fluidcraft_case::properties::Fluid::Water }));
        assert_eq!(m.laws.specific_heat, Some(PropertyLaw::Reference { fluid: fluidcraft_case::properties::Fluid::Water }));
        // a field the law has not is no edit; a constant viscosity drops the law
        assert!(edit_for(&session.case.setup, &water, "law.density.exponent", json!(1.0)).is_none());
        let (id, p) = edit_for(&session.case.setup, &water, "law.viscosity", json!("constant")).unwrap();
        fluidcraft_api::execute(&mut session, id, p).unwrap();
        assert!(session.case.setup.material("Water").unwrap().laws.viscosity.is_none());
    }

    #[test]
    fn a_material_takes_a_viscosity_law_from_its_panel() {
        let mut session = fluidcraft_api::Session::default();
        let water = SetupNode::Material("Water".into());
        let steps = [
            ("non_newtonian", json!("carreau")),
            ("non_newtonian.zero_shear", json!(0.1)),
            ("non_newtonian.min_viscosity", json!(0.002)),
            ("non_newtonian.min_viscosity", Value::Null),
            ("non_newtonian", json!("bingham")),
            ("non_newtonian.yield_stress", json!(20.0)),
            ("non_newtonian.regularisation", json!(50.0)),
            ("non_newtonian.relaxation", json!(0.8)),
            ("non_newtonian", json!("newtonian")),
        ];
        for (k, v) in steps {
            let before = session.case.setup.clone();
            let (id, p) = edit_for(&session.case.setup, &water, k, v.clone()).unwrap_or_else(|| panic!("no edit for {k}"));
            fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{k} = {v}: {id} {p}: {}", e.message));
            assert_ne!(session.case.setup, before, "{k} = {v} changed nothing");
            let nn = session.case.setup.material("Water").unwrap().non_newtonian;
            match k {
                "non_newtonian.zero_shear" => assert_eq!(nn.unwrap().law.parameters()[0].2, 0.1),
                "non_newtonian.regularisation" => assert_eq!(nn.unwrap().regularisation, Some(50.0)),
                "non_newtonian" if v == "newtonian" => assert!(nn.is_none()),
                _ => {}
            }
        }
        // not a parameter of the law
        assert!(edit_for(&session.case.setup, &water, "non_newtonian.index", json!(0.5)).is_none());
        for l in ["Viscosity model", "Reference viscosity", "Lowest viscosity", "Highest viscosity", "Regularisation", "Viscosity relaxation", "Viscosity curve"] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }

    /// A wind tunnel around a ball whose inside conducts heat, with a thin wall too.
    fn conducting_ball() -> fluidcraft_api::Session {
        use fluidcraft::parts::{Part, PartSource, Placement};
        let mut s = fluidcraft_api::Session::default();
        s.case.tunnel.parts = vec![Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.05 }, placement: Placement::default(), surface_ops: vec![], feature_angle: fluidcraft::parts::auto_feature_angle() }];
        s.case.sync_setup();
        fluidcraft_api::execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
        fluidcraft_api::execute(&mut s, "solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": "Ball"}, "material": "Aluminium"}})).unwrap();
        let wall = json!({"name": "Skin", "shape": {"type": "thin_wall", "surfaces": [], "thickness": 0.002, "outside": {"type": "adiabatic"}}, "material": "Steel"});
        fluidcraft_api::execute(&mut s, "solid.add", json!({ "solid": wall })).unwrap();
        s
    }

    #[test]
    fn solid_panels_draw_and_every_setting_is_a_command_the_api_takes() {
        let mut session = conducting_ball();
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        let draw = |c: &Case, n: &SetupNode| {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, c, None, n)));
                let text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        };
        let nodes = [SetupNode::Solid("Ball".into()), SetupNode::Solid("Skin".into())];
        for n in &nodes {
            draw(&session.case, n);
            for (key, v) in settings(&session.case.setup, n) {
                let before = session.case.setup.clone();
                let (id, p) = edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
                fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{}: {key} = {v}: {id} {p}: {}", n.path(), e.message));
                assert_ne!(session.case.setup, before, "{}: {key} = {v} changed nothing", n.path());
            }
            // and with every row showing (an orthotropic, heated solid with conditions)
            draw(&session.case, n);
        }
        let ball = session.case.setup.solids.by_name("Ball").unwrap();
        assert_eq!(ball.material, "Copper");
        assert!(ball.properties.locked && ball.properties.value.orthotropic == Some([300.0, 300.0, 30.0]));
        assert_eq!(ball.heat_source, Some(fluidcraft_case::solid::HeatSource::Total { value: 5.0 }));
        assert_eq!(ball.condition_of("Ball/surface"), Some(fluidcraft_case::solid::SolidBc::Convection { coefficient: 25.0, ambient: 320.0 }));
        let skin = session.case.setup.solids.by_name("Skin").unwrap();
        assert_eq!(skin.shape, fluidcraft_case::solid::SolidShape::ThinWall { surfaces: vec!["Ball/surface".into()], thickness: 0.003, outside: fluidcraft_case::solid::SolidBc::Convection { coefficient: 30.0, ambient: 300.0 } });
        // the library's values again, and back to heat into the fluid
        let n = &nodes[0];
        for (k, v) in [("material", json!("Copper")), ("bc:Ball/surface", json!("fluid")), ("initial_temperature", Value::Null), ("heat_source", json!("none"))] {
            let (id, p) = edit_for(&session.case.setup, n, k, v).unwrap();
            fluidcraft_api::execute(&mut session, id, p).unwrap();
        }
        let ball = session.case.setup.solids.by_name("Ball").unwrap();
        assert!(!ball.properties.locked && ball.properties.value.conductivity == 401.0);
        assert!(ball.boundaries.is_empty() && ball.initial_temperature.is_none() && ball.heat_source.is_none());
        // a thin wall has no part, and its outside cannot be the fluid
        assert!(edit_for(&session.case.setup, &nodes[1], "part", json!("Ball")).is_none());
        assert!(edit_for(&session.case.setup, &nodes[1], "outside", json!("fluid")).is_none());
        for l in ["Thermal conductivity", "Orthotropic conductivity", "Heat source", "Specific heat"] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }

    #[test]
    fn a_solids_outside_and_its_contacts_are_commands() {
        use fluidcraft::parts::{Part, PartSource, Placement};
        use fluidcraft_case::solid::{joint, Joint, SolidBc};
        let mut s = conducting_ball();
        s.case.tunnel.parts.push(Part { name: "Base".into(), source: PartSource::Sphere { radius: 0.05 }, placement: Placement { translate: [0.0, 0.0, -0.1], ..Default::default() }, surface_ops: vec![], feature_angle: fluidcraft::parts::auto_feature_angle() });
        s.case.sync_setup();
        fluidcraft_api::execute(&mut s, "solid.add", json!({"solid": {"name": "Base", "shape": {"type": "part", "part": "Base"}, "material": "Copper"}})).unwrap();
        let n = SetupNode::Solid("Ball".into());
        let ctx = egui::Context::default();
        let text = |c: &Case| {
            let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
            let mut text = vec![];
            for _ in 0..2 {
                let mut out = ctx.run_ui(input(), |ui| {
                    let asked = show(ui, c, None, &n);
                    assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for something");
                });
                text = painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
            }
            assert!(!text.iter().any(|t| t.contains("widget ID")), "two widgets share an id: {text:?}");
            text
        };
        // two solid parts: each may be joined to the other, and not to the thin wall
        let shown = text(&s.case);
        for l in ["Where nothing touches it", "Contact with other solids", "Base", "One piece"] {
            assert!(shown.iter().any(|t| t == l), "{l:?} in {shown:?}");
        }
        assert!(!shown.iter().any(|t| t == "Skin"), "{shown:?}");
        let steps: [(&str, Value, Joint); 6] = [
            ("joint:Base", json!("resistance"), Joint::Resistance { value: 5e-5 }),
            ("joint.value:Base", json!(2e-4), Joint::Resistance { value: 2e-4 }),
            // (a layer starts as thick as paste and holds back the heat as much as before)
            ("joint:Base", json!("layer"), Joint::Layer { thickness: 1e-4, conductivity: 0.5 }),
            ("joint.conductivity:Base", json!(3.0), Joint::Layer { thickness: 1e-4, conductivity: 3.0 }),
            ("joint:Base", json!("insulated"), Joint::Insulated),
            ("joint:Base", json!("perfect"), Joint::Perfect),
        ];
        for (key, v, want) in steps {
            let (id, p) = edit_for(&s.case.setup, &n, key, v).unwrap();
            assert_eq!(id, "solid.contact");
            fluidcraft_api::execute(&mut s, id, p).unwrap();
            assert_eq!(joint(&s.case.setup, "Base", "Ball"), Some(want), "{key}");
            text(&s.case);
            nothing_is_cut_off(&s.case);
        }
        assert_eq!(s.case.setup.solid_contacts.len(), 1);
        assert!(edit_for(&s.case.setup, &n, "joint.value:Base", json!(1.0)).is_none());
        for (key, v, want) in [
            ("outside", json!("convection"), Some(SolidBc::Convection { coefficient: 10.0, ambient: 293.15 })),
            ("outside.coefficient", json!(12.0), Some(SolidBc::Convection { coefficient: 12.0, ambient: 293.15 })),
            ("outside", json!("adiabatic"), None),
        ] {
            let (id, p) = edit_for(&s.case.setup, &n, key, v).unwrap();
            assert_eq!(id, "solid.outside");
            fluidcraft_api::execute(&mut s, id, p).unwrap();
            assert_eq!(s.case.setup.solids.by_name("Ball").unwrap().outside, want, "{key}");
            text(&s.case);
        }
        for l in ["Contact with other solids", "Contact resistance", "Layer between them", "No heat crosses", "Where nothing touches it"] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }

    /// A frame's kind and an inlet's frame are fields of the panels: each is its command.
    #[test]
    fn a_frames_kind_and_an_inlets_frame_are_commands() {
        let mut c = Case::default();
        c.setup.apply(fluidcraft_case::setup::SetupEdit::AddFrame { frame: fluidcraft_case::setup::Frame { name: "Duct".into(), ..fluidcraft_case::setup::Frame::lab() } }).unwrap();
        let (id, p) = edit_for(&c.setup, &SetupNode::Frame("Duct".into()), "kind", json!("cylindrical")).expect("a command");
        assert_eq!((id, p["frame"]["kind"].as_str()), ("frame.set", Some("cylindrical")));
        let r = c.setup.regions.get(0).expect("a region").name.clone();
        let b = c.setup.regions.get(0).and_then(|r| r.boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Inlet { .. }))).expect("an inlet").name.clone();
        let n = SetupNode::Boundary(r.clone(), b.clone());
        let (id, p) = edit_for(&c.setup, &n, "direction_frame", json!("Duct")).expect("a command");
        assert_eq!((id, p["frame"].as_str(), p["name"].as_str()), ("boundary.direction_frame", Some("Duct"), Some(b.as_str())));
        let (_, p) = edit_for(&c.setup, &n, "direction_frame", json!("")).expect("a command");
        assert!(p["frame"].is_null(), "Lab is no frame");
    }
}
