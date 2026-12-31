// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs a parameter study: every variant of the design table in turn, on a copy of the case,
//! in the background. The session's own case is never changed. Each variant is an ordinary run
//! of the case, stored with its others, so it can be looked at, compared and gone on with like any
//! of them, and a variant the case has a run of already is not run again. Its goals are the values
//! every report of a run gives (the last one, or the mean of one that swings), read back from the
//! run's folder, so a study, a report and `results.get` share one source.

use crate::changes::Changed;
use crate::commands::{execute, resolve, stl_part, stl_part_name_of, stl_part_placeable};
use crate::guard::lock;
use crate::labels::{field_words, words_by_type};
use crate::report_table::{constant, on_its_way, Row};
use crate::run::{RunState, RunWatch};
use crate::runs::{self, CaseRun, Files, ReadWith};
use crate::session::{Part, Session};
use fluidcraft::case::{shown_as, values_in, Case, MeshKind, RefArea, ReportKind, RunKind, StopCriterion, StopKind};
use fluidcraft::parts::PartSource;
use fluidcraft::preflight::{duration, flow_throughs_of, level_of, takes_level, Level};
use fluidcraft_case::restart::{write_atomic, RestartFile};
use fluidcraft_case::setup::Continuum;
use fluidcraft_case::units::{self, Quantity};
use fluidcraft_case::wind::named_bearing;
use fluidcraft_case::{params, results};
use fluidcraft_report::study::{design, tidy, Design, Outcome, Parameter, Setting, Values, Variant, Worst};
use fluidcraft_report::uncertainty::Estimate;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

// ------------------------------------------------------------------------------- inputs

/// Settings of the case a study may vary by a name of their own. Any other number of the case is
/// named by its place in the tree ([`inputs`]).
const SETTINGS: [(&str, &str, &str); 8] = [
    (WIND_FROM, "Wind from", "°"),
    (ANGLE_OF_ATTACK, "Angle of attack", "°"),
    ("speed", "Inlet speed", "m/s"),
    ("nu", "Kinematic viscosity", "m²/s"),
    ("rho", "Density", "kg/m³"),
    ("scale", "Scale from STL to metres", ""),
    ("cells", "Cells across the part", ""),
    ("flow_throughs", "Flow-throughs", ""),
];

/// The key of the fidelity.
pub const FIDELITY: &str = "fidelity";
/// The key of where the wind comes from, degrees clockwise from north.
pub const WIND_FROM: &str = "wind_from";
/// The key of the angle of attack of a wing section, degrees.
pub const ANGLE_OF_ATTACK: &str = "angle_of_attack";

/// Something a study of the case can vary.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Input {
    /// What `study.plan` calls it: `speed`, `fidelity`, `Wing/rotate.y`, `Wing/file`, `${Angle}` (a
    /// parameter of the case), `materials/Air/density` (any number of the tree).
    pub key: String,
    /// What a person calls it: "Inlet speed", "Wing turned about Y".
    pub label: String,
    /// The unit of its values; "" for one without, and for a choice.
    pub unit: String,
    /// The object it belongs to, "" for the case's own: a menu lists them so.
    pub group: String,
    /// What the case has now.
    pub now: Option<Setting>,
    /// Values to start from: what the case has and one on each side of it, or every choice.
    #[serde(rename = "try")]
    pub start: Vec<Setting>,
    /// The only values it takes; empty for a number or a file.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub choices: Vec<Setting>,
}

impl Input {
    /// The input with its numbers in the unit the person prefers for their kind, as every field of
    /// the case has them.
    pub fn in_preferred_units(mut self) -> Input {
        let one = |v: &Setting| preferred(&self.key, &self.unit, v).0;
        (self.now, self.start) = (self.now.as_ref().map(one), self.start.iter().map(one).collect());
        self.unit = preferred_unit(&self.key, &self.unit);
        self
    }
}

/// The unit input `key`, whose values are in `unit`, is shown in: the one the person prefers, and for
/// a temperature °C when they prefer none, as in its own box. Whether a parameter of the case in kelvin
/// is a temperature or a difference of two cannot be told, so that one stays.
fn preferred_unit(key: &str, unit: &str) -> String {
    match unit {
        "K" if key.starts_with("${") => unit,
        "K" => units::preferred_for(units::Dim::TEMPERATURE).unwrap_or("°C"),
        _ => units::shown_in(unit),
    }
    .to_string()
}

/// Number `x` in `unit` as one in `to`, with the digits it takes to be the same value when it is typed back.
fn converted(x: f64, unit: &str, to: &str) -> Option<f64> {
    let there = units::from_si(units::to_si(x, unit).ok()?, to).ok()?;
    let back = |y: f64| units::from_si(units::to_si(y, to).ok()?, unit).ok();
    Some(Some(tidy(there)).filter(|y| back(*y) == Some(x)).unwrap_or(there))
}

/// Value `v` of input `key`, in `unit`, as it is shown ([`preferred_unit`]).
fn preferred(key: &str, unit: &str, v: &Setting) -> (Setting, String) {
    let to = preferred_unit(key, unit);
    match v {
        Setting::Number(x) if to != unit => (Setting::Number(converted(*x, unit, &to).unwrap_or(*x)), to),
        _ => (v.clone(), to),
    }
}

/// A study's parameters and variants to be read, their numbers in the units the person prefers. The
/// study itself counts in those of its inputs.
pub fn to_read(params: &[Parameter], variants: &[Variant]) -> (Vec<Parameter>, Vec<Variant>) {
    // (seven digits: 20 m/s are 44.73873 mph)
    let seven = |v: Setting, p: &Parameter| match v {
        Setting::Number(x) if preferred_unit(&p.key, &p.unit) != p.unit => Setting::Number(format!("{x:.6e}").parse().unwrap_or(x)),
        v => v,
    };
    let one = |p: &Parameter, v: &Setting| seven(preferred(&p.key, &p.unit, v).0, p);
    let read = |p: &Parameter| {
        let values = p.values.expand().map_or_else(|_| p.values.clone(), |v| Values::List(v.iter().map(|v| one(p, v)).collect()));
        Parameter { values, unit: preferred_unit(&p.key, &p.unit), ..p.clone() }
    };
    let row = |v: &Variant| Variant { id: v.id.clone(), values: params.iter().zip(&v.values).map(|(p, v)| one(p, v)).collect() };
    (params.iter().map(read).collect(), variants.iter().map(row).collect())
}

/// What variant `v` is, in the units the person prefers: "Inlet speed 72 km/h, Fidelity Draft".
pub fn words(v: &Variant, params: &[Parameter]) -> String {
    let (p, v) = to_read(params, std::slice::from_ref(v));
    v[0].words(&p)
}

/// What an input's key names.
enum Of<'a> {
    /// One of [`SETTINGS`].
    Set(&'a str),
    Fidelity,
    /// A value of a part, by its name among [`fluidcraft::parts::Part::variables`].
    Value(&'a str, &'a str),
    /// The file a part is read from.
    File(&'a str),
    /// A parameter of the case.
    Parameter(&'a str),
    /// A number of a node of the tree.
    Number(&'a str, &'a str),
}

/// The case's part `name`, also while it is the case's one STL file.
fn part_named(case: &Case, name: &str) -> Option<fluidcraft::parts::Part> {
    if let Some(p) = case.tunnel.parts.iter().find(|p| p.name == name) {
        return Some(p.clone());
    }
    let stl = &case.tunnel.stl;
    (case.tunnel.parts.is_empty() && !stl.as_os_str().is_empty() && stl_part_name_of(case) == name).then(|| stl_part(name, stl, case.tunnel.scale))
}

/// The names of the case's parts.
fn part_names(case: &Case) -> Vec<String> {
    match case.tunnel.parts.is_empty() {
        false => case.tunnel.parts.iter().map(|p| p.name.clone()).collect(),
        true if case.tunnel.stl.as_os_str().is_empty() => vec![],
        true => vec![stl_part_name_of(case)],
    }
}

fn of<'a>(case: &Case, key: &'a str) -> Result<Of<'a>, String> {
    if key == FIDELITY {
        return Ok(Of::Fidelity);
    }
    if SETTINGS.iter().any(|k| k.0 == key) {
        return Ok(Of::Set(key));
    }
    if let Some(name) = key.strip_prefix("${").and_then(|k| k.strip_suffix('}')) {
        return match case.parameters.by_name(name) {
            Some(_) => Ok(Of::Parameter(name)),
            None => Err(format!("`{key}`: the case has no parameter \"{name}\" (parameter.list)")),
        };
    }
    if let Some((node, field)) = key.rsplit_once('/').filter(|(n, _)| case.binding_node_exists(n) && !part_names(case).iter().any(|p| p == n)) {
        return Ok(Of::Number(node, field));
    }
    if key.contains('/') {
        let (part, var) = fluidcraft::parts::split_target(key)?;
        if part_named(case, part).is_none() {
            let names = part_names(case);
            return Err(match names.is_empty() {
                true => format!("`{key}`: the case has no parts, so no part value can vary (parts.add makes its geometry from parts)"),
                false => format!("`{key}`: there is no part \"{part}\", and no object of that name in the tree; the case's parts are {}", names.join(", ")),
            });
        }
        return Ok(if var == "file" { Of::File(part) } else { Of::Value(part, var) });
    }
    Err(format!(
        "`{key}` cannot be varied in a study; use one of {}, a part's value as Part/value (parts.list), a parameter of the case as ${{Name}}, or a number of the tree by its node and field (study.inputs lists them)",
        std::iter::once(FIDELITY).chain(SETTINGS.iter().map(|k| k.0)).collect::<Vec<_>>().join(", ")
    ))
}

/// Why the case cannot vary setting `key`, one of [`SETTINGS`].
fn no_such_setting(case: &Case, key: &str) -> Option<String> {
    let lattice = matches!(case.active_mesh().map(|m| &m.kind), Some(MeshKind::Lattice { .. }));
    let steady = case.solver.method.run_kind() == fluidcraft::case::RunKind::Steady;
    match key {
        "scale" if !case.tunnel.parts.is_empty() => Some("`scale` is the unit of an STL part; a case made of parts varies a part's scale as Part/scale (parts.list)".into()),
        "cells" if !lattice => {
            let instead = if takes_level(case) { "vary `fidelity` instead (Draft, Standard, Final)" } else { "its mesh has the cells it was given" };
            Some(format!("`cells` is the resolution of the lattice solver, and this case runs on a mesh: {instead}"))
        }
        "speed" if !has_speed(case) => Some(match comes_in(case) {
            Some(key) => format!("`speed` changes nothing in this case, whose flow comes in by another number: vary `{key}` instead"),
            None => "`speed` changes nothing in this case: no inlet of it has a speed".into(),
        }),
        WIND_FROM => case.wind_stays().map(|why| format!("`{WIND_FROM}`: {why}")),
        ANGLE_OF_ATTACK => case.angle_stays().map(|why| format!("`{ANGLE_OF_ATTACK}`: {why}")),
        "flow_throughs" if steady => Some("`flow_throughs` is how long a run in time lasts; this case's flow is steady, and its run ends when the answer has settled".into()),
        _ => None,
    }
}

/// `x` in `unit`, from SI.
fn from_si(x: f64, unit: &str) -> f64 {
    units::from_si(x, unit).unwrap_or(x)
}

/// `x` with four digits, as a number: 0.8 × 12.3 is 9.84, not 9.840000000000002.
fn round(x: f64) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    format!("{x:.3e}").parse().unwrap_or(x)
}

/// The unit the values of number `field` of `node` are given in: SI, and degrees for an angle.
fn unit_of(case: &Case, node: &str, field: &str) -> String {
    match case.number_dim(node, field) {
        Some(units::Dim::ANGLE) => "°".into(),
        Some(d) => params::unit_of(d),
        None => String::new(),
    }
}

/// The input `key` of `case`, or why a study cannot vary it. `size`: the largest extent of the
/// case's geometry, m, for how far to move a part.
pub fn input(case: &Case, key: &str, size: Option<f64>) -> Result<Input, String> {
    let of = of(case, key)?;
    // the value it has in full, those beside it with four digits
    let has = |x: f64| Setting::Number(tidy(x));
    let near = |x: f64| Setting::Number(round(x));
    // what it is now and a fifth less and more, or a step to each side
    let around = |x: f64, step: Option<f64>| match step {
        Some(d) => vec![near(x - d), has(x), near(x + d)],
        None if x == 0.0 => vec![],
        None => vec![near(0.8 * x), has(x), near(1.2 * x)],
    };
    let made = |label: String, unit: &str, group: &str, now: Option<Setting>, start: Vec<Setting>| Input {
        key: key.into(),
        label,
        unit: unit.into(),
        group: group.into(),
        now,
        start,
        choices: vec![],
    };
    Ok(match of {
        Of::Fidelity => {
            if !takes_level(case) {
                return Err("the case has no fidelity to vary: its solver's mesh has the cells it was given".into());
            }
            let all: Vec<Setting> = Level::ALL.iter().map(|l| l.label().into()).collect();
            Input { choices: all.clone(), ..made("Fidelity".into(), "", "", level_of(case).map(|l| l.label().into()), all) }
        }
        Of::Set(k) => {
            if let Some(why) = no_such_setting(case, k) {
                return Err(why);
            }
            let (_, label, unit) = SETTINGS.iter().find(|s| s.0 == k).expect("a setting");
            let now = match k {
                WIND_FROM => case.wind_from(),
                ANGLE_OF_ATTACK => case.angle_of_attack(),
                "speed" => Some(case.tunnel.speed),
                "nu" => Some(case.tunnel.nu),
                "rho" => Some(case.tunnel.rho),
                "scale" => Some(case.tunnel.scale),
                "cells" => case.active_mesh().and_then(|m| if let MeshKind::Lattice { cells } = m.kind { Some(cells as f64) } else { None }),
                _ => flow_throughs_of(&case.stopping),
            };
            let start = match (k, now) {
                // onto each of the four sides
                (WIND_FROM, Some(x)) => {
                    let mut sides = [x, x + 90.0, x + 180.0, x + 270.0].map(|x| x.rem_euclid(360.0));
                    sides.sort_by(f64::total_cmp);
                    sides.map(has).to_vec()
                }
                // on the way up to where a section stalls
                (ANGLE_OF_ATTACK, Some(x)) => [x, x + 4.0, x + 8.0].map(has).to_vec(),
                // (whole numbers, each grid about 1.4 times as fine as the one before)
                ("cells", Some(n)) => [n / 1.4, n, 1.4 * n].iter().map(|x| Setting::Number(x.round())).collect(),
                (_, Some(x)) if x > 0.0 => around(x, None),
                _ => vec![],
            };
            made(label.to_string(), unit, "", now.map(has), start)
        }
        Of::File(part) => {
            let p = part_named(case, part).expect("looked up");
            let PartSource::Discrete { file, .. } = &p.source else {
                return Err(format!("`{key}`: part \"{part}\" is not read from a file"));
            };
            let now = Setting::Text(file.to_string_lossy().into_owned());
            made(format!("{part} from file"), "", part, Some(now.clone()), vec![now])
        }
        Of::Value(part, var) => {
            let p = part_named(case, part).expect("looked up");
            if case.tunnel.parts.is_empty() {
                stl_part_placeable(case)?;
            }
            // (a design's own parameter need not be among those the case gives)
            let text = p.variables().into_iter().find(|v| v.0 == var).map(|v| v.1);
            if text.is_none() {
                p.clone().set(var, "1").map_err(|e| format!("`{key}`: {e}"))?;
            }
            let now = text.map(|t| t.parse::<f64>().map_or(Setting::Text(t.clone()), has));
            let step = match (var.split('.').next().unwrap_or(""), size) {
                ("rotate", _) => Some(5.0),
                ("translate", Some(l)) => Some(format!("{:.0e}", 0.1 * l).parse().unwrap_or(0.1 * l)),
                _ => None,
            };
            let start = match &now {
                Some(Setting::Number(x)) => around(*x, step),
                // "40 mm" of a design: the same unit on the values beside it
                Some(Setting::Text(t)) => {
                    with_unit(t).map(|(x, u)| [0.8 * x, x, 1.2 * x].iter().map(|x| Setting::Text(format!("{} {u}", round(*x)).trim().into())).collect()).unwrap_or_default()
                }
                None => vec![],
            };
            let (words, unit) = crate::changes::part_value(var);
            made(format!("{part} {words}"), unit, part, now, start)
        }
        Of::Parameter(name) => {
            let value = case.parameter_values().get(name).and_then(|v| v.as_ref().ok().copied());
            let unit = value.map(|q| if q.dim == units::Dim::ANGLE { "°".to_string() } else { params::unit_of(q.dim) }).unwrap_or_default();
            let now = value.map(|q| from_si(q.si, &unit));
            made(name.to_string(), &unit, "Parameters", now.map(has), now.map(|x| around(x, None)).unwrap_or_default())
        }
        Of::Number(node, field) => {
            if let Some(Ok(row)) = crate::values::mesh_get(case, node, field) {
                return mesh_input(case, node, &row).map(|i| Input { key: key.into(), ..i });
            }
            let (n, f) = crate::parameters::canonical(case, node, field)?;
            let unit = unit_of(case, &n, &f);
            let now = Some(from_si(case.number_at(&n, &f).map_err(|e| format!("`{key}`: {e}"))?, &unit));
            let object = node.rsplit('/').next().unwrap_or(node);
            let (words, unit) = domain_side(case, node, field).unwrap_or_else(|| (number_words(case, &n, &f), unit));
            // (a fifth of a temperature is far more than what one would try)
            let start = |x: f64| if unit == "K" { vec![has(x - 10.0), has(x), has(x + 10.0)] } else { around(x, None) };
            made(format!("{object}: {words}"), &unit, object, now.map(has), now.map(start).unwrap_or_default())
        }
    })
}

/// A size of the automated mesh `node`, from its row of `value.list`. One that FluidCraft chooses is
/// no value of the case's own, but what to start from.
fn mesh_input(case: &Case, node: &str, row: &serde_json::Value) -> Result<Input, String> {
    let field = row["field"].as_str().unwrap_or_default();
    let key = format!("{node}/{field}");
    let share = (row["relative"] == true).then(|| row["percent_of_base"].as_f64()).flatten();
    let (n, f) = crate::parameters::canonical(case, node, field)?;
    let unit = if share.is_some() { String::new() } else { unit_of(case, &n, &f) };
    let x = share.or_else(|| row["value"].as_f64().map(|x| from_si(x, &unit))).ok_or_else(|| format!("`{key}` is not a number"))?;
    let count = ["prism_layers", "curvature", "proximity"].contains(&field);
    let near = |x: f64| Setting::Number(if count { x.round() } else { round(x) });
    let mut start = if x > 0.0 { vec![near(0.8 * x), Setting::Number(tidy(x)), near(1.2 * x)] } else { vec![] };
    start.dedup();
    let mesh = node.rsplit('/').next().unwrap_or(node);
    let label = row["label"].as_str().map(str::to_lowercase).unwrap_or_else(|| field_words(field));
    let of = if share.is_some() {
        ", in % of the base size"
    } else if field == "wake_spread" {
        ", in degrees"
    } else {
        ""
    };
    let label = format!("{mesh}: {label}{of}");
    let now = (row["auto"] != true).then(|| Setting::Number(tidy(x)));
    Ok(Input { key, label, unit, group: mesh.into(), now, start, choices: vec![] })
}

/// What number `field` of object `node` is called: what its type says that it is, or its name.
fn number_words(case: &Case, node: &str, field: &str) -> String {
    if let Some(words) = words_by_type(case, node, field) {
        return words;
    }
    match field {
        "energy.initial_temperature" | "initial_temperature" => "starting temperature".into(),
        "properties.value.conductivity" => "thermal conductivity".into(),
        "energy.turbulent_prandtl" => "turbulent Prandtl number".into(),
        "thermal.specific_heat" => "specific heat".into(),
        "sutherland.temperature" => "reference temperature of Sutherland's law".into(),
        // (no temperature that somebody would read in °C)
        "sutherland.constant" => "constant of Sutherland's law, in K".into(),
        // (the group of numbers a solid keeps it in says nothing here)
        f => field_words(f.strip_prefix("properties.value.").or(f.strip_prefix("shape.")).unwrap_or(f)),
    }
}

/// A length of a region's domain in words, and its unit: "free length towards +X, in part lengths",
/// which has none.
fn domain_side(case: &Case, node: &str, field: &str) -> Option<(String, String)> {
    use fluidcraft_case::setup::{DomainUnit, AXIS_SIDES};
    let side = AXIS_SIDES[crate::values::DOMAIN_FIELDS.iter().position(|f| *f == field)?];
    let region = case.setup.regions.by_name(node.strip_prefix("regions/")?)?;
    let free = format!("free length towards {side}");
    Some(match region.domain.unit {
        DomainUnit::PartLengths => (format!("{free}, in part lengths"), String::new()),
        DomainUnit::Metres => (free, "m".into()),
    })
}

/// "40 mm" as its number and the rest; none for an expression.
fn with_unit(t: &str) -> Option<(f64, &str)> {
    let t = t.trim();
    let end = t.find(|c: char| c.is_alphabetic() || c == '°' || c.is_whitespace()).unwrap_or(t.len());
    let unit = t[end..].trim();
    let one_word = !unit.contains(|c: char| "+-*/()$".contains(c));
    if one_word {
        Some((t[..end].parse().ok()?, unit))
    } else {
        None
    }
}

/// Everything a study of the case can vary: what a study is mostly of first (the speed, the
/// fidelity, the parts, the case's parameters), then the other numbers of the setup and the mesh by
/// the object they belong to.
pub fn inputs(case: &Case, size: Option<f64>) -> Vec<Input> {
    let lattice = !case.solver.method.is_fv();
    // (a wind's bearing and a section's angle before the speed: that more wind gives more force is known)
    let mut keys: Vec<String> = vec![WIND_FROM.into(), ANGLE_OF_ATTACK.into()];
    let other = (!has_speed(case)).then(|| comes_in(case)).flatten();
    keys.push(other.clone().unwrap_or_else(|| "speed".into()));
    // (the heat of the one solid that makes some is as much the case's as its speed)
    let mut hot = case.setup.solids.iter().filter(|x| x.heat_source.is_some()).map(|x| format!("solids/{}/heat_source.value", x.name));
    let heat = hot.next().filter(|_| hot.next().is_none());
    keys.extend(heat.clone());
    keys.push(FIDELITY.into());
    let first: Vec<String> = other.into_iter().chain(heat).collect();
    // (the one part that the fluid is inside takes it along wherever it stands, and only gravity knows how it is turned)
    let names = part_names(case);
    let anywhere = case.fluid_inside() && names.len() == 1 && case.setup.physics.iter().all(|p| p.gravity.is_none());
    for name in names {
        let Some(p) = part_named(case, &name) else { continue };
        keys.push(format!("{name}/file"));
        let variables = p.variables().into_iter().filter(|(var, _)| !anywhere || !var.starts_with("translate") && !var.starts_with("rotate"));
        keys.extend(variables.map(|(var, _)| format!("{name}/{var}")));
    }
    keys.extend(case.parameters.iter().map(|p| params::reference(&p.name)));
    if lattice {
        keys.extend(["cells", "flow_throughs", "nu", "rho"].map(String::from));
    }
    // the numbers of the setup's objects, and of the mesh the solver runs on
    let setup = &case.setup;
    let mut nodes: Vec<String> = setup.solids.iter().map(|x| format!("solids/{}", x.name)).collect();
    for r in setup.regions.iter() {
        nodes.extend(r.boundaries.iter().filter(|b| case.on_mesh(b)).map(|b| format!("regions/{}/{}", r.name, b.name)));
        nodes.push(format!("regions/{}", r.name));
        nodes.push(format!("physics/{}", r.physics));
    }
    let named = serde_json::to_string(&(&setup.regions, &setup.physics)).unwrap_or_default();
    let used = |m: &str| named.contains(&serde_json::to_string(m).unwrap_or_default());
    nodes.extend(setup.materials.iter().filter(|m| used(&m.name)).map(|m| format!("materials/{}", m.name)));
    nodes.extend(setup.bodies.iter().map(|b| format!("bodies/{}", b.name)));
    let mesh = format!("meshes/{}", case.solver.mesh);
    let sizes = crate::values::mesh_values(case, &case.solver.mesh).ok().filter(|_| !lattice);
    if !lattice && sizes.is_none() {
        nodes.push(mesh.clone());
    }
    // (numbers that this case's run does not read)
    let warm = case.start_temperature().is_some();
    let boils = setup.physics.iter().any(|p| p.cavitation.is_some() || p.evaporation.is_some());
    let steady = case.solver.method.run_kind() == fluidcraft::case::RunKind::Steady;
    // (a mass flow makes the speed of its inlet)
    let by_mass = |n: &str| setup.regions.iter().any(|r| r.boundaries.iter().any(|b| b.mass_flow.is_some() && n == format!("regions/{}/{}", r.name, b.name)));
    let idle = |n: &str, f: &str| match n.split_once('/') {
        Some(("materials", _)) => !warm && (f.starts_with("thermal.") || f.starts_with("sutherland.")) || !boils && f == "vapour_pressure",
        Some(("physics", p)) => {
            let started = f == "time_step" || f == "initial_pressure" || f.starts_with("initial.");
            steady && started || f == "reference_pressure" && setup.physics.by_name(p).is_some_and(only_differences)
        }
        // (what a solid stores counts while its temperature changes)
        Some(("solids", _)) => steady && ["initial_temperature", "properties.value.density", "properties.value.specific_heat"].contains(&f),
        // (an imported mesh is as large as it is)
        Some(("regions", _)) => setup.file_mesh && f.starts_with("domain.") || f == "speed" && by_mass(n),
        _ => false,
    };
    let mut seen: Vec<String> = vec![];
    for n in nodes {
        if !seen.contains(&n) {
            // (a direction is not a number to vary one component of)
            let inlet = has_speed(case) && is_main_inlet(case, &n);
            let fields = case.node_numbers(&n).into_iter().filter(|f| !f.starts_with("direction") && !(inlet && f == "speed") && !idle(&n, f));
            keys.extend(fields.map(|f| format!("{n}/{f}")).filter(|k| !first.contains(k)));
            seen.push(n);
        }
    }
    // the mesh's sizes from one plan of it, which reads the parts
    let sizes = sizes.iter().flatten().filter_map(|row| mesh_input(case, &mesh, row).ok());
    // (what the study is mostly of stands by itself, not among the numbers of its object)
    let of_the_case = |i: Input| if first.contains(&i.key) { Input { group: String::new(), ..i } } else { i };
    keys.iter().filter_map(|k| input(case, k, size).ok()).map(of_the_case).chain(sizes).collect()
}

/// Whether a flow of physics `p` knows its pressure only as differences: one fluid of one density, so the pressure it is
/// at has no say in the answer. (That of a gas decides its density, and of a liquid where it boils.)
fn only_differences(p: &Continuum) -> bool {
    let one_fluid = !p.free_surface() && p.cavitation.is_none() && p.multiphase.is_none() && p.mixture.is_none() && p.species.is_none();
    let stays = p.evaporation.is_none() && p.film.is_none() && p.particles.is_none();
    one_fluid && stays && p.equation_of_state.is_constant_density()
}

/// The input that number `field` of tree node `node` is, by its key: the tunnel's inlet speed is
/// `speed`, a part's `placement.rotate.1` its `rotate.y`. An error says why a study cannot vary it.
pub fn key_of(case: &Case, node: &str, field: &str) -> Result<String, String> {
    let own = [("wind.from", WIND_FROM), (ANGLE_OF_ATTACK, ANGLE_OF_ATTACK)];
    if let Some((_, key)) = own.iter().find(|(f, _)| *f == field) {
        return input(case, key, None).map(|i| i.key);
    }
    let (node, field) = crate::parameters::canonical(case, node, field)?;
    let key = if node == "tunnel" || (field == "speed" && has_speed(case) && is_main_inlet(case, &node)) {
        field
    } else if let Some(part) = node.strip_prefix("geometry/parts/") {
        let own = field.strip_prefix("placement.").or_else(|| field.strip_prefix("source.")).unwrap_or(&field);
        // (a binding counts the axes, a part's value names them)
        let axis = |n: &str| n.parse::<usize>().ok().and_then(|n| ["x", "y", "z"].get(n).copied());
        match own.rsplit_once('.').and_then(|(v, n)| Some((v, axis(n)?))) {
            Some((v, a)) => format!("{part}/{v}.{a}"),
            None => format!("{part}/{own}"),
        }
    } else {
        format!("{node}/{field}")
    };
    input(case, &key, None).map(|_| key)
}

/// The value of part `part` that a study of the part starts with, by its key: the first
/// measurement of a design or a shape; of a part read from a file how it is turned, about Z where it
/// stands on the ground and about Y in the free stream, and with the fluid inside it its file.
pub fn first_of_part(case: &Case, part: &str) -> Option<String> {
    let placed = |v: &str| ["translate", "rotate", "scale"].contains(&v.split('.').next().unwrap_or(v));
    let own = part_named(case, part)?.variables().into_iter().map(|v| v.0).find(|v| !placed(v));
    let domain = case.setup.regions.get(0).map(|r| &r.domain);
    let turned = match domain {
        Some(d) if d.is_inside() => "file",
        Some(d) if d.z_min == 0.0 => "rotate.z",
        _ => "rotate.y",
    };
    let key = format!("{part}/{}", own.as_deref().unwrap_or(turned));
    input(case, &key, None).is_ok().then_some(key)
}

/// Whether the case has one speed of its own, its free stream's or its inlet's (`speed`): not where a flow rate or a
/// pressure says how much comes in.
fn has_speed(case: &Case) -> bool {
    !case.solver.method.is_fv() || case.is_tunnel_region() && case.tunnel_inlet().is_some() && case.speed_by_flow().is_none()
}

/// The number that says how much comes in, where the case has no speed of its own ([`has_speed`]): the first inlet's flow
/// rate, total pressure or speed.
fn comes_in(case: &Case) -> Option<String> {
    use fluidcraft_case::setup::BoundaryKind::*;
    let r = case.setup.regions.get(0)?;
    r.boundaries.iter().filter(|b| case.on_mesh(b)).find_map(|b| {
        let field = match b.kind {
            Inlet { .. } if b.mass_flow.is_some() => "mass_flow",
            Inlet { .. } => "speed",
            MassFlowInlet { .. } => "mass_flow_rate",
            VolumeFlowInlet { .. } => "volume_flow_rate",
            TotalPressureInlet { .. } => "total_pressure",
            _ => return None,
        };
        Some(format!("regions/{}/{}/{field}", r.name, b.name))
    })
}

/// Whether node `node` is the wind tunnel's inlet, whose speed is `speed`.
fn is_main_inlet(case: &Case, node: &str) -> bool {
    case.tunnel_inlet().is_some_and(|(r, b)| node == format!("regions/{r}/{b}"))
}

/// Value `v` of `input` as the study keeps it: a choice by its name, a number in the input's unit
/// ("36 km/h" is 10 of m/s), a file by its full path. An error says what it takes.
fn read(s: &Session, input: &Input, v: &Setting) -> Result<Setting, String> {
    if !input.choices.is_empty() {
        let said = v.words();
        let names = || input.choices.iter().map(Setting::words).collect::<Vec<_>>().join(", ");
        return input.choices.iter().find(|c| c.words().eq_ignore_ascii_case(&said)).cloned().ok_or_else(|| format!("it is one of {}, not {said}", names()));
    }
    let Setting::Text(text) = v else {
        return if input.key.ends_with("/file") { Err("it needs the files' names".into()) } else { Ok(v.clone()) };
    };
    if input.key.ends_with("/file") {
        let file = resolve(s, Path::new(text));
        let file = std::path::absolute(&file).unwrap_or(file);
        return match file.is_file() {
            true => Ok(Setting::Text(file.to_string_lossy().into_owned())),
            false => Err(format!("there is no file {}", file.display())),
        };
    }
    // a SolidCraft design takes expressions with units of its own
    if input.key.contains("/param.") {
        return Ok(text.trim().parse::<f64>().map_or_else(|_| v.clone(), Setting::Number));
    }
    if let Some(from) = named_bearing(text).filter(|_| input.key == WIND_FROM) {
        return Ok(Setting::Number(from));
    }
    let q = Quantity::parse(text)?;
    let (_, want) = units::parse_unit(&input.unit).unwrap_or((1.0, units::Dim::NONE));
    if q.dim == units::Dim::NONE {
        return Ok(Setting::Number(q.si));
    }
    if q.dim != want {
        return Err(units::mismatch(q.dim, want, &input.unit));
    }
    Ok(Setting::Number(round_off(from_si(q.si, &input.unit))))
}

/// `x` without the last digits a unit left on it: 36 km/h is 10 m/s, not 10.000000000000002.
fn round_off(x: f64) -> f64 {
    format!("{x:.12e}").parse().unwrap_or(x)
}

/// Check the parameters against the session's case and fill in labels and units: each input must
/// be one the case has, and take every one of its values.
pub fn check(p: &mut [Parameter], s: &Session) -> Result<(), String> {
    let case = &s.case;
    for p in p.iter_mut() {
        let input = input(case, &p.key, None)?;
        let given = p.values.expand().map_err(|e| format!("{}: {e}", p.key))?;
        // (a unit given for the values is that of its numbers; one that is no unit is only shown)
        let other = Some(p.unit.clone()).filter(|u| *u != input.unit && units::parse_unit(u).is_ok_and(|u| u.1 != units::Dim::NONE));
        let mut values = vec![];
        for v in &given {
            let v = match (v, &other) {
                (Setting::Number(x), Some(unit)) => &Setting::Text(format!("{x} {unit}")),
                _ => v,
            };
            let v = read(s, &input, v).map_err(|e| format!("{} = {}: {e}", p.key, v.words()))?;
            if p.key == "cells" && v.number().is_some_and(|x| x.fract() != 0.0) {
                return Err(format!("cells must be whole numbers, got {}", v.words()));
            }
            if let Of::Value(part, var) = of(case, &p.key)? {
                part_named(case, part).expect("an input").set(var, &plain(&v)).map_err(|e| format!("{} = {}: {e}", p.key, v.words()))?;
            }
            values.push(v);
        }
        if values != given {
            p.values = Values::List(values);
        }
        if p.label.is_empty() {
            p.label = input.label;
        }
        if p.unit.is_empty() || other.is_some() {
            p.unit = input.unit;
        }
    }
    Ok(())
}

/// A value as the parts take it: a plain decimal (`5e-6` would read as the unit "e-6").
fn plain(v: &Setting) -> String {
    match v {
        Setting::Number(x) => x.to_string(),
        Setting::Text(t) => t.clone(),
    }
}

// ----------------------------------------------------------------------------- variants

/// What a study's variants start from: the case, where it belongs and where its runs go.
#[derive(Clone)]
struct Base {
    case: Case,
    case_path: Option<PathBuf>,
    part: Option<Part>,
    unsaved_output_root: Option<PathBuf>,
    record_results: bool,
}

impl Base {
    fn of(s: &Session) -> Base {
        Base { case: s.case.clone(), case_path: s.case_path.clone(), part: s.part.clone(), unsaved_output_root: s.unsaved_output_root.clone(), record_results: s.record_results }
    }

    fn session(&self) -> Session {
        let mut s = Session::default();
        s.case = self.case.clone();
        s.case_path = self.case_path.clone();
        s.part = self.part.clone();
        s.unsaved_output_root = self.unsaved_output_root.clone();
        s.record_results = self.record_results;
        s
    }
}

/// A session holding a copy of `base`'s case and part with the variant's settings applied.
/// Part values change the case's parts, but the variant's geometry is not made from them: the
/// base's part size stands in (what a plan needs), and the surface names a part's file gave last
/// stand in for the variant's ([`fluidcraft::parts::planning`]). The study makes each variant's
/// geometry when it runs it.
pub fn variant_session(base: &Session, params: &[Parameter], v: &Variant) -> Result<Session, String> {
    variant(&Base::of(base), params, v, false)
}

/// A session for one variant. With `make_parts`, a variant that changes part values gets its
/// geometry made from them (a parametric part is rebuilt by SolidCraft). A value the case has
/// already changes nothing.
fn variant(base: &Base, params: &[Parameter], v: &Variant, make_parts: bool) -> Result<Session, String> {
    let make = || -> Result<Session, String> {
        let mut s = base.session();
        let set: Vec<(&Parameter, &Setting)> = params.iter().zip(&v.values).filter(|(p, v)| input(&base.case, &p.key, None).is_ok_and(|i| i.now.as_ref() != Some(v))).collect();
        // the geometry first: the automatic choices the settings refresh follow the part's size
        let mut kept = None;
        let mut parts = false;
        for (p, v) in &set {
            let (part, var) = match of(&base.case, &p.key)? {
                Of::Value(part, var) => (part, var),
                Of::File(part) => (part, "file"),
                _ => continue,
            };
            // the case's one STL file becomes a part of its own, as where it is moved by hand
            if s.case.tunnel.parts.is_empty() {
                if var == "file" && v.words().to_lowercase().ends_with(".stl") && set.iter().all(|(q, _)| q.key == p.key || !q.key.starts_with(&format!("{part}/"))) {
                    // another file in place of the one it has: the same as importing it
                    let Setting::Text(file) = v else { continue };
                    s.import_stl(Path::new(file), true)?;
                    continue;
                }
                stl_part_placeable(&s.case)?;
                let own = stl_part(part, &s.case.tunnel.stl, s.case.tunnel.scale);
                kept = Some((own.clone(), s.case.setup.parts.by_name(part).map(|p| p.surfaces.clone())));
                s.case.tunnel.parts.push(own);
            }
            let q = s.case.tunnel.parts.iter_mut().find(|q| q.name == part).ok_or_else(|| format!("there is no part \"{part}\""))?;
            match (var, v, &mut q.source) {
                ("file", Setting::Text(path), PartSource::Discrete { file, .. }) => *file = path.into(),
                ("file", ..) => return Err(format!("part \"{part}\" is not read from a file")),
                _ => q.set(var, &plain(v))?,
            }
            parts = true;
        }
        if parts && make_parts {
            s.remake_part()?;
        }
        if let Some((own, was)) = kept {
            crate::commands::kept_surface_follows(&mut s, &own, was);
        }
        // then the numbers, and last the fidelity: it sizes the mesh for what the case is then
        let mut settings = serde_json::Map::new();
        for (p, v) in &set {
            let run = |s: &mut Session, id: &str, with: serde_json::Value| execute(s, id, with).map(drop).map_err(|e| e.message);
            match of(&base.case, &p.key)? {
                Of::Set(k) => {
                    let one = Variant { id: String::new(), values: vec![(*v).clone()] }.settings(std::slice::from_ref(*p));
                    settings.extend(one.into_iter().map(|(_, v)| (k.to_string(), v)));
                }
                Of::Parameter(name) => {
                    let unit = if p.unit == "°" { "deg" } else { &p.unit };
                    run(&mut s, "parameter.set", json!({"name": name, "value": format!("{} {unit}", plain(v)).trim()}))?;
                }
                Of::Number(node, field) => {
                    let si = v.number().map(|x| units::to_si(x, &p.unit).unwrap_or(x)).ok_or_else(|| format!("{}: {} is not a number", p.key, v.words()))?;
                    run(&mut s, "value.bind", json!({"node": node, "field": field, "expression": si.to_string()}))?;
                    // the number stays; it need not follow anything
                    let (n, f) = crate::parameters::canonical(&s.case, node, field)?;
                    s.case.bindings.retain(|b| !b.is_at(&n, &f));
                }
                _ => {}
            }
        }
        if !settings.is_empty() {
            execute(&mut s, "case.set", serde_json::Value::Object(settings)).map_err(|e| e.message)?;
        }
        if let Some((_, v)) = set.iter().find(|(p, _)| p.key == FIDELITY) {
            execute(&mut s, "case.level", json!({"level": v.words().to_lowercase()})).map_err(|e| e.message)?;
        }
        s.case.sync_setup();
        s.refresh_auto();
        Ok(s)
    };
    // a plan makes no part: a SolidCraft design rebuilt for each variant's values would take
    // seconds at every change of the plan (Studio plans at every edit of the study's table)
    if make_parts {
        make()
    } else {
        fluidcraft::parts::planning(make)
    }
}

/// Lay out the variants of a study of the session's case.
pub fn plan(params: &mut [Parameter], d: Design, s: &Session) -> Result<Vec<Variant>, String> {
    check(params, s)?;
    design(params, d)
}

/// What a variant takes to run, as far as it can be told before.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Cost {
    pub cells: Option<usize>,
    /// Between the earliest it can end and the latest, s. Both are what it likely takes, where a run of the case tells
    /// ([`Session::settled_like`]).
    pub seconds: Option<(f64, f64)>,
}

/// A variant as `study.plan` tells about it.
pub struct Planned {
    /// Its case with a session around it, or why it cannot be made.
    pub session: Result<Session, String>,
    /// Why it cannot run; none when it can.
    pub cannot: Option<String>,
    /// It hardly fits in the computer's memory, in words.
    pub tight: Option<String>,
    /// It has the set-up of the case as it is.
    pub is_the_case: bool,
    /// The run the case has of it already.
    pub run: Option<u32>,
    /// Some of the case's reports were made or changed after that run, and get their values from what it saved.
    pub to_read: bool,
    /// The run of it that ended before it had its values, and the step the variant goes on from.
    pub goes_on: Option<(u32, u64)>,
    /// Its part has been made, so what `run` says is certain. A run of a part that has not been made had
    /// the same parts from the same files; the study looks again when it has made them.
    pub made: bool,
    pub cost: Cost,
}

/// Look at variant `v` before it runs: whether it can, what it costs, and whether the case has a
/// run of it. `before`: the case's runs, newest first ([`runs_before`]).
pub fn look_at(s: &Session, params: &[Parameter], v: &Variant, before: &[Arc<CaseRun>]) -> Planned {
    let session = variant_session(s, params, v);
    let vs = match &session {
        Ok(vs) => vs,
        Err(e) => {
            let cannot = Some(e.clone());
            return Planned { cannot, tight: None, session, is_the_case: false, run: None, to_read: false, goes_on: None, made: false, cost: Cost::default() };
        }
    };
    let mut cannot = vs.missing_for_run().or_else(|| vs.case.check().into_iter().find(|i| i.error).map(|i| i.message));
    let is_the_case = same_case(&vs.case, &s.case);
    // (the shape of a part that has not been made is not known)
    let made = has_its_part(vs, s);
    let (run, to_read, goes_on) = match there(vs, before, made) {
        Some(There::Done(r)) => (Some(r.run), false, None),
        Some(There::Flow(r)) => (Some(r.run), true, None),
        Some(There::Begun(r, from)) => (None, false, Some((r.run, from.step))),
        None => (None, false, None),
    };
    let mesh = vs.case.solver.method.is_fv().then(|| crate::mesh::status(&vs.case, vs.case_path.as_deref(), vs.part_box(), &vs.case.solver.mesh).ok()).flatten();
    // a variant too large for the memory would stop the study when its turn has come, hours into it
    let tight = match vs.run_memory_issue(mesh.as_ref()).filter(|_| cannot.is_none() && run.is_none()) {
        Some(i) if i.is_error() => {
            cannot = Some(i.message);
            None
        }
        i => i.map(|i| i.message),
    };
    let own = vs.fv_estimate_alone(mesh.as_ref()).map(|e| {
        // (the runs are those of the case, not of a session that was made for one variant)
        let like = s.settled_like(&vs.case, e.cells);
        e.with_like(like)
    });
    // (the time of one step tells how much of it has been done)
    let (cells, time, step) = match (vs.estimate(), own) {
        (Some(e), _) => (Some(e.cells), e.seconds.map(|s| (s, s)), e.seconds.zip(e.steps).map(|(t, n)| t / n.max(1) as f64)),
        (_, Some(e)) => {
            let likely = e.like.as_ref().map(|l| (l.seconds, l.seconds));
            (Some(e.cells), likely.or_else(|| e.seconds.map(|most| (e.seconds_at_least.unwrap_or(most), most))), e.seconds_per_step)
        }
        _ => (None, None, None),
    };
    let done = goes_on.zip(step).map_or(0.0, |((_, n), t)| n as f64 * t);
    let cost = Cost { cells, seconds: time.map(|(least, most)| ((least - done).max(0.0), (most - done).max(0.0))) };
    Planned { cannot, tight, is_the_case, run, to_read, goes_on, made, cost, session }
}

/// Whether the part of `vs`, a variant of the case of `s` whose own part is not made ([`variant_session`]), is the one `s` has.
fn has_its_part(vs: &Session, s: &Session) -> bool {
    vs.case.tunnel.parts == s.case.tunnel.parts && vs.case.tunnel.stl == s.case.tunnel.stl
}

fn same_case(a: &Case, b: &Case) -> bool {
    let of = |c: &Case| {
        let mut c = c.clone();
        c.sync_setup();
        c
    };
    of(a) == of(b)
}

/// The case's runs that were made by this version and have their values from the start of the flow, newest
/// first: what a study may take a variant's values from, or go on with.
pub fn runs_before(s: &Session) -> Vec<Arc<CaseRun>> {
    let runs = s.runs_of_case();
    runs.iter().rev().filter_map(|(n, d)| runs::stored(s, *n, d).ok()).filter(|r| r.whole() && r.of_this_version()).collect()
}

/// What the case has of a variant before it runs.
enum There {
    /// A run that has the answer, with a value of each of its reports.
    Done(Arc<CaseRun>),
    /// A run that ended with the flow of the answer. Some of the reports were made or changed since, and have their values in
    /// it ([`CaseRun::read_for`]).
    Flow(Arc<CaseRun>),
    /// One that came part of the way, and the restart file to go on from.
    Begun(Arc<CaseRun>, RestartFile),
}

/// What there is of the variant `vs` among the runs `before`, newest first. `made`: its part has been made. One whose part has
/// not is held against the runs that had the same parts, made from files that have not been written since.
fn there(vs: &Session, before: &[Arc<CaseRun>], made: bool) -> Option<There> {
    let had: Vec<(&Arc<CaseRun>, Files)> = if made {
        let files = vs.files();
        before.iter().map(|r| (r, files.clone())).collect()
    } else {
        let parts = parts_read(&vs.case);
        let written = parts.iter().filter_map(|p| file_of(&p.source)).map(|f| std::fs::metadata(f).and_then(|m| m.modified()).ok()).collect::<Option<Vec<_>>>()?;
        let since = |r: &CaseRun| written.iter().any(|t| *t > std::time::UNIX_EPOCH + Duration::from_millis(r.manifest.started_ms));
        let others = runs::other_files(&vs.case);
        let same = before.iter().filter(|r| parts_read(&r.case) == parts && !since(r));
        same.map(|r| (r, Files { shape: r.manifest.shape.clone(), others: others.clone() })).collect()
    };
    // one that has settled, and otherwise the one that came farthest; of those that are alike one that has the values, and then
    // the newest
    let answered = had.iter().filter_map(|(r, files)| Some((*r, answers(r, vs, files)?)));
    if let Some((r, has)) = answered.min_by_key(|(r, has)| (!r.settled(), std::cmp::Reverse(r.manifest.steps), *has == Has::Flow)) {
        return Some(match has {
            Has::Values => There::Done(r.clone()),
            Has::Flow => There::Flow(r.clone()),
        });
    }
    let names = report_names(vs);
    let begun = had.iter().filter_map(|(r, files)| Some((*r, r.left_off(vs, files, &names)?)));
    begun.min_by_key(|(_, from)| std::cmp::Reverse(from.step)).map(|(r, from)| There::Begun(r.clone(), from))
}

fn report_names(vs: &Session) -> Vec<&str> {
    vs.case.reports.iter().map(|r| r.name.as_str()).collect()
}

/// What a run has of the answer.
#[derive(Clone, Copy, PartialEq)]
enum Has {
    /// The value of each report.
    Values,
    /// The flow that they are read from.
    Flow,
}

/// What run `r` has of the answer of `vs`, which has `files`: it had the same set-up and came as far as it should. None when
/// it has to be made again.
fn answers(r: &CaseRun, vs: &Session, files: &Files) -> Option<Has> {
    if !r.came_far_enough(vs) {
        return None;
    }
    if r.has_all_of(&vs.case) && r.had(&vs.case, files, &report_names(vs)) {
        return Some(Has::Values);
    }
    (r.had(&vs.case, files, &[]) && r.can_be_read_for(&vs.case, vs.report_context())).then_some(Has::Flow)
}

/// The case's parts, each with the full path of the file it is read from. The case's one STL file is a
/// part of its own.
fn parts_read(case: &Case) -> Vec<fluidcraft::parts::Part> {
    let mut parts: Vec<_> = part_names(case).iter().filter_map(|n| part_named(case, n)).collect();
    for p in &mut parts {
        if let PartSource::Parametric { design: f, .. } | PartSource::Discrete { file: f, .. } | PartSource::Buildings { file: f, .. } = &mut p.source {
            *f = crate::session::absolute(f);
        }
    }
    parts
}

/// The file a part is read from.
fn file_of(source: &PartSource) -> Option<&Path> {
    match source {
        PartSource::Parametric { design: f, .. } | PartSource::Discrete { file: f, .. } | PartSource::Buildings { file: f, .. } => Some(f),
        _ => None,
    }
}

// ------------------------------------------------------------------------------- the study

/// What the study is.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StudySpec {
    pub name: String,
    pub parameters: Vec<Parameter>,
    pub design: Design,
    pub senses: BTreeMap<String, Worst>,
}

impl StudySpec {
    /// It as `study.start` takes it, to be made once more.
    pub fn given(&self) -> serde_json::Value {
        json!({"parameters": self.parameters, "design": self.design, "name": self.name, "worst": self.senses})
    }
}

/// Where a study is.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct StudyProgress {
    pub spec: StudySpec,
    pub variants: Vec<Variant>,
    pub outcomes: Vec<Outcome>,
    /// "running", "finished" or "stopped".
    pub state: String,
    /// Index of the variant being run.
    #[serde(skip_deserializing)]
    pub current: Option<usize>,
    pub elapsed_s: f64,
    /// Goal → the unit of its values: the one the case keeps them in, whatever unit they are shown in
    /// ([`Session::study_to_read`]).
    pub units: BTreeMap<String, String>,
    /// The goals the case is run for ([`crate::report_table::answer`]), the first of them first.
    #[serde(default)]
    pub first: Vec<String>,
    /// What to do before one of its designs is picked, where cells this large do not tell which is best.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to_pick_one: Option<String>,
    /// What the values of a variant were read with, where its run was made before some of the case's reports were.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub read_with: BTreeMap<String, ReadWith>,
    /// What each variant was expected to take before the study began, s.
    #[serde(skip)]
    pub expected: Vec<Option<(f64, f64)>>,
    #[serde(skip)]
    pub seq: u64,
}

impl StudyProgress {
    /// The variant being run.
    pub fn running(&self) -> Option<&Variant> {
        self.variants.get(self.current?)
    }

    /// Take in what a variant gave, in the order of the variants.
    fn add(&mut self, gave: Gave) {
        let variants = &self.variants;
        if let Some(with) = gave.read_with {
            self.read_with.insert(gave.out.id.clone(), with);
        }
        self.outcomes.push(gave.out);
        self.outcomes.sort_by_key(|o| variants.iter().position(|v| v.id == o.id));
        if self.first.is_empty() {
            self.first = gave.first;
        }
    }

    /// How long the rest takes, s, at least and at most: what was expected of each variant that is
    /// left, and of them all together as much more or less as those that are done took. Until one is
    /// done, the one that runs (`now`) tells how fast it goes. None when nothing tells.
    pub fn left(&self, now: Option<Now>) -> Option<(f64, f64)> {
        if self.state != "running" {
            return None;
        }
        let out = |v: &Variant| self.outcomes.iter().find(|o| o.id == v.id);
        let done = self.variants.iter().zip(&self.expected).filter_map(|(v, e)| {
            let o = out(v).filter(|o| !o.from_before && o.state == "finished")?;
            Some((o.seconds?, (*e)?.1))
        });
        let took = done.fold((0.0, 0.0), |a, d| (a.0 + d.0, a.1 + d.1));
        // (its first steps also have the time it took to get ready)
        let pace = || {
            let n = now.filter(|n| n.done() >= 20)?;
            let most = (*self.expected.get(self.current?)?)?.1;
            (most > 0.0).then_some(n.seconds / n.done() as f64 * n.in_all()? as f64 / most)
        };
        let k = if took.1 > 0.0 { took.0 / took.1 } else { pace().unwrap_or(1.0) };
        let (mut least, mut most) = (0.0, 0.0);
        for (i, (_, e)) in self.variants.iter().zip(&self.expected).enumerate().filter(|(_, (v, _))| out(v).is_none()) {
            let (a, b) = (*e)?;
            let (mut a, mut b) = (k * if took.1 > 0.0 { b } else { a }, k * b);
            if let Some(n) = now.filter(|_| self.current == Some(i)) {
                (a, b) = ((a - n.seconds).max(0.0), b - n.seconds);
                if b <= 0.0 {
                    // longer than it should take: it can last as long as its steps
                    let to_go = n.in_all().filter(|_| n.done() > 0).map(|all| all.saturating_sub(n.done()));
                    b = to_go.map_or(0.0, |k| n.seconds / n.done() as f64 * k as f64);
                }
            }
            (least, most) = (least + a, most + b);
        }
        (most > 0.0).then_some((least, most))
    }
}

/// How far the run of a study that goes has come.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Now {
    pub step: usize,
    /// The step it began at: 0, or where the run that it goes on from ended.
    pub from: usize,
    /// The step it ends at, at the latest.
    pub last: Option<usize>,
    /// How long it has gone, s.
    pub seconds: f64,
}

impl Now {
    /// The steps it has done, and those it does at most.
    fn done(&self) -> usize {
        self.step.saturating_sub(self.from)
    }

    fn in_all(&self) -> Option<usize> {
        Some(self.last?.saturating_sub(self.from))
    }

    /// The share of its steps that it has done, 0 to 1.
    pub fn part(&self) -> f64 {
        self.in_all().filter(|n| *n > 0).map_or(0.0, |n| (self.done() as f64 / n as f64).min(1.0))
    }
}

type Shared = Arc<(Mutex<StudyProgress>, Condvar)>;

/// Where a case is kept: its file, and the folder its results go to.
#[derive(Clone, Debug, PartialEq)]
struct Place {
    case: PathBuf,
    output: PathBuf,
}

impl Place {
    fn of(s: &Session, case: &Path) -> Place {
        Place { case: case.to_path_buf(), output: s.output_dir_of(Some(case)) }
    }

    /// The file the case's latest study is kept in.
    fn study(&self) -> PathBuf {
        let name = self.name();
        let stem = name.strip_suffix(".fluidcraft.toml").or_else(|| name.strip_suffix(".toml")).unwrap_or(&name);
        self.output.join(format!("{stem}.study.json"))
    }

    fn name(&self) -> String {
        self.case.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
    }
}

pub struct StudyHandle {
    /// Tells it from any other of the program ([`StudyHandle::id`]).
    id: u64,
    shared: Shared,
    stop: Arc<AtomicBool>,
    /// The run of the variant being run.
    now: Arc<Mutex<Option<RunWatch>>>,
    /// The folders of the runs it made, and the case of the session they are of.
    made: Arc<Mutex<Vec<PathBuf>>>,
    case_no: u64,
    /// Where the case is kept, which it goes with; none for a case that has no file yet.
    keep: Arc<Mutex<Option<Place>>>,
}

impl Drop for StudyHandle {
    /// A study nobody has a hold of any more ends.
    fn drop(&mut self) {
        self.stop();
    }
}

impl StudyHandle {
    /// Start running the study on copies of `base`'s case. `planned`: each variant as it was looked at
    /// ([`look_at`]). What the case has a run of is there at once, where that is certain.
    pub fn start(base: &Session, spec: StudySpec, variants: Vec<Variant>, planned: &[Planned]) -> StudyHandle {
        let units: BTreeMap<String, String> = base.case.reports.iter().map(|r| (r.name.clone(), r.unit().to_string())).collect();
        let before = runs_before(base);
        let expected = planned.iter().map(|x| if x.run.is_some() { Some((0.0, 0.0)) } else { x.cost.seconds }).collect();
        let to_pick_one = unsure_which_is_best(&base.case, &spec.parameters).then(|| PICK_ONE.to_string());
        let mut progress = StudyProgress { spec: spec.clone(), variants: variants.clone(), state: "running".into(), units, expected, to_pick_one, ..Default::default() };
        // (what has to be read takes a moment on a large mesh)
        for (v, x) in variants.iter().zip(planned).filter(|(_, x)| x.made && !x.to_read) {
            if let Some(r) = before.iter().find(|r| Some(r.run) == x.run) {
                progress.add(outcome(v, r, &spec.parameters, true));
            }
        }
        let place = base.case_path.as_deref().map(|c| Place::of(base, c));
        let h = StudyHandle::with(progress, base.case_no, place.clone());
        let work = Work {
            // each variant's session is made when its turn comes, on the study's thread: a part
            // value may need SolidCraft to rebuild a design
            base: Base::of(base),
            before,
            params: spec.parameters,
            shared: h.shared.clone(),
            stop: h.stop.clone(),
            now: h.now.clone(),
            made: h.made.clone(),
            keep: h.keep.clone(),
            began: place,
            notify: base.notify.clone(),
        };
        std::thread::spawn(move || work.run_all(variants));
        h
    }

    fn with(progress: StudyProgress, case_no: u64, keep: Option<Place>) -> StudyHandle {
        static LAST: AtomicU64 = AtomicU64::new(0);
        let id = LAST.fetch_add(1, Ordering::Relaxed) + 1;
        StudyHandle {
            id,
            shared: Arc::new((Mutex::new(progress), Condvar::new())),
            stop: Arc::default(),
            now: Arc::default(),
            made: Arc::default(),
            case_no,
            keep: Arc::new(Mutex::new(keep)),
        }
    }

    /// A number no other study of the program has.
    pub fn id(&self) -> u64 {
        self.id
    }

    /// A study of an earlier session, as its file has it.
    fn of_before(mut progress: StudyProgress, case_no: u64, keep: Place) -> StudyHandle {
        // (the program ended before the study did)
        if progress.state == "running" {
            progress.state = "stopped".into();
        }
        StudyHandle::with(progress, case_no, Some(keep))
    }

    pub fn progress<T>(&self, f: impl FnOnce(&StudyProgress) -> T) -> T {
        f(&lock(&self.shared.0))
    }

    pub fn running(&self) -> bool {
        self.progress(|p| p.state == "running")
    }

    pub fn stop(&self) {
        self.stop.store(true, Ordering::SeqCst);
    }

    /// How far the run that goes has come.
    pub fn run_now(&self) -> Option<Now> {
        lock(&self.now).as_ref().map(|w| w.progress(|p| Now { step: p.step, from: p.first_step, last: p.total_steps, seconds: p.elapsed_s }))
    }

    /// How long the rest takes, s, at least and at most ([`StudyProgress::left`]).
    pub fn left(&self) -> Option<(f64, f64)> {
        let now = self.run_now();
        self.progress(|p| p.left(now))
    }

    /// The folders of the runs it has made, each with the case of the session it is of.
    pub(crate) fn made(&self) -> Vec<(u64, PathBuf)> {
        lock(&self.made).iter().map(|d| (self.case_no, d.clone())).collect()
    }

    /// Whether the newest run it has made is the one in `dir`, and it goes on.
    pub(crate) fn makes(&self, dir: &Path) -> bool {
        let newest = lock(&self.made).last().map(|d| crate::session::absolute(d));
        self.running() && newest == Some(crate::session::absolute(dir))
    }

    /// Wait up to `t` for the next variant to finish (or the study to end).
    pub fn wait_change(&self, t: Duration) {
        let (m, cv) = &*self.shared;
        let g = lock(m);
        let seq = g.seq;
        let _ = cv.wait_timeout_while(g, t, |p| p.seq == seq && p.state == "running");
    }
}

/// The study's own side: what it runs from, and what it tells.
struct Work {
    base: Base,
    before: Vec<Arc<CaseRun>>,
    params: Vec<Parameter>,
    shared: Shared,
    stop: Arc<AtomicBool>,
    now: Arc<Mutex<Option<RunWatch>>>,
    made: Arc<Mutex<Vec<PathBuf>>>,
    keep: Arc<Mutex<Option<Place>>>,
    /// Where the case was kept when the study began: its runs go there.
    began: Option<Place>,
    notify: Arc<dyn Fn() + Send + Sync>,
}

impl Work {
    fn update(&self, f: impl FnOnce(&mut StudyProgress)) {
        let (m, cv) = &*self.shared;
        let mut g = lock(m);
        f(&mut g);
        g.seq += 1;
        cv.notify_all();
        drop(g);
        (self.notify)();
    }

    fn run_all(self, variants: Vec<Variant>) {
        let t0 = Instant::now();
        let there: Vec<String> = lock(&self.shared.0).outcomes.iter().map(|o| o.id.clone()).collect();
        for (i, v) in variants.iter().enumerate().filter(|(_, v)| !there.contains(&v.id)) {
            if self.stop.load(Ordering::SeqCst) {
                break;
            }
            self.update(|p| {
                p.current = Some(i);
                p.elapsed_s = t0.elapsed().as_secs_f64();
            });
            // a variant that fails, also by a fault of the program, leaves the others to run
            let gave = crate::guard::attempt(|| variant(&self.base, &self.params, v, true).map(|s| self.run_one(s, v)));
            *lock(&self.now) = None;
            let gave = gave.unwrap_or_else(|e| Gave::nothing(v, e));
            self.update(|p| {
                p.add(gave);
                p.elapsed_s = t0.elapsed().as_secs_f64();
            });
            self.keep();
        }
        self.update(|p| {
            p.current = None;
            p.state = if self.stop.load(Ordering::SeqCst) { "stopped".into() } else { "finished".into() };
            p.elapsed_s = t0.elapsed().as_secs_f64();
        });
        self.keep();
    }

    /// Write the study beside the case's runs, so the case opened again has it.
    fn keep(&self) {
        let Some(place) = lock(&self.keep).clone() else { return };
        let progress = lock(&self.shared.0).clone();
        let _ = write(&place.study(), &progress);
        // the case was saved, or saved as another file, since the study began: its runs go along
        if Some(&place) != self.began.as_ref() {
            let runs: Vec<PathBuf> = lock(&self.made).iter().map(|d| crate::session::absolute(d)).collect();
            let _ = results::go_along(&place.output, &place.name(), &runs);
        }
    }

    /// Run a variant to its end, or take the run the case has of it: its values when it came to its end,
    /// and where it left off when it did not.
    fn run_one(&self, mut s: Session, v: &Variant) -> Gave {
        let from = match there(&s, &self.before, true) {
            Some(There::Done(r)) => return outcome(v, &r, &self.params, true),
            // (one whose file cannot be read, or does not have it all, is made again)
            Some(There::Flow(r)) => match r.read_for(&s.case, s.report_context()).filter(|r| r.has_all_of(&s.case)) {
                Some(r) => return Gave { read_with: Some(ReadWith::of(&r.case)), ..outcome(v, &r, &self.params, true) },
                None => None,
            },
            // (the newest of its restart files that reads back whole)
            Some(There::Begun(r, _)) => r.restarts().latest().map(|(info, ..)| info.path),
            None => None,
        };
        // what was varied goes with the run, but one that is the case as it is is its ordinary run
        s.variant = (!same_case(&s.case, &self.base.case)).then(|| words(v, &self.params));
        // one that cannot go on is made from the start
        let went_on = from.and_then(|file| self.go(&mut s, Some(file)).ok()).filter(|e| e.steps > 0 || e.state != "failed");
        let Ended { state, error, seconds, .. } = match went_on.map_or_else(|| self.go(&mut s, None), Ok) {
            Ok(e) => e,
            Err(e) => return Gave::nothing(v, e),
        };
        // Values come from the run folder (one source with reports and results.get); a session
        // that records nothing falls back to the samples in memory.
        let stored = s.run_dir.clone().and_then(|d| runs::stored(&s, folder_number(&d)?, &d).ok());
        let mut gave = match stored.or_else(|| runs::unsaved(&s).map(Arc::new)) {
            Some(run) => outcome(v, &run, &self.params, false),
            None => Gave { out: Outcome { id: v.id.clone(), ..Default::default() }, first: vec![], read_with: None },
        };
        let out = &mut gave.out;
        (out.state, out.error, out.seconds) = (state.into(), error.or(out.error.take()), Some(seconds));
        gave
    }

    /// Run the case of `s` until it ends, on from the restart file `from` when there is one.
    fn go(&self, s: &mut Session, from: Option<PathBuf>) -> Result<Ended, String> {
        s.start_run_from(from)?;
        lock(&self.made).extend(s.run_dir.clone());
        let r = s.run.as_ref().expect("started");
        let w = r.watch();
        *lock(&self.now) = Some(r.watch());
        while r.progress(|p| p.state.active()) {
            if self.stop.load(Ordering::SeqCst) {
                r.request(crate::run::RunRequest::Stop);
            }
            w.wait_end(Duration::from_millis(500));
        }
        let ended = r.progress(|p| {
            let state = match p.state {
                RunState::Finished => "finished",
                RunState::Stopped => "stopped",
                _ => "failed",
            };
            Ended { state, error: p.error.clone(), seconds: p.elapsed_s, steps: p.step.saturating_sub(p.first_step) }
        });
        s.keep_run_facts();
        Ok(ended)
    }
}

/// How a run of the study ended.
struct Ended {
    state: &'static str,
    error: Option<String>,
    seconds: f64,
    /// The steps it did.
    steps: usize,
}

/// The number of the run in folder `dir`.
fn folder_number(dir: &Path) -> Option<u32> {
    dir.file_name()?.to_str()?.parse().ok()
}

/// What a variant gave.
struct Gave {
    out: Outcome,
    /// The goals its case is run for.
    first: Vec<String>,
    /// What its values were read with, where its run was made before some of the case's reports were.
    read_with: Option<ReadWith>,
}

impl Gave {
    /// Variant `v` failed.
    fn nothing(v: &Variant, e: String) -> Gave {
        let out = Outcome { id: v.id.clone(), state: "failed".into(), error: Some(e), ..Default::default() };
        Gave { out, first: vec![], read_with: None }
    }
}

/// What run `r` gave variant `v` of a study of `params`, in the units the case keeps its reports in.
fn outcome(v: &Variant, r: &CaseRun, params: &[Parameter], from_before: bool) -> Gave {
    let m = &r.manifest;
    let reports = &r.case.reports;
    let kept = |x: &Row| Some(values_in(reports, reports.by_name(&x.name)?, &x.unit).si(runs::value(x)?));
    // (the values of a wrong flow are none to compare: one of them would be the lowest or the highest)
    let wrong = m.energy_spot.as_ref().map(|e| crate::report_table::wrong_in_words(e, false));
    let sound = |_: &&Row| wrong.is_none();
    // a run too short to tell has settled on nothing: its flow has only started
    let short = !r.rows.iter().any(|x| x.trend.is_some());
    let started = |x: &Row| short && x.samples > 0 && !constant(x) && reports.by_name(&x.name).is_some_and(|r| !r.of_the_run());
    // (a report made since has one value, which does not tell: the others do)
    let settled = r.settled();
    let moves = |x: &Row| on_its_way(x) || started(x) || x.made_after && !settled;
    let out = Outcome {
        id: v.id.clone(),
        state: m.state.clone(),
        goals: r.rows.iter().filter(sound).filter_map(|x| Some((x.name.clone(), kept(x)?))).collect(),
        error: wrong.clone(),
        run: (r.run > 0).then_some(r.run),
        folder: (r.run > 0).then(|| crate::session::absolute(&r.folder)),
        still_changing: r.rows.iter().filter(sound).filter(|x| moves(x)).map(|x| x.name.clone()).collect(),
        seconds: m.finished_ms.map(|t| t.saturating_sub(m.started_ms) as f64 / 1000.0),
        from_before,
    };
    let first = r.answer().map(|a| a.values.into_iter().map(|f| f.report).collect()).unwrap_or_default();
    Gave { out, first: force_first(first, &r.case, params), read_with: None }
}

/// The goals `first` that `case` is run for, as a study of `params` has them. One that changes how
/// large the part is, or how it stands in the flow, divides each run's coefficient by another area:
/// two can be alike where one part takes twice the force. The force goes first there.
fn force_first(first: Vec<String>, case: &Case, params: &[Parameter]) -> Vec<String> {
    let another_area = params.iter().any(|p| match of(case, &p.key) {
        Ok(Of::Set(k)) => k == WIND_FROM || k == "scale",
        Ok(Of::Value(_, var)) => !var.starts_with("translate"),
        Ok(Of::File(_)) => true,
        _ => false,
    });
    let by_it = |g: &String| matches!(case.reports.by_name(g).map(|r| &r.kind), Some(ReportKind::ForceCoefficient { reference_area: RefArea::Auto, .. }));
    let (coefficients, mut goals): (Vec<String>, Vec<String>) = first.into_iter().partition(|g| another_area && by_it(g));
    goals.extend(coefficients);
    goals
}

/// What to do before one of the designs of a study is picked, as [`runs::Beside::to_pick_one`] has it for two runs.
const PICK_ONE: &str = "To be sure which of them is best, run the study at Final";

/// Whether a study of `params` holds several designs of a part against each other, on larger cells than Final's.
fn unsure_which_is_best(case: &Case, params: &[Parameter]) -> bool {
    let design = |p: &Parameter| match of(case, &p.key) {
        Ok(Of::File(_)) => true,
        Ok(Of::Value(_, var)) => matches!(var.split('.').next(), Some("param" | "size" | "radius" | "length")),
        _ => false,
    };
    params.iter().any(design) && !params.iter().any(|p| p.key == FIDELITY) && runs::on_large_cells(case)
}

// -------------------------------------------------------------------------- kept with the case

fn write(file: &Path, p: &StudyProgress) -> Result<(), String> {
    let text = serde_json::to_string_pretty(p).map_err(|e| e.to_string())?;
    if let Some(d) = file.parent() {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    // (whole or not at all: a study is written again after every variant)
    write_atomic(file, text.as_bytes()).map_err(|e| format!("{}: {e}", file.display()))
}

impl Session {
    /// Have the case's latest study at hand: the session's own, or the one kept with its file.
    pub fn find_study(&mut self) {
        if self.study.is_some() || self.no_study == Some(self.case_no) {
            return;
        }
        let place = self.case_path.as_deref().map(|c| Place::of(self, c));
        let kept = place.and_then(|p| Some((serde_json::from_str(&std::fs::read_to_string(p.study()).ok()?).ok()?, p)));
        match kept {
            Some((progress, place)) => self.study = Some(StudyHandle::of_before(progress, self.case_no, place)),
            None => self.no_study = Some(self.case_no),
        }
    }

    /// Have the case's study go with it to the file `to`: a copy, or the file it has from now on.
    pub(crate) fn take_study_to(&mut self, to: &Path, copy: bool) {
        self.find_study();
        let place = Place::of(self, to);
        let Some(h) = self.study.as_ref().filter(|h| h.case_no == self.case_no) else { return };
        // (one that runs is written there after its next variant)
        if copy || !h.running() {
            let _ = write(&place.study(), &h.progress(|p| p.clone()));
        }
        if !copy {
            *lock(&h.keep) = Some(place);
        }
    }

    /// The session's study to be read: its inputs in the units the person prefers, its goals in those
    /// the case's reports are shown in, and each run by the number the case's output folder has for it
    /// now (a case saved in another folder has its runs there under numbers that were free).
    pub fn study_to_read(&self) -> Option<StudyProgress> {
        let mut p = self.study.as_ref()?.progress(|p| p.clone());
        (p.spec.parameters, p.variants) = to_read(&p.spec.parameters, &p.variants);
        let runs = self.runs_of_case();
        for o in &mut p.outcomes {
            let now = o.folder.as_ref().and_then(|d| runs.iter().find(|r| crate::session::absolute(&r.1) == *d)).map(|r| r.0);
            o.run = now.or(o.run);
        }
        let reports = &self.case.reports;
        for (goal, unit) in &mut p.units {
            // (a report changed to another quantity since says nothing of the study's)
            let Some(r) = reports.by_name(goal).filter(|r| r.unit() == *unit) else { continue };
            let shown = shown_as(reports, r);
            for v in p.outcomes.iter_mut().filter_map(|o| o.goals.get_mut(goal)) {
                *v = round_off(shown.of(*v));
            }
            *unit = shown.unit;
        }
        Some(p)
    }

    /// Put study `h` in place of the one the session has, whose runs stay the case's.
    pub(crate) fn new_study(&mut self, h: Option<StudyHandle>) {
        if let Some(old) = std::mem::replace(&mut self.study, h) {
            self.made_runs.extend(old.made());
        }
        self.no_study = None;
    }
}

impl Session {
    /// The runs of the session's study that can be read, each with what the study has of it and its variant. One whose values
    /// were read with reports made since has those.
    fn runs_of_study(&self) -> Vec<(Arc<CaseRun>, Outcome, Variant)> {
        let kept = self.study.as_ref().map(|h| h.progress(|p| (p.outcomes.clone(), p.variants.clone(), p.read_with.clone())));
        let Some((outcomes, variants, read_with)) = kept else { return vec![] };
        let read = |o: Outcome| {
            let v = variants.iter().find(|v| v.id == o.id)?.clone();
            let mut run = runs::stored(self, o.run?, o.folder.as_deref()?).ok()?;
            if let Some(with) = read_with.get(&o.id) {
                run = Arc::new(CaseRun { case: with.in_run(&run.case), ..CaseRun::clone(&run) });
            }
            Some((run, o, v))
        };
        outcomes.into_iter().filter_map(read).collect()
    }

    /// What was changed in the case since the runs of its study were made, besides what the study varies: the values it
    /// has are of the case as it was then. Empty where nothing was but how a run goes ([`Changed::how`]), as for the answer
    /// of a single run.
    pub fn since_study(&self) -> Vec<Changed> {
        self.beside_study().0
    }

    /// [`Session::since_study`], and the goals of the study that the case works out in another way now: at another point, by
    /// another formula.
    fn beside_study(&self) -> (Vec<Changed>, Vec<String>) {
        let none = (vec![], vec![]);
        let Some(params) = self.study.as_ref().map(|h| h.progress(|p| p.spec.parameters.clone())) else { return none };
        // the runs were made of one case, so any of them tells: the one most like the case as it is, whose part the case
        // is likely to have (nothing is known of the shape of one that would have to be made first)
        let now: Vec<Option<Setting>> = params.iter().map(|p| input(&self.case, &p.key, None).ok().and_then(|i| i.now)).collect();
        let unlike = |v: &Variant| v.values.iter().zip(&now).filter(|(v, now)| now.as_ref() != Some(*v)).count();
        let Some((run, o, v)) = self.runs_of_study().into_iter().min_by_key(|(.., v)| unlike(v)) else { return none };
        let vs = match variant_session(self, &params, &v) {
            Ok(vs) => vs,
            // (what it varies is gone from the case, or a file of it)
            Err(e) => return (vec![Changed::said(e)], vec![]),
        };
        let goals: Vec<&str> = o.goals.keys().map(String::as_str).filter(|g| self.case.reports.by_name(g).is_some()).collect();
        let (has_part, parts) = (has_its_part(&vs, self), parts_read(&vs.case));
        let files = if has_part {
            vs.files()
        } else {
            let shape = run.manifest.shape.clone().filter(|_| parts == parts_read(&run.case));
            Files { shape, others: runs::other_files(&vs.case) }
        };
        let mut changed = run.changed_in(&vs.case, &files, &goals);
        let otherwise = run.worked_out_otherwise(&vs.case, &files, &goals);
        if !has_part {
            let began = std::time::UNIX_EPOCH + Duration::from_millis(run.manifest.started_ms);
            let again = parts.iter().filter_map(|p| file_of(&p.source)).filter(|f| std::fs::metadata(f).and_then(|m| m.modified()).is_ok_and(|t| t > began));
            changed.extend(again.filter_map(|f| Some(Changed::said(format!("File \"{}\" written again", f.file_name()?.to_string_lossy())))));
        }
        if changed.iter().all(Changed::how) {
            changed.clear();
        }
        (changed, otherwise)
    }

    /// The reports that were added to the case since its study ran, or are worked out in another way now, where nothing else
    /// was changed: running it again gives the values they have.
    pub fn reports_since_study(&self) -> Option<ReportsSince> {
        let (has, count) = self.study.as_ref()?.progress(|p| (p.state != "running").then(|| (p.units.clone(), p.variants.len())))?;
        let added: Vec<String> = self.case.reports.iter().filter(|r| r.needs_run() && !has.contains_key(&r.name)).map(|r| r.name.clone()).collect();
        let (others, changed) = self.beside_study();
        if !others.is_empty() || added.is_empty() && changed.is_empty() {
            return None;
        }
        let gives = |r: &CaseRun| r.whole() && r.of_this_version() && r.came_far_enough(self) && r.can_be_read_for(&self.case, self.report_context());
        let there = self.runs_of_study().iter().filter(|(r, ..)| gives(r)).count();
        Some(ReportsSince { added, changed, runs: count - there.min(count) })
    }

    /// How fine the runs of the session's study are, where they are alike in that; of a study without a run, how fine the
    /// case is.
    pub fn fidelity_of_study(&self) -> Option<Level> {
        let mut levels = self.runs_of_study().into_iter().map(|(r, ..)| level_of(&r.case));
        let first = levels.next().unwrap_or_else(|| level_of(&self.case));
        first.filter(|_| levels.all(|l| l == first))
    }
}

/// The reports of a case that its study does not have the values of as they are now.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct ReportsSince {
    /// Those that were added since.
    pub added: Vec<String>,
    /// Those that are worked out in another way: at another point, by another formula.
    pub changed: Vec<String>,
    /// How many runs have to be made to have them. The others have them in the flow that they ended with.
    #[serde(rename = "runs_to_make")]
    pub runs: usize,
}

/// The names of reports in a line: "Side force", or "Side force" and "Lift force".
pub fn quoted(names: &[String]) -> String {
    crate::meshstudy::and(&names.iter().map(|r| format!("\"{r}\"")).collect::<Vec<_>>())
}

/// More time for the runs of a study whose values still changed when a limit of the case ended them: that
/// limit, twice as long.
#[derive(Clone, Debug, PartialEq)]
pub struct Longer {
    /// The criterion with its new limit.
    pub criterion: StopCriterion,
    /// The limit in words, as it is and as it would be: "2000 iterations", "4000 iterations".
    pub was: String,
    pub to: String,
    /// How many runs get more time then. The others have the answer already: they would end where
    /// they did, or are steady and had settled.
    pub runs: usize,
    /// Each of them goes on from where it ended. Otherwise some are made again from the start.
    pub go_on: bool,
}

impl Session {
    /// What gives the runs of the session's study that had not settled more time, where a limit on their
    /// length ended them and the case still has it.
    pub fn study_longer(&self) -> Option<Longer> {
        let outcomes = self.study.as_ref()?.progress(|p| (p.state != "running").then(|| p.outcomes.clone()))?;
        // the limit that ended a run, as the case has it still
        let limit = |o: &Outcome| {
            let folder = o.folder.as_deref()?;
            let run = runs::stored(self, o.run?, folder).ok()?;
            let ended = run.manifest.reason.as_deref()?;
            let it = self.case.stopping.by_name(ended).filter(|now| run.case.stopping.by_name(ended) == Some(*now))?.clone();
            Some((run, it))
        };
        let ended: Vec<(&Outcome, Arc<CaseRun>, StopCriterion)> = outcomes.iter().filter_map(|o| limit(o).map(|(r, c)| (o, r, c))).collect();
        let now = ended.iter().find(|(o, _, c)| !o.still_changing.is_empty() && twice(&c.kind).is_some()).map(|x| &x.2)?;
        let criterion = StopCriterion { kind: twice(&now.kind)?, ..now.clone() };
        let kind = self.case.solver.method.run_kind();
        let words = |c: &StopCriterion| c.kind.describe_for(kind);
        let short: Vec<&CaseRun> = ended.iter().filter(|(o, _, c)| c == now && (kind != RunKind::Steady || !o.still_changing.is_empty())).map(|x| &*x.1).collect();
        let go_on = short.iter().all(|r| r.whole() && r.of_this_version() && !r.restarts().list().is_empty());
        Some(Longer { was: words(now), to: words(&criterion), runs: short.len(), go_on, criterion })
    }
}

/// A limit on how long a run goes, for one twice as long.
fn twice(limit: &StopKind) -> Option<StopKind> {
    Some(match limit {
        StopKind::Steps { steps } => StopKind::Steps { steps: 2 * steps },
        StopKind::PhysicalTime { seconds } => StopKind::PhysicalTime { seconds: 2.0 * seconds },
        StopKind::FlowThroughs { passes } => StopKind::FlowThroughs { passes: 2.0 * passes },
        _ => return None,
    })
}

/// How long something takes that takes `least` to `most` seconds: "about 12 min", "5 to 20 min", "at
/// most 40 s".
pub fn time_words((least, most): (f64, f64)) -> String {
    let (a, b) = (duration(least), duration(most));
    match (a.split_once(' '), b.split_once(' ')) {
        _ if least <= 0.0 && most > 0.0 => format!("at most {b}"),
        _ if a == b => format!("about {b}"),
        (Some((n, unit)), Some((_, u))) if unit == u => format!("{n} to {b}"),
        _ => format!("{a} to {b}"),
    }
}

/// Grid uncertainty of every goal from a study of the case that varies `cells` (the lattice resolution)
/// and nothing else. The representative cell size of a variant is 1/cells; LBM is second
/// order in space and time together, so the formal order is 2.
pub fn grid_uncertainty(s: &Session) -> Result<Vec<Estimate>, String> {
    let h = s.study.as_ref().ok_or("the case has no study")?;
    let ci = h.progress(|p| p.spec.parameters.iter().position(|x| x.key == "cells"));
    let ci = ci.ok_or("the study does not vary `cells`: run one with three or more grid resolutions")?;
    let p = s.study_to_read().expect("it has one");
    let params = &p.spec.parameters;
    let others_fixed = (0..params.len()).filter(|&i| i != ci).all(|i| p.variants.iter().all(|v| v.values[i] == p.variants[0].values[i]));
    if !others_fixed {
        return Err("the study varies more than `cells`; an uncertainty estimate needs a grid family with everything else fixed".into());
    }
    let done: Vec<(f64, &Outcome)> = p
        .variants
        .iter()
        .filter_map(|v| p.outcomes.iter().find(|o| o.id == v.id && o.state == "finished" && o.error.is_none()).and_then(|o| Some((1.0 / v.values[ci].number()?, o))))
        .collect();
    if done.len() < 3 {
        return Err(format!("{} finished grids; three are needed", done.len()));
    }
    let mut names: Vec<&String> = done.iter().flat_map(|(_, o)| o.goals.keys()).collect();
    names.sort();
    names.dedup();
    Ok(names
        .into_iter()
        .map(|g| {
            let pts: Vec<(f64, f64)> = done.iter().filter_map(|(h, o)| o.goals.get(g).map(|v| (*h, *v))).collect();
            crate::meshstudy::judged(&s.case, fluidcraft_report::uncertainty::estimate(g, p.units.get(g).map_or("", |u| u.as_str()), &pts, None, 2.0))
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A study that holds designs of a part against each other asks for Final, where its cells are larger. One of the speed
    /// or of how the part stands does not, nor one that tries the fidelities.
    #[test]
    fn designs_on_large_cells_ask_for_final() {
        let mut s = Session::default();
        execute(&mut s, "case.new", json!({})).unwrap();
        execute(&mut s, "parts.add", json!({"name": "Plate", "source": {"type": "box", "size": [1.0, 0.1, 0.5]}})).unwrap();
        let asks = |s: &Session, keys: &[&str]| {
            let params: Vec<Parameter> = keys.iter().map(|k| Parameter { key: k.to_string(), label: String::new(), unit: String::new(), values: Values::List(vec![]) }).collect();
            unsure_which_is_best(&s.case, &params)
        };
        for level in ["draft", "standard"] {
            execute(&mut s, "case.level", json!({ "level": level })).unwrap();
            assert!(asks(&s, &["Plate/size.x"]) && asks(&s, &["speed", "Plate/size.y"]), "{level}");
            assert!(!asks(&s, &["speed"]) && !asks(&s, &["Plate/rotate.y"]) && !asks(&s, &["Plate/translate.z"]), "{level}");
            assert!(!asks(&s, &["Plate/size.x", FIDELITY]), "{level}");
        }
        execute(&mut s, "case.level", json!({"level": "final"})).unwrap();
        assert!(!asks(&s, &["Plate/size.x"]));
    }
}
