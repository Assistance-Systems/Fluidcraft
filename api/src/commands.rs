//! Every operation on a [`Session`] as a command with a stable id, JSON parameters and a JSON
//! Schema for them. Studio, scripts and the MCP server all go through [`execute`], so a
//! person and an agent can do exactly the same things.
//!
//! The case's object edits (`report.add`, `object.rename`, `solver.set`, …) are the
//! [`Edit`] values the simulation tree's menus make; each is a command here too, with the
//! schema derived from the type.

use crate::run::{Plane, RunState};
use crate::session::Session;
use fluidcraft::model::TemplateInputs;
use fluidcraft_case::setup::SetupEdit;
use fluidcraft_case::units::{Dim, Quantity};
use fluidcraft::case::{Basis, Case, Edit, Kind, MeshKind, Monitor, MeshSpec, Report, RunKind, Scene, SolverMethod, StopCriterion, StopKind};
use fluidcraft::solver::Collision;
use fluidcraft::tunnel::{level_cells, level_grids, memory_of, InitMode, PrecursorOpts, RefineOpts, MOST_DISTURBANCE};
use schemars::JsonSchema;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use serde_json::{json, Map, Value};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::time::Duration;

/// A failed command. `code` is one of `unknown_command`, `bad_params`, `state`, `io`, `internal` (a
/// fault of FluidCraft itself).
#[derive(Debug, Clone, Serialize)]
pub struct ApiError {
    pub code: &'static str,
    pub message: String,
}

impl std::fmt::Display for ApiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for ApiError {}

pub(crate) fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}

fn state(m: impl Into<String>) -> ApiError {
    ApiError { code: "state", message: m.into() }
}

pub(crate) fn state_error(m: impl Into<String>) -> ApiError {
    state(m)
}

pub(crate) fn io(m: impl Into<String>) -> ApiError {
    ApiError { code: "io", message: m.into() }
}

/// A PNG picture a command produced.
#[derive(Clone, Debug)]
pub struct Png {
    pub width: usize,
    pub height: usize,
    pub bytes: Vec<u8>,
}

impl Png {
    pub fn encode(im: &fluidcraft::output::Image) -> Png {
        let mut bytes = vec![];
        {
            let mut enc = png::Encoder::new(&mut bytes, im.w as u32, im.h as u32);
            enc.set_color(png::ColorType::Rgb);
            enc.set_depth(png::BitDepth::Eight);
            let mut w = enc.write_header().expect("png header");
            w.write_image_data(&im.rgb).expect("png data");
        }
        Png { width: im.w, height: im.h, bytes }
    }
}

/// What a command returns: a JSON result and any pictures.
#[derive(Clone, Debug, Default)]
pub struct Output {
    pub json: Value,
    pub images: Vec<Png>,
}

impl From<Value> for Output {
    fn from(json: Value) -> Output {
        Output { json, images: vec![] }
    }
}

type Runner = Box<dyn Fn(&mut Session, Value) -> Result<Output, ApiError> + Send + Sync>;

pub struct CommandSpec {
    pub id: &'static str,
    /// What the command does, written for a person or an agent choosing it.
    pub summary: String,
    /// True when the command only reads (no change to the case or the run).
    pub read_only: bool,
    /// True when it changes the case only (not a file, a run or the history), so `case.batch`
    /// can take it back whole when a later step fails.
    pub batch: bool,
    schema: Value,
    run: Runner,
}

impl CommandSpec {
    /// JSON Schema (2020-12) of the parameters: always an object schema.
    pub fn input_schema(&self) -> &Value {
        &self.schema
    }

    /// Run it, when it has every name in `params`: a misspelled one is an error, not a setting
    /// left out without a word ([`crate::names`]).
    fn call(&self, s: &mut Session, mut params: Value) -> Result<Output, ApiError> {
        // an edit sent whole, as Studio does and the scripts it saves have it, names its command too
        if params.get("command").and_then(Value::as_str).and_then(find).is_some_and(|c| c.id == self.id) {
            params.as_object_mut().and_then(|p| p.remove("command"));
        }
        let r = match crate::names::unknown(&self.schema, &params) {
            Some(e) => Err(bad(format!("{}: {e}", self.id))),
            None => (self.run)(s, params),
        };
        r.map_err(|e| match crate::names::meant(&s.case, &e.message) {
            Some(hint) => ApiError { message: e.message + &hint, ..e },
            None => e,
        })
    }
}

/// Why what a command was given cannot be read, in serde's words. A text with a unit where a number
/// goes ("12 mm") is told as the number it is in SI units, which is what a command takes.
fn misread(e: &serde_json::Error) -> String {
    let words = e.to_string();
    let text = words.split_once("invalid type: string \"").and_then(|(_, rest)| rest.split_once("\", expected f")).map(|(text, _)| text.trim());
    // (an angle is in degrees in some commands and in radians in others: the schema says which)
    let q = text.and_then(|t| Quantity::parse(t).ok()).filter(|q| q.dim != Dim::NONE && q.dim != Dim::ANGLE);
    match (text, q) {
        (Some(text), Some(q)) => format!("{words}: give the number alone, and in SI units {text} is {} {}", format!("{:.8e}", q.si).parse().unwrap_or(q.si), q.dim.si_unit()),
        _ => words,
    }
}

fn schema_of<P: JsonSchema>() -> Value {
    serde_json::to_value(schemars::schema_for!(P)).unwrap_or(json!({"type": "object"}))
}

pub(crate) fn cmd<P: DeserializeOwned + JsonSchema + 'static>(id: &'static str, read_only: bool, summary: &str, f: fn(&mut Session, P) -> Result<Output, ApiError>) -> CommandSpec {
    CommandSpec {
        id,
        summary: summary.into(),
        read_only,
        batch: false,
        schema: schema_of::<P>(),
        run: Box::new(move |s, v| {
            let v = if v.is_null() { json!({}) } else { v };
            let p: P = serde_json::from_value(v).map_err(|e| bad(format!("{id}: {}", misread(&e))))?;
            f(s, p)
        }),
    }
}

type EnumRunner = fn(&mut Session, &'static str, Value) -> Result<Output, ApiError>;

/// One command per variant of a `#[serde(tag = "command")]` enum, its schema cut from the enum's.
fn enum_commands(root: Value, note: &str, default_summary: fn(&str) -> &'static str, run: EnumRunner) -> Vec<CommandSpec> {
    let defs = root.get("$defs").cloned();
    let variants = root.get("oneOf").and_then(Value::as_array).cloned().unwrap_or_default();
    let mut out = vec![];
    for mut v in variants {
        let Some(id) = v.pointer("/properties/command/const").and_then(Value::as_str).map(str::to_string) else { continue };
        let id: &'static str = Box::leak(id.into_boxed_str());
        if let Some(p) = v.get_mut("properties").and_then(Value::as_object_mut) {
            p.remove("command");
        }
        if let Some(r) = v.get_mut("required").and_then(Value::as_array_mut) {
            r.retain(|x| x != "command");
        }
        let summary = v.get("description").and_then(Value::as_str).map(str::to_string).unwrap_or_else(|| default_summary(id).into());
        let mut schema = Map::new();
        schema.insert("$schema".into(), json!("https://json-schema.org/draft/2020-12/schema"));
        for (k, val) in v.as_object().cloned().unwrap_or_default() {
            schema.insert(k, val);
        }
        if let Some(Value::Object(d)) = &defs {
            let used = reachable(&Value::Object(schema.clone()), d);
            if !used.is_empty() {
                schema.insert("$defs".into(), Value::Object(used));
            }
        }
        schema.insert("additionalProperties".into(), json!(false));
        out.push(CommandSpec {
            id,
            summary: format!("{summary} {note}"),
            read_only: false,
            batch: true,
            schema: Value::Object(schema),
            run: Box::new(move |s, v| {
                let mut m = match v {
                    Value::Object(m) => m,
                    Value::Null => Map::new(),
                    _ => return Err(bad(format!("{id}: parameters must be an object"))),
                };
                m.insert("command".into(), json!(id));
                run(s, id, Value::Object(m))
            }),
        });
    }
    out
}

/// One command per [`Edit`] variant.
fn edit_commands() -> Vec<CommandSpec> {
    enum_commands(
        schema_of::<Edit>(),
        "Applies to the case's object tree, as the simulation tree's menus in Studio do; a running case takes new stopping criteria and reports at once.",
        edit_summary,
        |s, id, v| {
            let mut e: Edit = serde_json::from_value(v.clone()).map_err(|e| bad(format!("{id}: {}", misread(&e))))?;
            if let Edit::AddStop { criterion } = &mut e {
                let run = s.case.solver.method.run_kind();
                // a steady run counts iterations, so does a window that does not say what it counts
                if let (RunKind::Steady, None, StopKind::Asymptotic { basis, .. }) = (run, v.pointer("/criterion/basis"), &mut criterion.kind) {
                    *basis = Basis::Iterations;
                }
                // a convergence criterion without its window or tolerance gets the run's defaults
                criterion.kind = criterion.kind.clone().with_defaults(run, s.timing().map(|t| t.1));
            }
            if let Edit::AddMesh { mesh } = &mut e {
                no_layers_if_asked(mesh, &v["mesh"]);
            }
            // a surface statistic keeps its field's unit
            if let Edit::AddReport { report } = &mut e {
                crate::surface_reports::complete(&s.case, report, None).map_err(bad)?;
            }
            if let Edit::AddScene { scene } = &mut e {
                crate::scenes::name_surfaces(&s.case, scene);
            }
            // a turbulence model the command names is your pick; without one the solver's stays
            let model = v.pointer("/method/turbulence").is_some_and(|t| !t.is_null());
            if let (Edit::SetSolver { method: SolverMethod::FvRans { turbulence, .. } }, SolverMethod::FvRans { turbulence: now, .. }, false) =
                (&mut e, &s.case.solver.method, model)
            {
                *turbulence = *now;
            }
            // the inlets and the standard reports follow the mesh, which is said
            let another_mesh = matches!(e, Edit::UseMesh { .. } | Edit::SetSolver { .. } | Edit::Delete { kind: Kind::Mesh, .. });
            let before = another_mesh.then(|| s.case.clone());
            let switched = matches!(e, Edit::SetSolver { .. });
            let mut t = s.apply(e).map_err(bad)?;
            if switched {
                if model {
                    s.case.pick_the_solvers_turbulence();
                }
                // the reply names the model the run has: an automatic one follows the flow
                s.refresh_auto();
                t.name = s.case.solver_in_words();
            }
            let mut r = json!({"touched": t, "issues": issues(s)});
            if let Some(notes) = before.map(|b| s.case.followed_the_mesh(&b)).filter(|n| !n.is_empty()) {
                r["notes"] = json!(notes);
            }
            Ok(r.into())
        },
    )
}

/// One command per [`SetupEdit`] variant (physics, regions, boundaries, bodies, …).
fn setup_commands() -> Vec<CommandSpec> {
    let mut commands = enum_commands(
        schema_of::<SetupEdit>(),
        "Changes the setup (what is simulated). Physics dependencies are applied and listed in `changes` with the reason.",
        |_| "Change the setup.",
        |s, id, v| {
            // acoustics.set changes the far-field noise settings it is given and keeps the rest
            let v = if id == "acoustics.set" { crate::acoustics::merged(s, v) } else { v };
            // so do ventilation.set and comfort.set with the ventilation and comfort settings
            let v = crate::ventilation::merged(s, id, v);
            // and broadband_noise.set with the broadband noise sources
            let v = crate::broadband::merged(s, id, v);
            // and solar.set and boundary.solar with the solar load and the walls' values
            let v = crate::solar::merged(s, id, v);
            // a number given as a table ({"table": {...}}): its value at time 0, and the edit
            // that makes it follow the table
            let mut v = v;
            let follow = crate::given::split(s, id, &mut v)?;
            let mut e: SetupEdit = serde_json::from_value(v).map_err(|e| bad(format!("{id}: {}", misread(&e))))?;
            crate::given::check(s, &mut e)?;
            // an inlet with nothing else to take its speed from takes a wind tunnel's, and one that is to give
            // its flow another way what it brings now
            if let SetupEdit::SetBoundaryType { region, name, surface, case_speed, brings, .. } = &mut e {
                *case_speed = (!crate::setupedit::is_setup_case(&s.case.setup)).then_some(s.case.tunnel.speed);
                let first = s.case.setup.regions.get(0).filter(|r| r.name == *region);
                *brings = first.and_then(|r| r.boundaries.by_name(name)).and_then(|b| match surface {
                    Some(one) => s.case.inflow_through(b, one),
                    None => s.case.inflow(b),
                });
            }
            // a profile file given relative is taken from the case file's folder (a case file
            // writes it relative again when it lies beside it)
            if let SetupEdit::SetBoundaryProfile { profile: Some(p), .. } = &mut e {
                if let Some(base) = s.case_path.as_deref().and_then(std::path::Path::parent) {
                    p.resolve(base);
                }
            }
            // the setup's parts of a tunnel made of parts are the tunnel's
            if !s.case.tunnel.parts.is_empty() && matches!(e, SetupEdit::AddPart { .. } | SetupEdit::Delete { kind: fluidcraft_case::setup::SetupKind::Part, .. }) {
                return Err(bad(format!("this wind tunnel is made of parts and its setup has a part for each: add or delete one with parts.add or parts.delete, not {id}")));
            }
            // a boundary split into one per surface: its bound numbers follow each piece
            let split = match &e {
                SetupEdit::SplitBoundary { region, name } => {
                    s.case.setup.regions.by_name(region).map(|r| (region.clone(), name.clone(), r.boundaries.iter().map(|b| b.name.clone()).collect::<Vec<_>>()))
                }
                _ => None,
            };
            // the fluid goes inside the parts, or back around them
            let turned = crate::inside::before(s, &e)?;
            let lifts = lifts_without_gravity(&s.case, &e);
            let (had, heated) = (s.case.reports.clone(), crate::scenes::heated(&s.case));
            let opening = match &e {
                SetupEdit::SetBoundaryType { region, surface: Some(one), .. } => Some((region.clone(), one.clone())),
                _ => None,
            };
            let mut d = s.case.setup.apply(e).map_err(bad)?;
            if let Some(f) = follow {
                s.case.setup.apply(f).map_err(bad)?;
            }
            if let Some((region, name, before)) = split {
                let node = |b: &str| fluidcraft_case::issue::NodePath::new(&["regions", &region, b]).0;
                let pieces: Vec<String> = s.case.setup.regions.by_name(&region).map(|r| r.boundaries.iter().filter(|b| !before.contains(&b.name)).map(|b| node(&b.name)).collect()).unwrap_or_default();
                s.case.split_binding_nodes(&node(&name), &pieces);
            }
            if let Some((node, change)) = opening.and_then(|(region, one)| crate::inside::named_as_it_is(&mut s.case, &region, &one)) {
                d.node = node;
                d.changes.push(change);
            }
            if let Some(p) = lifts.and_then(|i| s.case.setup.physics.get_mut(i)) {
                p.gravity = Some(fluidcraft_case::setup::STANDARD_GRAVITY);
                let (value, reason) = ("9.81 m/s² down".into(), "warm fluid rises only where there is gravity".into());
                d.changes.push(fluidcraft_case::setup::Change { field: "gravity".into(), value, reason });
            }
            s.case.sync_solver_from_physics();
            s.push_criteria();
            let mut out = json!({"node": d.node, "changes": d.changes});
            let mut told = turned.map(|told| crate::inside::after(s, told, &mut out)).unwrap_or_default();
            // what the case is asked for and shows follows the openings and the heat
            s.case.fit_reports();
            told.extend(s.case.reports_moved(&had.0));
            told.extend(crate::scenes::follow_the_heat(&mut s.case, heated));
            if !told.is_empty() {
                out["notes"] = json!(told);
            }
            out["issues"] = issues(s);
            Ok(out.into())
        },
    );
    // a parameter that the command layer turns into the place and time zone of the sun
    if let Some(p) = commands.iter_mut().find(|c| c.id == "solar.set").and_then(|c| c.schema["properties"].as_object_mut()) {
        p.insert("city".into(), json!({"type": "string", "description": "Put the sun over this city (solar.cities lists them): its latitude, longitude and time zone."}));
    }
    commands
}

/// The physics that `e` switches buoyancy on in while it has no gravity, by its place in the case.
fn lifts_without_gravity(c: &fluidcraft::case::Case, e: &SetupEdit) -> Option<usize> {
    let SetupEdit::SetEnergy { physics, energy: Some(on) } = e else { return None };
    let i = c.setup.physics.find(physics)?;
    let p = c.setup.physics.get(i)?;
    let had = p.energy.as_ref().is_some_and(|e| e.buoyancy);
    (on.buoyancy && !had && p.gravity.is_none()).then_some(i)
}

/// The definitions `v` refers to (through `#/$defs/…`), directly or through each other.
fn reachable(v: &Value, defs: &Map<String, Value>) -> Map<String, Value> {
    fn refs(v: &Value, out: &mut Vec<String>) {
        match v {
            Value::Object(m) => {
                if let Some(r) = m.get("$ref").and_then(Value::as_str).and_then(|r| r.strip_prefix("#/$defs/")) {
                    out.push(r.to_string());
                }
                m.values().for_each(|x| refs(x, out));
            }
            Value::Array(a) => a.iter().for_each(|x| refs(x, out)),
            _ => {}
        }
    }
    let mut todo = vec![];
    refs(v, &mut todo);
    let mut used = Map::new();
    while let Some(n) = todo.pop() {
        if used.contains_key(&n) {
            continue;
        }
        if let Some(d) = defs.get(&n) {
            refs(d, &mut todo);
            used.insert(n, d.clone());
        }
    }
    used
}

fn edit_summary(id: &str) -> &'static str {
    match id {
        "mesh.add" => "Add a mesh (an LBM lattice, or a polyhedral FV mesh).",
        "stopping.add" => "Add a stopping criterion: physical time, flow-throughs, steps (iterations of a steady run), wall-clock time, a report that has converged (`{\"type\": \"asymptotic\", \"report\": \"Cd\"}`: without `window` and `tolerance` the run's defaults, within 0.2 % over 100 iterations from iteration 200 on a steady run, within 1 % over half a flow-through after the first on a run in time; `basis` says what `window` and `start` count, `time` (s) or `iterations`, which steady runs count), a report below or above a value (`{\"type\": \"report_limit\", \"report\": \"Cd\", \"value\": 0.3, \"above\": false}`), a report's standard deviation over its last `samples` at most `below` (`standard_deviation`, relative to its mean with `relative`), a report's relative change from sample to sample at most `below` over its last `samples` (`relative_change`), these three from `start` on (as `basis` counts it), or a residual limit (`{\"type\": \"residual\", \"below\": 1e-5}`, all equations or those in `equations`, steady runs). Without a name it takes its kind's (\"Residual limit\", \"Maximum steps\", …). Steady runs ignore physical-time and flow-through criteria.",
        "report.add" => "Add a report: a force or force coefficient along a direction, or a moment or moment coefficient about an axis through a point (X, Y, Z in the part's coordinates), on the whole part or, with `surfaces`, on named surfaces only (\"Wing/*\"; the surfaces' forces add up to the force on the whole part), a point probe, or a frontal area (type frontal_area, normal [1,0,0]: the projected area of the part or its surfaces along X, Y or Z in m², from the geometry, no run needed). Coefficients divide by the part's frontal area along X unless reference_area is a number (m²) or {\"report\": name of a frontal area report}; reference_speed (m/s), reference_density (kg/m³) and, for moments, reference_length (m) are optional. A surface statistic (type surface: statistic area_average, mass_flow_average, mass_flow, volume_flow, integral, minimum, maximum, standard_deviation, uniformity_index or area; field, a name such as \"Total pressure\" or {\"name\": \"Velocity\", \"component\": \"x\"}, Pressure when left out; parts, boundaries by name or <region>/<boundary>, derived parts and mesh surfaces) and a pressure drop (type pressure_drop: from and to, boundaries, by default the inlets and the outlets; pressure total or static; weighting mass_flow or area) are computed by finite-volume runs at every sample; mass flows are positive out of the fluid, so an inlet's is negative. A statistic (type statistic: of, another report's name; statistic mean, minimum, maximum, standard_deviation, rms or sum; window \"all\", {\"last_samples\": 100}, {\"last_time\": 2.0} in s, {\"since_step\": 500} or {\"since_time\": 1.5}) is at each sample that statistic of the other report's values over the window ending there, so it plots as a running mean beside the report; average_over (a window) on any report makes its values such a running mean (Fluent: Average Over), and the Report values table then takes its mean, minimum and maximum over that window. A statistic of itself, through others or not, is refused with the loop named. An expression (type expression: expression, e.g. \"${Drag force} / ${Lift force}\" or \"${Pressure drop} / (0.5 * rho * U_inf^2)\") is worked out at every sample from other reports and the parameters, written ${Name} ($Name or bare when one word; a report wins over a parameter of the same name), with numbers with units, + - * / ^, functions, Time (s) and Step; its unit comes from what it uses (a unit given must be of that kind, and becomes its display unit), and a name that is neither, units that do not fit or a loop are refused with where and why. display_unit (\"kN\", \"kN m\", \"bar\", \"km/h\", \"cm²\", \"kg/h\", \"L/min\") shows, plots and exports its values in that unit of its own kind; they are kept in SI. A probe (type probe: at [x, y, z] in m) reads velocity, a component or pressure (quantity) or, with field, any field of the solution, a derived field or a field function (\"Turbulent kinetic energy\", {\"name\": \"Velocity\", \"component\": \"x\"}); at_part names a point derived part it sits at, so moving the part moves the probe. Probes with a field are recorded through the run's report columns, so a case can have many (the run warns past 64); report.probe_set makes one from a CSV of points. A volume report (type volume: statistic volume_average, mass_average, volume_integral, mass_integral, minimum, maximum, volume or mass; field as for a surface statistic; parts, regions and solids that conduct heat, by name, or box, sphere, cylinder and threshold derived parts) is a statistic of a field over their cells, computed by finite-volume runs at every sample. A force, force coefficient, moment or moment coefficient takes part total (default), pressure or shear (finite-volume runs; the lattice solver gives the total only), e.g. {\"type\": \"force\", \"direction\": [1, 0, 0], \"part\": \"shear\"}. A centre of pressure (type centre_of_pressure: direction of the force, plane {\"axis\": \"z\", \"value\": 0}, coordinate x, y or z of the point it gives, in m) is where the moment of that force vanishes on the plane, from the force and its moment about the origin; with surfaces or a part it needs a finite-volume run. per_surface true on a force, moment, coefficient, centre of pressure or surface statistic gives one more value for each surface it takes in (\"Drag force: Hull/Deck\"), the total staying the report's own; the Report values table lists them under it with each share in %. A system report (type system: quantity cell_count, step_time, elapsed_time, memory or mlups) reads the run's own progress and can be plotted or used in expressions.",
        "monitor.add" => "Add a monitor plot of one or more reports.",
        "scene.add" => "Add a scene: the geometry, a mesh view, or a field scene of displayers (surfaces, derived parts or section planes coloured by any field component, smooth or in cell values, with bands and contour lines; isosurfaces, streamlines, constrained streamlines along surfaces, vectors as lines or 3D arrows, in-plane or same-length, thresholds), with its own background colour, lighting (ambient share and highlight; flat = no shading) and text annotations.",
        "view.add" => "Save a camera under a name (a named view), for any field scene to look from: give from_scene (a field scene, whose view is saved) or camera (a view: a preset such as {\"type\": \"front\"}, or {\"type\": \"custom\", \"eye\": [x, y, z], \"target\": [x, y, z], \"up\": [x, y, z]}). Saving under a name that exists replaces it. scene.render's `view` draws a scene from a named view.",
        "view.rename" => "Rename a named view.",
        "view.delete" => "Delete a named view.",
        "field_function.add" => "Add a field function: a field made from others by an expression, e.g. mag($Velocity) / 20, usable wherever a field name is.",
        "table.add" => "Add an extracted table (Tools > Tables > New extracted table; a table of measurements from a CSV file is table.import): fields on boundaries and derived parts, `{\"name\": \"Hull values\", \"extract\": {\"parts\": [\"Hull\"], \"fields\": [{\"name\": \"Pressure\"}, {\"name\": \"Velocity\", \"component\": \"x\"}], \"at\": \"face_centres\"}}`: parts are boundaries (a setup boundary by name, a part's surface \"Part/surface\", a wind tunnel's part) and derived parts; fields any field with its component (a vector without one: its magnitude), derived fields and field functions included; at is face_centres (the default), cell_centres or vertices; run and step pick saved fields (none: the solution at hand). table.extract reads the rows, table.export writes them as CSV; object.set changes it.",
        "derived_part.add" => "Add a derived part: a plane (or a row of parallel planes: repeat range/delta/list), a sample grid (a finite rectangle with its own resolution along each side), isosurface (or several at values around it: repeat range/delta/list), threshold (between, above, below or outside min/max), sphere, box, cylinder, line probe, point probe or a surface from an STL file, made once. Any field scene draws scalars and arrows on it, seeds streamlines from it or traces constrained streamlines along it by naming it where it names a boundary; part.probe reads values on it.",
        "object.rename" => "Rename an object; references to it are updated.",
        "object.duplicate" => "Duplicate an object under a new unique name.",
        "object.delete" => "Delete an object.",
        "object.move" => "Move an object up (by -1) or down (by +1) in its list, or further (by 3: three places later), the others closing up.",
        "solver.set" => "Switch the solver method (LBM with a collision model and device, FV RANS, or density-based FV for compressible flow: method fv_density with a flux; its physics is inviscid, laminar or k-omega SST). FV RANS: a `turbulence` model you name is kept, whatever the flow. Leave it out to keep the one the case has, which in a new case is automatic and follows the Reynolds number; `touched.name` says which model the run uses.",
        "solver.use_mesh" => "Pick the mesh the solver runs on. An inlet that is not on it is put aside with its settings and comes back with the mesh it is on; the drag, lift and side force of the case's own reports turn into the plane of a 2D mesh, and a steady run gets the length of the mesh's fidelity (that of Final on a mesh whose cells are given). `notes` says what moved.",
        "stopping.enable" => "Switch a stopping criterion on or off.",
        "stopping.enable_all" => "Switch every stopping criterion on (enabled true) or off at once, as one undo step: the Stopping criteria folder's Enable all / Disable all.",
        "monitor.set_reports" => "Set the reports a monitor plot shows.",
        "monitor.normalisation" => "Set how a residual plot scales the residuals (STAR-CCM+'s Normalization, Fluent's Normalize): `solver` (the default: as the solver scales them, the finite-volume solver by the size of each equation's terms, the lattice Boltzmann solver by their largest of its first 5 measurements), `first_5` (each divided by its largest value over the run's first 5 iterations, so the curves start at about 1) or `off` (as the solver measures them, not normalised). A steady run's Residual limit reads the residuals as the case's (first) residual plot shows them, also while it runs, and run.status and run.log give them so.",
        "advice.accept" => "Accept a deviation from best practice on purpose, with the reason (required): the advice (rule and node from advice.list) then shows as accepted, not as a warning, and the reason is kept in the case and shown in reports. Errors cannot be accepted.",
        "advice.revoke" => "Take back an accepted deviation from best practice; its advice shows as a warning again.",
        _ => "Edit the case.",
    }
}

/// All commands, in the order a case is usually set up.
pub fn registry() -> &'static [CommandSpec] {
    static R: OnceLock<Vec<CommandSpec>> = OnceLock::new();
    R.get_or_init(|| {
        let mut v = vec![
            cmd("session.info", true, "What is loaded and running: case file, part, run state, FluidCraft version.", session_info),
            cmd("case.new", false, "Start a new case with the default objects (stops any run).", case_new),
            cmd("case.open", false, "Open a case file (*.fluidcraft.toml) and the part it refers to.", case_open),
            cmd(
                "case.save",
                false,
                "Save the case to a file (to the file it was opened from when no path is given). Studio opens the same files. With `copy`, write a copy to `path` and go on working on the case's own file (Save a copy).",
                case_save,
            ),
            cmd(
                "case.get",
                true,
                "The whole case: part, fluid and inlet settings; meshes, solver, stopping criteria, reports, monitors and scenes (the simulation tree); problems that would stop a run; and the grid size, memory, Reynolds number and Mach number the settings give.",
                case_get,
            ),
            cmd(
                "case.set",
                false,
                "Change the part's unit, the inlet speed, the fluid, the initial condition and the output folder; and as shortcuts, the active lattice's resolution (cells), the LBM collision model, the device and the flow-throughs stopping criterion. Only the fields given change. The reply is the whole case with the setup as the new settings make it; `setup_conflicts` names what did not follow them (an object you changed yourself, a value you locked that could not be kept).",
                case_set,
            ),
            cmd(
                "geometry.import",
                false,
                "Import the part to put in the wind tunnel, from an STL file (`path`, `unit`), in place of the one it has; or several STL, 3MF or STEP files at once (`files`: [{path, unit}], a unit each), each a part of the case (as parts.add adds them, and so is a 3MF or STEP file given as `path`), or with `parts: per_solid` each solid of an STL file. A unit not given is guessed: mm for a part larger than 20 of the file's units, else m.",
                geometry_import,
            ),
            cmd(
                "geometry.import_buildings",
                false,
                "Make building solids from a map file and add them as a part (default name Buildings; a buildings part of that name takes the new file and settings). The file is an Overpass API reply with `out geom` or a GeoJSON FeatureCollection in longitude and latitude, fetched by you: nothing is downloaded. Heights come from `height`, else `building:levels`, else a default; courtyards are holes; building parts replace their outline. `wind_from` turns the model so the wind runs along +X. The reply says how many buildings, their extent, where the heights came from, what was left out and how far the model is turned. Both solvers run it, and wind_comfort.prepare makes the tunnel ready for it. Credit OpenStreetMap on what you make from its data.",
                geometry_import_buildings,
            ),
            cmd(
                "parts.list",
                true,
                "The case's parts ([[tunnel.parts]]): each part's source (a SolidCraft design, an STL, 3MF or STEP file, or a box, sphere or cylinder), placement, named surfaces, size, and the values a parameter study can vary, as `Part/value` (study.plan takes them). A part that cannot be made has an error instead of surfaces.",
                parts_list,
            ),
            cmd(
                "parts.add",
                false,
                "Add a part to the wind tunnel: a box, sphere or cylinder (sizes in m), an STL file (with its unit), a 3MF or STEP file (which carry their own unit; SolidCraft reads a STEP file) or a SolidCraft design (.sc) with values for some of its parameters. A case that so far has one STL part keeps it as a part, under the name its setup part has (Part unless renamed). The part is made once to check it; returns it with its named surfaces.",
                parts_add,
            ),
            cmd(
                "parts.set",
                false,
                "Change a part: `values` by the names a study uses (radius, length, size.x, translate.y, rotate.z, scale, param.NAME for a SolidCraft design parameter), each a number with an optional unit (\"40 mm\", \"5 deg\"; a design parameter takes a SolidCraft expression); or a new `source` or `placement` as a whole. The part is made again to check it; nothing changes when it cannot be made.",
                parts_set,
            ),
            cmd(
                "part.set",
                false,
                "Place a part (STAR-CCM+: Transform): `placement` {translate [x, y, z] m, rotate [about X, about Y, about Z] degrees, applied in that order, scale, pivot: centre (the part's centre, the default) or origin}, scaled and turned about the pivot, then moved. A wind tunnel's part (parts.list) takes it as parts.set does; the case's one STL part becomes a part of its own (as parts.add keeps it), also in a case of the setup tree made from the wind tunnel. A lifeboat's hull stays where its file puts it: its body's mass properties are given in the file's coordinates.",
                part_set,
            ),
            cmd("parts.rename", false, "Rename a part. Its surfaces are named after it, so what names them follows, as with setup.rename: its setup part, boundaries, reports and scenes on its surfaces, the case's study variables, mesh surface controls and its numbers bound to parameters.", parts_rename),
            cmd("parts.delete", false, "Remove a part from the case. Without parts the case's geometry is its STL file again, if it has one.", parts_delete),
            cmd(
                "mesh.plan",
                true,
                "The automated mesh's plan without meshing: base size, surface and wake cell sizes, growth rate, prism layers, target y+, first-layer thickness, layer ratio and total thickness, each with why it is what it is or that you set it (value.set on node \"meshes/<name>\" changes them); the fluid box, the wake box, about how many cells it makes (`planned_cells`) against the mesher's limit (`cell_limit`, 20 million: meshing stops above it; `cell_limit_text` says what that means here) and what to know before meshing.",
                mesh_plan,
            ),
            cmd(
                "mesh.generate",
                true,
                "Make a mesh now and check it, without keeping it with the case (mesh.make keeps it): cells, faces, points, its surfaces (the boundaries the solver binds), max non-orthogonality, max skewness, smallest cell volume and bad cells, each with whether it is within what the solver handles well, and the mesher's warnings; an automated mesh also gives its sizes. `quality_ok`: every check is within its limit. `fit_to_run`: none that can stop or spoil a run fails; the automated mesh of nearly every part is past some limits at edges and in the thin layers at the walls, and runs well. Any polyhedral mesh: automated, block or imported file. An up-to-date generated mesh is taken as it is. With path, also write it as a .vtu file (ParaView) or an OpenFOAM polyMesh folder (mesh.export does just that, for any mesh). A run meshes the same way by itself.",
                mesh_generate,
            ),
            cmd(
                "mesh.export",
                true,
                "Export mesh (STAR-CCM+ File > Export, Fluent File > Export): write any mesh of the case (`mesh`, the solver's when left out; automated, block, imported or a kept generated mesh) to `path` as `format`: `vtu` (a .vtu file for ParaView) or `openfoam` (the polyMesh files in that folder); from the path when left out (.vtu is VTU, else OpenFOAM). A generated mesh that is up to date is written as it is; any other is made first, without keeping it. Returns the file written with the mesh's cells, faces and points. The case does not change.",
                mesh_export,
            ),
            cmd(
                "field_function.set",
                false,
                "Change a field function's expression (e.g. mag($Velocity) / 20; write a field as $Name or ${Name with spaces}) and/or its unit (free text shown on colour bars). Returns the function, the scenes, derived parts and field functions that use it (used_by), and a problem when the expression does not read. Rename it with object.rename: its users follow.",
                field_function_set,
            ),
            cmd(
                "field_function.delete",
                false,
                "Delete a field function. Refused while a scene, a derived part or another field function uses it: the answer names them, to change or delete first.",
                field_function_delete,
            ),
            cmd(
                "field_function.export",
                false,
                "Export field functions: write the case's field functions (or those named) to a TOML file, as [[field_functions]] tables with name, expression and unit, for field_function.import in another case.",
                field_function_export,
            ),
            cmd(
                "field_function.import",
                false,
                "Import field functions from a TOML file field_function.export wrote (or any file of [[field_functions]] tables). A function whose name the case already has is renamed (\"Speed 2\"); one with the same expression and unit as the case's is left out. One undo step.",
                field_function_import,
            ),
            cmd(
                "mesh.make",
                false,
                "Generate mesh: make a mesh object's mesh now (the solver's mesh when `mesh` is left out) and keep it with the case, so runs use it instead of meshing again until something it is made from changes (mesh.status says what). It is kept in memory, and in the folder `<case name>.meshes` next to the case file once the case has one. Returns cells, faces, points, surfaces and the quality checks, with `fit_to_run`: no check that can stop or spoil a run fails (an automated mesh is past some limits at edges and in the thin layers at the walls on nearly every part). The mesher works in the background: with `wait_s` the answer comes after at most that many seconds, and while the mesh is still being made it says where the mesher is (`state` \"meshing\", `stage` plan, read, refine, snap, layers or check, `percent` of that stage, `text` \"Meshing Auto: snapping 60 %\"): call mesh.make again to wait on and keep it, mesh.status to look, mesh.cancel to stop it. Without `wait_s` it waits until the mesh is made. Undo puts the previous generated mesh back. A lattice is laid out by its solver at each run and has nothing to generate.",
                mesh_make,
            ),
            cmd(
                "mesh.cancel",
                false,
                "Cancel meshing: stop the mesh being made in the background (by mesh.make or Studio's Generate mesh) of `mesh`, or every mesh being made when `mesh` is left out. The mesher stops within about a second; nothing is kept and the case does not change. Returns the meshes it stopped.",
                mesh_cancel,
            ),
            cmd(
                "mesh.clear",
                false,
                "Clear generated mesh: forget the mesh kept with a mesh object (the solver's mesh when `mesh` is left out); the next run meshes first. Its file next to the case goes when the case is saved; undo brings it back.",
                mesh_clear,
            ),
            cmd(
                "mesh.status",
                true,
                "Where a mesh object stands: whether it has a generated mesh and whether that is up to date with the settings, the part and the flow (`up_to_date`; `why` names what changed, e.g. \"base size changed: 0.250 m → 0.200 m\"), its cells, faces and points (`planned_cells` before meshing: exact for a block or a lattice, about for an automated mesh; `cell_limit`, the most cells the mesher makes, with `cell_limit_text`), its quality checks (`fit_to_run`: none that can stop or spoil a run fails), when it was made and where it is stored. `in_memory`: the cells of the mesh a run made of these settings, which the next run uses without meshing again (mesh.make keeps it with the case). While it is being made in the background, `meshing` says where the mesher is (stage, percent, text, seconds).",
                mesh_status,
            ),
            cmd(
                "mesh.import",
                false,
                "Import a volume mesh: a Gmsh `.msh` file (2.2 or 4.1, ASCII) or an OpenFOAM case or `polyMesh` folder becomes a mesh object of the case, read in `unit` (STAR-CCM+'s Scale Mesh, Fluent's Mesh Was Created In: m, cm, mm, µm, in or ft; m when left out); a 2D Gmsh mesh is extruded one cell `thickness_2d` thick along Z (0.01 m when left out). The file is read now, so one that cannot be read changes nothing. Each of its surfaces that no boundary of the first region takes (by its name or in its surfaces) gets a boundary named after it, its type guessed from its name: inlet (\"inlet\", \"inflow\", \"in\"), outlet (\"outlet\", \"outflow\", \"exit\", \"out\"), symmetry (\"symmetry\", \"sym\"), else a wall; the empty front and back of a 2D mesh get none. Returns its cells, faces and points, its extents in metres, its surfaces with their face counts (`patches`), the boundary each goes to (`boundaries`: surface, boundary, type, added) and `warnings` when its size does not fit the part or the flow (\"the domain is 3200 m long: is the unit mm?\"); `notes` says what moved with the solver to this mesh, as solver.use_mesh does; value.set on node \"meshes/<name>\" changes `unit`, `thickness_2d` or `file` later. Undo takes it out again, with its boundaries.",
                mesh_import,
            ),
            cmd(
                "mesh.airfoil",
                false,
                "Make a 2D mesh around a NACA four-digit airfoil (\"0012\", \"2412\") and make it the case's 2D region: an O-grid of quadrilaterals around the wall (`wall_airfoil`) out to a circle `radius_chords` chords away, whose upstream half is `inlet` and downstream half `outlet`, one cell `thickness` thick along Z with empty front and back (a Gmsh file written next to the case, imported as by mesh.import). The airfoil lies along X with its leading edge at the origin; `alpha_deg` turns the flow at the inlet, not the airfoil, so the same mesh serves other angles: case.set `angle_of_attack` turns the flow later, and study.start varies it. The first cell is `first_cell`, or from `y_plus` (1 when left out) and the Reynolds number: `reynolds` (which also sets the inlet speed from the fluid's viscosity and the chord) or the case's own. `chord` (1 m), `growth` (1.15), `points_around` (240), `sharp` (NASA's Turbulence Modeling Resource sharp trailing edge instead of the original formula's, 0.25 % of the chord thick, which an O-grid meshes much better) and `name` are optional. The finite-volume solver takes the mesh (steady k-omega SST if the case did not have it). The reports \"Drag coefficient\", along the flow, and \"Lift coefficient\", square to it, are there, and divide by chord × thickness, so they are those of the section for any thickness. Returns what mesh.import returns, plus the file, the first cell, layers, chord and Reynolds number.",
                mesh_airfoil,
            ),
            cmd(
                "mesh.check",
                true,
                "Check mesh (STAR-CCM+'s Mesh Diagnostics, Fluent's Mesh > Check and Report Quality): any mesh, imported, block, automated or sea, made or read the way a run gets it (the generated mesh when it is up to date) and checked without keeping it. Each check has its value, its verdict (`ok`) and the limit it is judged by (`limit`): cells, faces and points, the domain extents along X, Y and Z, the smallest and largest cell volume, cells with no volume, max and mean non-orthogonality and the faces above 70°, bad cells, max skewness, min volume change and max aspect ratio, and an automated mesh's wall and prism layer checks; `patches` gives the mesh's surfaces with their face counts, `to_look_at` the failing checks in words, `fit_to_run` whether none of them can stop or spoil a run (an automated mesh is past some limits at edges and in the thin layers at the walls on nearly every part) and `summary` one line for the Output. `worst_cells` lists the `worst` worst cells (5 when left out) of each quality number (non-orthogonality, skewness, volume change, aspect ratio, cell volume) with the cell's centre X, Y and Z in metres, its value and whether it fails, and how many cells fail that number's limit; `worst_lines` says where the worst failing cell of each is, to find it in a mesh scene (Colour by and Show bad cells) or a Threshold. A lattice gives its grids, finest cell size, cells and memory instead.",
                mesh_check,
            ),
            cmd(
                "mesh.control.add",
                false,
                "Add a surface control to an automated mesh (the solver's mesh when `mesh` is left out): some part surfaces (by the names mesh.plan's `surfaces` gives, `*` for any run of characters) get a cell size of their own (\"12 mm\", or \"5 %\" of the base size) or no prism layers (prism_layers \"off\"). Where two controls cover a surface, the later one counts. Returns the control with the surfaces it covers, and what to know about it.",
                mesh_control_add,
            ),
            cmd(
                "mesh.control.set",
                false,
                "Change a surface control of an automated mesh: rename it, give the surfaces it covers (the list is replaced), its cell size (\"same\" for the mesh's surface cell size again) or prism layers (\"same\" or \"off\"). Nothing changes when the result cannot make a mesh.",
                mesh_control_set,
            ),
            cmd("mesh.control.delete", false, "Delete a surface control of an automated mesh: its surfaces get the mesh's surface cell size and prism layers again.", mesh_control_delete),
            cmd("object.get", true, "One object of the case tree (mesh, stop, report, monitor or scene) as JSON, in the form object.set takes.", object_get),
            cmd(
                "object.set",
                false,
                "Replace the settings of one object (mesh, stop, report, monitor or scene) with new JSON, in the form object.get gives. Use object.rename to rename.",
                object_set,
            ),
            cmd(
                "object.patch",
                false,
                "Change one setting of an object (mesh, stop, report, monitor, scene, field function, derived part or table) by its place in the JSON object.get gives: `path` a JSON pointer (\"/passes\", \"/displayers/0/opacity\", \"/cells\"; the plain name \"passes\" goes too) and `value` the new value, null for the setting's default; `changes` (a list of {path, value}, or a map of names and values) changes several settings of the object as one step. Checked as object.set checks the whole object, and nothing changes when it is refused. A number's value may be a text with a unit where the unit is known (\"2 min\", \"12 mm\") or an expression of parameters (\"${U_inf} * 2\": the number then follows it, as value.bind makes it). Studio's property fields run this when they are let go. While a run goes, stopping criteria, reports, plots, scenes, derived parts, field functions and tables can be changed; a mesh waits until it stops.",
                crate::objectpatch::object_patch,
            ),
        ];
        v.extend([
            cmd(
                "object.group",
                false,
                "Put reports, plots, scenes, stopping criteria or derived parts into a group, a sub-folder of their tree folder (STAR-CCM+: New Group; Group), or out of it again (group left out: Ungroup). A group is made by naming it and goes when its last object leaves. Groups only organise the tree: names, paths and runs stay as they are. Boundaries: setup.group.",
                crate::groups::object_group,
            ),
            cmd(
                "setup.group",
                false,
                "Put a region's boundaries into a group, a sub-folder of the region's Boundaries folder, or out of it again (group left out: Ungroup). Groups only organise the tree: names, paths and runs stay as they are.",
                crate::groups::setup_group,
            ),
        ]);
        v.extend(edit_commands());
        v.extend(setup_commands());
        v.extend([
            cmd(
                "setup.rename",
                false,
                "Rename a setup object: a material, part (a wind tunnel's too), physics, region, boundary (give its region), body, panel grid or frame. Everything that refers to it by name follows: physics to its materials; boundaries, bodies, panels, solids, noise sources and injectors to a part's surfaces; regions to their physics; panels and frames to their body; fires, injectors and erosion settings to a boundary; and outside the setup, reports and scenes on its surfaces, the parameter study's variables, mesh surface controls, numbers bound to parameters and accepted deviations. parts.rename does the same for a wind tunnel's part.",
                setup_rename,
            ),
            cmd(
                "setup.duplicate",
                false,
                "Duplicate a setup object (a material, physics, region, boundary (give its region), zone, periodic pair, interface, body, panel grid, frame, solid, FSI coupling, injector or part): the copy is put right after the original, named \"<name> copy\" (\"<name> copy 2\" when that is taken). What a surface belongs to one of is left out of the copy: a copied boundary starts with no surfaces, a copied region has boundaries with none, a copied part has its file and placement and its own surfaces. A part of a wind tunnel made of parts is duplicated with parts.add.",
                setup_duplicate,
            ),
            cmd(
                "setup.move",
                false,
                "Move a setup object up (by -1) or down (by +1) in its list, or further (by 3: three places later), the others closing up (a boundary, zone, periodic pair or interface in its region's list: give `region`).",
                setup_move,
            ),
            cmd(
                "material.set",
                false,
                "Change a material's density (kg/m³) and dynamic viscosity (Pa·s), matched by name. A built-in material (Air, Water, Sea water) is copied into the case with the new values, and the case uses its own copy from then on. A non-Newtonian material carries its viscosity law in non_newtonian (material.non_newtonian sets just the law); its viscosity is then the reference value, used where one value is needed. A material that melts and solidifies carries phase_change (solidus, liquidus, latent heat, mushy-zone constant; material.phase_change sets just that). Its laws give the density, viscosity, conductivity and specific heat a method of the temperature (laws: {\"viscosity\": {\"method\": \"reference\", \"fluid\": \"water\"}, …}; the methods sutherland, power_law, kinetic_theory, eucken, prandtl, nasa, reference, polynomial and table), which the pressure-based solver takes in every cell from its temperature.",
                material_set,
            ),
            cmd(
                "material.library.list",
                true,
                "List the material library: about twenty fluids with the temperature and the published source of their values (air at 0, 15, 20, 25 and 40 °C, water at 4, 20, 40 and 80 °C, sea water, glycerol, engine oil, ethanol, CO₂, helium, hydrogen, nitrogen, R134a liquid; and temperature-dependent ones whose properties follow their laws: air by Lemmon & Jacobsen 2004, water and water vapour by IAPWS, nitrogen, oxygen, carbon dioxide, methane and hydrogen by kinetic theory with NASA specific heats; `temperature_dependent` names the properties that have a law), the built-in materials and your own library (a file that lives across cases). `search` keeps the materials whose name, state or source contain all its words. Add one to the case with material.library.add.",
                material_library_list,
            ),
            cmd(
                "material.library.add",
                false,
                "Add a library material to the case under its own name (or `as`), the same as material.add with its values; then it can be picked in a physics and its values changed. Names as material.library.list gives them (case ignored).",
                material_library_add,
            ),
            cmd(
                "material.library.save",
                false,
                "Save a material of the case (or a built-in one) to your own library, a file in your config folder that every case can add from (material.library.add); a material of that name there is replaced. The file is FLUIDCRAFT_MATERIAL_LIBRARY when set.",
                material_library_save,
            ),
            cmd(
                "material.library.delete",
                false,
                "Delete a material from your own library (the compiled-in and built-in materials cannot be deleted).",
                material_library_delete,
            ),
            cmd(
                "case.check",
                true,
                "Check the case before running: every problem with its severity (error blocks the run, warning, info), the tree node it belongs to, a plain-language message and, where there is one, a fix as a command you can run as is (fix.command with fix.params). Also the status (ok, warning, error) of each tree folder.",
                case_check,
            ),
            cmd(
                "setup.get",
                true,
                "The setup: materials, parts, physics, regions with their boundaries, bodies, hull panels and frames, each with whether a template made it or you changed it.",
                setup_get,
            ),
            cmd(
                "physics.choices",
                true,
                "The options of a physics object's settings (time, turbulence, gravity, phases) and which are allowed now, with the reason when not: what the physics picker greys out.",
                physics_choices,
            ),
            cmd(
                "boundary.choices",
                true,
                "The boundary types a boundary of a region can take (wall, slip_wall, inlet, outlet, symmetry, calm_sea, wave_inlet, free_stream) and which the region's physics can use, with the reason when not: what the boundary type picker greys out.",
                boundary_choices,
            ),
            cmd(
                "value.list",
                true,
                "Every automatic value of the setup (launch friction, hand-off height, panel size, …), the solver and the automated meshes (node \"meshes/<name>\": base, surface and wake cell sizes, growth rate, prism layers, y+, first layer, layer ratio, total thickness), a region's domain (node \"regions/<name>\": domain.x_min … domain.z_max, the free length towards each side), a coefficient's reference values (node \"reports/<name>\": reference_area, reference_length, reference_speed, reference_density) and the settings of stopping criteria FluidCraft suggests (node \"stopping/<name>\": tolerance, window and start of Stop when converged, a residual limit's below, max inner iterations), with whether it is automatic or set by you, and why it is what it is. With changed_only, only the values you set, plus the objects a template made that you changed.",
                value_list,
            ),
            cmd("value.explain", true, "Why a value is what it is: the rule, the formula in plain words and the inputs it used, or that you set it.", value_explain),
            cmd(
                "value.set",
                false,
                "Override an automatic value and lock it. Give a number in SI units or text with a unit, e.g. \"0.3 m\" or \"15°\"; an automated mesh's surface and wake cell sizes and total thickness also take a share of the base size, \"5 %\". A setting of kinds takes its kind as a word and some of its values as an object, e.g. a physics' time_stepping \"adaptive\" or {\"target_max_courant\": 1}; an object without a \"type\" changes only the values it names and keeps the others as they are, while the kind as a word, or an object with a \"type\", starts from that kind's own values. A free surface's time_stepping also takes {\"max_alpha_substeps\": 8}, the most sub-steps its water surface may take in one flow step (a whole number; 1, the default, is none).",
                value_set,
            ),
            cmd("value.reset", false, "Hand a value back to FluidCraft: it is unlocked and recomputed from its rule.", value_reset),
            cmd(
                "parameter.add",
                false,
                "Add a global parameter (STAR-CCM+: global parameter; Fluent: named expression / input parameter): a named value with its unit, e.g. U_inf = \"12 m/s\", alpha = \"5 deg\", or an expression of other parameters, q = \"0.5 * ${rho} * ${U_inf}^2\". Expressions know numbers with units (12 m/s, 60 km/h, 3 in, 20 °C, 5 %), + - * / ^, ( ), sin cos tan asin acos atan atan2 sqrt exp ln log10 abs min max pow floor ceil round, pi and e, and parameters as ${Name} (or Name bare when it is one word). Units are checked through the arithmetic; values are SI. Bind numbers of the case to parameters with value.bind. Refused when its own expression does not work (a typo, an unknown unit or name, a loop), with what to write instead.",
                crate::parameters::parameter_add,
            ),
            cmd(
                "parameter.set",
                false,
                "Change a parameter's value (expression) or description. Every number bound to it follows at once (one undo step). Problems it causes elsewhere, such as a bound number whose unit no longer fits, come back in `problems` and as case issues (binding.*), and that number keeps its last value. Rename with object.rename, copy with object.duplicate and delete with object.delete (kind \"parameter\"): a rename follows into every expression; a parameter in use cannot be deleted.",
                crate::parameters::parameter_set,
            ),
            cmd(
                "parameter.list",
                true,
                "The parameters with their expression, value in SI units, dimension and unit, any problem (unknown name, loop, units that do not fit) and what uses them; and the bound numbers (node, field, expression, value, problem).",
                crate::parameters::parameter_list,
            ),
            cmd(
                "table.import",
                false,
                "Import a CSV file of measurements as a table (STAR-CCM+: File Table; Fluent: XY plot Load File / File Data). Comma, semicolon, tab or space separated, # lines are comments; the first line with words names the columns, and a name like \"X [m]\" or \"Force (N)\" gives its unit. A copy is kept with the case (tables/<name>.csv beside the case file, written when the case is saved) so the case stays portable. Draw it against results with monitor.table_series.",
                crate::tables::table_import,
            ),
            cmd(
                "table.reload",
                false,
                "Read a table's file again (Reload file), e.g. after the measurements were extended: the rows are replaced, columns that keep their name keep the unit you gave them. With path, read another file (the file moved) from then on. Plots that draw the table show the new rows.",
                crate::tables::table_reload,
            ),
            cmd(
                "table.get",
                true,
                "A table's columns with their units and its rows (data: one array per row, in column order; null for an empty cell), `limit` rows from row `from`.",
                crate::tables::table_get,
            ),
            cmd(
                "table.set_unit",
                false,
                "Set the unit text of a table's column (the guess from the header was wrong, or there was none). It labels plots; the numbers are not converted.",
                crate::tables::table_set_unit,
            ),
            cmd(
                "monitor.table_series",
                false,
                "Draw a column pair of a table in a plot beside its reports, so measured data and results share the axes (STAR-CCM+: drag a table onto a plot; Fluent: File Data on an XY plot). Left out, x is the table's first column and y its second. With remove, take the series out again. A table is not a time series of the run: the plot's horizontal axis is whatever x holds, so give a table in the plot's own axis (seconds on a time plot).",
                crate::tables::monitor_table_series,
            ),
            cmd(
                "value.bind",
                false,
                "Make a number of the case follow an expression of the parameters (Studio: the ƒx button by a field), e.g. node \"regions/Tunnel/Inlet\" field \"speed\" expression \"${U_inf}\"; \"direction.0\" for one component of a list; \"physics/Fluid\" \"initial.velocity.0\", \"gravity.2\" or \"time_step\"; \"materials/Air\" \"density\"; \"stopping/<name>\" \"passes\", \"seconds\" or \"steps\". In a wind-tunnel case its inlet's speed is the tunnel's, node \"tunnel\" field \"speed\"; its fluid is its physics' material (\"materials/Air\" \"density\" or \"viscosity\"), which node \"tunnel\" field \"rho\" or \"nu\" (kinematic viscosity) also move. The value is written at once and after every change; an automatic value becomes yours and locked. Refused when the expression does not work or its unit does not fit the field.",
                crate::parameters::value_bind,
            ),
            cmd(
                "value.unbind",
                false,
                "Stop a number following an expression: it keeps its current value, which you can then change as any other.",
                crate::parameters::value_unbind,
            ),
            cmd(
                "template.list",
                true,
                "The case templates (wind tunnel, flow inside a part, wind on a building, wind comfort round buildings, cooling of a hot part, free-fall lifeboat) with what they are for and their inputs as a form: for each input a label, the unit to show it in, a default (SI units) and a line of help.",
                template_list,
            ),
            cmd(
                "template.apply",
                false,
                "Start a new case from a template with physical inputs only; FluidCraft picks the numerics. wind_tunnel is the flow around a part, internal_flow the flow through a pipe, a duct, a valve or a tank: `notes` says which openings it found, region.inside shows which one is the inlet, and the answer is the pressure drop. wind_on_building turns the building so that its wind runs along +X, and gives it the ground, a wind that grows with the height and the room that the guidelines ask for. wind_comfort is the wind round buildings, from a map or a model: the tunnel is made ready for them, `notes` says how, and wind_comfort.plan, .start and .results go on from there. hot_part makes the part a solid that makes heat: the answer is how hot it gets, and the run goes on until that has settled. case.level sets the fidelity (run.preflight says what each one costs). A part can be an STL, 3MF or STEP file; when it cannot be read the case is made without it, and `part_not_read` says why. Stops any run. Undo brings the previous case back.",
                template_apply,
            ),
            cmd(
                "case.undo",
                false,
                "Undo the last change to the case (any command or GUI edit that changed it), or the last `steps` changes at once. `undone` says what was taken back, in plain words, as in: delete report \"Drag\" (for several steps: \"3 steps, back to before …\", with each in `labels`); `can_undo` and `can_redo` name the next steps the same way. Results and a running simulation are not touched.",
                case_undo,
            ),
            cmd("case.redo", false, "Redo the change case.undo took back, or the next `steps` of them at once; `redone` says what it was.", case_redo),
            cmd(
                "case.history",
                true,
                "The steps Undo and Redo go through, newest first, as Studio's Edit > History… lists them: what each did in plain words, when (`at_ms`, milliseconds since 1970), who (user, agent, script, job), whether it is undone (Redo brings it back) and `go`, the case.undo or case.redo that brings the case to how it was just after it (none for the latest step done: the case is there now). `start` goes back to before the oldest step kept (200 are kept). The journal (journal.get) has every command, also those that changed nothing to undo.",
                case_history,
            ),
            cmd(
                "case.batch",
                false,
                "Run several commands as one step: one undo takes them all back and the journal has one entry. All or nothing: when one fails, the case is put back as it was and the error says which step. `commands` is a list of {\"command\", \"params\"}, run in order; each must change only the case (the objects of the tree, the setup, values, parameters; not a run, a file or the history). Studio runs an edit of several selected objects so (a type for 3 boundaries, Delete on a selection). `label` names the step in Undo and the journal (else the first command's words, \"and 2 more\").",
                case_batch,
            ),
            cmd(
                "journal.get",
                true,
                "The journal: every command that changed something in this session, in order, with its parameters, who asked (user, agent, script), whether it worked and whether it can be undone.",
                journal_get,
            ),
            cmd("journal.save", false, "Save the successful commands of the journal as a script (JSON lines, a macro: extension .fcj) that script.run plays back. since: only commands after this sequence number (case.history gives them); paused: [first, last] sequence numbers to leave out (what was done while a recording was paused); comments: a # line before each command saying what it did.", journal_save),
            cmd(
                "script.run",
                false,
                "Play back a script: commands from a file (JSON lines, as journal.save writes) or given inline. Stops at the first failing command unless keep_going.",
                script_run,
            ),
        ]);
        v.extend(recovery_commands());
        v.extend(crate::acoustics::commands());
        v.extend(crate::meshzones::commands());
        v.extend(crate::partsurf::commands());
        v.extend(crate::inside::commands());
        v.extend(crate::still_air::commands());
        v.extend(crate::blades::commands());
        v.extend(crate::ventilation::commands());
        v.extend(crate::broadband::commands());
        v.extend(crate::solar::commands());
        v.extend(crate::mooring::commands());
        v.extend(crate::wind_comfort::commands());
        v.extend([
            cmd(
                "job.submit",
                false,
                "Run the case in the background, apart from this window: a copy of the case as it is now joins the job queue, and a job runner works through the queue even when Studio is closed or the agent's session ends. Results go to the case's output folder as usual (results.list). With threads the job uses that many CPU threads (finite-volume solvers) instead of the solver's value (automatic: all the cores, less one for a job in the background). Follow it with job.list.",
                job_submit,
            ),
            cmd("job.list", true, "The job queue: every job with its state (queued, running, finished, stopped, failed, cancelled), its progress and its result folder.", job_list),
            cmd("job.cancel", false, "Cancel a job: a queued one leaves the queue, a running one is stopped (its results so far are kept).", job_cancel),
            cmd("job.log", true, "The output of a job: what Studio's Output window shows for a run (its notes, the iteration table with the residuals, how it ended), the last `lines` lines (default 200) and how many there are in all. A job that has not started has none.", job_log),
            cmd("job.move", false, "Move a queued job to `position` among the queued jobs (1: the next to run; a number beyond the end: the last). Only a queued job can be moved; job.list gives each queued job's position.", job_move),
            cmd("job.rerun", false, "Run a job again: its case, name, history interval and CPU threads as a new job at the end of the queue, and start the job runner if none is running (start false: not). The job's own case, as it was submitted, not the case open now.", job_rerun),
        ]);
        v.extend([
            cmd(
                "results.list",
                true,
                "The runs in the case's output folder, newest last: number, solver, how each ended, steps and time reached, and how many saved states (the solution history) each has. Each run of this case also has its fidelity and cells, its answer (as in run.status), and how it stands beside the run before it: `compared_with_run`, what was `changed` since that one in plain words (\"Speed 20 → 25 m/s\"; empty when nothing was) and what the answer `was` then, with how far this one is from it. `to_pick_one` stands there when the part is another design and cells this large do not tell which of the two is better. A run a parameter study made has `variant`: what the study gave it in place of the case's own value. A run of another case that writes to the same folder has `of_case` instead. With `reports`, each run of this case has the value of those too, how it stands and how far it is from the run before; one that was made or changed after the run is read from the flow the run ended with, and is null where that does not tell (a mean over the run, a flow that swings or goes in time). version.diff and version.restore take a run too (\"run 3\").",
                results_list,
            ),
            cmd(
                "results.get",
                true,
                "One run's results: what ran (the case as run is kept in the run folder), how it ended, the saved states with their times and, with samples, the sampled values (forces) as columns.",
                results_get,
            ),
            cmd(
                "results.fields",
                true,
                "The saved fields of a run (its solution history): every time step whose zones and fields were saved, with its time and post file, and the zones and fields the latest one holds. Runs save them as run.save_fields says and when they end (history_every_s of run.start overrides it for one run); Studio opens them to show the flow at those moments after the run.",
                results_fields,
            ),
            cmd(
                "results.states",
                true,
                "Every saved state (STAR-CCM+: the simulation files a run saves every so many iterations): the saved fields and restart files of every run in the case's output folder, or of any folder given: one run's folder, another case's output folder, or a program's output folder with restart/ and mesh.vtu (the KCS example; its fields_*.vtu files too). Each with run, step, time, kind (fields, restart, vtu), file and size; runs still going are marked running. Only reads, so a run that is going is not disturbed. Open one with results.open.",
                results_states,
            ),
            cmd(
                "results.open",
                false,
                "Open a saved state for looking at: scenes (scene.render), probes (part.probe) and exports then show that moment until results.close or the next run. Give file (from results.states), or run and step (the latest saved state when left out), and folder for states outside the case's output folder. Read-only: the files are not changed, and a run that is going is not disturbed. A restart file opens with the run's mesh (or mesh.vtu next to a program's restart folder); a large .vtu mesh is read once and kept in a faster form. The coefficients of the opened state (Cp and the like) divide by the reference values its run used; where the run kept none they are the case's, and reference_note says so. To continue from a restart file use run.resume with file.",
                results_open,
            ),
            cmd("results.close", false, "Close the saved state opened with results.open: scenes show the run's own fields again.", results_close),
            cmd(
                "particles.track",
                false,
                "Track the case's particle injectors through a solution now, as a steady flow (one-way: the flow stays as it is): the current run's fields, or a saved run's (run, step). Returns where the particles end up (escaped or stuck, per boundary, as shares of the injected mass), residence times, and each injector's relaxation time and Stokes number; with tracks, some of the paths. A saved run keeps the results, so its scenes draw the tracks. Runs with particles track them by themselves.",
                crate::particles::track,
            ),
            cmd(
                "particles.fates",
                true,
                "Where the particles of a run ended up (Fluent: DPM summary report): the injected parcels, the shares of the injected mass that escaped or stuck at each boundary, rebounds, residence times, parcels still in the flow or lost, the mean particle volume fraction, and each injector's relaxation time, Stokes number and settling speed; with tracks, some of the paths.",
                crate::particles::fates,
            ),
        ]);
        v.extend([
            cmd(
                "advice.list",
                true,
                "The best-practice advisor: where the case stands on the validity ladder (cannot run, against best practice, ready to run, valid, verified) with the next step, each category's status, and every piece of advice with why it matters, the published guideline it follows (ITTC, ERCOFTAC, COST 732, NASA TMR, …) and a fix as a command where there is one. Run checks (residuals, settled forces, wall y+) are included when the latest run belongs to the setup as it is. Rule-based and local; accept a deliberate deviation with advice.accept.",
                advice_list,
            ),
            cmd(
                "units.get",
                true,
                "The preferred units (STAR-CCM+: Tools > Units; Fluent: Set Units): the unit each kind of quantity (length, speed, area, mass, temperature, force, pressure, volume flow, mass flow, angle) is shown in, with an example (\"1 m/s = 3.6 km/h\"), the units to choose from, the presets (SI; SI (mm, km/h, °C, kN); US (ft, kn, °F, lbf, psi)), and whether the case has units of its own. Values stay SI everywhere else.",
                crate::units::units_get,
            ),
            cmd(
                "units.set",
                false,
                "Choose the preferred units: a preset, or a unit for a kind of quantity (quantity \"speed\", unit \"km/h\"; unit \"default\" shows each field as it is), for the person (scope \"user\", kept with Studio's settings) or for this case alone (scope \"case\", saved in the case so a shared case opens in its author's units; reset removes it). It changes what Studio fields, report values, the words on what was changed between runs, a study's values and results, plots, pictures, probe readouts and the HTML report show, and what a bare number typed in a field means; stored values, the journal and every command stay SI. A preference: no undo step and no journal entry.",
                crate::units::units_set,
            ),
            cmd("advice.rules", true, "Every best-practice rule the advisor checks: id, category, what it checks, why, and its source.", advice_rules),
            cmd(
                "help.glossary",
                true,
                "The words FluidCraft uses, in plain language, with the STAR-CCM+ and Fluent names, and for some the user guide's section on them (`guide`). Give a word (\"sponge zone\", \"inflation layers\") to search; leave it out for the whole list.",
                help_glossary,
            ),
            cmd(
                "clipboard.copy",
                true,
                "Copy objects of the simulation tree (reports, stopping criteria, plots, scenes, meshes, parts, materials, physics, boundaries, zones, bodies, …) by their tree paths: returns the clip, text that starts with the line fluidcraft-clip/1 and holds the objects as JSON (Studio's Copy puts the same text on the system clipboard). Paste it into this case or another with clipboard.paste. What cannot be copied (a region, a physics model) is listed in `skipped` with why.",
                crate::clipboard::copy_command,
            ),
            cmd(
                "clipboard.paste",
                false,
                "Paste a clip (from clipboard.copy or Studio's Copy) into the case: every object is added with its own .add command, all as one step one undo takes back, renamed when its name is taken (\"Drag force 2\"). Boundaries, zones, periodic pairs and interfaces go into `region` (else the region they came from, else the first). What an object refers to and this case lacks (a surface, a report, a mesh, a body) is left out and listed in `dropped`; an object that cannot go in at all is listed in `skipped` with why.",
                crate::clipboard::paste_command,
            ),
            cmd(
                "clipboard.paste_values",
                false,
                "Paste values (STAR-CCM+: copy properties; Fluent: copy boundary conditions to other zones): give the objects at `onto` (tree paths, all of the clip's kind) every setting of the clip's one object except its name, surfaces and other references (the parts, reports, mesh or body it refers to stay what each has), as one step one undo takes back. For objects of the case's lists (stopping criteria, reports, plots, scenes, meshes, derived parts, field functions, tables, parameters), boundaries (type and values, turbulence, heat, radiation, wall motion, wave damping, everything Copy conditions copies), physics zones, bodies and frames. A clip of another kind than an object is refused with the reason, and nothing changes.",
                crate::clipboard::paste_values_command,
            ),
            cmd(
                "case.import_settings",
                false,
                "Import settings from another case (File > Import settings from a case...; STAR-CCM+: copy objects between simulations): read the case file at `path` and bring its settings into this case, folder by folder (`include`: physics, materials, boundaries, mesh, solver, stopping, reports, plots, scenes, derived_parts; all when left out), matching objects by `name`. An object this case has under the same name gets the other's settings (what it refers to stays its own); one it lacks is added, with the surfaces, reports and derived parts it refers to and this case lacks left out. A boundary matches by name and gets only the other's conditions (its surfaces stay); a boundary with no match is skipped. One step one undo takes back; `entries` says for each object of the other case what was done (add, replace or skip) and why. The solver folder is the solver method.",
                crate::importsettings::import_command,
            ),
            cmd(
                "case.import_settings_preview",
                true,
                "What case.import_settings would do, without doing it: the same `path` and `include`; `entries` lists each object of the other case as \"Inlet -> Inlet\" or \"Hull -> no match, skipped\", and `folders` how many objects of each folder the other case has.",
                crate::importsettings::preview_command,
            ),
            cmd(
                "folder.table",
                true,
                "A folder's objects as one table, as Studio's Show as table shows it: a row per object (its tree path and name) and a column per main setting of its kind. Boundaries of a region (\"regions/<region>/boundaries\"): type, surfaces, speed, pressure, temperature; reports (\"reports\"): kind, surfaces, direction, latest value; stopping criteria (\"stopping\"): on, what it watches, its limit; meshes (\"meshes\"): kind, size, cells, the solver's. Each cell has the text it shows, its value and unit, and, when it can be set, `edit`: the setting's JSON pointer in the object (object.set, boundary.set and boundary.thermal set it; stopping.enable for \"enabled\"). With `csv`, also the table as comma-separated values.",
                folder_table,
            ),
            cmd(
                "node.actions",
                true,
                "What can be done with a node of the simulation tree, in the order Studio's menu shows it (Open or Edit, New …, Rename, Duplicate, Copy, Paste, Delete, what is special to it, What is this?): each with its label, its key, whether it can be done now and why not, and the command that does it with its parameters (`fill` names the one to add: a rename's new name, a paste's clip). Entries Studio does itself (typing a name, a tab, a file dialog, a menu of choices) say so in `studio`. Give the node's tree path, as case.check and value.list name it (\"reports/Drag force\", \"regions/Tunnel/Inlet\"), or a folder's (\"reports\", \"regions/Tunnel/boundaries\"). Give `paths` instead for several nodes selected together: the menu of the selection, what applies to all of them (Duplicate, Copy, Delete, a boundary's Type, …), each entry one `case.batch` step; Rename is one node at a time.",
                node_actions,
            ),
            cmd(
                "run.preflight",
                true,
                "What a run will cost before you start it: fidelity level, grid size, memory, the device it will really use (and why not the GPU, with the largest lattice that fits it), the time it will take, what each other level costs, and the problems case.check finds. A steady finite-volume run gives the longest it can take, and what stops it sooner; once the case has a run that settled on such a mesh, `like` tells its iterations and how long as many take now. Call it before run.start.",
                run_preflight,
            ),
            cmd(
                "case.level",
                false,
                "Set the fidelity level: draft (a rough answer in minutes), standard or final (also the one to tell which of two designs is better: larger cells can turn them round). Sets the grid and the run length together: for the lattice solver the cells across the part and the flow-throughs; for a finite-volume run the cell sizes of its automated mesh (twice the standard size for draft, half of it for final; a base, surface, wake or minimum size that was set in metres becomes automatic again, which the answer says) and when a steady run stops (the drag coefficient stays within 1 %, 0.5 % or 0.2 % over 100 iterations, and the rest of the force within 4 times that share of the whole force, 2 times while it keeps rising or falling; a draft takes 500 iterations at most). A block mesh or an imported one has no level. run.preflight says what each level costs.",
                case_level,
            ),
            cmd("run.start", false, "Start the simulation in the background. Returns at once; follow it with run.status. The run stops when the case's stopping criteria say so.", run_start),
            cmd(
                "run.status",
                true,
                "Progress of the current run: state, steps, speed, time left, the latest report values, the latest residuals as the case's residual plot shows them (with its normalisation) and the solver's notes (such as the wall y+ check at the end of a RANS run). A finite-volume run gives the wall-clock seconds per step and the memory its process holds instead of the lattice's MLUPS; a steady one counts iterations (steps_are), with no simulated time. A finite-volume run in time also gives its time step, the largest and mean Courant number and the inner iterations of the latest step, and how many time steps took the most inner iterations they may. While a finite-volume run makes its mesh (state starting), `meshing` says where the mesher is (stage, percent, text, seconds); run.stop ends the run there. `answer` is what the run is for: its main report's values (the drag coefficient and the force it stands for), whether they have settled (`trend`) and a line that says so (`in_words`); `wrong` is there when the solver found that the flow the run ended with cannot be, and the values are not to be used then. While the run goes it holds the values so far. `before` compares it with the case's run before it: what was `changed` since then in plain words, and what the answer `was`, with how far this one is from it. With wait_s, waits up to that long for the run to move on or end.",
                run_status,
            ),
            cmd(
                "run.log",
                true,
                "The run's output as Studio's Output window shows it: its notes, how it ended, and the iteration table (a row of residuals about once a second, under a header naming the equations). `since`: the first line to give; pass the `next` of the previous answer to get only what is new.",
                run_log,
            ),
            cmd("run.stop", false, "Stop the current run (it waits until the run has stopped, up to wait_s seconds, 60 unless given; 0 does not wait). Its results stay available for reports, pictures and exports, and run.more or run.step go on with its solution.", run_stop),
            cmd(
                "run.more",
                false,
                "Go on with the current solution after its run has ended (finished or stopped), as STAR-CCM+'s Run on a solution that exists: the run counts on from its last step, in the same result folder, until its stopping criteria say so. Maximum steps and other limits count every step of the run, so raise the one the run stopped at first (a criterion that is met already is named in the error, with the command that raises it). With steps, at most that many more, and that many even when a stopping criterion is met already (the criteria do not stop those steps, as in run.step). Stopping criteria, reports, plots and scenes changed since count; a changed setup, solver or mesh needs a new run (run.clear, then run.start).",
                run_more,
            ),
            cmd(
                "run.step",
                false,
                "Run a few steps whatever the stopping criteria say (STAR-CCM+: Step, Ctrl+T): n iterations of a steady run, or time steps of a run in time; by default the solver's Step count (1 unless set with value.set on node solvers/solver, field step_size). Goes on with the current solution when there is one that fits the case; otherwise the case is initialized and stepped as a new run.",
                run_step,
            ),
            cmd(
                "run.initialize",
                false,
                "Initialize the solution without running it (STAR-CCM+: Initialize Solution): the solver is set up from the initial conditions (a steady finite-volume run from potential flow unless the physics' start says otherwise, a lattice run with its initialisation) and waits at step 0, with its fields for the scenes. Run (run.more) and Step (run.step) then go on from it. Returns at once, like run.start; run.status says finished with reason initialised. Refused while a solution that fits the case is in memory: clear it first (run.clear).",
                run_initialize,
            ),
            cmd(
                "run.clear",
                false,
                "Clear the solution of the latest run (STAR-CCM+: Clear Solution) after it has ended. fields (true unless given): the flow in memory goes, so the next run (run.start, or run.step) starts from the initial conditions as a new run; its history goes with it. history alone (fields false): the samples, residuals and report histories that plots, monitors and report.get show start again, while run.more goes on with the flow, counting on from its step. The run's folder on disk stays, with everything it recorded.",
                run_clear,
            ),
            cmd(
                "run.resume",
                false,
                "Continue a run from its newest restart file: after a crash, a power cut or a restarted machine, or to run a finished run for longer, also one of a case opened again (steps says how much longer, whatever its stopping criteria say; or raise them first). Runs save restart files as set by run.autosave (every 15 minutes, keeping two, unless changed) and when they end. The continuation is a new run in results.list that starts where the file was saved, with the values and residuals of the run before it from the start of the flow (unless what is solved was changed since: `whole` in its manifest says so); the case must still have the same mesh and models.",
                run_resume,
            ),
            cmd(
                "run.autosave",
                false,
                "How often runs save restart files (the whole state, to continue with run.resume): every so many minutes of wall-clock time and/or steps, keeping the newest few. Without parameters it only shows the setting. off: no restart files.",
                run_autosave,
            ),
            cmd(
                "run.save_fields",
                false,
                "How often runs save every zone and field as a saved state to open later (STAR-CCM+: auto save every so many iterations or seconds; solution history): every so many steps (iterations), seconds of simulated time or minutes of wall-clock time, keeping the newest few (0: all). Default every 10 minutes of wall-clock time, keeping 10. A run also saves its last state. Without parameters it only shows the setting. off: only the last state. results.states lists what runs saved; results.open opens one, also while the run goes.",
                run_save_fields,
            ),
            cmd(
                "report.get",
                true,
                "The Report values table: every report of the case (forces, moments, coefficients, probes, frontal areas) with its latest value, the mean, minimum and maximum over the last quarter of the run (over its window, *_over_window, for a report with average_over), unit, number of samples, source (run 3, or geometry for reports that need no run), what it did over the last fifth of the run, or over the last `over_iterations` of a steady run that was cut short, or of a long one that ended because its answer had settled (`trend`: settled, swings or changing; `moves`: by how much, as a share of its mean, for a temperature of how far it has gone from the one the flow starts at, with `moved`: the same in K) and, for coefficients, the reference values used and where each came from. A report added or changed after a finite-volume run has its value at once, that of the flow the run ended with (`made_after`); while a report has no value yet, `pending` says when it gets one. `wrong` is there when the solver found that the flow the run ended with cannot be, and says why no value of it is to be used. By name under reports, in order under table. Values are in each report's display unit (si_unit says what they are kept in when it differs). From the session's run; with run, from a stored run of results.list; in a case opened again that has not run since, from its newest stored run (from_run says which run was read). Without a run only reports that need no run have values.",
                report_get,
            ),
            cmd(
                "report.compute",
                true,
                "Compute reports on request: by default every report, from the session's run (or, with run, from a stored run of results.list; in a case opened again that has not run since, its newest stored run), at its latest sample or at step; reports that need no run (frontal areas) from the part's geometry, also before any run. Returns the table rows and a line per report such as \"Drag force = 12.31 N (run 3, step 4000)\".",
                report_compute,
            ),
            cmd(
                "report.probe_set",
                false,
                "Add a probe set: point probe reports of one field at the points of a CSV file (X, Y, Z in m, one point a line; commas, semicolons, tabs or spaces; a header line and lines starting with # are skipped), named \"<name> 1\", \"<name> 2\", …, so the run records one column for each point. field is any field of the solution, a derived field or a field function (the velocity magnitude when left out). One undo step takes the whole set back. Runs with more than 64 probes say so, as each is read at every sample.",
                probe_set,
            ),
            cmd("report.export", false, "Write the Report values table (as report.get gives it: latest, mean, minimum, maximum, unit, samples, source, reference values) to a CSV file, a line per report. With run, from a stored run of results.list; in a case opened again that has not run since, from its newest stored run.", report_export),
            cmd("report.history", true, "The history of every report through the run, thinned to at most max_points samples; columns are headed with their units (\"Drag force [N]\"). From the session's run; with run, from a stored run of results.list; in a case opened again that has not run since, from its newest stored run (from_run says which).", report_history),
            cmd(
                "plot.add",
                false,
                "Add a plot to the Plots folder. Type xy: an XY plot of fields on line probes, derived surfaces (section planes, isosurfaces, …) and boundaries against the distance along a line (x \"distance\", the default; X on surfaces) or a coordinate (\"x\", \"y\", \"z\"), a series for each field on each part (STAR-CCM+: XY plot; Fluent: Solution XY Plot): parts (names; a boundary as Inlet or <region>/<boundary>), fields (names such as \"Pressure\", or {\"name\": \"Velocity\", \"component\": \"x\"}; the speed when left out) and steps (saved time steps of the run, a series each, to see a profile develop; none: the flow as it is). Points on a surface are its vertices, in order along the horizontal axis. Type monitor: a plot of reports through the run (reports); set its sampling (every N samples or seconds, from a step or time), show_mean (a window: its running mean as a dashed line), show_each_surface and, on a residual plot, equations with object.set. Type histogram: how a field's values spread over cells or faces in bins (STAR-CCM+: histogram plot; Fluent: Histogram): field (\"Pressure\" when left out), parts (regions and box, sphere, cylinder or threshold derived parts for cells; boundaries, mesh surfaces and derived surfaces for faces; every region when left out), bins (20), min and max (the values' own range when left out), weighting (count, volume for cells, area or mass_flow for faces), cumulative, run and step (a stored run and its saved step). plot.data gives the points, plot.render a picture and plot.export a CSV file; object.set changes the plot.",
                plot_add,
            ),
            cmd(
                "plot.data",
                true,
                "The data a plot draws, series by series with their units: an XY plot's points from the flow as it is, or from the saved steps it names, or with run from a stored run; a monitor plot's reports (or residuals) through the run, thinned to at most max_points per series; a histogram's bins (edges, weights, how many values were outside the range or not numbers) from the flow, or from run and step.",
                plot_data,
            ),
            cmd(
                "plot.render",
                true,
                "A picture (PNG) of a plot of the case (a monitor of reports, or the residuals) as Studio draws it, with its style: title, axes, log scales, locked ranges, sliding window, second axis for a report in another unit, each series' line. From the session's run, or a stored run with run. Also says what it shows: axes, series, latest values.",
                plot_render,
            ),
            cmd(
                "plot.export",
                false,
                "Save a plot: its picture (png or svg, as plot.render draws it) or its data (csv: a column for the horizontal axis and one per series, headed with their units, \"Drag force [N]\"). The format follows the file's extension unless given.",
                plot_export,
            ),
            cmd(
                "part.probe",
                true,
                "Values of any field on a derived part from the run's live or saved fields: along a line probe (distance, position, value: data for a plot), at a point probe, or on a surface part (area, area-weighted mean, min, max).",
                part_probe,
            ),
            cmd("scene.render", true, "A picture of a field scene (its sections, surfaces, isosurfaces, streamlines and arrows, coloured by any field) from the run's live or saved fields, or of the velocity magnitude on a plane through the middle of the tunnel or of the parts, as PNG. Before any run a field scene is drawn from the finite-volume solver's mesh (made now when it is not generated), whose fields are its cell volume and quality (Cell volume, Cell size, Non-orthogonality, Skewness, Volume change, Aspect ratio), so a threshold on them shows the bad cells; `before_run` says so. `highlight` shows boundaries, parts, derived parts or physics zones in the pick colour, as Studio shows what is selected.", scene_render),
            cmd(
                "scene.pick",
                true,
                "What a field scene shows at a pixel of the picture scene.render gives (same scene, width, height, run and step): the point on the surface drawn there (m), the boundary, part or displayer it lies on, and the value there of the field that colours it, as drawn (between the triangle's corners, or the cell's value where the displayer shows cell values), also in words: \"Pressure: −312.4 Pa at X 1.204, Y 0.000, Z 0.315 m (Hull/deck)\". Studio's hover probe reads the same. point is null where no surface is drawn (lines are not probed); scene_area_px is where the scene lies in the picture.",
                scene_pick,
            ),
            cmd(
                "scene.add_displayer",
                false,
                "Show in scene: add a surfaces displayer to a field scene that shows boundaries, parts, derived parts or physics zones (a tree's crown, a propeller disk), by name or tree path (\"regions/Fluid/Hull\", \"geometry/Hull\", \"derived_parts/Plane 1\", \"regions/Fluid/zones/Fan\"), or surfaces as the setup names them (\"Hull/*\", \"domain/x-\"): one displayer for all of them, named after them. It is coloured like the scene's first displayer, sharing its colour bar when both span the same values, unless color_by says how (by pressure in a scene without displayers). A boundary shows the surfaces it covers, as the finite-volume mesh names them; a lattice run draws the part whole, so there a boundary or part on it shows all of the part, and the sides of the domain cannot be shown. Studio's right-click > Show in scene does this, and its New scene adds a scene of its own with scene.add; node.actions gives both with their parameters. Scenes can change while a case runs.",
                scene_add_displayer,
            ),
            cmd(
                "scene.show_state",
                false,
                "Show a saved state of a run in the field scenes (the time bar of Studio): every open field scene, probe and export then shows that moment, and the drawing's time and step follow it, until results.close. `state` is its number in the run's history (1 is the first saved moment; results.states lists them), or first, last, next, previous; or give `step`. The run is the latest one, or `run`. Only changes what is shown, not the case: no undo step. Several saved moments in a row make a playback; scene.animate writes them as pictures and an MP4.",
                scene_show_state,
            ),
            cmd(
                "scene.animate",
                true,
                "Export an animation of a field scene over the solution history (STAR-CCM+: Export Animation; Fluent: Solution Animation video): draws the scene at every saved state of a run (steps `from` to `to`, every `every`th) at width x height pixels and writes numbered PNG pictures frame_0001.png, ... into the folder `path`, and, when ffmpeg is found (on the PATH, or FLUIDCRAFT_FFMPEG), animation.mp4 at `fps` frames per second. Without ffmpeg it writes the pictures and says so. Each picture is titled with its step and time.",
                scene_animate,
            ),
            cmd(
                "scene.blender",
                false,
                "Photo-realistic picture or video of a field scene through Blender: draws the scene at every time step a run saved (or the last), writes a ready-to-render Blender scene (water on the free surface, paint on parts, colour maps as materials, the scene's camera, lights, sky or studio, the timeline), and, when Blender is installed and render is true, renders it with Cycles, lays the colour bars and time over each frame and makes an MP4 video (one PNG for one step). Slow: minutes per frame at final quality.",
                scene_blender,
            ),
            cmd(
                "table.extract",
                true,
                "Read a table's rows from the run's fields (Tools > Tables; table.add makes one): X, Y, Z and a column per field, headed with their units (\"Pressure [Pa]\"), a row per face centre, cell centre or vertex of its boundaries and derived parts, as the table's `at` says, from its run and step (none: the saved state opened, the run in memory, else the latest saved fields). Returns the first max_rows rows (1000; 0 for all) and row_count; notes say what is empty or outside the flow.",
                crate::tables::table_extract,
            ),
            cmd(
                "table.export",
                false,
                "Write a table's rows to a CSV file (X, Y, Z and a column per field, headed with their units: \"X [m]\", \"Pressure [Pa]\"; an empty cell where a field has no value), read from its run and step as table.extract reads them; with every_step, one numbered CSV file per saved step of its run (\"<name>_000100.csv\", …).",
                crate::tables::table_export,
            ),
            cmd(
                "export.vtk",
                false,
                "Write the flow field for ParaView: of the run in memory, of the saved state opened, or of any saved state of any run (run, step; file and folder as results.open takes them), also when no run is in memory; step \"all\" writes every saved step and a .pvd collection that ParaView plays as a time series. A finite-volume solution is a .vtu file with every field (and the cell type of overset meshes), or one per zone with a .vtm file that groups them; a lattice Boltzmann run in memory writes a legacy VTK file (velocity, pressure, solid cells). fields picks the fields, derived fields and field functions included; parts adds derived parts and scene streamlines as .vtp files beside it (stl: surfaces also as STL). Returns the file to open.",
                crate::export::export_vtk,
            ),
            cmd(
                "export.ensight",
                false,
                "Write the flow field as an EnSight Gold case (C Binary): the .case file, one geometry file (a part per mesh zone) and a file per variable (scalar or vector per element, the value of each cell), with a time set when several saved states are written. Without `run` it writes the live run's (or the opened state's) fields now; with `run` (results.list) it writes the saved states of that run: `steps` is \"all\" (default), \"latest\" or a list of time steps. `fields` keeps only the named fields. Returns the case file, the files, the variables and the times.",
                export_ensight,
            ),
            cmd("export.forces", false, "Export reports: write the history of every report, and the force on the part along X, Y and Z, to a CSV file, one row per sample, each column headed with its unit (\"Drag force [N]\"). From the session's run; with run, from a stored run of results.list; in a case opened again that has not run since, from its newest stored run (from_run says which).", export_forces),
            cmd(
                "export.results",
                false,
                "Write forces.csv, speed_xy.png, speed_xz.png and flow.vtk to a folder (the case's output folder by default), as the command-line run does.",
                export_results,
            ),
            cmd(
                "report.html",
                false,
                "Write a self-contained HTML report of the case and its run: results with convergence status, what was simulated (the parts, the physics, what each boundary does, what the solids are made of), where the values of the set-up come from (user, default, or auto with the rule), monitor plots, scene pictures, preflight findings, hull panel pressures (each panel's peak, its time, rise time and wetted area) and a QA stamp (version, input hash). Opens in any browser; print it to get a PDF.",
                report_html,
            ),
            cmd(
                "report.summary",
                true,
                "The case's settings as plain text for diffs in git and e-mail (STAR-CCM+: Summary Report; Fluent: settings summary): what it simulates (its physics, what each boundary does, its solids, in words), every setting with where it came from, the objects of the setup and the automatic values. `format` is `md` (Markdown, default) or `json`; with `path` it is also written to that file. Read-only.",
                report_summary,
            ),
            cmd(
                "resolution.check",
                true,
                "How well the grid resolves the flow: the cell size against the Kolmogorov scale (DNS), the Taylor microscale, the integral scale (LES, 80 % of the turbulent energy), the first-cell y+ and the boundary-layer thickness. Each criterion has the requirement, the grid's value, how many times too large the cells are, and a traffic light; the scales are estimates (ε ≈ U³/ℓ₀) with their formulas unless overridden.",
                resolution_check,
            ),
            cmd(
                "uncertainty.estimate",
                true,
                "How far a finer mesh may still move the latest answer (its numerical uncertainty), from the runs of the case that differ only in how fine their cells are: a Draft, a Standard and a Final of one set-up need nothing more, in whatever order they were made, and two of them give a first idea (in_words says it plainly). For each main report the value ± u, the extrapolated value, the observed order and how the estimate was made (GCI with Eça–Hoekstra safety factors); finest is what a run on finer cells than the latest gave, where there is one. A finished parameter study that varies only `cells` over three or more grids goes first. run.status and report.html include it too.",
                uncertainty_estimate,
            ),
            cmd(
                "study.inputs",
                true,
                "What a parameter study of this case can vary, each with its key, its unit, what the case has now and values to start from: the speed, where the wind comes from, the angle of attack of a wing section, the fidelity, the parts' positions, angles, sizes and files, the case's parameters, and every other number of the setup and its mesh that the run reads.",
                study_inputs,
            ),
            cmd(
                "study.plan",
                true,
                "Lay out a parameter study without running it: the variants of the design table (every combination, or one parameter at a time around a base case), each in words, with its cells and the time it takes, the run the case has of it already (already_run) or the one that ended too soon and that it goes on from (goes_on_from), or why it cannot run. Use it to check a study before study.start.",
                study_plan,
            ),
            cmd(
                "study.start",
                false,
                "Run a parameter study in the background: each variant of the design table in turn, on a copy of the case (the case itself is not changed). Each is an ordinary run of the case, stored with the others: results.list has them all with what they gave, and version.restore {\"name\": \"run N\"} gives the case the set-up of one. A variant the case has a finished run of is not run again, and one whose run was stopped, was cut off, or came to a limit that the case has further on now goes on from there. So a study that was stopped, or gets more values, goes on where it was. Follow it with study.status.",
                study_start,
            ),
            cmd(
                "study.status",
                true,
                "Progress of the parameter study: the variant running, the time left, the results so far (each in the unit that `units` gives; still_changing names the values that had not settled), and for each goal the variants with the lowest and the highest value. `to_pick_one` says what to do before one of several designs is picked, where the cells are too large to tell the best of them, and `changed_since` what was changed in the case after its runs, whose values are of the case as it was then. `reports_since` names the reports that were added to the case after them, and those that are taken at another point or by another formula now, with the runs it takes to have their values: study.start with the same parameters reads them from the flow that each steady run ended with. The latest study is kept with the case's file and is there when the case is opened again. With wait_s, waits for the next variant to finish.",
                study_status,
            ),
            cmd("study.stop", false, "Stop the parameter study after stopping the variant that is running. Results so far are kept.", study_stop),
            cmd(
                "study.report",
                false,
                "Write the parameter study as a self-contained HTML page: the lowest and highest value of each goal with the variant that gave it, the table of the variants with their results, and a chart per goal. For load cases (`worst` in study.start) the worst values are in bold and the variant that governs the design is named.",
                study_report,
            ),
        ]);
        for c in v.iter_mut().filter(|c| BATCH.contains(&c.id)) {
            c.batch = true;
        }
        v
    })
}

/// The commands of the list (besides those of the case's and the setup's objects) that change
/// only the case, so `case.batch` takes them.
const BATCH: [&str; 30] = [
    "case.set",
    "case.level",
    "parts.set",
    "part.set",
    "parts.rename",
    "parts.delete",
    "field_function.set",
    "field_function.delete",
    "mesh.control.add",
    "mesh.control.set",
    "mesh.control.delete",
    "mesh.zone.add",
    "mesh.zone.set",
    "mesh.zone.delete",
    "object.set",
    "object.patch",
    "setup.rename",
    "setup.duplicate",
    "setup.move",
    "material.set",
    "value.set",
    "value.reset",
    "value.bind",
    "value.unbind",
    "parameter.add",
    "parameter.set",
    "clipboard.paste",
    "clipboard.paste_values",
    "monitor.table_series",
    "table.set_unit",
];

pub fn find(id: &str) -> Option<&'static CommandSpec> {
    // commands renamed since they were added, so scripts and journals that use the old id run
    let id = RENAMED.iter().find(|(old, _)| *old == id).map_or(id, |(_, new)| *new);
    registry().iter().find(|c| c.id == id)
}

/// (old id, new id) of renamed commands.
const RENAMED: &[(&str, &str)] = &[("boundary.copy", "boundary.copy_conditions")];

/// Run a command by id. `params` may be `null` for a command that takes none. A fault of the program
/// in it is its error (`internal`) and leaves the case as it was.
pub fn execute(s: &mut Session, id: &str, params: Value) -> Result<Output, ApiError> {
    guarded(s, id, params, carry_out)
}

/// `run` command `id`, and put the case back when a fault ends it half-way.
fn guarded(s: &mut Session, id: &str, params: Value, run: impl FnOnce(&mut Session, &str, Value) -> Result<Output, ApiError>) -> Result<Output, ApiError> {
    let before = (s.case.clone(), s.case_path.clone(), s.part.clone());
    let asked = find(id).filter(|c| crate::journal::journaled(c.id, c.read_only)).map(|c| (c.id, params.clone()));
    crate::guard::caught(|| run(s, id, params)).unwrap_or_else(|e| {
        (s.case, s.case_path, s.part) = before;
        let message = format!("{e}. The command {id} was not carried out, and the case is as it was before it. Please report it (Help > Report a problem in FluidCraft Studio)");
        if let Some((id, params)) = asked {
            s.history.record(id, params, Some(message.clone()), None);
        }
        Err(ApiError { code: "internal", message })
    })
}

fn carry_out(s: &mut Session, id: &str, params: Value) -> Result<Output, ApiError> {
    let c = find(id).ok_or_else(|| {
        let near: Vec<_> = registry().iter().map(|c| c.id).filter(|c| c.split('.').next() == id.split('.').next()).collect();
        ApiError { code: "unknown_command", message: format!("no command `{id}`{}", if near.is_empty() { String::new() } else { format!("; did you mean one of {}", near.join(", ")) }) }
    })?;
    // a renamed command is journaled and labelled by its id now
    let id = c.id;
    // (before the command changes what the run was made of)
    s.keep_run_facts();
    // the tunnel settings may have been changed directly (Studio fields), and a part's file
    // written again (an STL exported anew): bring the setup in step
    s.case.sync_setup_parts();
    // the units in force are the case's own, when it has them
    fluidcraft_case::units::set_case_override(s.case.units.clone());
    s.refresh_auto();
    if !crate::journal::journaled(id, c.read_only) {
        let r = c.call(s, params);
        s.case.sync_setup();
        if !c.read_only {
            crate::parameters::settle(s, None);
        }
        s.refresh_auto();
        fluidcraft_case::units::set_case_override(s.case.units.clone());
        if !c.read_only {
            s.autosave(id);
        }
        return r;
    }
    let mut before = s.snapshot(id);
    let mut r = c.call(s, params.clone());
    // the setup follows changed parts and settings at once, so the case shows what a run uses
    s.case.sync_setup();
    // numbers that follow parameters are written, also over a change the command made to them
    let kept = crate::parameters::settle(s, Some(&before.case));
    if let (Ok(out), false) = (&mut r, kept.is_empty()) {
        if out.json.is_object() {
            out.json["bound_values_kept"] = json!(kept);
        }
    }
    // the flow of a 2D case was turned: the drag and the lift went with it, which is said
    if let (Ok(out), true) = (&mut r, c.batch && s.case.standard_directions() != before.case.standard_directions()) {
        let mut notes = out.json["notes"].as_array().cloned().unwrap_or_default();
        for n in s.case.reports_turned(&before.case).into_iter().map(Value::from) {
            if !notes.contains(&n) {
                notes.push(n);
            }
        }
        if out.json.is_object() && !notes.is_empty() {
            out.json["notes"] = notes.into();
        }
    }
    // the session's run takes its reports as they are now, on the derived parts and field functions
    // as they are now, also where a number of them follows a parameter
    let (now, was) = (&s.case, &before.case);
    if now.reports != was.reports || now.derived_parts != was.derived_parts || now.field_functions != was.field_functions || now.parameters != was.parameters {
        s.push_criteria();
    }
    // a changed part, speed or fluid moves the automatic choices; a picked model locks them
    s.refresh_auto();
    fluidcraft_case::units::set_case_override(s.case.units.clone());
    let changed = s.case != before.case || s.case_path != before.case_path || s.part != before.part;
    if changed {
        // Undo says what it takes back: "delete report "Drag"", "set inlet speed to 30 m/s"
        before.label = crate::labels::command(id, &c.summary, &params, r.as_ref().ok().map(|o| &o.json));
    }
    // a command that fails part-way may still have changed something: keep the undo point
    s.history.record(id, params, r.as_ref().err().map(|e| e.to_string()), changed.then_some(before));
    s.autosave(id);
    r
}

/// Run command `id` as a step of another command (clipboard.paste): no undo point or journal
/// entry of its own, as the command it is part of makes one.
pub(crate) fn run_inside(s: &mut Session, id: &str, params: Value) -> Result<Output, ApiError> {
    let c = find(id).ok_or_else(|| bad(format!("no command `{id}`")))?;
    let r = c.call(s, params);
    s.case.sync_setup();
    r
}

// ---------------------------------------------------------------- parameters and helpers

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ProbeSetParams {
    /// Name of the set: its reports are "<name> 1", "<name> 2", …
    pub name: String,
    /// CSV file of points: X, Y, Z in m on each line.
    pub path: PathBuf,
    /// The field every probe reads: a name such as "Turbulent kinetic energy" or {"name": "Velocity", "component": "x"}; the velocity magnitude when left out.
    #[serde(default, deserialize_with = "fluidcraft::reports::opt_field_ref")]
    pub field: Option<fluidcraft_case::scene::FieldRef>,
    /// The unit the values are shown in, of the field's kind ("km/h").
    #[serde(default)]
    pub display_unit: Option<String>,
}

/// The points of a probe set file: X, Y, Z of every line, a header line, blank lines and lines
/// starting with # skipped.
pub fn read_points(text: &str) -> Result<Vec<[f64; 3]>, String> {
    let mut out = vec![];
    for (i, line) in text.lines().enumerate() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let cells: Vec<&str> = l.split(|c: char| c == ',' || c == ';' || c == '\t' || c.is_whitespace()).filter(|c| !c.is_empty()).collect();
        let nums: Vec<Option<f64>> = cells.iter().map(|c| c.parse::<f64>().ok()).collect();
        if nums.len() >= 3 && nums[..3].iter().all(|n| n.is_some()) {
            out.push([nums[0].unwrap_or(0.0), nums[1].unwrap_or(0.0), nums[2].unwrap_or(0.0)]);
        } else if out.is_empty() && nums.iter().all(|n| n.is_none()) {
            // a header line
            continue;
        } else {
            return Err(format!("line {}: expected X, Y, Z in metres, found \"{l}\"", i + 1));
        }
    }
    if out.is_empty() {
        return Err("the file has no points (one line of X, Y, Z in metres for each)".into());
    }
    Ok(out)
}

fn probe_set(s: &mut Session, p: ProbeSetParams) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let text = std::fs::read_to_string(&path).map_err(|e| bad(format!("report.probe_set: {}: {e}", path.display())))?;
    let points = read_points(&text).map_err(|e| bad(format!("report.probe_set: {}: {e}", path.display())))?;
    if p.name.trim().is_empty() {
        return Err(bad("report.probe_set: give the set a name"));
    }
    let before = s.snapshot("");
    let mut names = vec![];
    for (i, at) in points.iter().enumerate() {
        let kind = fluidcraft::case::ReportKind::Probe { at: *at, quantity: Default::default(), field: Some(p.field.clone().unwrap_or_else(|| fluidcraft_case::scene::FieldRef::new("Velocity"))), at_part: None, field_unit: String::new() };
        let mut r = Report::new(&format!("{} {}", p.name.trim(), i + 1), kind);
        r.display_unit = p.display_unit.clone();
        crate::surface_reports::complete(&s.case, &mut r, None).map_err(bad)?;
        match s.apply(Edit::AddReport { report: r }) {
            Ok(_) => names.push(s.case.reports.iter().last().map(|r| r.name.clone()).unwrap_or_default()),
            Err(e) => {
                s.restore(before);
                return Err(bad(format!("report.probe_set: point {} of {}: {e}", i + 1, points.len())));
            }
        }
    }
    Ok(json!({"added": names, "points": points.len(), "note": if points.len() > crate::surface_reports::PROBE_SOFT_LIMIT { "more than 64 probes: a run reads each of them at every sample, which slows it" } else { "" }, "issues": issues(s)}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct NoParams {}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PathParam {
    /// File path. Relative paths are taken relative to the open case file's folder, or the
    /// server's working folder when no case file is open; absolute paths are safest.
    pub path: PathBuf,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct OptPath {
    /// File path; see `path` of case.open.
    pub path: Option<PathBuf>,
}

/// Unit of the STL coordinates: m, mm, cm, um (µm), in or ft.
#[derive(Deserialize, Serialize, JsonSchema, Clone, Copy, PartialEq, Debug)]
#[serde(rename_all = "lowercase")]
pub enum Unit {
    M,
    Mm,
    Cm,
    #[serde(alias = "µm", alias = "μm")]
    Um,
    In,
    Ft,
}

impl Unit {
    fn scale(self) -> f64 {
        self.length().metres()
    }

    fn of(scale: f64) -> Option<Unit> {
        [Unit::M, Unit::Mm, Unit::Cm, Unit::Um, Unit::In, Unit::Ft].into_iter().find(|u| u.scale() == scale)
    }

    /// The part's unit it is.
    fn length(self) -> fluidcraft::parts::LengthUnit {
        use fluidcraft::parts::LengthUnit;
        match self {
            Unit::M => LengthUnit::M,
            Unit::Mm => LengthUnit::Mm,
            Unit::Cm => LengthUnit::Cm,
            Unit::Um => LengthUnit::Um,
            Unit::In => LengthUnit::In,
            Unit::Ft => LengthUnit::Ft,
        }
    }
}

#[derive(Deserialize, Serialize, JsonSchema, Clone, Copy, PartialEq, Debug)]
#[serde(rename_all = "lowercase")]
pub enum Fluid {
    /// The library's air at 15 °C: ρ = 1.225 kg/m³, μ = 1.789e-5 Pa·s.
    Air,
    /// The library's fresh water at 20 °C: ρ = 998.2 kg/m³, μ = 1.002e-3 Pa·s.
    Water,
    /// The library's sea water at 15 °C: ρ = 1025.9 kg/m³, μ = 1.22e-3 Pa·s.
    #[serde(rename = "sea_water", alias = "sea water")]
    SeaWater,
}

impl Fluid {
    /// The library material's name.
    pub fn material(self) -> &'static str {
        match self {
            Fluid::Air => "Air",
            Fluid::Water => "Water",
            Fluid::SeaWater => "Sea water",
        }
    }
}

#[derive(Deserialize, Serialize, JsonSchema, Clone, Copy, PartialEq, Debug)]
#[serde(rename_all = "lowercase")]
pub enum Device {
    /// The GPU when one is found, else the CPU.
    Gpu,
    Cpu,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MeshPick {
    /// The mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
}

fn mesh_plan(s: &mut Session, p: MeshPick) -> Result<Output, ApiError> {
    let c = crate::automesh::automated_case(&s.case, p.mesh.as_deref()).map_err(bad)?;
    let plan = crate::fv::automated_plan(&c).map_err(state)?;
    Ok(crate::automesh::plan_json(&c.solver.mesh, &plan).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MeshGenerate {
    /// The mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// Also write the mesh here: a `.vtu` file for ParaView, or a folder for an OpenFOAM
    /// `polyMesh`. Relative paths are taken relative to the open case file's folder.
    #[serde(default)]
    pub path: Option<PathBuf>,
}

/// The mesh a mesh command is about: `mesh`, or the solver's.
fn mesh_arg(s: &Session, mesh: Option<&str>) -> Result<String, ApiError> {
    let name = mesh.map_or_else(|| s.case.solver.mesh.clone(), str::to_string);
    if s.case.meshes.by_name(&name).is_none() {
        return Err(bad(format!("there is no mesh \"{name}\"")));
    }
    Ok(name)
}

/// Write `mesh` to `path` as `format` ("vtu": one file for ParaView; "openfoam": the folder the
/// `polyMesh` files go in); `None` takes the format from the path (`.vtu`, else OpenFOAM).
/// Returns the format used.
fn write_mesh(mesh: &fluidcraft_mesh::PolyMesh, path: &Path, format: Option<&str>) -> Result<&'static str, String> {
    let vtu = match format.map(|f| f.trim().to_lowercase()).as_deref() {
        Some("vtu" | "vtk" | "paraview") => true,
        Some("openfoam" | "polymesh" | "foam") => false,
        Some(other) => return Err(format!("unknown mesh format \"{other}\": give vtu or openfoam")),
        None => path.extension().is_some_and(|e| e.eq_ignore_ascii_case("vtu")),
    };
    if vtu {
        fluidcraft_mesh::vtk::write_vtu(path, mesh, &[]).map_err(|e| e.to_string())?;
    } else {
        fluidcraft_mesh::foam::write(path, mesh).map_err(|e| e.to_string())?;
    }
    Ok(if vtu { "vtu" } else { "openfoam" })
}

fn mesh_generate(s: &mut Session, p: MeshGenerate) -> Result<Output, ApiError> {
    let name = mesh_arg(s, p.mesh.as_deref())?;
    let (made, recipe, source) = crate::mesh::obtain(&s.case, s.case_path.as_deref(), false, &name, s.part_box()).map_err(state)?;
    let mut r = crate::mesh::made_json(&name, &made, &recipe, source);
    if let Some(path) = p.path.map(|p| resolve(s, &p)) {
        write_mesh(&made.mesh, &path, None).map_err(|e| io(format!("{}: {e}", path.display())))?;
        r["wrote"] = json!(path);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MeshExport {
    /// The mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// Where to write it: a `.vtu` file, or, for OpenFOAM, the folder the `polyMesh` files go in
    /// (conventionally `constant/polyMesh`). Relative paths are taken relative to the open case
    /// file's folder. A name in OpenFOAM is one word, so "Part/Opening 1" is written as
    /// `Part_Opening_1`: `renamed` in the answer has those. mesh.import gives them their names back.
    pub path: PathBuf,
    /// `vtu` (ParaView) or `openfoam` (a polyMesh folder); from the path when left out: a `.vtu`
    /// path is VTU, anything else OpenFOAM.
    #[serde(default)]
    pub format: Option<String>,
}

fn mesh_export(s: &mut Session, p: MeshExport) -> Result<Output, ApiError> {
    let name = mesh_arg(s, p.mesh.as_deref())?;
    let path = resolve(s, &p.path);
    let (made, _, source) = crate::mesh::obtain(&s.case, s.case_path.as_deref(), false, &name, s.part_box()).map_err(state)?;
    let format = write_mesh(&made.mesh, &path, p.format.as_deref()).map_err(|e| io(format!("{}: {e}", path.display())))?;
    let m = &made.mesh;
    let mut r = json!({"mesh": name, "format": format, "wrote": path, "cells": m.n_cells(), "faces": m.n_faces(), "points": m.n_points(), "source": source});
    if format == "openfoam" {
        let names = || m.patches().iter().map(|p| p.name.as_str());
        let renamed: serde_json::Map<_, _> = names().zip(fluidcraft_mesh::foam::words(names())).filter(|(n, w)| n != w).map(|(n, w)| (n.to_string(), json!(w))).collect();
        if !renamed.is_empty() {
            r["renamed"] = json!(renamed);
        }
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MeshMake {
    /// The mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// Wait at most this many seconds for the mesh (0: start it and answer at once); until it is
    /// made when left out. While it is still being made the answer says where the mesher is.
    #[serde(default)]
    pub wait_s: Option<f64>,
}

fn mesh_make(s: &mut Session, p: MeshMake) -> Result<Output, ApiError> {
    let name = mesh_arg(s, p.mesh.as_deref())?;
    if p.wait_s.is_some_and(|w| !(w.is_finite() && w >= 0.0)) {
        return Err(bad("wait_s must be 0 or more seconds"));
    }
    // a script's commands run in order: it waits for its mesh
    let wait = p.wait_s.filter(|_| s.history.by != "script").map(|w| std::time::Duration::from_secs_f64(w.min(86_400.0)));
    let asked = crate::meshjob::make(&s.case, s.case_path.as_deref(), &name, s.part_box(), wait).map_err(state)?;
    if let crate::meshjob::Asked::Meshing(mut j) = asked {
        j["next"] = json!("still meshing: call mesh.make again to wait on and keep it, mesh.status to look, mesh.cancel to stop it");
        return Ok(j.into());
    }
    let (made, recipe, source) = crate::mesh::obtain(&s.case, s.case_path.as_deref(), true, &name, s.part_box()).map_err(state)?;
    let source = if asked == crate::meshjob::Asked::Made { crate::mesh::Source::Made } else { source };
    // an imported mesh's surfaces as its file has them now, for the boundaries and the case check
    if let Some(fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::File { surfaces, unit, .. } }) = s.case.meshes.by_name(&name).map(|m| &m.kind) {
        let now = crate::meshimport::surfaces_of(&made.mesh, *unit);
        if *surfaces != now {
            crate::meshimport::keep_surfaces(&mut s.case, &name, now);
        }
    }
    let m = s.case.meshes.find(&name).and_then(|i| s.case.meshes.get_mut(i)).expect("mesh_arg found it");
    // the same mesh again keeps its state: generating twice is no change to undo
    if m.generated.as_ref().map(|g| g.inputs_hash.as_str()) != Some(made.hash.as_str()) {
        m.generated = Some(made.state());
    }
    let mut r = crate::mesh::made_json(&name, &made, &recipe, source);
    r["up_to_date"] = json!(true);
    if let Some(st) = &m.generated {
        r["stored"] = json!(crate::mesh::stored_text(s.case_path.as_deref(), st));
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MeshCancel {
    /// The mesh whose meshing to stop; leave it out to stop every mesh being made.
    #[serde(default)]
    pub mesh: Option<String>,
}

fn mesh_cancel(s: &mut Session, p: MeshCancel) -> Result<Output, ApiError> {
    if let Some(m) = &p.mesh {
        mesh_arg(s, Some(m))?;
    }
    let jobs: Vec<_> = crate::meshjob::all().into_iter().filter(|j| p.mesh.as_ref().is_none_or(|m| *m == j.mesh)).collect();
    if jobs.is_empty() {
        let note = p.mesh.map_or_else(|| "no mesh is being made".to_string(), |m| format!("\"{m}\" is not being made"));
        return Ok(json!({"cancelled": [], "note": note}).into());
    }
    for j in &jobs {
        j.cancel();
    }
    // the mesher looks at the flag often: it has stopped by the time this answers
    let stopped: Vec<Value> = jobs
        .iter()
        .map(|j| {
            let how = match j.wait(Some(std::time::Duration::from_secs(5))) {
                Some(Err(e)) if e == crate::meshjob::CANCELLED => "cancelled",
                Some(Err(_)) => "failed before it stopped",
                Some(Ok(_)) => "made before it could stop (it is kept in memory; mesh.make keeps it with the case)",
                None => "stopping",
            };
            json!({"mesh": j.mesh, "ended": how, "seconds": (j.seconds() * 10.0).round() / 10.0})
        })
        .collect();
    Ok(json!({"cancelled": stopped, "note": "nothing was kept and the case did not change"}).into())
}

fn mesh_clear(s: &mut Session, p: MeshPick) -> Result<Output, ApiError> {
    let name = mesh_arg(s, p.mesh.as_deref())?;
    let m = s.case.meshes.find(&name).and_then(|i| s.case.meshes.get_mut(i)).expect("mesh_arg found it");
    let cleared = m.generated.take().is_some();
    let note = if cleared {
        "the next run meshes first; the mesh's file next to the case goes when the case is saved, and undo brings the mesh back"
    } else {
        "it had no generated mesh"
    };
    Ok(json!({"mesh": name, "cleared": cleared, "note": note}).into())
}

fn mesh_status(s: &mut Session, p: MeshPick) -> Result<Output, ApiError> {
    let name = mesh_arg(s, p.mesh.as_deref())?;
    let st = crate::mesh::status(&s.case, s.case_path.as_deref(), s.part_box(), &name).map_err(state)?;
    let mut r = serde_json::to_value(&st).map_err(|e| state(e.to_string()))?;
    r["quality"] = crate::mesh::checks_json(&st.quality);
    if let Some(j) = crate::meshjob::running(&name) {
        r["meshing"] = j.json();
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MeshImport {
    /// The mesh: a Gmsh `.msh` file, or an OpenFOAM case or `polyMesh` folder. Relative paths are
    /// taken relative to the open case file's folder.
    pub path: PathBuf,
    /// The unit of the file's coordinates: m, cm, mm, µm ("um"), in or ft; m when left out.
    #[serde(default)]
    pub unit: Option<fluidcraft::parts::LengthUnit>,
    /// How thick a 2D mesh is made along Z (it is extruded one cell thick, with empty front and
    /// back faces): metres, or a length with its unit ("5 mm"); 0.01 m when left out. A 3D mesh
    /// does not use it.
    #[serde(default)]
    pub thickness_2d: Option<Value>,
    /// Its name; the file's (or the OpenFOAM case's) name when left out.
    #[serde(default)]
    pub name: Option<String>,
}

/// The name an imported mesh gets from its file: a Gmsh file's name, an OpenFOAM case's.
fn imported_name(path: &Path) -> String {
    let name = |p: Option<&Path>| p.and_then(|p| p.file_name()).map(|n| n.to_string_lossy().into_owned());
    let n = if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("msh")) {
        path.file_stem().map(|n| n.to_string_lossy().into_owned())
    } else if path.file_name().is_some_and(|n| n == "polyMesh") {
        // <case>/constant/polyMesh
        let up = path.parent().filter(|c| c.file_name().is_some_and(|n| n == "constant")).and_then(Path::parent).or(path.parent());
        name(up)
    } else {
        name(Some(path))
    };
    n.filter(|n| !n.trim().is_empty()).unwrap_or_else(|| "Imported mesh".into())
}

fn mesh_import(s: &mut Session, p: MeshImport) -> Result<Output, ApiError> {
    import_mesh(s, p, None)
}

/// [`mesh_import`], with the flow at the mesh's `inlet` when it is known: its speed (m/s) and
/// direction.
fn import_mesh(s: &mut Session, p: MeshImport, flow: Option<(f64, [f64; 3])>) -> Result<Output, ApiError> {
    use fluidcraft::case::{MeshKind, MeshSpec, PolySource, THICKNESS_2D};
    use fluidcraft_case::setup::BoundaryKind;
    let path = resolve(s, &p.path);
    if !path.exists() {
        return Err(bad(format!("there is no file or folder {}", path.display())));
    }
    let unit = p.unit.unwrap_or(fluidcraft::parts::LengthUnit::M);
    let thickness_2d = match &p.thickness_2d {
        Some(v) => {
            let t = crate::values::mesh_length(v, false).map_err(bad)?.metres(0.0);
            if !(t > 0.0 && t.is_finite()) {
                return Err(bad("the 2D thickness must be above 0 m"));
            }
            Some(t)
        }
        None => None,
    };
    let name = p.name.filter(|n| !n.trim().is_empty()).unwrap_or_else(|| imported_name(&path));
    let mut c = s.case.clone();
    let i = c.meshes.add(MeshSpec::new(name, MeshKind::Polyhedral { source: PolySource::File { path: path.clone(), unit, thickness_2d, surfaces: vec![] } }));
    let name = c.meshes.get(i).map(|m| m.name.clone()).unwrap_or_default();
    // read now, and kept in memory for the scene and the run: a file that cannot be read changes nothing
    let (made, _, _) = crate::mesh::obtain(&c, s.case_path.as_deref(), false, &name, s.part_box()).map_err(state)?;
    let surfaces = crate::meshimport::surfaces_of(&made.mesh, unit);
    crate::meshimport::keep_surfaces(&mut c, &name, surfaces.clone());
    // an imported mesh is for the finite-volume solver: it takes it, so the case runs as it is
    // (steady, k-omega SST when the case was a lattice one), with no part needed
    if !c.solver.method.is_fv() {
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst } })
            .map_err(bad)?;
    }
    let was = c.before_the_mesh_changes();
    c.solver.mesh = name.clone();
    // the run starts from the case's own speed: the same as the inlet's
    if let Some((speed, _)) = flow {
        c.tunnel.speed = speed;
    }
    // each of its surfaces gets a boundary, unless one takes it already (an inlet put aside with
    // another mesh that has a surface of the same name comes back for it); then the tunnel's own
    // inlet, on a side of a domain this mesh does not have, makes way for the mesh's
    c.inlets_follow_the_mesh();
    let boundaries = crate::meshimport::map_surfaces(&mut c, &surfaces);
    if let Some((speed, direction)) = flow {
        if let Some(b) = c.setup.regions.0.first_mut().and_then(|r| r.boundaries.0.iter_mut().find(|b| b.name == "inlet")) {
            b.kind = BoundaryKind::inlet(speed, direction);
        }
    }
    c.follow_the_mesh(was);
    let notes = c.followed_the_mesh(&s.case);
    s.case = c;
    let two_d = crate::meshimport::is_2d(&path, &made.mesh);
    let seen = crate::meshimport::Preview::of(&made.mesh, two_d);
    let mut warnings = crate::meshimport::size_warnings(&s.case, s.part_box(), seen.longest() / unit.metres(), unit);
    warnings.extend(made.warnings.iter().cloned());
    let patches: Vec<Value> = seen.patches.iter().map(|(n, t, f)| json!({"name": n, "type": t, "faces": f})).collect();
    let mut r = json!({
        "mesh": name,
        "file": path,
        "unit": unit.label(),
        "two_d": two_d,
        "cells": seen.cells,
        "faces": seen.faces,
        "points": seen.points,
        "extents": crate::meshcheck::extents_json(seen.lo, seen.hi),
        "patches": patches,
        "boundaries": boundaries,
        "warnings": warnings,
        "next": format!("the finite-volume solver now runs on it (no part needed); value.set on node \"meshes/{name}\" changes its unit or 2D thickness; boundary.set changes a boundary's type, setup.rename its name"),
    });
    if two_d {
        r["thickness_2d"] = json!(thickness_2d.unwrap_or(THICKNESS_2D));
    }
    if !notes.is_empty() {
        r["notes"] = json!(notes);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MeshAirfoil {
    /// The section: a NACA four-digit code such as "0012" or "2412".
    pub naca: String,
    /// The chord: metres or a length with its unit; 1 m when left out.
    #[serde(default)]
    pub chord: Option<Value>,
    /// Angle of attack, degrees: the flow's direction at the inlet (0 when left out).
    #[serde(default)]
    pub alpha_deg: Option<f64>,
    /// Reynolds number on the chord; it sets the inlet speed from the fluid's viscosity. The
    /// case's own (inlet speed, chord, viscosity) when left out.
    #[serde(default)]
    pub reynolds: Option<f64>,
    /// y+ of the first cell for the first cell's height (1 when left out).
    #[serde(default)]
    pub y_plus: Option<f64>,
    /// Height of the first cell, instead of from y+.
    #[serde(default)]
    pub first_cell: Option<Value>,
    /// Growth of the cell height from layer to layer, 1.02 to 1.5 (1.15 when left out).
    #[serde(default)]
    pub growth: Option<f64>,
    /// How far out the circle is, in chords (100 when left out).
    #[serde(default)]
    pub radius_chords: Option<f64>,
    /// Points around the wall (240 when left out).
    #[serde(default)]
    pub points_around: Option<usize>,
    /// A sharp trailing edge, as NASA's Turbulence Modeling Resource has it, instead of the
    /// original formula's, 0.25 % of the chord thick. An O-grid is skewed at a sharp edge, so the
    /// default is the blunt one.
    #[serde(default)]
    pub sharp: bool,
    /// How thick the 2D mesh is along Z; 0.01 m when left out.
    #[serde(default)]
    pub thickness: Option<Value>,
    /// The mesh's name; "NACA 0012" when left out.
    #[serde(default)]
    pub name: Option<String>,
}

fn mesh_airfoil(s: &mut Session, p: MeshAirfoil) -> Result<Output, ApiError> {
    let length = |v: &Value| -> Result<f64, ApiError> {
        let m = crate::values::mesh_length(v, false).map_err(bad)?.metres(0.0);
        if m > 0.0 && m.is_finite() { Ok(m) } else { Err(bad("a length must be above 0 m")) }
    };
    let chord = p.chord.as_ref().map(length).transpose()?.unwrap_or(1.0);
    let code: String = p.naca.chars().filter(|c| c.is_ascii_digit()).collect();
    fluidcraft_mesh::airfoil::parse_naca4(&p.naca).map_err(bad)?;
    // Reynolds number on the chord and the inlet speed it comes with
    let nu = crate::fields::fv_viscosity(&s.case);
    let speed_now = crate::fv::context(&s.case, None).speed;
    let re = p.reynolds.unwrap_or(speed_now * chord / nu);
    if !(re > 0.0 && re.is_finite()) {
        return Err(bad("the Reynolds number must be above 0"));
    }
    let speed = if p.reynolds.is_some() { re * nu / chord } else { speed_now };
    // the first cell: from y+ with a flat plate's friction, Cf = 0.026 Re^(-1/7)
    let y_plus = p.y_plus.unwrap_or(1.0);
    let first = match &p.first_cell {
        Some(v) => length(v)?,
        None => {
            let cf = 0.026 * re.powf(-1.0 / 7.0);
            y_plus * chord / (re * (0.5 * cf).sqrt())
        }
    };
    let mut spec = fluidcraft_mesh::airfoil::AirfoilSpec::new(&code, chord);
    spec.sharp = p.sharp;
    spec.first = first;
    spec.alpha_deg = p.alpha_deg.unwrap_or(0.0);
    if let Some(g) = p.growth {
        spec.growth = g;
    }
    if let Some(r) = p.radius_chords {
        spec.radius = r;
    }
    if let Some(n) = p.points_around {
        spec.around = n;
    }
    let made = fluidcraft_mesh::airfoil::generate(&spec).map_err(bad)?;
    let file = crate::mesh::ownfiles::write(s.case_path.as_deref(), &format!("naca{code}"), &made.msh).map_err(state)?;
    let name = p.name.clone().filter(|n| !n.trim().is_empty()).unwrap_or_else(|| format!("NACA {code}"));
    // the flow comes in along the angle of attack at the speed the Reynolds number asks for; the
    // case's drag and lift are along it and square to it (Case::follow_the_mesh)
    let alpha = spec.alpha_deg.to_radians();
    let flow = [alpha.cos(), alpha.sin(), 0.0];
    let mut r = import_mesh(s, MeshImport { path: file.clone(), unit: None, thickness_2d: p.thickness.clone(), name: Some(name.clone()) }, Some((speed, flow)))?.json;
    // a section is run for its drag and its lift: a new case has only the lift's force
    if s.case.reports.find("Lift coefficient").is_none() {
        s.case.reports.add(Report::coefficient("Lift coefficient", s.case.standard_directions()[1]));
        s.case.monitors.add(Monitor::of("Lift coefficient monitor", &["Lift coefficient"]));
    }
    r["airfoil"] = json!({"naca": code, "file": file, "chord": chord, "alpha_deg": spec.alpha_deg, "reynolds": re, "inlet_speed": speed, "first_cell": first, "y_plus": y_plus, "growth": spec.growth, "layers": made.layers, "cells": made.cells, "radius_chords": spec.radius});
    r["next"] = json!("run.start runs it. The reports Drag coefficient (along the flow) and Lift coefficient (square to it) divide by chord × thickness; a 2D case has no Z flow, so keep the front and back empty. For another angle of attack keep the mesh and turn the flow: case.set angle_of_attack, or a study of it (study.start)");
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct CheckPick {
    /// The mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// How many of the worst cells of each quality number to list with their centre's X, Y and Z
    /// (5 when left out, at most 100; 0 for none).
    #[serde(default)]
    pub worst: Option<usize>,
}

fn mesh_check(s: &mut Session, p: CheckPick) -> Result<Output, ApiError> {
    let name = mesh_arg(s, p.mesh.as_deref())?;
    let worst = p.worst.unwrap_or(5).min(100);
    Ok(crate::meshcheck::check(&s.case, s.case_path.as_deref(), &name, s.part_box(), worst).map_err(state)?.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ControlAdd {
    /// The automated mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// Its name; leave it out for "Surface control 1", "Surface control 2", …
    #[serde(default)]
    pub name: Option<String>,
    /// The part surfaces it covers, by the names mesh.plan's `surfaces` gives ("Ball/Surface");
    /// `*` stands for any run of characters, so "Wing/*" covers every surface of part Wing.
    #[serde(default)]
    pub surfaces: Vec<String>,
    /// Cell size on them: metres, a length with its unit ("12 mm"), or a share of the base size
    /// ("5 %"), which follows the base size. Leave it out to keep the mesh's surface cell size.
    #[serde(default)]
    pub size: Option<Value>,
    /// Prism layers on them: "same" (as the mesh has them; the default) or "off".
    #[serde(default)]
    pub prism_layers: Option<fluidcraft::case::SurfaceLayers>,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ControlSet {
    /// The automated mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// The surface control to change.
    pub name: String,
    /// A new name for it.
    #[serde(default)]
    pub rename: Option<String>,
    /// The part surfaces it covers, all of them (the list is replaced).
    #[serde(default)]
    pub surfaces: Option<Vec<String>>,
    /// Cell size on them: metres, "12 mm", or "5 %" of the base size; "same" gives them the
    /// mesh's surface cell size again.
    #[serde(default)]
    pub size: Option<Value>,
    /// Prism layers on them: "same" (as the mesh has them) or "off".
    #[serde(default)]
    pub prism_layers: Option<fluidcraft::case::SurfaceLayers>,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ControlPick {
    /// The automated mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// The surface control.
    pub name: String,
}

/// A surface control's cell size as given: `None` for "same" (the mesh's surface cell size).
fn control_size(v: &Value) -> Result<Option<fluidcraft::case::MeshLength>, ApiError> {
    if let Value::String(t) = v {
        if matches!(t.trim().to_lowercase().as_str(), "same" | "auto" | "") {
            return Ok(None);
        }
    }
    crate::values::mesh_length(v, true).map(Some).map_err(|e| bad(format!("size: {e}")))
}

/// Change the surface controls of automated mesh `mesh` with `f`, which names the control to
/// answer with (none after a delete). Nothing changes when the result cannot make a mesh.
fn edit_controls(
    s: &mut Session,
    mesh: &str,
    f: impl FnOnce(&mut Vec<fluidcraft::case::SurfaceControl>) -> Result<Option<String>, String>,
) -> Result<Output, ApiError> {
    let controls = crate::automesh::controls_mut(&mut s.case, mesh).map_err(bad)?;
    let mut next = controls.clone();
    let name = f(&mut next.surfaces).map_err(bad)?;
    if let Some(e) = next.problem() {
        return Err(bad(e));
    }
    *controls = next;
    Ok(crate::automesh::control_result(&s.case, mesh, name.as_deref()).into())
}

/// The index of surface control `name` in `list`, or why there is none.
fn control_index(list: &[fluidcraft::case::SurfaceControl], mesh: &str, name: &str) -> Result<usize, String> {
    list.iter().position(|c| c.name == name).ok_or_else(|| {
        let names: Vec<&str> = list.iter().map(|c| c.name.as_str()).collect();
        let has = if names.is_empty() { "it has none".to_string() } else { format!("it has: {}", names.join(", ")) };
        format!("mesh \"{mesh}\" has no surface control \"{name}\" ({has})")
    })
}

fn mesh_control_add(s: &mut Session, p: ControlAdd) -> Result<Output, ApiError> {
    let mesh = mesh_arg(s, p.mesh.as_deref())?;
    let size = p.size.as_ref().map(control_size).transpose()?.flatten();
    edit_controls(s, &mesh, |list| {
        let name = match p.name.as_deref().map(str::trim) {
            Some(n) => n.to_string(),
            None => (1..).map(|i| format!("Surface control {i}")).find(|n| list.iter().all(|c| &c.name != n)).expect("a free name"),
        };
        if list.iter().any(|c| c.name == name) {
            return Err(format!("mesh \"{mesh}\" already has a surface control \"{name}\""));
        }
        list.push(fluidcraft::case::SurfaceControl { name: name.clone(), surfaces: p.surfaces, size, prism_layers: p.prism_layers.unwrap_or_default() });
        Ok(Some(name))
    })
}

fn mesh_control_set(s: &mut Session, p: ControlSet) -> Result<Output, ApiError> {
    let mesh = mesh_arg(s, p.mesh.as_deref())?;
    let size = p.size.as_ref().map(control_size).transpose()?;
    edit_controls(s, &mesh, |list| {
        let i = control_index(list, &mesh, &p.name)?;
        let name = p.rename.as_deref().map_or(p.name.clone(), |n| n.trim().to_string());
        if name != p.name && list.iter().any(|c| c.name == name) {
            return Err(format!("mesh \"{mesh}\" already has a surface control \"{name}\""));
        }
        let c = &mut list[i];
        c.name = name.clone();
        if let Some(v) = p.surfaces {
            c.surfaces = v;
        }
        if let Some(v) = size {
            c.size = v;
        }
        if let Some(v) = p.prism_layers {
            c.prism_layers = v;
        }
        Ok(Some(name))
    })
}

fn mesh_control_delete(s: &mut Session, p: ControlPick) -> Result<Output, ApiError> {
    let mesh = mesh_arg(s, p.mesh.as_deref())?;
    edit_controls(s, &mesh, |list| {
        list.remove(control_index(list, &mesh, &p.name)?);
        Ok(None)
    })
}

pub(crate) fn resolve(s: &Session, p: &Path) -> PathBuf {
    if p.is_absolute() {
        return p.to_path_buf();
    }
    match s.case_path.as_ref().and_then(|c| c.parent()) {
        Some(d) if !d.as_os_str().is_empty() => d.join(p),
        _ => p.to_path_buf(),
    }
}

/// Where a command writes: `path` when it was given one, else `name` in the case's output folder,
/// where its runs are. The whole path, since who asked may work in another folder than this program.
pub(crate) fn to_write(s: &Session, path: Option<PathBuf>, name: &str) -> PathBuf {
    let p = path.map_or_else(|| s.output_dir().join(name), |p| resolve(s, &p));
    std::path::absolute(&p).unwrap_or(p)
}

pub(crate) fn issues(s: &Session) -> Value {
    issues_json(s.issues())
}

/// `list` as the commands return issues.
fn issues_json(list: Vec<fluidcraft::case::CaseIssue>) -> Value {
    json!(list
        .into_iter()
        .map(|i| {
            let mut v = serde_json::to_value(&i).unwrap_or_default();
            v["error"] = json!(i.is_error());
            v
        })
        .collect::<Vec<_>>())
}

/// Flow numbers the settings give, and for the lattice Boltzmann solver the lattice (grid, cells,
/// memory, time step), before anything is built. A finite-volume case has no lattice: its mesh is
/// made around the part when it runs, so these are left out (`mesh.plan` has the cells an
/// automated mesh is planned to have).
fn derived(s: &Session) -> Value {
    let Some(part) = &s.part else { return of_a_section(&s.case) };
    let o = s.case.tunnel_opts();
    let size = part.size.map(|v| v * o.scale);
    // around the parts the free stream meets the part; inside them the passages have their own speed and width
    let passage = s.case.fluid_inside().then(|| crate::inside::passages_of(&s.case)).flatten();
    let (speed, l) = passage.as_ref().map_or((o.speed, size[1].max(size[2])), |p| p.fastest.unwrap_or((0.0, p.diameter)));
    let fv = s.case.solver.method.is_fv();
    let lattice = if fv {
        None
    } else {
        match level_grids(size, &o) {
            Ok(g) => Some(g),
            Err(e) => return json!({ "error": e }),
        }
    };
    let re = speed * l / o.nu;
    let u_lat = fluidcraft::tunnel::lattice_speed(&o, size);
    let tau = 3.0 * u_lat * o.cells as f64 / re.max(1e-30) + 0.5;
    use fluidcraft::tunnel::{les_name, takes_law, takes_les};
    let wall_law = takes_law(o.wall_treatment, tau, re);
    // the lattice Boltzmann solver and the pressure-based solver with a constant density keep the density constant: the Mach
    // number says how far that holds (a case without an inlet, such as a drop, has no speed to
    // take it from); the density-based solver's free stream has a Mach number of its own, and so has the
    // pressure-based solver's ideal gas (the speed over the gas's own speed of sound)
    use fluidcraft_case::regime::{gas_mach, is_gas, INCOMPRESSIBLE_BELOW_MACH, SHOCKS_FROM_MACH};
    let stream = crate::advice::stream(&s.case);
    let gas = crate::advice::gas(&s.case);
    let mach = stream.as_ref().filter(|f| f.speed != 0.0).and_then(|f| f.mach.or_else(|| gas.as_ref().and_then(|g| g.mach)).or_else(|| gas_mach(f.speed, f.density)));
    let compressible = stream.as_ref().is_some_and(|f| f.mach.is_some());
    let mach_note = match (&stream, mach) {
        (_, Some(m)) if gas.is_some() && m < INCOMPRESSIBLE_BELOW_MACH => "ideal gas on the pressure-based solver: below Mach 0.3 the density hardly changes, and a constant density is faster",
        (_, Some(m)) if gas.is_some() && m < SHOCKS_FROM_MACH => "compressible: the pressure-based solver lets the gas compress (an ideal gas with heat, up to about Mach 0.8); it has no shock capturing",
        (_, Some(_)) if gas.is_some() => "compressible, with shock waves possible: the pressure-based solver does not capture them (the density-based solver does)",
        (_, Some(m)) if compressible && m < INCOMPRESSIBLE_BELOW_MACH => "compressible, but slow: below Mach 0.3 the density-based solver converges slowly and the pressure-based one does better",
        (_, Some(_)) if compressible => "compressible: the density-based solver lets the gas compress and captures shock waves (inviscid, laminar or k-ω SST flow)",
        (_, Some(m)) if m < INCOMPRESSIBLE_BELOW_MACH => "incompressible: a constant density holds",
        (_, Some(_)) => "this solver is incompressible: the result leaves out density changes (from Mach 0.3) and shock waves (from about Mach 0.7; the density-based solver captures them); the fluid is taken as air at 15 °C",
        (Some(f), None) if f.speed == 0.0 && is_gas(f.density) => "not computed: the case has no inlet speed",
        (Some(_), None) => "not computed: FluidCraft gives a Mach number for a gas only",
        (None, None) => "not computed: the case's fluid is not known",
    };
    let mut j = json!({
        "part_size_m": size,
        "reference_length_m": l,
        // no opening says how fast it flows: no number, rather than 0
        "reynolds": (speed > 0.0 || passage.is_none()).then_some(re),
        "mach": mach,
        "mach_regime": mach.map(fluidcraft_case::regime::MachRegime::of),
        "mach_note": mach_note,
    });
    if let Some(from) = s.case.wind_from() {
        j["wind_from"] = json!(from);
    }
    if let Some(angle) = s.case.angle_of_attack() {
        j["angle_of_attack"] = json!(angle);
    }
    let Some(grids) = lattice else {
        j["mesh_note"] = json!("a finite-volume run meshes the part itself, so the lattice's grid, cells, memory, LES switch and time step do not apply: mesh.plan gives the cells its automated mesh is planned to have, mesh.status the mesh made");
        return j;
    };
    let (dims, dx) = (grids[0].dims(), grids[0].dx);
    let (cells, updates) = level_cells(&grids);
    let lattice = json!({
        "grid": dims,
        "cells": cells,
        "cell_size_m": dx,
        "levels": grids.len(),
        "finest_cell_size_m": grids.last().map(|g| g.dx),
        "cell_updates_per_step": updates,
        "memory_gb": memory_of(cells, &o) as f64 / 1e9,
        "les": takes_les(tau),
        "wall_law": wall_law,
        "les_note": match (takes_les(tau), wall_law) {
            (true, true) => format!("the grid under-resolves this Reynolds number: {} is switched on, the walls take the friction of the law of the wall, and results are indicative only", les_name(&o)),
            (true, false) => format!("the grid under-resolves this Reynolds number: {} is switched on and results are indicative only", les_name(&o)),
            _ => "laminar and resolved".into(),
        },
        "flow_through_time_s": dims[0] as f64 * dx / o.speed,
        "time_step_s": dx * u_lat / o.speed,
    });
    if let (Value::Object(a), Value::Object(b)) = (&mut j, lattice) {
        a.extend(b);
    }
    j
}

/// The flow numbers of a case without a part, whose body is in its 2D mesh, as a wing section's is (mesh.airfoil): the
/// chord, the Reynolds number on it and the angle of the flow round it.
fn of_a_section(case: &Case) -> Value {
    let mut c = case.clone();
    c.sync_setup();
    let Some(f) = crate::advice::two_d_facts(&c) else { return Value::Null };
    let mut j = json!({"reference_length_m": f.chord, "reynolds": f.reynolds});
    if let Some(angle) = c.angle_of_attack() {
        j["angle_of_attack"] = json!(angle);
    }
    j
}

fn tunnel(s: &Session) -> Value {
    let o = &s.case.tunnel;
    let mut j = json!({
        "part": o.stl,
        "unit": Unit::of(o.scale),
        "scale": o.scale,
        "speed_m_s": o.speed,
        // the fluid is the material of the tunnel's physics
        "fluid": s.case.tunnel_material().map(|m| m.name),
        "nu_m2_s": o.nu,
        "rho_kg_m3": o.rho,
        "init": o.init,
        "refinement": o.refinement,
        "out": o.out,
    });
    // a case with parts is made from them, not from `part` and `unit`
    if !o.parts.is_empty() {
        j["parts"] = json!(o.parts);
    }
    j
}

fn whole_case(s: &Session) -> Value {
    let c = &s.case;
    json!({
        "tunnel": tunnel(s),
        "meshes": c.meshes,
        "solver": c.solver,
        "stopping": c.stopping,
        "reports": c.reports,
        "monitors": c.monitors,
        "scenes": c.scenes,
        "setup": c.setup,
        "parameters": c.parameters,
        "bindings": c.bindings,
        "issues": issues(s),
        "derived": derived(s),
    })
}

// ---------------------------------------------------------------- check, undo, journal, scripts

fn advice_list(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let list = s.issues();
    // errors first, then warnings, then tips (each group keeps the order of the tree)
    let rank = |i: &&fluidcraft::case::CaseIssue| match i.severity {
        fluidcraft::case::Severity::Error => 0,
        fluidcraft::case::Severity::Warning => 1,
        fluidcraft::case::Severity::Info => 2,
    };
    let mut ranked: Vec<&fluidcraft::case::CaseIssue> = list.iter().filter(|i| fluidcraft_advisor::is_advice(&i.rule)).collect();
    ranked.sort_by_key(rank);
    let advice: Vec<Value> = ranked
        .into_iter()
        .map(|i| {
            let mut v = serde_json::to_value(i).unwrap_or_default();
            if let Some(r) = fluidcraft_advisor::rule(&i.rule) {
                v["category"] = json!(r.category);
                v["title"] = json!(r.title);
                v["why"] = json!(r.why);
                v["source"] = json!(r.source);
            }
            v["accepted"] = json!(fluidcraft_advisor::is_accepted(i));
            if let Some(p) = fluidcraft_advisor::plain_for(i) {
                v["plain"] = json!(p);
            }
            v
        })
        .collect();
    let f = s.advice_facts();
    let verdict = fluidcraft_advisor::verdict(&list, f.run.as_ref(), &f.study);
    // The one thing to start with, in plain words, before the detail.
    let main = fluidcraft_advisor::main_problem(&list).map(|i| json!({"rule": i.rule, "node": i.node, "plain": fluidcraft_advisor::plain_for(i), "message": i.message}));
    Ok(json!({"verdict": verdict, "main_problem": main, "advice": advice, "accepted": s.case.accepted, "run_checked": f.run.is_some_and(|r| r.finished || r.failed.is_some())})
        .into())
}

fn advice_rules(_: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let rules: Vec<Value> = fluidcraft_advisor::RULES
        .iter()
        .map(|r| {
            let mut v = serde_json::to_value(r).unwrap_or_default();
            v["plain"] = json!(fluidcraft_advisor::plain(r.id));
            v
        })
        .collect();
    Ok(json!({"rules": rules}).into())
}

fn case_check(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let list = s.prerun_issues();
    let folders = ["geometry", "regions", "physics", "meshes", "solvers", "stopping", "reports", "plots", "scenes"];
    let status: Map<String, Value> = folders
        .iter()
        .map(|f| {
            let st = match fluidcraft::case::CaseIssue::status(&list, &(*f).into()) {
                Some(fluidcraft::case::Severity::Error) => "error",
                Some(fluidcraft::case::Severity::Warning) => "warning",
                _ => "ok",
            };
            (f.to_string(), json!(st))
        })
        .collect();
    let missing = s.missing_for_run();
    let can_run = !fluidcraft::case::CaseIssue::blocks_run(&list) && missing.is_none();
    let mut r = json!({"issues": issues_json(list), "status": status, "can_run": can_run, "verdict": s.verdict()});
    if let Some(m) = missing {
        r["next_step"] = json!(m);
    }
    Ok(r.into())
}

fn setup_get(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    Ok(json!({"setup": s.case.setup, "synonyms": fluidcraft_case::setup::synonyms().iter().map(|(a, b, c)| json!({"fluidcraft": a, "star_ccm": b, "fluent": c})).collect::<Vec<_>>()}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NameParam {
    /// The object's name.
    pub name: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SetupRename {
    /// What is renamed.
    pub kind: fluidcraft_case::setup::SetupKind,
    pub name: String,
    /// The region of a boundary.
    #[serde(default)]
    pub region: Option<String>,
    pub new_name: String,
}

fn setup_rename(s: &mut Session, p: SetupRename) -> Result<Output, ApiError> {
    // the one rename of setup objects: the setup's references and the case's follow (a wind
    // tunnel's part is renamed with its setup part)
    let node = crate::setupedit::rename_in_case(&mut s.case, p.kind, &p.name, p.region.as_deref(), &p.new_name).map_err(bad)?;
    Ok(json!({"node": node, "issues": issues(s)}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SetupDuplicate {
    /// What is duplicated.
    pub kind: fluidcraft_case::setup::SetupKind,
    pub name: String,
    /// The region of a boundary, zone, periodic pair or interface.
    #[serde(default)]
    pub region: Option<String>,
}

fn setup_duplicate(s: &mut Session, p: SetupDuplicate) -> Result<Output, ApiError> {
    use fluidcraft_case::setup::SetupKind;
    let region = p.region.as_deref();
    let new = match p.kind {
        SetupKind::Region => crate::setupedit::duplicate_region(&mut s.case.setup, &p.name).map_err(bad)?,
        SetupKind::Part => {
            if !s.case.tunnel.parts.is_empty() {
                return Err(bad("this wind tunnel is made of parts and its setup has a part for each: duplicate a part with its Duplicate in the Geometry folder (parts.add with the same source), not setup.duplicate"));
            }
            crate::setupedit::duplicate_part(&mut s.case.setup, &p.name).map_err(bad)?
        }
        kind => {
            let (cmd, params) = crate::nodeactions::setup_copy(&s.case.setup, kind, &p.name, region).ok_or_else(|| bad(format!("no {} named \"{}\" that can be duplicated (a solid of a part needs a part that is not a solid yet)", crate::setupedit::word(kind), p.name)))?;
            let before = crate::setupedit::names(&mut s.case.setup, kind, region).map_err(bad)?;
            run_inside(s, cmd, params)?;
            let after = crate::setupedit::names(&mut s.case.setup, kind, region).map_err(bad)?;
            let new = after.into_iter().find(|n| !before.contains(n)).ok_or_else(|| bad("the copy was not made"))?;
            crate::setupedit::place_after(&mut s.case.setup, kind, region, &new, &p.name).map_err(bad)?;
            new
        }
    };
    let node = crate::setupedit::node_of(p.kind, &new, region);
    Ok(json!({"node": node, "name": new, "issues": issues(s)}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SetupMove {
    /// What is moved.
    pub kind: fluidcraft_case::setup::SetupKind,
    pub name: String,
    /// The region of a boundary, zone, periodic pair or interface.
    #[serde(default)]
    pub region: Option<String>,
    /// How many places: -1 one earlier, 1 one later, 3 three later.
    pub by: isize,
}

fn setup_move(s: &mut Session, p: SetupMove) -> Result<Output, ApiError> {
    let node = crate::setupedit::move_object(&mut s.case.setup, p.kind, &p.name, p.region.as_deref(), p.by).map_err(bad)?;
    Ok(json!({"node": node, "issues": issues(s)}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MaterialSet {
    /// The material with its new values; `name` says which one.
    pub material: fluidcraft_case::setup::Material,
}

fn material_set(s: &mut Session, p: MaterialSet) -> Result<Output, ApiError> {
    let node = crate::setupedit::set_material(&mut s.case.setup, p.material).map_err(bad)?;
    Ok(json!({"node": node, "issues": issues(s)}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct MaterialLibraryList {
    /// Words to look for in the name, state and source of the materials (all must be found).
    #[serde(default)]
    pub search: Option<String>,
}

fn material_library_list(s: &mut Session, p: MaterialLibraryList) -> Result<Output, ApiError> {
    let found = crate::matlib::search(p.search.as_deref()).map_err(bad)?;
    let list: Vec<Value> = found
        .iter()
        .map(|e| {
            let m = &e.material;
            json!({
                "name": m.name, "origin": e.origin, "state": e.state,
                "temperature_c": e.temperature_k.map(|t| (t - 273.15 + 1e-9).max(-273.15)),
                "density": m.density, "viscosity": m.viscosity,
                "specific_heat": m.thermal.map(|t| t.specific_heat), "conductivity": m.thermal.map(|t| t.conductivity),
                "temperature_dependent": fluidcraft_case::property_law::Property::ALL.iter().filter(|p| m.laws.law(**p).is_some()).map(|p| p.id()).collect::<Vec<_>>(),
                "source": e.source, "in_case": s.case.setup.materials.find(&m.name).is_some(),
            })
        })
        .collect();
    Ok(json!({"count": list.len(), "materials": list, "user_library": crate::matlib::user_path()}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MaterialLibraryAdd {
    /// The library material's name.
    pub name: String,
    /// The name it gets in the case (default: its library name).
    #[serde(default, rename = "as")]
    pub as_name: Option<String>,
}

fn material_library_add(s: &mut Session, p: MaterialLibraryAdd) -> Result<Output, ApiError> {
    let e = crate::matlib::find(&p.name).map_err(bad)?;
    let mut m = e.material;
    if let Some(n) = p.as_name.filter(|n| !n.trim().is_empty()) {
        m.name = n.trim().to_string();
    }
    let mut j = serde_json::to_value(&m).map_err(|e| bad(e.to_string()))?;
    j.as_object_mut().map(|o| o.remove("provenance"));
    let mut out = run_inside(s, "material.add", json!({"material": j}))?;
    if out.json.is_object() {
        out.json["source"] = json!(e.source);
    }
    Ok(out)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MaterialLibrarySave {
    /// The name of a material of the case (or a built-in one).
    pub material: String,
}

fn material_library_save(s: &mut Session, p: MaterialLibrarySave) -> Result<Output, ApiError> {
    let m = s.case.setup.material(&p.material).ok_or_else(|| bad(format!("no material named \"{}\" in the case", p.material)))?;
    crate::matlib::save(&m, "saved from a case by the user").map_err(bad)?;
    Ok(json!({"saved": m.name, "user_library": crate::matlib::user_path()}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MaterialLibraryDelete {
    /// The name of a material of your own library.
    pub name: String,
}

fn material_library_delete(_: &mut Session, p: MaterialLibraryDelete) -> Result<Output, ApiError> {
    if !crate::matlib::delete(&p.name).map_err(bad)? {
        return Err(bad(format!("your library has no material named \"{}\" (the compiled-in and built-in materials cannot be deleted)", p.name)));
    }
    Ok(json!({"deleted": p.name, "user_library": crate::matlib::user_path()}).into())
}

fn physics_choices(s: &mut Session, p: NameParam) -> Result<Output, ApiError> {
    let c = s.case.setup.physics.by_name(&p.name).ok_or_else(|| bad(format!("no physics named \"{}\"", p.name)))?;
    Ok(json!({"physics": c, "choices": s.case.physics_choices(c)}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RegionParam {
    /// The region's name.
    pub region: String,
}

fn boundary_choices(s: &mut Session, p: RegionParam) -> Result<Output, ApiError> {
    let r = s.case.setup.regions.by_name(&p.region).ok_or_else(|| bad(format!("no region named \"{}\"", p.region)))?;
    Ok(json!({"region": r.name, "physics": r.physics, "choices": s.case.setup.boundary_choices(&p.region)}).into())
}

fn template_list(_: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let schema = schema_of::<TemplateInputs>();
    let list = crate::templates::forms(&fluidcraft::model::template_list(), &schema);
    Ok(json!({"templates": list, "inputs_schema": schema}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TemplateApply {
    pub inputs: TemplateInputs,
}

fn template_apply(s: &mut Session, p: TemplateApply) -> Result<Output, ApiError> {
    no_study_running(s)?;
    let mut inputs = p.inputs;
    if let Some(made) = crate::templates::make(s, &inputs) {
        let notes = made?;
        // what is told of the case is told of the one that will run
        s.refresh_auto();
        let mut r = whole_case(s);
        r["notes"] = json!(notes);
        return Ok(r.into());
    }
    // the flow inside a part starts as that part in a tunnel; then the fluid goes inside it, and its inlet
    // gives a flow where one was asked for
    let inside = matches!(inputs, TemplateInputs::InternalFlow(_));
    let mut flow = None;
    if let TemplateInputs::InternalFlow(i) = &inputs {
        flow = crate::inside::flow_asked_for(i)?;
        inputs = TemplateInputs::WindTunnel(i.tunnel());
    }
    // so do the buildings of a study of the wind round them; then the tunnel is made ready for them
    let buildings = match &inputs {
        TemplateInputs::WindComfort(w) => Some(w.clone()),
        _ => None,
    };
    if let Some(w) = &buildings {
        inputs = TemplateInputs::WindTunnel(w.tunnel());
    }
    // the lifeboat names its hull's unit; a tunnel part's unit may be guessed from its size
    let mut unit_given = true;
    // a 3MF or STEP file, which carries its own unit, is imported as a part of the case
    let mut carries_unit = None;
    if let TemplateInputs::WindTunnel(w) = &mut inputs {
        within("scale", w.scale, 1e-9, 1e9)?;
        within("speed", w.speed, 1e-6, 1e4)?;
        if let Some(f) = w.fluid.as_deref().filter(|f| fluidcraft::model::WindTunnel::fluid_properties(f).is_none()) {
            return Err(bad(format!("fluid \"{f}\" is not one of the template's: give \"Air\", \"Water\" or \"Sea water\"")));
        }
        unit_given = w.scale.is_some();
        if w.part.as_deref().is_some_and(fluidcraft::parts::file_has_unit) {
            (carries_unit, w.scale) = (w.part.take(), None);
        }
    }
    s.run = None;
    s.another_case();
    s.case = Case::from_template(&inputs);
    s.case_path = None;
    s.part = None;
    s.versions.clear();
    let mut notes = vec![];
    let mut not_read = None;
    if let Some(path) = carries_unit {
        match import_files(s, vec![ImportFile { path, unit: None }], ImportParts::PerFile) {
            Ok(r) => notes.extend(r.json["note"].as_str().map(str::to_string)),
            Err(e) => not_read = Some(e.message),
        }
    } else if !s.case.tunnel.stl.as_os_str().is_empty() {
        let stl = s.case.tunnel.stl.clone();
        match s.import_stl(&stl, unit_given) {
            Ok(note) => notes.extend(note),
            Err(e) => not_read = Some(e),
        }
    }
    notes.extend(not_read.as_ref().map(|e| format!("the part could not be read yet: {e}")));
    if matches!(inputs, TemplateInputs::WindTunnel(_)) && !inside && buildings.is_none() {
        // (a part is named after the import; the case's own one is "Part")
        let name = s.case.tunnel.parts.first().map_or("Part", |p| p.name.as_str());
        notes.extend(s.part_box().map(|b| crate::templates::stands(name, b, "the flow")));
    }
    // the part stands on the ground: the floor at its lowest point, whichever solver runs the case
    if not_read.is_none() && matches!(&inputs, TemplateInputs::WindTunnel(w) if w.ground == Some(true)) {
        if let Err(e) = s.case.ground_parts() {
            notes.push(format!("the floor could not be put at the part: {e}"));
        }
    }
    if inside {
        // (where the fluid does not go inside yet, neither does the flow that was asked for)
        let then = flow.as_ref().map_or(String::new(), |kind| format!(", and then boundary.set with kind {kind} gives its inlet the flow"));
        match (&not_read, s.case.setup.regions.get(0).map(|r| r.name.clone())) {
            (None, Some(region)) => match run_inside(s, "region.set", json!({"name": region, "domain": {"fluid": "inside"}})) {
                Ok(r) => {
                    notes.extend(r.json["notes"].as_array().into_iter().flatten().filter_map(Value::as_str).map(str::to_string));
                    // it is a tunnel no longer
                    crate::setupedit::rename_in_case(&mut s.case, fluidcraft_case::setup::SetupKind::Region, &region, None, "Fluid volume").map_err(bad)?;
                    notes.extend(flow.and_then(|kind| crate::inside::bring(s, kind)));
                }
                Err(e) => notes.push(format!("the fluid could not be put inside the part: {e}")),
            },
            _ => notes.push(format!("the fluid is still around the part: when the part is imported, region.set with domain {{\"fluid\": \"inside\"}} puts it inside{then}")),
        }
    }
    if let Some(w) = &buildings {
        notes.extend(crate::wind_comfort::of_template(s, w, &mut not_read));
    } else if s.case.solver.method.run_kind() == RunKind::Steady {
        // a steady run ends when its answer stands still, as in a case that Studio makes, not after its most iterations
        if let Some(level) = fluidcraft::preflight::level_of(&s.case) {
            let _ = fluidcraft::preflight::set_level(&mut s.case, level);
        }
    }
    s.refresh_auto();
    let mut r = whole_case(s);
    if s.case.fluid_inside() {
        r["inside"] = crate::inside::describe(&s.case);
    }
    if let Some(e) = not_read {
        r["part_not_read"] = json!(e);
    }
    if !notes.is_empty() {
        r["notes"] = json!(notes);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ValueList {
    /// Only values you set (and objects you changed from the template).
    #[serde(default)]
    pub changed_only: bool,
}

fn value_list(s: &mut Session, p: ValueList) -> Result<Output, ApiError> {
    let mut r = crate::values::list(&s.case.setup, p.changed_only);
    let (ctx, pass) = (s.report_context(), pass_time(s));
    if let Some(v) = r["values"].as_array_mut() {
        v.extend(crate::values::solver_rows(&s.case, p.changed_only));
        v.extend(crate::values::mesh_rows(&s.case, p.changed_only));
        v.extend(crate::values::case_rows(&s.case, ctx.as_ref(), pass, p.changed_only));
    }
    Ok(r.into())
}

/// The flow-through time (s) a run of the case takes, when its part is known: the suggested
/// window of Stop when converged in a run in time is half of it.
fn pass_time(s: &Session) -> Option<f64> {
    let (lo, hi) = s.part_box()?;
    crate::run::timing(&s.case, Some([0, 1, 2].map(|i| hi[i] - lo[i]))).map(|t| t.1)
}

/// `Some` when `node`/`field` is a value of the case's objects (a domain side, a reference
/// value, a stopping criterion's setting): its row.
fn case_value(s: &Session, node: &str, field: &str) -> Option<Result<Value, String>> {
    let n = node.trim_matches('/');
    let ctx = n.starts_with("reports/").then(|| s.report_context()).flatten();
    let pass = n.starts_with("stopping/").then(|| pass_time(s)).flatten();
    crate::values::case_get(&s.case, ctx.as_ref(), pass, node, field)
}

/// Set or hand back a value of the case's objects; `None` when `node`/`field` is not one.
fn case_value_change(s: &mut Session, node: &str, field: &str, new: Option<&Value>) -> Option<Result<Output, ApiError>> {
    let pass = node.trim_matches('/').starts_with("stopping/").then(|| pass_time(s)).flatten();
    let r = crate::values::case_change(&mut s.case, pass, node, field, new)?;
    Some(r.and_then(|_| case_value(s, node, field).unwrap_or_else(|| Err(format!("{node} has no value \"{field}\"")))).map(|v| v.into()).map_err(bad))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ValueRef {
    /// Tree node, e.g. "bodies/Lifeboat/launch", "panels/Hull panels", "solvers/solver" or "meshes/Automated mesh".
    pub node: String,
    /// Field name, e.g. "friction", "size" or "collision".
    pub field: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ValueSet {
    pub node: String,
    pub field: String,
    /// A number in SI units, or text with a unit ("0.3 m"); a word for a choice; for a setting
    /// of kinds (a physics' time_stepping) its kind ("fixed", "adaptive") or some of its values
    /// ({"target_mean_courant": 0.5, "target_max_courant": 2, "min_dt": 0, "max_dt": 0,
    /// "max_change_factor": 1.2, "max_alpha_substeps": 1}; a time step limit of 0 is none; an
    /// object without a "type" changes only the values it names and keeps the others as they
    /// are, a free surface's own until a kind is picked, while the kind as a word, or an object
    /// with a "type", starts from that kind's own values: an adaptive step of the generic kind
    /// has a largest Courant number of 2 and no largest time step).
    /// "max_alpha_substeps" is for a free surface only: the most sub-steps its water surface
    /// may take in one flow step, a whole number (1, the default, is none).
    pub value: Value,
}

fn value_explain(s: &mut Session, p: ValueRef) -> Result<Output, ApiError> {
    if let Some(r) = crate::values::mesh_get(&s.case, &p.node, &p.field) {
        return Ok(r.map_err(bad)?.into());
    }
    if let Some(r) = case_value(s, &p.node, &p.field) {
        return Ok(r.map_err(bad)?.into());
    }
    if let Some(r) = crate::values::solver_get(&s.case, &p.node, &p.field) {
        return Ok(r.map_err(bad)?.into());
    }
    Ok(crate::values::get(&s.case.setup, &p.node, &p.field).map_err(bad)?.into())
}

fn value_set(s: &mut Session, p: ValueSet) -> Result<Output, ApiError> {
    crate::parameters::not_bound(s, &p.node, &p.field)?;
    if let Some(r) = mesh_value(s, &p.node, &p.field, Some(&p.value)) {
        return r;
    }
    if let Some(r) = case_value_change(s, &p.node, &p.field, Some(&p.value)) {
        return r;
    }
    if let Some(r) = crate::values::solver_change(&mut s.case, &p.node, &p.field, Some(&p.value)) {
        r.map_err(bad)?;
        return solver_value(s, &p.node, &p.field);
    }
    s.case.setup = crate::values::change(&s.case.setup, &p.node, &p.field, Some(&p.value)).map_err(bad)?;
    Ok(crate::values::get(&s.case.setup, &p.node, &p.field).map_err(bad)?.into())
}

/// A solver value as it is after value.set or value.reset; a numerics value goes to the run,
/// which takes it from its next iteration (`takes_effect` says when).
fn solver_value(s: &mut Session, node: &str, field: &str) -> Result<Output, ApiError> {
    s.refresh_auto();
    let mut v = crate::values::solver_get(&s.case, node, field).expect("solver node").map_err(bad)?;
    if fluidcraft_case::numerics::FIELDS.contains(&field) {
        if let Some(when) = s.push_numerics() {
            v["takes_effect"] = json!(when);
        }
    }
    Ok(v.into())
}

fn value_reset(s: &mut Session, p: ValueRef) -> Result<Output, ApiError> {
    crate::parameters::not_bound(s, &p.node, &p.field)?;
    if let Some(r) = mesh_value(s, &p.node, &p.field, None) {
        return r;
    }
    if let Some(r) = case_value_change(s, &p.node, &p.field, None) {
        return r;
    }
    if let Some(r) = crate::values::solver_change(&mut s.case, &p.node, &p.field, None) {
        r.map_err(bad)?;
        return solver_value(s, &p.node, &p.field);
    }
    s.case.setup = crate::values::change(&s.case.setup, &p.node, &p.field, None).map_err(bad)?;
    Ok(crate::values::get(&s.case.setup, &p.node, &p.field).map_err(bad)?.into())
}

/// Set or hand back a value of an automated mesh ("meshes/<name>"); `None` for other nodes.
/// Refuse to set or hand back a value of an automated mesh whose number follows a parameter
/// (value.bind names it in the mesh's JSON: "base_size", "controls.surface_size.metres", …), or
/// whose change would hand back one that does (a y+ of your own hands back the first layer).
fn mesh_not_bound(s: &Session, node: &str, field: &str) -> Result<(), ApiError> {
    let (Some(mesh), Some(key)) = (crate::values::mesh_of(node), crate::values::mesh_field(field).or_else(|| crate::values::file_field(field))) else {
        return Ok(());
    };
    let paths: Vec<String> = match key {
        "base_size" | "prism_layers" | "unit" | "thickness_2d" => vec![key.to_string()],
        "wake" => vec!["controls.wake.off".into()],
        "wake_direction" => vec!["controls.wake.direction".into()],
        "wake_length" => vec!["controls.wake.length".into()],
        "wake_spread" => vec!["controls.wake.spread_angle".into()],
        "file" => vec!["path".into()],
        "y_plus" | "first_layer" => vec!["controls.y_plus".into(), "controls.first_layer".into()],
        k => vec![format!("controls.{k}")],
    };
    let node = format!("meshes/{mesh}");
    let bound = s.case.bindings.iter().filter(|b| b.node == node).find(|b| paths.iter().any(|p| b.field == *p || b.field.starts_with(&format!("{p}."))));
    match bound {
        Some(b) => Err(bad(format!("{} of {node} follows {}: unbind it first (value.unbind)", b.field, b.expression))),
        None => Ok(()),
    }
}

fn mesh_value(s: &mut Session, node: &str, field: &str, new: Option<&Value>) -> Option<Result<Output, ApiError>> {
    if let Err(e) = mesh_not_bound(s, node, field) {
        return Some(Err(e));
    }
    let notes = crate::values::mesh_change(&mut s.case, node, field, new)?;
    Some(notes.and_then(|notes| {
        let mut r = crate::values::mesh_get(&s.case, node, field).expect("a mesh node")?;
        if !notes.is_empty() {
            r["notes"] = json!(notes);
        }
        Ok(r.into())
    }).map_err(bad))
}

fn undo_state(s: &Session) -> Value {
    json!({"can_undo": s.history.label(false, &s.case), "can_redo": s.history.label(true, &s.case)})
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct UndoParams {
    /// How many steps to go at once (default 1), as a click on a row of Studio's Edit > History…
    /// does; case.history gives each step's.
    #[serde(default)]
    pub steps: Option<usize>,
}

fn case_undo(s: &mut Session, p: UndoParams) -> Result<Output, ApiError> {
    go_back(s, false, p.steps.unwrap_or(1))
}

fn case_redo(s: &mut Session, p: UndoParams) -> Result<Output, ApiError> {
    go_back(s, true, p.steps.unwrap_or(1))
}

/// Undo (or redo) `n` steps: the case goes straight to where they lead, as one change.
fn go_back(s: &mut Session, redo: bool, n: usize) -> Result<Output, ApiError> {
    let word = if redo { "redo" } else { "undo" };
    let have = if redo { s.history.redo_steps() } else { s.history.undo_steps() };
    if have == 0 {
        return Err(state(format!("nothing to {word}")));
    }
    if n == 0 || n > have {
        return Err(bad(format!("{word} goes 1 to {have} step{} from here, not {n}", if have == 1 { "" } else { "s" })));
    }
    let mut now = s.snapshot("");
    let mut labels = vec![];
    for _ in 0..n {
        let b = if redo { s.history.redo(now) } else { s.history.undo(now) }.ok_or_else(|| state(format!("nothing to {word}")))?;
        // the step's words are on the point it moved to the other list
        labels.push(if redo { s.history.can_undo() } else { s.history.can_redo() }.unwrap_or_default().to_string());
        now = b;
    }
    s.restore(now);
    let what = match labels.as_slice() {
        [one] => one.clone(),
        [.., last] if redo => format!("{n} steps, up to {last}"),
        [.., last] => format!("{n} steps, back to before {last}"),
        [] => String::new(),
    };
    let mut r = undo_state(s);
    r[if redo { "redone" } else { "undone" }] = json!(what);
    r["labels"] = json!(labels);
    r["case"] = whole_case(s);
    Ok(r.into())
}

fn case_history(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let steps: Vec<Value> = s
        .history
        .steps(&s.case)
        .into_iter()
        .map(|t| {
            let go = match (t.undone, t.steps) {
                (false, 0) => Value::Null,
                (undone, n) => json!({"command": if undone { "case.redo" } else { "case.undo" }, "params": {"steps": n}}),
            };
            json!({"label": t.label, "at_ms": t.at_ms, "by": t.by, "undone": t.undone, "go": go})
        })
        .collect();
    let n = s.history.undo_steps();
    let mut r = undo_state(s);
    r["steps"] = json!(steps);
    r["start"] = if n > 0 { json!({"command": "case.undo", "params": {"steps": n}}) } else { Value::Null };
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BatchParams {
    /// The commands, run in order, each as {"command": "boundary.set", "params": {…}}.
    pub commands: Vec<BatchStep>,
    /// What Undo and the journal call the step ("set 3 boundaries to wall"); when left out, the
    /// first command's words and how many more there are.
    #[serde(default)]
    pub label: Option<String>,
}

#[derive(Deserialize, Serialize, JsonSchema, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct BatchStep {
    pub command: String,
    #[serde(default)]
    pub params: Value,
}

/// Run `p.commands` as one step: all of them, or none when one fails.
fn case_batch(s: &mut Session, p: BatchParams) -> Result<Output, ApiError> {
    if p.commands.is_empty() {
        return Err(bad("case.batch: give the commands to run as one step"));
    }
    for c in &p.commands {
        let spec = find(&c.command).ok_or_else(|| bad(format!("case.batch: no command `{}`", c.command)))?;
        if !spec.batch {
            let what = if spec.read_only { "only reads" } else { "does more than change the case (a run, a file or the history)" };
            return Err(bad(format!("case.batch: `{}` {what}; run it on its own", c.command)));
        }
    }
    let before = s.snapshot("");
    let n = p.commands.len();
    let mut results = vec![];
    for (i, c) in p.commands.into_iter().enumerate() {
        // each step sees the case as it would on its own: parts and automatic values in step
        s.case.sync_setup_parts();
        s.refresh_auto();
        match run_inside(s, &c.command, c.params) {
            Ok(o) => results.push(o.json),
            Err(e) => {
                s.restore(before);
                return Err(ApiError { code: e.code, message: format!("step {} of {n} ({}) failed, so nothing changed: {}", i + 1, c.command, e.message) });
            }
        }
    }
    Ok(json!({"steps": n, "results": results, "issues": issues(s)}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct JournalGet {
    /// Only entries after this sequence number.
    #[serde(default)]
    pub since: u64,
    /// At most this many (the latest), default 200.
    pub limit: Option<usize>,
}

fn journal_get(s: &mut Session, p: JournalGet) -> Result<Output, ApiError> {
    let e: Vec<_> = s.history.entries().iter().filter(|e| e.seq > p.since).collect();
    let n = p.limit.unwrap_or(200);
    let tail = &e[e.len().saturating_sub(n)..];
    let mut r = undo_state(s);
    r["entries"] = json!(tail);
    // where a recording starts: journal.save {since: last_seq} writes what is done after this
    r["last_seq"] = json!(s.history.last_seq());
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JournalSave {
    /// Script file to write, e.g. setup.fluidcraft-script.jsonl.
    pub path: PathBuf,
    /// Only commands after this sequence number.
    #[serde(default)]
    pub since: u64,
    /// Stretches of the journal to leave out, each `[first, last]` sequence number (both
    /// included): what was done while a recording was paused.
    #[serde(default)]
    pub paused: Vec<[u64; 2]>,
    /// Write a `#` line before each command saying what it did in plain words (a macro that
    /// reads like a list of steps); the file plays back the same.
    #[serde(default)]
    pub comments: bool,
}

fn journal_save(s: &mut Session, p: JournalSave) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let text = s.history.script_without(p.since, &p.paused, p.comments);
    std::fs::write(&path, &text).map_err(|e| io(format!("{}: {e}", path.display())))?;
    Ok(json!({"saved": path, "commands": text.lines().filter(|l| !l.starts_with('#')).count()}).into())
}

#[derive(Deserialize, Serialize, JsonSchema, Clone)]
#[serde(deny_unknown_fields)]
pub struct ScriptCommand {
    pub command: String,
    #[serde(default)]
    pub params: Value,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ScriptRun {
    /// Script file (JSON lines). Give this or `commands`.
    pub path: Option<PathBuf>,
    /// Commands to run, in order.
    #[serde(default)]
    pub commands: Vec<ScriptCommand>,
    /// Go on after a failing command.
    #[serde(default)]
    pub keep_going: bool,
}

fn script_run(s: &mut Session, p: ScriptRun) -> Result<Output, ApiError> {
    let mut list: Vec<(String, Value)> = p.commands.into_iter().map(|c| (c.command, c.params)).collect();
    if let Some(path) = &p.path {
        let path = resolve(s, path);
        let text = std::fs::read_to_string(&path).map_err(|e| io(format!("{}: {e}", path.display())))?;
        list.extend(crate::journal::parse_script(&text).map_err(bad)?);
    }
    if list.iter().any(|(c, _)| c == "script.run") {
        return Err(bad("a script cannot run another script"));
    }
    let by = std::mem::replace(&mut s.history.by, "script".into());
    let mut results = vec![];
    let mut failed = 0;
    for (k, (c, params)) in list.into_iter().enumerate() {
        match execute(s, &c, params) {
            Ok(_) => results.push(json!({"command": c, "ok": true})),
            Err(e) => {
                failed += 1;
                results.push(json!({"command": c, "ok": false, "error": e.to_string()}));
                if !p.keep_going {
                    results.push(json!({"stopped_at": k + 1}));
                    break;
                }
            }
        }
    }
    s.history.by = by;
    Ok(json!({"results": results, "failed": failed}).into())
}

// ---------------------------------------------------------------- case commands

fn session_info(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let run = s.run.as_ref().map(|r| r.progress(|p| p.state));
    Ok(json!({
        "fluidcraft_version": env!("CARGO_PKG_VERSION"),
        "case_file": s.case_path,
        "part": s.part.as_ref().map(|p| json!({"path": p.path, "triangles": p.triangles, "size_file_units": p.size})),
        "run": run,
        "unsaved_changes": s.dirty(),
        "autosave": s.autosave.as_ref().map(|a| a.dir.clone()),
        "versions": s.versions.len(),
        "solvers": {"lbm": "runs", "fv_rans": "runs steady and transient, laminar or RANS (k-omega SST and others), on block meshes, mesh files and the automated mesh (octree snapped to the part, with prism layers)", "fv_density": "runs steady or transient (physics_set time), inviscid, laminar or k-omega SST (wall-resolved, y+ about 1), compressible flow of an ideal gas (Euler equations; HLLC, HLLE, AUSM+-up or Rusanov flux) with free-stream, inlet, outlet and slip-wall boundaries, on the same meshes"},
    })
    .into())
}

fn case_new(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    no_study_running(s)?;
    s.run = None;
    s.another_case();
    s.case = Case::default();
    s.case_path = None;
    s.part = None;
    s.versions.clear();
    s.refresh_auto();
    s.mark_saved();
    Ok(whole_case(s).into())
}

fn case_open(s: &mut Session, p: PathParam) -> Result<Output, ApiError> {
    no_study_running(s)?;
    let path = resolve(s, &p.path);
    let notes = s.open_case(&path).map_err(io)?;
    let mut r = whole_case(s);
    r["opened"] = json!(path);
    r["notes"] = json!(notes);
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct CaseSave {
    /// File path; see `path` of case.open. Left out: the file the case was opened from.
    pub path: Option<PathBuf>,
    /// Write a copy to `path` and keep working on the case's own file, which stays as it is
    /// (unsaved changes stay unsaved). The generated meshes and named versions go with the copy.
    #[serde(default)]
    pub copy: bool,
}

/// The error of a case file that could not be written: the absolute path it tried, and the way out.
fn save_failed(path: &Path, e: impl std::fmt::Display) -> ApiError {
    io(format!("{}: {e}; give a path in a folder that can be written to, as an absolute path: case.save {{\"path\": \"<an absolute file path>\"}}", crate::session::absolute(path).display()))
}

fn case_save(s: &mut Session, p: CaseSave) -> Result<Output, ApiError> {
    if p.copy {
        let path = resolve(s, &p.path.ok_or_else(|| bad("a copy needs a path"))?);
        if s.case_path.as_deref() == Some(path.as_path()) {
            return Err(bad("that is the case's own file: save it without `copy`"));
        }
        let mut copy = s.case.clone();
        let mut notes = crate::mesh::ownfiles::take_along(&mut copy, &path);
        copy.save(&path).map_err(|e| save_failed(&path, e))?;
        notes.extend(crate::mesh::keep_with_case(&copy, s.case_path.as_deref(), &path));
        if let Err(e) = crate::recovery::save_versions(&path, &s.versions) {
            notes.push(format!("the named versions could not be saved with the copy: {e}"));
        }
        notes.extend(s.list_runs_with(&s.runs_of_case(), &path).err());
        notes.extend(s.take_wind_comfort_to(&path).err());
        s.take_study_to(&path, true);
        let mut r = json!({"saved": path, "copy": true, "case_file": s.case_path, "unsaved_changes": s.dirty()});
        if !notes.is_empty() {
            r["notes"] = json!(notes);
        }
        return Ok(r.into());
    }
    let path = match p.path {
        Some(p) => resolve(s, &p),
        None => s.case_path.clone().ok_or_else(|| bad("the case has no file yet: give a path"))?,
    };
    // the mesh files FluidCraft made for it, such as a wing section's, lie with it
    let mut notes = crate::mesh::ownfiles::take_along(&mut s.case, &path);
    if let Some(ran) = s.case_at_run.as_mut() {
        // the run's own is the same mesh, so its solution still goes on
        crate::mesh::ownfiles::take_along(ran, &path);
    }
    s.case.save(&path).map_err(|e| save_failed(&path, e))?;
    let same = s.case_path.as_deref() == Some(path.as_path());
    let runs = if same { vec![] } else { s.runs_of_case() };
    if !same {
        s.take_study_to(&path, false);
        notes.extend(s.take_wind_comfort_to(&path).err());
    }
    let before = s.case_path.replace(path.clone());
    s.mark_saved();
    // the generated meshes, the named versions and the runs made so far go with the case file
    notes.extend(crate::mesh::keep_with_case(&s.case, before.as_deref(), &path));
    notes.extend(s.take_runs(&runs).err());
    let mut r = json!({"saved": path});
    if let Err(e) = crate::recovery::save_versions(&path, &s.versions) {
        notes.push(format!("the named versions could not be saved: {e}"));
    }
    if !notes.is_empty() {
        r["notes"] = json!(notes);
    }
    Ok(r.into())
}

fn case_get(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    Ok(whole_case(s).into())
}

/// How the lattice Boltzmann solver starts the flow field. What is not given stays as it is.
#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct StartSet {
    /// The free stream everywhere (`freestream`), at rest (`rest`), or from a simplified run (`precursor`).
    pub mode: Option<InitMode>,
    /// The simplified run of `precursor`.
    pub precursor: Option<PrecursorOpts>,
    /// How uneven the flow is when the run starts: a weak swirl across the wind, round the part, with this share of the
    /// wind's speed (0.02, 2 %, in a new case; 0: none; 0.2 at most). It leaves with the wind in the first flow-through.
    /// Without it the wake of a part that is the same on both sides, such as a ball, a mast or a box, stays even for more
    /// than thirty of its lengths before it swings and sheds vortices.
    pub disturbance: Option<f64>,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct CaseSet {
    /// Unit of the STL coordinates.
    pub unit: Option<Unit>,
    /// Factor from STL units to metres, instead of `unit`.
    pub scale: Option<f64>,
    /// Free-stream speed at the inlet, m/s.
    pub speed: Option<f64>,
    /// Where the wind comes from, degrees clockwise from north, in a case whose inlet has a wind
    /// profile: 0 is the north, 90 the east, 180 the south and 270 the west, with north along the
    /// +Y of the parts as they are drawn. The wind itself always runs along +X, so the parts turn
    /// about Z, with the points of the reports and the trees beside them. `derived.wind_from` is
    /// where it comes from now.
    #[schemars(range(min = -360.0, max = 360.0))]
    pub wind_from: Option<f64>,
    /// The angle of attack of the wing section in a 2D case (mesh.airfoil), degrees: the flow at the
    /// inlet turns from +X towards +Y, the section and its mesh stay, and the standard reports of the drag
    /// and the lift turn with the flow. `derived.angle_of_attack` is the one it has. In 3D the part is
    /// turned instead (parts.set, its value `rotate.y`).
    #[schemars(range(min = -180.0, max = 180.0))]
    pub angle_of_attack: Option<f64>,
    /// The fluid: the library's material for the tunnel's physics (as physics.set picks it), so
    /// both solvers take its density and viscosity.
    pub fluid: Option<Fluid>,
    /// Kinematic viscosity, m²/s: the tunnel's material takes it (as viscosity ν·ρ; a library
    /// material becomes the case's own copy).
    pub nu: Option<f64>,
    /// Density, kg/m³, of the tunnel's material.
    pub rho: Option<f64>,
    /// How the lattice Boltzmann solver starts the flow field: free stream, at rest, or from a
    /// simplified precursor run. A finite-volume solver starts from its physics' velocity
    /// (physics.set `initial`), and this is refused for it when it is not the free stream.
    pub init: Option<StartSet>,
    /// Output folder for export.results.
    pub out: Option<PathBuf>,
    /// Local grid refinement of the lattice: `mode` off, auto (levels from the cells across
    /// the part) or fixed (`levels`, 1 to 4); `wake` is the finest box's length behind the
    /// part, in part lengths. `cells` stays across the part on the finest level. With
    /// `dynamic` the boxes follow the flow: `criterion` vorticity or velocity_gradient above
    /// `threshold` (0.005 to 1, default 0.05), checked every `interval` flow-throughs, at
    /// most `max_cells_m` million cells (0: no limit). The boxes stand on a ground, a wall or a mirror with
    /// the part and stay clear of the other sides of the domain: a part that reaches an inlet or an outlet
    /// cannot be refined, and preflight says so.
    pub refinement: Option<RefineOpts>,
    /// Shortcut: grid cells across the part's largest frontal dimension (8 to 1024) of the
    /// solver's lattice mesh. Memory grows with the cube; check `derived.memory_gb`.
    #[schemars(range(min = 8, max = 1024))]
    pub cells: Option<usize>,
    /// Shortcut: the LBM collision model (switches the solver to LBM).
    pub collision: Option<Collision>,
    /// Shortcut: run on the GPU or on the CPU. The case keeps its solver; the LBM solver falls back
    /// to the CPU when no GPU is found.
    pub device: Option<Device>,
    /// Shortcut: the number of flow-throughs of the first flow-throughs stopping criterion
    /// (0.05 to 1000); one is added when the case has none.
    pub flow_throughs: Option<f64>,
}

pub(crate) fn within(name: &str, v: Option<f64>, lo: f64, hi: f64) -> Result<(), ApiError> {
    match v {
        Some(x) if !(x.is_finite() && x >= lo && x <= hi) => Err(bad(format!("{name} must be between {lo} and {hi}, got {x}"))),
        _ => Ok(()),
    }
}

fn case_set(s: &mut Session, p: CaseSet) -> Result<Output, ApiError> {
    if p.unit.is_some() && p.scale.is_some() {
        return Err(bad("give unit or scale, not both"));
    }
    if p.fluid.is_some() && (p.nu.is_some() || p.rho.is_some()) {
        return Err(bad("give fluid or nu/rho, not both"));
    }
    // the finite-volume solvers start from their physics' velocity, not from the tunnel's init
    let lattice = matches!(s.case.solver.method, SolverMethod::Lbm { .. }) || p.collision.is_some();
    let (start, now) = (p.init.unwrap_or_default(), s.case.tunnel.init.disturbance);
    if !lattice && (start.mode.is_some_and(|m| m != InitMode::Freestream) || start.disturbance.is_some_and(|d| d != now)) {
        let physics = s.case.setup.regions.get(0).map_or("Fluid", |r| r.physics.as_str()).to_string();
        return Err(bad(format!(
            "init is how the lattice Boltzmann solver starts the flow; this case runs a finite-volume solver, which starts from its physics' velocity: physics.set {{\"name\": \"{physics}\", \"initial\": {{\"type\": \"uniform\", \"velocity\": [0, 0, 0]}}}} starts it at rest (region.initial for one region)"
        )));
    }
    within("scale", p.scale, 1e-9, 1e9)?;
    if p.speed == Some(0.0) {
        return Err(bad("speed must be above zero. For a case without a wind there is case.still_air: it opens the sides of the domain, lets the fluid start at rest and gives the run a length in seconds"));
    }
    within("speed", p.speed, 1e-6, 1e4)?;
    if let Some((b, _)) = p.speed.and_then(|_| s.case.speed_by_flow()) {
        return Err(bad(format!(
            "speed: \"{}\" gives how much comes in, and that makes the speed. Change its flow (boundary.set), or have it give a speed first (boundary.type with type \"inlet\")",
            b.name
        )));
    }
    within("wind_from", p.wind_from, -360.0, 360.0)?;
    if let Some(why) = p.wind_from.and_then(|_| s.case.wind_stays()) {
        return Err(bad(format!("wind_from: {why}")));
    }
    within("angle_of_attack", p.angle_of_attack, -180.0, 180.0)?;
    if let Some(why) = p.angle_of_attack.and_then(|_| s.case.angle_stays()) {
        return Err(bad(format!("angle_of_attack: {why}")));
    }
    within("nu", p.nu, 1e-12, 10.0)?;
    within("rho", p.rho, 1e-6, 1e5)?;
    within("flow_throughs", p.flow_throughs, 0.05, 1000.0)?;
    within("init.disturbance", start.disturbance, 0.0, MOST_DISTURBANCE)?;
    if let Some(c) = p.cells {
        if !(8..=1024).contains(&c) {
            return Err(bad(format!("cells must be between 8 and 1024, got {c}")));
        }
    }
    if p.cells.is_some() && !matches!(s.case.active_mesh().map(|m| &m.kind), Some(MeshKind::Lattice { .. })) && p.collision.is_none() {
        return Err(bad("the solver's mesh is not a lattice: switch to LBM (collision, or solver.set) first, or set the mesh with object.set"));
    }
    // a case made of parts reads each part in its own unit: the tunnel's unit is not theirs
    let new_scale = p.scale.or(p.unit.map(|u| u.scale()));
    if !s.case.tunnel.parts.is_empty() && new_scale.is_some_and(|v| v != s.case.tunnel.scale) {
        return Err(bad("the case's geometry is made of parts, each with its own unit and scale: change them with parts.set (parts.list shows them)"));
    }
    // (a turn of the parts can be refused, and then nothing of it is done)
    let was = p.wind_from.map(|_| (s.case.clone(), s.part.clone()));
    let o = &mut s.case.tunnel;
    if let Some(u) = p.unit {
        o.scale = u.scale();
    }
    if let Some(v) = p.scale {
        o.scale = v;
    }
    if let Some(v) = p.nu {
        o.nu = v;
    }
    if let Some(v) = p.rho {
        o.rho = v;
    }
    if let Some(v) = start.mode {
        o.init.mode = v;
    }
    if let Some(v) = start.precursor {
        o.init.precursor = v;
    }
    if let Some(v) = start.disturbance {
        o.init.disturbance = v;
    }
    if let Some(v) = p.out {
        o.out = v;
    }
    if let Some(v) = p.refinement {
        if !(v.wake.is_finite() && (0.0..=20.0).contains(&v.wake)) || v.levels > 4 {
            return Err(bad("refinement: levels must be 0 to 4 and wake 0 to 20 part lengths"));
        }
        if !(v.margin.is_finite() && (0.0..=5.0).contains(&v.margin)) {
            return Err(bad("refinement: margin must be 0 to 5 part lengths"));
        }
        if !(v.threshold.is_finite() && (0.005..=1.0).contains(&v.threshold)) || !(v.interval.is_finite() && (0.005..=10.0).contains(&v.interval)) || !(v.max_cells_m.is_finite() && v.max_cells_m >= 0.0) {
            return Err(bad("refinement: threshold must be 0.005 to 1, interval 0.005 to 10 flow-throughs and max_cells_m 0 or more"));
        }
        o.refinement = v;
    }
    // the free stream is the tunnel's speed and its main inlet's, one value
    if let Some(v) = p.speed {
        s.case.set_free_stream_speed(v);
    }
    if let Some(v) = p.wind_from {
        crate::site::turn(s, v).inspect_err(|_| {
            if let Some((case, part)) = was {
                (s.case, s.part) = (case, part);
            }
        })?;
    }
    if let Some(v) = p.angle_of_attack {
        s.case.set_angle_of_attack(v).map_err(bad)?;
    }
    // the fluid is the material of the tunnel's physics: pick the library's
    if let Some(f) = p.fluid {
        let physics = s.case.setup.regions.get(0).filter(|_| s.case.tunnel_material().is_some()).map(|r| r.physics.clone());
        let physics = physics.ok_or_else(|| bad("the case has no wind-tunnel physics with one fluid: pick the material of a physics with physics.set"))?;
        let pick = json!({"command": "physics.set", "name": physics, "phases": {"type": "single", "material": f.material()}});
        let e: SetupEdit = serde_json::from_value(pick).map_err(|e| bad(e.to_string()))?;
        s.case.setup.apply(e).map_err(bad)?;
    }
    // the setup follows the new settings now rather than after the command, so the reply shows
    // what a run uses and names what did not follow (before a solver change, which brings the
    // setup in step itself and keeps no conflicts)
    let mut conflicts = s.case.sync_setup();
    if p.collision.is_some() || (p.device.is_some() && lattice) {
        let (c0, g0) = match s.case.solver.method {
            SolverMethod::Lbm { collision, gpu } => (collision, gpu),
            _ => (s.case.tunnel.collision, true),
        };
        let method = SolverMethod::Lbm { collision: p.collision.unwrap_or(c0), gpu: p.device.map(|d| d == Device::Gpu).unwrap_or(g0) };
        s.case.apply(Edit::SetSolver { method }).map_err(bad)?;
    } else if let Some(d) = p.device {
        // (a finite-volume solver has its device among its numerics)
        use fluidcraft_case::numerics::RunDevice;
        s.case.solver.numerics.set_device(Some(if d == Device::Gpu { RunDevice::Gpu } else { RunDevice::Cpu }));
    }
    if let Some(c) = p.cells {
        let name = s.case.solver.mesh.clone();
        let i = s.case.meshes.find(&name).ok_or_else(|| state("the solver has no mesh"))?;
        match &mut s.case.meshes.get_mut(i).unwrap().kind {
            MeshKind::Lattice { cells } => *cells = c,
            _ => return Err(bad("the solver's mesh is not a lattice")),
        }
        s.case.tunnel.cells = c;
    }
    if let Some(v) = p.flow_throughs {
        match s.case.stopping.0.iter_mut().find(|c| matches!(c.kind, StopKind::FlowThroughs { .. })) {
            Some(c) => c.kind = StopKind::FlowThroughs { passes: v },
            None => {
                s.case.stopping.add(StopCriterion::new(StopKind::FlowThroughs { passes: v }));
            }
        }
        s.push_criteria();
    }
    conflicts.extend(s.case.sync_setup());
    s.refresh_auto();
    let mut r = whole_case(s);
    if !conflicts.is_empty() {
        r["setup_conflicts"] = json!(conflicts);
    }
    if s.running() {
        r["note"] = json!("a run is going: settings other than stopping criteria and reports apply to the next run");
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Import {
    /// The STL file (binary or ASCII): the case's one part, in place of the one it has. A 3MF or
    /// STEP file is added as a part, as with `files`. Or give `files`.
    pub path: Option<PathBuf>,
    /// Unit of the file's coordinates. When absent, a part larger than 20 units is taken to
    /// be in millimetres.
    pub unit: Option<Unit>,
    /// Several files at once, each with its unit: STL, 3MF or STEP files (3MF and STEP files
    /// carry their own unit), each a part of the case, added as parts.add adds them (a case's
    /// STL part is kept as a part).
    #[serde(default)]
    pub files: Vec<ImportFile>,
    /// With `files`: `per_file` (the default), a part for each file, its solids its surfaces;
    /// or `per_solid`, a part for each solid of an STL file, named after it.
    #[serde(default)]
    pub parts: ImportParts,
}

/// A file to import, with its unit.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImportFile {
    pub path: PathBuf,
    /// Unit of an STL file's coordinates (m, cm, mm, um, in, ft); when absent, mm for a part
    /// larger than 20 of its units, else m. 3MF and STEP files carry their own.
    pub unit: Option<Unit>,
}

/// What the files imported become: a part each, or a part for each solid of an STL file.
#[derive(Deserialize, JsonSchema, Clone, Copy, Default, PartialEq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum ImportParts {
    #[default]
    PerFile,
    PerSolid,
}

/// The file `path` of a part.
pub(crate) fn find_file(s: &Session, path: &Path) -> Result<PathBuf, ApiError> {
    let file = resolve(s, path);
    if !file.is_file() {
        return Err(bad(format!(
            "{}: there is no such file (a relative path is taken from the case file's folder, or from the working folder when the case has no file: give an absolute path)",
            crate::session::absolute(&file).display()
        )));
    }
    Ok(file)
}

/// Import several files, each with its unit (guessed when not given), as parts of the case: a
/// part for each file, or for each solid of an STL file.
fn import_files(s: &mut Session, files: Vec<ImportFile>, per: ImportParts) -> Result<Output, ApiError> {
    use fluidcraft::parts::{file_has_unit, LengthUnit, PartSource};
    tunnel_case(s)?;
    let mut sources = vec![];
    let mut guessed = vec![];
    let mut checks = vec![];
    for f in files {
        let file = find_file(s, &f.path)?;
        let stl = !file_has_unit(&file);
        let solids = match stl {
            true => fluidcraft::parts::stl_solids(&file).map_err(bad)?,
            false => vec![],
        };
        if stl {
            let all: Vec<_> = solids.iter().flat_map(|(_, t)| t.iter().copied()).collect();
            let c = fluidcraft::surfaceops::closure(&all);
            checks.push(json!({"file": file, "open_edges": c.open_edges, "non_manifold_edges": c.non_manifold_edges, "surface_check": c.line()}));
        }
        let unit = match f.unit {
            Some(u) => u.length(),
            None if stl => {
                let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for v in solids.iter().flat_map(|(_, t)| t.iter().flatten()) {
                    for a in 0..3 {
                        lo[a] = lo[a].min(v[a]);
                        hi[a] = hi[a].max(v[a]);
                    }
                }
                let u = LengthUnit::guess((0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max));
                guessed.push(format!(
                    "the unit of {} is taken to be {}",
                    file.file_name().map_or_else(|| file.display().to_string(), |n| n.to_string_lossy().into_owned()),
                    u.label()
                ));
                u
            }
            None => LengthUnit::default(),
        };
        match per {
            ImportParts::PerSolid if stl => {
                for (name, _) in solids {
                    let part = Some(name.clone()).filter(|n| fluidcraft::parts::check_name(n).is_ok());
                    sources.push((part, PartSource::Discrete { file: file.clone(), unit, solid: Some(name) }));
                }
            }
            _ => sources.push((None, PartSource::Discrete { file, unit, solid: None })),
        }
    }
    // all of them or none: a file that cannot be made leaves the case as it was
    let (case, part) = (s.case.clone(), s.part.clone());
    let mut added = vec![];
    let mut notes: Vec<String> = guessed;
    for (name, source) in sources {
        // a solid's name, made unique among the parts there will be (the case's STL part kept
        // as one)
        let name = name.map(|n| {
            let mut parts = s.case.tunnel.parts.clone();
            if parts.is_empty() && !s.case.tunnel.stl.as_os_str().is_empty() {
                parts.push(stl_part(&stl_part_name(s), &s.case.tunnel.stl, s.case.tunnel.scale));
            }
            fluidcraft::parts::unique_name(&parts, &n)
        });
        match parts_add(s, PartsAdd { name, source, placement: None }) {
            Ok(r) => {
                added.push(r.json["added"]["name"].clone());
                notes.extend(r.json["note"].as_str().map(str::to_string));
            }
            Err(e) => {
                s.case = case;
                s.part = part;
                return Err(e);
            }
        }
    }
    let mut out = json!({"added": added, "parts": part_names(s), "node": "geometry/parts", "derived": derived(s), "surface_checks": checks});
    if !notes.is_empty() {
        out["note"] = json!(notes.join("; "));
    }
    Ok(out.into())
}

fn geometry_import(s: &mut Session, p: Import) -> Result<Output, ApiError> {
    let path = match (&p.path, p.files.is_empty()) {
        (Some(_), false) => return Err(bad("give path (with unit) or files, not both")),
        (None, true) => return Err(bad("give the file to import: path (with unit), or files [{path, unit}]")),
        (None, false) => return import_files(s, p.files, p.parts),
        (Some(path), true) => resolve(s, path),
    };
    // (a file with a unit of its own is a part of its own, whatever the case had)
    if p.parts == ImportParts::PerSolid || fluidcraft::parts::file_has_unit(&path) {
        return import_files(s, vec![ImportFile { path, unit: p.unit }], p.parts);
    }
    if !s.case.tunnel.parts.is_empty() {
        return Err(bad(format!(
            "the case's geometry is made of parts ({}): add the file as one more with parts.add {{\"source\": {{\"type\": \"discrete\", \"file\": ...}}}}, or give a part this file with parts.set",
            part_names(s).join(", ")
        )));
    }
    if let Some(u) = p.unit {
        s.case.tunnel.scale = u.scale();
    }
    let (note, closure) = s.import_stl_checked(&path, p.unit.is_some(), true).map_err(io)?;
    let closure = closure.unwrap_or_default();
    let part = s.part.as_ref().unwrap();
    Ok(json!({
        "imported": path, "triangles": part.triangles, "note": note, "tunnel": tunnel(s), "derived": derived(s),
        "open_edges": closure.open_edges, "non_manifold_edges": closure.non_manifold_edges, "surface_check": closure.line(),
    })
    .into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImportBuildings {
    /// The map file: an Overpass API reply with `out geom` (ways and multipolygon relations
    /// tagged `building` or `building:part`), or a GeoJSON FeatureCollection with Polygon or
    /// MultiPolygon features; longitude and latitude (WGS 84). A relative path is taken from
    /// the case file's folder.
    pub path: PathBuf,
    /// The part's name; its surfaces are `Name/Walls`, `Name/Roofs` and `Name/Bottoms`.
    /// Default Buildings.
    pub name: Option<String>,
    /// Take only the buildings whose footprint's middle is in this rectangle: `{"degrees":
    /// [west, south, east, north]}`, or `{"metres": [x_min, y_min, x_max, y_max]}` east and
    /// north of the origin an import of the whole file reports.
    pub crop: Option<fluidcraft::buildings::Crop>,
    /// The bearing the wind comes from, degrees clockwise from north (225: from the
    /// south-west). The model is turned so that wind runs along +X, from the inlet to the
    /// outlet; without it x is east and y north.
    pub wind_from: Option<f64>,
    /// Height of a building that says neither `height` nor `building:levels`, m. Default 10.
    pub default_height: Option<f64>,
    /// Height of one level, m. Default 3.
    pub level_height: Option<f64>,
}

fn geometry_import_buildings(s: &mut Session, p: ImportBuildings) -> Result<Output, ApiError> {
    use fluidcraft::buildings::{self, Options};
    use fluidcraft::parts::PartSource;
    tunnel_case(s)?;
    let file = resolve(s, &p.path);
    let file = std::path::absolute(&file).unwrap_or(file);
    if !file.is_file() {
        return Err(bad(format!("{}: there is no such file (a relative path is taken from the case file's folder, or from the working folder when the case has no file: give an absolute path)", crate::session::absolute(&file).display())));
    }
    let o = Options { crop: p.crop, wind_from: p.wind_from, default_height: p.default_height.unwrap_or(buildings::DEFAULT_HEIGHT), level_height: p.level_height.unwrap_or(buildings::LEVEL_HEIGHT) };
    let report = buildings::read(&file, &o).map_err(bad)?.report;
    let source = PartSource::Buildings { file, crop: o.crop, wind_from: o.wind_from, default_height: o.default_height, level_height: o.level_height };
    let name = p.name.map_or_else(|| "Buildings".into(), |n| n.trim().to_string());
    let mut out = match s.case.tunnel.parts.iter().position(|q| q.name == name) {
        // the same part again: the new file and settings, where it was placed
        Some(i) => {
            let mut parts = s.case.tunnel.parts.clone();
            if !matches!(parts[i].source, PartSource::Buildings { .. }) {
                return Err(bad(format!("there is already a part \"{name}\", which is no buildings part: give another name")));
            }
            parts[i].source = source;
            let made = surface_of(s, &parts[i]).map_err(bad)?;
            let part = parts[i].clone();
            set_parts(s, parts)?;
            json!({"replaced": part_json(&part, &Ok(made)), "parts": part_names(s), "node": format!("geometry/parts/{name}"), "derived": derived(s)})
        }
        None => parts_add(s, PartsAdd { name: Some(name), source, placement: None })?.json,
    };
    out["buildings"] = serde_json::to_value(&report).map_err(|e| io(e.to_string()))?;
    out["credit"] = json!(buildings::CREDIT);
    out["next"] = json!([
        "wind_comfort.prepare makes the tunnel ready in one step: the ground, the wind over the land round them, room enough, and cells for the height of people. With wind_comfort.climate and wind_comfort.start it goes on to how often it blows too hard there. The steps below are for a tunnel of your own.",
        "Ground and open sky: boundary.split the boundary \"Tunnel sides\", then boundary.type its \u{2212}Z piece to \"wall\" and give it the wind's roughness length (boundary.roughness), so the wind keeps its profile; region.set the domain in metres with z_min 0.",
        "Atmospheric wind: boundary.wind on \"Inlet\" (reference_height 10, roughness_length for the terrain upwind); case.set speed is the wind speed at that height, and case.set wind_from turns the site for a wind from elsewhere.",
        "case.set cells is the number of cells across the model's larger size in y or z, so the cell size is that size / cells.",
    ]);
    Ok(out.into())
}

// ---------------------------------------------------------------- parts

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsAdd {
    /// The new part's name; its surfaces are named `Name/...`. Default: the file's name, or
    /// Box, Sphere or Cylinder, made unique.
    pub name: Option<String>,
    /// Where the geometry comes from, as in the case file: `{"type": "sphere", "radius": 0.05}`,
    /// `{"type": "box", "size": [0.4, 0.2, 0.1]}`, `{"type": "cylinder", "radius": 0.02,
    /// "length": 0.3, "axis": "x"}`, `{"type": "discrete", "file": "mast.stl", "unit": "mm"}`
    /// (an STL, 3MF or STEP file; SolidCraft reads a STEP file, and 3MF and STEP files carry
    /// their own unit) or `{"type": "parametric", "design": "wing.sc", "parameters": {"span":
    /// "300 mm"}}`. A relative file is taken from the case file's folder.
    pub source: fluidcraft::parts::PartSource,
    /// Scaled about the pivot (`centre`, the part's centre and the default, or `origin`), then
    /// turned about X, then Y, then Z (degrees) about it, then moved (m). Default: as the source
    /// gives it.
    pub placement: Option<PlacementIn>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartSet {
    /// The part's name: one of a wind tunnel's parts (parts.list), or the setup part of a case's
    /// one STL file, which then becomes a part of its own (as parts.add keeps it).
    pub name: String,
    /// Where the part sits, as a whole.
    pub placement: PlacementIn,
}

/// A placement as the parts commands take it: scaled about the pivot, then turned about X, then
/// Y, then Z through the pivot, then moved. Without a pivot it is the part's centre.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlacementIn {
    /// Move along X, Y and Z, m. Default none.
    #[serde(default)]
    pub translate: [f64; 3],
    /// Turn about X, then Y, then Z, degrees, each about an axis through the pivot. Default none.
    #[serde(default)]
    pub rotate: [f64; 3],
    /// Scale factor about the pivot. Default 1.
    #[serde(default = "one")]
    pub scale: f64,
    /// What the part turns and scales about: `centre` (the centre of its box as its file or shape
    /// makes it; the default) or `origin` (0, 0, 0 of its own coordinates).
    #[serde(default = "centre")]
    pub pivot: fluidcraft::parts::Pivot,
    /// A frame (one of the case's frames: frame.add) that `translate` and `rotate` are written
    /// in; its origin moves the part too. Default none: the global axes ("Lab").
    #[serde(default)]
    pub frame: Option<String>,
}

impl From<PlacementIn> for fluidcraft::parts::Placement {
    fn from(p: PlacementIn) -> Self {
        fluidcraft::parts::Placement { translate: p.translate, rotate: p.rotate, scale: p.scale, pivot: p.pivot, frame: p.frame.filter(|f| !f.trim().is_empty() && f != fluidcraft_case::setup::LAB_FRAME) }
    }
}

fn one() -> f64 {
    1.0
}

fn centre() -> fluidcraft::parts::Pivot {
    fluidcraft::parts::Pivot::Centre
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsSet {
    /// The part's name, as parts.list gives it.
    pub name: String,
    /// Values by the names a study uses, e.g. `{"radius": "60 mm", "rotate.y": -4,
    /// "param.span": "300 mm"}`: lengths in m and angles in degrees unless a unit is given; a
    /// design parameter takes a SolidCraft expression.
    #[serde(default)]
    pub values: std::collections::BTreeMap<String, fluidcraft::study::Value>,
    /// A new source as a whole (see parts.add); the placement stays unless given too.
    pub source: Option<fluidcraft::parts::PartSource>,
    /// A new placement as a whole (see part.set).
    pub placement: Option<PlacementIn>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsRename {
    /// The part's name, as parts.list gives it.
    pub name: String,
    pub new_name: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartName {
    /// The part's name, as parts.list gives it.
    pub name: String,
}

/// A part as the parts commands show it, with what making it gave: its named surfaces and
/// size, or why it cannot be made.
/// The surface of part `p` of the case, where the part stands.
fn surface_of(s: &Session, p: &fluidcraft::parts::Part) -> Result<fluidcraft::parts::Surface, String> {
    p.in_lab(&s.case.setup)?.surface(Path::new("."))
}

fn part_json(p: &fluidcraft::parts::Part, made: &Result<fluidcraft::parts::Surface, String>) -> Value {
    let values: Vec<Value> = p.variables().into_iter().map(|(k, v)| json!({"target": format!("{}/{k}", p.name), "value": v, "unit": fluidcraft::parts::unit(&k)})).collect();
    let kind = serde_json::to_value(&p.source).ok().and_then(|v| v["type"].as_str().map(str::to_string));
    let mut j = json!({"name": p.name, "kind": kind, "source": p.source, "placement": p.placement, "values": values});
    match made {
        Ok(s) => {
            let (lo, hi) = s.aabb();
            j["surfaces"] = json!(s.groups);
            j["triangles"] = json!(s.tris.len());
            j["size_m"] = json!([0, 1, 2].map(|a| hi[a] - lo[a]));
        }
        Err(e) => j["error"] = json!(e),
    }
    j
}

fn part_names(s: &Session) -> Vec<&str> {
    s.case.tunnel.parts.iter().map(|p| p.name.as_str()).collect()
}

fn part_index(s: &Session, name: &str) -> Result<usize, ApiError> {
    s.case.tunnel.parts.iter().position(|p| p.name == name).ok_or_else(|| match part_names(s) {
        n if n.is_empty() => bad(format!("there is no part \"{name}\": the case has no parts (parts.add adds one)")),
        n => bad(format!("there is no part \"{name}\"; the parts are {}", n.join(", "))),
    })
}

/// Take a source's relative file from the case file's folder, or from the working folder when
/// the case has no file yet (made absolute, so saving the case elsewhere keeps it).
fn resolve_source(s: &Session, src: &mut fluidcraft::parts::PartSource) {
    use fluidcraft::parts::PartSource;
    if let PartSource::Parametric { design: f, .. } | PartSource::Discrete { file: f, .. } | PartSource::Buildings { file: f, .. } = src {
        let r = resolve(s, f);
        *f = std::path::absolute(&r).unwrap_or(r);
    }
}

/// The name a new part gets from its source.
fn source_name(src: &fluidcraft::parts::PartSource) -> String {
    use fluidcraft::parts::PartSource;
    match src {
        PartSource::Parametric { design: f, .. } | PartSource::Discrete { file: f, .. } => {
            f.file_stem().map(|n| n.to_string_lossy().replace(['/', '*'], "_").trim().to_string()).filter(|n| !n.is_empty()).unwrap_or_else(|| "Part".into())
        }
        PartSource::Buildings { .. } => "Buildings".into(),
        PartSource::Box { .. } => "Box".into(),
        PartSource::Sphere { .. } => "Sphere".into(),
        PartSource::Cylinder { .. } => "Cylinder".into(),
    }
}

/// The name the case's STL part keeps as a part of its own: the one its setup part has (Part,
/// unless you renamed it there).
fn stl_part_name(s: &Session) -> String {
    stl_part_name_of(&s.case)
}

/// The name the case's one STL part (`tunnel.stl`) has as a part: its setup part's, else Part.
pub fn stl_part_name_of(c: &fluidcraft::case::Case) -> String {
    c.setup.parts.iter().next().map(|p| p.name.clone()).filter(|n| fluidcraft::parts::check_name(n).is_ok()).unwrap_or_else(|| "Part".into())
}

/// Whether part.set can place the case's one STL part, which then becomes a part of its own; if
/// not, why. A body's hull keeps the coordinates of its file, which its mass properties and
/// launch are given in; a setup that is not the wind tunnel's places its parts as their files
/// do; a file read at a scale that is no unit needs a unit first.
pub fn stl_part_placeable(c: &fluidcraft::case::Case) -> Result<(), String> {
    let name = stl_part_name_of(c);
    if c.tunnel.stl.as_os_str().is_empty() || !c.tunnel.parts.is_empty() {
        return Err("the case has no STL part of its own".into());
    }
    if let Some(b) = c.setup.bodies.get(0) {
        return Err(format!(
            "Part \"{name}\" stays where its file puts it: it is the hull of body \"{}\", whose centre of gravity, inertia and launch are given in the coordinates of the file.",
            b.name
        ));
    }
    if !c.is_tunnel_region() {
        return Err(format!("Part \"{name}\" stays where its file puts it: the case's setup is not the wind tunnel's, and places its parts as their files do."));
    }
    if !stl_part(&name, &c.tunnel.stl, c.tunnel.scale).placement.is_identity() {
        let units: Vec<&str> = fluidcraft::parts::LengthUnit::ALL.iter().map(|u| u.label()).collect();
        return Err(format!(
            "Part \"{name}\" is read at a scale of {} m per unit, which is not one of the units ({}). Click the part in the tree, open its Units list (it says \"custom\") and pick the unit the file was made in (usually mm for CAD, m otherwise); case.set with \"unit\" does the same.",
            c.tunnel.scale,
            units.join(", ")
        ));
    }
    Ok(())
}

/// The case's STL part as a part of its own named `name`, in the unit the case reads the file in.
pub(crate) fn stl_part(name: &str, stl: &Path, scale: f64) -> fluidcraft::parts::Part {
    use fluidcraft::parts::{LengthUnit, Part, PartSource, Placement};
    let unit = LengthUnit::of_metres(scale);
    // a scale that is no unit is one too: about the origin, as the file's coordinates are
    let placement = if unit.is_some() { Placement::centred() } else { Placement { scale, ..Placement::default() } };
    Part { name: name.into(), source: PartSource::Discrete { file: stl.to_path_buf(), unit: unit.unwrap_or(LengthUnit::M), solid: None }, placement, surface_ops: vec![], feature_angle: fluidcraft::parts::auto_feature_angle() }
}

/// Make the case's one STL part a part of its own, and say so; `None` when it has none.
pub(crate) fn keep_stl_part(s: &mut Session) -> Result<Option<String>, ApiError> {
    let stl = s.case.tunnel.stl.clone();
    if !s.case.tunnel.parts.is_empty() || stl.as_os_str().is_empty() {
        return Ok(None);
    }
    let kept = stl_part(&stl_part_name(s), &stl, s.case.tunnel.scale);
    let was = s.case.setup.parts.by_name(&kept.name).map(|p| p.surfaces.clone());
    set_parts(s, vec![kept.clone()])?;
    let mut note = format!("the case's STL part {} is a part of its own now, \"{}\"", stl.display(), kept.name);
    if let Some(r) = kept_surface_follows(s, &kept, was) {
        note.push_str(&format!("; {r}"));
    }
    Ok(Some(note))
}

/// Make `parts` the case's parts and its geometry; when the geometry cannot be made, the
/// parts are put back.
pub(crate) fn set_parts_pub(s: &mut Session, parts: Vec<fluidcraft::parts::Part>) -> Result<(), ApiError> {
    set_parts(s, parts)
}

fn set_parts(s: &mut Session, parts: Vec<fluidcraft::parts::Part>) -> Result<(), ApiError> {
    let old = std::mem::replace(&mut s.case.tunnel.parts, parts);
    let old_part = s.part.clone();
    if let Err(e) = s.remake_part() {
        s.case.tunnel.parts = old;
        s.part = old_part;
        return Err(bad(e));
    }
    Ok(())
}

/// Whether the case's parts are the setup tree's. A tunnel made of parts keeps them also when objects of your own (a
/// boundary on a part's surface) make it a case of that tree, and a frame may be there before the part it is for.
fn has_setup_parts(s: &Session) -> bool {
    let but_for_frames = fluidcraft_case::setup::Setup { frames: Default::default(), ..s.case.setup.clone() };
    s.case.tunnel.parts.is_empty() && crate::setupedit::is_setup_case(&but_for_frames)
}

/// The parts commands edit a wind tunnel's parts; a case set up in the setup tree has setup
/// parts instead.
fn tunnel_case(s: &Session) -> Result<(), ApiError> {
    if has_setup_parts(s) {
        return Err(bad("the parts commands edit a wind tunnel's parts ([[tunnel.parts]]); this case is set up in the setup tree, whose parts are setup parts (setup.get shows them)"));
    }
    Ok(())
}

fn parts_list(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let parts: Vec<Value> = s.case.tunnel.parts.iter().map(|p| part_json(p, &surface_of(s, p))).collect();
    let mut out = json!({"parts": parts});
    if has_setup_parts(s) {
        out["note"] = json!("the case is set up in the setup tree: its parts are setup parts (setup.get shows them)");
    } else if s.case.tunnel.parts.is_empty() {
        out["note"] = json!(match s.case.tunnel.stl.as_os_str().is_empty() {
            true => "the case has no parts: add one with parts.add".to_string(),
            false => format!("the case has no parts: its geometry is the STL file {}, which parts.add keeps as a part named {}", s.case.tunnel.stl.display(), stl_part_name(s)),
        });
    }
    Ok(out.into())
}

pub(crate) fn parts_add(s: &mut Session, p: PartsAdd) -> Result<Output, ApiError> {
    tunnel_case(s)?;
    let mut source = p.source;
    resolve_source(s, &mut source);
    let mut parts = s.case.tunnel.parts.clone();
    let kept = (parts.is_empty() && !s.case.tunnel.stl.as_os_str().is_empty()).then(|| stl_part(&stl_part_name(s), &s.case.tunnel.stl, s.case.tunnel.scale));
    // the surfaces of the setup part the STL part was
    let was = kept.as_ref().and_then(|k| s.case.setup.parts.by_name(&k.name)).map(|p| p.surfaces.clone());
    parts.extend(kept.clone());
    let name = match p.name.map(|n| n.trim().to_string()) {
        Some(n) => {
            fluidcraft::parts::check_name(&n).map_err(bad)?;
            if parts.iter().any(|q| q.name == n) {
                return Err(bad(format!("there is already a part \"{n}\"")));
            }
            n
        }
        None => fluidcraft::parts::unique_name(&parts, &source_name(&source)),
    };
    let part = fluidcraft::parts::Part {
        name,
        source,
        placement: p.placement.map_or_else(fluidcraft::parts::Placement::centred, Into::into),
        surface_ops: vec![],
        feature_angle: fluidcraft::parts::auto_feature_angle(),
    };
    let made = surface_of(s, &part).map_err(bad)?;
    parts.push(part.clone());
    set_parts(s, parts)?;
    let mut out = json!({"added": part_json(&part, &Ok(made)), "parts": part_names(s), "node": format!("geometry/parts/{}", part.name), "derived": derived(s)});
    if let Some(k) = &kept {
        let mut note = format!("the case's STL part {} is kept as the part \"{}\"", s.case.tunnel.stl.display(), k.name);
        if let Some(r) = kept_surface_follows(s, k, was) {
            note.push_str(&format!("; {r}"));
        }
        out["note"] = json!(note);
    }
    Ok(out.into())
}

/// The case's STL part `k` kept as a part of its own, whose setup part had the surfaces `was`:
/// in one piece, its surface takes the name the part gives it (`Surface`, or the STL's solid
/// name), and the reports and boundaries on it follow. Returns what was renamed.
pub(crate) fn kept_surface_follows(s: &mut Session, k: &fluidcraft::parts::Part, was: Option<Vec<String>>) -> Option<String> {
    let names = k.surface_names(Path::new("."));
    let (Some([from]), Ok([to])) = (was.as_deref(), names.as_deref()) else { return None };
    if from == to {
        return None;
    }
    let (from, to) = (format!("{}/{from}", k.name), format!("{}/{to}", k.name));
    s.case.rename_surface(&from, &to);
    Some(format!("its surface {from} is {to} now"))
}

fn parts_set(s: &mut Session, p: PartsSet) -> Result<Output, ApiError> {
    let i = part_index(s, &p.name)?;
    if p.values.is_empty() && p.source.is_none() && p.placement.is_none() {
        return Err(bad("nothing to change: give values, a source or a placement"));
    }
    let mut part = s.case.tunnel.parts[i].clone();
    if let Some(mut src) = p.source {
        resolve_source(s, &mut src);
        part.source = src;
    }
    if let Some(pl) = p.placement {
        part.placement = pl.into();
    }
    for (k, v) in &p.values {
        part.set(k, &v.to_string()).map_err(bad)?;
    }
    let made = surface_of(s, &part).map_err(bad)?;
    let mut parts = s.case.tunnel.parts.clone();
    parts[i] = part.clone();
    set_parts(s, parts)?;
    Ok(json!({"part": part_json(&part, &Ok(made)), "node": format!("geometry/parts/{}", part.name), "derived": derived(s)}).into())
}

/// part.set: place a part. A wind tunnel's part takes the placement as parts.set does; the case's
/// one STL part becomes a part of its own first, also in a case of the setup tree made from the
/// wind tunnel. A body's hull (a lifeboat's), whose mass properties and launch are given in the
/// coordinates of its file, stays where its file puts it.
fn part_set(s: &mut Session, p: PartSet) -> Result<Output, ApiError> {
    let placement: fluidcraft::parts::Placement = p.placement.into();
    let mut parts = s.case.tunnel.parts.clone();
    let mut note = None;
    let i = match parts.iter().position(|x| x.name == p.name) {
        Some(i) => i,
        None if !parts.is_empty() => return Err(part_index(s, &p.name).unwrap_err()),
        None => {
            let stl = s.case.tunnel.stl.clone();
            let name = stl_part_name(s);
            if stl.as_os_str().is_empty() || name != p.name {
                return Err(match s.case.setup.parts.by_name(&p.name) {
                    Some(_) => bad(format!("part \"{}\" is read from its own file by the case's setup, which places it as its file does", p.name)),
                    None if stl.as_os_str().is_empty() => bad(format!("there is no part \"{}\": the case has no part (geometry.import imports one, parts.add adds one)", p.name)),
                    None => bad(format!("there is no part \"{}\": the case's part is \"{name}\"", p.name)),
                });
            }
            stl_part_placeable(&s.case).map_err(bad)?;
            let kept = stl_part(&p.name, &stl, s.case.tunnel.scale);
            let was = s.case.setup.parts.by_name(&name).map(|p| p.surfaces.clone());
            note = Some((format!("the case's STL part {} is a part of its own now, \"{name}\"", stl.display()), kept.clone(), was));
            parts.push(kept);
            0
        }
    };
    parts[i].placement = placement;
    parts[i].check().map_err(bad)?;
    let made = surface_of(s, &parts[i]).map_err(bad)?;
    let part = parts[i].clone();
    set_parts(s, parts)?;
    let mut out = json!({"part": part_json(&part, &Ok(made)), "node": format!("geometry/parts/{}", part.name), "derived": derived(s)});
    if let Some((mut n, kept, was)) = note {
        if let Some(r) = kept_surface_follows(s, &kept, was) {
            n.push_str(&format!("; {r}"));
        }
        out["note"] = json!(n);
    }
    Ok(out.into())
}

fn parts_rename(s: &mut Session, p: PartsRename) -> Result<Output, ApiError> {
    part_index(s, &p.name)?;
    let new = p.new_name.trim().to_string();
    fluidcraft::parts::check_name(&new).map_err(bad)?;
    if new != p.name {
        // the one rename of setup objects: its setup part, its surfaces in boundaries, reports
        // and scenes, the study's variables and its bound numbers follow
        crate::setupedit::rename_in_case(&mut s.case, fluidcraft_case::setup::SetupKind::Part, &p.name, None, &new).map_err(bad)?;
    }
    Ok(json!({"renamed": p.name, "to": new, "node": format!("geometry/parts/{new}")}).into())
}

fn parts_delete(s: &mut Session, p: PartName) -> Result<Output, ApiError> {
    let i = part_index(s, &p.name)?;
    let mut parts = s.case.tunnel.parts.clone();
    parts.remove(i);
    // reports on the part's surfaces and study inputs of its values are left naming it
    let head = format!("{}/", p.name);
    let mut left: Vec<String> = s.case.reports.iter().filter(|r| r.surfaces.iter().any(|x| x.starts_with(&head))).map(|r| format!("report \"{}\"", r.name)).collect();
    left.extend(s.case.study.variables.iter().filter(|v| v.target.starts_with(&head)).map(|v| format!("study input {}", v.target)));
    // a boundary you made on its surfaces (the wind tunnel's own follow the parts)
    let yours = |b: &&fluidcraft_case::setup::Boundary| b.provenance == fluidcraft_case::provenance::Provenance::User && b.surfaces.iter().any(|x| x.starts_with(&head));
    left.extend(s.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).filter(yours).map(|b| format!("boundary \"{}\"", b.name)));
    let warning = match left.len() {
        0 => None,
        1 => Some(format!("{} still names the deleted part: change or delete it", left[0])),
        _ => Some(format!("{} still name the deleted part: change or delete them", left.join(", "))),
    };
    if !parts.is_empty() {
        set_parts(s, parts)?;
        let mut out = json!({"deleted": p.name, "parts": part_names(s)});
        if let Some(w) = warning {
            out["warning"] = json!(w);
        }
        return Ok(out.into());
    }
    // the last part: the case falls back on its STL file, or has no geometry
    s.case.tunnel.parts = parts;
    let made = s.remake_part();
    let note = match (&made, s.case.tunnel.stl.as_os_str().is_empty()) {
        (_, true) => "the case has no parts and no geometry now".to_string(),
        (Ok(()), false) => format!("the case has no parts now: its geometry is the STL file {} again", s.case.tunnel.stl.display()),
        (Err(e), false) => format!("the case has no parts now, and its STL file cannot be read: {e}"),
    };
    let mut out = json!({"deleted": p.name, "parts": part_names(s), "note": note});
    if let Some(w) = warning {
        out["warning"] = json!(w);
    }
    Ok(out.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ObjectRef {
    pub kind: Kind,
    /// The object's name, as case.get lists it.
    pub name: String,
}

pub(crate) fn object_get(s: &mut Session, p: ObjectRef) -> Result<Output, ApiError> {
    let c = &s.case;
    let missing = || bad(format!("no {} named \"{}\"", fluidcraft::case::kind_word(p.kind), p.name));
    let v = match p.kind {
        Kind::Mesh => json!(c.meshes.by_name(&p.name).ok_or_else(missing)?),
        Kind::Stop => json!(c.stopping.by_name(&p.name).ok_or_else(missing)?),
        Kind::Report => json!(c.reports.by_name(&p.name).ok_or_else(missing)?),
        Kind::Monitor => json!(c.monitors.by_name(&p.name).ok_or_else(missing)?),
        Kind::Scene => json!(c.scenes.by_name(&p.name).ok_or_else(missing)?),
        Kind::FieldFunction => json!(c.field_functions.by_name(&p.name).ok_or_else(missing)?),
        Kind::DerivedPart => json!(c.derived_parts.by_name(&p.name).ok_or_else(missing)?),
        Kind::Parameter => json!(c.parameters.by_name(&p.name).ok_or_else(missing)?),
        Kind::Table => json!(c.tables.by_name(&p.name).ok_or_else(missing)?),
    };
    Ok(json!({"kind": p.kind, "object": v}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ObjectSet {
    pub kind: Kind,
    /// The object's name, as case.get lists it.
    pub name: String,
    /// The object's new settings, in the form object.get gives (its `name` may be left out).
    pub object: Value,
}

fn replace<T: DeserializeOwned + fluidcraft::case::Named + Clone>(l: &mut fluidcraft::case::ObjectList<T>, name: &str, v: Value) -> Result<(), ApiError> {
    replace_checked(l, name, v, |_: &T| Ok(()))
}

/// [`replace`], refusing an object that `check` finds wrong (before anything changes).
fn replace_checked<T: DeserializeOwned + fluidcraft::case::Named + Clone>(
    l: &mut fluidcraft::case::ObjectList<T>,
    name: &str,
    mut v: Value,
    check: impl Fn(&T) -> Result<(), String>,
) -> Result<(), ApiError> {
    let i = l.find(name).ok_or_else(|| bad(format!("no object named \"{name}\"")))?;
    match v.get("name").and_then(Value::as_str) {
        Some(n) if n != name => return Err(bad("object.set does not rename: use object.rename")),
        _ => {}
    }
    if let Value::Object(m) = &mut v {
        m.insert("name".into(), json!(name));
    }
    let o: T = serde_json::from_value(v).map_err(|e| bad(format!("object: {}", misread(&e))))?;
    check(&o).map_err(bad)?;
    *l.get_mut(i).unwrap() = o;
    Ok(())
}

/// `"prism_layers": 0` in a mesh given to `mesh.add` asks for none. In the mesh itself 0 is the
/// automatic choice, so none is said with `controls.no_prism_layers` (and `mesh.add` built from a
/// mesh leaves the automatic 0 out: [`fluidcraft::case::leave_out_automatic_layers`]).
fn no_layers_if_asked(mesh: &mut MeshSpec, given: &Value) {
    if let MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { controls, .. } } = &mut mesh.kind {
        if given.get("prism_layers") == Some(&json!(0)) && given.pointer("/controls/no_prism_layers").is_none() {
            controls.no_prism_layers = true;
        }
    }
}

/// A layer count of its own puts back the layers that had been turned off.
fn layers_back_on(mesh: &mut MeshSpec) {
    if let MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { prism_layers, controls, .. } } = &mut mesh.kind {
        if *prism_layers > 0 {
            controls.no_prism_layers = false;
        }
    }
}

pub(crate) fn object_set(s: &mut Session, p: ObjectSet) -> Result<Output, ApiError> {
    if let Some(e) = crate::names::unknown_setting(p.kind, &p.object) {
        return Err(bad(format!("object: {e}")));
    }
    let c = &mut s.case;
    c.index_of(p.kind, &p.name).map_err(bad)?;
    match p.kind {
        Kind::Mesh => {
            // settings without a generated mesh keep the one there is (mesh.status says whether
            // it is still up to date); `"generated": null` clears it
            let kept = c.meshes.by_name(&p.name).and_then(|m| m.generated.clone()).filter(|_| p.object.get("generated").is_none());
            replace::<MeshSpec>(&mut c.meshes, &p.name, p.object)?;
            if let Some(m) = c.meshes.find(&p.name).and_then(|i| c.meshes.get_mut(i)) {
                layers_back_on(m);
                if kept.is_some() {
                    m.generated = kept;
                }
            }
        }
        Kind::Stop => replace::<StopCriterion>(&mut c.stopping, &p.name, p.object)?,
        // a new display unit of another kind than the report's ("m/s" for a force) is refused;
        // one the case has already (a warning) does not stop other changes
        Kind::Report => {
            let had = c.reports.by_name(&p.name).and_then(|r| r.display_unit.clone());
            let mut object = p.object;
            if let Value::Object(m) = &mut object {
                m.entry("name").or_insert(json!(p.name));
            }
            // a surface statistic keeps its field's unit, a statistic that of its report
            if let Ok(mut r) = serde_json::from_value::<Report>(object.clone()) {
                crate::surface_reports::complete(c, &mut r, None).map_err(bad)?;
                c.complete_report(&mut r).map_err(bad)?;
                object = serde_json::to_value(r).map_err(|e| bad(e.to_string()))?;
            }
            let all = c.reports.clone();
            replace_checked::<Report>(&mut c.reports, &p.name, object, |r| match fluidcraft::case::display_problem(&all, r) {
                Some(e) if r.display_unit != had => Err(e),
                _ => Ok(()),
            })?
        }
        Kind::Monitor => replace::<Monitor>(&mut c.monitors, &p.name, p.object)?,
        Kind::Scene => {
            replace::<Scene>(&mut c.scenes, &p.name, p.object)?;
            if let Some(i) = c.scenes.find(&p.name) {
                let mut scene = c.scenes.0[i].clone();
                crate::scenes::name_surfaces(c, &mut scene);
                c.scenes.0[i] = scene;
            }
        }
        Kind::FieldFunction => replace::<fluidcraft_case::scene::FieldFunction>(&mut c.field_functions, &p.name, p.object)?,
        Kind::DerivedPart => replace::<fluidcraft_case::scene::DerivedPart>(&mut c.derived_parts, &p.name, p.object)?,
        // a file table's rows come from its file: the settings keep them (the columns stay as
        // they are); an extracted table is only what it reads. Neither turns into the other.
        Kind::Table => {
            let was = c.tables.by_name(&p.name).cloned().ok_or_else(|| bad(format!("no table named \"{}\"", p.name)))?;
            replace_checked::<fluidcraft_case::table::Table>(&mut c.tables, &p.name, p.object, |t| match (&was.extract, &t.extract) {
                (None, Some(_)) => Err("a table read from a file stays one: table.add makes an extracted table".into()),
                (Some(_), None) => Err("an extracted table stays one: table.import reads a table from a file".into()),
                (None, None) if t.columns.len() != was.columns.len() => Err("the columns come from the file: change a unit with table.set_unit, read the file again with table.reload".into()),
                _ => Ok(()),
            })?;
            if let Some(t) = c.tables.find(&p.name).and_then(|i| c.tables.get_mut(i)) {
                t.rows = was.rows.clone();
            }
        }
        // checked as parameter.set checks it
        Kind::Parameter => {
            let mut o = p.object.clone();
            if let Value::Object(m) = &mut o {
                m.entry("name").or_insert(json!(p.name));
            }
            let q: fluidcraft_case::params::Parameter = serde_json::from_value(o).map_err(|e| bad(format!("object: {e}")))?;
            if q.name != p.name {
                return Err(bad("object.set does not rename: use object.rename"));
            }
            crate::parameters::set_parameter(s, &p.name, Some(q.expression), Some(q.description))?;
        }
    }
    s.push_criteria();
    let mut r = object_get(s, ObjectRef { kind: p.kind, name: p.name })?.json;
    r["issues"] = issues(s);
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FolderTableParams {
    /// The folder's tree path: "reports", "stopping", "meshes" or "regions/<region>/boundaries".
    pub path: String,
    /// Also give the table as comma-separated values (`csv`), as Studio's Copy as CSV does.
    #[serde(default)]
    pub csv: bool,
}

fn folder_table(s: &mut Session, p: FolderTableParams) -> Result<Output, ApiError> {
    s.await_reports();
    let mut t = crate::foldertable::table(s, &p.path).map_err(bad)?;
    if p.csv {
        t["csv"] = json!(crate::foldertable::csv(&t));
    }
    Ok(t.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NodeActionsParams {
    /// The node's tree path, e.g. "reports/Drag force", "regions/Tunnel/Inlet", "physics/Fluid/turbulence", or a folder's ("meshes", "regions/Tunnel/zones").
    #[serde(default)]
    pub path: Option<String>,
    /// Several nodes selected together: the menu of the selection (what applies to all of them, each entry one `case.batch` step).
    #[serde(default)]
    pub paths: Option<Vec<String>>,
}

fn node_actions(s: &mut Session, p: NodeActionsParams) -> Result<Output, ApiError> {
    let st = crate::nodeactions::State::of(s);
    let paths: Vec<String> = match (p.path, p.paths) {
        (Some(one), None) => vec![one],
        (None, Some(many)) if !many.is_empty() => many,
        _ => return Err(bad("node.actions: give `path` (one node) or `paths` (several selected together)")),
    };
    let list = crate::nodeactions::actions_of(&s.case, &paths, st).ok_or_else(|| {
        let missing = paths.iter().find(|x| crate::nodeactions::actions(&s.case, x, st).is_none()).cloned().unwrap_or_default();
        bad(format!("no tree node at \"{missing}\": case.check and value.list name the nodes by their paths"))
    })?;
    let mut r = json!({ "actions": list });
    match paths.as_slice() {
        [one] => r["path"] = json!(one.trim_matches('/')),
        many => {
            r["paths"] = json!(many.iter().map(|x| x.trim_matches('/')).collect::<Vec<_>>());
            r["selection"] = json!(crate::selection::word(&s.case, many));
        }
    }
    Ok(r.into())
}

// ---------------------------------------------------------------- field functions

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FieldFunctionSet {
    /// The field function, by name.
    pub name: String,
    /// The new expression, e.g. `mag($Velocity) / 20`.
    pub expression: Option<String>,
    /// The new unit (free text; empty: worked out from the expression where it can be).
    pub unit: Option<String>,
}

/// A field function, what uses it and whether its expression reads.
fn field_function_json(s: &Session, name: &str) -> Result<Value, ApiError> {
    let f = s.case.field_functions.by_name(name).ok_or_else(|| bad(format!("no field function named \"{name}\"")))?;
    let used_by: Vec<Value> = s.case.field_users(name).into_iter().map(|(k, n)| json!({"kind": k, "name": n})).collect();
    let mut v = json!({"function": f, "used_by": used_by});
    if let Err(e) = fluidcraft_post::expr::Expression::parse(&f.expression) {
        v["problem"] = json!(e.to_string());
    }
    Ok(v)
}

fn field_function_set(s: &mut Session, p: FieldFunctionSet) -> Result<Output, ApiError> {
    let i = s.case.field_functions.find(&p.name).ok_or_else(|| bad(format!("no field function named \"{}\"", p.name)))?;
    let f = s.case.field_functions.get_mut(i).unwrap();
    if let Some(e) = p.expression {
        f.expression = e;
    }
    if let Some(u) = p.unit {
        f.unit = u.trim().to_string();
    }
    Ok(field_function_json(s, &p.name)?.into())
}

fn field_function_delete(s: &mut Session, p: NameParam) -> Result<Output, ApiError> {
    s.case.apply(Edit::Delete { kind: Kind::FieldFunction, name: p.name.clone() }).map_err(bad)?;
    Ok(json!({"deleted": p.name}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FieldFunctionExport {
    /// The TOML file to write; see `path` of case.open.
    pub path: PathBuf,
    /// The field functions to write, by name (all of them by default).
    pub names: Option<Vec<String>>,
}

/// A file of field functions, as field_function.export writes it.
#[derive(Serialize, Deserialize, Default)]
struct FieldFunctionFile {
    #[serde(default)]
    field_functions: Vec<fluidcraft_case::scene::FieldFunction>,
}

fn field_function_export(s: &mut Session, p: FieldFunctionExport) -> Result<Output, ApiError> {
    let all = &s.case.field_functions;
    let list: Vec<fluidcraft_case::scene::FieldFunction> = match &p.names {
        Some(names) => names.iter().map(|n| all.by_name(n).cloned().ok_or_else(|| bad(format!("no field function named \"{n}\"")))).collect::<Result<_, _>>()?,
        None => all.iter().cloned().collect(),
    };
    if list.is_empty() {
        return Err(state("the case has no field functions to export"));
    }
    let path = resolve(s, &p.path);
    let text = toml::to_string(&FieldFunctionFile { field_functions: list.clone() }).map_err(|e| io(e.to_string()))?;
    std::fs::write(&path, format!("# FluidCraft field functions (field_function.import reads them)\n{text}")).map_err(|e| io(format!("{}: {e}", path.display())))?;
    Ok(json!({"wrote": path, "field_functions": list.iter().map(|f| &f.name).collect::<Vec<_>>()}).into())
}

fn field_function_import(s: &mut Session, p: PathParam) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let text = std::fs::read_to_string(&path).map_err(|e| io(format!("{}: {e}", path.display())))?;
    let file: FieldFunctionFile = toml::from_str(&text).map_err(|e| bad(format!("{}: {e}", path.display())))?;
    if file.field_functions.is_empty() {
        return Err(bad(format!("{} has no [[field_functions]]", path.display())));
    }
    let (mut added, mut renamed, mut same) = (vec![], vec![], vec![]);
    for f in file.field_functions {
        if s.case.field_functions.iter().any(|g| *g == f) {
            same.push(f.name);
            continue;
        }
        let was = f.name.clone();
        let i = s.case.field_functions.add(f);
        let now = s.case.field_functions.get(i).unwrap().name.clone();
        if now != was {
            renamed.push((was, now.clone()));
        }
        added.push(now);
    }
    // the functions brought in read each other under their new names
    for n in &added {
        let f = s.case.field_functions.0.iter_mut().find(|f| f.name == *n).unwrap();
        for (was, now) in &renamed {
            f.rename_reference(was, now);
        }
    }
    let renamed: Vec<Value> = renamed.into_iter().map(|(was, now)| json!({"from": was, "to": now})).collect();
    Ok(json!({"added": added, "renamed": renamed, "already_there": same}).into())
}

// ---------------------------------------------------------------- run commands

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct GlossaryParam {
    /// A word to look up; matches terms, field names, the explanation and STAR-CCM+/Fluent names.
    /// A term the user guide says more about has `guide`, the guide's file and section.
    pub term: Option<String>,
}

fn help_glossary(_: &mut Session, p: GlossaryParam) -> Result<Output, ApiError> {
    let q = p.term.unwrap_or_default();
    let mut hits = crate::glossary::search(&q);
    if let Some(exact) = crate::glossary::lookup(&q) {
        hits.retain(|t| t.term != exact.term);
        hits.insert(0, exact);
    }
    // where the user guide says more ("Read more" in Studio)
    let terms: Vec<Value> = hits
        .iter()
        .map(|t| {
            let mut v = json!(t);
            if let Some(a) = t.guide() {
                v["guide"] = json!(format!("docs/user-guide.md#{a}"));
            }
            v
        })
        .collect();
    Ok(json!({"terms": terms}).into())
}

/// Each fidelity of a finite-volume case with what it costs.
fn fv_level_costs(s: &Session, status: Option<&crate::mesh::MeshStatus>) -> Value {
    let one = |(l, e): (fluidcraft::preflight::Level, crate::cost::FvEstimate)| json!({"level": l, "purpose": l.purpose(), "cells": e.cells, "steps": e.steps, "seconds": e.seconds, "time": e.time_text(), "on_gpu": e.on_gpu, "stops_sooner_when": e.sooner});
    s.fv_levels(status).into_iter().map(one).collect()
}

fn level_costs(s: &Session) -> Value {
    let Some(part) = s.part.as_ref() else { return json!([]) };
    let mut out = vec![];
    for l in fluidcraft::preflight::Level::ALL {
        let mut c = s.case.clone();
        if fluidcraft::preflight::set_level(&mut c, l).is_err() {
            return json!([]);
        }
        let o = c.tunnel_opts();
        let e = fluidcraft::preflight::estimate(&o, &c.stopping, part.size.map(|v| v * o.scale), c.gpu());
        out.push(json!({"level": l, "purpose": l.purpose(), "cells_across": l.cells(), "flow_throughs": l.flow_throughs(), "cells": e.cells, "seconds": e.seconds, "time": e.time_text(), "on_gpu": e.gpu.on_gpu()}));
    }
    json!(out)
}

fn run_preflight(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let list = s.prerun_issues();
    let missing = s.missing_for_run();
    let can_run = !fluidcraft::case::CaseIssue::blocks_run(&list) && missing.is_none() && !s.running();
    let mut r = json!({"can_run": can_run, "issues": issues_json(list)});
    if let Some(m) = missing {
        r["missing"] = json!(m);
    }
    match s.estimate() {
        Some(e) => {
            r["estimate"] = serde_json::to_value(&e).unwrap_or_default();
            r["time"] = json!(e.time_text());
            r["levels"] = level_costs(s);
            if let Some(p) = e.gpu.problem() {
                r["device_note"] = json!(p);
            }
            if e.under_resolved {
                let model = e.turbulence_model();
                r["accuracy_note"] = json!(format!("The grid is coarse for this Reynolds number: {model} is switched on and the result is indicative. A finer level gives a more reliable answer."));
            }
        }
        // a mesh read from a file holds the geometry: a run on one needs no part
        None if s.part.is_none() && s.missing_for_run().is_some() => r["next_step"] = json!("import a part (geometry.import)"),
        None => {
            let mesh = crate::mesh::status(&s.case, s.case_path.as_deref(), s.part_box(), &s.case.solver.mesh).ok();
            match s.fv_estimate(mesh.as_ref()) {
                Some(e) => {
                    r["estimate"] = serde_json::to_value(&e).unwrap_or_default();
                    match e.time_text() {
                        Some(t) => r["time"] = json!(t),
                        None => r["time_note"] = json!("how long a time step takes is known once a run in time has gone on this computer; run.status gives the seconds per step"),
                    }
                    r["levels"] = fv_level_costs(s, mesh.as_ref());
                    if let Some(p) = e.problem() {
                        r["device_note"] = json!(p);
                    }
                }
                None => r["note"] = json!("the cells of the mesh are not known before it is made, so there is no time estimate: mesh.make makes it"),
            }
        }
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LevelParam {
    pub level: fluidcraft::preflight::Level,
}

fn case_level(s: &mut Session, p: LevelParam) -> Result<Output, ApiError> {
    if s.running() {
        return Err(state("stop the run first: the grid cannot change while it runs"));
    }
    // a sea's mesh plan follows the level too (same names in both)
    let mut sea = vec![];
    if let Ok(level) = serde_json::from_value::<fluidcraft_case::setup::MeshLevel>(json!(p.level)) {
        for r in s.case.setup.regions.0.iter_mut() {
            if let Some(m) = r.sea_mesh.as_mut() {
                if m.level != level {
                    m.level = level;
                    m.refresh();
                    r.domain = m.domain();
                }
                sea.push(format!("regions/{}/sea_mesh: cells sized for {:?}", r.name, level));
            }
        }
    }
    let what = match fluidcraft::preflight::set_level(&mut s.case, p.level) {
        Ok(w) => w,
        // a sea case's grid is its mesh plan
        Err(_) if !sea.is_empty() => sea.join("; "),
        Err(e) => return Err(bad(e)),
    };
    let mut r = json!({"level": p.level, "changed": what, "sea_mesh": sea, "issues": issues(s)});
    if let Some(e) = s.estimate() {
        r["time"] = json!(e.time_text());
    } else if let Some(e) = s.fv_estimate(None) {
        r["cells"] = json!(e.cells);
        r["time"] = json!(e.time_text());
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunStart {
    /// Save the whole solution every this many seconds of physical time, for looking back at
    /// the flow later (the solution history). Without it only the last state is kept.
    pub history_every_s: Option<f64>,
}

fn run_start(s: &mut Session, p: RunStart) -> Result<Output, ApiError> {
    if p.history_every_s.is_some_and(|h| h.is_nan() || h <= 0.0) {
        return Err(bad("history_every_s must be more than 0"));
    }
    s.history_every = p.history_every_s;
    s.start_run().map_err(state)?;
    Ok(json!({"started": true, "results": s.run_dir, "derived": derived(s), "warnings": issues(s), "next": "call run.status (with wait_s to wait) until state is finished, stopped or failed"}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunResume {
    /// The run to continue (its number in results.list); the newest run that has restart files
    /// when left out.
    pub run: Option<u32>,
    /// A restart file to continue from instead (restart/restart-<step>.fcck in a run folder).
    pub file: Option<std::path::PathBuf>,
    /// Run this many more steps (iterations of a steady run, time steps of a run in time), whatever
    /// the stopping criteria say; without it the run goes on until its stopping criteria say so. A
    /// limit such as Maximum steps counts the steps before the file too.
    pub steps: Option<usize>,
    /// As for run.start.
    pub history_every_s: Option<f64>,
}

fn run_resume(s: &mut Session, p: RunResume) -> Result<Output, ApiError> {
    if p.history_every_s.is_some_and(|h| h.is_nan() || h <= 0.0) {
        return Err(bad("history_every_s must be more than 0"));
    }
    if p.steps == Some(0) {
        return Err(bad("steps must be at least 1"));
    }
    if s.refined_lattice() {
        return Err(state("this case runs on a refined lattice, and a refined lattice cannot be continued from a restart file yet (its runs save none, and a restart file of an earlier run is for another grid): start a new run (run.start), or switch refinement off"));
    }
    let (file, step, time, damaged) = match p.file {
        Some(f) => {
            let (info, _) = fluidcraft_case::restart::open(&f).map_err(|e| bad(format!("{}: {e}", f.display())))?;
            (f, info.step, info.time, vec![])
        }
        None => {
            let (_, info, damaged) = s.latest_restart(p.run).map_err(state)?;
            (info.path, info.step, info.time, damaged)
        }
    };
    if let Some(why) = s.meshed_otherwise(&file) {
        return Err(state(why));
    }
    let budget = p.steps.map_or(crate::run::Budget::Criteria, crate::run::Budget::Exactly);
    if budget.criteria() {
        // a run past its limit already would end before its first step, and one that has settled soon after
        let limit = crate::cost::limits(&s.case, s.part_size()).into_iter().find(|(_, end)| step >= *end as u64).map(|l| l.0);
        let ended = || s.earlier(&file)?.ended.filter(|(at, _)| *at as u64 == step).map(|e| e.1);
        if let Some(name) = limit.or_else(ended) {
            let from = p.run.map_or(String::new(), |n| format!("\"run\": {n}, "));
            return Err(state(met_already_error(s, crate::run::met_already(&name), &GoOn { more: format!("run.resume {{{from}\"steps\": N}}"), again: "run.resume" })));
        }
    }
    s.history_every = p.history_every_s;
    s.start_run_with(Some(file.clone()), budget).map_err(state)?;
    let mut o = json!({"started": true, "continues_from": file, "step": step, "time": time, "results": s.run_dir, "warnings": issues(s), "next": "call run.status (with wait_s to wait) until state is finished, stopped or failed"});
    if !damaged.is_empty() {
        // the run starts from an earlier step than its newest file
        o["damaged_restart_files"] = json!(damaged);
    }
    Ok(o.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunAutosave {
    /// Save every this many minutes of wall-clock time (0: not by time).
    pub every_minutes: Option<f64>,
    /// Save every this many steps or iterations (0: not by steps).
    pub every_steps: Option<u64>,
    /// Keep the newest this many restart files of each run (at least 1).
    pub keep: Option<usize>,
    /// No restart files at all.
    pub off: Option<bool>,
}

fn run_autosave(s: &mut Session, p: RunAutosave) -> Result<Output, ApiError> {
    let mut a = s.case.solver.autosave();
    if p.every_minutes.is_some_and(|m| !(m >= 0.0 && m.is_finite())) {
        return Err(bad("every_minutes must be 0 or more"));
    }
    if p.keep == Some(0) {
        return Err(bad("keep must be at least 1"));
    }
    let changed = p.every_minutes.is_some() || p.every_steps.is_some() || p.keep.is_some() || p.off.is_some();
    if p.off == Some(true) {
        a.every_minutes = 0.0;
        a.every_steps = 0;
    }
    if let Some(m) = p.every_minutes {
        a.every_minutes = m;
    }
    if let Some(n) = p.every_steps {
        a.every_steps = n;
    }
    if let Some(k) = p.keep {
        a.keep = k;
    }
    if changed {
        s.case.solver.autosave = Some(a);
    }
    Ok(json!({"autosave": a, "in_words": a.describe(), "applies_to": "runs started from now on"}).into())
}

/// Every report's row of the Report values table ([`crate::report_table`]) by name, with its
/// definition: latest value, mean, minimum and maximum over the last quarter of the run, unit,
/// samples, source and a coefficient's reference values. `case` is the session's as the run is read
/// ([`fluidcraft::case::Case::as_run`]).
fn report_map(case: &fluidcraft::case::Case, rows: &[crate::report_table::Row]) -> Value {
    let mut m = Map::new();
    // the rows are those of the reports with the surfaces broken down, by name
    let all = case.reports_with_parameters();
    for (r, row) in rows.iter().filter_map(|row| all.by_name(&row.name).map(|r| (r, row))) {
        let mut v = json!({
            "latest": row.latest,
            "mean_last_quarter": row.mean,
            "min_last_quarter": row.min,
            "max_last_quarter": row.max,
            "samples": row.samples,
            "unit": row.unit,
            "step": row.step,
            "source": row.source,
            "definition": r.kind,
        });
        if !r.surfaces.is_empty() {
            v["surfaces"] = json!(r.surfaces);
        }
        // a report averaged over a window: its statistics are over that window
        if let Some(w) = &r.average_over {
            for k in ["mean", "min", "max"] {
                if let Some(x) = v.as_object_mut().and_then(|o| o.remove(&format!("{k}_last_quarter"))) {
                    v[format!("{k}_over_window")] = x;
                }
            }
            v["average_over"] = json!(w);
            v["window"] = json!(w.describe());
        }
        // values in a display unit: what they are kept in (stopping criteria take that)
        if row.unit != r.unit() {
            v["si_unit"] = json!(r.unit());
        }
        // a coefficient's reference values, with where each came from
        if let Some(rv) = &row.reference {
            v["reference"] = json!(rv);
        }
        // whether it has settled, over the last fifth of the run or more
        if let Some(t) = row.trend {
            v["trend"] = json!(t);
            v["moves"] = json!(row.moves);
            if let Some(n) = row.over {
                v["over_iterations"] = json!(n);
            }
            // (a temperature: also in steps of its unit)
            if let Some(step) = row.moved {
                v["moved"] = json!(step);
            }
        }
        // added while the run goes: when it gets values
        if let Some(w) = row.pending {
            v["pending"] = json!(w);
        }
        m.insert(r.name.clone(), v);
    }
    Value::Object(m)
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Status {
    /// Wait up to this many seconds (at most 300) for news from the run or for it to end.
    pub wait_s: Option<f64>,
    /// With wait_s: wait for the run to end instead of for the next sample.
    #[serde(default)]
    pub until_end: bool,
}

fn run_status(s: &mut Session, p: Status) -> Result<Output, ApiError> {
    let r = s.run.as_ref().ok_or_else(|| state("nothing has been run: call run.start"))?;
    if let Some(w) = p.wait_s {
        wait(&r.watch(), w, p.until_end);
    }
    s.await_reports();
    let mut v = r.progress(|p| {
        let total = p.total_steps;
        let frac = total.filter(|t| *t > 0).map(|t| (p.step as f64 / t as f64).min(1.0));
        // from the steps of this stretch: a run that went on after it had ended counts from there
        let done = p.step.saturating_sub(p.first_step);
        let eta = match (p.state, total) {
            (RunState::Running | RunState::Initialising, Some(t)) if done > 0 => Some(p.elapsed_s / done as f64 * t.saturating_sub(p.step) as f64),
            _ => None,
        };
        // a steady finite-volume run counts iterations: its "time" is their count
        let steady = p.status.is_some_and(|x| x.steady());
        let rows = crate::report_table::run_rows(s, &r.spec, p);
        let answer = crate::report_table::answer(&s.case, &rows, p.state.active(), p.energy_spot.as_ref());
        json!({
            "state": p.state,
            // how far the mesh is that the run makes first (null once it is made)
            "meshing": p.meshing.as_ref().filter(|j| !j.over()).map(|j| j.json()),
            "reason": p.reason,
            "error": p.error,
            // a failed run's one-click fix: a command (value.set on a setting), then run.start again
            "error_fix": p.error_fix,
            "step": p.step,
            "went_on_from_step": (p.first_step > 0).then_some(p.first_step),
            "can_go_on": p.can_go_on(),
            // the stopping criteria met at the latest check (the tree ticks them)
            "criteria_met": p.met,
            "steps_are": if steady { "iterations" } else { "time steps" },
            "step_limit": total,
            "progress": frac,
            "simulated_time_s": p.samples.last().filter(|_| !steady).map(|x| x.time),
            "elapsed_s": p.elapsed_s,
            "eta_s": eta,
            // the lattice's speed; a finite-volume run tells how it goes instead
            "mlups": p.status.is_none().then_some(p.mlups),
            "seconds_per_step": p.status.map(|x| x.seconds_per_step),
            "memory_bytes": p.status.and_then(|x| x.memory_bytes),
            "time_step_s": p.status.and_then(|x| x.time_step),
            "courant_max": p.status.and_then(|x| x.courant_max),
            "courant_mean": p.status.and_then(|x| x.courant_mean),
            "courant_away_from_walls": p.status.and_then(|x| x.courant_away_from_walls),
            "interface_courant": p.status.and_then(|x| x.interface_courant),
            "inner_iterations": p.status.and_then(|x| x.inner_iterations),
            "max_inner_iterations": p.status.and_then(|x| x.max_inner_iterations),
            "time_steps_at_max_inner_iterations": p.status.and_then(|x| x.inner_iterations).map(|_| p.inner_at_max.0),
            // as the case's residual plot shows them, which its Residual limit reads
            "residuals": p.residuals.last().map(|r| json!({"step": r.step, "normalisation": r.read.id(), "values": r.read().into_iter().map(|r| (r.field, r.value)).collect::<std::collections::BTreeMap<_, _>>()})),
            "device": p.device,
            "summary": p.summary,
            "notes": p.notes,
            // what the run found, in a line: its main report and whether that has settled
            "answer": answer,
            "reports": report_map(&s.case_of_run(), &rows),
        })
    });
    // what was changed since the run before it, and what the answer was then
    v["before"] = json!(crate::runs::own_beside(s));
    // how far a finer mesh may still move it, once runs at other fidelities tell
    v["mesh_study"] = json!(s.own_mesh_study().as_deref());
    Ok(v.into())
}

/// Wait on a run, used by `run.status`; the MCP server calls it without holding the session.
pub fn wait(w: &crate::RunWatch, seconds: f64, until_end: bool) {
    let t = Duration::from_secs_f64(seconds.clamp(0.0, 300.0));
    if until_end {
        w.wait_end(t)
    } else {
        w.wait_change(t, w.seq())
    }
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunLog {
    /// The first line to give (0: from the start); the `next` of the previous answer gives the
    /// lines since.
    #[serde(default)]
    pub since: usize,
}

fn run_log(s: &mut Session, p: RunLog) -> Result<Output, ApiError> {
    let r = s.run.as_ref().ok_or_else(|| state("nothing has been run: call run.start"))?;
    let (lines, next) = r.progress(|g| (g.log.get(p.since..).unwrap_or_default().to_vec(), g.log.len()));
    Ok(json!({"run": s.run_id, "lines": lines, "next": next}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunMore {
    /// At most this many more steps (iterations of a steady run, time steps of a run in time);
    /// without it the run goes on until its stopping criteria say so. When a stopping criterion
    /// is met already (the run ended at it), these steps run all the same, whatever the criteria
    /// say, as run.step runs them.
    pub steps: Option<usize>,
}

/// The commands that go on with a run that ended at a stopping criterion.
struct GoOn {
    /// More steps, whatever the criteria say: "run.more {"steps": N}".
    more: String,
    /// The command to give again once the criterion is raised.
    again: &'static str,
}

/// The error of Run on a run that ended at a stopping criterion: which one, and the commands that
/// go on (more steps whatever the criteria say, a raised criterion, or the criterion off).
fn met_already_error(s: &Session, error: String, go_on: &GoOn) -> String {
    let GoOn { more, again } = go_on;
    let Some(reason) = crate::run::met_in(&error) else { return error };
    let Some(c) = s.case.stopping.iter().find(|c| c.name == reason) else {
        // criteria that stop the run together: all of them must hold
        return format!(
            "the stopping criteria \"{reason}\" are met already, so Run has nothing to do: {more} runs N more steps whatever the criteria say; or change one of them (object.patch {{\"kind\": \"stop\", \"name\": ..., \"path\": ..., \"value\": ...}}) or switch it off (stopping.enable {{\"name\": ..., \"enabled\": false}}) and {again} again"
        );
    };
    let n = &c.name;
    let first_flow = s.case.stopping.iter().find(|c| matches!(c.kind, StopKind::FlowThroughs { .. }));
    let patch = |path: &str, to: String| format!("object.patch {{\"kind\": \"stop\", \"name\": \"{n}\", \"path\": \"{path}\", \"value\": {to}}}");
    let more_than = |path: &str, v: &dyn std::fmt::Display| format!("raise it with {}", patch(path, format!("<more than {v}>")));
    let less_than = |path: &str, v: f64| format!("tighten it with {}", patch(path, format!("<less than {v}>")));
    let (what, change) = match &c.kind {
        StopKind::FlowThroughs { passes } if first_flow.is_some_and(|f| f.name == c.name) => {
            (format!("{passes} flow-throughs"), format!("raise it with case.set {{\"flow_throughs\": <more than {passes}>}}"))
        }
        StopKind::FlowThroughs { passes } => (format!("{passes} flow-throughs"), more_than("/passes", passes)),
        StopKind::Steps { steps } => (format!("{steps} steps"), more_than("/steps", steps)),
        StopKind::PhysicalTime { seconds } => (format!("{seconds} s"), more_than("/seconds", seconds)),
        StopKind::WallTime { seconds } => (format!("{seconds} s of wall-clock time"), more_than("/seconds", seconds)),
        StopKind::Residual { below, .. } => (format!("residuals below {below}"), less_than("/below", *below)),
        k @ StopKind::Asymptotic { tolerance, .. } => (crate::cost::when(&s.case, k), less_than("/tolerance", *tolerance)),
        k => (
            crate::cost::when(&s.case, k),
            format!("change its settings with object.patch {{\"kind\": \"stop\", \"name\": \"{n}\", \"path\": ..., \"value\": ...}} (object.get shows them)"),
        ),
    };
    format!(
        "the stopping criterion \"{n}\" is met already ({what}), so Run has nothing to do: {more} runs N more steps whatever the criteria say; or {change} and {again} again; or switch it off with stopping.enable {{\"name\": \"{n}\", \"enabled\": false}}"
    )
}

fn run_more(s: &mut Session, p: RunMore) -> Result<Output, ApiError> {
    use crate::run::Budget;
    if p.steps == Some(0) {
        return Err(bad("steps must be at least 1"));
    }
    let from = s.run.as_ref().map(|r| r.progress(|p| p.step));
    let mut note = None;
    let limit = match p.steps {
        None => {
            let go_on = GoOn { more: "run.more {\"steps\": N} (or run.step {\"n\": N})".into(), again: "run.more" };
            s.continue_run(Budget::Criteria).map_err(|e| state(met_already_error(s, e, &go_on)))?
        }
        Some(n) => match s.continue_run(Budget::AtMost(n)) {
            // the run ended at a stopping criterion: the steps asked for run all the same, as Step runs them
            Err(e) if crate::run::met_in(&e).is_some() => {
                note = crate::run::met_in(&e).map(|why| format!("\"{why}\" is met already: these {n} steps run without the stopping criteria, as run.step runs them"));
                s.continue_run(Budget::Exactly(n)).map_err(state)?
            }
            r => r.map_err(state)?,
        },
    };
    let mut r = json!({"continued": true, "run": s.run_id, "from_step": from, "step_limit": limit, "results": s.run_dir, "next": "call run.status (with wait_s to wait) until state is finished, stopped or failed"});
    if let Some(n) = note {
        r["note"] = json!(n);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunStep {
    /// Steps to run (iterations of a steady run, time steps of a run in time); the solver's Step
    /// count when left out (value.set on solvers/solver step_size; 1 unless set).
    pub n: Option<usize>,
}

fn run_step(s: &mut Session, p: RunStep) -> Result<Output, ApiError> {
    let n = p.n.unwrap_or_else(|| s.case.solver.step_size());
    if n == 0 {
        return Err(bad("n must be at least 1"));
    }
    if s.running() {
        return Err(state("a run is going: Step goes on with a run that has ended (stop it first, run.stop)"));
    }
    let budget = crate::run::Budget::Exactly(n);
    let next = "call run.status (with wait_s to wait) until state is finished, stopped or failed";
    if s.live_solution() && s.solution_outdated().is_none() {
        let from = s.run.as_ref().map(|r| r.progress(|p| p.step));
        let limit = s.continue_run(budget).map_err(state)?;
        return Ok(json!({"steps": n, "initialized": false, "run": s.run_id, "from_step": from, "step_limit": limit, "results": s.run_dir, "next": next}).into());
    }
    // no solution yet, or one the case no longer fits: initialize and step a new run
    let why = s.live_solution().then(|| s.solution_outdated()).flatten();
    s.history_every = None;
    s.start_run_with(None, budget).map_err(state)?;
    let mut r = json!({"steps": n, "initialized": true, "run": s.run_id, "results": s.run_dir, "warnings": issues(s), "next": next});
    if let Some(w) = why {
        r["note"] = json!(format!("{w}: a new run starts from the initial conditions"));
    }
    Ok(r.into())
}

fn run_initialize(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    if s.running() {
        return Err(state("a run is going: stop it first (run.stop)"));
    }
    if s.live_solution() && s.solution_outdated().is_none() {
        let step = s.run.as_ref().map_or(0, |r| r.progress(|p| p.step));
        return Err(state(format!(
            "run {} has a solution that fits the case (at step {step}): Run (run.more) and Step (run.step) go on with it; to start from the initial conditions, clear it first (run.clear)",
            s.run_number()
        )));
    }
    s.history_every = None;
    s.start_run_with(None, crate::run::Budget::INITIALIZE).map_err(state)?;
    Ok(json!({"initializing": true, "run": s.run_id, "results": s.run_dir, "warnings": issues(s), "next": "call run.status (with wait_s and until_end) until it is finished (reason: initialised); then run.more or run.step go on from step 0"}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunClear {
    /// Clear the flow in memory, so the next run starts from the initial conditions (true
    /// unless given); its history goes with it.
    #[serde(default = "yes")]
    pub fields: bool,
    /// Clear the samples, residuals and report histories that plots and monitors show (true
    /// unless given).
    #[serde(default = "yes")]
    pub history: bool,
}

fn yes() -> bool {
    true
}

fn run_clear(s: &mut Session, p: RunClear) -> Result<Output, ApiError> {
    let folder = s.run_dir.clone();
    let run = s.clear_solution(p.fields, p.history).map_err(state)?;
    let next = if p.fields { "run.start (or run.step) starts a new run from the initial conditions" } else { "run.more goes on with the flow; the plots start again" };
    Ok(json!({"cleared": {"fields": p.fields, "history": p.history}, "run": run, "folder_kept": folder, "next": next}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunStop {
    /// Seconds to wait for the run to stop (default 60; 0: ask and return at once).
    pub wait_s: Option<f64>,
}

fn run_stop(s: &mut Session, p: RunStop) -> Result<Output, ApiError> {
    if p.wait_s.is_some_and(|w| !(w.is_finite() && w >= 0.0)) {
        return Err(bad("wait_s must be 0 or more seconds"));
    }
    let r = s.run.as_ref().ok_or_else(|| state("nothing has been run"))?;
    let was = r.progress(|p| p.state);
    if was.active() {
        r.request(crate::run::RunRequest::Stop);
        // the solver thread answers between chunks of about 100 ms
        let wait = p.wait_s.unwrap_or(60.0).min(86_400.0);
        if wait > 0.0 {
            r.watch().wait_end(Duration::from_secs_f64(wait));
        }
    }
    Ok(json!({"state": r.progress(|p| p.state), "was": was}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunRef {
    /// A stored run to read (its number in results.list). By default the session's run, or, in a
    /// case opened again that has not run since, its newest stored run.
    pub run: Option<u32>,
}

/// Which run a command read, for its answer: a stored run's number, state and folder, or the
/// session's own run.
fn from_run(s: &Session, st: Option<&crate::report::StoredRun>) -> Value {
    match st {
        Some(st) => json!({"run": st.manifest.run, "stored": true, "state": st.manifest.state, "finished_ms": st.manifest.finished_ms, "folder": st.dir}),
        None => json!({"run": s.run_dir.as_ref().and_then(|d| d.file_name()?.to_str()?.parse::<u32>().ok()), "stored": false}),
    }
}

fn report_get(s: &mut Session, p: RunRef) -> Result<Output, ApiError> {
    s.await_reports();
    let stored = s.stored_run(p.run).map_err(state)?;
    let table = match &stored {
        Some(st) => crate::report_table::stored_rows(s, st),
        None => crate::report_table::table(s),
    };
    let case = stored.as_ref().map_or_else(|| s.case_of_run(), |st| s.case.as_run(&st.case));
    let mut out = json!({"reports": report_map(&case, &table), "table": table});
    let wrong = match &stored {
        Some(st) => st.manifest.energy_spot.clone().filter(|_| st.manifest.finished_ms.is_some()),
        None => s.run.as_ref().and_then(|r| r.progress(|p| p.energy_spot.clone().filter(|_| !p.state.active()))),
    };
    if let Some(e) = wrong {
        out["wrong"] = json!(format!("Do not use these values: {}.", crate::report_table::wrong_in_words(&e, false)));
    }
    match (&stored, s.run.as_ref()) {
        (Some(st), _) => {
            out["state"] = json!(st.manifest.state);
            out["step"] = json!(st.samples.last().map(|x| x.step));
            out["time_s"] = json!(st.samples.last().map(|x| x.time));
            out["from_run"] = from_run(s, Some(st));
        }
        (None, Some(r)) => {
            r.progress(|p| {
                out["state"] = json!(p.state);
                out["step"] = json!(p.samples.last().map(|x| x.step));
                out["time_s"] = json!(p.samples.last().map(|x| x.time));
            });
            out["from_run"] = from_run(s, None);
        }
        (None, None) => {
            out["state"] = json!("no run");
            out["note"] = json!("nothing has been run: only reports that need no run (frontal areas) have values; run.start runs the case, report.get {run} reads a stored run");
        }
    }
    Ok(out.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ReportCompute {
    /// The reports to compute, by name (every report of the case by default).
    pub names: Option<Vec<String>>,
    /// A stored run to compute them from (its number in results.list), with the case's report
    /// definitions as they are now. By default the session's run, or, in a case opened again
    /// that has not run since, its newest stored run; reports that need no run (frontal areas)
    /// come from the part's geometry either way.
    pub run: Option<u32>,
    /// Take the values at this time step (the last sample at or before it); the latest by
    /// default. The mean, minimum and maximum are over the last quarter up to it.
    pub step: Option<usize>,
}

fn report_compute(s: &mut Session, p: ReportCompute) -> Result<Output, ApiError> {
    use crate::report_table::{context_for, kind_of, rows, run_label, End};
    if let Some(n) = p.names.iter().flatten().find(|n| s.case.reports.find(n).is_none()) {
        return Err(bad(format!("no report named \"{n}\"")));
    }
    s.await_reports();
    let now = s.report_context();
    let (case, samples, ctx, label, end) = match s.stored_run(p.run).map_err(state)? {
        Some(st) => (s.case.as_run(&st.case), st.samples, st.ctx, format!("run {}", st.manifest.run), End::of_stored(&st.case, &st.manifest)),
        None => match s.run.as_ref() {
            Some(r) => {
                let (samples, ctx, reason) = r.progress(|p| (p.samples.clone(), p.ctx, p.reason.clone()));
                (s.case_of_run(), samples, ctx, run_label(s), End::of(kind_of(&r.spec), &s.case.stopping, reason.as_deref()))
            }
            None => (s.case_of_run(), vec![], None, String::new(), s.case.solver.method.run_kind().into()),
        },
    };
    let upto = match p.step {
        Some(step) => samples.iter().rposition(|x| x.step <= step).map(|i| i + 1).ok_or_else(|| bad(format!("the run has no sample at or before step {step}")))?,
        None => samples.len(),
    };
    let ctx = context_for(&s.case.reports, ctx, now);
    // (at an earlier step the run had not come to its end)
    let end = if upto < samples.len() { End::of(end.kind, &case.stopping, None) } else { end };
    let table: Vec<_> =
        rows(&case.reports_with_parameters(), &samples[..upto], ctx.as_ref(), &label, end).into_iter().filter(|r| p.names.as_ref().is_none_or(|n| n.contains(&r.name))).collect();
    let lines: Vec<String> = table.iter().map(crate::report_table::line).collect();
    let mut out = json!({"reports": table, "lines": lines});
    if samples.is_empty() {
        out["note"] = json!("no run to read: only reports that need no run (frontal areas) have values; give run to read a stored run (results.list)");
    }
    Ok(out.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlotRender {
    /// The plot (a plot of the case's Plots folder: a monitor or the residuals), by name.
    pub name: String,
    /// The picture's size in pixels, 64 to 4096 (1200 × 600 when absent).
    pub width: Option<u32>,
    pub height: Option<u32>,
    /// Draw it from a stored run (its number in results.list) instead of the session's run.
    pub run: Option<u32>,
}

/// What plot.export writes.
#[derive(Deserialize, Serialize, JsonSchema, Clone, Copy, PartialEq, Debug)]
#[serde(rename_all = "lowercase")]
pub enum PlotFormat {
    /// The plotted data: a column for the horizontal axis and one per series, headed with
    /// their units ("Physical time [s]", "Drag force [N]").
    Csv,
    /// A picture.
    Png,
    /// A picture any browser or drawing program opens and scales.
    Svg,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlotExport {
    /// The plot, by name.
    pub name: String,
    /// The file to write. Relative paths are taken relative to the open case file's folder.
    pub path: PathBuf,
    /// csv, png or svg; from the file's extension when absent.
    pub format: Option<PlotFormat>,
    /// A picture's size in pixels, 64 to 4096 (1200 × 600 when absent).
    pub width: Option<u32>,
    pub height: Option<u32>,
    /// Take it from a stored run (its number in results.list) instead of the session's run.
    pub run: Option<u32>,
}

/// A plot picture's size from optional width and height.
fn plot_size(width: Option<u32>, height: Option<u32>) -> Result<(u32, u32), ApiError> {
    let (w, h) = (width.unwrap_or(1200), height.unwrap_or(600));
    let sizes = fluidcraft_report::plot::SIZES;
    if !sizes.contains(&w) || !sizes.contains(&h) {
        return Err(bad(format!("a plot picture is {} to {} pixels wide and high, not {w} × {h}", sizes.start(), sizes.end())));
    }
    Ok((w, h))
}

/// What a plot shows, in words for an agent: its title, axes and series with their latest values.
fn plot_json(p: &fluidcraft_report::model::Plot) -> Value {
    use fluidcraft_report::plot::{axis_label, drawn, has_second, title};
    let d = drawn(p);
    let series: Vec<Value> = p
        .series
        .iter()
        .zip(&d)
        .map(|(s, d)| {
            let latest = s.y.iter().rev().copied().find(|v| v.is_finite());
            let mut v = json!({"name": s.name, "unit": s.unit, "axis": d.axis, "visible": d.visible, "points": s.x.len().min(s.y.len()), "latest": latest});
            // a report added while the run went: its curve starts at its first value
            if let Some(i) = s.y.iter().position(|v| v.is_finite()).filter(|i| *i > 0) {
                v["starts_at"] = json!(s.x.get(i));
            }
            v
        })
        .collect();
    let mut v = json!({"title": title(p), "x_axis": axis_label(p, None), "first_axis": axis_label(p, Some(fluidcraft_case::plotstyle::Axis::First)), "series": series});
    if has_second(p) {
        v["second_axis"] = json!(axis_label(p, Some(fluidcraft_case::plotstyle::Axis::Second)));
    }
    if p.series.iter().all(|s| s.x.is_empty()) {
        v["note"] = json!("no data yet: run the case (run.start), or give run to draw a stored run (results.list)");
    }
    v
}

/// What plot.add makes.
#[derive(Deserialize, JsonSchema, Clone, Copy, PartialEq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum PlotType {
    /// Fields on line probes, derived surfaces and boundaries against distance or X, Y, Z.
    Xy,
    /// Reports through the run.
    Monitor,
    /// How a field's values spread over cells or faces, in bins.
    Histogram,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlotAdd {
    /// xy, monitor or histogram.
    #[serde(rename = "type")]
    pub kind: PlotType,
    /// Its name ("XY plot" or "Monitor plot" when left out; made unique).
    pub name: Option<String>,
    /// xy: line probes, derived surfaces and boundaries (Inlet or <region>/<boundary>), by name.
    #[serde(default)]
    pub parts: Vec<String>,
    /// xy: the horizontal axis: distance (along a line probe; X on surfaces), x, y or z.
    #[serde(default)]
    pub x: fluidcraft::case::XyAxis,
    /// xy: the fields, each a name ("Pressure") or {"name": "Velocity", "component": "x"}; the
    /// speed when left out.
    #[serde(default)]
    pub fields: Vec<Value>,
    /// xy: saved time steps of the run, a series each; none: the flow as it is.
    #[serde(default)]
    pub steps: Vec<u64>,
    /// monitor: the reports it plots.
    #[serde(default)]
    pub reports: Vec<String>,
    /// histogram: the field, a name or {"name": "Wall y+"}; the pressure when left out. Its
    /// `parts` are regions and cell-selecting derived parts (cells), or boundaries, mesh
    /// surfaces and derived surfaces (faces); every region's cells when left out.
    pub field: Option<Value>,
    /// histogram: how many bins (20 when left out).
    pub bins: Option<usize>,
    /// histogram: the lowest value binned (with `max`; the values' own range when left out).
    pub min: Option<f64>,
    /// histogram: the highest value binned.
    pub max: Option<f64>,
    /// histogram: what each bin holds: count (default), volume, area or mass_flow.
    pub weighting: Option<fluidcraft::reports::HistogramWeighting>,
    /// histogram: each bin holds its own weight and that of the bins before it.
    #[serde(default)]
    pub cumulative: bool,
    /// histogram: the stored run it reads (its number in results.list).
    pub run: Option<u32>,
    /// histogram: a saved step of that run (its latest fields when left out).
    pub step: Option<u64>,
}

fn plot_add(s: &mut Session, p: PlotAdd) -> Result<Output, ApiError> {
    use fluidcraft::case::Monitor;
    let monitor = match p.kind {
        PlotType::Xy => {
            let mut fields = p.fields.iter().map(crate::xyplot::field_of).collect::<Result<Vec<_>, _>>().map_err(bad)?;
            if fields.is_empty() {
                fields.push(fluidcraft_case::scene::FieldRef::new("Velocity"));
            }
            let mut m = Monitor::xy(p.name.as_deref().unwrap_or("XY plot"), &[], p.x, fields);
            if let Some(xy) = m.xy.as_mut() {
                (xy.parts, xy.steps) = (p.parts, p.steps);
            }
            m
        }
        PlotType::Monitor => {
            let x_axis = fluidcraft::case::XAxis::of_run(s.case.solver.method.run_kind());
            Monitor { x_axis, reports: p.reports, ..Monitor::of(p.name.as_deref().unwrap_or("Monitor plot"), &[]) }
        }
        PlotType::Histogram => {
            let field = match &p.field {
                Some(v) => crate::xyplot::field_of(v).map_err(bad)?,
                None => fluidcraft_case::scene::FieldRef::new("Pressure"),
            };
            let range = match (p.min, p.max) {
                (Some(min), Some(max)) if min < max => fluidcraft::reports::HistogramRange::Fixed { min, max },
                (None, None) => fluidcraft::reports::HistogramRange::Auto,
                _ => return Err(bad("give min and max together, min below max, or neither")),
            };
            let bins = p.bins.unwrap_or(20);
            if !(1..=10_000).contains(&bins) {
                return Err(bad("bins is between 1 and 10000"));
            }
            let h = fluidcraft::reports::Histogram {
                field,
                parts: p.parts,
                bins,
                range,
                weighting: p.weighting.unwrap_or_default(),
                cumulative: p.cumulative,
                run: p.run,
                step: p.step,
            };
            Monitor::histogram(p.name.as_deref().unwrap_or("Histogram"), h)
        }
    };
    let t = s.apply(Edit::AddMonitor { monitor }).map_err(bad)?;
    Ok(json!({"touched": t, "issues": issues(s), "next": "plot.data gives its points, plot.render a picture"}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlotData {
    /// The plot, by name.
    pub name: String,
    /// From a stored run (its number in results.list) instead of the session's run.
    pub run: Option<u32>,
    /// At most this many points per series, evenly thinned (default 2000).
    pub max_points: Option<usize>,
}

fn plot_data(s: &mut Session, p: PlotData) -> Result<Output, ApiError> {
    // an XY plot's points with what it could not draw and the steps it read, or a plot's curves
    // a histogram's bins, with the plot's steps
    if let Some(m) = s.case.monitors.by_name(&p.name).filter(|m| m.histogram.is_some()).cloned() {
        let h = fluidcraft::reports::Histogram { run: p.run.or(m.histogram.as_ref().and_then(|h| h.run)), ..m.histogram.clone().unwrap() };
        let set = crate::histogram::source(s, &h).map_err(state)?;
        let (plot, bins, notes) = crate::histogram::plot(&s.case, &m, &set).map_err(bad)?;
        let finite = |v: &f64| v.is_finite().then_some(*v);
        let mut out = json!({
            "name": p.name, "title": plot.title, "x_axis": plot.x_label, "y_axis": plot.y_label,
            "bins": {
                "edges": bins.edges.iter().map(finite).collect::<Vec<_>>(),
                "weights": bins.weights.iter().map(finite).collect::<Vec<_>>(),
                "weight": h.weighting, "unit": h.weighting.unit(), "cumulative": h.cumulative,
                "values": bins.values, "not_numbers": bins.skipped, "outside_range": bins.outside,
            },
            "step": set.step, "time_s": set.time,
        });
        if !notes.is_empty() {
            out["notes"] = json!(notes);
        }
        return Ok(out.into());
    }
    let (plot, xy) = match s.case.monitors.by_name(&p.name).and_then(|m| Some((m, m.xy.as_ref()?))) {
        Some((m, xy)) => {
            let sets = crate::xyplot::sources(s, xy, p.run).map_err(state)?;
            let (plot, notes) = crate::xyplot::plot(&s.case, m, &sets).map_err(bad)?;
            (plot, Some((notes, sets)))
        }
        None => (crate::plots::plot_of(s, &p.name, p.run).map_err(bad)?, None),
    };
    let max = p.max_points.unwrap_or(2000).max(2);
    let finite = |v: &f64| v.is_finite().then_some(*v);
    let series: Vec<Value> = plot
        .series
        .iter()
        .map(|x| {
            let n = x.x.len().min(x.y.len());
            let every = n.div_ceil(max).max(1);
            // and the last point, when thinning skipped it (an empty series has none)
            let pick: Vec<usize> = (0..n).step_by(every).chain(n.checked_sub(1).filter(|last| last % every != 0)).collect();
            json!({"name": x.name, "unit": x.unit, "points": n, "x": pick.iter().map(|&i| finite(&x.x[i])).collect::<Vec<_>>(), "y": pick.iter().map(|&i| finite(&x.y[i])).collect::<Vec<_>>()})
        })
        .collect();
    let mut out = json!({"name": p.name, "title": plot.title, "x_axis": plot.x_label, "series": series});
    if let Some((notes, sets)) = xy {
        if !notes.is_empty() {
            out["notes"] = json!(notes);
        }
        out["steps"] = json!(sets.iter().map(|f| json!({"step": f.step, "time_s": f.time})).collect::<Vec<_>>());
    } else {
        // the run the curves come from: a stored one, or the session's
        let stored = p.run.or_else(|| s.reads_stored_run().then(|| s.newest_run().map(|r| r.0)).flatten());
        out["from_run"] = match stored {
            Some(n) => json!({"run": n, "stored": true}),
            None if s.run.is_some() => from_run(s, None),
            None => Value::Null,
        };
    }
    Ok(out.into())
}

fn plot_render(s: &mut Session, p: PlotRender) -> Result<Output, ApiError> {
    let (w, h) = plot_size(p.width, p.height)?;
    let plot = crate::plots::plot_of(s, &p.name, p.run).map_err(bad)?;
    let bytes = fluidcraft_report::plot::png(&plot, w, h);
    let mut json = plot_json(&plot);
    json["width"] = json!(w);
    json["height"] = json!(h);
    Ok(Output { json, images: vec![Png { width: w as usize, height: h as usize, bytes }] })
}

fn plot_export(s: &mut Session, p: PlotExport) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let ext = path.extension().and_then(|e| e.to_str()).map(|e| e.to_ascii_lowercase());
    let format = match (p.format, ext.as_deref()) {
        (Some(f), _) => f,
        (None, Some("csv" | "txt")) => PlotFormat::Csv,
        (None, Some("png")) => PlotFormat::Png,
        (None, Some("svg")) => PlotFormat::Svg,
        _ => return Err(bad("give format (csv, png or svg), or a path ending in .csv, .png or .svg")),
    };
    let (w, h) = plot_size(p.width, p.height)?;
    let plot = crate::plots::plot_of(s, &p.name, p.run).map_err(bad)?;
    let bytes = match format {
        PlotFormat::Csv => fluidcraft_report::plot::data_text(&plot, ',').into_bytes(),
        PlotFormat::Png => fluidcraft_report::plot::png(&plot, w, h),
        PlotFormat::Svg => fluidcraft_report::plot::svg_document(&plot, w, h).into_bytes(),
    };
    std::fs::write(&path, bytes).map_err(|e| io(format!("{}: {e}", path.display())))?;
    let mut json = plot_json(&plot);
    json["wrote"] = json!(path);
    json["format"] = json!(format);
    match format {
        PlotFormat::Csv => json["rows"] = json!(fluidcraft_report::plot::data(&plot).1.len()),
        _ => {
            json["width"] = json!(w);
            json["height"] = json!(h);
        }
    }
    Ok(json.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PathRun {
    /// File path. Relative paths are taken relative to the open case file's folder, or the
    /// server's working folder when no case file is open; absolute paths are safest.
    pub path: PathBuf,
    /// A stored run to read (its number in results.list). By default the session's run, or, in a
    /// case opened again that has not run since, its newest stored run.
    pub run: Option<u32>,
}

fn report_export(s: &mut Session, p: PathRun) -> Result<Output, ApiError> {
    s.await_reports();
    let path = resolve(s, &p.path);
    let stored = s.stored_run(p.run).map_err(state)?;
    let table = match &stored {
        Some(st) => crate::report_table::stored_rows(s, st),
        None => crate::report_table::table(s),
    };
    std::fs::write(&path, crate::report_table::text(&table, ',')).map_err(|e| io(format!("{}: {e}", path.display())))?;
    Ok(json!({"wrote": path, "reports": table.len(), "from_run": from_run(s, stored.as_ref())}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct History {
    /// At most this many samples, evenly thinned (default 200).
    pub max_points: Option<usize>,
    /// A stored run to read (its number in results.list). By default the session's run, or, in a
    /// case opened again that has not run since, its newest stored run.
    pub run: Option<u32>,
}

/// A column heading with its unit, "Drag force [N]" ("[-]" for a number without one).
pub fn column_heading(name: &str, unit: &str) -> String {
    format!("{name} [{}]", if unit.is_empty() { "-" } else { unit })
}

/// The history of every report through `samples` (a run's, with its reference values `ctx`),
/// every `every`th sample and the last. A report split by surface has a column for each surface
/// after its own. `case` is the session's as the run is read ([`fluidcraft::case::Case::as_run`]).
fn history_rows(
    case: &fluidcraft::case::Case,
    samples: &[fluidcraft::tunnel::Sample],
    ctx: Option<&fluidcraft::case::ReportContext>,
    every: usize,
) -> (Vec<String>, Vec<Vec<f64>>) {
    let mut cols: Vec<String> = vec!["step".into(), column_heading("time", "s"), column_heading("Fx", "N"), column_heading("Fy", "N"), column_heading("Fz", "N")];
    let reports = case.reports_with_parameters();
    // each report in its display unit
    let shown: Vec<_> = reports.iter().map(|r| fluidcraft::case::shown_as(&reports, r)).collect();
    cols.extend(reports.iter().zip(&shown).map(|(r, s)| column_heading(&r.name, &s.unit)));
    let n = samples.len();
    let series = ctx.map(|c| fluidcraft::reports::Series::new(&reports, samples, c));
    let rows = samples
        .iter()
        .enumerate()
        .filter(|(i, _)| i % every == 0 || *i + 1 == n)
        .map(|(i, x)| {
            let mut row = vec![x.step as f64, x.time, x.force[0], x.force[1], x.force[2]];
            if let Some(series) = &series {
                row.extend(shown.iter().enumerate().map(|(k, s)| s.of(series.at(k)[i])));
            }
            row
        })
        .collect();
    (cols, rows)
}

fn report_history(s: &mut Session, p: History) -> Result<Output, ApiError> {
    s.await_reports();
    let n = p.max_points.unwrap_or(200).max(2);
    if let Some(st) = s.stored_run(p.run).map_err(state)? {
        let ctx = crate::report_table::context_for(&s.case.reports, st.ctx, s.report_context());
        let (cols, rows) = history_rows(&s.case.as_run(&st.case), &st.samples, ctx.as_ref(), st.samples.len().div_ceil(n).max(1));
        return Ok(json!({"columns": cols, "rows": rows, "total_samples": st.samples.len(), "from_run": from_run(s, Some(&st))}).into());
    }
    let r = s.run.as_ref().ok_or_else(|| state("nothing has been run: call run.start, or give run to read a stored run (results.list)"))?;
    let mut out = r.progress(|p| {
        let (cols, rows) = history_rows(&s.case_of_run(), &p.samples, p.ctx.as_ref(), p.samples.len().div_ceil(n).max(1));
        json!({"columns": cols, "rows": rows, "total_samples": p.samples.len()})
    });
    out["from_run"] = from_run(s, None);
    Ok(out.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Render {
    /// A field scene to draw, by name: its displayers (sections, surfaces, isosurfaces,
    /// streamlines, arrows, thresholds) from the run's fields. A velocity-plane scene
    /// ("Velocity, Z section") is drawn as its section coloured by velocity magnitude, through the
    /// middle of the domain or of the parts, for any solver. Without it, `plane` is drawn.
    pub scene: Option<String>,
    /// The velocity magnitude on a plane through the middle of the tunnel, or of the parts where that
    /// passes beside them (lattice runs), when no scene is given.
    pub plane: Option<Plane>,
    /// Pixels per grid cell (1 to 16) of a plane; chosen to give about 1200 pixels across when absent.
    pub scale: Option<usize>,
    /// A field scene's picture size in pixels, 64 to 4096 (1280 × 720 when absent).
    pub width: Option<u32>,
    pub height: Option<u32>,
    /// A field scene's text scale: the picture's text, lines and colour bars are this many times
    /// their usual size (2 for a 4K picture to look like one of 1920 × 1080); 1 when absent.
    pub text_scale: Option<f32>,
    /// A field scene's picture with a see-through background (PNG with transparency), to lay over
    /// another picture.
    pub transparent: Option<bool>,
    /// Draw a field scene from the named view (view.add) instead of its own view.
    pub view: Option<String>,
    /// Draw the fields saved with this run (its number in results.list) instead of this session's run.
    pub run: Option<u32>,
    /// The time step of those saved fields (results.fields lists them); the last saved when absent.
    pub step: Option<u64>,
    /// Highlight these in a field scene in the pick colour (pink, see-through, outlined), as
    /// Studio shows what is selected in its tree: boundaries, parts, regions, derived parts or
    /// physics zones by name, or surfaces as the setup names them ("Hull/deck", "Hull/*", "domain/x-").
    pub highlight: Option<Vec<String>>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlenderParams {
    /// The field scene, by name (a velocity-plane scene is drawn as its section).
    pub scene: String,
    /// The run whose saved fields to draw (its number in results.list); the newest run with saved fields when absent.
    pub run: Option<u32>,
    /// "all" (every saved time step: a video, the default) or "last" (a still picture).
    pub steps: Option<String>,
    /// Use every n-th saved step (1 = all).
    pub every: Option<usize>,
    /// Picture size in pixels (1920 × 1080 when absent).
    pub width: Option<u32>,
    pub height: Option<u32>,
    /// Frames per second of the video (24 when absent).
    pub fps: Option<u32>,
    /// "auto" (ocean when there is a free surface, else studio), "studio" or "ocean".
    pub look: Option<String>,
    /// "preview" (fast), "good" (Cycles 64 samples, the default) or "final" (Cycles 256 samples).
    pub quality: Option<String>,
    /// The folder to write; `<run folder>/blender/<scene>` when absent.
    pub folder: Option<PathBuf>,
    /// Render with Blender after writing the scene (true when absent). False writes the folder
    /// and the Blender script only, to render later or on another machine.
    pub render: Option<bool>,
}

fn scene_blender(s: &mut Session, p: BlenderParams) -> Result<Output, ApiError> {
    use crate::blender::{Request, Steps};
    use fluidcraft_post::blender::{Look, Quality};
    let steps = match p.steps.as_deref().unwrap_or("all") {
        "all" => Steps::Every(p.every.unwrap_or(1).max(1)),
        "last" => Steps::Last,
        o => return Err(bad(format!("steps is \"all\" or \"last\", not \"{o}\""))),
    };
    let look = Look::parse(p.look.as_deref().unwrap_or("auto")).ok_or_else(|| bad("look is auto, studio or ocean"))?;
    let quality = Quality::parse(p.quality.as_deref().unwrap_or("good")).ok_or_else(|| bad("quality is preview, good or final"))?;
    let req = Request {
        scene: p.scene.clone(),
        run: p.run,
        steps,
        width: p.width.unwrap_or(1920).clamp(64, 7680),
        height: p.height.unwrap_or(1080).clamp(64, 4320),
        fps: p.fps.unwrap_or(24),
        look,
        quality,
        camera: None,
        folder: p.folder.as_ref().map(|f| resolve(s, f)),
    };
    let w = crate::blender::export(s, &req, &mut |_, _| {}).map_err(state)?;
    let mut j = json!({
        "folder": w.dir, "frames": w.frames, "look": format!("{:?}", w.look).to_lowercase(), "script": w.script,
        "groups": w.groups.iter().map(|(n, r)| json!({"name": n, "role": r.key()})).collect::<Vec<_>>(),
    });
    if !p.render.unwrap_or(true) {
        j["next"] = json!(format!("render later: blender -b -P \"{}\" -- \"{}\" render", w.script.display(), w.dir.display()));
        return Ok(j.into());
    }
    let Some(blender) = crate::blender::find_blender() else {
        j["note"] = json!("Blender was not found (install it from blender.org, or set FLUIDCRAFT_BLENDER to blender.exe); the scene is written and can be rendered later");
        return Ok(j.into());
    };
    let cancel = std::sync::atomic::AtomicBool::new(false);
    let r = crate::blender::render(&blender, &w.dir, &cancel, &mut |_| {}).map_err(state)?;
    j["blender"] = json!(blender);
    j["blend_file"] = json!(r.blend);
    j["video"] = json!(r.video);
    j["picture"] = json!(r.picture);
    Ok(j.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Probe {
    /// The derived part, by name (object.get kind derived_part; derived_part.add makes one).
    pub part: String,
    /// The field: a solver field ("Velocity", "Pressure"), a derived field ("Vorticity",
    /// "Q-criterion", "Pressure coefficient") or a field function.
    pub field: String,
    /// Which part of a vector or tensor: magnitude (the default), x, y, z, xx, xy, ..., trace.
    pub component: Option<fluidcraft_case::scene::Component>,
    /// Read the fields saved with this run (its number in results.list) instead of this session's run.
    pub run: Option<u32>,
    /// The time step of those saved fields; the last saved when absent.
    pub step: Option<u64>,
}

fn part_probe(s: &mut Session, p: Probe) -> Result<Output, ApiError> {
    let set = match p.run {
        Some(run) => s.load_fields(run, p.step).map_err(state)?,
        None if p.step.is_some() => return Err(bad("step needs run: the number of the run whose saved fields to read (results.list)")),
        None => s.fields().map_err(state)?,
    };
    let field = fluidcraft_case::scene::FieldRef { name: p.field.clone(), component: p.component.unwrap_or_default() };
    Ok(crate::scenes::probe(&s.case, &set, &p.part, &field).map_err(bad)?.into())
}

fn scene_render(s: &mut Session, p: Render) -> Result<Output, ApiError> {
    if let Some(name) = p.scene.clone() {
        return field_scene_render(s, &name, &p);
    }
    let plane = p.plane.ok_or_else(|| bad("give scene (the name of a field scene) or plane (xy, xz or yz)"))?;
    let r = s.run.as_ref().ok_or_else(|| state("no flow field: call run.start first"))?;
    if r.progress(|p| p.state == RunState::Failed) {
        return Err(state("the run failed; there is no flow field"));
    }
    let im = r.slice(plane, p.scale.unwrap_or(0)).map_err(state)?;
    let png = Png::encode(&im);
    let umax = r.spec.opts.picture_top();
    Ok(Output {
        json: json!({"plane": plane, "width": png.width, "height": png.height, "colour_scale": {"quantity": "velocity magnitude", "unit": "m/s", "min": 0.0, "max": umax, "map": "viridis: dark purple = 0, yellow = max; dark grey = solid"}}),
        images: vec![png],
    })
}

#[derive(Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum StatePick {
    /// The state's number in the run's history, 1 for the first saved moment.
    Number(usize),
    /// first, last, next or previous (from the state shown now).
    Word(String),
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ShowState {
    /// The field scene the user is looking at, by name; all open field scenes follow the same state. Optional.
    pub scene: Option<String>,
    /// Which moment: its number (1 is the first saved state of the run), or first, last, next, previous.
    pub state: Option<StatePick>,
    /// Or the time step of the moment.
    pub step: Option<u64>,
    /// The run (its number in results.list); the run of the state shown now, else the case's newest.
    pub run: Option<u32>,
    /// A folder other than the case's output folder (as for results.states).
    pub folder: Option<PathBuf>,
}

/// The saved states of the output folder (or `folder`), saying plainly when nothing has been run.
fn history_listing(s: &Session, folder: Option<&Path>) -> Result<crate::states::Listing, ApiError> {
    if folder.is_none() && !s.output_dir().is_dir() {
        return Err(state(format!("there are no saved states: nothing has been run yet (the output folder {} does not exist); run the case first", s.output_dir().display())));
    }
    listing(s, folder)
}

fn scene_show_state(s: &mut Session, p: ShowState) -> Result<Output, ApiError> {
    if let Some(name) = &p.scene {
        // a field scene or a velocity plane: the scenes that have a solution to follow
        let ok = s.case.scenes.by_name(name).is_some_and(|sc| !matches!(sc.kind, fluidcraft::case::SceneKind::Geometry | fluidcraft::case::SceneKind::Mesh { .. }));
        if !ok {
            crate::scenes::field_scene(&s.case, name).map_err(bad)?;
        }
    }
    let shown = s.opened.clone();
    let folder = p.folder.clone().or_else(|| shown.as_ref().map(|o| o.folder.clone()).filter(|_| p.run.is_none()));
    let l = history_listing(s, folder.as_deref())?;
    let run = p.run.or_else(|| shown.as_ref().and_then(|o| o.state.run));
    let h = crate::animation::history(&l, run);
    if h.is_empty() {
        return Err(state("there are no saved states to show: run the case first (runs save fields as Solver > Save fields says and when they end), or see results.states"));
    }
    let here = shown.as_ref().and_then(|o| h.iter().position(|x| x.step == o.state.step && x.time == o.state.time));
    let index = match (&p.state, p.step) {
        (Some(_), Some(_)) => return Err(bad("give state or step, not both")),
        (_, Some(n)) => h.iter().position(|x| x.step == Some(n)).ok_or_else(|| {
            let steps: Vec<String> = h.iter().filter_map(|x| x.step).map(|n| n.to_string()).collect();
            bad(format!("no saved state at step {n}; the saved steps are {}", steps.join(", ")))
        })?,
        (Some(StatePick::Number(n)), None) => {
            if *n == 0 || *n > h.len() {
                return Err(bad(format!("there is no state {n}: the run has {} saved states, numbered 1 to {}", h.len(), h.len())));
            }
            n - 1
        }
        (Some(StatePick::Word(w)), None) => match w.to_lowercase().as_str() {
            "first" => 0,
            "last" => h.len() - 1,
            "next" => here.map_or(0, |i| (i + 1).min(h.len() - 1)),
            "previous" | "prev" => here.map_or(h.len() - 1, |i| i.saturating_sub(1)),
            other => return Err(bad(format!("state \"{other}\": give a number, or first, last, next or previous"))),
        },
        (None, None) => h.len() - 1,
    };
    let st = h[index].clone();
    let set = crate::states::load(&st, Some(&s.case), &|m| eprintln!("fluidcraft: {m}")).map_err(io)?;
    let mut r = json!({"state": index + 1, "of": h.len(), "shown": state_json(&st), "step": set.step, "time_s": set.time, "read_only": true});
    if let Some(n) = &p.scene {
        r["scene"] = json!(n);
    }
    if let Some(w) = crate::states::reference_warning(&st, Some(&s.case)) {
        r["reference_note"] = json!(w);
    }
    r["next"] = json!("scene.render now draws this moment; scene.show_state with next or previous steps through the run; results.close goes back to the run's own fields");
    s.opened = Some(crate::session::OpenedState { state: st, folder: l.folder, fields: std::sync::Arc::new(set) });
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Animate {
    /// The field scene to draw, by name (a velocity-plane scene is drawn as its section).
    pub scene: String,
    /// The run (its number in results.list); the case's newest by default.
    pub run: Option<u32>,
    /// First time step to draw (the first saved state when absent).
    pub from: Option<u64>,
    /// Last time step to draw (the last saved state when absent).
    pub to: Option<u64>,
    /// Draw every this many saved states (default 1: all).
    pub every: Option<usize>,
    /// Frames per second of the video, default 10.
    pub fps: Option<u32>,
    /// Picture size in pixels, 64 to 4096 (1280 x 720 when absent); made even for the video.
    pub width: Option<u32>,
    pub height: Option<u32>,
    /// The folder the pictures and the video are written to (made when missing).
    pub path: PathBuf,
    /// Make the MP4 when ffmpeg is found (default true); false writes the pictures only.
    pub mp4: Option<bool>,
    /// A folder other than the case's output folder (as for results.states).
    pub folder: Option<PathBuf>,
}

fn scene_animate(s: &mut Session, p: Animate) -> Result<Output, ApiError> {
    if p.fps == Some(0) || p.every == Some(0) {
        return Err(bad("fps and every must be 1 or more"));
    }
    if let (Some(a), Some(b)) = (p.from, p.to) {
        if a > b {
            return Err(bad(format!("from ({a}) is after to ({b})")));
        }
    }
    let l = history_listing(s, p.folder.as_deref())?;
    let mut r = crate::animation::Request::new(&p.scene, resolve(s, &p.path));
    (r.run, r.from, r.to) = (p.run, p.from, p.to);
    r.every = p.every.unwrap_or(1);
    r.fps = p.fps.unwrap_or(10);
    (r.width, r.height) = (p.width.unwrap_or(1280), p.height.unwrap_or(720));
    r.mp4 = p.mp4.unwrap_or(true);
    let cancel = std::sync::atomic::AtomicBool::new(false);
    let w = crate::animation::export(&s.case, &l, &r, &mut |_, _| {}, &cancel).map_err(state)?;
    let frames: Vec<Value> = w.frames.iter().map(|(f, step, t)| json!({"file": f, "step": step, "time_s": t})).collect();
    let mut j = json!({"scene": p.scene, "folder": w.dir, "frames": frames, "frame_count": w.frames.len(), "fps": r.fps, "width": r.width.clamp(64, 4096) & !1, "height": r.height.clamp(64, 4096) & !1, "mp4": w.mp4});
    if !w.notes.is_empty() {
        j["notes"] = json!(w.notes);
    }
    Ok(j.into())
}

/// A field scene as scene.render and scene.pick draw it.
struct Drawn {
    /// The scene (a velocity-plane scene as the section it stands for).
    scene: fluidcraft_case::scene::FieldScene,
    set: std::sync::Arc<fluidcraft_post::FieldSet>,
    d: fluidcraft_post::Drawing,
    /// Drawn from the solver's mesh, before a run.
    before_run: bool,
}

/// Field scene `name` drawn from the session's run's fields or those saved with `run` at `step`;
/// before any run, from the solver's mesh and its quality.
fn scene_drawing(s: &mut Session, name: &str, run: Option<u32>, step: Option<u64>, view: Option<&str>) -> Result<Drawn, ApiError> {
    let plane = s
        .case
        .scenes
        .by_name(name)
        .map(|sc| sc.kind.clone())
        .filter(|k| matches!(k, fluidcraft::case::SceneKind::VelocityHorizontal | fluidcraft::case::SceneKind::VelocityVertical));
    let scene = match &plane {
        Some(_) => None,
        None => Some(crate::scenes::field_scene(&s.case, name).map_err(bad)?.clone()),
    };
    let mut before_run = false;
    let set = match run {
        Some(run) => s.load_fields(run, step).map_err(state)?,
        None if step.is_some() => return Err(bad("step needs run: the number of the run whose saved fields to draw (results.list)")),
        None => match s.fields() {
            Ok(f) => f,
            // before any run a field scene shows the solver's mesh, with its quality as fields
            Err(e) if s.run.is_none() && plane.is_none() => {
                before_run = true;
                std::sync::Arc::new(crate::fields::mesh_set(&s.case, s.case_path.as_deref(), s.part_box(), true).map_err(|m| state(format!("{e}; before a run a scene shows the solver's mesh, but {m}")))?)
            }
            Err(e) => return Err(state(e)),
        },
    };
    let scene = match (scene, plane) {
        (Some(mut f), _) => {
            if let Some(v) = view {
                f.view = s.case.views.by_name(v).map(|n| n.camera).ok_or_else(|| {
                    let names: Vec<&str> = s.case.views.iter().map(|v| v.name.as_str()).collect();
                    bad(format!("there is no named view \"{v}\"; {}", if names.is_empty() { "save one with view.add".to_string() } else { format!("the views are {}", names.join(", ")) }))
                })?;
            }
            f
        }
        (None, Some(k)) => crate::scenes::velocity_plane(&k, &set, s.case.fluid_inside(), s.part_box()).ok_or_else(|| state("the fields have no extent to place the plane in"))?,
        (None, None) => unreachable!("a field scene or a velocity plane"),
    };
    let functions = crate::scenes::functions(&s.case);
    let geometry = crate::scenes::part_geometry(&s.case);
    let parts = crate::scenes::derived_parts(&s.case);
    let meshes = crate::scenes::part_meshes(&s.case);
    let symmetry = if scene.mirror_at_symmetry { crate::scenes::symmetry_mirrors(&s.case, &set) } else { vec![] };
    s.await_reports();
    let live = crate::scenes::live_values(s, &set, run);
    let d = crate::scenes::drawing_with(&scene, &set, &functions, &geometry, &parts, &meshes, &symmetry, Some(live));
    Ok(Drawn { scene, set, d, before_run })
}

/// A picture's size as scene.render and scene.pick take it: 1280 × 720 unless given, 64 to 4096.
fn picture_size(width: Option<u32>, height: Option<u32>) -> (u32, u32) {
    (width.unwrap_or(1280).clamp(64, 4096), height.unwrap_or(720).clamp(64, 4096))
}

fn field_scene_render(s: &mut Session, name: &str, p: &Render) -> Result<Output, ApiError> {
    // a velocity-plane scene is drawn as the section it stands for
    let Drawn { scene, set, mut d, before_run } = scene_drawing(s, name, p.run, p.step, p.view.as_deref())?;
    let lit = match p.highlight.as_deref().filter(|n| !n.is_empty()) {
        Some(names) => Some(fluidcraft_post::highlight::add(&mut d, &crate::scenes::highlight_of(&s.case, names).map_err(bad)?)),
        None => None,
    };
    let (w, h) = picture_size(p.width, p.height);
    let text_scale = p.text_scale.unwrap_or(1.0);
    let transparent = p.transparent.unwrap_or(false);
    let im = crate::scenes::picture_with(name, &scene, &set, &d, w, h, text_scale, transparent);
    let png = Png { width: im.width as usize, height: im.height as usize, bytes: im.to_png() };
    let mut json = crate::scenes::drawing_json(&d);
    json["scene"] = json!(name);
    json["step"] = json!(set.step);
    json["time_s"] = json!(set.time);
    if before_run {
        json["before_run"] = json!(format!("drawn from the mesh \"{}\" before a run: its fields are Cell volume, Cell size, Non-orthogonality, Skewness, Volume change and Aspect ratio", s.case.solver.mesh));
    }
    match lit {
        Some(true) => json["highlight"] = json!("drawn in the pick colour (pink): tinted see-through, outlined where it ends"),
        Some(false) => json["highlight"] = json!("nothing it names is drawn in this scene: it highlights surfaces a displayer draws (of parts and derived parts), not sections or isosurfaces"),
        None => {}
    }
    json["width"] = json!(png.width);
    json["height"] = json!(png.height);
    Ok(Output { json, images: vec![png] })
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScenePick {
    /// The field scene, by name (a velocity-plane scene: the section it stands for).
    pub scene: String,
    /// The pixel to probe in the picture scene.render gives with the same width and height: its
    /// column from the left (0 to width − 1) and its row from the top (0 to height − 1).
    pub x_px: u32,
    pub y_px: u32,
    /// The picture's size in pixels, 64 to 4096 (1280 × 720 when absent), as given to scene.render.
    pub width: Option<u32>,
    pub height: Option<u32>,
    /// Read the fields saved with this run (its number in results.list) instead of this session's run.
    pub run: Option<u32>,
    /// The time step of those saved fields; the last saved when absent.
    pub step: Option<u64>,
}

fn scene_pick(s: &mut Session, p: ScenePick) -> Result<Output, ApiError> {
    let Drawn { scene, set, d, .. } = scene_drawing(s, &p.scene, p.run, p.step, None)?;
    let (w, h) = picture_size(p.width, p.height);
    if p.x_px >= w || p.y_px >= h {
        return Err(bad(format!("pixel ({}, {}) is outside the {w} × {h} picture: x_px runs from 0 to {}, y_px from 0 to {}", p.x_px, p.y_px, w - 1, h - 1)));
    }
    Ok(crate::scenes::pick(&p.scene, &scene, &set, &d, w, h, [p.x_px, p.y_px]).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SceneAddDisplayer {
    /// The field scene, by name.
    pub scene: String,
    /// What it shows, all in one displayer: boundaries, parts, derived parts or physics zones by
    /// name or by tree path ("regions/Fluid/Hull", "geometry/Hull", "geometry/parts/Wing",
    /// "derived_parts/Plane 1", "regions/Fluid/zones/Fan"), or surfaces as the setup names them ("Hull/deck", "Hull/*", "domain/x-").
    pub parts: Vec<String>,
    /// How it is coloured: one colour or a field through a colour scale, as a displayer's `color`
    /// in scene.add. Default: like the scene's first displayer.
    #[serde(default)]
    pub color_by: Option<fluidcraft_case::scene::ColorBy>,
    /// Its name; default: the names of what it shows. Made apart from the scene's other
    /// displayers ("Hull 2" when there is a "Hull").
    #[serde(default)]
    pub name: Option<String>,
}

fn scene_add_displayer(s: &mut Session, p: SceneAddDisplayer) -> Result<Output, ApiError> {
    let f = crate::scenes::field_scene(&s.case, &p.scene).map_err(bad)?;
    let d = crate::scenes::displayer_showing(&s.case, Some(f), &p.parts, p.color_by, p.name).map_err(bad)?;
    let Some(fluidcraft::case::SceneKind::Field(f)) = s.case.scenes.find(&p.scene).and_then(|i| s.case.scenes.get_mut(i)).map(|x| &mut x.kind) else {
        return Err(bad(format!("no field scene \"{}\"", p.scene)));
    };
    let at = f.add_displayer(d);
    let d = &f.displayers[at];
    Ok(json!({"scene": p.scene, "displayer": d.name, "index": at, "surfaces": d.surface_names(), "color_by": d.color, "node": format!("scenes/{}", p.scene)}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum EnsightSteps {
    /// `"all"` (every saved state of the run) or `"latest"`.
    Word(String),
    /// These time steps (they must be saved states of the run).
    List(Vec<u64>),
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportEnsight {
    /// The case file to write (`.case` is added or replaces the extension); the geometry and variable files go beside it.
    pub path: PathBuf,
    /// Number of a stored run (results.list): write its saved states. Without it: the live run's fields now.
    pub run: Option<u32>,
    /// With `run`: `"all"` (default), `"latest"` or a list of time steps.
    pub steps: Option<EnsightSteps>,
    /// Only these fields, by name (all by default).
    pub fields: Option<Vec<String>>,
}

fn export_ensight(s: &mut Session, p: ExportEnsight) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let sets: Vec<std::sync::Arc<fluidcraft_post::FieldSet>> = match p.run {
        None if p.steps.is_some() => return Err(bad("steps needs run: the number of the stored run whose saved states to write (results.list)")),
        None => vec![s.fields().map_err(state)?],
        Some(run) => {
            let dir = crate::fields::run_folder(&s.output_dir(), run).map_err(state)?;
            let m = fluidcraft_case::results::read_manifest(&dir).map_err(|e| state(format!("run {run}: {e}")))?;
            let mut steps: Vec<u64> = match &p.steps {
                None => m.post.iter().map(|h| h.step).collect(),
                Some(EnsightSteps::Word(w)) if w == "all" => m.post.iter().map(|h| h.step).collect(),
                Some(EnsightSteps::Word(w)) if w == "latest" => m.post_file(None).map(|h| h.step).into_iter().collect(),
                Some(EnsightSteps::Word(w)) => return Err(bad(format!("steps is \"all\", \"latest\" or a list of time steps, not \"{w}\""))),
                Some(EnsightSteps::List(l)) => l.clone(),
            };
            steps.sort_unstable();
            steps.dedup();
            if steps.is_empty() {
                return Err(state(format!("run {run} saved no fields: a run saves them at its end and as run.save_fields says")));
            }
            steps.into_iter().map(|st| s.load_fields(run, Some(st)).map_err(state)).collect::<Result<_, _>>()?
        }
    };
    let refs: Vec<&fluidcraft_post::FieldSet> = sets.iter().map(|a| &**a).collect();
    let w = crate::ensight::write(&refs, &path, p.fields.as_deref()).map_err(io)?;
    Ok(Output::from(serde_json::to_value(&w).map_err(|e| io(e.to_string()))?))
}

/// The history of every report through `samples` as CSV, a row per sample.
fn forces_csv(case: &fluidcraft::case::Case, samples: &[fluidcraft::tunnel::Sample], ctx: Option<&fluidcraft::case::ReportContext>) -> String {
    let (cols, rows) = history_rows(case, samples, ctx, 1);
    let mut csv = cols.iter().map(|c| c.replace(',', " ")).collect::<Vec<_>>().join(",") + "\n";
    for row in rows {
        csv += &row.iter().enumerate().map(|(i, v)| if i == 0 { format!("{v}") } else { format!("{v:.6e}") }).collect::<Vec<_>>().join(",");
        csv.push('\n');
    }
    csv
}

fn export_forces(s: &mut Session, p: PathRun) -> Result<Output, ApiError> {
    s.await_reports();
    let path = resolve(s, &p.path);
    let stored = s.stored_run(p.run).map_err(state)?;
    let csv = match &stored {
        Some(st) => forces_csv(&s.case.as_run(&st.case), &st.samples, crate::report_table::context_for(&s.case.reports, st.ctx, s.report_context()).as_ref()),
        None => {
            let r = s.run.as_ref().ok_or_else(|| state("nothing has been run: call run.start, or give run to read a stored run (results.list)"))?;
            r.progress(|q| forces_csv(&s.case_of_run(), &q.samples, q.ctx.as_ref()))
        }
    };
    std::fs::write(&path, csv).map_err(|e| io(format!("{}: {e}", path.display())))?;
    Ok(json!({"wrote": path, "from_run": from_run(s, stored.as_ref())}).into())
}

fn export_results(s: &mut Session, p: OptPath) -> Result<Output, ApiError> {
    s.await_reports();
    let dir = to_write(s, p.path, ".");
    let r = s.run.as_ref().ok_or_else(|| state("nothing has been run: call run.start"))?;
    let csv = r.progress(|q| forces_csv(&s.case_of_run(), &q.samples, q.ctx.as_ref()));
    std::fs::create_dir_all(&dir).map_err(|e| io(format!("{}: {e}", dir.display())))?;
    std::fs::write(dir.join("forces.csv"), csv).map_err(|e| io(e.to_string()))?;
    for (plane, name) in [(Plane::Xy, "speed_xy.png"), (Plane::Xz, "speed_xz.png")] {
        r.slice(plane, 0).map_err(state)?.save_png(&dir.join(name)).map_err(|e| io(e.to_string()))?;
    }
    r.export_vtk(dir.join("flow.vtk")).map_err(io)?;
    Ok(json!({"folder": dir, "wrote": ["forces.csv", "speed_xy.png", "speed_xz.png", "flow.vtk"]}).into())
}

// ---------------------------------------------------------------- reports and studies

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ReportHtml {
    /// Where to write the page; `<output folder>/report.html` by default.
    pub path: Option<PathBuf>,
    /// Language of the report's own words: `en` (default) or `nb` (Norwegian).
    pub lang: Option<fluidcraft_report::Lang>,
    /// Title; "Simulation report: <the case's name>" by default.
    pub title: Option<String>,
    /// Include pictures of the scenes ticked for the report (each scene's `in_report`, on by
    /// default): field scenes and velocity planes, drawn as scene.render draws them, 1600 × 900
    /// pixels, from the run's saved fields (default true).
    pub scenes: Option<bool>,
    /// The run's saved step whose fields the scenes are drawn from (`results.fields` lists them);
    /// its latest saved step by default.
    pub step: Option<u64>,
    /// Stored run to report on (its number in `results.list`). By default the session's
    /// own run, read back from its run folder once it has ended, or else the latest stored run.
    pub run: Option<u32>,
}

/// The run as the report needs it.
fn run_data<'a>(p: &'a crate::run::Progress) -> crate::report::RunData<'a> {
    let state = match p.state {
        RunState::Finished => "finished",
        RunState::Stopped => "stopped",
        RunState::Failed => "failed",
        _ => "running",
    };
    crate::report::RunData {
        state: state.into(),
        reason: p.reason.clone().or_else(|| p.error.clone()),
        samples: &p.samples,
        ctx: p.ctx,
        wall_s: p.elapsed_s,
        device: p.device.clone(),
        stored: None,
        panels: None,
        residuals: &p.residuals,
        summary: &p.summary,
        energy_spot: p.energy_spot.as_ref(),
        other_parts: false,
        other_version: false,
    }
}

/// `run` with the values of the case's reports that need no run, for those made after it.
fn with_statics<'a>(s: &Session, run: crate::report::RunData<'a>) -> crate::report::RunData<'a> {
    let ctx = crate::report_table::context_for(&s.case.reports, run.ctx, s.report_context());
    crate::report::RunData { ctx, ..run }
}

fn report_html(s: &mut Session, p: ReportHtml) -> Result<Output, ApiError> {
    s.await_reports();
    let lang = p.lang.unwrap_or_default();
    let nb = lang == fluidcraft_report::Lang::Nb;
    let part_size = s.part.as_ref().map(|p| p.size);
    // One source: a run that has ended is read back from its run folder, like any stored run.
    let live_active = s.run.as_ref().is_some_and(|r| r.progress(|p| p.state.active()));
    let stored = match p.run {
        Some(n) => Some(crate::report::StoredRun::find(&s.output_dir(), Some(n)).map_err(bad)?),
        None if live_active => None,
        None => match (&s.run, &s.run_dir) {
            (Some(_), Some(d)) => crate::report::StoredRun::load(d).ok(),
            (Some(_), None) => None,
            (None, _) => s.newest_run().and_then(|(n, _)| crate::report::StoredRun::find(&s.output_dir(), Some(n)).ok()),
        },
    }
    .map(|mut st| {
        crate::runs::move_with_the_case(s, &mut st);
        st.read_by(&s.case)
    });
    // how far its values hang on the mesh, from a study of it or from other runs of the case
    let varied = crate::study::grid_uncertainty(s).ok();
    let uncertainty = varied.unwrap_or_else(|| {
        let run = stored.as_ref().and_then(|st| crate::runs::stored(s, st.manifest.run, &st.dir).ok());
        run.and_then(|r| crate::meshstudy::of_run(s, &r)).map(crate::meshstudy::MeshStudy::for_a_report).unwrap_or_default()
    });
    // the panel pressures, for the panel section
    let stored = stored.map(crate::report::StoredRun::with_records);
    // the scenes ticked for the report, from the run's saved fields (a run still going: its
    // fields in memory, or a step it has saved already)
    let fields_dir = stored.as_ref().map(|st| st.dir.clone()).or_else(|| p.step.and(s.run_dir.clone()));
    let drawn = match p.scenes.unwrap_or(true) {
        true => crate::scene_figures::for_report(&s.case, fields_dir.as_deref(), p.step, || s.fields().ok()).map_err(bad)?,
        false => Default::default(),
    };
    let scenes: Vec<String> = drawn.figures.iter().map(|f| f.caption.clone()).collect();
    let (figures, scenes_step, scene_notes) = (drawn.figures, drawn.step, drawn.notes);
    let same_part = |c: &fluidcraft::case::Case| c.tunnel_opts().stl == s.case.tunnel_opts().stl;
    // the plots unticked for the report (in the case as it is now)
    let hidden_plots: Vec<String> = s.case.monitors.iter().filter(|m| !m.in_report).map(|m| m.name.clone()).collect();
    use crate::report::{build, Inputs};
    let of = Inputs { case: &s.case, case_path: s.case_path.as_deref(), part_size, run: None, figures, lang, title: p.title.clone(), hidden_plots, uncertainty };
    // the case as it ran, with the reports and plots it has now, as every other command shows them
    let as_it_ran = |then: &fluidcraft::case::Case| fluidcraft::case::Case {
        reports: s.case.as_run(then).into_owned().reports,
        monitors: s.case.monitors.clone(),
        parameters: s.case.parameters.clone(),
        derived_parts: s.case.derived_parts.clone(),
        field_functions: s.case.field_functions.clone(),
        ..then.clone()
    };
    let mut report = match (&stored, s.run.as_ref()) {
        (Some(st), _) => {
            let ran = as_it_ran(&st.case);
            build(Inputs { case: &ran, part_size: part_size.filter(|_| same_part(&ran)), run: Some(with_statics(s, st.run_data())), ..of })
        }
        (None, Some(r)) => {
            let mut ran = as_it_ran(s.case_at_run.as_ref().unwrap_or(&s.case));
            // what it goes by from now on (`Session::push_criteria`)
            ran.stopping = s.case.stopping.clone();
            ran.solver.numerics = s.case.solver.numerics.clone();
            r.progress(|pr| build(Inputs { case: &ran, part_size: part_size.filter(|_| same_part(&ran)), run: Some(with_statics(s, run_data(pr))), ..of }))
        }
        (None, None) => build(of),
    };
    // the measured resolution, when the report is on the session's own run and its flow is at hand
    let own = stored.as_ref().is_none_or(|st| s.run_dir.as_deref() == Some(st.dir.as_path()));
    if own {
        if let Some(f) = s.run.as_ref().filter(|r| r.progress(|p| p.ctx.is_some() && p.state != RunState::Failed)).and_then(|r| r.resolution_fields().ok()) {
            let case = stored.as_ref().map_or(&s.case, |st| &st.case);
            report.resolution = crate::report::resolution(case, part_size, Some(&f), nb).or(report.resolution);
        }
    }
    // the case's XY plots (also those made since the run), from the fields of the run the report is on
    for m in s.case.monitors.iter().filter(|m| m.in_report) {
        let run = stored.as_ref().map(|st| st.manifest.run);
        if let Some(xy) = &m.xy {
            let drawn = crate::xyplot::sources(s, xy, run).and_then(|sets| crate::xyplot::plot(&s.case, m, &sets));
            report.plots.extend(drawn.ok().map(|(p, _)| p).filter(|p| p.series.iter().any(|x| !x.x.is_empty())));
        } else if let Some(h) = &m.histogram {
            // a histogram of the run the report is on, from its saved fields
            let h = fluidcraft::reports::Histogram { run: h.run.or(run), ..h.clone() };
            let drawn = crate::histogram::source(s, &h).and_then(|set| crate::histogram::plot(&s.case, m, &set));
            report.plots.extend(drawn.ok().map(|(p, _, _)| p).filter(|p| p.series.iter().any(|x| !x.x.is_empty())));
        }
    }
    let path = to_write(s, p.path, "report.html");
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| io(format!("{}: {e}", d.display())))?;
    }
    std::fs::write(&path, fluidcraft_report::html::render(&report)).map_err(|e| io(format!("{}: {e}", path.display())))?;
    let goals: Map<String, Value> = report.goals.iter().map(|g| (g.name.clone(), json!({"mean": g.stats.mean, "unit": g.unit, "status": g.stats.light}))).collect();
    let mut r = json!({"wrote": path, "run": stored.as_ref().map(|st| st.manifest.run), "fidelity": report.fidelity, "notices": report.notices, "goals": goals, "findings": report.findings.len(), "panels": report.panels, "input_hash": report.stamp.input_hash, "scenes": scenes, "scenes_step": scenes_step});
    if !scene_notes.is_empty() {
        r["scene_notes"] = json!(scene_notes);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ReportSummary {
    /// `md` (Markdown, default) or `json`.
    pub format: Option<String>,
    /// Also write the summary to this file.
    pub path: Option<PathBuf>,
}

fn report_summary(s: &mut Session, p: ReportSummary) -> Result<Output, ApiError> {
    let format = p.format.as_deref().unwrap_or("md");
    if !matches!(format, "md" | "json") {
        return Err(bad(format!("format must be \"md\" or \"json\", not \"{format}\"")));
    }
    let mut values = crate::values::list(&s.case.setup, false)["values"].as_array().cloned().unwrap_or_default();
    values.extend(crate::values::solver_rows(&s.case, false));
    values.extend(crate::values::mesh_rows(&s.case, false));
    let name = s.case_path.as_ref().and_then(|c| c.file_name()).map(|n| n.to_string_lossy().replace(".fluidcraft.toml", "")).unwrap_or_else(|| "unsaved case".into());
    let part_size = s.part.as_ref().map(|p| p.size);
    let summary = crate::summary::build(&s.case, &name, part_size, values);
    let text = if format == "json" { serde_json::to_string_pretty(&summary).unwrap_or_default() } else { crate::summary::markdown(&summary) };
    let mut out = json!({"format": format, "text": text});
    if let Some(path) = p.path {
        let path = resolve(s, &path);
        if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(d).map_err(|e| io(format!("{}: {e}", d.display())))?;
        }
        std::fs::write(&path, &text).map_err(|e| io(format!("{}: {e}", path.display())))?;
        out["wrote"] = json!(path);
    }
    if format == "json" {
        out["summary"] = summary;
    }
    Ok(out.into())
}

fn study_inputs(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let size = s.part.as_ref().map(|p| p.size.iter().fold(0.0, |a: f64, b| a.max(*b)) * s.case.tunnel.scale);
    let inputs = crate::study::inputs(&s.case, size);
    Ok(json!({
        "inputs": inputs,
        "next": "study.plan with parameters [{\"key\": <key>, \"values\": [...]}] lays out the runs and says what they take; study.start runs them",
    })
    .into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyDef {
    /// The inputs to vary (study.inputs lists what this case has). `key` is `speed`; `wind_from`, where
    /// the wind comes from in degrees clockwise from north, or its name (`south-west`), which turns the
    /// parts; `fidelity`
    /// (Draft, Standard, Final); a part's value as `Part/value` (`Ball/radius`, `Wing/rotate.y`,
    /// `Wing/param.chord`), in m, degrees, or SolidCraft's mm and degrees for a design parameter, also
    /// of the case's one STL part; `Part/file`, with the files to try in its place; a parameter of the
    /// case as `${Name}`; any other number of the case by its node and field
    /// (`regions/Tunnel/Inlet/intensity`, `materials/Air/density`); and for the lattice solver `cells`,
    /// `flow_throughs`, `nu` and `rho`. `values` is a list of numbers (or of texts with a unit, "36
    /// km/h", and of names for a choice or a file), or `{from, to, count}`.
    pub parameters: Vec<fluidcraft_report::study::Parameter>,
    /// `full` (every combination, default) or `one_at_a_time`.
    #[serde(default)]
    pub design: fluidcraft_report::study::Design,
    /// Name of the study (used for the page title).
    pub name: Option<String>,
    /// For a study of load cases: which end of a goal (report name) is bad, `max`, `min` or
    /// `abs_max`. The page then names the variant that governs the design.
    #[serde(default)]
    pub worst: std::collections::BTreeMap<String, fluidcraft_report::study::Worst>,
}

/// What the variants in `planned` take together, s: at least and at most. None when one is not
/// known; those the case has run already take nothing.
fn time_of(planned: &[crate::study::Planned]) -> Option<(f64, f64)> {
    let of = planned.iter().filter(|p| p.cannot.is_none() && p.run.is_none()).map(|p| p.cost.seconds).collect::<Option<Vec<_>>>()?;
    (!of.is_empty()).then(|| of.iter().fold((0.0, 0.0), |a, t| (a.0 + t.0, a.1 + t.1)))
}

fn study_plan(s: &mut Session, mut p: StudyDef) -> Result<Output, ApiError> {
    use crate::study::{look_at, plan, runs_before, time_words};
    let variants = plan(&mut p.parameters, p.design, s).map_err(bad)?;
    let before = runs_before(s);
    let planned: Vec<_> = variants.iter().map(|v| look_at(s, &p.parameters, v, &before)).collect();
    let rows: Vec<Value> = variants
        .iter()
        .zip(&planned)
        .map(|(v, x)| {
            let mut r = json!({"id": v.id, "in_words": crate::study::words(v, &p.parameters), "settings": v.settings(&p.parameters)});
            match &x.session {
                Ok(vs) => (r["derived"], r["issues"]) = (derived(vs), issues(vs)),
                Err(e) => r["error"] = json!(e),
            }
            if let Some(why) = &x.cannot {
                r["cannot_run"] = json!(why);
            }
            if let Some(tight) = &x.tight {
                r["warning"] = json!(tight);
            }
            if x.is_the_case {
                r["is_the_case_as_it_is"] = json!(true);
            }
            if let Some(n) = x.run {
                r["already_run"] = json!(n);
            } else if x.cannot.is_none() {
                r["cells"] = json!(x.cost.cells);
                r["time"] = json!(x.cost.seconds.map(time_words));
                if let Some((run, step)) = x.goes_on {
                    r["goes_on_from"] = json!({"run": run, "step": step});
                }
            }
            r
        })
        .collect();
    let cannot = planned.iter().filter(|x| x.cannot.is_some()).count();
    // none for a finite-volume study: its mesh is not made yet, so there is no memory to give
    let mem = rows.iter().filter_map(|r| r["derived"]["memory_gb"].as_f64()).reduce(f64::max);
    Ok(json!({
        "variants": rows,
        "count": variants.len(),
        "invalid": cannot,
        "to_run": planned.iter().filter(|x| x.cannot.is_none() && x.run.is_none()).count(),
        "time": time_of(&planned).map(time_words),
        "largest_memory_gb": mem,
        "parameters": p.parameters,
        "next": match (s.missing_for_run(), cannot) {
            (Some(_), _) if s.part.is_none() => "import a part (geometry.import) before study.start".to_string(),
            (Some(m), _) => m,
            (None, 0) => "call study.start with the same parameters to run it".to_string(),
            (None, n) => format!("{n} of the variants cannot run (cannot_run says why): change their values, then study.start"),
        },
    })
    .into())
}

fn study_start(s: &mut Session, mut p: StudyDef) -> Result<Output, ApiError> {
    use crate::study::{look_at, plan, runs_before, StudyHandle, StudySpec};
    if s.running() {
        return Err(state("a run is going; stop it first (run.stop)"));
    }
    no_study_running(s)?;
    if s.wind_comfort.as_ref().is_some_and(|x| x.running()) {
        return Err(state("a wind comfort study is running; wait for it or stop it (wind_comfort.stop)"));
    }
    if let Some(m) = s.missing_for_run() {
        return Err(state(m));
    }
    let variants = plan(&mut p.parameters, p.design, s).map_err(bad)?;
    let before = runs_before(s);
    let planned: Vec<_> = variants.iter().map(|v| look_at(s, &p.parameters, v, &before)).collect();
    if let Some((v, why)) = variants.iter().zip(&planned).find_map(|(v, x)| Some((v, x.cannot.as_ref()?))) {
        return Err(bad(format!("{} cannot run: {why}", crate::study::words(v, &p.parameters))));
    }
    let name = p.name.unwrap_or_else(|| format!("Study of {}", p.parameters.iter().map(|x| x.label()).collect::<Vec<_>>().join(" × ")));
    let spec = StudySpec { name, parameters: p.parameters, design: p.design, senses: p.worst };
    let (n, time) = (variants.len(), time_of(&planned).map(crate::study::time_words));
    let to_run = planned.iter().filter(|x| x.run.is_none()).count();
    let h = StudyHandle::start(s, spec, variants, &planned);
    s.new_study(Some(h));
    Ok(json!({"started": true, "variants": n, "to_run": to_run, "time": time, "next": "call study.status (with wait_s to wait) until state is finished"}).into())
}

/// Refuse what a study that is running stands in the way of.
fn no_study_running(s: &Session) -> Result<(), ApiError> {
    match s.study.as_ref().is_some_and(|x| x.running()) {
        true => Err(state("a parameter study is running; wait for it or stop it first (study.stop)")),
        false => Ok(()),
    }
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct StudyStatus {
    /// Wait up to this many seconds (at most 300) for the next variant to finish.
    pub wait_s: Option<f64>,
}

/// The session's study, or the one kept with the case's file.
fn study_of(s: &mut Session) -> Result<&crate::study::StudyHandle, ApiError> {
    s.find_study();
    s.study.as_ref().ok_or_else(|| state("no study: call study.start"))
}

fn study_status(s: &mut Session, p: StudyStatus) -> Result<Output, ApiError> {
    if let Some(w) = p.wait_s {
        study_of(s)?.wait_change(Duration::from_secs_f64(w.clamp(0.0, 300.0)));
    }
    let h = study_of(s)?;
    // (the parameters as `study.start` takes them)
    let (now, left, parameters) = (h.run_now(), h.left(), h.progress(|p| p.spec.parameters.clone()));
    let pr = s.study_to_read().ok_or_else(|| state("no study: call study.start"))?;
    let words = |v: &fluidcraft_report::study::Variant| v.words(&pr.spec.parameters);
    let longer = s.study_longer().map(|l| {
        let to = json!({"kind": "stop", "name": l.criterion.name, "object": l.criterion});
        let runs = if l.runs == 1 { "the run".to_string() } else { format!("the {} runs", l.runs) };
        let (name, was, to_go) = (&l.criterion.name, &l.was, &l.to);
        let do_it = format!("values under still_changing are not final. object.set {to} and study.start with these parameters");
        match l.go_on {
            true => format!("{do_it} go on with {runs} that \"{name}\" ended at {was}, to {to_go}, and keep the others"),
            false => format!("{do_it} make {runs} that \"{name}\" ended at {was} again, with {to_go}, and keep the others"),
        }
    });
    let reports = s.reports_since_study();
    let more = reports.as_ref().map(|r| {
        use crate::study::quoted;
        let how = match r.runs {
            0 => "from the runs there are".to_string(),
            1 => "with 1 run made again".to_string(),
            n => format!("with {n} runs made again"),
        };
        let as_now = format!("as {} now", if r.changed.len() == 1 { "it is" } else { "they are" });
        let what = match (&r.added[..], &r.changed[..]) {
            (a, []) => format!("the values of {} too", quoted(a)),
            ([], c) => format!("the values of {} {as_now}", quoted(c)),
            (a, c) => format!("the values of {} too, and those of {} {as_now}", quoted(a), quoted(c)),
        };
        format!("study.start with these parameters gives {what}, {how}")
    });
    let next = longer.into_iter().chain(more).reduce(|a, b| format!("{a}. {b}"));
    let told: Vec<Value> = pr
        .outcomes
        .iter()
        .map(|o| {
            let mut r = json!(o);
            if let Some(v) = pr.variants.iter().find(|v| v.id == o.id) {
                r["in_words"] = json!(words(v));
            }
            r
        })
        .collect();
    Ok(json!({
        "name": pr.spec.name,
        "state": pr.state,
        "running_variant": pr.running().map(|v| v.id.clone()),
        "running_in_words": pr.running().map(words),
        "running_step": now.map(|n| n.step),
        "time_left": left.map(crate::study::time_words),
        "done": pr.outcomes.len(),
        "count": pr.variants.len(),
        "elapsed_s": pr.elapsed_s + now.map_or(0.0, |n| n.seconds),
        "parameters": parameters,
        "goals": pr.first,
        "units": pr.units,
        "outcomes": told,
        "envelope": fluidcraft_report::study::envelope(&pr.outcomes, &pr.spec.senses),
        "to_pick_one": pr.to_pick_one,
        "changed_since": s.since_study(),
        "reports_since": reports,
        "next": next,
    })
    .into())
}

fn study_stop(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let h = s.study.as_ref().ok_or_else(|| state("no study: call study.start"))?;
    h.stop();
    for _ in 0..120 {
        if !h.running() {
            break;
        }
        h.wait_change(Duration::from_millis(500));
    }
    Ok(json!({"state": h.progress(|p| p.state.clone())}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct StudyReportParams {
    /// Where to write the page; `<output folder>/study.html` by default.
    pub path: Option<PathBuf>,
    /// `en` (default) or `nb`.
    pub lang: Option<fluidcraft_report::Lang>,
}

fn study_report(s: &mut Session, p: StudyReportParams) -> Result<Output, ApiError> {
    study_of(s)?;
    let pr = s.study_to_read().ok_or_else(|| state("no study: call study.start"))?;
    // the case by its file, or by its part before it has one; how fine the runs are
    let file = s.case_path.as_deref().and_then(crate::report::case_name);
    let part = || crate::described::names_of_parts(&s.case).into_iter().next();
    let of: Vec<String> = file.or_else(part).into_iter().chain(s.fidelity_of_study().map(|l| l.label().to_string())).collect();
    let changed = s.since_study();
    let page = fluidcraft_report::study::render(&fluidcraft_report::study::StudyReport {
        title: pr.spec.name,
        of: of.join(", "),
        lang: p.lang.unwrap_or_default(),
        parameters: pr.spec.parameters,
        design: pr.spec.design,
        variants: pr.variants,
        outcomes: pr.outcomes,
        first: pr.first,
        units: pr.units,
        senses: pr.spec.senses,
        unsure_which_is_best: pr.to_pick_one.is_some(),
        changed_since: crate::changes::line(&changed, changed.len()),
        stamp: crate::report::stamp(&s.case, s.case_path.as_deref()),
    });
    let path = to_write(s, p.path, "study.html");
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| io(format!("{}: {e}", d.display())))?;
    }
    std::fs::write(&path, page).map_err(|e| io(format!("{}: {e}", path.display())))?;
    Ok(json!({"wrote": path}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ResolutionCheck {
    /// `en` (default) or `nb`.
    pub lang: Option<fluidcraft_report::Lang>,
    /// Override the integral length scale ℓ₀ [m] (default: the body size).
    pub integral_scale: Option<f64>,
    /// Override the dissipation rate ε [m²/s³] (default: U³/ℓ₀), e.g. from a measured field.
    pub dissipation: Option<f64>,
}

fn resolution_check(s: &mut Session, p: ResolutionCheck) -> Result<Output, ApiError> {
    within("integral_scale", p.integral_scale, 1e-9, 1e6)?;
    within("dissipation", p.dissipation, 1e-12, 1e12)?;
    let mut i = crate::report::resolution_inputs(&s.case, s.part.as_ref().map(|p| p.size))
        .ok_or_else(|| state("needs a part (geometry.import) and the lattice Boltzmann solver; the FV solver's resolution comes with its own fields"))?;
    i.integral = p.integral_scale.map(fluidcraft_report::Resolved::user);
    i.dissipation = p.dissipation.map(fluidcraft_report::Resolved::user);
    // measured fields from the session's run when it has a flow (not while it is still setting up)
    let fields = s.run.as_ref().filter(|r| r.progress(|p| p.ctx.is_some() && p.state != RunState::Failed)).and_then(|r| r.resolution_fields().ok());
    let r = crate::report::resolution_with(&mut i, &s.case, fields.as_ref(), p.lang == Some(fluidcraft_report::Lang::Nb)).expect("inputs are lattice inputs");
    Ok(serde_json::to_value(&r).map_err(|e| io(e.to_string()))?.into())
}

fn uncertainty_estimate(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    // a parameter study of the grid, else the runs of the case at several fidelities
    let varied = s.study.is_some().then(|| crate::study::grid_uncertainty(s));
    if let Some(Ok(v)) = varied {
        return Ok(json!({"estimates": v}).into());
    }
    let study = crate::meshstudy::of_shown(s).ok_or_else(|| {
        let why = varied.and_then(Result::err).map(|e| format!(" (the parameter study: {e})")).unwrap_or_default();
        let next = crate::advice::study_facts(s).next();
        state(format!("no other run of the case differs only in how fine its cells are: {next}{why}"))
    })?;
    Ok(serde_json::to_value(study).map_err(|e| io(e.to_string()))?.into())
}

// ---------------------------------------------------------------- recovery and named versions

fn recovery_commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "recovery.list",
            true,
            "Work that was not saved when FluidCraft (or an agent's session) stopped unexpectedly: for each, the case file it belongs to, when it was autosaved and the last change. Bring it back with recovery.open or drop it with recovery.discard.",
            recovery_list,
        ),
        cmd(
            "recovery.open",
            false,
            "Bring back work lost in a crash: the autosaved case replaces the current one (undo brings the current one back) and belongs to its original file again, unsaved until case.save. Shows what differs from the saved file.",
            recovery_open,
        ),
        cmd("recovery.discard", false, "Throw away work lost in a crash (recovery.list shows it).", recovery_discard),
        cmd(
            "version.save",
            false,
            "Keep the case as it is now as a named version (\"before finer mesh\"), with an optional note. Versions are stored next to the case file when it is saved. A name already used is replaced.",
            version_save,
        ),
        cmd("version.list", true, "The named versions of the case, oldest first, with their notes and how many settings differ from the case now.", version_list),
        cmd(
            "version.diff",
            true,
            "What differs between two states of the case, setting by setting: a named version, \"saved\" (the case file on disk), \"current\" (the case now) or \"run 3\" (the case as that run had it). By default, what changed since the last save. `in_words` says in plain words what bears on the answer: one line per change, with what follows from it left out.",
            version_diff,
        ),
        cmd(
            "case.diff",
            true,
            "What differs between the open case and another case file (STAR-CCM+: Simulation Tree Comparison), setting by setting with the engine of version.diff: `from` is this case's value, `to` the other's, and each change's `take` is the command that makes this case's value the other's. The other file is only read.",
            crate::casediff::case_diff,
        ),
        cmd(
            "case.take",
            false,
            "Take one value of another case file into the open case: `change` is a row's path from case.diff (a changed value is set, an object only the other case has is added, one only this case has is removed). One undo step; the other file is not changed.",
            crate::casediff::case_take,
        ),
        cmd("version.restore", false, "Put a named version back as the case (undo brings the current case back). With \"run 3\": the set-up of that run (its part, physics, mesh, solver and stopping criteria), with the scenes, plots and reports as they are now. The case file is not written until case.save.", version_restore),
        cmd("version.delete", false, "Delete a named version.", version_delete),
    ]
}

fn recovery_dir_of(s: &Session) -> PathBuf {
    s.autosave.as_ref().map(|a| a.dir.clone()).unwrap_or_else(crate::recovery::recovery_dir)
}

fn recovery_list(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let v = crate::recovery::pending(&recovery_dir_of(s));
    Ok(json!({
        "recovered": v,
        "note": if v.is_empty() { "nothing to recover" } else { "open one with recovery.open {id}, or drop it with recovery.discard {id}" },
    })
    .into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RecoveryRef {
    /// The id recovery.list gives.
    pub id: String,
}

fn recovery_open(s: &mut Session, p: RecoveryRef) -> Result<Output, ApiError> {
    no_study_running(s)?;
    let dir = recovery_dir_of(s);
    let (info, case) = crate::recovery::load(&dir, &p.id).map_err(state)?;
    s.run = None;
    s.another_case();
    let notes = s.adopt_case(case, info.case_path.clone());
    // the runs it had made (those of a case without a file are found in no other way)
    s.made_runs.extend(info.runs.iter().map(|d| (s.case_no, d.clone())));
    // unsaved compares with the file on disk, as it was before the crash
    s.saved = info.case_path.as_deref().and_then(|f| Case::load(f).ok()).unwrap_or_default();
    s.saved.sync_setup();
    s.versions = info.case_path.as_deref().and_then(|f| crate::recovery::load_versions(f).ok()).unwrap_or_default();
    match s.autosave.as_mut() {
        Some(a) => a.adopt(&p.id),
        None => {
            let _ = crate::recovery::discard(&dir, &p.id);
        }
    }
    let mut r = whole_case(s);
    r["recovered"] = json!(info);
    r["since_saved"] = crate::recovery::diff_json(&s.saved, &s.case);
    r["notes"] = json!(notes);
    Ok(r.into())
}

fn recovery_discard(s: &mut Session, p: RecoveryRef) -> Result<Output, ApiError> {
    crate::recovery::discard(&recovery_dir_of(s), &p.id).map_err(state)?;
    Ok(json!({"discarded": p.id}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VersionSave {
    /// Name of the version, e.g. "before finer mesh".
    pub name: String,
    /// What this version is, in a sentence.
    #[serde(default)]
    pub note: String,
}

fn persist_versions(s: &Session) -> Option<String> {
    let path = s.case_path.as_deref()?;
    crate::recovery::save_versions(path, &s.versions).err().map(|e| format!("the versions could not be written next to the case file: {e}"))
}

fn version_save(s: &mut Session, p: VersionSave) -> Result<Output, ApiError> {
    let name = p.name.trim().to_string();
    if name.is_empty() || matches!(name.as_str(), "current" | "saved") {
        return Err(bad("give the version a name (not \"current\" or \"saved\")"));
    }
    let mut case = s.case.clone();
    case.sync_setup();
    let v = crate::recovery::Version { name: name.clone(), note: p.note, at_ms: crate::recovery::now_ms(), case };
    let replaced = match s.versions.iter_mut().find(|x| x.name == name) {
        Some(x) => {
            *x = v;
            true
        }
        None => {
            s.versions.push(v);
            false
        }
    };
    let mut r = json!({"saved": name, "replaced": replaced, "versions": s.versions.len()});
    match (s.case_path.is_some(), persist_versions(s)) {
        (_, Some(e)) => r["notes"] = json!([e]),
        (false, None) => r["notes"] = json!(["kept in this session; it is written next to the case file when the case is saved (case.save)"]),
        _ => {}
    }
    Ok(r.into())
}

/// A state of the case by name: "current", "saved" or a named version.
fn case_by_name(s: &Session, name: &str) -> Result<Case, ApiError> {
    match name {
        "current" => {
            let mut c = s.case.clone();
            c.sync_setup();
            Ok(c)
        }
        "saved" => Ok(s.saved.clone()),
        n => match (s.versions.iter().find(|v| v.name == n), run_of_name(n)) {
            (Some(v), _) => Ok(v.case.clone()),
            (None, Some(run)) => {
                let mut r = crate::report::StoredRun::find(&s.output_dir(), Some(run)).map_err(bad)?;
                crate::runs::move_with_the_case(s, &mut r);
                Ok(r.case)
            }
            (None, None) => {
                let names: Vec<_> = s.versions.iter().map(|v| v.name.as_str()).collect();
                Err(bad(format!(
                    "no version `{n}`; there are: current, saved{}, and the case as each run had it: \"run 3\" (results.list)",
                    names.iter().map(|n| format!(", {n}")).collect::<String>()
                )))
            }
        },
    }
}

/// The run a version's name stands for: 3 of "run 3".
fn run_of_name(name: &str) -> Option<u32> {
    name.strip_prefix("run ")?.trim().parse().ok()
}

fn version_list(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let now = case_by_name(s, "current")?;
    let v: Vec<_> = s
        .versions
        .iter()
        .map(|v| json!({"name": v.name, "note": v.note, "at_ms": v.at_ms, "differences_from_current": crate::recovery::diff(&v.case, &now).len()}))
        .collect();
    Ok(json!({"versions": v, "unsaved_changes": s.dirty(), "stored_in": s.case_path.as_deref().map(crate::recovery::versions_dir)}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VersionDiff {
    /// A version name, "saved", "current", or "run 3" for the case as that run had it (results.list);
    /// default "saved".
    #[serde(default = "saved_name")]
    pub from: String,
    /// The same; default "current".
    #[serde(default = "current_name")]
    pub to: String,
}

fn saved_name() -> String {
    "saved".into()
}

fn current_name() -> String {
    "current".into()
}

fn version_diff(s: &mut Session, p: VersionDiff) -> Result<Output, ApiError> {
    let a = case_by_name(s, &p.from)?;
    let b = case_by_name(s, &p.to)?;
    let mut r = crate::recovery::diff_json(&a, &b);
    let reports: Vec<&str> = b.reports.iter().map(|r| r.name.as_str()).collect();
    r["in_words"] = json!(crate::changes::between(&a, &b, crate::changes::Shape::Unknown, &reports));
    r["from"] = json!(p.from);
    r["to"] = json!(p.to);
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VersionRestore {
    /// The version's name (version.list), "saved", or "run 3" for the set-up of that run
    /// (results.list).
    pub name: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VersionRef {
    /// The version's name (version.list).
    pub name: String,
}

fn version_restore(s: &mut Session, p: VersionRestore) -> Result<Output, ApiError> {
    if p.name == "current" {
        return Err(bad("\"current\" is the case already"));
    }
    let run = run_of_name(&p.name).filter(|_| s.versions.iter().all(|v| v.name != p.name));
    let mut c = case_by_name(s, &p.name)?;
    if run.is_some() {
        c = crate::runs::with_set_up_of(&s.case, &c);
    }
    let changes = crate::recovery::diff_json(&case_by_name(s, "current")?, &c);
    let path = s.case_path.clone();
    let notes = s.adopt_case(c, path);
    s.push_criteria();
    if let Some(n) = run {
        s.no_variant(n);
    }
    let mut r = whole_case(s);
    r["restored"] = json!(p.name);
    r["changes"] = changes;
    r["notes"] = json!(notes);
    Ok(r.into())
}

fn version_delete(s: &mut Session, p: VersionRef) -> Result<Output, ApiError> {
    let n = s.versions.len();
    s.versions.retain(|v| v.name != p.name);
    if s.versions.len() == n {
        return Err(bad(format!("no version `{}`", p.name)));
    }
    let mut r = json!({"deleted": p.name, "versions": s.versions.len()});
    if let Some(e) = persist_versions(s) {
        r["notes"] = json!([e]);
    }
    Ok(r.into())
}

// ---------------------------------------------------------------- results

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ResultsList {
    /// Reports whose value each run of the case is to have, by name, besides its answer.
    #[serde(default)]
    pub reports: Vec<String>,
}

fn results_list(s: &mut Session, p: ResultsList) -> Result<Output, ApiError> {
    s.await_reports();
    let out = s.output_dir();
    let (mut lines, _) = crate::runs::table(s, None, None);
    // (a run can have one that the case has no more)
    if let Some(n) = p.reports.iter().find(|n| s.case.reports.by_name(n).is_none() && lines.iter().all(|l| l.of(n).is_none())) {
        return Err(bad(format!("no report named \"{n}\"")));
    }
    if !p.reports.is_empty() {
        s.read_reports_since(&p.reports);
        (lines, _) = crate::runs::table(s, None, None);
    }
    let runs: Vec<Value> = fluidcraft_case::results::list(&out)
        .into_iter()
        .filter_map(|(n, d)| {
            let m = fluidcraft_case::results::read_manifest(&d).ok()?;
            let mut r = json!({"run": n, "folder": d, "solver": m.solver, "state": m.state, "reason": m.reason, "steps": m.steps, "time_s": m.time, "saved_states": m.history.len(), "saved_fields": m.post.len(), "started_ms": m.started_ms, "finished_ms": m.finished_ms});
            match lines.iter().find(|l| l.run == n) {
                Some(l) => {
                    r["fidelity"] = json!(l.fidelity);
                    r["cells"] = json!(l.cells);
                    if let Some(v) = &l.variant {
                        r["variant"] = json!(v);
                    }
                    r["answer"] = json!(l.answer);
                    if let Some(Value::Object(b)) = l.beside.as_ref().map(|b| json!(b)) {
                        r.as_object_mut().expect("an object").extend(b);
                    }
                    if !p.reports.is_empty() {
                        let of = |n: &String| {
                            let row = l.of(n)?;
                            let change = l.was(n).and_then(|w| w.change.as_deref());
                            Some(json!({"value": crate::runs::value(row)?, "unit": row.unit, "in_words": crate::report_table::trend_words(row), "change": change}))
                        };
                        r["reports"] = p.reports.iter().map(|n| (n.clone(), json!(of(n)))).collect::<Map<_, _>>().into();
                    }
                }
                // a run of another case that writes to this folder
                None => r["of_case"] = json!(m.case_file),
            }
            Some(r)
        })
        .collect();
    Ok(json!({"output": out, "runs": runs}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ResultsGet {
    /// Run number (results.list); default the case's newest, before those a study made.
    pub run: Option<u32>,
    /// Include the sampled values.
    #[serde(default)]
    pub samples: bool,
    /// With samples: at most this many rows, evenly spread (default 500).
    pub max_rows: Option<usize>,
}

fn results_get(s: &mut Session, p: ResultsGet) -> Result<Output, ApiError> {
    let out = s.output_dir();
    let (n, dir) = match p.run {
        Some(n) => fluidcraft_case::results::list(&out).into_iter().find(|r| r.0 == n).ok_or_else(|| bad(format!("no run {n} in {}", out.display())))?,
        None => s.newest_run().ok_or_else(|| state(format!("no runs in {} yet", out.display())))?,
    };
    let m = fluidcraft_case::results::read_manifest(&dir).map_err(|e| io(e.to_string()))?;
    // whether it kept its residuals, which its residual plot shows
    let mut r = json!({"run": n, "folder": dir, "manifest": m, "residuals": dir.join(fluidcraft_case::results::RESIDUALS).is_file()});
    if p.samples {
        let (head, rows) = fluidcraft_case::results::read_samples(&dir).map_err(|e| io(e.to_string()))?;
        let max = p.max_rows.unwrap_or(500).max(2);
        let rows: Vec<&Vec<f64>> = if rows.len() <= max { rows.iter().collect() } else { (0..max).map(|i| &rows[i * (rows.len() - 1) / (max - 1)]).collect() };
        r["columns"] = json!(head);
        r["rows"] = json!(rows);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ResultsFields {
    /// Run number (results.list); default the case's newest, before those a study made.
    pub run: Option<u32>,
}

fn results_fields(s: &mut Session, p: ResultsFields) -> Result<Output, ApiError> {
    let out = s.output_dir();
    let n = match p.run {
        Some(n) => n,
        None => s.newest_run().map(|r| r.0).ok_or_else(|| state(format!("no runs in {} yet", out.display())))?,
    };
    let dir = crate::fields::run_folder(&out, n).map_err(bad)?;
    let m = fluidcraft_case::results::read_manifest(&dir).map_err(|e| io(e.to_string()))?;
    let files: Vec<Value> = m.post.iter().map(|h| json!({"step": h.step, "time_s": h.time, "file": h.file})).collect();
    let mut r = json!({"run": n, "folder": dir, "saved_fields": files});
    match m.post_file(None) {
        Some(h) => match fluidcraft_post::io::read_header(&dir.join(&h.file)) {
            Ok(head) => {
                r["zones"] = head.zones.iter().map(|z| json!({"name": z.name, "cells": z.cells})).collect();
                let mut fields: Vec<Value> = vec![];
                for f in head.zones.iter().flat_map(|z| &z.fields) {
                    if !fields.iter().any(|x| x["name"] == f.name) {
                        fields.push(json!({"name": f.name, "unit": f.unit, "kind": f.kind}));
                    }
                }
                r["fields"] = json!(fields);
            }
            Err(e) => r["note"] = json!(e),
        },
        None => r["note"] = json!("this run saved no fields: runs save them when they end and as run.save_fields says"),
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ResultsStates {
    /// A folder to list instead of the case's output folder: a run's folder, another output
    /// folder, or a program's output folder (restart/, post/, mesh.vtu, *.vtu).
    pub folder: Option<PathBuf>,
    /// Only this run's states (its number in results.list).
    pub run: Option<u32>,
}

fn state_json(st: &crate::states::SavedState) -> Value {
    json!({"run": st.run, "step": st.step, "time_s": st.time, "kind": st.kind, "file": st.file, "megabytes": (st.bytes as f64 / 1e6 * 10.0).round() / 10.0, "saved_ms": st.saved_ms, "can_continue": st.can_continue(), "label": st.describe()})
}

fn listing(s: &Session, folder: Option<&Path>) -> Result<crate::states::Listing, ApiError> {
    match folder {
        Some(f) => crate::states::list(f),
        None => s.saved_states(),
    }
    .map_err(state)
}

fn results_states(s: &mut Session, p: ResultsStates) -> Result<Output, ApiError> {
    let l = listing(s, p.folder.as_deref())?;
    let states: Vec<Value> = l.states.iter().filter(|st| p.run.is_none() || st.run == p.run).map(state_json).collect();
    let mut r = json!({"folder": l.folder, "kind": l.kind, "runs": l.runs, "states": states, "running": l.running()});
    if let Some(m) = &l.mesh {
        r["mesh"] = json!(m);
    }
    if let Some(o) = &s.opened {
        r["opened"] = json!(o.state.file);
    }
    r["next"] = json!(if l.running() {
        "results.open opens any of them (read-only) while the run goes on; call results.states again for newer ones"
    } else {
        "results.open opens one; run.resume with file continues from a restart file"
    });
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ResultsOpen {
    /// The saved state's file (from results.states; a file name alone is enough within the folder).
    pub file: Option<PathBuf>,
    /// The folder it is in, when not the case's output folder (as for results.states).
    pub folder: Option<PathBuf>,
    /// Run number; default the case's newest, before those a study made.
    pub run: Option<u32>,
    /// Time step; default the run's latest saved state.
    pub step: Option<u64>,
}

fn results_open(s: &mut Session, p: ResultsOpen) -> Result<Output, ApiError> {
    // a file given with its full path names its folder too
    let folder = p.folder.clone().or_else(|| {
        let f = p.file.as_deref()?;
        let parent = f.parent()?;
        let up = parent.file_name().and_then(|n| n.to_str()).filter(|n| matches!(*n, "post" | "restart")).and(parent.parent()).unwrap_or(parent);
        (f.is_absolute() && !up.starts_with(s.output_dir())).then(|| up.to_path_buf())
    });
    let l = listing(s, folder.as_deref())?;
    let st = crate::states::pick(&l, p.run, p.step, p.file.as_deref()).map_err(bad)?.clone();
    let set = crate::states::load(&st, Some(&s.case), &|m| eprintln!("fluidcraft: {m}")).map_err(io)?;
    let zones: Vec<Value> = set.zones.iter().map(|z| json!({"name": z.name, "cells": z.n_cells(), "fields": z.fields.iter().map(|f| json!({"name": f.name, "unit": f.unit})).collect::<Vec<_>>()})).collect();
    let mut r = json!({"opened": state_json(&st), "zones": zones, "read_only": true, "next": "scene.render and part.probe now show this moment; results.close goes back to the run's own fields"});
    if l.runs.iter().any(|x| Some(x.run) == st.run && x.state == "running") {
        r["note"] = json!("this run is still going: what is shown is the moment the file was saved; call results.states for newer ones");
    }
    if let Some(w) = crate::states::reference_warning(&st, Some(&s.case)) {
        r["reference_note"] = json!(w);
    }
    s.opened = Some(crate::session::OpenedState { state: st, folder: l.folder, fields: std::sync::Arc::new(set) });
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Empty {}

fn results_close(s: &mut Session, _: Empty) -> Result<Output, ApiError> {
    let was = s.opened.take().map(|o| o.state.file);
    Ok(json!({"closed": was}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct RunSaveFields {
    /// Save every this many units (0: only the last state).
    pub every: Option<f64>,
    /// steps (time steps or iterations), sim_seconds (simulated time) or wall_minutes (wall-clock time).
    pub unit: Option<fluidcraft_case::results::SaveUnit>,
    /// Keep the newest this many saved states of each run (0: keep all).
    pub keep: Option<usize>,
    /// Only the last state.
    pub off: Option<bool>,
}

fn run_save_fields(s: &mut Session, p: RunSaveFields) -> Result<Output, ApiError> {
    let mut a = s.case.solver.save_fields();
    if p.every.is_some_and(|m| !(m >= 0.0 && m.is_finite())) {
        return Err(bad("every must be 0 or more"));
    }
    let changed = p.every.is_some() || p.unit.is_some() || p.keep.is_some() || p.off.is_some();
    if p.off == Some(true) {
        a.every = 0.0;
    }
    if let Some(u) = p.unit {
        a.unit = u;
    }
    if let Some(e) = p.every {
        a.every = e;
    }
    if let Some(k) = p.keep {
        a.keep = k;
    }
    if changed {
        s.case.solver.save_fields = Some(a);
    }
    let mut r = json!({"save_fields": a, "in_words": a.describe(), "applies_to": "runs started from now on"});
    if s.history_every.is_some() {
        r["note"] = json!("the next run.start without history_every_s uses this; history_every_s overrides it for that run");
    }
    Ok(r.into())
}

// ---------------------------------------------------------------- jobs

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct JobSubmit {
    /// A name for the job (default: the case file's name).
    pub name: Option<String>,
    /// Save the whole solution every this many seconds of physical time.
    pub history_every_s: Option<f64>,
    /// Start the job runner if none is running (default true).
    pub start: Option<bool>,
    /// CPU threads for this job, a whole number from 1: overrides the solver's threads value
    /// (automatic: all the cores of the computer the runner is on, less one).
    pub threads: Option<usize>,
}

fn job_submit(s: &mut Session, p: JobSubmit) -> Result<Output, ApiError> {
    if p.history_every_s.is_some_and(|h| h.is_nan() || h <= 0.0) {
        return Err(bad("history_every_s must be more than 0"));
    }
    if let Some(i) = s.case.check().into_iter().find(|i| i.error) {
        return Err(state(format!("the case cannot run: {} (case.check shows the fixes)", i.message)));
    }
    if let Some(m) = s.missing_for_run() {
        return Err(state(format!("the case cannot run: {m}")));
    }
    let dir = crate::jobs::jobs_dir();
    if p.threads.is_some_and(|t| t == 0 || t > 1024) {
        return Err(bad("threads is a whole number from 1 to 1024"));
    }
    let j = crate::jobs::submit(s, &dir, p.name, p.history_every_s, p.threads).map_err(io)?;
    let queued = crate::jobs::list(&dir).iter().filter(|x| x.state == "queued" || x.state == "running").count();
    let mut r = json!({"job": j, "ahead_in_queue": queued.saturating_sub(1), "next": "follow it with job.list; results appear in results.list when it runs"});
    if p.start.unwrap_or(true) {
        match crate::jobs::spawn_worker(&dir) {
            Ok(Some(pid)) => r["runner"] = json!(format!("started (process {pid})")),
            Ok(None) => r["runner"] = json!("already running"),
            Err(e) => r["runner"] = json!(format!("not started: {e}")),
        }
    }
    Ok(r.into())
}

fn job_list(_: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let dir = crate::jobs::jobs_dir();
    // jobs whose runner died (a restarted machine) continue from their restart files
    let recovered = crate::jobs::recover(&dir);
    if recovered.iter().any(|l| l.contains("continues")) {
        let _ = crate::jobs::spawn_worker(&dir);
    }
    let all = crate::jobs::list(&dir);
    let positions = crate::jobs::positions(&all);
    let jobs: Vec<Value> = all
        .into_iter()
        .map(|j| {
            let progress = j.run_dir.as_deref().and_then(|d| fluidcraft_case::results::read_manifest(d).ok()).map(|m| json!({"steps": m.steps, "time_s": m.time, "state": m.state}));
            // a queued job's place in the queue: 1 is the next to run
            let position = positions.get(&j.id).copied();
            json!({"job": j, "progress": progress, "position": position})
        })
        .collect();
    Ok(json!({"queue": dir, "runner": if crate::jobs::worker_alive(&dir) { "running" } else { "idle" }, "jobs": jobs}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JobRef {
    /// The job's id (job.list).
    pub id: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JobLog {
    /// The job's id (job.list).
    pub id: String,
    /// How many of the last lines (default 200).
    pub lines: Option<usize>,
}

fn job_log(_: &mut Session, p: JobLog) -> Result<Output, ApiError> {
    let dir = crate::jobs::jobs_dir();
    let (lines, total) = crate::jobs::log(&dir, &p.id, p.lines.unwrap_or(200)).map_err(state)?;
    let j = crate::jobs::read(&dir, &p.id);
    let mut r = json!({"id": p.id, "state": j.map(|j| j.state), "lines": lines, "total": total});
    if total == 0 {
        r["note"] = json!("the job has written no output yet (it is waiting in the queue, or it was submitted before jobs kept a log)");
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JobMove {
    /// The job's id (job.list).
    pub id: String,
    /// Its place among the queued jobs, from 1 (the next to run).
    pub position: usize,
}

fn job_move(_: &mut Session, p: JobMove) -> Result<Output, ApiError> {
    if p.position == 0 {
        return Err(bad("position starts at 1: the next job to run"));
    }
    let at = crate::jobs::move_to(&crate::jobs::jobs_dir(), &p.id, p.position).map_err(state)?;
    Ok(json!({"moved": p.id, "position": at}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JobRerun {
    /// The job's id (job.list).
    pub id: String,
    /// Start the job runner if none is running (default true).
    pub start: Option<bool>,
}

fn job_rerun(_: &mut Session, p: JobRerun) -> Result<Output, ApiError> {
    let dir = crate::jobs::jobs_dir();
    let j = crate::jobs::rerun(&dir, &p.id).map_err(state)?;
    let queued = crate::jobs::list(&dir).iter().filter(|x| x.state == "queued" || x.state == "running").count();
    let mut r = json!({"job": j, "again": p.id, "ahead_in_queue": queued.saturating_sub(1)});
    if p.start.unwrap_or(true) {
        match crate::jobs::spawn_worker(&dir) {
            Ok(Some(pid)) => r["runner"] = json!(format!("started (process {pid})")),
            Ok(None) => r["runner"] = json!("already running"),
            Err(e) => r["runner"] = json!(format!("not started: {e}")),
        }
    }
    Ok(r.into())
}

fn job_cancel(_: &mut Session, p: JobRef) -> Result<Output, ApiError> {
    let j = crate::jobs::cancel(&crate::jobs::jobs_dir(), &p.id).map_err(state)?;
    Ok(json!({"cancelled": j.id, "was": j.state}).into())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fault half-way through a command: the case is what it was, there is nothing to undo, and the
    /// journal and the caller hear why. The next command works.
    #[test]
    fn a_fault_in_a_command_leaves_the_case_as_it_was() {
        let mut s = Session::default();
        execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
        let before = s.case.clone();
        let e = guarded(&mut s, "case.set", json!({"speed": 15.0}), |s, _, _| {
            s.case.tunnel.speed = 15.0;
            panic!("half-way")
        })
        .unwrap_err();
        assert_eq!(e.code, "internal");
        assert!(e.message.starts_with("FluidCraft hit an internal error: half-way") && e.message.contains("case.set was not carried out"), "{}", e.message);
        assert!(s.case == before);
        let journal = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
        assert!(journal.contains("half-way"), "{journal}");
        execute(&mut s, "case.undo", json!({})).unwrap();
        assert_ne!(s.case.tunnel.speed, 12.0);
        execute(&mut s, "case.set", json!({"speed": 15.0})).unwrap();
        assert_eq!(s.case.tunnel.speed, 15.0);
    }
}
