//! FluidCraft MCP server: lets an AI agent (Claude, Codex, Cursor, …) set up, run and read
//! FluidCraft wind-tunnel simulations over the Model Context Protocol, on stdio.
//!
//! Every command of the command layer (`fluidcraft_api::registry`) is one tool, named with `_`
//! in place of `.` (`case.set` → `case_set`), with the command's JSON Schema as its input.
//! FluidCraft Studio uses the same commands, so the agent can do what a person can do.
//!
//! The full schemas of all the tools are over a million characters, more than a client that
//! sends every tool definition to the model can take: the tool list carries compact schemas
//! instead (see `compact_schema`), and the server's own tool `tool_schema {tool}` gives the full
//! schema of one tool. `--full-schemas` sends the full ones in the list.
//!
//! The instructions and three prompts (`wind_tunnel`, `check_case`, `explain_results`, which
//! clients show as slash commands) lead the agent through best practice: the advisor's
//! `advice_list` before a run and after it, fixes the person agrees to, and a plain word on how far
//! a result can be trusted.
//!
//! This is the headless mode: the server holds its own session, with no window.

use base64::Engine;
use fluidcraft_api::commands::CommandSpec;
use fluidcraft_api::control::Client;
use fluidcraft_api::guard::{caught, lock};
use fluidcraft_api::{execute, registry, Session};
use rmcp::model::{
    CallToolRequestParams, CallToolResponse, CallToolResult, ContentBlock, GetPromptRequestParams, GetPromptResponse, GetPromptResult, Implementation, JsonObject, ListPromptsResult, ListToolsResult,
    PaginatedRequestParams, Prompt, PromptArgument, PromptMessage, Role, ServerCapabilities, ServerConfig, Tool, ToolAnnotations,
};
use rmcp::service::RequestContext;
use rmcp::{ErrorData as McpError, RoleServer, ServerHandler, ServiceExt};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

const INSTRUCTIONS: &str = "\
FluidCraft is a CFD program: a virtual wind tunnel for one part, flow along +x, solved with the
lattice Boltzmann method or a finite-volume RANS solver (steady or transient, on an automated mesh;
k-ω SST, Spalart–Allmaras, realizable k-ε or Wilcox k-ω; validation is partial: read the Validated
range at the end before you rely on a number). For supersonic flow with shock waves, solver_set
{method: {method: fv_density, flux: hllc|hlle|ausm_plus_up|rusanov}} picks the density-based
solver: an ideal gas, steady or transient (physics_set {name, time: transient}: time-accurate, sub-cycled at the stable time step; set the physics' time step and a time limit), inviscid (the default) or laminar (physics_set {name, turbulence:
laminar}: walls hold the gas and take a temperature or heat flux, forces add friction, scenes
get Wall heat flux, Wall shear stress and Wall temperature); make the inlet a free stream with
boundary_set {region, name, kind: {type: free_stream, mach, direction, temperature}}.
A case is a tree of named objects, as in FluidCraft Studio's simulation tree: meshes, the
solver, stopping criteria, reports, monitors and scenes. case_get shows all of it.
Work with the best-practice advisor: advice_list before run_start and after the run; apply its
fixes or put them to the person; accept a deviation only with advice_accept and the person's
reason; say where the case stands on the validity ladder, and plainly when a result is outside what
FluidCraft has validated (the Validated range at the end; VALIDATION.md is for people). The prompts
wind_tunnel {part, speed?, fluid?}, check_case and explain_results do this with the person.
The tool list gives compact input schemas: a parameter shown as an object with no properties, or
whose description points to tool_schema, has a full schema, tool_schema {tool}, to read before
filling it in.
Typical workflow:
1. geometry_import {path: an absolute path, unit?}  (an STL file; or case_open {path} for a saved *.fluidcraft.toml)
2. case_set {speed, fluid, cells, collision, device, flow_throughs, init: {mode: freestream|rest|
   precursor}}; then check case_get: issues (errors stop a run), derived.reynolds, derived.mach and
   the lattice's derived.cells, memory_gb, les and time_step_s (for the finite-volume solvers,
   mesh_plan gives the planned cells against the cell limit). The lattice Boltzmann and RANS solvers are incompressible: above Mach
   0.3 the result leaves density changes out; the RANS solver lets air compress with Density: ideal gas (physics_set
   equation_of_state, up to about Mach 0.8, no shock waves), and the density-based solver at any speed.
   Start coarse (cells 16-32) and refine; the lattice's memory grows with cells^3.
3. Optional: stopping_add (e.g. an asymptotic criterion on the Drag coefficient report, whose
   window and tolerance default to the run's, or wall_time; steady finite-volume runs count
   iterations and come with a residual limit and maximum steps),
   report_add (force or force_coefficient along a direction), object_set to change an object.
4. Before run_start, advice_list: the best-practice advisor. verdict is the case's place on the
   validity ladder (cannot run, against best practice, ready to run, valid, verified) with the next
   step, counting case_get's issues too; each piece of advice says why it matters and the published
   guideline it follows (ITTC, ERCOFTAC, COST 732, NASA TMR, …), and may carry a fix {command,
   params} (so may an issue of case_get): call that command's tool
   (dots become underscores: stopping.add is stopping_add) with those params, or ask the person when
   the choice is theirs. Advice never blocks a run. Accept a deliberate deviation only with
   advice_accept {rule, node, reason} (rule and node from the advice, the reason in the person's
   words; errors cannot be accepted); advice_revoke takes it back.
5. run_start, then run_status {wait_s: 50, until_end: true}, again while state is running, until
   it is finished, stopped or failed. The call returns when the run ends or after 50 s (many clients allow a call 60 s); the run goes
   on in the background between calls (if a client cuts a call short, call again). Without until_end
   it returns at the first news, often within a second, and every answer is long: do not poll with it.
6. report_get (the Report values table: every report's latest value and mean, minimum and
   maximum over the last quarter, with its unit and source), report_compute (values in words,
   frontal areas also before a run, or from a stored run {run}), report_history (in a case
   opened again these, the plots and export_forces read its newest stored run until it runs),
   plot_render {name} to look at a plot as a picture (its axes, series and latest values come
   with it), plot_export {name, path} for its data (CSV) or a picture (PNG, SVG),
   scene_render {plane: xy|xz} for a quick picture of the flow, or scene_render {scene} for a
   field scene you made with scene_add (sections, part surfaces, isosurfaces, streamlines, vector
   arrows, threshold cells, coloured by any field, derived field or field_function; a \"model\"
   displayer {type: model, path: .obj|.stl, placement} shows a detailed 3D model for show only).
   With the density-based solver colour scenes by Mach number or Schlieren: a displayer's color
   {type: field, field: {name: Schlieren}, scale: {range: {type: fixed, min, max}}} (or scale:
   {log: true}) shows shocks best, as the nose of a body drives the automatic range far up.
   derived_part_add makes a plane, sphere, box, cylinder, STL surface, isosurface, threshold,
   line or point once: a scene names it where it names a boundary (surfaces, arrows, seeds, or
   surface_streamlines along it), and part_probe reads values on it (a line gives plot data);
   results_fields lists the fields and the saved steps; export_results / export_vtk.
7. After the run, advice_list again: it adds the run checks (residual drop, settled forces, wall
   y+ of finite-volume RANS runs) while the setup is unchanged since the run. Tell the person where
   the case stands on the ladder and what the next step is, and say plainly when a result lies
   outside what FluidCraft has validated (the Validated range below; valid needs the run and its
   checks to pass, verified a grid study too).
Particles (droplets, dust, sand, bubbles) ride on finite-volume runs: particles_set {physics,
particles: {coupling, drag, dispersion}} switches them on, injector_add {injector: {name, shape:
{type: point|cone|surface, ...}, density, diameter: {type: fixed|uniform|rosin_rammler, ...},
mass_flow, parcels}} adds a source, boundary_particles {region, name, particles: {type:
rebound|stick|escape}} says what a boundary does with them; after a run particles_fates tells
where they ended up, particles_track tracks them through a saved solution, and a scene_add
displayer with shape {type: particle_tracks} draws their paths. Wall erosion: particles.erosion
{law: dnv|oka|finnie, material, restitution: boundary|grant_tabakoff} in particles_set, and
boundary_erosion {region, name, erosion: {law, material} or {off: true}} for one wall; droplets:
an injector with a liquid (injector_set with liquid {name: Water, ...}), particles.breakup
{model: tab|kh_rt} and particles.evaporation {vapour_scalar}; particles_fates then reports the
erosion and thinning per wall and the evaporated mass, and scenes show Erosion rate, Wall
thinning rate, Sauter mean diameter and Evaporation rate. DEM (colliding spheres, transient
runs): particles.dem {particles, wall: contact materials {young, poisson, restitution, friction,
rolling}, time_step, dry, voidage} in particles_set; an injector shape {type: fill, min, max,
settle} fills a box with a packed bed, an injector's material is its particles' own, and
boundary_dem {region, name, material} gives one wall its own; particles_fates then reports the
contacts, coordination number, kinetic energy and wall forces, and dem.csv in the run folder
holds them for every time step.
Liquid films on walls (finite-volume, one fluid): boundary_film {region, name, film:
{initial_thickness}} solves a water film on a no-slip wall (film: null takes it off), film_set
{physics, film: {liquid, density, walls, feeds: [{boundary, mass_flow}], courant, settle_steps}}
sets its liquid and the liquid fed in over the film's edges with another boundary; droplets that
reach a film wall join the film (boundary_particles {particles: {type: film}}, the default
there), and particles.impingement {model: bai_gosman} in particles_set lets them stick, rebound,
spread or splash. Scenes show Film thickness, Film velocity, Film mass per area and Film
deposition rate on the walls; the run notes give the film's mass per wall, the liquid deposited
and fed, and what left at the film's edges. Film heat, evaporation and icing (need energy_set):
film_heat {physics, heat: {conductivity}} solves the film's temperature with the walls' thermal
conditions and the gas; film_evaporation {physics, evaporation: {relative_humidity}} evaporates
it (into the gas's H2O when the species mixture has it); film_icing {physics, icing: {salinity,
airspeed, duration}} freezes it by the Messinger balance (salinity 35 for sea spray); null takes
each off; boundary_film {film: {initial_ice}} gives a wall ice at the start. Scenes show Film
surface temperature, Film evaporation rate, Ice thickness, Ice mass per area and Freezing
fraction; the run notes give the heat budget, evaporated mass and ice per wall.
Bubbles, drops or sand moving with a velocity of their own (Eulerian multiphase, the two-fluid
model; finite-volume, transient, one fluid with gravity): eulerian_set {physics, eulerian:
{phases: [{name, material: {type: bubbles, gas: air} or {type: material, material} or {type:
particles, name, density}, diameter, initial}]}} switches it on (eulerian: null off); the drag,
lift, virtual mass, turbulent dispersion, wall lubrication and bubble-induced turbulence are
chosen from what the phases are, and eulerian_interaction {physics, phase, interaction: {drag:
{type: tomiyama}}} sets one (models left out stay automatic). boundary_eulerian {region, name,
eulerian: {type: inflow, phases: [{phase, fraction, velocity}]} or {type: degassing}} says what
an inlet brings in, or lets a top wall release the gas. Scenes show Volume fraction of <phase>,
Velocity of <phase>, Slip velocity and Interphase drag force; the run notes give each phase's
mass balance and the gas hold-up. Second round: eulerian_population {physics, population:
{classes, breakup: {type: luo_svendsen}, coalescence: {type: prince_blanch}, dissipation_floor}}
lets the bubble sizes change (size classes; null off; Scenes show Sauter mean diameter and
Interfacial area density), eulerian_expansion {physics, enabled} makes the gas an ideal gas at the
local pressure, and with the physics' energy equation each phase has a temperature (Temperature of
<phase>, Interphase heat transfer) exchanged by Ranz-Marshall (eulerian_heat {physics, heat});
phases take temperature, thermal {specific_heat, conductivity} and inflows take temperature and
diameter.
Far-field noise: acoustics_set {acoustics: {method: fwh|curle, max_frequency}}, acoustics_source
{name, source: {type: walls, surfaces: [\"<part>/*\"]} or a permeable sphere, cylinder or box round
the part and its wake}, acoustics_receiver {name, receiver: {type: point|line|arc|sphere, ...}};
run transient on the finite-volume solver, then acoustics_compute, acoustics_spectrum {microphone}
(narrow band, third octaves, dB(A)) and acoustics_signal; advice_list checks the time step,
recording and cells against max_frequency.
Paths: a relative path starts in the working folder (a headless server's is the one its client chose,
often one nobody can write to) or, once the case has a file, in that file's folder; the default
results folder `out` is relative too. Give absolute paths to geometry_import, case_open, case_save
and case_set {out}. case_save writes the case so a person can open it in FluidCraft Studio.
Validated range (say plainly when a result lies outside it): laminar flow at Re 20 to 100 (cylinder
drag within 2 % at 40 cells per diameter, sphere +3 % at 20), natural convection, turbulent heat
transfer on plates and in channels, shock pressures of the density-based solver (within 1 %). Partial:
RANS (flat-plate skin friction within 5 %, but separated, transitional and buoyant flow miss parts of
the measurements), and the lattice from Re 500 000 on, with the law of the wall (a car-like body on 32
cells: drag 10 % and lift 43 % too low). Weak: turbulent flow on the lattice below that (LES, on by
itself) is qualitative only: a sphere at Re 1000 on 16 cells per diameter gives C_D about 0.75 against
0.44. Not validated yet: ship resistance, moving bodies, LES and DES on the finite-volume solver, and
the newer models (particles, radiation, porous and rotating zones, FSI).
VALIDATION.md in the FluidCraft repository has every case and miss, for people.";

/// What the `wind_tunnel` prompt asks of the agent once the person's part, speed and fluid are
/// named above it.
const WIND_TUNNEL_STEPS: &str = "\
1. Import the part, by its absolute path: for an STL file geometry_import {path: the file above, \
unit?}; for a 3MF or STEP file geometry_import {files: [{path: the file above}]} (those carry \
their own unit). A unit \
not given is guessed (mm for a part larger than 20 of the file's units, else m): say which one \
the result used, and check the part's size with the person if it looks wrong. If the import \
fails, tell the person why in plain words and stop.
2. Set the case up with case_set {speed (m/s), fluid, cells: 24}, then read case_get: its issues \
(errors stop a run), the memory, the Reynolds number and the Mach number it derives. The flow \
goes along +x. Start coarse (cells 16 to 32): memory grows with cells cubed.
3. Before the first run ask the advisor: advice_list. Its verdict counts the issues of case_get \
too. Tell the person where the case stands on the validity ladder (cannot run, against best \
practice, ready to run, valid, verified) and what the next step is. Explain each piece of advice \
in plain words: what it means for this part, why it matters, and the published guideline it \
comes from. Then fix or ask. When the advice (or an issue of case_get) carries a fix {command, \
params} that follows from what the person asked for, apply it (call the \
command's tool, dots as underscores: stopping.add is stopping_add) and say what changed; when \
it changes what is simulated, or costs much more time or memory, ask first. Call advice_list \
again until nothing is open or what stays is deliberate. Accept a deviation only when the \
person says it is deliberate, with advice_accept {rule, node, reason} and their reason; never \
to lift the case up the ladder.
4. Explain each choice as you make it (speed, fluid, resolution, solver, stopping), in a \
sentence the person can follow without CFD background.
5. Run coarse first: run_start, then run_status {wait_s: 50, until_end: true}, again while the \
state is running, until it is finished, stopped or failed (failed: run_log says why; tell the \
person, fix it and run again). One call waits for the run to end, up to 50 s: do not poll without \
until_end, as every answer is long. Read the coarse result before you refine anything.
6. Read the forces: report_compute (the values in words, with units) and report_get (each \
report's latest value and its mean over the last quarter of the run). Give the drag force and \
coefficient (lift when it matters), say which reference area and speed the coefficient uses, \
and look at the flow with scene_render {plane: xz} and at the plots with plot_render {name} (the \
residuals and the forces).
7. Ask the advisor again: advice_list. After a finished run it adds the run checks: residual \
drop, settled forces, wall y+ (finite-volume RANS runs), and whether a grid study gives the \
numerical uncertainty. Fix or \
ask as in step 3. When it calls for a finer grid, say what it costs in time and memory before \
you run it (each grid about 1.4 times finer than the last).
8. Say how far the result can be trusted: where the case stands on the ladder and the next step; \
that a coarse run is a first look, not a number to hand over; plainly, when the case lies \
outside what FluidCraft has validated (the Validated range in the server's instructions; \
VALIDATION.md in the FluidCraft repository is for people); and that FluidCraft is alpha software, \
not for safety-critical decisions. Offer case_save {path: an absolute path} so the person can open \
the case in FluidCraft Studio.";

/// The `check_case` prompt: the advisor on the open case, fixes only with the person's say.
const CHECK_CASE: &str = "\
Review the case that is open in FluidCraft against best practice, and explain what you find to \
the person in plain words. Change nothing until the person has agreed.
1. case_check: whether the case can run (can_run, next_step) and its own problems, errors \
first (an error stops a run). A case with no part yet says so: ask the person for the part file \
(geometry_import) instead of guessing.
2. advice_list. Start with its verdict: where the case stands on the validity ladder (cannot \
run, against best practice, ready to run, valid, verified) and what the next step is; the \
verdict counts case_check's problems too, but the advice itself holds only the best-practice \
advice. Then go through it: for each piece say in plain words what it means for this case, why \
it matters (its why) and the published guideline it follows (its source: ITTC, ERCOFTAC, COST \
732, NASA TMR, …). Say which deviations are already accepted, with the reasons recorded.
3. Propose the fixes as commands. For a problem or a piece of advice with a fix, say what the \
fix does and show it as {command, params}; its tool is the command with dots as underscores \
(stopping.add is stopping_add). Where there is no fix, say what the person could change.
4. Ask which fixes the person wants, and apply only those: call the fix's tool with its params, \
then case_check and advice_list again and say what changed. When the person wants to keep a \
deviation from the advice, record it with advice_accept {rule, node, reason} and their reason, \
never your own; advice_revoke takes it back. Only advice can be accepted: the case's own errors \
have to be fixed.
5. When the latest run belongs to the setup as it is (run_checked is true), advice_list also \
holds the run checks: residual drop, settled forces, wall y+ (finite-volume RANS runs). Include \
them. Without a run, say that these are checked once the case has run.";

/// The `explain_results` prompt: a run's numbers and pictures, the run checks, and the limits.
const EXPLAIN_RESULTS: &str = "\
Explain the results of the latest FluidCraft run to the person in plain words, and say how far \
they can be trusted. The person may know little CFD: give every number with its unit and say \
what it means.
1. run_status: say how the run ended (finished, stopped or failed, and why). If it is still \
going, wait with run_status {wait_s: 50, until_end: true}, again while the state is running. If \
it failed, run_log tells why: explain that and stop. In a case opened again nothing has run in this session: run_status then says so, and the \
reports and plots read the case's newest stored run.
2. Read the numbers: report_get (each report's latest value and its mean, minimum and maximum \
over the last quarter of the run) and report_compute (the same in words). Give the forces and \
coefficients with their units, name the reference area and speed the coefficients use, and say \
which values have settled (the last quarter's mean against its spread) and which still move.
3. Look at the pictures: plot_render {name} for the residuals and the forces (the plots are \
listed in case_get, under monitors) and scene_render {plane: xz} for the flow past the part. \
Describe what they show: whether the residuals fell and levelled off, whether the forces \
settled, where the flow separates and where the wake lies.
4. Run the advisor's checks on the run: advice_list. They cover the residual drop, whether the \
forces settled, wall y+ against the wall treatment (finite-volume RANS runs), and whether a \
grid study gives the numerical uncertainty. Explain each in plain words: what it found, why it \
matters (its why) and its source. They count only while the setup is as it was at the run: when \
run_checked is false, the setup changed since the run, nothing has run in this session, or the \
run was stopped before its result had settled (run_more goes on with it); the verdict's next step \
says which. Tell the person, and what brings the checks back.
5. Say where the case stands on the validity ladder (cannot run, against best practice, ready \
to run, valid, verified) and what the next step is.
6. Close with the limits, plainly: what the resolution allows (a coarse run is a first look), \
what the advisor still flags, whether the case lies outside what FluidCraft has validated (the \
Validated range in the server's instructions; VALIDATION.md in the FluidCraft repository lists \
the validated cases, for people), and that FluidCraft is alpha software, not for \
safety-critical decisions. Never present a number as more certain than \
the ladder says; the next step on the ladder is what would make it so.";

fn tool_name(id: &str) -> String {
    id.replace('.', "_")
}

// ---------------------------------------------------------------- tool names

/// The command a tool name stands for: the name with `_` in place of `.` (`case_set`), or the
/// command's id with its dot (`case.set`), as the advisor's fixes and the journal write it.
fn find_command(name: &str) -> Option<&'static CommandSpec> {
    let name = name.trim();
    let underscored = tool_name(name);
    registry().iter().find(|c| c.id == name || tool_name(c.id) == underscored)
}

/// How many single-character edits turn `a` into `b`.
fn edit_distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let above = row[j + 1];
            row[j + 1] = (diagonal + usize::from(ca != *cb)).min(row[j] + 1).min(above + 1);
            diagonal = above;
        }
    }
    row[b.len()]
}

/// The tools a wrong name may have meant, the closest first: those a few typos away, else the
/// ones of its family (`stopping_remove` → `stopping_add`, ...), else the ones that share a word.
fn similar_tools(name: &str) -> Vec<String> {
    let wanted = tool_name(name.trim()).to_lowercase();
    let mut scored: Vec<(usize, String)> = registry().iter().map(|c| tool_name(c.id)).chain(std::iter::once("tool_schema".to_string())).map(|n| (edit_distance(&wanted, &n), n)).collect();
    scored.sort();
    let best = scored.first().map_or(0, |s| s.0);
    let limit = (wanted.chars().count() / 3).clamp(2, 3);
    let words: Vec<&str> = wanted.split('_').filter(|w| !w.is_empty()).collect();
    let family = words.first().copied().unwrap_or_default();
    let near: Vec<&(usize, String)> = scored.iter().filter(|(d, _)| *d <= limit && *d <= best + 1).collect();
    let near = if near.is_empty() { scored.iter().filter(|(_, n)| n.split('_').next() == Some(family) && n != "tool_schema").collect() } else { near };
    let near = if near.is_empty() { scored.iter().filter(|(_, n)| n != "tool_schema" && n.split('_').any(|w| w.len() >= 4 && words.contains(&w))).collect() } else { near };
    near.into_iter().take(5).map(|(_, n)| n.clone()).collect()
}

/// The error for a tool name that is none, with the names it may have meant.
fn unknown_tool(name: &str) -> String {
    match similar_tools(name).as_slice() {
        [] => format!("no tool `{name}`: the tool list has every tool's name"),
        [one] => format!("no tool `{name}`: did you mean `{one}`?"),
        many => format!("no tool `{name}`: did you mean one of {}?", many.iter().map(|n| format!("`{n}`")).collect::<Vec<_>>().join(", ")),
    }
}

// ---------------------------------------------------------------- parameters

/// The definition a property's schema names: a `$ref`, or `anyOf` of one and null.
fn deref_def<'a>(schema: &'a Value, defs: &'a JsonObject) -> Option<&'a Value> {
    if let Some(r) = schema.get("$ref").and_then(Value::as_str) {
        return defs.get(r.rsplit('/').next()?);
    }
    let alts = ["anyOf", "oneOf", "allOf"].into_iter().find_map(|k| schema.get(k)?.as_array())?;
    let mut live = alts.iter().filter(|a| !is_null_schema(a));
    let only = live.next()?;
    if live.next().is_some() {
        return None;
    }
    deref_def(only, defs)
}

/// The tag of a tagged enum's definition (the field every variant sets to a constant) and its
/// values, else `None`.
fn tag_of(def: &Value) -> Option<(String, Vec<String>)> {
    let alts = ["oneOf", "anyOf"].into_iter().find_map(|k| def.get(k)?.as_array())?;
    let first = alts.first()?.get("properties")?.as_object()?;
    first.keys().find_map(|field| {
        let values: Option<Vec<String>> = alts.iter().map(|alt| alt.get("properties")?.get(field)?.get("const")?.as_str().map(String::from)).collect();
        Some((field.clone(), values?))
    })
}

/// Names in backticks, cut after `max`.
fn name_list<S: AsRef<str>>(names: &[S], max: usize) -> String {
    let text = names.iter().take(max).map(|n| format!("`{}`", n.as_ref())).collect::<Vec<_>>().join(", ");
    if names.len() > max {
        format!("{text} and {} more", names.len() - max)
    } else {
        text
    }
}

/// What a definition is: a tagged enum (its tag and values) or a struct (its fields).
fn describe_shape(name: &str, def: &Value) -> Option<String> {
    if let Some((tag, values)) = tag_of(def) {
        return Some(format!("{name} is an object whose `{tag}` is one of {}", name_list(&values, 24)));
    }
    let fields: Vec<&String> = def.get("properties")?.as_object()?.keys().collect();
    if fields.is_empty() {
        return None;
    }
    let required: Vec<&str> = def.get("required").and_then(Value::as_array).map(|r| r.iter().filter_map(Value::as_str).collect()).unwrap_or_default();
    let mut text = format!("{name} is an object with the fields {}", name_list(&fields, 16));
    if !required.is_empty() {
        text = format!("{text} (required: {})", name_list(&required, 8));
    }
    Some(text)
}

/// The expected shape of what a parameter error is about, when it can be told cheaply from the
/// tool's schema: the type the error names (`expected struct StartSet`, `expected internally
/// tagged enum SolverMethod`), or, for `missing field `type``, the one parameter that was given
/// as an object without it and is a tagged enum with that tag.
fn shape_hint(schema: &Value, params: &Value, rest: &str) -> Option<String> {
    let defs = ["$defs", "definitions"].into_iter().find_map(|k| schema.get(k)?.as_object())?;
    let named = ["struct ", "enum "].into_iter().find_map(|kind| {
        let at = rest.rfind(kind)?;
        let name: String = rest[at + kind.len()..].chars().take_while(|c| c.is_alphanumeric() || *c == '_').collect();
        defs.get(&name).map(|def| (name, def))
    });
    if let Some((name, def)) = named {
        return describe_shape(&name, def);
    }
    let field = rest.strip_prefix("missing field `")?.split('`').next()?;
    let mut found = schema.get("properties")?.as_object()?.iter().filter_map(|(param, p)| {
        params.get(param)?.as_object().filter(|given| !given.contains_key(field))?;
        let (tag, values) = tag_of(deref_def(p, defs)?)?;
        (tag == field).then(|| format!("`{param}` is an object whose `{tag}` is one of {}", name_list(&values, 24)))
    });
    let hint = found.next()?;
    found.next().is_none().then_some(hint)
}

/// How serde words a value that does not fit what it is read as, as opposed to the words of a
/// command that refuses what it was given (`object.patch: nothing at ...`).
const SERDE_WORDS: [&str; 8] = ["invalid type", "invalid value", "invalid length", "missing field", "unknown field", "unknown variant", "duplicate field", "did not match any variant"];

/// The command whose parameters a `bad_params` message is about, the parameters it was given and
/// the message without the command's name: the command itself (`case.set: invalid type: ...`),
/// or a step of a batch, which fails in the same words behind the step (`step 1 of 2 (case.set)
/// failed, so nothing changed: case.set: invalid type: ...`).
fn bad_params_of<'a>(c: &'static CommandSpec, params: &'a Value, message: &'a str) -> Option<(&'static CommandSpec, &'a Value, &'a str)> {
    if let Some(rest) = message.strip_prefix(c.id).and_then(|m| m.strip_prefix(": ")) {
        return Some((c, params, rest));
    }
    if c.id != "case.batch" {
        return None;
    }
    let (number, step) = message.strip_prefix("step ")?.split_once(" of ")?;
    let (name, failed) = step.split_once(" (")?.1.split_once(") failed, so nothing changed: ")?;
    let command = find_command(name)?;
    let rest = failed.strip_prefix(command.id)?.strip_prefix(": ")?;
    let given = params.get("commands")?.get(number.parse::<usize>().ok()?.checked_sub(1)?)?.get("params")?;
    Some((command, given, rest))
}

/// A command that rejects its parameters says so in serde's words (`case.set: invalid type: string
/// "freestream", expected struct StartSet`), which do not tell what the parameter should be. The
/// message then goes on with the expected shape, when that can be named, and always ends with
/// where the full schema is (once: not when the message says so already). Other errors are left
/// as they are.
fn explain_bad_params(c: &'static CommandSpec, params: &Value, error: &mut Value) {
    if error.get("code").and_then(Value::as_str) != Some("bad_params") {
        return;
    }
    let Some(message) = error.get("message").and_then(Value::as_str) else { return };
    let Some((command, given, rest)) = bad_params_of(c, params, message) else { return };
    if message.contains("tool_schema") || !SERDE_WORDS.iter().any(|w| rest.contains(w)) {
        return;
    }
    let mut text = message.to_string();
    if let Some(shape) = shape_hint(command.input_schema(), given, rest) {
        text = format!("{text}; {shape}");
    }
    error["message"] = json!(format!("{text}; see tool_schema {{tool: \"{}\"}} for the full schema", tool_name(command.id)));
}

/// What the schemas a value may follow let it be.
#[derive(Default)]
struct Kinds {
    /// Any text is valid.
    string: bool,
    /// Only these texts are (`"all"` where an object is valid too).
    texts: Vec<String>,
    object: bool,
    array: bool,
    /// Anything goes: a schema that says nothing.
    open: bool,
}

/// Adds what one schema (not its alternatives) lets a value be to `kinds`.
fn add_kinds(node: &Value, kinds: &mut Kinds) {
    let Some(m) = node.as_object() else {
        kinds.open |= node.as_bool().unwrap_or(false);
        return;
    };
    const SAYING: [&str; 11] = ["type", "enum", "const", "oneOf", "anyOf", "allOf", "properties", "additionalProperties", "items", "prefixItems", "not"];
    if !SAYING.iter().any(|k| m.contains_key(*k)) {
        kinds.open = true;
        return;
    }
    let fixed: Vec<&str> = m.get("const").into_iter().chain(m.get("enum").and_then(Value::as_array).into_iter().flatten()).filter_map(Value::as_str).collect();
    let mut note = |t: &str| match t {
        "string" => kinds.string |= fixed.is_empty(),
        "object" => kinds.object = true,
        "array" => kinds.array = true,
        _ => {}
    };
    match m.get("type") {
        Some(Value::String(t)) => note(t),
        Some(Value::Array(ts)) => ts.iter().filter_map(Value::as_str).for_each(note),
        _ => {}
    }
    kinds.object |= m.contains_key("properties");
    kinds.array |= m.contains_key("items") || m.contains_key("prefixItems");
    kinds.texts.extend(fixed.iter().map(|t| (*t).to_string()));
}

/// The schemas a schema stands for: itself and its alternatives, with `$ref`s followed.
fn expand<'a>(schema: &'a Value, defs: &'a JsonObject, out: &mut Vec<&'a Value>, depth: usize) {
    if depth > 8 {
        return;
    }
    let Some(m) = schema.as_object() else {
        out.push(schema);
        return;
    };
    if let Some(def) = m.get("$ref").and_then(Value::as_str).and_then(|r| defs.get(r.rsplit('/').next()?)) {
        expand(def, defs, out, depth + 1);
        return;
    }
    out.push(schema);
    for alt in ["oneOf", "anyOf", "allOf"].into_iter().filter_map(|k| m.get(k)?.as_array()).flatten() {
        expand(alt, defs, out, depth + 1);
    }
}

/// Agents often send a nested object or array as a string of JSON (`method: "{\"method\":
/// \"fv_density\"}"`). Where the schema of a value takes an object or an array and no string (or
/// only some texts, and this is not one of them), a string that parses as one is replaced by it,
/// at any depth. A string where a string is valid stays a string.
fn parse_json_strings<'a>(value: &mut Value, schemas: &[&'a Value], defs: &'a JsonObject, depth: usize) {
    if depth > 12 || schemas.is_empty() {
        return;
    }
    match value {
        Value::String(text) => {
            let mut kinds = Kinds::default();
            schemas.iter().for_each(|s| add_kinds(s, &mut kinds));
            let text = text.trim();
            if kinds.string || kinds.open || kinds.texts.iter().any(|t| t == text) {
                return;
            }
            let parsed = match text.chars().next() {
                Some('{') if kinds.object => serde_json::from_str::<Value>(text).ok(),
                Some('[') if kinds.array => serde_json::from_str::<Value>(text).ok(),
                _ => None,
            };
            if let Some(parsed) = parsed {
                *value = parsed;
                parse_json_strings(value, schemas, defs, depth + 1);
            }
        }
        Value::Object(map) => {
            for (key, child) in map.iter_mut() {
                let mut found = vec![];
                for schema in schemas.iter().filter_map(|s| s.as_object()) {
                    match schema.get("properties").and_then(|p| p.get(key.as_str())) {
                        Some(p) => expand(p, defs, &mut found, 0),
                        None => {
                            if let Some(extra) = schema.get("additionalProperties").filter(|e| e.is_object()) {
                                expand(extra, defs, &mut found, 0);
                            }
                        }
                    }
                }
                parse_json_strings(child, &found, defs, depth + 1);
            }
        }
        Value::Array(items) => {
            for (i, child) in items.iter_mut().enumerate() {
                let mut found = vec![];
                for schema in schemas.iter().filter_map(|s| s.as_object()) {
                    if let Some(item) = schema.get("prefixItems").and_then(|p| p.get(i)).or_else(|| schema.get("items")) {
                        expand(item, defs, &mut found, 0);
                    }
                }
                parse_json_strings(child, &found, defs, depth + 1);
            }
        }
        _ => {}
    }
}

/// `parse_json_strings` for the parameters of a command.
fn parse_nested_json(c: &CommandSpec, params: &mut Value) {
    let schema = c.input_schema();
    let none = JsonObject::new();
    let defs = ["$defs", "definitions"].into_iter().find_map(|k| schema.get(k)?.as_object()).unwrap_or(&none);
    let mut roots = vec![];
    expand(schema, defs, &mut roots, 0);
    parse_json_strings(params, &roots, defs, 0);
    // the parameters of a batch's steps are any value to its schema: the step's command knows them
    if c.id == "case.batch" {
        for step in params.get_mut("commands").and_then(Value::as_array_mut).into_iter().flatten() {
            if let (Some(command), Some(given)) = (step.get("command").and_then(Value::as_str).and_then(find_command), step.get_mut("params")) {
                parse_nested_json(command, given);
            }
        }
    }
}

// ---------------------------------------------------------------- working folder

/// Whether a file can be made in `dir`.
fn can_write_in(dir: &Path) -> bool {
    let probe = dir.join(format!(".fluidcraft-write-test-{}", std::process::id()));
    let made = std::fs::OpenOptions::new().write(true).create_new(true).open(&probe).is_ok();
    if made {
        let _ = std::fs::remove_file(&probe);
    }
    made
}

/// The user's home folder: `HOME`, or `USERPROFILE` on Windows.
fn home_folder() -> Option<PathBuf> {
    let names: &[&str] = if cfg!(windows) { &["USERPROFILE", "HOME"] } else { &["HOME"] };
    names.iter().find_map(|n| std::env::var_os(n).filter(|v| !v.is_empty()).map(PathBuf::from)).filter(|p| p.is_absolute())
}

/// A client starts a server in a folder of its own choosing (Claude Desktop on macOS: `/`), where
/// the default results folder `out` and a relative path to `case_save` cannot be made. When `cwd`
/// takes no file, the folder to work in instead is `FluidCraft` in the user's home, made if it
/// is not there (`Ok(Some)`); `Ok(None)` when `cwd` is fine; the reason as an error when neither is.
fn working_folder(cwd: Option<&Path>, home: Option<&Path>, writable: impl Fn(&Path) -> bool) -> Result<Option<PathBuf>, String> {
    if cwd.is_some_and(&writable) {
        return Ok(None);
    }
    let was = cwd.map_or_else(|| "the working folder".to_string(), |d| format!("the working folder {}", d.display()));
    let Some(home) = home else {
        return Err(format!("{was} cannot be written to, and there is no home folder (HOME) to work in instead"));
    };
    let folder = home.join("FluidCraft");
    std::fs::create_dir_all(&folder).map_err(|e| format!("{was} cannot be written to, and {} could not be made: {e}", folder.display()))?;
    if !writable(&folder) {
        return Err(format!("{was} cannot be written to, and nor can {}", folder.display()));
    }
    Ok(Some(folder))
}

/// At start-up of the headless server: moves to `~/FluidCraft` when the working folder takes no
/// files, and says so on stderr.
fn work_in_a_writable_folder() {
    let cwd = std::env::current_dir().ok();
    match working_folder(cwd.as_deref(), home_folder().as_deref(), can_write_in) {
        Ok(None) => {}
        Ok(Some(folder)) => match std::env::set_current_dir(&folder) {
            Ok(()) => eprintln!("fluidcraft-mcp: the working folder {} cannot be written to; working in {} instead", cwd.map_or_else(|| "(unknown)".into(), |d| d.display().to_string()), folder.display()),
            Err(e) => eprintln!("fluidcraft-mcp: could not move to {}: {e}", folder.display()),
        },
        Err(e) => eprintln!("fluidcraft-mcp: {e}"),
    }
}

/// `session.info` of the headless server also says where relative paths start.
fn add_working_folder(info: &mut Value) {
    if let (Some(map), Ok(folder)) = (info.as_object_mut(), std::env::current_dir()) {
        map.insert("working_folder".into(), json!(folder.display().to_string()));
    }
}

/// Where commands run.
#[derive(Clone)]
enum Backend {
    /// The server's own session, no window.
    Headless(Arc<Mutex<Session>>),
    /// A running FluidCraft Studio, through its control channel (a fresh connection per call,
    /// so a long `run_status` wait does not hold up other calls).
    Studio { port: u16 },
}

#[derive(Clone)]
struct FluidCraft {
    backend: Backend,
    /// Send every tool's full input schema in the tool list (`--full-schemas`), not the compact one.
    full_schemas: bool,
    /// List only the core tools (`--toolset core`); every command stays reachable through `command_call`.
    core: bool,
}

fn result(json_v: Value, images: Vec<String>) -> CallToolResult {
    let mut content = vec![ContentBlock::text(serde_json::to_string_pretty(&json_v).unwrap_or_default())];
    for png in images {
        content.push(ContentBlock::image(png, "image/png"));
    }
    CallToolResult::success(content)
}

fn failure(e: Value) -> CallToolResult {
    CallToolResult::error(vec![ContentBlock::text(serde_json::to_string_pretty(&json!({"error": e})).unwrap_or_default())])
}

/// The failure of command `id`, which ends with where the schema is when its parameters were bad.
fn command_failure(id: &str, params: &Value, mut error: Value) -> CallToolResult {
    if let Some(c) = find_command(id) {
        explain_bad_params(c, params, &mut error);
    }
    failure(error)
}

impl FluidCraft {
    fn call(&self, id: &str, params: Value) -> CallToolResult {
        match &self.backend {
            Backend::Headless(s) => self.call_headless(s, id, params),
            Backend::Studio { port } => {
                let mut c = match Client::connect(Some(*port)) {
                    Ok(c) => c,
                    Err(e) => return failure(json!({"code": "state", "message": format!("{e}. Is FluidCraft Studio still open? Restart this MCP server to work headless instead.")})),
                };
                match c.call("engine.execute", json!({"command": id, "params": params})) {
                    Ok(r) => result(r["json"].clone(), r["images"].as_array().map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect()).unwrap_or_default()),
                    Err(e) => command_failure(id, &params, e),
                }
            }
        }
    }

    /// Run one command on the own session. A `run.status` with `wait_s` waits without
    /// holding the session, so other calls (run.stop) are not held up.
    fn call_headless(&self, session: &Arc<Mutex<Session>>, id: &str, mut params: Value) -> CallToolResult {
        if id == "run.status" {
            if let Some(w) = params.get("wait_s").and_then(Value::as_f64) {
                let until_end = params.get("until_end").and_then(Value::as_bool).unwrap_or(false);
                let watch = lock(session).run.as_ref().map(|r| r.watch());
                if let Some(watch) = watch {
                    fluidcraft_api::wait(&watch, w, until_end);
                }
                if let Some(o) = params.as_object_mut() {
                    o.remove("wait_s");
                    o.remove("until_end");
                }
            }
        }
        let given = params.clone();
        let outcome = execute(&mut lock(session), id, params);
        match outcome {
            Ok(mut o) => {
                if id == "session.info" {
                    add_working_folder(&mut o.json);
                }
                result(o.json, o.images.iter().map(|p| base64::engine::general_purpose::STANDARD.encode(&p.bytes)).collect())
            }
            Err(e) => command_failure(id, &given, json!(e)),
        }
    }
}

/// A definition (or an object written inline) of at most this many characters of JSON, with no
/// `$ref` inside, is repeated in the compact schema of every tool that uses it; a bigger one is
/// left to `tool_schema`.
const INLINE_MAX: usize = 400;
/// The same for a string enum, which is cheap for what it tells: its values stay in the compact
/// schema, without the descriptions of the values, up to this many characters.
const ENUM_MAX: usize = 600;
/// A `default` longer than this is left out of the compact schema.
const DEFAULT_MAX: usize = 120;

fn json_len(v: &Value) -> usize {
    v.to_string().chars().count()
}

fn is_null_schema(v: &Value) -> bool {
    v.as_object().is_some_and(|m| m.len() == 1 && m.get("type").is_some_and(|t| t == "null"))
}

/// Whether a `$ref` occurs anywhere in `v`.
fn has_ref(v: &Value) -> bool {
    match v {
        Value::Object(m) => m.contains_key("$ref") || m.values().any(has_ref),
        Value::Array(a) => a.iter().any(has_ref),
        _ => false,
    }
}

/// The values of alternatives that are all string constants or string enums (a Rust enum of unit
/// variants), else `None`. The descriptions of the values are not kept: the values are all there.
fn string_values(alts: &[&Value]) -> Option<Vec<Value>> {
    let mut values = vec![];
    for a in alts {
        let a = a.as_object()?;
        if a.contains_key("properties") || a.contains_key("$ref") {
            return None;
        }
        match (a.get("const"), a.get("enum")) {
            (Some(c), _) if c.is_string() => values.push(c.clone()),
            (_, Some(Value::Array(e))) if e.iter().all(Value::is_string) => values.extend(e.iter().cloned()),
            _ => return None,
        }
    }
    (!values.is_empty()).then_some(values)
}

/// The values of a definition that is a string enum: `enum`, or `oneOf` or `anyOf` of string
/// constants.
fn def_string_values(def: &Value) -> Option<Vec<Value>> {
    let m = def.as_object()?;
    if m.contains_key("properties") || m.contains_key("$ref") {
        return None;
    }
    if m.contains_key("enum") {
        return string_values(&[def]);
    }
    let alts = ["oneOf", "anyOf"].into_iter().find_map(|k| m.get(k)?.as_array())?;
    string_values(&alts.iter().collect::<Vec<_>>())
}

/// Copies what a compact schema keeps of a schema that is not an object or a union: its type,
/// values, limits and a default that is short.
fn copy_scalars(from: &JsonObject, out: &mut JsonObject) {
    for k in ["type", "enum", "const", "minimum", "maximum", "minItems", "maxItems"] {
        if let Some(v) = from.get(k) {
            out.entry(k).or_insert_with(|| v.clone());
        }
    }
    if let Some(d) = from.get("default").filter(|d| json_len(d) <= DEFAULT_MAX) {
        out.insert("default".into(), d.clone());
    }
}

/// Makes a tool's input schema compact: what a client that sends every tool definition to the
/// model can afford. schemars repeats a definition in every tool that uses it (`$defs`), which put
/// the whole tool list at over a million characters; the compact schema is the top level (`type`,
/// `properties`, `required`) with, per property, its type, description, values, default and limits.
/// A `$ref` to a small definition is written out; to a string enum, as its values; to any other,
/// and a big inline object or union, as a bare type, and the property's description ends with where
/// the full schema is: `tool_schema {tool: "name"}`.
struct Compactor<'a> {
    defs: &'a JsonObject,
}

impl Compactor<'_> {
    fn def(&self, reference: &str) -> Option<&Value> {
        self.defs.get(reference.rsplit('/').next()?)
    }

    /// The JSON type of a schema, followed through `$ref`s and unions (an array when it has several).
    fn type_of(&self, v: &Value, depth: usize) -> Value {
        let Some(m) = v.as_object() else { return json!("object") };
        if let Some(t) = m.get("type") {
            return t.clone();
        }
        if let Some(d) = m.get("$ref").and_then(Value::as_str).and_then(|r| self.def(r)).filter(|_| depth < 8) {
            return self.type_of(d, depth + 1);
        }
        match m.get("const") {
            Some(Value::String(_)) => return json!("string"),
            Some(Value::Bool(_)) => return json!("boolean"),
            Some(Value::Number(n)) => return Value::String((if n.is_f64() { "number" } else { "integer" }).into()),
            _ => {}
        }
        if m.get("enum").and_then(Value::as_array).is_some_and(|e| e.iter().all(Value::is_string)) {
            return json!("string");
        }
        for k in ["oneOf", "anyOf", "allOf"] {
            let Some(alts) = m.get(k).and_then(Value::as_array).filter(|_| depth < 8) else { continue };
            let mut types: Vec<Value> = vec![];
            for a in alts {
                let t = self.type_of(a, depth + 1);
                for t in if let Value::Array(ts) = t { ts } else { vec![t] } {
                    if t != "null" && !types.contains(&t) {
                        types.push(t);
                    }
                }
            }
            match types.len() {
                0 => {}
                1 => return types.remove(0),
                _ => return Value::Array(types),
            }
        }
        json!("object")
    }

    /// What a `$ref` to a definition stands for in the compact schema.
    fn resolve(&self, reference: &str, lossy: &mut bool) -> JsonObject {
        let mut out = JsonObject::new();
        let Some(def) = self.def(reference) else {
            *lossy = true;
            out.insert("type".into(), json!("object"));
            return out;
        };
        if !has_ref(def) && json_len(def) <= INLINE_MAX {
            return self.compact(def, lossy);
        }
        // what is left is a type (or the values of an enum) with the definition's own description,
        // which the property's takes the place of when it has one
        if let Some(d) = def.get("description") {
            out.insert("description".into(), d.clone());
        }
        if let Some(values) = def_string_values(def) {
            let values = Value::Array(values);
            if json_len(&values) <= ENUM_MAX {
                // the values are all there, so nothing is cut that tool_schema would give
                out.insert("type".into(), json!("string"));
                out.insert("enum".into(), values);
                return out;
            }
        }
        *lossy = true;
        out.insert("type".into(), self.type_of(def, 0));
        out
    }

    /// The compact form of one schema. `lossy` is set when something is left out of it that
    /// `tool_schema` gives.
    fn compact(&self, v: &Value, lossy: &mut bool) -> JsonObject {
        let Some(m) = v.as_object() else { return JsonObject::new() };
        let description = m.get("description").cloned();
        if let Some(reference) = m.get("$ref").and_then(Value::as_str) {
            let mut out = self.resolve(reference, lossy);
            if let Some(d) = description {
                out.insert("description".into(), d);
            }
            copy_scalars(m, &mut out);
            return out;
        }
        let mut out = JsonObject::new();
        let mut union = None;
        let mut nullable = false;
        // a union: Option<T> is T or null; unit variants are a string enum; the rest stay a union
        if let Some((key, alts)) = ["oneOf", "anyOf", "allOf"].into_iter().find_map(|k| Some((k, m.get(k)?.as_array()?))) {
            let others: Vec<&Value> = alts.iter().filter(|a| !is_null_schema(a)).collect();
            nullable = others.len() != alts.len();
            if others.len() == 1 {
                out = self.compact(others[0], lossy);
                // it may be a union itself, and then null is one more alternative of it
                union = ["oneOf", "anyOf", "allOf"].into_iter().find(|k| out.contains_key(*k));
            } else if let Some(values) = string_values(&others) {
                out.insert("type".into(), json!("string"));
                out.insert("enum".into(), Value::Array(values));
            } else {
                out.insert(key.into(), Value::Array(others.iter().map(|a| Value::Object(self.compact(a, lossy))).collect()));
                union = Some(key);
            }
        }
        if let Some(d) = description {
            out.insert("description".into(), d);
        }
        copy_scalars(m, &mut out);
        if let Some(Value::Object(props)) = m.get("properties") {
            out.insert("properties".into(), Value::Object(props.iter().map(|(n, p)| (n.clone(), Value::Object(self.compact(p, lossy)))).collect()));
            if let Some(r) = m.get("required").filter(|r| r.as_array().is_some_and(|a| !a.is_empty())) {
                out.insert("required".into(), r.clone());
            }
        }
        if let Some(extra) = m.get("additionalProperties").filter(|e| e.is_object()) {
            out.insert("additionalProperties".into(), Value::Object(self.compact(extra, lossy)));
        }
        if let Some(items) = m.get("items") {
            out.insert("items".into(), Value::Object(self.compact(items, lossy)));
        }
        if let Some(Value::Array(prefix)) = m.get("prefixItems") {
            out.insert("prefixItems".into(), Value::Array(prefix.iter().map(|p| Value::Object(self.compact(p, lossy))).collect()));
        }
        // an object or a union that is still big is only a type
        let body: usize = out.iter().filter(|(k, _)| k.as_str() != "description").map(|(k, v)| k.chars().count() + json_len(v)).sum();
        if body > INLINE_MAX && (out.contains_key("properties") || union.is_some_and(|k| out.contains_key(k))) {
            *lossy = true;
            for k in ["properties", "required", "additionalProperties", "oneOf", "anyOf", "allOf"] {
                out.remove(k);
            }
            out.insert("type".into(), self.type_of(v, 0));
        }
        if nullable {
            match out.get("type").cloned() {
                Some(Value::String(t)) if t != "null" => {
                    out.insert("type".into(), json!([t, "null"]));
                }
                Some(Value::Array(mut ts)) if !ts.iter().any(|t| t == "null") => {
                    ts.push(json!("null"));
                    out.insert("type".into(), Value::Array(ts));
                }
                Some(_) => {}
                None => {
                    if let Some(Value::Array(alts)) = union.and_then(|k| out.get_mut(k)) {
                        alts.push(json!({"type": "null"}));
                    }
                }
            }
            // a null the schema allows stays allowed by the values
            if let Some(Value::Array(values)) = out.get_mut("enum") {
                if !values.contains(&Value::Null) {
                    values.push(Value::Null);
                }
            }
        }
        out
    }
}

/// A tool's compact input schema (see [`Compactor`]); `tool` is the name `tool_schema` is given
/// to read the full one.
fn compact_schema(tool: &str, schema: &JsonObject) -> JsonObject {
    let none = JsonObject::new();
    let defs = ["$defs", "definitions"].into_iter().find_map(|k| schema.get(k)?.as_object()).unwrap_or(&none);
    let compactor = Compactor { defs };
    let mut properties = JsonObject::new();
    for (name, p) in schema.get("properties").and_then(Value::as_object).into_iter().flatten() {
        let mut lossy = false;
        let mut property = compactor.compact(p, &mut lossy);
        if lossy {
            let hint = format!("Full schema: tool_schema {{tool: \"{tool}\"}}");
            let text = match property.get("description").and_then(Value::as_str).map(str::trim_end) {
                Some(d) if d.ends_with(['.', '!', '?']) => format!("{d} {hint}"),
                Some(d) if !d.is_empty() => format!("{d}. {hint}"),
                _ => hint,
            };
            property.insert("description".into(), json!(text));
        }
        properties.insert(name.clone(), Value::Object(property));
    }
    let mut out = JsonObject::new();
    out.insert("type".into(), json!("object"));
    out.insert("properties".into(), Value::Object(properties));
    if let Some(r) = schema.get("required").filter(|r| r.as_array().is_some_and(|a| !a.is_empty())) {
        out.insert("required".into(), r.clone());
    }
    out
}

/// The server's own tool: the full input schema of any tool, as the tool list gives only
/// compact ones. It is not a command, and needs no case.
fn tool_schema_tool() -> Tool {
    let schema = json!({
        "type": "object",
        "properties": {"tool": {"type": "string", "description": "The tool's name as the tool list gives it, for example physics_add."}},
        "required": ["tool"],
    });
    let schema = schema.as_object().cloned().unwrap_or_default();
    let mut ann = ToolAnnotations::new();
    ann.read_only_hint = Some(true);
    ann.destructive_hint = Some(false);
    ann.open_world_hint = Some(false);
    Tool::new(
        "tool_schema",
        "The full JSON Schema of one tool's input, with all its definitions ($defs). The tool list gives compact input schemas, which keep the name, type and description of every parameter but not what is inside an object: read this before filling in a parameter that is shown as an object with no properties, or whose description says \"Full schema: tool_schema {tool: ...}\".",
        schema,
    )
    .with_title("tool_schema")
    .with_annotations(ann)
}

/// The answer to `tool_schema {tool}`: the tool's input schema exactly as its command defines it
/// (with `$defs`), as compact JSON. An unknown tool is an invalid-params error.
fn tool_schema_result(arguments: Option<&JsonObject>) -> Result<CallToolResult, McpError> {
    let Some(name) = arguments.and_then(|a| a.get("tool")).and_then(Value::as_str).map(str::trim) else {
        return Err(McpError::invalid_params("tool_schema needs the argument `tool`: the name of a tool in the tool list, such as physics_add", None));
    };
    let schema = if name == "tool_schema" {
        Value::Object((*tool_schema_tool().input_schema).clone())
    } else if let Some(c) = find_command(name) {
        c.input_schema().clone()
    } else {
        return Err(McpError::invalid_params(format!("{} (tool_schema takes the name of a tool in the tool list, such as physics_add)", unknown_tool(name)), None));
    };
    Ok(CallToolResult::success(vec![ContentBlock::text(serde_json::to_string(&schema).unwrap_or_default())]))
}

/// The tool list: a tool for every command, with its input schema compact, or full when
/// `full_schemas`, and `tool_schema`.
fn tools(full_schemas: bool, core: bool) -> Vec<Tool> {
    let mut list: Vec<Tool> = registry()
        .iter()
        .filter(|c| !core || CORE_TOOLS.contains(&tool_name(c.id).as_str()))
        .map(|c| {
            let schema: JsonObject = match c.input_schema().clone() {
                Value::Object(m) => m,
                _ => JsonObject::new(),
            };
            let name = tool_name(c.id);
            let schema = if full_schemas {
                schema
            } else {
                compact_schema(&name, &schema)
            };
            let mut ann = ToolAnnotations::new();
            ann.read_only_hint = Some(c.read_only);
            ann.destructive_hint = Some(false);
            ann.open_world_hint = Some(false);
            Tool::new(name, c.summary.clone(), schema)
                .with_title(c.id)
                .with_annotations(ann)
        })
        .collect();
    list.push(tool_schema_tool());
    if core {
        list.push(command_search_tool());
        list.push(command_call_tool());
    }
    list
}

/// The tools the core tool list (`--toolset core`) carries: the whole basic loop of opening or
/// making a case, importing a part, checking it with the advisor, running, reading the results and
/// exporting them. Any other command is reached with `command_call`.
const CORE_TOOLS: [&str; 34] = [
    "session_info",
    "case_new",
    "case_open",
    "case_save",
    "case_get",
    "case_set",
    "case_level",
    "case_check",
    "case_undo",
    "case_batch",
    "geometry_import",
    "parts_list",
    "solver_set",
    "physics_set",
    "stopping_add",
    "report_add",
    "advice_list",
    "advice_accept",
    "run_preflight",
    "run_start",
    "run_status",
    "run_stop",
    "run_log",
    "report_get",
    "report_compute",
    "report_html",
    "plot_render",
    "plot_export",
    "scene_render",
    "results_list",
    "export_results",
    "export_forces",
    "export_vtk",
    "help_glossary",
];

fn server_tool(name: &str, description: &str, schema: Value, read_only: bool) -> Tool {
    let mut ann = ToolAnnotations::new();
    ann.read_only_hint = Some(read_only);
    ann.destructive_hint = Some(false);
    ann.open_world_hint = Some(false);
    Tool::new(
        name.to_string(),
        description.to_string(),
        schema.as_object().cloned().unwrap_or_default(),
    )
    .with_title(name.to_string())
    .with_annotations(ann)
}

/// The server's own tool of the core list: call any command by its name.
fn command_call_tool() -> Tool {
    server_tool(
        "command_call",
        "Call any FluidCraft command by name, with its parameters: command_call {command: \"physics_add\", params: {...}}. The name is a tool name (dots may be written as underscores or dots). This reaches every command, also those this short tool list does not carry; find one with command_search {query} and read its input schema with tool_schema {tool} before filling in params. The result is the command's own.",
        json!({
            "type": "object",
            "properties": {
                "command": {"type": "string", "description": "The command's name, for example physics_add or boundary_set."},
                "params": {"type": "object", "description": "The command's parameters, as tool_schema {tool: command} gives them; {} when it has none."},
            },
            "required": ["command"],
        }),
        false,
    )
}

/// The server's own tool of the core list: find commands by a word of their name or summary.
fn command_search_tool() -> Tool {
    server_tool(
        "command_search",
        "Find commands (for command_call) by a word of their name or description: command_search {query: \"boundary\"} lists the matching commands with a short summary, at most 25. An empty query lists the first 25 commands.",
        json!({
            "type": "object",
            "properties": {"query": {"type": "string", "description": "One or more words; a command must contain all of them in its name or summary (case does not matter)."}},
        }),
        true,
    )
}

/// The answer to `command_search {query}`.
fn command_search_result(arguments: Option<&JsonObject>) -> CallToolResult {
    let query = arguments
        .and_then(|a| a.get("query"))
        .and_then(Value::as_str)
        .unwrap_or("")
        .to_lowercase();
    let words: Vec<&str> = query.split_whitespace().collect();
    let mut hits: Vec<&CommandSpec> = registry()
        .iter()
        .filter(|c| {
            let hay = format!("{} {} {}", c.id, tool_name(c.id), c.summary).to_lowercase();
            words.iter().all(|w| hay.contains(w))
        })
        .collect();
    // commands whose own name holds every word first
    hits.sort_by_key(|c| {
        let name = tool_name(c.id).to_lowercase();
        !words.iter().all(|w| name.contains(w))
    });
    let shown: Vec<Value> = hits
        .iter()
        .take(25)
        .map(|c| {
            let summary: String = c
                .summary
                .split_whitespace()
                .collect::<Vec<_>>()
                .join(" ")
                .chars()
                .take(200)
                .collect();
            json!({"command": tool_name(c.id), "summary": summary, "read_only": c.read_only})
        })
        .collect();
    result(
        json!({"matches": hits.len(), "shown": shown.len(), "commands": shown, "next": "tool_schema {tool: <command>} gives the input schema; command_call {command, params} calls it"}),
        vec![],
    )
}

/// The prompts clients offer as slash commands (Claude Code: `/mcp__fluidcraft__wind_tunnel`).
/// Each one hands the agent a way of working that follows best practice with the advisor.
fn prompts() -> Vec<Prompt> {
    let argument = |name: &str, description: &str, required: bool| PromptArgument::new(name).with_description(description).with_required(required);
    vec![
        Prompt::new(
            "wind_tunnel",
            Some("Set up a wind-tunnel case for a part, check it with the best-practice advisor, run it coarse first and read the forces, explaining every step and how far the result can be trusted."),
            Some(vec![
                argument("part", "Absolute path to the part's STL, 3MF or STEP file.", true),
                argument("speed", "Free-stream speed in m/s, a plain number such as 30.", false),
                argument("fluid", "The fluid: air or water (default air).", false),
            ]),
        )
        .with_title("Wind tunnel for a part"),
        Prompt::new(
            "check_case",
            Some("Review the open case against best practice: each piece of advice with why it matters and its published source, the fixes as commands, applied only when you agree."),
            None,
        )
        .with_title("Check the case against best practice"),
        Prompt::new(
            "explain_results",
            Some("After a run: explain the reports and plots in plain words, run the advisor's checks on the run, and say how far the results can be trusted."),
            None,
        )
        .with_title("Explain the results"),
    ]
}

/// A prompt's messages for the arguments the client gave. A missing required argument or an
/// unknown prompt is an invalid-params error, as the protocol has it.
fn get_prompt_result(req: &GetPromptRequestParams) -> Result<GetPromptResult, McpError> {
    let arg = |name: &str| -> Option<String> {
        match req.arguments.as_ref()?.get(name)? {
            Value::String(s) if !s.trim().is_empty() => Some(s.trim().to_string()),
            Value::Number(n) => Some(n.to_string()),
            _ => None,
        }
    };
    let text = match req.name.as_str() {
        "wind_tunnel" => {
            let Some(part) = arg("part") else {
                return Err(McpError::invalid_params("wind_tunnel needs the argument `part`: the path to the part's STL, 3MF or STEP file", None));
            };
            let speed = match arg("speed") {
                Some(s) => format!("{s} (a bare number is m/s; case_set takes m/s, so convert any other unit and say what you used)"),
                None => "not given: ask the person for it before you set the case up".to_string(),
            };
            let fluid = match arg("fluid") {
                Some(f) => format!("{f} (case_set fluid takes air, water or sea_water; for another fluid give nu and rho)"),
                None => "not given: air, unless the part's use points to water (then ask)".to_string(),
            };
            format!(
                "Set up and run a wind-tunnel simulation of one part in FluidCraft, and guide the person through it as an experienced CFD engineer would.\n\nThe part: {part}\nSpeed: {speed}\nFluid: {fluid}\n\n{WIND_TUNNEL_STEPS}"
            )
        }
        "check_case" => CHECK_CASE.to_string(),
        "explain_results" => EXPLAIN_RESULTS.to_string(),
        other => return Err(McpError::invalid_params(format!("no prompt `{other}`"), None)),
    };
    let description = prompts().into_iter().find(|p| p.name == req.name).and_then(|p| p.description);
    let mut result = GetPromptResult::new(vec![PromptMessage::new_text(Role::User, text)]);
    result.description = description;
    Ok(result)
}

impl ServerHandler for FluidCraft {
    fn get_info(&self) -> ServerConfig {
        ServerConfig::new(ServerCapabilities::builder().enable_tools().enable_prompts().build())
            .with_server_info(Implementation::new("fluidcraft", env!("CARGO_PKG_VERSION")))
            .with_instructions(format!(
                "{}{}",
                match self.backend {
                    Backend::Headless(_) => {
                        let folder = std::env::current_dir().map(|d| format!(" Its working folder is {}: relative paths start there, or in the case file's folder once the case has one.", d.display())).unwrap_or_default();
                        format!("{INSTRUCTIONS}\nThis server runs headless: its own case, no window.{folder}")
                    }
                    Backend::Studio { port } => format!("{INSTRUCTIONS}\nThis server drives the FluidCraft Studio window open on this computer (port {port}): the person sees every change, and the case is the one open in Studio."),
                },
                if self.full_schemas { "\nThis tool list carries the full input schemas (--full-schemas), not compact ones." } else { "" },
            ) + if self.core { CORE_NOTE } else { "" })
    }

    async fn list_tools(
        &self,
        _: Option<PaginatedRequestParams>,
        _: RequestContext<RoleServer>,
    ) -> Result<ListToolsResult, McpError> {
        Ok(ListToolsResult::with_all_items(tools(
            self.full_schemas,
            self.core,
        )))
    }

    async fn list_prompts(
        &self,
        _: Option<PaginatedRequestParams>,
        _: RequestContext<RoleServer>,
    ) -> Result<ListPromptsResult, McpError> {
        Ok(ListPromptsResult::with_all_items(prompts()))
    }

    async fn get_prompt(
        &self,
        req: GetPromptRequestParams,
        _: RequestContext<RoleServer>,
    ) -> Result<GetPromptResponse, McpError> {
        Ok(get_prompt_result(&req)?.into())
    }

    async fn call_tool(
        &self,
        req: CallToolRequestParams,
        _: RequestContext<RoleServer>,
    ) -> Result<CallToolResponse, McpError> {
        // the server's own tools, not commands: they read the registry and need neither a session nor Studio
        if req.name == "tool_schema" {
            return Ok(tool_schema_result(req.arguments.as_ref())?.into());
        }
        if req.name == "command_search" {
            return Ok(command_search_result(req.arguments.as_ref()).into());
        }
        let (name, arguments) = if req.name == "command_call" {
            let args = req.arguments.unwrap_or_default();
            let Some(command) = args
                .get("command")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|c| !c.is_empty())
            else {
                return Err(McpError::invalid_params("command_call needs the argument `command`: the name of a command, such as physics_add (command_search {query} finds one)", None));
            };
            let params = match args.get("params") {
                Some(Value::Object(m)) => m.clone(),
                Some(Value::String(s)) if !s.trim().is_empty() => match serde_json::from_str::<Value>(s) {
                    Ok(Value::Object(m)) => m,
                    _ => return Err(McpError::invalid_params("command_call: `params` must be an object (or a string holding a JSON object)", None)),
                },
                None | Some(Value::Null) | Some(Value::String(_)) => JsonObject::new(),
                Some(_) => return Err(McpError::invalid_params("command_call: `params` must be an object", None)),
            };
            (command.to_string(), Some(params))
        } else {
            (req.name.to_string(), req.arguments)
        };
        // a name with dots (`case.level`, as the advisor's fixes write it) is the tool too
        let Some(c) = find_command(&name) else {
            return Err(McpError::invalid_params(unknown_tool(&name), None));
        };
        let mut params = arguments.map(Value::Object).unwrap_or(json!({}));
        parse_nested_json(c, &mut params);
        let me = self.clone();
        // a fault outside the command itself (its pictures, its answer) is this call's error too
        let r = tokio::task::spawn_blocking(move || caught(|| me.call(c.id, params)))
            .await
            .map_err(|e| McpError::internal_error(e.to_string(), None))?
            .map_err(|e| McpError::internal_error(e.to_string(), None))?;
        Ok(r.into())
    }
}

/// Added to the instructions when the server lists only the core tools.
const CORE_NOTE: &str = "\nThis tool list is the core set (--toolset core): about 35 tools for the basic loop (case, part, advisor, run, results, export). All other commands (more than 300: boundaries, materials, physics, meshing, scenes, particles, acoustics, studies, …) are reachable through command_call {command, params}, with the same names and parameters as the tools in these instructions. Find a command with command_search {query: a word}, read its input schema with tool_schema {tool: name}, then call it with command_call. A tool of this list needs no command_call.";

const USAGE: &str = "\
fluidcraft-mcp — FluidCraft MCP server for AI agents (stdio)

USAGE:
  fluidcraft-mcp                 serve MCP on stdin/stdout; drive the open FluidCraft Studio
                                window when there is one, else run headless (no window)
  fluidcraft-mcp --headless      always run headless, with the server's own case
  fluidcraft-mcp --connect PORT  drive the FluidCraft Studio listening on PORT
  fluidcraft-mcp --jobs          run the queued jobs (job.submit starts this itself), then exit
  fluidcraft-mcp --tools         print the tools and their full input schemas as JSON, and exit
  fluidcraft-mcp --full-schemas  serve as the first line does, but send every tool's full input
                                 schema in the tool list; also goes with --headless or --connect PORT
  fluidcraft-mcp --toolset core  list about 35 tools (the basic loop) instead of all of them, for
                                 clients with a tool limit; every other command is reached with the
                                 tool command_call; also goes with --headless or --connect PORT
  fluidcraft-mcp --version       print the version and exit

The tool list carries compact input schemas: the name, type and description of every parameter,
but not what is inside an object. A client that sends the whole list to the model needs this, as
the full list is over a million characters. The tool tool_schema {tool} gives the full schema of
one tool, with or without --full-schemas.

Claude Code:  claude mcp add fluidcraft -- /path/to/fluidcraft-mcp
Other clients: {\"mcpServers\": {\"fluidcraft\": {\"command\": \"/path/to/fluidcraft-mcp\"}}}
";

/// What to tell the person when no Studio answers on `port` (instead of a raw file error).
fn no_studio_message(port: u16) -> String {
    format!("No FluidCraft Studio is listening on port {port}. Studio's Output panel shows its port; or start with --headless.")
}

#[tokio::main]
async fn serve() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--version" || a == "-V") {
        println!("fluidcraft-mcp {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if args.iter().any(|a| a == "--help" || a == "-h") {
        print!("{USAGE}");
        return Ok(());
    }
    fluidcraft_api::guard::install_hook(|_, _| {});
    // --full-schemas and --toolset go with any way of serving, wherever they stand
    let full_schemas = args.iter().any(|a| a == "--full-schemas");
    args.retain(|a| a != "--full-schemas");
    let mut core = false;
    while let Some(i) = args
        .iter()
        .position(|a| a == "--toolset" || a.starts_with("--toolset="))
    {
        let value = if let Some(v) = args[i].strip_prefix("--toolset=") {
            let v = v.to_string();
            args.remove(i);
            v
        } else {
            args.remove(i);
            if i < args.len() {
                args.remove(i)
            } else {
                String::new()
            }
        };
        match value.as_str() {
            "core" => core = true,
            "full" => core = false,
            other => {
                eprintln!("error: --toolset takes core or full, not {other:?}\n");
                eprint!("{USAGE}");
                std::process::exit(2);
            }
        }
    }
    let headless = || {
        Backend::Headless(Arc::new(Mutex::new({
            work_in_a_writable_folder();
            let mut s = Session::default();
            s.history.by = "agent".into();
            if fluidcraft_api::recovery::autosave_wanted() {
                s.enable_autosave(fluidcraft_api::recovery::recovery_dir());
            }
            s
        })))
    };
    let backend = match args
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        [] => match Client::connect(None) {
            Ok(c) => {
                eprintln!(
                    "fluidcraft-mcp: driving FluidCraft Studio on port {}",
                    c.port
                );
                Backend::Studio { port: c.port }
            }
            Err(_) => headless(),
        },
        ["--headless"] => headless(),
        ["--connect", p] => {
            let port: u16 = p.parse().unwrap_or_else(|_| {
                eprintln!("error: --connect takes a port number, not {p:?}\n");
                eprint!("{USAGE}");
                std::process::exit(2)
            });
            if Client::connect(Some(port)).is_err() {
                eprintln!("fluidcraft-mcp: {}", no_studio_message(port));
                std::process::exit(1);
            }
            Backend::Studio { port }
        }
        ["--jobs"] => {
            // the job runner: work through the queue, then exit
            let n = fluidcraft_api::jobs::work(&fluidcraft_api::jobs::jobs_dir());
            eprintln!("fluidcraft-mcp: ran {n} job(s)");
            return Ok(());
        }
        ["--tools"] => {
            println!("{}", serde_json::to_string_pretty(&tools(true, core))?);
            return Ok(());
        }
        other => {
            match other.iter().find(|a| a.starts_with('-')) {
                Some(bad) => eprintln!("error: unknown option {bad}\n"),
                None => eprintln!(
                    "error: unexpected argument {}\n",
                    other.first().copied().unwrap_or("")
                ),
            }
            eprint!("{USAGE}");
            std::process::exit(2);
        }
    };
    let service = FluidCraft {
        backend,
        full_schemas,
        core,
    }
    .serve(rmcp::transport::stdio())
    .await?;
    service.waiting().await?;
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let served = serve();
    // the session is gone with the server, and a run it had stops after the step it is in
    fluidcraft_api::run::wait_for_runs(fluidcraft_api::run::LAST_STEP);
    served
}

#[cfg(test)]
mod tests {
    use super::*;

    fn command(id: &str) -> &'static CommandSpec {
        find_command(id).unwrap_or_else(|| panic!("no command {id}"))
    }

    #[test]
    fn a_name_with_dots_is_the_tool_with_underscores() {
        for (name, id) in [("case_set", "case.set"), ("case.set", "case.set"), (" case.level ", "case.level"), ("field_function_set", "field_function.set"), ("field_function.set", "field_function.set")] {
            assert_eq!(command(name).id, id, "{name}");
        }
        assert!(find_command("case_levl").is_none());
        assert!(find_command("").is_none());
    }

    #[test]
    fn a_wrong_name_gets_the_names_it_may_have_meant() {
        assert!(unknown_tool("case_levl").contains("did you mean `case_level`?"), "{}", unknown_tool("case_levl"));
        // dots count as underscores, the name in the message is the one given
        let dotted = unknown_tool("case.levl");
        assert!(dotted.starts_with("no tool `case.levl`") && dotted.contains("`case_level`"), "{dotted}");
        assert!(unknown_tool("stopping_ad").contains("`stopping_add`"));
        assert!(unknown_tool("tool_schem").contains("`tool_schema`"));
        // sharing a word is no reason to point to the schema tool
        assert!(!unknown_tool("no_such_tool").contains("tool_schema"));
        // no typo of a name, but a family: the tools that start with its first word
        let family = unknown_tool("stopping_remove");
        assert!(family.contains("`stopping_add`") && family.contains("`stopping_enable`"), "{family}");
        // nothing like it: no guess, and no list of 300 tools either
        let none = unknown_tool("qqqqqqqq");
        assert!(!none.contains("did you mean"), "{none}");
        assert!(none.len() < 200, "{none}");
        // never more than a handful
        assert!(similar_tools("case_").len() <= 5);
    }

    fn bad_params(id: &str, message: &str) -> Value {
        json!({"code": "bad_params", "message": format!("{id}: {message}")})
    }

    #[test]
    fn a_parameter_error_ends_with_the_pointer_to_the_schema_once() {
        let pointer = "see tool_schema {tool: \"case_set\"} for the full schema";
        let mut e = bad_params("case.set", "invalid type: string \"20 m/s\", expected f64");
        explain_bad_params(command("case.set"), &json!({"speed": "20 m/s"}), &mut e);
        let message = e["message"].as_str().unwrap();
        assert!(message.starts_with("case.set: invalid type: string \"20 m/s\", expected f64"), "{message}");
        assert!(message.ends_with(pointer), "{message}");
        // a second pass, and a message that says so already, are left alone
        let again = e.clone();
        explain_bad_params(command("case.set"), &json!({}), &mut e);
        assert_eq!(e, again);
        let mut already = bad_params("case.set", "invalid type; see tool_schema {tool: \"case_set\"}");
        let before = already.clone();
        explain_bad_params(command("case.set"), &json!({}), &mut already);
        assert_eq!(already, before);
        // other errors are not parameter errors: another code, or a message that is not the command's own
        for e in [
            json!({"code": "state", "message": "case.set: nothing has been run"}),
            json!({"code": "bad_params", "message": "cells must be between 8 and 1024, got 4"}),
            // the command's own words, not serde's: the schema does not explain them
            json!({"code": "bad_params", "message": "case.set: nothing at /speed"}),
            json!({"code": "bad_params"}),
            json!("text"),
        ] {
            let mut copy = e.clone();
            explain_bad_params(command("case.set"), &json!({}), &mut copy);
            assert_eq!(copy, e);
        }
    }

    #[test]
    fn a_tagged_enum_error_names_the_tag_and_its_values() {
        let mut e = bad_params("solver.set", "invalid type: string \"fv_density\", expected internally tagged enum SolverMethod");
        explain_bad_params(command("solver.set"), &json!({"method": "fv_density"}), &mut e);
        let message = e["message"].as_str().unwrap();
        assert!(message.contains("SolverMethod is an object whose `method` is one of `lbm`, `fv_rans`, `fv_density`"), "{message}");
        assert!(message.ends_with("see tool_schema {tool: \"solver_set\"} for the full schema"), "{message}");
        // a struct: its fields
        let mut e = bad_params("case.set", "invalid type: string \"freestream\", expected struct StartSet");
        explain_bad_params(command("case.set"), &json!({"init": "freestream"}), &mut e);
        let message = e["message"].as_str().unwrap();
        assert!(message.contains("StartSet is an object with the fields `disturbance`, `mode`, `precursor`"), "{message}");
        // a missing tag: the parameter that was given without it
        let mut e = bad_params("report.add", "missing field `type`");
        explain_bad_params(command("report.add"), &json!({"report": {"name": "Lift"}}), &mut e);
        let message = e["message"].as_str().unwrap();
        assert!(message.contains("`report` is an object whose `type` is one of `force`, `force_coefficient`"), "{message}");
        // not when it was given with its tag (the missing field is deeper down), or not at all
        for given in [json!({"report": {"name": "Lift", "type": "force"}}), json!({})] {
            let mut e = bad_params("report.add", "missing field `type`");
            explain_bad_params(command("report.add"), &given, &mut e);
            assert_eq!(e["message"], "report.add: missing field `type`; see tool_schema {tool: \"report_add\"} for the full schema", "{given}");
        }
    }

    /// The parameters of `id` after the strings of JSON in them were parsed.
    fn parsed(id: &str, mut params: Value) -> Value {
        parse_nested_json(command(id), &mut params);
        params
    }

    #[test]
    fn a_nested_object_sent_as_a_string_is_parsed() {
        let method = json!({"method": "fv_density", "flux": "hllc"});
        assert_eq!(parsed("solver.set", json!({"method": method.to_string()})), json!({"method": method}));
        // with spaces around it, and an array inside an object that was a string too
        let report = json!({"name": "Lift", "type": "force_coefficient", "direction": [0, 0, 1]});
        assert_eq!(parsed("report.add", json!({"report": format!("  {report}\n")})), json!({"report": report}));
        assert_eq!(parsed("report.add", json!({"report": {"name": "Lift", "type": "force_coefficient", "direction": "[0, 0, 1]"}})), json!({"report": report}));
        assert_eq!(parsed("report.add", json!({"report": report.to_string()})), json!({"report": report}));
        // an array of objects, and the objects in it
        let files = json!([{"path": "/a.stl", "unit": "mm"}]);
        assert_eq!(parsed("geometry.import", json!({"files": files.to_string()})), json!({"files": files}));
    }

    #[test]
    fn a_string_where_a_string_is_valid_stays_a_string() {
        // a path, a name, an enum value: strings, whatever they look like
        for (id, params) in [
            ("geometry.import", json!({"path": "{x}.stl"})),
            ("geometry.import", json!({"path": "[1].stl"})),
            ("case.set", json!({"fluid": "water"})),
            ("object.rename", json!({"kind": "report", "name": "{\"a\": 1}", "new_name": "[1, 2]"})),
        ] {
            assert_eq!(parsed(id, params.clone()), params, "{id}");
        }
        // a string that is not JSON of the kind wanted is left for the command to refuse
        for text in ["fv_density", "{not json", "[1, 2", "[1, 2]", "{\"a\": 1}x", "5"] {
            let params = json!({"method": text});
            assert_eq!(parsed("solver.set", params.clone()), params, "{text}");
        }
        // numbers are not turned into anything: a string for a number stays one
        assert_eq!(parsed("run.status", json!({"wait_s": "30"})), json!({"wait_s": "30"}));
        // a parameter the command does not know is left alone
        assert_eq!(parsed("solver.set", json!({"other": "{\"a\": 1}"})), json!({"other": "{\"a\": 1}"}));
        // where only some strings are valid next to an object, those stay and the rest is read
        let window = |w: Value| json!({"report": {"name": "Mean Cd", "type": "statistic", "of": "Drag coefficient", "statistic": "mean", "window": w}});
        assert_eq!(parsed("report.add", window(json!("all"))), window(json!("all")));
        assert_eq!(parsed("report.add", window(json!("{\"last_samples\": 100}"))), window(json!({"last_samples": 100})));
        assert_eq!(parsed("report.add", window(json!("whatever"))), window(json!("whatever")));
    }

    #[test]
    fn the_steps_of_a_batch_are_read_by_their_commands() {
        // a step's parameters are any value to the batch, but the step's command knows them
        let batch = json!({"commands": [
            {"command": "case.set", "params": {"init": "{\"mode\": \"rest\"}"}},
            {"command": "case_set", "params": "{\"init\": {\"mode\": \"rest\"}}"},
            {"command": "no.such", "params": "{\"a\": 1}"},
        ]});
        let rest = json!({"init": {"mode": "rest"}});
        let want = json!({"commands": [
            {"command": "case.set", "params": rest},
            {"command": "case_set", "params": rest},
            {"command": "no.such", "params": "{\"a\": 1}"},
        ]});
        assert_eq!(parsed("case.batch", batch), want);
    }

    #[test]
    fn a_step_of_a_batch_that_has_bad_parameters_points_to_its_command() {
        let steps = json!({"commands": [{"command": "case.set", "params": {}}, {"command": "case_set", "params": {"init": "freestream"}}]});
        let mut e =
            json!({"code": "bad_params", "message": "step 2 of 2 (case_set) failed, so nothing changed: case.set: invalid type: string \"freestream\", expected struct StartSet"});
        explain_bad_params(command("case.batch"), &steps, &mut e);
        let message = e["message"].as_str().unwrap();
        assert!(message.contains("StartSet is an object with the fields `disturbance`, `mode`, `precursor`"), "{message}");
        assert!(message.ends_with("see tool_schema {tool: \"case_set\"} for the full schema"), "{message}");
        // a step that fails in its own words, a number that is no step, and the batch's own errors
        for text in ["step 1 of 2 (case.set) failed, so nothing changed: case.set: cells must be between 8 and 1024, got 4", "step 9 of 9 (case.set) failed, so nothing changed: case.set: invalid type: string \"a\", expected f64", "case.batch: no command `x`"] {
            let mut e = json!({"code": "bad_params", "message": text});
            explain_bad_params(command("case.batch"), &steps, &mut e);
            assert_eq!(e["message"], text);
        }
    }

    #[test]
    fn a_read_only_working_folder_moves_to_the_home_folder() {
        let home = std::env::temp_dir().join(format!("fluidcraft-mcp-home-{}", std::process::id()));
        std::fs::create_dir_all(&home).unwrap();
        let cwd = Path::new("/folder/that/takes/no/files");
        let in_home = |d: &Path| d.starts_with(&home);
        // a folder that takes no files: FluidCraft in the home folder, made on the way
        let chosen = working_folder(Some(cwd), Some(home.as_path()), in_home).unwrap();
        assert_eq!(chosen, Some(home.join("FluidCraft")));
        assert!(home.join("FluidCraft").is_dir());
        // it is there already the next time
        assert_eq!(working_folder(Some(cwd), Some(home.as_path()), in_home).unwrap(), chosen);
        // a folder that takes files stays; no folder at all is one that does not
        assert_eq!(working_folder(Some(cwd), Some(home.as_path()), |_| true).unwrap(), None);
        assert_eq!(working_folder(None, Some(home.as_path()), in_home).unwrap(), chosen);
        // nowhere to go: the reason, for stderr
        let no_home = working_folder(Some(cwd), None, |_| false).unwrap_err();
        assert!(no_home.contains("no home folder") && no_home.contains("folder/that/takes"), "{no_home}");
        let unwritable = working_folder(Some(cwd), Some(home.as_path()), |_| false).unwrap_err();
        assert!(unwritable.contains("nor can"), "{unwritable}");
        // the probe of a real folder
        assert!(can_write_in(&home));
        assert!(!can_write_in(&home.join("missing")));
        assert_eq!(std::fs::read_dir(&home).unwrap().filter_map(Result::ok).filter(|e| e.file_name().to_string_lossy().starts_with(".fluidcraft-write-test")).count(), 0);
        std::fs::remove_dir_all(&home).ok();
    }

    #[test]
    fn the_core_tools_are_a_short_list_of_real_tools() {
        let full = tools(false, false);
        let core = tools(false, true);
        assert!(core.len() < 45, "{} core tools", core.len());
        assert!(core.len() > 25);
        let full_names: Vec<String> = full.iter().map(|t| t.name.to_string()).collect();
        for n in CORE_TOOLS {
            assert!(
                full_names.iter().any(|f| f == n),
                "core tool {n} is not a command"
            );
        }
        let core_names: Vec<String> = core.iter().map(|t| t.name.to_string()).collect();
        for n in [
            "command_call",
            "command_search",
            "tool_schema",
            "run_start",
            "advice_list",
            "plot_render",
            "scene_render",
            "geometry_import",
        ] {
            assert!(
                core_names.iter().any(|c| c == n),
                "{n} missing from the core list"
            );
        }
        assert!(!core_names.iter().any(|c| c == "physics_add"));
        assert!(full_names.len() > 300);
    }

    #[test]
    fn command_search_finds_commands_by_a_word() {
        let mut a = JsonObject::new();
        a.insert("query".into(), json!("boundary set"));
        let r = serde_json::to_value(command_search_result(Some(&a))).unwrap();
        let text = r["content"][0]["text"].as_str().unwrap();
        assert!(text.contains("boundary_set"), "{text}");
    }

    #[test]
    fn the_no_studio_message_names_the_port_and_the_way_out() {
        let m = no_studio_message(9);
        assert!(m.contains("port 9") && m.contains("--headless"), "{m}");
    }
}
