// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a case simulates, in words: what its physics takes into account, where the fluid comes in and goes out and what
//! the walls do, what the solids are made of and how much heat they make, and what else it has been given. The report
//! shows it under *Set-up* ([`crate::report`]) and the summary beside the settings ([`crate::summary`]): a value says
//! little to who reads it and does not know what it is the answer to.
//!
//! What most cases have is told in words of its own. The rest is told by the name and the value of each setting that is
//! not as standard ([`crate::changes::given_in_words`]), so that nothing given is left out.

use crate::changes::given_in_words;
use crate::labels::{field_words, num, upper_first, words_by_type};
use fluidcraft::case::{Basis, Case, RunKind, SolverMethod, StopKind};
use fluidcraft::preflight::level_of;
use fluidcraft::reference::PartGeometry;
use fluidcraft_case::left_out::Runner;
use fluidcraft_case::property_law::PropertyLaw;
use fluidcraft_case::rotation::WallMotion;
use fluidcraft_case::roughness::length_text;
use fluidcraft_case::setup::{direction_words, surface_label, Boundary, BoundaryKind, Continuum, Initial, InletGiven, Material, Phases, Region, Turbulence, TurbulenceSpec};
use fluidcraft_case::solid::{HeatSource, Joint, Solid, SolidBc, SolidShape};
use fluidcraft_case::thermal::{Energy, ThermalBc};
use fluidcraft_case::units::{point, shown, shown_in, written};
use fluidcraft_case::Source;
use fluidcraft_report::html::count;
use fluidcraft_report::{RunGroup, RunRow, Setting};
use serde_json::{json, Map, Value};

mod models;
#[cfg(test)]
mod tests;

/// How many surfaces a row names before it counts the rest.
const NAMED: usize = 8;

/// The key facts of what is simulated, for the head of the report's *Set-up*. `parts`: their geometry, where they are as the
/// run had them; `cells`: those of the run's mesh.
pub fn key_facts(case: &Case, parts: Option<&PartGeometry>, cells: Option<usize>, nb: bool) -> Vec<(String, String)> {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let o = case.tunnel_opts();
    let mut facts = vec![];
    let mut fact = |name: String, value: String| facts.push((name, value));
    let names = names_of_parts(case);
    if !names.is_empty() {
        let size = parts.map(|g| format!(" ({})", box_text([0, 1, 2].map(|k| g.hi[k] - g.lo[k])))).unwrap_or_default();
        fact(if names.len() > 1 { w("Parts", "Deler") } else { "Part".into() }, format!("{}{size}", some_of(names)));
    }
    let region = case.setup.regions.get(0);
    let within = region.filter(|r| !names_of_parts(case).is_empty() && r.domain.is_inside()).map(|_| w(", inside the parts", ", inne i delene"));
    let mut several: Vec<String> = vec![];
    for p in physics_in_use(case) {
        let of = fluids(case, p);
        if !several.contains(&of) {
            several.push(of);
        }
    }
    if several.is_empty() {
        several.push(format!("ν = {} m²/s, ρ = {} kg/m³", num(o.nu), num(o.rho)));
    }
    fact(if several.len() > 1 { w("Fluids", "Fluider") } else { "Fluid".into() }, several.join("; ") + &within.unwrap_or_default());
    fact(w("Inlet speed", "Innløpshastighet"), written(o.speed, "m/s", num));
    fact(w("Solver", "Løser"), solver(case, nb));
    if let Some(m) = case.active_mesh() {
        let kind = m.kind.describe();
        let mesh = if kind.starts_with(&m.name) { kind.into() } else { format!("{} ({kind})", m.name) };
        fact("Mesh".into(), cells.map_or(mesh.clone(), |n| format!("{mesh}, {} {}", count(n), w("cells", "celler"))));
    }
    if let Some(l) = level_of(case) {
        fact(w("Fidelity", "Nøyaktighet (fidelity)"), l.label().into());
    }
    if let (Some(r), Some(g)) = (region.filter(|r| !r.domain.is_inside() && r.sea_mesh.is_none()), parts) {
        let size = [0, 1, 2].map(|k| g.hi[k] - g.lo[k]);
        let free = case.shown_domain(r, Some(size)).metres(size);
        fact(w("Domain", "Regneområde"), box_text([0, 1, 2].map(|k| size[k] + free[k][0] + free[k][1])));
    }
    facts
}

/// What the parts of a case are called: a part that is nothing but a file by the name of the file.
pub(crate) fn names_of_parts(case: &Case) -> Vec<String> {
    match case.tunnel.stl.file_stem() {
        Some(file) => vec![file.to_string_lossy().into_owned()],
        None => case.setup.parts.iter().map(|p| p.name.clone()).collect(),
    }
}

/// The solver in words: "Finite volume RANS, steady, k-ω SST".
pub(crate) fn solver(case: &Case, nb: bool) -> String {
    const IN_NORWEGIAN: [(&str, &str); 7] = [
        ("steady", "stasjonær"),
        ("laminar", "laminær"),
        ("inviscid", "uten viskositet"),
        ("density-based (compressible)", "tetthetsbasert (kompressibel)"),
        ("free surface", "fri overflate"),
        ("two fluids", "to fluider"),
        ("flux", "fluks"),
    ];
    if nb {
        norwegian(&case.solver_in_words(), &IN_NORWEGIAN)
    } else {
        case.solver_in_words()
    }
}

/// `words` with what `pairs` have of them in Norwegian, for texts that the program has in English only.
fn norwegian(words: &str, pairs: &[(&str, &str)]) -> String {
    pairs.iter().fold(words.to_string(), |t, (en, no)| t.replace(en, no))
}

/// What ends a run, or a time step of it.
pub(crate) fn stops(of: &StopKind, run: RunKind, nb: bool) -> String {
    if !nb {
        return of.describe_for(run);
    }
    let unit = |b: &Basis| if matches!(b, Basis::Iterations) { "iterasjoner" } else { "s" };
    let from = |start: f64, b: &Basis| if start > 0.0 { format!(", fra {start} {}", unit(b)) } else { String::new() };
    match of {
        StopKind::PhysicalTime { seconds } => format!("simulert tid ≥ {seconds} s"),
        StopKind::FlowThroughs { passes } => format!("{passes} gjennomstrømninger"),
        StopKind::Steps { steps } => format!("{steps} {}", if run == RunKind::Steady { "iterasjoner" } else { "steg" }),
        StopKind::WallTime { .. } => norwegian(&of.describe(), &[("run time", "kjøretid")]),
        StopKind::Residual { equations, below } if equations.is_empty() => format!("alle residualer under {below:e}"),
        StopKind::Residual { equations, below } => format!("residualene for {} under {below:e}", equations.join(", ")),
        StopKind::Asymptotic { report, window, tolerance, relative, basis, .. } => {
            format!("{report} varierer ≤ {tolerance}{} over {window} {}", if *relative { " (relativt)" } else { "" }, unit(basis))
        }
        StopKind::ReportLimit { report, value, above, start, basis } => format!("{report} {} {value}{}", if *above { "over" } else { "under" }, from(*start, basis)),
        StopKind::StandardDeviation { report, samples, below, relative, start, basis } => {
            format!("standardavviket til {report} over de siste {samples} målingene ≤ {below}{}{}", if *relative { " av middelverdien" } else { "" }, from(*start, basis))
        }
        StopKind::RelativeChange { report, samples, below, start, basis } => {
            format!("{report} endrer seg ≤ {below} av verdien fra måling til måling over de siste {samples}{}", from(*start, basis))
        }
        StopKind::MaxInnerIterations { iterations } => format!("høyst {iterations} indre iterasjoner i hvert tidssteg"),
        StopKind::InnerResiduals { below } => format!("de indre iterasjonene i et tidssteg slutter når residualene er under {below:e}"),
    }
}

/// What ended a run where no stopping criterion did, in Norwegian: whoever ran it, or the steps it was to do. What a
/// solver says of a flow it lost is there in English only.
pub(crate) fn ended(why: &str) -> String {
    let steps = [
        ("Step: ", ""),
        (" more ", " "),
        ("iterations", "iterasjoner"),
        ("iteration", "iterasjon"),
        ("time steps", "tidssteg"),
        ("time step", "tidssteg"),
        ("steps", "steg"),
        ("step", "steg"),
    ];
    match why {
        "stopped by the user" => "stoppet av brukeren".into(),
        "stopped by the user while initialising" => "stoppet av brukeren mens den ble satt opp".into(),
        "step limit" => "grensen for antall steg".into(),
        "initialised" => "satt opp, men ikke kjørt videre".into(),
        _ if crate::run::Budget::gave(why) => norwegian(why, &steps).replace(" done", ", som bedt om"),
        _ => why.into(),
    }
}

/// The physics that a region of the case has.
fn physics_in_use(case: &Case) -> Vec<&Continuum> {
    case.setup.physics.iter().filter(|p| case.setup.regions.iter().any(|r| r.physics == p.name)).collect()
}

/// A fluid, what it weighs and how thick it is: "Air (ρ = 1.225 kg/m³, μ = 1.789e-5 Pa·s)".
fn fluid(case: &Case, name: &str) -> String {
    let numbers = case.setup.material(name).map(|m| format!(" (ρ = {} kg/m³, μ = {} Pa·s)", num(m.density), num(m.viscosity)));
    format!("{name}{}", numbers.unwrap_or_default())
}

/// The fluids of the physics `p` by name, the liquid under a free surface first.
fn names_of_fluids(p: &Continuum) -> Vec<&str> {
    match &p.phases {
        Phases::Single { material } => vec![material],
        Phases::FreeSurface { liquid, gas, .. } => vec![liquid, gas],
    }
}

/// The fluids of the physics `p`, each with its numbers ("under" is the same word in Norwegian).
fn fluids(case: &Case, p: &Continuum) -> String {
    names_of_fluids(p).into_iter().map(|f| fluid(case, f)).collect::<Vec<_>>().join(" under ")
}

/// The fluids of the case, each once.
pub(crate) fn materials(case: &Case) -> Vec<Material> {
    let mut out: Vec<Material> = vec![];
    for name in physics_in_use(case).into_iter().flat_map(names_of_fluids) {
        if !out.iter().any(|m| m.name.eq_ignore_ascii_case(name)) {
            out.extend(case.setup.material(name));
        }
    }
    out
}

/// How a fluid leads heat and takes it up, where they are the same at every temperature (a law of its own is told by
/// [`models::material`]).
fn heat_in(m: &Material, nb: bool) -> Option<RunRow> {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let t = m.thermal.as_ref()?;
    let same = |law: &Option<PropertyLaw>| law.as_ref().is_none_or(|l| matches!(l, PropertyLaw::Constant));
    let leads = same(&m.laws.conductivity).then(|| (w("Conductivity", "Varmeledning"), format!("{} W/(m·K)", num(t.conductivity))));
    let holds = same(&m.laws.specific_heat).then(|| (w("specific heat", "varmekapasitet"), format!("{} J/(kg·K)", num(t.specific_heat))));
    let (names, values): (Vec<String>, Vec<String>) = [leads, holds].into_iter().flatten().unzip();
    let names = names.join(&w(" and ", " og "));
    (!values.is_empty()).then(|| row(&format!("{} {} {}", upper_first(&names), w("of", "i"), m.name), values.join(", ")))
}

/// "Board, Chip, Heat sink"; of many the first and how many more there are.
fn some_of(mut names: Vec<String>) -> String {
    let more = names.len().saturating_sub(NAMED);
    names.truncate(NAMED);
    format!("{}{}", names.join(", "), if more > 0 { format!(" + {more}") } else { String::new() })
}

/// Where more values of a finite-volume run come from than [`crate::report::settings`] tells: the turbulence model, what
/// comes in at the inlets, the materials of solids, the domain and the mesh. `as_planned`: the parts and the rules are
/// those of the run, so a plan of its mesh made now is the one it had.
pub fn sources(case: &Case, as_planned: bool, nb: bool) -> Vec<Setting> {
    if on_lattice(case) {
        return numerics(case, nb);
    }
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let (of_physics, of_mesh) = (w("Physics", "Fysikk"), "Mesh");
    let setup = &case.setup;
    let mut out = vec![];
    let several = setup.regions.len() > 1;
    for r in setup.regions.iter() {
        let Some(p) = setup.physics.by_name(&r.physics) else { continue };
        let of = |name: String| if several { format!("{name} ({})", r.name) } else { name };
        if let Some(c) = &p.turbulence_choice {
            out.push(Setting::new(&of_physics, &of(w("Turbulence model", "Turbulensmodell")), p.turbulence.label(), "", c.source.clone()));
        }
        for b in r.boundaries.iter().filter(|b| brings_turbulence(case, p, b)) {
            let Some(t) = &b.turbulence else { continue };
            let name = |what: String| format!("{what}, {}", b.name);
            let share = &t.intensity;
            out.push(Setting::new(&of_physics, &name(w("Turbulence intensity", "Turbulensintensitet")), num(100.0 * share.value), "%", share.source.clone()));
            out.push(match t.specification {
                TurbulenceSpec::ViscosityRatio => Setting::new(&of_physics, &name("ν_t/ν".into()), num(t.viscosity_ratio.value), "", t.viscosity_ratio.source.clone()),
                TurbulenceSpec::LengthScale => {
                    Setting::new(&of_physics, &name(w("Size of the eddies", "Størrelsen på virvlene")), length_text(t.length_scale.value), "", t.length_scale.source.clone())
                }
            });
        }
        if !r.domain.is_inside() && r.sea_mesh.is_none() {
            let (lengths, source) = crate::values::domain_free_lengths(case, r);
            let lengths = if nb { norwegian(&lengths, &[("part lengths", "ganger delenes lengde")]) } else { lengths };
            out.push(Setting::new(of_mesh, &of(w("Free lengths around the parts", "Fri lengde rundt delene")), lengths, "", source));
        }
    }
    for s in setup.solids.iter() {
        let v = &s.properties.value;
        let says = format!("{}: {} kg/m³, {} J/(kg·K)", s.material, num(v.density), num(v.specific_heat));
        out.push(Setting::new(&of_physics, &format!("{} {}", w("Material of", "Materialet i"), s.name), says, "", s.properties.source.clone()));
    }
    let planned = case.active_mesh().filter(|m| m.kind.is_automated() && !case.meshes_from_sea_plan()).and_then(|_| crate::fv::automated_plan(case).ok());
    let rows = planned.as_ref().map_or(vec![], crate::automesh::plan_rows);
    out.extend(rows.into_iter().filter(|r| as_planned || !r.auto).map(|r| Setting::new(of_mesh, r.label, r.text, "", r.source)));
    out.extend(numerics(case, nb));
    out
}

/// How the solver computes: the order of its schemes, and what the user has set for it.
fn numerics(case: &Case, nb: bool) -> Vec<Setting> {
    const ORDERS: [&str; 3] = ["momentum_convection", "turbulence_convection", "time_order"];
    // told with the solver and the device, or without a say in the answer
    const ELSEWHERE: [&str; 4] = ["collision", "device", "step_size", "threads"];
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let text = |v: &Value| v.as_str().map_or_else(|| v.to_string(), str::to_string);
    let rows = crate::values::solver_rows(case, false).into_iter().filter(|r| {
        let field = r["field"].as_str().unwrap_or_default();
        r["used"] != false && (ORDERS.contains(&field) || r["locked"] == true && !ELSEWHERE.contains(&field))
    });
    let told = rows.map(|r| {
        // (the row of the precision has its value where the others have their name)
        let (name, value) = if r["field"] == "precision" { (w("Precision", "Presisjon"), &r["label"]) } else { (text(&r["label"]), r.get("value_label").unwrap_or(&r["value"])) };
        let source = serde_json::from_value(r["source"].clone()).unwrap_or(Source::User);
        Setting::new(&w("Solver", "Løser"), &name, text(value), "", source)
    });
    told.collect()
}

/// The lengths of a box along X, Y and Z, all in the unit that suits the longest: "70 × 50 × 17 mm".
fn box_text(size: [f64; 3]) -> String {
    let longest = size.into_iter().fold(0.0, f64::max);
    let (k, unit) = match shown_in("m") {
        "m" if longest < 1.0 => (1e3, "mm"),
        unit => (shown(1.0, "m").0, unit),
    };
    let [x, y, z] = size.map(|v| num(v * k));
    format!("{x} × {y} × {z} {unit}")
}

/// The groups of rows the report shows, in Norwegian where `nb`: the names of settings that few cases have stay English,
/// as Studio shows them.
pub fn groups(case: &Case, nb: bool) -> Vec<RunGroup> {
    let setup = &case.setup;
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let mut out = vec![];
    let mut group = |title: String, rows: Vec<RunRow>| {
        if !rows.is_empty() {
            out.push(RunGroup { title, rows });
        }
    };
    let used = physics_in_use(case);
    for p in &used {
        let title = w("Physics", "Fysikk");
        // (the key facts have the fluid of the only one)
        let of = (used.len() > 1).then(|| row("Fluid", fluids(case, p)));
        let rows = of.into_iter().chain(physics(case, p, nb)).collect();
        group(if used.len() > 1 { format!("{title}: {}", p.name) } else { title }, rows);
    }
    let several = setup.regions.len() > 1;
    for r in setup.regions.iter() {
        let title = |t: String| if several { format!("{t}: {}", r.name) } else { t };
        group(title(w("Boundaries", "Grenseflater")), r.boundaries.iter().map(|b| boundary(case, r, b, nb)).collect());
        let named = |list: &'static str, name: &str, now: Value, said| with_rest(case, &["regions", &r.name, list, name], &now, said);
        group(title(w("Zones", "Soner")), r.zones.iter().map(|z| named("zones", &z.name, of(z), models::zone(z, nb))).collect());
        let pairs = r.periodic.iter().map(|p| named("periodic", &p.name, of(p), models::periodic(case, p, nb)));
        group(title(w("Periodic pairs", "Periodiske par")), pairs.collect());
        let joints = r.interfaces.iter().map(|i| named("interfaces", &i.name, of(i), models::interface(case, i, nb)));
        group(title(w("Mesh interfaces", "Skjøter i meshet")), joints.collect());
    }
    let mut solids: Vec<RunRow> = setup.solids.iter().map(|s| solid(case, s, nb)).collect();
    solids.extend(setup.solid_contacts.iter().map(|c| row(&format!("{} {} {}", c.solids[0], w("and", "og"), c.solids[1]), joint(&c.joint, nb))));
    // (two that touch and have no joint of their own)
    let (parts, joints) = (setup.solids.iter().filter(|s| matches!(s.shape, SolidShape::Part { .. })).count(), setup.solid_contacts.len());
    if joints < parts * parts.saturating_sub(1) / 2 {
        let others = if joints > 0 { w("Others that touch", "Andre som berører hverandre") } else { w("Solids that touch", "De som berører hverandre") };
        solids.push(row(&others, joint(&Joint::Perfect, nb)));
    }
    group(w("Solids", "Faste stoffer"), solids);
    let bodies = setup.bodies.iter().map(|b| with_rest(case, &["bodies", &b.name], &of(b), models::body(b, nb)));
    group(w("Bodies", "Legemer"), bodies.collect());
    let injectors = setup.injectors.iter().map(|i| with_rest(case, &["injectors", &i.name], &of(i), models::injector(i, nb)));
    group(w("Injectors of particles", "Injektorer for partikler"), injectors.collect());
    let structures = setup.fsi.iter().map(|f| with_rest(case, &["fsi", &f.name], &of(f), models::structure(case, f, nb)));
    group(w("Structures that the flow moves", "Konstruksjoner som strømmen flytter"), structures.collect());
    // what few cases have, by the names and values of its settings
    let j = of(setup);
    group(w("Coordinate systems", "Koordinatsystemer"), plainly(case, &["frames"], &j["frames"]));
    let noise = given_in_words(case, &["acoustics"], &Value::Null, &j["acoustics"]);
    group(w("Far-field noise", "Støy på avstand"), noise.into_iter().map(|(name, value)| row(&upper_first(&name), value)).collect());
    out
}

fn row(name: &str, value: String) -> RunRow {
    RunRow { name: name.into(), value, yours: None }
}

/// An object as its file has it.
fn of(object: &impl serde::Serialize) -> Value {
    serde_json::to_value(object).unwrap_or_default()
}

/// The row of the object `now` at `path`: what is said of it and the settings that this tells, `said`, then the other
/// settings by their names and values.
fn with_rest(case: &Case, path: &[&str], now: &Value, said: (String, Vec<&'static str>)) -> RunRow {
    let rest = given_in_words(case, path, &keep(now, &said.1), now);
    row(path.last().unwrap_or(&""), sentence(said.0, rest))
}

/// What is told first, then each setting by its name and value.
fn sentence(first: String, rest: Vec<(String, String)>) -> String {
    let rest = rest.into_iter().map(|(name, value)| format!("{name} {value}"));
    std::iter::once(first).filter(|f| !f.is_empty()).chain(rest).collect::<Vec<_>>().join("; ")
}

/// A row for each object of the list `list` at `path`, by the names and values of its settings.
fn plainly(case: &Case, path: &[&str], list: &Value) -> Vec<RunRow> {
    let objects = list.as_array().into_iter().flatten();
    let rows = objects.filter_map(|o| {
        let name = o["name"].as_str()?;
        let given = given_in_words(case, &[path, &[name]].concat(), &keep(o, &["name", "provenance"]), o);
        Some(row(name, sentence(String::new(), given)))
    });
    rows.collect()
}

/// `of` with nothing but the settings `names`, each a path of keys with dots between: what has been told already.
fn keep(of: &Value, names: &[&str]) -> Value {
    keep_in(Value::Object(Map::new()), of, names)
}

/// `out` with the settings `names` as `of` has them.
fn keep_in(mut out: Value, of: &Value, names: &[&str]) -> Value {
    for name in names {
        let keys: Vec<&str> = name.split('.').collect();
        let Some(v) = keys.iter().try_fold(of, |v, k| v.get(k)) else { continue };
        let at = keys.iter().fold(&mut out, |o, k| {
            if !o.is_object() {
                *o = json!({});
            }
            o.as_object_mut().expect("just made one").entry(*k).or_insert(Value::Null)
        });
        *at = v.clone();
    }
    out
}

/// Whether the lattice solver runs the case: it has an eddy model of its own, which the report's settings tell.
fn on_lattice(case: &Case) -> bool {
    matches!(case.solver.method, SolverMethod::Lbm { .. })
}

/// What physics `p` takes into account.
fn physics(case: &Case, p: &Continuum, nb: bool) -> Vec<RunRow> {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let mut rows = vec![];
    if !on_lattice(case) {
        let yours = p.turbulence_choice.as_ref().map(|c| !c.is_auto());
        rows.push(RunRow { name: w("Turbulence model", "Turbulensmodell"), value: p.turbulence.label().into(), yours });
    }
    if let Some(g) = p.gravity {
        let size = g.iter().map(|x| x * x).sum::<f64>().sqrt();
        rows.push(row(&w("Gravity", "Tyngdekraft"), format!("{} {} {}", written(size, "m/s²", num), w("along", "langs"), direction_words(g))));
    }
    let fluids: Vec<Material> = names_of_fluids(p).into_iter().filter_map(|f| case.setup.material(f)).collect();
    if let Some(e) = &p.energy {
        rows.push(row(&w("Temperature at the start", "Temperatur ved start"), temperature(e.initial_temperature)));
        rows.extend(fluids.iter().filter_map(|m| heat_in(m, nb)));
        let from = e.reference_temperature.filter(|_| e.buoyancy);
        let from = from.map(|t| format!("; {} {}", w("it has its density at", "den har tettheten sin ved"), temperature(t))).unwrap_or_default();
        let rises = if e.buoyancy { w("rises: buoyancy is on", "stiger: oppdrift er på") } else { w("does not rise: buoyancy is off", "stiger ikke: oppdrift er av") };
        rows.push(row(&w("Warm fluid", "Varm fluid"), rises + &from));
        if e.turbulent_prandtl != Energy::PRANDTL_T && !matches!(p.turbulence, Turbulence::Laminar | Turbulence::Inviscid) {
            rows.push(row(&w("Turbulent Prandtl number", "Turbulent Prandtl-tall"), num(e.turbulent_prandtl)));
        }
        let radiation = e.radiation.as_ref().map_or_else(|| w("not taken into account", "ikke tatt med"), |r| models::radiation(r, nb));
        rows.push(row(&w("Thermal radiation", "Varmestråling"), radiation));
    }
    if case.solver.method.run_kind() != RunKind::Steady && !on_lattice(case) {
        let first = p.time_step.value;
        let step = if first > 0.0 { written(first, "s", num) } else { w("by the cells and the speed of the flow", "etter cellene og farten på strømmen") };
        let varies = if p.time_step_varies() { w(" at first, then by the Courant number", " først, siden etter Courant-tallet") } else { String::new() };
        rows.push(RunRow { name: w("Time step", "Tidssteg"), value: step + &varies, yours: Some(p.time_step.locked) });
    }
    // (where a steady run starts does not tell where it ends)
    let start = |i: &Initial| match i {
        Initial::CalmWater { level } => Some(format!("{} {}", w("calm, with the surface at", "rolig, med overflaten på"), written(*level, "m", num))),
        _ if case.solver.method.run_kind() == RunKind::Steady => None,
        Initial::Uniform { velocity: [0.0, 0.0, 0.0] } => Some(w("at rest", "i ro")),
        Initial::Uniform { velocity } => Some(along(velocity.iter().map(|x| x * x).sum::<f64>().sqrt(), *velocity, nb)),
        Initial::FromInlets => Some(w("as at the inlet", "som ved innløpet")),
        Initial::Field { velocity } => Some(format!("({}) m/s", velocity.join(", "))),
    };
    let at_start = w("Flow at the start", "Strømmen ved start");
    let regions: Vec<&Region> = case.setup.regions.iter().filter(|r| r.physics == p.name).collect();
    if regions.iter().any(|r| r.initial.is_none()) {
        rows.extend(start(&p.initial).map(|s| row(&at_start, s)));
    }
    rows.extend(regions.iter().filter_map(|r| Some(row(&format!("{at_start}: {}", r.name), start(r.initial.as_ref()?)?))));
    rows.extend(fluids.iter().flat_map(|m| models::material(m, nb)));
    let (of_models, mut told) = models::of_physics(case, p, nb);
    rows.extend(of_models);
    told.extend([
        "name",
        "phases",
        "time",
        "time_step",
        "turbulence",
        "turbulence_choice",
        "gravity",
        "initial",
        "provenance",
        "energy.initial_temperature",
        "energy.buoyancy",
        "energy.reference_temperature",
        "energy.turbulent_prandtl",
    ]);
    told.extend(["energy.radiation.model", "energy.radiation.order", "energy.radiation.absorption", "energy.radiation.scattering", "energy.radiation.refractive_index"]);
    let now = of(p);
    let known = keep_in(models::as_standard(p), &now, &told);
    rows.extend(given_in_words(case, &["physics", &p.name], &known, &now).into_iter().map(|(name, value)| row(&upper_first(&name), value)));
    rows
}

/// "5 m/s along +X".
fn along(speed: f64, direction: [f64; 3], nb: bool) -> String {
    format!("{} {} {}", written(speed, "m/s", num), if nb { "langs" } else { "along" }, direction_words(direction))
}

/// What boundary `b` of region `r` does, and where it is.
fn boundary(case: &Case, r: &Region, b: &Boundary, nb: bool) -> RunRow {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let p = case.setup.physics.by_name(&r.physics);
    // the way it comes in where a flow or a pressure is given
    let way = |d: &Option<[f64; 3]>| d.map_or_else(|| w("normal to the boundary", "vinkelrett på flaten"), |d| format!("{} {}", w("along", "langs"), direction_words(d)));
    let kind = match &b.kind {
        BoundaryKind::Inlet { speed, direction, given } => {
            let turned = (*given != InletGiven::Normal).then_some(*direction);
            let comes = match (&b.wind, &b.profile, &b.tables.speed) {
                // (its speed follows from that, in the solver of one fluid; the others go by the speed)
                _ if b.mass_flow.is_some() && case.runner() == Some(Runner::OneFluid) => format!("{} {}", written(b.mass_flow.unwrap_or_default(), "kg/s", num), way(&turned)),
                (_, Some(from), _) => {
                    let of = from.table.as_ref().map_or_else(|| from.file.file_name().unwrap_or_default().to_string_lossy().into_owned(), |t| t.name.clone());
                    format!("{} {of}", w("with the velocities of the table", "med hastighetene i tabellen"))
                }
                (_, _, Some(table)) => format!("{} {}, {}", w("with a speed that follows the table", "med en fart som følger tabellen"), table.name, way(&turned)),
                (Some(wind), ..) => {
                    let (high, rough) = (written(wind.reference_height, "m", num), length_text(wind.roughness_length));
                    let blows = format!("{} {}: {}", w("a wind", "vind"), way(&turned), written(*speed, "m/s", num));
                    let over = if nb {
                        format!("i {high} høyde over bakke med ruhetslengde {rough}")
                    } else {
                        format!("at a height of {high} over ground with a roughness length of {rough}")
                    };
                    // (the finite volumes have them in their turbulence model)
                    let gusts = wind.gusts.filter(|_| on_lattice(case)).map(|g| {
                        let strong = g.intensity.map(|i| format!("{} % {}", num(100.0 * i), w("of its speed", "av farten")));
                        let long = g.length.map(|l| format!("{} {}", written(l, "m", num), w("long", "lange")));
                        let of: Vec<String> = [strong, long].into_iter().flatten().collect();
                        format!(", {}{}", w("with gusts", "med vindkast"), if of.is_empty() { String::new() } else { format!(" ({})", of.join(", ")) })
                    });
                    format!("{blows} {over}{}", gusts.unwrap_or_default())
                }
                _ => format!("{} {}", written(*speed, "m/s", num), way(&turned)),
            };
            // what that brings through the openings of a part
            let flow = case.inflow(b).map(|f| format!(" ({})", written(f.volume, "m³/s", num))).unwrap_or_default();
            format!("{}, {comes}{flow}", w("inlet", "innløp"))
        }
        BoundaryKind::MassFlowInlet { mass_flow_rate, direction } => format!("{}, {} {}", w("inlet", "innløp"), written(*mass_flow_rate, "kg/s", num), way(direction)),
        BoundaryKind::VolumeFlowInlet { volume_flow_rate, direction } => format!("{}, {} {}", w("inlet", "innløp"), written(*volume_flow_rate, "m³/s", num), way(direction)),
        // what comes in there gets its speed from the pressure that pushes it, as in a room where nothing blows
        BoundaryKind::TotalPressureInlet { total_pressure: 0.0, direction: None, .. } => w("open to fluid at rest (total pressure 0 Pa)", "åpen mot fluid i ro (totaltrykk 0 Pa)"),
        BoundaryKind::TotalPressureInlet { total_pressure, direction, .. } => {
            format!("{}, {} {} {}", w("inlet", "innløp"), w("total pressure", "totaltrykk"), written(*total_pressure, "Pa", num), way(direction))
        }
        BoundaryKind::FreeStream { mach, direction, pressure, temperature: warm } => {
            let speed = format!("Mach {} {}", num(*mach), way(&Some(*direction)));
            format!("{}, {speed}; {} {}; {}", w("free stream", "fri strøm"), w("pressure", "trykk"), written(*pressure, "Pa", num), temperature(*warm))
        }
        BoundaryKind::Outlet { pressure } => format!("{}, {} {}", w("outlet", "utløp"), w("pressure", "trykk"), written(*pressure, "Pa", num)),
        BoundaryKind::Outflow { split } => format!("{}, {} % {}", w("outlet", "utløp"), num(100.0 * split), w("of what comes in", "av det som kommer inn")),
        BoundaryKind::Wall { slip: false } => w("wall", "vegg"),
        BoundaryKind::Wall { slip: true } => w("wall without friction", "vegg uten friksjon"),
        BoundaryKind::Symmetry => w("symmetry plane", "symmetriplan"),
        BoundaryKind::CalmSea { level, .. } => format!("{} {}", w("open to a calm sea, with its surface at", "åpen mot rolig sjø, med overflaten på"), written(*level, "m", num)),
        BoundaryKind::WaveInlet => w("waves come in", "bølger kommer inn"),
    };
    let mut says = vec![kind];
    says.extend(p.and_then(|p| p.energy.as_ref()).and_then(|e| heat(case, b, e.initial_temperature, nb)));
    if let Some(t) = b.turbulence.as_ref().filter(|_| p.is_some_and(|p| brings_turbulence(case, p, b))) {
        let eddies = match t.specification {
            TurbulenceSpec::ViscosityRatio => format!("ν_t/ν = {}", num(t.viscosity_ratio.value)),
            TurbulenceSpec::LengthScale => format!("{} {}", w("eddies of", "virvler på"), length_text(t.length_scale.value)),
        };
        says.push(format!("{} {} %, {eddies}", w("turbulence", "turbulens"), num(100.0 * t.intensity.value)));
    }
    says.extend(b.motion.as_ref().map(|m| moves(m, nb)));
    says.extend(b.roughness.as_ref().map(|r| {
        let words = r.summary();
        format!("{}: {}", w("rough", "ru"), if nb { norwegian(&words, &[("sand grain", "sandkorn"), ("roughness length", "ruhetslengde")]) } else { words })
    }));
    let node = format!("regions/{}/boundaries/{}", r.name, b.name);
    says.extend(b.functions.iter().map(|f| format!("{} = {}", words_by_type(case, &node, &f.field).unwrap_or_else(|| field_words(&f.field)), f.expression)));
    let (of_models, told) = models::at_boundary(p, b, nb);
    says.extend(of_models);
    let now = of(b);
    let own = of(&b.kind);
    let mut told: Vec<&str> = told.into_iter().chain(own.as_object().into_iter().flatten().map(|(k, _)| k.as_str())).collect();
    told.extend(["name", "group", "surfaces", "turbulence", "thermal", "motion", "roughness", "functions", "earlier", "provenance"]);
    if matches!(b.kind, BoundaryKind::Inlet { .. }) {
        told.extend(["wind.reference_height", "wind.roughness_length", "wind.gusts", "profile", "tables.speed", "mass_flow"]);
    }
    let rest = given_in_words(case, &["regions", &r.name, "boundaries", &b.name], &keep(&now, &told), &now);
    says.extend(rest.into_iter().map(|(name, value)| format!("{name} {value}")));
    says.extend(places(case, &b.surfaces, &b.name).map(|on| format!("{} {on}", w("on", "på"))));
    row(&b.name, says.join("; "))
}

/// How a wall moves.
fn moves(m: &WallMotion, nb: bool) -> String {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    match m {
        WallMotion::Slides { velocity } => format!("{} {}", w("slides at", "glir med"), along(velocity.iter().map(|x| x * x).sum::<f64>().sqrt(), *velocity, nb)),
        WallMotion::Rotating { rpm, origin, axis } => {
            format!("{} {} rpm {} {} {} {}", w("turns at", "går rundt med"), num(*rpm), w("about", "om"), direction_words(*axis), w("through", "gjennom"), point(*origin, "m", num))
        }
        WallMotion::WithZone { zone } => format!("{} {zone}", w("turns with the zone", "går rundt med sonen")),
    }
}

/// Whether what comes in through `b` has the turbulence that is set there: a wind brings its own, and a laminar flow has none.
fn brings_turbulence(case: &Case, p: &Continuum, b: &Boundary) -> bool {
    !on_lattice(case) && !matches!(p.turbulence, Turbulence::Laminar | Turbulence::Inviscid) && b.kind.brings_turbulence() && b.wind.is_none()
}

/// What boundary `b` does with heat, where that is not for the flow to say. `start`: the temperature that the flow starts
/// with (K), which is also that of what comes in where no other is given.
fn heat(case: &Case, b: &Boundary, start: f64, nb: bool) -> Option<String> {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let wall = matches!(b.kind, BoundaryKind::Wall { .. });
    Some(match b.heat_condition() {
        Some(ThermalBc::Temperature { value }) if wall => format!("{} {}", w("held at", "holdes på"), temperature(value)),
        Some(ThermalBc::Temperature { value }) if b.kind.lets_flow_in() => temperature(value),
        Some(ThermalBc::Temperature { value }) => format!("{} {}", w("what comes back in has", "det som kommer inn igjen, har"), temperature(value)),
        Some(ThermalBc::HeatFlux { value }) if value < 0.0 => format!("{} {}", w("takes heat out of the fluid,", "tar varme ut av fluiden,"), written(-value, "W/m²", num)),
        Some(ThermalBc::HeatFlux { value }) => format!("{} {}", w("gives heat to the fluid,", "gir varme til fluiden,"), written(value, "W/m²", num)),
        Some(ThermalBc::Convection { htc, ambient }) => outside(htc, ambient, nb),
        Some(ThermalBc::Adiabatic) => w("lets no heat through", "slipper ikke varme gjennom"),
        // (a free stream has its own)
        None if b.kind.lets_flow_in() && !matches!(b.kind, BoundaryKind::FreeStream { .. }) => temperature(start),
        None if wall => {
            let solid = |s: &str| case.setup.solids.iter().any(|x| touches(x, s));
            match (b.surfaces.iter().any(|s| solid(s)), b.surfaces.iter().all(|s| solid(s))) {
                (false, _) => w("lets no heat through", "slipper ikke varme gjennom"),
                (true, true) => w("heat goes to and from the solids", "varme går til og fra de faste stoffene"),
                (true, false) => w("heat goes to and from the solids, and not through the rest", "varme går til og fra de faste stoffene, og ikke gjennom resten"),
            }
        }
        None => return None,
    })
}

/// Whether solid `x` has the surface `s` ("<part>/<surface>") of its part, or is a thin wall on it.
fn touches(x: &Solid, s: &str) -> bool {
    match &x.shape {
        SolidShape::Part { part } => s.strip_prefix(part.as_str()).is_some_and(|rest| rest.starts_with('/')),
        SolidShape::ThinWall { surfaces, .. } => surfaces.iter().any(|x| x == s),
    }
}

/// A temperature as it was given: "293.15 K", "20 °C".
fn temperature(kelvin: f64) -> String {
    written(kelvin, "K", |v| ((100.0 * v).round() / 100.0).to_string())
}

/// "10 W/(m²·K) to surroundings at 20 °C".
fn outside(coefficient: f64, ambient: f64, nb: bool) -> String {
    format!("{} {} {}", written(coefficient, "W/(m²·K)", num), if nb { "til omgivelser på" } else { "to surroundings at" }, temperature(ambient))
}

/// The surfaces `of` as a reader would name them: a part by its name where they are all of it, a side of the box by its
/// axis. None where the name `called`, which the row has already, says the one there is.
fn places(case: &Case, of: &[String], called: &str) -> Option<String> {
    let mut named: Vec<String> = vec![];
    for s in of {
        let part = s.split_once('/').and_then(|(p, _)| case.setup.parts.by_name(p)).filter(|p| p.surfaces.iter().all(|x| of.contains(&format!("{}/{x}", p.name))));
        let name = match part {
            Some(p) => p.name.clone(),
            None if s.starts_with("domain/") => surface_label(s),
            None => s.clone(),
        };
        if !named.contains(&name) {
            named.push(name);
        }
    }
    if named.is_empty() || matches!(&named[..], [one] if called.ends_with(one.as_str())) {
        return None;
    }
    Some(some_of(named))
}

/// What solid `s` is made of, the heat it makes, and what it meets where that is not the fluid.
fn solid(case: &Case, s: &Solid, nb: bool) -> RunRow {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    let conducts = match s.properties.value.orthotropic {
        Some([x, y, z]) => format!("({}, {}, {}) W/(m·K)", num(x), num(y), num(z)),
        None => written(s.properties.value.conductivity, "W/(m·K)", num),
    };
    let mut says = vec![format!("{}, {conducts}", s.material)];
    says.extend(s.heat_source.as_ref().map(|h| match h {
        HeatSource::Total { value } => format!("{} {}", w("makes", "lager"), written(*value, "W", num)),
        HeatSource::PerVolume { value } => format!("{} {}", w("makes", "lager"), written(*value, "W/m³", num)),
    }));
    let meets = |c: &SolidBc| match *c {
        SolidBc::Temperature { value } => format!("{} {}", w("held at", "holdes på"), temperature(value)),
        SolidBc::HeatFlux { value } if value < 0.0 => format!("{} {}", w("loses", "mister"), written(-value, "W/m²", num)),
        SolidBc::HeatFlux { value } => format!("{} {}", w("gets", "får"), written(value, "W/m²", num)),
        SolidBc::Convection { coefficient, ambient } => outside(coefficient, ambient, nb),
        SolidBc::Adiabatic => w("no heat goes through", "ingen varme går gjennom"),
    };
    if let SolidShape::ThinWall { surfaces, thickness, outside } = &s.shape {
        let on = places(case, surfaces, "").unwrap_or_default();
        says.push(format!("{} {} {on}", length_text(*thickness), w("thick, on", "tykt, på")));
        says.push(format!("{}: {}", w("outside", "utenfor"), meets(outside)));
    }
    says.extend(s.outside.as_ref().map(|c| format!("{}: {}", w("where it meets nothing", "der det ikke møter noe"), meets(c))));
    says.extend(s.boundaries.iter().map(|b| format!("{}: {}", places(case, &b.surfaces, "").unwrap_or_default(), meets(&b.condition))));
    let told = vec!["name", "shape", "material", "properties", "heat_source", "boundaries", "outside", "provenance"];
    with_rest(case, &["solids", &s.name], &of(s), (says.join("; "), told))
}

/// How two solids that touch pass heat to each other.
fn joint(j: &Joint, nb: bool) -> String {
    let w = |en: &str, no: &str| if nb { no } else { en }.to_string();
    match *j {
        Joint::Perfect => w("joined as one piece", "sammen som ett stykke"),
        Joint::Resistance { value } => format!("{} {}", w("a joint that resists heat by", "en skjøt som holder igjen varme med"), written(value, "m²·K/W", num)),
        Joint::Layer { thickness, conductivity } => {
            format!("{} {} {} {}", w("a layer between them,", "et lag mellom dem,"), length_text(thickness), w("of", "med"), written(conductivity, "W/(m·K)", num))
        }
        Joint::Insulated => w("no heat goes between them", "ingen varme går mellom dem"),
    }
}
