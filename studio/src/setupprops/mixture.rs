// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' mixture model, and of the dispersed phase at a boundary: the phase
//! model's choice (one fluid, a free surface, or one fluid carrying a dispersed phase), what
//! the dispersed phase is (gas bubbles, droplets or solid particles) and its diameter, the drag
//! law of its slip, hindered settling with the Richardson–Zaki exponent, the packing limit, the
//! mixture viscosity, turbulent dispersion, where it starts at another fraction, and its
//! injections (aerators, spargers, feeds); at a boundary the volume fraction that comes in, or
//! degassing. Each change is a `mixture.set`, `injection.set`, `injection.remove` or
//! `boundary.dispersed` command.

use super::{text, Panel, SET};
use eframe::egui;
use fluidcraft_case::mixture::{Dispersed, DispersedBc, FractionStart, Injection, InjectionPlace, InjectionRate, Mixture, MixtureViscosity, SlipLaw};
use fluidcraft_case::multiphase::StartRegion;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Phases, Setup, Turbulence, ZoneShape};
use fluidcraft_case::species::{library_gas, LIBRARY};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// kg/s.
const MASS_FLOW: Dim = Dim::MASS_FLOW;
/// m³/s.
const VOLUME_FLOW: Dim = Dim::VOLUME_FLOW;
/// N/m.
const SURFACE_TENSION: Dim = Dim::FORCE_PER_LENGTH;

/// The fields of an injection, as the last part of its keys (`injection.<name>.<field>`).
const INJECTION_FIELDS: [&str; 14] =
    ["remove", "place", "boundary", "rate", "amount", "start", "duration", "shape.type", "shape.centre", "shape.radius", "shape.min", "shape.max", "shape.axis", "shape.length"];

/// `k` split into the name in front and the field at its end, `<name>.<field>`, for one of
/// `fields` (names may hold dots, fields are known).
fn split<'a>(k: &'a str, fields: &[&'static str]) -> Option<(&'a str, &'static str)> {
    fields.iter().find_map(|f| Some((k.strip_suffix(f)?.strip_suffix('.')?, *f)))
}

fn options(list: &[(&str, &str)]) -> Vec<(String, String, Option<String>)> {
    list.iter().map(|(v, l)| (v.to_string(), l.to_string(), None)).collect()
}

/// What the dispersed phase is, as the panel's drop-down names it.
fn kind(d: &Dispersed) -> &'static str {
    match d {
        Dispersed::Bubbles { .. } => "bubbles",
        Dispersed::Material { .. } => "droplets",
        Dispersed::Particles { .. } => "particles",
    }
}

fn viscosity_id(v: MixtureViscosity) -> String {
    serde_json::to_value(v).ok().and_then(|j| j.as_str().map(String::from)).unwrap_or_default()
}

/// A zone where a new injection or a zone made from a boundary injection puts the dispersed
/// phase in: a thin plate 0.2 m across on the floor, like a diffuser grid.
fn plate() -> ZoneShape {
    ZoneShape::Box { min: [-0.1, -0.1, 0.0], max: [0.1, 0.1, 0.02] }
}

/// The phase model as the Phases row shows it: one fluid, a free surface, or one fluid with a
/// dispersed phase (the mixture model).
pub(super) fn phase_value(c: &Continuum) -> &'static str {
    if c.mixture.is_some() {
        "mixture"
    } else if c.free_surface() {
        "free_surface"
    } else {
        "single"
    }
}

/// The Phases row's options (`opts`, from the case) with the mixture beside one fluid and a
/// free surface.
pub(super) fn phase_options(c: &Continuum, mut opts: Vec<(String, String, Option<String>)>) -> Vec<(String, String, Option<String>)> {
    if c.mixture.is_some() {
        for o in opts.iter_mut().filter(|o| o.0 == "free_surface") {
            o.2.get_or_insert_with(|| "switch the dispersed phase off first: pick one fluid".to_string());
        }
    }
    let why = c.free_surface().then(|| "the mixture model carries a dispersed phase in one fluid: pick one fluid first".to_string());
    opts.push(("mixture".into(), "Mixture (dispersed phase)".into(), why));
    opts
}

/// The command for a change of the Phases row that the mixture model answers: `mixture` (one
/// fluid with the usual dispersed phase in it), or `single` while the mixture model is on (its
/// dispersed phase off). None for every other change, which `physics.set` makes.
pub(super) fn phases_edit(s: &Setup, c: &Continuum, key: &str, new: &Value) -> Option<(&'static str, Value)> {
    if key != "phases" {
        return None;
    }
    match new.as_str()? {
        "mixture" if c.mixture.is_none() => mixture_edit(s, c, "mixture", json!(true)),
        "single" if c.mixture.is_some() => Some(("mixture.set", json!({"physics": c.name, "mixture": null}))),
        _ => None,
    }
}

/// Whether `key` of a physics' panel belongs to the mixture panel.
pub(super) fn is_mixture_key(key: &str) -> bool {
    key == "mixture" || key.starts_with("mixture.") || key.starts_with("injection.")
}

/// The command for a change of the mixture panel of physics `c`: `mixture` (on/off),
/// `mixture.<field>` (dispersed: bubbles, droplets or particles; gas; material;
/// particle_density; diameter; drag: schiller_naumann, ishii_zuber or terminal_velocity;
/// terminal_velocity; surface_tension; hindered_settling; exponent, and exponent.reset for the
/// automatic one; packing_limit; viscosity; turbulent_schmidt; acceleration; initial),
/// `mixture.start.add`, `mixture.start.<i>.<field>` (fraction; type, layer or box; from and to
/// of a layer; min and max of a box), `mixture.start.<i>.remove`, `injection.add`,
/// `injection.<name>.remove` and `injection.<name>.<field>` (place, zone or boundary; boundary;
/// rate, mass_flow or volume_flow; amount; start; duration with 0 for "to the end";
/// shape.type; shape.<field>).
pub(super) fn mixture_edit(s: &Setup, c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    if key == "mixture" {
        let m = if new.as_bool()? {
            let Phases::Single { material } = &c.phases else { return None };
            Some(Mixture::default_for(s.material(material).as_ref()))
        } else {
            None
        };
        return Some(("mixture.set", json!({"physics": physics, "mixture": m})));
    }
    let m = c.mixture.as_ref()?;
    if let Some(k) = key.strip_prefix("injection.") {
        return injection_edit(s, c, m, k, new);
    }
    let mut x = m.clone();
    let index = |i: &str, len: usize| i.parse::<usize>().ok().filter(|&i| i < len);
    match key.strip_prefix("mixture.")?.split('.').collect::<Vec<_>>().as_slice() {
        ["dispersed"] => {
            // the usual size and drag of the new kind
            let (d, size) = match new.as_str()? {
                "bubbles" => (Dispersed::air_bubbles(), 3e-3),
                "droplets" => {
                    let continuous = match &c.phases {
                        Phases::Single { material } => material.as_str(),
                        Phases::FreeSurface { liquid, .. } => liquid.as_str(),
                    };
                    // water drops in a gas; in a liquid another liquid of the case (oil in water)
                    let liquid = s.materials.iter().find(|x| x.density > 100.0 && !x.name.eq_ignore_ascii_case(continuous)).map(|x| x.name.clone());
                    let material = match s.material(continuous) {
                        Some(x) if x.density > 100.0 => liquid.unwrap_or_else(|| "Sea water".into()),
                        _ => "Water".into(),
                    };
                    (Dispersed::Material { material }, 5e-5)
                }
                "particles" => (Dispersed::sand(), 2e-4),
                _ => return None,
            };
            let fresh = Mixture::new(d, size);
            x.dispersed = fresh.dispersed;
            x.diameter = fresh.diameter;
            x.drag = fresh.drag;
        }
        ["gas"] => {
            let Dispersed::Bubbles { .. } = x.dispersed else { return None };
            x.dispersed = Dispersed::Bubbles { gas: new.as_str()?.to_string() };
        }
        ["material"] => {
            let Dispersed::Material { .. } = x.dispersed else { return None };
            x.dispersed = Dispersed::Material { material: new.as_str()?.to_string() };
        }
        ["particle_density"] => {
            let Dispersed::Particles { density, .. } = &mut x.dispersed else { return None };
            *density = new.as_f64()?;
        }
        ["diameter"] => x.diameter = new.as_f64()?,
        ["drag"] => {
            x.drag = match new.as_str()? {
                "schiller_naumann" => SlipLaw::SchillerNaumann,
                "ishii_zuber" => SlipLaw::IshiiZuber,
                // starting from what the law so far gives
                "terminal_velocity" => {
                    let u = m.slip(s, c).ok().filter(|sl| sl.gravity > 0.0).map(|sl| sl.terminal(sl.gravity)).filter(|u| u.is_finite() && *u > 0.0);
                    SlipLaw::TerminalVelocity { velocity: u.unwrap_or(0.01) }
                }
                _ => return None,
            }
        }
        ["terminal_velocity"] => {
            let SlipLaw::TerminalVelocity { .. } = x.drag else { return None };
            x.drag = SlipLaw::TerminalVelocity { velocity: new.as_f64()? };
        }
        ["surface_tension"] => x.surface_tension = new.as_f64()?,
        ["hindered_settling"] => x.hindered_settling = new.as_bool()?,
        ["exponent"] => x.exponent.set(new.as_f64()?),
        ["exponent", "reset"] => x.exponent.reset_to_auto(),
        ["packing_limit"] => x.packing_limit = new.as_f64()?,
        ["viscosity"] => x.viscosity = MixtureViscosity::ALL.into_iter().find(|v| new.as_str() == Some(viscosity_id(*v).as_str()))?,
        ["turbulent_schmidt"] => x.turbulent_schmidt = new.as_f64()?,
        ["acceleration"] => x.acceleration = new.as_bool()?,
        ["initial"] => x.initial = new.as_f64()?,
        ["start", "add"] => {
            // a layer above the highest one so far, or a 0.1 m bed on the floor
            let top = x.start.iter().filter_map(|st| if let StartRegion::Layer { to, .. } = st.region { Some(to) } else { None }).fold(0.0, f64::max);
            x.start.push(FractionStart { region: StartRegion::Layer { from: top, to: top + 0.1 }, fraction: 0.1 });
        }
        ["start", i, "remove"] => {
            let i = index(i, x.start.len())?;
            x.start.remove(i);
        }
        ["start", i, field] => {
            let i = index(i, x.start.len())?;
            let st = &mut x.start[i];
            let v3 = |v: &Value| -> Option<[f64; 3]> { serde_json::from_value(v.clone()).ok() };
            match (*field, &mut st.region) {
                ("fraction", _) => st.fraction = new.as_f64()?,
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
    Some(("mixture.set", json!({"physics": physics, "mixture": x})))
}

/// The command for a change of an injection (`k` is the key after `injection.`).
fn injection_edit(s: &Setup, c: &Continuum, m: &Mixture, k: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    if k == "add" {
        let name = (1..).map(|i| if i == 1 { "Aerator".to_string() } else { format!("Aerator {i}") }).find(|n| !m.injections.iter().any(|j| &j.name == n))?;
        let inj = Injection { name, place: InjectionPlace::Zone { shape: plate() }, rate: InjectionRate::VolumeFlow(1e-4), start: 0.0, duration: None };
        return Some(("injection.set", json!({"physics": physics, "injection": inj})));
    }
    let (name, field) = split(k, &INJECTION_FIELDS)?;
    let inj = m.injections.iter().find(|j| j.name == name)?;
    if field == "remove" {
        return Some(("injection.remove", json!({"physics": physics, "name": name})));
    }
    let mut x = inj.clone();
    match field {
        "place" => {
            x.place = match (new.as_str()?, &inj.place) {
                ("zone", InjectionPlace::Boundary { .. }) => InjectionPlace::Zone { shape: plate() },
                // the first wall of the physics' regions: a porous floor, a diffuser plate
                ("boundary", InjectionPlace::Zone { .. }) => {
                    let mut all = s.regions.iter().filter(|r| r.physics == c.name).flat_map(|r| r.boundaries.iter());
                    let b = all.find(|b| matches!(b.kind, BoundaryKind::Wall { .. }))?;
                    InjectionPlace::Boundary { boundary: b.name.clone() }
                }
                _ => return None,
            }
        }
        "boundary" => {
            let InjectionPlace::Boundary { .. } = inj.place else { return None };
            x.place = InjectionPlace::Boundary { boundary: new.as_str()?.to_string() };
        }
        "rate" => {
            // the same amount in the other measure, at the dispersed phase's density
            let rho = m.slip(s, c).ok().map(|sl| sl.rho_d).filter(|r| r.is_finite() && *r > 0.0).unwrap_or(1.0);
            x.rate = match (new.as_str()?, inj.rate) {
                ("mass_flow", InjectionRate::VolumeFlow(q)) => InjectionRate::MassFlow(q * rho),
                ("volume_flow", InjectionRate::MassFlow(f)) => InjectionRate::VolumeFlow(f / rho),
                _ => return None,
            }
        }
        "amount" => {
            let v = new.as_f64()?;
            x.rate = match inj.rate {
                InjectionRate::MassFlow(_) => InjectionRate::MassFlow(v),
                InjectionRate::VolumeFlow(_) => InjectionRate::VolumeFlow(v),
            }
        }
        "start" => x.start = new.as_f64()?,
        "duration" => x.duration = new.as_f64().filter(|v| *v > 0.0),
        "shape.type" => {
            let InjectionPlace::Zone { shape } = &inj.place else { return None };
            x.place = InjectionPlace::Zone { shape: super::zones::reshaped(shape, new.as_str()?)? };
        }
        f => {
            let InjectionPlace::Zone { shape } = &inj.place else { return None };
            let mut j = serde_json::to_value(shape).ok()?;
            let k = f.strip_prefix("shape.")?;
            j.get(k)?;
            j[k] = new;
            x.place = InjectionPlace::Zone { shape: serde_json::from_value(j).ok()? };
        }
    }
    Some(("injection.set", json!({"physics": physics, "injection": x})))
}

/// The command for a change of a boundary's dispersed-phase rows: `dispersed.fraction` (the
/// volume fraction that comes in; null: the default) and `dispersed.degassing` (on/off).
pub(super) fn boundary_edit(region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let d = match key {
        "dispersed.fraction" => new.as_f64().map(|value| DispersedBc::Fraction { value }),
        "dispersed.degassing" => new.as_bool()?.then_some(DispersedBc::Degassing),
        _ => return None,
    };
    Some(("boundary.dispersed", json!({"region": region, "name": name, "dispersed": d})))
}

/// Short numbers for a read-only row.
fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{}", (x * 1000.0).round() / 1000.0)
    }
}

impl Panel<'_> {
    /// The dispersed phase of physics `c` (the mixture model): what it is, its size and drag,
    /// how it crowds, where it starts and its injections.
    pub(super) fn mixture(&mut self, ui: &mut egui::Ui, c: &Continuum, mats: &[(String, String, Option<String>)]) {
        let why_not = if c.mixture.is_some() {
            None
        } else if c.free_surface() {
            Some("the mixture model carries a dispersed phase in one fluid, not with a free surface")
        } else if c.species.is_some() {
            Some("gas mixtures and the mixture model do not go together yet: remove the gases first")
        } else if c.energy.is_some() {
            Some("heat is not carried with the mixture model yet: switch heat off first")
        } else {
            None
        };
        self.check(ui, "mixture", "Mixture (dispersed phase)", c.mixture.is_some(), why_not);
        let Some(m) = &c.mixture else { return };
        let kinds = options(&[("bubbles", "Gas bubbles"), ("droplets", "Droplets"), ("particles", "Solid particles")]);
        self.pick(ui, "mixture.dispersed", "Dispersed phase", kind(&m.dispersed), &kinds);
        match &m.dispersed {
            Dispersed::Bubbles { gas } => {
                let mut gases: Vec<(String, String, Option<String>)> = LIBRARY.iter().map(|g| (g.id.to_string(), format!("{} ({})", g.name, g.formula), None)).collect();
                let current = library_gas(gas).map_or(gas.as_str(), |g| g.id);
                if library_gas(gas).is_none() {
                    gases.push((gas.clone(), gas.clone(), None));
                }
                self.pick(ui, "mixture.gas", "   Gas", current, &gases);
            }
            Dispersed::Material { material } => self.pick(ui, "mixture.material", "   Droplet material", material, mats),
            Dispersed::Particles { density, .. } => self.num(ui, "mixture.particle_density", "   Particle density", *density, "kg/m³", Dim::DENSITY),
        }
        self.num(ui, "mixture.diameter", "   Diameter", m.diameter, "mm", Dim::LENGTH);
        let laws: Vec<(String, String, Option<String>)> = [SlipLaw::SchillerNaumann, SlipLaw::IshiiZuber, SlipLaw::TerminalVelocity { velocity: 0.0 }]
            .iter()
            .map(|l| (l.id().to_string(), l.label().to_string(), None))
            .collect();
        self.pick(ui, "mixture.drag", "Drag law", m.drag.id(), &laws);
        if let SlipLaw::TerminalVelocity { velocity } = m.drag {
            self.num(ui, "mixture.terminal_velocity", "   Terminal velocity", velocity, "m/s", Dim::VELOCITY);
        }
        if m.dispersed.is_fluid() && m.drag == SlipLaw::IshiiZuber {
            self.num(ui, "mixture.surface_tension", "   Surface tension", m.surface_tension, "N/m", SURFACE_TENSION);
        }
        // what the run takes for one of them alone in the still fluid
        if let Ok(sl) = m.slip(self.s, c) {
            if sl.gravity > 0.0 && sl.rho_d != sl.rho_c {
                let way = if sl.rho_d < sl.rho_c { "rises" } else { "settles" };
                let mut t = format!("{way} at {} m/s (particle Reynolds number {})", short(sl.terminal(sl.gravity)), short(sl.reynolds(sl.gravity)));
                if sl.fluid && m.drag == SlipLaw::IshiiZuber {
                    t.push_str(&format!(", Eötvös number {}", short(sl.eotvos(sl.gravity))));
                }
                text(ui, "   One alone in still fluid", t);
            }
        }
        self.check(ui, "mixture.hindered_settling", "Hindered settling", m.hindered_settling, None);
        if m.hindered_settling {
            self.exponent(ui, m);
        }
        self.num(ui, "mixture.packing_limit", "Packing limit", m.packing_limit, "", Dim::NONE);
        let viscosities: Vec<(String, String, Option<String>)> = MixtureViscosity::ALL.iter().map(|v| (viscosity_id(*v), v.label().to_string(), None)).collect();
        self.pick(ui, "mixture.viscosity", "Mixture viscosity", &viscosity_id(m.viscosity), &viscosities);
        if !matches!(c.turbulence, Turbulence::Laminar | Turbulence::Inviscid) {
            self.num(ui, "mixture.turbulent_schmidt", "Turbulent Schmidt number", m.turbulent_schmidt, "", Dim::NONE);
        }
        self.check(ui, "mixture.acceleration", "Slip from the flow's acceleration", m.acceleration, None);
        self.num(ui, "mixture.initial", "Starting volume fraction", m.initial, "", Dim::NONE);
        self.starts(ui, m);
        let boundaries: Vec<(String, String, Option<String>)> =
            self.s.regions.iter().filter(|r| r.physics == c.name).flat_map(|r| r.boundaries.iter()).map(|b| (b.name.clone(), b.name.clone(), None)).collect();
        for inj in &m.injections {
            self.injection(ui, inj, &boundaries);
        }
        crate::app::field(ui, "Injections");
        if ui.button("Add an injection").on_hover_text("An aerator, a sparger or a feed: the dispersed phase put in over a zone or through a boundary").clicked() {
            self.change("injection.add", Value::Null);
        }
        ui.end_row();
    }

    /// The Richardson–Zaki exponent: automatic (from the terminal Reynolds number) or the
    /// user's, with a Reset.
    fn exponent(&mut self, ui: &mut egui::Ui, m: &Mixture) {
        let (key, label) = ("mixture.exponent", "   Richardson–Zaki exponent");
        let e = &m.exponent;
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, Some(e.value), "", Dim::NONE, 90.0, "") {
                self.change(key, json!(v));
            }
            let explain = e.explain("Richardson–Zaki exponent");
            if e.is_auto() && !e.locked {
                ui.weak("Auto").on_hover_text(explain);
            } else {
                ui.colored_label(SET, "set by you").on_hover_text(explain);
                if ui.small_button("Reset").on_hover_text("Hand it back to FluidCraft: Richardson & Zaki's exponent for the terminal Reynolds number").clicked() {
                    self.change("mixture.exponent.reset", Value::Null);
                }
            }
        });
        ui.end_row();
    }

    /// Where the dispersed phase starts at another fraction: layers and boxes.
    fn starts(&mut self, ui: &mut egui::Ui, m: &Mixture) {
        let kinds = options(&[("layer", "Layer"), ("box", "Box")]);
        for (i, st) in m.start.iter().enumerate() {
            let k = |f: &str| format!("mixture.start.{i}.{f}");
            let (kind, label) = match st.region {
                StartRegion::Layer { .. } => ("layer", "Start layer"),
                StartRegion::Box { .. } => ("box", "Start box"),
            };
            crate::app::field(ui, label);
            crate::app::in_row(ui, |ui| {
                if let Some(v) = self.num_box(ui, &k("fraction"), label, Some(st.fraction), "", Dim::NONE, 60.0, "") {
                    self.change(&k("fraction"), json!(v));
                }
                ui.weak("volume fraction");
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
        if ui.button("Add a start").on_hover_text("Where the dispersed phase starts at another fraction: a layer between two heights (a suspension, a bed), or a box").clicked() {
            self.change("mixture.start.add", Value::Null);
        }
        ui.end_row();
    }

    /// One injection: where it puts the dispersed phase in, how much, and when.
    fn injection(&mut self, ui: &mut egui::Ui, inj: &Injection, boundaries: &[(String, String, Option<String>)]) {
        crate::app::field(ui, &format!("Injection \"{}\"", inj.name));
        if ui.small_button("Remove").clicked() {
            self.change(&format!("injection.{}.remove", inj.name), Value::Null);
        }
        ui.end_row();
        let k = |f: &str| format!("injection.{}.{f}", inj.name);
        let places = options(&[("zone", "In a zone"), ("boundary", "Through a boundary")]);
        match &inj.place {
            InjectionPlace::Boundary { boundary } => {
                self.pick(ui, &k("place"), "   Where", "boundary", &places);
                self.pick(ui, &k("boundary"), "   Boundary", boundary, boundaries);
            }
            InjectionPlace::Zone { shape } => {
                self.pick(ui, &k("place"), "   Where", "zone", &places);
                let shapes = options(&[("sphere", "Sphere"), ("box", "Box"), ("cylinder", "Cylinder")]);
                self.pick(ui, &k("shape.type"), "   Shape", super::zones::shape_id(shape), &shapes);
                match *shape {
                    ZoneShape::Sphere { centre, radius } => {
                        self.vec3(ui, &k("shape.centre"), "   Centre", centre, "m", Dim::LENGTH);
                        self.num(ui, &k("shape.radius"), "   Radius", radius, "m", Dim::LENGTH);
                    }
                    ZoneShape::Box { min, max } => {
                        self.vec3(ui, &k("shape.min"), "   From corner", min, "m", Dim::LENGTH);
                        self.vec3(ui, &k("shape.max"), "   To corner", max, "m", Dim::LENGTH);
                    }
                    ZoneShape::Cylinder { centre, axis, radius, length } => {
                        self.vec3(ui, &k("shape.centre"), "   Centre", centre, "m", Dim::LENGTH);
                        self.vec3(ui, &k("shape.axis"), "   Axis direction", axis, "", Dim::NONE);
                        self.num(ui, &k("shape.radius"), "   Radius", radius, "m", Dim::LENGTH);
                        self.num(ui, &k("shape.length"), "   Length along the axis", length, "m", Dim::LENGTH);
                    }
                }
            }
        }
        let rates = options(&[("mass_flow", "Mass flow"), ("volume_flow", "Volume flow")]);
        let (rate, label, value, unit, dim) = match inj.rate {
            InjectionRate::MassFlow(v) => ("mass_flow", "   Injected mass flow", v, "kg/s", MASS_FLOW),
            InjectionRate::VolumeFlow(v) => ("volume_flow", "   Injected volume flow", v, "m³/s", VOLUME_FLOW),
        };
        self.pick(ui, &k("rate"), "   Given as", rate, &rates);
        self.num(ui, &k("amount"), label, value, unit, dim);
        self.num(ui, &k("start"), "   Starts at", inj.start, "s", Dim::TIME);
        self.num(ui, &k("duration"), "   Lasts (0: to the end)", inj.duration.unwrap_or(0.0), "s", Dim::TIME);
    }

    /// The dispersed phase at a boundary of region `region`, when its physics has the mixture
    /// model: the volume fraction an inlet brings in (or an outlet's backflow), or degassing at a
    /// wall or symmetry plane.
    pub(super) fn boundary_mixture(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let Some(c) = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)) else { return };
        let Some(m) = &c.mixture else { return };
        match b.kind {
            BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. } => {
                let label = if matches!(b.kind, BoundaryKind::Inlet { .. }) { "Inlet volume fraction" } else { "Backflow volume fraction" };
                let current = match b.dispersed {
                    Some(DispersedBc::Fraction { value }) => Some(value),
                    _ => None,
                };
                let hint = format!("{} (the starting value)", m.initial);
                crate::app::field(ui, label);
                crate::app::in_row(ui, |ui| {
                    if let Some(v) = self.num_box(ui, "dispersed.fraction", label, current, "", Dim::NONE, 90.0, &hint) {
                        self.change("dispersed.fraction", json!(v));
                    }
                    ui.weak(m.dispersed.label());
                    if current.is_some() && ui.small_button("Default").clicked() {
                        self.change("dispersed.fraction", Value::Null);
                    }
                });
                ui.end_row();
            }
            BoundaryKind::Wall { .. } | BoundaryKind::Symmetry => {
                self.check(ui, "dispersed.degassing", "Degassing boundary", b.dispersed == Some(DispersedBc::Degassing), None);
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setupprops::{edit_for, show};
    use crate::setuptree::{Model, SetupNode};

    /// A wind tunnel of water: one fluid, to carry bubbles, grains or drops.
    fn session() -> fluidcraft_api::Session {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(json!({"template": "wind_tunnel", "speed": 0.5})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        let p = session.case.setup.physics.get(0).unwrap().name.clone();
        let water = json!({"name": p, "phases": {"type": "single", "material": "Water"}, "gravity": fluidcraft_case::setup::STANDARD_GRAVITY});
        fluidcraft_api::execute(&mut session, "physics.set", water).unwrap();
        session
    }

    fn physics(session: &fluidcraft_api::Session) -> String {
        session.case.setup.physics.get(0).unwrap().name.clone()
    }

    #[test]
    fn mixture_settings_are_commands_the_api_takes() {
        let mut session = session();
        let p = physics(&session);
        let node = SetupNode::Model(p.clone(), Model::Mixture);
        let phys = SetupNode::Physics(p.clone());
        let region = session.case.setup.regions.get(0).unwrap();
        let rname = region.name.clone();
        let all = |k: fn(&BoundaryKind) -> bool| region.boundaries.iter().filter(|b| k(&b.kind)).map(|b| b.name.clone()).collect::<Vec<_>>();
        let (inlet, outlet) = (all(|k| matches!(k, BoundaryKind::Inlet { .. }))[0].clone(), all(|k| matches!(k, BoundaryKind::Outlet { .. }))[0].clone());
        // the tunnel's sides degas; the part's surface is a porous floor
        let walls = all(|k| matches!(k, BoundaryKind::Wall { .. }));
        let (wall, floor) = (walls[0].clone(), walls.last().unwrap().clone());
        assert_ne!(wall, floor);
        let (bin, bout, bwall) = (SetupNode::Boundary(rname.clone(), inlet), SetupNode::Boundary(rname.clone(), outlet), SetupNode::Boundary(rname.clone(), wall.clone()));
        let steps: Vec<(&SetupNode, &str, Value)> = vec![
            (&phys, "phases", json!("mixture")),
            (&node, "mixture.diameter", json!(0.004)),
            (&node, "mixture.gas", json!("n2")),
            (&node, "mixture.drag", json!("schiller_naumann")),
            (&node, "mixture.drag", json!("ishii_zuber")),
            (&node, "mixture.surface_tension", json!(0.07)),
            (&node, "mixture.hindered_settling", json!(false)),
            (&node, "mixture.hindered_settling", json!(true)),
            (&node, "mixture.exponent", json!(3.0)),
            (&node, "mixture.exponent.reset", Value::Null),
            (&node, "mixture.packing_limit", json!(0.6)),
            (&node, "mixture.viscosity", json!("krieger_dougherty")),
            (&node, "mixture.turbulent_schmidt", json!(0.7)),
            (&node, "mixture.acceleration", json!(false)),
            (&node, "mixture.initial", json!(0.01)),
            (&node, "mixture.start.add", Value::Null),
            (&node, "mixture.start.0.fraction", json!(0.3)),
            (&node, "mixture.start.0.to", json!(0.2)),
            (&node, "mixture.start.0.type", json!("box")),
            (&node, "mixture.start.0.max", json!([1.0, 1.0, 0.3])),
            (&node, "mixture.start.0.remove", Value::Null),
            (&node, "injection.add", Value::Null),
            (&node, "injection.Aerator.amount", json!(2e-4)),
            (&node, "injection.Aerator.rate", json!("mass_flow")),
            (&node, "injection.Aerator.start", json!(1.0)),
            (&node, "injection.Aerator.duration", json!(10.0)),
            (&node, "injection.Aerator.shape.type", json!("cylinder")),
            (&node, "injection.Aerator.shape.radius", json!(0.2)),
            (&node, "injection.Aerator.place", json!("boundary")),
            (&node, "injection.Aerator.boundary", json!(floor.clone())),
            (&bin, "dispersed.fraction", json!(0.02)),
            (&bout, "dispersed.fraction", json!(0.0)),
            (&bwall, "dispersed.degassing", json!(true)),
            (&bwall, "dispersed.degassing", json!(false)),
            (&bin, "dispersed.fraction", Value::Null),
            (&node, "injection.Aerator.remove", Value::Null),
            (&node, "mixture.dispersed", json!("particles")),
            (&node, "mixture.particle_density", json!(2500.0)),
            (&node, "mixture.drag", json!("terminal_velocity")),
            (&node, "mixture.terminal_velocity", json!(0.02)),
            (&node, "mixture.dispersed", json!("droplets")),
            (&node, "mixture.material", json!("Water")),
            (&phys, "phases", json!("single")),
        ];
        for (n, key, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
            fluidcraft_api::execute(&mut session, id, params.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            match key {
                "phases" if v == "mixture" => assert_eq!(c.mixture.as_ref().unwrap().dispersed, Dispersed::air_bubbles(), "air bubbles in water"),
                "mixture.exponent" => assert!(c.mixture.as_ref().unwrap().exponent.locked),
                "mixture.exponent.reset" => assert!(c.mixture.as_ref().unwrap().exponent.is_auto()),
                "injection.Aerator.rate" => {
                    // 2e-4 m³/s of nitrogen at about 1.2 kg/m³
                    let InjectionRate::MassFlow(f) = c.mixture.as_ref().unwrap().injections[0].rate else { panic!("a mass flow") };
                    assert!((f / 2e-4 - 1.17).abs() < 0.05, "{f}");
                }
                "injection.Aerator.place" => assert_eq!(c.mixture.as_ref().unwrap().injections[0].place, InjectionPlace::Boundary { boundary: wall.clone() }),
                "injection.Aerator.boundary" => assert_eq!(c.mixture.as_ref().unwrap().injections[0].place, InjectionPlace::Boundary { boundary: floor.clone() }),
                "mixture.dispersed" if v == "droplets" => assert_eq!(c.mixture.as_ref().unwrap().dispersed, Dispersed::Material { material: "Sea water".into() }),
                "mixture.drag" if v == "terminal_velocity" => {
                    // starting from the settling velocity of the 0.2 mm grains, about 2 cm/s
                    let SlipLaw::TerminalVelocity { velocity } = c.mixture.as_ref().unwrap().drag else { panic!("a velocity") };
                    assert!(velocity > 0.01 && velocity < 0.04, "{velocity}");
                }
                _ => {}
            }
        }
        let c = session.case.setup.physics.by_name(&p).unwrap();
        assert!(c.mixture.is_none() && !c.free_surface());
    }

    #[test]
    fn the_mixture_panels_draw_each_value_once() {
        let mut session = session();
        let p = physics(&session);
        let region = session.case.setup.regions.get(0).unwrap().name.clone();
        let wall = session.case.setup.regions.get(0).unwrap().boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry)).unwrap().name.clone();
        let mut m = Mixture::air_bubbles();
        m.start.push(FractionStart { region: StartRegion::Box { min: [0.0; 3], max: [1.0; 3] }, fraction: 0.05 });
        m.start.push(FractionStart { region: StartRegion::Layer { from: 0.0, to: 0.1 }, fraction: 0.1 });
        m.injections.push(Injection { name: "Ring.1".into(), place: InjectionPlace::Zone { shape: ZoneShape::Cylinder { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 0.1, length: 0.02 } }, rate: InjectionRate::VolumeFlow(1e-4), start: 0.0, duration: None });
        m.injections.push(Injection { name: "Floor".into(), place: InjectionPlace::Boundary { boundary: wall.clone() }, rate: InjectionRate::MassFlow(1e-4), start: 2.0, duration: Some(5.0) });
        fluidcraft_api::execute(&mut session, "mixture.set", json!({"physics": p, "mixture": m})).unwrap();
        fluidcraft_api::execute(&mut session, "boundary.dispersed", json!({"region": region, "name": wall, "dispersed": {"type": "degassing"}})).unwrap();
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        let mut nodes = vec![SetupNode::Model(p.clone(), Model::Mixture), SetupNode::Model(p.clone(), Model::Phases), SetupNode::Physics(p.clone())];
        nodes.extend(session.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| SetupNode::Boundary(region.clone(), b.name.clone())));
        for n in &nodes {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, n)));
                // egui paints a warning when two widgets share an id
                let shapes = std::mem::take(&mut out.shapes);
                out.drop_without_applying_deltas();
                let clash = shapes.iter().any(|c| match &c.shape {
                    egui::Shape::Text(t) => t.galley.text().contains("widget ID"),
                    egui::Shape::Vec(v) => v.iter().any(|s| matches!(s, egui::Shape::Text(t) if t.galley.text().contains("widget ID"))),
                    _ => false,
                });
                assert!(!clash, "{}: two widgets share an id", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
        // an injection whose name holds a dot still finds its fields
        let c = session.case.setup.physics.by_name(&p).unwrap();
        let (id, j) = mixture_edit(&session.case.setup, c, "injection.Ring.1.start", json!(2.0)).unwrap();
        assert_eq!(id, "injection.set");
        assert_eq!(j["injection"]["start"], 2.0);
        // the phase model offers the mixture, and a free surface only once it is off
        let opts = phase_options(c, vec![("single".into(), "One fluid".into(), None), ("free_surface".into(), "Free surface".into(), None)]);
        assert_eq!(phase_value(c), "mixture");
        assert!(opts.iter().any(|o| o.0 == "mixture" && o.2.is_none()) && opts.iter().any(|o| o.0 == "free_surface" && o.2.is_some()));
        // and the mixture's words are in the glossary
        for l in [
            "Mixture (dispersed phase)",
            "Dispersed phase",
            "Drag law",
            "Terminal velocity",
            "Hindered settling",
            "Richardson–Zaki exponent",
            "Packing limit",
            "Mixture viscosity",
            "Turbulent Schmidt number",
            "Start layer",
            "Start box",
            "Injections",
            "Degassing boundary",
        ] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }
}
