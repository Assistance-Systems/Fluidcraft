// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' Eulerian multiphase model (the two-fluid model), and of its phases
//! at a boundary: the model on or off; the dispersed phase (what it is, its diameter, where it
//! starts and its packing limit); its interaction with the continuous phase (drag, lift,
//! virtual mass, turbulent dispersion, wall lubrication, surface tension), each automatic with
//! its reason until you set it, with a Reset; bubble-induced turbulence and how the dispersed
//! phase feels the turbulence and the walls; what one bubble or particle does alone; and at a
//! boundary the volume fraction and velocity of the dispersed phase coming in, or degassing.
//! Each change is an `eulerian.set`, `eulerian.phase`, `eulerian.interaction` or
//! `boundary.eulerian` command.

use super::{text, Panel, SET};
use eframe::egui;
use fluidcraft_case::eulerian::{
    BubbleInducedTurbulence, Contamination, DispersedPhase, DispersedTurbulence, DispersedWall, DragLaw, Eulerian, Interaction, LiftModel, PhaseBc, PhaseInflow,
    TurbulentDispersion, WallLubrication,
};
use fluidcraft_case::eulerian_pop::{Breakup, Coalescence, HeatTransfer, PopulationBalance};
use fluidcraft_case::mixture::{Dispersed, FractionStart};
use fluidcraft_case::multiphase::StartRegion;
use fluidcraft_case::resolved::Resolved;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Phases, Setup};
use fluidcraft_case::species::{library_gas, LIBRARY};
use fluidcraft_case::units::{written, Dim};
use serde_json::{json, Value};

/// N/m.
const SURFACE_TENSION: Dim = Dim::FORCE_PER_LENGTH;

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

fn contamination_id(c: Contamination) -> &'static str {
    match c {
        Contamination::Pure => "pure",
        Contamination::Slightly => "slightly",
        Contamination::Fully => "fully",
    }
}

/// Whether `key` of a physics' panel belongs to the Eulerian panel.
pub(super) fn is_key(key: &str) -> bool {
    key == "eulerian" || key.starts_with("eulerian.")
}

/// A resolved value's new state from a panel change: `reset` hands it back to the automatic
/// choice (the next refresh puts it in), else `value` is set and locked.
fn resolve<T>(r: &mut Resolved<T>, reset: bool, value: Option<T>) -> Option<()> {
    if reset {
        r.reset_to_auto();
    } else {
        r.set(value?);
    }
    Some(())
}

/// The command for a change of the Eulerian panel of physics `c`: `eulerian` (on/off);
/// `eulerian.<field>` of the dispersed phase (dispersed: bubbles, droplets or particles; gas;
/// material; particle_density; diameter; initial; packing_limit), of its interaction (drag,
/// contamination, lift, lift_coefficient, virtual_mass, turbulent_dispersion,
/// wall_lubrication, surface_tension) and of the model (bubble_induced_turbulence,
/// dispersed_turbulence, dispersed_at_walls); `<field>.reset` hands an automatic one back;
/// `eulerian.start.add`, `eulerian.start.<i>.<field>` (fraction; type, layer or box; from and to
/// of a layer; min and max of a box) and `eulerian.start.<i>.remove`.
pub(super) fn edit(s: &Setup, c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    if key == "eulerian" {
        let e = if new.as_bool()? {
            let Phases::Single { material } = &c.phases else { return None };
            Some(Eulerian::default_for(s.material(material).as_ref()))
        } else {
            None
        };
        return Some(("eulerian.set", json!({"physics": physics, "eulerian": e})));
    }
    let e = c.eulerian.as_ref()?;
    let phase = e.phases.first()?;
    let parts: Vec<&str> = key.strip_prefix("eulerian.")?.split('.').collect();
    let reset = parts.last() == Some(&"reset");
    let field = parts.first().copied()?;
    // the model's own settings
    let model = |change: &dyn Fn(&mut Eulerian) -> Option<()>| -> Option<(&'static str, Value)> {
        let mut x = e.clone();
        change(&mut x)?;
        Some(("eulerian.set", json!({"physics": physics, "eulerian": x})))
    };
    match field {
        "bubble_induced_turbulence" => {
            let v = match new.as_str() {
                Some("sato") => Some(BubbleInducedTurbulence::sato()),
                Some("none") => Some(BubbleInducedTurbulence::None),
                _ => None,
            };
            return model(&|x| resolve(&mut x.bubble_induced_turbulence, reset, v));
        }
        "dispersed_turbulence" => {
            let v = match new.as_str()? {
                "follow_continuous" => DispersedTurbulence::FollowContinuous,
                "laminar" => DispersedTurbulence::Laminar,
                _ => return None,
            };
            return model(&|x| {
                x.dispersed_turbulence = v;
                Some(())
            });
        }
        "dispersed_at_walls" => {
            let v = match new.as_str()? {
                "free_slip" => DispersedWall::FreeSlip,
                "no_slip" => DispersedWall::NoSlip,
                _ => return None,
            };
            return model(&|x| {
                x.dispersed_at_walls = v;
                Some(())
            });
        }
        // the population balance, gas expansion and heat between the phases
        "population" => {
            let mut pop = e.population.clone();
            match parts.as_slice() {
                ["population"] => pop = if new.as_bool()? { Some(PopulationBalance::default()) } else { None },
                ["population", f] => {
                    let p = pop.as_mut()?;
                    match *f {
                        "classes" => p.classes = new.as_f64()?.round().max(0.0) as usize,
                        "smallest" => p.smallest = new.as_f64(),
                        "largest" => p.largest = new.as_f64(),
                        "breakup" => {
                            p.breakup = match new.as_str()? {
                                "none" => Breakup::None,
                                "luo_svendsen" => Breakup::luo_svendsen(),
                                _ => return None,
                            }
                        }
                        "coalescence" => {
                            p.coalescence = match new.as_str()? {
                                "none" => Coalescence::None,
                                "prince_blanch" => Coalescence::prince_blanch(),
                                _ => return None,
                            }
                        }
                        "dissipation_floor" => p.dissipation_floor = new.as_f64()?,
                        _ => return None,
                    }
                }
                _ => return None,
            }
            return Some(("eulerian.population", json!({"physics": physics, "population": pop})));
        }
        "expansion" => return Some(("eulerian.expansion", json!({"physics": physics, "enabled": new.as_bool()?}))),
        "heat" => {
            let h = match parts.as_slice() {
                ["heat"] => match new.as_str()? {
                    "ranz_marshall" => HeatTransfer::RanzMarshall,
                    "constant" => HeatTransfer::Constant { value: 2.0 },
                    _ => return None,
                },
                ["heat", "nusselt"] => HeatTransfer::Constant { value: new.as_f64()? },
                _ => return None,
            };
            return Some(("eulerian.heat", json!({"physics": physics, "heat": h})));
        }
        // a new kind of dispersed phase: its usual name, size and models
        "dispersed" => {
            let fresh = match new.as_str()? {
                "bubbles" => DispersedPhase::air_bubbles(),
                "particles" => DispersedPhase::sand(),
                "droplets" => {
                    let continuous = match &c.phases {
                        Phases::Single { material } => material.as_str(),
                        Phases::FreeSurface { liquid, .. } => liquid.as_str(),
                    };
                    // water drops in a gas; in a liquid another liquid of the case (oil in water)
                    let gas = s.material(continuous).is_some_and(|m| m.density < fluidcraft_case::eulerian::GAS_DENSITY_BELOW);
                    let liquid = s.materials.iter().find(|x| x.density > 100.0 && !x.name.eq_ignore_ascii_case(continuous)).map(|x| x.name.clone());
                    let material = if gas { "Water".to_string() } else { liquid.unwrap_or_else(|| "Sea water".into()) };
                    let size = if gas { 1e-4 } else { 1e-3 };
                    DispersedPhase::new(&material, Dispersed::Material { material: material.clone() }, size)
                }
                _ => return None,
            };
            return model(&|x| {
                x.phases = vec![fresh.clone()];
                Some(())
            });
        }
        _ => {}
    }
    // the dispersed phase's own settings
    let mut p = phase.clone();
    let it = &mut p.interaction;
    let as_phase = |p: DispersedPhase| Some(("eulerian.phase", json!({"physics": physics, "phase": p})));
    let as_interaction = |i: &Interaction| Some(("eulerian.interaction", json!({"physics": physics, "phase": phase.name, "interaction": i})));
    let index = |i: &str, len: usize| i.parse::<usize>().ok().filter(|&i| i < len);
    match parts.as_slice() {
        ["gas"] => {
            let Dispersed::Bubbles { .. } = p.material else { return None };
            p.material = Dispersed::Bubbles { gas: new.as_str()?.to_string() };
            as_phase(p)
        }
        ["material"] => {
            let Dispersed::Material { .. } = p.material else { return None };
            p.material = Dispersed::Material { material: new.as_str()?.to_string() };
            as_phase(p)
        }
        ["particle_density"] => {
            let Dispersed::Particles { density, .. } = &mut p.material else { return None };
            *density = new.as_f64()?;
            as_phase(p)
        }
        ["diameter"] => {
            p.diameter = new.as_f64()?;
            as_phase(p)
        }
        ["initial"] => {
            p.initial = new.as_f64()?;
            as_phase(p)
        }
        ["temperature"] => {
            p.temperature = new.as_f64();
            as_phase(p)
        }
        [f @ ("specific_heat" | "conductivity")] => {
            match new.as_f64() {
                None => p.thermal = None,
                Some(v) => {
                    let t = p.thermal.get_or_insert(fluidcraft_case::setup::ThermalProperties { specific_heat: 1000.0, conductivity: 1.0, expansion: 0.0 });
                    if *f == "specific_heat" {
                        t.specific_heat = v;
                    } else {
                        t.conductivity = v;
                    }
                }
            }
            as_phase(p)
        }
        ["packing_limit", ..] => {
            resolve(&mut p.packing_limit, reset, new.as_f64())?;
            as_phase(p)
        }
        ["start", "add"] => {
            // a layer above the highest one so far, or a 0.1 m layer on the floor
            let top = p.start.iter().filter_map(|st| if let StartRegion::Layer { to, .. } = st.region { Some(to) } else { None }).fold(0.0, f64::max);
            p.start.push(FractionStart { region: StartRegion::Layer { from: top, to: top + 0.1 }, fraction: 0.05 });
            as_phase(p)
        }
        ["start", i, "remove"] => {
            let i = index(i, p.start.len())?;
            p.start.remove(i);
            as_phase(p)
        }
        ["start", i, field] => {
            let i = index(i, p.start.len())?;
            let st = &mut p.start[i];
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
            as_phase(p)
        }
        ["drag", ..] => {
            let law = match new.as_str() {
                Some("schiller_naumann") => Some(DragLaw::SchillerNaumann),
                Some("ishii_zuber") => Some(DragLaw::IshiiZuber),
                Some("tomiyama") => Some(DragLaw::Tomiyama { contamination: Contamination::default() }),
                Some("wen_yu") => Some(DragLaw::WenYu),
                Some("gidaspow") => Some(DragLaw::Gidaspow),
                _ => None,
            };
            resolve(&mut it.drag, reset, law)?;
            as_interaction(it)
        }
        ["contamination"] => {
            let DragLaw::Tomiyama { .. } = it.drag.value else { return None };
            let c = match new.as_str()? {
                "pure" => Contamination::Pure,
                "slightly" => Contamination::Slightly,
                "fully" => Contamination::Fully,
                _ => return None,
            };
            it.drag.set(DragLaw::Tomiyama { contamination: c });
            as_interaction(it)
        }
        ["lift", ..] => {
            let lift = match new.as_str() {
                Some("none") => Some(LiftModel::None),
                Some("tomiyama") => Some(LiftModel::Tomiyama),
                // starting from what Tomiyama's gives small bubbles
                Some("constant") => Some(LiftModel::Constant { coefficient: 0.288 }),
                _ => None,
            };
            resolve(&mut it.lift, reset, lift)?;
            as_interaction(it)
        }
        ["lift_coefficient"] => {
            let LiftModel::Constant { .. } = it.lift.value else { return None };
            it.lift.set(LiftModel::Constant { coefficient: new.as_f64()? });
            as_interaction(it)
        }
        ["virtual_mass", ..] => {
            resolve(&mut it.virtual_mass, reset, new.as_f64())?;
            as_interaction(it)
        }
        ["turbulent_dispersion", ..] => {
            let td = match new.as_str() {
                Some("none") => Some(TurbulentDispersion::None),
                Some("burns") => Some(TurbulentDispersion::burns()),
                Some("lopez_de_bertodano") => Some(TurbulentDispersion::LopezDeBertodano { coefficient: fluidcraft_case::eulerian::LOPEZ_DE_BERTODANO }),
                _ => None,
            };
            resolve(&mut it.turbulent_dispersion, reset, td)?;
            as_interaction(it)
        }
        ["wall_lubrication", ..] => {
            let wl = match new.as_str() {
                Some("none") => Some(WallLubrication::None),
                Some("antal") => Some(WallLubrication::antal()),
                _ => None,
            };
            resolve(&mut it.wall_lubrication, reset, wl)?;
            as_interaction(it)
        }
        ["surface_tension"] => {
            it.surface_tension = new.as_f64()?;
            as_interaction(it)
        }
        _ => None,
    }
}

/// The command for a change of the phases at boundary `name` of region `region`:
/// `eulerian.fraction` (the dispersed phase's volume fraction coming in; null: the default),
/// `eulerian.velocity` (its velocity; null: the continuous phase's), `eulerian.degassing`.
pub(super) fn boundary_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let r = s.regions.by_name(region)?;
    let e = s.physics.by_name(&r.physics)?.eulerian.as_ref()?;
    let phase = e.phases.first()?;
    let b = r.boundaries.by_name(name)?;
    let inflow = b.eulerian.as_ref().and_then(|bc| bc.inflow(&phase.name)).cloned();
    let base = inflow.clone().unwrap_or(PhaseInflow { phase: phase.name.clone(), fraction: phase.initial, velocity: None, temperature: None, diameter: None });
    let one = |i: PhaseInflow| Some(PhaseBc::Inflow { phases: vec![i] });
    let bc = match key {
        "eulerian.degassing" => new.as_bool()?.then_some(PhaseBc::Degassing),
        "eulerian.fraction" => match new.as_f64() {
            Some(f) => one(PhaseInflow { fraction: f, ..base }),
            // the default: no inflow of the phase's own
            None => None,
        },
        "eulerian.velocity" => {
            let velocity: Option<[f64; 3]> = serde_json::from_value(new).ok();
            one(PhaseInflow { velocity, ..base })
        }
        "eulerian.temperature" => one(PhaseInflow { temperature: new.as_f64(), ..base }),
        "eulerian.inlet_diameter" => one(PhaseInflow { diameter: new.as_f64(), ..base }),
        _ => return None,
    };
    Some(("boundary.eulerian", json!({"region": region, "name": name, "eulerian": bc})))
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
    /// The Eulerian multiphase model of physics `c`: the dispersed phase, its interaction with
    /// the continuous phase, and the turbulence.
    pub(super) fn eulerian(&mut self, ui: &mut egui::Ui, c: &Continuum, mats: &[(String, String, Option<String>)]) {
        let why_not = if c.eulerian.is_some() {
            None
        } else if c.free_surface() {
            Some("the Eulerian model carries a dispersed phase in one fluid, not with a free surface")
        } else if c.mixture.is_some() {
            Some("this physics has the mixture model: switch it off first (one or the other)")
        } else if c.energy.as_ref().is_some_and(|e| e.buoyancy) {
            Some("temperature-driven buoyancy is not carried with the Eulerian model yet: switch it off first")
        } else if c.species.is_some() {
            Some("gas mixtures and the Eulerian model do not go together yet: remove the gases first")
        } else {
            None
        };
        self.check(ui, "eulerian", "Eulerian multiphase", c.eulerian.is_some(), why_not);
        let Some(e) = &c.eulerian else { return };
        let Some(phase) = e.phases.first() else { return };
        let continuous = match &c.phases {
            Phases::Single { material } => material.clone(),
            Phases::FreeSurface { liquid, .. } => liquid.clone(),
        };
        text(ui, "Continuous phase", continuous);
        let kinds = options(&[("bubbles", "Gas bubbles"), ("droplets", "Drops"), ("particles", "Solid particles")]);
        self.pick(ui, "eulerian.dispersed", "Dispersed phase", kind(&phase.material), &kinds);
        text(ui, "   Name", phase.name.clone());
        match &phase.material {
            Dispersed::Bubbles { gas } => {
                let mut gases: Vec<(String, String, Option<String>)> = LIBRARY.iter().map(|g| (g.id.to_string(), format!("{} ({})", g.name, g.formula), None)).collect();
                let current = library_gas(gas).map_or(gas.as_str(), |g| g.id);
                if library_gas(gas).is_none() {
                    gases.push((gas.clone(), gas.clone(), None));
                }
                self.pick(ui, "eulerian.gas", "   Gas", current, &gases);
            }
            Dispersed::Material { material } => self.pick(ui, "eulerian.material", "   Drop material", material, mats),
            Dispersed::Particles { density, .. } => self.num(ui, "eulerian.particle_density", "   Particle density", *density, "kg/m³", Dim::DENSITY),
        }
        self.num(ui, "eulerian.diameter", "   Diameter", phase.diameter, "mm", Dim::LENGTH);
        self.num(ui, "eulerian.initial", "Starting volume fraction", phase.initial, "", Dim::NONE);
        self.eulerian_starts(ui, phase);
        self.resolved_num(ui, "eulerian.packing_limit", "Packing limit", &phase.packing_limit, "the automatic limit: 0.62 for solid particles, none for bubbles and drops");
        // the phase interaction
        let it = &phase.interaction;
        let laws: Vec<(String, String, Option<String>)> =
            [DragLaw::SchillerNaumann, DragLaw::IshiiZuber, DragLaw::Tomiyama { contamination: Contamination::default() }, DragLaw::WenYu, DragLaw::Gidaspow]
                .iter()
                .map(|l| (l.id().to_string(), l.label().to_string(), None))
                .collect();
        self.resolved_pick(ui, "eulerian.drag", "Interphase drag", it.drag.value.id(), &laws, it.drag.is_auto() && !it.drag.locked, it.drag.explain("Drag law"));
        if let DragLaw::Tomiyama { contamination } = it.drag.value {
            let cs = options(&[("pure", "Pure liquid"), ("slightly", "Slightly contaminated (tap water)"), ("fully", "Fully contaminated")]);
            self.pick(ui, "eulerian.contamination", "   Contamination", contamination_id(contamination), &cs);
        }
        if matches!(phase.material, Dispersed::Bubbles { .. } | Dispersed::Material { .. }) {
            self.num(ui, "eulerian.surface_tension", "   Surface tension", it.surface_tension, "N/m", SURFACE_TENSION);
        }
        let lifts: Vec<(String, String, Option<String>)> =
            [LiftModel::None, LiftModel::Tomiyama, LiftModel::Constant { coefficient: 0.0 }].iter().map(|l| (l.id().to_string(), l.label().to_string(), None)).collect();
        self.resolved_pick(ui, "eulerian.lift", "Lift on the dispersed phase", it.lift.value.id(), &lifts, it.lift.is_auto() && !it.lift.locked, it.lift.explain("Lift"));
        if let LiftModel::Constant { coefficient } = it.lift.value {
            self.num(ui, "eulerian.lift_coefficient", "   Lift coefficient", coefficient, "", Dim::NONE);
        }
        self.resolved_num(ui, "eulerian.virtual_mass", "Virtual mass coefficient", &it.virtual_mass, "C_vm = 0.5 for a sphere in a liquid, 0 in a gas");
        let tds: Vec<(String, String, Option<String>)> = [TurbulentDispersion::None, TurbulentDispersion::burns(), TurbulentDispersion::LopezDeBertodano { coefficient: 0.1 }]
            .iter()
            .map(|t| (t.id().to_string(), t.label().to_string(), None))
            .collect();
        let td = &it.turbulent_dispersion;
        self.resolved_pick(ui, "eulerian.turbulent_dispersion", "Turbulent dispersion force", td.value.id(), &tds, td.is_auto() && !td.locked, td.explain("Turbulent dispersion"));
        let wls: Vec<(String, String, Option<String>)> =
            [WallLubrication::None, WallLubrication::antal()].iter().map(|w| (w.id().to_string(), w.label().to_string(), None)).collect();
        let wl = &it.wall_lubrication;
        self.resolved_pick(ui, "eulerian.wall_lubrication", "Wall lubrication", wl.value.id(), &wls, wl.is_auto() && !wl.locked, wl.explain("Wall lubrication"));
        // the turbulence
        let bits = options(&[("none", "None"), ("sato", "Sato (bubble-induced eddy viscosity)")]);
        let bit = &e.bubble_induced_turbulence;
        let bit_id = if bit.value == BubbleInducedTurbulence::None { "none" } else { "sato" };
        self.resolved_pick(
            ui,
            "eulerian.bubble_induced_turbulence",
            "Bubble-induced turbulence",
            bit_id,
            &bits,
            bit.is_auto() && !bit.locked,
            bit.explain("Bubble-induced turbulence"),
        );
        let follows = options(&[("follow_continuous", "Follows the continuous phase's eddies"), ("laminar", "Laminar")]);
        let follow = if e.dispersed_turbulence == DispersedTurbulence::FollowContinuous { "follow_continuous" } else { "laminar" };
        self.pick(ui, "eulerian.dispersed_turbulence", "Turbulence of the dispersed phase", follow, &follows);
        let walls = options(&[("free_slip", "Slides along them (free slip)"), ("no_slip", "Sticks to them (no slip)")]);
        let at_walls = if e.dispersed_at_walls == DispersedWall::FreeSlip { "free_slip" } else { "no_slip" };
        self.pick(ui, "eulerian.dispersed_at_walls", "Dispersed phase at walls", at_walls, &walls);
        // sizes that change, gas that expands, heat between the phases
        if !matches!(phase.material, Dispersed::Particles { .. }) {
            self.check(ui, "eulerian.population", "Bubble size classes", e.population.is_some(), None);
            if let Some(pop) = &e.population {
                self.num(ui, "eulerian.population.classes", "   Number of size classes", pop.classes as f64, "", Dim::NONE);
                let (lo, hi) = (pop.d_min(phase.diameter), pop.d_max(phase.diameter));
                self.resolved_num_mm(ui, "eulerian.population.smallest", "   Smallest class", &lo);
                self.resolved_num_mm(ui, "eulerian.population.largest", "   Largest class", &hi);
                let br = options(&[("luo_svendsen", "Turbulent splitting (Luo & Svendsen 1996)"), ("none", "None")]);
                self.pick(ui, "eulerian.population.breakup", "   Splitting", pop.breakup.id(), &br);
                let co = options(&[("prince_blanch", "Turbulent collisions with film drainage (Prince & Blanch 1990)"), ("none", "None")]);
                self.pick(ui, "eulerian.population.coalescence", "   Coalescence", pop.coalescence.id(), &co);
                self.num(ui, "eulerian.population.dissipation_floor", "   Least dissipation rate", pop.dissipation_floor, "m²/s³", Dim([2, 0, -3, 0, 0, 0]));
            }
        }
        if matches!(phase.material, Dispersed::Bubbles { .. }) {
            self.check(ui, "eulerian.expansion", "Gas expansion", e.gas_expansion, None);
        }
        if c.energy.is_some() {
            let hs = options(&[("ranz_marshall", "Ranz–Marshall"), ("constant", "Constant Nusselt number")]);
            self.pick(ui, "eulerian.heat", "Heat transfer between the phases", e.heat.id(), &hs);
            if let HeatTransfer::Constant { value } = e.heat {
                self.num(ui, "eulerian.heat.nusselt", "   Nusselt number", value, "", Dim::NONE);
            }
            crate::app::field(ui, &format!("Starting temperature of {}", phase.name));
            crate::app::in_row(ui, |ui| {
                let hint = "the physics' starting temperature";
                if let Some(v) = self.num_box(ui, "eulerian.temperature", "Starting temperature", phase.temperature, "K", Dim::TEMPERATURE, 90.0, hint) {
                    self.change("eulerian.temperature", json!(v));
                }
            });
            ui.end_row();
            if !matches!(phase.material, Dispersed::Bubbles { .. }) {
                let t = phase.thermal;
                self.num(ui, "eulerian.specific_heat", "   Specific heat", t.map_or(0.0, |t| t.specific_heat), "J/(kg·K)", Dim::SPECIFIC_HEAT);
                self.num(ui, "eulerian.conductivity", "   Conductivity", t.map_or(0.0, |t| t.conductivity), "W/(m·K)", Dim::CONDUCTIVITY);
            }
        }
        // what the run takes for one of them alone in the still continuous phase
        if let Ok(pair) = phase.pair(self.s, c) {
            if pair.gravity > 0.0 && pair.rho_d != pair.rho_c {
                let way = if pair.rho_d < pair.rho_c { "rises" } else { "settles" };
                let u = pair.terminal();
                let mut t = format!("{way} at {} (Reynolds number {}", written(u, "m/s", short), short(pair.reynolds(u)));
                if pair.fluid {
                    t.push_str(&format!(", Eötvös number {}", short(pair.eotvos())));
                }
                t.push_str(&format!("), follows the flow within {} s", short(pair.relaxation_time())));
                text(ui, "   One alone in still fluid", t);
            }
            if let (Some(dr), LiftModel::Tomiyama) = (pair.lift_reversal_diameter(), it.lift.value) {
                text(
                    ui,
                    "   Lift turns over at",
                    format!("{} (with upflow smaller bubbles drift towards the walls, larger ones towards the middle)", written(dr * 1e3, "mm", short)),
                );
            }
        }
    }

    /// A drop-down of an automatic choice: "Auto" with its reason, or "set by you" with a Reset.
    #[allow(clippy::too_many_arguments)]
    fn resolved_pick(&mut self, ui: &mut egui::Ui, key: &str, label: &str, current: &str, opts: &[(String, String, Option<String>)], auto: bool, explain: String) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.combo(ui, key, current, opts, 190.0) {
                self.change(key, json!(v));
            }
            self.auto_or_reset(ui, key, auto, explain);
        });
        ui.end_row();
    }

    /// A diameter in mm of an automatic choice.
    fn resolved_num_mm(&mut self, ui: &mut egui::Ui, key: &str, label: &str, r: &Resolved<f64>) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, Some(r.value), "mm", Dim::LENGTH, 90.0, "") {
                self.change(key, json!(v));
            }
            if r.is_auto() {
                ui.weak("Auto").on_hover_text(r.explain(label.trim()));
            } else if ui.small_button("Reset").on_hover_text("Back to the automatic size").clicked() {
                self.change(key, Value::Null);
            }
        });
        ui.end_row();
    }

    /// A number of an automatic choice: "Auto" with its reason, or "set by you" with a Reset.
    fn resolved_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, r: &Resolved<f64>, reset_hint: &str) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, Some(r.value), "", Dim::NONE, 90.0, "") {
                self.change(key, json!(v));
            }
            let explain = format!("{} ({reset_hint})", r.explain(label.trim()));
            self.auto_or_reset(ui, key, r.is_auto() && !r.locked, explain);
        });
        ui.end_row();
    }

    fn auto_or_reset(&mut self, ui: &mut egui::Ui, key: &str, auto: bool, explain: String) {
        if auto {
            ui.weak("Auto").on_hover_text(explain);
        } else {
            ui.colored_label(SET, "set by you").on_hover_text(explain);
            if ui.small_button("Reset").on_hover_text("Hand it back to FluidCraft: the automatic choice for these phases").clicked() {
                self.change(&format!("{key}.reset"), Value::Null);
            }
        }
    }

    /// Where the dispersed phase starts at another fraction: layers and boxes.
    fn eulerian_starts(&mut self, ui: &mut egui::Ui, phase: &DispersedPhase) {
        let kinds = options(&[("layer", "Layer"), ("box", "Box")]);
        for (i, st) in phase.start.iter().enumerate() {
            let k = |f: &str| format!("eulerian.start.{i}.{f}");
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
            self.change("eulerian.start.add", Value::Null);
        }
        ui.end_row();
    }

    /// The phases at a boundary of region `region`, when its physics has the Eulerian model:
    /// the dispersed phase's volume fraction and velocity coming in through an inlet (or back
    /// through an outlet), or degassing at a wall or symmetry plane.
    pub(super) fn boundary_eulerian(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let Some(c) = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)) else { return };
        let Some(phase) = c.eulerian.as_ref().and_then(|e| e.phases.first()) else { return };
        match b.kind {
            BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. } => {
                let inflow = b.eulerian.as_ref().and_then(|bc| bc.inflow(&phase.name));
                let label = format!("Volume fraction of {}", phase.name);
                let hint = format!("{} (the starting value)", phase.initial);
                crate::app::field(ui, &label);
                crate::app::in_row(ui, |ui| {
                    if let Some(v) = self.num_box(ui, "eulerian.fraction", &label, inflow.map(|i| i.fraction), "", Dim::NONE, 90.0, &hint) {
                        self.change("eulerian.fraction", json!(v));
                    }
                    if inflow.is_some() && ui.small_button("Default").clicked() {
                        self.change("eulerian.fraction", Value::Null);
                    }
                });
                ui.end_row();
                if matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    if c.energy.is_some() {
                        let label = format!("Temperature of {}", phase.name);
                        crate::app::field(ui, &label);
                        crate::app::in_row(ui, |ui| {
                            let hint = "its starting temperature";
                            if let Some(v) = self.num_box(ui, "eulerian.temperature", &label, inflow.and_then(|i| i.temperature), "K", Dim::TEMPERATURE, 90.0, hint) {
                                self.change("eulerian.temperature", json!(v));
                            }
                        });
                        ui.end_row();
                    }
                    if c.eulerian.as_ref().is_some_and(|e| e.population.is_some()) {
                        let label = format!("Bubble diameter of {}", phase.name);
                        crate::app::field(ui, &label);
                        crate::app::in_row(ui, |ui| {
                            if let Some(v) = self.num_box(ui, "eulerian.inlet_diameter", &label, inflow.and_then(|i| i.diameter), "mm", Dim::LENGTH, 90.0, "the phase's diameter") {
                                self.change("eulerian.inlet_diameter", json!(v));
                            }
                        });
                        ui.end_row();
                    }
                    let label = format!("Velocity of {}", phase.name);
                    match inflow.and_then(|i| i.velocity) {
                        Some(v) => {
                            self.vec3(ui, "eulerian.velocity", &label, v, "m/s", Dim::VELOCITY);
                            crate::app::field(ui, "");
                            if ui.small_button("The continuous phase's").on_hover_text("Let the dispersed phase come in at the continuous phase's velocity").clicked() {
                                self.change("eulerian.velocity", Value::Null);
                            }
                            ui.end_row();
                        }
                        None => {
                            crate::app::field(ui, &label);
                            crate::app::in_row(ui, |ui| {
                                ui.weak("the continuous phase's");
                                if ui.small_button("Give one").on_hover_text("A velocity of its own, as gas leaving a sparger").clicked() {
                                    self.change("eulerian.velocity", json!([0.0, 0.0, 0.1]));
                                }
                            });
                            ui.end_row();
                        }
                    }
                }
            }
            BoundaryKind::Wall { .. } | BoundaryKind::Symmetry => {
                self.check(ui, "eulerian.degassing", "Degassing boundary", b.eulerian == Some(PhaseBc::Degassing), None);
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
        let water = json!({"name": p, "phases": {"type": "single", "material": "Water"}, "gravity": fluidcraft_case::setup::STANDARD_GRAVITY, "time": "transient"});
        fluidcraft_api::execute(&mut session, "physics.set", water).unwrap();
        session
    }

    #[test]
    fn eulerian_settings_are_commands_the_api_takes() {
        let mut session = session();
        let p = session.case.setup.physics.get(0).unwrap().name.clone();
        let node = SetupNode::Model(p.clone(), Model::Eulerian);
        let region = session.case.setup.regions.get(0).unwrap();
        let rname = region.name.clone();
        let first = |k: fn(&BoundaryKind) -> bool| region.boundaries.iter().find(|b| k(&b.kind)).map(|b| b.name.clone()).unwrap();
        let (inlet, wall) = (first(|k| matches!(k, BoundaryKind::Inlet { .. })), first(|k| matches!(k, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry)));
        let (bin, bwall) = (SetupNode::Boundary(rname.clone(), inlet), SetupNode::Boundary(rname.clone(), wall));
        let steps: Vec<(&SetupNode, &str, Value)> = vec![
            (&node, "eulerian", json!(true)),
            (&node, "eulerian.diameter", json!(0.004)),
            (&node, "eulerian.gas", json!("n2")),
            (&node, "eulerian.initial", json!(0.01)),
            (&node, "eulerian.start.add", Value::Null),
            (&node, "eulerian.start.0.fraction", json!(0.1)),
            (&node, "eulerian.start.0.type", json!("box")),
            (&node, "eulerian.start.0.max", json!([1.0, 1.0, 0.3])),
            (&node, "eulerian.start.0.remove", Value::Null),
            (&node, "eulerian.drag", json!("schiller_naumann")),
            (&node, "eulerian.drag.reset", Value::Null),
            (&node, "eulerian.contamination", json!("pure")),
            (&node, "eulerian.surface_tension", json!(0.07)),
            (&node, "eulerian.lift", json!("constant")),
            (&node, "eulerian.lift_coefficient", json!(-0.1)),
            (&node, "eulerian.lift.reset", Value::Null),
            (&node, "eulerian.virtual_mass", json!(0.25)),
            (&node, "eulerian.virtual_mass.reset", Value::Null),
            (&node, "eulerian.turbulent_dispersion", json!("lopez_de_bertodano")),
            (&node, "eulerian.wall_lubrication", json!("none")),
            (&node, "eulerian.wall_lubrication.reset", Value::Null),
            (&node, "eulerian.bubble_induced_turbulence", json!("sato")),
            (&node, "eulerian.dispersed_turbulence", json!("laminar")),
            (&node, "eulerian.dispersed_at_walls", json!("no_slip")),
            (&bin, "eulerian.fraction", json!(0.05)),
            (&bin, "eulerian.velocity", json!([0.0, 0.0, 0.2])),
            (&bin, "eulerian.velocity", Value::Null),
            (&bin, "eulerian.fraction", Value::Null),
            (&node, "eulerian.population", json!(true)),
            (&node, "eulerian.population.classes", json!(12)),
            (&node, "eulerian.population.smallest", json!(0.001)),
            (&node, "eulerian.population.smallest", Value::Null),
            (&node, "eulerian.population.breakup", json!("none")),
            (&node, "eulerian.population.coalescence", json!("none")),
            (&node, "eulerian.population.dissipation_floor", json!(0.05)),
            (&bin, "eulerian.inlet_diameter", json!(0.003)),
            (&bin, "eulerian.inlet_diameter", Value::Null),
            (&node, "eulerian.population", json!(false)),
            (&node, "eulerian.expansion", json!(true)),
            (&node, "eulerian.expansion", json!(false)),
            (&bwall, "eulerian.degassing", json!(true)),
            (&bwall, "eulerian.degassing", json!(false)),
            (&node, "eulerian.dispersed", json!("particles")),
            (&node, "eulerian.particle_density", json!(2500.0)),
            (&node, "eulerian.packing_limit", json!(0.6)),
            (&node, "eulerian.packing_limit.reset", Value::Null),
            (&node, "eulerian.drag", json!("wen_yu")),
            (&node, "eulerian.dispersed", json!("droplets")),
            (&node, "eulerian", json!(false)),
        ];
        for (n, key, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
            fluidcraft_api::execute(&mut session, id, params.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            let it = || c.eulerian.as_ref().unwrap().phases[0].interaction.clone();
            match key {
                "eulerian" if v == true => assert_eq!(c.eulerian.as_ref().unwrap().phases[0].name, "Air", "air bubbles in water"),
                "eulerian.drag" if v == "schiller_naumann" => assert!(it().drag.locked && it().drag.value == DragLaw::SchillerNaumann),
                // back to the automatic drag of bubbles in water
                "eulerian.drag.reset" => assert!(it().drag.is_auto() && matches!(it().drag.value, DragLaw::Tomiyama { .. })),
                "eulerian.lift.reset" => assert_eq!(it().lift.value, LiftModel::Tomiyama),
                "eulerian.virtual_mass.reset" => assert_eq!(it().virtual_mass.value, 0.5),
                "eulerian.dispersed" if v == "particles" => assert_eq!(c.eulerian.as_ref().unwrap().phases[0].name, "Sand"),
                "eulerian.packing_limit.reset" => assert_eq!(c.eulerian.as_ref().unwrap().phases[0].packing_limit.value, 0.62),
                _ => {}
            }
        }
        assert!(session.case.setup.physics.by_name(&p).unwrap().eulerian.is_none());
    }

    #[test]
    fn heat_between_the_phases_is_set_through_commands() {
        let mut session = session();
        let p = session.case.setup.physics.get(0).unwrap().name.clone();
        let node = SetupNode::Model(p.clone(), Model::Eulerian);
        fluidcraft_api::execute(&mut session, "energy.set", json!({"physics": p, "energy": {"initial_temperature": 300.0}})).unwrap();
        fluidcraft_api::execute(&mut session, "eulerian.set", json!({"physics": p, "eulerian": Eulerian::air_bubbles()})).unwrap();
        for (key, v) in [("eulerian.heat", json!("constant")), ("eulerian.heat.nusselt", json!(4.0)), ("eulerian.heat", json!("ranz_marshall")), ("eulerian.temperature", json!(350.0))] {
            let (id, params) = edit_for(&session.case.setup, &node, key, v.clone()).unwrap_or_else(|| panic!("no setting {key}"));
            fluidcraft_api::execute(&mut session, id, params).unwrap_or_else(|e| panic!("{key} = {v}: {}", e.message));
        }
        let e = session.case.setup.physics.by_name(&p).unwrap().eulerian.clone().unwrap();
        assert_eq!(e.heat, HeatTransfer::RanzMarshall);
        assert_eq!(e.phases[0].temperature, Some(350.0));
    }

    #[test]
    fn the_eulerian_panels_draw_each_value_once() {
        let mut session = session();
        let p = session.case.setup.physics.get(0).unwrap().name.clone();
        let region = session.case.setup.regions.get(0).unwrap().name.clone();
        let boundaries = session.case.setup.regions.get(0).unwrap().boundaries.clone();
        let inlet = boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Inlet { .. })).unwrap().name.clone();
        let wall = boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry)).unwrap().name.clone();
        let mut e = Eulerian::air_bubbles();
        e.phases[0].start.push(FractionStart { region: StartRegion::Box { min: [0.0; 3], max: [1.0; 3] }, fraction: 0.05 });
        e.phases[0].start.push(FractionStart { region: StartRegion::Layer { from: 0.0, to: 0.1 }, fraction: 0.1 });
        e.phases[0].interaction.lift.set(LiftModel::Constant { coefficient: 0.1 });
        fluidcraft_api::execute(&mut session, "eulerian.set", json!({"physics": p, "eulerian": e})).unwrap();
        fluidcraft_api::execute(&mut session, "boundary.eulerian", json!({"region": region, "name": wall, "eulerian": {"type": "degassing"}})).unwrap();
        fluidcraft_api::execute(&mut session, "boundary.eulerian", json!({"region": region, "name": inlet, "eulerian": PhaseBc::gas_inlet("Air", [0.1, 0.0, 0.0])})).unwrap();
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        let mut nodes = vec![SetupNode::Model(p.clone(), Model::Eulerian), SetupNode::Physics(p.clone())];
        nodes.extend(boundaries.iter().map(|b| SetupNode::Boundary(region.clone(), b.name.clone())));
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
        // the words of the panel are in the glossary
        for l in [
            "Eulerian multiphase",
            "Continuous phase",
            "Dispersed phase",
            "Interphase drag",
            "Contamination",
            "Lift on the dispersed phase",
            "Virtual mass coefficient",
            "Turbulent dispersion force",
            "Wall lubrication",
            "Bubble-induced turbulence",
            "Turbulence of the dispersed phase",
            "Dispersed phase at walls",
            "Packing limit",
            "Degassing boundary",
            "Bubble size classes",
            "Gas expansion",
            "Heat transfer between the phases",
        ] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }
}
