// SPDX-License-Identifier: AGPL-3.0-or-later
//! The models that few cases have, in words for the report: what the fluid holds and what becomes of it, fires, the sun,
//! what is worked out of a room's air, particles, waves, what stands in the flow and what moves in it. Each has a row
//! that says what it is, how much of it there is and where. What a model has besides goes by the names and values of its
//! settings, as everything does that has no words here ([`super::groups`]).

use super::{along, places, row, temperature};
use crate::labels::num;
use fluidcraft::case::{Case, RunKind};
use fluidcraft_case::blades::Blades;
use fluidcraft_case::broadband::BroadbandNoise;
use fluidcraft_case::cavitation::{Cavitation, CavitationModel};
use fluidcraft_case::combustion::{self, Reactions};
use fluidcraft_case::eulerian::{DispersedPhase, Eulerian, PhaseBc};
use fluidcraft_case::eulerian_pop::HeatTransfer;
use fluidcraft_case::evaporation::Evaporation;
use fluidcraft_case::film::LiquidFilm;
use fluidcraft_case::fsi::{BeamSpec, CouplingScheme, FsiCoupling, Structure};
use fluidcraft_case::left_out::Runner;
use fluidcraft_case::mixture::{DispersedBc, FractionStart, InjectionPlace, InjectionRate, Mixture, PhaseProperties};
use fluidcraft_case::multiphase::StartRegion;
use fluidcraft_case::particles::{Coupling, Injector, InjectorShape, ParticleBc, ParticleModel, SizeDistribution};
use fluidcraft_case::periodic::{FlowDrive, MeshInterface, PeriodicPair, PeriodicTransform};
use fluidcraft_case::properties::mixture::Diffusion;
use fluidcraft_case::property_law::PropertyLaw;
use fluidcraft_case::radiation::{Radiation, RadiationModel};
use fluidcraft_case::roughness::length_text;
use fluidcraft_case::scale_resolving::ScaleResolving;
use fluidcraft_case::setup::{
    direction_words, Body, BodyMotion, Boundary, BoundaryKind, Continuum, DensityModel, EquationOfState, FlowStart, Material, TimeStepping, Turbulence, WallTreatment, WaveStart,
    ZoneShape,
};
use fluidcraft_case::solar::{Irradiance, SunPosition};
use fluidcraft_case::species::{library_gas, Species};
use fluidcraft_case::thermal::Energy;
use fluidcraft_case::units::{point, written};
use fluidcraft_case::ventilation::OccupiedZone;
use fluidcraft_case::zones::{DiskMode, PhysicsZone, Rotation, ZoneModel};
use fluidcraft_report::RunRow;
use serde_json::{json, Value};

/// `en`, or `no` in Norwegian.
fn say(nb: bool, en: &str, no: &str) -> String {
    if nb { no } else { en }.to_string()
}

/// What an object is called beside its kind, where its name does not say that already: "Fire", "Fire: Sofa".
fn named(kind: String, name: &str) -> String {
    let says = name.to_lowercase().contains(&kind.to_lowercase());
    if says {
        name.to_string()
    } else {
        format!("{kind}: {name}")
    }
}

/// Where a shape is: "in the box from (0, 0, 0) m to (1, 1, 2) m".
fn placed(shape: &ZoneShape, nb: bool) -> String {
    let w = |en: &str, no: &str| say(nb, en, no);
    let at = |p: &[f64; 3]| point(*p, "m", num);
    let radius = |r: f64| format!("{} {}", w("with a radius of", "med radius"), length_text(r));
    match shape {
        ZoneShape::Box { min, max } => format!("{} {} {} {}", w("in the box from", "i boksen fra"), at(min), w("to", "til"), at(max)),
        ZoneShape::Sphere { centre, radius: r } => format!("{} {} {}", w("in the ball about", "i kulen rundt"), at(centre), radius(*r)),
        ZoneShape::Cylinder { centre, axis, radius: r, length } => {
            let (about, runs) = (w("in the cylinder about", "i sylinderen rundt"), w("long", "lang"));
            format!("{about} {} {} {}, {} {runs} {}", at(centre), w("along", "langs"), direction_words(*axis), length_text(*length), radius(*r))
        }
        ZoneShape::TurnedBox { centre, size, turn } => {
            let sides = format!("{} × {} × {}", length_text(size[0]), length_text(size[1]), length_text(size[2]));
            format!("{} {}, {sides}, {} {}°", w("in the box about", "i boksen rundt"), at(centre), w("turned", "dreid"), num(*turn))
        }
    }
}

/// When something starts and how long it lasts, where that is not from the start and to the end.
fn lasts(start: f64, duration: Option<f64>, nb: bool) -> Option<String> {
    let s = |t: f64| written(t, "s", num);
    match (start > 0.0, duration) {
        (false, None) => None,
        (true, None) => Some(format!("{} {}", say(nb, "from", "fra"), s(start))),
        (_, Some(d)) => Some(format!("{} {} {} {}", say(nb, "from", "fra"), s(start), say(nb, "for", "i"), s(d))),
    }
}

/// What the models of physics `p` do, and the settings that this tells.
pub(super) fn of_physics(case: &Case, p: &Continuum, nb: bool) -> (Vec<RunRow>, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let steady = case.solver.method.run_kind() == RunKind::Steady;
    let mut rows = vec![];
    let mut told = vec!["density", "equation_of_state", "scalars", "solar", "fires", "ventilation", "waves", "scale_resolving"];

    // how heavy the fluid is where the material's density does not say it
    let gas = |what: String, at: f64| format!("{what} {} {}", w("at", "ved"), written(at, "Pa", num));
    let density = match (&p.equation_of_state, &p.density) {
        (EquationOfState::IdealGas { molar_mass, reference_pressure }, _) => {
            told.push("reference_pressure");
            let relative = format!("{} {}", w("pressures are relative to", "trykk er regnet fra"), written(*reference_pressure, "Pa", num));
            Some(format!("{}, {} kg/mol; {relative}", w("that of an ideal gas (compressible)", "som en ideell gass (kompressibel)"), num(*molar_mass)))
        }
        (_, DensityModel::Constant) => None,
        (_, DensityModel::Boussinesq) => {
            Some(w("the same everywhere but for what rises and sinks (Boussinesq)", "lik overalt, bortsett fra det som stiger og synker (Boussinesq)"))
        }
        (_, DensityModel::IdealGas { reference_pressure }) => {
            Some(gas(w("that of an ideal gas, by the temperature and what it holds,", "som en ideell gass, etter temperaturen og hva den inneholder,"), *reference_pressure))
        }
        (_, DensityModel::Polynomial { coefficients }) => {
            Some(format!("{} {} kg/m³", w("by the temperature T in kelvin:", "etter temperaturen T i kelvin:"), powers(coefficients)))
        }
    };
    rows.extend(density.map(|d| row(&w("Density", "Tetthet"), d)));

    // the eddies that a run resolves, and the ones it does not
    if let Some(s) = p.scale_resolving.as_ref().or(Some(&Default::default())).filter(|_| matches!(p.turbulence, Turbulence::Les | Turbulence::Des)) {
        let mut says = vec![match p.turbulence {
            Turbulence::Des => format!("{} {} {}", s.des.label(), w("on", "på"), s.des_base.label()),
            _ if s.constant.locked => format!("{} {} {}", s.subgrid.label(), w("with the constant", "med konstanten"), num(s.constant.value)),
            _ => s.subgrid.label().to_string(),
        }];
        if s.synthetic_inflow {
            says.push(w("eddies are made at the inlet", "virvler lages ved innløpet"));
        }
        rows.push(row(&w("Eddies smaller than the cells", "Virvler mindre enn cellene"), says.join("; ")));
    }
    // what a run in time gathers of the flow, with the solvers that do
    let over_time = p.scale_resolving.clone().unwrap_or_default();
    let gathers = matches!(case.runner(), Some(Runner::OneFluid | Runner::Gas | Runner::FreeSurface)) && case.solver.method.run_kind() == RunKind::Transient;
    if gathers && over_time.statistics_on(p.turbulence.is_scale_resolving()) {
        let from = match over_time.statistics_start() {
            Some(t) => format!("{} {}", w("from", "fra"), written(t, "s", num)),
            None => w("once it has passed through the domain twice", "når den har gått to ganger gjennom domenet"),
        };
        rows.push(row(&w("Time statistics", "Statistikk over tid"), format!("{} {from}", w("mean and fluctuations of the flow", "middel og svingninger av strømmen"))));
    }

    for s in &p.scalars {
        let unit = if s.unit.is_empty() { String::new() } else { format!(" {}", s.unit) };
        let mut says =
            vec![format!("{}{unit} {}", num(s.initial), w("at the start", "ved start")), format!("{} {}", w("diffusivity", "diffusivitet"), written(s.diffusivity, "m²/s", num))];
        if !matches!(p.turbulence, Turbulence::Laminar | Turbulence::Inviscid) {
            says.push(format!("{} {}", w("turbulent Schmidt number", "turbulent Schmidt-tall"), num(s.turbulent_schmidt)));
        }
        if s.fraction {
            says.push(w("kept between 0 and 1", "holdes mellom 0 og 1"));
        }
        says.extend(s.expansion.map(|e| format!("{} {}", w("lifts the fluid, with an expansion of", "løfter fluiden, med en utvidelse på"), num(e))));
        rows.push(row(&named(w("Scalar", "Skalar"), &s.name), says.join("; ")));
    }

    if let Some(s) = &p.species {
        let carrier = library_gas(&s.carrier).map_or(s.carrier.clone(), |g| g.formula.to_string());
        let gases: Vec<String> = s.components.iter().map(|c| format!("{} % {}", num(100.0 * c.initial), c.label())).collect();
        let held = format!("{} {} {carrier}, {}", gases.join(", "), w("in", "i"), w("by mass at the start", "av massen ved start"));
        rows.push(row(&w("Gases", "Gasser"), if gases.is_empty() { carrier.clone() } else { held }));
        for r in &s.releases {
            let says = [Some(format!("{} {}", written(r.mass_flow, "kg/s", num), r.gas)), Some(placed(&r.shape, nb)), lasts(r.start, r.duration, nb)];
            rows.push(row(&named(w("Release", "Utslipp"), &r.name), says.into_iter().flatten().collect::<Vec<_>>().join(", ")));
        }
        if let Some(t) = &s.transport {
            let mut says = match t.diffusion {
                Diffusion::Lewis { lewis } => format!("{}, {}", t.diffusion.label(), num(lewis)),
                Diffusion::Schmidt { schmidt } => format!("{}, {}", t.diffusion.label(), num(schmidt)),
                _ => t.diffusion.label().to_string(),
            };
            if t.enthalpy_flux {
                says += &format!("; {}", w("they carry heat with them as they spread", "de fører varme med seg når de sprer seg"));
            }
            rows.push(row(&w("How the gases mix", "Slik gassene blander seg"), says));
        }
        told.extend(["species.carrier", "species.components", "species.releases", "species.transport"]);
    }
    if let Some(r) = combustion::of(p) {
        let what = combustion::mechanism(&r.mechanism).map_or_else(|| w("your own", "egne"), |m| m.name.to_string());
        let equations: Vec<&str> = r.reactions.iter().map(|x| x.equation.as_str()).collect();
        rows.push(row(&w("Reactions", "Reaksjoner"), format!("{what}: {}; {}", equations.join(", "), r.rate.value.label())));
        for i in &r.ignition {
            let long =
                if steady { format!("{} {} {}", w("for", "i"), i.iterations, w("iterations", "iterasjoner")) } else { lasts(i.start, Some(i.duration), nb).unwrap_or_default() };
            rows.push(row(&named(w("Ignition", "Tenning"), &i.name), format!("{} {} {}, {long}", w("held at", "holdes på"), temperature(i.temperature), placed(&i.shape, nb))));
        }
        told.extend(["species.reactions.mechanism", "species.reactions.reactions", "species.reactions.rate", "species.reactions.ignition"]);
    }

    for f in &p.fires {
        use fluidcraft_case::fire::FireShape;
        let place = match &f.shape {
            FireShape::Box { min, max } => placed(&ZoneShape::Box { min: *min, max: *max }, nb),
            FireShape::Cylinder { centre, axis, radius, length } => placed(&ZoneShape::Cylinder { centre: *centre, axis: *axis, radius: *radius, length: *length }, nb),
            FireShape::Sphere { centre, radius } => placed(&ZoneShape::Sphere { centre: *centre, radius: *radius }, nb),
            FireShape::Burner { boundary, .. } => format!("{} {boundary}", w("on", "på")),
        };
        let away = format!("{} % {}", num(100.0 * f.radiative_fraction.value), w("of the heat leaves as radiation", "av varmen går bort som stråling"));
        rows.push(row(
            &named(w("Fire", "Brann"), &f.name),
            format!("{}, {place}; {away}", {
                let words = f.summary();
                if nb {
                    super::norwegian(&words, &[("steady", "hele tiden"), ("table of", "etter en tabell med"), ("points, peak", "punkter, på det meste"), (" to ", " til ")])
                } else {
                    words
                }
            }),
        ));
    }

    if let Some(s) = &p.solar {
        let sun = match &s.sun {
            SunPosition::Direction { towards_sun } => format!("{} {}", w("towards", "i retning"), direction_words(*towards_sun)),
            SunPosition::Calendar { .. } => s.label(),
        };
        let strength = match &s.irradiance {
            Irradiance::Fixed { direct_normal, diffuse_horizontal } => {
                let [sun, sky] = [direct_normal, diffuse_horizontal].map(|x| written(*x, "W/m²", num));
                if nb {
                    format!("{sun} rett fra solen og {sky} fra himmelen")
                } else {
                    format!("{sun} straight from the sun and {sky} from the sky")
                }
            }
            Irradiance::ClearSky { model, .. } if s.sunshine < 1.0 => {
                format!("{} % {} {}", num(100.0 * s.sunshine), w("of the sunshine of a clear sky,", "av solskinnet fra klar himmel,"), model.label())
            }
            Irradiance::ClearSky { model, .. } => format!("{}, {}", w("clear sky", "klar himmel"), model.label()),
        };
        let mut says = vec![sun, strength, format!("{} {} %", w("the ground gives back", "bakken kaster tilbake"), num(100.0 * s.ground_reflectance))];
        if !s.shading {
            says.push(w("nothing casts a shadow", "ingenting kaster skygge"));
        }
        if !steady && s.follow_run_time && matches!(s.sun, SunPosition::Calendar { .. }) {
            says.push(w("the sun moves with the time", "solen flytter seg med tiden"));
        }
        rows.push(row(&w("Sun", "Sol"), says.join("; ")));
    }

    if let Some(v) = &p.ventilation {
        if v.age_of_air {
            rows.push(row(&w("Age of the air", "Alderen på luften"), w("worked out", "regnes ut")));
        }
        rows.extend(v.contaminant.as_ref().map(|g| row(&w("Removal of", "Fjerning av"), g.clone())));
        if let Some(c) = &v.comfort {
            let warm = c.radiant_temperature.label();
            let warm = if nb {
                super::norwegian(
                    &warm,
                    &[("from the surfaces round each point", "fra flatene rundt hvert punkt"), ("the air temperature", "som luften"), ("everywhere", "overalt")],
                )
            } else {
                warm
            };
            let warm = format!("{}: {warm}", w("radiant temperature", "strålingstemperatur"));
            let mut says = vec![c.label(), warm, format!("{} {} %", w("relative humidity", "relativ fuktighet"), num(v.relative_humidity))];
            says.extend(c.turbulence_intensity.map(|t| format!("{} {} %", w("turbulence", "turbulens"), num(100.0 * t))));
            if c.external_work != 0.0 {
                says.push(format!("{} {} met", w("external work", "ytre arbeid"), num(c.external_work)));
            }
            rows.push(row(&w("Comfort", "Komfort"), says.join("; ")));
        }
        let people = match v.occupied_zone {
            OccupiedZone::WholeRegion => w("everywhere", "overalt"),
            OccupiedZone::Room { height, clearance } => {
                let (up, off) = (length_text(height), length_text(clearance));
                if nb {
                    format!("opp til {up} over gulvet, {off} fra veggene")
                } else {
                    format!("up to {up} above the floor, {off} from the walls")
                }
            }
            OccupiedZone::Box { min, max } => placed(&ZoneShape::Box { min, max }, nb),
        };
        rows.push(row(&w("Where people are", "Der folk er"), people));
    }

    if let Some(m) = &p.particles {
        let both = match m.coupling {
            Coupling::TwoWay => w("the flow carries them, and they push back on it", "strømmen bærer dem, og de skyver tilbake på den"),
            Coupling::OneWay => w("the flow carries them, and they do not change it", "strømmen bærer dem, og de endrer den ikke"),
        };
        rows.push(row(&w("Particles", "Partikler"), format!("{both}; {} {}", w("drag by", "motstand etter"), m.drag.label())));
        told.extend(["particles.coupling", "particles.drag"]);
    }

    if let Some(v) = &p.waves {
        let mut says = vec![wave(&v.wave, nb), format!("{} {}", w("along", "langs"), direction_words(v.heading))];
        says.extend(v.depth.map(|d| format!("{} {}", w("in water with a depth of", "i vann med en dybde på"), written(d, "m", num))));
        says.push(match v.start {
            WaveStart::Waves => w("in the whole domain from the start", "i hele regneområdet fra start"),
            WaveStart::Calm => w("they come in over calm water", "de kommer inn over rolig vann"),
        });
        rows.push(row(&w("Waves", "Bølger"), says.join("; ")));
    }
    rows.extend(more_fluids(case, p, nb, &mut told));
    rows.extend(near_walls(p, nb, &mut told));
    (rows, told)
}

/// How high waves are and how long they last: "regular, 0.2 m high with a period of 2 s (Stokes 5th order)".
fn wave(of: &fluidcraft_waves::WaveSpec, nb: bool) -> String {
    use fluidcraft_waves::{CurrentCriterion, Spectrum, Spreading, WaveSpec};
    let w = |en: &str, no: &str| say(nb, en, no);
    let long = |period: f64| format!("{} {}", w("with a period of", "med periode"), written(period, "s", num));
    let on = |current: f64| if current == 0.0 { String::new() } else { format!("; {} {}", w("on a current of", "på en strøm på"), written(current, "m/s", num)) };
    match of {
        WaveSpec::Regular { height, period, theory, current } => {
            let theory = theory.map(|t| format!(" ({})", t.label())).unwrap_or_default();
            let (CurrentCriterion::Eulerian(u) | CurrentCriterion::MassTransport(u)) = *current;
            format!("{}, {} {} {}{theory}{}", w("regular", "regelmessige"), written(*height, "m", num), w("high", "høye"), long(*period), on(u))
        }
        WaveSpec::Irregular(s) => {
            let kind = match s.spectrum {
                Spectrum::Jonswap { .. } => "JONSWAP".to_string(),
                Spectrum::PiersonMoskowitz { .. } => "Pierson–Moskowitz".to_string(),
                Spectrum::Table { .. } => w("a spectrum from a table", "et spekter fra en tabell"),
            };
            let high = format!("{} {}", w("significant height", "signifikant høyde"), written(s.spectrum.hs(), "m", num));
            let mut says = format!("{kind}, {high} {}{}", long(std::f64::consts::TAU / s.spectrum.peak()), on(s.current));
            if let Spreading::Cos2s { s } = s.spreading {
                says += &format!("; {} {}", w("from several directions, s =", "fra flere retninger, s ="), num(s));
            }
            if let Some(f) = &s.focus {
                let crest = f.crest.map(|c| format!(" {} {}", w("of", "på"), written(c, "m", num))).unwrap_or_default();
                let (far, when) = (written(f.x, "m", num), written(f.t, "s", num));
                says += &if nb {
                    format!("; en topp{crest} {far} fra der bølgene begynner, etter {when}")
                } else {
                    format!("; a crest{crest} at {far} from where the waves begin, after {when}")
                };
            }
            says
        }
    }
}

/// Where a layer or a box of something is at the start.
fn started(r: &StartRegion, nb: bool) -> String {
    let w = |en: &str, no: &str| say(nb, en, no);
    match *r {
        StartRegion::Layer { from, to } => format!("{} {} {} {}", w("in the layer from", "i laget fra"), written(from, "m", num), w("to", "til"), written(to, "m", num)),
        StartRegion::Box { min, max } => placed(&ZoneShape::Box { min, max }, nb),
    }
}

/// What more than one fluid does in physics `p`: a surface between them, one spread out in the other, a film on walls.
fn more_fluids(case: &Case, p: &Continuum, nb: bool, told: &mut Vec<&'static str>) -> Vec<RunRow> {
    let w = |en: &str, no: &str| say(nb, en, no);
    // (the temperature at which the solvers take the density of a gas in bubbles)
    let warm = p.energy.as_ref().map_or(Energy::STANDARD_TEMPERATURE, Energy::reference);
    let weighs = |of: Result<PhaseProperties, String>| of.map(|x| format!(" ({})", written(x.density, "kg/m³", num))).unwrap_or_default();
    let share = |f: f64| format!("{} % {}", num(100.0 * f), w("of the volume", "av volumet"));
    let at_start = |initial: f64, start: &[FractionStart]| {
        let parts = start.iter().map(|s| format!("{} {}", share(s.fraction), started(&s.region, nb)));
        format!("{} {}", std::iter::once(share(initial)).chain(parts).collect::<Vec<_>>().join(", "), w("at the start", "ved start"))
    };
    let mut rows = vec![];
    if let Some(m) = &p.multiphase {
        let fluids: Vec<String> = m.fluids.iter().map(|f| super::fluid(case, f)).collect();
        rows.push(row(&w("Fluids between them", "Fluider mellom dem"), fluids.join(", ")));
        rows.extend(m.start.iter().map(|s| row(&format!("{} {}", s.material, w("at the start", "ved start")), started(&s.region, nb))));
        told.push("multiphase");
    }
    if let Some(t) = &p.surface_tension {
        rows.push(row(&w("Surface tension", "Overflatespenning"), written(t.coefficient.value, "N/m", num)));
        told.push("surface_tension");
    }
    if p.full_viscous_stress {
        rows.push(row(&w("Friction at the surface", "Friksjon ved overflaten"), w("the full viscous stress", "hele skjærspenningen")));
        told.push("full_viscous_stress");
    }
    if let Some(c) = &p.cavitation {
        let boils = format!("{} {}", w("the liquid boils under an absolute pressure of", "væsken koker under et absolutt trykk på"), written(c.vapour_pressure.value, "Pa", num));
        let from = format!("{} {}", w("pressures are relative to", "trykk er regnet fra"), written(c.reference_pressure, "Pa", num));
        rows.push(row(&w("Cavitation", "Kavitasjon"), format!("{}; {boils}; {from}", c.model.label())));
        told.extend(["cavitation.model.type", "cavitation.vapour_pressure", "cavitation.reference_pressure"]);
    }
    if let Some(e) = &p.evaporation {
        let heat = format!("{} {} kJ/kg", w("latent heat", "fordampningsvarme"), num(1e-3 * e.latent_heat.value));
        rows.push(row(&w("Evaporation and condensation", "Fordampning og kondensering"), format!("{} {}; {heat}", w("at", "ved"), temperature(e.saturation_temperature.value))));
        told.extend(["evaporation.saturation_temperature", "evaporation.latent_heat"]);
    }
    if let Some(m) = &p.mixture {
        let of = format!("{} {} {}{}", m.dispersed.label(), w("of", "på"), length_text(m.diameter), weighs(m.properties(&case.setup, warm)));
        let slip = format!("{} {}", w("falls or rises through it by", "synker eller stiger gjennom den etter"), m.drag.label());
        rows.push(row(&w("Spread out in the fluid", "Spredt i fluiden"), format!("{of}; {}; {slip} ({})", at_start(m.initial, &m.start), w("mixture model", "blandingsmodell"))));
        for i in &m.injections {
            let much = match i.rate {
                InjectionRate::MassFlow(q) => written(q, "kg/s", num),
                InjectionRate::VolumeFlow(q) => written(q, "m³/s", num),
            };
            let place = match &i.place {
                InjectionPlace::Zone { shape } => placed(shape, nb),
                InjectionPlace::Boundary { boundary } => format!("{} {boundary}", w("through", "gjennom")),
            };
            let says = [Some(much), Some(place), lasts(i.start, i.duration, nb)];
            rows.push(row(&named(w("Let in", "Slippes inn"), &i.name), says.into_iter().flatten().collect::<Vec<_>>().join(", ")));
        }
        told.extend(["mixture.dispersed", "mixture.diameter", "mixture.initial", "mixture.start", "mixture.drag", "mixture.injections"]);
    }
    if let Some(e) = &p.eulerian {
        for x in &e.phases {
            let of = format!("{} {} {}{}", x.material.label(), w("of", "på"), length_text(x.diameter), weighs(x.properties(&case.setup, warm)));
            let mut says = vec![of, at_start(x.initial, &x.start)];
            says.extend(x.temperature.map(temperature));
            let moves = format!("{} {}", w("has a velocity of its own, with drag by", "har sin egen hastighet, med motstand etter"), x.interaction.drag.value.label());
            says.push(format!("{moves} ({})", w("two-fluid model", "tofluidmodell")));
            rows.push(row(&named(w("Spread out in the fluid", "Spredt i fluiden"), &x.name), says.join("; ")));
        }
        if let Some(b) = &e.population {
            let says = format!(
                "{}: {}; {}: {}; {} {}",
                w("break up", "deler seg"),
                b.breakup.label(),
                w("merge", "slår seg sammen"),
                b.coalescence.label(),
                b.classes,
                w("sizes", "størrelser")
            );
            rows.push(row(&w("Their sizes change", "Størrelsene endrer seg"), says));
            told.extend(["eulerian.population.breakup.type", "eulerian.population.coalescence.type", "eulerian.population.classes"]);
        }
        if e.gas_expansion {
            rows.push(row(&w("They grow as the pressure falls", "De vokser når trykket faller"), w("on", "på")));
        }
        if let HeatTransfer::Constant { value } = e.heat {
            rows.push(row(&w("Heat to and from them", "Varme til og fra dem"), format!("Nu = {}", num(value))));
        }
        told.extend(["eulerian.phases", "eulerian.gas_expansion", "eulerian.heat"]);
    }
    if let Some(f) = &p.film {
        let on: Vec<String> = f
            .walls
            .iter()
            .map(|x| {
                let thick = (x.initial_thickness > 0.0).then(|| format!("{} {}", length_text(x.initial_thickness), w("at the start", "ved start")));
                let ice = (x.initial_ice > 0.0).then(|| format!("{} {}", length_text(x.initial_ice), w("of ice at the start", "is ved start")));
                let has: Vec<String> = [thick, ice].into_iter().flatten().collect();
                if has.is_empty() {
                    x.boundary.clone()
                } else {
                    format!("{} ({})", x.boundary, has.join(", "))
                }
            })
            .collect();
        let mut says =
            vec![format!("{}, {}, {}", f.liquid.name, written(f.density, "kg/m³", num), written(f.liquid.viscosity, "Pa·s", num)), format!("{} {}", w("on", "på"), on.join(", "))];
        says.extend(f.feeds.iter().map(|x| format!("{} {} {}", written(x.mass_flow, "kg/s", num), w("comes in at", "kommer inn ved"), x.boundary)));
        let takes = [(f.heat.is_some(), w("heat", "varme")), (f.evaporation.is_some(), w("evaporation", "fordampning")), (f.icing.is_some(), w("icing", "ising"))];
        let takes: Vec<String> = takes.into_iter().filter(|t| t.0).map(|t| t.1).collect();
        if !takes.is_empty() {
            says.push(format!("{} {}", w("with", "med"), takes.join(", ")));
        }
        rows.push(row(&w("Film of liquid", "Væskefilm"), says.join("; ")));
        told.extend(["film.liquid", "film.density", "film.walls", "film.feeds"]);
    }
    rows
}

/// What physics `p` has beside its turbulence model: at the walls, at the start, and the noise that is estimated from it.
fn near_walls(p: &Continuum, nb: bool, told: &mut Vec<&'static str>) -> Vec<RunRow> {
    let w = |en: &str, no: &str| say(nb, en, no);
    let on = || w("on", "på");
    let mut rows = vec![];
    if p.wall_treatment != WallTreatment::AllYPlus {
        rows.push(row(&w("Flow next to walls", "Strøm inntil vegger"), p.wall_treatment.label().into()));
    }
    if let Some(c) = &p.curvature_correction {
        let strength = if c.scale.is_auto() { on() } else { num(c.scale.value) };
        rows.push(row(&w("Curvature correction", "Korreksjon for krumme strømlinjer"), strength));
    }
    if p.start.locked {
        let from = match p.start.value {
            FlowStart::PotentialFlow => w("potential flow", "potensialstrøm"),
            FlowStart::UniformVelocity => w("the same velocity everywhere", "den samme farten overalt"),
        };
        rows.push(row(&w("The run starts from", "Kjøringen starter fra"), from));
    }
    if p.initial_pressure != 0.0 {
        rows.push(row(&w("Pressure at the start", "Trykk ved start"), written(p.initial_pressure, "Pa", num)));
    }
    if p.reference_pressure.locked && !told.contains(&"reference_pressure") {
        rows.push(row(&w("Pressures are relative to", "Trykk er regnet fra"), written(p.reference_pressure.value, "Pa", num)));
    }
    if let Some(q) = &p.qcr {
        rows.push(row(&w("Flow in corners", "Strøm i hjørner"), q.variant.label().into()));
    }
    if p.kato_launder {
        rows.push(row(&w("Kato–Launder production", "Kato–Launder-produksjon"), on()));
    }
    if let Some(t) = &p.initial_turbulence {
        rows.push(row(&w("Turbulence at the start", "Turbulens ved start"), format!("{} %, ν_t/ν = {}", num(100.0 * t.intensity), num(t.viscosity_ratio))));
    }
    if let Some(d) = p.free_surface_turbulence.as_ref().and_then(|f| f.interface_damping.as_ref()) {
        let of = super::of(d);
        let set: Vec<String> = of.as_object().into_iter().flatten().filter_map(|(k, v)| Some(format!("{} {}", k.replace('_', " "), num(v.as_f64()?)))).collect();
        rows.push(row(&w("Turbulence dies out at the surface", "Turbulensen dør ut ved overflaten"), if set.is_empty() { on() } else { set.join("; ") }));
        told.push("free_surface_turbulence");
    }
    if let Some(n) = &p.broadband_noise {
        rows.push(row(&w("Noise from the turbulence", "Støy fra turbulensen"), n.label()));
        told.extend(["broadband_noise.proudman", "broadband_noise.boundary_layer"]);
    }
    if let TimeStepping::Adaptive { target_mean_courant, target_max_courant, min_dt, max_dt, .. } = &p.time_stepping.value {
        let mut says = vec![format!("{} {}, {} {}", w("mean", "middel"), num(*target_mean_courant), w("largest", "største"), num(*target_max_courant))];
        says.extend((*min_dt > 0.0).then(|| format!("{} {}", w("never shorter than", "aldri kortere enn"), written(*min_dt, "s", num))));
        says.extend((*max_dt > 0.0).then(|| format!("{} {}", w("never longer than", "aldri lengre enn"), written(*max_dt, "s", num))));
        rows.push(row(&w("Courant number", "Courant-tall"), says.join("; ")));
        told.push("time_stepping");
    }
    told.extend(["wall_treatment", "curvature_correction", "qcr", "kato_launder", "initial_turbulence", "start", "initial_pressure", "reference_pressure"]);
    rows
}

/// What the models of physics `p` are when nobody sets anything in them, beside which what was set shows.
pub(super) fn as_standard(p: &Continuum) -> Value {
    fn plain<M, T: serde::Serialize>(m: &Option<M>, of: impl FnOnce(&M) -> T) -> Value {
        m.as_ref().map_or(Value::Null, |m| super::of(&of(m)))
    }
    let of_heat = |e: &Energy| Energy { radiation: e.radiation.as_ref().map(|r| Radiation::new(r.model)), ..Energy::at(e.initial_temperature) };
    let of_gases = |s: &Species| Species { reactions: s.reactions.as_ref().map(|r| Reactions::of(r.reactions.clone())), ..Default::default() };
    let of_film = |f: &LiquidFilm| LiquidFilm {
        heat: f.heat.as_ref().map(|_| Default::default()),
        evaporation: f.evaporation.as_ref().map(|_| Default::default()),
        icing: f.icing.as_ref().map(|_| Default::default()),
        ..Default::default()
    };
    let of_boiling = |c: &Cavitation| Cavitation::new(CavitationModel::from_id(c.model.id()).unwrap_or_default());
    let of_particles = |m: &ParticleModel| ParticleModel { impingement: m.impingement.as_ref().map(|_| Default::default()), ..Default::default() };
    let of_phases = |e: &Eulerian| {
        let phase = e.phases.first().cloned().unwrap_or_else(DispersedPhase::air_bubbles);
        Eulerian { population: e.population.as_ref().map(|_| Default::default()), ..Eulerian::with(phase) }
    };
    json!({
        "wall_treatment": WallTreatment::AllYPlus,
        "energy": plain(&p.energy, of_heat),
        "scale_resolving": plain(&p.scale_resolving, |_| ScaleResolving::default()),
        "species": plain(&p.species, of_gases),
        "particles": plain(&p.particles, of_particles),
        "cavitation": plain(&p.cavitation, of_boiling),
        "evaporation": plain(&p.evaporation, |_| Evaporation::default()),
        "mixture": plain(&p.mixture, |m| Mixture::new(m.dispersed.clone(), m.diameter)),
        "eulerian": plain(&p.eulerian, of_phases),
        "film": plain(&p.film, of_film),
        "broadband_noise": plain(&p.broadband_noise, |_| BroadbandNoise::default()),
    })
}

/// How the fluid `m` differs from one that has the same density and viscosity everywhere.
pub(super) fn material(m: &Material, nb: bool) -> Vec<RunRow> {
    let w = |en: &str, no: &str| say(nb, en, no);
    let of = |what: String| format!("{what} {} {}", w("of", "i"), m.name);
    let thick = |v: f64| written(v, "Pa·s", num);
    let mut rows = vec![];
    if let Some(n) = &m.non_newtonian {
        use fluidcraft_case::rheology::ViscosityLaw as L;
        let still = w("at rest", "i ro");
        let fast = w("where it is sheared fast", "der den skjæres fort");
        let much = match n.law {
            L::PowerLaw { consistency, index } => format!("K = {} Pa·sⁿ, n = {}", num(consistency), num(index)),
            L::Carreau { zero_shear, infinite_shear, time_constant, index } => {
                format!("{} {still}, {} {fast}; λ = {}, n = {}", thick(zero_shear), thick(infinite_shear), written(time_constant, "s", num), num(index))
            }
            L::CarreauYasuda { zero_shear, infinite_shear, time_constant, index, a } => {
                format!("{} {still}, {} {fast}; λ = {}, n = {}, a = {}", thick(zero_shear), thick(infinite_shear), written(time_constant, "s", num), num(index), num(a))
            }
            L::Cross { zero_shear, infinite_shear, time_constant, exponent } => {
                format!("{} {still}, {} {fast}; λ = {}, n = {}", thick(zero_shear), thick(infinite_shear), written(time_constant, "s", num), num(exponent))
            }
            L::HerschelBulkley { yield_stress, consistency, index } => {
                format!("{} {}; K = {} Pa·sⁿ, n = {}", w("flows from a stress of", "flyter fra en spenning på"), written(yield_stress, "Pa", num), num(consistency), num(index))
            }
            L::Bingham { yield_stress, plastic_viscosity } | L::Casson { yield_stress, plastic_viscosity } => {
                format!(
                    "{} {}, {} {}",
                    w("flows from a stress of", "flyter fra en spenning på"),
                    written(yield_stress, "Pa", num),
                    w("then with", "så med"),
                    thick(plastic_viscosity)
                )
            }
        };
        rows.push(row(&of(w("Viscosity", "Viskositet")), format!("{}: {much}", n.law.label())));
    }
    if let Some(p) = &m.phase_change {
        let at = if p.solidus == p.liquidus { temperature(p.solidus) } else { format!("{} {} {}", temperature(p.solidus), w("to", "til"), temperature(p.liquidus)) };
        rows.push(row(
            &of(w("Melting and freezing", "Smelting og frysing")),
            format!("{} {at}; {} {} kJ/kg", w("at", "ved"), w("latent heat", "smeltevarme"), num(1e-3 * p.latent_heat)),
        ));
    }
    let laws = [
        (w("Density", "Tetthet"), &m.laws.density),
        (w("Viscosity", "Viskositet"), &m.laws.viscosity),
        (w("Conductivity", "Varmeledning"), &m.laws.conductivity),
        (w("Specific heat", "Varmekapasitet"), &m.laws.specific_heat),
    ];
    let by = |law: &PropertyLaw| match law {
        PropertyLaw::PowerLaw { temperature: at, exponent } => {
            Some(format!("{} {}, {} {}", w("exponent", "eksponent"), num(*exponent), w("from its value at", "fra verdien ved"), temperature(*at)))
        }
        PropertyLaw::Sutherland { temperature: at, constant } => Some(format!("S = {} K, {} {}", num(*constant), w("from its value at", "fra verdien ved"), temperature(*at))),
        PropertyLaw::Polynomial { coefficients, t_min, t_max } => Some(format!("{}, {} {} {}", powers(coefficients), temperature(*t_min), w("to", "til"), temperature(*t_max))),
        PropertyLaw::Table { points } => {
            let ends = points.first().zip(points.last()).map(|(a, b)| format!(", {} {} {}", temperature(a.0), w("to", "til"), temperature(b.0)));
            Some(format!("{} {}{}", points.len(), w("points", "punkter"), ends.unwrap_or_default()))
        }
        PropertyLaw::Prandtl { prandtl } => Some(num(*prandtl)),
        PropertyLaw::Nasa { gas } => Some(library_gas(gas).map_or(gas.clone(), |g| g.formula.to_string())),
        PropertyLaw::KineticTheory { molar_mass, .. } | PropertyLaw::Eucken { molar_mass } => Some(format!("{} kg/mol", num(*molar_mass))),
        PropertyLaw::Constant | PropertyLaw::Reference { .. } => None,
    };
    rows.extend(laws.into_iter().filter_map(|(what, law)| {
        let law = law.as_ref().filter(|l| !matches!(l, PropertyLaw::Constant))?;
        let numbers = by(law).map(|n| format!("; {n}")).unwrap_or_default();
        Some(row(&of(what), format!("{} {}{numbers}", w("by the temperature:", "etter temperaturen:"), law.label())))
    }));
    rows
}

/// A polynomial in the temperature T: "1.2 - 0.003 T + 2e-6 T²".
fn powers(coefficients: &[f64]) -> String {
    let power = |i: usize| ["", " T", " T²", " T³", " T⁴", " T⁵"].get(i).map_or(format!(" T^{i}"), |t| t.to_string());
    let term = |(i, a): (usize, &f64)| {
        let sign = match (i, *a < 0.0) {
            (0, _) => "",
            (_, true) => " - ",
            (_, false) => " + ",
        };
        format!("{sign}{}{}", num(if i > 0 { a.abs() } else { *a }), power(i))
    };
    coefficients.iter().enumerate().map(term).collect()
}

/// How heat goes as radiation.
pub(super) fn radiation(r: &Radiation, nb: bool) -> String {
    let w = |en: &str, no: &str| say(nb, en, no);
    let mut says = r.model.label().to_string();
    if r.model == RadiationModel::DiscreteOrdinates {
        says += &format!(" (S{})", r.order);
    }
    for (k, what) in [(r.absorption, w("the fluid takes up", "fluiden tar opp")), (r.scattering, w("it scatters", "den sprer"))] {
        if k > 0.0 {
            says += &format!("; {what} {}", written(k, "1/m", num));
        }
    }
    if r.refractive_index != 1.0 {
        says += &format!("; {} {}", w("refractive index", "brytningsindeks"), num(r.refractive_index));
    }
    says
}

/// What structure the flow bends or moves in the coupling `f`, how it is held, and the settings that this tells.
pub(super) fn structure(case: &Case, f: &FsiCoupling, nb: bool) -> (String, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let at = |p: [f64; 3]| point(p, "m", num);
    let made = |density: f64, stiff: f64| format!("{}, E = {} GPa", written(density, "kg/m³", num), num(1e-9 * stiff));
    let beam = |b: &BeamSpec| format!("{} {} {} {}, {}", w("from", "fra"), at(b.root), w("to", "til"), at(b.tip), made(b.density, b.youngs_modulus));
    let mut told = vec!["name", "provenance", "surfaces", "structure", "coupling"];
    let how = match &f.structure {
        Structure::Beam(b) => Some(beam(b)),
        Structure::Modal(m) => {
            let of = m.beam.as_ref().map(beam).or_else(|| Some(m.file.as_ref()?.file_name()?.to_string_lossy().into_owned()));
            Some(of.into_iter().chain([format!("{} {}", m.modes, w("modes", "svingeformer"))]).collect::<Vec<_>>().join(", "))
        }
        Structure::SpringMount(m) => {
            let ways: Vec<String> =
                ["X", "Y", "Z"].iter().zip(m.free).zip(m.stiffness).filter(|((_, free), _)| *free).map(|((a, _), k)| format!("{a}: {}", written(k, "N/m", num))).collect();
            Some(format!("{}, {} {}", written(m.mass, "kg", num), w("on springs along", "på fjærer langs"), ways.join(", ")))
        }
        Structure::External(_) => None,
        Structure::Solid(x) => Some(format!("{}, {}", super::box_text(x.size), made(x.density, x.youngs_modulus))),
    };
    let scheme = match f.coupling {
        CouplingScheme::Explicit => w("the flow and it move in turn, once in each time step", "strømmen og den flytter seg etter tur, én gang i hvert tidssteg"),
        CouplingScheme::Implicit => w("the flow and it are brought to agree in each time step", "strømmen og den bringes til å stemme i hvert tidssteg"),
    };
    let standard = super::of(&FsiCoupling::new(&f.name, vec![], f.structure.clone()));
    let now = super::of(f);
    let kept = ["acceleration", "relaxation", "tolerance", "max_iterations", "flow_iterations", "reuse_steps", "mapping", "morphing"];
    told.extend(kept.into_iter().filter(|k| standard[*k] == now[*k]));
    let on = places(case, &f.surfaces, "").map(|on| format!("{} {on}", w("on", "på")));
    let says = [Some(f.structure.label().to_string()), how, on, Some(scheme)];
    (says.into_iter().flatten().collect::<Vec<_>>().join("; "), told)
}

/// How the sides of a periodic pair are joined, what drives the flow through it, and the settings that this tells.
pub(super) fn periodic(case: &Case, p: &PeriodicPair, nb: bool) -> (String, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let how = match &p.transform {
        PeriodicTransform::Translation { offset: None } => {
            w("the flow that leaves one side comes in at the other", "strømmen som går ut på den ene siden, kommer inn på den andre")
        }
        PeriodicTransform::Translation { offset: Some(d) } => {
            format!(
                "{} {}",
                w("the flow that leaves one side comes in at the other, moved by", "strømmen som går ut på den ene siden, kommer inn på den andre, flyttet med"),
                point(*d, "m", num)
            )
        }
        PeriodicTransform::Rotation { axis, angle, .. } => {
            let turned = angle.map(|a| format!(" {}°", num(a))).unwrap_or_default();
            let about = format!("{} {}", w("about", "om"), direction_words(*axis));
            format!("{}{turned} {about}", w("the flow that leaves one side comes in at the other, turned", "strømmen som går ut på den ene siden, kommer inn på den andre, dreid"))
        }
    };
    let sides = [&p.side_a, &p.side_b].map(|s| places(case, s, "").unwrap_or_default());
    let mut says = vec![format!("{} {} {}", sides[0], w("and", "og"), sides[1]), how];
    says.extend(p.drive.as_ref().map(|d| {
        let (much, unit) = d.value();
        let much = written(much, unit, num);
        match d {
            FlowDrive::BulkVelocity { .. } => format!("{} {much} {}", w("held at", "holdes på"), w("on average", "i snitt")),
            FlowDrive::MassFlow { .. } => format!("{} {much}", w("held at", "holdes på")),
            FlowDrive::PressureDrop { .. } => format!("{} {much}", w("driven by a pressure drop of", "drives av et trykkfall på")),
        }
    }));
    (says.join("; "), vec!["name", "provenance", "side_a", "side_b", "transform", "drive"])
}

/// How the two sides of a joint in the mesh pass the flow on, and the settings that this tells.
pub(super) fn interface(case: &Case, i: &MeshInterface, nb: bool) -> (String, Vec<&'static str>) {
    let sides = [&i.side_a, &i.side_b].map(|s| places(case, s, "").unwrap_or_default());
    (format!("{} {} {}; {}", sides[0], say(nb, "and", "og"), sides[1], i.kind.label()), vec!["name", "provenance", "side_a", "side_b", "kind.type"])
}

/// What the models of physics `p` do at boundary `b`, and the settings that this tells.
pub(super) fn at_boundary(p: Option<&Continuum>, b: &Boundary, nb: bool) -> (Vec<String>, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let mut says = vec![];
    if let Some(t) = &b.thin_wall {
        says.push(format!("{} {} {} {}", w("behind a layer of", "bak et lag på"), length_text(t.thickness), w("of", "med"), written(t.conductivity, "W/(m·K)", num)));
    }
    let table = |what: String, name: &str| format!("{what} {} {name}", w("by the table", "etter tabellen"));
    says.extend(b.tables.temperature.as_ref().map(|t| table(w("temperature in time", "temperatur i tid"), &t.name)));
    says.extend(b.tables.temperature_profile.as_ref().map(|t| table(w("temperature", "temperatur"), &t.table.name)));
    says.extend(b.tables.turbulence_profile.as_ref().map(|t| table(w("turbulence", "turbulens"), &t.table.name)));
    let back = !b.kind.lets_flow_in() && !matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry);
    let comes = |what: String| if back { format!("{} {what}", w("what comes back in has", "det som kommer inn igjen, har")) } else { what };
    for s in &b.scalars {
        let unit = p.and_then(|p| p.scalars.iter().find(|x| x.name == s.scalar)).map(|x| x.unit.as_str()).filter(|u| !u.is_empty());
        says.push(if s.flux {
            let unit = unit.map(|u| format!("{u}·")).unwrap_or_default();
            format!("{} {} {unit}m/s {} {}", w("gives off", "avgir"), num(s.value), w("of", "av"), s.scalar)
        } else {
            comes(format!("{} {}{}", s.scalar, num(s.value), unit.map(|u| format!(" {u}")).unwrap_or_default()))
        });
    }
    let gases: Vec<String> = b.species.iter().map(|g| format!("{} % {}", num(100.0 * g.mass_fraction), library_gas(&g.gas).map_or(g.gas.as_str(), |g| g.formula))).collect();
    if !gases.is_empty() {
        says.push(comes(format!("{} {}", gases.join(", "), w("by mass", "av massen"))));
    }
    if let Some(r) = &b.radiation {
        says.extend(r.emissivity.map(|e| format!("{} {}", w("emissivity", "emissivitet"), num(e))));
        says.extend(r.temperature.map(|t| format!("{} {}", w("what is seen through it has", "det som ses gjennom den, har"), temperature(t))));
    }
    if let Some(s) = &b.solar {
        let through = if s.transmissivity > 0.0 { format!(" {} {} %", w("and lets through", "og slipper gjennom"), num(100.0 * s.transmissivity)) } else { String::new() };
        says.push(format!("{} {} % {}{through}", w("takes up", "tar opp"), num(100.0 * s.absorptivity), w("of the sunshine", "av solskinnet")));
    }
    says.extend(b.particles.as_ref().map(|p| match p {
        ParticleBc::Rebound { normal, tangential } if *normal == 1.0 && *tangential == 1.0 => w("particles bounce off", "partikler spretter av"),
        ParticleBc::Rebound { normal, tangential } => {
            let kept = format!("{} % / {} %", num(100.0 * normal), num(100.0 * tangential));
            format!("{} {kept}", w("particles bounce off and keep, across and along the wall,", "partikler spretter av og beholder, på tvers og langs veggen,"))
        }
        ParticleBc::Stick => w("particles stick", "partikler blir sittende"),
        ParticleBc::Escape => w("particles leave", "partikler går ut"),
        ParticleBc::Film => w("droplets join the film", "dråper går inn i filmen"),
    }));
    if b.backflow != Default::default() {
        says.push(w("nothing comes back in", "ingenting kommer inn igjen"));
    }
    let degassing = || w("lets out what is spread in the liquid, and not the liquid", "slipper ut det som er spredt i væsken, og ikke væsken");
    says.extend(b.dispersed.as_ref().map(|d| match d {
        DispersedBc::Fraction { value } => {
            let what = p.and_then(|p| p.mixture.as_ref()).map_or_else(|| w("of the other", "av den andre"), |m| m.dispersed.label());
            format!("{} % {what} {}", num(100.0 * value), w("by volume", "av volumet"))
        }
        DispersedBc::Degassing => degassing(),
    }));
    match &b.eulerian {
        Some(PhaseBc::Inflow { phases }) => says.extend(phases.iter().map(|x| {
            let speed = x.velocity.map(|v| format!(" {} {}", w("at", "med"), along(v.iter().map(|x| x * x).sum::<f64>().sqrt(), v, nb))).unwrap_or_default();
            let size = x.diameter.map(|d| format!(" {} {}", w("of", "på"), length_text(d))).unwrap_or_default();
            let warm = x.temperature.map(|t| format!(", {}", temperature(t))).unwrap_or_default();
            format!("{} % {}{size} {}{speed}{warm}", num(100.0 * x.fraction), x.phase, w("by volume", "av volumet"))
        })),
        Some(PhaseBc::Degassing) => says.push(degassing()),
        None => {}
    }
    says.extend(b.water_level.map(|h| format!("{} {}", w("liquid up to", "væske opp til"), written(h, "m", num))));
    says.extend(b.target_mass_flow.map(|m| format!("{} {}", w("its pressure is set so that it lets out", "trykket stilles slik at den slipper ut"), written(m, "kg/s", num))));
    says.extend(b.contact_angle.map(|a| format!("{} {}°", w("contact angle", "kontaktvinkel"), num(a))));
    if b.damping.is_some() {
        says.push(w("waves die out before it", "bølger dør ut foran den"));
    }
    says.extend(b.direction_frame.as_ref().map(|f| format!("{} {f}", w("its direction is in the axes of", "retningen er i aksene til"))));
    let mut told = vec!["thin_wall", "tables.temperature", "tables.temperature_profile", "tables.turbulence_profile", "scalars", "species", "radiation", "solar"];
    told.extend(["particles", "backflow", "contact_angle", "damping", "direction_frame", "dispersed", "eulerian", "water_level", "mass_flow", "target_mass_flow"]);
    (says, told)
}

/// What stands in zone `z` and where, and the settings that this tells.
pub(super) fn zone(z: &PhysicsZone, nb: bool) -> (String, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let each = |v: [f64; 3], unit: &str| if v[0] == v[1] && v[1] == v[2] { written(v[0], unit, num) } else { point(v, unit, num) };
    let mut told = vec!["name", "provenance", "type", "shape", "model.type"];
    let mut says = vec![z.model.label().to_string()];
    match &z.model {
        ZoneModel::Porous(m) => {
            says.push(format!("{} {} {} {}", w("resistance", "motstand"), each(m.viscous, "1/m²"), w("and", "og"), each(m.inertial, "1/m")));
            told.extend(["model.viscous", "model.inertial"]);
            // (as standard, and along the axes)
            if m.porosity == 1.0 {
                told.push("model.porosity");
            }
            if m.viscous[0] == m.viscous[1] && m.viscous[1] == m.viscous[2] && m.inertial[0] == m.inertial[1] && m.inertial[1] == m.inertial[2] {
                told.extend(["model.direction_1", "model.direction_2"]);
            }
        }
        ZoneModel::Vegetation(v) => {
            says.push(v.plant.label().to_lowercase());
            says.push(format!("{} {} {}", w("leaves of", "blader på"), num(v.density_resolved().value), w("m² in each m³", "m² i hver m³")));
            told.extend(["model.plant", "model.leaf_area_density"]);
        }
        ZoneModel::Rotating(r) => {
            says.push(format!("{} {} rpm, {}", w("turns at", "går rundt med"), num(r.rpm), r.mode.label().to_lowercase()));
            told.extend(["model.rpm", "model.mode"]);
        }
        ZoneModel::Fan(f) => {
            let ends = f.curve.first().zip(f.curve.last()).map(|(a, b)| {
                let at = |p: &fluidcraft_case::zones::FanPoint| format!("{} {} {}", written(p.pressure_rise, "Pa", num), w("at", "ved"), written(p.flow, "m³/s", num));
                if f.curve.len() > 1 {
                    format!("{} {} {}", at(a), w("to", "til"), at(b))
                } else {
                    written(a.pressure_rise, "Pa", num)
                }
            });
            says.push(format!("{} {}", w("raises the pressure by", "øker trykket med"), ends.unwrap_or_default()));
            told.push("model.curve");
            hub(f.hub_radius, nb, &mut says);
            told.push("model.hub_radius");
        }
        ZoneModel::Net(n) => {
            let cloth = n.solidity.map_or_else(
                || format!("{} {}, {} {}", w("twine of", "tråd på"), length_text(n.twine_diameter), w("with a side of the mesh of", "med maskeside"), length_text(n.bar_length)),
                |s| format!("{} {} % {}", w("twine covers", "tråden dekker"), num(100.0 * s), w("of it", "av det")),
            );
            says.push(format!("{cloth}; {} {}", w("drag by", "motstand etter"), n.screen.label()));
            says.push(if n.open_water { w("water can pass around it", "vannet kan gå rundt") } else { w("all the water passes through it", "alt vannet går gjennom") });
            told.extend(["model.solidity", "model.twine_diameter", "model.bar_length", "model.screen", "model.open_water"]);
            if matches!(z.shape, ZoneShape::Cylinder { .. }) && n.bottom {
                says.push(w("with a net across its bottom", "med nett i bunnen"));
            }
            told.push("model.bottom");
        }
        ZoneModel::ActuatorDisk(d) => {
            let rpm = |says: &mut Vec<String>| {
                if d.rpm > 0.0 {
                    says.push(format!("{} {} rpm, {}", w("turns at", "går rundt med"), num(d.rpm), turns(d.rotation, nb)));
                }
            };
            match d.mode {
                DiskMode::Given => {
                    says.push(format!(
                        "{} {} {} {}",
                        w("a thrust of", "skyvekraft"),
                        written(d.thrust, "N", num),
                        w("and a torque of", "og dreiemoment"),
                        written(d.torque, "N·m", num)
                    ));
                    rpm(&mut says);
                }
                DiskMode::OpenWater => {
                    says.push(format!(
                        "{} {} {}",
                        w("thrust and torque by an open-water curve of", "skyvekraft og dreiemoment etter en friprøvekurve med"),
                        d.open_water.len(),
                        w("points", "punkter")
                    ));
                    rpm(&mut says);
                }
                DiskMode::BladeElement => {
                    rpm(&mut says);
                    says.extend(d.blades.as_ref().map(|b| blades(b, nb)));
                }
            }
            says.push(d.distribution.label().to_string());
            hub(d.hub_radius, nb, &mut says);
            told.extend([
                "model.mode",
                "model.thrust",
                "model.torque",
                "model.rpm",
                "model.rotation",
                "model.open_water",
                "model.inflow",
                "model.upstream_diameters",
                "model.distribution",
                "model.hub_radius",
                "model.blades",
            ]);
        }
        ZoneModel::ActuatorLine(l) => {
            says.push(format!("{} {} rpm, {}", w("turns at", "går rundt med"), num(l.rpm), turns(l.rotation, nb)));
            says.push(blades(&l.blades, nb));
            hub(l.hub_radius, nb, &mut says);
            told.extend(["model.rpm", "model.rotation", "model.hub_radius", "model.blades"]);
            if l.azimuth == 0.0 {
                told.push("model.azimuth");
            }
        }
    }
    says.push(placed(&z.shape, nb));
    (says.join("; "), told)
}

/// Which way something turns, seen from behind it.
fn turns(r: Rotation, nb: bool) -> String {
    match r {
        Rotation::Clockwise => say(nb, "clockwise seen from behind", "med klokken sett bakfra"),
        Rotation::Anticlockwise => say(nb, "anticlockwise seen from behind", "mot klokken sett bakfra"),
    }
}

/// A hub that nothing pushes, where there is one.
fn hub(radius: f64, nb: bool, says: &mut Vec<String>) {
    says.extend((radius > 0.0).then(|| format!("{} {}", say(nb, "a hub with a radius of", "nav med radius"), length_text(radius))));
}

/// Blades that are told by their sections.
fn blades(b: &Blades, nb: bool) -> String {
    let w = |en: &str, no: &str| say(nb, en, no);
    let mut says = format!("{} {} ({}), {} {}", b.count, w("blades", "blader"), b.kind.label().to_lowercase(), b.sections.len(), w("sections of each", "snitt i hvert"));
    if b.pitch != 0.0 {
        says += &format!(", {} {}°", w("turned", "dreid"), num(b.pitch));
    }
    says
}

/// What injector `i` lets out and how, and the settings that this tells.
pub(super) fn injector(i: &Injector, nb: bool) -> (String, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let at = |p: &[f64; 3]| point(*p, "m", num);
    let fast = |v: &[f64; 3]| along(v.iter().map(|x| x * x).sum::<f64>().sqrt(), *v, nb);
    let from = match &i.shape {
        InjectorShape::Point { position, velocity } => format!("{} {} {} {}", w("from the point", "fra punktet"), at(position), w("at", "med"), fast(velocity)),
        InjectorShape::Cone { position, direction, half_angle, speed, .. } => {
            let wide = format!("{} {}°", w("within", "innen"), num(half_angle.to_degrees()));
            format!("{} {} {} {}, {wide}", w("a spray from", "en dusj fra"), at(position), w("at", "med"), along(*speed, *direction, nb))
        }
        InjectorShape::Surface { boundary, speed } => {
            let how = speed.map_or_else(|| w("with the flow", "med strømmen"), |v| format!("{} {}", w("at", "med"), written(v, "m/s", num)));
            format!("{} {boundary} {how}", w("from", "fra"))
        }
        InjectorShape::Fill { min, max, .. } => placed(&ZoneShape::Box { min: *min, max: *max }, nb),
    };
    let size = match &i.diameter {
        SizeDistribution::Fixed { diameter } => length_text(*diameter),
        SizeDistribution::Uniform { min, max } => format!("{} {} {}", length_text(*min), w("to", "til"), length_text(*max)),
        SizeDistribution::RosinRammler { size, spread, .. } => {
            format!("{} {} ({} {})", w("about", "rundt"), length_text(*size), w("Rosin and Rammler, spread", "Rosin og Rammler, spredning"), num(*spread))
        }
    };
    let what = format!("{} {}, {} {}, {}", w("grains or droplets of", "korn eller dråper på"), size, written(i.density, "kg/m³", num), w("each", "hver"), from);
    let much = (i.mass_flow > 0.0).then(|| written(i.mass_flow, "kg/s", num));
    let says: Vec<String> = much.into_iter().chain([what]).chain((i.parcels > 0).then(|| format!("{} {}", i.parcels, w("of them followed", "av dem følges")))).collect();
    (says.join("; "), vec!["name", "provenance", "shape", "density", "diameter", "mass_flow", "parcels"])
}

/// What body `b` weighs and how it may move, and the settings that this tells.
pub(super) fn body(b: &Body, nb: bool) -> (String, Vec<&'static str>) {
    let w = |en: &str, no: &str| say(nb, en, no);
    let ways = ["X", "Y", "Z"];
    let free = match &b.motion {
        BodyMotion::Fixed => w("held still", "holdes fast"),
        BodyMotion::Free { dofs } if dofs.iter().all(|d| *d) => w("free to move and turn", "fri til å flytte og dreie seg"),
        BodyMotion::Free { dofs } => {
            let of = |at: usize| ways.into_iter().zip(&dofs[at..]).filter(|(_, free)| **free).map(|(a, _)| a).collect::<Vec<_>>().join(", ");
            let (moves, turns) = (of(0), of(3));
            let says = [(moves, w("free to move along", "fri til å flytte seg langs")), (turns, w("free to turn about", "fri til å dreie seg om"))];
            says.into_iter().filter(|(a, _)| !a.is_empty()).map(|(a, t)| format!("{t} {a}")).collect::<Vec<_>>().join("; ")
        }
    };
    let mut says = vec![
        written(b.mass, "kg", num),
        format!("{} {}", w("centre of mass at", "massesenter i"), point(b.cg, "m", num)),
        format!("{} {}", w("moments of inertia", "treghetsmomenter"), point(b.inertia, "kg·m²", num)),
        free,
    ];
    if b.initial_velocity != [0.0; 3] {
        let v = b.initial_velocity;
        says.push(format!("{} {}", w("at the start", "ved start"), along(v.iter().map(|x| x * x).sum::<f64>().sqrt(), v, nb)));
    }
    says.extend(b.mooring.iter().map(|m| {
        let ends = format!("{} {} {} {}", w("from", "fra"), point(m.fairlead, "m", num), w("to", "til"), point(m.anchor, "m", num));
        let kind = m.kind.label().to_lowercase();
        let kind = if nb {
            super::norwegian(&kind, &[("spring", "fjær"), ("catenary line", "hengende line"), ("taut line", "stram line"), ("dynamic line", "dynamisk line")])
        } else {
            kind
        };
        format!("{}: {kind}, {}, {ends}", m.name, length_text(m.length))
    }));
    (says.join("; "), vec!["name", "provenance", "surfaces", "mass", "cg", "inertia", "motion", "initial_velocity", "mooring"])
}
