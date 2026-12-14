// SPDX-License-Identifier: AGPL-3.0-or-later
//! Liquid films on walls (STAR-CCM+: "Fluid Film"; Fluent: "Eulerian Wall Film"): a thin layer
//! of liquid that runs down and along the walls it is solved on, pushed by gravity and by the
//! gas's shear on its surface and held back by the wall's friction. It is fed at its edges and
//! by spray droplets that hit it, and it leaves where the walls it is solved on end.
//!
//! * [`LiquidFilm`] – the film of a physics: its liquid, the walls it is solved on (each may
//!   start wet), the liquid fed in at the film's edges, and its own time step.
//! * [`Impingement`] – what droplets do when they reach a film wall (the particle wall condition
//!   [`crate::particles::ParticleBc::Film`]): join the film (the default), or the regimes of Bai
//!   and Gosman (1995) by their Weber number and whether the wall is wet: stick, rebound, spread
//!   or splash ([`regime`]).
//! * [`FilmResults`] – what a run gives back: the film on each wall, the liquid deposited, fed
//!   and that left at the film's edges.
//!
//! The film is thin: its thickness h is much smaller than the wall's length scales, and its
//! velocity across the thickness has the semi-parabolic profile of lubrication theory (Oron,
//! Davis and Bankoff 1997, "Long-scale evolution of thin liquid films", Rev. Mod. Phys. 69,
//! 931–980; the Eulerian wall film of the ANSYS Fluent Theory Guide; O'Rourke and Amsden 1996,
//! SAE 961961). The equations and their discretisation are in `fluidcraft_fv::film`.
//!
//! Units are SI: thicknesses in m, mass flows in kg/s, densities in kg/m³.

use crate::droplets::Liquid;
use crate::issue::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_zero_u32(x: &u32) -> bool {
    *x == 0
}

/// Density of water at 20 °C, kg/m³ (Incropera, DeWitt, Bergman and Lavine 2007, "Fundamentals
/// of Heat and Mass Transfer", 6th ed., Table A.6).
pub const WATER_DENSITY: f64 = 998.2;

/// A wall face counts as wet for the droplets that hit it when its film is at least this thick,
/// m (1 µm: about the roughness of a smooth technical surface; FluidCraft's choice).
pub const WET_THICKNESS: f64 = 1e-6;

// ------------------------------------------------------------------ the model

/// One wall the film is solved on.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmWall {
    /// The wall boundary, by name (filled in by `boundary.film`).
    #[serde(default)]
    pub boundary: String,
    /// Thickness of the film at the start, m (0: the wall starts dry).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub initial_thickness: f64,
    /// Thickness of the ice on the wall at the start, m (with icing on; 0: none).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub initial_ice: f64,
}

/// Liquid fed into the film over the edges the film's walls share with a boundary: an inlet
/// above a falling film, the lip of a feeder (STAR-CCM+: fluid film inflow at a film edge;
/// Fluent: wall film inflow).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmFeed {
    /// The boundary beside the film walls; the liquid comes in over the edges they share, spread
    /// by edge length.
    pub boundary: String,
    /// Mass flow, kg/s.
    pub mass_flow: f64,
}

/// The liquid film of a physics.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct LiquidFilm {
    /// The film's liquid: its viscosity and surface tension (and, for its temperature, its
    /// specific heat and starting temperature). Water by default.
    #[serde(default = "Liquid::water")]
    pub liquid: Liquid,
    /// Density of the liquid, kg/m³ (water at 20 °C: 998.2).
    #[serde(default = "LiquidFilm::water_density")]
    pub density: f64,
    /// The walls the film is solved on ("Liquid film" ticked on the wall).
    #[serde(default)]
    pub walls: Vec<FilmWall>,
    /// Liquid fed in at the film's edges.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub feeds: Vec<FilmFeed>,
    /// Courant number of the film's own time step, which steps the film within each time step of
    /// the flow (sub-cycling); 0 = automatic (0.5).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub courant: f64,
    /// Steady runs: most film steps to settle the film at the end of the run; 0 = automatic
    /// (200 000).
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub settle_steps: u32,
    /// Heat exchange with the wall and the gas: the film's temperature is solved (None: it is
    /// only carried with the liquid; evaporation and icing switch it on with the defaults). See
    /// [`crate::film_heat`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat: Option<crate::film_heat::FilmHeat>,
    /// Evaporation into the gas and condensation from it (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evaporation: Option<crate::film_heat::FilmEvaporation>,
    /// Freezing into ice, fresh water or sea spray (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub icing: Option<crate::film_heat::FilmIcing>,
}

impl Default for LiquidFilm {
    fn default() -> Self {
        LiquidFilm { liquid: Liquid::water(), density: WATER_DENSITY, walls: vec![], feeds: vec![], courant: 0.0, settle_steps: 0, heat: None, evaporation: None, icing: None }
    }
}

impl LiquidFilm {
    /// Default Courant number of the film's time step.
    pub const COURANT: f64 = 0.5;
    /// Default most film steps of a steady run's settling.
    pub const SETTLE_STEPS: u32 = 200_000;

    fn water_density() -> f64 {
        WATER_DENSITY
    }

    /// A water film on the walls `walls`, starting dry.
    pub fn water_on(walls: &[&str]) -> LiquidFilm {
        LiquidFilm { walls: walls.iter().map(|w| FilmWall { boundary: w.to_string(), ..FilmWall::default() }).collect(), ..LiquidFilm::default() }
    }

    pub fn courant_value(&self) -> f64 {
        if self.courant > 0.0 && self.courant.is_finite() {
            self.courant.min(1.0)
        } else {
            Self::COURANT
        }
    }

    pub fn settle_limit(&self) -> u32 {
        if self.settle_steps > 0 {
            self.settle_steps
        } else {
            Self::SETTLE_STEPS
        }
    }

    /// The film's settings of wall `boundary`, when the film is solved on it.
    pub fn wall(&self, boundary: &str) -> Option<&FilmWall> {
        self.walls.iter().find(|w| w.boundary == boundary)
    }

    /// Kinematic viscosity of the liquid, m²/s.
    pub fn nu(&self) -> f64 {
        self.liquid.viscosity / self.density
    }

    /// What is wrong with the settings, in plain words.
    pub fn problem(&self) -> Option<String> {
        if !(self.density.is_finite() && self.density > 0.0) {
            return Some("the film's liquid density must be above zero, kg/m³ (water 998.2)".into());
        }
        if !(self.liquid.viscosity.is_finite() && self.liquid.viscosity > 0.0) {
            return Some("the film's liquid viscosity must be above zero, Pa s (water 1.0e-3)".into());
        }
        if !(self.liquid.surface_tension.is_finite() && self.liquid.surface_tension > 0.0) {
            return Some("the film's liquid surface tension must be above zero, N/m (water 0.0728)".into());
        }
        if !(self.courant.is_finite() && self.courant >= 0.0) {
            return Some("the film's Courant number must be zero (automatic) or above, at most 1".into());
        }
        for w in &self.walls {
            if !(w.initial_thickness.is_finite() && w.initial_thickness >= 0.0) {
                return Some(format!("wall {}: the film's starting thickness must be zero (dry) or more, m", w.boundary));
            }
            if !(w.initial_ice.is_finite() && w.initial_ice >= 0.0) {
                return Some(format!("wall {}: the ice's starting thickness must be zero (none) or more, m", w.boundary));
            }
        }
        for f in &self.feeds {
            if !(f.mass_flow.is_finite() && f.mass_flow >= 0.0) {
                return Some(format!("the liquid fed in at {} must be zero or more, kg/s", f.boundary));
            }
        }
        crate::film_heat::problem(self)
    }

    /// The film's liquid in a few words, for the property panel and reports.
    pub fn describe(&self) -> String {
        format!("{} film ({} kg/m³, {} Pa s) on {} wall{}", self.liquid.name, self.density, self.liquid.viscosity, self.walls.len(), if self.walls.len() == 1 { "" } else { "s" })
    }
}

// ------------------------------------------------------------------ impingement

/// How droplets that reach a film wall are treated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ImpingementModel {
    /// Bai and Gosman (1995), SAE 950283, with the splash of Bai, Rusche and Gosman (2002),
    /// Atomization and Sprays 12, 1–27: the regime follows from the droplet's Weber number
    /// across the wall, its Laplace number and whether the wall is wet (STAR-CCM+: Bai-Gosman
    /// wall impingement).
    #[default]
    BaiGosman,
}

impl ImpingementModel {
    pub fn label(self) -> &'static str {
        match self {
            ImpingementModel::BaiGosman => "Bai-Gosman",
        }
    }
}

/// Droplet impingement on film walls, part of a physics' particle model (None there: every
/// droplet that reaches a film wall joins the film).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Impingement {
    #[serde(default)]
    pub model: ImpingementModel,
}

impl Impingement {
    pub fn describe(&self) -> String {
        format!("{} impingement regimes", self.model.label())
    }
}

/// What a droplet does when it hits a wall (Bai and Gosman 1995).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Regime {
    /// A wet wall, We < 2: the droplet sticks and joins the film.
    Stick,
    /// A wet wall, 2 ≤ We < 20: it bounces off the film's air cushion.
    Rebound,
    /// A wet wall, 20 ≤ We < 1320 La^−0.183: it spreads into the film.
    Spread,
    /// Above the splash threshold: part of it leaves as smaller droplets, the rest joins the
    /// film.
    Splash,
    /// A dry wall below 2630 La^−0.183: it sticks and spreads (adhesion).
    Adhesion,
}

impl Regime {
    pub fn label(self) -> &'static str {
        match self {
            Regime::Stick => "stick",
            Regime::Rebound => "rebound",
            Regime::Spread => "spread",
            Regime::Splash => "splash",
            Regime::Adhesion => "adhesion",
        }
    }
}

/// Bai and Gosman (1995): below this Weber number a droplet sticks to a wet wall.
pub const STICK_WEBER: f64 = 2.0;
/// Bai and Gosman (1995): from this Weber number on a droplet spreads on a wet wall instead of
/// rebounding.
pub const SPREAD_WEBER: f64 = 20.0;
/// Bai and Gosman (1995): the splash threshold is A La^−0.183, A = 1320 on a wet wall…
pub const SPLASH_WET: f64 = 1320.0;
/// …and A = 2630 on a dry one.
pub const SPLASH_DRY: f64 = 2630.0;
/// The exponent of the Laplace number in the splash threshold.
pub const SPLASH_EXPONENT: f64 = 0.183;

/// The Weber number of a droplet against a wall, ρ_l v_n² d / σ, with v_n its speed across the
/// wall.
pub fn weber(density: f64, normal_speed: f64, diameter: f64, surface_tension: f64) -> f64 {
    density * normal_speed * normal_speed * diameter / surface_tension.max(1e-300)
}

/// The droplet's Laplace number ρ_l σ d / μ_l².
pub fn laplace(density: f64, surface_tension: f64, diameter: f64, viscosity: f64) -> f64 {
    density * surface_tension * diameter / (viscosity * viscosity).max(1e-300)
}

/// The Weber number above which a droplet of Laplace number `la` splashes on a wet (or dry)
/// wall: 1320 La^−0.183 (2630 La^−0.183 dry) (Bai and Gosman 1995; Bai, Rusche and Gosman 2002).
pub fn splash_weber(la: f64, wet: bool) -> f64 {
    let a = if wet { SPLASH_WET } else { SPLASH_DRY };
    a * la.max(1e-300).powf(-SPLASH_EXPONENT)
}

/// The regime of a droplet hitting a wall at Weber number `we` (across the wall) with Laplace
/// number `la`, on a wet or dry wall (Bai and Gosman 1995, cold walls).
pub fn regime(we: f64, la: f64, wet: bool) -> Regime {
    let splash = splash_weber(la, wet);
    if we >= splash {
        return Regime::Splash;
    }
    if !wet {
        return Regime::Adhesion;
    }
    if we < STICK_WEBER {
        Regime::Stick
    } else if we < SPREAD_WEBER {
        Regime::Rebound
    } else {
        Regime::Spread
    }
}

/// The droplets' impacts on film walls by regime, over a run (parcels and their mass, kg or
/// kg/s).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ImpactCounts {
    pub stick: u64,
    pub rebound: u64,
    pub spread: u64,
    pub splash: u64,
    pub adhesion: u64,
    /// Mass that left the walls again as splashed droplets.
    pub splashed_mass: f64,
    /// Mass that joined the films.
    pub film_mass: f64,
}

impl ImpactCounts {
    pub fn add(&mut self, r: Regime) {
        match r {
            Regime::Stick => self.stick += 1,
            Regime::Rebound => self.rebound += 1,
            Regime::Spread => self.spread += 1,
            Regime::Splash => self.splash += 1,
            Regime::Adhesion => self.adhesion += 1,
        }
    }

    pub fn total(&self) -> u64 {
        self.stick + self.rebound + self.spread + self.splash + self.adhesion
    }

    pub fn merge(&mut self, o: &ImpactCounts) {
        self.stick += o.stick;
        self.rebound += o.rebound;
        self.spread += o.spread;
        self.splash += o.splash;
        self.adhesion += o.adhesion;
        self.splashed_mass += o.splashed_mass;
        self.film_mass += o.film_mass;
    }

    /// "120 hits on films: 40 % stick, 10 % rebound, 30 % spread, 20 % splash".
    pub fn summary(&self) -> String {
        let n = self.total();
        if n == 0 {
            return "no droplet hit a film wall".into();
        }
        let pct = |k: u64| 100.0 * k as f64 / n as f64;
        let parts: Vec<String> = [("stick", self.stick), ("rebound", self.rebound), ("spread", self.spread), ("splash", self.splash), ("adhesion", self.adhesion)]
            .iter()
            .filter(|(_, k)| *k > 0)
            .map(|(l, k)| format!("{:.0} % {l}", pct(*k)))
            .collect();
        format!("{n} hits on film walls: {}", parts.join(", "))
    }
}

// ------------------------------------------------------------------ commands

/// `film.set`: give physics `physics` the liquid film `film`, or switch it off (None).
pub fn set(setup: &mut crate::setup::Setup, physics: &str, film: Option<LiquidFilm>) -> Result<NodePath, String> {
    if let Some(p) = film.as_ref().and_then(|f| f.problem()) {
        return Err(p);
    }
    let c = setup.physics.0.iter_mut().find(|c| c.name == physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    c.film = film;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "film"]))
}

/// `boundary.film`: solve the film on wall `name` of region `region` (its starting thickness in
/// `wall`), or no longer (None). The region's physics gets a water film when it has none yet.
pub fn set_boundary(setup: &mut crate::setup::Setup, region: &str, name: &str, wall: Option<FilmWall>) -> Result<NodePath, String> {
    let r = setup.regions.iter().find(|r| r.name == region).ok_or_else(|| format!("no region {region}"))?;
    let b = r.boundaries.iter().find(|b| b.name == name).ok_or_else(|| format!("region {region} has no boundary {name}"))?;
    if wall.is_some() && !matches!(b.kind, crate::setup::BoundaryKind::Wall { slip: false }) {
        return Err(format!("boundary {name} is not a no-slip wall: a liquid film is solved on walls only"));
    }
    let physics = r.physics.clone();
    let c = setup.physics.0.iter_mut().find(|c| c.name == physics).ok_or_else(|| format!("no physics {physics}"))?;
    let mut next = c.film.clone().unwrap_or_default();
    match wall {
        Some(mut w) => {
            w.boundary = name.into();
            match next.walls.iter_mut().find(|x| x.boundary == name) {
                Some(x) => *x = w,
                None => next.walls.push(w),
            }
        }
        None if c.film.is_none() => return Ok(NodePath::new(&["regions", region, name])),
        None => next.walls.retain(|w| w.boundary != name),
    }
    if let Some(p) = next.problem() {
        return Err(p);
    }
    c.film = Some(next);
    c.provenance.touch();
    Ok(NodePath::new(&["regions", region, name]))
}

/// The film walls of the physics of region `region` (empty without a film).
pub fn walls_of<'a>(setup: &'a crate::setup::Setup, region: &crate::setup::Region) -> Vec<&'a FilmWall> {
    setup.physics.by_name(&region.physics).and_then(|c| c.film.as_ref()).map(|f| f.walls.iter().collect()).unwrap_or_default()
}

/// What a boundary does with particles when the case does not say, for a wall the film is
/// solved on: the droplets join the film. None for other boundaries (their usual default,
/// [`crate::particles::ParticleBc::default_for`]).
pub fn particle_default(setup: &crate::setup::Setup, region: &crate::setup::Region, boundary: &str) -> Option<crate::particles::ParticleBc> {
    walls_of(setup, region).iter().any(|w| w.boundary == boundary).then_some(crate::particles::ParticleBc::Film)
}

// ------------------------------------------------------------------ checks

/// Problems with the liquid films of `setup`: settings out of range, walls that are not walls,
/// feeds beside no film, films in a free-surface physics, droplets sent to a film that is not
/// there.
pub fn issues(setup: &crate::setup::Setup) -> Vec<Issue> {
    use crate::setup::BoundaryKind;
    let mut v = vec![];
    for c in setup.physics.iter() {
        let Some(f) = c.film.as_ref() else { continue };
        let node = NodePath::new(&["physics", &c.name, "film"]);
        if let Some(p) = f.problem() {
            v.push(Issue::error(node.clone(), p).rule("film.settings").fix(
                "Use a water film",
                "film.set",
                json!({"physics": c.name, "film": LiquidFilm { walls: f.walls.clone(), ..LiquidFilm::default() }}),
            ));
        }
        if c.free_surface() {
            v.push(
                Issue::error(node.clone(), "liquid films are solved with single-phase flow (the pressure-based solver), not in a free-surface physics")
                    .rule("film.free_surface")
                    .fix("Switch the film off", "film.set", json!({"physics": c.name, "film": null})),
            );
        }
        if f.walls.is_empty() {
            v.push(Issue::warning(node.clone(), "the liquid film is on, but on no wall: tick Liquid film on the walls it runs on (boundary.film)").rule("film.walls"));
        }
        if c.gravity.is_none() {
            v.push(
                Issue::info(
                    node.clone(),
                    "the physics has no gravity: the film moves only by the gas's shear and the droplets' momentum; switch gravity on for a film that runs down the walls",
                )
                .rule("film.no_gravity"),
            );
        }
        v.extend(crate::film_heat::issues(setup, c, &node));
        let regions: Vec<&crate::setup::Region> = setup.regions.iter().filter(|r| r.physics == c.name).collect();
        for w in &f.walls {
            let found = regions.iter().find_map(|r| r.boundaries.iter().find(|b| b.name == w.boundary).map(|b| (r, b)));
            let what = match found {
                None => Some("there is no such boundary".to_string()),
                Some((_, b)) if !matches!(b.kind, BoundaryKind::Wall { slip: false }) => Some("it is not a no-slip wall".to_string()),
                _ => None,
            };
            if let Some(what) = what {
                let mut i = Issue::warning(node.clone(), format!("the film is set on {}, but {what}: no film there", w.boundary)).rule("film.wall");
                if let Some((r, _)) = found {
                    i = i.fix("Take the film off it", "boundary.film", json!({"region": r.name, "name": w.boundary, "film": null}));
                }
                v.push(i);
            }
        }
        for feed in &f.feeds {
            let exists = regions.iter().any(|r| r.boundaries.iter().any(|b| b.name == feed.boundary));
            if !exists {
                v.push(Issue::warning(node.clone(), format!("liquid is fed in at {}, but there is no such boundary: the feed does nothing", feed.boundary)).rule("film.feed"));
            } else if f.wall(&feed.boundary).is_some() {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!(
                            "liquid is fed in at {}, which is a film wall itself: feeds come in over the film's edges with another boundary (an inlet beside the wall)",
                            feed.boundary
                        ),
                    )
                    .rule("film.feed"),
                );
            }
        }
    }
    // droplets sent to a film that is not solved on the wall
    for r in setup.regions.iter() {
        let walls = walls_of(setup, r);
        for b in r.boundaries.iter() {
            if b.particles == Some(crate::particles::ParticleBc::Film) && !walls.iter().any(|w| w.boundary == b.name) {
                let mut i = Issue::warning(
                    NodePath::new(&["regions", &r.name, &b.name]),
                    format!("droplets that reach {} join a liquid film, but no film is solved on it: they are counted, and their liquid is lost", b.name),
                )
                .rule("film.particles");
                if matches!(b.kind, BoundaryKind::Wall { slip: false }) {
                    i = i.fix("Solve the film on this wall", "boundary.film", json!({"region": r.name, "name": b.name, "film": {}}));
                }
                v.push(i);
            }
        }
    }
    v
}

// ------------------------------------------------------------------ results

/// The film on one wall.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmWallResult {
    pub boundary: String,
    /// The wall's area, m².
    pub area: f64,
    /// Its wet area (film at least [`WET_THICKNESS`]), m².
    pub wetted: f64,
    /// Liquid on it, kg.
    pub mass: f64,
    /// Mean thickness over the wet area, and the largest, m.
    pub mean_thickness: f64,
    pub max_thickness: f64,
}

/// What a run's liquid films hold and where their liquid came from and went.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmResults {
    /// Physical time (s), or the steady iteration.
    pub time: f64,
    /// A steady run: the flows are rates (kg/s) of the settled film.
    pub steady: bool,
    pub walls: Vec<FilmWallResult>,
    /// Liquid in the films at the start, kg.
    pub initial: f64,
    /// Liquid the droplets brought, kg since the start (steady: kg/s).
    pub deposited: f64,
    /// Liquid fed in at the film's edges, kg (steady: kg/s).
    pub fed: f64,
    /// Liquid that left at the film's open edges, per boundary beyond them, kg (steady: kg/s).
    pub left: Vec<(String, f64)>,
    /// Steady: whether the film settled, in how many film steps.
    #[serde(default)]
    pub settled: bool,
    #[serde(default)]
    pub steps: u64,
    /// The films' heat, vapour and ice, with their heat on ([`crate::film_heat`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat: Option<crate::film_heat::FilmHeatResults>,
}

impl FilmResults {
    /// Liquid in the films now, kg.
    pub fn mass(&self) -> f64 {
        self.walls.iter().map(|w| w.mass).sum()
    }

    /// The liquid that left at the edges, all boundaries together.
    pub fn left_total(&self) -> f64 {
        self.left.iter().map(|l| l.1).sum()
    }

    /// One line per wall and one for the budget, for the run's notes.
    pub fn lines(&self) -> Vec<String> {
        let mut v: Vec<String> = self
            .walls
            .iter()
            .map(|w| {
                format!(
                    "liquid film on {}: {} kg, {:.0} % of {} m² wet, mean thickness {} µm, largest {} µm",
                    w.boundary,
                    sig(w.mass),
                    100.0 * w.wetted / w.area.max(1e-300),
                    sig(w.area),
                    sig(w.mean_thickness * 1e6),
                    sig(w.max_thickness * 1e6)
                )
            })
            .collect();
        let unit = if self.steady { "kg/s" } else { "kg" };
        let mut s = format!("liquid films: {} kg now", sig(self.mass()));
        if !self.steady && self.initial > 0.0 {
            s.push_str(&format!(" ({} kg at the start)", sig(self.initial)));
        }
        s.push_str(&format!("; deposited by droplets {} {unit}, fed at edges {} {unit}", sig(self.deposited), sig(self.fed)));
        let left: Vec<String> = self.left.iter().filter(|l| l.1 > 0.0).map(|(b, m)| format!("{b} {} {unit}", sig(*m))).collect();
        if left.is_empty() {
            s.push_str("; none left at the edges");
        } else {
            s.push_str(&format!("; left at the edges: {}", left.join(", ")));
        }
        if self.steady {
            s.push_str(&if self.settled {
                format!("; settled in {} film steps", self.steps)
            } else {
                format!("; not settled after {} film steps (run in time for a film that changes)", self.steps)
            });
        }
        v.push(s);
        if let Some(h) = &self.heat {
            v.extend(h.lines());
        }
        v
    }
}

/// A number with three significant digits.
fn sig(x: f64) -> String {
    let a = x.abs();
    if a == 0.0 || !a.is_finite() {
        return format!("{x}");
    }
    if !(1e-3..1e6).contains(&a) {
        return format!("{x:.2e}");
    }
    let digits = (2 - a.log10().floor() as i32).max(0) as usize;
    format!("{x:.digits$}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::particles::ParticleBc;

    #[test]
    fn old_files_read_and_defaults() {
        let f: LiquidFilm = serde_json::from_str("{}").unwrap();
        assert_eq!(f, LiquidFilm::default());
        assert_eq!(f.density, WATER_DENSITY);
        assert_eq!(f.courant_value(), 0.5);
        assert!(f.problem().is_none());
        let bad = LiquidFilm { density: 0.0, ..f.clone() };
        assert!(bad.problem().unwrap().contains("density"));
        let w: FilmWall = serde_json::from_str("{}").unwrap();
        assert_eq!(w.initial_thickness, 0.0);
        // the film's particle condition reads and writes as {"type": "film"}
        let bc: ParticleBc = serde_json::from_value(json!({"type": "film"})).unwrap();
        assert_eq!(bc, ParticleBc::Film);
        assert_eq!(serde_json::to_value(bc).unwrap(), json!({"type": "film"}));
    }

    #[test]
    fn bai_gosman_regimes() {
        // water droplet of 100 µm: La = 998 × 0.0728 × 1e-4 / 1e-6 ≈ 7270
        let la = laplace(998.0, 0.0728, 1e-4, 1e-3);
        assert!((la - 7265.4).abs() < 1.0, "{la}");
        let wet = splash_weber(la, true);
        // 1320 La^-0.183 ≈ 258
        assert!((wet - 1320.0 * la.powf(-0.183)).abs() < 1e-9 && wet > 200.0 && wet < 300.0, "{wet}");
        assert_eq!(regime(1.0, la, true), Regime::Stick);
        assert_eq!(regime(10.0, la, true), Regime::Rebound);
        assert_eq!(regime(100.0, la, true), Regime::Spread);
        assert_eq!(regime(wet * 1.01, la, true), Regime::Splash);
        assert_eq!(regime(100.0, la, false), Regime::Adhesion);
        assert_eq!(regime(splash_weber(la, false) * 1.01, la, false), Regime::Splash);
        // the dry wall splashes later than the wet one
        assert!(splash_weber(la, false) > wet);
        assert!((weber(998.0, 2.0, 1e-4, 0.0728) - 998.0 * 4.0 * 1e-4 / 0.0728).abs() < 1e-12);
    }

    #[test]
    fn walls_tick_on_and_off() {
        let air = crate::setup::material("Air").unwrap();
        let mut s = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let region = s.regions.iter().next().unwrap().name.clone();
        let wall = s.regions.iter().next().unwrap().boundaries.iter().find(|b| matches!(b.kind, crate::setup::BoundaryKind::Wall { slip: false })).map(|b| b.name.clone());
        let wall = wall.expect("the wind tunnel has a no-slip wall (the part's surface)");
        // a slip wall takes no film
        assert!(set_boundary(&mut s, &region, "Tunnel sides", Some(FilmWall::default())).is_err());
        set_boundary(&mut s, &region, &wall, Some(FilmWall { boundary: String::new(), initial_thickness: 1e-5, ..FilmWall::default() })).unwrap();
        let f = s.physics.iter().next().unwrap().film.clone().expect("a water film");
        assert_eq!(f.walls.len(), 1);
        assert_eq!(f.walls[0].boundary, wall);
        assert_eq!(f.walls[0].initial_thickness, 1e-5);
        let r = s.regions.iter().next().unwrap().clone();
        assert_eq!(particle_default(&s, &r, &wall), Some(ParticleBc::Film));
        set_boundary(&mut s, &region, &wall, None).unwrap();
        assert!(s.physics.iter().next().unwrap().film.as_ref().unwrap().walls.is_empty());
        assert!(issues(&s).iter().any(|i| i.rule == "film.walls"));
        let p = s.physics.iter().next().unwrap().name.clone();
        set(&mut s, &p, None).unwrap();
        assert!(s.physics.iter().next().unwrap().film.is_none());
    }

    #[test]
    fn results_lines_close_the_budget() {
        let r = FilmResults {
            walls: vec![FilmWallResult { boundary: "Plate".into(), area: 2.0, wetted: 1.0, mass: 0.5, mean_thickness: 2.5e-4, max_thickness: 4e-4 }],
            deposited: 0.4,
            fed: 0.2,
            initial: 0.0,
            left: vec![("Outlet".into(), 0.1)],
            ..Default::default()
        };
        assert!((r.initial + r.deposited + r.fed - r.left_total() - r.mass()).abs() < 1e-12);
        let l = r.lines();
        assert!(l[0].contains("Plate") && l[0].contains("50 %"), "{l:?}");
        assert!(l[1].contains("Outlet 0.100 kg"), "{l:?}");
    }
}
