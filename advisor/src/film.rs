// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on liquid films on walls (`bp.film.*`): a solver that does not carry the film, film
//! walls held above the liquid's boiling point, droplets fast enough to splash or rebound while
//! the impingement regimes are off, and, from the latest run, a film too thick for the cells
//! next to its wall or too fast to stay a smooth laminar film. The catalog entries are in
//! `rules.rs`.
//!
//! The estimates:
//!
//! * The film is thin: lubrication theory holds while its thickness is small against the
//!   lengths it changes over (Oron, Davis & Bankoff 1997, Rev. Mod. Phys. 69, 931–980). It is
//!   solved on the wall, as a layer of the wall's boundary (the Eulerian wall film of the ANSYS
//!   Fluent Theory Guide): the gas's cells next to the wall do not give way to it. Where it
//!   fills more than about a tenth of those cells (FluidCraft's margin) the gas flows through
//!   liquid it does not know about.
//! * A falling film is smooth and laminar up to a film Reynolds number Re = 4Γ/μ of about 30
//!   (Γ the liquid per width and time), wavy and laminar up to about 1800, and turbulent above
//!   (Incropera, DeWitt, Bergman & Lavine 2007, "Fundamentals of Heat and Mass Transfer", 6th
//!   ed., §10.7–10.8). The model's semi-parabolic profile is the smooth laminar film's.
//! * Droplets that hit a wetted wall stick, rebound, spread or splash by their Weber number
//!   across the wall, We = ρ_l v_n² d / σ, and their Laplace number (Bai & Gosman 1995, SAE
//!   950283; [`fluidcraft_case::film::regime`]). Without the regimes every droplet joins the
//!   film whole. The speed a droplet is injected with is an upper estimate of its speed at
//!   the wall.
//! * On a wall above the liquid's boiling point liquid boils off it, and droplets bounce off a
//!   cushion of vapour above the Leidenfrost point (Bai, Rusche & Gosman 2002, Atomization and
//!   Sprays 12, 1–27; the boiling curve: Incropera et al. 2007, §10.3). FluidCraft's film takes
//!   heat from its wall and evaporates only with its heat and evaporation on, and then by the
//!   analogy of heat and mass transfer, which has no boiling.
//!
//! The advice on the film's icing is in [`crate::film_icing`].

use crate::{Facts, SolverKind};
use fluidcraft_case::film::{regime, Impingement, LiquidFilm, Regime};
use fluidcraft_case::particles::ParticleModel;
use fluidcraft_case::setup::{Time, Turbulence};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The liquid film of a physics, and what judging it takes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmFacts {
    /// Physics name (tree node `physics/<name>/film`).
    pub physics: String,
    /// The film's settings.
    pub film: LiquidFilm,
    /// The solver of the case when it does not carry the film ("the density-based solver");
    /// None when the film runs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ignored_by: Option<String>,
    /// The film walls held at a temperature, when the energy equation is on.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub heated: Vec<HeatedFilmWall>,
    /// The particle model, when droplets reach the film walls (for the fix that switches the
    /// impingement regimes on).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub particles: Option<ParticleModel>,
    /// The injectors whose droplets may reach the film walls.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub droplets: Vec<FilmDroplets>,
    /// What the latest run of this setup gave on each film wall.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub run: Vec<FilmWallRun>,
    /// No liquid reaches the film: no droplets reach its walls, none is fed in at its edges and
    /// its walls start dry.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub dry: bool,
}

/// A film wall held at a temperature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct HeatedFilmWall {
    /// Region and boundary (tree node `regions/<region>/<boundary>`).
    pub region: String,
    pub boundary: String,
    /// Its temperature, K.
    pub temperature: f64,
}

/// The largest droplets of one injector, as they would hit a film wall head on at the speed
/// they are injected with.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmDroplets {
    pub injector: String,
    /// Their speed as injected, m/s.
    pub speed: f64,
    /// Their diameter, m.
    pub diameter: f64,
    /// Their Weber number ρ_l v² d / σ at that speed.
    pub weber: f64,
    /// Their Laplace number ρ_l σ d / μ_l².
    pub laplace: f64,
}

/// What the latest run gave on one film wall.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmWallRun {
    /// Region and boundary (tree node `regions/<region>/<boundary>`).
    pub region: String,
    pub boundary: String,
    /// The film's largest thickness, m.
    pub max_thickness: f64,
    /// Where the film is thickest against the cells next to the wall: its thickness there and
    /// the height of the cell (twice the wall distance of its centre), m. None when the cells
    /// are not known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickest_in_cell: Option<(f64, f64)>,
    /// The film's largest Reynolds number 4Γ/μ = 4 ρ |Ū| h / μ.
    pub reynolds: f64,
    /// With icing: the ice's largest thickness, m.
    #[serde(default)]
    pub max_ice: f64,
    /// With icing: where the ice is thickest against the cells next to the wall, its thickness
    /// there and the height of the cell, m.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickest_ice_in_cell: Option<(f64, f64)>,
}

/// The film should fill at most this share of the cells next to its wall (FluidCraft's margin
/// for "much thinner than the cell").
pub const CELL_SHARE: f64 = 0.1;

/// Film Reynolds number 4Γ/μ above which a falling film is wavy (Incropera et al. 2007, §10.7–10.8).
pub const WAVY_REYNOLDS: f64 = 30.0;

/// Film Reynolds number 4Γ/μ above which a falling film is turbulent (Incropera et al. 2007,
/// §10.7–10.8).
pub const TURBULENT_REYNOLDS: f64 = 1800.0;

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.1e}")
    } else if x.abs() >= 10.0 {
        format!("{x:.0}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every finding on the liquid film.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.film else { return };
    if x.film.walls.is_empty() {
        // the set-up check film.walls says so
        return;
    }
    let node = NodePath::new(&["physics", &x.physics, "film"]);
    let lbm = (f.solver == SolverKind::Lbm).then(|| "the lattice Boltzmann solver".to_string());
    if let Some(who) = x.ignored_by.clone().or(lbm) {
        let time = if f.physics.as_ref().is_some_and(|p| p.time == Time::Transient) { "transient" } else { "steady" };
        let mut method = json!({"method": "fv_rans", "time": time});
        if f.physics.as_ref().is_some_and(|p| p.turbulence == Turbulence::Laminar) {
            method["turbulence"] = json!("laminar");
        }
        v.push(
            Issue::warning(node, format!("{who} does not carry the liquid film: the run leaves the film out, and droplets sent to it are counted but their liquid is lost"))
                .rule("bp.film.solver")
                .fix("Use the finite-volume method", "solver.set", json!({ "method": method })),
        );
        return;
    }
    hot_walls(x, v);
    splashing(x, &node, v);
    thickness(x, v);
    waves(x, v);
    crate::film_icing::rules(x, &node, v);
}

/// Film walls held above the liquid's boiling point.
fn hot_walls(x: &FilmFacts, v: &mut Vec<Issue>) {
    let l = &x.film.liquid;
    if l.boiling_point.is_nan() || l.boiling_point <= 0.0 {
        return;
    }
    let evaporating = x.film.evaporation.is_some();
    for w in x.heated.iter().filter(|w| w.temperature > l.boiling_point) {
        let what = if evaporating {
            "The film evaporates there by the analogy of heat and mass transfer, which holds below the boiling point: boiling is not modelled, so its heat and vapour on this wall are off"
        } else {
            "The film's evaporation is off, so here it stays on the wall as liquid"
        };
        let issue = Issue::warning(
            NodePath::new(&["regions", &w.region, &w.boundary]),
            format!(
                "film wall \"{}\" is held at {}, above the boiling point of the film's {} ({} at 1 atm): liquid on it would boil, and droplets bounce off it on a cushion of vapour beyond the Leidenfrost point. {what}",
                w.boundary,
                written(w.temperature, "K", short),
                l.name.to_lowercase(),
                written(l.boiling_point, "K", short)
            ),
        )
        .rule("bp.film.hot_wall")
        .hint("trust the film only on walls below the boiling point; on a wall far above it (beyond the Leidenfrost point) droplets rebound rather than wet it: give the wall the Rebound particle condition and take the film off it");
        v.push(if evaporating { issue } else { issue.fix("Let the film evaporate", "film.evaporation", json!({"physics": x.physics, "evaporation": {}})) });
    }
}

/// Droplets fast enough to splash or rebound while every droplet joins the film whole.
fn splashing(x: &FilmFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(model) = x.particles.as_ref().filter(|m| m.impingement.is_none()) else {
        return;
    };
    // the worst injector: splashing before rebounding, then the largest Weber number
    let worst = x
        .droplets
        .iter()
        .map(|d| (d, regime(d.weber, d.laplace, true)))
        .filter(|(_, r)| matches!(r, Regime::Splash | Regime::Rebound))
        .max_by(|a, b| (a.1 == Regime::Splash).cmp(&(b.1 == Regime::Splash)).then(a.0.weber.total_cmp(&b.0.weber)));
    let Some((d, r)) = worst else { return };
    let what = if r == Regime::Splash { "part of their liquid would splash off as smaller droplets" } else { "they would bounce off" };
    let text = format!(
        "the droplets of \"{}\" ({} µm, injected at {}) would hit a wetted film wall head on with a Weber number of {}: {what} (Bai and Gosman 1995). The impingement regimes are off, so every droplet joins the film whole",
        d.injector,
        short(d.diameter * 1e6),
        written(d.speed, "m/s", short),
        short(d.weber)
    );
    let issue = if r == Regime::Splash { Issue::warning(node.clone(), text) } else { Issue::info(node.clone(), text) };
    let mut m = model.clone();
    m.impingement = Some(Impingement::default());
    v.push(issue.rule("bp.film.splash").fix("Switch the impingement regimes on (Bai-Gosman)", "particles.set", json!({"physics": x.physics, "particles": m})));
}

/// A film that fills a good share of the cells next to its wall.
fn thickness(x: &FilmFacts, v: &mut Vec<Issue>) {
    for w in &x.run {
        let Some((h, cell)) = w.thickest_in_cell.filter(|(h, c)| *c > 0.0 && *h > CELL_SHARE * c) else {
            continue;
        };
        v.push(
            Issue::warning(
                NodePath::new(&["regions", &w.region, &w.boundary]),
                format!(
                    "the film on \"{}\" is {} thick where the cells next to the wall are {} high ({} %): the film is solved as a layer of the wall, and the gas flows through the liquid's share of the cell as if it were not there (keep the film below about {} % of those cells)",
                    w.boundary,
                    written(h * 1e3, "mm", short),
                    written(cell * 1e3, "mm", short),
                    short(100.0 * h / cell),
                    short(100.0 * CELL_SHARE)
                ),
            )
            .rule("bp.film.thickness")
            .hint("make the cells next to the film walls taller (fewer or thicker prism layers), or, for a film this thick, resolve the liquid in the cells with a free surface (VOF)"),
        );
    }
}

/// A film too fast to stay smooth and laminar.
fn waves(x: &FilmFacts, v: &mut Vec<Issue>) {
    let Some(w) = x.run.iter().filter(|w| w.reynolds.is_finite()).max_by(|a, b| a.reynolds.total_cmp(&b.reynolds)) else {
        return;
    };
    let node = NodePath::new(&["regions", &w.region, &w.boundary]);
    if w.reynolds > TURBULENT_REYNOLDS {
        v.push(
            Issue::warning(
                node,
                format!(
                    "the film on \"{}\" reaches a film Reynolds number 4Γ/μ of {}, above about {}: it is turbulent, and the laminar (semi-parabolic) profile the model gives it no longer holds; its thickness and speed are off",
                    w.boundary,
                    short(w.reynolds),
                    short(TURBULENT_REYNOLDS)
                ),
            )
            .rule("bp.film.waves"),
        );
    } else if w.reynolds > WAVY_REYNOLDS {
        v.push(
            Issue::info(
                node,
                format!(
                    "the film on \"{}\" reaches a film Reynolds number 4Γ/μ of {}: from about {} waves run on its surface. The model gives the smooth laminar film; waves change its mean thickness and the heat and mass it exchanges somewhat",
                    w.boundary,
                    short(w.reynolds),
                    short(WAVY_REYNOLDS)
                ),
            )
            .rule("bp.film.waves"),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Physics;
    use fluidcraft_case::film::{laplace, weber};
    use fluidcraft_case::Severity;

    fn facts(change: impl FnOnce(&mut FilmFacts)) -> Facts {
        let mut x = FilmFacts {
            physics: "Air".into(),
            film: LiquidFilm::water_on(&["Plate"]),
            ignored_by: None,
            heated: vec![],
            particles: None,
            droplets: vec![],
            run: vec![],
            dry: false,
        };
        change(&mut x);
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Air".into(),
                time: Time::Transient,
                turbulence: Turbulence::KOmegaSst,
                wall_treatment: fluidcraft_case::setup::WallTreatment::AllYPlus,
                free_surface: false,
                moving_body: false,
            }),
            film: Some(x),
            ..Default::default()
        }
    }

    fn found(f: &Facts) -> Vec<Issue> {
        let mut v = vec![];
        rules(f, &mut v);
        v
    }

    fn ids(f: &Facts) -> Vec<String> {
        found(f).into_iter().map(|i| i.rule).collect()
    }

    /// 100 µm water droplets at `speed` m/s.
    fn spray(speed: f64) -> FilmDroplets {
        let w = fluidcraft_case::droplets::Liquid::water();
        let (rho, d) = (998.2, 100e-6);
        FilmDroplets { injector: "Nozzle".into(), speed, diameter: d, weber: weber(rho, speed, d, w.surface_tension), laplace: laplace(rho, w.surface_tension, d, w.viscosity) }
    }

    #[test]
    fn every_film_rule_is_in_the_catalog() {
        let hot = HeatedFilmWall { region: "Box".into(), boundary: "Plate".into(), temperature: 500.0 };
        let run = FilmWallRun {
            region: "Box".into(),
            boundary: "Plate".into(),
            max_thickness: 1e-3,
            thickest_in_cell: Some((1e-3, 1e-3)),
            reynolds: 5000.0,
            max_ice: 0.0,
            thickest_ice_in_cell: None,
        };
        let f = facts(|x| {
            x.heated = vec![hot];
            x.particles = Some(ParticleModel::default());
            x.droplets = vec![spray(30.0)];
            x.run = vec![run];
        });
        let mut seen = ids(&f);
        let mut lbm = f.clone();
        lbm.solver = SolverKind::Lbm;
        seen.extend(ids(&lbm));
        for id in ["bp.film.solver", "bp.film.hot_wall", "bp.film.splash", "bp.film.thickness", "bp.film.waves"] {
            assert!(seen.iter().any(|s| s == id), "{id} not raised: {seen:?}");
        }
        for id in &seen {
            assert!(crate::rule(id).is_some(), "{id} is not in the catalog");
        }
        // and the whole advisor runs them
        assert!(crate::advise(&f).iter().any(|i| i.rule == "bp.film.thickness"));
    }

    #[test]
    fn a_quiet_film_raises_nothing() {
        assert!(found(&facts(|_| {})).is_empty());
        // no walls: the set-up check speaks
        assert!(found(&facts(|x| x.film.walls.clear())).is_empty());
    }

    #[test]
    fn solvers_without_the_film() {
        let mut f = facts(|_| {});
        f.solver = SolverKind::Lbm;
        let v = found(&f);
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].rule, "bp.film.solver");
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(fix.command, "solver.set");
        assert_eq!(fix.params["method"]["time"], "transient");
        let f = facts(|x| x.ignored_by = Some("the density-based solver".into()));
        assert!(found(&f)[0].message.starts_with("the density-based solver"));
    }

    #[test]
    fn hot_walls_boil_the_film() {
        let wall = |t: f64| HeatedFilmWall { region: "Box".into(), boundary: "Plate".into(), temperature: t };
        assert!(ids(&facts(|x| x.heated = vec![wall(350.0)])).is_empty());
        let v = found(&facts(|x| x.heated = vec![wall(450.0)]));
        assert_eq!(v[0].rule, "bp.film.hot_wall");
        assert_eq!(v[0].node, NodePath::new(&["regions", "Box", "Plate"]));
        assert!(v[0].message.contains("373"), "{}", v[0].message);
        // the fix lets the film evaporate; evaporating, it is told that boiling is not modelled
        assert_eq!(v[0].fix.as_ref().unwrap().command, "film.evaporation");
        let v = found(&facts(|x| {
            x.heated = vec![wall(450.0)];
            x.film.evaporation = Some(Default::default());
        }));
        assert!(v[0].fix.is_none() && v[0].message.contains("boiling is not modelled"), "{}", v[0].message);
    }

    #[test]
    fn fast_droplets_ask_for_the_regimes() {
        let model = ParticleModel::default();
        // 2 m/s: We 5.5 on a wetted wall, a rebound: a tip
        let v = found(&facts(|x| {
            x.particles = Some(model.clone());
            x.droplets = vec![spray(2.0)];
        }));
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.film.splash", Severity::Info));
        // 30 m/s: We 1200, a splash: a warning, and the fix switches the regimes on
        let v = found(&facts(|x| {
            x.particles = Some(model.clone());
            x.droplets = vec![spray(2.0), spray(30.0)];
        }));
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].severity, Severity::Warning);
        assert!(v[0].message.contains("splash"), "{}", v[0].message);
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(fix.command, "particles.set");
        let m: ParticleModel = serde_json::from_value(fix.params["particles"].clone()).unwrap();
        assert!(m.impingement.is_some());
        // 5 m/s spreads: nothing to say; with the regimes on, nothing either
        assert!(ids(&facts(|x| {
            x.particles = Some(model.clone());
            x.droplets = vec![spray(5.0)];
        }))
        .is_empty());
        assert!(ids(&facts(|x| {
            x.particles = Some(ParticleModel { impingement: Some(Impingement::default()), ..model.clone() });
            x.droplets = vec![spray(30.0)];
        }))
        .is_empty());
    }

    #[test]
    fn the_run_shows_thick_and_fast_films() {
        let run = |h: f64, cell: f64, re: f64| FilmWallRun {
            region: "Box".into(),
            boundary: "Plate".into(),
            max_thickness: h,
            thickest_in_cell: Some((h, cell)),
            reynolds: re,
            max_ice: 0.0,
            thickest_ice_in_cell: None,
        };
        // 0.1 mm in cells of 2 mm, Re 10: fine
        assert!(ids(&facts(|x| x.run = vec![run(1e-4, 2e-3, 10.0)])).is_empty());
        // 0.5 mm in cells of 2 mm: a quarter of the cell
        let v = found(&facts(|x| x.run = vec![run(5e-4, 2e-3, 10.0)]));
        assert_eq!(v[0].rule, "bp.film.thickness");
        assert!(v[0].message.contains("25 %"), "{}", v[0].message);
        // wavy, then turbulent
        let v = found(&facts(|x| x.run = vec![run(1e-4, 2e-3, 300.0)]));
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.film.waves", Severity::Info));
        let v = found(&facts(|x| x.run = vec![run(1e-4, 2e-3, 3000.0)]));
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.film.waves", Severity::Warning));
    }
}
