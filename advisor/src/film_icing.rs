// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the heat, evaporation and icing of liquid films (`bp.film.icing_no_water`,
//! `bp.film.ice_thickness`): icing with no water reaching the film, and, from the latest run,
//! ice that has grown thick against the cells next to its wall. Called from the film's rules
//! ([`crate::film`]) once the solver carries the film; the catalog entries are in `rules.rs`.
//!
//! The estimates:
//!
//! * Ice is the water that reaches a surface and freezes there: the Messinger (1953) balance
//!   decides what share of the water arriving freezes, never more than arrives (Messinger 1953,
//!   J. Aeronaut. Sci. 20, 29–42). A film that gets no droplets, no liquid at its edges and has
//!   none at the start grows no ice, whatever the cold.
//! * The ice does not change the mesh: it is a layer of the wall's boundary, like the film, and
//!   the gas's cells next to the wall do not give way to it. Icing codes grow the ice in time
//!   steps and work out the flow around the iced shape after each one (Wright 2008, User's
//!   Manual for LEWICE Version 3.2, NASA/CR-2008-214255). Where the ice fills more than about a
//!   tenth of the cells next to the wall (FluidCraft's margin, as for the film,
//!   [`crate::film::CELL_SHARE`]) the gas flows through ice it does not know about.

use crate::film::{FilmFacts, CELL_SHARE};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.1e}")
    } else if x.abs() >= 10.0 {
        format!("{x:.0}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every finding on the film's icing (`node`: the film's tree node).
pub(crate) fn rules(x: &FilmFacts, node: &NodePath, v: &mut Vec<Issue>) {
    no_water(x, node, v);
    thick_ice(x, v);
}

/// Icing on, but nothing for the film to freeze.
fn no_water(x: &FilmFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if x.film.icing.is_none() || !x.dry {
        return;
    }
    v.push(
        Issue::warning(
            node.clone(),
            "icing is on, but no water reaches the liquid film: no droplets reach its walls, no liquid is fed in at its edges and its walls start dry, so no ice forms however cold the air (ice is the water that arrives and freezes, Messinger 1953)",
        )
        .rule("bp.film.icing_no_water")
        .hint("bring the water in: an injector of liquid droplets (the cloud or the spray) whose droplets join the film on its walls, liquid fed into the film at an edge, or a film on the walls at the start"),
    );
}

/// Ice thick against the cells next to its wall.
fn thick_ice(x: &FilmFacts, v: &mut Vec<Issue>) {
    if x.film.icing.is_none() {
        return;
    }
    for w in &x.run {
        let Some((ice, cell)) = w.thickest_ice_in_cell.filter(|(b, c)| *c > 0.0 && *b > CELL_SHARE * c) else {
            continue;
        };
        v.push(
            Issue::warning(
                NodePath::new(&["regions", &w.region, &w.boundary]),
                format!(
                    "the ice on \"{}\" is {} thick where the cells next to the wall are {} high ({} %): the ice does not change the mesh, so the gas flows through it as if it were not there (keep it below about {} % of those cells)",
                    w.boundary,
                    written(ice * 1e3, "mm", short),
                    written(cell * 1e3, "mm", short),
                    short(100.0 * ice / cell),
                    short(100.0 * CELL_SHARE)
                ),
            )
            .rule("bp.film.ice_thickness")
            .hint("grow thick ice in steps, as icing codes do: run a shorter icing time, put the iced shape into the geometry (or make the wall's first cells taller), mesh and run on with the ice there at the start"),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::film::FilmWallRun;
    use crate::{Facts, Physics, SolverKind};
    use fluidcraft_case::film::LiquidFilm;
    use fluidcraft_case::film_heat::FilmIcing;
    use fluidcraft_case::setup::{Time, Turbulence};

    /// A water film on a plate with icing on, its facts changed by `change`.
    fn facts(change: impl FnOnce(&mut FilmFacts)) -> Facts {
        let mut film = LiquidFilm::water_on(&["Plate"]);
        film.icing = Some(FilmIcing::default());
        let mut x = FilmFacts { physics: "Air".into(), film, ignored_by: None, heated: vec![], particles: None, droplets: vec![], run: vec![], dry: false };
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

    fn ids(f: &Facts) -> Vec<String> {
        crate::advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.film.")).collect()
    }

    fn iced(ice: f64, cell: f64) -> FilmWallRun {
        FilmWallRun {
            region: "Box".into(),
            boundary: "Plate".into(),
            max_thickness: 1e-5,
            thickest_in_cell: Some((1e-5, cell)),
            reynolds: 1.0,
            max_ice: ice,
            thickest_ice_in_cell: Some((ice, cell)),
        }
    }

    #[test]
    fn every_icing_rule_is_in_the_catalog() {
        let f = facts(|x| {
            x.dry = true;
            x.run = vec![iced(1e-3, 2e-3)];
        });
        let seen = ids(&f);
        for id in ["bp.film.icing_no_water", "bp.film.ice_thickness"] {
            assert!(seen.iter().any(|s| s == id), "{id} not raised: {seen:?}");
        }
        for id in &seen {
            assert!(crate::rule(id).is_some(), "{id} is not in the catalog");
        }
    }

    #[test]
    fn icing_without_water_grows_no_ice() {
        // water arrives: nothing to say
        assert!(ids(&facts(|_| {})).is_empty());
        let f = facts(|x| x.dry = true);
        let v: Vec<Issue> = crate::advise(&f).into_iter().filter(|i| i.rule == "bp.film.icing_no_water").collect();
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].node, NodePath::new(&["physics", "Air", "film"]));
        assert!(v[0].message.contains("no ice forms"), "{}", v[0].message);
        // a dry film without icing is the film's own business
        assert!(ids(&facts(|x| {
            x.dry = true;
            x.film.icing = None;
        }))
        .is_empty());
        // and a solver without the film says only that
        let mut lbm = facts(|x| x.dry = true);
        lbm.solver = SolverKind::Lbm;
        assert_eq!(ids(&lbm), vec!["bp.film.solver".to_string()]);
    }

    #[test]
    fn thick_ice_asks_for_the_iced_shape() {
        // 0.1 mm of ice in cells of 2 mm: 5 %, fine
        assert!(ids(&facts(|x| x.run = vec![iced(1e-4, 2e-3)])).is_empty());
        // 1 mm in cells of 2 mm: half the cell
        let f = facts(|x| x.run = vec![iced(1e-3, 2e-3)]);
        let v: Vec<Issue> = crate::advise(&f).into_iter().filter(|i| i.rule == "bp.film.ice_thickness").collect();
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].node, NodePath::new(&["regions", "Box", "Plate"]));
        assert!(v[0].message.contains("50 %"), "{}", v[0].message);
        // without icing the run's ice is not looked at
        assert!(ids(&facts(|x| {
            x.film.icing = None;
            x.run = vec![iced(1e-3, 2e-3)];
        }))
        .is_empty());
    }
}
