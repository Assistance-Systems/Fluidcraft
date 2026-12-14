// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the liquid film of a physics: whether the solver carries it, the
//! film walls held at a temperature, the droplets that may reach the film walls, whether any
//! liquid reaches the film at all (for icing) and, from the latest run, the film's thickness
//! and its ice against the cells next to its walls and its Reynolds number.

use crate::session::Session;
use fluidcraft::case::{Case, SolverMethod};
use fluidcraft_advisor::{FilmDroplets, FilmFacts, FilmWallRun, HeatedFilmWall};
use fluidcraft_case::film::{laplace, particle_default, weber};
use fluidcraft_case::particles::{InjectorShape, ParticleBc};
use fluidcraft_case::setup::{Continuum, Region, ThermalBc};
use fluidcraft_post::data::{FieldSet, ZoneMesh};

/// The liquid film of physics `p` of `case` (None without one).
pub(super) fn film_facts(case: &Case, p: &Continuum) -> Option<FilmFacts> {
    let film = p.film.as_ref()?;
    let setup = &case.setup;
    let ignored_by = match case.solver.method {
        SolverMethod::Lbm { .. } => Some("the lattice Boltzmann solver".to_string()),
        SolverMethod::FvDensity { .. } => Some("the density-based solver".to_string()),
        SolverMethod::FvRans { .. } => None,
    };
    let mut heated = vec![];
    // droplets reach the film where a film wall takes them (its own condition, or the film's
    // default)
    let mut takes_droplets = false;
    for r in setup.regions.iter().filter(|r| r.physics == p.name) {
        for b in r.boundaries.iter().filter(|b| film.wall(&b.name).is_some()) {
            if let (Some(ThermalBc::Temperature { value }), true) = (b.thermal, p.energy.is_some()) {
                heated.push(HeatedFilmWall { region: r.name.clone(), boundary: b.name.clone(), temperature: value });
            }
            takes_droplets |= b.particles.or_else(|| particle_default(setup, r, &b.name)) == Some(ParticleBc::Film);
        }
    }
    let particles = p.particles.clone().filter(|_| takes_droplets);
    let droplets = particles
        .as_ref()
        .map(|_| {
            setup
                .injectors
                .iter()
                .filter_map(|i| {
                    let l = i.liquid.as_ref().filter(|l| l.surface_tension > 0.0 && l.viscosity > 0.0)?;
                    let speed = match &i.shape {
                        InjectorShape::Point { velocity, .. } => (velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2]).sqrt(),
                        InjectorShape::Cone { speed, .. } => *speed,
                        InjectorShape::Surface { speed, .. } => speed.unwrap_or(0.0),
                        InjectorShape::Fill { .. } => 0.0,
                    };
                    let d = i.diameter.range().1;
                    (speed > 0.0 && d > 0.0 && i.density > 0.0).then(|| FilmDroplets {
                        injector: i.name.clone(),
                        speed,
                        diameter: d,
                        weber: weber(i.density, speed, d, l.surface_tension),
                        laplace: laplace(i.density, l.surface_tension, d, l.viscosity),
                    })
                })
                .collect()
        })
        .unwrap_or_default();
    // no droplets, no feed and dry walls at the start: nothing for the film to freeze
    let fed = !film.feeds.is_empty() || film.walls.iter().any(|w| w.initial_thickness > 0.0);
    let dry = !fed && (particles.is_none() || setup.injectors.is_empty());
    Some(FilmFacts { physics: p.name.clone(), film: film.clone(), ignored_by, heated, particles, droplets, run: vec![], dry })
}

/// Fill in [`FilmFacts::run`] from the session's latest run, for the film walls of the first
/// region (the one the finite-volume solver runs). Call it only when that run belongs to the
/// setup as it is.
pub(super) fn add_run(s: &Session, f: &mut FilmFacts) {
    let Some(region) = s.case.setup.regions.get(0).filter(|r| r.physics == f.physics) else {
        return;
    };
    let Some(run) = s.run.as_ref() else { return };
    run.progress(|p| {
        if let Some(set) = p.fields.as_ref() {
            f.run = run_facts(set, region, f);
        }
    });
}

/// Per film wall of `region`: the film's largest thickness, where it is thickest against the
/// cells next to the wall (their height taken as twice the wall distance of their centres), and
/// its largest Reynolds number 4 ρ |Ū| h / μ, from the run's fields in the cells next to the
/// walls; with icing, the same for the ice.
fn run_facts(set: &FieldSet, region: &Region, f: &FilmFacts) -> Vec<FilmWallRun> {
    let Some(z) = set.zones.first() else {
        return vec![];
    };
    let (ZoneMesh::Poly(m), Some(h)) = (&z.mesh, z.field("Film thickness")) else {
        return vec![];
    };
    let (u, d, ice) = (z.field("Film velocity"), z.field("Wall distance"), z.field("Ice thickness"));
    let (rho, mu) = (f.film.density, f.film.liquid.viscosity);
    let owner = m.owner();
    let mut v = vec![];
    for w in &f.film.walls {
        let Some(b) = region.boundaries.iter().find(|b| b.name == w.boundary) else {
            continue;
        };
        // a patch carries the boundary's name or one of its surfaces (fv/src/solver.rs)
        let cells = m.patches().iter().filter(|p| p.name == b.name || b.surfaces.contains(&p.name)).flat_map(|p| p.faces()).filter_map(|face| owner.get(face).copied());
        let mut wall = FilmWallRun {
            region: region.name.clone(),
            boundary: b.name.clone(),
            max_thickness: 0.0,
            thickest_in_cell: None,
            reynolds: 0.0,
            max_ice: 0.0,
            thickest_ice_in_cell: None,
        };
        let mut seen = false;
        for c in cells {
            let Some(hc) = h.values.get(c).copied().filter(|x| x.is_finite()) else {
                continue;
            };
            seen = true;
            wall.max_thickness = wall.max_thickness.max(hc);
            let cell = d.and_then(|d| d.values.get(c)).map(|y| 2.0 * y).filter(|y| *y > 0.0);
            if let Some(cell) = cell {
                if wall.thickest_in_cell.is_none_or(|(h0, c0)| hc / cell > h0 / c0) {
                    wall.thickest_in_cell = Some((hc, cell));
                }
            }
            if let Some(b) = ice.and_then(|i| i.values.get(c)).copied().filter(|b| b.is_finite() && *b > 0.0) {
                wall.max_ice = wall.max_ice.max(b);
                if let Some(cell) = cell.filter(|cell| wall.thickest_ice_in_cell.is_none_or(|(b0, c0)| b / cell > b0 / c0)) {
                    wall.thickest_ice_in_cell = Some((b, cell));
                }
            }
            if let (Some(uc), true) = (u.and_then(|u| u.values.get(3 * c..3 * c + 3)), mu > 0.0) {
                let speed = (uc[0] * uc[0] + uc[1] * uc[1] + uc[2] * uc[2]).sqrt();
                if speed.is_finite() {
                    wall.reynolds = wall.reynolds.max(4.0 * rho * speed * hc / mu);
                }
            }
        }
        if seen {
            v.push(wall);
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::droplets::Liquid;
    use fluidcraft_case::particles::{Injector, ParticleModel};
    use fluidcraft_post::{Field, FieldKind, Zone};
    use std::sync::Arc;

    /// A box of air with a hot plate below a spray, the plate a film wall.
    fn case(solver: SolverMethod) -> Case {
        let mut setup: fluidcraft_case::setup::Setup = serde_json::from_value(serde_json::json!({
            "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, 0.0, -9.81], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "energy": {"initial_temperature": 293.15},
                         "film": {"walls": [{"boundary": "Plate"}]}}],
            "regions": [{"name": "Box", "physics": "Air",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [{"name": "Plate", "surfaces": ["bottom"], "type": "wall", "thermal": {"type": "temperature", "value": 450.0}},
                                        {"name": "Open", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
        }))
        .unwrap();
        setup.resolve();
        setup.physics.0[0].particles = Some(ParticleModel::default());
        let shape = InjectorShape::Point { position: [0.0, 0.0, 0.5], velocity: [0.0, 0.0, -5.0] };
        setup.injectors.add(Injector { shape, liquid: Some(Liquid::water()), ..Injector::point("Nozzle", [0.0; 3], 100e-6, 998.2) });
        let mut c = Case { setup, ..Default::default() };
        c.solver.method = solver;
        c
    }

    fn fv() -> SolverMethod {
        SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Transient, turbulence: fluidcraft::case::RansModel::Laminar }
    }

    #[test]
    fn a_film_case_becomes_facts() {
        let c = case(fv());
        let p = c.setup.physics.by_name("Air").unwrap();
        let f = film_facts(&c, p).unwrap();
        assert!(f.ignored_by.is_none());
        assert_eq!(f.heated, vec![HeatedFilmWall { region: "Box".into(), boundary: "Plate".into(), temperature: 450.0 }]);
        // the plate takes the droplets by default: the injector's droplets are judged
        assert!(f.particles.is_some());
        assert_eq!(f.droplets.len(), 1);
        assert!(f.droplets[0].speed > 0.0 && f.droplets[0].weber > 0.0 && f.droplets[0].laplace > 0.0, "{:?}", f.droplets);
        // the lattice Boltzmann tunnel leaves the film out
        let lbm = case(Case::default().solver.method);
        let f = film_facts(&lbm, lbm.setup.physics.by_name("Air").unwrap()).unwrap();
        assert_eq!(f.ignored_by.as_deref(), Some("the lattice Boltzmann solver"));
        // a plate that lets the droplets rebound: no droplets reach the film
        let mut c = case(fv());
        c.setup.regions.0[0].boundaries.0[0].particles = Some(ParticleBc::ELASTIC);
        let f = film_facts(&c, c.setup.physics.by_name("Air").unwrap()).unwrap();
        assert!(f.particles.is_none() && f.droplets.is_empty());
        // then no liquid reaches the film at all, unless it is fed or starts wet
        assert!(f.dry);
        c.setup.physics.0[0].film.as_mut().unwrap().walls[0].initial_thickness = 1e-4;
        assert!(!film_facts(&c, c.setup.physics.by_name("Air").unwrap()).unwrap().dry);
        // droplets that join the film are water arriving
        assert!(!film_facts(&case(fv()), p).unwrap().dry);
    }

    #[test]
    fn the_run_gives_thickness_against_the_cells_and_reynolds_number() {
        let c = case(fv());
        let p = c.setup.physics.by_name("Air").unwrap();
        let f = film_facts(&c, p).unwrap();
        // one hexahedron with its bottom face on the plate
        let mesh = fluidcraft_mesh::block::BlockMesh::new([1, 1, 1], [0.0; 3], [1.0, 1.0, 0.004]).build().unwrap();
        let zone = Zone {
            name: "Box".into(),
            mesh: ZoneMesh::Poly(Arc::new(mesh)),
            transform: Default::default(),
            mask: Arc::new(vec![Default::default(); 1]),
            fields: vec![
                Field::new("Film thickness", "m", FieldKind::Scalar, vec![5e-4]),
                Field::new("Film velocity", "m/s", FieldKind::Vector, vec![0.2, 0.0, 0.0]),
                Field::new("Wall distance", "m", FieldKind::Scalar, vec![0.002]),
                Field::new("Ice thickness", "m", FieldKind::Scalar, vec![1e-3]),
            ],
        };
        let set = FieldSet { zones: vec![zone], ..Default::default() };
        // the plate is the block's bottom patch
        let mut region = c.setup.regions.get(0).unwrap().clone();
        region.boundaries.0[0].surfaces = vec!["zmin".into()];
        let v = run_facts(&set, &region, &f);
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].boundary, "Plate");
        assert!((v[0].max_thickness - 5e-4).abs() < 1e-15);
        let (h, cell) = v[0].thickest_in_cell.unwrap();
        assert!((h - 5e-4).abs() < 1e-15 && (cell - 0.004).abs() < 1e-15);
        // the ice: 1 mm in a cell 4 mm high
        assert_eq!(v[0].max_ice, 1e-3);
        assert_eq!(v[0].thickest_ice_in_cell, Some((1e-3, 0.004)));
        // 4 ρ U h / μ = 4 · 998.2 · 0.2 · 5e-4 / 1e-3
        assert!((v[0].reynolds - 4.0 * 998.2 * 0.2 * 5e-4 / 1e-3).abs() < 1e-9, "{}", v[0].reynolds);
        // the advisor finds the film thick against the cell (12.5 %)
        let facts = fluidcraft_advisor::Facts { solver: fluidcraft_advisor::SolverKind::Fv, film: Some(FilmFacts { run: v, ..f }), ..Default::default() };
        let rules: Vec<String> = fluidcraft_advisor::advise(&facts).into_iter().map(|i| i.rule).collect();
        assert!(rules.iter().any(|r| r == "bp.film.thickness"), "{rules:?}");
        assert!(rules.iter().any(|r| r == "bp.film.hot_wall"), "{rules:?}");
    }
}
