// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the fires of a physics: each fire's peak, whether it grows,
//! its characteristic diameter D* in the physics' surroundings and the cell size the mesh plan
//! gives at it; heat, density, gravity, radiation and the time of the physics; the region's
//! openings.

use fluidcraft::case::{Case, MeshKind, PolySource};
use fluidcraft_advisor::{FireFacts, OneFire};
use fluidcraft_case::fire::{characteristic_diameter, FireShape, ROOM_TEMPERATURE};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Phases, Region, Time};

/// The fires of physics `p` (None without fires), in region `region` of `case`; `part` is the
/// part's size (m), for the automated mesh's automatic base size.
pub(super) fn fire_facts(case: &Case, p: Option<&Continuum>, region: Option<&Region>, part: Option<[f64; 3]>) -> Option<FireFacts> {
    let p = p.filter(|p| !p.fires.is_empty())?;
    let mat = match &p.phases {
        Phases::Single { material } => case.setup.material(material),
        Phases::FreeSurface { liquid, .. } => case.setup.material(liquid),
    };
    let g = p.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt());
    // the surroundings: the fluid at the starting temperature (air at 20 °C without them)
    let t = p.energy.as_ref().map_or(ROOM_TEMPERATURE, |e| e.initial_temperature);
    let rho = mat.as_ref().map(|m| m.density).filter(|r| *r > 0.0).unwrap_or(1.204);
    let cp = mat.as_ref().and_then(|m| m.thermal).map(|th| th.specific_heat).filter(|c| *c > 0.0).unwrap_or(1005.0);
    // the cell size an automated mesh makes at a point: its base size, or its finest
    // refinement zone there
    let cell_at = |x: Option<[f64; 3]>| match case.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, controls, .. } }) => {
            let base = if *base_size > 0.0 { *base_size } else { controls.level.base_size(part.map(|s| s[0].max(s[1]).max(s[2]))?) };
            match x {
                Some(x) => Some(zones.iter().filter(|z| z.shape.contains(x)).map(|z| z.cell_size(base)).fold(base, f64::min)),
                // a burner: the base size, when no zone refines anything
                None => zones.is_empty().then_some(base),
            }
        }
        _ => None,
    };
    let fires = p
        .fires
        .iter()
        .map(|f| {
            let peak = f.hrr.peak();
            let centre = match &f.shape {
                FireShape::Burner { .. } => None,
                s => s.zone().map(|z| {
                    let (lo, hi) = z.bounds();
                    std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]))
                }),
            };
            OneFire {
                name: f.name.clone(),
                peak,
                grows: f.hrr.changes(),
                d_star: characteristic_diameter(peak, rho, cp, t, g.filter(|g| *g > 0.0).unwrap_or(9.81)),
                cell: cell_at(centre),
            }
        })
        .collect();
    let openings = region
        .map(|r| {
            r.boundaries
                .iter()
                .filter_map(|b| match b.kind {
                    BoundaryKind::Outlet { pressure } => Some((b.name.clone(), pressure)),
                    _ => None,
                })
                .collect()
        })
        .unwrap_or_default();
    Some(FireFacts {
        physics: p.name.clone(),
        fires,
        energy: p.energy.is_some(),
        density: p.density.clone(),
        g,
        radiation: p.energy.as_ref().and_then(|e| e.radiation.as_ref()).map(|r| r.model.id().to_string()),
        transient: p.time == Time::Transient,
        openings,
    })
}
