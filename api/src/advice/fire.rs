// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the fires of a physics: each fire's peak, whether it grows,
//! its characteristic diameter D* in the physics' surroundings, the cell size the mesh plan
//! or the lattice gives at it, and its flames against the top of the domain; heat, density, gravity,
//! radiation and the time of the physics; the region's openings, and what is left of a wind tunnel
//! when nothing blows.

use fluidcraft::case::{Case, MeshKind, PolySource};
use fluidcraft::preflight::Estimate;
use fluidcraft_advisor::{FireFacts, OneFire};
use fluidcraft_case::fire::{characteristic_diameter, FireShape, ROOM_TEMPERATURE};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Domain, DomainUnit, Phases, Region, Time};

/// The fires of physics `p` (None without fires), in region `region` of `case`; `part` is the
/// part's size (m), for the automated mesh's automatic base size, and `lattice` what a lattice run
/// of it will have.
pub(super) fn fire_facts(case: &Case, p: Option<&Continuum>, region: Option<&Region>, part: Option<[f64; 3]>, lattice: Option<&Estimate>) -> Option<FireFacts> {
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
        // the lattice's cells: the same everywhere, or the finest ones for a burner, which is on the
        // part. Of another fire among boxes of finer cells the run itself says which ones it has.
        Some(MeshKind::Lattice { .. }) => lattice.filter(|e| e.levels == 1 || x.is_none()).map(|e| e.cell / f64::from(1u32 << (e.levels - 1))),
        _ => None,
    };
    let (flames, taller) = region.and_then(|r| flames_and_room(case, r, p)).unwrap_or_default();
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
                flames: flames.iter().find(|(name, _)| *name == f.name).map(|x| x.1),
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
        // (the lattice Boltzmann method always runs in time)
        transient: lattice.is_some() || p.time == Time::Transient,
        openings,
        still: region.and_then(|r| crate::still_air::left_of_a_wind(case, r, p, part)),
        taller,
    })
}

/// How high the flames of each fire are and how far over their foot the domain ends (m), by the fire's name, and the region with a domain
/// that has room for them when one of them reaches out of it.
type FlamesAndRoom = (Vec<(String, (f64, f64))>, Option<(String, Domain)>);

/// The flames of the fires of `p` in the domain that region `r` has around the parts. `None`: the mesh has a domain of its own, the fluid
/// is inside the parts, or up is not along +Z.
fn flames_and_room(case: &Case, r: &Region, p: &Continuum) -> Option<FlamesAndRoom> {
    use crate::still_air::{flames, on_the_lattice, round_up, z_is_up, FLAMES};
    let lattice = on_the_lattice(case, r);
    let automated = matches!(case.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::Automated { .. }, .. }));
    if !(z_is_up(p) && (lattice || automated)) || r.domain.is_inside() || r.sea_mesh.is_some() {
        return None;
    }
    let part = crate::session::case_part_geometry(case)?;
    let size = [0, 1, 2].map(|k| part.hi[k] - part.lo[k]);
    let free = if lattice { fluidcraft::tunnel::extents(size, Some(&r.domain)) } else { r.domain.metres(size) };
    let top = part.hi[2] + free[2][1];
    let burning = flames(case, r, p);
    let out = burning.iter().any(|f| f.tip > top);
    let high = burning.iter().map(|f| f.foot + FLAMES * (f.tip - f.foot)).fold(top, f64::max);
    let [[x_min, x_max], [y_min, y_max], [z_min, _]] = free;
    let taller = Domain { unit: DomainUnit::Metres, ..Domain::part_lengths([x_min, x_max, y_min, y_max, z_min, round_up(high - part.hi[2])]) };
    Some((burning.into_iter().map(|f| (f.fire, (f.tip - f.foot, top - f.foot))).collect(), out.then(|| (r.name.clone(), taller))))
}
