// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the porous zones and nets of the case's first region: their
//! size along the flow against the cell size the mesh plan gives there, what they take from the
//! flow at the inlet speed, the resistances as typed, a net's solidity and twine Reynolds
//! number.

use fluidcraft::case::{Case, MeshKind, PolySource, SolverMethod};
use fluidcraft::geometry::Grid;
use fluidcraft_advisor::PorousFacts;
use fluidcraft_case::porous::{screen_coefficients, twine_reynolds};
use fluidcraft_case::setup::{BoundaryKind, Phases, ZoneShape};
use fluidcraft_case::zones::ZoneModel;

/// The automated mesh's base cell size, m: the case's, or the automatic one for a part of size
/// `part` (m). None without an automated mesh.
pub(super) fn base_size(case: &Case, part: Option<[f64; 3]>) -> Option<f64> {
    let Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, controls, .. } }) = case.active_mesh().map(|m| &m.kind) else { return None };
    if *base_size > 0.0 {
        return Some(*base_size);
    }
    part.map(|s| controls.level.base_size(s[0].max(s[1]).max(s[2])))
}

/// The lattice's cell size at `x`, m: that of the finest of its grids around the parts that holds it.
fn lattice_cell(case: &Case, x: [f64; 3]) -> Option<f64> {
    let g = crate::session::case_part_geometry(case)?;
    let grids = fluidcraft::tunnel::level_grids([0, 1, 2].map(|k| g.hi[k] - g.lo[k]), &case.tunnel_opts()).ok()?;
    // (their origin is the part's lowest corner, and a cell reaches half its size round its centre: down to the ground)
    let holds = |b: &&Grid| (0..3).all(|k| (-0.5..=b.dims()[k] as f64 - 0.5).contains(&((x[k] - g.lo[k] - b.origin[k]) / b.dx)));
    grids.iter().rev().find(holds).or(grids.first()).map(|b| b.dx)
}

/// The mesh's cell size at `x`, m: the automated mesh's base size or that of a refinement zone, or
/// the lattice's.
pub(super) fn cell_at(case: &Case, part: Option<[f64; 3]>, x: [f64; 3]) -> Option<f64> {
    if matches!(case.solver.method, SolverMethod::Lbm { .. }) {
        return lattice_cell(case, x);
    }
    let Some(MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } }) = case.active_mesh().map(|m| &m.kind) else { return None };
    let base = base_size(case, part)?;
    Some(zones.iter().filter(|z| z.shape.contains(x)).map(|z| z.cell_size(base)).fold(base, f64::min))
}

/// The porous zones and nets of `case`'s first region; `part` is the part's size (m), for the
/// automated mesh's automatic base size.
pub(super) fn porous_facts(case: &Case, part: Option<[f64; 3]>) -> Vec<PorousFacts> {
    let Some(r) = case.setup.regions.get(0) else { return vec![] };
    let Some(p) = case.setup.physics.by_name(&r.physics) else { return vec![] };
    let mat = match &p.phases {
        Phases::Single { material } => case.setup.material(material),
        Phases::FreeSurface { liquid, .. } => case.setup.material(liquid),
    };
    let Some(mat) = mat else { return vec![] };
    let (nu, rho) = (mat.nu(), mat.density);
    // the solvers that do not build porous zones and nets (fv/src/solver.rs does, and
    // fv/src/vof/zones.rs for free-surface runs; the lattice has no nets, src/zones.rs)
    let lattice = matches!(case.solver.method, SolverMethod::Lbm { .. });
    let ignored_by = |net: bool| match &case.solver.method {
        SolverMethod::Lbm { .. } if net => Some("the lattice Boltzmann solver".to_string()),
        SolverMethod::FvDensity { .. } => Some("the density-based solver".to_string()),
        _ => None,
    };
    // the fastest inlet: the speed and direction the zones see
    let (speed, dir) = r
        .boundaries
        .iter()
        .filter_map(|b| match b.kind {
            BoundaryKind::Inlet { speed, .. } => b.inflow_direction().map(|d| (speed.abs(), d)),
            _ => None,
        })
        .fold((0.0, [1.0, 0.0, 0.0]), |a, b| if b.0 > a.0 { b } else { a });
    r.zones
        .iter()
        .filter_map(|z| {
            let (lo, hi) = z.shape.bounds();
            let centre = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
            let along = (0..3).map(|k| dir[k].abs() * (hi[k] - lo[k])).sum::<f64>();
            let mut j = serde_json::to_value(z).ok()?;
            j.as_object_mut()?.remove("provenance");
            let base = PorousFacts {
                region: r.name.clone(),
                zone: z.name.clone(),
                net: false,
                across: None,
                // (the lattice's cells share a porous zone's volume, so it loses no pressure however
                // thin it is)
                cell: if lattice { None } else { cell_at(case, part, centre) },
                loss: None,
                typed: None,
                mu: nu * rho,
                rho,
                solidity: None,
                screen: None,
                twine_re: None,
                zone_json: j,
                free_surface: matches!(p.phases, Phases::FreeSurface { .. }),
                ignored_by: ignored_by(matches!(z.model, ZoneModel::Net(_))),
            };
            match &z.model {
                ZoneModel::Porous(pm) => {
                    let res = pm.resistance(nu, rho).ok()?;
                    let frame = pm.frame()?;
                    // the resistances along the flow
                    let c2: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| frame[k][i] * dir[i]).sum::<f64>().powi(2));
                    let visc: f64 = (0..3).map(|k| c2[k] * res.viscous[k]).sum();
                    let inert: f64 = (0..3).map(|k| c2[k] * res.inertial[k]).sum();
                    let loss = (speed > 0.0).then(|| (2.0 * nu * visc / speed + inert) * along);
                    let typed = pm.fit.is_none().then(|| (pm.viscous.iter().copied().fold(0.0, f64::max), pm.inertial.iter().copied().fold(0.0, f64::max)));
                    Some(PorousFacts { across: Some(along), loss, typed, ..base })
                }
                ZoneModel::Net(n) => {
                    let sn = n.sn();
                    let across = match z.shape {
                        ZoneShape::Box { min, max } => Some((0..3).map(|k| max[k] - min[k]).fold(f64::INFINITY, f64::min)),
                        ZoneShape::TurnedBox { size, .. } => Some(size.into_iter().fold(f64::INFINITY, f64::min)),
                        _ => n.thickness,
                    };
                    let re = (speed > 0.0).then(|| twine_reynolds(speed, n.twine_diameter, nu, sn));
                    let loss = Some(screen_coefficients(n.screen, sn, 0.0, re.unwrap_or(1e3)).0);
                    Some(PorousFacts { net: true, across, loss, solidity: Some(sn), screen: Some(n.screen), twine_re: re, ..base })
                }
                _ => None,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::field_reassign_with_default)]
    fn porous_zones_and_nets_become_facts() {
        let mut case = Case::default();
        case.setup = serde_json::from_value(serde_json::json!({
            "materials": [{"name": "Water", "density": 1000.0, "viscosity": 1e-3}],
            "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Water"}, "time": "steady",
                         "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.5, 0.0, 0.0]}}],
            "regions": [{"name": "Sea", "physics": "Flow",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "zones": [
                            {"name": "Filter", "shape": {"type": "box", "min": [0, 0, 0], "max": [0.2, 1, 1]},
                             "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [100, 100, 100]}},
                            {"name": "Cage", "shape": {"type": "cylinder", "centre": [5, 0, 0], "axis": [0, 0, 1], "radius": 2, "length": 3},
                             "model": {"type": "net", "twine_diameter": 0.003, "bar_length": 0.025}}],
                         "boundaries": [{"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]}]}]
        }))
        .unwrap();
        let f = porous_facts(&case, None);
        assert_eq!(f.len(), 2);
        let filter = &f[0];
        assert!(!filter.net && (filter.across.unwrap() - 0.2).abs() < 1e-12);
        // (2 ν/K / U + C2) L = (2 · 1e-6 · 1e6 / 0.5 + 100) · 0.2 = 20.8
        assert!((filter.loss.unwrap() - 20.8).abs() < 1e-9, "{:?}", filter.loss);
        assert_eq!(filter.typed, Some((1e6, 100.0)));
        let cage = &f[1];
        assert!(cage.net && cage.across.is_none() && cage.solidity.is_some_and(|s| (s - 0.2256).abs() < 1e-3));
        // 0.5 m/s · 3 mm / (1e-6 · (1 − Sn))
        assert!((cage.twine_re.unwrap() - 1500.0 / (1.0 - cage.solidity.unwrap())).abs() < 1e-6);
        assert_eq!(cage.zone_json["model"]["type"], "net");
        assert!(cage.zone_json.get("provenance").is_none());
        // a new case runs the lattice Boltzmann tunnel, which has porous zones of any thickness, but no
        // nets; the pressure-based finite-volume solver has both, and the density-based one neither
        assert!(matches!(case.solver.method, SolverMethod::Lbm { .. }));
        assert!(filter.ignored_by.is_none() && filter.cell.is_none() && cage.ignored_by.as_deref() == Some("the lattice Boltzmann solver"));
        case.solver.method = SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst };
        assert!(porous_facts(&case, None).iter().all(|p| p.ignored_by.is_none()));
        case.solver.method = SolverMethod::FvDensity { flux: Default::default(), time: fluidcraft::case::TimeScheme::Steady };
        assert!(porous_facts(&case, None).iter().all(|p| p.ignored_by.as_deref() == Some("the density-based solver")));
    }
}
