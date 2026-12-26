// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the trees and other vegetation of the case's first region: the
//! leaves and the drag the run takes, the size of each zone against the cells the mesh plan gives
//! there and the room the mesh's box leaves around it, the turbulence model, the cooling.

use fluidcraft::case::{Case, MeshKind, PolySource, SolverMethod};
use fluidcraft_advisor::{RoomFacts, VegetationFacts};
use fluidcraft_case::setup::{BoundaryKind, Region, ZoneShape};
use fluidcraft_case::zones::ZoneModel;

/// The box of the automated mesh around the parts, as `fv/src/auto_mesh.rs` places it, or the
/// lattice's tunnel.
pub(super) struct MeshBox {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    /// Its free lengths around the parts towards −X, +X, −Y, +Y, −Z and +Z, m.
    pub around: [f64; 6],
}

pub(super) fn mesh_box(case: &Case, r: &Region) -> Option<MeshBox> {
    let lattice = matches!(case.solver.method, SolverMethod::Lbm { .. });
    let automated = matches!(case.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::Automated { .. } }));
    if !(lattice || automated) || r.sea_mesh.is_some() || case.fluid_inside() {
        return None;
    }
    let g = crate::session::case_part_geometry(case)?;
    let size = [0, 1, 2].map(|k| g.hi[k] - g.lo[k]);
    let e = if lattice { fluidcraft::tunnel::extents(size, case.tunnel_domain().as_ref()) } else { r.domain.metres(size) };
    Some(MeshBox { lo: [0, 1, 2].map(|k| g.lo[k] - e[k][0]), hi: [0, 1, 2].map(|k| g.hi[k] + e[k][1]), around: std::array::from_fn(|i| e[i / 2][i % 2]) })
}

/// The axis that `v` points along most, and whether it points towards its positive end.
fn along(v: [f64; 3]) -> (usize, bool) {
    let k = (0..3).fold(0, |a, b| if v[b].abs() > v[a].abs() { b } else { a });
    (k, v[k] > 0.0)
}

/// The room of a zone of `shape` in `b`, for the wind of the region's fastest inlet.
fn room(b: &MeshBox, r: &Region, shape: &ZoneShape, up: [f64; 3]) -> Option<RoomFacts> {
    let wind = r
        .boundaries
        .iter()
        .filter_map(|b| match b.kind {
            BoundaryKind::Inlet { speed, .. } if speed != 0.0 => b.inflow_direction().map(|d| (speed.abs(), d)),
            _ => None,
        })
        .fold(None, |a: Option<(f64, [f64; 3])>, b| if a.is_none_or(|a| b.0 > a.0) { Some(b) } else { a })?;
    let ((w, downwind), (u, upwards)) = (along(wind.1), along(up));
    if w == u {
        return None;
    }
    let (lo, hi) = shape.bounds();
    let to = std::array::from_fn(|i| if i % 2 == 0 { lo[i / 2] - b.lo[i / 2] } else { b.hi[i / 2] - hi[i / 2] });
    let top = if upwards { hi[u] - b.lo[u] } else { b.hi[u] - lo[u] };
    let across = 3 - w - u;
    Some(RoomFacts { to, size: top.min(hi[across] - lo[across]), inlet: 2 * w + usize::from(!downwind), floor: 2 * u + usize::from(!upwards), around: b.around })
}

/// The vegetation zones of `case`'s first region; `part` is the part's size (m), for the automated
/// mesh's automatic base size.
pub(super) fn vegetation_facts(case: &Case, part: Option<[f64; 3]>) -> Vec<VegetationFacts> {
    let Some(r) = case.setup.regions.get(0) else { return vec![] };
    let Some(p) = case.setup.physics.by_name(&r.physics) else { return vec![] };
    // the solver that leaves vegetation out (fv/src/vegetation.rs and src/zones.rs have it)
    let ignored_by = matches!(case.solver.method, SolverMethod::FvDensity { .. }).then(|| "the density-based solver".to_string());
    let up = fluidcraft_case::vegetation::up(p.gravity);
    let base = super::porous::base_size(case, part);
    let around = if r.zones.iter().any(|z| matches!(z.model, ZoneModel::Vegetation(_))) { mesh_box(case, r) } else { None };
    r.zones
        .iter()
        .filter_map(|z| {
            let ZoneModel::Vegetation(v) = &z.model else { return None };
            let mut j = serde_json::to_value(z).ok()?;
            j.as_object_mut()?.remove("provenance");
            let (lo, hi) = z.shape.bounds();
            let centre = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
            let (foot, top) = z.shape.extent(up);
            let across = match z.shape {
                ZoneShape::Sphere { radius, .. } => 2.0 * radius,
                ZoneShape::Box { min, max } => (0..3).map(|k| max[k] - min[k]).fold(f64::INFINITY, f64::min),
                ZoneShape::TurnedBox { size, .. } => size.into_iter().fold(f64::INFINITY, f64::min),
                ZoneShape::Cylinder { radius, length, .. } => (2.0 * radius).min(length),
            };
            // the mesh's cells there: its own zones', or the finer ones this zone asks for
            let cell = super::porous::cell_at(case, part, centre).map(|c| base.and_then(|b| z.refine.size(&z.model, b)).map_or(c, |own| own.min(c)));
            let shadow = z.shape.shadow(up);
            Some(VegetationFacts {
                region: r.name.clone(),
                zone: z.name.clone(),
                physics: p.name.clone(),
                turbulence: p.turbulence,
                density: v.density_resolved().value,
                leaf_area_index: v.leaf_area_index(&z.shape, up),
                drag: v.drag_resolved().value,
                makes_turbulence: v.turbulence.constants().is_some(),
                cooling: if p.energy.is_some() { v.cooling * z.shape.volume() / shadow.max(1e-300) } else { 0.0 },
                height: top - foot,
                across,
                cell,
                room: around.as_ref().and_then(|b| room(b, r, &z.shape, up)),
                zone_json: j,
                ignored_by: ignored_by.clone(),
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::field_reassign_with_default)]
    fn trees_become_facts() {
        let mut case = Case::default();
        case.setup = serde_json::from_value(serde_json::json!({
            "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
            "physics": [{"name": "Wind", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "k_omega_sst",
                         "gravity": [0.0, 0.0, -9.81], "energy": {"initial_temperature": 300.0},
                         "initial": {"type": "uniform", "velocity": [5.0, 0.0, 0.0]}}],
            "regions": [{"name": "Street", "physics": "Wind",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "zones": [
                            {"name": "Lime", "shape": {"type": "sphere", "centre": [0, 0, 6], "radius": 3}, "model": {"type": "vegetation", "cooling": 250.0}},
                            {"name": "Hedge", "shape": {"type": "box", "min": [5, 0, 0], "max": [5.8, 20, 1.5]},
                             "model": {"type": "vegetation", "plant": "hedge", "drag": 0.3, "turbulence": {"constants": "drag_only"}}},
                            {"name": "Filter", "shape": {"type": "box", "min": [0, 0, 0], "max": [0.2, 1, 1]},
                             "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [100, 100, 100]}}],
                         "boundaries": [{"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": 5.0, "direction": [1.0, 0.0, 0.0]}]}]
        }))
        .unwrap();
        let f = vegetation_facts(&case, None);
        assert_eq!(f.iter().map(|z| z.zone.as_str()).collect::<Vec<_>>(), ["Lime", "Hedge"]);
        let (lime, hedge) = (&f[0], &f[1]);
        // a ball: 1 m²/m³ over a mean height of 4/3 r = 4 m; 250 W/m³ over it are 1000 W/m²
        assert!((lime.leaf_area_index - 4.0).abs() < 1e-12 && (lime.cooling - 1000.0).abs() < 1e-9, "{lime:?}");
        assert!(lime.height == 6.0 && lime.across == 6.0 && lime.makes_turbulence);
        // a hedge 0.8 m thick and 1.5 m high, with the plant's density and a drag of its own
        assert!((hedge.across - 0.8).abs() < 1e-12 && (hedge.leaf_area_index - 4.2 * 1.5).abs() < 1e-12 && hedge.drag == 0.3 && !hedge.makes_turbulence);
        // a new case runs the lattice Boltzmann tunnel, which has them as the pressure-based finite
        // volumes do; the density-based solver leaves them out
        assert!(matches!(case.solver.method, SolverMethod::Lbm { .. }) && f.iter().all(|p| p.ignored_by.is_none()));
        case.solver.method = SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst };
        assert!(vegetation_facts(&case, None).iter().all(|p| p.ignored_by.is_none()));
        case.solver.method = SolverMethod::FvDensity { flux: Default::default(), time: fluidcraft::case::TimeScheme::Steady };
        assert!(vegetation_facts(&case, None).iter().all(|p| p.ignored_by.as_deref() == Some("the density-based solver")));
    }
}
