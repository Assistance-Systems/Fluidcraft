// SPDX-License-Identifier: AGPL-3.0-or-later
//! How a case's large-eddy, detached-eddy and scale-adaptive simulation become a run of the
//! pressure-based solver ([`crate::solver::FvSolver`]): the model from the physics'
//! scale-resolving settings, the low-dissipation convection of momentum, the convective time
//! scale of the hybrid scheme's blending, the automatic time step and the start of the time
//! statistics.

use crate::ops::Convection;
use crate::turbulence::{des, les, Model};
use crate::{FvMesh, V3};
use fluidcraft_case::setup::{DesBase, DesVariant, ScaleResolving, SubgridModel, Turbulence};

/// Courant number the automatic time step of an LES aims at (Menter 2012: about 1 in the LES
/// region at most; ½ keeps the resolved eddies' phase errors small).
pub const LES_COURANT: f64 = 0.5;
/// Courant number the automatic time step of a DES aims at in the LES region (Menter 2012).
pub const DES_COURANT: f64 = 1.0;

/// The solver's model for an LES or DES physics; `None` for other turbulence choices.
pub fn model_of(t: Turbulence, s: &ScaleResolving) -> Option<Model> {
    let variant = match s.des {
        DesVariant::Des => des::Variant::Des,
        DesVariant::Ddes => des::Variant::Ddes,
        DesVariant::Iddes => des::Variant::Iddes,
    };
    match t {
        Turbulence::Les => Some(Model::Les(match s.subgrid {
            SubgridModel::Wale => les::Subgrid::Wale,
            SubgridModel::Smagorinsky => les::Subgrid::Smagorinsky,
            SubgridModel::DynamicSmagorinsky => les::Subgrid::DynamicSmagorinsky,
        })),
        Turbulence::Des => Some(match s.des_base {
            DesBase::KOmegaSst => Model::SstDes(variant),
            DesBase::SpalartAllmaras => Model::SaDes(variant),
        }),
        _ => None,
    }
}

/// The convection of momentum of a scale-resolving model: central differencing for LES,
/// bounded central differencing for SAS (Menter 2012: SAS needs it to leave RANS), the hybrid
/// central/upwind scheme of Travin et al. (2000) for DES, whose central part is plain central
/// differencing as the LES's is (it was the bounded one until 2026-12-18). `None` for other
/// models (they keep the solver's usual choice).
///
/// LES takes plain central differencing because the dissipation of an upwind-type scheme grows
/// with the speed of the mean flow, not with the size of the eddies: the bounded central scheme
/// ([`Convection::BoundedCentral`]) goes to upwind at every local extremum of the velocity, so
/// in a flow whose mean speed is ten times its fluctuations (a channel, a wake, a boundary layer)
/// it damps the resolved eddies of four to eight cells and leaves the subgrid model nothing to
/// do (Mittal & Moin 1997; Kravchenko & Moin 1997; measured here in `VALIDATION.md`, the
/// channel at Re_τ 395). Central differencing does not damp; the subgrid model alone removes
/// the energy that reaches the cut-off. The same holds for the central part of the DES blend,
/// where the blend's upwind weight σ is small (`fv/tests/des_translating_vortex.rs`).
pub fn convection(model: Model) -> Option<Convection> {
    match model {
        Model::Les(_) => Some(Convection::Central),
        Model::SstSas => Some(Convection::BoundedCentral),
        Model::SstDes(_) | Model::SaDes(_) => Some(Convection::Hybrid),
        _ => None,
    }
}

/// Bounding box of the faces of `patches` (all boundary faces when empty), as (min, max).
fn bounds(m: &FvMesh, patches: &[String]) -> Option<(V3, V3)> {
    let fc = m.mesh.face_centres();
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in m
        .mesh
        .patches()
        .iter()
        .filter(|p| patches.is_empty() || patches.contains(&p.name))
    {
        for f in p.faces() {
            for i in 0..3 {
                lo[i] = lo[i].min(fc[f][i]);
                hi[i] = hi[i].max(fc[f][i]);
            }
        }
    }
    (lo[0] <= hi[0]).then_some((lo, hi))
}

/// The length of the bodies (the largest side of the box around the no-slip walls `walls`,
/// or around the domain without walls), m.
pub fn body_length(m: &FvMesh, walls: &[String]) -> f64 {
    bounds(m, walls)
        .or_else(|| bounds(m, &[]))
        .map(|(lo, hi)| (0..3).map(|i| hi[i] - lo[i]).fold(0.0, f64::max))
        .unwrap_or(1.0)
}

/// The convective time scale of the flow, body length over the reference speed (s): the floor
/// of the blending function of the hybrid convection ([`des::hybrid_blend`]).
pub fn time_scale(m: &FvMesh, walls: &[String], speed: f64) -> f64 {
    body_length(m, walls).max(1e-9) / speed.max(1e-9)
}

/// One flow-through time: the domain's length along `direction` over `speed`, s.
pub fn flow_through_time(m: &FvMesh, direction: V3, speed: f64) -> f64 {
    let n = (0..3)
        .map(|i| direction[i] * direction[i])
        .sum::<f64>()
        .sqrt();
    if !(n > 0.0 && speed > 0.0) {
        return 0.0;
    }
    let e = direction.map(|d| d / n);
    let pts = m.mesh.points();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in pts {
        let s = p[0] * e[0] + p[1] * e[1] + p[2] * e[2];
        lo = lo.min(s);
        hi = hi.max(s);
    }
    if lo <= hi {
        (hi - lo) / speed
    } else {
        0.0
    }
}

/// The Courant number of every cell for a time step `dt` with the face fluxes `flux` (m³/s):
/// Δt times the flow through its faces over twice its volume.
pub fn cell_courant(m: &FvMesh, flux: &[f64], dt: f64) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut s = vec![0.0; m.n_cells()];
    for (f, q) in flux.iter().enumerate().take(m.mesh.n_faces()) {
        s[own[f]] += q.abs();
        if f < m.n_internal() {
            s[nb[f]] += q.abs();
        }
    }
    let vol = m.mesh.cell_volumes();
    s.iter().zip(vol).map(|(s, v)| 0.5 * s * dt / v).collect()
}

/// The automatic start of the time statistics: [`ScaleResolving::WASH_OUT_FLOW_THROUGHS`]
/// flow-through times, or the case's start.
pub fn statistics_start(s: &ScaleResolving, flow_through: f64) -> f64 {
    s.statistics_start()
        .unwrap_or(ScaleResolving::WASH_OUT_FLOW_THROUGHS * flow_through)
}

/// The automatic time step of a scale-resolving run (s): the Courant number of the model
/// ([`LES_COURANT`], [`DES_COURANT`]) at the reference speed in the smallest cell (V^(1/3)) of
/// the region the eddies are resolved in: every cell for LES, the cells farther from walls than
/// their own longest edge for DES (its LES region; all cells if there are none) and for SAS
/// (whose attached boundary layers stay RANS; Courant 1 as for DES).
pub fn time_step(m: &FvMesh, model: Model, wall_distance: &[f64], speed: f64) -> Option<f64> {
    let (courant, des) = match model {
        Model::Les(_) => (LES_COURANT, false),
        Model::SstDes(_) | Model::SaDes(_) => (DES_COURANT, true),
        Model::SstSas => (DES_COURANT, true),
        _ => return None,
    };
    if !(speed > 0.0 && speed.is_finite()) {
        return None;
    }
    let sizes = les::cell_sizes(m);
    let pick = |c: usize| !des || wall_distance.get(c).is_none_or(|y| *y > sizes.h_max[c]);
    let smallest = |all: bool| {
        (0..m.n_cells())
            .filter(|&c| all || pick(c))
            .map(|c| sizes.cube_root[c])
            .fold(f64::INFINITY, f64::min)
    };
    let d = match smallest(false) {
        d if d.is_finite() => d,
        _ => smallest(true),
    };
    (d.is_finite() && d > 0.0).then(|| courant * d / speed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    #[test]
    fn models_schemes_and_times() {
        let s = ScaleResolving::default();
        assert_eq!(
            model_of(Turbulence::Les, &s),
            Some(Model::Les(les::Subgrid::Wale))
        );
        assert_eq!(
            model_of(Turbulence::Des, &s),
            Some(Model::SstDes(des::Variant::Ddes))
        );
        assert_eq!(model_of(Turbulence::KOmegaSst, &s), None);
        let sa = ScaleResolving {
            des_base: DesBase::SpalartAllmaras,
            des: DesVariant::Iddes,
            ..ScaleResolving::default()
        };
        assert_eq!(
            model_of(Turbulence::Des, &sa),
            Some(Model::SaDes(des::Variant::Iddes))
        );
        for sg in [les::Subgrid::Wale, les::Subgrid::Smagorinsky, les::Subgrid::DynamicSmagorinsky] {
            assert_eq!(convection(Model::Les(sg)), Some(Convection::Central));
        }
        assert_eq!(
            convection(Model::SaDes(des::Variant::Ddes)),
            Some(Convection::Hybrid)
        );
        assert_eq!(convection(Model::KOmegaSst), None);
        assert_eq!(convection(Model::SstSas), Some(Convection::BoundedCentral));
        assert_eq!(convection(Model::StandardKEpsilon { kato_launder: true }), None);
        assert_eq!(model_of(Turbulence::KOmegaSstSas, &s), None);

        let m = FvMesh::new(
            BlockMesh::new([10, 4, 2], [0.0; 3], [5.0, 1.0, 0.5])
                .build()
                .unwrap(),
        );
        assert!((flow_through_time(&m, [2.0, 0.0, 0.0], 2.5) - 2.0).abs() < 1e-12);
        assert!((statistics_start(&s, 2.0) - 4.0).abs() < 1e-12);
        assert!((body_length(&m, &[]) - 5.0).abs() < 1e-12);
        // V^(1/3) of 0.5 × 0.25 × 0.25 cells at 2 m/s, Courant ½
        let dt = time_step(&m, Model::Les(les::Subgrid::Wale), &[], 2.0).unwrap();
        assert!(
            (dt - 0.25 * (0.5f64 * 0.25 * 0.25).cbrt()).abs() < 1e-12,
            "{dt}"
        );
        assert_eq!(time_step(&m, Model::KOmegaSst, &[], 2.0), None);
        // SAS: Courant 1 in the cells away from walls (all of them here)
        let dt = time_step(&m, Model::SstSas, &[], 2.0).unwrap();
        assert!((dt - 0.5 * (0.5f64 * 0.25 * 0.25).cbrt()).abs() < 1e-12, "{dt}");
        // a uniform 2 m/s along x through 0.5 m cells: Courant 2 · 0.1 / 0.5 = 0.4 inside
        let fa = m.mesh.face_areas();
        let flux: Vec<f64> = fa.iter().map(|a| 2.0 * a[0]).collect();
        let co = cell_courant(&m, &flux, 0.1);
        let inner = (0..m.n_cells()).filter(|&c| (0.5..4.5).contains(&m.mesh.cell_centres()[c][0]));
        assert!(inner.into_iter().all(|c| (co[c] - 0.4).abs() < 1e-12));
    }
}
