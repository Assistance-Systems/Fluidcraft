// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about a fluid that melts and solidifies: the material, the heat and
//! gravity, the time step the run takes, the walls that heat or cool it, and the domain's height
//! and cells where the case knows them (a mesh built around the part).

use fluidcraft::case::{Case, MeshKind, PolySource};
use fluidcraft_advisor::{PhaseChangeFacts, PhaseChangeWall};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Phases, Region, ThermalBc, Time};

/// The time step a transient finite-volume run takes when nothing chooses one, s
/// ([`crate::fv`]).
const AUTO_TIME_STEP: f64 = 1e-3;

/// The phase change of physics `p`'s material (None when it has none, or the physics is
/// two-phase); `part` is the part's size (m), for the domain around it.
pub(super) fn phase_change_facts(
    c: &Case,
    p: Option<&Continuum>,
    region: Option<&Region>,
    part: Option<[f64; 3]>,
) -> Option<PhaseChangeFacts> {
    let p = p?;
    let Phases::Single { material } = &p.phases else {
        return None;
    };
    let material = c
        .setup
        .material(material)
        .filter(|m| m.phase_change.is_some())?;
    // the time step the run takes: the physics' own, else the automatic one (far-field noise
    // resolves its highest frequency)
    let (time_step, automatic_time_step) = if p.time_step.value > 0.0 {
        (p.time_step.value, false)
    } else {
        (
            fluidcraft_acoustics::farfield::auto_time_step(c.setup.acoustics.as_ref())
                .unwrap_or(AUTO_TIME_STEP),
            true,
        )
    };
    let walls = region
        .map(|r| {
            r.boundaries
                .iter()
                .filter(|b| matches!(b.kind, BoundaryKind::Wall { .. }))
                .filter_map(|b| {
                    let (temperature, heat_flux) = match b.thermal {
                        Some(ThermalBc::Temperature { value }) => (Some(value), None),
                        Some(ThermalBc::HeatFlux { value }) if value != 0.0 => (None, Some(value)),
                        _ => return None,
                    };
                    Some(PhaseChangeWall {
                        region: r.name.clone(),
                        boundary: b.name.clone(),
                        temperature,
                        heat_flux,
                    })
                })
                .collect()
        })
        .unwrap_or_default();
    // the domain box around the part, as the automated and block meshes build it
    let mesh = c.active_mesh();
    let around_part = matches!(
        mesh.map(|m| &m.kind),
        Some(MeshKind::Polyhedral {
            source: PolySource::Automated { .. } | PolySource::Block { .. }
        })
    );
    let part = part.filter(|s| s.iter().all(|v| v.is_finite() && *v > 0.0));
    let size = match (part, region.filter(|r| r.sea_mesh.is_none())) {
        (Some(s), Some(r)) if around_part => {
            let e = r.domain.metres(s);
            Some([0, 1, 2].map(|k| s[k] + e[k][0] + e[k][1]))
        }
        _ => None,
    };
    // the coarsest cell and the fewest cells across
    let (cell, cells_across) = match (mesh.map(|m| &m.kind), size) {
        (
            Some(MeshKind::Polyhedral {
                source: PolySource::Block { cells },
            }),
            Some(s),
        ) => {
            let axes: Vec<(f64, f64)> = (0..3)
                .filter(|&i| cells[i] > 1)
                .map(|i| (s[i] / cells[i] as f64, cells[i] as f64))
                .collect();
            (
                axes.iter().map(|a| a.0).reduce(f64::max),
                axes.iter().map(|a| a.1).reduce(f64::min),
            )
        }
        (
            Some(MeshKind::Polyhedral {
                source: PolySource::Automated { base_size, .. },
            }),
            Some(s),
        ) => {
            // the automated mesher's automatic base size is a quarter of the part's largest size
            let base = if *base_size > 0.0 {
                *base_size
            } else {
                0.25 * part.map_or(0.0, |s| s[0].max(s[1]).max(s[2]))
            };
            (base > 0.0)
                .then(|| (base, s.iter().copied().fold(f64::INFINITY, f64::min) / base))
                .unzip()
        }
        _ => (None, None),
    };
    // the height along gravity
    let height = match (p.gravity, size) {
        (Some(g), Some(s)) => (0..3)
            .max_by(|&a, &b| g[a].abs().total_cmp(&g[b].abs()))
            .map(|i| s[i]),
        _ => None,
    };
    Some(PhaseChangeFacts {
        physics: p.name.clone(),
        material,
        energy: p.energy.clone(),
        g: p.gravity
            .map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt())
            .filter(|g| *g > 0.0),
        turbulence: p.turbulence,
        transient: p.time == Time::Transient,
        time_step,
        automatic_time_step,
        walls,
        height,
        mesh: mesh.map(|m| m.name.clone()),
        cell,
        cells_across,
    })
}
