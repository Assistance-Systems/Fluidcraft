// SPDX-License-Identifier: AGPL-3.0-or-later
//! Waves in the free-surface solver: forcing zones that make and absorb waves, and wave
//! probes that measure the surface.
//!
//! A forcing zone adds to the momentum equation −ρ σ(x) (u − u_ref) and relaxes the water
//! fraction towards α_ref at the same rate, where (u_ref, α_ref) is the wave to be made (at the
//! inflow end of a tank) or calm water (at the far end: a numerical beach). σ rises from 0 at
//! the inner edge of the zone to `strength` at the boundary as the square of the distance, so
//! the solution blends smoothly into the target and little is reflected from the zone itself.
//! Both terms are implicit in time, so any strength is stable and the result does not depend on
//! the time step. This is the "forcing zone" approach of R. Perić and M. Abdel-Maksoud,
//! *Reliable damping of free-surface waves in numerical simulations*, Ship Technology
//! Research 63(1), 2016, and the relaxation-zone idea of N. G. Jacobsen, D. R. Fuhrman and
//! J. Fredsøe, *A wave generation toolbox for the open-source CFD library: OpenFOAM*, Int. J.
//! Numer. Meth. Fluids 70, 2012 (the paper only; no code of either was used).
//!
//! A wave probe measures the surface height above a horizontal position from the water volume
//! in the column of cells over it: η = z_bottom + Σ α_c h_c, which is exact for the volume and
//! does not depend on where inside a cell the surface sits.

use super::inter::TwoPhase;
use crate::FvMesh;
use fluidcraft_mesh::V3;
use fluidcraft_waves::WaveField;
use std::sync::Arc;

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// What a forcing zone drives the flow towards.
#[derive(Clone, Debug)]
pub enum ForcingTarget {
    /// Calm water at rest up to `level` (height against gravity): absorbs waves.
    Calm { level: f64 },
    /// The given wave: makes waves and absorbs what comes back.
    Wave(Arc<WaveField>),
}

/// A slab next to a boundary where the flow is forced towards a target. The zone starts at
/// `start` and runs `length` metres along `direction` (towards the boundary it sits at).
#[derive(Clone, Debug)]
pub struct ForcingZone {
    pub start: V3,
    pub direction: V3,
    pub length: f64,
    /// Forcing rate at the boundary end of the zone, 1/s.
    pub strength: f64,
    pub target: ForcingTarget,
}

impl ForcingZone {
    /// Forcing rate at a point: strength · s², s the fraction of the zone length travelled.
    pub fn rate(&self, x: V3) -> f64 {
        let d = self.direction;
        let n = dot(d, d).sqrt();
        if n < 1e-12 || self.length <= 0.0 {
            return 0.0;
        }
        let s = (0..3).map(|i| (x[i] - self.start[i]) * d[i]).sum::<f64>() / (n * self.length);
        if s <= 0.0 {
            0.0
        } else {
            self.strength * s.min(1.0).powi(2)
        }
    }

    /// Recommended strength for waves of angular frequency ω: σ_max = 2ω. Tank runs with
    /// zones of one to two wave lengths reflect a few per cent at most around this value
    /// (validation case vof-wave-tank); much stronger forcing reflects from the zone's start,
    /// much weaker lets waves through to the boundary.
    pub fn recommended_strength(omega: f64) -> f64 {
        2.0 * omega
    }
}

/// A cell inside a forcing zone: its rate and vertical extent (for the target water fraction).
#[derive(Clone, Debug)]
pub(crate) struct ZoneCell {
    pub cell: usize,
    pub sigma: f64,
    pub lo: f64,
    pub hi: f64,
}

/// Lowest and highest point of a cell along `up`.
pub(crate) fn cell_span(m: &FvMesh, c: usize, up: V3) -> (f64, f64) {
    let pts = m.mesh.points();
    m.mesh
        .cell_points(c)
        .iter()
        .map(|&p| dot(pts[p], up))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| (lo.min(h), hi.max(h)))
}

pub(crate) fn zone_cells(m: &FvMesh, z: &ForcingZone, up: V3) -> Vec<ZoneCell> {
    let cc = m.mesh.cell_centres();
    (0..m.n_cells())
        .filter_map(|c| {
            let sigma = z.rate(cc[c]);
            if sigma > 0.0 {
                let (lo, hi) = cell_span(m, c, up);
                Some(ZoneCell { cell: c, sigma, lo, hi })
            } else {
                None
            }
        })
        .collect()
}

impl ForcingTarget {
    pub(crate) fn velocity(&self, x: V3, t: f64) -> V3 {
        match self {
            ForcingTarget::Calm { .. } => [0.0; 3],
            ForcingTarget::Wave(w) => w.velocity(x, t),
        }
    }
    pub(crate) fn fraction(&self, x: V3, lo: f64, hi: f64, up: V3, t: f64) -> f64 {
        match self {
            ForcingTarget::Calm { level } => {
                if hi <= lo {
                    if dot(x, up) <= *level {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    ((level - lo) / (hi - lo)).clamp(0.0, 1.0)
                }
            }
            ForcingTarget::Wave(w) => w.fraction(x, lo, hi, t),
        }
    }
}

/// Surface height above a horizontal position, from the water in the column of cells over it.
#[derive(Clone, Debug)]
pub struct WaveProbe {
    pub point: V3,
    /// Cells of the column with their heights.
    cells: Vec<(usize, f64)>,
    /// Height of the bottom of the column.
    base: f64,
}

impl WaveProbe {
    /// The column of cells whose horizontal extent contains `point` (half-open, so a point on
    /// a cell face counts once). Fails if no cell lies over the point.
    pub fn new(m: &FvMesh, point: V3, up: V3) -> Result<WaveProbe, String> {
        // Two horizontal axes.
        let a = if up[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let h1 = {
            let d = dot(a, up);
            let v = [a[0] - d * up[0], a[1] - d * up[1], a[2] - d * up[2]];
            let n = dot(v, v).sqrt();
            [v[0] / n, v[1] / n, v[2] / n]
        };
        let h2 = [
            up[1] * h1[2] - up[2] * h1[1],
            up[2] * h1[0] - up[0] * h1[2],
            up[0] * h1[1] - up[1] * h1[0],
        ];
        let pts = m.mesh.points();
        let bounds = m.mesh.bounds();
        let size = (0..3).map(|i| bounds.1[i] - bounds.0[i]).fold(0.0, f64::max);
        let column = |p1: f64, p2: f64| {
            let mut cells = Vec::new();
            let mut base = f64::INFINITY;
            for c in 0..m.n_cells() {
                let cp = m.mesh.cell_points(c);
                let span = |ax: V3| {
                    cp.iter()
                        .map(|&p| dot(pts[p], ax))
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| (lo.min(h), hi.max(h)))
                };
                let (a1, b1) = span(h1);
                let (a2, b2) = span(h2);
                if p1 >= a1 && p1 < b1 && p2 >= a2 && p2 < b2 {
                    let (lo, hi) = span(up);
                    base = base.min(lo);
                    cells.push((c, hi - lo));
                }
            }
            (cells, base)
        };
        // A point on the edge of the mesh (the front plane of a 2D mesh) belongs to no
        // half-open cell; nudge it inwards.
        let eps = 1e-9 * size;
        let (p1, p2) = (dot(point, h1), dot(point, h2));
        let (cells, base) = [(0.0, 0.0), (eps, eps), (-eps, eps), (eps, -eps), (-eps, -eps)]
            .iter()
            .map(|(e1, e2)| column(p1 + e1, p2 + e2))
            .find(|(c, _)| !c.is_empty())
            .unwrap_or_default();
        if cells.is_empty() {
            return Err(format!(
                "wave probe at ({:.3}, {:.3}, {:.3}) is outside the mesh",
                point[0], point[1], point[2]
            ));
        }
        Ok(WaveProbe { point, cells, base })
    }

    /// Surface height along `up` (still water level + elevation).
    pub fn surface(&self, s: &TwoPhase) -> f64 {
        self.base + self.cells.iter().map(|&(c, h)| s.alpha.cells[c] * h).sum::<f64>()
    }
}
