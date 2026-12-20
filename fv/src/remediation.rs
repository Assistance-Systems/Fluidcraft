// SPDX-License-Identifier: AGPL-3.0-or-later
//! Optional local reconstruction of the convected velocity in SIMPLEC.
//!
//! Only the upwind extrapolation changes. A face still has one flux, shared
//! with opposite signs, and pressure and viscous terms keep their gradients.
//! See the Simcenter STAR-CCM+ user guide, Cell Quality Remediation, and
//! Ansys Fluent User's Guide §37.23.5, Poor Mesh Numerics. The stencil here
//! uses FluidCraft's own mesh metrics and Barth-Jespersen implementation.

use crate::{grad, simple::Simple, FvMesh, ScalarField, V3};
use fluidcraft_mesh::geom::{dot, sub};
use fluidcraft_mesh::quality::{MAX_SKEWNESS, MIN_VOLUME_CHANGE};
use rayon::prelude::*;

/// Per-cell map, also encoded by k_bj_local in fv.wgsl.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum Treatment {
    Ordinary = 0,
    Transition = 1,
    Neighbour = 2,
    FirstOrder = 3,
}

/// Counts of the triggers can overlap. Each cell gets exactly one treatment.
pub struct CellQuality {
    pub(crate) revision: u64,
    pub treatment: Vec<Treatment>,
    pub non_orthogonal: usize,
    pub skew: usize,
    pub volume_jump: usize,
    pub counts: [usize; 4],
}

impl CellQuality {
    /// Check geometric denominators before building the stencil. No attempt
    /// is made to repair a folded face by altering its diffusion coefficient.
    pub fn inspect(m: &FvMesh) -> Result<Self, String> {
        use Treatment::*;
        let mesh = &m.mesh;
        if mesh.coupled().is_some_and(|pair| pair.rotates()) {
            return Err("cell quality remediation does not yet support rotational periodic faces".into());
        }
        let volumes = mesh.cell_volumes();
        for (c, &v) in volumes.iter().enumerate() {
            if !v.is_finite() || v <= 0.0 {
                return Err(format!("invalid volume at cell {c} ({v}). Repair the mesh before solving"));
            }
        }
        let n = m.n_cells();
        let mut skew = vec![false; n];
        let mut jump = vec![false; n];
        let (own, nb) = (mesh.owner(), mesh.neighbour());
        for (f, &p) in own.iter().enumerate() {
            let d = m.delta[f];
            let s = mesh.face_areas()[f];
            let ds = dot(d, s);
            if !ds.is_finite() || ds <= 0.0 {
                return Err(format!("invalid face {f} at cell {p} (area projection {ds}). Repair the mesh before solving"));
            }
            if f >= m.n_internal() {
                continue;
            }
            let q = nb[f];
            // Same centre-line intersection as mesh::quality::face_metrics.
            // m.delta brings the centre across a translation into the owner's frame.
            let dx = sub(mesh.face_centres()[f], mesh.cell_centres()[p]);
            let t = dot(dx, s) / ds;
            let off = [0, 1, 2].map(|i| dx[i] - t * d[i]);
            let dist2 = dot(off, off);
            if !dist2.is_finite() {
                return Err(format!("non-finite skewness at face {f} of cell {p}"));
            }
            if dist2 > MAX_SKEWNESS * MAX_SKEWNESS * dot(d, d) {
                skew[p] = true;
                skew[q] = true;
            }
            let (small, large) = if volumes[p] < volumes[q] { (p, q) } else { (q, p) };
            if volumes[small] <= MIN_VOLUME_CHANGE * volumes[large] {
                jump[small] = true;
            }
        }
        let mut treatment: Vec<_> = (0..n)
            .map(|c| if m.rough[c] || skew[c] || jump[c] { FirstOrder } else { Ordinary })
            .collect();
        // Only read the previous level as a seed. The order of the faces
        // cannot propagate a mark further than one ring on each pass.
        for (seed, next) in [(FirstOrder, Neighbour), (Neighbour, Transition)] {
            for (&p, &q) in own.iter().zip(nb) {
                if treatment[p] == seed && treatment[q] == Ordinary {
                    treatment[q] = next;
                } else if treatment[q] == seed && treatment[p] == Ordinary {
                    treatment[p] = next;
                }
            }
        }
        let mut counts = [0; 4];
        for &kind in &treatment {
            counts[kind as usize] += 1;
        }
        let count = |flags: &[bool]| flags.iter().filter(|&&x| x).count();
        Ok(Self {
            revision: mesh.geometry_revision(),
            treatment,
            non_orthogonal: count(&m.rough),
            skew: count(&skew),
            volume_jump: count(&jump),
            counts,
        })
    }

    pub fn active(&self) -> bool {
        self.counts[Treatment::FirstOrder as usize] != 0
    }

    pub fn summary(&self) -> String {
        let [ordinary, transition, neighbours, core] = self.counts;
        let total = self.treatment.len();
        let pct = 100.0 * core as f64 / total.max(1) as f64;
        format!(
            "Cell quality remediation (momentum): {core}/{total} core ({pct:.2}%), {neighbours} neighbours, {transition} transition, {ordinary} ordinary. Triggers: {} non-orthogonal, {} skew, {} volume jump",
            self.non_orthogonal, self.skew, self.volume_jump
        )
    }

    pub(crate) fn reconstruct(&self, m: &FvMesh, phi: &ScalarField, g: &[V3], force: bool) -> Vec<V3> {
        use Treatment::*;
        g.par_iter().enumerate().with_min_len(crate::par::MIN_LEN).map(|(c, &raw)| {
            match self.treatment[c] {
                FirstOrder => [0.0; 3],
                Ordinary if !force => raw,
                Transition if !force => {
                    let bounded = grad::barth_jespersen_at(m, phi, raw, c);
                    [0, 1, 2].map(|i| 0.5 * raw[i] + 0.5 * bounded[i])
                }
                _ => grad::barth_jespersen_at(m, phi, raw, c),
            }
        }).collect()
    }
}

impl Simple {
    /// Recompute on point motion or remeshing, never once per component.
    /// Use before a run for diagnostics. The solver also calls this on entry.
    pub fn prepare_cell_quality(&mut self) -> Result<Option<&CellQuality>, String> {
        if !self.cell_quality_remediation {
            self.quality_plan = None;
        } else if self.quality_plan.as_ref().is_none_or(|q| q.revision != self.m.mesh.geometry_revision()) {
            self.quality_plan = Some(CellQuality::inspect(&self.m)?);
        }
        Ok(self.quality_plan.as_ref())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bc;
    use fluidcraft_mesh::block::BlockMesh;
    use Treatment::*;

    fn strip(n: usize) -> FvMesh {
        FvMesh::new(BlockMesh::new([n, 1, 1], [0.0; 3], [n as f64, 1.0, 1.0]).build().unwrap())
    }

    #[test]
    fn two_rings_are_bounded_and_force_never_releases_a_gradient() {
        let mut m = strip(7);
        assert!(!CellQuality::inspect(&m).unwrap().active());
        m.rough[3] = true;
        m.poor = true;
        let q = CellQuality::inspect(&m).unwrap();
        assert_eq!(q.counts, [2, 2, 2, 1]);
        assert_eq!(q.treatment, [Ordinary, Transition, Neighbour, FirstOrder, Neighbour, Transition, Ordinary]);
        let phi = ScalarField::uniform(&m, "u", 1.0, Bc::ZeroGradient);
        let raw = vec![[4.0, 0.0, 0.0]; 7];
        let gl = q.reconstruct(&m, &phi, &raw, false);
        assert_eq!(gl.iter().map(|v| v[0]).collect::<Vec<_>>(), [4.0, 2.0, 0.0, 0.0, 0.0, 2.0, 4.0]);
        assert_eq!(q.reconstruct(&m, &phi, &raw, true), grad::barth_jespersen(&m, &phi, &raw));

        // The smooth ramp would pass the limiter at the marked cell.
        // Only that cell loses the extrapolation, including at startup.
        let mut ramp = phi.clone();
        for (i, v) in ramp.cells.iter_mut().enumerate() {
            *v = i as f64;
        }
        let slope = vec![[1.0, 0.0, 0.0]; 7];
        for force in [false, true] {
            let limited = q.reconstruct(&m, &ramp, &slope, force);
            assert_eq!(limited[3], [0.0; 3]);
            assert_eq!(limited[2], slope[2]);
            assert_eq!(limited[4], slope[4]);
        }
    }

    #[test]
    fn geometry_triggers_and_a_thin_regular_layer() {
        let mut m = strip(2);
        let original = m.mesh.points().to_vec();
        m.set_points(original.iter().map(|&[x, y, z]| [x, y + 3.0 * x, z]).collect());
        let q = CellQuality::inspect(&m).unwrap();
        assert_eq!(q.non_orthogonal, 2);
        assert_eq!(q.counts, [0, 0, 0, 2]);
        m.set_points(original.iter().map(|&[x, y, z]| [if x == 1.0 { 0.005 } else { x }, y, z]).collect());
        let q = CellQuality::inspect(&m).unwrap();
        assert_eq!(q.volume_jump, 1);
        assert_eq!(q.treatment, [FirstOrder, Neighbour]);
        m.set_points(original.iter().map(|&[x, y, z]| [x, y, z * 1e-5]).collect());
        assert!(!CellQuality::inspect(&m).unwrap().active());
    }

    #[test]
    fn a_folded_face_requires_mesh_repair_even_at_positive_volume() {
        let mut m = strip(1);
        let mut p = m.mesh.points().to_vec();
        *p.iter_mut().find(|x| **x == [1.0; 3]).unwrap() = [0.1; 3];
        m.set_points(p);
        assert!(m.mesh.cell_volumes()[0] > 0.0);
        assert!(CellQuality::inspect(&m).err().unwrap().contains("invalid face"));
    }

    #[test]
    fn skewness_can_trigger_without_a_large_angle() {
        // Two columns share a face at x = 1. Opposite shears keep
        // the centre line horizontal and move the face off that line.
        let mut m = strip(2);
        let p = m.mesh.points().iter().map(|&[x, y, z]| [x, if x == 1.0 { y + 1.2 } else { y }, z]).collect();
        m.set_points(p);
        let q = CellQuality::inspect(&m).unwrap();
        assert_eq!(q.non_orthogonal, 0);
        assert_eq!(q.skew, 2);
        assert_eq!(q.counts[3], 2);
    }
}
