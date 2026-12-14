// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mesh morphing by radial basis function interpolation (de Boer, van der Schoot & Bijl 2007,
//! Computers & Structures 85:784–795; Rendall & Allen 2008, Int. J. Numer. Meth. Engng
//! 74:1519–1559).
//!
//! The displacements of the boundary points are interpolated into the volume,
//! s(x) = Σ_j α_j φ(‖x − c_j‖ / R) + p(x), with Wendland's C2 function φ (Wendland 1995) of
//! support radius R and a linear polynomial p, which makes the interpolation reproduce rigid
//! translations and rotations of the whole boundary exactly. The control points c_j are the
//! points of the moving surfaces (their displacement given by the structure) and of the other
//! boundaries (held still); the front and back planes of a 2D mesh are left out, so its points
//! move in their plane. The system matrix depends only on where the control points are, so it
//! is factorised once; each morph is then a solve and an evaluation at the mesh points.
//!
//! With many control points the greedy reduction of Rendall & Allen picks a subset: start from
//! a few spread-out points, and repeatedly add the points where the interpolation misses the
//! given displacement most, until the error is below the tolerance (a share of the largest
//! displacement) everywhere or the point budget is used. The subset is picked for the first
//! displacement it sees and picked again when a later one is missed by more than ten times the
//! tolerance.
//!
//! Morphing keeps the mesh's connections, so it suits moderate displacements; the moved mesh is
//! checked for folded cells (zero or negative volume) before the flow solver takes it.

use crate::linalg::Lu;
use crate::structure::V3;
use crate::transfer::{wendland_c2, PolyBasis};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// Morphing settings, from the case.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MorphSettings {
    /// Support radius, m.
    pub radius: f64,
    pub max_points: usize,
    /// Relative interpolation error the greedy reduction stops at.
    pub tolerance: f64,
}

/// An RBF mesh morpher for one mesh.
#[derive(Clone, Debug)]
pub struct Morpher {
    pub settings: MorphSettings,
    /// Mesh points as built.
    pub reference: Vec<V3>,
    /// Control points: moving ones first, then held ones (mesh point indices).
    pub moving: Vec<usize>,
    pub held: Vec<usize>,
    /// The control points in use (indices into moving ++ held).
    pub active: Vec<usize>,
    poly: PolyBasis,
    lu: Option<Lu>,
    /// Greedy reduction is needed (more control points than the budget).
    reduce: bool,
}

fn d2(a: V3, b: V3) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

impl Morpher {
    /// A morpher for `mesh` whose patches `moving_patches` move; the points of every other
    /// patch, except the front and back of 2D meshes, are held.
    pub fn new(mesh: &PolyMesh, moving_patches: &[String], settings: MorphSettings) -> Result<Morpher, String> {
        let np = mesh.n_points();
        let mut kind = vec![0u8; np]; // 0 interior, 1 held, 2 moving
        for p in mesh.patches() {
            let moving = moving_patches.contains(&p.name);
            if !moving && p.kind == PatchKind::Empty {
                continue;
            }
            for f in p.faces() {
                for &i in mesh.face(f) {
                    let k = if moving { 2 } else { 1 };
                    kind[i] = kind[i].max(k);
                }
            }
        }
        let moving: Vec<usize> = (0..np).filter(|&i| kind[i] == 2).collect();
        let held: Vec<usize> = (0..np).filter(|&i| kind[i] == 1).collect();
        if moving.is_empty() {
            return Err(format!("the mesh has none of the moving surfaces ({})", moving_patches.join(", ")));
        }
        Morpher::from_points(mesh.points().to_vec(), moving, held, settings)
    }

    /// A morpher for points `reference` with control points `moving` (displaced) and `held`.
    pub fn from_points(reference: Vec<V3>, moving: Vec<usize>, held: Vec<usize>, settings: MorphSettings) -> Result<Morpher, String> {
        if !(settings.radius.is_finite() && settings.radius > 0.0) {
            return Err("the morphing radius must be above zero".into());
        }
        let n = moving.len() + held.len();
        let reduce = n > settings.max_points;
        let mut m = Morpher { settings, reference, moving, held, active: vec![], poly: PolyBasis::new(&[]), lu: None, reduce };
        if !reduce {
            m.active = (0..n).collect();
            m.factor()?;
        }
        Ok(m)
    }

    fn control(&self, k: usize) -> usize {
        if k < self.moving.len() {
            self.moving[k]
        } else {
            self.held[k - self.moving.len()]
        }
    }

    fn centres(&self) -> Vec<V3> {
        self.active.iter().map(|&k| self.reference[self.control(k)]).collect()
    }

    fn factor(&mut self) -> Result<(), String> {
        let c = self.centres();
        self.poly = PolyBasis::new(&c);
        let (n, m) = (c.len(), self.poly.len());
        let size = n + m;
        let r = self.settings.radius;
        let mut a = vec![0.0; size * size];
        for i in 0..n {
            for j in 0..n {
                a[i * size + j] = wendland_c2(d2(c[i], c[j]).sqrt() / r);
            }
            for (t, v) in self.poly.eval(c[i]).into_iter().enumerate() {
                a[i * size + n + t] = v;
                a[(n + t) * size + i] = v;
            }
        }
        self.lu = Some(Lu::new(size, a).map_err(|e| format!("the morphing system cannot be solved ({e}); two boundary points may be at the same place"))?);
        Ok(())
    }

    /// Given displacements of the control points (in `active` order), the coefficients.
    fn coefficients(&self, values: &[V3]) -> [Vec<f64>; 3] {
        let lu = self.lu.as_ref().expect("factorised");
        let m = self.poly.len();
        std::array::from_fn(|c| {
            let mut b: Vec<f64> = values.iter().map(|v| v[c]).collect();
            b.extend(std::iter::repeat_n(0.0, m));
            lu.solve(&b)
        })
    }

    fn evaluate(&self, centres: &[V3], coef: &[Vec<f64>; 3], x: V3) -> V3 {
        let n = centres.len();
        let r = self.settings.radius;
        let r2 = r * r;
        let mut out = [0.0; 3];
        for (j, &c) in centres.iter().enumerate() {
            let dd = d2(x, c);
            if dd < r2 {
                let phi = wendland_c2(dd.sqrt() / r);
                for k in 0..3 {
                    out[k] += coef[k][j] * phi;
                }
            }
        }
        let p = self.poly.eval(x);
        for k in 0..3 {
            for (t, v) in p.iter().enumerate() {
                out[k] += coef[k][n + t] * v;
            }
        }
        out
    }

    /// The displacement each control point must take: the given ones of the moving points, zero
    /// for the held ones.
    fn target(&self, k: usize, moving_disp: &[V3]) -> V3 {
        if k < self.moving.len() {
            moving_disp[k]
        } else {
            [0.0; 3]
        }
    }

    /// Greedy selection of the control points for this displacement.
    fn select(&mut self, moving_disp: &[V3]) -> Result<(), String> {
        let n = self.moving.len() + self.held.len();
        let scale = moving_disp.iter().map(|d| d2(*d, [0.0; 3]).sqrt()).fold(0.0, f64::max);
        // start: spread-out points (farthest-point sampling), moving and held alike
        let start = 8.min(n);
        let mut active = vec![0usize];
        let mut dist: Vec<f64> = (0..n).map(|k| d2(self.reference[self.control(k)], self.reference[self.control(0)])).collect();
        while active.len() < start {
            let far = (0..n).max_by(|&a, &b| dist[a].total_cmp(&dist[b])).unwrap();
            active.push(far);
            let p = self.reference[self.control(far)];
            for k in 0..n {
                dist[k] = dist[k].min(d2(self.reference[self.control(k)], p));
            }
        }
        loop {
            self.active = active.clone();
            self.factor()?;
            if active.len() >= self.settings.max_points.min(n) || scale == 0.0 {
                return Ok(());
            }
            let centres = self.centres();
            let values: Vec<V3> = active.iter().map(|&k| self.target(k, moving_disp)).collect();
            let coef = self.coefficients(&values);
            let mut err: Vec<(f64, usize)> = (0..n)
                .map(|k| {
                    let s = self.evaluate(&centres, &coef, self.reference[self.control(k)]);
                    (d2(s, self.target(k, moving_disp)).sqrt(), k)
                })
                .collect();
            let worst = err.iter().fold(0.0f64, |m, e| m.max(e.0));
            if worst <= self.settings.tolerance * scale {
                return Ok(());
            }
            // add the worst tenth (at least one), up to the budget
            err.sort_by(|a, b| b.0.total_cmp(&a.0));
            let add = (active.len() / 10).max(1).min(self.settings.max_points - active.len());
            let have: std::collections::HashSet<usize> = active.iter().copied().collect();
            let before = active.len();
            active.extend(err.iter().filter(|e| !have.contains(&e.1) && e.0 > self.settings.tolerance * scale).take(add).map(|e| e.1));
            if active.len() == before {
                return Ok(());
            }
        }
    }

    /// Displacements of all mesh points for displacements `moving_disp` of the moving points (in
    /// the order of [`Morpher::moving`]).
    pub fn displacements(&mut self, moving_disp: &[V3]) -> Result<Vec<V3>, String> {
        assert_eq!(moving_disp.len(), self.moving.len());
        if self.reduce {
            let scale = moving_disp.iter().map(|d| d2(*d, [0.0; 3]).sqrt()).fold(0.0, f64::max);
            let fresh = self.lu.is_none() && scale > 0.0;
            if fresh {
                self.select(moving_disp)?;
            } else if self.lu.is_some() && scale > 0.0 {
                // picked again when the subset misses this displacement badly
                let centres = self.centres();
                let values: Vec<V3> = self.active.iter().map(|&k| self.target(k, moving_disp)).collect();
                let coef = self.coefficients(&values);
                let worst = (0..self.moving.len()).map(|k| d2(self.evaluate(&centres, &coef, self.reference[self.moving[k]]), moving_disp[k]).sqrt()).fold(0.0, f64::max);
                if worst > 10.0 * self.settings.tolerance * scale {
                    self.select(moving_disp)?;
                }
            } else if scale == 0.0 {
                return Ok(vec![[0.0; 3]; self.reference.len()]);
            }
        }
        let centres = self.centres();
        let values: Vec<V3> = self.active.iter().map(|&k| self.target(k, moving_disp)).collect();
        let coef = self.coefficients(&values);
        let mut out: Vec<V3> = self.reference.iter().map(|&x| self.evaluate(&centres, &coef, x)).collect();
        // control points take their values exactly (the moving surface must sit where the
        // structure puts it; held boundaries stay)
        for (k, &i) in self.moving.iter().enumerate() {
            out[i] = moving_disp[k];
        }
        for &i in &self.held {
            out[i] = [0.0; 3];
        }
        Ok(out)
    }
}

/// The automatic support radius: three times the size (bounding-box diagonal) of the moving
/// surfaces, so the mesh deforms smoothly over a region larger than the structure.
pub fn auto_radius(points: &[V3]) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in points {
        for i in 0..3 {
            lo[i] = lo[i].min(p[i]);
            hi[i] = hi[i].max(p[i]);
        }
    }
    let diag = d2(lo, hi).sqrt();
    3.0 * if diag.is_finite() && diag > 0.0 { diag } else { 1.0 }
}

/// The cell whose volume is smallest relative to its volume as built, with that ratio; an error
/// naming the cell when a cell has folded (zero or negative volume).
pub fn check_volumes(mesh: &PolyMesh, reference_volumes: &[f64]) -> Result<(usize, f64), (usize, f64)> {
    let vol = mesh.cell_volumes();
    let mut worst = (0usize, f64::INFINITY);
    for (c, (&v, &v0)) in vol.iter().zip(reference_volumes).enumerate() {
        let ratio = v / v0;
        if ratio < worst.1 {
            worst = (c, ratio);
        }
    }
    if worst.1 <= 1e-9 || !worst.1.is_finite() {
        Err(worst)
    } else {
        Ok(worst)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// A 2D channel 1 × 0.5 (one cell thick) with a thin flap sticking up from the floor: the
    /// floor cells under the flap are removed by giving the flap its own patch on a slit. Here
    /// simpler: a block whose inner patch "Flap" is the bottom wall between x = 0.4 and 0.6.
    fn channel() -> PolyMesh {
        let m = BlockMesh::new_2d(30, 15, [0.0, 0.0], [1.0, 0.5], 0.05).side(2, "floor", PatchKind::Wall).side(3, "top", PatchKind::Wall).build().unwrap();
        m.split_patch("floor", "Flap", |c| c[0] > 0.3 && c[0] < 0.7).unwrap()
    }

    #[test]
    fn morphing_keeps_cells_positive_and_moves_rigidly_when_everything_does() {
        let mesh = channel();
        let set = MorphSettings { radius: 0.6, max_points: 2000, tolerance: 1e-3 };
        let mut m = Morpher::new(&mesh, &["Flap".to_string()], set).unwrap();
        // the flap bulges up by up to 0.1 (a fifth of the channel height)
        let disp: Vec<V3> = m
            .moving
            .iter()
            .map(|&i| {
                let x = mesh.points()[i][0];
                [0.0, 0.1 * (std::f64::consts::PI * (x - 0.3) / 0.4).sin().max(0.0), 0.0]
            })
            .collect();
        let d = m.displacements(&disp).unwrap();
        let moved: Vec<V3> = mesh.points().iter().zip(&d).map(|(p, u)| [p[0] + u[0], p[1] + u[1], p[2] + u[2]]).collect();
        let mut after = mesh.clone();
        after.set_points(moved);
        let (_, ratio) = check_volumes(&after, mesh.cell_volumes()).expect("no folded cell");
        assert!(ratio > 0.3, "smallest volume ratio {ratio}");
        // the 2D mesh stays 2D: nothing moves out of its plane
        assert!(d.iter().all(|u| u[2].abs() < 1e-14));
        // all boundary points translate together: the whole mesh translates exactly
        let all: Vec<usize> = (0..mesh.n_points()).collect();
        let bnd: Vec<usize> = all.iter().copied().filter(|i| m.moving.contains(i) || m.held.contains(i)).collect();
        let mut t = Morpher::from_points(mesh.points().to_vec(), bnd.clone(), vec![], set).unwrap();
        let shift = [0.013, -0.027, 0.0];
        let d = t.displacements(&vec![shift; bnd.len()]).unwrap();
        for u in &d {
            for i in 0..3 {
                assert!((u[i] - shift[i]).abs() < 1e-12, "{u:?}");
            }
        }
    }

    #[test]
    fn greedy_reduction_stays_accurate() {
        let mesh = channel();
        let full = MorphSettings { radius: 0.6, max_points: 5000, tolerance: 1e-4 };
        let few = MorphSettings { max_points: 60, ..full };
        let mut a = Morpher::new(&mesh, &["Flap".to_string()], full).unwrap();
        let mut b = Morpher::new(&mesh, &["Flap".to_string()], few).unwrap();
        let disp: Vec<V3> = a.moving.iter().map(|&i| [0.02 * mesh.points()[i][0], 0.05, 0.0]).collect();
        let da = a.displacements(&disp).unwrap();
        let db = b.displacements(&disp).unwrap();
        assert!(b.active.len() <= 60 && b.active.len() < a.active.len());
        let worst = da.iter().zip(&db).map(|(x, y)| d2(*x, *y).sqrt()).fold(0.0, f64::max);
        assert!(worst < 0.01, "the reduced morph differs by {worst}");
    }
}
