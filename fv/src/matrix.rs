//! Sparse matrices stored face by face ("LDU" layout).
//!
//! A finite-volume matrix has one diagonal entry per cell and, for every internal face, one
//! entry coupling the owner to the neighbour (`upper`, in the owner's row) and one coupling the
//! neighbour to the owner (`lower`, in the neighbour's row). So the matrix needs no index arrays
//! of its own: the mesh's owner and neighbour lists are the sparsity pattern.
//!
//! The system is `A φ = source`.

use crate::FvMesh;

/// The size that a system is taken to have at least when its residual is measured ([`LduMatrix::norm_factor`]): one that is
/// smaller by far counts as solved. What an even flow, or one at rest, still has to solve gets smaller with every solve, and
/// below about 1e-155 its square is nought. The conjugate gradients then divided nought by nought, and a run stopped with
/// "the flow diverged" (0.13.0: air at 0.5 m/s through an empty channel, in its eighth time step).
pub const NOTHING: f64 = 1e-130;

#[derive(Clone, Debug)]
pub struct LduMatrix {
    pub diag: Vec<f64>,
    pub upper: Vec<f64>,
    pub lower: Vec<f64>,
    pub source: Vec<f64>,
}

impl LduMatrix {
    pub fn zeros(m: &FvMesh) -> LduMatrix {
        LduMatrix {
            diag: vec![0.0; m.n_cells()],
            upper: vec![0.0; m.n_internal()],
            lower: vec![0.0; m.n_internal()],
            source: vec![0.0; m.n_cells()],
        }
    }

    pub fn is_symmetric(&self) -> bool {
        self.upper
            .iter()
            .zip(&self.lower)
            .all(|(u, l)| (u - l).abs() <= 1e-14 * (u.abs() + l.abs()))
    }

    /// Add another matrix (same mesh) to this one.
    pub fn add(&mut self, o: &LduMatrix) {
        for (a, b) in self.diag.iter_mut().zip(&o.diag) {
            *a += b;
        }
        for (a, b) in self.upper.iter_mut().zip(&o.upper) {
            *a += b;
        }
        for (a, b) in self.lower.iter_mut().zip(&o.lower) {
            *a += b;
        }
        for (a, b) in self.source.iter_mut().zip(&o.source) {
            *a += b;
        }
    }

    /// y = A x. Each cell gathers from its own faces, so the loop runs in parallel without races.
    pub fn mul(&self, m: &FvMesh, x: &[f64], y: &mut [f64]) {
        let nbs = m.neighbours();
        const OWNER: u32 = crate::Neighbours::OWNER;
        crate::team::chunks_mut(y, crate::par::MIN_LEN, |k, ys| {
            let c0 = k * crate::par::MIN_LEN;
            for (j, yc) in ys.iter_mut().enumerate() {
                let c = c0 + j;
                let mut s = self.diag[c] * x[c];
                let (faces, other) = nbs.of(c);
                for (&f, &o) in faces.iter().zip(other) {
                    let v = if f & OWNER != 0 { self.upper[(f & !OWNER) as usize] } else { self.lower[f as usize] };
                    s += v * x[o as usize];
                }
                *yc = s;
            }
        });
    }

    /// r = source − A x.
    pub fn residual(&self, m: &FvMesh, x: &[f64]) -> Vec<f64> {
        let mut ax = vec![0.0; x.len()];
        self.mul(m, x, &mut ax);
        ax.iter().zip(&self.source).map(|(a, b)| b - a).collect()
    }

    /// Normalisation for residuals that makes them independent of the problem's scale:
    /// Σ (|A x − A x̄| + |b − A x̄|), with x̄ the mean of x, and [`NOTHING`] more. The same idea as in common CFD codes.
    pub fn norm_factor(&self, m: &FvMesh, x: &[f64]) -> f64 {
        let n = x.len() as f64;
        let mean = x.iter().sum::<f64>() / n;
        let mut ax = vec![0.0; x.len()];
        self.mul(m, x, &mut ax);
        let xbar = vec![mean; x.len()];
        let mut axbar = vec![0.0; x.len()];
        self.mul(m, &xbar, &mut axbar);
        ax.iter()
            .zip(&axbar)
            .zip(&self.source)
            .map(|((a, ab), b)| (a - ab).abs() + (b - ab).abs())
            .sum::<f64>()
            + NOTHING
    }

    /// Implicit under-relaxation with factor `alpha` (0 < alpha ≤ 1): makes the matrix at least
    /// diagonally equal and moves `(1 − alpha)/alpha · diag · x_old` to the source.
    pub fn relax(&mut self, m: &FvMesh, x_old: &[f64], alpha: f64) {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let mut sum_off = vec![0.0; self.diag.len()];
        for f in 0..m.n_internal() {
            sum_off[own[f]] += self.upper[f].abs();
            sum_off[nb[f]] += self.lower[f].abs();
        }
        for c in 0..self.diag.len() {
            let d0 = self.diag[c];
            let d = d0.abs().max(sum_off[c]) / alpha;
            self.source[c] += (d - d0) * x_old[c];
            self.diag[c] = d;
        }
    }

    /// Make the rows whose coefficient is over `limit` times `own`, the one they have without their
    /// sinks, count less where a solve measures its residual: the further over, the less. They are
    /// scaled down whole, so the solution is the same. A sink ε/k where k has run out makes a
    /// coefficient of 10¹⁶ times the others, and with a few of those the residual of all the other
    /// rows is lost in [`LduMatrix::norm_factor`]: the solve finds itself done before it starts.
    pub fn tame_rows(&mut self, m: &FvMesh, own: &[f64], limit: f64) {
        let mut scale = vec![1.0; self.diag.len()];
        let mut any = false;
        for (s, (d, o)) in scale.iter_mut().zip(self.diag.iter().zip(own)) {
            let over = d.abs() / (limit * o.abs());
            if over > 1.0 && over.is_finite() {
                *s = 1.0 / (over * over);
                any = true;
            }
        }
        if !any {
            return;
        }
        let (owner, nb) = (m.mesh.owner(), m.mesh.neighbour());
        for f in 0..m.n_internal() {
            self.upper[f] *= scale[owner[f]];
            self.lower[f] *= scale[nb[f]];
        }
        for (c, s) in scale.iter().enumerate() {
            self.diag[c] *= s;
            self.source[c] *= s;
        }
    }

    /// Hold the cells marked in `frozen` at their current values `x` (overset fringe and hole
    /// cells, which get their values from elsewhere): their rows become `diag · φ = diag · x`,
    /// and in the other rows the coupling to a frozen cell moves to the source as a known value.
    /// A symmetric matrix stays symmetric, so PCG still applies.
    pub fn freeze(&mut self, m: &FvMesh, frozen: &[bool], x: &[f64]) {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        for f in 0..m.n_internal() {
            let (o, n) = (own[f], nb[f]);
            match (frozen[o], frozen[n]) {
                (false, false) => continue,
                (false, true) => self.source[o] -= self.upper[f] * x[n],
                (true, false) => self.source[n] -= self.lower[f] * x[o],
                (true, true) => {}
            }
            self.upper[f] = 0.0;
            self.lower[f] = 0.0;
        }
        for c in 0..self.diag.len() {
            if frozen[c] {
                if self.diag[c] == 0.0 {
                    self.diag[c] = 1.0;
                }
                self.source[c] = self.diag[c] * x[c];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// Six cells in a row, each coupled to its neighbours, and a sink of 10¹⁴ in the third.
    #[test]
    fn a_tamed_row_keeps_its_solution_and_no_longer_hides_the_others() {
        let mesh = BlockMesh::new_2d(6, 1, [0.0, 0.0], [6.0, 1.0], 1.0);
        let mesh = (0..4).fold(mesh, |b, side| b.side(side, &format!("side{side}"), PatchKind::Patch)).build().unwrap();
        let m = FvMesh::new(mesh);
        let mut a = LduMatrix::zeros(&m);
        a.diag.fill(3.0);
        a.upper.fill(-1.0);
        a.lower.fill(-1.5);
        let own = a.diag.clone();
        a.diag[2] += 1e14;
        let x = [1.0, 2.0, 1e-14, 4.0, 5.0, 6.0];
        let mut b = vec![0.0; 6];
        a.mul(&m, &x, &mut b);
        a.source = b;
        let before = a.clone();
        let start = [1.0; 6];
        assert!(a.norm_factor(&m, &start) > 1e14);

        a.tame_rows(&m, &own, 1e3);
        let norm = a.norm_factor(&m, &start);
        assert!((a.diag[2] / (3e3 * 3e3 / 1e14) - 1.0).abs() < 1e-9 && norm < 1e2, "{} {norm}", a.diag[2]);
        assert!(a.residual(&m, &x).iter().all(|r| r.abs() < 1e-14), "{:?}", a.residual(&m, &x));
        for c in [0, 1, 3, 4, 5] {
            assert_eq!((a.diag[c], a.source[c]), (before.diag[c], before.source[c]));
        }
        // nothing over the limit, and a row without a coefficient of its own: not a bit changes
        for own in [own, vec![0.0; 6]] {
            let mut again = before.clone();
            again.tame_rows(&m, &own, 1e14);
            assert_eq!((again.diag, again.upper, again.lower, again.source), (before.diag.clone(), before.upper.clone(), before.lower.clone(), before.source.clone()));
        }
    }
}
