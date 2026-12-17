// SPDX-License-Identifier: AGPL-3.0-or-later
//! Symmetric sparse matrices in skyline (variable-band, "profile") storage with a direct
//! LDLᵀ factorisation, for the finite-element solid's stiffness and mass matrices.
//!
//! Column j keeps the entries from its first non-zero row `first[j]` down to the diagonal. The
//! factorisation A = Uᵀ D U (U unit upper triangular in the same profile) is the active-column
//! solution of Bathe (2014, Finite Element Procedures, 2nd ed., §8.2.2): fill-in stays inside
//! the profile, so no pivoting or reordering is needed for a positive definite matrix. A
//! symmetric indefinite matrix (a structure past a limit point) factorises as long as no pivot
//! vanishes.

/// A symmetric matrix in skyline storage.
#[derive(Clone, Debug)]
pub struct Skyline {
    pub n: usize,
    /// First stored row of each column.
    pub first: Vec<usize>,
    /// Start of each column in `data` (length n + 1).
    ptr: Vec<usize>,
    pub data: Vec<f64>,
    factored: bool,
}

impl Skyline {
    /// A zero matrix whose column j reaches up to row `first[j]` (≤ j).
    pub fn from_profile(first: Vec<usize>) -> Skyline {
        let n = first.len();
        let mut ptr = Vec::with_capacity(n + 1);
        let mut total = 0;
        for (j, &f) in first.iter().enumerate() {
            debug_assert!(f <= j);
            ptr.push(total);
            total += j - f + 1;
        }
        ptr.push(total);
        Skyline { n, first, ptr, data: vec![0.0; total], factored: false }
    }

    /// The same profile, all zero.
    pub fn zeros_like(&self) -> Skyline {
        Skyline { n: self.n, first: self.first.clone(), ptr: self.ptr.clone(), data: vec![0.0; self.data.len()], factored: false }
    }

    pub fn is_factored(&self) -> bool {
        self.factored
    }

    /// Stored entries.
    pub fn len(&self) -> usize {
        self.data.len()
    }

    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    #[inline]
    fn at(&self, i: usize, j: usize) -> usize {
        self.ptr[j] + (i - self.first[j])
    }

    /// Add `v` to the entry (i, j) (and so to (j, i)).
    #[inline]
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        let (r, c) = if i <= j { (i, j) } else { (j, i) };
        debug_assert!(r >= self.first[c], "entry ({r},{c}) is outside the profile");
        let k = self.at(r, c);
        self.data[k] += v;
    }

    pub fn get(&self, i: usize, j: usize) -> f64 {
        let (r, c) = if i <= j { (i, j) } else { (j, i) };
        if r < self.first[c] {
            0.0
        } else {
            self.data[self.at(r, c)]
        }
    }

    /// self += a · other (same profile).
    pub fn axpy(&mut self, a: f64, other: &Skyline) {
        assert_eq!(self.data.len(), other.data.len());
        for (x, y) in self.data.iter_mut().zip(&other.data) {
            *x += a * y;
        }
    }

    pub fn scale(&mut self, a: f64) {
        for x in self.data.iter_mut() {
            *x *= a;
        }
    }

    /// y = A x (not factored).
    pub fn mul(&self, x: &[f64]) -> Vec<f64> {
        assert!(!self.factored);
        let mut y = vec![0.0; self.n];
        for j in 0..self.n {
            let f = self.first[j];
            let p = self.ptr[j];
            let mut s = 0.0;
            for i in f..j {
                let a = self.data[p + i - f];
                y[i] += a * x[j];
                s += a * x[i];
            }
            y[j] += s + self.data[p + j - f] * x[j];
        }
        y
    }

    /// Factorise in place, A = Uᵀ D U.
    pub fn factor(&mut self) -> Result<(), String> {
        assert!(!self.factored);
        let n = self.n;
        let big = (0..n).map(|j| self.data[self.ptr[j + 1] - 1].abs()).fold(0.0, f64::max).max(1e-300);
        for j in 0..n {
            let mj = self.first[j];
            let pj = self.ptr[j];
            // g_ij = a_ij − Σ_{k<i} U_ki g_kj
            for i in mj + 1..j {
                let mi = self.first[i];
                let k0 = mi.max(mj);
                let pi = self.ptr[i];
                let mut s = 0.0;
                for k in k0..i {
                    s += self.data[pi + k - mi] * self.data[pj + k - mj];
                }
                self.data[pj + i - mj] -= s;
            }
            // U_ij = g_ij / d_i, d_j = a_jj − Σ U_ij g_ij
            let mut d = self.data[pj + j - mj];
            for i in mj..j {
                let g = self.data[pj + i - mj];
                let u = g / self.data[self.ptr[i + 1] - 1];
                d -= u * g;
                self.data[pj + i - mj] = u;
            }
            if d.is_nan() || d.abs() <= 1e-13 * big || !d.is_finite() {
                return Err(format!("the stiffness matrix is singular at equation {j} of {n}: the solid is not held in place (clamp a side), or it has buckled"));
            }
            self.data[pj + j - mj] = d;
        }
        self.factored = true;
        Ok(())
    }

    /// Solve A x = b with the factors.
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        assert!(self.factored);
        let n = self.n;
        let mut x = b.to_vec();
        // Uᵀ y = b
        for j in 0..n {
            let mj = self.first[j];
            let pj = self.ptr[j];
            let mut s = 0.0;
            for i in mj..j {
                s += self.data[pj + i - mj] * x[i];
            }
            x[j] -= s;
        }
        // D z = y
        for j in 0..n {
            x[j] /= self.data[self.ptr[j + 1] - 1];
        }
        // U x = z
        for j in (0..n).rev() {
            let mj = self.first[j];
            let pj = self.ptr[j];
            let xj = x[j];
            for i in mj..j {
                x[i] -= self.data[pj + i - mj] * xj;
            }
        }
        x
    }

    /// Number of negative pivots of the factors (the eigenvalues of A below zero, by Sylvester's
    /// law of inertia).
    pub fn negative_pivots(&self) -> usize {
        assert!(self.factored);
        (0..self.n).filter(|&j| self.data[self.ptr[j + 1] - 1] < 0.0).count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factor_and_solve_a_banded_system() {
        // tridiagonal 2, −1 (second difference) plus a long reach in the last column
        let n: usize = 8;
        let mut first: Vec<usize> = (0..n).map(|j| j.saturating_sub(1)).collect();
        first[n - 1] = 2;
        let mut a = Skyline::from_profile(first);
        for j in 0..n {
            a.add(j, j, 2.0 + 0.1 * j as f64);
            if j > 0 {
                a.add(j - 1, j, -1.0);
            }
        }
        a.add(2, n - 1, 0.3);
        let x0: Vec<f64> = (0..n).map(|i| (i as f64 * 0.7).sin() + 1.0).collect();
        let b = a.mul(&x0);
        // dense check of the product
        let mut dense = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                dense[i] += a.get(i, j) * x0[j];
            }
        }
        for i in 0..n {
            assert!((dense[i] - b[i]).abs() < 1e-14);
        }
        let mut f = a.clone();
        f.factor().unwrap();
        let x = f.solve(&b);
        for i in 0..n {
            assert!((x[i] - x0[i]).abs() < 1e-12, "{i}: {} vs {}", x[i], x0[i]);
        }
        assert_eq!(f.negative_pivots(), 0);
    }

    #[test]
    fn a_singular_matrix_is_refused() {
        let mut a = Skyline::from_profile(vec![0, 0]);
        a.add(0, 0, 1.0);
        a.add(0, 1, 1.0);
        a.add(1, 1, 1.0);
        assert!(a.factor().unwrap_err().contains("singular"));
    }
}
