// SPDX-License-Identifier: AGPL-3.0-or-later
//! Small dense linear algebra for the structural models, the interface transfer and the
//! coupling: LU with partial pivoting, Cholesky, the symmetric (cyclic Jacobi) and generalised
//! eigenproblems, and a filtered least-squares solve by modified Gram–Schmidt.
//!
//! Matrices are row-major `Vec<f64>` of size n × n. The systems here are small (a beam of a few
//! dozen elements, a stencil of a few dozen nodes, a few hundred morphing centres), so dense
//! direct methods are the simple and robust choice (Golub & Van Loan, Matrix Computations, 4th
//! ed., 2013: §3.4 LU with partial pivoting, §4.2 Cholesky, §8.5 Jacobi methods, §5.2 QR).

/// An LU factorisation with partial pivoting, P A = L U.
#[derive(Clone, Debug)]
pub struct Lu {
    n: usize,
    lu: Vec<f64>,
    piv: Vec<usize>,
}

impl Lu {
    /// Factorise the n × n matrix `a` (row-major). Fails on a singular matrix.
    pub fn new(n: usize, mut a: Vec<f64>) -> Result<Lu, String> {
        assert_eq!(a.len(), n * n);
        let mut piv: Vec<usize> = (0..n).collect();
        let scale = a.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
        for k in 0..n {
            let (mut p, mut big) = (k, a[k * n + k].abs());
            for i in k + 1..n {
                let v = a[i * n + k].abs();
                if v > big {
                    big = v;
                    p = i;
                }
            }
            if big <= 1e-14 * scale {
                return Err(format!("the matrix is singular (pivot {k} of {n} is zero)"));
            }
            if p != k {
                for j in 0..n {
                    a.swap(k * n + j, p * n + j);
                }
                piv.swap(k, p);
            }
            let d = a[k * n + k];
            for i in k + 1..n {
                let f = a[i * n + k] / d;
                a[i * n + k] = f;
                if f != 0.0 {
                    for j in k + 1..n {
                        a[i * n + j] -= f * a[k * n + j];
                    }
                }
            }
        }
        Ok(Lu { n, lu: a, piv })
    }

    pub fn n(&self) -> usize {
        self.n
    }

    /// Solve A x = b; returns x.
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut x: Vec<f64> = self.piv.iter().map(|&p| b[p]).collect();
        for i in 0..n {
            let mut s = x[i];
            for j in 0..i {
                s -= self.lu[i * n + j] * x[j];
            }
            x[i] = s;
        }
        for i in (0..n).rev() {
            let mut s = x[i];
            for j in i + 1..n {
                s -= self.lu[i * n + j] * x[j];
            }
            x[i] = s / self.lu[i * n + i];
        }
        x
    }
}

/// Cholesky factor L (lower, row-major) of a symmetric positive definite matrix, A = L Lᵀ.
pub fn cholesky(n: usize, a: &[f64]) -> Result<Vec<f64>, String> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if s <= 0.0 {
                    return Err(format!("the matrix is not positive definite (row {i})"));
                }
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    Ok(l)
}

/// Eigenvalues (ascending) and eigenvectors (columns of the returned row-major matrix) of a
/// symmetric matrix, by cyclic Jacobi rotations.
pub fn sym_eigen(n: usize, a: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut a = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j))).map(|(i, j)| a[i * n + j] * a[i * n + j]).sum();
        let diag: f64 = (0..n).map(|i| a[i * n + i] * a[i * n + i]).sum();
        if off <= 1e-30 * diag.max(1e-300) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq.abs() <= 1e-300 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k * n + p], a[k * n + q]);
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p * n + k], a[q * n + k]);
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[k * n + p], v[k * n + q]);
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| a[i * n + i].total_cmp(&a[j * n + j]));
    let vals = order.iter().map(|&i| a[i * n + i]).collect();
    let mut vecs = vec![0.0; n * n];
    for (new, &old) in order.iter().enumerate() {
        for k in 0..n {
            vecs[k * n + new] = v[k * n + old];
        }
    }
    (vals, vecs)
}

/// The generalised eigenproblem K φ = λ M φ with K symmetric and M symmetric positive
/// definite: eigenvalues ascending and mass-normalised eigenvectors (φᵀ M φ = 1) as the columns
/// of the returned row-major matrix. Reduced to a standard problem through M = L Lᵀ.
pub fn gen_eigen(n: usize, k: &[f64], m: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String> {
    let l = cholesky(n, m)?;
    // C = L⁻¹ K L⁻ᵀ: first X = L⁻¹ K (columns), then C = X L⁻ᵀ = (L⁻¹ Xᵀ)ᵀ
    let fwd = |b: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0; n];
        for i in 0..n {
            let mut s = b[i];
            for j in 0..i {
                s -= l[i * n + j] * y[j];
            }
            y[i] = s / l[i * n + i];
        }
        y
    };
    let mut x = vec![0.0; n * n];
    for j in 0..n {
        let col: Vec<f64> = (0..n).map(|i| k[i * n + j]).collect();
        let y = fwd(&col);
        for i in 0..n {
            x[i * n + j] = y[i];
        }
    }
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        let row: Vec<f64> = (0..n).map(|j| x[i * n + j]).collect();
        let y = fwd(&row);
        for j in 0..n {
            c[i * n + j] = y[j];
        }
    }
    // symmetrise against round-off
    for i in 0..n {
        for j in i + 1..n {
            let s = 0.5 * (c[i * n + j] + c[j * n + i]);
            c[i * n + j] = s;
            c[j * n + i] = s;
        }
    }
    let (vals, y) = sym_eigen(n, &c);
    // φ = L⁻ᵀ y
    let mut phi = vec![0.0; n * n];
    for col in 0..n {
        let mut z = vec![0.0; n];
        for i in (0..n).rev() {
            let mut s = y[i * n + col];
            for j in i + 1..n {
                s -= l[j * n + i] * z[j];
            }
            z[i] = s / l[i * n + i];
        }
        for i in 0..n {
            phi[i * n + col] = z[i];
        }
    }
    Ok((vals, phi))
}

/// Least squares min ‖Σ c_j a_j − b‖ over the columns `cols` (each of length m), by modified
/// Gram–Schmidt with one re-orthogonalisation. Columns that add less than `eps` of their own
/// length to the span of the columns before them are dropped (their coefficient is zero): the
/// filtering that keeps quasi-Newton updates well posed (Haelterman et al. 2016, Computers &
/// Structures 171, QR1 filter). Returns the coefficients and which columns were kept.
pub fn least_squares(cols: &[Vec<f64>], b: &[f64], eps: f64) -> (Vec<f64>, Vec<bool>) {
    let m = b.len();
    let mut q: Vec<Vec<f64>> = vec![];
    let mut r: Vec<Vec<f64>> = vec![]; // r[k] = coefficients of kept column k against q[0..=k]
    let mut kept = vec![false; cols.len()];
    let mut kept_idx = vec![];
    for (j, a) in cols.iter().enumerate() {
        assert_eq!(a.len(), m);
        let norm0 = dot(a, a).sqrt();
        if norm0 <= 1e-300 {
            continue;
        }
        let mut v = a.clone();
        let mut coef = vec![0.0; q.len() + 1];
        for _pass in 0..2 {
            for (i, qi) in q.iter().enumerate() {
                let h = dot(qi, &v);
                coef[i] += h;
                for (vk, qk) in v.iter_mut().zip(qi) {
                    *vk -= h * qk;
                }
            }
        }
        let nv = dot(&v, &v).sqrt();
        if nv < eps * norm0 {
            continue;
        }
        coef[q.len()] = nv;
        q.push(v.iter().map(|x| x / nv).collect());
        r.push(coef);
        kept[j] = true;
        kept_idx.push(j);
    }
    let n = q.len();
    let qb: Vec<f64> = q.iter().map(|qi| dot(qi, b)).collect();
    // back substitution R c = Qᵀ b, R upper triangular with R[i][k] = r[k][i]
    let mut c = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = qb[i];
        for k in i + 1..n {
            s -= r[k][i] * c[k];
        }
        c[i] = s / r[i][i];
    }
    let mut out = vec![0.0; cols.len()];
    for (k, &j) in kept_idx.iter().enumerate() {
        out[j] = c[k];
    }
    (out, kept)
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// y = A x for a row-major n × n matrix.
pub fn matvec(n: usize, a: &[f64], x: &[f64]) -> Vec<f64> {
    (0..n).map(|i| (0..n).map(|j| a[i * n + j] * x[j]).sum()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lu_solves_and_detects_singular() {
        let a = vec![0.0, 2.0, 1.0, 1.0, 1.0, 0.0, 3.0, 0.0, 1.0];
        let lu = Lu::new(3, a.clone()).unwrap();
        let x = lu.solve(&[3.0, 2.0, 4.0]);
        let ax = matvec(3, &a, &x);
        for (u, v) in ax.iter().zip([3.0, 2.0, 4.0]) {
            assert!((u - v).abs() < 1e-12);
        }
        assert!(Lu::new(2, vec![1.0, 2.0, 2.0, 4.0]).is_err());
    }

    #[test]
    fn generalised_eigen_of_two_masses() {
        // two equal masses between three equal springs: ω² = k/m and 3k/m
        let (k, m) = (vec![2.0, -1.0, -1.0, 2.0], vec![1.0, 0.0, 0.0, 1.0]);
        let (vals, phi) = gen_eigen(2, &k, &m).unwrap();
        assert!((vals[0] - 1.0).abs() < 1e-12 && (vals[1] - 3.0).abs() < 1e-12, "{vals:?}");
        // in phase, mass-normalised
        assert!((phi[0] - phi[2]).abs() < 1e-12 && (phi[0] * phi[0] + phi[2] * phi[2] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn least_squares_drops_dependent_columns() {
        let cols = vec![vec![1.0, 0.0, 0.0], vec![2.0, 0.0, 0.0], vec![0.0, 1.0, 0.0]];
        let (c, kept) = least_squares(&cols, &[3.0, 4.0, 5.0], 1e-10);
        assert_eq!(kept, vec![true, false, true]);
        assert!((c[0] - 3.0).abs() < 1e-12 && c[1] == 0.0 && (c[2] - 4.0).abs() < 1e-12);
    }
}
