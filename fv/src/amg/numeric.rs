//! The values of the hierarchy for one matrix: Galerkin sums in 64 bits, stored in the working
//! precision, and the dense Cholesky factor of the coarsest level.

use super::setup::{sum_values, Structure, Vals};
use super::Real;
use crate::matrix::LduMatrix;

pub(crate) struct LevelN<T> {
    /// Off-diagonal entries, in the order of the level's pattern.
    pub val: Vec<T>,
    /// Row sums `e_i = a_ii + Σ_j a_ij`, and the inverse diagonal `1 / a_ii` (0 where the
    /// diagonal is not positive). Rows are evaluated as `e_i x_i + Σ_j a_ij (x_j − x_i)`.
    pub excess: Vec<T>,
    pub invd: Vec<T>,
    /// The same values in colour order ([`super::setup::ColourRows`]): the entries, and per row
    /// its row sum and inverse diagonal.
    pub cval: Vec<T>,
    pub cexcess: Vec<T>,
    pub cinvd: Vec<T>,
}

impl<T> Default for LevelN<T> {
    fn default() -> Self {
        LevelN { val: Vec::new(), excess: Vec::new(), invd: Vec::new(), cval: Vec::new(), cexcess: Vec::new(), cinvd: Vec::new() }
    }
}

pub(crate) struct Numeric<T> {
    pub levels: Vec<LevelN<T>>,
    /// The Cholesky factor of the coarsest matrix (row-major, lower triangle), when it exists.
    pub chol: Option<Vec<f64>>,
}

impl<T> Default for Numeric<T> {
    fn default() -> Self {
        Numeric { levels: Vec::new(), chol: None }
    }
}

/// Fill `num` with the values for `a`. False when a coarse row has no positive diagonal.
pub(crate) fn fill<T: Real>(s: &Structure, a: &LduMatrix, num: &mut Numeric<T>) -> bool {
    let nl = s.levels.len();
    num.levels.resize_with(nl, Default::default);
    num.chol = None;
    let mut cur = s.values0(a);
    let mut ok = true;
    for l in 0..nl {
        let lv = &s.levels[l];
        ok &= store(&lv.pat.start, &cur, &mut num.levels[l]);
        colour_values(&s.crows[l], &lv.order, &mut num.levels[l]);
        match &lv.tr {
            Some(tr) => cur = sum_values(tr, &s.levels[l + 1].pat, &cur),
            None => {
                if s.direct {
                    num.chol = dense_factor(&lv.pat.start, &lv.pat.col, &cur);
                }
            }
        }
    }
    ok
}

/// The level's values in colour order (copies, so the same numbers).
fn colour_values<T: Real>(cr: &super::setup::ColourRows, order: &[u32], out: &mut LevelN<T>) {
    let val = &out.val;
    out.cval = crate::team::map(cr.slot.len(), 8192, |k| val[cr.slot[k] as usize]);
    out.cexcess = order.iter().map(|&i| out.excess[i as usize]).collect();
    out.cinvd = order.iter().map(|&i| out.invd[i as usize]).collect();
}

/// Convert level values; false when a row with a zero diagonal still couples to others.
fn store<T: Real>(start: &[usize], v: &Vals, out: &mut LevelN<T>) -> bool {
    let n = start.len() - 1;
    let off = v.off();
    out.val.clear();
    out.val.extend(crate::team::map(off.len(), 8192, |k| T::from_f64(off[k])));
    let pairs: Vec<(T, T, bool)> = crate::team::map(n, 2048, |i| {
        let d = v.diag()[i];
        let mut e = d;
        let mut any = false;
        for &x in &off[start[i]..start[i + 1]] {
            e += x;
            any |= x != 0.0;
        }
        let good = d > 0.0 && d.is_finite();
        (T::from_f64(e), T::from_f64(if good { 1.0 / d } else { 0.0 }), good || !any)
    });
    out.excess.clear();
    out.invd.clear();
    let mut ok = true;
    for (e, r, g) in pairs {
        out.excess.push(e);
        out.invd.push(r);
        ok &= g;
    }
    ok
}

/// The Cholesky factor of the coarsest level from its values in the slot layout of [`Vals`] (the
/// `nnz` off-diagonal entries, then the diagonal), which the GPU reads back from the device.
#[cfg(feature = "gpu")]
pub(crate) fn factor_coarsest(pat: &super::setup::Pattern, slots: Vec<f64>) -> Option<Vec<f64>> {
    let v = Vals { nnz: pat.nnz(), v: slots };
    dense_factor(&pat.start, &pat.col, &v)
}

/// The Cholesky factor of a dense row-major symmetric matrix (its lower triangle is used), or None when
/// it is not positive definite (see [`cholesky`]): for a coarsest matrix the GPU made in 32-bit numbers.
#[cfg(feature = "gpu")]
pub(crate) fn factor_dense(n: usize, a: Vec<f64>) -> Option<Vec<f64>> {
    cholesky(n, a)
}

/// The dense factor of the (small) coarsest matrix, or None when it is not positive definite.
fn dense_factor(start: &[usize], col: &[u32], v: &Vals) -> Option<Vec<f64>> {
    let n = start.len() - 1;
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        a[i * n + i] = v.diag()[i];
        for k in start[i]..start[i + 1] {
            a[i * n + col[k] as usize] += v.off()[k];
        }
    }
    cholesky(n, a)
}

/// Cholesky `A = L Lᵀ` of a row-major symmetric matrix (its lower triangle is used); L replaces
/// the lower triangle. None when a pivot is not positive (relative to its diagonal entry).
/// Every entry `L_ij = (a_ij − Σ_k L_ik L_jk) / L_jj` is one dot product summed in increasing
/// `k`, whatever the order the entries are made in: here row by row, [`ROWS`] rows at a time
/// against each earlier row, so that row is read once for all of them.
pub(crate) fn cholesky(n: usize, mut a: Vec<f64>) -> Option<Vec<f64>> {
    const ROWS: usize = 4;
    let d0: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    let mut i0 = 0;
    while i0 < n {
        let i1 = (i0 + ROWS).min(n);
        let (head, tail) = a.split_at_mut(i0 * n);
        // the entries of rows i0..i1 left of the block, against the finished rows above
        if i1 - i0 == ROWS {
            let (r0, rest) = tail.split_at_mut(n);
            let (r1, rest) = rest.split_at_mut(n);
            let (r2, r3) = rest.split_at_mut(n);
            for j in 0..i0 {
                let rj = &head[j * n..j * n + j];
                let (mut s0, mut s1, mut s2, mut s3) = (-0.0f64, -0.0f64, -0.0f64, -0.0f64);
                for k in 0..j {
                    let l = rj[k];
                    s0 += r0[k] * l;
                    s1 += r1[k] * l;
                    s2 += r2[k] * l;
                    s3 += r3[k] * l;
                }
                let d = head[j * n + j];
                r0[j] = (r0[j] - s0) / d;
                r1[j] = (r1[j] - s1) / d;
                r2[j] = (r2[j] - s2) / d;
                r3[j] = (r3[j] - s3) / d;
            }
        } else {
            for r in tail[..(i1 - i0) * n].chunks_mut(n) {
                for j in 0..i0 {
                    let rj = &head[j * n..j * n + j];
                    let dot: f64 = r[..j].iter().zip(rj).map(|(x, y)| x * y).sum();
                    r[j] = (r[j] - dot) / head[j * n + j];
                }
            }
        }
        // the block itself, row by row
        for i in i0..i1 {
            for j in i0..i {
                let dot: f64 = (0..j).map(|k| a[i * n + k] * a[j * n + k]).sum();
                a[i * n + j] = (a[i * n + j] - dot) / a[j * n + j];
            }
            let s = a[i * n + i] - a[i * n..i * n + i].iter().map(|x| x * x).sum::<f64>();
            if !s.is_finite() || s <= 1e-13 * d0[i].abs() || s <= 0.0 {
                return None;
            }
            a[i * n + i] = s.sqrt();
        }
        i0 = i1;
    }
    Some(a)
}

/// x = (L Lᵀ)⁻¹ b.
pub(crate) fn cholesky_solve(n: usize, l: &[f64], y: &mut [f64]) {
    for i in 0..n {
        let row = &l[i * n..i * n + i];
        let s: f64 = row.iter().zip(&y[..i]).map(|(a, b)| a * b).sum();
        y[i] = (y[i] - s) / l[i * n + i];
    }
    for i in (0..n).rev() {
        y[i] /= l[i * n + i];
        let xi = y[i];
        for (k, a) in l[i * n..i * n + i].iter().enumerate() {
            y[k] -= a * xi;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_solves_spd_and_rejects_singular() {
        let n = 5;
        // 1-D Laplacian with a pinned end: SPD
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            a[i * n + i] = if i == 0 { 3.0 } else { 2.0 };
            if i > 0 {
                a[i * n + i - 1] = -1.0;
                a[(i - 1) * n + i] = -1.0;
            }
        }
        a[(n - 1) * n + n - 1] = 1.0;
        a[0] = 2.0;
        let l = cholesky(n, a.clone()).expect("spd");
        let b = vec![1.0, 2.0, -1.0, 0.5, 3.0];
        let mut x = b.clone();
        cholesky_solve(n, &l, &mut x);
        for i in 0..n {
            let r: f64 = (0..n).map(|j| a[i * n + j] * x[j]).sum::<f64>() - b[i];
            assert!(r.abs() < 1e-12, "row {i}: {r}");
        }
        // the free-free Laplacian is singular
        a[0] = 1.0;
        assert!(cholesky(n, a).is_none());
    }

    /// The column-by-column Cholesky the row-blocked one replaced.
    fn cholesky_by_columns(n: usize, mut a: Vec<f64>) -> Option<Vec<f64>> {
        let d0: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
        for j in 0..n {
            let (head, tail) = a.split_at_mut((j + 1) * n);
            let rowj = &mut head[j * n..];
            let s = rowj[j] - rowj[..j].iter().map(|x| x * x).sum::<f64>();
            if !s.is_finite() || s <= 1e-13 * d0[j].abs() || s <= 0.0 {
                return None;
            }
            let d = s.sqrt();
            rowj[j] = d;
            let rowj: &[f64] = &rowj[..j];
            for row in tail.chunks_mut(n) {
                let dot: f64 = row[..j].iter().zip(rowj).map(|(x, y)| x * y).sum();
                row[j] = (row[j] - dot) / d;
            }
        }
        Some(a)
    }

    #[test]
    fn row_blocked_cholesky_is_the_column_one_to_the_bit() {
        for n in [1, 3, 4, 5, 8, 37, 500] {
            let mut a = vec![0.0; n * n];
            for i in 0..n {
                for j in 0..n {
                    a[i * n + j] = ((i * 7 + j * 13) % 11) as f64 * 0.01 / (1.0 + (i as f64 - j as f64).abs());
                }
            }
            for i in 0..n {
                for j in 0..i {
                    a[j * n + i] = a[i * n + j];
                }
                a[i * n + i] += 2.0 + (i % 3) as f64;
            }
            let x = cholesky(n, a.clone()).unwrap();
            let y = cholesky_by_columns(n, a.clone()).unwrap();
            assert!(x.iter().zip(&y).all(|(p, q)| p.to_bits() == q.to_bits()), "n = {n}");
            // and both refuse the same matrix
            let mut b = a.clone();
            b[(n - 1) * n + n - 1] = -1.0;
            assert_eq!(cholesky(n, b.clone()).is_none(), cholesky_by_columns(n, b).is_none());
        }
    }

    #[test]
    fn cholesky_parallel_and_sequential_agree() {
        let n = 700;
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                a[i * n + j] = 1.0 / (1.0 + (i as f64 - j as f64).abs());
            }
            a[i * n + i] += 1.0;
        }
        let one = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let four = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let l1 = one.install(|| cholesky(n, a.clone())).unwrap();
        let l4 = four.install(|| cholesky(n, a.clone())).unwrap();
        assert!(l1.iter().zip(&l4).all(|(x, y)| x.to_bits() == y.to_bits()));
    }
}
