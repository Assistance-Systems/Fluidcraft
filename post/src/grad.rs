// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cell gradients of cell values, for the derived fields (vorticity, Q-criterion, ...) and for
//! `grad(...)` in field functions.
//!
//! * Lattice zones: central differences; one-sided differences at the edges of the lattice and next
//!   to cells that are not drawn (solid, hole). In a gap one cell wide (no drawn neighbour along an
//!   axis) least squares over the 26 cells around gives that derivative. No derivative across a
//!   lattice one cell thick.
//! * Polyhedral zones: least squares over the face neighbours, weighted by 1/distance². It is exact
//!   for linear fields on any cell shape, skewed or not, where Green-Gauss with linearly interpolated
//!   face values is not: it needs skewness corrections, and with the owner value on boundary faces
//!   (a snapshot has no boundary values) it is wrong by half at the boundary even on a uniform mesh.
//!   Boundary faces add nothing to the least squares, so the neighbours inside fix the gradient. A
//!   cell whose face neighbours do not reach all three directions (a corner tetrahedron, a cell next
//!   to a hole) uses the cells that share a point with it instead. On a 2D mesh (one cell thick
//!   between `Empty` patches) nothing varies across the thickness: the derivatives are in its plane.
//!   A direction no neighbour reaches gets no derivative, nor does the one across a plate one cell
//!   thick, whose cells lie in a plane but for a hair.
//!
//! A scalar (1 value per cell) gives a vector (∂φ/∂x, ∂φ/∂y, ∂φ/∂z); a vector (3 values per cell)
//! gives a tensor with G[i][j] = ∂u_i/∂x_j, row-major. Derivatives are along the global axes: in a
//! zone placed by a rotation they are rotated with the zone (vector components are taken to be
//! global already). Cells that are not drawn get NaN.

use crate::data::{Zone, ZoneMesh};
use fluidcraft_case::motion::rotate;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use std::collections::HashMap;

/// Fewest cells per parallel task.
const MIN_LEN: usize = 512;

/// The gradient of `values` (`n` = 1 or 3 values per cell) in every cell of `zone`: `3 n` values
/// per cell (see the module docs for the layout).
pub fn gradient(zone: &Zone, values: &[f64], n: usize) -> Vec<f64> {
    map_gradient(zone, values, n, 3 * n, |_, g, out| out.copy_from_slice(g))
}

/// The gradient of `values` in every drawn cell `c`, handed to `f(c, gradient, out)`, which writes
/// the `out_n` values of cell `c`; cells that are not drawn get NaN. Derived fields use this to
/// make one number per cell without storing the whole gradient tensor.
pub fn map_gradient<F>(zone: &Zone, values: &[f64], n: usize, out_n: usize, f: F) -> Vec<f64>
where
    F: Fn(usize, &[f64], &mut [f64]) + Sync,
{
    assert!(n == 1 || n == 3, "gradients are of scalars (n = 1) and vectors (n = 3), not n = {n}");
    let nc = zone.n_cells();
    assert_eq!(values.len(), nc * n, "{n} values per cell expected");
    let rot = rotation(zone);
    let finish = |c: usize, g: &mut [f64; 9], out: &mut [f64]| {
        if let Some(r) = &rot {
            rotate_rows(r, g, n);
        }
        f(c, &g[..3 * n], out);
    };
    let mut out = vec![f64::NAN; nc * out_n];
    match &zone.mesh {
        ZoneMesh::Lattice { dims, spacing, .. } => {
            out.par_chunks_mut(out_n).enumerate().with_min_len(MIN_LEN).for_each(|(c, o)| {
                if zone.drawn(c) {
                    let mut g = [0.0; 9];
                    lattice_cell(zone, *dims, *spacing, values, n, c, &mut g);
                    finish(c, &mut g, o);
                }
            });
        }
        ZoneMesh::Poly(mesh) => poly(zone, mesh, values, n, out_n, &mut out, &finish),
    }
    out
}

/// Central differences, one-sided next to the edge and to cells that are not drawn. Along an axis
/// with no drawn neighbour at all (a gap one cell wide between the edge or a body and a body), the
/// derivative comes from least squares over the 26 cells around, which reach that direction
/// diagonally; when none of them does either, it is zero.
fn lattice_cell(zone: &Zone, dims: [usize; 3], h: f64, v: &[f64], n: usize, c: usize, g: &mut [f64; 9]) {
    let at = [c % dims[0], (c / dims[0]) % dims[1], c / (dims[0] * dims[1])];
    let stride = [1, dims[0], dims[0] * dims[1]];
    let mut missing = [false; 3];
    for a in 0..3 {
        let lo = (at[a] > 0 && zone.drawn(c - stride[a])).then(|| c - stride[a]);
        let hi = (at[a] + 1 < dims[a] && zone.drawn(c + stride[a])).then(|| c + stride[a]);
        let (plus, minus, d) = match (lo, hi) {
            (Some(l), Some(u)) => (u, l, 2.0 * h),
            (None, Some(u)) => (u, c, h),
            (Some(l), None) => (c, l, h),
            (None, None) => {
                missing[a] = dims[a] > 1;
                continue;
            }
        };
        for k in 0..n {
            g[3 * k + a] = (v[plus * n + k] - v[minus * n + k]) / d;
        }
    }
    if !missing.contains(&true) {
        return;
    }
    let mut s = Lsq::default();
    let near = |a: usize| (at[a].saturating_sub(1))..=(at[a] + 1).min(dims[a] - 1);
    for k in near(2) {
        for j in near(1) {
            for i in near(0) {
                let o = i + dims[0] * (j + dims[1] * k);
                if o != c && zone.drawn(o) {
                    let d = [i as f64 - at[0] as f64, j as f64 - at[1] as f64, k as f64 - at[2] as f64].map(|x| x * h);
                    s.add([0.0; 3], d, v, n, c, o);
                }
            }
        }
    }
    let mut fit = [0.0; 9];
    s.solve(n, &mut fit, |_| true);
    for a in (0..3).filter(|a| missing[*a]) {
        for k in 0..n {
            g[3 * k + a] = fit[3 * k + a];
        }
    }
}

/// Least squares on a polyhedral mesh: the face neighbours first, the point neighbours for the
/// cells whose face neighbours do not reach every direction the mesh has.
fn poly<F>(zone: &Zone, mesh: &PolyMesh, v: &[f64], n: usize, out_n: usize, out: &mut [f64], finish: &F)
where
    F: Fn(usize, &mut [f64; 9], &mut [f64]) + Sync,
{
    let ni = mesh.n_internal_faces();
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let cc = mesh.cell_centres();
    // A 2D mesh is one cell thick between `Empty` patches: nothing varies across it, so the offsets
    // to the neighbours count in the plane only, along the cell's empty face.
    let flat: Vec<std::ops::Range<usize>> = mesh.patches().iter().filter(|p| p.kind == PatchKind::Empty && p.len > 0).map(|p| p.faces()).collect();
    let dims = if flat.is_empty() { 3 } else { 2 };
    let plane = |c: usize| -> Option<[f64; 3]> {
        let f = *mesh.cell_faces(c).iter().find(|&&f| f >= ni && flat.iter().any(|r| r.contains(&f)))?;
        let s = mesh.face_areas()[f];
        let l = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
        (l > 0.0).then(|| [s[0] / l, s[1] / l, s[2] / l])
    };
    let add = |s: &mut Lsq, normal: Option<[f64; 3]>, c: usize, o: usize| match normal {
        None => s.add(cc[c], cc[o], v, n, c, o),
        Some(m) => {
            let d = [cc[o][0] - cc[c][0], cc[o][1] - cc[c][1], cc[o][2] - cc[c][2]];
            let across = d[0] * m[0] + d[1] * m[1] + d[2] * m[2];
            s.add([0.0; 3], [d[0] - across * m[0], d[1] - across * m[1], d[2] - across * m[2]], v, n, c, o);
        }
    };
    let weak: Vec<usize> = out
        .par_chunks_mut(out_n)
        .enumerate()
        .with_min_len(MIN_LEN)
        .filter_map(|(c, o)| {
            if !zone.drawn(c) {
                return None;
            }
            let normal = if dims == 2 { plane(c) } else { None };
            let mut s = Lsq::default();
            for &f in mesh.cell_faces(c) {
                if f < ni {
                    let other = if own[f] == c { nb[f] } else { own[f] };
                    if zone.drawn(other) {
                        add(&mut s, normal, c, other);
                    }
                }
            }
            let mut g = [0.0; 9];
            if s.solve(n, &mut g, |_| true) < dims {
                return Some(c);
            }
            finish(c, &mut g, o);
            None
        })
        .collect();
    if weak.is_empty() {
        return;
    }
    let around = point_cells(mesh, &weak);
    let done: Vec<(usize, [f64; 9])> = weak
        .par_iter()
        .map(|&c| {
            let mut others: Vec<usize> = cell_points(mesh, c).iter().flat_map(|p| around[p].iter().copied()).filter(|&o| o != c && zone.drawn(o)).collect();
            others.sort_unstable();
            others.dedup();
            let normal = if dims == 2 { plane(c) } else { None };
            let mut s = Lsq::default();
            for &o in &others {
                add(&mut s, normal, c, o);
            }
            let mut g = [0.0; 9];
            s.solve(n, &mut g, |e| reaches(e, cc[c], others.iter().map(|&o| cc[o]), cell_points(mesh, c).into_iter().map(|p| mesh.points()[p])));
            (c, g)
        })
        .collect();
    for (c, mut g) in done {
        finish(c, &mut g, &mut out[c * out_n..(c + 1) * out_n]);
    }
}

/// The distinct points of cell `c`.
fn cell_points(mesh: &PolyMesh, c: usize) -> Vec<usize> {
    let mut p: Vec<usize> = mesh.cell_faces(c).iter().flat_map(|&f| mesh.face(f).iter().copied()).collect();
    p.sort_unstable();
    p.dedup();
    p
}

/// For every point of the cells `of`: the cells that touch it.
fn point_cells(mesh: &PolyMesh, of: &[usize]) -> HashMap<usize, Vec<usize>> {
    let mut map: HashMap<usize, Vec<usize>> = of.iter().flat_map(|&c| cell_points(mesh, c)).map(|p| (p, vec![])).collect();
    let ni = mesh.n_internal_faces();
    for f in 0..mesh.n_faces() {
        for p in mesh.face(f) {
            if let Some(cells) = map.get_mut(p) {
                cells.push(mesh.owner()[f]);
                if f < ni {
                    cells.push(mesh.neighbour()[f]);
                }
            }
        }
    }
    for cells in map.values_mut() {
        cells.sort_unstable();
        cells.dedup();
    }
    map
}

/// Weighted least-squares sums of one cell: A = Σ w d dᵀ and b_k = Σ w d Δv_k, with d the vector to
/// a neighbour's centre, Δv its difference in value and w = 1/|d|².
#[derive(Default)]
struct Lsq {
    a: [[f64; 3]; 3],
    b: [[f64; 3]; 3],
}

impl Lsq {
    fn add(&mut self, from: [f64; 3], to: [f64; 3], v: &[f64], n: usize, c: usize, other: usize) {
        let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
        let w = 1.0 / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if !w.is_finite() {
            return;
        }
        for i in 0..3 {
            for j in 0..3 {
                self.a[i][j] += w * d[i] * d[j];
            }
        }
        for (k, b) in self.b.iter_mut().enumerate().take(n) {
            let dv = v[other * n + k] - v[c * n + k];
            for (b, d) in b.iter_mut().zip(d) {
                *b += w * d * dv;
            }
        }
    }

    /// The gradient, with no derivative along the directions [`inverse`] leaves out. Returns how
    /// many directions the neighbours reach well.
    fn solve(&self, n: usize, g: &mut [f64; 9], enough: impl Fn([f64; 3]) -> bool) -> usize {
        let (p, well) = inverse(self.a, enough);
        for k in 0..n {
            let b = self.b[k];
            for i in 0..3 {
                g[3 * k + i] = p[i][0] * b[0] + p[i][1] * b[1] + p[i][2] * b[2];
            }
        }
        well
    }
}

/// The pseudo-inverse of A = Σ w d dᵀ, and how many directions the neighbours reach well: with an
/// eigenvalue of at least 1 % of the largest. A direction they hardly reach counts when it is
/// `enough` ([`reaches`]), and one that none of them reaches never does.
pub(crate) fn inverse(a: [[f64; 3]; 3], enough: impl Fn([f64; 3]) -> bool) -> ([[f64; 3]; 3], usize) {
    // Nearly every cell's neighbours reach all three well, and then there is no need for the
    // eigenvalues, which take longer than all the rest: with one of them below 1 % of the largest,
    // the determinant is less than 0.04 times the cube of their mean.
    let [[xx, xy, xz], [_, yy, yz], [_, _, zz]] = a;
    let [c0, c1, c2] = [yy * zz - yz * yz, xz * yz - xy * zz, xy * yz - xz * yy];
    let det = xx * c0 + xy * c1 + xz * c2;
    if det > 0.04 * ((xx + yy + zz) / 3.0).powi(3) {
        let (c3, c4, c5) = (xx * zz - xz * xz, xy * xz - xx * yz, xx * yy - xy * xy);
        return ([[c0, c1, c2], [c1, c3, c4], [c2, c4, c5]].map(|row| row.map(|x| x / det)), 3);
    }
    let (lam, vec) = sym_eigen(a);
    let mut p = [[0.0; 3]; 3];
    let mut well = 0;
    for (e, l) in lam.into_iter().enumerate() {
        let along = vec.map(|row| row[e]);
        let good = l >= 0.01 * lam[0];
        if l > 1e-9 * lam[0] && (good || enough(along)) {
            well += usize::from(good);
            for i in 0..3 {
                for j in 0..3 {
                    p[i][j] += along[i] * along[j] / l;
                }
            }
        }
    }
    (p, well)
}

/// Do the centres of the `cells` around a cell tell how a value changes along `e`, out to the
/// cell's own `points`? They must reach a quarter as far from its centre. The cells of a plate one
/// cell thick lie in a plane but for a hair, and what they differ by over that hair's breadth says
/// nothing about the faces of the plate. Thin cells pushed along each other reach far enough,
/// however flat they lie.
pub(crate) fn reaches(e: [f64; 3], centre: [f64; 3], cells: impl Iterator<Item = [f64; 3]>, points: impl Iterator<Item = [f64; 3]>) -> bool {
    let far = |x: [f64; 3]| ((x[0] - centre[0]) * e[0] + (x[1] - centre[1]) * e[1] + (x[2] - centre[2]) * e[2]).abs();
    4.0 * cells.map(far).fold(0.0, f64::max) >= points.map(far).fold(0.0, f64::max)
}

/// Eigenvalues of a symmetric 3×3 matrix, largest first, and the eigenvectors as the columns of the
/// second matrix (cyclic Jacobi rotations).
pub fn sym_eigen(mut a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..32 {
        let off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        let diag = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
        if off <= 1e-36 * diag || off == 0.0 || off.is_nan() {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            let apq = a[p][q];
            if apq == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
            let t = if theta.abs() > 1e150 { 0.5 / theta } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            let tau = s / (1.0 + c);
            a[p][p] -= t * apq;
            a[q][q] += t * apq;
            a[p][q] = 0.0;
            a[q][p] = 0.0;
            let r = 3 - p - q;
            let (arp, arq) = (a[r][p], a[r][q]);
            a[r][p] = arp - s * (arq + arp * tau);
            a[p][r] = a[r][p];
            a[r][q] = arq + s * (arp - arq * tau);
            a[q][r] = a[r][q];
            for row in v.iter_mut() {
                let (vp, vq) = (row[p], row[q]);
                row[p] = vp - s * (vq + vp * tau);
                row[q] = vq + s * (vp - vq * tau);
            }
        }
    }
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| a[j][j].total_cmp(&a[i][i]));
    (order.map(|e| a[e][e]), [0, 1, 2].map(|i| order.map(|e| v[i][e])))
}

/// The zone's rotation as a matrix, None when it does not rotate.
fn rotation(zone: &Zone) -> Option<[[f64; 3]; 3]> {
    let q = zone.transform.rotation;
    if q == [1.0, 0.0, 0.0, 0.0] {
        return None;
    }
    let cols = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| rotate(q, e));
    Some([0, 1, 2].map(|i| [0, 1, 2].map(|j| cols[j][i])))
}

/// Turn each derivative row from the zone's axes to the global axes.
fn rotate_rows(r: &[[f64; 3]; 3], g: &mut [f64; 9], n: usize) {
    for k in 0..n {
        let row = [g[3 * k], g[3 * k + 1], g[3 * k + 2]];
        for i in 0..3 {
            g[3 * k + i] = r[i][0] * row[0] + r[i][1] * row[1] + r[i][2] * row[2];
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::data::{Field, FieldKind, ZoneMesh};
    use fluidcraft_case::field::CellType;
    use fluidcraft_case::motion::{quat_axis_angle, Transform};
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use std::sync::Arc;

    /// A zone with no fields on `mesh`; `solid` marks cells that are not drawn.
    pub(crate) fn zone(mesh: ZoneMesh, solid: &dyn Fn([f64; 3]) -> bool) -> Zone {
        let n = mesh.n_cells();
        let mask = (0..n).map(|c| if solid(mesh.cell_centre(c)) { CellType::Solid } else { CellType::Active }).collect();
        Zone { name: "Test".into(), mesh, transform: Transform::default(), mask: Arc::new(mask), fields: vec![] }
    }

    pub(crate) fn lattice(dims: [usize; 3], spacing: f64) -> ZoneMesh {
        ZoneMesh::Lattice { dims, origin: [-0.3, 0.1, -0.2], spacing }
    }

    pub(crate) fn block(n: [usize; 3], distortion: f64, shape: CellShape) -> ZoneMesh {
        ZoneMesh::Poly(Arc::new(BlockMesh::new(n, [0.0, 0.0, 0.0], [1.0, 0.8, 0.6]).distort(distortion).shape(shape).build().unwrap()))
    }

    /// A plate one cell thick, of 12 × 10 cells of 1, each point of its plane off it by up to
    /// `uneven`, as a mesh snapped to a part leaves them.
    pub(crate) fn plate(uneven: f64) -> PolyMesh {
        let mut m = BlockMesh::new([12, 10, 1], [0.0; 3], [12.0, 10.0, 1.0]).build().unwrap();
        m.set_points(m.points().iter().map(|p| [p[0], p[1], p[2] + uneven * (5.0 * p[0] + 3.0 * p[1]).sin()]).collect());
        m
    }

    /// Values of `f` at the cell centres, `n` per cell.
    pub(crate) fn sample(z: &Zone, n: usize, f: &dyn Fn([f64; 3]) -> Vec<f64>) -> Vec<f64> {
        let v: Vec<f64> = (0..z.n_cells()).flat_map(|c| f(z.mesh.cell_centre(c))).collect();
        assert_eq!(v.len(), z.n_cells() * n);
        v
    }

    fn linear(p: [f64; 3]) -> Vec<f64> {
        vec![1.0 + 2.0 * p[0] - 3.0 * p[1] + 0.5 * p[2]]
    }

    /// Largest difference from `want` (3 n values) over drawn cells; NaN must be exactly the cells that are not drawn.
    fn worst(z: &Zone, g: &[f64], want: &dyn Fn([f64; 3]) -> Vec<f64>) -> f64 {
        let m = g.len() / z.n_cells();
        let mut e: f64 = 0.0;
        for c in 0..z.n_cells() {
            let got = &g[c * m..(c + 1) * m];
            if !z.drawn(c) {
                assert!(got.iter().all(|x| x.is_nan()), "cell {c} is not drawn but has a gradient");
                continue;
            }
            for (a, b) in got.iter().zip(want(z.mesh.cell_centre(c))) {
                e = e.max((a - b).abs());
            }
        }
        e
    }

    #[test]
    fn linear_fields_are_exact_on_a_lattice_with_a_body() {
        // a 3 × 2 block of solid columns, inside the lattice
        let z = zone(lattice([7, 6, 5], 0.1), &|p| (p[0] - 0.05).abs() < 0.12 && (p[1] - 0.4).abs() < 0.1);
        assert_eq!(z.mask.iter().filter(|m| **m == CellType::Solid).count(), 3 * 2 * 5);
        let g = gradient(&z, &sample(&z, 1, &linear), 1);
        assert!(worst(&z, &g, &|_| vec![2.0, -3.0, 0.5]) < 1e-12);
        // a vector: G[i][j] = ∂u_i/∂x_j
        let u = |p: [f64; 3]| vec![p[1], 2.0 * p[0] - p[2], 3.0 * p[2] + 1.0];
        let g = gradient(&z, &sample(&z, 3, &u), 3);
        assert!(worst(&z, &g, &|_| vec![0.0, 1.0, 0.0, 2.0, 0.0, -1.0, 0.0, 0.0, 3.0]) < 1e-12);
    }

    #[test]
    fn a_flat_lattice_has_no_derivative_across_it() {
        let z = zone(lattice([5, 4, 1], 0.25), &|_| false);
        let g = gradient(&z, &sample(&z, 1, &linear), 1);
        assert!(worst(&z, &g, &|_| vec![2.0, -3.0, 0.0]) < 1e-12);
    }

    /// A 2D lattice zone with the cells `solid` (i, j) not drawn.
    fn gap(dims: [usize; 2], solid: &[(usize, usize)]) -> Zone {
        let mut z = zone(ZoneMesh::Lattice { dims: [dims[0], dims[1], 1], origin: [0.0; 3], spacing: 0.5 }, &|_| false);
        let mut mask = z.mask.to_vec();
        for &(i, j) in solid {
            mask[i + dims[0] * j] = CellType::Solid;
        }
        z.mask = Arc::new(mask);
        z
    }

    #[test]
    fn a_gap_one_cell_wide_takes_its_derivative_from_the_cells_around() {
        // a wall of two solid cells one row above the bottom edge: the cells under it have no
        // neighbour along y, but cells up and to the side
        let z = gap([4, 3], &[(1, 1), (2, 1)]);
        let g = gradient(&z, &sample(&z, 1, &linear), 1);
        assert!(worst(&z, &g, &|_| vec![2.0, -3.0, 0.0]) < 1e-12);
        // a whole solid row: nothing tells the bottom row how the field changes along y
        let z = gap([3, 2], &[(0, 1), (1, 1), (2, 1)]);
        let g = gradient(&z, &sample(&z, 1, &linear), 1);
        assert!(worst(&z, &g, &|_| vec![2.0, 0.0, 0.0]) < 1e-12);
    }

    #[test]
    fn linear_fields_are_exact_on_distorted_and_mixed_cells() {
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Poly] {
            let z = zone(block([6, 5, 4], 0.35, shape), &|_| false);
            let g = gradient(&z, &sample(&z, 1, &linear), 1);
            let e = worst(&z, &g, &|_| vec![2.0, -3.0, 0.5]);
            assert!(e < 1e-9, "{shape:?}: error {e}");
            let u = |p: [f64; 3]| vec![p[1] - p[2], 2.0 * p[0], -p[0] + 4.0 * p[2]];
            let g = gradient(&z, &sample(&z, 3, &u), 3);
            let e = worst(&z, &g, &|_| vec![0.0, 1.0, -1.0, 2.0, 0.0, 0.0, -1.0, 0.0, 4.0]);
            assert!(e < 1e-9, "{shape:?}: error {e}");
        }
        // cells next to cells that are not drawn lean on the others
        let z = zone(block([6, 6, 6], 0.3, CellShape::Tet), &|p| p[0] > 0.4 && p[0] < 0.6 && p[1] > 0.3 && p[1] < 0.5);
        assert!(z.mask.contains(&CellType::Solid));
        let g = gradient(&z, &sample(&z, 1, &linear), 1);
        assert!(worst(&z, &g, &|_| vec![2.0, -3.0, 0.5]) < 1e-9);
    }

    #[test]
    fn a_2d_mesh_has_no_derivative_across_its_thickness() {
        // distortion moves the front and back points differently, so these cells are twisted and
        // their centres are not all in one plane; the derivatives are still in the plane only
        for shape in [CellShape::Hex, CellShape::Prism] {
            let m = BlockMesh::new_2d(6, 5, [0.0, 0.0], [1.0, 1.0], 0.1).distort(0.3).shape(shape).build().unwrap();
            let z = zone(ZoneMesh::Poly(Arc::new(m)), &|_| false);
            let g = gradient(&z, &sample(&z, 1, &|p| vec![1.0 + 2.0 * p[0] - 3.0 * p[1]]), 1);
            let e = worst(&z, &g, &|_| vec![2.0, -3.0, 0.0]);
            assert!(e < 1e-9, "{shape:?}: error {e}");
        }
    }

    /// The cells of a fin one cell thick lie in a plane but for a hair. What they differ by over
    /// that hair's breadth is no derivative across the fin.
    #[test]
    fn a_plate_one_cell_thick_has_no_derivative_across_it() {
        for uneven in [0.0, 1e-6, 1e-4, 1e-3, 1e-2, 5e-2] {
            let z = zone(ZoneMesh::Poly(Arc::new(plate(uneven))), &|_| false);
            let g = gradient(&z, &sample(&z, 1, &|p| vec![(0.3 * p[0]).cos() + 0.02 * p[1] * p[1]]), 1);
            let e = worst(&z, &g, &|p| vec![-0.3 * (0.3 * p[0]).sin(), 0.04 * p[1], 0.0]);
            assert!(e < 0.06, "uneven by {uneven}: error {e:.3}, where the slopes along it are up to 0.4");
        }
    }

    /// Largest and root-mean-square error of the gradient of a smooth field that is not linear.
    fn smooth_error(mesh: ZoneMesh) -> (f64, f64) {
        let z = zone(mesh, &|_| false);
        let f = |p: [f64; 3]| vec![(2.0 * p[0]).sin() * (1.5 * p[1]).cos() + p[2] * p[2]];
        let df = |p: [f64; 3]| [2.0 * (2.0 * p[0]).cos() * (1.5 * p[1]).cos(), -1.5 * (2.0 * p[0]).sin() * (1.5 * p[1]).sin(), 2.0 * p[2]];
        let g = gradient(&z, &sample(&z, 1, &f), 1);
        let e: Vec<f64> = (0..z.n_cells()).map(|c| (0..3).map(|i| (g[3 * c + i] - df(z.mesh.cell_centre(c))[i]).abs()).fold(0.0, f64::max)).collect();
        (e.iter().copied().fold(0.0, f64::max), (e.iter().map(|x| x * x).sum::<f64>() / e.len() as f64).sqrt())
    }

    #[test]
    fn smooth_fields_converge_at_first_order_or_better() {
        let lat: Vec<_> = [8, 16, 32].iter().map(|&k| smooth_error(lattice([k, k, k], 1.0 / k as f64))).collect();
        let hex: Vec<_> = [6, 12, 24].iter().map(|&k| smooth_error(block([k, k, k], 0.3, CellShape::Hex))).collect();
        let tet: Vec<_> = [4, 8, 16].iter().map(|&k| smooth_error(block([k, k, k], 0.0, CellShape::Tet))).collect();
        let bent: Vec<_> = [4, 8, 16].iter().map(|&k| smooth_error(block([k, k, k], 0.2, CellShape::Tet))).collect();
        for (name, e) in [("lattice", &lat), ("distorted hex", &hex), ("tet", &tet), ("distorted tet", &bent)] {
            // orders over two halvings of the cell size: of the largest error (one-sided at the
            // edges, so first order) and of the typical one; on randomly distorted cells the
            // largest error is the worst of more random cells on each finer mesh
            let order = |coarse: f64, fine: f64| (coarse / fine).log2() / 2.0;
            let (largest, typical) = (order(e[0].0, e[2].0), order(e[0].1, e[2].1));
            assert!(typical > 0.95, "{name}: errors (largest, rms) {e:?}, orders {largest} {typical}");
            assert!(largest > if name.starts_with("distorted") { 0.8 } else { 0.95 }, "{name}: errors (largest, rms) {e:?}, orders {largest} {typical}");
            assert!(e[1].0 < e[0].0 && e[2].0 < e[1].0, "{name}: errors {e:?}");
        }
    }

    #[test]
    fn a_rotated_zone_has_global_derivatives() {
        let mut z = zone(lattice([5, 5, 5], 0.2), &|_| false);
        z.transform = Transform { rotation: quat_axis_angle([0.0, 0.0, 1.0], std::f64::consts::FRAC_PI_2), translation: [1.0, 2.0, 3.0] };
        // φ = x in the zone's own frame: along the zone's x axis, which points along global y
        let g = gradient(&z, &sample(&z, 1, &|p| vec![p[0]]), 1);
        assert!(worst(&z, &g, &|_| vec![0.0, 1.0, 0.0]) < 1e-12);
    }

    #[test]
    fn map_gradient_hands_each_cell_its_gradient() {
        let z = zone(block([3, 3, 3], 0.2, CellShape::Hex), &|p| p[0] < 0.3 && p[1] < 0.3 && p[2] < 0.2);
        let v = sample(&z, 1, &linear);
        let sum = map_gradient(&z, &v, 1, 1, |_, g, o| o[0] = g[0] + g[1] + g[2]);
        for (c, s) in sum.iter().enumerate() {
            if z.drawn(c) {
                assert!((s - (-0.5)).abs() < 1e-9);
            } else {
                assert!(s.is_nan());
            }
        }
        // a field with its values: the layout is the one a Field has
        let f = Field::new("p", "Pa", FieldKind::Scalar, v);
        assert_eq!(gradient(&z, &f.values, 1).len(), 3 * z.n_cells());
    }

    #[test]
    fn a_direction_the_neighbours_hardly_reach_is_told() {
        // spreads of 1, `b` and `c` along three axes turned in space
        let q = quat_axis_angle([0.6, 0.0, 0.8], 0.7);
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| rotate(q, e));
        let spread = |lam: [f64; 3]| [0, 1, 2].map(|i| [0, 1, 2].map(|j| (0..3).map(|e| lam[e] * axes[e][i] * axes[e][j]).sum::<f64>()));
        for b in [1.0, 0.5, 0.1, 0.02, 0.005] {
            for c in [1.0, 0.3, 0.02, 0.011, 0.009, 1e-4, 1e-7, 1e-11] {
                let a = spread([1.0, b, c]);
                let well = [1.0, b, c].iter().filter(|l| **l >= 0.01).count();
                for (all, least) in [(true, 1e-9), (false, 0.01)] {
                    let (p, n) = inverse(a, |_| all);
                    let want = spread([1.0, b, c].map(|l| if l > least { 1.0 / l } else { 0.0 }));
                    assert_eq!(n, well, "spreads of 1, {b} and {c}");
                    let largest = want.as_flattened().iter().fold(0.0, |m: f64, x| m.max(x.abs()));
                    for (x, y) in p.as_flattened().iter().zip(want.as_flattened()) {
                        assert!((x - y).abs() < 1e-6 * largest, "spreads of 1, {b} and {c}: {p:?}, not {want:?}");
                    }
                }
            }
        }
        assert_eq!(inverse([[0.0; 3]; 3], |_| true), ([[0.0; 3]; 3], 0));
        assert_eq!(inverse([[f64::NAN; 3]; 3], |_| true).1, 0);
    }

    #[test]
    fn eigenvalues_of_symmetric_matrices() {
        let (l, v) = sym_eigen([[2.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, -1.0]]);
        assert!((l[0] - 3.0).abs() < 1e-12 && (l[1] - 1.0).abs() < 1e-12 && (l[2] + 1.0).abs() < 1e-12);
        // first eigenvector along (1, 1, 0)/√2
        assert!((v[0][0].abs() - 0.5f64.sqrt()).abs() < 1e-12 && (v[1][0].abs() - 0.5f64.sqrt()).abs() < 1e-12 && v[2][0].abs() < 1e-12);
        let a = [[4.0, -2.0, 1.0], [-2.0, 3.0, 0.5], [1.0, 0.5, 6.0]];
        let (l, v) = sym_eigen(a);
        for e in 0..3 {
            for i in 0..3 {
                let av: f64 = (0..3).map(|j| a[i][j] * v[j][e]).sum();
                assert!((av - l[e] * v[i][e]).abs() < 1e-10);
            }
        }
        assert!(l[0] >= l[1] && l[1] >= l[2]);
        assert_eq!(sym_eigen([[0.0; 3]; 3]).0, [0.0; 3]);
    }
}
