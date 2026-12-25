//! Cell gradients.
//!
//! * [`least_squares`]: weighted least squares over the face neighbours (and boundary face
//!   values). Exact for linear fields on any mesh, including warped faces; the default. (Not in the few
//!   cells where a crushed stack of layers folds round an edge, which are fitted as if the wall were flat there.)
//! * [`green_gauss`]: Σ φ_f S_f / V with linearly interpolated face values. Cheap, but only
//!   first-order on skewed meshes.

use crate::field::{Bc, ScalarField};
use crate::ops::Convection;
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::PatchKind;
use rayon::prelude::*;

pub fn least_squares(m: &FvMesh, phi: &ScalarField) -> Vec<V3> {
    let ni = m.n_internal();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let fac = factors(m, phi);
    let dphi = |c: usize, f: usize| {
        if f >= ni {
            phi.boundary[f - ni] - phi.cells[c]
        } else if own[f] == c {
            phi.cells[nb[f]] - phi.cells[c]
        } else {
            phi.cells[own[f]] - phi.cells[c]
        }
    };
    let mut g = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| fit_with(m, &fac, c, |f, _| dphi(c, f)));
    for k in &fac.unfolded {
        g[k.cell] = k.gradient(|f, _| dphi(k.cell, f));
    }
    g
}

/// [`least_squares`] of three fields with the same empty patches (the velocity components) in
/// one pass over the faces: each gradient the same to the bit as on its own.
pub fn least_squares3(m: &FvMesh, phi: [&ScalarField; 3]) -> [Vec<V3>; 3] {
    let fac = factors(m, phi[0]);
    if phi[1..].iter().any(|p| p.bcs.iter().zip(&phi[0].bcs).any(|(a, b)| (*a == Bc::Empty) != (*b == Bc::Empty))) {
        return phi.map(|p| least_squares(m, p));
    }
    let ni = m.n_internal();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let at = |p: &ScalarField, c: usize, f: usize| {
        if f >= ni {
            p.boundary[f - ni] - p.cells[c]
        } else if own[f] == c {
            p.cells[nb[f]] - p.cells[c]
        } else {
            p.cells[own[f]] - p.cells[c]
        }
    };
    let g = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        fit_with3(m, &fac, c, |f| [at(phi[0], c, f), at(phi[1], c, f), at(phi[2], c, f)])
    });
    let (mut a, mut b, mut d) = (Vec::with_capacity(g.len()), Vec::with_capacity(g.len()), Vec::with_capacity(g.len()));
    for [x, y, z] in g {
        a.push(x);
        b.push(y);
        d.push(z);
    }
    for k in &fac.unfolded {
        for (g, p) in [&mut a, &mut b, &mut d].into_iter().zip(phi) {
            g[k.cell] = k.gradient(|f, _| at(p, k.cell, f));
        }
    }
    [a, b, d]
}

/// The factored least-squares matrices of every cell for a field whose empty patches are
/// `phi`'s: the inverse's cofactors and the determinant of [`fit`]'s matrix `a`, which depends
/// only on the mesh and on which faces are empty, and per face the weighted vector of the
/// right-hand side. Kept on the mesh ([`FvMesh::set_points`] drops them), so that a gradient
/// only sums its right-hand side. The result is the same to the bit as [`fit`]'s: the same
/// sums in the same order, and [`solve3`]'s arithmetic.
pub(crate) struct Factors {
    /// Which patches are empty.
    empty: Vec<bool>,
    /// Per cell the cofactors of `a`, and its determinant (0 where `a` is singular: the
    /// gradient is then zero).
    inv: Vec<[[f64; 3]; 3]>,
    det: Vec<f64>,
    /// Per face `w·delta` with `w = 1/|delta|²` (its negative for the neighbour, which is the
    /// same to the bit: a sign flips exactly).
    wd: std::sync::Arc<Vec<V3>>,
    /// The cells of crushed stacks whose gradient is made another way ([`unfolded`]).
    unfolded: Vec<Unfolded>,
}

/// A cell whose gradient is `Σ v Δφ` over its faces with these vectors `v` (see [`unfolded`]).
struct Unfolded {
    cell: usize,
    /// Each face with the vector from the cell's centre to its other side and `v`.
    faces: Vec<(usize, V3, V3)>,
}

impl Unfolded {
    /// The gradient from the differences `dphi(f, d)` across the faces.
    fn gradient(&self, dphi: impl Fn(usize, V3) -> f64) -> V3 {
        self.faces.iter().fold([0.0; 3], |g, &(f, d, v)| {
            let x = dphi(f, d);
            [g[0] + v[0] * x, g[1] + v[1] * x, g[2] + v[2] * x]
        })
    }
}

/// What [`FvMesh`] keeps for the least-squares gradients.
#[derive(Default)]
pub(crate) struct LsqCache {
    wd: Option<std::sync::Arc<Vec<V3>>>,
    factors: Vec<std::sync::Arc<Factors>>,
}

impl LsqCache {
    pub(crate) fn clear(&mut self) {
        *self = LsqCache::default();
    }
}

fn factors(m: &FvMesh, phi: &ScalarField) -> std::sync::Arc<Factors> {
    factors_of(m, phi.bcs.iter().map(|b| *b == Bc::Empty).collect())
}

fn factors_of(m: &FvMesh, empty: Vec<bool>) -> std::sync::Arc<Factors> {
    let mut cache = m.lsq.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(f) = cache.factors.iter().find(|f| f.empty == empty) {
        return f.clone();
    }
    let wd = cache
        .wd
        .get_or_insert_with(|| {
            let wd = m.delta.par_iter().with_min_len(crate::par::MIN_LEN).map(|&d| {
                let w = 1.0 / dot(d, d);
                [w * d[0], w * d[1], w * d[2]]
            });
            std::sync::Arc::new(wd.collect())
        })
        .clone();
    let (inv, det) = (0..m.n_cells()).into_par_iter().with_min_len(crate::par::MIN_LEN).map(|c| factored(m, &empty, c).unwrap_or(([[0.0; 3]; 3], 0.0))).unzip();
    let unfolded = m.crushed().cells.iter().filter_map(|k| unfolded(m, &empty, k)).collect();
    let f = std::sync::Arc::new(Factors { empty, inv, det, wd, unfolded });
    // a few patterns at most (velocity, pressure and scalars share most); fields that keep
    // changing their empty patches would otherwise grow it without end
    if cache.factors.len() >= 8 {
        cache.factors.remove(0);
    }
    cache.factors.push(f.clone());
    f
}

/// The least-squares gradient of the cell `k` of a crushed stack ([`FvMesh::crushed`]) on the wall laid
/// flat: a neighbour beside the cell and far out of its plane counts as if it lay in the plane, as
/// far away. `None` where there is none.
///
/// The cell then has its slope across from the cells above and below it, and its slopes along from
/// those beside it. With the neighbours where they are, the steep slope across the thin cell went on
/// for the whole way to them, and the slopes along it had to make up for that: a pressure that changed
/// by 400 m²/s² through a stack had a slope of 10⁶ m/s² along the wall, where 10³ was right.
///
/// The price is that a field that is linear in space, whose neighbour out of the plane does have what the
/// slope across the cell says, gets a slope along the wall that is off by up to that slope: the cells
/// of a crushed stack at a fold, or beside a thicker one, are of first order.
fn unfolded(m: &FvMesh, empty: &[bool], k: &crate::CrushedCell) -> Option<Unfolded> {
    let c = k.cell;
    let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
    let out = |f: usize| if own[f] == c { sf[f] } else { sf[f].map(|x| -x) };
    let (a, b) = (out(k.above), out(k.below));
    let up = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let (l, height) = (norm(up), m.mesh.cell_volumes()[c] / norm(a));
    let up = up.map(|x| x / l);
    let mut matrix = [[0.0f64; 3]; 3];
    let mut faces = vec![];
    let mut any = false;
    for &f in m.mesh.cell_faces(c) {
        // (a rotational period turns the values of the cell across, which `periodic` adds to the plain fit)
        if f < m.n_internal() && m.rotation(f).is_some() {
            return None;
        }
        let (e, w) = match face_d(m, empty, c, f) {
            FaceD::Empty(n, _) => (n, 1.0),
            FaceD::To(d) => {
                let (size, off) = (norm(d), dot(d, up));
                let beside = f != k.above && f != k.below;
                let e = if beside && off.abs() > (2.0 * height).max(OUT_OF_PLANE * size) {
                    any = true;
                    let e = [0, 1, 2].map(|i| d[i] - off * up[i]);
                    // (a neighbour straight above or below is in no direction along the wall)
                    let along = norm(e);
                    if along < 0.1 * size {
                        continue;
                    }
                    e.map(|x| x * size / along)
                } else {
                    d
                };
                let w = 1.0 / (size * size);
                faces.push((f, d, e.map(|x| w * x)));
                (e, w)
            }
        };
        for i in 0..3 {
            for j in 0..3 {
                matrix[i][j] += w * e[i] * e[j];
            }
        }
    }
    let (inv, det) = factor3(matrix).filter(|_| any)?;
    faces.iter_mut().for_each(|(_, _, v)| *v = apply(&inv, det, *v));
    Some(Unfolded { cell: c, faces })
}

/// The cells [`least_squares`] makes another way ([`unfolded`]), for a field that is empty on the patches
/// `empty`: each with the vector `v` of every one of its faces, in their order. For the graphics card.
#[cfg(feature = "gpu")]
pub(crate) fn unfolded_cells(m: &FvMesh, empty: &[bool]) -> Vec<(usize, Vec<V3>)> {
    let of_faces = |k: Unfolded| {
        let v = |f: &usize| k.faces.iter().find(|(g, ..)| g == f).map_or([0.0; 3], |&(.., v)| v);
        (k.cell, m.mesh.cell_faces(k.cell).iter().map(v).collect())
    };
    m.crushed().cells.iter().filter_map(|k| unfolded(m, empty, k)).map(of_faces).collect()
}

/// A neighbour beside a crushed cell lies out of its plane where the way to it rises by more than this
/// share of its length (12°), and by more than twice the cell's height (see [`unfolded`]).
const OUT_OF_PLANE: f64 = 0.2;

/// The cofactors and the determinant of the least-squares matrix of cell `c` for a field that is empty on
/// the patches `empty`, `None` where it is singular.
fn factored(m: &FvMesh, empty: &[bool], c: usize) -> Option<([[f64; 3]; 3], f64)> {
    let mut a = [[0.0f64; 3]; 3];
    for &f in m.mesh.cell_faces(c) {
        match face_d(m, empty, c, f) {
            FaceD::Empty(n, dd) => {
                let w = 1.0 / dd;
                for i in 0..3 {
                    for j in 0..3 {
                        a[i][j] += w * n[i] * n[j] * dd;
                    }
                }
            }
            FaceD::To(d) => {
                let w = 1.0 / dot(d, d);
                for i in 0..3 {
                    for j in 0..3 {
                        a[i][j] += w * d[i] * d[j];
                    }
                }
            }
        }
    }
    factor3(a)
}

enum FaceD {
    /// An empty face: its unit normal and `|delta|²`.
    Empty(V3, f64),
    /// The vector from the cell's centre to the other side of the face.
    To(V3),
}

/// The vector [`fit`] uses for face `f` of cell `c`.
fn face_d(m: &FvMesh, empty: &[bool], c: usize, f: usize) -> FaceD {
    let ni = m.n_internal();
    if f < ni {
        let d = m.delta[f];
        FaceD::To(if m.mesh.owner()[f] == c {
            d
        } else if m.rotation(f).is_some() {
            m.delta_from(f, c)
        } else {
            [-d[0], -d[1], -d[2]]
        })
    } else if empty[m.face_patch[f - ni]] {
        let s = m.mesh.face_areas()[f];
        let l = norm(s);
        FaceD::Empty([s[0] / l, s[1] / l, s[2] / l], dot(m.delta[f], m.delta[f]))
    } else {
        FaceD::To(m.delta[f])
    }
}

/// [`fit`] with the matrix already factored and the weights kept: the right-hand side
/// `Σ w d dphi` summed in the same order, so the same to the bit.
#[inline(always)]
fn fit_with(m: &FvMesh, fac: &Factors, c: usize, dphi: impl Fn(usize, V3) -> f64) -> V3 {
    let det = fac.det[c];
    if det == 0.0 {
        return [0.0; 3];
    }
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let turns = m.mesh.coupled().is_some();
    let wd = &fac.wd;
    let mut b = [0.0f64; 3];
    for &f in m.mesh.cell_faces(c) {
        let d = m.delta[f];
        if f >= ni {
            if fac.empty[m.face_patch[f - ni]] {
                continue;
            }
            let (w, v) = (wd[f], dphi(f, d));
            for i in 0..3 {
                b[i] += w[i] * v;
            }
        } else if own[f] == c {
            let (w, v) = (wd[f], dphi(f, d));
            for i in 0..3 {
                b[i] += w[i] * v;
            }
        } else if turns && m.rotation(f).is_some() {
            let d = m.delta_from(f, c);
            let (w, v) = (1.0 / dot(d, d), dphi(f, d));
            for i in 0..3 {
                b[i] += w * d[i] * v;
            }
        } else {
            let (w, v) = (wd[f], dphi(f, [-d[0], -d[1], -d[2]]));
            for i in 0..3 {
                b[i] += -w[i] * v;
            }
        }
    }
    apply(&fac.inv[c], det, b)
}

/// [`fit_with`] for three fields at once (`dphi(f)` their differences across face `f`): the
/// same sums in the same order for each.
#[inline(always)]
fn fit_with3(m: &FvMesh, fac: &Factors, c: usize, dphi: impl Fn(usize) -> [f64; 3]) -> [V3; 3] {
    let det = fac.det[c];
    if det == 0.0 {
        return [[0.0; 3]; 3];
    }
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let turns = m.mesh.coupled().is_some();
    let wd = &fac.wd;
    let mut b = [[0.0f64; 3]; 3];
    for &f in m.mesh.cell_faces(c) {
        if f >= ni {
            if fac.empty[m.face_patch[f - ni]] {
                continue;
            }
            let (w, v) = (wd[f], dphi(f));
            for k in 0..3 {
                for i in 0..3 {
                    b[k][i] += w[i] * v[k];
                }
            }
        } else if own[f] == c {
            let (w, v) = (wd[f], dphi(f));
            for k in 0..3 {
                for i in 0..3 {
                    b[k][i] += w[i] * v[k];
                }
            }
        } else if turns && m.rotation(f).is_some() {
            let d = m.delta_from(f, c);
            let (w, v) = (1.0 / dot(d, d), dphi(f));
            for k in 0..3 {
                for i in 0..3 {
                    b[k][i] += w * d[i] * v[k];
                }
            }
        } else {
            let (w, v) = (wd[f], dphi(f));
            for k in 0..3 {
                for i in 0..3 {
                    b[k][i] += -w[i] * v[k];
                }
            }
        }
    }
    let inv = &fac.inv[c];
    [apply(inv, det, b[0]), apply(inv, det, b[1]), apply(inv, det, b[2])]
}

/// `inv b / det`, written out (an array `map` here cost a fifth of the gradient).
#[inline(always)]
fn apply(inv: &[[f64; 3]; 3], det: f64, b: [f64; 3]) -> V3 {
    [
        (inv[0][0] * b[0] + inv[0][1] * b[1] + inv[0][2] * b[2]) / det,
        (inv[1][0] * b[0] + inv[1][1] * b[1] + inv[1][2] * b[2]) / det,
        (inv[2][0] * b[0] + inv[2][1] * b[1] + inv[2][2] * b[2]) / det,
    ]
}

/// The [`least_squares`] gradient of one cell.
pub(crate) fn least_squares_at(m: &FvMesh, phi: &ScalarField, c: usize) -> V3 {
    let ni = m.n_internal();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let dphi = |f: usize, _: V3| {
        if f >= ni {
            phi.boundary[f - ni] - phi.cells[c]
        } else if own[f] == c {
            phi.cells[nb[f]] - phi.cells[c]
        } else {
            phi.cells[own[f]] - phi.cells[c]
        }
    };
    let crushed = &m.crushed().cells;
    let empty = || phi.bcs.iter().map(|b| *b == Bc::Empty).collect::<Vec<bool>>();
    match crushed.binary_search_by_key(&c, |k| k.cell).ok().and_then(|i| unfolded(m, &empty(), &crushed[i])) {
        Some(k) => k.gradient(dphi),
        None => fit(m, phi, c, dphi),
    }
}

/// The cell vectors that [`least_squares`] gives for a field with the gradient `face[f]` on every
/// face (in the owner's frame; `phi` says which faces are empty): what a force given on the faces
/// is in the cells, so that a pressure whose face gradients balance it has a cell gradient that
/// balances it too (where faces are orthogonal, and boundary values carry `face·d`).
pub(crate) fn least_squares_of_faces(m: &FvMesh, phi: &ScalarField, face: &[V3]) -> Vec<V3> {
    let own = m.mesh.owner();
    let fac = factors(m, phi);
    let across = |c: usize, f: usize, d: V3| dot(if own[f] == c { face[f] } else { m.from_owner(f, face[f]) }, d);
    let mut g = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| fit_with(m, &fac, c, |f, d| across(c, f, d)));
    for k in &fac.unfolded {
        g[k.cell] = k.gradient(|f, d| across(k.cell, f, d));
    }
    g
}

/// The gradient of [`least_squares`] with the difference across every face, from its owner to the other side (`phi` on
/// the two sides, the boundary value on the boundary), changed by `change(f, difference)` first.
pub(crate) fn least_squares_with(m: &FvMesh, phi: &ScalarField, change: impl Fn(usize, f64) -> f64 + Sync) -> Vec<V3> {
    let ni = m.n_internal();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let fac = factors(m, phi);
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        fit_with(m, &fac, c, |f, _| {
            if f >= ni {
                change(f, phi.boundary[f - ni] - phi.cells[c])
            } else if own[f] == c {
                change(f, phi.cells[nb[f]] - phi.cells[c])
            } else {
                -change(f, phi.cells[c] - phi.cells[own[f]])
            }
        })
    })
}

/// The cell vectors with the components `along(f)` along the lines from the owner of a face to its other side, times the lengths
/// of the lines, by the fit of [`least_squares`]. On the patches `closed` nothing goes through the faces: the component along their
/// normal is zero, wherever the line to them points.
pub(crate) fn fit_lines(m: &FvMesh, closed: Vec<bool>, along: impl Fn(usize) -> f64 + Sync) -> Vec<V3> {
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let fac = factors_of(m, closed);
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| fit_with(m, &fac, c, |f, _| if f >= ni || own[f] == c { along(f) } else { -along(f) }))
}

/// The weighted least-squares fit in cell `c` of the differences `dphi(f, d)` across its faces,
/// `d` being the vector from the cell's centre to the other side of face `f`.
fn fit(m: &FvMesh, phi: &ScalarField, c: usize, dphi: impl Fn(usize, V3) -> f64) -> V3 {
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let sf = m.mesh.face_areas();
    let mut a = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    for &f in m.mesh.cell_faces(c) {
        let d = if f < ni {
            let d = m.delta[f];
            if own[f] == c {
                d
            } else if m.rotation(f).is_some() {
                // across a rotational period, in this cell's frame
                m.delta_from(f, c)
            } else {
                [-d[0], -d[1], -d[2]]
            }
        } else if *phi.bc_of(m, f) == Bc::Empty {
            // No variation across the thickness of a 2D mesh: dφ/dn = 0.
            let s = sf[f];
            let l = norm(s);
            let n = [s[0] / l, s[1] / l, s[2] / l];
            let w = 1.0 / dot(m.delta[f], m.delta[f]);
            for i in 0..3 {
                for j in 0..3 {
                    a[i][j] += w * n[i] * n[j] * dot(m.delta[f], m.delta[f]);
                }
            }
            continue;
        } else {
            m.delta[f]
        };
        let (w, dphi) = (1.0 / dot(d, d), dphi(f, d));
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += w * d[i] * d[j];
            }
            b[i] += w * d[i] * dphi;
        }
    }
    solve3(a, b)
}

pub fn green_gauss(m: &FvMesh, phi: &ScalarField) -> Vec<V3> {
    let own = m.mesh.owner();
    let sf = m.mesh.face_areas();
    let ni = m.n_internal();
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        let mut g = [0.0; 3];
        for &f in m.mesh.cell_faces(c) {
            if f >= ni && *phi.bc_of(m, f) == Bc::Empty {
                continue;
            }
            let v = phi.face_value(m, f);
            let s = if own[f] == c { 1.0 } else { -1.0 };
            // a coupled face as this cell sees it (across a period, or on its own side of
            // an interface)
            let a = if f < ni { m.area_seen_by(f, c) } else { sf[f] };
            for k in 0..3 {
                g[k] += s * v * a[k];
            }
        }
        let vol = m.mesh.cell_volumes()[c];
        [g[0] / vol, g[1] / vol, g[2] / vol]
    })
}

/// Solve a symmetric 3×3 system; falls back to a pseudo-inverse direction if it is singular.
pub fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> V3 {
    match factor3(a) {
        Some((inv, det)) => apply(&inv, det, b),
        None => [0.0; 3],
    }
}

/// The cofactors and determinant of `a`, or `None` if it is singular (see [`solve3`]).
#[inline]
fn factor3(a: [[f64; 3]; 3]) -> Option<([[f64; 3]; 3], f64)> {
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    let scale = a[0][0].abs() + a[1][1].abs() + a[2][2].abs();
    if det.abs() <= 1e-12 * scale * scale * scale {
        return None;
    }
    let inv = [
        [
            a[1][1] * a[2][2] - a[1][2] * a[2][1],
            a[0][2] * a[2][1] - a[0][1] * a[2][2],
            a[0][1] * a[1][2] - a[0][2] * a[1][1],
        ],
        [
            a[1][2] * a[2][0] - a[1][0] * a[2][2],
            a[0][0] * a[2][2] - a[0][2] * a[2][0],
            a[0][2] * a[1][0] - a[0][0] * a[1][2],
        ],
        [
            a[1][0] * a[2][1] - a[1][1] * a[2][0],
            a[0][1] * a[2][0] - a[0][0] * a[2][1],
            a[0][0] * a[1][1] - a[0][1] * a[1][0],
        ],
    ];
    Some((inv, det))
}

/// Cell-limited gradient (Barth–Jespersen): each cell's gradient scaled down so that the
/// values it reconstructs at the cell's face centres stay between the smallest and largest of
/// the cell and its neighbours. Used for the extrapolation of linear-upwind convection, which
/// with a raw gradient overshoots on skewed and stretched cells and can drive a steady run
/// unstable. Only a poor mesh ([`FvMesh::poor`]) is limited here: on a good one the limiter's
/// clipping costs accuracy and stalls the residuals (flat plates, cavities) for nothing, but in the few
/// cells that overreach ([`for_convection`]). On a poor mesh limiting only the rough cells themselves let
/// the default sphere diverge.
#[allow(clippy::needless_range_loop)]
pub fn cell_limited(m: &FvMesh, phi: &ScalarField, g: &[V3]) -> Vec<V3> {
    if !m.poor {
        return g.to_vec();
    }
    barth_jespersen(m, phi, g)
}

/// The gradient `g` of `phi` as convection with `scheme` takes it: [`cell_limited`], and for the schemes
/// that carry a cell's value to its faces with it (linear upwind, and the upwind part of the hybrid
/// scheme) the limited one in the cells that overreach too ([`FvMesh::overreaching`]), on a good mesh as
/// well. The others only ask a gradient how far they may go towards the next cell's value.
pub fn for_convection(m: &FvMesh, phi: &ScalarField, g: &[V3], scheme: Convection) -> Vec<V3> {
    match m.overreaching().filter(|_| extrapolates(scheme) && !m.poor) {
        Some(over) => crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| if over[c] { barth_jespersen_at(m, phi, g[c], c) } else { g[c] }),
        None => cell_limited(m, phi, g),
    }
}

/// Whether `scheme` carries the value of a cell to its faces with the cell's gradient.
pub(crate) fn extrapolates(scheme: Convection) -> bool {
    matches!(scheme, Convection::LinearUpwind | Convection::Hybrid)
}

/// How much of its own value a cell must send on at least (see [`overreaching_cells`]).
const OWN_SHARE: f64 = 0.4;

/// The cells that overreach (see [`FvMesh::overreaching`]), `None` where there are none.
///
/// The least-squares gradient of a cell is `Σ v_j (φ_j − φ)` over its faces, so at a face a way `x` from
/// its centre the cell's value goes on to `φ + Σ s_j (φ_j − φ)` with `s_j = v_j·x`: `s_j` is how many times
/// over the value of neighbour `j` counts there, and `1 − Σ s_j` how much of its own value the cell sends on.
/// A cell overreaches where a neighbour counts more than once over, or where it sends on less than
/// [`OWN_SHARE`] of its own value. What comes in from upstream holds up to a half of that value too, through
/// the slope there: a cell that sends on less than comes back keeps more the faster it gets, and speeds up without end.
///
/// On a straight mesh, stretched or not, `|s_j|` and `Σ s_j` are a half at most (the two neighbours on
/// a line share the slope). On prisms, tetrahedra and polyhedra bent by up to 0.3 of their size neither came
/// to 0.75, and 1 cell in 12 000 sent on less than 0.4.
pub(crate) fn overreaching_cells(m: &FvMesh) -> Option<Vec<bool>> {
    let empty: Vec<bool> = m.mesh.patches().iter().map(|p| p.kind == PatchKind::Empty).collect();
    let (cc, ni) = (m.mesh.cell_centres(), m.n_internal());
    let over = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        let Some((inv, det)) = factored(m, &empty, c) else { return false };
        let faces = m.mesh.cell_faces(c);
        faces.iter().filter(|f| **f < ni).any(|&f| {
            // v_j·x = w_j d_j·(A⁻¹ x) with w_j = 1/|d_j|², as the matrix A is symmetric
            let q = apply(&inv, det, sub(m.mesh.face_centre_seen_by(f, c), cc[c]));
            let shares = faces.iter().map(|&j| match face_d(m, &empty, c, j) {
                FaceD::To(d) => dot(d, q) / dot(d, d),
                FaceD::Empty(..) => 0.0,
            });
            let (most, sum) = shares.fold((0.0f64, 0.0), |(most, sum), s| (most.max(s.abs()), sum + s));
            most > 1.0 || 1.0 - sum < OWN_SHARE
        })
    });
    over.contains(&true).then_some(over)
}

/// How badly the pressure gradient of every cell answers its divergence: the most that a pattern of pressures round the
/// cell can push its fluid the wrong way, as a share of what the same pattern does through its faces (see
/// [`FvMesh::mismatch`]).
///
/// The velocity of a cell counts at its face `f` with the share `a_f = w_f S_f` of the face's area, and the pressure beyond the
/// face counts in the cell's gradient with the coefficient `g_f` of the least-squares fit. Where `g_f = a_f / V` the two answer
/// each other, and the pressure that closes the flow only ever takes energy from what does not fit (Felten and Lund, J. Comput.
/// Phys. 215, 2006, 465). Where they do not, some patterns `y` of pressure differences give energy: the
/// least of `(Σ a_f y_f)·(Σ g_f y_f)` is below zero. With what a difference does through its face, `K_f = |S|²/(2 S·d)`, as
/// the measure of `y`, it is no less than `−(√(Σ|a_f|²/K_f · Σ|g_f|²/K_f) − Σ a_f·g_f/K_f)/2`, which is this
/// number: the least eigenvalue of a matrix of rank six, bounded by the sizes of its two factors.
///
/// It is 0 in an even, straight mesh, about `((r − 1)/(r + 1))²` where the cells grow by `r` from one to the next (0.008 for 1.2),
/// 0.06 on prisms, 0.14 on polyhedra, 0.19 on tetrahedra, up to several where the wall layers of a part bend, and more where a
/// crushed stack meets a core of ordinary cells.
pub(crate) fn mismatch(m: &FvMesh) -> Vec<f64> {
    let empty: Vec<bool> = m.mesh.patches().iter().map(|p| p.kind == PatchKind::Empty).collect();
    let (own, ni) = (m.mesh.owner(), m.n_internal());
    let geometry = m.diffusion();
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        // the pressure on a wall is the cell's own and what its gradient adds along the wall
        let mut a = [[0.0f64; 3]; 3];
        let mut add = |w: f64, x: V3, y: V3| (0..3).for_each(|i| (0..3).for_each(|j| a[i][j] += w * x[i] * y[j]));
        for &f in m.mesh.cell_faces(c) {
            match face_d(m, &empty, c, f) {
                FaceD::Empty(n, _) => add(1.0, n, n),
                FaceD::To(d) if f < ni => add(1.0 / dot(d, d), d, d),
                FaceD::To(d) => {
                    let s = m.mesh.face_areas()[f];
                    let k = dot(d, s) / dot(s, s);
                    add(1.0 / dot(d, d), d, s.map(|x| k * x));
                }
            }
        }
        let Some((inv, det)) = factor3(a) else { return 0.0 };
        let (mut aa, mut gg, mut ag) = (0.0, 0.0, 0.0);
        for &f in m.mesh.cell_faces(c).iter().filter(|f| **f < ni) {
            let FaceD::To(d) = face_d(m, &empty, c, f) else { continue };
            let share = if own[f] == c { m.weight[f] } else { m.weight[f] - 1.0 };
            let (g, s) = (apply(&inv, det, d.map(|x| x / dot(d, d))), m.area_seen_by(f, c).map(|x| share * x));
            let k = 0.5 * geometry[f][0] / geometry[f][1];
            aa += dot(s, s) / k;
            gg += dot(g, g) / k;
            ag += dot(s, g) / k;
        }
        (0.5 * ((aa * gg).sqrt() - ag)).max(0.0)
    })
}

/// The Barth–Jespersen limited gradient of [`cell_limited`], on any mesh.
#[allow(clippy::needless_range_loop)]
pub fn barth_jespersen(m: &FvMesh, phi: &ScalarField, g: &[V3]) -> Vec<V3> {
    // each cell on its own: the range of its own and its neighbours' values, then the
    // largest share of its gradient that keeps every face value inside that range
    (0..m.n_cells()).into_par_iter().map(|c| barth_jespersen_at(m, phi, g[c], c)).collect()
}

/// A face square to the gradient to within this share has the cell's own value, and the sign of what little the
/// gradient adds there is rounding: the front and back of a 2D mesh, the layers above and below in an extruded
/// one. The limiter passes over it. In a folded cell, whose centre lies outside its own faces, all other faces can be to one
/// side, and that sign alone then limited the gradient altogether or not at all.
const LEVEL: f64 = 1e-9;

/// The [`barth_jespersen`] limited gradient of one cell, from its gradient `g`.
#[allow(clippy::needless_range_loop)]
pub(crate) fn barth_jespersen_at(m: &FvMesh, phi: &ScalarField, g: V3, c: usize) -> V3 {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let (fc, cc) = (m.mesh.face_centres(), m.mesh.cell_centres());
    let v = &phi.cells;
    let ni = m.n_internal();
    let faces = m.mesh.cell_faces(c);
    let (mut lo, mut hi) = (v[c], v[c]);
    for &f in faces {
        let x = if f < ni {
            v[if own[f] == c { nb[f] } else { own[f] }]
        } else {
            phi.boundary[f - ni]
        };
        if x.is_finite() {
            lo = lo.min(x);
            hi = hi.max(x);
        }
    }
    let mut psi = 1.0f64;
    for &f in faces {
        let x = sub(if f < ni && own[f] != c { m.mesh.face_centre_seen_by(f, c) } else { fc[f] }, cc[c]);
        let d = dot(g, x);
        if d * d <= LEVEL * LEVEL * dot(g, g) * dot(x, x) {
            continue;
        }
        let r = (if d > 0.0 { hi } else { lo } - v[c]) / d;
        psi = psi.min(r.min(1.0));
    }
    [g[0] * psi, g[1] * psi, g[2] * psi]
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    /// The gradient of one field, of three at once, of one cell and of given differences is the same, in the
    /// cells of a crushed stack on a wall that folds too, where it is made another way than elsewhere.
    #[test]
    fn every_way_to_a_least_squares_gradient_gives_the_same_over_a_fold() {
        // 8 x 4 cells, of which the lowest row is 0.1 mm high, on a floor with a ridge in the middle
        let mut m = FvMesh::new(BlockMesh::new_2d(8, 4, [0.0, 0.0], [2.0, 1.0], 0.1).build().unwrap());
        let points = m.mesh.points().iter().map(|&[x, y, z]| {
            let y = if (y - 0.25).abs() < 1e-9 { 1e-4 } else { y };
            [x, y + 0.4 * (1.0 - (x - 1.0).abs()) * (1.0 - y), z]
        });
        let points = points.collect();
        m.set_points(points);
        let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::ZeroGradient);
        for (v, x) in phi.cells.iter_mut().zip(m.mesh.cell_centres()) {
            *v = (3.0 * x[0]).sin() + 1e3 * x[1];
        }
        phi.update_boundary(&m, None);
        let fac = factors(&m, &phi);
        assert!(m.crushed().cells.len() == 8 && fac.unfolded.len() >= 2, "{} of {} cells", fac.unfolded.len(), m.crushed().cells.len());

        let g = least_squares(&m, &phi);
        let close = |a: V3, b: V3| (0..3).all(|i| (a[i] - b[i]).abs() <= 1e-9 * (norm(b) + 1.0));
        for h in least_squares3(&m, [&phi; 3]) {
            assert!(h.iter().zip(&g).all(|(a, b)| close(*a, *b)));
        }
        assert!((0..m.n_cells()).all(|c| close(least_squares_at(&m, &phi, c), g[c])));
        // the differences of a linear field across the faces, given as its gradient there
        let slope = [2.0, -7.0, 0.0];
        for (v, x) in phi.cells.iter_mut().zip(m.mesh.cell_centres()) {
            *v = dot(slope, *x);
        }
        for (f, v) in phi.boundary.iter_mut().enumerate() {
            let f = f + m.n_internal();
            *v = phi.cells[m.mesh.owner()[f]] + dot(slope, m.delta[f]);
        }
        let of_faces = least_squares_of_faces(&m, &phi, &vec![slope; m.mesh.n_faces()]);
        let linear = least_squares(&m, &phi);
        assert!(of_faces.iter().zip(&linear).all(|(a, b)| close(*a, *b)));
        // exact away from the stack, and off by no more than the slope itself in it
        for (c, g) in linear.iter().enumerate() {
            let off = norm(fluidcraft_mesh::geom::sub(*g, slope)) / norm(slope);
            let crushed = m.crushed().cells.iter().any(|k| k.cell == c);
            assert!(off < if crushed { 0.6 } else { 1e-9 }, "cell {c}: {g:?}");
        }
    }
}
