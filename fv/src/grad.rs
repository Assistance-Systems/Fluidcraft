//! Cell gradients.
//!
//! * [`least_squares`]: weighted least squares over the face neighbours (and boundary face
//!   values). Exact for linear fields on any mesh, including warped faces; the default. (In the cells of
//!   crushed layers it is made from what stands on the faces instead.)
//! * [`green_gauss`]: Σ φ_f S_f / V with linearly interpolated face values. Cheap, but only
//!   first-order on skewed meshes.
//! * [`slopes_of_rises`] and [`through_faces`]: the slope of the pressure, which nobody gives on the walls, and how hard it pushes
//!   every cell. Where light fluid lies beside heavy both go by [`jumps`].

use crate::field::{Bc, ScalarField};
use crate::ops::Convection;
use crate::simple::coefficient::{ALIKE, UNLIKE};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::PatchKind;
use jumps::Jumps;
use rayon::prelude::*;

pub(crate) mod edges;
pub(crate) mod jumps;
pub(crate) mod layers;
pub(crate) mod openings;
pub(crate) mod walls;
pub(crate) mod warped;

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
    for k in &fac.by_faces {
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
    three_fits(m, &fac, |c, f| [at(phi[0], c, f), at(phi[1], c, f), at(phi[2], c, f)])
}

/// The slopes of the three components of a vector that has `rise(c, f)` more on the other side of the face `f` than in the cell `c`, as `c` sees it, by the
/// fit of [`least_squares`] for a field that is empty on the patches `empty`.
pub(crate) fn least_squares3_of_rises(m: &FvMesh, empty: Vec<bool>, rise: impl Fn(usize, usize) -> V3 + Sync) -> [Vec<V3>; 3] {
    three_fits(m, &factors_of(m, empty), rise)
}

fn three_fits(m: &FvMesh, fac: &Factors, rise: impl Fn(usize, usize) -> [f64; 3] + Sync) -> [Vec<V3>; 3] {
    let g = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| fit_with3(m, fac, c, |f| rise(c, f)));
    let (mut a, mut b, mut d) = (Vec::with_capacity(g.len()), Vec::with_capacity(g.len()), Vec::with_capacity(g.len()));
    for [x, y, z] in g {
        a.push(x);
        b.push(y);
        d.push(z);
    }
    for k in &fac.by_faces {
        for (i, g) in [&mut a, &mut b, &mut d].into_iter().enumerate() {
            g[k.cell] = k.gradient(|f, _| rise(k.cell, f)[i]);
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
    /// The cells of crushed stacks, whose gradient is made another way ([`by_faces`]).
    by_faces: Vec<ByFaces>,
}

impl Factors {
    /// How the gradient of the cell `c` is made if it is one of a crushed stack ([`by_faces`]).
    fn of_faces(&self, c: usize) -> Option<&ByFaces> {
        self.by_faces.binary_search_by_key(&c, |k| k.cell).ok().map(|i| &self.by_faces[i])
    }
}

/// A cell whose gradient is `Σ v Δφ` over its faces with these vectors `v` (see [`by_faces`]).
struct ByFaces {
    cell: usize,
    /// Each face with the vector from the cell's centre to its other side and `v`.
    faces: Vec<(usize, V3, V3)>,
}

impl ByFaces {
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
    /// The cells that lean over walls, by what the patches are, and whether those with a top are among them ([`walls::leaning_cells`]).
    leaning: Vec<(Vec<walls::Side>, bool, std::sync::Arc<walls::LeaningCells>)>,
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
    let by_faces = m.crushed().cells.iter().filter_map(|k| by_faces(m, &empty, k.cell)).collect();
    let f = std::sync::Arc::new(Factors { empty, inv, det, wd, by_faces });
    // a few patterns at most (velocity, pressure and scalars share most); fields that keep
    // changing their empty patches would otherwise grow it without end
    if cache.factors.len() >= 8 {
        cache.factors.remove(0);
    }
    cache.factors.push(f.clone());
    f
}

/// The gradient of the cell `c` of a crushed stack ([`FvMesh::crushed`]) from what stands on its faces (Gauss):
/// `Σ φ_f S_f / V`, with a value on each face that lies between the two cells' by the distance to it.
/// `None` where a rotational period turns the values of the cell across, which `periodic` adds to the plain fit.
///
/// The least-squares fit takes the difference to every neighbour as if it stood on a whole side of the cell.
/// Two things went wrong with that in such a stack. Where the wall folds, the cells beside a thin one lie many
/// times its height out of its plane, and the steep slope across it went on for the whole way to them: a pressure
/// that changed by 400 m²/s² through a stack had a slope of 10⁶ m/s² along the wall, where 10³ was right. And where
/// the wall ends in a strip narrower than the cells beside it, as the snapped wall does at the square edge of a
/// plate, the way to the next cell is many times the strip's width: a low pressure on the strip drove water of
/// 0.6 m/s past it at 2.7 m/s, and at 1.5 m/s with this gradient. (Neighbours laid into the plane of the layers help
/// against the first and make the second run away.) The force on a cell is what stands on its faces, each with the area it has.
///
/// The price is that a field that is linear in space gets a slope that is off where the middle of a face is off the
/// line between the two centres: the cells of a crushed stack at a fold, or beside a thicker one, are of first order.
fn by_faces(m: &FvMesh, empty: &[bool], c: usize) -> Option<ByFaces> {
    let (own, sf, ni) = (m.mesh.owner(), m.mesh.face_areas(), m.n_internal());
    let volume = m.mesh.cell_volumes()[c];
    let mut faces = vec![];
    for &f in m.mesh.cell_faces(c) {
        if f < ni && m.rotation(f).is_some() {
            return None;
        }
        // (an empty face has the cell's own value)
        let FaceD::To(d) = face_d(m, empty, c, f) else { continue };
        // how far the value on the face is on the way to the one beyond it
        let (out, way) = match own[f] == c {
            true if f < ni => (1.0, 1.0 - m.weight[f]),
            true => (1.0, 1.0),
            false => (-1.0, m.weight[f]),
        };
        faces.push((f, d, sf[f].map(|s| out * way * s / volume)));
    }
    Some(ByFaces { cell: c, faces })
}

/// The cells of crushed stacks whose gradients are made of what stands on their faces ([`by_faces`]).
pub(crate) fn made_by_faces(m: &FvMesh) -> impl Iterator<Item = usize> + '_ {
    let turns = |c: usize| m.mesh.cell_faces(c).iter().any(|&f| f < m.n_internal() && m.rotation(f).is_some());
    m.crushed().cells.iter().map(|k| k.cell).filter(move |&c| !turns(c))
}

/// The cells whose gradient [`least_squares`] makes from what stands on their faces ([`by_faces`]), for a field that is
/// empty on the patches `empty`: each with the vector `v` of every one of its faces, in their order. For the graphics card.
#[cfg(feature = "gpu")]
pub(crate) fn cells_by_faces(m: &FvMesh, empty: &[bool]) -> Vec<(usize, Vec<V3>)> {
    let of_faces = |k: ByFaces| {
        let v = |f: &usize| k.faces.iter().find(|(g, ..)| g == f).map_or([0.0; 3], |&(.., v)| v);
        (k.cell, m.mesh.cell_faces(k.cell).iter().map(v).collect())
    };
    m.crushed().cells.iter().filter_map(|k| by_faces(m, empty, k.cell)).map(of_faces).collect()
}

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
    let empty = || phi.bcs.iter().map(|b| *b == Bc::Empty).collect::<Vec<bool>>();
    match m.crushed().holds(c).then(|| by_faces(m, &empty(), c)).flatten() {
        Some(k) => k.gradient(dphi),
        None => fit(m, phi, c, dphi),
    }
}

/// How much a field rises over every face, from its owner's centre to the other side: the neighbour's centre, or the
/// boundary's own value.
pub(crate) fn rises(m: &FvMesh, phi: &ScalarField) -> Vec<f64> {
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| if f < ni { phi.cells[nb[f]] } else { phi.boundary[f - ni] } - phi.cells[own[f]])
}

/// The gradient of a field over every cell, made of its values on the faces, Σ φ_f S_f / V. For the pressure this is the
/// force on the fluid in the cell, and through a face it pushes the one cell as hard as the other, the opposite way. The
/// slopes of [`least_squares`] promise nothing of the kind: with them as the force the fluid got momentum from nowhere,
/// most of it on triangles, on tetrahedra and where the cells change their size, and noise in the flow could grow on it.
///
/// `rise` is how much the field rises over every face ([`rises`]) and `slope` its slopes in the cells. On an inner face its value
/// lies on the straight line between the two centres, and the mean of their slopes takes it from there to the middle of the
/// face. `phi` says which faces are empty.
///
/// Thin cells with six faces or more ([`FvMesh::thin_boxes`]) keep their slope. The sides of a thin cell may lean by many of its
/// thicknesses, and what the pressure does along the layer then pushes across it through them, much of it to be taken away
/// again by the top and the bottom. In a stream with friction over layers 24 to 300 times as long as thick, with every point moved at
/// random, noise died out on 13 of 36 meshes of boxes with the force through the faces, and on 34 with the slopes. On triangles
/// and tetrahedra it is no better with them. The thin prisms of layers on a wall of triangles keep theirs where a side leans
/// (`layers::leans_on_a_triangle`), and so do thin wedges that meet in an axis (`layers::round_an_axis`).
///
/// The faces of a crushed stack's cells ([`by_faces`]) keep the value on the line between the two centres, as in their slopes: where the
/// stack folds the middle of the face lies many times the cell's thickness off that line, and with the steep slope across the stack so far.
pub(crate) fn through_faces(m: &FvMesh, phi: &ScalarField, rise: &[f64], slope: &[V3]) -> Vec<V3> {
    through_faces_of(m, phi, rise, slope, None)
}

/// [`through_faces`] for the pressure in a fluid whose density changes from cell to cell ([`Jumps`]). Where the shares of the two cells go by mass
/// the way from the line between the centres to the middle of the face is the part of it along the face.
pub(crate) fn through_faces_of(m: &FvMesh, phi: &ScalarField, rise: &[f64], slope: &[V3], jumps: Option<Jumps>) -> Vec<V3> {
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    let vol = m.mesh.cell_volumes();
    let mut aside = crate::team::map(ni, crate::par::MIN_LEN, |f| {
        let (p, beyond, (w, way)) = (own[f], m.from_neighbour(f, slope[nb[f]]), beside_the_line(m, f, jumps));
        (0..3).map(|k| (w * slope[p][k] + (1.0 - w) * beyond[k]) * way[k]).sum::<f64>()
    });
    for f in made_by_faces(m).flat_map(|c| m.mesh.cell_faces(c)).filter(|f| **f < ni) {
        aside[*f] = 0.0;
    }
    let thin = m.thin_boxes();
    let warped = m.warped_faces();
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        if thin.is_some_and(|t| t[c]) {
            return slope[c];
        }
        let mut g = warped.map_or([0.0; 3], |w| slope[c].map(|g| w.more(c) * g));
        for &f in m.mesh.cell_faces(c) {
            // the value on the face over that of the cell, along the outward normal
            let over = if f >= ni {
                if *phi.bc_of(m, f) == Bc::Empty {
                    continue;
                }
                rise[f]
            } else if own[f] == c {
                jumps.map_or_else(|| 1.0 - m.weight[f], |j| j.over(m, f)) * rise[f] + aside[f]
            } else {
                jumps.map_or_else(|| m.weight[f], |j| 1.0 - j.over(m, f)) * rise[f] - aside[f]
            };
            let s = m.area_seen_by(f, c);
            (0..3).for_each(|k| g[k] += over * s[k]);
            let share = |f: usize| jumps.map_or_else(|| m.share_of_way(f), |j| j.along(m, f, m.share_of_way(f)));
            let on_face = || if f < ni { crate::ops::interpolate3(share(f), slope[own[f]], m.from_neighbour(f, slope[nb[f]])) } else { slope[c] };
            if let Some(push) = warped.and_then(|w| w.push(f, on_face)) {
                let push = if own[f] == c { push } else { m.from_owner(f, push).map(|p| -p) };
                (0..3).for_each(|k| g[k] += push[k]);
            }
        }
        g.map(|g| g / vol[c])
    })
}

/// The way from the line between the centres of its two cells to the middle of the inner face `f`, and the owner's share of the slopes that the field goes that way with.
fn beside_the_line(m: &FvMesh, f: usize, jumps: Option<Jumps>) -> (f64, V3) {
    let (fc, c) = (m.mesh.face_centres()[f], m.mesh.cell_centres()[m.mesh.owner()[f]]);
    let (w, over) = jumps.map_or((m.weight[f], 1.0 - m.weight[f]), |j| (j.along(m, f, m.weight[f]), j.over(m, f)));
    let mut way: V3 = std::array::from_fn(|k| fc[k] - c[k] - over * m.delta[f][k]);
    if jumps.is_some_and(|j| j.by_mass) {
        let s = m.mesh.face_areas()[f];
        let across = dot(way, s) / dot(s, s);
        way = std::array::from_fn(|k| way[k] - across * s[k]);
    }
    (w, way)
}

/// What [`through_faces_of`] gives the cell `c`, times its volume, for a pressure that is `value` there and has the slope `slope`, and is nothing in the cells next to it.
/// Nobody gives it on the patches that are `closed`.
pub(crate) fn push_of_its_own(m: &FvMesh, closed: &[bool], c: usize, value: f64, slope: V3, jumps: Option<Jumps>) -> V3 {
    let (own, ni) = (m.mesh.owner(), m.n_internal());
    let mut push = [0.0; 3];
    for &f in m.mesh.cell_faces(c) {
        let s = m.area_seen_by(f, c);
        // the value on the face over that of the cell, along the outward normal
        let over = if f >= ni {
            let (d, patch) = (m.delta[f], m.face_patch[f - ni]);
            match m.mesh.patches()[patch].kind {
                fluidcraft_mesh::PatchKind::Empty => continue,
                _ if closed[patch] => dot(slope, d) - dot(slope, s) * dot(d, s) / dot(s, s),
                _ => -value,
            }
        } else {
            let (w, way) = beside_the_line(m, f, jumps);
            let over = jumps.map_or_else(|| m.share_of_way(f), |j| j.over(m, f));
            if own[f] == c {
                w * dot(slope, way) - over * value
            } else {
                (1.0 - over) * value - (1.0 - w) * dot(m.from_neighbour(f, slope), way)
            }
        };
        (0..3).for_each(|k| push[k] += over * s[k]);
    }
    push
}

/// The slopes `slope` of a field that rises by `rise(c, f)` over every face `f` of the cell `c`, as the face's owner sees it, held in the cells that give way ([`FvMesh::giving_way`]) until
/// what they give on the faces lies between what the field rises by there. For [`through_faces`].
///
/// On triangles many times as long as high the way from the line between two centres to the middle of the face is long, and it goes
/// along the cell. Noise in the pressure then makes a push across the cell that is as many times as large, and a stream
/// through uneven triangles 32 times as long as high did not stay even. The other cells keep their slopes, which are exact
/// where the pressure changes evenly: with the slopes held also where only a neighbour counts for much ([`MOST`]) the flow round a ball
/// ran away.
pub(crate) fn held_to_rises(m: &FvMesh, phi: &ScalarField, rise: impl Fn(usize, usize) -> f64 + Sync, slope: Vec<V3>) -> Vec<V3> {
    let Some(held) = m.giving_way() else { return slope };
    let (own, ni) = (m.mesh.owner(), m.n_internal());
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        if !held[c] {
            return slope[c];
        }
        let (mut lo, mut hi) = (0.0f64, 0.0f64);
        for &f in m.mesh.cell_faces(c) {
            if f >= ni && *phi.bc_of(m, f) == Bc::Empty {
                continue;
            }
            let r = if own[f] == c { rise(c, f) } else { -rise(c, f) };
            (lo, hi) = (lo.min(r), hi.max(r));
        }
        let share = share_between(m, c, slope[c], lo, hi);
        slope[c].map(|g| g * share)
    })
}

/// The gradient that [`least_squares`] gives a field which rises by `rise[f]` over every face, from its owner's centre to the other
/// side (`phi` says which faces are empty): what a force that asks for these rises of the pressure is in the cells
/// (`simple::ways`).
pub(crate) fn least_squares_of_rises(m: &FvMesh, phi: &ScalarField, rise: &[f64]) -> Vec<V3> {
    slopes_of_rises(m, phi.bcs.iter().map(|b| *b == Bc::Empty).collect(), rise, &[])
}

/// The least-squares fit of [`least_squares`] with the difference across every face, from its owner to the other side (`phi` on
/// the two sides, the boundary value on the boundary), changed by `change(f, difference)` first. (The cells of crushed layers
/// are fitted as all others here.)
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
    lines_through(m, &factors_of(m, closed), along)
}

fn lines_through(m: &FvMesh, fac: &Factors, along: impl Fn(usize) -> f64 + Sync) -> Vec<V3> {
    let ni = m.n_internal();
    let own = m.mesh.owner();
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| fit_with(m, fac, c, |f, _| if f >= ni || own[f] == c { along(f) } else { -along(f) }))
}

/// The slopes of a pressure that rises by `rise[f]` over every face, from its owner's centre to the other side. Nobody gives it on the patches
/// `closed`: there it rises by `over[b]` over the way across the cell to the face `b` of the boundary, by nothing where `over` is empty. They are the
/// fit of [`fit_lines`], and in the cells of crushed stacks made of what stands on the faces ([`by_faces`]), on a closed one the cell's own value and `over[b]`.
pub(crate) fn slopes_of_rises(m: &FvMesh, closed: Vec<bool>, rise: &[f64], over: &[f64]) -> Vec<V3> {
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let fac = factors_of(m, closed);
    let mut slope = lines_through(m, &fac, |f| rise[f]);
    for k in &fac.by_faces {
        slope[k.cell] = k.gradient(|f, _| if f >= ni || own[f] == k.cell { rise[f] } else { -rise[f] });
    }
    for (b, over) in over.iter().enumerate().filter(|o| *o.1 != 0.0) {
        let (c, add) = (own[ni + b], of_closed_face(m, &fac, ni + b));
        (0..3).for_each(|i| slope[c][i] += over * add[i]);
    }
    slope
}

/// What a change of 1 from the cell behind each face `f` of the boundary to that face adds to the slope that [`least_squares`] gives the cell. Nothing of it goes
/// through the patches that are `empty`.
pub(crate) fn shares_of_faces(m: &FvMesh, empty: Vec<bool>, faces: impl Iterator<Item = usize>) -> Vec<V3> {
    let fac = factors_of(m, empty);
    faces.map(|f| share_of(m, &fac, f)).collect()
}

fn share_of(m: &FvMesh, fac: &Factors, f: usize) -> V3 {
    let (c, unit) = (m.mesh.owner()[f], |g: usize, _: V3| if g == f { 1.0 } else { 0.0 });
    fac.of_faces(c).map_or_else(|| fit_with(m, fac, c, unit), |k| k.gradient(unit))
}

/// What each closed face `f` of the boundary adds to the slope that [`slopes_of_rises`] gives its cell, for a rise of 1 across it.
pub(crate) fn slopes_of_closed_faces(m: &FvMesh, closed: Vec<bool>, faces: impl Iterator<Item = usize>) -> Vec<V3> {
    let fac = factors_of(m, closed);
    faces.map(|f| of_closed_face(m, &fac, f)).collect()
}

fn of_closed_face(m: &FvMesh, fac: &Factors, f: usize) -> V3 {
    let (c, s) = (m.mesh.owner()[f], m.mesh.face_areas()[f]);
    if fac.of_faces(c).is_some() {
        return s.map(|s| s / m.mesh.cell_volumes()[c]);
    }
    let far = dot(m.delta[f], s);
    if fac.det[c] == 0.0 || far <= 0.0 {
        return [0.0; 3];
    }
    apply(&fac.inv[c], fac.det[c], s.map(|s| s / far))
}

/// What [`fit_lines`] on the patches `closed` keeps of the mesh, for the graphics card: the inverse of every cell's matrix in six planes
/// (xx, xy, xz, yy, yz, zz; zero where it is singular), and the vectors that take what crosses a face of the boundary to the right-hand
/// side: the rise over the face where the value is given, and `over` where it is not.
#[cfg(feature = "gpu")]
pub(crate) fn lines_of(m: &FvMesh, closed: Vec<bool>) -> (Vec<f64>, Vec<V3>) {
    let (n, ni) = (m.n_cells(), m.n_internal());
    let fac = factors_of(m, closed);
    let mut inverse = vec![0.0; 6 * n];
    for (c, (inv, det)) in fac.inv.iter().zip(&fac.det).enumerate().filter(|(_, (_, det))| **det != 0.0) {
        for (plane, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
            inverse[plane * n + c] = inv[i][j] / det;
        }
    }
    let sides = (ni..m.mesh.n_faces()).map(|f| {
        let (s, k) = (m.mesh.face_areas()[f], m.face_patch[f - ni]);
        let far = dot(m.delta[f], s);
        match (fac.empty[k], m.mesh.patches()[k].kind == PatchKind::Empty || far <= 0.0) {
            (false, _) => fac.wd[f],
            (true, false) => s.map(|s| s / far),
            (true, true) => [0.0; 3],
        }
    });
    (inverse, sides.collect())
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

/// The gradient `g` of `phi` as convection with `scheme` takes it, over the ways of [`FvMesh::way`].
///
/// It is [`cell_limited`], and for the schemes that carry a cell's value to its faces with it (linear upwind, and the upwind part of
/// the hybrid scheme) the limited one in the cells that overreach too ([`FvMesh::overreaching`]), on a good mesh as well. The others
/// only ask a gradient how far they may go towards the next cell's value. The thin cells of a layer that bends have slopes of their own,
/// which are never limited ([`layers`]).
pub fn for_convection(m: &FvMesh, phi: &ScalarField, g: &[V3], scheme: Convection) -> Vec<V3> {
    let over = m.overreaching().filter(|_| extrapolates(scheme));
    over_layers(m, phi, g, |c| m.poor || over.is_some_and(|o| o[c]))
}

/// [`for_convection`] with the gradient limited in every cell, but the thin ones of a layer that bends.
pub fn limited_for_convection(m: &FvMesh, phi: &ScalarField, g: &[V3]) -> Vec<V3> {
    over_layers(m, phi, g, |_| true)
}

/// [`for_convection`] without a limiter anywhere: only the thin cells of a layer that bends have other slopes than `g`. `None` where there
/// are no such cells.
pub fn unlimited_for_convection(m: &FvMesh, phi: &ScalarField, g: &[V3]) -> Option<Vec<V3>> {
    m.bent_layers().map(|_| over_layers(m, phi, g, |_| false))
}

/// The slopes of [`layers`] in the thin cells of layers that bend, and in the others `g`, limited in those that `limit` names.
fn over_layers(m: &FvMesh, phi: &ScalarField, g: &[V3], limit: impl Fn(usize) -> bool + Sync) -> Vec<V3> {
    let layers = m.bent_layers();
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| match layers.filter(|l| l.holds(c)) {
        Some(l) => l.slope(m, phi, g[c], c, |_, o| phi.cells[o]),
        None if limit(c) => barth_jespersen_at(m, phi, g[c], c),
        None => g[c],
    })
}

/// Whether `scheme` carries the value of a cell to its faces with the cell's gradient.
pub(crate) fn extrapolates(scheme: Convection) -> bool {
    matches!(scheme, Convection::LinearUpwind | Convection::Hybrid)
}

/// How many times over the value of a neighbour may count at most (see [`overreaching_cells`]).
const MOST: f64 = 0.7;
/// How much of its own value a cell must send on at least (see [`overreaching_cells`]).
const OWN_SHARE: f64 = 0.4;

/// What the gradient of the cell `c` ([`least_squares`]) makes of the values round it at the inner faces: how many times over the value
/// of a neighbour counts there at most, and how much of its own value the cell sends on at least ([`overreaching_cells`]). `None` where
/// the gradient cannot be found.
///
/// On a side of the domain the value may be given, or it may be the cell's own, as along a symmetry plane that a stream glides along. The
/// mesh does not say which. With `given` all sides count as the first, and else each the way that leaves the cell with less.
fn shares(m: &FvMesh, empty: &[bool], c: usize, given: bool) -> Option<(f64, f64)> {
    let (cc, ni, faces) = (m.mesh.cell_centres(), m.n_internal(), m.mesh.cell_faces(c));
    let add = |(most, sum): (f64, f64), (j, s): (usize, f64)| (most.max(s.abs()), sum + if j < ni || given { s } else { s.max(0.0) });
    let over = |of: &dyn Fn(V3, f64) -> (f64, f64)| {
        faces.iter().filter(|f| **f < ni).fold((0.0f64, 1.0f64), |(most, own), &f| {
            let (most, sum) = of(sub(m.mesh.face_centre_seen_by(f, c), cc[c]), most);
            (most, own.min(1.0 - sum))
        })
    };
    if let Some(k) = m.crushed().holds(c).then(|| by_faces(m, empty, c)).flatten() {
        return Some(over(&|x, most| k.faces.iter().map(|&(j, _, v)| (j, dot(v, x))).fold((most, 0.0), add)));
    }
    let (inv, det) = factored(m, empty, c)?;
    Some(over(&|x, most| {
        // v_j·x = w_j d_j·(A⁻¹ x) with w_j = 1/|d_j|², as the matrix A is symmetric
        let q = apply(&inv, det, x);
        let shares = faces.iter().map(|&j| match face_d(m, empty, c, j) {
            FaceD::To(d) => (j, dot(d, q) / dot(d, d)),
            FaceD::Empty(..) => (j, 0.0),
        });
        shares.fold((most, 0.0), add)
    }))
}

/// Which patches are the empty sides of a 2D mesh.
fn empty_patches(m: &FvMesh) -> Vec<bool> {
    m.mesh.patches().iter().map(|p| p.kind == PatchKind::Empty).collect()
}

/// The cells that overreach (see [`FvMesh::overreaching`]), `None` where there are none.
///
/// The gradient of a cell is `Σ v_j (φ_j − φ)` over its faces, so at a face a way `x` from
/// its centre the cell's value goes on to `φ + Σ s_j (φ_j − φ)` with `s_j = v_j·x`: `s_j` is how many times
/// over the value of neighbour `j` counts there, and `1 − Σ s_j` how much of its own value the cell sends on.
/// A cell overreaches where a neighbour counts more than [`MOST`] times over, or where it sends on less than
/// [`OWN_SHARE`] of its own value. What comes in from upstream holds up to a half of that value too, through
/// the slope there: a cell that sends on less than comes back keeps more the faster it gets, and speeds up without end.
///
/// On a straight mesh, stretched or not, `|s_j|` and `Σ s_j` are a half at most (the two neighbours on
/// a line share the slope). On boxes, prisms, tetrahedra and polyhedra as long as high, uneven by up to 0.3 of their size, no neighbour came
/// to 0.7, and no cell sent on less than 0.4. A neighbour could count once over until 2026-12-26, and noise in an even stream grew
/// for it on 7 of 54 meshes of uneven boxes in space 8 to 32 times as long as high.
///
/// The sides of the domain counted as if their values were given until 2026-12-30. Beside a symmetry plane, in layers of flat prisms such as
/// lie on a wall, a cell that sent on 0.01 of its own value was then taken to send on more than 0.4, and noise grew there: in a stream
/// without a turbulence model on 6 of 24 meshes 2 to 48 times as long as thick. Now it dies out on 23 of them and grows on none.
pub(crate) fn overreaching_cells(m: &FvMesh) -> Option<Vec<bool>> {
    marks(m, |m, empty, c| shares(m, empty, c, false).is_some_and(|(most, own)| most > MOST || own < OWN_SHARE))
}

/// How much of its slopes a cell keeps where they take the velocity to its faces ([`crate::periodic::slopes_to_faces`]): all in most cells. One that overreaches
/// ([`overreaching_cells`]) beside a cell many times thinner than itself keeps as much as lets no neighbour count more than [`MOST`] times over and sends on
/// [`OWN_SHARE`] of its own value (from [`ALIKE`] to [`UNLIKE`] times as thick the hold comes on by and by). `None` where all keep them whole.
///
/// It goes by the mesh alone, and is the same for the whole velocity. These slopes are part of how the pressure and the velocity answer each other, and what is
/// asked there must not hang on the flow. (The thin cells of layers that bend keep the slopes of their own, [`layers`].) With a limiter for each component
/// (Barth–Jespersen) a stream along a wall had other slopes along x, y and z. The part of it across the wall is a small difference of these, and the limiter turned
/// it round: a cell like a wedge over the thin layers on a propeller's blade sent to the layer twice of what the iteration had changed in it, and its velocity went up
/// and down by 0.8 m/s from one iteration to the next.
///
/// Beside cells of its own size such a cell brings no harm, and what is held is lost: with the hold on all that overreach thick oil that creeps to a wall pressed on it
/// with errors half as large again on tetrahedra, and noise in a stream through flat ones took twice as long to die out.
pub(crate) fn kept_slopes(m: &FvMesh) -> Option<Vec<f64>> {
    let (over, empty) = (m.overreaching()?, empty_patches(m));
    let keeps = |(most, own): (f64, f64)| (MOST / most).min((1.0 - OWN_SHARE) / (1.0 - own)).min(1.0);
    let holds = |c: usize| ((over_the_thinnest(m, c) - ALIKE) / (UNLIKE - ALIKE)).clamp(0.0, 1.0);
    let keep = |c: usize| if over[c] && !m.in_bent_layer(c) { 1.0 - holds(c) * (1.0 - shares(m, &empty, c, false).map_or(1.0, keeps)) } else { 1.0 };
    let kept = crate::team::map(m.n_cells(), crate::par::MIN_LEN, keep);
    kept.iter().any(|k| *k < 1.0).then_some(kept)
}

/// How many times as thick as the thinnest cell beside it the cell `c` is, by the ways of the two to the face between them.
fn over_the_thinnest(m: &FvMesh, c: usize) -> f64 {
    let share = |f: usize| if m.mesh.owner()[f] == c { m.share_of_way(f) } else { 1.0 - m.share_of_way(f) };
    m.mesh.cell_faces(c).iter().filter(|f| **f < m.n_internal()).map(|&f| share(f) / (1.0 - share(f))).fold(1.0, f64::max)
}

/// The cells that send on less than [`OWN_SHARE`] of their own value ([`overreaching_cells`]), but for those in layers that have their
/// own slopes ([`layers`]) and for thin boxes ([`FvMesh::thin_boxes`]). `None` where there are none.
///
/// The sides of the domain count as given here. This is for the pressure ([`held_to_rises`]), and with the other way of counting so many
/// more cells of flat tetrahedra were held that noise grew on 18 of 24 meshes at a relaxation of 0.3, instead of on 4.
///
/// In a thin box the slope itself is what pushes the fluid ([`through_faces`]). Held, it is nothing wherever the pressure is higher, or
/// lower, than in all the cells around, and then no pressure moves the fluid there. One such cell, at the trailing edge of a ship
/// propeller's blade with four smaller ones beside it, lost a run on 493 000 cells: the suction that the rule at closed sides asks for
/// (`simple/walls.rs`) grew in every iteration and was never answered.
pub(crate) fn giving_way(m: &FvMesh) -> Option<Vec<bool>> {
    let boxes = m.thin_boxes();
    let gives = |m: &FvMesh, empty: &[bool], c: usize| shares(m, empty, c, true).is_some_and(|(_, own)| own < OWN_SHARE) && !m.in_bent_layer(c);
    marks(m, |m, empty, c| !boxes.is_some_and(|b| b[c]) && gives(m, empty, c))
}

/// The cells that `holds(m, which patches are empty, cell)` is true of, `None` where there are none.
fn marks(m: &FvMesh, holds: impl Fn(&FvMesh, &[bool], usize) -> bool + Sync) -> Option<Vec<bool>> {
    let empty = empty_patches(m);
    let marks = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| holds(m, &empty, c));
    marks.contains(&true).then_some(marks)
}

/// How badly the pressure gradient of every cell answers its divergence: the most that a pattern of pressures round the
/// cell can push its fluid the wrong way, as a share of what the same pattern does through its faces (see
/// [`FvMesh::mismatch`]).
///
/// The velocity of a cell counts at its face `f` with the share `a_f = w_f S_f` of the face's area, and the pressure beyond the
/// face counts in the cell's gradient ([`least_squares`]) with the coefficient `g_f`. Where `g_f = a_f / V` the two answer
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
        // the pressure on a wall is the cell's own and what its gradient adds along the wall: with the part `n` of the way
        // to the wall that goes straight at it, the difference there is `g·(d − n)`
        let straight = |f: usize, d: V3| {
            let s = m.mesh.face_areas()[f];
            s.map(|x| dot(d, s) / dot(s, s) * x)
        };
        let crushed = m.crushed().holds(c).then(|| by_faces(m, &empty, c)).flatten();
        let mut a = [[0.0f64; 3]; 3];
        (0..3).for_each(|i| a[i][i] = if crushed.is_some() { 1.0 } else { 0.0 });
        let mut add = |w: f64, x: V3, y: V3| (0..3).for_each(|i| (0..3).for_each(|j| a[i][j] += w * x[i] * y[j]));
        // the faces inside the mesh, each with the vector the difference across it counts with
        let mut across: Vec<(usize, V3)> = vec![];
        if let Some(k) = &crushed {
            for &(f, d, v) in &k.faces {
                if f < ni {
                    across.push((f, v));
                } else {
                    add(-1.0, v, sub(d, straight(f, d)));
                }
            }
        } else {
            for &f in m.mesh.cell_faces(c) {
                match face_d(m, &empty, c, f) {
                    FaceD::Empty(n, _) => add(1.0, n, n),
                    FaceD::To(d) if f < ni => {
                        add(1.0 / dot(d, d), d, d);
                        across.push((f, d.map(|x| x / dot(d, d))));
                    }
                    FaceD::To(d) => add(1.0 / dot(d, d), d, straight(f, d)),
                }
            }
        }
        let Some((inv, det)) = factor3(a) else { return 0.0 };
        let (mut aa, mut gg, mut ag) = (0.0, 0.0, 0.0);
        for (f, v) in across {
            let share = if own[f] == c { m.weight[f] } else { m.weight[f] - 1.0 };
            let (g, s) = (apply(&inv, det, v), m.area_seen_by(f, c).map(|x| share * x));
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
pub(crate) fn barth_jespersen_at(m: &FvMesh, phi: &ScalarField, g: V3, c: usize) -> V3 {
    barth_jespersen_among(m, phi, g, c, |_, o| phi.cells[o])
}

/// [`barth_jespersen_at`] with `across(f, o)` for the value of cell `o` on the other side of face `f`.
#[allow(clippy::needless_range_loop)]
pub(crate) fn barth_jespersen_among(m: &FvMesh, phi: &ScalarField, g: V3, c: usize, across: impl Fn(usize, usize) -> f64) -> V3 {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let v = &phi.cells;
    let ni = m.n_internal();
    let (mut lo, mut hi) = (v[c], v[c]);
    for &f in m.mesh.cell_faces(c) {
        let x = if f < ni { across(f, if own[f] == c { nb[f] } else { own[f] }) } else { phi.boundary[f - ni] };
        if x.is_finite() {
            lo = lo.min(x);
            hi = hi.max(x);
        }
    }
    let psi = share_between(m, c, g, lo - v[c], hi - v[c]);
    [g[0] * psi, g[1] * psi, g[2] * psi]
}

/// How much of the gradient `g` the cell `c` can keep without giving any of its faces a value more than `hi` over its own or, with `lo`
/// below zero, more than that under it.
fn share_between(m: &FvMesh, c: usize, g: V3, lo: f64, hi: f64) -> f64 {
    let (own, ni) = (m.mesh.owner(), m.n_internal());
    let (fc, cc) = (m.mesh.face_centres(), m.mesh.cell_centres());
    let mut psi = 1.0f64;
    for &f in m.mesh.cell_faces(c) {
        let x = sub(if f < ni && own[f] != c { m.mesh.face_centre_seen_by(f, c) } else { fc[f] }, cc[c]);
        let d = dot(g, x);
        if d * d <= LEVEL * LEVEL * dot(g, g) * dot(x, x) {
            continue;
        }
        let r = if d > 0.0 { hi } else { lo } / d;
        psi = psi.min(r.min(1.0));
    }
    psi
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PolyMesh;

    const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];

    /// Cells of `shape`, `long` times as long as high and uneven by the share `uneven` of their size, in a plane or in space.
    fn cells(shape: CellShape, long: f64, uneven: f64, plane: bool) -> PolyMesh {
        let block = if plane { BlockMesh::new_2d(12, 8, [0.0; 2], [12.0 * long, 8.0], 1.0) } else { BlockMesh::new([10, 7, 7], [0.0; 3], [10.0 * long, 7.0, 7.0]) };
        block.shape(shape).distort(uneven).build().unwrap()
    }

    #[test]
    fn cells_about_as_long_as_high_do_not_overreach() {
        for (shape, plane) in SHAPES.into_iter().flat_map(|s| [(s, true), (s, false)]).filter(|(s, plane)| !(*plane && *s == CellShape::Tet)) {
            for uneven in [0.0, 0.1, 0.2, 0.3] {
                let m = FvMesh::new(cells(shape, 1.0, uneven, plane));
                let empty = empty_patches(&m);
                let (most, own) = (0..m.n_cells()).filter_map(|c| shares(&m, &empty, c, false)).fold((0.0f64, 1.0f64), |a, b| (a.0.max(b.0), a.1.min(b.1)));
                println!("{shape:?}, in a plane {plane}, uneven by {uneven}: a neighbour counts {most:.2} times at most, the cell itself {own:.2} at least");
                assert!(m.overreaching().is_none(), "{shape:?}, in a plane {plane}, uneven by {uneven}: {most}, {own}");
            }
        }
    }

    #[test]
    fn the_velocitys_slopes_are_held_as_far_as_the_mesh_says() {
        for (shape, plane) in [(CellShape::Prism, true), (CellShape::Tet, false)] {
            let mut mesh = cells(shape, 32.0, 0.2, plane);
            assert!(FvMesh::new(mesh.clone()).overreaching().is_some() && FvMesh::new(mesh.clone()).kept_slopes().is_none(), "{shape:?}, cells of one size");
            // (the lowest row pressed flat)
            mesh.set_points(mesh.points().iter().map(|&[x, y, z]| [x, if y < 1.0 { 0.15 * y } else { y - 0.85 }, z]).collect());
            let m = FvMesh::new(mesh);
            let (over, kept) = (m.overreaching().unwrap(), m.kept_slopes().unwrap());
            let (empty, mut held) = (empty_patches(&m), [0; 2]);
            for c in 0..m.n_cells() {
                let thicker = over_the_thinnest(&m, c);
                if !over[c] || m.in_bent_layer(c) || thicker <= ALIKE {
                    assert_eq!(kept[c], 1.0, "{shape:?}, cell {c}");
                    continue;
                }
                // what a neighbour counts for with what is kept, and the cell itself
                let (most, own) = shares(&m, &empty, c, false).unwrap();
                let (most, own) = (kept[c] * most, 1.0 - kept[c] * (1.0 - own));
                let (as_much, whole) = (most < MOST + 1e-12 && own > OWN_SHARE - 1e-12, thicker >= UNLIKE);
                assert!(kept[c] < 1.0 && (most > MOST - 1e-12 || own < OWN_SHARE + 1e-12) && as_much == whole, "{shape:?}, cell {c}, {thicker} times as thick: {most}, {own}");
                held[usize::from(whole)] += 1;
            }
            println!("{shape:?}: {held:?} of {} cells keep a part of their slopes", m.n_cells());
            assert!(held[0] > 0 && held[1] > 0, "{shape:?}: {held:?}");
        }
    }

    #[test]
    fn the_pressures_slopes_are_held_only_in_cells_that_give_way() {
        // triangles 32 times as long as high in a pressure that is noise
        let m = FvMesh::new(cells(CellShape::Prism, 32.0, 0.2, true));
        let giving = m.giving_way().expect("such triangles give way").to_vec();
        assert!(giving.contains(&false));
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        p.bcs = m.mesh.patches().iter().map(|k| if k.kind == PatchKind::Empty { Bc::Empty } else { Bc::ZeroGradient }).collect();
        p.cells = (0..m.n_cells()).map(|c| ((c * c * 7919) % 1009) as f64 / 1009.0 - 0.5).collect();
        p.update_boundary(&m, None);
        let (rise, slope) = (rises(&m, &p), least_squares(&m, &p));
        let held = held_to_rises(&m, &p, |_, f| rise[f], slope.clone());
        let (mut before, mut after) = (0.0f64, 0.0f64);
        for c in 0..m.n_cells() {
            if !giving[c] {
                assert_eq!(held[c], slope[c]);
                continue;
            }
            let faces: Vec<usize> = m.mesh.cell_faces(c).iter().copied().filter(|&f| f < m.n_internal() || *p.bc_of(&m, f) != Bc::Empty).collect();
            let most = faces.iter().fold(0.0f64, |a, &f| a.max(rise[f].abs()));
            for &f in &faces {
                let way = sub(m.mesh.face_centres()[f], m.mesh.cell_centres()[c]);
                (before, after) = (before.max(dot(slope[c], way).abs() / most), after.max(dot(held[c], way).abs() / most));
            }
        }
        println!("a slope makes up to {before:.2} of the largest rise at a cell's faces, held {after:.2}");
        assert!(before > 1.2 && after < 1.0 + 1e-9, "{before}, {after}");
    }

    /// Layers of cells of `shape` upon each other along z, `long` times as long as thick and uneven by the share `uneven` of their size, with the
    /// faces of prisms in the layers' plane as on a wall.
    fn layers_of(shape: CellShape, long: f64, uneven: f64) -> FvMesh {
        FvMesh::new(BlockMesh::new([7, 7, 6], [0.0; 3], [7.0 * long, 7.0 * long, 6.0]).shape(shape).distort(uneven).build().unwrap())
    }

    #[test]
    fn a_cell_beside_a_side_of_the_domain_may_send_on_less_than_the_given_value_makes_it() {
        let m = layers_of(CellShape::Prism, 16.0, 0.2);
        let (empty, ni) = (empty_patches(&m), m.n_internal());
        let own = |c: usize, given: bool| shares(&m, &empty, c, given).unwrap().1;
        let mut least = (1.0f64, 1.0f64);
        for c in 0..m.n_cells() {
            let (given, by_itself) = (own(c, true), own(c, false));
            if m.mesh.cell_faces(c).iter().all(|&f| f < ni) {
                assert_eq!(given, by_itself, "nothing is given in the middle of the mesh");
            }
            assert!(by_itself <= given + 1e-12);
            if given >= OWN_SHARE && by_itself < least.0 {
                least = (by_itself, given);
            }
        }
        println!("a cell sends on {:.2} of its own value, and {:.2} if the side's is given", least.0, least.1);
        assert!(least.0 < OWN_SHARE, "{least:?}");
        assert!((0..m.n_cells()).filter(|&c| own(c, false) < OWN_SHARE).all(|c| m.overreaching().unwrap()[c]));
        assert!(m.giving_way().is_none_or(|g| (0..m.n_cells()).all(|c| !g[c] || own(c, true) < OWN_SHARE)));
    }

    #[test]
    fn the_pressure_pushes_thin_boxes_by_its_slope_and_other_cells_through_their_faces() {
        let push = |m: &FvMesh| {
            let mut p = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
            p.cells = (0..m.n_cells()).map(|c| ((c * c * 7919) % 1009) as f64 / 1009.0 - 0.5).collect();
            p.update_boundary(m, None);
            let slope = least_squares(m, &p);
            let g = through_faces(m, &p, &rises(m, &p), &slope);
            (0..m.n_cells()).filter(|&c| g[c] == slope[c]).count()
        };
        for shape in SHAPES {
            for long in [1.0, 24.0] {
                let m = layers_of(shape, long, 0.1);
                let by_slope = push(&m);
                println!("{shape:?} {long} times as long as thick: {by_slope} of {} cells by the slope", m.n_cells());
                // tetrahedra have four faces, and prisms five: of those only the ones with a side that leans count
                let thin = long > 4.0 && shape != CellShape::Tet;
                let n = m.n_cells();
                let may_be = match shape {
                    CellShape::Prism if thin => n / 2..n,
                    _ if thin => n..n + 1,
                    _ => 0..1,
                };
                assert!(may_be.contains(&by_slope), "{shape:?}, {long}: {by_slope}");
                assert_eq!(m.thin_boxes().is_some(), thin, "{shape:?}, {long}");
            }
        }
        // the cells of a 2D mesh have two empty sides besides their own
        assert!(FvMesh::new(cells(CellShape::Hex, 24.0, 0.1, true)).thin_boxes().is_some());
        assert!(FvMesh::new(cells(CellShape::Prism, 24.0, 0.1, true)).thin_boxes().is_none());
    }

    /// The gradient of one field, of three at once, of one cell and of given rises over the faces is the same, in the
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
        assert!(m.crushed().cells.len() == 8 && fac.by_faces.len() == 8, "{} of {} cells", fac.by_faces.len(), m.crushed().cells.len());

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
        let given: Vec<f64> = m.delta.iter().map(|d| dot(slope, *d)).collect();
        let of_rises = least_squares_of_rises(&m, &phi, &given);
        let linear = least_squares(&m, &phi);
        assert!(of_rises.iter().zip(&linear).all(|(a, b)| close(*a, *b)));
        // exact away from the stack, and off by no more than the slope itself in it
        for (c, g) in linear.iter().enumerate() {
            let off = norm(sub(*g, slope)) / norm(slope);
            println!("cell {c}: {g:.3?}, off by {off:.1e}");
            assert!(off < if m.crushed().holds(c) { 0.6 } else { 1e-9 }, "cell {c}: {g:?}");
        }
    }
}
