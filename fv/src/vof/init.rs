// SPDX-License-Identifier: AGPL-3.0-or-later
//! Initial phase fractions.
//!
//! [`fill`] sets α in every cell to the fraction of its volume where an indicator function
//! says "water". The cell is split into tetrahedra (one per face triangle and the cell
//! centre), each tetrahedron is subdivided `depth` times into eight, and the indicator is
//! evaluated at the centre of every small tetrahedron. Cells far from the surface are
//! detected with a cheap check of their points and centre and are not subdivided.

use crate::field::ScalarField;
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{add, cross, dot, scale, sub};

type Tet = [V3; 4];

fn tet_volume(t: &Tet) -> f64 {
    dot(sub(t[1], t[0]), cross(sub(t[2], t[0]), sub(t[3], t[0]))).abs() / 6.0
}

fn mid(a: V3, b: V3) -> V3 {
    scale(add(a, b), 0.5)
}

fn centre(t: &Tet) -> V3 {
    scale(add(add(t[0], t[1]), add(t[2], t[3])), 0.25)
}

/// Split a tetrahedron into eight with its edge midpoints.
fn split(t: &Tet) -> [Tet; 8] {
    let [a, b, c, d] = *t;
    let (ab, ac, ad, bc, bd, cd) = (mid(a, b), mid(a, c), mid(a, d), mid(b, c), mid(b, d), mid(c, d));
    [
        [a, ab, ac, ad],
        [ab, b, bc, bd],
        [ac, bc, c, cd],
        [ad, bd, cd, d],
        [ab, ac, ad, bd],
        [ab, ac, bc, bd],
        [ac, ad, bd, cd],
        [ac, bc, bd, cd],
    ]
}

fn wet_volume(t: &Tet, depth: usize, inside: &dyn Fn(V3) -> bool) -> f64 {
    if depth == 0 {
        return if inside(centre(t)) { tet_volume(t) } else { 0.0 };
    }
    split(t).iter().map(|s| wet_volume(s, depth - 1, inside)).sum()
}

/// Set α to the volume fraction of each cell where `inside(x)` is true.
/// `depth` 3 (512 samples per tetrahedron) resolves a smooth surface to well under 1 % of a
/// cell volume.
pub fn fill(m: &FvMesh, alpha: &mut ScalarField, depth: usize, inside: impl Fn(V3) -> bool) {
    let cc = m.mesh.cell_centres();
    let fc = m.mesh.face_centres();
    let pts = m.mesh.points();
    for c in 0..m.n_cells() {
        let corners = m.mesh.cell_points(c);
        let at_centre = inside(cc[c]);
        let uniform = corners.iter().all(|&p| inside(pts[p]) == at_centre)
            && m.mesh.cell_faces(c).iter().all(|&f| inside(fc[f]) == at_centre);
        if uniform {
            alpha.cells[c] = if at_centre { 1.0 } else { 0.0 };
            continue;
        }
        let mut wet = 0.0;
        let mut total = 0.0;
        for &f in m.mesh.cell_faces(c) {
            let fp = m.mesh.face(f);
            for k in 0..fp.len() {
                let t = [cc[c], fc[f], pts[fp[k]], pts[fp[(k + 1) % fp.len()]]];
                total += tet_volume(&t);
                wet += wet_volume(&t, depth, &inside);
            }
        }
        alpha.cells[c] = if total > 0.0 {
            (wet / total).clamp(0.0, 1.0)
        } else {
            at_centre as u8 as f64
        };
    }
    alpha.update_boundary(m, None);
}

/// Volume of the part of tetrahedron `t` where the linear function with vertex values `d` is
/// positive, by clipping (one vertex: a small tetrahedron; two: a prism split into three
/// tetrahedra; three: the complement of a small tetrahedron). Every interpolation divides by
/// d_i − d_j with d_i > 0 ≥ d_j, so it is exact and well conditioned for flat faces.
fn positive_volume(t: &Tet, d: [f64; 4]) -> f64 {
    let mut idx = [0, 1, 2, 3];
    idx.sort_by(|&a, &b| d[a].total_cmp(&d[b]));
    let v = idx.map(|i| t[i]);
    let e = idx.map(|i| d[i]);
    let cut = |i: usize, j: usize| add(v[i], scale(sub(v[j], v[i]), e[i] / (e[i] - e[j])));
    let n_pos = e.iter().filter(|&&x| x > 0.0).count();
    match n_pos {
        0 => 0.0,
        4 => tet_volume(t),
        1 => tet_volume(&[v[3], cut(3, 0), cut(3, 1), cut(3, 2)]),
        3 => tet_volume(t) - tet_volume(&[v[0], cut(0, 1), cut(0, 2), cut(0, 3)]),
        _ => {
            // Positive vertices v2, v3; prism (v2, p20, p21) – (v3, p30, p31).
            let (a, b, c) = (v[2], cut(2, 0), cut(2, 1));
            let (a2, b2, c2) = (v[3], cut(3, 0), cut(3, 1));
            tet_volume(&[a, b, c, a2]) + tet_volume(&[b, c, a2, b2]) + tet_volume(&[c, a2, b2, c2])
        }
    }
}

/// Set α to the exact volume fraction of each cell below the plane `dot(x, up) = level`
/// (calm water). Cells are split into tetrahedra as in [`fill`]; each is cut analytically.
pub fn fill_below_plane(m: &FvMesh, alpha: &mut ScalarField, up: V3, level: f64) {
    let cc = m.mesh.cell_centres();
    let fc = m.mesh.face_centres();
    let pts = m.mesh.points();
    let below = |x: V3| level - dot(x, up);
    for c in 0..m.n_cells() {
        let (mut wet, mut total) = (0.0, 0.0);
        for &f in m.mesh.cell_faces(c) {
            let fp = m.mesh.face(f);
            for k in 0..fp.len() {
                let t = [cc[c], fc[f], pts[fp[k]], pts[fp[(k + 1) % fp.len()]]];
                let v = tet_volume(&t);
                total += v;
                wet += positive_volume(&t, t.map(below));
            }
        }
        alpha.cells[c] = if total > 0.0 {
            (wet / total).clamp(0.0, 1.0)
        } else {
            (below(cc[c]) > 0.0) as u8 as f64
        };
    }
    alpha.update_boundary(m, None);
}

/// Volume fraction of cell `c` below the plane `dot(x, up) = level` (exact clipping).
pub fn cell_fraction_below(m: &FvMesh, c: usize, up: V3, level: f64) -> f64 {
    let cc = m.mesh.cell_centres();
    let fc = m.mesh.face_centres();
    let pts = m.mesh.points();
    let below = |x: V3| level - dot(x, up);
    let (mut wet, mut total) = (0.0, 0.0);
    for &f in m.mesh.cell_faces(c) {
        let fp = m.mesh.face(f);
        for k in 0..fp.len() {
            let t = [cc[c], fc[f], pts[fp[k]], pts[fp[(k + 1) % fp.len()]]];
            total += tet_volume(&t);
            wet += positive_volume(&t, t.map(below));
        }
    }
    if total > 0.0 {
        (wet / total).clamp(0.0, 1.0)
    } else {
        (below(cc[c]) > 0.0) as u8 as f64
    }
}

/// Height of the flat, level surface that holds the water of the cells `cells` (fractions
/// `alpha`) together: the plane at which their exact fill gives the same water volume, by
/// bisection between the lowest and highest point of the group. On a cell and its face
/// neighbours this is the local level of a surface spread over more than one cell (as a column
/// sum would give it), and exactly the plane's height when the cells are filled by one plane.
pub fn group_level(m: &FvMesh, cells: &[usize], up: V3, alpha: &[f64]) -> f64 {
    let pts = m.mesh.points();
    let vol = m.mesh.cell_volumes();
    // Height range of each cell; on the stack for a normal group (see `cut_level`).
    let mut buf = [(0.0, 0.0); 32];
    let mut heap;
    let range: &mut [(f64, f64)] = if cells.len() <= buf.len() {
        &mut buf[..cells.len()]
    } else {
        heap = vec![(0.0, 0.0); cells.len()];
        &mut heap[..]
    };
    for (r, &c) in range.iter_mut().zip(cells) {
        // min/max over the faces' points: repeats change nothing, so no distinct-point Vec
        *r = m
            .mesh
            .cell_face_points(c)
            .map(|p| dot(pts[p], up))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), h| (a.min(h), b.max(h)));
    }
    let range = &*range;
    let water: f64 = cells.iter().map(|&c| alpha[c].clamp(0.0, 1.0) * vol[c]).sum();
    // Water volume below `l` minus the group's water; cells wholly above or below skip the clip.
    let excess = |l: f64| -> f64 {
        let mut v = -water;
        for (k, &c) in cells.iter().enumerate() {
            let (lo, hi) = range[k];
            v += if l <= lo {
                0.0
            } else if l >= hi {
                vol[c]
            } else {
                cell_fraction_below(m, c, up, l) * vol[c]
            };
        }
        v
    };
    let mut lo = range.iter().map(|r| r.0).fold(f64::INFINITY, f64::min);
    let mut hi = range.iter().map(|r| r.1).fold(f64::NEG_INFINITY, f64::max);
    let span = hi - lo;
    let (mut flo, mut fhi) = (excess(lo), excess(hi));
    if flo >= 0.0 {
        return lo;
    }
    if fhi <= 0.0 {
        return hi;
    }
    // Regula falsi with the Illinois step (the excess is monotone and piecewise smooth).
    let mut side = 0i8;
    for _ in 0..100 {
        let mid = (lo * fhi - hi * flo) / (fhi - flo);
        let fm = excess(mid);
        if fm.abs() <= 1e-14 * water.max(1e-300) || hi - lo < 1e-13 * span {
            return mid;
        }
        if fm < 0.0 {
            lo = mid;
            flo = fm;
            if side == -1 {
                fhi *= 0.5;
            }
            side = -1;
        } else {
            hi = mid;
            fhi = fm;
            if side == 1 {
                flo *= 0.5;
            }
            side = 1;
        }
    }
    0.5 * (lo + hi)
}
