// SPDX-License-Identifier: AGPL-3.0-or-later
//! Exact overlap volume of two cells: one cell as a closed polyhedron, clipped by the face
//! planes of the other (convex polyhedron clipping, the classic Sutherland–Hodgman step per
//! face with a cap polygon on the plane). Used for the coverage of solved cells under a
//! higher-priority mesh, so that the water volume of a VOF run is measured exactly however the
//! overlap moves.

use fluidcraft_mesh::{PolyMesh, V3};

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn lerp(a: V3, b: V3, t: f64) -> V3 {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])]
}

/// A closed polyhedron as its faces, each a polygon ordered counter-clockwise seen from
/// outside.
pub type Polyhedron = Vec<Vec<V3>>;

/// The cell as a polyhedron (faces turned to point out of it).
pub fn cell_polyhedron(mesh: &PolyMesh, cell: usize) -> Polyhedron {
    let pts = mesh.points();
    let own = mesh.owner();
    mesh.cell_faces(cell)
        .iter()
        .map(|&f| {
            let mut v: Vec<V3> = mesh.face(f).iter().map(|&p| pts[p]).collect();
            if own[f] != cell {
                v.reverse();
            }
            v
        })
        .collect()
}

/// Planes (point, outward normal) of the faces of a cell.
pub fn cell_planes(mesh: &PolyMesh, cell: usize) -> Vec<(V3, V3)> {
    let (fc, fa, own) = (mesh.face_centres(), mesh.face_areas(), mesh.owner());
    mesh.cell_faces(cell)
        .iter()
        .map(|&f| {
            let n = if own[f] == cell { fa[f] } else { [-fa[f][0], -fa[f][1], -fa[f][2]] };
            (fc[f], n)
        })
        .collect()
}

/// Volume enclosed by a closed polyhedron.
pub fn volume(p: &Polyhedron) -> f64 {
    let mut v = 0.0;
    for face in p {
        for i in 1..face.len().saturating_sub(1) {
            v += dot(face[0], cross(face[i], face[i + 1]));
        }
    }
    v / 6.0
}

/// The part of `p` on the inner side of the plane through `x0` with outward normal `n`
/// ((x − x0)·n ≤ 0).
pub fn clip(p: &Polyhedron, x0: V3, n: V3) -> Polyhedron {
    let nn = dot(n, n).sqrt();
    if nn == 0.0 {
        return p.clone();
    }
    let n = [n[0] / nn, n[1] / nn, n[2] / nn];
    let scale = p.iter().flatten().map(|x| dot(sub(*x, x0), n).abs()).fold(0.0, f64::max);
    let tol = 1e-12 * scale.max(1e-300);
    let d = |x: V3| {
        let s = dot(sub(x, x0), n);
        if s.abs() <= tol {
            0.0
        } else {
            s
        }
    };
    if p.iter().flatten().all(|&x| d(x) <= 0.0) {
        return p.clone();
    }
    if p.iter().flatten().all(|&x| d(x) >= 0.0) {
        return Vec::new();
    }
    let mut out: Polyhedron = Vec::with_capacity(p.len() + 1);
    let mut cap: Vec<V3> = Vec::new();
    for face in p {
        let mut poly = Vec::with_capacity(face.len() + 2);
        for i in 0..face.len() {
            let (a, b) = (face[i], face[(i + 1) % face.len()]);
            let (da, db) = (d(a), d(b));
            if da <= 0.0 {
                poly.push(a);
                if da == 0.0 {
                    cap.push(a);
                }
            }
            if (da < 0.0 && db > 0.0) || (da > 0.0 && db < 0.0) {
                let x = lerp(a, b, da / (da - db));
                poly.push(x);
                cap.push(x);
            }
        }
        if poly.len() >= 3 {
            out.push(poly);
        }
    }
    // the cap: the cut points around their centre, counter-clockwise seen along +n
    if cap.len() >= 3 {
        let mut c = [0.0; 3];
        for x in &cap {
            for k in 0..3 {
                c[k] += x[k] / cap.len() as f64;
            }
        }
        let u0 = cap.iter().map(|&x| sub(x, c)).max_by(|a, b| dot(*a, *a).total_cmp(&dot(*b, *b))).unwrap();
        let u0 = sub(u0, [n[0] * dot(u0, n), n[1] * dot(u0, n), n[2] * dot(u0, n)]);
        let lu = dot(u0, u0).sqrt();
        if lu > 0.0 {
            let u = [u0[0] / lu, u0[1] / lu, u0[2] / lu];
            let v = cross(n, u);
            let mut ang: Vec<(f64, V3)> = cap.iter().map(|&x| (dot(sub(x, c), v).atan2(dot(sub(x, c), u)), x)).collect();
            ang.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut ring: Vec<V3> = Vec::with_capacity(ang.len());
            for (_, x) in ang {
                if ring.last().is_none_or(|l: &V3| dot(sub(*l, x), sub(*l, x)).sqrt() > 1e3 * tol) {
                    ring.push(x);
                }
            }
            if ring.len() > 1 && dot(sub(ring[0], *ring.last().unwrap()), sub(ring[0], *ring.last().unwrap())).sqrt() <= 1e3 * tol {
                ring.pop();
            }
            if ring.len() >= 3 {
                out.push(ring);
            }
        }
    }
    out
}

/// Volume of `p` inside the convex region bounded by `planes` (point, outward normal).
pub fn volume_inside(p: &Polyhedron, planes: &[(V3, V3)]) -> f64 {
    let mut q = p.clone();
    for &(x0, n) in planes {
        q = clip(&q, x0, n);
        if q.is_empty() {
            return 0.0;
        }
    }
    volume(&q).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube(lo: V3, h: f64) -> Polyhedron {
        let p = |i: usize, j: usize, k: usize| [lo[0] + i as f64 * h, lo[1] + j as f64 * h, lo[2] + k as f64 * h];
        vec![
            vec![p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)],
            vec![p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)],
            vec![p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)],
            vec![p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)],
            vec![p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)],
            vec![p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)],
        ]
    }

    #[test]
    fn clipped_cube_volumes() {
        let c = cube([0.0; 3], 1.0);
        assert!((volume(&c) - 1.0).abs() < 1e-14);
        // half by an axis plane, a corner by a diagonal plane, all of it, none of it
        assert!((volume(&clip(&c, [0.3, 0.0, 0.0], [1.0, 0.0, 0.0])) - 0.3).abs() < 1e-14);
        let corner = clip(&c, [1.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        assert!((volume(&corner) - 1.0 / 6.0).abs() < 1e-14, "{}", volume(&corner));
        assert!((volume(&clip(&c, [2.0, 0.0, 0.0], [1.0, 0.0, 0.0])) - 1.0).abs() < 1e-14);
        assert!(clip(&c, [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]).is_empty());
        // a plane through a face: nothing cut away
        assert!((volume(&clip(&c, [1.0, 0.0, 0.0], [1.0, 0.0, 0.0])) - 1.0).abs() < 1e-14);
        // two overlapping unit cubes, shifted by (0.5, 0.25, 0)
        let planes = [
            ([0.5, 0.0, 0.0], [-1.0, 0.0, 0.0]),
            ([1.5, 0.0, 0.0], [1.0, 0.0, 0.0]),
            ([0.0, 0.25, 0.0], [0.0, -1.0, 0.0]),
            ([0.0, 1.25, 0.0], [0.0, 1.0, 0.0]),
            ([0.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
            ([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
        ];
        assert!((volume_inside(&c, &planes) - 0.375).abs() < 1e-14);
    }
}
