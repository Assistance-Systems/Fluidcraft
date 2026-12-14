// SPDX-License-Identifier: AGPL-3.0-or-later
//! Non-conformal interfaces: two boundary surfaces that touch but whose faces do not match.
//!
//! Two meshes glued along a common surface, or a rotating zone that slides along the stator
//! around it, meet at faces that do not line up ("Interface" in STAR-CCM+, "Mesh interface" in
//! Fluent). [`glue`] finds, for every face of side A, the faces of side B it overlaps, and the
//! overlap of each such pair: both faces are projected onto the plane of the face of A and the
//! projection of B is clipped by A ([`crate::clip`], Sutherland and Hodgman 1974). Each overlap
//! becomes an internal face between the two cells, so the operators treat the interface like
//! any other internal face and a flux leaving one side enters the other in full (conservative
//! by construction). Every cell sees the overlap on its own face: the owner the polygon in its
//! face's plane, the neighbour its projection onto the plane of its own face (on a curved
//! interface the two planes differ slightly; see [`crate::coupled`]). Each cell is then closed,
//! and its volume and centre stay as they were.
//!
//! The two sides must cover each other: a face of either side with more than
//! [`COVER_TOLERANCE`] of its area left uncovered, or covered twice, is an error naming the face
//! and where it is.
//!
//! On a curved interface the faces of the two sides are facets of the same surface at
//! different places, and moving a point from one side's plane to the other's along one face's
//! normal leaves slivers uncovered (or covered twice) where that normal changes from face to
//! face. A sliding interface follows a surface of revolution (a cylinder, disc or cone about the
//! axis of turning): [`glue_about`] moves points along that surface's normal at their own angle
//! about the axis, which is the same seen from every face, so the pieces cover both sides
//! exactly.
//!
//! The idea of intersecting the two sides' faces into "supermesh" pieces that carry a
//! conservative exchange is that of Farrell and Maddison (2011).
//!
//! Sources: I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", Communications of
//! the ACM 17(1), 32–42, 1974. P. E. Farrell and J. R. Maddison, "Conservative interpolation
//! between volume meshes by local Galerkin projection", Computer Methods in Applied Mechanics
//! and Engineering 200(1–4), 89–100, 2011.

use crate::clip::{self, P2};
use crate::coupled::{assemble, perpendicular, NewFace, Rigid};
use crate::geom::{add, cross, dot, norm, polygon, scale, sub, V3};
use crate::{MeshError, PolyMesh};
use std::collections::HashMap;

/// Largest share of a face's area that may be left uncovered by the other side (or covered
/// twice).
pub const COVER_TOLERANCE: f64 = 1e-3;

/// One interface to glue.
#[derive(Clone, Debug, PartialEq)]
pub struct InterfaceSpec {
    pub name: String,
    /// Patch names of side A.
    pub side_a: Vec<String>,
    /// Patch names of side B.
    pub side_b: Vec<String>,
}

/// What gluing one interface found.
#[derive(Clone, Debug, PartialEq)]
pub struct InterfaceReport {
    pub name: String,
    /// Faces of side A and side B.
    pub faces_a: usize,
    pub faces_b: usize,
    /// Overlap pieces, each now an internal face.
    pub pieces: usize,
    /// Areas of the two sides, m².
    pub area_a: f64,
    pub area_b: f64,
    /// Smallest share of a face's area that the other side covers, over both sides.
    pub min_cover: f64,
    /// The pieces in the glued mesh, with +1 where the piece's area vector points from side A
    /// into side B and −1 where it points from B into A.
    pub new_faces: Vec<(usize, f64)>,
}

/// A mesh with its interfaces glued.
#[derive(Clone, Debug)]
pub struct Glued {
    pub mesh: PolyMesh,
    pub interfaces: Vec<InterfaceReport>,
    /// The new index of every face of the old mesh (`None` for the interfaces' faces, which
    /// were replaced by the pieces).
    pub old_face: Vec<Option<usize>>,
    /// For every new piece (in the order of the glued mesh's new faces): its face, the face of
    /// side A and of side B it comes from (old indices), and its area.
    pub pieces: Vec<Piece>,
}

/// One overlap piece of an interface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Piece {
    pub interface: usize,
    /// The internal face it became.
    pub face: usize,
    /// The faces of side A and B it lies on, as numbered in the mesh before gluing.
    pub a: usize,
    pub b: usize,
    /// Its area, m².
    pub area: f64,
}

fn err(name: &str, msg: String) -> MeshError {
    MeshError::Topology(format!("interface {name}: {msg}"))
}

fn fmt(v: V3) -> String {
    format!("({:.4}, {:.4}, {:.4})", v[0], v[1], v[2])
}

fn faces_of(mesh: &PolyMesh, name: &str, names: &[String], side: &str) -> Result<(Vec<usize>, Vec<usize>), MeshError> {
    if names.is_empty() {
        return Err(err(name, format!("side {side} names no surface: pick the surfaces of side {side}")));
    }
    let mut faces = Vec::new();
    let mut patches = Vec::new();
    for n in names {
        let k = mesh.patches().iter().position(|p| &p.name == n).ok_or_else(|| {
            let have: Vec<&str> = mesh.patches().iter().map(|p| p.name.as_str()).collect();
            err(name, format!("the mesh has no surface \"{n}\" (side {side}); it has {}", have.join(", ")))
        })?;
        patches.push(k);
        faces.extend(mesh.patches()[k].faces());
    }
    Ok((faces, patches))
}

/// A face's plane: centre, unit normal and two unit vectors along it (right-handed).
struct Plane {
    c: V3,
    n: V3,
    e1: V3,
    e2: V3,
}

impl Plane {
    fn of(centre: V3, area: V3) -> Plane {
        let n = scale(area, 1.0 / norm(area).max(1e-300));
        let e1 = perpendicular(n);
        let e2 = cross(n, e1);
        Plane { c: centre, n, e1, e2 }
    }
    fn to2(&self, x: V3) -> P2 {
        let d = sub(x, self.c);
        [dot(d, self.e1), dot(d, self.e2)]
    }
    fn to3(&self, p: P2) -> V3 {
        add(self.c, add(scale(self.e1, p[0]), scale(self.e2, p[1])))
    }
}

/// Vector `n` (a normal at point `c`) turned about the axis through `o` along unit `a` by the
/// angle from `c` to `q` about the axis; `n` itself where either point is on the axis.
fn turned(n: V3, c: V3, q: V3, o: V3, a: V3) -> V3 {
    let radial = |x: V3| {
        let d = sub(x, o);
        sub(d, scale(a, dot(d, a)))
    };
    let (rc, rq) = (radial(c), radial(q));
    let l = norm(rc) * norm(rq);
    if l <= 1e-24 * (1.0 + dot(sub(c, o), sub(c, o))) {
        return n;
    }
    let (cos, sin) = (dot(rc, rq) / l, dot(cross(rc, rq), a) / l);
    add(add(scale(n, cos), scale(cross(a, n), sin)), scale(a, dot(a, n) * (1.0 - cos)))
}

/// Point `x` moved along `dir` onto the plane through `c` with normal `n`.
fn onto_plane(x: V3, dir: V3, c: V3, n: V3) -> V3 {
    let dn = dot(dir, n);
    if dn.abs() < 1e-12 {
        return x;
    }
    add(x, scale(dir, dot(sub(c, x), n) / dn))
}

/// Glue the interfaces `specs` of `mesh`: each overlap of a face of side A with a face of side
/// B becomes an internal face between their cells, and the interfaces' patches are removed.
pub fn glue(mesh: &PolyMesh, specs: &[InterfaceSpec]) -> Result<Glued, MeshError> {
    glue_about(mesh, specs, None)
}

/// [`glue`] for interfaces that follow a surface of revolution about an axis (through `origin`,
/// along `axis`): the cylinders, discs and cones a rotating zone slides along. A point moves
/// between the two sides' planes along the surface's normal at its own angle about the axis (a
/// face's normal turned about the axis to the point) instead of along one face's normal: the
/// pieces then cover both sides' faces exactly even where the faces are coarse facets of a
/// cylinder, and the cells on either side stay closed.
pub fn glue_about(mesh: &PolyMesh, specs: &[InterfaceSpec], about: Option<(V3, V3)>) -> Result<Glued, MeshError> {
    let about = about.map(|(o, a)| (o, scale(a, 1.0 / norm(a).max(1e-300))));
    let (fc, fa) = (mesh.face_centres(), mesh.face_areas());
    let own = mesh.owner();
    let pts = mesh.points();
    let mut removed = Vec::new();
    let mut extra: Vec<V3> = Vec::new();
    let base = mesh.n_points();
    let mut faces = Vec::new();
    let mut origin: Vec<(usize, usize, usize, f64, f64)> = Vec::new();
    let mut reports = Vec::new();
    for (si, spec) in specs.iter().enumerate() {
        let (a, pa) = faces_of(mesh, &spec.name, &spec.side_a, "A")?;
        let (b, pb) = faces_of(mesh, &spec.name, &spec.side_b, "B")?;
        for k in pa.iter().chain(&pb) {
            if removed.contains(k) || pa.iter().chain(&pb).filter(|x| *x == k).count() > 1 {
                return Err(err(&spec.name, format!("surface \"{}\" is used twice; each surface can be on one side of one interface only", mesh.patches()[*k].name)));
            }
        }
        removed.extend(&pa);
        removed.extend(&pb);
        let size = |f: usize| norm(fa[f]).sqrt();
        // B's faces in a grid of their bounding boxes, widened by a quarter of a face for the
        // gap between the two sides of a curved interface
        let h = b.iter().map(|&f| size(f)).fold(0.0, f64::max).max(1e-300);
        let bbox = |f: usize, grow: f64| {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &p in mesh.face(f) {
                for i in 0..3 {
                    lo[i] = lo[i].min(pts[p][i] - grow);
                    hi[i] = hi[i].max(pts[p][i] + grow);
                }
            }
            (lo, hi)
        };
        let cell = |x: f64| (x / h).floor() as i64;
        let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for &f in &b {
            let (lo, hi) = bbox(f, 0.25 * size(f));
            for i in cell(lo[0])..=cell(hi[0]) {
                for j in cell(lo[1])..=cell(hi[1]) {
                    for k in cell(lo[2])..=cell(hi[2]) {
                        grid.entry([i, j, k]).or_default().push(f);
                    }
                }
            }
        }
        let mut cover_b: HashMap<usize, f64> = HashMap::new();
        let mut min_cover: f64 = f64::INFINITY;
        let mut pieces = 0;
        for &x in &a {
            let pl = Plane::of(fc[x], fa[x]);
            let poly_a: Vec<P2> = mesh.face(x).iter().map(|&p| pl.to2(pts[p])).collect();
            let (lo, hi) = bbox(x, 0.25 * size(x));
            let mut cands: Vec<usize> = Vec::new();
            for i in cell(lo[0])..=cell(hi[0]) {
                for j in cell(lo[1])..=cell(hi[1]) {
                    for k in cell(lo[2])..=cell(hi[2]) {
                        if let Some(l) = grid.get(&[i, j, k]) {
                            cands.extend(l);
                        }
                    }
                }
            }
            cands.sort_unstable();
            cands.dedup();
            let mut covered = 0.0;
            for y in cands {
                let nb = scale(fa[y], 1.0 / norm(fa[y]).max(1e-300));
                // faces of the two sides face each other, and lie close to one plane (coarse
                // facets of a surface of revolution lie further apart)
                let reach = if about.is_some() { 1.0 } else { 0.25 };
                if dot(nb, pl.n) > -0.5 || dot(sub(fc[y], fc[x]), pl.n).abs() > reach * size(x).max(size(y)) {
                    continue;
                }
                // the direction between the two planes at a point: A's normal, or the normal of
                // the surface of revolution there
                let dir = |q: V3| match about {
                    None => pl.n,
                    Some((o, a)) => turned(pl.n, fc[x], q, o, a),
                };
                // B's face seen in A's plane runs clockwise: turn it round
                let mut poly_b: Vec<P2> = mesh.face(y).iter().map(|&p| pl.to2(onto_plane(pts[p], dir(pts[p]), pl.c, pl.n))).collect();
                poly_b.reverse();
                for piece in clip::overlap(&poly_b, &poly_a) {
                    let on_a: Vec<V3> = piece.iter().map(|&p| pl.to3(p)).collect();
                    let on_b: Vec<V3> = on_a.iter().map(|&p| onto_plane(p, dir(p), fc[y], nb)).collect();
                    let (ca_, sa) = polygon(&on_a);
                    let (cb_, sb) = polygon(&on_b);
                    let area = norm(sa);
                    if area <= 1e-12 * norm(fa[x]) {
                        continue;
                    }
                    covered += area;
                    *cover_b.entry(y).or_default() += norm(sb);
                    let (cx, cy) = (own[x], own[y]);
                    if cx == cy {
                        return Err(err(&spec.name, format!("cell {cx} lies on both sides (at {})", fmt(fc[x]))));
                    }
                    let start = base + extra.len();
                    if cx < cy {
                        // owner on side A: the piece in A's plane, pointing out of A into B
                        extra.extend(&on_a);
                        let points = (start..start + on_a.len()).collect();
                        faces.push(NewFace { points, owner: cx, neighbour: cy, transform: 0, seen: Some((cb_, sb)) });
                        origin.push((si, x, y, 1.0, area));
                    } else {
                        // owner on side B: the piece in B's plane, pointing out of B into A
                        extra.extend(on_b.iter().rev());
                        let points = (start..start + on_b.len()).collect();
                        faces.push(NewFace { points, owner: cy, neighbour: cx, transform: 0, seen: Some((ca_, scale(sa, -1.0))) });
                        origin.push((si, x, y, -1.0, area));
                    }
                    pieces += 1;
                }
            }
            let share = covered / norm(fa[x]).max(1e-300);
            if (share - 1.0).abs() > COVER_TOLERANCE {
                let what = if share < 1.0 { format!("only {:.2} % of it is covered by side B", 100.0 * share) } else { format!("side B covers it {:.3} times", share) };
                return Err(err(
                    &spec.name,
                    format!(
                        "the face of side A at {}: {what}; the two sides of an interface must cover the same surface (check that they touch, and that no part of one side sticks out past the other)",
                        fmt(fc[x])
                    ),
                ));
            }
            min_cover = min_cover.min(share);
        }
        for &y in &b {
            let share = cover_b.get(&y).copied().unwrap_or(0.0) / norm(fa[y]).max(1e-300);
            if (share - 1.0).abs() > COVER_TOLERANCE {
                let what = if share < 1.0 { format!("only {:.2} % of it is covered by side A", 100.0 * share) } else { format!("side A covers it {:.3} times", share) };
                return Err(err(
                    &spec.name,
                    format!(
                        "the face of side B at {}: {what}; the two sides of an interface must cover the same surface (check that they touch, and that no part of one side sticks out past the other)",
                        fmt(fc[y])
                    ),
                ));
            }
            min_cover = min_cover.min(share);
        }
        let area = |fs: &[usize]| fs.iter().map(|&f| norm(fa[f])).sum::<f64>();
        reports.push(InterfaceReport {
            name: spec.name.clone(),
            faces_a: a.len(),
            faces_b: b.len(),
            pieces,
            area_a: area(&a),
            area_b: area(&b),
            min_cover: if min_cover.is_finite() { min_cover } else { 0.0 },
            new_faces: vec![],
        });
    }
    let built = assemble(mesh, &removed, extra, vec![Rigid::IDENTITY], faces)?;
    let mut pieces = Vec::with_capacity(origin.len());
    for (k, &(si, x, y, sign, area)) in origin.iter().enumerate() {
        let f = built.new_face[k];
        reports[si].new_faces.push((f, sign));
        pieces.push(Piece { interface: si, face: f, a: x, b: y, area });
    }
    Ok(Glued { mesh: built.mesh, interfaces: reports, old_face: built.old_face, pieces })
}

/// Volume flow (m³/s) from side A into side B through a glued interface, from the face fluxes
/// (positive out of each face's owner).
pub fn flow_across(report: &InterfaceReport, flux: &[f64]) -> f64 {
    report.new_faces.iter().map(|&(f, s)| s * flux[f]).sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build::{build, PatchSpec};
    use crate::PatchKind;

    /// Two boxes stacked in x, meshed nx1 × ny1 and nx2 × ny2 (in y and z), touching at x = 1.
    pub(crate) fn two_blocks(n1: [usize; 3], n2: [usize; 3]) -> PolyMesh {
        let mut points = Vec::new();
        let mut cells: Vec<Vec<Vec<usize>>> = Vec::new();
        for (n, x0) in [(n1, 0.0), (n2, 1.0)] {
            let base = points.len();
            let id = |i: usize, j: usize, k: usize| base + i + (n[0] + 1) * (j + (n[1] + 1) * k);
            for k in 0..=n[2] {
                for j in 0..=n[1] {
                    for i in 0..=n[0] {
                        points.push([x0 + i as f64 / n[0] as f64, j as f64 / n[1] as f64, 0.5 * k as f64 / n[2] as f64]);
                    }
                }
            }
            for k in 0..n[2] {
                for j in 0..n[1] {
                    for i in 0..n[0] {
                        let c = [
                            id(i, j, k),
                            id(i + 1, j, k),
                            id(i + 1, j + 1, k),
                            id(i, j + 1, k),
                            id(i, j, k + 1),
                            id(i + 1, j, k + 1),
                            id(i + 1, j + 1, k + 1),
                            id(i, j + 1, k + 1),
                        ];
                        cells.push(crate::block::hex_faces(&c));
                    }
                }
            }
        }
        // the two blocks share no points: their touching faces stay boundary faces
        let specs = [
            PatchSpec::new("walls", PatchKind::Wall),
            PatchSpec::new("left_end", PatchKind::Patch),
            PatchSpec::new("right_end", PatchKind::Patch),
            PatchSpec::new("a_side", PatchKind::Patch),
            PatchSpec::new("b_side", PatchKind::Patch),
        ];
        build(points, &cells, &specs, |f, p| {
            let x: Vec<f64> = p.iter().map(|q| q[0]).collect();
            let all = |v: f64| x.iter().all(|&a| (a - v).abs() < 1e-12);
            let first_block = f[0] < (n1[0] + 1) * (n1[1] + 1) * (n1[2] + 1);
            if all(0.0) {
                1
            } else if all(2.0) {
                2
            } else if all(1.0) && first_block {
                3
            } else if all(1.0) {
                4
            } else {
                0
            }
        })
        .unwrap()
    }

    fn spec() -> InterfaceSpec {
        InterfaceSpec { name: "glue".into(), side_a: vec!["a_side".into()], side_b: vec!["b_side".into()] }
    }

    #[test]
    fn a_glued_interface_keeps_every_cell_closed_and_carries_flux_once() {
        let m = two_blocks([3, 3, 2], [2, 4, 3]);
        let g = glue(&m, &[spec()]).unwrap();
        let r = &g.interfaces[0];
        assert_eq!((r.faces_a, r.faces_b), (6, 12));
        assert!((r.area_a - 0.5).abs() < 1e-12 && (r.min_cover - 1.0).abs() < 1e-9);
        assert!(r.pieces >= 12);
        // cells keep their volumes and centres
        for c in 0..m.n_cells() {
            assert!((g.mesh.cell_volumes()[c] - m.cell_volumes()[c]).abs() < 1e-14);
            assert!(norm(sub(g.mesh.cell_centres()[c], m.cell_centres()[c])) < 1e-12);
        }
        // every cell is closed: its outward area vectors sum to zero
        let (own, sf) = (g.mesh.owner(), g.mesh.face_areas());
        for c in 0..g.mesh.n_cells() {
            let mut s = [0.0; 3];
            for &f in g.mesh.cell_faces(c) {
                let v = if own[f] == c {
                    sf[f]
                } else {
                    match g.mesh.coupled_face(f) {
                        Some(cf) => scale(cf.area, -1.0),
                        None => scale(sf[f], -1.0),
                    }
                };
                s = add(s, v);
            }
            assert!(norm(s) < 1e-12, "cell {c}: {s:?}");
        }
        // a uniform flow along x crosses the interface once: 0.5 m² × 1 m/s
        let flux: Vec<f64> = (0..g.mesh.n_faces()).map(|f| sf[f][0]).collect();
        assert!((flow_across(r, &flux) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn an_interface_that_does_not_cover_gives_a_clear_error() {
        let mut m = two_blocks([2, 2, 1], [2, 2, 1]);
        // shift the second block up by a quarter: a strip of each side is left uncovered
        let n1 = 3 * 3 * 2;
        let pts: Vec<V3> = m.points().iter().enumerate().map(|(i, p)| if i >= n1 { [p[0], p[1] + 0.25, p[2]] } else { *p }).collect();
        m.set_points(pts);
        let e = glue(&m, &[spec()]).unwrap_err().to_string();
        assert!(e.contains("interface glue") && e.contains("covered by side B"), "{e}");
    }

    /// Two rings about z, one cell thick, touching at r = 1.5: r 1 to 1.5 with `t1` cells round
    /// and r 1.5 to 2 with `t2`.
    fn rings(t1: usize, t2: usize) -> PolyMesh {
        let mut points = Vec::new();
        let mut cells: Vec<Vec<Vec<usize>>> = Vec::new();
        let mut first_outer = 0;
        for (k, (nt, r0)) in [(t1, 1.0), (t2, 1.5)].into_iter().enumerate() {
            let base = points.len();
            if k == 1 {
                first_outer = base;
            }
            let id = |i: usize, j: usize, z: usize| base + i + 2 * (j % nt + nt * z);
            for z in 0..2 {
                for j in 0..nt {
                    for i in 0..2 {
                        let (r, t) = (r0 + 0.5 * i as f64, 2.0 * std::f64::consts::PI * (j as f64 + 0.3 * k as f64) / nt as f64);
                        points.push([r * t.cos(), r * t.sin(), 0.2 * z as f64]);
                    }
                }
            }
            for j in 0..nt {
                cells.push(crate::block::hex_faces(&[id(0, j, 0), id(1, j, 0), id(1, j + 1, 0), id(0, j + 1, 0), id(0, j, 1), id(1, j, 1), id(1, j + 1, 1), id(0, j + 1, 1)]));
            }
        }
        let specs = [PatchSpec::new("walls", PatchKind::Wall), PatchSpec::new("a_side", PatchKind::Patch), PatchSpec::new("b_side", PatchKind::Patch)];
        build(points, &cells, &specs, |f, p| {
            let at = |v: f64| p.iter().all(|q| ((q[0] * q[0] + q[1] * q[1]).sqrt() - v).abs() < 1e-9);
            if !at(1.5) {
                0
            } else if f[0] < first_outer {
                1
            } else {
                2
            }
        })
        .unwrap()
    }

    #[test]
    fn a_coarse_curved_interface_is_covered_exactly_about_its_axis() {
        // twelve facets against nine, out of step: along one face's normal the points of the
        // other side land off its faces' edges and leave slivers
        let m = rings(12, 9);
        assert!(glue(&m, &[spec()]).is_err());
        // along the cylinder's own normal they do not: both sides covered, every cell as it was
        let g = glue_about(&m, &[spec()], Some(([0.0; 3], [0.0, 0.0, 1.0]))).unwrap();
        assert!((g.interfaces[0].min_cover - 1.0).abs() < 1e-9, "{}", g.interfaces[0].min_cover);
        let (v0, v1) = (m.cell_volumes(), g.mesh.cell_volumes());
        let (c0, c1) = (m.cell_centres(), g.mesh.cell_centres());
        for c in 0..m.n_cells() {
            assert!((v1[c] / v0[c] - 1.0).abs() < 1e-12, "cell {c}: volume {} against {}", v1[c], v0[c]);
            assert!((0..3).all(|i| (c1[c][i] - c0[c][i]).abs() < 1e-12), "cell {c}: centre moved");
        }
    }
}
