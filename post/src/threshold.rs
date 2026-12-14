// SPDX-License-Identifier: AGPL-3.0-or-later
//! Threshold: the cells where a field lies between a smallest and a largest value ("Threshold"
//! in STAR-CCM+), drawn as the outer faces of that block of cells: faces between a chosen cell
//! and one that is not chosen or not drawn, and the chosen cells' boundary faces. The faces face
//! out of the chosen block and share their corners, so the colours (from corner values, see
//! [`crate::interp`]) run smoothly over them.

use crate::data::{FieldSet, Zone, ZoneMesh};
use crate::geom::{Frame, Lattice, Piece, Valued, Welded, V3};
use crate::interp;
use crate::prim::{LineSet, TriSurface};
use fluidcraft_mesh::PolyMesh;
use rayon::prelude::*;

/// The outer faces of the chosen cells of every zone.
#[derive(Clone, Debug, Default)]
pub struct Threshold {
    pub surface: Valued<TriSurface>,
    /// The outlines of the drawn faces, when asked for (global frame).
    pub edges: LineSet,
    /// Number of cells chosen.
    pub cells: usize,
}

/// Which cells of `zone` are drawn and have `min ≤ value ≤ max`.
pub fn select(zone: &Zone, values: &[f64], min: f64, max: f64) -> Vec<bool> {
    (0..zone.n_cells()).into_par_iter().map(|c| zone.drawn(c) && values.get(c).is_some_and(|v| *v >= min && *v <= max)).collect()
}

/// The cells of every zone where `field` (cell values per zone, None for a zone without it) lies
/// between `min` and `max`, coloured by `colour` (per zone; no `colour`: one colour).
pub fn threshold(set: &FieldSet, field: &[Option<Vec<f64>>], min: f64, max: f64, colour: Option<&[Option<Vec<f64>>]>, edges: bool) -> Threshold {
    let mut out = Threshold::default();
    let mut lines = Valued::<LineSet>::default();
    for (zi, zone) in set.zones.iter().enumerate() {
        let Some(f) = field.get(zi).and_then(|v| v.as_deref()).filter(|v| v.len() == zone.n_cells()) else { continue };
        let sel = select(zone, f, min, max);
        let n = sel.iter().filter(|s| **s).count();
        if n == 0 {
            continue;
        }
        out.cells += n;
        let col = colour.and_then(|c| c.get(zi)).and_then(|v| v.as_deref()).filter(|v| v.len() == zone.n_cells());
        let (w, loops) = match &zone.mesh {
            ZoneMesh::Lattice { dims, origin, spacing } => lattice_faces(zone, &Lattice { dims: *dims, origin: *origin, h: *spacing }, &sel, col, edges),
            ZoneMesh::Poly(mesh) => poly_faces(zone, mesh, &sel, col, edges),
        };
        let frame = Frame::new(&zone.transform);
        out.surface.append(Valued::from_welded(&w, &frame, false, colour.is_some()));
        for l in loops {
            let g: Vec<V3> = l.iter().map(|p| frame.to_global(*p)).collect();
            lines.push(&g, None);
        }
    }
    out.edges = lines.prim;
    out
}

/// The four nodes of the face of cell `ijk` on side `s` (0 low, 1 high) of axis `a`, in order
/// around the face so it faces out of the cell.
pub(crate) fn lattice_face_nodes(ijk: [usize; 3], a: usize, s: usize) -> [[usize; 3]; 4] {
    let (b, c) = ((a + 1) % 3, (a + 2) % 3);
    let corner = |db: usize, dc: usize| {
        let mut n = ijk;
        n[a] += s;
        n[b] += db;
        n[c] += dc;
        n
    };
    // (b, c) counter-clockwise faces +a
    let q = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
    if s == 1 {
        q
    } else {
        [q[0], q[3], q[2], q[1]]
    }
}

fn lattice_faces(zone: &Zone, lat: &Lattice, sel: &[bool], colour: Option<&[f64]>, edges: bool) -> (Welded, Vec<Vec<V3>>) {
    let d = lat.dims;
    let colour = colour.map(|c| c.as_chunks::<1>().0);
    let slabs: Vec<(Piece<u64>, Vec<Vec<V3>>)> = (0..d[2])
        .into_par_iter()
        .map(|k| {
            let mut piece = Piece::default();
            let mut loops = vec![];
            for j in 0..d[1] {
                for i in 0..d[0] {
                    if !sel[lat.cell(i, j, k)] {
                        continue;
                    }
                    let ijk = [i, j, k];
                    for a in 0..3 {
                        for s in 0..2 {
                            let mut nb = ijk;
                            let open = if s == 0 {
                                ijk[a] == 0 || {
                                    nb[a] -= 1;
                                    !sel[lat.cell(nb[0], nb[1], nb[2])]
                                }
                            } else {
                                ijk[a] + 1 == d[a] || {
                                    nb[a] += 1;
                                    !sel[lat.cell(nb[0], nb[1], nb[2])]
                                }
                            };
                            if !open {
                                continue;
                            }
                            let q = lattice_face_nodes(ijk, a, s);
                            let ids = q.map(|[x, y, z]| {
                                piece.vertex(lat.node(x, y, z) as u64, || {
                                    let v = colour.map_or(f64::NAN, |cv| interp::lattice_node(&zone.mask, lat, cv, x, y, z)[0]);
                                    (lat.node_pos(x, y, z), v)
                                })
                            });
                            piece.tri([ids[0], ids[1], ids[2]]);
                            piece.tri([ids[0], ids[2], ids[3]]);
                            if edges {
                                let mut l: Vec<V3> = q.iter().map(|[x, y, z]| lat.node_pos(*x, *y, *z)).collect();
                                l.push(l[0]);
                                loops.push(l);
                            }
                        }
                    }
                }
            }
            (piece, loops)
        })
        .collect();
    let mut pieces = vec![];
    let mut loops = vec![];
    for (p, l) in slabs {
        pieces.push(p);
        loops.extend(l);
    }
    (crate::geom::weld(pieces), loops)
}

fn poly_faces(zone: &Zone, mesh: &std::sync::Arc<PolyMesh>, sel: &[bool], colour: Option<&[f64]>, edges: bool) -> (Welded, Vec<Vec<V3>>) {
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    // the faces to draw, and whether to turn them round (to face out of the chosen cell)
    let faces: Vec<(usize, bool)> = (0..mesh.n_faces())
        .into_par_iter()
        .filter_map(|f| {
            let so = sel[own[f]];
            match nb.get(f) {
                Some(&n) if so != sel[n] => Some((f, !so)),
                None if so => Some((f, false)),
                _ => None,
            }
        })
        .collect();
    let corners = colour.map(|cv| {
        let mut need = vec![false; mesh.n_points()];
        for (f, _) in &faces {
            for &p in mesh.face(*f) {
                need[p] = true;
            }
        }
        interp::corners(zone, cv.as_chunks::<1>().0, Some(&need), None, false)
    });
    let pts = mesh.points();
    let chunk = (faces.len() / (4 * rayon::current_num_threads())).max(256);
    let pieces: Vec<Piece<u64>> = faces
        .par_chunks(chunk)
        .map(|fs| {
            let mut piece = Piece::default();
            for &(f, flip) in fs {
                let face = mesh.face(f);
                let ids: Vec<u32> = face.iter().map(|&p| piece.vertex(p as u64, || (pts[p], corners.as_ref().map_or(f64::NAN, |k| k.points[p][0])))).collect();
                for t in 1..ids.len() - 1 {
                    piece.tri(if flip { [ids[0], ids[t + 1], ids[t]] } else { [ids[0], ids[t], ids[t + 1]] });
                }
            }
            piece
        })
        .collect();
    let loops = if edges {
        faces
            .iter()
            .map(|(f, _)| {
                let mut l: Vec<V3> = mesh.face(*f).iter().map(|&p| pts[p]).collect();
                l.push(l[0]);
                l
            })
            .collect()
    } else {
        vec![]
    };
    (crate::geom::weld(pieces), loops)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{cross, dot, sub};
    use crate::interp::tests::{lattice_set, poly_set};

    fn per_zone(set: &FieldSet) -> Vec<Option<Vec<f64>>> {
        set.zones.iter().map(|z| z.field("f").map(|f| f.values.to_vec())).collect()
    }

    #[test]
    fn threshold_of_a_linear_field_picks_the_cells_in_range() {
        // f = x on [0, 1]³; cells with 0.3 ≤ x ≤ 0.6
        for set in [lattice_set([10, 4, 4], [0.0; 3], 0.1, |x| x[0], |_| [0.0; 3]), poly_set([10, 4, 4], [0.0; 3], [1.0, 0.4, 0.4], 0.2, |x| x[0], |_| [0.0; 3])] {
            let f = per_zone(&set);
            let expected = match &set.zones[0].mesh {
                ZoneMesh::Poly(m) => m.cell_centres().iter().filter(|c| c[0] >= 0.3 && c[0] <= 0.6).count(),
                ZoneMesh::Lattice { .. } => 3 * 16,
            };
            let t = threshold(&set, &f, 0.3, 0.6, Some(&f), true);
            assert_eq!(t.cells, expected);
            assert!(t.surface.triangles() > 0 && t.edges.strips.len() > 1);
            // a closed block: the area vectors of its faces sum to zero, and they face outwards
            let p = &t.surface.prim.positions;
            let q = |i: u32| p[i as usize].map(|x| x as f64);
            let mut sum = [0.0; 3];
            let mut centre = [0.0; 3];
            for v in p {
                for k in 0..3 {
                    centre[k] += v[k] as f64 / p.len() as f64;
                }
            }
            let mut outward = 0.0;
            for tr in t.surface.prim.indices.as_chunks::<3>().0 {
                let a = cross(sub(q(tr[1]), q(tr[0])), sub(q(tr[2]), q(tr[0])));
                for k in 0..3 {
                    sum[k] += a[k];
                }
                outward += dot(a, sub(q(tr[0]), centre));
            }
            assert!(sum.iter().all(|x| x.abs() < 1e-5), "{sum:?}");
            assert!(outward > 0.0);
            // coloured by x: the colours span the block's corner values
            let lo = t.surface.values.iter().copied().fold(f64::INFINITY, f64::min);
            assert!(lo > 0.15 && lo < 0.35, "{lo}");
        }
    }

    #[test]
    fn an_empty_range_draws_nothing() {
        let set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |x| x[0], |_| [0.0; 3]);
        let t = threshold(&set, &per_zone(&set), 5.0, 6.0, None, false);
        assert_eq!((t.cells, t.surface.triangles()), (0, 0));
    }
}
