// SPDX-License-Identifier: AGPL-3.0-or-later
//! Boundary surfaces: the parts and the other boundaries of the domain, coloured by a field.
//!
//! * Polyhedral zones: the faces of the named patches (no names: every wall patch), welded at
//!   their points, coloured by the corner values of the cells next to them ([`crate::interp`]) and
//!   shaded with smooth normals.
//! * Lattice zones have no boundary faces of their own. The part's triangles (a [`Geometry`]) are
//!   drawn instead, each vertex coloured from the first drawn cell along its normal, out into
//!   the fluid. Without geometry the faces between drawn and solid cells are drawn: the staircase
//!   the part becomes on the lattice.
//!
//! Triangles and normals face into the fluid, so a part's surface faces out of the part.
//! [`with_face_values`] colours boundary faces from one value per face (wall y+, wall shear
//! stress), flat per face as STAR-CCM+ shows face values.

use crate::data::{FieldSet, ZoneMesh};
use crate::geom::{add, cross, dot, f32s, norm, scale, sub, unit, weld, FastMap, Frame, Lattice, Piece, Valued, V3};
use crate::interp::{self, Sampler};
use crate::prim::{LineSet, TriSurface};
use crate::scene::Geometry;
use crate::threshold::lattice_face_nodes;
use fluidcraft_case::field::CellType;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use std::collections::HashMap;

/// Boundary surfaces of every zone.
#[derive(Clone, Debug, Default)]
pub struct Surfaces {
    pub surface: Valued<TriSurface>,
    /// The face outlines (the surface mesh), when asked for.
    pub edges: LineSet,
    /// Names that match no patch and no part.
    pub missing: Vec<String>,
    /// Which boundary or part each run of triangles of `surface` belongs to: (first triangle,
    /// name), in order ([`crate::prim::Source::surfaces`]).
    pub names: Vec<(u32, String)>,
}

/// One face of a boundary surface (or one part triangle) in the global frame: where seeds and
/// arrows on surfaces sit.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryFace {
    /// Corners in order.
    pub corners: Vec<V3>,
    pub centre: V3,
    /// Unit normal into the fluid.
    pub normal: V3,
    pub area: f64,
    /// Size of the cells next to it: the lattice spacing, or the cube root of the volume of the
    /// cell the face belongs to.
    pub cell_size: f64,
}

/// What `names` picks in a solution.
struct Pick {
    /// Per zone: the patches drawn (polyhedral zones).
    patches: Vec<Vec<usize>>,
    /// Parts drawn on the lattice zones.
    parts: Vec<usize>,
    /// Draw the drawn/solid faces of the lattice zones (no parts given).
    staircase: bool,
    missing: Vec<String>,
}

fn pick(set: &FieldSet, names: &[String], geometry: &[Geometry]) -> Pick {
    let lattice = set.zones.iter().any(|z| matches!(z.mesh, ZoneMesh::Lattice { .. }));
    let mut found = vec![false; names.len()];
    let patches = set
        .zones
        .iter()
        .map(|z| match &z.mesh {
            ZoneMesh::Poly(m) => m
                .patches()
                .iter()
                .enumerate()
                .filter(|(_, p)| {
                    if names.is_empty() {
                        p.kind == PatchKind::Wall
                    } else if let Some(i) = names.iter().position(|n| *n == p.name) {
                        found[i] = true;
                        true
                    } else {
                        false
                    }
                })
                .map(|(i, _)| i)
                .collect(),
            ZoneMesh::Lattice { .. } => vec![],
        })
        .collect();
    let parts = if !lattice {
        vec![]
    } else {
        (0..geometry.len())
            .filter(|&g| {
                let mut picked = names.is_empty();
                for (i, n) in names.iter().enumerate() {
                    if *n == geometry[g].name || geometry[g].also.contains(n) {
                        found[i] = true;
                        picked = true;
                    }
                }
                picked
            })
            .collect()
    };
    let missing = names.iter().zip(&found).filter(|(_, f)| !**f).map(|(n, _)| n.clone()).collect();
    Pick { patches, parts, staircase: lattice && geometry.is_empty() && names.is_empty(), missing }
}

/// Draw each surface of the patches `picked` from one zone. A part that conducts heat is a zone of
/// its own, whose mesh has the part's surfaces as the fluid's mesh has them: drawn from both they lie
/// in the same place and show through each other in flecks. A surface comes from the last zone that
/// has it and `has` the values to draw (a solid, whose cells are after the fluid's and tell more of
/// its surface than the thin layer of fluid next to it), else from the first. Per zone: its patches,
/// each with whether its faces run out of the part already, into the fluid.
fn once(set: &FieldSet, picked: &[Vec<usize>], has: impl Fn(usize) -> bool) -> Vec<Vec<(usize, bool)>> {
    let name = |z: usize, p: usize| match &set.zones[z].mesh {
        ZoneMesh::Poly(m) => m.patches()[p].name.as_str(),
        ZoneMesh::Lattice { .. } => "",
    };
    // the first zone that has each surface, and the one that draws it
    let mut from: HashMap<&str, (usize, usize)> = HashMap::new();
    for (z, patches) in picked.iter().enumerate() {
        for &p in patches {
            let zones = from.entry(name(z, p)).or_insert((z, z));
            if has(z) {
                zones.1 = z;
            }
        }
    }
    let one = |(z, patches): (usize, &Vec<usize>)| {
        let drawn = patches.iter().filter_map(|&p| {
            let (first, draws) = from[name(z, p)];
            (draws == z).then_some((p, first != z))
        });
        drawn.collect()
    };
    picked.iter().enumerate().map(one).collect()
}

/// The part triangles of `g` in the global frame.
fn part_triangles(g: &Geometry) -> Vec<[V3; 3]> {
    let f = Frame::new(&g.transform);
    g.triangles.iter().map(|t| t.map(|p| f.to_global(p.map(|x| x as f64)))).collect()
}

/// Boundary surfaces of every zone, picked by patch or part name (none: every wall and every
/// part). `colour` holds per zone the cell values to colour by (None for a zone without them);
/// no `colour`: one colour. `edges` also collects the face outlines.
pub fn surfaces(set: &FieldSet, names: &[String], geometry: &[Geometry], colour: Option<&[Option<Vec<f64>>]>, edges: bool) -> Surfaces {
    let pk = pick(set, names, geometry);
    let mut out = Surfaces { missing: pk.missing.clone(), ..Default::default() };
    let mut lines = Valued::<LineSet>::default();
    let values = |zi: usize| colour.and_then(|c| c.get(zi)).and_then(|v| v.as_deref()).filter(|v| v.len() == set.zones[zi].n_cells());
    let patches = once(set, &pk.patches, |zi| colour.is_none() || values(zi).is_some());
    for (zi, zone) in set.zones.iter().enumerate() {
        let col = values(zi);
        let frame = Frame::new(&zone.transform);
        match &zone.mesh {
            ZoneMesh::Poly(mesh) => {
                if patches[zi].is_empty() {
                    continue;
                }
                let by_patch: Vec<(usize, bool, Vec<usize>)> = patches[zi].iter().map(|&(p, outward)| (p, outward, patch_faces(set, zi, mesh, &[p]))).collect();
                let corners = col.map(|cv| {
                    let mut need = vec![false; mesh.n_points()];
                    for f in by_patch.iter().flat_map(|(_, _, f)| f) {
                        for &p in mesh.face(*f) {
                            need[p] = true;
                        }
                    }
                    interp::corners(zone, cv.as_chunks::<1>().0, Some(&need), None, false)
                });
                let pts = mesh.points();
                let mut piece = Piece::<u64>::default();
                // one piece welds without dropping triangles: they keep their order and count
                let base = out.surface.triangles() as u32;
                for (patch, outward, faces) in &by_patch {
                    let first = piece.tris.len() as u32;
                    for &f in faces {
                        let ids: Vec<u32> = mesh.face(f).iter().map(|&p| piece.vertex(p as u64, || (pts[p], corners.as_ref().map_or(f64::NAN, |k| k.points[p][0])))).collect();
                        // the face's points run out of the zone: out of a solid into the fluid, else
                        // turn round to face the fluid
                        for t in 1..ids.len() - 1 {
                            piece.tri(if *outward { [ids[0], ids[t], ids[t + 1]] } else { [ids[0], ids[t + 1], ids[t]] });
                        }
                        if edges {
                            let mut l: Vec<V3> = mesh.face(f).iter().map(|&p| frame.to_global(pts[p])).collect();
                            l.push(l[0]);
                            lines.push(&l, None);
                        }
                    }
                    if piece.tris.len() as u32 > first {
                        out.names.push((base + first, mesh.patches()[*patch].name.clone()));
                    }
                }
                out.surface.append(Valued::from_welded(&weld(vec![piece]), &frame, true, colour.is_some()));
            }
            ZoneMesh::Lattice { dims, origin, spacing } => {
                if !pk.staircase {
                    continue;
                }
                let lat = Lattice { dims: *dims, origin: *origin, h: *spacing };
                let cv = col.map(|c| c.as_chunks::<1>().0);
                let mut piece = Piece::<u64>::default();
                for (ijk, a, s) in staircase(set, zi, &lat) {
                    let q = lattice_face_nodes(ijk, a, s);
                    let ids = q.map(|[x, y, z]| {
                        piece.vertex(lat.node(x, y, z) as u64, || (lat.node_pos(x, y, z), cv.map_or(f64::NAN, |c| interp::lattice_node(&zone.mask, &lat, c, x, y, z)[0])))
                    });
                    piece.tri([ids[0], ids[1], ids[2]]);
                    piece.tri([ids[0], ids[2], ids[3]]);
                    if edges {
                        let mut l: Vec<V3> = q.iter().map(|[x, y, z]| frame.to_global(lat.node_pos(*x, *y, *z))).collect();
                        l.push(l[0]);
                        lines.push(&l, None);
                    }
                }
                out.surface.append(Valued::from_welded(&weld(vec![piece]), &frame, false, colour.is_some()));
            }
        }
    }
    if !pk.parts.is_empty() {
        let base = out.surface.triangles() as u32;
        let mut tris: Vec<[V3; 3]> = vec![];
        for g in &pk.parts {
            let t = part_triangles(&geometry[*g]);
            if !t.is_empty() {
                out.names.push((base + tris.len() as u32, geometry[*g].name.clone()));
            }
            tris.extend(t);
        }
        let lattice_colour: Option<Vec<Option<Vec<f64>>>> =
            colour.map(|c| set.zones.iter().enumerate().map(|(zi, z)| if matches!(z.mesh, ZoneMesh::Lattice { .. }) { c.get(zi).cloned().flatten() } else { None }).collect());
        out.surface.append(part_surface(set, &tris, lattice_colour.as_deref()));
        if edges {
            for t in &tris {
                lines.push(&[t[0], t[1], t[2], t[0]], None);
            }
        }
    }
    out.edges = lines.prim;
    out
}

/// The boundary faces of the picked patches of polyhedral zone `zi` whose cell is drawn.
fn patch_faces(set: &FieldSet, zi: usize, mesh: &PolyMesh, patches: &[usize]) -> Vec<usize> {
    let zone = &set.zones[zi];
    let own = mesh.owner();
    patches.iter().flat_map(|&p| mesh.patches()[p].faces()).filter(|f| zone.drawn(own[*f])).collect()
}

/// The faces between drawn and solid cells of lattice zone `zi`, as (solid cell, axis, side):
/// side 1 is the cell's high face. Each faces out of the solid cell, into the drawn one.
fn staircase(set: &FieldSet, zi: usize, lat: &Lattice) -> Vec<([usize; 3], usize, usize)> {
    let zone = &set.zones[zi];
    let d = lat.dims;
    let solid = |c: usize| zone.mask.get(c).copied().unwrap_or_default() == CellType::Solid;
    (0..d[2])
        .into_par_iter()
        .flat_map_iter(|k| {
            let mut v = vec![];
            for j in 0..d[1] {
                for i in 0..d[0] {
                    if !solid(lat.cell(i, j, k)) {
                        continue;
                    }
                    let ijk = [i, j, k];
                    for a in 0..3 {
                        for s in 0..2 {
                            let mut nb = ijk;
                            if s == 0 {
                                if ijk[a] == 0 {
                                    continue;
                                }
                                nb[a] -= 1;
                            } else {
                                if ijk[a] + 1 == d[a] {
                                    continue;
                                }
                                nb[a] += 1;
                            }
                            if zone.drawn(lat.cell(nb[0], nb[1], nb[2])) {
                                v.push((ijk, a, s));
                            }
                        }
                    }
                }
            }
            v
        })
        .collect()
}

/// Part triangles (global frame) coloured from the lattice zones: each distinct vertex takes the
/// value at the first point along its normal, in half-cell steps up to four cells out, that lies
/// in a drawn cell (inward when the triangles face the wrong way). Shaded smoothly except across
/// sharp edges (over 45°).
fn part_surface(set: &FieldSet, tris: &[[V3; 3]], colour: Option<&[Option<Vec<f64>>]>) -> Valued<TriSurface> {
    // distinct vertices, with their area-weighted normals
    let mut map: FastMap<[u32; 3], u32> = FastMap::default();
    let mut verts: Vec<V3> = vec![];
    let mut vnorm: Vec<V3> = vec![];
    let mut corner_of = Vec::with_capacity(3 * tris.len());
    let mut fnorm = Vec::with_capacity(tris.len());
    for t in tris {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        fnorm.push(unit(n));
        for p in t {
            let key = p.map(|x| (x as f32).to_bits());
            let i = *map.entry(key).or_insert_with(|| {
                verts.push(*p);
                vnorm.push([0.0; 3]);
                (verts.len() - 1) as u32
            });
            vnorm[i as usize] = add(vnorm[i as usize], n);
            corner_of.push(i);
        }
    }
    let vnorm: Vec<V3> = vnorm.into_iter().map(unit).collect();
    let values: Vec<f64> = match colour {
        None => vec![],
        Some(c) => {
            let sampler = Sampler::from_cells(set, c);
            let h = set.zones.iter().filter_map(|z| Lattice::of(&z.mesh)).map(|l| l.h).fold(f64::INFINITY, f64::min);
            verts
                .par_iter()
                .zip(vnorm.par_iter())
                .map(|(p, n)| {
                    if sampler.is_empty() || !h.is_finite() {
                        return f64::NAN;
                    }
                    for dir in [1.0, -1.0] {
                        for k in 0..=8 {
                            let q = add(*p, scale(*n, dir * 0.5 * h * k as f64));
                            if let Some(at) = sampler.locate(q, None) {
                                return sampler.value(at, q)[0];
                            }
                        }
                    }
                    f64::NAN
                })
                .collect()
        }
    };
    let cos_crease = 45f64.to_radians().cos();
    let mut s = TriSurface::default();
    let mut vals = vec![];
    for (ti, t) in tris.iter().enumerate() {
        for (k, p) in t.iter().enumerate() {
            let vi = corner_of[3 * ti + k] as usize;
            s.positions.push(f32s(*p));
            let n = if dot(vnorm[vi], fnorm[ti]) >= cos_crease { vnorm[vi] } else { fnorm[ti] };
            s.normals.push(f32s(n));
            if !values.is_empty() {
                vals.push(values[vi]);
            }
        }
        let b = 3 * ti as u32;
        s.indices.extend_from_slice(&[b, b + 1, b + 2]);
    }
    if colour.is_some() && vals.is_empty() {
        vals = vec![f64::NAN; s.positions.len()];
    }
    Valued { prim: s, values: vals }
}

/// The faces of the boundary surfaces `names` picks (none: every wall and part), in the global
/// frame, with their normals into the fluid: where seeds and arrows on surfaces sit. Also the
/// names that match nothing. A surface that a solid shares with the fluid is the fluid's.
pub fn boundary_faces(set: &FieldSet, names: &[String], geometry: &[Geometry]) -> (Vec<BoundaryFace>, Vec<String>) {
    let pk = pick(set, names, geometry);
    let patches = once(set, &pk.patches, |_| false);
    let mut out = vec![];
    for (zi, zone) in set.zones.iter().enumerate() {
        let frame = Frame::new(&zone.transform);
        match &zone.mesh {
            ZoneMesh::Poly(mesh) => {
                let (pts, fc, fa) = (mesh.points(), mesh.face_centres(), mesh.face_areas());
                let drawn: Vec<usize> = patches[zi].iter().map(|(p, _)| *p).collect();
                for f in patch_faces(set, zi, mesh, &drawn) {
                    let area = norm(fa[f]);
                    if area.is_nan() || area <= 0.0 {
                        continue;
                    }
                    out.push(BoundaryFace {
                        corners: mesh.face(f).iter().map(|&p| frame.to_global(pts[p])).collect(),
                        centre: frame.to_global(fc[f]),
                        normal: frame.dir_to_global(scale(fa[f], -1.0 / area)),
                        area,
                        cell_size: mesh.cell_volumes()[mesh.owner()[f]].abs().cbrt(),
                    });
                }
            }
            ZoneMesh::Lattice { dims, origin, spacing } => {
                if !pk.staircase {
                    continue;
                }
                let lat = Lattice { dims: *dims, origin: *origin, h: *spacing };
                for (ijk, a, s) in staircase(set, zi, &lat) {
                    let corners: Vec<V3> = lattice_face_nodes(ijk, a, s).iter().map(|[x, y, z]| frame.to_global(lat.node_pos(*x, *y, *z))).collect();
                    let mut n = [0.0; 3];
                    n[a] = if s == 1 { 1.0 } else { -1.0 };
                    let centre = scale(corners.iter().fold([0.0; 3], |c, p| add(c, *p)), 0.25);
                    out.push(BoundaryFace { corners, centre, normal: frame.dir_to_global(n), area: lat.h * lat.h, cell_size: lat.h });
                }
            }
        }
    }
    let h = set.zones.iter().filter_map(|z| Lattice::of(&z.mesh)).map(|l| l.h).fold(f64::INFINITY, f64::min);
    for g in &pk.parts {
        for t in part_triangles(&geometry[*g]) {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let area = 0.5 * norm(n);
            if area.is_nan() || area <= 0.0 {
                continue;
            }
            out.push(BoundaryFace { corners: t.to_vec(), centre: scale(add(add(t[0], t[1]), t[2]), 1.0 / 3.0), normal: unit(n), area, cell_size: h });
        }
    }
    (out, pk.missing)
}

/// Boundary faces of polyhedral zone `zone` picked by `names` (none: every wall), coloured from
/// one value per boundary face, flat: each face gets its own vertices. `face_values[f - n]` is
/// the value of boundary face `f`, `n` the number of internal faces. For per-face results such
/// as wall y+ and wall shear stress, once solutions carry them.
pub fn with_face_values(set: &FieldSet, zone: usize, names: &[String], face_values: &[f64]) -> Valued<TriSurface> {
    let mut out = Valued::<TriSurface>::default();
    let Some(z) = set.zones.get(zone) else { return out };
    let ZoneMesh::Poly(mesh) = &z.mesh else { return out };
    let pk = pick(set, names, &[]);
    let frame = Frame::new(&z.transform);
    let (pts, ni) = (mesh.points(), mesh.n_internal_faces());
    for f in patch_faces(set, zone, mesh, &pk.patches[zone]) {
        let v = face_values.get(f - ni).copied().unwrap_or(f64::NAN);
        let face = mesh.face(f);
        let base = out.prim.positions.len() as u32;
        for &p in face {
            out.prim.positions.push(f32s(frame.to_global(pts[p])));
            out.values.push(v);
        }
        for t in 1..face.len() as u32 - 1 {
            out.prim.indices.extend_from_slice(&[base, base + t + 1, base + t]);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::{lattice_set, poly_set};
    use fluidcraft_case::motion::Transform;
    use fluidcraft_mesh::block::BlockMesh;
    use std::sync::Arc;

    fn per_zone(set: &FieldSet) -> Vec<Option<Vec<f64>>> {
        set.zones.iter().map(|z| z.field("f").map(|f| f.values.to_vec())).collect()
    }

    /// A unit cube's 12 triangles, outward, centred at `c` with half-size `r`.
    fn cube(c: V3, r: f64) -> Vec<[[f32; 3]; 3]> {
        let mut t = vec![];
        for a in 0..3 {
            for s in [-1.0, 1.0] {
                let (b, d) = ((a + 1) % 3, (a + 2) % 3);
                let p = |u: f64, v: f64| {
                    let mut x = c;
                    x[a] += s * r;
                    x[b] += u * r;
                    x[d] += v * r;
                    x.map(|q| q as f32)
                };
                let q = [p(-1.0, -1.0), p(1.0, -1.0), p(1.0, 1.0), p(-1.0, 1.0)];
                if s > 0.0 {
                    t.push([q[0], q[1], q[2]]);
                    t.push([q[0], q[2], q[3]]);
                } else {
                    t.push([q[0], q[2], q[1]]);
                    t.push([q[0], q[3], q[2]]);
                }
            }
        }
        t
    }

    #[test]
    fn wall_patches_of_a_poly_zone() {
        let mut set = poly_set([4, 4, 4], [0.0; 3], [1.0; 3], 0.2, |x| x[2], |_| [0.0; 3]);
        // make the bottom a wall, called "Floor"
        let m = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).distort(0.2).side(4, "Floor", PatchKind::Wall).build().unwrap();
        set.zones[0].mesh = ZoneMesh::Poly(Arc::new(m));
        let s = surfaces(&set, &[], &[], Some(&per_zone(&set)), true);
        assert!((s.surface.area() - 1.0).abs() < 1e-6, "{}", s.surface.area());
        // faces the fluid: up, into the box
        assert!(s.surface.prim.normals.iter().all(|n| n[2] > 0.99));
        assert!(s.missing.is_empty() && s.edges.strips.len() == 17);
        // by name, and a name that is not there
        let s = surfaces(&set, &["xmax".into(), "Roof".into()], &[], None, false);
        assert!((s.surface.area() - 1.0).abs() < 1e-6 && s.surface.prim.normals.iter().all(|n| n[0] < -0.99));
        assert_eq!(s.missing, vec!["Roof".to_string()]);
        let (faces, _) = boundary_faces(&set, &[], &[]);
        assert_eq!(faces.len(), 16);
        assert!(faces.iter().all(|f| f.normal[2] > 0.99 && (f.centre[2]).abs() < 1e-12));
        // per-face values, flat
        let ni = match &set.zones[0].mesh {
            ZoneMesh::Poly(m) => m.n_faces() - m.n_internal_faces(),
            _ => 0,
        };
        let fv: Vec<f64> = (0..ni).map(|i| i as f64).collect();
        let w = with_face_values(&set, 0, &[], &fv);
        assert_eq!(w.prim.positions.len(), 16 * 4);
        assert!((w.area() - 1.0).abs() < 1e-6);
    }

    /// A part that conducts heat is a zone with the surfaces the fluid's mesh has too: each is drawn
    /// once, from the solid where it has the field and from the fluid where it does not, facing the
    /// fluid either way. Drawn from both, the two colours showed through each other in flecks.
    #[test]
    fn a_surface_of_a_solid_and_the_fluid_is_drawn_once() {
        let mut set = poly_set([4, 4, 4], [0.0, 0.0, 1.0], [1.0, 1.0, 2.0], 0.0, |_| 1.0, |_| [0.0; 3]);
        let solid = poly_set([4, 4, 4], [0.0; 3], [1.0; 3], 0.0, |_| 5.0, |_| [0.0; 3]);
        set.zones.extend(solid.zones);
        let fluid = BlockMesh::new([4, 4, 4], [0.0, 0.0, 1.0], [1.0, 1.0, 2.0]).side(4, "Chip/surface", PatchKind::Wall).build().unwrap();
        let chip = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).side(5, "Chip/surface", PatchKind::Wall).side(4, "Chip/under", PatchKind::Wall).build().unwrap();
        (set.zones[0].mesh, set.zones[1].mesh) = (ZoneMesh::Poly(Arc::new(fluid)), ZoneMesh::Poly(Arc::new(chip)));
        let top = ["Chip/surface".to_string()];
        let up = |s: &Surfaces| s.surface.prim.normals.iter().all(|n| n[2] > 0.99) && s.surface.prim.positions.iter().all(|p| (p[2] - 1.0).abs() < 1e-6);
        let both = per_zone(&set);
        for (colour, value) in [(both.clone(), 5.0), (vec![both[0].clone(), None], 1.0)] {
            let s = surfaces(&set, &top, &[], Some(&colour), true);
            assert!((s.surface.area() - 1.0).abs() < 1e-6 && up(&s), "{value}: area {}", s.surface.area());
            assert!(s.surface.values.iter().all(|v| (v - value).abs() < 1e-12), "{value}: {:?}", s.surface.values);
            // the outline of 16 faces: where each starts, and the end
            assert_eq!((s.edges.strips.len(), s.names), (17, vec![(0, "Chip/surface".to_string())]));
        }
        // one colour: the solid's, all of it; every wall: the solid's other side too
        let s = surfaces(&set, &top, &[], None, false);
        assert!((s.surface.area() - 1.0).abs() < 1e-6 && up(&s));
        assert!((surfaces(&set, &[], &[], Some(&both), false).surface.area() - 2.0).abs() < 1e-6);
        // seeds and arrows start in the fluid
        let (faces, _) = boundary_faces(&set, &top, &[]);
        assert_eq!(faces.len(), 16);
        assert!(faces.iter().all(|f| f.normal[2] > 0.99));
    }

    #[test]
    fn a_lattice_part_from_its_triangles_and_from_its_cells() {
        // a 16³ lattice with a solid cube in the middle (cells 6..10)
        let mut set = lattice_set([16, 16, 16], [0.0; 3], 1.0 / 16.0, |x| x[0], |_| [0.0; 3]);
        let lat = Lattice::of(&set.zones[0].mesh).unwrap();
        {
            let mask = Arc::make_mut(&mut set.zones[0].mask);
            for k in 6..10 {
                for j in 6..10 {
                    for i in 6..10 {
                        mask[lat.cell(i, j, k)] = CellType::Solid;
                    }
                }
            }
        }
        let col = per_zone(&set);
        // without geometry: the staircase, 6 faces of 4 × 4 cells
        let s = surfaces(&set, &[], &[], Some(&col), false);
        assert!((s.surface.area() - 6.0 * 0.25 * 0.25).abs() < 1e-9, "{}", s.surface.area());
        assert!(s.surface.values.iter().all(|v| v.is_finite()));
        let (faces, _) = boundary_faces(&set, &[], &[]);
        assert_eq!(faces.len(), 6 * 16);
        // with geometry: the cube's own triangles, coloured from the fluid next to them
        let g = Geometry { name: "Box".into(), also: vec![], triangles: Arc::new(cube([0.5; 3], 0.125)), transform: Transform::default() };
        let s = surfaces(&set, &[], std::slice::from_ref(&g), Some(&col), true);
        assert_eq!(s.surface.triangles(), 12);
        assert!((s.surface.area() - 6.0 * 0.25 * 0.25).abs() < 1e-6);
        for (p, v) in s.surface.prim.positions.iter().zip(&s.surface.values) {
            // f = x: the value just outside the cube, never the solid's
            assert!(v.is_finite() && (v - p[0] as f64).abs() < 0.2, "{p:?}: {v}");
        }
        assert_eq!(s.edges.strips.len(), 13);
        let s = surfaces(&set, &["Box".into(), "Wing".into()], std::slice::from_ref(&g), None, false);
        assert_eq!((s.surface.triangles(), s.missing.clone()), (12, vec!["Wing".to_string()]));
        // a lattice solution draws no poly patches, a poly one no parts
        let poly = poly_set([2, 2, 2], [0.0; 3], [1.0; 3], 0.0, |x| x[0], |_| [0.0; 3]);
        assert_eq!(surfaces(&poly, &[], std::slice::from_ref(&g), None, false).surface.triangles(), 0);
    }
}
