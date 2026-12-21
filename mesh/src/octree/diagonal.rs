// SPDX-License-Identifier: AGPL-3.0-or-later
//! An exact, opt-in alternative to centre removal on lattice diagonals.
//! The plane must contain four existing corners. No new intersection point,
//! small cut fraction or change of the refinement levels is allowed. The
//! completed boundary must cover the CAD triangles in both directions.

use super::*;

/// Retry on closed solids wholly inside a three-dimensional domain.
/// The second result counts the leaves replaced with triangular prisms.
pub fn generate_diagonal(
    spec: &OctreeSpec,
    progress: &Progress,
) -> Result<(OctreeMesh, usize), MeshError> {
    if spec.two_d {
        return Err(reject("requires a three-dimensional solid"));
    }
    generate_impl(spec, progress, false, true)
}

fn reject(reason: &str) -> MeshError {
    MeshError::Topology(format!("diagonal cut: {reason}"))
}

pub(super) struct Cut {
    centre: V3,
    fluid: V3,
    tol: f64,
}

impl Cut {
    fn side(&self, p: V3) -> i8 {
        let s = dot(sub(p, self.centre), self.fluid);
        if s > self.tol {
            1
        } else if s < -self.tol {
            -1
        } else {
            0
        }
    }
}

pub(super) fn detect(
    lat: &Lattice,
    leaves: &[Leaf],
    kept: &mut [bool],
    tris: &[([V3; 3], usize)],
    bvh: &Bvh,
    solids: &[SurfaceIndex],
    progress: &Progress,
) -> Result<HashMap<usize, Cut>, MeshError> {
    let mut cuts = HashMap::new();
    let mut id = 0;
    for (i, c) in leaves.iter().enumerate() {
        if i.is_multiple_of(4096) {
            progress.check()?;
        }
        let lo = [0, 1, 2].map(|a| lat.coord(a, c.lo(a)));
        let hi = [0, 1, 2].map(|a| lat.coord(a, c.hi(a)));
        let centre = scale(add(lo, hi), 0.5);
        if !bvh.bounds().contains(centre) {
            id += usize::from(kept[i]);
            continue;
        }
        let h = sub(hi, lo);
        let short = h[0].min(h[1]).min(h[2]);
        let tol = short * 1e-9;
        let mut plane = None;
        bvh.query_box(
            &Aabb {
                lo: centre,
                hi: centre,
            }
            .inflate(tol),
            |j| {
                let t = &tris[j].0;
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                let len = norm(n);
                if len <= 0.0 || point_triangle(centre, t) > tol {
                    return;
                }
                // In unit-box coordinates a diagonal normal is a permutation
                // of (1, +/-1, 0), including rectangular rather than cubic leaves.
                let n = scale(n, 1.0 / len);
                let mut widths = [0, 1, 2].map(|a| h[a] * n[a].abs());
                widths.sort_by(f64::total_cmp);
                if widths[0] <= tol && widths[2] - widths[1] <= tol {
                    plane = Some(n);
                }
            },
        );
        if let Some(n) = plane {
            // Ray parity exactly on the surface is intentionally irrelevant.
            let solid = |s| {
                solids
                    .iter()
                    .any(|b| b.inside(add(centre, scale(n, short * s))))
            };
            let fluid = match (solid(-0.125), solid(0.125)) {
                (true, false) => n,
                (false, true) => scale(n, -1.0),
                _ => return Err(reject("ambiguous solid side")),
            };
            kept[i] = true;
            cuts.insert(id, Cut { centre, fluid, tol });
        }
        id += usize::from(kept[i]);
    }
    if cuts.is_empty() {
        return Err(reject("no aligned diagonal"));
    }
    Ok(cuts)
}

// Process each shared rectangle once. At a solid's end, the full neighbour
// gets BOTH triangles. Only one has a fluid neighbour across it, so build()
// correctly emits the other as a wall. Retain hanging nodes on every edge.
pub(super) fn partition(
    cuts: &HashMap<usize, Cut>,
    pts: &[V3],
    cells: &mut [Vec<Vec<usize>>],
    owners: &[usize],
    face: &[usize],
) -> Result<(), MeshError> {
    let mut halves = None;
    for cut in owners.iter().filter_map(|c| cuts.get(c)) {
        let side = |p: usize| cut.side(pts[p]);
        let has = |s| face.iter().any(|&p| side(p) == s);
        if !has(-1) || !has(1) {
            continue;
        }
        if face
            .iter()
            .zip(face.iter().cycle().skip(1))
            .any(|(&a, &b)| side(a) * side(b) < 0)
        {
            return Err(reject("crossing needs a new vertex"));
        }
        halves = Some([1, -1].map(|s| {
            face.iter()
                .copied()
                .filter(|&p| side(p) != s)
                .collect::<Vec<_>>()
        }));
        break;
    }
    let mut emit = |part: &[usize]| -> Result<(), MeshError> {
        if part.len() < 3 {
            return Err(reject("degenerate section"));
        }
        for &c in owners {
            if let Some(cut) = cuts.get(&c) {
                let mut sides = part.iter().map(|&p| cut.side(pts[p])).filter(|&s| s != 0);
                let side = sides.next().ok_or_else(|| reject("face in cut plane"))?;
                if sides.any(|s| s != side) {
                    return Err(reject("mismatched neighbour sections"));
                }
                if side < 0 {
                    continue;
                }
            }
            cells[c].push(part.to_vec());
        }
        Ok(())
    };
    if let Some([a, b]) = halves {
        emit(&a)?;
        emit(&b)
    } else {
        emit(face)
    }
}

// Close the missing rectangular wall. Polar order about the centre preserves
// any extra points from adjacent, more finely resolved leaves.
pub(super) fn close(
    cuts: &HashMap<usize, Cut>,
    cells: &mut [Vec<Vec<usize>>],
    points: &mut Vec<V3>,
) -> Result<(), MeshError> {
    for (&c, cut) in cuts {
        let mut rim: Vec<_> = cells[c]
            .iter()
            .flatten()
            .copied()
            .filter(|&p| cut.side(points[p]) == 0)
            .collect();
        rim.sort_unstable();
        rim.dedup();
        if rim.len() < 4 {
            return Err(reject("incomplete diagonal"));
        }
        let u = sub(points[rim[0]], cut.centre);
        let v = cross(cut.fluid, u);
        let angle = |p: usize| {
            let r = sub(points[p], cut.centre);
            dot(v, r).atan2(dot(u, r))
        };
        rim.sort_by(|&a, &b| angle(a).total_cmp(&angle(b)));
        cells[c].push(rim);
    }

    // Discard the now unused corners inside solids in original index order.
    let mut remap = vec![usize::MAX; points.len()];
    for &p in cells.iter().flatten().flatten() {
        remap[p] = 0;
    }
    let mut n = 0;
    for (i, dst) in remap.iter_mut().enumerate() {
        if *dst != usize::MAX {
            *dst = n;
            points[n] = points[i];
            n += 1;
        }
    }
    points.truncate(n);
    for p in cells.iter_mut().flatten().flatten() {
        *p = remap[*p];
    }
    Ok(())
}

// Clip a coplanar CAD triangle by an outward-oriented convex mesh face.
// This is used only to measure coverage. It never creates mesh vertices.
fn overlap(face: &[V3], normal: V3, triangle: [V3; 3]) -> f64 {
    let mut src = triangle.to_vec();
    let mut dst = Vec::with_capacity(face.len() + 3);
    for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
        let inward = cross(normal, sub(b, a));
        let mut p = src[src.len() - 1];
        let mut d = dot(inward, sub(p, a));
        for &q in &src {
            let e = dot(inward, sub(q, a));
            if (d < 0.0) != (e < 0.0) {
                dst.push(add(p, scale(sub(q, p), d / (d - e))));
            }
            if e >= 0.0 {
                dst.push(q);
            }
            p = q;
            d = e;
        }
        if dst.len() < 3 {
            return 0.0;
        }
        std::mem::swap(&mut src, &mut dst);
        dst.clear();
    }
    let origin = src[0];
    src[1..]
        .windows(2)
        .map(|w| 0.5 * norm(cross(sub(w[0], origin), sub(w[1], origin))))
        .sum()
}

// Check both directions per surface. A missing end, an unrelated step or
// a partially intersecting diagonal must invalidate this entire retry.
pub(super) fn verify(
    mesh: &PolyMesh,
    first_body: usize,
    tris: &[([V3; 3], usize)],
    bvh: &Bvh,
) -> Result<(), MeshError> {
    let mut covered = vec![0.0; tris.len()];
    let matches = |actual: f64, area: f64| area > 0.0 && (actual - area).abs() <= area * 1e-8;
    for (patch, body) in mesh.patches()[first_body..].iter().enumerate() {
        for f in body.faces() {
            let face: Vec<_> = mesh.face(f).iter().map(|&p| mesh.points()[p]).collect();
            let av = mesh.face_areas()[f];
            let area = norm(av);
            let n = scale(av, 1.0 / area);
            let tol = 1e-9 * area.sqrt();
            let mut sum = 0.0;
            bvh.query_box(&Aabb::of_points(&face).inflate(tol), |j| {
                let (t, owner) = tris[j];
                if owner == patch && t.iter().all(|&p| dot(n, sub(p, face[0])).abs() <= tol) {
                    let a = overlap(&face, n, t);
                    covered[j] += a;
                    sum += a;
                }
            });
            if !matches(sum, area) {
                return Err(reject("wall face not covered by its CAD patch"));
            }
        }
    }
    for (([a, b, c], _), total) in tris.iter().zip(covered) {
        let area = 0.5 * norm(cross(sub(*b, *a), sub(*c, *a)));
        if !matches(total, area) {
            return Err(reject("CAD triangle not covered exactly once"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(end: f64) -> OctreeSpec {
        let mut spec = OctreeSpec::new([-0.5; 3], [1.5, 1.0, 1.0], 0.25);
        let bottom = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 0.5, 0.0]];
        let top = bottom.map(|[x, y, _]| [x, y, end]);
        let mut triangles = vec![[bottom[0], bottom[2], bottom[1]], top];
        for i in 0..3 {
            let j = (i + 1) % 3;
            triangles.push([bottom[i], bottom[j], top[j]]);
            triangles.push([bottom[i], top[j], top[i]]);
        }
        spec.surfaces.push(Surface {
            name: "solid".into(),
            triangles,
            size: None,
            remove_inside: true,
        });
        spec
    }

    #[test]
    fn diagonal_preserves_both_ends_and_exact_volume() {
        let (out, cuts) = generate_diagonal(&fixture(0.5), &Progress::NONE).unwrap();
        let mesh = out.mesh;
        assert_eq!(cuts, 8);
        assert!((mesh.volume() - (4.5 - 0.125)).abs() < 1e-11);
        let wall = mesh.patch("solid").unwrap();
        let area: f64 = wall.faces().map(|f| norm(mesh.face_areas()[f])).sum();
        assert!((area - (1.0 + 0.5 * 2.0_f64.sqrt())).abs() < 1e-11);
        for z in [0.0, 0.5] {
            let end_area: f64 = wall
                .faces()
                .filter(|&f| mesh.face(f).iter().all(|&p| mesh.points()[p][2] == z))
                .map(|f| norm(mesh.face_areas()[f]))
                .sum();
            assert!((end_area - 0.25).abs() < 1e-11);
        }
    }

    #[test]
    fn diagonal_rejects_partial_end_instead_of_rounding_it() {
        assert!(generate_diagonal(&fixture(0.49), &Progress::NONE).is_err());
    }
}
