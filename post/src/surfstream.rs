// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface streamlines: paths that follow the part of a vector field that runs along a surface
//! ("Constrained streamlines" in STAR-CCM+). On a wall the flow itself stands still, so the
//! field is read just off it, half a cell out into the fluid (further where that point is not
//! in the flow): the paths show the near-wall flow, as an oil film does in a wind tunnel. On a
//! derived part (a plane, a sphere, ...) the field is read on the part itself.
//!
//! A path starts at a seed on the surface and takes midpoint (second-order Runge-Kutta) steps
//! of 0.3 of the local cell size along the tangential direction; after each step the point is
//! put back on the surface, on the nearest of its triangles. A path stops where it leaves the
//! surface or the flow, where the tangential flow stands still or turns back on itself within
//! one step (a separation or attachment line), at its longest length or after
//! [`crate::stream::MAX_STEPS`] steps.

use crate::geom::{add, dot, norm, scale, sub, unit, FastMap, V3};
use crate::interp::{Location, Sampler};
use crate::stream::{seeds_on_faces, MAX_STEPS};
use crate::surface::BoundaryFace;
use fluidcraft_case::scene::StreamDirection;
use rayon::prelude::*;

const STEP: f64 = 0.3;

/// A traced path: its points on the surface, and where the field was read for each (off the
/// wall on walls), so it can be coloured by the values there.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfacePath {
    pub points: Vec<V3>,
    pub samples: Vec<V3>,
}

impl SurfacePath {
    pub fn length(&self) -> f64 {
        self.points.windows(2).map(|w| norm(sub(w[1], w[0]))).sum()
    }
}

struct Tri {
    p: [V3; 3],
    normal: V3,
    /// How far off the surface the field is read (half the wall cell, 0 on derived parts).
    lift: f64,
}

/// The surfaces as triangles in a grid of cubes, for the nearest point on them.
struct Soup {
    tris: Vec<Tri>,
    grid: FastMap<[i64; 3], Vec<u32>>,
    h: f64,
}

fn key(p: V3, h: f64) -> [i64; 3] {
    p.map(|x| (x / h).floor() as i64)
}

impl Soup {
    fn new(faces: &[BoundaryFace]) -> Soup {
        let mut tris = vec![];
        for f in faces {
            let m = f.corners.len();
            if m < 3 {
                continue;
            }
            let lift = 0.5 * f.cell_size;
            if m == 3 {
                tris.push(Tri { p: [f.corners[0], f.corners[1], f.corners[2]], normal: f.normal, lift });
            } else {
                for i in 0..m {
                    tris.push(Tri { p: [f.centre, f.corners[i], f.corners[(i + 1) % m]], normal: f.normal, lift });
                }
            }
        }
        // cubes about twice the typical triangle
        let mut sizes: Vec<f64> = tris.iter().map(|t| (0..3).map(|i| norm(sub(t.p[(i + 1) % 3], t.p[i]))).fold(0.0, f64::max)).filter(|s| *s > 0.0).collect();
        let h = if sizes.is_empty() {
            1.0
        } else {
            let mid = sizes.len() / 2;
            2.0 * *sizes.select_nth_unstable_by(mid, f64::total_cmp).1
        };
        let mut grid: FastMap<[i64; 3], Vec<u32>> = FastMap::default();
        for (i, t) in tris.iter().enumerate() {
            let lo = key([0, 1, 2].map(|a| t.p.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min)), h);
            let hi = key([0, 1, 2].map(|a| t.p.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max)), h);
            for x in lo[0]..=hi[0] {
                for y in lo[1]..=hi[1] {
                    for z in lo[2]..=hi[2] {
                        grid.entry([x, y, z]).or_default().push(i as u32);
                    }
                }
            }
        }
        Soup { tris, grid, h }
    }

    /// The nearest point on the surfaces within about one grid cube of `p`, and its triangle.
    fn project(&self, p: V3) -> Option<(V3, usize)> {
        let k = key(p, self.h);
        let mut best: Option<(f64, V3, usize)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(list) = self.grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) else { continue };
                    for &i in list {
                        let t = &self.tris[i as usize];
                        let q = closest_on_triangle(p, t.p);
                        let d = norm(sub(q, p));
                        if best.is_none_or(|b| d < b.0) {
                            best = Some((d, q, i as usize));
                        }
                    }
                }
            }
        }
        best.map(|(_, q, i)| (q, i))
    }
}

/// The point of triangle `t` nearest to `p`.
pub fn closest_on_triangle(p: V3, t: [V3; 3]) -> V3 {
    let (a, b, c) = (t[0], t[1], t[2]);
    let n = crate::geom::cross(sub(b, a), sub(c, a));
    let nn = dot(n, n);
    if nn > 0.0 {
        // the projection onto the plane, if it lies inside
        let q = sub(p, scale(n, dot(sub(p, a), n) / nn));
        let inside = (0..3).all(|i| dot(crate::geom::cross(sub(t[(i + 1) % 3], t[i]), sub(q, t[i])), n) >= 0.0);
        if inside {
            return q;
        }
    }
    let seg = |u: V3, v: V3| {
        let d = sub(v, u);
        let dd = dot(d, d);
        let s = if dd > 0.0 { (dot(sub(p, u), d) / dd).clamp(0.0, 1.0) } else { 0.0 };
        add(u, scale(d, s))
    };
    [seg(a, b), seg(b, c), seg(c, a)].into_iter().min_by(|x, y| norm(sub(*x, p)).total_cmp(&norm(sub(*y, p)))).unwrap_or(a)
}

/// Where the field is read for surface point `q` on triangle `t`: lifted off walls, further
/// out (up to three times) where the first point is not in the flow.
fn sample(field: &Sampler<3>, soup: &Soup, q: V3, t: usize, hint: Option<Location>) -> Option<(V3, Location)> {
    let tri = &soup.tris[t];
    let tries: &[f64] = if tri.lift > 0.0 { &[1.0, 2.0, 3.0] } else { &[0.0] };
    for m in tries {
        let s = add(q, scale(tri.normal, m * tri.lift));
        if let Some(l) = field.locate(s, hint) {
            return Some((s, l));
        }
    }
    None
}

/// The flow along the surface at `q` (triangle `t`): the field less its part along the normal.
fn tangential(field: &Sampler<3>, soup: &Soup, q: V3, t: usize, hint: Option<Location>) -> Option<(V3, V3, Location)> {
    let (s, l) = sample(field, soup, q, t, hint)?;
    let v = field.value(l, s);
    let n = soup.tris[t].normal;
    Some((sub(v, scale(n, dot(v, n))), s, l))
}

fn trace_one(field: &Sampler<3>, soup: &Soup, seed: V3, sign: f64, max_len: f64, still: f64) -> Option<SurfacePath> {
    let (mut q, mut t) = soup.project(seed)?;
    let (_, s0, mut hint) = tangential(field, soup, q, t, None)?;
    let mut path = SurfacePath { points: vec![q], samples: vec![s0] };
    let mut len = 0.0;
    for _ in 0..MAX_STEPS {
        let Some((v1, _, l1)) = tangential(field, soup, q, t, Some(hint)) else { break };
        if norm(v1) <= still {
            break;
        }
        let h = (STEP * field.cell_size(l1)).min(max_len - len);
        if h <= 0.0 {
            break;
        }
        let k1 = scale(unit(v1), sign);
        let Some((qm, tm)) = soup.project(add(q, scale(k1, 0.5 * h))) else { break };
        let Some((v2, _, l2)) = tangential(field, soup, qm, tm, Some(l1)) else { break };
        if norm(v2) <= still {
            break;
        }
        let k2 = scale(unit(v2), sign);
        if dot(k1, k2) <= 0.0 {
            break; // the flow turns back: a separation or attachment line
        }
        let aim = add(q, scale(k2, h));
        let Some((qn, tn)) = soup.project(aim) else { break };
        let moved = norm(sub(qn, q));
        // off the surface's edge, or stuck against it
        if norm(sub(qn, aim)) > 0.25 * h || moved < 0.1 * h {
            break;
        }
        let Some((_, sn, ln)) = tangential(field, soup, qn, tn, Some(l2)) else { break };
        len += moved;
        q = qn;
        t = tn;
        hint = ln;
        path.points.push(q);
        path.samples.push(sn);
        if len >= max_len {
            break;
        }
    }
    Some(path)
}

/// About `count` surface streamlines over `faces`, seeded evenly by area. `max_length` 0: twice
/// the diagonal of the surfaces' box.
pub fn trace(faces: &[BoundaryFace], field: &Sampler<3>, count: u32, direction: StreamDirection, max_length: f64) -> Vec<SurfacePath> {
    if faces.is_empty() || field.is_empty() {
        return vec![];
    }
    let soup = Soup::new(faces);
    let max_len = if max_length > 0.0 {
        max_length
    } else {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for t in &soup.tris {
            for p in &t.p {
                for a in 0..3 {
                    lo[a] = lo[a].min(p[a]);
                    hi[a] = hi[a].max(p[a]);
                }
            }
        }
        2.0 * norm(sub(hi, lo))
    };
    let still = 1e-6 * field.max_magnitude();
    let seeds = seeds_on_faces(faces, count, false);
    seeds
        .par_iter()
        .filter_map(|s| {
            let p = match direction {
                StreamDirection::Forward => trace_one(field, &soup, *s, 1.0, max_len, still)?,
                StreamDirection::Backward => trace_one(field, &soup, *s, -1.0, max_len, still)?,
                StreamDirection::Both => {
                    let mut b = trace_one(field, &soup, *s, -1.0, max_len, still)?;
                    let f = trace_one(field, &soup, *s, 1.0, max_len, still)?;
                    b.points.reverse();
                    b.samples.reverse();
                    b.points.extend_from_slice(&f.points[1..]);
                    b.samples.extend_from_slice(&f.samples[1..]);
                    b
                }
            };
            (p.points.len() >= 2).then_some(p)
        })
        .collect()
}

/// Paths as lines, each point coloured by `colour` where the field was read for it.
pub fn lines(paths: &[SurfacePath], colour: Option<&Sampler<1>>) -> crate::geom::Valued<crate::prim::LineSet> {
    let mut out = crate::geom::Valued::<crate::prim::LineSet>::default();
    for p in paths {
        let vals: Option<Vec<f64>> = colour.map(|c| p.samples.iter().map(|s| c.at(*s).map_or(f64::NAN, |v| v[0])).collect());
        out.push(&p.points, vals.as_deref());
    }
    if colour.is_some() && out.values.is_empty() {
        out.values = vec![f64::NAN; out.prim.positions.len()];
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::lattice_set;

    fn plane_faces(z: f64, n: usize, lift_cell: f64) -> Vec<BoundaryFace> {
        let h = 1.0 / n as f64;
        let mut v = vec![];
        for i in 0..n {
            for j in 0..n {
                let (x, y) = (i as f64 * h, j as f64 * h);
                let corners = vec![[x, y, z], [x + h, y, z], [x + h, y + h, z], [x, y + h, z]];
                v.push(BoundaryFace { corners, centre: [x + 0.5 * h, y + 0.5 * h, z], normal: [0.0, 0.0, 1.0], area: h * h, cell_size: lift_cell });
            }
        }
        v
    }

    #[test]
    fn paths_follow_the_flow_along_the_surface_and_ignore_the_normal_part() {
        // swirl about (0.5, 0.5) plus a strong flow through the surface (along z)
        let set = lattice_set([40, 40, 10], [0.0; 3], 0.025, |_| 0.0, |x| [-(x[1] - 0.5), x[0] - 0.5, 5.0]);
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        let faces = plane_faces(0.1, 20, 0.0);
        let paths = trace(&faces, &u, 30, StreamDirection::Forward, 1.0);
        assert!(paths.len() > 20, "{} paths", paths.len());
        for p in &paths {
            let r0 = norm(sub(p.points[0], [0.5, 0.5, 0.1]));
            for x in &p.points {
                assert!(x[0] >= -1e-9 && x[0] <= 1.0 + 1e-9 && x[1] >= -1e-9 && x[1] <= 1.0 + 1e-9);
                assert!((x[2] - 0.1).abs() < 1e-9, "stays on the plane: {x:?}");
                // circles: the radius holds (to the step error); a circle that leaves the plane stops
                // at its edge
                assert!(r0 > 0.48 || (norm(sub(*x, [0.5, 0.5, 0.1])) - r0).abs() < 0.02 * r0.max(0.05), "{x:?} r0 {r0}");
            }
        }
        // the path length stops at the longest length
        let long: Vec<_> = paths.iter().filter(|p| p.points.len() > 10).collect();
        assert!(long.iter().all(|p| p.length() <= 1.0 + 1e-9));
    }

    #[test]
    fn on_a_wall_the_field_is_read_off_the_wall() {
        // no slip: u = (z, 0, 0); the wall at z = 0 sees the flow half a cell up
        let set = lattice_set([20, 20, 10], [0.0; 3], 0.05, |x| x[2], |x| [x[2], 0.0, 0.0]);
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        let faces = plane_faces(0.0, 10, 0.05);
        let paths = trace(&faces, &u, 10, StreamDirection::Both, 0.0);
        assert!(!paths.is_empty());
        for p in &paths {
            assert!(p.points.iter().all(|x| x[2].abs() < 1e-12 && (x[1] - p.points[0][1]).abs() < 1e-9), "straight along x on the wall");
            assert!(p.samples.iter().all(|s| (s[2] - 0.025).abs() < 1e-12), "read half a cell up");
        }
        let f = Sampler::scalar(&set, &set, &fluidcraft_case::scene::FieldRef::new("f")).unwrap();
        let l = lines(&paths, Some(&f));
        assert!(l.values.iter().all(|v| (v - 0.025).abs() < 1e-6), "coloured where read");
    }

    #[test]
    fn nearest_points_on_a_triangle() {
        let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        assert_eq!(closest_on_triangle([0.2, 0.2, 5.0], t), [0.2, 0.2, 0.0]);
        assert_eq!(closest_on_triangle([2.0, -1.0, 0.0], t), [1.0, 0.0, 0.0]);
        let q = closest_on_triangle([1.0, 1.0, 0.0], t);
        assert!((q[0] - 0.5).abs() < 1e-12 && (q[1] - 0.5).abs() < 1e-12);
    }
}
