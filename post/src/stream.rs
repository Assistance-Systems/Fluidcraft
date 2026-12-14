// SPDX-License-Identifier: AGPL-3.0-or-later
//! Streamlines: paths that follow a vector field from seed points ("Streamlines" in STAR-CCM+,
//! "Pathlines" in Fluent for a steady flow).
//!
//! Each path is traced with fourth-order Runge-Kutta steps of about 0.3 of the local cell size,
//! downstream, upstream or both ways from its seed (one line through the seed). A path stops
//! where it leaves every zone or enters a cell that is not drawn, where the flow stands still
//! (below a millionth of the largest speed), at its longest length or after 10 000 steps. Seeds
//! are traced in parallel; values are read with [`Sampler`], so paths cross from one zone to
//! another where they overlap.

use crate::data::FieldSet;
use crate::geom::{add, norm, plane_basis, scale, sub, unit, Valued, V3};
use crate::interp::{Location, Sampler};
use crate::prim::LineSet;
use crate::scene::Geometry;
use crate::surface::{boundary_faces, BoundaryFace};
use fluidcraft_case::scene::{Seeds, StreamDirection};
use rayon::prelude::*;

/// Steps per direction at most.
pub const MAX_STEPS: usize = 10_000;
/// Step length as a fraction of the local cell size.
const STEP: f64 = 0.3;

/// The `i`-th number of the van der Corput sequence in `base` (0..1, evenly spread).
pub(crate) fn halton(mut i: u64, base: u64) -> f64 {
    let (mut f, mut r) = (1.0, 0.0);
    while i > 0 {
        f /= base as f64;
        r += f * (i % base) as f64;
        i /= base;
    }
    r
}

/// The longest path when none is set: twice the diagonal of the domain.
pub fn default_length(set: &FieldSet) -> f64 {
    set.bounds().map_or(0.0, |(lo, hi)| 2.0 * norm(sub(hi, lo)))
}

/// The seed points of `seeds` in the global frame, and the surface names that match nothing.
/// Line: `count` points from `from` to `to`, both ends included. Plane: a `count` × `count`
/// grid of points `size` wide, centred on `origin`. Sphere: `count` points spread evenly through
/// the ball. Surfaces: about `count` points spread over the faces by area, half a cell off the
/// wall.
pub fn seed_points(set: &FieldSet, seeds: &Seeds, geometry: &[Geometry]) -> (Vec<V3>, Vec<String>) {
    match seeds {
        Seeds::Line { from, to, count } => {
            let n = *count as usize;
            let pts = match n {
                0 => vec![],
                1 => vec![scale(add(*from, *to), 0.5)],
                _ => (0..n).map(|i| add(*from, scale(sub(*to, *from), i as f64 / (n - 1) as f64))).collect(),
            };
            (pts, vec![])
        }
        Seeds::Plane { origin, normal, size, count } => {
            let n = *count as usize;
            let (u, v) = plane_basis(unit(*normal));
            if unit(*normal) == [0.0; 3] {
                return (vec![], vec![]);
            }
            let mut pts = Vec::with_capacity(n * n);
            for j in 0..n {
                for i in 0..n {
                    let (a, b) = (((i as f64 + 0.5) / n as f64 - 0.5) * size, ((j as f64 + 0.5) / n as f64 - 0.5) * size);
                    pts.push(add(*origin, add(scale(u, a), scale(v, b))));
                }
            }
            (pts, vec![])
        }
        Seeds::Sphere { centre, radius, count } => {
            let pts = (1..=*count as u64)
                .map(|i| {
                    let r = radius * halton(i, 2).cbrt();
                    let z = 1.0 - 2.0 * halton(i, 3);
                    let phi = 2.0 * std::f64::consts::PI * halton(i, 5);
                    let s = (1.0 - z * z).max(0.0).sqrt();
                    add(*centre, scale([s * phi.cos(), s * phi.sin(), z], r))
                })
                .collect();
            (pts, vec![])
        }
        Seeds::Surfaces { names, count } => {
            let (faces, missing) = boundary_faces(set, names, geometry);
            (seeds_on_faces(&faces, *count, true), missing)
        }
    }
}

/// About `count` points spread evenly over `faces` by area; with `lift`, half a cell off each
/// face into the fluid (a face with no cell size, as on a derived part, stays where it is).
pub fn seeds_on_faces(faces: &[BoundaryFace], count: u32, lift: bool) -> Vec<V3> {
    let total: f64 = faces.iter().map(|f| f.area).sum();
    let mut pts = vec![];
    if total.is_nan() || total <= 0.0 || count == 0 {
        return pts;
    }
    let (mut acc, mut emitted, mut k) = (0.0, 0usize, 0u64);
    for f in faces {
        acc += f.area / total * count as f64;
        let n = (acc.round() as usize).saturating_sub(emitted);
        emitted += n;
        // the face as a fan of triangles around its centre, picked by area
        let m = f.corners.len();
        let tri_area = |i: usize| 0.5 * norm(crate::geom::cross(sub(f.corners[i], f.centre), sub(f.corners[(i + 1) % m], f.centre)));
        let areas: Vec<f64> = (0..m).map(tri_area).collect();
        let sum: f64 = areas.iter().sum();
        for _ in 0..n {
            k += 1;
            let (r1, r2, r3) = (halton(k, 2), halton(k, 3), halton(k, 5));
            let mut pick = r3 * sum;
            let mut t = 0;
            while t + 1 < m && pick > areas[t] {
                pick -= areas[t];
                t += 1;
            }
            let (a, b, c) = (f.centre, f.corners[t], f.corners[(t + 1) % m]);
            let s = r1.sqrt();
            let p = add(add(scale(a, 1.0 - s), scale(b, s * (1.0 - r2))), scale(c, s * r2));
            pts.push(if lift { add(p, scale(f.normal, 0.5 * f.cell_size)) } else { p });
        }
    }
    pts
}

/// A traced path in the global frame, with the cell each point lies in.
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    pub points: Vec<V3>,
    pub at: Vec<Location>,
}

impl Path {
    pub fn length(&self) -> f64 {
        self.points.windows(2).map(|w| norm(sub(w[1], w[0]))).sum()
    }
}

/// One fourth-order Runge-Kutta step of `dt` from `x` (in cell `loc`, where the field is `k1`),
/// following `sign` × the field; None when a stage leaves the flow.
fn rk4(field: &Sampler<3>, x: V3, loc: Location, k1: V3, dt: f64, sign: f64) -> Option<(V3, Location)> {
    let p2 = add(x, scale(k1, 0.5 * dt));
    let l2 = field.locate(p2, Some(loc))?;
    let k2 = scale(field.value(l2, p2), sign);
    let p3 = add(x, scale(k2, 0.5 * dt));
    let l3 = field.locate(p3, Some(l2))?;
    let k3 = scale(field.value(l3, p3), sign);
    let p4 = add(x, scale(k3, dt));
    let l4 = field.locate(p4, Some(l3))?;
    let k4 = scale(field.value(l4, p4), sign);
    let xn = add(x, scale(add(add(k1, k4), scale(add(k2, k3), 2.0)), dt / 6.0));
    let ln = field.locate(xn, Some(l4))?;
    Some((xn, ln))
}

/// Trace one way from `seed` (in `start`): `sign` 1 downstream, -1 upstream.
fn trace_one(field: &Sampler<3>, seed: V3, start: Location, sign: f64, max_len: f64, still: f64, opts: Integration) -> (Vec<V3>, Vec<Location>) {
    let mut pts = vec![seed];
    let mut at = vec![start];
    let (mut x, mut loc, mut len) = (seed, start, 0.0);
    for _ in 0..opts.max_steps {
        let k1 = scale(field.value(loc, x), sign);
        let speed = norm(k1);
        if speed.is_nan() || speed <= still {
            break;
        }
        let mut dt = opts.step * field.cell_size(loc) / speed;
        // halve the step near the edge of the flow, so the path ends close to it
        let mut step = None;
        for _ in 0..8 {
            if let Some(s) = rk4(field, x, loc, k1, dt, sign) {
                step = Some(s);
                break;
            }
            dt *= 0.5;
        }
        let Some((mut xn, mut ln)) = step else { break };
        let mut chord = norm(sub(xn, x));
        let last = len + chord >= max_len;
        if last && chord > 0.0 {
            // shorten the last step to end at the longest length
            if let Some((xs, ls)) = rk4(field, x, loc, k1, dt * (max_len - len) / chord, sign) {
                (xn, ln) = (xs, ls);
                chord = norm(sub(xn, x));
            }
        }
        len += chord;
        (x, loc) = (xn, ln);
        pts.push(x);
        at.push(loc);
        if last || chord.is_nan() || chord <= 0.0 {
            break;
        }
    }
    (pts, at)
}

/// How finely paths are traced: the step as a fraction of the local cell size, and the most
/// steps each way.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Integration {
    pub step: f64,
    pub max_steps: usize,
}

impl Default for Integration {
    fn default() -> Self {
        Integration { step: STEP, max_steps: MAX_STEPS }
    }
}

impl Integration {
    /// From a displayer's settings, where 0 means automatic. The step stays within 0.01 to 2
    /// cells and the steps under a million, so a typing slip cannot hang the view.
    pub fn from_settings(step: f64, max_steps: u32) -> Integration {
        let step = if step > 0.0 && step.is_finite() { step.clamp(0.01, 2.0) } else { STEP };
        let max_steps = if max_steps > 0 { (max_steps as usize).min(1_000_000) } else { MAX_STEPS };
        Integration { step, max_steps }
    }
}

/// Trace a path from each seed that lies in the flow, following `direction`, at most
/// `max_length` long (0: [`default_length`] of `set`).
pub fn trace(set: &FieldSet, field: &Sampler<3>, seeds: &[V3], direction: StreamDirection, max_length: f64) -> Vec<Path> {
    trace_with(set, field, seeds, direction, max_length, Integration::default())
}

/// [`trace`] with the integration settings `opts`.
pub fn trace_with(set: &FieldSet, field: &Sampler<3>, seeds: &[V3], direction: StreamDirection, max_length: f64, opts: Integration) -> Vec<Path> {
    let max_len = if max_length > 0.0 { max_length } else { default_length(set) };
    let still = 1e-6 * field.max_magnitude();
    seeds
        .par_iter()
        .filter_map(|s| {
            let start = field.locate(*s, None)?;
            let (mut pts, mut at) = match direction {
                StreamDirection::Forward => trace_one(field, *s, start, 1.0, max_len, still, opts),
                StreamDirection::Backward => trace_one(field, *s, start, -1.0, max_len, still, opts),
                StreamDirection::Both => {
                    let (mut bp, mut ba) = trace_one(field, *s, start, -1.0, max_len, still, opts);
                    let (fp, fa) = trace_one(field, *s, start, 1.0, max_len, still, opts);
                    bp.reverse();
                    ba.reverse();
                    bp.extend_from_slice(&fp[1..]);
                    ba.extend_from_slice(&fa[1..]);
                    (bp, ba)
                }
            };
            pts.shrink_to_fit();
            at.shrink_to_fit();
            (pts.len() >= 2).then_some(Path { points: pts, at })
        })
        .collect()
}

/// Paths as lines, with the value of `colour` at each point (None: one colour).
pub fn lines(paths: &[Path], colour: Option<&Sampler<1>>) -> Valued<LineSet> {
    let mut out = Valued::<LineSet>::default();
    let vals: Vec<Option<Vec<f64>>> = paths
        .par_iter()
        .map(|p| {
            colour.map(|c| {
                let mut hint = None;
                p.points
                    .iter()
                    .map(|x| {
                        hint = c.locate(*x, hint);
                        hint.map_or(f64::NAN, |h| c.value(h, *x)[0])
                    })
                    .collect()
            })
        })
        .collect();
    for (p, v) in paths.iter().zip(&vals) {
        out.push(&p.points, v.as_deref());
    }
    if colour.is_some() && out.values.is_empty() {
        out.values = vec![f64::NAN; out.prim.positions.len()];
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finer_steps_and_fewer_steps() {
        let set = crate::interp::tests::lattice_set([20, 20, 20], [0.0; 3], 0.05, |x| x[0], |_| [1.0, 0.0, 0.0]);
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        let seed = [[0.02, 0.5, 0.5]];
        let n = |o: Integration| trace_with(&set, &u, &seed, StreamDirection::Forward, 0.0, o)[0].points.len() - 1;
        let base = n(Integration::default());
        let fine = n(Integration::from_settings(0.1, 0));
        assert!(fine > 2 * base, "{fine} vs {base}");
        assert_eq!(n(Integration::from_settings(0.0, 5)), 5);
        assert_eq!(Integration::from_settings(-1.0, 0), Integration::default());
    }
    use crate::geom::dot;
    use crate::interp::tests::{lattice_set, poly_set};
    use fluidcraft_case::scene::FieldRef;

    #[test]
    fn solid_body_rotation_closes_after_one_turn() {
        // u = ω × r about the z axis through (0.5, 0.5): circles
        let spin = |x: V3| [-(x[1] - 0.5), x[0] - 0.5, 0.0];
        let lat = lattice_set([40, 40, 4], [0.0; 3], 1.0 / 40.0, |_| 0.0, spin);
        let poly = poly_set([24, 24, 3], [0.0; 3], [1.0, 1.0, 0.1], 0.3, |_| 0.0, spin);
        for (set, name) in [(lat, "lattice"), (poly, "poly")] {
            let u = Sampler::vector(&set, &set, "Velocity").unwrap();
            let r = 0.3;
            let seed = [0.5 + r, 0.5, 0.05];
            let turn = 2.0 * std::f64::consts::PI * r;
            let paths = trace(&set, &u, &[seed], StreamDirection::Forward, turn);
            assert_eq!(paths.len(), 1);
            let p = &paths[0];
            let end = *p.points.last().unwrap();
            let gap = norm(sub(end, seed));
            eprintln!("{name}: one turn of radius {r} closes within {:.2e} of the radius ({} steps)", gap / r, p.points.len() - 1);
            assert!(gap < 0.01 * r, "{name}: the turn misses its start by {gap}");
            assert!((p.length() - turn).abs() < 1e-3 * turn, "{name}: {}", p.length());
            // and stays on the circle
            for x in &p.points {
                assert!((norm(sub(*x, [0.5, 0.5, x[2]])) - r).abs() < 0.01 * r, "{name}: {x:?}");
            }
            // about 0.3 cell per step
            let h = if name == "lattice" { 1.0 / 40.0 } else { (0.1f64 / 3.0).cbrt() * (1.0 / 24.0f64).powf(2.0 / 3.0) };
            let steps = p.points.len() - 1;
            assert!((steps as f64) > 0.5 * turn / (0.3 * h) && (steps as f64) < 2.0 * turn / (0.3 * h), "{name}: {steps} steps");
        }
    }

    #[test]
    fn uniform_flow_gives_straight_lines_that_stop_at_the_edge_or_the_length() {
        let uni = |_: V3| [1.0, 0.5, 0.0];
        let lat = lattice_set([20, 10, 4], [0.0; 3], 0.05, |x| x[0], uni);
        let poly = poly_set([20, 10, 4], [0.0; 3], [1.0, 0.5, 0.2], 0.3, |x| x[0], uni);
        let dir = unit([1.0, 0.5, 0.0]);
        for (set, name) in [(lat, "lattice"), (poly, "poly")] {
            let u = Sampler::vector(&set, &set, "Velocity").unwrap();
            let seed = [0.2, 0.1, 0.1];
            // to the domain's edge: x = 1 is reached at y = 0.5 first? y = 0.1 + 0.5 (x − 0.2)
            // reaches 0.5 at x = 1.0 exactly; both edges at the same point
            let p = &trace(&set, &u, &[seed], StreamDirection::Forward, 0.0)[0];
            for x in &p.points {
                let d = sub(*x, seed);
                let off = sub(d, scale(dir, dot(d, dir)));
                assert!(norm(off) < 1e-9, "{name}: {x:?} is off the line");
            }
            let end = *p.points.last().unwrap();
            assert!((end[0] - 1.0).abs() < 0.01 && (end[1] - 0.5).abs() < 0.01, "{name}: ends at {end:?}");
            // at the longest length
            let p = &trace(&set, &u, &[seed], StreamDirection::Forward, 0.3)[0];
            assert!((p.length() - 0.3).abs() < 1e-9, "{name}: {}", p.length());
            // both ways: one line through the seed, upstream to the edge x = 0 or y = 0
            let p = &trace(&set, &u, &[seed], StreamDirection::Both, 0.0)[0];
            let first = p.points[0];
            assert!(first[0] < 0.01 || first[1] < 0.01, "{name}: starts at {first:?}");
            assert!(p.points.iter().any(|x| norm(sub(*x, seed)) < 1e-12));
            // coloured by f = x
            let c = Sampler::scalar(&set, &set, &FieldRef::new("f")).unwrap();
            let l = lines(std::slice::from_ref(p), Some(&c));
            assert_eq!(l.lines(), 1);
            for (x, v) in l.prim.positions.iter().zip(&l.values) {
                assert!((v - x[0] as f64).abs() < 1e-5, "{name}: {x:?} {v}");
            }
        }
    }

    #[test]
    fn seeds_outside_the_flow_or_in_still_water_give_no_line() {
        let set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |_| 0.0, |x| if x[0] < 0.5 { [0.0; 3] } else { [1.0, 0.0, 0.0] });
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        let paths = trace(&set, &u, &[[5.0, 0.5, 0.5], [0.1, 0.1, 0.1]], StreamDirection::Forward, 0.0);
        assert!(paths.is_empty(), "{paths:?}");
    }

    #[test]
    fn seed_shapes() {
        let set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |_| 0.0, |_| [1.0, 0.0, 0.0]);
        let (l, _) = seed_points(&set, &Seeds::Line { from: [0.0; 3], to: [1.0, 0.0, 0.0], count: 5 }, &[]);
        assert_eq!(l, vec![[0.0; 3], [0.25, 0.0, 0.0], [0.5, 0.0, 0.0], [0.75, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let (p, _) = seed_points(&set, &Seeds::Plane { origin: [0.5; 3], normal: [0.0, 0.0, 2.0], size: 0.4, count: 4 }, &[]);
        assert_eq!(p.len(), 16);
        assert!(p.iter().all(|x| x[2] == 0.5 && (x[0] - 0.5).abs() <= 0.15 + 1e-12 && (x[1] - 0.5).abs() <= 0.15 + 1e-12));
        let (s, _) = seed_points(&set, &Seeds::Sphere { centre: [0.5; 3], radius: 0.2, count: 200 }, &[]);
        assert_eq!(s.len(), 200);
        assert!(s.iter().all(|x| norm(sub(*x, [0.5; 3])) <= 0.2 + 1e-12));
        // evenly through the ball: about an eighth inside half the radius
        let inner = s.iter().filter(|x| norm(sub(**x, [0.5; 3])) < 0.1).count();
        assert!((15..=35).contains(&inner), "{inner}");
    }

    #[test]
    fn seeds_on_surfaces_sit_just_off_the_wall() {
        use fluidcraft_mesh::block::BlockMesh;
        use fluidcraft_mesh::PatchKind;
        let mut set = poly_set([4, 4, 4], [0.0; 3], [1.0; 3], 0.0, |_| 0.0, |_| [1.0, 0.0, 0.0]);
        let m = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).side(4, "Floor", PatchKind::Wall).build().unwrap();
        set.zones[0].mesh = crate::data::ZoneMesh::Poly(std::sync::Arc::new(m));
        let (s, missing) = seed_points(&set, &Seeds::Surfaces { names: vec![], count: 50 }, &[]);
        assert!(missing.is_empty());
        assert_eq!(s.len(), 50);
        // half a cell (0.25 / 2) above the floor
        assert!(s.iter().all(|x| (x[2] - 0.125).abs() < 1e-9 && (0.0..=1.0).contains(&x[0]) && (0.0..=1.0).contains(&x[1])), "{s:?}");
        let (_, missing) = seed_points(&set, &Seeds::Surfaces { names: vec!["Deck".into()], count: 5 }, &[]);
        assert_eq!(missing, vec!["Deck".to_string()]);
    }
}
