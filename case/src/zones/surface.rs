// SPDX-License-Identifier: AGPL-3.0-or-later
//! A zone's surface in small pieces, for the flow into it.

use crate::setup::{box_axes, unit, ZoneShape};
use std::f64::consts::{PI, TAU};

type V3 = [f64; 3];

/// A piece of a shape's surface: the point in its middle and its area as a vector into the shape,
/// m² (the sum of the unit normal over the piece, so that the pieces of a whole shape add up to
/// nothing).
pub type SurfacePiece = (V3, V3);

/// The part of a smooth surface over a range of its two coordinates, which both run from 0 to 1.
struct Patch {
    piece: SurfacePiece,
    /// How long it is along each coordinate, m. No point of it is further from its middle than the
    /// sum of the two.
    sides: [f64; 2],
}

/// `o` + Σ e x.
fn place(o: V3, parts: [(V3, f64); 3]) -> V3 {
    std::array::from_fn(|a| o[a] + parts.iter().map(|(e, x)| e[a] * x).sum::<f64>())
}

/// What two boxes have in common, if anything.
fn common(a: (V3, V3), b: (V3, V3)) -> Option<(V3, V3)> {
    let (lo, hi): (V3, V3) = (std::array::from_fn(|k| a.0[k].max(b.0[k])), std::array::from_fn(|k| a.1[k].min(b.1[k])));
    (0..3).all(|k| lo[k] < hi[k]).then_some((lo, hi))
}

/// Halve the surface `patch` runs over until its pieces are at most `spacing` across, an eighth of
/// that along the sides of the box `within`, and keep those in the box.
fn spread(patch: impl Fn([f64; 2], [f64; 2]) -> Patch, spacing: f64, within: (V3, V3), out: &mut Vec<SurfacePiece>) {
    let halves = |[a, b]: [f64; 2]| [[a, 0.5 * (a + b)], [0.5 * (a + b), b]];
    let mut left = vec![([0.0, 1.0], [0.0, 1.0])];
    while let Some((s, t)) = left.pop() {
        let Patch { piece, sides } = patch(s, t);
        let reach = sides[0] + sides[1];
        // how far its middle lies outside the box, and how far inside
        let far = (0..3).map(|a| (within.0[a] - piece.0[a]).max(piece.0[a] - within.1[a]).max(0.0).powi(2)).sum::<f64>().sqrt();
        let deep = (0..3).map(|a| (piece.0[a] - within.0[a]).min(within.1[a] - piece.0[a])).fold(f64::INFINITY, f64::min);
        if far > reach {
            continue;
        }
        let widest = sides[0].max(sides[1]);
        if widest <= spacing && (deep >= reach || widest <= spacing / 8.0) {
            if deep >= 0.0 {
                out.push(piece);
            }
        } else if sides[0] >= sides[1] {
            left.extend(halves(s).map(|s| (s, t)));
        } else {
            left.extend(halves(t).map(|t| (s, t)));
        }
    }
}

/// The sides of the box from `lo` to `hi` as far as they lie in the box `within`, cut along the
/// lines `spacing` apart from where that one begins.
fn sides((lo, hi): (V3, V3), spacing: f64, within: (V3, V3), out: &mut Vec<SurfacePiece>) {
    let cuts = |k: usize| -> Vec<[f64; 2]> {
        let (from, to) = (lo[k].max(within.0[k]), hi[k].min(within.1[k]));
        let line = |x: f64| (x - within.0[k]) / spacing;
        let at = |i: i64| (within.0[k] + i as f64 * spacing).clamp(from, to.max(from));
        (line(from).floor() as i64..line(to).ceil() as i64).map(|i| [at(i), at(i + 1)]).filter(|r| r[1] > r[0]).collect()
    };
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        let (wide, high) = (cuts(b), cuts(c));
        for (side, into) in [(lo[a], 1.0), (hi[a], -1.0)] {
            if side < within.0[a] || side > within.1[a] {
                continue;
            }
            for (s, t) in wide.iter().flat_map(|s| high.iter().map(move |t| (s, t))) {
                let (mut p, mut n) = ([0.0; 3], [0.0; 3]);
                (p[a], p[b], p[c]) = (side, 0.5 * (s[0] + s[1]), 0.5 * (t[0] + t[1]));
                n[a] = into * (s[1] - s[0]) * (t[1] - t[0]);
                out.push((p, n));
            }
        }
    }
}

impl ZoneShape {
    /// The surface of what the box `room` (a tunnel, its corners in m) holds of the shape, as far as
    /// it lies in the box `within` (a grid): the shape's own surface in there and, where the shape
    /// reaches out of the room, the room's sides. In pieces at most `spacing` (m) across, which on
    /// flat sides along the axes end on the lines `spacing` apart from where `within` begins. None
    /// for a cylinder without an axis.
    pub fn surface(&self, spacing: f64, room: (V3, V3), within: (V3, V3)) -> Vec<SurfacePiece> {
        let mut v = vec![];
        let Some(cells) = common(room, within) else { return v };
        if let ZoneShape::Box { min, max } = self {
            if let Some(held) = common((*min, *max), room) {
                sides(held, spacing, within, &mut v);
            }
            return v;
        }
        // the room's sides, where the shape reaches past them
        let bounds = self.bounds();
        if let Some(held) = common(bounds, room) {
            sides(held, spacing, within, &mut v);
            let past = |n: V3| (0..3).any(|a| n[a] > 0.0 && bounds.0[a] < room.0[a] || n[a] < 0.0 && bounds.1[a] > room.1[a]);
            v.retain(|(p, n)| past(*n) && self.contains(*p));
        }
        self.curved(0.5 * spacing, cells, &mut v);
        v
    }

    /// The surface of a sphere, a cylinder or a turned box in the box `within`, in pieces at most `spacing` across.
    fn curved(&self, spacing: f64, within: (V3, V3), v: &mut Vec<SurfacePiece>) {
        // how long a part of a circle counts as: no more than half a radian of it is one piece
        let arc = |radius: f64, angle: f64| angle * radius.max(2.0 * spacing);
        let middle = |r: [f64; 2]| 0.5 * (r[0] + r[1]);
        match self {
            ZoneShape::Box { .. } => {}
            ZoneShape::Sphere { centre, radius } => {
                let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
                // from pole to pole, and round
                let ball = |s: [f64; 2], t: [f64; 2]| {
                    let ([a, b], turn) = (s.map(|s| PI * s), TAU * (t[1] - t[0]));
                    let ((sin, cos), (sj, cj)) = (middle([a, b]).sin_cos(), (TAU * middle(t)).sin_cos());
                    let p = place(*centre, [(x, radius * sin * cj), (y, radius * sin * sj), (z, radius * cos)]);
                    // the integral of the normal over the piece
                    let wide = 0.5 * (b - a) - 0.25 * ((2.0 * b).sin() - (2.0 * a).sin());
                    let across = -radius * radius * 2.0 * (0.5 * turn).sin() * wide;
                    let up = -0.5 * radius * radius * turn * (b.sin().powi(2) - a.sin().powi(2));
                    let widest = if a <= 0.5 * PI && b >= 0.5 * PI { 1.0 } else { a.sin().max(b.sin()) };
                    Patch { piece: (p, place([0.0; 3], [(x, across * cj), (y, across * sj), (z, up)])), sides: [arc(*radius, b - a), arc(radius * widest, turn)] }
                };
                spread(ball, spacing, within, v);
            }
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let Some(z) = unit(*axis) else { return };
                // two directions across the axis
                let least = (0..3).min_by(|&a, &b| z[a].abs().total_cmp(&z[b].abs())).unwrap_or(0);
                let Some(x) = unit(super::cross(z, std::array::from_fn(|a| if a == least { 1.0 } else { 0.0 }))) else { return };
                let y = super::cross(z, x);
                let side = |s: [f64; 2], t: [f64; 2]| {
                    let (along, turn) = (length * (s[1] - s[0]), TAU * (t[1] - t[0]));
                    let (sin, cos) = (TAU * middle(t)).sin_cos();
                    let area = radius * 2.0 * (0.5 * turn).sin() * along;
                    let p = place(*centre, [(x, radius * cos), (y, radius * sin), (z, length * (middle(s) - 0.5))]);
                    Patch { piece: (p, place([0.0; 3], [(x, -area * cos), (y, -area * sin), (z, 0.0)])), sides: [along, arc(*radius, turn)] }
                };
                spread(side, spacing, within, v);
                // the end the axis comes from, and the one it points to
                for into in [1.0, -1.0] {
                    let end = |s: [f64; 2], t: [f64; 2]| {
                        let ([a, b], turn) = (s.map(|s| radius * s), TAU * (t[1] - t[0]));
                        let (sin, cos) = (TAU * middle(t)).sin_cos();
                        let r = middle([a, b]);
                        let p = place(*centre, [(x, r * cos), (y, r * sin), (z, -into * 0.5 * length)]);
                        Patch { piece: (p, z.map(|e| into * 0.5 * (b * b - a * a) * turn * e)), sides: [b - a, arc(b, turn)] }
                    };
                    spread(end, spacing, within, v);
                }
            }
            ZoneShape::TurnedBox { centre, size, turn } => {
                let along = box_axes(*turn);
                for a in 0..3 {
                    let (b, c) = ((a + 1) % 3, (a + 2) % 3);
                    for into in [1.0, -1.0] {
                        let side = |s: [f64; 2], t: [f64; 2]| {
                            let (wide, high) = (size[b] * (s[1] - s[0]), size[c] * (t[1] - t[0]));
                            let p = place(*centre, [(along[a], -into * 0.5 * size[a]), (along[b], size[b] * (middle(s) - 0.5)), (along[c], size[c] * (middle(t) - 0.5))]);
                            Patch { piece: (p, along[a].map(|e| into * wide * high * e)), sides: [wide, high] }
                        };
                        spread(side, spacing, within, v);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dot(a: V3, b: V3) -> f64 {
        (0..3).map(|k| a[k] * b[k]).sum()
    }

    /// A box around everything.
    const ALL: (V3, V3) = ([-1e9; 3], [1e9; 3]);

    /// Whether the box holds `p`, its sides included.
    fn holds((lo, hi): (V3, V3), p: V3) -> bool {
        (0..3).all(|a| p[a] >= lo[a] && p[a] <= hi[a])
    }

    fn shapes() -> [ZoneShape; 5] {
        let centre = [0.4, -1.0, 2.0];
        [
            ZoneShape::Box { min: [-1.0, 0.0, 2.0], max: [0.5, 0.2, 3.1] },
            ZoneShape::Sphere { centre, radius: 0.7 },
            ZoneShape::Cylinder { centre, axis: [2.0, -1.0, 2.0], radius: 0.6, length: 0.3 },
            ZoneShape::Cylinder { centre, axis: [0.0, 0.0, -3.0], radius: 0.2, length: 2.0 },
            ZoneShape::TurnedBox { centre, size: [1.3, 0.2, 0.9], turn: 35.0 },
        ]
    }

    #[test]
    fn the_pieces_of_a_surface_enclose_the_shape() {
        for shape in shapes() {
            let s = shape.surface(0.04, ALL, ALL);
            let sum = |f: &dyn Fn(&SurfacePiece) -> f64| s.iter().map(f).sum::<f64>();
            for a in 0..3 {
                assert!(sum(&|(_, n)| n[a]).abs() < 1e-12, "{shape:?} is not closed");
                // Gauss: the flux of the field x along x is the volume
                let volume = -sum(&|(p, n)| p[a] * n[a]);
                assert!((volume / shape.volume() - 1.0).abs() < 2e-3, "{shape:?}: {volume} along {a}, not {}", shape.volume());
            }
            // a stream comes in through what the shape shows of itself from upstream
            for dir in [[1.0, 0.0, 0.0], [0.6, 0.0, 0.8], [0.0, 1.0, 0.0]] {
                let into = sum(&|(_, n)| dot(*n, dir).max(0.0));
                assert!((into / shape.shadow(dir) - 1.0).abs() < 2e-3, "{shape:?}: {into} along {dir:?}, not {}", shape.shadow(dir));
            }
            for (p, n) in &s {
                assert!(shape.distance(*p).abs() < 1e-12, "{p:?} is not on the surface of {shape:?}");
                let step = 1e-3 / dot(*n, *n).sqrt();
                let inside: V3 = std::array::from_fn(|a| p[a] + step * n[a]);
                assert!((shape.distance(inside) + 1e-3).abs() < 1e-4, "{n:?} at {p:?} does not point into {shape:?}");
            }
        }
        assert!(ZoneShape::Cylinder { centre: [0.0; 3], axis: [0.0; 3], radius: 1.0, length: 1.0 }.surface(0.1, ALL, ALL).is_empty());
    }

    #[test]
    fn what_the_tunnel_holds_of_a_vast_shape_has_a_surface_of_its_own() {
        let room = ([0.0; 3], [2.0, 1.0, 1.0]);
        let vast = 1e7;
        let shapes = [
            // each with one side through the middle of the tunnel, x = 1
            ZoneShape::Box { min: [1.0, -vast, -vast], max: [vast, vast, vast] },
            ZoneShape::Sphere { centre: [1.0 + vast, 0.5, 0.5], radius: vast },
            ZoneShape::Cylinder { centre: [1.0 + 0.5 * vast, 0.5, 0.5], axis: [1.0, 0.0, 0.0], radius: vast, length: vast },
            ZoneShape::Cylinder { centre: [1.0 + vast, 0.5, 0.5], axis: [0.0, 0.0, 1.0], radius: vast, length: vast },
        ];
        for shape in shapes {
            // the half of the tunnel behind x = 1: closed, and 1 m³
            let s = shape.surface(0.05, room, room);
            let limit = if matches!(shape, ZoneShape::Box { .. }) { 1e-12 } else { 0.02 };
            for a in 0..3 {
                let (closed, volume) = s.iter().fold((0.0, 0.0), |(c, v), (p, n)| (c + n[a], v - p[a] * n[a]));
                assert!(closed.abs() < limit && (volume - 1.0).abs() < limit, "{shape:?}: {closed} m² open and {volume} m³ along {a}");
            }
            assert!(s.iter().all(|(p, _)| p[0] > 1.0 - 1e-6 && holds(room, *p)), "{shape:?}");
            // a grid in the tunnel has the part of it that crosses the grid
            let grid = ([0.5, 0.25, 0.0], [1.5, 0.5, 0.5]);
            let s = shape.surface(0.05, room, grid);
            let area = |way: usize, at: f64| s.iter().filter(|(p, _)| (p[way] - at).abs() < 1e-6).map(|(_, n)| n[way]).sum::<f64>();
            assert!((area(0, 1.0) - 0.125).abs() < limit && (area(2, 0.0) - 0.125).abs() < limit, "{shape:?}: {} {}", area(0, 1.0), area(2, 0.0));
            assert!(s.iter().all(|(p, _)| holds(grid, *p) && ((p[0] - 1.0).abs() < 1e-6 || p[2] == 0.0)), "{shape:?}");
            assert!(s.len() < 8000, "{} pieces for {shape:?}", s.len());
        }
    }

    #[test]
    fn the_distance_to_a_shape_is_the_way_to_its_nearest_point() {
        for shape in shapes() {
            let (lo, hi) = shape.bounds();
            let surface = shape.surface(0.03, ALL, ALL);
            for k in 0..60 {
                // points in and round the shape's box
                let f = |j: usize| ((k * j) as f64 * 0.618).fract() * 1.6 - 0.3;
                let p: V3 = [0, 1, 2].map(|a| lo[a] + (hi[a] - lo[a]) * f(a + 1));
                let d = shape.distance(p);
                assert_eq!(d <= 0.0, shape.contains(p), "{p:?} and {shape:?}");
                let near = surface.iter().map(|(q, _)| (0..3).map(|a| (p[a] - q[a]).powi(2)).sum::<f64>().sqrt()).fold(f64::INFINITY, f64::min);
                assert!(near >= d.abs() - 1e-9 && near < d.abs() + 0.02, "{p:?} is {d} from {shape:?}, and {near} from the nearest piece");
            }
        }
    }
}
