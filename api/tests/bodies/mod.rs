// SPDX-License-Identifier: AGPL-3.0-or-later
//! The bodies of the validation cases that hold the wind tunnel set-up against published measurements, as closed
//! surfaces of triangles: lengths in metres, the wind along +X, Z up.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::path::Path;

pub type V3 = [f64; 3];
pub type Triangles = Vec<[V3; 3]>;

/// Write named surfaces to one STL file in text, a solid for each, as a CAD program writes named faces.
pub fn write_named(path: &Path, surfaces: &[(&str, Triangles)]) {
    let mut text = String::new();
    for (name, triangles) in surfaces {
        writeln!(text, "solid {name}").unwrap();
        for t in triangles {
            text += "facet normal 0 0 0\nouter loop\n";
            for v in t {
                writeln!(text, "vertex {} {} {}", v[0] as f32, v[1] as f32, v[2] as f32).unwrap();
            }
            text += "endloop\nendfacet\n";
        }
        writeln!(text, "endsolid {name}").unwrap();
    }
    std::fs::write(path, text).unwrap();
}

/// The volume inside the triangles. Every edge must be used once in each direction, so that they close with their
/// outsides out.
pub fn volume(triangles: &[[V3; 3]]) -> f64 {
    let key = |v: V3| v.map(|x| (x * 1e7).round() as i64);
    let mut edges = HashMap::new();
    let mut volume = 0.0;
    for [a, b, c] in triangles {
        volume += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0;
        for (u, v) in [(a, b), (b, c), (c, a)] {
            *edges.entry((key(*u), key(*v))).or_insert(0) += 1;
        }
    }
    for ((u, v), n) in &edges {
        assert!(u != v && *n == 1 && edges.get(&(*v, *u)) == Some(&1), "an open or doubled edge from {u:?} to {v:?}");
    }
    volume
}

/// Triangles from `p` to every step of the line `ring`; turned round when `flip`.
fn fan(p: V3, ring: &[V3], flip: bool) -> Triangles {
    ring.windows(2).map(|s| if flip { [p, s[1], s[0]] } else { [p, s[0], s[1]] }).collect()
}

/// The Ahmed body (Ahmed, Ramm & Faltin 1984): 1.044 m long, 0.389 m wide and 0.288 m high, its front edges rounded with
/// 0.1 m, and a slant of 0.222 m at `slant` degrees behind the roof. It stands 50 mm over the ground, z = 0, on four legs
/// 30 mm thick. The legs reach 20 mm into the body.
pub mod ahmed {
    pub const LENGTH: f64 = 1.044;
    pub const WIDTH: f64 = 0.389;
    pub const HEIGHT: f64 = 0.288;
    pub const RADIUS: f64 = 0.1;
    pub const SLANT: f64 = 0.222;
    pub const CLEARANCE: f64 = 0.05;
    pub const LEG: f64 = 0.03;
    pub const LEGS_AT: ([f64; 2], f64) = ([0.202, 0.672], 0.1635);
}

pub fn ahmed_body(slant: f64) -> Vec<(&'static str, Triangles)> {
    use ahmed::*;
    // the angle of the rounding, across the width and up the height: from -90 degrees on one side to 90 on the other
    let steps = 12;
    let turn: Vec<f64> = (0..=steps).map(|i| 0.5 * PI * i as f64 / steps as f64).collect();
    let angle: Vec<f64> = turn.iter().rev().map(|t| -t).chain(turn.iter().copied()).collect();
    let across = |half: f64| -> Vec<f64> { angle.iter().enumerate().map(|(i, t)| if i <= steps { RADIUS * t.sin() - half } else { RADIUS * t.sin() + half }).collect() };
    let middle = CLEARANCE + 0.5 * HEIGHT;
    let ys = across(0.5 * WIDTH - RADIUS);
    let zs: Vec<f64> = across(0.5 * HEIGHT - RADIUS).iter().map(|z| z + middle).collect();
    // the nose is what a body rounded above and below and one rounded at its sides have in common
    let p = |i: usize, j: usize| [RADIUS * (1.0 - angle[i].abs().max(angle[j].abs()).cos()), ys[i], zs[j]];
    let mut nose = vec![];
    for i in 0..angle.len() - 1 {
        for j in 0..angle.len() - 1 {
            let [a, b, c, d] = [p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)];
            // where the two roundings meet, a crease runs through the corners of the cells
            if (i < steps && j < steps) || (i > steps && j > steps) {
                nose.extend([[a, c, b], [a, d, c]]);
            } else {
                nose.extend([[a, d, b], [b, d, c]]);
            }
        }
    }
    let (low, high, half) = (CLEARANCE, CLEARANCE + HEIGHT, 0.5 * WIDTH);
    let (sin, cos) = slant.to_radians().sin_cos();
    let (begins, ends) = (LENGTH - SLANT * cos, high - SLANT * sin);
    let mut sides = vec![];
    for y in [-half, half] {
        let mut ring: Vec<V3> = zs.iter().map(|z| [RADIUS, y, *z]).collect();
        ring.extend([[begins, y, high], [LENGTH, y, ends]]);
        sides.extend(fan([LENGTH, y, low], &ring, y < 0.0));
    }
    let edge = |x: f64, z: f64| -> Vec<V3> { ys.iter().map(|y| [RADIUS, *y, z]).chain([[x, half, z]]).collect() };
    let [a, b, c, d] = [[begins, -half, high], [LENGTH, -half, ends], [LENGTH, half, ends], [begins, half, high]];
    let [e, f] = [[LENGTH, -half, low], [LENGTH, half, low]];
    let ([front, back], leg_y) = LEGS_AT;
    let legs = [[front, -leg_y], [front, leg_y], [back, -leg_y], [back, leg_y]].iter().flat_map(|at| leg(*at, LEG, CLEARANCE + 0.02)).collect();
    vec![
        ("nose", nose),
        ("sides", sides),
        ("roof", fan(a, &edge(begins, high), true)),
        ("floor", fan(e, &edge(LENGTH, low), false)),
        ("slant", vec![[a, b, c], [a, c, d]]),
        ("base", vec![[b, e, f], [b, f, c]]),
        ("legs", legs),
    ]
}

/// An upright cylinder of 24 sides from the ground to `height`.
fn leg(at: [f64; 2], thick: f64, height: f64) -> Triangles {
    let ring = |k: usize, z: f64| {
        let (s, c) = (2.0 * PI * (k % 24) as f64 / 24.0).sin_cos();
        [at[0] + 0.5 * thick * c, at[1] + 0.5 * thick * s, z]
    };
    let side = |k: usize| {
        let [a, b, c, d] = [ring(k, 0.0), ring(k + 1, 0.0), ring(k + 1, height), ring(k, height)];
        [[a, b, c], [a, c, d], [[at[0], at[1], 0.0], b, a], [[at[0], at[1], height], d, c]]
    };
    (0..24).flat_map(side).collect()
}

/// A rectangular wing of 1 m chord with the section NACA 0012 (its tail closed, as in the fourth coefficient) and square
/// tips, its nose turned `angle` degrees up round its quarter chord.
pub fn wing(span: f64, angle: f64) -> Triangles {
    let n = 80;
    let half = |x: f64| 0.6 * (0.2969 * x.sqrt() - 0.126 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4));
    let (sin, cos) = angle.to_radians().sin_cos();
    let at = |i: usize, side: f64, y: f64| {
        let x = 0.5 * (1.0 - (PI * i as f64 / n as f64).cos());
        // the nose and the tail are one point each
        let z = if i == 0 || i == n { 0.0 } else { side * half(x) };
        [0.25 + (x - 0.25) * cos + z * sin, y * span, z * cos - (x - 0.25) * sin]
    };
    let mut out = vec![];
    for i in 0..n {
        for side in [1.0, -1.0] {
            let [a, b, c, d] = [at(i, side, -0.5), at(i + 1, side, -0.5), at(i + 1, side, 0.5), at(i, side, 0.5)];
            out.extend(if side > 0.0 { [[a, b, c], [a, c, d]] } else { [[a, c, b], [a, d, c]] });
        }
        for y in [-0.5, 0.5] {
            let [a, b, c, d] = [at(i, 1.0, y), at(i, -1.0, y), at(i + 1, -1.0, y), at(i + 1, 1.0, y)];
            let tip = match i {
                0 => vec![[a, c, d]],
                _ if i == n - 1 => vec![[a, b, c]],
                _ => vec![[a, b, c], [a, c, d]],
            };
            out.extend(tip.into_iter().map(|[p, q, r]| if y > 0.0 { [p, r, q] } else { [p, q, r] }));
        }
    }
    out
}

/// A body of revolution round the X axis, from the points (x, r) of its outline: front to back, both ends on the axis.
pub fn turned(outline: &[[f64; 2]]) -> Triangles {
    let sides = 96;
    let at = |p: [f64; 2], k: usize| {
        let (s, c) = (2.0 * PI * (k % sides) as f64 / sides as f64).sin_cos();
        [p[0], p[1] * c, p[1] * s]
    };
    let mut out = vec![];
    for s in outline.windows(2) {
        for k in 0..sides {
            let [a, b, c, d] = [at(s[0], k), at(s[0], k + 1), at(s[1], k + 1), at(s[1], k)];
            if s[0][1] > 0.0 {
                out.push(if s[1][1] > 0.0 { [a, b, c] } else { [a, b, d] });
            }
            if s[1][1] > 0.0 {
                out.push([a, c, d]);
            }
        }
    }
    out
}

/// A disc 1 m across and 50 mm thick, square on to the wind.
pub fn disc() -> Triangles {
    turned(&[[0.0, 0.0], [0.0, 0.5], [0.05, 0.5], [0.05, 0.0]])
}

/// A cone 1 m across at its flat back, its point of 60 degrees to the wind.
pub fn cone() -> Triangles {
    let long = 0.5 / 30f64.to_radians().tan();
    turned(&[[0.0, 0.0], [long, 0.5], [long, 0.0]])
}

/// Half a ball, 1 m across: its round side to the wind, or its flat side.
pub fn half_ball(round_first: bool) -> Triangles {
    let arc = |i: usize| {
        let (s, c) = (0.5 * PI * i as f64 / 24.0).sin_cos();
        [-0.5 * c, if i == 0 { 0.0 } else { 0.5 * s }]
    };
    let mut line: Vec<[f64; 2]> = (0..=24).map(arc).chain([[0.0, 0.0]]).collect();
    // the last point of the arc is on the flat side
    line[24][0] = 0.0;
    if !round_first {
        line = line.iter().rev().map(|[x, r]| [-x, *r]).collect();
    }
    turned(&line)
}

/// A cube with sides of 1 m on the ground, turned `yaw` degrees round its upright axis.
pub fn cube(yaw: f64) -> Triangles {
    let (sin, cos) = yaw.to_radians().sin_cos();
    let p = |k: usize| {
        let [x, y] = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]][k % 4];
        [x * cos - y * sin, x * sin + y * cos, if k < 4 { 0.0 } else { 1.0 }]
    };
    [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]].iter().flat_map(|f| [[p(f[0]), p(f[1]), p(f[2])], [p(f[0]), p(f[2]), p(f[3])]]).collect()
}
