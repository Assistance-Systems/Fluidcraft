// SPDX-License-Identifier: AGPL-3.0-or-later
//! The body-fitted grids of an axial machine's rows, one passage each, for the tests of mixing planes.
//!
//! The stream runs along +z. A row's airfoils are given by sections on cylinders about z, as tables of the two surfaces over the
//! length along the axis, with a circle for the leading and the trailing edge. On every ring of the grid the section is wrapped in an
//! O-shaped block that fills one passage: its sides follow the airfoil's mean line half a pitch away, and it ends on a plane ahead of the
//! row and one behind it, where rows of plain cells may go on. Between the tips of a row that ends below the casing and the casing the
//! section's place is filled too: with rings that start as thin as those outside, so that what leaks over the tips meets no jump in the
//! cells' size at their edges, round a core. Every cell is a hexahedron, and the two sides of a passage match face by face. The rows are
//! not joined.

use super::blade::{geometric, wrap, P2};
use super::turned::two_sided;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};

/// A section of an airfoil on the cylinder of radius `r`, `length` long along the axis.
pub struct Section {
    pub r: f64,
    pub length: f64,
    /// Rows of the distance from the leading edge along the axis (over `length`), and of the lower and the upper surface there, along the
    /// arc of the cylinder.
    pub table: Vec<[f64; 3]>,
    /// Of the leading and of the trailing edge: the circle's radius, the angle between the mean line and the arc and the one between the two
    /// surfaces (degrees).
    pub nose: [f64; 3],
    pub tail: [f64; 3],
}

/// How the lines run in the block round an airfoil. The numbers of cells are for `around` = 100.
#[derive(Clone, Copy)]
pub struct Layout {
    /// Cells on the leading edge's circle and on the trailing edge's, and the share of the others that lies on the upper surface.
    pub nose: usize,
    pub tail: usize,
    pub upper: f64,
    /// Cells on the planes ahead of the airfoil and behind it.
    pub ahead: usize,
    pub behind: usize,
    /// Slopes that the sides end with at the two planes, and the length of their cells there, over that of the planes' cells.
    pub bend: [f64; 2],
    pub ends: [f64; 2],
    /// Cells that the outer lines are turned round against the airfoil's.
    pub shift: usize,
    /// How far the lines follow the airfoil's normals, over its chord.
    pub skin: f64,
}

/// A row of airfoils.
pub struct Row {
    pub name: &'static str,
    pub count: usize,
    /// From the hub to the casing.
    pub sections: Vec<Section>,
    /// Whether the machine has the mirror image of the tables.
    pub mirrored: bool,
    pub layout: Layout,
    /// Where the leading edges lie on the axis, and the planes at the two ends of the block.
    pub z: f64,
    pub from: f64,
    pub to: f64,
    /// The radius that the airfoils end at, where they do not reach the casing: one of the rings'.
    pub tip: Option<f64>,
    /// The planes of the rows of plain cells ahead and behind, from the block outwards.
    pub ahead: Vec<f64>,
    pub behind: Vec<f64>,
}

/// A smooth curve through points with given slopes at its ends (a cubic spline over the length of the polygon), at `n + 1` even steps.
fn curve(points: &[P2], first: P2, last: P2, n: usize) -> Vec<P2> {
    let mut s = vec![0.0];
    for w in points.windows(2) {
        s.push(s[s.len() - 1] + (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]));
    }
    let k = s.len();
    let h: Vec<f64> = s.windows(2).map(|w| w[1] - w[0]).collect();
    let bends = [0, 1].map(|c| {
        let y = |i: usize| points[i][c];
        let slope = |i: usize| (y(i + 1) - y(i)) / h[i];
        // the tridiagonal equations of the second derivatives
        let (mut up, mut rhs) = (vec![0.0; k], vec![0.0; k]);
        for i in 0..k {
            let (low, diag, high, b) = match i {
                0 => (0.0, 2.0 * h[0], h[0], 6.0 * (slope(0) - first[c])),
                i if i == k - 1 => (h[i - 1], 2.0 * h[i - 1], 0.0, 6.0 * (last[c] - slope(i - 1))),
                i => (h[i - 1], 2.0 * (h[i - 1] + h[i]), h[i], 6.0 * (slope(i) - slope(i - 1))),
            };
            let (pu, pr) = if i == 0 { (0.0, 0.0) } else { (up[i - 1], rhs[i - 1]) };
            let d = diag - low * pu;
            up[i] = high / d;
            rhs[i] = (b - low * pr) / d;
        }
        for i in (0..k - 1).rev() {
            rhs[i] -= up[i] * rhs[i + 1];
        }
        rhs
    });
    (0..=n)
        .map(|j| {
            let t = s[k - 1] * j as f64 / n as f64;
            let i = s.iter().position(|&v| v >= t).unwrap_or(k - 1).max(1) - 1;
            let (a, b) = ((s[i + 1] - t) / h[i], (t - s[i]) / h[i]);
            [0, 1].map(|c| a * points[i][c] + b * points[i + 1][c] + ((a * a * a - a) * bends[c][i] + (b * b * b - b) * bends[c][i + 1]) * h[i] * h[i] / 6.0)
        })
        .collect()
}

/// Points along the polygon `p` at the shares `t` of its length.
fn along(p: &[P2], t: &[f64]) -> Vec<P2> {
    let mut s = vec![0.0];
    for w in p.windows(2) {
        s.push(s[s.len() - 1] + (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]));
    }
    let length = s[s.len() - 1];
    t.iter()
        .map(|t| {
            let i = s.iter().position(|&v| v >= t * length).unwrap_or(s.len() - 1).max(1);
            let w = (t * length - s[i - 1]) / (s[i] - s[i - 1]);
            [0, 1].map(|c| p[i - 1][c] + (p[i][c] - p[i - 1][c]) * w)
        })
        .collect()
}

/// A section as lines: the lower and the upper surface from the leading to the trailing edge's circle, and round the two edges from the
/// upper surface forward and down to the lower one, and from the lower surface to the upper one.
struct Outline {
    lower: Vec<P2>,
    upper: Vec<P2>,
    nose: Vec<P2>,
    tail: Vec<P2>,
}

const FINE: usize = 400;

impl Section {
    fn outline(&self) -> Outline {
        let at = |a: f64| [a.cos(), a.sin()];
        let [nose, tail] = [self.nose, self.tail];
        let end = self.table.len() - 1;
        // the edges' circles and the directions of the mean line there
        let (c, d) = ([nose[0], self.table[0][1]], [self.length - tail[0], self.table[end][1]]);
        let (go, leave) = ((90.0 - nose[1]).to_radians(), (tail[1] - 90.0).to_radians());
        let (open, close) = (0.5 * nose[2].to_radians(), 0.5 * tail[2].to_radians());
        let side = |column: usize, sign: f64| {
            let (a, b) = (go + sign * open, leave - sign * close);
            let (n, m) = (at(a + sign * FRAC_PI_2), at(b + sign * FRAC_PI_2));
            let (first, last) = ([c[0] + nose[0] * n[0], c[1] + nose[0] * n[1]], [d[0] + tail[0] * m[0], d[1] + tail[0] * m[1]]);
            let room = 0.02 * self.length;
            let mut p = vec![first];
            p.extend(self.table.iter().map(|t| [t[0] * self.length, t[column]]).filter(|q| q[0] > first[0] + room && q[0] < last[0] - room));
            p.push(last);
            curve(&p, at(a), at(b), FINE)
        };
        let arc = |centre: P2, radius: f64, from: f64, to: f64| -> Vec<P2> {
            (0..=FINE).map(|i| at(from + (to - from) * i as f64 / FINE as f64)).map(|u| [centre[0] + radius * u[0], centre[1] + radius * u[1]]).collect()
        };
        Outline {
            lower: side(1, -1.0),
            upper: side(2, 1.0),
            nose: arc(c, nose[0], go + open + FRAC_PI_2, go - open - FRAC_PI_2 + TAU),
            tail: arc(d, tail[0], leave + close - FRAC_PI_2, leave - close + FRAC_PI_2),
        }
    }
}

impl Row {
    /// The section's lines on the cylinder of radius `r`, the angle for the arc: a parabola through three sections.
    fn outline(&self, lines: &[Outline], r: f64) -> Outline {
        let s = &self.sections;
        let weight: Vec<f64> = (0..s.len()).map(|i| (0..s.len()).filter(|&j| j != i).map(|j| (r - s[j].r) / (s[i].r - s[j].r)).product()).collect();
        let mix = |pick: &dyn Fn(&Outline) -> &Vec<P2>| -> Vec<P2> {
            (0..=FINE)
                .map(|k| {
                    let mut p = [0.0, 0.0];
                    for ((w, o), s) in weight.iter().zip(lines).zip(s) {
                        let q = pick(o)[k];
                        p[0] += w * q[0];
                        p[1] += w * q[1] / s.r * r;
                    }
                    p
                })
                .collect()
        };
        Outline { lower: mix(&|o| &o.lower), upper: mix(&|o| &o.upper), nose: mix(&|o| &o.nose), tail: mix(&|o| &o.tail) }
    }

    /// The outline of the airfoil on the cylinder of radius `r`, anticlockwise from the upper surface's end at the trailing edge.
    pub fn midspan(&self, r: f64) -> Vec<P2> {
        let lines: Vec<Outline> = self.sections.iter().map(Section::outline).collect();
        let o = self.outline(&lines, r);
        o.upper.iter().rev().chain(&o.nose[1..]).chain(&o.lower[1..]).chain(&o.tail[1..]).copied().collect()
    }

    /// Cells round the airfoil: on the upper surface, the nose, the lower surface and the tail; on the planes ahead and behind; and on
    /// each side of the passage.
    fn cells(&self, around: usize) -> ([usize; 4], [usize; 3]) {
        let l = &self.layout;
        let scaled = |n: usize| (n * around + 50) / 100;
        let (nose, tail) = (scaled(l.nose), scaled(l.tail));
        let upper = ((around - nose - tail) as f64 * l.upper).round() as usize;
        let (ahead, behind) = (scaled(l.ahead), scaled(l.behind));
        let behind = behind + (around - ahead - behind) % 2;
        ([upper, nose, around - nose - tail - upper, tail], [ahead, behind, (around - ahead - behind) / 2])
    }

    /// Cells along the core of what fills the section's place beyond the tips and across it, and the airfoil's point that the core's front
    /// starts from: the front lies behind the nose and the back ahead of the tail, as far off their middles as the two surfaces' numbers
    /// of cells differ.
    fn filling(&self, around: usize) -> (usize, usize, usize) {
        let ([upper, nose, lower, tail], _) = self.cells(around);
        let across = around / 10;
        let off = (around / 2 - (nose + tail) / 2 - lower) / 2;
        (around / 2 - across, across, upper + nose / 2 - off - across / 2)
    }

    /// The points inside the airfoil's outline `p`: `deep` rings, the first of them `first` from the outline and the last the edge of the
    /// core, and the core's own. The rings go straight in, half as deep as the largest circle that fits inside and touches the outline
    /// there, and less deep where the core has its corners, which stick out that way. The core is the smooth map between its edges
    /// ([`smooth`]).
    fn inside(&self, p: &[P2], deep: usize, first: f64) -> Vec<P2> {
        let n = p.len();
        let (long, across, start) = self.filling(n);
        let mix = |a: P2, b: P2, t: f64| [0, 1].map(|c| a[c] + (b[c] - a[c]) * t);
        let ends: Vec<P2> = (0..n)
            .map(|k| {
                let (a, b) = (p[(k + n - 1) % n], p[(k + 1) % n]);
                let l = (b[0] - a[0]).hypot(b[1] - a[1]);
                // the outline runs anticlockwise: inwards is to its left
                let inward = [-(b[1] - a[1]) / l, (b[0] - a[0]) / l];
                let fits = |q: &P2| {
                    let d = [q[0] - p[k][0], q[1] - p[k][1]];
                    let off = d[0] * inward[0] + d[1] * inward[1];
                    if off > 1e-9 * l {
                        (d[0] * d[0] + d[1] * d[1]) / (2.0 * off)
                    } else {
                        f64::MAX
                    }
                };
                let radius = (2..n - 1).map(|i| fits(&p[(k + i) % n])).fold(f64::MAX, f64::min);
                let corner = [0, across, across + long, 2 * across + long].iter().map(|c| (k + n - (start + c) % n) % n).map(|d| d.min(n - d)).min().expect("four corners");
                let share = [0.3, 0.4, 0.47].get(corner).unwrap_or(&0.5);
                [0, 1].map(|c| p[k][c] + share * radius * inward[c])
            })
            .collect();
        let mut core: Vec<Vec<P2>> =
            (0..=long).map(|i| (0..=across).map(|j| mix(ends[(start + across + i) % n], ends[(start + n - i) % n], j as f64 / across as f64)).collect()).collect();
        for (k, e) in ends.iter().enumerate() {
            let (i, j) = edge(k, long, across, start);
            core[i][j] = *e;
        }
        smooth(&mut core);
        let lines: Vec<(P2, P2, Vec<f64>)> = p.iter().zip(&ends).map(|(a, c)| (*a, *c, geometric(deep, first / (c[0] - a[0]).hypot(c[1] - a[1])))).collect();
        let rings = (1..=deep).flat_map(|d| lines.iter().map(move |(a, c, t)| mix(*a, *c, t[d])));
        rings.chain(core[1..long].iter().flat_map(|line| line[1..across].iter().copied())).collect()
    }

    /// The airfoil's points on a ring, anticlockwise from the upper surface's end at the trailing edge, and the passage's that they go to.
    fn ring(&self, o: &Outline, r: f64, around: usize) -> (Vec<P2>, Vec<P2>) {
        let ([upper, nose, lower, tail], [ahead, behind, side]) = self.cells(around);
        let length = |p: &[P2]| p.windows(2).map(|w| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1])).sum::<f64>();
        let even = |n: usize| (0..n).map(|i| i as f64 / n as f64).collect::<Vec<f64>>();
        let (at_nose, at_tail) = (length(&o.nose) / nose as f64, length(&o.tail) / tail as f64);
        let spread = |p: &[P2], n: usize| two_sided(n, at_nose / length(p), at_tail / length(p));
        let mut p: Vec<P2> = along(&o.upper, &spread(&o.upper, upper)).into_iter().rev().take(upper).collect();
        p.extend(along(&o.nose, &even(nose)));
        p.extend(along(&o.lower, &spread(&o.lower, lower)[..lower]));
        p.extend(along(&o.tail, &even(tail)));

        // the mean line, carried on to the two planes with slopes that ease to those given
        let (from, to) = (self.from - self.z, self.to - self.z);
        let height = |line: &[P2], x: f64| {
            let i = line.iter().position(|q| q[0] >= x).unwrap_or(line.len() - 1).max(1);
            let (a, b) = (line[i - 1], line[i]);
            a[1] + (b[1] - a[1]) * ((x - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0)
        };
        let ends = [o.lower[0][0].max(o.upper[0][0]), o.lower[FINE][0].min(o.upper[FINE][0])];
        let mean = |x: f64| 0.5 * (height(&o.lower, x) + height(&o.upper, x));
        let step = (ends[1] - ends[0]) / 12.0;
        let slopes = [(mean(ends[0] + step) - mean(ends[0])) / step, (mean(ends[1]) - mean(ends[1] - step)) / step];
        let bend = self.layout.bend;
        let middle: Vec<P2> = (0..=4 * FINE)
            .map(|i| {
                let x = from + (to - from) * i as f64 / (4 * FINE) as f64;
                let y = if x < ends[0] {
                    let (l, u) = (ends[0] - from, (ends[0] - x) / (ends[0] - from));
                    mean(ends[0]) - l * (slopes[0] * u + 0.5 * (bend[0] - slopes[0]) * u * u)
                } else if x > ends[1] {
                    let (l, u) = (to - ends[1], (x - ends[1]) / (to - ends[1]));
                    mean(ends[1]) + l * (slopes[1] * u + 0.5 * (bend[1] - slopes[1]) * u * u)
                } else {
                    mean(x)
                };
                [x, y]
            })
            .collect();
        let pitch = TAU * r / self.count as f64;
        let l = length(&middle);
        let t = two_sided(side, self.layout.ends[0] * pitch / ahead as f64 / l, self.layout.ends[1] * pitch / behind as f64 / l);
        let line = along(&middle, &t);
        let mut q: Vec<P2> = line[1..].iter().rev().map(|a| [a[0], a[1] + 0.5 * pitch]).collect();
        q.extend((0..ahead).map(|i| [line[0][0], line[0][1] + pitch * (0.5 - i as f64 / ahead as f64)]));
        q.extend(line[..side].iter().map(|a| [a[0], a[1] - 0.5 * pitch]));
        q.extend((0..behind).map(|i| [line[side][0], line[side][1] + pitch * (i as f64 / behind as f64 - 0.5)]));
        q.rotate_right((self.layout.shift * around + 50) / 100);
        (p, q)
    }
}

/// The line along the core and the place on it that the outline's point `k` goes to (see [`Row::filling`]).
fn edge(k: usize, long: usize, across: usize, start: usize) -> (usize, usize) {
    let n = 2 * (long + across);
    match (k + n - start) % n {
        t if t <= across => (0, across - t),
        t if t <= across + long => (t - across, 0),
        t if t <= 2 * across + long => (long, t - across - long),
        t => (n - t, across),
    }
}

/// Moves the points within the edges of the block `x` to where the inverse of a smooth map has them (see [`wrap`]).
fn smooth(x: &mut [Vec<P2>]) {
    let (m, w) = (x.len() - 1, x[0].len() - 1);
    for pass in 0..600 {
        let plain = pass < 100;
        for i in 1..m {
            for j in 1..w {
                let half = |a: P2, b: P2| [0.5 * (a[0] - b[0]), 0.5 * (a[1] - b[1])];
                let dot = |a: P2, b: P2| a[0] * b[0] + a[1] * b[1];
                let (xi, eta) = (half(x[i + 1][j], x[i - 1][j]), half(x[i][j + 1], x[i][j - 1]));
                let (al, be, ga) = if plain { (1.0, 0.0, 1.0) } else { (dot(eta, eta), dot(xi, eta), dot(xi, xi)) };
                x[i][j] = [0, 1].map(|c| {
                    let cross = 0.25 * (x[i + 1][j + 1][c] - x[i - 1][j + 1][c] - x[i + 1][j - 1][c] + x[i - 1][j - 1][c]);
                    let new = (al * (x[i + 1][j][c] + x[i - 1][j][c]) + ga * (x[i][j + 1][c] + x[i][j - 1][c]) - 2.0 * be * cross) / (2.0 * (al + ga));
                    x[i][j][c] + 0.8 * (new - x[i][j][c])
                });
            }
        }
    }
}

/// How fine the grids are: cells round an airfoil and from it out to the passage's sides, the first of them (m), and the rings' radii.
pub struct Fineness {
    pub around: usize,
    pub out: usize,
    pub first: f64,
    pub radii: Vec<f64>,
}

/// The rows' passages, not joined. Row `R` has the patches `R blade`, `R hub`, `R casing`, `R in`, `R out` and its two sides `R low`
/// and `R high` (at the smaller and the greater angle).
pub fn passages(rows: &[Row], f: &Fineness) -> PolyMesh {
    const PATCHES: [&str; 7] = ["blade", "hub", "casing", "in", "out", "low", "high"];
    let n = f.around;
    let mut points: Vec<[f64; 3]> = vec![];
    let mut cells: Vec<Vec<Vec<usize>>> = vec![];
    let mut boundary: HashMap<Vec<usize>, usize> = HashMap::new();
    let layers = f.radii.len() - 1;
    for (k, row) in rows.iter().enumerate() {
        let (_, [ahead, behind, side]) = row.cells(n);
        let shift = (row.layout.shift * n + 50) / 100;
        let lines: Vec<Outline> = row.sections.iter().map(Section::outline).collect();
        // the outer points: where the sides and the planes start among them
        let outer = |j: usize| f.out * n + (j + shift) % n;
        let block = (f.out + 1) * n;
        let (front, back) = (row.ahead.len(), row.behind.len());
        let plain = block + front * (ahead + 1) + back * (behind + 1);
        let (long, across, start) = row.filling(n);
        let deep = f.out / 2;
        let filled = if row.tip.is_some() { deep * n + (long - 1) * (across - 1) } else { 0 };
        let ring = plain + filled;
        // the first ring beyond the tips
        let open = row.tip.map_or(layers, |t| f.radii.iter().position(|r| (r - t).abs() < 1e-9).expect("a ring at the tips"));
        let base = points.len();
        let hand = if row.mirrored { -1.0 } else { 1.0 };
        points.par_extend(f.radii.par_iter().flat_map_iter(|&r| {
            let (p, q) = row.ring(&row.outline(&lines, r), r, n);
            let mut flat: Vec<P2> = wrap(&p, &q, f.out, f.first, row.layout.skin).concat();
            for z in &row.ahead {
                flat.extend((0..=ahead).map(|i| [z - row.z, flat_y(&q, shift, side + i)]).collect::<Vec<P2>>());
            }
            for z in &row.behind {
                flat.extend((0..=behind).map(|i| [z - row.z, flat_y(&q, shift, 2 * side + ahead + i)]).collect::<Vec<P2>>());
            }
            if row.tip.is_some() {
                flat.extend(row.inside(&p, deep, f.first));
            }
            flat.into_iter().map(move |[x, y]| {
                let t = hand * y / r;
                [r * t.cos(), r * t.sin(), row.z + x]
            })
        }));
        // the points of row `a` of the plain cells ahead and behind, 0 on the block's edge
        let fore = |a: usize, i: usize| if a == 0 { outer(side + i) } else { block + (a - 1) * (ahead + 1) + i };
        let aft = |a: usize, i: usize| if a == 0 { outer(2 * side + ahead + i) } else { block + front * (ahead + 1) + (a - 1) * (behind + 1) + i };
        let mut quads: Vec<[usize; 4]> = vec![];
        for o in 0..f.out {
            quads.extend((0..n).map(|i| [o * n + i, o * n + (i + 1) % n, (o + 1) * n + (i + 1) % n, (o + 1) * n + i]));
        }
        for a in 0..front {
            quads.extend((0..ahead).map(|i| [fore(a, i), fore(a, i + 1), fore(a + 1, i + 1), fore(a + 1, i)]));
        }
        for a in 0..back {
            quads.extend((0..behind).map(|i| [aft(a, i), aft(a, i + 1), aft(a + 1, i + 1), aft(a + 1, i)]));
        }
        // the cells in the section's place: the point of the outline's line `i` on the ring `d`, and point `j` on the core's line `i`, whose
        // edge is the last ring
        let inner = |d: usize, i: usize| if d == 0 { i % n } else { plain + (d - 1) * n + i % n };
        let mut within: Vec<Vec<usize>> = (0..=long).map(|i| (0..=across).map(|j| plain + deep * n + (i.max(1) - 1) * (across - 1) + j.max(1) - 1).collect()).collect();
        for k in 0..n {
            let (i, j) = edge(k, long, across, start);
            within[i][j] = inner(deep, k);
        }
        let mut place: Vec<[usize; 4]> = (0..deep).flat_map(|d| (0..n).map(move |i| [inner(d + 1, i), inner(d + 1, i + 1), inner(d, i + 1), inner(d, i)])).collect();
        place.extend((0..long).flat_map(|i| (0..across).map(move |j| (i, j))).map(|(i, j)| [within[i][j], within[i][j + 1], within[i + 1][j + 1], within[i + 1][j]]));
        // the lines of a ring that bound it, and their patches
        let (up, down) = if row.mirrored { (5, 6) } else { (6, 5) };
        let mut edges: Vec<([usize; 2], usize)> = (0..n).map(|i| ([i, (i + 1) % n], 0)).collect();
        edges.extend((0..side).map(|j| ([outer(j), outer(j + 1)], up)));
        edges.extend((side + ahead..2 * side + ahead).map(|j| ([outer(j), outer(j + 1)], down)));
        edges.extend((0..ahead).map(|i| ([fore(front, i), fore(front, i + 1)], 3)));
        edges.extend((0..behind).map(|i| ([aft(back, i), aft(back, i + 1)], 4)));
        for a in 0..front {
            edges.push(([fore(a, 0), fore(a + 1, 0)], up));
            edges.push(([fore(a, ahead), fore(a + 1, ahead)], down));
        }
        for a in 0..back {
            edges.push(([aft(a, 0), aft(a + 1, 0)], down));
            edges.push(([aft(a, behind), aft(a + 1, behind)], up));
        }
        let at = |l: usize, i: usize| base + l * ring + i;
        let mut bound = |mut face: Vec<usize>, patch: usize| {
            face.sort_unstable();
            boundary.insert(face, k * PATCHES.len() + patch);
        };
        for l in 0..layers {
            for (nth, q) in quads.iter().chain(if l >= open { &place[..] } else { &[] }).enumerate() {
                // the points of a quad go round against the clock where the tables' image is mirrored
                let q = if row.mirrored { *q } else { [q[3], q[2], q[1], q[0]] };
                let p: Vec<usize> = [l, l + 1].iter().flat_map(|&l| q.map(|i| at(l, i))).collect();
                cells.push(hex_faces(&p.try_into().expect("eight points")));
                if l == 0 {
                    bound(q.map(|i| at(0, i)).to_vec(), 1);
                }
                if l == layers - 1 {
                    bound(q.map(|i| at(layers, i)).to_vec(), 2);
                }
                // the tips' lids
                if l == open && nth >= quads.len() {
                    bound(q.map(|i| at(l, i)).to_vec(), 0);
                }
            }
            for ([a, b], patch) in edges.iter().filter(|(_, patch)| *patch != 0 || l < open) {
                bound(vec![at(l, *a), at(l, *b), at(l + 1, *a), at(l + 1, *b)], *patch);
            }
        }
    }
    let names: Vec<String> = rows.iter().flat_map(|r| PATCHES.map(|p| format!("{} {p}", r.name))).collect();
    let specs: Vec<PatchSpec> =
        names.iter().enumerate().map(|(i, name)| PatchSpec::new(name.as_str(), if i % PATCHES.len() < 3 { PatchKind::Wall } else { PatchKind::Patch })).collect();
    build(points, &cells, &specs, |ids, _| {
        let mut face = ids.to_vec();
        face.sort_unstable();
        boundary[&face]
    })
    .expect("the passages are a valid mesh")
}

/// The height of the passage's outer point `j`, counted from the sides' first one.
fn flat_y(q: &[P2], shift: usize, j: usize) -> f64 {
    q[(j + shift) % q.len()][1]
}

/// How far along the line `p` its point nearest to `x` lies.
pub fn nearest(p: &[P2], x: P2) -> f64 {
    let (mut s, mut best) = (0.0, (f64::MAX, 0.0));
    for w in p.windows(2) {
        let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
        let l = d[0].hypot(d[1]);
        let t = (((x[0] - w[0][0]) * d[0] + (x[1] - w[0][1]) * d[1]) / (l * l).max(1e-300)).clamp(0.0, 1.0);
        let off = (x[0] - w[0][0] - t * d[0]).hypot(x[1] - w[0][1] - t * d[1]);
        if off < best.0 {
            best = (off, s + t * l);
        }
        s += l;
    }
    best.1
}

/// How far along an airfoil's outline ([`Row::midspan`]) the point `x` behind the leading edge lies on the upper surface (`side` 1), the
/// lower one (-1) or the trailing edge between them (0).
pub fn tap(p: &[P2], side: f64, x: f64) -> f64 {
    let mut s = vec![0.0];
    for w in p.windows(2) {
        s.push(s[s.len() - 1] + (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]));
    }
    let extreme = |sign: f64| (0..p.len()).max_by(|&a, &b| (sign * p[a][0]).total_cmp(&(sign * p[b][0]))).expect("points");
    let (front, last) = (extreme(-1.0), p.len() - 1);
    // the upper surface runs forward from the start; the hindmost point lies on the trailing edge's circle, before the start or after it
    let back = extreme(1.0);
    let crossing = |from: usize, to: usize, rising: bool| (from..to).find(|&i| if rising { p[i][0] <= x && p[i + 1][0] >= x } else { p[i][0] >= x && p[i + 1][0] <= x });
    let at = |i: usize| s[i] + (s[i + 1] - s[i]) * ((x - p[i][0]) / (p[i + 1][0] - p[i][0])).clamp(0.0, 1.0);
    match side {
        // the foremost tap may lie a hair ahead of the outline
        d if d != 0.0 && x <= p[front][0] => s[front],
        d if d > 0.0 => crossing(0, front, false).map_or(if back > front { s[back] } else { 0.0 }, at),
        d if d < 0.0 => crossing(front, last, true).map_or(s[last], at),
        // the middle of the trailing edge's circle
        _ => 0.5 * (s[last] + s[last - 400]),
    }
}
