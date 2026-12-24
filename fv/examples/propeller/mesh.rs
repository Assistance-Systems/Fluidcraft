// SPDX-License-Identifier: AGPL-3.0-or-later
//! The blade and the body-fitted mesh of one blade's sector.
//!
//! The rotor turns right-handed about +z and pulls towards +z. A blade is a stack of sections:
//! chord, pitch angle, thickness and camber as functions of the radius, on one airfoil. The mesh
//! is made ring by ring: on every cylinder of radius r the blade's section is wrapped in an
//! O-shaped block that ends on a rectangle one blade pitch wide, with rows of plain cells above
//! and below it, and the rings are joined along the radius. Beyond the tip the section's place is
//! filled with cells of its own. Every cell is a hexahedron, the two sides of the sector match
//! face by face, and the cell numbering does not depend on the blade's shape, so the flow round
//! one blade is a start for the next.
#![allow(clippy::needless_range_loop)]
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use serde::Deserialize;
use std::f64::consts::PI;

type P2 = [f64; 2];

/// The SDA1075 airfoil of the DA4002 propeller, read off table 4 of Deters, Ananda and Selig
/// (AIAA 2014-2151): x/c and y/c of the upper side and of the lower side.
const UPPER: [P2; 17] = [
    [0.0, 0.0],
    [0.001894, 0.005047],
    [0.008287, 0.013758],
    [0.018960, 0.023081],
    [0.052643, 0.041731],
    [0.101982, 0.058221],
    [0.165758, 0.070588],
    [0.202594, 0.074839],
    [0.284932, 0.079143],
    [0.376692, 0.077929],
    [0.525145, 0.067169],
    [0.575694, 0.061768],
    [0.723430, 0.042837],
    [0.813012, 0.030409],
    [0.889621, 0.019963],
    [0.948605, 0.012241],
    [1.0, 0.005557],
];
const LOWER: [P2; 16] = [
    [0.0, 0.0],
    [0.004701, -0.007905],
    [0.015056, -0.014217],
    [0.030301, -0.020208],
    [0.050355, -0.025609],
    [0.104265, -0.034146],
    [0.137711, -0.037140],
    [0.216177, -0.040503],
    [0.307602, -0.040585],
    [0.408381, -0.037928],
    [0.514304, -0.033341],
    [0.620617, -0.027832],
    [0.722150, -0.022300],
    [0.813783, -0.017302],
    [0.890816, -0.013128],
    [1.0, -0.005553],
];

/// A blade: tables over r/R, read with straight lines between their rows.
#[derive(Clone, Debug, Deserialize)]
pub struct Blade {
    pub radius: f64,
    pub blades: usize,
    /// Rows of r/R, c/R, pitch angle (degrees).
    pub stations: Vec<[f64; 3]>,
    /// The section's thickness and camber over the SDA1075's (12 % and 2 %).
    #[serde(default = "one")]
    pub thickness: f64,
    #[serde(default = "one")]
    pub camber: f64,
    /// Radius of the hub over R: a cylinder that turns with the blade and runs through the whole domain.
    #[serde(default = "hub")]
    pub hub: f64,
}

fn one() -> f64 {
    1.0
}
fn hub() -> f64 {
    0.12
}

/// How fine the mesh is.
#[derive(Clone, Debug, Deserialize)]
#[serde(default)]
pub struct Fineness {
    /// Cells along each side of the section.
    pub side: usize,
    /// Cells across the trailing edge, and across the nose.
    pub edge: usize,
    /// Cells from the blade out to the rectangle.
    pub out: usize,
    /// Cells along the blade, and from the tip to the outer boundary.
    pub span: usize,
    pub beyond: usize,
    /// Rows above and below the rectangle.
    pub above: usize,
    pub below: usize,
    /// First cell on the blade, m.
    pub first: f64,
}

impl Default for Fineness {
    fn default() -> Self {
        Fineness {
            side: 48,
            edge: 6,
            out: 32,
            span: 30,
            beyond: 18,
            above: 10,
            below: 20,
            first: 1.2e-5,
        }
    }
}

/// `n + 1` numbers from 0 to 1 whose first step is `first`, each step longer than the last by
/// the same ratio.
pub fn geometric(n: usize, first: f64) -> Vec<f64> {
    if first * n as f64 >= 1.0 {
        return (0..=n).map(|i| i as f64 / n as f64).collect();
    }
    let sum = |q: f64| first * (q.powi(n as i32) - 1.0) / (q - 1.0);
    let (mut a, mut b) = (1.0 + 1e-9, 10.0);
    for _ in 0..200 {
        let q = 0.5 * (a + b);
        if sum(q) < 1.0 {
            a = q
        } else {
            b = q
        }
    }
    let q = 0.5 * (a + b);
    (0..=n)
        .map(|i| if i == n { 1.0 } else { sum_to(first, q, i) })
        .collect()
}

fn sum_to(first: f64, q: f64, i: usize) -> f64 {
    first * (q.powi(i as i32) - 1.0) / (q - 1.0)
}

/// `n + 1` numbers from 0 to 1 with a first step `a` and a last step `b` (Vinokur's stretching,
/// NASA CR-3133, with sinh and its mean).
fn two_sided(n: usize, a: f64, b: f64) -> Vec<f64> {
    let nf = n as f64;
    let (s, r) = (1.0 / (nf * (a * b).sqrt()), (b / a).sqrt());
    if s <= 1.0001 {
        return (0..=n).map(|i| i as f64 / nf).collect();
    }
    let (mut lo, mut hi) = (1e-6, 60.0);
    for _ in 0..200 {
        let d: f64 = 0.5 * (lo + hi);
        if d.sinh() / d < s {
            lo = d
        } else {
            hi = d
        }
    }
    let d = 0.5 * (lo + hi);
    (0..=n)
        .map(|i| {
            let u = 0.5 * (1.0 + (d * (i as f64 / nf - 0.5)).tanh() / (0.5 * d).tanh());
            u / (r + (1.0 - r) * u)
        })
        .collect()
}

/// Straight lines through the rows of `t` (its first column the place).
fn table<const N: usize>(t: &[[f64; N]], x: f64, col: usize) -> f64 {
    let i = t
        .iter()
        .position(|r| r[0] >= x)
        .unwrap_or(t.len() - 1)
        .max(1);
    let (a, b) = (t[i - 1], t[i]);
    a[col] + (b[col] - a[col]) * (x - a[0]) / (b[0] - a[0])
}

/// A smooth curve through the airfoil's points, y as a function of √x (a natural cubic spline;
/// near the nose y goes as √x).
struct Side {
    s: Vec<f64>,
    y: Vec<f64>,
    m: Vec<f64>,
}

impl Side {
    fn new(p: &[P2]) -> Side {
        let s: Vec<f64> = p.iter().map(|q| q[0].sqrt()).collect();
        let y: Vec<f64> = p.iter().map(|q| q[1]).collect();
        let n = s.len();
        let (mut c, mut d, mut m) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for i in 1..n - 1 {
            let (h0, h1) = (s[i] - s[i - 1], s[i + 1] - s[i]);
            let b = 2.0 * (h0 + h1) - h0 * c[i - 1];
            c[i] = h1 / b;
            d[i] = (6.0 * ((y[i + 1] - y[i]) / h1 - (y[i] - y[i - 1]) / h0) - h0 * d[i - 1]) / b;
        }
        for i in (1..n - 1).rev() {
            m[i] = d[i] - c[i] * m[i + 1];
        }
        Side { s, y, m }
    }
    fn at(&self, x: f64) -> f64 {
        let s = x.max(0.0).sqrt();
        let i = self
            .s
            .iter()
            .position(|&v| v >= s)
            .unwrap_or(self.s.len() - 1)
            .max(1);
        let h = self.s[i] - self.s[i - 1];
        let (a, b) = ((self.s[i] - s) / h, (s - self.s[i - 1]) / h);
        a * self.y[i - 1]
            + b * self.y[i]
            + ((a * a * a - a) * self.m[i - 1] + (b * b * b - b) * self.m[i]) * h * h / 6.0
    }
}

/// The outline of the section of unit chord: the trailing edge from the upper to the lower corner
/// (`edge` cells), the lower side to the nose (`side`), round the nose (`edge`), and the upper
/// side back. Anticlockwise is upper-first; this one runs clockwise with the nose at +x.
fn outline(b: &Blade, f: &Fineness) -> Vec<P2> {
    let (up, lo) = (Side::new(&UPPER), Side::new(&LOWER));
    let y = |x: f64, upper: bool| {
        let (u, l) = (up.at(x), lo.at(x));
        let (c, t) = (0.5 * (u + l) * b.camber, 0.5 * (u - l) * b.thickness);
        if upper {
            c + t
        } else {
            c - t
        }
    };
    // the nose block reaches back to this x/c on both sides
    let nose = 0.004;
    let sides = two_sided(f.side, 0.004, 0.006);
    let across = two_sided(f.edge, 0.7 / f.edge as f64, 0.7 / f.edge as f64);
    let mut p = Vec::new();
    for &t in &across[..f.edge] {
        p.push([1.0, y(1.0, true) + (y(1.0, false) - y(1.0, true)) * t]);
    }
    for &t in &sides[..f.side] {
        let x = 1.0 + (nose - 1.0) * t;
        p.push([x, y(x, false)]);
    }
    for i in 0..f.edge {
        // from the lower side round the nose, evenly in √x
        let s = nose.sqrt() * (1.0 - 2.0 * i as f64 / f.edge as f64);
        p.push([s * s, y(s * s, s < 0.0)]);
    }
    for &t in sides.iter().rev().take(f.side) {
        let x = 1.0 + (nose - 1.0) * t;
        p.push([x, y(x, true)]);
    }
    p
}

fn unit(v: P2) -> P2 {
    let n = v[0].hypot(v[1]);
    [v[0] / n, v[1] / n]
}

fn smooth(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// The points of the rectangle that the outline's points go to: `w` half its width, `h` half its
/// height. The trailing edge goes to the middle of the side at −w, the nose to that at +w.
fn rectangle(f: &Fineness, w: f64, h: f64) -> Vec<P2> {
    let (n, m) = (f.side, f.edge);
    let up = (n as f64 * 0.17).round() as usize; // cells on each half of a side
    let flat = n - 2 * up;
    let mid = 0.15 * h;
    let half: Vec<f64> = geometric(up, 1.2 * 2.0 * mid / m as f64 / (h - mid))
        .iter()
        .map(|t| mid + (h - mid) * t)
        .collect();
    let mut q = Vec::new();
    for i in 0..m {
        q.push([-w, mid - 2.0 * mid * i as f64 / m as f64]);
    }
    q.extend(half[..up].iter().map(|z| [-w, -z]));
    q.extend((0..flat).map(|i| [-w + 2.0 * w * i as f64 / flat as f64, -h]));
    q.extend(half[1..].iter().rev().map(|z| [w, -z]));
    q.extend((0..m).map(|i| [w, -mid + 2.0 * mid * i as f64 / m as f64]));
    q.extend(half[..up].iter().map(|z| [w, *z]));
    q.extend((0..flat).map(|i| [w - 2.0 * w * i as f64 / flat as f64, h]));
    q.extend(half[1..].iter().rev().map(|z| [-w, *z]));
    q
}

/// The O-block between the outline `p` and the rectangle `q`: `levels[k]` the way out, 0 to 1.
/// Lines leave the blade along its normal and bend over to the rectangle.
fn wrap(p: &[P2], q: &[P2], levels: usize, first: f64) -> Vec<Vec<P2>> {
    let n = p.len();
    let raw: Vec<P2> = (0..n)
        .map(|i| {
            let (a, b, c) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n]);
            let (u, v) = (
                unit([b[0] - a[0], b[1] - a[1]]),
                unit([c[0] - b[0], c[1] - b[1]]),
            );
            // the outline runs with the blade on its left or right: the sign is settled below
            unit([-(u[1] + v[1]), u[0] + v[0]])
        })
        .collect();
    let area: f64 = (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum();
    let sign = if area > 0.0 { -1.0 } else { 1.0 };
    let raw: Vec<P2> = raw.iter().map(|v| [v[0] * sign, v[1] * sign]).collect();
    // normals further out follow their neighbours more: fans at the corners open up
    let mut soft = raw.clone();
    for _ in 0..30 {
        let s = soft.clone();
        for i in 0..n {
            let (a, b) = (s[(i + n - 1) % n], s[(i + 1) % n]);
            soft[i] = unit([a[0] + b[0] + 2.0 * s[i][0], a[1] + b[1] + 2.0 * s[i][1]]);
        }
    }
    let chord = p
        .iter()
        .map(|a| {
            p.iter()
                .map(|b| (a[0] - b[0]).hypot(a[1] - b[1]))
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max);
    // a layer of its own along the normals, `skin` thick, and round it lines of a smooth map
    // (the inverse Laplace equations of Winslow, J. Comput. Phys. 1, 1966, solved line by line
    // over `steps` rows), which cannot cross
    let skin = 0.05 * chord;
    let steps = 24;
    let foot: Vec<P2> = (0..n)
        .map(|i| {
            [0, 1]
                .map(|a| p[i][a] + skin * unit([raw[i][0] + soft[i][0], raw[i][1] + soft[i][1]])[a])
        })
        .collect();
    let mut x: Vec<Vec<P2>> = (0..=steps)
        .map(|k| {
            let t = geometric(steps, 0.25 / steps as f64)[k];
            (0..n)
                .map(|i| [0, 1].map(|a| foot[i][a] + (q[i][a] - foot[i][a]) * t))
                .collect()
        })
        .collect();
    for pass in 0..1200 {
        // plain averages first (they undo any folds of the straight lines), then the map
        let plain = pass < 200;
        for k in 1..steps {
            for i in 0..n {
                let (e, w) = ((i + 1) % n, (i + n - 1) % n);
                let d = |a: P2, b: P2| [0.5 * (a[0] - b[0]), 0.5 * (a[1] - b[1])];
                let (xi, eta) = (d(x[k][e], x[k][w]), d(x[k + 1][i], x[k - 1][i]));
                let (al, be, ga) = (
                    eta[0] * eta[0] + eta[1] * eta[1],
                    xi[0] * eta[0] + xi[1] * eta[1],
                    xi[0] * xi[0] + xi[1] * xi[1],
                );
                let (al, be, ga) = if plain { (1.0, 0.0, 1.0) } else { (al, be, ga) };
                let new: P2 = [0, 1].map(|c| {
                    let cross =
                        0.25 * (x[k + 1][e][c] - x[k + 1][w][c] - x[k - 1][e][c] + x[k - 1][w][c]);
                    (al * (x[k][e][c] + x[k][w][c]) + ga * (x[k + 1][i][c] + x[k - 1][i][c])
                        - 2.0 * be * cross)
                        / (2.0 * (al + ga))
                });
                x[k][i] = [0, 1].map(|c| x[k][i][c] + 0.8 * (new[c] - x[k][i][c]));
            }
        }
    }
    let mut rows = vec![Vec::with_capacity(n); levels + 1];
    for i in 0..n {
        let mut line = vec![p[i]];
        line.extend((0..=steps).map(|k| x[k][i]));
        let mut at = vec![0.0];
        for j in 1..line.len() {
            at.push(at[j - 1] + (line[j][0] - line[j - 1][0]).hypot(line[j][1] - line[j - 1][1]));
        }
        let len = at[line.len() - 1];
        for (k, t) in geometric(levels, first / len).into_iter().enumerate() {
            let s = t * len;
            // in the skin: leave along the true normal and end at the foot
            let point = if s < at[1] {
                let u = s / at[1];
                let g = smooth(u);
                [0, 1].map(|a| p[i][a] + s * raw[i][a] * (1.0 - g) + (foot[i][a] - p[i][a]) * u * g)
            } else {
                let j = at
                    .iter()
                    .position(|&v| v >= s - 1e-12)
                    .unwrap_or(line.len() - 1)
                    .max(1);
                let u = (s - at[j - 1]) / (at[j] - at[j - 1]);
                [0, 1].map(|a| line[j - 1][a] + (line[j][a] - line[j - 1][a]) * u)
            };
            rows[k].push(if k == levels { q[i] } else { point });
        }
    }
    rows
}

/// The radii of the rings over R: hub to tip, then on to five radii.
fn radii(b: &Blade, f: &Fineness) -> Vec<f64> {
    let tip_step = 0.0025;
    let mut radii: Vec<f64> = two_sided(f.span, 0.035, tip_step / (1.0 - b.hub))
        .iter()
        .map(|t| b.hub + (1.0 - b.hub) * t)
        .collect();
    radii.extend(
        geometric(f.beyond, tip_step / 4.0)
            .iter()
            .skip(1)
            .map(|t| 1.0 + 4.0 * t),
    );
    radii
}

/// The rows below the rectangle, 0 to 1.
fn fall(f: &Fineness) -> Vec<f64> {
    geometric(f.below, 0.03 / 7.65)
}

/// The sector: patches `blade`, `hub`, `side_a` and `side_b` (the periodic pair, b being a turned
/// by one blade pitch), `top` and `outer` (where air comes in) and `bottom`.
pub fn sector(b: &Blade, f: &Fineness) -> PolyMesh {
    let big = b.radius;
    let shape = outline(b, f);
    let (n, m) = (f.side, f.edge);
    let around = shape.len();
    let pitch = 2.0 * PI / b.blades as f64;
    let up = (n as f64 * 0.17).round() as usize;
    let flat = n - 2 * up;
    let radii = radii(b, f);
    let nr = radii.len();
    let rise = geometric(f.above, 0.06 / 4.65);
    let fall = fall(f);

    // per ring: the O-block (out + 1 rows of `around`), the inside of the section (n − 1 by m − 1),
    // the rows above and below (flat + 1 wide)
    let ring_o = (f.out + 1) * around;
    let ring_in = (n - 1) * (m - 1);
    let ring_up = f.above * (flat + 1);
    let ring_down = f.below * (flat + 1);
    let ring = ring_o + ring_in + ring_up + ring_down;
    let rings: Vec<Vec<[f64; 3]>> = radii
        .par_iter()
        .map(|&r| {
            let mut pts = Vec::with_capacity(ring);
            let rt = r.min(1.0);
            let (chord, beta) = (
                table(&b.stations, rt, 1),
                table(&b.stations, rt, 2).to_radians(),
            );
            // beyond the tip the section's place grows with the cells round it
            let c = chord + 0.25 * (r - rt);
            let place = |q: P2| -> P2 {
                let (x, y) = ((0.3 - q[0]) * c, q[1] * c);
                [
                    x * beta.cos() - y * beta.sin(),
                    x * beta.sin() + y * beta.cos(),
                ]
            };
            let p: Vec<P2> = shape.iter().map(|&q| place(q)).collect();
            let (w, h) = (0.5 * pitch * r, 0.35 * (1.0 + 1.6 * (r - 1.2)).max(1.0));
            let q = rectangle(f, w, h);
            let first = f.first / big * (1.0 + 60.0 * (r - rt)).min(60.0);
            let rows = wrap(&p, &q, f.out, first);
            let mut push = |s: P2| {
                let t = s[0] / r;
                pts.push([r * big * t.cos(), r * big * t.sin(), s[1] * big]);
            };
            for row in &rows {
                row.iter().for_each(|&s| push(s));
            }
            // inside: from the lower side (index m + j) to the upper (2m + 2n − j)
            for j in 1..n {
                let (lo, hi) = (p[m + j], p[(2 * m + 2 * n - j) % around]);
                for i in 1..m {
                    let t = i as f64 / m as f64;
                    push([lo[0] + (hi[0] - lo[0]) * t, lo[1] + (hi[1] - lo[1]) * t]);
                }
            }
            for k in 1..=f.above {
                for i in 0..=flat {
                    push([
                        -w + 2.0 * w * i as f64 / flat as f64,
                        h + (5.0 - h) * rise[k],
                    ]);
                }
            }
            for k in 1..=f.below {
                for i in 0..=flat {
                    push([
                        -w + 2.0 * w * i as f64 / flat as f64,
                        -h - (8.0 - h) * fall[k],
                    ]);
                }
            }
            pts
        })
        .collect();
    let pts: Vec<[f64; 3]> = rings.concat();

    // the cells: quads of a ring, joined to the next ring
    let o = |k: usize, i: usize| k * around + i % around;
    let inside = |j: usize, i: usize| -> usize {
        // j along the section from the trailing edge, i from the lower to the upper side
        if i == 0 {
            o(0, m + j)
        } else if i == m {
            o(0, 2 * m + 2 * n - j)
        } else if j == 0 {
            o(0, m - i)
        } else if j == n {
            o(0, m + n + i)
        } else {
            ring_o + (j - 1) * (m - 1) + i - 1
        }
    };
    let bottom0 = m + up;
    let top0 = 2 * m + n + up;
    let above = |k: usize, i: usize| {
        if k == 0 {
            o(f.out, top0 + flat - i)
        } else {
            ring_o + ring_in + (k - 1) * (flat + 1) + i
        }
    };
    let below = |k: usize, i: usize| {
        if k == 0 {
            o(f.out, bottom0 + i)
        } else {
            ring_o + ring_in + ring_up + (k - 1) * (flat + 1) + i
        }
    };
    let mut cells = Vec::new();
    for l in 0..nr - 1 {
        let mut cell = |q: [usize; 4]| {
            let (a, z) = (l * ring, (l + 1) * ring);
            cells.push(hex_faces(&[
                a + q[0],
                a + q[1],
                a + q[2],
                a + q[3],
                z + q[0],
                z + q[1],
                z + q[2],
                z + q[3],
            ]));
        };
        for k in 0..f.out {
            for i in 0..around {
                cell([o(k, i), o(k, i + 1), o(k + 1, i + 1), o(k + 1, i)]);
            }
        }
        for k in 0..f.above {
            for i in 0..flat {
                cell([
                    above(k, i),
                    above(k, i + 1),
                    above(k + 1, i + 1),
                    above(k + 1, i),
                ]);
            }
        }
        for k in 0..f.below {
            for i in 0..flat {
                cell([
                    below(k, i),
                    below(k, i + 1),
                    below(k + 1, i + 1),
                    below(k + 1, i),
                ]);
            }
        }
        if radii[l] >= 1.0 - 1e-9 {
            for j in 0..n {
                for i in 0..m {
                    cell([
                        inside(j, i),
                        inside(j + 1, i),
                        inside(j + 1, i + 1),
                        inside(j, i + 1),
                    ]);
                }
            }
        }
    }
    let specs = [
        PatchSpec::new("blade", PatchKind::Wall),
        PatchSpec::new("hub", PatchKind::Wall),
        PatchSpec::new("side_a", PatchKind::Patch),
        PatchSpec::new("side_b", PatchKind::Patch),
        PatchSpec::new("top", PatchKind::Patch),
        PatchSpec::new("outer", PatchKind::Patch),
        PatchSpec::new("bottom", PatchKind::Patch),
    ];
    let half = 0.5 * pitch;
    build(pts, &cells, &specs, |_, p| {
        let r = |q: &[f64; 3]| q[0].hypot(q[1]) / big;
        let all = |g: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(g);
        if all(&|q| (r(q) - b.hub).abs() < 1e-7) {
            1
        } else if all(&|q| (r(q) - 5.0).abs() < 1e-7) {
            5
        } else if all(&|q| (q[2] / big - 5.0).abs() < 1e-7) {
            4
        } else if all(&|q| (q[2] / big + 8.0).abs() < 1e-7) {
            6
        } else if all(&|q| (q[1].atan2(q[0]) + half).abs() < 1e-7) {
            2
        } else if all(&|q| (q[1].atan2(q[0]) - half).abs() < 1e-7) {
            3
        } else {
            0
        }
    })
    .expect("the sector's mesh")
}
