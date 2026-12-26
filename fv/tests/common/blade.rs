// SPDX-License-Identifier: AGPL-3.0-or-later
//! The body-fitted grid of one blade's sector, for the tests of rotors: a propeller or a turbine in the open, a fan in its duct.
//!
//! The rotor turns right-handed about +z and pulls towards +z, so the stream comes from above. A blade is a stack of sections. On the
//! cylinder of its radius each one is wrapped in an O-shaped block that ends on a rectangle one blade pitch wide; rows of plain cells
//! go on above and below it, and the rings are joined along the radius. Beyond the tip the section's place is filled with cells. Every
//! cell is a hexahedron (at the axis a wedge), and the two sides of the sector match face by face.

use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use std::f64::consts::PI;

pub type P2 = [f64; 2];

/// A blade; its tip is at the last station.
pub struct Blade<'a> {
    /// How many of them the rotor has.
    pub count: usize,
    /// Rows of radius (m), chord (m), pitch angle (degrees from the plane of rotation), thickness and camber (over the chord).
    pub stations: Vec<[f64; 5]>,
    /// The section over its chord: the point at `x` from the nose on the suction side (`true`) or the pressure side, for a thickness
    /// and a camber.
    pub section: &'a (dyn Fn(f64, bool, f64, f64) -> P2 + Sync),
    /// The place on the chord, from the nose, that lies on the blade's radial line, and that line's angle in the sector (radians; 0 is
    /// its middle).
    pub hung: f64,
    pub at: f64,
}

/// How fine the block round the blade is.
#[derive(Clone, Copy)]
pub struct Fineness {
    /// Cells along each side of the section, and across its trailing edge and round its nose.
    pub side: usize,
    pub edge: usize,
    /// Cells from the blade out to the rectangle, and the first of them (m).
    pub out: usize,
    pub first: f64,
    /// Cells that the nose's end of the grid lines is moved up on the rectangle, and the trailing edge's down (steep blades).
    pub shift: usize,
}

/// One cylinder of grid points: its radius, and the heights of the rows above and below the block, from its edge outwards.
pub struct Ring {
    pub r: f64,
    pub above: Vec<f64>,
    pub below: Vec<f64>,
}

/// Where a boundary face lies: on the blade, on a ring of radius `r` at the height `z`, or across the rings at the height `z`.
pub enum Face {
    Blade,
    Ring { r: f64, z: f64 },
    Level { r: f64, z: f64 },
}

/// `n + 1` numbers from 0 to 1 whose first step is `first`, each step longer than the last by the same ratio (even steps where `n`
/// of them are enough).
pub fn geometric(n: usize, first: f64) -> Vec<f64> {
    if first * n as f64 >= 1.0 {
        return (0..=n).map(|i| i as f64 / n as f64).collect();
    }
    let sum = |q: f64, i: usize| first * (q.powi(i as i32) - 1.0) / (q - 1.0);
    let (mut a, mut b) = (1.0 + 1e-9, 10.0);
    for _ in 0..200 {
        let q = 0.5 * (a + b);
        if sum(q, n) < 1.0 {
            a = q;
        } else {
            b = q;
        }
    }
    (0..=n).map(|i| if i == n { 1.0 } else { sum(a, i) }).collect()
}

/// Column `col` of the rows `t` at `x`, with straight lines between them.
pub fn table<const N: usize>(t: &[[f64; N]], x: f64, col: usize) -> f64 {
    let i = t.iter().position(|r| r[0] >= x).unwrap_or(t.len() - 1).max(1);
    let (a, b) = (t[i - 1], t[i]);
    a[col] + (b[col] - a[col]) * (x - a[0]) / (b[0] - a[0])
}

/// The rows of numbers in a CSV file, without its comments and heading.
pub fn numbers<const N: usize>(csv: &str) -> Vec<[f64; N]> {
    let row = |l: &str| l.split(',').map(|x| x.trim().parse().expect("a number")).collect::<Vec<f64>>().try_into().expect("a value for every column");
    csv.lines().filter(|l| l.starts_with(|c: char| c.is_ascii_digit() || c == '-')).map(row).collect()
}

/// A smooth curve through points (a natural cubic spline), of x or, round a nose where y goes as √x, of √x.
pub struct Curve {
    round: bool,
    s: Vec<f64>,
    y: Vec<f64>,
    m: Vec<f64>,
}

impl Curve {
    pub fn new(p: &[P2], round: bool) -> Curve {
        let s: Vec<f64> = p.iter().map(|q| if round { q[0].max(0.0).sqrt() } else { q[0] }).collect();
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
        Curve { round, s, y, m }
    }

    pub fn at(&self, x: f64) -> f64 {
        let s = if self.round { x.max(0.0).sqrt() } else { x };
        let i = self.s.iter().position(|&v| v >= s).unwrap_or(self.s.len() - 1).max(1);
        let h = self.s[i] - self.s[i - 1];
        let (a, b) = ((self.s[i] - s) / h, (s - self.s[i - 1]) / h);
        a * self.y[i - 1] + b * self.y[i] + ((a * a * a - a) * self.m[i - 1] + (b * b * b - b) * self.m[i]) * h * h / 6.0
    }
}

/// The point at `x` of a section with the half thickness `t` laid off across a mean line `c` of the slope `slope`.
pub fn laid_off(x: f64, upper: bool, t: f64, c: f64, slope: f64) -> P2 {
    let (sin, cos) = (slope / slope.hypot(1.0), 1.0 / slope.hypot(1.0));
    let t = if upper { t } else { -t };
    [x - t * sin, c + t * cos]
}

/// The outline of the section of unit chord: down the trailing edge (`edge` cells), along the pressure side to the nose (`side`),
/// round the nose (`edge`) and back along the suction side.
fn outline(b: &Blade, f: &Fineness, thick: f64, camber: f64) -> Vec<P2> {
    let y = |x: f64, upper: bool| (b.section)(x, upper, thick, camber);
    // the nose block reaches back to this x/c on both sides
    let nose: f64 = 0.004;
    let sides = super::turned::two_sided(f.side, 0.004, 0.006);
    let across = super::turned::two_sided(f.edge, 0.7 / f.edge as f64, 0.7 / f.edge as f64);
    let (a, c) = (y(1.0, true), y(1.0, false));
    let mut p: Vec<P2> = across[..f.edge].iter().map(|t| [a[0] + (c[0] - a[0]) * t, a[1] + (c[1] - a[1]) * t]).collect();
    p.extend(sides[..f.side].iter().map(|t| y(1.0 + (nose - 1.0) * t, false)));
    p.extend((0..f.edge).map(|i| {
        // evenly in √x
        let s = nose.sqrt() * (1.0 - 2.0 * i as f64 / f.edge as f64);
        y(s * s, s < 0.0)
    }));
    p.extend(sides.iter().rev().take(f.side).map(|t| y(1.0 + (nose - 1.0) * t, true)));
    p
}

impl Fineness {
    /// Cells on the rectangle's sides above and below the ends of the lines from the trailing edge and the nose, without a shift.
    pub fn upright(&self) -> usize {
        (self.side as f64 * 0.17).round() as usize
    }
}

/// The points of the rectangle that the outline's points go to: `w` half its width, `lo` and `hi` its lower and upper edge.
fn rectangle(f: &Fineness, w: f64, lo: f64, hi: f64) -> Vec<P2> {
    let (m, up) = (f.edge, f.upright());
    let (flat, side) = (f.side - 2 * up, 2 * up + m);
    let z = |j: usize| lo + (hi - lo) * j as f64 / side as f64;
    let x = |i: usize| -w + 2.0 * w * i as f64 / flat as f64;
    // the trailing edge's upper corner, cells from the bottom (a shift of more than `up` takes its lower one round the corner)
    let te = up + m - f.shift;
    let mut q: Vec<P2> = (1..=te).rev().map(|j| [-w, z(j)]).collect();
    q.extend((0..flat).map(|i| [x(i), lo]));
    q.extend((0..side).map(|j| [w, z(j)]));
    q.extend((0..flat).map(|i| [-x(i), hi]));
    q.extend((te + 1..=side).rev().map(|j| [-w, z(j)]));
    q
}

fn unit(v: P2) -> P2 {
    let n = v[0].hypot(v[1]);
    [v[0] / n, v[1] / n]
}

/// The O-block between the outline `p` and the rectangle `q`, `levels` cells from one to the other and the first of them `first`
/// high. Lines leave the blade along its normals, for `skin` chords; further out they are those of a smooth map (the inverse
/// Laplace equations of A. M. Winslow, J. Comput. Phys. 1, 1966), which do not cross.
pub fn wrap(p: &[P2], q: &[P2], levels: usize, first: f64, skin: f64) -> Vec<Vec<P2>> {
    let n = p.len();
    let mean = |a: P2, b: P2, w: f64| [0, 1].map(|c| a[c] + (b[c] - a[c]) * w);
    // the outline runs anticlockwise, the blade to its left
    let normal: Vec<P2> = (0..n)
        .map(|i| {
            let (a, b, c) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n]);
            let (u, v) = (unit([b[0] - a[0], b[1] - a[1]]), unit([c[0] - b[0], c[1] - b[1]]));
            unit([u[1] + v[1], -(u[0] + v[0])])
        })
        .collect();
    // normals further out follow their neighbours more: fans at the corners open up
    let mut soft = normal.clone();
    for _ in 0..30 {
        let s = soft.clone();
        for i in 0..n {
            let (a, b) = (s[(i + n - 1) % n], s[(i + 1) % n]);
            soft[i] = unit([a[0] + b[0] + 2.0 * s[i][0], a[1] + b[1] + 2.0 * s[i][1]]);
        }
    }
    let chord = p.iter().flat_map(|a| p.iter().map(move |b| (a[0] - b[0]).hypot(a[1] - b[1]))).fold(0.0, f64::max);
    let skin = skin * chord;
    let foot: Vec<P2> = (0..n)
        .map(|i| {
            let d = unit([normal[i][0] + soft[i][0], normal[i][1] + soft[i][1]]);
            [p[i][0] + skin * d[0], p[i][1] + skin * d[1]]
        })
        .collect();
    let steps = 24;
    let start = geometric(steps, 0.25 / steps as f64);
    let mut x: Vec<Vec<P2>> = start.iter().map(|&t| (0..n).map(|i| mean(foot[i], q[i], t)).collect()).collect();
    for pass in 0..1200 {
        // plain averages first (they undo any folds of the straight lines), then the map
        let plain = pass < 200;
        for k in 1..steps {
            for i in 0..n {
                let (e, w) = ((i + 1) % n, (i + n - 1) % n);
                let half = |a: P2, b: P2| [0.5 * (a[0] - b[0]), 0.5 * (a[1] - b[1])];
                let dot = |a: P2, b: P2| a[0] * b[0] + a[1] * b[1];
                let (xi, eta) = (half(x[k][e], x[k][w]), half(x[k + 1][i], x[k - 1][i]));
                let (al, be, ga) = if plain { (1.0, 0.0, 1.0) } else { (dot(eta, eta), dot(xi, eta), dot(xi, xi)) };
                x[k][i] = [0, 1].map(|c| {
                    let cross = 0.25 * (x[k + 1][e][c] - x[k + 1][w][c] - x[k - 1][e][c] + x[k - 1][w][c]);
                    let new = (al * (x[k][e][c] + x[k][w][c]) + ga * (x[k + 1][i][c] + x[k - 1][i][c]) - 2.0 * be * cross) / (2.0 * (al + ga));
                    x[k][i][c] + 0.8 * (new - x[k][i][c])
                });
            }
        }
    }
    let mut rows = vec![Vec::with_capacity(n); levels + 1];
    for i in 0..n {
        let line: Vec<P2> = std::iter::once(p[i]).chain(x.iter().map(|row| row[i])).collect();
        let mut at = vec![0.0];
        for w in line.windows(2) {
            at.push(at[at.len() - 1] + (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]));
        }
        let length = at[at.len() - 1];
        for (k, t) in geometric(levels, first / length).into_iter().enumerate() {
            let s = t * length;
            rows[k].push(if k == levels {
                q[i]
            } else if s < at[1] {
                // in the skin: off along the true normal, and bent over to end at the foot
                let u = s / at[1];
                let g = u * u * (3.0 - 2.0 * u);
                [0, 1].map(|a| p[i][a] + s * normal[i][a] * (1.0 - g) + (foot[i][a] - p[i][a]) * u * g)
            } else {
                let j = at.iter().position(|&v| v >= s - 1e-12).unwrap_or(line.len() - 1).max(1);
                mean(line[j - 1], line[j], (s - at[j - 1]) / (at[j] - at[j - 1]))
            });
        }
    }
    rows
}

/// The sector on `rings`, without the cells where `solid(radius, height)`; `contour(radius, height)` moves a ring's points to follow a
/// hub or a duct. `patch` gives a boundary face's patch in `names`; the two sides are the patches `side_a` and `side_b` after those.
pub fn sector(
    b: &Blade,
    f: &Fineness,
    rings: &[Ring],
    solid: impl Fn(f64, f64) -> bool,
    contour: impl Fn(f64, f64) -> f64 + Sync,
    names: &[(&str, PatchKind)],
    patch: impl Fn(Face) -> usize,
) -> PolyMesh {
    let (n, m, up) = (f.side, f.edge, f.upright());
    let (around, flat) = (2 * (n + m), n - 2 * up);
    let (above, below) = (rings[0].above.len() - 1, rings[0].below.len() - 1);
    assert!(rings.iter().all(|r| r.above.len() == above + 1 && r.below.len() == below + 1), "as many rows on every ring");
    let tip = b.stations[b.stations.len() - 1][0];
    let root = b.stations[0][0];
    let half = PI / b.count as f64;

    // the points of a ring: the O-block (out + 1 rows of `around`), the inside of the section (n − 1 by m − 1), and the rows above and
    // below (flat + 1 wide)
    let o_block = (f.out + 1) * around;
    let filled = o_block + (n - 1) * (m - 1);
    let ring = filled + (above + below) * (flat + 1);
    let o = |k: usize, i: usize| k * around + i % around;
    // where the block's lower edge starts among its outermost points, and the upper one, which runs back
    let (bottom, top) = (o(f.out, m + up - f.shift), o(f.out, 2 * m + n + up - f.shift));
    let contour = &contour;
    let points: Vec<[f64; 3]> = rings
        .par_iter()
        .flat_map_iter(|at| {
            let (r, rt) = (at.r, at.r.min(tip));
            let turn = |i: usize| half * (2.0 * i as f64 / flat as f64 - 1.0);
            // angle and height of every point; of the block a ring inside the hub has the edges alone
            let mut flat_points: Vec<P2> = Vec::with_capacity(ring);
            if r < root - 1e-9 * tip {
                flat_points.resize(filled, [0.0, 0.0]);
                for i in 0..=flat {
                    flat_points[bottom + i] = [turn(i), at.below[0]];
                    flat_points[top + flat - i] = [turn(i), at.above[0]];
                }
            } else {
                // beyond the tip the section's place grows with the cells round it
                let beyond = (r - rt) / tip;
                let c = table(&b.stations, rt, 1) + 0.25 * (r - rt);
                let (sin, cos) = table(&b.stations, rt, 2).to_radians().sin_cos();
                let p: Vec<P2> = outline(b, f, table(&b.stations, rt, 3), table(&b.stations, rt, 4))
                    .iter()
                    .map(|q| {
                        let (x, y) = ((b.hung - q[0]) * c, q[1] * c);
                        [x * cos - y * sin + b.at * r, x * sin + y * cos]
                    })
                    .collect();
                let q = rectangle(f, half * r, at.below[0], at.above[0]);
                flat_points.extend(wrap(&p, &q, f.out, f.first * (1.0 + 60.0 * beyond).min(60.0), 0.05).concat());
                for j in 1..n {
                    // from the pressure side to the suction side
                    let (lo, hi) = (p[m + j], p[(2 * m + 2 * n - j) % around]);
                    flat_points.extend((1..m).map(|i| [0, 1].map(|a| lo[a] + (hi[a] - lo[a]) * i as f64 / m as f64)));
                }
                flat_points.iter_mut().for_each(|s| s[0] /= r);
            }
            for z in at.above[1..].iter().chain(&at.below[1..]) {
                flat_points.extend((0..=flat).map(|i| [turn(i), *z]));
            }
            flat_points.into_iter().map(move |[t, z]| {
                let r = contour(r, z);
                [r * t.cos(), r * t.sin(), z]
            })
        })
        .collect();

    // j along the section from the trailing edge, i from the pressure to the suction side
    let inside = |j: usize, i: usize| match (i, j) {
        (0, _) => o(0, m + j),
        (i, _) if i == m => o(0, 2 * m + 2 * n - j),
        (i, 0) => o(0, m - i),
        (i, j) if j == n => o(0, m + n + i),
        _ => o_block + (j - 1) * (m - 1) + i - 1,
    };
    let row = |k: usize, i: usize, over: bool| match (k, over) {
        (0, true) => top + flat - i,
        (0, false) => bottom + i,
        (k, true) => filled + (k - 1) * (flat + 1) + i,
        (k, false) => filled + (above + k - 1) * (flat + 1) + i,
    };
    // on the axis the points of a row are one
    let point = |l: usize, i: usize| {
        l * ring
            + match i {
                i if rings[l].r > 0.0 => i,
                i if i >= filled => i - (i - filled) % (flat + 1),
                i if i >= top => top,
                _ => bottom,
            }
    };
    let mut cells: Vec<Vec<Vec<usize>>> = vec![];
    for l in 0..rings.len() - 1 {
        let mut cell = |q: [usize; 4]| {
            let p: Vec<usize> = [l, l + 1].iter().flat_map(|&l| q.map(|i| point(l, i))).collect();
            let mut faces = hex_faces(&p.try_into().expect("eight points"));
            faces.iter_mut().for_each(|f| {
                f.dedup();
                if f.len() > 1 && f[0] == f[f.len() - 1] {
                    f.pop();
                }
            });
            faces.retain(|f| f.len() > 2);
            cells.push(faces);
        };
        let (a, b) = (&rings[l], &rings[l + 1]);
        let r = 0.5 * (a.r + b.r);
        if !solid(r, 0.5 * (a.below[0] + a.above[0])) {
            for k in 0..f.out {
                (0..around).for_each(|i| cell([o(k, i), o(k, i + 1), o(k + 1, i + 1), o(k + 1, i)]));
            }
            if r > tip {
                for j in 0..n {
                    (0..m).for_each(|i| cell([inside(j, i), inside(j + 1, i), inside(j + 1, i + 1), inside(j, i + 1)]));
                }
            }
        }
        for (rows, over, z) in [(above, true, &a.above), (below, false, &a.below)] {
            for k in (0..rows).filter(|&k| !solid(r, 0.5 * (z[k] + z[k + 1]))) {
                (0..flat).for_each(|i| cell([row(k, i, over), row(k, i + 1, over), row(k + 1, i + 1, over), row(k + 1, i, over)]));
            }
        }
    }
    // only the points in use
    let mut place = vec![usize::MAX; points.len()];
    let mut used = vec![];
    for i in cells.iter_mut().flatten().flatten() {
        if place[*i] == usize::MAX {
            place[*i] = used.len();
            used.push(*i);
        }
        *i = place[*i];
    }
    let mut specs: Vec<PatchSpec> = names.iter().map(|(name, kind)| PatchSpec::new(*name, *kind)).collect();
    specs.push(PatchSpec::new("side_a", PatchKind::Patch));
    specs.push(PatchSpec::new("side_b", PatchKind::Patch));
    build(used.iter().map(|&i| points[i]).collect(), &cells, &specs, |ids, p| {
        let on = |side: f64| p.iter().all(|q| q[0].hypot(q[1]) < 1e-12 || (q[1].atan2(q[0]) - side).abs() < 1e-9);
        let z = p.iter().map(|q| q[2]).sum::<f64>() / p.len() as f64;
        let (l, i): (Vec<usize>, Vec<usize>) = ids.iter().map(|&i| (used[i] / ring, used[i] % ring)).unzip();
        if on(-half) {
            names.len()
        } else if on(half) {
            names.len() + 1
        } else if rings[l[0]].r < tip + 1e-9 && i.iter().all(|&i| i < around || (o_block..filled).contains(&i)) {
            patch(Face::Blade)
        } else if l.iter().all(|&k| k == l[0]) {
            patch(Face::Ring { r: rings[l[0]].r, z })
        } else {
            patch(Face::Level { r: l.iter().map(|&l| rings[l].r).sum::<f64>() / l.len() as f64, z })
        }
    })
    .expect("a blade's sector is a valid mesh")
}
