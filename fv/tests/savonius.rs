// SPDX-License-Identifier: AGPL-3.0-or-later
//! A Savonius wind turbine (validation case `fv-turbine-savonius`): two half-circle buckets that turn about an upright shaft between two round end plates.
//!
//! The rotor is one of those that B. F. Blackwell, R. E. Sheldahl and L. V. Feltz measured in a wind tunnel, "Wind Tunnel Performance Data for Two- and Three-Bucket
//! Savonius Rotors", SAND76-0131, Sandia Laboratories, 1977: buckets of 0.5 m that overlap by a fifth of that, 1 m high, in a wind of 7 m/s (Reynolds number 432 000 on
//! the rotor's width). What it gave stands in G. Ferrari, D. Federici, P. Schito, F. Inzoli and R. Mereu, "CFD study of Savonius wind turbine: 3D model validation and
//! parametric analysis", Renewable Energy 105 (2017), with their own calculations in two and three dimensions.
//!
//! The grid is made here: a cell for each of a set of dots, all that lies nearest to it, inside a circle that turns with the rotor, and rings from there to the wind. The
//! buckets and the plates have no thickness. In three dimensions half of the height is in the grid.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test savonius -- --ignored --nocapture`.

use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use nearest::{apart, nearest, P};
use serde_json::json;
use std::collections::HashMap;
use std::f64::consts::PI;

#[path = "common/nearest.rs"]
mod nearest;

/// The buckets' diameter, how far one reaches past the other at the shaft, the width of the rotor, its height, and the plates' radius (m).
const BUCKET: f64 = 0.5;
const OVERLAP: f64 = 0.1;
const WIDTH: f64 = 2.0 * BUCKET - OVERLAP;
const HEIGHT: f64 = 1.0;
const PLATE: f64 = 0.5;
/// The circle that turns with the rotor and the edge of the wind (m), and the depth of the grid in two dimensions.
const CIRCLE: f64 = 0.65;
const FAR: f64 = 16.0;
const DEPTH: f64 = 0.05;
/// How much thicker each layer on a bucket is than the one before it.
const GROWS: f64 = 1.25;
/// The wind (m/s) and the air's kinematic viscosity (m²/s), for a Reynolds number of 432 000 on the width.
const WIND: f64 = 7.0;
const VISCOSITY: f64 = WIND * WIDTH / 432_000.0;
/// The turbulence of the wind, and the length of the eddies that it brings with it (m), as in the calculations.
const TURBULENCE: f64 = 0.014;
const EDDIES: f64 = 0.37;

/// How fine the grid is (m): the first cell on a bucket and how many layers there are, the cells' length along a bucket at its edges and at most, the cells between the
/// buckets at most; and how many cells there are along the circle that turns, on its inside and on its outside.
struct Fine {
    first: f64,
    layers: usize,
    edge: f64,
    along: f64,
    free: f64,
    seam: usize,
    round: usize,
}

/// The grid in two dimensions: points, cells (corner after corner), how many of the points turn with the rotor, and for each point the one that stands for both where the
/// two sides of a bucket have one each at the same place.
struct Flat {
    points: Vec<P>,
    cells: Vec<Vec<usize>>,
    turns: usize,
    one: Vec<usize>,
}

/// Places between 0 and `length`, the first and last `end` from there, each step a fifth longer than its neighbour nearer the end until they are `most` long.
fn along(end: f64, most: f64, length: f64) -> Vec<f64> {
    let steps = |n: usize, most: f64| (0..n).map(|i| (end * 1.2f64.powi(i.min(n - 1 - i) as i32)).min(most)).collect::<Vec<_>>();
    let n = (2..).find(|&n| steps(n, most).iter().sum::<f64>() >= length).unwrap();
    let whole: f64 = steps(n, most).iter().sum();
    let mut at = vec![0.0];
    steps(n, most).iter().for_each(|h| at.push(at.last().unwrap() + h * length / whole));
    at[1..n].to_vec()
}

/// How far `p` is from the buckets.
fn off_the_buckets(p: P) -> f64 {
    let (r, e) = (0.5 * BUCKET, 0.5 * (BUCKET - OVERLAP));
    let one = |x: f64, y: f64| if y >= 0.0 { ((x - e).hypot(y) - r).abs() } else { (x - e - r).hypot(y).min((x - e + r).hypot(y)) };
    one(p[0], p[1]).min(one(-p[0], -p[1]))
}

/// A cell for each of a set of dots, all that lies nearest to it: then the line between two neighbours is square to the face they share. The dots stand in layers on both
/// sides of each bucket, in pairs that mirror each other so that the bucket is the face between them, and in rings round its edges; in a ring along the circle that turns;
/// and in between as evenly as they come to stand when each moves to the middle of its own cell, over and over (Lloyd).
fn flat(c: &Fine) -> Flat {
    let (r, e) = (0.5 * BUCKET, 0.5 * (BUCKET - OVERLAP));
    let thick: Vec<f64> = (0..c.layers).map(|k| c.first * GROWS.powi(k as i32)).collect();
    let mut off = vec![0.5 * thick[0]];
    thick.windows(2).for_each(|w| off.push(off.last().unwrap() + 0.5 * (w[0] + w[1])));
    let whole: f64 = thick.iter().sum();
    // the first bucket's dots: place, side (1 round, -1 hollow), and the one across the bucket for those that lie on it
    let (mut dots, mut side, mut across): (Vec<P>, Vec<i32>, Vec<usize>) = (vec![], vec![], vec![]);
    let mut pair = |a: P, b: P, wall: bool| {
        let n = dots.len();
        dots.extend([a, b]);
        side.extend([1, -1]);
        across.extend(if wall { [n + 1, n] } else { [usize::MAX; 2] });
    };
    for s in along(c.edge, c.along, PI * r) {
        let on = |d: f64| [e + (r + d) * (s / r).cos(), (r + d) * (s / r).sin()];
        off.iter().enumerate().for_each(|(k, &d)| pair(on(d), on(-d), k == 0));
    }
    const ROUND: usize = 3;
    for out in [1.0, -1.0] {
        for (k, &d) in off.iter().enumerate() {
            for j in 0..ROUND {
                let turn = (j as f64 + 0.5) / ROUND as f64 * 0.5 * PI;
                let at = |side: f64| [e + out * (r + side * d * turn.sin()), -d * turn.cos()];
                pair(at(1.0), at(-1.0), k == 0 && j == ROUND - 1);
            }
        }
    }
    let half = dots.len();
    for i in 0..half {
        dots.push(dots[i].map(|v| -v));
        side.push(side[i]);
        across.push(if across[i] == usize::MAX { usize::MAX } else { across[i] + half });
    }
    // two rings along the circle, and one past it that only bounds them
    let step = 2.0 * PI / c.seam as f64;
    let touches = CIRCLE * (0.5 * step).cos();
    let wide = 0.8 * step * CIRCLE;
    let ring = |radius: f64| {
        (0..c.seam).map(move |j| {
            let a = step * (j as f64 + 0.5);
            [radius * a.cos(), radius * a.sin()]
        })
    };
    dots.extend(ring(touches - 0.5 * wide));
    dots.extend(ring(touches - 1.5 * wide));
    // the rest: dots strewn as far apart as the cells are to be there, a pair at a time, one half round from the other
    let last = thick[c.layers - 1];
    let size = |p: P| {
        let by_wall = last * 1.3 + 0.25 * (off_the_buckets(p) - whole).max(0.0);
        let by_seam = step * CIRCLE + 0.25 * (touches - 2.0 * wide - p[0].hypot(p[1])).max(0.0);
        by_wall.min(by_seam).min(c.free)
    };
    let fixed = dots.len();
    let mut seed = 1u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut missed = 0;
    while missed < 20_000 {
        let p = [CIRCLE * (2.0 * random() - 1.0), CIRCLE * random()];
        let h = size(p);
        let free = p[0].hypot(p[1]) < touches - 2.0 * wide - 0.3 * h && off_the_buckets(p) > whole + 0.3 * h && 2.0 * p[0].hypot(p[1]) > 0.8 * h;
        if free && dots[fixed..].iter().all(|q| apart(*q, p) > 0.8 * h) {
            dots.extend([p, p.map(|v| -v)]);
            missed = 0;
        } else {
            missed += 1;
        }
    }
    let real = dots.len();
    dots.extend(ring(touches + 0.5 * wide));
    for _ in 0..60 {
        let moved: Vec<P> = (fixed..real)
            .step_by(2)
            .map(|i| {
                let cell = nearest(&dots, i, 5.0 * size(dots[i]).max(last));
                let (mut all, mut mean) = (0.0, [0.0; 2]);
                for a in 0..cell.len() {
                    let (p, q, o) = (cell[a].0, cell[(a + 1) % cell.len()].0, dots[i]);
                    let middle = [0, 1].map(|d| (p[d] + q[d] + o[d]) / 3.0);
                    let weight = ((p[0] - o[0]) * (q[1] - o[1]) - (p[1] - o[1]) * (q[0] - o[0])) / size(middle).powi(4);
                    all += weight;
                    (0..2).for_each(|d| mean[d] += weight * middle[d]);
                }
                let to = mean.map(|m| m / all);
                if off_the_buckets(to) > whole {
                    to
                } else {
                    dots[i]
                }
            })
            .collect();
        moved.iter().enumerate().for_each(|(n, p)| {
            dots[fixed + 2 * n] = *p;
            dots[fixed + 2 * n + 1] = p.map(|v| -v);
        });
    }
    // the corners, one for all the cells that meet there
    let reach = |i: usize| if i < 2 * half { 4.0 * c.along } else { 5.0 * c.free.max(step * CIRCLE) };
    let found: Vec<Vec<(P, usize)>> = (0..real).map(|i| nearest(&dots, i, reach(i))).collect();
    let mut corners: Vec<(P, f64)> = vec![];
    for (i, cell) in found.iter().enumerate() {
        let near = cell.iter().map(|(_, j)| apart(dots[i], dots[*j])).fold(f64::MAX, f64::min);
        corners.extend(cell.iter().map(|(p, _)| (*p, 0.08 * near)));
    }
    let mut order: Vec<usize> = (0..corners.len()).collect();
    order.sort_by(|a, b| corners[*a].0[0].total_cmp(&corners[*b].0[0]));
    let mut same: Vec<usize> = (0..corners.len()).collect();
    fn first(same: &mut [usize], mut i: usize) -> usize {
        while same[i] != i {
            same[i] = same[same[i]];
            i = same[i];
        }
        i
    }
    for (k, &a) in order.iter().enumerate() {
        for &b in order[k + 1..].iter().take_while(|&&b| corners[b].0[0] - corners[a].0[0] < corners[a].1) {
            if apart(corners[a].0, corners[b].0) < corners[a].1.min(corners[b].1) {
                let (x, y) = (first(&mut same, a), first(&mut same, b));
                same[x] = y;
            }
        }
    }
    let (mut points, mut ids): (Vec<P>, HashMap<usize, usize>) = (vec![], HashMap::new());
    let mut n = 0;
    let mut cells: Vec<Vec<usize>> = vec![];
    // how many faces of the round side of a bucket meet in a point: two but at its edges
    let mut on_wall: HashMap<usize, usize> = HashMap::new();
    for (i, cell) in found.iter().enumerate() {
        let own: Vec<usize> = (0..cell.len())
            .map(|k| {
                let f = first(&mut same, n + k);
                *ids.entry(f).or_insert_with(|| {
                    points.push(corners[f].0);
                    points.len() - 1
                })
            })
            .collect();
        n += cell.len();
        for (k, (_, j)) in cell.iter().enumerate() {
            let (a, b) = (own[k], own[(k + 1) % own.len()]);
            if *j == across.get(i).copied().unwrap_or(usize::MAX) && side[i] == 1 && a != b {
                [a, b].iter().for_each(|p| *on_wall.entry(*p).or_insert(0) += 1);
            }
            if *j >= real {
                for p in [a, b] {
                    let l = CIRCLE / points[p][0].hypot(points[p][1]);
                    points[p] = points[p].map(|v| v * l);
                }
            }
        }
        let mut own = own;
        own.dedup();
        if own.first() == own.last() {
            own.pop();
        }
        cells.push(own);
    }
    assert_eq!(on_wall.len(), across.iter().filter(|j| **j != usize::MAX).count() / 2 + 2, "a bucket with a gap in it");
    // the hollow side has points of its own along the bucket
    let mut one: Vec<usize> = (0..points.len()).collect();
    let mut hollow: HashMap<usize, usize> = HashMap::new();
    for i in (0..2 * half).filter(|&i| side[i] == -1) {
        for p in cells[i].iter_mut().filter(|p| on_wall.get(p) == Some(&2)) {
            *p = *hollow.entry(*p).or_insert_with(|| {
                points.push(points[*p]);
                one.push(*p);
                points.len() - 1
            });
        }
    }
    // rings of cells that are as long as they are wide, from the circle to the wind
    let turns = points.len();
    let rings = ((FAR / CIRCLE).ln() * c.round as f64 / (2.0 * PI)).round() as usize;
    for k in 0..=rings {
        let r = CIRCLE * (FAR / CIRCLE).powf(k as f64 / rings as f64);
        points.extend((0..c.round).map(|t| {
            let a = 2.0 * PI * t as f64 / c.round as f64;
            [r * a.cos(), r * a.sin()]
        }));
    }
    let ring = |k: usize, t: usize| turns + k * c.round + t % c.round;
    for k in 0..rings {
        cells.extend((0..c.round).map(|t| vec![ring(k, t), ring(k + 1, t), ring(k + 1, t + 1), ring(k, t + 1)]));
    }
    one.extend(turns..points.len());
    Flat { points, cells, turns, one }
}

/// The levels from the middle of the rotor's height to far above it: how many cells under the end plate and over it, the first of them at the plate and the top (m).
struct Tall {
    under: usize,
    over: usize,
    first: f64,
    top: f64,
}

/// `n` lengths that make up `whole`, the first `first` and each longer than the one before by the same factor.
fn growing(n: usize, first: f64, whole: f64) -> Vec<f64> {
    let (mut lo, mut hi) = (1.0f64, 4.0);
    for _ in 0..60 {
        let g = 0.5 * (lo + hi);
        if (0..n).map(|i| first * g.powi(i as i32)).sum::<f64>() < whole {
            lo = g
        } else {
            hi = g
        }
    }
    (0..n).map(|i| first * lo.powi(i as i32)).collect()
}

const SIDES: [(&str, PatchKind); 10] = [
    ("bucket 1", PatchKind::Wall),
    ("bucket 2", PatchKind::Wall),
    ("inside", PatchKind::Patch),
    ("outside", PatchKind::Patch),
    ("inlet", PatchKind::Patch),
    ("outlet", PatchKind::Patch),
    ("middle", PatchKind::Symmetry),
    ("sky", PatchKind::Symmetry),
    ("under the plate", PatchKind::Wall),
    ("over the plate", PatchKind::Wall),
];

/// The grid in two dimensions one cell deep, or drawn out along the shaft past the end plate. The plate and the buckets have no thickness: the cells on their two sides
/// have points of their own there, and above the plate the two sides of a bucket's place are joined.
fn mesh(f: &Flat, tall: Option<&Tall>) -> PolyMesh {
    let mut z = vec![0.0, DEPTH];
    let mut plate = usize::MAX;
    if let Some(t) = tall {
        z.truncate(1);
        growing(t.under, t.first, 0.5 * HEIGHT).iter().rev().for_each(|h| z.push(z.last().unwrap() + h));
        plate = t.under;
        z[plate] = 0.5 * HEIGHT;
        growing(t.over, t.first, t.top - 0.5 * HEIGHT).iter().for_each(|h| z.push(z.last().unwrap() + h));
    }
    // the plate is made of the cells whose centre it covers; a point inside it has only such cells round it
    let mut covered = vec![true; f.points.len()];
    for c in &f.cells {
        let centre = [0, 1].map(|d| c.iter().map(|&p| f.points[p][d]).sum::<f64>() / c.len() as f64);
        if centre[0].hypot(centre[1]) >= PLATE {
            c.iter().for_each(|&p| covered[p] = false);
        }
    }
    let (mut points, mut over, mut turns, mut ids) = (vec![], vec![], vec![], HashMap::new());
    let mut cells = vec![];
    for k in 0..z.len() - 1 {
        for c in &f.cells {
            let above = k >= plate;
            let mut corner = |level: usize, p: usize| {
                let p = if above { f.one[p] } else { p };
                let own = level == plate && covered[p] && above;
                *ids.entry((level, own, p)).or_insert_with(|| {
                    points.push([f.points[p][0], f.points[p][1], z[level]]);
                    over.push(own);
                    turns.push(p < f.turns);
                    points.len() - 1
                })
            };
            let low: Vec<usize> = c.iter().map(|&p| corner(k, p)).collect();
            let high: Vec<usize> = c.iter().map(|&p| corner(k + 1, p)).collect();
            let mut faces: Vec<Vec<usize>> = (0..c.len())
                .map(|a| {
                    let b = (a + 1) % c.len();
                    vec![low[a], low[b], high[b], high[a]]
                })
                .collect();
            faces.extend([low, high]);
            cells.push(faces);
        }
    }
    let top = z[z.len() - 1];
    let flat = |kind: PatchKind| if tall.is_none() && kind == PatchKind::Symmetry { PatchKind::Empty } else { kind };
    let sides: Vec<PatchSpec> = SIDES[..if tall.is_some() { 10 } else { 8 }].iter().map(|&(name, kind)| PatchSpec::new(name, flat(kind))).collect();
    build(points, &cells, &sides, |face, p| {
        let at = |level: f64| p.iter().all(|q| (q[2] - level).abs() < 1e-9);
        let radius = p.iter().map(|q| q[0].hypot(q[1])).sum::<f64>() / p.len() as f64;
        let side = |d: usize| p.iter().map(|q| q[d]).sum::<f64>();
        match () {
            _ if at(0.0) => 6,
            _ if at(top) => 7,
            _ if at(0.5 * HEIGHT) => 8 + face.iter().any(|&i| over[i]) as usize,
            _ if radius > 0.99 * FAR => 4 + (side(0) > 0.0) as usize,
            _ if p.iter().all(|q| (q[0].hypot(q[1]) - CIRCLE).abs() < 1e-6) => 3 - face.iter().all(|&i| turns[i]) as usize,
            _ => (side(1) < 0.0) as usize,
        }
    })
    .unwrap()
}

/// The rotor at `ratio` times the wind's speed at its tips, in time, its circle on a sliding mesh.
fn case(ratio: f64, tall: bool) -> Setup {
    let turns = |name: &str| json!({"name": name, "surfaces": [name], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor"}});
    let mut turbulence = InletTurbulence::auto(WIND, VISCOSITY);
    (turbulence.intensity.value, turbulence.intensity.locked) = (TURBULENCE, true);
    (turbulence.length_scale.value, turbulence.length_scale.locked) = (EDDIES, true);
    turbulence.refresh(WIND, VISCOSITY);
    let start = turbulence.viscosity_ratio.value;
    let mut boundaries = vec![
        turns("bucket 1"),
        turns("bucket 2"),
        json!({"name": "inlet", "surfaces": ["inlet"], "type": "inlet", "speed": WIND, "direction": [1.0, 0.0, 0.0], "turbulence": turbulence}),
        json!({"name": "outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}),
    ];
    if tall {
        boundaries.extend([turns("under the plate"), turns("over the plate"), json!({"name": "middle", "surfaces": ["middle", "sky"], "type": "symmetry"})]);
    }
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.0, "viscosity": VISCOSITY}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "transient", "gravity": null, "turbulence": "k_omega_sst",
            "initial": {"type": "uniform", "velocity": [WIND, 0.0, 0.0]}, "initial_turbulence": {"intensity": TURBULENCE, "viscosity_ratio": start}}],
        "regions": [{"name": "Wind", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": boundaries,
            "interfaces": [{"name": "Seam", "side_a": ["inside"], "side_b": ["outside"]}],
            "zones": [{"name": "Rotor", "model": {"type": "rotating", "rpm": rpm(ratio), "mode": "sliding_mesh"},
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": CIRCLE, "length": 10.0 * HEIGHT}}]}]
    }))
    .expect("the case");
    setup.resolve();
    setup
}

/// The turns a minute at which the rotor's tips go at `ratio` times the wind.
fn rpm(ratio: f64) -> f64 {
    ratio * WIND / (0.5 * WIDTH) * 30.0 / PI
}

/// The rotor's torque over ½ρU² times its area and radius, the mean over each turn, from an even wind on. `turns` = (how many turns, steps a turn, iterations a step), one
/// after the other.
fn torque(f: &Flat, tall: Option<&Tall>, ratio: f64, turns: &[(usize, usize, usize)]) -> Vec<f64> {
    let grid = mesh(f, tall);
    let height = tall.map_or(DEPTH, |_| 0.5 * HEIGHT);
    let of = |body: &str| ReportSpec { id: body.into(), quantity: ReportQuantity::Moment { body: Some(body.into()), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    let ask: Vec<ReportSpec> = SIDES[..2].iter().chain(tall.iter().flat_map(|_| &SIDES[8..])).map(|(name, _)| of(name)).collect();
    let over = 0.5 * WIND * WIND * WIDTH * height * 0.5 * WIDTH;
    println!("{} cells, tips at {ratio} times the wind, {:.0} turns a minute", grid.n_cells(), rpm(ratio));
    let mut s = FvSolver::new(&case(ratio, tall.is_some()), "Wind", grid).unwrap_or_else(|e| panic!("{}", e.message));
    let mut means = vec![];
    for &(turns, steps, inner) in turns {
        let dt = 60.0 / rpm(ratio) / steps as f64;
        for _ in 0..turns {
            let over_the_turn: Vec<f64> = (0..steps)
                .map(|_| {
                    step_coupled(&mut s, &mut [], dt, inner, 0.0).unwrap();
                    s.sample(&ask).iter().map(|r| r.value / over).sum()
                })
                .collect();
            let mean = over_the_turn.iter().sum::<f64>() / steps as f64;
            let [least, most] = [f64::min, f64::max].map(|pick| over_the_turn.iter().copied().reduce(pick).unwrap());
            means.push(mean);
            println!("  turn {} of {steps} steps: torque {mean:.4} ({least:.3} to {most:.3}), power {:.4}", means.len(), mean * ratio);
        }
    }
    means
}

/// How many per cent `value` is over `other`.
fn off(value: f64, other: f64) -> f64 {
    100.0 * (value / other - 1.0)
}

/// The mean of the last `n`.
fn last(n: usize, turns: &[f64]) -> f64 {
    turns[turns.len() - n..].iter().sum::<f64>() / n as f64
}

const COARSE: Fine = Fine { first: 5e-3, layers: 2, edge: 6e-3, along: 18e-3, free: 26e-3, seam: 108, round: 60 };
const FINE: Fine = Fine { first: 4e-3, layers: 3, edge: 4e-3, along: 12e-3, free: 16e-3, seam: 180, round: 90 };
/// Tip speed ratios, the torque that Ferrari and others calculated in two dimensions, and the power that Blackwell and others measured.
const SPEEDS: [(f64, f64, f64); 3] = [(0.576, 0.377, 0.202), (0.804, 0.313, 0.221), (1.002, 0.263, 0.207)];

/// Two dimensions on few cells with long steps: about the torque that Ferrari and others calculated.
#[test]
fn a_savonius_rotor_turns_with_about_the_calculated_torque() {
    let (ratio, published, _) = SPEEDS[1];
    let c = last(1, &torque(&flat(&COARSE), None, ratio, &[(5, 120, 3)]));
    println!("    Ferrari and others 2017, two dimensions: torque {published} ({:+.1} %)", off(c, published));
    assert!(off(c, published).abs() < 10.0, "torque {c}");
}

/// Two dimensions at three speeds, until the wake has filled the room: the torque of Ferrari and others' calculation.
#[test]
#[ignore = "takes two hours on one processor"]
fn the_torque_at_three_speeds_in_two_dimensions() {
    let grid = flat(&FINE);
    for (ratio, published, _) in SPEEDS {
        let c = last(4, &torque(&grid, None, ratio, &[(16, 360, 3)]));
        println!("    Ferrari and others 2017, two dimensions: torque {published} ({:+.1} %)", off(c, published));
        assert!(off(c, published).abs() < 5.0, "torque {c} at {ratio}");
    }
}

/// The whole rotor with its end plates, against what Blackwell and others measured.
fn measured(which: usize) {
    let tall = Tall { under: 9, over: 12, first: 6e-3, top: 3.0 };
    let (ratio, _, power) = SPEEDS[which];
    let c = last(1, &torque(&flat(&COARSE), Some(&tall), ratio, &[(6, 180, 3), (1, 360, 3)]));
    println!("    Blackwell and others 1977: power {power}, here {:.3} ({:+.1} %)", c * ratio, off(c * ratio, power));
    assert!(off(c * ratio, power).abs() < 12.0, "power {}", c * ratio);
}

#[test]
#[ignore = "takes hours on one processor"]
fn the_measured_power_at_0_58_times_the_wind() {
    measured(0);
}

#[test]
#[ignore = "takes hours on one processor"]
fn the_measured_power_at_0_80_times_the_wind() {
    measured(1);
}

#[test]
#[ignore = "takes hours on one processor"]
fn the_measured_power_at_the_speed_of_the_wind() {
    measured(2);
}
