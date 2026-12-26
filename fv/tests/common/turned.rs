// SPDX-License-Identifier: AGPL-3.0-or-later
//! Meshes about the z axis for the rotating parts' tests: points with given first and last steps, and an (r, z) grid
//! turned through an angle.

use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::collections::HashMap;

/// `n + 1` numbers from 0 to 1 with a first step `a` and a last step `b` (Vinokur's stretching, NASA CR-3133, with
/// sinh and its mean; even steps where `n` of them are enough).
pub fn two_sided(n: usize, a: f64, b: f64) -> Vec<f64> {
    let nf = n as f64;
    let (s, r) = (1.0 / (nf * (a * b).sqrt()), (b / a).sqrt());
    if s <= 1.0001 {
        return (0..=n).map(|i| i as f64 / nf).collect();
    }
    let (mut lo, mut hi) = (1e-6_f64, 60.0_f64);
    for _ in 0..200 {
        let d = 0.5 * (lo + hi);
        if d.sinh() / d < s {
            lo = d;
        } else {
            hi = d;
        }
    }
    let d = 0.5 * (lo + hi);
    let point = |i: usize| {
        let u = 0.5 * (1.0 + (d * (i as f64 / nf - 0.5)).tanh() / (0.5 * d).tanh());
        u / (r + (1.0 - r) * u)
    };
    (0..=n).map(point).collect()
}

/// Points from `x0` to `x1` in `n` steps, the first of them `a` long and the last `b`.
pub fn stretch(x0: f64, x1: f64, n: usize, a: f64, b: f64) -> Vec<f64> {
    let l = (x1 - x0).abs();
    two_sided(n, a / l, b / l).into_iter().map(|t| x0 + (x1 - x0) * t).collect()
}

/// Points from `start` on through the pieces `(end, steps, first step, last step)`.
pub fn pieces(start: f64, pieces: &[(f64, usize, f64, f64)]) -> Vec<f64> {
    let mut v = vec![start];
    for &(end, n, a, b) in pieces {
        let from = v[v.len() - 1];
        v.extend(stretch(from, end, n, a, b).into_iter().skip(1));
    }
    v
}

/// The grid of the radii `r` and heights `z` turned about the z axis through `angle` (radians) in `nt` cells, without the
/// cells where `solid(i, k)`. `patch(radius, height, along_r)` gives a boundary face's patch in `names` from the middle of the
/// face and whether it looks along the radius. The two sides are the patches `side_a` and `side_b`.
pub fn wedge(r: &[f64], z: &[f64], nt: usize, angle: f64, solid: impl Fn(usize, usize) -> bool, names: &[(&str, PatchKind)], patch: impl Fn(f64, f64, bool) -> usize) -> PolyMesh {
    let mut id = HashMap::new();
    let mut points: Vec<[f64; 3]> = vec![];
    let mut at = |i: usize, j: usize, k: usize| -> usize {
        *id.entry((i, j, k)).or_insert_with(|| {
            let t = angle * j as f64 / nt as f64;
            points.push([r[i] * t.cos(), r[i] * t.sin(), z[k]]);
            points.len() - 1
        })
    };
    let mut cells = vec![];
    for k in 0..z.len() - 1 {
        for j in 0..nt {
            for i in (0..r.len() - 1).filter(|&i| !solid(i, k)) {
                let mut p = |a: usize, b: usize, c: usize| at(i + a, j + b, k + c);
                cells.push(hex_faces(&[p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0), p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)]));
            }
        }
    }
    let mut specs: Vec<PatchSpec> = names.iter().map(|(name, kind)| PatchSpec::new(*name, *kind)).collect();
    specs.push(PatchSpec::new("side_a", PatchKind::Patch));
    specs.push(PatchSpec::new("side_b", PatchKind::Patch));
    let turned = |p: &[f64; 3]| p[1].atan2(p[0]);
    build(points, &cells, &specs, |_, p| {
        if p.iter().all(|q| turned(q).abs() < 1e-9) {
            names.len()
        } else if p.iter().all(|q| (turned(q) - angle).abs() < 1e-9) {
            names.len() + 1
        } else {
            let mean = |f: &dyn Fn(&[f64; 3]) -> f64| p.iter().map(f).sum::<f64>() / p.len() as f64;
            let height = mean(&|q| q[2]);
            let flat = p.iter().all(|q| (q[2] - height).abs() < 1e-12 * (1.0 + height.abs()));
            patch(mean(&|q| q[0].hypot(q[1])), height, !flat)
        }
    })
    .expect("a turned grid is a valid mesh")
}
