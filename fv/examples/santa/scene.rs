// SPDX-License-Identifier: AGPL-3.0-or-later
//! Santa's sleigh and Rudolph as signed distance functions, made of simple shapes (no CAD
//! file). Shared by the `santa` example of this crate, which solves the flow around it
//! directly, and the `santa_case` example of the command layer, which makes a case of it.

// each example uses a part of it
#![allow(dead_code)]

use fluidcraft_mesh::geom::V3;
use fluidcraft_mesh::implicit::sdf;

pub const PARTS: [&str; 4] = ["Rudolph", "Nose", "Sleigh", "Santa"];
/// Centre and radius of Rudolph's nose, m.
pub const NOSE: (V3, f64) = ([1.20, 0.0, 1.595], 0.055);

/// Signed distance to each part (negative inside), in the order of [`PARTS`]. x points the way
/// the team flies, z up; Rudolph's nose is at x = 1.25 m, the back of the sleigh at x = −4.7 m.
pub fn parts(p: V3) -> [f64; 4] {
    use sdf::*;
    let su = smooth_union;
    let mirror = |q: V3| [q[0], q[1].abs(), q[2]];
    let q = mirror(p);
    // Rudolph: body, chest and rump, neck, head and muzzle, ears, antlers, legs in a flying
    // gallop, tail
    let mut r = ellipsoid(p, [0.0, 0.0, 1.10], [0.70, 0.27, 0.32]);
    r = su(r, ellipsoid(p, [0.40, 0.0, 1.08], [0.35, 0.25, 0.30]), 0.08);
    r = su(r, ellipsoid(p, [-0.45, 0.0, 1.15], [0.32, 0.25, 0.28]), 0.08);
    r = su(r, capsule2(p, [0.50, 0.0, 1.25], [0.80, 0.0, 1.62], 0.17, 0.11), 0.08);
    r = su(r, ellipsoid(p, [0.92, 0.0, 1.70], [0.18, 0.10, 0.11]), 0.05);
    r = su(r, capsule2(p, [0.98, 0.0, 1.68], [1.16, 0.0, 1.60], 0.085, 0.06), 0.04);
    r = su(r, ellipsoid(q, [0.84, 0.11, 1.83], [0.05, 0.05, 0.09]), 0.02);
    let antler = capsule2(q, [0.86, 0.07, 1.80], [0.80, 0.22, 2.05], 0.035, 0.03)
        .min(capsule2(q, [0.80, 0.22, 2.05], [0.62, 0.30, 2.25], 0.03, 0.025))
        .min(capsule2(q, [0.80, 0.22, 2.05], [0.95, 0.25, 2.18], 0.025, 0.02))
        .min(capsule2(q, [0.70, 0.27, 2.16], [0.78, 0.36, 2.33], 0.025, 0.02));
    r = su(r, antler, 0.02);
    let legs = capsule2(q, [0.42, 0.12, 0.95], [0.70, 0.12, 0.78], 0.07, 0.05)
        .min(capsule2(q, [0.70, 0.12, 0.78], [0.98, 0.12, 0.80], 0.045, 0.035))
        .min(sphere(q, [1.0, 0.12, 0.80], 0.045))
        .min(capsule2(q, [-0.50, 0.12, 1.00], [-0.80, 0.12, 0.80], 0.09, 0.05))
        .min(capsule2(q, [-0.80, 0.12, 0.80], [-1.10, 0.12, 0.78], 0.045, 0.035));
    r = su(r, legs, 0.05);
    r = su(r, ellipsoid(p, [-0.74, 0.0, 1.28], [0.08, 0.05, 0.06]), 0.03);
    let nose = sphere(p, NOSE.0, NOSE.1);
    // the sleigh: tub, curled front, backrest, runners curling up at the front, struts
    let mut s = round_box(p, [-3.7, 0.0, 0.95], [1.05, 0.55, 0.28], 0.10);
    s = su(s, round_box(p, [-2.62, 0.0, 1.15], [0.10, 0.55, 0.25], 0.08), 0.05);
    s = su(s, round_box(p, [-4.62, 0.0, 1.45], [0.10, 0.55, 0.55], 0.08), 0.05);
    let runners = capsule(q, [-4.8, 0.48, 0.45], [-2.6, 0.48, 0.45], 0.035)
        .min(capsule(q, [-2.6, 0.48, 0.45], [-2.35, 0.48, 0.75], 0.035))
        .min(capsule(q, [-2.35, 0.48, 0.75], [-2.5, 0.48, 0.95], 0.03))
        .min(capsule(q, [-3.2, 0.48, 0.45], [-3.2, 0.46, 0.72], 0.03))
        .min(capsule(q, [-4.3, 0.48, 0.45], [-4.3, 0.46, 0.72], 0.03));
    s = su(s, runners, 0.03);
    // the sack of presents behind Santa
    s = su(s, ellipsoid(p, [-4.35, 0.0, 1.55], [0.25, 0.42, 0.40]), 0.05);
    // Santa: body, head, beard, hat with its bobble, arms holding the reins
    let mut n = ellipsoid(p, [-4.0, 0.0, 1.55], [0.38, 0.40, 0.42]);
    n = su(n, sphere(p, [-3.93, 0.0, 2.12], 0.18), 0.06);
    n = su(n, ellipsoid(p, [-3.80, 0.0, 2.00], [0.10, 0.14, 0.16]), 0.04);
    n = su(n, capsule2(p, [-3.95, 0.0, 2.25], [-4.15, 0.0, 2.55], 0.17, 0.04), 0.03);
    n = su(n, sphere(p, [-4.18, 0.0, 2.58], 0.06), 0.02);
    n = su(n, capsule(q, [-3.85, 0.32, 1.65], [-3.50, 0.25, 1.45], 0.08), 0.05);
    [r, nose, s, n]
}

/// The whole scene: Rudolph with his nose, and the sleigh with Santa, as two solids.
pub fn scene(p: V3) -> f64 {
    let [r, nose, s, n] = parts(p);
    sdf::smooth_union(r, nose, 0.02).min(sdf::smooth_union(s, n, 0.03))
}

/// Rudolph with his nose, as one solid.
pub fn rudolph(p: V3) -> f64 {
    let [r, nose, _, _] = parts(p);
    sdf::smooth_union(r, nose, 0.02)
}

/// The sleigh with Santa and his sack, as one solid.
pub fn sleigh(p: V3) -> f64 {
    let [_, _, s, n] = parts(p);
    sdf::smooth_union(s, n, 0.03)
}
