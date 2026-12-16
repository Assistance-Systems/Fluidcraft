// SPDX-License-Identifier: AGPL-3.0-or-later
//! A more detailed Santa, sleigh and Rudolph for show: the shapes of [`super::scene`] that the
//! flow was solved around, painted in their colours, with what the solver did without: eyes,
//! hooves, a harness with golden bells, the reins, gold trim and runners on the sleigh, Santa's
//! belt, beard, moustache and fur trim, mittens, and presents in the sack. Each piece has a
//! material; [`materials`] gives their colours (and the glow of Rudolph's nose). Each piece is
//! its own closed solid, triangulated at a spacing fit for its size, so small things (eyes,
//! bells, reins) are fine and large ones (the sleigh's sides) take few triangles; paint (the
//! belt, the harness, the trim) is a thin shell just over the surface it lies on.
//!
//! Made of simple shapes, as the solver's geometry is, by FluidCraft's authors: no model from
//! elsewhere, so no licence but the project's own. The same frame as [`super::scene`] (x the
//! way the team flies, z up), so it lies exactly over the solver's geometry.

// each example uses a part of it
#![allow(dead_code)]

use super::scene;
use fluidcraft_mesh::geom::V3;
use fluidcraft_mesh::implicit::sdf;

/// A material: name, colour (red, green, blue, 0..1), glow, roughness, metalness.
pub struct Paint {
    pub name: &'static str,
    pub color: [f32; 3],
    pub glow: [f32; 3],
    pub roughness: f32,
    pub metallic: f32,
}

const fn paint(name: &'static str, color: [f32; 3], roughness: f32) -> Paint {
    Paint { name, color, glow: [0.0; 3], roughness, metallic: 0.0 }
}

/// The materials, in the order [`pieces`] gives distances for them.
pub fn materials() -> Vec<Paint> {
    vec![
        paint("Fur", [0.36, 0.21, 0.11], 0.85),
        paint("Muzzle", [0.70, 0.53, 0.37], 0.85),
        paint("White fur", [0.96, 0.96, 0.94], 0.95),
        paint("Antler", [0.82, 0.73, 0.55], 0.6),
        paint("Hoof", [0.08, 0.07, 0.06], 0.4),
        paint("Eye", [0.02, 0.02, 0.025], 0.05),
        Paint { name: "Nose", color: [1.0, 0.06, 0.04], glow: [6.0, 0.35, 0.2], roughness: 0.2, metallic: 0.0 },
        paint("Harness", [0.55, 0.04, 0.05], 0.4),
        Paint { name: "Gold", color: [1.0, 0.76, 0.33], glow: [0.0; 3], roughness: 0.22, metallic: 1.0 },
        paint("Rein", [0.24, 0.13, 0.06], 0.6),
        paint("Sleigh paint", [0.62, 0.02, 0.03], 0.18),
        paint("Suit", [0.78, 0.05, 0.05], 0.85),
        paint("Skin", [0.96, 0.74, 0.62], 0.6),
        paint("Belt", [0.03, 0.03, 0.03], 0.3),
        paint("Mitten", [0.05, 0.05, 0.05], 0.7),
        paint("Sack", [0.55, 0.40, 0.24], 0.95),
        paint("Present green", [0.08, 0.45, 0.18], 0.4),
        paint("Present blue", [0.12, 0.28, 0.72], 0.4),
        paint("Present red", [0.70, 0.05, 0.07], 0.4),
        paint("Ear inner", [0.85, 0.55, 0.50], 0.7),
        paint("Glass", [0.9, 0.95, 1.0], 0.05),
        Paint { name: "Lantern", color: [1.0, 0.7, 0.3], glow: [9.0, 5.0, 1.6], roughness: 0.3, metallic: 0.0 },
    ]
}

type Sdf = Box<dyn Fn(V3) -> f64 + Sync + Send>;

/// One piece of the model: its material (by name, as in [`materials`]), the grid spacing to
/// triangulate it at (m) and its shape (team frame, negative inside).
pub struct Piece {
    pub material: &'static str,
    pub h: f64,
    pub sdf: Sdf,
}

fn piece(material: &'static str, h: f64, sdf: impl Fn(V3) -> f64 + Sync + Send + 'static) -> Piece {
    Piece { material, h, sdf: Box::new(sdf) }
}

/// The index of material `name` in [`materials`].
pub fn material_index(name: &str) -> usize {
    materials().iter().position(|m| m.name == name).unwrap_or_else(|| panic!("no material {name}"))
}

/// The box (team frame) every piece lies in.
pub const BOX: (V3, V3) = ([-4.95, -0.75, 0.3], [1.4, 0.75, 2.8]);

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit(a: V3) -> V3 {
    let l = dot(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// Mirrored in y: the model is symmetric about y = 0 except where it says.
fn m(p: V3) -> V3 {
    [p[0], p[1].abs(), p[2]]
}

/// Paint on a shape: a shell of `d` raised by `raise` off the surface, where `region` (negative
/// inside) holds.
fn band(d: f64, region: f64, raise: f64) -> f64 {
    // a shell 2 cm deep, so the cut ends are thin rings, not whole cross-sections
    (d - raise).max(-(d + 0.02)).max(region)
}

/// Distance along `axis` (a unit vector) from `c`, minus `half`: a slab of thickness 2 `half`.
fn slab(p: V3, c: V3, axis: V3, half: f64) -> f64 {
    dot([p[0] - c[0], p[1] - c[1], p[2] - c[2]], axis).abs() - half
}

/// Rudolph's body as the solver saw it, without antlers and nose.
fn rudolph_body(p: V3) -> f64 {
    use sdf::*;
    let su = smooth_union;
    let q = m(p);
    let mut r = ellipsoid(p, [0.0, 0.0, 1.10], [0.70, 0.27, 0.32]);
    r = su(r, ellipsoid(p, [0.40, 0.0, 1.08], [0.35, 0.25, 0.30]), 0.08);
    r = su(r, ellipsoid(p, [-0.45, 0.0, 1.15], [0.32, 0.25, 0.28]), 0.08);
    r = su(r, capsule2(p, [0.50, 0.0, 1.25], [0.80, 0.0, 1.62], 0.17, 0.11), 0.08);
    r = su(r, ellipsoid(p, [0.92, 0.0, 1.70], [0.18, 0.10, 0.11]), 0.05);
    r = su(r, capsule2(p, [0.98, 0.0, 1.68], [1.16, 0.0, 1.60], 0.085, 0.06), 0.04);
    r = su(r, ellipsoid(q, [0.84, 0.11, 1.83], [0.05, 0.05, 0.09]), 0.02);
    let legs = capsule2(q, [0.42, 0.12, 0.95], [0.70, 0.12, 0.78], 0.07, 0.05)
        .min(capsule2(q, [0.70, 0.12, 0.78], [0.98, 0.12, 0.80], 0.045, 0.035))
        .min(capsule2(q, [-0.50, 0.12, 1.00], [-0.80, 0.12, 0.80], 0.09, 0.05))
        .min(capsule2(q, [-0.80, 0.12, 0.80], [-1.10, 0.12, 0.78], 0.045, 0.035));
    su(r, legs, 0.05)
}

const COLLAR: V3 = [0.575, 0.0, 1.34];

fn suit_body(p: V3) -> f64 {
    sdf::ellipsoid(p, [-4.0, 0.0, 1.55], [0.38, 0.40, 0.42])
}

fn arms(p: V3) -> f64 {
    sdf::capsule(m(p), [-3.85, 0.32, 1.65], [-3.50, 0.25, 1.45], 0.08)
}

fn hat(p: V3) -> f64 {
    sdf::capsule2(p, [-3.95, 0.0, 2.25], [-4.15, 0.0, 2.55], 0.17, 0.04)
}

fn tub(p: V3) -> f64 {
    sdf::round_box(p, [-3.7, 0.0, 0.95], [1.05, 0.55, 0.28], 0.10)
}

fn sleigh_front(p: V3) -> f64 {
    sdf::round_box(p, [-2.62, 0.0, 1.15], [0.10, 0.55, 0.25], 0.08)
}

fn backrest(p: V3) -> f64 {
    sdf::round_box(p, [-4.62, 0.0, 1.45], [0.10, 0.55, 0.55], 0.08)
}

/// Every piece of the model.
pub fn pieces() -> Vec<Piece> {
    use sdf::*;
    let su = smooth_union;
    let z = [0.0, 0.0, 1.0];
    let mut v = vec![
        // Rudolph: brown fur, a lighter muzzle, a white tail, antlers, hooves, eyes, his nose
        piece("Fur", 0.015, rudolph_body),
        piece("Muzzle", 0.01, move |p| band(rudolph_body(p), 1.0 - p[0], 0.004)),
        piece("White fur", 0.008, move |p| ellipsoid(p, [-0.75, 0.0, 1.29], [0.09, 0.06, 0.075])),
        piece("Antler", 0.008, move |p| {
            let q = m(p);
            capsule2(q, [0.86, 0.07, 1.80], [0.80, 0.22, 2.05], 0.035, 0.03)
                .min(capsule2(q, [0.80, 0.22, 2.05], [0.62, 0.30, 2.25], 0.03, 0.022))
                .min(capsule2(q, [0.80, 0.22, 2.05], [0.95, 0.25, 2.18], 0.025, 0.018))
                .min(capsule2(q, [0.70, 0.27, 2.16], [0.78, 0.36, 2.33], 0.024, 0.016))
                .min(capsule2(q, [0.64, 0.29, 2.22], [0.55, 0.40, 2.30], 0.02, 0.014))
        }),
        piece("Hoof", 0.008, move |p| {
            let q = m(p);
            ellipsoid(q, [1.01, 0.12, 0.80], [0.055, 0.048, 0.05]).min(ellipsoid(q, [-1.12, 0.12, 0.78], [0.055, 0.048, 0.05]))
        }),
        piece("Eye", 0.004, move |p| sphere(m(p), [0.985, 0.081, 1.745], 0.024)),
        // bigger ears with a pink inside, a white belly, a bushy tail, nostrils on the muzzle
        piece("Fur", 0.008, move |p| {
            let q = m(p);
            ellipsoid(q, [0.76, 0.15, 1.90], [0.035, 0.07, 0.115]).max(-(ellipsoid(q, [0.775, 0.15, 1.90], [0.03, 0.05, 0.095])))
        }),
        piece("Ear inner", 0.006, move |p| ellipsoid(m(p), [0.775, 0.145, 1.895], [0.018, 0.05, 0.09])),
        piece("White fur", 0.01, move |p| band(rudolph_body(p), (p[2] - 1.04).max(-(p[2] - 0.8)).max((p[0] - 0.45).max(-0.5 - p[0])), 0.006)),
        piece("White fur", 0.008, move |p| {
            capsule2(p, [-0.80, 0.0, 1.27], [-0.98, 0.0, 1.36], 0.06, 0.03).min(capsule2(p, [-0.80, 0.0, 1.27], [-0.96, 0.03, 1.22], 0.05, 0.025)).min(capsule2(p, [-0.80, 0.0, 1.27], [-0.96, -0.03, 1.22], 0.05, 0.025))
        }),
        piece("Eye", 0.004, move |p| sphere(m(p), [1.14, 0.028, 1.585], 0.012)),
        piece("Nose", 0.005, move |p| sphere(p, scene::NOSE.0, scene::NOSE.1)),
        // a red harness: a collar round the neck and a strap round the chest, with golden bells
        piece("Harness", 0.009, move |p| {
            let n = unit([0.30, 0.0, 0.37]);
            let r = rudolph_body(p);
            band(r, slab(p, COLLAR, n, 0.035).max(sphere(p, COLLAR, 0.35)), 0.014).min(band(r, slab(p, [0.22, 0.0, 1.1], [1.0, 0.0, 0.0], 0.045), 0.012))
        }),
        piece("Gold", 0.005, move |p| {
            let e1 = unit([0.37, 0.0, -0.30]);
            let mut d = f64::MAX;
            for a in [-1.6f64, -0.8, 0.0, 0.8, 1.6] {
                let (s, co) = a.sin_cos();
                let b = [COLLAR[0] + 0.2 * e1[0] * co, 0.2 * s, COLLAR[2] + 0.2 * e1[2] * co];
                d = d.min(sphere(p, b, 0.034));
            }
            d
        }),
        // the reins, from the collar to Santa's hands, sagging a little
        piece("Rein", 0.007, move |p| {
            let q = m(p);
            let (a, mid, b) = ([0.56, 0.17, 1.36], [-1.5, 0.30, 1.25], [-3.47, 0.245, 1.43]);
            capsule(q, a, mid, 0.013).min(capsule(q, mid, b, 0.013))
        }),
        // the sleigh in glossy red with gold trim, gold runners
        piece("Sleigh paint", 0.022, move |p| su(su(tub(p), sleigh_front(p), 0.05), backrest(p), 0.05)),
        piece("Gold", 0.009, move |p| {
            let body = su(su(tub(p), sleigh_front(p), 0.05), backrest(p), 0.05);
            let trim = slab(p, [0.0, 0.0, 1.185], z, 0.022).min(slab(p, [0.0, 0.0, 0.76], z, 0.018));
            band(body, trim, 0.01).min(band(backrest(p), slab(p, [0.0, 0.0, 1.95], z, 0.025), 0.012)).min(band(sleigh_front(p), slab(p, [0.0, 0.0, 1.355], z, 0.02), 0.012))
        }),
        piece("Gold", 0.012, move |p| {
            let q = m(p);
            capsule(q, [-4.8, 0.48, 0.45], [-2.6, 0.48, 0.45], 0.035)
                .min(capsule(q, [-2.6, 0.48, 0.45], [-2.35, 0.48, 0.75], 0.035))
                .min(capsule(q, [-2.35, 0.48, 0.75], [-2.5, 0.48, 0.95], 0.03))
                .min(sphere(q, [-2.5, 0.48, 0.95], 0.04))
                .min(capsule(q, [-3.2, 0.48, 0.45], [-3.2, 0.46, 0.72], 0.03))
                .min(capsule(q, [-4.3, 0.48, 0.45], [-4.3, 0.46, 0.72], 0.03))
        }),
        // the sack behind Santa
        piece("Sack", 0.018, move |p| ellipsoid(p, [-4.35, 0.0, 1.55], [0.25, 0.42, 0.40]).min(ellipsoid(p, [-4.35, 0.0, 1.93], [0.12, 0.2, 0.07]))),
        // Santa: red suit, white fur down the front, black belt with a gold buckle, mittens
        piece("Suit", 0.015, move |p| su(suit_body(p), arms(p), 0.05)),
        piece("White fur", 0.009, move |p| band(suit_body(p), slab(p, [0.0; 3], [0.0, 1.0, 0.0], 0.05).max(-3.85 - p[0]).max(p[2] - 1.9), 0.012)),
        piece("Belt", 0.009, move |p| band(suit_body(p), slab(p, [0.0, 0.0, 1.42], z, 0.045), 0.016)),
        piece("Gold", 0.005, move |p| round_box(p, [-3.625, 0.0, 1.42], [0.022, 0.075, 0.058], 0.01)),
        piece("White fur", 0.006, move |p| band(arms(p), slab(m(p), [-3.56, 0.262, 1.484], unit([0.35, -0.07, -0.20]), 0.03), 0.016)),
        piece("Mitten", 0.01, move |p| sphere(m(p), [-3.47, 0.245, 1.43], 0.075)),
        // head, beard, moustache, nose, eyes and brows
        piece("Skin", 0.012, move |p| sphere(p, [-3.93, 0.0, 2.12], 0.18)),
        piece("Skin", 0.005, move |p| sphere(p, [-3.755, 0.0, 2.125], 0.032)),
        piece("White fur", 0.012, move |p| ellipsoid(p, [-3.81, 0.0, 1.99], [0.12, 0.16, 0.18])),
        piece("White fur", 0.005, move |p| ellipsoid(m(p), [-3.77, 0.06, 2.085], [0.03, 0.065, 0.026]).min(ellipsoid(m(p), [-3.79, 0.06, 2.225], [0.02, 0.04, 0.012]))),
        piece("Eye", 0.004, move |p| sphere(m(p), [-3.786, 0.06, 2.188], 0.017)),
        // the hat: red, with white fur round its brim and a bobble
        piece("Suit", 0.013, hat),
        piece("White fur", 0.007, move |p| {
            let (a, u) = ([-3.95, 0.0, 2.25], unit([-0.2, 0.0, 0.3]));
            band(hat(p), slab(p, [a[0] + 0.01 * u[0], 0.0, a[2] + 0.01 * u[2]], u, 0.045), 0.025)
        }),
        piece("White fur", 0.008, move |p| sphere(p, [-4.18, 0.0, 2.6], 0.07)),
    ];
    // a lantern hanging at the front of the sleigh, a third present and Santa's glasses
    v.push(piece("Lantern", 0.01, move |p| ellipsoid(p, [-2.58, 0.0, 1.50], [0.045, 0.045, 0.06])));
    v.push(piece("Gold", 0.006, move |p| {
        capsule(p, [-2.58, 0.0, 1.43], [-2.58, 0.0, 1.575], 0.006).min(capsule(p, [-2.62, 0.0, 1.40], [-2.58, 0.0, 1.575], 0.01)).min(sphere(p, [-2.58, 0.0, 1.575], 0.018))
    }));
    v.push(piece("Present red", 0.012, move |p| round_box(p, [-3.35, -0.2, 1.31], [0.12, 0.1, 0.07], 0.012)));
    v.push(piece("White fur", 0.005, move |p| round_box(p, [-3.35, -0.2, 1.31], [0.12, 0.022, 0.078], 0.008).min(round_box(p, [-3.35, -0.2, 1.31], [0.022, 0.1, 0.078], 0.008))));
    v.push(piece("Glass", 0.004, move |p| {
        let q = m(p);
        (sphere(q, [-3.775, 0.07, 2.19], 0.038)).max(-(sphere(q, [-3.775, 0.07, 2.19], 0.033))).min(capsule(q, [-3.775, 0.035, 2.19], [-3.775, 0.0, 2.19], 0.004))
    }));
    // two presents in the sack, with gold ribbons and bows
    for (c, h, name) in [([-4.40, 0.17, 1.97], [0.11, 0.11, 0.10], "Present green"), ([-4.30, -0.17, 1.95], [0.10, 0.10, 0.09], "Present blue")] {
        v.push(piece(name, 0.012, move |p| round_box(p, c, h, 0.012)));
        v.push(piece("Gold", 0.005, move |p| {
            round_box(p, c, [h[0] + 0.006, 0.025, h[2] + 0.006], 0.008).min(round_box(p, c, [0.025, h[1] + 0.006, h[2] + 0.006], 0.008)).min(sphere(
                p,
                [c[0], c[1], c[2] + h[2] + 0.02],
                0.035,
            ))
        }));
    }
    v
}

/// The smallest box (team frame) around a piece, found on a coarse grid over [`BOX`]: every
/// point of the piece lies within a grid step of a grid point whose distance is below one step.
pub fn piece_box(p: &Piece) -> Option<(V3, V3)> {
    let c = 0.02;
    let (lo, hi) = BOX;
    let n: [usize; 3] = std::array::from_fn(|a| ((hi[a] - lo[a]) / c).ceil() as usize + 1);
    let (mut a, mut b) = ([f64::MAX; 3], [f64::MIN; 3]);
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let x = [lo[0] + i as f64 * c, lo[1] + j as f64 * c, lo[2] + k as f64 * c];
                if (p.sdf)(x) < c {
                    for d in 0..3 {
                        a[d] = a[d].min(x[d] - 2.0 * c);
                        b[d] = b[d].max(x[d] + 2.0 * c);
                    }
                }
            }
        }
    }
    (a[0] <= b[0]).then_some((a, b))
}
