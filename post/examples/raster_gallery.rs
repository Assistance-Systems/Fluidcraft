// SPDX-License-Identifier: AGPL-3.0-or-later
//! Pictures from the CPU rasteriser, to look at: a sphere coloured by a banded scale, lines on a
//! surface, two scales, a half-transparent box, a log scale and a dark background. The geometry
//! is made here (potential flow round a sphere), not taken from a solution.
//!
//! `cargo run -p fluidcraft-post --example raster_gallery -- <folder>` (default
//! `target/raster-gallery`).

use fluidcraft_case::scene::{Colormap, View};
use fluidcraft_post::{render_view, Drawing, LineSet, Primitive, RenderOptions, Scale, TriSurface};
use std::f32::consts::PI;

/// Free-stream speed, m/s, and sphere radius, m.
const U: f32 = 10.0;
const R: f32 = 1.0;

/// Velocity of potential flow along +x round a sphere of radius R at the origin.
fn velocity(p: [f32; 3]) -> [f32; 3] {
    let r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    let r = r2.sqrt();
    let (r3, r5) = (R.powi(3) / (r2 * r), R.powi(3) / (r2 * r2 * r));
    [U * (1.0 + 0.5 * r3 - 1.5 * r5 * p[0] * p[0]), -1.5 * U * r5 * p[0] * p[1], -1.5 * U * r5 * p[0] * p[2]]
}

/// Pressure coefficient on the sphere at unit normal n.
fn cp(n: [f32; 3]) -> f32 {
    1.0 - 2.25 * (1.0 - n[0] * n[0])
}

fn scale(title: &str, unit: &str, map: Colormap, min: f64, max: f64, levels: u32) -> Scale {
    Scale { title: title.into(), unit: unit.into(), map, min, max, levels, log: false, reversed: false, labels: 0, hidden: false, ..Default::default() }
}

/// A sphere of `nu` × `nv` quads with normals, coloured by `f(normal)` on scale `si`.
fn sphere(c: [f32; 3], r: f32, nu: usize, nv: usize, s: &Scale, si: usize, f: impl Fn([f32; 3]) -> f32) -> TriSurface {
    let mut t = TriSurface { scale: Some(si), color: [1.0; 4], ..TriSurface::default() };
    for j in 0..=nv {
        let th = PI * j as f32 / nv as f32;
        for i in 0..=nu {
            let ph = 2.0 * PI * i as f32 / nu as f32;
            let n = [th.cos(), th.sin() * ph.cos(), th.sin() * ph.sin()];
            t.positions.push([c[0] + r * n[0], c[1] + r * n[1], c[2] + r * n[2]]);
            t.normals.push(n);
            t.values.push(s.position(f(n) as f64));
        }
    }
    for j in 0..nv {
        for i in 0..nu {
            let a = (j * (nu + 1) + i) as u32;
            let b = a + nu as u32 + 1;
            t.indices.extend([a, b, a + 1, a + 1, b, b + 1]);
        }
    }
    t
}

/// The six faces of a box, flat shaded, one colour.
fn boxed(lo: [f32; 3], hi: [f32; 3], color: [f32; 4]) -> TriSurface {
    let p = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
    let faces = [[0, 2, 6, 4], [1, 5, 7, 3], [0, 4, 5, 1], [2, 3, 7, 6], [0, 1, 3, 2], [4, 6, 7, 5]];
    let mut t = TriSurface { color, ..TriSurface::default() };
    for f in faces {
        let base = t.positions.len() as u32;
        t.positions.extend(f.map(p));
        t.indices.extend([base, base + 1, base + 2, base, base + 2, base + 3]);
    }
    t
}

/// The twelve edges of a box.
fn outline(lo: [f32; 3], hi: [f32; 3]) -> LineSet {
    let p = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
    let mut l = LineSet { color: [0.2, 0.2, 0.2, 1.0], width: 1.0, strips: vec![0], ..LineSet::default() };
    for (a, b) in [(0, 1), (2, 3), (4, 5), (6, 7), (0, 2), (1, 3), (4, 6), (5, 7), (0, 4), (1, 5), (2, 6), (3, 7)] {
        l.positions.extend([p(a), p(b)]);
        l.strips.push(l.positions.len() as u32);
    }
    l
}

/// Streamlines from seeds, coloured by speed on scale `si`, stopped at x = x_end.
fn streamlines(seeds: &[[f32; 3]], x_end: f32, s: &Scale, si: usize) -> LineSet {
    let mut l = LineSet { scale: Some(si), color: [1.0; 4], width: 1.5, strips: vec![0], ..LineSet::default() };
    for &seed in seeds {
        let mut p = seed;
        for _ in 0..2000 {
            let v = velocity(p);
            let speed = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            l.positions.push(p);
            l.values.push(s.position(speed as f64));
            if p[0] > x_end || speed < 1e-3 {
                break;
            }
            // midpoint step of 0.02 m
            let h = 0.02 / speed;
            let m = [p[0] + 0.5 * h * v[0], p[1] + 0.5 * h * v[1], p[2] + 0.5 * h * v[2]];
            let vm = velocity(m);
            p = [p[0] + h * vm[0], p[1] + h * vm[1], p[2] + h * vm[2]];
        }
        l.strips.push(l.positions.len() as u32);
    }
    l
}

/// A rectangle in the plane y = 0 from (x0, z0) to (x1, z1), `n` × `m` quads, coloured by
/// `f(point)` on scale `si` (NaN inside the sphere).
fn section([x0, x1]: [f32; 2], [z0, z1]: [f32; 2], [n, m]: [usize; 2], s: &Scale, si: usize, f: impl Fn([f32; 3]) -> f32) -> TriSurface {
    let mut t = TriSurface { scale: Some(si), color: [1.0; 4], ..TriSurface::default() };
    for j in 0..=m {
        for i in 0..=n {
            let p = [x0 + (x1 - x0) * i as f32 / n as f32, 0.0, z0 + (z1 - z0) * j as f32 / m as f32];
            t.positions.push(p);
            let inside = p[0] * p[0] + p[2] * p[2] < R * R;
            t.values.push(if inside { f32::NAN } else { s.position(f(p) as f64) });
        }
    }
    for j in 0..m {
        for i in 0..n {
            let a = (j * (n + 1) + i) as u32;
            let b = a + n as u32 + 1;
            t.indices.extend([a, a + 1, b + 1, a, b + 1, b]);
        }
    }
    t
}

fn write(dir: &std::path::Path, name: &str, d: &Drawing, view: View, opts: &RenderOptions) {
    let t0 = std::time::Instant::now();
    let img = render_view(d, &view, opts);
    let dt = t0.elapsed();
    let path = dir.join(name);
    std::fs::write(&path, img.to_png()).expect("write the picture");
    println!("{} ({} × {}, {} triangles, {:.0} ms)", path.display(), img.width, img.height, d.triangles(), dt.as_secs_f64() * 1e3);
}

fn main() {
    let dir = std::path::PathBuf::from(std::env::args().nth(1).unwrap_or_else(|| "target/raster-gallery".into()));
    std::fs::create_dir_all(&dir).expect("make the folder");
    let base = RenderOptions::default();

    // 1. a sphere coloured by pressure coefficient, 12 bands
    let cp_scale = scale("Pressure coefficient", "", Colormap::BlueRed, -1.25, 1.0, 12);
    let mut d = Drawing { scales: vec![cp_scale.clone()], ..Drawing::default() };
    d.primitives.push(Primitive::Triangles(sphere([0.0; 3], R, 160, 80, &cp_scale, 0, cp)));
    d.fit_bounds();
    write(&dir, "sphere_banded.png", &d, View::Iso, &RenderOptions { title: Some("Sphere in potential flow".into()), ..base.clone() });

    // 2. a wavy surface coloured by height, its grid lines on it and a few lines above
    let h = |x: f32, y: f32| 0.3 * (1.5 * x).sin() * (1.5 * y).cos();
    let z_scale = scale("Height", "m", Colormap::Viridis, -0.3, 0.3, 0);
    let (n, a) = (60usize, 2.0f32);
    let mut surf = TriSurface { scale: Some(0), color: [1.0; 4], ..TriSurface::default() };
    for j in 0..=n {
        for i in 0..=n {
            let (x, y) = (-a + 2.0 * a * i as f32 / n as f32, -a + 2.0 * a * j as f32 / n as f32);
            surf.positions.push([x, y, h(x, y)]);
            surf.values.push(z_scale.position(h(x, y) as f64));
        }
    }
    for j in 0..n {
        for i in 0..n {
            let p = (j * (n + 1) + i) as u32;
            let q = p + n as u32 + 1;
            surf.indices.extend([p, p + 1, q + 1, p, q + 1, q]);
        }
    }
    let mut grid = LineSet { color: [0.1, 0.1, 0.1, 1.0], width: 1.0, strips: vec![0], ..LineSet::default() };
    for k in (0..=n).step_by(5) {
        for dir in 0..2 {
            for i in 0..=n {
                let (u, v) = (-a + 2.0 * a * i as f32 / n as f32, -a + 2.0 * a * k as f32 / n as f32);
                let (x, y) = if dir == 0 { (u, v) } else { (v, u) };
                grid.positions.push([x, y, h(x, y)]);
            }
            grid.strips.push(grid.positions.len() as u32);
        }
    }
    let mut above = LineSet { color: [0.85, 0.1, 0.1, 1.0], width: 2.5, strips: vec![0], ..LineSet::default() };
    for k in 0..5 {
        let y = -1.6 + 0.8 * k as f32;
        for i in 0..=100 {
            let x = -a + 2.0 * a * i as f32 / 100.0;
            above.positions.push([x, y, h(x, y) + 0.25]);
        }
        above.strips.push(above.positions.len() as u32);
    }
    let mut d = Drawing { scales: vec![z_scale], ..Drawing::default() };
    d.primitives = vec![Primitive::Triangles(surf), Primitive::Lines(grid), Primitive::Lines(above)];
    d.fit_bounds();
    write(&dir, "lines_on_surface.png", &d, View::Iso, &base);

    // 3. two scales: a mid-plane section by velocity and the sphere by pressure
    let u_scale = scale("Velocity: x", "m/s", Colormap::BlueRed, 0.0, 15.0, 0);
    let p_scale = scale("Pressure", "Pa", Colormap::CoolWarm, -0.5 * 1.2 * U as f64 * U as f64 * 1.25, 0.5 * 1.2 * U as f64 * U as f64, 10);
    let q = 0.5 * 1.2 * U * U;
    let mut d = Drawing { scales: vec![u_scale.clone(), p_scale.clone()], ..Drawing::default() };
    d.primitives.push(Primitive::Triangles(section([-3.0, 6.0], [-2.5, 2.5], [180, 100], &u_scale, 0, |p| velocity(p)[0])));
    d.primitives.push(Primitive::Triangles(sphere([0.0; 3], R, 120, 60, &p_scale, 1, |n| q * cp(n))));
    let lo = [-3.0, -2.5, -2.5];
    let hi = [6.0, 2.5, 2.5];
    d.primitives.push(Primitive::Lines(outline(lo, hi)));
    d.fit_bounds();
    write(&dir, "two_scales.png", &d, View::Iso, &base);
    // the same on a dark background, from the front
    write(&dir, "two_scales_dark_front.png", &d, View::Front, &RenderOptions { background: [30, 32, 38, 255], ..base.clone() });

    // 4. a half-transparent box round the sphere, with streamlines through it
    let speed_scale = scale("Velocity", "m/s", Colormap::Plasma, 0.0, 15.0, 0);
    let cp_smooth = Scale { levels: 0, ..cp_scale.clone() };
    let mut seeds = Vec::new();
    for j in 0..7 {
        for i in 0..7 {
            seeds.push([-2.9, -1.5 + 0.5 * i as f32, -1.5 + 0.5 * j as f32]);
        }
    }
    let lo = [-3.0, -2.0, -2.0];
    let hi = [4.0, 2.0, 2.0];
    let mut d = Drawing { scales: vec![cp_smooth.clone(), speed_scale.clone()], ..Drawing::default() };
    d.primitives.push(Primitive::Triangles(sphere([0.0; 3], R, 120, 60, &cp_smooth, 0, cp)));
    d.primitives.push(Primitive::Lines(streamlines(&seeds, 3.9, &speed_scale, 1)));
    d.primitives.push(Primitive::Triangles(boxed(lo, hi, [0.55, 0.7, 0.9, 0.35])));
    d.primitives.push(Primitive::Lines(outline(lo, hi)));
    d.notes.push("potential flow round a sphere, U = 10 m/s; the line on the axis ends at the stagnation point".into());
    d.fit_bounds();
    write(&dir, "transparent_box.png", &d, View::Iso, &RenderOptions { title: Some("Half-transparent box".into()), ..base.clone() });

    // 5. a log scale from the top
    let log_scale = Scale { log: true, ..scale("Turbulent viscosity ratio", "", Colormap::Viridis, 1.0, 1000.0, 0) };
    let mut d = Drawing { scales: vec![log_scale.clone()], ..Drawing::default() };
    d.primitives.push(Primitive::Triangles(section([-3.0, 6.0], [-2.5, 2.5], [180, 100], &log_scale, 0, |p| {
        let wake = (-(p[2] * p[2]) / (0.2 + 0.15 * p[0].max(0.0))).exp() * if p[0] > 0.0 { 1.0 } else { (p[0] * 2.0).exp() };
        1.0 + 999.0 * wake.powi(2)
    })));
    // lay the section flat (z → y) so the top view sees it
    if let Primitive::Triangles(t) = &mut d.primitives[0] {
        for p in &mut t.positions {
            *p = [p[0], p[2], 0.0];
        }
    }
    d.fit_bounds();
    write(&dir, "log_scale_top.png", &d, View::Top, &RenderOptions { width: 960, height: 600, ..base.clone() });

    // 6. every character of the font, as notes
    let ascii: String = (32u8..127).map(char::from).collect();
    let notes = vec![
        ascii[..32].to_string(),
        ascii[32..64].to_string(),
        ascii[64..].to_string(),
        "° ² ³ ¹ ⁻ µ · − ± × α β γ δ ε η θ κ λ ν π ρ σ τ φ ω Δ Ω".into(),
        "λ2 (1/s²), ρ = 1.2 kg/m³, ω (s⁻¹), −0.25 ± 0.01 µm, 25 °C, N·m".into(),
    ];
    let d = Drawing { notes, ..Drawing::default() };
    write(&dir, "font_specimen.png", &d, View::Iso, &RenderOptions { width: 900, height: 480, axes: false, title: Some("FluidCraft 5×9 font".into()), ..base });
}
