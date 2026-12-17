// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mesh a wing (an extruded NACA 0012 or an elliptic profile) with the automated mesher and dump
//! a slice through its middle for plotting, to see how the prism layers close at the leading edge.
//!
//! `cargo run --release -p fluidcraft-fv --example foil_mesh -- [--shape naca|ellipse] [--chord 1] [--layers 0] [--yplus 1] [--base 0] [--out /tmp/foil]`
use fluidcraft_case::setup::{AutoMeshControls, Domain};
use fluidcraft_fv::auto_mesh::{generate, plan_with, Flow};
use fluidcraft_mesh::V3;

fn profile(shape: &str, n: usize) -> Vec<[f64; 2]> {
    // trailing edge -> upper surface -> leading edge -> lower surface, cosine spaced
    let xs: Vec<f64> = (0..=n).map(|i| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos())).collect();
    let half = |x: f64| match shape {
        "ellipse" => 0.15 * (1.0 - (2.0 * x - 1.0).powi(2)).max(0.0).sqrt(),
        _ => 5.0 * 0.12 * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1015 * x.powi(4)),
    };
    let mut pts: Vec<[f64; 2]> = xs.iter().rev().map(|&x| [x, half(x)]).collect();
    pts.extend(xs.iter().skip(1).take(n - 1).map(|&x| [x, -half(x)]));
    pts
}

/// The wing: the profile (in x, z) extruded along y over `span`, closed at both ends.
fn wing(shape: &str, chord: f64, span: f64) -> Vec<[V3; 3]> {
    let pts = profile(shape, 240);
    let m = pts.len();
    let p = |i: usize, y: f64| -> V3 { [pts[i % m][0] * chord, y, pts[i % m][1] * chord] };
    let mut t = Vec::new();
    for i in 0..m {
        // seen from -y the profile runs counter-clockwise in (x, z)?  the outward side is on the right of travel
        t.push([p(i, 0.0), p(i, span), p(i + 1, span)]);
        t.push([p(i, 0.0), p(i + 1, span), p(i + 1, 0.0)]);
    }
    // caps: fans from the first point
    for i in 1..m - 1 {
        t.push([p(0, 0.0), p(i + 1, 0.0), p(i, 0.0)]);
        t.push([p(0, span), p(i, span), p(i + 1, span)]);
    }
    t
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let get = |k: &str, d: &str| a.iter().position(|x| x == k).and_then(|i| a.get(i + 1)).cloned().unwrap_or(d.into());
    let shape = get("--shape", "naca");
    let chord: f64 = get("--chord", "1").parse().unwrap();
    let layers: usize = get("--layers", "0").parse().unwrap();
    let yplus: f64 = get("--yplus", "1").parse().unwrap();
    let base: f64 = get("--base", "0").parse().unwrap();
    let out = get("--out", "/tmp/foil");
    let tris = wing(&shape, chord, 0.5 * chord);
    let parts = vec![("Wing/surface".to_string(), tris)];
    let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: yplus, resolve_wall: yplus < 5.0, inviscid: false };
    let plan = plan_with(&parts, &Domain::automatic(), base, layers, &AutoMeshControls::default(), flow).unwrap();
    println!("base {:.4} surface {:.4} layers {} first {:.3e} ratio {} total {:.3e}", plan.base_size.value, plan.surface_size.value, plan.prism_layers.value, plan.first_layer.value, plan.prism_ratio.value, plan.total_thickness.value);
    let t = std::time::Instant::now();
    let r = generate(&plan).unwrap();
    println!("cells {} in {:?}", r.mesh.n_cells(), t.elapsed());
    println!("snap {:?}", r.snap);
    println!("layers {:?}", r.layers);
    for w in &r.warnings {
        println!("W: {w}");
    }
    println!("quality {:?}", r.quality);
    {
        let cq = fluidcraft_mesh::quality::cell_quality(&r.mesh);
        let cc = r.mesh.cell_centres();
        let mut idx: Vec<usize> = (0..r.mesh.n_cells()).collect();
        idx.sort_by(|&a, &b| cq.skewness[b].partial_cmp(&cq.skewness[a]).unwrap());
        for &c in idx.iter().take(6) {
            println!("skew {:.1} cell {c} faces {} vol {:.2e} centre {:.4?} nonorth {:.1}", cq.skewness[c], r.mesh.cell_faces(c).len(), r.mesh.cell_volumes()[c], cc[c], cq.non_orthogonality[c]);
        }
        println!("cells with skewness > 4: {}, > 10: {}", cq.skewness.iter().filter(|&&v| v > 4.0).count(), cq.skewness.iter().filter(|&&v| v > 10.0).count());
    }
    // slice through the middle: segments of every face cut by the plane y = y0
    let y0: f64 = get("--y", "0.2578").parse::<f64>().unwrap() * chord;
    let m = &r.mesh;
    let mut csv = String::from("x0,z0,x1,z1,wall\n");
    let wall = m.patch("Wing/surface").map(|p| p.faces()).unwrap_or(0..0);
    for f in 0..m.n_faces() {
        let pts = m.face(f);
        let mut cut: Vec<(f64, f64)> = Vec::new();
        for i in 0..pts.len() {
            let (p, q) = (m.points()[pts[i]], m.points()[pts[(i + 1) % pts.len()]]);
            let (dp, dq) = (p[1] - y0, q[1] - y0);
            if (dp < 0.0) != (dq < 0.0) {
                let s = dp / (dp - dq);
                cut.push((p[0] + s * (q[0] - p[0]), p[2] + s * (q[2] - p[2])));
            }
        }
        if cut.len() == 2 {
            csv += &format!("{},{},{},{},{}\n", cut[0].0, cut[0].1, cut[1].0, cut[1].1, wall.contains(&f) as u8);
        }
    }
    std::fs::write(format!("{out}_slice.csv"), csv).unwrap();
}
