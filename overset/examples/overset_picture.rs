// SPDX-License-Identifier: AGPL-3.0-or-later
//! Picture of an overset assembly: every cell coloured by what the solver does with it
//! (solved, interpolated, cut out, no donor), plus a VTU file for ParaView with the cell types.
//!
//! `cargo run --release -p fluidcraft-overset --example overset_picture -- out.png [out.vtu]`

use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::vtk::{write_vtu, CellField};
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{shapes, Assembly, Component, Composite, Rigid, Settings};
use std::path::Path;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let png_path = args.get(1).cloned().unwrap_or("overset.png".into());
    // DFG 2D-1 geometry, coarse: channel 2.2 × 0.41, cylinder D = 0.1 at (0.2, 0.2).
    let (h, t) = (0.01, 0.01);
    let bg = BlockMesh::new_2d(220, 41, [0.0, 0.0], [2.2, 0.41], t)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let n_theta = 64;
    let dr_wall = 2.0 * std::f64::consts::PI * 0.05 / n_theta as f64 * 0.5;
    let ring = shapes::ring_2d(0.05, 0.1, n_theta, 8, h / dr_wall, t).unwrap();
    let c = Composite::new(vec![
        Component::background("Channel", bg),
        Component::body("Cylinder", ring, &["overset"], &["wall"]).placed(Rigid::rotation([0.0, 0.0, 1.0], 0.2, [0.0; 3]).then(&Rigid::translation([0.2, 0.2, 0.0]))),
    ])
    .unwrap();
    let a = Assembly::new(&c, Settings::default());
    for (k, v) in a.describe() {
        println!("{k}: {v}");
    }
    for f in &a.issues {
        println!("{f}");
    }
    if let Some(vtu) = args.get(2) {
        let kinds: Vec<f64> = a.kinds.iter().map(|k| *k as u8 as f64).collect();
        let comp: Vec<f64> = (0..c.mesh.n_cells()).map(|i| c.component_of(i) as f64).collect();
        write_vtu(Path::new(vtu), &c.mesh, &[CellField::Scalar("cell_type", &kinds), CellField::Scalar("mesh", &comp)]).unwrap();
    }

    // Draw the window around the cylinder and its overlap.
    let (x0, x1, y0, y1) = (0.04, 0.36, 0.04, 0.36);
    // Left panel: the background mesh; right panel: the body mesh, same window.
    let (pw, hpx) = (900usize, 900usize);
    let w = 2 * pw + 20;
    let mut img = vec![255u8; w * hpx * 3];
    let to_px = |p: [f64; 3], panel: usize| ((p[0] - x0) / (x1 - x0) * pw as f64 + (panel * (pw + 20)) as f64, (y1 - p[1]) / (y1 - y0) * hpx as f64);
    let pts = c.mesh.points();
    let cc = c.mesh.cell_centres();
    for comp in 0..c.n_components() {
        for cell in c.parts[comp].cells.clone() {
            let kind = a.kinds[cell];
            let mut poly: Vec<[f64; 3]> = c.mesh.cell_points(cell).iter().map(|&p| pts[p]).filter(|p| p[2].abs() < 1e-9).collect();
            let x = cc[cell];
            poly.sort_by(|a, b| (a[1] - x[1]).atan2(a[0] - x[0]).total_cmp(&(b[1] - x[1]).atan2(b[0] - x[0])));
            let px: Vec<(f64, f64)> = poly.iter().map(|p| to_px(*p, comp.min(1))).collect();
            if px.iter().all(|p| p.0 < (comp.min(1) * (pw + 20)) as f64 || p.0 > (comp.min(1) * (pw + 20) + pw) as f64) {
                continue;
            }
            fill(&mut img, w, hpx, &px, kind.color());
            let edge = if comp == 0 { [150, 160, 175] } else { [60, 90, 140] };
            for i in 0..px.len() {
                line(&mut img, w, hpx, px[i], px[(i + 1) % px.len()], edge);
            }
        }
    }
    let file = std::fs::File::create(&png_path).unwrap();
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), w as u32, hpx as u32);
    enc.set_color(png::ColorType::Rgb);
    enc.set_depth(png::BitDepth::Eight);
    enc.write_header().unwrap().write_image_data(&img).unwrap();
    println!("wrote {png_path}");
}

fn fill(img: &mut [u8], w: usize, h: usize, poly: &[(f64, f64)], col: [u8; 3]) {
    let ymin = poly.iter().map(|p| p.1).fold(f64::INFINITY, f64::min).max(0.0) as usize;
    let ymax = (poly.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max).min(h as f64 - 1.0)) as usize;
    for y in ymin..=ymax {
        let yc = y as f64 + 0.5;
        let mut xs = Vec::new();
        for i in 0..poly.len() {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            if (a.1 <= yc) != (b.1 <= yc) {
                xs.push(a.0 + (yc - a.1) / (b.1 - a.1) * (b.0 - a.0));
            }
        }
        xs.sort_by(f64::total_cmp);
        let x_lo = if poly[0].0 >= (w / 2) as f64 { w / 2 + 10 } else { 0 } as f64;
        let x_hi = if poly[0].0 >= (w / 2) as f64 { w } else { w / 2 - 10 } as f64;
        for pair in xs.chunks(2) {
            if pair.len() == 2 {
                let (s, e) = (pair[0].max(x_lo) as usize, (pair[1].min(x_hi - 1.0)) as usize);
                for x in s..=e.min(w - 1) {
                    img[(y * w + x) * 3..(y * w + x) * 3 + 3].copy_from_slice(&col);
                }
            }
        }
    }
}

fn line(img: &mut [u8], w: usize, h: usize, a: (f64, f64), b: (f64, f64), col: [u8; 3]) {
    let n = ((b.0 - a.0).abs().max((b.1 - a.1).abs()) as usize).max(1);
    for i in 0..=n {
        let t = i as f64 / n as f64;
        let (x, y) = (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1));
        let (x_lo, x_hi) = if a.0 >= (w / 2) as f64 { (w / 2 + 10, w) } else { (0, w / 2 - 10) };
        if x >= x_lo as f64 && y >= 0.0 && (x as usize) < x_hi && (y as usize) < h {
            let k = (y as usize * w + x as usize) * 3;
            img[k..k + 3].copy_from_slice(&col);
        }
    }
}
