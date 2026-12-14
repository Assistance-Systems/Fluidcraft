//! Zero-pressure-gradient flat plate with k-ω SST (NASA Turbulence Modeling Resource case,
//! Re = 5 million per unit length, run incompressible). Prints the skin friction along the
//! plate against the Schlichting and White correlations.
//!     cargo run --release -p fluidcraft-fv --example flatplate -- [nx] [ny] [iterations]

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    let (nx, ny, iters) = (
        a.first().copied().unwrap_or(60),
        a.get(1).copied().unwrap_or(80),
        a.get(2).copied().unwrap_or(3000),
    );
    let (u, nu, l, h) = (1.0, 2e-7, 2.0, 1.0);
    // First cell height for y+ about 0.5 at x = 1, then geometric growth.
    let gy = 1.0e4 * (80.0 / ny as f64).powi(2);
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [l, h], 0.01)
        .grading([10.0, gy, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu,
            alpha_u: 0.7,
            alpha_p: 0.3,
            ..Default::default()
        },
    )
    .unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    // TMR freestream: k = 9e-9 a², ω = 1e-6 a² / ν with a = U / M, M = 0.2 (ν_t / ν = 0.009).
    let a2 = (u / 0.2f64).powi(2);
    s.enable_sst(9e-9 * a2, 1e-6 * a2 / nu);
    let (it, r) = s.solve(1e-6, iters, |it, r| {
        if it % 250 == 0 {
            eprintln!("{it}: {r:?}");
        }
    });
    println!("{} cells, {it} iterations, {r:?}", s.m.n_cells());
    let faces = s.face_forces(&["plate"]);
    let sf = s.m.mesh.face_areas();
    let plate = s.m.mesh.patch("plate").unwrap();
    let cc = s.m.mesh.cell_centres();
    let own = s.m.mesh.owner();
    println!("    x      Re_x      C_f      Schlichting   White    y+");
    for x_want in [0.005, 0.02, 0.05, 0.1, 0.25, 0.5, 0.97, 1.5] {
        let (i, (x, f)) = faces
            .iter()
            .enumerate()
            .min_by(|a, b| (a.1 .0[0] - x_want).abs().total_cmp(&(b.1 .0[0] - x_want).abs()))
            .unwrap();
        let fid = plate.start + i;
        let area = fluidcraft_mesh::geom::norm(sf[fid]);
        let cf = f[0] / area / (0.5 * u * u);
        let rex = u * x[0] / nu;
        let schlichting = 0.0592 * rex.powf(-0.2);
        let white = 0.455 / (0.06 * rex).ln().powi(2);
        let utau = (cf / 2.0).sqrt() * u;
        let yplus = cc[own[fid]][1] * utau / nu;
        println!("{:6.3} {rex:9.3e} {cf:.6} {schlichting:.6} {white:.6} {yplus:.2}", x[0]);
    }

    // Velocity profile at x ≈ 0.97 in wall units.
    if std::env::var("PROFILE").is_ok() {
        let (i, (x, f)) = faces.iter().enumerate().min_by(|a, b| (a.1 .0[0] - 0.97).abs().total_cmp(&(b.1 .0[0] - 0.97).abs())).unwrap();
        let fid = plate.start + i;
        let tau = f[0] / fluidcraft_mesh::geom::norm(sf[fid]);
        let ut = tau.sqrt();
        let t = s.turbulence.as_ref().unwrap();
        let sst = t.sst().unwrap();
        let mut col: Vec<usize> = (0..s.m.n_cells()).filter(|&c| (cc[c][0] - x[0]).abs() < 1e-9 + (cc[own[fid]][0] - x[0]).abs() + 1e-9).collect();
        col.sort_by(|&a, &b| cc[a][1].total_cmp(&cc[b][1]));
        println!("   y+       u+     loglaw   nut/nu    k+     a1w/S   dudy*y/ut");
        let gu = fluidcraft_fv::grad::least_squares(&s.m, &s.u[0]);
        for c in col {
            let yp = cc[c][1] * ut / nu;
            if yp > 2000.0 { break; }
            let up = s.u[0].cells[c] / ut;
            let log = if yp > 11.0 { yp.ln() / 0.41 + 5.0 } else { yp };
            let sabs = gu[c][1].abs();
            println!("{yp:8.2} {up:8.3} {log:8.3} {:8.2} {:7.3} {:7.3} {:7.3} F1 {:.3} y {:.3e}", sst.nut[c] / nu, sst.k.cells[c] / (ut * ut), 0.31 * sst.omega.cells[c] / sabs, sabs * cc[c][1] / ut, sst.f1[c], t.y[c] / cc[c][1]);
        }
    }
}
