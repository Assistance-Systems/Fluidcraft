// SPDX-License-Identifier: AGPL-3.0-or-later
//! Why Rudolph's nose is red: Santa's sleigh and Rudolph at supersonic speed.
//!
//! Air that is brought to rest in front of a body heats up by V²/(2 c_p) whatever the altitude.
//! Rudolph flies in front, and his nose is the very front of the team: the stagnation point,
//! where the air is hottest. Above about 1050 m/s (Mach 3.2 at −10 °C) that air is hotter than
//! 525 °C, the Draper point, where things start to glow dull red in the dark.
//!
//! This example builds the scene from simple shapes (no CAD file), meshes half of it with the
//! octree mesher (symmetry plane y = 0), solves the compressible Euler equations with the
//! density-based solver, and writes:
//!
//! * `rudolph.stl`, `nose.stl`, `sleigh.stl`, `santa.stl`: the whole scene, one binary STL per
//!   part (for Blender or a CAD tool),
//! * `santa.vtu`: the flow (pressure, density, temperature, Mach number, velocity, schlieren),
//! * `symmetry.csv` and `surface.csv`: the flow on the symmetry plane and on the bodies, which
//!   `scripts/plot_santa.py` turns into pictures,
//! * the nose temperature and the free stream's total temperature, printed at the end.
//!
//! `cargo run --release -p fluidcraft-fv --example santa -- [--mach 3.5] [--size 1.0]
//! [--iterations 4000] [--write-every 1000] [--flux hlle|hllc|ausm] [--out folder] [--mesh-only]`
//! (`--size` scales every cell size: 2 is a quick look of 140 000 cells, 1 about a million).

use fluidcraft_case::gas::{self, IdealGas};
use fluidcraft_fv::compressible::{Euler, FluxScheme, GasBc, Limiter, Prim};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::geom::V3;
use fluidcraft_mesh::implicit::triangulate;
use fluidcraft_mesh::octree::{generate, OctreeSpec, RefinementBox, RefinementSphere, Surface};
use fluidcraft_mesh::vtk::{write_vtu, CellField};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

#[path = "santa/scene.rs"]
mod scene;
use scene::{parts, scene, NOSE, PARTS};

struct Args {
    mach: f64,
    size: f64,
    iterations: usize,
    write_every: usize,
    flux: FluxScheme,
    out: PathBuf,
    mesh_only: bool,
}

fn args() -> Args {
    let mut a = Args {
        mach: 3.5,
        size: 1.0,
        iterations: 4000,
        write_every: 1000,
        flux: FluxScheme::Hlle,
        out: PathBuf::from("santa-out"),
        mesh_only: false,
    };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let next = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--mach" => a.mach = next(i).parse().expect("--mach"),
            "--size" => a.size = next(i).parse().expect("--size"),
            "--iterations" => a.iterations = next(i).parse().expect("--iterations"),
            "--write-every" => a.write_every = next(i).parse().expect("--write-every"),
            "--out" => a.out = PathBuf::from(next(i)),
            "--flux" => {
                a.flux = match next(i).as_str() {
                    "ausm" => FluxScheme::AusmPlusUp,
                    "hllc" => FluxScheme::Hllc,
                    "hlle" => FluxScheme::Hlle,
                    o => panic!("unknown flux {o}"),
                }
            }
            "--mesh-only" => {
                a.mesh_only = true;
                i += 1;
                continue;
            }
            o => panic!("unknown argument {o}"),
        }
        i += 2;
    }
    a
}

fn main() {
    let a = args();
    std::fs::create_dir_all(&a.out).unwrap();
    let t0 = Instant::now();

    // 1. The surface: the scene's zero level set, each triangle named after the nearest part.
    let h_surface = 0.015;
    let tris = triangulate(&scene, [-5.0, -0.8, 0.3], [1.4, 0.8, 2.8], h_surface);
    let mut named: Vec<Vec<[V3; 3]>> = vec![Vec::new(); PARTS.len()];
    for t in &tris {
        let c = [0, 1, 2].map(|k| (t[0][k] + t[1][k] + t[2][k]) / 3.0);
        let d = parts(c);
        let best = (0..PARTS.len()).min_by(|&i, &j| d[i].total_cmp(&d[j])).unwrap();
        named[best].push(*t);
    }
    for (name, t) in PARTS.iter().zip(&named) {
        write_binary_stl(&a.out.join(format!("{}.stl", name.to_lowercase())), name, t);
    }
    println!(
        "scene: {} triangles ({}), {:.1} s",
        tris.len(),
        PARTS
            .iter()
            .zip(&named)
            .map(|(n, t)| format!("{n} {}", t.len()))
            .collect::<Vec<_>>()
            .join(", "),
        t0.elapsed().as_secs_f64()
    );

    // 2. The mesh: half the scene (y ≥ 0). The air comes from +x; 1.2 m of it ahead of the
    // nose, 3 m behind the sleigh, 3.5 m to the side, 2.5 m below and 2.5 m above. Cells of
    // 0.025 m on Rudolph, 0.0125 m around his nose, 0.05 m on the sleigh and Santa and in a box
    // around the team, 0.1 m where the shock waves spread out.
    let s = a.size;
    let half = |t: &Vec<[V3; 3]>| {
        t.iter()
            .filter(|t| t.iter().any(|p| p[1] >= -1e-9))
            .cloned()
            .collect::<Vec<_>>()
    };
    let sizes = [0.025 * s, 0.0125 * s, 0.05 * s, 0.05 * s];
    let surfaces: Vec<Surface> = (0..PARTS.len())
        .map(|k| Surface {
            name: PARTS[k].into(),
            triangles: half(&named[k]),
            size: Some(sizes[k]),
            remove_inside: true,
        })
        .collect();
    let (min, max) = ([-7.7, 0.0, -2.2], [2.45, 3.5, 5.3]);
    let spec = OctreeSpec {
        surfaces: surfaces.clone(),
        boxes: vec![
            RefinementBox {
                min: [-5.3, 0.0, 0.1],
                max: [1.6, 0.9, 2.9],
                size: 0.05 * s,
            },
            RefinementBox {
                min: [-7.7, 0.0, -1.2],
                max: [1.8, 2.6, 4.2],
                size: 0.1 * s,
            },
        ],
        spheres: vec![RefinementSphere {
            centre: NOSE.0,
            radius: 0.15,
            size: 0.0125 * s,
        }],
        buffer_layers: 2,
        joined: vec![(0..PARTS.len()).collect()],
        ..OctreeSpec::new(min, max, 0.8 * s)
    };
    let mut oct = generate(&spec).expect("octree mesh");
    for w in &oct.warnings {
        println!("  mesh warning: {w}");
    }
    let snap_in: Vec<(&str, &[[V3; 3]])> = surfaces
        .iter()
        .map(|s| (s.name.as_str(), s.triangles.as_slice()))
        .collect();
    let report = fluidcraft_mesh::snap::snap(&mut oct.mesh, &snap_in, 3);
    println!("snap: {report:?}");
    let mesh = oct.mesh;
    println!(
        "mesh: {} cells; patches {:?}; {:.1} s",
        mesh.n_cells(),
        mesh.patches()
            .iter()
            .map(|p| (p.name.clone(), p.len))
            .collect::<Vec<_>>(),
        t0.elapsed().as_secs_f64()
    );
    if a.mesh_only {
        write_vtu(&a.out.join("santa_mesh.vtu"), &mesh, &[]).unwrap();
        return;
    }

    // 3. The flow: Mach `a.mach` at −10 °C and 1 atm, from +x towards −x.
    let air = IdealGas::AIR;
    let t_inf = 263.15;
    let inf = Prim::free_stream(&air, a.mach, [-1.0, 0.0, 0.0], 101_325.0, t_inf);
    let t0_inf = t_inf * gas::total_temperature_ratio(air.gamma, a.mach);
    println!(
        "free stream: Mach {}, {:.0} m/s ({:.0} km/h), {:.1} °C; total temperature {:.1} °C",
        a.mach,
        -inf.u[0],
        -inf.u[0] * 3.6,
        t_inf - 273.15,
        t0_inf - 273.15
    );
    let bcs = [
        ("domain/x+", GasBc::FreeStream(inf)),
        ("domain/x-", GasBc::Outflow),
        ("domain/y-", GasBc::SlipWall),
        ("domain/y+", GasBc::FreeStream(inf)),
        ("domain/z-", GasBc::FreeStream(inf)),
        ("domain/z+", GasBc::FreeStream(inf)),
    ];
    let mut e = Euler::new(FvMesh::new(mesh), air, &bcs, inf).expect("boundary conditions");
    e.settings.flux = a.flux;
    e.settings.cfl = 0.6;
    // first order until the shocks have formed, then second order
    e.settings.limiter = Limiter::FirstOrder;
    let mut first = None;
    for it in 0..a.iterations {
        if it == a.iterations / 10 {
            e.settings.limiter = Limiter::Venkatakrishnan;
        }
        let r = e.iterate().unwrap_or_else(|err| panic!("{err}"));
        let f = *first.get_or_insert(r);
        if it % 100 == 0 || it + 1 == a.iterations {
            println!(
                "{it:6}  residual {:.3e}  nose {:.1} °C  {:.0} s",
                r / f,
                nose_temperature(&e).1 - 273.15,
                t0.elapsed().as_secs_f64()
            );
        }
        if (it + 1) % a.write_every.max(1) == 0 && it + 1 < a.iterations {
            write_results(&e, &a, t0_inf, false);
        }
    }
    write_results(&e, &a, t0_inf, true);
    println!("written to {} in {:.0} s", a.out.display(), t0.elapsed().as_secs_f64());
}

/// The nose temperature, the CSV files and (at the end) the VTK file.
fn write_results(e: &Euler, a: &Args, t0_inf: f64, last: bool) {
    let air = e.gas;
    let (mean, peak) = nose_temperature(e);
    println!(
        "nose: mean {:.1} °C, hottest {:.1} °C; total temperature of the free stream {:.1} °C; Draper point 525 °C",
        mean - 273.15,
        peak - 273.15,
        t0_inf - 273.15
    );
    let w = e.prims();
    let t_c: Vec<f64> = w.iter().map(|w| w.temperature(&air) - 273.15).collect();
    let mach: Vec<f64> = w.iter().map(|w| w.mach(&air)).collect();
    let p: Vec<f64> = w.iter().map(|w| w.p).collect();
    let schlieren = e.density_gradient();
    write_patch_csv(
        e,
        &a.out.join("symmetry.csv"),
        &["domain/y-"],
        &[&mach, &t_c, &p, &schlieren],
    );
    write_patch_csv(e, &a.out.join("surface.csv"), &PARTS, &[&mach, &t_c, &p, &schlieren]);
    if last {
        let rho: Vec<f64> = w.iter().map(|w| w.rho).collect();
        let u: Vec<V3> = w.iter().map(|w| w.u).collect();
        write_vtu(
            &a.out.join("santa.vtu"),
            &e.mesh.mesh,
            &[
                CellField::Scalar("pressure_Pa", &p),
                CellField::Scalar("density", &rho),
                CellField::Scalar("temperature_C", &t_c),
                CellField::Scalar("mach", &mach),
                CellField::Scalar("schlieren", &schlieren),
                CellField::Vector("velocity", &u),
            ],
        )
        .unwrap();
    }
}

/// Area-weighted mean and the hottest cell temperature on the nose, K.
fn nose_temperature(e: &Euler) -> (f64, f64) {
    let Some(patch) = e.mesh.mesh.patch("Nose") else {
        return (f64::NAN, f64::NAN);
    };
    let (sf, own) = (e.mesh.mesh.face_areas(), e.mesh.mesh.owner());
    let (mut sum, mut area, mut peak) = (0.0, 0.0, 0.0f64);
    for f in patch.faces() {
        let t = e.prim(own[f]).temperature(&e.gas);
        let a = fluidcraft_mesh::geom::norm(sf[f]);
        sum += t * a;
        area += a;
        peak = peak.max(t);
    }
    (sum / area, peak)
}

/// One line per boundary face of the patches: patch, the face's points (x y z ...), then the
/// values of the cell behind it.
fn write_patch_csv(e: &Euler, path: &std::path::Path, patches: &[&str], values: &[&Vec<f64>]) {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    writeln!(w, "patch,mach,temperature_C,pressure_Pa,schlieren,points").unwrap();
    let m = &e.mesh.mesh;
    for name in patches {
        let Some(p) = m.patch(name) else { continue };
        for f in p.faces() {
            let c = m.owner()[f];
            let pts: Vec<String> = m
                .face(f)
                .iter()
                .map(|&i| m.points()[i])
                .map(|q| format!("{:.5} {:.5} {:.5}", q[0], q[1], q[2]))
                .collect();
            writeln!(
                w,
                "{name},{:.5},{:.3},{:.1},{:.5e},{}",
                values[0][c],
                values[1][c],
                values[2][c],
                values[3][c],
                pts.join(" ")
            )
            .unwrap();
        }
    }
}

fn write_binary_stl(path: &std::path::Path, name: &str, tris: &[[V3; 3]]) {
    use fluidcraft_mesh::geom::{cross, norm, sub};
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    let mut header = [b' '; 80];
    let title = format!("FluidCraft santa example: {name}");
    header[..title.len()].copy_from_slice(title.as_bytes());
    w.write_all(&header).unwrap();
    w.write_all(&(tris.len() as u32).to_le_bytes()).unwrap();
    for t in tris {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let l = norm(n).max(1e-300);
        for v in [[n[0] / l, n[1] / l, n[2] / l], t[0], t[1], t[2]] {
            for x in v {
                w.write_all(&(x as f32).to_le_bytes()).unwrap();
            }
        }
        w.write_all(&[0, 0]).unwrap();
    }
}
