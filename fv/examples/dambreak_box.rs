// SPDX-License-Identifier: AGPL-3.0-or-later
//! 3D dam break against a box: the MARIN "green water" experiment (Kleefsman et al. 2005,
//! J. Comput. Phys. 206, 363-393; ComFLOW's page www.math.rug.nl/~veldman/comflow/dambreak.html,
//! SPHERIC benchmark test 2).
//!
//! A tank of 3.22 m x 1 m x 1 m with an open roof; a door at x = 3.22 - 1.228 m holds back
//! 1.228 m x 1 m x 0.55 m of water at the +x end. The door is pulled up almost instantly, the
//! water runs toward -x and hits a box (0.161 m long in x, 0.403 m wide, 0.161 m high) that
//! stands on the floor with its front face at x = 0.8305 m (the frame of the ComFLOW page:
//! y from -0.5 to 0.5, the box centred in y). The measurements: the water height at four
//! vertical probes, the pressure at eight sensors on the box (four on the front, four on the
//! top) and the force on the box.
//!
//! ```text
//! cargo run --release -p fluidcraft-fv --example dambreak_box -- [--h 0.02] [--t-end 3]
//!     [--out dambreak-out] [--slip] [--mesh-only] [--gpu] [--sst] [--layers 0.004] [--floor-only]
//! ```
//!
//! `<out>/history_h<mm>.csv`: t, water height H1..H4 (m), pressure P1..P8 (kPa), the
//! force on the box Fx, Fz (N) and the water volume error (the solver's monitor, which counts what has left through the open top).

use fluidcraft_fv::auto_mesh::summary;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, OctreeSpec, RefinementBox, Surface};
use fluidcraft_mesh::V3;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

const LX: f64 = 3.22;
const HALF_Y: f64 = 0.5;
const LZ: f64 = 1.0;
const COLUMN_X: f64 = LX - 1.228;
const COLUMN_H: f64 = 0.55;
const BOX_MIN: V3 = [0.6695, -0.2015, 0.0];
const BOX_MAX: V3 = [0.8305, 0.2015, 0.161];

/// Wave probes H1..H4 (x, y): the positions of SPHERIC test 2 figure 6 (0.496, 0.992, 1.488 m from the
/// wall behind the box, H4 in the reservoir), numbered as the data file has them: H1 is the one nearest the
/// door (the data show it wet first, at 0.25 s), H3 the one behind the box.
const PROBES_H: [(f64, f64); 4] = [(1.488, 0.0), (0.992, 0.0), (0.496, 0.0), (2.638, 0.0)];
/// A box face belongs to a sensor only if it lies on the same side of the box: the sensors P1-P4
/// sit on the front (x = 0.8305), P5-P8 on the top (z = 0.161). Without this the average at the
/// edge, where the front and top faces are within 1.5 cells of each other, mixes the two.
fn on_same_side(face: &V3, sensor: V3) -> bool {
    const TOL: f64 = 2e-3;
    if (sensor[2] - 0.161).abs() < 1e-9 {
        (face[2] - 0.161).abs() < TOL
    } else {
        (face[0] - sensor[0]).abs() < TOL
    }
}

/// Pressure sensors P1..P4 on the front of the box (z = 21, 61, 101, 141 mm) and P5..P8 on the top
/// (21, 61, 101, 141 mm behind the front edge), SPHERIC test 2 figure 7; y as the ComFLOW page.
const SENSORS: [V3; 8] = [
    [0.8305, -0.026, 0.021],
    [0.8305, -0.026, 0.061],
    [0.8305, -0.026, 0.101],
    [0.8305, -0.026, 0.141],
    [0.8305 - 0.021, 0.026, 0.161],
    [0.8305 - 0.061, 0.026, 0.161],
    [0.8305 - 0.101, 0.026, 0.161],
    [0.8305 - 0.141, 0.026, 0.161],
];

fn box_surface() -> Vec<[V3; 3]> {
    let (a, b) = (BOX_MIN, BOX_MAX);
    let p = |i: usize, j: usize, k: usize| -> V3 {
        [
            if i == 0 { a[0] } else { b[0] },
            if j == 0 { a[1] } else { b[1] },
            if k == 0 { a[2] } else { b[2] },
        ]
    };
    // six quads, outward normals
    let quads: [[V3; 4]; 6] = [
        [p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)], // x-
        [p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)], // x+
        [p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)], // y-
        [p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)], // y+
        [p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)], // z-
        [p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)], // z+
    ];
    quads
        .iter()
        .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
        .collect()
}

pub struct Args {
    pub h: f64,
    pub t_end: f64,
    pub out: PathBuf,
    pub noslip: bool,
    pub mesh_only: bool,
    /// Run the steps on the GPU (cargo feature `gpu`), 64-bit numbers; the outputs are written every millisecond.
    pub gpu: bool,
    /// Thin cells along the floor and the box, the first so thick (m).
    pub layers: Option<f64>,
    /// The thin cells along the floor only, not along the box.
    pub floor_only: bool,
    /// The k-ω SST turbulence model, with walls for every y+ (laminar without).
    pub sst: bool,
}

pub fn args() -> Args {
    let mut a = Args {
        h: 0.02,
        t_end: 3.0,
        out: PathBuf::from("dambreak-out"),
        noslip: true,
        mesh_only: false,
        gpu: false,
        layers: None,
        floor_only: false,
        sst: false,
    };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        match v[i].as_str() {
            "--h" => {
                a.h = v[i + 1].parse().expect("--h");
                i += 1;
            }
            "--t-end" => {
                a.t_end = v[i + 1].parse().expect("--t-end");
                i += 1;
            }
            "--out" => {
                a.out = PathBuf::from(&v[i + 1]);
                i += 1;
            }
            "--slip" => a.noslip = false,
            "--noslip" => a.noslip = true,
            "--mesh-only" => a.mesh_only = true,
            "--gpu" => a.gpu = true,
            "--sst" => a.sst = true,
            "--floor-only" => a.floor_only = true,
            "--layers" => {
                a.layers = Some(v[i + 1].parse().expect("--layers"));
                i += 1;
            }
            o => panic!("unknown argument {o}"),
        }
        i += 1;
    }
    a
}

/// The case on the GPU (`GpuTwoPhase`, 64-bit numbers) with the calls the time loop makes. Without the cargo feature
/// `gpu` there is no device and `open` says so.
#[cfg(feature = "gpu")]
mod device {
    use fluidcraft_fv::gpu::{self, GpuTwoPhase, Precision};
    use fluidcraft_fv::vof::TwoPhase;

    pub struct Device(GpuTwoPhase);

    impl Device {
        pub fn open(s: &TwoPhase, force: &[String]) -> Result<Device, String> {
            let blockers = s.gpu_blockers();
            if !blockers.is_empty() {
                return Err(format!("the device does not have: {}", blockers.join("; ")));
            }
            let ctx = gpu::context().map_err(|e| format!("no GPU: {e}"))?;
            if !ctx.supports(Precision::F64) {
                return Err(format!("{} has no 64-bit floats in shaders", ctx.adapter_name));
            }
            let mut g = GpuTwoPhase::new(&ctx, s, Precision::F64)?;
            g.set_force_patches(force)?;
            Ok(Device(g))
        }
        pub fn time(&self) -> f64 {
            self.0.time()
        }
        /// A step of at most `max_dt` that keeps the Courant numbers; sets the alpha sub-steps; returns dt.
        pub fn choose_dt(&mut self, max_dt: f64) -> Result<f64, String> {
            let dt = self.0.stable_dt(0.4, 0.25, max_dt)?;
            self.0.settings.alpha_substeps = self.0.auto_alpha_substeps(dt, 0.25, 8)?;
            Ok(dt)
        }
        pub fn step(&mut self, dt: f64) -> Result<(), String> {
            self.0.try_step(dt).map(|_| ())
        }
        pub fn mass_error(&self) -> f64 {
            self.0.mass_error()
        }
        pub fn wall_force(&self) -> Result<[f64; 3], String> {
            self.0.wall_force()
        }
        pub fn to_host(&self, s: &mut TwoPhase) -> Result<(), String> {
            self.0.to_host(s)
        }
    }
}

#[cfg(not(feature = "gpu"))]
mod device {
    use fluidcraft_fv::vof::TwoPhase;

    /// No device in this build: there is no value of this type.
    #[allow(dead_code)]
    pub struct Device(pub String);

    impl Device {
        pub fn open(_: &TwoPhase, _: &[String]) -> Result<Device, String> {
            Err("this build has no GPU support: build with --features gpu".into())
        }
        pub fn time(&self) -> f64 {
            0.0
        }
        pub fn choose_dt(&mut self, _: f64) -> Result<f64, String> {
            unreachable!()
        }
        pub fn step(&mut self, _: f64) -> Result<(), String> {
            unreachable!()
        }
        pub fn mass_error(&self) -> f64 {
            0.0
        }
        pub fn wall_force(&self) -> Result<[f64; 3], String> {
            unreachable!()
        }
        pub fn to_host(&self, _: &mut TwoPhase) -> Result<(), String> {
            unreachable!()
        }
    }
}

fn main() {
    println!(
        "{}",
        fluidcraft_fv::cores::describe_global(fluidcraft_fv::cores::configure_global())
    );
    simulate(&args());
}

/// Build the tank, run it to `a.t_end` and write `<out>/history_h<mm>.csv`.
pub fn simulate(a: &Args) {
    std::fs::create_dir_all(&a.out).unwrap();
    let t0 = Instant::now();
    let h = a.h;
    let body = box_surface();

    // Mesh: h in the water's path and round the box, 2h above, 4h in the far reservoir.
    let spec = OctreeSpec {
        surfaces: vec![Surface {
            name: "box".into(),
            triangles: body.clone(),
            size: Some(0.5 * h),
            remove_inside: true,
        }],
        boxes: vec![
            RefinementBox {
                min: [0.0, -HALF_Y, 0.0],
                max: [2.0, HALF_Y, 0.35],
                size: h,
            },
            RefinementBox {
                min: [0.3, -0.45, 0.0],
                max: [1.2, 0.45, 0.45],
                size: 0.5 * h,
            },
            RefinementBox {
                min: [0.0, -HALF_Y, 0.0],
                max: [LX, HALF_Y, 0.8],
                size: 2.0 * h,
            },
        ],
        buffer_layers: 2,
        ..OctreeSpec::new([0.0, -HALF_Y, 0.0], [LX, HALF_Y, LZ], 8.0 * h)
    };
    let mut oct = generate(&spec).expect("octree mesh");
    for w in &oct.warnings {
        println!("  warning: {w}");
    }
    let snap = fluidcraft_mesh::snap::snap(&mut oct.mesh, &[("box", body.as_slice())], 3);
    println!("snap: {snap:?}");
    let mesh = match a.layers {
        None => oct.mesh,
        Some(first) => {
            // each 1.4 times the one before it, up to half a cell beside the box
            let count = (1.0 + (0.25 * h * 0.4 / first)).log(1.4).floor().max(1.0) as usize;
            let on = if a.floor_only { vec!["domain/z-".into()] } else { vec!["box".into(), "domain/z-".into()] };
            let spec = LayerSpec::new(on, count, first, 1.4);
            let (mesh, report) = add_layers(&oct.mesh, &spec).expect("layers");
            println!("layers: {report:?}");
            mesh
        }
    };
    println!(
        "mesh: {} cells, {:?}; patches {:?}; {:.1} s",
        mesh.n_cells(),
        summary(&mesh),
        mesh.patches().iter().map(|p| (&p.name, p.len)).collect::<Vec<_>>(),
        t0.elapsed().as_secs_f64()
    );
    if a.mesh_only {
        return;
    }
    let cells = mesh.n_cells();
    let wall = |a: &Args| {
        if a.noslip {
            FreeSurfaceBc::Wall([0.0; 3])
        } else {
            FreeSurfaceBc::Slip
        }
    };
    let bcs = [
        ("domain/x-", wall(a)),
        ("domain/x+", wall(a)),
        ("domain/y-", wall(a)),
        ("domain/y+", wall(a)),
        ("domain/z-", wall(a)),
        ("domain/z+", FreeSurfaceBc::Atmosphere(0.0)),
        ("box", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut settings = Settings {
        gravity: [0.0, 0.0, -9.81],
        non_orth_correctors: 1,
        ..Default::default()
    };
    settings.phases.rho_water = 998.0;
    let s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).expect("solver");
    let control = TimeStepControl {
        max_courant: 0.4,
        max_interface_courant: 0.25,
        max_dt: 5e-3,
        max_growth: 1.2,
        max_alpha_substeps: 8,
    };
    let mut run = FreeSurfaceRun::new(s, control);
    run.solver.set_water(|x| x[0] > COLUMN_X && x[2] < COLUMN_H);
    if a.sst {
        // the water starts at rest: next to nothing to begin with, and the flow feeds it
        let still = Inflow::from_intensity(1.0, 0.01, 1.0, 1e-6);
        run.solver.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, still, &[]).expect("turbulence");
    }
    println!(
        "water volume {:.5} m³ (exact {:.5})",
        run.solver.water_volume(),
        1.228 * 1.0 * COLUMN_H
    );

    // Wave probes: the cells whose x-y footprint holds (x, y), the height is the sum of alpha dz.
    let pts = run.solver.m.mesh.points().to_vec();
    let probes_h: Vec<Vec<(usize, f64)>> = {
        let mesh = &run.solver.m.mesh;
        PROBES_H
            .iter()
            .map(|&(x, y)| {
                (0..cells)
                    .filter_map(|c| {
                        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
                        for p in mesh.cell_points(c) {
                            for k in 0..3 {
                                lo[k] = lo[k].min(pts[p][k]);
                                hi[k] = hi[k].max(pts[p][k]);
                            }
                        }
                        let (px, py) = (x + 1e-4, y + 1e-4);
                        (px >= lo[0] && px < hi[0] && py >= lo[1] && py < hi[1]).then_some((c, hi[2] - lo[2]))
                    })
                    .collect()
            })
            .collect()
    };
    println!(
        "wave probes: {:?} cells",
        probes_h.iter().map(|c| c.len()).collect::<Vec<_>>()
    );
    // Pressure sensors: faces of the box within 1.5 h of the sensor, projected onto the box.
    let faces0: Vec<V3> = run.solver.patch_pressure("box").into_iter().map(|(x, _)| x).collect();
    let probes_p: Vec<Vec<(usize, f64)>> = SENSORS
        .iter()
        .map(|p| {
            let q: V3 = *p;
            let dist = |c: &V3| ((c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2) + (c[2] - q[2]).powi(2)).sqrt();
            let mut near: Vec<(usize, f64)> = faces0
                .iter()
                .enumerate()
                .map(|(i, c)| (i, dist(c)))
                .filter(|&(i, d)| d < 1.5 * h && on_same_side(&faces0[i], q))
                .collect();
            if near.is_empty() {
                near.push(
                    faces0
                        .iter()
                        .enumerate()
                        .filter(|&(_, c)| on_same_side(c, q))
                        .map(|(i, c)| (i, dist(c)))
                        .min_by(|a, b| a.1.total_cmp(&b.1))
                        .unwrap(),
                );
            }
            let w: f64 = near.iter().map(|&(_, d)| 1.0 / (d + 0.1 * h)).sum();
            near.into_iter().map(|(i, d)| (i, 1.0 / (d + 0.1 * h) / w)).collect()
        })
        .collect();

    println!("sensor faces: {:?}", probes_p.iter().map(|p| p.len()).collect::<Vec<_>>());
    let name = format!("history_h{:.1}.csv", h * 1e3);
    let mut out = std::io::BufWriter::new(std::fs::File::create(a.out.join(&name)).unwrap());
    writeln!(out, "# dam break with box, h = {h} m, {cells} cells").unwrap();
    writeln!(out, "t,H1,H2,H3,H4,P1,P2,P3,P4,P5,P6,P7,P8,Fx,Fz,mass_error").unwrap();
    let mut dt: f64 = 1e-4;
    let (mut steps, mut last_print) = (0usize, Instant::now());
    let box_patch = vec!["box".to_string()];
    let mut dev = if a.gpu {
        match device::Device::open(&run.solver, &box_patch) {
            Ok(d) => {
                println!("steps on the GPU (64-bit numbers); outputs every millisecond");
                Some(d)
            }
            Err(e) => {
                println!("no GPU for this run ({e}); the steps run on the CPU");
                None
            }
        }
    } else {
        None
    };
    let mut next_sample = 0.0;
    loop {
        let now = dev.as_ref().map_or(run.solver.time, |d| d.time());
        if now >= a.t_end {
            break;
        }
        let cap = (dt * 1.2).min(a.t_end - now).clamp(1e-9, 5e-3);
        let mut gpu_force = [0.0; 3];
        match dev.as_mut() {
            Some(d) => {
                dt = d.choose_dt(cap).expect("device time step");
                d.step(dt).expect("device step");
                steps += 1;
                if d.time() < next_sample && d.time() < a.t_end {
                    continue;
                }
                next_sample = d.time() + 1e-3;
                d.to_host(&mut run.solver).expect("read back");
                gpu_force = d.wall_force().expect("force");
            }
            None => {
                dt = run.solver.stable_dt(0.4, 0.25, cap);
                run.solver.settings.alpha_substeps = run.solver.auto_alpha_substeps(dt, 0.25, 8);
                run.solver.step(dt);
                steps += 1;
            }
        }
        let time = run.solver.time;
        let mass_error = dev.as_ref().map_or_else(|| run.solver.mass_error(), |d| d.mass_error());
        let hs: Vec<f64> = probes_h
            .iter()
            .map(|cs| cs.iter().map(|&(c, dz)| run.solver.alpha.cells[c] * dz).sum::<f64>())
            .collect();
        let p: Vec<f64> = run.solver.patch_pressure("box").into_iter().map(|(_, p)| p).collect();
        let ps: Vec<f64> = probes_p
            .iter()
            .map(|w| w.iter().map(|&(i, f)| f * p[i]).sum::<f64>() / 1e3)
            .collect();
        let f = if dev.is_some() {
            gpu_force
        } else {
            run.wall_force(&box_patch)
        };
        write!(out, "{time:.6e}").unwrap();
        for v in hs.iter().chain(&ps) {
            write!(out, ",{v:.5}").unwrap();
        }
        writeln!(out, ",{:.3},{:.3},{:.3e}", f[0], f[2], mass_error).unwrap();
        assert!(
            run.solver.u[0].cells.iter().all(|v| v.is_finite()),
            "blew up at t = {}",
            time
        );
        if last_print.elapsed().as_secs_f64() > 30.0 || time >= a.t_end {
            last_print = Instant::now();
            out.flush().ok();
            println!(
                "t = {:.3} s, step {steps}, dt {dt:.2e}, H2 {:.3} H4 {:.3}, P1 {:.2} kPa, Fx {:.0} N, mass error {:.1e}, {:.0} s",
                time, hs[1], hs[3], ps[0], f[0], mass_error, t0.elapsed().as_secs_f64()
            );
        }
    }
    out.flush().unwrap();
    println!("wrote {}", a.out.join(&name).display());
}
