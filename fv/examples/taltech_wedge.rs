// SPDX-License-Identifier: AGPL-3.0-or-later
//! TalTech wedge free-fall slamming in 3D (validation case `vof-taltech-wedge`, step L2 of the
//! lifeboat ladder).
//!
//! The 1.5 m long, 0.94 m wide aluminium wedge of the TalTech drop tests (doi
//! 10.48726/j0mys-2dr75, CC BY 4.0) enters calm water along the measured drop speed. Its
//! deadrise grows linearly from 20° at one end to 30° at the other; vertical sides rise from
//! the chine to the deck 0.45 m above the keel. The 2D sections of `fv/tests/vof_wedge.rs`
//! match the measured peak next to the keel but give 1.3–5 × the pressure farther out and
//! 2.5 × the total force; this run shows how much of that is the 3D escape of the water along
//! the length and round the ends.
//!
//! Earth frame as the 2D sections: half the wedge (the centre plane is a symmetry plane) in an
//! octree mesh that moves down with it along the measured speed into water at rest, no gravity.
//! The bottom is built from the dimensions checked against the dataset's IGES model: straight
//! sections from the keel to the chine 0.4698 m out, the chine 0.171 m above the keel at the
//! 20° end and 0.2713 m at the 30° end. Sensors P1–P4 sit on the 27° section 1.0 m from the
//! 20° end, P5–P8 on the 23.5° section 0.5 m from it, 83.3 mm apart along the bottom.
//!
//! ```text
//! cargo run --release -p fluidcraft-fv --example taltech_wedge -- [--run m1_H100] [--h 0.0125]
//!     [--t-end 0.03] [--out taltech-out] [--free <kg>] [--gap <m>, default 2h] [--mesh-only]
//! ```
//!
//! By default the wedge follows the measured drop speed. `--free <kg>` lets it fall freely in
//! heave instead (6-DOF, implicit coupling), at the measured impact speed and with the given
//! drop mass (55 or 82.5 kg in the tests; no rail friction): the speed it loses then shows
//! whether the computed load and the measured deceleration agree.
//!
//! `<out>/history_<run>_h<mm>.csv` gets, every step: t, drop speed, depth of the keel, the
//! pressure at P1–P8 (kPa) and the vertical force on the whole wedge (N, both halves).

use fluidcraft_case::motion::{MotionModel, RigidBodyState};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::auto_mesh::summary;
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::octree::{generate, OctreeSpec, RefinementBox, Surface};
use fluidcraft_mesh::V3;
use fluidcraft_motion::{v3, CouplingSettings, Dofs, Mat3, MotionRow, Prescribed, PrescribedBody, SixDof};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

const LENGTH: f64 = 1.5;
const HALF_BEAM: f64 = 0.4698;
const DECK: f64 = 0.45;
/// Sensor spacing along the bottom from the keel.
const PITCH: f64 = 0.0833;

/// Chine height above the keel at `x` from the 20° end.
fn chine(x: f64) -> f64 {
    0.171 + (0.2713 - 0.171) * x / LENGTH
}

/// The closed wedge surface: x along the length (0 at the 20° end), y across, z up from the keel.
fn wedge_surface(nx: usize, nb: usize, ns: usize) -> Vec<[V3; 3]> {
    // one cross-section loop per station, the same number of points on each, anticlockwise
    // seen from +x: keel, bottom out to the chine at +y, side up, deck across, down the -y side,
    // bottom back to the keel
    let ring = |x: f64| -> Vec<V3> {
        let h = chine(x);
        let mut r = Vec::new();
        for i in 0..nb {
            let f = i as f64 / nb as f64;
            r.push([x, f * HALF_BEAM, f * h]);
        }
        for i in 0..ns {
            let f = i as f64 / ns as f64;
            r.push([x, HALF_BEAM, h + f * (DECK - h)]);
        }
        for i in 0..2 * nb {
            let f = i as f64 / (2 * nb) as f64;
            r.push([x, HALF_BEAM * (1.0 - 2.0 * f), DECK]);
        }
        for i in 0..ns {
            let f = i as f64 / ns as f64;
            r.push([x, -HALF_BEAM, DECK - f * (DECK - h)]);
        }
        for i in 0..nb {
            let f = i as f64 / nb as f64;
            r.push([x, -HALF_BEAM * (1.0 - f), h * (1.0 - f)]);
        }
        r
    };
    let rings: Vec<Vec<V3>> = (0..=nx).map(|i| ring(LENGTH * i as f64 / nx as f64)).collect();
    let n = rings[0].len();
    let mut tris = Vec::new();
    for w in rings.windows(2) {
        let (a, b) = (&w[0], &w[1]);
        for j in 0..n {
            let k = (j + 1) % n;
            // outward normals: the ring runs anticlockwise about +x
            tris.push([a[j], b[k], b[j]]);
            tris.push([a[j], a[k], b[k]]);
        }
    }
    // end caps: the section is convex, so a fan from its centre closes it
    for (r, outward_x) in [(&rings[0], -1.0), (&rings[nx], 1.0)] {
        let c = [r[0][0], 0.0, 0.5 * DECK];
        for j in 0..n {
            let k = (j + 1) % n;
            if outward_x > 0.0 {
                tris.push([c, r[j], r[k]]);
            } else {
                tris.push([c, r[k], r[j]]);
            }
        }
    }
    tris
}

fn enclosed_volume(tris: &[[V3; 3]]) -> f64 {
    tris.iter()
        .map(|[a, b, c]| {
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

/// Sensor positions on the body: P1–P4 on the 27° section, P5–P8 on the 23.5° one.
fn sensors() -> [V3; 8] {
    let mut out = [[0.0; 3]; 8];
    for (sec, x) in [1.0, 0.5].into_iter().enumerate() {
        let beta = (chine(x) / HALF_BEAM).atan();
        for k in 0..4 {
            let s = PITCH * (k + 1) as f64;
            out[4 * sec + k] = [x, s * beta.cos(), s * beta.sin()];
        }
    }
    out
}

struct Args {
    run: String,
    h: f64,
    t_end: f64,
    out: PathBuf,
    free: Option<f64>,
    gap: Option<f64>,
    mesh_only: bool,
}

fn args() -> Args {
    let mut a = Args {
        run: "m1_H100".into(),
        h: 0.0125,
        t_end: 0.03,
        out: PathBuf::from("taltech-out"),
        free: None,
        gap: None,
        mesh_only: false,
    };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        match v[i].as_str() {
            "--run" => {
                a.run = v[i + 1].clone();
                i += 1;
            }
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
            "--free" => {
                a.free = Some(v[i + 1].parse().expect("--free"));
                i += 1;
            }
            "--gap" => {
                a.gap = Some(v[i + 1].parse().expect("--gap"));
                i += 1;
            }
            "--mesh-only" => a.mesh_only = true,
            o => panic!("unknown argument {o}"),
        }
        i += 1;
    }
    a
}

/// Measured drop speed (m/s, down positive) against time from impact.
fn measured_speed(run: &str) -> Vec<(f64, f64)> {
    let path = format!(
        "{}/../validation/vof-taltech-wedge/run_{run}.csv",
        env!("CARGO_MANIFEST_DIR")
    );
    // without the repository (the Windows package): the file of the same name in the working folder
    let path = if std::path::Path::new(&path).exists() { path } else { format!("run_{run}.csv") };
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    text.lines()
        .skip(1)
        .map(|l| {
            let mut it = l.split(',').map(|x| x.parse::<f64>().unwrap());
            (it.next().unwrap(), it.next().unwrap())
        })
        .collect()
}

fn interp(table: &[(f64, f64)], x: f64) -> f64 {
    if x <= table[0].0 {
        return table[0].1;
    }
    for w in table.windows(2) {
        if x <= w[1].0 {
            return w[0].1 + (w[1].1 - w[0].1) * (x - w[0].0) / (w[1].0 - w[0].0);
        }
    }
    table.last().unwrap().1
}

fn main() {
    println!("{}", fluidcraft_fv::cores::describe_global(fluidcraft_fv::cores::configure_global()));
    let a = args();
    std::fs::create_dir_all(&a.out).unwrap();
    let t0 = Instant::now();
    let h = a.h;

    // 1. Body: the closed wedge, about 15 mm facets on the bottom.
    let nx = (LENGTH / (0.5 * h)).ceil() as usize;
    let nb = (HALF_BEAM / (0.5 * h)).ceil() as usize;
    let body = wedge_surface(nx, nb, 8);
    println!(
        "wedge: {} triangles, volume {:.4} m³ (0.478 for the closed box less the V below the chines)",
        body.len(),
        enclosed_volume(&body)
    );

    // 2. Mesh: half the wedge (y ≥ 0), 0.75 m of water and air beyond each end, 0.75 m to the
    // side, 1 m deep, the top 0.25 m above the deck. Cells of h on the bottom and in a box that
    // holds the bottom and the spray over the whole entry (the mesh moves down some 0.12 m
    // with the wedge, so the box reaches 0.32 m above the keel), 2h around it.
    let min = [-0.75, 0.0, -1.0];
    let max = [LENGTH + 0.75, HALF_BEAM + 0.75, DECK + 0.25];
    let spec = OctreeSpec {
        surfaces: vec![Surface {
            name: "wedge".into(),
            triangles: body.clone(),
            size: Some(h),
            remove_inside: true,
        }],
        boxes: vec![
            RefinementBox {
                min: [-0.06, 0.0, -0.06],
                max: [LENGTH + 0.06, HALF_BEAM + 0.08, 0.32],
                size: h,
            },
            RefinementBox {
                min: [-0.25, 0.0, -0.25],
                max: [LENGTH + 0.25, HALF_BEAM + 0.3, DECK + 0.05],
                size: 2.0 * h,
            },
        ],
        buffer_layers: 2,
        ..OctreeSpec::new(min, max, 16.0 * h)
    };
    let mut oct = generate(&spec).expect("octree mesh");
    for w in &oct.warnings {
        println!("  warning: {w}");
    }
    let snap = fluidcraft_mesh::snap::snap(&mut oct.mesh, &[("wedge", body.as_slice())], 3);
    println!("snap: {snap:?}");
    let mesh = oct.mesh;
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

    // 3. Solver: water at rest below z = 0 (the keel touches it at t = 0), slip walls and
    // symmetry, water may flow in at the bottom, open air at the top. Fresh water at 17 °C.
    let bcs = [
        ("domain/x-", FreeSurfaceBc::Slip),
        ("domain/x+", FreeSurfaceBc::Slip),
        ("domain/y-", FreeSurfaceBc::Slip),
        ("domain/y+", FreeSurfaceBc::Slip),
        (
            "domain/z-",
            FreeSurfaceBc::Inlet {
                velocity: [0.0; 3],
                alpha: 1.0,
            },
        ),
        ("domain/z+", FreeSurfaceBc::Atmosphere(0.0)),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut settings = Settings {
        gravity: [0.0; 3],
        non_orth_correctors: 1,
        ..Default::default()
    };
    settings.phases.rho_water = 998.77;
    let speed = measured_speed(&a.run);
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).expect("solver");
    // The keel starts `gap` above the water and reaches it at t = 0 (solver time t_hit). Started
    // touching the water at full speed, the first pressure solution is an impulsive start
    // (−3.5 MN on the 12.5 mm mesh), which in free fall took 0.35 m/s off the speed at once. The
    // gap must hold two cells of air: 10 mm on the 25 mm mesh still lost 0.22 m/s before impact.
    let gap = a.gap.unwrap_or(2.0 * h);
    let t_hit = gap / interp(&speed, 0.0);
    s.set_water(move |x| x[2] < -gap);

    // 4. Motion: the whole mesh follows the measured drop speed.
    let mut rows = Vec::new();
    let (mut z, step) = (0.0, 1e-4);
    let mut t = 0.0;
    while t <= t_hit + a.t_end + 2.0 * step {
        rows.push(MotionRow {
            t,
            pos: v3(0.0, 0.0, z),
            orientation_deg: v3(0.0, 0.0, 0.0),
        });
        z -= 0.5 * step * (interp(&speed, t - t_hit) + interp(&speed, t + step - t_hit));
        t += step;
    }
    // depth of the keel below the still water at solver time `t`
    let depth = |t: f64| -> f64 {
        let i = ((t / step) as usize).min(rows.len() - 2);
        let f = (t - rows[i].t) / step;
        -(rows[i].pos.z + f * (rows[i + 1].pos.z - rows[i].pos.z)) - gap
    };
    let mut prescribed = PrescribedBody::new(
        Prescribed::Table { rows: rows.clone() },
        RigidBodyState::default().into(),
    );
    // free fall: half the drop mass on the half model, heave only, from the impact speed
    // It is released halfway through the gap, from the prescribed motion: the first steps of
    // the moving mesh carry a pressure spike of several MN (the flow taking up the mesh motion),
    // which would otherwise brake the free body before it reaches the water.
    let mut free: Option<SixDof> = None;
    let release = 0.5 * t_hit;
    let control = TimeStepControl {
        max_courant: 0.4,
        max_interface_courant: 0.25,
        max_dt: 1.0,
        max_growth: 1.2,
        max_alpha_substeps: 1,
    };
    let patches = vec!["wedge".to_string()];
    let mut run = FreeSurfaceRun::new(s, control).with_whole_domain_motion(RigidBodyState::default(), patches.clone());

    // 5. Sensors: the wall faces within 1.5 h of each sensor at the start, weighted by inverse
    // distance. The whole mesh moves rigidly, so the same faces stay under the sensor.
    let faces0: Vec<V3> = run.solver.patch_pressure("wedge").into_iter().map(|(x, _)| x).collect();
    let probes: Vec<Vec<(usize, f64)>> = sensors()
        .iter()
        .map(|p| {
            let mut near: Vec<(usize, f64)> = faces0
                .iter()
                .enumerate()
                .map(|(i, c)| {
                    (
                        i,
                        ((c[0] - p[0]).powi(2) + (c[1] - p[1]).powi(2) + (c[2] - p[2]).powi(2)).sqrt(),
                    )
                })
                .filter(|&(_, d)| d < 1.5 * h)
                .collect();
            if near.is_empty() {
                let best = faces0
                    .iter()
                    .enumerate()
                    .map(|(i, c)| {
                        (
                            i,
                            ((c[0] - p[0]).powi(2) + (c[1] - p[1]).powi(2) + (c[2] - p[2]).powi(2)).sqrt(),
                        )
                    })
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                    .unwrap();
                near.push(best);
            }
            let w: f64 = near.iter().map(|&(_, d)| 1.0 / (d + 0.1 * h)).sum();
            near.into_iter().map(|(i, d)| (i, 1.0 / (d + 0.1 * h) / w)).collect()
        })
        .collect();
    for (k, p) in probes.iter().enumerate() {
        println!("P{}: {} faces", k + 1, p.len());
    }

    let name = match a.free {
        Some(m) => format!("history_{}_h{:.1}_free{m}.csv", a.run, h * 1e3),
        None => format!("history_{}_h{:.1}.csv", a.run, h * 1e3),
    };
    let mut out = std::io::BufWriter::new(std::fs::File::create(a.out.join(&name)).unwrap());
    writeln!(out, "# TalTech wedge 3D, run {}, h = {h} m, {cells} cells", a.run).unwrap();
    writeln!(out, "t,speed,depth,P1,P2,P3,P4,P5,P6,P7,P8,Fz").unwrap();
    let mut dt: f64 = 1e-6;
    let mut steps = 0usize;
    let mut last_print = Instant::now();
    while run.solver.time < t_hit + a.t_end {
        dt = run
            .solver
            .stable_dt(0.4, 0.25, (dt * 1.2).min(t_hit + a.t_end - run.solver.time).max(1e-9));
        if let (Some(mass), None) = (a.free, &free) {
            if run.solver.time >= release {
                let start = RigidBodyState {
                    vel: [0.0, 0.0, -interp(&speed, run.solver.time - t_hit)],
                    ..prescribed.state()
                };
                free = Some(
                    SixDof::new(mass / 2.0, Mat3::diag(v3(1.0, 1.0, 1.0)), start.into())
                        .with_dofs(Dofs::heave_only())
                        .with_coupling(CouplingSettings::default()),
                );
            }
        }
        let info = match free.as_mut() {
            Some(b) => step_coupled(&mut run, &mut [b as &mut dyn MotionModel], dt, 30, 1e-12).unwrap(),
            None => step_coupled(&mut run, &mut [&mut prescribed as &mut dyn MotionModel], dt, 2, -1.0).unwrap(),
        };
        steps += 1;
        assert!(
            run.last.max_speed.is_finite() && run.last.max_speed < 300.0,
            "blew up at t = {}: {:?}",
            run.solver.time,
            run.last
        );
        let p: Vec<f64> = run.solver.patch_pressure("wedge").into_iter().map(|(_, p)| p).collect();
        let sensor: Vec<f64> = probes
            .iter()
            .map(|w| w.iter().map(|&(i, f)| f * p[i]).sum::<f64>() / 1e3)
            .collect();
        let f = run.wall_force(&patches);
        let t = run.solver.time - t_hit;
        let (v, d) = match &free {
            Some(b) => {
                let st = b.state();
                (-st.vel[2], -st.pos[2] - gap)
            }
            None => (interp(&speed, t), depth(run.solver.time)),
        };
        write!(out, "{t:.6e},{v:.4},{d:.5}").unwrap();
        for v in &sensor {
            write!(out, ",{v:.4}").unwrap();
        }
        writeln!(out, ",{:.2}", 2.0 * f[2]).unwrap();
        if last_print.elapsed().as_secs_f64() > 30.0 || run.solver.time >= t_hit + a.t_end {
            last_print = Instant::now();
            out.flush().ok();
            println!(
                "t = {:.2} ms, step {steps}, dt {:.2e}, outer {}, Fz {:.0} N, P1 {:.1} P5 {:.1} kPa, mass error {:.1e}, {:.0} s",
                t * 1e3,
                dt,
                info.outer_iters,
                2.0 * f[2],
                sensor[0],
                sensor[4],
                run.solver.mass_error(),
                t0.elapsed().as_secs_f64()
            );
        }
    }
    out.flush().unwrap();
    println!("wrote {}", a.out.join(&name).display());
}
