// SPDX-License-Identifier: AGPL-3.0-or-later
//! A body floating at rest in still water stays at rest when its heave is released: buoyancy
//! from the VOF pressure balances its weight through the solver contract (`step_coupled`,
//! whole-domain motion). Guards the hydrostatic part of the body loads.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_float -- --nocapture`

use fluidcraft_case::motion::{MotionModel, RigidBodyState};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{Patch, PatchKind, PolyMesh};
use fluidcraft_motion::{v3, CouplingSettings, Dofs, Kinematics, Mat3, SixDof};

/// Half domain x ∈ [0, W], from the bottom y = −D up to the wedge surface y = x tan β, and
/// beyond the wedge's end (y = H) a flat top open to the atmosphere through which the air
/// leaves. The far side is a slip wall, so the water level there rises at exactly V.
fn wedge_mesh(n: usize, deadrise_deg: f64, w: f64, d: f64, h: f64, grading: [f64; 2]) -> FvMesh {
    wedge_mesh_with(n, deadrise_deg, w, d, h, h, grading)
}

/// As [`wedge_mesh`], with the wall ending at height `wall_top` ≤ `h`: beyond it the line of the
/// wedge carries on as an open boundary (the free jet leaving a knuckle) up to the flat top at `h`.
fn wedge_mesh_with(n: usize, deadrise_deg: f64, w: f64, d: f64, h: f64, wall_top: f64, grading: [f64; 2]) -> FvMesh {
    let tb = deadrise_deg.to_radians().tan();
    let block = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 1.0)
        .grading([grading[0], grading[1], 1.0])
        .side(0, "symmetry", PatchKind::Symmetry)
        .side(1, "side", PatchKind::Symmetry)
        .side(2, "bottom", PatchKind::Patch)
        .side(3, "wedge", PatchKind::Wall)
        .build()
        .unwrap();
    let thickness = w / n as f64;
    let pts: Vec<[f64; 3]> = block
        .points()
        .iter()
        .map(|p| {
            let x = p[0] * w;
            let top = (x * tb).min(h);
            [x, -d + p[1] * (top + d), p[2] * thickness]
        })
        .collect();
    // Split the top side into the wedge and the flat open top, ordering its faces by x.
    let ni = block.n_internal_faces();
    let mut faces: Vec<Vec<usize>> = (0..ni).map(|f| block.face(f).to_vec()).collect();
    let mut owner: Vec<usize> = block.owner()[..ni].to_vec();
    let mut patches = Vec::new();
    for p in block.patches() {
        let mut list: Vec<usize> = p.faces().collect();
        let start = faces.len();
        if p.name == "wedge" {
            let xc = |f: usize| block.face(f).iter().map(|&q| pts[q][0]).sum::<f64>() / block.face(f).len() as f64;
            list.sort_by(|&a, &b| xc(a).total_cmp(&xc(b)));
            let k = list.iter().take_while(|&&f| xc(f) * tb < wall_top).count();
            for &f in &list {
                faces.push(block.face(f).to_vec());
                owner.push(block.owner()[f]);
            }
            patches.push(Patch {
                name: "wedge".into(),
                kind: PatchKind::Wall,
                start,
                len: k,
            });
            patches.push(Patch {
                name: "top".into(),
                kind: PatchKind::Patch,
                start: start + k,
                len: list.len() - k,
            });
        } else {
            for &f in &list {
                faces.push(block.face(f).to_vec());
                owner.push(block.owner()[f]);
            }
            patches.push(Patch {
                name: p.name.clone(),
                kind: p.kind,
                start,
                len: list.len(),
            });
        }
    }
    let mesh = PolyMesh::new(pts, faces, owner, block.neighbour().to_vec(), patches).unwrap();
    FvMesh::new(mesh)
}

/// A 30° half wedge floating with its apex `depth` below the still water; returns the
/// largest heave excursion (m), the force balance at the start, the heave at the end and the
/// water volume error (relative).
fn float(
    n: usize,
    level_gravity: bool,
    t_end: f64,
    outer: usize,
    heavier: f64,
    morph: bool,
) -> (f64, f64, f64, f64, f64) {
    let g = 9.80665;
    let (w, d, h) = (0.6, 0.6, 0.25);
    let depth = 0.1;
    let m = wedge_mesh(n, 30.0, w, d, h, [3.0, 0.3]);
    let thickness = {
        let b = m.mesh.bounds();
        b.1[2] - b.0[2]
    };
    let bcs = [
        ("symmetry", FreeSurfaceBc::Slip),
        ("side", FreeSurfaceBc::Slip),
        ("top", FreeSurfaceBc::Atmosphere(0.0)),
        ("bottom", FreeSurfaceBc::Slip),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        gravity: [0.0, -g, 0.0],
        non_orth_correctors: 1,
        level_gravity,
        ..Default::default()
    };
    let mut s = TwoPhase::new(m, &bcs, settings).unwrap();
    s.set_calm_water(depth);
    let rho = settings.phases.rho_water;
    let control = TimeStepControl {
        max_courant: 0.4,
        max_interface_courant: 0.25,
        max_dt: 1e-3,
        max_growth: 1.2,
        max_alpha_substeps: 1,
    };
    let run = FreeSurfaceRun::new(s, control);
    let mut run = if morph {
        run.with_body_morphing(RigidBodyState::default(), vec!["wedge".into()], 0.05, 0.4)
    } else {
        run.with_whole_domain_motion(RigidBodyState::default(), vec!["wedge".into()])
    };
    // submerged half triangle: depth / tan β wide, depth deep
    let area = 0.5 * depth / 30f64.to_radians().tan() * depth;
    let mass = rho * area * thickness * heavier;
    let fy0 = run.wall_force(&["wedge".to_string()])[1];
    let mut body = SixDof::new(mass, Mat3::diag(v3(mass, mass, mass)), Kinematics::default())
        .with_gravity(v3(0.0, -g, 0.0))
        .with_dofs(Dofs {
            sway: true,
            ..Dofs::NONE
        })
        .with_coupling(CouplingSettings::default());
    let mut dt: f64 = 1e-4;
    let mut worst: f64 = 0.0;
    while run.solver.time < t_end {
        dt = run.solver.stable_dt(0.4, 0.25, (dt * 1.2).min(1e-3));
        step_coupled(&mut run, &mut [&mut body as &mut dyn MotionModel], dt, outer, 1e-7).unwrap();
        worst = worst.max(body.committed().pos.y.abs());
    }
    (worst, fy0, mass * g, body.committed().pos.y, run.solver.mass_error())
}

#[test]
fn floating_wedge_stays_at_rest() {
    for lg in [true, false] {
        let (worst, fy, weight, _, _) = float(40, lg, 0.3, 10, 1.0, true);
        println!(
            "level_gravity {lg}: buoyancy at start {fy:.3} N vs weight {weight:.3} N, largest heave {:.2} mm",
            1e3 * worst
        );
        assert!((fy / weight - 1.0).abs() < 0.02, "buoyancy {fy} N, weight {weight} N");
        assert!(worst < 3e-3, "the floating wedge moved {:.1} mm", 1e3 * worst);
    }
}

#[test]
fn heavier_wedge_settles_deeper() {
    // 10 % heavier than the water it displaces at the start: it sinks until the wetted
    // triangle (∝ depth²) carries it, by 0.1 (√1.1 − 1) = 4.9 mm, and swings about that place. The tank
    // stays where it is, whether the mesh is squeezed between the wedge and the tank or goes with the wedge
    // as a whole. (The tank's bottom went along once, took the water with it, and the wedge kept sinking.)
    let expect = -0.1 * (1.1f64.sqrt() - 1.0);
    let [squeezed, whole] = [true, false].map(|morph| {
        let (worst, _, _, end, mass) = float(40, true, 0.6, 10, 1.1, morph);
        println!(
            "{}: heave at the end {:.2} mm (static {:.2} mm), largest {:.2} mm, water volume error {mass:.1e}",
            if morph { "morphing" } else { "whole domain" },
            1e3 * end,
            1e3 * expect,
            1e3 * worst
        );
        // The deforming cells change volume; α V is carried, so no water is made or lost.
        assert!(mass.abs() < 1e-9, "water volume error {mass:.2e}");
        assert!(worst < 3.0 * expect.abs(), "sank {:.1} mm", 1e3 * worst);
        assert!((end - expect).abs() < 0.5 * expect.abs(), "ended at {:.2} mm", 1e3 * end);
        (worst, end)
    });
    // How far it swings past that place comes out 5 % larger or smaller on these cells of 15 mm with whatever moves the surface a little, the depth at the
    // start by 2 % for one. So the two are 0.57 mm apart here, and 0.10 mm on cells half as large; at the end 0.17 and 0.04 mm.
    assert!((squeezed.0 - whole.0).abs() < 0.15 * expect.abs(), "largest {:.2} and {:.2} mm", 1e3 * squeezed.0, 1e3 * whole.0);
    assert!((squeezed.1 - whole.1).abs() < 0.08 * expect.abs(), "ended at {:.2} and {:.2} mm", 1e3 * squeezed.1, 1e3 * whole.1);
}

/// Still water stays still while the mesh goes with a body that comes down towards it and turns: the tank's floor
/// and sides do not go along. A floor that does draws all the water down after it.
#[test]
fn a_tank_stays_where_it_is_when_the_mesh_goes_with_a_body() {
    let bcs = [
        ("symmetry", FreeSurfaceBc::Slip),
        ("side", FreeSurfaceBc::Slip),
        ("top", FreeSurfaceBc::Atmosphere(0.0)),
        ("bottom", FreeSurfaceBc::Slip),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let settings = Settings { gravity: [0.0, -9.80665, 0.0], ..Default::default() };
    let mut s = TwoPhase::new(wedge_mesh(24, 30.0, 0.6, 0.6, 0.25, [1.0, 1.0]), &bcs, settings).unwrap();
    s.set_calm_water(-0.25);
    let mut run = FreeSurfaceRun::new(s, TimeStepControl::default()).with_whole_domain_motion(RigidBodyState::default(), vec!["wedge".into()]);
    let (dt, speed, turn) = (2e-3, 0.5, 0.5);
    let mut fastest: f64 = 0.0;
    for k in 1..=50 {
        let t = k as f64 * dt;
        let half = 0.5 * turn * t;
        let state =
            RigidBodyState { pos: [0.0, -speed * t, 0.0], quat: [half.cos(), 0.0, 0.0, half.sin()], vel: [0.0, -speed, 0.0], omega: [0.0, 0.0, turn], ..Default::default() };
        run.begin_step(dt).unwrap();
        for _ in 0..2 {
            run.outer_iter(&[state]).unwrap();
        }
        run.end_step().unwrap();
        let s = &run.solver;
        let of = |c: usize| (s.u[0].cells[c].powi(2) + s.u[1].cells[c].powi(2)).sqrt();
        // 0.1 m under the surface, away from the air that the wedge pushes along it
        fastest = (0..s.m.n_cells()).filter(|&c| s.m.mesh.cell_centres()[c][1] < -0.35).map(of).fold(fastest, f64::max);
    }
    println!("the wedge comes down at {speed} m/s and turns: the water moves at {fastest:.1e} m/s at the most, water volume error {:.1e}", run.solver.mass_error());
    assert!(fastest < 5e-3, "the water moves at {fastest} m/s");
    assert!(run.solver.mass_error().abs() < 1e-9, "water volume error {:.1e}", run.solver.mass_error());
}

#[test]
fn level_gravity_run_gives_the_same_bits_on_any_thread_count() {
    // 3600 cells: past the parallel loops' minimum length, so the cut-level and gradient loops
    // really split between threads.
    let go = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| float(60, true, 0.03, 4, 1.1, true))
    };
    let (a, b) = (go(1), go(3));
    println!("1 thread {a:?}, 3 threads {b:?}");
    let bits = |r: (f64, f64, f64, f64, f64)| [r.0, r.1, r.2, r.3, r.4].map(f64::to_bits);
    assert_eq!(bits(a), bits(b), "the result depends on the thread count");
}
