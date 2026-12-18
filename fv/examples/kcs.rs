// SPDX-License-Identifier: AGPL-3.0-or-later
//! KCS hull resistance in a numerical towing tank (Tokyo 2015 CFD workshop, Case 2.1).
//!
//! The KRISO Container Ship model (scale 1/31.6, Lpp 7.2786 m) is towed at 2.196 m/s
//! (Fr = 0.26) in calm water, free to heave and pitch. Measured (KRISO): C_T = 3.711e-3,
//! sinkage −1.394e-2 m, trim −0.169°. See validation/kcs-resistance/README.md.
//!
//! Hull fixed in a box of water and air that flows past it (the tank moves, not the ship);
//! half the hull, with the centre plane as a symmetry plane. k-ω SST with the all-y+ wall
//! treatment, VOF free surface, 6-DOF heave and pitch released after the flow has built up.
//!
//! ```text
//! cargo run --release -p fluidcraft-fv --example kcs -- --iges KCS_hull_SVA.igs \
//!     [--grid coarse|medium|fine] [--out kcs-out] [--t-end 40] [--release 6] [--fixed] [--mesh-only]
//!     [--checkpoint-every 15] [--keep 2] [--resume [latest|<file>]] [--mixed] [--solver auto|dic|amg]
//!     [--p-tol 1e-12] [--p-reltol 0] [--steps N] [--gpu | --gpu-mixed | --gpu-f32] [--gpu-profile 50]
//! ```
//!
//! `--gpu` (with `--fixed`, and the cargo feature `gpu`: `cargo run --release -p fluidcraft-fv --features gpu
//! --example kcs -- ... --fixed --gpu`) runs every step on the GPU in 64-bit numbers (on the coarse grid and an RTX 4070 Ti
//! it follows the CPU's C_T to 0.2 % after 30 steps at a seventh of the time per step), `--gpu-f32` in 32-bit numbers
//! (about five times faster than 64-bit on such a card, but NOT yet accurate enough for this case: on the coarse grid the
//! Courant number jumps after 8 steps and the time step collapses; the pressure tolerance is at least 2e-6). The case is built as for the
//! CPU, made into a `GpuTwoPhase` once, and the loop calls the device: the time step and the α sub-steps from the Courant
//! numbers it computed in the last step, the inlet ramp, the damping target and the frame acceleration as queued
//! writes, the step, and the force on the hull patches and the Courant number from the step's own read-back; the
//! fields come back to the host only for a VTU file, a restart file and the end (and with `KCS_GPU_DIAG` or
//! `KCS_TRACE` for the diagnostics of the log lines that need them). A case the device does not take (the names are
//! `TwoPhase::gpu_blockers`), a missing adapter, a card without 64-bit floats for `--gpu` or a build without the
//! feature runs on the CPU with the reason printed. The log lines give milliseconds per step; at the end the run
//! prints the time per phase (a step in every `--gpu-profile` steps, 50 by default, 0 = none, is run with each phase
//! waited for) and the host's cost per step (submissions, waits for read-backs, compute passes, dispatches, buffer
//! writes). `--steps N` ends the run after N steps (for timing). `--mixed` and `--solver` are the CPU's.
//!
//! `--gpu-mixed` (`--gpu --gpu-mixed` is the same) is `--gpu` with the mixed-precision pressure solve (`DeviceMethod::PcgAmgMixed`): the state, the matrices, the
//! residuals and the CG recurrences stay in 64-bit numbers (so does every other solve of the step), and only the multigrid
//! cycle that preconditions the p_rgh solves runs in 32-bit numbers, on a 32-bit copy of the matrix and a 32-bit hierarchy
//! (0.65 to 0.75 of the 64-bit hierarchy's memory on the box meshes of `gpu_solve_bench --mixed`, plus the copy of the matrix and a few vectors). The tolerances of the p_rgh solves are the same
//! as with `--gpu`, and so are the host's submissions and waits per step; the end of the run prints the memory of the
//! pressure hierarchy. It needs 64-bit floats like `--gpu` (a card without them takes `--gpu-f32`, in which the cycle is
//! 32-bit as the rest) and excludes `--gpu-f32`. Whether it is faster than `--gpu` on a given card is for a run on the
//! card to say (the solve moves fewer bytes in its cycle, the CG's 64-bit vector work and the conversions stay).
//!
//! `--solver` picks the preconditioner of the pressure solves: `dic` (the diagonal incomplete
//! Cholesky of old), `amg` (aggregation multigrid) or `auto` (the default: AMG from 200 000 cells
//! upwards). The per-step line and the last two columns of `history.csv` give the linear
//! iterations of the p_rgh solves of the step (all outer iterations and correctors) and whether
//! any of them ran out of iterations (1) before reaching its tolerance.
//!
//! The run saves its whole state to `<out>/restart/` every 15 minutes of wall-clock time
//! (`--checkpoint-every <minutes>`, 0 = never) and when it ends, keeping the newest two files
//! (`--keep`). `--resume` continues from the newest file there (or from the file given) with
//! the same other arguments: after a crash or a restarted machine, or with a larger `--t-end`
//! to run a finished run for longer. `history.csv` continues where the saved state was.
//!
//! The hull lines (IGES) are not part of FluidCraft: download them from the workshop page
//! (validation/kcs-resistance/README.md).

use fluidcraft_case::motion::RigidBodyState;
use fluidcraft_case::restart::{self, Autosave, AutosaveSettings, RestartDir};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::auto_mesh::{summary, wall_distance, Flow};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{DampingZone, Phases, Settings};
use fluidcraft_fv::vof::run::{FreeSurfaceRun, TimeStepControl};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::iges;
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, FreeSurfaceBand, OctreeSpec, RefinementBox, Surface};
use fluidcraft_mesh::vtk::{write_vtu, CellField};
use fluidcraft_mesh::V3;
use fluidcraft_motion::MotionModel;
use fluidcraft_motion::{CouplingSettings, Dofs, Mat3, SixDof};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

/// Model scale of Case 2.1.
const SCALE: f64 = 31.5994;
const LPP: f64 = 7.2786;
const DRAFT: f64 = 0.3418;
const SPEED: f64 = 2.196;
/// Wetted surface used for C_T by the workshop (hull 9.4379 + rudder 0.1152 m²).
const S_REF: f64 = 9.5531;
const CT_EFD: f64 = 3.711e-3;
const SINKAGE_EFD: f64 = -1.394e-2;
const TRIM_EFD_DEG: f64 = -0.169;
/// Fresh water at about 11.5 °C, the viscosity that gives the workshop's Re = 1.26e7.
const RHO: f64 = 999.5;
const NU: f64 = SPEED * LPP / 1.26e7;

struct Args {
    iges: PathBuf,
    grid: String,
    out: PathBuf,
    t_end: f64,
    release: f64,
    fixed: bool,
    mesh_only: bool,
    /// Whole hull, no symmetry plane.
    full: bool,
    autosave: AutosaveSettings,
    /// Continue from "latest" (the newest file in <out>/restart) or a file.
    resume: Option<String>,
    /// Linear solvers in mixed precision (32-bit inner solves, same 64-bit tolerance).
    mixed: bool,
    /// Preconditioner of the pressure solves: auto (AMG on big meshes), dic or amg.
    solver: fluidcraft_fv::solve::SymSolver,
    /// Alpha sub-steps per flow step: a number (1 = none) or "auto" (0): the flow Courant limit
    /// sets the time step and N = ceil(surface Co / limit), at most 16.
    alpha_substeps: usize,
    /// Largest flow Courant number (default 5, the example's own).
    max_courant: Option<f64>,
    /// Normalised residual of the p_rgh solves (default 1e-12).
    p_tol: f64,
    /// Residual drop that also ends the last corrector's p_rgh solve (default 0: off).
    p_reltol: f64,
    /// Run the steps on the GPU (needs `--fixed` and the cargo feature `gpu`).
    gpu: bool,
    /// ... in 32-bit numbers.
    gpu_f32: bool,
    /// ... in 64-bit numbers with the multigrid cycle of the pressure solves in 32-bit numbers (`--gpu-mixed`).
    gpu_mixed: bool,
    /// Every n-th GPU step is run with each phase waited for and timed (0: none).
    gpu_profile: usize,
    /// End the run after this many steps (this run's, not counting those before a resume).
    steps: Option<usize>,
}

fn args() -> Args {
    let mut a = Args {
        iges: PathBuf::from("KCS_hull_SVA.igs"),
        grid: "coarse".into(),
        out: PathBuf::from("kcs-out"),
        t_end: 40.0,
        release: 6.0,
        fixed: false,
        mesh_only: false,
        full: false,
        autosave: AutosaveSettings::default(),
        resume: None,
        mixed: false,
        solver: fluidcraft_fv::solve::SymSolver::Auto,
        alpha_substeps: 1,
        max_courant: None,
        p_tol: 1e-12,
        p_reltol: 0.0,
        gpu: false,
        gpu_f32: false,
        gpu_mixed: false,
        gpu_profile: 50,
        steps: None,
    };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let next = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--iges" => {
                a.iges = next(i).into();
                i += 1
            }
            "--grid" => {
                a.grid = next(i);
                i += 1
            }
            "--out" => {
                a.out = next(i).into();
                i += 1
            }
            "--t-end" => {
                a.t_end = next(i).parse().expect("--t-end seconds");
                i += 1
            }
            "--release" => {
                a.release = next(i).parse().expect("--release seconds");
                i += 1
            }
            "--p-tol" => {
                a.p_tol = next(i).parse().expect("--p-tol residual");
                i += 1
            }
            "--p-reltol" => {
                a.p_reltol = next(i).parse().expect("--p-reltol factor");
                i += 1
            }
            "--fixed" => a.fixed = true,
            "--mixed" => a.mixed = true,
            "--gpu" => a.gpu = true,
            "--gpu-f32" => {
                a.gpu = true;
                a.gpu_f32 = true
            }
            "--gpu-mixed" => {
                a.gpu = true;
                a.gpu_mixed = true
            }
            "--gpu-profile" => {
                a.gpu_profile = next(i).parse().expect("--gpu-profile N (every N-th step, 0 = none)");
                i += 1
            }
            "--steps" => {
                a.steps = Some(next(i).parse().expect("--steps N"));
                i += 1
            }
            "--solver" => {
                use fluidcraft_fv::solve::SymSolver;
                a.solver = match next(i).as_str() {
                    "auto" => SymSolver::Auto,
                    "dic" => SymSolver::Dic,
                    "amg" => SymSolver::Amg,
                    o => panic!("--solver auto|dic|amg, not {o}"),
                };
                i += 1
            }
            "--alpha-substeps" => {
                a.alpha_substeps = match next(i).as_str() {
                    "auto" => 0,
                    n => n.parse().expect("--alpha-substeps N|auto"),
                };
                i += 1
            }
            "--max-courant" => {
                a.max_courant = Some(next(i).parse().expect("--max-courant number"));
                i += 1
            }
            "--mesh-only" => a.mesh_only = true,
            "--full" => a.full = true,
            "--checkpoint-every" => {
                a.autosave.every_minutes = next(i).parse().expect("--checkpoint-every minutes");
                i += 1
            }
            "--keep" => {
                a.autosave.keep = next(i).parse().expect("--keep count");
                i += 1
            }
            "--resume" => {
                // an optional file after it
                match v.get(i + 1).filter(|n| !n.starts_with("--")) {
                    Some(f) => {
                        a.resume = Some(f.clone());
                        i += 1
                    }
                    None => a.resume = Some("latest".into()),
                }
            }
            o => panic!("unknown argument {o}"),
        }
        i += 1;
    }
    if a.gpu && !a.fixed {
        eprintln!("--gpu, --gpu-mixed and --gpu-f32 need --fixed: the device has no moving mesh and no coupling to the hull's motion");
        std::process::exit(1);
    }
    if a.gpu_f32 && a.gpu_mixed {
        eprintln!("--gpu-mixed and --gpu-f32 exclude each other: the mixed-precision solve is a 64-bit run with a 32-bit multigrid cycle, --gpu-f32 has 32-bit numbers throughout");
        std::process::exit(1);
    }
    a
}

/// Displaced volume and its centroid below the waterline `z` of a closed hull.
fn displacement(hull: &[[V3; 3]], z: f64) -> (f64, V3) {
    // close the cut with the waterplane: the volume below z of a closed surface is the volume
    // of the clipped surface plus a lid; with the divergence theorem about a point on the
    // waterplane the lid contributes nothing.
    let below = iges::clip_below(hull, z);
    let o = [0.0, 0.0, z];
    let (mut v, mut m) = (0.0, [0.0; 3]);
    for t in &below {
        let a = [t[0][0] - o[0], t[0][1] - o[1], t[0][2] - o[2]];
        let b = [t[1][0] - o[0], t[1][1] - o[1], t[1][2] - o[2]];
        let c = [t[2][0] - o[0], t[2][1] - o[1], t[2][2] - o[2]];
        let dv = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            / 6.0;
        v += dv;
        for k in 0..3 {
            m[k] += dv * (o[k] + (a[k] + b[k] + c[k]) / 4.0);
        }
    }
    (v, m.map(|x| x / v))
}

struct Grid {
    /// Cell size on the hull.
    hull: f64,
    /// Horizontal and vertical size in the free-surface band near the hull.
    band_dx: f64,
    band_dz: f64,
}

fn grid(name: &str) -> Grid {
    // Refinement ratio √2 between levels (workshop practice for grid studies).
    let h = match name {
        "coarse" => LPP / 150.0,
        "medium" => LPP / 212.0,
        "fine" => LPP / 300.0,
        "tiny" => LPP / 60.0,
        o => panic!("unknown grid {o} (coarse, medium, fine)"),
    };
    Grid {
        hull: h,
        band_dx: 2.0 * h,
        band_dz: h / 3.0,
    }
}

fn main() {
    println!("{}", fluidcraft_fv::cores::describe_global(fluidcraft_fv::cores::configure_global()));
    let a = args();
    if a.mixed {
        fluidcraft_fv::solve::set_arith(fluidcraft_fv::solve::Arith::Mixed);
    }
    fluidcraft_fv::solve::set_sym_solver(a.solver);
    std::fs::create_dir_all(&a.out).unwrap();
    let t0 = Instant::now();

    // 1. Hull from IGES: full scale, x from the aft perpendicular, z from the keel, y ≥ 0.
    let text = std::fs::read_to_string(&a.iges).unwrap_or_else(|e| panic!("{}: {e}", a.iges.display()));
    let model = iges::parse(&text).expect("IGES");
    println!(
        "IGES: {} B-spline surfaces, unit {:?}, skipped {:?}",
        model.surfaces.len(),
        model.unit,
        model.skipped
    );
    let half = iges::triangulate(&model, 0.4, 8);
    // cut at 16 m full scale (5.2 m above the waterline, 0.165 m at model scale), mirror, lid
    let full: Vec<[V3; 3]> = iges::closed_hull(&model, 0.4, 8, 16.0)
        .into_iter()
        .map(|t| t.map(|p| p.map(|c| c / SCALE)))
        .collect();
    let half_model: Vec<[V3; 3]> = half.iter().map(|t| t.map(|p| p.map(|c| c / SCALE))).collect();
    let wet = 2.0 * iges::area_below(&half_model, DRAFT);
    let (vol, cb) = displacement(&full, DRAFT);
    println!(
        "hull: {} triangles; at T = {DRAFT} m: wetted {wet:.4} m² (workshop 9.4379 without rudder), displacement {vol:.4} m³ (1.6490), LCB {:.4} m from AP ({:.2} % Lpp aft of midship; workshop 1.48)",
        full.len(),
        cb[0],
        100.0 * (LPP / 2.0 - cb[0]) / LPP
    );
    let mut stl = std::fs::File::create(a.out.join("kcs_hull.stl")).unwrap();
    writeln!(stl, "solid hull").unwrap();
    for t in &full {
        writeln!(stl, " facet normal 0 0 0\n  outer loop").unwrap();
        for p in t {
            writeln!(stl, "   vertex {:.7e} {:.7e} {:.7e}", p[0], p[1], p[2]).unwrap();
        }
        writeln!(stl, "  endloop\n endfacet").unwrap();
    }
    writeln!(stl, "endsolid hull").unwrap();

    // 2. Mesh: tank 1.5 Lpp ahead of the FP, 2.5 Lpp behind the AP, 1.5 Lpp to the side,
    // 1 Lpp deep, 0.4 Lpp of air. Free-surface band around the hull and its Kelvin wake.
    let g = grid(&a.grid);
    let (x0, x1) = (-2.5 * LPP, 2.5 * LPP);
    let y0 = if a.full { -1.5 * LPP } else { 0.0 };
    let min = [x0, y0, DRAFT - LPP];
    // The top sits above the deck lid (0.506 m), so the hull is closed in the domain. With the
    // top below the deck (0.14 m above the water, as before) the bow wave reached the open top
    // and water left through it: some 4 m³ by t = 5 s, the level sank 10 mm, and the pressure
    // drag swung with a growing amplitude. A quarter Lpp of air (1.8 m) keeps the top far from
    // the bow wave and the spray; the cells there coarsen upwards, so it costs little.
    // KCS_TOP sets the height above the still water.
    let max = [x1, 1.5 * LPP, DRAFT + env_top("KCS_TOP", 0.25 * LPP)];
    let base = LPP / 4.0;
    let band = FreeSurfaceBand {
        z: DRAFT,
        // ±0.15 m: the bow wave (~0.1 m) and the sinkage stay inside the fine layers
        half_thickness: (0.02 * LPP).max(8.0 * g.band_dz),
        dz: g.band_dz,
        dx: g.band_dx,
        // the Kelvin wedge (19.5°) behind the hull, plus half a length ahead
        horizontal: Some([
            -1.5 * LPP,
            if a.full { -0.75 * LPP } else { 0.0 },
            1.5 * LPP,
            0.75 * LPP,
        ]),
        wave_height: 0.02 * LPP,
    };
    let mut surfaces = vec![Surface {
        name: "hull".into(),
        triangles: full.clone(),
        size: Some(g.hull),
        remove_inside: true,
    }];
    // Curvature refinement (the automatic mesher's): finer surface cells where the hull bends
    // tightly (bulb, bilge, stern), so the snapped faces stay flat enough for upright prisms.
    // KCS_CURV points per circle (default 0: off; on the snapped coarse hull it made the wall
    // cells worse: layers squeezed to 0.25 %), KCS_CURV_MIN the finest cell (default a quarter).
    let points = env_top("KCS_CURV", 0.0);
    if points > 0.0 {
        let floor = env_top("KCS_CURV_MIN", g.hull / 4.0);
        let parts = vec![("hull".to_string(), full.clone())];
        let ask = fluidcraft_fv::surface_size::LocalAsk { points: Some(points), cells: None, coarse: g.hull, floor };
        let sizes = fluidcraft_fv::surface_size::local_sizes(&parts, &ask);
        for (size, tris) in fluidcraft_fv::surface_size::bins(&sizes[0], g.hull, floor) {
            println!("curvature refinement: {} triangles at {:.1} mm", tris.len(), size * 1e3);
            surfaces.push(Surface {
                name: format!("hull (curvature {size:.3e} m)"),
                triangles: tris.into_iter().map(|t| full[t]).collect(),
                size: Some(size),
                remove_inside: false,
            });
        }
    }
    let spec = OctreeSpec {
        surfaces,
        boxes: vec![
            // around the hull and the near wake
            RefinementBox {
                min: [-0.6 * LPP, if a.full { -0.2 * LPP } else { 0.0 }, -0.15 * LPP],
                max: [1.15 * LPP, 0.2 * LPP, DRAFT + 0.1 * LPP],
                size: 2.0 * g.hull,
            },
        ],
        band: Some(band),
        // Flat cells at the surface over the whole tank (fine in z, coarse in x and y), the
        // usual towing-tank practice: the far field keeps the surface sharp at little cost.
        band_flat_outside: true,
        buffer_layers: 3,
        ..OctreeSpec::new(min, max, base)
    };
    let tm = Instant::now();
    let mut oct = generate(&spec).expect("octree mesh");
    println!(
        "octree: {} cells in {:.1} s",
        oct.mesh.n_cells(),
        tm.elapsed().as_secs_f64()
    );
    for w in &oct.warnings {
        println!("  warning: {w}");
    }
    println!("castellated: {:?}", summary(&oct.mesh));
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let snap = fluidcraft_mesh::snap::snap(&mut oct.mesh, &[("hull", full.as_slice())], 3);
    println!("snap: {snap:?}");
    // KCS_MERGE: one wall face per snapped cell (staircase faces merged), so the prism
    // layers do not inherit the staircase tilt
    if std::env::var("KCS_MERGE").is_ok() {
        let (m, r) = fluidcraft_mesh::merge::merge_wall_faces(&oct.mesh, &["hull"]).expect("merge wall faces");
        println!("merge wall faces: {r:?}");
        oct.mesh = m;
    }
    let flow = Flow {
        speed: SPEED,
        nu: NU,
        y_plus: 60.0,
        resolve_wall: false,
        inviscid: false,
    };
    // first layer: its centre at y+ ≈ 50 (wall-function range of the all-y+ treatment)
    let first = wall_distance(flow, LPP, env("KCS_YPLUS", 50.0)) * 2.0;
    // The stack grows to meet the cell above it (as the automatic mesher does): it fills 0.45
    // of the hull cell, with the fewest layers (at most 12) that do so at a ratio of at most
    // 1.25, then the ratio that fills it exactly. KCS_LAYERS / KCS_RATIO set them instead.
    let stack = |r: f64, n: usize| (0..n).map(|k| first * r.powi(k as i32)).sum::<f64>();
    let fill = 0.45 * g.hull;
    let n_layers = match std::env::var("KCS_LAYERS").ok().and_then(|v| v.parse::<usize>().ok()) {
        Some(n) => n,
        None => (1..=12).find(|&n| stack(1.25, n) >= fill).unwrap_or(12),
    };
    let ratio = match std::env::var("KCS_RATIO").ok().and_then(|v| v.parse::<f64>().ok()) {
        Some(r) => r,
        None => {
            let (mut lo, mut hi) = (1.0, 1.5);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if stack(mid, n_layers) < fill {
                    lo = mid
                } else {
                    hi = mid
                }
            }
            0.5 * (lo + hi)
        }
    };
    println!(
        "prism layers planned: {n_layers} from {:.2} mm at ratio {ratio:.3}, {:.1} mm of the {:.1} mm hull cell",
        first * 1e3,
        stack(ratio, n_layers) * 1e3,
        g.hull * 1e3
    );
    // No prism layers on the flat, nearly horizontal stern overhang just above the waterline:
    // thin cells in air there, against water, blow up the air velocity. (KCS_DRY=dz instead
    // leaves out everything above the waterline + dz.)
    let normals: std::collections::HashMap<[i64; 3], f64> = {
        let m = &oct.mesh;
        let p = m.patch("hull").unwrap();
        p.faces()
            .map(|f| {
                let c = m.face_centres()[f];
                let a = m.face_areas()[f];
                let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                (c.map(|x| (x * 1e7).round() as i64), a[2] / n)
            })
            .collect()
    };
    let dry: Option<f64> = std::env::var("KCS_DRY").ok().and_then(|v| v.parse().ok());
    // how far below the waterline the flat overhang stays without layers: thin flat prisms under
    // it, in water, blew up too (a strip between 0.31 and 0.34 m was layered)
    let flat_dz = env("KCS_DRY_FLAT", 0.08);
    oct.mesh = oct
        .mesh
        .split_patch("hull", "hull-dry", |c| {
            let nz = normals
                .get(&c.map(|x| (x * 1e7).round() as i64))
                .copied()
                .unwrap_or(0.0);
            match dry {
                Some(dz) => c[2] > DRAFT + dz || (c[2] > DRAFT - flat_dz && nz.abs() > 0.7),
                // and none in the air high above the bow wave, near the open top
                None => (c[2] > DRAFT - flat_dz && nz.abs() > 0.7) || c[2] > DRAFT + 0.06,
            }
        })
        .expect("split hull");
    let mesh = if std::env::var("KCS_NO_LAYERS").is_ok() {
        oct.mesh.clone()
    } else {
        match add_layers(
            &oct.mesh,
            &LayerSpec {
                patches: vec!["hull".into()],
                layers: n_layers,
                first,
                ratio,
                max_fraction: 0.5,
                // KCS_LEAN: largest lean of a wall prism before its layers are retracted
                max_lean_deg: env("KCS_LEAN", fluidcraft_mesh::layers::DEFAULT_MAX_LEAN),
                max_non_orthogonality: 89.0,
            },
        ) {
            Ok((m, r)) => {
                println!("prism layers: {r:?}");
                m
            }
            Err(e) => {
                println!("no prism layers: {e}");
                oct.mesh.clone()
            }
        }
    };
    // move the points of the worst cells (prisms over the snapped hull) to bring the worst
    // non-orthogonality down (KCS_OPT_LIMIT degrees, KCS_OPT_SWEEPS rounds); KCS_NO_OPT keeps
    // the mesh as layered
    let mesh = if std::env::var("KCS_NO_OPT").is_ok() {
        mesh
    } else {
        let to = Instant::now();
        let sweeps = env("KCS_OPT_SWEEPS", 30.0) as usize;
        let (m, r) = fluidcraft_mesh::optimise::improve(&mesh, env("KCS_OPT_LIMIT", 65.0), sweeps);
        println!("optimise: {r:?} in {:.1} s", to.elapsed().as_secs_f64());
        m
    };
    // merge sliver cells (smaller than KCS_MERGE_SMALL of their largest neighbour, default
    // 0 = off; 0.02 merged 700 slivers on coarse KCS but left non-convex cells at 150°
    // non-orthogonality that diverged sooner) into a neighbour
    let small = env("KCS_MERGE_SMALL", 0.0);
    let mesh = if small > 0.0 {
        let mut mesh = mesh;
        for _ in 0..3 {
            match fluidcraft_mesh::agglomerate::merge_small_cells(&mesh, small) {
                Ok((m, r)) => {
                    println!("merge small cells: {r:?}");
                    let done = r.merged == 0;
                    mesh = m;
                    if done {
                        break;
                    }
                }
                Err(e) => {
                    println!("merge small cells failed: {e}");
                    break;
                }
            }
        }
        mesh
    } else {
        mesh
    };
    if let Ok(c) = std::env::var("KCS_CELL").map(|v| v.parse::<usize>().unwrap()) {
        let (fa, fc, cc, own, nb) = (
            mesh.face_areas(),
            mesh.face_centres(),
            mesh.cell_centres(),
            mesh.owner(),
            mesh.neighbour(),
        );
        println!("cell {c} at {:?}, volume {:.3e}", cc[c], mesh.cell_volumes()[c]);
        for &f in mesh.cell_faces(c) {
            let other = if f < mesh.n_internal_faces() {
                Some(if own[f] == c { nb[f] } else { own[f] })
            } else {
                None
            };
            let d = match other {
                Some(o) => [cc[o][0] - cc[c][0], cc[o][1] - cc[c][1], cc[o][2] - cc[c][2]],
                None => [fc[f][0] - cc[c][0], fc[f][1] - cc[c][1], fc[f][2] - cc[c][2]],
            };
            let sg = if own[f] == c { 1.0 } else { -1.0 };
            let a = [sg * fa[f][0], sg * fa[f][1], sg * fa[f][2]];
            let an = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            let dn = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let cos = (a[0] * d[0] + a[1] * d[1] + a[2] * d[2]) / (an * dn);
            println!(
                "  face {f}: area {an:.3e}, other {other:?} vol {:?}, non-orth {:.1}°, d {dn:.3e}, n {:?}",
                other.map(|o| mesh.cell_volumes()[o]),
                cos.clamp(-1.0, 1.0).acos().to_degrees(),
                a.map(|x| (x / an * 100.0).round() / 100.0)
            );
        }
    }
    let q = summary(&mesh);
    println!(
        "mesh: {q:?}; patches {:?}",
        mesh.patches().iter().map(|p| (&p.name, p.len)).collect::<Vec<_>>()
    );
    write_vtu(&a.out.join("mesh.vtu"), &mesh, &[]).ok();
    if a.mesh_only {
        return;
    }

    // 3. Solver: water flows in at the bow end with the still water level, leaves through a
    // hydrostatic outlet; the side and bottom are slip walls, the top open air.
    let level = DRAFT;
    let u = [-SPEED, 0.0, 0.0];
    let phases = Phases {
        rho_water: RHO,
        rho_air: 1.225,
        mu_water: NU * RHO,
        mu_air: 1.79e-5,
    };
    let settings = Settings {
        phases,
        gravity: [0.0, 0.0, -9.80665],
        // KCS_PREDICTOR: momentum predictor; KCS_OUTER: outer iterations per step; KCS_RELAX_U:
        // momentum under-relaxation on all outer iterations but the last
        momentum_predictor: std::env::var("KCS_PREDICTOR").is_ok(),
        outer_iterations: env_top("KCS_OUTER", 1.0) as usize,
        relax_u: env_top("KCS_RELAX_U", 1.0),
        // KCS_UPWIND: first-order upwind momentum convection (diagnosis)
        convection: if std::env::var("KCS_UPWIND").is_ok() {
            fluidcraft_fv::ops::Convection::Upwind
        } else {
            fluidcraft_fv::ops::Convection::LinearUpwind
        },
        // KCS_GRAD_LIMIT=always|off: convection gradient limiter (default auto: rough meshes)
        gradient_limiter: match std::env::var("KCS_GRAD_LIMIT").as_deref() {
            Ok("always") => fluidcraft_fv::vof::inter::GradientLimiter::Always,
            Ok("off") => fluidcraft_fv::vof::inter::GradientLimiter::Off,
            _ => fluidcraft_fv::vof::inter::GradientLimiter::Auto,
        },
        // KCS_EULER: backward Euler in time instead of BDF2
        time_scheme: if std::env::var("KCS_EULER").is_ok() {
            fluidcraft_fv::ops::TimeScheme::Euler
        } else {
            fluidcraft_fv::ops::TimeScheme::Bdf2
        },
        non_orth_correctors: std::env::var("KCS_NONORTH")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1),
        level_gravity: std::env::var("KCS_PLAIN_GRAVITY").is_err(),
        pressure_tolerance: a.p_tol,
        pressure_final_rel_tol: a.p_reltol,
        ..Settings::default()
    };
    let bcs = [
        ("domain/x+", FreeSurfaceBc::InletLevel { velocity: u, level }),
        ("domain/x-", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level }),
        ("domain/y-", FreeSurfaceBc::Slip),
        ("domain/y+", FreeSurfaceBc::Slip),
        ("domain/z-", FreeSurfaceBc::Slip),
        ("domain/z+", FreeSurfaceBc::Atmosphere(0.0)),
        ("hull", FreeSurfaceBc::Wall([0.0; 3])),
        ("hull-dry", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    // KCS_CLOSED: a closed box (slip everywhere but the hull), for still-water checks
    let bcs: Vec<(&str, FreeSurfaceBc)> = bcs
        .into_iter()
        .map(|(n, b)| {
            if std::env::var("KCS_CLOSED").is_ok() && n.starts_with("domain/") {
                (n, FreeSurfaceBc::Slip)
            } else {
                (n, b)
            }
        })
        .collect();
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).expect("solver");
    s.set_calm_water(level);
    // the tank starts at rest and the inflow ramps up (see the time loop)
    // Start from rest, the inflow ramped up over KCS_RAMP seconds (default 2). The inflow first
    // raises the water at the inlet into a long wave (√(gh) ≈ 8 m/s, a few seconds through the
    // tank) before the column flows past the hull, so judge C_T after ~10 s. KCS_RAMP=0 starts
    // at the towing speed (potential flow around the hull, air at rest); the transom then
    // throws the air about in the first step on the coarse grid.
    let ramp = env("KCS_RAMP", 2.0);
    if std::env::var("KCS_CLOSED").is_err() {
        if ramp > 0.0 {
            s.set_patch_velocity("domain/x+", [0.0; 3]);
        } else {
            s.set_patch_velocity("domain/x+", u);
            // water at the towing speed, air at rest (moving air past the overhang and the
            // transom right at the start throws it about)
            if std::env::var("KCS_AIR_MOVING").is_ok() {
                s.set_velocity(|_| u);
            } else {
                s.set_velocity(|x| if x[2] < level { u } else { [0.0; 3] });
            }
        }
    }
    // waves die out before the outlet and the side. The zones relax the flow to the towing
    // speed, not to rest: damping to rest brakes the stream at the outlet, the water piles up
    // and C_T climbs without settling (seen up to +175 % at t = 6 s before the fix).
    let damp = std::env::var("KCS_NODAMP").is_err();
    s.set_damping_target(if ramp > 0.0 { [0.0; 3] } else { u });
    if damp {
        s.add_damping_zone(DampingZone {
            start: [x0 + 1.0 * LPP, 0.0, 0.0],
            direction: [-1.0, 0.0, 0.0],
            length: 1.0 * LPP,
            strength: 4.0,
        });
    }
    if damp {
        s.add_damping_zone(DampingZone {
            start: [0.0, 1.0 * LPP, 0.0],
            direction: [0.0, 1.0, 0.0],
            length: 0.5 * LPP,
            strength: 4.0,
        });
    }
    if std::env::var("KCS_LAMINAR").is_err() {
        s.enable_turbulence(
            Model::KOmegaSst,
            WallTreatment::AllYPlus,
            Inflow::from_intensity(SPEED, 0.01, 10.0, NU),
            &[],
        )
        .expect("SST");
    }

    // 4. Body: half the hull's mass and inertia; the mass floats it at the draft on this mesh.
    let mass = RHO * vol / 2.0;
    // the half hull's weight: the fluid's vertical load balances it when the hull floats at
    // the draft (logged as lift/weight; 1 in calm water)
    let weight = mass * 9.80665;
    let kyy = 0.25 * LPP;
    let cg = [cb[0], 0.0, DRAFT];
    let start = RigidBodyState {
        pos: cg,
        ..RigidBodyState::default()
    };
    let control = TimeStepControl {
        max_courant: a.max_courant.unwrap_or(env_top("KCS_MAX_CO", 5.0)),
        max_interface_courant: 0.3,
        max_dt: 0.02,
        max_growth: 1.1,
        max_alpha_substeps: if a.alpha_substeps == 0 { 16 } else { 1 },
    };
    s.settings.alpha_substeps = a.alpha_substeps.max(1);
    let mut run = FreeSurfaceRun::new(s, control);
    if !a.fixed {
        let patches = vec!["hull".into(), "hull-dry".into()];
        // The mesh round the hull follows it, the tank's bottom, sides and ends stay. Moving
        // the whole tank with the hull (KCS_WHOLE_DOMAIN) takes the water along: the released
        // hull then has no restoring force and sank at about g.
        run = if std::env::var("KCS_WHOLE_DOMAIN").is_ok() {
            run.with_whole_domain_motion(start, patches)
        } else {
            run.with_body_morphing(start, patches, 0.15 * LPP, 0.8 * LPP)
        };
    }
    let mut body = SixDof::new(
        mass,
        Mat3::diag(fluidcraft_motion::v3(
            mass * kyy * kyy,
            mass * kyy * kyy,
            mass * kyy * kyy,
        )),
        start.into(),
    )
    .with_dofs(Dofs {
        heave: true,
        pitch: true,
        ..Dofs::NONE
    })
    .with_coupling(CouplingSettings::default());
    body.release_time = a.release;

    // 5. March in time, write the history. Continue from a restart file when asked.
    let restarts = RestartDir::new(a.out.join("restart"), a.autosave.keep);
    let q_ref = 0.5 * RHO * SPEED * SPEED * S_REF;
    let mut dt: f64 = 1e-3;
    let mut step = 0usize;
    let mut last_write = 0.0;
    let case_key = format!(
        "grid {} fixed {} full {} release {}",
        a.grid, a.fixed, a.full, a.release
    );
    if let Some(asked) = &a.resume {
        let (info, mut r) = restart::resolve(asked, &restarts.dir).unwrap_or_else(|e| {
            eprintln!("cannot resume: {e}");
            std::process::exit(1)
        });
        // The release time may change on resume (release later when the wave pattern has not
        // settled yet), so it is not part of the set-up that must match.
        let setup = |k: &str| k.split(" release ").next().unwrap_or_default().to_string();
        let saved_key = r.str("kcs/case").unwrap_or_default();
        if setup(&saved_key) != setup(&case_key) {
            eprintln!("cannot resume: the restart file is of another set-up ({saved_key}); this run is {case_key}");
            std::process::exit(1);
        }
        let loaded = r
            .object("flow", &mut run)
            .and_then(|_| r.object("body", &mut body))
            .and_then(|_| Ok((r.f64("kcs/dt")?, r.f64("kcs/last_write")?)));
        match loaded {
            Ok((d, lw)) => (dt, last_write) = (d, lw),
            Err(e) => {
                eprintln!("cannot resume from {}: {e}", info.path.display());
                std::process::exit(1)
            }
        }
        step = info.step as usize;
        // The body's restart data does not hold the release time, so the saved one comes from the key.
        let saved_release = saved_key
            .split(" release ")
            .nth(1)
            .and_then(|s| s.trim().parse::<f64>().ok());
        if let Some(was) = saved_release.filter(|&was| was != a.release) {
            if run.solver.time >= was.min(a.release) {
                eprintln!(
                    "cannot resume with release {} s: the hull was already released at {was} s (t = {:.3} s)",
                    a.release, run.solver.time
                );
                std::process::exit(1);
            }
            println!("release moved from {was} s to {} s", a.release);
        }
        println!(
            "resumed from {} (saved {} s ago): t {:.3} s, step {step}",
            info.path.display(),
            restart::age_s(&info),
            run.solver.time
        );
    } else if let Some(f) = restarts.list().last() {
        println!(
            "note: {} holds restart files from an earlier run (newest: step {}); add --resume to continue it. Starting afresh overwrites them as the run goes.",
            restarts.dir.display(),
            f.step
        );
    }
    let mut hist = open_history(
        &a.out.join("history.csv"),
        a.resume.is_some().then_some(run.solver.time),
    );
    let water0 = run.solver.water_volume();
    let log_every = std::env::var("KCS_LOG_EVERY")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20usize)
        .max(1);
    {
        let (fp, fv) = run.wall_force_parts(&["hull".to_string(), "hull-dry".to_string()]);
        let lift = fp[2] + fv[2];
        println!(
            "hydrostatics: vertical load on the half hull {lift:.1} N, weight {weight:.1} N (ratio {:.4}){}",
            lift / weight,
            if (lift / weight - 1.0).abs() > 0.03 && step == 0 {
                " — the hull does not float at the draft on this mesh; heave will drift once released"
            } else {
                ""
            }
        );
    }
    let mut autosave = Autosave::new(a.autosave, step as u64);
    println!("restart files: {} in {}", a.autosave.describe(), restarts.dir.display());
    let save = |run: &FreeSurfaceRun, body: &SixDof, step: usize, dt: f64, last_write: f64| {
        let t = Instant::now();
        let mut w = restart::writer(step as u64, run.solver.time);
        w.str("kcs/case", &case_key);
        w.f64("kcs/dt", dt);
        w.f64("kcs/last_write", last_write);
        w.object("flow", run);
        w.object("body", body);
        match restarts.save(step as u64, w) {
            Ok(p) => println!(
                "  saved restart file {} ({:.1} s)",
                p.display(),
                t.elapsed().as_secs_f64()
            ),
            Err(e) => eprintln!("  could not save the restart file: {e}"),
        }
    };
    // Coupling tolerance on the body's position (m) and attitude (quaternion) between outer
    // iterations. The heave added mass of a ship is about its own mass, so the loads must be
    // relaxed over several iterations: with a loose tolerance (1e-4 m) the first iteration
    // already passes, the exchange becomes explicit and the heave force oscillates and grows.
    let coupling_tol = env_top("KCS_COUPLING_TOL", 1e-7);
    // The device case, made once from the host's (after a resume: from the resumed state).
    let hull_patches = vec!["hull".to_string(), "hull-dry".to_string()];
    let mut device: Option<device::Device> = None;
    if a.gpu {
        if a.mixed || !matches!(a.solver, fluidcraft_fv::solve::SymSolver::Auto) {
            println!("note: --mixed and --solver are the CPU's linear solvers; the device has its own (multigrid-preconditioned CG; --gpu-mixed for the 32-bit cycle in the 64-bit CG)");
        }
        let t_open = Instant::now();
        match device::Device::open(&run.solver, a.gpu_f32, a.gpu_mixed, &hull_patches) {
            Ok((d, what)) => {
                println!("GPU: {what}; case on the device in {:.1} s", t_open.elapsed().as_secs_f64());
                device = Some(d);
            }
            Err(e) => println!("--gpu: {e}\n  the run goes on the CPU"),
        }
    }
    // Whether the host's fields are those of the device now (they are the device's after a `to_host`, until the next step).
    let mut host_fresh = true;
    let gpu_diag = std::env::var("KCS_GPU_DIAG").is_ok() || std::env::var("KCS_TRACE").is_ok();
    // device timing: seconds of the steps (the first one makes the pipelines and the hierarchy), of the profiled steps and
    // of their phases
    let (mut dev_first, mut plain_time, mut plain_steps) = (0.0, 0.0, 0usize);
    let (mut prof_time, mut prof_steps, mut prof_phases) = (0.0, 0usize, [0.0; PHASES.len()]);
    device::reset_host_cost();
    let ts = Instant::now();
    let step0 = step;
    loop {
        let t_now = device.as_ref().map_or(run.solver.time, |d| d.time());
        if t_now >= a.t_end || a.steps.is_some_and(|n| step - step0 >= n) {
            break;
        }
        let t_step = Instant::now();
        let substep_cap = control.substep_cap(&run.solver);
        dt = match device.as_ref() {
            Some(d) => d
                .stable_dt(
                    control.max_courant,
                    control.max_interface_courant * substep_cap as f64,
                    (dt * control.max_growth).min(control.max_dt),
                )
                .unwrap_or_else(|e| device_failed(&e, step)),
            None => run.solver.stable_dt(
                control.max_courant,
                control.max_interface_courant * substep_cap as f64,
                (dt * control.max_growth).min(control.max_dt),
            ),
        };
        let t_new = t_now + dt;
        let r = if ramp > 0.0 { (t_new / ramp).min(1.0) } else { 1.0 };
        let f = (0.5 - 0.5 * (std::f64::consts::PI * r).cos()) * SPEED;
        if std::env::var("KCS_CLOSED").is_err() {
            match device.as_mut() {
                Some(d) => {
                    d.set_patch_velocity("domain/x+", [-f, 0.0, 0.0]).unwrap_or_else(|e| device_failed(&e, step));
                    d.set_damping_target([-f, 0.0, 0.0]);
                }
                None => {
                    run.solver.set_patch_velocity("domain/x+", [-f, 0.0, 0.0]);
                    run.solver.set_damping_target([-f, 0.0, 0.0]);
                }
            }
            // The whole tank speeds up with the inflow (the frame of a towed model that
            // accelerates), so the ramp raises no long wave at the inlet. Without it the wave
            // sloshes through the 36 m tank and C_T reads several times too high for many seconds.
            // KCS_NO_FRAME_ACCEL turns this off.
            let dfdt = if ramp > 0.0 && r < 1.0 {
                0.5 * std::f64::consts::PI / ramp * (std::f64::consts::PI * r).sin() * SPEED
            } else {
                0.0
            };
            if std::env::var("KCS_NO_FRAME_ACCEL").is_err() {
                match device.as_mut() {
                    Some(d) => d.set_frame_acceleration([-dfdt, 0.0, 0.0]),
                    None => run.solver.set_frame_acceleration([-dfdt, 0.0, 0.0]),
                }
            }
        }
        let p_before = (run.solver.pressure_iterations_total, run.solver.pressure_max_iter_hits);
        let mut dstep: Option<DeviceStep> = None;
        let profiled = a.gpu_profile > 0 && step.is_multiple_of(a.gpu_profile);
        let outer = if let Some(d) = device.as_mut() {
            if control.max_alpha_substeps > 1 {
                d.choose_alpha_substeps(dt, control.max_interface_courant, control.max_alpha_substeps)
                    .unwrap_or_else(|e| device_failed(&e, step));
            }
            dstep = Some(d.step(dt, profiled).unwrap_or_else(|e| device_failed(&e, step)));
            host_fresh = false;
            1
        } else if a.fixed {
            if control.max_alpha_substeps > 1 {
                run.solver.settings.alpha_substeps =
                    run.solver
                        .auto_alpha_substeps(dt, control.max_interface_courant, control.max_alpha_substeps);
            }
            run.solver.step(dt);
            1
        } else {
            step_coupled(&mut run, &mut [&mut body as &mut dyn MotionModel], dt, 8, coupling_tol)
                .expect("step")
                .outer_iters
        };
        step += 1;
        // the pressure solves of this step (all outer iterations and correctors)
        let (p_iters, p_hit_max) = match &dstep {
            Some(d) => (d.pressure_iterations as u64, d.hit_max_iter),
            None => (
                run.solver.pressure_iterations_total - p_before.0,
                run.solver.pressure_max_iter_hits > p_before.1,
            ),
        };
        // On the device the step's report has the largest speed; the fields come to the host only for the diagnosis of a
        // flow that is blowing up (or when KCS_GPU_DIAG / KCS_TRACE ask for the host's diagnostics every step).
        let dev_diverged = dstep.as_ref().is_some_and(|d| d.max_speed.is_nan() || d.max_speed > 5.0 * SPEED);
        if device.is_none() || dev_diverged || gpu_diag {
            sync_host(device.as_ref(), &mut run, &mut host_fresh);
            let s = &run.solver;
            let cc = s.m.mesh.cell_centres();
            let (mut best, mut cmax) = (0.0, 0);
            let speed = |c: usize| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
            for c in 0..s.m.n_cells() {
                let v = speed(c);
                if v > best {
                    best = v;
                    cmax = c;
                }
            }
            if std::env::var("KCS_TRACE").is_ok() {
                let w: usize = std::env::var("KCS_CELL").ok().and_then(|v| v.parse().ok()).unwrap_or(cmax);
                println!(
                    "trace step {step}: max |u| {best:.3} in {cmax}; cell {w} u [{:.3}, {:.3}, {:.3}] p_rgh {:.2} α {:.3}",
                    s.u[0].cells[w], s.u[1].cells[w], s.u[2].cells[w], s.p_rgh.cells[w], s.alpha.cells[w]
                );
            }
            if best > 5.0 * SPEED || dev_diverged {
                let vol = s.m.mesh.cell_volumes()[cmax];
                println!(
                    "diverging: |u| {best:.2} m/s in cell {cmax} at {:?} (volume {vol:.2e}, α {:.3}, {} faces)",
                    cc[cmax],
                    s.alpha.cells[cmax],
                    s.m.mesh.cell_faces(cmax).len()
                );
                let n = s.m.n_cells();
                let vel: Vec<V3> = (0..n)
                    .map(|c| [s.u[0].cells[c], s.u[1].cells[c], s.u[2].cells[c]])
                    .collect();
                write_vtu(
                    &a.out.join("diverged.vtu"),
                    &s.m.mesh,
                    &[
                        CellField::Vector("U", &vel),
                        CellField::Scalar("alpha.water", &s.alpha.cells),
                    ],
                )
                .ok();
                std::process::exit(2);
            }
        }
        let (fp, fv) = match device.as_ref() {
            Some(d) => d.wall_force_parts().unwrap_or_else(|e| device_failed(&e, step)),
            None => run.wall_force_parts(&hull_patches),
        };
        // half model: the full hull's resistance is twice the force on this half
        let ct = -2.0 * (fp[0] + fv[0]) / q_ref;
        let cf = -2.0 * fv[0] / q_ref;
        let k = body.committed();
        let sinkage = k.pos.z - cg[2];
        // pitch angle about y (bow up positive in the workshop's convention: x forward, z up,
        // a rotation about +y puts the bow down)
        let qv = k.quat;
        let theta = (2.0 * (qv.w * qv.y - qv.z * qv.x)).clamp(-1.0, 1.0).asin();
        let trim = -theta.to_degrees();
        let co = match device.as_ref() {
            Some(d) => d.courant(dt).unwrap_or_else(|e| device_failed(&e, step)),
            None => run.solver.courant(dt).0,
        };
        if let Some(d) = device.as_ref() {
            // the time of the step as the loop sees it: the time step, the inputs, the step, the force and the Courant number
            let el = t_step.elapsed().as_secs_f64();
            if step == step0 + 1 {
                dev_first = el;
            } else if profiled {
                prof_time += el;
                prof_steps += 1;
                for (sum, t) in prof_phases.iter_mut().zip(d.phase_times()) {
                    *sum += t;
                }
            } else {
                plain_time += el;
                plain_steps += 1;
            }
        }
        let time = device.as_ref().map_or(run.solver.time, |d| d.time());
        let mass_error = dstep.as_ref().map_or_else(|| run.solver.mass_error(), |d| d.mass_error);
        writeln!(
            hist,
            "{:.5},{:.3e},{:.4},{:.4},{:.6e},{:.6e},{:.6e},{:.5},{:.3},{:.3e},{:.5},{},{}",
            time,
            dt,
            2.0 * fp[0],
            2.0 * fv[0],
            ct,
            cf,
            sinkage,
            trim,
            co,
            mass_error,
            (fp[2] + fv[2]) / weight,
            p_iters,
            p_hit_max as u8
        )
        .unwrap();
        if step.is_multiple_of(log_every) {
            // The diagnostics that read the host's fields: on the device only when asked (KCS_GPU_DIAG), they cost a
            // read-back of every field.
            let host_diag = device.is_none() || gpu_diag;
            if host_diag {
                sync_host(device.as_ref(), &mut run, &mut host_fresh);
            }
            // where the time step comes from: the cell with the largest Courant number at the
            // free surface, and the rule that set Δt
            if host_diag {
                let s = &run.solver;
                let co_c = fluidcraft_fv::vof::alpha::cell_courant(&s.m, &s.relative_flux(), dt);
                let a = &s.alpha.cells;
                let (own, nb) = (s.m.mesh.owner(), s.m.mesh.neighbour());
                let mut near: Vec<bool> = a.iter().map(|&x| x > 0.01 && x < 0.99).collect();
                for f in 0..s.m.n_internal() {
                    if (a[own[f]] - a[nb[f]]).abs() > 0.01 {
                        near[own[f]] = true;
                        near[nb[f]] = true;
                    }
                }
                let (mut ci, mut cbest) = (0, 0.0);
                for c in 0..co_c.len() {
                    if near[c] && co_c[c] > cbest {
                        cbest = co_c[c];
                        ci = c;
                    }
                }
                let uc = (0..3).map(|i| s.u[i].cells[ci].powi(2)).sum::<f64>().sqrt();
                println!(
                    "  surface Co {cbest:.2} in cell {ci} at {:?}: |u| {uc:.3} m/s, α {:.3}, volume {:.2e}; dt rule: {}",
                    s.m.mesh.cell_centres()[ci],
                    a[ci],
                    s.m.mesh.cell_volumes()[ci],
                    run.dt.explain("dt")
                );
                // the five cells of the largest flow Courant number anywhere: where the time step really comes from
                let mut order: Vec<usize> = (0..co_c.len()).filter(|&c| co_c[c].is_finite()).collect();
                order.sort_by(|&x, &y| co_c[y].total_cmp(&co_c[x]));
                let above_one = co_c.iter().filter(|v| **v > 1.0).count();
                println!("  flow Co: {above_one} of {} cells above 1; the largest five:", co_c.len());
                for &c in order.iter().take(5) {
                    let uc = (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
                    println!(
                        "    Co {:.2} in cell {c} at {:?}: |u| {uc:.3} m/s, α {:.3}, volume {:.2e} m³",
                        co_c[c],
                        s.m.mesh.cell_centres()[c],
                        a[c],
                        s.m.mesh.cell_volumes()[c]
                    );
                }
            }
            if let (true, Some(t)) = (host_diag, &run.solver.turbulence) {
                println!("  wall y+ (min, max, mean): {:?}", t.wall.y_plus_summary(&run.solver.m));
            }
            if host_diag {
                // wetted hull: mean wall α, speed in the wall cells, normal distance
                let s = &run.solver;
                let m = &s.m.mesh;
                let ni = s.m.n_internal();
                let p = m.patch("hull").unwrap();
                let (mut n, mut ab, mut uc, mut dn, mut wet) = (0.0, 0.0, 0.0, 0.0, 0.0);
                for f in p.faces() {
                    let c = m.owner()[f];
                    let a = m.face_areas()[f];
                    let an = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                    let d = s.m.delta[f];
                    n += 1.0;
                    ab += s.alpha.boundary[f - ni];
                    wet += s.alpha.cells[c];
                    uc += (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
                    dn += (d[0] * a[0] + d[1] * a[1] + d[2] * a[2]) / an;
                }
                println!(
                    "  hull faces: mean α wall {:.3}, α cell {:.3}, |u| cell {:.3} m/s, d_n {:.2e} m",
                    ab / n,
                    wet / n,
                    uc / n,
                    dn / n
                );
            }
            if host_diag {
                // Where the water goes: net water flux out of each tank boundary (m³/s, from the
                // flux and the upwind α at the face) and the totals since the start.
                let s = &run.solver;
                let ni = s.m.n_internal();
                let own = s.m.mesh.owner();
                let mut parts = Vec::new();
                for name in ["domain/x+", "domain/x-", "domain/z+", "domain/y+", "domain/z-"] {
                    if let Some(p) = s.m.mesh.patch(name) {
                        let q: f64 = p
                            .faces()
                            .map(|f| {
                                let fl = s.flux[f];
                                let a = if fl > 0.0 {
                                    s.alpha.cells[own[f]]
                                } else {
                                    s.alpha.boundary[f - ni]
                                };
                                fl * a
                            })
                            .sum();
                        parts.push(format!("{} {:+.4}", name.trim_start_matches("domain/"), q));
                    }
                }
                let (v0, out) = s.mass_monitor();
                println!(
                    "  water out (m³/s): {}; since start: boundaries {:.3} m³, damping zones added {:.3} m³, conservation error {:.2e} m³",
                    parts.join(", "),
                    out + s.zone_volume,
                    s.zone_volume,
                    s.mass_error() * v0
                );
            }
            let el = ts.elapsed().as_secs_f64();
            let (alpha_substeps, water_now) = match device.as_ref() {
                Some(d) => (d.alpha_substeps(), d.water_volume()),
                None => (run.solver.settings.alpha_substeps, run.solver.water_volume()),
            };
            let per_step = if device.is_some() {
                format!("{:.1} ms/step", 1e3 * el / (step - step0).max(1) as f64)
            } else {
                format!("{:.2} s/step", el / (step - step0).max(1) as f64)
            };
            println!(
                "t {:.3} s (step {step}, dt {:.2e}, Co {co:.2}): C_T {:.4e} (EFD {CT_EFD:.3e}, {:+.1} %), C_F {:.4e}, sinkage {:.2} mm (EFD {:.2}), trim {trim:.3}° (EFD {TRIM_EFD_DEG}), lift/weight {:.4}, water lost {:.3} m³, {outer} outer iterations, {alpha_substeps} alpha sub-steps, p_rgh {p_iters} linear iterations{} — {per_step}",
                time,
                dt,
                ct,
                100.0 * (ct / CT_EFD - 1.0),
                cf,
                sinkage * 1e3,
                SINKAGE_EFD * 1e3,
                (fp[2] + fv[2]) / weight,
                water0 - water_now,
                if p_hit_max { " (a solve hit max_iter)" } else { "" }
            );
        }
        if autosave.due(step as u64) {
            hist.flush().ok();
            sync_host(device.as_ref(), &mut run, &mut host_fresh);
            save(&run, &body, step, dt, last_write);
            autosave.saved(step as u64);
        }
        let finished = time >= a.t_end || a.steps.is_some_and(|n| step - step0 >= n);
        if time - last_write >= 5.0 || finished {
            last_write = time;
            sync_host(device.as_ref(), &mut run, &mut host_fresh);
            let s = &run.solver;
            let n = s.m.n_cells();
            let vel: Vec<V3> = (0..n)
                .map(|c| [s.u[0].cells[c], s.u[1].cells[c], s.u[2].cells[c]])
                .collect();
            let p = s.pressure();
            let mut fields = vec![
                CellField::Scalar("alpha.water", &s.alpha.cells),
                CellField::Vector("U", &vel),
                CellField::Scalar("p", &p),
            ];
            let nut;
            if let Some(t) = &s.turbulence {
                nut = t.nut().to_vec();
                fields.push(CellField::Scalar("nut", &nut));
            }
            write_vtu(&a.out.join(format!("fields_{:06.2}.vtu", s.time)), &s.m.mesh, &fields).ok();
        }
    }
    // the end state, to continue the run for longer (--resume with a larger --t-end)
    hist.flush().ok();
    if a.autosave.enabled() || a.resume.is_some() {
        sync_host(device.as_ref(), &mut run, &mut host_fresh);
        save(&run, &body, step, dt, last_write);
    }
    if let Some(d) = device.as_ref() {
        sync_host(Some(d), &mut run, &mut host_fresh);
        device_summary(step - step0, (dev_first, plain_time, plain_steps), (prof_time, prof_steps, &prof_phases), a.gpu_profile);
        println!("  {}", d.pressure_memory());
    }
    println!("done in {:.0} s", t0.elapsed().as_secs_f64());
}

/// The device failed (a lost device, a validation error, a mesh that does not fit): say so and stop. The last restart file
/// is the way to continue (`--resume`, with or without `--gpu`).
fn device_failed(e: &str, step: usize) -> ! {
    eprintln!("the GPU failed at step {step}: {e}");
    eprintln!("continue from the last restart file with --resume (add --gpu to run on the device again)");
    std::process::exit(1)
}

/// Bring the device's fields into the host's case unless they are there already.
fn sync_host(device: Option<&device::Device>, run: &mut FreeSurfaceRun, fresh: &mut bool) {
    if let Some(d) = device {
        if !*fresh {
            d.to_host(&mut run.solver).unwrap_or_else(|e| {
                eprintln!("could not read the fields back from the GPU: {e}");
                std::process::exit(1)
            });
            *fresh = true;
        }
    }
}

/// The end of a device run: the time per step and per phase and the host's cost of a step.
fn device_summary(
    steps: usize,
    plain: (f64, f64, usize),
    profiled: (f64, usize, &[f64; PHASES.len()]),
    every: usize,
) {
    let (first, plain_time, plain_steps) = plain;
    let (prof_time, prof_steps, phases) = profiled;
    println!("GPU timing over {steps} steps (the loop's wall time per step: the time step, the inputs, the step, the force and the Courant number; the files are not in it):");
    println!("  first step {:.3} s (pipelines, multigrid hierarchy)", first);
    if plain_steps > 0 {
        println!("  {:.2} ms/step over {plain_steps} steps", 1e3 * plain_time / plain_steps as f64);
    }
    if prof_steps > 0 {
        println!(
            "  {:.2} ms/step over {prof_steps} profiled steps (every {every}-th: each phase is waited for, so a profiled step is slower than a plain one); mean per phase:",
            1e3 * prof_time / prof_steps as f64
        );
        for (name, t) in PHASES.iter().zip(phases) {
            println!("    {name:<24} {:8.3} ms", 1e3 * t / prof_steps as f64);
        }
    }
    let c = device::host_cost();
    let n = steps.max(1) as f64;
    println!(
        "  host cost per step (all steps, files included): {:.1} submissions, {:.1} waits for a read-back, {:.0} compute passes, {:.0} dispatches, {:.1} buffer writes",
        c[0] as f64 / n,
        c[1] as f64 / n,
        c[2] as f64 / n,
        c[3] as f64 / n,
        c[4] as f64 / n
    );
}

/// The history file: new, or on a resume the old one cut after `resumed_at` (lines written
/// after the restart file was saved are written again by the resumed run).
fn open_history(path: &std::path::Path, resumed_at: Option<f64>) -> std::io::BufWriter<std::fs::File> {
    const HEADER: &str = "time,dt,Fx_pressure,Fx_viscous,CT,CF,sinkage,trim_deg,courant,mass_error,lift_over_weight,p_rgh_iters,p_rgh_hit_max_iter";
    let mut keep = String::new();
    if let (Some(t), Ok(old)) = (resumed_at, std::fs::read_to_string(path)) {
        for line in old.lines().skip(1) {
            match line.split(',').next().and_then(|x| x.parse::<f64>().ok()) {
                // the history's times are rounded to 1e-5 s
                Some(x) if x <= t + 5e-6 => {
                    keep.push_str(line);
                    keep.push('\n');
                }
                _ => break,
            }
        }
    }
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    writeln!(f, "{HEADER}").unwrap();
    f.write_all(keep.as_bytes()).unwrap();
    f
}

/// A height above the still water from the environment (m), or the default.
fn env_top(key: &str, default: f64) -> f64 {
    std::env::var(key).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

/// The phases of a device step that `--gpu-profile` times, in the order of `Device::phase_times`.
const PHASES: [&str; 8] = [
    "alpha transport",
    "momentum assembly",
    "momentum solve",
    "pressure assembly",
    "pressure solve",
    "correction and report",
    "turbulence",
    "force and Courant",
];

/// What a device step gives the loop (the numbers of `StepReport` it reads).
struct DeviceStep {
    max_speed: f64,
    mass_error: f64,
    pressure_iterations: usize,
    hit_max_iter: bool,
}

/// The case on the GPU (`GpuTwoPhase`) with the calls the time loop makes. Without the cargo feature `gpu` there is no
/// device: `open` says so and the run goes on the CPU.
#[cfg(feature = "gpu")]
mod device {
    use super::{DeviceStep, PHASES};
    use fluidcraft_fv::gpu::{self, DeviceMethod, GpuTwoPhase, GpuTwoPhaseOptions, Precision};
    use fluidcraft_fv::vof::TwoPhase;
    use fluidcraft_mesh::V3;

    pub struct Device {
        g: GpuTwoPhase,
        mixed: bool,
    }

    impl Device {
        /// Make the device case from the host's, with `force` the wall patches whose force every step reports; `Err` says
        /// why the run cannot use the device (the blockers by name, no adapter, no 64-bit floats, a mesh that does not fit).
        /// `mixed`: 64-bit numbers with the multigrid cycle of the pressure solves in 32-bit numbers.
        pub fn open(s: &TwoPhase, f32: bool, mixed: bool, force: &[String]) -> Result<(Device, String), String> {
            let blockers = s.gpu_blockers();
            if !blockers.is_empty() {
                return Err(format!("the device does not have: {}", blockers.join("; ")));
            }
            let ctx = gpu::context().map_err(|e| format!("no GPU: {e}"))?;
            let prec = if f32 { Precision::F32 } else { Precision::F64 };
            if !ctx.supports(prec) {
                return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): try --gpu-f32", ctx.adapter_name));
            }
            // Options of the device's multigrid cycle for measurements (the defaults are the tested ones):
            // KCS_GPU_SMOOTHER = gs | cheb1 | cheb2 | cheb3, KCS_GPU_FUSE_CONVERT = 1 (mixed solves), KCS_GPU_MAX_COARSE = N,
            // KCS_GPU_CYCLE = v | w | f.
            let pressure = {
                use fluidcraft_fv::solve::{Cycle, Smoother};
                let tune = |mut st: fluidcraft_fv::solve::AmgSettings| {
                    match std::env::var("KCS_GPU_SMOOTHER").as_deref() {
                        Ok("gs") | Err(_) => {}
                        Ok("cheb1") => st.smoother = Smoother::chebyshev(1),
                        Ok("cheb2") => st.smoother = Smoother::chebyshev(2),
                        Ok("cheb3") => st.smoother = Smoother::chebyshev(3),
                        Ok(o) => panic!("KCS_GPU_SMOOTHER {o}: gs, cheb1, cheb2 or cheb3"),
                    }
                    if std::env::var("KCS_GPU_FUSE_CONVERT").is_ok() {
                        st.fuse_convert = true;
                    }
                    if let Ok(n) = std::env::var("KCS_GPU_MAX_COARSE") {
                        st.max_coarse = n.parse().expect("KCS_GPU_MAX_COARSE N");
                    }
                    match std::env::var("KCS_GPU_CYCLE").as_deref() {
                        Ok("v") | Err(_) => {}
                        Ok("w") => st.cycle = Cycle::W,
                        Ok("f") => st.cycle = Cycle::F,
                        Ok(o) => panic!("KCS_GPU_CYCLE {o}: v, w or f"),
                    }
                    st
                };
                match DeviceMethod::amg(mixed && !f32) {
                    DeviceMethod::PcgAmg(st) => DeviceMethod::PcgAmg(tune(st)),
                    DeviceMethod::PcgAmgMixed(st) => DeviceMethod::PcgAmgMixed(tune(st)),
                    m => m,
                }
            };
            let options = GpuTwoPhaseOptions { pressure, ..GpuTwoPhaseOptions::default() };
            let mut g = GpuTwoPhase::with_options(&ctx, s, prec, options)?;
            let mut note = String::new();
            // 32-bit residuals do not get below a few 1e-7: a tolerance beyond them is run out to the iteration limit
            if f32 && g.settings.pressure_tolerance < 2e-6 {
                note = format!(" (p_rgh tolerance {:.0e} raised to 2e-6, the 32-bit solves cannot reach it)", g.settings.pressure_tolerance);
                g.settings.pressure_tolerance = 2e-6;
            }
            if f32 {
                eprintln!(
                    "warning: 32-bit numbers do not reproduce the CPU on the KCS hull yet (measured on the coarse grid: the Courant number \
                     jumps after 8 steps and the time step collapses, C_T is wrong). Use --gpu (64-bit) for results."
                );
            }
            g.set_force_patches(force)?;
            let cycle = if mixed && !f32 { ", the multigrid cycle of the pressure solves in 32-bit numbers" } else { "" };
            let what = format!("{}, {}-bit numbers{cycle}{note}", ctx.adapter_name, if f32 { 32 } else { 64 });
            Ok((Device { g, mixed: mixed && !f32 }, what))
        }
        /// The memory of the pressure solver's hierarchy and the model of the bytes its cycle moves, for the end of the run.
        pub fn pressure_memory(&self) -> String {
            let mib = |b: u64| b as f64 / 1048576.0;
            match self.g.dev.work.as_ref() {
                Some(w) if self.mixed => format!(
                    "pressure hierarchy: {:.2} MiB in 32-bit numbers (+ {:.2} MiB of 32-bit matrix and vectors), a cycle moves {:.2} MiB (model), {} dispatches per CG iteration",
                    mib(w.mixed_hierarchy_bytes()),
                    mib(w.mixed_workspace_bytes()),
                    mib(w.mixed_cycle_bytes()),
                    w.mixed_dispatches()
                ),
                Some(w) => format!("pressure hierarchy: {:.2} MiB, a cycle moves {:.2} MiB (model), {} dispatches per CG iteration", mib(w.damg_hierarchy_bytes()), mib(w.damg_cycle_bytes()), w.damg_dispatches()),
                None => "pressure hierarchy: none (no multigrid solve was run)".into(),
            }
        }
        pub fn time(&self) -> f64 {
            self.g.time()
        }
        pub fn stable_dt(&self, max_co: f64, max_ico: f64, max_dt: f64) -> Result<f64, String> {
            self.g.stable_dt(max_co, max_ico, max_dt)
        }
        /// The α sub-steps of a step of `dt` and set them for the next step.
        pub fn choose_alpha_substeps(&mut self, dt: f64, max_ico: f64, cap: usize) -> Result<usize, String> {
            let n = self.g.auto_alpha_substeps(dt, max_ico, cap)?;
            self.g.settings.alpha_substeps = n;
            Ok(n)
        }
        pub fn alpha_substeps(&self) -> usize {
            self.g.settings.alpha_substeps
        }
        pub fn set_patch_velocity(&mut self, patch: &str, v: V3) -> Result<(), String> {
            self.g.set_patch_velocity(patch, v)
        }
        pub fn set_damping_target(&mut self, v: V3) {
            self.g.set_damping_target(v)
        }
        pub fn set_frame_acceleration(&mut self, a: V3) {
            self.g.set_frame_acceleration(a)
        }
        pub fn step(&mut self, dt: f64, profile: bool) -> Result<DeviceStep, String> {
            self.g.profile = profile;
            let r = self.g.try_step(dt)?;
            Ok(DeviceStep { max_speed: r.max_speed, mass_error: r.mass_error, pressure_iterations: r.pressure_iterations, hit_max_iter: r.pressure_hit_max_iter })
        }
        /// (pressure, viscous) force on the hull patches of the last step.
        pub fn wall_force_parts(&self) -> Result<([f64; 3], [f64; 3]), String> {
            self.g.wall_force_parts()
        }
        /// The largest flow Courant number of the last step's flux for a step of `dt`.
        pub fn courant(&self, dt: f64) -> Result<f64, String> {
            Ok(self.g.courant(dt)?.0)
        }
        pub fn water_volume(&self) -> f64 {
            self.g.water_volume()
        }
        /// The state of the device into the host's case (a read-back of every field).
        pub fn to_host(&self, s: &mut TwoPhase) -> Result<(), String> {
            self.g.to_host(s)
        }
        /// Seconds per phase of the last step (filled by a profiled step).
        pub fn phase_times(&self) -> [f64; PHASES.len()] {
            let t = self.g.phase_times();
            [t.alpha, t.momentum_assembly, t.momentum_solve, t.pressure_assembly, t.pressure_solve, t.correction, t.turbulence, t.outputs]
        }
    }

    /// The host's cost since `reset_host_cost`: submissions, waits for read-backs, compute passes, dispatches, buffer writes.
    pub fn host_cost() -> [u64; 5] {
        let s = gpu::stats();
        [s.submits, s.readbacks, s.passes, s.dispatches, s.writes]
    }
    pub fn reset_host_cost() {
        gpu::reset_stats()
    }
}

#[cfg(not(feature = "gpu"))]
mod device {
    use super::{DeviceStep, PHASES};
    use fluidcraft_fv::vof::TwoPhase;
    use fluidcraft_mesh::V3;

    /// No device in this build: there is no value of this type.
    pub enum Device {}

    impl Device {
        pub fn open(_s: &TwoPhase, _f32: bool, _mixed: bool, _force: &[String]) -> Result<(Device, String), String> {
            Err("this build has no GPU support: build with --features gpu".into())
        }
        pub fn pressure_memory(&self) -> String {
            match *self {}
        }
        pub fn time(&self) -> f64 {
            match *self {}
        }
        pub fn stable_dt(&self, _: f64, _: f64, _: f64) -> Result<f64, String> {
            match *self {}
        }
        pub fn choose_alpha_substeps(&mut self, _: f64, _: f64, _: usize) -> Result<usize, String> {
            match *self {}
        }
        pub fn alpha_substeps(&self) -> usize {
            match *self {}
        }
        pub fn set_patch_velocity(&mut self, _: &str, _: V3) -> Result<(), String> {
            match *self {}
        }
        pub fn set_damping_target(&mut self, _: V3) {
            match *self {}
        }
        pub fn set_frame_acceleration(&mut self, _: V3) {
            match *self {}
        }
        pub fn step(&mut self, _: f64, _: bool) -> Result<DeviceStep, String> {
            match *self {}
        }
        pub fn wall_force_parts(&self) -> Result<([f64; 3], [f64; 3]), String> {
            match *self {}
        }
        pub fn courant(&self, _: f64) -> Result<f64, String> {
            match *self {}
        }
        pub fn water_volume(&self) -> f64 {
            match *self {}
        }
        pub fn to_host(&self, _: &mut TwoPhase) -> Result<(), String> {
            match *self {}
        }
        pub fn phase_times(&self) -> [f64; PHASES.len()] {
            match *self {}
        }
    }

    pub fn host_cost() -> [u64; 5] {
        [0; 5]
    }
    pub fn reset_host_cost() {}
}
