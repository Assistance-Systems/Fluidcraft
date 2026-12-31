// SPDX-License-Identifier: AGPL-3.0-or-later
//! Constant-speed water entry of a 2D wedge (validation case VAL-06, level L1 of the lifeboat
//! ladder), compared with the similarity solution of Zhao & Faltinsen (1993).
//!
//! Computed in the wedge's frame: the wedge is fixed and the water flows up at speed V, with
//! no gravity, so no mesh motion is needed and the flow is the same as for a wedge falling at
//! V into still water (Galilean invariance). The pressure on the wedge is then self-similar:
//! Cp = p / (½ ρ V²) as a function of η = z / (V t) − 1, where z is the height above the apex
//! and η is measured from the undisturbed water level. For a deadrise of 30° the similarity
//! solution has Cp_max = 6.927 at η_max = 0.4243 and a force F/(ρV³t) = 14.139 on the whole wedge
//! (Zhao & Faltinsen 1993; the pressure as tabulated by Iafrati, arXiv:1212.6699, Table 1, the
//! pressure and the force by de Divitiis & de Socio, arXiv:0901.3444, Table 1).
//!
//! `cargo test -p fluidcraft-fv --release --test vof_wedge -- --nocapture`; with
//! `VOF_SURVEY=1` it runs the three-grid family quoted in VALIDATION.md.

#![allow(clippy::needless_range_loop)]

use fluidcraft_case::motion::{MotionModel, RigidBodyState};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{Patch, PatchKind, PolyMesh};
use fluidcraft_motion::{v3, Prescribed, PrescribedBody};

pub struct WedgeResult {
    pub cp_max: f64,
    pub eta_max: f64,
    pub cells: usize,
    /// (η, Cp) along the wetted wedge at the end.
    pub profile: Vec<(f64, f64)>,
    pub mass_error: f64,
    /// Peak Cp and its η averaged over the second half of the run (the peak jumps a little as
    /// the spray root crosses cell faces), and the range of the peak over that window.
    pub cp_mean: f64,
    pub eta_mean: f64,
    pub cp_range: (f64, f64),
    /// Peak of the time-averaged profile (second half of the run, in similarity coordinates)
    /// and its position: the measure compared with the similarity solution.
    pub cp_avg: f64,
    pub eta_avg: f64,
    pub averaged: Vec<(f64, f64)>,
}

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

const BIN: f64 = 0.04;

fn s_dt(s: &TwoPhase, ico: f64, max_dt: f64) -> f64 {
    // ALPHA_SUBSTEPS=N and FLOW_CO: alpha sub-stepping at a larger flow Courant number
    let co = std::env::var("FLOW_CO").ok().and_then(|v| v.parse().ok()).unwrap_or(0.4);
    s.stable_dt(co, ico * s.settings.alpha_substeps as f64, max_dt)
}

pub fn wedge(n: usize, deadrise_deg: f64, t_end: f64) -> WedgeResult {
    wedge_with(n, deadrise_deg, t_end, false)
}

/// `moving`: computed in the earth frame instead, with the whole mesh moving down at V
/// (whole-domain rigid motion through the solver contract, `step_coupled` with a prescribed
/// body) into water at rest. Galilean invariance says the pressure is the same.
pub fn wedge_with(n: usize, deadrise_deg: f64, t_end: f64, moving: bool) -> WedgeResult {
    let v = 1.0;
    let (w, d, h) = (0.6, 0.6, 0.25);
    let gx = std::env::var("GX").map(|v| v.parse().unwrap()).unwrap_or(3.0);
    let gy = std::env::var("GY").map(|v| v.parse().unwrap()).unwrap_or(0.3);
    let m = wedge_mesh(n, deadrise_deg, w, d, h, [gx, gy]);
    let cells = m.n_cells();
    let bcs = [
        ("symmetry", FreeSurfaceBc::Slip),
        ("side", FreeSurfaceBc::Slip),
        ("top", FreeSurfaceBc::Atmosphere(0.0)),
        (
            "bottom",
            FreeSurfaceBc::Inlet {
                velocity: [0.0, if moving { 0.0 } else { v }, 0.0],
                alpha: 1.0,
            },
        ),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut settings = Settings {
        gravity: [0.0; 3],
        non_orth_correctors: std::env::var("NONORTH").map(|v| v.parse().unwrap()).unwrap_or(1),
        alpha_substeps: std::env::var("ALPHA_SUBSTEPS").ok().and_then(|v| v.parse().ok()).unwrap_or(1),
        ..Default::default()
    };
    if std::env::var("SAMERHO").is_ok() {
        settings.phases.rho_air = settings.phases.rho_water;
    }
    let mut s = TwoPhase::new(m, &bcs, settings).unwrap();
    s.set_water(|x| x[1] < 0.0);
    if !moving {
        s.set_velocity(|_| [0.0, v, 0.0]);
    }
    let ico = std::env::var("ICO").map(|v| v.parse().unwrap()).unwrap_or(0.25);
    let mut coupled = moving.then(|| {
        let run = FreeSurfaceRun::new(
            TwoPhase::new(wedge_mesh(n, deadrise_deg, w, d, h, [gx, gy]), &bcs, settings).unwrap(),
            TimeStepControl {
                max_courant: 0.4,
                max_interface_courant: ico,
                max_dt: 1.0,
                max_growth: 1.2,
                max_alpha_substeps: 1,
            },
        )
        .with_whole_domain_motion(RigidBodyState::default(), vec!["wedge".into()]);
        let body = PrescribedBody::new(
            Prescribed::ConstantVelocity {
                velocity: v3(0.0, -v, 0.0),
                angular_velocity_deg: v3(0.0, 0.0, 0.0),
            },
            RigidBodyState::default().into(),
        );
        (run, body)
    });
    if let Some((run, _)) = coupled.as_mut() {
        run.solver.set_water(|x| x[1] < 0.0);
    }
    let mut dt: f64 = 1e-5;
    let mut history: Vec<(f64, f64)> = Vec::new();
    let mut bins = vec![(0.0, 0.0); (2.5 / BIN) as usize];
    loop {
        let time = coupled.as_ref().map_or(s.time, |c| c.0.solver.time);
        if time >= t_end {
            break;
        }
        let r = if let Some((run, body)) = coupled.as_mut() {
            dt = s_dt(&run.solver, ico, (dt * 1.2).min(t_end - time).max(1e-9));
            // Two outer iterations per step (redoing the step once), as a check of the restore.
            step_coupled(run, &mut [body as &mut dyn MotionModel], dt, 2, -1.0).unwrap();
            run.last
        } else {
            dt = s_dt(&s, ico, (dt * 1.2).min(t_end - s.time).max(1e-9));
            s.step(dt)
        };
        // The solver measured, and how far the apex has moved down (moving mesh).
        let (sv, shift) = match coupled.as_ref() {
            Some((run, _)) => (&run.solver, v * run.solver.time),
            None => (&s, 0.0),
        };
        if std::env::var("VOF_DEBUG").is_ok() {
            let cc = s.m.mesh.cell_centres();
            let c = (0..s.m.n_cells())
                .max_by(|&a, &b| {
                    (s.u[0].cells[a].hypot(s.u[1].cells[a])).total_cmp(&(s.u[0].cells[b].hypot(s.u[1].cells[b])))
                })
                .unwrap();
            println!(
                "t {:.2e} max |u| {:.3e} at {:?} alpha {:.3}",
                s.time, r.max_speed, cc[c], s.alpha.cells[c]
            );
        }
        assert!(
            r.max_speed.is_finite() && r.max_speed < 50.0,
            "blew up at t = {}: {r:?}",
            s.time
        );
        if sv.time > 0.5 * t_end {
            let vt = v * sv.time;
            let rho = sv.settings.phases.rho_water;
            let pts: Vec<(f64, f64)> = sv
                .patch_pressure("wedge")
                .into_iter()
                .map(|(x, p)| ((x[1] + shift) / vt - 1.0, p / (0.5 * rho * v * v)))
                .collect();
            let peak = *pts.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
            history.push(peak);
            // Time average of the profile in similarity coordinates (bins of 0.04 in η),
            // weighted by the step size.
            for (eta, cp) in pts {
                let b = ((eta + 1.0) / BIN).floor();
                if b >= 0.0 && (b as usize) < bins.len() {
                    bins[b as usize].0 += cp * dt;
                    bins[b as usize].1 += dt;
                }
            }
        }
    }
    if std::env::var("VOF_RASTER").is_ok() {
        let cc = s.m.mesh.cell_centres();
        for j in (0..26).rev() {
            let y = -0.05 + j as f64 * 0.01;
            let row: String = (0..60)
                .map(|i| {
                    let x = 0.0025 + i as f64 * 0.005;
                    if y > x * 30f64.to_radians().tan() {
                        return '#';
                    }
                    let c = (0..s.m.n_cells())
                        .min_by(|&a, &b| {
                            ((cc[a][0] - x).hypot(cc[a][1] - y)).total_cmp(&(cc[b][0] - x).hypot(cc[b][1] - y))
                        })
                        .unwrap();
                    let a = s.alpha.cells[c];
                    if a > 0.9 {
                        'W'
                    } else if a > 0.5 {
                        'w'
                    } else if a > 0.1 {
                        '.'
                    } else {
                        ' '
                    }
                })
                .collect();
            println!("{y:+.2} |{row}|");
        }
    }
    if std::env::var("VOF_LEVEL").is_ok() {
        // Water depth above y = 0 per x bin, from Σ α V / (bin width · thickness).
        let cc = s.m.mesh.cell_centres();
        let vol = s.m.mesh.cell_volumes();
        let t = s.m.mesh.bounds().1[2] - s.m.mesh.bounds().0[2];
        let mut bins = [0.0; 12];
        for c in 0..s.m.n_cells() {
            if cc[c][1] > 0.0 {
                let b = ((cc[c][0] / 0.05) as usize).min(11);
                bins[b] += s.alpha.cells[c] * vol[c] / (0.05 * t);
            }
        }
        println!(
            "water above y=0 per 5 cm bin: {:?}",
            bins.iter().map(|b| (b * 1000.0).round() / 1000.0).collect::<Vec<_>>()
        );
        let vmax = (0..s.m.n_cells())
            .map(|c| s.u[0].cells[c].hypot(s.u[1].cells[c]))
            .fold(0.0, f64::max);
        println!("max speed {vmax}");
    }
    if std::env::var("VOF_DEBUG2").is_ok() {
        let cc = s.m.mesh.cell_centres();
        for c in 0..s.m.n_cells() {
            if (cc[c][0] - 0.3).abs() < 0.006 && cc[c][1] > -0.1 {
                println!(
                    "x {:.3} y {:.4} alpha {:.3} u {:.3} v {:.3} p {:.1}",
                    cc[c][0], cc[c][1], s.alpha.cells[c], s.u[0].cells[c], s.u[1].cells[c], s.p_rgh.cells[c]
                );
            }
        }
    }
    let (sv, shift) = match coupled.as_ref() {
        Some((run, _)) => (&run.solver, v * run.solver.time),
        None => (&s, 0.0),
    };
    let rho = sv.settings.phases.rho_water;
    let vt = v * sv.time;
    let mut profile: Vec<(f64, f64)> = sv
        .patch_pressure("wedge")
        .into_iter()
        .map(|(x, p)| ((x[1] + shift) / vt - 1.0, p / (0.5 * rho * v * v)))
        .collect();
    profile.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(eta_max, cp_max) = profile.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let averaged: Vec<(f64, f64)> = bins
        .iter()
        .enumerate()
        .filter(|(_, b)| b.1 > 0.0)
        .map(|(i, b)| (-1.0 + (i as f64 + 0.5) * BIN, b.0 / b.1))
        .collect();
    let &(eta_avg, cp_avg) = averaged.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let k = history.len() as f64;
    let cp_mean = history.iter().map(|h| h.1).sum::<f64>() / k;
    let eta_mean = history.iter().map(|h| h.0).sum::<f64>() / k;
    let cp_lo = history.iter().map(|h| h.1).fold(f64::INFINITY, f64::min);
    let cp_hi = history.iter().map(|h| h.1).fold(0.0, f64::max);
    WedgeResult {
        cp_max,
        eta_max,
        cells,
        profile,
        mass_error: sv.mass_error(),
        cp_mean,
        eta_mean,
        cp_range: (cp_lo, cp_hi),
        cp_avg,
        eta_avg,
        averaged,
    }
}

#[test]
fn wedge_30_degrees_peak_pressure() {
    let grids: Vec<usize> = if std::env::var("VOF_SURVEY").is_ok() {
        vec![90, 120, 180]
    } else if let Ok(n) = std::env::var("GRID") {
        vec![n.parse().unwrap()]
    } else {
        vec![90]
    };
    for n in grids {
        let r = wedge(
            n,
            30.0,
            std::env::var("TEND").map(|v| v.parse().unwrap()).unwrap_or(0.04),
        );
        println!(
            "wedge 30° {n}x{n} ({} cells): Cp_max = {:.3} at η = {:.3} at the end; averaged profile peak {:.3} at η = {:.3}; mean peak over 2nd half {:.3} at η = {:.3}, range {:.2}–{:.2} (similarity: 6.927 at 0.4243), mass error {:.1e}",
            r.cells, r.cp_max, r.eta_max, r.cp_avg, r.eta_avg, r.cp_mean, r.eta_mean, r.cp_range.0, r.cp_range.1, r.mass_error
        );
        // Vertical force of the averaged profile on the whole wedge, per unit length:
        // F/(ρV³t) = ∫Cp dη / tan β (the pressure acts on the horizontal projection dx = Vt dη/tan β).
        let cf: f64 = r.averaged.iter().map(|(_, cp)| cp * BIN).sum::<f64>() / 30f64.to_radians().tan();
        println!("wedge 30° {n}x{n}: force coefficient of the averaged profile F/(ρV³t) = {cf:.2} (similarity: 14.139)");
        if std::env::var("VOF_PROFILE").is_ok() {
            for (e, c) in r.profile.iter().filter(|(e, _)| *e > -1.0 && *e < 1.0) {
                println!("  η = {e:.3}  Cp = {c:.3}");
            }
        }
        assert!(r.mass_error.abs() < 1e-9);
        // Zhao & Faltinsen (1993), 30° deadrise: Cp_max = 6.927 at η = z/(Vt) − 1 = 0.4243.
        // Gate on the time-averaged profile over the second half (the similarity solution is
        // steady in η); the instantaneous peak oscillates by ±15 % as the jet root crosses cells.
        let err = r.cp_avg / 6.927 - 1.0;
        assert!(
            err.abs() < 0.10,
            "averaged Cp_max {:.3} is {:.1} % off 6.927",
            r.cp_avg,
            100.0 * err
        );
        assert!(
            (r.eta_avg - 0.4243).abs() < 0.1,
            "peak at η = {:.3}, expected 0.4243",
            r.eta_avg
        );
        // The force, which the whole wetted face carries and not the peak alone.
        assert!((cf / 14.139 - 1.0).abs() < 0.05, "force {cf:.2}, expected 14.139");
    }
}

#[test]
fn wedge_on_a_moving_mesh_matches_the_wedge_frame() {
    // Same wedge, 60 x 60, once in the wedge's frame (water flows up) and once in the earth
    // frame with the whole mesh moving down through the solver contract. Galilean invariance:
    // the averaged pressure peak must agree to the discretisation's sensitivity.
    let t_end = std::env::var("TEND").map(|v| v.parse().unwrap()).unwrap_or(0.04);
    let frame = wedge_with(60, 30.0, t_end, false);
    let moving = wedge_with(60, 30.0, t_end, true);
    let d = moving.cp_avg / frame.cp_avg - 1.0;
    println!(
        "wedge frame: Cp_max {:.3} at η {:.3}; moving mesh: Cp_max {:.3} at η {:.3} ({:+.1} %), water volume error {:.1e}",
        frame.cp_avg, frame.eta_avg, moving.cp_avg, moving.eta_avg, 100.0 * d, moving.mass_error
    );
    assert!(d.abs() < 0.03, "moving mesh differs by {:.1} %", 100.0 * d);
    // The pressure is nearly level from η = 0.2 to where it falls, so its highest place says little: compare it all along the wedge.
    let mut apart = 0.0f64;
    for (&(eta, a), &(at, b)) in frame.averaged.iter().zip(&moving.averaged) {
        assert_eq!(eta, at);
        apart = apart.max((a - b).abs() / frame.cp_avg);
    }
    println!("the pressures along the wedge are at most {:.1} % of the highest apart", 100.0 * apart);
    assert!(apart < 0.06, "{:.1} % of the highest pressure apart", 100.0 * apart);
    assert!(moving.mass_error.abs() < 1e-9);
}

/// Free fall of the 30° wedge (half model) without gravity, entering at 1 m/s, with the
/// fluid force fed back to a 6-DOF body (sway only, the vertical in this 2D mesh) through
/// `step_coupled`. Returns (time, downward speed) samples and the water volume error.
fn free_fall(n: usize, mass_per_metre: f64, t_end: f64) -> (Vec<(f64, f64)>, f64, usize) {
    use fluidcraft_motion::{CouplingSettings, Dofs, Kinematics, Mat3, SixDof};
    let (w, d, h) = (0.6, 0.6, 0.25);
    let m = wedge_mesh(n, 30.0, w, d, h, [3.0, 0.3]);
    let thickness = {
        let b = m.mesh.bounds();
        b.1[2] - b.0[2]
    };
    let bcs = [
        ("symmetry", FreeSurfaceBc::Slip),
        ("side", FreeSurfaceBc::Slip),
        ("top", FreeSurfaceBc::Atmosphere(0.0)),
        (
            "bottom",
            FreeSurfaceBc::Inlet {
                velocity: [0.0; 3],
                alpha: 1.0,
            },
        ),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        gravity: [0.0; 3],
        non_orth_correctors: 1,
        ..Default::default()
    };
    let mut s = TwoPhase::new(m, &bcs, settings).unwrap();
    s.set_water(|x| x[1] < 0.0);
    let control = TimeStepControl {
        max_courant: 0.4,
        max_interface_courant: 0.25,
        max_dt: 1.0,
        max_growth: 1.2,
        max_alpha_substeps: 1,
    };
    let mut run =
        FreeSurfaceRun::new(s, control).with_whole_domain_motion(RigidBodyState::default(), vec!["wedge".into()]);
    let mass = mass_per_metre * thickness;
    let start = Kinematics {
        vel: v3(0.0, -1.0, 0.0),
        ..RigidBodyState::default().into()
    };
    let mut body = SixDof::new(mass, Mat3::diag(v3(mass, mass, mass)), start)
        .with_gravity(v3(0.0, 0.0, 0.0))
        .with_dofs(Dofs {
            sway: true,
            ..Dofs::NONE
        })
        .with_coupling(CouplingSettings::default());
    let mut dt: f64 = 1e-5;
    let mut out = Vec::new();
    let mut outer = 0;
    while run.solver.time < t_end {
        dt = run
            .solver
            .stable_dt(0.4, 0.25, (dt * 1.2).min(t_end - run.solver.time).max(1e-9));
        let info = step_coupled(&mut run, &mut [&mut body as &mut dyn MotionModel], dt, 10, 1e-7).unwrap();
        outer = outer.max(info.outer_iters);
        out.push((run.solver.time, -body.committed().vel.y));
    }
    (out, run.solver.mass_error(), outer)
}

#[test]
fn free_falling_wedge_slows_down_like_its_added_mass() {
    // The fluid–body coupling against von Kármán's momentum argument: M V0 = (M + m_a) V. The water that goes with the half wedge,
    // m_a at the depth z = ∫V dt, is what gives the force of the similarity solution at constant speed, ½·14.139 ρV²z = V dm_a/dt.
    let (m_half, t_end) = (25.0, 0.04);
    let (hist, mass_error, outer) = free_fall(60, m_half, t_end);
    let slowed = |z: f64| m_half / (m_half + 998.2 * 14.139 / 4.0 * z * z);
    let mut z = 0.0;
    let mut prev_t = 0.0;
    let mut worst: f64 = 0.0;
    for &(t, v) in &hist {
        z += v * (t - prev_t);
        prev_t = t;
        if t > 0.25 * t_end {
            worst = worst.max((v / slowed(z) - 1.0).abs());
        }
    }
    let (t1, v1) = *hist.last().unwrap();
    let v_mom = slowed(z);
    println!(
        "free-falling wedge, {m_half} kg/m (half): speed at t = {t1:.3} s {v1:.3} m/s, momentum estimate {v_mom:.3} m/s, largest difference after t_end/4 {:.1} %, up to {outer} outer iterations, water volume error {mass_error:.1e}",
        100.0 * worst
    );
    assert!(v1 < 0.95, "the wedge did not slow down: {v1}");
    assert!(
        worst < 0.03,
        "speed differs from the momentum estimate by {:.1} %",
        100.0 * worst
    );
    assert!(mass_error.abs() < 1e-9);
}

/// Points 0..=n spread over [0, 1] with the last cell `ratio` times the first.
fn spread(n: usize, ratio: f64) -> Vec<f64> {
    let q = if n > 1 { ratio.powf(1.0 / (n - 1) as f64) } else { 1.0 };
    let sizes: Vec<f64> = (0..n).map(|i| q.powi(i as i32)).collect();
    let total: f64 = sizes.iter().sum();
    let mut x = vec![0.0];
    for s in sizes {
        x.push(x.last().unwrap() + s / total);
    }
    *x.last_mut().unwrap() = 1.0;
    x
}

/// How far the side and the bottom of the water are from a wedge with a knuckle, in half-beams. Water that has to rise in a narrow tank
/// pushes back: with both three half-beams away the force of the drop test (VAL-08) was larger by up to a fifth. Twice as far as this
/// changes nothing.
const FAR: f64 = 12.0;

/// Half model of a finite wedge (deadrise β, half beam b, knuckle at k = b tan β) with vertical
/// sides above the knuckle, in a box x ∈ [0, W], y ∈ [−D, H]. Two structured regions share the
/// knuckle's vertical line: under the wedge, `nw` columns × `nw` rows from the bottom to the
/// wedge line; beside it, columns growing out to the side, the same rows up to the knuckle's
/// height and `nw / 2` rows above it to the open top. Patches: symmetry (x = 0), side (x = W),
/// bottom, top, wedge (the wedge line), wedge_side (the vertical side above the knuckle).
///
/// The cells go on to the side and downwards as far as `far`, each a quarter larger than the last.
fn knuckle_wedge_mesh(nw: usize, deadrise_deg: f64, b: f64, w: f64, d: f64, h: f64, far: f64) -> FvMesh {
    use fluidcraft_mesh::build::{build, PatchSpec};
    let tb = deadrise_deg.to_radians().tan();
    let k = b * tb;
    let nxb = nw; // beside the wedge, growing out to the side
    let nyu = nw / 2; // above the knuckle
    // Cells about the same size along the wedge; the first cell beside the knuckle matches the
    // last one under it.
    let xa = spread(nw, 1.0);
    let dx_k = b / nw as f64;
    let ratio_b = {
        // geometric growth that fills W − b with nxb cells starting at dx_k
        let (mut lo, mut hi) = (1.0f64, 2.0f64);
        for _ in 0..100 {
            let q = 0.5 * (lo + hi);
            let total = dx_k * (q.powi(nxb as i32) - 1.0) / (q - 1.0);
            if total > w - b {
                hi = q
            } else {
                lo = q
            }
        }
        0.5 * (lo + hi)
    };
    let mut xs: Vec<f64> = xa.iter().map(|u| u * b).collect();
    for i in 1..=nxb {
        let prev = *xs.last().unwrap();
        xs.push(prev + dx_k * ratio_b.powi(i as i32 - 1));
    }
    *xs.last_mut().unwrap() = w;
    // on from `from`, the last cell `size` long, to `far`
    let beyond = |from: f64, size: f64| {
        let (mut at, mut size, mut out) = (from, size, vec![]);
        while far - at > 0.6 * 1.25 * size {
            size *= 1.25;
            at += size;
            out.push(at);
        }
        if let Some(last) = out.last_mut() {
            *last = far;
        }
        out
    };
    let size = w - xs[xs.len() - 2];
    xs.extend(beyond(w, size));
    // Rows under the knuckle level: fine at the top (the wedge and the water surface), 8 times
    // coarser at the bottom; above it, growing up to the top.
    let ya = spread(nw, 1.0 / 8.0);
    let yu = spread(nyu, 6.0);
    let deep = beyond(d, d * ya[1]);
    let below = deep.len();
    let (nx, ny) = (xs.len() - 1, below + nw + nyu);
    let y_at = |i: usize, j: usize| -> f64 {
        let top = (xs[i] * tb).min(k);
        if j < below {
            -deep[below - 1 - j]
        } else if j <= below + nw {
            -d + ya[j - below] * (top + d)
        } else {
            k + yu[j - below - nw] * (h - k)
        }
    };
    let kept = |i: usize, j: usize| !(i < nw && j >= below + nw);
    let mut index = vec![usize::MAX; (nx + 1) * (ny + 1) * 2];
    let mut points = Vec::new();
    let mut pid = |i: usize, j: usize, z: usize, points: &mut Vec<[f64; 3]>| {
        let key = (j * (nx + 1) + i) * 2 + z;
        if index[key] == usize::MAX {
            index[key] = points.len();
            points.push([xs[i], y_at(i, j), z as f64 * dx_k]);
        }
        index[key]
    };
    let mut cells = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            if !kept(i, j) {
                continue;
            }
            let v: Vec<usize> = [
                (0, 0, 0),
                (1, 0, 0),
                (1, 1, 0),
                (0, 1, 0),
                (0, 0, 1),
                (1, 0, 1),
                (1, 1, 1),
                (0, 1, 1),
            ]
            .iter()
            .map(|&(a, c, z)| pid(i + a, j + c, z, &mut points))
            .collect();
            cells.push(vec![
                vec![v[0], v[3], v[2], v[1]],
                vec![v[4], v[5], v[6], v[7]],
                vec![v[0], v[1], v[5], v[4]],
                vec![v[3], v[7], v[6], v[2]],
                vec![v[0], v[4], v[7], v[3]],
                vec![v[1], v[2], v[6], v[5]],
            ]);
        }
    }
    let patches = [
        PatchSpec::new("symmetry", PatchKind::Symmetry),
        PatchSpec::new("side", PatchKind::Symmetry),
        PatchSpec::new("bottom", PatchKind::Patch),
        PatchSpec::new("top", PatchKind::Patch),
        PatchSpec::new("wedge", PatchKind::Wall),
        PatchSpec::new("wedge_side", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    let eps = 1e-9;
    let mesh = build(points, &cells, &patches, |f, pts| {
        let _ = f;
        let c: Vec<[f64; 3]> = pts.to_vec();
        let all = |g: &dyn Fn(&[f64; 3]) -> bool| c.iter().all(g);
        if all(&|p| (p[2] - c[0][2]).abs() < eps) {
            6
        } else if all(&|p| p[0].abs() < eps) {
            0
        } else if all(&|p| (p[0] - w.max(far)).abs() < eps) {
            1
        } else if all(&|p| (p[1] + d.max(far)).abs() < eps) {
            2
        } else if all(&|p| (p[1] - h).abs() < eps) {
            3
        } else if all(&|p| (p[0] - b).abs() < eps && p[1] >= k - eps) {
            5
        } else {
            4
        }
    })
    .unwrap();
    FvMesh::new(mesh)
}

/// Linear interpolation in a (x, y) table sorted by x, held constant outside it.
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

fn csv_pairs(text: &str) -> Vec<(f64, f64)> {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('t'))
        .map(|l| {
            let mut it = l.split(',').map(|x| x.trim().parse::<f64>().unwrap());
            (it.next().unwrap(), it.next().unwrap())
        })
        .collect()
}

pub struct DropResult {
    /// (t, vertical force on the 0.2 m measuring section in N, prescribed speed in m/s).
    pub history: Vec<(f64, f64, f64)>,
    pub cells: usize,
    pub mass_error: f64,
}

/// Drop test of Zhao, Faltinsen & Aarsnes (1996): a 30° wedge 0.5 m wide (keel to knuckle
/// 0.144 m) enters calm water at 6.15 m/s and slows down as measured (velocity.csv). The half
/// model moves down through water at rest on a moving mesh (whole-domain rigid motion through
/// the solver contract, a prescribed table of positions), so the run checks the moving-mesh
/// water entry the lifeboat needs. Beyond the knuckle the mesh ends in a flat top at the
/// knuckle's height, open to the atmosphere: the flow separates at the knuckle and the water
/// that rises above it leaves the domain. Gravity is left out (Froude number V²/(gB) ≈ 8; the
/// buoyancy of the wetted wedge is under 2 % of the force).
/// `n`: cells along the wedge (and rows under it).
pub fn wedge_drop(n: usize, t_end: f64) -> DropResult {
    let beta: f64 = 30.0;
    let half_beam = 0.25;
    let envf = |k: &str, v: f64| std::env::var(k).map(|x| x.parse().unwrap()).unwrap_or(v);
    let (w, d) = (envf("W", 0.75), envf("D", 0.75));
    let mut speed = csv_pairs(include_str!("../../validation/vof-wedge-drop/velocity.csv"));
    if let Ok(v) = std::env::var("CONSTV") {
        speed = vec![(0.0, v.parse().unwrap()), (1.0, v.parse().unwrap())];
    }
    // Vertical sides above the knuckle and air beside them up to the open top, so the jet
    // leaves the knuckle into air as in the test.
    let make = || knuckle_wedge_mesh(n, beta, half_beam, w, d, envf("H", 0.6), envf("FAR", FAR * half_beam));
    let cells = make().n_cells();
    let thickness = {
        let m = make();
        let b = m.mesh.bounds();
        b.1[2] - b.0[2]
    };
    let bcs = [
        ("symmetry", FreeSurfaceBc::Slip),
        ("side", FreeSurfaceBc::Slip),
        ("top", FreeSurfaceBc::Atmosphere(0.0)),
        (
            "bottom",
            FreeSurfaceBc::Inlet {
                velocity: [0.0; 3],
                alpha: 1.0,
            },
        ),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
        ("wedge_side", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        gravity: [0.0; 3],
        non_orth_correctors: 1,
        ..Default::default()
    };
    let mut s = TwoPhase::new(make(), &bcs, settings).unwrap();
    s.set_water(|x| x[1] < 0.0);
    let control = TimeStepControl {
        max_courant: 0.4,
        max_interface_courant: 0.25,
        max_dt: 1.0,
        max_growth: 1.2,
        max_alpha_substeps: 1,
    };
    let mut run = FreeSurfaceRun::new(s, control)
        .with_whole_domain_motion(RigidBodyState::default(), vec!["wedge".into(), "wedge_side".into()]);
    // Positions from the measured speed, integrated with the trapezoidal rule every 0.1 ms.
    let mut rows = Vec::new();
    let (mut y, step) = (0.0, 1e-4);
    let mut t = 0.0;
    while t <= t_end + 2.0 * step {
        rows.push(fluidcraft_motion::MotionRow {
            t,
            pos: v3(0.0, y, 0.0),
            orientation_deg: v3(0.0, 0.0, 0.0),
        });
        y -= 0.5 * step * (interp(&speed, t) + interp(&speed, t + step));
        t += step;
    }
    let mut body = PrescribedBody::new(Prescribed::Table { rows }, RigidBodyState::default().into());
    let mut dt: f64 = 1e-6;
    let mut history = Vec::new();
    while run.solver.time < t_end {
        dt = s_dt(&run.solver, 0.25, (dt * 1.2).min(t_end - run.solver.time).max(1e-9));
        step_coupled(&mut run, &mut [&mut body as &mut dyn MotionModel], dt, 2, -1.0).unwrap();
        assert!(
            run.last.max_speed.is_finite() && run.last.max_speed < 200.0,
            "blew up at t = {}: {:?}",
            run.solver.time,
            run.last
        );
        let f = run.wall_force(&["wedge".into(), "wedge_side".into()]);
        // Half model per unit thickness → whole wedge → the 0.2 m measuring section.
        let section = f[1] / thickness * 2.0 * 0.2;
        history.push((run.solver.time, section, interp(&speed, run.solver.time)));
    }
    if std::env::var("VOF_RASTER").is_ok() {
        // α around the knuckle in the mesh frame: W ≥ 0.9, w ≥ 0.5, . ≥ 0.1, # the body.
        let sv = &run.solver;
        let cc = sv.m.mesh.cell_centres();
        let tb = beta.to_radians().tan();
        // The cell centres move with the mesh: shift by the apex's depth.
        let depth = {
            let (mut z, mut t) = (0.0, 0.0);
            while t < sv.time {
                let h = (sv.time - t).min(1e-5);
                z += h * interp(&speed, t + 0.5 * h);
                t += h;
            }
            z
        };
        println!(
            "apex {depth:.4} m below the calm level at t = {:.4} s (rows: height above the apex)",
            sv.time
        );
        for j in (0..36).rev() {
            let y = 0.0 + j as f64 * 0.0075;
            let dxr = std::env::var("RASTER_DX").map(|v| v.parse().unwrap()).unwrap_or(0.005);
            let row: String = (0..70)
                .map(|i| {
                    let x = 0.5 * dxr + i as f64 * dxr;
                    if x < half_beam && y > x * tb {
                        return '#';
                    }
                    let ye = y - depth;
                    let c = (0..sv.m.n_cells())
                        .min_by(|&a, &b| {
                            ((cc[a][0] - x).hypot(cc[a][1] - ye)).total_cmp(&(cc[b][0] - x).hypot(cc[b][1] - ye))
                        })
                        .unwrap();
                    let a = sv.alpha.cells[c];
                    if a > 0.9 {
                        'W'
                    } else if a > 0.5 {
                        'w'
                    } else if a > 0.1 {
                        '.'
                    } else {
                        ' '
                    }
                })
                .collect();
            println!("{y:+.3} |{row}|");
        }
    }
    DropResult {
        history,
        cells,
        mass_error: run.solver.mass_error(),
    }
}

pub struct DropComparison {
    /// Peak of the computed force over the measured peak, minus 1.
    pub peak: f64,
    /// Time of the computed peak minus the measured one, s.
    pub shift: f64,
    /// RMS difference over the whole record, over the measured peak.
    pub rms: f64,
    /// Mean of computed / measured force over the impact phase (1–10 ms, before the jet reaches
    /// the knuckle), where the flow is that of a 2D wedge and self-similar but for the slowing down.
    pub impact_ratio: f64,
    /// Mean of the computed force over that of a wedge without ends ([`without_ends`]), 4–12 ms.
    pub over_2d: f64,
}

/// The force on the measuring section (N) at the depth `z` and the speed `v`, changing by `a`, if the wedge had no ends, until
/// the flow comes to its knuckle: the similarity solution's 14.139 ρv²z, and half of that coefficient times ρz²a for the water that goes with
/// the wedge (von Kármán's argument: the force is the rate of change of ½·14.139 ρz²v).
fn without_ends(z: f64, v: f64, a: f64) -> f64 {
    0.2 * 998.2 * 14.139 * (v * v * z + 0.5 * z * z * a)
}

/// Compare a force history with the measurement. The computed history is averaged over 0.25 ms
/// windows first: VOF slamming forces carry cell-crossing noise that the measurement's
/// transducers and filtering do not show.
pub fn compare_drop(history: &[(f64, f64, f64)]) -> DropComparison {
    let reference = csv_pairs(include_str!("../../validation/vof-wedge-drop/reference.csv"));
    let smooth = |t: f64| {
        let w: Vec<f64> = history
            .iter()
            .filter(|h| (h.0 - t).abs() <= 1.25e-4)
            .map(|h| h.1)
            .collect();
        w.iter().sum::<f64>() / w.len().max(1) as f64
    };
    let &(t_ref, f_ref) = reference.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let t_last = history.last().unwrap().0;
    let mut peak = (0.0, 0.0);
    let mut t = 2.5e-4;
    while t < t_last - 1.25e-4 {
        let f = smooth(t);
        if f > peak.1 {
            peak = (t, f);
        }
        t += 5e-5;
    }
    let (mut sq, mut k) = (0.0, 0.0);
    let (mut ratio, mut kr) = (0.0f64, 0.0f64);
    for &(t, f) in reference.iter().filter(|r| r.0 < t_last - 1.25e-4) {
        let c = smooth(t);
        sq += (c - f).powi(2);
        k += 1.0;
        if (1e-3..=1e-2).contains(&t) {
            ratio += c / f;
            kr += 1.0;
        }
    }
    let speed: Vec<(f64, f64)> = history.iter().map(|h| (h.0, h.2)).collect();
    let (mut z, mut before, mut over_2d) = (0.0, (0.0, speed[0].1), vec![]);
    for &(t, v) in &speed {
        z += 0.5 * (t - before.0) * (v + before.1);
        before = (t, v);
        if (4e-3..=1.2e-2).contains(&t) && t + 1.5e-3 < t_last {
            // (over 3 ms, as the measured speed is one of points)
            let a = (interp(&speed, t + 1.5e-3) - interp(&speed, t - 1.5e-3)) / 3e-3;
            over_2d.push(smooth(t) / without_ends(z, v, a));
        }
    }
    DropComparison {
        over_2d: over_2d.iter().sum::<f64>() / over_2d.len() as f64,
        peak: peak.1 / f_ref - 1.0,
        shift: peak.0 - t_ref,
        rms: (sq / k).sqrt() / f_ref,
        impact_ratio: ratio / kr.max(1.0),
    }
}

#[test]
fn wedge_drop_test_force() {
    let grids: Vec<usize> = if std::env::var("VOF_SURVEY").is_ok() {
        vec![30, 45, 60]
    } else if let Ok(n) = std::env::var("GRID") {
        vec![n.parse().unwrap()]
    } else {
        vec![30]
    };
    let t_end = std::env::var("TEND").map(|v| v.parse().unwrap()).unwrap_or(0.025);
    for n in grids {
        let r = wedge_drop(n, t_end);
        let c = compare_drop(&r.history);
        println!(
            "wedge drop, {n} cells along the wedge ({} cells): impact phase (1-10 ms) at {:.3} x the measured force and (4-12 ms) {:.3} x that of a wedge without ends; peak force {:+.1} % against the measurement, {:+.2} ms off; RMS difference {:.1} % of the measured peak; water volume error {:.1e}",
            r.cells,
            c.impact_ratio,
            c.over_2d,
            100.0 * c.peak,
            1e3 * c.shift,
            100.0 * c.rms,
            r.mass_error
        );
        if let Ok(dir) = std::env::var("VOF_WRITE") {
            std::fs::create_dir_all(&dir).unwrap();
            let mut f = String::from("t,force,velocity\n");
            for (t, force, v) in &r.history {
                f.push_str(&format!("{t:.6},{force:.2},{v:.4}\n"));
            }
            std::fs::write(format!("{dir}/wedge_drop_n{n}.csv"), f).unwrap();
        }
        assert!(r.mass_error.abs() < 1e-9);
        // Status "partial" (README): in the impact phase the 2D computation stays 7 to 13 % above the force measured on the 3D model,
        // whose water escapes past its ends, and before the flow leaves the knuckle it rises to 1.4 to 1.5 times the measured peak,
        // as that of a wedge without ends does. These gates hold the present level and the timing, so a change that moves the result
        // is seen.
        if t_end >= 0.02 {
            assert!((0.97..1.20).contains(&c.impact_ratio), "impact phase at {:.3} x the measurement (was 1.07, 1.13 and 1.12 on 30, 45 and 60 cells)", c.impact_ratio);
            assert!((0.90..1.05).contains(&c.over_2d), "4 to 12 ms: {:.3} x the force of a wedge without ends (was 1.00, 1.00 and 0.99)", c.over_2d);
            assert!(c.peak < 0.65, "peak force {:+.1} % off the drop test", 100.0 * c.peak);
            assert!(c.shift.abs() < 1.5e-3, "peak {:+.2} ms off", 1e3 * c.shift);
        }
    }
}

/// One measured run of the TalTech wedge slamming tests (validation/vof-taltech-wedge): time
/// from impact, drop speed and the pressure of P1..P8 on both bottoms.
pub struct TaltechRun {
    pub speed: Vec<(f64, f64)>,
    /// (t, [P1..P8] stiffened, [P1..P8] unstiffened) in kPa.
    pub pressure: Vec<(f64, [f64; 8], [f64; 8])>,
}

pub fn taltech_run(name: &str) -> TaltechRun {
    let path = format!(
        "{}/../validation/vof-taltech-wedge/run_{name}.csv",
        env!("CARGO_MANIFEST_DIR")
    );
    // without the repository (the Windows package): the file of the same name in the working folder
    let path = if std::path::Path::new(&path).exists() { path } else { format!("run_{name}.csv") };
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut speed = Vec::new();
    let mut pressure = Vec::new();
    for l in text.lines().skip(1) {
        let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect();
        speed.push((v[0], v[1]));
        let mut s = [0.0; 8];
        let mut u = [0.0; 8];
        s.copy_from_slice(&v[2..10]);
        u.copy_from_slice(&v[10..18]);
        pressure.push((v[0], s, u));
    }
    TaltechRun { speed, pressure }
}

pub struct SectionResult {
    /// (t, speed, pressure at the four sensors of the section in kPa, vertical force on the
    /// whole section in N per metre of length).
    pub history: Vec<(f64, f64, [f64; 4], f64)>,
    pub cells: usize,
    pub mass_error: f64,
}

/// A 2D section of the TalTech wedge (Data in Brief 56, 110818): bottom at deadrise `beta_deg`
/// out to the chine 0.4698 m from the keel, vertical sides above it, moved down through water at
/// rest along the measured drop speed `speed` (t from impact, m/s). Pressure is read at the four
/// sensors of the section, 83.3, 166.6, 249.9 and 333.2 mm from the keel along the bottom, as
/// the mean over the 8.6 mm sensing face. No gravity (as for VAL-08; the hydrostatic pressure at
/// the jet root, where the peak sits, is small).
pub fn taltech_section(n: usize, beta_deg: f64, speed: &[(f64, f64)], t_end: f64) -> SectionResult {
    let half_beam = 0.4698;
    let envf = |k: &str, v: f64| std::env::var(k).map(|x| x.parse().unwrap()).unwrap_or(v);
    let (w, d, h) = (envf("W", 1.4), envf("D", 1.4), envf("H", 0.7));
    let make = || knuckle_wedge_mesh(n, beta_deg, half_beam, w, d, h, envf("FAR", FAR * half_beam));
    let cells = make().n_cells();
    let thickness = {
        let m = make();
        let b = m.mesh.bounds();
        b.1[2] - b.0[2]
    };
    let bcs = [
        ("symmetry", FreeSurfaceBc::Slip),
        ("side", FreeSurfaceBc::Slip),
        ("top", FreeSurfaceBc::Atmosphere(0.0)),
        (
            "bottom",
            FreeSurfaceBc::Inlet {
                velocity: [0.0; 3],
                alpha: 1.0,
            },
        ),
        ("wedge", FreeSurfaceBc::Wall([0.0; 3])),
        ("wedge_side", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut settings = Settings {
        gravity: [0.0; 3],
        non_orth_correctors: 1,
        ..Default::default()
    };
    // Fresh water at 17 °C, as in the tests.
    settings.phases.rho_water = 998.77;
    let mut s = TwoPhase::new(make(), &bcs, settings).unwrap();
    s.set_water(|x| x[1] < 0.0);
    let control = TimeStepControl {
        max_courant: 0.4,
        max_interface_courant: 0.25,
        max_dt: 1.0,
        max_growth: 1.2,
        max_alpha_substeps: 1,
    };
    let mut run = FreeSurfaceRun::new(s, control)
        .with_whole_domain_motion(RigidBodyState::default(), vec!["wedge".into(), "wedge_side".into()]);
    let mut rows = Vec::new();
    let (mut y, step) = (0.0, 1e-4);
    let mut t = 0.0;
    while t <= t_end + 2.0 * step {
        rows.push(fluidcraft_motion::MotionRow {
            t,
            pos: v3(0.0, y, 0.0),
            orientation_deg: v3(0.0, 0.0, 0.0),
        });
        y -= 0.5 * step * (interp(speed, t) + interp(speed, t + step));
        t += step;
    }
    let mut body = PrescribedBody::new(Prescribed::Table { rows }, RigidBodyState::default().into());
    let (cb, sb) = (beta_deg.to_radians().cos(), beta_deg.to_radians().sin());
    let _ = sb;
    let mut dt: f64 = 1e-6;
    let mut history = Vec::new();
    while run.solver.time < t_end {
        dt = s_dt(&run.solver, 0.25, (dt * 1.2).min(t_end - run.solver.time).max(1e-9));
        step_coupled(&mut run, &mut [&mut body as &mut dyn MotionModel], dt, 2, -1.0).unwrap();
        assert!(
            run.last.max_speed.is_finite() && run.last.max_speed < 300.0,
            "blew up at t = {}: {:?}",
            run.solver.time,
            run.last
        );
        let mut wall: Vec<(f64, f64)> = run
            .solver
            .patch_pressure("wedge")
            .into_iter()
            .map(|(x, p)| (x[0], p))
            .collect();
        wall.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut probes = [0.0; 4];
        for (k, p) in probes.iter_mut().enumerate() {
            let s0 = 0.0833 * (k + 1) as f64;
            // mean over the sensing face, 8.6 mm across
            *p = (-2..=2)
                .map(|i| interp(&wall, (s0 + 0.00215 * i as f64) * cb))
                .sum::<f64>()
                / 5.0
                / 1e3;
        }
        let f = run.wall_force(&["wedge".into(), "wedge_side".into()]);
        history.push((
            run.solver.time,
            interp(speed, run.solver.time),
            probes,
            2.0 * f[1] / thickness,
        ));
    }
    SectionResult {
        history,
        cells,
        mass_error: run.solver.mass_error(),
    }
}

/// Measured peaks at the section's four sensors (kPa): the mean of the stiffened and the
/// unstiffened bottom, which mirror each other.
fn taltech_measured_peaks(run: &TaltechRun, section: usize) -> [f64; 4] {
    let mut out = [0.0; 4];
    for (k, o) in out.iter_mut().enumerate() {
        let i = 4 * section + k;
        let s = run.pressure.iter().map(|r| r.1[i]).fold(f64::MIN, f64::max);
        let u = run.pressure.iter().map(|r| r.2[i]).fold(f64::MIN, f64::max);
        *o = 0.5 * (s + u);
    }
    out
}

#[test]
fn taltech_wedge_sections() {
    let n: usize = std::env::var("GRID").map(|v| v.parse().unwrap()).unwrap_or(40);
    let t_end = std::env::var("TEND").map(|v| v.parse().unwrap()).unwrap_or(0.03);
    let runs: Vec<String> = std::env::var("RUNS")
        .map(|v| v.split(',').map(String::from).collect())
        .unwrap_or_else(|_| vec!["m1_H100".into()]);
    for name in &runs {
        let run = taltech_run(name);
        let speed: Vec<(f64, f64)> = run.speed.iter().copied().filter(|r| r.0 >= 0.0).collect();
        // Section A-A (27°): P1-P4; section B-B (23.5°): P5-P8.
        for (sec, beta) in [(0usize, 27.0), (1, 23.5)] {
            let r = taltech_section(n, beta, &speed, t_end);
            let measured = taltech_measured_peaks(&run, sec);
            let mut ratios = [0.0; 4];
            let mut line = format!(
                "taltech {name}, {beta}° section, {n} cells along the bottom ({} cells):",
                r.cells
            );
            for k in 0..4 {
                // 0.25 ms running mean (VOF wall pressures carry cell noise; the sensors were
                // low-pass filtered), skipping the first millisecond: the mesh starts at full
                // speed, and the water's added mass answers that jump with a pulse.
                let series: Vec<(f64, f64)> = r.history.iter().map(|h| (h.0, h.2[k])).collect();
                let (tp, pp) = running_mean(&series, 1.25e-4)
                    .into_iter()
                    .filter(|h| h.0 > 1e-3)
                    .fold((0.0, f64::MIN), |a, b| if b.1 > a.1 { b } else { a });
                ratios[k] = pp / measured[k];
                line += &format!(
                    " P{} {:.1} kPa at {:.1} ms (measured {:.1}, x{:.2});",
                    4 * sec + k + 1,
                    pp,
                    1e3 * tp,
                    measured[k],
                    pp / measured[k]
                );
            }
            println!("{line} water volume error {:.1e}", r.mass_error);
            if let Ok(dir) = std::env::var("VOF_WRITE") {
                std::fs::create_dir_all(&dir).unwrap();
                let mut f = String::from("t,speed,p1,p2,p3,p4,force_per_m\n");
                for (t, v, p, force) in &r.history {
                    f.push_str(&format!(
                        "{t:.6},{v:.4},{:.3},{:.3},{:.3},{:.3},{force:.1}\n",
                        p[0], p[1], p[2], p[3]
                    ));
                }
                std::fs::write(format!("{dir}/section_{name}_b{}_n{n}.csv", (beta * 10.0) as i32), f).unwrap();
            }
            assert!(r.mass_error.abs() < 1e-9);
            // Status "partial" (README): next to the keel the 2D section matches the measured
            // peak; farther out it is too high, as the water escapes along the 1.5 m long wedge
            // in the test. The gates hold today's level on 40 cells for the sensor nearest the
            // keel (P1 0.75, P5 0.86), so a change is noticed.
            if n == 40 && name == "m1_H100" {
                let band = if sec == 0 { 0.65..0.85 } else { 0.76..0.96 };
                assert!(
                    band.contains(&ratios[0]),
                    "P{} at {:.2} x the measured peak",
                    4 * sec + 1,
                    ratios[0]
                );
            }
        }
    }
}

/// Mean over ±`h` around each sample of an (t, value) series.
fn running_mean(series: &[(f64, f64)], h: f64) -> Vec<(f64, f64)> {
    let (mut lo, mut hi, mut sum) = (0usize, 0usize, 0.0);
    series
        .iter()
        .map(|&(t, _)| {
            while hi < series.len() && series[hi].0 <= t + h {
                sum += series[hi].1;
                hi += 1;
            }
            while series[lo].0 < t - h {
                sum -= series[lo].1;
                lo += 1;
            }
            (t, sum / (hi - lo) as f64)
        })
        .collect()
}

/// Strip estimate of the vertical force on the whole TalTech wedge: 2D sections at the end and
/// middle deadrise angles (20°, 25°, 30°; the deadrise varies linearly along the 1.5 m length),
/// combined with Simpson's rule, against m (a + g) from the drop's IMU. Run with
/// `cargo test --release -p fluidcraft-fv --test vof_wedge taltech_strip -- --ignored --nocapture`.
#[test]
#[ignore]
fn taltech_strip_force() {
    let n: usize = std::env::var("GRID").map(|v| v.parse().unwrap()).unwrap_or(60);
    let t_end = std::env::var("TEND").map(|v| v.parse().unwrap()).unwrap_or(0.05);
    let name = std::env::var("RUN").unwrap_or_else(|_| "m1_H100".into());
    let run = taltech_run(&name);
    let speed: Vec<(f64, f64)> = run.speed.iter().copied().filter(|r| r.0 >= 0.0).collect();
    let mut forces = Vec::new();
    for beta in [20.0, 25.0, 30.0] {
        let r = taltech_section(n, beta, &speed, t_end);
        forces.push(r.history.iter().map(|h| (h.0, h.3)).collect::<Vec<_>>());
    }
    let mut out = String::from("t,force_20,force_25,force_30,total\n");
    let mut whole = Vec::new();
    for &(t, f25) in &forces[1] {
        let f20 = interp(&forces[0], t);
        let f30 = interp(&forces[2], t);
        let total = 1.5 / 6.0 * (f20 + 4.0 * f25 + f30);
        whole.push((t, total));
        out.push_str(&format!("{t:.6},{f20:.1},{f25:.1},{f30:.1},{total:.1}\n"));
    }
    // of the 0.25 and 1 ms running means: a single step's force carries the noise of the cells
    let peak = [1.25e-4, 5e-4].map(|h| running_mean(&whole, h).into_iter().filter(|q| q.0 > 1e-3).fold((0.0, f64::MIN), |a, b| if b.1 > a.1 { b } else { a }));
    println!(
        "taltech {name} strip force, {n} cells: peak {:.0} N at {:.1} ms (0.25 ms mean), {:.0} N at {:.1} ms (1 ms mean)",
        peak[0].1,
        1e3 * peak[0].0,
        peak[1].1,
        1e3 * peak[1].0
    );
    if let Ok(dir) = std::env::var("VOF_WRITE") {
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(format!("{dir}/strip_{name}_n{n}.csv"), out).unwrap();
    }
}
