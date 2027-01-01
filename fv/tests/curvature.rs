// SPDX-License-Identifier: AGPL-3.0-or-later
//! The curvature correction of SST and Spalart–Allmaras (Spalart & Shur 1997; Shur et al. 2000;
//! Smirnov & Menter 2009), on two flows whose answer is known in kind:
//!
//! * circular Couette flow, u_θ = A r + B/r between a cylinder of radius R₁ and one of radius
//!   R₂: with the inner cylinder turning, the angular momentum r u_θ falls outwards and the flow
//!   is centrifugally unstable (Rayleigh's criterion), so the correction raises the production;
//!   with the outer one turning it rises outwards, the flow is stable and the production falls.
//!   For the exact flow the factor has a closed form (below), which the discrete one has to
//!   match, seen from a frame at rest or from a frame that turns;
//! * a plane channel turning about the spanwise axis (Johnston, Halleen & Lezius 1972;
//!   Kristoffersen & Andersson 1993): rotation stabilises the side where the shear's vorticity
//!   runs with the frame's rotation and destabilises the other side, so the turbulence is
//!   damped on one side and kept up on the other.

use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::field::Bc;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::curvature::{f_rotation, Curvature, Form};
use fluidcraft_fv::turbulence::{Inflow, Model, TurbBc, Turbulence, WallTreatment};
use fluidcraft_fv::{FvMesh, ScalarField, V3};
use fluidcraft_mesh::block::{hex_faces, BlockMesh};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::periodic::{couple, PeriodicKind, PeriodicSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::f64::consts::PI;

const R1: f64 = 0.5;
const R2: f64 = 1.0;
const DEPTH: f64 = 0.1;

/// A 2D annulus R₁ < r < R₂ (one cell deep), `nt` cells round and `nr` across: patches inner,
/// outer and frontAndBack.
fn annulus(nt: usize, nr: usize) -> PolyMesh {
    let pid = |i: usize, j: usize, k: usize| i % nt + nt * (j + (nr + 1) * k);
    let mut pts = vec![];
    for z in [0.0, DEPTH] {
        for j in 0..=nr {
            let r = R1 + (R2 - R1) * j as f64 / nr as f64;
            for i in 0..nt {
                let t = 2.0 * PI * i as f64 / nt as f64;
                pts.push([r * t.cos(), r * t.sin(), z]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..nr {
        for i in 0..nt {
            cells.push(hex_faces(&[
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ]));
        }
    }
    let specs = [
        PatchSpec::new("inner", PatchKind::Wall),
        PatchSpec::new("outer", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    build(pts, &cells, &specs, |_, p| {
        let radius = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        if p.iter().all(|q| q[2].abs() < 1e-12) || p.iter().all(|q| (q[2] - DEPTH).abs() < 1e-12) {
            2
        } else if p.iter().all(|q| (radius(q) - R1).abs() < 1e-9) {
            0
        } else {
            1
        }
    })
    .unwrap()
}

/// Circular Couette flow u_θ = A r + B/r with the inner cylinder turning at `w1` and the outer
/// one at `w2` (rad/s).
#[derive(Clone, Copy)]
struct Couette {
    a: f64,
    b: f64,
}

impl Couette {
    fn new(w1: f64, w2: f64) -> Couette {
        let d = R2 * R2 - R1 * R1;
        Couette {
            a: (w2 * R2 * R2 - w1 * R1 * R1) / d,
            b: (w1 - w2) * R1 * R1 * R2 * R2 / d,
        }
    }

    fn velocity(&self, x: V3) -> V3 {
        let r2 = x[0] * x[0] + x[1] * x[1];
        let q = self.a + self.b / r2; // u_θ / r
        [-q * x[1], q * x[0], 0.0]
    }

    /// ∇u, g[i][j] = ∂u_i/∂x_j.
    fn gradient(&self, x: V3) -> [V3; 3] {
        let (xx, yy) = (x[0], x[1]);
        let r2 = xx * xx + yy * yy;
        let q = self.a + self.b / r2;
        // ∂q/∂x = −2B x/r⁴
        let (qx, qy) = (
            -2.0 * self.b * xx / (r2 * r2),
            -2.0 * self.b * yy / (r2 * r2),
        );
        [
            [-qx * yy, -qy * yy - q, 0.0],
            [q + qx * xx, qy * xx, 0.0],
            [0.0; 3],
        ]
    }

    /// The unlimited f_rotation of the exact flow at radius `r`: S = 2|B|/r², W = 2|A|, and
    /// following a particle S turns with it at u_θ/r, so 2 W_ik S_jk DS_ij/Dt = 4 ζ b² q with
    /// the vorticity ζ = 2A, b = S_rθ = −B/r² and q = u_θ/r.
    fn f_rotation(&self, form: Form, r: f64, omega: f64) -> f64 {
        let (s, w) = (2.0 * self.b.abs() / (r * r), 2.0 * self.a.abs());
        let (b, q) = (-self.b / (r * r), self.a + self.b / (r * r));
        let num = 4.0 * (2.0 * self.a) * b * b * q;
        let rt = match form {
            Form::SpalartAllmaras => num / (0.5 * (s * s + w * w)).powi(2),
            Form::Sst => num / (w * (s * s).max(0.09 * omega * omega).powf(1.5)),
        };
        f_rotation(form.constants(), s, w, rt)
    }
}

/// The factor of the exact flow `flow` on `m`, seen from a frame turning at `frame` (rad/s,
/// about z), with C_scale = 0.01 so that it stays within the limits: (f − 1)/0.01 is
/// f_rotation − 1.
fn discrete(m: &FvMesh, flow: Couette, form: Form, frame: f64) -> Vec<f64> {
    let model = match form {
        Form::Sst => Model::KOmegaSst,
        Form::SpalartAllmaras => Model::SpalartAllmaras,
    };
    let (fc, sf, cc) = (
        m.mesh.face_centres(),
        m.mesh.face_areas(),
        m.mesh.cell_centres(),
    );
    // the flux relative to the frame, as the solver carries turbulence in a rotating zone
    let flux: Vec<f64> = (0..m.mesh.n_faces())
        .map(|f| {
            let (u, x) = (flow.velocity(fc[f]), fc[f]);
            let rel = [u[0] + frame * x[1], u[1] - frame * x[0], u[2]];
            (0..3).map(|i| rel[i] * sf[f][i]).sum()
        })
        .collect();
    let grad: Vec<Vec<V3>> = (0..3)
        .map(|i| cc.iter().map(|x| flow.gradient(*x)[i]).collect())
        .collect();
    let mut c = Curvature::new(model, m.n_cells(), 0.01).unwrap();
    if frame != 0.0 {
        let all: Vec<usize> = (0..m.n_cells()).collect();
        c.add_frame([0.0, 0.0, frame], &all);
    }
    let omega = vec![0.0; m.n_cells()];
    c.update(m, &flux, &grad, None, Some(&omega));
    c.factor.iter().map(|f| 1.0 + (f - 1.0) / 0.01).collect()
}

#[test]
fn couette_flow_has_the_factor_of_the_exact_solution_in_any_frame() {
    let m = FvMesh::new(annulus(256, 12));
    let cc = m.mesh.cell_centres().to_vec();
    for (flow, raised) in [
        (Couette::new(1.0, 0.0), true),
        (Couette::new(0.0, 1.0), false),
    ] {
        for form in [Form::SpalartAllmaras, Form::Sst] {
            let at_rest = discrete(&m, flow, form, 0.0);
            // seen from a frame turning at 0.7 rad/s the flux is the one relative to the frame,
            // and the frame's term turns S's components
            let turning = discrete(&m, flow, form, 0.7);
            let (mut rest_error, mut turning_error) = (0.0_f64, 0.0_f64);
            for (c, x) in cc.iter().enumerate() {
                let r = x[0].hypot(x[1]);
                let want = flow.f_rotation(form, r, 0.0);
                // Rayleigh: unstable with the inner cylinder turning, stable with the outer
                assert_eq!(want > 1.0, raised, "{form:?} r {r}: {want}");
                let scale = (want - 1.0).abs().max(0.1);
                rest_error = rest_error.max((at_rest[c] - want).abs() / scale);
                turning_error = turning_error.max((turning[c] - want).abs() / scale);
            }
            // second order in the cell size; the turning frame's convective part is larger
            // than the whole where the fluid nearly stands (by the outer cylinder), and so is
            // its error
            assert!(
                rest_error < 0.01,
                "{form:?}, raised {raised}: largest error {rest_error} of f_rotation − 1"
            );
            assert!(turning_error < 0.02, "{form:?}, raised {raised}: largest error {turning_error} of f_rotation − 1 seen from the frame");
        }
    }
}

/// The first `n` of the `nt` cells round of [`annulus`], their two sides joined as a rotational
/// periodic pair; cell i + n j is cell i + nt j of the whole ring.
fn sector(n: usize, nt: usize, nr: usize) -> PolyMesh {
    let pid = |i: usize, j: usize, k: usize| i + (n + 1) * (j + (nr + 1) * k);
    let mut pts = vec![];
    for z in [0.0, DEPTH] {
        for j in 0..=nr {
            let r = R1 + (R2 - R1) * j as f64 / nr as f64;
            for i in 0..=n {
                let t = 2.0 * PI * i as f64 / nt as f64;
                pts.push([r * t.cos(), r * t.sin(), z]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..nr {
        for i in 0..n {
            cells.push(hex_faces(&[
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ]));
        }
    }
    let specs = [
        PatchSpec::new("inner", PatchKind::Wall),
        PatchSpec::new("outer", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
        PatchSpec::new("first", PatchKind::Patch),
        PatchSpec::new("last", PatchKind::Patch),
    ];
    let end = 2.0 * PI * n as f64 / nt as f64;
    let mesh = build(pts, &cells, &specs, |_, p| {
        let radius = |q: &[f64; 3]| q[0].hypot(q[1]);
        let angle = |q: &[f64; 3]| q[1].atan2(q[0]);
        if p.iter().all(|q| q[2].abs() < 1e-12) || p.iter().all(|q| (q[2] - DEPTH).abs() < 1e-12) {
            2
        } else if p.iter().all(|q| (radius(q) - R1).abs() < 1e-9) {
            0
        } else if p.iter().all(|q| (radius(q) - R2).abs() < 1e-9) {
            1
        } else if p.iter().all(|q| angle(q).abs() < 1e-9) {
            3
        } else {
            assert!(p.iter().all(|q| (angle(q) - end).abs() < 1e-9));
            4
        }
    })
    .unwrap();
    let pair = PeriodicSpec {
        name: "period".into(),
        side_a: vec!["first".into()],
        side_b: vec!["last".into()],
        kind: PeriodicKind::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: None },
    };
    couple(&mesh, &[pair]).unwrap().mesh
}

#[test]
fn a_sector_closed_by_a_rotational_pair_has_the_factor_of_the_whole_ring() {
    // the change of S along the flow is made of the two cells beside each face; beside the
    // pair one of them is at the other side of the sector, where S has other components
    let (n, nt, nr) = (16, 128, 12);
    let (ring, part) = (FvMesh::new(annulus(nt, nr)), FvMesh::new(sector(n, nt, nr)));
    for flow in [Couette::new(1.0, 0.0), Couette::new(0.0, 1.0)] {
        for form in [Form::SpalartAllmaras, Form::Sst] {
            for frame in [0.0, 0.7] {
                let (want, got) = (discrete(&ring, flow, form, frame), discrete(&part, flow, form, frame));
                let mut worst = 0.0_f64;
                for j in 0..nr {
                    for i in 0..n {
                        worst = worst.max((got[i + n * j] - want[i + nt * j]).abs());
                    }
                }
                assert!(worst < 1e-8, "{form:?}, frame {frame}: the factors differ by {worst}");
            }
        }
    }
}

/// A plane channel −1 < y < 1 of one cell along the flow, `ny` cells across, with no-slip walls
/// at y = ±1, turning at `rot` (rad/s) about z with the fluid in it; the velocity seen from the
/// channel is a fully developed profile along x, U(y) = (1 − |y|)^(1/7). Returns the eddy
/// viscosity of each cell after the turbulence model has settled on that flow, with the
/// curvature correction or without.
fn rotating_channel(model: Model, ny: usize, rot: f64, corrected: bool) -> Vec<f64> {
    let mesh = BlockMesh::new_2d(1, ny, [0.0, -1.0], [0.1, 1.0], 0.1)
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let m = FvMesh::new(mesh);
    let nu = 1e-4;
    let profile = |y: f64| (1.0 - y.abs()).max(0.0).powf(1.0 / 7.0);
    // the absolute velocity: the channel's own plus the frame's Ω × r
    let absolute = |x: V3| [profile(x[1]) - rot * x[1], rot * x[0], 0.0];
    let mut u = [0, 1, 2].map(|_| ScalarField::uniform(&m, "u", 0.0, Bc::Fixed));
    let (cc, fc, sf) = (
        m.mesh.cell_centres(),
        m.mesh.face_centres(),
        m.mesh.face_areas(),
    );
    let ni = m.n_internal();
    for (i, ui) in u.iter_mut().enumerate() {
        for (cell, &x) in ui.cells.iter_mut().zip(cc.iter()) {
            *cell = absolute(x)[i];
        }
        for (face, &x) in ui.boundary.iter_mut().zip(&fc[ni..]) {
            *face = absolute(x)[i];
        }
    }
    // turbulence is carried with the flux relative to the frame
    let flux: Vec<f64> = (0..m.mesh.n_faces())
        .map(|f| profile(fc[f][1]) * sf[f][0])
        .collect();
    let bcs: Vec<TurbBc> = m
        .mesh
        .patches()
        .iter()
        .map(|p| match p.kind {
            PatchKind::Wall => TurbBc::Wall,
            PatchKind::Empty => TurbBc::Empty,
            _ => TurbBc::ZeroGradient,
        })
        .collect();
    let start = Inflow::from_intensity(1.0, 0.05, 10.0, nu);
    let mut t = Turbulence::new(&m, model, WallTreatment::AllYPlus, &bcs, start, nu).unwrap();
    if corrected {
        let mut c = Curvature::new(model, m.n_cells(), 1.0).unwrap();
        let all: Vec<usize> = (0..m.n_cells()).collect();
        c.add_frame([0.0, 0.0, rot], &all);
        t.curvature = Some(c);
    }
    for _ in 0..600 {
        t.update(&m, &flux, &u, nu, None, (None, None));
    }
    let nut = t.nut().to_vec();
    assert!(nut.iter().all(|v| v.is_finite() && *v >= 0.0), "{nut:?}");
    nut
}

#[test]
fn a_rotating_channel_damps_turbulence_on_its_stable_side() {
    // Ω > 0 about z with the flow along +x: below the centre line, where the shear is strong,
    // its vorticity runs against the frame's rotation (unstable, 0 < 2Ω/σ < 1), above the
    // centre line with it (stable). The rotation number 2Ωh/U_b is about 0.2.
    let ny = 40;
    let half = |v: &[f64], lower: bool| -> f64 {
        let cells = if lower { &v[..ny / 2] } else { &v[ny / 2..] };
        cells.iter().sum::<f64>() / cells.len() as f64
    };
    for model in [Model::KOmegaSst, Model::SpalartAllmaras] {
        let plain = rotating_channel(model, ny, 0.1, false);
        let (lo, hi) = (half(&plain, true), half(&plain, false));
        if model == Model::KOmegaSst {
            // SST alone takes its production from the strain rate, which the frame does not
            // change: both sides alike (up to the frame's motion in the wall cells' velocity
            // difference, Ω d against U)
            assert!(
                (lo / hi - 1.0).abs() < 0.05,
                "{model:?} without: {lo} below, {hi} above"
            );
        } else {
            // Spalart–Allmaras' S̃ takes the vorticity with the frame's rotation in it, which
            // the rotation raises on the stable side: alone it gets the sides the wrong way round
            assert!(lo < hi, "{model:?} without: {lo} below, {hi} above");
        }
        let corrected = rotating_channel(model, ny, 0.1, true);
        let (lo_c, hi_c) = (half(&corrected, true), half(&corrected, false));
        assert!(
            lo_c > 1.2 * hi_c,
            "{model:?}: ν_t {lo_c} on the unstable side, {hi_c} on the stable one"
        );
        assert!(
            hi_c < 0.5 * hi,
            "{model:?}: the stable side is damped, ν_t {hi_c} against {hi}"
        );
        // without rotation the correction changes nothing in this parallel flow
        let still = rotating_channel(model, ny, 0.0, true);
        let none = rotating_channel(model, ny, 0.0, false);
        for (a, b) in still.iter().zip(&none) {
            assert!(
                (a - b).abs() <= 1e-6 * b.abs().max(1e-12),
                "{model:?}: {a} against {b}"
            );
        }
    }
}

const RPM: f64 = 60.0;
const RHO: f64 = 1000.0;
/// Viscosity, Pa·s: ν = 1e-4 m²/s, Re = Ω R₁ (R₂ − R₁)/ν ≈ 1.6e4 with the inner cylinder.
const MU: f64 = 0.1;

/// Steady turbulent flow in the annulus with the walls' motions `rotor` and `casing`, the zones
/// `zones`, and the curvature correction on or off.
fn setup(turbulence: &str, rotor: Value, casing: Value, zones: Value, corrected: bool) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": RHO, "viscosity": MU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "steady",
                     "turbulence": turbulence, "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Rotor", "surfaces": ["inner"], "type": "wall", "motion": rotor},
                        {"name": "Casing", "surfaces": ["outer"], "type": "wall", "motion": casing}],
                     "zones": zones}]
    }))
    .unwrap();
    if corrected {
        let e: SetupEdit = serde_json::from_value(
            json!({"command": "curvature_correction.set", "physics": "Flow", "on": true}),
        )
        .unwrap();
        s.apply(e).unwrap();
        assert!(
            s.issues()
                .iter()
                .all(|i| !i.rule.starts_with("physics.curvature_correction")),
            "{:?}",
            s.issues()
        );
    }
    s
}

fn turning() -> Value {
    json!({"type": "rotating", "rpm": RPM, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]})
}

/// Run to a steady state; the cell fields `names` (None where the run has no such field), the
/// run's summary lines, and the angular momentum r u_θ of the eight rings of cells from the inner cylinder out, over that of its wall when it turns.
fn run(s: &Setup, names: &[&str]) -> (Vec<Option<Vec<f64>>>, Vec<String>, Vec<f64>) {
    let mut solver = FvSolver::new(s, "Gap", annulus(32, 8)).unwrap();
    assert!(solver.warnings().is_empty(), "{:?}", solver.warnings());
    for _ in 0..300 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let f = solver.fields();
    let fields = names
        .iter()
        .map(|n| {
            f.cell_values(0, n).map(|v| {
                assert!(v.iter().all(|x| x.is_finite()), "{n}: {v:?}");
                v.into_owned()
            })
        })
        .collect();
    let (cc, u) = (solver.flow.m.mesh.cell_centres(), &solver.flow.u);
    let momentum: Vec<f64> = cc.iter().enumerate().map(|(c, x)| (x[0] * u[1].cells[c] - x[1] * u[0].cells[c]) / (RPM * PI / 30.0 * R1 * R1)).collect();
    (fields, solver.report_lines(), momentum.chunks(32).map(mean).collect())
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

/// The share of the cells where `keep` holds.
fn share(v: &[f64], keep: impl Fn(f64) -> bool) -> f64 {
    v.iter().filter(|x| keep(**x)).count() as f64 / v.len() as f64
}

// With the inner cylinder turning, turbulent flow evens out the angular momentum r u_θ in the core of the gap, at half of what the cylinder has. In the direct numerical
// simulation of S. Dong (J. Fluid Mech. 587, 2007, 373–393) that core is 80 % of a gap whose radii are one to two, as here, at a Reynolds number of 8000, half of
// the one here, and Smith & Townsend (J. Fluid Mech. 123, 1982, 187–217) measured such cores. An eddy viscosity has no stress where the fluid turns like a
// solid body, so by itself it makes a core whose angular momentum rises outwards. The SST form of the correction makes the even one: it raises the production in the
// layers along the two walls, which are unstable, and takes the eddies out of the core. (Up to 0.14.0 half of the turbulent stress was missing, and the
// core came out even without the correction.)
//
// The vorticity of an even core is close to zero and changes sign from ring to ring, and the SST form, whose r̃ is divided by the vorticity, jumps between its
// limits 0 and 1.25 with that sign. So its factor is asked for in the two rings beside each wall alone.
#[test]
fn turning_the_inner_cylinder_stirs_turbulence_up_and_turning_the_outer_one_damps_it() {
    const F: &str = "Curvature correction factor";
    const NUT: &str = "Turbulent viscosity";
    for model in ["k_omega_sst", "spalart_allmaras"] {
        for (rotor, casing, raised) in [(turning(), Value::Null, true), (Value::Null, turning(), false)] {
            let (plain, lines, momentum0) = run(&setup(model, rotor.clone(), casing.clone(), json!([]), false), &[F, NUT]);
            assert!(plain[0].is_none() && !lines.iter().any(|l| l.starts_with("curvature correction")), "{model}: {lines:?}");
            let (on, lines, momentum) = run(&setup(model, rotor, casing, json!([]), true), &[F, NUT]);
            let (f, nut, nut0) = (
                on[0].as_deref().unwrap(),
                mean(on[1].as_deref().unwrap()),
                mean(plain[1].as_deref().unwrap()),
            );
            // the turbulent viscosity of the run with the correction and of the plain run in the cells where
            // the correction raises the production
            let raised_cells: Vec<usize> = (0..f.len()).filter(|&c| f[c] > 1.0).collect();
            let over_raised = |v: &[f64]| raised_cells.iter().map(|&c| v[c]).sum::<f64>() / raised_cells.len().max(1) as f64;
            let (nut_raised, nut0_raised) = (over_raised(on[1].as_deref().unwrap()), over_raised(plain[1].as_deref().unwrap()));
            let line = lines
                .iter()
                .find(|l| l.starts_with("curvature correction"))
                .unwrap_or_else(|| panic!("{lines:?}"));
            assert!(
                line.contains(if model == "k_omega_sst" {
                    "SST-CC"
                } else {
                    "SA-RC"
                }),
                "{line}"
            );
            let what = format!(
                "{model}: factor {} on average, ν_t {nut} against {nut0} without ({nut_raised} against {nut0_raised} where the factor is above one)",
                mean(f)
            );
            if raised && model == "k_omega_sst" {
                let what = format!("inner cylinder, {what}, r u_θ from ring to ring {momentum:.3?}, without {momentum0:.3?}");
                println!("{what}");
                assert!(f[..64].iter().chain(&f[192..]).all(|x| *x > 1.2), "{what}");
                // how far the rings of the core are apart, over what they have on average
                let uneven = |l: &[f64]| (l[1..7].iter().fold(f64::MIN, |a, b| a.max(*b)) - l[1..7].iter().fold(f64::MAX, |a, b| a.min(*b))) / mean(&l[1..7]);
                assert!(uneven(&momentum) < 0.03 && uneven(&momentum0) > 0.1, "{what}");
            } else if raised {
                assert!(
                    share(f, |x| x > 1.0) > 0.5 && nut_raised > nut0_raised,
                    "inner cylinder, {what}"
                );
            } else {
                assert!(
                    mean(f) < 0.5 && share(f, |x| x < 1.0) > 0.5 && nut < 0.5 * nut0,
                    "outer cylinder, {what}"
                );
            }
        }
    }
}

#[test]
fn a_rotating_frame_around_the_cylinder_sees_the_same_correction() {
    // frozen rotor: a zone out to r = 0.75 turns with the inner cylinder, the casing outside it
    let zone = json!([{"name": "Rotor zone", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.05], "axis": [0.0, 0.0, 1.0], "radius": 0.75, "length": 1.0},
                       "model": {"type": "rotating", "rpm": RPM}}]);
    let with_zone = json!({"type": "with_zone", "zone": "Rotor zone"});
    let mut fields = vec![];
    for (rotor, zones) in [(turning(), json!([])), (with_zone, zone)] {
        let s = setup("k_omega_sst", rotor, Value::Null, zones, true);
        let (f, ..) = run(&s, &["Curvature correction factor"]);
        fields.push(f.into_iter().next().flatten().unwrap());
    }
    // the two rings next to the turning cylinder (the cells are numbered round first, then out)
    // lie well inside the zone and outside the nearly irrotational core: the flow there is
    // plainly unstable seen from either frame. In the frame the relative velocity runs against
    // the absolute one, so without the frame's own turning the strain would turn the wrong way
    // and the factor would fall to 0 there
    let inner = 2 * 32;
    let diff = fields[0][..inner]
        .iter()
        .zip(&fields[1][..inner])
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    assert!(
        mean(&fields[0][..inner]) > 1.2 && diff < 0.05,
        "{:?} against {:?}",
        &fields[0][..inner],
        &fields[1][..inner]
    );
}
