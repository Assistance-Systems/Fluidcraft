// SPDX-License-Identifier: AGPL-3.0-or-later
//! The k-ω SST model of the density-based solver against exact solutions. Far from walls (F1 = 0)
//! and with no shear the model's two equations reduce to
//! dk/dt = −β* ω k, dω/dt = −β₂ ω² along the gas's path, which have the exact solutions
//! ω = ω₀ / (1 + β₂ ω₀ t) and k = k₀ (1 + β₂ ω₀ t)^(−β*/β₂): decay in time in a closed box, and
//! decay in space in a uniform stream (t = x / U).

use fluidcraft_case::gas::{IdealGas, Viscosity};
use fluidcraft_fv::compressible::turbulence::{Inflow, BETA, BETA_STAR};
use fluidcraft_fv::compressible::{Euler, GasBc, Prim, Viscous};
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::BlockMesh;

const AIR: IdealGas = IdealGas::AIR;

/// Run `f` on one thread: the meshes of these tests are a few cells, and waking the thread pool
/// for every loop of every stage costs far more than the loops.
fn on_one_thread<R: Send>(f: impl FnOnce() -> R + Send) -> R {
    rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(f)
}

fn viscous() -> Viscous {
    Viscous { mu: Viscosity::Constant { mu: 1.8e-5 }, prandtl: 0.72 }
}

/// k and ω of the exact solution after `t` seconds.
fn exact(k0: f64, w0: f64, t: f64) -> (f64, f64) {
    let s = 1.0 + BETA[1] * w0 * t;
    (k0 * s.powf(-BETA_STAR / BETA[1]), w0 / s)
}

/// A closed box of gas at rest, 2 × 2 × 2 cells, slip walls all round and no no-slip wall, with
/// uniform k and ω: both decay everywhere alike.
fn decay_in_a_box(cfl: f64, t_end: f64) -> (f64, f64, f64) {
    let (k0, w0) = (5.0, 200.0);
    let mut b = BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]);
    for s in 0..6 {
        b = b.side(s, fluidcraft_mesh::block::SIDE_NAMES[s], PatchKind::Symmetry);
    }
    let still = Prim { rho: AIR.density(1e5, 300.0), u: [0.0; 3], p: 1e5 };
    let mut e = Euler::new(FvMesh::new(b.build().unwrap()), AIR, &[], still).unwrap();
    e.viscous = Some(viscous());
    e.settings.cfl = cfl;
    e.enable_sst(Inflow { k: k0, omega: w0 }, &[]).unwrap();
    e.run_to(t_end).unwrap();
    let s = e.turbulence.as_ref().unwrap();
    // every cell alike, to rounding
    let spec: Vec<[f64; 2]> = (0..e.cons.len()).map(|c| [s.q[c][0] / e.cons[c][0], s.q[c][1] / e.cons[c][0]]).collect();
    let (k, w) = (spec[0][0], spec[0][1]);
    for v in &spec {
        assert!((v[0] / k - 1.0).abs() < 1e-12 && (v[1] / w - 1.0).abs() < 1e-12, "{v:?} against {k} {w}");
    }
    // the gas stays at rest
    for c in &e.cons {
        assert!(c[1].abs() < 1e-9 && c[2].abs() < 1e-9 && c[3].abs() < 1e-9);
    }
    let (ke, we) = exact(k0, w0, t_end);
    (k / ke - 1.0, w / we - 1.0, e.steps as f64)
}

#[test]
fn k_and_omega_decay_in_time_as_in_the_exact_solution() {
    // βω₀ t = 2.5: ω falls to 0.286 of its start value and k to 0.256
    let t_end = 2.5 / (BETA[1] * 200.0);
    let (ek, ew, steps) = on_one_thread(|| decay_in_a_box(0.8, t_end));
    let (ek2, ew2, steps2) = on_one_thread(|| decay_in_a_box(0.4, t_end));
    println!("cfl 0.8: {steps} steps, k {ek:+.3e}, omega {ew:+.3e};  cfl 0.4: {steps2} steps, k {ek2:+.3e}, omega {ew2:+.3e}");
    assert!(ek.abs() < 5e-3 && ew.abs() < 5e-3, "k {ek}, omega {ew}");
    // first order in the time step: half the step, about half the error
    assert!(ek2.abs() < 0.6 * ek.abs() && ew2.abs() < 0.6 * ew.abs(), "{ek} -> {ek2}, {ew} -> {ew2}");
}

/// A uniform stream at 0.3 times the speed of sound through a 2 m channel, with k and ω given at
/// the inlet: at the steady state they decay along the channel as in the exact solution with
/// t = x / U.
fn decay_in_a_stream(nx: usize) -> Vec<(f64, f64, f64, f64)> {
    let (k0, w0, length) = (1.0, 2400.0, 2.0);
    let mesh = BlockMesh::new_2d(nx, 1, [0.0, 0.0], [length, length / nx as f64], length / nx as f64)
        .side(0, "in", PatchKind::Patch)
        .side(1, "out", PatchKind::Patch)
        .side(2, "sides", PatchKind::Symmetry)
        .side(3, "sides", PatchKind::Symmetry)
        .build()
        .unwrap();
    let t = 300.0;
    let speed = 0.3 * AIR.sound_speed(t);
    let stream = Prim { rho: AIR.density(1e5, t), u: [speed, 0.0, 0.0], p: 1e5 };
    let mut e = Euler::new(FvMesh::new(mesh), AIR, &[("in", GasBc::FreeStream(stream)), ("out", GasBc::Outflow)], stream).unwrap();
    e.viscous = Some(viscous());
    e.enable_sst(Inflow { k: k0, omega: w0 }, &[("in", Inflow { k: k0, omega: w0 })]).unwrap();
    // four flow-through times
    let end = 4.0 * length / speed;
    e.run_to(end).unwrap();
    let s = e.turbulence.as_ref().unwrap();
    let cc = e.mesh.mesh.cell_centres();
    (0..nx)
        .step_by((nx / 8).max(1))
        .map(|c| {
            let t_flight = cc[c][0] / speed;
            let (ke, we) = exact(k0, w0, t_flight);
            (cc[c][0], s.q[c][0] / e.cons[c][0] / ke - 1.0, s.q[c][1] / e.cons[c][0] / we - 1.0, we)
        })
        .collect()
}

#[test]
fn k_and_omega_decay_along_a_uniform_stream_as_in_the_exact_solution() {
    let coarse = on_one_thread(|| decay_in_a_stream(20));
    let fine = on_one_thread(|| decay_in_a_stream(40));
    let worst = |v: &[(f64, f64, f64, f64)]| v.iter().fold((0.0f64, 0.0f64), |a, r| (a.0.max(r.1.abs()), a.1.max(r.2.abs())));
    for (c, f) in coarse.iter().zip(&fine) {
        println!("x {:.3}: omega exact {:.1}, error 20 cells {:+.3e}, error 40 cells {:+.3e} (k {:+.3e}, {:+.3e})", f.0, f.3, c.2, f.2, c.1, f.1);
    }
    let (wc, wf) = (worst(&coarse), worst(&fine));
    println!("worst k, omega: 20 cells {wc:?}, 40 cells {wf:?}");
    assert!(wf.0 < 0.07 && wf.1 < 0.07, "{wf:?}");
    // first-order upwind: half the cell, about half the error
    assert!(wf.1 < 0.65 * wc.1 && wf.0 < 0.65 * wc.0, "{wc:?} -> {wf:?}");
}

/// The decay along a stream once more, now as a case: a channel with the free-stream end the template's
/// inlet turns into, k-ω SST, steady. The inlet's k and ω come from the intensity (1 %) and a viscosity
/// ratio of 40, as the case works them out; they fall along the channel as in the exact solution.
#[test]
fn a_case_with_k_omega_sst_has_the_exact_decay_along_its_channel() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, InletTurbulence, SetupEdit, Time, Turbulence};
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::compressible::{solver::GasSolver, FluxScheme};
    let (nx, length, p_abs, t, mach) = (40usize, 2.0, 1e5, 300.0, 0.3);
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
    setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: Some(Time::Steady),
            turbulence: Some(Turbulence::KOmegaSst),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: Some(EquationOfState::air()),
            reference_pressure: None,
        })
        .unwrap();
    let gauge = p_abs - EquationOfState::SEA_LEVEL_PRESSURE;
    let ends = &mut setup.regions.0[0].boundaries.0;
    ends[0].kind = BoundaryKind::FreeStream { mach, direction: [1.0, 0.0, 0.0], pressure: gauge, temperature: t };
    ends[1].kind = BoundaryKind::Outlet { pressure: gauge };
    // a viscosity ratio of 40 keeps ω small enough that a cell of the 40 along the channel holds a quarter of its fall
    let mut inlet = InletTurbulence::auto(1.0, 1e-5);
    inlet.viscosity_ratio.set(40.0);
    ends[0].turbulence = Some(inlet.clone());
    let mesh = BlockMesh::new_2d(nx, 1, [0.0, 0.0], [length, 0.05], 0.05)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .build()
        .unwrap();
    on_one_thread(|| {
        let mut s = GasSolver::from_setup(&setup, "Tunnel", mesh, FluxScheme::Hllc).unwrap();
        assert!(s.name().contains("k-ω SST"), "{}", s.name());
        // the inlet's turbulence, as the case worked it out
        let (gas, mu) = (s.euler.gas, s.euler.viscous.unwrap().mu);
        let speed = mach * gas.sound_speed(t);
        let nu = mu.at(t) / gas.density(p_abs, t);
        let (k0, w0) = inlet.k_omega(speed, nu);
        for _ in 0..3000 {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
        let f = s.fields();
        let (k, w) = (f.cell_values(0, "Turbulent kinetic energy").unwrap().to_vec(), f.cell_values(0, "Specific dissipation rate").unwrap().to_vec());
        let x: Vec<f64> = s.euler.mesh.mesh.cell_centres().iter().map(|c| c[0]).collect();
        let (mut worst_k, mut worst_w) = (0.0f64, 0.0f64);
        for c in (0..nx).step_by(5) {
            let (ke, we) = exact(k0, w0, x[c] / speed);
            let (ek, ew) = (k[c] / ke - 1.0, w[c] / we - 1.0);
            println!("x {:.3}: omega {:.1} (exact {we:.1}, {ew:+.3e}), k {:.4} (exact {ke:.4}, {ek:+.3e})", x[c], w[c], k[c]);
            (worst_k, worst_w) = (worst_k.max(ek.abs()), worst_w.max(ew.abs()));
        }
        println!("case with k-omega SST: k0 {k0:.4}, omega0 {w0:.1}; worst error k {worst_k:.3e}, omega {worst_w:.3e}");
        assert!(worst_k < 0.07 && worst_w < 0.07, "k {worst_k}, omega {worst_w}");
        // omega falls by a factor of about five along the channel: the check is not of a uniform field
        assert!(w[nx - 1] < 0.25 * w0, "omega {} against {w0}", w[nx - 1]);
    });
}

/// The wind-tunnel template as a case on the density-based solver: a Mach 2 free stream at 300 K and
/// 1 kPa (Re about 4·10⁵ per metre) over a flat plate on the floor behind x = 0, the plate's wall
/// held at 350 K, with the flow `turbulence`.
fn plate_case(turbulence: fluidcraft_case::setup::Turbulence) -> fluidcraft_case::setup::Setup {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, SetupEdit, ThermalBc, Time};
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
    setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: Some(Time::Steady),
            turbulence: Some(turbulence),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: Some(EquationOfState::air()),
            reference_pressure: None,
        })
        .unwrap();
    let region = &mut setup.regions.0[0];
    let gauge = 1000.0 - EquationOfState::SEA_LEVEL_PRESSURE;
    region.boundaries.0[0].kind = BoundaryKind::FreeStream { mach: 2.0, direction: [1.0, 0.0, 0.0], pressure: gauge, temperature: 300.0 };
    region.boundaries.0[1].kind = BoundaryKind::Outlet { pressure: gauge };
    let part = region.boundaries.0.iter_mut().find(|b| b.surfaces.contains(&"Part/surface".to_string())).unwrap();
    part.thermal = Some(ThermalBc::Temperature { value: 350.0 });
    setup
}

fn plate_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(40, 24, [-0.2, 0.0], [1.0, 0.1], 0.01)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "Part/surface", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .grading([1.0, 20.0, 1.0])
        .build()
        .unwrap()
        .split_patch("Part/surface", "domain/y-", |c| c[0] < 0.0)
        .unwrap()
}

fn run_plate(setup: &fluidcraft_case::setup::Setup, iterations: usize) -> fluidcraft_fv::compressible::solver::GasSolver {
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::compressible::{solver::GasSolver, FluxScheme};
    let mut s = GasSolver::from_setup(setup, "Tunnel", plate_mesh(), FluxScheme::Hllc).unwrap();
    s.first_order = 50;
    for _ in 0..iterations {
        s.begin_step(1.0).unwrap();
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    s
}

/// A case with k-ω SST runs on the density-based solver: the model turns on from the physics, the
/// plate gets the turbulent fields and a wall y+, the boundary layer's friction is that of a
/// turbulent one (several times the laminar friction on the same mesh), and a restart file carries ρk and ρω.
#[test]
fn a_case_with_k_omega_sst_runs_with_turbulent_friction_and_a_wall_y_plus() {
    use fluidcraft_case::checkpoint::{Reader, Writer};
    use fluidcraft_case::setup::Turbulence;
    use fluidcraft_case::solver::{ReportQuantity, ReportSpec, Solver};
    on_one_thread(|| {
        let drag = ReportSpec { id: "drag".into(), quantity: ReportQuantity::Force { body: Some("Part/surface".into()), direction: [1.0, 0.0, 0.0] } };
        let laminar = run_plate(&plate_case(Turbulence::Laminar), 500);
        assert!(laminar.euler.turbulence.is_none() && laminar.fields().cell_values(0, "Turbulent kinetic energy").is_none());
        let s = run_plate(&plate_case(Turbulence::KOmegaSst), 500);
        assert!(s.name().contains("Navier–Stokes, k-ω SST"), "{}", s.name());
        let (dl, dt) = (laminar.sample(std::slice::from_ref(&drag))[0].value, s.sample(std::slice::from_ref(&drag))[0].value);
        println!("friction drag of the plate: laminar {dl:.4} N, k-ω SST {dt:.4} N, ratio {:.2}", dt / dl);
        assert!(dl > 0.0 && dt > 2.0 * dl, "laminar {dl} N, k-ω SST {dt} N");
        // the fields of the model, positive and finite; k is 0 on the wall, which no cell centre is on
        let f = s.fields();
        let names: Vec<String> = f.names(0).into_iter().map(|i| i.name).collect();
        for n in ["Turbulent kinetic energy", "Specific dissipation rate", "Turbulent viscosity", "Turbulent viscosity ratio", "Wall distance", "Wall y+"] {
            assert!(names.iter().any(|x| x == n), "{n} missing in {names:?}");
        }
        let all_positive = |name: &str| f.cell_values(0, name).unwrap().iter().all(|x| x.is_finite() && *x > 0.0);
        for n in ["Turbulent kinetic energy", "Specific dissipation rate", "Wall distance"] {
            assert!(all_positive(n), "{n}");
        }
        // inside the layer the eddy viscosity is several times the molecular one
        let ratio = f.cell_values(0, "Turbulent viscosity ratio").unwrap();
        assert!(ratio.iter().all(|x| x.is_finite() && *x >= 0.0) && ratio.iter().cloned().fold(0.0, f64::max) > 5.0, "{:?}", ratio.iter().cloned().fold(0.0, f64::max));
        // y+ lives on the plate's faces and in the cells by them: the first cell is a few wall units thick
        let ni = s.euler.mesh.n_internal();
        let yb = f.boundary_values(0, "Wall y+").unwrap();
        let plate = s.euler.mesh.mesh.patch("Part/surface").unwrap();
        let on_plate: Vec<f64> = plate.faces().map(|face| yb[face - ni]).collect();
        assert!(on_plate.iter().all(|y| y.is_finite() && *y > 0.5 && *y < 50.0), "{on_plate:?}");
        assert_eq!(yb.iter().filter(|y| y.is_finite()).count(), on_plate.len(), "y+ on other faces than the plate's");
        let yc = f.cell_values(0, "Wall y+").unwrap();
        assert_eq!(yc.iter().filter(|y| y.is_finite()).count(), on_plate.len(), "one wall cell per plate face");
        println!("wall y+ on the plate: {:.2} to {:.2}", on_plate.iter().cloned().fold(f64::INFINITY, f64::min), on_plate.iter().cloned().fold(0.0, f64::max));
        // a restart file carries ρk and ρω: the run goes on bit for bit
        let mut w = Writer::new();
        w.object("gas", &s);
        let bytes = w.finish();
        let mut a = s;
        let mut b =
            fluidcraft_fv::compressible::solver::GasSolver::from_setup(&plate_case(Turbulence::KOmegaSst), "Tunnel", plate_mesh(), fluidcraft_fv::compressible::FluxScheme::Hllc)
                .unwrap();
        b.first_order = 50;
        Reader::new(bytes.clone()).unwrap().object("gas", &mut b).unwrap();
        assert!(a.euler.turbulence.as_ref().unwrap().q == b.euler.turbulence.as_ref().unwrap().q, "ρk and ρω differ after the restart");
        for run in [&mut a, &mut b] {
            run.begin_step(1.0).unwrap();
            run.outer_iter(&[]).unwrap();
            run.end_step().unwrap();
        }
        assert!(a.euler.cons == b.euler.cons, "the flow differs after a step from the restart");
        assert!(a.euler.turbulence.as_ref().unwrap().q == b.euler.turbulence.as_ref().unwrap().q, "ρk and ρω differ after a step from the restart");
        // a restart of a laminar run starts the model from its start values, and a restart of this one
        // into a laminar run leaves ρk and ρω out
        let mut w = Writer::new();
        w.object("gas", &laminar);
        let mut c =
            fluidcraft_fv::compressible::solver::GasSolver::from_setup(&plate_case(Turbulence::KOmegaSst), "Tunnel", plate_mesh(), fluidcraft_fv::compressible::FluxScheme::Hllc)
                .unwrap();
        let before = c.euler.turbulence.as_ref().unwrap().q.clone();
        Reader::new(w.finish()).unwrap().object("gas", &mut c).unwrap();
        assert!(c.euler.turbulence.as_ref().unwrap().q == before, "the model's start values changed");
        assert!(c.euler.cons != a.euler.cons);
        let mut d =
            fluidcraft_fv::compressible::solver::GasSolver::from_setup(&plate_case(Turbulence::Laminar), "Tunnel", plate_mesh(), fluidcraft_fv::compressible::FluxScheme::Hllc)
                .unwrap();
        Reader::new(bytes).unwrap().object("gas", &mut d).unwrap();
        assert!(d.euler.turbulence.is_none());
    });
}
