// SPDX-License-Identifier: AGPL-3.0-or-later
//! Density-based compressible solver (fv::compressible) against exact solutions: the Sod shock
//! tube (exact Riemann solution), the oblique shock on a compression ramp (θ-β-M relation),
//! free-stream preservation on distorted and polyhedral meshes, and the bow shock in front of a
//! cylinder at Mach 3 (Billig's stand-off correlation, Rayleigh pitot, total temperature).

use fluidcraft_case::gas::riemann::{Riemann, State1d};
use fluidcraft_case::gas::{self, IdealGas};
use fluidcraft_fv::compressible::{Euler, FluxScheme, GasBc, Limiter, Prim};
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PolyMesh;

/// γ = 1.4 with R = 1, so the shock tube runs in its usual dimensionless units.
const UNIT: IdealGas = IdealGas {
    gamma: 1.4,
    gas_constant: 1.0,
};

fn sod(n: usize, flux: FluxScheme, limiter: Limiter) -> (Vec<f64>, Vec<Prim>) {
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 1.0 / n as f64], 1.0 / n as f64)
        .side(0, "ends", PatchKind::Wall)
        .side(1, "ends", PatchKind::Wall)
        .side(2, "sides", PatchKind::Symmetry)
        .side(3, "sides", PatchKind::Symmetry)
        .build()
        .unwrap();
    let m = FvMesh::new(mesh);
    let left = Prim {
        rho: 1.0,
        u: [0.0; 3],
        p: 1.0,
    };
    let right = Prim {
        rho: 0.125,
        u: [0.0; 3],
        p: 0.1,
    };
    let mut e = Euler::new(m, UNIT, &[], left).unwrap();
    e.settings.flux = flux;
    e.settings.limiter = limiter;
    e.settings.cfl = 0.5;
    e.set_state(|x| if x[0] < 0.5 { left } else { right });
    e.run_to(0.2).unwrap();
    let x = e.mesh.mesh.cell_centres().iter().map(|c| c[0]).collect();
    (x, e.prims())
}

fn sod_error(n: usize, flux: FluxScheme, limiter: Limiter) -> (f64, f64) {
    let exact = Riemann::solve(
        1.4,
        State1d {
            rho: 1.0,
            u: 0.0,
            p: 1.0,
        },
        State1d {
            rho: 0.125,
            u: 0.0,
            p: 0.1,
        },
    )
    .unwrap();
    let (x, w) = sod(n, flux, limiter);
    let mut l1 = 0.0;
    let mut plateau = Vec::new();
    for (xi, wi) in x.iter().zip(&w) {
        let s = exact.sample((xi - 0.5) / 0.2);
        l1 += (wi.rho - s.rho).abs() / n as f64;
        // the pressure plateau between the fan tail and the shock (x 0.62–0.80 at t = 0.2)
        if (0.62..0.80).contains(xi) {
            plateau.push(wi.p);
        }
    }
    let p = plateau.iter().sum::<f64>() / plateau.len() as f64;
    (l1, p / exact.star.p - 1.0)
}

#[test]
fn sod_shock_tube_matches_the_exact_solution() {
    for flux in [FluxScheme::Hllc, FluxScheme::Hlle, FluxScheme::Rusanov] {
        let (l1, dp) = sod_error(200, flux, Limiter::Venkatakrishnan);
        eprintln!("Sod 200 {flux:?} Venkat: L1(ρ) {l1:.5}, p* {:+.3} %", 100.0 * dp);
        assert!(l1 < 0.008, "{flux:?}: L1 {l1}");
        assert!(dp.abs() < 0.01, "{flux:?}: p* {dp}");
    }
    let (l1, _) = sod_error(200, FluxScheme::Hllc, Limiter::BarthJespersen);
    eprintln!("Sod 200 HLLC Barth-Jespersen: L1(ρ) {l1:.5}");
    assert!(l1 < 0.008);
    let (first, _) = sod_error(200, FluxScheme::Hllc, Limiter::FirstOrder);
    eprintln!("Sod 200 HLLC first order: L1(ρ) {first:.5}");
    let (fine, _) = sod_error(400, FluxScheme::Hllc, Limiter::Venkatakrishnan);
    eprintln!("Sod 400 HLLC Venkat: L1(ρ) {fine:.5}");
    // second order beats first order, and the error falls with the mesh
    assert!(sod_error(200, FluxScheme::Hllc, Limiter::Venkatakrishnan).0 < 0.7 * first);
    assert!(fine < 0.75 * sod_error(200, FluxScheme::Hllc, Limiter::Venkatakrishnan).0);
}

/// Mach 2 air over a 10° compression ramp starting at x = 0.5 m. Returns the mean wall pressure
/// over the ramp well behind the corner, over the free-stream pressure, and the residual history.
fn ramp(nx: usize, ny: usize, flux: FluxScheme) -> (f64, Vec<f64>) {
    let mut e = ramp_solver(nx, ny, flux);
    let hist = e.converge(4.0, 4000).unwrap();
    let wall = e.mesh.mesh.patch("wall").unwrap().clone();
    let (fc, own) = (e.mesh.mesh.face_centres(), e.mesh.mesh.owner());
    let mut sum = 0.0;
    let mut n = 0.0;
    for f in wall.faces() {
        if (0.8..1.4).contains(&fc[f][0]) {
            sum += e.prim(own[f]).p;
            n += 1.0;
        }
    }
    (sum / n / 1e5, hist)
}

/// The ramp channel at Mach 2, 1 bar and 300 K, at rest in its starting free stream: 1.5 × 1 m
/// and 0.01 m thick, the ramp from x = 0.5 m.
fn ramp_solver(nx: usize, ny: usize, flux: FluxScheme) -> Euler {
    let mesh = ramp_mesh(nx, ny, ["inlet", "outlet", "wall", "top"]);
    let air = IdealGas::AIR;
    let inf = Prim::free_stream(&air, 2.0, [1.0, 0.0, 0.0], 1e5, 300.0);
    let mut e = Euler::new(
        FvMesh::new(mesh),
        air,
        &[
            ("inlet", GasBc::FreeStream(inf)),
            ("outlet", GasBc::Outflow),
            ("top", GasBc::Outflow),
        ],
        inf,
    )
    .unwrap();
    e.settings.flux = flux;
    e
}

/// The ramp channel's mesh, its inlet, outlet, wall and top patches named `names`.
fn ramp_mesh(nx: usize, ny: usize, names: [&str; 4]) -> PolyMesh {
    let theta = 10f64.to_radians();
    let (l, h, corner) = (1.5, 1.0, 0.5);
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [l, h], 0.01)
        .side(0, names[0], PatchKind::Patch)
        .side(1, names[1], PatchKind::Patch)
        .side(2, names[2], PatchKind::Wall)
        .side(3, names[3], PatchKind::Patch)
        .build()
        .unwrap();
    // lift the bottom along the ramp, squeezing the column above it
    let pts: Vec<_> = mesh
        .points()
        .iter()
        .map(|p| {
            let yw = if p[0] > corner {
                (p[0] - corner) * theta.tan()
            } else {
                0.0
            };
            [p[0], yw + p[1] * (h - yw) / h, p[2]]
        })
        .collect();
    mesh.set_points(pts);
    mesh
}

#[test]
fn oblique_shock_on_a_compression_ramp() {
    let exact = gas::oblique_shock(1.4, 2.0, 10f64.to_radians(), false)
        .unwrap()
        .pressure_ratio;
    for flux in [FluxScheme::Hllc, FluxScheme::Hlle] {
        let (pr, hist) = ramp(90, 60, flux);
        let drop = hist.last().unwrap() / hist.iter().cloned().fold(0.0, f64::max);
        eprintln!(
            "ramp M2 10° {flux:?}: p/p∞ {pr:.4} (exact {exact:.4}, {:+.2} %), {} iterations, residual drop {drop:.1e}",
            100.0 * (pr / exact - 1.0),
            hist.len()
        );
        assert!((pr / exact - 1.0).abs() < 0.01, "{flux:?}: {pr} vs {exact}");
        assert!(drop < 1e-3, "{flux:?}: residual fell only to {drop:e}");
    }
}

/// The solver behind the shared contract, driven step by step as the run engine drives it:
/// it converges, gives the free stream at a probe and the pressure force on the wall, and a
/// restart brings back the same state.
#[test]
fn the_ramp_runs_through_the_solver_contract() {
    use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
    use fluidcraft_case::solver::{ReportQuantity, ReportSpec, Solver};
    use fluidcraft_fv::compressible::solver::GasSolver;
    let new = || {
        GasSolver::new(
            ramp_solver(45, 30, FluxScheme::Hlle),
            "air",
            vec!["wall".into()],
            vec![],
        )
    };
    let mut s = new();
    s.first_order = 50;
    let mut residual = 1.0;
    for _ in 0..800 {
        s.begin_step(1.0).unwrap();
        residual = s.outer_iter(&[]).unwrap().residuals[0].value;
        s.end_step().unwrap();
    }
    assert!(residual < 1e-3, "the residual fell only to {residual:e}");
    let names: Vec<String> = s.fields().names(0).into_iter().map(|f| f.name).collect();
    for n in [
        "Velocity",
        "Pressure",
        "Absolute pressure",
        "Absolute total pressure",
        "Density",
        "Temperature",
        "Mach number",
        "Total temperature",
        "Total pressure",
        "Schlieren",
    ] {
        assert!(names.iter().any(|m| m == n), "no field {n} in {names:?}");
    }
    let reports = [
        ReportSpec {
            id: "inflow Mach".into(),
            quantity: ReportQuantity::FieldAt {
                field: "Mach number".into(),
                point: [0.05, 0.5, 0.005],
                component: 0,
            },
        },
        ReportSpec {
            id: "wall force".into(),
            quantity: ReportQuantity::Force {
                body: None,
                direction: [0.0, 1.0, 0.0],
            },
        },
    ];
    let samples = s.sample(&reports);
    assert!((samples[0].value - 2.0).abs() < 1e-6, "{samples:?}");
    // p∞ on the flat 0.5 m, the oblique-shock pressure on the 1 m of ramp (x), 0.01 m deep,
    // pushing the wall down
    let p2 = gas::oblique_shock(1.4, 2.0, 10f64.to_radians(), false)
        .unwrap()
        .pressure_ratio
        * 1e5;
    let expected = -(1e5 * 0.5 + p2 * 1.0) * 0.01;
    assert!(
        (samples[1].value / expected - 1.0).abs() < 0.01,
        "{} N against {expected} N",
        samples[1].value
    );
    assert_eq!(samples[1].unit, "N");
    let mut w = Writer::new();
    s.save(&mut w);
    let mut back = new();
    back.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
    assert_eq!(back.time(), s.time());
    assert_eq!(
        back.fields().cell_values(0, "Pressure").unwrap(),
        s.fields().cell_values(0, "Pressure").unwrap()
    );
}

/// The wind-tunnel template made compressible: its physics an ideal gas at a 1 bar reference,
/// its inlet a Mach 2 free stream at 300 K, the ramp channel's patches named as the tunnel's
/// domain. The solver built from that setup is the one built by hand, to the last bit.
#[test]
fn the_solver_is_built_from_a_case_setup() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, SetupEdit, Time, Turbulence};
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::compressible::solver::GasSolver;
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
    let names = ["domain/x-", "domain/x+", "domain/y-", "domain/y+"];
    let mesh = || ramp_mesh(30, 20, names);
    // constant density, the template's: the density-based solver says what it needs
    let e = GasSolver::from_setup(&setup, "Tunnel", mesh(), FluxScheme::Hlle)
        .err()
        .unwrap();
    assert!(e.message.contains("ideal gas"), "{}", e.message);
    assert_eq!(e.node.unwrap().0, "physics/Fluid");
    let done = setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: Some(Time::Steady),
            turbulence: Some(Turbulence::Inviscid),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: Some(EquationOfState::IdealGas {
                molar_mass: EquationOfState::AIR_MOLAR_MASS,
                reference_pressure: 1e5,
            }),
            reference_pressure: None,
        })
        .unwrap();
    // heat comes on with the ideal gas
    assert!(done.changes.iter().any(|c| c.field == "energy"), "{:?}", done.changes);
    setup.regions.0[0].boundaries.0[0].kind = BoundaryKind::FreeStream {
        mach: 2.0,
        direction: [1.0, 0.0, 0.0],
        pressure: 0.0,
        temperature: 300.0,
    };
    let free = setup.free_stream(setup.regions.get(0).unwrap()).unwrap();
    assert!((free.mach - 2.0).abs() < 1e-12 && free.pressure == 1e5);
    // air's c_p 1005 J/(kg K) and molar mass make γ = 1.3998
    assert!((free.gas.gamma - 1.4).abs() < 3e-4, "{}", free.gas.gamma);
    let mut built = GasSolver::from_setup(&setup, "Tunnel", mesh(), FluxScheme::Hlle).unwrap();
    let inf = Prim::free_stream(&free.gas, 2.0, [1.0, 0.0, 0.0], 1e5, 300.0);
    let mut euler = Euler::new(
        FvMesh::new(mesh()),
        free.gas,
        &[
            ("domain/x-", GasBc::FreeStream(inf)),
            ("domain/x+", GasBc::PressureOutlet { p: 1e5 }),
            ("domain/y-", GasBc::SlipWall),
            ("domain/y+", GasBc::SlipWall),
        ],
        inf,
    )
    .unwrap();
    euler.settings.flux = FluxScheme::Hlle;
    let mut by_hand = GasSolver::new(euler, "Tunnel", vec![], vec![]);
    for s in [&mut built, &mut by_hand] {
        s.first_order = 10;
        for _ in 0..40 {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
    }
    assert_eq!(built.euler.cons, by_hand.euler.cons);
    // pressure relative to the reference: about zero in the free stream, upstream of the ramp
    let p = built.fields().cell_values(0, "Pressure").unwrap();
    let abs = built.fields().cell_values(0, "Absolute pressure").unwrap();
    assert!(p[0].abs() < 0.01, "{} Pa", p[0]);
    assert!(p.iter().zip(abs.iter()).all(|(g, a)| (a - g - 1e5).abs() < 1e-6));
    // the total pressure is relative to the reference pressure too, like the pressure; the absolute
    // total pressure is the absolute pressure times the isentropic ratio of the cell's Mach number
    let mach = built.fields().cell_values(0, "Mach number").unwrap();
    let total = built.fields().cell_values(0, "Total pressure").unwrap();
    let total_abs = built.fields().cell_values(0, "Absolute total pressure").unwrap();
    for c in 0..abs.len() {
        let want = abs[c] * gas::total_pressure_ratio(free.gas.gamma, mach[c]);
        assert!((total[c] + 1e5 - want).abs() < 1e-9 * want, "cell {c}: total pressure {} Pa, absolute {want} Pa", total[c]);
        assert!((total_abs[c] - want).abs() < 1e-9 * want, "cell {c}: absolute total pressure {} Pa, want {want} Pa", total_abs[c]);
    }
    // upstream of the ramp it is the free stream's: 1 bar times the Mach 2 ratio (7.824) less the reference pressure
    let upstream = 1e5 * gas::total_pressure_ratio(free.gas.gamma, 2.0) - 1e5;
    assert!((total[0] / upstream - 1.0).abs() < 1e-3, "{} Pa against {upstream} Pa", total[0]);
    // a physics in time runs in time, with the few first-order steps of a run in time
    setup.physics.0[0].time = Time::Transient;
    let t = GasSolver::from_setup(&setup, "Tunnel", mesh(), FluxScheme::Hlle).unwrap();
    assert!(t.transient && t.first_order == fluidcraft_fv::compressible::solver::FIRST_ORDER_START_TRANSIENT);
    // a Mach 2 stream needs no longer first-order start; a Mach 10 one gets half a flow-through of the domain by itself
    assert_eq!(t.first_order_time, 0.0);
    setup.regions.0[0].boundaries.0[0].kind = BoundaryKind::FreeStream {
        mach: 10.0,
        direction: [1.0, 0.0, 0.0],
        pressure: 0.0,
        temperature: 300.0,
    };
    let fast = GasSolver::from_setup(&setup, "Tunnel", mesh(), FluxScheme::Hlle).unwrap();
    let (lo, hi) = mesh().bounds();
    let length = (0..3).map(|k| hi[k] - lo[k]).fold(0.0f64, f64::max);
    let speed = 10.0 * free.gas.sound_speed(300.0);
    assert!((fast.first_order_time * speed / length - 0.5).abs() < 1e-3, "{} s", fast.first_order_time);
    // the flow is inviscid, laminar or k-ω SST: the other turbulence models are refused, in words
    setup.physics.0[0].turbulence = Turbulence::SpalartAllmaras;
    let e = GasSolver::from_setup(&setup, "Tunnel", mesh(), FluxScheme::Hlle)
        .err()
        .unwrap();
    assert!(e.message.contains("inviscid, laminar or k-ω SST"), "{}", e.message);
}

/// A shock tube run as a transient case: air from a setup, a free-stream end at rest on the left and a
/// pressure outlet on the right, the run in steps three times the stable time step, against the exact
/// Riemann solution of the Sod problem, and a restart file written half-way that carries the run on
/// bit for bit.
#[test]
fn a_transient_case_runs_the_sod_shock_tube_through_the_solver_contract() {
    use fluidcraft_case::checkpoint::{Reader, Writer};
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, SetupEdit, Time, Turbulence};
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::compressible::solver::GasSolver;
    let (n, p_left, t_left) = (200usize, 1e5, 300.0);
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
    setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: Some(Time::Transient),
            turbulence: Some(Turbulence::Inviscid),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: Some(EquationOfState::air()),
            reference_pressure: None,
        })
        .unwrap();
    // the two ends hold the two states at rest; nothing reaches them in the time of the run
    let gauge = |p: f64| p - EquationOfState::SEA_LEVEL_PRESSURE;
    let ends = &mut setup.regions.0[0].boundaries.0;
    ends[0].kind = BoundaryKind::FreeStream { mach: 0.0, direction: [1.0, 0.0, 0.0], pressure: gauge(p_left), temperature: t_left };
    ends[1].kind = BoundaryKind::Outlet { pressure: gauge(p_left / 10.0) };
    let mesh = || {
        BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 1.0 / n as f64], 1.0 / n as f64)
            .side(0, "domain/x-", PatchKind::Patch)
            .side(1, "domain/x+", PatchKind::Patch)
            .side(2, "domain/y-", PatchKind::Wall)
            .side(3, "domain/y+", PatchKind::Wall)
            .build()
            .unwrap()
    };
    let start = || {
        let mut s = GasSolver::from_setup(&setup, "Tunnel", mesh(), FluxScheme::Hllc).unwrap();
        let gas = s.euler.gas;
        // Sod's states in air: a tenth of the pressure and an eighth of the density on the right
        let left = Prim { rho: gas.density(p_left, t_left), u: [0.0; 3], p: p_left };
        let right = Prim { rho: left.rho / 8.0, u: [0.0; 3], p: p_left / 10.0 };
        s.euler.set_state(|x| if x[0] < 0.5 { left } else { right });
        (s, left, right)
    };
    let (mut s, left, right) = start();
    assert!(s.transient && s.name().contains("transient"), "{}", s.name());
    let gas = s.euler.gas;
    // the unit problem's t = 0.2 (a_left = sqrt 1.4 there) in the air's units
    let t_end = 0.2 * 1.4f64.sqrt() / left.sound_speed(&gas);
    let steps = 40;
    let dt = t_end / steps as f64;
    let stable = s.max_dt().unwrap();
    assert!(dt > 2.0 * stable, "the run's step {dt} s should be a few times the stable one, {stable} s");
    let advance = |s: &mut GasSolver, from: usize, to: usize| {
        for _ in from..to {
            s.begin_step(dt).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
    };
    let mass = |s: &GasSolver| s.euler.cons.iter().zip(s.euler.mesh.mesh.cell_volumes()).map(|(c, v)| c[0] * v).sum::<f64>();
    let m0 = mass(&s);
    advance(&mut s, 0, steps / 2);
    // a restart file written half-way
    let mut w = Writer::new();
    w.object("gas", &s);
    let bytes = w.finish();
    advance(&mut s, steps / 2, steps);
    assert!((s.time() / t_end - 1.0).abs() < 1e-12, "time {} s, wanted {t_end} s", s.time());
    // against the exact solution
    let exact = Riemann::solve(
        gas.gamma,
        State1d { rho: left.rho, u: 0.0, p: left.p },
        State1d { rho: right.rho, u: 0.0, p: right.p },
    )
    .unwrap();
    let x: Vec<f64> = s.euler.mesh.mesh.cell_centres().iter().map(|c| c[0]).collect();
    let rho = s.fields().cell_values(0, "Density").unwrap().to_vec();
    let p = s.fields().cell_values(0, "Absolute pressure").unwrap().to_vec();
    let l1 = x.iter().zip(&rho).map(|(xi, r)| (r - exact.sample((xi - 0.5) / t_end).rho).abs() / left.rho).sum::<f64>() / n as f64;
    // the pressure plateau between the fan tail and the shock, x 0.62 to 0.80
    let plateau: Vec<f64> = x.iter().zip(&p).filter(|(xi, _)| (0.62..0.80).contains(*xi)).map(|(_, p)| *p).collect();
    let dp = plateau.iter().sum::<f64>() / plateau.len() as f64 / exact.star.p - 1.0;
    let dm = mass(&s) / m0 - 1.0;
    println!("Sod as a transient case: {} RK steps for {steps} steps of the run, L1(rho) {l1:.5} of rho_left, plateau pressure {:+.3} %, mass {dm:+.1e}", s.euler.steps, 100.0 * dp);
    assert!(l1 < 0.008, "L1 {l1}");
    assert!(dp.abs() < 0.01, "plateau pressure {dp}");
    assert!(dm.abs() < 1e-9, "mass changed by {dm}");
    // the restart file carries the run on as it went
    let (mut b, _, _) = start();
    Reader::new(bytes).unwrap().object("gas", &mut b).unwrap();
    assert!((b.time() / (0.5 * t_end) - 1.0).abs() < 1e-12 && b.euler.steps > 0);
    advance(&mut b, steps / 2, steps);
    assert!(b.euler.steps == s.euler.steps && b.euler.time == s.euler.time, "steps {} / {}, time {} / {}", b.euler.steps, s.euler.steps, b.euler.time, s.euler.time);
    assert!(b.euler.cons == s.euler.cons, "the flow differs after the restart");
}

#[test]
fn a_uniform_flow_stays_uniform_on_any_mesh() {
    let air = IdealGas::AIR;
    let inf = Prim::free_stream(&air, 1.5, [1.0, 0.3, -0.2], 1e5, 288.0);
    for shape in [CellShape::Hex, CellShape::Tet, CellShape::Poly] {
        let mesh = BlockMesh::new([6, 5, 4], [0.0; 3], [1.0, 0.8, 0.6])
            .side(0, "far", PatchKind::Patch)
            .side(1, "far", PatchKind::Patch)
            .side(2, "far", PatchKind::Patch)
            .side(3, "far", PatchKind::Patch)
            .side(4, "far", PatchKind::Patch)
            .side(5, "far", PatchKind::Patch)
            .distort(0.25)
            .shape(shape)
            .build()
            .unwrap();
        let mut e = Euler::new(FvMesh::new(mesh), air, &[("far", GasBc::FreeStream(inf))], inf).unwrap();
        for _ in 0..20 {
            e.iterate().unwrap();
        }
        let worst = e
            .prims()
            .iter()
            .map(|w| ((w.p - inf.p) / inf.p).abs().max((w.rho - inf.rho).abs() / inf.rho))
            .fold(0.0, f64::max);
        assert!(worst < 1e-12, "{shape:?}: {worst:e}");
    }
}

#[test]
fn a_missing_boundary_condition_is_named() {
    let mesh = BlockMesh::new_2d(4, 4, [0.0, 0.0], [1.0, 1.0], 0.1).build().unwrap();
    let inf = Prim {
        rho: 1.0,
        u: [0.0; 3],
        p: 1.0,
    };
    let err = Euler::new(FvMesh::new(mesh), UNIT, &[], inf).err().unwrap();
    assert_eq!(err.to_string(), "boundary \"xmin\" has no condition");
}

/// Mach 3 air on a cylinder of radius 1 m (front half, polar mesh). Returns the stand-off of
/// the bow shock on the stagnation line over the radius, and the stagnation pressure on the
/// wall over the free-stream pressure.
/// Stand-off distance over the radius, stagnation pressure over the free-stream pressure,
/// stagnation temperature in K, and the number of iterations.
struct BowShock {
    stand_off: f64,
    p_stag: f64,
    t_stag: f64,
    iterations: usize,
}

/// Air at `mach`, 1 bar and 250 K over the front half of a circular cylinder of radius 1 m: a
/// polar mesh of `nt` cells around and `nr` out, to 3 R in front and 6.5 R at the shoulders,
/// where the flow leaves supersonic.
fn cylinder(nt: usize, nr: usize, flux: FluxScheme, switch: Option<f64>, mach: f64) -> BowShock {
    use std::f64::consts::PI;
    let mut mesh = BlockMesh::new_2d(nt, nr, [0.0, 0.0], [1.0, 1.0], 0.05)
        .side(0, "exit", PatchKind::Patch)
        .side(1, "exit", PatchKind::Patch)
        .side(2, "cylinder", PatchKind::Wall)
        .side(3, "far", PatchKind::Patch)
        .grading([1.0, 3.0, 1.0])
        .build()
        .unwrap();
    let pts: Vec<_> = mesh
        .points()
        .iter()
        .map(|p| {
            let th = 1.5 * PI - PI * p[0];
            // smooth across the stagnation line: a corner there (3 + 3.5 |sin θ|) bends every
            // row, so the bow shock crosses the cells at an angle just where the stagnation
            // streamline passes through it
            let outer = 3.0 + 3.5 * (1.0 - (th - PI).cos());
            let r = 1.0 + p[1] * (outer - 1.0);
            [r * th.cos(), r * th.sin(), p[2]]
        })
        .collect();
    mesh.set_points(pts);
    let air = IdealGas::AIR;
    let inf = Prim::free_stream(&air, mach, [1.0, 0.0, 0.0], 1e5, 250.0);
    let mut e = Euler::new(
        FvMesh::new(mesh),
        air,
        &[("far", GasBc::FreeStream(inf)), ("exit", GasBc::Outflow)],
        inf,
    )
    .unwrap();
    e.settings.flux = flux;
    e.settings.shock_switch = switch;
    e.settings.cfl = 0.6;
    let hist = e.converge(6.0, 12000).unwrap();
    // along the stagnation line: the two columns of cells either side of y = 0
    let cc = e.mesh.mesh.cell_centres().to_vec();
    let w = e.prims();
    let mut line: Vec<(f64, Prim)> = (0..cc.len())
        .filter(|&c| cc[c][0] < 0.0 && cc[c][1].atan2(-cc[c][0]).abs() < PI / nt as f64)
        .map(|c| (cc[c][0], w[c]))
        .collect();
    line.sort_by(|a, b| a.0.total_cmp(&b.0));
    let p2 = gas::normal_shock(1.4, mach).pressure_ratio * 1e5;
    let mid = 0.5 * (1e5 + p2);
    // the shock: the first point from the free stream inwards where p passes the middle of the jump
    let k = line.iter().position(|(_, w)| w.p > mid).unwrap();
    let (a, b) = (line[k - 1], line[k]);
    let xs = a.0 + (mid - a.1.p) * (b.0 - a.0) / (b.1.p - a.1.p);
    // the stagnation point: the cell at the wall
    let wall = line.last().unwrap().1;
    BowShock {
        stand_off: -xs - 1.0,
        p_stag: wall.p / 1e5,
        t_stag: wall.temperature(&air),
        iterations: hist.len(),
    }
}

/// The bow shock in front of a circular cylinder at Mach 3: its stand-off distance against
/// Billig's correlation, and the stagnation point against the exact total pressure behind a
/// normal shock and the total temperature. VALIDATION.md explains the tolerances. The residual
/// levels off before six orders, so both runs take the full 12 000 iterations.
#[test]
#[ignore = "about 4 minutes with --release: run with --release -- --ignored"]
fn bow_shock_in_front_of_a_cylinder_at_mach_3() {
    let m: f64 = 3.0;
    // Billig (1967): Δ/R = 0.386 exp(4.67/M²) for a circular cylinder
    let billig = 0.386 * (4.67 / (m * m)).exp();
    // Rayleigh pitot: p₀ behind a normal shock over the free-stream static pressure
    let n = gas::normal_shock(1.4, m);
    let pitot = n.total_pressure_ratio * gas::total_pressure_ratio(1.4, m);
    let t0 = 250.0 * gas::total_temperature_ratio(1.4, m);
    for (flux, switch) in [(FluxScheme::Hlle, None), (FluxScheme::Hllc, Some(0.7))] {
        let b = cylinder(120, 80, flux, switch, m);
        eprintln!(
            "cylinder M3 {flux:?} {switch:?}: stand-off {:.4} R (Billig {billig:.4}, {:+.1} %), stagnation p/p∞ {:.3} (pitot {pitot:.3}, {:+.2} %), T {:.1} K ({t0:.1} K, {:+.2} %), {} iterations",
            b.stand_off,
            100.0 * (b.stand_off / billig - 1.0),
            b.p_stag,
            100.0 * (b.p_stag / pitot - 1.0),
            b.t_stag,
            100.0 * (b.t_stag / t0 - 1.0),
            b.iterations
        );
        assert!(
            (b.stand_off / billig - 1.0).abs() < 0.09,
            "{flux:?}: stand-off {}",
            b.stand_off
        );
        assert!(
            (b.p_stag / pitot - 1.0).abs() < 0.01,
            "{flux:?}: stagnation pressure {}",
            b.p_stag
        );
        assert!(
            (b.t_stag / t0 - 1.0).abs() < 0.005,
            "{flux:?}: stagnation temperature {}",
            b.t_stag
        );
    }
}

/// A transient start from a uniform stream at Mach 10 around a cylinder with the automatic first-order start of a transient run
/// stays physical for a flow-through. (A cylinder alone starts well after the ten first-order steps; the harder field of twelve
/// random shapes in a channel, 138k cells, went negative after 91 Runge-Kutta steps with the ten and runs with this start.)
#[test]
fn a_mach_10_transient_start_is_stable_by_itself() {
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::compressible::solver::{first_order_start_time, GasSolver};
    let mut mesh = BlockMesh::new_2d(96, 64, [0.0, 0.0], [1.0, 1.0], 0.05)
        .side(0, "exit", PatchKind::Patch)
        .side(1, "exit", PatchKind::Patch)
        .side(2, "cylinder", PatchKind::Wall)
        .side(3, "far", PatchKind::Patch)
        .grading([1.0, 3.0, 1.0])
        .build()
        .unwrap();
    let pts: Vec<_> = mesh
        .points()
        .iter()
        .map(|p| {
            let th = 1.5 * std::f64::consts::PI - std::f64::consts::PI * p[0];
            let r = 1.0 + p[1] * (3.0 + 3.5 * (1.0 - (th - std::f64::consts::PI).cos()) - 1.0);
            [r * th.cos(), r * th.sin(), p[2]]
        })
        .collect();
    mesh.set_points(pts);
    let (lo, hi) = mesh.bounds();
    let length = (0..3).map(|k| hi[k] - lo[k]).fold(0.0f64, f64::max);
    let air = IdealGas::AIR;
    let inf = Prim::free_stream(&air, 10.0, [1.0, 0.0, 0.0], 1e5, 250.0);
    let mut e = Euler::new(FvMesh::new(mesh), air, &[("far", GasBc::FreeStream(inf)), ("exit", GasBc::Outflow)], inf).unwrap();
    e.settings.flux = FluxScheme::Hllc;
    let speed = 10.0 * air.sound_speed(250.0);
    let mut s = GasSolver::new(e, "Tunnel", vec!["cylinder".into()], vec![]);
    s.transient = true;
    s.first_order = 10;
    s.first_order_time = first_order_start_time(10.0, length, speed);
    let dt = length / speed / 200.0;
    for k in 0..200 {
        s.begin_step(dt).and_then(|_| s.outer_iter(&[]).map(|_| ())).and_then(|_| s.end_step()).unwrap_or_else(|e| panic!("step {k}: {}", e.message));
    }
    assert!(s.euler.time >= 0.99 * length / speed);
}
