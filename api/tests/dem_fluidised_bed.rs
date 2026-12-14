// SPDX-License-Identifier: AGPL-3.0-or-later
//! The full run of validation case `dem-fluidised-bed`: a bed of 2300 glass beads of 2 mm in a
//! 20 mm square column, a liquid flowing up through it at a series of superficial velocities,
//! the flow solved with the finite-volume solver and coupled both ways with the DEM. Measured:
//! the pressure drop across the bed against its buoyant weight per unit area (exact above
//! minimum fluidisation), the weight the walls and the distributor still carry, the bed's height,
//! and the minimum fluidisation velocity against Ergun (1952), Chem. Eng. Prog. 48(2), 89–94,
//! and Wen and Yu (1966), AIChE J. 12(3), 610–612.
//! `cargo test --release -p fluidcraft-api --test dem_fluidised_bed -- --ignored --nocapture`
//! (minutes).

use fluidcraft::case::Case;
use fluidcraft_api::particles::ParticleRun;
use fluidcraft_case::dem::{Dem, DemMaterial};
use fluidcraft_case::particles::{Coupling, Injector, InjectorShape, ParticleBc, ParticleModel};
use fluidcraft_case::setup::{BoundaryKind, Initial, Material, Phases, Time, Turbulence, DOMAIN_SURFACES};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::Provenance;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::time::Instant;

const PI: f64 = std::f64::consts::PI;
const G: f64 = 9.81;
const D: f64 = 0.002;
const RHO_P: f64 = 2500.0;
const RHO: f64 = 1000.0;
const MU: f64 = 0.01;
const SIDE: f64 = 0.02;
const HEIGHT: f64 = 0.12;
const BEADS: u64 = 2300;
const DT: f64 = 0.001;
const END: f64 = 2.0;
/// The superficial velocities run, m/s.
const VELOCITIES: [f64; 12] = [0.002, 0.004, 0.006, 0.008, 0.010, 0.012, 0.014, 0.016, 0.020, 0.025, 0.030, 0.040];

/// What a run at one superficial velocity gave, averaged over its last half second.
struct Point {
    u: f64,
    /// Pressure drop across the bed times the cross-section over the beads' buoyant weight.
    drop: f64,
    /// Force of the beads on the walls and the distributor, downwards, over their buoyant weight.
    walls: f64,
    /// Bed height (twice the mean height of the beads' centres), m.
    height: f64,
}

fn case(u: f64) -> Case {
    let mut case = Case::default();
    let s = &mut case.setup;
    s.materials.0.push(Material {
        name: "Liquid".into(),
        density: RHO,
        viscosity: MU,
        thermal: None,
        sutherland: None,
        vapour_pressure: None,
        non_newtonian: None,
        phase_change: None,
        laws: Default::default(),
        provenance: Provenance::User,
    });
    let bead = DemMaterial { name: "Glass".into(), young: 2e6, poisson: 0.25, restitution: 0.9, friction: 0.3, rolling: 0.01 };
    let p = &mut s.physics.0[0];
    p.phases = Phases::Single { material: "Liquid".into() };
    p.time = Time::Transient;
    p.turbulence = Turbulence::Laminar;
    p.gravity = Some([0.0, 0.0, -G]);
    // the liquid already rises as a plug (a new case starts at the wind tunnel's speed along x)
    p.initial = Initial::Uniform { velocity: [0.0, 0.0, u] };
    p.particles =
        Some(ParticleModel { dem: Some(Dem { particles: bead.clone(), wall: bead, ..Dem::default() }), coupling: Coupling::TwoWay, dispersion: false, ..ParticleModel::default() });
    s.injectors.0.clear();
    s.injectors.0.push(Injector {
        parcels: BEADS as u32,
        shape: InjectorShape::Fill { min: [0.0; 3], max: [SIDE, SIDE, 0.09], settle: true },
        ..Injector::point("Bed", [0.0; 3], D, RHO_P)
    });
    let region = &mut s.regions.0[0];
    for b in region.boundaries.0.iter_mut() {
        match b.name.as_str() {
            // the liquid enters at the foot; the beads rest on it (the distributor)
            "Inlet" => {
                b.surfaces = vec!["domain/z-".into()];
                b.kind = BoundaryKind::inlet(u, [0.0, 0.0, 1.0]);
                b.turbulence = None;
                b.particles = Some(ParticleBc::ELASTIC);
            }
            "Outlet" => b.surfaces = vec!["domain/z+".into()],
            // slip walls: the liquid flows as a plug, the beads still touch them
            "Tunnel sides" => b.surfaces = vec!["domain/x-".into(), "domain/x+".into(), "domain/y-".into(), "domain/y+".into()],
            _ => {}
        }
    }
    case
}

fn run(u: f64, step: f64, start: &Instant) -> (Point, f64) {
    let case = case(u);
    let mut block = BlockMesh::new([3, 3, 20], [0.0; 3], [SIDE, SIDE, HEIGHT]);
    for (k, name) in DOMAIN_SURFACES.iter().enumerate() {
        block = block.side(k, name, if k >= 4 { PatchKind::Patch } else { PatchKind::Wall });
    }
    let mesh = block.build().unwrap();
    let mut solver = FvSolver::new(&case.setup, "Tunnel", mesh.clone()).unwrap();
    let mut particles = ParticleRun::for_case(&case, &mesh, (u, SIDE)).unwrap().unwrap();
    solver.flow.add_momentum_source(Box::new(particles.source().unwrap()));
    // the cells' layer and each layer's mean pressure
    let dz = HEIGHT / 20.0;
    let layer: Vec<usize> = mesh.cell_centres().iter().map(|c| (c[2] / dz) as usize).collect();
    let inlet: Vec<usize> = mesh.patch("domain/z-").unwrap().faces().map(|f| f - mesh.n_internal_faces()).collect();
    let steps = (END / step).round() as usize;
    // diagnostics are taken every 50 ms
    let every = (0.05 / step).round() as usize;
    let area = SIDE * SIDE;
    let (mut drop, mut walls, mut height, mut samples) = (0.0, 0.0, 0.0, 0u32);
    let (mut early, mut early_samples) = (0.0, 0u32);
    let mut at_rest = 0.0;
    for k in 1..=steps {
        step_coupled(&mut solver, &mut [], step, 3, 1e-9).unwrap();
        particles.after_step(solver.fields(), step, solver.time()).unwrap();
        let t = k as f64 * step;
        if k == 1 || k % every == 0 {
            let r = particles.latest().unwrap();
            for n in particles.new_notes() {
                println!("DEM bed note: {n}");
            }
            let dem = r.dem.as_ref().unwrap();
            let weight = dem.particles as f64 * PI / 6.0 * D * D * D * (RHO_P - RHO) * G;
            let h = 2.0 * r.parcels.iter().map(|p| f64::from(p.position[2])).sum::<f64>() / r.parcels.len() as f64;
            if k == 1 {
                at_rest = h;
                assert_eq!(dem.particles, BEADS, "not all beads found room: {:?}", dem.particles);
            }
            let p = solver.fields().cell_values(0, "Pressure").unwrap();
            let mean = |l: usize| {
                let v: Vec<f64> = layer.iter().zip(p.iter()).filter(|(x, _)| **x == l).map(|(_, p)| *p).collect();
                v.iter().sum::<f64>() / v.len() as f64
            };
            // the pressure on the inlet face (it carries the lowest half cell of the bed) less the
            // top cell layer's
            let fields = solver.fields();
            let faces = fields.boundary_values(0, "Pressure").unwrap();
            let dp = inlet.iter().map(|&f| faces[f]).sum::<f64>() / inlet.len() as f64 - mean(19);
            // the beads' force on the walls, downwards
            let down = -dem.walls.iter().map(|w| w.force[2]).sum::<f64>();
            if k % (10 * every) == 0 {
                println!(
                    "DEM bed U = {:.1} mm/s, t = {t:.2} s: pressure drop {:.4} and walls {:.4} of the buoyant weight, height {:.2} mm, {:.0} s elapsed",
                    1e3 * u,
                    dp * area / weight,
                    down / weight,
                    1e3 * h,
                    start.elapsed().as_secs_f64()
                );
            }
            if t > END - 0.5 {
                drop += dp * area / weight;
                walls += down / weight;
                height += h;
                samples += 1;
            } else if t > END - 1.0 {
                early += dp * area / weight;
                early_samples += 1;
            }
        }
    }
    // the cells' mean upward velocity in every layer, over the inlet's speed: continuity makes it 1
    let v = solver.fields().cell_values(0, "Velocity").unwrap().into_owned();
    let w: Vec<f64> = (0..20)
        .map(|l| {
            let cells: Vec<usize> = (0..layer.len()).filter(|c| layer[*c] == l).collect();
            cells.iter().map(|&c| v[3 * c + 2]).sum::<f64>() / cells.len() as f64 / u
        })
        .collect();
    let shown: Vec<String> = w.iter().map(|w| format!("{w:.2}")).collect();
    println!("DEM bed velocity: U = {:.1} mm/s: cell velocity over U in layers 0 to 19: {}", 1e3 * u, shown.join(", "));
    // the beads' force goes through the faces, so no layer's cells drift from the flow there
    assert!(w.iter().all(|w| (w - 1.0).abs() < 0.1), "cell velocities away from continuity at {u} m/s: {w:?}");
    let n = f64::from(samples);
    let point = Point { u, drop: drop / n, walls: walls / n, height: height / n };
    println!(
        "DEM bed result: U = {:.1} mm/s: pressure drop {:.4} of the buoyant weight (the half second before: {:.4}), walls {:.4}, height {:.2} mm, voidage {:.4}",
        1e3 * u,
        point.drop,
        early / f64::from(early_samples),
        point.walls,
        1e3 * point.height,
        1.0 - BEADS as f64 * PI / 6.0 * D * D * D / (area * point.height)
    );
    (point, at_rest)
}

/// Ergun's minimum fluidisation velocity at voidage `eps`: where his packed-bed pressure
/// gradient equals the beads' buoyant weight per volume of bed.
fn ergun(eps: f64) -> f64 {
    let a = 1.75 * RHO * (1.0 - eps) / (eps.powi(3) * D);
    let b = 150.0 * MU * (1.0 - eps) * (1.0 - eps) / (eps.powi(3) * D * D);
    let c = (1.0 - eps) * (RHO_P - RHO) * G;
    (-b + (b * b + 4.0 * a * c).sqrt()) / (2.0 * a)
}

/// Wen and Yu's correlation of the minimum fluidisation velocity.
fn wen_yu() -> f64 {
    let ar = D * D * D * RHO * (RHO_P - RHO) * G / (MU * MU);
    ((33.7f64 * 33.7 + 0.0408 * ar).sqrt() - 33.7) * MU / (RHO * D)
}

#[test]
#[ignore = "the full fluidised bed: thirteen two-second CFD-DEM runs of 2300 beads, tens of minutes"]
fn fluidised_bed_pressure_drop_and_minimum_fluidisation() {
    let start = Instant::now();
    let runs: Vec<(Point, f64)> = VELOCITIES.iter().map(|&u| run(u, DT, &start)).collect();
    let points: Vec<&Point> = runs.iter().map(|r| &r.0).collect();
    let rest = runs[0].1;
    let eps = 1.0 - BEADS as f64 * PI / 6.0 * D * D * D / (SIDE * SIDE * rest);
    let (u_ergun, u_wen) = (ergun(eps), wen_yu());
    println!("DEM bed at rest: height {:.2} mm, voidage {eps:.4}; Ergun U_mf {:.3} mm/s at that voidage, Wen & Yu U_mf {:.3} mm/s", 1e3 * rest, 1e3 * u_ergun, 1e3 * u_wen);
    // minimum fluidisation of the DEM: where the packed bed's pressure drop reaches the weight,
    // from drop = a U + b U^2 fitted to the packed points (drop under 80 % of the weight)
    let packed: Vec<&&Point> = points.iter().filter(|p| p.drop < 0.8).collect();
    assert!(packed.len() >= 2, "no packed-bed points below fluidisation");
    let s = |f: &dyn Fn(&Point) -> f64| packed.iter().map(|p| f(p)).sum::<f64>();
    let (s2, s3, s4, y1, y2) = (s(&|p| p.u * p.u), s(&|p| p.u.powi(3)), s(&|p| p.u.powi(4)), s(&|p| p.u * p.drop), s(&|p| p.u * p.u * p.drop));
    let det = s2 * s4 - s3 * s3;
    let (a, b) = ((y1 * s4 - y2 * s3) / det, (y2 * s2 - y1 * s3) / det);
    let u_mf = if b.abs() * 0.01 < 1e-6 * a { 1.0 / a } else { (-a + (a * a + 4.0 * b).sqrt()) / (2.0 * b) };
    println!(
        "DEM bed minimum fluidisation: {:.3} mm/s from {} packed points, {:.2} times Ergun's and {:.2} times Wen & Yu's",
        1e3 * u_mf,
        packed.len(),
        u_mf / u_ergun,
        u_mf / u_wen
    );
    for p in &points {
        println!("DEM bed table: {:.1},{:.4},{:.4},{:.2}", 1e3 * p.u, p.drop, p.walls, 1e3 * p.height);
    }
    // the coupling conserves momentum: what the pressure drop does not carry rests on the walls
    for p in &points {
        assert!((p.drop + p.walls - 1.0).abs() < 5e-3, "momentum balance at {} m/s: drop {} and walls {}", p.u, p.drop, p.walls);
    }
    // the time step's effect: one fluidised velocity again at a quarter of the step
    let (fine, _) = run(0.020, 0.25 * DT, &start);
    println!("DEM bed time step: U = 20 mm/s at {:.2e} s: pressure drop {:.4}, walls {:.4}, height {:.2} mm", 0.25 * DT, fine.drop, fine.walls, 1e3 * fine.height);
}
