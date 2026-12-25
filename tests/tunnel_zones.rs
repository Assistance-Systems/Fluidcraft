// SPDX-License-Identifier: AGPL-3.0-or-later
//! The physics zones of a case in the lattice Boltzmann wind tunnel (`fluidcraft::zones`): what a run
//! reports of a filter, plants, a fan and a propeller, in SI units, against their laws and momentum
//! theory. Each tunnel has a small ball in it, out of the way: a tunnel is made around a part.
use fluidcraft::geometry::{TriMesh, V3};
use fluidcraft::lbm;
use fluidcraft::solver::{Collision, Face};
use fluidcraft::tunnel::{Planes, RefineMode, RefineOpts, TunnelCase, TunnelFaces, TunnelOpts, U_LAT};
use fluidcraft_case::setup::{Domain, DomainUnit, FluidSide, ZoneShape};
use fluidcraft_case::vegetation::Vegetation;
use fluidcraft_case::zones::{advance_speed, ActuatorDisk, DiskMode, Distribution, Fan, FanPoint, Inflow, OpenWaterPoint, PhysicsZone, Porous, Rotation, ZoneModel};
use std::f64::consts::PI;

/// Free stream (m/s), the fluid's density (kg/m³) and viscosity (m²/s): of air, and of something
/// thick enough to keep a narrow tunnel between mirrors free of the sound the inlet makes in it.
const U: f64 = 2.0;
const RHO: f64 = 1.2;
const NU: f64 = 1.5e-5;
const THICK: f64 = 1e-3;
/// The ball's diameter, four cells.
const BALL: f64 = 0.04;
const X: V3 = [1.0, 0.0, 0.0];

fn zone(name: &str, shape: ZoneShape, model: ZoneModel) -> PhysicsZone {
    PhysicsZone { name: name.into(), shape, model, refine: Default::default(), provenance: Default::default() }
}

/// A tunnel from `lo` to `hi` (m) with a stream of air along x, `sides` on its four sides, and the ball at `ball`.
fn tunnel(lo: V3, hi: V3, sides: Face, ball: V3, zones: Vec<PhysicsZone>) -> (TriMesh, TunnelOpts) {
    let r = 0.5 * BALL;
    let mesh = TriMesh::new(fluidcraft::stl::icosphere(ball, r, 2));
    let (from, to) = mesh.aabb();
    let domain = Domain {
        x_min: from[0] - lo[0],
        x_max: hi[0] - to[0],
        y_min: from[1] - lo[1],
        y_max: hi[1] - to[1],
        z_min: from[2] - lo[2],
        z_max: hi[2] - to[2],
        unit: DomainUnit::Metres,
        automatic: false,
        fluid: FluidSide::Around,
    };
    let faces = TunnelFaces { kinds: [[Face::Velocity, Face::Pressure], [sides; 2], [sides; 2]], ..TunnelFaces::legacy(U) };
    let o = TunnelOpts { speed: U, rho: RHO, nu: NU, cells: 4, domain: Some(domain), faces: Some(faces), zones, ..TunnelOpts::default() };
    (mesh, o)
}

/// Run `passes` flows through the tunnel, and give the case.
fn run((mesh, o): (TriMesh, TunnelOpts), passes: f64) -> TunnelCase {
    let mut c = TunnelCase::new(mesh, &TunnelOpts { flow_throughs: passes, ..o }, false).unwrap();
    while !c.done() {
        c.advance(250);
    }
    c
}

/// The figure `label` of zone `zone`.
fn figure(c: &TunnelCase, zone: &str, label: &str) -> f64 {
    let all = c.zones().figures();
    all.iter().find(|(z, (l, _, _))| z == zone && l == label).unwrap_or_else(|| panic!("no {label} of {zone} in {all:?}")).1 .1
}

fn close(got: f64, want: f64, within: f64, what: &str) {
    assert!((got / want - 1.0).abs() < within, "{what}: {got}, not {want}");
}

/// All the air goes through a filter across the tunnel, one that also straightens it, and loses what its law says.
#[test]
fn a_filter_reports_its_pressure_drop() {
    for collision in [Collision::Trt, Collision::Cumulant] {
        let p = Porous { viscous: [15e3, 75e3, 75e3], inertial: [20.0, 90.0, 90.0], direction_1: X, direction_2: [0.0, 1.0, 0.0], porosity: 1.0, fit: None };
        let thick = 0.113;
        let shape = ZoneShape::Box { min: [-0.3, -1.0, -1.0], max: [-0.3 + thick, 1.0, 1.0] };
        let (mesh, o) = tunnel([-0.4, -0.1, -0.1], [0.15, 0.1, 0.1], Face::Symmetry, [0.0; 3], vec![zone("Filter", shape, ZoneModel::Porous(p))]);
        let c = run((mesh, TunnelOpts { collision, nu: THICK, ..o }), 2.0);
        let area = (c.dims[1] * c.dims[2]) as f64 * c.dx * c.dx;
        let drop = thick * (RHO * THICK * 15e3 * U + 0.5 * RHO * 20.0 * U * U);
        println!("{collision:?}: {:?} {}", c.zones().lines(), drop);
        // the cumulant collision's air is a little denser before the filter
        let within = if collision == Collision::Trt { 2e-3 } else { 0.03 };
        close(figure(&c, "Filter", "pressure drop"), drop, within, "pressure drop, Pa");
        close(figure(&c, "Filter", "flow rate"), U * area, within, "flow rate, m³/s");
        close(figure(&c, "Filter", "force x"), drop * area, within, "force, N");
        assert!(c.zones().lines()[0].starts_with("Zone Filter: pressure drop ") && c.warnings.is_empty(), "{:?} {:?}", c.zones().lines(), c.warnings);
    }
}

/// Thin leaves take ρ C_d a U² of the air from every cubic metre.
#[test]
fn plants_report_the_drag_of_their_leaves() {
    let v = Vegetation { leaf_area_density: Some(0.4), drag: Some(0.2), ..Vegetation::default() };
    let shape = ZoneShape::Box { min: [-0.3, -0.05, -0.05], max: [-0.1, 0.05, 0.05] };
    let c = run(tunnel([-0.4, -0.1, -0.1], [0.15, 0.1, 0.1], Face::Velocity, [0.05, 0.0, 0.0], vec![zone("Hedge", shape, ZoneModel::Vegetation(v))]), 1.0);
    println!("{:?}", c.zones().lines());
    // 1.6 % of the air's momentum: it is slowed by less than one
    close(figure(&c, "Hedge", "force x"), RHO * 0.4 * 0.2 * U * U * 0.2 * 0.01, 0.02, "drag, N");
    close(figure(&c, "Hedge", "mean speed among the leaves"), U, 0.01, "speed, m/s");
}

/// The radius of the disks here, four cells, and the pressure they add to the air for a slipstream √2 times as fast as the stream.
const RADIUS: f64 = 0.04;
const RISE: f64 = 0.5 * RHO * U * U;

/// A tunnel with `model` on a disk across the stream, three cells thick, and the ball in a corner before it.
fn open(model: ZoneModel) -> (TriMesh, TunnelOpts) {
    let disk = ZoneShape::Cylinder { centre: [0.0; 3], axis: X, radius: RADIUS, length: 0.03 };
    let half = 4.0 * RADIUS;
    tunnel([-half, -half, -half], [2.0 * half, half, half], Face::Velocity, [-0.08, 0.12, 0.12], vec![zone("Disk", disk, model)])
}

/// The velocity at a disk that adds `RISE` to the air, by momentum theory: halfway between the stream and the
/// slipstream. A disk with four cells along its radius has 2 to 3 % less, one with eight 2 %: its rim is smeared.
fn at_the_disk() -> f64 {
    0.5 * U * (1.0 + 2f64.sqrt())
}

/// A propeller pushes and turns the air as hard as it was told, and the velocity at its disk is momentum theory's.
#[test]
fn a_propeller_pushes_as_hard_as_it_was_told() {
    let thrust = RISE * PI * RADIUS * RADIUS;
    let c = run(open(ZoneModel::ActuatorDisk(ActuatorDisk { thrust, torque: 1e-4, rotation: Rotation::Clockwise, rpm: 1200.0, ..ActuatorDisk::default() })), 0.7);
    println!("{:?}", c.zones().lines());
    let f = |label| figure(&c, "Disk", label);
    close(f("Thrust"), thrust, 1e-5, "thrust, N");
    close(f("Torque"), 1e-4, 1e-5, "torque, N·m");
    close(f("Power"), 2.0 * PI * 20.0 * 1e-4, 1e-5, "power, W");
    close(f("Axial velocity at the disk"), at_the_disk(), 0.04, "velocity at the disk, m/s");
    close(f("Advance speed"), U, 0.06, "advance speed, m/s");
    close(f("Advance ratio J"), f("Advance speed") / (20.0 * 2.0 * RADIUS), 1e-6, "J");
    assert!(c.warnings.iter().any(|w| w.contains("propeller disk \"Disk\" has about 4 cells along its radius")), "{:?}", c.warnings);
}

/// A propeller whose open-water curve gives `RISE` at the free stream's J, and nothing at twice that.
fn on_a_curve(radius: f64) -> ActuatorDisk {
    let (n, diameter) = (20.0, 2.0 * radius);
    let j = U / (n * diameter);
    let kt = RISE * PI * radius * radius / (RHO * n * n * diameter.powi(4));
    let row = |j: f64, k: f64| OpenWaterPoint { j, kt: k * kt, kq: 0.02 * k };
    ActuatorDisk { mode: DiskMode::OpenWater, rpm: 60.0 * n, open_water: vec![row(0.0, 2.0), row(2.0 * j, 0.0)], distribution: Distribution::Uniform, ..ActuatorDisk::default() }
}

/// On its open-water curve a propeller finds the thrust the curve gives at the free stream's speed, from the
/// velocity at its disk and from a plane upstream.
#[test]
fn a_propeller_settles_on_its_curve() {
    for inflow in Inflow::ALL {
        let d = ActuatorDisk { inflow, upstream_diameters: 1.0, ..on_a_curve(RADIUS) };
        let c = run(open(ZoneModel::ActuatorDisk(d.clone())), 1.2);
        println!("{inflow:?}: {:?}", c.zones().lines());
        assert_eq!(c.longest_chunk(), (0.5 * 4.0 / U_LAT) as usize);
        let f = |label| figure(&c, "Disk", label);
        close(f("Thrust"), RISE * PI * RADIUS * RADIUS, 0.05, "thrust, N");
        // it lies on the curve where it says it works
        let (kt, kq, inside) = d.coefficients(f("Advance ratio J")).unwrap();
        assert!(inside && c.zones().warnings().is_empty());
        close(f("Thrust coefficient KT"), kt, 0.01, "KT");
        close(f("Torque coefficient KQ"), kq, 0.01, "KQ");
        if inflow == Inflow::Disk {
            close(f("Advance speed"), advance_speed(f("Axial velocity at the disk"), f("Thrust"), RHO, PI * RADIUS * RADIUS), 1e-9, "advance speed, m/s");
        }
    }
}

/// A fan runs where its curve meets the flow it makes, on a falling piece and on a rising one, and one with too short a curve says so.
#[test]
fn a_fan_runs_on_its_curve() {
    let hub_radius = 0.012;
    let area = PI * (RADIUS * RADIUS - hub_radius * hub_radius);
    let flow = area * at_the_disk();
    let point = |q: f64, p: f64| FanPoint { flow: q * flow, pressure_rise: p * RISE };
    // the last: a fan that gives nothing at 2.6 % more air than at `RISE`, which nothing but the step itself can hold
    for (curve, passes) in [([point(0.0, 3.0), point(1.5, 0.0)], 1.0), ([point(0.0, 0.5), point(2.0, 1.5)], 1.0), ([point(0.0, 40.0), point(40.0 / 39.0, 0.0)], 1.0)] {
        let f = Fan { curve: curve.to_vec(), hub_radius };
        let c = run(open(ZoneModel::Fan(f.clone())), passes);
        println!("{:?}", c.zones().lines());
        let g = |label| figure(&c, "Disk", label);
        close(g("Pressure rise"), f.pressure_rise(g("Volume flow")).0, 5e-3, "pressure rise, Pa");
        close(g("Volume flow"), flow, 0.05, "volume flow, m³/s");
        close(g("Thrust"), g("Pressure rise") * area, 1e-9, "thrust, N");
        assert!(c.zones().warnings().is_empty());
    }
    let short = Fan { curve: vec![point(0.0, 1.2), point(0.5, 1.0)], hub_radius };
    let c = run(open(ZoneModel::Fan(short)), 0.3);
    close(figure(&c, "Disk", "Pressure rise"), RISE, 1e-5, "pressure rise, Pa");
    let w = c.zones().warnings();
    assert!(w.len() == 1 && w[0].contains("beyond its fan curve"), "{w:?}");
}

/// A tunnel with a hedge before a fan and a propeller on their curves.
fn mixed(refined: bool) -> (TriMesh, TunnelOpts) {
    let at = |x: f64, r: f64| ZoneShape::Cylinder { centre: [x, 0.0, 0.0], axis: [1.0, 0.1, 0.0], radius: r, length: 0.04 };
    let zones = vec![
        zone("Hedge", ZoneShape::Box { min: [-0.3, -0.1, -0.1], max: [-0.25, 0.1, 0.0] }, ZoneModel::Vegetation(Vegetation::default())),
        zone("Fan", at(-0.1, 0.05), ZoneModel::Fan(Fan { curve: vec![FanPoint { flow: 0.0, pressure_rise: 6.0 }, FanPoint { flow: 0.03, pressure_rise: 0.0 }], hub_radius: 0.0 })),
        zone("Prop", at(0.1, 0.06), ZoneModel::ActuatorDisk(ActuatorDisk { inflow: Inflow::Upstream, upstream_diameters: 0.5, ..on_a_curve(0.06) })),
    ];
    let (mesh, o) = tunnel([-0.4, -0.2, -0.2], [0.4, 0.2, 0.2], Face::Velocity, [0.0; 3], zones);
    let refinement = if refined { RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 2.0, ..RefineOpts::default() } } else { RefineOpts::default() };
    (mesh, TunnelOpts { cells: if refined { 8 } else { 4 }, refinement, flow_throughs: 50.0, ..o })
}

/// A run goes on from its saved state to the last digit, its fan and its propeller too, and the run engine's
/// steps are the tunnel's.
#[test]
fn a_saved_run_goes_on_as_if_it_had_not_stopped() {
    let new = || {
        let (mesh, o) = mixed(false);
        TunnelCase::new(mesh, &o, false).unwrap()
    };
    let mut whole = new();
    whole.advance(130);
    let saved = lbm::state_bytes(&mut whole);
    let want = whole.advance(130);
    let mut again = new();
    lbm::read_state(&mut again, &fluidcraft_case::checkpoint::Reader::new(saved).unwrap()).unwrap();
    let got = again.advance(130);
    assert_eq!((got.step, got.force), (want.step, want.force));
    assert_eq!(lbm::state_bytes(&mut again), lbm::state_bytes(&mut whole));
    // the run engine drives the same steps through the solver's contract
    let mut engine = lbm::LbmSolver::new(new());
    use fluidcraft_case::solver::Solver;
    for _ in 0..2 {
        engine.begin_step(130.0 * engine.case.dt).unwrap();
        engine.outer_iter(&[]).unwrap();
        engine.end_step().unwrap();
    }
    assert_eq!(lbm::state_bytes(&mut engine.case), lbm::state_bytes(&mut whole));
}

/// How many steps a run takes in one go follows the speed of the computer. Its flow and what its zones do come out the same,
/// here with two chunks under way at a time, as on a graphics card, and one after the other.
#[test]
fn the_steps_may_be_cut_up_in_any_way() {
    for refined in [false, true] {
        let new = || {
            let (mesh, o) = mixed(refined);
            let mut c = TunnelCase::new(mesh, &o, false).unwrap();
            c.total_steps = 250;
            c
        };
        let end = |c: &mut TunnelCase| (c.zones().figures(), lbm::state_bytes(c), c.sim.levels().zone_loads());
        let mut whole = new();
        assert!(whole.longest_chunk() < 60, "{}: too few looks at the zones", whole.longest_chunk());
        whole.advance(250);
        let whole = end(&mut whole);
        for chunks in [&[usize::MAX][..], &[1], &[5, 2, 7], &[11, 60, 13]] {
            let mut c = new();
            let mut next = chunks.iter().cycle();
            while !c.done() || c.in_flight() > 0 {
                while c.in_flight() < 2 && c.submit(*next.next().unwrap(), Planes::default()) > 0 {}
                c.collect(1).unwrap();
            }
            let cut = end(&mut c);
            assert_eq!(cut.0, whole.0, "{chunks:?}, refined: {refined}");
            assert!(cut.1 == whole.1 && cut.2 == whole.2, "{chunks:?}, refined: {refined}: the flow is another");
        }
    }
}

/// What cannot be in the tunnel is said before the run, and what the lattice slows down for is the fastest flow in it.
#[test]
fn a_zone_outside_the_tunnel_stops_the_run() {
    let far = ZoneShape::Sphere { centre: [9.0, 0.0, 0.0], radius: 0.1 };
    let (mesh, o) = tunnel([-0.4, -0.2, -0.2], [0.4, 0.2, 0.2], Face::Velocity, [0.0; 3], vec![zone("Tree", far, ZoneModel::Vegetation(Vegetation::default()))]);
    let e = TunnelCase::new(mesh, &o, false).err().unwrap();
    assert!(e.contains("zone \"Tree\" has no fluid of the tunnel in it"), "{e}");
    let d = ActuatorDisk { inflow: Inflow::Upstream, upstream_diameters: 9.0, ..on_a_curve(RADIUS) };
    let (mesh, o) = open(ZoneModel::ActuatorDisk(d));
    let e = TunnelCase::new(mesh, &o, false).err().unwrap();
    assert!(e.contains("the plane 9 diameters upstream of propeller disk \"Disk\""), "{e}");
}

/// The graphics card (here one in software) gives the processor's figures, on one grid and on two.
#[cfg(feature = "gpu")]
#[test]
fn the_graphics_card_gives_the_same_figures() {
    for refined in [false, true] {
        let steps = |gpu: bool| {
            let (mesh, o) = mixed(refined);
            let mut c = TunnelCase::new(mesh, &o, gpu).unwrap();
            let s = c.advance(if refined { 300 } else { 600 });
            (c.zones().figures(), s.force)
        };
        let ((cpu, f), (gpu, g)) = (steps(false), steps(true));
        println!("{refined}: {cpu:?}");
        assert_eq!(cpu.len(), gpu.len());
        for ((zone, (label, a, _)), (_, (_, b, _))) in cpu.iter().zip(&gpu) {
            // (forces across the stream are next to nothing)
            assert!((a - b).abs() < 2e-5 * a.abs() + 1e-6, "{zone} {label}: {a} and {b}");
        }
        assert!((0..3).all(|a| (f[a] - g[a]).abs() < 1e-4 * f[0].abs()), "{f:?} and {g:?}");
    }
}
