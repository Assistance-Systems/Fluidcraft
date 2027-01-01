// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating zones in free-surface runs ([`fluidcraft_fv::vof::rotation`],
//! [`fluidcraft_fv::vof::sliding`]).
//!
//! * A free-surface run without rotating zones is bit for bit what it was before they came in
//!   (a sloshing box tank, hashed field by field; the hash was taken on the solver before
//!   rotating zones were added, FluidCraft fbc96cb).
//! * A closed annular tank turning as a solid body takes the paraboloid surface
//!   h(r) = h₀ + Ω² r²/(2g), with the whole tank a frozen rotor and with its inner ring a sliding
//!   mesh (the surface crossing the sliding interface), on a tiny mesh.
//! * The same tank full of water, with its inner ring a sliding mesh, turns as one body from the first step on, with the
//!   pressure rising outwards by ρ Ω² r. (The solver used to make the fluxes of the last step divergence free on the turned
//!   mesh first, and that left the pressure of the turning ring nothing to do.)
//! * Through the sliding interface every fluid's volume is conserved to round-off and α stays
//!   bounded.
//! * A box full of water that turns with its whole mesh takes the water with it, and the tank that turns with its whole
//!   mesh has the paraboloid surface too. (The flux of the step before the last used to stay on the old faces, and the
//!   water left the walls behind.)
//! * Still water stays still in a frame that turns, with and without the momentum predictor.
//! * A rotating zone at rest (0 rpm) gives bit for bit the run without it, built from the case.
//! * The curvature correction of the turbulence is the same in a frame that turns and in one at rest.
#![allow(clippy::needless_range_loop)]

mod golden;

use fluidcraft_case::rotation::Spin;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::interface::{region_of, SlidingMesh};
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::inter::{FreeSurfaceBc, Phases, Settings, TwoPhase};
use fluidcraft_fv::vof::rotation::VofRotation;
use fluidcraft_fv::vof::sliding;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{hex_faces, BlockMesh};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::interface::InterfaceSpec;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;

/// FNV-1a over the bits of every value.
fn hash(values: &[&[f64]]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in values {
        for x in v.iter() {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        }
    }
    h
}

/// The hash of the sloshing tank after 20 steps, taken before rotating zones existed, on the reference
/// machine's floating point (see `golden/mod.rs`). Taken again on 2026-12-30 (it was 0x0ae2_f572_3e32_a237),
/// when a cell beside a wall took the part of its velocity that goes across the wall from the fluxes
/// (`vof_walls.rs`): the velocities moved by 1 % of themselves (3.7e-4 of 3.6e-2 m/s, root mean squares), all
/// of it across the walls in the cells beside them, and the fraction of water by 2e-6 at most. Once more on 2026-12-31
/// (it was 0xed85_ab52_f0af_d550), with the rules for the surface between water and air (`vof_faces.rs`), and when what convection
/// takes to the faces no longer had the whole fall to the speed of the walls in it (`vof_walls.rs`): the velocities moved by 0.005 of
/// 0.032 m/s in the water and by 0.012 of 0.030 m/s in the air (root mean squares), and the fraction of water by 0.006 at most.
const GOLDEN_SLOSH: u64 = 0xb6a9_2bc8_deda_a15e;

/// The hash of the sloshing box tank after 20 steps.
fn sloshing_tank() -> u64 {
    let mesh = BlockMesh::new([8, 6, 6], [0.0; 3], [0.2, 0.15, 0.15])
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "walls", PatchKind::Wall)
        .side(5, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("top", FreeSurfaceBc::Atmosphere(0.0))];
    let settings = Settings { gravity: [0.0, 0.0, -9.81], ..Default::default() };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    // a tilted surface: it sloshes
    s.set_water(|x| x[2] < 0.07 + 0.1 * (x[0] - 0.1));
    let mut steps = vec![];
    for _ in 0..20 {
        let r = s.step(2e-3);
        steps.push(r.courant);
    }
    let h = hash(&[&steps, &s.alpha.cells, &s.u[0].cells, &s.u[1].cells, &s.u[2].cells, &s.p_rgh.cells, &s.flux]);
    println!("hash of the sloshing tank: {h:#018x}");
    h
}

#[test]
fn a_sloshing_tank_without_rotating_zones_is_unchanged_bit_for_bit() {
    let h = sloshing_tank();
    golden::check(&format!("the sloshing tank ({h:#018x})"), h, GOLDEN_SLOSH, sloshing_tank);
}

/// The tank: an annulus about z from r = R1 to R2, H high, closed by walls.
const R1: f64 = 0.04;
const RM: f64 = 0.07;
const R2: f64 = 0.1;
const H: f64 = 0.08;
/// Water up to this height at rest.
const DEPTH: f64 = 0.04;
/// Rate of turn, rad/s, and gravity, m/s².
const OMEGA: f64 = 9.0;
const G: f64 = 9.81;

/// The tank meshed in `rings` (inner radius, outer radius, cells across, cells round), each
/// ring `nz` cells high; neighbouring rings touch without sharing points, the inner one's surface
/// there is patch "rotor_out", the outer one's "stator_in".
fn tank(rings: &[(f64, f64, usize, usize)], nz: usize) -> PolyMesh {
    let mut points = Vec::new();
    let mut cells = Vec::new();
    let mut first = Vec::new();
    for &(r0, r1, nr, nt) in rings {
        let base = points.len();
        first.push(base);
        let id = |i: usize, j: usize, k: usize| base + i + (nr + 1) * (j % nt + nt * k);
        for k in 0..=nz {
            for j in 0..nt {
                for i in 0..=nr {
                    let (r, t) = (r0 + (r1 - r0) * i as f64 / nr as f64, std::f64::consts::TAU * j as f64 / nt as f64);
                    points.push([r * t.cos(), r * t.sin(), H * k as f64 / nz as f64]);
                }
            }
        }
        for k in 0..nz {
            for j in 0..nt {
                for i in 0..nr {
                    let c =
                        [id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)];
                    cells.push(hex_faces(&c));
                }
            }
        }
    }
    let mut specs =
        vec![PatchSpec::new("inner", PatchKind::Wall), PatchSpec::new("outer", PatchKind::Wall), PatchSpec::new("bottom", PatchKind::Wall), PatchSpec::new("top", PatchKind::Wall)];
    if rings.len() > 1 {
        specs.push(PatchSpec::new("rotor_out", PatchKind::Patch));
        specs.push(PatchSpec::new("stator_in", PatchKind::Patch));
    }
    let outer_first = first.get(1).copied().unwrap_or(usize::MAX);
    build(points, &cells, &specs, |f, p| {
        let r = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        let at = |v: f64| p.iter().all(|q| (r(q) - v).abs() < 1e-9);
        if p.iter().all(|q| q[2].abs() < 1e-12) {
            2
        } else if p.iter().all(|q| (q[2] - H).abs() < 1e-12) {
            3
        } else if at(R1) {
            0
        } else if at(R2) {
            1
        } else if f[0] < outer_first {
            4
        } else {
            5
        }
    })
    .unwrap()
}

/// A viscous liquid (ν = 0.002 m²/s), so that the surface settles within a few tenths of a
/// second, under air.
fn settings() -> Settings {
    Settings { phases: Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 2.0, mu_air: 1.8e-5 }, gravity: [0.0, 0.0, -G], ..Default::default() }
}

fn spin() -> Spin {
    Spin { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], omega: OMEGA }
}

/// Every wall of `s` turning with the tank: Ω × r at its faces, and the flux through them.
fn turn_walls(s: &mut TwoPhase) {
    let ni = s.m.n_internal();
    let (fc, sf) = (s.m.mesh.face_centres().to_vec(), s.m.mesh.face_areas().to_vec());
    for k in s.wall_patches().to_vec() {
        let faces: Vec<usize> = s.m.mesh.patches()[k].faces().collect();
        for f in faces {
            let v = spin().velocity(fc[f]);
            for i in 0..3 {
                s.u[i].boundary[f - ni] = v[i];
            }
            s.flux[f] = v[0] * sf[f][0] + v[1] * sf[f][1] + v[2] * sf[f][2];
        }
    }
}

/// The tank on `mesh` with flat water DEPTH deep, turning as a solid body.
fn start(mesh: PolyMesh) -> TwoPhase {
    let names: Vec<String> = mesh.patches().iter().map(|p| p.name.clone()).collect();
    let bcs: Vec<(&str, FreeSurfaceBc)> = names.iter().map(|n| (n.as_str(), FreeSurfaceBc::Wall([0.0; 3]))).collect();
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.set_water(|x| x[2] < DEPTH);
    s.set_velocity(|x| spin().velocity(x));
    turn_walls(&mut s);
    s.reset_mass_monitor();
    s
}

/// The water height of each ring of columns (cells whose centres lie between the radii
/// `edges[k]` and `edges[k + 1]`) against the exact paraboloid's mean over the ring, as the
/// largest difference over the paraboloid's rise from R1 to R2.
fn paraboloid_error(s: &TwoPhase, edges: &[f64]) -> (f64, Vec<(f64, f64)>) {
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    let k = G / (OMEGA * OMEGA);
    let mut rings = vec![];
    for w in edges.windows(2) {
        let cells: Vec<usize> = (0..s.m.n_cells()).filter(|&c| (cc[c][0].hypot(cc[c][1]) - 0.5 * (w[0] + w[1])).abs() < 0.5 * (w[1] - w[0])).collect();
        let area: f64 = cells.iter().map(|&c| vol[c]).sum::<f64>() / H;
        let water: f64 = cells.iter().map(|&c| s.alpha.cells[c] * vol[c]).sum();
        // the paraboloid's mean of r² over the ring
        rings.push((water / area, area, 0.5 * (w[0] * w[0] + w[1] * w[1])));
    }
    // h₀ from the water there is
    let (water, area): (f64, f64) = rings.iter().fold((0.0, 0.0), |(w, a), r| (w + r.0 * r.1, a + r.1));
    let mean_r2: f64 = rings.iter().map(|r| r.2 * r.1).sum::<f64>() / area;
    let h0 = water / area - mean_r2 / (2.0 * k);
    let rise = (R2 * R2 - R1 * R1) / (2.0 * k);
    let pairs: Vec<(f64, f64)> = rings.iter().map(|r| (r.0, h0 + r.2 / (2.0 * k))).collect();
    let worst = pairs.iter().map(|(h, e)| (h - e).abs()).fold(0.0, f64::max) / rise;
    (worst, pairs)
}

/// The angular momentum of the liquid about the axis against the solid body's.
fn spin_up(s: &TwoPhase) -> f64 {
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    let (mut l, mut rigid) = (0.0, 0.0);
    for c in 0..s.m.n_cells() {
        let m = s.alpha.cells[c] * vol[c];
        l += m * (cc[c][0] * s.u[1].cells[c] - cc[c][1] * s.u[0].cells[c]);
        rigid += m * OMEGA * (cc[c][0].powi(2) + cc[c][1].powi(2));
    }
    l / rigid
}

#[test]
fn a_tank_turning_as_a_frozen_rotor_takes_the_paraboloid_surface() {
    let mut s = start(tank(&[(R1, R2, 4, 24)], 8));
    let n = s.m.n_cells();
    let nb = s.m.mesh.n_faces() - s.m.n_internal();
    // the whole tank is the zone, and all its walls turn with it
    s.rotation = Some(VofRotation::frozen(&s.m, vec![("Tank".into(), spin(), (0..n).collect(), vec![true; nb])]));
    let v0 = s.water_volume();
    let dt = 5e-3;
    for _ in 0..100 {
        let r = s.step(dt);
        assert!(r.max_speed.is_finite());
    }
    // the liquid turns with the tank: nothing in it moves relative to the tank (the light gas,
    // pushed round as the surface rose and fell, settles over seconds)
    let rel = s.rotation.as_ref().unwrap().relative_velocity(&s.m, &s.u);
    let slip = (0..n).filter(|&c| s.alpha.cells[c] > 0.5).map(|c| (rel[c][0].powi(2) + rel[c][1].powi(2) + rel[c][2].powi(2)).sqrt()).fold(0.0, f64::max);
    let (worst, rings) = paraboloid_error(&s, &[R1, 0.055, 0.07, 0.085, R2]);
    println!("frozen rotor: water heights against the paraboloid {rings:?}, worst {worst:.4} of the rise, largest speed in the liquid relative to the tank {slip:.4} m/s");
    assert!(worst < 0.02, "{worst}: {rings:?}");
    assert!(slip < 0.01 * OMEGA * R2, "{slip}");
    assert!((spin_up(&s) - 1.0).abs() < 0.004, "{}", spin_up(&s));
    assert!(((s.water_volume() - v0) / v0).abs() < 1e-12);
}

/// The mesh points `start` turned by the angle `a` about the z axis.
fn turned(start: &[[f64; 3]], a: f64) -> Vec<[f64; 3]> {
    let (s, c) = a.sin_cos();
    start.iter().map(|x| [c * x[0] - s * x[1], s * x[0] + c * x[1], x[2]]).collect()
}

/// A square box full of water that turns about a point beside its middle, and the whole mesh with it. Its walls push the water round, and
/// nothing moves inside it, whether the walls are told how fast they go or only go with the mesh. (Until 0.14.0 a wall that only went with the mesh
/// let a little through, as the way of a face's middle is not quite what the face sweeps: the water went another way by up to 0.98 m/s.)
#[test]
fn a_full_box_that_turns_with_its_whole_mesh_takes_the_water_with_it() {
    let (omega, dt) = (5.0, 5e-3);
    for told in [true, false] {
        let mut mesh = BlockMesh::new_2d(16, 16, [-0.3, -0.2], [0.7, 0.8], 0.1);
        for side in 0..4 {
            mesh = mesh.side(side, "walls", PatchKind::Wall);
        }
        let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1e-6, mu_air: 1e-9 };
        let mut s =
            TwoPhase::new(FvMesh::new(mesh.build().unwrap()), &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], Settings { phases, gravity: [0.0; 3], ..Default::default() }).unwrap();
        let speed = |x: [f64; 3]| [-omega * x[1], omega * x[0], 0.0];
        s.set_water(|_| true);
        s.set_wall_speed(|_, x| Some(speed(x)));
        s.set_velocity(speed);
        let start = s.m.mesh.points().to_vec();
        let (mut off, mut alpha) = (0.0f64, 0.0f64);
        for step in 1..=40 {
            s.move_mesh(turned(&start, omega * dt * step as f64), dt);
            if told {
                s.set_wall_speed(|_, x| Some(speed(x)));
            }
            s.step(dt);
            for (c, x) in s.m.mesh.cell_centres().iter().enumerate() {
                let v = speed(*x);
                off = off.max((s.u[0].cells[c] - v[0]).hypot(s.u[1].cells[c] - v[1]));
                alpha = alpha.max((s.alpha.cells[c] - 1.0).abs());
            }
        }
        println!(
            "a full box that turns by {:.0}° with its whole mesh, its walls told how fast they go: {told}: the water at most {off:.4} m/s off the box, α at most {alpha:.1e} off 1",
            (40.0 * omega * dt).to_degrees()
        );
        assert!(off < 0.005, "the water is {off} m/s off the box, whose farthest corner moves at {:.1} m/s", omega * 0.7f64.hypot(0.8));
        assert!(alpha < 1e-9, "α is {alpha} off 1");
    }
}

/// The tank whose whole mesh turns. The viscous stress is taken whole, or the surface of so thick a liquid drives it round
/// 2 % too fast.
#[test]
fn a_tank_that_turns_with_its_whole_mesh_takes_the_paraboloid_surface() {
    let mut s = start(tank(&[(R1, R2, 4, 24)], 8));
    s.settings.full_viscous_stress = true;
    let (v0, points) = (s.water_volume(), s.m.mesh.points().to_vec());
    let dt = 5e-3;
    for step in 1..=100 {
        s.move_mesh(turned(&points, OMEGA * dt * step as f64), dt);
        s.set_wall_speed(|_, x| Some(spin().velocity(x)));
        let r = s.step(dt);
        assert!(r.max_speed.is_finite());
    }
    let (worst, rings) = paraboloid_error(&s, &[R1, 0.055, 0.07, 0.085, R2]);
    let l = spin_up(&s);
    println!(
        "the whole mesh turned by {:.0}°: water heights against the paraboloid {rings:?}, worst {worst:.4} of the rise, angular momentum of the liquid {l:.4} of the solid body's",
        (OMEGA * 0.5).to_degrees()
    );
    assert!(worst < 0.025, "{worst}: {rings:?}");
    assert!((l - 1.0).abs() < 0.004, "{l}");
    assert!(((s.water_volume() - v0) / v0).abs() < 1e-12);
}

/// Still water in a tank at rest, with a frame that turns laid over all of it: the frame's centrifugal and
/// Coriolis forces cancel, face by face, so nothing starts to move. The momentum predictor had the first of
/// them alone, and the water ran at 3 % of the rim's speed.
#[test]
fn still_water_stays_still_in_a_frame_that_turns() {
    for momentum_predictor in [false, true] {
        for outer_iterations in [1, 2] {
            let mesh = tank(&[(R1, R2, 4, 24)], 8);
            let names: Vec<String> = mesh.patches().iter().map(|p| p.name.clone()).collect();
            let bcs: Vec<(&str, FreeSurfaceBc)> = names.iter().map(|n| (n.as_str(), FreeSurfaceBc::Wall([0.0; 3]))).collect();
            let st = Settings { momentum_predictor, outer_iterations, ..settings() };
            let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, st).unwrap();
            s.set_water(|x| x[2] < DEPTH);
            let (n, nb) = (s.m.n_cells(), s.m.mesh.n_faces() - s.m.n_internal());
            s.rotation = Some(VofRotation::frozen(&s.m, vec![("Tank".into(), spin(), (0..n).collect(), vec![false; nb])]));
            let mut most = 0.0f64;
            for _ in 0..20 {
                most = most.max(s.step(5e-3).max_speed);
            }
            println!("predictor {momentum_predictor}, {outer_iterations} outer iterations: the fastest cell at {most:.1e} m/s of the rim's {:.2}", OMEGA * R2);
            assert!(most < 1e-9 * OMEGA * R2, "predictor {momentum_predictor}, {outer_iterations} outer iterations: {most:.2e} m/s in still water");
        }
    }
}

/// Square cells, `n` to a length of 1 m, between two squares round the axis, 2 and 4 m wide.
fn squares(n: usize) -> PolyMesh {
    let (wide, side) = (4 * n, 4 * n + 1);
    let at = |i: usize| i as f64 / n as f64 - 2.0;
    let points = (0..2 * side * side).map(|p| [at(p % side), at(p / side % side), 0.1 * (p / side / side) as f64]).collect();
    let cells = (0..wide * wide).map(|c| [c % wide, c / wide]).filter(|c| !c.iter().all(|i| (n..3 * n).contains(i)));
    let corners = |p: usize| [p, p + 1, p + side + 1, p + side].into_iter();
    let faces = |[i, j]: [usize; 2]| hex_faces(&corners(j * side + i).chain(corners((side + j) * side + i)).collect::<Vec<_>>().try_into().unwrap());
    let patches = [("inside", PatchKind::Patch), ("outside", PatchKind::Patch), ("flat", PatchKind::Empty)];
    build(points, &cells.map(faces).collect::<Vec<_>>(), &patches.map(|(name, kind)| PatchSpec::new(name, kind)), |_, x| {
        if x.iter().all(|x| x[2] == 0.0) || x.iter().all(|x| x[2] > 0.0) {
            2
        } else {
            usize::from(!x.iter().all(|x| x[0].abs().max(x[1].abs()) < 1.5))
        }
    })
    .unwrap()
}

/// Water that goes outwards and round an axis, the same all the way round it (r u_r = 0.24 m²/s, r u_θ = 0.36 m²/s), on square cells of 0.1 m, after 6 s in which the frame of a zone
/// with the radius 1.7 m turns at `omega`: r u_θ in the ring just outside the zone over what it ought to be, and how far the velocity is from the exact one anywhere (the root of the mean
/// square, m/s).
fn a_stream_through_an_edge(omega: f64) -> [f64; 2] {
    let stream = |x: [f64; 3]| {
        let r2 = x[0] * x[0] + x[1] * x[1];
        [(0.24 * x[0] - 0.36 * x[1]) / r2, (0.24 * x[1] + 0.36 * x[0]) / r2, 0.0]
    };
    let given = FreeSurfaceBc::Inlet { velocity: [0.0; 3], alpha: 1.0 };
    let st = Settings { phases: Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1e-3, mu_air: 1.8e-5 }, gravity: [0.0, 0.0, -G], ..Default::default() };
    let mut s = TwoPhase::new(FvMesh::new(squares(10)), &[("inside", given.clone()), ("outside", given)], st).unwrap();
    s.set_water(|_| true);
    s.set_velocity(stream);
    // (what goes in and out through the faces' centres does not quite make up for itself: the right side takes the rest)
    let (fc, sf, ni) = (s.m.mesh.face_centres().to_vec(), s.m.mesh.face_areas().to_vec(), s.m.n_internal());
    let sides: Vec<usize> = (ni..s.m.mesh.n_faces()).filter(|&f| sf[f][2] == 0.0).collect();
    let through = |f: usize, v: [f64; 3]| (0..3).map(|i| v[i] * sf[f][i]).sum::<f64>();
    let rest = sides.iter().map(|&f| through(f, stream(fc[f]))).sum::<f64>() / 0.4;
    for f in sides {
        let mut v = stream(fc[f]);
        if fc[f][0] > 2.0 - 1e-9 {
            v[0] -= rest;
        }
        (0..3).for_each(|i| s.u[i].boundary[f - ni] = v[i]);
        s.flux[f] = through(f, v);
    }
    let cc = s.m.mesh.cell_centres().to_vec();
    let between = |from: f64, to: f64| -> Vec<usize> { (0..cc.len()).filter(|&c| (from..to).contains(&cc[c][0].hypot(cc[c][1]))).collect() };
    // (the frame goes on through the square inside, or its flux would have to go round the corners there too)
    let turning = (ni..s.m.mesh.n_faces()).map(|f| fc[f][0].abs().max(fc[f][1].abs()) < 1.5).collect();
    let turns = Spin { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], omega };
    s.rotation = Some(VofRotation::frozen(&s.m, vec![("Zone".into(), turns, between(0.0, 1.7), turning)]));
    s.reset_mass_monitor();
    for _ in 0..240 {
        s.step(0.025);
    }
    let u = |c: usize| [s.u[0].cells[c], s.u[1].cells[c]];
    let outside: Vec<f64> = between(1.7, 1.9).into_iter().map(|c| (cc[c][0] * u(c)[1] - cc[c][1] * u(c)[0]) / 0.36).collect();
    let off: f64 = (0..cc.len()).map(|c| (0..2).map(|i| (u(c)[i] - stream(cc[c])[i]).powi(2)).sum::<f64>()).sum();
    [outside.iter().sum::<f64>() / outside.len() as f64, (off / cc.len() as f64).sqrt()]
}

/// The frame's flux goes round the corners along such an edge, slower than the frame. With the whole of the frame's force there the water lost swirl as it left the zone, 14 % of it
/// here, or got as much if the frame turned the other way.
#[test]
fn a_stream_keeps_its_swirl_where_it_leaves_a_zone_whose_edge_goes_in_steps() {
    for omega in [1.0, -1.0] {
        let [swirl, off] = a_stream_through_an_edge(omega);
        println!("a frame at {omega} rad/s: {swirl:.4} of the swirl outside it, the velocity off by {off:.4} m/s");
        assert!((swirl - 1.0).abs() < 0.01, "a frame at {omega} rad/s: {swirl} of the swirl");
        assert!(off < 0.01, "a frame at {omega} rad/s: the velocity off by {off} m/s");
    }
}

/// The tank in two rings, the inner one a sliding mesh joined to the outer one at r = RM: `across` cells across each,
/// eight and ten times as many round them, four times as many high.
fn sliding_tank(across: usize) -> (TwoPhase, SlidingMesh, Vec<bool>) {
    let base = tank(&[(R1, RM, across, 8 * across), (RM, R2, across, 10 * across)], 4 * across);
    let zone = region_of(&base, "inner");
    let spec = InterfaceSpec { name: "gap".into(), side_a: vec!["rotor_out".into()], side_b: vec!["stator_in".into()] };
    let (sliding, glued) = SlidingMesh::new(base, &zone, [0.0; 3], [0.0, 0.0, 1.0], OMEGA, vec![spec]).unwrap();
    let mut inside = vec![false; glued.n_cells()];
    for &c in &zone {
        inside[c] = true;
    }
    let mut s = start(glued);
    // the inner ring is a rotating zone of the run (the momentum equation then takes the whole
    // viscous stress)
    let mut rotation = VofRotation::frozen(&s.m, vec![]);
    rotation.add_sliding("Rotor", spin(), zone);
    s.rotation = Some(rotation);
    (s, sliding, inside)
}

/// Every wall turns with the tank (the inner ring's with its cells, the outer ring's along
/// themselves).
fn walls(_patch: usize, x: [f64; 3], _on_zone: bool) -> [f64; 3] {
    spin().velocity(x)
}

/// Water that turns with its tank as one body goes on doing so, though the inner ring of cells turns with it and the outer
/// one stands still. The ring that turned had 6 % of its pressure in the first step, never more than two thirds of it, and
/// its water moved outwards at 0.07 m/s.
#[test]
fn a_full_tank_with_a_sliding_inner_ring_turns_as_one_body() {
    let across = 4;
    let (mut s, mut mesh, inside) = sliding_tank(across);
    s.set_water(|_| true);
    s.reset_mass_monitor();
    let dt = 1.5e-3;
    for step in 0..40 {
        sliding::advance(&mut mesh, &mut s, dt, &inside, &walls).unwrap();
        s.step(dt);
        if ![0, 39].contains(&step) {
            continue;
        }
        // each ring of cells: r², the pressure, the speed round the axis over Ω r, the speed outwards, all as means
        let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
        let mut rings = vec![[0.0f64; 5]; 2 * across];
        for (c, x) in cc.iter().enumerate() {
            let r = x[0].hypot(x[1]);
            let u = [0, 1].map(|i| s.u[i].cells[c]);
            let ring = &mut rings[((r - R1) / (R2 - R1) * (2 * across) as f64 + 0.1) as usize];
            for (sum, y) in ring.iter_mut().zip([1.0, r * r, s.p_rgh.cells[c], (x[0] * u[1] - x[1] * u[0]) / (OMEGA * r * r), (x[0] * u[0] + x[1] * u[1]) / r]) {
                *sum += vol[c] * y;
            }
        }
        let mean = |i: usize| (0..2 * across).map(|k| rings[k][i] / rings[k][0]).collect::<Vec<f64>>();
        let (r2, p, round, outwards) = (mean(1), mean(2), mean(3), mean(4));
        let rise: Vec<f64> = (1..2 * across).map(|k| (p[k] - p[k - 1]) / (500.0 * OMEGA * OMEGA * (r2[k] - r2[k - 1]))).collect();
        println!("full tank with a sliding ring, step {}: the pressure's rise from ring to ring over the exact {rise:.3?}, speed round the axis {round:.4?}, outwards {outwards:.4?} m/s", step + 1);
        assert!(rise.iter().all(|x| (x - 1.0).abs() < 0.03), "step {step}: the pressure rises by {rise:?} of the exact");
        assert!(round.iter().all(|x| (x - 1.0).abs() < 0.002), "step {step}: the water turns at {round:?} of the tank's rate");
        assert!(outwards.iter().all(|x| x.abs() < 0.002), "step {step}: the water moves outwards at {outwards:?} m/s");
    }
}

#[test]
fn a_tank_with_a_sliding_inner_ring_takes_the_paraboloid_surface() {
    let (mut s, mut mesh, inside) = sliding_tank(3);
    let dt = 2e-3;
    for _ in 0..225 {
        sliding::advance(&mut mesh, &mut s, dt, &inside, &walls).unwrap();
        let r = s.step(dt);
        assert!(r.max_speed.is_finite());
    }
    let (worst, rings) = paraboloid_error(&s, &[R1, 0.055, RM, 0.085, R2]);
    let l = spin_up(&s);
    println!(
        "sliding mesh: turned {:.1}°, water heights against the paraboloid {rings:?}, worst {worst:.4} of the rise, angular momentum of the liquid {l:.4} of the solid body's",
        mesh.angle().to_degrees()
    );
    assert!(worst < 0.025, "{worst}: {rings:?}");
    assert!((l - 1.0).abs() < 0.006, "{l}");
}

#[test]
fn every_fluid_crosses_the_sliding_interface_without_loss_and_alpha_stays_bounded() {
    let (mut s, mut mesh, inside) = sliding_tank(2);
    let total: f64 = s.m.mesh.cell_volumes().iter().sum();
    let water0 = s.water_volume();
    let air0 = total - water0;
    let dt = 3e-3;
    for step in 0..30 {
        sliding::advance(&mut mesh, &mut s, dt, &inside, &walls).unwrap();
        s.step(dt);
        let vol = s.m.mesh.cell_volumes();
        let now: f64 = vol.iter().sum();
        let water = s.water_volume();
        let air: f64 = (0..s.m.n_cells()).map(|c| (1.0 - s.alpha.cells[c]) * vol[c]).sum();
        assert!(((now - total) / total).abs() < 1e-12, "step {step}: the cells' volume changed by {}", now - total);
        assert!(((water - water0) / water0).abs() < 1e-12, "step {step}: water {water} against {water0}");
        assert!(((air - air0) / air0).abs() < 1e-12, "step {step}: air {air} against {air0}");
        let (lo, hi) = s.alpha.cells.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
        assert!(lo > -1e-9 && hi < 1.0 + 1e-9, "step {step}: α from {lo} to {hi}");
    }
    // the surface did cross the interface: cells on both sides of it hold both fluids
    let report = &mesh.reports()[0];
    let (own, nb) = (s.m.mesh.owner(), s.m.mesh.neighbour());
    let cut = report.new_faces.iter().flat_map(|&(f, _)| [own[f], nb[f]]).filter(|&c| s.alpha.cells[c] > 0.01 && s.alpha.cells[c] < 0.99).count();
    assert!(cut > 0);
}

/// A closed box tank with calm water, the rotating zones `zones` and a floor that moves as
/// `floor` (a wall motion, or none), built from the case.
fn box_case(zones: serde_json::Value, floor: serde_json::Value) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Tank", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.07}}],
        "regions": [{"name": "Tank", "physics": "Tank",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": zones,
                     "boundaries": [
                        {"name": "Walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "Floor", "surfaces": ["floor"], "type": "wall", "motion": floor},
                        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap()
}

fn box_mesh() -> PolyMesh {
    box_mesh_of([8, 6, 6])
}

/// [`box_mesh`] with `n` cells along x, y and z.
fn box_mesh_of(n: [usize; 3]) -> PolyMesh {
    BlockMesh::new(n, [0.0; 3], [0.2, 0.15, 0.15])
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "floor", PatchKind::Wall)
        .side(5, "top", PatchKind::Patch)
        .build()
        .unwrap()
}

/// A rotor zone round the middle of the box, below the calm water, at `rpm`.
fn rotor(rpm: f64) -> serde_json::Value {
    json!([{"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.1, 0.075, 0.03], "axis": [0.0, 0.0, 1.0], "radius": 0.05, "length": 0.04},
            "model": {"type": "rotating", "rpm": rpm}}])
}

#[test]
fn a_rotating_zone_at_rest_gives_the_run_without_it_bit_for_bit() {
    let run = |zones: serde_json::Value| {
        let (mut r, _) = free_surface_run(&box_case(zones, serde_json::Value::Null), "Tank", box_mesh()).unwrap();
        // a push, so that the water moves
        r.solver.set_velocity(|x| [0.1 * (x[2] / 0.15), 0.0, 0.0]);
        let mut co = vec![];
        for _ in 0..12 {
            co.push(r.solver.step(2e-3).courant);
        }
        let s = &r.solver;
        (hash(&[&co, &s.alpha.cells, &s.u[0].cells, &s.u[1].cells, &s.u[2].cells, &s.p_rgh.cells, &s.flux]), s.rotation.is_some())
    };
    let (without, none) = run(json!([]));
    assert!(!none);
    let (with, some) = run(rotor(0.0));
    assert!(some, "the zone is built");
    assert_eq!(with, without, "{with:#018x} against {without:#018x}");
}

/// The curvature correction of the turbulence is the same whether the water is solved in a frame that turns or not: a frozen rotor laid
/// over water that swirls round its axis moves the factor next to nothing, and far more if the correction is not told of the frame.
#[test]
fn the_curvature_correction_does_not_hang_on_the_frame() {
    let factor = |rpm: f64, told: bool| {
        let mut case = serde_json::to_value(box_case(rotor(rpm), serde_json::Value::Null)).unwrap();
        case["physics"][0]["turbulence"] = json!("k_omega_sst");
        // (weak enough to meet none of its limits, which hide what they cut off)
        case["physics"][0]["curvature_correction"] = json!({"scale": 0.1});
        let (mut r, _) = free_surface_run(&serde_json::from_value(case).unwrap(), "Tank", box_mesh_of([32, 24, 6])).unwrap();
        if !told {
            let c = r.solver.turbulence.as_mut().unwrap().curvature.as_mut().unwrap();
            c.add_frame([0.0; 3], &(0..c.factor.len()).collect::<Vec<usize>>());
        }
        let off_axis = |x: [f64; 3]| [x[0] - 0.1, x[1] - 0.075];
        r.solver.set_velocity(|x| {
            let [a, b] = off_axis(x);
            // (no motion at the walls, which would push back)
            let turn = 10.0 * (1.0 - (a * a + b * b) / 0.07f64.powi(2)).max(0.0).powi(2);
            [-turn * b, turn * a, 0.0]
        });
        r.solver.step(1e-5);
        // two cells and more inside the zone
        let cc = r.solver.m.mesh.cell_centres();
        let inside = (0..cc.len()).filter(|&c| off_axis(cc[c])[0].hypot(off_axis(cc[c])[1]) < 0.03 && (cc[c][2] - 0.03).abs() < 0.01);
        let f = &r.solver.turbulence.as_ref().unwrap().curvature.as_ref().unwrap().factor;
        inside.map(|c| f[c]).collect::<Vec<f64>>()
    };
    let still = factor(0.0, true);
    let moved = |f: Vec<f64>| still.iter().zip(&f).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    let (turning, untold) = (moved(factor(300.0, true)), moved(factor(300.0, false)));
    let range = still.iter().fold([f64::MAX, f64::MIN], |r, f| [r[0].min(*f), r[1].max(*f)]);
    println!("{} cells, the factor from {:.3} to {:.3}: a frame that turns moves it by {turning:.4} at most, and by {untold:.4} untold", still.len(), range[0], range[1]);
    assert!(still.len() > 50 && range[1] < 0.9, "the swirl damps the turbulence: {range:?}");
    assert!(turning < 0.006, "a frame that turns moves the factor by {turning}");
    assert!(untold > 0.05, "or the test shows nothing: {untold}");
}

#[test]
fn a_frozen_rotor_is_built_from_the_case_with_its_walls_and_reports() {
    use fluidcraft_case::solver::Solver;
    // without blades a frame turns nothing: the calm water stays at rest
    let (mut r, _) = free_surface_run(&box_case(rotor(60.0), serde_json::Value::Null), "Tank", box_mesh()).unwrap();
    assert!(r.solver.rotation.as_ref().is_some_and(|rot| rot.has_frames()));
    for _ in 0..5 {
        r.solver.step(2e-3);
    }
    let still = (0..r.solver.m.n_cells()).map(|c| (0..3).map(|i| r.solver.u[i].cells[c].abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    assert!(still < 1e-6, "{still}");
    // the floor turns with the zone, as a stirrer's disc would
    let (mut r, _) = free_surface_run(&box_case(rotor(60.0), json!({"type": "with_zone", "zone": "Rotor"})), "Tank", box_mesh()).unwrap();
    let rot = r.solver.rotation.as_ref().expect("a rotating zone");
    assert!(rot.has_frames());
    assert_eq!(rot.zones.len(), 1);
    assert_eq!(rot.rotors.len(), 1);
    // the zone lies under the calm water at 0.07 m: no warning about the surface
    assert!(rot.warnings.is_empty(), "{:?}", rot.warnings);
    for _ in 0..5 {
        assert!(r.solver.step(2e-3).max_speed.is_finite());
    }
    let notes = r.report_lines();
    assert!(notes.iter().any(|n| n.starts_with("rotating zone Rotor at 60 rpm, frozen rotor")), "{notes:?}");
    assert!(notes.iter().any(|n| n.starts_with("rotating zone Rotor at 60 rpm: torque")), "{notes:?}");
    assert!(r.name().ends_with("rotating zones: Rotor (frozen rotor (rotating frame))"), "{}", r.name());
    // the floor swirls the water above it, which drags on the floor: torque against the turn,
    // power into the water, all of it in the liquid
    let cc = r.solver.m.mesh.cell_centres();
    let c = (0..r.solver.m.n_cells()).find(|&c| (cc[c][0] - 0.13).abs() < 0.02 && (cc[c][1] - 0.075).abs() < 0.02 && cc[c][2] < 0.02).unwrap();
    assert!(r.solver.u[1].cells[c] > 0.0, "{}", r.solver.u[1].cells[c]);
    let load = &r.solver.rotor_loads()[0];
    assert!(load.torque < 0.0 && load.power > 0.0 && load.torque_gas.abs() < 1e-9 * load.torque.abs(), "{load:?}");
    assert!((load.wetted - 1.0).abs() < 1e-9);
}
