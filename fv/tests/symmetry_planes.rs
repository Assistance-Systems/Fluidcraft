// SPDX-License-Identifier: AGPL-3.0-or-later
//! Symmetry planes and slip walls beside a flow where friction counts. The fluid that comes up to such a plane is slowed by its
//! own friction, 2 ν ∂u_n/∂n on the plane; the velocities along the plane feel nothing of it. So the three velocity components
//! have different matrices beside the plane, and the pressure equation has one coefficient for all of them.
//!
//! * Kovasznay's flow behind a grid (L. I. G. Kovasznay, "Laminar flow behind a two-dimensional grid", Proc. Camb. Phil. Soc.
//!   44, 1948, 58-62), an exact solution of the steady Navier-Stokes equations whose lines y = 0 and y = 1/2 are symmetry
//!   planes: the errors with symmetry planes and with slip walls there against those with the exact velocities given there.
//! * The vortex of Taylor and Green (1937) in a box with slip walls, which only friction slows down, as exp(−2 π² ν t): in the
//!   single-phase, the free-surface and the two-fluid solver, in each of the three coordinate planes.
//!
//! `cargo test -p fluidcraft-fv --release --test symmetry_planes -- --nocapture`

use fluidcraft_case::eulerian::{DragLaw, LiftModel, Pair, PairKind, TurbulentDispersion, WallLubrication};
use fluidcraft_fv::eulerian::{self, PatchBc, TwoFluid};
use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::vof::inter::{self, Phases};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::{FvMesh, ScalarField};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;

/// What stands on the lines y = 0 and y = 1/2.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Sides {
    Given,
    Symmetry,
    Slip,
}

/// Kovasznay's flow at Reynolds number `re` on n cells across, along x or (`along_y`) along y: the rms errors of the velocity
/// along the stream, of the one across it and of the pressure, and the iterations it took.
fn kovasznay(n: usize, re: f64, sides: Sides, along_y: bool) -> ([f64; 3], usize) {
    let lambda = 0.5 * re - (0.25 * re * re + 4.0 * PI * PI).sqrt();
    let u = move |x: f64, y: f64| 1.0 - (lambda * x).exp() * (2.0 * PI * y).cos();
    let v = move |x: f64, y: f64| lambda / (2.0 * PI) * (lambda * x).exp() * (2.0 * PI * y).sin();
    let p = move |x: f64| 0.5 * (1.0 - (2.0 * lambda * x).exp());
    let kind = match sides {
        Sides::Given => PatchKind::Patch,
        Sides::Symmetry => PatchKind::Symmetry,
        Sides::Slip => PatchKind::Wall,
    };
    let (cells, low, high, side) = if along_y { ([n, 3 * n], [0.0, -0.5], [0.5, 1.0], [2, 3, 0, 1]) } else { ([3 * n, n], [-0.5, 0.0], [1.0, 0.5], [0, 1, 2, 3]) };
    let mesh = BlockMesh::new_2d(cells[0], cells[1], low, high, 0.1)
        .side(side[0], "in", PatchKind::Patch)
        .side(side[1], "out", PatchKind::Patch)
        .side(side[2], "low", kind)
        .side(side[3], "high", kind)
        .build()
        .unwrap();
    let exact = move |q: [f64; 3]| if along_y { [v(q[1], q[0]), u(q[1], q[0]), 0.0] } else { [u(q[0], q[1]), v(q[0], q[1]), 0.0] };
    let plane = || if sides == Sides::Given { FlowBc::inlet(exact) } else { FlowBc::Symmetry };
    let bcs = [("in", FlowBc::inlet(exact)), ("out", FlowBc::inlet(exact)), ("low", plane()), ("high", plane())];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1.0 / re, convection: Convection::Central, ..Default::default() }).unwrap();
    let (iterations, r) = s.solve(1e-9, 3000, |_, _| {});
    assert!(r.below(2, 1e-9), "{sides:?}, Re {re}, {n} cells, along y {along_y}: not settled after {iterations} iterations, {r:?}");
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    let (along, across) = if along_y { (1, 0) } else { (0, 1) };
    let total: f64 = vol.iter().sum();
    let off = |c: usize| s.p.cells[c] - p(cc[c][along]);
    let level = (0..cc.len()).map(|c| off(c) * vol[c]).sum::<f64>() / total;
    let rms = |e: &dyn Fn(usize) -> f64| ((0..cc.len()).map(|c| e(c).powi(2) * vol[c]).sum::<f64>() / total).sqrt();
    let errors = [rms(&|c| s.u[along].cells[c] - u(cc[c][along], cc[c][across])), rms(&|c| s.u[across].cells[c] - v(cc[c][along], cc[c][across])), rms(&|c| off(c) - level)];
    (errors, iterations)
}

/// A symmetry plane is as exact as the flow itself given there, on a coarse mesh and on a fine one, in a slow flow and in a quicker
/// one, and it does not matter which way the plane faces. (With a zero gradient of the velocity along the normal, as symmetry planes
/// had it, the velocity across the stream was 17 times further off at Re 20 and 38 times at Re 1, and slip walls that faced along x
/// never came to rest.)
#[test]
fn a_symmetry_plane_is_as_exact_as_the_flow_given_there() {
    for re in [1.0, 20.0] {
        let given = [8, 16].map(|n| kovasznay(n, re, Sides::Given, false));
        println!("Re {re}, given: {given:.3?}");
        for sides in [Sides::Symmetry, Sides::Slip] {
            let e = [8, 16].map(|n| kovasznay(n, re, sides, false));
            println!("Re {re}, {sides:?}: {e:.3?}");
            for (k, what) in ["along the stream", "across the stream", "pressure"].iter().enumerate() {
                let (coarse, fine) = (e[0].0[k], e[1].0[k]);
                assert!(fine < 1.2 * given[1].0[k], "Re {re}, {sides:?}, {what}: off by {fine:.2e}, by {:.2e} with the flow given there", given[1].0[k]);
                let (order, own) = ((coarse / fine).log2(), (given[0].0[k] / given[1].0[k]).log2());
                assert!(order > own - 0.25, "Re {re}, {sides:?}, {what}: order {order:.2}, {own:.2} with the flow given there");
            }
            let (turned, iterations) = kovasznay(16, re, sides, true);
            assert_eq!(iterations, e[1].1, "Re {re}, {sides:?}: iterations with the stream along y and along x");
            for k in 0..3 {
                assert!((turned[k] - e[1].0[k]).abs() < 1e-7 * e[1].0[k], "Re {re}, {sides:?}: the stream along y {turned:?}, along x {:?}", e[1].0);
            }
        }
    }
}

const NU: f64 = 0.05;
/// Slow, so that friction alone rules (Reynolds number 0.02).
const SPEED: f64 = 1e-3;
/// Cells along each side of the box.
const CELLS: usize = 16;

/// The planes the vortex lies in: the axes of its two velocities, and the one it does not depend on.
const PLANES: [[usize; 3]; 3] = [[0, 1, 2], [1, 2, 0], [2, 0, 1]];

/// The unit box, one cell deep along `axes[2]`, with every side a slip wall.
fn vortex_box(axes: [usize; 3]) -> FvMesh {
    let (mut n, mut high) = ([CELLS; 3], [1.0; 3]);
    n[axes[2]] = 1;
    high[axes[2]] = 1.0 / CELLS as f64;
    let mut b = BlockMesh::new(n, [0.0; 3], high);
    for (k, side) in SIDES.iter().enumerate() {
        b = b.side(k, side, PatchKind::Wall);
    }
    FvMesh::new(b.build().unwrap())
}

const SIDES: [&str; 6] = ["left", "right", "front", "back", "bottom", "top"];

/// The vortex at the start: u_a = sin πa cos πb, u_b = −cos πa sin πb, times [`SPEED`]. Its velocity through each side is zero, and
/// so is the slope of the velocity along it.
fn vortex(axes: [usize; 3], x: [f64; 3]) -> [f64; 3] {
    let (a, b) = (PI * x[axes[0]], PI * x[axes[1]]);
    let mut v = [0.0; 3];
    v[axes[0]] = SPEED * a.sin() * b.cos();
    v[axes[1]] = -SPEED * a.cos() * b.sin();
    v
}

/// How much of the vortex is left in `u`, and the largest velocity beside it (over the vortex's own).
fn left(m: &FvMesh, axes: [usize; 3], u: &[ScalarField; 3]) -> (f64, f64) {
    let start: Vec<[f64; 3]> = m.mesh.cell_centres().iter().map(|x| vortex(axes, *x)).collect();
    let dot = |f: &dyn Fn(usize, usize) -> f64| (0..start.len()).flat_map(|c| (0..3).map(move |i| (c, i))).map(|(c, i)| f(c, i)).sum::<f64>();
    let amount = dot(&|c, i| u[i].cells[c] * start[c][i]) / dot(&|c, i| start[c][i].powi(2));
    let beside = (0..start.len()).flat_map(|c| (0..3).map(move |i| (c, i))).map(|(c, i)| (u[i].cells[c] - amount * start[c][i]).abs()).fold(0.0, f64::max);
    (amount, beside / (amount * SPEED))
}

/// The time in which friction takes the vortex to 1/e, and the time steps to it.
const STEPS: usize = 200;
fn time() -> f64 {
    1.0 / (2.0 * PI * PI * NU)
}

/// The vortex keeps its shape and falls to 1/e in the time it should, to `within`.
fn check(solver: &str, axes: [usize; 3], m: &FvMesh, u: &[ScalarField; 3], within: f64) {
    let (amount, beside) = left(m, axes, u);
    println!("{solver}, vortex across axis {}: {amount:.5} left (1/e = {:.5}), other velocities {beside:.1e} of it", axes[2], (-1.0f64).exp());
    assert!((amount * 1f64.exp() - 1.0).abs() < within, "{solver}, axes {axes:?}: {amount} of the vortex left, {} is right", (-1.0f64).exp());
    assert!(beside < within, "{solver}, axes {axes:?}: velocities that do not belong to the vortex, {beside:.2e} of it");
}

#[test]
fn a_vortex_between_slip_walls_slows_down_by_its_friction_alone() {
    for axes in PLANES {
        let mut s = Simple::new(vortex_box(axes), &SIDES.map(|side| (side, FlowBc::Symmetry)), Settings { nu: NU, convection: Convection::Central, ..Default::default() }).unwrap();
        s.set_velocity(|x| vortex(axes, x));
        s.start_transient(time() / STEPS as f64, TimeScheme::Bdf2);
        for _ in 0..STEPS {
            s.step(20, 1e-8);
        }
        check("single phase", axes, &s.m, &s.u, 0.01);
    }
}

#[test]
fn the_free_surface_solver_slows_the_vortex_down_as_it_should() {
    for axes in PLANES {
        let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1000.0 * NU, mu_air: 1e-5 };
        let settings = inter::Settings { phases, gravity: [0.0; 3], ..Default::default() };
        let mut s = TwoPhase::new(vortex_box(axes), &SIDES.map(|side| (side, FreeSurfaceBc::Slip)), settings).unwrap();
        s.set_water(|_| true);
        s.set_velocity(|x| vortex(axes, x));
        for _ in 0..STEPS {
            s.step(time() / STEPS as f64);
        }
        check("free surface", axes, &s.m, &s.u, 0.01);
    }
}

#[test]
fn the_two_fluid_solver_slows_the_vortex_down_as_it_should() {
    for axes in PLANES {
        let pair = Pair {
            drag: DragLaw::SchillerNaumann,
            lift: LiftModel::None,
            virtual_mass: 0.5,
            dispersion: TurbulentDispersion::None,
            lubrication: WallLubrication::None,
            diameter: 1e-3,
            rho_c: 1000.0,
            mu_c: 1000.0 * NU,
            rho_d: 1.2,
            mu_d: 1.8e-5,
            fluid: true,
            surface_tension: 0.07,
            gravity: 0.0,
            packing: 1.0,
            kind: PairKind::BubblesInLiquid,
        };
        let m = vortex_box(axes);
        // no bubbles
        let alpha = vec![0.0; m.n_cells()];
        let mut s = TwoFluid::new(m, &SIDES.map(|side| (side.to_string(), PatchBc::Slip)), eulerian::Settings::new(pair, [0.0; 3]), alpha, &|x| vortex(axes, x), None).unwrap();
        for _ in 0..STEPS {
            s.step(time() / STEPS as f64).unwrap();
        }
        check("two fluids", axes, &s.m, &s.uc, 0.01);
    }
}
