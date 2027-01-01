// SPDX-License-Identifier: AGPL-3.0-or-later
//! The forces between a cell of water and one of air: water that is pushed along a tube, spray and films that fall, a wave and a vortex
//! that nothing brakes, and a thick liquid over thin layers (`TwoPhase::gain`, `vof/inter/gravity.rs`).

#[path = "common/crushed.rs"]
mod crushed;

use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{hex_faces, BlockMesh};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::PatchKind;
use std::f64::consts::TAU;

/// A plane box of `n` cells of `dx`, its sides without friction but for the ones named otherwise.
fn plane_box(n: [usize; 2], dx: f64, sides: [FreeSurfaceBc; 4], settings: Settings) -> TwoPhase {
    let names = ["left", "right", "bottom", "top"];
    let mut mesh = BlockMesh::new_2d(n[0], n[1], [0.0; 2], [n[0] as f64 * dx, n[1] as f64 * dx], dx);
    for (k, (name, bc)) in names.iter().zip(&sides).enumerate() {
        mesh = mesh.side(k, name, if matches!(bc, FreeSurfaceBc::Slip) { PatchKind::Wall } else { PatchKind::Patch });
    }
    let bcs: Vec<(&str, FreeSurfaceBc)> = names.into_iter().zip(sides).collect();
    TwoPhase::new(FvMesh::new(mesh.build().unwrap()), &bcs, settings).unwrap()
}

/// A plug of water in a tube with a higher pressure behind it: the pressure is all there is to speed it up, and all of its mass goes with
/// it, and that of the air. (With the mean of the two cells' 1/ρ on the face between them, only the air's counts there, and the water
/// lacked half a cell at each end: a plug of six cells sped up by a fifth too much.)
#[test]
fn a_plug_of_water_in_a_tube_speeds_up_by_its_mass() {
    let (cells, dx, push) = (24, 0.01, 1000.0);
    for (from, to) in [(8.0, 14.0), (8.3, 14.6), (9.5, 12.5)] {
        let sides = [FreeSurfaceBc::Atmosphere(push), FreeSurfaceBc::Atmosphere(0.0), FreeSurfaceBc::Slip, FreeSurfaceBc::Slip];
        let mut s = plane_box([cells, 1], dx, sides, Settings { gravity: [0.0; 3], ..Default::default() });
        s.set_water(|x| x[0] > from * dx && x[0] < to * dx);
        let ph = s.settings.phases;
        let mass: f64 = s.alpha.cells.iter().map(|&a| ph.rho(a) * dx).sum();
        let dt = 1e-5;
        s.step(dt);
        let want = push / mass * dt;
        let off = s.u[0].cells.iter().map(|u| (u / want - 1.0).abs()).fold(0.0, f64::max);
        println!("water from {from} to {to} cells: {:.5} m/s, by its mass {want:.5}, at most {off:.1e} off", s.u[0].cells[11]);
        assert!(off < 1e-3, "{off:e} off the speed that its mass gives it");
    }
}

/// Water that falls through still air in a tall closed box: how fast after 0.08 s, over g t. `share` is the water in each of its cells, and it
/// is a block of eight cells by eight in the middle of the box, or (`film`) one cell thick along a wall.
fn falls(share: f64, film: bool) -> f64 {
    let (size, dx) = (0.1, 0.0125);
    let mut s = plane_box([40, 64], dx, [0; 4].map(|_| FreeSurfaceBc::Slip), Settings { gravity: [0.0, -9.81, 0.0], ..Default::default() });
    let (left, right) = if film { (0.0, dx) } else { (2.0 * size, 3.0 * size) };
    s.set_water(|x| x[0] > left && x[0] < right && x[1] > 6.0 * size && x[1] < 7.0 * size);
    s.alpha.cells.iter_mut().for_each(|a| *a *= share);
    let (mut t, mut dt) = (0.0, 1e-4);
    while t < 0.08 {
        dt = s.stable_dt(0.4, 0.25, (dt * 1.2f64).min(2e-3)).min(0.08 - t).max(1e-9);
        s.step(dt);
        t += dt;
    }
    let water: f64 = s.alpha.cells.iter().sum();
    let speed: f64 = s.alpha.cells.iter().zip(&s.u[1].cells).map(|(a, u)| a * u).sum::<f64>() / water;
    -speed / (9.81 * t)
}

/// Spray and thin films have all of their weight. (With the level of a cell taken from the cells above and below it too, it lay under the
/// middle of every cell of a mist, and with a tenth of water in them the cells weighed nothing: the mist hung in the air.)
#[test]
fn spray_and_films_fall() {
    let runs = [(1.0, false), (0.33, false), (0.1, false), (0.1, true)];
    let got: Vec<f64> = runs.iter().map(|&(share, film)| falls(share, film)).collect();
    for ((share, film), x) in runs.iter().zip(&got) {
        println!("{} with {:.0} % water in its cells: {:.1} % of g t", if *film { "a film" } else { "a block" }, 100.0 * share, 100.0 * x);
    }
    // the air beside a thin mist takes a little of its speed
    assert!((got[0] - 1.0).abs() < 0.01 && (got[1] - 1.0).abs() < 0.02, "{got:?}");
    assert!(got[2] > 0.95 && got[2] < 1.01 && got[3] > 0.95 && got[3] < 1.01, "{got:?}");
}

/// Water and air with next to no friction, under gravity along the axis `up`.
fn without_friction(up: usize) -> Settings {
    let mut gravity = [0.0; 3];
    gravity[up] = -9.81;
    Settings { phases: Phases { rho_water: 998.0, rho_air: 1.2, mu_water: 998e-6, mu_air: 1.8e-5 }, gravity, ..Default::default() }
}

/// A standing wave, one wavelength of 1 m in a box of 32 cells by 48, swings on at its own pace. Of its height a tenth is gone after three
/// periods (a fifth with the mean of the two cells' 1/ρ on the surface), and it swings 1 % too slowly (3 % too fast).
#[test]
fn a_wave_keeps_its_height_and_its_pace() {
    let (n, k, depth, height) = (32, TAU, 1.0, 0.1 / TAU);
    let dx = 1.0 / n as f64;
    let mut s = plane_box([n, 3 * n / 2], dx, [0; 4].map(|_| FreeSurfaceBc::Slip), without_friction(1));
    s.set_water(|x| x[1] < depth + height * (k * x[0]).cos());
    let ph = s.settings.phases;
    // two deep fluids, one over the other
    let pace = (9.81 * k * (ph.rho_water - ph.rho_air) / (ph.rho_water + ph.rho_air)).sqrt();
    let wave: Vec<f64> = s.m.mesh.cell_centres().iter().map(|x| 2.0 * dx * dx * (k * x[0]).cos()).collect();
    let high = |s: &TwoPhase| s.alpha.cells.iter().zip(&wave).map(|(a, w)| a * w).sum::<f64>();
    let first = high(&s);
    let (mut t, mut dt, mut last, mut ups) = (0.0, 1e-3, first, vec![]);
    let mut top = 0.0f64;
    while t < 3.2 * TAU / pace {
        dt = s.stable_dt(0.5, 0.25, (dt * 1.2f64).min(5e-3));
        s.step(dt);
        t += dt;
        let now = high(&s);
        if last < 0.0 && now >= 0.0 {
            ups.push(t - dt * now / (now - last));
        }
        if t > 2.8 * TAU / pace {
            top = top.max(now);
        }
        last = now;
    }
    let (left, off) = (top / first, (ups.len() - 1) as f64 * TAU / (ups[ups.len() - 1] - ups[0]) / pace - 1.0);
    println!("after three periods {:.1} % of the wave's height is left, and it swings {:+.2} % too fast", 100.0 * left, 100.0 * off);
    assert!(left > 0.87 && left < 1.0, "{left} of the wave's height is left");
    assert!(off.abs() < 0.02, "the wave swings {off} too fast");
}

/// A dam of a liquid of 100 Pa·s on a slippery floor with three layers of cells a tenth of a millimetre high, in steps of 5 to 10 ms, runs as
/// it does without the thin layers. (With the mean of the two cells' 1/ρ on the faces between liquid and air it was lost within six steps.)
#[test]
fn a_thick_liquid_runs_over_thin_layers_as_it_does_without_them() {
    let run = |layer: Option<f64>| {
        let mesh = crushed::Stack { layer, lean: 0.0, bump: 0.0, pushed: 0.0 }.mesh();
        let bcs = [("inlet", FreeSurfaceBc::Slip), ("outlet", FreeSurfaceBc::Slip), ("floor", FreeSurfaceBc::Slip), ("roof", FreeSurfaceBc::Atmosphere(0.0))];
        let phases = Phases { mu_water: 100.0, ..Phases::water_air() };
        let mut s = TwoPhase::new(mesh, &bcs, Settings { phases, gravity: [0.0, -9.81, 0.0], ..Default::default() }).unwrap();
        s.set_water(|x| x[0] < 1.0 && x[1] < 0.6);
        // how far the middle of the liquid is from the wall behind it
        let middle = |s: &TwoPhase| {
            let mesh = &s.m.mesh;
            let of = |x: fn([f64; 3]) -> f64| -> f64 { s.alpha.cells.iter().zip(mesh.cell_volumes()).zip(mesh.cell_centres()).map(|((a, v), c)| a * v * x(*c)).sum() };
            of(|c| c[0]) / of(|_| 1.0)
        };
        let (first, mut top) = (middle(&s), 0.0f64);
        for k in 0..30 {
            s.step(5e-3 * [1.0, 1.2, 1.4, 1.6, 1.8, 2.0][k.min(5)]);
            let fastest = (0..s.alpha.cells.len()).filter(|&c| s.alpha.cells[c] > 0.5).map(|c| s.u[0].cells[c].hypot(s.u[1].cells[c])).fold(0.0, f64::max);
            top = top.max(fastest);
        }
        (top, middle(&s) - first)
    };
    let (plain, thin) = (run(None), run(Some(1e-4)));
    println!("a thick liquid runs at most {:.2} m/s and {:.1} mm in 0.29 s, over thin layers {:.2} m/s and {:.1} mm", plain.0, 1e3 * plain.1, thin.0, 1e3 * thin.1);
    assert!((thin.0 / plain.0 - 1.0).abs() < 0.15, "{thin:?} and {plain:?}");
    assert!((thin.1 / plain.1 - 1.0).abs() < 0.05, "{thin:?} and {plain:?}");
}

/// The vortex: its speed at the radius `r`, m/s, fastest (0.65 m/s) at 22 mm, and the height of its surface there, 20 mm at the shaft.
fn vortex(r: f64) -> (f64, f64) {
    let (fastest, at, shaft) = (0.65, 0.022, 0.0085);
    let dip = |r: f64| 2.0 * fastest * fastest * at * at / (9.81 * (at * at + r * r));
    (2.0 * fastest * at * r / (at * at + r * r), 0.02 + dip(shaft) - dip(r))
}

/// A vortex between a shaft and a wall that turn with it stands still, though its surface is steep: it rises 56 mm on its way of 33 mm. (With
/// the mean of the two cells' 1/ρ on the surface the pressure under it was that of a surface half a cell off, and the vortex became 1.9 mm
/// flatter in a tenth of a second.)
#[test]
fn a_steep_vortex_stands_still() {
    let (shaft, out, high, rings, round, layers) = (0.0085, 0.042, 0.1, 14, 24, 23);
    let id = |i: usize, j: usize, k: usize| i + (rings + 1) * (j % round + round * k);
    let (mut points, mut cells) = (vec![], vec![]);
    for k in 0..=layers {
        for j in 0..round {
            for i in 0..=rings {
                let (r, t) = (shaft + (out - shaft) * i as f64 / rings as f64, TAU * j as f64 / round as f64);
                points.push([r * t.cos(), r * t.sin(), high * k as f64 / layers as f64]);
            }
        }
    }
    for k in 0..layers {
        for j in 0..round {
            for i in 0..rings {
                let ring = |k: usize| [id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k)];
                let (a, b) = (ring(k), ring(k + 1));
                cells.push(hex_faces(&[a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3]]));
            }
        }
    }
    let specs = ["shaft", "wall", "below", "above"].map(|name| PatchSpec::new(name, PatchKind::Wall));
    let mesh = build(points, &cells, &specs, |_, p| {
        let round_at = |r: f64| p.iter().all(|q| (q[0].hypot(q[1]) - r).abs() < 1e-9);
        match (round_at(shaft), round_at(out)) {
            (true, _) => 0,
            (_, true) => 1,
            _ if p[0][2] < 0.5 * high => 2,
            _ => 3,
        }
    })
    .unwrap();
    let bcs = [("shaft", FreeSurfaceBc::Wall([0.0; 3])), ("wall", FreeSurfaceBc::Wall([0.0; 3])), ("below", FreeSurfaceBc::Slip), ("above", FreeSurfaceBc::Slip)];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, without_friction(2)).unwrap();
    s.set_water(|x| x[2] < vortex(x[0].hypot(x[1])).1);
    let speed = |x: [f64; 3]| {
        let r = x[0].hypot(x[1]);
        [-vortex(r).0 * x[1] / r, vortex(r).0 * x[0] / r, 0.0]
    };
    s.set_velocity(speed);
    // the shaft and the wall turn with the water beside them
    let (ni, fc) = (s.m.n_internal(), s.m.mesh.face_centres());
    for f in s.m.mesh.patches()[..2].iter().flat_map(|p| p.faces()) {
        for (u, v) in s.u.iter_mut().zip(speed(fc[f])) {
            u.boundary[f - ni] = v;
        }
    }
    let vol = s.m.mesh.cell_volumes().to_vec();
    let turn: Vec<[f64; 2]> = s.m.mesh.cell_centres().iter().zip(&vol).map(|(x, v)| [-x[1] * v, x[0] * v]).collect();
    // how high the water stands in each ring, and how much it turns
    let tell = |s: &TwoPhase| {
        let (mut level, mut swirl) = (vec![[0.0f64; 2]; rings], 0.0);
        for (c, a) in s.alpha.cells.iter().enumerate() {
            let ring = &mut level[c % rings];
            (ring[0], ring[1]) = (ring[0] + vol[c], ring[1] + a * vol[c]);
            swirl += a * (turn[c][0] * s.u[0].cells[c] + turn[c][1] * s.u[1].cells[c]);
        }
        (level.iter().map(|l| high * l[1] / l[0]).collect::<Vec<f64>>(), swirl)
    };
    let (at_first, turns) = tell(&s);
    let (mut t, mut dt) = (0.0, 5e-4);
    while t < 0.1 {
        dt = s.stable_dt(0.5, 0.25, (dt * 1.2f64).min(2e-3)).min(0.1 - t).max(1e-9);
        s.step(dt);
        t += dt;
    }
    let (now, left) = tell(&s);
    let moved: Vec<f64> = now.iter().zip(&at_first).map(|(a, b)| 1e3 * (a - b)).collect();
    println!("after 0.1 s the vortex stands, from the shaft outwards, {moved:.1?} mm higher, and {:.2} % of its swirl is left", 100.0 * left / turns);
    assert!(moved[0].abs() < 0.8, "the vortex's foot moved {} mm", moved[0]);
    assert!(moved.iter().all(|x| x.abs() < 1.8), "the surface moved {moved:?} mm");
    assert!((left / turns - 1.0).abs() < 0.004, "{} of the swirl is left", left / turns);
}
