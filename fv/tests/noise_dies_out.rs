// SPDX-License-Identifier: AGPL-3.0-or-later
//! A fluid at rest with a little noise in it and walls all round, on meshes where thin cells and thick ones meet. Nothing drives the fluid, so the noise dies out:
//! in a steady run whatever the relaxation, and in time however long the steps are.
//!
//! What makes noise grow here grows in every flow on such a mesh, and is hard to see there. All of this was found on meshes that the automatic mesher had made, a
//! turned cogwheel's and a propeller's, and takes less than a second on these. What 0.14.0 made of the noise in 60 iterations stands with each:
//!
//! - **A wide cell with many narrow ones beside it.** The pressure on the face between them hangs mostly on the narrow cell, for that is the nearer one. If the
//!   velocity goes to the face by the same weights, the pressure gives more to the fluid in the cells than it takes from the fluxes, and noise grows by 23 % in
//!   every iteration (`simple/coefficient.rs`). In 0.14.0 it died out here: what pushed a cell came from the slope of the pressure in it then, and not from its
//!   faces.
//! - **One thin layer over a crooked floor.** What the pressure pushes aside through a face that is not flat went by the slope across the thin cell (`grad.rs`).
//!   0.14.0: 10^8 times as much with a relaxation of 0.9.
//! - **Layers as thin as paper, much thicker on one side of a cell than on the other.** The same, and the pressure that closed walls beside them ask for is made of
//!   a push that has next to no room there (`simple/walls.rs`). 0.14.0: 10^12 times as much with a relaxation of 0.6 or 0.9, and 10^13 to 10^15 times in thirty
//!   steps in time.
//! - **Layers that lean along a crooked floor.** The centres of two on top of each other lie side by side, and such a stack was not taken for a crushed one
//!   (`Crushed` of the mesh). 0.14.0: 2.5 times as much with a relaxation of 0.3 or 0.6. The blade of a propeller had such stacks where its layers end, 0.4 to 2 μm
//!   thick.
//! - **Thin wedges that meet at an axis**, wide and narrow ones in turn. Where cells are thin across the faces between them, the usual weights feed noise even
//!   if every other one is only half as wide again as those beside it (`simple/coefficient.rs`). 0.14.0: 10^4 times as much with a relaxation of 0.6 where every
//!   other one is nine times as wide.
//!   And all alike, but many: what the pressure on the wide sides of a wedge does to the fluid in it is more than what it does to the fluxes through them, by a third and
//!   more (`grad/layers.rs`). With 96 round the axis friction holds that down, with 288 it does not. 0.14.0 pushed every cell by the slope of the pressure in it,
//!   and the noise died out.
//! - **A zone whose frame turns, in still air.** The frame's force turns what the air does round, and an iteration that took it from where it started ended further out
//!   (`mrf.rs`). This one grew on plain boxes too. 0.14.0: 10^9 to 10^12 times as much on boxes and bricks, whatever the relaxation.

#[path = "common/thin_and_wide.rs"]
mod thin_and_wide;

use fluidcraft_case::rotation::Spin;
use fluidcraft_fv::mrf::RotatingZone;
use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::f64::consts::PI;
use thin_and_wide::{any, meshes};

/// How thin the layers are, m.
const THIN: f64 = 1e-6;

/// The fluid on `mesh`, with noise of a thousandth of a nanometre per second.
fn at_rest(mesh: PolyMesh, nu: f64, alpha_u: f64) -> Simple {
    let walls: Vec<String> = mesh.patches().iter().filter(|p| p.kind != PatchKind::Empty).map(|p| p.name.clone()).collect();
    let bcs: Vec<(&str, FlowBc)> = walls.iter().map(|w| (w.as_str(), FlowBc::Wall([0.0; 3]))).collect();
    let settings = Settings { nu, alpha_u, convection: Convection::LimitedLinear, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    let dims = s.dims as u64;
    s.set_velocity(move |x| {
        let place = x.iter().fold(0, |k: u64, x| k.wrapping_mul(1_000_003) ^ x.to_bits());
        [0, 1, 2].map(|i| if i < dims { 1e-12 * (any(place.wrapping_add(i)) - 0.5) } else { 0.0 })
    });
    s
}

/// The root of twice the energy of all that moves.
fn moves(s: &Simple) -> f64 {
    let vol = s.m.mesh.cell_volumes();
    (0..s.m.n_cells()).map(|c| vol[c] * s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>()).sum::<f64>().sqrt()
}

/// Whether the noise in `s` gets smaller all the time over 60 iterations, and to less than half.
fn dies_out(mut s: Simple, name: &str) {
    let first = moves(&s);
    let mut half = 0.0;
    for it in 1..=60 {
        s.iterate();
        if it == 30 {
            half = moves(&s);
        }
    }
    let left = moves(&s);
    let what = format!("{name}, relaxation {}: {:.2e} of the noise is left after 30 iterations, {:.2e} after 60", s.settings.alpha_u, half / first, left / first);
    println!("{what}");
    assert!(left < half && left < 0.5 * first, "{what}");
}

#[test]
fn noise_dies_out_in_a_steady_run() {
    for (name, mesh) in meshes(THIN) {
        for alpha_u in [0.3, 0.6, 0.9] {
            dies_out(at_rest(mesh.clone(), 1e-4, alpha_u), name);
        }
    }
}

/// A round tank 2 m wide and 0.1 m deep: six rings of `around` cells, every other one `wide` times as wide as those beside it. The innermost meet at the axis.
fn tank(around: usize, wide: f64) -> PolyMesh {
    let pair = 4.0 * PI / around as f64;
    let angle = |j: usize| pair * ((j / 2) as f64 + if j % 2 == 1 { wide / (1.0 + wide) } else { 0.0 });
    let corner = |i: usize, j: usize| if i == 0 { 0 } else { 1 + (i - 1) * around + j % around };
    let (mut points, up) = (vec![], 1 + 6 * around);
    for z in [0.0, 0.1] {
        points.push([0.0, 0.0, z]);
        points.extend((0..6 * around).map(|k| ((k / around + 1) as f64 / 6.0, angle(k % around))).map(|(r, a)| [r * a.cos(), r * a.sin(), z]));
    }
    let cell = |c: usize| {
        let (i, j) = (c / around, c % around);
        let mut round = vec![corner(i, j), corner(i + 1, j), corner(i + 1, j + 1), corner(i, j + 1)];
        round.truncate(if i == 0 { 3 } else { 4 });
        let mut faces: Vec<Vec<usize>> = (0..round.len()).map(|k| (round[k], round[(k + 1) % round.len()])).map(|(a, b)| vec![a, b, b + up, a + up]).collect();
        faces.push(round.iter().map(|a| a + up).collect());
        faces.push(round);
        faces
    };
    let sides = [PatchSpec::new("wall", PatchKind::Wall), PatchSpec::new("ends", PatchKind::Empty)];
    build(points, &(0..6 * around).map(cell).collect::<Vec<_>>(), &sides, |_, p| usize::from(p.iter().all(|x| x[2] == p[0][2]))).unwrap()
}

#[test]
fn noise_dies_out_between_wedges_that_meet_at_an_axis() {
    for (around, wide) in [(96, 1.5), (96, 2.5), (24, 9.0), (288, 1.0), (576, 1.0)] {
        for alpha_u in [0.3, 0.6, 0.9] {
            dies_out(at_rest(tank(around, wide), 1e-4, alpha_u), &format!("{around} wedges, every other one {wide} times as wide as those beside it"));
        }
    }
}

/// A room of 2 × 2 m with a round zone in the middle, 1.6 m wide, whose frame turns 30 times a minute. Nothing in it turns.
#[test]
fn noise_dies_out_in_a_zone_whose_frame_turns() {
    let flat = |shape| BlockMesh::new_2d(12, 12, [-1.0; 2], [1.0; 2], 0.1).shape(shape).build().unwrap();
    let in_space = BlockMesh::new([8; 3], [-1.0; 3], [1.0; 3]).build().unwrap();
    let rooms = [("boxes", flat(CellShape::Hex), 1e-5), ("bricks", flat(CellShape::Poly), 1e-5), ("triangles", flat(CellShape::Prism), 1e-3), ("boxes in space", in_space, 1e-3)];
    for (name, mesh, nu) in rooms {
        for alpha_u in [0.3, 0.6, 0.9] {
            let mut s = at_rest(mesh.clone(), nu, alpha_u);
            let spin = Spin::from_rpm(30.0, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
            let cells = s.m.mesh.cell_centres().iter().enumerate().filter(|(_, x)| x[0].hypot(x[1]) < 0.8 && x[2].abs() < 0.6).map(|(c, _)| c).collect();
            let zone = RotatingZone::new(&s.m, "Rotor", spin, cells, &vec![false; s.m.mesh.n_faces() - s.m.n_internal()]);
            s.add_momentum_source(Box::new(zone));
            dies_out(s, name);
        }
    }
}

#[test]
fn noise_does_not_grow_in_time() {
    for (name, mesh) in meshes(THIN) {
        for dt in [1e-4, 1e-2, 1.0] {
            let mut s = at_rest(mesh.clone(), 1e-4, 0.9);
            s.start_transient(dt, TimeScheme::Bdf2);
            // the first step makes of the noise a flow that closes in every cell
            s.step(5, 0.0);
            let first = moves(&s);
            let mut most = first;
            for _ in 2..=30 {
                s.step(5, 0.0);
                most = moves(&s).max(most);
            }
            let what = format!("{name}, steps of {dt} s: at most {:.4e} of what the first step left, and {:.4e} at the end", most / first, moves(&s) / first);
            println!("{what}");
            assert!(most <= 1.01 * first, "{what}");
        }
    }
}
