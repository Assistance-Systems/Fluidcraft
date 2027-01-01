//! A plate that stands on the middle line of a stream, 1 m high and 0.25 m thick, in 2D: the half of one twice as high. The stream meets it
//! head on, turns up along it and leaves it at its edge.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::collections::BTreeMap;

/// The speed of the stream, m/s.
pub const STREAM: [f64; 3] = [1.0, 0.0, 0.0];

/// The mesh, 0.1 m deep, from 6 m before the plate to 14 m behind it and 6 m up, with `k` cells to 0.25 m by the plate.
fn mesh(k: usize) -> PolyMesh {
    let along = [
        -6.0, -4.5, -3.25, -2.25, -1.5, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.5, 10.0,
        12.0, 14.0,
    ];
    let up = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.75, 4.75, 6.0];
    let lines = |ends: &[f64]| -> Vec<f64> {
        let cut = ends.windows(2).flat_map(|w| (0..k).map(|i| w[0] + (w[1] - w[0]) * i as f64 / k as f64));
        cut.chain(ends.last().copied()).collect()
    };
    let (xs, ys) = (lines(&along), lines(&up));
    let (mut number, mut points, mut cells) = (BTreeMap::new(), vec![], vec![]);
    for (j, y) in ys.windows(2).enumerate() {
        for (i, x) in xs.windows(2).enumerate() {
            if x[0] >= 0.0 && x[1] <= 0.25 && y[1] <= 1.0 {
                continue;
            }
            let mut at = |i: usize, j: usize, l: usize| {
                *number.entry((i, j, l)).or_insert_with(|| {
                    points.push([xs[i], ys[j], 0.1 * l as f64]);
                    points.len() - 1
                })
            };
            let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
            cells.push(hex_faces(&corners.map(|(a, b, l)| at(i + a, j + b, l))));
        }
    }
    let sides = [
        PatchSpec::new("plate", PatchKind::Wall),
        PatchSpec::new("in", PatchKind::Patch),
        PatchSpec::new("out", PatchKind::Patch),
        PatchSpec::new("middle", PatchKind::Symmetry),
        PatchSpec::new("flat", PatchKind::Empty),
    ];
    build(points, &cells, &sides, |_, p| {
        let all = |i: usize, at: f64| p.iter().all(|x| x[i] == at);
        [all(0, -6.0), all(0, 14.0), all(1, 0.0) || all(1, 6.0), all(2, 0.0) || all(2, 0.1)].iter().position(|on| *on).map_or(0, |k| k + 1)
    })
    .unwrap()
}

/// The plate in [`STREAM`], which is everywhere at the start, all in the first of the two fluids.
pub fn across_a_stream(k: usize, settings: Settings) -> TwoPhase {
    let sides = [
        ("in", FreeSurfaceBc::Inlet { velocity: STREAM, alpha: 1.0 }),
        ("out", FreeSurfaceBc::Atmosphere(0.0)),
        ("plate", FreeSurfaceBc::Wall([0.0; 3])),
        ("middle", FreeSurfaceBc::Slip),
        ("flat", FreeSurfaceBc::Empty),
    ];
    let mut s = TwoPhase::new(FvMesh::new(mesh(k)), &sides, settings).unwrap();
    s.set_water(|_| true);
    s.set_velocity(|_| STREAM);
    s
}
