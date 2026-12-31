//! MARIN's dam break in two dimensions: 0.55 m of water behind a door runs down a tank of 3.22 m and meets a box of 0.161 m on its floor
//! that goes right across it, 1.17 m on.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::collections::BTreeMap;

/// Where the door stood, and the front and the back of the box, from the wall behind the water, m.
const DOOR: f64 = 1.228;
pub const FRONT: f64 = 2.3955;
const BACK: f64 = 2.5565;
/// The height of the box, m.
pub const HEIGHT: f64 = 0.161;

/// From `from` to `to` in cells of about `h`, with cells that grow from `thin` by 1.4 at the ends that ask for them.
fn cells(from: f64, to: f64, h: f64, thin: Option<f64>, first: bool, last: bool) -> Vec<f64> {
    let grown: Vec<f64> = std::iter::successors(thin, |d| Some(1.4 * d)).take_while(|d| *d < h).collect();
    let (low, high) = (if first { &grown[..] } else { &[] }, if last { &grown[..] } else { &[] });
    let rest = to - from - low.iter().sum::<f64>() - high.iter().sum::<f64>();
    let n = (rest / h).round().max(1.0) as usize;
    low.iter().copied().chain(std::iter::repeat_n(rest / n as f64, n)).chain(high.iter().rev().copied()).collect()
}

/// The mesh, 0.1 m deep, in cells of about `h`. With `thin` the first cell on the floor and on either side of the plane of the box's front is so thick.
fn mesh(h: f64, thin: Option<f64>) -> PolyMesh {
    let lines = |parts: Vec<Vec<f64>>| -> Vec<f64> {
        let mut at = vec![0.0];
        parts.iter().flatten().for_each(|d| at.push(at.last().unwrap() + d));
        at
    };
    let xs = lines(vec![
        cells(0.0, DOOR, h, None, false, false),
        cells(DOOR, FRONT, h, thin, false, true),
        cells(FRONT, BACK, h, thin, true, false),
        cells(BACK, 3.22, h, None, false, false),
    ]);
    let ys = lines(vec![cells(0.0, HEIGHT, h, thin, true, false), cells(HEIGHT, 0.55, h, None, false, false), cells(0.55, 1.0, h, None, false, false)]);
    let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
    let (mut number, mut points, mut cells) = (BTreeMap::new(), vec![], vec![]);
    for (j, y) in ys.windows(2).enumerate() {
        for (i, x) in xs.windows(2).enumerate() {
            if x[0] > FRONT - 1e-9 && x[1] < BACK + 1e-9 && y[1] < HEIGHT + 1e-9 {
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
    let sides =
        [PatchSpec::new("walls", PatchKind::Wall), PatchSpec::new("front", PatchKind::Wall), PatchSpec::new("top", PatchKind::Patch), PatchSpec::new("flat", PatchKind::Empty)];
    build(points, &cells, &sides, |_, p| {
        let all = |i: usize, at: f64| p.iter().all(|x| near(x[i], at));
        [all(0, FRONT), all(1, 1.0), all(2, 0.0) || all(2, 0.1)].iter().position(|on| *on).map_or(0, |k| k + 1)
    })
    .unwrap()
}

/// The water behind its door, which is gone at the start.
pub fn behind_the_door(h: f64, thin: Option<f64>) -> TwoPhase {
    filled(mesh(h, thin))
}

/// The same with three layers of cells on all walls, the first of them so thick, that fan out round the edges of the box as the mesher makes them.
pub fn with_layers(h: f64, first: f64) -> TwoPhase {
    filled(add_layers(&mesh(h, None), &LayerSpec::new(vec!["walls".into(), "front".into()], 3, first, 1.4)).unwrap().0)
}

fn filled(mesh: PolyMesh) -> TwoPhase {
    let still = FreeSurfaceBc::Wall([0.0; 3]);
    let sides = [("walls", still.clone()), ("front", still), ("top", FreeSurfaceBc::Atmosphere(0.0)), ("flat", FreeSurfaceBc::Empty)];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &sides, Settings::default()).unwrap();
    s.set_water(|x| x[0] < DOOR && x[1] < 0.55);
    s
}

/// The pressure in cell `c`, Pa.
fn pressure(s: &TwoPhase, c: usize) -> f64 {
    let p = s.settings.phases;
    s.p_rgh.cells[c] - 9.81 * s.m.mesh.cell_centres()[c][1] * (p.rho_air + s.alpha.cells[c] * (p.rho_water - p.rho_air))
}

/// The mean pressure on the first quarter of the top of the box, Pa.
pub fn pressure_on_the_top(s: &TwoPhase) -> f64 {
    let (m, fc) = (&s.m.mesh, s.m.mesh.face_centres());
    let on_top = (s.m.n_internal()..m.n_faces()).filter(|&f| (fc[f][1] - HEIGHT).abs() < 1e-9 && (FRONT..0.75 * FRONT + 0.25 * BACK).contains(&fc[f][0]));
    let (sum, n) = on_top.fold((0.0, 0), |(sum, n), f| (sum + pressure(s, m.owner()[f]), n + 1));
    sum / n as f64
}

/// The pressure on the front of the box `up` metres above the floor, Pa: straight between the middles of the cells there.
pub fn pressure_on_the_front(s: &TwoPhase, up: f64) -> f64 {
    let (m, cc) = (&s.m.mesh, s.m.mesh.cell_centres());
    let patch = m.patch("front").unwrap();
    let mut at: Vec<(f64, f64)> = (patch.start..patch.start + patch.len).map(|f| (cc[m.owner()[f]][1], pressure(s, m.owner()[f]))).collect();
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    let k = at.iter().position(|q| q.0 > up).unwrap_or(at.len() - 1).max(1);
    let ((y0, p0), (y1, p1)) = (at[k - 1], at[k]);
    p0 + (p1 - p0) * ((up - y0) / (y1 - y0)).clamp(0.0, 1.0)
}
