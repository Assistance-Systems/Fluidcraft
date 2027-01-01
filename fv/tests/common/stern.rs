//! A stream that leaves the square stern of a hull with a flat bottom, in two dimensions. The bottom is level with the surface behind it, so the
//! water goes on as it came, and the stern stands in the air. The hull has layers of thin cells that fan out round the edge, as the
//! mesher makes them.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::collections::BTreeMap;

/// The speed of the stream, m/s.
pub const SPEED: f64 = 4.0;

/// The mesh, 0.1 m deep: cells of 40 mm from 0.4 m before the stern to 1.2 m behind it, 0.32 m down and 0.4 m up, with three layers on the hull,
/// the first of them so thick.
fn mesh(first: f64) -> PolyMesh {
    const H: f64 = 0.04;
    let (mut number, mut points, mut cells) = (BTreeMap::new(), vec![], vec![]);
    for j in -8..10 {
        for i in -10..30 {
            if i < 0 && j >= 0 {
                continue;
            }
            let mut at = |i: i32, j: i32, l: i32| {
                *number.entry((i, j, l)).or_insert_with(|| {
                    points.push([H * i as f64, H * j as f64, 0.1 * l as f64]);
                    points.len() - 1
                })
            };
            let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
            cells.push(hex_faces(&corners.map(|(a, b, l)| at(i + a, j + b, l))));
        }
    }
    let sides = [
        PatchSpec::new("bottom", PatchKind::Wall),
        PatchSpec::new("stern", PatchKind::Wall),
        PatchSpec::new("floor", PatchKind::Wall),
        PatchSpec::new("in", PatchKind::Patch),
        PatchSpec::new("out", PatchKind::Patch),
        PatchSpec::new("air", PatchKind::Patch),
        PatchSpec::new("flat", PatchKind::Empty),
    ];
    let mesh = build(points, &cells, &sides, |_, p| {
        let all = |i: usize, at: f64| p.iter().all(|x| (x[i] - at).abs() < 1e-9);
        let sides = [all(1, 0.0), all(0, 0.0), all(1, -8.0 * H), all(0, -10.0 * H), all(0, 30.0 * H), all(1, 10.0 * H)];
        sides.iter().position(|on| *on).unwrap_or(6)
    })
    .unwrap();
    add_layers(&mesh, &LayerSpec::new(vec!["bottom".into(), "stern".into()], 3, first, 1.4)).unwrap().0
}

/// The stream as it should go on, with cells of `first` metres on the hull.
pub fn in_a_stream(first: f64, settings: Settings) -> TwoPhase {
    let sides = [
        ("bottom", FreeSurfaceBc::Slip),
        ("stern", FreeSurfaceBc::Slip),
        ("floor", FreeSurfaceBc::Slip),
        ("in", FreeSurfaceBc::Inlet { velocity: [SPEED, 0.0, 0.0], alpha: 1.0 }),
        ("out", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: 0.0 }),
        ("air", FreeSurfaceBc::Atmosphere(0.0)),
        ("flat", FreeSurfaceBc::Empty),
    ];
    let mut s = TwoPhase::new(FvMesh::new(mesh(first)), &sides, settings).unwrap();
    s.set_water(|x| x[1] < 0.0);
    s.set_velocity(|x| if x[1] < 0.0 { [SPEED, 0.0, 0.0] } else { [0.0; 3] });
    s
}

/// The lowest pressure in the cells on the stern, Pa.
pub fn lowest_on_the_stern(s: &TwoPhase) -> f64 {
    let (m, p) = (&s.m.mesh, s.settings.phases);
    let stern = m.patch("stern").unwrap();
    let cells = (stern.start..stern.start + stern.len).map(|f| m.owner()[f]);
    let pressure = cells.map(|c| s.p_rgh.cells[c] - 9.81 * m.cell_centres()[c][1] * (p.rho_air + s.alpha.cells[c] * (p.rho_water - p.rho_air)));
    pressure.fold(f64::MAX, f64::min)
}
