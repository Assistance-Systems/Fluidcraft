// SPDX-License-Identifier: AGPL-3.0-or-later
use super::WALL;
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::geom::norm;

/// Area-weighted wall y+ at the current solver step.
pub(super) fn wall_stats(s: &FvSolver) -> [f64; 6] {
    let m = &s.flow.m.mesh;
    let y = s
        .fields()
        .boundary_values(0, "Wall y+")
        .expect("wall field");
    let mut pairs: Vec<_> = m
        .patch(WALL)
        .unwrap()
        .faces()
        .map(|f| {
            let value = y[f - m.n_internal_faces()];
            let area = norm(m.face_areas()[f]);
            assert!(value.is_finite() && value >= 0.0 && area > 0.0 && area.is_finite());
            (value, area)
        })
        .collect();
    pairs.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let area: f64 = pairs.iter().map(|p| p.1).sum();
    let quantile = |p: f64| {
        let mut sum = 0.0;
        pairs
            .iter()
            .find(|v| {
                sum += v.1;
                sum >= p * area
            })
            .unwrap()
            .0
    };
    [
        pairs[0].0,
        quantile(0.05),
        quantile(0.5),
        quantile(0.95),
        pairs.last().unwrap().0,
        pairs.iter().map(|(y, a)| y * a).sum::<f64>() / area,
    ]
}
