// SPDX-License-Identifier: AGPL-3.0-or-later
mod mesh_validation;
use fluidcraft_fv::auto_mesh::generate;
use fluidcraft_mesh::{optimise::transition::handoff, quality, PolyMesh};
use std::time::Instant;

#[test]
#[ignore = "regenerate the 61,612-cell sphere and check prism preservation"]
fn size_sphere() {
    let (s, dir) = mesh_validation::case(17.1, "k_omega_sst");
    let mut plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    std::fs::remove_file(dir.join("ball.stl")).unwrap();
    let _ = std::fs::remove_dir(dir);
    plan.controls.adaptive_quality = true;
    let out = generate(&plan).unwrap();
    let walls = [String::from("Part/surface")];

    let baseline = &out.mesh;
    let before = out.layers.handoff.unwrap();
    assert_eq!(
        (baseline.n_cells(), before.columns, before.below_target),
        (61612, 2792, 1320)
    );
    let quality = quality::check(baseline);
    let run = || {
        let mut trial = baseline.clone();
        let mut report = out.layers.clone();
        let t = Instant::now();
        let stats = handoff::sizing::refine(&mut trial, &walls, &mut report).unwrap();
        let split = t.elapsed();
        let mid = report.handoff.unwrap();
        println!("split {stats:?} time={split:?} before={before:?} after={mid:?}");
        assert!(stats.accepted > 0 && mid.below_target < before.below_target);
        assert_eq!(trial.n_cells(), baseline.n_cells() + stats.accepted);
        assert_eq!(&trial.points()[..baseline.n_points()], baseline.points());
        assert!((trial.volume() - baseline.volume()).abs() < 1e-10 * baseline.volume());
        let t = Instant::now();
        let moves = handoff::grade(&mut trial, &walls, &mut report, 5).unwrap();
        let elapsed = t.elapsed();
        let after = report.handoff.unwrap();
        let q = quality::check(&trial);
        let a = quality::audit::inspect(&trial);
        println!("grade moves={} time={elapsed:?} after={after:?} cells={} ratio={} angle={} skew={} rel_volume={:e}",moves.moves,trial.n_cells(),q.min_volume_change,q.max_non_orthogonality,q.max_skewness,(trial.volume()-baseline.volume())/baseline.volume());
        assert_eq!(
            (report.layers, report.prism_cells, after.columns),
            (9, 25128, 2792)
        );
        assert!(after.below_target < 500 && after.min_ratio > 0.1159);
        assert!(
            a.valid() && a.jumps.is_empty() && a.severe_boundary == 0 && a.stretched_cells == 0
        );
        assert!(q.min_volume_change + 1e-12 >= quality.min_volume_change);
        assert!(
            q.max_non_orthogonality <= quality.max_non_orthogonality + 1e-9
                && q.max_skewness <= quality.max_skewness + 1e-12
        );
        // Grading changes the plane approximation of warped core faces.
        // Bound its effect on summed FV volumes separately. Exact patch
        // connectivity and coordinates are checked independently below.
        assert!((trial.volume() - baseline.volume()).abs() < 1e-9 * baseline.volume());
        check_frozen(baseline, &trial, &walls[0], report.layers);
        trial
    };
    let a = run();
    let b = run();
    assert_eq!(a.points(), b.points());
    assert!(a.faces().eq(b.faces()));
    assert_eq!(a.owner(), b.owner());
    assert_eq!(a.neighbour(), b.neighbour());
}

fn check_frozen(before: &PolyMesh, after: &PolyMesh, wall: &str, layers: usize) {
    assert_eq!(before.patches().len(), after.patches().len());
    for (p, q) in before.patches().iter().zip(after.patches()) {
        assert_eq!((&p.name, p.len), (&q.name, q.len));
        for (f, g) in p.faces().zip(q.faces()) {
            assert_eq!(before.face(f), after.face(g));
            for &point in before.face(f) {
                assert_eq!(before.points()[point], after.points()[point]);
            }
        }
    }
    for f in before.patch(wall).unwrap().faces() {
        let (mut bottom, mut c) = (f, before.owner()[f]);
        for _ in 0..layers {
            assert_eq!(before.cell_volumes()[c], after.cell_volumes()[c]);
            assert_eq!(before.cell_centres()[c], after.cell_centres()[c]);
            assert_eq!(before.cell_faces(c).len(), after.cell_faces(c).len());
            for &g in before.cell_faces(c) {
                assert!(after
                    .cell_faces(c)
                    .iter()
                    .any(|&u| before.face(g) == after.face(u)));
                for &p in before.face(g) {
                    assert_eq!(before.points()[p], after.points()[p]);
                }
            }
            let top = before
                .cell_faces(c)
                .iter()
                .copied()
                .find(|&g| {
                    before
                        .face(g)
                        .iter()
                        .all(|p| !before.face(bottom).contains(p))
                })
                .unwrap();
            c = if before.owner()[top] == c {
                before.neighbour()[top]
            } else {
                before.owner()[top]
            };
            bottom = top;
        }
    }
}
