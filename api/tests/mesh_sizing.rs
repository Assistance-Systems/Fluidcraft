// SPDX-License-Identifier: AGPL-3.0-or-later
mod mesh_validation;
use fluidcraft_fv::auto_mesh::{balance_core, generate, summary, AutoMesh};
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
        (61612, 2792, 1296)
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
        // a warped core cell that this makes thin gets its volume by another rule, so their sum may move a little
        assert!((trial.volume() - baseline.volume()).abs() < 1e-7 * baseline.volume());
        check_frozen(baseline, &trial, &walls[0], report.layers);
        (trial, report)
    };
    let (a, layers) = run();
    let (b, _) = run();
    assert_eq!(a.points(), b.points());
    assert!(a.faces().eq(b.faces()));
    assert_eq!(a.owner(), b.owner());
    assert_eq!(a.neighbour(), b.neighbour());

    // Both the original adaptive mesh and the remaining gaps in an
    // already split and graded mesh must be fixable without more cells.
    let mut sized = out.clone();
    sized.mesh = a;
    sized.layers = layers;
    sized.quality = summary(&sized.mesh);
    assert!(sized.layers.handoff.unwrap().below_target > 0);
    // (two columns of the split mesh stay within 1 % of the target of 0.2, however many sweeps it gets)
    check_balance(&sized, &walls, 2, 0.198);
    let first = check_balance(&out, &walls, 0, 0.2);
    let mut second = check_balance(&out, &walls, 0, 0.2);
    assert_eq!(first.mesh.points(), second.mesh.points());
    assert_eq!(first.layers.handoff, second.layers.handoff);
    assert_eq!(balance_core(&mut second, &walls, 5).unwrap().moves, 0);
    assert_eq!(first.mesh.points(), second.mesh.points());
}

/// Balance `before` and check that it leaves `left` columns below the target, none of them below `least`.
fn check_balance(before: &AutoMesh, walls: &[String], left: usize, least: f64) -> AutoMesh {
    let mut out = before.clone();
    let t = Instant::now();
    let stats = balance_core(&mut out, walls, 5).unwrap();
    let elapsed = t.elapsed();
    let m = &out.mesh;
    let after = handoff::measure(m, walls, &out.layers).unwrap();
    let old = quality::check(&before.mesh);
    let q = quality::check(m);
    let audit = quality::audit::inspect(m);
    let dv = (m.volume() - old.volume) / old.volume;
    println!("balance {stats:?} time={elapsed:?} after={after:?} cells={} ratio={} angle={} skew={} rel_volume={dv:e}",
        m.n_cells(), q.min_volume_change,q.max_non_orthogonality,q.max_skewness);
    assert!(stats.moves > 0);
    assert_eq!(out.layers.handoff, Some(after));
    assert_eq!(out.quality, summary(m));
    assert_eq!((after.columns, after.below_target), (2792, left));
    assert!(after.min_ratio >= least);
    assert_eq!((out.layers.layers, out.layers.prism_cells), (9, 25128));
    assert_eq!(m.n_cells(), before.mesh.n_cells());
    assert_eq!(m.n_points(), before.mesh.n_points());
    assert!(m.faces().eq(before.mesh.faces()));
    assert_eq!(m.owner(), before.mesh.owner());
    assert_eq!(m.neighbour(), before.mesh.neighbour());
    assert!(audit.valid() && audit.jumps.is_empty());
    assert_eq!((audit.stretched_cells, audit.severe_boundary), (0, 0));
    assert!(q.min_volume_change >= old.min_volume_change);
    assert!(q.max_skewness <= old.max_skewness + 1e-12);
    assert!(q.max_non_orthogonality <= old.max_non_orthogonality + 1e-9);
    // (as above; the boundary is compared point by point below)
    assert!(dv.abs() < 1e-7);
    check_frozen(&before.mesh, m, &walls[0], out.layers.layers);
    out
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
