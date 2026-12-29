// SPDX-License-Identifier: AGPL-3.0-or-later
//! Prism layers by inflating the surface, cutting the core against it and extruding the stack
//! back to the part (`fluidcraft_mesh::offset_layers`), on the shapes the layers of a cut mesh
//! have to stand on: a ball, two balls that leave a narrow gap, and the faces a caller leaves
//! bare, caps the inflation at, or keeps the points of.

use fluidcraft_mesh::geom::{cross, dot, norm, sub, V3};
use fluidcraft_mesh::implicit::triangulate;
use fluidcraft_mesh::layers::LayerReport;
use fluidcraft_mesh::octree::{OctreeSpec, Surface};
use fluidcraft_mesh::offset_layers::{extrude, inflate, Cap, Extruded, Inflation, Stack};
use fluidcraft_mesh::optimise::TetCentre;
use fluidcraft_mesh::tetmesh::{generate, TetOptions};
use fluidcraft_mesh::{polyhedral, quality, PolyMesh};
use std::collections::HashSet;

fn ball_triangles(c: V3, r: f64, h: f64) -> Vec<[V3; 3]> {
    triangulate(&|p| norm(sub(p, c)) - r, c.map(|v| v - 1.2 * r), c.map(|v| v + 1.2 * r), h)
}

/// The volume a closed surface encloses.
fn enclosed(t: &[[V3; 3]]) -> f64 {
    t.iter().map(|t| dot(t[0], cross(t[1], t[2])) / 6.0).sum::<f64>().abs()
}

fn area(t: &[[V3; 3]]) -> f64 {
    t.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum()
}

struct Made {
    core: PolyMesh,
    mesh: PolyMesh,
    report: LayerReport,
    inflation: Inflation,
}

/// The core cut against the inflated surface in the box `lo`..`hi`: tetrahedra, or their dual.
fn core_of(lo: V3, hi: V3, base: f64, size: f64, inflation: &Inflation, polyhedra: bool) -> PolyMesh {
    let mut s = OctreeSpec::new(lo, hi, base);
    s.surfaces.push(Surface { name: "Part".into(), triangles: inflation.inflated[0].clone(), size: Some(size), remove_inside: true });
    let centres = if polyhedra { TetCentre::Centroid } else { TetCentre::Mesh };
    let tm = generate(&s, &TetOptions { centres, ..Default::default() }).expect("the core is cut");
    if polyhedra {
        polyhedral::dual(&tm.mesh).expect("the dual")
    } else {
        tm.mesh
    }
}

/// The offset layers on `tris` in the box `lo`..`hi`: inflate, cut the core, extrude.
fn offset(lo: V3, hi: V3, base: f64, size: f64, tris: &[[V3; 3]], stack: &Stack, polyhedra: bool) -> Made {
    let inflation = inflate(&[tris.to_vec()], &[vec![0]], &[], &[], stack.total()).expect("the surface inflates");
    let core = core_of(lo, hi, base, size, &inflation, polyhedra);
    let Extruded { mesh, report, bare, .. } = extrude(&core, &inflation, &["Part".to_string()], stack, &Default::default(), &Default::default()).expect("the stack is extruded");
    assert!(bare.is_empty(), "a ball has a stack under every wall face");
    Made { core, mesh, report, inflation }
}

fn wall_area(m: &PolyMesh) -> f64 {
    m.patch("Part").map_or(0.0, |p| p.faces().map(|f| norm(m.face_areas()[f])).sum())
}

/// What a ball must come to: closed cells, no bad one that the core did not have, the fluid's
/// volume and the part's area, a prism stack under every wall face with the planned first layer.
fn check_ball(name: &str, made: &Made, tris: &[[V3; 3]], domain: f64, stack: &Stack) {
    let (qc, q) = (quality::check(&made.core), quality::check(&made.mesh));
    println!(
        "{name}: core {} cells (bad {}), with layers {} cells, bad {}, non-orthogonality {:.1}, skewness {:.2}; {:?}; {:?}",
        made.core.n_cells(),
        qc.n_bad_cells,
        made.mesh.n_cells(),
        q.n_bad_cells,
        q.max_non_orthogonality,
        q.max_skewness,
        made.report,
        made.inflation.report
    );
    assert!(q.ok(), "{name}: {q:?}");
    assert!(q.n_bad_cells <= qc.n_bad_cells, "{name}: the stack adds {} bad cells to the core's {}", q.n_bad_cells, qc.n_bad_cells);
    let fluid = domain - enclosed(tris);
    assert!((made.mesh.volume() - fluid).abs() < 0.02 * enclosed(tris), "{name}: volume {} against {fluid}", made.mesh.volume());
    let walls = made.core.patch("Part").unwrap().len;
    assert_eq!(made.mesh.n_cells(), made.core.n_cells() + stack.layers * walls, "{name}: a stack of {} under each of {walls} wall faces", stack.layers);
    assert_eq!(made.report.prism_cells, stack.layers * walls);
    assert_eq!((made.report.unlayered_faces, made.report.thin_faces), (0, 0), "{name}: {:?}", made.report);
    // the polygons of a polyhedral wall lie a sagitta inside the inflated surface: a few percent short
    assert!(made.report.min_share > 0.9 && made.report.thinned_points == 0, "{name}: the ball takes the whole stack: {:?}", made.report);
    assert!((wall_area(&made.mesh) - area(tris)).abs() < 0.02 * area(tris), "{name}: wall {} against {}", wall_area(&made.mesh), area(tris));
    // the first layer's cell over a wall face is as thick as planned: its volume over the face's area
    let m = &made.mesh;
    let p = m.patch("Part").unwrap();
    let mean: f64 = p.faces().map(|f| m.cell_volumes()[m.owner()[f]] / norm(m.face_areas()[f])).sum::<f64>() / p.len as f64;
    assert!((mean / stack.first - 1.0).abs() < 0.05, "{name}: first layer {mean} against {}", stack.first);
}

#[test]
fn a_ball_gets_whole_stacks_under_tetrahedra() {
    let (lo, hi) = ([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5]);
    let tris = ball_triangles([0.03, -0.02, 0.01], 0.5, 0.04);
    let stack = Stack { layers: 4, first: 0.004, ratio: 1.3 };
    let made = offset(lo, hi, 0.5, 0.08, &tris, &stack, false);
    check_ball("ball, tets", &made, &tris, 27.0, &stack);
}

#[test]
fn a_ball_gets_whole_stacks_under_polyhedra() {
    let (lo, hi) = ([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5]);
    let tris = ball_triangles([0.03, -0.02, 0.01], 0.5, 0.04);
    let stack = Stack { layers: 4, first: 0.004, ratio: 1.3 };
    let made = offset(lo, hi, 0.5, 0.08, &tris, &stack, true);
    check_ball("ball, polyhedra", &made, &tris, 27.0, &stack);
    // the wall faces are the polygons of the dual, so the prisms over them have more than 3 sides
    let walls = made.mesh.patch("Part").unwrap();
    let mean = walls.faces().map(|f| made.mesh.face(f).len()).sum::<usize>() as f64 / walls.len as f64;
    assert!(mean > 4.5, "wall polygons of {mean} sides on average");
}

#[test]
fn a_surface_that_is_not_closed_is_refused() {
    let mut tris = ball_triangles([0.0; 3], 0.5, 0.1);
    tris.pop();
    let e = inflate(&[tris], &[vec![0]], &[], &[], 0.02).expect_err("a hole in the surface");
    assert!(e.to_string().contains("not closed"), "{e}");
}

#[test]
fn the_normals_may_point_in_or_out() {
    // a ball wound inside out inflates outwards all the same
    let tris = ball_triangles([0.0; 3], 0.5, 0.1);
    let flipped: Vec<[V3; 3]> = tris.iter().map(|t| [t[0], t[2], t[1]]).collect();
    let (a, b) = (inflate(std::slice::from_ref(&tris), &[vec![0]], &[], &[], 0.02).unwrap(), inflate(&[flipped], &[vec![0]], &[], &[], 0.02).unwrap());
    assert!((enclosed(&a.inflated[0]) - enclosed(&b.inflated[0])).abs() < 1e-9);
    assert!(enclosed(&a.inflated[0]) > enclosed(&tris), "inflated outwards");
    assert_eq!(a.report.limited, 0);
    assert!((a.report.min_share - 1.0).abs() < 1e-12);
    let r = |t: &[[V3; 3]]| t.iter().flatten().map(|p| norm(*p)).sum::<f64>() / (3 * t.len()) as f64;
    assert!((r(&a.inflated[0]) - 0.52).abs() < 0.002, "the ball of 0.5 inflated by 0.02: radius {}", r(&a.inflated[0]));
}

#[test]
fn a_thin_gap_takes_a_thinner_stack_and_the_sides_facing_away_keep_a_whole_one() {
    // two balls 0.3 apart (surface to surface), a stack of 0.15: where they face each other the
    // depth is 0.4 of the gap, 0.12, and 0.15 on the sides facing away
    let (c1, c2) = ([-0.65, 0.0, 0.0], [0.65, 0.0, 0.0]);
    let (a, b) = (ball_triangles(c1, 0.5, 0.05), ball_triangles(c2, 0.5, 0.05));
    let inf = inflate(&[a.clone(), b.clone()], &[vec![0], vec![1]], &[], &[], 0.15).expect("two balls inflate");
    let depth = |t: &[[V3; 3]], o: &[[V3; 3]], at: V3| -> f64 {
        // the depth at the vertex of `t` nearest to `at`: how far its inflated copy is
        let (i, k) = (0..t.len()).flat_map(|i| (0..3).map(move |k| (i, k))).min_by(|x, y| norm(sub(t[x.0][x.1], at)).total_cmp(&norm(sub(t[y.0][y.1], at)))).unwrap();
        norm(sub(o[i][k], t[i][k]))
    };
    let (facing, away) = (depth(&a, &inf.inflated[0], [-0.15, 0.0, 0.0]), depth(&a, &inf.inflated[0], [-1.15, 0.0, 0.0]));
    println!("the ball's depth: {facing:.3} where it faces its neighbour, {away:.3} where it faces away; {:?}", inf.report);
    assert!((0.1..=0.12 + 1e-3).contains(&facing), "{facing}");
    assert!(away > 0.149, "{away}");
    assert!(inf.report.limited > 0 && inf.report.min_share < 0.85, "{:?}", inf.report);
    // a ball alone in the same place is not limited
    assert_eq!(inflate(&[a], &[vec![0]], &[], &[], 0.15).unwrap().report.limited, 0);
}

#[test]
fn a_cap_thins_the_inflation_round_its_centre_and_leaves_the_rest() {
    let tris = ball_triangles([0.0; 3], 0.5, 0.05);
    let (depth, radius) = (0.1, 0.2);
    let cap = Cap { centre: [0.5, 0.0, 0.0], radius, share: 0.05 };
    let inf = inflate(std::slice::from_ref(&tris), &[vec![0]], &[], &[cap], depth).expect("the ball inflates");
    let (mut least, mut inside, mut far) = (f64::INFINITY, 0, 0);
    for (t, o) in tris.iter().zip(&inf.inflated[0]) {
        for k in 0..3 {
            let (r, d) = (norm(sub(t[k], cap.centre)), norm(sub(o[k], t[k])));
            least = least.min(d);
            if r < radius {
                // the depth rises in a straight line from the cap's share at its centre to the whole stack
                inside += 1;
                assert!(d <= depth * (cap.share + (1.0 - cap.share) * r / radius) + 1e-9, "{d} at {r} from the cap's centre");
            } else if r > radius + 0.05 {
                far += 1;
                assert!((d - depth).abs() < 1e-9, "{d} at {r} from the cap's centre: the cap reaches no further than its radius");
            }
        }
    }
    println!("cap: {inside} corners inside its radius, {far} well outside, least depth {least:.4}; {:?}", inf.report);
    assert!(inside > 20 && far > 100);
    assert!(least < 0.25 * depth, "the cap's centre is at {least}");
    assert!(inf.report.limited > 0 && inf.report.min_share < 0.25, "{:?}", inf.report);
    // and the inflated ball is still a ball: no triangle turned over
    assert!(enclosed(&inf.inflated[0]) > enclosed(&tris));
}

/// A square bar 3 m long along x, `n` rings of triangles to its sides, on `lo` metres of the axis.
fn bar(lo: f64, n: usize) -> Vec<[V3; 3]> {
    let at = |i: usize, k: usize| [lo + 3.0 * i as f64 / n as f64, [-0.1, 0.1, 0.1, -0.1][k % 4], [-0.1, -0.1, 0.1, 0.1][k % 4]];
    let mut t = vec![[at(0, 0), at(0, 3), at(0, 2)], [at(0, 0), at(0, 2), at(0, 1)], [at(n, 0), at(n, 1), at(n, 2)], [at(n, 0), at(n, 2), at(n, 3)]];
    for i in 0..n {
        for k in 0..4 {
            t.push([at(i, k), at(i, k + 1), at(i + 1, k + 1)]);
            t.push([at(i, k), at(i + 1, k + 1), at(i + 1, k)]);
        }
    }
    t
}

#[test]
fn a_fine_surface_is_inflated_the_same_every_time_and_from_either_end() {
    // 1000 edges of 3 mm lie between the two ends, and the inflation needs 1.6 m to grow back from the cap to the
    // whole metre: more edges than sweeps over them reached
    let n = 1000;
    let tris = bar(0.0, n);
    let cap = Cap { centre: [0.0; 3], radius: 1.0, share: 0.05 };
    // `x` metres from the thin end the cap lets it be this deep (the corners are 0.1 √2 m off the axis), and half a
    // length more for each length along the bar from any other place
    let capped = |x: f64| (cap.share + (1.0 - cap.share) * (x * x + 0.02).sqrt()).min(1.0);
    let ring = |i: usize| 3.0 * i as f64 / n as f64;
    let right: Vec<f64> = (0..=n).map(|i| (0..=n).map(|j| capped(ring(j)) + 0.5 * (ring(i) - ring(j)).abs()).fold(1.0, f64::min)).collect();
    for end in [0.0, 3.0] {
        let one = || inflate(std::slice::from_ref(&tris), &[vec![0]], &[], &[Cap { centre: [end, 0.0, 0.0], ..cap }], 1.0).unwrap();
        let (a, b) = (one(), one());
        assert!(a.inflated == b.inflated, "the same surface inflated twice, thin at x = {end}, came out different");
        for (t0, t1) in a.original[0].iter().zip(&a.inflated[0]) {
            for (p0, p1) in t0.iter().zip(t1) {
                let (i, d) = (((p0[0] - end).abs() * n as f64 / 3.0).round() as usize, norm(sub(*p1, *p0)));
                assert!((d - right[i]).abs() < 1e-9, "thin at x = {end}: {d:.4} m deep {:.3} m from there, not {:.4} m", ring(i), right[i]);
            }
        }
    }
}

#[test]
fn faces_asked_to_be_bare_stay_on_the_core_and_the_stacks_round_them_stand() {
    let (lo, hi) = ([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5]);
    let tris = ball_triangles([0.03, -0.02, 0.01], 0.5, 0.04);
    let stack = Stack { layers: 3, first: 0.004, ratio: 1.3 };
    let inflation = inflate(std::slice::from_ref(&tris), &[vec![0]], &[], &[], stack.total()).expect("the surface inflates");
    for polyhedra in [false, true] {
        let core = core_of(lo, hi, 0.5, 0.08, &inflation, polyhedra);
        let walls: Vec<usize> = core.patch("Part").unwrap().faces().collect();
        let skip: HashSet<usize> = walls.iter().copied().step_by(7).collect();
        let e = extrude(&core, &inflation, &["Part".to_string()], &stack, &skip, &Default::default()).expect("the stacks are extruded");
        let name = if polyhedra { "polyhedra" } else { "tets" };
        let (qc, q) = (quality::check(&core), quality::check(&e.mesh));
        println!(
            "{name}: {} wall faces, {} left bare; {} cells (core {}), bad {} (core {}); {:?}",
            walls.len(),
            skip.len(),
            e.mesh.n_cells(),
            core.n_cells(),
            q.n_bad_cells,
            qc.n_bad_cells,
            e.report
        );
        assert_eq!(e.bare.len(), skip.len(), "{name}: only the faces asked for are bare");
        assert!(e.stacked.iter().all(|f| !skip.contains(f)) && e.stacked.len() + skip.len() == walls.len(), "{name}");
        assert_eq!(e.report.prism_cells, stack.layers * e.stacked.len(), "{name}");
        assert_eq!(e.report.unlayered_faces, skip.len(), "{name}: {:?}", e.report);
        assert_eq!(e.mesh.n_cells(), core.n_cells() + stack.layers * e.stacked.len(), "{name}");
        assert!(q.ok(), "{name}: the mesh with bare faces is closed: {q:?}");
        // a bare face is a wall face of the core, so the wall still has its area (to the sagitta)
        let wall = e.mesh.patch("Part").unwrap();
        assert!(wall.len >= e.stacked.len() + skip.len(), "{name}: bare faces and the stacks' own are all wall faces");
        let fluid = 27.0 - enclosed(&tris);
        assert!((e.mesh.volume() - fluid).abs() < 0.06 * enclosed(&tris), "{name}: volume {} against {fluid}", e.mesh.volume());
    }
}

#[test]
fn points_that_are_kept_stay_where_the_cut_put_them() {
    let (lo, hi) = ([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5]);
    let tris = ball_triangles([0.03, -0.02, 0.01], 0.5, 0.04);
    let stack = Stack { layers: 3, first: 0.004, ratio: 1.3 };
    let inflation = inflate(std::slice::from_ref(&tris), &[vec![0]], &[], &[], stack.total()).expect("the surface inflates");
    // the polygons of a polyhedral wall lie a sagitta inside the inflated surface: moved onto it, or kept
    let core = core_of(lo, hi, 0.5, 0.08, &inflation, true);
    let wall_points: HashSet<usize> = core.patch("Part").unwrap().faces().flat_map(|f| core.face(f).to_vec()).collect();
    let key = |p: V3| p.map(f64::to_bits);
    let kept_in = |m: &PolyMesh| -> usize {
        let at: HashSet<[u64; 3]> = m.points().iter().map(|&p| key(p)).collect();
        wall_points.iter().filter(|&&p| at.contains(&key(core.points()[p]))).count()
    };
    let patches = ["Part".to_string()];
    let moved = extrude(&core, &inflation, &patches, &stack, &Default::default(), &Default::default()).expect("the stacks are extruded");
    let kept = extrude(&core, &inflation, &patches, &stack, &Default::default(), &wall_points).expect("the stacks are extruded");
    let (n, here_moved, here_kept) = (wall_points.len(), kept_in(&moved.mesh), kept_in(&kept.mesh));
    let (qc, qm, qk) = (quality::check(&core), quality::check(&moved.mesh), quality::check(&kept.mesh));
    println!(
        "{n} wall points: {here_moved} still where the cut put them when moved onto the surface, {here_kept} when kept; bad cells core {}, moved {}, kept {}; kept {:?}",
        qc.n_bad_cells, qm.n_bad_cells, qk.n_bad_cells, kept.report
    );
    assert!(here_moved * 2 < n, "points of a polyhedral wall move onto the inflated surface: {here_moved} of {n} stay");
    assert_eq!(here_kept, n, "every kept point stays");
    assert!(kept.bare.is_empty() && kept.report.unlayered_faces == 0, "a stack stands under every kept point: {:?}", kept.report);
    assert_eq!(kept.report.prism_cells, stack.layers * core.patch("Part").unwrap().len);
    assert!(qk.ok(), "{qk:?}");
    assert!(qk.n_bad_cells <= qc.n_bad_cells + 2, "kept points: {} bad cells against the core's {}", qk.n_bad_cells, qc.n_bad_cells);
    // the stack under a kept point is as thick as the core's wall leaves it (the wall of polyhedra
    // lies a sagitta inside the surface, so a little thinner than planned), never thicker
    assert!(kept.report.min_share > 0.8 && kept.report.min_share <= 1.0 + 1e-9, "{:?}", kept.report);
}
