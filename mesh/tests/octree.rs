use fluidcraft_mesh::layers::{add_layers_with, LayerSpec};
use fluidcraft_mesh::octree::{
    band_warnings, generate, generate_with, FreeSurfaceBand, OctreeSpec, RefinementBox,
    RefinementCylinder, RefinementSphere, RefinementTurnedBox, Surface,
};
use fluidcraft_mesh::progress::{Progress, Stage};
use fluidcraft_mesh::quality::check;
use fluidcraft_mesh::snap::snap_with;
use fluidcraft_mesh::{MeshError, PatchKind, V3};
use std::f64::consts::PI;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;

fn sphere(c: V3, r: f64, n: usize) -> Vec<[V3; 3]> {
    let p = |i: usize, j: usize| -> V3 {
        let th = PI * i as f64 / n as f64;
        let ph = 2.0 * PI * j as f64 / (2 * n) as f64;
        [
            c[0] + r * th.sin() * ph.cos(),
            c[1] + r * th.sin() * ph.sin(),
            c[2] + r * th.cos(),
        ]
    };
    let mut t = Vec::new();
    for i in 0..n {
        for j in 0..2 * n {
            let (a, b, cc, d) = (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1));
            if i > 0 {
                t.push([a, b, d]);
            }
            if i + 1 < n {
                t.push([b, cc, d]);
            }
        }
    }
    t
}

/// An extruded circle (no end caps), for 2D.
fn cylinder(c: [f64; 2], r: f64, z0: f64, z1: f64, n: usize) -> Vec<[V3; 3]> {
    let p = |k: usize, z: f64| -> V3 {
        let a = 2.0 * PI * k as f64 / n as f64;
        [c[0] + r * a.cos(), c[1] + r * a.sin(), z]
    };
    (0..n)
        .flat_map(|k| {
            [
                [p(k, z0), p(k + 1, z0), p(k + 1, z1)],
                [p(k, z0), p(k + 1, z1), p(k, z1)],
            ]
        })
        .collect()
}

#[test]
fn uniform_box() {
    let s = OctreeSpec::new([0.0; 3], [2.0, 1.0, 1.0], 0.25);
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert_eq!(q.n_cells, 8 * 4 * 4);
    assert!(q.ok(), "{q}");
    assert!((q.volume - 2.0).abs() < 1e-12);
    assert!(q.max_non_orthogonality < 1e-6);
    let names: Vec<&str> = m.mesh.patches().iter().map(|p| p.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "domain/x-",
            "domain/x+",
            "domain/y-",
            "domain/y+",
            "domain/z-",
            "domain/z+"
        ]
    );
}

#[test]
fn refinement_box_is_closed_and_graded() {
    let mut s = OctreeSpec::new([0.0; 3], [4.0, 2.0, 2.0], 0.5);
    s.boxes.push(RefinementBox {
        min: [1.0, 0.8, 0.8],
        max: [1.3, 1.1, 1.1],
        size: 0.05,
    });
    s.buffer_layers = 2;
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    assert!((q.volume - 16.0).abs() < 1e-9, "{}", q.volume);
    // sizes 0.03125 (the lattice size at or below 0.05) … 0.5
    assert!((m.sizes[0].0[0] - 0.03125).abs() < 1e-12, "{:?}", m.sizes);
    // every box is axis aligned: centre-to-centre lines are not exactly normal at hanging faces,
    // but they stay moderate with 2:1 balance
    assert!(q.max_non_orthogonality < 30.0, "{q}");
    // boundary faces cover the domain sides exactly
    let fa = m.mesh.face_areas();
    for p in m.mesh.patches() {
        let a: f64 = p.faces().map(|f| fluidcraft_mesh::geom::norm(fa[f])).sum();
        let want = if p.name.contains('x') { 4.0 } else { 8.0 };
        assert!((a - want).abs() < 1e-9, "{} {a}", p.name);
    }
}

#[test]
fn sphere_is_cut_out() {
    let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    s.surfaces.push(Surface {
        name: "ball".into(),
        triangles: sphere([0.1, 0.0, 0.05], 0.5, 24),
        size: Some(0.0625),
        remove_inside: true,
    });
    s.buffer_layers = 2;
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let ball = m.mesh.patches().iter().find(|p| p.name == "ball").unwrap();
    assert_eq!(ball.kind, PatchKind::Wall);
    assert!(ball.len > 100);
    let v_ball = 4.0 / 3.0 * PI * 0.125;
    let removed = 64.0 - q.volume;
    assert!(
        (removed - v_ball).abs() / v_ball < 0.15,
        "removed {removed}, ball {v_ball}"
    );
    println!("{q}\n{:?}", m.sizes);
}

#[test]
fn cylinder_2d() {
    let mut s = OctreeSpec::new([-2.0, -2.0, 0.0], [6.0, 2.0, 0.1], 0.5);
    s.two_d = true;
    s.surfaces.push(Surface {
        name: "cylinder".into(),
        triangles: cylinder([0.0, 0.0], 0.5, -0.1, 0.2, 64),
        size: Some(0.05),
        remove_inside: true,
    });
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let fb = m.mesh.patches().iter().find(|p| p.name == "frontAndBack").unwrap();
    assert_eq!(fb.kind, PatchKind::Empty);
    assert_eq!(fb.len, 2 * q.n_cells);
    let area = q.volume / 0.1;
    let want = 32.0 - PI * 0.25;
    assert!((area - want).abs() / want < 0.01, "{area} {want}");
}

#[test]
fn free_surface_band_is_regular_and_grows_outwards() {
    let mut s = OctreeSpec::new([0.0, 0.0, -8.0], [16.0, 8.0, 8.0], 2.0);
    s.band = Some(FreeSurfaceBand {
        z: 0.3,
        half_thickness: 0.5,
        dz: 0.125,
        dx: 0.5,
        horizontal: None,
        wave_height: 0.0,
    });
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let cc = m.mesh.cell_centres();
    let vol = m.mesh.cell_volumes();
    let mut in_band = 0;
    let mut zs: Vec<(f64, f64)> = Vec::new();
    for c in 0..q.n_cells {
        let z = cc[c][2];
        if (z - 0.3).abs() < 0.5 {
            in_band += 1;
            assert!(
                (vol[c] - 0.5 * 0.5 * 0.125).abs() < 1e-12,
                "cell at z={z} has volume {}",
                vol[c]
            );
        }
        if cc[c][0] < 0.5 && cc[c][1] < 0.5 {
            zs.push((z, vol[c]));
        }
    }
    assert!(in_band > 0);
    // above the band the cells only get larger, doubling after at least 3 of a size
    zs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let above: Vec<f64> = zs.iter().filter(|z| z.0 > 0.8).map(|z| z.1).collect();
    assert!(above.windows(2).all(|w| w[1] >= w[0] - 1e-12), "{above:?}");
    assert!(band_warnings(&s).is_empty(), "{:?}", band_warnings(&s));
}

#[test]
fn flat_band_keeps_its_height_outside_its_extent() {
    // Band refined to 0.125 × 0.5 m over the first 2 m only. Outside it a flat band keeps
    // flat cells at the surface all the way out (at most 16:1), while the default band
    // coarsens in every direction.
    let spec = |flat: bool| {
        let mut s = OctreeSpec::new([0.0, 0.0, -8.0], [32.0, 8.0, 8.0], 4.0);
        s.band = Some(FreeSurfaceBand {
            z: 0.3,
            half_thickness: 0.4,
            dz: 0.125,
            dx: 0.5,
            horizontal: Some([0.0, 0.0, 2.0, 8.0]),
            wave_height: 0.0,
        });
        s.band_flat_outside = flat;
        s
    };
    let surface_cell_far = |flat: bool| -> (f64, f64) {
        let m = generate(&spec(flat)).unwrap();
        let q = check(&m.mesh);
        assert!(q.ok(), "{q}");
        let pts = m.mesh.points();
        let b: Vec<([f64; 3], [f64; 3])> = (0..q.n_cells)
            .map(|c| {
                let ids = m.mesh.cell_points(c);
                let lo = [0, 1, 2].map(|a| ids.iter().map(|&i| pts[i][a]).fold(f64::INFINITY, f64::min));
                let hi = [0, 1, 2].map(|a| ids.iter().map(|&i| pts[i][a]).fold(f64::NEG_INFINITY, f64::max));
                (lo, hi)
            })
            .collect();
        let c = (0..q.n_cells)
            .find(|&c| b[c].0[0] >= 27.9 && b[c].0[2] <= 0.3 && b[c].1[2] > 0.3 && b[c].0[1] < 0.1)
            .expect("a cell at the surface far out");
        (b[c].1[0] - b[c].0[0], b[c].1[2] - b[c].0[2])
    };
    // far out the cells keep 0.125 m in z and widen to 16 × that, 2 m
    let (dx, dz) = surface_cell_far(true);
    assert!(
        (dx - 2.0).abs() < 1e-9 && (dz - 0.125).abs() < 1e-9,
        "flat band: far cell {dx} × {dz} m"
    );
    let (dx_default, dz_default) = surface_cell_far(false);
    assert!(dz_default > dz, "default band: far cell {dx_default} × {dz_default} m");
}

#[test]
fn band_warnings_name_the_fix() {
    let mut s = OctreeSpec::new([0.0, 0.0, -8.0], [16.0, 8.0, 8.0], 4.0);
    s.band = Some(FreeSurfaceBand {
        z: 0.0,
        half_thickness: 0.2,
        dz: 0.125,
        dx: 4.0,
        horizontal: None,
        wave_height: 1.0,
    });
    let w = band_warnings(&s);
    assert!(w.iter().any(|w| w.contains("cells thick")), "{w:?}");
    assert!(w.iter().any(|w| w.contains("waves")), "{w:?}");
    assert!(w.iter().any(|w| w.contains("wider than high")), "{w:?}");
}

#[test]
fn water_entry_default() {
    let hull = Surface {
        name: "lifeboat".into(),
        triangles: sphere([0.0, 0.0, 2.0], 1.0, 12),
        size: None,
        remove_inside: true,
    };
    let s = OctreeSpec::water_entry(hull, 0.0, 0.0);
    let across = s.max[0] - s.min[0];
    assert!(across >= 20.0 - 1e-9, "{across}");
    let b = s.band.as_ref().unwrap();
    assert!(b.dz > 0.0 && 2.0 * b.half_thickness / b.dz >= 8.0);
    assert!(band_warnings(&s).is_empty(), "{:?}", band_warnings(&s));
}

#[test]
fn sphere_region_is_isotropic_inside_the_band() {
    let mut s = OctreeSpec::new([0.0, 0.0, -8.0], [16.0, 8.0, 8.0], 2.0);
    s.band = Some(FreeSurfaceBand {
        z: 0.0,
        half_thickness: 0.5,
        dz: 0.125,
        dx: 0.5,
        horizontal: None,
        wave_height: 0.0,
    });
    s.spheres.push(RefinementSphere {
        centre: [8.0, 4.0, 0.0],
        radius: 1.0,
        size: 0.125,
    });
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let cc = m.mesh.cell_centres();
    let vol = m.mesh.cell_volumes();
    let cube = 0.125f64.powi(3);
    for c in 0..q.n_cells {
        let d = ((cc[c][0] - 8.0).powi(2) + (cc[c][1] - 4.0).powi(2) + cc[c][2].powi(2)).sqrt();
        if d < 0.9 {
            assert!(
                (vol[c] - cube).abs() < 1e-12,
                "cell at {:?} has volume {}",
                cc[c],
                vol[c]
            );
        }
    }
}

#[test]
fn turned_box_region_is_refined_along_its_own_sides() {
    // a hedge 3 m long and 0.4 m deep and high, 30 degrees across the grid: its bounding box is far larger than it
    let turn = 30f64;
    let hedge = RefinementTurnedBox { centre: [0.1, 0.0, 0.0], extent: [3.0, 0.4, 0.4], turn, size: 0.0625 };
    let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    s.turned_boxes.push(hedge.clone());
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
    let fine = hedge.size.powi(3);
    let (sin, cos) = turn.to_radians().sin_cos();
    let (mut inside, mut coarse) = (0, 0);
    for c in 0..q.n_cells {
        let d = [cc[c][0] - hedge.centre[0], cc[c][1], cc[c][2]];
        // along its length, its depth and its height: how far outside each side
        let own = [cos * d[0] + sin * d[1], cos * d[1] - sin * d[0], d[2]];
        let out: V3 = std::array::from_fn(|k| own[k].abs() - 0.5 * hedge.extent[k]);
        if out.iter().all(|x| *x < 0.0) {
            assert!((vol[c] - fine).abs() < 1e-12, "cell at {:?} has volume {}", cc[c], vol[c]);
            inside += 1;
        }
        // beside it, within the box round it along the axes, the cells stay larger
        if out[1] > 0.6 && d[0].abs() < 1.4 && d[1].abs() < 0.9 && out[2] < 0.0 {
            assert!(vol[c] >= 8.0 * fine * (1.0 - 1e-9), "cell at {:?}, {} m beside the hedge, has volume {}", cc[c], out[1], vol[c]);
            coarse += 1;
        }
    }
    let of_its_own = (hedge.extent.iter().product::<f64>() / fine) as usize;
    assert!(inside > 9 * of_its_own / 10 && inside < 11 * of_its_own / 10, "{inside} cells in a box of {of_its_own}");
    assert!(coarse > 30, "{coarse}");
    // a turn of nothing is the plain box
    let count = |turned: bool| {
        let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
        match turned {
            true => s.turned_boxes.push(RefinementTurnedBox { turn: 0.0, ..hedge.clone() }),
            false => s.boxes.push(RefinementBox { min: [-1.4, -0.2, -0.2], max: [1.6, 0.2, 0.2], size: hedge.size }),
        }
        generate(&s).unwrap().mesh.cell_volumes().len()
    };
    assert_eq!(count(true), count(false));
}

#[test]
fn cylinder_region_is_refined_as_a_cylinder() {
    let tube = RefinementCylinder {
        centre: [0.0; 3],
        axis: [2.0, 2.0, 0.0],
        radius: 0.2,
        length: 3.0,
        size: 0.0625,
    };
    // the distance to it: none inside, from the side, past an end, and past the rim
    let a = std::f64::consts::FRAC_1_SQRT_2;
    assert_eq!(tube.distance([0.5 * a, 0.5 * a, 0.1]), 0.0);
    assert!((tube.distance([0.0, 0.0, 0.5]) - 0.3).abs() < 1e-12);
    assert!((tube.distance([2.0 * a, 2.0 * a, 0.0]) - 0.5).abs() < 1e-12);
    assert!((tube.distance([2.0 * a, 2.0 * a, 0.6]) - 0.5f64.hypot(0.4)).abs() < 1e-12);
    // a thin tube along the diagonal of the XY plane: its bounding box is far larger than it
    let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    s.cylinders.push(tube.clone());
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let cc = m.mesh.cell_centres();
    let vol = m.mesh.cell_volumes();
    let fine = 0.0625f64.powi(3);
    let (lo, hi) = tube.bounds();
    let in_box = |p: V3| (0..3).all(|k| p[k] > lo[k] && p[k] < hi[k]);
    let (mut inside, mut coarse) = (0, 0);
    for c in 0..q.n_cells {
        let d = tube.distance(cc[c]);
        // the cells well inside the tube have the size asked for
        let along = (cc[c][0] + cc[c][1]) * a;
        let radial = ((cc[c][0] - cc[c][1]) * a).hypot(cc[c][2]);
        if radial < 0.12 && along.abs() < 1.4 {
            assert!((vol[c] - fine).abs() < 1e-12, "cell at {:?} has volume {}", cc[c], vol[c]);
            inside += 1;
        }
        // its bounding box's corners, far from the tube, keep larger cells
        if in_box(cc[c]) && d > 0.8 {
            assert!(vol[c] >= 8.0 * fine * (1.0 - 1e-9), "cell at {:?}, {d} m from the tube, has volume {}", cc[c], vol[c]);
            coarse += 1;
        }
    }
    assert!(inside > 100 && coarse > 10, "{inside} {coarse}");
}

/// A sphere split into a top and a bottom half, each its own patch: neither half is closed,
/// so they remove the inside only together.
#[test]
fn joined_surfaces_close_one_solid() {
    let tris = sphere([0.1, 0.0, 0.05], 0.5, 24);
    let (top, bottom): (Vec<_>, Vec<_>) = tris
        .into_iter()
        .partition(|t| t.iter().map(|p| p[2]).sum::<f64>() / 3.0 > 0.05);
    let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    for (name, t) in [("ball/top", top), ("ball/bottom", bottom)] {
        s.surfaces.push(Surface {
            name: name.into(),
            triangles: t,
            size: Some(0.0625),
            remove_inside: true,
        });
    }
    s.joined = vec![vec![0, 1]];
    s.buffer_layers = 2;
    let m = generate(&s).unwrap();
    let q = check(&m.mesh);
    assert!(q.ok(), "{q}");
    let v_ball = 4.0 / 3.0 * PI * 0.125;
    let removed = 64.0 - q.volume;
    assert!(
        (removed - v_ball).abs() / v_ball < 0.15,
        "removed {removed}, ball {v_ball}"
    );
    let cc = m.mesh.face_centres();
    for name in ["ball/top", "ball/bottom"] {
        let p = m.mesh.patches().iter().find(|p| p.name == name).unwrap();
        assert!(p.len > 50, "{name}: {}", p.len);
        // each face went to the half it lies on
        let wrong = p.faces().filter(|&f| (cc[f][2] > 0.05) != (name == "ball/top")).count();
        assert!(
            wrong * 10 < p.len,
            "{name}: {wrong} of {} faces on the other half",
            p.len
        );
    }
}

/// A ball in a box, cut out, with finer cells on it.
fn ball_spec() -> OctreeSpec {
    let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    s.surfaces.push(Surface {
        name: "ball".into(),
        triangles: sphere([0.1, 0.0, 0.05], 0.5, 24),
        size: Some(0.0625),
        remove_inside: true,
    });
    s.buffer_layers = 2;
    s
}

#[test]
fn meshing_reports_its_stages_and_stops_when_cancelled() {
    let s = ball_spec();
    let tris = s.surfaces[0].triangles.clone();
    let seen = Mutex::new(vec![]);
    let report = |st: Stage, f: f64| seen.lock().unwrap().push((st, f));
    let cancel = AtomicBool::new(false);
    let p = Progress::new(&report, &cancel).expecting(20_000);
    let mut m = generate_with(&s, &p).unwrap();
    snap_with(&mut m.mesh, &[("ball", tris.as_slice())], 3, &p).unwrap();
    let spec = LayerSpec { patches: vec!["ball".into()], layers: 2, first: 0.005, ratio: 1.2, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 89.0 };
    add_layers_with(&m.mesh, &spec, &p).unwrap();
    // each stage in turn, its fraction going up from 0
    let seen = seen.lock().unwrap().clone();
    let stages: Vec<Stage> = seen.iter().map(|s| s.0).fold(vec![], |mut v, s| {
        if v.last() != Some(&s) {
            v.push(s);
        }
        v
    });
    assert_eq!(stages, [Stage::Refine, Stage::Snap, Stage::Layers], "{seen:?}");
    for w in seen.windows(2).filter(|w| w[0].0 == w[1].0) {
        assert!(w[1].1 >= w[0].1, "{seen:?}");
    }
    assert!(seen.iter().filter(|s| s.0 == Stage::Refine).all(|s| (0.0..=1.0).contains(&s.1)));
    assert_eq!(seen.iter().rfind(|s| s.0 == Stage::Snap).map(|s| s.1), Some(1.0));

    // asked to stop before it starts, or half-way through refining: no mesh
    cancel.store(true, Ordering::Relaxed);
    assert!(matches!(generate_with(&s, &p), Err(MeshError::Cancelled)));
    let stop = AtomicBool::new(false);
    let halfway = |st: Stage, f: f64| {
        if st == Stage::Refine && f >= 0.6 {
            stop.store(true, Ordering::Relaxed);
        }
    };
    assert!(matches!(generate_with(&s, &Progress::new(&halfway, &stop)), Err(MeshError::Cancelled)));
    // snapping stopped puts the mesh back as it was; prism layers stop too
    let before = m.mesh.points().to_vec();
    let quiet = |_: Stage, _: f64| {};
    let mut moved = generate(&s).unwrap();
    let start = moved.mesh.points().to_vec();
    assert!(matches!(snap_with(&mut moved.mesh, &[("ball", tris.as_slice())], 3, &Progress::new(&quiet, &cancel)), Err(MeshError::Cancelled)));
    assert_eq!(moved.mesh.points(), start.as_slice());
    assert!(matches!(add_layers_with(&m.mesh, &spec, &Progress::new(&quiet, &cancel)), Err(MeshError::Cancelled)));
    assert_eq!(m.mesh.points(), before.as_slice());
    assert_eq!(MeshError::Cancelled.to_string(), "meshing was cancelled");
}

#[test]
fn the_cell_limit_says_what_to_do() {
    let mut s = ball_spec();
    s.max_cells = 1000;
    let e = generate(&s).err().map(|e| e.to_string()).unwrap_or_default();
    assert!(e.contains("more than 1000 cells, the mesher's limit") && e.contains("larger base size"), "{e}");
    assert_eq!(fluidcraft_mesh::octree::MAX_CELLS, OctreeSpec::new([0.0; 3], [1.0; 3], 0.5).max_cells);
    // a mesher that makes several cells to a cube says its limit in cells of the mesh it makes
    s.cells_per_cube = 12.5;
    let e = generate(&s).err().map(|e| e.to_string()).unwrap_or_default();
    assert!(e.contains("more than 12500 cells, the mesher's limit"), "{e}");
    s.cells_per_cube = 2300.0;
    let e = generate(&s).err().map(|e| e.to_string()).unwrap_or_default();
    assert!(e.contains("more than 2.3 million cells, the mesher's limit"), "{e}");
    // a part of a kilometre with cells of a millimetre: told at once, before the cubes are made
    let e = generate(&OctreeSpec::new([0.0; 3], [1000.0; 3], 1e-3)).err().map(|e| e.to_string()).unwrap_or_default();
    assert!(e.contains("more than 20 million cells, the mesher's limit"), "{e}");
}

// Count the exposed coarse owners independently on the legacy mesh. Pure
// refinement zones and the outer domain must not become body walls.
#[test]
fn wall_correction_is_local_and_balanced() {
    use fluidcraft_mesh::octree::generate_wall_resolved;
    let h = 0.03125_f64;
    let mut s = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    s.surfaces.push(Surface {
        name: "ball".into(),
        triangles: sphere([0.0; 3], 0.5, 24),
        size: Some(h),
        remove_inside: true,
    });
    let m = generate(&s).unwrap().mesh;
    let expected: std::collections::HashSet<_> = m.patch("ball").unwrap().faces()
        .map(|f| m.owner()[f])
        .filter(|&c| m.cell_volumes()[c] > h.powi(3) * (1.0 + 1e-9))
        .collect();
    assert!(!expected.is_empty());
    let (out, split) = generate_wall_resolved(&s, &Progress::NONE).unwrap();
    assert_eq!(split, expected.len());
    let q = check(&out.mesh);
    assert!(q.ok() && q.min_volume_change >= 0.125 - 1e-9, "{q}");
    assert!(out.mesh.patch("ball").unwrap().faces().all(|f|
        out.mesh.cell_volumes()[out.mesh.owner()[f]] <= h.powi(3) * (1.0 + 1e-9)));
    s.surfaces[0].remove_inside = false;
    let (all, split) = generate_wall_resolved(&s, &Progress::NONE).unwrap();
    assert_eq!(split, 0);
    s.max_cells = all.mesh.n_cells();
    s.surfaces[0].remove_inside = true;
    assert!(generate(&s).is_ok());
    assert!(generate_wall_resolved(&s, &Progress::NONE).unwrap_err().to_string().contains("limit"));
}

#[test]
fn wall_correction_respects_2d_thickness() {
    let mut s = OctreeSpec::new([-2.0, -2.0, 0.0], [2.0, 2.0, 0.1], 0.5);
    s.two_d = true;
    s.surfaces.push(Surface {
        name: "cylinder".into(),
        triangles: cylinder([0.0, 0.0], 0.5, -0.1, 0.2, 64),
        size: Some(0.03125),
        remove_inside: true,
    });
    let m = fluidcraft_mesh::octree::generate_wall_resolved(&s, &Progress::NONE).unwrap().0.mesh;
    assert_eq!(m.patch("frontAndBack").unwrap().len, 2 * m.n_cells());
    assert!(check(&m).ok());
}

/// The corners of a box round the origin, turned about X and then about Z (degrees), and the way back.
fn turned(about_x: f64, about_z: f64) -> (impl Fn(V3) -> V3, impl Fn(V3) -> V3) {
    let ((s, c), (t, u)) = (about_x.to_radians().sin_cos(), about_z.to_radians().sin_cos());
    let out = move |p: V3| {
        let q = [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]];
        [u * q[0] - t * q[1], t * q[0] + u * q[1], q[2]]
    };
    let back = move |p: V3| {
        let q = [u * p[0] + t * p[1], u * p[1] - t * p[0], p[2]];
        [q[0], c * q[1] + s * q[2], c * q[2] - s * q[1]]
    };
    (out, back)
}

/// A box of `half` lengths round the origin as triangles, each corner put where `at` says.
fn box_at(half: V3, at: impl Fn(V3) -> V3) -> Vec<[V3; 3]> {
    let corner = |i: usize| at([0, 1, 2].map(|a| if i >> a & 1 == 1 { half[a] } else { -half[a] }));
    [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]
        .iter()
        .flat_map(|f| [[f[0], f[1], f[2]], [f[0], f[2], f[3]]])
        .map(|t| t.map(corner))
        .collect()
}

/// A plate thinner than its cells has no holes, however it is turned: the solid is between no two cells that share a
/// face, so nothing flows through it. By the centres of the cells alone half of this one was missing.
#[test]
fn a_plate_thinner_than_its_cells_has_no_holes() {
    let half = [0.6, 0.45, 0.02];
    for (about_x, about_z) in [(0.0, 0.0), (20.0, 0.0), (45.0, 0.0), (30.0, 25.0), (55.0, 40.0)] {
        let (out, back) = turned(about_x, about_z);
        let mut s = OctreeSpec::new([-1.03; 3], [0.97; 3], 0.4);
        s.surfaces.push(Surface { name: "plate".into(), triangles: box_at(half, &out), size: Some(0.1), remove_inside: true });
        let m = fluidcraft_mesh::octree::generate_wall_resolved(&s, &Progress::NONE).unwrap().0.mesh;
        let centres = m.cell_centres();
        // the line from `a` to `b` goes in at one of the plate's two broad sides and out at the other
        let crosses = |a: V3, b: V3| {
            let (p, q) = (back(a), back(b));
            [-half[2], half[2]].iter().all(|z| {
                let t = (z - p[2]) / (q[2] - p[2]);
                (0.0..=1.0).contains(&t) && (0..2).all(|k| (p[k] + t * (q[k] - p[k])).abs() < half[k])
            })
        };
        let through = (0..m.n_internal_faces()).filter(|&f| crosses(centres[m.owner()[f]], centres[m.neighbour()[f]])).count();
        assert_eq!(through, 0, "turned {about_x} and {about_z}: a way through");
        // the walls go all round it: seen from the front there are two of them, as large as the plate within a cell of its rim
        let front = out([0.0, 0.0, 1.0]);
        let faces = m.patch("plate").unwrap().faces();
        let seen: f64 = faces.map(|f| 0.5 * (0..3).map(|k| m.face_areas()[f][k] * front[k]).sum::<f64>().abs()).sum();
        assert!((0.85..1.35).contains(&(seen / (4.0 * half[0] * half[1]))), "turned {about_x} and {about_z}: {seen}");
        assert!(check(&m).ok());
    }
}
