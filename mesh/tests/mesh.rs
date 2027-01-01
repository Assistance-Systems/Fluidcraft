#![allow(clippy::needless_range_loop)]

use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::geom::{norm, V3};
use fluidcraft_mesh::{foam, gmsh, quality, PatchKind, PolyMesh};
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

/// For every cell, Σ_f C_f ⊗ S_f must equal V·I. This is the discrete Gauss theorem for a
/// linear field and is what makes gradients and divergences exact for linear fields.
fn max_gauss_error(m: &PolyMesh) -> f64 {
    let (fc, fa, own) = (m.face_centres(), m.face_areas(), m.owner());
    let mut worst: f64 = 0.0;
    for c in 0..m.n_cells() {
        let v = m.cell_volumes()[c];
        let mut t = [[0.0; 3]; 3];
        for &f in m.cell_faces(c) {
            let s = if own[f] == c { 1.0 } else { -1.0 };
            for i in 0..3 {
                for j in 0..3 {
                    t[i][j] += s * fc[f][i] * fa[f][j];
                }
            }
        }
        for i in 0..3 {
            for j in 0..3 {
                let want = if i == j { v } else { 0.0 };
                worst = worst.max((t[i][j] - want).abs() / v);
            }
        }
    }
    worst
}

fn assert_valid(m: &PolyMesh, volume: f64) {
    let q = quality::check(m);
    assert!(q.ok(), "{q}");
    assert!(
        (m.volume() - volume).abs() < 1e-12 * volume.max(1.0),
        "volume {} vs {volume}",
        m.volume()
    );
    // Every boundary face lies in exactly one patch and every cell has at least 4 faces.
    let nb: usize = m.patches().iter().map(|p| p.len).sum();
    assert_eq!(nb + m.n_internal_faces(), m.n_faces());
    assert!((0..m.n_cells()).all(|c| m.cell_faces(c).len() >= 4));
}

#[test]
fn hex_block() {
    let m = BlockMesh::new([4, 3, 2], [0.0; 3], [1.0, 1.0, 1.0]).build().unwrap();
    assert_eq!(m.n_cells(), 24);
    assert_eq!(m.n_internal_faces(), 3 * 3 * 2 + 4 * 2 * 2 + 4 * 3);
    assert_eq!(m.n_points(), 5 * 4 * 3);
    assert_valid(&m, 1.0);
    let q = quality::check(&m);
    assert!(q.max_non_orthogonality < 1e-9);
    assert!(q.max_skewness < 1e-9);
    assert!(max_gauss_error(&m) < 1e-12);
    for (name, n) in [
        ("xmin", 6),
        ("xmax", 6),
        ("ymin", 8),
        ("ymax", 8),
        ("zmin", 12),
        ("zmax", 12),
    ] {
        assert_eq!(m.patch(name).unwrap().len, n, "{name}");
    }
    // Normals point out of the domain on the boundary.
    let c = m.cell_centres();
    for p in m.patches() {
        for f in p.faces() {
            let d = fluidcraft_mesh::geom::sub(m.face_centres()[f], c[m.owner()[f]]);
            assert!(fluidcraft_mesh::geom::dot(d, m.face_areas()[f]) > 0.0);
        }
    }
    // Internal faces are ordered by owner, then neighbour.
    let pairs: Vec<(usize, usize)> = (0..m.n_internal_faces())
        .map(|f| (m.owner()[f], m.neighbour()[f]))
        .collect();
    assert!(pairs.windows(2).all(|w| w[0] < w[1]));
}

#[test]
fn graded_block_has_the_right_ratio() {
    let m = BlockMesh::new([10, 1, 1], [0.0; 3], [1.0; 3])
        .grading([4.0, 1.0, 1.0])
        .build()
        .unwrap();
    let v = m.cell_volumes();
    let (lo, hi) = (
        v.iter().cloned().fold(f64::MAX, f64::min),
        v.iter().cloned().fold(0.0, f64::max),
    );
    assert!((hi / lo - 4.0).abs() < 1e-9);
    assert_valid(&m, 1.0);
}

#[test]
fn tetrahedra_and_polyhedra_are_valid() {
    for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
        for distortion in [0.0, 0.3] {
            let m = BlockMesh::new([6, 5, 4], [0.0; 3], [2.0, 1.0, 1.0])
                .shape(shape)
                .distort(distortion)
                .build()
                .unwrap();
            assert_valid(&m, 2.0);
            let gauss = max_gauss_error(&m);
            // Planar faces (tets, or any undistorted cell) make the Gauss identity exact. Distorted
            // hexahedra have warped faces; a face then has one centre for a curved surface, which
            // leaves an error that grows with the warp (7 % at this strong distortion, as in other
            // cell-centred codes). The solver's gradient scheme must correct for it.
            if shape == CellShape::Tet || distortion == 0.0 {
                assert!(gauss < 1e-12, "{shape:?} {distortion}: {gauss}");
            } else {
                // Prisms are half as large but keep the warped side faces, so relative to their
                // volume the error is about twice as large.
                let limit = if shape == CellShape::Prism { 0.2 } else { 0.1 };
                assert!(gauss < limit, "{shape:?} {distortion}: {gauss}");
            }
            match shape {
                CellShape::Tet => assert_eq!(m.n_cells(), 6 * 120),
                CellShape::Poly => {
                    let h = m.face_count_histogram();
                    assert!(h.iter().any(|&(n, _)| n == 10), "{h:?}");
                    // Staggered like bricks: an interior joined cell has ten different neighbours.
                    let most = (0..m.n_cells())
                        .map(|c| {
                            let mut nbrs: Vec<usize> = m
                                .cell_faces(c)
                                .iter()
                                .filter(|&&f| f < m.n_internal_faces())
                                .map(|&f| {
                                    if m.owner()[f] == c {
                                        m.neighbour()[f]
                                    } else {
                                        m.owner()[f]
                                    }
                                })
                                .collect();
                            nbrs.sort_unstable();
                            nbrs.dedup();
                            nbrs.len()
                        })
                        .max()
                        .unwrap();
                    assert_eq!(most, 10);
                }
                CellShape::Prism => assert_eq!(m.n_cells(), 2 * 120),
                CellShape::Hex => assert_eq!(m.n_cells(), 120),
            }
            if distortion > 0.0 {
                assert!(quality::check(&m).max_non_orthogonality > 1.0);
            }
        }
    }
}

#[test]
fn two_d_block_has_an_empty_patch() {
    let m = BlockMesh::new_2d(8, 4, [0.0, 0.0], [2.0, 1.0], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .build()
        .unwrap();
    let fb = m.patch("frontAndBack").unwrap();
    assert_eq!(fb.kind, PatchKind::Empty);
    assert_eq!(fb.len, 2 * 32);
    assert_eq!(m.patch("inlet").unwrap().len, 4);
    assert_valid(&m, 0.2);
}

#[test]
fn openfoam_round_trip() {
    let m = BlockMesh::new([5, 4, 3], [0.0; 3], [1.0; 3])
        .shape(CellShape::Poly)
        .distort(0.2)
        .side(2, "floor", PatchKind::Wall)
        .build()
        .unwrap();
    let dir = std::env::temp_dir().join(format!("fluidcraft_foam_{}", std::process::id()));
    foam::write(&dir, &m).unwrap();
    let r = foam::read(&dir).unwrap();
    assert_eq!(r.n_cells(), m.n_cells());
    assert_eq!(r.owner(), m.owner());
    assert_eq!(r.neighbour(), m.neighbour());
    assert_eq!(r.patches(), m.patches());
    assert_eq!(r.patch("floor").unwrap().kind, PatchKind::Wall);
    for (a, b) in r.points().iter().zip(m.points()) {
        assert!(norm(fluidcraft_mesh::geom::sub(*a, *b)) < 1e-14);
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// FluidCraft's own names of a part's surfaces have blanks and slashes, which no name has there: the mesh could not be read back.
/// They are words in the file, and FluidCraft has its own names again when it reads it.
#[test]
fn openfoam_names_are_words() {
    let names = ["Part/Opening 1", "Part_Opening_1", "Part Opening 1", "Innløp", "x-min", "a \"b\" (c); {d}"];
    assert_eq!(foam::words(names), ["Part_Opening_1_2", "Part_Opening_1", "Part_Opening_1_3", "Innløp", "x-min", "a__b___c____d_"]);
    let sides = [
        (0, "Part/Opening 1", PatchKind::Patch),
        (1, "Part Opening 1", PatchKind::Patch),
        (2, "Part surface", PatchKind::Wall),
        (3, "domain/y+", PatchKind::Patch),
        (4, "a \"b\"", PatchKind::Patch),
    ];
    let m = sides.iter().fold(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]), |b, (i, n, k)| b.side(*i, n, *k)).build().unwrap();
    let dir = std::env::temp_dir().join(format!("fluidcraft_foam_names_{}", std::process::id()));
    foam::write(&dir, &m).unwrap();
    let file = dir.join("boundary");
    let text = std::fs::read_to_string(&file).unwrap();
    let read = |text: &str| {
        std::fs::write(&file, text).unwrap();
        foam::read(&dir).unwrap()
    };
    let of = |m: &fluidcraft_mesh::PolyMesh| m.patches().iter().map(|p| (p.kind, p.start, p.len)).collect::<Vec<_>>();
    let called = |m: &fluidcraft_mesh::PolyMesh| m.patches().iter().map(|p| p.name.clone()).collect::<Vec<_>>();
    let r = read(&text);
    assert_eq!(of(&r), of(&m));
    // (a name with a quote in it cannot stand in the file)
    let ours: Vec<String> = called(&m).into_iter().map(|n| n.replace("a \"b\"", "a__b_")).collect();
    assert_eq!(called(&r), ours);
    // a program that leaves out what it does not know leaves the words
    let words = |text: &str| text.lines().filter(|l| !l.contains("fluidcraftName")).map(|l| format!("{l}\n")).collect::<String>();
    let r = read(&words(&text));
    assert_eq!(of(&r), of(&m));
    assert_eq!((r.patch("Part_Opening_1").unwrap().len, r.patch("Part_surface").unwrap().kind), (4, PatchKind::Wall));
    assert!(r.patch("Part_Opening_1_2").is_some() && r.patch("domain_y+").is_some(), "{:?}", called(&r));
    // and a name that somebody gave a patch in the file is the one it has
    let r = read(&text.replace("Part_surface\n", "hull\n"));
    assert!(r.patch("hull").is_some() && r.patch("Part surface").is_none(), "{:?}", called(&r));
    // two of one name, as after a patch was split by hand, stay apart
    let r = read(&text.replace("\"Part Opening 1\"", "\"Part/Opening 1\""));
    assert!(r.patch("Part_Opening_1").is_some() && r.patch("Part_Opening_1_2").is_some(), "{:?}", called(&r));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn openfoam_compact_lists_and_comments() {
    let dir = std::env::temp_dir().join(format!("fluidcraft_foam_compact_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let head = "/* comment */\nFoamFile\n{\n version 2.0; format ascii; class x; object y;\n}\n// one tetrahedron\n";
    std::fs::write(dir.join("points"), format!("{head}4((0 0 0) (1 0 0) (0 1 0) (0 0 1))")).unwrap();
    std::fs::write(
        dir.join("faces"),
        format!("{head}4(3(0 2 1) 3(0 1 3) 3(0 3 2) 3(1 2 3))"),
    )
    .unwrap();
    std::fs::write(dir.join("owner"), format!("{head}4{{0}}")).unwrap();
    std::fs::write(dir.join("neighbour"), format!("{head}0()")).unwrap();
    std::fs::write(
        dir.join("boundary"),
        format!("{head}1\n(\n    walls\n    {{\n        type wall;\n        inGroups List<word> 1(wall);\n        nFaces 4;\n        startFace 0;\n    }}\n)\n"),
    )
    .unwrap();
    let m = foam::read(&dir).unwrap();
    assert_eq!(m.n_cells(), 1);
    assert!((m.volume() - 1.0 / 6.0).abs() < 1e-15);
    assert_eq!(m.patches()[0].kind, PatchKind::Wall);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn gmsh_tetrahedra_v41() {
    let m = gmsh::read(&data("box_tets_v41.msh"), 1.0).unwrap();
    assert_eq!(m.n_cells(), 1140);
    assert_valid(&m, 1.0);
    assert!(max_gauss_error(&m) < 1e-10);
    let names: Vec<&str> = m.patches().iter().map(|p| p.name.as_str()).collect();
    assert_eq!(
        names,
        ["inlet", "outlet", "walls"],
        "no unlabelled faces, so no defaultFaces"
    );
    assert_eq!(m.patch("inlet").unwrap().len, 90);
    assert_eq!(m.patch("walls").unwrap().len, 360);
    assert_eq!(m.patch("walls").unwrap().kind, PatchKind::Wall);
    // The inlet patch lies on x = 0 and its area is 1.
    let p = m.patch("inlet").unwrap();
    let area: f64 = p.faces().map(|f| norm(m.face_areas()[f])).sum();
    assert!((area - 1.0).abs() < 1e-12);
    assert!(p.faces().all(|f| m.face_centres()[f][0].abs() < 1e-12));
}

#[test]
fn gmsh_2d_v22_is_extruded() {
    let m = gmsh::read(&data("channel_2d_v22.msh"), 0.01).unwrap();
    assert_eq!(m.n_cells(), 55 + 176);
    let hist = m.face_count_histogram();
    assert_eq!(
        hist,
        vec![(5, 55), (6, 176)],
        "triangles become prisms, quads hexahedra"
    );
    let area = 2.2 * 0.41 - std::f64::consts::PI * 0.05 * 0.05;
    // The circle is a polygon, so the area is a little larger than the exact one.
    assert!((m.volume() / 0.01 - area).abs() < 2e-3 * area, "{}", m.volume() / 0.01);
    for name in ["inlet", "outlet", "wall", "cylinder", "frontAndBack"] {
        assert!(m.patch(name).is_some(), "{name} missing");
    }
    assert_eq!(m.patch("frontAndBack").unwrap().len, 2 * (55 + 176));
    assert_eq!(m.patch("wall").unwrap().kind, PatchKind::Wall);
    assert!(m.patch("defaultFaces").is_none());
    let q = quality::check(&m);
    assert!(q.ok(), "{q}");
}

#[test]
fn gmsh_hybrid_prisms_and_hexes() {
    let m = gmsh::read(&data("hybrid_v41.msh"), 1.0).unwrap();
    let hist = m.face_count_histogram();
    assert_eq!(hist, vec![(5, 184), (6, 732)]);
    assert_valid(&m, 1.0);
    assert_eq!(m.patch("floor_wall").unwrap().kind, PatchKind::Wall);
    let floor: f64 = m
        .patch("floor_wall")
        .unwrap()
        .faces()
        .map(|f| norm(m.face_areas()[f]))
        .sum();
    assert!((floor - 1.0).abs() < 1e-12);
}

#[test]
fn bad_input_is_reported() {
    assert!(gmsh::parse("hello", 1.0).is_err());
    assert!(
        gmsh::parse("$MeshFormat\n4.1 1 8\n$EndMeshFormat\n", 1.0).is_err(),
        "binary is refused"
    );
    // A face shared by three cells.
    let p: Vec<V3> = vec![
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
        [1.0, 1.0, 1.0],
    ];
    let tet = |a, b, c, d| vec![vec![a, b, c], vec![a, b, d], vec![a, c, d], vec![b, c, d]];
    let cells = vec![tet(0, 1, 2, 3), tet(0, 1, 2, 4), tet(0, 1, 2, 5)];
    let r = fluidcraft_mesh::build(
        p,
        &cells,
        &[fluidcraft_mesh::build::PatchSpec::new("b", PatchKind::Wall)],
        |_, _| 0,
    );
    assert!(r.is_err());
}

#[test]
fn a_thin_cell_over_a_bent_face_is_oriented_outwards() {
    // an L-shaped wall face (two unit squares folded by 90°) with a cell 1e-4 thick over it:
    // its point average lies off to the side of the faces, so a side test against it flips them
    use fluidcraft_mesh::build::{build, PatchSpec};
    let h = 1e-4;
    let base: Vec<V3> = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0], [0.0, 0.0, 1.0]];
    // the top sheet moved inwards along the (bisecting) point normals by h
    let n = |p: V3| -> V3 {
        let mut d = [0.0, 0.0, 0.0];
        if p[2] == 0.0 {
            d[2] += 1.0;
        }
        if p[0] == 0.0 {
            d[0] += 1.0;
        }
        let l = norm(d);
        [d[0] / l, d[1] / l, d[2] / l]
    };
    let mut points = base.clone();
    for &p in &base {
        let d = n(p);
        points.push([p[0] + h * d[0], p[1] + h * d[1], p[2] + h * d[2]]);
    }
    let ring = [0usize, 1, 2, 3, 4, 5];
    let mut faces = vec![ring.to_vec(), ring.iter().map(|&p| p + 6).collect()];
    for i in 0..6 {
        let (a, b) = (ring[i], ring[(i + 1) % 6]);
        faces.push(vec![a, b, b + 6, a + 6]);
    }
    let m = build(points, &[faces], &[PatchSpec::new("all", PatchKind::Wall)], |_, _| 0).unwrap();
    let q = quality::check(&m);
    assert!(q.ok(), "{q:?}");
    // thinner along the fold, where the sheet moves along the bisector
    let v = m.cell_volumes()[0];
    assert!(v > 0.6 * 2.0 * h && v < 2.0 * h, "{v}");
}
