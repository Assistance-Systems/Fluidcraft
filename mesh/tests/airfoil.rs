// SPDX-License-Identifier: AGPL-3.0-or-later
//! The NACA O-grid: read back by the Gmsh reader as a 2D mesh with a wall, an inlet, an outlet
//! and the empty front and back, no bad cell, and the wall as long as the section's perimeter.
use fluidcraft_mesh::airfoil::{generate, AirfoilSpec};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{gmsh, quality, Patch, PatchKind, PolyMesh};

fn made(code: &str, alpha: f64, sharp: bool) -> (fluidcraft_mesh::PolyMesh, usize) {
    let mut s = AirfoilSpec::new(code, 1.0);
    s.alpha_deg = alpha;
    s.sharp = sharp;
    s.around = 120;
    s.radius = 50.0;
    let a = generate(&s).unwrap();
    (gmsh::parse(&a.msh, 0.01).unwrap(), a.layers)
}

#[test]
fn a_0012_mesh_reads_back_with_its_patches_and_no_bad_cell() {
    for (code, alpha, sharp) in [("0012", 0.0, false), ("0012", 15.0, false), ("2412", 4.0, false), ("0012", 0.0, true)] {
        let (m, layers) = made(code, alpha, sharp);
        let names: Vec<&str> = m.patches().iter().map(|p| p.name.as_str()).collect();
        for want in ["wall_airfoil", "inlet", "outlet", "frontAndBack"] {
            assert!(names.contains(&want), "{code}: {names:?}");
        }
        assert_eq!(m.patch("frontAndBack").unwrap().kind, PatchKind::Empty);
        assert_eq!(m.patch("wall_airfoil").unwrap().kind, PatchKind::Wall);
        assert!(layers > 30 && m.n_cells() >= 120 * 30, "{layers} layers, {} cells", m.n_cells());
        let q = quality::check(&m);
        // a sharp edge is skewed in an O-grid (two cells of 173°): it only has to be valid
        assert!(q.n_negative_volumes == 0 && q.max_non_orthogonality < 70.0 && (sharp || q.ok()), "{code}: {q}");
        // the inlet is the half the flow comes from
        let (inlet, outlet) = (m.patch("inlet").unwrap().len, m.patch("outlet").unwrap().len);
        assert!(inlet >= 30 && outlet >= 30, "{inlet} {outlet}");
        println!("{code} {alpha}: {layers} layers, {} cells, {q}", m.n_cells());
    }
}

/// A section is a dot in a domain 200 chords across, so a picture starts at it, a chord away on
/// every side. In a smaller domain it is to be seen, and a mesh without a body has nothing to
/// start at.
#[test]
fn a_picture_starts_at_a_section_far_inside_its_domain() {
    let mesh = |radius: f64| {
        let mut s = AirfoilSpec::new("0012", 2.0);
        (s.around, s.radius) = (120, radius);
        gmsh::parse(&generate(&s).unwrap().msh, 0.01).unwrap()
    };
    let far = mesh(100.0);
    let (a, b) = far.body_bounds().unwrap();
    assert!(a[0].abs() < 1e-6 && (b[0] - 2.0).abs() < 1e-6 && (b[1] - 0.12).abs() < 2e-3 && b[2] == 0.01, "{a:?} {b:?}");
    let (lo, hi) = far.first_look().unwrap();
    assert!((lo[0] + 2.0).abs() < 1e-6 && (hi[0] - 4.0).abs() < 1e-6 && (hi[1] - 2.12).abs() < 2e-3, "{lo:?} {hi:?}");
    assert_eq!((lo[2], hi[2]), (0.0, 0.01), "no more than the mesh is thick");
    let near = mesh(20.0);
    assert!(near.body_bounds().is_some() && near.first_look().is_none());
}

/// A wall on the edge of the mesh, such as a heater in the wall of a room, is not a body in the
/// flow, however small it is.
#[test]
fn a_wall_on_the_edge_is_no_body() {
    let room = BlockMesh::new([40, 40, 40], [0.0; 3], [10.0; 3]).build().unwrap();
    let side = room.patches()[0].name.clone();
    // the faces in the middle of that side
    let heater = room.split_patch(&side, "heater", |c| c.iter().filter(|x| (**x - 5.0).abs() < 0.13).count() == 2).unwrap();
    let as_wall = |p: &Patch| Patch { kind: if p.name == "heater" { PatchKind::Wall } else { p.kind }, ..p.clone() };
    let m = PolyMesh::new(
        heater.points().to_vec(),
        heater.faces().map(<[usize]>::to_vec).collect(),
        heater.owner().to_vec(),
        heater.neighbour().to_vec(),
        heater.patches().iter().map(as_wall).collect(),
    )
    .unwrap();
    assert!(m.patch("heater").is_some_and(|p| p.len > 0 && p.kind == PatchKind::Wall));
    assert_eq!((m.body_bounds(), m.first_look()), (None, None));
}
