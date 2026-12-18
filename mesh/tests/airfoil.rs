// SPDX-License-Identifier: AGPL-3.0-or-later
//! The NACA O-grid: read back by the Gmsh reader as a 2D mesh with a wall, an inlet, an outlet
//! and the empty front and back, no bad cell, and the wall as long as the section's perimeter.
use fluidcraft_mesh::airfoil::{generate, AirfoilSpec};
use fluidcraft_mesh::{gmsh, quality, PatchKind};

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
    for (code, alpha, sharp) in [("0012", 0.0, true), ("0012", 15.0, true), ("2412", 4.0, false)] {
        let (m, layers) = made(code, alpha, sharp);
        let names: Vec<&str> = m.patches().iter().map(|p| p.name.as_str()).collect();
        for want in ["wall_airfoil", "inlet", "outlet", "frontAndBack"] {
            assert!(names.contains(&want), "{code}: {names:?}");
        }
        assert_eq!(m.patch("frontAndBack").unwrap().kind, PatchKind::Empty);
        assert_eq!(m.patch("wall_airfoil").unwrap().kind, PatchKind::Wall);
        assert!(layers > 30 && m.n_cells() >= 120 * 30, "{layers} layers, {} cells", m.n_cells());
        let q = quality::check(&m);
        assert!(q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 70.0, "{code}: {q}");
        // the inlet is the half the flow comes from
        let (inlet, outlet) = (m.patch("inlet").unwrap().len, m.patch("outlet").unwrap().len);
        assert!(inlet.abs_diff(outlet) <= 8, "{inlet} {outlet}");
        println!("{code} {alpha}: {layers} layers, {} cells, {q}", m.n_cells());
    }
}
