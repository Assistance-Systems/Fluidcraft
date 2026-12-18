// SPDX-License-Identifier: AGPL-3.0-or-later
//! A part exported in named pieces (an ASCII STL with several named solids) keeps them as
//! surfaces: the automated mesh makes each its own patch, and each can get its own boundary
//! condition, as an exhaust outlet on a platform does. A surface that no boundary takes is a
//! no-slip wall, as the case check says.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use serde_json::json;
use std::io::Write;
use std::path::{Path, PathBuf};

/// A ball of radius 0.5 m in two named solids, "Top lid" (z > 0) and "Bottom", in `dir`.
fn ball_stl(dir: &Path) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    let tris = fluidcraft::stl::icosphere([0.0; 3], 0.5, 3);
    let (top, bottom): (Vec<_>, Vec<_>) = tris
        .into_iter()
        .partition(|t| t.iter().map(|p| p[2]).sum::<f64>() > 0.0);
    let mut f = std::fs::File::create(&stl).unwrap();
    for (name, tris) in [("Top lid", &top), ("Bottom", &bottom)] {
        writeln!(f, "solid {name}").unwrap();
        for t in tris.iter() {
            writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
            for v in t {
                writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
            }
            writeln!(f, "endloop\nendfacet").unwrap();
        }
        writeln!(f, "endsolid {name}").unwrap();
    }
    stl
}

/// Make the case's automated mesh coarse: 0.5 m cells, six prism layers. (A single layer, 0.3 mm
/// under cells of 30 mm, makes the first outer iterations diverge, and the forces the tests check
/// are then the sign of a blown-up solution.)
fn coarse_mesh(s: &mut Session) {
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let fluidcraft::case::MeshKind::Polyhedral {
            source:
                fluidcraft::case::PolySource::Automated {
                    base_size,
                    prism_layers,
                    ..
                },
        } = &mut m.kind
        {
            *base_size = 0.5;
            *prism_layers = 6;
        }
    }
}

#[test]
fn named_solids_become_surfaces_with_their_own_boundaries() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-part-faces-{}", std::process::id()));
    let stl = ball_stl(&dir);

    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}),
    )
    .unwrap();
    let mut case = s.case.clone();
    case.sync_setup();
    // the pieces are the part's surfaces, and the part's wall covers them all
    assert_eq!(case.setup.parts.get(0).unwrap().surfaces, ["Top_lid", "Bottom"]);
    let wall = case
        .setup
        .regions
        .get(0)
        .unwrap()
        .boundaries
        .by_name("Part surface")
        .unwrap();
    assert_eq!(wall.surfaces, ["Part/Top_lid", "Part/Bottom"]);

    // heat the lid only
    execute(
        &mut s,
        "energy.set",
        json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}),
    )
    .unwrap();
    execute(
        &mut s,
        "boundary.set",
        json!({"region": "Tunnel", "name": "Part surface", "surfaces": ["Part/Bottom"]}),
    )
    .unwrap();
    execute(
        &mut s,
        "boundary.add",
        json!({"region": "Tunnel", "boundary": {"name": "Lid", "surfaces": ["Part/Top_lid"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": 303.15}}}),
    )
    .unwrap();

    coarse_mesh(&mut s);
    let (plan, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    assert_eq!(plan.parts.len(), 2);
    assert!(auto.quality.bad_cells == 0, "{:?}", auto.quality);
    let cc = auto.mesh.face_centres().to_vec();
    for (patch, up) in [("Part/Top_lid", true), ("Part/Bottom", false)] {
        let p = auto.mesh.patch(patch).unwrap_or_else(|| panic!("no patch {patch}"));
        assert!(p.len > 20, "{patch}: {}", p.len);
        // each face went to the piece it lies on
        let wrong = p.faces().filter(|&f| (cc[f][2] > 0.0) != up).count();
        assert!(
            wrong * 10 < p.len,
            "{patch}: {wrong} of {} faces on the other piece",
            p.len
        );
    }
    let mut case = s.case.clone();
    case.sync_setup();
    let mut solver = fluidcraft_fv::solver::FvSolver::new(&case.setup, "Tunnel", auto.mesh).unwrap();
    for _ in 0..5 {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap();
        solver.end_step().unwrap();
    }
    // heat leaves the lid only
    let q = |patch: &str| -> f64 { solver.flow.scalar_wall_flux(0, &[patch]).iter().map(|(_, q)| q).sum() };
    assert!(q("Part/Top_lid") > 0.0, "lid {}", q("Part/Top_lid"));
    assert_eq!(q("Part/Bottom"), 0.0);
}

/// A part's surface that no boundary takes is a no-slip wall, as the case check says (rule
/// `boundary.default_wall`): the finite-volume solver runs, and the surface takes the force it
/// takes with a wall boundary on it. The solver used to stop: "mesh surface Part/Top_lid has no
/// boundary condition".
#[test]
fn a_surface_no_boundary_takes_is_a_no_slip_wall() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-default-wall-{}", std::process::id()));
    let stl = ball_stl(&dir);
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}),
    )
    .unwrap();
    coarse_mesh(&mut s);
    let (_, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    let lid_force = |s: &Session| -> [f64; 3] {
        let mut case = s.case.clone();
        case.sync_setup();
        let mut solver =
            fluidcraft_fv::solver::FvSolver::new(&case.setup, "Tunnel", auto.mesh.clone()).unwrap();
        for _ in 0..5 {
            solver.begin_step(1.0).unwrap();
            solver.outer_iter(&[]).unwrap();
            solver.end_step().unwrap();
        }
        solver.flow.force(&["Part/Top_lid"])
    };
    // the part's wall takes both pieces
    let walled = lid_force(&s);
    assert!(walled[0] > 0.0, "the flow drags the lid downstream: {walled:?}");

    // the wall on the bottom only: the lid is in no boundary, and the check says it is a wall
    execute(
        &mut s,
        "boundary.set",
        json!({"region": "Tunnel", "name": "Part surface", "surfaces": ["Part/Bottom"]}),
    )
    .unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    let default_wall = check["issues"]
        .as_array()
        .unwrap()
        .iter()
        .find(|i| i["rule"] == "boundary.default_wall")
        .unwrap_or_else(|| panic!("no boundary.default_wall note: {check}"));
    assert!(default_wall["message"].as_str().unwrap().contains("Part/Top_lid"), "{default_wall}");
    let bare = lid_force(&s);
    let scale = walled.iter().map(|f| f.abs()).fold(0.0, f64::max);
    for i in 0..3 {
        assert!(
            (bare[i] - walled[i]).abs() <= 1e-9 * scale,
            "the lid in no boundary takes the force of a no-slip wall: {bare:?} vs {walled:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
