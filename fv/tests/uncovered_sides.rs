//! A side of the domain that no boundary takes is a no-slip wall, as the case check says (rule
//! `boundary.side_open`): the same as a no-slip wall boundary on it. The solver used to stop
//! ("mesh surface domain/y- has no boundary condition").

use fluidcraft_case::setup::Setup;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A box with flow along +X; `sides` puts a wall boundary (slip or not) on its other sides.
fn setup(sides: Option<bool>) -> Setup {
    let mut boundaries = vec![
        json!({"name": "Inlet", "surfaces": ["domain/x-"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]}),
        json!({"name": "Outlet", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0}),
    ];
    if let Some(slip) = sides {
        boundaries.push(json!({"name": "Sides", "surfaces": ["domain/y-", "domain/y+", "domain/z-", "domain/z+"], "type": "wall", "slip": slip}));
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1.0, "viscosity": 0.01}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Box", "physics": "Flow",
                     "domain": {"x_min": 1.0, "x_max": 1.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

#[test]
fn a_side_no_boundary_takes_is_a_no_slip_wall() {
    let issues = setup(None).issues();
    assert!(issues.iter().any(|i| i.rule == "boundary.side_open" && !i.is_error()), "{issues:?}");
    let mesh = BlockMesh::new([8, 4, 4], [0.0, 0.0, 0.0], [2.0, 1.0, 1.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "domain/y+", PatchKind::Patch)
        .side(4, "domain/z-", PatchKind::Patch)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap();
    let flow = |s: Setup| -> Vec<f64> {
        let mut run = FvSolver::new(&s, "Box", mesh.clone()).unwrap_or_else(|e| panic!("{e:?}"));
        for _ in 0..3 {
            run.flow.iterate();
        }
        run.flow.u[0].cells.clone()
    };
    let bare = flow(setup(None));
    let no_slip = flow(setup(Some(false)));
    let slip = flow(setup(Some(true)));
    let diff = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(diff(&bare, &no_slip) < 1e-12, "{}", diff(&bare, &no_slip));
    // the walls' friction slows the flow next to them; slip walls would not
    assert!(diff(&bare, &slip) > 1e-6, "{}", diff(&bare, &slip));
}
