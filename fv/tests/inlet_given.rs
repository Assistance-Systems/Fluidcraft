//! An inlet given normal to the boundary lets the flow in along each face's own normal into the
//! domain, whatever its direction says: straight in through a plane inlet, and radially out of a
//! cylinder that blows.

use fluidcraft_case::setup::Setup;
use fluidcraft_fv::solver::FvSolver;
use serde_json::{json, Value};

fn mesh() -> fluidcraft_mesh::PolyMesh {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap()
}

/// The channel with a cylinder, its inflow and the cylinder's surface given as `inflow` and
/// `cylinder`.
fn setup(inflow: Value, cylinder: Value) -> Setup {
    let named = |mut b: Value, name: &str, surface: &str| {
        b["name"] = json!(name);
        b["surfaces"] = json!([surface]);
        b
    };
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": 1.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"x_min": 1.0, "x_max": 1.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0},
                     "boundaries": [
                        named(inflow, "Inflow", "inlet"),
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Channel walls", "surfaces": ["walls"], "type": "wall"},
                        named(cylinder, "cylinder", "cylinder")]}]
    }))
    .unwrap()
}

#[test]
fn an_inlet_normal_to_the_boundary_comes_in_along_each_faces_normal() {
    // both point along +Y, which the flow does not take
    let normal = |speed: f64| json!({"type": "inlet", "speed": speed, "direction": [0.0, 1.0, 0.0], "given": "normal"});
    let s = FvSolver::new(&setup(normal(0.2), normal(0.1)), "Channel", mesh()).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let u = |f: usize| [0, 1, 2].map(|i| s.flow.u[i].boundary[f - ni]);
    let close = |a: [f64; 3], b: [f64; 3]| (0..3).all(|i| (a[i] - b[i]).abs() < 1e-9);
    let patch = |name: &str| m.mesh.patches().iter().find(|p| p.name == name).unwrap().faces();
    // the plane inlet: straight in, along +X
    for f in patch("inlet") {
        assert!(close(u(f), [0.2, 0.0, 0.0]), "face {f}: {:?}", u(f));
    }
    // the cylinder: out of it, away from its axis, at 0.1 m/s
    let faces: Vec<usize> = patch("cylinder").collect();
    let centres = m.mesh.face_centres();
    let axis = [0, 1].map(|i| faces.iter().map(|f| centres[*f][i]).sum::<f64>() / faces.len() as f64);
    let mut turned = 0.0f64;
    for f in faces {
        let v = u(f);
        let out = [centres[f][0] - axis[0], centres[f][1] - axis[1]];
        let r = (out[0] * out[0] + out[1] * out[1]).sqrt();
        let speed = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        assert!((speed - 0.1).abs() < 1e-9 && v[2].abs() < 1e-9, "face {f}: {v:?}");
        // along the radius, outwards (a face's normal leans off it by half the facet's angle)
        let cos = (v[0] * out[0] + v[1] * out[1]) / (speed * r);
        assert!(cos > 0.99, "face {f}: {v:?} against {out:?}");
        turned = turned.max(v[0].abs());
    }
    assert!(turned > 0.09, "the faces' directions go round the cylinder");
}

#[test]
fn an_inlet_given_by_speed_and_direction_takes_its_direction() {
    let along = json!({"type": "inlet", "speed": 0.2, "direction": [2.0, 0.0, 0.0]});
    let wall = json!({"type": "wall"});
    let s = FvSolver::new(&setup(along, wall), "Channel", mesh()).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    for f in m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces() {
        assert_eq!([0, 1, 2].map(|i| s.flow.u[i].boundary[f - ni]), [0.2, 0.0, 0.0]);
    }
}
