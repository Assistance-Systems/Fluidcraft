// SPDX-License-Identifier: AGPL-3.0-or-later
//! A second clearance fixture. The panel normal is X, the opening grows
//! along Z, the CAD origin is translated, and the upper part comes first.
use fluidcraft_case::setup::{AutoMeshControls, Domain, DomainUnit, MeshLength};
use fluidcraft_fv::auto_mesh::{clearance, plan_with, Flow, MeshPlan};
use fluidcraft_mesh::{
    block::hex_faces,
    geom::{cross, norm, sub},
    progress::Progress,
    quality::audit,
    V3,
};

fn plate(name: &str, low: [f64; 2], high: [f64; 2]) -> (String, Vec<[V3; 3]>) {
    let mut points = Vec::new();
    for (i, z) in [3.0, 3.8].into_iter().enumerate() {
        for (x, y) in [(low[i], 1.0), (high[i], 1.0), (high[i], 1.4), (low[i], 1.4)] {
            points.push([x, y, z]);
        }
    }
    let mut tris = Vec::new();
    for f in hex_faces(&[0, 1, 2, 3, 4, 5, 6, 7]) {
        let a = points[f[0]];
        let c = points[f[2]];
        tris.push([a, points[f[1]], c]);
        tris.push([a, c, points[f[3]]]);
    }
    (format!("{name}/shell"), tris)
}

fn plan(tip: f64) -> MeshPlan {
    let parts = [
        plate("Upper", [tip, -2.26], [-2.1; 2]),
        plate("Lower", [-2.5; 2], [-2.35; 2]),
    ];
    let domain = Domain {
        unit: DomainUnit::Metres,
        ..Domain::part_lengths([0.25; 6])
    };
    let controls = AutoMeshControls {
        adaptive_quality: true,
        surface_size: Some(MeshLength::Metres(0.05)),
        proximity: Some(3.0),
        first_layer: Some(0.0035),
        prism_ratio: Some(1.2),
        ..Default::default()
    };
    let flow = Flow {
        speed: 17.1,
        nu: 1.5e-5,
        y_plus: 30.0,
        resolve_wall: false,
        inviscid: false,
    };
    plan_with(&parts, &domain, 0.2, 4, &controls, flow).unwrap()
}

#[test]
fn translated_panels_preserve_cad_and_residual_clearance() {
    let p = plan(-2.29);
    let out = clearance::generate(&p, &Progress::NONE).unwrap();
    let m = &out.mesh;
    let mut walls = 0;
    for (name, tris) in &p.parts {
        let patch = m.patch(name).unwrap();
        walls += patch.len;
        let cad: f64 = tris
            .iter()
            .map(|&[a, b, c]| norm(cross(sub(b, a), sub(c, a))) * 0.5)
            .sum();
        let area: f64 = patch.faces().map(|f| norm(m.face_areas()[f])).sum();
        assert!((area - cad).abs() < 1e-10);
    }
    assert_eq!(out.layers.layers, 4);
    assert_eq!(out.layers.prism_cells, 4 * walls);
    assert_eq!(out.layers.thinned_points, 0);
    let caps = out.layers.handoff.unwrap();
    assert_eq!(caps.columns, walls);
    assert!(caps.min_ratio >= 0.2);
    assert!(out.snap.max_gap < 1e-10);
    let audit = audit::inspect(m);
    assert!(audit.valid() && audit.jumps.is_empty());
    assert!(out.quality.max_non_orthogonality < 60.0 && out.quality.max_skewness < 0.5);

    // Integrate the core inside the slot only. Neither an exterior
    // bypass nor a partial prism column should count towards this volume.
    let t: f64 = (0..4).map(|i| 0.0035 * 1.2_f64.powi(i)).sum();
    let slope: f64 = 0.03 / 0.8;
    let dy = t * slope.hypot(1.0);
    let expected = 0.8 * 0.4 * ((0.06 + 0.09) * 0.5 - t - dy);
    let mut actual = 0.0;
    for (c, &[x, y, z]) in m.cell_centres().iter().enumerate() {
        if (1.0..1.4).contains(&y)
            && (3.0..3.8).contains(&z)
            && x > -2.35 + t
            && x < -2.29 + slope * (z - 3.0) - dy
        {
            actual += m.cell_volumes()[c];
        }
    }
    assert!(
        (actual - expected).abs() < 1e-10,
        "core volume {actual} vs {expected}"
    );
}

#[test]
fn panel_retry_refuses_unsupported_or_closed_slots() {
    let check = |p: &MeshPlan| clearance::generate(p, &Progress::NONE).unwrap_err();
    let mut invalid = plan(-2.29);
    invalid.parts[0].1[1] = invalid.parts[0].1[0];
    assert!(check(&invalid).contains("footprints"));
    assert!(check(&plan(-2.33)).contains("no open core"));
    let mut excessive = plan(-2.29);
    excessive.surfaces[0].size = 1e-6;
    assert!(check(&excessive).contains("budget"));
    let mut bare = plan(-2.29);
    bare.surfaces[1].layers = false;
    assert!(check(&bare).contains("layered surfaces"));
}
