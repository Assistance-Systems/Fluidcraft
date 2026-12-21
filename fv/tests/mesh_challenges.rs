// SPDX-License-Identifier: AGPL-3.0-or-later
//! Full trimmed generation on closed synthetic parts. Geometry tests only.
//! Run with cargo test -p fluidcraft-fv --test mesh_challenges -- --include-ignored --nocapture --test-threads=1
use fluidcraft_case::setup::{AutoMeshControls, Domain, DomainUnit, MeshLength};
use fluidcraft_fv::auto_mesh::{generate, plan_with, AutoMesh, Flow, MeshPlan};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::quality::{audit, check};
use fluidcraft_mesh::{PolyMesh, V3};
use std::time::Instant;

type Part = (String, Vec<[V3; 3]>);

// Counter-clockwise XY outline. Each test outline can be triangulated
// from its first corner, including the inside corner of the bracket.
fn extrude(name: &str, outline: &[[f64; 2]]) -> Part {
    let p = |i: usize, z| [outline[i][0], outline[i][1], z];
    let mut tris = Vec::new();
    for i in 0..outline.len() {
        let j = (i + 1) % outline.len();
        let (a, b, c, d) = (p(i, 0.0), p(j, 0.0), p(j, 0.5), p(i, 0.5));
        tris.extend([[a, b, c], [a, c, d]]);
        if i > 0 && j != 0 {
            tris.extend([[p(0, 0.0), b, a], [p(0, 0.5), d, c]]);
        }
    }
    (format!("{name}/surface"), tris)
}

// Reuse the pole and wrap indices before evaluating sine/cosine so
// that the equatorial seam and both ends are closed bit for bit.
fn ball(name: &str, x: f64) -> Part {
    const N: usize = 24;
    let p = |i: usize, j: usize| -> V3 {
        if i == 0 || i == N {
            return [x, 0.0, if i == 0 { 0.25 } else { -0.25 }];
        }
        let da = std::f64::consts::PI / N as f64;
        let (r, z) = (i as f64 * da).sin_cos();
        let (s, c) = ((j % (2 * N)) as f64 * da).sin_cos();
        [x + 0.25 * r * c, 0.25 * r * s, 0.25 * z]
    };
    let mut tris = Vec::new();
    for i in 0..N {
        for j in 0..2 * N {
            let (a, b, c, d) = (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1));
            if i + 1 != N {
                tris.push([a, b, c]);
            }
            if i > 0 {
                tris.push([a, c, d]);
            }
        }
    }
    (format!("{name}/surface"), tris)
}

/// Test the minimum clearance independently of the boundary labels. A
/// positive cell volume does not establish that the slot stayed open. Only
/// cross shared faces in the core, excluding the stacks and side bypasses.
fn check_passage(m: &PolyMesh, blocked: &mut [bool], end: f64) {
    let mut open = Vec::new();
    for (cell, &[x, y, z]) in m.cell_centres().iter().enumerate() {
        let roof = 0.3125 + x * (end - 0.3125);
        if x <= 0.0 || x >= 1.0 || y <= 0.1875 || y >= roof || !(0.125..0.375).contains(&z) {
            blocked[cell] = true;
        } else if !blocked[cell] && x < 0.0625 {
            open.push(cell);
            blocked[cell] = true;
        }
    }
    while let Some(c) = open.pop() {
        if m.cell_centres()[c][0] > 0.9375 {
            return;
        }
        for &f in m.cell_faces(c) {
            if f < m.n_internal_faces() {
                let d = if m.owner()[f] == c {
                    m.neighbour()[f]
                } else {
                    m.owner()[f]
                };
                if !blocked[d] {
                    open.push(d);
                    blocked[d] = true;
                }
            }
        }
    }
    panic!("clearance lost the connected core between both ends of the plates");
}

/// Verify actual coverage independently of the report. The caps of a
/// column have no common point. A cell cannot belong to two columns.
fn trace_columns(m: &PolyMesh, faces: &[usize], n: usize, slot_end: Option<f64>) -> f64 {
    let mut used = vec![false; m.n_cells()];
    let mut first = f64::INFINITY;
    let mut ends = Vec::new();
    for &wall in faces {
        let (mut f, mut cell) = (wall, m.owner()[wall]);
        for k in 0..n {
            assert!(!used[cell], "overlapping columns at cell {cell}");
            used[cell] = true;
            let mut caps = m
                .cell_faces(cell)
                .iter()
                .copied()
                .filter(|&g| m.face(g).iter().all(|p| !m.face(f).contains(p)));
            let cap = caps.next().expect("missing cap");
            assert!(caps.next().is_none() && cap < m.n_internal_faces());
            assert_eq!(m.face(cap).len(), m.face(f).len());
            if k == 0 {
                let delta = sub(m.face_centres()[wall], m.face_centres()[cap]);
                let area = m.face_areas()[wall];
                let height = dot(delta, area) / norm(area);
                assert!(
                    height.is_finite() && height > 0.0,
                    "folded first prism at face {wall}"
                );
                first = first.min(height);
            }
            cell = if m.owner()[cap] == cell {
                m.neighbour()[cap]
            } else {
                m.owner()[cap]
            };
            f = cap;
        }
        ends.push(cell);
    }
    assert!(
        ends.iter().all(|&c| !used[c]),
        "a stack ends inside another stack"
    );
    if let Some(end) = slot_end {
        check_passage(m, &mut used, end);
    }
    first
}

fn measure(name: &str, plan: &MeshPlan, result: &AutoMesh, seconds: f64, slot_end: Option<f64>) {
    let m = &result.mesh;
    let q = check(m);
    let a = audit::inspect(m);
    let r = &result.layers;
    let mut faces = Vec::new();
    for (patch, _) in &plan.parts {
        let wall = m.patch(patch).expect("missing part");
        assert!(wall.len > 0, "{name}: empty wall {patch}");
        faces.extend(wall.faces());
    }
    let adaptive = plan.controls.adaptive_quality;
    let n = plan.prism_layers.value;
    let complete = r.layers == n && r.prism_cells == faces.len() * n && r.unlayered_faces == 0;
    let area: f64 = faces.iter().map(|&f| norm(m.face_areas()[f])).sum();
    println!(
        "challenge={name} adaptive={adaptive} status=generated seconds={seconds:.5} cells={} faces={} wall_faces={} wall_area_m2={area:.7} layers={} prisms={} uncovered={} complete={complete} thinned={} estimated_last_to_core={:.7} min_ratio={:.7} jumps={} invalid_cells={} invalid_internal={} invalid_boundary={} max_angle={:.5} max_boundary={:.5} skew={:.6} aspect={:.3} gap_ratio={:.6} attempts={}",
        m.n_cells(), m.n_faces(), faces.len(), r.layers, r.prism_cells, r.unlayered_faces,
        r.thinned_points, r.min_last_to_cell, q.min_volume_change, a.worst_jumps().count(),
        a.invalid_cells.len(), a.invalid_internal.len(), a.invalid_boundary.len(),
        q.max_non_orthogonality, a.max_boundary_angle, q.max_skewness, q.max_aspect_ratio,
        result.snap.max_gap_ratio, result.adaptation.map_or(1, |s| s.attempts)
    );
    assert!(
        a.valid() && area.is_finite() && area > 0.0,
        "{name}: invalid mesh"
    );
    assert!(q.min_volume_change > 0.0 && q.min_volume > 0.0);
    if complete {
        let height = trace_columns(m, &faces, n, slot_end);
        println!(
            "challenge={name} adaptive={adaptive} min_first_normal_m={height:.8} target_m={:.8}",
            plan.first_layer.value
        );
        let measured = r.handoff.expect("missing final cap spacing");
        assert_eq!(faces.len(), measured.columns);
        assert!(measured.min_ratio.is_finite() && measured.min_ratio > 0.0);
        println!("challenge={name} adaptive={adaptive} measured={measured:?}");

        if adaptive {
            let walls: Vec<_> = plan.parts.iter().map(|(patch, _)| patch.clone()).collect();
            let mut trial = result.clone();
            let stats = fluidcraft_fv::auto_mesh::balance_core(&mut trial, &walls, 5).unwrap();
            let after = trial.layers.handoff.unwrap();
            let v = &trial.mesh;
            let check = check(v);
            let audit = audit::inspect(v);
            println!("balance {name} {stats:?} handoff={after:?}");
            assert!(
                after.below_target <= measured.below_target
                    && after.min_ratio >= measured.min_ratio
            );
            assert!(audit.valid() && audit.jumps.is_empty());
            assert!(check.min_volume_change + 1e-12 >= q.min_volume_change);
            assert!(check.max_non_orthogonality <= q.max_non_orthogonality + 1e-9);
            assert!(check.max_skewness <= q.max_skewness + 1e-12);
            assert_eq!(v.n_cells(), m.n_cells());
            assert_eq!(trace_columns(v, &faces, n, slot_end), height);
            if matches!(name, "pair" | "bracket" | "fin" | "taper") {
                assert_eq!(after.below_target, 0);
            } else {
                assert!(after.below_target < measured.below_target);
            }
        }
        if adaptive && matches!(name, "pair" | "bracket" | "taper" | "wedge") {
            assert!(
                height > 0.99 * plan.first_layer.value,
                "lost first spacing at {name}"
            );
        }
    } else {
        assert!(r.handoff.is_none());
        if let Some(end) = slot_end {
            // An incomplete stack only permits a fluid passage check.
            // The full core-only check above requires every column.
            check_passage(m, &mut vec![false; m.n_cells()], end);
        }
        // Legacy generation can explicitly warn and deliver a reduced stack.
        // Adaptive generation must reject an incomplete stack instead.
        assert!(
            !adaptive
                && result
                    .warnings
                    .iter()
                    .any(|w| w.to_lowercase().contains("prism")),
            "{name}: silent loss of coverage or layer count"
        );
    }
    if adaptive && matches!(name, "wedge" | "taper") {
        let cad_area: f64 = plan
            .parts
            .iter()
            .flat_map(|(_, tris)| tris)
            .map(|&[p, q, r]| 0.5 * norm(fluidcraft_mesh::geom::cross(sub(q, p), sub(r, p))))
            .sum();
        assert!((area - cad_area).abs() < 1e-9 * cad_area);
        assert!(complete && result.snap.max_gap < 1e-10);
        if name == "taper" {
            assert_eq!(r.handoff.unwrap().below_target, 0);
            assert_eq!(r.thinned_points, 0);
        }
    }
    if adaptive {
        assert!(result.adaptation.is_some());
        assert!(a.jumps.is_empty() && a.severe_boundary == 0 && a.stretched_cells == 0);
        assert!(q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5);
        assert!(result.snap.max_gap_ratio <= 0.25);
    }
}

// Use the same physical parts, domain, spacing targets and wake in both
// runs. Only generation is timed. A rejection is reported separately from
// a mesh that passes the geometric and numerical checks.
fn compare(name: &str, parts: Vec<Part>, h: f64, slot_end: Option<f64>, require_mesh: bool) {
    let flow = Flow {
        speed: 17.1,
        nu: 1.5e-5,
        y_plus: 30.0,
        resolve_wall: false,
        inviscid: false,
    };
    let domain = Domain {
        unit: DomainUnit::Metres,
        ..Domain::part_lengths([0.75; 6])
    };
    for adaptive in [false, true] {
        let controls = AutoMeshControls {
            adaptive_quality: adaptive,
            surface_size: Some(MeshLength::Metres(h)),
            first_layer: Some(0.07 * h),
            prism_ratio: Some(1.2),
            proximity: slot_end.is_some_and(|end| end < 0.3125).then_some(3.0),
            ..Default::default()
        };
        let plan = plan_with(&parts, &domain, 0.25, 4, &controls, flow).unwrap();
        assert_eq!(plan.prism_layers.value, 4);
        let start = Instant::now();
        let result = generate(&plan);
        let elapsed = start.elapsed().as_secs_f64();
        match result {
            Ok(out) => measure(name, &plan, &out, elapsed, slot_end),
            Err(reason) => {
                println!("challenge={name} adaptive={adaptive} status=rejected seconds={elapsed:.5} reason={reason}");
                assert!(
                    adaptive
                        && !require_mesh
                        && reason.starts_with("Adaptive mesh quality rejected every attempt."),
                    "{name}: unexpected rejection {reason}"
                );
            }
        }
    }
}

#[test]
fn rectangular_fin() {
    let fin = extrude("Fin", &[[0.0, 0.0], [1.0, 0.0], [1.0, 0.25], [0.0, 0.25]]);
    compare("fin", vec![fin], 0.0625, None, true);
}

#[test]
fn sharp_wedge() {
    let wedge = extrude("Wedge", &[[0.0, 0.0], [1.0, 0.0], [0.5, 0.5]]);
    compare("wedge", vec![wedge], 0.0625, None, true);
}

#[test]
fn recessed_bracket() {
    let bracket = extrude(
        "Bracket",
        &[
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 0.375],
            [0.375, 0.375],
            [0.375, 1.0],
            [0.0, 1.0],
        ],
    );
    compare("bracket", vec![bracket], 0.0625, None, true);
}

fn plates(end: f64) -> Vec<Part> {
    vec![
        extrude("A", &[[0.0, 0.0], [1.0, 0.0], [1.0, 0.1875], [0.0, 0.1875]]),
        extrude("B", &[[0.0, 0.3125], [1.0, end], [1.0, 0.5], [0.0, 0.5]]),
    ]
}

#[test]
fn opposing_plates() {
    compare("plates", plates(0.3125), 0.0625, Some(0.3125), true);
}

#[test]
fn tapered_clearance() {
    // Gap narrows from two nominal surface cells to one.
    compare("taper", plates(0.25), 0.0625, Some(0.25), true);
}

#[test]
fn curved_pair() {
    compare(
        "pair",
        vec![ball("A", -0.375), ball("B", 0.375)],
        0.03125,
        None,
        true,
    );
}
