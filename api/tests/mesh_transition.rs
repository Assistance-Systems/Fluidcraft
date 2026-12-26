// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mesh-only regression using the Studio sphere setup of sphere_fv.rs.
//! Run with scripts/test-mesh-transition.sh. No solver iterations or adapter.
mod mesh_validation;
use fluidcraft_api::{execute, Session};
use fluidcraft_fv::auto_mesh::{generate_observed, MeshPlan, TrimmedStage};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::progress::Progress;
use fluidcraft_mesh::quality::{
    self,
    audit::{inspect, Audit},
};
use fluidcraft_mesh::PolyMesh;
use serde_json::json;
use std::collections::BTreeMap;
use std::io::Write;
use std::time::Instant;

fn sphere_case() -> (Session, std::path::PathBuf) {
    mesh_validation::case(17.1, "k_omega_sst")
}

fn sphere() -> MeshPlan {
    let (s, dir) = sphere_case();
    let plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    std::fs::remove_file(dir.join("ball.stl")).unwrap();
    let _ = std::fs::remove_dir(dir);
    plan
}

// Follow the opposite face from each wall polygon. Layer cells are interleaved
// with core cells. Only use this on the reference's complete, uniform stacks.
fn columns(m: &PolyMesh, count: usize, expected: usize) -> Vec<usize> {
    let mut layer = vec![0; m.n_cells()];
    let wall = m.patch("Part/surface").unwrap();
    assert_eq!(wall.len * count, expected);
    let mut first = [f64::INFINITY, 0.0_f64];
    for mut f in wall.faces() {
        let mut c = m.owner()[f];
        for k in 1..=count {
            assert_eq!(layer[c], 0, "overlapping stacks at cell {c}");
            layer[c] = k;
            let mut opposite = m
                .cell_faces(c)
                .iter()
                .copied()
                .filter(|&g| m.face(g).iter().all(|p| !m.face(f).contains(p)));
            let top = opposite.next().expect("missing prism cap");
            assert!(opposite.next().is_none() && top < m.n_internal_faces());
            if k == 1 {
                let h = dot(
                    sub(m.face_centres()[f], m.face_centres()[top]),
                    m.face_areas()[f],
                ) / norm(m.face_areas()[f]);
                assert!(h.is_finite() && h > 0.0);
                first[0] = first[0].min(h);
                first[1] = first[1].max(h);
            }
            c = if m.owner()[top] == c {
                m.neighbour()[top]
            } else {
                m.owner()[top]
            };
            f = top;
        }
        assert_eq!(layer[c], 0);
    }
    assert_eq!(layer.iter().filter(|&&k| k > 0).count(), expected);
    println!("wall_faces={} first_normal_height_m={first:?}", wall.len);
    layer
}

fn report(name: &str, m: &PolyMesh, seconds: f64) -> Audit {
    let t = Instant::now();
    let q = quality::check(m);
    let a = inspect(m);
    println!("{name} seconds={seconds:.6} audit_s={:.6} cells={} faces={} legacy_bad={} invalid_cells={} reversed_internal={} reversed_boundary={} min_ratio={:.12} jump_cells={} jump_faces={} max_angle={:.8} mean_angle={:.8} boundary_angle={:.8} skew={:.8} aspect={:.6} skew_faces={} stretched={}",
       t.elapsed().as_secs_f64(),q.n_cells,q.n_faces,q.n_bad_cells,a.invalid_cells.len(),a.invalid_internal.len(),a.invalid_boundary.len(),
       q.min_volume_change,a.worst_jumps().count(),a.jumps.len(),q.max_non_orthogonality,q.mean_non_orthogonality,a.max_boundary_angle,q.max_skewness,q.max_aspect_ratio,a.skew_faces,a.stretched_cells);
    a
}

fn classify(label: &str, m: &PolyMesh, layer: &[usize], a: &Audit) {
    let mut groups = BTreeMap::new();
    let mut csv = std::env::var_os("FC_MESH_REPORT").map(|path| {
        let file = std::fs::File::create(std::path::Path::new(&path).join(format!("{label}.csv"))).unwrap();
        let mut out = std::io::BufWriter::new(file);
        writeln!(out,"small,large,face,ratio,small_m3,large_m3,small_layer,large_layer,x,y,z,face_x,face_y,face_z").unwrap();
        out
    });
    for j in a.worst_jumps() {
        let (s, b, f) = (j.small, j.large, j.face);
        let [x, y, z] = m.cell_centres()[s];
        let [u, v, w] = m.face_centres()[f];
        let side = if x < 0.0 { "upstream" } else { "downstream" };
        *groups.entry((layer[s], layer[b], side)).or_insert(0usize) += 1;
        if let Some(out) = &mut csv {
            writeln!(
                out,
                "{s},{b},{f},{},{},{},{},{},{x},{y},{z},{u},{v},{w}",
                j.ratio,
                m.cell_volumes()[s],
                m.cell_volumes()[b],
                layer[s],
                layer[b]
            )
            .unwrap();
        }
    }
    if let Some(out) = &mut csv {
        out.flush().unwrap();
    }
    println!("{label} (small layer, large layer, half), 0=core: {groups:?}");
    if let Some(j) = a.jumps.iter().min_by(|a, b| a.ratio.total_cmp(&b.ratio)) {
        println!(
            "worst={j:?} at {:?} volumes={:?}",
            m.cell_centres()[j.small],
            [m.cell_volumes()[j.small], m.cell_volumes()[j.large]]
        );
    }
}

// The old wall point IDs become the cap of each stack. Match by that
// polygon, since the core's cell and face IDs have been renumbered.
fn trace_pairs(
    stages: &[(TrimmedStage, PolyMesh)],
    out: &PolyMesh,
    layer: &[usize],
    before: &Audit,
) {
    let (tree, snap, merge, m) = (&stages[0].1, &stages[1].1, &stages[2].1, &stages[3].1);
    let key = |mesh: &PolyMesh, f: usize| {
        let mut pts = mesh.face(f).to_vec();
        pts.sort_unstable();
        pts
    };
    let caps: BTreeMap<_, _> = merge
        .patch("Part/surface")
        .unwrap()
        .faces()
        .map(|f| (key(merge, f), f))
        .collect();
    let mut file = std::env::var_os("FC_MESH_REPORT").map(|path| {
        let file = std::fs::File::create(std::path::Path::new(&path).join("pairs.csv")).unwrap();
        let mut csv = std::io::BufWriter::new(file);
        let header = concat!(
            "face,small,large,original_core,octree_m3,snap_m3,merge_m3,cap_m2,",
            "prism_m3,core_m3,new_core_m3,before_ratio,after_ratio"
        );
        writeln!(csv, "{header}").unwrap();
        csv
    });
    let mut sizes = BTreeMap::new();
    let mut upstream = 0;
    assert_eq!(before.jumps.len(), 72);
    for j in &before.jumps {
        let (f, s, b) = (j.face, j.small, j.large);
        assert_eq!((layer[s], layer[b]), (9, 0));
        upstream += usize::from(m.cell_centres()[s][0] < 0.0);
        let wall = caps[&key(m, f)];
        let c = merge.owner()[wall];
        assert_eq!(snap.cell_faces(c).len(), merge.cell_faces(c).len());
        assert_eq!(m.face(f).len(), 4);
        let original = tree.cell_volumes()[c];
        *sizes.entry(original.to_bits()).or_insert(0usize) += 1;
        let v = m.cell_volumes()[s];
        let next = out.cell_volumes()[b];
        if let Some(csv) = &mut file {
            writeln!(
                csv,
                "{f},{s},{b},{c},{original},{},{},{},{v},{},{next},{},{}",
                snap.cell_volumes()[c],
                merge.cell_volumes()[c],
                norm(m.face_areas()[f]),
                m.cell_volumes()[b],
                j.ratio,
                v / next
            )
            .unwrap();
        }
    }
    assert_eq!(upstream, 36);
    if let Some(csv) = &mut file {
        csv.flush().unwrap();
    }
    for (v, count) in sizes {
        println!(
            "affected octree cell volume={} count={count}",
            f64::from_bits(v)
        );
    }
}

#[test]
#[ignore = "two independent generations, see scripts/test-mesh-transition.sh"]
fn sphere_transition() {
    let plan = sphere();
    println!(
        "target_first={} growth={}",
        plan.first_layer.value, plan.prism_ratio.value
    );
    let mut snapshots = Vec::new();
    let mut repeatable = true;
    for run in 0..2 {
        let mut last = Instant::now();
        let mut index = 0;
        let mut seconds = 0.0;
        let out = generate_observed(&plan, &Progress::NONE, |stage, m| {
            let elapsed = last.elapsed().as_secs_f64();
            seconds += elapsed;
            let check = report(&format!("run={run} {stage:?}"), m, elapsed);
            assert!(check.valid(), "invalid geometry at {stage:?}");
            if !matches!(stage, TrimmedStage::Layers { .. }) {
                assert!(check.jumps.is_empty(), "unexpected jump at {stage:?}");
            }
            if run == 0 {
                snapshots.push((stage, m.clone()));
            } else {
                let (old_stage, old) = &snapshots[index];
                assert_eq!(old_stage, &stage);
                assert!(
                    old.owner() == m.owner()
                        && old.neighbour() == m.neighbour()
                        && old.faces().eq(m.faces())
                        && old.patches() == m.patches(),
                    "topology changed at {stage:?}"
                );
                assert_eq!(old.n_points(), m.n_points());
                let changed = old
                    .points()
                    .iter()
                    .zip(m.points())
                    .filter(|(a, b)| a.map(f64::to_bits) != b.map(f64::to_bits))
                    .count();
                println!("repeat {stage:?} changed_points={changed}");
                repeatable &= changed == 0;
            }
            index += 1;
            last = Instant::now();
        })
        .unwrap();
        seconds += last.elapsed().as_secs_f64();
        assert_eq!(index, 4);
        println!("run={run} generation_s={seconds:.6} {:?}", out.layers);
        if run != 0 {
            continue;
        }
        println!("reference wall {:?}", out.snap);
        let m = &out.mesh;
        assert_eq!(
            (m.n_cells(), m.n_faces(), m.n_internal_faces(), m.n_points()),
            (59476, 199188, 194120, 82592)
        );
        assert_eq!(
            (
                out.layers.layers,
                out.layers.prism_cells,
                out.layers.unlayered_faces
            ),
            (9, 23832, 0)
        );
        let layer = columns(m, out.layers.layers, out.layers.prism_cells);
        let before = inspect(m);
        classify("before", m, &layer, &before);
        assert!(before.valid());
        assert_eq!(before.worst_jumps().count(), 72);
        assert!((quality::check(m).min_volume_change - 0.007826714061749958).abs() < 1e-10);
        let frozen: Vec<_> = layer.iter().map(|&k| k != 0).collect();
        let t = Instant::now();
        let (out, stats) = fluidcraft_mesh::optimise::transition::smooth(m, &frozen, 8).unwrap();
        let elapsed = t.elapsed().as_secs_f64();
        println!("transition {stats:?}");
        let after = report("smoothed", &out, elapsed);
        classify("after", &out, &layer, &after);
        assert!(after.valid());
        assert!(
            out.faces().eq(m.faces())
                && out.owner() == m.owner()
                && out.neighbour() == m.neighbour()
                && out.patches() == m.patches()
        );
        for (c, &lock) in frozen.iter().enumerate() {
            if lock {
                assert_eq!(
                    m.cell_volumes()[c].to_bits(),
                    out.cell_volumes()[c].to_bits()
                );
                for p in m.cell_face_points(c) {
                    assert_eq!(
                        m.points()[p].map(f64::to_bits),
                        out.points()[p].map(f64::to_bits)
                    );
                }
            }
        }
        for f in m.n_internal_faces()..m.n_faces() {
            for &p in m.face(f) {
                assert_eq!(m.points()[p], out.points()[p]);
            }
        }
        for j in &after.jumps {
            assert!(before
                .jumps
                .iter()
                .any(|b| b.face == j.face && b.small == j.small && b.ratio <= j.ratio));
        }
        let q = quality::check(&out);
        let change = (q.volume - m.volume()) / m.volume();
        println!("relative volume change={change:.6e}");
        for (name, mesh) in [("before", m), ("after", &out)] {
            let cells = quality::cell_quality(mesh);
            let histogram = [0.01, 0.0125, 0.02, 0.05, 0.1]
                .map(|v| cells.volume_change.iter().filter(|&&r| r <= v).count());
            let angles = [40.0, 45.0, 50.0, 60.0]
                .map(|v| cells.non_orthogonality.iter().filter(|&&a| a > v).count());
            println!("{name} cells at or below [0.01,0.0125,0.02,0.05,0.1]={histogram:?} above [40,45,50,60] deg={angles:?}");
        }
        assert!(q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5);
        assert!(q.max_non_orthogonality <= quality::check(m).max_non_orthogonality + 1e-9);
        assert!(after.jumps.is_empty() && q.min_volume_change > quality::MIN_VOLUME_CHANGE);
        trace_pairs(&snapshots, &out, &layer, &before);
    }
    assert_eq!(
        snapshots[3].0,
        TrimmedStage::Layers {
            from_snapped: false
        }
    );
    assert!(repeatable, "point coordinates changed between generations");
}

// Separate topology-changing experiment. These zones are intentionally
// fixture-only. Many thousands of zones would make the current octree
// source scan unsuitable for large CAD cases.
#[test]
#[ignore = "sphere pre-refinement trial, use --refine"]
fn sphere_refine() {
    use fluidcraft_case::setup::{MeshZone, ZoneShape};
    use fluidcraft_fv::auto_mesh::generate;
    let mut plan = sphere();
    let relax = std::env::var("FC_RELAX").unwrap_or_else(|_| "60".to_owned());
    println!("snap relaxation passes={relax}");
    let t = Instant::now();
    let control = generate(&plan).unwrap();
    let control_time = t.elapsed().as_secs_f64();
    let initial = report("relaxation-only", &control.mesh, control_time);
    println!("control wall {:?} {:?}", control.snap, control.layers);
    assert!(initial.valid());
    // Predict risky cells from the staircase alone, before any layer is grown.
    let t = Instant::now();
    let tree = fluidcraft_mesh::octree::generate(&plan.spec())
        .unwrap()
        .mesh;
    let h = plan.surface_size.value;
    let wall = tree.patch("Part/surface").unwrap();
    let parents: std::collections::BTreeSet<_> = wall
        .faces()
        .map(|f| tree.owner()[f])
        .filter(|&c| tree.cell_volumes()[c] > h.powi(3) * (1.0 + 1e-9))
        .collect();
    println!("coarse wall cells={} surface size={h}", parents.len());
    assert_eq!(parents.len(), 120);
    for c in parents {
        plan.zones.push(MeshZone {
            name: format!("wall-{c}"),
            shape: ZoneShape::Sphere {
                centre: tree.cell_centres()[c],
                radius: h * 0.1,
            },
            size: h,
        });
    }
    drop(tree);
    let detection = t.elapsed().as_secs_f64();
    let result = generate(&plan).unwrap();
    let total = t.elapsed().as_secs_f64();
    let a = report("refined", &result.mesh, total);
    println!(
        "detection_s={detection:.6} refined wall {:?} {:?}",
        result.snap, result.layers
    );
    let q = quality::check(&result.mesh);
    let wall = result.mesh.patch("Part/surface").unwrap();
    assert!(a.valid() && a.jumps.is_empty() && a.stretched_cells == 0);
    assert_eq!(result.layers.unlayered_faces, 0);
    assert_eq!(result.layers.layers, 9);
    assert_eq!(result.layers.prism_cells, wall.len * 9);
    columns(&result.mesh, 9, result.layers.prism_cells);
    assert!(result.snap.max_gap_ratio <= control.snap.max_gap_ratio.max(1e-8));
    assert!(
        q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5 && a.severe_boundary == 0,
        "reject candidate with new face defects: {q:?}"
    );
}

// Run the public setting twice, without inserting helper zones or modifying FC_RELAX.
#[test]
#[ignore = "production adaptive sphere, use --adaptive"]
fn sphere_adaptive() {
    let mut plan = sphere();
    assert!(!plan.controls.adaptive_quality);
    plan.controls.adaptive_quality = true;
    let mut previous: Option<PolyMesh> = None;
    for run in 0..2 {
        let mut last = Instant::now();
        let mut seconds = 0.0;
        let mut stages = Vec::new();
        let mut merged = None;
        let out = generate_observed(&plan, &Progress::NONE, |stage, m| {
            let elapsed = last.elapsed().as_secs_f64();
            seconds += elapsed;
            let a = report(&format!("adaptive={run} {stage:?}"), m, elapsed);
            assert!(a.valid(), "invalid geometry at {stage:?}");
            if stage == TrimmedStage::Merge && run == 0 {
                merged = Some(m.clone());
            }
            stages.push(stage);
            last = Instant::now();
        })
        .unwrap();
        seconds += last.elapsed().as_secs_f64();
        let m = out.mesh;
        let stats = out.adaptation.unwrap();
        println!(
            "adaptive={run} generation_s={seconds:.6} {stats:?} {:?} {:?}",
            out.snap, out.layers
        );
        assert_eq!(stats.split_wall_cells, 120);
        assert_eq!(stats.attempts, 1);
        assert_eq!(
            stages,
            [
                TrimmedStage::Octree,
                TrimmedStage::Snap,
                TrimmedStage::Merge,
                TrimmedStage::Layers {
                    from_snapped: false
                }
            ]
        );
        let a = inspect(&m);
        assert!(a.valid() && a.jumps.is_empty() && a.stretched_cells == 0);
        assert_eq!(a.severe_boundary, 0);
        // (along the wall a thin cell has its centre where its volume has it, up to 0.05 mm beside the middle of the wall's face)
        assert!(a.max_boundary_angle < 10.0);
        assert_eq!((m.n_cells(), out.layers.prism_cells), (61612, 25128));
        assert_eq!((out.layers.layers, out.layers.unlayered_faces), (9, 0));
        // Bound by the measured CAD gap of the 59,476-cell reference.
        assert!(out.snap.max_gap_ratio <= 0.008143937657402527 + 1e-12);
        let q = quality::check(&m);
        assert!(q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5);
        assert!(q.min_volume_change > 0.02);
        let layer = columns(&m, 9, out.layers.prism_cells);
        if let Some(wall) = merged {
            // Compare on identical connectivity with only the first-height
            // protection disabled. This isolates it from changing the octree.
            let (control, _) = fluidcraft_mesh::layers::add_layers(
                &wall,
                &fluidcraft_mesh::layers::LayerSpec {
                    patches: vec!["Part/surface".into()],
                    layers: 9,
                    first: plan.first_layer.value,
                    ratio: plan.prism_ratio.value,
                    max_fraction: 0.5,
                    max_lean_deg: 90.0,
                    max_non_orthogonality: 70.0,
                },
            )
            .unwrap();
            assert!(control.faces().eq(m.faces()));
            println!("same wall, uniform compression");
            columns(&control, 9, out.layers.prism_cells);
            let mut improved = 0;
            for f in m.patch("Part/surface").unwrap().faces() {
                for &p in m.face(f) {
                    assert_eq!(m.points()[p], control.points()[p]);
                }
                let top = *m
                    .cell_faces(m.owner()[f])
                    .iter()
                    .find(|&&g| m.face(g).iter().all(|p| !m.face(f).contains(p)))
                    .unwrap();
                let height = |mesh: &PolyMesh| {
                    dot(
                        sub(mesh.face_centres()[f], mesh.face_centres()[top]),
                        mesh.face_areas()[f],
                    ) / norm(mesh.face_areas()[f])
                };
                let (before, after) = (height(&control), height(&m));
                // The requested height is along the extrusion edge. The
                // wall-normal component on this curved fixture falls just short.
                let relative = after / plan.first_layer.value;
                assert!(
                    (0.998..=1.000001).contains(&relative),
                    "face {f}: {relative}"
                );
                assert!(
                    after >= before - 1e-10,
                    "lost height at wall face {f}: {before} to {after}"
                );
                improved += usize::from(after > before + 1e-10);
            }
            println!("wall faces with increased first height={improved}");
            assert_eq!(improved, 1800);
            for (c, &k) in layer.iter().enumerate() {
                if k == 0 || k == 9 {
                    assert_eq!(
                        m.cell_volumes()[c].to_bits(),
                        control.cell_volumes()[c].to_bits()
                    );
                }
            }
        }
        if let Some(old) = previous {
            assert!(
                old.faces().eq(m.faces())
                    && old.patches() == m.patches()
                    && old.owner() == m.owner()
                    && old.neighbour() == m.neighbour()
            );
            assert!(old
                .points()
                .iter()
                .map(|p| p.map(f64::to_bits))
                .eq(m.points().iter().map(|p| p.map(f64::to_bits))));
        }
        previous = Some(m);
    }
}

// Exercise the same commands as Studio, including the recommender's freshness check.
#[test]
#[ignore = "two full mesh generations, use --adaptive"]
fn sphere_advice() {
    let (mut s, dir) = sphere_case();
    let advice = |s: &mut Session| {
        let a = execute(s, "advice.list", json!({})).unwrap().json;
        a["advice"]
            .as_array()
            .unwrap()
            .iter()
            .find(|v| v["rule"] == "bp.mesh.volume_change")
            .cloned()
    };
    let check = |s: &mut Session, field: &str| {
        let r = execute(s, "mesh.check", json!({})).unwrap().json;
        let row = r["checks"]
            .as_array()
            .unwrap()
            .iter()
            .find(|v| v["field"] == field)
            .unwrap();
        row["value"].as_f64().unwrap()
    };
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert_eq!(check(&mut s, "volume_jump_cells"), 72.0);
    let reference_ratio = check(&mut s, "last_layer");
    assert!((reference_ratio - 0.03821816).abs() < 1e-6);
    let recommendation = advice(&mut s).expect("recommendation on measured mesh");
    println!("baseline recommendation {recommendation}");
    assert!(recommendation["message"]
        .as_str()
        .unwrap()
        .contains("72 smaller cells"));
    assert!(recommendation.to_string().contains("Adaptive mesh quality"));
    let fix = &recommendation["fix"];
    assert_eq!(fix["command"], "value.set");
    execute(&mut s, "value.set", fix["params"].clone()).unwrap();
    assert!(advice(&mut s).is_none(), "stale advice");
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert_eq!(check(&mut s, "split_wall_cells"), 120.0);
    assert_eq!(check(&mut s, "volume_jump_cells"), 0.0);
    assert!(check(&mut s, "min_volume_change") > 0.02);
    let adaptive_ratio = check(&mut s, "last_layer");
    assert!((adaptive_ratio - 0.08334269).abs() < 1e-6);
    let items = execute(&mut s, "advice.list", json!({})).unwrap().json;
    assert!(items["advice"].as_array().unwrap().iter().any(|v| v["rule"]
        == "bp.mesh.layer_transition"
        && v["message"]
            .as_str()
            .unwrap()
            .contains(&format!("{adaptive_ratio:.4e}"))));
    assert!(
        advice(&mut s).is_none(),
        "jump recommendation persisted after repair"
    );
    std::fs::remove_file(dir.join("ball.stl")).unwrap();
    let _ = std::fs::remove_dir(dir);
}

/// Same topology, same wall and the complete prism stack held bit-for-bit.
#[test]
#[ignore = "local terminal spacing experiment, use scripts/test-mesh-validation.sh"]
fn sphere_handoff() {
    use fluidcraft_mesh::optimise::transition::handoff::{grade, measure};
    let mut plan = sphere();
    let walls = ["Part/surface".into()];
    for adaptive in [false, true] {
        plan.controls.adaptive_quality = adaptive;
        let mut out = fluidcraft_fv::auto_mesh::generate(&plan).unwrap();
        let m = &mut out.mesh;
        let before = out.layers.handoff.unwrap();
        println!(
            "adaptive={adaptive} estimate={} before={before:?}",
            out.layers.min_last_to_cell
        );
        if !adaptive {
            continue;
        }
        let original = m.clone();
        let layer = columns(m, 9, out.layers.prism_cells);
        let now = Instant::now();
        let stats = grade(m, &walls, &mut out.layers, 5).unwrap();
        let elapsed = now.elapsed().as_secs_f64();
        let after = measure(m, &walls, &out.layers).unwrap();
        assert_eq!(Some(after), out.layers.handoff);
        let q = quality::check(m);
        let a = inspect(m);
        println!("adaptive={adaptive} after={after:?} {stats:?} elapsed={elapsed:.4} angle={} skew={} min_volume_ratio={} aspect={}",q.max_non_orthogonality,q.max_skewness,q.min_volume_change,q.max_aspect_ratio);
        assert!(stats.moves > 0 && after.min_ratio > 0.115 && after.below_target < 750);
        assert_eq!((before.columns, before.below_target), (2792, 1296));
        assert!(q.min_volume_change >= quality::check(&original).min_volume_change);
        assert!(
            // (what grading may bring any face up to)
            q.max_skewness <= out.quality.max_skewness.max(0.49)
                && q.max_non_orthogonality <= out.quality.max_non_orthogonality
        );
        let mut repeat = original.clone();
        let mut repeated = out.layers.clone();
        grade(&mut repeat, &walls, &mut repeated, 5).unwrap();
        assert_eq!(repeat.points(), m.points());
        assert_eq!(repeated.handoff, out.layers.handoff);
        assert!(q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5);
        assert!(
            a.valid() && a.jumps.is_empty() && a.stretched_cells == 0 && a.severe_boundary == 0
        );
        assert_eq!(m.n_cells(), 61612);
        assert!(m.faces().eq(original.faces()) && m.patches() == original.patches());
        for (c, &k) in layer.iter().enumerate() {
            if k > 0 {
                for p in m.cell_face_points(c) {
                    assert_eq!(m.points()[p], original.points()[p]);
                }
            }
        }
        for f in m.n_internal_faces()..m.n_faces() {
            for &p in m.face(f) {
                assert_eq!(m.points()[p], original.points()[p]);
            }
        }
    }
}
