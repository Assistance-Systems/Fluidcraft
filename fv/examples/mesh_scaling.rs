// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scaling of the production trimmed mesher, without running the flow solver.
//!
//! RAYON_NUM_THREADS=4 cargo run --release -p fluidcraft-fv --example mesh_scaling -- 32 64 96
//! RAYON_NUM_THREADS=4 target/release/examples/mesh_scaling 126
//!
//! N is the number of root cells per axis, before trimming and refinement.
//! 126^3 is 2,000,376 cells. Increase gradually and check the Linux peak
//! resident memory before the next size. Layer construction holds multiple
//! meshes at once. Use --no-layers for a separate core-only measurement.
//! Repeat a size on the command line for independent samples, e.g. 64 64 64.
//! Each run writes one JSON object to stdout and progress to stderr.

use fluidcraft_case::setup::{AutoMeshControls, Domain, MeshLength, Mesher, WakeRefinement};
use fluidcraft_fv::auto_mesh::{self, Flow, TrimmedStage};
use fluidcraft_mesh::{implicit, progress::Progress, quality::audit};
use serde_json::json;
use std::process::Command;
use std::time::{Duration, Instant};

fn memory_kib() -> (Option<u64>, Option<u64>) {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let read = |key: &str| {
        status.lines().find_map(|line| {
            line.strip_prefix(key)?
                .split_whitespace()
                .next()?
                .parse::<u64>()
                .ok()
        })
    };
    (read("VmRSS:"), read("VmHWM:"))
}

fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1000.0
}

fn sample(n: usize, with_layers: bool, adaptive: bool) -> Result<(), String> {
    let threads = rayon::current_num_threads();
    eprintln!(
        "N={n} roots={} workers={threads} layers={with_layers} adaptive={adaptive}",
        n.pow(3)
    );
    // A fixed 1 m sphere in an 8 m cube. The sampling grid contains the
    // coordinate axes but no grid vertex lies exactly on the sphere.
    let triangles = implicit::triangulate(
        &|p| implicit::sdf::sphere(p, [0.0; 3], 0.5),
        [-0.75; 3],
        [0.75; 3],
        1.5 / 32.0,
    );
    let base = 8.0 / n as f64;
    let controls = AutoMeshControls {
        mesher: Mesher::Trimmed,
        adaptive_quality: adaptive,
        surface_size: Some(MeshLength::PercentOfBase(50.0)),
        wake: WakeRefinement {
            off: true,
            ..Default::default()
        },
        no_prism_layers: !with_layers,
        // Hold the stack geometry relative to the wall cell fixed across
        // resolutions. These are benchmark spacings, not a physical y+ claim.
        first_layer: with_layers.then_some(0.05 * (base / 2.0)),
        prism_ratio: with_layers.then_some(1.2),
        ..Default::default()
    };
    let plan = auto_mesh::plan_with(
        &[("Sphere/surface".to_owned(), triangles)],
        &Domain::part_lengths([3.5; 6]),
        base,
        if with_layers { 4 } else { 0 },
        &controls,
        Flow {
            speed: 17.1,
            nu: 1.5e-5,
            y_plus: 1.0,
            resolve_wall: false,
            inviscid: false,
        },
    )?;

    // Count only time inside generate_observed. The layers checkpoint
    // includes production retries. Adaptive attempts can repeat stages.
    let mut stages = Vec::new();
    let mut elapsed = Duration::ZERO;
    let mut start = Instant::now();
    let generated = auto_mesh::generate_observed(&plan, &Progress::NONE, |stage, mesh| {
        let dt = start.elapsed();
        elapsed += dt;
        let (name, retry) = match stage {
            TrimmedStage::Octree => ("octree", false),
            TrimmedStage::Snap => ("snap", false),
            TrimmedStage::Merge => ("merge", false),
            TrimmedStage::Layers { from_snapped } => ("layers", from_snapped),
        };
        let (rss, peak) = memory_kib();
        eprintln!(
            "N={n} {name} {:.1} ms, {} cells, peak KiB {peak:?}",
            ms(dt),
            mesh.n_cells()
        );
        stages.push(json!({
            "stage": name, "ms": ms(dt), "cells": mesh.n_cells(), "faces": mesh.n_faces(),
            "rss_kib": rss, "process_peak_kib": peak, "from_snapped": retry,
        }));
        start = Instant::now();
    })?;
    let finish = start.elapsed();
    elapsed += finish;
    let (rss, peak) = memory_kib();

    // The generator includes its own quality check. The extended audit is
    // extra work and is reported separately, outside the measured interval.
    let audit_start = Instant::now();
    let audit = audit::inspect(&generated.mesh);
    let audit_ms = ms(audit_start.elapsed());
    let q = generated
        .quality
        .detail
        .as_ref()
        .ok_or("missing quality summary")?;
    let layers = &generated.layers;
    let snap = &generated.snap;
    println!(
        "{}",
        json!({
            "roots_per_axis": n, "workers": threads, "adaptive": adaptive,
            "relaxation_pass_limit": generated.adaptation.as_ref().map(|a| a.relaxation_passes)
                .unwrap_or_else(|| std::env::var("FC_RELAX").ok().and_then(|v| v.parse().ok()).unwrap_or(60)),
            "stages": stages, "check_and_finish_ms": ms(finish),
            "generate_ms": ms(elapsed), "extra_audit_ms": audit_ms,
            "rss_kib": rss, "process_peak_kib": peak,
            "cells": q.n_cells, "faces": q.n_faces, "points": q.n_points,
            "snap": { "snapped": snap.snapped, "held_back": snap.held_back, "gap_ratio": snap.max_gap_ratio },
            "layers": {
                "requested": plan.prism_layers.value, "actual": layers.layers,
                "prism_cells": layers.prism_cells, "bare_faces": layers.unlayered_faces,
                "thinned_points": layers.thinned_points,
            },
            "quality": {
                "nonpositive_volumes": q.n_negative_volumes, "invalid_cells": audit.invalid_cells.len(),
                "invalid_internal": audit.invalid_internal.len(), "invalid_boundary": audit.invalid_boundary.len(),
                "max_non_ortho_deg": q.max_non_orthogonality, "max_skewness": q.max_skewness,
                "min_volume_ratio": q.min_volume_change, "jump_cells": audit.worst_jumps().count(),
                "severe_internal": audit.severe_internal, "severe_boundary": audit.severe_boundary,
            },
            "warnings": generated.warnings,
        })
    );
    if !audit.valid() || q.n_cells == 0 || snap.snapped + snap.held_back == 0 {
        return Err(format!("N={n} invalid mesh or missing sphere wall"));
    }
    if with_layers && layers.prism_cells == 0 {
        return Err(format!("N={n} requested layers were omitted"));
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let mut sizes = Vec::new();
    let mut layers = true;
    let mut adaptive = false;
    for arg in std::env::args().skip(1) {
        match arg.as_str() {
            "--no-layers" => layers = false,
            "--adaptive" => adaptive = true,
            _ => sizes.push(
                arg.parse::<usize>()
                    .ok()
                    .filter(|n| (32..=128).contains(n))
                    .ok_or_else(|| {
                        format!(
                            "expected --no-layers, --adaptive or 32..128 roots per axis, got {arg}"
                        )
                    })?,
            ),
        }
    }
    if sizes.is_empty() {
        sizes = vec![32, 48];
    }
    if sizes.len() == 1 {
        return sample(sizes[0], layers, adaptive);
    }

    // A fresh process resets Linux VmHWM and releases the allocator's
    // retained pages between samples. Never run two large meshes together.
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    for n in sizes {
        let mut child = Command::new(&exe);
        if !layers {
            child.arg("--no-layers");
        }
        if adaptive {
            child.arg("--adaptive");
        }
        let status = child
            .arg(n.to_string())
            .status()
            .map_err(|e| e.to_string())?;
        if !status.success() {
            return Err(format!("N={n} failed with {status}"));
        }
    }
    Ok(())
}
