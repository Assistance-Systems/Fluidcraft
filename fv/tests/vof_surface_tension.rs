// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface tension and the contact angle in the free-surface solver
//! (`fluidcraft_fv::vof::surface_tension`):
//!
//! * a droplet at rest holds the Young–Laplace pressure jump σ/R of a cylinder (2D), with small
//!   spurious currents (the balanced-force continuum surface force);
//! * a drop sitting on a wall spreads to the height of the cap of its contact angle below 90°
//!   and beads up to it above (coarse: the height, and the base moving the right way);
//! * built from a case: σ from the materials, the walls' contact angles, the capillary time
//!   step, the fields and the report; a meniscus climbs the wetted walls of a slot;
//! * a bubble of Hysing et al.'s (2009) first test case rises.
//!
//! Runs without surface tension are bit for bit unchanged (fv/tests/vof_unchanged.rs).

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::help;
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::surface_tension::SurfaceTension;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A closed 2D box from `lo` to `hi` with `n` cells, walls "walls" all round except the bottom,
/// "floor"; fluids `phases`, gravity `g`, surface tension `sigma`.
fn box2d(n: [usize; 2], lo: [f64; 2], hi: [f64; 2], phases: Phases, g: f64, floor: FreeSurfaceBc, sigma: f64) -> TwoPhase {
    let dz = (hi[0] - lo[0]) / n[0] as f64;
    let mesh = BlockMesh::new_2d(n[0], n[1], lo, hi, dz)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let settings = Settings { phases, gravity: [0.0, -g, 0.0], ..Settings::default() };
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("floor", floor)];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.surface_tension = Some(SurfaceTension::new(sigma, &s.m));
    s
}

fn same(rho: f64, mu: f64) -> Phases {
    Phases { rho_water: rho, rho_air: rho, mu_water: mu, mu_air: mu }
}

/// Mean of `p` over the cells whose centre is within `r` of `c` (inside) or beyond `r` (outside).
fn mean_where(s: &TwoPhase, p: &[f64], c: [f64; 2], keep: impl Fn(f64) -> bool) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let (mut sum, mut n) = (0.0, 0usize);
    for (k, x) in cc.iter().enumerate() {
        let r = ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2)).sqrt();
        if keep(r) {
            sum += p[k];
            n += 1;
        }
    }
    sum / n as f64
}

/// Run `steps` steps of `dt`; the largest speed of the last step.
fn run(s: &mut TwoPhase, steps: usize, dt: f64) -> f64 {
    let mut u = 0.0;
    for _ in 0..steps {
        u = s.step(dt).max_speed;
    }
    u
}

#[test]
fn a_droplet_at_rest_holds_the_laplace_pressure() {
    // σ = 1 N/m, R = 0.25 m on 40 × 40 cells (10 cells across the radius): Δp = σ/R = 4 Pa.
    // Equal densities and viscosities (μ = 0.1 Pa·s, Laplace number σρD/μ² = 50) first, then
    // a density ratio of 1000.
    for (label, phases, dt) in [("equal densities", same(1.0, 0.1), 1e-3), ("ratio 1000", Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 0.1, mu_air: 1e-3 }, 2e-3)] {
        let mut s = box2d([40, 40], [0.0, 0.0], [1.0, 1.0], phases, 0.0, FreeSurfaceBc::Wall([0.0; 3]), 1.0);
        let (c, r) = ([0.5, 0.5], 0.25);
        s.set_water(|x| (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) < r * r);
        let limit = s.capillary_time_step().unwrap();
        assert!(dt < limit, "{dt} against the capillary limit {limit}");
        let v0 = s.water_volume();
        let umax = run(&mut s, 100, dt);
        let p = s.pressure();
        let inside = mean_where(&s, &p, c, |d| d < 0.6 * r);
        let outside = mean_where(&s, &p, c, |d| d > 1.4 * r);
        let dp = inside - outside;
        let spurious = s.interface_speed();
        // the curvature where the interface is
        let k = s.interface_curvature().unwrap();
        let ks: Vec<f64> = k.iter().zip(&s.alpha.cells).filter(|(_, a)| **a > 0.1 && **a < 0.9).map(|(k, _)| *k).collect();
        let kmean = ks.iter().sum::<f64>() / ks.len() as f64;
        println!(
            "Laplace droplet, {label}: Δp = {dp:.4} Pa (σ/R = 4), mean curvature {kmean:.4} 1/m (1/R = 4), largest speed {umax:.2e} m/s, at the interface {spurious:.2e} m/s, capillary dt limit {limit:.3e} s, volume change {:.1e}",
            (s.water_volume() - v0) / v0
        );
        // measured: 1.6 % and 1.4 % low, κ 0.9 % and 1.1 % low
        assert!((dp / 4.0 - 1.0).abs() < 0.03, "{label}: Δp = {dp} Pa");
        assert!((kmean / 4.0 - 1.0).abs() < 0.03, "{label}: κ = {kmean}");
        // spurious currents: a capillary number μ_liquid u/σ below 2·10⁻³ (measured 5·10⁻⁴)
        assert!(umax * 0.1 < 2e-3, "{label}: {umax} m/s");
        assert!(((s.water_volume() - v0) / v0).abs() < 1e-6);
    }
}

/// The drop at rest at the density ratio of 1000 on 5, 10, 20 and 40 cells across its radius, for the
/// same 0.2 s: the pressure jump stays within 3 % of σ/R at every size of the cells and the
/// spurious currents stay small. The jump does not converge: it settles about 2.4 % low.
#[test]
#[ignore = "about two minutes with --release: run with --release -- --ignored"]
fn a_droplet_at_rest_on_finer_and_finer_cells() {
    let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 0.1, mu_air: 1e-3 };
    let (c, r) = ([0.5, 0.5], 0.25);
    for n in [20, 40, 80, 160] {
        let mut s = box2d([n, n], [0.0, 0.0], [1.0, 1.0], phases, 0.0, FreeSurfaceBc::Wall([0.0; 3]), 1.0);
        s.set_water(|x| (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) < r * r);
        let v0 = s.water_volume();
        // half the capillary limit, which falls with the cells to the power of 1.5
        let steps = (0.2 / (0.5 * s.capillary_time_step().unwrap())).ceil() as usize;
        let umax = run(&mut s, steps, 0.2 / steps as f64);
        let p = s.pressure();
        let dp = mean_where(&s, &p, c, |d| d < 0.6 * r) - mean_where(&s, &p, c, |d| d > 1.4 * r);
        println!("{} cells across the radius, {steps} steps: Δp = {dp:.4} Pa ({:+.2} %), Ca = {:.1e}, volume {:+.1e}", n / 4, 25.0 * dp - 100.0, umax * 0.1, (s.water_volume() - v0) / v0);
        assert!((dp / 4.0 - 1.0).abs() < 0.03, "{n} cells: Δp = {dp} Pa");
        assert!(umax * 0.1 < 2e-3, "{n} cells: {umax} m/s");
        assert!(((s.water_volume() - v0) / v0).abs() < 1e-6);
    }
}

/// The height of the liquid on the floor's centre line and the half width of its base, from
/// the volume fractions of the column and the row next to the floor.
fn drop_shape(s: &TwoPhase) -> (f64, f64) {
    let cc = s.m.mesh.cell_centres();
    let (lo, hi) = s.m.mesh.bounds();
    // half a cell in x and in y
    let dx = cc.iter().map(|x| x[0]).fold(f64::INFINITY, f64::min) - lo[0];
    let dy = cc.iter().map(|x| x[1]).fold(f64::INFINITY, f64::min) - lo[1];
    let (mut h, mut w) = (0.0, 0.0);
    for (x, a) in cc.iter().zip(&s.alpha.cells) {
        let a = a.clamp(0.0, 1.0);
        // the two columns either side of the centre line (an even number of cells), whose
        // centres are half a cell from it, and the row on the floor
        if (x[0] - 0.5 * (lo[0] + hi[0])).abs() < 2.0 * dx {
            h += a * 2.0 * dy;
        }
        if x[1] - lo[1] < 2.0 * dy {
            w += a * 2.0 * dx;
        }
    }
    // the height is the mean of the two columns, the half width half the row's liquid
    (0.5 * h, 0.5 * w)
}

/// A half disk of radius 0.2 m on the floor (90° to start) on 40 × 20 cells, no gravity, the
/// floor's contact angle `theta` (degrees): the height and half width at the start and after
/// 0.3 s. The floor is a slip wall, so the contact line can move.
fn drop_on_a_wall(theta: f64) -> ((f64, f64), (f64, f64)) {
    let mut s = box2d([40, 20], [-0.5, 0.0], [0.5, 0.5], same(1.0, 0.1), 0.0, FreeSurfaceBc::Slip, 1.0);
    let k = s.m.mesh.patches().iter().position(|p| p.name == "floor").unwrap();
    s.surface_tension.as_mut().unwrap().set_angle(k, Some(theta.to_radians()));
    s.set_water(|x| x[0] * x[0] + x[1] * x[1] < 0.04);
    let start = drop_shape(&s);
    let dt = 1.5e-3;
    assert!(dt < s.capillary_time_step().unwrap());
    run(&mut s, 200, dt);
    let end = drop_shape(&s);
    println!("drop on a wall at {theta}°: height and half width {start:.3?} → {end:.3?} after {:.2} s", s.time);
    (start, end)
}

// The circular cap of the same area as the half disk (π 0.2²/2) meeting the floor at 60° is
// 0.160 m high and 0.277 m half wide, at 120° 0.237 m high and 0.137 m half wide. Run longer
// (0.6 s), the drop settles 0.157 m and 0.233 m high: the height comes within 2 %, while the
// liquid in the row on the floor lies further out at 60° and further in at 120° than the cap,
// as the smoothing reaches over the corner where the interface meets the wall.

#[test]
fn a_drop_on_a_wall_at_60_degrees_spreads() {
    let ((h0, w0), (h, w)) = drop_on_a_wall(60.0);
    assert!((h - 0.160).abs() < 0.015 && h < h0 - 0.03, "height {h}");
    assert!(w > w0 + 0.05, "half width {w}");
}

#[test]
fn a_drop_on_a_wall_at_120_degrees_beads_up() {
    let ((h0, w0), (h, w)) = drop_on_a_wall(120.0);
    assert!((h - 0.237).abs() < 0.015 && h > h0 + 0.02, "height {h}");
    assert!(w < w0 - 0.05, "half width {w}");
}

#[test]
fn a_bubble_of_hysing_s_first_test_case_rises() {
    // Hysing et al. (2009), test case 1 on a coarse mesh (5 cells across the radius): ρ 1000 and
    // 100 kg/m³, μ 10 and 1 Pa·s, g = 0.98 m/s², σ = 24.5 N/m, a bubble of radius 0.25 m at
    // (0.5, 0.5) in a 1 × 2 m box (no-slip floor and roof, slip sides).
    let mesh = BlockMesh::new_2d(20, 40, [0.0, 0.0], [1.0, 2.0], 0.05)
        .side(0, "sides", PatchKind::Wall)
        .side(1, "sides", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "floor", PatchKind::Wall)
        .build()
        .unwrap();
    let settings = Settings { phases: Phases { rho_water: 1000.0, rho_air: 100.0, mu_water: 10.0, mu_air: 1.0 }, gravity: [0.0, -0.98, 0.0], ..Settings::default() };
    let bcs = [("sides", FreeSurfaceBc::Slip), ("floor", FreeSurfaceBc::Wall([0.0; 3]))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.surface_tension = Some(SurfaceTension::new(24.5, &s.m));
    s.set_water(|x| (x[0] - 0.5).powi(2) + (x[1] - 0.5).powi(2) >= 0.0625);
    let centroid = |s: &TwoPhase| {
        let cc = s.m.mesh.cell_centres();
        let vol = s.m.mesh.cell_volumes();
        let (mut y, mut v) = (0.0, 0.0);
        for c in 0..s.m.n_cells() {
            let b = 1.0 - s.alpha.cells[c].clamp(0.0, 1.0);
            y += b * vol[c] * cc[c][1];
            v += b * vol[c];
        }
        (y / v, v)
    };
    let (y0, v0) = centroid(&s);
    run(&mut s, 50, 0.01);
    let (y1, v1) = centroid(&s);
    let rise = (y1 - y0) / s.time;
    println!("Hysing TC1, coarse: centroid {y0:.4} → {y1:.4} m in {:.2} s (mean rise {rise:.4} m/s), bubble area {v0:.5} → {v1:.5}", s.time);
    // the benchmark's bubble reaches 0.24 m/s at t ≈ 0.9 s; after 0.5 s it is rising
    assert!(rise > 0.05 && rise < 0.3, "{rise}");
    assert!(((v1 - v0) / v0).abs() < 1e-3);
}

/// The liquid height of the column of cells whose centre is within half a cell of `x`.
fn column_height(s: &TwoPhase, x: f64, dx: f64) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let (lo, hi) = s.m.mesh.bounds();
    cc.iter().zip(&s.alpha.cells).zip(vol).filter(|((c, _), _)| (c[0] - x).abs() < 0.5 * dx).map(|((_, a), v)| a.clamp(0.0, 1.0) * v / (dx * (hi[2] - lo[2]))).sum()
}

#[test]
fn a_meniscus_climbs_a_wetted_wall_in_a_case() {
    // A slot 2 mm wide and 4 mm high (20 × 40 cells of 0.1 mm), water up to 2 mm under air,
    // the side walls wetted at 30°, open at the top: σ comes from the materials (water against
    // air, 0.0728 N/m), the contact angle from the walls, the time step from the capillary
    // limit. The static meniscus of a 30° wall in a 2 mm slot is an arc of radius
    // d/(2 cos θ) = 1.15 mm, 0.58 mm deep at the wall and 0.50 mm between the column of cells
    // at the wall and the one at the centre.
    let mut setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.002},
                     "surface_tension": {}}],
        "regions": [{"name": "Slot", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Walls", "surfaces": ["left", "right"], "type": "wall", "slip": false, "contact_angle": 30.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall", "slip": false},
                        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap();
    setup.refresh_auto();
    let sigma = setup.physics.0[0].surface_tension.as_ref().unwrap().coefficient.value;
    assert_eq!(sigma, 0.0728);
    // (the case has no parts: the mesh comes with the test, so only the surface tension's own
    // checks count here)
    let issues: Vec<_> = setup.issues().into_iter().filter(|i| i.rule.starts_with("surface_tension")).collect();
    assert!(issues.is_empty(), "{issues:?}");
    let dx = 1e-4;
    let mesh = BlockMesh::new_2d(20, 40, [0.0, 0.0], [0.002, 0.004], dx)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let (mut run, _) = free_surface_run(&setup, "Slot", mesh).unwrap();
    // the capillary limit √(ρ_avg Δx³/(2π σ)), and the automatic time step keeps below it
    let limit = run.solver.capillary_time_step().unwrap();
    let ph = run.solver.settings.phases;
    let expected = (0.5 * (ph.rho_water + ph.rho_air) * dx.powi(3) / (2.0 * std::f64::consts::PI * sigma)).sqrt();
    assert!((limit / expected - 1.0).abs() < 1e-9, "{limit} against {expected}");
    let heights = |s: &TwoPhase| (column_height(s, 0.5 * dx, dx), column_height(s, 0.001 - 0.5 * dx, dx));
    let (wall0, centre0) = heights(&run.solver);
    let v0 = run.solver.water_volume();
    let mut steps = 0;
    while run.solver.time < 0.004 {
        let dt = run.max_dt().unwrap();
        assert!(dt <= limit * (1.0 + 1e-12), "{dt} above the capillary limit {limit}");
        run.begin_step(dt).unwrap();
        run.outer_iter(&[]).unwrap();
        run.end_step().unwrap();
        steps += 1;
    }
    let s = &run.solver;
    let (wall, centre) = heights(s);
    let notes = run.report_lines();
    println!(
        "meniscus in a 2 mm slot at 30°: at the wall {:.3} mm, at the centre {:.3} mm (from {:.3} and {:.3}) after {steps} steps to {:.4} s; {notes:?}",
        wall * 1e3,
        centre * 1e3,
        wall0 * 1e3,
        centre0 * 1e3,
        s.time
    );
    // the water climbs the walls and overshoots the static arc: 0.79 mm deep at 4 ms (it then
    // rings about the static depth with the slot's capillary mode, period about 6 ms, which
    // viscosity damps only over d²/ν = 4 s)
    assert!(wall > wall0 + 0.3e-3 && centre < centre0, "wall {wall}, centre {centre}");
    assert!(wall - centre > 0.3e-3 && wall - centre < 1.2e-3, "meniscus {} m deep", wall - centre);
    // no film of water drawn up the wall ahead of the meniscus, and none of air below it
    let cc = s.m.mesh.cell_centres();
    for (c, a) in cc.iter().zip(&s.alpha.cells).filter(|(c, _)| c[0] < dx) {
        assert!(c[1] < wall + 0.5e-3 || *a < 1e-3, "water at {} mm on the wall: {a}", c[1] * 1e3);
        assert!(c[1] > centre - 0.2e-3 || *a > 0.99, "air at {} mm on the wall: {a}", c[1] * 1e3);
    }
    assert!((s.water_volume() / v0 - 1.0).abs() < 1e-9);
    let line = notes.iter().find(|n| n.starts_with("Surface tension:")).expect("a surface tension note");
    assert!(line.contains("σ 0.0728 N/m") && line.contains("contact angle 30° at left, right"), "{line}");
    let names: Vec<String> = run.fields().names(0).into_iter().map(|f| f.name).collect();
    for f in ["Interface curvature", "Surface tension force"] {
        assert!(names.iter().any(|n| n == f), "{f}: {names:?}");
    }
    // the curvature of the meniscus, concave towards the air (negative, n̂ pointing into the
    // water), in the cells either side of the surface at the centre: −1/R = −866 1/m at rest
    // (measured −778 and −894 1/m at 4 ms)
    let k = s.surface_tension.as_ref().unwrap().curvature(&s.m, &s.alpha.cells);
    let mut column: Vec<(f64, f64, f64)> =
        cc.iter().zip(&s.alpha.cells).zip(&k).filter(|((c, _), _)| (c[0] - (0.001 - 0.5 * dx)).abs() < 0.5 * dx).map(|((c, a), k)| (c[1], *a, *k)).collect();
    column.sort_by(|a, b| a.0.total_cmp(&b.0));
    let j = column.iter().position(|x| x.1 < 0.5).unwrap();
    let at_centre = [column[j - 1].2, column[j].2];
    println!("curvature either side of the surface at the centre: {at_centre:.0?} 1/m");
    assert!(at_centre.iter().all(|k| *k < -400.0 && *k > -1500.0), "{at_centre:?}");
}

#[test]
fn the_preflight_warns_of_a_time_step_above_the_capillary_limit() {
    // a drop held by surface tension needs no gravity; a time step above the capillary limit
    // draws a warning with the automatic time step as its fix
    let mut s = box2d([20, 20], [0.0, 0.0], [1.0, 1.0], same(1.0, 0.1), 0.0, FreeSurfaceBc::Wall([0.0; 3]), 1.0);
    s.set_water(|x| (x[0] - 0.5).powi(2) + (x[1] - 0.5).powi(2) < 0.0625);
    let limit = s.capillary_time_step().unwrap();
    let rules = |s: &TwoPhase, dt: f64| -> Vec<String> { help::check(s, Some(dt), "Drop").into_iter().map(|i| i.rule).collect() };
    assert!(!rules(&s, 0.5 * limit).iter().any(|r| r == "vof.gravity.missing" || r == "vof.surface_tension.time_step"), "{:?}", rules(&s, 0.5 * limit));
    let over = help::check(&s, Some(2.0 * limit), "Drop");
    let issue = over.iter().find(|i| i.rule == "vof.surface_tension.time_step").expect("a capillary time step warning");
    assert_eq!(issue.fix.as_ref().unwrap().command, "value.reset");
    // without surface tension the same drop has no weight to hold it: gravity is missing
    s.surface_tension = None;
    assert!(rules(&s, 0.5 * limit).iter().any(|r| r == "vof.gravity.missing"));
}
