//! The VOF phase-fraction transport on the device against the CPU's ([`fluidcraft_fv::vof::alpha`]): the
//! slotted disk of Zalesak in solid-body rotation, the single vortex of Rider and Kothe, and a
//! translating step with inflow and outflow in three dimensions, over uniform, graded and skewed
//! hexahedra, tetrahedra and polyhedra, with HRIC, CICSAM and upwind, the limiter on and off, sub-stepping,
//! and the divergent form; the Courant numbers, the cells at the free surface, the mixture properties and
//! the counts of submissions, in 64-bit numbers (1e-12) and 32-bit numbers (1e-4). Skipped (with a message)
//! where there is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_alpha`.
#![cfg(feature = "gpu")]
#![allow(clippy::needless_range_loop)]

#[path = "common/crushed.rs"]
mod crushed;

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuAlpha, GpuArray, GpuContext, GpuGeom, GpuMixture, GpuSimple, Kernels, Precision};
use fluidcraft_fv::ops;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::vof::alpha::{self, AlphaSettings, AlphaStats, InterfaceScheme};
use fluidcraft_fv::vof::{init, Phases};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

// ---- the device, the meshes ---------------------------------------------------------------------------

fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) => {
            println!("GPU: {} (f64 {})", c.adapter_name, c.f64);
            Some(c)
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

fn precisions(c: &GpuContext) -> Vec<Precision> {
    if c.f64 {
        vec![Precision::F64, Precision::F32]
    } else {
        println!("no SHADER_F64 on this device: only f32 is tested");
        vec![Precision::F32]
    }
}

/// 1e-12 in 64-bit numbers, 1e-4 in 32. (On a software device the 64-bit results are those of the CPU bit for
/// bit, and the comparisons print 0. A device that fuses multiplications and additions rounds differently by
/// 1e-16 in an operation, which the scheme amplifies by up to 2e3 on triangles and tetrahedra, see
/// `triangles_amplify_rounding`: for those meshes the limit is 1e-10.)
fn tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-12,
        Precision::F32 => 1e-4,
    }
}

/// The limit of a mesh: [`tol`], and 1e-10 in 64-bit numbers on meshes of simplices.
fn tol_mesh(p: Precision, name: &str) -> f64 {
    if p == Precision::F64 && (name.contains("triangles") || name.contains("tetrahedra")) {
        1e-10
    } else {
        tol(p)
    }
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(gpu::GpuMesh::upload(ctx, m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, m, p).unwrap());
    FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap()
}

fn mesh3(n: [usize; 3], grading: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], [1.0, 1.0, 1.0]).grading(grading).shape(shape).distort(distort).build().unwrap())
}

fn mesh2(n: [usize; 2], grading: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new_2d(n[0], n[1], [0.0, 0.0], [1.0, 1.0], 1.0 / n[0] as f64).grading(grading).shape(shape).distort(distort).build().unwrap())
}

/// Face fluxes of the 2D velocity u = (dpsi/dy, -dpsi/dx): psi(b) - psi(a) along the bottom edge of each side
/// face, times the thickness (exactly divergence free).
fn stream_flux(m: &FvMesh, psi: &dyn Fn(f64, f64) -> f64) -> Vec<f64> {
    let pts = m.mesh.points();
    let sf = m.mesh.face_areas();
    let zmin = m.mesh.bounds().0[2];
    let zmax = m.mesh.bounds().1[2];
    (0..m.mesh.n_faces())
        .map(|f| {
            let bottom: Vec<V3> = m.mesh.face(f).iter().map(|&p| pts[p]).filter(|p| (p[2] - zmin).abs() < 1e-12).collect();
            if bottom.len() != 2 {
                return 0.0;
            }
            let (a, b) = (bottom[0], bottom[1]);
            let n = [b[1] - a[1], -(b[0] - a[0])];
            let sign = if sf[f][0] * n[0] + sf[f][1] * n[1] >= 0.0 { 1.0 } else { -1.0 };
            sign * (psi(b[0], b[1]) - psi(a[0], a[1])) * (zmax - zmin)
        })
        .collect()
}

/// Solid-body rotation, one revolution per unit time, about (0.5, 0.5).
fn rotation(x: f64, y: f64) -> f64 {
    -std::f64::consts::PI * ((x - 0.5).powi(2) + (y - 0.5).powi(2))
}

/// Rider & Kothe's single vortex, reversed with cos(pi t / T).
const T_VORTEX: f64 = 4.0;
fn vortex(x: f64, y: f64, t: f64) -> f64 {
    use std::f64::consts::PI;
    (PI * x).sin().powi(2) * (PI * y).sin().powi(2) / PI * (PI * t / T_VORTEX).cos()
}

fn zalesak(x: V3) -> bool {
    let (cx, cy, r) = (0.5, 0.75, 0.15);
    let inside = (x[0] - cx).powi(2) + (x[1] - cy).powi(2) <= r * r;
    let slot = (x[0] - cx).abs() <= 0.025 && x[1] <= cy + 0.1;
    inside && !slot
}

fn circle(x: V3) -> bool {
    (x[0] - 0.5).powi(2) + (x[1] - 0.75).powi(2) <= 0.15 * 0.15
}

fn start_2d(m: &FvMesh, shape: impl Fn(V3) -> bool) -> ScalarField {
    let mut a = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(m, &mut a, 3, shape);
    a
}

/// A sphere and a slab against the inflow side, with the inflow patches fixed (water below y = 0.5 on the
/// left, air elsewhere) and zero gradient on the others, and the boundary values of the free patches
/// from the cells.
fn start_3d(m: &FvMesh) -> ScalarField {
    let mut a = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(m, &mut a, 2, |x| ((x[0] - 0.45).powi(2) + (x[1] - 0.3).powi(2) + (x[2] - 0.5).powi(2)).sqrt() < 0.2 || (x[0] < 0.18 && x[1] > 0.55));
    a.set_patch(m, "xmin", |x| if x[1] > 0.55 { 1.0 } else { 0.0 });
    a.set_patch(m, "ymin", |_| 0.0);
    a.set_patch(m, "zmin", |x| if x[0] < 0.3 { 0.7 } else { 0.0 });
    a.update_boundary(m, None);
    a
}

// ---- comparison -----------------------------------------------------------------------------------------

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

fn upload_faces(d: &FvDevice, v: &[f64]) -> GpuArray {
    let a = d.face_scalar("flux").unwrap();
    a.upload(v).unwrap();
    a
}

struct Outcome {
    /// the largest differences over the steps: alpha, alpha flux, the boundary values
    alpha: f64,
    flux: f64,
    boundary: f64,
    /// the device's own invariants
    conservation: f64,
    lo: f64,
    hi: f64,
    cpu_lo: f64,
    cpu_hi: f64,
    sub_cycles: usize,
}

fn rel(a: f64, b: f64, scale: f64) -> f64 {
    (a - b).abs() / scale.max(1e-300)
}

/// Run `steps` steps on both and compare after each: alpha, the mean alpha flux, the boundary values at
/// the end and the statistics; the device's volume balance and bounds.
#[allow(clippy::too_many_arguments)]
fn compare(
    tag: &str,
    ctx: &Arc<GpuContext>,
    p: Precision,
    m: &FvMesh,
    a0: &ScalarField,
    settings: AlphaSettings,
    dt: f64,
    steps: usize,
    flux: &dyn Fn(usize) -> Vec<f64>,
    substeps: &dyn Fn(usize) -> usize,
    divergent: bool,
) -> Outcome {
    let tl = tol_mesh(p, tag);
    let vol = m.mesh.cell_volumes();
    let vtot: f64 = vol.iter().sum();
    let mut cpu = a0.clone();
    let dev = dev_for(ctx, m, p);
    let fl = upload_faces(&dev, &flux(0));
    let mut ga = GpuAlpha::new(&dev, dev.field_from(a0).unwrap(), &fl, settings).unwrap();
    let v0: f64 = a0.cells.iter().zip(vol).map(|(a, v)| a * v).sum();
    let (mut balance_out, mut worst) = (0.0, Outcome { alpha: 0.0, flux: 0.0, boundary: 0.0, conservation: 0.0, lo: 1e300, hi: -1e300, cpu_lo: 1e300, cpu_hi: -1e300, sub_cycles: 0 });
    for k in 0..steps {
        let f = flux(k);
        fl.upload(&f).unwrap();
        let (cpu_af, cpu_st, cpu_comp): (Vec<f64>, AlphaStats, Option<Vec<f64>>) = if divergent {
            let (a, s, c) = alpha::advance_divergent(m, &mut cpu, &f, dt, &settings);
            (a, s, Some(c))
        } else {
            let (a, s) = alpha::advance_substeps(m, &mut cpu, &f, dt, &settings, substeps(k));
            (a, s, None)
        };
        let st = if divergent { ga.advance_divergent(&dev, dt) } else { ga.advance_substeps(&dev, dt, substeps(k)) }.unwrap();
        let g_cells = ga.alpha.cells.download().unwrap();
        let g_af = ga.alpha_flux.download().unwrap();
        worst.alpha = worst.alpha.max(rel_diff(&g_cells, &cpu.cells));
        if std::env::var("GPU_ALPHA_TRACE").is_ok() {
            println!("  {tag} {p:?} step {k}: alpha differs by {:.2e}, {} sub-steps", rel_diff(&g_cells, &cpu.cells), st.sub_cycles);
        }
        worst.flux = worst.flux.max(rel_diff(&g_af, &cpu_af));
        if let Some(c) = &cpu_comp {
            let d = rel_diff(&ga.compensated.download().unwrap(), c);
            assert!(d < tl.max(1e-9) * 10.0 || p == Precision::F32 && d < 1e-3, "{tag} {p:?} step {k}: the compensation differs by {d:e}");
        }
        // the statistics
        assert_eq!(st.sub_cycles, cpu_st.sub_cycles, "{tag} {p:?} step {k}: sub-steps");
        assert!(rel(st.courant, cpu_st.courant, cpu_st.courant) < tl, "{tag} {p:?} step {k}: Courant {} against {}", st.courant, cpu_st.courant);
        assert!((st.min - cpu_st.min).abs() < tl && (st.max - cpu_st.max).abs() < tl, "{tag} {p:?} step {k}: bounds {} {} against {} {}", st.min, st.max, cpu_st.min, cpu_st.max);
        assert!(rel(st.volume, cpu_st.volume, vtot) < tl, "{tag} {p:?} step {k}: volume {} against {}", st.volume, cpu_st.volume);
        assert!(rel(st.boundary_outflow, cpu_st.boundary_outflow, vtot) < tl, "{tag} {p:?} step {k}: outflow {} against {}", st.boundary_outflow, cpu_st.boundary_outflow);
        worst.lo = worst.lo.min(st.min);
        worst.hi = worst.hi.max(st.max);
        worst.cpu_lo = worst.cpu_lo.min(cpu_st.min);
        worst.cpu_hi = worst.cpu_hi.max(cpu_st.max);
        worst.sub_cycles += st.sub_cycles;
        balance_out += st.boundary_outflow;
        if !divergent {
            worst.conservation = f64::max(worst.conservation, (st.volume + balance_out - v0).abs() / vtot);
        }
    }
    worst.boundary = rel_diff(&ga.alpha.boundary.download().unwrap(), &cpu.boundary);
    println!(
        "{tag} {p:?}: alpha {:.2e}, flux {:.2e}, boundary {:.2e}; volume balance {:.2e}; alpha in [{:.2e}, {:.8}] (CPU [{:.2e}, {:.8}]); {} sub-steps",
        worst.alpha, worst.flux, worst.boundary, worst.conservation, worst.lo, worst.hi, worst.cpu_lo, worst.cpu_hi, worst.sub_cycles
    );
    assert!(worst.alpha < tl, "{tag} {p:?}: alpha differs by {:e}", worst.alpha);
    assert!(worst.flux < tl, "{tag} {p:?}: the alpha flux differs by {:e}", worst.flux);
    assert!(worst.boundary < tl, "{tag} {p:?}: the boundary values differ by {:e}", worst.boundary);
    if !divergent && p == Precision::F64 {
        assert!(worst.conservation < 1e-13, "{tag}: the volume balance is off by {:e}", worst.conservation);
    }
    // as bounded as the CPU's
    let slack = if p == Precision::F64 { 1e-12 } else { 1e-5 };
    assert!(worst.lo >= worst.cpu_lo.min(0.0) - slack && worst.hi <= worst.cpu_hi.max(1.0) + slack, "{tag} {p:?}: alpha leaves its bounds");
    worst
}

fn settings(scheme: InterfaceScheme, limiter: bool) -> AlphaSettings {
    AlphaSettings { scheme, limiter, ..Default::default() }
}

/// Sub-step counts that change from step to step: auto (0), forced counts below and above what the Courant number needs.
fn pattern(k: usize) -> usize {
    [0, 3, 0, 5, 2, 0, 8, 1][k % 8]
}

// ---- the tests ----------------------------------------------------------------------------------------------

#[test]
fn slotted_disk_in_rotation_matches_cpu() {
    let Some(ctx) = device() else { return };
    // hexahedra, skewed hexahedra, triangles; 24 steps of 1/60 of a revolution (flow Courant number up to 1.5)
    let cases: Vec<(&str, FvMesh)> = vec![
        ("slotted disk, hex", mesh2([28, 28], [1.0; 3], CellShape::Hex, 0.0)),
        ("slotted disk, skewed graded hex", mesh2([26, 24], [1.5, 1.0, 1.0], CellShape::Hex, 0.15)),
        ("slotted disk, triangles", mesh2([20, 20], [1.0; 3], CellShape::Tet, 0.0)),
    ];
    for (name, m) in &cases {
        let f = stream_flux(m, &|x, y| rotation(x, y));
        let a0 = start_2d(m, zalesak);
        for p in precisions(&ctx) {
            for scheme in [InterfaceScheme::Cicsam, InterfaceScheme::Hric] {
                // on triangles the scheme amplifies a perturbation of 1e-7 (the 32-bit rounding) to 2e-4 within 24
                // steps (see `triangles_amplify_rounding`): the 32-bit runs on them are shorter
                let steps = if p == Precision::F32 && name.contains("triangles") { 16 } else { 24 };
                compare(&format!("{name} {scheme:?}"), &ctx, p, m, &a0, settings(scheme, true), 1.0 / 60.0, steps, &|_| f.clone(), &pattern, false);
            }
        }
    }
}

#[test]
fn single_vortex_matches_cpu() {
    let Some(ctx) = device() else { return };
    let cases: Vec<(&str, FvMesh)> = vec![
        ("vortex, hex", mesh2([24, 24], [1.0; 3], CellShape::Hex, 0.0)),
        ("vortex, graded skewed hex", mesh2([22, 26], [2.0, 1.0, 1.0], CellShape::Hex, 0.18)),
        ("vortex, triangles", mesh2([18, 18], [1.0; 3], CellShape::Tet, 0.0)),
    ];
    for (name, m) in &cases {
        let a0 = start_2d(m, circle);
        let dt = 0.1;
        // the flux changes in time: the array is written every step
        let fluxes: Vec<Vec<f64>> = (0..24).map(|k| stream_flux(m, &|x, y| vortex(x, y, (k as f64 + 0.5) * dt))).collect();
        for p in precisions(&ctx) {
            let steps = if p == Precision::F32 && name.contains("triangles") { 8 } else { 24 };
            compare(name, &ctx, p, m, &a0, settings(InterfaceScheme::Cicsam, true), dt, steps, &|k| fluxes[k].clone(), &pattern, false);
        }
    }
}

fn translation_meshes() -> Vec<(&'static str, FvMesh)> {
    vec![
        ("hex", mesh3([12, 10, 8], [1.0; 3], CellShape::Hex, 0.0)),
        ("graded skewed hex", mesh3([11, 9, 8], [4.0, 1.0, 0.3], CellShape::Hex, 0.2)),
        ("tetrahedra", mesh3([6, 5, 5], [1.0; 3], CellShape::Tet, 0.0)),
        ("polyhedra", mesh3([5, 4, 4], [1.0; 3], CellShape::Poly, 0.0)),
    ]
}

#[test]
fn translating_step_with_inflow_matches_cpu() {
    let Some(ctx) = device() else { return };
    for (name, m) in &translation_meshes() {
        // a uniform velocity: divergence free on any mesh, inflow through three sides, outflow through the others
        let f = ops::flux_of(m, |_| [1.0, 0.35, 0.2]);
        let a0 = start_3d(m);
        for p in precisions(&ctx) {
            compare(&format!("{name} CICSAM"), &ctx, p, m, &a0, settings(InterfaceScheme::Cicsam, true), 0.05, 22, &|_| f.clone(), &pattern, false);
        }
    }
}

/// Over a ridge with crushed layers, whose cells have their gradient made of the values on their faces
/// (`FvMesh::crushed`).
#[test]
fn a_step_over_crushed_layers_matches_cpu() {
    let Some(ctx) = device() else { return };
    let m = crushed::Stack { layer: Some(1e-3), lean: 0.5, bump: 0.0, pushed: 0.1 }.over_a_ridge(0.25);
    let f = ops::flux_of(&m, |_| [1.0, 0.35, 0.0]);
    // water below a slope that goes through the layers on the ridge
    let a0 = start_2d(&m, |x| x[1] < 0.35 - 0.1 * x[0]);
    for p in precisions(&ctx) {
        // (a step takes the thirtieth part of a layer)
        compare("crushed layers on a ridge", &ctx, p, &m, &a0, settings(InterfaceScheme::Hric, true), 1e-4, 22, &|_| f.clone(), &pattern, false);
    }
}

#[test]
fn every_scheme_and_limiter_matches_cpu() {
    let Some(ctx) = device() else { return };
    let m = mesh3([9, 8, 7], [3.0, 1.0, 0.5], CellShape::Hex, 0.2);
    let f = ops::flux_of(&m, |_| [1.0, 0.35, 0.2]);
    let a0 = start_3d(&m);
    for p in precisions(&ctx) {
        for (scheme, limiter) in [(InterfaceScheme::Upwind, true), (InterfaceScheme::Hric, true), (InterfaceScheme::Hric, false), (InterfaceScheme::Cicsam, false), (InterfaceScheme::Cicsam, true)] {
            let tag = format!("{scheme:?} limiter {limiter}");
            let o = compare(&tag, &ctx, p, &m, &a0, settings(scheme, limiter), 0.05, 20, &|_| f.clone(), &pattern, false);
            if limiter {
                // the limiter keeps alpha in [0, 1] (to round-off of the precision: -8.8e-9 was measured in 32-bit
                // numbers on a 4070 Ti) and the unlimited schemes do not have to
                let eps = if matches!(p, Precision::F32) { 1e-6 } else { 1e-9 };
                assert!(o.lo > -eps && o.hi < 1.0 + eps, "{tag}: alpha in [{}, {}]", o.lo, o.hi);
            }
        }
    }
}

#[test]
fn divergent_flux_matches_cpu() {
    let Some(ctx) = device() else { return };
    for (name, m) in &translation_meshes() {
        // a velocity with a divergence (0.3), as a cavitating flow has: the u.grad(alpha) form
        let f = ops::flux_of(m, |x| [0.8 + 0.5 * (x[1] - 0.5), 0.6 * (0.5 - x[0]) + 0.2, 0.3 * (x[2] - 0.4)]);
        let a0 = start_3d(m);
        for p in precisions(&ctx) {
            compare(&format!("{name} divergent"), &ctx, p, m, &a0, settings(InterfaceScheme::Cicsam, true), 0.04, 20, &|_| f.clone(), &|_| 1, true);
        }
    }
}

#[test]
fn courant_numbers_and_the_free_surface_match_cpu() {
    let Some(ctx) = device() else { return };
    let meshes: Vec<(&str, FvMesh)> = translation_meshes().into_iter().chain([("2D", mesh2([20, 17], [2.0, 1.0, 1.0], CellShape::Hex, 0.15))]).collect();
    for (name, m) in &meshes {
        let f = if m.mesh.patch("zmin").is_some() { ops::flux_of(m, |x| [1.0 + x[1], 0.35 - x[0], 0.2]) } else { stream_flux(m, &|x, y| rotation(x, y)) };
        let a0 = if m.mesh.patch("zmin").is_some() { start_3d(m) } else { start_2d(m, zalesak) };
        for p in precisions(&ctx) {
            let dev = dev_for(&ctx, m, p);
            let fl = upload_faces(&dev, &f);
            let ga = GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &fl, AlphaSettings::default()).unwrap();
            for dt in [0.01, 0.37] {
                let want = alpha::cell_courant(m, &f, dt);
                let got = ga.cell_courant(&dev, dt).unwrap();
                let d = rel_diff(&got, &want);
                assert!(d < if p == Precision::F64 { 1e-14 } else { 1e-5 }, "{name} {p:?}: Courant numbers differ by {d:e}");
                let mx = ga.max_courant(&dev, dt).unwrap();
                let wmx = want.iter().cloned().fold(0.0, f64::max);
                assert!(rel(mx, wmx, wmx) < if p == Precision::F64 { 1e-14 } else { 1e-5 }, "{name} {p:?}: largest Courant number {mx} against {wmx}");
                let ic = ga.interface_courant(&dev, dt).unwrap();
                let wic = alpha::interface_courant(m, &a0, &f, dt);
                assert!(wic > 0.0, "the test has no interface");
                assert!(rel(ic, wic, wic) < if p == Precision::F64 { 1e-14 } else { 1e-5 }, "{name} {p:?}: interface Courant number {ic} against {wic}");
            }
            let got = ga.interface_cells(&dev).unwrap();
            let want = alpha::interface_cells(m, &a0);
            let wrong = got.iter().zip(&want).filter(|(g, w)| g != w).count();
            // in 32-bit numbers a value within rounding of 0.01 or 0.99 may be on the other side
            let allowed = if p == Precision::F64 { 0 } else { m.n_cells() / 100 };
            assert!(wrong <= allowed, "{name} {p:?}: {wrong} cells differ in being at the free surface");
            assert!(want.iter().any(|&b| b) && want.iter().any(|&b| !b));
        }
    }
}

#[test]
fn mixture_properties_match_cpu() {
    let Some(ctx) = device() else { return };
    let m = mesh3([8, 7, 6], [2.0, 1.0, 0.5], CellShape::Hex, 0.2);
    let mut a = start_3d(&m);
    // values outside [0, 1] are clamped by the mixture, and the boundary has all kinds
    a.cells[3] = -0.02;
    a.cells[5] = 1.03;
    a.boundary[2] = 1.1;
    let ph = Phases::sea_water_air();
    let nut: Vec<f64> = (0..m.n_cells()).map(|c| 1e-4 * (1.0 + (c % 7) as f64)).collect();
    let (ni, nf) = (m.n_internal(), m.mesh.n_faces());
    let rho_c: Vec<f64> = a.cells.iter().map(|&x| ph.rho(x)).collect();
    let mu_c: Vec<f64> = a.cells.iter().zip(&nut).zip(&rho_c).map(|((&x, n), r)| ph.mu(x) + r * n).collect();
    let mut rho_f = ops::interpolate(&m, &rho_c);
    let mut mu_f = ops::interpolate(&m, &mu_c);
    for f in ni..nf {
        rho_f[f] = ph.rho(a.boundary[f - ni]);
        mu_f[f] = ph.mu(a.boundary[f - ni]);
    }
    let flux = ops::flux_of(&m, |x| [1.0, 0.3 * x[1], 0.2]);
    let alpha_flux: Vec<f64> = flux.iter().enumerate().map(|(f, v)| v * (0.3 + 0.01 * (f % 11) as f64)).collect();
    let rho_flux: Vec<f64> = (0..nf).map(|f| ph.rho_air * flux[f] + (ph.rho_water - ph.rho_air) * alpha_flux[f]).collect();
    for p in precisions(&ctx) {
        let dev = dev_for(&ctx, &m, p);
        let field = dev.field_from(&a).unwrap();
        let (fl, af) = (upload_faces(&dev, &flux), upload_faces(&dev, &alpha_flux));
        let nut_d = dev.cell_scalar("nut").unwrap();
        nut_d.upload(&nut).unwrap();
        let mix = GpuMixture::new(&dev, &field, ph, Some(&nut_d)).unwrap().with_mass_flux(&dev, &fl, &af).unwrap();
        mix.update(&dev);
        let t = if p == Precision::F64 { 1e-14 } else { 1e-5 };
        for (what, got, want) in [
            ("rho", mix.rho.download().unwrap(), &rho_c),
            ("mu", mix.mu.download().unwrap(), &mu_c),
            ("rho face", mix.rho_face.download().unwrap(), &rho_f),
            ("mu face", mix.mu_face.download().unwrap(), &mu_f),
            ("mass flux", mix.rho_flux.as_ref().unwrap().download().unwrap(), &rho_flux),
        ] {
            let d = rel_diff(&got, want);
            assert!(d < t, "{p:?}: {what} differs by {d:e}");
        }
        // without the eddy viscosity
        let plain = GpuMixture::new(&dev, &field, ph, None).unwrap();
        plain.update(&dev);
        let mu_plain: Vec<f64> = a.cells.iter().map(|&x| ph.mu(x)).collect();
        assert!(rel_diff(&plain.mu.download().unwrap(), &mu_plain) < t);
    }
}

// ---- counts, controls, edge cases ------------------------------------------------------------------------------

#[test]
fn a_step_is_one_submission_and_one_readback() {
    let Some(ctx) = device() else { return };
    let m = mesh3([8, 7, 6], [1.0; 3], CellShape::Hex, 0.1);
    let f = ops::flux_of(&m, |_| [0.3, 0.1, 0.05]);
    let a0 = start_3d(&m);
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let dev = dev_for(&ctx, &m, p);
    let fl = upload_faces(&dev, &f);
    let mut ga = GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &fl, AlphaSettings::default()).unwrap();
    ga.prepare(&dev, 8, false).unwrap();
    // a Courant number of about 0.3 per step: forced sub-steps are exactly what was asked for
    let (dt, co) = (0.1, alpha::cell_courant(&m, &f, 0.1).into_iter().fold(0.0, f64::max));
    assert!(co < 0.9, "the test wants a Courant number below 1, not {co}");
    for n in [2usize, 3, 5] {
        gpu::reset_stats();
        let st = ga.advance_substeps(&dev, dt, n).unwrap();
        let g = gpu::stats();
        assert_eq!(st.sub_cycles, n);
        // 2 for the Courant numbers, 6 per sub-step, 2 for the statistics
        assert_eq!((g.submits, g.readbacks, g.dispatches, g.passes, g.writes), (1, 1, (2 + 6 * n + 2) as u64, 1, 1), "{n} sub-steps: {g}");
    }
    // the plain advance guesses the count of the last step: the second one is one submission as well
    let _ = ga.advance(&dev, dt).unwrap();
    gpu::reset_stats();
    let st = ga.advance(&dev, dt).unwrap();
    let g = gpu::stats();
    assert_eq!((g.submits, g.readbacks), (1, 1), "{st:?} {g}");
    // a Courant number that needs more sub-steps than asked for is made up in a further submission
    let st = ga.advance_substeps(&dev, 1.0, 2).unwrap();
    assert!(st.sub_cycles > 2, "the test wants a Courant number over 2: {st:?}");
    gpu::reset_stats();
    let st2 = ga.advance_substeps(&dev, 1.0, 2).unwrap();
    let g = gpu::stats();
    assert_eq!(st2.sub_cycles, st.sub_cycles);
    // the last step's count is not used when a count is asked for: 2 encoded, the rest in a second submission
    assert_eq!((g.submits, g.readbacks), (2, 2), "{g}");
    // upwind and the unlimited schemes have fewer kernels per sub-step
    for (scheme, limiter, per_step) in [(InterfaceScheme::Upwind, true, 4u64), (InterfaceScheme::Hric, false, 4), (InterfaceScheme::Cicsam, true, 6)] {
        ga.settings = settings(scheme, limiter);
        ga.prepare(&dev, 3, false).unwrap();
        gpu::reset_stats();
        ga.advance_substeps(&dev, dt, 3).unwrap();
        let g = gpu::stats();
        assert_eq!((g.submits, g.readbacks, g.dispatches), (1, 1, 4 + 3 * per_step), "{scheme:?} {limiter}: {g}");
    }
}

/// A caller with its own plan appends the transport to it and reads nothing between steps: four steps queued one
/// after another, the statistics read once at the end; and a plan that encoded too few sub-steps made up.
#[test]
fn chained_plans_without_readback() {
    let Some(ctx) = device() else { return };
    let m = mesh3([8, 7, 6], [1.0; 3], CellShape::Hex, 0.1);
    let f = ops::flux_of(&m, |_| [0.3, 0.1, 0.05]);
    let a0 = start_3d(&m);
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let dev = dev_for(&ctx, &m, p);
    let fl = upload_faces(&dev, &f);
    let mut ga = GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &fl, AlphaSettings::default()).unwrap();
    let mut cpu = a0.clone();
    let dt = 0.1;
    // four steps of three sub-steps in four submissions, no wait, no read-back
    let plan = ga.plan_advance(&dev, 3, false).unwrap();
    gpu::reset_stats();
    let mut want = None;
    for _ in 0..4 {
        ga.write_control(dt, 3, false);
        dev.run(&plan);
        want = Some(alpha::advance_substeps(&m, &mut cpu, &f, dt, &AlphaSettings::default(), 3));
    }
    let g = gpu::stats();
    assert_eq!((g.submits, g.readbacks), (4, 0), "{g}");
    let (want_flux, want) = want.unwrap();
    let st = ga.read_stats(&dev).unwrap();
    assert_eq!(st.sub_cycles, want.sub_cycles);
    assert!((st.volume - want.volume).abs() < 1e-5 * m.mesh.cell_volumes().iter().sum::<f64>() + 1e-12 && (st.boundary_outflow - want.boundary_outflow).abs() < 1e-5);
    assert!(rel_diff(&ga.alpha.cells.download().unwrap(), &cpu.cells) < tol(p));
    assert!(rel_diff(&ga.alpha_flux.download().unwrap(), &want_flux) < tol(p));
    // a plan of one sub-step where the Courant number needs more: the statistics say how many, the rest follows
    let short = ga.plan_advance(&dev, 1, false).unwrap();
    ga.write_control(1.0, 0, false);
    dev.run(&short);
    let st = ga.read_stats(&dev).unwrap();
    assert!(st.sub_cycles >= 2, "{st:?}");
    dev.run(&ga.plan_substeps(&dev, 1, st.sub_cycles, false).unwrap());
    let (_, want) = alpha::advance_substeps(&m, &mut cpu, &f, 1.0, &AlphaSettings::default(), 0);
    assert_eq!(st.sub_cycles, want.sub_cycles);
    assert!(rel_diff(&ga.alpha.cells.download().unwrap(), &cpu.cells) < tol(p));
}

#[test]
fn a_guess_too_high_changes_nothing() {
    let Some(ctx) = device() else { return };
    let m = mesh2([20, 20], [1.0; 3], CellShape::Hex, 0.0);
    let f = stream_flux(&m, &|x, y| rotation(x, y));
    let a0 = start_2d(&m, zalesak);
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let dev = dev_for(&ctx, &m, p);
    let fl = upload_faces(&dev, &f);
    let mut ga = GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &fl, AlphaSettings::default()).unwrap();
    let mut cpu = a0.clone();
    // a big step (many sub-steps), then small ones: the guess of the small ones is too high
    for (k, dt) in [0.05, 0.004, 0.004, 0.05, 0.002].into_iter().enumerate() {
        let (_, want) = alpha::advance(&m, &mut cpu, &f, dt, &AlphaSettings::default());
        let got = ga.advance(&dev, dt).unwrap();
        assert_eq!(got.sub_cycles, want.sub_cycles, "step {k}");
        assert!(rel_diff(&ga.alpha.cells.download().unwrap(), &cpu.cells) < tol(p), "step {k}");
    }
}

#[test]
fn caps_zero_flux_and_changing_the_scheme() {
    let Some(ctx) = device() else { return };
    let m = mesh3([8, 7, 6], [1.0; 3], CellShape::Hex, 0.1);
    let a0 = start_3d(&m);
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let dev = dev_for(&ctx, &m, p);
    let f = ops::flux_of(&m, |_| [1.0, 0.35, 0.2]);
    let fl = upload_faces(&dev, &f);
    let mut ga = GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &fl, AlphaSettings::default()).unwrap();
    let mut cpu = a0.clone();
    // the cap on the sub-cycles, and a scheme that changes from call to call
    let steps: [(InterfaceScheme, bool, usize, f64, usize); 5] = [
        (InterfaceScheme::Cicsam, true, 50, 0.05, 1),
        (InterfaceScheme::Cicsam, true, 3, 0.2, 1),
        (InterfaceScheme::Hric, true, 50, 0.05, 4),
        (InterfaceScheme::Upwind, true, 50, 0.05, 1),
        (InterfaceScheme::Cicsam, false, 6, 0.2, 9),
    ];
    for (k, (scheme, limiter, cap, dt, sub)) in steps.into_iter().enumerate() {
        let s = AlphaSettings { scheme, limiter, max_sub_cycles: cap, ..Default::default() };
        ga.settings = s;
        let (_, want) = alpha::advance_substeps(&m, &mut cpu, &f, dt, &s, sub);
        let got = ga.advance_substeps(&dev, dt, sub).unwrap();
        assert_eq!(got.sub_cycles, want.sub_cycles, "step {k} {scheme:?}");
        let d = rel_diff(&ga.alpha.cells.download().unwrap(), &cpu.cells);
        assert!(d < tol(p), "step {k} {scheme:?}: alpha differs by {d:e}");
    }
    // no flux: nothing moves, one sub-step, Courant number zero
    fl.upload(&vec![0.0; m.mesh.n_faces()]).unwrap();
    ga.settings = AlphaSettings::default();
    let before = ga.alpha.cells.download().unwrap();
    let st = ga.advance(&dev, 0.1).unwrap();
    assert_eq!((st.sub_cycles, st.courant, st.boundary_outflow), (1, 0.0, 0.0));
    assert_eq!(ga.alpha.cells.download().unwrap(), before);
    assert!(ga.alpha_flux.download().unwrap().iter().all(|&x| x == 0.0));
}

#[test]
fn grids_of_workgroups_and_small_meshes() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    // one cell, and a mesh whose reductions need grids of workgroups (the dispatches are cut at 2 groups of 256)
    for (name, m) in [("one cell", mesh3([1, 1, 1], [1.0; 3], CellShape::Hex, 0.0)), ("a grid of workgroups", mesh3([14, 12, 10], [1.0; 3], CellShape::Hex, 0.1))] {
        let f = ops::flux_of(&m, |_| [1.0, 0.35, 0.2]);
        let a0 = start_3d(&m);
        let mut dev = dev_for(&ctx, &m, p);
        dev.max_groups = 2;
        let fl = upload_faces(&dev, &f);
        let mut ga = GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &fl, AlphaSettings::default()).unwrap();
        let mut cpu = a0.clone();
        for k in 0..6 {
            let (_, want) = alpha::advance_substeps(&m, &mut cpu, &f, 0.05, &AlphaSettings::default(), pattern(k));
            let got = ga.advance_substeps(&dev, 0.05, pattern(k)).unwrap();
            assert_eq!(got.sub_cycles, want.sub_cycles, "{name}");
            assert!(rel_diff(&ga.alpha.cells.download().unwrap(), &cpu.cells) < tol(p), "{name} step {k}");
            assert!((got.volume - want.volume).abs() < 1e-5 * m.mesh.cell_volumes().iter().sum::<f64>().max(1e-3) + tol(p));
        }
        let ic = ga.interface_courant(&dev, 0.05).unwrap();
        let wic = alpha::interface_courant(&m, &cpu, &f, 0.05);
        assert!((ic - wic).abs() <= 1e-5 * wic.max(1e-3), "{name}: {ic} against {wic}");
    }
}

#[test]
fn refuses_what_does_not_fit() {
    let Some(ctx) = device() else { return };
    let m = mesh3([4, 4, 4], [1.0; 3], CellShape::Hex, 0.0);
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let dev = dev_for(&ctx, &m, p);
    let a0 = start_3d(&m);
    let good = dev.face_scalar("flux").unwrap();
    let short = dev.cell_scalar("short").unwrap();
    assert!(GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &short, AlphaSettings::default()).is_err());
    let other = mesh3([3, 3, 3], [1.0; 3], CellShape::Hex, 0.0);
    let dev2 = dev_for(&ctx, &other, p);
    assert!(GpuAlpha::new(&dev, dev2.field_from(&start_3d(&other)).unwrap(), &good, AlphaSettings::default()).is_err());
    assert!(GpuAlpha::new(&dev, dev.field_from(&a0).unwrap(), &good, AlphaSettings::default()).is_ok());
}

/// Every kind of condition on the patches of alpha, each carrying flow in or out: a fixed inflow value, a given
/// gradient (the boundary value is the cell's plus the gradient times the distance, clamped to [0, 1] for the flux)
/// on an inflow patch and on an outflow patch, and zero gradient on an inflow patch.
#[test]
fn every_condition_on_inflow_and_outflow_patches_matches_cpu() {
    let Some(ctx) = device() else { return };
    for (name, m) in &translation_meshes() {
        let mut a0 = start_3d(m);
        a0.set_bc(m, "ymax", Bc::Gradient(0.6));
        a0.set_bc(m, "xmax", Bc::Gradient(-0.3));
        a0.set_bc(m, "zmin", Bc::ZeroGradient);
        a0.update_boundary(m, None);
        // inflow through xmin (fixed), ymax (gradient), zmin (zero gradient); outflow through xmax (gradient)
        let f = ops::flux_of(m, |_| [0.9, -0.4, 0.3]);
        for p in precisions(&ctx) {
            compare(&format!("{name} conditions"), &ctx, p, m, &a0, settings(InterfaceScheme::Cicsam, true), 0.05, 20, &|_| f.clone(), &pattern, false);
            compare(&format!("{name} conditions HRIC"), &ctx, p, m, &a0, settings(InterfaceScheme::Hric, true), 0.05, 12, &|_| f.clone(), &|_| 2, false);
        }
    }
}

/// The transport on the flux array of the flow solver on the device (`GpuSimple::flux`): a blob carried round a
/// lid-driven cavity while the flow iterates, the flux array changing under it between steps, against the CPU
/// with a copy of the flux made at each step.
#[test]
fn transports_on_the_flow_solvers_flux() {
    let Some(ctx) = device() else { return };
    let n = 16;
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    let s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap();
    let a0 = start_2d(&s.m, |x| (x[0] - 0.5).powi(2) + (x[1] - 0.7).powi(2) < 0.04);
    for p in precisions(&ctx) {
        let mut g = GpuSimple::new(&ctx, &s, p).unwrap();
        for _ in 0..10 {
            g.iterate();
        }
        let mut ga = GpuAlpha::new(&g.dev, g.dev.field_from(&a0).unwrap(), &g.flux, AlphaSettings::default()).unwrap();
        let mut cpu = a0.clone();
        let mut worst = 0.0f64;
        for k in 0..12 {
            g.iterate();
            // the flux of this moment, as the CPU sees it
            let f = g.face_flux().unwrap();
            let (_, want) = alpha::advance_substeps(&s.m, &mut cpu, &f, 0.1, &AlphaSettings::default(), if k % 2 == 0 { 2 } else { 0 });
            let got = ga.advance_substeps(&g.dev, 0.1, if k % 2 == 0 { 2 } else { 0 }).unwrap();
            assert_eq!(got.sub_cycles, want.sub_cycles, "{p:?} step {k}");
            worst = worst.max(rel_diff(&ga.alpha.cells.download().unwrap(), &cpu.cells));
        }
        println!("cavity flux {p:?}: alpha differs from the CPU's by {worst:.2e} after 12 steps on the solver's own flux array");
        assert!(worst < tol(p), "{p:?}: {worst:e}");
        // it moved
        assert!(rel_diff(&ga.alpha.cells.download().unwrap(), &a0.cells) > 1e-2);
    }
}

/// The baseline of the 32-bit tolerance: how much the CPU's own answer moves when the start is changed by
/// 1e-7 (what 32-bit rounding does to it). On hexahedra it stays at that size; on triangles the compressive
/// scheme amplifies it to 1e-4 within a few dozen steps (the cells are small and skinny: tens of sub-steps per
/// step), so the 32-bit device cannot agree with the 64-bit CPU better than that there, and the tests compare
/// shorter runs on triangles.
#[test]
fn triangles_amplify_rounding() {
    let mut worst = [[0.0f64; 2]; 2];
    for (i, (shape, n)) in [(CellShape::Hex, 28), (CellShape::Tet, 20)].into_iter().enumerate() {
        let m = mesh2([n, n], [1.0; 3], shape, 0.0);
        // the slotted disk: 24 steps; the vortex: 14 steps
        for (j, (name, steps)) in [("disk", 24usize), ("vortex", 14)].into_iter().enumerate() {
            let a = start_2d(&m, if name == "disk" { zalesak } else { circle });
            let mut b = a.clone();
            for (k, x) in b.cells.iter_mut().enumerate() {
                if *x > 0.0 && *x < 1.0 {
                    *x += 1e-7 * (((k * 7919) % 13) as f64 / 13.0 - 0.5);
                }
            }
            let (mut a, mut b) = (a, b);
            for k in 0..steps {
                let f = if name == "disk" { stream_flux(&m, &|x, y| rotation(x, y)) } else { stream_flux(&m, &|x, y| vortex(x, y, (k as f64 + 0.5) * 0.1)) };
                let dt = if name == "disk" { 1.0 / 60.0 } else { 0.1 };
                alpha::advance_substeps(&m, &mut a, &f, dt, &AlphaSettings::default(), 0);
                alpha::advance_substeps(&m, &mut b, &f, dt, &AlphaSettings::default(), 0);
                worst[i][j] = worst[i][j].max(a.cells.iter().zip(&b.cells).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max));
            }
        }
    }
    println!("a start perturbed by 1e-7 moves the CPU's slotted disk by {:.1e} on hexahedra and {:.1e} on triangles, the vortex by {:.1e} and {:.1e}", worst[0][0], worst[1][0], worst[0][1], worst[1][1]);
    for j in 0..2 {
        assert!(worst[0][j] < 1e-6, "hexahedra: {:e}", worst[0][j]);
        assert!(worst[1][j] > 20.0 * worst[0][j], "triangles: {:e}", worst[1][j]);
    }
}
