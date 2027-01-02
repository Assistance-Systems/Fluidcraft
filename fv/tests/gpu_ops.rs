//! The device operators against the CPU's: gradients, the limiter, face interpolation, every
//! convection scheme, the Laplacian with the non-orthogonal correction, divergence, the time
//! term, sources, relaxation, boundary values, and scalar transport end to end, on a uniform, a
//! graded and skewed hexahedral mesh, a tetrahedral one, a polyhedral one and a 2D mesh with
//! empty patches, in 64-bit numbers (1e-10 relative) and 32-bit numbers (1e-4). Skipped (with a
//! message) where there is no adapter; on a machine without a GPU run them on a software Vulkan
//! device with `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_ops`.
#![cfg(feature = "gpu")]
#![allow(clippy::needless_range_loop)]

#[path = "common/crushed.rs"]
mod crushed;
#[path = "common/thin_layers.rs"]
mod thin_layers;

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, Kernels, Precision, Transport, TransportOptions};
use fluidcraft_fv::grad;
use fluidcraft_fv::ops::{self, Convection, TimeScheme};
use fluidcraft_fv::solve::{self, Controls};
use fluidcraft_fv::{FvMesh, LduMatrix, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::periodic::{couple, PeriodicKind, PeriodicSpec};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

// ---- the device, the meshes, the fields ------------------------------------------------------------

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

/// 1e-10 relative in 64-bit numbers, 1e-4 in 32.
fn tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-10,
        Precision::F32 => 1e-4,
    }
}

fn mesh(n: [usize; 3], grading: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], [1.0, 1.0, 1.0]).grading(grading).shape(shape).distort(distort).build().unwrap())
}

/// Thin layers of cells of `shape` that lie over a hill, each 1.4 times as thick as the one under it.
fn hill(shape: CellShape) -> FvMesh {
    let mut mesh = BlockMesh::new([8, 7, 6], [0.0; 3], [1.0, 1.0, 1.0]).shape(shape).build().unwrap();
    let points = mesh.points().iter().map(|&[x, y, z]| {
        let layer = 4e-3 * (1.4f64.powf(6.0 * z) - 1.0) / 0.4;
        [x, y, 0.15 * (std::f64::consts::PI * x).sin() * (0.5 + y).sin() + layer]
    });
    let points = points.collect();
    mesh.set_points(points);
    FvMesh::new(mesh)
}

/// The meshes of the tests: uniform, graded and skewed hexahedra, tetrahedra, polyhedra, a 2D mesh
/// with empty front and back, the skewed mesh declared poor (so that the limited
/// non-orthogonal correction and the limited gradient are exercised), and thin layers that bend, which convection has slopes and
/// ways of its own for: boxes and prisms, and the prisms declared poor.
fn meshes() -> Vec<(&'static str, FvMesh)> {
    let mut poor = mesh([8, 7, 6], [3.0, 1.0, 0.5], CellShape::Hex, 0.3);
    poor.poor = true;
    let mut poor_layers = hill(CellShape::Prism);
    poor_layers.poor = true;
    vec![
        ("uniform hex", mesh([8, 7, 6], [1.0; 3], CellShape::Hex, 0.0)),
        ("graded skewed hex", mesh([9, 7, 6], [6.0, 1.0, 0.25], CellShape::Hex, 0.2)),
        ("tetrahedra", mesh([4, 4, 3], [1.0; 3], CellShape::Tet, 0.0)),
        ("polyhedra", mesh([4, 4, 3], [1.0; 3], CellShape::Poly, 0.0)),
        ("2D with empty patches", FvMesh::new(BlockMesh::new_2d(9, 7, [0.0, 0.0], [1.0, 0.8], 0.1).grading([2.0, 1.0, 1.0]).distort(0.15).build().unwrap())),
        ("poor skewed hex", poor),
        ("flat tetrahedra", FvMesh::new(BlockMesh::new([5, 5, 6], [0.0; 3], [1.0, 1.0, 0.3]).shape(CellShape::Tet).build().unwrap())),
        ("layers of boxes", hill(CellShape::Hex)),
        ("layers of prisms", hill(CellShape::Prism)),
        ("poor layers", poor_layers),
    ]
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

/// The operators of `m` in precision `p`, the compiled kernels shared between meshes.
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

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}

/// Smooth with a rough part, so that the limiters have something to do.
fn rough(x: V3) -> f64 {
    exact3(x) + 0.4 * (11.0 * x[0]).sin() * (9.0 * x[1] + 1.0).cos()
}

/// A field of `value` at the cell centres with a mix of conditions: fixed values on some sides, zero
/// gradient and given gradients on others (the boundary values of those from the cell values and
/// their gradient, as the solver does); empty patches stay empty.
fn mixed_field(m: &FvMesh, value: impl Fn(V3) -> f64) -> ScalarField {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::ZeroGradient);
    let cc = m.mesh.cell_centres();
    phi.cells = (0..m.n_cells()).map(|c| value(cc[c])).collect();
    let has = |n: &str| m.mesh.patch(n).is_some();
    if has("xmin") {
        phi.set_patch(m, "xmin", |x| 0.3 + exact3(x));
    }
    if has("ymax") {
        phi.set_patch(m, "ymax", |x| 1.1 - 0.5 * x[0]);
    }
    if has("xmax") {
        phi.set_bc(m, "xmax", Bc::ZeroGradient);
    }
    if has("ymin") {
        phi.set_bc(m, "ymin", Bc::Gradient(0.7));
    }
    if has("zmin") {
        phi.set_bc(m, "zmin", Bc::ZeroGradient);
    }
    if has("zmax") {
        phi.set_bc(m, "zmax", Bc::Gradient(-0.4));
    }
    let g = grad::least_squares(m, &phi);
    phi.update_boundary(m, Some(&g));
    phi
}

/// A smooth velocity with inflow and outflow on every side of the box.
fn velocity(x: V3) -> V3 {
    [0.8 + 0.5 * (x[1] - 0.5), 0.6 * (0.5 - x[0]) + 0.2, 0.3 * (x[2] - 0.4)]
}

fn flux(m: &FvMesh) -> Vec<f64> {
    ops::flux_of(m, velocity)
}

/// A varying positive diffusivity on the faces.
fn gamma(m: &FvMesh) -> Vec<f64> {
    let fc = m.mesh.face_centres();
    (0..m.mesh.n_faces()).map(|f| 0.05 + 0.04 * (3.0 * fc[f][0] + fc[f][1]).sin() * (2.0 * fc[f][2]).cos()).collect()
}

// ---- comparison ------------------------------------------------------------------------------------

/// The largest difference relative to the largest entry of the reference.
fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

fn flat(v: &[V3]) -> Vec<f64> {
    v.iter().flat_map(|a| a.iter().copied()).collect()
}

/// Compare the vectors `g` with the reference `r`.
fn check_vectors(g: &[V3], r: &[V3], tol: f64, tag: &str) {
    let d = rel_diff(&flat(g), &flat(r));
    assert!(d < tol, "{tag}: differ by {d:e}");
}

fn check(g: &[f64], r: &[f64], tol: f64, tag: &str) {
    let d = rel_diff(g, r);
    assert!(d < tol, "{tag}: differ by {d:e}");
}

/// The matrices compared entry by entry, each array relative to its own largest entry but to at least
/// a hundredth of the matrix's (an array of round-off noise is not compared with itself).
fn check_matrix(g: &LduMatrix, r: &LduMatrix, tol: f64, tag: &str) {
    let scale = r.diag.iter().chain(&r.upper).chain(&r.lower).map(|v| v.abs()).fold(1e-300, f64::max);
    for (name, a, b) in [("diag", &g.diag, &r.diag), ("upper", &g.upper, &r.upper), ("lower", &g.lower, &r.lower), ("source", &g.source, &r.source)] {
        assert_eq!(a.len(), b.len());
        let d = a.iter().zip(b.iter()).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        let m = b.iter().map(|v| v.abs()).fold(0.0, f64::max).max(0.01 * scale);
        assert!(d / m < tol, "{tag}: {name} differs by {:e} (relative to {m:e})", d / m);
    }
}

// ---- helpers for running ---------------------------------------------------------------------------

fn upload_vectors(d: &FvDevice, v: &[V3]) -> gpu::GpuArray {
    let a = d.cell_vector("v").unwrap();
    a.upload_vectors(v).unwrap();
    a
}

fn upload_faces(d: &FvDevice, v: &[f64]) -> gpu::GpuArray {
    let a = d.face_scalar("f").unwrap();
    a.upload(v).unwrap();
    a
}

fn upload_cells(d: &FvDevice, v: &[f64]) -> gpu::GpuArray {
    let a = d.cell_scalar("c").unwrap();
    a.upload(v).unwrap();
    a
}

// ---- gradients and the limiter -----------------------------------------------------------------------

#[test]
fn gradients_and_limiter_match_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            for (label, f) in [("smooth", exact3 as fn(V3) -> f64), ("rough", rough as fn(V3) -> f64)] {
                let phi = mixed_field(&m, f);
                let gp = d.field_from(&phi).unwrap();
                let out = d.cell_vector("g").unwrap();
                let tag = format!("{name} {label} {p:?}");
                let t = tol(p);

                d.exec(|pl| d.grad_least_squares(pl, &gp, &out)).unwrap();
                let ls = grad::least_squares(&m, &phi);
                check_vectors(&out.download_vectors().unwrap(), &ls, t, &format!("{tag}: least squares"));

                d.exec(|pl| d.grad_green_gauss(pl, &gp, &out)).unwrap();
                check_vectors(&out.download_vectors().unwrap(), &grad::green_gauss(&m, &phi), t, &format!("{tag}: Green-Gauss"));

                // the limiter acts on a gradient: the least-squares one, uploaded from the CPU so that both
                // limit the same numbers
                let g_in = upload_vectors(&d, &ls);
                let lim = d.cell_vector("lim").unwrap();
                d.exec(|pl| d.barth_jespersen(pl, &gp, &g_in, &lim)).unwrap();
                let bj = grad::barth_jespersen(&m, &phi, &ls);
                let got = lim.download_vectors().unwrap();
                check_vectors(&got, &bj, t, &format!("{tag}: Barth-Jespersen"));
                if label == "rough" {
                    // the limiter really limited something
                    let cut = (0..m.n_cells()).filter(|&c| (0..3).any(|k| (bj[c][k] - ls[c][k]).abs() > 1e-6 * (ls[c][k].abs() + 1e-3))).count();
                    assert!(cut > 0, "{tag}: the limiter did not act");
                }

                // cell_limited: the limited gradient on a poor mesh, the gradient itself otherwise
                d.exec(|pl| d.cell_limited(pl, &gp, &g_in, &lim)).unwrap();
                check_vectors(&lim.download_vectors().unwrap(), &grad::cell_limited(&m, &phi, &ls), t, &format!("{tag}: cell_limited (poor {})", m.poor));
            }
        }
    }
}

/// The gradients that convection takes (`grad::for_convection`), scheme by scheme, and limited or not everywhere: on a mesh with cells
/// of thin wall layers that overreach and bend at the bends of the wall, on one without any, and on layers over a hill.
#[test]
fn the_gradient_of_the_convection_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let layers = meshes().into_iter().filter(|(name, _)| name.contains("layers") || name.contains("flat"));
        for (name, m) in [("ridge", thin_layers::mesh(1e-3, true)), ("flat floor", thin_layers::mesh(1e-3, false))].into_iter().chain(layers) {
            let d = dev_for(&ctx, &m, p);
            let bent = (0..m.n_cells()).filter(|&c| m.in_bent_layer(c)).count();
            assert_eq!(bent > 0, !name.contains("flat"), "{name}: {bent} cells in layers that bend");
            assert_eq!((d.geom.has(gpu::mark::LAYER), d.geom.layers.is_some()), (bent > 0, bent > 0), "{name}");
            assert_eq!(d.geom.has(gpu::mark::OVERREACHES), m.overreaching().is_some(), "{name}");
            let mut phi = ScalarField::uniform(&m, "u", 0.0, Bc::ZeroGradient);
            for (c, v) in phi.cells.iter_mut().enumerate() {
                *v = rough(m.mesh.cell_centres()[c]);
            }
            phi.update_boundary(&m, None);
            let ls = grad::least_squares(&m, &phi);
            let (gp, g_in, out) = (d.field_from(&phi).unwrap(), upload_vectors(&d, &ls), d.cell_vector("lim").unwrap());
            let mut limited = 0;
            for scheme in [Convection::Upwind, Convection::LinearUpwind, Convection::Central, Convection::LimitedLinear, Convection::BoundedCentral, Convection::Hybrid] {
                d.exec(|pl| d.for_convection(pl, &gp, &g_in, scheme, &out)).unwrap();
                let cpu = grad::for_convection(&m, &phi, &ls, scheme);
                check_vectors(&out.download_vectors().unwrap(), &cpu, tol(p), &format!("{name} {scheme:?} {p:?}"));
                let cut = (0..m.n_cells()).filter(|&c| cpu[c] != ls[c] && !m.in_bent_layer(c)).count();
                assert!(cut == 0 || m.poor || matches!(scheme, Convection::LinearUpwind | Convection::Hybrid), "{name} {scheme:?}: {cut} cells limited");
                limited += cut;
                assert!((0..m.n_cells()).filter(|&c| m.in_bent_layer(c)).any(|c| cpu[c] != ls[c]) == (bent > 0), "{name} {scheme:?}: slopes of the layers");
            }
            assert!(limited > 0 || !["flat tetrahedra", "poor layers"].contains(&name), "{name}: the limiter did not act");
            d.exec(|pl| d.limited_for_convection(pl, &gp, &g_in, &out)).unwrap();
            check_vectors(&out.download_vectors().unwrap(), &grad::limited_for_convection(&m, &phi, &ls), tol(p), &format!("{name} limited {p:?}"));
            let mut own = false;
            d.exec(|pl| d.unlimited_for_convection(pl, &gp, &g_in, &out).map(|made| own = made)).unwrap();
            let cpu = grad::unlimited_for_convection(&m, &phi, &ls);
            assert_eq!((own, cpu.is_some()), (bent > 0, bent > 0), "{name}");
            if let Some(cpu) = cpu {
                check_vectors(&out.download_vectors().unwrap(), &cpu, tol(p), &format!("{name} not limited {p:?}"));
            }
        }
    }
}

/// A linear field has its exact gradient from the least-squares kernel on every mesh (the
/// kernel's own correctness, not only agreement with the CPU).
#[test]
fn least_squares_is_exact_for_linear_fields() {
    let Some(ctx) = device() else { return };
    let lin = |x: V3| 1.0 + 2.0 * x[0] - 3.0 * x[1] + 0.5 * x[2];
    for p in precisions(&ctx) {
        for (name, m) in meshes().into_iter().filter(|(n, _)| !n.contains("2D")) {
            let d = dev_for(&ctx, &m, p);
            let mut phi = ScalarField::uniform(&m, "lin", 0.0, Bc::Fixed);
            phi.fix_all(&m, lin);
            let cc = m.mesh.cell_centres();
            phi.cells = (0..m.n_cells()).map(|c| lin(cc[c])).collect();
            let gp = d.field_from(&phi).unwrap();
            let out = d.cell_vector("g").unwrap();
            d.exec(|pl| d.grad_least_squares(pl, &gp, &out)).unwrap();
            // where a thin layer ends on a side only the way straight to the side counts (`FvMesh::delta`), and no slope there is exact
            let mut straight = vec![true; m.n_cells()];
            for (f, (d, x)) in m.delta.iter().zip(m.mesh.face_centres()).enumerate().skip(m.n_internal()) {
                let c = m.mesh.owner()[f];
                straight[c] &= (0..3).all(|i| (x[i] - cc[c][i] - d[i]).abs() < 1e-12);
            }
            assert!(straight.iter().filter(|&&s| s).count() * 2 > straight.len(), "{name}");
            for (c, g) in out.download_vectors().unwrap().iter().enumerate().filter(|(c, _)| straight[*c]) {
                let e = (g[0] - 2.0).abs().max((g[1] + 3.0).abs()).max((g[2] - 0.5).abs());
                assert!(e < 20.0 * tol(p), "{name} {p:?} cell {c}: {g:?}");
            }
        }
    }
}

/// The least-squares geometry kept on the device (`lsq_kept`, the default) gives the CPU's gradient on every mesh, as making the
/// matrix of every cell in every gradient does; the second gradient after the boundary update, which makes only the
/// cells with a boundary face again, is the full gradient; a field with other empty patches than the mesh is served by
/// the kernel that makes the matrix itself, and gets the CPU's gradient too.
#[test]
fn kept_least_squares_geometry() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let mut d = dev_for(&ctx, &m, p);
            d.attach_topology(&m);
            let t = tol(p);
            let tag = format!("{name} {p:?}");
            // on by default in 64-bit numbers only (see `FvDevice::lsq_kept`)
            assert_eq!(d.lsq_kept, p == Precision::F64, "{tag}");
            d.lsq_kept = true;
            let phi = mixed_field(&m, rough);
            let gp = d.field_from(&phi).unwrap();
            let out = d.cell_vector("g").unwrap();
            let cpu = grad::least_squares(&m, &phi);

            gpu::reset_kernel_stats();
            d.exec(|pl| d.grad_least_squares(pl, &gp, &out)).unwrap();
            let used: Vec<_> = gpu::kernel_stats().into_iter().map(|(n, s)| (n, s.dispatches)).filter(|(n, _)| n.starts_with("k_grad")).collect();
            assert_eq!(used, vec![("k_grad_lsi", 1)], "{tag}: the kept matrices are used");
            let kept = out.download_vectors().unwrap();
            check_vectors(&kept, &cpu, t, &format!("{tag}: kept"));
            // made again in place (a mesh whose geometry changed): the plan made before still works, with the same numbers
            let mut plan = gpu::Plan::new();
            d.grad_least_squares(&mut plan, &gp, &out).unwrap();
            d.refresh_geometry().unwrap();
            d.run(&plan);
            d.wait();
            check_vectors(&out.download_vectors().unwrap(), &kept, t * 1e-3, &format!("{tag}: after refresh_geometry"));

            d.lsq_kept = false;
            gpu::reset_kernel_stats();
            d.exec(|pl| d.grad_least_squares(pl, &gp, &out)).unwrap();
            let used: Vec<_> = gpu::kernel_stats().into_iter().map(|(n, s)| (n, s.dispatches)).filter(|(n, _)| n.starts_with("k_grad")).collect();
            assert_eq!(used, vec![("k_grad_ls", 1)], "{tag}: the matrices made in the gradient");
            check_vectors(&out.download_vectors().unwrap(), &cpu, t, &format!("{tag}: made in the gradient"));
            d.lsq_kept = true;

            // the second gradient: the cells change, the first gradient updates the boundary values, the cells of the boundary
            // are made again (the CPU solver's sequence)
            let mut moved = phi.clone();
            for (c, v) in moved.cells.iter_mut().enumerate() {
                *v += 0.05 * ((c % 7) as f64 - 3.0);
            }
            let gm = d.field_from(&moved).unwrap();
            let first = grad::least_squares(&m, &moved);
            moved.update_boundary(&m, Some(&first));
            let want = grad::least_squares(&m, &moved);
            let again = d.cell_vector("again").unwrap();
            d.exec(|pl| {
                d.grad_least_squares(pl, &gm, &again)?;
                d.update_boundary(pl, &gm, Some(&again))?;
                d.grad_least_squares_again(pl, &gm, &again)
            })
            .unwrap();
            check_vectors(&again.download_vectors().unwrap(), &want, t, &format!("{tag}: the gradient again"));
            let full = d.cell_vector("full").unwrap();
            d.exec(|pl| d.grad_least_squares(pl, &gm, &full)).unwrap();
            check_vectors(&again.download_vectors().unwrap(), &full.download_vectors().unwrap(), t, &format!("{tag}: the gradient again against the full one"));

            // another empty patch in the field than the mesh has: the matrix of the cells at it is another one, which the kept
            // geometry (the mesh's) does not have
            if m.mesh.patch("zmin").is_some() {
                let mut other = phi.clone();
                other.set_bc(&m, "zmin", Bc::Empty);
                let go = d.field_from(&other).unwrap();
                gpu::reset_kernel_stats();
                d.exec(|pl| d.grad_least_squares(pl, &go, &out)).unwrap();
                let used: Vec<_> = gpu::kernel_stats().into_iter().map(|(n, s)| (n, s.dispatches)).filter(|(n, _)| n.starts_with("k_grad")).collect();
                assert_eq!(used, vec![("k_grad_ls", 1)], "{tag}: a field with other empty patches");
                check_vectors(&out.download_vectors().unwrap(), &grad::least_squares(&m, &other), t, &format!("{tag}: other empty patches"));
            }
        }
    }
}

/// In the cells of crushed layers at a fold of the wall the gradient is made another way (`FvMesh::crushed`), and the
/// device does the same: with the kept matrices, without them, and where only the cells of the boundary are made again.
#[test]
fn the_gradient_over_a_fold_of_crushed_layers_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        // Single precision keeps a value to about 6e-8 of itself. Over a layer of 0.1 mm that alone moves the slope by 2e-4 of
        // the largest one, past the tolerance, so there the layers are 1 mm: crushed too, under cells of 110 mm.
        let layer = if p == Precision::F32 { 1e-3 } else { 1e-4 };
        let m = crushed::Stack { layer: Some(layer), lean: 0.5, bump: 0.0, pushed: 0.1 }.over_a_ridge(0.25);
        let mut phi = mixed_field(&m, rough);
        let first = grad::least_squares(&m, &phi);
        let before = phi.clone();
        phi.update_boundary(&m, Some(&first));
        let then = grad::least_squares(&m, &phi);
        for kept in [true, false] {
            let mut d = dev_for(&ctx, &m, p);
            d.attach_topology(&m);
            d.lsq_kept = kept;
            assert!(d.geom.by_faces.as_ref().is_some_and(|l| l.len == crushed::CELLS[0] * crushed::LAYERS));
            let (gp, out) = (d.field_from(&before).unwrap(), d.cell_vector("g").unwrap());
            d.exec(|pl| d.grad_least_squares(pl, &gp, &out)).unwrap();
            check_vectors(&out.download_vectors().unwrap(), &first, tol(p), &format!("{p:?}, kept {kept}"));
            d.exec(|pl| {
                d.update_boundary(pl, &gp, Some(&out))?;
                d.grad_least_squares_again(pl, &gp, &out)
            })
            .unwrap();
            check_vectors(&out.download_vectors().unwrap(), &then, tol(p), &format!("{p:?}, kept {kept}: again"));
        }
    }
}

/// `plain_boundary_source` is the source of the plain matrix (zero, upwind convection, Laplacian without a gradient) that
/// the boundary faces make, without the coefficients.
#[test]
fn plain_boundary_source_is_the_source_of_the_plain_matrix() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let fx = upload_faces(&d, &flux(&m));
            let ga = upload_faces(&d, &gamma(&m));
            for carried in [false, true] {
                let mut phi = mixed_field(&m, rough);
                phi.carried = carried;
                let gp = d.field_from(&phi).unwrap();
                let mat = d.matrix().unwrap();
                d.exec(|pl| {
                    d.zero_matrix(pl, &mat);
                    d.convection(pl, &mat, &fx, &gp, Convection::Upwind, None)?;
                    d.laplacian(pl, &mat, &ga, &gp, None)
                })
                .unwrap();
                let src = d.cell_scalar("plain source").unwrap();
                d.exec(|pl| d.plain_boundary_source(pl, &src, &fx, &ga, &gp)).unwrap();
                let (got, want) = (src.download().unwrap(), mat.download().unwrap().source);
                // the same additions in the same order: the same numbers, up to what a compiler may do with a multiply and an add
                check(&got, &want, 1e-3 * tol(p), &format!("{name} {p:?}: plain source, carried out {carried}"));
                assert!(want.iter().any(|v| *v != 0.0), "{name} {p:?}: the boundary makes a source");
            }
        }
    }
}

// ---- interpolation, fluxes, divergence --------------------------------------------------------------

#[test]
fn interpolation_fluxes_and_divergence_match_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let t = tol(p);
            let tag = format!("{name} {p:?}");
            let phi = mixed_field(&m, rough);
            let gp = d.field_from(&phi).unwrap();

            // ops::interpolate (boundary faces take the owner's value) and ScalarField::face_value
            let out = d.face_scalar("face").unwrap();
            let v = upload_cells(&d, &phi.cells);
            d.exec(|pl| d.interpolate(pl, &v, &out)).unwrap();
            check(&out.download().unwrap(), &ops::interpolate(&m, &phi.cells), t, &format!("{tag}: interpolate"));
            d.exec(|pl| d.interpolate_field(pl, &gp, &out)).unwrap();
            let fv: Vec<f64> = (0..m.mesh.n_faces()).map(|f| phi.face_value(&m, f)).collect();
            check(&out.download().unwrap(), &fv, t, &format!("{tag}: face_value"));

            // flux_of: from a velocity on the faces, from the cell velocity, from a uniform velocity
            let fc = m.mesh.face_centres();
            let uf: Vec<V3> = (0..m.mesh.n_faces()).map(|f| velocity(fc[f])).collect();
            let ufa = d.face_vector("uf").unwrap();
            ufa.upload_vectors(&uf).unwrap();
            let fl = d.face_scalar("flux").unwrap();
            d.exec(|pl| d.flux_of_faces(pl, &ufa, &fl)).unwrap();
            let cpu_flux = ops::flux_of(&m, velocity);
            check(&fl.download().unwrap(), &cpu_flux, t, &format!("{tag}: flux_of (faces)"));
            d.exec(|pl| d.flux_of_uniform(pl, [0.3, -0.7, 0.2], &fl)).unwrap();
            check(&fl.download().unwrap(), &ops::flux_of(&m, |_| [0.3, -0.7, 0.2]), t, &format!("{tag}: flux_of (uniform)"));
            let cc = m.mesh.cell_centres();
            let uc: Vec<V3> = (0..m.n_cells()).map(|c| velocity(cc[c])).collect();
            let uca = upload_vectors(&d, &uc);
            d.exec(|pl| d.flux_of_cells(pl, &uca, &fl)).unwrap();
            let comp = |k: usize| ops::interpolate(&m, &uc.iter().map(|u| u[k]).collect::<Vec<_>>());
            let (ux, uy, uz) = (comp(0), comp(1), comp(2));
            let sf = m.mesh.face_areas();
            let cell_flux: Vec<f64> = (0..m.mesh.n_faces()).map(|f| sf[f][0] * ux[f] + sf[f][1] * uy[f] + sf[f][2] * uz[f]).collect();
            check(&fl.download().unwrap(), &cell_flux, t, &format!("{tag}: flux_of (cells)"));

            // divergence of the flux
            let fa = upload_faces(&d, &cpu_flux);
            let div = d.cell_scalar("div").unwrap();
            d.exec(|pl| d.divergence(pl, &fa, &div)).unwrap();
            check(&div.download().unwrap(), &ops::divergence(&m, &cpu_flux), t, &format!("{tag}: divergence"));
        }
    }
}

// ---- matrix terms ------------------------------------------------------------------------------------

/// How many inner faces have the weight of bounded central differencing at 0 (upwind), strictly between
/// and 1 (central), and how many have the limited-linear blend at 0, between and 1: the branches the
/// comparison must have visited.
fn branch_counts(m: &FvMesh, phi: &ScalarField, g: &[V3], fx: &[f64]) -> ([usize; 3], [usize; 3]) {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let cc = m.mesh.cell_centres();
    let (mut b, mut l) = ([0usize; 3], [0usize; 3]);
    for f in 0..m.n_internal() {
        let (up, dn) = if fx[f] >= 0.0 { (own[f], nb[f]) } else { (nb[f], own[f]) };
        let d = [cc[dn][0] - cc[up][0], cc[dn][1] - cc[up][1], cc[dn][2] - cc[up][2]];
        let gd = g[up][0] * d[0] + g[up][1] * d[1] + g[up][2] * d[2];
        let w = ops::bounded_central_weight(phi.cells[up], phi.cells[dn], gd);
        b[if w <= 0.0 { 0 } else if w >= 1.0 { 2 } else { 1 }] += 1;
        let jump = phi.cells[dn] - phi.cells[up];
        let psi = if jump.abs() <= 1e-300 { 0.0 } else { (2.0 * (2.0 * gd / jump - 1.0)).clamp(0.0, 1.0) };
        l[if psi <= 0.0 { 0 } else if psi >= 1.0 { 2 } else { 1 }] += 1;
    }
    (b, l)
}

/// Every convection scheme, with the gradient (limited and not) and without, the fluxes going both ways.
#[test]
fn convection_schemes_match_cpu() {
    let Some(ctx) = device() else { return };
    let mut seen = ([0usize; 3], [0usize; 3]);
    let schemes = [Convection::Upwind, Convection::LinearUpwind, Convection::Central, Convection::LimitedLinear, Convection::BoundedCentral, Convection::Hybrid];
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let phi = mixed_field(&m, rough);
            let gp = d.field_from(&phi).unwrap();
            let fx = flux(&m);
            let fl = upload_faces(&d, &fx);
            let g = grad::least_squares(&m, &phi);
            let gl = grad::cell_limited(&m, &phi, &g);
            assert!(fx.iter().any(|&v| v > 0.0) && fx.iter().any(|&v| v < 0.0));
            let (b, l) = branch_counts(&m, &phi, &g, &fx);
            for k in 0..3 {
                seen.0[k] += b[k];
                seen.1[k] += l[k];
            }
            let mat = d.matrix().unwrap();
            let upwind = ops::convection(&m, &fx, &phi, Convection::Upwind, None);
            // what the flow carries out through the sides where the value of what comes in is given
            let mut carried = phi.clone();
            carried.carried = true;
            let (gc, ga) = (d.field_from(&carried).unwrap(), upload_vectors(&d, &gl));
            d.exec(|pl| {
                d.zero_matrix(pl, &mat);
                d.convection(pl, &mat, &fl, &gc, Convection::LimitedLinear, Some(&ga))
            })
            .unwrap();
            let cpu = ops::convection(&m, &fx, &carried, Convection::LimitedLinear, Some(&gl));
            check_matrix(&mat.download().unwrap(), &cpu, tol(p), &format!("{name} {p:?} carried out"));
            assert!(cpu.diag.iter().zip(&upwind.diag).any(|(a, b)| a > b), "{name}: something flows out through a side with a given value");
            for scheme in schemes {
                for (with, grd) in [("limited gradient", Some(&gl)), ("gradient", Some(&g)), ("no gradient", None)] {
                    let ga = grd.map(|g| upload_vectors(&d, g));
                    d.exec(|pl| {
                        d.zero_matrix(pl, &mat);
                        d.convection(pl, &mat, &fl, &gp, scheme, ga.as_ref())
                    })
                    .unwrap();
                    let cpu = ops::convection(&m, &fx, &phi, scheme, grd.map(|g| g.as_slice()));
                    check_matrix(&mat.download().unwrap(), &cpu, tol(p), &format!("{name} {p:?} {scheme:?} ({with})"));
                    // the scheme's correction is in the source, and it is not nothing
                    let corr = cpu.source.iter().zip(&upwind.source).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
                    let scale = upwind.diag.iter().map(|v| v.abs()).fold(0.0, f64::max);
                    let has_corr = !matches!(scheme, Convection::Upwind) && (grd.is_some() || scheme == Convection::Central || scheme == Convection::Hybrid || scheme == Convection::BoundedCentral);
                    if has_corr && (grd.is_some() || scheme == Convection::Central) {
                        assert!(corr > 1e-6 * scale, "{name} {scheme:?} ({with}): the correction is {corr:e} of {scale:e}");
                    }
                }
            }
        }
    }
    println!("bounded central weight 0 / between / 1: {:?}; limited linear blend 0 / between / 1: {:?}", seen.0, seen.1);
    assert!(seen.0.iter().all(|&k| k > 0) && seen.1.iter().all(|&k| k > 0), "every branch of the schemes is visited: {seen:?}");
}

/// `convection_hybrid` with the upwind weights of the turbulence model.
#[test]
fn hybrid_convection_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let phi = mixed_field(&m, rough);
            let gp = d.field_from(&phi).unwrap();
            let fx = flux(&m);
            let fl = upload_faces(&d, &fx);
            let g = grad::least_squares(&m, &phi);
            let cc = m.mesh.cell_centres();
            let sigma: Vec<f64> = (0..m.n_cells()).map(|c| (0.5 + 0.6 * (7.0 * cc[c][0]).sin()).clamp(-0.2, 1.3)).collect();
            let ga = upload_vectors(&d, &g);
            let sa = upload_cells(&d, &sigma);
            let mat = d.matrix().unwrap();
            d.exec(|pl| {
                d.zero_matrix(pl, &mat);
                d.convection_hybrid(pl, &mat, &fl, &gp, &ga, &sa)
            })
            .unwrap();
            let cpu = ops::convection_hybrid(&m, &fx, &phi, &g, &sigma);
            check_matrix(&mat.download().unwrap(), &cpu, tol(p), &format!("{name} {p:?} hybrid"));
        }
    }
}

/// The Laplacian with and without the non-orthogonal correction (limited on a poor mesh), for a
/// diffusivity that varies from face to face, and every kind of boundary condition.
#[test]
fn laplacian_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let phi = mixed_field(&m, rough);
            let gp = d.field_from(&phi).unwrap();
            let gm = gamma(&m);
            let ga = upload_faces(&d, &gm);
            let g = grad::least_squares(&m, &phi);
            let gdev = upload_vectors(&d, &g);
            let mat = d.matrix().unwrap();
            for (with, grd, gd) in [("non-orthogonal correction", Some(g.as_slice()), Some(&gdev)), ("no correction", None, None)] {
                d.exec(|pl| {
                    d.zero_matrix(pl, &mat);
                    d.laplacian(pl, &mat, &ga, &gp, gd)
                })
                .unwrap();
                let cpu = ops::laplacian(&m, &gm, &phi, grd);
                check_matrix(&mat.download().unwrap(), &cpu, tol(p), &format!("{name} {p:?} Laplacian ({with}, poor {})", m.poor));
                // the face fluxes of the same term (ops::laplacian_flux)
                let lf = d.face_scalar("laplacian flux").unwrap();
                d.exec(|pl| d.laplacian_flux(pl, &lf, &ga, &gp, gd)).unwrap();
                check(&lf.download().unwrap(), &ops::laplacian_flux(&m, &gm, &phi, grd), tol(p), &format!("{name} {p:?} Laplacian flux ({with}, poor {})", m.poor));
            }
            if name.contains("poor") && p == Precision::F64 {
                // the cap really cut corrections: the same mesh taken as good has another source
                let mut good = mesh([8, 7, 6], [3.0, 1.0, 0.5], CellShape::Hex, 0.3);
                good.poor = false;
                let phi_g = mixed_field(&good, rough);
                let (a, b) = (ops::laplacian(&good, &gamma(&good), &phi_g, Some(&grad::least_squares(&good, &phi_g))), ops::laplacian(&m, &gm, &phi, Some(&g)));
                let cut = a.source.iter().zip(&b.source).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
                assert!(cut > 1e-6, "the non-orthogonal limit did not cut anything ({cut:e})");
            }
        }
    }
}

/// Convection and diffusion held within bounds, in a steady run and in one in time, on the sides of a hot spot, where the two
/// schemes ask for more than a cell may take on meshes whose cells slant.
#[test]
fn transport_within_bounds_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let phi = mixed_field(&m, |x| rough(x) + if (x[0] - 0.5).abs() < 0.2 && (x[1] - 0.4).abs() < 0.2 { 20.0 } else { 0.0 });
            let gp = d.field_from(&phi).unwrap();
            let (fx, gm) = (flux(&m), gamma(&m));
            let (fl, ga) = (upload_faces(&d, &fx), upload_faces(&d, &gm));
            let g = grad::least_squares(&m, &phi);
            let gl = grad::cell_limited(&m, &phi, &g);
            let (gd, gld) = (upload_vectors(&d, &g), upload_vectors(&d, &gl));
            let shares = gpu::GpuArray::new(&ctx, p, "shares", m.n_cells(), 4).unwrap();
            let mat = d.matrix().unwrap();
            let mut free = ops::convection(&m, &fx, &phi, Convection::LimitedLinear, Some(&gl));
            free.add(&ops::laplacian(&m, &gm, &phi, Some(&g)));
            // (32-bit numbers hold the way across a layer 4 mm thick to 3e-5 of it)
            let t = if p == Precision::F32 && name.contains("layers") { 3.0 * tol(p) } else { tol(p) };
            for steady in [false, true] {
                d.exec(|pl| {
                    d.zero_matrix(pl, &mat);
                    d.transport_bounded(pl, &mat, &fl, &ga, &gp, &gd, &gld, &shares, steady)
                })
                .unwrap();
                let (mut dev, mut cpu) = (mat.download().unwrap(), ops::transport_bounded(&m, &fx, &gm, &phi, &g, &gl, steady));
                let tag = format!("{name} {p:?} within bounds, steady {steady}");
                // the pull of a steady run is in the diagonal and, times the cell's value, in the source: compared by itself
                // (it has fewer digits, a ratio of two small numbers where a cell stands close to its neighbour), then taken out
                let pulled = cpu.diag.iter().zip(&free.diag).filter(|(a, b)| a > b).count();
                check(&dev.diag, &cpu.diag, if steady { 100.0 } else { 1.0 } * tol(p), &format!("{tag}: diagonal"));
                for a in [&mut dev, &mut cpu] {
                    for c in 0..m.n_cells() {
                        a.source[c] -= (a.diag[c] - free.diag[c]) * phi.cells[c];
                        a.diag[c] = free.diag[c];
                    }
                }
                check_matrix(&dev, &cpu, t, &tag);
                let held = cpu.source.iter().zip(&free.source).filter(|(a, b)| (*a - *b).abs() > 1e-6).count();
                if ["graded skewed hex", "tetrahedra", "polyhedra"].contains(&name) {
                    assert!(held > 0 && (pulled > 0) == steady, "{tag}: {held} cells held back, {pulled} pulled");
                }
            }
        }
    }
}

/// The time term (Euler and BDF2), the sources, the relaxation, the sum of terms into one matrix and the boundary update.
#[test]
fn time_term_sources_relaxation_and_boundary_match_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let d = dev_for(&ctx, &m, p);
            let t = tol(p);
            let tag = format!("{name} {p:?}");
            let mut phi = mixed_field(&m, rough);
            phi.store_old();
            for c in phi.cells.iter_mut() {
                *c = *c * 1.1 + 0.05;
            }
            phi.store_old();
            for c in phi.cells.iter_mut() {
                *c = *c * 0.9 - 0.02;
            }
            let mut gp = d.field_from(&phi).unwrap();
            assert!(gp.has_old && gp.has_old_old);
            let mat = d.matrix().unwrap();

            // ddt: Euler with and without an old-old level, BDF2, a coefficient and a time step
            for (scheme, coef, dt) in [(TimeScheme::Euler, 1.0, 0.01), (TimeScheme::Bdf2, 1.0, 0.01), (TimeScheme::Bdf2, 2.5, 0.37)] {
                let mut plan = gpu::Plan::new();
                d.zero_matrix(&mut plan, &mat);
                let ddt = d.ddt(&mut plan, &mat, &gp).unwrap();
                ddt.set(dt, scheme, coef, true);
                d.run(&plan);
                d.wait();
                check_matrix(&mat.download().unwrap(), &ops::ddt(&m, &phi, dt, scheme, coef), t, &format!("{tag}: ddt {scheme:?}"));
            }
            let mut one = phi.clone();
            one.old_old = None;
            let mut plan = gpu::Plan::new();
            d.zero_matrix(&mut plan, &mat);
            let ddt = d.ddt(&mut plan, &mat, &gp).unwrap();
            ddt.set(0.02, TimeScheme::Bdf2, 1.0, false);
            d.run(&plan);
            d.wait();
            check_matrix(&mat.download().unwrap(), &ops::ddt(&m, &one, 0.02, TimeScheme::Bdf2, 1.0), t, &format!("{tag}: ddt BDF2 on the first step"));

            // add_source: a density per cell and a uniform one, on top of a Laplacian
            let cc = m.mesh.cell_centres();
            let dens: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) + 0.3).collect();
            let da = upload_cells(&d, &dens);
            let gm = gamma(&m);
            let ga = upload_faces(&d, &gm);
            d.exec(|pl| {
                d.zero_matrix(pl, &mat);
                d.laplacian(pl, &mat, &ga, &gp, None)?;
                d.add_source(pl, &mat, &da)?;
                d.add_source_uniform(pl, &mat, 0.75)
            })
            .unwrap();
            let mut cpu = ops::laplacian(&m, &gm, &phi, None);
            ops::add_source(&m, &mut cpu, |x| exact3(x) + 0.3);
            ops::add_source(&m, &mut cpu, |_| 0.75);
            check_matrix(&mat.download().unwrap(), &cpu, t, &format!("{tag}: sources"));

            // relax: after convection, diffusion and the time term
            let fx = flux(&m);
            let fl = upload_faces(&d, &fx);
            for alpha in [0.7, 1.0] {
                d.exec(|pl| {
                    d.zero_matrix(pl, &mat);
                    d.convection(pl, &mat, &fl, &gp, Convection::Upwind, None)?;
                    d.laplacian(pl, &mat, &ga, &gp, None)?;
                    d.relax(pl, &mat, &gp.cells, alpha).map(|_| ())
                })
                .unwrap();
                let mut cpu = ops::convection(&m, &fx, &phi, Convection::Upwind, None);
                cpu.add(&ops::laplacian(&m, &gm, &phi, None));
                cpu.relax(&m, &phi.cells, alpha);
                check_matrix(&mat.download().unwrap(), &cpu, t, &format!("{tag}: relax {alpha}"));
            }

            // update_boundary: with and without the gradient, every kind of condition
            for with_grad in [true, false] {
                let g = grad::least_squares(&m, &phi);
                let gdev = upload_vectors(&d, &g);
                let mut cpu_phi = phi.clone();
                cpu_phi.update_boundary(&m, if with_grad { Some(&g) } else { None });
                d.exec(|pl| d.update_boundary(pl, &gp, if with_grad { Some(&gdev) } else { None })).unwrap();
                check(&gp.boundary.download().unwrap(), &cpu_phi.boundary, t, &format!("{tag}: update_boundary (gradient {with_grad})"));
                gp.load(&phi).unwrap();
            }

            // store_old on the device: old-old becomes old, old becomes the cells; round trip to the host
            let mut host = ScalarField::uniform(&m, "h", 0.0, Bc::ZeroGradient);
            let mut dev_field = d.field_from(&host).unwrap();
            host.cells = phi.cells.clone();
            dev_field.cells.upload(&host.cells).unwrap();
            d.store_old(&mut dev_field).unwrap();
            dev_field.cells.upload(&phi.old.clone().unwrap()).unwrap();
            d.store_old(&mut dev_field).unwrap();
            let mut back = ScalarField::uniform(&m, "b", 0.0, Bc::ZeroGradient);
            dev_field.to_host(&mut back).unwrap();
            assert!(dev_field.has_old && dev_field.has_old_old);
            check(&back.old.clone().unwrap(), &phi.old.clone().unwrap(), t, &format!("{tag}: old level"));
            check(&back.old_old.clone().unwrap(), &phi.cells, t, &format!("{tag}: old-old level"));
        }
    }
}

// ---- solving on the device -----------------------------------------------------------------------------

fn tight(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 5000 },
    }
}

/// A convection-diffusion equation assembled on the device and solved on the device, against the same
/// equation assembled and solved on the CPU; a Poisson one by CG.
#[test]
fn device_matrix_solve_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes().into_iter().filter(|(n, _)| n.contains("uniform") || n.contains("tetra") || n.contains("2D")) {
            let mut d = dev_for(&ctx, &m, p);
            let tag = format!("{name} {p:?}");
            let mut phi = mixed_field(&m, rough);
            // fixed values everywhere there is a boundary, so that the matrix is not singular
            phi.fix_all(&m, |x| 0.5 + exact3(x));
            let gp = d.field_from(&phi).unwrap();
            let fx = flux(&m);
            let gm = gamma(&m);
            let (fl, ga) = (upload_faces(&d, &fx), upload_faces(&d, &gm));
            let g = grad::least_squares(&m, &phi);
            let gdev = upload_vectors(&d, &g);
            let mat = d.matrix().unwrap();
            d.exec(|pl| {
                d.zero_matrix(pl, &mat);
                d.convection(pl, &mat, &fl, &gp, Convection::LinearUpwind, Some(&gdev))?;
                d.laplacian(pl, &mat, &ga, &gp, Some(&gdev))?;
                d.add_source_uniform(pl, &mat, 1.0)
            })
            .unwrap();
            let mut a = ops::laplacian(&m, &gm, &phi, Some(&g));
            a.add(&ops::convection(&m, &fx, &phi, Convection::LinearUpwind, Some(&g)));
            ops::add_source(&m, &mut a, |_| 1.0);
            check_matrix(&mat.download().unwrap(), &a, tol(p), &format!("{tag}: matrix"));
            let c = tight(p);
            let mut xc = vec![0.0; m.n_cells()];
            let ic = solve::bicgstab(&a, &m, &mut xc, &Controls { tolerance: 1e-14, ..c });
            let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
            let ig = d.solve(&mat, &x, DeviceMethod::BiCgStab, &c).unwrap();
            assert!(ic.converged && ig.converged, "{tag}: {ic:?} {ig:?}");
            let xg = x.download().unwrap();
            check(&xg, &xc, 10.0 * tol(p), &format!("{tag}: BiCGStab solution"));
            // the same through the host entry: the answers agree
            let mut xh = vec![0.0; m.n_cells()];
            let ih = gpu::bicgstab(&a, &m, &mut xh, &c, p).unwrap();
            assert!(ih.converged);
            check(&xg, &xh, 10.0 * tol(p), &format!("{tag}: device and host entry"));
            println!("{tag}: device solve {} iterations, host entry {}, CPU {}", ig.iterations, ih.iterations, ic.iterations);

            // a start vector that is already the answer: no iterations, x untouched
            let before = x.download().unwrap();
            let again = d.solve(&mat, &x, DeviceMethod::BiCgStab, &Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 100 }).unwrap();
            assert_eq!(again.iterations, 0, "{again:?}");
            assert_eq!(x.download().unwrap(), before);

            // CG for a symmetric matrix: Poisson with fixed boundaries
            let mut sym = ScalarField::uniform(&m, "s", 0.0, Bc::Fixed);
            sym.fix_all(&m, exact3);
            let gs = d.field_from(&sym).unwrap();
            d.exec(|pl| {
                d.zero_matrix(pl, &mat);
                d.laplacian(pl, &mat, &ga, &gs, None)?;
                d.add_source_uniform(pl, &mat, 2.0)
            })
            .unwrap();
            let mut a = ops::laplacian(&m, &gm, &sym, None);
            ops::add_source(&m, &mut a, |_| 2.0);
            assert!(a.is_symmetric());
            let mut xc = vec![0.0; m.n_cells()];
            solve::with_sym_solver(solve::SymSolver::Dic, || solve::pcg(&a, &m, &mut xc, &Controls { tolerance: 1e-14, ..c }));
            let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
            let ig = d.solve(&mat, &x, DeviceMethod::Pcg, &c).unwrap();
            assert!(ig.converged, "{tag}: {ig:?}");
            check(&x.download().unwrap(), &xc, 10.0 * tol(p), &format!("{tag}: CG solution"));
        }
    }
}

// ---- scalar transport, end to end -------------------------------------------------------------------------

/// A pulse of a scalar carried by a uniform flow and diffused, with the inflow side fixed at zero.
fn pulse(x: V3) -> f64 {
    (-((x[0] - 0.3).powi(2) + (x[1] - 0.45).powi(2) + (x[2] - 0.5).powi(2)) / 0.02).exp()
}

fn pulse_field(m: &FvMesh) -> ScalarField {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::ZeroGradient);
    let cc = m.mesh.cell_centres();
    phi.cells = (0..m.n_cells()).map(|c| pulse(cc[c])).collect();
    phi.set_patch(m, "xmin", |_| 0.0);
    let g = grad::least_squares(m, &phi);
    phi.update_boundary(m, Some(&g));
    phi
}

/// One step of the CPU's scalar solve (`Simple::solve_scalars`, for a fixed flux): the boundary
/// values, the gradients, the matrix, the solve, the boundary values.
#[allow(clippy::too_many_arguments)]
fn cpu_step(m: &FvMesh, phi: &mut ScalarField, fx: &[f64], gm: &[f64], src: Option<&[f64]>, dt: Option<f64>, scheme: TimeScheme, steady_alpha: f64, ctl: &Controls) -> solve::SolveInfo {
    let g = grad::least_squares(m, phi);
    phi.update_boundary(m, Some(&g));
    if dt.is_some() {
        phi.store_old();
    }
    let g = grad::least_squares(m, phi);
    let gl = grad::cell_limited(m, phi, &g);
    let mut a = ops::convection(m, fx, phi, Convection::LimitedLinear, Some(&gl));
    a.add(&ops::laplacian(m, gm, phi, Some(&g)));
    if let Some(dt) = dt {
        a.add(&ops::ddt(m, phi, dt, scheme, 1.0));
    }
    if let Some(s) = src {
        let vol = m.mesh.cell_volumes();
        for c in 0..m.n_cells() {
            a.source[c] += s[c] * vol[c];
        }
    }
    if dt.is_none() {
        a.relax(m, &phi.cells, steady_alpha);
    }
    let mut x = phi.cells.clone();
    let info = solve::bicgstab(&a, m, &mut x, ctl);
    phi.cells = x;
    let g = grad::least_squares(m, phi);
    phi.update_boundary(m, Some(&g));
    info
}

/// Twenty transient steps of a pulse advected and diffused, on the device and on the CPU: the same field,
/// 1e-10 relative in 64-bit numbers, 1e-4 in 32; Euler and BDF2; the host reads back the solver's convergence
/// scalars and the final field, nothing else.
#[test]
fn transient_transport_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes().into_iter().filter(|(n, _)| !n.contains("2D") && !n.contains("polyhedra")) {
            for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
                let mut d = dev_for(&ctx, &m, p);
                let tag = format!("{name} {p:?} {scheme:?}");
                let fx = ops::flux_of(&m, |_| [1.0, 0.4, 0.1]);
                let gm = vec![2e-3; m.mesh.n_faces()];
                let (fl, ga) = (upload_faces(&d, &fx), upload_faces(&d, &gm));
                let mut cpu = pulse_field(&m);
                let phi = d.field_from(&cpu).unwrap();
                let c = tight(p);
                let opts = TransportOptions { time_scheme: scheme, controls: c, ..Default::default() };
                let mut tr = Transport::new(&d, phi, &fl, &ga, None, opts).unwrap();
                let ctl_cpu = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 };
                let dt = 0.01;
                let mut iters = (0, 0);
                for step in 0..20 {
                    let ig = tr.step(&mut d, dt).unwrap();
                    let ic = cpu_step(&m, &mut cpu, &fx, &gm, None, Some(dt), scheme, 1.0, &ctl_cpu);
                    assert!(ig.converged, "{tag} step {step}: {ig:?}");
                    iters = (iters.0 + ig.iterations, iters.1 + ic.iterations);
                }
                let mut back = ScalarField::uniform(&m, "b", 0.0, Bc::ZeroGradient);
                tr.phi.to_host(&mut back).unwrap();
                let moved = rel_diff(&cpu.cells, &pulse_field(&m).cells);
                assert!(moved > 0.1, "{tag}: the pulse should have moved (changed by {moved:e})");
                let (lo, hi) = (cpu.cells.iter().cloned().fold(f64::MAX, f64::min), cpu.cells.iter().cloned().fold(f64::MIN, f64::max));
                println!("{tag}: 20 steps, {} GPU iterations ({} CPU), field {lo:.3e} .. {hi:.3e}, differs by {:.2e}", iters.0, iters.1, rel_diff(&back.cells, &cpu.cells));
                check(&back.cells, &cpu.cells, tol(p), &format!("{tag}: cells"));
                check(&back.boundary, &cpu.boundary, tol(p), &format!("{tag}: boundary values"));
                check(&back.old.clone().unwrap(), &cpu.old.clone().unwrap(), tol(p), &format!("{tag}: old level"));
                assert_eq!(tr.steps(), 20);
            }
        }
    }
}

/// Transient transport with a source and a variable diffusivity, central differencing and an unlimited gradient
/// and no non-orthogonal correction (the options), on the 2D mesh with empty patches.
#[test]
fn transport_options_match_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let (_, m) = meshes().into_iter().find(|(n, _)| n.contains("2D")).unwrap();
        let mut d = dev_for(&ctx, &m, p);
        let fx = ops::flux_of(&m, |_| [0.8, 0.3, 0.0]);
        let gm = gamma(&m);
        let cc = m.mesh.cell_centres();
        let dens: Vec<f64> = (0..m.n_cells()).map(|c| 3.0 * (4.0 * cc[c][0]).sin().max(0.0)).collect();
        let (fl, ga, sa) = (upload_faces(&d, &fx), upload_faces(&d, &gm), upload_cells(&d, &dens));
        let mut cpu = pulse_field(&m);
        let phi = d.field_from(&cpu).unwrap();
        let c = tight(p);
        let opts = TransportOptions { scheme: Convection::LimitedLinear, controls: c, limit_gradient: true, ..Default::default() };
        let mut tr = Transport::new(&d, phi, &fl, &ga, Some(&sa), opts).unwrap();
        for _ in 0..8 {
            tr.step(&mut d, 0.02).unwrap();
            cpu_step(&m, &mut cpu, &fx, &gm, Some(&dens), Some(0.02), TimeScheme::Euler, 1.0, &Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 });
        }
        let mut back = ScalarField::uniform(&m, "b", 0.0, Bc::ZeroGradient);
        tr.phi.to_host(&mut back).unwrap();
        check(&back.cells, &cpu.cells, tol(p), &format!("2D {p:?}: transient with a source"));
    }
}

/// Steady iterations with implicit under-relaxation, as the CPU's steady scalar solve does them.
#[test]
fn steady_transport_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes().into_iter().filter(|(n, _)| n.contains("graded") || n.contains("tetra") || n.contains("poor")) {
            let mut d = dev_for(&ctx, &m, p);
            let tag = format!("{name} {p:?}");
            let fx = ops::flux_of(&m, |x| [1.0, 0.3 * (x[2] - 0.5), 0.1]);
            let gm = vec![5e-3; m.mesh.n_faces()];
            let cc = m.mesh.cell_centres();
            let dens: Vec<f64> = (0..m.n_cells()).map(|c| 2.0 * pulse(cc[c])).collect();
            let (fl, ga, sa) = (upload_faces(&d, &fx), upload_faces(&d, &gm), upload_cells(&d, &dens));
            let mut cpu = pulse_field(&m);
            let phi = d.field_from(&cpu).unwrap();
            let c = tight(p);
            let mut tr = Transport::new(&d, phi, &fl, &ga, Some(&sa), TransportOptions { controls: c, ..Default::default() }).unwrap();
            let mut res = Vec::new();
            for _ in 0..12 {
                let ig = tr.steady(&mut d, 0.8).unwrap();
                res.push(ig.initial_residual);
                cpu_step(&m, &mut cpu, &fx, &gm, Some(&dens), None, TimeScheme::Euler, 0.8, &Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 });
            }
            let mut back = ScalarField::uniform(&m, "b", 0.0, Bc::ZeroGradient);
            tr.phi.to_host(&mut back).unwrap();
            println!("{tag}: steady residuals {:.2e} -> {:.2e}", res[0], res[11]);
            assert!(res[11] < res[0], "{tag}: the iteration should converge: {res:?}");
            check(&back.cells, &cpu.cells, tol(p) * 3.0, &format!("{tag}: steady"));
        }
    }
}

// ---- infrastructure -----------------------------------------------------------------------------------------

/// Dispatches that need a grid of workgroups (the row cut to 3 workgroups): every kind of kernel.
#[test]
fn grids_of_workgroups() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let m = mesh([13, 12, 11], [1.0, 3.0, 1.0], CellShape::Hex, 0.1);
        let mut d = dev_for(&ctx, &m, p);
        d.max_groups = 3;
        assert!(m.n_cells() > 3 * 256 && m.mesh.n_faces() > 3 * 256);
        let phi = mixed_field(&m, rough);
        let gp = d.field_from(&phi).unwrap();
        let fx = flux(&m);
        let gm = gamma(&m);
        let (fl, ga) = (upload_faces(&d, &fx), upload_faces(&d, &gm));
        let g = grad::least_squares(&m, &phi);
        let gout = d.cell_vector("g").unwrap();
        d.exec(|pl| d.grad_least_squares(pl, &gp, &gout)).unwrap();
        check_vectors(&gout.download_vectors().unwrap(), &g, tol(p), "grid: gradient");
        let gl = grad::cell_limited(&m, &phi, &g);
        let gdev = upload_vectors(&d, &g);
        let mat = d.matrix().unwrap();
        d.exec(|pl| {
            d.zero_matrix(pl, &mat);
            d.convection(pl, &mat, &fl, &gp, Convection::BoundedCentral, Some(&gdev))?;
            d.laplacian(pl, &mat, &ga, &gp, Some(&gdev))
        })
        .unwrap();
        let mut a = ops::convection(&m, &fx, &phi, Convection::BoundedCentral, Some(&g));
        a.add(&ops::laplacian(&m, &gm, &phi, Some(&g)));
        check_matrix(&mat.download().unwrap(), &a, tol(p), "grid: matrix");
        let _ = gl;
        // and a solve on the device with the grids
        let mut d2 = d;
        let x = upload_cells(&d2, &vec![0.0; m.n_cells()]);
        let mut sym = ScalarField::uniform(&m, "s", 0.0, Bc::Fixed);
        sym.fix_all(&m, exact3);
        let gs = d2.field_from(&sym).unwrap();
        d2.exec(|pl| {
            d2.zero_matrix(pl, &mat);
            d2.laplacian(pl, &mat, &ga, &gs, None)?;
            d2.add_source_uniform(pl, &mat, 1.0)
        })
        .unwrap();
        let info = d2.solve(&mat, &x, DeviceMethod::Pcg, &tight(p)).unwrap();
        assert!(info.converged, "{info:?}");
    }
}

/// Tiny meshes: one cell (no inner face), two cells.
#[test]
fn tiny_meshes() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    for n in [[1, 1, 1], [2, 1, 1], [1, 1, 3]] {
        let m = mesh(n, [1.0; 3], CellShape::Hex, 0.0);
        let mut d = dev_for(&ctx, &m, p);
        let phi = mixed_field(&m, rough);
        let gp = d.field_from(&phi).unwrap();
        let fx = flux(&m);
        let gm = gamma(&m);
        let (fl, ga) = (upload_faces(&d, &fx), upload_faces(&d, &gm));
        let g = grad::least_squares(&m, &phi);
        let gdev = upload_vectors(&d, &g);
        let out = d.cell_vector("g").unwrap();
        d.exec(|pl| d.grad_least_squares(pl, &gp, &out)).unwrap();
        check_vectors(&out.download_vectors().unwrap(), &g, tol(p), &format!("{n:?}: gradient"));
        let mat = d.matrix().unwrap();
        d.exec(|pl| {
            d.zero_matrix(pl, &mat);
            d.convection(pl, &mat, &fl, &gp, Convection::LimitedLinear, Some(&gdev))?;
            d.laplacian(pl, &mat, &ga, &gp, Some(&gdev))
        })
        .unwrap();
        let mut a = ops::convection(&m, &fx, &phi, Convection::LimitedLinear, Some(&g));
        a.add(&ops::laplacian(&m, &gm, &phi, Some(&g)));
        check_matrix(&mat.download().unwrap(), &a, tol(p), &format!("{n:?}: matrix"));
        let mut sym = ScalarField::uniform(&m, "s", 0.0, Bc::Fixed);
        sym.fix_all(&m, exact3);
        let gs = d.field_from(&sym).unwrap();
        d.exec(|pl| {
            d.zero_matrix(pl, &mat);
            d.laplacian(pl, &mat, &ga, &gs, None)?;
            d.add_source_uniform(pl, &mat, 1.0)
        })
        .unwrap();
        let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
        let info = d.solve(&mat, &x, DeviceMethod::BiCgStab, &tight(p)).unwrap();
        assert!(info.converged, "{n:?}: {info:?}");
    }
}

/// The geometry is cached per mesh and precision, a moved mesh is uploaded again, a mesh that does not
/// fit the device's bindings is an error with a message, and a mesh with periodic pairs is refused.
#[test]
fn geometry_cache_limits_and_unsupported_meshes() {
    let Some(ctx) = device() else { return };
    let p = Precision::F32;
    let mut m = mesh([6, 5, 4], [1.0; 3], CellShape::Hex, 0.1);
    let addr = |m: &FvMesh, p: Precision| gpu::with_fv(m, p, |d| Ok(Arc::as_ptr(&d.geom) as usize)).unwrap();
    let a1 = addr(&m, p);
    let a2 = addr(&m, p);
    assert_eq!(a1, a2, "the geometry of the same mesh is kept");
    // the operators work through the cache, and a field made in one call is valid in the next
    let phi = mixed_field(&m, rough);
    let field = gpu::with_fv(&m, p, |d| d.field_from(&phi)).unwrap();
    let out = gpu::with_fv(&m, p, |d| {
        let out = d.cell_vector("g")?;
        d.exec(|pl| d.grad_least_squares(pl, &field, &out))?;
        Ok(out)
    })
    .unwrap();
    check_vectors(&out.download_vectors().unwrap(), &grad::least_squares(&m, &phi), tol(p), "gradient through the cache");
    if ctx.f64 {
        assert_ne!(addr(&m, Precision::F64), a1, "another precision has its own geometry");
    }
    // moved points: new geometry, and the right answer
    let moved: Vec<V3> = m.mesh.points().iter().map(|q| [q[0] * 1.3, q[1] + 0.1 * q[0] * q[0], q[2]]).collect();
    m.set_points(moved);
    let a3 = addr(&m, p);
    assert_ne!(a3, a1, "a mesh whose points moved is uploaded again");
    let phi = mixed_field(&m, rough);
    let field = gpu::with_fv(&m, p, |d| d.field_from(&phi)).unwrap();
    let out = gpu::with_fv(&m, p, |d| {
        let out = d.cell_vector("g")?;
        d.exec(|pl| d.grad_least_squares(pl, &field, &out))?;
        Ok(out)
    })
    .unwrap();
    check_vectors(&out.download_vectors().unwrap(), &grad::least_squares(&m, &phi), tol(p), "gradient on the moved mesh");

    // too large for a binding: an error that says so, not a device failure
    let e = GpuGeom::upload_with_limit(&ctx, &m, p, 1000).err().expect("a limit of 1000 bytes cannot hold the mesh");
    println!("{e}");
    assert!(e.contains("KiB") && e.contains("face vectors"), "{e}");

    // a periodic pair of a translation is taken (the geometry holds the face centres as the cells across the pair see them: see
    // gpu_les.rs for the operators on it); the other coupled faces are refused by name
    let spec = PeriodicSpec { name: "period".into(), side_a: vec!["left".into()], side_b: vec!["right".into()], kind: PeriodicKind::Translation { offset: None } };
    let strip = BlockMesh::new_2d(6, 4, [0.0, 0.0], [1.0, 1.0], 0.1).side(0, "left", PatchKind::Patch).side(1, "right", PatchKind::Patch).build().unwrap();
    let j = couple(&strip, &[spec]).unwrap();
    let periodic = FvMesh::new(j.mesh);
    let g = GpuGeom::upload(&ctx, &periodic, p).expect("a translational periodic pair is on the device");
    assert_eq!(g.n_coupled, 4, "one coupled face per row of cells");
    assert!(g.fcn.is_some());
    // a mesh without coupled faces needs no second set of face centres
    assert!(GpuGeom::upload(&ctx, &mesh([3, 3, 3], [1.0; 3], CellShape::Hex, 0.0), p).unwrap().fcn.is_none());
    // a pair that turns the vectors is not
    let mut turned = BlockMesh::new([3, 4, 1], [1.0, 0.0, 0.0], [2.0, 1.0, 0.2])
        .side(0, "inner", PatchKind::Wall)
        .side(1, "outer", PatchKind::Wall)
        .side(2, "theta0", PatchKind::Patch)
        .side(3, "theta1", PatchKind::Patch)
        .side(4, "frontAndBack", PatchKind::Empty)
        .side(5, "frontAndBack", PatchKind::Empty)
        .build()
        .unwrap();
    let a = 60.0f64.to_radians();
    let points = turned.points().iter().map(|q| [q[0] * (q[1] * a).cos(), q[0] * (q[1] * a).sin(), q[2]]).collect();
    turned.set_points(points);
    let spec = PeriodicSpec { name: "sector".into(), side_a: vec!["theta0".into()], side_b: vec!["theta1".into()], kind: PeriodicKind::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: None } };
    let rotational = FvMesh::new(couple(&turned, &[spec]).unwrap().mesh);
    let e = GpuGeom::upload(&ctx, &rotational, p).err().expect("a rotational pair is not on the device");
    assert!(e.contains("rotational") && e.contains("CPU"), "{e}");
}

/// The device solve and the host solve entry share one mesh upload and give the same answer; a matrix
/// that does not belong to the mesh is an error.
#[test]
fn device_solve_checks_its_arguments() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([5, 5, 5], [1.0; 3], CellShape::Hex, 0.0);
    let other = mesh([4, 5, 5], [1.0; 3], CellShape::Hex, 0.0);
    let mut d = dev_for(&ctx, &m, p);
    let d2 = dev_for(&ctx, &other, p);
    let a = d.matrix().unwrap();
    let x = d.cell_scalar("x").unwrap();
    assert!(d.solve(&d2.matrix().unwrap(), &x, DeviceMethod::Pcg, &Controls::default()).is_err());
    assert!(d.solve(&a, &d2.cell_scalar("x").unwrap(), DeviceMethod::Pcg, &Controls::default()).is_err());
    // the operators check sizes too
    let phi2 = d2.field_from(&mixed_field(&other, rough)).unwrap();
    let g = d.cell_vector("g").unwrap();
    assert!(d.exec(|pl| d.grad_least_squares(pl, &phi2, &g)).is_err());
}
