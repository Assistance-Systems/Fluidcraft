//! The level gravity flux of the VOF step on the device ([`fluidcraft_fv::gpu::GpuLevelGravity`]) against the CPU's
//! (`TwoPhase::level_gravity_flux`, with `cut_level`, `level_potential` and `init::group_level` under it): flat,
//! tilted, curved and slotted free surfaces and calm and wavy ones, on uniform, graded, skewed and rotated
//! hexahedra, tetrahedra, polyhedra and prisms, with gravity along an axis and tilted, in 64-bit numbers (1e-10 of
//! the largest face flux) and 32-bit numbers (1e-5; the CPU's own limit for 32-bit work is 1e-4). The levels of the cut cells are compared with
//! `init::group_level` on groups built here; a flat surface must give every cut cell its plane's height and the
//! face fluxes of the balanced hydrostatic potential of that plane; the thresholds of the cut cells, the cases with
//! nothing cut, the refusals, the counts of submissions and the plan in the caller's encoder are checked. Skipped
//! (with a message) where there is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_levelgrav`.
#![cfg(feature = "gpu")]
#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuArray, GpuContext, GpuField, GpuGeom, GpuLevelGravity, Kernels, Precision};
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{init, FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

// ---- the device, the meshes -----------------------------------------------------------------------------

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

fn mesh2(n: [usize; 2], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new_2d(n[0], n[1], [0.0, 0.0], [1.0, 1.0], 1.0 / n[0] as f64).shape(shape).distort(distort).build().unwrap())
}

/// A hexahedral mesh turned about two axes, so that the free surface cuts it at an angle on every face.
fn rotated(n: [usize; 3]) -> FvMesh {
    let mut pm = BlockMesh::new(n, [0.0; 3], [1.0, 1.0, 1.0]).distort(0.1).build().unwrap();
    let (a, b) = (0.35f64, 0.25f64);
    let (ca, sa, cb, sb) = (a.cos(), a.sin(), b.cos(), b.sin());
    let pts: Vec<V3> = pm
        .points()
        .iter()
        .map(|p| {
            let (x, y, z) = (p[0] - 0.5, p[1] - 0.5, p[2] - 0.5);
            let (y, z) = (ca * y - sa * z, sa * y + ca * z);
            let (x, y) = (cb * x - sb * y, sb * x + cb * y);
            [x + 0.5, y + 0.5, z + 0.5]
        })
        .collect();
    pm.set_points(pts);
    FvMesh::new(pm)
}

/// The meshes of the comparisons: name and mesh (3D unless the name says 2D).
fn meshes() -> Vec<(&'static str, FvMesh)> {
    vec![
        ("hexahedra 12^3", mesh3([12, 12, 12], [1.0; 3], CellShape::Hex, 0.0)),
        ("graded hexahedra", mesh3([10, 14, 8], [3.0, 0.3, 2.0], CellShape::Hex, 0.0)),
        ("skewed hexahedra", mesh3([12, 12, 10], [1.0, 1.5, 1.0], CellShape::Hex, 0.3)),
        ("rotated hexahedra", rotated([12, 12, 10])),
        ("thin layers", mesh3([8, 24, 8], [1.0, 40.0, 1.0], CellShape::Hex, 0.0)),
        ("tetrahedra", mesh3([7, 7, 7], [1.0; 3], CellShape::Tet, 0.0)),
        ("skewed tetrahedra", mesh3([6, 8, 6], [1.0, 1.0, 1.0], CellShape::Tet, 0.2)),
        ("polyhedra", mesh3([10, 10, 8], [1.0; 3], CellShape::Poly, 0.0)),
        ("2D prisms", mesh2([24, 24], CellShape::Prism, 0.0)),
        ("2D skewed hexahedra", mesh2([24, 24], CellShape::Hex, 0.25)),
    ]
}

// ---- the case: a TwoPhase for the CPU's flux, the arrays for the device ------------------------------------

const AXIS: V3 = [0.0, -9.81, 0.0];
const TILTED: V3 = [0.35, -9.7, 0.5];

fn two_phase(m: &FvMesh, gravity: V3) -> TwoPhase {
    let bcs: Vec<(String, FreeSurfaceBc)> = m.mesh.patches().iter().filter(|p| p.kind != PatchKind::Empty).map(|p| (p.name.clone(), FreeSurfaceBc::Wall([0.0; 3]))).collect();
    let refs: Vec<(&str, FreeSurfaceBc)> = bcs.iter().map(|(n, b)| (n.as_str(), b.clone())).collect();
    TwoPhase::new(FvMesh::new(m.mesh.clone()), &refs, Settings { gravity, ..Default::default() }).unwrap()
}

fn up_of(g: V3) -> V3 {
    let n = norm(g);
    [-g[0] / n, -g[1] / n, -g[2] / n]
}

fn round32(v: &mut [f64]) {
    for x in v.iter_mut() {
        *x = *x as f32 as f64;
    }
}

/// A rAU of the faces that varies from face to face (and is nonsense on the boundary faces, which the flux ignores).
fn r_auf_of(nf: usize) -> Vec<f64> {
    (0..nf).map(|f| 1e-3 * (1.0 + 0.4 * (0.37 * f as f64).sin() + 0.2 * (0.011 * f as f64).cos())).collect()
}

struct Input {
    tp: TwoPhase,
    r_auf: Vec<f64>,
}

/// The CPU's case with α and ρ (and rAUf) as the device in precision `p` will see them (rounded to 32 bits for F32).
fn input(m: &FvMesh, gravity: V3, alpha: &[f64], p: Precision) -> Input {
    let mut tp = two_phase(m, gravity);
    let mut a = alpha.to_vec();
    let mut r = r_auf_of(m.mesh.n_faces());
    if p == Precision::F32 {
        round32(&mut a);
        round32(&mut r);
    }
    let ph = tp.settings.phases;
    let mut rho: Vec<f64> = a.iter().map(|&x| ph.rho(x)).collect();
    if p == Precision::F32 {
        round32(&mut rho);
    }
    tp.alpha.cells = a;
    tp.rho = rho;
    Input { tp, r_auf: r }
}

struct Arrays {
    alpha: GpuField,
    rho: GpuArray,
    r_auf: GpuArray,
}

fn arrays(dev: &FvDevice, i: &Input) -> Arrays {
    let alpha = dev.field_from(&i.tp.alpha).unwrap();
    let rho = dev.cell_scalar("rho").unwrap();
    rho.upload(&i.tp.rho).unwrap();
    let r_auf = dev.face_scalar("rauf").unwrap();
    r_auf.upload(&i.r_auf).unwrap();
    Arrays { alpha, rho, r_auf }
}

fn level_gravity(dev: &FvDevice, m: &FvMesh, i: &Input) -> GpuLevelGravity {
    let s = &i.tp.settings;
    GpuLevelGravity::new(dev, m, s.gravity, s.phases.rho_water, s.phases.rho_air).unwrap()
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |a, b| a.max(b.abs()))
}

/// Largest difference over the largest value of `want`.
fn rel_diff(got: &[f64], want: &[f64]) -> f64 {
    assert_eq!(got.len(), want.len());
    let d = got.iter().zip(want).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / max_abs(want).max(1e-300)
}

fn tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-10,
        Precision::F32 => 1e-5,
    }
}

// ---- free surfaces -------------------------------------------------------------------------------------

fn alpha_of(m: &FvMesh, depth: usize, inside: impl Fn(V3) -> bool) -> Vec<f64> {
    let mut a = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(m, &mut a, depth, inside);
    a.cells
}

/// Water below the plane `up . x = level` (exact volume fractions).
fn flat(m: &FvMesh, up: V3, level: f64) -> Vec<f64> {
    let mut a = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill_below_plane(m, &mut a, up, level);
    a.cells
}

type Surface = (&'static str, Box<dyn Fn(&FvMesh, V3) -> Vec<f64>>);

/// Free surfaces for gravity `g`, as functions of the mesh and the direction against gravity.
fn surfaces() -> Vec<Surface> {
    use std::f64::consts::PI;
    vec![
        // calm: flat water at a height that cuts every column of cells
        ("flat", Box::new(|m, g| flat(m, up_of(g), dot(up_of(g), [0.5, 0.5, 0.5]) + 0.0173))),
        // wavy: a long wave and a short one on the diagonal
        (
            "wavy",
            Box::new(|m, g| {
                let up = up_of(g);
                // two directions across the vertical, and the height along it
                let a = if up[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let t1 = fluidcraft_mesh::geom::cross(up, a);
                let t1 = [t1[0] / norm(t1), t1[1] / norm(t1), t1[2] / norm(t1)];
                let t2 = fluidcraft_mesh::geom::cross(up, t1);
                alpha_of(m, 2, move |x| {
                    let (u, v) = (dot(x, t1), dot(x, t2));
                    dot(x, up) < 0.5 + 0.07 * (2.0 * PI * u).sin() * (PI * v).cos() + 0.02 * (7.0 * (u + v)).sin()
                })
            }),
        ),
        // tilted: a plane that is not level (water in a half space across gravity)
        ("tilted plane", Box::new(|m, g| {
            let up = up_of(g);
            alpha_of(m, 2, move |x| dot(x, up) + 0.35 * (x[0] - 0.5) - 0.2 * (x[2] - 0.5) < 0.52)
        })),
        // curved: a drop in the air above a pool, and a bubble under its surface
        (
            "drop and bubble",
            Box::new(|m, g| {
                let up = up_of(g);
                alpha_of(m, 2, move |x| {
                    let h = dot(x, up);
                    let r2 = |c: V3| (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
                    let drop = r2([0.3, 0.3, 0.45]) < 0.12f64.powi(2);
                    let bubble = r2([0.65, 0.65, 0.5]) < 0.1f64.powi(2);
                    (h < 0.4 && !bubble) || drop
                })
            }),
        ),
        // slotted: a block of water with a narrow slot of air cut into it, and a slotted disk's quarter
        (
            "slotted",
            Box::new(|m, g| {
                let up = up_of(g);
                alpha_of(m, 2, move |x| {
                    let h = dot(x, up);
                    let side = x[0] + 0.5 * x[2];
                    let slot = (side - 0.5).abs() < 0.04 && h > 0.2;
                    h < 0.6 && !slot
                })
            }),
        ),
    ]
}

fn count_cut(a: &[f64]) -> usize {
    a.iter().filter(|&&x| x > 1e-10 && x < 1.0 - 1e-10).count()
}

// ---- the flux against the CPU's -----------------------------------------------------------------------------

/// Compare the device's flux with the CPU's; return the relative difference and the number of non-zero faces.
fn compare(ctx: &Arc<GpuContext>, p: Precision, m: &FvMesh, gravity: V3, alpha: &[f64]) -> (f64, usize, usize) {
    let dev = dev_for(ctx, m, p);
    let i = input(m, gravity, alpha, p);
    let lg = level_gravity(&dev, m, &i);
    let a = arrays(&dev, &i);
    let got = lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
    let want = i.tp.level_gravity_flux(&i.r_auf);
    let nonzero = want.iter().filter(|&&x| x != 0.0).count();
    // the boundary faces carry zero
    let ni = m.n_internal();
    assert!(got[ni..].iter().all(|&x| x == 0.0), "the flux of a boundary face is not zero");
    (rel_diff(&got, &want), nonzero, count_cut(&i.tp.alpha.cells))
}

#[test]
fn flux_matches_the_cpu() {
    let Some(ctx) = device() else { return };
    let mut worst = [0.0f64; 2];
    for p in precisions(&ctx) {
        for (mname, m) in meshes() {
            for (gname, g) in [("gravity along an axis", AXIS), ("tilted gravity", TILTED)] {
                for (sname, make) in surfaces() {
                    let alpha = make(&m, g);
                    let (d, nonzero, cut) = compare(&ctx, p, &m, g, &alpha);
                    println!("{p:?} {mname:<20} {gname:<22} {sname:<14} cut cells {cut:>5} faces {nonzero:>5}  diff {d:.2e}");
                    assert!(cut > 0 && nonzero > 0, "{mname} {sname}: nothing is cut, the case tests nothing");
                    assert!(d <= tol(p), "{p:?} {mname}, {gname}, {sname}: the flux differs from the CPU's by {d:e} of its largest value (limit {:e})", tol(p));
                    let k = (p == Precision::F32) as usize;
                    worst[k] = worst[k].max(d);
                }
            }
        }
    }
    println!("largest difference: f64 {:.2e}, f32 {:.2e}", worst[0], worst[1]);
}

// ---- the levels ------------------------------------------------------------------------------------------

/// The group of `TwoPhase::cut_level` as the CPU builds it (every repeat listed), for `init::group_level`.
fn cpu_group(m: &FvMesh, up: V3, c: usize) -> Vec<usize> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let mut group = vec![c];
    for &g in m.mesh.cell_faces(c) {
        let s = sf[g];
        let side = dot(s, up).abs() < 0.5 * norm(s);
        group.push(if g >= m.n_internal() || side {
            c
        } else if own[g] == c {
            nb[g]
        } else {
            own[g]
        });
    }
    group
}

#[test]
fn levels_equal_group_level() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (mname, m) in meshes() {
            let g = TILTED;
            let up = up_of(g);
            let surface = &surfaces()[1];
            let alpha = (surface.1)(&m, g);
            let dev = dev_for(&ctx, &m, p);
            let i = input(&m, g, &alpha, p);
            let lg = level_gravity(&dev, &m, &i);
            let a = arrays(&dev, &i);
            lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
            let got = lg.levels().download().unwrap();
            let cells = &i.tp.alpha.cells;
            let (mut worst, mut n) = (0.0f64, 0);
            for c in 0..m.n_cells() {
                if !(cells[c] > 1e-10 && cells[c] < 1.0 - 1e-10) {
                    continue;
                }
                let group = cpu_group(&m, up, c);
                let want = init::group_level(&m, &group, up, cells);
                // against the height of the cell
                let pts = m.mesh.points();
                let (lo, hi) = m.mesh.cell_face_points(c).map(|q| dot(pts[q], up)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), h| (a.min(h), b.max(h)));
                let d = (got[c] - want).abs() / (hi - lo);
                worst = worst.max(d);
                n += 1;
            }
            let limit = if p == Precision::F64 { 1e-11 } else { 1e-4 };
            println!("{p:?} {mname:<20} {n:>5} cut cells: largest level difference {worst:.2e} of a cell height");
            assert!(n > 0);
            assert!(worst <= limit, "{p:?} {mname}: the levels differ from group_level by {worst:e} of a cell height");
        }
    }
}

/// A flat surface at height `l` along `up`: every cut cell sees the plane, the face fluxes are the differences of the
/// balanced hydrostatic potential of that plane, and so no corner of the mesh drives a current.
#[test]
fn a_flat_surface_gives_the_plane_and_the_balanced_flux() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (mname, m) in meshes() {
            for g in [AXIS, TILTED] {
                let up = up_of(g);
                let level = dot(up, [0.5, 0.5, 0.5]) + 0.0173;
                let alpha = flat(&m, up, level);
                let dev = dev_for(&ctx, &m, p);
                let i = input(&m, g, &alpha, p);
                let lg = level_gravity(&dev, &m, &i);
                let a = arrays(&dev, &i);
                let got = lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
                let levels = lg.levels().download().unwrap();
                let cells = &i.tp.alpha.cells;
                let pts = m.mesh.points();
                let mut worst_level = 0.0f64;
                let cut = |c: usize| cells[c] > 1e-10 && cells[c] < 1.0 - 1e-10;
                for c in (0..m.n_cells()).filter(|&c| cut(c)) {
                    let (lo, hi) = m.mesh.cell_face_points(c).map(|q| dot(pts[q], up)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), h| (a.min(h), b.max(h)));
                    worst_level = worst_level.max((levels[c] - level).abs() / (hi - lo));
                }
                // the balanced flux of the plane: (Phi_n - Phi_o) |S|^2/(d.S) rAU on every face next to a cut cell
                let ph = i.tp.settings.phases;
                let gg = norm(g);
                let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
                let (sf, cc) = (m.mesh.face_areas(), m.mesh.cell_centres());
                let phi = |c: usize| {
                    let h = dot(cc[c], up);
                    let side = if h < level { ph.rho_water } else { ph.rho_air };
                    (i.tp.rho[c] - side) * gg * h + (side - ph.rho_air) * gg * level
                };
                let mut want = vec![0.0; m.mesh.n_faces()];
                for f in 0..m.n_internal() {
                    let (o, n) = (own[f], nb[f]);
                    if cut(o) || cut(n) {
                        let coef = dot(sf[f], sf[f]) / dot(m.delta[f], sf[f]);
                        want[f] = (phi(n) - phi(o)) * coef * i.r_auf[f];
                    }
                }
                let d = rel_diff(&got, &want);
                println!("{p:?} {mname:<20} {:<14} levels {worst_level:.2e} of a cell height, balanced flux differs by {d:.2e}", if g == AXIS { "axis gravity" } else { "tilted gravity" });
                let (lim_level, lim_flux) = if p == Precision::F64 { (1e-10, 1e-9) } else { (1e-4, 1e-5) };
                assert!(worst_level <= lim_level, "{p:?} {mname}: a cut cell's level is {worst_level:e} cell heights from the plane");
                assert!(d <= lim_flux, "{p:?} {mname}: the flux is not the balanced one of the plane ({d:e})");
            }
        }
    }
}

// ---- the thresholds, the empty cases ------------------------------------------------------------------------

/// A column of 24 cells with phase fractions on both sides of the thresholds of a cut cell.
#[test]
fn the_cut_thresholds_are_the_cpus() {
    let Some(ctx) = device() else { return };
    let m = mesh3([3, 24, 3], [1.0; 3], CellShape::Hex, 0.0);
    let ny = 24;
    let id = |i: usize, j: usize, k: usize| i + 3 * (j + ny * k);
    // layers from the bottom: water, then values around 1 - 1e-10, 0.5, 1e-10, then air
    let layer: [f64; 24] = [
        1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 - 1e-11, 1.0 - 5e-11, 1.0 - 2e-10, 1.0 - 1e-9, 0.9, 0.5, 0.1, 1e-9, 2e-10, 5e-11, 1e-11, 0.0, 0.0, 0.0, 0.0, 0.0,
    ];
    let mut alpha = vec![0.0; m.n_cells()];
    for k in 0..3 {
        for j in 0..ny {
            for i in 0..3 {
                // the mesh numbers its cells with x fastest, then y, then z (checked below by the count)
                alpha[id(i, j, k)] = layer[j];
            }
        }
    }
    // the first test of the numbering: the cells of one layer share the height of their centres
    let cc = m.mesh.cell_centres();
    for j in 0..ny {
        for (i, k) in [(0, 0), (2, 2), (1, 1)] {
            assert!((cc[id(i, j, k)][1] - (j as f64 + 0.5) / ny as f64).abs() < 1e-12, "the cells are not numbered x, y, z");
        }
    }
    // gravity along -y: the layers are level
    let mut worst = 0.0f64;
    for p in precisions(&ctx) {
        let mut a = alpha.clone();
        if p == Precision::F32 {
            // in 32 bits 1 - 1e-9 is 1 and 1e-9 stays: keep to what the single-precision numbers hold apart
            for x in a.iter_mut() {
                if *x > 1.0 - 1e-6 || *x < 1e-6 {
                    *x = x.round();
                }
            }
        }
        let (d, nonzero, cut) = compare(&ctx, p, &m, AXIS, &a);
        println!("{p:?}: {cut} cut cells, {nonzero} faces with flux, difference {d:.2e}");
        assert!(d <= tol(p), "{p:?}: {d:e}");
        assert!(nonzero > 0 && cut > 0);
        worst = worst.max(d);
    }
    println!("thresholds: largest difference {worst:.2e}");
}

#[test]
fn nothing_cut_means_no_flux() {
    let Some(ctx) = device() else { return };
    let m = mesh3([6, 6, 6], [1.0; 3], CellShape::Hex, 0.1);
    for p in precisions(&ctx) {
        for value in [0.0, 1.0] {
            let alpha = vec![value; m.n_cells()];
            let dev = dev_for(&ctx, &m, p);
            let i = input(&m, AXIS, &alpha, p);
            let lg = level_gravity(&dev, &m, &i);
            let a = arrays(&dev, &i);
            let got = lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
            assert!(got.iter().all(|&x| x == 0.0), "{p:?}: uniform alpha {value} gives a flux");
            assert!(i.tp.level_gravity_flux(&i.r_auf).iter().all(|&x| x == 0.0));
        }
        // water and air side by side with no cell cut: the crossing of alpha = 1/2 between the centres is the level
        let alpha: Vec<f64> = m.mesh.cell_centres().iter().map(|c| if c[1] < 0.5 { 1.0 } else { 0.0 }).collect();
        let (d, nonzero, cut) = compare(&ctx, p, &m, AXIS, &alpha);
        println!("{p:?}: a sharp surface, {cut} cut cells, {nonzero} faces with flux, difference {d:.2e}");
        assert_eq!(cut, 0);
        assert!(nonzero > 0 && d <= tol(p), "{p:?}: {d:e}");
    }
}

// ---- refusals, counts, the caller's encoder -------------------------------------------------------------------

#[test]
fn refusals_name_what_the_device_does_not_do() {
    let Some(ctx) = device() else { return };
    let m = mesh3([5, 5, 5], [1.0; 3], CellShape::Hex, 0.0);
    let dev = dev_for(&ctx, &m, Precision::F32);
    let ph = Phases::water_air();
    // no gravity: there is no level
    let e = GpuLevelGravity::new(&dev, &m, [0.0; 3], ph.rho_water, ph.rho_air).err().expect("zero gravity is refused");
    assert!(e.contains("non-zero gravity"), "{e}");
    // another mesh than the device's
    let other = mesh3([5, 5, 6], [1.0; 3], CellShape::Hex, 0.0);
    let e = GpuLevelGravity::new(&dev, &other, AXIS, ph.rho_water, ph.rho_air).err().expect("another mesh is refused");
    assert!(e.contains("not the one"), "{e}");
    // a cell whose group is too large: the limit of 2 distinct cells refuses any interior cell, and names it
    let e = GpuLevelGravity::new_with_group_limit(&dev, &m, AXIS, ph.rho_water, ph.rho_air, 2).err().expect("a large group is refused");
    assert!(e.contains("has 3 distinct cells") && e.contains("cell "), "{e}");
    // a limit above the kernel's
    assert!(GpuLevelGravity::new_with_group_limit(&dev, &m, AXIS, ph.rho_water, ph.rho_air, gpu::LEVEL_MAX_GROUP + 1).is_err());
    // buffers of the wrong size or precision
    let lg = GpuLevelGravity::new(&dev, &m, AXIS, ph.rho_water, ph.rho_air).unwrap();
    let alpha = dev.field_uniform("alpha", 0.0, Bc::ZeroGradient).unwrap();
    let rho = dev.cell_scalar("rho").unwrap();
    let r_auf = dev.face_scalar("rauf").unwrap();
    let short = dev.cell_scalar("short").unwrap();
    let e = lg.flux(&dev, &alpha, &rho, &short).expect_err("rAUf of the wrong length is refused");
    assert!(e.contains("rAUf"), "{e}");
    if ctx.f64 {
        let dev64 = dev_for(&ctx, &m, Precision::F64);
        let rho64 = dev64.cell_scalar("rho").unwrap();
        let e = lg.flux(&dev, &alpha, &rho64, &r_auf).expect_err("a 64-bit density in a 32-bit device is refused");
        assert!(e.contains("density"), "{e}");
        // the operators of the other precision or of another mesh are not the ones it was made for
        let e = lg.flux(&dev64, &alpha, &rho, &r_auf).expect_err("the other precision's operators are refused");
        assert!(e.contains("not the ones"), "{e}");
    }
    let other = mesh3([5, 5, 6], [1.0; 3], CellShape::Hex, 0.0);
    let dev_other = dev_for(&ctx, &other, Precision::F32);
    let e = lg.flux(&dev_other, &alpha, &rho, &r_auf).expect_err("the operators of another mesh are refused");
    assert!(e.contains("not the ones"), "{e}");
    println!("refusals: ok");
}

/// What a step pays: the plan is two dispatches in the caller's encoder, no submission and no read-back; the
/// plans are found again; a second run gives the same bits; the flux of the caller's own encoder is the helper's.
#[test]
fn host_cost_and_the_callers_encoder() {
    let Some(ctx) = device() else { return };
    let m = mesh3([10, 10, 10], [1.0; 3], CellShape::Hex, 0.2);
    for p in precisions(&ctx) {
        let dev = dev_for(&ctx, &m, p);
        let alpha = (surfaces()[1].1)(&m, AXIS);
        let i = input(&m, AXIS, &alpha, p);
        let lg = level_gravity(&dev, &m, &i);
        let a = arrays(&dev, &i);
        let out = dev.face_scalar("phig").unwrap();
        // the plan: encoding into the caller's encoder does not submit, and is two dispatches in one pass
        gpu::reset_stats();
        let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("caller") });
        lg.plan(&dev, &mut enc, &a.alpha, &a.rho, &a.r_auf, &out).unwrap();
        let s = gpu::stats();
        assert_eq!((s.submits, s.readbacks, s.dispatches, s.passes), (0, 0, 2, 1), "{p:?}: {s:?}");
        ctx.submit(enc);
        let first = out.download().unwrap();
        // the same plan again with the same buffers: the plans are kept, the encoding costs the same
        gpu::reset_stats();
        let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("caller") });
        lg.plan(&dev, &mut enc, &a.alpha, &a.rho, &a.r_auf, &out).unwrap();
        let s = gpu::stats();
        assert_eq!((s.submits, s.readbacks, s.dispatches, s.writes), (0, 0, 2, 0), "{p:?}: {s:?}");
        ctx.submit(enc);
        let second = out.download().unwrap();
        assert_eq!(first, second, "{p:?}: a second run gives other bits");
        // the helper: one submission and one read-back, the same numbers
        gpu::reset_stats();
        let helper = lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
        let s = gpu::stats();
        assert_eq!((s.submits, s.readbacks, s.dispatches), (2, 1, 2), "{p:?}: {s:?}");
        assert_eq!(helper, first);
        // as a plan to chain with others
        let steps = lg.steps(&dev, &a.alpha, &a.rho, &a.r_auf, &out).unwrap();
        assert_eq!(steps.kernels(), vec!["k_lg_level", "k_lg_face"]);
        // a changed alpha is seen by the next run (the plans bind buffers, not values)
        a.alpha.set_cells(&vec![0.0; m.n_cells()]).unwrap();
        let none = lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
        // the density is still that of the old alpha: the faces between unequal densities see no level
        assert!(none.iter().all(|&x| x == 0.0), "{p:?}: alpha without a cut cell and without the crossing still gives a flux");
        println!("{p:?}: plan = 2 dispatches, 0 submissions, 0 read-backs; helper = 2 submissions (run, read), 1 read-back");
    }
}

/// Several cases chained in one encoder with different buffers, as a flow step with two correctors would.
#[test]
fn two_buffer_sets_do_not_mix() {
    let Some(ctx) = device() else { return };
    let m = mesh3([8, 8, 8], [1.0; 3], CellShape::Hex, 0.15);
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let dev = dev_for(&ctx, &m, p);
    let surf = surfaces();
    let a1 = (surf[0].1)(&m, AXIS);
    let a2 = (surf[1].1)(&m, AXIS);
    let (i1, i2) = (input(&m, AXIS, &a1, p), input(&m, AXIS, &a2, p));
    let lg = level_gravity(&dev, &m, &i1);
    let (x1, x2) = (arrays(&dev, &i1), arrays(&dev, &i2));
    let (o1, o2) = (dev.face_scalar("o1").unwrap(), dev.face_scalar("o2").unwrap());
    // the levels are shared (the module's own array): the second set's steps run after the first's, in one encoder,
    // and their passes are ordered, so both fluxes are right
    let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("two") });
    lg.plan(&dev, &mut enc, &x1.alpha, &x1.rho, &x1.r_auf, &o1).unwrap();
    lg.plan(&dev, &mut enc, &x2.alpha, &x2.rho, &x2.r_auf, &o2).unwrap();
    ctx.submit(enc);
    let (g1, g2) = (o1.download().unwrap(), o2.download().unwrap());
    let (w1, w2) = (i1.tp.level_gravity_flux(&i1.r_auf), i2.tp.level_gravity_flux(&i2.r_auf));
    let (d1, d2) = (rel_diff(&g1, &w1), rel_diff(&g2, &w2));
    println!("two sets in one encoder: {d1:.2e}, {d2:.2e}");
    assert!(d1 <= tol(p) && d2 <= tol(p), "{d1:e} {d2:e}");
    assert!(max_abs(&g1) > 0.0 && max_abs(&g2) > 0.0);
}

// ---- noisy fields, grids of workgroups ------------------------------------------------------------------------

/// A phase fraction that jumps about at random from cell to cell (pure water, pure air, anything between): the groups
/// then hold water above air, nothing cut next to everything cut, and the iteration meets all of its early exits.
fn noise(n: usize, seed: u64) -> Vec<f64> {
    let mut s = seed;
    let mut next = move || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 11) as f64) / ((1u64 << 53) as f64)
    };
    (0..n)
        .map(|_| {
            let u = next();
            if u < 0.25 {
                0.0
            } else if u < 0.5 {
                1.0
            } else if u < 0.55 {
                1e-6 * next()
            } else if u < 0.6 {
                1.0 - 1e-6 * next()
            } else {
                next()
            }
        })
        .collect()
}

#[test]
fn random_fields_match_the_cpu() {
    let Some(ctx) = device() else { return };
    let cases = [
        ("skewed hexahedra", mesh3([10, 10, 10], [1.0, 1.0, 2.0], CellShape::Hex, 0.3)),
        ("skewed tetrahedra", mesh3([6, 6, 6], [1.0; 3], CellShape::Tet, 0.2)),
        ("polyhedra", mesh3([8, 8, 8], [1.0; 3], CellShape::Poly, 0.1)),
        ("2D prisms", mesh2([20, 20], CellShape::Prism, 0.0)),
    ];
    for p in precisions(&ctx) {
        for (name, m) in &cases {
            for (k, g) in [AXIS, TILTED].into_iter().enumerate() {
                let alpha = noise(m.n_cells(), 7 + k as u64);
                let (d, nonzero, cut) = compare(&ctx, p, m, g, &alpha);
                println!("{p:?} {name:<18} gravity {k}: {cut} cut cells of {}, {nonzero} faces with flux, difference {d:.2e}", m.n_cells());
                assert!(d <= tol(p), "{p:?} {name}: {d:e}");
            }
        }
    }
}

/// Traces of the other fluid, by themselves in water or in air and on both sides of a level surface. The level of a column of
/// cells counts by how clearly it is cut, so what is left here is the traces' own weight, a small part of the usual flux.
#[test]
fn traces_match_the_cpu() {
    let Some(ctx) = device() else { return };
    let cases = [
        ("skewed hexahedra", mesh3([10, 10, 10], [1.0, 1.0, 2.0], CellShape::Hex, 0.3)),
        ("thin layers", mesh3([6, 20, 6], [1.0, 40.0, 1.0], CellShape::Hex, 0.2)),
        ("skewed tetrahedra", mesh3([6, 6, 6], [1.0; 3], CellShape::Tet, 0.2)),
        ("2D prisms", mesh2([20, 20], CellShape::Prism, 0.0)),
    ];
    for p in precisions(&ctx) {
        for (name, m) in &cases {
            let whole = |a: f64| vec![a; m.n_cells()];
            for (what, pure) in [("in water", whole(1.0)), ("in air", whole(0.0)), ("beside a surface", flat(m, up_of(AXIS), 0.5173))] {
                for trace in [1e-9, 1e-6, 1e-3, 0.03] {
                    // more in some cells than in others, and none in every third
                    let with = |(c, a): (usize, &f64)| a.clamp(trace * [0.0, 0.3, 1.0][c % 3], 1.0 - trace * [0.0, 0.3, 1.0][c % 3]);
                    let alpha: Vec<f64> = pure.iter().enumerate().map(with).collect();
                    let (d, nonzero, cut) = compare(&ctx, p, m, AXIS, &alpha);
                    println!("{p:?} {name:<18} {trace:e} {what}: {cut} cut cells of {}, {nonzero} faces with flux, difference {d:.2e}", m.n_cells());
                    // 32-bit numbers have the density of water to 3e-8 of itself, and a trace's weight is a small difference from it
                    let digits = if p == Precision::F32 { 3e-8 / trace } else { 0.0 };
                    assert!(cut > 0 || digits > 1.0, "{p:?} {name}: no traces");
                    assert!(d <= tol(p) + digits, "{p:?} {name}, {trace:e} {what}: {d:e}");
                }
            }
        }
    }
}

/// With a device that allows few workgroups along a dimension the dispatches are grids (the meshes of over 16 million
/// cells on a device with 65535 workgroups); the kernels' indexing must follow.
#[test]
fn grids_of_workgroups() {
    let Some(ctx) = device() else { return };
    let m = mesh3([12, 12, 12], [1.0; 3], CellShape::Hex, 0.2);
    for p in precisions(&ctx) {
        let g = TILTED;
        let alpha = (surfaces()[1].1)(&m, g);
        let i = input(&m, g, &alpha, p);
        let want = i.tp.level_gravity_flux(&i.r_auf);
        let mut dev = dev_for(&ctx, &m, p);
        dev.max_groups = 3;
        let lg = level_gravity(&dev, &m, &i);
        let a = arrays(&dev, &i);
        let got = lg.flux(&dev, &a.alpha, &a.rho, &a.r_auf).unwrap();
        let d = rel_diff(&got, &want);
        println!("{p:?}: workgroups in grids of 3, difference {d:.2e}");
        assert!(d <= tol(p), "{p:?}: {d:e}");
        assert!(max_abs(&got) > 0.0);
    }
}

/// A mesh of 28 000 cells: many workgroups, a surface that crosses all of them, both precisions.
#[test]
fn a_larger_mesh() {
    let Some(ctx) = device() else { return };
    let m = mesh3([30, 30, 30], [1.0, 1.0, 1.0], CellShape::Hex, 0.25);
    for p in precisions(&ctx) {
        for g in [AXIS, TILTED] {
            let alpha = (surfaces()[1].1)(&m, g);
            let (d, nonzero, cut) = compare(&ctx, p, &m, g, &alpha);
            println!("{p:?} {} cells, {cut} cut, {nonzero} faces with flux, difference {d:.2e}", m.n_cells());
            assert!(cut > 500 && d <= tol(p), "{p:?}: {d:e}");
        }
    }
}
