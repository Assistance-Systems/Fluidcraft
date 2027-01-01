//! What the KCS hull-resistance case (`fv/examples/kcs.rs --fixed`) asks of the two-phase solver every step, on the device
//! ([`GpuTwoPhase`]) against the CPU's ([`TwoPhase`]) step by step from the same state: the inlet speed ramp
//! (`set_patch_velocity`, the damping target, the frame acceleration of the accelerating tank), the damping zones, the
//! force of the fluid on a locked wall body read after every step (`FreeSurfaceRun::wall_force_parts`), the Courant
//! numbers and the time step from them (`stable_dt`, `auto_alpha_substeps`), the mass error and the water volume, with
//! level gravity, k-ω SST with the all-y+ wall treatment, the non-orthogonal corrector, Euler and BDF2, in 64-bit
//! numbers (about 1e-8: the solves agree to their tolerance, see `tight`) and 32-bit numbers (about 1e-3).
//!
//! The body is a box in a small tank (the octree mesher's hexahedra and polyhedra, with prism layers on the hull in one
//! case), which pierces the water surface and whose wall is split in a wet and a dry patch as the KCS case does.
//! Skipped (with a message) where there is no adapter; on a machine without a GPU run them on a software Vulkan device
//! with `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_twophase_kcs --release`.
#![cfg(feature = "gpu")]
#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::amg::AmgSettings;
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoPhase, GpuTwoPhaseOptions, Kernels, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{with_transport_controls, Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{DampingZone, Phases, Settings, StepReport};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, FreeSurfaceBand, OctreeSpec, Surface};
use fluidcraft_mesh::{PatchKind, PolyMesh, V3};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::{Arc, Mutex};

// ---- the device -------------------------------------------------------------------------------------------------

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

fn amg() -> AmgSettings {
    AmgSettings { max_coarse: 40, ..AmgSettings::default() }
}

fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(GpuMesh::upload(ctx, m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, m, p).unwrap());
    FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap()
}

fn gpu_for(ctx: &Arc<GpuContext>, s: &TwoPhase, p: Precision) -> GpuTwoPhase {
    let dev = dev_for(ctx, &s.m, p);
    let options = GpuTwoPhaseOptions { pressure: DeviceMethod::PcgAmg(amg()), ..GpuTwoPhaseOptions::default() };
    let mut g = GpuTwoPhase::from_device(dev, s, options).unwrap_or_else(|e| panic!("the device did not take the case: {e}"));
    if let Some(t) = g.turb.as_mut() {
        t.controls = transport_controls(p);
    }
    g
}

/// Every linear solve of both solvers to the same tolerance (the answers of a solve then agree to a few times it, and so
/// do the steps that follow); the level gravity and the rest of `base` as given.
fn tight(base: Settings, p: Precision) -> Settings {
    Settings {
        pressure_tolerance: match p {
            // tight, because with prism layers thinned to an eighth of their height the Courant number of the
            // thinnest cells magnifies what a solve leaves (at 1e-13 and 2e-6 the two differed by 3e-8 and fivefold)
            Precision::F64 => 1e-14,
            Precision::F32 => 2e-7,
        },
        pressure_final_rel_tol: 0.0,
        corrector_rel_tol: 0.0,
        predictor_rel_tol: 0.0,
        ..base
    }
}

/// The turbulence equations' solves: tighter than the flow's (see `gpu_twophase.rs`); the CPU's are always as tight as
/// 64-bit numbers allow.
fn transport_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

// ---- the comparison ---------------------------------------------------------------------------------------------

/// Largest difference over the largest value of `b` (at least `floor`).
fn maxdiff(a: &[f64], b: &[f64], floor: f64) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(floor, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

#[derive(Clone, Copy)]
struct Tol {
    fields: f64,
    report: f64,
    turb: f64,
}

/// The limits: `loose` multiplies the 32-bit ones (a flow that starts from rest carries the round-off of the water's
/// pressure in the air cells, see `gpu_twophase.rs`), `turb_loose` the 64-bit one of k, ω and ν_t (the model on cells of
/// very different sizes and thin prism layers agrees less closely than the flow: see the layered mesh).
fn tol(p: Precision, loose: f64, turb_loose: f64) -> Tol {
    match p {
        Precision::F64 => Tol { fields: 1e-8, report: 1e-8, turb: 1e-8 * turb_loose },
        Precision::F32 => Tol { fields: 2e-3 * loose, report: 2e-3 * loose, turb: 3e-2 * loose },
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Diff {
    u: f64,
    p: f64,
    alpha: f64,
    flux: f64,
    rho: f64,
    turb: f64,
}

impl Diff {
    fn worst(&self) -> f64 {
        self.u.max(self.p).max(self.alpha).max(self.flux).max(self.rho)
    }
    fn max(self, o: Diff) -> Diff {
        Diff { u: self.u.max(o.u), p: self.p.max(o.p), alpha: self.alpha.max(o.alpha), flux: self.flux.max(o.flux), rho: self.rho.max(o.rho), turb: self.turb.max(o.turb) }
    }
}

/// The state of the device against the CPU's (see `gpu_twophase.rs`: velocity against its largest value, p_rgh against its
/// largest, α absolute, the flux against the largest face flux, ρ).
fn field_diff(s: &TwoPhase, g: &GpuTwoPhase) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(0.1, f64::max);
    let fscale = 0.1 * s.m.mesh.face_areas().iter().map(|a| fluidcraft_mesh::geom::norm(*a)).fold(0.0, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let alpha = g.alpha_cells().unwrap().iter().zip(&s.alpha.cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    // a closed tank fixes p_rgh by one cell only: compare up to the constant
    let closed = s.m.mesh.patches().iter().all(|p| p.kind != PatchKind::Patch);
    let gp = g.pressure().unwrap();
    let shift = if closed { gp.iter().zip(&s.p_rgh.cells).map(|(a, b)| a - b).sum::<f64>() / gp.len() as f64 } else { 0.0 };
    let gp: Vec<f64> = gp.iter().map(|x| x - shift).collect();
    Diff {
        u: du,
        p: maxdiff(&gp, &s.p_rgh.cells, 1.0),
        alpha,
        flux: maxdiff(&g.face_flux().unwrap(), &s.flux, fscale),
        rho: maxdiff(&g.density().unwrap(), &s.rho, 1.0),
        turb: turbulence_diff(s, g),
    }
}

fn turbulence_diff(s: &TwoPhase, g: &GpuTwoPhase) -> f64 {
    let (Some(t), Some(d)) = (s.turbulence.as_ref(), g.turb.as_ref()) else { return 0.0 };
    let k = maxdiff(&d.k.cells.download().unwrap(), t.k().unwrap(), 1e-300);
    let w = maxdiff(&d.omega.cells.download().unwrap(), &t.omega().unwrap(), 1e-300);
    let nut = maxdiff(&d.nut.download().unwrap(), t.nut(), 1e-300);
    k.max(w).max(nut)
}

/// The numbers of a step report that do not depend on the solves' round-off (see `gpu_twophase.rs`).
fn report_diff(name: &str, step: usize, c: &StepReport, g: &StepReport, t: f64) {
    let near = |what: &str, a: f64, b: f64, floor: f64| {
        let d = (a - b).abs() / b.abs().max(floor);
        assert!(d < t, "{name} step {step}: {what} {a} against the CPU's {b} ({d:.2e})");
    };
    near("courant", g.courant, c.courant, 0.1);
    near("interface courant", g.interface_courant, c.interface_courant, 0.1);
    near("alpha min", g.alpha.min, c.alpha.min, 1.0);
    near("alpha max", g.alpha.max, c.alpha.max, 1.0);
    near("water volume", g.alpha.volume, c.alpha.volume, 1e-12);
    near("boundary outflow", g.alpha.boundary_outflow, c.alpha.boundary_outflow, 1e-4);
    let (gs, cs) = (g.alpha.sub_cycles, c.alpha.sub_cycles);
    assert!(if t > 1e-6 { gs.abs_diff(cs) <= 1 } else { gs == cs }, "{name} step {step}: α sub-cycles {gs} against the CPU's {cs}");
    near("max speed", g.max_speed, c.max_speed, 0.1);
    near("mass error", g.mass_error, c.mass_error, 1.0);
    assert!(!g.pressure_hit_max_iter, "{name} step {step}: the pressure solve ran out of iterations");
}

// ---- the KCS tank -----------------------------------------------------------------------------------------------

/// The mesh of the body and its tank.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Mesh {
    /// The box on a uniform grid: hexahedra only.
    Hex,
    /// Refined at the hull and in a free-surface band: hexahedra and polyhedra (hanging nodes).
    Poly,
    /// The refined mesh with prism layers on the hull.
    PolyLayers,
}

const SPEED: f64 = 0.5;
const RAMP: f64 = 0.05;
const LEVEL: f64 = 0.5;
const NU: f64 = 1e-6;
const RHO: f64 = 999.5;

/// The triangles of the box `lo..hi`, normals out.
fn box_triangles(lo: V3, hi: V3) -> Vec<[V3; 3]> {
    let c = |x: usize, y: usize, z: usize| [[lo[0], hi[0]][x], [lo[1], hi[1]][y], [lo[2], hi[2]][z]];
    let faces: [([V3; 4], V3); 6] = [
        ([c(0, 0, 0), c(0, 1, 0), c(0, 1, 1), c(0, 0, 1)], [-1.0, 0.0, 0.0]),
        ([c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], [1.0, 0.0, 0.0]),
        ([c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], [0.0, -1.0, 0.0]),
        ([c(0, 1, 0), c(1, 1, 0), c(1, 1, 1), c(0, 1, 1)], [0.0, 1.0, 0.0]),
        ([c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0)], [0.0, 0.0, -1.0]),
        ([c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], [0.0, 0.0, 1.0]),
    ];
    let mut t = Vec::new();
    for (q, out) in faces {
        let (a, b, d) = (q[0], q[1], q[3]);
        let n = [(b[1] - a[1]) * (d[2] - a[2]) - (b[2] - a[2]) * (d[1] - a[1]), (b[2] - a[2]) * (d[0] - a[0]) - (b[0] - a[0]) * (d[2] - a[2]), (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0])];
        let q = if n[0] * out[0] + n[1] * out[1] + n[2] * out[2] > 0.0 { q } else { [q[3], q[2], q[1], q[0]] };
        t.push([q[0], q[1], q[2]]);
        t.push([q[0], q[2], q[3]]);
    }
    t
}

fn kcs_mesh(kind: Mesh) -> PolyMesh {
    // a tank 2.4 x 0.8 x 0.8 m, base cells 0.2 m; the body 0.6 x 0.4 x 0.4 m with its top above the water at LEVEL
    let tris = box_triangles([0.8, 0.2, 0.2], [1.4, 0.6, 0.6]);
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [2.4, 0.8, 0.8], 0.2);
    spec.buffer_layers = 1;
    spec.surfaces.push(Surface { name: "hull".into(), triangles: tris, size: if kind == Mesh::Hex { None } else { Some(0.1) }, remove_inside: true });
    if kind != Mesh::Hex {
        spec.band = Some(FreeSurfaceBand { z: LEVEL, half_thickness: 0.1, dz: 0.05, dx: 0.1, horizontal: None, wave_height: 0.0 });
        spec.band_flat_outside = true;
    }
    let mesh = generate(&spec).expect("octree mesh").mesh;
    // the wet and the dry hull, as the KCS case splits them
    let mesh = mesh.split_patch("hull", "hull-dry", |c| c[2] > LEVEL + 0.02).expect("split the hull");
    if kind == Mesh::PolyLayers {
        let spec = LayerSpec { patches: vec!["hull".into()], layers: 2, first: 0.004, ratio: 1.3, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 89.0 };
        match add_layers(&mesh, &spec) {
            Ok((m, r)) => {
                println!("prism layers: {r:?}");
                return m;
            }
            Err(e) => println!("no prism layers: {e}"),
        }
    }
    mesh
}

/// The KCS case in small: water enters at x+ with the ramped speed (the inlet keeps the still level), leaves through a
/// hydrostatic outlet at x-, slip floor and sides, the top open, calm water at LEVEL, damping zones at the outlet and the
/// side that relax to the ramped inflow, k-ω SST with the all-y+ treatment (when `turbulence`).
fn kcs_tank(p: Precision, kind: Mesh, base: Settings, turbulence: bool) -> TwoPhase {
    let phases = Phases { rho_water: RHO, rho_air: 1.225, mu_water: NU * RHO, mu_air: 1.79e-5 };
    let settings = tight(Settings { phases, gravity: [0.0, 0.0, -9.80665], non_orth_correctors: 1, ..base }, p);
    let u = [-SPEED, 0.0, 0.0];
    let bcs = [
        ("domain/x+", FreeSurfaceBc::InletLevel { velocity: u, level: LEVEL }),
        ("domain/x-", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: LEVEL }),
        ("domain/y-", FreeSurfaceBc::Slip),
        ("domain/y+", FreeSurfaceBc::Slip),
        ("domain/z-", FreeSurfaceBc::Slip),
        ("domain/z+", FreeSurfaceBc::Atmosphere(0.0)),
        ("hull", FreeSurfaceBc::Wall([0.0; 3])),
        ("hull-dry", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut s = TwoPhase::new(FvMesh::new(kcs_mesh(kind)), &bcs, settings).expect("the case");
    s.set_calm_water(LEVEL);
    s.set_patch_velocity("domain/x+", [0.0; 3]);
    s.set_damping_target([0.0; 3]);
    s.add_damping_zone(DampingZone { start: [0.8, 0.0, 0.0], direction: [-1.0, 0.0, 0.0], length: 0.8, strength: 4.0 });
    s.add_damping_zone(DampingZone { start: [0.0, 0.5, 0.0], direction: [0.0, 1.0, 0.0], length: 0.3, strength: 4.0 });
    if turbulence {
        s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(SPEED, 0.01, 10.0, NU), &[]).expect("SST");
    }
    s
}

/// The inflow speed f, and its rate of change, the ramp of the KCS example at the time `t`.
fn ramp(t: f64) -> (f64, f64) {
    let r = (t / RAMP).min(1.0);
    let f = (0.5 - 0.5 * (PI * r).cos()) * SPEED;
    let dfdt = if r < 1.0 { 0.5 * PI / RAMP * (PI * r).sin() * SPEED } else { 0.0 };
    (f, dfdt)
}

/// What the KCS loop does to the CPU solver before a step.
fn ramp_cpu(s: &mut TwoPhase, t_new: f64) {
    let (f, dfdt) = ramp(t_new);
    s.set_patch_velocity("domain/x+", [-f, 0.0, 0.0]);
    s.set_damping_target([-f, 0.0, 0.0]);
    s.set_frame_acceleration([-dfdt, 0.0, 0.0]);
}

/// The same on the device.
fn ramp_gpu(g: &mut GpuTwoPhase, t_new: f64) {
    let (f, dfdt) = ramp(t_new);
    g.set_patch_velocity("domain/x+", [-f, 0.0, 0.0]).unwrap();
    g.set_damping_target([-f, 0.0, 0.0]);
    g.set_frame_acceleration([-dfdt, 0.0, 0.0]);
}

const HULL: [&str; 2] = ["hull", "hull-dry"];

/// The force of the fluid on the wall patches `names` from the CPU's face tractions, as `FreeSurfaceRun::wall_force_parts`
/// sums them: (pressure part, viscous part).
fn cpu_force_parts(s: &TwoPhase, names: &[&str]) -> ([f64; 3], [f64; 3]) {
    let (mut fp, mut fv) = ([0.0; 3], [0.0; 3]);
    for p in s.m.mesh.patches().iter().filter(|p| names.contains(&p.name.as_str())) {
        for (_, a, b) in s.wall_tractions(&p.name) {
            for i in 0..3 {
                fp[i] += a[i];
                fv[i] += b[i];
            }
        }
    }
    (fp, fv)
}

/// The two forces against each other: (the pressure part, the viscous part), each against its own largest component.
fn force_diffs(g: ([f64; 3], [f64; 3]), c: ([f64; 3], [f64; 3])) -> (f64, f64) {
    let part = |a: &[f64; 3], b: &[f64; 3]| maxdiff(a, b, 1e-9);
    (part(&g.0, &c.0), part(&g.1, &c.1))
}

/// The worse of the two parts.
fn force_diff(g: ([f64; 3], [f64; 3]), c: ([f64; 3], [f64; 3])) -> f64 {
    let (p, v) = force_diffs(g, c);
    p.max(v)
}

/// The time step control of the KCS example in small: the flow Courant number up to 5, the free-surface Courant number up to
/// 5e-4 per α sub-step (the small number makes the steps sub-cycle), at most 4 sub-steps, steps up to 1e-2 s growing by 10 %.
const MAX_CO: f64 = 5.0;
const MAX_ICO: f64 = 5e-4;
const CAP: usize = 4;
const MAX_DT: f64 = 1e-2;
const GROWTH: f64 = 1.1;

/// The KCS loop on both solvers from the same state: the step from the Courant numbers of the flux (the CPU's, which the
/// device's must agree with), the ramp, the α sub-steps, the step, and after every step the fields, the report, the force
/// on the hull, the Courant numbers and the mass error. Returns the worst differences.
fn kcs_loop(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn(Precision) -> TwoPhase, p: Precision, steps: usize, loose: (f64, f64)) -> (Diff, f64, usize) {
    let mut s = make(p);
    let mut g = gpu_for(ctx, &s, p);
    g.set_force_patches(&HULL.map(String::from)).unwrap();
    let t = tol(p, loose.0, loose.1);
    let (mut worst, mut worst_force, mut max_sub) = (Diff::default(), 0.0f64, 1usize);
    let mut dt = 1e-3;
    let c0 = g.courant(1.0).unwrap();
    assert!(c0.0 == 0.0 && c0.1 == 0.0, "{name}: the water at rest has Courant numbers {c0:?}");
    for k in 0..steps {
        // the time step from the Courant numbers of the flux, and the α sub-steps
        let dt_c = s.stable_dt(MAX_CO, MAX_ICO * CAP as f64, (dt * GROWTH).min(MAX_DT));
        let dt_g = g.stable_dt(MAX_CO, MAX_ICO * CAP as f64, (dt * GROWTH).min(MAX_DT)).unwrap();
        assert!((dt_g - dt_c).abs() <= t.report * dt_c, "{name} step {k}: the device's stable step {dt_g} against the CPU's {dt_c}");
        dt = dt_c;
        let (cc, ci) = (s.courant(dt), g.courant(dt).unwrap());
        assert!((cc.0 - ci.0).abs() <= t.report * cc.0.max(0.1) && (cc.1 - ci.1).abs() <= t.report * cc.1.max(0.1), "{name} step {k}: Courant numbers {ci:?} against the CPU's {cc:?}");
        let n_c = s.auto_alpha_substeps(dt, MAX_ICO, CAP);
        let n_g = g.auto_alpha_substeps(dt, MAX_ICO, CAP).unwrap();
        assert!(if p == Precision::F64 { n_c == n_g } else { n_c.abs_diff(n_g) <= 1 }, "{name} step {k}: {n_g} α sub-steps against the CPU's {n_c}");
        s.settings.alpha_substeps = n_c;
        g.settings.alpha_substeps = n_c;
        max_sub = max_sub.max(n_c);
        let t_new = s.time + dt;
        ramp_cpu(&mut s, t_new);
        ramp_gpu(&mut g, t_new);
        let rc = with_transport_controls(transport_controls(Precision::F64), || s.step(dt));
        let rg = g.step(dt);
        report_diff(name, k, &rc, &rg, t.report);
        let d = field_diff(&s, &g);
        assert!(d.worst() < t.fields && d.turb < t.turb, "{name} ({p:?}) step {k}: the device differs from the CPU by {d:?} (limits {} and {} for the model)", t.fields, t.turb);
        // the force on the hull, read after the step (no submission or wait of its own)
        let before = gpu::stats();
        let (fg, fc) = (g.wall_force_parts().unwrap(), cpu_force_parts(&s, &HULL));
        let (co_g, mass_g, vol_g) = (g.courant(1.0).unwrap(), g.mass_error(), g.water_volume());
        let spent = gpu::stats().since(before);
        assert!(spent.submits == 0 && spent.readbacks == 0, "{name} step {k}: reading the force and the Courant numbers took {} submissions and {} read-backs", spent.submits, spent.readbacks);
        // the pressure part to the fields' limit; the viscous part, of a flow of centimetres per second at the start of the ramp,
        // is round-off in 32-bit numbers (the 64-bit rows check it to 1e-8)
        let (fpd, fvd) = force_diffs(fg, fc);
        let fvl = if p == Precision::F64 { t.fields } else { 0.2 };
        assert!(fpd < t.fields && fvd < fvl, "{name} ({p:?}) step {k}: force on the hull {fg:?} against the CPU's {fc:?} (pressure part {fpd:.2e}, viscous part {fvd:.2e})");
        let fd = fpd.max(fvd);
        // the Courant numbers of a flow in 32-bit numbers: the air's velocities are the round-off of the water's pressure
        let (tc, floor) = if p == Precision::F64 { (t.report, 0.1) } else { (0.3, 0.5) };
        let co_c = s.courant(1.0);
        assert!((co_g.0 - co_c.0).abs() <= tc * co_c.0.max(floor) && (co_g.1 - co_c.1).abs() <= tc * co_c.1.max(floor), "{name} step {k}: Courant numbers after the step {co_g:?} against the CPU's {co_c:?}");
        assert!((mass_g - s.mass_error()).abs() <= t.report.max(1e-9), "{name} step {k}: mass error {mass_g} against the CPU's {}", s.mass_error());
        assert!((vol_g - s.water_volume()).abs() <= t.report * s.water_volume(), "{name} step {k}: water volume {vol_g} against the CPU's {}", s.water_volume());
        worst = worst.max(d);
        worst_force = worst_force.max(fd);
    }
    let (fp, fv) = cpu_force_parts(&s, &HULL);
    println!(
        "{name} ({p:?}): {} cells, {steps} steps to t = {:.3} s, α sub-steps up to {max_sub}; worst difference u {:.1e} p {:.1e} α {:.1e} flux {:.1e} ρ {:.1e} k-ω-ν_t {:.1e}, hull force {:.1e}; Fx pressure {:.4e} viscous {:.4e} N",
        s.m.n_cells(),
        s.time,
        worst.u,
        worst.p,
        worst.alpha,
        worst.flux,
        worst.rho,
        worst.turb,
        worst_force,
        fp[0],
        fv[0]
    );
    (worst, worst_force, max_sub)
}

fn run_kcs(name: &str, kind: Mesh, settings: Settings, turbulence: bool, steps: usize, loose: (f64, f64)) {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let make = |p: Precision| kcs_tank(p, kind, settings, turbulence);
        kcs_loop(&format!("{name}, {kind:?}"), &ctx, &make, p, steps, loose);
    }
}

#[test]
fn kcs_pattern_hexahedra_bdf2_with_sst() {
    run_kcs("KCS pattern BDF2 SST", Mesh::Hex, Settings { time_scheme: TimeScheme::Bdf2, ..Settings::default() }, true, 10, (8.0, 1.0));
}

#[test]
fn kcs_pattern_hexahedra_euler_with_sst() {
    run_kcs("KCS pattern Euler SST", Mesh::Hex, Settings { time_scheme: TimeScheme::Euler, ..Settings::default() }, true, 8, (8.0, 1.0));
}

#[test]
fn kcs_pattern_polyhedra_bdf2_with_sst() {
    run_kcs("KCS pattern BDF2 SST", Mesh::Poly, Settings { time_scheme: TimeScheme::Bdf2, ..Settings::default() }, true, 8, (30.0, 10.0));
}

#[test]
fn kcs_pattern_polyhedra_with_prism_layers_euler_with_sst() {
    run_kcs("KCS pattern Euler SST", Mesh::PolyLayers, Settings { time_scheme: TimeScheme::Euler, ..Settings::default() }, true, 6, (50.0, 300.0));
}

#[test]
fn kcs_pattern_without_turbulence_and_with_the_plain_gravity_flux() {
    run_kcs("KCS pattern BDF2 laminar plain gravity", Mesh::Poly, Settings { time_scheme: TimeScheme::Bdf2, level_gravity: false, ..Settings::default() }, false, 8, (30.0, 1.0));
}

// ---- damping zones and the frame acceleration alone, in a 2D tank -----------------------------------------------------

/// A 2D tank (a wall all round, the top open) with a damping zone at its right end and a frame acceleration.
fn tank2(p: Precision, shape: CellShape, settings: Settings) -> TwoPhase {
    let (nx, ny, lx, ly) = (24, 12, 2.0, 1.0);
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [lx, ly], lx / nx as f64)
        .shape(shape)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, tight(Settings { gravity: [0.0, -9.81, 0.0], ..settings }, p)).unwrap();
    s.set_water(|x| x[1] < 0.5 + 0.05 * (-((x[0] - 0.8) / 0.2).powi(2)).exp());
    s.add_damping_zone(DampingZone { start: [1.2, 0.0, 0.0], direction: [1.0, 0.0, 0.0], length: 0.8, strength: 6.0 });
    s
}

#[test]
fn damping_zones_and_a_frame_acceleration_in_a_tank() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (shape, scheme, level_gravity) in [(CellShape::Hex, TimeScheme::Euler, false), (CellShape::Hex, TimeScheme::Bdf2, true), (CellShape::Poly, TimeScheme::Bdf2, false)] {
            let make = |p: Precision| tank2(p, shape, Settings { time_scheme: scheme, level_gravity, ..Settings::default() });
            let mut s = make(p);
            let mut g = gpu_for(&ctx, &s, p);
            let t = tol(p, 8.0, 1.0);
            let name = format!("damped tank {shape:?} {scheme:?} level gravity {level_gravity}");
            let mut worst = Diff::default();
            for k in 0..8 {
                // a target velocity and a frame acceleration that change from step to step, along and across the tank
                let target = [0.3 * k as f64, -0.15, 0.0];
                let accel = [4.0 - 0.8 * k as f64, 1.0, 0.0];
                s.set_damping_target(target);
                g.set_damping_target(target);
                s.set_frame_acceleration(accel);
                g.set_frame_acceleration(accel);
                let rc = s.step(2e-3);
                let rg = g.step(2e-3);
                report_diff(&name, k, &rc, &rg, t.report);
                let d = field_diff(&s, &g);
                assert!(d.worst() < t.fields, "{name} ({p:?}) step {k}: the device differs from the CPU by {d:?}");
                worst = worst.max(d);
            }
            println!("{name} ({p:?}): worst difference u {:.1e} p {:.1e} α {:.1e} flux {:.1e} ρ {:.1e}", worst.u, worst.p, worst.alpha, worst.flux, worst.rho);
            // the target velocity and the frame acceleration act: the same tank with the target at rest and no acceleration
            // moves differently
            let mut rest = make(p);
            for _ in 0..8 {
                rest.step(2e-3);
            }
            let moved = maxdiff(&s.u[0].cells, &rest.u[0].cells, 1e-12);
            assert!(moved > 1e-3, "{name}: the frame acceleration and the damping target changed the velocity by {moved:.1e} only");
            assert!(s.damping_rates().iter().any(|x| *x > 0.0));
            // the damping target and the frame acceleration come back with the state
            let mut back = make(p);
            g.to_host(&mut back).unwrap();
            assert_eq!(back.damping_target(), s.damping_target());
            assert_eq!(back.frame_acceleration(), s.frame_acceleration());
        }
    }
}

// ---- the host's cost of the outputs ---------------------------------------------------------------------------------------

/// The force on the hull and the Courant numbers come with the read-back that is there anyway: a step with the force patches
/// set costs the same submissions and waits as one without, with and without turbulence.
#[test]
fn the_force_and_courant_outputs_cost_no_submission() {
    let Some(ctx) = device() else { return };
    let p = Precision::F32;
    for (what, turbulence) in [("laminar", false), ("k-ω SST", true)] {
        let mut s = kcs_tank(p, Mesh::Hex, Settings { time_scheme: TimeScheme::Bdf2, ..Settings::default() }, turbulence);
        // the production tolerances: the solves stop on the relative drop
        s.settings.pressure_tolerance = 1e-7;
        s.settings.corrector_rel_tol = 0.01;
        s.settings.pressure_final_rel_tol = 0.01;
        let mut with = GpuTwoPhase::from_device(dev_for(&ctx, &s.m, p), &s, GpuTwoPhaseOptions { pressure: DeviceMethod::PcgAmg(amg()), ..GpuTwoPhaseOptions::default() }).unwrap();
        let mut without = GpuTwoPhase::from_device(dev_for(&ctx, &s.m, p), &s, GpuTwoPhaseOptions { pressure: DeviceMethod::PcgAmg(amg()), ..GpuTwoPhaseOptions::default() }).unwrap();
        with.set_force_patches(&HULL.map(String::from)).unwrap();
        let (mut sub_with, mut sub_without, mut reads_with, mut reads_without) = (0u64, 0u64, 0u64, 0u64);
        let n = 8;
        for k in 0..16 {
            let t_new = (k + 1) as f64 * 2e-3;
            for g in [&mut with, &mut without] {
                ramp_gpu(g, t_new);
            }
            let b = gpu::stats();
            without.step(2e-3);
            let d0 = gpu::stats().since(b);
            let b = gpu::stats();
            with.step(2e-3);
            // the force and what the next step's size needs are read from the step's read-back
            let f = with.wall_force_parts().unwrap();
            let co = with.courant(1.0).unwrap();
            let dt = with.stable_dt(MAX_CO, MAX_ICO, MAX_DT).unwrap();
            let d1 = gpu::stats().since(b);
            assert!(f.0.iter().chain(&f.1).all(|x| x.is_finite()) && co.0.is_finite() && dt > 0.0);
            println!("  step {k}: {d0} without the outputs; {d1} with them (the force, the Courant numbers and the next step's size read)");
            // the first steps learn how many iterations each solve needs
            if k >= 16 - n {
                sub_without += d0.submits;
                reads_without += d0.readbacks;
                sub_with += d1.submits;
                reads_with += d1.readbacks;
            }
        }
        println!("{what}: {:.2} submissions and {:.2} read-backs per step without the outputs, {:.2} and {:.2} with them", sub_without as f64 / n as f64, reads_without as f64 / n as f64, sub_with as f64 / n as f64, reads_with as f64 / n as f64);
        assert_eq!(sub_with, sub_without, "{what}: the outputs cost submissions");
        assert_eq!(reads_with, reads_without, "{what}: the outputs cost read-backs");
        // a submission is waited for, or a later one's wait covers it: the first of the two of a multigrid solve, and a step
        // has one such solve for each of its pressure correctors
        let solves = n * s.settings.correctors as u64;
        assert!(reads_with <= sub_with && sub_with <= reads_with + solves, "{what}: {sub_with} submissions and {reads_with} read-backs in {n} steps");
    }
}

// ---- before the first step, the state round trip, the choice of patches ----------------------------------------------------

#[test]
fn outputs_before_the_first_step_and_after_a_load() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let mut s = kcs_tank(p, Mesh::Poly, Settings::default(), true);
    let mut g = gpu_for(&ctx, &s, p);
    // the hydrostatic force on the hull of the water at rest (the KCS example prints it before the first step)
    assert!(g.wall_force_parts().is_err(), "no force patches are set yet");
    g.set_force_patches(&HULL.map(String::from)).unwrap();
    let (fg, fc) = (g.wall_force_parts().unwrap(), cpu_force_parts(&s, &HULL));
    println!("hull force at rest: device {fg:?}, CPU {fc:?}");
    assert!(force_diff(fg, fc) < 1e-10, "{fg:?} against {fc:?}");
    assert!(fc.0[2].abs() > 1.0, "the buoyancy of the box is not zero: {fc:?}");
    assert_eq!(g.courant(1.0).unwrap(), (0.0, 0.0));
    // after steps on the CPU and a load: the force and the Courant numbers of that state, the same way
    for k in 0..4 {
        ramp_cpu(&mut s, (k + 1) as f64 * 2e-3);
        with_transport_controls(transport_controls(p), || s.step(2e-3));
    }
    g.load(&s).unwrap();
    let (fg, fc) = (g.wall_force_parts().unwrap(), cpu_force_parts(&s, &HULL));
    let (cg, cc) = (g.courant(0.01).unwrap(), s.courant(0.01));
    println!("after 4 CPU steps and a load: force device {fg:?}, CPU {fc:?}; Courant numbers {cg:?} against {cc:?}");
    assert!(force_diff(fg, fc) < 1e-9, "{fg:?} against {fc:?}");
    assert!((cg.0 - cc.0).abs() < 1e-9 * cc.0.max(1e-3) && (cg.1 - cc.1).abs() < 1e-9 * cc.1.max(1e-3), "{cg:?} against {cc:?}");
    assert!((g.water_volume() - s.water_volume()).abs() < 1e-12 * s.water_volume());
    assert!((g.mass_error() - s.mass_error()).abs() < 1e-12);
    // a change of the patch velocity is seen by the next force
    g.set_patch_velocity("domain/x+", [-0.1, 0.0, 0.0]).unwrap();
    s.set_patch_velocity("domain/x+", [-0.1, 0.0, 0.0]);
    let (fg, fc) = (g.wall_force_parts().unwrap(), cpu_force_parts(&s, &HULL));
    assert!(force_diff(fg, fc) < 1e-9, "{fg:?} against {fc:?}");
}

#[test]
fn a_run_goes_cpu_device_cpu_with_the_ramp() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
        let make = |p: Precision| kcs_tank(p, Mesh::Hex, Settings { time_scheme: scheme, ..Settings::default() }, true);
        let step = |s: &mut TwoPhase, k: usize| {
            ramp_cpu(s, (k + 1) as f64 * 2e-3);
            with_transport_controls(transport_controls(p), || s.step(2e-3))
        };
        let mut r = make(p);
        for k in 0..9 {
            step(&mut r, k);
        }
        // 3 steps on the CPU, 3 on the device, 3 on the CPU again
        let mut s = make(p);
        for k in 0..3 {
            step(&mut s, k);
        }
        let mut g = gpu_for(&ctx, &s, p);
        for k in 3..6 {
            ramp_gpu(&mut g, (k + 1) as f64 * 2e-3);
            g.step(2e-3);
        }
        g.to_host(&mut s).unwrap();
        // the ramp's state is the host's now: the patch velocity, the damping target and the frame acceleration
        let (f, dfdt) = ramp(6.0 * 2e-3);
        assert!((s.damping_target()[0] + f).abs() < 1e-15 && (s.frame_acceleration()[0] + dfdt).abs() < 1e-12);
        let ni = s.m.n_internal();
        let inlet = s.m.mesh.patch("domain/x+").unwrap();
        assert!(inlet.faces().all(|face| (s.u[0].boundary[face - ni] + f).abs() < 1e-15));
        for k in 6..9 {
            step(&mut s, k);
        }
        let mut worst: f64 = 0.0;
        for (a, b) in [(&s.alpha.cells, &r.alpha.cells), (&s.u[0].cells, &r.u[0].cells), (&s.u[2].cells, &r.u[2].cells), (&s.p_rgh.cells, &r.p_rgh.cells), (&s.flux, &r.flux)] {
            worst = worst.max(maxdiff(a, b, 1.0));
        }
        let (fa, fb) = (cpu_force_parts(&s, &HULL), cpu_force_parts(&r, &HULL));
        let fd = force_diff(fa, fb);
        println!("CPU → device → CPU with the ramp, {scheme:?}: after 9 steps the state differs from the CPU's by {worst:.1e}, the hull force by {fd:.1e}");
        assert!(worst < 1e-8 && fd < 1e-8, "{scheme:?}: {worst} {fd}");
    }
}

#[test]
fn the_force_patches_and_the_patch_velocity_name_what_they_take() {
    let Some(ctx) = device() else { return };
    let p = Precision::F32;
    let s = kcs_tank(p, Mesh::Hex, Settings::default(), false);
    let mut g = gpu_for(&ctx, &s, p);
    // all the walls when no name is given: the two parts of the hull (the tank's sides are slip planes)
    g.set_force_patches(&[]).unwrap();
    let all = g.wall_force_parts().unwrap();
    g.set_force_patches(&HULL.map(String::from)).unwrap();
    let hull = g.wall_force_parts().unwrap();
    assert!(force_diff(all, hull) < 1e-6, "{all:?} against {hull:?}");
    // the wet part alone carries most of the buoyancy
    g.set_force_patches(&["hull".to_string()]).unwrap();
    let wet = g.wall_force_parts().unwrap();
    assert!(wet.0[2] > 0.0 && (wet.0[2] - hull.0[2]).abs() < 0.5 * hull.0[2].abs(), "{wet:?} {hull:?}");
    assert!(g.set_force_patches(&["no such patch".to_string()]).is_err());
    assert!(g.set_patch_velocity("no such patch", [1.0, 0.0, 0.0]).is_err());
    g.clear_force_patches();
    assert!(g.wall_force_parts().is_err());
}

/// A profiled step (every phase waited for: the kernels of the end of the step run in their own submission and the force
/// and the Courant numbers are read from it) gives the numbers of a merged one, and times the outputs.
#[test]
fn a_profiled_step_has_the_same_outputs_as_a_merged_one() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    for (what, turbulence) in [("laminar", false), ("k-ω SST", true)] {
        let s = kcs_tank(p, Mesh::Hex, Settings { time_scheme: TimeScheme::Bdf2, ..Settings::default() }, turbulence);
        let mut merged = gpu_for(&ctx, &s, p);
        let mut profiled = gpu_for(&ctx, &s, p);
        profiled.profile = true;
        for g in [&mut merged, &mut profiled] {
            g.set_force_patches(&HULL.map(String::from)).unwrap();
        }
        for k in 0..6 {
            let t_new = (k + 1) as f64 * 2e-3;
            ramp_gpu(&mut merged, t_new);
            ramp_gpu(&mut profiled, t_new);
            let (rm, rp) = (merged.step(2e-3), profiled.step(2e-3));
            let (fm, fp) = (merged.wall_force_parts().unwrap(), profiled.wall_force_parts().unwrap());
            let (cm, cp) = (merged.courant(1.0).unwrap(), profiled.courant(1.0).unwrap());
            let d = force_diff(fm, fp);
            println!("{what}, step {k}: force {fm:?} merged, {fp:?} profiled (difference {d:.1e}); Courant {cm:?} against {cp:?}");
            assert!(d < 1e-9, "{what}, step {k}: {fm:?} against {fp:?}");
            assert!((cm.0 - cp.0).abs() < 1e-9 * cm.0.max(1e-3) && (cm.1 - cp.1).abs() < 1e-9 * cm.1.max(1e-3), "{what}, step {k}: {cm:?} against {cp:?}");
            assert!((rm.max_speed - rp.max_speed).abs() < 1e-9 * rm.max_speed.max(1e-3), "{what}, step {k}: {} against {}", rm.max_speed, rp.max_speed);
            assert!((merged.water_volume() - profiled.water_volume()).abs() < 1e-10 * merged.water_volume());
            assert!(profiled.phase_times().outputs > 0.0 && merged.phase_times().outputs == 0.0);
        }
    }
}
