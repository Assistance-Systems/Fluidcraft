// SPDX-License-Identifier: AGPL-3.0-or-later
//! The heat transfer between the phases on the device (`GpuTwoFluid`, work package E8) against the CPU's (`TwoFluid::heat_step`): the matrices of the
//! two phases (implicit upwind convection with the phases' volume fluxes of the transport, conduction between the cells with the eddy diffusivity of
//! the turbulence, the thermal conditions of the walls and the inlets), their two solves, and the exchange between the phases, integrated exactly over
//! the step in each cell with the Nusselt number of Ranz and Marshall (1952) or a constant one.
//!
//! * S1, the exchange kernel alone on a table of cells (`GpuTwoFluid::exchange_sweep`): volume fractions from 0 to 0.6, particle Reynolds numbers from 0
//!   to 1e4 through the slip speed, Prandtl numbers from 1 to 10, steps from 1e-4 to 100 s, the Nusselt number of Ranz and Marshall and a constant one,
//!   against the host's formulas (`HeatTransfer::nusselt` and the closed-form exchange);
//! * the exact solution again, on the device: uniform particles in water relax with Ranz and Marshall's time constant (the second round's test of the
//!   CPU) and the device's run is the CPU's;
//! * S2, the stage: the state of the CPU's heated column after some steps loaded onto the device, then the transport and `heat` against the host's
//!   `heat_step`: the closed laminar column, one case for each of the five thermal conditions of the patches, the k-omega SST column (the eddy
//!   diffusivity and the wall treatment's conductivity), the eddy diffusivity in the dispersed phase on and off, and a population balance with
//!   break-up and coalescence whose sources must come before the heat (the order of the step);
//! * S3, runs on both sides: a flowing heated column with inlets, walls of all three kinds and a pressure outlet, laminar and with the SST model
//!   and a population balance, and the heat balance of the domain (what crosses the boundaries against the change of what the phases store);
//! * what the heat costs: the submissions, read-backs and dispatches of a step with it and without it;
//! * the 32-bit decision of the work package.
//!
//! Skipped (with a message) where there is no adapter; the tests that need 64-bit floats in shaders are skipped where there are none. On a machine
//! without a GPU run them on a software Vulkan device, in release mode (the CPU solver they are compared with is slow in debug mode):
//! `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv --features gpu --test
//! gpu_eulerian_heat -- --test-threads=1 --nocapture`.
#![cfg(feature = "gpu")]

use fluidcraft_case::eulerian::Pair;
use fluidcraft_case::eulerian_pop::HeatTransfer;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::popbal::{self, PopBal};
use fluidcraft_fv::eulerian::thermo::{HeatSettings, ThermalPatch};
use fluidcraft_fv::eulerian::{PatchBc, StepStats, TwoFluid, ALPHA_MIN};
use fluidcraft_fv::gpu::{
    self, widest_kernel, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS,
};
use fluidcraft_fv::solve::{AmgSettings, Controls};
use fluidcraft_fv::turbulence::with_transport_controls;
use fluidcraft_fv::ScalarField;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, MutexGuard};

// ---- the cases ----------------------------------------------------------------------------------------------------------------------------

/// A 2-D box `w` x `h` m of `nx` x `ny` cells: sides "left", "right", "bottom", "top", all walls.
fn column(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// The closed column of the stage tests: 6 x 12 cells of 10 mm.
fn stage_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 12, 0.06, 0.12)
}

/// The flowing columns' mesh: 6 x 16 cells of 10 mm.
fn flow_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 16, 0.06, 0.16)
}

/// Water at rest under gravity `gravity` at `t_c0` K with the Eulerian model `eulerian`, the boundaries `boundaries` and the turbulence model `turbulence`.
fn setup_with(eulerian: Value, boundaries: Value, turbulence: &str, gravity: [f64; 3], t_c0: f64) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": turbulence,
                     "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "energy": {"initial_temperature": t_c0},
                     "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

/// Sand of `d` m at a volume fraction of `alpha` and `t_d0` K to start with (the heat properties of the second round's test).
fn sand(alpha: f64, d: f64, t_d0: f64) -> Value {
    json!({"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": d, "initial": alpha,
           "thermal": {"specific_heat": 800.0, "conductivity": 1.4, "expansion": 0.0}, "temperature": t_d0})
}

/// The model with sand and the extra settings `extra` of the Eulerian model (merged in).
fn eulerian_sand(phase: Value, extra: Value) -> Value {
    let mut e = json!({"phases": [phase]});
    for (k, v) in extra.as_object().unwrap() {
        e[k] = v.clone();
    }
    e
}

/// The four sides as one wall patch with the thermal condition `thermal` (none: adiabatic).
fn walls(thermal: Option<Value>) -> Value {
    let mut w = json!({"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"});
    if let Some(t) = thermal {
        w["thermal"] = t;
    }
    json!([w])
}

/// The sides, the floor and the lid as four wall patches, each with its own thermal condition (`None`: adiabatic).
fn four_walls(left: Option<Value>, right: Option<Value>, bottom: Option<Value>, top: Option<Value>) -> Value {
    let mut out = Vec::new();
    for (name, side, thermal) in [("Left", "left", left), ("Right", "right", right), ("Floor", "bottom", bottom), ("Lid", "top", top)] {
        let mut w = json!({"name": name, "surfaces": [side], "type": "wall"});
        if let Some(t) = thermal {
            w["thermal"] = t;
        }
        out.push(w);
    }
    Value::Array(out)
}

fn fixed_t(value: f64) -> Value {
    json!({"type": "temperature", "value": value})
}

fn flux_q(value: f64) -> Value {
    json!({"type": "heat_flux", "value": value})
}

fn convection(htc: f64, ambient: f64) -> Value {
    json!({"type": "convection", "htc": htc, "ambient": ambient})
}

// ---- the device ---------------------------------------------------------------------------------------------------------------------------

/// One test at a time on the device (the cases share it, and software Vulkan has few cores).
fn serial() -> MutexGuard<'static, ()> {
    static LOCK: Mutex<()> = Mutex::new(());
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) => {
            println!("GPU: {} (64-bit numbers in shaders: {})", c.adapter_name, c.f64);
            Some(c)
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

/// The device, when it has 64-bit floats in shaders (for the tests of the 64-bit path).
fn device64() -> Option<Arc<GpuContext>> {
    let c = device()?;
    if c.f64 {
        Some(c)
    } else {
        println!("skipped: {} has no 64-bit floats in shaders (SHADER_F64)", c.adapter_name);
        None
    }
}

type KernelPair = (Arc<FvKernels>, Arc<Kernels>);

/// The compiled kernels of a precision, shared between the cases of this file.
fn kernels(ctx: &Arc<GpuContext>, prec: Precision) -> KernelPair {
    static KERNELS: Mutex<Option<HashMap<Precision, KernelPair>>> = Mutex::new(None);
    let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
    g.get_or_insert_with(HashMap::new).entry(prec).or_insert_with(|| (Arc::new(FvKernels::new(ctx, prec).unwrap()), Arc::new(Kernels::new(ctx, prec).unwrap()))).clone()
}

fn gpu_with(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision) -> Result<GpuTwoFluid, String> {
    gpu_with_options(ctx, s, prec, options_for(prec))
}

/// The default options of a run in `prec`, with the refusal of heat in 32-bit numbers lifted (the 32-bit runs of this file are the measurements the
/// decision rests on).
fn options_for(prec: Precision) -> GpuTwoFluidOptions {
    GpuTwoFluidOptions { measure_heat_in_32_bit: prec == Precision::F32, ..GpuTwoFluidOptions::default() }
}

fn gpu_with_options(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
    let (fk, k) = kernels(ctx, prec);
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m)?);
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, prec)?);
    GpuTwoFluid::from_device(FvDevice::from_parts(ctx, fk, k, mesh, geom)?, s, options)
}

/// A device solver to run the kernel sweeps on (any case will do: the sweep's own constants are its arguments), and the heat settings and the pair of
/// that case for the sweeps to start from.
fn sweeper(ctx: &Arc<GpuContext>, prec: Precision) -> (GpuTwoFluid, HeatSettings, Pair) {
    let setup = setup_with(eulerian_sand(sand(0.1, 1e-3, 300.0), json!({})), walls(None), "laminar", [0.0, -9.80665, 0.0], 350.0);
    let (run, _) = eulerian_run(&setup, "Column", stage_mesh()).unwrap();
    let hs = run.solver.heat.as_ref().expect("heat").s.clone();
    let g = gpu_with(ctx, &run.solver, prec).unwrap_or_else(|e| panic!("{e}"));
    (g, hs, run.solver.settings.pair)
}

/// The turbulence's linear solves at the tightest tolerance 64-bit numbers allow (both sides of the 64-bit comparisons).
fn tight() -> Controls {
    Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 }
}

/// The turbulence's solves of the device in the comparisons: the tightest tolerance in 64-bit numbers, an absolute 1e-7 in 32-bit ones.
fn tight_for(prec: Precision) -> Controls {
    match prec {
        Precision::F64 => tight(),
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

// ---- comparing ----------------------------------------------------------------------------------------------------------------------------

/// The largest difference of `a` from `b` over the largest entry of `b` (an absolute difference where `b` is all zeros).
fn rel(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "lengths");
    let scale = b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let diff = a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    if scale > 0.0 {
        diff / scale
    } else {
        diff
    }
}

/// The largest difference of `a` from `b`, absolute.
fn diff(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "lengths");
    a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()))
}

/// The largest difference of `a` from `b` over `scale`.
fn rel_to(a: &[f64], b: &[f64], scale: f64) -> f64 {
    diff(a, b) / scale.max(1e-300)
}

/// The largest entry (in size) of the arrays.
fn largest(v: &[&[f64]]) -> f64 {
    v.iter().flat_map(|x| x.iter()).fold(0.0f64, |m, x| m.max(x.abs()))
}

fn cat(f: &[ScalarField; 3]) -> Vec<f64> {
    f.iter().flat_map(|c| c.cells.iter().copied()).collect()
}

/// The differences of a pair of states, by the name of the field.
type Errors = Vec<(&'static str, f64)>;

fn get(e: &[(&'static str, f64)], name: &str) -> f64 {
    e.iter().find(|(k, _)| *k == name).map(|(_, v)| *v).unwrap_or_else(|| panic!("no entry {name}"))
}

fn show(label: &str, e: &[(&str, f64)]) {
    let items: Vec<String> = e.iter().map(|(n, v)| format!("{n} {v:.1e}")).collect();
    println!("{label}: {}", items.join(", "));
}

/// The temperatures and the heat of a solver: the continuous phase's, the dispersed phase's and the interphase heat.
fn heat_fields(s: &TwoFluid) -> [Vec<f64>; 3] {
    let h = s.heat.as_ref().expect("the case has heat transfer");
    [h.tc.clone(), h.td.clone(), h.q.clone()]
}

/// The temperatures and the heat of `a` (the device's, on the host) against `b` (the CPU's): the temperatures' largest difference in K, the heat over its
/// largest entry in `b`.
fn heat_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let (fa, fb) = (heat_fields(a), heat_fields(b));
    vec![("tc", diff(&fa[0], &fb[0])), ("td", diff(&fa[1], &fb[1])), ("q", rel(&fa[2], &fb[2]))]
}

/// The turbulence model's fields of a solver: the eddy viscosity, k and omega (none of them, a laminar case).
fn turbulence_fields(s: &TwoFluid) -> [Vec<f64>; 3] {
    match s.turbulence.as_ref() {
        Some(t) => [t.nut().to_vec(), t.k().expect("k").to_vec(), t.omega().expect("omega").to_vec()],
        None => [vec![], vec![], vec![]],
    }
}

/// The fields of the flow of `a` (the device's, on the host) against `b` (the CPU's): the volume fraction, both velocities, the pressure, the flux arrays,
/// the bubble-induced viscosity and the turbulence (the eddy viscosity, k and omega) where the case has it.
fn state_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let fscale = largest(&[&b.phi_c, &b.phi_d]);
    let mut e = vec![
        ("alpha", rel(&a.alpha, &b.alpha)),
        ("uc", rel(&cat(&a.uc), &cat(&b.uc))),
        ("ud", rel(&cat(&a.ud), &cat(&b.ud))),
        ("p", rel(&a.p.cells, &b.p.cells)),
        ("phi_c", rel(&a.phi_c, &b.phi_c)),
        ("phi_d", rel(&a.phi_d, &b.phi_d)),
        // the mixture's flux nearly cancels where the phases go opposite ways: measured against the phases' fluxes
        ("flux", rel_to(&a.flux, &b.flux, fscale)),
        ("gd", rel_to(&a.gd, &b.gd, fscale)),
        ("nu_bit", rel(&a.nu_bit, &b.nu_bit)),
    ];
    let (ta, tb) = (turbulence_fields(a), turbulence_fields(b));
    if !ta[0].is_empty() {
        e.push(("nut", rel(&ta[0], &tb[0])));
        e.push(("k", rel(&ta[1], &tb[1])));
        e.push(("omega", rel(&ta[2], &tb[2])));
    }
    e
}

fn pop_of(s: &TwoFluid) -> &PopBal {
    s.pop.as_ref().expect("the case has a population balance")
}

/// The population balance of `a` (the device's, on the host) against `b` (the CPU's): the classes' fractions (the largest difference of any class over
/// the largest volume fraction of `b`), the Sauter mean diameter (over its largest) and, in `a`, how far the classes' sum is from the cell's volume
/// fraction (the largest absolute difference over the cells).
fn pop_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let (pa, pb) = (pop_of(a), pop_of(b));
    assert_eq!(pa.n_classes(), pb.n_classes());
    let scale = b.alpha.iter().fold(0.0f64, |m, x| m.max(*x));
    let frac = (0..pb.n_classes()).fold(0.0f64, |m, i| m.max(rel_to(&pa.frac[i], &pb.frac[i], scale)));
    let sum = (0..a.alpha.len()).fold(0.0f64, |m, c| m.max(((0..pa.n_classes()).map(|i| pa.frac[i][c]).sum::<f64>() - a.alpha[c]).abs()));
    vec![("classes", frac), ("d32", rel(&pa.d32_ref, &pb.d32_ref)), ("sum", sum)]
}

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

// ---- S1. the exchange kernel alone, cell by cell ------------------------------------------------------------------------------------------

/// The exchange of the host's `heat_step` and `interphase_coefficient` for one cell, from the numbers they take: the temperatures after the exchange and
/// the heat, with the slip speed `ur` (the particle Reynolds number of the pair's diameter, or of `d`) and the temperatures the solves left.
#[allow(clippy::too_many_arguments)]
fn host_exchange(pair: &Pair, hs: &HeatSettings, dt: f64, alpha: f64, ur: f64, tc: f64, td: f64, d: Option<f64>) -> (f64, f64, f64) {
    let p = Pair { diameter: d.unwrap_or(pair.diameter), ..*pair };
    let re = p.reynolds(ur);
    let prandtl = pair.mu_c * hs.cp_c / hs.k_c;
    let nu = hs.model.nusselt(re, prandtl);
    let h = nu * hs.k_c / p.diameter * 6.0 * alpha / p.diameter;
    let (rcp_c, rcp_d) = (pair.rho_c * hs.cp_c, pair.rho_d * hs.cp_d);
    if alpha <= 0.0 {
        return (tc, tc, 0.0);
    }
    let cc = (1.0 - alpha) * rcp_c;
    let cd = alpha * rcp_d;
    let mean = (cc * tc + cd * td) / (cc + cd);
    let dtemp = (td - tc) * (-dt * h * (1.0 / cc + 1.0 / cd)).exp();
    let tc_new = mean - cd / (cc + cd) * dtemp;
    let td_new = mean + cc / (cc + cd) * dtemp;
    (tc_new, td_new, cd * (td_new - td) / dt)
}

/// One sweep of the exchange kernel against the host's: `n` cells of random volume fraction (0 to 0.6, some of them 0 and some tiny), slip speed (the
/// particle Reynolds number from 0 to 1e4, log-uniform), temperatures (280 to 400 K, at least a degree apart); the pair's diameter or each cell's own
/// (`own_diameters`, 0.2 to 6 mm), the Prandtl number of the settings' heat properties, the step `dt` and the Nusselt-number model of `hs`. Returns the
/// worst error over the cells of the temperatures (over the cell's own difference of temperatures before the exchange) and of the heat (over the
/// cell's C_d |T_d - T_c| / dt, which is what it can be at most).
#[allow(clippy::too_many_arguments)]
fn sweep(g: &GpuTwoFluid, pair: &Pair, hs: &HeatSettings, dt: f64, n: usize, own_diameters: bool, seed: &mut u64) -> (f64, f64) {
    let (mut alpha, mut ur, mut tc, mut td, mut d) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for i in 0..n {
        let a = match i % 8 {
            0 => 0.0,
            1 => 1e-9,
            _ => 0.6 * (0.5 + 0.5 * noise(seed)),
        };
        let dia = if own_diameters { 0.0002 + 0.0058 * (0.5 + 0.5 * noise(seed)) } else { pair.diameter };
        // Re = rho_c |u_r| d / mu_c from 0 to 1e4, log-uniform above 1e-2
        let re = if i % 11 == 0 { 0.0 } else { 10f64.powf(-2.0 + 6.0 * (0.5 + 0.5 * noise(seed))) };
        alpha.push(a);
        ur.push(re * pair.mu_c / (pair.rho_c * dia));
        let t0 = 280.0 + 120.0 * (0.5 + 0.5 * noise(seed));
        let sign = if noise(seed) > 0.0 { 1.0 } else { -1.0 };
        tc.push(t0);
        td.push(t0 + sign * (1.0 + 40.0 * (0.5 + 0.5 * noise(seed))));
        d.push(dia);
    }
    let [rc, rd, rq] = g.exchange_sweep(pair, hs, dt, &alpha, &ur, &tc, &td, own_diameters.then_some(&d[..])).unwrap();
    let (rcp_c, rcp_d) = (pair.rho_c * hs.cp_c, pair.rho_d * hs.cp_d);
    let (mut e_t, mut e_q) = (0.0f64, 0.0f64);
    for i in 0..n {
        let (hc, hd, hq) = host_exchange(pair, hs, dt, alpha[i], ur[i], tc[i], td[i], own_diameters.then_some(d[i]));
        let delta = (td[i] - tc[i]).abs();
        e_t = e_t.max((rc[i] - hc).abs() / delta).max((rd[i] - hd).abs() / delta);
        let cd = alpha[i] * rcp_d;
        let _ = rcp_c;
        e_q = e_q.max((rq[i] - hq).abs() / (cd * delta / dt).max(1e-300));
    }
    (e_t, e_q)
}

/// The exchange kernel against the host's formulas: the Nusselt number of Ranz and Marshall and a constant one (2 and 7.5), the Prandtl numbers 1 to 10
/// (through the conductivity of the continuous phase), steps from 1e-4 to 100 s, the pair's diameter and each cell's own, in 64-bit numbers: the
/// temperatures to 1e-12 of the temperature difference and the heat to 1e-12 of C_d dT / dt.
#[test]
fn the_exchange_kernel_agrees_with_the_host_formulas_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (g, hs0, pair) = sweeper(&ctx, Precision::F64);
    let mut seed = 0x5eed_u64;
    let (mut worst_t, mut worst_q, mut cells) = (0.0f64, 0.0f64, 0usize);
    for (model_name, model) in
        [("Ranz and Marshall", HeatTransfer::RanzMarshall), ("constant 2", HeatTransfer::Constant { value: 2.0 }), ("constant 7.5", HeatTransfer::Constant { value: 7.5 })]
    {
        for prandtl in [1.0, 3.0, 10.0] {
            // Pr = mu_c c_p / k: the conductivity that makes it
            let hs = HeatSettings { model, k_c: pair.mu_c * hs0.cp_c / prandtl, ..hs0.clone() };
            for dt in [1e-4, 1e-2, 1.0, 100.0] {
                for own in [false, true] {
                    let (e_t, e_q) = sweep(&g, &pair, &hs, dt, 400, own, &mut seed);
                    assert!(e_t < 1e-12 && e_q < 1e-12, "{model_name}, Pr {prandtl}, dt {dt}, own diameters {own}: temperatures {e_t:e}, heat {e_q:e}");
                    worst_t = worst_t.max(e_t);
                    worst_q = worst_q.max(e_q);
                    cells += 400;
                }
            }
        }
    }
    println!("TABLE | the exchange kernel | F64 | {cells} cells | temperatures {worst_t:.1e} of the temperature difference | heat {worst_q:.1e} of C_d dT / dt");
}

// ---- S2. the stage ------------------------------------------------------------------------------------------------------------------------

/// `run` advanced by `steps` of the CPU's own time steps (at most `cap` s); returns the next step's size.
fn advance_cpu(run: &mut EulerianRun, steps: usize, cap: f64) -> f64 {
    for _ in 0..steps {
        let dt = run.solver.max_dt().min(cap);
        with_transport_controls(tight(), || run.solver.step(dt)).unwrap();
    }
    run.solver.max_dt().min(cap)
}

/// The host's `population_step` (crate-private) from outside: the dissipation rate of the cells from the turbulence model's k and eddy viscosity, the
/// sources over `dt` s in every cell, the Sauter mean diameters (`PopBal::sources` ends with them).
fn host_population_step(s: &mut TwoFluid, dt: f64) {
    let eps = popbal::dissipation(s);
    let n = s.m.n_cells();
    let pr = s.settings.pair;
    let mut pop = s.pop.take().expect("a population balance");
    pop.sources(dt, &eps, &vec![1.0; n], pr.rho_c, pr.mu_c / pr.rho_c, pr.surface_tension);
    s.pop = Some(pop);
}

/// A state of the CPU's run loaded onto the device, and the next step's size.
struct Stage {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dt: f64,
    /// The temperatures and the heat as the state had them.
    start: [Vec<f64>; 3],
}

impl Stage {
    /// The CPU's run of `setup` on `mesh` after `steps` steps of at most `cap` s, loaded onto the device in `prec`.
    fn new(ctx: &Arc<GpuContext>, prec: Precision, setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64) -> Stage {
        Stage::tweaked(ctx, prec, setup, mesh, steps, cap, &|_| {})
    }

    /// [`Stage::new`] with `tweak` applied to the solvers of both runs before they step (a setting the case file does not reach).
    fn tweaked(ctx: &Arc<GpuContext>, prec: Precision, setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64, tweak: &dyn Fn(&mut TwoFluid)) -> Stage {
        let (mut cpu, _) = eulerian_run(setup, "Column", mesh()).unwrap();
        let (mut host, _) = eulerian_run(setup, "Column", mesh()).unwrap();
        tweak(&mut cpu.solver);
        tweak(&mut host.solver);
        let dt = advance_cpu(&mut cpu, steps, cap);
        let mut gpu = gpu_with(ctx, &cpu.solver, prec).unwrap_or_else(|e| panic!("{e}"));
        if let Some(t) = gpu.turb.as_mut() {
            t.controls = tight_for(prec);
        }
        let start = heat_fields(&cpu.solver);
        Stage { cpu, host, gpu, dt, start }
    }

    /// One more step's transport and heat on both sides, the host's `transport` and `heat_step` (with its `population_step` between them when the
    /// case has a population balance) and the device's `transport` and `heat` (which runs the population balance's sources ahead of the heat): returns the
    /// device's temperatures and heat against the host's.
    fn run(&mut self) -> Errors {
        let dt = self.dt;
        let alpha_old = self.cpu.solver.alpha.clone();
        self.cpu.solver.transport(dt);
        if self.cpu.solver.pop.is_some() {
            host_population_step(&mut self.cpu.solver, dt);
        }
        self.cpu.solver.heat_step(dt, &alpha_old);
        self.gpu.transport(dt).unwrap();
        self.gpu.heat(dt).unwrap();
        self.gpu.to_host(&mut self.host.solver).unwrap();
        heat_errors(&self.host.solver, &self.cpu.solver)
    }

    /// How much the stage changed the temperatures (K, the continuous and the dispersed phase's) and the heat (its largest entry), on the host.
    fn moved(&self) -> [f64; 3] {
        let now = heat_fields(&self.cpu.solver);
        [diff(&now[0], &self.start[0]), diff(&now[1], &self.start[1]), largest(&[&now[2]])]
    }
}

/// The bounds of the stage's agreement: the temperatures in K and the heat over its largest entry.
const STAGE_T: f64 = 1e-10;
const STAGE_Q: f64 = 1e-9;

/// Run a stage case: `steps` CPU steps, then the transport and the heat on both sides; the temperatures within `STAGE_T` K and the heat within
/// `STAGE_Q` of its largest entry, and the stage moved the temperatures by more than `at_least` K (a device that did nothing could not pass).
fn stage_case(ctx: &Arc<GpuContext>, label: &str, setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64, at_least: f64) -> (Stage, Errors) {
    stage_case_with(ctx, label, setup, mesh, steps, cap, at_least, &|_| {})
}

/// [`stage_case`] with `tweak` applied to the solvers before they step.
#[allow(clippy::too_many_arguments)]
fn stage_case_with(
    ctx: &Arc<GpuContext>,
    label: &str,
    setup: &Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    steps: usize,
    cap: f64,
    at_least: f64,
    tweak: &dyn Fn(&mut TwoFluid),
) -> (Stage, Errors) {
    stage_case_within(ctx, label, setup, mesh, steps, cap, at_least, tweak, STAGE_T)
}

/// [`stage_case_with`] with the temperatures' bound `t_bound` K instead of `STAGE_T`: the solves of both sides stop at a normalised residual of 1e-12, which
/// for temperatures of 300 to 360 K leaves each side's solution up to a few 1e-10 K from the exact one.
#[allow(clippy::too_many_arguments)]
fn stage_case_within(
    ctx: &Arc<GpuContext>,
    label: &str,
    setup: &Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    steps: usize,
    cap: f64,
    at_least: f64,
    tweak: &dyn Fn(&mut TwoFluid),
    t_bound: f64,
) -> (Stage, Errors) {
    let mut st = Stage::tweaked(ctx, Precision::F64, setup, mesh, steps, cap, tweak);
    let e = st.run();
    let m = st.moved();
    show(
        &format!("{label}: the stage (dt {:.4} s) moved the temperatures by {:.2e} and {:.2e} K, the heat up to {:.2e} W/m3; the device against the host", st.dt, m[0], m[1], m[2]),
        &e,
    );
    let solves = st.gpu.heat_solves().expect("the stage solved");
    println!(
        "{label}: the device's solves took {} and {} iterations (residuals {:.1e} and {:.1e}, from {:.1e} and {:.1e})",
        solves[0].iterations, solves[1].iterations, solves[0].final_residual, solves[1].final_residual, solves[0].initial_residual, solves[1].initial_residual
    );
    assert!(
        solves[0].converged && solves[1].converged,
        "{label}: a heat solve did not meet its rule: {} and {} iterations, residuals {:e} and {:e}",
        solves[0].iterations,
        solves[1].iterations,
        solves[0].final_residual,
        solves[1].final_residual
    );
    println!(
        "TABLE | the heat stage | {label} | F64 | tc {:.1e} K | td {:.1e} K | q {:.1e} | the stage moved the temperatures by {:.1e} K",
        get(&e, "tc"),
        get(&e, "td"),
        get(&e, "q"),
        m[0].max(m[1])
    );
    assert!(get(&e, "tc") < t_bound && get(&e, "td") < t_bound && get(&e, "q") < STAGE_Q, "{label}: {e:?}");
    assert!(m[0].max(m[1]) > at_least, "{label}: the stage moved the temperatures by {m:?} only");
    (st, e)
}

/// The closed laminar column of sand that settles in water (3 mm, 5 percent, the walls adiabatic) after 8 steps: the stage's heat from the state the CPU
/// has, against the host's `heat_step`.
#[test]
fn the_heat_stage_of_the_closed_laminar_column_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup = setup_with(eulerian_sand(sand(0.05, 3e-3, 300.0), json!({})), walls(None), "laminar", [0.0, -9.80665, 0.0], 350.0);
    stage_case(&ctx, "closed laminar column", &setup, stage_mesh, 8, 0.02, 1e-3);
}

// ---- the exact solution, on the device ---------------------------------------------------------------------------------------------------

/// Uniform sand at 300 K in water at 350 K, still (so Nu = 2), on the device: the second round's test of the CPU
/// (`heated_particles_relax_with_the_ranz_marshall_time_constant`), with its constants and its bounds. The difference of the two temperatures decays
/// as exp(-t/tau), 1/tau = h a (1/C_c + 1/C_d), within 1e-6 of what it should be after 1.5 tau in 30 steps, and the heat-capacity-weighted mean stays to
/// 1e-9 K; the device's run is the CPU's to 1e-10 K.
#[test]
fn heated_particles_relax_with_the_ranz_marshall_time_constant_on_the_device() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (d, alpha, t_c0, t_d0) = (1e-3, 0.1, 350.0, 300.0);
    let setup = setup_with(eulerian_sand(sand(alpha, d, t_d0), json!({})), walls(None), "laminar", [0.0, 0.0, 0.0], t_c0);
    let mesh = || column(3, 3, 0.03, 0.03);
    let (mut cpu, notes) = eulerian_run(&setup, "Column", mesh()).unwrap();
    assert!(notes.iter().any(|n| n.contains("Ranz")), "{notes:?}");
    let (mut host, _) = eulerian_run(&setup, "Column", mesh()).unwrap();
    let mut g = gpu_with(&ctx, &cpu.solver, Precision::F64).unwrap_or_else(|e| panic!("{e}"));
    let (k, rho_c, cp_c) = (0.598, 998.2, 4182.0);
    let (cc, cd) = ((1.0 - alpha) * rho_c * cp_c, alpha * 2650.0 * 800.0);
    let h_a = 2.0 * k / d * 6.0 * alpha / d;
    let tau = 1.0 / (h_a * (1.0 / cc + 1.0 / cd));
    let mean = (cc * t_c0 + cd * t_d0) / (cc + cd);
    let t_end = 1.5 * tau;
    let steps = 30;
    let dt = t_end / steps as f64;
    for _ in 0..steps {
        cpu.solver.step(dt).unwrap();
        g.step(dt).unwrap();
    }
    g.to_host(&mut host.solver).unwrap();
    let (dev, cp) = (heat_fields(&host.solver), heat_fields(&cpu.solver));
    let want = (t_d0 - t_c0) * (-t_end / tau).exp();
    let (mut worst_ratio, mut worst_mean) = (0.0f64, 0.0f64);
    for (c, (&t_c, &t_d)) in dev[0].iter().zip(&dev[1]).enumerate() {
        let ratio = ((t_d - t_c) / want - 1.0).abs();
        let m = (cc * t_c + cd * t_d) / (cc + cd);
        assert!(ratio < 1e-6, "cell {c}: {} against {want} (tau {tau})", t_d - t_c);
        assert!((m - mean).abs() < 1e-9, "{m} {mean}");
        worst_ratio = worst_ratio.max(ratio);
        worst_mean = worst_mean.max((m - mean).abs());
    }
    let e = diff(&dev[0], &cp[0]).max(diff(&dev[1], &cp[1]));
    println!("tau {tau} s, difference {} K against {want} K; the device against the CPU: {e:.1e} K", dev[1][0] - dev[0][0]);
    println!(
        "TABLE | the time constant of Ranz and Marshall | F64 | difference against the analytic one {worst_ratio:.1e} | mean {worst_mean:.1e} K | device against CPU {e:.1e} K"
    );
    assert!(e < 1e-10, "the device's run differs from the CPU's by {e} K");
}

/// Air bubbles of `d` m at a volume fraction of `alpha` and `t_d0` K to start with, with no lateral forces (the heat does not need them).
fn air(alpha: f64, d: f64, t_d0: f64) -> Value {
    json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": d, "initial": alpha, "temperature": t_d0,
           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}})
}

/// An inlet in the floor: water at `speed` m/s and `tc` K with air of volume fraction `alpha` moving at `ud` m/s at `td` K.
fn inlet_floor(speed: f64, tc: f64, alpha: f64, ud: f64, td: f64) -> Value {
    json!({"name": "Inlet", "surfaces": ["bottom"], "type": "inlet", "speed": speed, "direction": [0.0, 1.0, 0.0], "thermal": {"type": "temperature", "value": tc},
           "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": alpha, "velocity": [0.0, ud, 0.0], "temperature": td}]}})
}

fn outlet_top() -> Value {
    json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
}

/// The two sides as walls with their own thermal conditions.
fn side_walls(left: Option<Value>, right: Option<Value>) -> Vec<Value> {
    let mut out = Vec::new();
    for (name, side, thermal) in [("Left", "left", left), ("Right", "right", right)] {
        let mut w = json!({"name": name, "surfaces": [side], "type": "wall"});
        if let Some(t) = thermal {
            w["thermal"] = t;
        }
        out.push(w);
    }
    out
}

/// A column of `eulerian` fed through the floor, open at the top, with the walls `sides`, laminar or with the turbulence model `turbulence`.
fn flowing(eulerian: Value, sides: Vec<Value>, inlet: Value, turbulence: &str, t_c0: f64) -> Setup {
    let mut b = vec![inlet, outlet_top()];
    b.extend(sides);
    setup_with(eulerian, Value::Array(b), turbulence, [0.0, -9.80665, 0.0], t_c0)
}

/// One closed column of sand at each of the thermal conditions of the walls (the host's temperature, flux and convection walls, a cooling flux, and the
/// four sides with one each and one adiabatic), after 8 steps: the stage's heat against the host's.
#[test]
fn the_heat_stage_agrees_with_the_host_at_each_thermal_condition_of_a_wall_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let cases = [
        ("wall temperature 320 K", walls(Some(fixed_t(320.0)))),
        ("wall heat flux 4e4 W/m2 into the fluid", walls(Some(flux_q(4.0e4)))),
        ("wall heat flux -2e4 W/m2 (cooling)", walls(Some(flux_q(-2.0e4)))),
        ("convection, 250 W/m2K to 300 K", walls(Some(convection(250.0, 300.0)))),
        ("four walls: 330 K, 3e4 W/m2, convection 150 W/m2K to 290 K, adiabatic", four_walls(Some(fixed_t(330.0)), Some(flux_q(3.0e4)), Some(convection(150.0, 290.0)), None)),
    ];
    // the adiabatic column of the same sand, for the walls to be measured against
    let base = setup_with(eulerian_sand(sand(0.05, 3e-3, 300.0), json!({})), walls(None), "laminar", [0.0, -9.80665, 0.0], 350.0);
    let (base, _) = stage_case(&ctx, "adiabatic walls", &base, stage_mesh, 8, 0.02, 1e-3);
    let base_tc = heat_fields(&base.cpu.solver)[0].clone();
    for (name, boundaries) in cases {
        let setup = setup_with(eulerian_sand(sand(0.05, 3e-3, 300.0), json!({})), boundaries, "laminar", [0.0, -9.80665, 0.0], 350.0);
        let (st, _) = stage_case(&ctx, name, &setup, stage_mesh, 8, 0.02, 1e-3);
        // the wall's condition is in the answer: the continuous phase's temperature is not the adiabatic column's, by far more than the agreement
        let d = diff(&heat_fields(&st.cpu.solver)[0], &base_tc);
        println!("{name}: the continuous phase's temperature differs from the adiabatic column's by {d:.2e} K");
        assert!(d > 1e-7, "{name}: the wall changes the temperature by {d:e} K only");
    }
}

/// The inlet's temperatures: air at 360 K and water at 330 K come in through the floor, the walls hold 310 K, the column starts at 300 K and leaves
/// through a pressure outlet; after 8 steps the stage's heat against the host's (the inlet's sources, the outlet's carrying out, the walls).
#[test]
fn the_heat_stage_agrees_with_the_host_with_an_inlet_and_a_pressure_outlet_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup =
        flowing(eulerian_sand_free(air(0.02, 3e-3, 300.0)), side_walls(Some(fixed_t(310.0)), Some(fixed_t(310.0))), inlet_floor(0.1, 330.0, 0.05, 0.3, 360.0), "laminar", 300.0);
    let (st, _) = stage_case(&ctx, "inlet and pressure outlet", &setup, flow_mesh, 8, 0.01, 1e-3);
    // the inlet's temperatures are in the answer: the cells at the floor are warmer than the walls and the start
    let tc = &heat_fields(&st.cpu.solver)[0];
    assert!(tc[0] > 301.0, "the cell at the floor is at {} K", tc[0]);
}

/// Sand through an inlet: the dispersed phase's temperature is its own (the particles' heat capacity is that of the water around them within a factor
/// of 40, so they keep their temperature while the water changes theirs): water at 330 K and sand at 360 K come in through the floor into a column at
/// 300 K with walls at 310 K, and leave through a pressure outlet; after 8 steps the stage's heat against the host's, the dispersed phase's temperature
/// differing from the continuous phase's by more than a degree (where the exchange had not finished), which is what the dispersed phase's solve (its
/// inlet condition, its upwind convection) carries. The temperatures' bound is 1e-9 K here (the others' is 1e-10 K): the case measures 2.4e-10 K in the
/// dispersed phase, which is what the host's linear solve leaves (it stops at a normalised residual of 1e-12 with the temperatures at 300 to 360 K and
/// a heat of 3e7 W/m3 in the cells of the inlet), not a difference of the schemes: with the tolerance of both sides' solves at 1e-16 (a temporary
/// change, measured once) the two sides agree to 2.8e-13 K, 1.7e-13 K and 6.3e-14 of the heat.
#[test]
fn the_heat_stage_agrees_with_the_host_with_sand_through_an_inlet_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup =
        flowing(eulerian_sand_free(sand(0.02, 3e-3, 300.0)), side_walls(Some(fixed_t(310.0)), Some(fixed_t(310.0))), inlet_floor(0.5, 330.0, 0.1, 0.3, 360.0), "laminar", 300.0);
    // the sand's inlet names the phase "Air" in the helper: the phase of this case is "Sand"
    let mut setup = serde_json::to_value(&setup).unwrap();
    setup["regions"][0]["boundaries"][0]["eulerian"]["phases"][0]["phase"] = json!("Sand");
    let setup: Setup = serde_json::from_value(setup).unwrap();
    let (st, e) = stage_case_within(&ctx, "sand through an inlet", &setup, flow_mesh, 8, 0.01, 1e-3, &|_| {}, 1e-9);
    let h = heat_fields(&st.cpu.solver);
    let gap = h[0].iter().zip(&h[1]).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    println!("the dispersed phase's temperature differs from the continuous phase's by up to {gap:.2} K; the stage's agreement {e:?}");
    assert!(gap > 1.0, "the two phases' temperatures are the same to {gap} K: the exchange had finished everywhere");
}

/// The model with one phase as given (no extra settings).
fn eulerian_sand_free(phase: Value) -> Value {
    json!({"phases": [phase]})
}

/// The k-omega SST column fed through the floor (air at 360 K and water at 330 K, the walls at 310 K, the column at 300 K to start with), after 8
/// steps: the stage's heat against the host's with the eddy viscosity in the continuous phase's diffusivity and the wall treatment's viscosity in the
/// walls' conductivity, with the eddy diffusivity in the dispersed phase on and off. The eddy viscosity is in the stage (the two settings end in
/// temperatures that differ by far more than the agreement) and so is the wall function (the walls' conductivity is more than the molecular one).
#[test]
fn the_heat_stage_agrees_with_the_host_with_the_sst_turbulence_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup = flowing(
        eulerian_sand_free(air(0.02, 3e-3, 300.0)),
        side_walls(Some(fixed_t(310.0)), Some(fixed_t(310.0))),
        inlet_floor(0.1, 330.0, 0.05, 0.3, 360.0),
        "k_omega_sst",
        300.0,
    );
    let mut results = Vec::new();
    for dispersed in [false, true] {
        let label = format!("SST, the dispersed phase's eddy diffusivity {}", if dispersed { "on" } else { "off" });
        let (st, _) = stage_case_with(&ctx, &label, &setup, flow_mesh, 8, 0.01, 1e-3, &move |s: &mut TwoFluid| s.settings.dispersed_turbulent = dispersed);
        let t = st.cpu.solver.turbulence.as_ref().expect("turbulence");
        let nut = t.nut().iter().fold(0.0f64, |m, x| m.max(*x));
        let pr = st.cpu.solver.settings.pair;
        let (nu, hs) = (pr.mu_c / pr.rho_c, st.cpu.solver.heat.as_ref().unwrap().s.clone());
        // the continuous phase's diffusivity of heat: the molecular one and the eddy one
        let (molecular, eddy) = (hs.k_c / (pr.rho_c * hs.cp_c), nut / hs.prandtl_t);
        let nb = st.cpu.solver.m.mesh.n_faces() - st.cpu.solver.m.n_internal();
        let wall = (0..nb).fold(0.0f64, |m, b| m.max(t.wall_nu(b, nu) / nu));
        println!("{label}: the eddy diffusivity of heat is {:.0} times the molecular one, the wall treatment's viscosity {wall:.2} times the molecular one", eddy / molecular);
        assert!(eddy > 10.0 * molecular, "the eddy diffusivity is {eddy} against the molecular {molecular}");
        results.push(heat_fields(&st.cpu.solver));
    }
    // the two settings end elsewhere: the dispersed phase's eddy diffusivity is in the stage
    let d = diff(&results[0][1], &results[1][1]);
    println!("the dispersed phase's temperature differs by {d:.2e} K between the two settings");
    assert!(d > 1e-8, "the dispersed phase's eddy diffusivity changes the temperature by {d:e} K only");
}

/// The population balance with the constant break-up and coalescence kernels (`classes` classes from 1.5 to 9 mm).
fn constant_population(classes: usize, frequency: f64, rate: f64) -> Value {
    json!({"classes": classes, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "constant", "frequency": frequency},
           "coalescence": {"type": "constant", "rate": rate}, "dissipation_floor": 0.0})
}

/// The Sauter mean diameters of the cells of a solver.
fn d32_of(s: &TwoFluid) -> Vec<f64> {
    s.pop.as_ref().expect("a population balance").d32_ref.clone()
}

/// The CPU's run of `setup` on `mesh` after `steps` steps of at most `cap` s.
fn cpu_run(setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64) -> EulerianRun {
    let (mut cpu, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    advance_cpu(&mut cpu, steps, cap);
    cpu
}

/// A mesh with more inner faces, boundary faces and cells than a workgroup has threads (256), so that every kernel of the assembly runs in several
/// workgroups: 70 x 70 cells of 2 mm. (The other stage cases have 72 to 96 cells with fewer than 256 inner faces and fewer than 256 boundary faces,
/// the empty faces of the two flat sides included: one workgroup each.)
fn big_mesh() -> fluidcraft_mesh::PolyMesh {
    column(70, 70, 0.14, 0.14)
}

/// The heat stage on `big_mesh` (4900 cells): air at 360 K and water at 330 K through the floor, a wall at 315 K on one side and a convection wall
/// (250 W/m2K to 295 K) on the other, a pressure outlet, 8 steps on the CPU and then the stage on both sides: the matrices' kernels (time terms, faces,
/// boundary faces, cells) and the exchange run in many workgroups, and the two solves (more iterations than on the small meshes) meet the rule.
#[test]
fn the_heat_stage_on_a_mesh_of_many_workgroups_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup = flowing(
        eulerian_sand_free(air(0.02, 3e-3, 300.0)),
        side_walls(Some(fixed_t(315.0)), Some(convection(250.0, 295.0))),
        inlet_floor(0.1, 330.0, 0.05, 0.3, 360.0),
        "laminar",
        300.0,
    );
    let (st, _) = stage_case(&ctx, "4900 cells", &setup, big_mesh, 8, 0.01, 1e-3);
    let m = &st.cpu.solver.m;
    let (cells, inner, boundary) = (m.n_cells(), m.n_internal(), m.mesh.n_faces() - m.n_internal());
    println!(
        "4900 cells: {cells} cells, {inner} inner faces and {boundary} boundary faces ({} workgroups of 256 threads for the cells, {} for the inner faces)",
        cells.div_ceil(256),
        inner.div_ceil(256)
    );
    assert!(cells > 256 && inner > 256 && boundary > 256, "{cells} cells, {inner} inner faces, {boundary} boundary faces");
    let solves = st.gpu.heat_solves().expect("the stage solved");
    println!(
        "TABLE | the heat stage | 4900 cells | F64 | {cells} cells, {inner} inner and {boundary} boundary faces | the solves took {} and {} iterations",
        solves[0].iterations, solves[1].iterations
    );
}

/// A population balance with break-up and coalescence and the heat between the phases: in a step the sources come before the heat (the host's
/// `population_step`, then `heat_step`), so the Nusselt number and the interfacial area the heat reads are those of the Sauter diameters after them. A
/// stage of 0.4 s from the state after 8 steps, with the wall at 320 K: the device (its `heat` runs the sources first) is the host's to the bounds of the
/// stage, and the host with the two the other way round, the heat before the sources, ends elsewhere by far more (the order is in the answer).
#[test]
fn the_population_balance_sources_come_before_the_heat_as_on_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    // air bubbles in water give their heat away within a millisecond (Nu 30 at their slip) whatever their size: a constant Nusselt number of 0.01 makes
    // the exchange slow (a relaxation time of 0.3 s) so that the diameter is in the answer of a step of 0.4 s
    let eulerian = json!({"phases": [air(0.05, 3e-3, 300.0)], "population": constant_population(8, 0.8, 2e-7), "heat": {"type": "constant", "value": 0.01}});
    let setup = setup_with(eulerian, walls(Some(fixed_t(320.0))), "laminar", [0.0, -9.80665, 0.0], 350.0);
    let mut st = Stage::new(&ctx, Precision::F64, &setup, stage_mesh, 8, 0.02);
    st.dt = 0.4;
    let d_before = d32_of(&st.cpu.solver);
    let e = st.run();
    let d_after = d32_of(&st.cpu.solver);
    let moved = d_before.iter().zip(&d_after).fold(0.0f64, |m, (a, b)| m.max((a - b).abs() / a));
    show("the stage with a population balance (0.4 s)", &e);
    println!("the sources changed the Sauter diameter of a cell by up to {:.1} percent", 100.0 * moved);
    assert!(get(&e, "tc") < STAGE_T && get(&e, "td") < STAGE_T && get(&e, "q") < STAGE_Q, "{e:?}");
    assert!(moved > 0.05, "the sources moved the Sauter diameters by {moved} only");
    // the device's Sauter diameters are the host's after the stage (the sources ran on the device, in the heat stage)
    let host_d = d32_of(&st.host.solver);
    assert!(rel(&host_d, &d_after) < 1e-9, "the Sauter diameters after the stage differ by {:e}", rel(&host_d, &d_after));
    // the host with the heat before the sources: another answer
    let mut other = cpu_run(&setup, stage_mesh, 8, 0.02);
    let (dt, alpha_old) = (0.4, other.solver.alpha.clone());
    other.solver.transport(dt);
    other.solver.heat_step(dt, &alpha_old);
    host_population_step(&mut other.solver, dt);
    let (right, wrong) = (heat_fields(&st.cpu.solver), heat_fields(&other.solver));
    let d = diff(&right[0], &wrong[0]).max(diff(&right[1], &wrong[1]));
    let dq = rel(&wrong[2], &right[2]);
    println!("TABLE | the population balance before the heat | F64 | the sources moved d32 by {:.0} percent | the other order differs by {d:.1e} K and {dq:.1e} in the heat | the device against the host {:.1e} K, {:.1e}", 100.0 * moved, get(&e, "td"), get(&e, "q"));
    assert!(d > 1e-4 && dq > 1e-3, "the order of the sources and the heat changes the answer by {d:e} K and {dq:e} only");
}

// ---- S3. runs on both sides ---------------------------------------------------------------------------------------------------------------

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The viscosity the wall treatment gives each boundary face (the molecular one without a turbulence model): what the next step's heat reads for the
/// walls' conductivity (the turbulence is updated at the end of a step, after the heat).
fn wall_viscosities(s: &TwoFluid) -> Vec<f64> {
    let nu = s.settings.pair.mu_c / s.settings.pair.rho_c;
    let nb = s.m.mesh.n_faces() - s.m.n_internal();
    (0..nb).map(|b| s.turbulence.as_ref().map_or(nu, |t| t.wall_nu(b, nu))).collect()
}

/// The heat the phases store in a state, J: V (alpha_c rho_c c_c T_c + alpha_d rho_d c_d T_d) summed over the cells, each fraction as the matrices of the
/// heat weigh it (not below `ALPHA_MIN`).
fn stored_heat(s: &TwoFluid) -> f64 {
    let h = s.heat.as_ref().expect("the case has heat transfer");
    let pr = s.settings.pair;
    let (rcp_c, rcp_d) = (pr.rho_c * h.s.cp_c, pr.rho_d * h.s.cp_d);
    let vol = s.m.mesh.cell_volumes();
    (0..vol.len()).map(|c| vol[c] * ((1.0 - s.alpha[c]).max(ALPHA_MIN) * rcp_c * h.tc[c] + s.alpha[c].max(ALPHA_MIN) * rcp_d * h.td[c])).sum()
}

/// The heat the boundaries brought into the domain over the step that ended in the state `s`, J: what the volume fluxes of the phases carry through the
/// faces (the inlets' temperatures where the flux comes in, the cell's own where it leaves), and the walls' conditions of the continuous phase (the
/// fixed temperature through the wall's conductance, the heat flux, the convection through the two resistances in series) with `nuw`, the wall
/// treatment's viscosities of the step's start. The temperatures the solves left are what the faces carry: the exchange of the phases comes after them
/// and keeps the heat of each cell, so they follow from the state after it and its heat (`q dt` moved from the continuous to the dispersed phase).
fn brought_heat(s: &TwoFluid, nuw: &[f64], dt: f64) -> f64 {
    let h = s.heat.as_ref().expect("the case has heat transfer");
    let pr = s.settings.pair;
    let (rcp_c, rcp_d) = (pr.rho_c * h.s.cp_c, pr.rho_d * h.s.cp_d);
    let nu_c = pr.mu_c / pr.rho_c;
    let (m, ni) = (&s.m, s.m.n_internal());
    let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
    let (mut tcs, mut tds) = (h.tc.clone(), h.td.clone());
    for c in 0..m.n_cells() {
        let a = s.alpha[c];
        if a > 0.0 {
            tcs[c] += h.q[c] * dt / ((1.0 - a) * rcp_c);
            tds[c] -= h.q[c] * dt / (a * rcp_d);
        }
    }
    let mut watts = 0.0;
    for f in ni..m.mesh.n_faces() {
        let b = f - ni;
        let patch = m.face_patch[b];
        if matches!(s.bcs[patch], PatchBc::Empty) {
            continue;
        }
        let (th, p) = (h.s.patches[patch], own[f]);
        let (gc, gd) = (s.gc[f], s.gd[f]);
        watts -= match th {
            ThermalPatch::Inlet { tc, .. } if gc < 0.0 => gc * rcp_c * tc,
            _ => gc * rcp_c * tcs[p],
        };
        watts -= match th {
            ThermalPatch::Inlet { td, .. } if gd < 0.0 => gd * rcp_d * td,
            _ => gd * rcp_d * tds[p],
        };
        if matches!(s.bcs[patch], PatchBc::Wall) {
            let af = 1.0 - s.alpha[p];
            let area = dot3(sf[f], sf[f]).sqrt();
            let kw = h.s.k_c + rcp_c * (nuw[b] - nu_c).max(0.0) / h.s.prandtl_t;
            let coef = dot3(sf[f], sf[f]) / dot3(m.delta[f], sf[f]).max(1e-300);
            match th {
                ThermalPatch::Temperature(tw) => watts += af * kw * coef * (tw - tcs[p]),
                ThermalPatch::Flux(q) => watts += q * area,
                ThermalPatch::Convection { htc, ambient } => watts += (ambient - tcs[p]) / (1.0 / (htc * area) + 1.0 / (af * kw * coef).max(1e-300)),
                _ => {}
            }
        }
    }
    watts * dt
}

/// The heat balance of one side's run: what the phases stored at the start, what the boundaries brought in over each step (from the state after it) and
/// what the phases store now, and the worst imbalance of one step.
#[derive(Clone, Debug)]
struct Balance {
    stored0: f64,
    stored: f64,
    brought: f64,
    steps: Vec<f64>,
}

impl Balance {
    fn start(s: &TwoFluid) -> Balance {
        let e = stored_heat(s);
        Balance { stored0: e, stored: e, brought: 0.0, steps: Vec::new() }
    }

    /// Account for the step `dt` that ended in the state `s`.
    fn step(&mut self, s: &TwoFluid, nuw: &[f64], dt: f64) {
        let (e, b) = (stored_heat(s), brought_heat(s, nuw, dt));
        self.steps.push((e - self.stored) - b);
        self.brought += b;
        self.stored = e;
    }

    /// How much the phases' stored heat changed over the run, J.
    fn change(&self) -> f64 {
        self.stored - self.stored0
    }

    /// The change of the stored heat less what came in: the balance's error, J.
    fn residual(&self) -> f64 {
        self.change() - self.brought
    }

    /// The size the balance's numbers are measured against: the larger of what came in and the change.
    fn scale(&self) -> f64 {
        self.change().abs().max(self.brought.abs())
    }

    /// The worst error of one step over the run's scale.
    fn worst_step(&self) -> f64 {
        self.steps.iter().fold(0.0f64, |m, e| m.max(e.abs())) / self.scale().max(1e-300)
    }
}

/// A case to run on both sides: `steps` steps on the CPU's time steps (`max_dt` capped at `cap`), compared at the steps in `at` and the last.
struct Case {
    name: &'static str,
    setup: Setup,
    steps: usize,
    cap: f64,
    at: Vec<usize>,
}

impl Case {
    fn new(name: &'static str, setup: Setup, steps: usize, cap: f64, at: &[usize]) -> Case {
        Case { name, setup, steps, cap, at: at.to_vec() }
    }
}

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver, the errors at the steps asked for, the statistics
/// of both sides' steps, the heat balances of the device's run and of the CPU's and the largest difference of temperature in the run.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    checks: Vec<(usize, Errors)>,
    stats: Vec<(StepStats, StepStats)>,
    balance: [Balance; 2],
    spread: f64,
}

/// The smallest and the largest temperature of either phase.
fn temperature_range(s: &TwoFluid) -> (f64, f64) {
    let h = s.heat.as_ref().expect("heat");
    h.tc.iter().chain(h.td.iter()).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| (lo.min(*t), hi.max(*t)))
}

/// Run `case` on both sides in `prec` with the device's `options`, the turbulence's solves at `tight_for(prec)` on the device and `tight()` on the CPU,
/// the device's state brought to the host after every step for the heat balance. `each` sees the device after every step.
fn drive(ctx: &Arc<GpuContext>, prec: Precision, options: GpuTwoFluidOptions, case: &Case, mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats)) -> Drive {
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", flow_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", flow_mesh()).unwrap();
    let mut gpu = gpu_with_options(ctx, &host.solver, prec, options).unwrap_or_else(|e| panic!("{e}"));
    if let Some(t) = gpu.turb.as_mut() {
        t.controls = tight_for(prec);
    }
    let mut balance = [Balance::start(&host.solver), Balance::start(&cpu.solver)];
    let (mut checks, mut stats) = (Vec::new(), Vec::new());
    let mut spread = 0.0f64;
    for k in 1..=case.steps {
        let dt = cpu.solver.max_dt().min(case.cap);
        let (nuw_g, nuw_c) = (wall_viscosities(&host.solver), wall_viscosities(&cpu.solver));
        let sc = with_transport_controls(tight(), || cpu.solver.step(dt)).unwrap();
        let sg = gpu.step(dt).unwrap();
        if prec == Precision::F64 {
            // every solve of the heat meets the CPU's rule (a normalised residual of 1e-12) in every step of a 64-bit run
            if let Some(h) = gpu.heat_solves() {
                assert!(h[0].converged && h[1].converged, "{}: step {k}: a heat solve did not meet its rule: {h:?}", case.name);
            }
        }
        gpu.to_host(&mut host.solver).unwrap();
        balance[0].step(&host.solver, &nuw_g, dt);
        balance[1].step(&cpu.solver, &nuw_c, dt);
        let (lo, hi) = temperature_range(&cpu.solver);
        spread = spread.max(hi - lo);
        each(k, &gpu, &sg);
        stats.push((sg, sc));
        if case.at.contains(&k) || k == case.steps {
            let mut e = state_errors(&host.solver, &cpu.solver);
            if cpu.solver.pop.is_some() {
                e.extend(pop_errors(&host.solver, &cpu.solver));
            }
            e.extend(heat_errors(&host.solver, &cpu.solver));
            show(&format!("{} {prec:?}, step {k} (dt {dt:.4} s, {} and {} sub-steps)", case.name, sg.substeps, sc.substeps), &e);
            checks.push((k, e));
        }
    }
    Drive { cpu, host, gpu, checks, stats, balance, spread }
}

/// The bounds of a run's agreement: `fields` for the fields, `alpha` and `turbulence` for the volume fraction and the eddy viscosity, k and omega,
/// `classes` for the classes' fractions (of the largest volume fraction) and the Sauter mean diameter, `sum` for the classes' sum against the volume
/// fraction, `temperature` for the temperatures (over the largest difference of temperature in the run), `q` for the interphase heat (over its largest
/// entry) and `balance` for the heat balance (over the larger of the heat that came in and the change of the stored heat).
struct Bounds {
    fields: f64,
    alpha: f64,
    turbulence: f64,
    classes: f64,
    sum: f64,
    temperature: f64,
    kelvin: f64,
    q: f64,
    balance: f64,
}

impl Bounds {
    /// The 64-bit bounds of the work package: 1e-9 for the flow and the classes, 1e-9 of the temperature difference, 1e-8 for the heat and 1e-9 for the balance.
    fn f64() -> Bounds {
        Bounds { fields: 1e-9, alpha: 1e-9, turbulence: 1e-9, classes: 1e-9, sum: 1e-13, temperature: 1e-9, kelvin: f64::INFINITY, q: 1e-8, balance: 1e-9 }
    }

    fn of(&self, name: &str, spread: f64) -> f64 {
        match name {
            "alpha" => self.alpha,
            "nut" | "k" | "omega" => self.turbulence,
            "sum" => self.sum,
            "classes" | "d32" => self.classes,
            "tc" | "td" => (self.temperature * spread).min(self.kelvin),
            "q" => self.q,
            _ => self.fields,
        }
    }
}

/// The run against the CPU's: every error at every check within its bound, the count of sub-steps within `slack` of the CPU's in every step, and the
/// heat balance: the change of the stored heat, what the boundaries brought in and the balance's error of the device's run equal to the CPU's within
/// `balance` of the larger of the CPU's two numbers. Prints the line of the table and returns the CPU's balance (its error over its scale).
fn check_run(label: &str, prec: Precision, d: &Drive, b: &Bounds, slack: usize) -> f64 {
    let (mut fields, mut alpha, mut turbulence, mut classes, mut sum, mut tc, mut td, mut q) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (k, e) in &d.checks {
        for (name, v) in e {
            assert!(*v < b.of(name, d.spread), "{label}, {prec:?}: step {k}: {name}: {v:e} (bound {:e})", b.of(name, d.spread));
            match *name {
                "alpha" => alpha = alpha.max(*v),
                "nut" | "k" | "omega" => turbulence = turbulence.max(*v),
                "classes" | "d32" => classes = classes.max(*v),
                "sum" => sum = sum.max(*v),
                "tc" => tc = tc.max(*v),
                "td" => td = td.max(*v),
                "q" => q = q.max(*v),
                _ => fields = fields.max(*v),
            }
        }
    }
    let mut differ = 0;
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert!(g.substeps.abs_diff(c.substeps) <= slack, "{label}, {prec:?}: sub-steps of step {}: {} against the CPU's {}", k + 1, g.substeps, c.substeps);
        differ += usize::from(g.substeps != c.substeps);
    }
    let [g, c] = &d.balance;
    let scale = c.scale().max(1e-300);
    let (e_change, e_brought, e_residual) = ((g.change() - c.change()).abs() / scale, (g.brought - c.brought).abs() / scale, (g.residual() - c.residual()).abs() / scale);
    println!(
        "{label}, {prec:?}: the heat balance: the phases' stored heat changed by {:.6e} J, the boundaries brought {:.6e} J; the error {:.2e} J on the device ({:.1e} of the scale, {:.1e} in the worst step) and {:.2e} J on the CPU ({:.1e}, {:.1e}); the device against the CPU: {e_change:.1e}, {e_brought:.1e}, {e_residual:.1e}",
        c.change(),
        c.brought,
        g.residual(),
        g.residual().abs() / scale,
        g.worst_step(),
        c.residual(),
        c.residual().abs() / scale,
        c.worst_step()
    );
    println!(
        "TABLE | {label} | {prec:?} | {} steps | fields {fields:.1e} | alpha {alpha:.1e} | turbulence {turbulence:.1e} | classes {classes:.1e} | sum {sum:.1e} | tc {tc:.1e} | td {td:.1e} | q {q:.1e} | the largest difference of temperature {:.1} K | heat balance {:.1e} (change), {:.1e} (brought), {:.1e} (error) of the CPU's | sub-steps differ in {differ} steps",
        d.checks.last().map_or(0, |c| c.0),
        d.spread,
        e_change,
        e_brought,
        e_residual
    );
    assert!(
        e_change < b.balance && e_brought < b.balance && e_residual < b.balance,
        "{label}, {prec:?}: the heat balance of the device against the CPU's: {e_change:e}, {e_brought:e}, {e_residual:e}"
    );
    c.residual().abs() / scale
}

/// The run's temperatures are not the start's, there is heat between the phases, and the volume fractions stay between 0 and 1: the comparisons have
/// something to compare. Returns how far the CPU's temperatures moved (K, the continuous and the dispersed phase's) and the largest interphase heat.
fn heat_in_the_run(d: &Drive, start: &[Vec<f64>; 3]) -> [f64; 3] {
    let now = heat_fields(&d.cpu.solver);
    let moved = [diff(&now[0], &start[0]), diff(&now[1], &start[1]), largest(&[&now[2]])];
    println!("the CPU's temperatures moved by {:.2} K and {:.2} K over the run, the interphase heat is up to {:.3e} W/m3", moved[0], moved[1], moved[2]);
    assert!(moved[0] > 5.0 && moved[1] > 5.0 && moved[2] > 1.0, "{moved:?}");
    moved
}

/// The laminar column fed through the floor (water at 330 K, air at 360 K), a wall at 310 K on the left, a heat flux of 2e4 W/m2 into the fluid through
/// the wall on the right, a pressure outlet, 2 percent of 3 mm bubbles at 300 K in water at 300 K to start with, and the population balance with the
/// constant break-up and coalescence kernels.
fn laminar_heated_column() -> Setup {
    let eulerian = json!({"phases": [air(0.02, 3e-3, 300.0)], "population": constant_population(8, 0.8, 2e-7)});
    flowing(eulerian, side_walls(Some(fixed_t(310.0)), Some(flux_q(2.0e4))), inlet_floor(0.1, 330.0, 0.05, 0.3, 360.0), "laminar", 300.0)
}

/// The k-omega SST column fed in the same way with a convection wall on the left (300 W/m2K to 290 K), a wall at 312 K on the right and the turbulent
/// kernels of Luo and Svendsen (break-up) and Prince and Blanch (coalescence), the dissipation rate from the SST's own k and eddy viscosity.
fn sst_heated_column() -> Setup {
    let pop = json!({"classes": 10, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "luo_svendsen"}, "coalescence": {"type": "prince_blanch"}, "dissipation_floor": 0.0});
    let eulerian = json!({"phases": [air(0.02, 3e-3, 300.0)], "population": pop});
    flowing(eulerian, side_walls(Some(convection(300.0, 290.0)), Some(fixed_t(312.0))), inlet_floor(0.1, 330.0, 0.05, 0.3, 360.0), "k_omega_sst", 300.0)
}

/// The start of a case's temperatures, from a fresh run of it.
fn start_of(setup: &Setup) -> [Vec<f64>; 3] {
    heat_fields(&eulerian_run(setup, "Column", flow_mesh()).unwrap().0.solver)
}

/// The laminar flowing column (inlets' temperatures, a wall at a fixed temperature, a wall heat flux, a pressure outlet, the constant kernels of the
/// population balance), 30 steps on the CPU's time steps (at most 10 ms) in 64-bit numbers: at steps 1, 5, 15 and 30 the fields, the classes, the
/// temperatures and the interphase heat against the CPU's, the sub-steps of every step, and the heat balance.
#[test]
fn the_laminar_heated_column_with_a_population_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "laminar heated column, constant kernels";
    let setup = laminar_heated_column();
    let case = Case::new(name, setup.clone(), 30, 0.01, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    heat_in_the_run(&d, &start_of(&setup));
}

/// The k-omega SST flowing column (inlets' temperatures, a convection wall, a wall at a fixed temperature, a pressure outlet, the turbulent kernels of
/// the population balance; the eddy diffusivity of heat in both phases and the wall treatment's conductivity), 30 steps in 64-bit numbers, the same
/// bounds as the laminar column's.
#[test]
fn the_sst_heated_column_with_both_turbulent_kernels_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "SST heated column, turbulent kernels";
    let setup = sst_heated_column();
    let case = Case::new(name, setup.clone(), 30, 0.01, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    heat_in_the_run(&d, &start_of(&setup));
    let nut = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    println!("the largest eddy viscosity {nut:.3e} m2/s");
    assert!(nut > 1e-6, "the turbulence has developed: {nut:e}");
}

/// The mixed-precision pressure solve with heat (a 64-bit state, the multigrid cycle in 32-bit numbers as the preconditioner of a 64-bit conjugate
/// gradient), the laminar flowing column, 20 steps, to the bounds of the 64-bit runs (the heat does not depend on the pressure solver but through the
/// fluxes it makes).
#[test]
fn the_heated_column_with_the_mixed_pressure_solve_agrees_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let mixed = GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() };
    let name = "laminar heated column, mixed pressure solve";
    let setup = laminar_heated_column();
    let case = Case::new(name, setup.clone(), 20, 0.01, &[1, 5]);
    let d = drive(&ctx, Precision::F64, mixed, &case, |_, _, _| {});
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    heat_in_the_run(&d, &start_of(&setup));
    println!("the last step's pressure solves: {:?}", d.gpu.pressure_report());
}

// ---- what the heat costs ------------------------------------------------------------------------------------------------------------------

/// The same case without the energy equation, and so without heat between the phases (the flow is the same: the heat does not act on it until the gas
/// expands).
fn without_heat(setup: &Setup) -> Setup {
    let mut v = serde_json::to_value(setup).unwrap();
    v["physics"][0].as_object_mut().unwrap().remove("energy");
    for p in v["physics"][0]["eulerian"]["phases"].as_array_mut().unwrap() {
        p.as_object_mut().unwrap().remove("temperature");
    }
    for b in v["regions"][0]["boundaries"].as_array_mut().unwrap() {
        b.as_object_mut().unwrap().remove("thermal");
        if let Some(phases) = b.pointer_mut("/eulerian/phases").and_then(|x| x.as_array_mut()) {
            for p in phases {
                p.as_object_mut().unwrap().remove("temperature");
            }
        }
    }
    serde_json::from_value(v).unwrap()
}

/// The flowing column of the cost tests, laminar or with SST, with the constant kernels of the population balance or without one, heated or not.
fn counted_column(heat: bool, sst: bool, population: bool) -> Setup {
    let mut eulerian = json!({"phases": [air(0.02, 3e-3, 300.0)]});
    if population {
        eulerian["population"] = constant_population(8, 0.8, 2e-7);
    }
    let setup =
        flowing(eulerian, side_walls(Some(fixed_t(310.0)), Some(flux_q(2.0e4))), inlet_floor(0.1, 330.0, 0.05, 0.3, 360.0), if sst { "k_omega_sst" } else { "laminar" }, 300.0);
    if heat {
        setup
    } else {
        without_heat(&setup)
    }
}

/// What a step costs the host: the submissions, read-backs, dispatches and buffer writes per step over `steps` steps of 10 ms after three of warming
/// up, the submissions of the first step, the sub-steps of every step, the pressure iterations of the steps counted and the iterations of the two heat
/// solves of the steps counted.
struct Cost {
    submits: f64,
    readbacks: f64,
    dispatches: f64,
    writes: f64,
    first: f64,
    substeps: Vec<usize>,
    iterations: usize,
    heat_iterations: [usize; 2],
    total_dispatches: u64,
}

/// The step the counting starts at: after the first and two steps of warming up.
const COUNTED_FROM: usize = 3;

fn cost_of(ctx: &Arc<GpuContext>, prec: Precision, s: &Setup, steps: usize) -> Cost {
    let (run, _) = eulerian_run(s, "Column", flow_mesh()).unwrap();
    let mut g = gpu_with(ctx, &run.solver, prec).unwrap_or_else(|e| panic!("{e}"));
    let start = gpu::stats();
    let mut substeps = vec![g.step(0.01).unwrap().substeps];
    let first = gpu::stats().since(start).submits as f64;
    for _ in 0..COUNTED_FROM - 1 {
        substeps.push(g.step(0.01).unwrap().substeps);
    }
    let before = gpu::stats();
    let (mut iterations, mut heat_iterations) = (0, [0usize; 2]);
    for _ in 0..steps {
        let st = g.step(0.01).unwrap();
        substeps.push(st.substeps);
        iterations += st.pressure_iterations;
        if let Some(h) = g.heat_solves() {
            heat_iterations[0] += h[0].iterations;
            heat_iterations[1] += h[1].iterations;
        }
    }
    let d = gpu::stats().since(before);
    let n = steps as f64;
    Cost {
        submits: d.submits as f64 / n,
        readbacks: d.readbacks as f64 / n,
        dispatches: d.dispatches as f64 / n,
        writes: d.writes as f64 / n,
        first,
        substeps,
        iterations,
        heat_iterations,
        total_dispatches: d.dispatches,
    }
}

/// The host's cost of a step with heat, against the same step without it (the same flow: the same sub-steps and pressure iterations), laminar and with
/// SST, with and without the population balance's sources, in 64-bit numbers: without heat the counts of the earlier work packages, 7 submissions and 7
/// read-backs per step laminar and 8 and 8 with SST (also in 32-bit numbers, where heat is not on the device); the heat adds one submission and one
/// read-back (the matrices, the two solves side by side and the exchange are one submission, whose read-back carries the solves' residuals; the sources
/// of the population balance ride in it and add dispatches only) and dispatches: the assembly and the exchange, and the blocks of iterations of the two
/// solves.
#[test]
fn the_heat_adds_one_submission_and_one_read_back_to_a_step() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, sst, base) in [("laminar", false, 7.0), ("SST", true, 8.0)] {
            for population in [false, true] {
                let steps = 8;
                let pop = if population { ", population" } else { "" };
                let off = cost_of(&ctx, prec, &counted_column(false, sst, population), steps);
                println!("TABLE | cost of a step without heat | {name}{pop} | {prec:?} | {:.2} submissions and {:.2} read-backs per step, {:.0} dispatches, {:.1} buffer writes; the first step {} submissions", off.submits, off.readbacks, off.dispatches, off.writes, off.first);
                assert_eq!((off.submits, off.readbacks), (base, base), "{name}{pop}, {prec:?}: without heat a step costs what it did");
                if prec == Precision::F32 {
                    continue;
                }
                let on = cost_of(&ctx, prec, &counted_column(true, sst, population), steps);
                let extra = on.total_dispatches as i64 - off.total_dispatches as i64;
                println!(
                    "TABLE | cost of a step with heat | {name}{pop} | {prec:?} | {:.2} submissions and {:.2} read-backs per step (without heat: {:.2} and {:.2}), {:.0} dispatches per step (without: {:.0}), {:.1} buffer writes (without {:.1}); the first step {} submissions (without {}); {extra} more dispatches in {steps} steps ({:.0} a step), the heat solves took {} and {} iterations in them; sub-steps {:?}",
                    on.submits,
                    on.readbacks,
                    off.submits,
                    off.readbacks,
                    on.dispatches,
                    off.dispatches,
                    on.writes,
                    off.writes,
                    on.first,
                    off.first,
                    extra as f64 / steps as f64,
                    on.heat_iterations[0],
                    on.heat_iterations[1],
                    &on.substeps[COUNTED_FROM..]
                );
                assert_eq!((&on.substeps, on.iterations), (&off.substeps, off.iterations), "{name}{pop}, {prec:?}: the two cases take the same sub-steps and pressure iterations");
                assert_eq!(on.submits, off.submits + 1.0, "{name}{pop}, {prec:?}: submissions per step");
                assert_eq!(on.readbacks, off.readbacks + 1.0, "{name}{pop}, {prec:?}: read-backs per step");
                assert!(on.first <= off.first + 2.0 && on.first <= 18.0, "{name}{pop}, {prec:?}: the first step costs {} submissions (without heat: {})", on.first, off.first);
                assert!(extra > 0, "the heat adds dispatches");
            }
        }
    }
}

/// `phase_times()` with heat: the heat's share is positive, the sources of the population balance that run ahead of the heat are in the population's, the
/// phases add up to the step's time, and a profiled run gives the unprofiled run's fields, classes and temperatures (to what the order of the
/// submissions leaves: nothing in 64-bit numbers on this device), laminar and with SST.
#[test]
fn the_phase_times_have_the_heat_in_their_own_share_and_the_run_is_the_same() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    for (name, sst) in [("laminar", false), ("SST", true)] {
        let s = counted_column(true, sst, true);
        let (run, _) = eulerian_run(&s, "Column", flow_mesh()).unwrap();
        let mut plain = gpu_with(&ctx, &run.solver, Precision::F64).unwrap();
        let mut timed = gpu_with(&ctx, &run.solver, Precision::F64).unwrap();
        timed.profile = true;
        for k in 0..5 {
            plain.step(0.01).unwrap();
            timed.step(0.01).unwrap();
            let t = timed.phase_times();
            let sum = t.transport + t.population + t.assembly + t.pressure_solve + t.correction + t.turbulence + t.heat;
            println!("{name} step {k}: {t:?} (phases add up to {sum:.4} s)");
            assert!(t.transport > 0.0 && t.population > 0.0 && t.heat > 0.0 && t.assembly > 0.0 && t.pressure_solve > 0.0 && t.correction > 0.0 && t.step > 0.0, "{t:?}");
            assert_eq!(t.turbulence > 0.0, sst, "{name}: {t:?}");
            assert!(sum <= t.step * 1.0001 + 1e-6 && sum >= 0.8 * t.step, "the phases are most of the step: {sum} against {}", t.step);
        }
        // the unprofiled run has no shares
        assert_eq!(plain.phase_times().heat, 0.0);
        let (mut ha, mut hb) = (eulerian_run(&s, "Column", flow_mesh()).unwrap().0, eulerian_run(&s, "Column", flow_mesh()).unwrap().0);
        plain.to_host(&mut ha.solver).unwrap();
        timed.to_host(&mut hb.solver).unwrap();
        let mut e = state_errors(&hb.solver, &ha.solver);
        e.extend(pop_errors(&hb.solver, &ha.solver));
        e.extend(heat_errors(&hb.solver, &ha.solver));
        show(&format!("{name}: profiled run against the unprofiled"), &e);
        let worst = e.iter().fold(0.0f64, |m, (_, v)| m.max(*v));
        assert!(worst < 1e-12, "{name}: {e:?}");
    }
}

/// The kernels of the heat bind at most 11 arrays (`k_eu_hface`: 11, `k_eu_hprep` 10, `k_eu_hcell`, `k_eu_hbnd` and `k_eu_hexch` 9, `k_eu_hterm` 7): after a step
/// of the heated SST column with the population balance, in both precisions where the case runs (the 32-bit one is built with the option that lifts the
/// refusal, `options_for`: the kernels are the same ones, so their bindings are measured there too), the widest kernel this process has built is within the
/// limit of storage buffers every device has (the heat adds no kernel above the 13 of the forces).
#[test]
fn no_kernel_binds_more_arrays_than_the_limit_with_the_heat() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let setup = sst_heated_column();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        let (run, _) = eulerian_run(&setup, "Column", flow_mesh()).unwrap();
        let mut g = gpu_with(&ctx, &run.solver, prec).unwrap();
        g.step(0.01).unwrap();
        let (n, name) = widest_kernel();
        println!("{prec:?}: the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
        assert!(n <= MAX_BOUND_ARRAYS, "{name} binds {n} arrays");
    }
}

// ---- the 32-bit decision ------------------------------------------------------------------------------------------------------------------

/// Heat between the phases is not on the device in 32-bit numbers: `with_options` and `from_device` refuse the case by name (`Precision::F32`), the same
/// case without heat runs in 32-bit numbers and the heated one in 64-bit ones. The measurements behind the refusal are the next test's.
#[test]
fn heat_between_the_phases_in_32_bit_numbers_is_refused_by_name() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let setup = laminar_heated_column();
    let (run, _) = eulerian_run(&setup, "Column", flow_mesh()).unwrap();
    let e = GpuTwoFluid::with_options(&ctx, &run.solver, Precision::F32, GpuTwoFluidOptions::default()).err().expect("heat in 32-bit numbers is refused");
    println!("with_options: {e}");
    assert!(e.contains("heat between the phases") && e.contains("32-bit"), "{e}");
    // from_device takes the same decision (a device made by hand)
    let (fk, k) = kernels(&ctx, Precision::F32);
    let mesh = Arc::new(GpuMesh::upload(&ctx, &run.solver.m).unwrap());
    let geom = Arc::new(GpuGeom::upload(&ctx, &run.solver.m, Precision::F32).unwrap());
    let dev = FvDevice::from_parts(&ctx, fk, k, mesh, geom).unwrap();
    let e = GpuTwoFluid::from_device(dev, &run.solver, GpuTwoFluidOptions::default()).err().expect("heat in 32-bit numbers is refused");
    assert!(e.contains("heat between the phases") && e.contains("32-bit"), "{e}");
    // the case without heat runs in 32-bit numbers, and with heat in 64-bit ones
    let (cold, _) = eulerian_run(&without_heat(&setup), "Column", flow_mesh()).unwrap();
    GpuTwoFluid::new(&ctx, &cold.solver, Precision::F32).unwrap_or_else(|e| panic!("the case without heat in 32-bit numbers: {e}"));
    if ctx.f64 {
        GpuTwoFluid::new(&ctx, &run.solver, Precision::F64).unwrap_or_else(|e| panic!("the case with heat in 64-bit numbers: {e}"));
    }
}

/// The measurements the refusal rests on: the heated columns in 32-bit numbers (the refusal lifted by the option that is there for this test) against the
/// CPU's run. What the decision asks of a precision for heat is the temperatures within 1e-3 K of the CPU's and the heat balance within 1e-4 of the heat
/// that came in (or the change of the stored heat, the larger); 32-bit numbers hold the flow and the classes as they do without heat (1e-5 and better)
/// and the temperatures to a part in 1e5 of their difference, but a temperature near 300 K is stored to 3e-5 K and the run drifts from the CPU's by
/// about 2e-5 K a step (4.6e-4 K after 20 steps, 7.4e-4 after 40, 1.3e-3 after 60), and the heat balance is off by a few hundredths of a joule (round-off
/// of the stored temperatures) whatever the heat that came in is: 2.3e-4 of it after 20 steps, 5.1e-5 after 60. The bounds asserted are a sanity bound
/// of the flow and the classes (the bounds of the earlier work packages) and generous ones for the temperatures and the balance, so the run is the
/// 32-bit approximation of the 64-bit one and not garbage; the table line says whether the two criteria of the decision held.
#[test]
fn the_32_bit_heat_runs_stay_near_the_cpu_but_not_within_what_the_decision_asks() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let bounds = Bounds { fields: 1e-3, alpha: 1e-3, turbulence: 1e-3, classes: 1e-4, sum: 1e-5, temperature: 1.0, kelvin: 3e-3, q: 1e-3, balance: 1e-3 };
    for (name, setup, steps, at) in [
        ("laminar heated column, constant kernels, 20 steps", laminar_heated_column(), 20usize, vec![1usize, 5, 10]),
        ("laminar heated column, constant kernels, 60 steps", laminar_heated_column(), 60, vec![1, 20, 40]),
        ("SST heated column, turbulent kernels, 30 steps", sst_heated_column(), 30, vec![1, 10, 20]),
    ] {
        let case = Case::new(name, setup, steps, 0.01, &at);
        let d = drive(&ctx, Precision::F32, options_for(Precision::F32), &case, |_, _, _| {});
        check_run(name, Precision::F32, &d, &bounds, 1);
        let kelvin = d.checks.iter().flat_map(|(_, e)| e.iter()).filter(|(n, _)| *n == "tc" || *n == "td").fold(0.0f64, |m, (_, v)| m.max(*v));
        let [g, c] = &d.balance;
        let balance = g.residual().abs() / c.scale();
        println!(
            "TABLE | the 32-bit decision | {name} | temperatures {kelvin:.1e} K ({}) | heat balance {balance:.1e} of the heat ({}; {:.2e} J)",
            if kelvin < 1e-3 { "held" } else { "not within 1e-3 K" },
            if balance < 1e-4 { "held" } else { "not within 1e-4" },
            g.residual()
        );
    }
}
