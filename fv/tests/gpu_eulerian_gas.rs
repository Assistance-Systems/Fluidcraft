// SPDX-License-Identifier: AGPL-3.0-or-later
//! The expanding gas on the device (`GpuTwoFluid`, work package E9) against the CPU's (`TwoFluid`, `thermo.rs`): the dispersed phase as an ideal gas whose
//! density follows the pressure and its temperature, its mass carried with the dispersed volume flux, the volume fraction made from that mass, the dilatation
//! and the compressibility in the pressure equation, the buoyancy of every cell, the pressure's level held in the cell highest against gravity, the bubbles'
//! diameter that follows the density, and the gas's ledger.
//!
//! * S1, the kernels alone: the start of the gas from the hydrostatic pressure (`init_gas`), the update after the transport (`gas_update`: density,
//!   volume fraction, dilatation, compressibility) on a table of cells from a pressure of -2e4 to 5e5 Pa and temperatures of 270 to 420 K, and the gas
//!   mass carried over a mesh of 72 x 72 cells with face fluxes of both signs, two inlets (with and without the thermal condition that scales the density),
//!   an outlet and a wall (`gas_advect`), with the mass the boundary faces carried in and out;
//! * S2, the stage: the state of the CPU's expanding column after some steps loaded onto the device, then the transport, the gas's update and one correction
//!   against the host's: a column with a pressure outlet, the closed column with the pressure held in its top cell, a degassing surface (the level flux with the
//!   dilatation), the heat between the phases (the gas density in the heat stage, the temperature in the density), a population balance (the diameters and the
//!   sources follow the volume scale of the bubbles) and the k-omega SST model;
//! * S3, runs on both sides: the mirror of the CPU's deep column (flux of the gas against the pressure ratio, the mass, the diameters), the closed column, the
//!   gas with a population balance and with heat on top, the mixed-precision pressure solve;
//! * what the gas costs: the submissions, read-backs and dispatches of a step with it and without it, and the arrays the kernels bind;
//! * the 32-bit decision of the work package: the same kernel tables, stages, runs and the deep column in 32-bit numbers (gas without heat is allowed, with
//!   heat the earlier package's refusal stands), and the deep column with the mixed-precision pressure solve.
//!
//! Skipped (with a message) where there is no adapter; the tests that need 64-bit floats in shaders are skipped where there are none. On a machine
//! without a GPU run them on a software Vulkan device, in release mode (the CPU solver they are compared with is slow in debug mode):
//! `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv --features gpu --test
//! gpu_eulerian_gas -- --test-threads=1 --nocapture`.
#![cfg(feature = "gpu")]
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::popbal::PopBal;
use fluidcraft_fv::eulerian::thermo::{self, ThermalPatch};
use fluidcraft_fv::eulerian::{PatchBc, StepStats, TwoFluid};
use fluidcraft_fv::gpu::{
    self, kernel_bindings, widest_kernel, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoFluid, GpuTwoFluidOptions, Kernels, Precision, MAX_BOUND_ARRAYS,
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

/// Water at rest under gravity `gravity` with the Eulerian model `eulerian`, the boundaries `boundaries`, the turbulence model `turbulence` and, with
/// `energy` (the starting temperature, K), the energy equation (heat between the phases, the gas's temperature of the cells).
fn setup_with(eulerian: Value, boundaries: Value, turbulence: &str, gravity: [f64; 3], energy: Option<f64>) -> Setup {
    let mut phys = json!({"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": turbulence,
                          "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "eulerian": eulerian});
    if let Some(t) = energy {
        phys["energy"] = json!({"initial_temperature": t});
    }
    serde_json::from_value(json!({
        "physics": [phys],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

/// Air bubbles of `d` m at the volume fraction `alpha` to start with (the case's default interaction: Tomiyama's lift and Antal's wall lubrication, so that
/// the per-cell density reaches every force) and, with heat, at `t_d0` K.
fn air(alpha: f64, d: f64, t_d0: Option<f64>) -> Value {
    let mut a = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": d, "initial": alpha});
    if let Some(t) = t_d0 {
        a["temperature"] = json!(t);
    }
    a
}

/// The model of `phase` with expanding gas and the extra settings `extra` (merged in).
fn gas_model(phase: Value, extra: Value) -> Value {
    let mut e = json!({"phases": [phase], "gas_expansion": true});
    for (k, v) in extra.as_object().unwrap() {
        e[k] = v.clone();
    }
    e
}

/// The four sides as one wall patch.
fn walls() -> Value {
    json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}])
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
    gpu_with_options(ctx, s, prec, GpuTwoFluidOptions::default())
}

/// The options of the 32-bit measurements: the refusal of heat between the phases in 32-bit numbers lifted (the kernels of the gas that read the heat's
/// temperatures are measured in 32-bit numbers with it), the rest as it comes.
fn options_for(prec: Precision) -> GpuTwoFluidOptions {
    GpuTwoFluidOptions { measure_heat_in_32_bit: prec == Precision::F32, ..GpuTwoFluidOptions::default() }
}

fn gpu_with_options(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
    let (fk, k) = kernels(ctx, prec);
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m)?);
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, prec)?);
    GpuTwoFluid::from_device(FvDevice::from_parts(ctx, fk, k, mesh, geom)?, s, options)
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

/// The largest difference of `a` from `b` cell by cell, each over the size of the cell's entry in `b` (for fields that are positive or far from zero).
fn rel_each(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "lengths");
    a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs() / y.abs().max(1e-300)))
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

/// Numbers in [-1, 1] that do not repeat (a linear congruential generator).
fn noise(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

/// The fractional part of `c` times an irrational number: a well spread sequence in [0, 1) of the cells of a table.
fn spread(c: usize, golden: f64) -> f64 {
    (c as f64 * golden).fract()
}

/// The temperature of the gas of a solver without heat, K (the host reads the settings of its gas state, the device builds from the same).
fn set_gas_temperature(s: &mut TwoFluid, t: f64) {
    s.gas.as_mut().expect("gas").s.temperature = t;
    s.settings.gas.as_mut().expect("gas settings").temperature = t;
}

fn gas_of(s: &TwoFluid) -> &thermo::GasState {
    s.gas.as_ref().expect("the case has expanding gas")
}

/// The gas state of `a` (the device's, on the host) against `b` (the CPU's): the density and the mass cell by cell, the dilatation and the compressibility
/// over their largest entry, the pressure the density was taken at (the same pressure) and the ledger.
fn gas_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let (ga, gb) = (gas_of(a), gas_of(b));
    let mut e = vec![
        ("rho", rel_each(&ga.rho, &gb.rho)),
        ("mass", rel(&ga.mass, &gb.mass)),
        ("dilatation", rel(&ga.dilatation, &gb.dilatation)),
        ("compress", rel(&ga.compress, &gb.compress)),
    ];
    if gb.p_used.len() == gb.rho.len() {
        assert_eq!(ga.p_used.len(), gb.p_used.len(), "the compressibility's pressure is valid on both sides or neither");
        e.push(("p_used", rel(&ga.p_used, &gb.p_used)));
    } else {
        assert!(ga.p_used.is_empty(), "the device's compressibility pressure is valid where the host's is not");
    }
    assert_eq!(ga.started, gb.started, "started");
    e
}

// ---- S1. the kernels alone ----------------------------------------------------------------------------------------------------------------

/// The column of the kernel tables: 24 x 24 cells of 1 cm, closed, one wall patch, with expanding air of 4 mm bubbles, with the energy equation (the gas's
/// temperature is the heat's `td` of every cell) or without it (the settings' constant temperature).
fn table_setup(heat: bool) -> Setup {
    setup_with(gas_model(air(0.02, 4e-3, heat.then_some(300.0)), json!({})), walls(), "laminar", [0.0, -9.80665, 0.0], heat.then_some(320.0))
}

fn table_mesh() -> fluidcraft_mesh::PolyMesh {
    column(24, 24, 0.24, 0.24)
}

/// The cases of the kernel tables on the precisions the device has: 64-bit numbers (the bound of the tables is round-off, 1e-13) and 32-bit ones
/// (`s1_bound`), each with the gas at the heat's temperatures and at the settings' one.
fn table_cases(ctx: &Arc<GpuContext>) -> Vec<(Precision, &'static str, bool)> {
    let mut v = Vec::new();
    for prec in [Precision::F64, Precision::F32] {
        if ctx.supports(prec) {
            v.push((prec, "gas at the heat's temperatures", true));
            v.push((prec, "gas at the settings' temperature", false));
        }
    }
    v
}

/// The bound of the kernel tables' agreement with the host's: 1e-13 in 64-bit numbers, 1e-6 in 32-bit ones (a few round-offs of 6e-8 each: measured 2.5e-7 at
/// the worst, the mass of the start of the gas, the density 2.0e-7, the update's volume fraction, density, dilatation and compressibility 1.8e-7, 2.0e-7,
/// 1.1e-7 and 1.7e-7, the transport's mass 1.4e-7 and the mass in and out 9.4e-8 and 4.9e-8).
fn s1_bound(prec: Precision) -> f64 {
    match prec {
        Precision::F64 => 1e-13,
        Precision::F32 => 1e-6,
    }
}

/// The start of the gas (`init_gas`): the density of every cell from the hydrostatic pressure and the temperature, the mass `alpha rho`, the mass in the domain.
/// The pressure runs from -2e4 to 5e5 Pa over the cells, the temperature (with heat) from 270 to 420 K, the volume fraction from 0 to 0.6; the density
/// of every cell and the mass agree to 1e-13 of the host's in 64-bit numbers (`S1_START_32` in 32-bit ones), the mass in the domain to the same.
#[test]
fn the_start_of_the_gas_agrees_with_the_host() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (prec, name, heat) in table_cases(&ctx) {
        let setup = table_setup(heat);
        let (mut cpu, _) = eulerian_run(&setup, "Column", table_mesh()).unwrap();
        let (mut host, _) = eulerian_run(&setup, "Column", table_mesh()).unwrap();
        let n = cpu.solver.m.n_cells();
        for c in 0..n {
            cpu.solver.p.cells[c] = -2e4 + 5.2e5 * spread(c, 0.618_033_988_749_894_8);
            cpu.solver.alpha[c] = 0.6 * spread(c, 0.754_877_666_246_692_7);
        }
        if let Some(h) = cpu.solver.heat.as_mut() {
            for c in 0..n {
                h.td[c] = 270.0 + 150.0 * spread(c, 0.569_840_290_998_053_3);
            }
        } else {
            set_gas_temperature(&mut cpu.solver, 345.0);
        }
        let mut g = gpu_with_options(&ctx, &cpu.solver, prec, options_for(prec)).unwrap_or_else(|e| panic!("{e}"));
        assert!(!gas_of(&cpu.solver).started);
        cpu.solver.init_gas();
        g.init_gas().unwrap();
        g.to_host(&mut host.solver).unwrap();
        let (gc, gh) = (gas_of(&cpu.solver), gas_of(&host.solver));
        assert!(gc.started && gh.started, "both sides started the gas");
        let e = vec![("rho", rel_each(&gh.rho, &gc.rho)), ("mass", rel_each(&gh.mass, &gc.mass)), ("mass0", ((gh.mass0 - gc.mass0) / gc.mass0).abs())];
        show(&format!("{name}, {prec:?}: the start of the gas, the device against the host"), &e);
        println!(
            "{name}: density from {:.4} to {:.4} kg/m3, the mass in the domain {:.6e} kg (host {:.6e})",
            gc.rho.iter().cloned().fold(f64::INFINITY, f64::min),
            gc.rho.iter().cloned().fold(0.0, f64::max),
            gh.mass0,
            gc.mass0
        );
        println!("TABLE | the gas's start | {prec:?} | {n} cells | density {:.1e} | mass {:.1e} | mass in the domain {:.1e} (of the host's)", e[0].1, e[1].1, e[2].1);
        assert!(e.iter().all(|(_, v)| *v < s1_bound(prec)), "{name}, {prec:?}: {e:?}");
        // a gas that has started starts no more
        let before = gh.mass.clone();
        g.init_gas().unwrap();
        g.to_host(&mut host.solver).unwrap();
        assert_eq!(gas_of(&host.solver).mass, before, "init_gas does nothing the second time");
    }
}

/// The update after the transport (`gas_update`): from a table of cells (the static pressure from -2e4 to 5e5 Pa, the temperature of the dispersed phase from 270
/// to 420 K with heat, a mass that makes the volume fraction run from 0 through the clamp at 1 - 1e-9, a volume fraction before the transport that is not the
/// one after, and arbitrary dispersed face fluxes of both signs for the dilatation) the density, the volume fraction, the dilatation, the compressibility
/// and the pressure the density was taken at, against the host's, to 1e-13 in 64-bit numbers (`s1_bound` in 32-bit ones).
#[test]
fn the_gas_update_agrees_with_the_host_on_a_table_of_cells() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for (prec, name, heat) in table_cases(&ctx) {
        let setup = table_setup(heat);
        let (mut cpu, _) = eulerian_run(&setup, "Column", table_mesh()).unwrap();
        let (mut host, _) = eulerian_run(&setup, "Column", table_mesh()).unwrap();
        let (n, nf) = (cpu.solver.m.n_cells(), cpu.solver.m.mesh.n_faces());
        let mut seed = 0x9a5_u64;
        let t_const = 345.0;
        set_gas_temperature(&mut cpu.solver, t_const);
        for c in 0..n {
            cpu.solver.p.cells[c] = -2e4 + 5.2e5 * spread(c, 0.618_033_988_749_894_8);
        }
        if let Some(h) = cpu.solver.heat.as_mut() {
            for c in 0..n {
                h.td[c] = 270.0 + 150.0 * spread(c, 0.754_877_666_246_692_7);
            }
        }
        // the density the host's update will find, to set the mass from it: a volume fraction of 0 in every seventh cell, above the clamp in every eleventh, else up to 1.1
        let ps = cpu.solver.static_pressure();
        let gs = cpu.solver.settings.gas.unwrap();
        let rho_of = |c: usize, t: f64| (gs.p_ref + ps[c]) * gs.molar_mass / (8.314_462_618_153_24 * t);
        let t_of = |c: usize| cpu.solver.heat.as_ref().map_or(t_const, |h| h.td[c]);
        let mass: Vec<f64> = (0..n)
            .map(|c| {
                let a = if c % 7 == 0 {
                    0.0
                } else if c % 11 == 0 {
                    1.3
                } else {
                    1.1 * spread(c, 0.569_840_290_998_053_3)
                };
                a * rho_of(c, t_of(c))
            })
            .collect();
        let alpha_old: Vec<f64> = (0..n).map(|c| 0.5 * spread(c, 0.324_717_957_244_746)).collect();
        {
            let gas = cpu.solver.gas.as_mut().unwrap();
            gas.mass = mass;
            gas.started = true;
            gas.rho = (0..n).map(|c| 1.0 + 0.1 * spread(c, 0.41)).collect();
        }
        for x in cpu.solver.gd.iter_mut() {
            *x = 1e-4 * noise(&mut seed);
        }
        let mut g = gpu_with_options(&ctx, &cpu.solver, prec, options_for(prec)).unwrap_or_else(|e| panic!("{e}"));
        g.set_alpha_old(&alpha_old).unwrap();
        let dt = 0.0137;
        cpu.solver.gas_update(&alpha_old, dt);
        g.gas_update(dt).unwrap();
        g.to_host(&mut host.solver).unwrap();
        let mut e = gas_errors(&host.solver, &cpu.solver);
        e.push(("alpha", rel(&host.solver.alpha, &cpu.solver.alpha)));
        show(&format!("{name}, {prec:?}: the gas update on {n} cells, the device against the host"), &e);
        let gc = gas_of(&cpu.solver);
        let clamped = cpu.solver.alpha.iter().filter(|&&a| (a - (1.0 - 1e-9)).abs() < 1e-15).count();
        let zero = cpu.solver.alpha.iter().filter(|&&a| a == 0.0).count();
        println!(
            "{name}: {clamped} cells at the clamp, {zero} empty, volume fraction up to {:.4}, dilatation {:.3e} to {:.3e} 1/s, compressibility up to {:.3e} 1/Pa",
            cpu.solver.alpha.iter().cloned().fold(0.0, f64::max),
            gc.dilatation.iter().cloned().fold(f64::INFINITY, f64::min),
            gc.dilatation.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
            gc.compress.iter().cloned().fold(0.0, f64::max)
        );
        assert!(clamped > 20 && zero > 20, "the table reaches both ends of the clamp: {clamped} at 1 - 1e-9, {zero} at 0");
        println!(
            "TABLE | the gas update | {prec:?} | {n} cells, {nf} faces | alpha {:.1e} | rho {:.1e} | dilatation {:.1e} | compress {:.1e} | p_used {:.1e}",
            get(&e, "alpha"),
            get(&e, "rho"),
            get(&e, "dilatation"),
            get(&e, "compress"),
            get(&e, "p_used")
        );
        for (k, v) in &e {
            assert!(*v < s1_bound(prec), "{name}, {prec:?}: {k}: {v:e}");
        }
    }
}

/// The 72 x 72 cells of 1 cm of the transport's table: the left and right sides inlets (the left one with the thermal condition of the heat's inlet, the right
/// one without), the floor a wall and the top a pressure outlet.
fn advect_mesh() -> fluidcraft_mesh::PolyMesh {
    column(72, 72, 0.72, 0.72)
}

fn advect_setup(heat: bool) -> Setup {
    let inlet = |name: &str, side: &str, dir: f64| {
        let mut b = json!({"name": name, "surfaces": [side], "type": "inlet", "speed": 0.1, "direction": [dir, 0.0, 0.0],
                           "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.03, "velocity": [0.2 * dir, 0.0, 0.0], "temperature": 350.0}]}});
        if heat {
            b["thermal"] = json!({"type": "temperature", "value": 330.0});
        }
        b
    };
    let b = json!([inlet("West", "left", 1.0), inlet("East", "right", -1.0), {"name": "Floor", "surfaces": ["bottom"], "type": "wall"},
                   {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]);
    setup_with(gas_model(air(0.02, 4e-3, heat.then_some(300.0)), json!({})), b, "laminar", [0.0, -9.80665, 0.0], heat.then_some(320.0))
}

/// The gas mass carried over a sub-step (`gas_advect`): arbitrary dispersed face fluxes of both signs (every 20th zero) through the inner faces and the boundary
/// faces of two inlets, a wall and an outlet, a density and a mass in every cell, the temperatures of the cells; with heat the left inlet has the thermal
/// condition that scales the density by `td / td_in` and the right one has none, without heat neither does. The mass of every cell and the mass that
/// crossed the boundary faces, in and out, against the host's to 1e-13 in 64-bit numbers (`s1_bound` in 32-bit ones).
#[test]
fn the_gas_mass_transport_agrees_with_the_host_over_a_mesh() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mut cases = Vec::new();
    for prec in [Precision::F64, Precision::F32] {
        if ctx.supports(prec) {
            cases.push((prec, "with the heat's thermal inlet", true));
            cases.push((prec, "without heat", false));
        }
    }
    for (prec, name, heat) in cases {
        let setup = advect_setup(heat);
        let (mut cpu, _) = eulerian_run(&setup, "Column", advect_mesh()).unwrap();
        let (mut host, _) = eulerian_run(&setup, "Column", advect_mesh()).unwrap();
        let (n, nf, ni) = (cpu.solver.m.n_cells(), cpu.solver.m.mesh.n_faces(), cpu.solver.m.n_internal());
        assert!(n >= 70 * 70, "{n} cells");
        let mut seed = 0xadd_u64;
        if let Some(h) = cpu.solver.heat.as_mut() {
            // the right inlet has no thermal condition of its own (the case builder gives every inlet one): the host and the device read the table
            let right = cpu.solver.m.mesh.patches().iter().position(|p| p.name == "right").unwrap();
            assert!(matches!(h.s.patches[right], ThermalPatch::Inlet { .. }));
            h.s.patches[right] = ThermalPatch::Adiabatic;
            for c in 0..n {
                h.td[c] = 280.0 + 100.0 * (noise(&mut seed) * 0.5 + 0.5);
            }
        }
        {
            let gas = cpu.solver.gas.as_mut().unwrap();
            for c in 0..n {
                gas.rho[c] = 0.5 + 4.5 * (noise(&mut seed) * 0.5 + 0.5);
                // a mass that the sub-step can take below zero in some cells (the clamp at 0)
                gas.mass[c] = 0.05 * (noise(&mut seed) * 0.5 + 0.5);
            }
            gas.started = true;
        }
        let empty: Vec<bool> = (ni..nf).map(|f| cpu.solver.bcs[cpu.solver.m.face_patch[f - ni]] == PatchBc::Empty).collect();
        let mut gflux = vec![0.0; nf];
        for f in 0..nf {
            let off = f >= ni && empty[f - ni];
            gflux[f] = if off || f % 20 == 7 { 0.0 } else { 3e-3 * noise(&mut seed) };
        }
        assert!(cpu.solver.bcs.iter().any(|b| matches!(b, PatchBc::Outlet { .. })) && cpu.solver.bcs.iter().filter(|b| matches!(b, PatchBc::Inlet { .. })).count() == 2);
        let mut g = gpu_with_options(&ctx, &cpu.solver, prec, options_for(prec)).unwrap_or_else(|e| panic!("{e}"));
        let h = 0.0071;
        let start = gas_of(&cpu.solver).mass.clone();
        {
            let TwoFluid { m, bcs, gas, heat, .. } = &mut cpu.solver;
            thermo::gas_advect(m, bcs, gas.as_mut().unwrap(), heat.as_ref(), &gflux, h);
        }
        let (din, dout) = g.gas_advect_stage(&gflux, h).unwrap();
        g.to_host(&mut host.solver).unwrap();
        let (gc, gh) = (gas_of(&cpu.solver), gas_of(&host.solver));
        let moved = diff(&gc.mass, &start) / largest(&[&gc.mass]);
        let clamped = gc.mass.iter().filter(|&&m| m == 0.0).count();
        let e = vec![
            ("mass", rel(&gh.mass, &gc.mass)),
            ("mass in", (din - gc.mass_in).abs() / gc.mass_in.abs().max(1e-300)),
            ("mass out", (dout - gc.mass_out).abs() / gc.mass_out.abs().max(1e-300)),
        ];
        show(&format!("{name}, {prec:?}: the transport of the gas mass on {n} cells, {nf} faces, the device against the host"), &e);
        println!(
            "{name}: the sub-step moved the mass by {:.2} of its largest, {clamped} cells at the clamp, {:.4e} kg came in and {:.4e} kg went out (host {:.4e} and {:.4e})",
            moved, din, dout, gc.mass_in, gc.mass_out
        );
        assert!(
            moved > 0.1 && clamped > 10 && gc.mass_in > 0.0 && gc.mass_out > 0.0,
            "the table says something: moved {moved}, clamped {clamped}, in {} out {}",
            gc.mass_in,
            gc.mass_out
        );
        println!("TABLE | the gas mass transport | {prec:?} | {n} cells, {nf} faces | mass {:.1e} | in {:.1e} | out {:.1e}", e[0].1, e[1].1, e[2].1);
        assert!(e.iter().all(|(_, v)| *v < s1_bound(prec)), "{name}, {prec:?}: {e:?}");
    }
}

// ---- S2. the stage ------------------------------------------------------------------------------------------------------------------------

/// The expanding columns of the stage tests: 6 x 30 cells of 0.1 x 0.2 m, 6 m deep (the multigrid has levels to build: more cells than a matrix the
/// device solves directly), the gauge pressure at the floor 5.9e4 Pa so that the gas expands by 1.6 from the floor to the top.
fn deep_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 30, 0.6, 6.0)
}

/// The sparger in the floor: air at `alpha` and 0.2 m/s into still water, with the water's temperature `tc` and the air's `td` when the case has heat.
fn sparger(alpha: f64, thermal: Option<(f64, f64)>) -> Value {
    let mut phase = json!({"phase": "Air", "fraction": alpha, "velocity": [0.0, 0.2, 0.0]});
    let mut b = json!({"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0]});
    if let Some((tc, td)) = thermal {
        phase["temperature"] = json!(td);
        b["thermal"] = json!({"type": "temperature", "value": tc});
    }
    b["eulerian"] = json!({"type": "inflow", "phases": [phase]});
    b
}

fn side_symmetry() -> Value {
    json!({"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"})
}

fn side_walls() -> Value {
    json!({"name": "Sides", "surfaces": ["left", "right"], "type": "wall"})
}

fn top_outlet() -> Value {
    json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
}

fn degassing_top() -> Value {
    json!({"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}})
}

fn floor_wall() -> Value {
    json!({"name": "Floor", "surfaces": ["bottom"], "type": "wall"})
}

fn lid_wall() -> Value {
    json!({"name": "Lid", "surfaces": ["top"], "type": "wall"})
}

/// The population balance with the constant break-up and coalescence kernels (`classes` classes from 1.5 to 9 mm).
fn constant_population(classes: usize, frequency: f64, rate: f64) -> Value {
    json!({"classes": classes, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "constant", "frequency": frequency},
           "coalescence": {"type": "constant", "rate": rate}, "dissipation_floor": 0.0})
}

/// The population balance with the turbulent kernels of Luo and Svendsen (break-up) and Prince and Blanch (coalescence).
fn turbulent_population(classes: usize) -> Value {
    json!({"classes": classes, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "luo_svendsen"}, "coalescence": {"type": "prince_blanch"}, "dissipation_floor": 0.0})
}

/// The air-sparged column with a pressure outlet at the top: air from the sparger, symmetry sides, 2 percent of air to start with.
fn outlet_column(extra: Value, turbulence: &str) -> Setup {
    setup_with(gas_model(air(0.02, 4e-3, None), extra), json!([sparger(0.02, None), side_symmetry(), top_outlet()]), turbulence, [0.0, -9.80665, 0.0], None)
}

/// The same column with the energy equation: the water at 330 K to start with and from the sparger, the air at 300 K to start with and at 400 K from the sparger
/// (the bubbles take the water's temperature within a few milliseconds, so the gas that comes in at 400 K is the 330 K gas of the cell it enters: the density
/// of what the inlet carries is scaled by the cell's temperature over the inlet's).
fn heated_outlet_column(extra: Value, turbulence: &str) -> Setup {
    setup_with(
        gas_model(air(0.02, 4e-3, Some(300.0)), extra),
        json!([sparger(0.02, Some((330.0, 400.0))), side_symmetry(), top_outlet()]),
        turbulence,
        [0.0, -9.80665, 0.0],
        Some(330.0),
    )
}

/// A closed column: walls on every side, the air in the lower third of the water to start with (10 percent).
fn closed_column(extra: Value) -> Setup {
    let phase = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 4e-3, "initial": 0.0,
                       "start": [{"region": {"type": "box", "min": [-1.0, 0.0, -1.0], "max": [1.0, 2.0, 1.0]}, "fraction": 0.1}]});
    setup_with(gas_model(phase, extra), json!([floor_wall(), side_walls(), lid_wall()]), "laminar", [0.0, -9.80665, 0.0], None)
}

/// A column closed but for a degassing surface, fed by the sparger.
fn degassing_column(extra: Value) -> Setup {
    setup_with(gas_model(air(0.02, 4e-3, None), extra), json!([sparger(0.02, None), side_walls(), degassing_top()]), "laminar", [0.0, -9.80665, 0.0], None)
}

/// `run` advanced by `steps` of the CPU's own time steps (at most `cap` s); returns the next step's size.
fn advance_cpu(run: &mut EulerianRun, steps: usize, cap: f64) -> f64 {
    for _ in 0..steps {
        let dt = run.solver.max_dt().min(cap);
        with_transport_controls(tight(), || run.solver.step(dt)).unwrap();
    }
    run.solver.max_dt().min(cap)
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

/// The device's diameters and densities of the cells (`dia` of the device) against the host's `pair_at`: the diameter the forces use, its Eotvos number, the
/// Eotvos number of the bubble's largest horizontal size (Tomiyama's lift: else 0 on the device) and the dispersed density of the cell.
fn pair_errors(g: &GpuTwoFluid, host: &TwoFluid) -> Errors {
    let n = host.m.n_cells();
    let dia = g.internal("gasdia").unwrap();
    let tomiyama = matches!(host.settings.pair.lift, fluidcraft_case::eulerian::LiftModel::Tomiyama);
    let pairs: Vec<_> = (0..n).map(|c| host.pair_at(c)).collect();
    let want = |f: &dyn Fn(&fluidcraft_case::eulerian::Pair) -> f64| pairs.iter().map(f).collect::<Vec<f64>>();
    let mut e = vec![
        ("diameter", rel_each(&dia[n..2 * n], &want(&|p| p.diameter))),
        ("eotvos", rel_each(&dia[2 * n..3 * n], &want(&|p| p.eotvos()))),
        ("rho_d", rel_each(&dia[4 * n..5 * n], &want(&|p| p.rho_d))),
    ];
    if tomiyama {
        e.push(("eotvos_h", rel_each(&dia[3 * n..4 * n], &want(&|p| p.eotvos_horizontal()))));
    }
    e
}

/// The host's stage from a state between steps (`TwoFluid::step` without the projection and the turbulence update): the transport, the gas's update, the
/// classes' renormalisation, the population balance's sources, the heat and one pressure correction with the velocities as the old ones. Without
/// `gas_terms` the dilatation and the compressibility the update made are set to zero before the correction (what the pressure equation would be without
/// the gas's terms: the sensitivity of the tests to them).
fn host_stage(s: &mut TwoFluid, dt: f64, gas_terms: bool) -> StepStats {
    let alpha_old = s.alpha.clone();
    let old_c: [Vec<f64>; 3] = [0, 1, 2].map(|i| s.uc[i].cells.clone());
    let old_d: [Vec<f64>; 3] = [0, 1, 2].map(|i| s.ud[i].cells.clone());
    s.transport(dt);
    s.gas_update(&alpha_old, dt);
    if let Some(pop) = s.pop.as_mut() {
        pop.renormalise(&s.alpha);
    }
    if s.pop.is_some() {
        s.population_step(dt);
    }
    if s.heat.is_some() {
        s.heat_step(dt, &alpha_old);
    }
    if let Some(t) = s.turbulence.as_mut() {
        t.store_old();
    }
    if !gas_terms {
        let g = s.gas.as_mut().unwrap();
        g.dilatation.iter_mut().for_each(|x| *x = 0.0);
        g.compress.iter_mut().for_each(|x| *x = 0.0);
    }
    let mut st = StepStats::default();
    s.correct(dt, &old_c, &old_d, &mut st).unwrap();
    st
}

/// A state of the CPU's run loaded onto the device, and the next step's size.
struct Stage {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    dt: f64,
    cpu_stats: StepStats,
}

impl Stage {
    /// The CPU's run of `setup` on `mesh` after `steps` steps of at most `cap` s, loaded onto the device in `prec`.
    fn new(ctx: &Arc<GpuContext>, prec: Precision, setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64) -> Stage {
        let (mut cpu, _) = eulerian_run(setup, "Column", mesh()).unwrap();
        let (host, _) = eulerian_run(setup, "Column", mesh()).unwrap();
        let dt = advance_cpu(&mut cpu, steps, cap);
        let mut gpu = gpu_with(ctx, &cpu.solver, prec).unwrap_or_else(|e| panic!("{e}"));
        if let Some(t) = gpu.turb.as_mut() {
            t.controls = tight_for(prec);
        }
        Stage { cpu, host, gpu, dt, cpu_stats: StepStats::default() }
    }

    /// One more step's transport, gas update, class renormalisation, population sources, heat and one pressure correction on both sides, in the host's order
    /// (`TwoFluid::step`) and the device's stage hooks (the heat's stage runs the gas's update and the population's sources ahead of its own); returns the
    /// device's state against the host's: the flow, the gas, the classes, the temperatures and the diameters.
    fn run(&mut self) -> Errors {
        let dt = self.dt;
        self.cpu_stats = host_stage(&mut self.cpu.solver, dt, true);
        let g = &mut self.gpu;
        g.transport(dt).unwrap();
        if self.cpu.solver.heat.is_some() {
            g.heat(dt).unwrap();
        } else {
            g.gas_update(dt).unwrap();
            if self.cpu.solver.pop.is_some() {
                g.population_sources(dt).unwrap();
            }
        }
        g.correct(dt).unwrap();
        g.to_host(&mut self.host.solver).unwrap();
        let (a, b) = (&self.host.solver, &self.cpu.solver);
        let mut e = state_errors(a, b);
        e.extend(gas_errors(a, b));
        if b.pop.is_some() {
            e.extend(pop_errors(a, b));
        }
        if b.heat.is_some() {
            e.extend(heat_errors(a, b));
        }
        e.extend(pair_errors(g, a));
        e
    }
}

/// The bound of a field in the stage: the volume fraction, the density and the mass to 1e-12 of the host's, the dilatation and the compressibility to
/// 1e-10, the pressure, the velocities and the fluxes to 1e-9 (both sides' pressure solves stop at a residual of 1e-12: with the stop at 1e-17 on both sides
/// the seven 64-bit stages here agree to 4.5e-13 in the velocities, 1.8e-12 in the phases' flux and 2.3e-14 in the pressure at the worst, with 1e-12 to 3.2e-11,
/// 7.5e-11 and 2.5e-13), the
/// classes and diameters to 1e-9, the temperatures to 1e-9 K, the heat to 1e-8 and the gas's pressure and the diameters of the cells to 1e-12; in 32-bit
/// numbers the bounds are a few times the measured numbers.
fn stage_bound(prec: Precision, name: &str) -> f64 {
    match (prec, name) {
        (Precision::F64, "alpha" | "rho" | "mass" | "p_used" | "diameter" | "eotvos" | "eotvos_h" | "rho_d") => 1e-12,
        (Precision::F64, "dilatation" | "compress") => 1e-10,
        (Precision::F64, "tc" | "td") => 1e-9,
        (Precision::F64, "q") => 1e-8,
        (Precision::F64, "sum") => 1e-13,
        (Precision::F64, _) => 1e-9,
        // 32-bit numbers (measured over the five columns of the 32-bit stage test: the volume fraction 2.6e-7, the density 1.8e-7, the mass 1.0e-7, the
        // compressibility 3.3e-7, the diameters and Eotvos numbers 4.2e-7, the dilatation 2.1e-4, the pressure 1.7e-5, the classes 3.0e-7, the classes' sum 6.5e-9,
        // the eddy viscosity, k and omega 5.5e-8, the velocities 1.8e-4 and the fluxes 4.7e-4)
        (Precision::F32, "alpha" | "rho" | "mass" | "p_used" | "compress" | "diameter" | "eotvos" | "eotvos_h" | "rho_d") => 2e-6,
        (Precision::F32, "dilatation") => 1e-3,
        (Precision::F32, "classes" | "d32" | "nut" | "k" | "omega" | "nu_bit") => 1e-5,
        (Precision::F32, "sum") => 1e-7,
        (Precision::F32, "p") => 1e-4,
        (Precision::F32, _) => 2e-3,
    }
}

/// How much the gas's terms in the pressure equation (the dilatation and the compressibility) change the host's stage: the same stage from the same state with
/// them set to zero before the correction, its pressure and its dispersed velocity against the stage's own (over the largest entry of the stage's).
fn terms_matter(setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64, with: &TwoFluid) -> (f64, f64) {
    let (mut run, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    let dt = advance_cpu(&mut run, steps, cap);
    host_stage(&mut run.solver, dt, false);
    (rel(&run.solver.p.cells, &with.p.cells), rel(&cat(&run.solver.ud), &cat(&with.ud)))
}

/// A stage case: `steps` CPU steps of at most `cap` s, then the stage on both sides; every error within its bound, and the stage's expansion is there to
/// be agreed on (the dilatation is above `at_least` 1/s somewhere and the density has changed since the step before, so a device that did nothing could
/// not pass).
#[allow(clippy::too_many_arguments)] // the case: the device and its precision, the label, the set-up, the mesh, the CPU steps before the stage and the dilatation to expect
fn stage_case(
    ctx: &Arc<GpuContext>,
    prec: Precision,
    label: &str,
    setup: &Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    steps: usize,
    cap: f64,
    at_least: f64,
) -> (Stage, Errors) {
    let mut st = Stage::new(ctx, prec, setup, mesh, steps, cap);
    let rho_before = gas_of(&st.cpu.solver).rho.clone();
    let e = st.run();
    show(&format!("{label}, {prec:?}: the stage (dt {:.4} s) on {} cells, the device against the host", st.dt, st.cpu.solver.m.n_cells()), &e);
    let gc = gas_of(&st.cpu.solver);
    let dil = largest(&[&gc.dilatation]);
    let moved = rel(&gc.rho, &rho_before);
    println!(
        "{label}: dilatation up to {dil:.3e} 1/s, density moved by {moved:.2e} of itself, compressibility up to {:.3e} 1/Pa, pressure iterations {} (host {})",
        largest(&[&gc.compress]),
        st.gpu.last.pressure_iterations,
        st.cpu_stats.pressure_iterations
    );
    let worst = |names: &[&str]| e.iter().filter(|(n, _)| names.contains(n)).fold(0.0f64, |m, (_, v)| m.max(*v));
    println!(
        "TABLE | the gas stage | {label} | {prec:?} | alpha {:.1e} | rho {:.1e} | mass {:.1e} | dilatation {:.1e} | compress {:.1e} | p {:.1e} | velocities {:.1e} | fluxes {:.1e} | diameters {:.1e} | the stage's dilatation up to {dil:.1e} 1/s",
        get(&e, "alpha"),
        get(&e, "rho"),
        get(&e, "mass"),
        get(&e, "dilatation"),
        get(&e, "compress"),
        get(&e, "p"),
        worst(&["uc", "ud"]),
        worst(&["phi_c", "phi_d", "flux", "gd"]),
        worst(&["diameter", "eotvos", "eotvos_h", "rho_d"])
    );
    for (k, v) in &e {
        assert!(*v < stage_bound(prec, k), "{label}, {prec:?}: {k}: {v:e} (bound {:e})", stage_bound(prec, k));
    }
    let (dp, du) = terms_matter(setup, mesh, steps, cap, &st.cpu.solver);
    println!(
        "{label}: without the gas's terms in the pressure equation the host's pressure would differ by {dp:.2e} and the dispersed velocity by {du:.2e} (of the largest entry)"
    );
    assert!(dp > 1e-6, "{label}: the gas's terms change the pressure by {dp:e} only: the stage does not see them");
    assert!(dil > at_least, "{label}: the dilatation is {dil:e} 1/s: the stage has no expansion to agree on");
    assert!(moved > 1e-6, "{label}: the density moved by {moved:e}");
    (st, e)
}

/// The air-sparged column with a pressure outlet at the top, 12 steps in, then the stage: the transport with the gas mass, the update, one correction with the
/// dilatation and the compressibility in the pressure equation, the buoyancy of every cell and the diameters that follow the density.
#[test]
fn the_gas_stage_of_the_column_with_a_pressure_outlet_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    stage_case(&ctx, Precision::F64, "column with a pressure outlet", &outlet_column(json!({}), "laminar"), deep_mesh, 12, 0.05, 1e-5);
}

/// The closed column with the air in its lower third (10 percent) and no boundary that holds the pressure: its level is held in the cell highest against
/// gravity (the host's `top_cell`, level 0), where the pin of the first cell would be.
#[test]
fn the_gas_stage_of_the_closed_column_with_the_pressure_held_in_the_top_cell_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (st, _) = stage_case(&ctx, Precision::F64, "closed column, pressure held in the top cell", &closed_column(json!({})), deep_mesh, 16, 0.1, 1e-5);
    // the level is held where the host holds it: the top cell's pressure stays at the level of the pin, 0 (the matrix's diagonal there doubles)
    let top = st.cpu.solver.m.mesh.cell_centres().iter().enumerate().max_by(|a, b| a.1[1].total_cmp(&b.1[1])).unwrap().0;
    let (pc, ph) = (st.cpu.solver.p.cells[top], st.host.solver.p.cells[top]);
    println!("the pressure of the top cell {top}: host {pc:.6e} Pa, device {ph:.6e} Pa");
}

/// The column closed but for a degassing surface at the top, fed by a sparger (no pressure outlet): the gas leaves through the surface, the liquid level
/// swells with the gas's expansion, which the level flux of the degassing face carries with the dilatation summed over the cells.
#[test]
fn the_gas_stage_of_the_column_with_a_degassing_surface_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let (st, _) = stage_case(&ctx, Precision::F64, "degassing surface", &degassing_column(json!({})), deep_mesh, 12, 0.05, 1e-5);
    // the level flux of the degassing faces (m3/s, by boundary face) with the gas's expansion in it: the device's against the host's
    let (dev, cpu) = (&st.host.solver.level, &st.cpu.solver.level);
    let expansion: f64 = gas_of(&st.cpu.solver).dilatation.iter().zip(st.cpu.solver.m.mesh.cell_volumes()).map(|(d, v)| d * v).sum();
    let faces: Vec<(usize, f64)> = cpu.iter().copied().enumerate().filter(|(_, x)| *x != 0.0).collect();
    let e = rel(dev, cpu);
    println!(
        "the level flux of the degassing faces: {} faces carry it, up to {:.3e} m3/s each (host), the stage's expansion {expansion:.3e} m3/s; the device against the host {e:.1e}",
        faces.len(),
        largest(&[cpu])
    );
    println!("TABLE | the level flux of the degassing surface | F64 | {} faces | the expansion {expansion:.2e} m3/s | the device against the host {e:.1e}", faces.len());
    assert!(!faces.is_empty() && expansion.abs() > 1e-9, "the degassing faces carry a level flux and the gas expands");
    assert!(e < 1e-9, "the level flux: {e:e}");
}

/// The heated outlet column (water at 330 K, bubbles at 300 K to start with and 400 K from the sparger): the gas's density follows its own temperature, the
/// heat stage takes the density of the cells after the gas's update, and the exchange follows the diameters.
#[test]
fn the_gas_stage_with_heat_between_the_phases_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    stage_case(&ctx, Precision::F64, "heated column", &heated_outlet_column(json!({}), "laminar"), deep_mesh, 12, 0.05, 1e-5);
}

/// The outlet column with a population balance of eight classes with the constant break-up and coalescence kernels: the classes keep the cell's volume
/// fraction after the gas's update, and the sources take the volume scale of the bubbles (their volume against the reference volume).
#[test]
fn the_gas_stage_with_a_population_balance_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup = outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar");
    stage_case(&ctx, Precision::F64, "population balance, constant kernels", &setup, deep_mesh, 12, 0.05, 1e-5);
}

/// The k-omega SST column with the turbulent kernels (Luo and Svendsen, Prince and Blanch) and heat on top: the dissipation rate from the model's own k and
/// eddy viscosity, the sources with the volume scale of the gas, the heat with both.
#[test]
fn the_gas_stage_with_sst_a_turbulent_population_and_heat_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let setup = heated_outlet_column(json!({"population": turbulent_population(10)}), "k_omega_sst");
    stage_case(&ctx, Precision::F64, "SST, turbulent kernels and heat", &setup, deep_mesh, 12, 0.05, 1e-5);
}

/// The k-omega SST column alone (no population balance, no heat).
#[test]
fn the_gas_stage_with_the_sst_model_agrees_with_the_host_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    stage_case(&ctx, Precision::F64, "SST column", &outlet_column(json!({}), "k_omega_sst"), deep_mesh, 12, 0.05, 1e-5);
}

/// The stages of the columns above in 32-bit numbers: the device (32-bit numbers, the state loaded from the CPU's 64-bit one) against the host's stage on the
/// same state, for the column with a pressure outlet, the closed column with its level held in the top cell, the degassing surface, the population balance
/// with the constant kernels and the SST column (heat between the phases is not on the device in 32-bit numbers).
#[test]
fn the_gas_stages_in_32_bit_numbers_agree_with_the_host_to_what_the_32_bit_decision_asks() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    stage_case(&ctx, Precision::F32, "column with a pressure outlet", &outlet_column(json!({}), "laminar"), deep_mesh, 12, 0.05, 1e-5);
    stage_case(&ctx, Precision::F32, "closed column, pressure held in the top cell", &closed_column(json!({})), deep_mesh, 16, 0.1, 1e-5);
    stage_case(&ctx, Precision::F32, "degassing surface", &degassing_column(json!({})), deep_mesh, 12, 0.05, 1e-5);
    stage_case(
        &ctx,
        Precision::F32,
        "population balance, constant kernels",
        &outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar"),
        deep_mesh,
        12,
        0.05,
        1e-5,
    );
    stage_case(&ctx, Precision::F32, "SST column", &outlet_column(json!({}), "k_omega_sst"), deep_mesh, 12, 0.05, 1e-5);
}

// ---- S3. runs on both sides ---------------------------------------------------------------------------------------------------------------

/// The deep column of the CPU's test (`expanding_gas_in_a_deep_column_has_a_volume_flux_that_grows_with_the_pressure_ratio`): 2 x 40 cells, 20 m, air
/// bubbles of 4 mm, a sparger in the floor (2 percent at 0.2 m/s), symmetry sides, a pressure outlet at the top.
fn deep_column_setup() -> Setup {
    setup_with(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004}], "gas_expansion": true}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
               side_symmetry(), top_outlet()]),
        "laminar",
        [0.0, -9.80665, 0.0],
        None,
    )
}

fn deep_column_mesh() -> fluidcraft_mesh::PolyMesh {
    column(2, 40, 1.0, 20.0)
}

/// The simulated time of the deep column, s, and the largest step, s (the CPU's test's).
const DEEP_TIME: f64 = 150.0;
const DEEP_DT: f64 = 1.0;

/// What the CPU's test asks of the deep column, of the state `run` holds (the CPU's, or the device's brought to the host): the gas's volume flux
/// `j = alpha u_d` at 10 m and 18 m against the one at 2 m grows with the pressure ratio (within 5 percent), the gas mass is kept (the imbalance within
/// `imbalance` of the mass: 1e-9 in the CPU's test), and the bubbles' diameter follows the density, `d ~ rho^(-1/3)` (the ratio at 18 m to 2 m within
/// `diameter`: 1e-3 in the CPU's test). Returns the two flux ratios' deviations from the pressure ratios, the imbalance over the mass and the diameter ratio's
/// deviation; asserts the bounds (the flux ratios' 5 percent are the CPU's test's whatever the precision).
fn deep_column_criteria(label: &str, run: &EulerianRun, imbalance: f64, diameter: f64) -> [f64; 4] {
    let p = run.cell_values(0, "Pressure").unwrap();
    let cc = run.solver.m.mesh.cell_centres().to_vec();
    let j = |c: usize| run.solver.alpha[c] * run.solver.ud_at(c)[1];
    let cell = |y: f64| (0..cc.len()).min_by(|&a, &b| (cc[a][1] - y).abs().total_cmp(&(cc[b][1] - y).abs())).unwrap();
    let (c0, c1, c2) = (cell(2.0), cell(10.0), cell(18.0));
    let p_abs = |c: usize| 101_325.0 + p[c];
    let mut dev = [0.0; 4];
    for (k, c) in [c1, c2].into_iter().enumerate() {
        let want = p_abs(c0) / p_abs(c);
        let got = j(c) / j(c0);
        println!("{label}: height {}: j ratio {got:.4}, pressure ratio {want:.4}", cc[c][1]);
        dev[k] = (got / want - 1.0).abs();
        assert!(dev[k] < 0.05, "{label}: {got} against {want}");
    }
    let imb = run.solver.gas_mass_imbalance().unwrap();
    let mass = run.solver.gas_mass().unwrap();
    println!("{label}: gas mass {mass:e} kg, imbalance {imb:e}");
    assert!(imb.abs() < imbalance * mass.abs().max(1e-12), "{label}: {imb} {mass}");
    dev[2] = imb.abs() / mass.abs().max(1e-12);
    let d = run.cell_values(0, "Sauter mean diameter").unwrap();
    let want = (p_abs(c2) / p_abs(c0)).powf(-1.0 / 3.0);
    dev[3] = (d[c2] / d[c0] / want - 1.0).abs();
    println!("{label}: diameter ratio {:.5}, want {want:.5}", d[c2] / d[c0]);
    assert!(dev[3] < diameter, "{label}: {} {want}", d[c2] / d[c0]);
    dev
}

/// The deep column on the device alone (the device's own time step, `max_dt` capped at 1 s, 150 s) in `prec`: the CPU's test's four checks of the physics, the
/// gas mass's imbalance within `imbalance` of the mass and the diameters' ratio within `diameter` (the CPU's test's 1e-9 and 1e-3 in 64-bit numbers).
fn deep_column_alone(ctx: &Arc<GpuContext>, prec: Precision, imbalance: f64, diameter: f64) -> [f64; 4] {
    let setup = deep_column_setup();
    let (cpu, _) = eulerian_run(&setup, "Column", deep_column_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&setup, "Column", deep_column_mesh()).unwrap();
    let mut g = gpu_with(ctx, &cpu.solver, prec).unwrap_or_else(|e| panic!("{e}"));
    let (mut t, mut steps) = (0.0, 0);
    let started = std::time::Instant::now();
    while t < DEEP_TIME {
        let dt = g.max_dt().unwrap().min(DEEP_DT);
        g.step(dt).unwrap();
        t += dt;
        steps += 1;
    }
    g.to_host(&mut host.solver).unwrap();
    println!("the deep column on the device in {prec:?}: {steps} steps in {:.1} s of wall time", started.elapsed().as_secs_f64());
    let dev = deep_column_criteria(&format!("device {prec:?}"), &host, imbalance, diameter);
    let (m, imb) = (g.gas_mass().unwrap().unwrap(), g.gas_mass_imbalance().unwrap().unwrap());
    println!("the device's own ledger: gas mass {m:e} kg, imbalance {imb:e} ({:.1e} of the mass)", imb.abs() / m);
    assert!(imb.abs() < imbalance * m, "{imb} {m}");
    println!(
        "TABLE | the deep column on the device | {prec:?} | {steps} steps | flux ratio at 10 m {:.1e} and 18 m {:.1e} from the pressure ratio | gas mass imbalance {:.1e} of the mass | diameter ratio {:.1e} from d ~ rho^(-1/3)",
        dev[0], dev[1], dev[2], dev[3]
    );
    dev
}

/// The deep column on the device alone in 64-bit numbers: the CPU's test's four checks of the physics at its own bounds.
#[test]
fn the_deep_expanding_column_on_the_device_has_the_flux_the_pressure_ratio_and_the_mass_the_cpu_has_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    deep_column_alone(&ctx, Precision::F64, 1e-9, 1e-3);
}

/// The gas's ledger of `a` (the device's, on the host) against `b` (the CPU's), each over the gas mass in the domain of `b`: the mass at the start, what came
/// in, what went out and the mass in the domain now.
fn ledger_errors(a: &TwoFluid, b: &TwoFluid) -> Errors {
    let (ga, gb) = (gas_of(a), gas_of(b));
    let mass = b.gas_mass().unwrap();
    vec![
        ("mass0", (ga.mass0 - gb.mass0).abs() / mass),
        ("mass_in", (ga.mass_in - gb.mass_in).abs() / mass),
        ("mass_out", (ga.mass_out - gb.mass_out).abs() / mass),
        ("gas mass", (a.gas_mass().unwrap() - mass).abs() / mass),
    ]
}

/// The bound of the deep column's agreement with the CPU's at step `k` of its run in 64-bit numbers. Up to step 30 (25 s: the plume is a third of the way up)
/// the E-series' 1e-9 holds with room (measured at step 30: the volume fraction 3e-13, the velocities 2e-11 and 3e-13, the pressure 5e-14, the continuous
/// phase's flux 2e-11), and at step 60 1e-8 does (3e-10 at the worst). After that the run's own sensitivity decides: the two sides' pressure solves stop at a
/// residual of 1e-12 and differ in their round-off, and the plume reaching the top amplifies every such difference (the volume fraction's grows from 5.5e-16
/// after the first step to 9.9e-9 at the end): the CPU's own run with its solves stopped at 1e-12 and at 1e-17 (the same time steps) differs from itself by
/// as much as the device from the CPU, measured over the 158 steps of this case (the volume fraction 9.5e-9, the continuous phase's velocity 3.1e-6, the
/// dispersed phase's 2.4e-7, the pressure 5.1e-10, the continuous phase's flux 1.5e-4; against the device's 9.9e-9, 3.2e-6, 2.5e-7, 5.4e-10 and 1.6e-4); with
/// the stop at 1e-17 on both sides the device differs from the CPU by 3.4e-10, 1.1e-7, 8.6e-9, 1.9e-11 and 5.5e-6 (30 times closer; these probes changed the
/// stopping rule on both sides for the purpose and are not in the tests). The late bounds are about 30 times
/// the first set: a difference of the schemes would be of the size of the fields' own changes, orders above them, and the physics of the CPU's test is
/// asserted on both final states at its own bounds. The gas's ledger and the diameters do not amplify and keep their tight bounds throughout.
/// (The water's velocity, 1.4e-4 at the end since the cells' velocities are made of the net force on their faces: the difference in m/s is what it was, but the
/// largest velocity it is measured against is 0.5 mm/s and no longer 20 mm/s, which was a false up and down from one cell to the next at the column's ends.)
fn deep_column_bound(name: &str, k: usize) -> f64 {
    match name {
        "mass0" | "mass_in" | "mass_out" | "gas mass" => 1e-11,
        "diameter" | "eotvos" | "eotvos_h" | "rho_d" => 1e-12,
        "nu_bit" => 1e-9,
        _ if k <= 30 => 1e-9,
        _ if k <= 60 => 1e-8,
        "alpha" | "mass" | "compress" => 3e-7,
        "rho" => 1e-9,
        "p" | "p_used" => 2e-8,
        "uc" => 4e-3,
        "ud" => 1e-5,
        "phi_c" => 1e-2,
        "phi_d" | "flux" => 1e-5,
        "gd" => 1e-6,
        "dilatation" => 1e-5,
        _ => 1e-5,
    }
}

/// The bound of the deep column's agreement with the CPU's in 32-bit numbers (the E-series' rule for a plume that meanders: the statistics hold to a part in a
/// thousand and the pointwise fields to a few percent), a few times to ten times the measured numbers over the 158 steps (at the worst of the checks at steps 1,
/// 2, 10, 30, 60, 100 and 158: the volume fraction 8.8e-6, the continuous phase's velocity 8.4e-3 (of a largest one of 0.5 mm/s, see [`deep_column_bound`]), the dispersed phase's 4.0e-5, the pressure 1.4e-4, the mixture's
/// and the dispersed phase's flux 4.2e-5 and 3.8e-5, the continuous phase's flux 2.1e-2 (the water's flux nearly cancels along the column, so its relative
/// difference is the largest), the gas's density 5.6e-7, mass 1.5e-5, dilatation 4.0e-4, compressibility 6.3e-6, the ledger 6.7e-6 of the gas mass and the
/// diameters 1.4e-7; the sub-steps equal in all 158 steps and `max_dt` within 9.3e-6).
fn deep_column_bound_32(name: &str, _k: usize) -> f64 {
    match name {
        "mass0" | "mass_in" | "mass_out" | "gas mass" => 5e-5,
        "diameter" | "eotvos" | "eotvos_h" | "rho_d" | "rho" => 1e-5,
        "alpha" | "compress" => 1e-4,
        "mass" => 2e-4,
        "p_used" | "p" => 1e-3,
        "uc" => 5e-2,
        "ud" | "phi_d" | "flux" => 1e-3,
        "phi_c" => 1e-1,
        "gd" => 1e-4,
        "dilatation" => 1e-2,
        _ => 1e-3,
    }
}

/// The deep column on both sides on the CPU's own time steps (`max_dt` capped at 1 s, 150 s) in `prec`: the device's state against the CPU's at the steps of 1, 2,
/// 10, 30, 60, 100 and the last (the flow, the gas's density, mass, dilatation and compressibility, the ledger, the diameters of the cells) within `bound`, the
/// device's `max_dt` against the CPU's before every step (within `dt_bound`) and the sub-steps of every step, and the physics of the CPU's test on both final
/// states (the gas mass within `imbalance` of the mass, the diameters within `diameter`). The device loads the CPU's fresh solver, so its first step does the
/// projection and then the start of the gas (`init_gas`) at the head of its first transport, where the host does it.
fn deep_column_lock_step(
    ctx: &Arc<GpuContext>,
    prec: Precision,
    options: GpuTwoFluidOptions,
    bound: fn(&str, usize) -> f64,
    dt_bound: f64,
    imbalance: f64,
    diameter: f64,
) -> (Vec<(&'static str, f64)>, [f64; 4], [f64; 4]) {
    let setup = deep_column_setup();
    let (mut cpu, _) = eulerian_run(&setup, "Column", deep_column_mesh()).unwrap();
    let (mut host, _) = eulerian_run(&setup, "Column", deep_column_mesh()).unwrap();
    assert!(!gas_of(&cpu.solver).started, "a fresh solver has not started its gas");
    let mut g = gpu_with_options(ctx, &cpu.solver, prec, options).unwrap_or_else(|e| panic!("{e}"));
    let (mut t, mut k) = (0.0, 0usize);
    let mut dt_gap = 0.0f64;
    let mut worst: Vec<(&'static str, f64)> = Vec::new();
    let note = |label: &str, e: &Errors, worst: &mut Vec<(&'static str, f64)>| {
        show(label, e);
        for (n, v) in e {
            match worst.iter_mut().find(|(m, _)| m == n) {
                Some(w) => w.1 = w.1.max(*v),
                None => worst.push((n, *v)),
            }
        }
    };
    let mut substeps = (0usize, 0usize, 0usize);
    while t < DEEP_TIME {
        let (dt_cpu, dt_gpu) = (cpu.solver.max_dt().min(DEEP_DT), g.max_dt().unwrap().min(DEEP_DT));
        dt_gap = dt_gap.max((dt_gpu - dt_cpu).abs() / dt_cpu);
        let sc = cpu.solver.step(dt_cpu).unwrap();
        let sg = g.step(dt_cpu).unwrap();
        substeps.0 += sc.substeps;
        substeps.1 += sg.substeps;
        substeps.2 += usize::from(sc.substeps != sg.substeps);
        t += dt_cpu;
        k += 1;
        if [1, 2, 10, 30, 60, 100].contains(&k) || t >= DEEP_TIME {
            g.to_host(&mut host.solver).unwrap();
            let (a, b) = (&host.solver, &cpu.solver);
            let mut e = state_errors(a, b);
            e.extend(gas_errors(a, b));
            e.extend(ledger_errors(a, b));
            e.extend(pair_errors(&g, a));
            note(&format!("deep column {prec:?}, step {k} (t {t:.1} s, dt {dt_cpu:.3} s, {} and {} sub-steps)", sg.substeps, sc.substeps), &e, &mut worst);
            for (n, v) in &e {
                assert!(*v < bound(n, k), "the deep column {prec:?}, step {k}: {n}: {v:e} (bound {:e})", bound(n, k));
            }
        }
    }
    println!("the device's max_dt against the CPU's over {k} steps: {dt_gap:.1e}; sub-steps {} (device) and {} (CPU), different in {} steps", substeps.1, substeps.0, substeps.2);
    assert!(dt_gap < dt_bound, "max_dt: {dt_gap:e}");
    let (cpu_crit, dev_crit) = (deep_column_criteria("CPU", &cpu, 1e-9, 1e-3), deep_column_criteria(&format!("device {prec:?}"), &host, imbalance, diameter));
    let w = |n: &str| worst.iter().find(|(m, _)| *m == n).map_or(0.0, |x| x.1);
    println!(
        "TABLE | the deep column against the CPU | {prec:?} | {k} steps | alpha {:.1e} | p {:.1e} | velocities {:.1e} | rho {:.1e} | mass {:.1e} | dilatation {:.1e} | gas ledger {:.1e} | max_dt {dt_gap:.1e} | sub-steps differ in {} of {k} steps | flux ratios {:.3},{:.3} (CPU {:.3},{:.3})",
        w("alpha"),
        w("p"),
        w("uc").max(w("ud")),
        w("rho"),
        w("mass"),
        w("dilatation"),
        w("mass_in").max(w("mass_out")).max(w("gas mass")),
        substeps.2,
        dev_crit[0],
        dev_crit[1],
        cpu_crit[0],
        cpu_crit[1]
    );
    (worst, cpu_crit, dev_crit)
}

/// The deep column on both sides in 64-bit numbers (the bounds of `deep_column_bound`).
#[test]
fn the_deep_expanding_column_follows_the_cpu_step_by_step_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    deep_column_lock_step(&ctx, Precision::F64, GpuTwoFluidOptions::default(), deep_column_bound, 1e-8, 1e-9, 1e-3);
}

/// The deep column on both sides with the mixed-precision pressure solve (the 64-bit state, a 32-bit multigrid cycle as the preconditioner of a 64-bit conjugate
/// gradient), to the bounds of the 64-bit run: the case that matters most for a deep column on a card whose 64-bit units are slow.
#[test]
fn the_deep_expanding_column_with_the_mixed_pressure_solve_follows_the_cpu_step_by_step() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let mixed = GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() };
    let (_, _, dev) = deep_column_lock_step(&ctx, Precision::F64, mixed, deep_column_bound, 1e-8, 1e-9, 1e-3);
    println!(
        "TABLE | the deep column with the mixed pressure solve | flux ratio at 10 m {:.1e} and 18 m {:.1e} from the pressure ratio, gas mass imbalance {:.1e} of the mass",
        dev[0], dev[1], dev[2]
    );
}

/// The deep column on the device alone in 32-bit numbers (the measurement of the 32-bit decision).
#[test]
fn the_deep_expanding_column_in_32_bit_numbers_has_the_flux_the_pressure_ratio_and_the_mass_the_cpu_has() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    deep_column_alone(&ctx, Precision::F32, 1e-6, 1e-3);
}

/// The deep column on both sides in 32-bit numbers (the measurement of the 32-bit decision).
#[test]
fn the_deep_expanding_column_in_32_bit_numbers_follows_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    deep_column_lock_step(&ctx, Precision::F32, GpuTwoFluidOptions::default(), deep_column_bound_32, 1e-4, 1e-6, 1e-3);
}

// ---- runs of columns on both sides ----------------------------------------------------------------------------------------------------------

/// How far the volume fraction of the cells is from what the gas's mass and density say, the largest of `|alpha - clamp(mass / rho, 0, 1 - 1e-9)|` over the
/// cells (the host's update makes it so and nothing after it in the step changes it; with a population balance the classes add up to it).
fn gas_volume_gap(s: &TwoFluid) -> f64 {
    let g = gas_of(s);
    (0..s.alpha.len()).fold(0.0f64, |m, c| m.max((s.alpha[c] - (g.mass[c] / g.rho[c]).clamp(0.0, 1.0 - 1e-9)).abs()))
}

/// A case to run on both sides: `steps` steps on the CPU's time steps (`max_dt` capped at `cap`), compared at the steps in `at` and the last.
struct Case {
    name: &'static str,
    setup: Setup,
    mesh: fn() -> fluidcraft_mesh::PolyMesh,
    steps: usize,
    cap: f64,
    at: Vec<usize>,
}

impl Case {
    fn new(name: &'static str, setup: Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh, steps: usize, cap: f64, at: &[usize]) -> Case {
        Case { name, setup, mesh, steps, cap, at: at.to_vec() }
    }
}

/// What a run on both sides leaves: the CPU's run, the device's state on the host, the device solver, the errors at the steps asked for, the statistics of
/// both sides' steps, the largest gap between the volume fraction and the gas's mass over density on the device, and the largest difference of temperature.
struct Drive {
    cpu: EulerianRun,
    host: EulerianRun,
    gpu: GpuTwoFluid,
    checks: Vec<(usize, Errors)>,
    stats: Vec<(StepStats, StepStats)>,
    volume_gap: f64,
    spread: f64,
}

/// The smallest and the largest temperature of either phase.
fn temperature_range(s: &TwoFluid) -> (f64, f64) {
    let h = s.heat.as_ref().expect("heat");
    h.tc.iter().chain(h.td.iter()).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| (lo.min(*t), hi.max(*t)))
}

/// Run `case` on both sides in `prec` with the device's `options`, the turbulence's solves at `tight_for(prec)` on the device and `tight()` on the CPU, the
/// device's state brought to the host after every step. `each` sees the device after every step.
fn drive(ctx: &Arc<GpuContext>, prec: Precision, options: GpuTwoFluidOptions, case: &Case, mut each: impl FnMut(usize, &GpuTwoFluid, &StepStats)) -> Drive {
    let (mut cpu, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    let (mut host, _) = eulerian_run(&case.setup, "Column", (case.mesh)()).unwrap();
    let mut gpu = gpu_with_options(ctx, &host.solver, prec, options).unwrap_or_else(|e| panic!("{e}"));
    if let Some(t) = gpu.turb.as_mut() {
        t.controls = tight_for(prec);
    }
    let (mut checks, mut stats) = (Vec::new(), Vec::new());
    let (mut volume_gap, mut spread) = (0.0f64, 0.0f64);
    for k in 1..=case.steps {
        let dt = cpu.solver.max_dt().min(case.cap);
        let sc = with_transport_controls(tight(), || cpu.solver.step(dt)).unwrap();
        let sg = gpu.step(dt).unwrap();
        gpu.to_host(&mut host.solver).unwrap();
        volume_gap = volume_gap.max(gas_volume_gap(&host.solver));
        if cpu.solver.heat.is_some() {
            let (lo, hi) = temperature_range(&cpu.solver);
            spread = spread.max(hi - lo);
        }
        each(k, &gpu, &sg);
        stats.push((sg, sc));
        if case.at.contains(&k) || k == case.steps {
            let (a, b) = (&host.solver, &cpu.solver);
            let mut e = state_errors(a, b);
            e.extend(gas_errors(a, b));
            e.extend(ledger_errors(a, b));
            e.extend(pair_errors(&gpu, a));
            if b.pop.is_some() {
                e.extend(pop_errors(a, b));
            }
            if b.heat.is_some() {
                e.extend(heat_errors(a, b));
            }
            show(&format!("{} {prec:?}, step {k} (dt {dt:.4} s, {} and {} sub-steps)", case.name, sg.substeps, sc.substeps), &e);
            checks.push((k, e));
        }
    }
    Drive { cpu, host, gpu, checks, stats, volume_gap, spread }
}

/// The bounds of a run's agreement: `fields` for the flow, `alpha` and `turbulence` for the volume fraction and the eddy viscosity, k and omega, `gas` for the
/// gas's density and mass and `rates` for its dilatation and compressibility, `classes` for the classes' fractions and the Sauter mean diameter, `sum` for the
/// classes' sum against the volume fraction, `temperature` for the temperatures (over the largest difference of temperature in the run, but not below
/// `kelvin` K: the two sides' solves stop at a normalised residual of 1e-12, which leaves a temperature near 300 K good to a few 1e-11 K, and the gas
/// and the water share their temperature at the end of a step, so a run's spread of temperatures can be a tenth of a kelvin), `q` for the interphase heat
/// and `ledger` for the gas's ledger (over the gas mass).
struct Bounds {
    fields: f64,
    alpha: f64,
    turbulence: f64,
    gas: f64,
    rates: f64,
    classes: f64,
    sum: f64,
    temperature: f64,
    kelvin: f64,
    q: f64,
    ledger: f64,
    diameter: f64,
    p_used: f64,
}

impl Bounds {
    /// The 64-bit bounds of the work package: 1e-9 for the flow, the classes and the gas, 1e-8 for its dilatation, 1e-9 of the temperature difference (not
    /// below 1e-9 K), 1e-8 for the heat and 1e-11 for the ledger.
    fn f64() -> Bounds {
        Bounds {
            fields: 1e-9,
            alpha: 1e-9,
            turbulence: 1e-9,
            gas: 1e-9,
            rates: 1e-8,
            classes: 1e-9,
            sum: 1e-13,
            temperature: 1e-9,
            kelvin: 1e-9,
            q: 1e-8,
            ledger: 1e-11,
            diameter: 1e-9,
            p_used: 1e-9,
        }
    }

    /// The 32-bit bounds of the work package, a few times to ten times what the runs measured (the closed column, the degassing surface and the two columns with a
    /// population balance, 30 to 40 steps: the volume fraction 3.6e-6, the flow 2.9e-4, the pressure 3.0e-5, the turbulence 1.9e-6, the density 3.2e-7, the mass
    /// 3.7e-6, the pressure the density was taken at 2.5e-5, the dilatation 4.1e-4 and the compressibility 3.4e-6, the classes 1.1e-6, their sum 7e-9, the
    /// diameters 1.4e-7, the ledger 8.4e-8): the flow at the E-series' 1e-3 for a dilute column in 32-bit numbers, there is no heat in them.
    fn f32() -> Bounds {
        Bounds {
            fields: 1e-3,
            alpha: 1e-4,
            turbulence: 1e-4,
            gas: 1e-5,
            rates: 5e-3,
            classes: 1e-5,
            sum: 1e-7,
            temperature: 1.0,
            kelvin: 1.0,
            q: 1.0,
            ledger: 1e-5,
            diameter: 1e-5,
            p_used: 2e-4,
        }
    }

    fn of(&self, name: &str, spread: f64) -> f64 {
        match name {
            "alpha" => self.alpha,
            "nut" | "k" | "omega" => self.turbulence,
            "sum" => self.sum,
            "classes" | "d32" => self.classes,
            "tc" | "td" => (self.temperature * spread).max(self.kelvin),
            "q" => self.q,
            "rho" | "mass" => self.gas,
            "p_used" => self.p_used,
            "dilatation" | "compress" => self.rates,
            "mass0" | "mass_in" | "mass_out" | "gas mass" => self.ledger,
            "diameter" | "eotvos" | "eotvos_h" | "rho_d" => self.diameter,
            _ => self.fields,
        }
    }
}

/// The run against the CPU's: every error at every check within its bound, the count of sub-steps within `slack` of the CPU's in every step, the volume
/// fraction equal to the gas's mass over its density to round-off, and the device's gas ledger. Prints the line of the table; returns the worst errors by name.
fn check_run(label: &str, prec: Precision, d: &Drive, b: &Bounds, slack: usize) -> Vec<(&'static str, f64)> {
    let mut worst: Vec<(&'static str, f64)> = Vec::new();
    for (k, e) in &d.checks {
        for (name, v) in e {
            assert!(*v < b.of(name, d.spread), "{label}, {prec:?}: step {k}: {name}: {v:e} (bound {:e})", b.of(name, d.spread));
            match worst.iter_mut().find(|(m, _)| m == name) {
                Some(w) => w.1 = w.1.max(*v),
                None => worst.push((name, *v)),
            }
        }
    }
    let mut differ = 0;
    for (k, (g, c)) in d.stats.iter().enumerate() {
        assert!(g.substeps.abs_diff(c.substeps) <= slack, "{label}, {prec:?}: sub-steps of step {}: {} against the CPU's {}", k + 1, g.substeps, c.substeps);
        differ += usize::from(g.substeps != c.substeps);
    }
    let w = |n: &str| worst.iter().find(|(m, _)| *m == n).map_or(0.0, |x| x.1);
    let (mass, imb) = (d.gpu.gas_mass().unwrap().unwrap(), d.gpu.gas_mass_imbalance().unwrap().unwrap());
    println!(
        "{label}, {prec:?}: the device's gas mass {mass:.8e} kg (CPU {:.8e}), its imbalance {imb:.2e} kg ({:.1e} of the mass; the CPU's {:.1e}); the volume fraction is the mass over the density to {:.1e}",
        d.cpu.solver.gas_mass().unwrap(),
        imb.abs() / mass,
        (d.cpu.solver.gas_mass_imbalance().unwrap() / mass).abs(),
        d.volume_gap
    );
    println!(
        "TABLE | {label} | {prec:?} | {} steps | alpha {:.1e} | fields {:.1e} | p {:.1e} | rho {:.1e} | mass {:.1e} | dilatation {:.1e} | compress {:.1e} | classes {:.1e} | sum {:.1e} | tc {:.1e} K | td {:.1e} K | q {:.1e} | gas ledger {:.1e} | gas mass imbalance {:.1e} of the mass | volume fraction against mass over density {:.1e} | sub-steps differ in {differ} steps",
        d.checks.last().map_or(0, |c| c.0),
        w("alpha"),
        w("uc").max(w("ud")).max(w("phi_c")).max(w("phi_d")).max(w("flux")),
        w("p"),
        w("rho"),
        w("mass"),
        w("dilatation"),
        w("compress"),
        w("classes").max(w("d32")),
        w("sum"),
        w("tc"),
        w("td"),
        w("q"),
        w("mass_in").max(w("mass_out")).max(w("mass0")).max(w("gas mass")),
        imb.abs() / mass,
        d.volume_gap
    );
    let imbalance = match prec {
        Precision::F64 => 1e-9,
        Precision::F32 => 1e-6,
    };
    assert!(imb.abs() < imbalance * mass, "{label}, {prec:?}: the gas mass imbalance {imb:e} of {mass:e}");
    worst
}

/// The run has something to compare: the gas expanded (the density of the cells moved), the volume fractions stay between 0 and 1.
fn expansion_in_the_run(label: &str, d: &Drive, start_rho: &[f64]) -> f64 {
    let rho = &gas_of(&d.cpu.solver).rho;
    let moved = rel(rho, start_rho);
    let dil = largest(&[&gas_of(&d.cpu.solver).dilatation]);
    println!("{label}: the density moved by {moved:.2e} of itself over the run, the dilatation of the last step up to {dil:.2e} 1/s");
    assert!(moved > 1e-3 && dil > 1e-6, "{label}: the gas did not expand to speak of: {moved:e}, {dil:e}");
    moved
}

/// The gas's density of the cells at the start of a case (a fresh run of it started by the host's `init_gas` after its first projection: what its first
/// step gives the first transport).
fn start_density(setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh) -> Vec<f64> {
    let (mut run, _) = eulerian_run(setup, "Column", mesh()).unwrap();
    with_transport_controls(tight(), || run.solver.step(1e-3)).unwrap();
    gas_of(&run.solver).rho.clone()
}

/// The closed column of the stage tests with the pressure held in its top cell, 40 steps of at most 0.1 s in 64-bit numbers: at steps 1, 5, 20 and 40 the
/// flow, the gas, the pressure's level and the ledger against the CPU's, the hold-up and the gas's mass to round-off, and the sub-steps of every step.
#[test]
fn the_closed_column_with_the_pressure_held_in_the_top_cell_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "closed column, pressure held in the top cell";
    let setup = closed_column(json!({}));
    let case = Case::new(name, setup.clone(), deep_mesh, 40, 0.1, &[1, 5, 20]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    // the pressure's level: the top cell's pressure (the pin's level is 0 and the cell's own diagonal doubles) and the hold-up of the gas, the CPU's and the device's
    let top = d.cpu.solver.m.mesh.cell_centres().iter().enumerate().max_by(|a, b| a.1[1].total_cmp(&b.1[1])).unwrap().0;
    let (pc, pg) = (d.cpu.solver.p.cells[top], d.host.solver.p.cells[top]);
    let (hc, hg) = (d.cpu.solver.holdup(), d.gpu.holdup().unwrap());
    println!("the top cell {top}: pressure {pc:.8e} Pa (CPU), {pg:.8e} Pa (device); the hold-up {hc:.10e} (CPU), {hg:.10e} (device)");
    assert!((pc - pg).abs() < 1e-9 * largest(&[&d.cpu.solver.p.cells]) && (hc - hg).abs() < 1e-10 * hc, "the level and the hold-up");
    // no gas crosses the closed column's boundary but what the sparger-less walls let through (none): the mass is the start's
    let (mass, imb) = (d.gpu.gas_mass().unwrap().unwrap(), d.gpu.gas_mass_imbalance().unwrap().unwrap());
    let g = gas_of(&d.host.solver);
    assert!(g.mass_in == 0.0 && g.mass_out == 0.0, "nothing crosses the walls: {} in, {} out", g.mass_in, g.mass_out);
    assert!(imb.abs() < 1e-12 * mass, "{imb:e} of {mass:e}");
}

/// The column closed but for a degassing surface, fed by a sparger (the level flux of the surface with the gas's expansion), 40 steps of at most 0.05 s.
#[test]
fn the_column_with_a_degassing_surface_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "degassing surface";
    let setup = degassing_column(json!({}));
    let case = Case::new(name, setup.clone(), deep_mesh, 40, 0.05, &[1, 5, 20]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    let (dev, cpu) = (&d.host.solver.level, &d.cpu.solver.level);
    let e = rel(dev, cpu);
    println!("the level flux of the degassing faces at the end: up to {:.3e} m3/s, the device against the CPU {e:.1e}", largest(&[cpu]));
    assert!(e < 1e-8, "the level flux {e:e}");
}

/// The run's temperatures are not the start's and there is heat between the phases: the comparisons have something to compare. Returns how far the CPU's
/// temperatures moved (K, the continuous and the dispersed phase's) and the largest interphase heat.
fn heat_in_the_run(d: &Drive, start: &[Vec<f64>; 3]) -> [f64; 3] {
    let now = heat_fields(&d.cpu.solver);
    let moved = [diff(&now[0], &start[0]), diff(&now[1], &start[1]), largest(&[&now[2]])];
    println!("the CPU's temperatures moved by {:.3} K and {:.2} K over the run, the interphase heat is up to {:.3e} W/m3", moved[0], moved[1], moved[2]);
    // the bubbles have next to no heat capacity: the water's temperature moves by a fraction of a kelvin, the bubbles' by tens
    assert!(moved[0] > 1e-3 && moved[1] > 10.0 && moved[2] > 1.0, "{moved:?}");
    moved
}

/// The start of a case's temperatures, from a fresh run of it.
fn start_of(setup: &Setup, mesh: fn() -> fluidcraft_mesh::PolyMesh) -> [Vec<f64>; 3] {
    heat_fields(&eulerian_run(setup, "Column", mesh()).unwrap().0.solver)
}

/// The outlet column with a population balance of eight classes and the constant kernels, 30 steps of at most 0.05 s: the classes follow the gas's expansion
/// (the sources take the volume scale of the bubbles, the classes add up to the volume fraction the gas's mass gives), against the CPU's.
#[test]
fn the_column_with_expanding_gas_and_a_population_balance_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "expanding gas with a population balance, constant kernels";
    let setup = outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar");
    let case = Case::new(name, setup.clone(), deep_mesh, 30, 0.05, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    // the classes moved: the sources changed the Sauter mean diameter of the cells somewhere
    let d32 = &pop_of(&d.cpu.solver).d32_ref;
    let spread_d = d32.iter().cloned().fold(0.0, f64::max) - d32.iter().cloned().fold(f64::INFINITY, f64::min);
    println!("the Sauter mean diameters of the cells differ by up to {spread_d:.3e} m over the column");
    assert!(spread_d > 1e-6, "the classes' diameters are all alike: the case does not exercise the sources");
}

/// The k-omega SST column with the turbulent kernels (Luo and Svendsen's break-up, Prince and Blanch's coalescence), 30 steps of at most 0.05 s: the dissipation
/// rate from the model's own k and eddy viscosity and the expanding gas's volume scale in the sources.
#[test]
fn the_sst_column_with_expanding_gas_and_the_turbulent_kernels_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "expanding gas, SST and the turbulent kernels";
    let setup = outlet_column(json!({"population": turbulent_population(10)}), "k_omega_sst");
    let case = Case::new(name, setup.clone(), deep_mesh, 30, 0.05, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    let nut = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    println!("the largest eddy viscosity {nut:.3e} m2/s");
    assert!(nut > 1e-6, "the turbulence has developed: {nut:e}");
}

/// The heated outlet column (water at 330 K, bubbles at 300 K to start with and 400 K from the sparger, Ranz and Marshall's Nusselt number), 30 steps of at most 0.05 s: the gas's
/// density follows its own temperature, the temperatures follow the exchange with the diameters of the expanded bubbles.
#[test]
fn the_heated_column_with_expanding_gas_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "expanding gas with heat between the phases";
    let setup = heated_outlet_column(json!({}), "laminar");
    let case = Case::new(name, setup.clone(), deep_mesh, 30, 0.05, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    heat_in_the_run(&d, &start_of(&setup, deep_mesh));
}

/// Everything at once: the heated k-omega SST column with expanding gas and the turbulent population balance, 30 steps of at most 0.05 s.
#[test]
fn the_heated_sst_column_with_expanding_gas_and_a_turbulent_population_agrees_with_the_cpu_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let name = "expanding gas, heat, SST and the turbulent kernels";
    let setup = heated_outlet_column(json!({"population": turbulent_population(10)}), "k_omega_sst");
    let case = Case::new(name, setup.clone(), deep_mesh, 30, 0.05, &[1, 5, 15]);
    let d = drive(&ctx, Precision::F64, GpuTwoFluidOptions::default(), &case, |k, _, st| {
        assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
    });
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    heat_in_the_run(&d, &start_of(&setup, deep_mesh));
    let nut = largest(&[d.host.solver.turbulence.as_ref().unwrap().nut()]);
    assert!(nut > 1e-6, "the turbulence has developed: {nut:e}");
}

/// The runs of the columns in 32-bit numbers (the measurement of the 32-bit decision): the closed column with its level held in the top cell, the degassing
/// surface, the outlet column with a population balance with the constant kernels, and the SST column with the turbulent kernels, against the CPU's 64-bit run.
#[test]
fn the_gas_runs_in_32_bit_numbers_stay_near_the_cpu() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let bounds = Bounds::f32();
    let cases = [
        ("closed column, pressure held in the top cell, 40 steps", closed_column(json!({})), 40usize, 0.1, vec![1usize, 5, 20]),
        ("degassing surface, 40 steps", degassing_column(json!({})), 40, 0.05, vec![1, 5, 20]),
        (
            "expanding gas with a population balance, constant kernels, 30 steps",
            outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar"),
            30,
            0.05,
            vec![1, 5, 15],
        ),
        ("expanding gas, SST and the turbulent kernels, 30 steps", outlet_column(json!({"population": turbulent_population(10)}), "k_omega_sst"), 30, 0.05, vec![1, 5, 15]),
    ];
    for (name, setup, steps, cap, at) in cases {
        let case = Case::new(name, setup.clone(), deep_mesh, steps, cap, &at);
        let d = drive(&ctx, Precision::F32, options_for(Precision::F32), &case, |k, _, st| {
            assert!(st.alpha_min >= 0.0 && st.alpha_max <= 1.0, "alpha between {} and {} at step {k}", st.alpha_min, st.alpha_max);
        });
        check_run(name, Precision::F32, &d, &bounds, 1);
        expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    }
}

/// The mixed-precision pressure solve (a 64-bit state, the multigrid cycle in 32-bit numbers as the preconditioner of a 64-bit conjugate gradient) with
/// expanding gas, the outlet column with the heat between the phases and a population balance, 20 steps of at most 0.05 s, to the bounds of the 64-bit runs.
#[test]
fn the_expanding_column_with_the_mixed_pressure_solve_agrees_with_the_cpu() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    let mixed = GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() };
    let name = "expanding gas, mixed pressure solve";
    let setup = heated_outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar");
    let case = Case::new(name, setup.clone(), deep_mesh, 20, 0.05, &[1, 5]);
    let d = drive(&ctx, Precision::F64, mixed, &case, |_, _, _| {});
    check_run(name, Precision::F64, &d, &Bounds::f64(), 0);
    expansion_in_the_run(name, &d, &start_density(&setup, deep_mesh));
    println!("the last step's pressure solves: {:?}", d.gpu.pressure_report());
}

// ---- the 32-bit decision --------------------------------------------------------------------------------------------------------------------

/// Expanding gas is on the device in 32-bit numbers (the decision of the work package: the measurements are the 32-bit tests of this file's: the kernels
/// alone, the stages, the runs against the CPU's and the deep column), heat between the phases is not (its refusal, by name, is the earlier package's), so gas
/// with heat is built in 64-bit numbers (and with the mixed-precision pressure solve) and refused in 32-bit ones, for the heat's reason and not the gas's.
#[test]
fn expanding_gas_is_built_in_32_bit_numbers_and_with_heat_only_in_64_bit_ones() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let (cold, _) = eulerian_run(&outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "k_omega_sst"), "Column", deep_mesh()).unwrap();
    GpuTwoFluid::new(&ctx, &cold.solver, Precision::F32).unwrap_or_else(|e| panic!("expanding gas with SST and a population balance in 32-bit numbers: {e}"));
    let (closed, _) = eulerian_run(&closed_column(json!({})), "Column", deep_mesh()).unwrap();
    GpuTwoFluid::new(&ctx, &closed.solver, Precision::F32).unwrap_or_else(|e| panic!("the closed column's gas in 32-bit numbers: {e}"));
    let (hot, _) = eulerian_run(&heated_outlet_column(json!({}), "laminar"), "Column", deep_mesh()).unwrap();
    let e = GpuTwoFluid::new(&ctx, &hot.solver, Precision::F32).err().expect("heat in 32-bit numbers is refused, with the gas or without it");
    println!("the heated gas in 32-bit numbers: {e}");
    assert!(e.contains("heat between the phases") && e.contains("32-bit"), "{e}");
    if ctx.f64 {
        GpuTwoFluid::new(&ctx, &hot.solver, Precision::F64).unwrap_or_else(|e| panic!("the heated gas in 64-bit numbers: {e}"));
        let mixed = GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmgMixed(AmgSettings::gpu()), ..GpuTwoFluidOptions::default() };
        let (k, m) = (kernels(&ctx, Precision::F64), Arc::new(GpuMesh::upload(&ctx, &hot.solver.m).unwrap()));
        let geom = Arc::new(GpuGeom::upload(&ctx, &hot.solver.m, Precision::F64).unwrap());
        GpuTwoFluid::from_device(FvDevice::from_parts(&ctx, k.0, k.1, m, geom).unwrap(), &hot.solver, mixed)
            .unwrap_or_else(|e| panic!("the heated gas with the mixed pressure solve: {e}"));
    }
}

// ---- the state and the hooks ----------------------------------------------------------------------------------------------------------------

/// The gas's state carried to the device and back, in 64-bit numbers, bit for bit: a fresh solver (the gas not started: the density and the mass are zero, no
/// pressure of the density, the flag down) and the CPU's solver after 12 steps (the gas started, with the mass in the domain, the dilatation, the compressibility,
/// the pressure the density was taken at and the ledger of the gas's mass: what came in, what went out), with a population balance and without one and with heat.
#[test]
fn the_gas_state_and_its_ledger_survive_a_round_trip_through_the_device_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    for (label, setup) in [
        ("outlet column", outlet_column(json!({}), "laminar")),
        ("with a population balance", outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar")),
        ("with heat", heated_outlet_column(json!({}), "laminar")),
    ] {
        for steps in [0usize, 12] {
            let (mut cpu, _) = eulerian_run(&setup, "Column", deep_mesh()).unwrap();
            let (mut back, _) = eulerian_run(&setup, "Column", deep_mesh()).unwrap();
            advance_cpu(&mut cpu, steps, 0.05);
            let g = gpu_with(&ctx, &cpu.solver, Precision::F64).unwrap_or_else(|e| panic!("{e}"));
            g.to_host(&mut back.solver).unwrap();
            let (a, b) = (gas_of(&back.solver), gas_of(&cpu.solver));
            assert_eq!(a.started, b.started, "{label}, {steps} steps: started");
            assert_eq!(a.started, steps > 0, "{label}, {steps} steps: the gas of a fresh solver has not started and the one of a run has");
            assert_eq!((a.mass0, a.mass_in, a.mass_out), (b.mass0, b.mass_in, b.mass_out), "{label}, {steps} steps: the ledger");
            assert_eq!(a.p_used.is_empty(), b.p_used.is_empty(), "{label}, {steps} steps: the pressure of the density is there on both sides or neither");
            let e = gas_errors(&back.solver, &cpu.solver);
            show(&format!("{label}, {steps} steps: the gas state after the round trip"), &e);
            assert!(e.iter().all(|(_, v)| *v == 0.0), "{label}, {steps} steps: {e:?}");
            assert_eq!(back.solver.alpha, cpu.solver.alpha, "{label}, {steps} steps: the volume fraction");
            if steps > 0 {
                assert!(b.mass0 > 0.0 && largest(&[&b.dilatation]) > 0.0 && !b.p_used.is_empty(), "{label}: the state of a run has something in it");
            }
        }
    }
}

/// The update of the gas run again from the same state is the update run once: its kernels read the pressure, the mass, the volume fraction the transport
/// started from and the fluxes it accumulated, and write the density, the volume fraction, the dilatation, the compressibility and the diameters; the classes
/// are scaled to the volume fraction again (a factor of one). The plan the solve runs again after a block of iterations (the first corrector's, with the gas's
/// update at its head) may run it more than once and has to give the same state: equal to round-off in 64-bit numbers.
#[test]
fn running_the_gas_update_again_gives_the_state_it_gave_the_first_time_in_64_bit_numbers() {
    let Some(ctx) = device64() else { return };
    let _g = serial();
    for (label, setup) in [
        ("outlet column", outlet_column(json!({}), "laminar")),
        ("with a population balance", outlet_column(json!({"population": constant_population(8, 0.8, 2e-7)}), "laminar")),
        ("with heat", heated_outlet_column(json!({}), "laminar")),
    ] {
        let mut st = Stage::new(&ctx, Precision::F64, &setup, deep_mesh, 12, 0.05);
        let (mut once, _) = eulerian_run(&setup, "Column", deep_mesh()).unwrap();
        let dt = st.dt;
        st.gpu.transport(dt).unwrap();
        st.gpu.gas_update(dt).unwrap();
        st.gpu.to_host(&mut once.solver).unwrap();
        let dia_once = st.gpu.internal("gasdia").unwrap();
        for _ in 0..2 {
            st.gpu.gas_update(dt).unwrap();
        }
        st.gpu.to_host(&mut st.host.solver).unwrap();
        let dia_again = st.gpu.internal("gasdia").unwrap();
        let (a, b) = (&st.host.solver, &once.solver);
        let mut e = gas_errors(a, b);
        e.push(("alpha", rel(&a.alpha, &b.alpha)));
        e.push(("diameters", rel(&dia_again, &dia_once)));
        if b.pop.is_some() {
            e.extend(pop_errors(a, b));
        }
        show(&format!("{label}: the gas update run three times against once"), &e);
        let moved = rel(&b.alpha, &st.cpu.solver.alpha);
        assert!(moved > 1e-6, "{label}: the update changes the volume fraction ({moved:e}): the comparison has something to compare");
        for (k, v) in &e {
            assert!(*v < 1e-14, "{label}: {k}: {v:e}");
        }
    }
}

/// No kernel binds more arrays than the limit with the gas: the heated SST column with a population balance and expanding gas (64-bit numbers), the closed
/// column with its level held in the top cell, the degassing surface, and the gas with SST and the population in 32-bit numbers. The gas's own kernels are
/// all built by them, and each is within the limit (`k_eu_gas` and `k_eu_gasadv` bind 13, the widest there is; `k_eu_force` and `k_eu_opcell` bind 13 too).
#[test]
fn no_kernel_binds_more_arrays_than_the_limit_with_the_gas() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    let mut cases: Vec<(Precision, &str, Setup)> = Vec::new();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        cases.push((prec, "SST column with a population balance", outlet_column(json!({"population": turbulent_population(10)}), "k_omega_sst")));
        cases.push((prec, "closed column", closed_column(json!({}))));
        cases.push((prec, "degassing surface", degassing_column(json!({}))));
        if prec == Precision::F64 {
            cases.push((prec, "heated SST column with a population balance", heated_outlet_column(json!({"population": turbulent_population(10)}), "k_omega_sst")));
        }
    }
    for (prec, label, setup) in cases {
        let (run, _) = eulerian_run(&setup, "Column", deep_mesh()).unwrap();
        let mut g = gpu_with_options(&ctx, &run.solver, prec, options_for(prec)).unwrap_or_else(|e| panic!("{label}, {prec:?}: {e}"));
        g.step(0.01).unwrap();
        let (n, name) = widest_kernel();
        println!("{prec:?}, {label}: the widest kernel is {name} with {n} arrays (the limit is {MAX_BOUND_ARRAYS})");
        assert!(n <= MAX_BOUND_ARRAYS, "{name} binds {n} arrays");
    }
    let tally = kernel_bindings();
    let of = |k: &str| tally.iter().find(|(name, _)| *name == k).map(|(_, n)| *n);
    let gas_kernels = ["k_eu_gasinit", "k_eu_gas", "k_eu_gasp", "k_eu_gpin", "k_eu_gasadv", "k_eu_ctot", "k_eu_wsum"];
    let line: Vec<String> = gas_kernels.iter().map(|k| format!("{k} {}", of(k).map_or("not built".to_string(), |n| n.to_string()))).collect();
    println!("TABLE | arrays bound by the gas's kernels (the limit is {MAX_BOUND_ARRAYS}) | {}", line.join(", "));
    for k in gas_kernels {
        let n = of(k).unwrap_or_else(|| panic!("the kernel {k} was not built by the cases"));
        assert!(n <= MAX_BOUND_ARRAYS, "{k} binds {n} arrays");
    }
    let touched =
        ["k_eu_pair", "k_eu_force", "k_eu_elim", "k_eu_pface", "k_eu_obnd", "k_eu_pbnd", "k_eu_ucorr", "k_eu_renorm", "k_eu_d32", "k_eu_popeps", "k_eu_hprep", "k_eu_opcell"];
    let line: Vec<String> = touched.iter().map(|k| format!("{k} {}", of(k).map_or("not built".to_string(), |n| n.to_string()))).collect();
    println!("TABLE | arrays bound by the kernels the gas changed | {}", line.join(", "));
    for k in touched {
        assert!(of(k).is_some_and(|n| n <= MAX_BOUND_ARRAYS), "{k}: {:?}", of(k));
    }
}

// ---- what the gas costs ---------------------------------------------------------------------------------------------------------------------

/// The air-sparged outlet column of the cost tests, laminar or with SST, with the constant kernels of the population balance or
/// without one, heated or not, with expanding gas or with the gas at the constant density it has without the option.
fn counted_column(gas: bool, heat: bool, sst: bool, population: bool) -> Setup {
    let phase = air(0.02, 4e-3, heat.then_some(300.0));
    let mut e = json!({"phases": [phase]});
    if gas {
        e["gas_expansion"] = json!(true);
    }
    if population {
        e["population"] = constant_population(8, 0.8, 2e-7);
    }
    let thermal = heat.then_some((330.0, 400.0));
    setup_with(e, json!([sparger(0.02, thermal), side_symmetry(), top_outlet()]), if sst { "k_omega_sst" } else { "laminar" }, [0.0, -9.80665, 0.0], heat.then_some(330.0))
}

/// What a step costs the host: the submissions, read-backs, dispatches and buffer writes per step over `steps` steps of 10 ms after three of warming up, the
/// submissions of the first step, the sub-steps of every step and the pressure iterations of the steps counted.
struct Cost {
    submits: f64,
    readbacks: f64,
    dispatches: f64,
    writes: f64,
    first: f64,
    substeps: Vec<usize>,
    iterations: usize,
    total_dispatches: u64,
    /// The dispatches of each kernel over the steps counted (the pressure solver's own dispatches are not named kernels and are not in these).
    kernels: Vec<(&'static str, u64)>,
}

impl Cost {
    /// The dispatches of the kernel `name` over the steps counted.
    fn of(&self, name: &str) -> u64 {
        self.kernels.iter().find(|(k, _)| *k == name).map_or(0, |(_, n)| *n)
    }
}

/// The step the counting starts at: after the first and two steps of warming up.
const COUNTED_FROM: usize = 3;

/// The mesh of the cost tests: 6 x 16 cells of 1 cm (the pressure matrix is solved directly, so that the iterations of a solve do not vary from step to step
/// and the predicted blocks of the solves are enough; a column with a multigrid hierarchy of two levels has solves of 10 to 20 iterations that vary by one or two
/// from step to step, and a step in which a corrector's solve needs a block more costs four submissions more, with the gas and without it alike).
fn cost_mesh() -> fluidcraft_mesh::PolyMesh {
    column(6, 16, 0.06, 0.16)
}

fn cost_of(ctx: &Arc<GpuContext>, prec: Precision, s: &Setup, steps: usize) -> Cost {
    let (run, _) = eulerian_run(s, "Column", cost_mesh()).unwrap();
    let mut g = gpu_with_options(ctx, &run.solver, prec, GpuTwoFluidOptions::default()).unwrap_or_else(|e| panic!("{e}"));
    let start = gpu::stats();
    let mut substeps = vec![g.step(0.01).unwrap().substeps];
    let first = gpu::stats().since(start).submits as f64;
    for _ in 0..COUNTED_FROM - 1 {
        substeps.push(g.step(0.01).unwrap().substeps);
    }
    gpu::reset_kernel_stats();
    let before = gpu::stats();
    let mut iterations = 0;
    for _ in 0..steps {
        let st = g.step(0.01).unwrap();
        substeps.push(st.substeps);
        iterations += st.pressure_iterations;
    }
    let d = gpu::stats().since(before);
    let kernels = gpu::kernel_stats().into_iter().map(|(name, k)| (name, k.dispatches)).collect();
    let n = steps as f64;
    Cost {
        submits: d.submits as f64 / n,
        readbacks: d.readbacks as f64 / n,
        dispatches: d.dispatches as f64 / n,
        writes: d.writes as f64 / n,
        first,
        substeps,
        iterations,
        total_dispatches: d.dispatches,
        kernels,
    }
}

/// The kernels whose dispatches differ between a run with expanding gas and one without, "name +n" (the gas's own kernels and the ones of the
/// earlier packages it runs more of).
fn kernel_deltas(on: &Cost, off: &Cost) -> String {
    let mut names: Vec<&str> = on.kernels.iter().chain(off.kernels.iter()).map(|(k, _)| *k).collect();
    names.sort_unstable();
    names.dedup();
    let items: Vec<String> = names.iter().filter(|k| on.of(k) != off.of(k)).map(|k| format!("{k} {:+}", on.of(k) as i64 - off.of(k) as i64)).collect();
    items.join(", ")
}

/// The host's cost of a step with expanding gas against the same step without it, laminar and with SST, with and without the population balance's classes
/// and the heat between the phases, in 64-bit numbers (and without heat in 32-bit ones, where the gas is on the device too): without gas the counts of the
/// earlier work packages, 7 submissions and 7 read-backs per step laminar, 8 and 8 with SST, and 8 and 8 and 9 and 9 with heat; **the gas adds none of
/// either**: its update is the first dispatches of the first corrector's submission (the heat stage's with heat), its transport is a dispatch in each
/// sub-step slot of the transport's plan, and the pressure equation's terms are one dispatch in each corrector. The dispatches it adds a step are counted by
/// kernel: in each sub-step slot (the last step's count plus one: the slots a step does not need return at once) the gas mass (`k_eu_gasadv`); per step the sum
/// of the boundary faces' mass (`k_eu_bsum`), the update (`k_eu_gas`), the diameters again (`k_eu_d32`, one a chunk with the classes) and with the classes the
/// totals and the renormalisation of each chunk (`k_eu_ctot`, `k_eu_renorm`); per corrector the pressure's terms (`k_eu_gasp`); and one buffer copy, the
/// volume fraction the transport starts from (the gas's update needs it, as the heat does).
#[test]
fn the_gas_adds_dispatches_and_no_submission_or_read_back_to_a_step() {
    let Some(ctx) = device() else { return };
    let _g = serial();
    for prec in [Precision::F64, Precision::F32] {
        if !ctx.supports(prec) {
            continue;
        }
        for (name, sst, base) in [("laminar", false, 7.0), ("SST", true, 8.0)] {
            for heat in [false, true] {
                for population in [false, true] {
                    // heat between the phases is not on the device in 32-bit numbers (the refusal's measurements are the decision test's)
                    if heat && prec == Precision::F32 {
                        continue;
                    }
                    let steps = 8;
                    let label = format!("{name}{}{}", if population { ", population" } else { "" }, if heat { ", heat" } else { "" });
                    let off = cost_of(&ctx, prec, &counted_column(false, heat, sst, population), steps);
                    let on = cost_of(&ctx, prec, &counted_column(true, heat, sst, population), steps);
                    let (want_s, want_r) = (base + f64::from(u8::from(heat)), base + f64::from(u8::from(heat)));
                    let sub_on: usize = on.substeps[COUNTED_FROM..].iter().sum();
                    let sub_off: usize = off.substeps[COUNTED_FROM..].iter().sum();
                    let extra = on.total_dispatches as i64 - off.total_dispatches as i64;
                    println!(
                        "TABLE | cost of a step with expanding gas | {label} | {prec:?} | {:.2} submissions and {:.2} read-backs per step (without gas: {:.2} and {:.2}), {:.0} dispatches per step (without: {:.0}), {:.1} buffer writes (without {:.1}); the first step {} submissions (without {}); {} dispatches in {steps} steps against {} ({extra} more, {:.1} a step; {sub_on} sub-steps against {sub_off}; by kernel: {}); pressure iterations {} (without {})",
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
                        on.total_dispatches,
                        off.total_dispatches,
                        extra as f64 / steps as f64,
                        kernel_deltas(&on, &off),
                        on.iterations,
                        off.iterations
                    );
                    assert_eq!((off.submits, off.readbacks), (want_s, want_r), "{label}, {prec:?}: without gas a step costs what it did");
                    assert_eq!(
                        (on.submits, on.readbacks),
                        (want_s, want_r),
                        "{label}, {prec:?}: the gas adds neither a submission nor a read-back: {} and {}",
                        on.submits,
                        on.readbacks
                    );
                    assert!(on.first <= off.first + 1.0, "{label}, {prec:?}: the first step costs {} submissions (without gas: {})", on.first, off.first);
                    assert!(extra > 0, "the gas adds dispatches");
                    // the gas's own kernels, by their count: the update once a step, its mass once in every sub-step, the pressure's terms in each of the three correctors
                    assert_eq!((on.of("k_eu_gas"), off.of("k_eu_gas")), (steps as u64, 0), "{label}, {prec:?}: the update is one dispatch a step");
                    // the transport encodes the sub-steps of the last step plus one (and more, when the step needs more): the slots the step does not use return at once
                    let slots: usize = (COUNTED_FROM..on.substeps.len()).map(|j| (on.substeps[j - 1] + 1).max(on.substeps[j])).sum();
                    assert_eq!(
                        (on.of("k_eu_gasadv"), off.of("k_eu_gasadv")),
                        (slots as u64, 0),
                        "{label}, {prec:?}: the mass transport is one dispatch in each sub-step slot of the step's plan"
                    );
                    // the volume fraction the transport starts from is kept by one buffer copy a step (with heat it is kept without the gas too)
                    let copies = on.of("(copy)") as i64 - off.of("(copy)") as i64;
                    assert_eq!(copies, if heat { 0 } else { steps as i64 }, "{label}, {prec:?}: the buffer copies the gas adds");
                    assert_eq!(
                        (on.of("k_eu_gasp"), off.of("k_eu_gasp")),
                        (3 * steps as u64, 0),
                        "{label}, {prec:?}: the pressure's terms are one dispatch in each of three correctors"
                    );
                    assert_eq!(sub_on, sub_off, "{label}, {prec:?}: the same sub-steps with and without gas, so that the counts compare");
                    // what the gas adds by name: the slots' mass transport, and per step the boundary sum, the update, the diameters, the pressure's terms in three
                    // correctors and with the (one chunk of) classes the totals and the renormalisation; the heat's and the pressure's linear solves are not named
                    // kernels (a heated run with gas is another problem and its solves iterate otherwise: the total differs from the named sum by that)
                    let mut names: Vec<&str> = on.kernels.iter().chain(off.kernels.iter()).map(|(k, _)| *k).collect();
                    names.sort_unstable();
                    names.dedup();
                    let named: i64 = names.iter().filter(|k| **k != "(copy)").map(|k| on.of(k) as i64 - off.of(k) as i64).sum();
                    let formula = slots as i64 + steps as i64 * (1 + 1 + 1 + 3 + if population { 2 } else { 0 });
                    assert_eq!(named, formula, "{label}, {prec:?}: the named kernels' dispatches the gas adds");
                    if !heat {
                        assert_eq!(extra, named, "{label}, {prec:?}: without heat the gas adds the named kernels' dispatches and nothing else");
                    }
                }
            }
        }
    }
}
