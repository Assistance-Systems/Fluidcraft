//! Benchmark: time steps of the Eulerian two-fluid solver (`TwoFluid`, an air-water bubble column) on the device
//! (`GpuTwoFluid`) and, for a few steps, on the CPU.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_eulerian_bench
//! ```
//!
//! The case: a box of cells of 10 mm (default 64 x 64 x 128 = 524 288 cells, 0.64 x 0.64 x 1.28 m; 96 x 96 x 160 is 1.5 M cells) of
//! water with air bubbles of 4 mm (2 percent to start with), gravity along -z, walls on the sides, a sparger in the middle half of the
//! floor (2 percent of air at 0.2 m/s, the rest of the floor is a wall) and a degassing surface at the top (a pressure outlet with `--gas`).
//! It is made from the case contract as `tests/gpu_eulerian_gas.rs` and `tests/gpu_eulerian_open.rs` make theirs.
//!
//! Options: `--n NX NY NZ` (the cells), `--steps N` (the device steps timed, 10; the first step is made before them and timed on its
//! own: it makes the pipelines and the multigrid hierarchy), `--dt S` (a fixed time step for every step of every row, in seconds; the
//! default is the CPU's `max_dt` of the first step capped at 0.01 s, so that runs on different meshes and devices are comparable),
//! `--cpu-steps K` (the steps the CPU makes for its row and for the comparison with the device after the same K steps, 2; 0: no
//! CPU row: at 1.5 M cells a CPU step takes tens of seconds, so make the CPU row once and leave it out after), `--sst` (k-omega SST
//! for the water, else laminar), `--classes N` (a population balance of N size classes from 1.5 to 9 mm, 0: none) with
//! `--kernels turbulent|constant` (break-up of Luo and Svendsen and coalescence of Prince and Blanch, which need `--sst` for the
//! dissipation rate they are driven by, or the constant kernels, the default), `--heat` (heat between the phases: the water at 300 K,
//! the sparger's air at 330 K), `--gas` (the air expands with the pressure: the top is a pressure outlet), `--no-f64` (no 64-bit row),
//! `--f32` (one more row in 32-bit numbers; heat between the phases is refused there and the refusal is printed), `--mixed` (one more
//! row in 64-bit numbers with the mixed-precision pressure solve: the cycle of the multigrid in 32-bit numbers, everything else in
//! 64-bit ones), `--run T [--report R]` (after the first row that works go on with that device to the time T s and print hold-up,
//! volume and gas mass imbalance, the largest Courant number and the pressure iterations every R steps, 20; the run starts at once so
//! that one device state at a time is on the card) and `--profile` (the phases of one more step, each waited for, and the ten kernels
//! of that step with the most modelled bytes).
//!
//! Output: the device (and a line when it is a software device), then one row for the CPU (milliseconds per step), and for each
//! configuration of the device: the set-up, the first step's time, the mean (minimum, maximum) of the timed steps, in cell-steps per
//! second and as a multiple of the CPU's row, the difference of the fields (volume fraction, both velocities, pressure) from the CPU's
//! after the same K steps (the runs part company slowly, so this is meant for the first steps), the host's cost of a step (submissions,
//! read-backs, compute passes, dispatches, buffer writes), the pressure solves, the device memory the library can name and the largest
//! buffer a shader binds against the limit of the device and the 128 MiB of a Direct3D 12 driver. When the device does not take the
//! case (a blocker, memory) the refusal is printed in full and the next configuration is tried. On a software device (lavapipe) the
//! times mean nothing: the point there is that the answers agree. Speed on a real card is measured with this example and with nothing
//! else: no number of it is in the documentation until it has been.

use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::eulerian::TwoFluid;
use fluidcraft_fv::gpu::{self, DeviceMethod, GpuContext, GpuStats, GpuTwoFluid, GpuTwoFluidOptions, Precision};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::time::Instant;

/// Edge of a cell, m.
const CELL: f64 = 0.01;
/// The bubbles' diameter, m, and the volume fraction of air in the column to start with and in the sparger's flow.
const DIAMETER: f64 = 0.004;
const FRACTION: f64 = 0.02;
/// The air's speed out of the sparger, m/s.
const SPEED: f64 = 0.2;
/// The water's temperature (to start with and from the sparger) and the sparger air's, K, with `--heat`.
const T_WATER: f64 = 300.0;
const T_AIR: f64 = 330.0;
/// The largest default time step, s.
const DT_CAP: f64 = 0.01;
/// The most a storage buffer can be on the Direct3D 12 driver of the workstation, bytes.
const BINDING_D3D12: u64 = 128 << 20;
const MIB: f64 = 1048576.0;

struct Options {
    n: [usize; 3],
    steps: usize,
    dt: Option<f64>,
    cpu_steps: usize,
    sst: bool,
    classes: usize,
    turbulent_kernels: bool,
    heat: bool,
    gas: bool,
    f64: bool,
    f32: bool,
    mixed: bool,
    run: Option<f64>,
    report: usize,
    profile: bool,
}

fn parse() -> Options {
    let mut o = Options {
        n: [64, 64, 128],
        steps: 10,
        dt: None,
        cpu_steps: 2,
        sst: false,
        classes: 0,
        turbulent_kernels: false,
        heat: false,
        gas: false,
        f64: true,
        f32: false,
        mixed: false,
        run: None,
        report: 20,
        profile: false,
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    let num = |i: usize| -> f64 { args.get(i).and_then(|v| v.parse().ok()).unwrap_or_else(|| panic!("{} wants a number", args[i - 1])) };
    while i < args.len() {
        match args[i].as_str() {
            "--n" => {
                o.n = [num(i + 1) as usize, num(i + 2) as usize, num(i + 3) as usize];
                assert!(o.n.iter().all(|&k| k >= 2), "--n wants three cell counts of at least 2");
                i += 3;
            }
            "--steps" => {
                o.steps = num(i + 1) as usize;
                i += 1;
            }
            "--dt" => {
                o.dt = Some(num(i + 1));
                i += 1;
            }
            "--cpu-steps" => {
                o.cpu_steps = num(i + 1) as usize;
                i += 1;
            }
            "--classes" => {
                o.classes = num(i + 1) as usize;
                i += 1;
            }
            "--kernels" => {
                o.turbulent_kernels = match args.get(i + 1).map(|s| s.as_str()) {
                    Some("turbulent") => true,
                    Some("constant") => false,
                    other => panic!("--kernels wants turbulent or constant, not {other:?}"),
                };
                i += 1;
            }
            "--run" => {
                o.run = Some(num(i + 1));
                i += 1;
            }
            "--report" => {
                o.report = (num(i + 1) as usize).max(1);
                i += 1;
            }
            "--sst" => o.sst = true,
            "--heat" => o.heat = true,
            "--gas" => o.gas = true,
            "--mixed" => o.mixed = true,
            "--f32" => o.f32 = true,
            "--no-f64" => o.f64 = false,
            "--profile" => o.profile = true,
            other => panic!("unknown option {other} (see the head of examples/gpu_eulerian_bench.rs)"),
        }
        i += 1;
    }
    o
}

// ---- the case -----------------------------------------------------------------------------------------------------------------------------

/// The column's mesh: sides "xmin", "xmax", "ymin", "ymax", "top" and the floor, whose middle half (in x and y) is the patch "sparger".
fn column_mesh(n: [usize; 3]) -> PolyMesh {
    let size = [n[0] as f64 * CELL, n[1] as f64 * CELL, n[2] as f64 * CELL];
    let mesh = BlockMesh::new(n, [0.0; 3], size)
        .side(0, "xmin", PatchKind::Wall)
        .side(1, "xmax", PatchKind::Wall)
        .side(2, "ymin", PatchKind::Wall)
        .side(3, "ymax", PatchKind::Wall)
        .side(4, "floor", PatchKind::Wall)
        .side(5, "top", PatchKind::Wall)
        .build()
        .unwrap_or_else(|e| panic!("{e}"));
    let (cx, cy) = (0.5 * size[0], 0.5 * size[1]);
    mesh.split_patch("floor", "sparger", |c| (c[0] - cx).abs() < 0.25 * size[0] && (c[1] - cy).abs() < 0.25 * size[1]).unwrap_or_else(|e| panic!("{e}"))
}

/// The population balance of `o.classes` classes: the turbulent kernels of Luo and Svendsen (break-up) and Prince and Blanch (coalescence), or constant ones.
fn population(o: &Options) -> Value {
    if o.turbulent_kernels {
        json!({"classes": o.classes, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "luo_svendsen"}, "coalescence": {"type": "prince_blanch"}, "dissipation_floor": 0.0})
    } else {
        json!({"classes": o.classes, "smallest": 0.0015, "largest": 0.009, "breakup": {"type": "constant", "frequency": 0.8}, "coalescence": {"type": "constant", "rate": 2e-7},
               "dissipation_floor": 0.0})
    }
}

fn case(o: &Options) -> Setup {
    let mut air = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": DIAMETER, "initial": FRACTION});
    let mut inflow = json!({"phase": "Air", "fraction": FRACTION, "velocity": [0.0, 0.0, SPEED]});
    let mut sparger = json!({"name": "Sparger", "surfaces": ["sparger"], "type": "inlet", "speed": 0.0, "direction": [0.0, 0.0, 1.0]});
    if o.heat {
        air["temperature"] = json!(T_WATER);
        inflow["temperature"] = json!(T_AIR);
        sparger["thermal"] = json!({"type": "temperature", "value": T_WATER});
    }
    sparger["eulerian"] = json!({"type": "inflow", "phases": [inflow]});
    let mut model = json!({"phases": [air]});
    if o.gas {
        model["gas_expansion"] = json!(true);
    }
    if o.classes > 0 {
        model["population"] = population(o);
    }
    let top = if o.gas {
        json!({"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0})
    } else {
        json!({"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}})
    };
    let boundaries = json!([
        sparger,
        {"name": "Floor", "surfaces": ["floor"], "type": "wall"},
        {"name": "Sides", "surfaces": ["xmin", "xmax", "ymin", "ymax"], "type": "wall"},
        top
    ]);
    let mut physics = json!({"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient",
                             "turbulence": if o.sst { "k_omega_sst" } else { "laminar" }, "gravity": [0.0, 0.0, -9.80665],
                             "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "eulerian": model});
    if o.heat {
        physics["energy"] = json!({"initial_temperature": T_WATER});
    }
    serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Column", "physics": "Water", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": boundaries}]
    }))
    .unwrap_or_else(|e| panic!("{e}"))
}

fn build(o: &Options) -> Result<(EulerianRun, Vec<String>), String> {
    eulerian_run(&case(o), "Column", column_mesh(o.n)).map_err(|e| format!("{e}"))
}

// ---- comparing ----------------------------------------------------------------------------------------------------------------------------

/// The CPU's fields after its steps: the volume fraction, both velocities and the pressure of the cells.
struct Reference {
    alpha: Vec<f64>,
    uc: [Vec<f64>; 3],
    ud: [Vec<f64>; 3],
    p: Vec<f64>,
}

fn snapshot(s: &TwoFluid) -> Reference {
    Reference { alpha: s.alpha.clone(), uc: [0, 1, 2].map(|i| s.uc[i].cells.clone()), ud: [0, 1, 2].map(|i| s.ud[i].cells.clone()), p: s.p.cells.clone() }
}

/// The largest difference of the arrays `a` from `b` over the largest entry of any of `b` (an absolute difference where they are all zero).
fn maxdiff(a: &[Vec<f64>], b: &[&[f64]]) -> f64 {
    let scale = b.iter().flat_map(|v| v.iter()).fold(0.0f64, |m, x| m.max(x.abs()));
    let diff = a.iter().zip(b).flat_map(|(x, y)| x.iter().zip(y.iter()).map(|(p, q)| (p - q).abs())).fold(0.0f64, f64::max);
    if scale > 0.0 {
        diff / scale
    } else {
        diff
    }
}

/// How far the device's fields are from the CPU's: volume fraction, continuous velocity, dispersed velocity, pressure.
fn differences(g: &GpuTwoFluid, r: &Reference) -> Result<[f64; 4], String> {
    let down = |f: &[gpu::GpuField; 3]| -> Result<Vec<Vec<f64>>, String> { f.iter().map(|c| c.cells.download()).collect() };
    let (uc, ud) = (down(&g.uc)?, down(&g.ud)?);
    let alpha = vec![g.alpha.download()?];
    let p = vec![g.p.cells.download()?];
    Ok([maxdiff(&alpha, &[&r.alpha]), maxdiff(&uc, &[&r.uc[0], &r.uc[1], &r.uc[2]]), maxdiff(&ud, &[&r.ud[0], &r.ud[1], &r.ud[2]]), maxdiff(&p, &[&r.p])])
}

// ---- the device ---------------------------------------------------------------------------------------------------------------------------

struct Config {
    name: &'static str,
    prec: Precision,
    mixed: bool,
}

fn add(a: GpuStats, b: GpuStats) -> GpuStats {
    GpuStats {
        submits: a.submits + b.submits,
        packets: a.packets + b.packets,
        readbacks: a.readbacks + b.readbacks,
        passes: a.passes + b.passes,
        dispatches: a.dispatches + b.dispatches,
        writes: a.writes + b.writes,
    }
}

/// One step of `g` with its wall time and what it cost the host.
fn timed_step(g: &mut GpuTwoFluid, dt: f64) -> Result<(f64, GpuStats), String> {
    let before = gpu::stats();
    let t = Instant::now();
    g.step(dt)?;
    Ok((t.elapsed().as_secs_f64(), gpu::stats().since(before)))
}

fn is_software(adapter: &str) -> bool {
    let l = adapter.to_lowercase();
    l.contains("llvmpipe") || l.contains("lavapipe") || l.contains("swiftshader") || l.contains("software") || l.ends_with(", cpu)")
}

/// The arrays inside the solver that [`GpuTwoFluid::internal_bytes`] names (the ones a case does not have are skipped), each of the chunks of the
/// population balance as `popfrac0`, `popfrac1`, ...
const INTERNAL: &[&str] = &[
    "pair8",
    "u6",
    "ub6",
    "old6",
    "f6",
    "e2",
    "h6",
    "hbya6",
    "d4",
    "gradp",
    "star_c",
    "star_d",
    "gamma",
    "phi",
    "upper_c",
    "lower_c",
    "upper_d",
    "lower_d",
    "diag",
    "upper",
    "lower",
    "source",
    "ctl",
    "afb",
    "ffix",
    "level",
    "bpar",
    "bsum",
    "bacc",
    "gface",
    "wall4",
    "nub",
    "dcell",
    "dcf",
    "alpha_old",
    "gst",
    "gasdia",
    "gacc",
    "tc",
    "td",
    "hq",
    "hxc",
    "hxd",
    "hcell",
    "hpar",
    "hface",
    "hshares",
    "hdiag_c",
    "hupper_c",
    "hlower_c",
    "hsource_c",
    "hdiag_d",
    "hupper_d",
    "hlower_d",
    "hsource_d",
    "popdia",
    "popshare",
    "poptotal",
    "poptab",
    "popeps",
    "popsrctab",
    "popdone",
];

/// The device memory the library can name (it has no counter of its own for what it allocates, so this is a lower bound) and the largest
/// buffer a shader binds, against the limits.
fn memory_report(g: &GpuTwoFluid, ctx: &GpuContext) {
    let geo = &g.dev.geom;
    let mesh = &g.dev.mesh;
    let geometry: Vec<(String, u64)> = vec![
        ("face area vectors (3 numbers a face)".into(), geo.sf.size()),
        ("face centres (3 numbers a face)".into(), geo.fc.size()),
        ("owner-to-neighbour vectors of the faces (3 numbers a face)".into(), geo.dlt.size()),
        ("cell centres".into(), geo.cc.size()),
        ("cell volumes".into(), geo.vol.size()),
        ("face weights".into(), geo.wt.size()),
        ("patches of the boundary faces".into(), geo.fpat.size()),
    ];
    let geometry_bytes = geometry.iter().map(|x| x.1).sum::<u64>() + geo.fcn.as_ref().map_or(0, |b| b.size());
    let topology = [mesh.owner.size(), mesh.neighbour.size(), mesh.cell_start.size(), mesh.cell_faces.size(), mesh.row_start.size(), mesh.entries.size()];
    let topology_bytes: u64 = topology.iter().sum();
    let mut state: Vec<(String, u64)> = vec![
        ("volume fraction".into(), g.alpha.bytes()),
        ("fluxes of the continuous phase".into(), g.phi_c.bytes()),
        ("fluxes of the dispersed phase".into(), g.phi_d.bytes()),
        ("fluxes of the mixture".into(), g.flux.bytes()),
        ("transport fluxes (continuous)".into(), g.gc.bytes()),
        ("transport fluxes (dispersed)".into(), g.gd.bytes()),
    ];
    for f in g.uc.iter().chain(g.ud.iter()).chain(std::iter::once(&g.p)) {
        state.push((f.name.clone(), f.cells.bytes() + f.boundary.bytes() + f.old.bytes() + f.old_old.bytes()));
    }
    let state_bytes: u64 = state.iter().map(|x| x.1).sum();
    let mut work: Vec<(String, u64)> = Vec::new();
    for name in INTERNAL {
        if let Ok(b) = g.internal_bytes(name) {
            work.push((name.to_string(), b));
        }
    }
    for k in 0.. {
        match g.internal_bytes(&format!("popfrac{k}")) {
            Ok(b) => work.push((format!("popfrac{k}"), b)),
            Err(_) => break,
        }
    }
    let work_bytes: u64 = work.iter().map(|x| x.1).sum();
    let hierarchy = g.dev.work.as_ref().map_or(0, |w| w.damg_hierarchy_bytes() + w.mixed_hierarchy_bytes() + w.mixed_workspace_bytes());
    let total = geometry_bytes + topology_bytes + state_bytes + work_bytes + hierarchy;
    println!(
        "           device memory the library can name: {:.1} MiB (geometry {:.1}, mesh {:.1}, flow state {:.1}, {} work arrays {:.1}, pressure multigrid {:.1}); at least that: the library does not count \
         what it allocates (nvidia-smi shows the whole)",
        total as f64 / MIB,
        geometry_bytes as f64 / MIB,
        topology_bytes as f64 / MIB,
        state_bytes as f64 / MIB,
        work.len(),
        work_bytes as f64 / MIB,
        hierarchy as f64 / MIB
    );
    // the buffers a shader binds whole (the mesh's entries are bound in windows of `budget` bytes)
    let mut named: Vec<(String, u64)> = geometry;
    named.extend(state);
    named.extend(work);
    named.push(("cells' faces of the mesh".into(), mesh.cell_faces.size()));
    let (name, bytes) = named.into_iter().fold((String::new(), 0u64), |best, x| if x.1 > best.1 { x } else { best });
    let limit = ctx.max_binding_bytes();
    let device = if limit == BINDING_D3D12 {
        String::new()
    } else {
        format!("; this device binds up to {:.0} MiB ({:.1} percent)", limit as f64 / MIB, 100.0 * bytes as f64 / limit as f64)
    };
    println!(
        "           largest buffer a shader binds: {name}, {:.1} MiB, {:.1} percent of the {:.0} MiB a Direct3D 12 driver binds in one buffer{device}; the matrix product runs in {} chunk(s) over \
         windows of at most {:.1} MiB",
        bytes as f64 / MIB,
        100.0 * bytes as f64 / BINDING_D3D12 as f64,
        BINDING_D3D12 as f64 / MIB,
        mesh.chunks.len(),
        mesh.budget.min(limit) as f64 / MIB
    );
}

/// The phases of one profiled step and the kernels of that step with the most modelled bytes.
fn profile_step(g: &mut GpuTwoFluid, dt: f64) -> Result<(), String> {
    gpu::reset_kernel_stats();
    g.profile = true;
    let stepped = g.step(dt);
    g.profile = false;
    stepped?;
    let ph = g.phase_times();
    let ms = |s: f64| s * 1e3;
    println!(
        "           a profiled step (every phase waited for, so the sum is more than a step takes) in ms: transport {:.2}, population {:.2}, assembly {:.2}, pressure solve {:.2}, correction {:.2}, \
         turbulence {:.2}, heat {:.2}, gas {:.2}; the step {:.2}",
        ms(ph.transport),
        ms(ph.population),
        ms(ph.assembly),
        ms(ph.pressure_solve),
        ms(ph.correction),
        ms(ph.turbulence),
        ms(ph.heat),
        ms(ph.gas),
        ms(ph.step)
    );
    let r = g.pressure_report();
    println!(
        "           its pressure solves: {} solves, {} iterations ({} with the multigrid, {} with CG, {} with BiCGStab), {} fallbacks, {} unconverged, {} hierarchy builds, worst residual {:.1e}",
        r.solves, r.iterations, r.with_multigrid, r.with_cg, r.with_bicgstab, r.fallbacks, r.unconverged, r.amg_builds, r.worst_residual
    );
    let mut rows = gpu::kernel_stats();
    let total_bytes: u64 = rows.iter().map(|r| r.1.bytes()).sum();
    let total_dispatches: u64 = rows.iter().map(|r| r.1.dispatches).sum();
    rows.sort_by_key(|r| std::cmp::Reverse(r.1.bytes()));
    println!(
        "           kernels of that step with the most modelled bytes ({} kernels, {total_dispatches} dispatches, {:.1} MiB modelled in all; the model counts every array a kernel binds once, no cache, and \
         there is no time per kernel here: the multigrid cycle's and the Krylov solvers' own dispatches are not in this table):",
        rows.len(),
        total_bytes as f64 / MIB
    );
    println!("             {:<24} {:>10} {:>12} {:>9}", "kernel", "dispatches", "MiB moved", "percent");
    for (name, s) in rows.iter().take(10) {
        println!("             {name:<24} {:>10} {:>12.1} {:>9.1}", s.dispatches, s.bytes() as f64 / MIB, 100.0 * s.bytes() as f64 / total_bytes.max(1) as f64);
    }
    rows.sort_by_key(|r| std::cmp::Reverse(r.1.dispatches));
    let most: Vec<String> = rows.iter().take(5).map(|(n, s)| format!("{n} ({})", s.dispatches)).collect();
    println!("             most dispatches: {}", most.join(", "));
    Ok(())
}

/// Go on with `g` to the time `t_end`, with a line every `report` steps.
fn run_on(g: &mut GpuTwoFluid, o: &Options, name: &str, t_end: f64, dt_default: f64) {
    println!("running the {name} device to t = {t_end} s (a line every {} steps)", o.report);
    let started = Instant::now();
    let mut steps = 0usize;
    let mut solves = gpu::PressureReport::default();
    while g.time < t_end && steps < 1_000_000 {
        let dt = o.dt.unwrap_or_else(|| g.max_dt().unwrap_or(dt_default).min(DT_CAP));
        if let Err(e) = g.step(dt) {
            println!("the step {} failed: {e}", steps + 1);
            return;
        }
        steps += 1;
        solves = solves.plus(&g.pressure_report());
        if steps.is_multiple_of(o.report) || g.time >= t_end {
            let report = || -> Result<String, String> {
                // the volumes of the phases balance the ledger of what crossed the boundaries unless the gas expands (then its mass does)
                let balance = match (g.gas_mass_imbalance()?, g.gas_mass()?) {
                    (Some(imb), Some(m)) => format!(", gas mass imbalance {imb:.2e} kg ({:.1e} of the gas)", imb / m.abs().max(1e-300)),
                    _ => {
                        let (vd, vc) = g.imbalance()?;
                        format!(", volume imbalance {vd:.1e} / {vc:.1e} m^3 (dispersed / continuous)")
                    }
                };
                Ok(format!(
                    "t = {:.3} s, {steps} steps, {:.0} s: hold-up {:.5}{balance}, largest Courant number {:.2} at dt {dt:.4} s, pressure iterations {} in the step \
                     ({:.1} a step so far, {} fallbacks, {} unconverged)",
                    g.time,
                    started.elapsed().as_secs_f64(),
                    g.holdup()?,
                    g.courant(dt)?,
                    g.pressure_report().iterations,
                    solves.iterations as f64 / steps as f64,
                    solves.fallbacks,
                    solves.unconverged
                ))
            };
            match report() {
                Ok(line) => println!("{line}"),
                Err(e) => println!("t = {:.3} s, {steps} steps: the report failed: {e}", g.time),
            }
        }
    }
}

fn main() {
    let o = parse();
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("no GPU adapter: {e}");
            return;
        }
    };
    let cells = o.n[0] * o.n[1] * o.n[2];
    println!("device: {} (f64 {}); CPU threads {}", ctx.adapter_name, ctx.f64, rayon::current_num_threads());
    if is_software(&ctx.adapter_name) {
        println!("software device: the times mean nothing, the point there is that the answers agree");
    }
    let (init, notes) = match build(&o) {
        Ok(r) => r,
        Err(e) => {
            println!("the case does not build: {e}");
            return;
        }
    };
    let size = [o.n[0] as f64 * CELL, o.n[1] as f64 * CELL, o.n[2] as f64 * CELL];
    println!(
        "bubble column {}x{}x{} = {cells} cells of {} mm ({:.2} x {:.2} x {:.2} m), water with {} mm air bubbles, sparger in the middle of the floor ({FRACTION} at {SPEED} m/s), {}",
        o.n[0],
        o.n[1],
        o.n[2],
        CELL * 1e3,
        size[0],
        size[1],
        size[2],
        DIAMETER * 1e3,
        if o.gas { "pressure outlet at the top" } else { "degassing surface at the top" }
    );
    println!(
        "water: {}; population balance: {}; heat between the phases: {}; expanding gas: {}",
        if o.sst { "k-omega SST" } else { "laminar" },
        if o.classes > 0 { format!("{} classes, {} kernels", o.classes, if o.turbulent_kernels { "turbulent" } else { "constant" }) } else { "none".into() },
        if o.heat { format!("water {T_WATER} K, sparger air {T_AIR} K") } else { "none".into() },
        if o.gas { "yes" } else { "no" }
    );
    for n in &notes {
        println!("note: {n}");
    }
    let cpu_dt = init.solver.max_dt();
    let dt = o.dt.unwrap_or(cpu_dt.min(DT_CAP));
    println!(
        "time step {dt} s for every step ({}), {} timed device steps after the first",
        if o.dt.is_some() { "--dt".to_string() } else { format!("the CPU's max_dt of the first step is {cpu_dt:.4} s, capped at {DT_CAP} s") },
        o.steps
    );

    // the CPU: a few steps on a second copy of the case (the device is made from the first, which has not stepped), and the state to compare with
    let mut reference = None;
    let mut cpu_mean = None;
    if o.cpu_steps > 0 {
        println!("CPU: {} step(s) of the solver on the host (at 1.5 M cells a CPU step takes tens of seconds)", o.cpu_steps);
        let (mut cpu, _) = build(&o).unwrap_or_else(|e| panic!("{e}"));
        let mut times = Vec::new();
        for _ in 0..o.cpu_steps {
            let t = Instant::now();
            cpu.solver.step(dt).unwrap_or_else(|e| panic!("{e}"));
            times.push(t.elapsed().as_secs_f64());
        }
        let mean = times.iter().sum::<f64>() / times.len() as f64;
        println!("{:<14} step {:>10.1} ms ({:.2e} cell-steps per second); first step {:.1} ms", "CPU", mean * 1e3, cells as f64 / mean, times[0] * 1e3);
        reference = Some(snapshot(&cpu.solver));
        cpu_mean = Some(mean);
    }

    let mut configs = Vec::new();
    if o.f64 && ctx.f64 {
        configs.push(Config { name: "GPU F64", prec: Precision::F64, mixed: false });
        if o.mixed {
            configs.push(Config { name: "GPU F64 mixed", prec: Precision::F64, mixed: true });
        }
    } else if o.f64 {
        println!("no SHADER_F64 on this device: no 64-bit rows");
    } else if o.mixed {
        println!("--mixed needs the 64-bit row (a device with 64-bit floats, without --no-f64)");
    }
    if o.f32 {
        configs.push(Config { name: "GPU F32", prec: Precision::F32, mixed: false });
    }
    if configs.is_empty() {
        println!("no device configuration to run (--no-f64 without --f32?)");
    }
    let mut ran = false;
    for c in configs {
        let options = GpuTwoFluidOptions { pressure: DeviceMethod::amg(c.mixed), ..GpuTwoFluidOptions::default() };
        let t = Instant::now();
        let mut g = match GpuTwoFluid::with_options(&ctx, &init.solver, c.prec, options) {
            Ok(g) => g,
            Err(e) => {
                println!("{}: the device does not take the case: {e}", c.name);
                continue;
            }
        };
        let set_up = t.elapsed().as_secs_f64();
        // the first steps (the CPU's number of them, at least one): the pipelines and the multigrid hierarchy are made in the first
        let first_steps = o.cpu_steps.max(1);
        let mut first = None;
        let mut first_host = GpuStats::default();
        let mut failed = false;
        for k in 0..first_steps {
            match timed_step(&mut g, dt) {
                Ok((s, h)) => {
                    if k == 0 {
                        first = Some(s);
                        first_host = h;
                    }
                }
                Err(e) => {
                    println!("{}: step {} failed: {e}", c.name, k + 1);
                    failed = true;
                    break;
                }
            }
        }
        if failed {
            continue;
        }
        let diff = match (&reference, o.cpu_steps) {
            (Some(r), k) if k > 0 => Some(differences(&g, r)),
            _ => None,
        };
        let (mut times, mut host, mut solves) = (Vec::new(), GpuStats::default(), gpu::PressureReport::default());
        for k in 0..o.steps {
            match timed_step(&mut g, dt) {
                Ok((s, h)) => {
                    times.push(s);
                    host = add(host, h);
                    solves = solves.plus(&g.pressure_report());
                }
                Err(e) => {
                    println!("{}: timed step {} failed: {e}", c.name, k + 1);
                    failed = true;
                    break;
                }
            }
        }
        let first = first.unwrap_or(0.0);
        if times.is_empty() {
            println!("{:<14} set-up {set_up:.2} s, first step {:.1} ms (no timed steps)", c.name, first * 1e3);
        } else {
            let mean = times.iter().sum::<f64>() / times.len() as f64;
            let (lo, hi) = (times.iter().cloned().fold(f64::INFINITY, f64::min), times.iter().cloned().fold(0.0, f64::max));
            let speedup = cpu_mean.map(|m| format!(", {:.1} times the CPU row", m / mean)).unwrap_or_default();
            println!(
                "{:<14} step {:>10.1} ms (min {:.1}, max {:.1}; {:.2e} cell-steps per second{speedup}); set-up {set_up:.2} s, first step {:.1} ms",
                c.name,
                mean * 1e3,
                lo * 1e3,
                hi * 1e3,
                cells as f64 / mean,
                first * 1e3
            );
            let nt = times.len() as f64;
            let per = |v: u64| v as f64 / nt;
            println!(
                "           host per step: {:.1} submits, {:.1} read-backs, {:.1} compute passes, {:.0} dispatches, {:.1} buffer writes (the first step: {} submits, {} read-backs, {} dispatches, {} writes)",
                per(host.submits),
                per(host.readbacks),
                per(host.passes),
                per(host.dispatches),
                per(host.writes),
                first_host.submits,
                first_host.readbacks,
                first_host.dispatches,
                first_host.writes
            );
            println!(
                "           pressure solves per step: {:.1} solves, {:.1} iterations, {:.2} fallbacks, {:.2} unconverged, the multigrid structure built again {} times in the {} timed steps (the first step builds it); Courant number of the last step {:.2}, {} sub-steps",
                solves.solves as f64 / nt,
                solves.iterations as f64 / nt,
                solves.fallbacks as f64 / nt,
                solves.unconverged as f64 / nt,
                solves.amg_builds,
                times.len(),
                g.last.courant,
                g.last.substeps
            );
        }
        match diff {
            Some(Ok(d)) => println!(
                "           after {first_steps} step(s) the fields differ from the CPU's by volume fraction {:.1e}, continuous velocity {:.1e}, dispersed velocity {:.1e}, pressure {:.1e} (of the largest value)",
                d[0], d[1], d[2], d[3]
            ),
            Some(Err(e)) => println!("           the comparison with the CPU failed: {e}"),
            None => {}
        }
        if let Some(p) = g.pressure_fallback.as_ref() {
            println!("           the pressure solve fell back to Jacobi-preconditioned CG: {p}");
        }
        if let Some(h) = g.heat_solves() {
            println!("           heat solves of the last step: iterations {} and {}", h[0].iterations, h[1].iterations);
        }
        memory_report(&g, &ctx);
        if o.profile && !failed {
            if let Err(e) = profile_step(&mut g, dt) {
                println!("           the profiled step failed: {e}");
            }
        }
        // the run goes on with the first device that took the case, at once, so that one state at a time is on the card
        if !ran && !failed {
            if let Some(t_end) = o.run {
                run_on(&mut g, &o, c.name, t_end, dt);
                ran = true;
            }
        }
    }
    if o.run.is_some() && !ran {
        println!("--run: no device configuration took the case and made its steps");
    }
}
