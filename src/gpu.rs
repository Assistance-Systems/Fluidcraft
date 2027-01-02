//! GPU backend: the solver of `solver.rs` as a wgpu compute shader (`lbm.wgsl`).
//!
//! The CPU [`Solver`] still does all the setup (geometry, wall distances, boundary lists,
//! initial state). [`GpuSolver::new`] uploads it, [`GpuSolver::step`] advances on the GPU, and
//! [`GpuSolver::download`] copies the populations back so the CPU side can write images,
//! VTK files or sample the field. Runs on Vulkan, Metal, DX12 and (later) WebGPU.

use crate::sim::RESIDUAL_EVERY;
use crate::solver::surface::{regroup, SurfLink, NO_SECOND};
use crate::solver::walls::{less_own, Blows};
use crate::solver::{ramp, Face, Pops, Residuals, Solver, ZoneLoad, FLUID};
use std::sync::mpsc;
use wgpu::util::DeviceExt;

mod carried;
mod eddies;
mod gusts;
mod means;
mod wall_law;
mod zones;
pub(crate) use carried::{CarriedGpu, LevelsGpu};
use gusts::GustGpu;
use means::MeansGpu;
use wall_law::LawGpu;
pub(crate) use zones::ZoneGpu;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
pub(crate) struct Params {
    nx: u32,
    ny: u32,
    nz: u32,
    n: u32,
    groups_x: u32,
    sym: u32,
    periodic: u32,
    misc: u32,
    n_pres: u32,
    ramp_steps: u32,
    p1: u32,
    p2: u32,
}

/// A uniform block of `head` (u32 fields) followed by `reals` in the shader's `real` type
/// (f32, or f64 when `double`). The heads are multiples of 16 bytes, so the reals are aligned
/// either way.
pub(crate) fn uniform_bytes<T: bytemuck::Pod>(head: &T, reals: &[f64], double: bool) -> Vec<u8> {
    let mut b = bytemuck::bytes_of(head).to_vec();
    for &r in reals {
        if double {
            b.extend_from_slice(&r.to_le_bytes());
        } else {
            b.extend_from_slice(&(r as f32).to_le_bytes());
        }
    }
    while b.len() % 16 != 0 {
        b.push(0);
    }
    b
}

const WG: u32 = 256;

pub(crate) fn entry(b: u32, buf: &wgpu::Buffer) -> wgpu::BindGroupEntry<'_> {
    wgpu::BindGroupEntry { binding: b, resource: buf.as_entire_binding() }
}

/// The cells that go through a step in one submission, over all its steps. A step reads and writes some 150 bytes of a
/// cell (19 numbers of four bytes, each way), so a card that moves 500 GB a second is done in about 15 ms, and one built
/// into the processor, at 50 GB a second, in about 150 ms. The desktop and the other programs on the machine get to the
/// device between two submissions, and Windows starts a device anew that has been at one of them for two seconds.
const CELLS_AT_A_TIME: usize = 50_000_000;

/// The steps that go to the device in one submission, when each takes `cells` cells through a step: a
/// submission costs the host some 50 microseconds, and 200 steps are enough for that not to be seen. A step that is
/// `effort` times as much work as one of the fluid alone ([`GpuSolver::effort`]) counts as so many.
pub(crate) fn steps_at_a_time(cells: usize, effort: usize) -> usize {
    ((CELLS_AT_A_TIME / cells.max(1)).min(200) / effort).max(1)
}

/// How many chunks of steps may be queued on the GPU before the oldest one is read back.
pub(crate) const RING: usize = 3;

/// Floats per workgroup in the force accumulator: force sums, padding, their Kahan
/// compensations, padding, then the same for the moment.
pub(crate) const FACC: usize = 16;

/// Force and moment summed over the workgroups of an accumulator read back as `v`.
pub(crate) fn force_sums(v: &[f32], n_groups: usize) -> ([f64; 3], [f64; 3]) {
    let (mut f, mut t) = ([0f64; 3], [0f64; 3]);
    for g in v[..n_groups * FACC].chunks_exact(FACC) {
        for a in 0..3 {
            f[a] += g[a] as f64 - g[4 + a] as f64;
            t[a] += g[8 + a] as f64 - g[12 + a] as f64;
        }
    }
    (f, t)
}

/// A chunk of steps submitted to the GPU whose force sum has not been read yet.
struct Pending {
    index: wgpu::SubmissionIndex,
    slot: usize,
    steps: usize,
    over: usize,
    /// [`GpuSolver::squares`] of those
    squares: f64,
    whole: bool,
    mapped: mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>,
    pick: Option<PendingPick>,
    /// the chunk's read-back slot also holds the residual sums
    residual: bool,
}

/// Cells whose populations are copied right after a chunk, read back with it (and what their fluid carries, after all those).
pub(crate) struct PendingPick {
    pub(crate) cells: Vec<u32>,
    pub(crate) buf: wgpu::Buffer,
    pub(crate) mapped: mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>,
}

/// The result of one chunk of steps.
pub struct Chunk {
    /// Force on the measured bodies summed over the last `over` steps (lattice units).
    pub force: [f64; 3],
    /// Its moment about the solver's `moment_ref`, summed the same way (force times cells).
    pub torque: [f64; 3],
    pub steps: usize,
    /// The steps the sums are over ([`crate::sim::Chunk::over`]).
    pub over: usize,
    /// Whether they start again after it ([`crate::sim::Sim::submit_picking`]).
    pub whole: bool,
    /// Cells picked with [`GpuSolver::submit_picking`] and their populations at the end of the
    /// chunk (cell-major, Q per cell), then how much each has of the things that the fluid carries.
    pub picked: Option<(Vec<u32>, Vec<f32>)>,
    /// Change over the chunk's last step, when it was measured (see [`crate::sim::RESIDUAL_EVERY`]).
    pub residual: Option<Residuals>,
    /// Per named surface of the measured bodies, then one row for wall links on none: the gauge force and
    /// moment `[Fx, Fy, Fz, Tx, Ty, Tz]`, summed like `force` and `torque`. Empty when the bodies name no
    /// surfaces.
    pub surf: Vec<[f64; 6]>,
    /// What each zone does to the flow after the chunk's last step ([`Solver::zone_loads`]). Empty without zones.
    pub zones: Vec<ZoneLoad>,
}

/// The pass behind [`Chunk::surf`] (`surface.wgsl`): one running sum per wall link of the CPU solver's table,
/// read back with each chunk and added up per surface on the CPU. Only a solver whose bodies name surfaces
/// has one.
pub(crate) struct SurfGpu {
    pipe: wgpu::ComputePipeline,
    /// [current population buffer]
    bg: [wgpu::BindGroup; 2],
    /// per link: the sum over the chunk so far and its Kahan compensation (2 f32)
    lacc: wgpu::Buffer,
    /// read-back buffers, one per slot of the ring like [`GpuSolver::staging`]
    staging: Vec<wgpu::Buffer>,
    /// per slot: the map request of a chunk not yet read
    mapped: Vec<Option<mpsc::Receiver<Result<(), wgpu::BufferAsyncError>>>>,
    /// per slot: the chunk's steps, each as much as the walls had come up to speed in it
    ramps: [f64; RING],
    /// number of links
    n: u32,
    links: std::sync::Arc<[SurfLink]>,
    /// what the motion of the wall adds to each at full speed; empty when none moves
    push: Vec<f64>,
    /// rows of the load table
    groups: usize,
    grid: crate::geometry::Grid,
    c: &'static [[i32; 3]],
    /// the point moments are taken about, in cells
    mr: [f64; 3],
}

/// The wgpu instance of this process: made on first use with every backend, then kept for good.
///
/// One instance per process, never dropped, instead of one for every GPU context and every adapter probe.
/// On Windows with an NVIDIA driver, test threads that made and dropped instances while others opened
/// adapters and devices sometimes locked up for good: a debugger showed wgpu-hal's OpenGL helper thread
/// (the hidden window it makes with an instance) blocked in the NVIDIA OpenGL driver while other threads
/// waited in its Direct3D 12 driver and in the Vulkan adapter open. With one instance that lives as long as
/// the process, no thread drops one while another opens an adapter or a device, and every backend is still
/// offered. A `static` is never dropped, and several threads asking at once wait for the first to make it.
pub fn shared_instance() -> &'static wgpu::Instance {
    static INSTANCE: std::sync::OnceLock<wgpu::Instance> = std::sync::OnceLock::new();
    INSTANCE.get_or_init(|| wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle()))
}

/// A GPU device and queue, shared by the solvers of all grid levels.
#[derive(Clone)]
pub struct GpuContext {
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    pub limits: wgpu::Limits,
    pub adapter_name: String,
    /// The device computes in 64-bit floats (SHADER_F64): double precision runs here.
    pub f64: bool,
}

impl GpuContext {
    /// The first high-performance adapter, with its full limits.
    pub fn new() -> Result<GpuContext, String> {
        pollster::block_on(Self::new_async())
    }

    async fn new_async() -> Result<GpuContext, String> {
        let adapter = shared_instance()
            .request_adapter(&wgpu::RequestAdapterOptions {
                power_preference: wgpu::PowerPreference::HighPerformance,
                force_fallback_adapter: false,
                compatible_surface: None,
                apply_limit_buckets: false,
            })
            .await
            .map_err(|e| format!("no GPU adapter: {e}"))?;
        let info = adapter.get_info();
        let adapter_name = format!("{} ({:?}, {:?})", info.name, info.backend, info.device_type);
        let limits = adapter.limits();
        let f64 = adapter.features().contains(wgpu::Features::SHADER_F64);
        let (device, queue) = adapter
            .request_device(&wgpu::DeviceDescriptor {
                label: Some("fluidcraft"),
                required_features: if f64 { wgpu::Features::SHADER_F64 } else { wgpu::Features::empty() },
                required_limits: limits.clone(),
                ..Default::default()
            })
            .await
            .map_err(|e| format!("request_device: {e}"))?;
        Ok(GpuContext { device, queue, limits, adapter_name, f64 })
    }
}

/// The most bytes that one buffer of this card may hold and be bound to a shader. Memory of its own is not the whole question: what a level
/// keeps in one buffer, as the mean of its flow is, must fit in one of these, where populations are split over as many as they need.
pub fn most_in_one_buffer() -> Result<u64, String> {
    let ctx = GpuContext::new()?;
    Ok(ctx.limits.max_buffer_size.min(ctx.limits.max_storage_buffer_binding_size))
}

/// Whether the graphics card has room for `bytes` more, by taking them and giving them back: a card does not say how much of its memory other
/// programs hold, and a run that finds out half-way through its set-up is lost.
pub fn room_for(bytes: u64) -> Result<bool, String> {
    let ctx = GpuContext::new()?;
    let most = ctx.limits.max_buffer_size.min(ctx.limits.max_storage_buffer_binding_size) & !3;
    let scope = ctx.device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
    let (mut taken, mut left) = (vec![], bytes.next_multiple_of(4));
    while left > 0 {
        let size = left.min(most);
        taken.push(ctx.device.create_buffer(&wgpu::BufferDescriptor { label: Some("room"), size, usage: wgpu::BufferUsages::STORAGE, mapped_at_creation: false }));
        left -= size;
    }
    let full = pollster::block_on(scope.pop());
    taken.iter().for_each(|b| b.destroy());
    Ok(full.is_none())
}

pub struct GpuSolver {
    pub(crate) device: wgpu::Device,
    pub(crate) queue: wgpu::Queue,
    pub(crate) main: wgpu::ComputePipeline,
    pub(crate) pres: wgpu::ComputePipeline,
    pub(crate) tick: wgpu::ComputePipeline,
    pub(crate) gather: wgpu::ComputePipeline,
    pub(crate) residual: wgpu::ComputePipeline,
    pub(crate) bg_res: [wgpu::BindGroup; 2],
    pub(crate) racc: wgpu::Buffer,
    /// steps since the last residual measurement
    pub(crate) since_res: usize,
    /// steps the sums on the device are over, those queued included
    over: usize,
    pub(crate) bg_main: [wgpu::BindGroup; 2],
    pub(crate) bg_pres: [wgpu::BindGroup; 2],
    pub(crate) bg_tick: wgpu::BindGroup,
    pub(crate) f: [wgpu::Buffer; 2],
    pub(crate) flags_buf: wgpu::Buffer,
    /// the steps taken, counted during the start-up ramp only
    pub(crate) clock: wgpu::Buffer,
    pub(crate) params_buf: wgpu::Buffer,
    pub(crate) facc: wgpu::Buffer,
    /// read-back buffers for the per-chunk force sums
    pub(crate) staging: Vec<wgpu::Buffer>,
    pending: std::collections::VecDeque<Pending>,
    /// force sums read back but not yet taken
    pub(crate) ready: std::collections::VecDeque<Chunk>,
    pub(crate) next_slot: usize,
    pub(crate) params: Params,
    /// bytes per stored population: 4 (f32) or 8 (f64)
    pub(crate) width: usize,
    pub(crate) groups: (u32, u32),
    pub(crate) n_groups: u32,
    pub(crate) n: usize,
    pub(crate) q: usize,
    /// populations stored as structure of arrays (population-major) on the GPU
    pub(crate) soa: bool,
    /// index of the buffer holding the current populations
    pub(crate) cur: usize,
    pub time: usize,
    pub(crate) ramp_steps: usize,
    pub adapter_name: String,
    /// forces per named surface; `None` when the bodies name none
    pub(crate) surf: Option<SurfGpu>,
    /// what acts on the fluid; `None` when nothing does
    pub(crate) zones: Option<ZoneGpu>,
    /// the gusts at each face a wind comes in through
    gusts: Vec<GustGpu>,
    /// the walls that take the friction of the law of the wall
    law: Option<LawGpu>,
    /// the damping layer's extra viscosity in each cell and the mean of its strain (`eddies` in `lbm.wgsl`)
    pub(crate) eddies: wgpu::Buffer,
    /// what the fluid carries; `None` when it carries nothing
    pub(crate) carried: Option<CarriedGpu>,
    /// the flow over time; `None` when the run keeps no means
    pub(crate) means: Option<MeansGpu>,
    /// the mouths in walls that draw fluid in, and what the fluid that comes out of mouths brings of its own; the point moments
    /// are taken about, in cells
    drawn: Option<carried::Pass>,
    own: Vec<Blows>,
    mr: [f64; 3],
    /// per cell its row in the table of the velocities at the boundaries, and that table
    pub(crate) bnd_buf: wgpu::Buffer,
    pub(crate) uv_buf: wgpu::Buffer,
}

/// An error where an adapter with `limits` lets a shader bind fewer storage buffers than the number that `what` needs.
pub(crate) fn enough_buffers(limits: &wgpu::Limits, number: u32, what: &str) -> Result<(), String> {
    let allows = limits.max_storage_buffers_per_shader_stage;
    if allows < number {
        return Err(format!("{what} need {number} storage buffers in a shader, the adapter allows {allows}: run on the CPU"));
    }
    Ok(())
}

pub(crate) fn storage(device: &wgpu::Device, label: &str, data: &[u8], extra: wgpu::BufferUsages) -> wgpu::Buffer {
    // bindings may not be empty
    let padded;
    let contents = if data.len() < 16 {
        padded = [data, &[0u8; 16][..16 - data.len()]].concat();
        &padded[..]
    } else {
        data
    };
    device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST | extra,
    })
}

/// The WGSL kernel with the lattice tables of `cpu`'s velocity set prepended, and what acts on its fluid.
pub(crate) fn shader_source(cpu: &Solver, soa: bool) -> String {
    lattice_header(cpu, soa) + zones::step_source(!cpu.zones.of.is_empty()) + include_str!("cumulant.wgsl") + include_str!("lbm.wgsl")
}

/// The kernels that couple two levels of the same velocity set as `cpu`, `cpu` being one of them; `law`: sides of the domain
/// take the friction of the law of the wall on a level of the run; `steady`: the strain counts by what it has more than its mean.
pub(crate) fn coupling_source(cpu: &Solver, soa: bool, law: bool, steady: bool) -> String {
    lattice_header(cpu, soa) + eddies::refine_source(steady) + zones::refine_source(!cpu.zones.of.is_empty()) + wall_law::refine_source(law) + include_str!("cumulant.wgsl") + include_str!("refine.wgsl")
}

/// The kernel of the forces per named surface (`surface.wgsl`) for a run in single or double precision; `changes`: walls have
/// other velocities in every step, in a run with a start-up ramp of so many of them.
#[doc(hidden)]
pub fn surface_shader_source(double: bool, changes: Option<usize>) -> String {
    format!("alias real = {};\n", if double { "f64" } else { "f32" }) + &wall_law::surface_source(changes) + include_str!("surface.wgsl")
}

/// The lattice tables of `cpu`'s velocity set as WGSL constants (Q, SOA, CUMULANT, CX, CY,
/// CZ, WT, DIR), for any kernel working on its populations.
pub(crate) fn lattice_header(cpu: &Solver, soa: bool) -> String {
    let l = cpu.lat;
    let list = |f: &dyn Fn(usize) -> String| (0..l.q).map(f).collect::<Vec<_>>().join(", ");
    let mut dir = [0usize; 27];
    for i in 0..l.q {
        let c = l.c[i];
        dir[((c[0] + 1) + 3 * (c[1] + 1) + 9 * (c[2] + 1)) as usize] = i;
    }
    let dirs = dir.iter().map(|d| format!("{d}u")).collect::<Vec<_>>().join(", ");
    let q = l.q;
    let double = cpu.precision() == crate::case::Precision::Double;
    format!(
        "alias real = {real};\nconst Q: u32 = {q}u;\nconst SOA: bool = {soa};\nconst CUMULANT: bool = {};\n\
         var<private> CX: array<i32, {q}> = array<i32, {q}>({});\n\
         var<private> CY: array<i32, {q}> = array<i32, {q}>({});\n\
         var<private> CZ: array<i32, {q}> = array<i32, {q}>({});\n\
         var<private> WT: array<real, {q}> = array<real, {q}>({});\n\
         // direction index from (cx+1) + 3 (cy+1) + 9 (cz+1)\n\
         var<private> DIR: array<u32, 27> = array<u32, 27>({dirs});\n\n",
        cpu.collision == crate::solver::Collision::Cumulant,
        list(&|i| l.c[i][0].to_string()),
        list(&|i| l.c[i][1].to_string()),
        list(&|i| l.c[i][2].to_string()),
        if double { list(&|i| format!("{:?}", l.w64[i])) } else { list(&|i| format!("{:?}", l.w[i])) },
        real = if double { "f64" } else { "f32" },
    )
}

impl GpuSolver {
    /// Upload a fully set-up CPU solver to the first available GPU adapter.
    /// The population layout is population-major (SoA) unless the environment variable
    /// `FLUIDCRAFT_GPU_LAYOUT=aos` asks for the CPU's cell-major one.
    pub fn new(cpu: &Solver) -> Result<GpuSolver, String> {
        let aos = std::env::var("FLUIDCRAFT_GPU_LAYOUT").is_ok_and(|v| v.eq_ignore_ascii_case("aos"));
        Self::with_layout(cpu, !aos)
    }

    /// As [`GpuSolver::new`], choosing the memory layout of the populations: `soa` (one array
    /// per direction, what GPUs read fastest) or the CPU's cell-major layout (for benchmarks).
    pub fn with_layout(cpu: &Solver, soa: bool) -> Result<GpuSolver, String> {
        pollster::block_on(Self::new_async(cpu, soa))
    }

    async fn new_async(cpu: &Solver, soa: bool) -> Result<GpuSolver, String> {
        let ctx = GpuContext::new_async().await?;
        GpuSolver::on(&ctx, cpu, soa, &|_| true)
    }

    /// Upload `cpu` to the device of `ctx`; the solvers of several grid levels share one. What its zones do to
    /// the flow is summed over the cells `counted` says yes to.
    pub fn on(ctx: &GpuContext, cpu: &Solver, soa: bool, counted: &dyn Fn(usize) -> bool) -> Result<GpuSolver, String> {
        let (device, queue, limits) = (ctx.device.clone(), ctx.queue.clone(), ctx.limits.clone());
        let adapter_name = ctx.adapter_name.clone();
        let g = cpu.grid;
        let n = g.n();
        let q = cpu.lat.q;
        let double = cpu.precision() == crate::case::Precision::Double;
        if double && !ctx.f64 {
            return Err(format!("{adapter_name} cannot compute in double precision (no 64-bit floats in shaders): run in single precision, or on the CPU"));
        }
        let width = if double { 8 } else { 4 };
        let fbytes = (n * q * width) as u64;
        if fbytes > limits.max_storage_buffer_binding_size.min(limits.max_buffer_size) {
            return Err(format!(
                "grid needs {} MB per population buffer, adapter allows {} MB",
                fbytes >> 20,
                limits.max_storage_buffer_binding_size.min(limits.max_buffer_size) >> 20
            ));
        }

        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("lbm.wgsl"),
            source: wgpu::ShaderSource::Wgsl(shader_source(cpu, soa).into()),
        });
        let pipe = |entry: &str| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(entry),
                layout: None,
                module: &module,
                entry_point: Some(entry),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let main = pipe("step_main");
        let pres = pipe("pressure");
        let tick = pipe("tick");
        let gather = pipe("gather");
        let residual = pipe("residual");

        // ---- data from the CPU solver
        let flags: Vec<u32> = cpu.flags.iter().map(|&f| f as u32).collect();
        let qs: Vec<f32> = cpu.qs.iter().flat_map(|v| v[..q].iter().copied()).collect();
        let uv: Vec<f32> = cpu.uv.iter().flat_map(|a| a[..q].iter().flat_map(|v| v.iter().copied())).collect();
        let pres_list: Vec<u32> = cpu.bcs.iter().flat_map(|b| [b.idx as u32, b.inner as u32]).collect();
        let total_groups = (n as u32).div_ceil(WG);
        let gx = total_groups.min(limits.max_compute_workgroups_per_dimension);
        let gy = total_groups.div_ceil(gx);
        let n_groups = gx * gy;

        let mut sym = 0u32;
        let mut periodic = 0u32;
        for a in 0..3 {
            for s in 0..2 {
                if cpu.faces[a][s] == Face::Symmetry {
                    sym |= 1 << (2 * a + s);
                }
            }
            if cpu.faces[a][0] == Face::Periodic {
                periodic |= 1 << a;
            }
        }
        let r = cpu.relax;
        let misc = (r.les as u32) | ((r.inc as u32) << 1) | ((!cpu.nu_extra.is_empty() as u32) << 2) | ((cpu.moving as u32) << 3) | ((cpu.carries() as u32) << 4) | ((cpu.calm as u32) << 5);
        let head = Params {
            nx: g.nx as u32,
            ny: g.ny as u32,
            nz: g.nz as u32,
            n: n as u32,
            groups_x: gx,
            sym,
            periodic,
            misc,
            n_pres: cpu.bcs.len() as u32,
            ramp_steps: cpu.ramp_steps.min(u32::MAX as usize) as u32,
            p1: 0,
            p2: 0,
        };
        // the last three reals: the point moments are taken about, in cells
        let mr = cpu.moment_ref_cells();
        let params = uniform_bytes(&head, &[r.wp, r.wm, r.tau0, r.cs2, cpu.steady.follows, mr[0], mr[1], mr[2]], double);

        let none = wgpu::BufferUsages::empty();
        let init = uploaded(&cpu.src, n, q, soa);
        let f = [storage(&device, "f_a", &init, none), storage(&device, "f_b", &init, none)];
        drop(init);
        let clock = storage(&device, "clock", bytemuck::cast_slice(&[cpu.time as u32, 0, 0, 0]), none);
        let staging = (0..RING)
            .map(|_| {
                device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("force read-back"),
                    size: n_groups as u64 * (FACC as u64 + 8) * 4,
                    usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                })
            })
            .collect();
        let flags_buf = storage(&device, "flags", bytemuck::cast_slice(&flags), none);
        let bnd_buf = storage(&device, "bnd", bytemuck::cast_slice(&cpu.bnd), none);
        let qs_buf = storage(&device, "qs", bytemuck::cast_slice(&qs), none);
        let uv_buf = storage(&device, "uv", bytemuck::cast_slice(&uv), none);
        // the damping layer's extra viscosity, and after it the mean of the strain, one part of all cells after the other
        let mut of_eddies = cpu.nu_extra.clone();
        if !cpu.steady.strain.is_empty() {
            of_eddies.resize(n, 0.0);
            of_eddies.extend((0..6).flat_map(|part| cpu.steady.strain.iter().map(move |mean| mean[part])));
        }
        let eddies = storage(&device, "eddies", bytemuck::cast_slice(&of_eddies), none);
        drop(of_eddies);
        let facc = storage(&device, "facc", &vec![0u8; n_groups as usize * FACC * 4], none);
        let pres_buf = storage(&device, "pres", bytemuck::cast_slice(&pres_list), none);
        let params_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("params"),
            contents: &params,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });

        let zones = ZoneGpu::new(&device, &limits, &module, cpu, &params_buf, &f, counted)?;

        let gusts = GustGpu::new(&device, cpu, &uv_buf);
        let law = LawGpu::new(&device, cpu, soa, &f, &uv_buf, &clock);
        let of = carried::Of {
            params: params_buf.clone(),
            f: f.clone(),
            flags: flags_buf.clone(),
            bnd: bnd_buf.clone(),
            uv: uv_buf.clone(),
            eddies: eddies.clone(),
            pres: pres_buf.clone(),
            clock: clock.clone(),
            groups: (gx, gy),
        };
        let drawn = carried::draws(&device, cpu, soa, &of);
        if cpu.cargo.now.is_some() {
            enough_buffers(&limits, carried::STEP_BUFFERS, "smoke, gas and heat that the fluid takes along")?;
        }
        let carried = CarriedGpu::new(&device, cpu, soa, of, zones.as_ref(), law.as_ref());
        let means = MeansGpu::new(&device, &limits, cpu, soa, [&params_buf, &flags_buf], &f, zones.as_ref(), carried.as_ref().map(|c| &c.amounts), (gx, gy))?;
        let bg_main = [0usize, 1].map(|c| {
            let mut entries = vec![
                entry(0, &params_buf),
                entry(1, &f[c]),
                entry(2, &f[1 - c]),
                entry(3, &flags_buf),
                entry(4, &bnd_buf),
                entry(5, &qs_buf),
                entry(6, &uv_buf),
                entry(7, &eddies),
                entry(8, &facc),
                entry(10, &clock),
            ];
            entries.extend(zones.iter().flat_map(|z| z.tables(14)));
            device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("main"), layout: &main.get_bind_group_layout(0), entries: &entries })
        });
        let bg_pres = [0usize, 1].map(|c| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("pressure"),
                layout: &pres.get_bind_group_layout(0),
                entries: &[entry(0, &params_buf), entry(2, &f[1 - c]), entry(3, &flags_buf), entry(9, &pres_buf)],
            })
        });

        let racc = storage(&device, "racc", &vec![0u8; n_groups as usize * 32], none);
        let bg_res = [0usize, 1].map(|c| {
            let mut entries = vec![entry(0, &params_buf), entry(1, &f[c]), entry(2, &f[1 - c]), entry(3, &flags_buf), entry(13, &racc)];
            entries.extend(zones.iter().flat_map(|z| z.tables(14)));
            device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("residual"), layout: &residual.get_bind_group_layout(0), entries: &entries })
        });
        let bg_tick = device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("tick"), layout: &tick.get_bind_group_layout(0), entries: &[entry(10, &clock)] });

        // ---- forces per named surface: only when the bodies name surfaces
        let surf = if cpu.surf.links.is_empty() {
            None
        } else {
            let links = cpu.surf.links.clone();
            let nl = links.len() as u64;
            // 12 bytes per link in the table, 8 in the sums and in each read-back buffer
            // (and 16 for the walls' part, where that changes from step to step)
            let cap = limits.max_storage_buffer_binding_size.min(limits.max_buffer_size);
            let each = if law.is_some() { 16 } else { 12 };
            if each * nl > cap || (n as u64) * (q as u64) > u32::MAX as u64 {
                return Err(format!("forces per surface need {} MB for {nl} wall links, adapter allows {} MB", (each * nl) >> 20, cap >> 20));
            }
            // storage index of population i of a cell: at() of lbm.wgsl
            let at = |cell: u32, i: u8| if soa { i as u32 * n as u32 + cell } else { cell * q as u32 + i as u32 };
            const NONE: u32 = u32::MAX;
            let table: Vec<u32> = links
                .iter()
                .flat_map(|l| {
                    // a cell the step skips (the ghost layer of a refined level) exchanges nothing
                    if cpu.flags[l.cell as usize] != FLUID {
                        return [NONE, NONE, 0];
                    }
                    [at(l.cell, l.d), if l.k2 == NO_SECOND { NONE } else { at(l.other, l.k2) }, l.q.to_bits()]
                })
                .collect();
            // exact sizes (not `storage`, which pads): the shader takes the link count from the length of the sums
            let links_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("surface links"), contents: bytemuck::cast_slice(&table), usage: wgpu::BufferUsages::STORAGE });
            let lacc = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("surface sums"),
                size: 8 * nl,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            let staging = (0..RING)
                .map(|_| {
                    device.create_buffer(&wgpu::BufferDescriptor {
                        label: Some("surface read-back"),
                        size: 8 * nl,
                        usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
                        mapped_at_creation: false,
                    })
                })
                .collect();
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
                label: Some("surface.wgsl"),
                source: wgpu::ShaderSource::Wgsl(surface_shader_source(double, law.is_some().then_some(cpu.ramp_steps)).into()),
            });
            let pipe = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("surface_links"),
                layout: None,
                module: &module,
                entry_point: Some("surface_links"),
                compilation_options: Default::default(),
                cache: None,
            });
            let gains = law.is_some().then(|| storage(&device, "walls' part of the links", bytemuck::cast_slice(&wall_law::gains(cpu, &links)), none));
            let bg = [0usize, 1].map(|c| {
                let mut entries = vec![entry(0, &f[c]), entry(1, &links_buf), entry(2, &lacc)];
                entries.extend(gains.iter().flat_map(|g| [entry(3, &uv_buf), entry(4, g), entry(5, &clock)]));
                device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("surface"), layout: &pipe.get_bind_group_layout(0), entries: &entries })
            });
            let push = if cpu.moving && law.is_none() { links.iter().map(|l| cpu.wall_push(l)).collect() } else { vec![] };
            let mapped = (0..RING).map(|_| None).collect();
            Some(SurfGpu { pipe, bg, lacc, staging, mapped, ramps: [0.0; RING], n: nl as u32, links, push, groups: cpu.surf.groups(), grid: g, c: cpu.lat.c, mr })
        };
        Ok(GpuSolver {
            device,
            queue,
            main,
            pres,
            tick,
            gather,
            residual,
            bg_res,
            racc,
            since_res: RESIDUAL_EVERY,
            over: 0,
            bg_main,
            bg_pres,
            bg_tick,
            f,
            flags_buf,
            clock,
            params_buf,
            facc,
            staging,
            pending: Default::default(),
            ready: Default::default(),
            next_slot: 0,
            params: head,
            width,
            groups: (gx, gy),
            n_groups,
            n,
            q,
            soa,
            cur: 0,
            time: cpu.time,
            ramp_steps: cpu.ramp_steps,
            adapter_name,
            surf,
            zones,
            gusts,
            law,
            eddies,
            carried,
            means,
            drawn,
            own: cpu.mouths.clone(),
            mr,
            bnd_buf,
            uv_buf,
        })
    }

    pub(crate) fn encode_steps(&mut self, encoder: &mut wgpu::CommandEncoder, k: usize) {
        for _ in 0..k {
            if let Some(c) = &mut self.carried {
                c.at(&self.device, encoder, self.time);
            }
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("step"), timestamp_writes: None });
                for g in &self.gusts {
                    g.encode(&mut pass);
                }
                if let Some(d) = &self.drawn {
                    d.encode(&mut pass, self.cur);
                }
                if let Some(l) = &self.law {
                    l.encode(&mut pass, self.cur);
                }
                pass.set_pipeline(&self.main);
                pass.set_bind_group(0, &self.bg_main[self.cur], &[]);
                pass.dispatch_workgroups(self.groups.0, self.groups.1, 1);
                if let Some(s) = &self.surf {
                    // the wall links' exchange from the populations step_main just read: nothing in this
                    // pass writes f[cur]
                    pass.set_pipeline(&s.pipe);
                    pass.set_bind_group(0, &s.bg[self.cur], &[]);
                    let groups = s.n.div_ceil(64);
                    pass.dispatch_workgroups(groups.min(65535), groups.div_ceil(65535), 1);
                }
                if self.params.n_pres > 0 {
                    pass.set_pipeline(&self.pres);
                    pass.set_bind_group(0, &self.bg_pres[self.cur], &[]);
                    pass.dispatch_workgroups(self.params.n_pres.div_ceil(64), 1, 1);
                }
                if let Some(c) = &self.carried {
                    c.encode(&mut pass, self.cur);
                }
                if let Some(l) = &self.law {
                    l.give(&mut pass, self.cur);
                }
                // the ramp reads the step counter; after the ramp it is no longer needed
                if self.time < self.ramp_steps {
                    pass.set_pipeline(&self.tick);
                    pass.set_bind_group(0, &self.bg_tick, &[]);
                    pass.dispatch_workgroups(1, 1, 1);
                }
            }
            self.cur = 1 - self.cur;
            self.time += 1;
        }
    }

    /// Whether the run looks at the flow after `step` steps, for its mean.
    pub(crate) fn looks_after(&self, step: usize) -> bool {
        self.means.as_ref().is_some_and(|m| m.when().after(step))
    }

    /// Do that, after the step `step` of the coarsest grid.
    pub(crate) fn encode_look(&mut self, encoder: &mut wgpu::CommandEncoder, step: usize) {
        if let Some(m) = &mut self.means {
            m.encode(encoder, self.cur, step);
        }
    }

    /// How many times as much work a step is as one of the fluid alone. What the fluid carries goes along every link too: with
    /// one thing a step takes 3.7 times as long, and with four 6.3 times.
    pub(crate) fn effort(&self) -> usize {
        self.carried.as_ref().map_or(1, |c| 3 + c.things())
    }

    /// Queue `k` time steps on the GPU without waiting for them. Their force sum is read back
    /// later by [`GpuSolver::collect`]; at most [`RING`] chunks are in flight, so this waits
    /// for the oldest one only when the queue is full. The GPU never idles between chunks.
    pub fn submit(&mut self, k: usize) {
        self.submit_picking(k, None, true);
    }

    /// As [`GpuSolver::submit`], and copy the populations of `cells` at the end of the chunk
    /// (a picture plane, say). They come back with the chunk's [`Chunk`], so pictures are as
    /// asynchronous as the forces and show exactly the chunk's last step. The sums of a chunk that
    /// is not `whole` go on in the next one ([`crate::sim::Sim::submit_picking`]).
    pub fn submit_picking(&mut self, k: usize, cells: Option<&[u32]>, whole: bool) {
        if k == 0 {
            return;
        }
        if self.pending.len() == RING {
            let r = self.finish_oldest();
            self.ready.push_back(r);
        }
        let ramps = self.ramps(self.over, k);
        let squares = self.squares(self.over, k);
        let mut left = k;
        while left > 0 {
            // short submissions, so that others get to the device in between
            let batch = left.min(steps_at_a_time(self.n, self.effort()));
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("steps") });
            for _ in 0..batch {
                self.encode_steps(&mut encoder, 1);
                if self.looks_after(self.time) {
                    self.encode_look(&mut encoder, self.time);
                }
            }
            left -= batch;
            if left > 0 {
                self.queue.submit(Some(encoder.finish()));
                continue;
            }
            // the force sum goes to a read-back slot; the accumulator starts again after a whole chunk
            let slot = self.next_slot;
            self.next_slot = (slot + 1) % RING;
            let bytes = self.n_groups as u64 * FACC as u64 * 4;
            encoder.copy_buffer_to_buffer(&self.facc, 0, &self.staging[slot], 0, bytes);
            if whole {
                encoder.clear_buffer(&self.facc, 0, None);
            }
            self.encode_surface_copy(&mut encoder, slot, whole);
            if let Some(z) = &self.zones {
                z.encode(&mut encoder, self.cur, slot);
            }
            self.over += k;
            let over = if whole { std::mem::take(&mut self.over) } else { self.over };
            self.since_res += k;
            let residual = whole && self.since_res >= RESIDUAL_EVERY;
            if residual {
                self.since_res = 0;
                {
                    let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("residual"), timestamp_writes: None });
                    pass.set_pipeline(&self.residual);
                    pass.set_bind_group(0, &self.bg_res[self.cur], &[]);
                    pass.dispatch_workgroups(self.groups.0, self.groups.1, 1);
                }
                encoder.copy_buffer_to_buffer(&self.racc, 0, &self.staging[slot], bytes, self.n_groups as u64 * 32);
            }
            let pick = cells.filter(|c| !c.is_empty()).map(|c| (c.to_vec(), self.encode_gather(&mut encoder, c)));
            let index = self.queue.submit(Some(encoder.finish()));
            let (tx, rx) = mpsc::channel();
            self.staging[slot].slice(..).map_async(wgpu::MapMode::Read, move |r| {
                let _ = tx.send(r);
            });
            self.map_surface(slot, ramps);
            if let Some(z) = &mut self.zones {
                z.map(slot);
            }
            let pick = pick.map(|(cells, buf)| {
                let (tx, rx) = mpsc::channel();
                buf.slice(..).map_async(wgpu::MapMode::Read, move |r| {
                    let _ = tx.send(r);
                });
                PendingPick { cells, buf, mapped: rx }
            });
            self.pending.push_back(Pending { index, slot, steps: k, over, squares, whole, mapped: rx, pick, residual });
        }
    }

    /// Chunks submitted but not yet collected.
    pub fn in_flight(&self) -> usize {
        self.pending.len() + self.ready.len()
    }

    /// Encode a copy of the current populations of `cells`, of what their fluid carries and, where it is asked for, of what they are in the
    /// mean over time, into a new read-back buffer.
    pub(crate) fn encode_gather(&self, encoder: &mut wgpu::CommandEncoder, cells: &[u32]) -> wgpu::Buffer {
        let bytes = (cells.len() * self.q * 4) as u64;
        let amounts = (cells.len() * self.carried.as_ref().map_or(0, CarriedGpu::things) * 4) as u64;
        let list = storage(&self.device, "cells", bytemuck::cast_slice(cells), wgpu::BufferUsages::empty());
        let picked = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("picked"),
            size: bytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let out = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("picked read-back"),
            size: bytes + amounts + self.means.as_ref().map_or(0, |m| m.telling(cells.len())),
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bg = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("gather"),
            layout: &self.gather.get_bind_group_layout(0),
            entries: &[entry(0, &self.params_buf), entry(1, &self.f[self.cur]), entry(11, &list), entry(12, &picked)],
        });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("gather"), timestamp_writes: None });
            pass.set_pipeline(&self.gather);
            pass.set_bind_group(0, &bg, &[]);
            let groups = (cells.len() as u32).div_ceil(64);
            pass.dispatch_workgroups(groups.min(65535), groups.div_ceil(65535), 1);
        }
        encoder.copy_buffer_to_buffer(&picked, 0, &out, 0, bytes);
        if let Some(c) = &self.carried {
            c.encode_tell(&self.device, encoder, (&list, cells.len()), self.cur, (&out, bytes));
        }
        if let Some(m) = &self.means {
            m.encode_tell(&self.device, encoder, (&list, cells.len()), (&out, bytes + amounts));
        }
        out
    }

    fn finish_oldest(&mut self) -> Chunk {
        let p = self.pending.pop_front().expect("a pending chunk");
        let _ = self.device.poll(wgpu::PollType::Wait { submission_index: Some(p.index), timeout: None });
        p.mapped.recv().expect("map callback").expect("map failed");
        let buf = &self.staging[p.slot];
        let (mut f, mut t);
        let mut residual = None;
        {
            let view = buf.slice(..).get_mapped_range().expect("mapped range");
            let v: &[f32] = bytemuck::cast_slice(&view);
            (f, t) = force_sums(v, self.n_groups as usize);
            let res = &v[self.n_groups as usize * FACC..];
            if p.residual {
                let mut sum = [0f64; 5];
                for g in res.chunks_exact(8) {
                    for k in 0..5 {
                        sum[k] += g[k] as f64;
                    }
                }
                residual = Some(Residuals::from_sums(sum));
            }
        }
        buf.unmap();
        let mut surf = self.read_surface(p.slot, &mut f, &mut t);
        self.less_own(p.squares, &mut f, &mut t, &mut surf);
        let zones = self.zones.as_mut().map_or_else(Vec::new, |z| z.read(p.slot));
        let picked = p.pick.map(|k| {
            k.mapped.recv().expect("map callback").expect("map failed");
            let v: Vec<f32> = bytemuck::cast_slice(&k.buf.slice(..).get_mapped_range().expect("mapped range")).to_vec();
            k.buf.unmap();
            (k.cells, v)
        });
        Chunk { force: f, torque: t, steps: p.steps, over: p.over, whole: p.whole, picked, residual, surf, zones }
    }

    /// Take over what `cpu`'s zones do after their disks' loads changed ([`crate::refine::Refined::set_disk_loads`]):
    /// steps submitted from now on read it.
    pub(crate) fn set_laws(&self, cpu: &Solver) {
        if let Some(z) = &self.zones {
            z.set_laws(&self.queue, cpu);
        }
    }

    /// At the end of a chunk: copy the per-link sums to the read-back buffer of the chunk's `slot` and,
    /// after a `whole` one, start them again, as the force sums are. Nothing without named surfaces.
    pub(crate) fn encode_surface_copy(&self, encoder: &mut wgpu::CommandEncoder, slot: usize, whole: bool) {
        if let Some(s) = &self.surf {
            encoder.copy_buffer_to_buffer(&s.lacc, 0, &s.staging[slot], 0, 8 * s.n as u64);
            if whole {
                encoder.clear_buffer(&s.lacc, 0, None);
            }
        }
        if let Some(l) = &self.law {
            l.encode_copy(encoder, slot, whole);
        }
    }

    /// The next `k` steps and the `before` ones that their sums go on from, each counted as much as the velocities at the
    /// boundaries have come up in it.
    pub(crate) fn ramps(&self, before: usize, k: usize) -> f64 {
        let (from, steps) = (self.time - before, before + k);
        if from >= self.ramp_steps {
            return steps as f64;
        }
        (1..=steps).map(|i| f64::from(ramp(from + i, self.ramp_steps))).sum()
    }

    /// The squares of those: as much as what comes out of the mouths in walls brings of its own in all these steps, over what it
    /// does in a step at full speed.
    pub(crate) fn squares(&self, before: usize, k: usize) -> f64 {
        let (from, steps) = (self.time - before, before + k);
        if from >= self.ramp_steps {
            return steps as f64;
        }
        (1..=steps).map(|i| f64::from(ramp(from + i, self.ramp_steps)).powi(2)).sum()
    }

    /// Take what the fluid that comes out of the mouths brings of its own out of a chunk's force on the bodies, its moment and the
    /// loads of the surfaces. `squares` is [`GpuSolver::squares`] of the steps they are over.
    pub(crate) fn less_own(&self, squares: f64, force: &mut [f64; 3], torque: &mut [f64; 3], surf: &mut [[f64; 6]]) {
        less_own(&self.own, squares, self.mr, force, torque, surf);
    }

    /// After the chunk was submitted: ask for its per-link sums in `slot`. The steps they are over are `ramps` ([`GpuSolver::ramps`]).
    pub(crate) fn map_surface(&mut self, slot: usize, ramps: f64) {
        if let Some(s) = &mut self.surf {
            s.ramps[slot] = ramps;
            let (tx, rx) = mpsc::channel();
            s.staging[slot].slice(..).map_async(wgpu::MapMode::Read, move |r| {
                let _ = tx.send(r);
            });
            s.mapped[slot] = Some(rx);
        }
        if let Some(l) = &mut self.law {
            l.map(slot);
        }
    }

    /// The rows of [`Chunk::surf`] of the chunk in `slot`, once its submission was waited for. Empty without
    /// named surfaces. What the walls take besides what goes through their links (the law of the wall) is added to these,
    /// and to the force on the measured bodies and its moment.
    pub(crate) fn read_surface(&mut self, slot: usize, force: &mut [f64; 3], torque: &mut [f64; 3]) -> Vec<[f64; 6]> {
        let mut rows = self.read_links(slot);
        if let Some(taken) = self.law.as_mut().and_then(|l| l.read(slot)) {
            let (whole, each) = taken.split_last().expect("a row for the bodies");
            for a in 0..3 {
                force[a] += whole[a];
                torque[a] += whole[3 + a];
            }
            rows.iter_mut().zip(each).for_each(|(row, more)| row.iter_mut().zip(more).for_each(|(r, m)| *r += m));
        }
        rows
    }

    fn read_links(&mut self, slot: usize) -> Vec<[f64; 6]> {
        let Some(s) = &mut self.surf else { return vec![] };
        let Some(rx) = s.mapped[slot].take() else { return vec![] };
        rx.recv().expect("map callback").expect("map failed");
        let out = {
            let view = s.staging[slot].slice(..).get_mapped_range().expect("mapped range");
            let v: &[f32] = bytemuck::cast_slice(&view);
            let push = |k: usize| s.push.get(k).map_or(0.0, |p| s.ramps[slot] * p);
            regroup(&s.links, s.groups, &s.grid, s.c, s.mr, |k, _| v[2 * k] as f64 - v[2 * k + 1] as f64 + push(k))
        };
        s.staging[slot].unmap();
        out
    }

    /// The force sum and step count of the oldest chunk not yet collected, waiting for the
    /// GPU to finish it. `None` when nothing is in flight.
    pub fn collect(&mut self) -> Option<Chunk> {
        if let Some(r) = self.ready.pop_front() {
            return Some(r);
        }
        if self.pending.is_empty() {
            return None;
        }
        Some(self.finish_oldest())
    }

    /// Advance `k` time steps (queued; see [`GpuSolver::submit`]).
    pub fn step_n(&mut self, k: usize) {
        self.submit(k);
    }

    pub fn step(&mut self) {
        self.step_n(1);
    }

    fn read(&self, buf: &wgpu::Buffer, bytes: u64) -> Vec<u8> {
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("staging"),
            size: bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("read") });
        encoder.copy_buffer_to_buffer(buf, 0, &staging, 0, bytes);
        let index = self.queue.submit(Some(encoder.finish()));
        let (tx, rx) = mpsc::channel();
        staging.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        let _ = self.device.poll(wgpu::PollType::Wait { submission_index: Some(index), timeout: None });
        rx.recv().expect("map callback").expect("map failed");
        let out = staging.slice(..).get_mapped_range().expect("mapped range").to_vec();
        staging.unmap();
        out
    }

    /// Sum of the body force over all steps since the last call, and the number of steps.
    /// Waits for everything queued.
    pub fn take_force(&mut self) -> ([f64; 3], usize) {
        let (mut f, mut steps) = ([0f64; 3], 0);
        while let Some(c) = self.collect() {
            for a in 0..3 {
                f[a] += c.force[a];
            }
            steps += c.steps;
        }
        (f, steps)
    }

    /// Copy the current populations into the CPU solver (for images, VTK, sampling).
    pub fn download(&self, cpu: &mut Solver) {
        let raw = self.read(&self.f[self.cur], (self.n * self.q * self.width) as u64);
        downloaded(&raw, &mut cpu.src, self.n, self.q, self.soa);
        if let Some(c) = self.carried.as_ref().filter(|c| c.things() > 0) {
            c.download(cpu, &self.read(&c.amounts[self.cur], (self.n * c.things() * self.width) as u64));
        }
        if !cpu.steady.strain.is_empty() {
            let raw = self.read(&self.eddies, self.eddies.size());
            let means: &[f32] = &bytemuck::cast_slice(&raw)[self.n..];
            cpu.steady.strain.iter_mut().enumerate().for_each(|(cell, mean)| *mean = std::array::from_fn(|part| means[part * self.n + cell]));
        }
        if let Some(law) = &self.law {
            LawGpu::bring_back(bytemuck::cast_slice(&self.read(&law.now, law.now.size())), cpu);
        }
        if let Some(m) = &self.means {
            m.download(cpu, |buf, bytes| self.read(buf, bytes));
        }
        cpu.time = self.time;
    }

    /// Copy the current populations of only the given cells into the CPU solver, e.g. one
    /// picture plane: a few MB instead of the whole field. Other cells keep stale values.
    pub fn download_cells(&self, cpu: &mut Solver, cells: &[u32]) {
        if cells.is_empty() {
            return;
        }
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("gather") });
        let out = self.encode_gather(&mut encoder, cells);
        let index = self.queue.submit(Some(encoder.finish()));
        let (tx, rx) = mpsc::channel();
        out.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        let _ = self.device.poll(wgpu::PollType::Wait { submission_index: Some(index), timeout: None });
        rx.recv().expect("map callback").expect("map failed");
        let v: Vec<f32> = bytemuck::cast_slice(&out.slice(..).get_mapped_range().expect("mapped range")).to_vec();
        out.unmap();
        scatter(cpu, cells, &v);
    }
}

/// Write picked cell populations (cell-major) into the CPU solver, after them what the fluid carries there, and after that what it is in the
/// mean over time ([`MeansGpu::encode_tell`]).
pub fn scatter(cpu: &mut Solver, cells: &[u32], v: &[f32]) {
    let (q, things) = (cpu.lat.q, cpu.cargo.what.len());
    let (v, rest) = v.split_at(cells.len() * q);
    // (a run that only lets fluid out has room for one thing on the card: CarriedGpu::things)
    let (amounts, means) = rest.split_at(cells.len() * cpu.cargo.now.as_ref().map_or(0, |_| things.max(1)));
    if let Some((looks, numbers)) = means.split_last() {
        cpu.told_means(cells, looks.to_bits().into(), numbers);
    }
    if let Some(now) = cpu.cargo.now.as_mut().filter(|_| things > 0) {
        for (cell, has) in cells.iter().zip(amounts.chunks_exact(things)) {
            now.set_cell(*cell as usize, things, &has.iter().map(|v| f64::from(*v)).collect::<Vec<f64>>());
        }
    }
    // picked populations come back in single precision (they feed pictures and probes)
    let mut t = [0f64; crate::lattice::QMAX];
    for (k, &c) in cells.iter().enumerate() {
        let c = c as usize;
        match &mut cpu.src {
            Pops::Single(src) => src[c * q..(c + 1) * q].copy_from_slice(&v[k * q..(k + 1) * q]),
            Pops::Double(_) => {
                for i in 0..q {
                    t[i] = v[k * q + i] as f64;
                }
                cpu.src.set_cell(c, q, &t[..q]);
            }
        }
    }
}

/// The `q` populations of `n` cells, or as many other values of each, as the kernels have them.
fn uploaded(p: &Pops, n: usize, q: usize, soa: bool) -> Vec<u8> {
    match p {
        Pops::Single(v) => bytemuck::cast_slice(&if soa { to_soa(v, n, q) } else { v.clone() }).to_vec(),
        Pops::Double(v) => bytemuck::cast_slice(&if soa { to_soa(v, n, q) } else { v.clone() }).to_vec(),
    }
}

/// And back again, from the bytes `raw`.
fn downloaded(raw: &[u8], p: &mut Pops, n: usize, q: usize, soa: bool) {
    match p {
        Pops::Single(dst) if soa => from_soa(bytemuck::cast_slice(raw), dst, n, q),
        Pops::Single(dst) => dst.copy_from_slice(bytemuck::cast_slice(raw)),
        Pops::Double(dst) if soa => from_soa(bytemuck::cast_slice(raw), dst, n, q),
        Pops::Double(dst) => dst.copy_from_slice(bytemuck::cast_slice(raw)),
    }
}

/// Cell-major (CPU) populations to population-major (GPU).
fn to_soa<T: Copy + Default + Send + Sync>(src: &[T], n: usize, q: usize) -> Vec<T> {
    use rayon::prelude::*;
    let mut out = vec![T::default(); n * q];
    out.par_chunks_mut(n).enumerate().for_each(|(i, row)| {
        for (c, v) in row.iter_mut().enumerate() {
            *v = src[c * q + i];
        }
    });
    out
}

/// Population-major (GPU) populations back to cell-major (CPU).
fn from_soa<T: Copy + Send + Sync>(src: &[T], dst: &mut [T], n: usize, q: usize) {
    use rayon::prelude::*;
    dst.par_chunks_mut(q).enumerate().for_each(|(c, cell)| {
        for (i, v) in cell.iter_mut().enumerate() {
            *v = src[i * n + c];
        }
    });
}

/// What the first GPU adapter offers, without setting up a solver: for preflight checks.
#[derive(Clone, Debug)]
pub struct AdapterProbe {
    /// e.g. "NVIDIA GeForce RTX 3060 (Vulkan, DiscreteGpu)".
    pub name: String,
    /// Largest storage buffer the solver can bind, bytes.
    pub max_buffer: u64,
    /// A software rasteriser (e.g. lavapipe) or a CPU device: no faster than the CPU solver.
    pub software: bool,
    /// An integrated GPU (shares memory with the CPU).
    pub integrated: bool,
    /// The adapter computes in 64-bit floats in shaders (SHADER_F64): double precision runs.
    pub f64: bool,
}

/// Look for the adapter [`GpuSolver::new`] would pick.
pub fn probe_adapter() -> Result<AdapterProbe, String> {
    pollster::block_on(async {
        let adapter = shared_instance()
            .request_adapter(&wgpu::RequestAdapterOptions {
                power_preference: wgpu::PowerPreference::HighPerformance,
                force_fallback_adapter: false,
                compatible_surface: None,
                apply_limit_buckets: false,
            })
            .await
            .map_err(|e| format!("no GPU adapter: {e}"))?;
        let info = adapter.get_info();
        let limits = adapter.limits();
        Ok(AdapterProbe {
            name: format!("{} ({:?}, {:?})", info.name, info.backend, info.device_type),
            max_buffer: limits.max_storage_buffer_binding_size.min(limits.max_buffer_size),
            software: info.device_type == wgpu::DeviceType::Cpu,
            integrated: info.device_type == wgpu::DeviceType::IntegratedGpu,
            f64: adapter.features().contains(wgpu::Features::SHADER_F64),
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Whether the compiler of DirectX 12 can reach every place that `src` writes to. It takes no write to a component of a vector, or
    /// into an array within a struct, at a place that it does not know when it compiles: it has the whole loop round it unrolled, and
    /// gives up where it cannot tell how long that is. (Vulkan and Metal take them all, so no other test here shows it.)
    fn in_reach_of_directx(src: &str, what: &str) {
        use wgpu::naga::valid::{Capabilities, FunctionInfo, ValidationFlags, Validator};
        use wgpu::naga::{AddressSpace, Block, Expression, Function, Handle, Module, Statement, TypeInner};
        let module = wgpu::naga::front::wgsl::parse_str(src).unwrap_or_else(|e| panic!("{what}: {}", e.emit_to_string(src)));
        let info = Validator::new(ValidationFlags::all(), Capabilities::all()).validate(&module).unwrap();
        fn holds(m: &Module, i: &FunctionInfo, at: Handle<Expression>) -> Option<TypeInner> {
            match i[at].ty.inner_with(&m.types) {
                TypeInner::Pointer { space: AddressSpace::Storage { .. }, .. } => None,
                TypeInner::Pointer { base, .. } => Some(m.types[*base].inner.clone()),
                _ => None,
            }
        }
        fn look(m: &Module, f: &Function, i: &FunctionInfo, block: &Block, out: &mut Vec<String>) {
            for s in block.iter() {
                match s {
                    Statement::Block(b) => look(m, f, i, b, out),
                    Statement::If { accept, reject, .. } => [accept, reject].into_iter().for_each(|b| look(m, f, i, b, out)),
                    Statement::Switch { cases, .. } => cases.iter().for_each(|c| look(m, f, i, &c.body, out)),
                    Statement::Loop { body, continuing, .. } => [body, continuing].into_iter().for_each(|b| look(m, f, i, b, out)),
                    Statement::Store { pointer, .. } => {
                        let (mut at, mut picked) = (*pointer, false);
                        loop {
                            at = match f.expressions[at] {
                                Expression::Access { base, .. } => {
                                    let vector = matches!(holds(m, i, base), Some(TypeInner::Vector { .. } | TypeInner::Matrix { .. }));
                                    if vector {
                                        out.push(format!("a component of a vector in {:?}", f.name));
                                    }
                                    picked = true;
                                    base
                                }
                                Expression::AccessIndex { base, .. } => {
                                    if picked && matches!(holds(m, i, base), Some(TypeInner::Struct { .. })) {
                                        out.push(format!("a place in an array within a struct in {:?}", f.name));
                                    }
                                    base
                                }
                                _ => break,
                            }
                        }
                    }
                    _ => {}
                }
            }
        }
        let mut out = vec![];
        module.functions.iter().for_each(|(h, f)| look(&module, f, &info[h], &f.body, &mut out));
        module.entry_points.iter().enumerate().for_each(|(k, e)| look(&module, &e.function, info.get_entry_point(k), &e.function.body, &mut out));
        assert!(out.is_empty(), "{what}: writes that DirectX 12 does not take: {out:?}");
    }

    /// Whether `src` is valid WGSL with the entry point `entry` (checked without a GPU).
    fn validates(src: &str, entry: &str, what: &str) {
        use wgpu::naga::valid::{Capabilities, ValidationFlags, Validator};
        let module = wgpu::naga::front::wgsl::parse_str(src).unwrap_or_else(|e| panic!("{what}: {}", e.emit_to_string(src)));
        assert!(module.entry_points.iter().any(|e| e.name == entry), "{what} has no {entry}");
        if let Err(e) = Validator::new(ValidationFlags::all(), Capabilities::all()).validate(&module) {
            panic!("{what}: {e:?}");
        }
    }

    /// A small grid goes to the device 200 steps at a time, a large one step by step, and fewer steps where each is more work.
    #[test]
    fn a_submission_is_as_short_as_the_grid_is_large() {
        for (cells, steps) in [(0, 200), (10_000, 200), (250_000, 200), (1_000_000, 50), (20_000_000, 2), (50_000_000, 1), (400_000_000, 1)] {
            assert_eq!(steps_at_a_time(cells, 1), steps, "{cells} cells");
        }
        for (cells, effort, steps) in [(10_000, 4, 50), (10_000, 7, 28), (1_000_000, 4, 12), (20_000_000, 4, 1)] {
            assert_eq!(steps_at_a_time(cells, effort), steps, "{cells} cells, {effort} times the work");
        }
    }

    /// `surface.wgsl` is valid WGSL in both precisions (a device compiles it only for a run that names
    /// surfaces).
    #[test]
    fn surface_shader_validates() {
        for double in [false, true] {
            for changes in [None, Some(0), Some(300)] {
                validates(&surface_shader_source(double, changes), "surface_links", &format!("double {double}, walls that change {changes:?}"));
            }
        }
    }

    /// A few cells of fluid.
    fn tiny(collision: crate::solver::Collision, precision: crate::case::Precision) -> Solver {
        Solver::new(crate::solver::Setup {
            grid: crate::geometry::Grid::new([4; 3], [0.0; 3], 1.0),
            collision,
            faces: [[Face::Periodic; 2]; 3],
            nu: 0.1,
            smagorinsky: None,
            obstacles: vec![],
            velocity: Box::new(|_| [0.0; 3]),
            ramp_steps: 0,
            incompressible: collision == crate::solver::Collision::Trt,
            sponge: None,
            precision,
        })
    }

    /// The step and the coupling of grid levels are valid WGSL with and without something that acts on the
    /// fluid and walls that take the friction of the law of the wall, on both velocity sets and in both precisions.
    #[test]
    fn zone_shaders_validate() {
        use crate::case::Precision;
        use crate::solver::{Act, Action, Collision, ForceZone};
        for collision in [Collision::Trt, Collision::Cumulant] {
            for precision in [Precision::Single, Precision::Double] {
                for zones in [false, true] {
                    let mut s = tiny(collision, precision);
                    if zones {
                        let shape = fluidcraft_case::setup::ZoneShape::Box { min: [0.0; 3], max: [2.0; 3] };
                        s.set_zones(vec![ForceZone { name: "Zone".into(), shape, action: Action::Law(Box::new(|_, _| Act::even(0.1, 1.0))), through: true }]);
                    }
                    let what = format!("{collision:?}, {precision:?}, zones {zones}");
                    let step = shader_source(&s, true);
                    validates(&step, "step_main", &what);
                    if zones {
                        validates(&step, "zone_sums", &what);
                    }
                    for law in [false, true] {
                        for steady in [false, true] {
                            validates(&coupling_source(&s, true, law, steady), "restrict_down", &format!("{what}, walls with the law {law}, means of the strain {steady}"));
                        }
                    }
                    if !zones {
                        wall_law::PASSES.iter().chain([&wall_law::GIVE]).for_each(|pass| validates(&wall_law::source(&s, true), pass, &what));
                    }
                }
            }
        }
    }

    /// So is the look at the flow for its means, with zones in it and without, and with things that the fluid carries.
    #[test]
    fn the_shaders_of_the_means_validate() {
        use crate::case::Precision;
        use crate::solver::{Act, Action, Carried, Collision, ForceZone};
        for collision in [Collision::Trt, Collision::Cumulant] {
            for (precision, soa) in [(Precision::Single, true), (Precision::Double, false)] {
                for (zones, things) in [(false, 0), (true, 2)] {
                    let mut s = tiny(collision, precision);
                    s.set_carried(vec![Carried { still: 0.1, ..Default::default() }; things], vec![], vec![]);
                    if zones {
                        let shape = fluidcraft_case::setup::ZoneShape::Box { min: [0.0; 3], max: [2.0; 3] };
                        s.set_zones(vec![ForceZone { name: "Zone".into(), shape, action: Action::Law(Box::new(|_, _| Act::even(0.1, 1.0))), through: true }]);
                    }
                    ["count", "look", "tell"].iter().for_each(|pass| validates(&means::source(&s, soa), pass, &format!("{collision:?}, {precision:?}, zones {zones}, {things} things")));
                }
            }
        }
    }

    /// So are the passes that take along what the fluid carries, on one grid and between two.
    #[test]
    fn the_shaders_of_what_the_fluid_carries_validate() {
        use crate::case::Precision;
        use crate::solver::{Carried, Collision};
        let passes = ["draw", "let_out", "stir", "carry", "give_out", "hold", "open", "lift", "tell", "toll_theirs", "toll_own"];
        let levels = ["look_first", "look_last", "fill", "sum_up", "reckon", "settle"];
        for collision in [Collision::Trt, Collision::Cumulant] {
            for precision in [Precision::Single, Precision::Double] {
                for things in [0, 1, 3] {
                    let mut s = tiny(collision, precision);
                    s.set_carried(vec![Carried { still: 0.1, ..Default::default() }; things], vec![], vec![]);
                    for soa in [false, true] {
                        let what = format!("{collision:?}, {precision:?}, {things} things, by thing {soa}");
                        passes.iter().chain(&levels).for_each(|pass| validates(&carried::source(&s, soa), pass, &what));
                        validates(&wall_law::carrying(&s, soa), "bring", &what);
                        in_reach_of_directx(&carried::source(&s, soa), &what);
                        in_reach_of_directx(&wall_law::carrying(&s, soa), &what);
                    }
                }
            }
        }
    }
}
