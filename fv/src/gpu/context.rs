//! The GPU device: an environment-driven wgpu instance, one adapter, one device and queue.

use std::cell::Cell;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};
use std::time::Instant;

/// Arithmetic of the kernels: all vectors, matrix values and scalars on the device are 32- or
/// 64-bit floats. (Indices are always 32-bit.)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Precision {
    F32,
    F64,
}

impl Precision {
    /// Bytes of one number.
    pub fn bytes(self) -> usize {
        match self {
            Precision::F32 => 4,
            Precision::F64 => 8,
        }
    }

    /// How far apart its numbers lie at one.
    pub fn rounding(self) -> f64 {
        match self {
            Precision::F32 => f32::EPSILON as f64,
            Precision::F64 => f64::EPSILON,
        }
    }

    /// The WGSL type behind `alias real`.
    pub fn wgsl(self) -> &'static str {
        match self {
            Precision::F32 => "f32",
            Precision::F64 => "f64",
        }
    }
}

/// What the host did to the device: the counts that decide latency on a discrete GPU (every
/// submission, wait for a read-back and compute pass boundary costs a driver round trip, however
/// little the kernels do). Kept per thread, so that tests running side by side do not see each
/// other's: read them with [`stats`], reset with [`reset_stats`], subtract with
/// [`GpuStats::since`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GpuStats {
    /// Times that work was sent to the device. A long block of iterations leaves in several packets, one after the
    /// other without a wait, and counts as one ([`GpuStats::packets`]).
    pub submits: u64,
    /// Calls of `Queue::submit`.
    pub packets: u64,
    /// Blocking waits of the host for the device (a map and a poll: one per read-back, however many
    /// buffers it reads).
    pub readbacks: u64,
    /// Compute passes begun.
    pub passes: u64,
    /// Compute dispatches encoded (kernel launches, counted when a list of them is encoded).
    pub dispatches: u64,
    /// Calls of `Queue::write_buffer` (host data staged for the next submission).
    pub writes: u64,
}

impl GpuStats {
    /// What happened since `earlier` (a value of [`stats`] read before).
    pub fn since(self, earlier: GpuStats) -> GpuStats {
        GpuStats {
            submits: self.submits - earlier.submits,
            packets: self.packets - earlier.packets,
            readbacks: self.readbacks - earlier.readbacks,
            passes: self.passes - earlier.passes,
            dispatches: self.dispatches - earlier.dispatches,
            writes: self.writes - earlier.writes,
        }
    }
}

impl std::fmt::Display for GpuStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} submits in {} packets, {} read-backs, {} passes, {} dispatches, {} writes",
            self.submits, self.packets, self.readbacks, self.passes, self.dispatches, self.writes
        )
    }
}

thread_local! {
    static STATS: Cell<GpuStats> = const { Cell::new(GpuStats { submits: 0, packets: 0, readbacks: 0, passes: 0, dispatches: 0, writes: 0 }) };
}

fn note(f: impl FnOnce(&mut GpuStats)) {
    STATS.with(|c| {
        let mut s = c.get();
        f(&mut s);
        c.set(s);
    });
}

/// The calling thread's counters of what it has asked of the device (see [`GpuStats`]).
pub fn stats() -> GpuStats {
    STATS.with(|c| c.get())
}

/// Set the calling thread's counters to zero.
pub fn reset_stats() {
    STATS.with(|c| c.set(GpuStats::default()));
}

pub(crate) fn note_dispatches(n: usize) {
    note(|s| s.dispatches += n as u64);
}

/// How long one submission should keep the device busy at the most, in seconds ([`GpuContext::longest_packet`]).
///
/// The desktop and the other programs on the machine use the same device, and get to it for certain only between two
/// submissions. Windows takes a device that has been at one of them for two seconds to be stuck, and starts it
/// anew: the screen goes black and the run is lost. This much still leaves the desktop some forty looks at the
/// device a second. A submission costs the host some 50 microseconds, which is nothing beside it.
pub const LONGEST_PACKET: f64 = 0.025;

/// One instance for the life of the process: an instance dropped while another thread opens an
/// adapter has crashed some drivers, and a `static` is never dropped. The instance is made from the
/// environment (`WGPU_BACKEND`, `WGPU_ADAPTER_NAME`, `WGPU_POWER_PREF`, ...), so a software Vulkan
/// device can be picked with `WGPU_BACKEND=vulkan`.
pub fn shared_instance() -> &'static wgpu::Instance {
    static INSTANCE: OnceLock<wgpu::Instance> = OnceLock::new();
    INSTANCE.get_or_init(|| wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle_from_env()))
}

/// A device and its queue, with what the kernels need to know about them.
pub struct GpuContext {
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    /// The adapter's limits (the device is opened with all of them).
    pub limits: wgpu::Limits,
    pub adapter_name: String,
    pub backend: wgpu::Backend,
    /// The device computes in 64-bit floats in shaders (`SHADER_F64`): [`Precision::F64`] runs here.
    pub f64: bool,
    /// The device was opened with `TIMESTAMP_QUERY` (only by [`GpuContext::new_profiling`]): a compute pass can
    /// be timed on the GPU's own clock (see the `prof` module).
    pub timestamps: bool,
    /// The bits of [`GpuContext::longest_packet`].
    longest_packet: AtomicU64,
}

impl GpuContext {
    /// Open the adapter the environment asks for (high-performance by default), with `SHADER_F64`
    /// when it has it and all the adapter's limits. An error says why there is no device.
    pub fn new() -> Result<GpuContext, String> {
        pollster::block_on(Self::open(false))
    }

    /// [`GpuContext::new`] with `TIMESTAMP_QUERY` as well when the adapter has it (the per-kernel profile of
    /// the `prof` module times compute passes on the GPU's clock then; without it, it times submissions on the
    /// host's). If the device does not open with the feature it opens without it ([`GpuContext::timestamps`]
    /// says which). Not the shared context: the profile examples make their own.
    pub fn new_profiling() -> Result<GpuContext, String> {
        pollster::block_on(Self::open(true))
    }

    async fn open(timestamps: bool) -> Result<GpuContext, String> {
        let instance = shared_instance();
        // `WGPU_ADAPTER_NAME` picks an adapter by name; otherwise the high-performance one (or what
        // `WGPU_POWER_PREF` says)
        let adapter = match wgpu::util::initialize_adapter_from_env(instance, None).await {
            Ok(a) => a,
            Err(_) => instance
                .request_adapter(&wgpu::RequestAdapterOptions {
                    power_preference: wgpu::PowerPreference::from_env().unwrap_or(wgpu::PowerPreference::HighPerformance),
                    ..Default::default()
                })
                .await
                .map_err(|e| format!("no GPU adapter: {e}"))?,
        };
        let info = adapter.get_info();
        let mut limits = adapter.limits();
        // `FLUIDCRAFT_GPU_BINDING_CAP` (bytes) opens the device with a smaller storage-buffer binding, as a Direct3D 12 driver
        // under WSL has (128 MiB): a test of the code that keeps big arrays in windows, on a machine that binds more
        if let Some(cap) = std::env::var("FLUIDCRAFT_GPU_BINDING_CAP").ok().and_then(|v| v.parse::<u64>().ok()) {
            limits.max_storage_buffer_binding_size = limits.max_storage_buffer_binding_size.min(cap);
        }
        let f64 = adapter.features().contains(wgpu::Features::SHADER_F64);
        let base = if f64 { wgpu::Features::SHADER_F64 } else { wgpu::Features::empty() };
        let open = |features: wgpu::Features| {
            adapter.request_device(&wgpu::DeviceDescriptor { label: Some("fluidcraft-fv"), required_features: features, required_limits: limits.clone(), ..Default::default() })
        };
        let want_ts = timestamps && adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
        let (device, queue, timestamps) = match if want_ts { open(base | wgpu::Features::TIMESTAMP_QUERY).await.ok() } else { None } {
            Some((d, q)) => (d, q, true),
            None => {
                let (d, q) = open(base).await.map_err(|e| format!("could not open the GPU device: {e}"))?;
                (d, q, false)
            }
        };
        Ok(GpuContext {
            device,
            queue,
            limits,
            adapter_name: format!("{} ({:?}, {:?})", info.name, info.backend, info.device_type),
            backend: info.backend,
            f64,
            timestamps,
            longest_packet: AtomicU64::new(LONGEST_PACKET.to_bits()),
        })
    }

    /// How long a submission should take at the most, s: [`LONGEST_PACKET`] unless it was set. Long lists of commands go to
    /// the device in several submissions by it ([`Packets`]).
    pub fn longest_packet(&self) -> f64 {
        f64::from_bits(self.longest_packet.load(Ordering::Relaxed))
    }

    /// Set [`GpuContext::longest_packet`]: infinite for no limit. The answers do not depend on it.
    pub fn set_longest_packet(&self, seconds: f64) {
        self.longest_packet.store(seconds.to_bits(), Ordering::Relaxed);
    }

    /// The process-wide context, opened on first use. Failure is remembered too, so a machine
    /// without a GPU asks only once.
    pub fn shared() -> Result<Arc<GpuContext>, String> {
        static CTX: OnceLock<Result<Arc<GpuContext>, String>> = OnceLock::new();
        CTX.get_or_init(|| GpuContext::new().map(Arc::new)).clone()
    }

    /// Whether the kernels of `p` can run here.
    pub fn supports(&self, p: Precision) -> bool {
        p == Precision::F32 || self.f64
    }

    /// The most bytes of one buffer that a shader can bind (and the device can hold in one buffer).
    pub fn max_binding_bytes(&self) -> u64 {
        self.limits.max_storage_buffer_binding_size.min(self.limits.max_buffer_size)
    }

    /// A storage buffer of `bytes` bytes (at least 16), usable as copy source and destination.
    pub fn storage(&self, label: &str, bytes: u64) -> wgpu::Buffer {
        self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some(label),
            size: round4(bytes.max(16)),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        })
    }

    /// A storage buffer holding `data`.
    pub fn storage_from(&self, label: &str, data: &[u8]) -> wgpu::Buffer {
        let b = self.storage(label, data.len() as u64);
        self.write(&b, 0, &padded(data));
        b
    }

    /// A small uniform buffer holding `words`.
    pub fn uniform(&self, label: &str, words: &[u32]) -> wgpu::Buffer {
        let b = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some(label),
            size: (words.len() * 4).max(16) as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        self.write(&b, 0, bytemuck::cast_slice(words));
        b
    }

    /// A buffer the host can read after a copy into it.
    pub fn staging(&self, label: &str, bytes: u64) -> wgpu::Buffer {
        self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some(label),
            size: round4(bytes.max(16)),
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        })
    }

    /// Run `f` with the device's validation and out-of-memory errors caught instead of raised (wgpu
    /// panics on them otherwise): if there was one, the result is that error, whatever `f` returned.
    /// Errors of the work `f` submitted arrive once it has run, so `f` should wait for its results.
    pub fn guarded<T>(&self, f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
        let oom = self.device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
        let validation = self.device.push_error_scope(wgpu::ErrorFilter::Validation);
        let result = f();
        let v = pollster::block_on(validation.pop());
        let o = pollster::block_on(oom.pop());
        match (v, o) {
            (Some(e), _) => Err(format!("GPU validation error: {e}")),
            (_, Some(e)) => Err(format!("GPU out of memory: {e} (a smaller mesh, or 32-bit numbers where the solver runs in 64-bit ones, takes less)")),
            _ => result,
        }
    }

    /// `Queue::submit` of one command buffer, counted.
    pub fn submit(&self, enc: wgpu::CommandEncoder) {
        self.submit_many(vec![enc]);
    }

    /// `Queue::submit` of several command buffers in one call, counted as one submission.
    pub fn submit_many(&self, encs: Vec<wgpu::CommandEncoder>) {
        note(|s| s.submits += 1);
        self.packet(encs);
    }

    fn packet(&self, encs: Vec<wgpu::CommandEncoder>) {
        note(|s| s.packets += 1);
        self.queue.submit(encs.into_iter().map(|e| e.finish()));
    }

    /// A compute pass of `enc`, counted.
    pub fn begin_pass<'e>(&self, enc: &'e mut wgpu::CommandEncoder) -> wgpu::ComputePass<'e> {
        note(|s| s.passes += 1);
        enc.begin_compute_pass(&wgpu::ComputePassDescriptor::default())
    }

    /// `Queue::write_buffer`, counted.
    pub fn write(&self, buf: &wgpu::Buffer, offset: u64, data: &[u8]) {
        note(|s| s.writes += 1);
        self.queue.write_buffer(buf, offset, data);
    }

    /// Wait for everything submitted so far.
    pub fn wait(&self) {
        let _ = self.device.poll(wgpu::PollType::wait_indefinitely());
    }

    /// Read `bytes` bytes of `buf` from `offset` into a new vector (one submission, waits).
    pub fn read_bytes(&self, buf: &wgpu::Buffer, offset: u64, bytes: u64) -> Result<Vec<u8>, String> {
        let stage = self.staging("read", bytes);
        let mut enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("read") });
        enc.copy_buffer_to_buffer(buf, offset, &stage, 0, round4(bytes));
        self.submit(enc);
        read_staging(self, &stage, bytes as usize)
    }
}

/// Lists of commands on their way to the device, in their order: as many in one submission as the device gets through in
/// [`GpuContext::longest_packet`]. A submission leaves as soon as it is full, so the device is at work on
/// the first while the host writes the next.
pub(crate) struct Packets<'a> {
    ctx: &'a GpuContext,
    /// The lists that have not left, and the seconds they should take.
    waiting: Vec<wgpu::CommandEncoder>,
    seconds: f64,
    /// When the first one left.
    left: Option<Instant>,
}

impl<'a> Packets<'a> {
    pub fn new(ctx: &'a GpuContext) -> Self {
        Packets { ctx, waiting: Vec::new(), seconds: 0.0, left: None }
    }

    /// Add a list that should take the device `seconds`.
    pub fn add(&mut self, enc: wgpu::CommandEncoder, seconds: f64) {
        if self.seconds + seconds > self.ctx.longest_packet() {
            self.send();
        }
        self.waiting.push(enc);
        self.seconds += seconds;
    }

    /// Send what is left. Returns when the first of all the lists left, `None` when there were none.
    pub fn send(&mut self) -> Option<Instant> {
        self.seconds = 0.0;
        if !self.waiting.is_empty() {
            if self.left.is_none() {
                note(|s| s.submits += 1);
                self.left = Some(Instant::now());
            }
            self.ctx.packet(std::mem::take(&mut self.waiting));
        }
        self.left
    }
}

/// Map `stage` (already copied into and submitted), wait, and take the first `bytes` bytes.
pub(crate) fn read_staging(ctx: &GpuContext, stage: &wgpu::Buffer, bytes: usize) -> Result<Vec<u8>, String> {
    Ok(read_staging_many(ctx, &[(stage, bytes)])?.pop().unwrap_or_default())
}

/// Map several staging buffers (already copied into and submitted), wait once, and take the first
/// `bytes` bytes of each: one blocking wait however many buffers.
pub(crate) fn read_staging_many(ctx: &GpuContext, stages: &[(&wgpu::Buffer, usize)]) -> Result<Vec<Vec<u8>>, String> {
    let (tx, rx) = std::sync::mpsc::channel();
    for (stage, _) in stages {
        let tx = tx.clone();
        stage.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
    }
    drop(tx);
    note(|s| s.readbacks += 1);
    ctx.wait();
    for _ in stages {
        rx.recv().map_err(|_| "GPU read-back: map callback lost".to_string())?.map_err(|e| format!("GPU read-back failed: {e}"))?;
    }
    let mut out = Vec::with_capacity(stages.len());
    for (stage, bytes) in stages {
        let v = {
            let view = stage.slice(..).get_mapped_range().map_err(|e| format!("GPU read-back: {e}"))?;
            view[..*bytes].to_vec()
        };
        stage.unmap();
        out.push(v);
    }
    Ok(out)
}

pub(crate) fn round4(n: u64) -> u64 {
    n.div_ceil(4) * 4
}

/// `data` padded with zeros to a multiple of 4 bytes (write_buffer needs it).
fn padded(data: &[u8]) -> Vec<u8> {
    let mut v = data.to_vec();
    v.resize(round4(v.len() as u64) as usize, 0);
    v
}
