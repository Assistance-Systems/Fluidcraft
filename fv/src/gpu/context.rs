//! The GPU device: an environment-driven wgpu instance, one adapter, one device and queue.

use std::sync::{Arc, OnceLock};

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

    /// The WGSL type behind `alias real`.
    pub fn wgsl(self) -> &'static str {
        match self {
            Precision::F32 => "f32",
            Precision::F64 => "f64",
        }
    }
}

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
}

impl GpuContext {
    /// Open the adapter the environment asks for (high-performance by default), with `SHADER_F64`
    /// when it has it and all the adapter's limits. An error says why there is no device.
    pub fn new() -> Result<GpuContext, String> {
        pollster::block_on(Self::open())
    }

    async fn open() -> Result<GpuContext, String> {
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
        let limits = adapter.limits();
        let f64 = adapter.features().contains(wgpu::Features::SHADER_F64);
        let (device, queue) = adapter
            .request_device(&wgpu::DeviceDescriptor {
                label: Some("fluidcraft-fv"),
                required_features: if f64 { wgpu::Features::SHADER_F64 } else { wgpu::Features::empty() },
                required_limits: limits.clone(),
                ..Default::default()
            })
            .await
            .map_err(|e| format!("could not open the GPU device: {e}"))?;
        Ok(GpuContext { device, queue, limits, adapter_name: format!("{} ({:?}, {:?})", info.name, info.backend, info.device_type), backend: info.backend, f64 })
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
        self.queue.write_buffer(&b, 0, &padded(data));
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
        self.queue.write_buffer(&b, 0, bytemuck::cast_slice(words));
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
            (_, Some(e)) => Err(format!("GPU out of memory: {e}")),
            _ => result,
        }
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
        self.queue.submit(Some(enc.finish()));
        read_staging(self, &stage, bytes as usize)
    }
}

/// Map `stage` (already copied into and submitted), wait, and take the first `bytes` bytes.
pub(crate) fn read_staging(ctx: &GpuContext, stage: &wgpu::Buffer, bytes: usize) -> Result<Vec<u8>, String> {
    let (tx, rx) = std::sync::mpsc::channel();
    stage.slice(..).map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    ctx.wait();
    rx.recv().map_err(|_| "GPU read-back: map callback lost".to_string())?.map_err(|e| format!("GPU read-back failed: {e}"))?;
    let out = {
        let view = stage.slice(..).get_mapped_range().map_err(|e| format!("GPU read-back: {e}"))?;
        view[..bytes].to_vec()
    };
    stage.unmap();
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
