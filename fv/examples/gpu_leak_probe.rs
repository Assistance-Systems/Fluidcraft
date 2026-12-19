//! Probe: which host-side GPU operation makes a process's resident memory grow, one operation at a time.
//!
//! Made for a graphics card behind Mesa's dzn driver (Vulkan over D3D12, on Windows with WSL), where a channel run
//! (`gpu_les_bench`) grew by about 1.2 MB per time step (165 MB per minute, 12 to 14 GB in all, 147 456 cells) while the same run
//! on lavapipe stays flat. One time step of that run makes about 22 submissions, 18 read-backs, 53 compute passes, 2120 dispatches
//! and 22 buffer writes, so this repeats each of those alone, `--iters` times, and prints how many bytes the process's resident
//! memory grew by per repetition (about 64 KB per repetition for 18 repetitions a step would be the 1.2 MB).
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_leak_probe -- --list
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_leak_probe -- --only readback-persistent --iters 3000
//! ```
//!
//! Run each probe in a process of its own (a probe that grows leaves the memory behind for the next one); `--only` takes one name or
//! several separated by commas, without it all of them run one after the other in this process. Options: `--iters N` (3000), `--warm W`
//! (200 repetitions before the first memory reading, so the pools of the driver and of wgpu are full) and `--list`.
//!
//! Output, one row per probe: the repetitions, the microseconds one takes, the growth of the resident memory (`VmRSS`) per repetition
//! and, split by kind (anonymous, file-backed and shared memory), the growth in kB. On Linux only (the memory is read from
//! `/proc/self/status`); elsewhere the rows show the times alone.

use fluidcraft_fv::gpu::GpuContext;
use std::time::Instant;

/// One touch of every element of a 256-element buffer.
const SHADER: &str = "
@group(0) @binding(0) var<storage, read_write> buf: array<u32>;
@compute @workgroup_size(64)
fn bump(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x < arrayLength(&buf)) {
        buf[id.x] = buf[id.x] + 1u;
    }
}
";

/// (resident, anonymous, file-backed, shared) memory of this process in kB; zeros where it cannot be read.
fn memory() -> [u64; 4] {
    let mut out = [0u64; 4];
    if let Ok(s) = std::fs::read_to_string("/proc/self/status") {
        for line in s.lines() {
            let key = |k: &str| line.strip_prefix(k).and_then(|r| r.split_whitespace().next()).and_then(|v| v.parse::<u64>().ok());
            if let Some(v) = key("VmRSS:") {
                out[0] = v;
            } else if let Some(v) = key("RssAnon:") {
                out[1] = v;
            } else if let Some(v) = key("RssFile:") {
                out[2] = v;
            } else if let Some(v) = key("RssShmem:") {
                out[3] = v;
            }
        }
    }
    out
}

struct Probe {
    ctx: GpuContext,
    pipe: wgpu::ComputePipeline,
    bgl: wgpu::BindGroupLayout,
    buf: wgpu::Buffer,
    stage: wgpu::Buffer,
    bg: wgpu::BindGroup,
}

impl Probe {
    fn new() -> Result<Probe, String> {
        let ctx = GpuContext::new()?;
        let device = &ctx.device;
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("probe"), source: wgpu::ShaderSource::Wgsl(SHADER.into()) });
        let entry = wgpu::BindGroupLayoutEntry {
            binding: 0,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: false }, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("probe"), entries: &[entry] });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("probe"), bind_group_layouts: &[Some(&bgl)], immediate_size: 0 });
        let pipe = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("probe"),
            layout: Some(&layout),
            module: &module,
            entry_point: Some("bump"),
            compilation_options: Default::default(),
            cache: None,
        });
        let buf = ctx.storage("probe", 1024);
        let stage = ctx.staging("probe-stage", 32);
        let bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("probe"),
            layout: &bgl,
            entries: &[wgpu::BindGroupEntry { binding: 0, resource: buf.as_entire_binding() }],
        });
        Ok(Probe { ctx, pipe, bgl, buf, stage, bg })
    }

    fn new_bind_group(&self) -> wgpu::BindGroup {
        self.ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("probe"),
            layout: &self.bgl,
            entries: &[wgpu::BindGroupEntry { binding: 0, resource: self.buf.as_entire_binding() }],
        })
    }

    fn encoder(&self) -> wgpu::CommandEncoder {
        self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("probe") })
    }

    fn dispatch(&self, enc: &mut wgpu::CommandEncoder, n: usize) {
        let mut pass = self.ctx.begin_pass(enc);
        pass.set_pipeline(&self.pipe);
        pass.set_bind_group(0, &self.bg, &[]);
        for _ in 0..n {
            pass.dispatch_workgroups(4, 1, 1);
        }
    }

    /// Map the persistent staging buffer, wait, read its first byte and unmap it.
    fn map_cycle(&self) -> u8 {
        let (tx, rx) = std::sync::mpsc::channel();
        self.stage.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        self.ctx.wait();
        rx.recv().expect("map callback").expect("map");
        let first = {
            let view = self.stage.slice(..).get_mapped_range().expect("mapped range");
            view[0]
        };
        self.stage.unmap();
        first
    }

    /// One repetition of the probe `name`.
    fn rep(&self, name: &str) {
        match name {
            "submit-empty" => {
                self.ctx.submit(self.encoder());
                self.ctx.wait();
            }
            "pass-1" => {
                let mut enc = self.encoder();
                self.dispatch(&mut enc, 1);
                self.ctx.submit(enc);
                self.ctx.wait();
            }
            "passes-100" => {
                let mut enc = self.encoder();
                for _ in 0..100 {
                    self.dispatch(&mut enc, 1);
                }
                self.ctx.submit(enc);
                self.ctx.wait();
            }
            "dispatches-100" => {
                let mut enc = self.encoder();
                self.dispatch(&mut enc, 100);
                self.ctx.submit(enc);
                self.ctx.wait();
            }
            "write" => {
                self.ctx.write(&self.buf, 0, &[1u8; 32]);
                self.ctx.submit(self.encoder());
                self.ctx.wait();
            }
            "map-cycle" => {
                self.map_cycle();
            }
            "readback-persistent" => {
                let mut enc = self.encoder();
                enc.copy_buffer_to_buffer(&self.buf, 0, &self.stage, 0, 32);
                self.ctx.submit(enc);
                self.map_cycle();
            }
            "readback-new" => {
                let v = self.ctx.read_bytes(&self.buf, 0, 32).expect("read");
                assert_eq!(v.len(), 32);
            }
            "buffer-create" => {
                let _b = self.ctx.storage("probe-temp", 1024);
                self.ctx.wait();
            }
            "buffer-create-big" => {
                let _b = self.ctx.storage("probe-temp", 1 << 20);
                self.ctx.wait();
            }
            "staging-create" => {
                let _b = self.ctx.staging("probe-temp-stage", 32);
                self.ctx.wait();
            }
            "uniform-create" => {
                let _b = self.ctx.uniform("probe-temp", &[1, 2, 3, 4]);
                self.ctx.submit(self.encoder());
                self.ctx.wait();
            }
            "bind-group-create" => {
                let _bg = self.new_bind_group();
                self.ctx.wait();
            }
            other => panic!("no probe named {other}"),
        }
    }
}

const NAMES: &[&str] = &[
    "submit-empty",
    "pass-1",
    "passes-100",
    "dispatches-100",
    "write",
    "map-cycle",
    "readback-persistent",
    "readback-new",
    "buffer-create",
    "buffer-create-big",
    "staging-create",
    "uniform-create",
    "bind-group-create",
];

fn main() {
    let (mut iters, mut warm) = (3000usize, 200usize);
    let mut only: Vec<String> = Vec::new();
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--list" => {
                for n in NAMES {
                    println!("{n}");
                }
                return;
            }
            "--iters" => {
                iters = val(i).parse().expect("--iters N");
                i += 1;
            }
            "--warm" => {
                warm = val(i).parse().expect("--warm W");
                i += 1;
            }
            "--only" => {
                only = val(i).split(',').map(|s| s.to_string()).collect();
                i += 1;
            }
            other => panic!("unknown option {other}"),
        }
        i += 1;
    }
    let probe = match Probe::new() {
        Ok(p) => p,
        Err(e) => {
            eprintln!("no GPU: {e}");
            std::process::exit(1);
        }
    };
    println!("device: {} ({:?}, f64 {}); {} repetitions after {} warm-up ones", probe.ctx.adapter_name, probe.ctx.backend, probe.ctx.f64, iters, warm);
    println!("{:<22} {:>9} {:>14} {:>10}   growth in kB: resident  anonymous  file  shared", "probe", "us/rep", "bytes/rep", "rss kB");
    for name in NAMES.iter().filter(|n| only.is_empty() || only.iter().any(|o| o == *n)) {
        for _ in 0..warm {
            probe.rep(name);
        }
        let m0 = memory();
        let t0 = Instant::now();
        for _ in 0..iters {
            probe.rep(name);
        }
        let us = t0.elapsed().as_secs_f64() * 1e6 / iters as f64;
        let m1 = memory();
        let d = |k: usize| m1[k] as i64 - m0[k] as i64;
        println!("{:<22} {:>9.1} {:>14.1} {:>10}   {:>8} {:>10} {:>5} {:>7}", name, us, d(0) as f64 * 1024.0 / iters as f64, m1[0], d(0), d(1), d(2), d(3));
    }
}
