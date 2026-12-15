//! Phase-0 probe for FV on GPU: sparse matrix-vector product, dot product and axpy on a 7-point
//! 3D Laplacian (the shape of an FV pressure matrix), CPU (rayon) against GPU (wgpu), f32 and f64.
//! Run: cargo run --release --features gpu --example gpu_spmv -- [n_per_side=120] [repeats=200]
use rayon::prelude::*;
use std::time::Instant;
use wgpu::util::DeviceExt;

const WGSL: &str = r#"
struct P { n: u32, pad0: u32, pad1: u32, pad2: u32 }
@group(0) @binding(0) var<storage, read> row: array<u32>;
@group(0) @binding(1) var<storage, read> col: array<u32>;
@group(0) @binding(2) var<storage, read> val: array<real>;
@group(0) @binding(3) var<storage, read> x: array<real>;
@group(0) @binding(4) var<storage, read_write> y: array<real>;
@group(0) @binding(5) var<storage, read_write> part: array<real>;
@group(0) @binding(6) var<uniform> p: P;

@compute @workgroup_size(128)
fn spmv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = g.x + g.y * nw.x * 128u;
    if (i >= p.n) { return; }
    var s = real(0);
    for (var k = row[i]; k < row[i + 1u]; k = k + 1u) { s = s + val[k] * x[col[k]]; }
    y[i] = s;
}

@compute @workgroup_size(128)
fn axpy(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = g.x + g.y * nw.x * 128u;
    if (i >= p.n) { return; }
    y[i] = y[i] + real(0.5) * x[i];
}

var<workgroup> sh: array<real, 128>;
@compute @workgroup_size(128)
fn dot(@builtin(global_invocation_id) g: vec3<u32>, @builtin(local_invocation_id) l: vec3<u32>,
       @builtin(workgroup_id) w: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = g.x + g.y * nw.x * 128u;
    var v = real(0);
    if (i < p.n) { v = x[i] * y[i]; }
    sh[l.x] = v;
    workgroupBarrier();
    for (var s = 64u; s > 0u; s = s >> 1u) {
        if (l.x < s) { sh[l.x] = sh[l.x] + sh[l.x + s]; }
        workgroupBarrier();
    }
    if (l.x == 0u) { part[w.x + w.y * nw.x] = sh[0]; }
}
"#;

struct Csr { row: Vec<u32>, col: Vec<u32>, val: Vec<f64> }

fn laplacian(m: usize) -> Csr {
    let n = m * m * m;
    let (mut row, mut col, mut val) = (Vec::with_capacity(n + 1), Vec::with_capacity(7 * n), Vec::with_capacity(7 * n));
    row.push(0u32);
    for z in 0..m { for y in 0..m { for x in 0..m {
        let i = x + m * (y + m * z);
        let mut diag = 0.0;
        let mut add = |j: usize, col: &mut Vec<u32>, val: &mut Vec<f64>| { col.push(j as u32); val.push(-1.0); diag += 1.0; };
        if z > 0 { add(i - m * m, &mut col, &mut val); }
        if y > 0 { add(i - m, &mut col, &mut val); }
        if x > 0 { add(i - 1, &mut col, &mut val); }
        let dpos = col.len(); col.push(i as u32); val.push(0.0);
        if x + 1 < m { add(i + 1, &mut col, &mut val); }
        if y + 1 < m { add(i + m, &mut col, &mut val); }
        if z + 1 < m { add(i + m * m, &mut col, &mut val); }
        val[dpos] = diag + 0.01;
        row.push(col.len() as u32);
    }}}
    Csr { row, col, val }
}

fn cpu_spmv(a: &Csr, x: &[f64], y: &mut [f64]) {
    y.par_iter_mut().with_min_len(2048).enumerate().for_each(|(i, yi)| {
        let mut s = 0.0;
        for k in a.row[i] as usize..a.row[i + 1] as usize { s += a.val[k] * x[a.col[k] as usize]; }
        *yi = s;
    });
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let m: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(120);
    let reps: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(200);
    let a = laplacian(m);
    let n = m * m * m;
    let nnz = a.col.len();
    println!("cells {n}, nonzeros {nnz}, repeats {reps}, rayon threads {}", rayon::current_num_threads());
    let x: Vec<f64> = (0..n).map(|i| ((i % 97) as f64) * 0.01 + 1.0).collect();
    let mut y = vec![0.0; n];
    cpu_spmv(&a, &x, &mut y);
    let t = Instant::now();
    for _ in 0..reps { cpu_spmv(&a, &x, &mut y); }
    let s = t.elapsed().as_secs_f64() / reps as f64;
    let bytes64 = (nnz * (8 + 4 + 8) + n * (4 + 8)) as f64; // val+col+x gather + row + y
    println!("CPU f64 SpMV: {:.3} ms  ({:.1} GB/s counted)", s * 1e3, bytes64 / s / 1e9);
    let chk: f64 = y.iter().sum();

    let ctx = pollster::block_on(async {
        let inst = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle_from_env());
        let ad = inst.request_adapter(&wgpu::RequestAdapterOptions { power_preference: wgpu::PowerPreference::HighPerformance, ..Default::default() }).await.expect("no adapter");
        println!("GPU: {:?}", ad.get_info());
        let f64ok = ad.features().contains(wgpu::Features::SHADER_F64);
        let (d, q) = ad.request_device(&wgpu::DeviceDescriptor {
            required_features: if f64ok { wgpu::Features::SHADER_F64 } else { wgpu::Features::empty() },
            required_limits: ad.limits(), ..Default::default() }).await.unwrap();
        (d, q, f64ok)
    });
    let (dev, queue, f64ok) = ctx;
    for dbl in [false, true] {
        if dbl && !f64ok { println!("GPU f64: SHADER_F64 not available"); continue; }
        let maxb = dev.limits().max_storage_buffer_binding_size as usize;
        if nnz * (if dbl { 8 } else { 4 }) > maxb { println!("GPU {}: matrix values {} MB exceed the {} MB binding limit; split into chunks (skipped)", if dbl { "f64" } else { "f32" }, nnz * (if dbl { 8 } else { 4 }) >> 20, maxb >> 20); continue; }
        let src = format!("alias real = {};\n{}", if dbl { "f64" } else { "f32" }, WGSL);
        let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor { label: None, source: wgpu::ShaderSource::Wgsl(src.into()) });
        let rs = if dbl { 8 } else { 4 };
        let conv = |v: &[f64]| -> Vec<u8> { if dbl { v.iter().flat_map(|a| a.to_le_bytes()).collect() } else { v.iter().flat_map(|a| (*a as f32).to_le_bytes()).collect() } };
        let u32b = |v: &[u32]| -> Vec<u8> { v.iter().flat_map(|a| a.to_le_bytes()).collect() };
        let mk = |data: &[u8], usage| dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: None, contents: data, usage });
        let st = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let b_row = mk(&u32b(&a.row), st); let b_col = mk(&u32b(&a.col), st);
        let b_val = mk(&conv(&a.val), st); let b_x = mk(&conv(&x), st);
        let b_y = mk(&vec![0u8; n * rs], st);
        let ngroups = n.div_ceil(128);
        let (gx, gy) = if ngroups > 65535 { (65535usize, ngroups.div_ceil(65535)) } else { (ngroups, 1) };
        let b_part = mk(&vec![0u8; gx * gy * rs], st);
        let b_p = mk(&u32b(&[n as u32, 0, 0, 0]), wgpu::BufferUsages::UNIFORM);
        let b_rd = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: (n * rs) as u64, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let bgl = dev.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: None, entries: &(0..7).map(|i| wgpu::BindGroupLayoutEntry {
            binding: i, visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty: match i { 4 | 5 => wgpu::BufferBindingType::Storage { read_only: false }, 6 => wgpu::BufferBindingType::Uniform, _ => wgpu::BufferBindingType::Storage { read_only: true } }, has_dynamic_offset: false, min_binding_size: None },
            count: None }).collect::<Vec<_>>() });
        let bg = dev.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &bgl, entries: &[
            wgpu::BindGroupEntry { binding: 0, resource: b_row.as_entire_binding() }, wgpu::BindGroupEntry { binding: 1, resource: b_col.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 2, resource: b_val.as_entire_binding() }, wgpu::BindGroupEntry { binding: 3, resource: b_x.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 4, resource: b_y.as_entire_binding() }, wgpu::BindGroupEntry { binding: 5, resource: b_part.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 6, resource: b_p.as_entire_binding() }] });
        let pl = dev.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: None, bind_group_layouts: &[Some(&bgl)], immediate_size: 0 });
        let pipe = |name: &str| dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: None, layout: Some(&pl), module: &module, entry_point: Some(name), compilation_options: Default::default(), cache: None });
        let (p_spmv, p_axpy, p_dot) = (pipe("spmv"), pipe("axpy"), pipe("dot"));
        let run = |p: &wgpu::ComputePipeline, k: usize| -> f64 {
            let go = |count: usize| {
                let mut e = dev.create_command_encoder(&Default::default());
                { let mut c = e.begin_compute_pass(&Default::default()); c.set_pipeline(p); c.set_bind_group(0, &bg, &[]);
                  for _ in 0..count { c.dispatch_workgroups(gx as u32, gy as u32, 1); } }
                queue.submit([e.finish()]);
                let _ = dev.poll(wgpu::PollType::wait_indefinitely());
            };
            go(5);
            let t = Instant::now(); go(k); t.elapsed().as_secs_f64() / k as f64
        };
        let ts = run(&p_spmv, reps);
        // check SpMV result
        let mut e = dev.create_command_encoder(&Default::default());
        e.copy_buffer_to_buffer(&b_y, 0, &b_rd, 0, (n * rs) as u64);
        queue.submit([e.finish()]);
        b_rd.slice(..).map_async(wgpu::MapMode::Read, |_| {});
        let _ = dev.poll(wgpu::PollType::wait_indefinitely());
        let data = b_rd.slice(..).get_mapped_range().expect("map");
        let gsum: f64 = if dbl { data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).sum() } else { data.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).sum() };
        let at = |i: usize| -> f64 { if dbl { f64::from_le_bytes(data[i * 8..i * 8 + 8].try_into().unwrap()) } else { f32::from_le_bytes(data[i * 4..i * 4 + 4].try_into().unwrap()) as f64 } };
        let (mut worst, mut wi) = (0.0f64, 0usize);
        for i in 0..n { let e = (at(i) - y[i]).abs(); if e > worst || e.is_nan() { worst = e; wi = i; } }
        println!("  check: sum gpu {gsum:.6e} cpu {chk:.6e}; first y gpu [{:.5} {:.5} {:.5}] cpu [{:.5} {:.5} {:.5}]; max abs err {worst:.3e} at cell {wi} (gpu {:.5} cpu {:.5})",
            at(0), at(1), at(2), y[0], y[1], y[2], at(wi), y[wi]);
        drop(data);
        b_rd.unmap();
        let ta = run(&p_axpy, reps);
        let td = run(&p_dot, reps);
        let bytes = (nnz * (rs + 4 + rs) + n * (4 + rs)) as f64;
        println!("GPU {}: SpMV {:.3} ms ({:.0} GB/s counted, speed-up x{:.1} vs CPU f64) | axpy {:.3} ms ({:.0} GB/s) | dot {:.3} ms ({:.0} GB/s) | sum check rel diff {:.2e}",
            if dbl { "f64" } else { "f32" }, ts * 1e3, bytes / ts / 1e9, s / ts, ta * 1e3, (3 * n * rs) as f64 / ta / 1e9, td * 1e3, (2 * n * rs) as f64 / td / 1e9, ((gsum - chk) / chk).abs());
    }
}
