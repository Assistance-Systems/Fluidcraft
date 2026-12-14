//! The compute pipelines: WGSL kernels for one precision, built when first needed.

use super::context::{GpuContext, Precision};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

macro_rules! slots {
    ($($name:ident = $v:expr),* $(,)?) => {
        /// Indices into the device's scalar array `sc`: the state of the Krylov methods.
        pub mod slot {
            $(pub const $name: u32 = $v;)*
        }
        fn slot_consts() -> String {
            let mut s = String::new();
            $(s += &format!("const {}: u32 = {}u;\n", stringify!($name), $v);)*
            s
        }
    };
}

slots! {
    // 1 while the Krylov method runs, 0 once it has stopped (guarded kernels then do nothing)
    ACTIVE = 0,
    // iterations done
    ITER = 1,
    // the residual's normalisation, the controls and the initial normalised residual
    NORM = 2,
    R0 = 3,
    TOL = 4,
    RELTOL = 5,
    MAXIT = 6,
    // the normalised residual of the last iteration, and the raw sum behind it
    RES = 7,
    RAW = 8,
    RHO = 9,
    RHO_OLD = 10,
    BETA = 11,
    PQ = 12,
    ALPHA = 13,
    OMEGA = 14,
    RV = 15,
    TT = 16,
    TS = 17,
    SRES = 18,
    HALF = 19,
    // 1 once the controls are met
    CONV = 20,
    // constants and set-up values
    ONE = 21,
    MEAN = 22,
    NRAW = 23,
    ZERO = 24,
    // user scalars for stand-alone operations
    S0 = 25,
    S1 = 26,
    COUNT = 32,
}

/// Number of scalars on the device.
pub const N_SCALARS: usize = slot::COUNT as usize;

/// The workgroup size of every kernel.
pub const WG: usize = 256;

/// Shader module, bind group layouts and pipelines for one precision.
pub struct Kernels {
    pub prec: Precision,
    ctx: Arc<GpuContext>,
    module: wgpu::ShaderModule,
    /// Group 0: vectors `u`, `v`, `w`, scalars, partial sums, parameters.
    pub bgl0: wgpu::BindGroupLayout,
    /// Group 1: the matrix (`diag`, `upper`, `lower`, the entries and the row starts).
    pub bgl1: wgpu::BindGroupLayout,
    pl_vec: wgpu::PipelineLayout,
    pl_mat: wgpu::PipelineLayout,
    pipes: Mutex<HashMap<&'static str, wgpu::ComputePipeline>>,
}

fn storage_entry(binding: u32, read_only: bool) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Storage { read_only },
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

impl Kernels {
    pub fn new(ctx: &Arc<GpuContext>, prec: Precision) -> Result<Kernels, String> {
        if !ctx.supports(prec) {
            return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
        }
        let need = 9;
        if ctx.limits.max_storage_buffers_per_shader_stage < need || ctx.limits.max_bind_groups < 2 {
            return Err(format!(
                "{} allows {} storage buffers per shader stage and {} bind groups; the solvers need {need} and 2",
                ctx.adapter_name, ctx.limits.max_storage_buffers_per_shader_stage, ctx.limits.max_bind_groups
            ));
        }
        let (tiny, real) = match prec {
            Precision::F32 => ("1e-30", "f32"),
            Precision::F64 => ("1e-300", "f64"),
        };
        let src = format!(
            "alias real = {real};\nconst TINY: real = {tiny};\n{}{}",
            slot_consts(),
            include_str!("kernels.wgsl")
        );
        let device = &ctx.device;
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("fv-kernels"),
            source: wgpu::ShaderSource::Wgsl(src.into()),
        });
        let bgl0 = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("fv-vectors"),
            entries: &[
                storage_entry(0, true),
                storage_entry(1, true),
                storage_entry(2, false),
                storage_entry(3, false),
                storage_entry(4, false),
                wgpu::BindGroupLayoutEntry {
                    binding: 5,
                    visibility: wgpu::ShaderStages::COMPUTE,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
            ],
        });
        let bgl1 = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("fv-matrix"),
            entries: &(0..5).map(|i| storage_entry(i, true)).collect::<Vec<_>>(),
        });
        let pl_vec = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("fv-vector-kernels"),
            bind_group_layouts: &[Some(&bgl0)],
            immediate_size: 0,
        });
        let pl_mat = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("fv-matrix-kernels"),
            bind_group_layouts: &[Some(&bgl0), Some(&bgl1)],
            immediate_size: 0,
        });
        Ok(Kernels { prec, ctx: ctx.clone(), module, bgl0, bgl1, pl_vec, pl_mat, pipes: Mutex::new(HashMap::new()) })
    }

    /// The pipeline of the entry point `name` of kernels.wgsl.
    pub fn pipe(&self, name: &'static str) -> wgpu::ComputePipeline {
        let mut pipes = self.pipes.lock().unwrap();
        pipes
            .entry(name)
            .or_insert_with(|| {
                self.ctx.device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                    label: Some(name),
                    layout: Some(if name == "k_spmv" { &self.pl_mat } else { &self.pl_vec }),
                    module: &self.module,
                    entry_point: Some(name),
                    compilation_options: Default::default(),
                    cache: None,
                })
            })
            .clone()
    }
}
