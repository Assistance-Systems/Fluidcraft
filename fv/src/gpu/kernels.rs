//! The compute pipelines: WGSL kernels for one precision, built when first needed.

use super::context::{GpuContext, Precision};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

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
    // flexible CG: r . z_old
    RZO = 27,
    // the number of cells (the mean of the start vector on the device)
    NCELL = 28,
    // BiCGStab: the lowest residual of a solution that was put aside, 1 while that is still to be done; the residual it last began
    // with (the true one), and the highest since then
    BEST = 29,
    KEEP = 30,
    FROM = 31,
    PEAK = 32,
    // the sum of the sizes of the diagonal (what an even field's residual is measured by)
    DSUM = 33,
    COUNT = 36,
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
    /// The shader source's generated head (precision, constants), shared by both modules.
    head: String,
    /// The AMG kernels' module and layouts, made when the first AMG kernel is asked for (a device
    /// with few storage buffers per stage can still run everything else).
    amg: OnceLock<AmgLayouts>,
    /// The kernels that fill the hierarchy from a matrix on the device (amgfill.wgsl).
    fill: OnceLock<FillLayouts>,
    /// The fused coarse levels of the cycle (amgfuse.wgsl).
    fuse: OnceLock<FuseLayouts>,
    /// The conversions of a mixed-precision solve (mixed.wgsl; 64-bit kernels only).
    mixed: OnceLock<wgpu::ShaderModule>,
    pipes: Mutex<HashMap<&'static str, wgpu::ComputePipeline>>,
}

/// What the AMG kernels (amg.wgsl) need besides the vector group.
pub struct AmgLayouts {
    module: wgpu::ShaderModule,
    /// Group 1: one level of the hierarchy.
    pub bgl: wgpu::BindGroupLayout,
    pl: wgpu::PipelineLayout,
}

/// The module and layout of the fused coarse part of the AMG cycle (amgfuse.wgsl): group 1 is the
/// structure, the numbers, the vectors, the dense inverse and the steps of the levels.
pub struct FuseLayouts {
    module: wgpu::ShaderModule,
    pub bgl: wgpu::BindGroupLayout,
    pl: wgpu::PipelineLayout,
}

/// The module and layout of the hierarchy-filling kernels (amgfill.wgsl): one group of six storage
/// buffers and the parameters, the same for every kernel.
pub struct FillLayouts {
    module: wgpu::ShaderModule,
    pub bgl: wgpu::BindGroupLayout,
    pl: wgpu::PipelineLayout,
}

/// Storage buffers per shader stage the AMG kernels bind (group 0: 5, group 1: 6).
pub const AMG_STORAGE_BUFFERS: u32 = 11;

fn storage_entry(binding: u32, read_only: bool) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only }, has_dynamic_offset: false, min_binding_size: None },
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
        // (LOST: one over the precision's rounding)
        let (tiny, lost, real) = match prec {
            Precision::F32 => ("1e-30", "8388608.0", "f32"),
            Precision::F64 => ("1e-300", "4503599627370496.0", "f64"),
        };
        let even = crate::matrix::EVEN;
        let head = format!("alias real = {real};\nconst TINY: real = {tiny};\nconst LOST: real = {lost};\nconst EVEN: real = {even:e};\n{}", slot_consts());
        let src = format!("{head}{}", include_str!("kernels.wgsl"));
        let device = &ctx.device;
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fv-kernels"), source: wgpu::ShaderSource::Wgsl(src.into()) });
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
                    ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                    count: None,
                },
            ],
        });
        let bgl1 =
            device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("fv-matrix"), entries: &(0..5).map(|i| storage_entry(i, true)).collect::<Vec<_>>() });
        let pl_vec = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("fv-vector-kernels"), bind_group_layouts: &[Some(&bgl0)], immediate_size: 0 });
        let pl_mat =
            device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("fv-matrix-kernels"), bind_group_layouts: &[Some(&bgl0), Some(&bgl1)], immediate_size: 0 });
        Ok(Kernels { prec, ctx: ctx.clone(), module, bgl0, bgl1, pl_vec, pl_mat, head, amg: OnceLock::new(), fill: OnceLock::new(), fuse: OnceLock::new(), mixed: OnceLock::new(), pipes: Mutex::new(HashMap::new()) })
    }

    /// The AMG kernels' shader module and layouts (compiled on the first call).
    pub fn amg_layouts(&self) -> &AmgLayouts {
        self.amg.get_or_init(|| {
            let device = &self.ctx.device;
            let src = format!("{}{}", self.head, include_str!("amg.wgsl"));
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fv-amg-kernels"), source: wgpu::ShaderSource::Wgsl(src.into()) });
            let bgl = device
                .create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("fv-amg-level"), entries: &(0..6).map(|i| storage_entry(i, true)).collect::<Vec<_>>() });
            let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                label: Some("fv-amg-kernels"),
                bind_group_layouts: &[Some(&self.bgl0), Some(&bgl)],
                immediate_size: 0,
            });
            AmgLayouts { module, bgl, pl }
        })
    }

    /// The fused coarse levels' module and layout (compiled on the first call).
    pub fn fuse_layouts(&self) -> &FuseLayouts {
        self.fuse.get_or_init(|| {
            let device = &self.ctx.device;
            let src = format!("{}{}", self.head, include_str!("amgfuse.wgsl"));
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fv-amg-fused"), source: wgpu::ShaderSource::Wgsl(src.into()) });
            let entries: Vec<wgpu::BindGroupLayoutEntry> = (0..5).map(|i| storage_entry(i, i != 2)).collect();
            let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("fv-amg-fused"), entries: &entries });
            let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("fv-amg-fused"), bind_group_layouts: &[Some(&self.bgl0), Some(&bgl)], immediate_size: 0 });
            FuseLayouts { module, bgl, pl }
        })
    }

    /// The hierarchy-filling kernels' module and layout (compiled on the first call).
    pub fn fill_layouts(&self) -> &FillLayouts {
        self.fill.get_or_init(|| {
            let device = &self.ctx.device;
            // 32-bit row sums of a matrix made in 32 bits carry rounding noise of a few ulps of the
            // diagonal; rows whose sum is within `SNAP` diagonals are taken to sum to zero
            let snap = match self.prec {
                Precision::F32 => "1e-6",
                Precision::F64 => "0.0",
            };
            let src = format!("{}const SNAP: real = {snap};\n{}", self.head, include_str!("amgfill.wgsl"));
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fv-amg-fill"), source: wgpu::ShaderSource::Wgsl(src.into()) });
            let mut entries: Vec<wgpu::BindGroupLayoutEntry> = (0..6).map(|i| storage_entry(i, i < 4)).collect();
            entries.push(wgpu::BindGroupLayoutEntry {
                binding: 6,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                count: None,
            });
            let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("fv-amg-fill"), entries: &entries });
            let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("fv-amg-fill"), bind_group_layouts: &[Some(&bgl)], immediate_size: 0 });
            FillLayouts { module, bgl, pl }
        })
    }

    /// The conversions of a mixed-precision solve (mixed.wgsl), compiled on the first call. They
    /// read and write 32-bit and 64-bit numbers, so only the 64-bit kernels have them.
    fn mixed_module(&self) -> &wgpu::ShaderModule {
        assert!(self.prec == Precision::F64, "the conversions of a mixed-precision solve belong to the 64-bit kernels");
        self.mixed.get_or_init(|| {
            let src = format!("{}{}", self.head, include_str!("mixed.wgsl"));
            self.ctx.device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fv-mixed"), source: wgpu::ShaderSource::Wgsl(src.into()) })
        })
    }

    /// The pipeline of the entry point `name` of kernels.wgsl, of amg.wgsl for the names that
    /// start with `a_`, of amgfill.wgsl for those that start with `f_`, of amgfuse.wgsl for `c_`,
    /// or of mixed.wgsl for `m_`.
    pub fn pipe(&self, name: &'static str) -> wgpu::ComputePipeline {
        let amg = name.starts_with("a_");
        let fill = name.starts_with("f_");
        let fused = name.starts_with("c_");
        let mixed = name.starts_with("m_");
        let mut pipes = self.pipes.lock().unwrap_or_else(|e| e.into_inner());
        pipes
            .entry(name)
            .or_insert_with(|| {
                let (layout, module) = if mixed {
                    (&self.pl_vec, self.mixed_module())
                } else if fused {
                    let l = self.fuse_layouts();
                    (&l.pl, &l.module)
                } else if fill {
                    let l = self.fill_layouts();
                    (&l.pl, &l.module)
                } else if amg {
                    let l = self.amg_layouts();
                    (&l.pl, &l.module)
                } else {
                    (if name == "k_spmv" || name == "k_spmv_dot" { &self.pl_mat } else { &self.pl_vec }, &self.module)
                };
                self.ctx.device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                    label: Some(name),
                    layout: Some(layout),
                    module,
                    entry_point: Some(name),
                    compilation_options: Default::default(),
                    cache: None,
                })
            })
            .clone()
    }
}
