//! The pipelines of the device operators (fv.wgsl): one shader module per precision, one pipeline per
//! kernel, each with a bind group layout of only the roles the kernel binds.
//!
//! The kernels of the operators read many arrays (topology, geometry, the fields, the matrix), more
//! than one bind group of fixed layout could hold within a device's limit of storage buffers per
//! shader stage. So every array has a *role*, a fixed binding number and access, and a kernel's
//! layout is made from the roles of its first op ([`FvKernels::pipe`]): a kernel binds exactly the
//! arrays it reads and writes (13 roles at most; that of a face vector binds its three planes).

use super::context::{GpuContext, Precision};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// What an array is to a kernel (see the head of fv.wgsl for the convention).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u32)]
pub enum Role {
    /// Owner cell of every face (`u32`).
    Own = 0,
    /// Neighbour cell of every internal face (`u32`).
    Nbr,
    /// First entry of each cell's faces in [`Role::Cfc`] (`u32`).
    Cst,
    /// The cells' faces in increasing face order (`u32`).
    Cfc,
    /// Patch of every boundary face (`u32`).
    Fpat,
    /// Cell volumes.
    Vol,
    /// Cell centres (planes).
    Cc,
    /// Face area vectors (planes).
    Sf,
    /// Face centres (planes).
    Fc,
    /// Owner centre to neighbour centre, or to the face centre on a boundary face (planes).
    Dlt,
    /// Interpolation weight of the owner value on each internal face.
    Wt,
    /// Face centres as the neighbour cell sees them: across the period for a periodic face, the
    /// face centre itself elsewhere (planes).
    Fcn,
    /// What every cell is, one bit for each ([`mark`](super::mark), `u32`).
    Mrk,
    /// The normal that the thin cells of layers that bend lie across, zero in the others ([`FvMesh::way`](crate::FvMesh::way),
    /// planes); only on a mesh that has such layers.
    Acr,
    /// For every face the place of its matrix in [`Role::Wsk`], or 0xffffffff where the face is flat (`u32`); only on a mesh
    /// with other faces.
    Wpl,
    /// What an even slope of the pressure pushes aside through a face that is not flat: nine 32-bit floats for each such face, as
    /// their bits (`u32`).
    Wsk,
    /// A table of some cells or faces, laid out by the kernel that reads it (`u32`).
    Lst,
    Ia,
    Ib,
    Ic,
    Id,
    Ie,
    Ig,
    Ih,
    Ii,
    Ij,
    Ik,
    Il,
    Oa,
    Ob,
    Oc,
    Od,
    Oe,
    Og,
    Oh,
    Oi,
    /// A few real constants of the op.
    Sc,
    // The y and z planes of Sf, Fc, Dlt and Fcn: the role of the x plane (`Sf`, ..) binds plane 0 and the kernel
    // that lists it gets the other two with it (see `Role::planes`). Each is a window of `n_faces` numbers, so a
    // face vector is limited by one plane fitting a binding and not by all three.
    Sf1,
    Sf2,
    Fc1,
    Fc2,
    Dlt1,
    Dlt2,
    Fcn1,
    Fcn2,
}

const N_ROLES: usize = 45;

const ALL: [Role; N_ROLES] = [
    Role::Own,
    Role::Nbr,
    Role::Cst,
    Role::Cfc,
    Role::Fpat,
    Role::Vol,
    Role::Cc,
    Role::Sf,
    Role::Fc,
    Role::Dlt,
    Role::Wt,
    Role::Fcn,
    Role::Mrk,
    Role::Acr,
    Role::Wpl,
    Role::Wsk,
    Role::Lst,
    Role::Ia,
    Role::Ib,
    Role::Ic,
    Role::Id,
    Role::Ie,
    Role::Ig,
    Role::Ih,
    Role::Ii,
    Role::Ij,
    Role::Ik,
    Role::Il,
    Role::Oa,
    Role::Ob,
    Role::Oc,
    Role::Od,
    Role::Oe,
    Role::Og,
    Role::Oh,
    Role::Oi,
    Role::Sc,
    Role::Sf1,
    Role::Sf2,
    Role::Fc1,
    Role::Fc2,
    Role::Dlt1,
    Role::Dlt2,
    Role::Fcn1,
    Role::Fcn2,
];

/// The binding of the parameter block.
pub const PARAMS_BINDING: u32 = N_ROLES as u32;

impl Role {
    pub fn binding(self) -> u32 {
        self as u32
    }

    fn name(self) -> &'static str {
        match self {
            Role::Own => "own",
            Role::Nbr => "nbr",
            Role::Cst => "cst",
            Role::Cfc => "cfc",
            Role::Fpat => "fpat",
            Role::Vol => "vol",
            Role::Cc => "cc",
            Role::Sf => "sf",
            Role::Fc => "fc",
            Role::Dlt => "dlt",
            Role::Wt => "wt",
            Role::Fcn => "fcn",
            Role::Mrk => "mrk",
            Role::Acr => "acr",
            Role::Wpl => "wpl",
            Role::Wsk => "wsk",
            Role::Lst => "lst",
            Role::Ia => "ia",
            Role::Ib => "ib",
            Role::Ic => "ic",
            Role::Id => "id",
            Role::Ie => "ie",
            Role::Ig => "ig",
            Role::Ih => "ih",
            Role::Ii => "ii",
            Role::Ij => "ij",
            Role::Ik => "ik",
            Role::Il => "il",
            Role::Oa => "oa",
            Role::Ob => "ob",
            Role::Oc => "oc",
            Role::Od => "od",
            Role::Oe => "oe",
            Role::Og => "og",
            Role::Oh => "oh",
            Role::Oi => "oi",
            Role::Sc => "sc",
            Role::Sf1 => "sf1",
            Role::Sf2 => "sf2",
            Role::Fc1 => "fc1",
            Role::Fc2 => "fc2",
            Role::Dlt1 => "dlt1",
            Role::Dlt2 => "dlt2",
            Role::Fcn1 => "fcn1",
            Role::Fcn2 => "fcn2",
        }
    }

    /// The roles of the y and z planes that go with this role when it is one of the face vectors.
    pub fn planes(self) -> Option<[Role; 2]> {
        match self {
            Role::Sf => Some([Role::Sf1, Role::Sf2]),
            Role::Fc => Some([Role::Fc1, Role::Fc2]),
            Role::Dlt => Some([Role::Dlt1, Role::Dlt2]),
            Role::Fcn => Some([Role::Fcn1, Role::Fcn2]),
            _ => None,
        }
    }

    /// The arrays of 32-bit integers; the others hold real numbers.
    pub fn is_index(self) -> bool {
        matches!(self, Role::Own | Role::Nbr | Role::Cst | Role::Cfc | Role::Fpat | Role::Mrk | Role::Wpl | Role::Wsk | Role::Lst)
    }

    /// Outputs are written by the kernels; everything else is read only.
    pub fn writable(self) -> bool {
        matches!(self, Role::Oa | Role::Ob | Role::Oc | Role::Od | Role::Oe | Role::Og | Role::Oh | Role::Oi)
    }
}

/// The generated head of the shader: precision, constants, the parameter block and the roles.
fn head(prec: Precision) -> String {
    // the last is the square of what the limiter takes as square to a gradient (`LEVEL` in grad.rs), in 32-bit numbers
    // as wide as they round a face's place in its cell
    let (real, tiny, big, level2) = match prec {
        Precision::F32 => ("f32", "1e-30", "3.0e38", "1e-8"),
        Precision::F64 => ("f64", "1e-300", "1.0e308", "1e-18"),
    };
    let mut s = format!("alias real = {real};\nconst TINY: real = {tiny};\nconst BIG: real = {big};\nconst LEVEL2: real = {level2};\n");
    s += "struct P { n: u32, nc: u32, nf: u32, ni: u32, i0: u32, i1: u32, i2: u32, i3: u32, i4: u32, i5: u32, i6: u32, i7: u32, i8: u32, i9: u32, i10: u32, i11: u32 }\n";
    s += &format!("@group(0) @binding({PARAMS_BINDING}) var<uniform> p: P;\n");
    for r in ALL {
        let access = if r.writable() { "read_write" } else { "read" };
        let ty = if r.is_index() { "u32" } else { "real" };
        s += &format!("@group(0) @binding({}) var<storage, {access}> {}: array<{ty}>;\n", r.binding(), r.name());
    }
    s
}

/// The parameter block of an op (the `P` of fv.wgsl): the number of threads, the sizes of the mesh
/// (filled in by [`FvDevice::op`](super::FvDevice)) and twelve integers a kernel may use.
#[derive(Clone, Copy, Debug, Default)]
pub struct P {
    pub n: u32,
    pub nc: u32,
    pub nf: u32,
    pub ni: u32,
    pub i: [u32; 12],
}

impl P {
    pub fn words(&self) -> [u32; 16] {
        let mut w = [0u32; 16];
        w[0] = self.n;
        w[1] = self.nc;
        w[2] = self.nf;
        w[3] = self.ni;
        w[4..16].copy_from_slice(&self.i);
        w
    }
}

/// A compiled kernel: the roles of its bindings in order, the layout of its bind group and its pipeline.
type Pipe = (Vec<Role>, wgpu::BindGroupLayout, wgpu::ComputePipeline);

/// The shader module of one precision and its pipelines.
pub struct FvKernels {
    pub prec: Precision,
    ctx: Arc<GpuContext>,
    module: wgpu::ShaderModule,
    pipes: Mutex<HashMap<&'static str, Pipe>>,
}

impl FvKernels {
    pub fn new(ctx: &Arc<GpuContext>, prec: Precision) -> Result<FvKernels, String> {
        if !ctx.supports(prec) {
            return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
        }
        // (32-bit numbers hold a temperature near 300 K to 3e-5 K)
        let [range, value] = if prec == Precision::F64 { crate::ops::ROUNDING } else { [1e-6, 1e-7] };
        let limits = [
            ("LOSS_LIMIT", crate::turbulence::LOSS_LIMIT),
            ("ROUNDING_OF_RANGE", range),
            ("ROUNDING_OF_VALUE", value),
            ("STRAIGHT", crate::ops::STRAIGHT),
            ("STIFF", crate::ops::STIFF),
            ("NEAR", crate::ops::NEAR),
            ("SIDE", crate::grad::layers::SIDE),
            ("LEAST_SENT", crate::grad::edges::LEAST),
            ("STEEP", crate::grad::walls::STEEP),
            ("TURNS", crate::grad::walls::TURNS),
            ("LENGTHWISE", crate::simple::walls::LENGTHWISE),
            ("LEAST_LEFT", crate::simple::walls::LEAST_LEFT),
            ("ALIKE", crate::simple::coefficient::ALIKE),
            ("UNLIKE", crate::simple::coefficient::UNLIKE),
            ("LOST_IN_ROUNDING", crate::simple::walls::ROUNDING * if prec == Precision::F64 { f64::EPSILON } else { f64::from(f32::EPSILON) }),
        ];
        let limit: String = limits.iter().map(|(name, v)| format!("const {name}: real = {v:?};\n")).collect();
        let numbers = super::geom::mark::ALL.iter().copied().chain([("OVER_EDGES", super::geom::OVER_EDGES as u32)]);
        let marks: String = numbers.map(|(name, bit)| format!("const {name}: u32 = {bit}u;\n")).collect();
        let mut src = format!("{}{limit}{marks}{}{}{}{}", head(prec), super::turb::prelude(prec), include_str!("fv.wgsl"), include_str!("simple.wgsl"), include_str!("turb.wgsl"));
        src.push_str(include_str!("layers.wgsl"));
        src.push_str(include_str!("force.wgsl"));
        src.push_str(include_str!("parts.wgsl"));
        src.push_str(include_str!("closed.wgsl"));
        src.push_str(include_str!("stress.wgsl"));
        src.push_str(include_str!("openings.wgsl"));
        src.push_str(include_str!("leaning.wgsl"));
        src.push_str(include_str!("sa.wgsl"));
        src.push_str(include_str!("ke.wgsl"));
        src.push_str(include_str!("les.wgsl"));
        src.push_str(include_str!("levelgrav.wgsl"));
        src.push_str(include_str!("alpha.wgsl"));
        src.push_str(include_str!("twophase.wgsl"));
        src.push_str(include_str!("viscosity.wgsl"));
        src.push_str(include_str!("eulerian.wgsl"));
        src.push_str(include_str!("gas.wgsl"));
        src.push_str(include_str!("gaspb.wgsl"));
        let module = ctx.guarded(|| {
            let m = ctx.device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fv-operators"), source: wgpu::ShaderSource::Wgsl(src.into()) });
            Ok(m)
        })?;
        Ok(FvKernels { prec, ctx: ctx.clone(), module, pipes: Mutex::new(HashMap::new()) })
    }

    /// The layout and pipeline of the entry point `kernel`, made with the bindings `roles` the first
    /// time (the kernel binds the same roles every time).
    pub fn pipe(&self, kernel: &'static str, roles: &[Role]) -> Result<(wgpu::BindGroupLayout, wgpu::ComputePipeline), String> {
        let roles: Vec<Role> = roles.iter().flat_map(|r| std::iter::once(*r).chain(r.planes().into_iter().flatten())).collect();
        let roles = &roles[..];
        let mut pipes = self.pipes.lock().unwrap_or_else(|e| e.into_inner());
        if let Some((have, bgl, pipe)) = pipes.get(kernel) {
            debug_assert!(have.len() == roles.len() && roles.iter().all(|r| have.contains(r)), "{kernel} is bound with other roles than before");
            return Ok((bgl.clone(), pipe.clone()));
        }
        let storage = roles.len() as u32;
        let limit = self.ctx.limits.max_storage_buffers_per_shader_stage;
        if storage > limit {
            return Err(format!("{} allows {limit} storage buffers per shader stage; the kernel {kernel} binds {storage}", self.ctx.adapter_name));
        }
        let device = &self.ctx.device;
        let mut entries: Vec<wgpu::BindGroupLayoutEntry> = roles
            .iter()
            .map(|r| wgpu::BindGroupLayoutEntry {
                binding: r.binding(),
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: !r.writable() }, has_dynamic_offset: false, min_binding_size: None },
                count: None,
            })
            .collect();
        entries.push(wgpu::BindGroupLayoutEntry {
            binding: PARAMS_BINDING,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        });
        let r = self.ctx.guarded(|| {
            let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(kernel), entries: &entries });
            let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some(kernel), bind_group_layouts: &[Some(&bgl)], immediate_size: 0 });
            let pipe = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(kernel),
                layout: Some(&layout),
                module: &self.module,
                entry_point: Some(kernel),
                compilation_options: Default::default(),
                cache: None,
            });
            Ok((bgl, pipe))
        });
        let (bgl, pipe) = r.map_err(|e| format!("kernel {kernel}: {e}"))?;
        pipes.insert(kernel, (roles.to_vec(), bgl.clone(), pipe.clone()));
        Ok((bgl, pipe))
    }
}
