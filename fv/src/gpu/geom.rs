//! A mesh's geometry on the device: what the operators of [`crate::ops`] and [`crate::grad`] read.
//!
//! [`GpuMesh`](super::GpuMesh) has the topology (owner, neighbour, the cells' faces); this has the
//! numbers: cell volumes and centres, the faces' area vectors and centres, the vector from the owner's
//! centre to the neighbour's (or to the face centre on a boundary face), the interpolation weights and
//! the patch of every boundary face. They are the CPU's numbers ([`FvMesh`]), rounded to the
//! precision of the kernels, uploaded once and kept (see [`GeomKey`]).
//!
//! Vectors are stored in planes: all x components, then all y, then all z (`v[k * n + i]`). The
//! kernels give each thread one cell or face, so the three loads of a vector are each contiguous across
//! the threads of a warp, nothing is padded to 16 or 32 bytes (a `vec3<f64>` takes 32 in a storage
//! buffer), the code is the same in 32- and 64-bit numbers, and one component can be copied out with
//! a plain buffer copy. The cost is that a vector array is one binding of `3 n` numbers: it must fit
//! the device's storage-buffer binding (128 MiB on some drivers), which limits a mesh to about
//! 5.6 million faces in 64-bit numbers and 11 million in 32-bit numbers at that limit (a mesh of hexahedra has
//! three faces per cell). An upload that does not fit says so.
//!
//! Meshes with coupled faces (periodic pairs, non-conformal interfaces: [`FvMesh::rotation`],
//! `area_seen_by`) are not supported: a coupled face's neighbour sees it differently from its
//! owner, which the kernels do not model.

use super::context::{GpuContext, Precision};
use super::mesh::{mesh_key, MeshKey};
use crate::FvMesh;
use fluidcraft_mesh::{PatchKind, V3};
use rayon::prelude::*;
use std::sync::Arc;

/// A size in bytes for a message.
pub(crate) fn size(bytes: u64) -> String {
    if bytes >= 1 << 20 {
        format!("{} MiB", bytes >> 20)
    } else {
        format!("{} KiB", bytes.div_ceil(1 << 10))
    }
}

/// What a cached geometry upload is keyed by: the mesh's addresses and sizes
/// ([`mesh_key`]) and a sample of its geometry, so that a mesh whose points have moved
/// ([`FvMesh::set_points`]) is uploaded again.
pub type GeomKey = (MeshKey, [u64; 2]);

/// The key of `m`'s geometry.
pub fn geom_key(m: &FvMesh) -> GeomKey {
    let vol = m.mesh.cell_volumes();
    let a = (0..vol.len()).step_by(37).fold(0u64, |h, c| h.rotate_left(11) ^ vol[c].to_bits());
    let b = (0..m.weight.len()).step_by(61).fold(0u64, |h, f| h.rotate_left(13) ^ m.weight[f].to_bits() ^ m.delta[f][0].to_bits());
    (mesh_key(m), [a, b])
}

/// The numbers in `data` rounded to `prec`, as bytes.
pub(crate) fn pack(prec: Precision, data: &[f64]) -> Vec<u8> {
    match prec {
        Precision::F64 => bytemuck::cast_slice(data).to_vec(),
        Precision::F32 => {
            let v: Vec<f32> = data.par_iter().map(|&x| x as f32).collect();
            bytemuck::cast_slice(&v).to_vec()
        }
    }
}

/// The numbers of `bytes` (in `prec`) as f64.
pub(crate) fn unpack(prec: Precision, bytes: &[u8]) -> Vec<f64> {
    match prec {
        Precision::F64 => bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect(),
        Precision::F32 => bytes.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
    }
}

/// Vectors as planes: x components, then y, then z.
pub(crate) fn planes(v: &[V3]) -> Vec<f64> {
    let n = v.len();
    let mut out = vec![0.0; 3 * n];
    for k in 0..3 {
        out[k * n..(k + 1) * n].par_iter_mut().enumerate().for_each(|(i, o)| *o = v[i][k]);
    }
    out
}

/// Planes as vectors.
pub(crate) fn from_planes(p: &[f64]) -> Vec<V3> {
    let n = p.len() / 3;
    (0..n).map(|i| [p[i], p[n + i], p[2 * n + i]]).collect()
}

/// A mesh's geometry on the device, for one precision.
pub struct GpuGeom {
    pub ctx: Arc<GpuContext>,
    pub prec: Precision,
    pub key: GeomKey,
    pub n_cells: usize,
    pub n_faces: usize,
    pub n_internal: usize,
    pub n_patches: usize,
    /// [`FvMesh::poor`]: the mesh has faces far off orthogonal, so the non-orthogonal correction and
    /// the gradient of the convection are limited.
    pub poor: bool,
    /// Name and kind of every patch (the order of the boundary-condition tables).
    pub patches: Vec<(String, PatchKind)>,
    /// Cell volumes (`n_cells`).
    pub vol: wgpu::Buffer,
    /// Cell centres (3 planes of `n_cells`).
    pub cc: wgpu::Buffer,
    /// Face area vectors, owner to neighbour (3 planes of `n_faces`).
    pub sf: wgpu::Buffer,
    /// Face centres (3 planes of `n_faces`).
    pub fc: wgpu::Buffer,
    /// [`FvMesh::delta`] (3 planes of `n_faces`).
    pub dlt: wgpu::Buffer,
    /// [`FvMesh::weight`] (`n_internal`).
    pub wt: wgpu::Buffer,
    /// The patch of every boundary face, `u32` (`n_faces - n_internal`).
    pub fpat: wgpu::Buffer,
}

impl GpuGeom {
    /// Upload the geometry of `m` in precision `prec`, with the arrays no larger than the device
    /// binds ([`GpuContext::max_binding_bytes`]).
    pub fn upload(ctx: &Arc<GpuContext>, m: &FvMesh, prec: Precision) -> Result<GpuGeom, String> {
        Self::upload_with_limit(ctx, m, prec, ctx.max_binding_bytes())
    }

    /// [`GpuGeom::upload`] with an array limit of `limit` bytes (a small one makes the error of a mesh
    /// too large for the device, for tests).
    pub fn upload_with_limit(ctx: &Arc<GpuContext>, m: &FvMesh, prec: Precision, limit: u64) -> Result<GpuGeom, String> {
        if !ctx.supports(prec) {
            return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
        }
        if m.mesh.coupled().is_some() {
            return Err("meshes with coupled faces (periodic pairs, non-conformal interfaces) are not supported by the device operators".into());
        }
        let (n, nf, ni) = (m.n_cells(), m.mesh.n_faces(), m.n_internal());
        if nf >= 1 << 31 || n >= 1 << 31 {
            return Err(format!("mesh with {n} cells and {nf} faces does not fit 32-bit indices on the GPU"));
        }
        let rs = prec.bytes() as u64;
        let fit = |what: &str, count: usize| -> Result<(), String> {
            let bytes = count as u64 * rs;
            if bytes > limit {
                Err(format!(
                    "{what} of this mesh ({n} cells, {nf} faces) take {} in {rs} bytes per number, over the {} a shader binds in one buffer on {}; \
                     use 32-bit numbers or a smaller mesh",
                    size(bytes),
                    size(limit),
                    ctx.adapter_name
                ))
            } else {
                Ok(())
            }
        };
        fit("the face vectors", 3 * nf)?;
        fit("the cell vectors", 3 * n)?;
        let up = |label: &str, data: &[f64]| ctx.storage_from(label, &pack(prec, data));
        let fpat: Vec<u32> = m.face_patch.iter().map(|&p| p as u32).collect();
        let patches = m.mesh.patches().iter().map(|p| (p.name.clone(), p.kind)).collect::<Vec<_>>();
        Ok(GpuGeom {
            ctx: ctx.clone(),
            prec,
            key: geom_key(m),
            n_cells: n,
            n_faces: nf,
            n_internal: ni,
            n_patches: patches.len(),
            poor: m.poor,
            patches,
            vol: up("volumes", m.mesh.cell_volumes()),
            cc: up("cell-centres", &planes(m.mesh.cell_centres())),
            sf: up("face-areas", &planes(m.mesh.face_areas())),
            fc: up("face-centres", &planes(m.mesh.face_centres())),
            dlt: up("deltas", &planes(&m.delta)),
            wt: up("weights", &m.weight),
            fpat: ctx.storage_from("face-patches", bytemuck::cast_slice(&fpat)),
        })
    }

    /// Bytes of device memory the geometry takes.
    pub fn bytes(&self) -> usize {
        let rs = self.prec.bytes();
        rs * (self.n_cells * 4 + self.n_faces * 9 + self.n_internal) + 4 * (self.n_faces - self.n_internal)
    }
}
