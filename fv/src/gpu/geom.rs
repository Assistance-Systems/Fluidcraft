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
//! # Periodic pairs
//!
//! A coupled face ([`fluidcraft_mesh::coupled`]) is an internal face whose neighbour sees it somewhere
//! else: across the period. A pair of translation (the periodic channel's x and z) is stored by the
//! CPU as an ordinary internal face between the two cells whose `delta` leads from the owner's
//! centre to the neighbour's centre moved back across the period, whose weight comes from each side's
//! own view, and whose area vector is the same for both cells (a translation does not turn it). So the
//! operators that read `dlt`, `sf` and `wt` (the least-squares and Green-Gauss gradients, the
//! Laplacian, the interpolation, the central, bounded central and limited convection) treat the pair as
//! an internal face without change. What differs is the face centre as the neighbour sees it, which the
//! operators that extrapolate a cell's value to the face read as [`Role::Fcn`](super::Role::Fcn):
//! `fcn` (3 planes of `n_faces`), made only for a mesh with coupled faces; the device uses the face
//! centres `fc` for it otherwise, so a mesh without them is exactly as before.
//!
//! Rotational pairs and non-conformal interfaces are not on the device (a rotation turns the vectors
//! across the face, an interface joins pieces of faces that do not coincide): [`GpuGeom::upload`]
//! refuses them and says so.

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
/// ([`mesh_key`]), and a sample of its geometry with what its sides are to the fluid, so that a mesh whose points have moved
/// ([`FvMesh::set_points`]), or that another solver has with other conditions, is uploaded again.
pub type GeomKey = (MeshKey, [u64; 2]);

/// The key of `m`'s geometry.
pub fn geom_key(m: &FvMesh) -> GeomKey {
    let vol = m.mesh.cell_volumes();
    let a = (0..vol.len()).step_by(37).fold(0u64, |h, c| h.rotate_left(11) ^ vol[c].to_bits());
    let b = (0..m.weight.len()).step_by(61).fold(0u64, |h, f| h.rotate_left(13) ^ m.weight[f].to_bits() ^ m.delta[f][0].to_bits());
    let a = m.sides().iter().fold(a, |h, side| h.rotate_left(3) ^ (1 + *side as u64));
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
        Precision::F64 => bytes.as_chunks::<8>().0.iter().map(|c| f64::from_le_bytes(*c)).collect(),
        Precision::F32 => bytes.as_chunks::<4>().0.iter().map(|c| f32::from_le_bytes(*c) as f64).collect(),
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

/// `v` as 3 planes that each start a multiple of `stride` numbers apart (`stride >= v.len()`, the padding is 0): a plane
/// can be bound alone as a window of the buffer, which the device's alignment of window offsets allows when `stride`
/// numbers are a multiple of it.
pub(crate) fn planes_strided(v: &[V3], stride: usize) -> Vec<f64> {
    let mut out = vec![0.0; 3 * stride];
    for k in 0..3 {
        out[k * stride..k * stride + v.len()].par_iter_mut().enumerate().for_each(|(i, o)| *o = v[i][k]);
    }
    out
}

/// Planes as vectors.
pub(crate) fn from_planes(p: &[f64]) -> Vec<V3> {
    let n = p.len() / 3;
    (0..n).map(|i| [p[i], p[n + i], p[2 * n + i]]).collect()
}

/// What a cell can be ([`GpuGeom::marks`]), one bit for each. The kernels know them by the names in [`mark::ALL`].
pub mod mark {
    /// It overreaches ([`FvMesh::overreaching`](crate::FvMesh::overreaching)).
    pub const OVERREACHES: u32 = 1;
    /// It is a thin cell of a layer that bends, with slopes of its own (`grad::layers`).
    pub const LAYER: u32 = 2;
    /// Its slope of the pressure is held to the rises round it (`FvMesh::giving_way`).
    pub const GIVES_WAY: u32 = 4;
    /// It is thin and has six faces or more, or is a thin prism with a side that leans or one of the thin wedges that meet in an axis (`FvMesh::thin_boxes`).
    pub const THIN_BOX: u32 = 8;
    /// It has fewer than six faces.
    pub const FEW_SIDES: u32 = 16;
    /// It is in a crushed stack, and its slopes are made of what stands on its faces (`grad::made_by_faces`).
    pub const BY_FACES: u32 = 32;
    /// It has fewer than six faces, and one of them on a side that lets nothing through and holds nothing back (`FvMesh::beside_mirrors`).
    pub const BESIDE_MIRROR: u32 = 64;

    pub(crate) const ALL: [(&str, u32); 7] = [
        ("OVERREACHES", OVERREACHES),
        ("LAYER", LAYER),
        ("GIVES_WAY", GIVES_WAY),
        ("THIN_BOX", THIN_BOX),
        ("FEW_SIDES", FEW_SIDES),
        ("BY_FACES", BY_FACES),
        ("BESIDE_MIRROR", BESIDE_MIRROR),
    ];

    /// The marks of the cells of `m`.
    pub(crate) fn of(m: &crate::FvMesh) -> Vec<u32> {
        let has = |marks: Option<&[bool]>, c: usize, bit: u32| if marks.is_some_and(|m| m[c]) { bit } else { 0 };
        let mut marks = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
            let layer = if m.in_bent_layer(c) { LAYER } else { 0 };
            let few = if m.mesh.cell_faces(c).len() < 6 { FEW_SIDES } else { 0 };
            let mirror = has(m.beside_mirrors(), c, BESIDE_MIRROR);
            has(m.overreaching(), c, OVERREACHES) | layer | has(m.giving_way(), c, GIVES_WAY) | has(m.thin_boxes(), c, THIN_BOX) | few | mirror
        });
        crate::grad::made_by_faces(m).for_each(|c| marks[c] |= BY_FACES);
        marks
    }
}

/// The faces of a mesh that are not flat, on the device (`grad::warped`).
pub struct GpuWarped {
    /// [`Role::Wpl`](super::Role::Wpl) (`n_faces`).
    pub place: wgpu::Buffer,
    /// [`Role::Wsk`](super::Role::Wsk) (nine numbers for each such face, a matrix by rows).
    pub aside: wgpu::Buffer,
    /// Per cell its volume less that of the pyramids over its faces (`n_cells`); `None` where that is nothing anywhere.
    pub more: Option<wgpu::Buffer>,
}

/// A list of cells or faces on the device, in real numbers: for each of the `len` its number in two parts,
/// thousands and ones of 4096 (exact in 32 bits too), and what the list has of it, `stride` in all.
pub struct GpuList {
    pub buf: wgpu::Buffer,
    pub len: usize,
    pub stride: usize,
}

impl GpuList {
    /// The list of `rows`, the shorter ones filled up with zeros; `None` when there are none.
    fn upload(ctx: &GpuContext, prec: Precision, label: &str, rows: &[(usize, Vec<f64>)]) -> Option<GpuList> {
        let stride = 2 + rows.iter().map(|(_, v)| v.len()).max()?;
        let mut numbers = vec![0.0; stride * rows.len()];
        for ((i, v), row) in rows.iter().zip(numbers.chunks_mut(stride)) {
            row[..2].copy_from_slice(&[(i / 4096) as f64, (i % 4096) as f64]);
            row[2..2 + v.len()].copy_from_slice(v);
        }
        Some(GpuList { buf: ctx.storage_from(label, &pack(prec, &numbers)), len: rows.len(), stride })
    }
}

/// How many inner faces a number of [`GpuGeom::layers`] tells of whether a layer goes over a sharp edge through them: a whole number of so many bits is exact in 32
/// bits too.
pub(super) const OVER_EDGES: usize = 24;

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
    /// Whether the mesh has faces between a crushed cell and a much larger one ([`FvMesh::lopsided`]).
    pub lopsided: bool,
    /// The cells of crushed stacks ([`FvMesh::crushed`]), whose gradient is made from what stands on their faces: each
    /// cell's number and the vector of every one of its faces in their order (`grad::cells_by_faces`), for fields that
    /// are empty on the mesh's empty patches.
    pub by_faces: Option<GpuList>,
    /// What every cell is ([`mark`]), one bit for each (`n_cells`, `u32`).
    pub marks: wgpu::Buffer,
    /// The marks that some cell has.
    pub marked: u32,
    /// The normal that the thin cells of layers that bend lie across (3 planes of `n_cells`) and the least area that a lid of them has, seen along it
    /// (one more), zero in the others, and the inner faces that a layer goes over a sharp edge through, a bit for each ([`OVER_EDGES`] in a number); `None` on a mesh
    /// without such layers.
    pub layers: Option<wgpu::Buffer>,
    /// How much of its slopes every cell keeps where they take the velocity to the faces (`FvMesh::kept_slopes`); `None` on a mesh where all keep them whole.
    pub kept_slopes: Option<wgpu::Buffer>,
    /// How much of its slope along an opening a cell's value takes out through each face of the boundary (`FvMesh::kept_along_openings`); `None` on a mesh
    /// where all take the whole.
    pub kept_along_openings: Option<wgpu::Buffer>,
    /// The faces that are not flat, `None` on a mesh without any.
    pub warped: Option<GpuWarped>,
    /// Name and kind of every patch (the order of the boundary-condition tables).
    pub patches: Vec<(String, PatchKind)>,
    /// Cell volumes (`n_cells`).
    pub vol: wgpu::Buffer,
    /// Cell centres (3 planes of `n_cells`).
    pub cc: wgpu::Buffer,
    /// Numbers between the starts of the planes of the face vectors below (`sf`, `fc`, `fcn`, `dlt`): `n_faces` rounded up to
    /// the device's alignment of binding offsets. A kernel binds each plane alone, as a window of `n_faces` numbers, so
    /// that a mesh is limited by one plane fitting a binding and not by the three (see [`GpuGeom::plane_windows`]).
    pub plane_stride: usize,
    /// Face area vectors, owner to neighbour (3 planes of `n_faces`, `plane_stride` apart).
    pub sf: wgpu::Buffer,
    /// Face centres (3 planes of `n_faces`, `plane_stride` apart).
    pub fc: wgpu::Buffer,
    /// The centre of every internal face as its neighbour sees it, across the period for a periodic
    /// face (3 planes of `n_faces`; the boundary faces' are their own); `None` on a mesh without coupled
    /// faces, where it is `fc` (see [`GpuGeom::fcn_buffer`]).
    pub fcn: Option<wgpu::Buffer>,
    /// The number of periodic faces (pairs of faces joined in the mesh).
    pub n_coupled: usize,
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
        let coupled = coupled_check(m)?;
        let (n, nf, ni) = (m.n_cells(), m.mesh.n_faces(), m.n_internal());
        if nf >= 1 << 31 || n >= 1 << 31 {
            return Err(format!("mesh with {n} cells and {nf} faces does not fit 32-bit indices on the GPU (stays on the CPU: the device solvers index with 32-bit integers)"));
        }
        let rs = prec.bytes() as u64;
        let fit = |what: &str, count: usize| -> Result<(), String> {
            let bytes = count as u64 * rs;
            if bytes > limit {
                Err(format!(
                    "{what} of this mesh ({n} cells, {nf} faces) take {} in {rs} bytes per number, over the {} a shader binds in one buffer on {}; \
                     the geometry is kept in the precision of the kernels (in mixed mode 64-bit), so use full 32-bit numbers (--gpu-f32, not for every case) or a smaller mesh",
                    size(bytes),
                    size(limit),
                    ctx.adapter_name
                ))
            } else {
                Ok(())
            }
        };
        // a face vector is bound plane by plane (windows of `nf` numbers) in a buffer of three planes
        let align = (ctx.limits.min_storage_buffer_offset_alignment as usize).max(4);
        let stride = nf.div_ceil(align / rs as usize).max(1) * (align / rs as usize);
        fit("a plane of the face vectors", nf)?;
        // (the three planes together only have to fit a buffer, not a binding)
        let total = 3 * stride as u64 * rs;
        if total > ctx.limits.max_buffer_size {
            return Err(format!("the face vectors of this mesh ({n} cells, {nf} faces) take {} on {}, more than a buffer of the device holds ({})", size(total), ctx.adapter_name, size(ctx.limits.max_buffer_size)));
        }
        fit("the cell vectors", 3 * n)?;
        let up = |label: &str, data: &[f64]| ctx.storage_from(label, &pack(prec, data));
        let upv = |label: &str, v: &[V3]| ctx.storage_from(label, &pack(prec, &planes_strided(v, stride)));
        let fpat: Vec<u32> = m.face_patch.iter().map(|&p| p as u32).collect();
        let fcn = if coupled > 0 {

            let mut seen = m.mesh.face_centres().to_vec();
            for cf in m.mesh.coupled().into_iter().flat_map(|c| c.faces()) {
                seen[cf.face] = cf.centre;
            }
            Some(upv("face-centres-seen-by-neighbours", &seen))
        } else {
            None
        };
        let marks = mark::of(m);
        let layers = match m.bent_layers() {
            None => None,
            Some(l) => {
                let mut over = vec![0u32; ni.div_ceil(OVER_EDGES)];
                for f in (0..ni).filter(|f| m.edges().is_some_and(|e| e.goes_over(*f))) {
                    over[f / OVER_EDGES] |= 1 << (f % OVER_EDGES);
                }
                fit("the layers that bend", 4 * n + over.len())?;
                let (across, lids) = l.across();
                Some(up("layers-lie-across", &[planes(across), lids.to_vec(), over.into_iter().map(f64::from).collect()].concat()))
            }
        };
        let warped = match m.warped_faces() {
            None => None,
            Some(w) => {
                let (place, aside, more) = w.parts();
                fit("the faces that are not flat", (9 * aside.len()).div_ceil(rs as usize / 4))?;
                let aside: Vec<u32> = aside.as_flattened().as_flattened().iter().map(|x| x.to_bits()).collect();
                Some(GpuWarped {
                    place: ctx.storage_from("warped-faces", bytemuck::cast_slice(place)),
                    aside: ctx.storage_from("warped-faces-push", bytemuck::cast_slice(&aside)),
                    more: more.map(|more| up("volumes-left-out", more)),
                })
            }
        };
        let patches = m.mesh.patches().iter().map(|p| (p.name.clone(), p.kind)).collect::<Vec<_>>();
        let empty: Vec<bool> = patches.iter().map(|(_, kind)| *kind == PatchKind::Empty).collect();
        let by_faces: Vec<(usize, Vec<f64>)> = crate::grad::cells_by_faces(m, &empty).into_iter().map(|(c, v)| (c, v.concat())).collect();
        Ok(GpuGeom {
            ctx: ctx.clone(),
            prec,
            key: geom_key(m),
            n_cells: n,
            n_faces: nf,
            n_internal: ni,
            n_patches: patches.len(),
            poor: m.poor,
            lopsided: !m.lopsided.is_empty(),
            marked: marks.iter().fold(0, |all, m| all | m),
            marks: ctx.storage_from("cell-marks", bytemuck::cast_slice(&marks)),
            layers,
            kept_slopes: m.kept_slopes().map(|kept| up("slopes-kept", kept)),
            kept_along_openings: m.kept_along_openings().map(|kept| up("slopes-kept-along-openings", kept)),
            warped,
            by_faces: GpuList::upload(ctx, prec, "gradients-by-faces", &by_faces),
            patches,
            vol: up("volumes", m.mesh.cell_volumes()),
            cc: up("cell-centres", &planes(m.mesh.cell_centres())),
            plane_stride: stride,
            sf: upv("face-areas", m.mesh.face_areas()),
            fc: upv("face-centres", m.mesh.face_centres()),
            fcn,
            n_coupled: coupled,
            dlt: upv("deltas", &m.delta),
            wt: up("weights", &m.weight),
            fpat: ctx.storage_from("face-patches", bytemuck::cast_slice(&fpat)),
        })
    }

    /// The window of plane `k` (0, 1, 2) of a face-vector buffer of this geometry: `n_faces` numbers.
    pub fn plane_windows<'a>(&self, buf: &'a wgpu::Buffer) -> [wgpu::BufferBinding<'a>; 3] {
        let rs = self.prec.bytes() as u64;
        std::array::from_fn(|k| wgpu::BufferBinding { buffer: buf, offset: (k * self.plane_stride) as u64 * rs, size: wgpu::BufferSize::new((self.n_faces.max(1) as u64) * rs) })
    }

    /// The face centres as the neighbours see them ([`Role::Fcn`](super::Role::Fcn)): `fcn`, or the face centres
    /// `fc` on a mesh without coupled faces.
    pub fn fcn_buffer(&self) -> &wgpu::Buffer {
        self.fcn.as_ref().unwrap_or(&self.fc)
    }

    /// Whether some cell has one of the `marks` ([`mark`]).
    pub fn has(&self, marks: u32) -> bool {
        self.marked & marks != 0
    }

    /// Bytes of device memory the geometry takes.
    pub fn bytes(&self) -> usize {
        let rs = self.prec.bytes();
        let warped = self.warped.as_ref().map_or(0, |w| w.place.size() + w.aside.size() + w.more.as_ref().map_or(0, |m| m.size())) as usize;
        rs * (self.n_cells * (4 + 4 * self.layers.is_some() as usize + self.kept_slopes.is_some() as usize)
            + self.plane_stride * (9 + 3 * self.fcn.is_some() as usize)
            + self.n_internal
            + if self.layers.is_some() { self.n_internal.div_ceil(OVER_EDGES) } else { 0 }
            + if self.kept_along_openings.is_some() { self.n_faces - self.n_internal } else { 0 })
            + 4 * (self.n_faces - self.n_internal + self.n_cells)
            + warped
    }
}

/// The number of coupled faces of `m` when all of them are periodic faces of a translation (what the
/// device operators handle: see the module head), else the reason the mesh is refused, in plain words.
pub fn coupled_check(m: &FvMesh) -> Result<usize, String> {
    let Some(c) = m.mesh.coupled() else { return Ok(0) };
    if let Some(cf) = c.faces().iter().find(|cf| !cf.derived) {
        return Err(format!(
            "the mesh has a non-conformal interface (face {}): its two sides see pieces of faces that do not coincide, which the device operators do not model; run the case on the CPU",
            cf.face
        ));
    }
    if c.rotates() {
        return Err("the mesh has a rotational periodic pair: it turns the vectors across the pair, which the device operators do not do; run the case on the CPU (a translational pair is on the device)".into());
    }
    Ok(c.len())
}
