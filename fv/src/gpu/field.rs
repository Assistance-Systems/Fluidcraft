//! Fields and matrices on the device.
//!
//! * [`GpuArray`]: `comps` numbers per item (1: a scalar, 3: a vector) for `len` cells or faces,
//!   in the precision of the device operators, as one storage buffer. A vector is stored in
//!   *planes* (all x components, then all y, then all z, see [`GpuGeom`](super::GpuGeom) for why:
//!   coalesced loads, no padding, the same code in 32- and 64-bit numbers).
//! * [`GpuField`]: a [`ScalarField`] on the device: the cell values, the values on the boundary faces,
//!   the condition of each patch, and the old time levels (as [`ScalarField::old`] and `old_old`).
//!   The conditions are those of [`Bc`]: fixed value, zero gradient, a given gradient, empty.
//! * [`DeviceMatrix`]: an [`LduMatrix`] on the device (`diag`, `upper`, `lower`, `source`), which the
//!   assembly kernels fill and [`FvDevice::solve`](super::FvDevice::solve) solves without the matrix
//!   going through the host.

use super::context::{GpuContext, Precision};
use super::geom::{from_planes, pack, planes, unpack};
use crate::field::{Bc, ScalarField};
use crate::matrix::LduMatrix;
use fluidcraft_mesh::V3;
use std::sync::Arc;

/// `len` items of `comps` numbers each (1 or 3) on the device. `Clone` shares the buffer.
#[derive(Clone)]
pub struct GpuArray {
    pub ctx: Arc<GpuContext>,
    pub prec: Precision,
    pub buf: wgpu::Buffer,
    pub len: usize,
    pub comps: usize,
}

impl GpuArray {
    /// A zeroed array. It is an error if the buffer is larger than a shader can bind.
    pub fn new(ctx: &Arc<GpuContext>, prec: Precision, label: &str, len: usize, comps: usize) -> Result<GpuArray, String> {
        if !ctx.supports(prec) {
            return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
        }
        let bytes = (len * comps * prec.bytes()) as u64;
        if bytes > ctx.max_binding_bytes() {
            return Err(format!("{label}: {len} items of {comps} numbers take {} MiB, over the {} MiB a shader binds in one buffer on {}", bytes >> 20, ctx.max_binding_bytes() >> 20, ctx.adapter_name));
        }
        Ok(GpuArray { ctx: ctx.clone(), prec, buf: ctx.storage(label, bytes), len, comps })
    }

    /// Bytes of the numbers.
    pub fn bytes(&self) -> u64 {
        (self.len * self.comps * self.prec.bytes()) as u64
    }

    /// A buffer the array can be copied to for reading it with the convergence scalars of a solve
    /// ([`SolveAround::read`](super::SolveAround)).
    pub fn staging(&self) -> wgpu::Buffer {
        self.ctx.staging("array-stage", self.bytes())
    }

    /// Write `data` (`len * comps` numbers, a vector as planes) to the device.
    pub fn upload(&self, data: &[f64]) -> Result<(), String> {
        if data.len() != self.len * self.comps {
            return Err(format!("{} numbers for an array of {} items of {}", data.len(), self.len, self.comps));
        }
        let bytes = pack(self.prec, data);
        self.ctx.write(&self.buf, 0, &bytes);
        Ok(())
    }

    /// Write vectors to a 3-component array.
    pub fn upload_vectors(&self, v: &[V3]) -> Result<(), String> {
        if self.comps != 3 || v.len() != self.len {
            return Err(format!("{} vectors for an array of {} items of {}", v.len(), self.len, self.comps));
        }
        self.upload(&planes(v))
    }

    /// Read the numbers back (waits for the device), a vector as planes.
    pub fn download(&self) -> Result<Vec<f64>, String> {
        let bytes = self.ctx.read_bytes(&self.buf, 0, self.bytes())?;
        Ok(unpack(self.prec, &bytes))
    }

    /// Read a 3-component array back as vectors.
    pub fn download_vectors(&self) -> Result<Vec<V3>, String> {
        if self.comps != 3 {
            return Err(format!("an array of {} numbers per item has no vectors", self.comps));
        }
        Ok(from_planes(&self.download()?))
    }
}

/// Pack independent arrays into one host-visible buffer. Slots are consumed by name so that
/// optional history and model fields never shift the interpretation of later arrays.
#[derive(Default)]
pub(super) struct Readback<'a> {
    arrays: Vec<&'a GpuArray>,
}

pub(super) struct Slot(usize);

impl Slot {
    pub(super) fn take(self, values: &mut [Vec<f64>]) -> Vec<f64> {
        std::mem::take(&mut values[self.0])
    }
}

pub(super) struct FieldSlots<'a> {
    cells: Slot,
    boundary: Slot,
    bcs: &'a [Bc],
    old: Option<Slot>,
    old_old: Option<Slot>,
}

impl FieldSlots<'_> {
    pub(super) fn restore(self, values: &mut [Vec<f64>], f: &mut ScalarField) {
        f.cells = self.cells.take(values);
        f.boundary = self.boundary.take(values);
        self.bcs.clone_into(&mut f.bcs);
        f.old = self.old.map(|s| s.take(values));
        f.old_old = self.old_old.map(|s| s.take(values));
    }
}

impl<'a> Readback<'a> {
    pub(super) fn array(&mut self, a: &'a GpuArray) -> Slot {
        let slot = Slot(self.arrays.len());
        self.arrays.push(a);
        slot
    }

    pub(super) fn field(&mut self, f: &'a GpuField) -> FieldSlots<'a> {
        FieldSlots {
            cells: self.array(&f.cells),
            boundary: self.array(&f.boundary),
            bcs: &f.bcs,
            old: f.has_old.then(|| self.array(&f.old)),
            old_old: f.has_old_old.then(|| self.array(&f.old_old)),
        }
    }

    pub(super) fn read(self) -> Result<Vec<Vec<f64>>, String> {
        // Bound the extra staging allocation on big meshes. An individual array larger
        // than the budget still fits its device and is copied alone, as in download().
        self.read_with_limit(32 << 20)
    }

    fn read_with_limit(self, budget: u64) -> Result<Vec<Vec<f64>>, String> {
        let mut pending = self.arrays.as_slice();
        let mut out = Vec::with_capacity(pending.len());
        while let Some(first) = pending.first() {
            let ctx = &first.ctx;
            let limit = budget.min(ctx.limits.max_buffer_size);
            let mut bytes = first.bytes();
            let mut count = 1;
            for a in &pending[1..] {
                if !Arc::ptr_eq(ctx, &a.ctx) || bytes + a.bytes() > limit {
                    break;
                }
                bytes += a.bytes();
                count += 1;
            }
            let (chunk, rest) = pending.split_at(count);
            pending = rest;
            if bytes == 0 {
                out.resize_with(out.len() + count, Vec::new);
                continue;
            }
            let raw = ctx.guarded(|| {
                let stage = ctx.staging("field readback", bytes);
                let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("field readback") });
                let mut offset = 0;
                for a in chunk {
                    // F32 and F64 lengths are always multiples of the four-byte copy alignment.
                    if a.bytes() != 0 {
                        enc.copy_buffer_to_buffer(&a.buf, 0, &stage, offset, a.bytes());
                        offset += a.bytes();
                    }
                }
                ctx.submit(enc);
                super::context::read_staging(ctx, &stage, bytes as usize)
            })?;
            let mut offset = 0;
            for a in chunk {
                let end = offset + a.bytes() as usize;
                out.push(unpack(a.prec, &raw[offset..end]));
                offset = end;
            }
        }
        Ok(out)
    }
}

/// The kind of a boundary condition as the kernels read it, and its gradient.
pub fn bc_code(bc: &Bc) -> (f64, f64) {
    match bc {
        Bc::Fixed => (0.0, 0.0),
        Bc::ZeroGradient => (1.0, 0.0),
        Bc::Gradient(g) => (2.0, *g),
        Bc::Empty => (3.0, 0.0),
    }
}

/// A [`ScalarField`] on the device. The kernels read `cells`, `boundary` and the condition table;
/// the old levels are the time levels of [`GpuField::has_old`] and `has_old_old` (the buffers are
/// always there, the flags say whether they hold a level, as the options of [`ScalarField`]).
pub struct GpuField {
    pub name: String,
    pub cells: GpuArray,
    /// One value per boundary face (face `f` is `boundary[f - n_internal]`).
    pub boundary: GpuArray,
    /// One condition per patch (the host's copy of the table the kernels read).
    pub bcs: Vec<Bc>,
    pub(crate) bc_table: wgpu::Buffer,
    pub old: GpuArray,
    pub old_old: GpuArray,
    pub has_old: bool,
    pub has_old_old: bool,
}

impl GpuField {
    pub(crate) fn new(ctx: &Arc<GpuContext>, prec: Precision, name: &str, n_cells: usize, n_boundary: usize, bcs: Vec<Bc>) -> Result<GpuField, String> {
        let mut f = GpuField {
            name: name.into(),
            cells: GpuArray::new(ctx, prec, name, n_cells, 1)?,
            boundary: GpuArray::new(ctx, prec, &format!("{name}-boundary"), n_boundary, 1)?,
            old: GpuArray::new(ctx, prec, &format!("{name}-old"), n_cells, 1)?,
            old_old: GpuArray::new(ctx, prec, &format!("{name}-old-old"), n_cells, 1)?,
            bc_table: ctx.storage(&format!("{name}-conditions"), (2 * bcs.len().max(1) * prec.bytes()) as u64),
            bcs: Vec::new(),
            has_old: false,
            has_old_old: false,
        };
        f.set_conditions(bcs);
        Ok(f)
    }

    /// Set the conditions of the patches (the boundary values of fixed patches are set with
    /// [`GpuField::set_boundary`]).
    pub fn set_conditions(&mut self, bcs: Vec<Bc>) {
        let prec = self.cells.prec;
        let table: Vec<f64> = bcs.iter().flat_map(|b| {
            let (k, g) = bc_code(b);
            [k, g]
        }).collect();
        if !table.is_empty() {
            self.cells.ctx.write(&self.bc_table, 0, &pack(prec, &table));
        }
        self.bcs = bcs;
    }

    /// Make patch `k` fixed or change its condition.
    pub fn set_condition(&mut self, k: usize, bc: Bc) {
        let mut v = self.bcs.clone();
        v[k] = bc;
        self.set_conditions(v);
    }

    /// Write the values of all boundary faces.
    pub fn set_boundary(&self, values: &[f64]) -> Result<(), String> {
        self.boundary.upload(values)
    }

    /// Write the cell values.
    pub fn set_cells(&self, values: &[f64]) -> Result<(), String> {
        self.cells.upload(values)
    }

    /// Copy the field's cell values, boundary values, conditions and old levels to `f`.
    pub fn to_host(&self, f: &mut ScalarField) -> Result<(), String> {
        f.cells = self.cells.download()?;
        f.boundary = self.boundary.download()?;
        f.bcs = self.bcs.clone();
        f.old = if self.has_old { Some(self.old.download()?) } else { None };
        f.old_old = if self.has_old_old { Some(self.old_old.download()?) } else { None };
        Ok(())
    }

    /// Write `f` to the device: the values, the conditions and the old levels it has.
    pub fn load(&mut self, f: &ScalarField) -> Result<(), String> {
        if f.cells.len() != self.cells.len || f.boundary.len() != self.boundary.len {
            return Err(format!("the field has {} cells and {} boundary faces, the device field {} and {}", f.cells.len(), f.boundary.len(), self.cells.len, self.boundary.len));
        }
        self.cells.upload(&f.cells)?;
        self.boundary.upload(&f.boundary)?;
        self.set_conditions(f.bcs.clone());
        self.has_old = f.old.is_some();
        self.has_old_old = f.old_old.is_some();
        if let Some(o) = &f.old {
            self.old.upload(o)?;
        }
        if let Some(o) = &f.old_old {
            self.old_old.upload(o)?;
        }
        Ok(())
    }
}

/// An [`LduMatrix`] on the device: the diagonal, the coefficients of the owner's and the
/// neighbour's rows on each inner face, and the right-hand side.
#[derive(Clone)]
pub struct DeviceMatrix {
    pub diag: GpuArray,
    pub upper: GpuArray,
    pub lower: GpuArray,
    pub source: GpuArray,
}

impl DeviceMatrix {
    pub(crate) fn new(ctx: &Arc<GpuContext>, prec: Precision, n_cells: usize, n_internal: usize) -> Result<DeviceMatrix, String> {
        Ok(DeviceMatrix {
            diag: GpuArray::new(ctx, prec, "diag", n_cells, 1)?,
            upper: GpuArray::new(ctx, prec, "upper", n_internal, 1)?,
            lower: GpuArray::new(ctx, prec, "lower", n_internal, 1)?,
            source: GpuArray::new(ctx, prec, "source", n_cells, 1)?,
        })
    }

    /// Write a host matrix to the device.
    pub fn upload(&self, a: &LduMatrix) -> Result<(), String> {
        self.diag.upload(&a.diag)?;
        self.upper.upload(&a.upper)?;
        self.lower.upload(&a.lower)?;
        self.source.upload(&a.source)
    }

    /// Read the matrix back (waits for the device).
    pub fn download(&self) -> Result<LduMatrix, String> {
        Ok(LduMatrix { diag: self.diag.download()?, upper: self.upper.download()?, lower: self.lower.download()?, source: self.source.download()? })
    }
}

// Exercise chunk boundaries with a tiny budget, including a single larger array.
// Odd F32 lengths must work without padding between consecutive copies.
#[cfg(test)]
#[test]
fn packed_readback_splits_without_reordering() {
    let ctx = match crate::gpu::context() {
        Ok(ctx) => ctx,
        Err(e) => {
            assert!(std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_none(), "GPU required: {e}");
            return;
        }
    };
    let a = GpuArray::new(&ctx, Precision::F32, "small", 3, 1).unwrap();
    let b = GpuArray::new(&ctx, Precision::F32, "large", 7, 1).unwrap();
    let empty = GpuArray::new(&ctx, Precision::F32, "empty", 0, 1).unwrap();
    let c = GpuArray::new(&ctx, if ctx.f64 { Precision::F64 } else { Precision::F32 }, "tail", 1, 1).unwrap();
    a.upload(&[1.0, -2.0, 3.0]).unwrap();
    b.upload(&[4.5; 7]).unwrap();
    c.upload(&[-0.5]).unwrap();
    let mut batch = Readback::default();
    let slots = [&a, &empty, &c, &b, &a].map(|x| batch.array(x));
    let before = crate::gpu::stats();
    let mut data = batch.read_with_limit(20).unwrap();
    let cost = crate::gpu::stats().since(before);
    assert_eq!((cost.submits, cost.readbacks), (3, 3));
    let arrays = slots.map(|s| s.take(&mut data));
    assert_eq!(arrays, [vec![1.0, -2.0, 3.0], vec![], vec![-0.5], vec![4.5; 7], vec![1.0, -2.0, 3.0]]);
}
