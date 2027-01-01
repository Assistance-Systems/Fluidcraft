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
    /// Whether the flow carries it ([`ScalarField::carried`]): stands in the table beside a fixed value, where there is no gradient.
    pub(crate) carried: bool,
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
            carried: false,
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
        let table: Vec<f64> = bcs
            .iter()
            .flat_map(|b| {
                let (k, g) = bc_code(b);
                [k, if self.carried && *b == Bc::Fixed { 1.0 } else { g }]
            })
            .collect();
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

    /// Write the values of the boundary faces `first..first + values.len()` (the rest stay as they are): a boundary
    /// value that follows time, such as the synthetic turbulence of an inlet.
    pub fn set_boundary_range(&self, first: usize, values: &[f64]) -> Result<(), String> {
        if first + values.len() > self.boundary.len {
            return Err(format!("the boundary faces {first}..{} are past the {} the field has", first + values.len(), self.boundary.len));
        }
        let bytes = pack(self.boundary.prec, values);
        self.boundary.ctx.write(&self.boundary.buf, (first * self.boundary.prec.bytes()) as u64, &bytes);
        Ok(())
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
        self.carried = f.carried;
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
