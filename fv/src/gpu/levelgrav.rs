//! The level gravity flux of the VOF step on the device (work package 6c1): [`GpuLevelGravity`] is
//! `TwoPhase::level_gravity_flux` of the CPU ([`crate::vof::inter`]) with its `cut_level`, `level_potential` and
//! [`crate::vof::init::group_level`].
//!
//! | CPU | device |
//! |---|---|
//! | `cut_level` (the local level of a cut cell) | kernel `k_lg_level` ([`GpuLevelGravity::levels`]) |
//! | `init::group_level`, `cell_fraction_below` | the same kernel: regula falsi with the Illinois step on the water volume of the group, every cell clipped exactly by the plane |
//! | `level_potential`, `level_gravity_flux` | kernel `k_lg_face` |
//!
//! # What it computes
//!
//! The flux of the gravity term of the pressure equation on every internal face,
//! `(Φ_n − Φ_o) |S|²/(d·S) rAUf`, with `Φ` the hydrostatic p_rgh of a cell for a level surface at height `l` (the
//! cell's own density and centre height) and `l` the *local level* at the face: the mean of the levels of the cut
//! cells (`1e-10 < α < 1 − 1e-10`) of the two, or, when neither is cut but the cells lie on both sides of
//! `α = ½`, the height of the `α = ½` crossing between the centres. Zero on boundary faces, on faces between cells of
//! equal density when the owner is not cut, and where neither rule gives a level. The level of a cut cell is that of
//! the horizontal plane that holds the water of the cell and of its face neighbours above and below (faces that look
//! up or down by less than 60° from the vertical; a boundary face or a side face counts the cell itself again). It
//! counts by how clearly that column of cells is cut (`CLEARLY_CUT`): the level of a column with a trace of air is only its
//! top, and between two cells of mostly water, or of mostly air, what is left is their force in that fluid alone.
//!
//! # How it differs from the CPU's code, and what is the same
//!
//! The numbers are the CPU's, operation for operation, with these exceptions that change the last digits only:
//!
//! * The group of a cell (its own cell and the neighbours above and below), the height range of each cell, and the
//!   sum of the tetrahedra volumes of each cell (`total` of `cell_fraction_below`) depend on the mesh and the
//!   direction of gravity only. They are made once on the host, in the CPU's order and arithmetic, and uploaded
//!   ([`GpuLevelGravity::new`]); a cell that counts several times in a group (a cell on a wall, in a column of
//!   cells with only the faces above and below) is listed once with its count, and clipped once per evaluation
//!   instead of once per count. The sum of the group's volumes adds `count × term` instead of `term` count times.
//! * The Illinois iteration forms its next point as `lo − f_lo (hi − lo)/(f_hi − f_lo)` (the CPU:
//!   `(lo f_hi − hi f_lo)/(f_hi − f_lo)`, the same point without the cancellation of two large numbers when the
//!   bracket is far from the origin: it matters in 32-bit numbers). It also stops when a new point falls on an end
//!   of the bracket (the precision's limit), and in 32-bit numbers at 2e-7 of the water volume or 2e-6 of the
//!   bracket's span (the CPU's 1e-14 and 1e-13 in 64-bit numbers). The levels agree with the CPU's to 1e-14 of a cell
//!   height in 64-bit numbers and 4e-6 in 32-bit numbers.
//!
//! # Use
//!
//! ```text
//! let lg = GpuLevelGravity::new(&dev, &case.m, settings.gravity, phases.rho_water, phases.rho_air)?;   // once per mesh
//! // in the plan of a pressure corrector, after the density (GpuMixture) and rAUf are made:
//! lg.plan(&dev, &mut enc, &alpha_field, &mixture.rho, &r_auf, &phig)?;     // or plan.extend(&lg.steps(&dev, ..)?)
//! ```
//!
//! `phig` is zero on the boundary faces, so a face array that the plain gravity flux (`−(g·x_f) Δρ |S|²/(d·S) rAUf`)
//! also fills can be swapped for it without touching the rest of the step.
//!
//! # The two kernels
//!
//! `k_lg_level` runs one thread per cell, but only the cut cells compute: the cut cells of a workgroup are gathered
//! into its first threads by a scan in shared memory (no atomics, and the result of a cell does not depend on
//! the thread that computes it), so that a thin free surface through a large mesh does not leave a warp of 32
//! lanes running for one cut cell. A group lives in private arrays of at most [`MAX_GROUP`] distinct cells
//! ([`GpuLevelGravity::new`] refuses a mesh with a larger group by naming the cell). `k_lg_face` runs one thread per
//! face. Both are encoded into the caller's command encoder ([`GpuLevelGravity::plan`]) or as a [`Plan`] to append
//! to one ([`GpuLevelGravity::steps`]): nothing is submitted, and nothing is read back. The first call with a set of
//! buffers makes the bind groups (a few small buffers); the calls after it find them.
//!
//! The kernels bind their own index data to the index roles (the group of every cell, the points of every face and
//! the points: see the head of `levelgrav.wgsl`), so the mesh upload of the operators is not touched. The tables take
//! about 140 bytes per hexahedron in 64-bit numbers (100 in 32-bit numbers: a million cells take 138 and 100 MiB);
//! the largest is the faces' point lists, 48 bytes per hexahedron, which one binding of 128 MiB holds up to about
//! 2.7 million cells (the constructor says so when a table does not fit).

use super::context::{GpuContext, Precision};
use super::field::{GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{FvDevice, Plan, Step};
use super::geom::{geom_key, pack, planes};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

/// The most distinct cells a cell's group may have (the size of the kernel's private arrays).
pub const MAX_GROUP: usize = 32;
/// The most times one cell may count in a group (5 bits of an entry).
const MAX_COUNT: usize = 32;
/// The bits of an entry that hold the cell.
const CELL_BITS: u32 = 27;
/// The cells the host makes the groups of in one piece of work.
const CHUNK: usize = 4096;

/// What the level gravity takes as an input or an output: a [`GpuArray`], a [`GpuField`] (its cell values) or a
/// bare buffer (the numbers as the pipelines of the operators read them: 32 or 64 bits for the precision of the
/// device).
pub trait AsBuf {
    fn as_buf(&self) -> &wgpu::Buffer;
    /// The precision and the number of items, when the holder knows them.
    fn meta(&self) -> Option<(Precision, usize)>;
}

impl AsBuf for wgpu::Buffer {
    fn as_buf(&self) -> &wgpu::Buffer {
        self
    }
    fn meta(&self) -> Option<(Precision, usize)> {
        None
    }
}

impl AsBuf for GpuArray {
    fn as_buf(&self) -> &wgpu::Buffer {
        &self.buf
    }
    fn meta(&self) -> Option<(Precision, usize)> {
        Some((self.prec, self.len * self.comps))
    }
}

impl AsBuf for GpuField {
    fn as_buf(&self) -> &wgpu::Buffer {
        &self.cells.buf
    }
    fn meta(&self) -> Option<(Precision, usize)> {
        Some((self.cells.prec, self.cells.len))
    }
}

/// The direction against gravity (`height_axis` of the CPU's step).
fn height_axis(g: V3) -> V3 {
    let n = norm(g);
    if n < 1e-12 {
        [0.0, 0.0, 1.0]
    } else {
        [-g[0] / n, -g[1] / n, -g[2] / n]
    }
}

/// `init::tet_volume`.
fn tet_volume(t: &[V3; 4]) -> f64 {
    dot(sub(t[1], t[0]), cross(sub(t[2], t[0]), sub(t[3], t[0]))).abs() / 6.0
}

/// The group of cell `c` of `TwoPhase::cut_level` without the repeats: the distinct cells in the order of their first
/// appearance (the cell itself first), and how often each counts.
fn group_of(m: &FvMesh, up: V3, c: usize, out: &mut Vec<(usize, usize)>) {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let ni = m.n_internal();
    out.clear();
    out.push((c, 1));
    for &g in m.mesh.cell_faces(c) {
        let s = sf[g];
        let side = dot(s, up).abs() < 0.5 * norm(s);
        let other = if g >= ni || side {
            c
        } else if own[g] == c {
            nb[g]
        } else {
            own[g]
        };
        match out.iter_mut().find(|e| e.0 == other) {
            Some(e) => e.1 += 1,
            None => out.push((other, 1)),
        }
    }
}

/// The groups of one run of cells: their entries, the number of entries of each cell, the most distinct cells of one.
type Piece = (Vec<u32>, Vec<u32>, usize);

/// What the host makes of a mesh (see the head of `levelgrav.wgsl`).
struct Tables {
    /// Starts of the groups (absolute indices into this array), then the entries.
    group: Vec<u32>,
    /// Starts of the faces' point lists (absolute indices into `fpts`).
    fstart: Vec<u32>,
    fpts: Vec<u32>,
    /// The points as planes.
    points: Vec<f64>,
    /// Per cell, four planes: lowest and highest height of the cell's points, `total`, the volume.
    cell_data: Vec<f64>,
    /// The largest number of distinct cells in a group.
    max_group: usize,
}

fn tables(m: &FvMesh, up: V3, max_group: usize) -> Result<Tables, String> {
    let (nc, nf) = (m.n_cells(), m.mesh.n_faces());
    if nc >= 1 << CELL_BITS {
        return Err(format!("level gravity on the device: {nc} cells, at most {} fit an entry of a group", (1usize << CELL_BITS) - 1));
    }
    // the groups, in pieces of CHUNK cells
    let pieces: Vec<Result<Piece, String>> = (0..nc.div_ceil(CHUNK))
        .into_par_iter()
        .map(|b| {
            let (mut entries, mut counts, mut most) = (Vec::new(), Vec::new(), 0usize);
            let mut list = Vec::new();
            for c in b * CHUNK..((b + 1) * CHUNK).min(nc) {
                group_of(m, up, c, &mut list);
                if list.len() > max_group {
                    return Err(format!(
                        "level gravity on the device: the group of cell {c} (itself and its neighbours above and below) has {} distinct cells, \
                         the kernel's private arrays hold {max_group}; run the level gravity on the CPU for this mesh",
                        list.len()
                    ));
                }
                if let Some(e) = list.iter().find(|e| e.1 > MAX_COUNT) {
                    return Err(format!(
                        "level gravity on the device: cell {c} has {} faces that count it in its group, at most {MAX_COUNT} fit an entry; run the level gravity on the CPU for this mesh",
                        e.1
                    ));
                }
                most = most.max(list.len());
                counts.push(list.len() as u32);
                entries.extend(list.iter().map(|&(cell, k)| cell as u32 | (((k - 1) as u32) << CELL_BITS)));
            }
            Ok((entries, counts, most))
        })
        .collect();
    let mut group: Vec<u32> = Vec::with_capacity(nc + 1 + 4 * nc);
    group.resize(nc + 1, 0);
    let (mut at, mut c, mut max_seen) = (nc + 1, 0usize, 0usize);
    let mut entries: Vec<u32> = Vec::new();
    for piece in pieces {
        let (e, counts, most) = piece?;
        max_seen = max_seen.max(most);
        for k in counts {
            group[c] = at as u32;
            at += k as usize;
            c += 1;
        }
        entries.extend(e);
    }
    group[nc] = at as u32;
    if at >= 1 << 32 {
        return Err("level gravity on the device: the groups do not fit 32-bit indices".into());
    }
    group.extend(entries);
    // the faces' points
    let mut fstart = Vec::with_capacity(nf + 1);
    let mut fpts: Vec<u32> = Vec::new();
    for f in 0..nf {
        fstart.push(fpts.len() as u32);
        fpts.extend(m.mesh.face(f).iter().map(|&p| p as u32));
    }
    if fpts.len() >= 1 << 32 {
        return Err("level gravity on the device: the faces' points do not fit 32-bit indices".into());
    }
    fstart.push(fpts.len() as u32);
    // the height range, `total` and the volume of every cell
    let (pts, cc, fc, vol) = (m.mesh.points(), m.mesh.cell_centres(), m.mesh.face_centres(), m.mesh.cell_volumes());
    let per_cell: Vec<(f64, f64, f64)> = (0..nc)
        .into_par_iter()
        .with_min_len(256)
        .map(|c| {
            let (lo, hi) = m.mesh.cell_face_points(c).map(|p| dot(pts[p], up)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), h| (a.min(h), b.max(h)));
            let mut total = 0.0;
            for &f in m.mesh.cell_faces(c) {
                let fp = m.mesh.face(f);
                for k in 0..fp.len() {
                    total += tet_volume(&[cc[c], fc[f], pts[fp[k]], pts[fp[(k + 1) % fp.len()]]]);
                }
            }
            (lo, hi, total)
        })
        .collect();
    let mut cell_data = vec![0.0; 4 * nc];
    for (c, &(lo, hi, total)) in per_cell.iter().enumerate() {
        cell_data[c] = lo;
        cell_data[nc + c] = hi;
        cell_data[2 * nc + c] = total;
        cell_data[3 * nc + c] = vol[c];
    }
    Ok(Tables { group, fstart, fpts, points: planes(pts), cell_data, max_group: max_seen })
}

/// The level gravity flux of a two-phase case on the device. See the head of this module.
pub struct GpuLevelGravity {
    ctx: Arc<GpuContext>,
    prec: Precision,
    /// The gravity vector and the densities of the phases (as the CPU's `Settings::gravity` and `Phases`).
    pub gravity: V3,
    pub rho_water: f64,
    pub rho_air: f64,
    up: V3,
    n_cells: usize,
    n_faces: usize,
    n_points: usize,
    max_group: usize,
    /// The local level of the cut cells of the last run (the other cells hold what an earlier run left).
    level: GpuArray,
    /// How much those levels count, 0 to 1 (`cut_level`).
    clear: GpuArray,
    group: wgpu::Buffer,
    fstart: wgpu::Buffer,
    fpts: wgpu::Buffer,
    points: wgpu::Buffer,
    cell_data: wgpu::Buffer,
    /// The tolerances of the level iteration: the relative water volume and the relative bracket.
    tol: (f64, f64),
    plans: Mutex<HashMap<[wgpu::Buffer; 4], Plan>>,
    /// The output of [`GpuLevelGravity::flux`].
    scratch: OnceLock<GpuArray>,
}

/// Plans kept (one per set of buffers a caller binds).
const KEEP_PLANS: usize = 8;

impl GpuLevelGravity {
    /// The level gravity of `m` (the mesh `dev` was made from) under `gravity`, for water of density `rho_water` and air
    /// of density `rho_air`. The device holds no points and no faces' point lists, so the host mesh is needed to
    /// make the tables of the level kernel once. Errors: gravity zero (there is no level gravity: use the plain
    /// gravity flux), a mesh that is not the device's, a cell whose group has more than [`MAX_GROUP`] distinct cells
    /// (named), a table that does not fit a storage binding.
    pub fn new(dev: &FvDevice, m: &FvMesh, gravity: V3, rho_water: f64, rho_air: f64) -> Result<GpuLevelGravity, String> {
        Self::new_with_group_limit(dev, m, gravity, rho_water, rho_air, MAX_GROUP)
    }

    /// [`GpuLevelGravity::new`] with a limit of `max_group` distinct cells per group (at most [`MAX_GROUP`]; a small
    /// one makes the error of a mesh with a large group, for tests).
    pub fn new_with_group_limit(dev: &FvDevice, m: &FvMesh, gravity: V3, rho_water: f64, rho_air: f64, max_group: usize) -> Result<GpuLevelGravity, String> {
        if dev.has_periodic_faces() {
            return Err("level gravity is not on the device for a mesh with periodic faces (a cell's faces are read at its own side of the period): run the case on the CPU".into());
        }
        if norm(gravity) == 0.0 {
            return Err("level gravity needs a non-zero gravity (the CPU's `level_gravity()` is off without it): use the plain gravity flux".into());
        }
        if !(rho_water.is_finite() && rho_air.is_finite()) {
            return Err("level gravity: the densities of the phases must be finite".into());
        }
        if max_group == 0 || max_group > MAX_GROUP {
            return Err(format!("level gravity: the group limit must be 1 to {MAX_GROUP}"));
        }
        if geom_key(m) != dev.geom.key {
            return Err("level gravity: the mesh is not the one the device operators were made from".into());
        }
        let ctx = dev.ctx.clone();
        let prec = dev.prec;
        let up = height_axis(gravity);
        let t = tables(m, up, max_group)?;
        let limit = ctx.max_binding_bytes();
        let check = |what: &str, bytes: u64| -> Result<(), String> {
            if bytes > limit {
                Err(format!(
                    "level gravity: {what} of this mesh take {} MiB, over the {} MiB a shader binds in one buffer on {}",
                    bytes >> 20,
                    limit >> 20,
                    ctx.adapter_name
                ))
            } else {
                Ok(())
            }
        };
        let rs = prec.bytes() as u64;
        check("the groups of the cells", 4 * t.group.len() as u64)?;
        check("the faces' point lists", 4 * t.fpts.len() as u64)?;
        check("the points", rs * t.points.len() as u64)?;
        check("the cells' height ranges and volumes", rs * t.cell_data.len() as u64)?;
        let n_points = m.mesh.n_points();
        let tol = match prec {
            Precision::F64 => (1e-14, 1e-13),
            Precision::F32 => (2e-7, 2e-6),
        };
        Ok(GpuLevelGravity {
            prec,
            gravity,
            rho_water,
            rho_air,
            up,
            n_cells: dev.n_cells(),
            n_faces: dev.n_faces(),
            n_points,
            max_group: t.max_group,
            level: dev.cell_scalar("level-gravity-level")?,
            clear: dev.cell_scalar("level-gravity-clear")?,
            group: ctx.storage_from("level-groups", bytemuck::cast_slice(&t.group)),
            fstart: ctx.storage_from("level-face-starts", bytemuck::cast_slice(&t.fstart)),
            fpts: ctx.storage_from("level-face-points", bytemuck::cast_slice(&t.fpts)),
            points: ctx.storage_from("level-points", &pack(prec, &t.points)),
            cell_data: ctx.storage_from("level-cell-data", &pack(prec, &t.cell_data)),
            tol,
            plans: Mutex::new(HashMap::new()),
            scratch: OnceLock::new(),
            ctx,
        })
    }

    /// The largest number of distinct cells in a group of this mesh.
    pub fn max_group(&self) -> usize {
        self.max_group
    }

    /// Bytes of device memory the tables and the levels take.
    pub fn bytes(&self) -> u64 {
        [&self.group, &self.fstart, &self.fpts, &self.points, &self.cell_data].iter().map(|b| b.size()).sum::<u64>() + self.level.bytes() + self.clear.bytes()
    }

    /// The local level of the cut cells (`1e-10 < α < 1 − 1e-10`) of the last run, a device array over the cells.
    /// The other cells hold what an earlier run left there: ask the cells at the free surface.
    pub fn levels(&self) -> &GpuArray {
        &self.level
    }

    fn check(&self, what: &str, b: &impl AsBuf, len: usize) -> Result<(), String> {
        if let Some((p, n)) = b.meta() {
            if p != self.prec || n != len {
                return Err(format!("level gravity: {what} must be {len} numbers in {:?}, it has {n} in {p:?}", self.prec));
            }
        }
        let need = (len * self.prec.bytes()) as u64;
        if b.as_buf().size() < need {
            return Err(format!("level gravity: {what} has {} bytes, {need} are needed ({len} numbers in {:?})", b.as_buf().size(), self.prec));
        }
        Ok(())
    }

    fn make(&self, dev: &FvDevice, alpha: &wgpu::Buffer, rho: &wgpu::Buffer, r_auf: &wgpu::Buffer, phig: &wgpu::Buffer) -> Result<Plan, String> {
        let (nc, nf) = (self.n_cells, self.n_faces);
        let up = self.up;
        let g = norm(self.gravity);
        let mut plan = Plan::new();
        plan.push(Step::Dispatch(dev.op(
            "k_lg_level",
            &[Cst, Cfc, Cc, Fc],
            &[(Own, &self.group), (Nbr, &self.fstart), (Fpat, &self.fpts), (Ia, alpha), (Ib, &self.points), (Ic, &self.cell_data), (Oa, &self.level.buf), (Ob, &self.clear.buf)],
            &[up[0], up[1], up[2], self.tol.0, self.tol.1, crate::vof::inter::CLEARLY_CUT],
            &[self.n_points as u32],
            nc,
        )?));
        plan.push(Step::Dispatch(dev.op(
            "k_lg_face",
            &[Own, Nbr, Cc, Sf, Dlt],
            &[(Ia, rho), (Ib, alpha), (Ic, &self.level.buf), (Id, r_auf), (Ie, &self.clear.buf), (Oa, phig)],
            &[up[0], up[1], up[2], g, self.rho_water, self.rho_air],
            &[],
            nf,
        )?));
        Ok(plan)
    }

    /// The two dispatches that make the gravity flux `phig` (every face, zero on the boundary faces) from the phase
    /// fraction `alpha` and the density `rho` of the cells and `r_auf` (rAU of the faces; the flux is scaled by it,
    /// internal faces) as a [`Plan`] to append to the caller's: the levels of the cut cells, then the faces. Nothing
    /// runs here; the plan is made on the first call with a set of buffers and found again by the calls after it.
    /// `alpha` may be a [`GpuField`] (its cells), a [`GpuArray`] or a bare buffer, as the others.
    pub fn steps(&self, dev: &FvDevice, alpha: &impl AsBuf, rho: &impl AsBuf, r_auf: &impl AsBuf, phig: &impl AsBuf) -> Result<Plan, String> {
        if dev.prec != self.prec || dev.n_cells() != self.n_cells || dev.n_faces() != self.n_faces {
            return Err("level gravity: the device operators are not the ones (mesh and precision) it was made for".into());
        }
        self.check("alpha", alpha, self.n_cells)?;
        self.check("the density", rho, self.n_cells)?;
        self.check("rAUf", r_auf, self.n_faces)?;
        self.check("the output", phig, self.n_faces)?;
        let key = [alpha.as_buf().clone(), rho.as_buf().clone(), r_auf.as_buf().clone(), phig.as_buf().clone()];
        let mut plans = self.plans.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(p) = plans.get(&key) {
            return Ok(p.clone());
        }
        let plan = self.make(dev, &key[0], &key[1], &key[2], &key[3])?;
        if plans.len() >= KEEP_PLANS {
            plans.clear();
        }
        plans.insert(key, plan.clone());
        Ok(plan)
    }

    /// Encode the gravity flux into the caller's command encoder (see [`GpuLevelGravity::steps`]); nothing is
    /// submitted.
    pub fn plan(&self, dev: &FvDevice, enc: &mut wgpu::CommandEncoder, alpha: &impl AsBuf, rho: &impl AsBuf, r_auf: &impl AsBuf, phig: &impl AsBuf) -> Result<(), String> {
        let plan = self.steps(dev, alpha, rho, r_auf, phig)?;
        dev.encode(enc, &plan.steps);
        Ok(())
    }

    /// The gravity flux of every face as a vector, from the device arrays: one submission and one read-back (for
    /// tests and benchmarks; a flow step uses [`GpuLevelGravity::plan`]).
    pub fn flux(&self, dev: &FvDevice, alpha: &impl AsBuf, rho: &impl AsBuf, r_auf: &impl AsBuf) -> Result<Vec<f64>, String> {
        if self.scratch.get().is_none() {
            let _ = self.scratch.set(dev.face_scalar("level-gravity-flux")?);
        }
        let out = self.scratch.get().expect("set above");
        let plan = self.steps(dev, alpha, rho, r_auf, out)?;
        self.ctx.guarded(|| {
            dev.run(&plan);
            out.download()
        })
    }
}
