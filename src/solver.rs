//! Lattice Boltzmann solver.
//!
//! * D3Q19 (TRT) or D3Q27 (cumulant), shifted populations in single or double precision
//! * TRT collision with the "magic" parameter Λ = 3/16, optional Smagorinsky LES
//! * fused pull-streaming, parallel over grid rows (rayon)
//! * curved walls by linear interpolated bounce-back (Bouzidi et al. 2001) using exact
//!   wall distances from the geometry
//! * forces on bodies by momentum exchange
//! * velocity faces by velocity bounce-back (moving-wall form, exact mass flux),
//!   pressure faces by regularised non-equilibrium extrapolation,
//!   plus periodic, symmetry (free-slip) and no-slip wall faces

use crate::geometry::{Grid, Shape, V3};
use crate::case::Precision;
use crate::lattice::{Lat, Lattice, D3Q19, D3Q27, Q19, Q27, QMAX};
use rayon::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Face {
    Periodic,
    /// Free-slip mirror plane located on the outer cell face.
    Symmetry,
    /// No-slip wall located half a cell outside the last fluid layer.
    Wall,
    /// Prescribed velocity, imposed half a cell inside the outermost layer (velocity bounce-back).
    Velocity,
    /// Fixed density ρ = 1 on the outermost layer, zero-gradient velocity.
    Pressure,
}

impl Face {
    fn is_layer(self) -> bool {
        matches!(self, Face::Wall | Face::Velocity | Face::Pressure)
    }
}

pub const FLUID: u8 = 0;
pub const WALL: u8 = 1;
pub const BODY: u8 = 2;
pub const VEL: u8 = 3;
pub const PRES: u8 = 4;

#[inline(always)]
pub fn is_solid(f: u8) -> bool {
    f == WALL || f == BODY
}


pub struct Obstacle {
    pub shape: Box<dyn Shape>,
    /// Include this obstacle in the force measurement.
    pub measure: bool,
}

/// Velocity (lattice units) as a function of physical position: used for velocity faces and
/// for the initial condition.
pub type VelocityFn = Box<dyn Fn(V3) -> [f64; 3] + Send + Sync>;

/// Collision model (and with it the velocity set).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Collision {
    /// Two-relaxation-time on D3Q19, with the regularised Smagorinsky variant for LES.
    /// Validated for laminar flow.
    #[default]
    Trt,
    /// Cumulant collision on D3Q27 (Geier et al. 2015), built for very low viscosity.
    Cumulant,
}

pub struct Setup {
    pub grid: Grid,
    pub collision: Collision,
    /// `faces[axis][0 = min side, 1 = max side]`
    pub faces: [[Face; 2]; 3],
    /// Kinematic viscosity in lattice units.
    pub nu: f64,
    /// Smagorinsky constant; `None` disables the LES model.
    pub smagorinsky: Option<f64>,
    pub obstacles: Vec<Obstacle>,
    pub velocity: VelocityFn,
    /// Ramp the boundary velocity up smoothly over this many steps (0 = start at full speed).
    pub ramp_steps: usize,
    /// Use the incompressible equilibrium of He & Luo (1997): density acts only as pressure,
    /// which removes the O(Ma²) density error of the standard model in steady flow.
    pub incompressible: bool,
    /// Sponge layer `(width in cells, extra lattice viscosity at the face)` along every
    /// velocity and pressure face. It damps the pressure waves and eddies that would otherwise
    /// reflect off the domain boundaries, which matters close to τ = 1/2.
    pub sponge: Option<(usize, f64)>,
    /// Store and compute the populations in single (f32) or double (f64) precision.
    pub precision: Precision,
}

/// A pressure-face cell and the interior cell it extrapolates from.
pub(crate) struct Bc {
    pub(crate) idx: usize,
    pub(crate) inner: usize,
}

/// The pressure faces of a lattice with fluid at rest outside.
struct Still<'a> {
    grid: Grid,
    faces: &'a [[Face; 2]; 3],
    flags: &'a [u8],
    mirror: &'a [[u8; QMAX]; 8],
    inc: bool,
    bcs: &'a [Bc],
}

#[derive(Clone, Copy)]
pub(crate) struct Relax {
    pub(crate) wp: f64,
    pub(crate) wm: f64,
    pub(crate) tau0: f64,
    pub(crate) cs2: f64,
    pub(crate) les: bool,
    pub(crate) inc: bool,
}

/// Density and velocity from momentum density (the incompressible model's velocity is `j`).
#[inline(always)]
fn eq_state_f64(rho: f64, j: [f64; 3], inc: bool) -> (f64, [f64; 3]) {
    if inc {
        (rho, j)
    } else {
        let inv = 1.0 / rho;
        (rho, [j[0] * inv, j[1] * inv, j[2] * inv])
    }
}

const MAGIC: f64 = 3.0 / 16.0;

fn omega_minus(tau: f64, lambda: f64) -> f64 {
    1.0 / (lambda / (tau - 0.5) + 0.5)
}

mod k32 {
    type R = f32;
    include!("solver/kernel.rs");
    include!("solver/carry.rs");
}

mod k64 {
    type R = f64;
    include!("solver/kernel.rs");
    include!("solver/carry.rs");
}

pub(crate) mod carried;
pub use carried::{everywhere, Amount, Behind, Carried, Course, OfWall, Place, Source};
use carried::Cargo;
pub(crate) mod eddies;
pub(crate) mod gusts;
mod inlet;
pub(crate) mod means;
pub use means::{Looks, Mean, OverTime};
mod mirrors;
pub use gusts::Gusts;
pub(crate) mod surface;
pub use surface::{SurfLink, SurfLinks};
pub(crate) mod walls;
pub use walls::{Motion, Mouth, MovingSurface, MovingWalls, RoughSurface};
pub(crate) mod wall_law;
use wall_law::WallLaw;
pub(crate) mod zones;
pub use zones::{Act, Action, Disk, ForceZone, Load, ZoneLoad};
use zones::ZoneTable;

/// Populations in the precision the run computes with.
#[derive(Clone, Debug, PartialEq)]
pub enum Pops {
    Single(Vec<f32>),
    Double(Vec<f64>),
}

impl Pops {
    pub fn zeros(p: Precision, n: usize) -> Pops {
        match p {
            Precision::Single => Pops::Single(vec![0.0; n]),
            Precision::Double => Pops::Double(vec![0.0; n]),
        }
    }

    pub fn precision(&self) -> Precision {
        match self {
            Pops::Single(_) => Precision::Single,
            Pops::Double(_) => Precision::Double,
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Pops::Single(v) => v.len(),
            Pops::Double(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Bytes per stored value.
    pub fn width(&self) -> usize {
        match self {
            Pops::Single(_) => 4,
            Pops::Double(_) => 8,
        }
    }

    /// Value `k`, widened to f64.
    #[inline]
    pub fn at(&self, k: usize) -> f64 {
        match self {
            Pops::Single(v) => v[k] as f64,
            Pops::Double(v) => v[k],
        }
    }

    /// The `q` values of `cell`, widened to f64.
    #[inline]
    pub fn cell(&self, cell: usize, q: usize, out: &mut [f64]) {
        match self {
            Pops::Single(v) => out[..q].iter_mut().zip(&v[cell * q..(cell + 1) * q]).for_each(|(o, x)| *o = *x as f64),
            Pops::Double(v) => out[..q].copy_from_slice(&v[cell * q..(cell + 1) * q]),
        }
    }

    /// Overwrite the `q` values of `cell` (rounded when the storage is single precision).
    #[inline]
    pub fn set_cell(&mut self, cell: usize, q: usize, val: &[f64]) {
        match self {
            Pops::Single(v) => v[cell * q..(cell + 1) * q].iter_mut().zip(val).for_each(|(o, x)| *o = *x as f32),
            Pops::Double(v) => v[cell * q..(cell + 1) * q].copy_from_slice(&val[..q]),
        }
    }

    /// Add to value `k`.
    pub(crate) fn add(&mut self, k: usize, by: f64) {
        match self {
            Pops::Single(v) => v[k] = (f64::from(v[k]) + by) as f32,
            Pops::Double(v) => v[k] += by,
        }
    }

    /// Give the fluid in `cell` the momentum `gets`.
    fn push(&mut self, cell: usize, lat: &Lat, gets: V3) {
        for d in 0..lat.q {
            let by = 3.0 * lat.w64[d] * (0..3).map(|a| f64::from(lat.c[d][a]) * gets[a]).sum::<f64>();
            match self {
                Pops::Single(v) => v[cell * lat.q + d] += by as f32,
                Pops::Double(v) => v[cell * lat.q + d] += by,
            }
        }
    }

    /// Copy cell `from_cell` of `from` (same precision or not) into `cell`.
    #[inline]
    pub fn copy_cell(&mut self, cell: usize, from: &Pops, from_cell: usize, q: usize) {
        let (a, b) = (cell * q..(cell + 1) * q, from_cell * q..(from_cell + 1) * q);
        match (self, from) {
            (Pops::Single(d), Pops::Single(s)) => d[a].copy_from_slice(&s[b]),
            (Pops::Double(d), Pops::Double(s)) => d[a].copy_from_slice(&s[b]),
            (d, s) => {
                let mut t = [0f64; QMAX];
                s.cell(from_cell, q, &mut t);
                d.set_cell(cell, q, &t);
            }
        }
    }

    /// Make this a copy of `o`, converting precision if they differ.
    pub fn assign(&mut self, o: &Pops) {
        match (self, o) {
            (Pops::Single(d), Pops::Single(s)) => d.copy_from_slice(s),
            (Pops::Double(d), Pops::Double(s)) => d.copy_from_slice(s),
            (Pops::Single(d), Pops::Double(s)) => d.iter_mut().zip(s).for_each(|(a, b)| *a = *b as f32),
            (Pops::Double(d), Pops::Single(s)) => d.iter_mut().zip(s).for_each(|(a, b)| *a = *b as f64),
        }
    }

    /// The values when they are stored in single precision.
    pub fn single(&self) -> Option<&[f32]> {
        match self {
            Pops::Single(v) => Some(v),
            Pops::Double(_) => None,
        }
    }

    /// Mutable [`Pops::single`].
    pub fn single_mut(&mut self) -> Option<&mut [f32]> {
        match self {
            Pops::Single(v) => Some(v),
            Pops::Double(_) => None,
        }
    }

    /// Little-endian bytes in the storage precision (the checkpoint format).
    pub fn to_le_bytes(&self) -> Vec<u8> {
        match self {
            Pops::Single(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
            Pops::Double(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
        }
    }

    /// Read [`Pops::to_le_bytes`] for `n` values; the precision follows from the length.
    pub fn from_le_bytes(b: &[u8], n: usize) -> Option<Pops> {
        if b.len() == n * 4 {
            Some(Pops::Single(b.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect()))
        } else if b.len() == n * 8 {
            Some(Pops::Double(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()))
        } else {
            None
        }
    }

    /// The values in single precision (borrowed when they already are).
    pub fn to_f32(&self) -> std::borrow::Cow<'_, [f32]> {
        match self {
            Pops::Single(v) => std::borrow::Cow::Borrowed(v),
            Pops::Double(v) => std::borrow::Cow::Owned(v.iter().map(|x| *x as f32).collect()),
        }
    }

    /// Overwrite the `q` values of `n` cells in parallel: `cell(k)`, which rises with k, from `f(made, k, out)`, which writes
    /// them in f64, or says false to leave the cell as it is. `made` is what `make` gave for the k of the piece, up to `each`
    /// of them.
    pub(crate) fn set_cells<M>(
        &mut self,
        q: usize,
        n: usize,
        cell: impl Fn(usize) -> usize + Sync,
        each: usize,
        make: impl Fn(std::ops::Range<usize>) -> M + Sync,
        f: impl Fn(&M, usize, &mut [f64]) -> bool + Sync,
    ) {
        /// `v` in pieces that hold the cells of up to `each` k: those, the first cell in the piece, and the piece.
        fn pieces<T>(v: &mut [T], q: usize, n: usize, cell: impl Fn(usize) -> usize, each: usize) -> Vec<(std::ops::Range<usize>, usize, &mut [T])> {
            let (mut rest, mut from, mut out) = (v, 0, vec![]);
            for a in (0..n).step_by(each.max(1)) {
                let b = (a + each.max(1)).min(n);
                let to = cell(b - 1) + 1;
                let (piece, more) = rest.split_at_mut((to - from) * q);
                out.push((a..b, from, piece));
                (rest, from) = (more, to);
            }
            out
        }
        match self {
            Pops::Single(v) => pieces(v, q, n, &cell, each).into_par_iter().for_each(|(ks, from, piece)| {
                let (made, mut t) = (make(ks.clone()), [0f64; QMAX]);
                for k in ks {
                    if f(&made, k, &mut t[..q]) {
                        piece[(cell(k) - from) * q..][..q].iter_mut().zip(&t).for_each(|(o, x)| *o = *x as f32);
                    }
                }
            }),
            Pops::Double(v) => pieces(v, q, n, &cell, each).into_par_iter().for_each(|(ks, from, piece)| {
                let made = make(ks.clone());
                for k in ks {
                    f(&made, k, &mut piece[(cell(k) - from) * q..][..q]);
                }
            }),
        }
    }

    /// Set every cell in parallel from `f(cell, out)`, which writes `q` values in f64.
    pub fn fill_cells(&mut self, q: usize, f: impl Fn(usize, &mut [f64]) + Sync) {
        match self {
            Pops::Single(v) => v.par_chunks_mut(q).enumerate().for_each(|(idx, cell)| {
                let mut t = [0f64; QMAX];
                for (k, x) in cell.iter().enumerate() {
                    t[k] = *x as f64;
                }
                f(idx, &mut t[..q]);
                cell.iter_mut().zip(&t).for_each(|(o, x)| *o = *x as f32);
            }),
            Pops::Double(v) => v.par_chunks_mut(q).enumerate().for_each(|(idx, cell)| f(idx, cell)),
        }
    }
}

pub struct Solver {
    pub grid: Grid,
    pub faces: [[Face; 2]; 3],
    pub(crate) src: Pops,
    pub(crate) dst: Pops,
    pub flags: Vec<u8>,
    pub(crate) bnd: Vec<u32>,
    pub(crate) qs: Vec<[f32; QMAX]>,
    pub(crate) bcs: Vec<Bc>,
    /// whether the fluid outside the pressure faces is at rest ([`Solver::calm_outside`])
    pub(crate) calm: bool,
    /// per boundary cell and incoming direction: the velocity of a link through a velocity face
    /// (inlet.rs; at the midpoint of the link where the flow through the face is even), and that of
    /// the wall a link meets (walls.rs)
    pub(crate) uv: Vec<[[f32; 3]; QMAX]>,
    /// the walls that move
    pub(crate) walls: MovingWalls,
    /// whether any does, or slides for the friction of the law of the wall, or lets fluid through
    pub(crate) moving: bool,
    /// what comes through each of the walls' mouths
    pub(crate) mouths: Vec<walls::Blows>,
    /// the links of those that draw fluid in
    pub(crate) drawn: Vec<walls::Drawn>,
    /// the cells beside the walls that take that friction (wall_law.rs)
    pub(crate) law: WallLaw,
    /// extra viscosity per cell (sponge layer); empty when there is no sponge
    pub(crate) nu_extra: Vec<f32>,
    /// what the strain has that is no eddy's ([`Solver::set_shear_improved`])
    pub(crate) steady: eddies::Steady,
    /// the flow over time ([`Solver::keep_means`])
    pub(crate) means: means::Means,
    mirror: [[u8; QMAX]; 8],
    /// Velocity set (D3Q19 for TRT, D3Q27 for the cumulant collision).
    pub lat: &'static Lat,
    pub collision: Collision,
    pub(crate) relax: Relax,
    pub nu: f64,
    pub time: usize,
    pub(crate) ramp_steps: usize,
    /// Force on measured bodies during the last step (lattice units).
    pub force: [f64; 3],
    /// Moment of that force about [`Solver::moment_ref`] (lattice units: force times cells).
    pub torque: [f64; 3],
    /// The point moments are taken about (physical position, m).
    pub moment_ref: V3,
    pub boundary_cells: usize,
    /// The obstacles the flags were voxelised from, kept so a refinement level can be rebuilt
    /// over a different box.
    pub(crate) obstacles: Vec<Obstacle>,
    /// The flow at the start, kept for the same: the law of the wall takes the way that the stream goes from it.
    pub(crate) stream: std::sync::Arc<VelocityFn>,
    /// The wall links of the measured bodies that name their surfaces; empty when none does.
    pub(crate) surf: SurfLinks,
    /// See [`Solver::surface_loads`].
    pub(crate) surf_loads: Vec<[f64; 6]>,
    /// The gusts that come in with the wind, for each face they do ([`Solver::set_gusts`]).
    pub(crate) gusts: Vec<gusts::GustFace>,
    /// The volumes in which something acts on the fluid, on this grid ([`Solver::set_zones`]).
    pub(crate) zones: ZoneTable,
    /// What the fluid carries ([`Solver::set_carried`]).
    pub(crate) cargo: Cargo,
}

/// Middle of the bounding box of the measured obstacles (the default point moments are taken
/// about), or of the grid when there are none with finite bounds.
fn measured_centre(obstacles: &[Obstacle], g: &Grid) -> V3 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for o in obstacles.iter().filter(|o| o.measure) {
        let (a, b) = o.shape.bounds();
        if (0..3).all(|k| a[k].is_finite() && b[k].is_finite()) {
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]);
                hi[k] = hi[k].max(b[k]);
            }
        }
    }
    if lo[0].is_finite() {
        [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]))
    } else {
        let n = [g.nx, g.ny, g.nz];
        [0, 1, 2].map(|k| g.origin[k] + 0.5 * (n[k] as f64 - 1.0) * g.dx)
    }
}

/// Neighbour of cell `p` at offset `sign * c`, honouring periodic and symmetry faces.
/// Returns the cell index and the mask of axes that were mirrored.
#[inline(always)]
pub(crate) fn resolve(dims: [usize; 3], faces: &[[Face; 2]; 3], p: [usize; 3], c: [i32; 3], sign: i32) -> (usize, usize) {
    let mut q = [0i64; 3];
    let mut mask = 0usize;
    for a in 0..3 {
        let n = dims[a] as i64;
        let mut v = p[a] as i64 + (sign * c[a]) as i64;
        if v < 0 {
            match faces[a][0] {
                Face::Periodic => v += n,
                Face::Symmetry => {
                    v = 0;
                    mask |= 1 << a;
                }
                _ => v = 0,
            }
        } else if v >= n {
            match faces[a][1] {
                Face::Periodic => v -= n,
                Face::Symmetry => {
                    v = n - 1;
                    mask |= 1 << a;
                }
                _ => v = n - 1,
            }
        }
        q[a] = v;
    }
    ((q[0] + dims[0] as i64 * (q[1] + dims[1] as i64 * q[2])) as usize, mask)
}

/// `owner` value of a cell that belongs to no obstacle.
pub const NO_OWNER: u16 = u16::MAX;

/// Flag every cell of the grid: boundary layers first (wall > pressure > velocity where they
/// meet), then obstacles by voxelisation (a cell is solid when its centre is inside a shape).
/// Returns the flags and, per cell, the index of the obstacle that owns it ([`NO_OWNER`] for
/// none). This is the whole "mesh" of the lattice; [`Solver::new`] builds on it, and the mesh
/// view uses it without allocating populations.
pub fn classify(g: &Grid, faces: &[[Face; 2]; 3], obstacles: &[Obstacle]) -> (Vec<u8>, Vec<u16>) {
    let n = g.n();
    let dims = g.dims();
    let mut flags = vec![FLUID; n];
    for (kind, flag) in [(Face::Velocity, VEL), (Face::Pressure, PRES), (Face::Wall, WALL)] {
        for a in 0..3 {
            for s in 0..2 {
                if faces[a][s] != kind {
                    continue;
                }
                let layer = if s == 0 { 0 } else { dims[a] - 1 };
                flags.par_iter_mut().enumerate().for_each(|(idx, f)| {
                    if g.coords3(idx)[a] == layer {
                        *f = flag;
                    }
                });
            }
        }
    }
    let mut owner = vec![NO_OWNER; n];
    for (k, ob) in obstacles.iter().enumerate() {
        ob.shape.prepare(g);
        let flag = if ob.measure { BODY } else { WALL };
        for c in ob.shape.voxelize(g) {
            if !(flags[c] == WALL && owner[c] == NO_OWNER) {
                flags[c] = flag;
                owner[c] = k as u16;
            }
        }
    }
    (flags, owner)
}

/// Sponge viscosity at cell `c`: grows quadratically to `numax` over `w` cells towards every
/// velocity and pressure face, zero elsewhere. On cells `coarser` times as large as those it is
/// given for, it is physically as deep and as strong: the plane of a face lies half a cell inside
/// the outermost layer on both.
pub fn sponge_at(dims: [usize; 3], faces: &[[Face; 2]; 3], c: [usize; 3], w: usize, numax: f64, coarser: usize) -> f64 {
    let (w, coarser) = (w as f64, coarser as f64);
    let mut v = 0f64;
    for a in 0..3 {
        for side in 0..2 {
            if !matches!(faces[a][side], Face::Velocity | Face::Pressure) {
                continue;
            }
            let d = if side == 0 { c[a] } else { dims[a] - 1 - c[a] };
            let d = ((d as f64 - 0.5) * coarser + 0.5).max(0.0);
            if d < w {
                let t = (w - d) / w;
                v = v.max(numax / coarser * t * t);
            }
        }
    }
    v
}

/// How much the flow changed over one time step: root-mean-square change of density and of
/// each velocity component over the fluid cells (lattice units). The lattice Boltzmann
/// counterpart of a pressure-based solver's residuals: they fall as a steady flow settles and
/// level off at the flow's own unsteadiness.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Residuals {
    pub rho: f64,
    pub u: [f64; 3],
}

impl Residuals {
    /// From sums of (Δρ², Δux², Δuy², Δuz², cell count).
    pub fn from_sums(s: [f64; 5]) -> Residuals {
        let n = s[4].max(1.0);
        Residuals { rho: (s[0] / n).sqrt(), u: [(s[1] / n).sqrt(), (s[2] / n).sqrt(), (s[3] / n).sqrt()] }
    }
}

/// How far the velocities at the boundaries have come up at `time`, over `steps` from nothing to their full size.
pub(crate) fn ramp(time: usize, steps: usize) -> f32 {
    if steps == 0 {
        return 1.0;
    }
    let t = (time as f32 / steps as f32).min(1.0);
    (0.5 * std::f32::consts::PI * t).sin().powi(2)
}

impl Solver {
    pub fn new(setup: Setup) -> Solver {
        Solver::with_moving_walls(setup, &MovingWalls::default())
    }

    /// [`Solver::new`] with walls that move. What `walls` has for sides of the domain that are no walls, and for obstacles
    /// that are not there, does nothing.
    pub fn with_moving_walls(setup: Setup, walls: &MovingWalls) -> Solver {
        let lat: &'static Lat = match setup.collision {
            Collision::Trt => &D3Q19,
            Collision::Cumulant => &D3Q27,
        };
        let g = setup.grid;
        let n = g.n();
        let dims = g.dims();
        let faces = setup.faces;
        for (a, f) in faces.iter().enumerate() {
            assert_eq!(f[0] == Face::Periodic, f[1] == Face::Periodic, "axis {a}: periodic faces must come in pairs");
            for s in 0..2 {
                if f[s].is_layer() {
                    assert!(dims[a] >= 3, "axis {a} too thin for a boundary layer");
                }
            }
        }

        // 1.–2. boundary layers and obstacles
        let (flags, owner) = classify(&g, &faces, &setup.obstacles);
        const NONE: u16 = NO_OWNER;

        // 3. wall distances for every fluid→solid link, and velocities for those to velocity faces and walls that move
        let inlet = inlet::Inlet::of(&setup);
        let moving = !walls.is_empty() || walls.law;
        let mirror = lat.mirror_table();
        let mirrors = mirrors::Mirrors::of(&g, &faces);
        let around = wall_law::Around { grid: &g, faces: &faces, lat, flags: &flags, mirror: &mirror, mirrors: &mirrors, obstacles: &setup.obstacles, stream: &setup.velocity };
        let links: Vec<_> = (0..n)
            .into_par_iter()
            .filter_map(|idx| {
                if flags[idx] != FLUID {
                    return None;
                }
                let p = g.coords3(idx);
                let mut q = [0.5f32; QMAX];
                let mut uv = [[0f32; 3]; QMAX];
                let mut any = false;
                let mut met = vec![];
                for i in 1..lat.q {
                    let (nb, mirrored) = resolve(dims, &faces, p, lat.c[i], -1);
                    if flags[nb] == VEL {
                        any = true;
                        uv[i] = inlet.link(p, g.coords3(nb), mirrored, lat.c[i]).map(|v| v as f32);
                        continue;
                    }
                    if !is_solid(flags[nb]) {
                        continue;
                    }
                    any = true;
                    let d = lat.opp[i];
                    let a = g.center(p[0], p[1], p[2]);
                    let b = [
                        a[0] + lat.c[d][0] as f64 * g.dx,
                        a[1] + lat.c[d][1] as f64 * g.dx,
                        a[2] + lat.c[d][2] as f64 * g.dx,
                    ];
                    let t = match owner[nb] {
                        NONE => 0.5,
                        k => mirrors.hit(&*setup.obstacles[k as usize].shape, a, b).unwrap_or(0.5),
                    };
                    q[d] = (t as f32).clamp(1e-3, 1.0);
                    if moving {
                        met.push(walls::WallLink { i, from: a, to: b, t: q[d] as f64, nb: g.coords3(nb), owner: owner[nb] });
                    }
                }
                let own = walls::velocities(walls, &faces, dims, &setup.obstacles, &mirrors, &met);
                if setup.smagorinsky.is_some() {
                    walls::settle_slots(lat, |i| is_solid(flags[resolve(dims, &faces, p, lat.c[i], 1).0]), &mut q);
                }
                for (l, u) in met.iter_mut().zip(own) {
                    uv[l.i] = u.map(|v| v as f32);
                    l.t = q[lat.opp[l.i]] as f64;
                }
                let mouths = walls::mouths(walls, &setup.obstacles, &mirrors, g.dx, &met, |i| lat.w64[i]);
                // (beside a cell with the flag `WALL`)
                let side = met.iter().any(|l| l.owner == NO_OWNER || !setup.obstacles[l.owner as usize].measure);
                let rough = if walls.law { walls::roughness(walls, &faces, dims, &setup.obstacles, &mirrors, &met, |i| lat.w64[i]) } else { None };
                // (what lets fluid through has no friction)
                let law = (walls.law && mouths.is_empty()).then(|| around.cell(idx, p, &met, rough.as_ref())).flatten().map(|(cell, reads, links)| ((cell, reads), links, side));
                any.then_some((idx, q, uv, law, mouths))
            })
            .collect();
        let mouths = walls::Blows::all(walls, &setup.obstacles, g.dx, links.iter().map(|l| (l.0, g.coords3(l.0), &l.4[..])));
        let mut bnd = vec![u32::MAX; n];
        let mut qs = Vec::with_capacity(links.len());
        let mut uvs = Vec::with_capacity(links.len());
        let mut law = WallLaw::default();
        let mut drawn = vec![];
        for (idx, mut q, mut uv, beside, through) in links {
            bnd[idx] = qs.len() as u32;
            for b in &through {
                let mouth = &mouths[b.mouth];
                q[lat.opp[b.i]] = walls::HALF_WAY;
                uv[b.i] = mouth.on(b, lat.c[b.i].map(f64::from), lat.w64[b.i]).map(|v| v as f32);
                if mouth.draws() {
                    drawn.push(walls::Drawn::new(idx, qs.len(), b.i, uv[b.i]));
                }
            }
            if let Some((cell, links, side)) = beside {
                let own: Vec<[f32; 3]> = links.iter().map(|l| uv[lat.opp[l.d as usize]]).collect();
                law.push(cell, qs.len(), links, own.into_iter(), side);
            }
            qs.push(q);
            uvs.push(uv);
        }
        law.open(&g, &faces);
        // the same links once more, each on its named surface (none unless a measured obstacle names any)
        let surf = SurfLinks::build(&g, &faces, lat, &flags, &owner, &bnd, &qs, &mirror, &setup.obstacles, &mirrors);
        law.meet(&surf, lat);

        // 4. pressure-face cells and their interior partner (velocity faces need no cells of
        //    their own: they act through the links of the neighbouring fluid cells)
        let mut bcs = Vec::new();
        for (idx, &f) in flags.iter().enumerate() {
            if f != PRES {
                continue;
            }
            let c = g.coords3(idx);
            let mut ic = c;
            for a in 0..3 {
                let lo = if faces[a][0].is_layer() { 1 } else { 0 };
                let hi = if faces[a][1].is_layer() { dims[a] - 2 } else { dims[a] - 1 };
                ic[a] = c[a].clamp(lo, hi);
            }
            bcs.push(Bc { idx, inner: g.idx(ic[0], ic[1], ic[2]) });
        }

        // 5. initial state: equilibrium at the prescribed velocity (or at rest when ramping)
        let s = if setup.ramp_steps > 0 { 0.0 } else { 1.0 };
        let mut src = Pops::zeros(setup.precision, n * lat.q);
        src.fill_cells(lat.q, |idx, cell| {
            if is_solid(flags[idx]) {
                return;
            }
            let c = g.coords3(idx);
            let v = (setup.velocity)(g.center(c[0], c[1], c[2]));
            let u = [v[0] * s, v[1] * s, v[2] * s];
            let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
            for (i, x) in cell.iter_mut().enumerate() {
                *x = lat.geq64(i, 0.0, 1.0, u, usq);
            }
        });
        let dst = src.clone();

        let nu_extra: Vec<f32> = match setup.sponge {
            None => Vec::new(),
            Some((w, numax)) => (0..n)
                .into_par_iter()
                .map(|idx| sponge_at(dims, &faces, g.coords3(idx), w, numax, 1) as f32)
                .collect(),
        };

        let tau0 = 3.0 * setup.nu + 0.5;
        assert!(tau0 > 0.5, "viscosity must be positive");
        // TRT "magic" parameter: 3/16 puts half-way walls exactly mid-link for any viscosity
        let lambda = MAGIC;
        let relax = Relax {
            wp: 1.0 / tau0,
            wm: omega_minus(tau0, lambda),
            tau0,
            cs2: setup.smagorinsky.map(|c| c * c).unwrap_or(0.0),
            les: setup.smagorinsky.is_some(),
            inc: setup.incompressible && setup.collision == Collision::Trt,
        };

        Solver {
            grid: g,
            faces,
            src,
            dst,
            flags,
            boundary_cells: qs.len(),
            bnd,
            qs,
            bcs,
            uv: uvs,
            walls: walls.clone(),
            moving,
            mouths,
            drawn,
            law,
            nu_extra,
            mirror,
            lat,
            collision: setup.collision,
            relax,
            nu: setup.nu,
            time: 0,
            ramp_steps: setup.ramp_steps,
            force: [0.0; 3],
            torque: [0.0; 3],
            moment_ref: measured_centre(&setup.obstacles, &g),
            obstacles: setup.obstacles,
            stream: std::sync::Arc::new(setup.velocity),
            surf,
            surf_loads: vec![],
            gusts: vec![],
            zones: ZoneTable::default(),
            cargo: Cargo::default(),
            steady: Default::default(),
            means: Default::default(),
            calm: false,
        }
    }

    /// Where the fluid begins and ends, m: the grid without the layers of its outer faces.
    pub(crate) fn room(&self) -> (V3, V3) {
        let (lo, hi) = zones::ends(&self.grid);
        let layer = |a: usize, side: usize| if self.faces[a][side].is_layer() { self.grid.dx } else { 0.0 };
        (std::array::from_fn(|a| lo[a] + layer(a, 0)), std::array::from_fn(|a| hi[a] - layer(a, 1)))
    }

    /// Let `zones` act on the fluid from now on, in place of those that did. Their laws and loads
    /// are in the lattice units of a grid `level` times coarser than this one (0: this one's), whose
    /// fluid fills `room`, and `loads` are how hard their disks push, when it is no longer what they
    /// started with.
    pub(crate) fn lay_zones(&mut self, zones: std::sync::Arc<Vec<ForceZone>>, level: u32, room: (V3, V3), loads: Option<&[Load]>) {
        self.zones = ZoneTable::new(&self.grid, &self.flags, zones, level, room, loads);
    }

    /// Let `zones` act on the fluid from now on (their laws in this grid's lattice units), in
    /// place of those that did.
    pub fn set_zones(&mut self, zones: Vec<ForceZone>) {
        self.lay_zones(std::sync::Arc::new(zones), 0, self.room(), None);
    }

    /// What each zone does to the flow now, over the cells `counted` says yes to.
    pub(crate) fn zone_loads_in(&self, counted: impl Fn(usize) -> bool + Sync) -> Vec<ZoneLoad> {
        self.zones.act_on(counted, |i| {
            let (rho, u) = self.moments64(i);
            (if self.relax.inc { 1.0 } else { rho }, u)
        })
    }

    /// What each zone does to the flow now (lattice units), in the order they were given.
    pub fn zone_loads(&self) -> Vec<ZoneLoad> {
        self.zone_loads_in(|_| true)
    }

    /// Make the streaming buffer a copy of the current populations (after they were changed
    /// from outside the step).
    pub(crate) fn sync_buffers(&mut self) {
        self.dst.assign(&self.src);
    }

    pub fn tau(&self) -> f64 {
        self.relax.tau0
    }

    /// The precision the populations are stored and computed in.
    pub fn precision(&self) -> Precision {
        self.src.precision()
    }

    /// Current boundary-velocity ramp factor (0 → 1).
    pub fn ramp(&self) -> f32 {
        self.ramp_at(self.time)
    }

    pub(crate) fn ramp_at(&self, time: usize) -> f32 {
        ramp(time, self.ramp_steps)
    }

    /// Advance one time step.
    pub fn step(&mut self) {
        self.blow(self.time + 1);
        self.draw();
        self.slide(self.ramp_at(self.time + 1) as f64);
        match self.collision {
            Collision::Trt => self.step_impl::<Q19>(),
            Collision::Cumulant => self.step_impl::<Q27>(),
        }
        self.give();
    }

    fn step_impl<L: Lattice>(&mut self) {
        let ramp = self.ramp_at(self.time + 1) as f64;
        let c = k32::Ctx {
            grid: self.grid,
            faces: self.faces,
            flags: &self.flags,
            bnd: &self.bnd,
            qs: &self.qs,
            mirror: &self.mirror,
            relax: self.relax,
            uv: &self.uv,
            moving: self.moving,
            tight: self.carries(),
            nu_extra: &self.nu_extra,
            ramp,
            bcs: if self.calm { &[] } else { &self.bcs },
            moment_ref: self.moment_ref_cells(),
            zones: &self.zones,
            follows: self.steady.follows,
        };
        let steady = &mut self.steady.strain;
        let (mut force, mut torque) = match (&self.src, &mut self.dst) {
            (Pops::Single(s), Pops::Single(d)) => k32::step::<L>(&c, s, d, steady),
            (Pops::Double(s), Pops::Double(d)) => {
                let c = k64::Ctx { grid: c.grid, faces: c.faces, flags: c.flags, bnd: c.bnd, qs: c.qs, mirror: c.mirror, relax: c.relax, uv: c.uv, moving: c.moving, tight: c.tight, nu_extra: c.nu_extra, ramp, bcs: c.bcs, moment_ref: c.moment_ref, zones: c.zones, follows: c.follows };
                k64::step::<L>(&c, s, d, steady)
            }
            _ => unreachable!("both population buffers share one precision"),
        };
        if !self.surf.links.is_empty() {
            // from the populations the step just read
            let (t, flags, mr) = (&self.surf, &self.flags, self.moment_ref_cells());
            let push = |l: &SurfLink| if self.moving { ramp * self.wall_push(l) } else { 0.0 };
            self.surf_loads = match &self.src {
                Pops::Single(s) => surface::regroup(&t.links, t.groups(), &self.grid, self.lat.c, mr, |_, l| k32::surface_m::<L>(s, flags, l) + push(l)),
                Pops::Double(s) => surface::regroup(&t.links, t.groups(), &self.grid, self.lat.c, mr, |_, l| k64::surface_m::<L>(s, flags, l) + push(l)),
            };
        }
        walls::less_own(&self.mouths, ramp * ramp, self.moment_ref_cells(), &mut force, &mut torque, &mut self.surf_loads);
        self.still_sides::<L>();
        self.carry::<L>(ramp);
        self.time += 1;
        std::mem::swap(&mut self.src, &mut self.dst);
        self.force = force;
        self.torque = torque;
    }

    /// What the motion of the wall adds to the population that comes back along the link `l`, when it moves at full speed
    /// (nothing in a cell the step skips).
    pub(crate) fn wall_push(&self, l: &SurfLink) -> f64 {
        let cell = l.cell as usize;
        if self.flags[cell] != FLUID {
            return 0.0;
        }
        let i = self.lat.opp[l.d as usize];
        let (c, u) = (self.lat.c[i], self.uv[self.bnd[cell] as usize][i]);
        let cu: f64 = (0..3).map(|a| f64::from(c[a]) * f64::from(u[a])).sum();
        6.0 * self.lat.w64[i] * cu * if l.q < 0.5 { 1.0 } else { 0.5 / f64::from(l.q) }
    }

    /// Say that the fluid outside the pressure faces is at rest: what comes in through them then comes straight in, with the pressure that is
    /// left when it has got its speed. It has the velocity of the cell beside it otherwise, as the wind along an open side of a tunnel must,
    /// and the pressure of the surroundings.
    ///
    /// Without it nothing holds the air of a room that is open all round. It comes in with the draught that is there, and with a push of its
    /// own for nothing: a draught that an eddy leaves behind grows until it blows the plume of a fire over.
    pub fn calm_outside(&mut self) {
        self.calm = true;
    }

    /// What the cells outside the pressure faces hold after the step that has not been taken yet, where the fluid there is at rest.
    fn still_sides<L: Lattice>(&mut self) {
        let s = Still { grid: self.grid, faces: &self.faces, flags: &self.flags, mirror: &self.mirror, inc: self.relax.inc, bcs: if self.calm { &self.bcs } else { &[] } };
        match &mut self.dst {
            Pops::Single(f) => k32::still_faces::<L>(&s, f),
            Pops::Double(f) => k64::still_faces::<L>(&s, f),
        }
    }

    /// Lay the sponge out again as if the outer faces were `faces`: a face given as periodic
    /// there gets none.
    pub(crate) fn set_sponge(&mut self, faces: [[Face; 2]; 3], w: usize, numax: f64, coarser: usize) {
        let (g, dims) = (self.grid, self.grid.dims());
        let any = faces.iter().flatten().any(|f| matches!(f, Face::Velocity | Face::Pressure));
        let n = if any { g.n() } else { 0 };
        self.nu_extra = (0..n).into_par_iter().map(|i| sponge_at(dims, &faces, g.coords3(i), w, numax, coarser) as f32).collect();
    }

    /// [`Solver::moment_ref`] in cell indices of this grid (cell centres sit at whole numbers).
    pub(crate) fn moment_ref_cells(&self) -> [f64; 3] {
        let g = &self.grid;
        [0, 1, 2].map(|a| (self.moment_ref[a] - g.origin[a]) / g.dx)
    }

    /// Names of the surfaces [`Solver::surface_loads`] has a row for: those of the measured obstacles that
    /// name their surfaces ([`Shape::surface_names`]), in obstacle order.
    pub fn surface_names(&self) -> &[String] {
        &self.surf.names
    }

    /// Per named surface, then one row for wall links on no named surface: the force on it and the moment
    /// of that force about [`Solver::moment_ref`] during the last step, `[Fx, Fy, Fz, Tx, Ty, Tz]` in
    /// lattice units with lever arms in cells. Empty when no measured obstacle names its surfaces, or
    /// before the first step.
    ///
    /// The pressure in it is gauge pressure (relative to the density 1), as in [`Solver::force`] and
    /// [`Solver::torque`], which the rows add up to: an open patch carries no load in a fluid at rest, and
    /// neither does a body cut by a symmetry face, standing on a wall or reaching the ghost layer of a
    /// refined level (a link that starts in a ghost cell is in neither).
    pub fn surface_loads(&self) -> &[[f64; 6]] {
        &self.surf_loads
    }

    /// The wall links behind [`Solver::surface_loads`], each with the row it adds to.
    pub fn surface_links(&self) -> &[SurfLink] {
        &self.surf.links
    }

    /// How many of [`Solver::surface_links`] are on no named surface (the last row).
    pub fn unassigned_links(&self) -> usize {
        self.surf.unassigned
    }

    /// The populations (restart state), `lat.q` per cell, in the run's precision.
    pub fn populations(&self) -> &Pops {
        &self.src
    }

    /// Restore populations saved with [`Solver::populations`]; the length must match. A state
    /// saved in the other precision is converted.
    pub fn set_populations(&mut self, f: &Pops, time: usize) -> Result<(), String> {
        if f.len() != self.src.len() {
            return Err(format!("the saved state has {} values, this grid needs {}", f.len(), self.src.len()));
        }
        self.src.assign(f);
        self.dst.assign(f);
        self.time = time;
        Ok(())
    }

    /// How fast the fluid goes along the walls that take the friction of the law of the wall, for a run that goes on from
    /// here: nothing where no wall does.
    pub fn wall_speeds(&self) -> Vec<f64> {
        self.law.speeds.iter().flatten().map(|v| f64::from(*v)).collect()
    }

    /// Go on with `speeds` as [`Solver::wall_speeds`] had them; without them, with those of the fluid beside the walls.
    pub fn set_wall_speeds(&mut self, speeds: Option<&[f64]>) {
        let had = speeds.filter(|s| s.len() == 3 * self.law.speeds.len()).unwrap_or(&[]);
        self.law.speeds.fill([wall_law::UNSEEN; 3]);
        self.law.speeds.iter_mut().zip(had.chunks_exact(3)).for_each(|(v, s)| *v = [0, 1, 2].map(|a| s[a] as f32));
    }

    /// Change of the flow over the last step (after at least one step).
    pub fn residuals(&self) -> Residuals {
        const PART: usize = 4096;
        let add = |x: [f64; 5], y: [f64; 5]| std::array::from_fn(|k| x[k] + y[k]);
        // part by part, so that the last digits do not follow which thread took what
        let parts: Vec<[f64; 5]> = self
            .flags
            .par_chunks(PART)
            .enumerate()
            .map(|(k, flags)| {
                (k * PART..).zip(flags).filter(|(_, &f)| f == FLUID).fold([0.0; 5], |s, (i, _)| {
                    let a = self.moments_in(&self.src, i);
                    let b = self.moments_in(&self.dst, i);
                    let d = [a.0 - b.0, a.1[0] - b.1[0], a.1[1] - b.1[1], a.1[2] - b.1[2]];
                    add(s, [d[0] * d[0], d[1] * d[1], d[2] * d[2], d[3] * d[3], 1.0])
                })
            })
            .collect();
        Residuals::from_sums(parts.into_iter().fold([0.0; 5], add))
    }

    /// Density and velocity of a cell of `p`, computed in the storage precision.
    #[inline]
    fn moments_in(&self, p: &Pops, idx: usize) -> (f64, [f64; 3]) {
        let (rho, v) = self.moments_held(p, idx);
        // where something acts on the fluid the populations hold the velocity it leaves with
        (rho, self.zones.at(idx).map_or(v, |l| l.recover(v)))
    }

    /// Density and velocity that the populations of a fluid cell hold.
    fn moments_held(&self, p: &Pops, idx: usize) -> (f64, [f64; 3]) {
        let q = self.lat.q;
        match p {
            Pops::Single(v) => k32::moments(self.lat.c, &v[idx * q..(idx + 1) * q], self.relax.inc),
            Pops::Double(v) => k64::moments(self.lat.c, &v[idx * q..(idx + 1) * q], self.relax.inc),
        }
    }

    /// Density and velocity of a cell (lattice units).
    pub fn moments(&self, idx: usize) -> (f32, [f32; 3]) {
        let (r, u) = self.moments64(idx);
        (r as f32, u.map(|v| v as f32))
    }

    /// [`Solver::moments`] without rounding to single precision.
    pub fn moments64(&self, idx: usize) -> (f64, [f64; 3]) {
        if is_solid(self.flags[idx]) {
            return (1.0, [0.0; 3]);
        }
        self.moments_in(&self.src, idx)
    }

    /// Density and velocity of fluid cell `idx` from its populations `s` (lattice units), e.g.
    /// ones read back from the GPU.
    pub fn moments_of(&self, idx: usize, s: &[f32]) -> (f32, [f32; 3]) {
        let (r, v) = k32::moments(self.lat.c, &s[..self.lat.q], self.relax.inc);
        let u = self.zones.at(idx).map_or(v, |l| l.recover(v));
        (r as f32, u.map(|v| v as f32))
    }

    /// Density and velocity fields for the whole grid.
    pub fn fields(&self) -> (Vec<f32>, Vec<[f32; 3]>) {
        (0..self.grid.n()).into_par_iter().map(|i| self.moments(i)).unzip()
    }

    /// Overwrite the state with equilibrium populations at the density and velocity that `f`
    /// gives at each cell centre (lattice units). Solid cells are left alone. Used to start a
    /// run from an initial field instead of from rest.
    pub fn set_equilibrium(&mut self, f: impl Fn(V3) -> (f64, [f64; 3]) + Sync) {
        let (g, lat, flags, inc, zones) = (self.grid, self.lat, &self.flags, self.relax.inc, &self.zones);
        self.src.fill_cells(lat.q, |idx, cell| {
            if is_solid(flags[idx]) {
                return;
            }
            let c = g.coords3(idx);
            let (rho, u) = f(g.center(c[0], c[1], c[2]));
            let u = zones.at(idx).map_or(u, |l| l.after(u));
            let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
            let rho_eq = if inc { 1.0 } else { rho };
            for (i, x) in cell.iter_mut().enumerate() {
                *x = lat.geq64(i, rho - 1.0, rho_eq, u, usq);
            }
        });
        self.dst.assign(&self.src);
    }

    /// Add the velocity that `f` gives at each cell centre (lattice units) to a flow in equilibrium, which every run starts
    /// with. Solid cells are left alone.
    pub fn stir(&mut self, f: impl Fn(V3) -> [f64; 3] + Sync) {
        let (g, lat, flags, inc) = (self.grid, self.lat, &self.flags, self.relax.inc);
        self.src.fill_cells(lat.q, |idx, cell| {
            if is_solid(flags[idx]) {
                return;
            }
            let c = g.coords3(idx);
            let more = f(g.center(c[0], c[1], c[2]));
            let (rho, was) = k64::moments(lat.c, cell, inc);
            let is: [f64; 3] = std::array::from_fn(|a| was[a] + more[a]);
            let rho = if inc { 1.0 } else { rho };
            let at = |i: usize, u: [f64; 3]| lat.geq64(i, 0.0, rho, u, u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
            for (i, x) in cell.iter_mut().enumerate() {
                *x += at(i, is) - at(i, was);
            }
        });
        self.dst.assign(&self.src);
    }

    /// Density and velocity at a physical point by trilinear interpolation (lattice units).
    /// Points outside the grid take the nearest boundary value. Solid cells count as fluid at
    /// rest for the velocity (no slip) and are left out of the density.
    pub fn sample_moments(&self, p: V3) -> (f64, [f64; 3]) {
        let g = &self.grid;
        let dims = g.dims();
        let f: [f64; 3] = std::array::from_fn(|a| ((p[a] - g.origin[a]) / g.dx).clamp(0.0, (dims[a] - 1) as f64));
        let i0 = std::array::from_fn::<usize, 3, _>(|a| (f[a].floor() as usize).min(dims[a].saturating_sub(2)));
        let (mut rho, mut rw, mut u, mut uw) = (0.0, 0.0, [0.0f64; 3], 0.0);
        for dz in 0..2 {
            for dy in 0..2 {
                for dx in 0..2 {
                    let d = [dx, dy, dz];
                    let c: [usize; 3] = std::array::from_fn(|a| (i0[a] + d[a]).min(dims[a] - 1));
                    let w: f64 = (0..3)
                        .map(|a| {
                            let t = f[a] - i0[a] as f64;
                            if d[a] == 1 {
                                t
                            } else {
                                1.0 - t
                            }
                        })
                        .product();
                    if w <= 0.0 {
                        continue;
                    }
                    let idx = g.idx(c[0], c[1], c[2]);
                    uw += w;
                    if !is_solid(self.flags[idx]) {
                        let (r, v) = self.moments64(idx);
                        rho += w * r;
                        rw += w;
                        for a in 0..3 {
                            u[a] += w * v[a];
                        }
                    }
                }
            }
        }
        let rho = if rw > 0.0 { rho / rw } else { 1.0 };
        (rho, if uw > 0.0 { u.map(|v| v / uw) } else { [0.0; 3] })
    }

    /// The eight cells [`Solver::sample_moments`] reads the flow at a physical point from.
    pub fn cells_around(&self, p: V3) -> [usize; 8] {
        let g = &self.grid;
        let d = g.dims();
        let first: [usize; 3] = std::array::from_fn(|a| (((p[a] - g.origin[a]) / g.dx).clamp(0.0, (d[a] - 1) as f64).floor() as usize).min(d[a].saturating_sub(2)));
        std::array::from_fn(|n| {
            let c: [usize; 3] = std::array::from_fn(|a| (first[a] + (n >> a & 1)).min(d[a] - 1));
            g.idx(c[0], c[1], c[2])
        })
    }

    /// Density at a physical point by trilinear interpolation over fluid cells only.
    pub fn sample_rho(&self, p: V3) -> Option<f64> {
        let g = &self.grid;
        let f = [
            (p[0] - g.origin[0]) / g.dx,
            (p[1] - g.origin[1]) / g.dx,
            (p[2] - g.origin[2]) / g.dx,
        ];
        let i0 = f.map(|v| v.floor() as i64);
        let dims = g.dims();
        let (mut sum, mut wsum) = (0.0, 0.0);
        for dz in 0..2 {
            for dy in 0..2 {
                for dx in 0..2 {
                    let c = [i0[0] + dx, i0[1] + dy, i0[2] + dz];
                    if (0..3).any(|a| c[a] < 0 || c[a] >= dims[a] as i64) {
                        continue;
                    }
                    let w = [dx, dy, dz]
                        .iter()
                        .enumerate()
                        .map(|(a, &d)| {
                            let t = f[a] - i0[a] as f64;
                            if dims[a] == 1 {
                                0.5
                            } else if d == 1 {
                                t
                            } else {
                                1.0 - t
                            }
                        })
                        .product::<f64>();
                    let idx = g.idx(c[0] as usize, c[1] as usize, c[2] as usize);
                    if self.flags[idx] == FLUID && w > 0.0 {
                        sum += w * self.moments64(idx).0;
                        wsum += w;
                    }
                }
            }
        }
        (wsum > 0.0).then(|| sum / wsum)
    }

    /// Total mass in fluid cells (for conservation checks).
    pub fn mass(&self) -> f64 {
        (0..self.grid.n())
            .into_par_iter()
            .filter(|&i| !is_solid(self.flags[i]))
            .map(|i| self.moments64(i).0)
            .sum()
    }

    /// Number of solid cells flagged as measured body.
    pub fn body_cells(&self) -> usize {
        self.flags.iter().filter(|&&f| f == BODY).count()
    }
}

/// Forward chimera step along one axis: populations at velocity −1, 0, +1 become the
/// central moments of order 0, 1, 2 about `u`.
#[inline(always)]
fn chimera(m: f64, z: f64, p: f64, u: f64) -> (f64, f64, f64) {
    let (sum, diff) = (m + p, p - m);
    let k0 = sum + z;
    (k0, diff - u * k0, sum - 2.0 * u * diff + u * u * k0)
}

/// Inverse of [`chimera`].
#[inline(always)]
fn chimera_inv(k0: f64, k1: f64, k2: f64, u: f64) -> (f64, f64, f64) {
    let m = 0.5 * (k0 * (u * u - u) + k1 * (2.0 * u - 1.0) + k2);
    let p = 0.5 * (k0 * (u * u + u) + k1 * (2.0 * u + 1.0) + k2);
    (m, k0 * (1.0 - u * u) - 2.0 * u * k1 - k2, p)
}

/// The populations of velocity (a−1, b−1, c−1) that the cumulant collision leaves in a cell of density `rho`, whose second
/// central moments are `c` (xx, yy, zz, xy, xz, yz) and which it leaves with the velocity `u`.
#[inline(always)]
fn from_cumulants(rho: f64, c: [f64; 6], u: [f64; 3]) -> [[[f64; 3]; 3]; 3] {
    let [c200, c020, c002, c110, c101, c011] = c;
    // central moments: all cumulants of order ≥ 3 are zero, so third-order central moments vanish and the higher ones are
    // products of order 2
    let ir = 1.0 / rho;
    let mut m = [[[0f64; 3]; 3]; 3];
    m[0][0][0] = rho;
    m[2][0][0] = c200;
    m[0][2][0] = c020;
    m[0][0][2] = c002;
    m[1][1][0] = c110;
    m[1][0][1] = c101;
    m[0][1][1] = c011;
    // fourth order
    m[2][2][0] = (c200 * c020 + 2.0 * c110 * c110) * ir;
    m[2][0][2] = (c200 * c002 + 2.0 * c101 * c101) * ir;
    m[0][2][2] = (c020 * c002 + 2.0 * c011 * c011) * ir;
    m[2][1][1] = (c200 * c011 + 2.0 * c110 * c101) * ir;
    m[1][2][1] = (c020 * c101 + 2.0 * c110 * c011) * ir;
    m[1][1][2] = (c002 * c110 + 2.0 * c101 * c011) * ir;
    // fifth order: products of second and third order only, so zero
    // sixth order
    m[2][2][2] = (c200 * m[0][2][2] + c020 * m[2][0][2] + c002 * m[2][2][0] + 4.0 * (c110 * m[1][1][2] + c101 * m[1][2][1] + c011 * m[2][1][1])) * ir
        - 2.0 * (c200 * c020 * c002 + 2.0 * (c200 * c011 * c011 + c020 * c101 * c101 + c002 * c110 * c110) + 8.0 * c110 * c101 * c011) * ir * ir;

    // central moments → populations
    for b in 0..3 {
        for c in 0..3 {
            let (fm, f0, fp) = chimera_inv(m[0][b][c], m[1][b][c], m[2][b][c], u[0]);
            (m[0][b][c], m[1][b][c], m[2][b][c]) = (fm, f0, fp);
        }
    }
    for a in 0..3 {
        for c in 0..3 {
            let (fm, f0, fp) = chimera_inv(m[a][0][c], m[a][1][c], m[a][2][c], u[1]);
            (m[a][0][c], m[a][1][c], m[a][2][c]) = (fm, f0, fp);
        }
    }
    for a in 0..3 {
        for b in 0..3 {
            let (fm, f0, fp) = chimera_inv(m[a][b][0], m[a][b][1], m[a][b][2], u[2]);
            m[a][b] = [fm, f0, fp];
        }
    }
    m
}

/// What the cumulant collision leaves in a cell of density `rho`, velocity `u` and post-collision stress `p` (xx, yy, zz, xy,
/// xz, yz; without a trace), less the weights: `out` in the order of [`crate::lattice::C27`].
pub(crate) fn cumulant_cell(rho: f64, u: [f64; 3], p: [f64; 6], out: &mut [f64]) {
    let third = rho / 3.0;
    let m = from_cumulants(rho, [third + p[0], third + p[1], third + p[2], p[3], p[4], p[5]], u);
    for (i, (c, w)) in crate::lattice::C27.iter().zip(crate::lattice::W27_64).enumerate() {
        let [a, b, c] = c.map(|v| (v + 1) as usize);
        out[i] = m[a][b][c] - w;
    }
}

/// Population index of D3Q27 for velocity (a−1, b−1, c−1).
const IDX27: [[[usize; 3]; 3]; 3] = {
    let mut t = [[[0usize; 3]; 3]; 3];
    let mut i = 0;
    while i < 27 {
        let c = crate::lattice::C27[i];
        t[(c[0] + 1) as usize][(c[1] + 1) as usize][(c[2] + 1) as usize] = i;
        i += 1;
    }
    t
};
