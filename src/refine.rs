// SPDX-License-Identifier: AGPL-3.0-or-later
//! Local grid refinement: nested lattice levels with their own time steps.
//!
//! Level 0 is the whole tunnel at the coarsest spacing. Each further level is a box inside its
//! parent with half the spacing and half the time step (acoustic scaling, so the lattice speed
//! is the same on every level and the lattice viscosity doubles: τ_f − ½ = 2 (τ_c − ½)). A fine
//! level takes two steps for each step of its parent, so the far field moves in big steps and
//! only the region around the body takes small ones (local time stepping).
//!
//! Coupling, after the overlapping-grid schemes of Filippova & Hänel (1998) and Dupuis &
//! Chopard (2003), in a regularised form:
//! * the outermost layer of a fine level is a ghost layer, never updated by the fine level's
//!   own steps; before each fine step its post-collision populations are rebuilt from the
//!   parent: density and velocity interpolated trilinearly in space and linearly in time, the
//!   non-equilibrium part from the strain rate S (central differences on the parent), using
//!   the Chapman–Enskog relation Π_neq = −2 ρ c_s² τ S on the fine level, so no division by
//!   (τ − 1) is needed and any τ works;
//! * after the fine level has caught up, parent cells lying well inside the box are
//!   overwritten from their eight children (mean density and velocity, strain from the
//!   children), so the far field sees the fine solution.
//!
//! Only the finest level holds the body, so its force is the one measured. Coarser levels have
//! no cells marked solid; the part of them under a finer box is overwritten every step.

use crate::geometry::{Grid, V3};
use crate::lattice::Lat;
use crate::solver::zones::Law;
use crate::solver::{is_solid, Face, ForceZone, Load, Obstacle, Relax, Setup, Solver, VelocityFn, ZoneLoad, FLUID};
use rayon::prelude::*;

mod adapt;
pub use adapt::{grid_bounds, Adapt, Bounds, Criterion, RegridReport};

/// Cell flag of a fine level's ghost layer: not updated by the level's own steps, filled from
/// the parent before each of them.
pub const GHOST: u8 = 5;

/// A box of cells `[lo, hi)` in its parent's cell indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Region {
    pub lo: [usize; 3],
    pub hi: [usize; 3],
}

impl Region {
    pub fn size(&self) -> [usize; 3] {
        std::array::from_fn(|a| self.hi[a] - self.lo[a])
    }
}

/// Density, velocity and strain rate (lattice units of the level they were taken on).
#[derive(Clone, Copy, Debug, Default)]
struct Macro {
    rho: f64,
    u: [f64; 3],
    /// xx, yy, zz, xy, xz, yz
    s: [f64; 6],
}

impl Macro {
    fn lerp(a: &Macro, b: &Macro, t: f64) -> Macro {
        let l = |x: f64, y: f64| x + (y - x) * t;
        Macro { rho: l(a.rho, b.rho), u: std::array::from_fn(|k| l(a.u[k], b.u[k])), s: std::array::from_fn(|k| l(a.s[k], b.s[k])) }
    }
}

/// Lowest relaxation time a refined level runs at without a turbulence model. Coarse levels
/// carry the wake on a grid that under-resolves it; below this they get the Smagorinsky
/// model (sphere in the tunnel at Re 100: a coarse level at τ = 0.512 blew up after one
/// flow-through without it, and gave the uniform-grid drag to 0.3 % with it).
pub const MIN_LAMINAR_TAU: f64 = 0.52;

/// A fine ghost cell and the eight parent cells it is interpolated from.
pub(crate) struct Ghost {
    pub(crate) cell: usize,
    pub(crate) from: [(usize, f32); 8],
}

/// A parent cell overwritten from its children.
pub(crate) struct Covered {
    pub(crate) cell: usize,
    pub(crate) children: [usize; 8],
}

pub struct Level {
    pub solver: Solver,
    /// Where this level sits in its parent (`None` for level 0).
    pub region: Option<Region>,
    pub(crate) ghosts: Vec<Ghost>,
    pub(crate) covered: Vec<Covered>,
    /// ghost values from the parent at the start and end of the parent's step
    old: Vec<Macro>,
    new: Vec<Macro>,
}

/// Per fluid cell (finest level that holds it): what grid-resolution reports need.
#[derive(Clone, Debug, Default)]
pub struct ResolutionFields {
    /// Cell size [m].
    pub dx: Vec<f64>,
    /// Dissipation rate ε = 2 (ν + ν_t) S:S [m²/s³].
    pub eps: Vec<f64>,
    /// Grid level of the cell (0 = coarsest).
    pub level: Vec<u8>,
    /// Cell size at the walls of the part (the finest level) [m].
    pub wall_dx: f64,
}

/// A tunnel lattice with nested refinement levels.
pub struct Refined {
    pub levels: Vec<Level>,
    /// Force on measured bodies averaged over the last coarse step (finest-level lattice units).
    pub force: [f64; 3],
    /// Its moment about the levels' `moment_ref`, averaged the same way (finest-level lattice
    /// units: force times finest cells).
    pub torque: [f64; 3],
    /// Per named surface of the measured bodies, then one row for wall links on none ([`Solver::surface_loads`]
    /// of the finest level): `[Fx, Fy, Fz, Tx, Ty, Tz]` averaged over the last coarse step like `force` and
    /// `torque`, in the same units. Empty when the bodies name no surfaces.
    pub surf: Vec<[f64; 6]>,
    /// Sum of the finest level's loads over the steps of the coarse step under way.
    surf_acc: Vec<[f64; 6]>,
    /// Coarse steps taken.
    pub time: usize,
}

/// Velocity and density of a cell, with solid cells at rest.
fn mac(s: &Solver, idx: usize) -> (f64, [f64; 3]) {
    s.moments64(idx)
}

/// Density and velocity of a box of cells `[lo, hi)` of `s`, computed once so strain rates can
/// be taken by differences without recomputing moments.
struct Field {
    lo: [usize; 3],
    n: [usize; 3],
    rho: Vec<f64>,
    u: Vec<[f64; 3]>,
    solid: Vec<bool>,
}

impl Field {
    fn new(s: &Solver, lo: [usize; 3], hi: [usize; 3]) -> Field {
        let n: [usize; 3] = std::array::from_fn(|a| hi[a] - lo[a]);
        let g = s.grid;
        let (m, solid): (Vec<(f64, [f64; 3])>, Vec<bool>) = (0..n[0] * n[1] * n[2])
            .into_par_iter()
            .map(|k| {
                let c = [lo[0] + k % n[0], lo[1] + (k / n[0]) % n[1], lo[2] + k / (n[0] * n[1])];
                let idx = g.idx(c[0], c[1], c[2]);
                (mac(s, idx), is_solid(s.flags[idx]))
            })
            .unzip();
        let (rho, u) = m.into_iter().unzip();
        Field { lo, n, rho, u, solid }
    }

    #[inline]
    fn at(&self, c: [usize; 3]) -> usize {
        (c[0] - self.lo[0]) + self.n[0] * ((c[1] - self.lo[1]) + self.n[1] * (c[2] - self.lo[2]))
    }

    /// Velocity gradient `du[a][b] = ∂u_a/∂x_b` at cell `c` (grid indices, lattice units);
    /// differences are central, one-sided at the box edge or next to solid cells.
    fn grad_at(&self, c: [usize; 3]) -> [[f64; 3]; 3] {
        let u0 = self.u[self.at(c)];
        let mut du = [[0f64; 3]; 3];
        for b in 0..3 {
            let (mut lo, mut hi) = (c, c);
            if c[b] > self.lo[b] {
                lo[b] -= 1;
            }
            if c[b] + 1 < self.lo[b] + self.n[b] {
                hi[b] += 1;
            }
            let (kl, kh) = (self.at(lo), self.at(hi));
            let ul = if self.solid[kl] { u0 } else { self.u[kl] };
            let uh = if self.solid[kh] { u0 } else { self.u[kh] };
            let h = (hi[b] - lo[b]).max(1) as f64;
            for a in 0..3 {
                du[a][b] = (uh[a] - ul[a]) / h;
            }
        }
        du
    }

    /// Density, velocity and strain rate at cell `c` (grid indices).
    fn macro_at(&self, c: [usize; 3]) -> Macro {
        let du = self.grad_at(c);
        let k0 = self.at(c);
        Macro {
            rho: self.rho[k0],
            u: self.u[k0],
            s: [du[0][0], du[1][1], du[2][2], 0.5 * (du[0][1] + du[1][0]), 0.5 * (du[0][2] + du[2][0]), 0.5 * (du[1][2] + du[2][1])],
        }
    }

    /// Density, velocity and strain rate interpolated trilinearly at point `x` of grid `g`
    /// (the grid this field was taken from), with the strain scaled by `scale`.
    fn interp(&self, g: &Grid, x: V3, scale: f64) -> Macro {
        let xi: [f64; 3] = std::array::from_fn(|a| (x[a] - g.origin[a]) / g.dx);
        let i0 = xi.map(|v| v.floor() as usize);
        let t = std::array::from_fn::<f64, 3, _>(|a| xi[a] - i0[a] as f64);
        let mut acc = Macro::default();
        for k in 0..8 {
            let o = [k & 1, (k >> 1) & 1, (k >> 2) & 1];
            let w: f64 = (0..3).map(|a| if o[a] == 1 { t[a] } else { 1.0 - t[a] }).product();
            let m = self.macro_at([i0[0] + o[0], i0[1] + o[1], i0[2] + o[2]]);
            acc.rho += w * m.rho;
            for a in 0..3 {
                acc.u[a] += w * m.u[a];
            }
            for j in 0..6 {
                acc.s[j] += w * m.s[j];
            }
        }
        acc.s = acc.s.map(|v| v * scale);
        acc
    }
}

/// Post-collision populations with density `rho`, velocity `u` and strain rate `s` (all in
/// this solver's lattice units), regularised: equilibrium plus the second-order non-equilibrium
/// part Π* = (1 − 1/τ) Π_neq, Π_neq = −2 ρ c_s² τ S, with τ including the LES eddy viscosity.
/// Where something acts on the fluid of `cell`, the equilibrium has the velocity it leaves with.
fn rebuild(sv: &Solver, cell: usize, m: &Macro, out: &mut [f64]) {
    rebuild_with(sv.lat, sv.relax, sv.zones.at(cell), m, out)
}

fn rebuild_with(lat: &Lat, r: Relax, law: Option<&Law>, m: &Macro, out: &mut [f64]) {
    let ss = m.s[0] * m.s[0] + m.s[1] * m.s[1] + m.s[2] * m.s[2] + 2.0 * (m.s[3] * m.s[3] + m.s[4] * m.s[4] + m.s[5] * m.s[5]);
    let tau = if r.les { r.tau0 + 3.0 * r.cs2 * (2.0 * ss).sqrt() } else { r.tau0 };
    let rho_eq = if r.inc { 1.0 } else { m.rho };
    // Π* = (1 − 1/τ)(−2 ρ c_s² τ S) = −(2/3) ρ (τ − 1) S
    let k = -(2.0 / 3.0) * rho_eq * (tau - 1.0);
    let p = m.s.map(|v| k * v);
    let u = law.map_or(m.u, |l| l.after(m.u));
    let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    let tr = (p[0] + p[1] + p[2]) / 3.0;
    for i in 0..lat.q {
        let c = lat.c[i].map(|v| v as f64);
        let qp = c[0] * c[0] * p[0] + c[1] * c[1] * p[1] + c[2] * c[2] * p[2] + 2.0 * (c[0] * c[1] * p[3] + c[0] * c[2] * p[4] + c[1] * c[2] * p[5]) - tr;
        out[i] = lat.geq64(i, m.rho - 1.0, rho_eq, u, usq) + lat.w64[i] * 4.5 * qp;
    }
}

impl Refined {
    /// Build the levels. `base` is the coarsest level (the whole tunnel, with its faces,
    /// viscosity and obstacles); `regions[l]` is level l+1's box in level l's cells.
    /// `velocity` gives each level's initial velocity. The obstacles go to the finest level,
    /// which must contain them with a margin.
    pub fn new(base: Setup, regions: &[Region], velocity: impl Fn() -> VelocityFn) -> Result<Refined, String> {
        let Setup { grid, collision, faces, nu, smagorinsky, obstacles, velocity: v0, ramp_steps, incompressible, sponge, precision } = base;
        if regions.is_empty() {
            let s = Solver::new(Setup { grid, collision, faces, nu, smagorinsky, obstacles, velocity: v0, ramp_steps, incompressible, sponge, precision });
            return Ok(Refined { levels: vec![Level { solver: s, region: None, ghosts: vec![], covered: vec![], old: vec![], new: vec![] }], force: [0.0; 3], torque: [0.0; 3], surf: vec![], surf_acc: vec![], time: 0 });
        }
        // grids of all levels
        let mut grids = vec![grid];
        for (l, r) in regions.iter().enumerate() {
            let p = grids[l];
            for a in 0..3 {
                if r.lo[a] < 2 || r.hi[a] + 2 > p.dims()[a] || r.hi[a] < r.lo[a] + 4 {
                    return Err(format!("refinement box {} does not fit inside level {l} with a margin of 2 cells", l + 1));
                }
            }
            let dx = p.dx / 2.0;
            let origin = std::array::from_fn(|a| p.origin[a] + (r.lo[a] as f64 - 0.5) * p.dx + 0.5 * dx);
            grids.push(Grid::new(r.size().map(|n| 2 * n), origin, dx));
        }
        let nlev = grids.len();
        let mut levels = Vec::with_capacity(nlev);
        let mut obstacles = Some(obstacles);
        let mut v0 = Some(v0);
        for (l, g) in grids.iter().enumerate() {
            let finest = l + 1 == nlev;
            let setup = Setup {
                grid: *g,
                collision,
                faces: if l == 0 { faces } else { [[Face::Periodic; 2]; 3] },
                nu: nu * (1u64 << l) as f64,
                // a coarse level whose own τ is too close to ½ for a stable laminar run gets
                // the Smagorinsky model; in the smooth far field its eddy viscosity is tiny
                smagorinsky: smagorinsky.or_else(|| (3.0 * nu * (1u64 << l) as f64 + 0.5 < MIN_LAMINAR_TAU).then_some(0.14)),
                obstacles: if finest { obstacles.take().unwrap() } else { Vec::<Obstacle>::new() },
                velocity: if l == 0 { v0.take().unwrap() } else { velocity() },
                ramp_steps: if l == 0 { ramp_steps } else { 0 },
                incompressible,
                sponge: if l == 0 { sponge } else { None },
                precision,
            };
            let mut s = Solver::new(setup);
            if l > 0 {
                let d = g.dims();
                for idx in 0..g.n() {
                    let c = g.coords3(idx);
                    if (0..3).any(|a| c[a] == 0 || c[a] + 1 == d[a]) {
                        if is_solid(s.flags[idx]) {
                            return Err(format!("the body reaches the edge of refinement level {l}"));
                        }
                        s.flags[idx] = GHOST;
                    }
                }
            }
            levels.push(Level { solver: s, region: if l == 0 { None } else { Some(regions[l - 1]) }, ghosts: vec![], covered: vec![], old: vec![], new: vec![] });
        }
        let mut r = Refined { levels, force: [0.0; 3], torque: [0.0; 3], surf: vec![], surf_acc: vec![], time: 0 };
        for l in 1..nlev {
            r.couple(l);
        }
        // start consistent: coarse cells under the boxes from the fine levels, ghosts from parents
        for l in (1..nlev).rev() {
            r.restrict(l);
        }
        for l in 1..nlev {
            r.sample(l, false);
            r.fill_ghosts(l, 0.0);
        }
        Ok(r)
    }

    /// Coupling tables of level `l` with its parent: the ghost layer's interpolation stencils
    /// and the parent cells overwritten from their children.
    fn couple(&mut self, l: usize) {
        let pg = self.levels[l - 1].solver.grid;
        let fg = self.levels[l].solver.grid;
        let r = self.levels[l].region.unwrap();
        let fd = fg.dims();
        // the ghost layer: the six faces of the box
        let ghosts: Vec<Ghost> = (0..fg.n())
            .into_par_iter()
            .filter_map(|idx| {
                let c = fg.coords3(idx);
                if !(0..3).any(|a| c[a] == 0 || c[a] + 1 == fd[a]) {
                    return None;
                }
                // parent continuous index of the ghost's centre
                let x = fg.center(c[0], c[1], c[2]);
                let xi: [f64; 3] = std::array::from_fn(|a| (x[a] - pg.origin[a]) / pg.dx);
                let i0 = xi.map(|v| v.floor() as usize);
                let t = std::array::from_fn::<f64, 3, _>(|a| xi[a] - i0[a] as f64);
                let mut from = [(0usize, 0f32); 8];
                for (k, f) in from.iter_mut().enumerate() {
                    let o = [k & 1, (k >> 1) & 1, (k >> 2) & 1];
                    let w: f64 = (0..3).map(|a| if o[a] == 1 { t[a] } else { 1.0 - t[a] }).product();
                    *f = (pg.idx(i0[0] + o[0], i0[1] + o[1], i0[2] + o[2]), w as f32);
                }
                Some(Ghost { cell: idx, from })
            })
            .collect();
        let mut covered = vec![];
        for z in r.lo[2] + 1..r.hi[2] - 1 {
            for y in r.lo[1] + 1..r.hi[1] - 1 {
                for x in r.lo[0] + 1..r.hi[0] - 1 {
                    let f0 = [2 * (x - r.lo[0]), 2 * (y - r.lo[1]), 2 * (z - r.lo[2])];
                    let children = std::array::from_fn(|k| fg.idx(f0[0] + (k & 1), f0[1] + ((k >> 1) & 1), f0[2] + ((k >> 2) & 1)));
                    covered.push(Covered { cell: pg.idx(x, y, z), children });
                }
            }
        }
        let n = ghosts.len();
        let lv = &mut self.levels[l];
        lv.ghosts = ghosts;
        lv.covered = covered;
        lv.old = vec![Macro::default(); n];
        lv.new = vec![Macro::default(); n];
    }

    /// Make every level consistent with its neighbours: parent cells under each box from the
    /// finer level, then ghost layers from the parents.
    fn recouple_state(&mut self) {
        let n = self.levels.len();
        for l in (1..n).rev() {
            self.restrict(l);
        }
        for l in 1..n {
            self.sample(l, false);
            self.fill_ghosts(l, 0.0);
        }
    }

    /// One level only: the uniform grid of `s`.
    pub fn single(s: Solver) -> Refined {
        Refined { levels: vec![Level { solver: s, region: None, ghosts: vec![], covered: vec![], old: vec![], new: vec![] }], force: [0.0; 3], torque: [0.0; 3], surf: vec![], surf_acc: vec![], time: 0 }
    }

    /// Start every level from the equilibrium of the density and velocity `f` gives at each
    /// point (physical units as [`Solver::set_equilibrium`]), then couple the levels again.
    pub fn set_equilibrium(&mut self, f: impl Fn(V3) -> (f64, [f64; 3]) + Sync) {
        for lv in &mut self.levels {
            lv.solver.set_equilibrium(&f);
        }
        let n = self.levels.len();
        for l in (1..n).rev() {
            self.restrict(l);
        }
        for l in 1..n {
            self.sample(l, false);
            self.fill_ghosts(l, 0.0);
        }
    }

    /// Let `zones` act on the fluid of every level from now on, in place of those that did. Their
    /// laws and loads are in the coarsest level's lattice units.
    pub fn set_zones(&mut self, zones: Vec<ForceZone>) {
        let zones = std::sync::Arc::new(zones);
        let room = self.levels[0].solver.room();
        for (l, lv) in self.levels.iter_mut().enumerate() {
            lv.solver.lay_zones(zones.clone(), l as u32, room, None);
        }
        self.recouple_state();
    }

    /// How hard each zone's disk pushes from now on (one load per zone; what it says of the other
    /// zones counts for nothing), in the coarsest level's lattice units.
    pub fn set_disk_loads(&mut self, loads: &[Load]) {
        for lv in &mut self.levels {
            lv.solver.zones.set_loads(loads);
        }
    }

    /// Whether level `l` answers for cell `c` of its grid where levels lie over each other: not
    /// under the next finer level, and on a finer level not in the rim its parent answers for.
    pub(crate) fn answers(&self, l: usize, c: [usize; 3]) -> bool {
        let d = self.levels[l].solver.grid.dims();
        let within = |lo: [usize; 3], hi: [usize; 3]| (0..3).all(|a| c[a] >= lo[a] && c[a] < hi[a]);
        let finer = self.levels.get(l + 1).and_then(|lv| lv.region);
        (l == 0 || within([2; 3], d.map(|n| n - 2))) && !finer.is_some_and(|r| within(r.lo.map(|v| v + 1), r.hi.map(|v| v - 1)))
    }

    /// What each zone does to the flow now, summed over the levels, each cell counted once
    /// (the coarsest level's lattice units).
    pub fn zone_loads(&self) -> Vec<ZoneLoad> {
        let mut sum = vec![ZoneLoad::default(); self.levels[0].solver.zones.zones.len()];
        for (l, lv) in self.levels.iter().enumerate() {
            let g = lv.solver.grid;
            let part = lv.solver.zone_loads_in(|i| self.answers(l, g.coords3(i)));
            sum.iter_mut().zip(&part).for_each(|(s, p)| s.add(&p.from_finer(l as u32)));
        }
        sum
    }

    /// Per level, how many of its cells each zone has, a part of a cell counting as such; each place
    /// of the tunnel on the level that answers for it.
    pub(crate) fn zone_cells(&self) -> Vec<Vec<f64>> {
        let still = |_: usize| (1.0, [0.0; 3]);
        let on = |(l, lv): (usize, &Level)| {
            let g = lv.solver.grid;
            lv.solver.zones.act_on(|i| self.answers(l, g.coords3(i)), still).iter().map(|z| z.volume).collect()
        };
        self.levels.iter().enumerate().map(on).collect()
    }

    /// Speed at point `p` from the finest level that holds it (nearest cell), `None` inside
    /// a solid: what composite pictures draw.
    pub fn speed_at(&self, p: V3) -> Option<f32> {
        let lv = &self.levels[self.level_at(p)];
        let s = &lv.solver;
        let g = s.grid;
        let d = g.dims();
        let c: [usize; 3] = std::array::from_fn(|a| (((p[a] - g.origin[a]) / g.dx).round().max(0.0) as usize).min(d[a] - 1));
        let idx = g.idx(c[0], c[1], c[2]);
        if is_solid(s.flags[idx]) {
            return None;
        }
        let u = s.moments(idx).1;
        Some((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt())
    }

    /// Spacing of the finest level.
    pub fn finest_dx(&self) -> f64 {
        self.finest().grid.dx
    }

    /// Cell size and dissipation rate ε = 2 (ν + ν_t) S:S of every fluid cell that is not
    /// covered by a finer level, in physical units: `dx0` and `dt0` are the coarsest level's
    /// spacing [m] and time step [s] (level l has dx0/2^l and dt0/2^l). S is the strain rate
    /// from central differences of the velocity, ν_t the Smagorinsky eddy viscosity where LES
    /// is on; the sponge's damping viscosity is not counted. For grid-resolution reports
    /// (Δx against the Kolmogorov scale η = (ν³/ε)^¼).
    pub fn resolution_fields(&self, dx0: f64, dt0: f64) -> ResolutionFields {
        let mut out = ResolutionFields { dx: vec![], eps: vec![], level: vec![], wall_dx: dx0 / (1u64 << (self.levels.len() - 1)) as f64 };
        for (l, lv) in self.levels.iter().enumerate() {
            let s = &lv.solver;
            let g = s.grid;
            let mut covered = vec![false; g.n()];
            if let Some(next) = self.levels.get(l + 1) {
                for c in &next.covered {
                    covered[c.cell] = true;
                }
            }
            let field = Field::new(s, [0; 3], g.dims());
            let r = s.relax;
            let nu_mol = (r.tau0 as f64 - 0.5) / 3.0;
            let (dx, dt) = (dx0 / (1u64 << l) as f64, dt0 / (1u64 << l) as f64);
            // lattice ε to m²/s³
            let unit = dx * dx / (dt * dt * dt);
            let eps: Vec<f64> = (0..g.n())
                .into_par_iter()
                .filter(|&i| s.flags[i] == FLUID && !covered[i])
                .map(|i| {
                    let m = field.macro_at(g.coords3(i));
                    let ss = (m.s[0] * m.s[0] + m.s[1] * m.s[1] + m.s[2] * m.s[2] + 2.0 * (m.s[3] * m.s[3] + m.s[4] * m.s[4] + m.s[5] * m.s[5])) as f64;
                    let nu_t = if r.les { r.cs2 as f64 * (2.0 * ss).sqrt() } else { 0.0 };
                    2.0 * (nu_mol + nu_t) * ss * unit
                })
                .collect();
            out.dx.extend(std::iter::repeat_n(dx, eps.len()));
            out.level.extend(std::iter::repeat_n(l as u8, eps.len()));
            out.eps.extend(eps);
        }
        out
    }

    pub fn finest(&self) -> &Solver {
        &self.levels.last().unwrap().solver
    }

    /// Cells of every level, and of every level weighted by its steps per coarse step.
    pub fn cells(&self) -> (usize, usize) {
        let mut n = 0;
        let mut work = 0;
        for (l, lv) in self.levels.iter().enumerate() {
            n += lv.solver.grid.n();
            work += lv.solver.grid.n() << l;
        }
        (n, work)
    }

    /// Ghost values of level `l` from its parent's current state, into `new` (or `old`).
    fn sample(&mut self, l: usize, into_new: bool) {
        let (head, tail) = self.levels.split_at_mut(l);
        let p = &head[l - 1].solver;
        let lv = &mut tail[0];
        let pg = p.grid;
        let r = lv.region.unwrap();
        // the ghosts' stencils reach one parent cell outside the box, their differences two
        let field = Field::new(p, r.lo.map(|v| v - 2), std::array::from_fn(|a| r.hi[a] + 2));
        let ghosts = &lv.ghosts;
        let out = if into_new { &mut lv.new } else { &mut lv.old };
        out.par_iter_mut().zip(ghosts.par_iter()).for_each(|(m, gh)| {
            let mut acc = Macro::default();
            for &(c, w) in &gh.from {
                let w = w as f64;
                let Macro { rho, u, s } = field.macro_at(pg.coords3(c));
                acc.rho += w * rho;
                for a in 0..3 {
                    acc.u[a] += w * u[a];
                }
                for k in 0..6 {
                    acc.s[k] += w * s[k];
                }
            }
            // strain in the fine level's lattice units: its time step is half the parent's
            acc.s = acc.s.map(|v| 0.5 * v);
            *m = acc;
        });
    }

    /// Write level `l`'s ghost layer at fraction `t` of its parent's step.
    fn fill_ghosts(&mut self, l: usize, t: f64) {
        let lv = &mut self.levels[l];
        let q = lv.solver.lat.q;
        let vals: Vec<(usize, Macro)> = lv.ghosts.iter().zip(lv.old.iter().zip(&lv.new)).map(|(g, (a, b))| (g.cell, Macro::lerp(a, b, t))).collect();
        let s = &mut lv.solver;
        let mut buf = [0f64; 27];
        for (cell, m) in vals {
            rebuild(s, cell, &m, &mut buf[..q]);
            s.src.set_cell(cell, q, &buf[..q]);
        }
    }

    /// Overwrite the parent cells under level `l` from their children.
    fn restrict(&mut self, l: usize) {
        let (head, tail) = self.levels.split_at_mut(l);
        let p = &mut head[l - 1].solver;
        let f = &tail[0].solver;
        let fg = f.grid;
        let covered = &tail[0].covered;
        let field = Field::new(f, [0; 3], fg.dims());
        let vals: Vec<(usize, Macro)> = covered
            .par_iter()
            .map(|cv| {
                let mut m = Macro::default();
                let mut n = 0f64;
                for &c in &cv.children {
                    if is_solid(f.flags[c]) {
                        continue;
                    }
                    let Macro { rho, u, s } = field.macro_at(fg.coords3(c));
                    m.rho += rho;
                    for a in 0..3 {
                        m.u[a] += u[a];
                    }
                    for k in 0..6 {
                        m.s[k] += s[k];
                    }
                    n += 1.0;
                }
                if n == 0.0 {
                    return (cv.cell, Macro { rho: 1.0, ..Default::default() });
                }
                let inv = 1.0 / n;
                m.rho *= inv;
                m.u = m.u.map(|v| v * inv);
                // parent's time step is twice the child's
                m.s = m.s.map(|v| 2.0 * v * inv);
                (cv.cell, m)
            })
            .collect();
        let q = p.lat.q;
        let mut buf = [0f64; 27];
        for (cell, m) in vals {
            if p.flags[cell] != FLUID {
                continue;
            }
            rebuild(p, cell, &m, &mut buf[..q]);
            p.src.set_cell(cell, q, &buf[..q]);
        }
    }

    /// Advance level `l` by one of its own steps, and all finer levels with it.
    fn advance(&mut self, l: usize) -> ([f64; 3], [f64; 3], usize) {
        let finer = l + 1 < self.levels.len();
        if finer {
            self.sample(l + 1, false);
        }
        self.levels[l].solver.step();
        if !finer {
            // the finest level holds the bodies: its loads add up over the steps of the coarse step
            let s = &self.levels[l].solver.surf_loads;
            if self.surf_acc.len() != s.len() {
                self.surf_acc = vec![[0.0; 6]; s.len()];
            }
            for (a, b) in self.surf_acc.iter_mut().zip(s) {
                for k in 0..6 {
                    a[k] += b[k];
                }
            }
        }
        let mut f = if finer { [0.0; 3] } else { self.levels[l].solver.force };
        let mut t = if finer { [0.0; 3] } else { self.levels[l].solver.torque };
        let mut n = if finer { 0 } else { 1 };
        if finer {
            self.sample(l + 1, true);
            for sub in 0..2 {
                self.fill_ghosts(l + 1, 0.5 * sub as f64);
                let (g, m, k) = self.advance(l + 1);
                for a in 0..3 {
                    f[a] += g[a];
                    t[a] += m[a];
                }
                n += k;
            }
            // ghosts at the end of the step, for pictures and the next sample
            self.fill_ghosts(l + 1, 1.0);
            self.restrict(l + 1);
        }
        (f, t, n)
    }

    /// Take moments about `p` (m) on every level.
    pub fn set_moment_ref(&mut self, p: crate::geometry::V3) {
        for l in &mut self.levels {
            l.solver.moment_ref = p;
        }
    }

    /// One step of the coarsest level (2^l steps of level l).
    pub fn step(&mut self) {
        self.surf_acc.iter_mut().for_each(|r| *r = [0.0; 6]);
        let (f, t, n) = self.advance(0);
        self.force = f.map(|v| v / n.max(1) as f64);
        self.torque = t.map(|v| v / n.max(1) as f64);
        self.surf = self.surf_acc.iter().map(|r| r.map(|v| v / n.max(1) as f64)).collect();
        self.time += 1;
    }

    /// Velocity and density at a point from the finest level that contains it.
    pub fn sample_moments(&self, p: V3) -> (f64, [f64; 3]) {
        self.levels[self.level_read_at(p)].solver.sample_moments(p)
    }

    /// The level whose flow [`Refined::sample_moments`] reads at `p`: the finest that contains it.
    pub fn level_read_at(&self, p: V3) -> usize {
        let holds = |lv: &Level| {
            let g = lv.solver.grid;
            lv.region.is_none() || (0..3).all(|a| p[a] >= g.origin[a] + g.dx && p[a] <= g.origin[a] + (g.dims()[a] as f64 - 2.0) * g.dx)
        };
        self.levels.iter().rposition(holds).unwrap_or(0)
    }

    /// Level whose interior holds point `p`, finest first.
    pub fn level_at(&self, p: V3) -> usize {
        for (l, lv) in self.levels.iter().enumerate().rev() {
            let g = lv.solver.grid;
            if lv.region.is_none() || (0..3).all(|a| p[a] >= g.origin[a] + 0.5 * g.dx && p[a] <= g.origin[a] + (g.dims()[a] as f64 - 1.5) * g.dx) {
                return l;
            }
        }
        0
    }
}
