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
//!   parent: density and velocity interpolated in space and linearly in time, the
//!   non-equilibrium part from the strain rate S (central differences on the parent), using
//!   the Chapman–Enskog relation Π_neq = −2 ρ c_s² τ S on the fine level, so no division by
//!   (τ − 1) is needed and any τ works;
//! * after the fine level has caught up, parent cells lying well inside the box are
//!   overwritten from their eight children (density, velocity and strain at the middle of
//!   them), so the far field sees the fine solution.
//!
//! Between eight cells the density and the velocity follow the values and the gradients in all
//! of them ([`Field::among`]), after the compact interpolation of Geier, Greiner & Korvink
//! (2009), which gives a flow of the second degree exactly. The values alone draw straight lines
//! where the flow is curved, and the stress feels the difference over a cell: the edges of the
//! boxes then hold the flow back (a channel 12 cells wide lost 4 % of its flow to a box in it).
//! That the interpolation must have a higher order than the lines is known (Lagrava, Malaspinas,
//! Latt & Chopard 2012). Among the weights that are as exact, those here are the ones with which
//! what goes into a box comes out of it as it was ([`beside`]).
//!
//! Only the finest level holds the body, so its force is the one measured. Coarser levels have
//! no cells of it marked solid; the part of them under a finer box is overwritten every step.
//!
//! A box may stand on a wall or a mirror of the domain ([`Sides`]), as one round a car or a building stands on the
//! ground. It then has that side itself, in the same plane, and no ghost layer there. The lowest cells of its other ghost
//! layers are closer to the ground than any cell of the parent: there the cells beyond the ground are the images of the
//! parent's lowest ([`Local::image`]).

use crate::geometry::{add, sub, Grid, V3};
use crate::lattice::{Lat, C, Q};
use crate::solver::wall_law::along_with;
use crate::solver::zones::Law;
use crate::solver::{cumulant_cell, is_solid, Face, ForceZone, Load, Motion, MovingWalls, Obstacle, Relax, Setup, Solver, VelocityFn, ZoneLoad, BODY, FLUID, WALL};
use rayon::prelude::*;
use std::collections::HashMap;

mod adapt;
mod carried;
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

/// The sides of a level that are a wall or a mirror of the domain, `[axis][0 = the −side, 1 = the +side]`. A box inside
/// the level may end on them. At the others (None) it keeps two cells away: there the flow comes in or goes out, or the
/// level itself ends inside the flow.
pub type Sides = [[Option<Face>; 2]; 3];

/// The sides of the domain that a box may stand on.
pub fn sides(faces: &[[Face; 2]; 3]) -> Sides {
    faces.map(|f| f.map(|f| matches!(f, Face::Wall | Face::Symmetry).then_some(f)))
}

/// The cells outside the flow at a side: a wall is one layer of solid cells, a mirror the outer face of the last ones.
fn wall_cells(side: Option<Face>) -> usize {
    usize::from(side == Some(Face::Wall))
}

/// How far a box is from the two sides of a level of `n` cells along an axis, in cells.
fn clear(r: &Region, a: usize, n: usize) -> [usize; 2] {
    [r.lo[a], n.saturating_sub(r.hi[a])]
}

/// The sides of the box `r` in a level of `d` cells whose own sides are `of`: those of them that it stands on.
pub(crate) fn stands_on(r: &Region, d: [usize; 3], of: &Sides) -> Sides {
    std::array::from_fn(|a| {
        let clear = clear(r, a, d[a]);
        std::array::from_fn(|s| of[a][s].filter(|_| clear[s] == wall_cells(of[a][s])))
    })
}

/// Whether the box `r` fits in a level of `d` cells whose sides are `of`: on a side of the domain or two cells from it, two
/// cells from where the level ends in the flow, and at least four cells wide.
pub(crate) fn fits(r: &Region, d: [usize; 3], of: &Sides) -> bool {
    (0..3).all(|a| {
        let clear = clear(r, a, d[a]);
        let fits = |s: usize| match of[a][s] {
            Some(_) => clear[s] == wall_cells(of[a][s]) || clear[s] >= wall_cells(of[a][s]) + 2,
            None => clear[s] >= 2,
        };
        r.hi[a] <= d[a] && fits(0) && fits(1) && r.hi[a] >= r.lo[a] + 4
    })
}

/// The cells of a level on the grid `p` with the sides `of` that a box over `b` takes: `edge` or more from where the level
/// ends in the flow, and down to a side of the domain where it comes within two cells of one.
pub(crate) fn snap(p: &Grid, of: &Sides, b: Bounds, edge: usize) -> Region {
    let d = p.dims();
    let cell = |x: f64, a: usize| (x - (p.origin[a] - 0.5 * p.dx)) / p.dx;
    let mut r = Region { lo: [0; 3], hi: [0; 3] };
    for a in 0..3 {
        let ends = of[a].map(|s| s.map_or(edge, |_| wall_cells(s)));
        r.lo[a] = (cell(b.0[a], a).floor().max(0.0) as usize).max(ends[0]);
        r.hi[a] = (cell(b.1[a], a).ceil().max(0.0) as usize).min(d[a].saturating_sub(ends[1]));
        if of[a][0].is_some() && r.lo[a] < ends[0] + 2 {
            r.lo[a] = ends[0];
        }
        if of[a][1].is_some() && r.hi[a] + ends[1] + 2 > d[a] {
            r.hi[a] = d[a].saturating_sub(ends[1]);
        }
    }
    r
}

/// The grid of the box `r` of the level `p`, twice as fine, where it stands on `on`: a layer of its own cells more at a wall,
/// which has its plane where the parent has it.
pub(crate) fn child_grid(p: &Grid, r: &Region, on: &Sides) -> Grid {
    let dx = p.dx / 2.0;
    let wall = on.map(|s| s.map(wall_cells));
    let origin = std::array::from_fn(|a| p.origin[a] + (r.lo[a] as f64 - 0.5) * p.dx + (0.5 - wall[a][0] as f64) * dx);
    Grid::new(std::array::from_fn(|a| 2 * (r.hi[a] - r.lo[a]) + wall[a][0] + wall[a][1]), origin, dx)
}

/// The grids of the levels in a domain on `base` with these `faces` whose boxes are `regions`, the coarsest first, and the
/// sides of the domain that each stands on. An error says which box does not fit.
pub(crate) fn nest(base: Grid, faces: &[[Face; 2]; 3], regions: &[Region]) -> Result<(Vec<Grid>, Vec<Sides>), String> {
    let (mut grids, mut on) = (vec![base], vec![sides(faces)]);
    for (l, r) in regions.iter().enumerate() {
        let d = grids[l].dims();
        if !fits(r, d, &on[l]) {
            return Err(format!("refinement box {} does not fit inside level {l} with a margin of 2 cells", l + 1));
        }
        on.push(stands_on(r, d, &on[l]));
        grids.push(child_grid(&grids[l], r, &on[l + 1]));
    }
    Ok((grids, on))
}

/// The first of the two cells along each axis between which a place `at` in the box `r` (in cells of its parent) lies. Beside
/// a side of the domain that the box stands on it is on the line through the two cells next to it.
fn between(at: V3, r: &Region, on: &Sides) -> [usize; 3] {
    std::array::from_fn(|a| {
        let i = at[a].floor().max(0.0) as usize;
        let i = if on[a][0].is_some() { i.max(r.lo[a]) } else { i };
        if on[a][1].is_some() { i.min(r.hi[a] - 2) } else { i }
    })
}

/// Density, velocity and strain rate at a place (lattice units of the level they were taken on).
#[derive(Clone, Copy, Debug, Default)]
struct Macro {
    rho: f64,
    u: [f64; 3],
    /// xx, yy, zz, xy, xz, yz
    s: [f64; 6],
    /// How much strain is no eddy's there (solver/eddies.rs).
    steady: f64,
}

impl Macro {
    /// The flow at the place that the `corners` are around, from what the cells there say. Cells in a body say nothing.
    fn among(corners: &[Corner; 8], cells: &[Option<Local>; 8]) -> Macro {
        let (mut m, mut du, mut all, mut weights) = (Macro::default(), [[0.0; 3]; 3], 0.0, 0.0);
        for (k, cell) in corners.iter().zip(cells) {
            let Some(cell) = cell else { continue };
            all += k.value;
            weights += k.weight;
            // from 1: at rest it is 1 exactly
            m.rho += k.value * (cell.rho - 1.0) + dot(k.slope, cell.drho);
            m.steady += k.value * cell.steady;
            for a in 0..3 {
                m.u[a] += k.value * cell.u[a] + dot(k.slope, cell.du[a]);
                (0..3).for_each(|b| du[a][b] += k.weight * cell.du[a][b]);
            }
        }
        if all == 0.0 {
            return Macro { rho: 1.0, ..Default::default() };
        }
        Macro { rho: 1.0 + m.rho / all, u: m.u.map(|v| v / all), s: strain(&du).map(|v| v / weights), steady: m.steady / all }
    }

    fn lerp(a: &Macro, b: &Macro, t: f64) -> Macro {
        let l = |x: f64, y: f64| x + (y - x) * t;
        Macro {
            rho: l(a.rho, b.rho),
            u: std::array::from_fn(|k| l(a.u[k], b.u[k])),
            s: std::array::from_fn(|k| l(a.s[k], b.s[k])),
            steady: l(a.steady, b.steady),
        }
    }

    /// The same in the lattice units of a level whose time step and cells are `scale` times as large.
    fn rescaled(mut self, scale: f64) -> Macro {
        self.s = self.s.map(|v| scale * v);
        self.steady *= scale;
        self
    }
}

/// What a cell of D3Q19 holds of the flow beside its density, velocity and strain rate. Along each direction c of its nine
/// pairs, over the pair's weight (in lattice units): how the momentum flux Π = uu − 2νS changes,
/// 4.5 (cc − I/3):(c·∇)Π − 3 c·(∇·Π), and how that, for uu alone, changes once more.
#[derive(Clone, Copy, Debug, Default)]
struct Held {
    odd: [f64; 9],
    even: [f64; 9],
}

/// How much of [`Held`] the cells of a level hold.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Holding {
    /// Both parts, with this viscosity (lattice units): the two-relaxation-time collision.
    Both(f64),
    /// What the even part adds to the stress: the regularised collision, which keeps nothing else.
    Stress,
}

impl Holding {
    /// The same in the lattice units of a level whose viscosity there is `scale` times as large.
    pub(crate) fn rescaled(self, scale: f64) -> Holding {
        match self {
            Holding::Both(nu) => Holding::Both(scale * nu),
            Holding::Stress => Holding::Stress,
        }
    }
}

impl Held {
    /// The same place, for cells that hold this much of it. Next to a body, nothing.
    fn among(corners: &[Corner; 8], cells: &[Option<Local>; 8], holding: Holding) -> Held {
        let Holding::Both(nu) = holding else { return Held::stress(corners, cells) };
        let mut held = Held::default();
        // of uu, from what the cells say, and of −2νS, from how the velocity's gradient differs between them:
        // bends[g][a][b] = ∂²u_a/∂x_b∂x_g
        let mut bends = [[[0.0; 3]; 3]; 3];
        for (k, cell) in corners.iter().zip(cells) {
            let Some(cell) = cell else { return Held::default() };
            for (bend, change) in bends.iter_mut().zip(k.change) {
                bend.iter_mut().flatten().zip(cell.du.iter().flatten()).for_each(|(b, du)| *b += change * du);
            }
            for (p, flux) in cell.flux.iter().enumerate() {
                held.odd[p] += k.weight * flux;
                held.even[p] += dot(pair(p), k.change) * flux;
            }
        }
        // ∇(∇·u) twice and ∇²u
        let push: [f64; 3] = std::array::from_fn(|b| (0..3).map(|a| bends[b][a][a] + bends[a][a][b] + bends[a][b][a]).sum());
        for (p, odd) in held.odd.iter_mut().enumerate() {
            let c = pair(p);
            let bend: f64 = (0..3).map(|g| c[g] * dot(c, bends[g].map(|row| dot(row, c)))).sum();
            *odd -= 2.0 * nu * (4.5 * bend - 1.5 * dot(c, push));
        }
        held
    }

    /// [`Held::among`] with the even part alone.
    fn stress(corners: &[Corner; 8], cells: &[Option<Local>; 8]) -> Held {
        let mut held = Held::default();
        for (k, cell) in corners.iter().zip(cells) {
            let Some(cell) = cell else { return Held::default() };
            for (p, flux) in cell.flux.iter().enumerate() {
                held.even[p] += dot(pair(p), k.change) * flux;
            }
        }
        held
    }

    fn lerp(a: &Held, b: &Held, t: f64) -> Held {
        let l = |a: &[f64; 9], b: &[f64; 9]| std::array::from_fn(|k| a[k] + (b[k] - a[k]) * t);
        Held { odd: l(&a.odd, &b.odd), even: l(&a.even, &b.even) }
    }

    /// The same in the lattice units of a level whose time step and cells are `scale` times as large.
    fn rescaled(self, scale: f64) -> Held {
        Held { odd: self.odd.map(|v| scale * v), even: self.even.map(|v| scale * scale * v) }
    }
}

/// What a cell says of the flow beside it: its density and velocity, and how these change along each axis.
#[derive(Clone, Copy, Debug, Default)]
struct Local {
    rho: f64,
    u: [f64; 3],
    drho: [f64; 3],
    /// `du[a][b] = ∂u_a/∂x_b`
    du: [[f64; 3]; 3],
    /// Along each direction c of the nine pairs, how uu changes there: 4.5 (cc − I/3):(c·∇)uu − 3 c·(∇·uu). Of the cells
    /// of a collision that holds it ([`Held`]).
    flux: [f64; 9],
    /// How much strain is no eddy's ([`Macro::steady`]).
    steady: f64,
}

impl Local {
    /// With [`Local::flux`].
    fn holding(mut self) -> Local {
        let (u, du) = (self.u, self.du);
        // how the velocity changes along `v`
        let along = |v: [f64; 3]| du.map(|g| dot(g, v));
        let (div, swept) = (du[0][0] + du[1][1] + du[2][2], along(u));
        self.flux = std::array::from_fn(|p| {
            let c = pair(p);
            let (cu, ahead) = (dot(c, u), along(c));
            9.0 * cu * dot(c, ahead) - 3.0 * (dot(u, ahead) + dot(c, swept) + cu * div)
        });
        self
    }

    /// What the image of the cell says, on the other side of the domain's side `s` (0 the −side, 1 the +side) across the
    /// axis `b`. In a mirror it is the flow seen there. In a wall the velocity goes on along the curve through the wall's
    /// plane, where it is the wall's, that has this cell's velocity and gradient.
    fn image(mut self, b: usize, s: usize, side: &Beyond) -> Local {
        let into = [1.0, -1.0][s];
        self.drho[b] = -self.drho[b];
        for a in 0..3 {
            match side {
                Beyond::Mirror => {
                    let turn = if a == b { -1.0 } else { 1.0 };
                    self.u[a] *= turn;
                    self.du[a] = self.du[a].map(|v| turn * v);
                    self.du[a][b] = -self.du[a][b];
                }
                Beyond::Wall { u: w, du: dw, slides } => {
                    let (u, g) = (self.u[a] - w[a], into * self.du[a][b]);
                    // (what the wall has of the fluid's velocity it has of its changes too)
                    let share = if a == b { 0.0 } else { *slides };
                    self.du[a] = std::array::from_fn(|c| 2.0 * (1.0 - share) * dw[a][c] + (2.0 * share - 1.0) * self.du[a][c]);
                    (self.u[a], self.du[a][b]) = (w[a] + g - 3.0 * u, into * (8.0 * u - 3.0 * g));
                }
            }
        }
        self
    }
}

/// What is beside a cell across a side of the domain.
#[derive(Clone, Copy, Debug)]
enum Beyond {
    Mirror,
    /// A wall with this velocity there, which changes along itself as `du[a][b] = ∂u_a/∂x_b` has it, and with the fluid
    /// beside it by the share `slides` of what that does (the law of the wall, solver/wall_law.rs).
    Wall { u: [f64; 3], du: [[f64; 3]; 3], slides: f64 },
}

impl Beyond {
    /// The same beside the image of the cell in mirrors, across the axes that `turn` has a −1 for.
    fn seen(self, turn: [f64; 3]) -> Beyond {
        match self {
            Beyond::Mirror => self,
            Beyond::Wall { u, du, slides } => {
                let du = std::array::from_fn(|a| std::array::from_fn(|b| turn[a] * turn[b] * du[a][b]));
                Beyond::Wall { u: std::array::from_fn(|a| turn[a] * u[a]), du, slides }
            }
        }
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The direction of the first of the pair `p` of opposite populations.
fn pair(p: usize) -> [f64; 3] {
    C[2 * p + 1].map(f64::from)
}

/// Lowest relaxation time a refined level runs at without a turbulence model. Coarse levels
/// carry the wake on a grid that under-resolves it; below this they get the Smagorinsky
/// model (sphere in the tunnel at Re 100: a coarse level at τ = 0.512 blew up after one
/// flow-through without it, and gave the uniform-grid drag to 0.3 % with it). What keeps the run
/// going is the regularised collision that comes with the model: a seventh of its strength gives
/// the same flow.
pub const MIN_LAMINAR_TAU: f64 = 0.52;

/// A fine ghost cell and the eight parent cells it is interpolated from.
pub(crate) struct Ghost {
    pub(crate) cell: usize,
    /// Where they are in [`Level::near`].
    pub(crate) from: [u32; 8],
    /// The way from the first of them to the ghost's centre, in the parent's cells.
    pub(crate) t: [f64; 3],
}

/// One of the eight cells around a place, and what its values count with there.
struct Corner {
    /// Its trilinear weight, and how that changes along each axis.
    weight: f64,
    change: [f64; 3],
    /// In the density and the velocity: the weights of the cell's own, and of how they change along each axis.
    value: f64,
    slope: [f64; 3],
}

/// What one of the two cells beside a place along an axis counts with there, in the density and the velocity.
#[derive(Clone, Copy)]
struct End {
    /// Its value, and how that changes along the axis.
    value: f64,
    slope: f64,
    /// How its value changes along another axis.
    other: f64,
}

/// The two cells beside a place that is `t` of the way from the first to the second.
///
/// The place is in the middle, where a cell takes its values from its children, or a quarter of the way from one of the
/// two, where a child has its centre. For a flow of the second degree both are exact, and the way in is the inverse of the
/// way out: whatever the cells hold along an axis, their children give it back. With other weights as exact, what differs
/// from cell to cell loses something each time that it goes into a box and out of it, as if the fluid were more viscous
/// there.
fn beside(t: f64) -> [End; 2] {
    if (t - 0.5).abs() < 0.125 {
        let end = End { value: 0.5, slope: 0.125, other: 0.5 };
        return [end, End { slope: -0.125, ..end }];
    }
    let (near, far) = (End { value: 0.9, slope: 0.16875, other: 0.825 }, End { value: 0.1, slope: -0.01875, other: 0.175 });
    if t < 0.5 { [near, far] } else { [far, near].map(|end| End { slope: -end.slope, ..end }) }
}

/// The eight cells around a place that is `t` cells from the first of them.
fn corners(t: [f64; 3]) -> [Corner; 8] {
    let ends = t.map(beside);
    std::array::from_fn(|k| {
        let at = |a: usize| (k >> a) & 1;
        let end = |a: usize| ends[a][at(a)];
        // the product over the other two axes
        let but = |a: usize, of: &dyn Fn(usize) -> f64| of((a + 1) % 3) * of((a + 2) % 3);
        let line = |a: usize| if at(a) == 1 { t[a] } else { 1.0 - t[a] };
        Corner {
            weight: line(0) * line(1) * line(2),
            change: std::array::from_fn(|a| if at(a) == 1 { but(a, &line) } else { -but(a, &line) }),
            value: end(0).value * end(1).value * end(2).value,
            slope: std::array::from_fn(|a| end(a).slope * but(a, &|b| end(b).other)),
        }
    })
}

/// The eight cells around a place that is `t` cells from the first of those that `say` gives, by their corner (its bit a: the
/// further one along the axis a), and what they say. Between the last cells and a side of the domain the further ones are
/// the images of the nearer: `beyond` tells of that side, beside the cell of a corner, across an axis and on which end of it.
fn surround(t: [f64; 3], holds: bool, say: impl Fn(usize) -> Option<Local>, beyond: impl Fn(usize, usize, usize) -> Beyond) -> ([Corner; 8], [Option<Local>; 8]) {
    // the side that the place is beside along each axis
    let side: [Option<usize>; 3] = t.map(|t| if t < 0.0 { Some(0) } else { (t > 1.0).then_some(1) });
    let within = std::array::from_fn(|a| match side[a] {
        Some(0) => t[a] + 1.0,
        Some(_) => t[a] - 1.0,
        None => t[a],
    });
    let cells = std::array::from_fn(|k| {
        let of = (0..3).fold(k, |of, a| side[a].map_or(of, |s| (of & !(1 << a)) | (s << a)));
        let mut cell = say(of)?;
        let (mut turned, mut seen) = (false, [1.0; 3]);
        for a in 0..3 {
            if let Some(s) = side[a].filter(|&s| (k >> a) & 1 == s) {
                // (a mirror shows the wall beside the cell too)
                let side = beyond(of, a, s).seen(seen);
                cell = cell.image(a, s, &side);
                if let Beyond::Mirror = side {
                    seen[a] = -1.0;
                }
                turned = true;
            }
        }
        Some(if turned && holds { cell.holding() } else { cell })
    });
    (corners(within), cells)
}

/// A parent cell overwritten from its children.
pub(crate) struct Covered {
    pub(crate) cell: usize,
    pub(crate) children: [usize; 8],
    /// Whether the ghost layer, or the flow outside the box, gets anything of it in the next step.
    pub(crate) edge: bool,
    /// Whether all its children, and the cells next to them, are in the fluid.
    plain: bool,
}


pub struct Level {
    pub solver: Solver,
    /// Where this level sits in its parent (`None` for level 0).
    pub region: Option<Region>,
    /// The sides of the domain that it stands on, which it has itself; for level 0 those that a box may stand on.
    pub(crate) on: Sides,
    /// The parent's cells that the ghosts are interpolated from.
    pub(crate) near: Vec<usize>,
    pub(crate) ghosts: Vec<Ghost>,
    pub(crate) covered: Vec<Covered>,
    /// ghost values from the parent at the start and end of the parent's step
    old: Vec<Macro>,
    new: Vec<Macro>,
    /// What the ghosts hold beside them ([`Held`]) at the same two times; empty where the collision holds nothing.
    held: [Vec<Held>; 2],
    /// What they have of the things that the fluid carries.
    rim: carried::Rim,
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

impl Level {
    /// Whether the point `p` is in this level, `rim` cells inside the centres of the ghost layers where it ends in the flow.
    fn holds(&self, p: V3, rim: f64) -> bool {
        let g = self.solver.grid;
        let d = g.dims();
        self.region.is_none()
            || (0..3).all(|a| {
                let from = |s: usize| match self.on[a][s] {
                    // up to the plane of the domain's own side
                    Some(_) => wall_cells(self.on[a][s]) as f64 - 0.5,
                    None => rim,
                };
                let x = (p[a] - g.origin[a]) / g.dx;
                x >= from(0) && x <= (d[a] - 1) as f64 - from(1)
            })
    }
}

/// The cells of the parent that the box `r` covers: all but the rim beside its ghost layers.
fn under(r: &Region, on: &Sides) -> Region {
    let rim = |a: usize, s: usize| usize::from(on[a][s].is_none());
    Region { lo: std::array::from_fn(|a| r.lo[a] + rim(a, 0)), hi: std::array::from_fn(|a| r.hi[a] - rim(a, 1)) }
}

/// The faces of the grid of a box that stands on `on`: those sides, and beside a ghost layer one that nothing reads.
pub(crate) fn box_faces(on: &Sides) -> [[Face; 2]; 3] {
    on.map(|s| match s {
        [None, None] => [Face::Periodic; 2],
        s => s.map(|f| f.unwrap_or(Face::Symmetry)),
    })
}

/// Whether the cell `c` of a box of `d` cells that stands on `on` is in a ghost layer: the first and the last along each
/// axis, but for the sides of the domain. A wall of the domain stays one where the two meet.
pub(crate) fn haunted(c: [usize; 3], d: [usize; 3], on: &Sides) -> bool {
    let end = |a: usize, s: usize| c[a] == [0, d[a] - 1][s];
    let any = |is: &dyn Fn(Option<Face>) -> bool| (0..3).any(|a| (0..2).any(|s| end(a, s) && is(on[a][s])));
    any(&|side| side.is_none()) && !any(&|side| side == Some(Face::Wall))
}

/// Flag the ghost layers of the box `s` that stands on `on`; false when the body reaches one.
fn haunt(s: &mut Solver, on: &Sides) -> bool {
    let g = s.grid;
    for idx in 0..g.n() {
        if !haunted(g.coords3(idx), g.dims(), on) {
            continue;
        }
        if is_solid(s.flags[idx]) {
            return false;
        }
        s.flags[idx] = GHOST;
    }
    true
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
    flow: Vec<(f64, [f64; 3])>,
    /// How much strain is no eddy's in each of them. Empty: none.
    steady: Vec<f64>,
    flags: Vec<u8>,
    /// The sides of these cells that are a mirror.
    mirror: [[bool; 2]; 3],
    /// The grid, and how each side of the domain moves now that is a wall and does.
    grid: Grid,
    moving: [[Option<Motion>; 2]; 3],
    /// What they slide with besides, beside those of these cells where they take the friction of the law of the wall.
    slides: HashMap<usize, V3>,
}

impl Field {
    /// The cells of `s` in the box `r` and up to two outside it.
    fn around(s: &Solver, r: &Region) -> Field {
        Field::of(s, r, |_| true)
    }

    /// Those of them that the box's ghosts ask: none further than three cells inside it.
    fn rim(s: &Solver, r: &Region) -> Field {
        let r = *r;
        Field::of(s, &r, move |c| (0..3).any(|a| c[a] < r.lo[a] + 3 || c[a] + 3 >= r.hi[a]))
    }

    fn of(s: &Solver, r: &Region, asked: impl Fn([usize; 3]) -> bool + Sync) -> Field {
        let d = s.grid.dims();
        Field::some(s, r.lo.map(|v| v.saturating_sub(2)), std::array::from_fn(|a| (r.hi[a] + 2).min(d[a])), asked)
    }

    fn new(s: &Solver, lo: [usize; 3], hi: [usize; 3]) -> Field {
        Field::some(s, lo, hi, |_| true)
    }

    /// The cells `[lo, hi)` of `s`, with the flow in those that are `asked` for.
    fn some(s: &Solver, lo: [usize; 3], hi: [usize; 3], asked: impl Fn([usize; 3]) -> bool + Sync) -> Field {
        let n: [usize; 3] = std::array::from_fn(|a| hi[a] - lo[a]);
        let g = s.grid;
        let (flow, flags) = (0..n[0] * n[1] * n[2])
            .into_par_iter()
            .map(|k| {
                let c = [lo[0] + k % n[0], lo[1] + (k / n[0]) % n[1], lo[2] + k / (n[0] * n[1])];
                let idx = g.idx(c[0], c[1], c[2]);
                (if asked(c) { mac(s, idx) } else { (1.0, [0.0; 3]) }, s.flags[idx])
            })
            .unzip();
        let (d, faces) = (g.dims(), &s.faces);
        let mirror = std::array::from_fn(|a| [lo[a] == 0 && faces[a][0] == Face::Symmetry, hi[a] == d[a] && faces[a][1] == Face::Symmetry]);
        let ramp = f64::from(s.ramp());
        let moving = s.walls.sides.map(|a| a.map(|m| m.map(|m| m.scaled(ramp))));
        let steady = if s.steady.strain.is_empty() {
            vec![]
        } else {
            let cell = |k: usize| g.idx(lo[0] + k % n[0], lo[1] + (k / n[0]) % n[1], lo[2] + k / (n[0] * n[1]));
            (0..n[0] * n[1] * n[2]).into_par_iter().map(|k| s.steady.size(cell(k))).collect()
        };
        let mut f = Field { lo, n, flow, steady, flags, mirror, grid: g, moving, slides: HashMap::new() };
        for (cell, slide) in s.sliding_sides() {
            let c = g.coords3(cell);
            if (0..3).all(|a| (lo[a]..hi[a]).contains(&c[a])) {
                f.slides.insert(f.at(c), slide);
            }
        }
        f
    }

    #[inline]
    fn at(&self, c: [usize; 3]) -> usize {
        (c[0] - self.lo[0]) + self.n[0] * ((c[1] - self.lo[1]) + self.n[1] * (c[2] - self.lo[2]))
    }

    /// The velocity of the wall next to `c` along the axis `b`, on that side of it: its own, and what it slides with besides
    /// for the friction of the law of the wall.
    fn own_and_slide(&self, c: [usize; 3], b: usize, s: usize) -> [V3; 2] {
        let mut slide = if self.slides.is_empty() { [0.0; 3] } else { self.slides.get(&self.at(c)).copied().unwrap_or_default() };
        slide[b] = 0.0;
        let Some(m) = self.moving[b][s] else { return [[0.0; 3], slide] };
        let mut x = self.grid.center(c[0], c[1], c[2]);
        x[b] += [-0.5, 0.5][s] * self.grid.dx;
        [m.along(b, x), slide]
    }

    /// Both of them.
    fn wall(&self, c: [usize; 3], b: usize, s: usize) -> V3 {
        let [own, slide] = self.own_and_slide(c, b, s);
        add(own, slide)
    }

    /// The side of the domain next to `c` along the axis `b`, on that side of it.
    fn beyond(&self, c: [usize; 3], b: usize, s: usize) -> Beyond {
        if self.mirror[b][s] {
            return Beyond::Mirror;
        }
        let [own, slide] = self.own_and_slide(c, b, s);
        let mut over = sub(self.flow[self.at(c)].1, own);
        over[b] = 0.0;
        Beyond::Wall { u: add(own, slide), du: self.moving[b][s].map_or([[0.0; 3]; 3], |m| m.changes(b, self.grid.dx)), slides: along_with(slide, over) }
    }

    /// Density and velocity in the cell next to `c` along the axis `b`, on its − side (`s` 0) or its + side (1): None past the
    /// edge of these cells. In a wall, and beyond a mirror, they are those of the image of `c`, which is what the streaming
    /// makes of them.
    fn beside(&self, c: [usize; 3], b: usize, s: usize) -> Option<(f64, [f64; 3])> {
        let (rho0, u0) = self.flow[self.at(c)];
        let edge = [self.lo[b], self.lo[b] + self.n[b] - 1][s];
        if c[b] == edge {
            let image = std::array::from_fn(|a| if a == b { -u0[a] } else { u0[a] });
            return self.mirror[b][s].then_some((rho0, image));
        }
        let mut next = c;
        next[b] = if s == 0 { c[b] - 1 } else { c[b] + 1 };
        let k = self.at(next);
        Some(match self.flags[k] {
            WALL => {
                let w = self.wall(c, b, s);
                (rho0, std::array::from_fn(|a| 2.0 * w[a] - u0[a]))
            }
            BODY => (rho0, u0),
            _ => self.flow[k],
        })
    }

    /// Whether the cell next to `c` on that side is a wall.
    fn is_wall(&self, c: [usize; 3], b: usize, s: usize) -> bool {
        let mut next = c;
        next[b] = if s == 0 { c[b].wrapping_sub(1) } else { c[b] + 1 };
        (self.lo[b]..self.lo[b] + self.n[b]).contains(&next[b]) && self.flags[self.at(next)] == WALL
    }

    /// Gradients of density, `drho[b] = ∂ρ/∂x_b`, and of velocity, `du[a][b] = ∂u_a/∂x_b`, at cell `c` (grid indices,
    /// lattice units); differences are central, one-sided at the box edge or next to the body. Beside a wall the velocity
    /// follows the curve through the wall's plane half a cell away, where it is the wall's, this cell and the one on the
    /// other side.
    fn grad_at(&self, c: [usize; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
        let here = self.flow[self.at(c)];
        let (mut drho, mut du) = ([0f64; 3], [[0f64; 3]; 3]);
        for b in 0..3 {
            let (lo, hi) = (self.beside(c, b, 0), self.beside(c, b, 1));
            let h = (usize::from(lo.is_some()) + usize::from(hi.is_some())).max(1) as f64;
            let (mut lo, mut hi) = (lo.unwrap_or(here), hi.unwrap_or(here));
            // where the curve is one cell beyond this one
            let beyond = |other: [f64; 3], w: [f64; 3]| std::array::from_fn(|a| other[a] / 3.0 - 2.0 * here.1[a] + w[a] * 8.0 / 3.0);
            match (h == 2.0, self.is_wall(c, b, 0), self.is_wall(c, b, 1)) {
                (true, true, false) => lo.1 = beyond(hi.1, self.wall(c, b, 0)),
                (true, false, true) => hi.1 = beyond(lo.1, self.wall(c, b, 1)),
                _ => {}
            }
            drho[b] = (hi.0 - lo.0) / h;
            for a in 0..3 {
                du[a][b] = (hi.1[a] - lo.1[a]) / h;
            }
        }
        (drho, du)
    }

    /// What the cell `c` (grid indices) says of the flow, with the flux of a collision that `holds` it; in a body, nothing.
    fn local(&self, c: [usize; 3], holds: bool) -> Option<Local> {
        let k = self.at(c);
        (!is_solid(self.flags[k])).then(|| {
            let ((rho, u), (drho, du)) = (self.flow[k], self.grad_at(c));
            let l = Local { rho, u, drho, du, flux: [0.0; 9], steady: self.steady.get(k).copied().unwrap_or(0.0) };
            if holds { l.holding() } else { l }
        })
    }

    /// The flow at a place that is `t` cells from the cell `first` (grid indices), among that and the seven next to it on
    /// the + sides, and what a cell holds there beside it where cells do.
    fn among(&self, first: [usize; 3], t: [f64; 3], holding: Option<Holding>) -> (Macro, Option<Held>) {
        let cell = |k: usize| std::array::from_fn(|a| first[a] + ((k >> a) & 1));
        let (corners, cells) = surround(t, holding.is_some(), |k| self.local(cell(k), holding.is_some()), |k, a, s| self.beyond(cell(k), a, s));
        (Macro::among(&corners, &cells), holding.map(|h| Held::among(&corners, &cells, h)))
    }

    /// [`Field::among`] in the middle of the eight cells, for ones that are in the fluid with all that are next to them: the
    /// same numbers, sooner.
    fn middle(&self, first: [usize; 3]) -> Macro {
        let (at, step) = (self.at(first), [1, self.n[0], self.n[0] * self.n[1]]);
        let (mut inner, mut outer, mut du) = ([0.0; 4], [0.0; 4], [[0.0; 3]; 3]);
        let add = |to: &mut [f64; 4], (rho, u): (f64, [f64; 3])| {
            to[0] += rho;
            (0..3).for_each(|a| to[a + 1] += u[a]);
        };
        for b in 0..3 {
            // the four lines of cells along the axis: two of the eight, and the one before and the one after them
            for j in 0..4 {
                let k = at + (j & 1) * step[(b + 1) % 3] + (j >> 1) * step[(b + 2) % 3];
                let [before, one, two, after] = [k - step[b], k, k + step[b], k + 2 * step[b]].map(|k| self.flow[k]);
                (0..3).for_each(|a| du[a][b] += (two.1[a] - before.1[a] + after.1[a] - one.1[a]) / 16.0);
                add(&mut outer, before);
                add(&mut outer, after);
                if b == 0 {
                    add(&mut inner, one);
                    add(&mut inner, two);
                }
            }
        }
        let mid = |k: usize| (11.0 * inner[k] - outer[k]) / 64.0;
        // (the mean of the eight)
        let steady = if self.steady.is_empty() { 0.0 } else { (0..8).map(|k| self.steady[at + (k & 1) * step[0] + ((k >> 1) & 1) * step[1] + (k >> 2) * step[2]]).sum::<f64>() / 8.0 };
        Macro { rho: mid(0), u: [mid(1), mid(2), mid(3)], s: strain(&du), steady }
    }
}

/// The first of the eight cells of the grid `g` around the point `x` in the box `r`, which stands on `on`, and the way from
/// its centre to the point in cells.
fn around(g: &Grid, r: &Region, on: &Sides, x: V3) -> ([usize; 3], [f64; 3]) {
    let xi: [f64; 3] = std::array::from_fn(|a| (x[a] - g.origin[a]) / g.dx);
    let first = between(xi, r, on);
    (first, std::array::from_fn(|a| xi[a] - first[a] as f64))
}

/// The strain rate (xx, yy, zz, xy, xz, yz) of the velocity gradient `du[a][b] = ∂u_a/∂x_b`.
fn strain(du: &[[f64; 3]; 3]) -> [f64; 6] {
    [du[0][0], du[1][1], du[2][2], 0.5 * (du[0][1] + du[1][0]), 0.5 * (du[0][2] + du[2][0]), 0.5 * (du[1][2] + du[2][1])]
}

/// S:S of the strain rate `s`.
fn squared(s: &[f64; 6]) -> f64 {
    s[0] * s[0] + s[1] * s[1] + s[2] * s[2] + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5])
}

/// The relaxation time τ = 3ν + ½ where the strain rate is `s`, `steady` of which is no eddy's, with the eddy viscosity where there is a
/// turbulence model.
fn relaxation(r: &Relax, s: &[f64; 6], steady: f64) -> f64 {
    r.tau0 + if r.les { 3.0 * r.cs2 * ((2.0 * squared(s)).sqrt() - steady).max(0.0) } else { 0.0 }
}

/// What the cells of a level hold of the flow beside its density, velocity and strain rate ([`Held`]). With the cumulant
/// collision it is as good as nothing: that takes the flow as one that moves along with the cell sees it, where all of
/// this but a share of the viscosity is gone.
pub(crate) fn holding(lat: &Lat, r: &Relax) -> Option<Holding> {
    (lat.q == Q).then(|| if r.les { Holding::Stress } else { Holding::Both((r.tau0 - 0.5) / 3.0) })
}

/// What the populations of such a level have of the odd and of the even part of [`Held`], over their weights.
///
/// Its collision relaxes what is odd in the populations in a time τ₋ of its own, a long one where the viscosity is low, or
/// in one step where it is regularised. In a steady flow f = e − τ g, with g⁻ = c·∇e⁺ − (τ − ½) c·∇g⁺ and
/// g⁺ = c·∇e⁻ − (τ₋ − ½) c·∇g⁻ (e the equilibrium, + the even part and − the odd one), and the collision leaves
/// e − (τ − 1) g; the regularised one only what of that is a stress.
pub(crate) fn shares(tau: f64, r: &Relax) -> [f64; 2] {
    let slow = if r.les { 1.0 } else { 1.0 / r.wm };
    [1.0 - slow, (tau - 1.0) * (slow - 0.5)]
}

/// Post-collision populations with density `rho`, velocity `u` and strain rate `s` (all in
/// this solver's lattice units), regularised: equilibrium plus the second-order non-equilibrium
/// part Π* = (1 − 1/τ) Π_neq, Π_neq = −2 ρ c_s² τ S, with τ including the LES eddy viscosity.
/// Where something acts on the fluid, as `law` says, the equilibrium has the velocity it leaves with.
/// `held` is what the cell holds beside that, for a level that does ([`holding`]). The cumulant collision leaves its own
/// populations with that stress.
fn rebuild(lat: &Lat, r: Relax, law: Option<&Law>, m: &Macro, held: Option<&Held>, out: &mut [f64]) {
    let tau = relaxation(&r, &m.s, m.steady);
    let rho_eq = if r.inc { 1.0 } else { m.rho };
    // Π* = (1 − 1/τ)(−2 ρ c_s² τ S) = −(2/3) ρ (τ − 1) S
    let k = -(2.0 / 3.0) * rho_eq * (tau - 1.0);
    let mut p = m.s.map(|v| k * v);
    let u = law.map_or(m.u, |l| l.after(m.u));
    let [odd, even] = shares(tau, &r).map(|s| rho_eq * s);
    if let Some(h) = held.filter(|_| r.les) {
        // the stress that goes with the even part: Σ c c f
        for (q, v) in h.even.iter().enumerate() {
            let (c, v) = (pair(q), 2.0 * lat.w64[2 * q + 1] * even * v);
            for (p, [a, b]) in p.iter_mut().zip([[0, 0], [1, 1], [2, 2], [0, 1], [0, 2], [1, 2]]) {
                *p += c[a] * c[b] * v;
            }
        }
    }
    let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    let tr = (p[0] + p[1] + p[2]) / 3.0;
    if lat.q != Q {
        return cumulant_cell(m.rho, u, [p[0] - tr, p[1] - tr, p[2] - tr, p[3], p[4], p[5]], out);
    }
    for i in 0..lat.q {
        let c = lat.c[i];
        let (cx, cy, cz) = (c[0] as f64, c[1] as f64, c[2] as f64);
        // (c c − I/3) : Π*
        let qp = cx * cx * p[0] + cy * cy * p[1] + cz * cz * p[2] + 2.0 * (cx * cy * p[3] + cx * cz * p[4] + cy * cz * p[5]) - tr;
        out[i] = lat.geq64(i, m.rho - 1.0, rho_eq, u, usq) + lat.w64[i] * 4.5 * qp;
    }
    if let Some(h) = held.filter(|_| !r.les) {
        for p in 0..9 {
            let (i, w) = (2 * p + 1, lat.w64[2 * p + 1]);
            out[i] += w * (even * h.even[p] + odd * h.odd[p]);
            out[i + 1] += w * (even * h.even[p] - odd * h.odd[p]);
        }
    }
}

impl Refined {
    /// Build the levels. `base` is the coarsest level (the whole tunnel, with its faces,
    /// viscosity and obstacles); `regions[l]` is level l+1's box in level l's cells.
    /// `velocity` gives each level's initial velocity. The obstacles go to the finest level,
    /// which must contain them with a margin.
    pub fn new(base: Setup, regions: &[Region], velocity: impl Fn() -> VelocityFn) -> Result<Refined, String> {
        Refined::with_moving_walls(base, regions, velocity, &MovingWalls::default())
    }

    /// [`Refined::new`] with walls that move.
    pub fn with_moving_walls(base: Setup, regions: &[Region], velocity: impl Fn() -> VelocityFn, walls: &MovingWalls) -> Result<Refined, String> {
        let Setup { grid, collision, faces, nu, smagorinsky, obstacles, velocity: v0, ramp_steps, incompressible, sponge, precision } = base;
        if regions.is_empty() {
            let s = Solver::with_moving_walls(Setup { grid, collision, faces, nu, smagorinsky, obstacles, velocity: v0, ramp_steps, incompressible, sponge, precision }, walls);
            return Ok(Refined::single(s));
        }
        let (grids, on) = nest(grid, &faces, regions)?;
        let nlev = grids.len();
        let mut levels = Vec::with_capacity(nlev);
        let mut obstacles = Some(obstacles);
        let mut v0 = Some(v0);
        for (l, g) in grids.iter().enumerate() {
            let finest = l + 1 == nlev;
            let setup = Setup {
                grid: *g,
                collision,
                faces: if l == 0 { faces } else { box_faces(&on[l]) },
                nu: nu * (1u64 << l) as f64,
                // a coarse level whose own τ is too close to ½ for a stable laminar run gets
                // the Smagorinsky model; in the smooth far field its eddy viscosity is tiny
                smagorinsky: smagorinsky.or_else(|| (3.0 * nu * (1u64 << l) as f64 + 0.5 < MIN_LAMINAR_TAU).then_some(0.14)),
                obstacles: if finest { obstacles.take().unwrap() } else { Vec::<Obstacle>::new() },
                velocity: if l == 0 { v0.take().unwrap() } else { velocity() },
                // each level takes 2^l steps while the coarsest takes one
                ramp_steps: ramp_steps << l,
                incompressible,
                sponge: if l == 0 { sponge } else { None },
                precision,
            };
            let mut s = Solver::with_moving_walls(setup, walls);
            if l > 0 && !haunt(&mut s, &on[l]) {
                return Err(format!("the body reaches the edge of refinement level {l}"));
            }
            levels.push(Level { solver: s, region: if l == 0 { None } else { Some(regions[l - 1]) }, on: on[l], near: vec![], ghosts: vec![], covered: vec![], old: vec![], new: vec![], held: Default::default(), rim: Default::default() });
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
        let on = self.levels[l].on;
        let flags = &self.levels[l].solver.flags;
        // the ghost layer: the faces of the box inside the flow
        let ghosts: Vec<(usize, [f64; 3], [usize; 8])> = (0..fg.n())
            .into_par_iter()
            .filter(|&idx| flags[idx] == GHOST)
            .map(|idx| {
                let c = fg.coords3(idx);
                let (first, t) = around(&pg, &r, &on, fg.center(c[0], c[1], c[2]));
                (idx, t, std::array::from_fn(|k| pg.idx(first[0] + (k & 1), first[1] + ((k >> 1) & 1), first[2] + ((k >> 2) & 1))))
            })
            .collect();
        let mut near: Vec<usize> = ghosts.iter().flat_map(|g| g.2).collect();
        near.par_sort_unstable();
        near.dedup();
        let slot = |cell: usize| near.binary_search(&cell).unwrap() as u32;
        let ghosts: Vec<Ghost> = ghosts.into_par_iter().map(|(cell, t, from)| Ghost { cell, from: from.map(slot), t }).collect();
        let mut covered = vec![];
        let (under, wall) = (under(&r, &on), on.map(|s| wall_cells(s[0])));
        for z in under.lo[2]..under.hi[2] {
            for y in under.lo[1]..under.hi[1] {
                for x in under.lo[0]..under.hi[0] {
                    let f0: [usize; 3] = std::array::from_fn(|a| 2 * ([x, y, z][a] - r.lo[a]) + wall[a]);
                    let children = std::array::from_fn(|k| fg.idx(f0[0] + (k & 1), f0[1] + ((k >> 1) & 1), f0[2] + ((k >> 2) & 1)));
                    // the flow outside the box and the gradients for the ghosts take from the outermost of these cells, and
                    // before it is written again a step has brought it something of the next
                    let edge = (0..3).any(|a| (on[a][0].is_none() && [x, y, z][a] < under.lo[a] + 2) || (on[a][1].is_none() && [x, y, z][a] + 2 >= under.hi[a]));
                    covered.push(Covered { cell: pg.idx(x, y, z), children, edge, plain: false });
                }
            }
        }
        let (d, step) = (fg.dims(), [1, fg.dims()[0], fg.dims()[0] * fg.dims()[1]]);
        covered.par_iter_mut().for_each(|cv| {
            let (first, fluid) = (fg.coords3(cv.children[0]), |k: usize| !is_solid(flags[k]));
            cv.plain = (0..3).all(|a| first[a] > 0 && first[a] + 2 < d[a])
                && cv.children.iter().all(|&k| fluid(k))
                && (0..3).all(|a| (0..8).all(|j| fluid(if (j >> a) & 1 == 0 { cv.children[j] - step[a] } else { cv.children[j] + step[a] })));
        });
        let n = ghosts.len();
        let lv = &mut self.levels[l];
        lv.near = near;
        lv.ghosts = ghosts;
        lv.covered = covered;
        lv.old = vec![Macro::default(); n];
        lv.new = vec![Macro::default(); n];
        let holds = holding(lv.solver.lat, &lv.solver.relax).is_some();
        lv.held = [0, 1].map(|_| vec![Held::default(); if holds { n } else { 0 }]);
        self.couple_carried(l);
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
        let on = sides(&s.faces);
        Refined { levels: vec![Level { solver: s, region: None, on, near: vec![], ghosts: vec![], covered: vec![], old: vec![], new: vec![], held: Default::default(), rim: Default::default() }], force: [0.0; 3], torque: [0.0; 3], surf: vec![], surf_acc: vec![], time: 0 }
    }

    /// Start every level from the equilibrium of the density and velocity `f` gives at each
    /// point (physical units as [`Solver::set_equilibrium`]), then couple the levels again.
    pub fn set_equilibrium(&mut self, f: impl Fn(V3) -> (f64, [f64; 3]) + Sync) {
        for lv in &mut self.levels {
            lv.solver.set_equilibrium(&f);
        }
        self.couple_start();
    }

    fn couple_start(&mut self) {
        let n = self.levels.len();
        for l in (1..n).rev() {
            self.restrict(l);
        }
        for l in 1..n {
            self.sample(l, false);
            self.fill_ghosts(l, 0.0);
        }
    }

    /// Add the velocity `f` gives at each point to the flow that every level starts with ([`Solver::stir`]), then couple the
    /// levels again.
    pub fn stir(&mut self, f: impl Fn(V3) -> [f64; 3] + Sync) {
        for lv in &mut self.levels {
            lv.solver.stir(&f);
        }
        self.couple_start();
    }

    /// Let `gusts` (in the coarsest level's lattice units) come in with the wind from now on; None: the wind is steady.
    /// The faces of the domain are the coarsest level's.
    pub fn set_gusts(&mut self, gusts: Option<&crate::solver::Gusts>) {
        self.levels[0].solver.set_gusts(gusts);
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
        let lv = &self.levels[l];
        let d = lv.solver.grid.dims();
        let within = |r: Region| (0..3).all(|a| c[a] >= r.lo[a] && c[a] < r.hi[a]);
        let rim = |a: usize, s: usize| if lv.on[a][s].is_some() { 0 } else { 2 };
        let own = Region { lo: std::array::from_fn(|a| rim(a, 0)), hi: std::array::from_fn(|a| d[a] - rim(a, 1)) };
        let finer = self.levels.get(l + 1).and_then(|f| Some(under(&f.region?, &f.on)));
        (l == 0 || within(own)) && !finer.is_some_and(within)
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
            let (dx, dt) = (dx0 / (1u64 << l) as f64, dt0 / (1u64 << l) as f64);
            // lattice ε to m²/s³
            let unit = dx * dx / (dt * dt * dt);
            let eps: Vec<f64> = (0..g.n())
                .into_par_iter()
                .filter(|&i| s.flags[i] == FLUID && !covered[i])
                .map(|i| {
                    let s = strain(&field.grad_at(g.coords3(i)).1);
                    2.0 / 3.0 * (relaxation(&r, &s, field.steady.get(i).copied().unwrap_or(0.0)) - 0.5) * squared(&s) * unit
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
        // in the fine level's lattice units: its cells and its time step are half the parent's, and its viscosity is twice
        let holding = holding(lv.solver.lat, &lv.solver.relax).map(|h| h.rescaled(0.5));
        // the ghosts' stencils reach one parent cell outside the box, their differences two
        let field = Field::rim(p, &r);
        let near: Vec<Option<Local>> = lv.near.par_iter().map(|&k| field.local(pg.coords3(k), holding.is_some())).collect();
        let at = |gh: &Ghost| {
            let cell = |k: usize| gh.from[k] as usize;
            let (corners, cells) = surround(gh.t, holding.is_some(), |k| near[cell(k)], |k, a, s| field.beyond(pg.coords3(lv.near[cell(k)]), a, s));
            let held = holding.map(|h| Held::among(&corners, &cells, h).rescaled(0.5));
            (Macro::among(&corners, &cells).rescaled(0.5), held)
        };
        let out = if into_new { &mut lv.new } else { &mut lv.old };
        if holding.is_some() {
            let held = &mut lv.held[usize::from(into_new)];
            out.par_iter_mut().zip(held).zip(&lv.ghosts).for_each(|((m, h), gh)| {
                let (flow, held) = at(gh);
                (*m, *h) = (flow, held.unwrap_or_default());
            });
        } else {
            out.par_iter_mut().zip(&lv.ghosts).for_each(|(m, gh)| *m = at(gh).0);
        }
        self.sample_carried(l, into_new);
    }

    /// Write level `l`'s ghost layer at fraction `t` of its parent's step.
    fn fill_ghosts(&mut self, l: usize, t: f64) {
        self.write_ghosts(l, t, false);
        self.fill_carried(l, t);
    }

    /// Give the ghosts of level `l` the populations they have at fraction `t` of the parent's step: before the level's own step, or
    /// `after` it, where the step puts those of its cells.
    fn write_ghosts(&mut self, l: usize, t: f64, after: bool) {
        let Level { solver: s, ghosts, old, new, held: [held, held_new], .. } = &mut self.levels[l];
        let Solver { src, dst, lat, relax, zones, steady, .. } = s;
        if !steady.strain.is_empty() {
            for (ghost, (a, b)) in ghosts.iter().zip(old.iter().zip(new.iter())) {
                steady.strain[ghost.cell] = crate::solver::eddies::sized(a.steady + (b.steady - a.steady) * t);
            }
        }
        let to = if after { dst } else { src };
        to.set_cells(lat.q, ghosts.len(), |k| ghosts[k].cell, 256, |_| (), |_, k, out| {
            let held = held.get(k).map(|h| Held::lerp(h, &held_new[k], t));
            rebuild(lat, *relax, zones.at(ghosts[k].cell), &Macro::lerp(&old[k], &new[k], t), held.as_ref(), out);
            true
        });
    }

    /// Overwrite the parent cells under level `l` from their children.
    fn restrict(&mut self, l: usize) {
        let (head, tail) = self.levels.split_at_mut(l);
        let p = &mut head[l - 1].solver;
        let f = &tail[0].solver;
        let fg = f.grid;
        let covered = &tail[0].covered;
        // the parent's cell has its centre in the middle of its children, its time step is twice theirs and its viscosity half
        let holding = holding(p.lat, &p.relax).map(|h| h.rescaled(2.0));
        let Solver { src, lat, relax, zones, flags, .. } = p;
        // a few of the parent's layers at a time: what the fine level's cells there say stays close to the processor
        let layer = covered.iter().take_while(|cv| fg.coords3(cv.children[0])[2] == fg.coords3(covered[0].children[0])[2]).count();
        let layers = |of: std::ops::Range<usize>| {
            let z = |k: usize| fg.coords3(covered[k].children[0])[2];
            Field::new(f, [0, 0, z(of.start).saturating_sub(1)], [fg.dims()[0], fg.dims()[1], (z(of.end - 1) + 3).min(fg.dims()[2])])
        };
        src.set_cells(lat.q, covered.len(), |k| covered[k].cell, 8 * layer, layers, |field, k, out| {
            let cv = &covered[k];
            if flags[cv.cell] != FLUID {
                return false;
            }
            let first = fg.coords3(cv.children[0]);
            let holding = holding.filter(|_| cv.edge);
            let (m, held) = if cv.plain && holding.is_none() { (field.middle(first), None) } else { field.among(first, [0.5; 3], holding) };
            rebuild(lat, *relax, zones.at(cv.cell), &m.rescaled(2.0), held.map(|h| h.rescaled(2.0)).as_ref(), out);
            true
        });
        self.restrict_carried(l);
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
                if self.levels[l + 1].solver.cargo.weighs() {
                    // (light gas goes by what is round a cell when its step is over)
                    self.write_ghosts(l + 1, 0.5 * (sub + 1) as f64, true);
                }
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
            if self.levels[l].solver.cargo.weighs() {
                self.levels[l].solver.push_beside_box();
            }
            self.settle_carried(l + 1);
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
        self.look();
    }

    /// Velocity and density at a point from the finest level that contains it.
    pub fn sample_moments(&self, p: V3) -> (f64, [f64; 3]) {
        self.levels[self.level_read_at(p)].solver.sample_moments(p)
    }

    /// The level whose flow [`Refined::sample_moments`] reads at `p`: the finest that contains it.
    pub fn level_read_at(&self, p: V3) -> usize {
        let holds = |lv: &Level| lv.holds(p, 1.0);
        self.levels.iter().rposition(holds).unwrap_or(0)
    }

    /// Level whose interior holds point `p`, finest first.
    pub fn level_at(&self, p: V3) -> usize {
        self.levels.iter().rposition(|lv| lv.holds(p, 0.5)).unwrap_or(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A level on the grid `g` with a `flow` in every cell of it, and the domain's `side` at its start along the axis `b`.
    fn level(g: &Grid, b: usize, side: Option<Face>, flow: impl Fn([usize; 3]) -> (f64, [f64; 3])) -> Field {
        let wall = |c: [usize; 3]| side == Some(Face::Wall) && c[b] == 0;
        let (flow, flags) = (0..g.n()).map(|k| g.coords3(k)).map(|c| if wall(c) { ((1.0, [0.0; 3]), WALL) } else { (flow(c), FLUID) }).unzip();
        let mut mirror = [[false; 2]; 3];
        mirror[b][0] = side == Some(Face::Symmetry);
        let steady = (0..g.n()).map(|k| 1e-3 * (k % 7) as f64).collect();
        Field { lo: [0; 3], n: g.dims(), flow, steady, flags, mirror, grid: *g, moving: Default::default(), slides: HashMap::new() }
    }

    /// A box in a level of 12 cells each way that has the domain's `side` at its start along the axis `b`: the level's grid,
    /// the box, the sides it stands on and its own grid.
    fn nested(b: usize, side: Option<Face>) -> (Grid, Region, Sides, Grid) {
        let p = Grid::new([12; 3], [0.5; 3], 1.0);
        let mut of = [[None; 2]; 3];
        of[b][0] = side;
        let mut r = Region { lo: [2; 3], hi: [10; 3] };
        r.lo[b] = side.map_or(2, |s| wall_cells(Some(s)));
        assert!(fits(&r, p.dims(), &of));
        let on = stands_on(&r, p.dims(), &of);
        assert_eq!(on[b][0], side);
        (p, r, on, child_grid(&p, &r, &on))
    }

    const SIDES: [Option<Face>; 3] = [None, Some(Face::Symmetry), Some(Face::Wall)];

    /// Values between −½ and ½ that nothing can be said of.
    fn any() -> impl FnMut() -> f64 {
        let mut seed = 1u64;
        move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 40) as f64 / (1u64 << 24) as f64 - 0.5
        }
    }

    #[test]
    fn what_goes_into_a_box_comes_out_as_it_was() {
        for (b, side) in (0..3).flat_map(|b| SIDES.map(|s| (b, s))) {
            let (pg, r, on, fg) = nested(b, side);
            // whatever the cells hold, as long as it differs along one axis only
            let mut any = any();
            let layers: Vec<[f64; 4]> = (0..12).map(|_| [0; 4].map(|_| any())).collect();
            let held = |c: [usize; 3]| (1.0 + layers[c[b]][0], [layers[c[b]][1], layers[c[b]][2], layers[c[b]][3]]);
            let parent = level(&pg, b, side, held);
            let child = level(&fg, b, side, |c| {
                let (first, t) = around(&pg, &r, &on, fg.center(c[0], c[1], c[2]));
                let m = parent.among(first, t, None).0;
                (m.rho, m.u)
            });
            let under = under(&r, &on);
            for c in (0..pg.n()).map(|k| pg.coords3(k)).filter(|c| (0..3).all(|a| c[a] >= under.lo[a] && c[a] < under.hi[a])) {
                let first = std::array::from_fn(|a| 2 * (c[a] - r.lo[a]) + wall_cells(on[a][0]));
                let (m, (rho, u)) = (child.among(first, [0.5; 3], None).0, held(c));
                let off = (0..3).map(|a| (m.u[a] - u[a]).abs()).fold((m.rho - rho).abs(), f64::max);
                // beside a wall the curve through its plane has a hair of the next cells in it
                let most = if side == Some(Face::Wall) { 1.5e-3 } else { 1e-12 };
                assert!(off < most, "axis {b}, {side:?}, cell {c:?}: {off:.1e} off");
            }
        }
    }

    #[test]
    fn a_child_has_a_flow_of_the_second_degree_as_it_is() {
        for (b, side) in (0..3).flat_map(|b| SIDES.map(|s| (b, s))) {
            let (pg, r, on, fg) = nested(b, side);
            let (c, d) = ((b + 1) % 3, (b + 2) % 3);
            let plane = r.lo[b] as f64;
            let flow = |x: V3| {
                let (z, across) = (x[b] - plane, 0.3 + 0.02 * x[c] - 0.01 * x[d]);
                let mut u = [0.0; 3];
                match side {
                    // tied to the plane: still in a wall, and in a mirror even along it and odd across it
                    Some(Face::Wall) => (u[c], u[d], u[b]) = (across * z - 0.02 * z * z, 0.01 * z * z, 0.03 * z * z),
                    Some(_) => (u[c], u[d], u[b]) = (across + 0.02 * z * z, 0.1 - 0.01 * x[c] * x[d], 0.03 * z * x[d]),
                    None => (u[c], u[d], u[b]) = (across * z, 0.02 * x[c] * x[d] - 0.03 * z * z, across * x[c]),
                }
                u
            };
            let parent = level(&pg, b, side, |i| (1.0, flow(pg.center(i[0], i[1], i[2]))));
            for i in (0..fg.n()).map(|k| fg.coords3(k)).filter(|i| i[b] >= wall_cells(side)) {
                let x = fg.center(i[0], i[1], i[2]);
                let (first, t) = around(&pg, &r, &on, x);
                let (m, u) = (parent.among(first, t, None).0, flow(x));
                assert!((0..3).all(|a| (m.u[a] - u[a]).abs() < 1e-12), "axis {b}, {side:?}, {i:?}: {m:?}, not {u:?}");
                // for the second degree the difference between two places is the gradient in the middle of them
                let step = |a: usize, by: f64| flow(std::array::from_fn(|k| x[k] + if k == a { by } else { 0.0 }));
                let s = strain(&std::array::from_fn(|u| std::array::from_fn(|a| step(a, 0.5)[u] - step(a, -0.5)[u])));
                assert!((0..6).all(|j| (m.s[j] - s[j]).abs() < 1e-12), "axis {b}, {side:?}, {i:?}: {m:?}, not {s:?}");
            }
        }
    }

    #[test]
    fn a_child_beside_a_wall_that_moves_has_the_flow_that_goes_with_it() {
        for b in 0..3 {
            let (pg, r, on, fg) = nested(b, Some(Face::Wall));
            let (c, d) = ((b + 1) % 3, (b + 2) % 3);
            // it slides along itself and turns, about an axis across it and a little about one along it
            let mut motion = Motion { slide: [0.03; 3], turn: [0.0; 3], about: [4.0, 5.0, 3.0] };
            (motion.turn[b], motion.turn[c]) = (0.01, 0.002);
            let plane = r.lo[b] as f64;
            let flow = |x: V3| {
                let mut on_it = x;
                on_it[b] = plane;
                let (z, mut u) = (x[b] - plane, motion.along(b, on_it));
                u[c] += (0.3 + 0.02 * x[c] - 0.01 * x[d]) * z - 0.02 * z * z;
                u[d] += 0.01 * z * z;
                u[b] += 0.03 * z * z;
                u
            };
            let mut parent = level(&pg, b, Some(Face::Wall), |i| (1.0, flow(pg.center(i[0], i[1], i[2]))));
            parent.moving[b][0] = Some(motion);
            for i in (0..fg.n()).map(|k| fg.coords3(k)).filter(|i| i[b] >= 1) {
                let x = fg.center(i[0], i[1], i[2]);
                let (first, t) = around(&pg, &r, &on, x);
                let (m, u) = (parent.among(first, t, None).0, flow(x));
                assert!((0..3).all(|a| (m.u[a] - u[a]).abs() < 1e-12), "axis {b}, {i:?}: {m:?}, not {u:?}");
                let step = |a: usize, by: f64| flow(std::array::from_fn(|k| x[k] + if k == a { by } else { 0.0 }));
                let s = strain(&std::array::from_fn(|u| std::array::from_fn(|a| step(a, 0.5)[u] - step(a, -0.5)[u])));
                assert!((0..6).all(|j| (m.s[j] - s[j]).abs() < 1e-12), "axis {b}, {i:?}: {m:?}, not {s:?}");
            }
        }
    }

    /// Where a wall takes the friction of the law of the wall it goes along with the fluid beside it, by some of its speed or
    /// by all of it: the finer cells beside it have the flow that has that speed at the wall.
    #[test]
    fn a_child_beside_a_wall_that_goes_along_has_the_flow_over_it() {
        for (b, share) in (0..3).flat_map(|b| [0.35, 1.0].map(|s| (b, s))) {
            let (pg, r, on, fg) = nested(b, Some(Face::Wall));
            let (c, d) = ((b + 1) % 3, (b + 2) % 3);
            let mut motion = Motion { slide: [0.03; 3], turn: [0.0; 3], about: [4.0, 5.0, 3.0] };
            motion.turn[b] = 0.01;
            let plane = r.lo[b] as f64;
            // over the wall itself, in the middle of the first cells
            let over = |x: V3| {
                let mut u = [0.0; 3];
                (u[c], u[d]) = (0.3 + 0.02 * x[c] - 0.01 * x[d], 0.1 - 0.03 * x[c]);
                u
            };
            let flow = |x: V3| {
                let mut on_it = x;
                on_it[b] = plane;
                add(motion.along(b, on_it), over(x).map(|u| u * (share + 2.0 * (1.0 - share) * (x[b] - plane))))
            };
            let mut parent = level(&pg, b, Some(Face::Wall), |i| (1.0, flow(pg.center(i[0], i[1], i[2]))));
            parent.moving[b][0] = Some(motion);
            for i in (0..pg.n()).map(|k| pg.coords3(k)).filter(|i| i[b] == 1) {
                let slide = over(pg.center(i[0], i[1], i[2])).map(|u| share * u);
                parent.slides.insert(parent.at(i), slide);
            }
            for i in (0..fg.n()).map(|k| fg.coords3(k)).filter(|i| i[b] >= 1) {
                let x = fg.center(i[0], i[1], i[2]);
                let (first, t) = around(&pg, &r, &on, x);
                let (m, u) = (parent.among(first, t, None).0, flow(x));
                assert!((0..3).all(|a| (m.u[a] - u[a]).abs() < 1e-12), "axis {b}, share {share}, {i:?}: {m:?}, not {u:?}");
                let step = |a: usize, by: f64| flow(std::array::from_fn(|k| x[k] + if k == a { by } else { 0.0 }));
                let s = strain(&std::array::from_fn(|u| std::array::from_fn(|a| step(a, 0.5)[u] - step(a, -0.5)[u])));
                assert!((0..6).all(|j| (m.s[j] - s[j]).abs() < 1e-12), "axis {b}, share {share}, {i:?}: {m:?}, not {s:?}");
            }
        }
    }

    /// In the corner between such a wall and a mirror, too: the wall goes along with the fluid there as the mirror shows both.
    #[test]
    fn a_child_in_the_corner_of_such_a_wall_and_a_mirror_has_the_flow_over_it() {
        let ways = (0..3).flat_map(|b| [(b, (b + 1) % 3, (b + 2) % 3), (b, (b + 2) % 3, (b + 1) % 3)]);
        for ((b, c, d), share) in ways.flat_map(|w| [0.35, 1.0].map(|s| (w, s))) {
            // the wall lies across b with its plane at 1, and the mirror across c at 0
            let pg = Grid::new([12; 3], [0.5; 3], 1.0);
            let mut of = [[None; 2]; 3];
            (of[b][0], of[c][0]) = (Some(Face::Wall), Some(Face::Symmetry));
            let mut r = Region { lo: [2; 3], hi: [10; 3] };
            (r.lo[b], r.lo[c]) = (1, 0);
            let on = stands_on(&r, pg.dims(), &of);
            let fg = child_grid(&pg, &r, &on);
            let over = |x: V3| {
                let mut u = [0.0; 3];
                (u[c], u[d]) = (0.04 * x[c], 0.3 + 0.02 * x[d]);
                u
            };
            let flow = |x: V3| over(x).map(|u| u * (share + 2.0 * (1.0 - share) * (x[b] - 1.0)));
            let mut parent = level(&pg, b, Some(Face::Wall), |i| (1.0, flow(pg.center(i[0], i[1], i[2]))));
            parent.mirror[c][0] = true;
            for i in (0..pg.n()).map(|k| pg.coords3(k)).filter(|i| i[b] == 1) {
                let slide = over(pg.center(i[0], i[1], i[2])).map(|u| share * u);
                parent.slides.insert(parent.at(i), slide);
            }
            for i in (0..fg.n()).map(|k| fg.coords3(k)).filter(|i| i[b] >= 1) {
                let x = fg.center(i[0], i[1], i[2]);
                let (first, t) = around(&pg, &r, &on, x);
                let (m, u) = (parent.among(first, t, None).0, flow(x));
                assert!((0..3).all(|a| (m.u[a] - u[a]).abs() < 1e-12), "axes {b} and {c}, share {share}, {i:?}: {m:?}, not {u:?}");
                let step = |a: usize, by: f64| flow(std::array::from_fn(|k| x[k] + if k == a { by } else { 0.0 }));
                let s = strain(&std::array::from_fn(|u| std::array::from_fn(|a| step(a, 0.5)[u] - step(a, -0.5)[u])));
                assert!((0..6).all(|j| (m.s[j] - s[j]).abs() < 1e-12), "axes {b} and {c}, share {share}, {i:?}: {m:?}, not {s:?}");
            }
        }
    }

    #[test]
    fn the_middle_of_eight_cells_is_the_same_the_short_way() {
        let g = Grid::new([6; 3], [0.5; 3], 1.0);
        let mut any = any();
        let held: Vec<[f64; 4]> = (0..g.n()).map(|_| [0; 4].map(|_| any())).collect();
        let field = level(&g, 0, None, |c| {
            let v = held[g.idx(c[0], c[1], c[2])];
            (1.0 + v[0], [v[1], v[2], v[3]])
        });
        let (long, short) = (field.among([2; 3], [0.5; 3], None).0, field.middle([2; 3]));
        let flat = |m: &Macro| [m.rho, m.u[0], m.u[1], m.u[2], m.s[0], m.s[1], m.s[2], m.s[3], m.s[4], m.s[5], m.steady];
        flat(&long).iter().zip(flat(&short)).for_each(|(a, b)| assert!((a - b).abs() < 1e-14, "{long:?} against {short:?}"));
    }
}
