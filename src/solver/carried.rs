// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the fluid carries along: smoke, a gas that is let out, heat.
//!
//! The amount C of it in a unit of the fluid goes where the fluid goes, and spreads by itself and by the eddies:
//!
//! ```text
//!     ∂(ρC)/∂t + ∇·(ρuC) = ∇·(ρ(D + ν_t/Sc_t) ∇C) + S.
//! ```
//!
//! # On the links
//!
//! The lattice says to the last digit how much fluid goes from one cell to another in a step: along the link c the populations
//! f(x, c) go to the cell x + c, and f(x + c, −c) come back. What the fluid carries goes with that. So this is a finite volume
//! whose faces are the links:
//!
//! ```text
//!     ρ'C' = ρC + Σ [ a C_a + 6 D w (C(x − c) − C) ] + S,    a = f(x − c, c) − f(x, −c),
//! ```
//!
//! and with ρ' = ρ + Σ a
//!
//! ```text
//!     C' = C + ( Σ [ a (C_a − C) + 6 D w (C(x − c) − C) ] + S ) / ρ'.
//! ```
//!
//! What is the same everywhere stays the same in this to the last bit, whatever the flow does and however its walls lie, and
//! what goes out of one cell comes into another. (Populations of their own for what is carried, which is how it is often done
//! on a lattice, know nothing of what the flow's own do at a wall that lies askew to the cells. A stream along such a wall
//! drives the gas into its steps, and it piles up there.)
//!
//! C_a, what the fluid has that goes along the link, is between that of the cell it comes from and that of the one it goes to.
//! Along the link lie four cells, C₁ to C₄ in the direction of the stream, with the link in question from C₂ to C₃. With
//! λ = |a|/6w, the way the fluid goes along it in a step, a curve of the third degree through them has the mean
//!
//! ```text
//!     C_a = C₂ + ½ (1 − λ) δ₂ − ⅙ (1 − λ²) ½ [(1 + ½λ)(δ₂ − δ₁) + (1 − ½λ)(δ₃ − δ₂)],    δ_i = C_{i+1} − C_i,
//! ```
//!
//! over what goes past the middle of the link in the step. That is held between C₂ and C₃, and no further from C₂ than 2 δ₁, and
//! is C₂ itself where δ₁ and δ₂ have different signs. So no value comes out larger or smaller than those that were there (such
//! limits: Sweby 1984, Leonard 1991).
//!
//! Where the second cell lies at a wall or a mirror there is no first one. A mirror shows the second or one beside it, and behind a
//! wall C goes on in a straight line, δ₁ = δ₂. Neither tells how far the second cell may go, so C_a is held between C₂ and C₃ and no
//! further from C₂ than twice what that is from the least or the most that there is anywhere. With C₂ itself the first cells over
//! the ground lost far too much of what is let out there: an updraught takes from them what they have at their top, not what they
//! have in the middle.
//!
//! The λ makes up for what a step in time leaves out along the stream, which is worth −½ uu:∇∇C (Lax & Wendroff 1960). Over all
//! links it gives ½ uu, but ⅙ u² in every direction with it. To take ¼(u² − λ²) from D on each link leaves ½ uu alone, and that is
//! done as far as D goes.
//!
//! # Eddies
//!
//! ν_t is that of the flow's turbulence model, the mean of the two cells of the link.
//!
//! # Walls
//!
//! Nothing goes through a wall. Beside one that takes the friction of the law of the wall, the fluid that goes through the
//! openings from cell to cell takes along what it carries (wall_law.rs). A wall may be held at a value, and then gives or takes
//!
//! ```text
//!     Σ 6 D w (C_wall − C)/q
//! ```
//!
//! over the links that meet it at the part q of their length. Where the cells are too large to see how that changes across the
//! layer beside the wall, it goes by a law of the wall too, that of Kader (1981), with the friction velocity u_τ and the
//! distance y⁺ that the friction has:
//!
//! ```text
//!     ρ u_τ (C_wall − C)/C⁺(y⁺)   over a unit of the wall,
//! ```
//!
//! with C from where the speed is taken. One goes over into the other as for the friction.
//!
//! # Sources
//!
//! What is let out in some cells, or along a wall, may be fluid that has something else in it than the fluid there: a gas that
//! leaks. Or it comes without any fluid, as heat does. What comes out of the mouths of the walls with a speed of its own
//! (walls.rs) has as much of each thing as is said of it: the smoke of a stack.
//!
//! # What it does to the fluid
//!
//! A gas that is lighter than the fluid, and heat, lift it: it gets the force ρ b at the end of the step, where b is the sum of b (C − C₀)
//! over all that it carries. With that alone it keeps the inertia of the lattice's own fluid (Boussinesq).
//!
//! Something may also take away some of the fluid's density ([`Carried::lighter`]). Where the share 1/r of it is left, the fluid
//! gets
//!
//! ```text
//!     Du/Dt = r (b − ∇p/ρ₀)     and the lattice gives its own fluid     Du/Dt = b − ∇p/ρ₀,
//! ```
//!
//! so the force at the end of the step is
//!
//! ```text
//!     ρ (r (b + s) − (r − 1) ∇p/ρ₀).
//! ```
//!
//! * ∇p is the slope of the pressure that the step has left, by the lattice's own weights and links. In light gas sound goes √r
//!   times as fast, and by the six nearest cells alone, or by the pressure of the step before, it would grow from step to step.
//! * s is for the momentum that the fluid takes along from cell to cell. The lattice lets all of it take along that of fluid of
//!   the density ρ₀, and light gas has less:
//!
//!   ```text
//!       s = Σ ½ (λ J − Λ) (u_n − u)
//!   ```
//!
//!   over the links from the neighbours n, where the cell lacks the share λ = 1 − 1/r of the density after the step, J is the fluid
//!   that comes and Λ how much of that lacks. What spreads along the link, and the friction along it, count too. What a cell gets by
//!   this its neighbour loses, so the momentum of the gas and of the air that mixes with it stays the same. The speeds u are those
//!   after the fluid has gone on: friction by those before the step drives on any sound that turns at each step.
//! * In light gas a step gives so much speed that the flow of momentum u F + F u of the force F counts too. The populations get
//!
//!   ```text
//!       3 w ρ (c·F + 3 (c·u)(c·F) − u·F)
//!   ```
//!
//!   with the speed u half-way through the push, which is what the equilibrium changes by when the fluid gets that much faster
//!   (the exact differences of Kupershtokh, Medvedev & Karpov 2009).
//!
//! * Nothing in the lattice slows a speed along an axis that has the other sign in every next cell along it, and after every step. It
//!   makes no stress, and a wall midway between two cells sends it back as it came. Where light gas streams together, as over a burner,
//!   this shortest of all sounds grows by 2 % in a step, until the speeds of neighbouring cells are several times that of the flames
//!   apart. So the speed u along each axis gets
//!
//!   ```text
//!       −κ (u₋₂ − 4 u₋₁ + 6 u₀ − 4 u₁ + u₂)/16
//!   ```
//!
//!   from its neighbours along the axis: κ = [`SIEVE`] of that sound in a step, and κ (π/m)⁴ of a wave that is m cells long (a
//!   selective filter as that of Ricot, Marié, Sagaut & Bailly 2009).
//!
//! r is no more than 1/[`LIGHTEST`]: with that the light gas is as stable as the lattice's own fluid for both collisions, in streams of
//! up to a fourth of a cell in a step, beside walls and over the edges of finer boxes (`refine/carried.rs`).
//!
//! * B. A. Kader (1981), Temperature and concentration profiles in fully turbulent boundary layers. *Int. J. Heat Mass
//!   Transfer* 24, 1541–1544.
//! * A. L. Kupershtokh, D. A. Medvedev & D. I. Karpov (2009), On equations of state in a lattice Boltzmann method. *Comput. Math.
//!   Appl.* 58, 965–974.
//! * P. D. Lax & B. Wendroff (1960), Systems of conservation laws. *Comm. Pure Appl. Math.* 13, 217–237.
//! * B. P. Leonard (1991), The ULTIMATE conservative difference scheme applied to unsteady one-dimensional advection.
//!   *Comput. Methods Appl. Mech. Engrg.* 88, 17–74.
//! * D. Ricot, S. Marié, P. Sagaut & C. Bailly (2009), Lattice Boltzmann method with selective viscosity filter. *J. Comput. Phys.*
//!   228, 4478–4490.
//! * P. K. Sweby (1984), High resolution schemes using flux limiters for hyperbolic conservation laws. *SIAM J. Numer.
//!   Anal.* 21, 995–1011.

use super::mirrors::Mirrors;
use super::{classify, is_solid, k32, k64, resolve, Face, Pops, Solver, FLUID, NO_OWNER, VEL};
use crate::geometry::{dot, V3};
use crate::lattice::{Lattice, Q19, Q27};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::sync::Arc;

/// The least part of the lattice's density that the fluid may have as far as its inertia goes: at 4 K for each K of the
/// surroundings. By the same push a lighter one would go so much faster that the step in time could not follow it.
pub(crate) const LIGHTEST: f64 = 0.25;

/// How much a step takes of a speed that turns from cell to cell, in fluid that has the inertia of its own density. (Over a burner
/// 0.02 was a little too little.)
pub(crate) const SIEVE: f64 = 0.05;

/// An amount that differs from place to place (m).
pub type Amount = Arc<dyn Fn(V3) -> f64 + Send + Sync>;

/// The same amount everywhere.
pub fn everywhere(value: f64) -> Amount {
    Arc::new(move |_| value)
}

/// Something the fluid carries, in the lattice units of a grid.
#[derive(Clone)]
pub struct Carried {
    /// How fast it spreads in a fluid at rest, cells² a step.
    pub still: f64,
    /// The viscosity of the eddies over how fast they spread it: the turbulent Schmidt number of a gas, or the turbulent
    /// Prandtl number of heat.
    pub schmidt: f64,
    /// How much of it there is at the start.
    pub start: Amount,
    /// How much of it the fluid has that comes in through the sides of the domain.
    pub outside: Amount,
    /// The least and the most of it that there can be anywhere. It holds what goes out of a cell at a wall or a mirror.
    pub range: [f64; 2],
    /// The acceleration it gives the fluid for each unit of it over `level`, cells a step².
    pub lifts: V3,
    pub level: f64,
    /// How much of the fluid's density one of it over `level` takes away: a lighter fluid is easier to push. 0: the fluid keeps the
    /// inertia it has.
    pub lighter: f64,
    /// The walls that it goes through. Of several for a wall the last counts.
    pub walls: Vec<(OfWall, Behind)>,
}

impl Default for Carried {
    fn default() -> Self {
        Carried { still: 0.0, schmidt: 0.7, start: everywhere(0.0), outside: everywhere(0.0), range: [f64::NEG_INFINITY, f64::INFINITY], lifts: [0.0; 3], level: 0.0, lighter: 0.0, walls: vec![] }
    }
}

/// Whose wall it is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OfWall {
    /// Of the obstacle with this number: its named surface with this number ([`Shape::surface_names`]), or all of it.
    ///
    /// [`Shape::surface_names`]: crate::geometry::Shape::surface_names
    Obstacle(usize, Option<u32>),
    /// Of the domain, across an axis: 0 at its least end, 1 at its largest.
    Side(usize, usize),
}

/// What is behind a wall that something goes through.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Behind {
    /// How much there is of it.
    pub value: f64,
    /// How much the wall holds back: the difference over it that lets one of it through a cell's face of the wall in a step.
    /// With 0 the wall itself has `value`.
    pub resists: f64,
}

/// Something that lets out fluid, or gives the fluid that is there more of what it carries: in all where it fills a volume, and
/// from each part of a wall that is as large as the face of a cell.
#[derive(Clone)]
pub struct Source {
    pub at: Place,
    /// The time that it begins and the one that it ends at, steps.
    pub during: [f64; 2],
    /// How strong it is in between: as much of what is said of it, as a mean from one time to another. `None`: all of it.
    pub course: Option<Course>,
    /// How much fluid it lets out in a step, in cells of it, which goes along with the fluid there. Less than nothing: it takes
    /// so much away.
    pub fluid: f64,
    /// What that has of each thing; `None`: as the fluid there.
    pub has: Vec<Option<f64>>,
    /// How much of each thing it gives besides in a step. What raises the fluid of one cell by one is 1.
    pub gives: Vec<f64>,
}

/// How strong a source is from one time to another, steps.
pub type Course = Arc<dyn Fn([f64; 2]) -> f64 + Send + Sync>;

/// Where that is.
#[derive(Clone)]
pub enum Place {
    /// In the fluid of the cells with their middle in here, as much in each.
    Volume(Arc<dyn Fn(V3) -> bool + Send + Sync>),
    /// The same, but what is said of the source is what each cell of the coarsest grid gets, and not what all of them get
    /// together.
    Each(Arc<dyn Fn(V3) -> bool + Send + Sync>),
    /// Beside a wall, as much along every part of it.
    Wall(OfWall),
}

impl Carried {
    /// The same in the lattice units of the grid that is `level` times twice as fine, and has as many times the steps.
    pub(crate) fn finer(&self, level: u32) -> Carried {
        let by = f64::from(1u32 << level);
        Carried { still: self.still * by, lifts: self.lifts.map(|v| v / by), ..self.clone() }
    }
}

impl Source {
    /// The same in the lattice units of the grid that is `level` times twice as fine, and has as many times the steps.
    pub(crate) fn finer(&self, level: u32) -> Source {
        let by = f64::from(1u32 << level);
        let more = match self.at {
            Place::Volume(_) => by * by,
            Place::Each(_) => 1.0 / by,
            // (what goes through a face of a cell in a step is as much of a cell on every grid)
            Place::Wall(_) => 1.0,
        };
        let course = self.course.clone().map(|c| -> Course { Arc::new(move |t| c(t.map(|t| t / by))) });
        Source { during: self.during.map(|t| t * by), course, fluid: self.fluid * more, gives: self.gives.iter().map(|v| v * more).collect(), ..self.clone() }
    }

    /// Whether it shares out what it lets out in a volume.
    pub(crate) fn fills(&self) -> bool {
        matches!(self.at, Place::Volume(_))
    }

    /// How much of what is said of it for a step it does in the step from the time `time` on.
    pub(crate) fn on(&self, time: usize) -> f64 {
        let begins = time as f64;
        let [from, to] = [self.during[0].max(begins), self.during[1].min(begins + 1.0)];
        if to > from { (to - from) * self.course.as_ref().map_or(1.0, |c| c([from, to])) } else { 0.0 }
    }
}

/// What a step needs to know of something that is carried.
#[derive(Clone, Copy, Debug)]
pub(super) struct Rates {
    pub still: f64,
    /// One over [`Carried::schmidt`].
    pub eddies: f64,
    /// [`Carried::range`].
    pub range: [f64; 2],
    /// [`Carried::level`].
    pub level: f64,
    /// [`Carried::lighter`].
    pub lighter: f64,
    /// Less than this of it is none.
    pub trace: f64,
}

/// How much of the range of a thing is a trace of it, and of 1 for a range of more than that.
pub(crate) const TRACE: f64 = 1e-20;

/// A wall beside a cell that something goes through.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Hold {
    pub cell: u32,
    /// Its place among the cells of the law of the wall ([`NONE`]: it is not one of them).
    pub law: u32,
    /// Σ 6w of its links to the wall, and the part of its length at which one link with that weight would meet it: that over
    /// Σ 6w/q.
    pub links: f32,
    pub far: f32,
    /// How much of the wall there is between them, in faces of a cell.
    pub area: f32,
    pub value: f32,
    pub resists: f32,
}

/// [`Hold::law`] of a cell that does not take the friction of the law of the wall.
pub(crate) const NONE: u32 = u32::MAX;

/// What goes along some links of a level in its steps: those over the edge of a box with finer cells (refine/carried.rs). Each
/// counts for a cell of the coarser level beside the box, and those that count for the same one have a place together.
#[derive(Clone, Default)]
pub(crate) struct Toll {
    /// The cell of the coarser level that each place is.
    pub at: Vec<u32>,
    /// The links, those of one place after each other: from `first` of the place to that of the next.
    pub links: Vec<Way>,
    pub first: Vec<u32>,
    /// How much the cell of the coarser level had of each thing before its step, and how much more than that has come along the
    /// links of the place since.
    pub than: Vec<f64>,
    pub came: Vec<f64>,
    /// How much the cell of the coarser level is still to have of each thing.
    pub owed: Vec<f64>,
}

/// A link of a level: the cell it ends in, the direction of what comes along it, and how much of that counts.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Way {
    pub cell: u32,
    pub dir: u8,
    pub part: f32,
}

impl Toll {
    /// Of `n` things for the cells `at`, along `links` that each have a place among those first.
    pub fn new(at: &[u32], mut links: Vec<(u32, Way)>, n: usize) -> Toll {
        links.par_sort_unstable_by_key(|(k, way)| (*k, way.cell, way.dir));
        let first = (0..=at.len()).map(|k| links.partition_point(|l| (l.0 as usize) < k) as u32).collect();
        let none = || vec![0.0; at.len() * n];
        Toll { at: at.to_vec(), links: links.iter().map(|l| l.1).collect(), first, than: none(), came: none(), owed: none() }
    }

    /// Begin again, with what the cells of the places have in `now`.
    fn begin(&mut self, now: &Pops, n: usize) {
        self.came.fill(0.0);
        self.than.par_chunks_mut(n.max(1)).zip(&self.at).with_min_len(256).for_each(|(than, at)| now.cell(*at as usize, n, than));
    }
}

/// What the fluid of a grid carries.
#[derive(Clone, Default)]
pub(crate) struct Cargo {
    pub what: Vec<Carried>,
    pub sources: Vec<Source>,
    /// The values in the cells, those of one cell after each other, and room for those after the step. The cells of a velocity
    /// side have what comes in there.
    pub now: Option<Pops>,
    pub next: Option<Pops>,
    /// The viscosity of the eddies in each cell, and the square of the speed there.
    stirs: Option<Pops>,
    /// Where what the fluid carries makes it lighter, the speed of each cell after the step and how much more fluid than at rest it has,
    /// and what its neighbours' weight does to that speed. Both are empty where nothing does.
    states: Option<Pops>,
    swung: Option<Pops>,
    /// The walls that each of `what` goes through.
    pub holds: Vec<Vec<Hold>>,
    /// Where each of `sources` lets out what it does.
    pub outlets: Vec<Outlet>,
    /// What the fluid has of each thing that comes out of each of the walls' mouths.
    pub mouths: Vec<Vec<f64>>,
    /// What the fluid has of each thing that comes in through the pressure sides, for each of [`Solver::bcs`].
    pub open: Vec<f64>,
    /// What goes over the edge of the box that this level fills in its parent, and over that of the box in it.
    pub tolls: [Toll; 2],
    /// Take each cell by itself instead of those of a row side by side, which is slower and gives the same (for a test).
    pub one_by_one: bool,
}

impl Cargo {
    /// Whether anything of it makes the fluid lighter or heavier, which then has an inertia of its own.
    pub(crate) fn weighs(&self) -> bool {
        self.what.iter().any(|w| w.lighter != 0.0)
    }
}

/// The cells that get something of a source.
#[derive(Clone, Default)]
pub(crate) struct Outlet {
    /// Each with how much there is of the source in it: 1 where it fills a volume, and along a wall the faces of a cell that the
    /// wall has there.
    pub cells: Vec<(u32, f64)>,
    /// How much of a volume that is in all, with what other levels have of it. 1 where each cell gets as much as is said.
    pub whole: f64,
}

/// The least part of a link's length that a wall counts as being along it.
const NEAREST: f64 = 1e-3;

/// Of the change `on` of a value from one cell to the next, and the change `before` to the one from the one before it, what a
/// straight line through the one may have without going past either ("monotonized central": van Leer 1977).
pub(crate) fn limited(before: f64, on: f64) -> f64 {
    if before * on <= 0.0 {
        return 0.0;
    }
    let most = 2.0 * before.abs().min(on.abs());
    (0.5 * (before + on)).clamp(-most, most)
}

/// C⁺ at the distance y⁺ from a wall, for a fluid with the Prandtl or Schmidt number `pr` (Kader 1981): Pr y⁺ beside the wall
/// and 2.12 ln y⁺ + β further out.
pub(crate) fn across_the_layer(yp: f64, pr: f64) -> f64 {
    if yp <= 0.0 {
        return 0.0;
    }
    let beta = (3.85 * pr.cbrt() - 1.3).powi(2) + 2.12 * pr.ln();
    let gamma = 0.01 * (pr * yp).powi(4) / (1.0 + 5.0 * pr.powi(3) * yp);
    pr * yp * (-gamma).exp() + (2.12 * (1.0 + yp).ln() + beta) * (-1.0 / gamma.max(1e-300)).exp()
}

impl Solver {
    /// Let the fluid carry `what` from now on, as it is at the start, and let `sources` let out more. `mouths` is what the fluid
    /// has of each thing that comes out of each of the walls' mouths ([`MovingWalls::mouths`]).
    ///
    /// [`MovingWalls::mouths`]: super::MovingWalls::mouths
    pub fn set_carried(&mut self, what: Vec<Carried>, sources: Vec<Source>, mouths: Vec<Vec<f64>>) {
        self.take_on(what, sources, mouths);
        let volumes = self.cargo.outlets.iter_mut().zip(&self.cargo.sources).filter(|(_, s)| s.fills());
        volumes.for_each(|(o, _)| o.whole = o.cells.len() as f64);
    }

    /// [`Solver::set_carried`] on one of several levels, which are yet to say how much all of them have of each source.
    pub(crate) fn take_on(&mut self, what: Vec<Carried>, sources: Vec<Source>, mouths: Vec<Vec<f64>>) {
        self.cargo = Cargo::default();
        let n = what.len();
        if n == 0 && sources.is_empty() {
            return;
        }
        let g = self.grid;
        let middle = |i: usize| {
            let p = g.coords3(i);
            g.center(p[0], p[1], p[2])
        };
        let mut now = Pops::zeros(self.precision(), g.n() * n);
        now.fill_cells(n.max(1), |i, cell| {
            let x = middle(i);
            for (v, w) in cell.iter_mut().zip(&what) {
                *v = match self.flags[i] {
                    VEL => (w.outside)(x),
                    f if is_solid(f) => 0.0,
                    _ => (w.start)(x),
                };
            }
        });
        // (each wall once, however many things go through it: a source on it takes its area from the links)
        let mut walls: Vec<OfWall> = vec![];
        let of_sources = sources.iter().filter_map(|s| if let Place::Wall(of) = &s.at { Some(*of) } else { None });
        for of in what.iter().flat_map(|w| w.walls.iter().map(|h| h.0)).chain(of_sources) {
            if !walls.contains(&of) {
                walls.push(of);
            }
        }
        let links = if walls.is_empty() { vec![] } else { self.links_to(&walls) };
        let weighed = if what.iter().any(|w| w.lighter != 0.0) { g.n() } else { 0 };
        self.cargo = Cargo {
            holds: what.iter().map(|w| self.holds(&w.walls, &links)).collect(),
            outlets: sources.iter().map(|s| self.outlet(&s.at, &links)).collect(),
            mouths,
            open: self.bcs.iter().flat_map(|bc| what.iter().map(|w| (w.outside)(middle(bc.idx)))).collect(),
            stirs: Some(Pops::zeros(self.precision(), 2 * g.n())),
            states: Some(Pops::zeros(self.precision(), 4 * weighed)),
            swung: Some(Pops::zeros(self.precision(), 3 * weighed)),
            next: Some(now.clone()),
            now: Some(now),
            what,
            sources,
            tolls: Default::default(),
            one_by_one: false,
        };
    }

    /// The links to `walls`, once for each of them that a link meets.
    fn links_to(&self, walls: &[OfWall]) -> Vec<Met> {
        let g = &self.grid;
        let dims = g.dims();
        let (_, owner) = classify(g, &self.faces, &self.obstacles);
        let mirrors = Mirrors::of(g, &self.faces);
        (0..g.n())
            .into_par_iter()
            .filter(|&i| self.bnd[i] != u32::MAX && self.flags[i] == FLUID)
            .flat_map_iter(|cell| {
                let p = g.coords3(cell);
                let a = g.center(p[0], p[1], p[2]);
                let mut met = vec![];
                for d in 1..self.lat.q {
                    let (nb, _) = resolve(dims, &self.faces, p, self.lat.c[d], 1);
                    if !is_solid(self.flags[nb]) {
                        continue;
                    }
                    let c = self.lat.c[d].map(f64::from);
                    let b = std::array::from_fn(|k| a[k] + c[k] * g.dx);
                    let at = g.coords3(nb);
                    for of in walls {
                        // how much of a wall the link has, by how steeply it meets it
                        let steep = match *of {
                            OfWall::Obstacle(k, surface) => {
                                // (only the finest level has the obstacles)
                                let shape = (owner[nb] != NO_OWNER && usize::from(owner[nb]) == k).then(|| &self.obstacles[k].shape);
                                let on = shape.filter(|s| surface.is_none() || mirrors.hit_surface(&***s, a, b) == surface);
                                on.map(|s| mirrors.hit_normal(&**s, a, b).map_or(1.0, |n| dot(n, c).abs()))
                            }
                            OfWall::Side(axis, side) => {
                                let on = owner[nb] == NO_OWNER && self.faces[axis][side] == Face::Wall && at[axis] == if side == 0 { 0 } else { dims[axis] - 1 };
                                on.then(|| c[axis].abs())
                            }
                        };
                        if let Some(steep) = steep {
                            let (w, q) = (6.0 * self.lat.w64[d], f64::from(self.qs[self.bnd[cell] as usize][d]));
                            met.push(Met { cell: cell as u32, d, w, q: q.max(NEAREST), area: w * steep, of: *of });
                        }
                    }
                }
                met
            })
            .collect()
    }

    /// The walls beside each cell that something goes through that goes through `walls`.
    fn holds(&self, walls: &[(OfWall, Behind)], links: &[Met]) -> Vec<Hold> {
        // (w, w/q and the area of the links of each cell to each of the walls)
        let mut all: BTreeMap<(u32, usize), [f64; 3]> = BTreeMap::new();
        for link in links.chunk_by(|a, b| (a.cell, a.d) == (b.cell, b.d)) {
            let last = walls.iter().enumerate().rev().find_map(|(k, (of, _))| link.iter().find(|l| l.of == *of).map(|l| (k, l)));
            if let Some((k, l)) = last {
                let sum = all.entry((l.cell, k)).or_default();
                *sum = [sum[0] + l.w, sum[1] + l.w / l.q, sum[2] + l.area];
            }
        }
        let hold = |((cell, k), [w, near, area]): ((u32, usize), [f64; 3])| {
            let law = self.law.cells.binary_search_by_key(&cell, |c| c.cell).map_or(NONE, |k| k as u32);
            let Behind { value, resists } = walls[k].1;
            Hold { cell, law, links: w as f32, far: (w / near) as f32, area: area as f32, value: value as f32, resists: resists as f32 }
        };
        all.into_iter().map(hold).collect()
    }

    /// The cells of this grid at `at`.
    fn outlet(&self, at: &Place, links: &[Met]) -> Outlet {
        let g = &self.grid;
        let cells = match at {
            Place::Volume(inside) | Place::Each(inside) => (0..g.n() as u32)
                .into_par_iter()
                .filter(|&i| {
                    let p = g.coords3(i as usize);
                    self.flags[i as usize] == FLUID && inside(g.center(p[0], p[1], p[2]))
                })
                .map(|i| (i, 1.0))
                .collect(),
            Place::Wall(of) => {
                let mut cells: BTreeMap<u32, f64> = BTreeMap::new();
                links.iter().filter(|l| l.of == *of).for_each(|l| *cells.entry(l.cell).or_default() += l.area);
                cells.into_iter().collect()
            }
        };
        Outlet { cells, whole: 1.0 }
    }

    /// Whether the fluid carries anything.
    pub fn carries(&self) -> bool {
        !self.cargo.what.is_empty()
    }

    /// How much there is of the thing with the number `k` in each cell.
    pub fn amounts(&self, k: usize) -> Vec<f32> {
        (0..self.grid.n()).into_par_iter().map(|i| self.amount(k, i) as f32).collect()
    }

    /// How much there is of it in one cell.
    pub fn amount(&self, k: usize, cell: usize) -> f64 {
        self.cargo.now.as_ref().map_or(0.0, |v| v.at(cell * self.cargo.what.len() + k))
    }

    /// How much there is of each thing in each cell, those of one cell after each other: what a run goes on from.
    pub fn all_amounts(&self) -> Vec<f64> {
        let n = self.grid.n() * self.cargo.what.len();
        self.cargo.now.as_ref().map_or(vec![], |v| (0..n).into_par_iter().map(|i| v.at(i)).collect())
    }

    /// Go on from what [`Solver::all_amounts`] gave.
    pub fn set_amounts(&mut self, all: &[f64]) -> Result<(), String> {
        let n = self.cargo.what.len();
        if all.len() != self.grid.n() * n {
            return Err(format!("the saved state has {} amounts of what the fluid carries, and this lattice {}", all.len(), self.grid.n() * n));
        }
        if let Some(now) = &mut self.cargo.now {
            all.chunks(n.max(1)).enumerate().for_each(|(cell, v)| now.set_cell(cell, n, v));
        }
        Ok(())
    }

    /// How much there is of it at the point `p`: between the middles of the cells of the fluid round it.
    pub fn sample_amount(&self, k: usize, p: V3) -> f64 {
        self.sample(p, |cell| (!is_solid(self.flags[cell])).then(|| [self.amount(k, cell)])).map_or(0.0, |v| v[0])
    }

    /// The `value` of the cells at the point `p`: between the middles of those round it that have one. None where none of them has.
    pub(crate) fn sample<const N: usize>(&self, p: V3, value: impl Fn(usize) -> Option<[f64; N]>) -> Option<[f64; N]> {
        let (g, dims) = (&self.grid, self.grid.dims());
        let at: V3 = std::array::from_fn(|a| ((p[a] - g.origin[a]) / g.dx).clamp(0.0, (dims[a] - 1) as f64));
        let first = at.map(|v| v.floor());
        let (mut sum, mut all) = ([0.0; N], 0.0);
        for corner in 0..8usize {
            let on: [usize; 3] = std::array::from_fn(|a| (corner >> a) & 1);
            let part: f64 = (0..3).map(|a| if on[a] == 1 { at[a] - first[a] } else { 1.0 - at[a] + first[a] }).product();
            let c: [usize; 3] = std::array::from_fn(|a| (first[a] as usize + on[a]).min(dims[a] - 1));
            if let Some(v) = Some(g.idx(c[0], c[1], c[2])).filter(|_| part > 0.0).and_then(&value) {
                sum.iter_mut().zip(v).for_each(|(s, v)| *s += part * v);
                all += part;
            }
        }
        (all > 0.0).then(|| sum.map(|s| s / all))
    }

    /// All there is of it in the fluid: Σ ρC.
    pub fn whole_amount(&self, k: usize) -> f64 {
        (0..self.grid.n()).filter(|&i| self.flags[i] == FLUID).map(|i| self.moments64(i).0 * self.amount(k, i)).sum()
    }

    /// Let the sources let out their fluid in the step that has been worked out from `src` to `dst` and not been taken yet, and
    /// take along in it what the fluid carries.
    pub(super) fn carry<L: Lattice>(&mut self, ramp: f64) {
        let mut cargo = std::mem::take(&mut self.cargo);
        let on: Vec<f64> = cargo.sources.iter().map(|s| s.on(self.time)).collect();
        for ((source, out), on) in cargo.sources.iter().zip(&cargo.outlets).zip(&on).filter(|((s, _), on)| s.fluid * **on != 0.0) {
            for &(cell, part) in &out.cells {
                let (much, u) = (on * source.fluid * part / out.whole, self.moments_held(&self.dst, cell as usize).1);
                for d in 0..L::Q {
                    self.dst.add(cell as usize * L::Q + d, much * self.lat.w64[d] * (1.0 + 3.0 * dot(self.lat.c[d].map(f64::from), u)));
                }
            }
        }
        let (Some(now), Some(next), Some(stirs), n @ 1..) = (cargo.now.as_ref(), cargo.next.as_mut(), cargo.stirs.as_mut(), cargo.what.len()) else {
            self.cargo = cargo;
            return;
        };
        let (Some(states), Some(swung)) = (cargo.states.as_mut(), cargo.swung.as_mut()) else { unreachable!("made with the rest") };
        let rates = cargo.what.iter().map(|w| Rates {
            still: w.still,
            eddies: 1.0 / w.schmidt,
            range: w.range,
            level: w.level,
            lighter: w.lighter,
            trace: TRACE * (w.range[1] - w.range[0]).min(1.0),
        });
        let rates: Vec<Rates> = rates.collect();
        cargo.tolls[1].begin(now, n);
        macro_rules! run {
            ($k:ident, $src:expr, $dst:expr, $now:expr, $next:expr, $stirs:expr, $states:expr, $swung:expr) => {{
                let c = $k::Ctx {
                    grid: self.grid,
                    faces: self.faces,
                    flags: &self.flags,
                    bnd: &self.bnd,
                    qs: &self.qs,
                    mirror: &self.mirror,
                    relax: self.relax,
                    uv: &self.uv,
                    moving: self.moving,
                    tight: true,
                    nu_extra: &self.nu_extra,
                    ramp,
                    bcs: &self.bcs,
                    moment_ref: [0.0; 3],
                    zones: &self.zones,
                    follows: 0.0,
                };
                $k::stirred::<L>(&c, &self.steady, $src, $dst, $stirs, $states);
                let x = $k::Carry { what: &rates, stirs: $stirs, states: $states, nu: self.nu, side_by_side: !cargo.one_by_one };
                $k::carry::<L>(&c, &x, $src, $dst, $now, $next, $swung);
                cargo.tolls.iter_mut().filter(|t| !t.links.is_empty()).for_each(|t| $k::collect::<L>(&c, &x, $src, $now, t));
            }};
        }
        match (&self.src, &self.dst, now, &mut *next, &mut *stirs, &mut *states, &mut *swung) {
            (Pops::Single(s), Pops::Single(d), Pops::Single(a), Pops::Single(b), Pops::Single(e), Pops::Single(u), Pops::Single(v)) => run!(k32, s, d, a, b, e, u, v),
            (Pops::Double(s), Pops::Double(d), Pops::Double(a), Pops::Double(b), Pops::Double(e), Pops::Double(u), Pops::Double(v)) => run!(k64, s, d, a, b, e, u, v),
            _ => unreachable!("the populations and what the fluid carries share one precision"),
        }
        for ((source, out), on) in cargo.sources.iter().zip(&cargo.outlets).zip(&on).filter(|(_, on)| **on > 0.0) {
            for s in 0..n {
                let gives = source.gives.get(s).copied().unwrap_or(0.0);
                let has = source.has.get(s).copied().flatten().filter(|_| source.fluid > 0.0);
                if gives == 0.0 && has.is_none() {
                    continue;
                }
                for &(cell, part) in &out.cells {
                    let cell = cell as usize;
                    let more = has.map_or(0.0, |v| source.fluid * (v - now.at(cell * n + s)));
                    next.add(cell * n + s, on * part / out.whole * (more + gives) / self.after(cell));
                }
            }
        }
        // out of the walls' mouths
        for (mouth, has) in self.mouths.iter().zip(&cargo.mouths) {
            for &(cell, comes) in mouth.cells.iter().filter(|c| c.1 > 0.0) {
                let cell = cell as usize;
                for (s, has) in has.iter().enumerate() {
                    next.add(cell * n + s, ramp * comes * (has - now.at(cell * n + s)) / self.after(cell));
                }
            }
        }
        // through the openings of the walls that take the friction of the law, from cell to cell
        for (cell, from, comes) in self.law.brought() {
            for s in 0..n {
                next.add(cell * n + s, comes * (now.at(from * n + s) - now.at(cell * n + s)) / self.after(cell));
            }
        }
        // what goes through the walls goes by what the cell has after the step, which it then cannot go past
        for (s, (what, holds)) in cargo.what.iter().zip(&cargo.holds).enumerate() {
            for walls in holds.chunk_by(|a, b| a.cell == b.cell) {
                let cell = walls[0].cell as usize;
                let rho = self.after(cell);
                let spreads = what.still + stirs.at(2 * cell) / what.schmidt;
                let (mut all, mut gives) = (1.0, next.at(cell * n + s));
                for h in walls {
                    let (by, more) = self.through(h, spreads, what.still, |i| now.at(i * n + s));
                    all += by / rho;
                    gives += (by * f64::from(h.value) + more) / rho;
                }
                next.set_cell(cell * n + s, 1, &[gives / all]);
            }
        }
        // and it lifts the fluid
        let lifts: Vec<(V3, f64, f64)> = cargo.what.iter().map(|w| (w.lifts, w.level, w.lighter)).collect();
        if lifts.iter().any(|l| l.0 != [0.0; 3] || l.2 != 0.0) {
            let (grid, faces, flags, calm) = (self.grid, &self.faces, &self.flags[..], self.calm);
            match (&mut self.dst, &*next, &*states, &*swung) {
                (Pops::Single(d), Pops::Single(c), Pops::Single(s), Pops::Single(u)) => k32::lift::<L>(&k32::Round { grid, faces, flags, calm }, &lifts, c, d, s, u),
                (Pops::Double(d), Pops::Double(c), Pops::Double(s), Pops::Double(u)) => k64::lift::<L>(&k64::Round { grid, faces, flags, calm }, &lifts, c, d, s, u),
                _ => unreachable!("the populations and what the fluid carries share one precision"),
            }
            self.still_sides::<L>();
        }
        // what goes out through a pressure side is as it is inside, and what comes in there as it is outside
        for (bc, open) in self.bcs.iter().zip(cargo.open.chunks_exact(n)) {
            let (inner, at) = (self.grid.coords3(bc.inner), self.grid.coords3(bc.idx));
            let (_, u) = self.moments_in(&self.dst, if self.calm { bc.idx } else { bc.inner });
            let out: f64 = (0..3).map(|a| (at[a] as f64 - inner[a] as f64) * u[a]).sum();
            for (s, open) in open.iter().enumerate() {
                let v = if out > 0.0 { next.at(bc.inner * n + s) } else { *open };
                next.set_cell(bc.idx * n + s, 1, &[v]);
            }
        }
        std::mem::swap(&mut cargo.now, &mut cargo.next);
        self.cargo = cargo;
    }

    /// A box with finer cells in this grid has done its steps, and the cells under it have what their children say: give the light fluid
    /// of the cells beside it the push for how much more or less that is than what this grid's own step gave them.
    ///
    /// The next step goes by what the cells have now. The push of light fluid's own inertia at the end of a step stands for a part of that
    /// step, and by another pressure than that the shortest sound, which turns at every step, would grow at the edge of the box.
    pub(crate) fn push_beside_box(&mut self) {
        let Cargo { what, now: Some(now), states: Some(states), tolls, .. } = &self.cargo else { return };
        let quick = |cell: usize| {
            let thin: f64 = what.iter().enumerate().map(|(s, w)| w.lighter * (now.at(cell * what.len() + s) - w.level)).sum();
            1.0 / (1.0 - thin).max(LIGHTEST)
        };
        let beside: Vec<(u32, f64)> = tolls[1].at.iter().map(|&cell| (cell, quick(cell as usize))).collect();
        let (grid, faces, flags, calm) = (self.grid, &self.faces, &self.flags[..], self.calm);
        match (&mut self.src, states, self.lat.q) {
            (Pops::Single(f), Pops::Single(s), Q19::Q) => k32::push_again::<Q19>(&k32::Round { grid, faces, flags, calm }, &beside, f, s),
            (Pops::Double(f), Pops::Double(s), Q19::Q) => k64::push_again::<Q19>(&k64::Round { grid, faces, flags, calm }, &beside, f, s),
            (Pops::Single(f), Pops::Single(s), _) => k32::push_again::<Q27>(&k32::Round { grid, faces, flags, calm }, &beside, f, s),
            (Pops::Double(f), Pops::Double(s), _) => k64::push_again::<Q27>(&k64::Round { grid, faces, flags, calm }, &beside, f, s),
            _ => unreachable!("the populations and what the fluid carries share one precision"),
        }
    }

    /// What comes into a cell in a step through the wall `h` of something that spreads with `still` in a fluid at rest and with
    /// `spreads` in the cell, and of which there is `now` in each: how much for one of it more behind the wall than in the cell, and
    /// what comes besides, by the law of the wall.
    fn through(&self, h: &Hold, spreads: f64, still: f64, now: impl Fn(usize) -> f64) -> (f64, f64) {
        let resists = f64::from(h.resists);
        let by = if spreads > 0.0 { f64::from(h.links) / (f64::from(h.far) / spreads + resists) } else { 0.0 };
        match self.law.felt(h.law) {
            Some((from, y, friction, share)) if share > 0.0 && still > 0.0 => {
                let layer = across_the_layer(y * friction / self.nu, self.nu / still) / friction;
                ((1.0 - share) * by, share * f64::from(h.area) / (layer + resists) * (f64::from(h.value) - now(from)))
            }
            _ => (by, 0.0),
        }
    }

    /// The density of a cell after the step that has not been taken yet.
    fn after(&self, cell: usize) -> f64 {
        self.moments_held(&self.dst, cell).0
    }
}

/// A link from a cell to a wall that something goes through or comes from.
struct Met {
    cell: u32,
    /// Its direction, 6w of it, how far along it the wall is, and how much of the wall it has.
    d: usize,
    w: f64,
    q: f64,
    area: f64,
    of: OfWall,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::Precision;
    use crate::geometry::Sphere;
    use crate::solver::{Collision, Grid, Obstacle, Setup};

    /// The cells of a row that are worked out side by side get what each gets by itself, to the last bit: in rows that hold a whole
    /// number of lanes and in ones that do not, past a ball, and with one thing and three.
    #[test]
    fn cells_side_by_side_get_what_each_gets_by_itself() {
        use {Collision::*, Precision::*};
        for (collision, precision, nx, n) in [(Trt, Single, 36, 1), (Trt, Double, 45, 3), (Cumulant, Single, 45, 3), (Cumulant, Double, 21, 1)] {
            let run = |one_by_one: bool| {
                let mut s = Solver::new(Setup {
                    grid: Grid::new([nx, 12, 13], [0.5; 3], 1.0),
                    collision,
                    faces: [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Symmetry; 2]],
                    nu: 1e-4,
                    smagorinsky: Some(0.14),
                    obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [9.3, 6.1, 6.4], r: 2.6 }), measure: false }],
                    velocity: Box::new(|_| [0.05, 0.0, 0.0]),
                    ramp_steps: 0,
                    incompressible: false,
                    sponge: None,
                    precision,
                });
                let wave = |k: f64| -> Amount { std::sync::Arc::new(move |p: V3| (0.7 * p[0] + (1.0 + k) * p[1] - 0.4 * k * p[2]).sin()) };
                // (one of three makes the fluid lighter, so that it has its own inertia)
                let lighter = |k: usize| if k == 1 { 0.2 } else { 0.0 };
                let what = |k: usize| Carried { still: 1e-3 * k as f64, start: wave(k as f64), outside: everywhere(1.0), lifts: [0.0, 0.0, 1e-5], lighter: lighter(k), ..Default::default() };
                s.set_carried((0..n).map(what).collect(), vec![], vec![]);
                s.cargo.one_by_one = one_by_one;
                (0..40).for_each(|_| s.step());
                s.all_amounts()
            };
            let (lanes, each) = (run(false), run(true));
            assert!(lanes == each && each.iter().all(|v| v.is_finite()), "{collision:?} in {precision:?} precision, {nx} cells, {n} things");
        }
    }

    /// Clean fluid round a cloud is left as it is, and comes out as it does cell by cell, to the last bit: also where the cloud goes out at one end
    /// of the rows and in at the other, and with a last stretch of a single cell.
    #[test]
    fn clean_fluid_round_a_cloud_is_as_it_is_cell_by_cell() {
        use {Collision::*, Precision::*};
        let ends = [Face::Velocity, Face::Pressure];
        for (collision, precision, nx, ends, off) in [(Trt, Single, 81, [Face::Periodic; 2], 78.0), (Cumulant, Double, 70, ends, 45.0), (Cumulant, Single, 65, [Face::Periodic; 2], 40.0)] {
            let run = |one_by_one: bool| {
                let mut s = Solver::new(Setup {
                    grid: Grid::new([nx, 20, 19], [0.5; 3], 1.0),
                    collision,
                    faces: [ends, [Face::Periodic; 2], [Face::Wall, Face::Symmetry]],
                    nu: 1e-3,
                    smagorinsky: Some(0.14),
                    obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [off - 6.0, 6.0, 6.0], r: 2.6 }), measure: false }],
                    velocity: Box::new(|_| [0.1, 0.02, 0.0]),
                    ramp_steps: 0,
                    incompressible: false,
                    sponge: None,
                    precision,
                });
                let ball = move |p: V3| if (p[0] - off).powi(2) + (p[1] - 8.0).powi(2) + (p[2] - 7.0).powi(2) < 6.0 { 1.0 } else { 0.2 };
                let what = |lifts: f64| Carried { still: 1e-3, start: std::sync::Arc::new(ball), outside: everywhere(0.2), range: [0.2, 1.0], lifts: [0.0, 0.0, lifts], level: 0.2, ..Default::default() };
                s.set_carried(vec![what(1e-5), what(0.0)], vec![], vec![]);
                s.cargo.one_by_one = one_by_one;
                (0..40).for_each(|_| s.step());
                (s.all_amounts(), (0..s.grid.n()).map(|i| s.moments64(i)).collect::<Vec<_>>())
            };
            let (quick, each) = (run(false), run(true));
            let clean = each.0.iter().filter(|v| (**v - 0.2).abs() < 1e-7).count() as f64 / each.0.len() as f64;
            assert!(quick == each && each.0.iter().all(|v| v.is_finite()), "{collision:?} in {precision:?} precision, {nx} cells");
            assert!((0.3..0.95).contains(&clean), "{clean} of the fluid is clean");
        }
    }
}
