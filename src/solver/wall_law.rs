// SPDX-License-Identifier: AGPL-3.0-or-later
//! The law of the wall, for walls whose own layer of slow fluid is thinner than a cell.
//!
//! Beside a wall the speed of a turbulent flow goes from nothing to half of the stream's and more over a way of some
//! hundred times ν/u_τ, which on a car or a building is less than a millimetre. Cells that see that are far too many. On
//! larger ones a wall that holds the fluid takes the wrong friction from it: near twice as much where a cell is a thousand
//! times ν/u_τ. But what goes on in that layer is the same beside every wall, and it has been measured: the *law of the
//! wall* gives the friction for the speed the fluid has at some height over it. Here a wall takes that friction, and no
//! more.
//!
//! # A wall that takes a given friction
//!
//! What goes out of a cell to its walls has three parts: a pressure, which is alike on all the links; momentum along the
//! wall; and the rest. With what goes out along the link c in o(c), the weights w of the links and their mean b along the
//! wall, those are
//!
//! ```text
//!     P = Σ o / 3A,    X = Σ d o,    r = o − w (3 P + 6 d·M⁻¹X),        A = Σ w,    d = c − b,    M = Σ 6w d dᵀ,
//! ```
//!
//! and along each link there comes back
//!
//! ```text
//!     o(−c) = o(c) − 6 w (d·s + g) − 2 r.
//! ```
//!
//! The rest is turned round, as by a wall that holds the fluid, so that a stream which changes along the wall comes back as
//! it should. The pressure and the momentum come back as they went, but for the speed s with which the wall slides along
//! itself. Of that momentum the links together take Σ d (o(c) + o(−c)) = 2 X − M s, and before each step s is made what
//! leaves nothing of it. (To choose the speed of a wall by the momentum it shall take is the *inverse momentum exchange* of
//! Asmuth et al. 2021.) The friction of the law is tiny against what the links exchange, and the fluid of the cell gets it
//! by itself, as a force at the end of the step.
//!
//! (g is for the steps below. Of the even part of what goes out, the stream along the wall presses w ρ (4.5 (c·v)² − 1.5 v²)
//! on a link. That goes with the stream and is not in o, nor is what a wall that moves towards the fluid pushes on it.)
//!
//! # Walls that do not lie along the cells
//!
//! Of a wall that is curved or at a slant the cells make steps, and b shows where they are. The wall itself has none:
//! between it and the steps there is fluid that is in no cell, and that goes along with the stream. What a stream along the
//! wall takes into the steps of one cell comes out of those of others. It goes there through *openings* a between the cells
//! near each other, with the speed s along the wall that the two have between them:
//!
//! ```text
//!     6 A g = Σ' a·s,
//! ```
//!
//! and as much as leaves the one comes to the other. The openings are found once, before the first step: together those of
//! a cell shall take in what its links do of a stream that is the same everywhere, of one that changes evenly along the
//! wall, and of one that changes evenly away from it (by least squares, since there are fewer openings than that asks for
//! in some places and more in most).
//!
//! What pushes harder into the wall's side beside one cell than beside another drives the fluid there from the one to the
//! other, as in a pipe. With the push q = P − g of each,
//!
//! ```text
//!     2 X − M s + 6 Gᵀ A q = 0,    g = G s.
//! ```
//!
//! The one G is the other turned round, so what the pressure does to the fluid beside the wall it gets back, and no more:
//! beside a wall without friction Σ o²/w does not grow, and a stream along a wall at any slant goes on as if the cells made
//! no steps.
//!
//! What goes through an opening takes its momentum along: ρ (a·v) v, with the speed v along the wall that the fluid of the
//! two cells has between them. Where a stream changes along the wall, that is what slows it down or speeds it up, so all of
//! it has to come along: with less, the fluid beside the wall gives way to a pressure too easily and leaves a round body too
//! soon. Of an even stream the links of a cell take something else than what goes through its openings, by what the stream
//! presses on them,
//!
//! ```text
//!     ρ H v v = ρ (K v v − ½ v² Σ' a − (Σ' a·v) v),    K = 9 Σ w e e e,    e: c along the wall,
//! ```
//!
//! but over a stretch of the wall that comes to nothing. So it goes from cell to cell too, as what leaks from where there is
//! too much of it to where there is too little. All of this goes straight from the fluid of the one cell to that of the other,
//! at the end of the step and with the friction. An even stream goes on as it is, and of any other no momentum is lost.
//!
//! # In steps
//!
//! That s is what a set of equations for all the cells beside the walls at once gives. It is not solved: s follows it,
//!
//! ```text
//!     q  = P − G s,    q̃ = q − σ L q,
//!     s' = s + N⁻¹ (2 X − M s + 6 Gᵀ A q̃),    g = G s' + σ L q,
//! ```
//!
//! where L levels out what differs in q from cell to cell. With N ≥ M + (1 + σ/2(1 − σ)) 6 GᵀAG what the fluid beside the
//! walls and the speeds along them have between them, Σ o²/w + 3 sᵀ(N − M − 6 GᵀAG) s, does not grow without friction, so
//! no eddy can grow there. N − M is as the mass of the fluid between the wall and the steps.
//!
//! # The law
//!
//! Reichardt's (1951), which holds from the wall itself up through the layers where the logarithm does:
//!
//! ```text
//!     U/u_τ = ln(1 + κy⁺)/κ + 7.8 [1 − exp(−y⁺/11) − (y⁺/11) exp(−0.33y⁺)],    y⁺ = y u_τ/ν
//! ```
//!
//! The speed U is that of a cell two cells further from the wall: the first ones see too few eddies to have the right speed
//! themselves (Kawai & Larsson 2012). Where the cells are small enough to see the layer beside the wall, below some ten
//! times ν/u_τ, the wall holds the fluid as before.
//!
//! Beside a rough wall the speed is lower by ΔB u_τ, and ΔB is what has been measured for the height of its roughness over
//! ν/u_τ (`fluidcraft_case::roughness`). It is as if a smooth wall lay further in, by the y₀ at which the speed beside that
//! one is ΔB u_τ (Cebeci & Chang 1978); the walls of the finite volumes have the same law:
//!
//! ```text
//!     U/u_τ = U⁺(y⁺ + y₀⁺) − U⁺(y₀⁺),    U⁺(y₀⁺) = ΔB
//! ```
//!
//! # Edges
//!
//! A stream does not turn round a sharp edge. It leaves the body along the face that it came by, and the next one begins
//! behind it. So beside an edge, where a cell is over none of the faces, its wall lies as the one of them that meets the stream
//! the most; the flow at the start tells which way that goes. Where the edge lies along the stream it is the mean of them. A mean
//! at every edge would be a chamfer, which the stream slides round.
//!
//! * H. Reichardt (1951), Vollständige Darstellung der turbulenten Geschwindigkeitsverteilung in glatten Leitungen.
//!   *Z. angew. Math. Mech.* 31, 208–219.
//! * S. Kawai & J. Larsson (2012), Wall-modeling in large eddy simulation: length scales, grid resolution, and accuracy.
//!   *Phys. Fluids* 24, 015105.
//! * H. Asmuth, C. F. Janßen, H. Olivares-Espinosa & S. Ivanell (2021), Wall-modeled lattice Boltzmann large-eddy
//!   simulation of neutral atmospheric boundary layers. *Phys. Fluids* 33, 105111.
//! * T. Cebeci & K. C. Chang (1978), Calculation of incompressible rough-wall boundary-layer flows. *AIAA J.* 16(7),
//!   730–735.

use super::mirrors::Mirrors;
use super::surface::{wall_link, SurfLink, SurfLinks};
use super::walls::WallLink;
use super::{k32, k64, resolve, Face, Obstacle, Pops, Solver, VelocityFn, FLUID, NO_OWNER};
use crate::geometry::{add, cross, dot, sub, Grid, V3};
use crate::lattice::{Lat, Lattice, Q19, Q27, QMAX};
use fluidcraft_case::roughness::{WallRoughness, B_ROUGH, KS_PLUS_ROUGH, KS_PLUS_SMOOTH};
use rayon::prelude::*;

/// Von Kármán's constant, and what the speed over a smooth wall has besides the logarithm.
const KAPPA: f64 = 0.41;
const ABOVE: f64 = 7.8;
/// How many cells from its own the cell is whose speed the law takes.
const REACH: f64 = 2.0;
/// The size of a cell over ν/u_τ where the law begins to count, and where it is all that counts.
const COARSE: [f64; 2] = [4.0, 12.0];
/// The least that the links of a cell must be able to take in a direction along the wall, of all that they take: what goes
/// out along links that meet it straighter than that comes back as it went.
const LEAST: f64 = 0.03;
/// How long the mean of the normals of a cell's walls is, each of length 1, where they still count as one wall: all but 1 for a
/// round one, and 0.71 for two that are square to each other.
const ALIKE: f64 = 0.9;
/// Where the walls of a cell face different ways, how squarely its links must meet them: the least mean of how far the links go
/// along the mean of the normals, each counted by its w. It is 0.64 for two walls that are square to each other. It is less where
/// the fluid is shut in from more sides than two: in the wedge between a wheel and the road, in a groove, in a corner of three
/// walls, and at the foot of a wall that leans over the ground. There is no wall there that the fluid goes along. The law would
/// not keep it from going into one of them either, and it went faster and faster. All of them hold it.
const SQUARE: f64 = 0.5;
/// How much less a face that meets an edge meets the stream than another one there, by the cosine of the angle, where the fluid
/// beyond the edge goes along that other one alone.
const BEHIND: f64 = 0.25;
/// How far from each other cells are at most, in cells, that open into each other.
const BESIDE: f64 = 2.3;
/// How much more it counts that an even stream goes on evenly than that one does which changes from cell to cell.
const EVEN: f64 = 5.0;
/// What large openings count for against what they shall do: for an even stream, and for one that changes. (Not all of that
/// can be done everywhere, and the search for them ends sooner with a little.)
const LARGE: [f64; 2] = [1.0, 0.1];
/// How much of what differs in the pressure from cell to cell beside a wall goes over between them in a step, of the finest
/// pattern there is (σ), and how much slower than its links alone would have it a speed along the wall follows for that.
const SMOOTH: f64 = 0.5;
const FOLLOWS: f64 = 1.0 + 0.5 * SMOOTH / (1.0 - SMOOTH);
/// How near the search for the openings gets to them, by the square of what is left.
const NEAR: f64 = 1e-9;
/// A speed that has not been looked at yet.
pub(crate) const UNSEEN: f32 = f32::MAX;

/// The speed over u_τ at the distance `y` over ν/u_τ from a smooth wall, and how fast it grows with that.
fn law(y: f64) -> (f64, f64) {
    let (a, b) = ((-y / 11.0).exp(), (-0.33 * y).exp());
    let u = (KAPPA * y).ln_1p() / KAPPA + ABOVE * (1.0 - a - y / 11.0 * b);
    let slope = 1.0 / (1.0 + KAPPA * y) + ABOVE / 11.0 * (a - b + 0.33 * y * b);
    (u, slope)
}

/// How rough a wall is, for its law.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct Rough {
    /// The height k_s of the sand that has the same friction, in cells. 0: the wall is smooth.
    pub height: f32,
    /// How that begins to count: C_s in Colebrook's ΔB = ln(1 + C_s k_s⁺)/κ, [`SAND`] or [`LAND`].
    pub begins: f32,
}

/// [`Rough::begins`] of Nikuradse's sand, which does not count below a k_s⁺ of 2.25 and does in full from 90 on.
const SAND: f32 = 0.0;
/// [`Rough::begins`] of land, given by its roughness length: its friction has nothing to do with the viscosity.
const LAND: f32 = -1.0;
/// The law ends in u⁺ = ln(y⁺)/κ + this: ln(κ)/κ + 7.8.
const INTERCEPT: f64 = 5.62537;
/// e^(κ INTERCEPT), and the C_s for which Colebrook's law ends in Nikuradse's: e^(κ (INTERCEPT − 8.5)).
const LOWER: f64 = 10.0383;
const FULL: f64 = 0.30771;

impl Rough {
    /// That of a wall which is `rough` beside cells of the size `dx`, m.
    fn of(rough: &WallRoughness, dx: f64) -> Rough {
        let begins = match rough {
            WallRoughness::SandGrain { .. } => SAND,
            WallRoughness::Colebrook { .. } => rough.constant_for(INTERCEPT) as f32,
            WallRoughness::RoughnessLength { .. } => LAND,
        };
        Rough { height: (rough.sand_grain_height() / dx) as f32, begins }
    }

    /// How much less the speed over u_τ is than beside a smooth wall, where the sand has the height `k` over ν/u_τ, and how
    /// fast that grows with ln k: the ΔB of [`fluidcraft_case::roughness`].
    fn less(self, k: f64) -> (f64, f64) {
        let begins = f64::from(self.begins);
        if begins > 0.0 {
            return ((begins * k).ln_1p() / KAPPA, begins * k / (1.0 + begins * k) / KAPPA);
        }
        let full = INTERCEPT - B_ROUGH + k.ln() / KAPPA;
        if full <= 0.0 || (self.begins == SAND && k <= KS_PLUS_SMOOTH) {
            return (0.0, 0.0);
        }
        if self.begins == LAND || k >= KS_PLUS_ROUGH {
            return (full, 1.0 / KAPPA);
        }
        let turns = std::f64::consts::FRAC_PI_2 / (KS_PLUS_ROUGH / KS_PLUS_SMOOTH).ln();
        let (sin, cos) = (turns * (k / KS_PLUS_SMOOTH).ln()).sin_cos();
        (full * sin, sin / KAPPA + full * turns * cos)
    }
}

/// The distance over ν/u_τ at which the speed beside a smooth wall is `up` times u_τ: Spalding's law (1961) gives it straight
/// away, and one step of Newton's method brings that to within 0.1 u_τ of this one.
fn reached(up: f64) -> f64 {
    let x = KAPPA * up;
    let y = up + (x.exp_m1() - x * (1.0 + x * (0.5 + x / 6.0))) / LOWER;
    let (there, slope) = law(y);
    (y - (there - up) / slope).max(0.0)
}

/// The speed over u_τ at the distance `yp` over ν/u_τ from a `rough` wall whose sand is `high` times that distance, and how
/// fast it grows with the logarithm of `yp` while the sand stays. Far from the wall that is ΔB less than beside a smooth wall,
/// at the wall it is 0, and over land it is ln(1 + y/y₀)/κ with its roughness length y₀.
fn over(yp: f64, high: f64, rough: Rough) -> (f64, f64) {
    let (less, grows) = rough.less(yp * high);
    let origin = reached(less);
    let ((inner, steep), (up, slope)) = (law(origin), law(yp + origin));
    (up - inner, slope * yp + grows * (slope / steep - 1.0))
}

/// The friction velocity of a flow with the speed `u` at the distance `y` from a wall that is `rough`, in a fluid with the
/// viscosity `nu`.
pub(crate) fn friction_velocity(u: f64, y: f64, nu: f64, rough: Rough) -> f64 {
    let re = u * y / nu;
    if re < 1e-9 {
        return 0.0;
    }
    // u⁺ y⁺ is known, and y⁺ is looked for: from the straight line at the wall or a power law (Werner & Wengle 1993), two
    // steps of Newton's method bring it within 1e-5
    let mut yp = if re < 140.0 { re.sqrt() } else { re.powf(0.875) / 6.372 };
    let high = f64::from(rough.height) / y;
    if high > 0.0 {
        // or from what it is where the roughness counts in full, if that is more
        let origin = high * if rough.begins > 0.0 { f64::from(rough.begins) } else { FULL } / LOWER;
        yp = yp.max(re * KAPPA / (1.0 / origin).ln_1p());
        for _ in 0..3 {
            let (up, grows) = over(yp, high, rough);
            yp -= (yp * up - re) / (up + grows);
        }
        return yp * nu / y;
    }
    for _ in 0..2 {
        let (up, slope) = law(yp);
        yp -= (yp * up - re) / (up + yp * slope);
    }
    yp * nu / y
}

/// What a link that meets the wall after the part `q` of its way gives of the wall's velocity, over 6 w.
fn kappa(q: f64) -> f64 {
    if q < 0.5 {
        1.0
    } else {
        0.5 / q
    }
}

/// From 0 at `from` and below it to 1 at `to` and above it.
fn smooth(x: f64, [from, to]: [f64; 2]) -> f64 {
    let s = ((x - from) / (to - from)).clamp(0.0, 1.0);
    s * s * (3.0 - 2.0 * s)
}

/// A cell beside a wall that takes the friction of the law.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct LawCell {
    pub cell: u32,
    /// Its row of [`Solver::uv`].
    pub row: u32,
    /// Its links to the wall in [`WallLaw::links`].
    pub first: u32,
    pub links: u32,
    /// Its openings to other cells, in [`WallLaw::near`]: none where the wall lies along the cells.
    pub first_near: u32,
    pub nears: u32,
    /// The cell whose speed the law takes, and how far from the wall that is, in cells.
    pub from: u32,
    pub y: f32,
    /// The unit normal of the wall, into the fluid.
    pub normal: [f32; 3],
    /// How much of the wall the links have between them, in faces of a cell: A t of it for friction in the direction t along
    /// it, `[xx, yy, zz, xy, xz, yz]`.
    pub area: [f32; 6],
    /// Σ w of the links, and their mean along the wall, each with its w.
    pub all: f32,
    pub steps: [f32; 3],
    /// The direction along the wall in which its links have most hold of the fluid.
    pub best: [f32; 3],
    /// Σ 6w ((c − b)·t)² of the links for the direction t = `best`, and for the one along the wall across that. Nothing where
    /// that is too little.
    pub holds: [f32; 2],
    /// What the speed along the wall has to follow besides, so that it does not overshoot what its openings make of it.
    pub slow: f32,
    /// From what this has less what another cell has comes the momentum that a stream along the wall takes over from this cell
    /// to that one besides that of the fluid that goes there ([`LawCell::hands`]), stored as [`THREES`].
    pub hands: [f32; 10],
    /// The part of its links that goes to measured bodies, each counted by its w.
    pub body: f32,
    pub rough: Rough,
}

/// An opening from one cell beside a wall to another one.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct Opening {
    /// Its place in [`WallLaw::cells`].
    pub to: u32,
    /// What goes from here to there with a speed along the wall.
    pub a: [f32; 3],
}

/// A part of what the wall beside a cell takes, and what it is taken by.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Part {
    /// The cell's place in [`WallLaw::cells`], and in the grid.
    pub of: u32,
    pub cell: u32,
    /// A row of [`Solver::surface_loads`], or [`BODIES`].
    pub row: u32,
    /// How much of it, by the w of the links.
    pub share: f32,
}

/// [`Part::row`] of the measured bodies as a whole.
pub(crate) const BODIES: u32 = u32::MAX;

/// What the walls take for what the fluid beside each of the law's cells gets: a row as those of [`Solver::surface_loads`] for
/// each of the `rows` there, and after them one for the measured bodies as a whole. Lattice units, with moments about `mr`
/// in cells.
pub(crate) fn taken<'a>(parts: impl Iterator<Item = &'a Part>, rows: usize, g: &Grid, mr: V3, gets: impl Fn(usize) -> V3) -> Vec<[f64; 6]> {
    let mut all = vec![[0.0; 6]; rows + 1];
    for p in parts {
        let force = gets(p.of as usize).map(|v| -f64::from(p.share) * v);
        let turns = cross(sub(g.coords3(p.cell as usize).map(|v| v as f64), mr), force);
        let row = &mut all[(p.row as usize).min(rows)];
        for a in 0..3 {
            row[a] += force[a];
            row[3 + a] += turns[a];
        }
    }
    all
}

/// What the links of a cell take into the wall's side in a flow that changes evenly along the wall and away from it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Reads {
    /// Where the links read the speed along the wall: from the middle of the cell along the wall, and over the wall.
    at: V3,
    high: f64,
    /// What goes in with a speed along the wall, with its change along it (stored as [`ENTRIES`]), and with that away from it.
    even: V3,
    along: [f64; 6],
    across: V3,
    /// What of the momentum of an even stream goes in, over its speed squared, but for its pressure (stored as [`THREES`]).
    takes: [f64; 10],
}

/// The cells beside such walls, and their links.
#[derive(Clone, Debug, Default)]
pub(crate) struct WallLaw {
    /// In the order of the cells in the grid.
    pub cells: Vec<LawCell>,
    pub links: Vec<SurfLink>,
    /// The velocity of the wall itself on each link, as in walls.rs.
    pub own: Vec<[f32; 3]>,
    /// The openings of each to those near it.
    pub near: Vec<Opening>,
    /// How fast the fluid goes along the wall where each cell's links meet it. [`UNSEEN`] before the first step.
    pub speeds: Vec<[f32; 3]>,
    /// [`SMOOTH`] over what the finest pattern of all would give.
    pub levels: f32,
    /// What the openings are found from.
    reads: Vec<Reads>,
    /// Which of them are beside a cell with the flag `WALL`: a wall of the domain, or a solid whose forces are not measured.
    pub sides: Vec<u32>,
    /// What the walls beside them take is taken by these.
    pub parts: Vec<Part>,
    /// The momentum along the wall that the fluid of each gets at the end of the step under way.
    gets: Vec<V3>,
    /// What goes through each of `near` in the step under way, and the friction velocity beside each cell with how much the law
    /// counts there. Both only where the fluid carries something (carried.rs).
    flows: Vec<f64>,
    felt: Vec<[f64; 2]>,
}

/// How much of the speed `over` that the fluid has over a wall is that of a wall that slides with `slides` besides its own
/// velocity: 0 for one that holds the fluid, and 1 for one the fluid does not feel.
pub(crate) fn along_with(slides: V3, over: V3) -> f64 {
    (dot(slides, over) / dot(over, over).max(1e-30)).clamp(0.0, 1.0)
}

/// The entries of a symmetric matrix as a [`LawCell`] has them: `[xx, yy, zz, xy, xz, yz]`.
const ENTRIES: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The entries of a symmetric tensor with three places: `[xxx, yyy, zzz, xxy, xxz, yyx, yyz, zzx, zzy, xyz]`.
const THREES: [[usize; 3]; 10] = [[0, 0, 0], [1, 1, 1], [2, 2, 2], [0, 0, 1], [0, 0, 2], [1, 1, 0], [1, 1, 2], [2, 2, 0], [2, 2, 1], [0, 1, 2]];

/// Such a tensor times the symmetric matrix `m`, stored as [`ENTRIES`].
fn threes(t: &[f64; 10], m: &[f64; 6]) -> V3 {
    let [xxx, yyy, zzz, xxy, xxz, yyx, yyz, zzx, zzy, xyz] = *t;
    let [xx, yy, zz, xy, xz, yz] = *m;
    [
        xxx * xx + yyx * yy + zzx * zz + 2.0 * (xxy * xy + xxz * xz + xyz * yz),
        xxy * xx + yyy * yy + zzy * zz + 2.0 * (yyx * xy + xyz * xz + yyz * yz),
        xxz * xx + yyz * yy + zzz * zz + 2.0 * (xyz * xy + zzx * xz + zzy * yz),
    ]
}

/// The direction along a wall across `n` in which the links have most hold of the fluid, and how much they have in that and
/// across it ([`LawCell::holds`]), where they take `takes` = Σ 6w c cᵀ and `all` = Σ 6w together, and `steps` of it goes along
/// the wall.
fn holds(takes: &[f64; 6], n: V3, steps: V3, all: f64) -> (V3, [f64; 2]) {
    // two directions along the wall, and how much the links differ from their mean along them
    let a = cross(n, if n[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] });
    let a = a.map(|v| v / dot(a, a).sqrt());
    let b = cross(n, a);
    let entry = |p: V3, q: V3| dot(p, times(takes, q)) - all * dot(steps, p) * dot(steps, q);
    let (aa, bb, ab) = (entry(a, a), entry(b, b), entry(a, b));
    let (mean, half) = (0.5 * (aa + bb), 0.5 * (aa - bb));
    let far = half.hypot(ab);
    let (sin, cos) = (0.5 * ab.atan2(half)).sin_cos();
    (std::array::from_fn(|i| cos * a[i] + sin * b[i]), [mean + far, mean - far].map(|has| if has > LEAST * all { has } else { 0.0 }))
}

/// The symmetric matrix with the entries [`ENTRIES`], times `v`.
fn times<T: Copy + Into<f64>>(m: &[T; 6], v: V3) -> V3 {
    let [xx, yy, zz, xy, xz, yz] = m.map(Into::into);
    [xx * v[0] + xy * v[1] + xz * v[2], xy * v[0] + yy * v[1] + yz * v[2], xz * v[0] + yz * v[1] + zz * v[2]]
}

/// Ways across the direction `c` of a link, half a cell or a little more: as many to each side of any edge that crosses it, and of a
/// corner too where `c` goes to one.
fn beside(c: [i32; 3]) -> Vec<V3> {
    let c = c.map(|v| 0.5 * f64::from(v));
    if let Some(a) = (0..3).find(|&a| c[a] == 0.0) {
        let (i, j) = ((a + 1) % 3, (a + 2) % 3);
        let mut e = [0.0; 3];
        (e[i], e[j], e[a]) = if c[i] != 0.0 && c[j] != 0.0 { (c[j], -c[i], 0.2) } else { (c[j].abs(), c[i].abs(), 0.2) };
        return vec![e, e.map(|v| -v)];
    }
    let ways = [[0, 1, 2], [1, 2, 0], [2, 0, 1], [0, 2, 1], [2, 1, 0], [1, 0, 2]];
    ways.map(|way| std::array::from_fn(|k| c[k] * [1.0, -0.3, -0.7][way[k]])).to_vec()
}

/// What a cell beside a wall is in.
pub(super) struct Around<'a> {
    pub grid: &'a Grid,
    pub faces: &'a [[Face; 2]; 3],
    pub lat: &'static Lat,
    pub flags: &'a [u8],
    pub mirror: &'a [[u8; QMAX]; 8],
    pub mirrors: &'a Mirrors,
    pub obstacles: &'a [Obstacle],
    /// The flow at the start, which goes with the stream.
    pub stream: &'a VelocityFn,
}

impl Around<'_> {
    /// The unit normal, into the fluid, of the solid that `l` goes to, where the way `from` one place `to` another meets it first.
    fn meets(&self, l: &WallLink, from: V3, to: V3) -> Option<V3> {
        let n = self.mirrors.hit_normal(&*self.obstacles[l.owner as usize].shape, from, to)?;
        Some(if dot(n, sub(to, from)) > 0.0 { n.map(|v| -v) } else { n })
    }

    /// Where a cell is beyond an edge of a solid, over none of the faces that its links `met` to it go by: the normal of the face that
    /// the fluid there goes along.
    ///
    /// A stream does not turn round a sharp edge. It leaves it along the face that it came by, which is the one that meets the
    /// stream the most, and the other one begins behind it. Where an edge parts the stream, or lies along it, no face is before the
    /// others. Then it is the mean of them, which is shorter than one the more they turn away from each other.
    fn beyond(&self, met: &[&WallLink]) -> Option<V3> {
        let mut faces: Vec<V3> = vec![];
        for l in met {
            let n = self.meets(l, l.from, l.to)?;
            // straight to the wall that it meets, and a cell further
            let far = self.grid.dx - l.t * dot(sub(l.to, l.from), n);
            if self.meets(l, l.from, sub(l.from, n.map(|v| v * far))).is_some_and(|m| dot(m, n) > 0.5) {
                return None;
            }
            faces.push(n);
            // (beside the link a face can be met half a link later than on it)
            let to = add(l.to, sub(l.to, l.from).map(|v| 0.5 * v));
            let near = beside(self.lat.c[self.lat.opp[l.i]]).into_iter().map(|e| e.map(|v| v * self.grid.dx));
            faces.extend(near.filter_map(|e| self.meets(l, add(l.from, e), add(to, e))));
        }
        let stream = (self.stream)(met.first()?.from);
        let speed = dot(stream, stream).sqrt().max(1e-30);
        let away = |n: &V3| dot(*n, stream) / speed;
        let least = faces.iter().map(away).fold(f64::INFINITY, f64::min);
        // (a face counts once, however many ways lead to it)
        let first = |k: usize| faces[..k].iter().all(|m| dot(*m, faces[k]) < 0.95);
        let counts = |n: &V3| (1.0 - (away(n) - least) / BEHIND).max(0.0);
        let (mean, all) = (0..faces.len()).filter(|&k| first(k)).map(|k| (faces[k], counts(&faces[k]))).fold(([0.0; 3], 0.0), |(s, all), (n, c)| (add(s, n.map(|v| v * c)), all + c));
        Some(mean.map(|v| v / all))
    }

    /// The unit normal of the wall that `l` meets, into the fluid. A link into an edge between sides of the domain meets
    /// more than one.
    fn normal(&self, l: &WallLink) -> V3 {
        let way = sub(l.to, l.from);
        if l.owner != NO_OWNER {
            let len = dot(way, way).sqrt();
            return self.meets(l, l.from, l.to).unwrap_or(way.map(|v| -v / len));
        }
        let dims = self.grid.dims();
        let n: V3 = std::array::from_fn(|a| {
            let met = |side: usize| self.faces[a][side] == Face::Wall && l.nb[a] == if side == 0 { 0 } else { dims[a] - 1 };
            f64::from(u8::from(met(0))) - f64::from(u8::from(met(1)))
        });
        let len = dot(n, n).sqrt();
        n.map(|v| v / len)
    }

    /// The fluid cell `cell` at `p` with its links to walls that are `rough`, and what each of them brings back.
    pub fn cell(&self, cell: usize, p: [usize; 3], met: &[WallLink], rough: Option<&WallRoughness>) -> Option<(LawCell, Reads, Vec<SurfLink>)> {
        let lat = self.lat;
        let dims = self.grid.dims();
        let (mut n, mut area, mut takes, mut toward, mut all) = ([0.0; 3], [0.0; 6], [0.0; 6], [0.0; 3], 0.0);
        let (mut links, mut body) = (vec![], 0.0);
        // (beside each solid that it has links to)
        let mut beyond: Vec<(u16, Option<V3>)> = vec![];
        for l in met.iter().filter(|l| l.owner != NO_OWNER) {
            if beyond.iter().all(|b| b.0 != l.owner) {
                beyond.push((l.owner, self.beyond(&met.iter().filter(|o| o.owner == l.owner).collect::<Vec<_>>())));
            }
        }
        for l in met {
            let d = lat.opp[l.i];
            let (c, w) = (lat.c[d].map(f64::from), 6.0 * lat.w64[d]);
            if l.owner != NO_OWNER && self.obstacles[l.owner as usize].measure {
                body += w;
            }
            let across = beyond.iter().find_map(|b| if b.0 == l.owner { b.1 } else { None }).unwrap_or_else(|| self.normal(l));
            n = add(n, across.map(|v| v * w));
            // |c·n| links along c meet each face of the wall, and each carries friction in the direction t with
            // 18 w |c·n| (c·t)²: on a wall at any slant these add up to its area, since the sum of w (c·n)² (c·t)² over all
            // directions is 1/9
            let has = 3.0 * w * (-dot(c, across)).max(0.0);
            for (k, (i, j)) in ENTRIES.into_iter().enumerate() {
                area[k] += has * c[i] * c[j];
                takes[k] += w * c[i] * c[j];
            }
            toward = add(toward, c.map(|c| w * c));
            all += w;
            links.push(wall_link(dims, self.faces, lat, self.flags, self.mirror, cell, p, l.i, l.t as f32));
        }
        let len = dot(n, n).sqrt();
        let n = n.map(|v| v / len);
        // (walls that face each other squarely leave no normal)
        let square = -dot(toward, n);
        if square.is_nan() || (len < ALIKE * all && square < SQUARE * all) {
            return None;
        }
        // how far the wall is from the cell, by the links that meet it most squarely
        let (mut far, mut sum) = (0.0, 0.0);
        for l in met {
            let to = -dot(n, lat.c[lat.opp[l.i]].map(f64::from));
            if to > 0.0 {
                far += to * to * l.t;
                sum += to;
            }
        }
        if sum <= 0.0 {
            return None;
        }
        let own = far / sum;
        // the cell whose speed the law takes, as far out as there is fluid
        let (from, y) = [REACH, 1.0, 0.0].into_iter().find_map(|reach| {
            let (at, mirrored) = resolve(dims, self.faces, p, n.map(|v| (v * reach).round() as i32), 1);
            let off: V3 = std::array::from_fn(|a| (n[a] * reach).round());
            (mirrored == 0 && self.flags[at] == FLUID).then(|| (at, own + dot(n, off)))
        })?;
        let steps = sub(toward, n.map(|v| v * dot(toward, n))).map(|v| v / all);
        let (mut at, mut sum, mut along, mut across, mut threes) = ([0.0; 3], 0.0, [0.0; 6], [0.0; 3], [0.0; 10]);
        for l in met {
            let d = lat.opp[l.i];
            let (c, w) = (lat.c[d].map(f64::from), 6.0 * lat.w64[d]);
            // (half way along the link is where it reads the flow)
            let up = dot(c, n);
            let (t, high) = (sub(c, n.map(|v| v * up)), own + 0.5 * up);
            let far = sub(t, steps);
            at = add(at, c.map(|v| 0.5 * w * dot(far, far) * v));
            sum += w * dot(far, far);
            // what goes along the wall and grows on the way takes fluid from over it
            for (k, (i, j)) in ENTRIES.into_iter().enumerate() {
                along[k] += w * (0.5 * t[i] * t[j] - up * high * (f64::from(u8::from(i == j)) - n[i] * n[j]));
            }
            across = add(across, t.map(|v| w * high * v));
            for (k, [i, j, l]) in THREES.into_iter().enumerate() {
                threes[k] += 1.5 * w * t[i] * t[j] * t[l];
            }
        }
        let at = if sum > 0.0 { at.map(|v| v / sum) } else { at };
        let reads = Reads { at: sub(at, n.map(|v| v * dot(at, n))), high: own + dot(at, n), even: steps.map(|v| all * v), along, across, takes: threes };
        let (best, holds) = holds(&takes, n, steps, all);
        let cell = LawCell {
            cell: cell as u32,
            row: 0,
            first: 0,
            links: links.len() as u32,
            first_near: 0,
            nears: 0,
            from: from as u32,
            y: y as f32,
            normal: n.map(|v| v as f32),
            area: area.map(|v| v as f32),
            all: (all / 6.0) as f32,
            steps: steps.map(|v| v as f32),
            best: best.map(|v| v as f32),
            holds: holds.map(|v| v as f32),
            slow: 0.0,
            hands: [0.0; 10],
            body: (body / all) as f32,
            rough: rough.map_or(Rough::default(), |r| Rough::of(r, self.grid.dx)),
        };
        Some((cell, reads, links))
    }
}

/// How alike the walls beside two cells lie: one where they lie the same way, and nothing where one is square to the other.
fn alike(a: &LawCell, b: &LawCell) -> f64 {
    let n = dot(a.normal.map(f64::from), b.normal.map(f64::from)).max(0.0);
    n * n
}

/// What the openings of a cell shall add up to, or by how much they count for that: 3 numbers for an even stream, 9 for one
/// that changes along the wall, and 3 for one that changes away from it.
type Sums = [f64; 15];

/// Two cells beside a wall, as the first one sees it.
#[derive(Clone, Copy)]
struct Pair {
    /// The place of the other one in [`WallLaw::cells`].
    to: u32,
    /// How much an opening between them counts, and the direction of the mean of their normals.
    weight: f32,
    mean: [f32; 3],
    /// Where the flow between them is read: along the wall, from the middle of each, and over the wall.
    from: [[f32; 3]; 2],
    high: f32,
}

impl Pair {
    /// What the opening between them has to do with the sums of one of them, and the other way.
    fn takes(&self, side: usize, s: &Sums) -> V3 {
        let (x, high) = (self.from[side].map(f64::from), f64::from(self.high));
        std::array::from_fn(|a| EVEN * s[a] + dot([s[3 + 3 * a], s[4 + 3 * a], s[5 + 3 * a]], x) + high * s[12 + a])
    }

    fn adds(&self, a: V3, s: &mut Sums) {
        let (x, high) = (self.from[0].map(f64::from), f64::from(self.high));
        for k in 0..3 {
            s[k] += EVEN * a[k];
            for b in 0..3 {
                s[3 + 3 * k + b] += a[k] * x[b];
            }
            s[12 + k] += a[k] * high;
        }
    }

    /// The opening that `x` asks for, where `mine` is that of the first of them.
    fn opening(&self, mine: &Sums, x: &[Sums]) -> V3 {
        let v = sub(self.takes(0, mine), self.takes(1, &x[self.to as usize]));
        let (m, w) = (self.mean.map(f64::from), f64::from(self.weight));
        let out = dot(m, v);
        std::array::from_fn(|a| w * (v[a] - m[a] * out))
    }
}

impl LawCell {
    /// The part of `v` along the wall.
    fn along(&self, v: V3) -> V3 {
        let n = self.normal.map(f64::from);
        sub(v, n.map(|a| a * dot(v, n)))
    }

    /// How much of the speed along the wall between this cell and `other` is that where its own links read it.
    fn counts(&self, other: &LawCell) -> f64 {
        let (a, b) = (f64::from(self.holds[1]), f64::from(other.holds[1]));
        a / (a + b)
    }

    /// The pressure that goes over between the cells beside a wall, for what differs: over Σ w of the smaller one.
    fn levels(&self, other: &LawCell) -> f64 {
        alike(self, other) * f64::from(self.all.min(other.all))
    }

    /// The momentum along the wall that a fluid with the density `rho` and the speed `v` beside this cell, and `between` and
    /// `mean` between it and `other`, takes over from here to there where the opening `a` is, besides what an even stream like
    /// that beside this cell would.
    fn hands(&self, other: &LawCell, a: V3, (rho, v): (f64, V3), (between, mean): (f64, V3)) -> V3 {
        let over = ENTRIES.map(|(i, j)| between * mean[i] * mean[j] - rho * v[i] * v[j]);
        let w = alike(self, other);
        let t = std::array::from_fn(|k| w * (f64::from(self.hands[k]) - f64::from(other.hands[k])));
        add(times(&over, a), threes(&t, &over))
    }

    /// The speed along the wall with which the links give back the momentum `r`, where that follows the speed `was` by `slow`.
    fn speed(&self, r: V3, was: V3, slow: f64) -> V3 {
        let (n, a) = (self.normal.map(f64::from), self.best.map(f64::from));
        let mut s = [0.0; 3];
        for (t, has) in [a, cross(n, a)].into_iter().zip(self.holds) {
            if has > 0.0 {
                let by = (dot(t, r) + slow * dot(t, was)) / (f64::from(has) + slow);
                s = add(s, t.map(|t| by * t));
            }
        }
        s
    }
}

/// The `N` numbers of each of `cells` cells for which `gives` is what `want` says, by conjugate gradients; `size`: about how
/// many times itself each of them gives in its own place. All is added up in the same order each time, so that a case always
/// gets the same.
fn found<const N: usize>(
    cells: usize,
    want: impl Fn(usize) -> [f64; N] + Send + Sync,
    size: impl Fn(usize) -> [f64; N] + Send + Sync,
    gives: impl Fn(usize, &[[f64; N]]) -> [f64; N] + Send + Sync,
) -> Vec<[f64; N]> {
    type All<const N: usize> = Vec<[f64; N]>;
    let dots = |a: &All<N>, b: &All<N>| -> f64 {
        let each: Vec<f64> = a.par_iter().zip(b).map(|(a, b)| a.iter().zip(b).map(|(a, b)| a * b).sum()).collect();
        each.iter().sum()
    };
    let more = |a: &mut All<N>, by: f64, b: &All<N>| a.par_iter_mut().zip(b).for_each(|(a, b)| a.iter_mut().zip(b).for_each(|(a, b)| *a += by * b));
    let sizes: All<N> = (0..cells).into_par_iter().map(size).collect();
    let sized = |r: &All<N>| -> All<N> { r.par_iter().zip(&sizes).map(|(r, s)| std::array::from_fn(|i| r[i] / s[i])).collect() };
    let mut x = vec![[0.0; N]; cells];
    let mut left: All<N> = (0..cells).into_par_iter().map(want).collect();
    let mut way = sized(&left);
    let all = dots(&left, &way);
    let mut now = all;
    for _ in 0..3000 {
        if now <= NEAR * all {
            break;
        }
        let gets: All<N> = (0..cells).into_par_iter().map(|k| gives(k, &way)).collect();
        let by = now / dots(&way, &gets);
        more(&mut x, by, &way);
        more(&mut left, -by, &gets);
        let next = sized(&left);
        let after = dots(&left, &next);
        way.par_iter_mut().zip(&next).for_each(|(w, n)| (0..N).for_each(|i| w[i] = n[i] + after / now * w[i]));
        now = after;
    }
    x
}

impl WallLaw {
    /// Take in a cell, whose row in the solver's tables is `row`, and the wall's own velocity on each of its links; `side`:
    /// one of them goes to a cell with the flag `WALL`.
    pub(super) fn push(&mut self, (mut c, reads): (LawCell, Reads), row: usize, links: Vec<SurfLink>, own: impl Iterator<Item = [f32; 3]>, side: bool) {
        (c.row, c.first) = (row as u32, self.links.len() as u32);
        if side {
            self.sides.push(self.cells.len() as u32);
        }
        self.cells.push(c);
        self.reads.push(reads);
        self.links.extend(links);
        self.own.extend(own);
    }

    /// Tell what is taken by which named surface, and by the measured bodies as a whole.
    pub(super) fn meet(&mut self, surfaces: &SurfLinks, lat: &Lat) {
        let mut links = surfaces.links.iter().peekable();
        for (k, c) in self.cells.iter().enumerate() {
            let part = |row, share| Part { of: k as u32, cell: c.cell, row, share };
            if c.body > 0.0 {
                self.parts.push(part(BODIES, c.body));
            }
            // (both are in the order of the cells)
            while let Some(l) = links.next_if(|l| l.cell <= c.cell) {
                if l.cell == c.cell {
                    self.parts.push(part(l.group, (lat.w64[l.d as usize] / f64::from(c.all)) as f32));
                }
            }
        }
    }

    /// Find the openings between the cells, and what else goes over between them.
    pub(super) fn open(&mut self, grid: &Grid, faces: &[[Face; 2]; 3]) {
        let reads = std::mem::take(&mut self.reads);
        self.speeds = vec![[UNSEEN; 3]; self.cells.len()];
        let near = self.pairs(&reads, grid, faces);
        if near.iter().all(Vec::is_empty) {
            return;
        }
        let openings = self.openings(&reads, &near);
        let hands = self.handed(&reads, &near);
        for ((c, near), hands) in self.cells.iter_mut().zip(&openings).zip(&hands) {
            (c.first_near, c.nears) = (self.near.len() as u32, near.len() as u32);
            c.hands = hands.map(|v| v as f32);
            self.near.extend(near);
        }
        self.settle(grid);
    }

    /// The cells that each one can open to.
    fn pairs(&self, reads: &[Reads], grid: &Grid, faces: &[[Face; 2]; 3]) -> Vec<Vec<Pair>> {
        let cells = &self.cells;
        // where the links do not take the same of a stream whichever way it goes along the wall, or of its momentum
        let uneven = |(c, r): (&LawCell, &Reads)| c.steps.iter().any(|s| s.abs() > 1e-4) || r.takes.iter().any(|t| t.abs() > 1e-4);
        let steps: Vec<bool> = cells.iter().zip(reads).map(uneven).collect();
        if !steps.contains(&true) {
            return vec![vec![]; cells.len()];
        }
        let reach = BESIDE as i32;
        let wide = 2 * reach + 1;
        let ways: Vec<[i32; 3]> = (0..wide.pow(3))
            .map(|k| [k, k / wide, k / wide.pow(2)].map(|v| v % wide - reach))
            .filter(|o| (1..=(BESIDE * BESIDE) as i32).contains(&o.iter().map(|v| v * v).sum()))
            .collect();
        // the cells near each one, and the way there
        let beside = |k: usize| -> Vec<(u32, [i32; 3])> {
            let p = grid.coords3(cells[k].cell as usize);
            let at = |o: &[i32; 3]| {
                let (at, mirrored) = resolve(grid.dims(), faces, p, *o, 1);
                let j = cells.binary_search_by_key(&(at as u32), |c| c.cell).ok().filter(|&j| mirrored == 0 && j != k)?;
                (alike(&cells[k], &cells[j]) > 0.0 && cells[k].holds[1] + cells[j].holds[1] > 0.0).then_some((j as u32, *o))
            };
            ways.iter().filter_map(at).collect()
        };
        let near: Vec<Vec<(u32, [i32; 3])>> = (0..cells.len()).into_par_iter().map(beside).collect();
        // they open where there are steps, and beside those
        let has: Vec<bool> = (0..cells.len()).map(|k| steps[k] || near[k].iter().any(|(j, _)| steps[*j as usize])).collect();
        let pair = |k: usize, (to, way): (u32, [i32; 3])| -> Pair {
            let j = to as usize;
            let (a, b) = (&cells[k], &cells[j]);
            let (mine, others) = (a.counts(b), b.counts(a));
            let way = way.map(f64::from);
            let read = |of: &LawCell, near: V3, far: V3, m: f64, o: f64| of.along(add(near.map(|v| m * v), far.map(|v| o * v)));
            let from = [read(a, reads[k].at, add(way, reads[j].at), mine, others), read(b, reads[j].at, sub(reads[k].at, way), others, mine)];
            let mean = add(a.normal.map(f64::from), b.normal.map(f64::from));
            let long = dot(mean, mean).sqrt();
            let high = mine * reads[k].high + others * reads[j].high;
            Pair { to, weight: alike(a, b) as f32, mean: mean.map(|v| (v / long) as f32), from: from.map(|x| x.map(|v| v as f32)), high: high as f32 }
        };
        near.into_par_iter()
            .enumerate()
            .map(|(k, n)| if has[k] { n.into_iter().filter(|(j, _)| has[*j as usize]).map(|n| pair(k, n)).collect() } else { vec![] })
            .collect()
    }

    /// The openings that together take in what the links do.
    fn openings(&self, reads: &[Reads], near: &[Vec<Pair>]) -> Vec<Vec<Opening>> {
        // the part along the wall of each of the sums of a cell: the even one, the three columns of the next, and the last
        let along = |k: usize, s: Sums| -> Sums {
            let mut t = s;
            for v in 0..5 {
                let at = |a: usize| if v == 0 { a } else if v < 4 { 3 + 3 * a + v - 1 } else { 12 + a };
                let flat = self.cells[k].along(std::array::from_fn(|a| s[at(a)]));
                (0..3).for_each(|a| t[at(a)] = flat[a]);
            }
            t
        };
        let want = |k: usize| -> Sums {
            let r = &reads[k];
            if near[k].is_empty() {
                return [0.0; 15];
            }
            let [xx, yy, zz, xy, xz, yz] = r.along;
            let [e, a] = [r.even.map(|v| EVEN * v), r.across];
            along(k, [e[0], e[1], e[2], xx, xy, xz, xy, yy, yz, xz, yz, zz, a[0], a[1], a[2]])
        };
        // least squares: with B the sums of the openings a, and W their weights, a = W Bᵀx where (B W Bᵀ + LARGE) x is what
        // they shall be
        let large = |i: usize| if i < 3 { LARGE[0] } else { LARGE[1] };
        let gives = |k: usize, x: &[Sums]| -> Sums {
            let mut s = [0.0; 15];
            near[k].iter().for_each(|p| p.adds(p.opening(&x[k], x), &mut s));
            let s = along(k, s);
            std::array::from_fn(|i| s[i] + large(i) * x[k][i])
        };
        let size = |k: usize| -> Sums {
            let [e, t, a] = near[k].iter().fold([large(0), large(3), large(12)], |s, p| {
                let (w, x, high) = (f64::from(p.weight), p.from[0].map(f64::from), f64::from(p.high));
                [s[0] + w * EVEN * EVEN, s[1] + w * 0.5 * dot(x, x), s[2] + w * high * high]
            });
            std::array::from_fn(|i| if i < 3 { e } else if i < 12 { t } else { a })
        };
        let x = found(self.cells.len(), want, size, gives);
        let opening = |k: usize| near[k].iter().map(|p| Opening { to: p.to, a: p.opening(&x[k], &x).map(|v| v as f32) }).collect();
        (0..self.cells.len()).into_par_iter().map(opening).collect()
    }

    /// What the links of each cell take of the momentum of an even stream besides that of what goes through its openings, as
    /// what goes over between the cells for it ([`LawCell::hands`]). What goes through the openings takes along all of its
    /// own, as it must: where the stream changes along the wall, that is what slows it down or speeds it up.
    fn handed(&self, reads: &[Reads], near: &[Vec<Pair>]) -> Vec<[f64; 10]> {
        let want = |k: usize| -> [f64; 10] {
            if near[k].is_empty() {
                return [0.0; 10];
            }
            let (n, b) = (self.cells[k].normal.map(f64::from), reads[k].even);
            let flat = |i: usize, j: usize| f64::from(u8::from(i == j)) - n[i] * n[j];
            std::array::from_fn(|e| {
                let [i, j, l] = THREES[e];
                reads[k].takes[e] - 0.5 * (flat(i, j) * b[l] + flat(j, l) * b[i] + flat(i, l) * b[j])
            })
        };
        let size = |k: usize| [LARGE[1] + near[k].iter().map(|p| f64::from(p.weight)).sum::<f64>(); 10];
        let gives = |k: usize, x: &[[f64; 10]]| -> [f64; 10] {
            let mut s = [0.0; 10];
            for p in &near[k] {
                let (w, other) = (f64::from(p.weight), &x[p.to as usize]);
                (0..10).for_each(|i| s[i] += w * (x[k][i] - other[i]));
            }
            std::array::from_fn(|i| s[i] + LARGE[1] * x[k][i])
        };
        found(self.cells.len(), want, size, gives)
    }

    /// Set how slowly the speeds along the walls follow, and how much of what differs in the pressure goes over.
    fn settle(&mut self, grid: &Grid) {
        // how much a speed along the wall gets back at most of the pressure that it makes: the most of each cell, and what is
        // the most of that for all of them together
        let answers: Vec<f64> = (0..self.cells.len()).into_par_iter().map(|k| self.answers(k)).collect();
        let parity = |c: &LawCell| if grid.coords3(c.cell as usize).iter().sum::<usize>() % 2 == 0 { 1.0 } else { -1.0 };
        // (along no wall that a body is likely to have, so that all begin with some of each pattern)
        let mut s: Vec<V3> = self.cells.iter().zip(&answers).map(|(c, a)| if *a > 0.0 { c.along([0.61, 0.5, 0.62]).map(|v| parity(c) * v) } else { [0.0; 3] }).collect();
        let mut share = 0.0;
        for _ in 0..60 {
            let gets = self.pushed(&self.through(&s));
            let (mut has, mut all) = (0.0, 0.0);
            for ((s, g), a) in s.iter().zip(&gets).zip(&answers) {
                has += dot(*s, *g);
                all += a * dot(*s, *s);
            }
            share = has / all.max(1e-30);
            let long = gets.iter().zip(&answers).map(|(g, a)| dot(*g, *g).sqrt() / a.max(1e-30)).fold(1e-30, f64::max);
            s = gets.iter().zip(&answers).map(|(g, a)| if *a > 0.0 { g.map(|v| v / (a * long)) } else { [0.0; 3] }).collect();
        }
        let follows = FOLLOWS * (1.05 * share).min(1.0);
        self.cells.iter_mut().zip(&answers).for_each(|(c, a)| c.slow = (follows * a) as f32);
        // the finest pattern of pressure there is: what goes over between the cells takes most of that
        let mut q: Vec<f64> = self.cells.iter().map(parity).collect();
        let mut most = 0.0;
        for _ in 0..40 {
            let size = q.iter().zip(&self.cells).map(|(q, c)| q * q * f64::from(c.all)).sum::<f64>();
            let over: Vec<f64> = (0..q.len()).into_par_iter().map(|k| self.around(k).map(|(j, _)| self.cells[k].levels(&self.cells[j]) * (q[k] - q[j])).sum()).collect();
            most = q.iter().zip(&over).map(|(q, o)| q * o).sum::<f64>() / size.max(1e-30);
            q = over.iter().zip(&self.cells).map(|(o, c)| o / f64::from(c.all)).collect();
            let long = q.iter().fold(1e-30, |m: f64, q| m.max(q.abs()));
            q.iter_mut().for_each(|q| *q /= long);
        }
        self.levels = (SMOOTH / (1.02 * most).max(1e-30)) as f32;
    }

    /// Which of these cells the cell `i` of the grid is.
    fn number(&self, i: usize) -> Option<usize> {
        self.cells.binary_search_by_key(&(i as u32), |c| c.cell).ok()
    }

    /// The cells that cell `k` opens to, with the openings.
    fn around(&self, k: usize) -> impl Iterator<Item = (usize, V3)> + '_ {
        let c = &self.cells[k];
        self.near[c.first_near as usize..(c.first_near + c.nears) as usize].iter().map(|o| (o.to as usize, o.a.map(f64::from)))
    }

    /// What comes into the cells through the openings in the step under way: the cell, the one it comes from, and how much.
    /// Nothing where the fluid does not carry anything.
    pub(super) fn brought(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        let cells = if self.flows.is_empty() { &[] } else { &self.cells[..] };
        cells.iter().flat_map(|c| {
            let at = c.first_near as usize..(c.first_near + c.nears) as usize;
            let comes = |(o, flow): (&Opening, &f64)| (*flow < 0.0).then(|| (c.cell as usize, self.cells[o.to as usize].cell as usize, -flow));
            self.near[at.clone()].iter().zip(&self.flows[at]).filter_map(comes)
        })
    }

    /// What the law found for the cell with the place `k` in the step under way: the cell whose speed it took and how far from the
    /// wall that is, the friction velocity, and how much the law counts there.
    pub(super) fn felt(&self, k: u32) -> Option<(usize, f64, f64, f64)> {
        let (c, [friction, share]) = (self.cells.get(k as usize)?, self.felt.get(k as usize)?);
        Some((c.from as usize, f64::from(c.y), *friction, *share))
    }

    /// What goes from cell `k` to `j` through the opening `a` with the speeds `s` along the wall.
    fn goes(&self, k: usize, j: usize, a: V3, s: &[V3]) -> f64 {
        let (mine, other) = (&self.cells[k], &self.cells[j]);
        mine.counts(other) * dot(a, s[k]) + other.counts(mine) * dot(a, s[j])
    }

    /// How fast the fluid goes into the wall's side beside each cell with the speeds `s` along the wall.
    fn through(&self, s: &[V3]) -> Vec<f64> {
        let row = |k: usize| self.around(k).map(|(j, a)| self.goes(k, j, a, s)).sum::<f64>() / (6.0 * f64::from(self.cells[k].all));
        (0..s.len()).into_par_iter().map(row).collect()
    }

    /// What the pressures `q` on the wall's side do to the momentum along the wall beside each cell.
    fn pushed(&self, q: &[f64]) -> Vec<V3> {
        let row = |k: usize| {
            let c = &self.cells[k];
            c.along(self.around(k).fold([0.0; 3], |s, (j, a)| {
                let by = c.counts(&self.cells[j]) * (q[k] - q[j]);
                add(s, a.map(|a| by * a))
            }))
        };
        (0..q.len()).into_par_iter().map(row).collect()
    }

    /// How much a speed along the wall beside cell `k` gets back at most of the pressure that it makes where it goes.
    fn answers(&self, k: usize) -> f64 {
        // what goes into the wall's side beside a cell with the speed there and at each of the others
        let goes = |l: usize| {
            let (mut own, mut all) = ([0.0; 3], vec![]);
            for (j, a) in self.around(l) {
                let (m, o) = (&self.cells[l], &self.cells[j]);
                own = add(own, a.map(|a| a * m.counts(o)));
                all.push((j, a.map(|a| a * o.counts(m))));
            }
            all.push((l, own));
            all
        };
        let mut blocks: Vec<(usize, [f64; 9])> = vec![];
        for l in self.around(k).map(|(j, _)| j).chain([k]) {
            let all = goes(l);
            let mine = all.iter().filter(|(j, _)| *j == k).fold([0.0; 3], |s, (_, a)| add(s, *a));
            for (i, a) in all {
                blocks.push((i, std::array::from_fn(|n| mine[n / 3] * a[n % 3] / (6.0 * f64::from(self.cells[l].all)))));
            }
        }
        blocks.sort_unstable_by_key(|b| b.0);
        blocks.chunk_by(|a, b| a.0 == b.0).map(|same| (0..9).map(|n| same.iter().map(|b| b.1[n]).sum::<f64>().powi(2)).sum::<f64>().sqrt()).sum()
    }
}

/// What a cell beside a wall has before a step.
struct Beside {
    /// The density that its momentum goes by.
    rho: f64,
    /// The velocity of the wall itself, the part of it into the fluid, and that of the fluid along the wall.
    own: V3,
    into: V3,
    along: V3,
    /// What goes out along its links but for what the stream presses on them: the momentum of that along the wall, and its pressure.
    out: V3,
    press: f64,
    /// The friction that the wall takes there, its friction velocity, and how much of all this counts.
    drag: V3,
    friction: f64,
    share: f64,
}

impl Beside {
    /// What the stream along the wall presses on a link along `e` with the weight `w` with: it takes that along where it goes
    /// over the steps.
    fn presses(&self, e: V3, w: f64) -> f64 {
        let along = dot(e, self.along);
        w * self.rho * (4.5 * along * along - 1.5 * dot(self.along, self.along))
    }

    /// What the wall takes of the fluid along that link by moving into it or away from it, or pushes on it.
    fn pushes(&self, e: V3, w: f64) -> f64 {
        3.0 * w * self.rho * dot(e, self.into)
    }
}

impl Solver {
    /// Let the walls that take the friction of the law slide as they must in the next step, whose velocities at the
    /// boundaries are `ramp` of the full ones.
    pub(super) fn slide(&mut self, ramp: f64) {
        if self.law.cells.is_empty() {
            return;
        }
        match self.collision {
            super::Collision::Trt => self.slide_with::<Q19>(ramp),
            super::Collision::Cumulant => self.slide_with::<Q27>(ramp),
        }
    }

    fn slide_with<L: Lattice>(&mut self, ramp: f64) {
        let law = &self.law;
        let lat = self.lat;
        let links = |c: &LawCell| c.first as usize..(c.first + c.links) as usize;
        let way = |l: &SurfLink| (lat.c[l.d as usize].map(f64::from), lat.w64[l.d as usize]);
        let now: Vec<Beside> = law
            .cells
            .par_iter()
            .map(|c| {
                let own = law.own[links(c)].iter().fold([0.0; 3], |s, v| add(s, v.map(|v| f64::from(v) * ramp / f64::from(c.links))));
                let (rho, u) = self.moments_held(&self.src, c.cell as usize);
                let rho = if self.relax.inc { 1.0 } else { rho };
                let mut b = Beside { rho, own, into: sub(own, c.along(own)), along: c.along(u), out: [0.0; 3], press: 0.0, drag: [0.0; 3], friction: 0.0, share: 0.0 };
                let far = c.along(sub(if c.from == c.cell { b.along } else { self.moments_held(&self.src, c.from as usize).1 }, own));
                let speed = dot(far, far).sqrt();
                let friction = if speed > 0.0 { friction_velocity(speed, f64::from(c.y), self.nu, c.rough) } else { 0.0 };
                b.friction = friction;
                b.drag = times(&c.area, far.map(|v| v / speed.max(1e-30) * rho * friction * friction));
                b.share = smooth(friction / self.nu, COARSE);
                let steps = c.steps.map(f64::from);
                for l in &law.links[links(c)] {
                    let (e, w) = way(l);
                    let out = self.link::<L>(l).0 - b.presses(e, w) - b.pushes(e, w);
                    b.out = add(b.out, sub(e, steps).map(|e| e * out));
                    b.press += out / (3.0 * f64::from(c.all));
                }
                b
            })
            .collect();
        // (they start with the speed of the fluid beside the wall)
        let start = |(s, b): (&[f32; 3], &Beside)| if s[0] == UNSEEN { b.along.map(|v| b.rho * v) } else { s.map(f64::from) };
        let was: Vec<V3> = law.speeds.par_iter().zip(&now).map(start).collect();
        // what pushes into the wall's side beside each cell, over what goes there already
        let push: Vec<f64> = now.iter().zip(law.through(&was)).map(|(b, g)| b.press - g).collect();
        // what of that goes over to the others at once, and what the fluid gets along the wall: less friction, and what goes
        // from cell to cell besides an even stream
        let levels = f64::from(law.levels);
        let over: Vec<(f64, V3)> = (0..now.len())
            .into_par_iter()
            .map(|k| {
                let (c, b) = (&law.cells[k], &now[k]);
                let (mut over, mut gets) = (0.0, b.drag.map(|v| -b.share * v));
                for (j, a) in law.around(k) {
                    let other = &now[j];
                    let level = levels * c.levels(&law.cells[j]) * (push[k] - push[j]);
                    over += level;
                    let (rho, mean) = (0.5 * (b.rho + other.rho), add(b.along, other.along).map(|v| 0.5 * v));
                    let by = law.goes(k, j, a, &was) + 6.0 * level - rho * dot(a, mean);
                    let hands = c.hands(&law.cells[j], a, (b.rho, b.along), (rho, mean));
                    let share = b.share.min(other.share);
                    gets = std::array::from_fn(|i| gets[i] - share * (by * mean[i] + hands[i]));
                }
                (over / f64::from(c.all), gets)
            })
            .collect();
        let pushed = law.pushed(&push.iter().zip(&over).map(|(p, o)| p - o.0).collect::<Vec<f64>>());
        // the speed along the wall with which the links leave the fluid its momentum
        let new: Vec<V3> = (0..now.len())
            .into_par_iter()
            .map(|k| {
                let c = &law.cells[k];
                c.speed(add(now[k].out.map(|v| 2.0 * v), pushed[k]), was[k], f64::from(c.slow))
            })
            .collect();
        let goes = law.through(&new);
        let flows: Vec<f64> = if self.carries() {
            let out = |k: usize| {
                let (c, new, now, push) = (&law.cells[k], &new, &now, &push);
                law.around(k).map(move |(j, a)| now[k].share * (law.goes(k, j, a, new) + 6.0 * levels * c.levels(&law.cells[j]) * (push[k] - push[j])))
            };
            (0..now.len()).into_par_iter().flat_map_iter(out).collect()
        } else {
            vec![]
        };
        // what comes back along each link, and so what the wall must do there in the step
        let slides: Vec<(V3, [f64; QMAX])> = (0..now.len())
            .into_par_iter()
            .map(|k| {
                let (c, b, share) = (&law.cells[k], &now[k], now[k].share);
                let goes = goes[k] + over[k].0;
                let steps = c.steps.map(f64::from);
                let (press, speed) = (3.0 * b.press, c.speed(b.out, [0.0; 3], 0.0).map(|v| 6.0 * v));
                let mut brings = [0.0; QMAX];
                for (at, (l, own)) in brings.iter_mut().zip(law.links[links(c)].iter().zip(&law.own[links(c)])) {
                    let (e, w) = way(l);
                    let own = dot(e, own.map(|v| f64::from(v) * ramp));
                    if share == 0.0 {
                        *at = own;
                        continue;
                    }
                    let (out, m) = self.link::<L>(l);
                    let far = sub(e, steps);
                    // all but the pressure and the momentum along the wall is turned round: a stream that changes along the
                    // wall comes back as it should so
                    let rest = out - b.presses(e, w) - b.pushes(e, w) - w * (press + dot(far, speed));
                    let back = out - 2.0 * b.pushes(e, w) - 6.0 * w * (dot(far, new[k]) + goes) - 2.0 * rest;
                    // the step has the wall where it is on the link, and turns round something else as well (walls.rs). This
                    // is what the wall must do there for the same to come back
                    *at = own + share * ((m - out - back) / (6.0 * w * kappa(f64::from(l.q))) - own);
                }
                (sub(new[k], c.along(b.own)).map(|v| share * v), brings)
            })
            .collect();
        let felt = if self.carries() { now.iter().map(|b| [b.friction, b.share]).collect() } else { vec![] };
        let up = if ramp > 1e-6 { 1.0 / ramp } else { 0.0 };
        for (c, (u, brings)) in self.law.cells.iter().zip(slides) {
            // (no link goes with the population that stays: its place holds what the wall slides with now)
            self.uv[c.row as usize][0] = u.map(|v| v as f32);
            for (l, b) in self.law.links[c.first as usize..(c.first + c.links) as usize].iter().zip(brings) {
                // (the step takes `ramp` of it, and only what goes along the link counts)
                let e = self.lat.c[l.d as usize].map(f64::from);
                self.uv[c.row as usize][self.lat.opp[l.d as usize]] = e.map(|a| (b * up / dot(e, e) * a) as f32);
            }
        }
        self.law.speeds = new.iter().map(|s| s.map(|v| v as f32)).collect();
        self.law.gets = over.into_iter().map(|o| o.1).collect();
        (self.law.flows, self.law.felt) = (flows, felt);
    }

    /// Give the fluid beside the walls what the law found for it before the step that has just been taken, and the walls what
    /// that takes of them.
    pub(super) fn give(&mut self) {
        let gets = std::mem::take(&mut self.law.gets);
        if gets.is_empty() {
            return;
        }
        for (c, gets) in self.law.cells.iter().zip(&gets) {
            self.src.push(c.cell as usize, self.lat, *gets);
        }
        // (a cell the step skips exchanges nothing)
        let counts = |p: &&Part| self.flags[p.cell as usize] == FLUID;
        let rows = taken(self.law.parts.iter().filter(counts), self.surf_loads.len(), &self.grid, self.moment_ref_cells(), |k| gets[k]);
        let (whole, rows) = rows.split_last().expect("a row for the bodies");
        for a in 0..3 {
            self.force[a] += whole[a];
            self.torque[a] += whole[3 + a];
        }
        for (load, row) in self.surf_loads.iter_mut().zip(rows) {
            load.iter_mut().zip(row).for_each(|(l, r)| *l += r);
        }
    }

    /// What goes out along a link to a wall, and the momentum it takes while the wall stands still.
    fn link<L: Lattice>(&self, l: &SurfLink) -> (f64, f64) {
        let out = l.cell as usize * L::Q + l.d as usize;
        match &self.src {
            Pops::Single(s) => (f64::from(s[out]), k32::surface_m::<L>(s, &self.flags, l)),
            Pops::Double(s) => (s[out], k64::surface_m::<L>(s, &self.flags, l)),
        }
    }

    /// The cells beside a cell with the flag `WALL` whose wall takes the friction of the law, and what that slides with there
    /// besides its own velocity in the step that was taken last.
    pub(crate) fn sliding_sides(&self) -> impl Iterator<Item = (usize, V3)> + '_ {
        let cells = self.law.sides.iter().map(|&k| &self.law.cells[k as usize]);
        cells.map(|c| (c.cell as usize, self.uv[c.row as usize][0].map(f64::from)))
    }

    /// Go on along the walls as `old` did, the same flow in a box that has moved: with the speeds of the fluid along them, and
    /// with what they slide with. `was` tells its cell where one of this is. Where it had none the walls slide as they do in the
    /// level around the box, `parent`, of which `within` tells the cell that one of this lies in.
    pub(crate) fn go_on_along_walls(&mut self, old: &Solver, was: impl Fn(usize) -> Option<usize>, parent: &Solver, within: impl Fn(usize) -> usize) {
        let slides = |s: &Solver, k: usize| s.uv[s.law.cells[k].row as usize][0];
        for (c, speed) in self.law.cells.iter().zip(&mut self.law.speeds) {
            let i = c.cell as usize;
            let slide = match was(i).and_then(|i| old.law.number(i)) {
                Some(k) => {
                    *speed = old.law.speeds[k];
                    Some(slides(old, k))
                }
                None => parent.law.number(within(i)).map(|k| slides(parent, k)),
            };
            if let Some(slide) = slide {
                self.uv[c.row as usize][0] = slide;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Shape;
    use crate::solver::{Collision, MovingWalls, Setup};

    #[test]
    fn the_friction_is_that_of_the_law() {
        for k in -10..=100 {
            let yp = 10f64.powf(f64::from(k) / 10.0);
            // u⁺ at y⁺, for a wall at the distance 2.5 in a fluid with the viscosity 0.01
            let (y, nu) = (2.5, 0.01);
            let friction = yp * nu / y;
            let got = friction_velocity(law(yp).0 * friction, y, nu, Rough::default());
            assert!((got / friction - 1.0).abs() < 1e-5, "y+ {yp}: {got} for {friction}");
        }
        assert_eq!(friction_velocity(0.0, 2.5, 0.01, Rough::default()), 0.0);
        // beside the wall u⁺ = y⁺, and further out the logarithm with the constants of the other solver (0.41 and 5.5)
        assert!((law(1.0).0 - 1.0).abs() < 0.03 && (law(1e4).0 - (1e4f64.ln() / KAPPA + 5.6)).abs() < 0.05, "{:?} {:?}", law(1.0), law(1e4));
        // its slope is the slope
        for y in [0.5, 3.0, 12.0, 40.0, 900.0] {
            let slope = (law(y * 1.0001).0 - law(y * 0.9999).0) / (y * 2e-4);
            assert!((slope / law(y).1 - 1.0).abs() < 1e-5, "{y}: {slope} {:?}", law(y));
        }
        assert_eq!([2.0, 8.0, 100.0].map(|cell| smooth(cell, COARSE)), [0.0, 0.5, 1.0]);
    }

    #[test]
    fn a_rough_wall_takes_more() {
        assert!((KAPPA.ln() / KAPPA + ABOVE - INTERCEPT).abs() < 1e-5);
        assert!(((KAPPA * INTERCEPT).exp() - LOWER).abs() < 1e-3 && ((KAPPA * (INTERCEPT - B_ROUGH)).exp() - FULL).abs() < 1e-5);
        let walls = [
            WallRoughness::sand_grain(1e-3),
            WallRoughness::Colebrook { height: 1e-3, constant: None },
            WallRoughness::Colebrook { height: 1e-3, constant: Some(0.5) },
            WallRoughness::roughness_length(1e-3),
        ];
        for wall in walls {
            // what it takes off the speed is what the case says of it, for this law of a smooth wall
            let rough = Rough::of(&wall, 0.01);
            assert!((f64::from(rough.height) / wall.sand_grain_height() / 100.0 - 1.0).abs() < 1e-6);
            for k in (-10..=60).map(|k| 10f64.powf(f64::from(k) / 10.0)) {
                let (less, grows) = rough.less(k);
                assert!((less - wall.delta_b_for(k, INTERCEPT)).abs() < 1e-6, "{wall:?}, {k}: {less}");
                let slope = (rough.less(k * 1.0001).0 - rough.less(k * 0.9999).0) / 2e-4;
                assert!((slope - grows).abs() < 1e-3 || (2.2..4.0).contains(&k), "{wall:?}, {k}: {slope} {grows}");
            }
            // and the friction is found that belongs to a speed: of sand from next to nothing to a cell, or land as rough as
            // the speed is far out
            for (height, yp) in (-40..=4).step_by(4).flat_map(|h| (0..=80).step_by(2).map(move |k| (h, k))) {
                let (height, yp) = (10f64.powf(f64::from(height) / 10.0) as f32, 10f64.powf(f64::from(yp) / 10.0));
                let (rough, y, nu) = (Rough { height, ..rough }, 2.5, 1e-3);
                let up = over(yp, f64::from(height) / y, rough).0;
                let friction = yp * nu / y;
                let got = friction_velocity(up * friction, y, nu, rough);
                assert!((got / friction - 1.0).abs() < 2e-5, "{wall:?} {height} cells high, y+ {yp}: {got} for {friction}");
                // far out it is what the case says less than beside a smooth wall
                let sand = yp * f64::from(height) / y;
                if yp > 100.0 * sand.max(1.0) {
                    let less = law(yp).0 - up;
                    assert!((less - wall.delta_b_for(sand, INTERCEPT)).abs() < 0.12, "{wall:?} {height}, y+ {yp}: {less}");
                }
                // not less than beside a smooth wall (but for a hair where the fluid sticks to it), and the same where the sand
                // is far lower than ν/u_τ
                let smooth = friction_velocity(up * friction, y, nu, Rough::default());
                assert!(smooth < friction * if yp < 10.0 { 1.01 } else { 1.001 }, "{wall:?} {height}, y+ {yp}: {friction}, smooth {smooth}");
                assert!(sand > 0.01 || smooth > friction * 0.999, "{wall:?} {height}, y+ {yp}: {friction}, smooth {smooth}");
            }
        }
        // where the roughness counts in full the viscosity does not: the wind over land, u = u_τ ln(1 + y/z₀)/κ
        let land = Rough::of(&WallRoughness::roughness_length(0.3), 2.0);
        for nu in [1e-7, 1e-6, 1e-5] {
            let u = friction_velocity(0.05, 2.5, nu, land) * (1.0f64 + 2.5 * 2.0 / 0.3).ln() / KAPPA;
            assert!((u / 0.05 - 1.0).abs() < 3e-3, "{nu}: {u}");
        }
    }

    /// A flow of `dims` cells with the viscosity `nu` beside walls round `shape` that take the friction of the law, or none
    /// (`slippery`), and with the velocity `at` and the pressure it needs for that, over ρ c², in each cell to begin with.
    fn beside(shape: impl Shape + 'static, dims: [usize; 3], faces: [[Face; 2]; 3], collision: Collision, nu: f64, slippery: bool, at: impl Fn(V3) -> (V3, f64) + Copy + Send + Sync + 'static) -> Solver {
        let mut s = Solver::with_moving_walls(
            Setup {
                grid: Grid::new(dims, [0.5; 3], 1.0),
                collision,
                faces,
                nu,
                smagorinsky: Some(0.14),
                obstacles: vec![Obstacle { shape: Box::new(shape), measure: true }],
                velocity: Box::new(move |p| at(p).0),
                ramp_steps: 0,
                incompressible: false,
                sponge: None,
                precision: crate::case::Precision::Double,
            },
            &MovingWalls { law: true, ..Default::default() },
        );
        let (lat, g, flags) = (s.lat, s.grid, s.flags.clone());
        s.src.fill_cells(lat.q, |i, cell| {
            if flags[i] == FLUID {
                let (u, p) = at(middle(&g, i));
                cell.iter_mut().enumerate().for_each(|(d, x)| *x = lat.geq64(d, p, 1.0 + p, u, dot(u, u)));
            }
        });
        s.dst = s.src.clone();
        if slippery {
            // (a wall whose links have no area takes nothing)
            s.law.cells.iter_mut().for_each(|c| c.area = [0.0; 6]);
        }
        s
    }

    fn middle(g: &Grid, cell: usize) -> V3 {
        let c = g.coords3(cell);
        g.center(c[0], c[1], c[2])
    }

    fn fluid(s: &Solver) -> Vec<usize> {
        (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).collect()
    }

    /// Flat walls across `n`, one beside the other, with the fluid between them: `open` wide, one every `every` cells.
    #[derive(Clone, Copy)]
    struct Layers {
        n: V3,
        every: f64,
        open: f64,
        at: f64,
    }

    impl Layers {
        fn high(&self, p: V3) -> f64 {
            (dot(self.n, p) - self.at).rem_euclid(self.every)
        }
    }

    impl Shape for Layers {
        fn inside(&self, p: V3) -> bool {
            self.high(p) > self.open
        }
        fn hit(&self, a: V3, b: V3) -> Option<f64> {
            let (h, up) = (self.high(a), dot(self.n, sub(b, a)));
            let t = if up > 0.0 { (self.open - h) / up } else { -h / up };
            (0.0..=1.0).contains(&t).then_some(t)
        }
        fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
            self.hit(a, b)?;
            Some(if dot(self.n, sub(b, a)) > 0.0 { self.n.map(|v| -v) } else { self.n })
        }
        fn bounds(&self) -> (V3, V3) {
            ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3])
        }
    }

    /// Walls across `way`, `open` cells of fluid between them, in a box that they come back to themselves over; and the direction
    /// along them at the angle `toward` from the one that lies across the last axis too.
    fn layers(way: [i32; 3], open: f64, toward: f64) -> (Layers, [usize; 3], V3) {
        // (the least that all of them go up in)
        let long = (1..).find(|l| way.iter().all(|w| *w == 0 || l % w == 0)).expect("a common multiple");
        let len = way.iter().map(|w| f64::from(w * w)).sum::<f64>().sqrt();
        let times = ((open + 3.0) * len / f64::from(long)).ceil() as i32;
        let dims = way.map(|w| if w == 0 { 8 } else { (long * times / w) as usize });
        let n = way.map(|w| f64::from(w) / len);
        let a = cross(n, if n[2] < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] });
        let a = a.map(|x| x / dot(a, a).sqrt());
        let b = cross(n, a);
        let t = std::array::from_fn(|k| toward.cos() * a[k] + toward.sin() * b[k]);
        (Layers { n, every: f64::from(long * times) / len, open, at: 0.317 }, dims, t)
    }

    /// A stream that is even goes on as it is along a wall that takes no friction, however the wall lies in the cells, and
    /// what disturbs it a little stays little.
    #[test]
    fn an_even_stream_goes_on_as_it_is_along_a_wall_at_any_slant() {
        let v = 0.05;
        for (way, toward) in [([1, 2, 0], 0.0), ([1, 1, 0], 1.0), ([1, 3, 0], 0.0), ([1, 1, 1], 0.4), ([1, 1, 2], 1.0), ([1, 2, 3], 0.0)] {
            let (walls, dims, t) = layers(way, 7.0, toward);
            for collision in [Collision::Trt, Collision::Cumulant] {
                // (a push of a thousandth of the speed, another one in each cell)
                let push = move |p: V3| -> V3 { std::array::from_fn(|a| 1e-3 * v * (p[0] * 12.9898 + p[1] * 78.233 + p[2] * 37.719 + a as f64 * 2.1).sin()) };
                let mut s = beside(walls, dims, [[Face::Periodic; 2]; 3], collision, 1e-5, true, move |p| (add(t.map(|t| v * t), push(p)), 0.0));
                (0..300).for_each(|_| s.step());
                let u: Vec<V3> = fluid(&s).into_iter().map(|i| s.moments64(i).1.map(|u| u / v)).collect();
                let count = u.len() as f64;
                let mean = u.iter().fold([0.0; 3], |m, u| add(m, u.map(|x| x / count)));
                let uneven = (u.iter().map(|u| dot(sub(*u, mean), sub(*u, mean))).sum::<f64>() / count).sqrt();
                assert!((dot(mean, t) - 1.0).abs() < 1e-3 && uneven < 5e-3, "{way:?} {collision:?}: {mean:?} along {t:?}, uneven {uneven:.1e}");
            }
        }
    }

    /// What the fluid loses along walls at a slant is what the walls take, by the force on them.
    #[test]
    fn the_walls_take_what_the_fluid_loses() {
        let v = 0.05;
        for (way, toward) in [([0, 0, 1], 0.3), ([1, 2, 0], 0.7), ([1, 2, 3], 0.0)] {
            let (walls, dims, t) = layers(way, 7.0, toward);
            for collision in [Collision::Trt, Collision::Cumulant] {
                let swirl = move |p: V3| (add(t.map(|t| v * t), [0.0, 0.2 * v * (p[0] * 0.8).sin(), 0.2 * v * (p[1] * 0.6).cos()]), 0.0);
                let mut s = beside(walls, dims, [[Face::Periodic; 2]; 3], collision, 1e-6, false, swirl);
                let all = |s: &Solver| fluid(s).into_iter().fold([0.0; 3], |m, i| { let (rho, u) = s.moments64(i); add(m, u.map(|u| rho * u)) });
                let mut was = all(&s);
                let mut taken = 0.0;
                for step in 0..40 {
                    s.step();
                    let now = all(&s);
                    let lost = sub(was, now);
                    let off = sub(lost, s.force);
                    // (the pressure on the walls is a thousand times the friction)
                    assert!(dot(off, off).sqrt() < 1e-9 * dot(now, now).sqrt(), "{way:?} {collision:?} step {step}: {lost:?} {:?}", s.force);
                    taken += dot(lost, t);
                    was = now;
                }
                assert!(taken > 0.0, "{way:?} {collision:?}: {taken}");
            }
        }
    }

    /// An ellipsoid about `middle` with the half axes `axes`, each along a row of `turn`, or all the space outside it (`hollow`).
    #[derive(Clone, Copy)]
    struct Ellipsoid {
        middle: V3,
        axes: V3,
        turn: [V3; 3],
        hollow: bool,
    }

    impl Ellipsoid {
        /// In a frame where it is a ball of radius one.
        fn own(&self, v: V3) -> V3 {
            std::array::from_fn(|a| dot(self.turn[a], v) / self.axes[a])
        }
    }

    impl Shape for Ellipsoid {
        fn inside(&self, p: V3) -> bool {
            let y = self.own(sub(p, self.middle));
            (dot(y, y) > 1.0) == self.hollow
        }
        fn hit(&self, a: V3, b: V3) -> Option<f64> {
            let (y, e) = (self.own(sub(a, self.middle)), self.own(sub(b, a)));
            let (qa, qb, qc) = (dot(e, e), dot(y, e), dot(y, y) - 1.0);
            let way = (qb * qb - qa * qc).max(0.0).sqrt();
            let t = (-qb + if self.hollow { way } else { -way }) / qa;
            (0.0..=1.0).contains(&t).then_some(t)
        }
        fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
            let t = self.hit(a, b)?;
            let y = self.own(sub(add(a, sub(b, a).map(|v| t * v)), self.middle));
            let n: V3 = std::array::from_fn(|k| (0..3).map(|a| self.turn[a][k] * y[a] / self.axes[a]).sum());
            Some(n.map(|v| v / dot(n, n).sqrt()))
        }
        fn bounds(&self) -> (V3, V3) {
            ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3])
        }
    }

    /// A flow that goes round in a closed shape whose wall takes no friction goes on: it loses less than half of what the law
    /// would take, and never gains.
    #[test]
    fn a_swirl_goes_on_in_a_closed_shape_and_never_gains() {
        let v = 0.05;
        let ((sz, cz), (sx, cx)) = (0.5f64.sin_cos(), 0.4f64.sin_cos());
        let turn = [[cz, sz, 0.0], [-sz * cx, cz * cx, sx], [sz * sx, -cz * sx, cx]];
        let [a, b, _] = [7.0, 9.0, 5.5];
        let shape = Ellipsoid { middle: [11.17, 10.69, 8.23], axes: [7.0, 9.0, 5.5], turn, hollow: true };
        let k = v / f64::sqrt(a * b);
        // each section across the third axis turns as one, so the pressure goes by the square of the distance from it
        let at = move |p: V3| -> (V3, f64) {
            let x = sub(p, shape.middle);
            let x = turn.map(|t| dot(t, x));
            let u = [-a / b * x[1] * k, b / a * x[0] * k, 0.0];
            (std::array::from_fn(|c| (0..3).map(|a| turn[a][c] * u[a]).sum()), 1.5 * k * k * (x[0] * x[0] + x[1] * x[1] - 0.2 * (a * a + b * b)))
        };
        for collision in [Collision::Trt, Collision::Cumulant] {
            let mut s = beside(shape, [22, 22, 17], [[Face::Wall; 2]; 3], collision, 1e-5, true, at);
            let cells = fluid(&s);
            let energy = |s: &Solver| cells.iter().map(|&i| { let u = s.moments64(i).1; dot(u, u) }).sum::<f64>();
            let first = energy(&s);
            let mut was = first;
            for look in 0..5 {
                (0..80).for_each(|_| s.step());
                let now = energy(&s);
                assert!(now < was * (1.0 + 1e-6), "{collision:?}, look {look}: {:.5} after {:.5}", now / first, was / first);
                was = now;
            }
            // (a friction of 0.002 ρ v² over the wall would take 0.05 of it)
            assert!(was > 0.95 * first, "{collision:?}: {:.4}", was / first);
        }
    }

    /// A stream without friction goes round a ball nearly as it would without viscosity: it speeds up on its way to the
    /// widest place, and beyond that the pressure slows it down again, so that there is next to no drag.
    #[test]
    fn a_stream_goes_round_a_ball_that_takes_no_friction() {
        let (v, r) = (0.05, 6.0);
        let dims = [36, 30, 30];
        let ball = Ellipsoid { middle: [15.17, 14.79, 14.69], axes: [r; 3], turn: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], hollow: false };
        // a source and a sink in one place, in an even stream
        let at = move |p: V3| -> (V3, f64) {
            let x = sub(p, ball.middle);
            let d = dot(x, x).sqrt().max(0.5 * r);
            let m = 0.5 * (r / d).powi(3);
            let along = 3.0 * m * x[0] / (d * d);
            let u = [v * (1.0 + m - along * x[0]), -v * along * x[1], -v * along * x[2]];
            (u, 1.5 * (v * v - dot(u, u)))
        };
        for collision in [Collision::Trt, Collision::Cumulant] {
            let mut s = beside(ball, dims, [[Face::Velocity; 2]; 3], collision, 1e-5, true, at);
            // (in the time that the stream takes to go two radii)
            let steps = (2.0 * r / v) as usize;
            let mut drag = 0.0;
            for k in 0..steps {
                s.step();
                if 2 * k >= steps {
                    drag += s.force[0] / (steps - steps / 2) as f64 / (0.5 * v * v * std::f64::consts::PI * r * r);
                }
            }
            // the speed over the front of the ball and at its widest, of what it should be there
            let (mut has, mut all) = (0.0, 0.0);
            for c in &s.law.cells {
                let x = sub(middle(&s.grid, c.cell as usize), ball.middle);
                if x[0] < 0.2 * r {
                    let was = at(middle(&s.grid, c.cell as usize)).0;
                    has += dot(s.moments64(c.cell as usize).1, was);
                    all += dot(was, was);
                }
            }
            // (the turbulence model holds on to it a little, as the stream round a bubble has friction inside)
            assert!(drag.abs() < 0.08 && (has / all - 1.0).abs() < 0.06, "{collision:?}: drag coefficient {drag:.3}, speed {:.3}", has / all);
        }
    }

    /// The four sides of a box whose edges lie right on the links between the cells are alike, whichever triangle each edge
    /// belongs to, however the box is turned and whatever the last digits of its corners are.
    #[test]
    fn the_sides_of_a_box_are_alike() {
        let dims = [14, 14, 9];
        // turned by quarters as a part is, so that what was 3 can be 3 less a last digit
        let turned = |[side, top]: [f64; 2], ground: Face, quarters: usize| {
            let (sin, cos) = (quarters as f64 * std::f64::consts::FRAC_PI_2).sin_cos();
            let corner = |k: usize| {
                let [x, y] = [0, 1].map(|a| if k >> a & 1 == 0 { -0.5 * side } else { 0.5 * side });
                // (a wall lies half a cell inside its layer)
                let foot = if ground == Face::Wall { 1.0 } else { 0.0 };
                [7.0 + cos * x - sin * y, 7.0 + sin * x + cos * y, if k >> 2 & 1 == 0 { foot } else { top }]
            };
            let sides = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
            crate::geometry::TriMesh::new(sides.iter().flat_map(|[a, b, c, d]| [[*a, *c, *b], [*a, *d, *c]]).map(|t| t.map(corner)).collect())
        };
        let same = |a: f32, b: f32| (a - b).abs() < 1e-5;
        let near = |a: f32, b: f32| (a - b).abs() <= 1e-4 * b;
        // how wide and high: the edges half a cell from the middles of the cells, three quarters and one
        let sizes = [[6.0, 5.0], [5.5, 4.75], [6.5, 5.25]].into_iter().flat_map(|s| [(s, Face::Wall), (s, Face::Symmetry)]);
        let flows = [(Collision::Trt, 0.0), (Collision::Cumulant, 0.0), (Collision::Trt, 0.05), (Collision::Cumulant, 0.05)];
        for ((size, ground), (collision, stream)) in sizes.flat_map(|s| flows.map(|f| (s, f))) {
            let faces = [[Face::Symmetry; 2], [Face::Symmetry; 2], [ground, Face::Symmetry]];
            let round = |quarters| beside(turned(size, ground, quarters), dims, faces, collision, 1e-5, false, move |_| ([stream, 0.0, 0.0], 0.0));
            let s = round(0);
            for quarters in 1..4 {
                let o = round(quarters);
                assert_eq!(o.law.cells.len(), s.law.cells.len(), "{collision:?}, {size:?} on {ground:?} turned by {quarters} quarters");
                assert!(near(o.law.levels, s.law.levels), "{collision:?}, {size:?} on {ground:?} turned by {quarters} quarters: {} and {}", o.law.levels, s.law.levels);
                for (o, c) in o.law.cells.iter().zip(&s.law.cells) {
                    let alike = o.cell == c.cell && (0..3).all(|k| same(o.normal[k], c.normal[k])) && (0..6).all(|k| same(o.area[k], c.area[k])) && same(o.y, c.y) && near(o.slow, c.slow);
                    assert!(alike, "{collision:?}, {size:?} on {ground:?} turned by {quarters} quarters, at {:?}: {o:?} and not {c:?}", s.grid.coords3(c.cell as usize));
                }
            }
            let at = |p: [usize; 3]| s.law.cells.iter().find(|c| s.grid.coords3(c.cell as usize) == p);
            let mut round = 0;
            for c in &s.law.cells {
                let [x, y, z] = s.grid.coords3(c.cell as usize);
                // the same place on the next side, where no stream makes one of them the front, and on the other half of this one
                let [a, b, up] = c.normal;
                let next = (stream == 0.0).then_some(([13 - y, x, z], [-b, a, up]));
                for (p, n) in next.into_iter().chain([([x, 13 - y, z], [a, -b, up])]) {
                    let o = at(p).unwrap_or_else(|| panic!("{collision:?}: the law is at {:?} and not at {p:?}", [x, y, z]));
                    assert!((0..3).all(|k| same(o.normal[k], n[k])) && same(o.y, c.y) && same(o.area[0] + o.area[1], c.area[0] + c.area[1]) && same(o.area[2], c.area[2]), "{collision:?} at {:?}: {c:?} and {o:?}", [x, y, z]);
                }
                round += usize::from(z == 3);
            }
            // (at half its height: six cells along each side, and one round each edge)
            assert_eq!(round, 28, "{collision:?}, {size:?}");
            // the stream leaves an edge along the face that it came by, the front or a side, and one that lies along it is both faces'
            let half = 0.5f32.sqrt();
            let edges = [([3, 3, 3], [-1.0, 0.0, 0.0]), ([3, 6, 5], [-1.0, 0.0, 0.0]), ([10, 3, 3], [0.0, -1.0, 0.0]), ([10, 6, 5], [0.0, 0.0, 1.0]), ([6, 3, 5], [0.0, -half, half])];
            for (p, n) in edges.into_iter().filter(|_| stream > 0.0) {
                let has = at(p).unwrap_or_else(|| panic!("{collision:?}, {size:?}: the law is not at {p:?}")).normal;
                assert!((0..3).all(|k| (has[k] - n[k]).abs() < 1e-5), "{collision:?}, {size:?} at {p:?}: {has:?} and not {n:?}");
            }
        }
    }

    /// The wall at a sharp edge lies as the face that the stream came by. In a box of finer cells that has moved, once or more, it
    /// does so too: all its walls are those of a box that was there from the start.
    #[test]
    fn walls_at_sharp_edges_lie_as_before_in_a_box_that_has_moved() {
        use crate::geometry::Cuboid;
        use crate::refine::{Refined, Region};
        let (lo, hi) = ([8.1, 5.8, 5.7], [12.6, 10.3, 10.1]);
        let first = Region { lo: [5, 3, 3], hi: [16, 13, 13] };
        let second = Region { lo: [6, 4, 3], hi: [22, 13, 14] };
        let with = |region: Region| {
            let stream = |_| [0.03, 0.0, 0.0];
            let base = Setup {
                grid: Grid::new([28, 16, 16], [0.5; 3], 1.0),
                collision: Collision::Trt,
                faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]],
                nu: 1e-6,
                smagorinsky: Some(0.14),
                obstacles: vec![Obstacle { shape: Box::new(Cuboid { lo, hi }), measure: true }],
                velocity: Box::new(stream),
                ramp_steps: 0,
                incompressible: false,
                sponge: None,
                precision: crate::case::Precision::Double,
            };
            Refined::with_moving_walls(base, &[region], || Box::new(stream), &MovingWalls { law: true, ..Default::default() }).unwrap()
        };
        let mut moves = with(first);
        for region in [second, first] {
            moves.apply_regrid(&[region]).unwrap();
            let stays = with(region);
            let [has, had] = [&moves, &stays].map(|r| &r.levels[1].solver.law);
            let other = has.cells.iter().zip(&had.cells).find(|(a, b)| a != b);
            assert!(other.is_none() && has.cells.len() == had.cells.len(), "{region:?}: {other:?}");
            assert!((&has.links, &has.own, &has.near, &has.parts) == (&had.links, &had.own, &had.near, &had.parts), "{region:?}: their links or openings differ");
            // over the edges of its roof: the front goes on before it, and the roof behind it
            let over = |x: std::ops::Range<f64>| {
                let at = |c: &&LawCell| {
                    let p = middle(&moves.levels[1].solver.grid, c.cell as usize);
                    x.contains(&p[0]) && p[1] > lo[1] && p[1] < hi[1] && p[2] > hi[2]
                };
                has.cells.iter().filter(at).map(|c| c.normal).collect::<Vec<_>>()
            };
            let (front, back) = (over(0.0..lo[0]), over(hi[0]..28.0));
            assert!(front.len() > 6 && front.iter().all(|n| *n == [-1.0, 0.0, 0.0]), "{region:?}: {front:?}");
            assert!(back.len() > 6 && back.iter().all(|n| *n == [0.0, 0.0, 1.0]), "{region:?}: {back:?}");
        }
    }

    /// Boxes of finer cells that move over a floor go on with what that slides with beside them. Beside their new cells it slides
    /// as beside the ones around, or the shear there would be that over a floor that holds the fluid.
    #[test]
    fn a_floor_slides_on_under_boxes_that_move() {
        use crate::refine::{Refined, Region};
        let stream = |_| [0.04, 0.0, 0.0];
        let base = Setup {
            grid: Grid::new([24, 14, 12], [0.5; 3], 1.0),
            collision: Collision::Trt,
            faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]],
            nu: 1e-6,
            smagorinsky: Some(0.14),
            obstacles: vec![],
            velocity: Box::new(stream),
            ramp_steps: 0,
            incompressible: false,
            sponge: None,
            precision: crate::case::Precision::Double,
        };
        let boxes = [Region { lo: [4, 3, 1], hi: [14, 11, 8] }, Region { lo: [4, 4, 1], hi: [14, 12, 8] }];
        let mut r = Refined::with_moving_walls(base, &boxes, || Box::new(stream), &MovingWalls { law: true, ..Default::default() }).unwrap();
        for _ in 0..6 {
            r.step();
        }
        // what the floor slides with beside each cell of a level, by where that is in eighths of the coarsest cells
        let slides = |r: &Refined, l: usize| -> std::collections::HashMap<[i64; 3], V3> {
            let s = &r.levels[l].solver;
            s.sliding_sides().map(|(i, slide)| (middle(&s.grid, i).map(|x| (8.0 * x).round() as i64), slide)).collect()
        };
        let before = [0, 1, 2].map(|l| slides(&r, l));
        r.apply_regrid(&[Region { lo: [6, 3, 1], hi: [18, 11, 8] }, Region { lo: [8, 4, 1], hi: [20, 12, 8] }]).unwrap();
        let after = [0, 1, 2].map(|l| slides(&r, l));
        assert_eq!(before[0], after[0]);
        for l in 1..3 {
            let (size, mut kept, mut new) = (8 >> l, 0, 0);
            for (x, slide) in &after[l] {
                // the middle of the cell around it, which is twice its size
                let around = x.map(|x| x.div_euclid(2 * size) * 2 * size + size);
                let (seen, count) = if before[l].contains_key(x) { (&before[l][x], &mut kept) } else { (&after[l - 1][&around], &mut new) };
                assert_eq!(slide, seen, "level {l}, beside the cell at {x:?}");
                // the floor goes along with most of the stream
                assert!((0.02..0.05).contains(&slide[0]), "level {l}, beside the cell at {x:?}: {slide:?}");
                *count += 1;
            }
            assert!(kept > 50 && new > 50, "level {l}: {kept} kept, {new} new");
        }
    }

    /// The links to a wall at any slant have its area between them, for the friction in each direction along it.
    #[test]
    fn the_links_have_the_area_of_the_wall_between_them() {
        use crate::geometry::HalfSpace;
        use crate::solver::{Collision, MovingWalls, Setup};
        // z = a x + b y, which comes back to the same place in the cells after the steps `each` in x and y
        for ([a, b], each) in [([0.0, 0.0], [1, 1]), ([0.4, 0.0], [5, 1]), ([1.0, 0.0], [1, 1]), ([0.5, 0.5], [2, 2]), ([-0.25, 0.75], [4, 4])] {
            let len = (1.0f64 + a * a + b * b).sqrt();
            let n = [a / len, b / len, -1.0 / len];
            for collision in [Collision::Trt, Collision::Cumulant] {
                let s = Solver::with_moving_walls(
                    Setup {
                        grid: Grid::new([12, 12, 30], [0.5, 0.5, 0.5 - 15.23], 1.0),
                        collision,
                        faces: [[Face::Velocity; 2], [Face::Velocity; 2], [Face::Velocity; 2]],
                        nu: 1e-4,
                        smagorinsky: None,
                        obstacles: vec![Obstacle { shape: Box::new(HalfSpace { n, d: 0.0 }), measure: true }],
                        velocity: Box::new(|_| [0.0; 3]),
                        ramp_steps: 0,
                        incompressible: false,
                        sponge: None,
                        precision: crate::case::Precision::Double,
                    },
                    &MovingWalls { law: true, ..Default::default() },
                );
                let mut all = [0.0; 6];
                for c in &s.law.cells {
                    let p = s.grid.coords3(c.cell as usize);
                    if (0..2).all(|k| (4..4 + each[k]).contains(&p[k])) {
                        all.iter_mut().zip(c.area).for_each(|(s, a)| *s += a);
                    }
                }
                let area = len * (each[0] * each[1]) as f64;
                for t in [[1.0, 0.0, a], [0.0, 1.0, b], [1.0, -2.0, a - 2.0 * b]] {
                    let t = t.map(|v| v / dot(t, t).sqrt());
                    let got = [t, cross(n, t)].map(|s| dot(s, times(&all, t)));
                    assert!((got[0] - area).abs() < 1e-5 * area && got[1].abs() < 1e-5 * area, "{collision:?}, z = {a} x + {b} y: {got:?} for {area}");
                }
            }
        }
    }
}
