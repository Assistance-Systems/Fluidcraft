// SPDX-License-Identifier: AGPL-3.0-or-later
//! Walls that move: the velocity of the wall where a link meets it.
//!
//! The ground under a car, the lid of a cavity, a wheel and a shaft slide along themselves and take the fluid with them. A
//! population that bounces back from such a wall gains `6 w c·u_w`, where c is the direction it leaves in and u_w the
//! velocity of the wall where the link crosses it (Ladd 1994). Where the wall is further along the link than half of it, the
//! interpolation of Bouzidi, Firdaouss & Lallemand (2001) takes a share 1/(2q) of what bounces back, and of this.
//!
//! Only the part of a velocity along the wall counts. A wall that moved through the fluid would leave cells behind that
//! this grid has no fluid for, so the part across it is dropped, as the finite-volume solver does.
//!
//! * A. J. C. Ladd (1994), Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1.
//!   *J. Fluid Mech.* 271, 285–309.
//! * M. Bouzidi, M. Firdaouss & P. Lallemand (2001), Momentum transfer of a Boltzmann-lattice fluid with boundaries.
//!   *Phys. Fluids* 13, 3452–3459.

use super::mirrors::Mirrors;
use super::{Face, Lat, Obstacle, NO_OWNER};
use crate::geometry::{add, along, cross, dot, sub, V3};
use fluidcraft_case::roughness::WallRoughness;

/// How a wall moves, as a rigid body does: `slide` everywhere, and round the axis through `about` (m) as `turn` says. In
/// the solver's lattice units of velocity.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Motion {
    pub slide: V3,
    /// Along the axis, right-handed: the speed one metre from it.
    pub turn: V3,
    pub about: V3,
}

impl Motion {
    /// The velocity at the point `x`.
    pub fn at(&self, x: V3) -> V3 {
        add(self.slide, cross(self.turn, sub(x, self.about)))
    }

    /// The velocity at the point `x` of a wall across the axis `axis`, along it.
    pub(crate) fn along(&self, axis: usize, x: V3) -> V3 {
        let mut u = self.at(x);
        u[axis] = 0.0;
        u
    }

    /// How that changes over a way `step` along each axis: `[a][b]` of its part along the axis a, over a way along b.
    pub(crate) fn changes(&self, axis: usize, step: f64) -> [[f64; 3]; 3] {
        let over = [0, 1, 2].map(|b| cross(self.turn, std::array::from_fn(|k| if k == b { step } else { 0.0 })));
        std::array::from_fn(|a| std::array::from_fn(|b| if a == axis || b == axis { 0.0 } else { over[b][a] }))
    }

    /// The same motion with every speed `by` times as large.
    pub fn scaled(&self, by: f64) -> Motion {
        Motion { slide: self.slide.map(|v| v * by), turn: self.turn.map(|v| v * by), about: self.about }
    }
}

/// A surface of an obstacle that moves.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MovingSurface {
    /// Which of the setup's obstacles.
    pub obstacle: usize,
    /// Which of its named surfaces ([`Shape::surface_names`]); `None`: all of it.
    ///
    /// [`Shape::surface_names`]: crate::geometry::Shape::surface_names
    pub surface: Option<u32>,
    pub motion: Motion,
}

/// A surface of an obstacle that is rough.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RoughSurface {
    /// As in [`MovingSurface`].
    pub obstacle: usize,
    pub surface: Option<u32>,
    pub roughness: WallRoughness,
}

/// The walls of a run that move, or are rough. The others stand still, and are smooth.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MovingWalls {
    /// The no-slip sides of the domain: `sides[axis][0 = min side, 1 = max side]`.
    pub sides: [[Option<Motion>; 2]; 3],
    /// Of several that hold for a surface, the last counts.
    pub surfaces: Vec<MovingSurface>,
    /// Whether every wall takes the friction of the law of the wall where the cells are too large to see its layer
    /// (wall_law.rs).
    pub law: bool,
    /// How rough the no-slip sides of the domain are, as in `sides`. That is felt through the law of the wall: walls that hold
    /// the fluid are smooth.
    pub rough_sides: [[Option<WallRoughness>; 2]; 3],
    /// Of several that hold for a surface, the last counts.
    pub rough: Vec<RoughSurface>,
}

impl MovingWalls {
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty() && self.sides.iter().flatten().all(Option::is_none)
    }

    /// The velocity of side `side` of axis `axis` at the point `x` of it; `None`: it stands still.
    pub(crate) fn side(&self, axis: usize, side: usize, x: V3) -> Option<V3> {
        self.sides[axis][side].map(|m| m.along(axis, x))
    }

    /// The velocity of the domain's own walls at the point `x` where a link to the cell `nb` of their layers crosses them.
    /// A link into an edge crosses two of them there, or three, and those that move count: between a lid and a wall at
    /// rest, what the lid gives the fluid on one link it takes back on the other, and none is lost.
    fn edge(&self, faces: &[[Face; 2]; 3], dims: [usize; 3], nb: [usize; 3], x: V3) -> V3 {
        let (mut sum, mut n) = ([0.0; 3], 0.0);
        for a in 0..3 {
            for s in 0..2 {
                if faces[a][s] == Face::Wall && nb[a] == if s == 0 { 0 } else { dims[a] - 1 } {
                    if let Some(u) = self.side(a, s, x) {
                        sum = add(sum, u);
                        n += 1.0;
                    }
                }
            }
        }
        if n > 1.0 { sum.map(|v| v / n) } else { sum }
    }

    /// How the surface `surface` of obstacle `k` moves.
    fn of(&self, k: usize, surface: Option<u32>) -> Option<Motion> {
        self.surfaces.iter().rev().find(|m| m.obstacle == k && (m.surface.is_none() || m.surface == surface)).map(|m| m.motion)
    }

    /// Whether anything of obstacle `k` moves.
    fn moves(&self, k: usize) -> bool {
        self.surfaces.iter().any(|m| m.obstacle == k)
    }

    /// How rough the domain's own walls are that a link to the cell `nb` of their layers meets: into an edge, the first that is.
    fn rough_edge(&self, faces: &[[Face; 2]; 3], dims: [usize; 3], nb: [usize; 3]) -> Option<WallRoughness> {
        let met = |a: usize, s: usize| faces[a][s] == Face::Wall && nb[a] == if s == 0 { 0 } else { dims[a] - 1 };
        (0..3).flat_map(|a| [(a, 0), (a, 1)]).find_map(|(a, s)| self.rough_sides[a][s].filter(|_| met(a, s)))
    }

    /// How rough the surface `surface` of obstacle `k` is.
    fn rough_of(&self, k: usize, surface: Option<u32>) -> Option<WallRoughness> {
        self.rough.iter().rev().find(|r| r.obstacle == k && (r.surface.is_none() || r.surface == surface)).map(|r| r.roughness)
    }
}

/// A link of a fluid cell to a wall.
pub(super) struct WallLink {
    /// The incoming direction the wall's velocity is kept under.
    pub i: usize,
    /// The ends of the link, and how far along it the wall is.
    pub from: V3,
    pub to: V3,
    pub t: f64,
    /// The cell in the wall, and the obstacle that owns it ([`NO_OWNER`]: the domain's own wall).
    pub nb: [usize; 3],
    pub owner: u16,
}

/// The surface that each of the wall links of one fluid cell meets, of the obstacles for which `asks` says that it matters.
///
/// A link that its obstacle places on no surface takes the first of the cell's others to the same obstacle that is on one,
/// as the forces per surface do.
fn surfaces(asks: impl Fn(usize) -> bool, obstacles: &[Obstacle], mirrors: &Mirrors, links: &[WallLink]) -> Vec<Option<u32>> {
    let surface = |l: &WallLink| (l.owner != NO_OWNER && asks(l.owner as usize)).then(|| mirrors.hit_surface(&*obstacles[l.owner as usize].shape, l.from, l.to)).flatten();
    let on: Vec<Option<u32>> = links.iter().map(surface).collect();
    let near = |l: &WallLink| links.iter().zip(&on).find_map(|(o, s)| s.filter(|_| o.owner == l.owner));
    links.iter().zip(&on).map(|(l, on)| on.or_else(|| near(l))).collect()
}

/// How rough the wall is beside one fluid cell with the wall links `links`: as rough as what most of them meet, each counted
/// by `weight` of its direction.
pub(super) fn roughness(walls: &MovingWalls, faces: &[[Face; 2]; 3], dims: [usize; 3], obstacles: &[Obstacle], mirrors: &Mirrors, links: &[WallLink], weight: impl Fn(usize) -> f64) -> Option<WallRoughness> {
    if walls.rough.is_empty() && walls.rough_sides.iter().flatten().all(Option::is_none) {
        return None;
    }
    let mut all: Vec<(Option<WallRoughness>, f64)> = vec![];
    for (l, on) in links.iter().zip(surfaces(|k| walls.rough.iter().any(|r| r.obstacle == k), obstacles, mirrors, links)) {
        let is = if l.owner == NO_OWNER { walls.rough_edge(faces, dims, l.nb) } else { walls.rough_of(l.owner as usize, on) };
        match all.iter_mut().find(|(r, _)| *r == is) {
            Some((_, w)) => *w += weight(l.i),
            None => all.push((is, weight(l.i))),
        }
    }
    all.into_iter().max_by(|a, b| a.1.total_cmp(&b.1)).and_then(|(r, _)| r)
}

/// How far the walls of a slot one cell wide are from the cell in it, at the least, in links.
const SLOT: f32 = 0.6;

/// Keep the fluid in a slot one cell wide from going to and fro across it: at each step both walls turn it round, and with
/// next to no viscosity nothing ends that. In the wedge where a wheel stands on the ground it grew without end. Walls a
/// little further off, at [`SLOT`], turn round less than all of it: a third of it is gone at each step.
///
/// `closed(i)`: a wall ends the link `i` of the cell; `q`: how far off it is, in links.
pub(super) fn settle_slots(lat: &Lat, closed: impl Fn(usize) -> bool, q: &mut [f32]) {
    let shut: Vec<bool> = (0..lat.q).map(|i| i > 0 && closed(i)).collect();
    let both = |i: usize| shut[i] && shut[lat.opp[i]];
    for axis in 0..3 {
        if (1..lat.q).any(|i| lat.c[i][axis] != 0 && lat.c[i].iter().filter(|c| **c != 0).count() == 1 && both(i)) {
            (1..lat.q).filter(|&i| lat.c[i][axis] != 0 && both(i)).for_each(|i| q[i] = q[i].max(SLOT));
        }
    }
}

/// The velocity of the wall on each of the wall links of one fluid cell.
pub(super) fn velocities(walls: &MovingWalls, faces: &[[Face; 2]; 3], dims: [usize; 3], obstacles: &[Obstacle], mirrors: &Mirrors, links: &[WallLink]) -> Vec<V3> {
    links
        .iter()
        .zip(surfaces(|k| walls.moves(k), obstacles, mirrors, links))
        .map(|(l, on)| {
            let x = along(l.from, l.to, l.t);
            if l.owner == NO_OWNER {
                return walls.edge(faces, dims, l.nb, x);
            }
            let k = l.owner as usize;
            let Some(motion) = walls.of(k, on) else { return [0.0; 3] };
            // (the image of a wall goes as that does, turned round)
            let (at, turned) = mirrors.folded(x);
            let u = motion.at(at);
            let u = std::array::from_fn(|a| if turned[a] { -u[a] } else { u[a] });
            match mirrors.hit_normal(&*obstacles[k].shape, l.from, l.to) {
                Some(n) => sub(u, n.map(|v| v * dot(u, n))),
                None => u,
            }
        })
        .collect()
}
