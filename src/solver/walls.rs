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

use super::{Face, Obstacle, NO_OWNER};
use crate::geometry::{add, along, cross, dot, sub, V3};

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

/// The walls of a run that move. The others stand still.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MovingWalls {
    /// The no-slip sides of the domain: `sides[axis][0 = min side, 1 = max side]`.
    pub sides: [[Option<Motion>; 2]; 3],
    /// Of several that hold for a surface, the last counts.
    pub surfaces: Vec<MovingSurface>,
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

/// The velocity of the wall on each of the wall links of one fluid cell.
///
/// A link that its obstacle places on no surface takes the first of the cell's others to the same obstacle that is on one,
/// as the forces per surface do.
pub(super) fn velocities(walls: &MovingWalls, faces: &[[Face; 2]; 3], dims: [usize; 3], obstacles: &[Obstacle], links: &[WallLink]) -> Vec<V3> {
    let surface = |l: &WallLink| (l.owner != NO_OWNER && walls.moves(l.owner as usize)).then(|| obstacles[l.owner as usize].shape.hit_surface(l.from, l.to)).flatten();
    let on: Vec<Option<u32>> = links.iter().map(surface).collect();
    let near = |l: &WallLink| links.iter().zip(&on).find_map(|(o, s)| s.filter(|_| o.owner == l.owner));
    links
        .iter()
        .zip(&on)
        .map(|(l, on)| {
            let x = along(l.from, l.to, l.t);
            if l.owner == NO_OWNER {
                return walls.edge(faces, dims, l.nb, x);
            }
            let k = l.owner as usize;
            let Some(motion) = walls.of(k, on.or_else(|| near(l))) else { return [0.0; 3] };
            let u = motion.at(x);
            match obstacles[k].shape.hit_normal(l.from, l.to) {
                Some(n) => sub(u, n.map(|v| v * dot(u, n))),
                None => u,
            }
        })
        .collect()
}
