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
//! Fluid that comes out of a wall, as out of the mouth of a stack, or goes into it, does so along the links that meet it there:
//! each brings as much as the part of the wall that it has, 6 w |c·n| of a cell's face. So all that comes in is what was asked
//! for, wherever on the links the wall lies.
//!
//! * A. J. C. Ladd (1994), Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1.
//!   *J. Fluid Mech.* 271, 285–309.
//! * M. Bouzidi, M. Firdaouss & P. Lallemand (2001), Momentum transfer of a Boltzmann-lattice fluid with boundaries.
//!   *Phys. Fluids* 13, 3452–3459.

use super::mirrors::Mirrors;
use super::{Face, Lat, Obstacle, Solver, NO_OWNER};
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

/// A surface of an obstacle that fluid comes out of, or goes into: it is no wall then, and has no force.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mouth {
    /// As in [`MovingSurface`].
    pub obstacle: usize,
    pub surface: Option<u32>,
    /// How much comes out: the speed that it has through the whole of the surface, in lattice units, times its area, m². Less
    /// than nothing goes in ([`Drawn`]).
    pub flow: f64,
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
    /// Of several that hold for a surface, the last counts.
    pub mouths: Vec<Mouth>,
}

impl MovingWalls {
    /// Whether all of them stand still, and none lets anything through.
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty() && self.mouths.is_empty() && self.sides.iter().flatten().all(Option::is_none)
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

/// What one of the wall links of a fluid cell has of a mouth.
pub(super) struct Blow {
    /// The population that comes back along the link.
    pub i: usize,
    /// Which of the mouths, in the order they were given.
    pub mouth: usize,
    surface: Option<u32>,
    /// How much of the surface it has, faces of a cell, and how much where no cell has any of it straight before it.
    area: f64,
    slants: f64,
    /// The unit normal of the surface there, into the fluid. (Of the surface itself, where the link meets its image in a mirror.)
    normal: V3,
}

/// What each of the wall links of one fluid cell has of the mouths of `walls`; `weight` is that of its direction, `dx` the size of
/// a cell.
pub(super) fn mouths(walls: &MovingWalls, obstacles: &[Obstacle], mirrors: &Mirrors, dx: f64, links: &[WallLink], weight: impl Fn(usize) -> f64) -> Vec<Blow> {
    if walls.mouths.is_empty() {
        return vec![];
    }
    let on = surfaces(|k| walls.mouths.iter().any(|m| m.obstacle == k), obstacles, mirrors, links);
    // (each with how much of the mouth is straight before the cell along it)
    let has = |(l, surface): (&WallLink, Option<u32>)| {
        let from = |m: &Mouth| l.owner != NO_OWNER && m.obstacle == l.owner as usize && (m.surface.is_none() || m.surface == surface);
        let mouth = walls.mouths.iter().rposition(from)?;
        let way = sub(l.from, l.to);
        let long = dot(way, way).sqrt();
        let (n, turned) = mirrors.meets(&*obstacles[l.owner as usize].shape, l.from, l.to).unwrap_or((way.map(|v| v / long), [false; 3]));
        let along = dot(n, way);
        let steep = along.abs() / dx;
        let straight = if long < 1.2 * dx { steep } else { 0.0 };
        Some((Blow { i: l.i, mouth, surface, area: 0.0, slants: 6.0 * weight(l.i) * steep, normal: std::array::from_fn(|a| if turned[a] { -n[a] } else { n[a] } * along.signum()) }, straight))
    };
    let mut all: Vec<(Blow, f64)> = links.iter().zip(on).filter_map(has).collect();
    // The links of a wall have its area between them, since 6 w c c over all directions is the unit matrix, and so do the three
    // along the axes alone. At the edge of a mouth some of the slanting ones go past the wall, so those three say how much of the
    // mouth a cell has before it, and the others share that.
    let of = |all: &[(Blow, f64)], m: usize| all.iter().filter(|b| b.0.mouth == m).fold([0.0; 2], |sum, b| [sum[0] + b.1, sum[1] + b.0.slants]);
    let shares: Vec<f64> = all.iter().map(|b| of(&all, b.0.mouth)).map(|[straight, slants]| if slants > 0.0 { straight / slants } else { 0.0 }).collect();
    all.iter_mut().zip(shares).for_each(|(b, share)| b.0.area = b.0.slants * share);
    all.into_iter().map(|b| b.0).collect()
}

/// What comes through a mouth of the walls into the cells of a grid.
#[derive(Clone, Default)]
pub(crate) struct Blows {
    /// The cells that get fluid from it, and how much of it in a step, cells.
    pub cells: Vec<(u32, f64)>,
    /// How fast it comes, lattice units.
    speed: f64,
    /// Whether the mouth is so small that no cell is straight before it.
    small: bool,
    /// The momentum that this fluid has of its own as it comes out, and its moment about the first cell, cell units: by the row
    /// of the forces per surface. (Of an obstacle that is measured.)
    own: Vec<(usize, [f64; 6])>,
}

impl Blows {
    /// What comes through each of the mouths of `walls`, whose links are in `cells`: a cell's index, where it is, and what its
    /// links have of the mouths.
    pub(super) fn all<'a>(walls: &MovingWalls, obstacles: &[Obstacle], dx: f64, cells: impl Iterator<Item = (usize, [usize; 3], &'a [Blow])> + Clone) -> Vec<Blows> {
        let one = |(m, mouth): (usize, &Mouth)| {
            // (a coarse level has no parts in it)
            let Some(of) = obstacles.get(mouth.obstacle) else { return Blows::default() };
            let links = || cells.clone().flat_map(|(cell, p, links)| links.iter().filter(|b| b.mouth == m).map(move |b| (cell, p, b)));
            let small = links().all(|l| l.2.area == 0.0);
            let area = |b: &Blow| if small { b.slants } else { b.area };
            let whole: f64 = links().map(|l| area(l.2)).sum();
            let speed = if whole > 0.0 { mouth.flow / (dx * dx * whole) } else { 0.0 };
            let names = |o: &Obstacle| if o.measure { o.shape.surface_names().len() } else { 0 };
            let first: usize = obstacles[..mouth.obstacle].iter().map(names).sum();
            let last = obstacles.iter().map(names).sum();
            let (mut cells, mut own): (Vec<(u32, f64)>, Vec<(usize, [f64; 6])>) = (vec![], vec![]);
            for (cell, p, b) in links() {
                let brings = speed * area(b);
                match cells.last_mut() {
                    Some((c, all)) if *c == cell as u32 => *all += brings,
                    _ => cells.push((cell as u32, brings)),
                }
                if of.measure {
                    let row = b.surface.filter(|_| names(of) > 0).map_or(last, |s| first + s as usize);
                    let has = b.normal.map(|n| brings * speed * n);
                    let turns = cross(p.map(|v| v as f64), has);
                    let at = own.iter().position(|o| o.0 == row).unwrap_or_else(|| {
                        own.push((row, [0.0; 6]));
                        own.len() - 1
                    });
                    for a in 0..3 {
                        own[at].1[a] += has[a];
                        own[at].1[a + 3] += turns[a];
                    }
                }
            }
            Blows { cells, speed, small, own }
        };
        walls.mouths.iter().enumerate().map(one).collect()
    }

    /// Whether it draws fluid in.
    pub(super) fn draws(&self) -> bool {
        self.speed < 0.0
    }

    /// The velocity of the wall on the link of `b` that lets as much in along it as it is to bring. The link has the direction `c`
    /// with the weight `w`, and turns back half-way ([`HALF_WAY`]).
    pub(super) fn on(&self, b: &Blow, c: V3, w: f64) -> V3 {
        let area = if self.small { b.slants } else { b.area };
        c.map(|v| self.speed * area / (6.0 * w) * v / dot(c, c))
    }
}

/// How far along a link a mouth is taken to be, wherever its surface lies: then as much comes along the link as is let out,
/// whatever the fluid does there. Between a wall that is nearer or further off and the fluid the step interpolates, and what comes
/// in follows the fluid's own speed.
pub(super) const HALF_WAY: f32 = 0.5;

/// A link along which a mouth draws fluid in.
///
/// It takes out more where the pressure is higher, as a fan does: as the square of the density before it, which is within some
/// thousandths of 1. A mouth that takes out as much whatever comes gives sound back stronger than it meets it, by
/// (1 + M)/(1 - M) for a stream with the Mach number M, and between it and an opening that holds the pressure the waves grow
/// until the flow is lost in them. One that goes by the square gives back as much less. (What blows in at an even rate does so by
/// itself.)
#[derive(Clone, Copy)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[repr(C)]
pub(crate) struct Drawn {
    cell: u32,
    /// Where the velocity of the wall is kept: the row of the cell, and the population that comes back along the link.
    row: u32,
    dir: u32,
    /// That velocity where the density is 1.
    u: [f32; 3],
}

impl Drawn {
    pub fn new(cell: usize, row: usize, dir: usize, u: [f32; 3]) -> Drawn {
        Drawn { cell: cell as u32, row: row as u32, dir: dir as u32, u }
    }
}

impl Solver {
    /// Let the mouths that draw take out what goes with the pressure before them now.
    pub(super) fn draw(&mut self) {
        for d in &self.drawn {
            let density = self.moments_in(&self.src, d.cell as usize).0 as f32;
            self.uv[d.row as usize][d.dir as usize] = d.u.map(|v| v * density * density);
        }
    }
}

/// Take what the fluid that comes out of the walls brings of its own out of what the links count as the force on them: of
/// `force` and `torque` (about `mr`, in cells), and of the `loads` of the surfaces. `squares` is the square of the share of its
/// speed that it comes with, or the sum of those over the steps that the forces are the sum of.
pub(crate) fn less_own(blows: &[Blows], squares: f64, mr: V3, force: &mut V3, torque: &mut V3, loads: &mut [[f64; 6]]) {
    for (row, own) in blows.iter().flat_map(|b| &b.own) {
        let pushes = [own[0], own[1], own[2]].map(|v| v * squares);
        let turns = sub([own[3], own[4], own[5]].map(|v| v * squares), cross(mr, pushes));
        for a in 0..3 {
            force[a] += pushes[a];
            torque[a] += turns[a];
        }
        if let Some(load) = loads.get_mut(*row) {
            for a in 0..3 {
                load[a] += pushes[a];
                load[a + 3] += turns[a];
            }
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
