// SPDX-License-Identifier: AGPL-3.0-or-later
//! The velocity of the links the flow comes in through at a velocity face.
//!
//! What comes in along a link c is what went out the other way along it, and 6 w c·u more (velocity bounce-back), with u
//! the velocity of the link. Where the air comes in at one speed all over the face, that is u. Where the speed changes
//! along the face, a link aslant joins two cells whose air has not the same speed, and what comes in should be what the
//! cell at its other end would have sent: its own equilibrium, and the stress of its own shear. Taken from the two cells'
//! equilibria (to second order) and stresses, the velocity that does it is
//!
//!   c·u = c·(u₀ + u₁)/2 − b c·(u₁′ − u₀′) + (q₁ − q₀)/6,  q = 4.5 (c·u)² − 1.5 u²
//!
//! with u₀ straight before the link's own cell, u₁ before the one at its other end, and a prime for the change per cell on
//! the way from the one to the other. b = (1 − τ)/2 where a collision leaves only the stress of what is out of balance
//! (large eddies, cumulants). In the two-relaxation-time collision with its Λ = 3/16 it is 2Λ/3 = 1/8, which is the
//! velocity in the middle of the link: there its walls stand too. Both the cumulants and the two-relaxation-time collision
//! also carry the stress along with the flow, which adds
//!
//!   a/3 times the sum over the two of 9 (c·u)(c·u′) − 3 (u·u′ + c·(u·∇)u),  u′ = (c·∇)u,
//!
//! with a = b for the cumulants, and (1 − τ₋)/2 with the other of the two relaxation times, τ₋ = Λ/(τ − ½) + ½.
//!
//! So a wind that blows along the ground goes on through the face as it is, whatever its profile. That matters most where
//! the speed falls off steeply towards a mirror, as over open land. The way to the cell beyond the mirror is one to the
//! same speed, but the speed on the way there has a kink. With the velocity in the middle of the link, that on the ground
//! itself, the air of the lowest cells lost a third of its speed on the first few cells down the tunnel.

use super::{Collision, Face, Setup, VelocityFn};
use crate::geometry::{Grid, V3};

/// The velocity faces of a lattice, to find the velocities of their links.
pub(super) struct Inlet<'a> {
    grid: &'a Grid,
    faces: &'a [[Face; 2]; 3],
    velocity: &'a VelocityFn,
    /// b above.
    bend: f64,
    /// a above; 0 for a collision that does not carry the stress along with the flow.
    carry: f64,
}

impl<'a> Inlet<'a> {
    pub(super) fn of(setup: &'a Setup) -> Inlet<'a> {
        // τ = 3ν + ½
        let balance = 0.25 - 1.5 * setup.nu;
        let (bend, carry) = match (setup.collision, setup.smagorinsky) {
            (Collision::Cumulant, _) => (balance, balance),
            (Collision::Trt, Some(_)) => (balance, 0.0),
            (Collision::Trt, None) => (2.0 / 3.0 * super::MAGIC, 0.25 - super::MAGIC / (6.0 * setup.nu)),
        };
        Inlet { grid: &setup.grid, faces: &setup.faces, velocity: &setup.velocity, bend, carry }
    }

    /// The velocity of the link along `c` to the fluid cell `p` from the velocity cell `from`, where `mirrored` has a bit
    /// for each axis that a mirror turned round on the way.
    pub(super) fn link(&self, p: [usize; 3], from: [usize; 3], mirrored: usize, c: [i32; 3]) -> V3 {
        let here = self.grid.center(p[0], p[1], p[2]);
        let middle: V3 = std::array::from_fn(|a| here[a] - 0.5 * c[a] as f64 * self.grid.dx);
        let mut through = (0..3).filter(|&a| self.beyond(from, a));
        // (a link over the edge of two such faces: nothing is straight before its ends)
        let (Some(axis), None) = (through.next(), through.next()) else { return (self.velocity)(middle) };
        let side = Side { axis, at: middle[axis], inlet: self };
        let c = c.map(f64::from);
        // the velocity before a cell, and its change on a way along the face
        let along = |cell: [usize; 3], way: V3| {
            (0..3).filter(|&a| a != axis && way[a] != 0.0).fold([0.0; 3], |sum: V3, a| {
                let slope = side.slope(cell, a);
                std::array::from_fn(|k| sum[k] + way[a] * slope[k])
            })
        };
        // what a mirror on the way makes of a vector
        let turn = |v: V3| -> V3 { std::array::from_fn(|a| if mirrored & (1 << a) == 0 { v[a] } else { -v[a] }) };
        let (u0, seen) = (side.before(p), side.before(from));
        let u1 = turn(seen);
        let (d0, d1) = (along(p, c), turn(along(from, turn(c))));
        // (the way from the one to the other is against c)
        let u: V3 = std::array::from_fn(|a| 0.5 * (u0[a] + u1[a]) + self.bend * (d1[a] - d0[a]));
        let dot = |a: V3, b: V3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let q = |u: V3| 4.5 * dot(c, u).powi(2) - 1.5 * dot(u, u);
        let mut more = (q(u1) - q(u0)) / 6.0;
        if self.carry != 0.0 {
            let with_the_flow = |u: V3, change: V3, down: V3| 9.0 * dot(c, u) * dot(c, change) - 3.0 * (dot(u, change) + dot(c, down));
            more += self.carry / 3.0 * (with_the_flow(u0, d0, along(p, u0)) + with_the_flow(u1, d1, turn(along(from, seen))));
        }
        std::array::from_fn(|a| u[a] + more / dot(c, c) * c[a])
    }

    /// Whether a velocity cell belongs to a velocity face across this axis.
    fn beyond(&self, cell: [usize; 3], a: usize) -> bool {
        (self.faces[a][0] == Face::Velocity && cell[a] == 0) || (self.faces[a][1] == Face::Velocity && cell[a] + 1 == self.grid.dims()[a])
    }
}

/// One velocity face.
struct Side<'a> {
    axis: usize,
    /// Where it stands on its axis, m.
    at: f64,
    inlet: &'a Inlet<'a>,
}

impl Side<'_> {
    /// The velocity on the face straight before a cell, and `off` cells beside that along `axis`.
    fn beside(&self, cell: [usize; 3], axis: usize, off: f64) -> V3 {
        let g = self.inlet.grid;
        let mut x = g.center(cell[0], cell[1], cell[2]);
        x[axis] += off * g.dx;
        x[self.axis] = self.at;
        (self.inlet.velocity)(x)
    }

    fn before(&self, cell: [usize; 3]) -> V3 {
        self.beside(cell, self.axis, 0.0)
    }

    /// How much the velocity on the face changes per cell along an axis, straight before a cell.
    ///
    /// Beside a mirror that is not its derivative, which may be steep there and is another one a little further off. It is
    /// the change with which the lattice itself holds a flow along the mirror: the stresses of two layers together are
    /// those of the step in speed between them, so the changes in the two add up to twice that step.
    fn slope(&self, cell: [usize; 3], axis: usize) -> V3 {
        let (n, mirror) = (self.inlet.grid.dims()[axis], self.inlet.faces[axis].map(|f| f == Face::Symmetry));
        let over_cell = |cell: [usize; 3]| {
            let (up, down) = (self.beside(cell, axis, 0.5), self.beside(cell, axis, -0.5));
            std::array::from_fn::<f64, 3, _>(|a| up[a] - down[a])
        };
        let mut next = cell;
        // away from the mirror
        let sign = if mirror[0] && cell[axis] == 0 && n > 1 {
            next[axis] = 1;
            1.0
        } else if mirror[1] && cell[axis] + 1 == n && n > 1 {
            next[axis] = n - 2;
            -1.0
        } else {
            return over_cell(cell);
        };
        let (here, there, beyond) = (self.before(cell), self.before(next), over_cell(next));
        std::array::from_fn(|a| sign * 2.0 * (there[a] - here[a]) - beyond[a])
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Precision, Setup};
    use super::*;
    use crate::lattice::{Lat, D3Q19, D3Q27};

    /// A tunnel 6 cells wide and 12 high over a mirror.
    fn tunnel(velocity: VelocityFn, collision: Collision) -> Setup {
        Setup {
            grid: Grid::new([8, 6, 12], [1.0, 2.0, 1.25], 2.5),
            collision,
            faces: [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Symmetry; 2]],
            nu: 1e-6,
            smagorinsky: Some(0.1),
            obstacles: vec![],
            velocity,
            ramp_steps: 0,
            incompressible: true,
            sponge: None,
            precision: Precision::Single,
        }
    }

    /// The links from the face to a cell beside it, with their weights and velocities.
    fn links(s: &Setup, lat: &Lat, z: usize) -> Vec<([i32; 3], f64, V3)> {
        let (inlet, p) = (Inlet::of(s), [1, 3, z]);
        let links = (1..lat.q).filter(|&i| lat.c[i][0] == 1).map(|i| {
            let (nb, mirrored) = super::super::resolve(s.grid.dims(), &s.faces, p, lat.c[i], -1);
            (lat.c[i], lat.w64[i], inlet.link(p, s.grid.coords3(nb), mirrored, lat.c[i]))
        });
        links.collect()
    }

    #[test]
    fn an_even_wind_comes_in_at_its_own_speed() {
        let u = [0.071, -0.013, 0.0];
        for (collision, lat) in [(Collision::Trt, &D3Q19), (Collision::Cumulant, &D3Q27)] {
            let s = tunnel(Box::new(move |_| u), collision);
            for z in 0..12 {
                assert!(links(&s, lat, z).iter().all(|l| l.2 == u));
            }
        }
    }

    /// The links of a cell together let in what the cell carries on, also in the steep shear beside the mirror.
    #[test]
    fn a_layer_of_the_wind_gets_what_it_carries_on() {
        let speed = |z: f64| 0.02 * ((z + 0.3) / 0.3).ln();
        for (collision, lat) in [(Collision::Trt, &D3Q19), (Collision::Cumulant, &D3Q27)] {
            let s = tunnel(Box::new(move |x| [speed(x[2].max(0.0)), 0.0, 0.0]), collision);
            for z in 0..12 {
                let own = speed((z as f64 + 0.5) * 2.5);
                let flow: f64 = links(&s, lat, z).iter().map(|(c, w, u)| 6.0 * w * (0..3).map(|a| c[a] as f64 * u[a]).sum::<f64>()).sum();
                assert!((flow / own - 1.0).abs() < 0.015, "layer {z}: {flow} comes in for {own}");
            }
        }
    }
}
