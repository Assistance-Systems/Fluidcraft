// SPDX-License-Identifier: AGPL-3.0-or-later
//! What HbyA is made of, for taking it to the faces of cells with few sides and to those of layers that bend
//! ([`Simple::face_flux_with`](super::Simple)).
//!
//! HbyA is the velocity that the momentum equation gave, u*, without the push of the pressure p before it: u* + rAt ∇p. Its own
//! slopes hold those of ∇p, and on tetrahedra, prisms and triangles these feed noise in the pressure, the more the larger rAt is.
//! With a relaxation of 0.9 it grew by up to 1.6 times in every iteration. The slopes of u* have none of it. They are not right
//! for all of HbyA either, though. An iteration that goes a short way keeps most of the latest velocity u°. Then HbyA is
//! that, but u* is u° − rAt ∇p, and with its slopes noise grew by up to 1.8 times: with a relaxation of 0.3 or less, in layers of warm and cold
//! air that hold each other back ([`super::steady`]), and in a porous body, whose resistance leaves HbyA with next to nothing.
//!
//! So each part goes with the slopes of what it is made of, by its share of the diagonal of the momentum equation:
//!
//! * what the relaxation and the hold keep of the latest velocity with the slopes of that;
//! * what walls and porous bodies take, which HbyA is the less for, with its own;
//! * the rest, which the fluid brings from cell to cell or in from outside, or a step in time from the velocity before it, with those of u*.
//!
//! Beside a mirror, a plane of symmetry or a wall without friction, what is kept of the latest velocity goes with HbyA's own slopes instead, in cells with fewer
//! than six faces and where much is kept ([`beside_mirrors`]).
//!
//! On even meshes of triangles (their diagonals all one way, and in turn), tetrahedra, bricks laid in turn, boxes, and where the size of
//! the boxes doubles, up to three times as long as high, no noise grows at any relaxation from 0.02 to 0.8, with any hold and
//! any resistance, in a stream along the cells or askew to them; by at most 1.02 times on triangles askew to it.

use super::Held;
use crate::grad::walls::Side;
use crate::{FvMesh, V3};

/// What HbyA has that a velocity has not, for taking it to the faces ([`Simple::face_flux_with`](super::Simple)).
pub(super) struct Hbya<'a> {
    /// What it is made of, on a mesh with faces to which each part goes with its own slopes.
    pub parts: Option<Parts>,
    /// The part of it that holds a cell to the fluxes in a body that resists the flow. It is left out: on the faces it is the flux
    /// itself ([`Resistance::with_the_new_flux`](super::Resistance)).
    pub held: Option<&'a Held<'a>>,
    /// What it has more on the boundary, for its slopes ([`Simple::across_given_sides`](super::Simple)).
    pub across: Vec<f64>,
    /// What its slopes get for the change of the pressure's coefficient from cell to cell ([`super::coefficient::without_the_change`]).
    pub evened: [Vec<V3>; 3],
}

/// The slopes of the velocities that HbyA is made of, and how much of it each has.
pub(super) struct Parts {
    /// The slopes of the velocity that the momentum equation gave, as they take it to the faces, for each component.
    pub given: [Vec<V3>; 3],
    /// Those of the latest velocity before it.
    pub latest: [Vec<V3>; 3],
    /// For each component and cell the shares of the diagonal that keep the latest velocity, that resist the flow from outside
    /// the fluid, and that hold the velocity to that of the fluxes, which do not go to the faces this way ([`super::resistance`]). What is kept beside a
    /// mirror counts to the second of them ([`with_its_own`]).
    pub shares: Vec<Vec<[f64; 3]>>,
}

/// The cells of `m` with fewer than six faces that have one on a mirror, a side (`sides`, one for each patch) that lets nothing through and holds nothing back.
/// `None` where there are none.
///
/// With the slopes of the latest velocity for what is kept of it, noise in the velocity along the mirror grew there, the more of it was kept. (The velocity
/// across it goes as well with the one as with the other, and so does all of it beside a wall with friction and in boxes, in even layers and in such that
/// bend.) In a stream through a duct with such sides, by these factors in every iteration:
///
/// | relaxation | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 |
/// |---|---|---|---|---|---|
/// | boxes cut into six tetrahedra, in turn: with the slopes of the latest velocity | 1.10 | 1.07 | 1.01 | 0.89 | 0.80 |
/// | with HbyA's own | 0.98 | 0.93 | 0.87 | 0.82 | 0.80 |
/// | the same five times as wide as long both ways across the stream | 1.50 | 1.36 | 1.25 | 1.11 | 0.94 |
/// | | 0.99 | 0.95 | 0.98 | 0.98 | 0.94 |
/// | the same five times as long as wide | 1.28 | 1.23 | 1.14 | 1.03 | 0.81 |
/// | | 0.99 | 0.94 | 0.83 | 0.83 | 0.81 |
/// | boxes cut into two prisms that lie along the stream | 1.07 | 1.03 | 0.98 | 0.92 | 0.84 |
/// | | 0.90 | 0.82 | 0.90 | 0.88 | 0.84 |
///
/// (Upwind, with the velocity given at both ends.) In rings of thin prisms round a shaft, two between one mirror and the other, fluid at rest with a little noise
/// had 7 million times as much after 120 iterations at a relaxation of 0.2, and has a twentieth.
pub(crate) fn beside_mirrors(m: &FvMesh, sides: &[Side]) -> Option<Vec<bool>> {
    let mut beside = vec![false; m.n_cells()];
    for (p, _) in m.mesh.patches().iter().zip(sides).filter(|(_, s)| **s == Side::Closed) {
        p.faces().map(|f| m.mesh.owner()[f]).filter(|c| m.mesh.cell_faces(*c).len() < 6).for_each(|c| beside[c] = true);
    }
    beside.contains(&true).then_some(beside)
}

/// How much of what the equation keeps of the latest velocity goes with HbyA's own slopes beside a mirror, where it keeps the share `kept` of its diagonal: all of it from
/// the second of [`MUCH`] on, and nothing up to the first.
pub(crate) fn with_its_own(kept: f64) -> f64 {
    ((kept - MUCH[0]) / (MUCH[1] - MUCH[0])).clamp(0.0, 1.0)
}

/// Where the rule beside mirrors begins and where it holds in full, as a share of the diagonal that keeps the latest velocity ([`with_its_own`]).
///
/// With less of it kept no noise grew. And on prisms 32 times as long as high it died out more slowly with the rule: a relaxation of 0.6 left 0.96 to 0.97 of it from
/// iteration to iteration, and leaves 0.91 to 0.92.
pub(crate) const MUCH: [f64; 2] = [0.4, 0.5];

impl Parts {
    /// The slopes that HbyA goes to the faces with, where its own are `own`.
    pub fn slopes(&self, mut own: Vec<Vec<V3>>, dims: usize) -> Vec<Vec<V3>> {
        for (i, own) in own.iter_mut().enumerate().take(dims) {
            let (given, latest) = (&self.given[i], &self.latest[i]);
            *own = crate::team::map(given.len(), crate::par::MIN_LEN, |c| {
                let [kept, resists, held] = self.shares[i][c];
                [0, 1, 2].map(|k| (1.0 - kept - resists - held) * given[c][k] + kept * latest[c][k] + resists * own[c][k])
            });
        }
        own
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_part_of_hbya_goes_with_its_own_slopes() {
        let of = |x: f64| std::array::from_fn(|i| vec![[x, 2.0 * x, i as f64 * x]; 3]);
        let parts = Parts { given: of(1.0), latest: of(10.0), shares: vec![vec![[0.0; 3], [0.5, 0.25, 0.0], [0.25, 0.0, 0.5]]; 2] };
        let own: Vec<Vec<V3>> = of(100.0).to_vec();
        let g = parts.slopes(own, 2);
        for (i, g) in g.iter().enumerate().take(2) {
            // all of it carried by the fluid; a quarter of it, with half of it kept and a quarter taken by walls; a quarter of it, with
            // a quarter kept, and half of it held to the fluxes by a filter
            assert_eq!(*g, [1.0, 30.25, 2.75].map(|k| [k, 2.0 * k, k * i as f64]), "component {i}");
        }
        // the third component of a mesh in a plane is not solved
        assert_eq!(g[2], of(100.0)[2]);
    }
}
