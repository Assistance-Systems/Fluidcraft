// SPDX-License-Identifier: AGPL-3.0-or-later
//! Parts that are thin for their length: a wing, a blade, a plate.
//!
//! The automatic cell sizes are shares of the parts' length. On a part that is thin for it few cells lie across: one
//! through a long wing, where a car has ten. The mesh then hardly has the nose the air turns round, and the lift and the
//! drag that follow from it are wrong, however well the run settles. A wing 6 m long and 1 m wide at 8.2° got 2130 N of lift
//! and 1470 N of drag, where a wind tunnel gave 5010 and 250 N. Two things make up for it:
//!
//! * **The surface cells go by the thickness**, the mean one of the parts together (twice their volume over their surface,
//!   [`Closed`]). The base size is halved more than four times, until two or three cells lie across it on the Standard
//!   mesh, as long as the parts then have no more wall cells than a cube of their length has.
//! * **The cells follow the curves of the surface** (curvature refinement), which are at a wing's nose: 12 points per
//!   circle, down to a quarter of the surface cell size.
//!
//! With both the wing has 436 000 cells where it had 91 000, and gets 4810 N and 420 N. Halving the cells all over it once
//! more and leaving its nose as it was takes 739 000 cells, and gives 4020 N and 340 N.

use super::{MeshLevel, V3};
use fluidcraft_mesh::shells::Closed;

/// Cells across the parts' mean thickness on the Standard mesh. The size goes by halves, so there are from 1.8 to 3.5.
const ACROSS: f64 = 2.5;
/// With fewer than this many of the usual cells across it a part is thin.
const THIN: f64 = 8.0;
/// Fewer than this many are too few for the forces, at any fidelity.
pub const TOO_FEW: f64 = 1.7;
/// Points per circle where thin parts curve, and the share of the surface cell size that is the least they ask for.
pub(super) const POINTS: f64 = 12.0;
pub(super) const FLOOR: f64 = 0.25;

/// How thin the parts are for their length.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thin {
    /// Their mean thickness, m.
    pub thickness: f64,
    /// How many times more than four the base size is halved for the cells on them.
    pub halved_more: u32,
    /// The surface cell size they need, m, also where that is more cells than the automatic mesh takes.
    pub needs: f64,
}

/// The surface cell size of parts `length` long on the Standard mesh, m, where they are not thin.
fn usual(length: f64) -> f64 {
    MeshLevel::Standard.base_size(length) / 16.0
}

impl Thin {
    /// How thin the parts are, whose surfaces `groups` of triangles make up together and which are `length` long; None for
    /// parts that are not, and for surfaces that close nothing.
    pub fn of(groups: &[&[[V3; 3]]], length: f64) -> Option<Thin> {
        Closed::thinner_than(groups, THIN * usual(length)).and_then(|c| Thin::new(c, length))
    }

    /// [`Thin::of`] from the thickness and the area of what the surfaces close.
    pub fn new(parts: Closed, length: f64) -> Option<Thin> {
        let usual = usual(length);
        if parts.thickness >= THIN * usual {
            return None;
        }
        let wanted = (ACROSS * usual / parts.thickness).log2().round().max(0.0);
        // each halving makes four times as many cells on them
        let room = (0.5 * (6.0 * length * length / parts.area).log2()).floor().max(0.0);
        Some(Thin { thickness: parts.thickness, halved_more: wanted.min(room) as u32, needs: usual / 2f64.powf(wanted) })
    }

    /// The automatic cell size on the parts, m, from the base size `base`.
    pub fn surface_size(&self, base: f64) -> f64 {
        base / 16.0 / 2f64.powi(self.halved_more as i32)
    }
}
