// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thin parts without holes.
//!
//! A cell belongs to a solid when its centre lies inside it. Where the solid is thinner than the
//! cells (the outer half of a propeller's blade, a baffle, the last tenth of a wing) that leaves
//! holes: the centre of a cell on one side is in the fluid, that of the cell across its side is as
//! well, and the solid passes between them. The flow went through the blade there, and the pressure
//! on its two sides met.
//!
//! [`close`] finds every two such cells. The one whose centre is nearest to the middle of the solid,
//! on the line between the two centres, goes out with the solid. No line from a cell to the next then
//! crosses the solid, so there is no way through it.
//!
//! What went out is one cell thick, and its walls are pulled to the surface as any other wall is. The
//! other side of the solid can be the nearer one there, and the two walls would fall on each other. So
//! they get points of their own where their steps meet ([`crate::layers::part_sides`]), and each point
//! goes to the side that its own cells look at ([`crate::snap`]).
//!
//! A line from one centre to the next can cut a thick part too: the bulge of a round wall, the corner
//! of a box. No cell goes out for that. The solid is thin where its two sides face away from each other
//! ([`ALIKE`]), or where it is less deep than the line is long at the place where the line comes in or
//! goes out, as a plate is that the line goes into by its broad side and leaves at its rim.

use super::*;

/// The two sides of a solid are the sides of a thin one where they lie at less than 60° to each other: the
/// cosine of that angle.
pub(super) const ALIKE: f64 = 0.5;

/// Two cells with a solid between them.
struct Gap {
    /// How far the nearest of the two centres is from the middle of the solid, as a share of the way
    /// from one to the other: at most a half.
    off: f64,
    /// That cell, and the other one.
    nearest: usize,
    other: usize,
}

/// Take cells out of `kept` until no two of them that share a side have a solid between their centres.
/// `near` tells whether a surface comes into a box, and `between` where on the line from one point to
/// another (0 to 1) the middle of the solid is that it enters and leaves again. Returns the cells that
/// close such a solid: those taken out, and those whose own centres are in it.
pub(super) fn close(
    lat: &Lattice,
    tree: &Tree,
    leaves: &[Leaf],
    kept: &mut [bool],
    axes: usize,
    near: impl Fn(&Aabb) -> bool + Sync,
    between: impl Fn(V3, V3) -> Option<f64> + Sync,
) -> HashSet<Leaf> {
    use rayon::prelude::*;
    let centre = |c: &Leaf| -> V3 { [0, 1, 2].map(|a| lat.coord(a, c.lo(a) + c.span(a) / 2)) };
    let index: HashMap<Leaf, usize> = leaves.iter().enumerate().map(|(i, &c)| (c, i)).collect();
    let mut gaps: Vec<Gap> = {
        let kept: &[bool] = kept;
        let of = |i: usize| -> Vec<Gap> {
            let c = &leaves[i];
            let (lo, hi) = ([0, 1, 2].map(|a| lat.coord(a, c.lo(a))), [0, 1, 2].map(|a| lat.coord(a, c.hi(a))));
            // (the centre of the next cell is no farther away than a cell of twice the size puts it)
            if !kept[i] || !near(&Aabb { lo, hi }.inflate((0..axes).map(|a| hi[a] - lo[a]).fold(0.0, f64::max))) {
                return Vec::new();
            }
            let from = centre(c);
            (0..axes)
                .flat_map(|axis| tree.across_whole(lat, c, axis, true))
                .filter_map(|(n, _)| {
                    let j = index[&n];
                    let at = between(from, centre(&n)).filter(|_| kept[j])?;
                    // (the same one of the two all along a part that lies midway between them)
                    Some(if at < 0.5 - 1e-6 { Gap { off: at, nearest: i, other: j } } else { Gap { off: 1.0 - at, nearest: j, other: i } })
                })
                .collect()
        };
        (0..leaves.len()).into_par_iter().flat_map_iter(of).collect()
    };
    // the clearest first: a cell that goes out for one can be the answer to the next as well
    gaps.sort_by(|a, b| a.off.total_cmp(&b.off).then((a.nearest, a.other).cmp(&(b.nearest, b.other))));
    let mut out = HashSet::new();
    for g in gaps {
        if kept[g.nearest] && kept[g.other] {
            kept[g.nearest] = false;
            out.insert(leaves[g.nearest]);
        }
    }
    if std::env::var("FC_DBG_THIN").is_ok() {
        eprintln!("thin: {} cells go out with a solid thinner than they are", out.len());
    }
    // with fluid on two sides, a cell of a plate that stands askew looks like a hole in the steps of a wall, which
    // [`level`] fills
    let kept: &[bool] = kept;
    let closes = |i: &usize| {
        (0..axes).any(|axis| {
            let across = |plus: bool| -> Vec<V3> { tree.across_whole(lat, &leaves[*i], axis, plus).iter().filter(|(n, _)| kept[index[n]]).map(|(n, _)| centre(n)).collect() };
            let beyond = across(true);
            across(false).iter().any(|&a| beyond.iter().any(|&b| between(a, b).is_some()))
        })
    };
    out.par_extend((0..leaves.len()).into_par_iter().filter(|&i| !kept[i]).filter(closes).map(|i| leaves[i]));
    out
}
