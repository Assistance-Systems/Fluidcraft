// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where a wall turns sharply away from the fluid, as at the back of a car, at the front of a flat roof or at the trailing edge of a wing, the thin cells on its two
//! sides are not one layer.
//!
//! The stream that comes along the one side does not follow the other. It goes straight on: through the side between the cells before the edge and those behind it,
//! through a corner of these, and out through their lids. The cells behind the edge are up to hundreds of times as long as they are thick, and next to none of
//! their fluid is in that stream. But a cell has one velocity only, here that of the slow fluid that goes round behind the edge. With the rules for a layer that
//! goes on ([`super::layers`]) the two sides were taken for one:
//!
//! * The last cells before the edge saw a slope along the layer from the stream to the slow fluid, and what they sent over the edge had the mean of the two
//!   velocities. A third of the stream was pressed out through their lids, and the pressure there was too high.
//! * What goes through a face without the push of the pressure, HbyA (`Simple::face_flux_with`), was the mean of a stream along the wall and of a fluid that
//!   next to stands still. The pressure had to draw the rest through: on the wall just behind the edge it was more than twice as low as it should be.
//! * What came over the edge was mixed with the slow fluid and went out through the lid with the velocity of that. The stream had lost most of its speed where it
//!   left the wall.
//!
//! So at a face that a layer goes over a sharp edge through ([`Edges::goes_over`])
//!
//! * no side sees the other. The slope along the layer counts the cell's own value there ([`super::layers::BentLayers::slope`]), and every scheme gives what goes
//!   over the edge the value of the cell that it comes from;
//! * the velocity is that of the side which the stream comes from, by what each sends ([`Edges::senders`]);
//! * and the pressure is that of the side which it goes to, by the same share ([`Edges::push_beside`]). Air that leaves a wall has the pressure of the still fluid that
//!   it comes to, and feels it up to the edge. The fluid behind the edge is not pushed along the wall by what is before it. With one share in both, what the
//!   pressure does to the fluid in the cells is what it takes from the fluxes, as it is with the mean of the two sides in both;
//!
//! and in the cells behind the edge, from the wall out, as much as came in over it, there or in the cells below, goes out through the lid with the velocity that it
//! came with ([`Edges::passing`]). The rest has that of the cell.
//!
//! An edge lies between two stacks of cells whose feet, the cells that they stand on the wall with, lie beside each other, each below the plane of the other. Half-way
//! between two walls that face each other the stacks meet with their normals against each other, and that is no edge. Where the lines of a mesh spread out from the edge
//! only the rows count that turn about as the wall does ([`FOLLOWS`]), and one side counts for all only where the cells are long for their thickness ([`LONG`]).
//!
//! The force of the pressure on ramps of these angles, over the dynamic pressure and the height, at a Reynolds number of a million (k-ω SST), with cells along the wall
//! that are an eighth and a sixteenth as long as the ramp is high:
//!
//! ```text
//!                   no edges   an eighth   a sixteenth   the friction layer resolved
//! up, 30 degrees       0.302       0.372                                       0.42
//! up, 45               0.433       0.775         0.742                        0.747
//! up, 60               0.836       1.046         0.987                        0.991
//! up, 85               1.22        1.49          1.31                1.26 to 1.31
//! down, 35             0.245       0.323         0.319                        0.323
//! down, 80             0.307       0.373         0.332                        0.306
//! ```
//!
//! (The last number without edges is right by two errors that cancel: too weak a suction on the ramp, and far too strong a one on the two cells at its top.) With layers an
//! eighth as thick at the wall the numbers are the same within 2 %, and 5 % on the last. A section of a wing with a blunt trailing edge has a drag of 0.0092, and had 0.0102:
//! cells half as large give 0.0081 to 0.0085.
//!
//! What the wall feels beside the edge tells more than the force does. On a square step with cells an eighth as long as it is high, the pressure coefficient of the first
//! cells on either side of the edge:
//!
//! ```text
//!                                   no edges        now    the friction layer resolved
//! down, the last before the edge       -0.71      -0.30
//! down, the first on the step          -0.62      -0.31
//! up, the last on the step              0.10       1.16                           0.67
//! up, the first on the roof            -2.43      -1.34                          -1.09
//! ```
//!
//! Down the step the stream leaves the edge with the pressure of the still fluid behind it, and -0.3 is what stands on the whole of the step.
//!
//! A square beam across the stream, half of it over a mirror, has a drag of 1.94 over the dynamic pressure and its height on cells an eighth as long as it is high, and 1.94
//! on a sixteenth; 1.95 with the friction layer resolved, and 1.83 and 1.87 with no edges. A speed along the beam three times as high as the one across it changes 1 %.
//!
//! The blade of a fan that is cut off straight behind has an edge where cells are a few times as long as they are thick and their lines spread out. Its rise of the
//! pressure is 153.5 Pa on fine cells. With those at the trailing edge one, two and four times as short it is 153.3, 151.9 and 154.0 Pa; 151.2, 150.6 and 153.5 with no
//! edges; and 155.7, 154.4 and 150.1 where every row goes over the edge and one side counts for all however short the cells.
//!
//! Tried and left out:
//!
//! * The slopes of the least squares in these cells, for HbyA and for the push of the pressure. They take what changes across the layer for a change along it. With HbyA
//!   so, the flow round a cube and a wing was lost in 30 iterations where the cells at the edge are a hundred times as long as thick and more. With the push so, both
//!   cells at the edge felt the pressure of the other, and the stream followed a roof behind its front edge: the pressure there was five times as low as it should be, and
//!   the roof of a cube in the wind had a third too little suction.
//! * Out as the one side says and in as the other does, each for itself, whatever the other sends. On a part that turns that took the wrong side: who sends is a matter
//!   of the velocity past the wall.

use super::jumps::Jumps;
use super::layers::BentLayers;
use crate::field::{Bc, ScalarField};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;

/// Where the wall turns away from the fluid by more than this from one cell to the next, in degrees, it has a sharp edge.
const SHARP: f64 = 62.0;

/// So it has where it turns by more than this at one place, next to which it is straight: it turns by less than half as much on the far sides of the two cells. Else coarse
/// cells on something round, 30 to 60 degrees each, would have an edge between every two. A ramp up of 30 degrees has a force of 0.37 with an edge, 0.34 without one,
/// and 0.42 where the friction layer is resolved. At 20 degrees it is 0.29, 0.28 and 0.26. On a ramp down of 25 degrees it is 0.32, 0.28 and 0.32: an edge would be right
/// there too, but the cells on something round make turns of that size as well.
const BLUNT: f64 = 27.0;

/// A row of cells goes over an edge only where it turns by more than this times what the wall under it does. Where the lines of a mesh spread out from an edge the rows turn
/// less and less from the wall out, and the upper ones go round it as round something smooth.
const FOLLOWS: f64 = 0.75;

/// Cells this many times as long along the wall as they are thick, or more, show nothing of how the pressure changes before and behind an edge, and each side has its own up
/// to the edge. Cells half as long for their thickness show it, and have the mean of the two sides, as the cells that are not thin do. Between the two it goes evenly.
const LONG: f64 = 8.0;

/// What a side counts as sending over an edge at the least, by the speeds of both: where the stream goes along the edge neither side sends anything to speak of, and the two
/// share alike.
pub(crate) const LEAST: f64 = 0.05;

/// Fluid that goes along with a mesh has a speed of its own of much less than this times that of the mesh, by rounding: it sends nothing.
const ROUNDS: f64 = 1e-6;

/// The sharp edges of the walls under the thin cells of layers that bend ([`SHARP`], [`BLUNT`]).
#[derive(Clone, Debug)]
pub(crate) struct Edges {
    /// Per inner face whether a layer goes over such an edge through it.
    over: Vec<bool>,
    /// Per inner face how far the side that sends counts for more than the other there, from 0 to 1 ([`LONG`]).
    long: Vec<f64>,
    /// The cells beside the edges. What passes the corner of one comes from those before it.
    cells: Vec<Beside>,
    /// The faces that the cells send what passes them out through, cell by cell.
    lids: Vec<usize>,
}

/// A cell beside a sharp edge.
#[derive(Clone, Debug)]
struct Beside {
    cell: usize,
    /// Its faces over the edge.
    over: Vec<usize>,
    /// What passes the cells below comes up through these of [`Edges::lids`],
    below: Vec<usize>,
    /// and goes on through these.
    lids: std::ops::Range<usize>,
}

/// What passes the corners of the cells behind the edges: for each of [`Edges::lids`] its share of all that goes through the face, and the velocity that it has.
pub(crate) type Passing = Vec<(f64, V3)>;

impl Edges {
    /// Those under `layers` of `m`, `None` where there are none.
    pub(super) fn find(m: &FvMesh, layers: &BentLayers) -> Option<Edges> {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let other = |f: usize, c: usize| if own[f] == c { nb[f] } else { own[f] };
        let inside = |c: usize| m.mesh.cell_faces(c).iter().copied().filter(|&f| f < ni && m.mesh.coupled_face(f).is_none());
        let is_lid = |f: usize, c: usize| layers.holds(c) && !layers.has_side(m, f, c);
        // 1 where the normal points away from the wall that is nearest by the number of cells, −1 where it points to it, and 0 in cells that are on no wall
        let mut up = vec![0i8; m.n_cells()];
        // the cell on the wall that the stack of each stands on
        let mut foot: Vec<usize> = (0..m.n_cells()).collect();
        let sign = |x: f64| if x > 0.0 { 1 } else { -1 };
        let mut stacks: Vec<usize> = Vec::new();
        for f in (ni..m.mesh.n_faces()).filter(|&f| m.boundary_kind(f) != PatchKind::Empty && is_lid(f, own[f])) {
            if up[own[f]] == 0 {
                up[own[f]] = sign(-dot(m.mesh.face_areas()[f], layers.normal(own[f])));
                stacks.push(own[f]);
            }
        }
        let out = |up: &[i8], c: usize| layers.normal(c).map(|x| f64::from(up[c]) * x);
        let mut next = 0;
        while let Some(&c) = stacks.get(next) {
            next += 1;
            let away = out(&up, c);
            for f in inside(c).filter(|&f| is_lid(f, c)) {
                let o = other(f, c);
                if up[o] == 0 && layers.holds(o) && dot(m.delta_from(f, c), away) > 0.0 {
                    (up[o], foot[o]) = (sign(dot(away, layers.normal(o))), foot[c]);
                    stacks.push(o);
                }
            }
        }
        // by how many degrees the layer turns from the cell `c` to the one behind its side `f`; by none where that stands on no wall
        let angle = |a: usize, b: usize| dot(out(&up, a), out(&up, b)).clamp(-1.0, 1.0).acos().to_degrees();
        let turn = |c: usize, f: usize| match other(f, c) {
            o if up[o] == 0 => 0.0,
            o => angle(c, o),
        };
        let straight_beyond = |c: usize, f: usize, turned: f64| {
            let over = m.delta_from(f, c);
            let far = |g: usize| {
                let way = m.delta_from(g, c);
                dot(way, over) < -0.5 * norm(way) * norm(over)
            };
            inside(c).filter(|&g| g != f && far(g)).all(|g| turn(c, g) < 0.5 * turned)
        };
        // Two stacks stand on either side of an edge where the feet of both lie beside each other, each below the plane of the other: the wall falls away from both. (The stacks
        // on two walls that face each other meet half-way between them, with their normals against each other, and in a corner that the fluid lies in the wall rises.)
        let below = |f: usize, c: usize| dot(m.delta_from(f, c), out(&up, c)) < 0.0;
        let falls_away = |a: usize, b: usize| inside(a).any(|f| other(f, a) == b && below(f, a) && below(f, b));
        let turns = |c: usize, f: usize| {
            let (o, turned) = (other(f, c), turn(c, f));
            let sharp = turned > SHARP || turned > BLUNT && straight_beyond(c, f, turned) && straight_beyond(o, f, turned);
            sharp && falls_away(foot[c], foot[o]) && turned > FOLLOWS * angle(foot[c], foot[o])
        };
        let mut over = vec![false; ni];
        stacks.retain(|&c| {
            let mut beside = false;
            for f in inside(c).filter(|&f| layers.has_side(m, f, c) && turns(c, f)) {
                (over[f], beside) = (true, true);
            }
            beside
        });
        if stacks.is_empty() {
            return None;
        }
        let place: std::collections::HashMap<usize, usize> = stacks.iter().enumerate().map(|(k, c)| (*c, k)).collect();
        let (up, out, is_lid) = (&up[..], &out, &is_lid);
        let faces_out = |c: usize| inside(c).filter(move |&f| is_lid(f, c) && dot(m.delta_from(f, c), out(up, c)) > 0.0);
        // how many cells what passes a cell may have come through before it, from the wall
        let mut level = vec![0; stacks.len()];
        for (k, &c) in stacks.iter().enumerate() {
            for above in faces_out(c).filter_map(|f| place.get(&other(f, c)).copied()).filter(|above| *above > k) {
                level[above] = level[above].max(level[k] + 1);
            }
        }
        let mut order: Vec<usize> = (0..stacks.len()).collect();
        order.sort_by_key(|k| level[*k]);
        let (mut lids, mut below): (Vec<usize>, std::collections::HashMap<usize, Vec<usize>>) = (vec![], Default::default());
        let cells = order.iter().map(|&k| {
            let (c, first) = (stacks[k], lids.len());
            for f in faces_out(c) {
                if place.get(&other(f, c)).is_some_and(|above| *above > k) {
                    below.entry(other(f, c)).or_default().push(lids.len());
                }
                lids.push(f);
            }
            Beside { cell: c, over: inside(c).filter(|&f| over[f]).collect(), below: below.remove(&c).unwrap_or_default(), lids: first..lids.len() }
        });
        let cells = cells.collect();
        let long = |f: usize| (2.0 - LONG * [own[f], nb[f]].map(|c| layers.thickness_over_length(m, f, c)).into_iter().fold(0.0, f64::max)).clamp(0.0, 1.0);
        let long = over.iter().enumerate().map(|(f, over)| if *over { long(f) } else { 0.0 }).collect();
        Some(Edges { over, long, cells, lids })
    }

    /// Whether a layer goes over a sharp edge through the inner face `f`.
    #[inline(always)]
    pub(crate) fn goes_over(&self, f: usize) -> bool {
        self.over[f]
    }

    /// The owner's share in what comes over each inner face, where the fluid has the velocity `u`, and the faces of a mesh that moves, or of its frame, sweep `sweeps` (volume by
    /// time): its part of the momentum that the two sides send there. ½ where no layer goes over an edge, and nearer to that between cells that are not long ([`LONG`]).
    pub(crate) fn senders(&self, m: &FvMesh, u: &[ScalarField; 3], sweeps: Option<&[f64]>) -> Vec<f64> {
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        // (as the wall sees it, which goes with the mesh, and how fast that goes)
        let at = |c: usize| -> (V3, f64) {
            let goes = sweeps.map_or([0.0; 3], |s| speed_of_mesh(m, c, s));
            (std::array::from_fn(|i| u[i].cells[c] - goes[i]), norm(goes))
        };
        let share = |f: usize| {
            let ((first, goes), (second, goes_too)) = (at(own[f]), at(nb[f]));
            0.5 + self.long[f] * (share_of_first(first, second, sf[f], ROUNDS * (goes + goes_too)) - 0.5)
        };
        crate::team::map(self.over.len(), crate::par::MIN_LEN, |f| if self.over[f] { share(f) } else { 0.5 })
    }

    /// Put into `push` how hard the pressure `p` pushes the fluid in the cells beside the edges: along the layer through their faces, and across it by its `slope`. On a face over an
    /// edge the pressure is that of the cell which the stream there goes to, by the shares `from` of the owners ([`Edges::senders`]). `rise` is how much it rises by over each face.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn push_beside(&self, m: &FvMesh, p: &ScalarField, rise: &[f64], slope: &[V3], jumps: Option<Jumps>, from: &[f64], push: &mut [V3]) {
        let Some(layers) = m.bent_layers() else { return };
        let (own, ni) = (m.mesh.owner(), m.n_internal());
        for c in self.cells.iter().map(|beside| beside.cell) {
            push[c] = layers.by_faces(m, slope[c], c, |f| {
                if f >= ni {
                    return if *p.bc_of(m, f) == Bc::Empty { 0.0 } else { rise[f] };
                }
                let part = if self.over[f] { from[f] } else { jumps.map_or_else(|| 1.0 - m.weight[f], |j| j.over(m, f)) };
                rise[f] * if own[f] == c { part } else { 1.0 - part }
            });
        }
    }

    /// Per inner face how far the side that sends counts for more than the other ([`LONG`]).
    #[cfg(feature = "gpu")]
    pub(crate) fn long(&self) -> &[f64] {
        &self.long
    }

    /// The faces that what passes goes out through.
    #[cfg(feature = "gpu")]
    pub(crate) fn lids(&self) -> &[usize] {
        &self.lids
    }

    /// The cells for the device, in whole numbers: where each stack of cells that hang together begins, and where the last one ends. Then for every cell, from the wall
    /// out, how many faces it has over the edge, lids of cells below it and lids of its own, and the number of the first of those. Then its faces over the edge, each
    /// with the cell behind it, the lids below, each with its number, and its own lids. A face is twice its number, and one more where the cell owns it.
    #[cfg(feature = "gpu")]
    pub(crate) fn stacks(&self, m: &FvMesh) -> Vec<Vec<u32>> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let of_lid: Vec<usize> = self.cells.iter().enumerate().flat_map(|(k, beside)| beside.lids.clone().map(move |_| k)).collect();
        // (the first cell of each stack)
        let mut first: Vec<usize> = (0..self.cells.len()).collect();
        let first_of = |first: &[usize], mut k: usize| {
            while first[k] != k {
                k = first[k];
            }
            k
        };
        for (k, beside) in self.cells.iter().enumerate() {
            for &lid in &beside.below {
                let (a, b) = (first_of(&first, k), first_of(&first, of_lid[lid]));
                first[a.max(b)] = a.min(b);
            }
        }
        let mut stacks: std::collections::BTreeMap<usize, Vec<u32>> = Default::default();
        for (k, Beside { cell, over, below, lids }) in self.cells.iter().enumerate() {
            let c = *cell;
            let side = |f: usize| (2 * f + usize::from(own[f] == c)) as u32;
            let row = stacks.entry(first_of(&first, k)).or_default();
            row.extend([over.len(), below.len(), lids.len(), lids.start].map(|x| x as u32));
            row.extend(over.iter().flat_map(|&f| [side(f), if own[f] == c { nb[f] } else { own[f] } as u32]));
            row.extend(below.iter().flat_map(|&k| [side(self.lids[k]), k as u32]));
            row.extend(self.lids[lids.clone()].iter().map(|f| side(*f)));
        }
        stacks.into_values().collect()
    }

    /// What [`Edges::push_beside`] needs on the device, in whole numbers and in vectors. First where each cell begins. Then for every cell its number, how many faces it has and the
    /// number of its first vector, and for each of these faces what lies behind it, a cell or after the last cell a face of the boundary, and, where a layer goes over an edge
    /// through it, twice its number and one more where the cell owns it, else `u32::MAX`. The first vector of a cell is the normal of its layer. The others say how hard a
    /// pressure that is 1 higher behind the face pushes along the layer.
    #[cfg(feature = "gpu")]
    pub(crate) fn pushes(&self, m: &FvMesh) -> (Vec<u32>, Vec<V3>) {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let layers = m.bent_layers().expect("the edges lie under layers that bend");
        let (mut begins, mut rows, mut vectors) = (vec![], vec![], vec![]);
        for c in self.cells.iter().map(|beside| beside.cell) {
            let n = layers.normal(c);
            let faces: Vec<usize> = m.mesh.cell_faces(c).iter().copied().filter(|&f| f < ni || m.boundary_kind(f) != PatchKind::Empty).collect();
            begins.push(self.cells.len() + rows.len());
            rows.extend([c, faces.len(), vectors.len()]);
            vectors.push(n);
            for f in faces {
                let (mine, edge) = (own[f] == c, f < ni && self.over[f]);
                let part = match mine {
                    _ if edge || f >= ni => 1.0,
                    true => 1.0 - m.weight[f],
                    false => m.weight[f],
                };
                let (a, out) = (m.area_seen_by(f, c), if mine { part } else { -part } / m.mesh.cell_volumes()[c]);
                let off = dot(a, n);
                vectors.push([0, 1, 2].map(|k| out * (a[k] - off * n[k])));
                let behind = match mine {
                    true if f >= ni => m.n_cells() + f - ni,
                    true => nb[f],
                    false => own[f],
                };
                rows.extend([behind, if edge { 2 * f + usize::from(mine) } else { u32::MAX as usize }]);
            }
        }
        (begins.into_iter().chain(rows).map(|x| x as u32).collect(), vectors)
    }

    /// What passes the corners of the cells behind the edges, where `flux` carries the velocity `u`.
    pub(crate) fn passing(&self, m: &FvMesh, flux: &[f64], u: &[ScalarField; 3]) -> Passing {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let mut passing = vec![(0.0, [0.0; 3]); self.lids.len()];
        for beside in &self.cells {
            let c = beside.cell;
            let leaves = |f: usize| if own[f] == c { flux[f] } else { -flux[f] };
            let (mut much, mut brings): (f64, V3) = (0.0, [0.0; 3]);
            let mut comes = |so_much: f64, with: V3| {
                much += so_much;
                (0..3).for_each(|i| brings[i] += so_much * with[i]);
            };
            for &f in beside.over.iter().filter(|f| leaves(**f) < 0.0) {
                let o = if own[f] == c { nb[f] } else { own[f] };
                comes(-leaves(f), std::array::from_fn(|i| u[i].cells[o]));
            }
            for &k in &beside.below {
                let (share, with) = passing[k];
                comes(share * flux[self.lids[k]].abs(), with);
            }
            let goes: f64 = self.lids[beside.lids.clone()].iter().map(|f| leaves(*f).max(0.0)).sum();
            if much > 0.0 && goes > 0.0 {
                let passes = ((much / goes).min(1.0), brings.map(|x| x / much));
                for k in beside.lids.clone().filter(|k| leaves(self.lids[*k]) > 0.0) {
                    passing[k] = passes;
                }
            }
        }
        passing
    }

    /// Give what `passing` says its own velocity in the equation of the component `i` of `u`, whose `source` has what `flux` carries of it by a scheme that gives
    /// the face `f` so much beyond the value of its upwind cell `up`: `beyond(f, up)`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn let_pass(&self, m: &FvMesh, flux: &[f64], u: &ScalarField, i: usize, passing: &Passing, beyond: impl Fn(usize, usize) -> f64, source: &mut [f64]) {
        for (&f, (share, with)) in self.lids.iter().zip(passing).filter(|(_, (share, _))| *share > 0.0) {
            let (p, n) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
            let up = if flux[f] >= 0.0 { p } else { n };
            let more = flux[f] * share * (with[i] - u.cells[up] - beyond(f, up));
            source[p] -= more;
            source[n] += more;
        }
    }
}

/// The share of the first of two sides in what comes through the face with the area vector `s`, which points from it to the second, where they have these velocities. None
/// under `nothing` counts.
fn share_of_first(first: V3, second: V3, s: V3, nothing: f64) -> f64 {
    let most = (norm(first) + norm(second) + nothing) * norm(s);
    if most == 0.0 {
        return 0.5;
    }
    let [sent, back] = [dot(first, s), -dot(second, s)].map(|x| (x.max(0.0) / most).powi(2));
    (sent + 0.5 * LEAST * LEAST) / (sent + back + LEAST * LEAST)
}

/// How fast a mesh that moves, or its frame, goes in the cell `c`, by what the faces sweep: what a velocity that does not spread is in the mean, ∫v dV, is ∮x v·dS.
fn speed_of_mesh(m: &FvMesh, c: usize, sweeps: &[f64]) -> V3 {
    let (centre, vol) = (m.mesh.cell_centres()[c], m.mesh.cell_volumes()[c]);
    let mut speed = [0.0; 3];
    for &f in m.mesh.cell_faces(c) {
        let (at, out) = match m.mesh.owner()[f] == c {
            true => (m.mesh.face_centres()[f], sweeps[f]),
            false => (m.mesh.coupled_face(f).map_or(m.mesh.face_centres()[f], |o| o.centre), -sweeps[f]),
        };
        (0..3).for_each(|i| speed[i] += out * (at[i] - centre[i]) / vol);
    }
    speed
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::octree::{generate, OctreeSpec, RefinementBox};

    /// Eight thin rows of cells and a thick one over a wall that turns by `turn` degrees half-way along, away from the fluid where that is more than 0; with `lid` a
    /// second wall lies on the eight thin rows.
    fn round_an_edge(turn: f64, lid: bool) -> FvMesh {
        round_edges(&[turn], lid)
    }

    /// The same over a wall that makes all of these `turns`, one after the other from cell to cell.
    fn round_edges(turns: &[f64], lid: bool) -> FvMesh {
        layers_over(turns, lid, 0.125, 0.0)
    }

    /// How high the lines between the thin rows lie, from the wall out.
    fn height(line: i32) -> f64 {
        5e-4 * (1.2f64.powi(line) - 1.0) / 0.2
    }

    /// The same with cells of this `length` along the wall, whose rows turn less and less from the wall out at the middle of the edge: the top of the eighth by twice
    /// the angle `spread`, in degrees, less than the wall does.
    fn layers_over(turns: &[f64], lid: bool, length: f64, spread: f64) -> FvMesh {
        let rows = if lid { 8 } else { 9 };
        let mut mesh = BlockMesh::new_2d(16, rows, [0.0; 2], [1.0; 2], 0.1).build().unwrap();
        // where the wall is at the ends of the cells, and the way out from there, which halves the angle
        let (mut wall, mut at, mut up) = (vec![], [0.0; 2], 0.5 * turns.iter().sum::<f64>().to_radians());
        for i in 0..=16 {
            let half = 0.5 * (i + turns.len() / 2).checked_sub(8).and_then(|k| turns.get(k)).map_or(0.0, |t| t.to_radians());
            let halfway = up - half;
            wall.push((at, [-halfway.sin() / half.cos(), halfway.cos() / half.cos()]));
            up -= 2.0 * half;
            at = [at[0] + length * up.cos(), at[1] + length * up.sin()];
        }
        let points = mesh.points().iter().map(|p| {
            let (i, j) = ((p[0] * 16.0).round() as usize, (p[1] * rows as f64).round() as i32);
            let lower = if i == 8 { length * (spread * height(j.min(8)) / height(8)).to_radians().tan() } else { 0.0 };
            let height = height(j.min(8)) - lower + if j > 8 { 0.1 } else { 0.0 };
            let (at, out) = wall[i];
            [at[0] + height * out[0], at[1] + height * out[1], p[2]]
        });
        let points = points.collect();
        mesh.set_points(points);
        FvMesh::new(mesh)
    }

    /// The component `i` of a velocity: `before` in the eight columns before the edge and `behind` in those after it.
    fn velocity(m: &FvMesh, before: V3, behind: V3) -> [ScalarField; 3] {
        std::array::from_fn(|i| {
            let mut s = ScalarField::uniform(m, "u", 0.0, Bc::Fixed);
            s.cells.iter_mut().enumerate().for_each(|(c, x)| *x = if c % 16 < 8 { before[i] } else { behind[i] });
            s
        })
    }

    #[test]
    fn a_layer_goes_over_a_sharp_edge_through_the_sides_between_its_two_columns() {
        // (by how much the wall turns, whether another wall lies on the thin rows, and how many of them are at the edge)
        let turns = [(150.0, false, 5), (90.0, false, 8), (60.0, false, 8), (30.0, false, 8), (20.0, false, 0), (-90.0, false, 0), (90.0, true, 4), (-90.0, true, 4)];
        for (turn, lid, rows) in turns {
            let m = round_an_edge(turn, lid);
            let case = format!("the wall turns by {turn}, another on top {lid}");
            // (round 150 degrees the thick cells over the thin ones are so long that they are thin too: the upper rows belong to the other side of the mesh then)
            let thin = if turn > 140.0 { 9 } else { 8 };
            assert!((0..m.n_cells()).all(|c| m.in_bent_layer(c) == ((7..9).contains(&(c % 16)) && c / 16 < thin)), "{case}");
            // between two walls that go round a corner together the edge belongs to the one that stands out, and the rows nearest to that
            let at = |row: usize| if turn > 0.0 { row < rows } else { (8 - rows..8).contains(&row) };
            assert_eq!(m.edges().is_some(), rows > 0, "{case}");
            let Some(edges) = m.edges() else { continue };
            for f in 0..m.n_internal() {
                let (a, b) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
                assert_eq!(edges.goes_over(f), b == a + 1 && a % 16 == 7 && at(a / 16), "{case}, from cell {a} to {b}");
            }
            // from the wall out, row by row, each through one lid to the next
            assert_eq!(edges.cells.len(), 2 * rows, "{case}");
            for (k, beside) in edges.cells.iter().enumerate() {
                let from_the_wall = if turn > 0.0 { beside.cell / 16 } else { 7 - beside.cell / 16 };
                assert_eq!((from_the_wall, beside.over.len(), beside.below.len(), beside.lids.len()), (k / 2, 1, usize::from(k > 1), 1), "{case}, cell {}", beside.cell);
            }
        }
    }

    #[test]
    fn something_round_in_coarse_cells_has_no_edges() {
        // (the turns of the wall from cell to cell, and which of them are edges)
        let cases: [(&[f64], &[usize]); 6] =
            [(&[40.0], &[0]), (&[40.0, 40.0], &[]), (&[40.0, 40.0, 40.0], &[]), (&[15.0, 40.0, 15.0], &[1]), (&[25.0, 40.0, 25.0], &[]), (&[65.0, 65.0], &[0, 1])];
        for (turns, sharp) in cases {
            let m = round_edges(turns, false);
            let first = 7 - turns.len() / 2;
            let edges: Vec<usize> =
                (0..m.n_internal()).filter(|&f| m.edges().is_some_and(|e| e.goes_over(f)) && m.mesh.owner()[f] < 16).map(|f| m.mesh.owner()[f] - first).collect();
            assert_eq!(edges, sharp, "turns of {turns:?}");
        }
    }

    #[test]
    fn rows_that_spread_out_from_an_edge_go_over_it_while_they_turn_as_the_wall_does() {
        // (as the lines of a mesh do round the trailing edge of a blade that is cut off straight)
        let m = layers_over(&[90.0], false, 0.02, 17.5);
        let (layers, edges) = (m.bent_layers().unwrap(), m.edges().unwrap());
        let mut over = vec![];
        for row in 0..8 {
            let (a, b) = (16 * row + 7, 16 * row + 8);
            let turned = dot(layers.normal(a), layers.normal(b)).abs().acos().to_degrees();
            let f = (0..m.n_internal()).find(|&f| [m.mesh.owner()[f], m.mesh.neighbour()[f]] == [a, b]).unwrap();
            over.push((turned, edges.goes_over(f)));
            assert_eq!(edges.goes_over(f), turned > FOLLOWS * over[0].0, "row {row} turns by {turned} degrees");
        }
        assert!(over[0].1 && !over[7].1 && over[7].0 > BLUNT && over.iter().any(|(turned, over)| *turned > SHARP && !over), "{over:?}");
    }

    #[test]
    fn short_cells_at_an_edge_have_the_mean_of_its_two_sides() {
        let m = layers_over(&[90.0], false, 0.004, 0.0);
        let senders = m.edges().unwrap().senders(&m, &velocity(&m, [1.0, 1.0, 0.0], [0.0; 3]), None);
        let mut shares = vec![];
        for row in 0..8 {
            let f = (0..m.n_internal()).find(|&f| m.mesh.owner()[f] == 16 * row + 7 && m.mesh.neighbour()[f] == 16 * row + 8).unwrap();
            assert!(m.edges().unwrap().goes_over(f));
            // (between the lines at the heights a and b, which are longer than the wall by as much. The wall goes up by 45 degrees before the edge)
            let (a, b) = (height(row as i32), height(row as i32 + 1));
            let thick = (b - a) * (0.004 + 0.5 * (a + b)) / (0.004 + b);
            let (side, centre) = (m.mesh.face_centres()[f], m.mesh.cell_centres()[16 * row + 7]);
            let length = 2.0 * std::f64::consts::FRAC_1_SQRT_2 * (side[0] - centre[0] + side[1] - centre[1]);
            let long = (2.0 - LONG * thick / length).clamp(0.0, 1.0);
            // (the stream comes along the wall before the edge, and through the face by half its momentum)
            let all = (0.5 + 0.5 * LEAST * LEAST) / (0.5 + LEAST * LEAST);
            assert!((senders[f] - 0.5 - long * (all - 0.5)).abs() < 1e-4, "row {row}: {} where {long} of the rule holds", senders[f]);
            shares.push(long);
        }
        assert!(shares[0] == 1.0 && shares[7] < 0.9, "{shares:?}");
    }

    #[test]
    fn where_the_stacks_on_two_walls_meet_half_way_there_is_no_edge() {
        // (boxes twenty times as long as high, finer ones below, with every point inside moved a little: in the middle cells of the stacks on the floor lie beside some of
        // those under the ceiling, whose normals point the other way)
        let mut spec = OctreeSpec::new([0.0; 3], [6.0; 3], 1.0);
        spec.boxes = vec![RefinementBox { min: [0.0; 3], max: [6.0, 6.0, 2.9], size: 0.5 }];
        let mut mesh = generate(&spec).unwrap().mesh;
        let mut seed = 7936u64;
        let mut moved = |x: f64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let by = 0.2 * ((seed >> 33) as f64 / (1u64 << 30) as f64 - 1.0);
            if !(1e-9..6.0 - 1e-9).contains(&x) {
                x
            } else {
                x + by
            }
        };
        let points = mesh.points().iter().map(|p| p.map(&mut moved)).map(|[x, y, z]| [x, y, z / 20.0]).collect();
        mesh.set_points(points);
        let m = FvMesh::new(mesh);
        assert!((0..m.n_cells()).any(|c| m.in_bent_layer(c)) && m.edges().is_none());
    }

    #[test]
    fn the_stream_over_an_edge_is_that_of_the_side_which_sends_it() {
        let m = round_an_edge(90.0, false);
        let edges = m.edges().unwrap();
        let share = |before: V3, behind: V3, sweeps: Option<&[f64]>| {
            let senders = edges.senders(&m, &velocity(&m, before, behind), sweeps);
            assert!((0..m.n_internal()).all(|f| edges.goes_over(f) || senders[f] == 0.5));
            let of: Vec<f64> = (0..m.n_internal()).filter(|f| edges.goes_over(*f)).map(|f| senders[f]).collect();
            assert!(of.iter().all(|w| (w - of[0]).abs() < 1e-9), "{of:?}");
            of[0]
        };
        // the wall goes up by 45 degrees to the edge and down by 45 behind it: what comes straight through the face between the two sides goes along x
        let cases = [
            ("a stream from before the edge, and slow fluid behind", [1.0, 1.0, 0.0], [-0.1, 0.1, 0.0], 0.98..1.0),
            ("the same from behind", [0.1, 0.1, 0.0], [-1.0, 1.0, 0.0], 0.0..0.02),
            ("two streams that meet at the edge", [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], 0.5..0.5),
            ("two that leave it", [-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], 0.5..0.5),
            ("one along the edge", [0.0, 0.0, 1.0], [0.0, 0.0, 0.9], 0.5..0.5),
            ("nothing that moves", [0.0; 3], [0.0; 3], 0.5..0.5),
        ];
        for (case, before, behind, range) in cases {
            let w = share(before, behind, None);
            assert!(w > range.start - 1e-9 && w < range.end + 1e-9, "{case}: {w}");
            // and on a mesh that goes with any speed, where the fluid goes that much faster
            let speed = [30.0, -20.0, 5.0];
            let sweeps: Vec<f64> = m.mesh.face_areas().iter().map(|s| dot(speed, *s)).collect();
            let with = |v: V3| [0, 1, 2].map(|i| v[i] + speed[i]);
            let moving = share(with(before), with(behind), Some(&sweeps));
            assert!((moving - w).abs() < 1e-6, "{case}, on a mesh that moves: {moving} for {w}");
        }
    }

    #[test]
    fn the_pressure_over_an_edge_is_that_of_the_side_which_the_stream_goes_to() {
        let m = round_an_edge(90.0, false);
        let edges = m.edges().unwrap();
        let (before, behind) = (3.0, 1.0);
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        p.cells.iter_mut().enumerate().for_each(|(c, x)| *x = if c % 16 < 8 { before } else { behind });
        p.update_boundary(&m, None);
        let (rise, steep) = (crate::grad::rises(&m, &p), vec![[7.0, 8.0, 0.0]; m.n_cells()]);
        for from_before in [1.0, 0.25, 0.0] {
            let mut push = vec![[0.0; 3]; m.n_cells()];
            edges.push_beside(&m, &p, &rise, &steep, None, &vec![from_before; m.n_internal()], &mut push);
            for beside in &edges.cells {
                let (c, f) = (beside.cell, beside.over[0]);
                let n = m.bent_layers().unwrap().normal(c);
                let part = if c % 16 == 7 { from_before } else { 1.0 - from_before };
                let through = m.mesh.face_areas()[f].map(|s| part * (behind - before) * s / m.mesh.cell_volumes()[c]);
                let along = |v: V3| [0, 1, 2].map(|i| v[i] - dot(v, n) * n[i]);
                let (is, should) = (along(push[c]), along(through));
                assert!((0..3).all(|i| (is[i] - should[i]).abs() < 1e-6), "cell {c}, {from_before}: {is:?} along the layer and not {should:?}");
                assert!((dot(push[c], n) - dot(steep[c], n)).abs() < 1e-9, "cell {c}, {from_before}: across the layer its slope pushes it");
            }
            assert!((0..m.n_cells()).filter(|c| edges.cells.iter().all(|b| b.cell != *c)).all(|c| push[c] == [0.0; 3]), "the others have nothing of this");
        }
    }

    #[test]
    fn a_pressure_that_falls_evenly_along_the_wall_pushes_both_sides_of_an_edge_along_it() {
        for turn in [90.0, 130.0] {
            let m = round_an_edge(turn, false);
            // (each column has an eighth of the wall, and at the edge its cells are longer further out)
            let falls = 2.0;
            let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
            p.cells.iter_mut().enumerate().for_each(|(c, x)| *x = -falls * ((c % 16) as f64 - 7.5) / 8.0);
            p.update_boundary(&m, None);
            let rise = crate::grad::rises(&m, &p);
            for from_before in [0.5, 1.0, 0.0] {
                let mut push = vec![[0.0; 3]; m.n_cells()];
                let none = vec![[0.0; 3]; m.n_cells()];
                m.edges().unwrap().push_beside(&m, &p, &rise, &none, None, &vec![from_before; m.n_internal()], &mut push);
                // from the middle between two cells to where the pressure over the edge is: half a cell on, or a whole one, or none
                for (column, up, part) in [(7, 0.5 * turn, from_before), (8, -0.5 * turn, 1.0 - from_before)] {
                    let along = [up.to_radians().cos(), up.to_radians().sin(), 0.0];
                    for row in 0..8 {
                        let (c, beyond) = (16 * row + column, 16 * row + 3 * column - 15);
                        let side = (0..m.n_internal()).find(|&f| [m.mesh.owner()[f], m.mesh.neighbour()[f]] == [c.min(beyond), c.max(beyond)]).unwrap();
                        let long = m.mesh.cell_volumes()[c] / norm(m.mesh.face_areas()[side]);
                        let (is, should) = (push[c], -falls * (0.5 + part) * 0.125 / long);
                        let off = (0..3).map(|i| (is[i] - should * along[i]).abs()).fold(0.0, f64::max);
                        assert!(off < 0.05 * falls, "a turn of {turn}, {from_before} from before the edge, column {column}, row {row}: {is:?} and not {should} along {along:?}");
                    }
                }
            }
        }
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn a_stack_of_cells_goes_to_the_device_from_the_wall_out() {
        let m = round_an_edge(90.0, false);
        let edges = m.edges().unwrap();
        let stacks = edges.stacks(&m);
        assert_eq!(stacks.len(), 2, "one before the edge and one behind it");
        for (column, mut row) in [7usize, 8].into_iter().zip(stacks.iter().map(|s| &s[..])) {
            let other = 15 - column;
            for level in 0..8 {
                let (cell, below) = (16 * level + column, usize::from(level > 0));
                let sides = |f: u32, c: usize| (f as usize / 2, m.mesh.owner()[f as usize / 2] == c, f % 2 == 1);
                assert_eq!(row[..3], [1, below as u32, 1], "column {column}, level {level}");
                let lid = row[3] as usize;
                let (f, owns, says) = sides(row[4], cell);
                assert!(edges.goes_over(f) && owns == says && row[5] as usize == 16 * level + other, "column {column}, level {level}: {row:?}");
                if level > 0 {
                    let (f, owns, says) = sides(row[6], cell);
                    assert!(edges.lids()[row[7] as usize] == f && owns == says && m.mesh.owner()[f] == cell - 16, "column {column}, level {level}: {row:?}");
                }
                let (f, owns, says) = sides(row[6 + 2 * below], cell);
                assert!(edges.lids()[lid] == f && owns == says && m.mesh.neighbour()[f] == cell + 16, "column {column}, level {level}: {row:?}");
                row = &row[7 + 2 * below..];
            }
            assert!(row.is_empty(), "column {column}: {row:?} is left");
        }
    }

    #[test]
    fn what_comes_over_an_edge_goes_on_with_the_velocity_that_it_came_with() {
        let (m, u) = (round_an_edge(90.0, false), |x: f64, y: f64| [x, y, 0.0]);
        let edges = m.edges().unwrap();
        // the stream comes along the one side, faster from row to row, and goes round the corner through the lids of the cells on the other, where the fluid comes up slowly
        let (stream, slow) = (u(3.0, 1.0), u(0.1, 0.2));
        let velocity = velocity(&m, stream, slow);
        let over = |row: usize| 1.0 + row as f64;
        let lid = |row: usize| (0..=row).map(over).sum::<f64>();
        for (so_much, share) in [(1.0, 1.0), (0.8, 1.0), (2.0, 0.5), (-1.0, 0.0)] {
            let mut flux = vec![0.0; m.mesh.n_faces()];
            for (f, flux) in flux.iter_mut().enumerate().take(m.n_internal()) {
                let (a, b) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
                match b - a {
                    1 if a % 16 == 7 && a / 16 < 8 => *flux = over(a / 16),
                    16 if a % 16 == 8 && a / 16 < 8 => *flux = so_much * lid(a / 16),
                    _ => {}
                }
            }
            let passing = edges.passing(&m, &flux, &velocity);
            let (mut source, scheme) = (vec![0.0; m.n_cells()], 0.25);
            edges.let_pass(&m, &flux, &velocity[0], 0, &passing, |_, _| scheme, &mut source);
            let mut gets = vec![0.0; m.n_cells()];
            for (&f, (part, with)) in edges.lids.iter().zip(&passing) {
                let (a, b) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
                if a % 16 < 8 {
                    assert_eq!(*part, 0.0, "nothing comes over the edge to the cells before it");
                    continue;
                }
                let row = a / 16;
                // (what does not pass has left the cells below through their lids, and comes up with their fluid. With less going out than comes in, all that goes out passes)
                assert!((part - share).abs() < 1e-12, "row {row}, {so_much}: {part} of it passes, and not {share}");
                assert!(share == 0.0 || (0..3).all(|i| (with[i] - stream[i]).abs() < 1e-12), "row {row}, {so_much}: {with:?}");
                let more = flux[f] * part * (stream[0] - slow[0] - scheme);
                (gets[a], gets[b]) = (gets[a] - more, gets[b] + more);
            }
            assert!(source.iter().zip(&gets).all(|(a, b)| (a - b).abs() < 1e-12 * 36.0), "{so_much}: {source:?}");
        }
    }

    #[test]
    fn no_side_of_an_edge_sees_the_other() {
        let m = round_an_edge(90.0, false);
        let layers = m.bent_layers().unwrap();
        for beside in &m.edges().unwrap().cells {
            let (c, before) = (beside.cell, beside.cell % 16 == 7);
            let slope = |over: f64| {
                let [mut s, ..] = velocity(&m, [1.0, 0.0, 0.0], [over, 0.0, 0.0]);
                if !before {
                    s.cells.iter_mut().for_each(|x| *x = 1.0 + over - *x);
                }
                layers.slope(&m, &s, [0.0; 3], c, |_, o| s.cells[o])
            };
            let (near, far) = (slope(0.9), slope(-30.0));
            assert!((0..3).all(|i| (near[i] - far[i]).abs() < 1e-9), "cell {c}: {near:?} and {far:?}");
        }
    }
}
