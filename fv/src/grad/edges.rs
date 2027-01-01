// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where a wall turns sharply away from the fluid, as at the back of a car or at the trailing edge of a wing, the thin cells on its two sides are not one layer.
//!
//! The stream that comes along the one side does not follow the other. It goes straight on: through the side between the cells before the edge and those behind it,
//! through a corner of these, and out through their lids. The cells behind the edge are up to hundreds of times as long as they are thick, and next to none of
//! their fluid is in that stream. But a cell has one velocity only, here that of the slow fluid that goes round behind the edge. With the rules for a layer that
//! goes on ([`super::layers`]) the two sides were taken for one:
//!
//! * The last cells before the edge saw a slope along the layer from the stream to the slow fluid, and what they sent over the edge had the mean of the two
//!   velocities. A third of the stream was pressed out through their lids, and the pressure there was too high.
//! * What goes through a face without the push of the pressure, HbyA (`Simple::face_flux_with`), was the mean of a stream along the wall and of a fluid that
//!   next to stands still. The pressure had to draw the rest through: on the wall just behind the edge it was three times as low as it should be.
//! * What came over the edge was mixed with the slow fluid and went out through the lid with the velocity of that. The stream had lost most of its speed where it
//!   left the wall.
//!
//! So at a face that a layer goes over a sharp edge through ([`Edges::goes_over`])
//!
//! * no side sees the other. The slope along the layer counts the cell's own value there ([`super::layers::BentLayers::slope`]), and every scheme gives what goes
//!   over the edge the value of the cell that it comes from;
//! * HbyA goes out as the velocity of the one cell says and in as that of the other does, each for itself;
//!
//! and in the cells behind the edge, from the wall out, as much as came in over it, there or in the cells below, goes out through the lid with the velocity that it
//! came with ([`Edges::passing`]). The rest has that of the cell.
//!
//! On a step down of 80 degrees with cells an eighth of its height along the wall the force on the step is 0.371 then, where it was 0.404. Cells that resolve the
//! friction layer at the edge give 0.320. With layers an eighth as thick it is 0.382. On a ramp up of 85 degrees it is 1.34 and was 1.39, against 1.31. A section of
//! a wing with a blunt trailing edge has a drag of 0.0092, and had 0.0102. Cells half as large give 0.0081 to 0.0085.
//!
//! Tried and left out: HbyA that goes to the faces of these cells by the slopes of the least squares, as in all other cells. It gave the step 0.330. But those slopes
//! take what changes across the layer for a change along it, and the flow round a cube and a wing was lost in 30 iterations where the cells at the edge are a hundred
//! times as long as thick and more.

use super::layers::BentLayers;
use crate::field::ScalarField;
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;

/// The wall turns away from the fluid at a sharp edge where the cosine between the normals of the widest faces of two thin cells beside each other is less than this:
/// 62 degrees. Over an edge that turns less the layer goes on as one. A ramp up of 60 degrees has a force of 0.92 then, 0.77 with these rules, and 0.99 where the
/// friction layer is resolved. At 75 degrees it is 1.22 as one layer and 1.11 with them, against 1.19, and at 85 degrees 1.39 and 1.34, against 1.31. With what
/// passes the corner counted from 30 degrees on, the force on a ramp down of 35 swung between 0.18 and 0.45 without end.
const EDGE: f64 = 0.47;

/// The sharp edges of the walls under the thin cells of layers that bend ([`EDGE`]).
#[derive(Clone, Debug)]
pub(crate) struct Edges {
    /// Per inner face whether a layer goes over such an edge through it.
    over: Vec<bool>,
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
                    up[o] = sign(dot(away, layers.normal(o)));
                    stacks.push(o);
                }
            }
        }
        // (the layer goes on down the other side of the edge, seen from the wall)
        let turns = |c: usize, f: usize| {
            let o = other(f, c);
            let down = dot(m.delta_from(f, c), out(&up, c)) < 0.0;
            down && super::layers::thin(m, o).is_some_and(|(wide, _)| dot(m.area_seen_by(wide, o), layers.normal(c)).abs() < EDGE * norm(m.mesh.face_areas()[wide]))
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
        Some(Edges { over, cells, lids })
    }

    /// Whether a layer goes over a sharp edge through the inner face `f`.
    #[inline(always)]
    pub(crate) fn goes_over(&self, f: usize) -> bool {
        self.over[f]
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use fluidcraft_mesh::block::BlockMesh;

    /// Eight thin rows of cells and a thick one over a wall that turns by `turn` degrees half-way along, away from the fluid where that is more than 0; with `lid` a
    /// second wall lies on the eight thin rows.
    fn round_an_edge(turn: f64, lid: bool) -> FvMesh {
        let rows = if lid { 8 } else { 9 };
        let mut mesh = BlockMesh::new_2d(16, rows, [0.0; 2], [1.0; 2], 0.1).build().unwrap();
        let half = 0.5 * turn.to_radians();
        let points = mesh.points().iter().map(|p| {
            let (i, j) = ((p[0] * 16.0).round() - 8.0, (p[1] * rows as f64).round());
            let height = 5e-4 * (1.2f64.powf(j.min(8.0)) - 1.0) / 0.2 + if j > 8.0 { 0.1 } else { 0.0 };
            // (seen from the edge, with the line that halves it straight up)
            let (side, along) = (i.signum(), i.abs() / 8.0);
            let out = if i == 0.0 { [0.0, 1.0 / half.cos()] } else { [side * half.sin(), half.cos()] };
            [side * along * half.cos() + height * out[0], -along * half.sin() + height * out[1], p[2]]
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
        for (turn, lid, rows) in [(90.0, false, 8), (65.0, false, 8), (60.0, false, 0), (20.0, false, 0), (-90.0, false, 0), (90.0, true, 4), (-90.0, true, 4)] {
            let m = round_an_edge(turn, lid);
            let case = format!("the wall turns by {turn}, another on top {lid}");
            assert!((0..m.n_cells()).all(|c| m.in_bent_layer(c) == ((7..9).contains(&(c % 16)) && c / 16 < 8)), "{case}");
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
