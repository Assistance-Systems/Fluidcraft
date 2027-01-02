// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure on the sides of a cell where nobody gives it: walls, symmetry planes, and sides that fluid goes through at a given speed.
//!
//! The equations took it from the cell beside, by its slope along the side. But where the flow bends round a wall the pressure also
//! rises across the cell, by ρ u²/R times its height, and this is what turns the fluid in it. So it does where a wall pushes the
//! fluid along, and where what comes in at an inlet goes faster and faster. Half of that rise lies between the centre of the cell and
//! the side, and without it the cell got half of the push. Water beside a shaft lost 17 to 27 % of its speed in less than half a turn
//! (`tests/turned_by_walls.rs`), and in a closed box that is pushed sideways the water at the walls had half of the speed of the box
//! or less (`tests/moving.rs`).
//!
//! What the pressure has on a face over the value from the cell is one number for each of them, `Simple::walls`. The slope in the cell
//! has it too, along the normal of the face ([`grad::slopes_of_rises`]).
//!
//! **On a closed side** the momentum of the cell cannot tell what it is, but the fluxes through its other faces can. They say how
//! fast the fluid in the cell goes along the normal of the side ([`beside_a_wall`]), and the pressure there is what keeps the velocity of
//! the cell at that. The number is kept from iteration to iteration, and follows after every pressure solve by what the two
//! velocities differ.
//!
//! - What a steady run holds a cell back with is not for the wall to overcome. The relaxation keeps the cell to its latest velocity,
//!   and where the fluid is held back a lot ([`super::steady`]) it takes a push far larger than the forces that are there to bring
//!   it to the new one of the fluxes. That push would last for the next iteration, whose fluxes answer it: in a room with a warm
//!   floor it changed its sign and grew fourfold from one iteration to the next, up to 5 m/s. So the wall gets the push that the
//!   cell would need if what holds it back held it to the velocity it has now.
//! - Friction can hold the cell away from what its fluxes say. From the side to the next face along the normal the fluid goes over from
//!   the speed of the side to that of the face. It does so evenly when nothing else acts on it, and the cell goes with the mean of the
//!   two, as the fluxes say. But where the cell is far longer that way than across, friction brings the fluid to the speed of what is
//!   beside it on the first bit of the way, and the cell goes with that. With friction alone the fluxes have a share of tanh(λ/2)/(λ/2)
//!   in how it goes, λ² = kH²/ν, H being the length of the cell along the normal and k what friction through its other faces does per
//!   time. That is about 12/(12 + λ²), or 4 L/(4 L + A) with what friction does along the normal, L, and across it, A. What
//!   comes in and is to be turned counts with L. A lid that a jet came out of had to hold the cells next to the jet, 300 times as high
//!   as wide, at half of its speed. That took 100 times the pressure that the jet could make, and the run was lost (`tests/openings.rs`).
//! - The faces of a cell that look the same way are one side, and only a side that closes more than half of the cell counts. The way
//!   a sliver or a folded cell goes along the wall is not for the one small face to say that leans. Friction and the edges, too, have the cell go as they
//!   do along the normal of the side. The cells of a mesh that is cut to a cylinder have walls that bend by 3° in the middle, and by its own normal
//!   each half of one asked for another velocity of the same fluid. The pressure on the one then rose and on the other fell in every iteration, without end.
//! - Fluid that comes over a sharp edge, where the wall turns away from it by more than 45°, has left the wall there, and the wall behind
//!   the edge does not turn it. It goes on through the cell with the velocity that it brings. Its fluxes alone say half of that along the normal,
//!   for nothing goes through the side, and a cell held to them had a suction on the side that drew the stream round the edge: a plate across the
//!   stream had 5.6 % too little drag on eight cells (`tests/turned_by_walls.rs`), and a stirred tank took 11 % too little power.
//! - What friction and an edge give the cell beyond its fluxes has inertia. In a run in time the cell goes on with what it had of that, and what is new
//!   comes in as fast as the fluid in the cell is changed. Given at once it takes a push that grows as the step gets shorter: the drag of the plate
//!   jumped by half of itself and more from one step to the next with steps of a hundredth of the time that the stream takes through a cell.
//! - A run in time wants the same push after every round of a step, and the push hangs on the fluxes while they hang on it. So it is found
//!   before the pressure is solved for, with the pressure as it is ([`Simple::foresee_closed_sides`]), and once more with the fluxes that the pressure
//!   leaves. Found at the end alone it was a round late, and a step in a closed box took up to 2½ times as many rounds (`tests/turned_by_walls.rs`).
//! - The cells of a crushed stack ([`FvMesh::crushed`]) have no closed sides. Their pressure is that of the cell over the stack, and they are too thin for the flow to
//!   bend in them. What one of them goes like along the wall says nothing about its fluxes, which come and go across the stack: a push from these answered itself, and
//!   noise in water at rest in a stack on a propeller's blade grew twofold in every round of a time step.
//! - Nor has a cell with a face that the way to the next cell lies along rather than across, as in rows of flat cells laid like bricks. What the pressure
//!   does to the flow through such a face hangs on its slope along the face, which has the push on the wall in it, more than on the two cells: with flat bricks
//!   100 times as long as high along a wall, noise in water at rest grew by half and more in an iteration.
//! - Nor is there one along which a cell leans on the next ([`LEANS`]). The narrow sides of flat cells that lie on each other like bricks are such. What the pressure sends
//!   through the wide faces there hangs on its slope along them too, and the push on the narrow side is in that slope. It comes in below and goes out above,
//!   beside each other, which is a velocity along the normal of the side. The cell was held to that and pushed the more, and where the slanted part of what goes
//!   through a face is limited ([`ops::limited`]) it even came back with the other sign. An even stream through the cells of an octree pressed flat, 12 to 33 times as
//!   wide as thick, was lost in 21 of 176 runs, and noise in flat bricks of light and heavy fluid grew a hundredfold in 30 steps.
//! - In a cell with few sides the push on a wall is not all that comes of it. The slope in a tetrahedron has it too, and with that the pressure on the other faces
//!   changes and what goes through them, until the pressure in the cell has answered that as much goes out as in. With the push on the wall alone set to what the cell
//!   lacked, a round left up to as much wrong again in one fluid, and up to 3.8 times as much where light fluid lies beside heavy. There the rounds ran away from each
//!   other ([`crate::grad::jumps`]). So the wall gets no more than is left to get when all of this is counted ([`ClosedSides::count_what_follows`]).
//! - Nor does it get more than the cell lacks where a part of the push seems to be lost again. That is reckoned with the cells beside at rest, and they are not. The last
//!   prism of a stack that leans by 45° against another wall seemed to lose half of it. With twice the push it went half as far again the other way in every iteration,
//!   and that one cell was enough to lose a car on 668 000 tetrahedra and prisms. And two such cells beside each other push each other as well, so each gets three
//!   quarters at a time ([`AT_A_TIME`]).
//! - A third side that looks along the plane of the two before it has nothing new to say, as in a pipe of prisms with three walls round it. Nothing but the pressure on
//!   all three together can push the fluid out of that plane, and it takes a push thousands of times as large where they are almost even. Noise in such a pipe grew
//!   sixfold in an iteration (`tests/noise_dies_out.rs`).
//! - It takes away noise along symmetry planes in slow steady runs too: with a relaxation of 0.1 that grew by 6 % an iteration on
//!   tetrahedra four times as long as high, for the pressure on the plane did work that no flux answered.
//!
//! **On a side with a given speed** it is what changes that speed, ρ dU/dt times the way across the cell, and nothing in a steady run.
//! The rule for closed sides holds there too, and makes a stream against a wall twice as exact on boxes. But a stream that comes
//! in brings its momentum along, and with a pressure of its own on every face nothing says any longer how much of it one part of the
//! stream has over the next: noise grew in 50 of 234 streams through stretched and uneven cells, against 9 without it.

use super::resistance::{velocity_with, way_to};
use super::Simple;
use crate::field::{Bc, ScalarField};
use crate::grad::jumps::Jumps;
use crate::matrix::LduMatrix;
use crate::turbulence::TurbBc;
use crate::{grad, ops, FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use std::collections::BTreeMap;

/// Faces of a cell with normals closer to each other than this (the cosine of 45°) are one side of it.
const SAME_WAY: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// A side counts when it closes more than this share of the cell, as the cell is seen from there.
const CLOSES: f64 = 0.5;

/// A cell has no closed sides where the way to one of the cells next to it goes at less than this (the cosine of 84°) through the face between them.
const ACROSS: f64 = 0.1;

/// A side of a cell with six faces or more does not count where the way to one of the cells next to it goes more than this times as far along the normal of the side as
/// across the face between them, beyond what that face leans itself: in flat cells ([`FvMesh::thin_boxes`]), and in all others. (In a column of cells that lean one way
/// the push comes back in the next iteration as this squared times α²/(1 − α) of itself, where α is the relaxation of the momentum: 0.7 of it in flat cells with 0.9.
/// Cells laid like bricks lean by half their length over their height, and are no flat cells by their widest face, which covers a part of the next cell only. Six times
/// as long as high they have 3.)
const LEANS: [f64; 2] = [0.3, 3.0];

/// A third side of a cell counts where its normal goes at least this far (the sine of 17°) out of the plane of the two before it. In an even tetrahedron it goes 0.8.
const OUT_OF_THE_PLANE: f64 = 0.3;

/// What a cell with fewer than six faces gets in an iteration, or in a round of a time step, of the push that its closed sides lack. The rest comes in the next. In one
/// of 150 pieces cut at random from the tetrahedra and prisms round a car, noise in air at rest doubled in every step of a millisecond with all of it at once, and in none
/// with 0.8 or less.
const AT_A_TIME: f64 = 0.75;

/// How many times friction along the normal of a side counts against that across it ([`Simple::hold_at_closed_sides`]).
pub(crate) const LENGTHWISE: f64 = 4.0;

/// A push of less than this many times the last digit of the pressure around a cell is not one: fluid at rest would never quite come
/// to rest with it.
pub(crate) const ROUNDING: f64 = 8.0;

/// A push is foreseen ([`Simple::foresee_closed_sides`]) where what it changes the fluxes by leaves at least this much of it. An even cell that is closed on three
/// sides has 0.46 left. In a cell where little is left the push asks for itself again, and noise in water at rest grew twofold in a round.
pub(crate) const LEAST_LEFT: f64 = 0.4;

/// The closed sides of the cells.
pub(crate) struct ClosedSides {
    /// The cells that have one, in order.
    cells: Vec<usize>,
    faces: Vec<ClosedFace>,
    /// Where the faces of each cell begin, and at the end how many there are.
    first: Vec<usize>,
    /// What only a run in time needs of them.
    in_time: Option<InTime>,
    /// The shape of the mesh that all of this is for ([`FvMesh::shape`]).
    shape: u64,
}

/// A face of a closed side.
struct ClosedFace {
    /// The face, counted from the first on the boundary.
    b: usize,
    /// The cell behind it, as its place in [`ClosedSides::cells`].
    cell: usize,
    /// The unit normal of the side that it is a face of, the way that the face looks.
    side: V3,
    /// What a push on the fluid in the cell asks of the pressure on the face: the push's part along the normals of the sides is
    /// Σ (asks·push) S over them.
    asks: V3,
    /// What the pressure on the face has to rise by for that push: the same, or what is left of it where the other faces push too then
    /// ([`ClosedSides::count_what_follows`]).
    rises: V3,
    /// How many times its area the pressure there pushes the fluid with.
    pushes: f64,
    /// The faces inside the mesh that let fluid into the cell over a sharp edge of the side, each with 1 where the edge is that of a wall that looks the way of
    /// this face, −1 where it looks the other way, and 0 for one that ends on edges of both.
    over: Vec<(usize, f64)>,
}

/// What a run in time needs of the faces of closed sides, one after the other in the order of [`ClosedSides::faces`].
struct InTime {
    /// The faces inside the mesh that HbyA goes to with the slope that a push on the face is part of ([`Simple::across_given_sides`]), each with how
    /// much more goes through it for a unit of rAt times the push, and where those of each face begin.
    tells: Vec<(usize, f64)>,
    first_tell: Vec<usize>,
    /// The velocity that this makes in the cell.
    turns: Vec<V3>,
}

impl InTime {
    fn of(m: &FvMesh, sides: &ClosedSides) -> InTime {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let (sf, fc, cc) = (m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
        let empty = m.mesh.patches().iter().map(|p| p.kind == PatchKind::Empty).collect();
        let shares = grad::shares_of_faces(m, empty, sides.faces.iter().map(|face| ni + face.b));
        let mut all = InTime { tells: vec![], first_tell: vec![0], turns: vec![] };
        for (face, share) in sides.faces.iter().zip(shares) {
            let (c, s) = (sides.cells[face.cell], sf[ni + face.b]);
            let far = dot(m.delta[ni + face.b], s);
            let first = all.tells.len();
            for &f in m.mesh.cell_faces(c).iter().filter(|f| **f < ni) {
                if far > 0.0 && m.mesh.coupled_face(f).is_none() && !m.goes_by_parts(f, own[f]) && !m.goes_by_parts(f, nb[f]) {
                    let part = if own[f] == c { m.share_of_way(f) } else { 1.0 - m.share_of_way(f) };
                    let more = part * dot(share, m.way(f, c, sub(fc[f], cc[c]))) * dot(s, sf[f]) / far;
                    if more != 0.0 {
                        all.tells.push((f, more));
                    }
                }
            }
            let tells = &all.tells[first..];
            all.turns.push(velocity_with(m, |f| tells.iter().find(|t| t.0 == f).map_or(0.0, |t| t.1), c));
            all.first_tell.push(all.tells.len());
        }
        all
    }

    fn tells(&self, face: usize) -> &[(usize, f64)] {
        &self.tells[self.first_tell[face]..self.first_tell[face + 1]]
    }
}

impl ClosedSides {
    /// The closed sides of every cell. `closed` says which faces of the boundary let nothing through.
    fn of(m: &FvMesh, closed: impl Fn(usize) -> bool) -> ClosedSides {
        let (ni, own) = (m.n_internal(), m.mesh.owner());
        let mut of_cell: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for f in (ni..m.mesh.n_faces()).filter(|f| closed(f - ni)) {
            of_cell.entry(own[f]).or_default().push(f);
        }
        let mut all = ClosedSides { cells: vec![], faces: vec![], first: vec![0], in_time: None, shape: m.shape };
        let sharp = sharp_edges(m, &closed);
        for (c, faces) in of_cell.into_iter().filter(|(c, _)| !m.crushed().holds(*c) && !lies_along(m, *c)) {
            let of_cell: Vec<_> = sides_of(m, c, faces).into_iter().filter(|(area, _)| !leans(m, c, area.map(|x| x / norm(*area)))).collect();
            if of_cell.is_empty() {
                continue;
            }
            for ((area, faces), asks) in of_cell.iter().zip(asked(&of_cell)) {
                let over = over_edges(m, &sharp, faces);
                all.faces.extend(faces.iter().map(|(f, way)| {
                    let asks = asks.map(|x| way * x);
                    ClosedFace {
                        b: f - ni,
                        cell: all.cells.len(),
                        side: area.map(|x| way * x / norm(*area)),
                        asks,
                        rises: asks,
                        pushes: 1.0,
                        over: over.iter().map(|(f, other)| (*f, way * other)).collect(),
                    }
                }));
            }
            all.cells.push(c);
            all.first.push(all.faces.len());
        }
        all
    }

    /// Ask no more of the pressure on the closed sides of cells with few sides than is left to ask when all that follows from it pushes them too.
    ///
    /// A push of 1 on a face has a slope in the cell. The pressure beside the lines between the centres changes with that on all its faces, and so does what goes
    /// through them, until the pressure in the cell has answered. What all of it does to the cell, along the normals of its sides, is the push there times a matrix,
    /// and its inverse says what a face has to get: never more than is asked, though, and [`AT_A_TIME`] of it in one go.
    pub(super) fn count_what_follows(&mut self, m: &FvMesh, closed: &[bool], jumps: Option<Jumps>) {
        let (own, ni, sf, geo) = (m.mesh.owner(), m.n_internal(), m.mesh.face_areas(), m.diffusion());
        let places: Vec<usize> = self.faces.iter().map(|face| ni + face.b).collect();
        let slopes = grad::jumps::slopes_of_closed_faces(m, closed.to_vec(), &places, jumps);
        let (faces, first, cells) = (&self.faces, &self.first, &self.cells);
        let rises = crate::team::map(cells.len(), crate::par::MIN_LEN, |k| -> Vec<V3> {
            let (c, mine) = (cells[k], first[k]..first[k + 1]);
            let asks: Vec<V3> = faces[mine.clone()].iter().map(|face| face.asks).collect();
            if m.mesh.cell_faces(c).len() >= 6 {
                return asks;
            }
            // what comes in through the other faces with the slope, over what goes out with a pressure of 1 in the cell
            let answer = |slope: V3| {
                let (mut comes, mut goes) = (0.0, 0.0);
                for &f in m.mesh.cell_faces(c) {
                    let [ss, ds, k0, k1, k2] = geo[f];
                    if f < ni {
                        let w = m.share_of_way(f);
                        comes += jumps.map_or(1.0, |j| j.lets(m, f))
                            * if own[f] == c { w * dot([k0, k1, k2], slope) } else { (w - 1.0) * dot([k0, k1, k2], m.from_neighbour(f, slope)) };
                        goes += ss / ds;
                    } else if !closed[m.face_patch[f - ni]] {
                        comes += dot([k0, k1, k2], slope);
                        goes += ss / ds;
                    }
                }
                if goes > 0.0 {
                    comes / goes
                } else {
                    0.0
                }
            };
            let mut all = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            for j in mine.clone() {
                let rest = grad::push_of_its_own(m, closed, c, answer(slopes[j]), slopes[j], jumps);
                // (of that, the part along the normals of the sides)
                for face in &faces[mine.clone()] {
                    let part = dot(face.asks, rest);
                    for (row, ask) in all.iter_mut().zip(faces[j].asks) {
                        (0..3).for_each(|y| row[y] += ask * part * sf[ni + face.b][y]);
                    }
                }
            }
            let little = dot(all[0], cross(all[1], all[2])) < LEAST_LEFT;
            let gets = |asks: V3| {
                let rises = if little { asks } else { grad::solve3(all, asks) };
                let part = AT_A_TIME * (norm(asks) / norm(rises).max(f64::MIN_POSITIVE)).min(1.0);
                rises.map(|x| part * x)
            };
            asks.into_iter().map(gets).collect()
        });
        for (face, rises) in self.faces.iter_mut().zip(rises.into_iter().flatten()) {
            face.rises = rises;
        }
    }
}

/// Whether the way from the cell `c` to one of the cells next to it lies along the face between them ([`ACROSS`]).
fn lies_along(m: &FvMesh, c: usize) -> bool {
    let sf = m.mesh.face_areas();
    m.mesh.cell_faces(c).iter().any(|&f| f < m.n_internal() && dot(m.delta[f], sf[f]) < ACROSS * norm(m.delta[f]) * norm(sf[f]))
}

/// Whether the cell `c` leans on a cell next to it along `n`, the normal of one of its sides ([`LEANS`]).
fn leans(m: &FvMesh, c: usize, n: V3) -> bool {
    let (faces, flat) = (m.mesh.cell_faces(c), m.thin_boxes().is_some_and(|thin| thin[c]));
    let along = |f: usize| {
        let (s, way) = (m.area_seen_by(f, c), m.delta_from(f, c));
        let (area, face) = (norm(s), dot(s, n));
        face.abs() < SAME_WAY * area && (dot(way, n) * area / dot(way, s) - face / area).abs() > LEANS[usize::from(!flat)]
    };
    faces.len() >= 6 && faces.iter().any(|&f| f < m.n_internal() && along(f))
}

/// The points on the sharp edges of the faces that are `closed`, for each face that has one: where the wall turns away from the fluid by more than 45°.
fn sharp_edges(m: &FvMesh, closed: &impl Fn(usize) -> bool) -> BTreeMap<usize, Vec<usize>> {
    let (ni, sf, fc) = (m.n_internal(), m.mesh.face_areas(), m.mesh.face_centres());
    let mut edges: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for f in (ni..m.mesh.n_faces()).filter(|f| closed(f - ni)) {
        let points = m.mesh.face(f);
        for (k, a) in points.iter().enumerate() {
            let b = &points[(k + 1) % points.len()];
            edges.entry((*a.min(b), *a.max(b))).or_default().push(f);
        }
    }
    let mut sharp: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for ((a, b), faces) in edges {
        let &[f, g] = &faces[..] else { continue };
        let turns = dot(sf[f], sf[g]) < SAME_WAY * norm(sf[f]) * norm(sf[g]);
        // (into a corner it turns towards the fluid)
        let away = dot(sub(fc[g], fc[f]), sf[f]) > 0.0;
        if turns && away {
            for face in [f, g] {
                sharp.entry(face).or_default().extend([a, b]);
            }
        }
    }
    sharp
}

/// The faces inside the mesh, of the cell behind a side with the faces `side`, that end on one of their edges that are `sharp`, each with the way that the face
/// with the edge looks, and 0 where faces that look both ways have one.
fn over_edges(m: &FvMesh, sharp: &BTreeMap<usize, Vec<usize>>, side: &[(usize, f64)]) -> Vec<(usize, f64)> {
    let mut over: BTreeMap<usize, f64> = BTreeMap::new();
    for (f, way) in side {
        let Some(points) = sharp.get(f) else { continue };
        let ends = |g: &usize| *g < m.n_internal() && m.mesh.face(*g).iter().filter(|p| points.contains(p)).count() >= 2;
        for g in m.mesh.cell_faces(m.mesh.owner()[*f]).iter().copied().filter(ends) {
            over.entry(g).and_modify(|w| *w = if *w == *way { *way } else { 0.0 }).or_insert(*way);
        }
    }
    over.into_iter().collect()
}

/// A side of a cell: its area, and its faces, each with 1 where it looks the way of the side and −1 where it looks the other way
/// (a cell between two walls).
type SideOfCell = (V3, Vec<(usize, f64)>);

/// The sides that the faces `closed` of the cell `c` make, the largest first.
fn sides_of(m: &FvMesh, c: usize, mut closed: Vec<usize>) -> Vec<SideOfCell> {
    let sf = m.mesh.face_areas();
    let mut sides = vec![];
    while sides.len() < 3 {
        let Some(&largest) = closed.iter().max_by(|a, b| norm(sf[**a]).total_cmp(&norm(sf[**b]))) else { break };
        let along = |f: usize| dot(sf[f], sf[largest]) / (norm(sf[f]) * norm(sf[largest])).max(f64::MIN_POSITIVE);
        let (with, rest): (Vec<usize>, Vec<usize>) = closed.iter().partition(|f| along(**f).abs() >= SAME_WAY);
        if with.is_empty() {
            break; // (nothing but faces without an area)
        }
        closed = rest;
        let faces: Vec<(usize, f64)> = with.into_iter().map(|f| (f, along(f).signum())).collect();
        let area = faces.iter().fold([0.0; 3], |a: V3, (f, way)| [0, 1, 2].map(|k| a[k] + way * sf[*f][k]));
        let of_cell = 0.5 * m.mesh.cell_faces(c).iter().map(|f| dot(sf[*f], area).abs()).sum::<f64>() / norm(area).max(f64::MIN_POSITIVE);
        if norm(area) > CLOSES * of_cell && looks_out_of_their_plane(&sides, area) {
            sides.push((area, faces));
        }
    }
    sides
}

/// Whether a side with the area vector `a` looks out of the plane that the normals of `both` sides before it lie in ([`OUT_OF_THE_PLANE`]). A first and a second side
/// always count.
fn looks_out_of_their_plane(both: &[SideOfCell], a: V3) -> bool {
    let [(p, _), (q, _)] = both else { return true };
    let n = cross(*p, *q);
    dot(a, n).abs() > OUT_OF_THE_PLANE * norm(a) * norm(n)
}

/// What a push on the fluid in a cell asks of the pressure on each of its closed `sides`, on the faces that look the way of the side: the pressures p with Σ p A
/// over the sides nearest to the push.
fn asked(sides: &[SideOfCell]) -> Vec<V3> {
    let n: Vec<V3> = sides.iter().map(|(a, _)| a.map(|x| x / norm(*a))).collect();
    // (AᵀA)⁻¹Aᵀ, with rows of the unit matrix for the sides that the cell does not have
    let both: [V3; 3] = std::array::from_fn(|i| std::array::from_fn(|j| if i < n.len() && j < n.len() { dot(n[i], n[j]) } else { f64::from(u8::from(i == j)) }));
    let of_side = |i: usize| -> V3 {
        let row = grad::solve3(both, std::array::from_fn(|k| f64::from(u8::from(k == i))));
        std::array::from_fn(|x| n.iter().zip(row).map(|(n, r)| n[x] * r).sum::<f64>() / norm(sides[i].0))
    };
    (0..sides.len()).map(of_side).collect()
}

/// The velocity in the middle of the cell `c` that goes with `flux` through its faces, beside a wall that turns with the angular velocity `spin`.
///
/// The fluxes make one velocity for the whole cell ([`super::resistance::velocity_in`]), and along the normal of the wall that is the one of the wall in the middle of
/// its face. The middle of a triangle does not lie across from there. On a wall that turns the fluid there goes along the normal as fast as the wall does right under it.
fn beside_a_wall(m: &FvMesh, flux: &[f64], spin: V3, c: usize) -> V3 {
    velocity_with(m, |f| flux[f] - dot(cross(spin, way_to(m, f, c)), m.area_seen_by(f, c)), c)
}

/// What friction does to the cells with closed sides.
pub(super) struct Friction {
    /// What it holds each of them with, for every component of the velocity (m³/s).
    holds: Vec<V3>,
    /// What it pulls them with beside the pull of the cells next to them: that of the walls, and what the slant of the faces makes (m⁴/s²).
    pulls: Vec<V3>,
}

/// What an iteration says of the cells with closed sides: what the pressure's slope does to the velocity of a cell, what each component's equation kept of the
/// velocity `before` the iteration, as a part of its diagonal, what the viscosity `nu` on the faces does to the cells, and what goes through the faces.
pub(super) struct BesideSides<'a> {
    pub r_at: &'a [f64],
    pub kept: &'a [Vec<f64>],
    pub before: &'a [V3],
    pub friction: &'a Friction,
    pub nu: &'a [f64],
    pub carried: &'a [f64],
}

/// What a face of a closed side gets.
#[derive(Clone, Copy, Default)]
struct Gets {
    /// How much more pressure, and how much slower along its normal the cell goes with that.
    more: f64,
    slower: f64,
    /// How much less pressure it would get for a velocity more that the fluxes make in the cell.
    answers: V3,
}

/// How a cell with closed sides goes when an iteration has solved for the pressure.
struct Goes {
    /// The velocity that its fluxes make in it.
    there: V3,
    /// How much faster than its fluxes say.
    off: V3,
    /// How much faster than its fluxes say friction alone would have it go.
    beside: V3,
    /// The push that would keep it at the velocity of the fluxes, over the one that it has had.
    push: V3,
    /// What it takes to change its velocity, all of it, and for each component without what the equation kept.
    whole: f64,
    held: V3,
    /// How much faster than its fluxes said it went in the time step before, and what keeps it going like that.
    went: V3,
    lasts: f64,
    /// What comes into it.
    brought: f64,
    /// What is lost of a push in the rounding of the pressure around it.
    least: f64,
}

/// The patches where nobody gives the pressure `p`, and the empty ones of a 2D mesh.
pub(crate) fn not_given(p: &ScalarField) -> Vec<bool> {
    p.bcs.iter().map(|bc| matches!(bc, Bc::ZeroGradient | Bc::Empty)).collect()
}

impl Simple {
    /// Whether nothing goes through the patch: a wall, also one that moves, a symmetry plane or a slip wall.
    fn is_closed(&self, patch: usize) -> bool {
        let first = self.m.mesh.patches()[patch].faces().next();
        self.kinds[patch] == TurbBc::Wall || first.is_some_and(|f| self.no_flux[f - self.m.n_internal()])
    }

    fn closed_sides(&self) -> ClosedSides {
        let (m, ni) = (&self.m, self.m.n_internal());
        let closed: Vec<bool> = self.p.bcs.iter().enumerate().map(|(k, bc)| *bc == Bc::ZeroGradient && self.is_closed(k)).collect();
        let mut sides = ClosedSides::of(m, |b| closed[m.face_patch[b]]);
        // the pressure pushes thin boxes by its slope in them ([`grad::through_faces`])
        if let Some(thin) = m.thin_boxes() {
            let slopes = grad::slopes_of_closed_faces(m, not_given(&self.p), sides.faces.iter().map(|face| ni + face.b));
            for (face, slope) in sides.faces.iter_mut().zip(slopes) {
                let (c, s) = (m.mesh.owner()[ni + face.b], m.mesh.face_areas()[ni + face.b]);
                if thin[c] {
                    face.pushes = (m.mesh.cell_volumes()[c] * dot(slope, s) / dot(s, s)).max(1.0);
                }
            }
        }
        sides.count_what_follows(m, &not_given(&self.p), None);
        sides
    }

    /// The velocities that an iteration starts from in the cells with closed sides, for [`Simple::hold_at_closed_sides`] at its end.
    pub(super) fn beside_closed_sides(&mut self) -> Vec<V3> {
        let mut sides = self.closed_sides.take().filter(|sides| sides.shape == self.m.shape).unwrap_or_else(|| self.closed_sides());
        if self.transient.is_some() && sides.in_time.is_none() {
            sides.in_time = Some(InTime::of(&self.m, &sides));
        }
        self.closed_sides = Some(sides);
        let cells = self.closed_sides.iter().flat_map(|sides| &sides.cells);
        cells.map(|c| std::array::from_fn(|i| self.u[i].cells[*c])).collect()
    }

    /// The friction on the cells with closed sides, before any equation says what it is ([`Simple::friction_of`]).
    pub(super) fn no_friction(&self) -> Friction {
        let n = self.closed_sides.as_ref().map_or(0, |sides| sides.cells.len());
        Friction { holds: vec![[0.0; 3]; n], pulls: vec![[0.0; 3]; n] }
    }

    /// Take the friction on the cells with closed sides from its part `a` in the equation of the `i`th component.
    pub(super) fn friction_of(&self, i: usize, a: &LduMatrix, friction: &mut Friction) {
        for (k, c) in self.closed_sides.iter().flat_map(|sides| &sides.cells).enumerate() {
            friction.holds[k][i] = a.diag[*c];
            friction.pulls[k][i] = a.source[*c];
        }
    }

    /// Give the pressure on the closed sides what it takes to keep the cells behind them at the velocity of the fluxes, along the
    /// normals of the sides, or as far from it as friction holds them, and give those cells that velocity.
    pub(super) fn hold_at_closed_sides(&mut self, it: &BesideSides) {
        let Some(sides) = self.closed_sides.take() else { return };
        let gets = self.asked_by(&sides, &self.flux, |c| std::array::from_fn(|i| self.u[i].cells[c]), it);
        let (ni, sf) = (self.m.n_internal(), self.m.mesh.face_areas());
        for (face, get) in sides.faces.iter().zip(gets).filter(|(_, get)| get.more != 0.0 || get.slower != 0.0) {
            self.walls[face.b] += get.more;
            self.p.boundary[face.b] += get.more;
            (0..self.dims).for_each(|i| self.u[i].cells[sides.cells[face.cell]] -= get.slower * sf[ni + face.b][i]);
        }
        self.closed_sides = Some(sides);
    }

    /// The push on the closed sides that this iteration will end with, from what is known before it solves for the pressure: how much more each face
    /// of the boundary gets that gets more, for a run in time. `flux_hbya` takes what HbyA is the more for with it. `velocity` is what the momentum
    /// equation made of the velocity in a cell, `pushed` what the pressure as it is pushes through the faces, and `steepness` how much of its slopes the
    /// velocity goes to the faces of a cell with ([`grad::jumps::Jumps::steepness`]).
    ///
    /// HbyA goes to the faces of a cell on a wall with a slope that has the push in it ([`Simple::across_given_sides`]), and the push follows from
    /// the fluxes through those faces. With that of the iteration before, a quarter of what was wrong with the push on even cells was still wrong a round
    /// later. But the pressure takes the same from the velocity of the cell as from its fluxes, or nearly so. So the push can be found with the pressure
    /// as it is, and what it does to the fluxes with it.
    ///
    /// Not so where the slope with the push in it goes to no face, on tetrahedra and prisms. There the pressure takes one thing from the velocity and another from
    /// the fluxes, and the push stays as it is until the pressure is known.
    pub(super) fn foresee_closed_sides(
        &self,
        it: &BesideSides,
        velocity: impl Fn(usize) -> V3 + Sync,
        pushed: impl Fn() -> Vec<f64>,
        steepness: Option<&[f64]>,
        flux_hbya: &mut [f64],
    ) -> Vec<(usize, f64)> {
        let Some((sides, time)) = self.closed_sides.as_ref().and_then(|s| s.in_time.as_ref().map(|t| (s, t))).filter(|(_, t)| !t.tells.is_empty()) else { return vec![] };
        let ni = self.m.n_internal();
        let pushed = pushed();
        let flux: Vec<f64> = (0..flux_hbya.len()).map(|f| if f >= ni && self.no_flux[f - ni] { 0.0 } else { flux_hbya[f] - pushed[f] }).collect();
        let gets = self.asked_by(sides, &flux, velocity, it);
        let goes_on = |k: usize| it.r_at[sides.cells[k]] * steepness.map_or(1.0, |s| s[sides.cells[k]]);
        let more = crate::team::map(sides.cells.len(), crate::par::MIN_LEN, |k| {
            let gets = &gets[sides.first[k]..sides.first[k + 1]];
            let turns = &time.turns[sides.first[k]..sides.first[k + 1]];
            // What one face gets changes the fluxes that the others of the cell go by, and its own. All of it makes the fluid in the cell go faster by `turned`,
            // and with that they get less.
            let tells = |j: usize| f64::from(u8::from(!time.tells(sides.first[k] + j).is_empty()));
            let (mut both, mut turned) = ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3]);
            for (j, (get, turns)) in gets.iter().zip(turns).enumerate() {
                let turns = turns.map(|t| tells(j) * goes_on(k) * t);
                for x in 0..3 {
                    turned[x] += turns[x] * get.more;
                    (0..3).for_each(|y| both[x][y] += turns[x] * get.answers[y]);
                }
            }
            if dot(both[0], cross(both[1], both[2])) < LEAST_LEFT {
                return vec![0.0; gets.len()];
            }
            let turned = grad::solve3(both, turned);
            gets.iter().enumerate().map(|(j, get)| tells(j) * (get.more - dot(get.answers, turned))).collect::<Vec<f64>>()
        });
        let all: Vec<f64> = more.into_iter().flatten().collect();
        for (j, (face, more)) in sides.faces.iter().zip(&all).enumerate() {
            time.tells(j).iter().for_each(|(f, tells)| flux_hbya[*f] += tells * goes_on(face.cell) * more);
        }
        sides.faces.iter().zip(all).filter(|(_, more)| *more != 0.0).map(|(face, more)| (face.b, more)).collect()
    }

    /// What the faces of the closed `sides` get where the fluid goes through all faces as `flux` says, and through the cells behind them with `velocity`.
    fn asked_by(&self, sides: &ClosedSides, flux: &[f64], velocity: impl Fn(usize) -> V3 + Sync, it: &BesideSides) -> Vec<Gets> {
        let vol = self.m.mesh.cell_volumes();
        let still = self.constraint.as_ref().map(|k| k.frozen());
        let goes = crate::team::map(sides.cells.len(), crate::par::MIN_LEN, |k| {
            let c = sides.cells[k];
            let frozen = still.is_some_and(|s| s[c]);
            (!frozen).then(|| {
                let kept = std::array::from_fn(|i| it.kept.get(i).map_or(0.0, |kept| kept[c]));
                self.goes(c, vol[c] / it.r_at[c], kept, it.before[k], velocity(c), [it.friction.holds[k], it.friction.pulls[k]], flux, self.spin_beside(sides, k), it)
            })
        });
        crate::team::map(sides.faces.len(), crate::par::MIN_LEN, |j| {
            let face = &sides.faces[j];
            let Some(cell) = &goes[face.cell] else { return Gets::default() };
            let c = sides.cells[face.cell];
            let [across, along] = self.friction_beside(c, face.side, it.nu);
            let (came, brings) = self.over_the_edges(face, c, &cell.there, it.carried);
            // how much faster than its fluxes say friction and what comes over an edge have the cell go: in a steady flow, and with its inertia
            let steady = across + LENGTHWISE * (along + cell.brought);
            let lasts: V3 = std::array::from_fn(|i| if steady > 0.0 { (across * cell.beside[i] + LENGTHWISE * brings[i]) / steady } else { 0.0 });
            let goes_on = LENGTHWISE * cell.lasts * self.goes_on(dot(face.asks, cell.went), dot(face.asks, lasts));
            let all = steady + LENGTHWISE * cell.lasts;
            let faster: V3 = std::array::from_fn(|i| if all > 0.0 { (across * cell.beside[i] + LENGTHWISE * brings[i] + goes_on * cell.went[i]) / all } else { 0.0 });
            let takes: V3 = std::array::from_fn(|i| cell.push[i] - faster[i] * cell.held[i]);
            let (more, slower) = (dot(face.rises, takes) / face.pushes, dot(face.asks, cell.off) - dot(face.asks, faster));
            // (the push and the velocity go together, also where one of them has nothing to change for once)
            if more.abs().max((slower * cell.whole / face.pushes).abs()) <= cell.least {
                return Gets::default();
            }
            let stays = if all > 0.0 { 1.0 - (across + LENGTHWISE * came) / all } else { 1.0 };
            let part = self.follows_beside_heavier(c, across + along);
            Gets { more: part * more, slower, answers: std::array::from_fn(|i| part * stays * face.asks[i] * cell.held[i] / face.pushes) }
        })
    }

    /// The part of what the pressure on its walls lacks that the cell `c` gets in a round of a time step, where `friction` holds it (m³/s).
    ///
    /// That is all of it but in light fluid beside heavy. There the heavy cells let next to nothing through, and the pressure in them answers a push on a wall of the
    /// light one with tens of times as much. Friction holds the velocity of a round back by other amounts than the next one, so a light cell between two walls and two
    /// heavy ones, whose friction was as large as its inertia or more, took twice what it lacked, and the rounds of a time step ran away from each other. With half of
    /// it they come together there too.
    fn follows_beside_heavier(&self, c: usize, friction: f64) -> f64 {
        let (Some(jumps), Some(time)) = (self.jumps().filter(|j| j.by_mass), &self.transient) else { return 1.0 };
        let (m, own, nb) = (&self.m, self.m.mesh.owner(), self.m.mesh.neighbour());
        let beside = m.mesh.cell_faces(c).iter().filter(|f| **f < m.n_internal()).map(|&f| jumps.density[if own[f] == c { nb[f] } else { own[f] }]);
        let (mine, most) = (jumps.density[c], beside.fold(jumps.density[c], f64::max));
        let lasts = mine * m.mesh.cell_volumes()[c] / time.dt;
        1.0 - 0.5 * (1.0 - mine / most) * friction / (friction + lasts)
    }

    /// The share of what a cell `went` faster than its fluxes in the step before that it goes on with. That was found here too, but for what a run in time
    /// starts with: nobody knows where that velocity came from, and no more of it goes on than would `last` in a steady flow.
    fn goes_on(&self, went: f64, last: f64) -> f64 {
        let first = self.transient.as_ref().is_some_and(|t| t.time == 0.0);
        if first && went != 0.0 {
            went.clamp(last.min(0.0), last.max(0.0)) / went
        } else {
            1.0
        }
    }

    /// The angular velocity of the wall that turns beside the `k`th cell with closed sides. Its other sides must turn with it, or lie across its axis.
    fn spin_beside(&self, sides: &ClosedSides, k: usize) -> V3 {
        let Some(spins) = &self.wall_spin else { return [0.0; 3] };
        let faces = &sides.faces[sides.first[k]..sides.first[k + 1]];
        let Some(spin) = faces.iter().map(|face| spins[face.b]).find(|spin| *spin != [0.0; 3]) else { return [0.0; 3] };
        let across = |b: usize| {
            let s = self.m.mesh.face_areas()[self.m.n_internal() + b];
            norm(cross(spin, s)) < 1e-3 * norm(spin) * norm(s)
        };
        if faces.iter().all(|face| spins[face.b] == spin || across(face.b)) {
            spin
        } else {
            [0.0; 3]
        }
    }

    /// How the cell `c` goes, whose `velocity` has the diagonal `whole` in its equation, of which `kept` holds it to the velocity
    /// `before`, where `flux` goes through the faces and the walls beside it turn with `spin`.
    #[allow(clippy::too_many_arguments)]
    fn goes(&self, c: usize, whole: f64, kept: V3, before: V3, velocity: V3, [holds, pulls]: [V3; 2], flux: &[f64], spin: V3, it: &BesideSides) -> Goes {
        let (m, ni, geo) = (&self.m, self.m.n_internal(), self.m.diffusion());
        let (own, nb, p) = (m.mesh.owner(), m.mesh.neighbour(), &self.p.cells);
        let solved = |i: usize, x: f64| if i < self.dims { x } else { 0.0 };
        let velocity_of = |c: usize| -> V3 { std::array::from_fn(|i| self.u[i].cells[c]) };
        let there = beside_a_wall(m, flux, spin, c);
        let (mut pulls, mut brought, mut around) = (pulls, 0.0, p[c].abs());
        for &f in m.mesh.cell_faces(c) {
            let mine = own[f] == c;
            brought += (if mine { -it.carried[f] } else { it.carried[f] }).max(0.0);
            if f < ni {
                let beside = if mine { m.from_neighbour(f, velocity_of(nb[f])) } else { m.from_owner(f, velocity_of(own[f])) };
                (0..3).for_each(|i| pulls[i] += it.nu[f] * geo[f][0] / geo[f][1] * beside[i]);
                around = around.max(p[if mine { nb[f] } else { own[f] }].abs());
            }
        }
        let off = std::array::from_fn(|i| solved(i, velocity[i] - there[i]));
        let beside: V3 = std::array::from_fn(|i| if holds[i] > 0.0 { solved(i, pulls[i] / holds[i] - there[i]) } else { 0.0 });
        // (by its velocity at the last time level alone, also where the equations look back on two: what a run starts with has two levels to come from there)
        let (went, lasts) = self.transient.as_ref().and_then(|t| Some((t, t.flux_old.as_ref()?))).map_or(([0.0; 3], 0.0), |(t, flux)| {
            let said = beside_a_wall(m, flux, spin, c);
            let went = std::array::from_fn(|i| self.u[i].old.as_ref().map_or(0.0, |old| solved(i, old[c] - said[i])));
            (went, self.density.as_ref().map_or(1.0, |d| d.cells[c]) * m.mesh.cell_volumes()[c] / t.dt)
        });
        Goes {
            there,
            off,
            beside,
            push: std::array::from_fn(|i| off[i] * whole + solved(i, kept[i] * (there[i] - before[i]))),
            whole,
            held: std::array::from_fn(|i| solved(i, whole - kept[i])),
            went,
            lasts,
            brought,
            least: ROUNDING * f64::EPSILON * around,
        }
    }

    /// How much comes into the cell `c` over the sharp edges of the side that the closed `face` is of, and that times how much faster it goes than `there`, the
    /// velocity that the fluxes make in the cell, where that is away from the wall with the edge.
    fn over_the_edges(&self, face: &ClosedFace, c: usize, there: &V3, carried: &[f64]) -> (f64, V3) {
        let m = &self.m;
        let (mut came, mut brings) = (0.0, [0.0; 3]);
        for &(f, way) in &face.over {
            let mine = m.mesh.owner()[f] == c;
            let comes = if mine { -carried[f] } else { carried[f] };
            if comes <= 0.0 {
                continue;
            }
            let velocity = |c: usize| -> V3 { std::array::from_fn(|i| self.u[i].cells[c]) };
            let brought = if mine { m.from_neighbour(f, velocity(m.mesh.neighbour()[f])) } else { m.from_owner(f, velocity(m.mesh.owner()[f])) };
            let faster: V3 = std::array::from_fn(|i| if i < self.dims { brought[i] - there[i] } else { 0.0 });
            came += comes;
            if way == 0.0 || way * dot(face.asks, faster) < 0.0 {
                (0..3).for_each(|i| brings[i] += comes * faster[i]);
            }
        }
        (came, brings)
    }

    /// What friction does to the velocity of the cell `c` along the normal `n` of one of its sides: through the faces that lie along the
    /// normal, and through those across it (m³/s).
    fn friction_beside(&self, c: usize, n: V3, nu: &[f64]) -> [f64; 2] {
        let (m, geo) = (&self.m, self.m.diffusion());
        let mut does = [0.0; 2];
        for &f in m.mesh.cell_faces(c) {
            // (on the boundary where the velocity along the normal is given)
            let given = |i: &usize| *self.u[*i].bc_of(m, f) == Bc::Fixed;
            let part = if f < m.n_internal() { 1.0 } else { (0..self.dims).filter(given).map(|i| n[i] * n[i]).sum() };
            let s = m.area_seen_by(f, c);
            let facing = (dot(n, s).powi(2) / dot(s, s)).min(1.0);
            let rubs = part * nu[f] * geo[f][0] / geo[f][1];
            does[0] += rubs * (1.0 - facing);
            does[1] += rubs * facing;
        }
        does
    }

    /// Give the pressure on the sides that fluid goes through at a given speed what it takes to change that speed.
    pub(super) fn push_on_given_sides(&mut self) {
        let (m, sf) = (&self.m, self.m.mesh.face_areas());
        let ni = m.n_internal();
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            // (nothing is given on a side where the mesh lies over another)
            let (given, split) = (self.u[0].bcs[k] == Bc::Fixed, self.outlets.outflows.iter().any(|s| s.patch == k));
            if self.p.bcs[k] != Bc::ZeroGradient || self.is_closed(k) || !(given || split) {
                continue;
            }
            // how much more goes out through a face than did, per time
            let rate = |f: usize| {
                self.transient.as_ref().map_or(0.0, |t| {
                    let (c0, c1, c2) = ops::ddt_coefficients(t.scheme, t.flux_old_old.is_some());
                    let old = |level: &Option<Vec<f64>>| level.as_ref().map_or(0.0, |flux| flux[f]);
                    (c0 * self.flux[f] - c1 * old(&t.flux_old) + c2 * old(&t.flux_old_old)) / t.dt
                })
            };
            // (where only the flow through all of the patch is given, what goes through each face follows the cells, and they would
            // follow the pressure that they set themselves)
            let all = split.then(|| patch.faces().map(rate).sum::<f64>() / patch.faces().map(|f| norm(sf[f])).sum::<f64>().max(f64::MIN_POSITIVE));
            for f in patch.faces() {
                let per_area = all.unwrap_or_else(|| rate(f) / norm(sf[f]).max(f64::MIN_POSITIVE));
                let density = self.density.as_ref().map_or(1.0, |d| d.boundary[f - ni]);
                let push = -density * per_area * dot(m.delta[f], sf[f]) / norm(sf[f]).max(f64::MIN_POSITIVE);
                self.p.boundary[f - ni] += push - self.walls[f - ni];
                self.walls[f - ni] = push;
            }
        }
    }

    /// What the momentum's rest, HbyA, has over the velocity on the faces with a given speed or none, less what it has over the velocity in
    /// the cell behind, along their normals (per area): `r_at` times what the pressure's slope across the face has over the cell's own, `gp`.
    pub(super) fn across_given_sides(&self, r_at: &[f64], gp: &[V3]) -> Vec<f64> {
        let (m, ways) = (&self.m, self.ways_to_given_sides());
        let (ni, own, sf) = (m.n_internal(), m.mesh.owner(), m.mesh.face_areas());
        crate::team::map(self.walls.len(), crate::par::MIN_LEN, |b| {
            let (c, s) = (own[ni + b], sf[ni + b]);
            if ways[b] > 0.0 {
                r_at[c] * (self.walls[b] / ways[b] - dot(gp[c], s) / dot(s, s))
            } else {
                0.0
            }
        })
    }

    /// The way from the cell to every face of the boundary with a given speed or none, times the face's area across it; 0 where the pressure is given or
    /// the speed follows what goes on inside.
    pub(crate) fn ways_to_given_sides(&self) -> Vec<f64> {
        let (m, ni) = (&self.m, self.m.n_internal());
        let given: Vec<bool> = self.p.bcs.iter().enumerate().map(|(k, bc)| *bc == Bc::ZeroGradient && (self.u[0].bcs[k] == Bc::Fixed || self.is_closed(k))).collect();
        (0..self.walls.len()).map(|b| if given[m.face_patch[b]] { dot(m.delta[ni + b], m.mesh.face_areas()[ni + b]).max(0.0) } else { 0.0 }).collect()
    }
}

/// The closed sides as lists for a graphics card.
#[cfg(feature = "gpu")]
pub(crate) struct ClosedTables {
    pub cells: usize,
    pub faces: usize,
    /// How many faces inside the mesh let fluid in over a sharp edge.
    pub edges: usize,
    /// How many faces inside the mesh HbyA goes to with a push on these, in a run in time ([`InTime`]).
    pub told: usize,
    /// The cells; where the faces of each begin, and where the last ones end; the faces, by their place on the boundary; the place of each one's cell;
    /// for every face of the boundary a bit for each component of the velocity that is given there; where the faces over the edges of each face begin, and
    /// where the last ones end; those, with [`ClosedFace::over`]'s 0 and −1 as the two highest bits; the faces that are told of a push; where those that tell
    /// each begin, and where the last ones end; and those.
    pub table: Vec<u32>,
    /// What a push asks of the pressure on each face, in three planes, how many times its area the pressure there pushes with, what the pressure has to
    /// rise by for a push, in three more, and the normal of its side, in the last three.
    pub asks: Vec<f64>,
    /// How much more goes through a face for a unit of rAt times the push on each that tells it, in their order.
    pub tells: Vec<f64>,
    /// The velocity that this makes in the cell, in three planes, and 1 for each face that tells any.
    pub turns: Vec<f64>,
}

#[cfg(feature = "gpu")]
impl Simple {
    pub(crate) fn closed_tables(&self) -> ClosedTables {
        let (m, sides) = (&self.m, self.closed_sides());
        let first = (0..=sides.cells.len()).map(|k| sides.faces.partition_point(|face| face.cell < k) as u32);
        let given = m.face_patch.iter().map(|k| (0..self.dims).filter(|i| self.u[*i].bcs[*k] == Bc::Fixed).map(|i| 1 << i).sum::<u32>());
        let mut table: Vec<u32> = sides.cells.iter().map(|c| *c as u32).chain(first).collect();
        table.extend(sides.faces.iter().map(|face| face.b as u32).chain(sides.faces.iter().map(|face| face.cell as u32)).chain(given));
        let mut edges = 0;
        table.push(0);
        for face in &sides.faces {
            edges += face.over.len();
            table.push(edges as u32);
        }
        let looks = |way: f64| if way == 0.0 { 1 << 30 } else { u32::from(way < 0.0) << 31 };
        table.extend(sides.faces.iter().flat_map(|face| &face.over).map(|(f, way)| *f as u32 | looks(*way)));
        let mut asks: Vec<f64> = (0..3).flat_map(|i| sides.faces.iter().map(move |face| face.asks[i])).collect();
        asks.extend(sides.faces.iter().map(|face| face.pushes));
        asks.extend((0..3).flat_map(|i| sides.faces.iter().map(move |face| face.rises[i])));
        asks.extend((0..3).flat_map(|i| sides.faces.iter().map(move |face| face.side[i])));
        let (mut told, mut turns): (BTreeMap<usize, Vec<(usize, f64)>>, _) = (BTreeMap::new(), vec![]);
        if self.transient.is_some() {
            let time = InTime::of(m, &sides);
            let tells = |j: usize| time.tells(j).iter().map(move |(f, tells)| (*f, (j, *tells)));
            (0..sides.faces.len()).flat_map(tells).for_each(|(f, by)| told.entry(f).or_default().push(by));
            turns = (0..3).flat_map(|i| time.turns.iter().map(move |turns| turns[i])).collect();
            turns.extend((0..sides.faces.len()).map(|j| f64::from(u8::from(!time.tells(j).is_empty()))));
        }
        let mut by = 0;
        table.extend(told.keys().map(|f| *f as u32));
        table.push(0);
        for tellers in told.values() {
            by += tellers.len();
            table.push(by as u32);
        }
        table.extend(told.values().flatten().map(|(j, _)| *j as u32));
        let tells = told.values().flatten().map(|(_, tells)| *tells).collect();
        ClosedTables { cells: sides.cells.len(), faces: sides.faces.len(), edges, told: told.len(), table, asks, tells, turns }
    }
}

/// Put what the pressure on the boundary has over the values from the cells, `walls`, on those of `p`.
pub(super) fn put_on(m: &FvMesh, p: &mut ScalarField, walls: &[f64]) {
    for (b, over) in walls.iter().enumerate().filter(|w| *w.1 != 0.0) {
        if p.bcs[m.face_patch[b]] == Bc::ZeroGradient {
            p.boundary[b] += over;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simple::{FlowBc, Hbya, Settings};
    use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
    use fluidcraft_mesh::build::{build, PatchSpec};
    use fluidcraft_mesh::PatchKind;

    /// What the sides of the cell `c` give back of a push on the fluid in it.
    fn given_back(m: &FvMesh, sides: &ClosedSides, c: usize, push: V3) -> V3 {
        let areas = &m.mesh.face_areas()[m.n_internal()..];
        let faces = sides.faces.iter().filter(|face| sides.cells[face.cell] == c);
        faces.fold([0.0; 3], |back, face| std::array::from_fn(|i| back[i] + dot(face.asks, push) * areas[face.b][i]))
    }

    fn close_to(a: V3, b: V3, off: f64) -> bool {
        (0..3).all(|i| (a[i] - b[i]).abs() < off)
    }

    fn close(a: V3, b: V3) -> bool {
        close_to(a, b, 1e-12)
    }

    #[test]
    fn a_push_comes_back_whole_from_walls_on_all_sides() {
        let mut mesh = BlockMesh::new([2, 1, 1], [0.0; 3], [2.0, 0.8, 1.0]).build().unwrap();
        // (also where the sides lean, and between two walls)
        mesh.set_points(mesh.points().iter().map(|x| [x[0] + 0.3 * x[1], x[1] - 0.2 * x[2], x[2] + 0.1 * x[0]]).collect());
        let m = FvMesh::new(mesh);
        let sides = ClosedSides::of(&m, |_| true);
        for c in 0..2 {
            let back = given_back(&m, &sides, c, [1.0, -2.0, 3.0]);
            assert!(close(back, [1.0, -2.0, 3.0]), "cell {c}: {back:?}");
        }
    }

    #[test]
    fn a_third_side_in_the_plane_of_two_others_does_not_count() {
        // two prisms with walls on their three sides, as they come and a little crooked; or with a wall on the end of the pipe too
        for (off, end) in [(0.0, false), (1e-3, false), (1e-3, true)] {
            let corner = |k: usize| ([[0.0, 0.0], [1.0, 0.0], [0.4, 0.9]][k % 3], (k / 3) as f64, if k.is_multiple_of(2) { off } else { -off });
            let points = (0..9).map(corner).map(|([x, y], z, off)| [x + off, y - off, z]).collect();
            let prism = |k: usize| {
                let mut faces: Vec<Vec<usize>> = (0..3).map(|j| [(j, 0), ((j + 1) % 3, 0), ((j + 1) % 3, 3), (j, 3)].map(|(j, up)| k + j + up).to_vec()).collect();
                faces.extend([vec![k, k + 2, k + 1], vec![k + 3, k + 4, k + 5]]);
                faces
            };
            let sides = [PatchSpec::new("round", PatchKind::Wall), PatchSpec::new("ends", PatchKind::Wall)];
            let m = FvMesh::new(build(points, &[prism(0), prism(3)], &sides, |_, p| usize::from(p.len() == 3)).unwrap());
            let sides = ClosedSides::of(&m, |b| end || m.face_patch[b] == 0);
            let most = sides.faces.iter().map(|face| norm(face.asks) * norm(m.mesh.face_areas()[m.n_internal() + face.b])).fold(0.0, f64::max);
            let back = given_back(&m, &sides, 0, [1.0, -2.0, 3.0]);
            println!("crooked by {off}, ends closed: {end}: a side pushes at most {most:.2} times as hard as the push, which comes back as {back:?}");
            assert!(most < 1.5, "{most}");
            assert!(close_to(back, [1.0, -2.0, if end { 3.0 } else { 0.0 }], 0.02), "{back:?}");
        }
    }

    #[test]
    fn a_cell_with_few_sides_gets_no_more_than_it_lacks_and_a_part_at_a_time() {
        // prisms in a pile that leans, where half of a push on the last one seems to be lost again
        let mut mesh = BlockMesh::new([2, 1, 3], [0.0; 3], [0.046, 0.0027, 0.006]).shape(CellShape::Prism).build().unwrap();
        mesh.set_points(mesh.points().iter().map(|x| [x[0] - 0.9 * x[2], x[1] - 0.9 * x[2], x[2]]).collect());
        let m = FvMesh::new(mesh);
        let mut sides = ClosedSides::of(&m, |_| true);
        sides.count_what_follows(&m, &vec![true; m.mesh.patches().len()], None);
        let of_asked: Vec<f64> = sides.faces.iter().map(|face| norm(face.rises) / norm(face.asks)).collect();
        let (least, most) = of_asked.iter().fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(*x), b.max(*x)));
        println!("a side gets {least:.3} to {most:.3} of what the cell lacks");
        assert!(least < 0.7 && (most - AT_A_TIME).abs() < 1e-12, "{least}, {most}");
    }

    #[test]
    fn a_wall_only_answers_a_push_across_it() {
        let m = FvMesh::new(BlockMesh::new([1, 1, 2], [0.0; 3], [1.0; 3]).build().unwrap());
        let floor = m.mesh.patches().iter().position(|p| p.name == "zmin").unwrap();
        let sides = ClosedSides::of(&m, |b| m.face_patch[b] == floor);
        let below = usize::from(m.mesh.cell_centres()[1][2] < m.mesh.cell_centres()[0][2]);
        assert!(close(given_back(&m, &sides, below, [1.0, -2.0, 3.0]), [0.0, 0.0, 3.0]));
        assert!(close(given_back(&m, &sides, 1 - below, [1.0, -2.0, 3.0]), [0.0; 3]), "the cell above has no wall");
    }

    /// A cube under a smaller box that covers all of its top but `closed` of it.
    fn step(closed: f64) -> FvMesh {
        let x = 1.0 - closed;
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [x, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [x, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 2.0],
            [x, 0.0, 2.0],
            [x, 1.0, 2.0],
            [0.0, 1.0, 2.0],
        ];
        let below = vec![vec![0, 3, 2, 1], vec![4, 5, 8, 9], vec![5, 6, 7, 8], vec![0, 1, 6, 5, 4], vec![1, 2, 7, 6], vec![2, 3, 9, 8, 7], vec![3, 0, 4, 9]];
        let above = vec![vec![4, 9, 8, 5], vec![10, 11, 12, 13], vec![4, 5, 11, 10], vec![5, 8, 12, 11], vec![8, 9, 13, 12], vec![9, 4, 10, 13]];
        let sides = [PatchSpec::new("step", PatchKind::Wall), PatchSpec::new("rest", PatchKind::Patch)];
        let on_the_step = |p: &[V3]| p.iter().all(|q| q[2] == 1.0);
        FvMesh::new(build(points, &[below, above], &sides, |_, p| usize::from(!on_the_step(p))).unwrap())
    }

    /// A cell on each half of a wall that turns away from them by `down` degrees between the two, under a lid.
    fn bend(down: f64) -> FvMesh {
        let (sin, cos) = down.to_radians().sin_cos();
        let outline = [[-2.0, 0.0], [0.0, 0.0], [2.0 * cos, -2.0 * sin], [2.0 * cos + sin, cos - 2.0 * sin], [(0.5 * down).to_radians().tan(), 1.0], [-2.0, 1.0]];
        let points = [0.0, 1.0].iter().flat_map(|z| outline.iter().map(|q| [q[0], q[1], *z])).collect();
        let cell = |q: [usize; 4]| hex_faces(&[q[0], q[1], q[2], q[3], q[0] + 6, q[1] + 6, q[2] + 6, q[3] + 6]);
        let sides = [PatchSpec::new("wall", PatchKind::Wall), PatchSpec::new("lid", PatchKind::Wall), PatchSpec::new("rest", PatchKind::Patch)];
        // (the first three points of the outline are the wall's, the others the lid's)
        let on = |face: &[usize], lid: bool| face.iter().all(|k| (k % 6 > 2) == lid);
        let mesh = build(points, &[cell([0, 1, 4, 5]), cell([1, 2, 3, 4])], &sides, |face, _| [on(face, false), on(face, true), true].iter().position(|x| *x).unwrap());
        FvMesh::new(mesh.unwrap())
    }

    #[test]
    fn fluid_comes_over_the_edges_that_turn_away_by_more_than_45_degrees() {
        // (the one face between the two cells ends on the edge)
        for (down, patch, over) in [(60.0, 0, 1), (30.0, 0, 0), (60.0, 1, 0), (-60.0, 0, 0), (-60.0, 1, 1), (-30.0, 1, 0)] {
            let m = bend(down);
            let sides = ClosedSides::of(&m, |b| m.face_patch[b] == patch);
            assert_eq!(sides.faces.iter().map(|face| face.over.len()).collect::<Vec<_>>(), [over; 2], "side {patch} of a bend of {down} degrees");
        }
    }

    /// A channel of eight by four cells. Its floor bends under the middle of every cell, and goes up or down there by `high` of the cell's height.
    fn over_a_bent_floor(high: f64) -> FvMesh {
        let (nx, ny) = (8, 4);
        let at = |i: usize, j: usize, k: usize| i + (nx + 1) * (j + (ny + 1) * k);
        let under = |i: usize, k: usize| at(0, 0, 2) + i + nx * k;
        let mut points: Vec<V3> = (0..2).flat_map(|k| (0..=ny).flat_map(move |j| (0..=nx).map(move |i| [i as f64, j as f64, k as f64]))).collect();
        points.extend((0..2).flat_map(|k| (0..nx).map(move |i| [i as f64 + 0.4, if i % 3 == 0 { -high } else { high }, k as f64])));
        let cells: Vec<Vec<Vec<usize>>> = (0..nx * ny)
            .map(|c| {
                let (i, j) = (c % nx, c / nx);
                let [a, b, c, d] = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(i, j)| at(i, j, 0));
                let [e, f, g, h] = [a, b, c, d].map(|p| p + at(0, 0, 1));
                let (m, n) = (under(i, 0), under(i, 1));
                let around = [vec![d, h, g, c], vec![a, e, h, d], vec![b, c, g, f]];
                let rest = if j == 0 {
                    vec![vec![a, m, n, e], vec![m, b, f, n], vec![a, d, c, b, m], vec![e, n, f, g, h]]
                } else {
                    vec![vec![a, b, f, e], vec![a, d, c, b], vec![e, f, g, h]]
                };
                around.into_iter().chain(rest).collect()
            })
            .collect();
        let names = [("floor", PatchKind::Wall), ("lid", PatchKind::Symmetry), ("in", PatchKind::Patch), ("out", PatchKind::Patch), ("sides", PatchKind::Empty)];
        let (far, top) = (nx as f64, ny as f64);
        let side = |p: &[V3]| {
            let all = |x: usize, v: f64| p.iter().all(|q| q[x] == v);
            [p.iter().all(|q| q[1].abs() <= high), all(1, top), all(0, 0.0), all(0, far), true].iter().position(|x| *x).unwrap()
        };
        FvMesh::new(build(points, &cells, &names.map(|(name, kind)| PatchSpec::new(name, kind)), |_, p| side(p)).unwrap())
    }

    /// The two halves of a wall that bends under a cell are one side of it. With what friction does along the normal of each half by itself the pressure on one of
    /// them rose and on the other fell for as long as the run went on.
    #[test]
    fn a_stream_over_walls_that_bend_under_the_cells_comes_to_rest() {
        let m = over_a_bent_floor(0.05);
        let bcs =
            [("floor", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Symmetry), ("in", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("out", FlowBc::Outlet(0.0)), ("sides", FlowBc::Empty)];
        let mut s = Simple::new(m, &bcs, Settings { nu: 0.05, alpha_u: 0.8, ..Default::default() }).unwrap();
        // (two halves under each of the eight cells, and the same for both)
        let (sides, floor) = (s.closed_sides(), s.m.mesh.patch("floor").unwrap().faces());
        let halves: Vec<&ClosedFace> = sides.faces.iter().filter(|face| floor.contains(&(face.b + s.m.n_internal()))).collect();
        assert_eq!(halves.len(), 16);
        assert!(halves.chunks(2).all(|two| two[0].cell == two[1].cell && two[0].side == two[1].side && two[0].asks == two[1].asks));
        let (rounds, left) = s.solve(1e-9, 1000, |_, _| ());
        println!("{rounds} rounds, {left:?}");
        assert!(rounds < 1000, "{left:?}");
    }

    #[test]
    fn a_run_in_time_knows_what_a_push_does_to_the_fluxes() {
        for (shape, uneven, layers) in [(CellShape::Hex, 0.0, 1.0), (CellShape::Hex, 0.2, 5.0), (CellShape::Poly, 0.2, 1.0)] {
            let mesh = BlockMesh::new_2d(5, 4, [0.0, 0.0], [1.0, 0.6], 0.1).shape(shape).grading([1.0, layers, 1.0]).distort(uneven).build().unwrap();
            // (on slippery ones: how much the slope in a cell heeds a sticky wall hangs on the flow, `grad::walls`)
            let sides = ["xmin", "xmax", "ymin", "ymax"].map(|side| (side, FlowBc::Symmetry));
            let mut s = Simple::new(FvMesh::new(mesh), &sides, Settings::default()).unwrap();
            let (n, ni) = (s.m.n_cells(), s.m.n_internal());
            // (the slope in the cells is that of the momentum equation, which had the push of the iteration before)
            let (r_at, still, slope) = ((0..n).map(|c| 1.0 + 0.1 * (c % 7) as f64).collect::<Vec<_>>(), vec![vec![0.0; n]; 3], vec![[0.0; 3]; n]);
            let made = |s: &Simple| Hbya { parts: None, held: None, across: s.across_given_sides(&r_at, &slope), evened: Default::default() };
            let flux = |s: &Simple| s.face_flux_with(&still, Some(&made(s)), None);
            let sides = s.closed_sides();
            let time = InTime::of(&s.m, &sides);
            for (j, face) in sides.faces.iter().enumerate() {
                let before = flux(&s);
                s.walls[face.b] += 0.5;
                let mut more: Vec<f64> = flux(&s).iter().zip(before).map(|(now, before)| now - before).collect();
                assert!(more[..ni].iter().any(|more| more.abs() > 1e-4), "{shape:?}: a push that no face hears of");
                time.tells(j).iter().for_each(|(f, tells)| more[*f] -= 0.5 * r_at[sides.cells[face.cell]] * tells);
                let off = more[..ni].iter().fold(0.0f64, |most, more| most.max(more.abs()));
                assert!(off < 1e-13, "{shape:?}, uneven by {uneven}: the flux through a face is {off:.1e} off");
            }
        }
    }

    #[test]
    fn a_side_that_is_open_for_the_most_part_does_not_count() {
        for (closed, back) in [(0.4, [0.0; 3]), (0.6, [0.0, 0.0, 3.0])] {
            let m = step(closed);
            let sides = ClosedSides::of(&m, |b| m.face_patch[b] == 0);
            assert!(close(given_back(&m, &sides, 0, [1.0, -2.0, 3.0]), back), "{closed} of the side closed");
        }
    }
}
