// SPDX-License-Identifier: AGPL-3.0-or-later
//! The stepped wall of a fluid volume, made fit to be snapped.
//!
//! A cell is kept when its centre lies in the fluid. Two patterns that leaves along a curved or
//! tilted wall cannot be snapped well, and [`level`] takes them away by dropping or filling a cell
//! whose centre is close to the surface.
//!
//! **Studs.** Near the top of a curved wall and at the corner between a pipe and its opening a cell
//! can be kept whose neighbours on two opposite sides are gone. It stands on the stepped wall like
//! a stud, with faces of the wall that look away from each other. Snapping folds those faces flat
//! into the wall: the cell becomes a slab a tenth as thick as it was, with slivers around it that
//! no prism stack stands on, and the stacks of a dozen wall faces around are thinned to nothing for
//! it. A stud is dropped, so the wall snaps from the cell below. A hole one cell wide is the same
//! thing on the side of the solid and is filled. A passage one cell wide has walls on two opposite
//! sides of its cells as well, and a plate thinner than a cell has fluid on both sides of the
//! removed ones. There the surface crosses the line from cell to cell about square, where a stud
//! or a hole is grazed, and they stay as they are.
//!
//! Around bodies in a stream a stud is a cell in a notch of the steps: beside the edge of a thin,
//! twisted blade, in a shallow hollow. All its corners are on the wall, and where four of its sides
//! are, one wall face takes the place of all four and leaves a cell of three faces, no body at all.
//! They are dropped as well. Holes are not filled there: a removed cell with fluid on two sides is
//! nearly always the rim of a blade or a fin about a cell thick, and the blade would lose it.
//!
//! **Corners inside out.** Where two surfaces meet at an edge of the fluid (a pipe's wall and its
//! inlet), the removed cell just past the edge can have one kept cell beside it that is cut off by
//! the wall and one behind it that is cut off by the inlet, although both lie inside both. The
//! wall's face is then in front of the inlet's: both edges of it are on the rim, and all of it
//! would be snapped to a line. Of the removed cell and the two beside it, the one whose centre is
//! nearest to being on the other side changes over.
//!
//! What is left to put right is a face of one surface with three sides on the rim, a tongue of the
//! wall between faces of the inlet, that would be snapped to a line as well. [`tidy_rims`] gives it
//! to the surface around it.

use super::*;

/// The surface crosses the line between two cells this square (the cosine of the angle between
/// its normal and the line) or more on both sides of a passage or a plate.
const SQUARE: f64 = 0.75;

/// Rounds of levelling: what one round takes off can leave another stud behind it.
const ROUNDS: usize = 4;

/// Where the line between two cells is cut.
pub(super) struct Crossing {
    /// The surface, an index into the bodies.
    pub surface: usize,
    pub at: V3,
    pub normal: V3,
}

impl Crossing {
    /// How far `p` is from the plane of the surface here, on the side its normal points to.
    fn off(&self, p: V3) -> f64 {
        dot(sub(p, self.at), self.normal)
    }
}

/// What lies across one side of a cell.
struct Side {
    /// More than half of it is cells that are kept, or it is a side of the box around bodies.
    open: bool,
    /// The largest cell across it, none at the side of the box.
    next: Option<Leaf>,
}

struct Steps<'a, F> {
    lat: &'a Lattice,
    tree: &'a Tree,
    leaves: &'a [Leaf],
    index: HashMap<Leaf, usize>,
    axes: usize,
    /// The fluid lies around bodies: studs are all there is to change.
    around: bool,
    cut: F,
}

impl<F: Fn(V3, V3) -> Option<Crossing> + Sync> Steps<'_, F> {
    fn centre(&self, c: &Leaf) -> V3 {
        [0, 1, 2].map(|a| self.lat.coord(a, c.lo(a) + c.span(a) / 2))
    }

    fn length(&self, c: &Leaf, axis: usize) -> f64 {
        self.lat.h0[axis] / 2f64.powi(c.l[axis] as i32)
    }

    fn size(&self, c: &Leaf) -> f64 {
        (0..self.axes).map(|a| self.length(c, a)).fold(f64::INFINITY, f64::min)
    }

    /// The cells across the sides of cell `i`.
    fn beside(&self, i: usize) -> Vec<usize> {
        let across = |axis, plus| self.tree.across_whole(self.lat, &self.leaves[i], axis, plus);
        (0..self.axes).flat_map(|a| [(a, false), (a, true)]).flat_map(|(a, plus)| across(a, plus)).map(|(n, _)| self.index[&n]).collect()
    }

    fn sides(&self, kept: &[bool], c: &Leaf) -> Vec<[Side; 2]> {
        let side = |axis: usize, plus: bool| {
            let across = self.tree.across_whole(self.lat, c, axis, plus);
            let area = |r: &[u64; 4]| (r[1] - r[0]) as f64 * (r[3] - r[2]) as f64;
            let whole: f64 = across.iter().map(|(_, r)| area(r)).sum();
            let there: f64 = across.iter().filter(|(n, _)| kept[self.index[n]]).map(|(_, r)| area(r)).sum();
            let next = across.iter().max_by(|a, b| area(&a.1).total_cmp(&area(&b.1)).then(b.0.i.cmp(&a.0.i)));
            // around bodies the side of the box is no wall of theirs, not even the ground they stand on
            Side { open: there > 0.5 * whole || (self.around && across.is_empty()), next: next.map(|(n, _)| *n) }
        };
        (0..self.axes).map(|a| [side(a, false), side(a, true)]).collect()
    }

    /// Is cell `i` a stud, or a hole: with none of its kind on two opposite sides, but standing on
    /// some? How far its centre is from the surface then, in cells.
    fn stud(&self, kept: &[bool], i: usize) -> Option<f64> {
        let c = &self.leaves[i];
        let sides = self.sides(kept, c);
        let alone = |s: &Side| s.open != kept[i];
        if !sides.iter().any(|[a, b]| alone(a) != alone(b)) || !sides.iter().any(|p| p.iter().all(alone)) {
            return None;
        }
        let from = self.centre(c);
        let crossing = |axis: usize, plus: usize| {
            let to = sides[axis][plus].next.map_or_else(
                || {
                    let mut x = from;
                    x[axis] += if plus == 1 { 1.0 } else { -1.0 } * self.length(c, axis);
                    x
                },
                |n| self.centre(&n),
            );
            (self.cut)(from, to)
        };
        let square = |axis: usize| (0..2).all(|plus| crossing(axis, plus).is_some_and(|x| x.normal[axis].abs() > SQUARE));
        if !(0..self.axes).any(|a| sides[a].iter().all(alone) && !square(a)) {
            return None;
        }
        let cut = (0..self.axes).flat_map(|a| [(a, 0), (a, 1)]).filter(|&(a, plus)| alone(&sides[a][plus])).filter_map(|(a, plus)| crossing(a, plus));
        Some(cut.map(|x| x.off(from).abs()).fold(f64::INFINITY, f64::min) / self.size(c))
    }

    /// The cell to change at the corner inside out that removed cell `i` is in, if it is in one, and
    /// how far its centre is from the other side, in cells.
    fn corner(&self, kept: &[bool], changed: &[bool], i: usize) -> Option<(f64, usize)> {
        let c = &self.leaves[i];
        let q = self.centre(c);
        // the kept cells around it and the surface in between, its normal towards them
        let around: Vec<(usize, Leaf, Crossing)> = self
            .sides(kept, c)
            .iter()
            .enumerate()
            .flat_map(|(a, pair)| pair.iter().map(move |s| (a, s)))
            .filter(|(_, s)| s.open)
            .filter_map(|(a, s)| {
                let n = s.next.filter(|n| kept[self.index[n]])?;
                let mut x = (self.cut)(self.centre(&n), q)?;
                if x.off(self.centre(&n)) < 0.0 {
                    x.normal = scale(x.normal, -1.0);
                }
                Some((a, n, x))
            })
            .collect();
        let mut best: Option<(f64, usize)> = None;
        for (k, (a, u, one)) in around.iter().enumerate() {
            for (b, v, other) in &around[k + 1..] {
                // both cells are inside both surfaces: outside one of them it is an edge of the solid
                let (du, dv) = (other.off(self.centre(u)), one.off(self.centre(v)));
                if a == b || one.surface == other.surface || du <= 0.0 || dv <= 0.0 {
                    continue;
                }
                let fill = one.off(q).abs().max(other.off(q).abs());
                for (d, n) in [(fill / self.size(c), c), (du / self.size(u), u), (dv / self.size(v), v)] {
                    if !changed[self.index[n]] && best.is_none_or(|(least, _)| d < least) {
                        best = Some((d, self.index[n]));
                    }
                }
            }
        }
        best
    }

    /// The change cell `i` asks for: which cell changes over, and how far from the surface it is.
    fn change(&self, kept: &[bool], changed: &[bool], i: usize) -> Option<(f64, usize)> {
        if self.around && !kept[i] {
            return None;
        }
        let stud = if changed[i] { None } else { self.stud(kept, i).map(|d| (d, i)) };
        stud.or_else(|| if kept[i] { None } else { self.corner(kept, changed, i) })
    }
}

/// Drop and fill cells of `kept` until the stepped wall has no studs, holes or corners inside out,
/// or only drop its studs where the fluid lies `around` bodies. The cells of `closed` stay out: a thin
/// part would have a hole without them ([`super::thin`]). `cut` gives the first surface on the line
/// between two points. Returns the cells changed.
#[allow(clippy::too_many_arguments)]
pub(super) fn level(
    lat: &Lattice,
    tree: &Tree,
    leaves: &[Leaf],
    kept: &mut [bool],
    closed: &HashSet<Leaf>,
    two_d: bool,
    around: bool,
    cut: impl Fn(V3, V3) -> Option<Crossing> + Sync,
    progress: &Progress,
) -> Result<HashSet<Leaf>, MeshError> {
    use rayon::prelude::*;
    let index = leaves.iter().enumerate().map(|(i, &c)| (c, i)).collect();
    let steps = Steps { lat, tree, leaves, index, axes: if two_d { 2 } else { 3 }, around, cut };
    let mut changed: Vec<bool> = leaves.iter().map(|c| closed.contains(c)).collect();
    for _ in 0..ROUNDS {
        progress.check()?;
        let mut asks: Vec<(f64, usize)> = {
            let kept: &[bool] = kept;
            // (a stud is beside a removed cell, and around bodies those are few)
            let mut at: Vec<usize> =
                if around { (0..leaves.len()).into_par_iter().filter(|&i| !kept[i]).flat_map_iter(|i| steps.beside(i)).collect() } else { (0..leaves.len()).collect() };
            at.par_sort_unstable();
            at.dedup();
            at.into_par_iter().filter_map(|i| steps.change(kept, &changed, i).map(|(d, _)| (d, i))).collect()
        };
        if asks.is_empty() {
            break;
        }
        // the smallest changes first, each only if those before it have left the need for it
        asks.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (_, i) in asks {
            if let Some((_, n)) = steps.change(kept, &changed, i) {
                kept[n] = !kept[n];
                changed[n] = true;
            }
        }
    }
    Ok(leaves.iter().zip(&changed).filter(|(c, &changed)| changed && !closed.contains(c)).map(|(&c, _)| c).collect())
}

/// Faces with this share of their outline or less along other faces of their own surface are a
/// tongue.
const TONGUE: f64 = 0.4;

/// A tongue goes to the surface around it when that is no farther from it than its own is, or
/// farther by at most this share of its size (the end of a slot one cell wide stays the slot's).
const FARTHER: f64 = 0.25;

/// The same for the rise of a step, which lies down on whichever surface it goes to.
const RISE_FARTHER: f64 = 1.0;

/// A face of the stepped surface.
pub(super) struct Skin {
    pub points: Vec<usize>,
    /// The surface it is on.
    pub on: usize,
    /// The cell it bounds.
    pub cell: usize,
    /// It faces a way that no surface near it does: the rise of a step between larger cells and smaller ones.
    pub rise: bool,
}

impl Skin {
    fn edges(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let f = &self.points;
        (0..f.len()).map(move |k| (f[k], f[(k + 1) % f.len()])).map(|(a, b)| (a.min(b), a.max(b)))
    }
}

/// Give the tongues of the stepped surface to the surfaces around them: the faces, and the faces of
/// one cell together (they become one wall face), that would be drawn out along the rim into
/// slivers when the rim is pulled straight. `distance` gives how far a place is from a surface
/// that comes nearer to it than a given length.
pub(super) fn tidy_rims(points: &[V3], skin: &mut [Skin], distance: impl Fn(V3, usize, f64) -> f64) {
    let mut on_edge: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    let mut of_cell: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, s) in skin.iter().enumerate() {
        for e in s.edges() {
            on_edge.entry(e).or_default().push(i);
        }
        of_cell.entry(s.cell).or_default().push(i);
    }
    let length = |e: (usize, usize)| norm(sub(points[e.1], points[e.0]));
    // the surface that `faces` of one surface go to, if they are a tongue of it
    let goes_to = |skin: &[Skin], faces: &[usize]| -> Option<usize> {
        let own = skin[faces[0]].on;
        let (mut round, mut along) = (0.0, 0.0);
        let mut beside: Vec<(usize, f64)> = Vec::new();
        for e in faces.iter().flat_map(|&i| skin[i].edges().filter(move |e| !faces.iter().any(|&j| j != i && skin[j].edges().any(|g| g == *e)))) {
            let l = length(e);
            round += l;
            let mut others = on_edge[&e].iter().filter(|j| !faces.contains(j)).map(|&j| skin[j].on).peekable();
            if others.peek().is_none() {
                continue;
            }
            let others: Vec<usize> = others.collect();
            if others.contains(&own) {
                along += l;
            } else if let Some(&k) = others.iter().min() {
                match beside.iter_mut().find(|(b, _)| *b == k) {
                    Some((_, s)) => *s += l,
                    None => beside.push((k, l)),
                }
            }
        }
        // alone on its surface it is all of an opening one cell wide
        if along <= 0.0 || along > TONGUE * round {
            return None;
        }
        // (beside more of the surface it goes to than of its own, so the rims get shorter)
        let &(around, _) = beside.iter().filter(|(_, l)| *l > 1.01 * along).max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))?;
        let farther: f64 = faces
            .iter()
            .map(|&i| {
                let f = &skin[i].points;
                let size = 0.25 * skin[i].edges().map(length).sum::<f64>();
                let middle = scale(f.iter().fold([0.0; 3], |s, &p| add(s, points[p])), 1.0 / f.len() as f64);
                let farther = if skin[i].rise { RISE_FARTHER } else { FARTHER };
                distance(middle, around, 4.0 * size) - distance(middle, own, 4.0 * size) - farther * size
            })
            .sum();
        (farther <= 0.0).then_some(around)
    };
    // each tongue given away shortens the rims, so this ends
    loop {
        let mut given = false;
        for i in 0..skin.len() {
            let mut tongue = vec![i];
            let mut to = goes_to(skin, &tongue);
            if to.is_none() {
                // with the faces of its cell that hang together with it
                let mut k = 0;
                while k < tongue.len() {
                    let edges: Vec<_> = skin[tongue[k]].edges().collect();
                    let more = of_cell[&skin[i].cell].iter().filter(|j| !tongue.contains(j) && skin[**j].on == skin[i].on && skin[**j].edges().any(|e| edges.contains(&e)));
                    let more: Vec<usize> = more.copied().collect();
                    tongue.extend(more);
                    k += 1;
                }
                if tongue.len() > 1 && tongue.iter().min() == Some(&i) {
                    to = goes_to(skin, &tongue);
                }
            }
            if let Some(to) = to {
                for j in tongue {
                    skin[j].on = to;
                }
                given = true;
            }
        }
        if !given {
            return;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Unit squares in rows `rows[j][i]`, each the number of the surface it is on, and one cell for
    /// each square but those in `together`, which are of one.
    fn sheet(rows: &[&[usize]], together: &[(usize, usize)]) -> (Vec<V3>, Vec<Skin>) {
        let n = rows[0].len();
        let points = (0..=rows.len()).flat_map(|j| (0..=n).map(move |i| [i as f64, j as f64, 0.0])).collect();
        let at = |i: usize, j: usize| j * (n + 1) + i;
        let skin = (0..rows.len())
            .flat_map(|j| (0..n).map(move |i| (i, j)))
            .map(|(i, j)| Skin { points: vec![at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)], on: rows[j][i], cell: if together.contains(&(i, j)) { usize::MAX } else { at(i, j) }, rise: false })
            .collect();
        (points, skin)
    }

    fn tidied(rows: &[&[usize]], together: &[(usize, usize)], distance: impl Fn(V3, usize, f64) -> f64) -> Vec<Vec<usize>> {
        let (points, mut skin) = sheet(rows, together);
        tidy_rims(&points, &mut skin, distance);
        skin.chunks(rows[0].len()).map(|r| r.iter().map(|s| s.on).collect()).collect()
    }

    #[test]
    fn a_tongue_goes_to_the_surface_around_it() {
        let rows: [&[usize]; 4] = [&[0, 0, 0, 0, 0], &[1, 1, 0, 1, 1], &[1, 1, 1, 1, 1], &[1, 2, 1, 1, 1]];
        let out = tidied(&rows, &[], |_, _, _| 0.0);
        // the square alone on its surface is an opening of its own
        assert_eq!(out, [vec![0; 5], vec![1; 5], vec![1; 5], vec![1, 2, 1, 1, 1]]);
        // unless that surface is far away: half a cell farther than the tongue's own
        let far = tidied(&rows, &[], |_, k, _| if k == 1 { 0.5 } else { 0.0 });
        assert_eq!(far, rows);
        let near = tidied(&rows, &[], |_, k, _| if k == 1 { 0.2 } else { 0.0 });
        assert_eq!(near, out);
        // the rise of a step may lie on either of the two
        let (points, mut skin) = sheet(&rows, &[]);
        skin[7].rise = true;
        tidy_rims(&points, &mut skin, |_, k, _| if k == 1 { 0.5 } else { 0.0 });
        assert_eq!(skin.iter().map(|s| s.on).collect::<Vec<_>>(), out.concat());
    }

    /// Levels five by five by five unit cells, of which those that `fluid` names are kept, with a
    /// surface of this `normal` halfway between any two (none: square to the line between them).
    /// Returns the cells dropped and those filled.
    fn levelled(around: bool, normal: Option<V3>, fluid: impl Fn([u64; 3]) -> bool) -> (Vec<[u64; 3]>, Vec<[u64; 3]>) {
        let lat = Lattice { min: [0.0; 3], n0: [5; 3], h0: [1.0; 3], max_level: [L as u8; 3] };
        let mut tree = Tree { leaves: HashSet::new(), levels: HashSet::new() };
        let leaves: Vec<Leaf> = (0..125).map(|k| Leaf { l: [0; 3], i: [k % 5, k / 5 % 5, k / 25] }).collect();
        leaves.iter().for_each(|&c| tree.insert(c));
        let before: Vec<bool> = leaves.iter().map(|c| fluid(c.i)).collect();
        let mut kept = before.clone();
        let cut = |from: V3, to: V3| Some(Crossing { surface: 0, at: scale(add(from, to), 0.5), normal: normal.unwrap_or(sub(to, from)) });
        let changed = level(&lat, &tree, &leaves, &mut kept, &HashSet::new(), false, around, cut, &Progress::NONE).unwrap();
        let which = |to: bool| leaves.iter().zip(before.iter().zip(&kept)).filter(|(_, (a, b))| a != b && **b == to).map(|(c, _)| c.i).collect::<Vec<_>>();
        assert_eq!(changed.len(), which(false).len() + which(true).len());
        (which(false), which(true))
    }

    #[test]
    fn around_bodies_studs_go_and_the_rims_of_blades_stay() {
        // steps along x and z up to the sides of the box, and one cell of fluid in a notch of them
        let slope = Some([0.5f64.sqrt(), 0.0, 0.5f64.sqrt()]);
        let notch = |[x, y, z]: [u64; 3]| x + z > 4 || [x, y, z] == [2, 2, 2];
        assert_eq!(levelled(true, slope, notch), (vec![[2, 2, 2]], vec![]));
        // the same cells where the surface stands across the notch: a slot, as it is drawn
        assert_eq!(levelled(true, None, notch), (vec![], vec![]));
        // a blade one cell thick along the diagonal, which ends in the middle: filling its rim would
        // take a row of it with every round
        let blade = |[x, y, z]: [u64; 3]| x + z != 4 || y > 2;
        assert_eq!(levelled(true, slope, blade), (vec![], vec![]));
        assert!(levelled(false, slope, blade).1.contains(&[2, 2, 2]));
    }

    #[test]
    fn two_faces_of_one_cell_are_a_tongue_together() {
        // each has its lower side and the one they share along its own surface, half its outline
        let rows: [&[usize]; 3] = [&[0; 6], &[1, 1, 0, 0, 1, 1], &[1; 6]];
        assert_eq!(tidied(&rows, &[], |_, _, _| 0.0), rows);
        assert_eq!(tidied(&rows, &[(2, 1), (3, 1)], |_, _, _| 0.0), [vec![0; 6], vec![1; 6], vec![1; 6]]);
    }
}
