// SPDX-License-Identifier: AGPL-3.0-or-later
//! Light fluid beside heavy: what the pressure and the velocity do between two cells whose densities differ.
//!
//! A push that moves water by a millimetre moves air by 800. What goes to the wrong one of two cells is nothing to the heavy one, and throws
//! the light one away. Up to 0.14.0 the two cells beside a face shared all things by the way between them, as in one fluid. The air at
//! the edge of a cloud of dust 433 times as heavy, let go in a still room, went 10.8 times as fast as the cloud after one step of 5 ms and 44
//! times as fast after one of 0.5 ms, where it goes as fast as the cloud does. And on cells with slanted faces small ups and downs grew from
//! step to step in a fluid at rest.
//!
//! Two things hold on the face between the cells P and N. The fluid goes through it with one speed, so both sides get one acceleration a
//! across it, and there the pressure rises by ρ_P a and ρ_N a over a metre. And there is one pressure on the face, so along it the pressure rises the same on
//! both sides. From that follows, where mass sets how fast a push makes the fluid go:
//!
//! - **The rise over the face** lies on its two sides by the mass on the way: the part w ρ_P/(w ρ_P + (1 − w) ρ_N) on the side of P, which
//!   has the share w of the way ([`Jumps::over`]). What the pressure does along the face has no part in this, and goes straight from the centre to
//!   the middle of the face.
//! - **The slopes in a cell** see the way to the other side as if it were all of the cell's own fluid. Across the face that is ρ̄/ρ_P times as long, where ρ̄ is the
//!   mean density on the way ([`slopes_of_pressure`]). The force in the cells, the pressure equation, the pressure on the walls and what is foreseen of it at closed
//!   sides all take these slopes. With those of one fluid in the pressure equation alone, or on the walls alone, light layers in tetrahedra that were pushed across
//!   were off by 13 and 9 times what is right, and noise grew. A wall counts in all of them by its push along its normal ([`crate::simple`], `walls.rs`), and not by
//!   the value on it. That value goes by the slope along the wall too, and comes to the pressure equation a pass late: in a light cell between two walls and two heavy
//!   cells noise grew 1.9 times in every round.
//! - **The velocity** goes to the faces without its slopes ([`Jumps::steepness`]). Two layers may slide past each other, and a slope over both
//!   says nothing of either. With it heavy layers of prisms, pushed along with light ones between them, went 8.7 times as fast as they should.
//! - **The coefficient** by which the pressure pushes the fluid through a face is that of the mean density there ([`crate::simple`]).
//!
//! A steady run has no time in which a push makes the fluid go faster. Friction holds the flow back there, in a heavy fluid as in a light one of
//! the same viscosity, and the cells share by the way as in one fluid. With the shares by mass thick oil under a lid that moves, heavy and light in cells side by side,
//! was off by up to 0.17 of the lid's speed in a steady run. In time, where the steps are long against what friction takes, they make an error that
//! goes with the square of the size of the cells, as others do: 0.42, 0.10 and 0.05 % of the lid's speed for a round drop 100 times as heavy on 12, 24 and 36 cells.
//!
//! **Along the face** the slopes of the two cells are one and the same but for their errors, in every run. The lighter cell feels those the most, so its own
//! slope counts the more: the mean goes by what each slope makes its own fluid go faster by, g/ρ ([`Jumps::along`]). With the plain mean what was off in a heavy
//! cell's slope pushed the light cell beside it a hundred times too hard, and on prisms and tetrahedra with cells of 100 : 1 noise grew in every step.

use super::{face_d, factors_of, slopes_of_rises, solve3, FaceD};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::dot;

/// The densities of the cells, where what goes on between them has to go by these.
#[derive(Clone, Copy)]
pub(crate) struct Jumps<'a> {
    /// The density of every cell, in any unit.
    pub density: &'a [f64],
    /// Whether mass sets how fast a push makes the fluid go, as in time, or friction, as in a steady run.
    pub by_mass: bool,
}

impl Jumps<'_> {
    /// The densities of the owner and the neighbour of the inner face `f`.
    fn beside(&self, m: &FvMesh, f: usize) -> [f64; 2] {
        [self.density[m.mesh.owner()[f]], self.density[m.mesh.neighbour()[f]]]
    }

    /// The owner's share of what the pressure rises by across the inner face `f`.
    pub fn over(&self, m: &FvMesh, f: usize) -> f64 {
        let w = m.share_of_way(f);
        if !self.by_mass {
            return w;
        }
        let [p, n] = self.beside(m, f);
        w * p / (w * p + (1.0 - w) * n)
    }

    /// The owner's share of the mean of the two cells' slopes along the inner face `f`, where its share is `w` in one fluid.
    pub fn along(&self, m: &FvMesh, f: usize, w: f64) -> f64 {
        let [p, n] = self.beside(m, f);
        w * n / (w * n + (1.0 - w) * p)
    }

    /// How many times as long the way over the inner face `f` is to its cell `c`, by the mass on it: the mean density there over that of the cell.
    fn longer(&self, m: &FvMesh, c: usize, f: usize) -> f64 {
        let (w, [p, n]) = (m.share_of_way(f), self.beside(m, f));
        (w * p + (1.0 - w) * n) / self.density[c]
    }

    /// The most that a pressure which rises by `rise` over the face `f` may rise by there to the cell `c`: that, or what it would if all of the
    /// way were in the cell's own fluid. For [`super::held_to_rises`].
    pub fn most(&self, m: &FvMesh, c: usize, f: usize, rise: f64) -> f64 {
        if !self.by_mass || f >= m.n_internal() {
            return rise;
        }
        rise / self.longer(m, c, f).min(1.0)
    }

    /// The coefficient by which the pressure pushes the fluid through the inner face `f` where nothing but its mass holds it back, that of the mean density, over
    /// the mean of those of the two cells.
    pub fn lets(&self, m: &FvMesh, f: usize) -> f64 {
        if !self.by_mass {
            return 1.0;
        }
        let (w, [p, n]) = (m.share_of_way(f), self.beside(m, f));
        1.0 / ((w * p + (1.0 - w) * n) * (w / p + (1.0 - w) / n))
    }

    /// The slopes in the cells of a pressure that rises by `rise[f]` over every face, as each cell sees it. Otherwise [`slopes_of_rises`].
    fn slopes(&self, m: &FvMesh, closed: Vec<bool>, rise: &[f64], over: &[f64]) -> Vec<V3> {
        if !self.by_mass {
            return slopes_of_rises(m, closed, rise, over);
        }
        let (own, ni) = (m.mesh.owner(), m.n_internal());
        let out = |c: usize, f: usize| if f >= ni || own[f] == c { rise[f] } else { -rise[f] };
        let over = |b: usize| over.get(b).copied().unwrap_or(0.0);
        let mut slope = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| self.slope_in(m, &closed, c, |f| out(c, f), over));
        for k in &factors_of(m, closed).by_faces {
            slope[k.cell] = k.gradient(|f, _| if f < ni { out(k.cell, f) / self.longer(m, k.cell, f) } else { rise[f] });
        }
        slope
    }

    /// The slope in the cell `c` of a pressure that rises by `rise(f)` on the way out through each of its faces, and by `over(b)` to the boundary's closed face `b`.
    fn slope_in(&self, m: &FvMesh, closed: &[bool], c: usize, rise: impl Fn(usize) -> f64, over: impl Fn(usize) -> f64) -> V3 {
        let ni = m.n_internal();
        let (mut a, mut b) = ([[0.0f64; 3]; 3], [0.0f64; 3]);
        for &f in m.mesh.cell_faces(c) {
            let (way, weight, rise) = match face_d(m, closed, c, f) {
                FaceD::Empty(n, _) => {
                    let (far, over) = (dot(m.delta[f], n), over(f - ni));
                    (n, 1.0, if over != 0.0 && far > 0.0 { over / far } else { 0.0 })
                }
                FaceD::To(d) => {
                    let s = m.area_seen_by(f, c);
                    let more = if f < ni { (self.longer(m, c, f) - 1.0) * dot(d, s) / dot(s, s) } else { 0.0 };
                    let d: V3 = std::array::from_fn(|k| d[k] + more * s[k]);
                    (d, 1.0 / dot(d, d), rise(f))
                }
            };
            for i in 0..3 {
                (0..3).for_each(|j| a[i][j] += weight * way[i] * way[j]);
                b[i] += weight * way[i] * rise;
            }
        }
        solve3(a, b)
    }

    /// How much of its slopes the velocity goes to the faces of every cell with: (4 ρ ρ'/(ρ + ρ')²)² for the neighbour whose density ρ' is the most unlike the cell's
    /// own. That is 0.79 beside one of twice the density, 0.11 at 10 : 1 and 0.0015 at 100 : 1. `None` where it is all of them.
    pub fn steepness(&self, m: &FvMesh) -> Option<Vec<f64>> {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        self.by_mass.then(|| {
            crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
                let r = self.density[c];
                let beside = m.mesh.cell_faces(c).iter().filter(|f| **f < ni).map(|&f| self.density[if own[f] == c { nb[f] } else { own[f] }]);
                beside.map(|o| (4.0 * r * o / (r + o).powi(2)).powi(2)).fold(1.0, f64::min)
            })
        })
    }
}

/// The slopes in the cells of a pressure that rises by `rise[f]` over every face: those of [`slopes_of_rises`], and where the density `jumps` what every cell sees of it.
pub(crate) fn slopes_of_pressure(m: &FvMesh, closed: Vec<bool>, rise: &[f64], over: &[f64], jumps: Option<Jumps>) -> Vec<V3> {
    match jumps {
        Some(jumps) => jumps.slopes(m, closed, rise, over),
        None => slopes_of_rises(m, closed, rise, over),
    }
}

/// What a rise of 1 on the way to each of the closed `faces` of the boundary adds to the slope that [`slopes_of_pressure`] gives its cell. (None of them in a crushed stack.)
pub(crate) fn slopes_of_closed_faces(m: &FvMesh, closed: Vec<bool>, faces: &[usize], jumps: Option<Jumps>) -> Vec<V3> {
    let Some(jumps) = jumps.filter(|j| j.by_mass) else { return super::slopes_of_closed_faces(m, closed, faces.iter().copied()) };
    let ni = m.n_internal();
    crate::team::map(faces.len(), crate::par::MIN_LEN, |k| {
        let f = faces[k];
        jumps.slope_in(m, &closed, m.mesh.owner()[f], |_| 0.0, |b| if b + ni == f { 1.0 } else { 0.0 })
    })
}

/// The slopes `slope` of the cells, each times its `share` ([`Jumps::steepness`]).
pub(crate) fn less_steep(slope: &[V3], share: &[f64]) -> Vec<V3> {
    slope.iter().zip(share).map(|(g, s)| g.map(|g| s * g)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Bc, ScalarField};
    use crate::grad::{held_to_rises, rises, through_faces, through_faces_of};
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    /// The closed patches of `m` for a field that is given on all of them.
    fn none(m: &FvMesh) -> Vec<bool> {
        vec![false; m.mesh.patches().len()]
    }

    /// How far the vectors `a` are from `right(c)`, over its length, in the worst cell where `of(c)`.
    fn off(a: &[V3], right: impl Fn(usize) -> V3, of: impl Fn(usize) -> bool) -> f64 {
        let far = |c: usize| {
            let (d, r): (V3, V3) = (std::array::from_fn(|k| a[c][k] - right(c)[k]), right(c));
            (dot(d, d) / dot(r, r)).sqrt()
        };
        (0..a.len()).filter(|c| of(*c)).map(far).fold(0.0, f64::max)
    }

    /// Layers two cells thick of a fluid and of one 100 times as heavy get one acceleration across them, so the pressure rises a hundred times as fast in the
    /// heavy ones. Along them it rises evenly. Every cell sees the slope in its own fluid, and is pushed by it.
    #[test]
    fn every_cell_sees_the_slope_in_its_own_fluid() {
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet] {
            let m = FvMesh::new(BlockMesh::new([8, 5, 4], [0.0; 3], [8.0, 5.0, 4.0]).shape(shape).build().unwrap());
            let of = |x: f64| if (x / 2.0) as i64 % 2 == 0 { 1.0 } else { 100.0 };
            // ∫ρ dx, and the even slope along the layers
            let pressure = |x: &V3| {
                let (pairs, rest) = ((x[0] / 4.0).floor(), x[0] % 4.0);
                202.0 * pairs + rest.min(2.0) + 100.0 * (rest - 2.0).max(0.0) + 0.7 * x[1] - 0.3 * x[2]
            };
            let density: Vec<f64> = m.mesh.cell_centres().iter().map(|x| of(x[0])).collect();
            let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::Fixed);
            p.cells = m.mesh.cell_centres().iter().map(pressure).collect();
            p.boundary = m.mesh.face_centres()[m.n_internal()..].iter().map(pressure).collect();
            let rise = rises(&m, &p);
            let (right, light) = (|c: usize| [density[c], 0.7, -0.3], |c: usize| density[c] == 1.0);
            let jumps = Some(Jumps { density: &density, by_mass: true });
            let slope = slopes_of_pressure(&m, none(&m), &rise, &[], jumps);
            let push = through_faces_of(&m, &p, &rise, &slope, jumps);
            let (in_slope, in_push) = (off(&slope, right, |_| true), off(&push, right, |_| true));
            let plain = slopes_of_pressure(&m, none(&m), &rise, &[], None);
            let (plain_slope, plain_push) = (off(&plain, right, light), off(&through_faces(&m, &p, &rise, &plain), right, light));
            println!("{shape:?}: the slopes are off by {in_slope:.1e} and the push by {in_push:.1e}, as in one fluid {plain_slope:.1} and {plain_push:.1} in the light cells");
            assert!(in_slope < 1e-11 && in_push < 1e-11, "{shape:?}: {in_slope:e}, {in_push:e}");
            assert!(plain_slope > 10.0 && plain_push > 10.0, "{shape:?}: {plain_slope}, {plain_push}");
        }
    }

    /// Cells so long that they hold their slopes to what the pressure rises by at their faces leave these slopes as they are.
    #[test]
    fn the_slopes_beside_a_jump_are_not_held_back() {
        // triangles 32 times as long as high, in layers two cells high
        let m = FvMesh::new(BlockMesh::new_2d(12, 8, [0.0; 2], [12.0 * 32.0, 8.0], 1.0).shape(CellShape::Prism).build().unwrap());
        assert!(m.giving_way().expect("such triangles give way").iter().filter(|g| **g).count() > m.n_cells() / 2);
        let heavy = |y: f64| (y / 2.0) as i64 % 2 == 1;
        let pressure = |x: &V3| 202.0 * (x[1] / 4.0).floor() + (x[1] % 4.0).min(2.0) + 100.0 * (x[1] % 4.0 - 2.0).max(0.0);
        let density: Vec<f64> = m.mesh.cell_centres().iter().map(|x| if heavy(x[1]) { 100.0 } else { 1.0 }).collect();
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::Fixed);
        p.cells = m.mesh.cell_centres().iter().map(pressure).collect();
        p.boundary = m.mesh.face_centres()[m.n_internal()..].iter().map(pressure).collect();
        let rise = rises(&m, &p);
        let jumps = Jumps { density: &density, by_mass: true };
        let slope = slopes_of_pressure(&m, p.bcs.iter().map(|b| *b == Bc::Empty).collect(), &rise, &[], Some(jumps));
        let held = held_to_rises(&m, &p, |c, f| jumps.most(&m, c, f, rise[f]), slope);
        let worst = off(&held, |c| [0.0, density[c], 0.0], |_| true);
        assert!(worst < 1e-10, "{worst:e}");
    }

    /// Where both sides have the same density nothing differs from one fluid, on uneven and crooked cells too.
    #[test]
    fn an_even_density_changes_nothing() {
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Poly, CellShape::Tet] {
            let m = FvMesh::new(BlockMesh::new([6, 6, 4], [0.0; 3], [1.0; 3]).grading([4.0, 0.5, 1.0]).shape(shape).distort(0.2).build().unwrap());
            let n = m.n_cells();
            let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::Fixed);
            p.cells = (0..n).map(|c| ((c * c * 7919) % 1009) as f64 / 1009.0 - 0.5).collect();
            let rise = rises(&m, &p);
            let (slope, density) = (slopes_of_pressure(&m, none(&m), &rise, &[], None), vec![3.7; n]);
            let push = through_faces(&m, &p, &rise, &slope);
            for by_mass in [true, false] {
                let jumps = Jumps { density: &density, by_mass };
                let with = slopes_of_pressure(&m, none(&m), &rise, &[], Some(jumps));
                let (in_slope, in_push) = (off(&with, |c| slope[c], |_| true), off(&through_faces_of(&m, &p, &rise, &with, Some(jumps)), |c| push[c], |_| true));
                assert!(in_slope < 1e-9 && in_push < 1e-9, "{shape:?}, by mass {by_mass}: {in_slope:e}, {in_push:e}");
                assert!(jumps.steepness(&m).is_none_or(|s| s.iter().all(|s| *s == 1.0)));
            }
        }
    }

    /// The velocity of a cell goes to its faces with less and less of its slopes the more its neighbours' density differs, lighter or heavier.
    #[test]
    fn a_jump_takes_the_slopes_out_of_the_velocity() {
        let m = FvMesh::new(BlockMesh::new([2, 1, 1], [0.0; 3], [2.0, 1.0, 1.0]).build().unwrap());
        for (ratio, share) in [(1.0, 1.0), (1.2, 0.984), (2.0, 0.790), (10.0, 0.109), (100.0, 0.0015)] {
            for density in [[1.0, ratio], [3.0 * ratio, 3.0]] {
                let s = Jumps { density: &density, by_mass: true }.steepness(&m).unwrap();
                assert!(s.iter().all(|s| (s - share).abs() < 6e-4), "{ratio} : 1: {s:?}");
                assert!(Jumps { density: &density, by_mass: false }.steepness(&m).is_none());
            }
        }
    }
}
