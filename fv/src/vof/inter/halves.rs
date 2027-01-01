// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where in a cell the water lies.
//!
//! A cell that the surface cuts has one density, that of its mixture. But the water in it lies at one end, where the fraction rises towards
//! the cells that are full. On the way from the centre of the cell to a face at that end there is mostly water, on the way to the face opposite
//! mostly air, and along the surface as much of both as in the whole cell. A force on the one face has the water to move, and on the other the
//! air. So the pressure's coefficient on a face takes each half of the way between two centres with what lies there (`on_the_faces`), and a
//! cell gains what its faces gain by how heavy the halves are (`face_sums`): it is their momentum that it has.
//!
//! With the mixture on both sides the air beside a full cell had to push some of the water of the cell next to it, and the thin stream of
//! air that fills the room behind an edge could not get past a cell with a little water in it: water that shot past the edge of a box was
//! sucked down onto its top, and filled the dry side of a square stern.
//!
//! How much of its water a cell has in which half follows from the slope of the density between the cells ([`TwoPhase::heavy_side`]): the slope
//! in the cell is that slope made steeper, until the heavy half holds all that it can, but no more than [`STEEPER`] times. Spray that
//! is spread evenly has none.
//!
//! The same holds for the part of a face's gain that the line between two centres misses where it leans on the face ([`TwoPhase::askew_gain`]). It takes the
//! gain of the cells on both sides, and beside a surface the air gains hundreds of times what the water does. A face with water behind it can
//! have no more of that than it moves of the air: each cell counts by how much its half stands against a force ([`TwoPhase::shares_of_the_way`]).
//!
//! Only what the density does counts so, the inertia of the fluid. Friction holds the cell as a whole.

use super::edges::Crossed;
use super::TwoPhase;
use crate::field::ScalarField;
use crate::grad;
use crate::{ops, par, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, sub};

/// How much steeper than between the cells the density may rise in a cell. Between a full and an empty neighbour it rises by a quarter of the
/// step in half a cell, and at a surface along the faces the heavy half of a cell holds up to half of the step more than the cell.
pub(crate) const STEEPER: f64 = 2.0;

/// How heavy what a force on a face moves in the cells is, over the mixture of the cell.
pub(super) struct Halves {
    /// For each cell the slope of that along the way to a face (1/m) and the most that it comes to. Nothing in a cell with one fluid.
    slopes: Vec<[f64; 4]>,
    /// For the cells at sharp edges (`edges::Crossed::cells`) the same of a mixture whose fluids lie side by side, each free to go at its own pace.
    side_by_side: Vec<f64>,
}

impl Halves {
    /// Whether the cell is the same all over.
    #[inline(always)]
    pub(super) fn even(&self, c: usize) -> bool {
        self.slopes[c][3] == 0.0
    }

    /// How heavy the half of cell `c` towards its face `f` is.
    #[inline(always)]
    pub(super) fn half(&self, m: &FvMesh, c: usize, f: usize) -> f64 {
        let [x, y, z, most] = self.slopes[c];
        if most == 0.0 {
            return 1.0;
        }
        1.0 + dot([x, y, z], way_to(m, c, f)).clamp(-most, most)
    }

    /// How heavy what a force on the face `f` of cell `c` moves is: that half of the cell, but on a side that the stream over a sharp edge has `crossed` at
    /// one end the fluids side by side.
    #[inline(always)]
    pub(super) fn moved(&self, m: &FvMesh, crossed: &Crossed, c: usize, f: usize) -> f64 {
        crossed.place(c, f).map_or_else(|| self.half(m, c, f), |k| self.side_by_side[k])
    }

    /// How a face of cell `c` counts in the fit of a velocity to the fluxes (see `face_sums`).
    pub(super) fn of_fluxes<'a>(&'a self, m: &'a FvMesh, c: usize) -> impl Fn(usize) -> [f64; 2] + 'a {
        move |f| [self.half(m, c, f); 2]
    }

    /// How a face of cell `c` counts in the sum of what the forces on the faces give the cell: its momentum.
    pub(super) fn of_gains<'a>(&'a self, m: &'a FvMesh, crossed: &'a Crossed, c: usize) -> impl Fn(usize) -> [f64; 2] + 'a {
        move |f| [self.half(m, c, f), self.moved(m, crossed, c, f)]
    }
}

/// The way from the centre of cell `c` to the middle of its face `f`, as the cell sees it.
#[inline(always)]
pub(super) fn way_to(m: &FvMesh, c: usize, f: usize) -> V3 {
    let fc = m.mesh.face_centres()[f];
    if m.mesh.owner()[f] == c {
        sub(fc, m.mesh.cell_centres()[c])
    } else {
        m.from_owner(f, sub(fc, m.mesh.neighbour_centre(f)))
    }
}

impl TwoPhase {
    /// How heavy the halves of the way between the centres are, `inertia` how much of what holds a cell against a force is its mass (0 to 1).
    pub(super) fn halves(&self, inertia: impl Fn(usize) -> f64 + Sync) -> Halves {
        let m = &self.m;
        let slopes = par::map(m.n_cells(), |c| {
            let Some((slope, more)) = self.heavy_side(c) else { return [0.0; 4] };
            let rises: f64 = m.mesh.cell_faces(c).iter().map(|&f| dot(slope, way_to(m, c, f)).powi(2)).sum();
            let by = inertia(c) / self.rho[c];
            let steep = by * (more / (0.5 * rises).sqrt().max(f64::MIN_POSITIVE)).min(STEEPER);
            [steep * slope[0], steep * slope[1], steep * slope[2], by * more]
        });
        let side_by_side = self.crossed.cells.iter().map(|&(c, _)| self.side_by_side(c, inertia(c))).collect();
        Halves { slopes, side_by_side }
    }

    /// How much of what a face moves belongs to its owner (0 to 1): each cell counts by how near it is, and by how much its half of the way between the
    /// two centres stands against a force across the face, with the pressure's coefficients `r_a` of the cells.
    pub(super) fn shares_of_the_way(&self, r_a: &[Vec<f64>], halves: &Halves) -> Vec<f64> {
        let m = &self.m;
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        // (between two planes close together a thick fluid hardly moves towards them: that says nothing about the other ways)
        let across = |c: usize, f: usize| if r_a.len() == 1 { 1.0 / r_a[0][c] } else { r_a.iter().zip(sf[f]).map(|(r, s)| s * s / r[c]).sum() };
        let stands = |c: usize, f: usize| halves.moved(m, &self.crossed, c, f) * across(c, f);
        par::map(m.n_internal(), |f| {
            let near = ops::way_weight(m.weight[f]);
            let (o, n) = (near * stands(own[f], f), (1.0 - near) * stands(nb[f], f));
            o / (o + n)
        })
    }

    /// How heavy the mixture in cell `c` is for a force that moves its fluids side by side, each by its own density, over the mixture as one.
    fn side_by_side(&self, c: usize, inertia: f64) -> f64 {
        let eases = |share: f64, rho: f64| share / (inertia * rho / self.rho[c] + 1.0 - inertia);
        let ease = match &self.multiphase {
            Some(mp) => mp.fluids.iter().zip(&mp.fractions).map(|(fluid, f)| eases(f.cells[c].clamp(0.0, 1.0), fluid.rho)).sum(),
            None => {
                let (a, ph) = (self.alpha.cells[c].clamp(0.0, 1.0), self.settings.phases);
                eases(a, ph.rho_water) + eases(1.0 - a, ph.rho_air)
            }
        };
        1.0 / f64::max(ease, 1.0)
    }

    /// The slope of the density at cell `c`, and how much heavier than the cell the half of it is that holds its heaviest fluids; `None`
    /// with one fluid in it.
    fn heavy_side(&self, c: usize) -> Option<(V3, f64)> {
        let slope = |of: &ScalarField, by: f64| grad::least_squares_at(&self.m, of, c).map(|x| by * x);
        let Some(mp) = &self.multiphase else {
            let (a, ph) = (self.alpha.cells[c], self.settings.phases);
            let step = ph.rho_water - ph.rho_air;
            return super::gravity::cut(a).then(|| (slope(&self.alpha, step), step.abs() * a.min(1.0 - a)));
        };
        let mut there: Vec<(f64, f64)> = mp.fluids.iter().zip(&mp.fractions).map(|(fluid, f)| (fluid.rho, f.cells[c].max(0.0))).collect();
        there.sort_by(|a, b| b.0.total_cmp(&a.0));
        // the heaviest first, until they fill half of the cell
        let (mut left, mut heavy) = (0.5f64, 0.0);
        for (rho, share) in there {
            let takes = left.min(share);
            heavy += 2.0 * rho * takes;
            left -= takes;
        }
        let more = heavy - self.rho[c] * (1.0 - 2.0 * left);
        if more <= 1e-10 * self.rho[c] {
            return None;
        }
        let slopes = mp.fluids.iter().zip(&mp.fractions).map(|(fluid, f)| slope(f, fluid.rho));
        Some((slopes.fold([0.0; 3], |a, b| [0, 1, 2].map(|i| a[i] + b[i])), more))
    }
}

#[cfg(test)]
mod tests {
    use super::super::{on_the_faces, FreeSurfaceBc, Settings};
    use super::*;
    use crate::vof::{Fluid, Multiphase, Region};
    use crate::PatchKind;
    use fluidcraft_mesh::block::BlockMesh;

    const UP: V3 = [0.0, 1.0, 0.0];

    /// A closed box of 3 by 7 cells of 1 m with water up to `level`.
    fn water_up_to(level: f64) -> TwoPhase {
        in_a_box_that_leans(0.0, level)
    }

    /// The same with every row of cells further to the right than the one below it, by `lean` metres.
    fn in_a_box_that_leans(lean: f64, level: f64) -> TwoPhase {
        let mesh = BlockMesh::new_2d(3, 7, [0.0; 2], [3.0, 7.0], 1.0);
        let mut mesh = (0..4).fold(mesh, |mesh, k| mesh.side(k, "walls", PatchKind::Wall)).build().unwrap();
        mesh.set_points(mesh.points().iter().map(|x| [x[0] + lean * x[1], x[1], x[2]]).collect());
        let mut s = TwoPhase::new(FvMesh::new(mesh), &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], Settings { gravity: [0.0, -9.81, 0.0], ..Default::default() }).unwrap();
        s.set_calm_water(level);
        s
    }

    /// The cell in the middle column at the height `y`, and its faces: the lower, the upper and one beside it.
    fn at(s: &TwoPhase, y: f64) -> (usize, [usize; 3]) {
        let (mesh, near) = (&s.m.mesh, |x: V3, to: [f64; 2]| (x[0] - to[0]).abs() + (x[1] - to[1]).abs() < 0.1);
        let c = (0..s.m.n_cells()).find(|&c| near(mesh.cell_centres()[c], [1.5, y])).unwrap();
        let face = |to: [f64; 2]| *mesh.cell_faces(c).iter().find(|&&f| near(mesh.face_centres()[f], to)).unwrap();
        (c, [face([1.5, y - 0.5]), face([1.5, y + 0.5]), face([1.0, y])])
    }

    /// In a cell that is half full there is water alone below its centre and air alone above it. So the pressure on its lower face has water to
    /// move, up to the surface, and that on its upper face air.
    #[test]
    fn a_half_full_cell_is_water_below_and_air_above() {
        let s = water_up_to(3.5);
        let ph = s.settings.phases;
        let (c, [below, above, beside]) = at(&s, 3.5);
        let halves = s.halves(|_| 1.0);
        let weight = |f: usize| s.rho[c] * halves.half(&s.m, c, f);
        for (what, is, right) in [("below", weight(below), ph.rho_water), ("above", weight(above), ph.rho_air), ("beside", weight(beside), s.rho[c])] {
            assert!((is / right - 1.0).abs() < 1e-9, "{what}: {is} kg/m³ for {right}");
        }
        let light: Vec<f64> = s.rho.iter().map(|rho| 1.0 / rho).collect();
        let on_faces = on_the_faces(&s.m, &light, |c, f| halves.half(&s.m, c, f));
        for (f, rho) in [(below, ph.rho_water), (above, ph.rho_air)] {
            assert!((on_faces[f] * rho - 1.0).abs() < 1e-9, "{} for {}", on_faces[f], 1.0 / rho);
        }
        // the cells that are full or empty are the same all over, and a cell that friction alone holds is one body
        assert!((0..s.m.n_cells()).all(|k| halves.even(k) == !(3.0..4.0).contains(&s.m.mesh.cell_centres()[k][1])));
        let held = s.halves(|_| 0.0);
        assert_eq!(held.half(&s.m, c, below), 1.0);
    }

    /// Where a cell is a quarter full, its lower half is half full. Spray that is spread evenly has none of this.
    #[test]
    fn a_little_water_lies_at_the_end_and_spray_everywhere() {
        let s = water_up_to(3.25);
        let ph = s.settings.phases;
        let (c, [below, above, _]) = at(&s, 3.5);
        let halves = s.halves(|_| 1.0);
        let weight = |f: usize| s.rho[c] * halves.half(&s.m, c, f);
        let (low, high) = (weight(below), weight(above));
        assert!((low / (0.5 * (ph.rho_water + ph.rho_air)) - 1.0).abs() < 1e-9, "{low} kg/m³ below");
        assert!((high / ph.rho_air - 1.0).abs() < 1e-9, "{high} kg/m³ above");

        let mut s = water_up_to(0.0);
        s.alpha.cells.fill(0.25);
        s.alpha.update_boundary(&s.m, None);
        s.update_properties();
        let halves = s.halves(|_| 1.0);
        let ways = s.m.mesh.cell_faces(c).iter().map(|&f| halves.half(&s.m, c, f));
        assert!(ways.clone().all(|w| (w - 1.0).abs() < 1e-12), "{:?}", ways.collect::<Vec<_>>());
    }

    /// With more fluids the heaviest half of a cell takes the heaviest of them until it is full.
    #[test]
    fn of_three_fluids_the_heaviest_lie_at_the_end() {
        let mut s = water_up_to(0.0);
        let fluid = |name: &str, rho: f64, mu: f64| Fluid { name: name.into(), rho, mu };
        let fluids = vec![fluid("Water", 1000.0, 1e-3), fluid("Oil", 800.0, 0.03), fluid("Air", 1.0, 1.8e-5)];
        let mut mp = Multiphase::new(&s.m, &s.alpha, fluids).unwrap();
        for (k, from, to) in [(0, 0.0, 3.3), (1, 3.3, 3.7)] {
            mp.place(&s.m, k, &Region::Layer { up: UP, from, to });
        }
        s.settings.phases = mp.phases();
        s.multiphase = Some(mp);
        s.start_multiphase();
        let (c, _) = at(&s, 3.5);
        let (slope, more) = s.heavy_side(c).unwrap();
        // three fifths of the lower half are water and the rest is oil
        let right = 0.6 * 1000.0 + 0.4 * 800.0 - s.rho[c];
        assert!((more / right - 1.0).abs() < 1e-6, "{more} for {right} kg/m³");
        // it rises downwards, from the air above to the water below
        assert!((slope[1] / -499.5 - 1.0).abs() < 1e-6 && slope[0].abs() < 1e-6, "{slope:?}");
        assert!(s.heavy_side(at(&s, 1.5).0).is_none() && s.heavy_side(at(&s, 5.5).0).is_none());
    }

    /// A force along the surface moves the water and the air beside each other, each as its density lets it, and drives nothing through the surface: what
    /// the flux gains along a line that leans over it is taken back. (By how near the cells are, the face took half of what the air gains, two hundred
    /// times what the force makes of what is behind it.)
    #[test]
    fn a_force_along_the_surface_drives_nothing_through_it() {
        for (level, y, left) in [(4.0, 3.5, 1e-9), (4.0, 4.5, 1e-9), (3.5, 3.5, 0.6)] {
            let mut s = in_a_box_that_leans(0.5, level);
            let along: Vec<f64> = s.m.mesh.cell_centres().iter().map(|x| -x[0]).collect();
            s.p_rgh.cells = along;
            s.p_rgh.update_boundary(&s.m, None);
            let halves = s.halves(|_| 1.0);
            let r_a = vec![s.rho.iter().map(|rho| 1.0 / rho).collect::<Vec<f64>>()];
            let on_faces = on_the_faces(&s.m, &r_a[0], |c, f| halves.half(&s.m, c, f));
            let gain = s.gain(&vec![0.0; s.m.mesh.n_faces()], &on_faces, &halves);
            let askew = s.askew_gain(&gain.straight, &gain.cells, &s.shares_of_the_way(&r_a, &halves), None);
            let (mesh, near) = (&s.m.mesh, |x: V3, to: [f64; 2]| (x[0] - 0.5 * x[1] - to[0]).abs() + (x[1] - to[1]).abs() < 0.1);
            let c = (0..s.m.n_cells()).find(|&c| near(mesh.cell_centres()[c], [1.5, y])).unwrap();
            for f in mesh.cell_faces(c).iter().copied().filter(|&f| mesh.face_areas()[f][0].abs() < 1e-9 && f < s.m.n_internal()) {
                let share = (gain.straight[f] + askew[f]) / gain.straight[f];
                assert!(gain.straight[f].abs() > 1e-4 && share.abs() < left, "water up to {level} m, the cell at {y} m: {share:.3} of {:.2e} m³/s goes through", gain.straight[f]);
            }
        }
    }
}
