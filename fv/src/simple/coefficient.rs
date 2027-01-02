// SPDX-License-Identifier: AGPL-3.0-or-later
//! How a narrow and a wide cell beside each other count in what goes through the face between them.
//!
//! The pressure on a face goes by the weights of [`FvMesh::weight`]: the cell counts for more whose centre is nearer, the narrow one. **What goes
//! through the face goes by the shares that the two have of the way between their centres** ([`FvMesh::share_of_way`]), the wide one counts for more. That
//! holds for the velocity, for the coefficient by which the pressure's slope pushes the fluid through, and for the slopes in the two cells where the face
//! does not stand straight across that way.
//!
//! - **The velocity.** The work that the pressure does on the fluid in the cells, Σ u·S p_f over their faces, is what it takes to push the fluid
//!   through the faces, Σ F (p_P − p_N), when F has the velocities by the opposite weights of p_f. With the same weights in both, what is left between the two went
//!   into every bit of noise. It has no sign, and grows with how unlike the two cells are. A wide cell with four and five
//!   narrow neighbours on its sides (above the wall layers of a part that is turned in two directions) went one way and its fluxes the other: air at rest
//!   got 6 % faster in every iteration there, and 23 % with a momentum relaxation of 0.9. Cells need not be that unlike. Where they are thin across the faces a
//!   little is enough: with the usual weights for cells up to twice as wide as each other, noise round the axis of a tank of still water grew 7·10⁵ times in 100
//!   iterations between 96 thin wedges, every other one twice as wide, and some cells at the shaft of a stirrer went 17 times as fast as its tips.
//! - **The coefficient.** A cell gets the mean of the pressure's slopes at its faces, each for the half of the cell on that side. So what the pressure
//!   changes the velocities of the cells by, squared, is no more than what it changes the fluxes by, over the ways between the centres, if a
//!   face has the mean of r_P and r_N by the shares of the way. With less, a pressure that goes up and down from cell to cell gives the cells more than the fluxes take
//!   away. By the pressure's own weights all faces of a wide cell had about the coefficient of its narrow
//!   neighbours: where wide and narrow cells follow each other along the flow, noise grew from 5:1, and at 9:1 the run was lost, with
//!   first-order upwind too.
//! - **The slopes aside.** HbyA holds r times the slope of the pressure in every cell, and goes to the face by the shares. What the pressure
//!   equation has of these slopes ([`ops::laplacian_by`]) must be the same mean, or it is the slope of one cell against that of the other. Each pass of the correction then
//!   made more noise: 13 % an iteration with none, 23 % with one, 61 % with eight. So must that of every force which the pressure stands against
//!   ([`super::ways`]): else the weight of layered air in a room of tetrahedra leaves a wind of its own.
//! - **The slopes of HbyA.** They take its r times the slope of the pressure from the cell to the face, and where r changes from cell to cell they hold that change. The
//!   coefficient on the face, the mean of the two, does not. What is left between them drives fluid through the faces of layers that grow from
//!   a wall: round a cylinder that turns, with layers 1.8 times as thick as the one before, the pressure rose 3.2 % too little and the torque was 1.6 % too
//!   large; without it they are 0.1 and 0.8 % off. So the slopes are made with one r for both sides of every face ([`without_the_change`]). It is the harmonic
//!   mean of the two, never more than twice the smaller: with a wide cell's own r the ups and downs of the pressure in a narrow neighbour went on to
//!   all faces of the wide cell, and noise in still air grew to 10¹² times what it was in 30 iterations. That is for cells that follow each other in layers. Towards
//!   a cell that is many times thinner the slopes of HbyA keep the change ([`ALIKE`], [`UNLIKE`]): without it the push of the pressure goes to the face as it is in the
//!   wide cell, while what the momentum equation has made of the velocity goes there with its slopes, and the cell answers each change by more than the
//!   change. Noise in still water round a propeller's blade, where large cells have the lids of thin layers at their sides, grew by 3 % in every iteration. It goes by
//!   how thick the cells are and not by the coefficients: those differ by more at the edge of a zone whose frame turns, and there the one r belongs.
//!
//! Where the density changes from cell to cell, in a run in time, a push makes the fluid go by its mass: r is about Δt/ρ. What it makes of a face is then Δt over
//! the mean density on the way ([`mean_by_mass`]), and what does not change from the one cell to the other is not r but rρ, with which HbyA's slopes are made
//! ([`crate::grad::jumps`]).
//!
//! These are the volume-weighted interpolations of Trias et al. (J. Comput. Phys. 258, 2014, 246) and Hopman et al. (arXiv 2408.06821), after Verstappen and
//! Veldman (J. Comput. Phys. 187, 2003, 343): with them the pressure takes energy out of every flow, and never feeds one, on distorted cells too.

use crate::{grad, FvMesh, V3};

/// Cells of which one is no more than this many times as thick as the other, across the face between them, count as cells that follow each other in layers
/// ([`without_the_change`]). It goes by the ways from their centres to the face. Where a mesh goes from one size of cells to half of it that is 2.
pub(crate) const ALIKE: f64 = 2.0;

/// And from this many times on they do not.
pub(crate) const UNLIKE: f64 = 4.0;

/// The values `v` of the cells on the faces, on the inner ones the mean of the two by their shares of the way between the centres, and on the
/// boundary that of the cell there.
pub(super) fn mean_by_way(m: &FvMesh, v: &[f64]) -> Vec<f64> {
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
        let share = if f < ni { m.share_of_way(f) } else { return v[own[f]] };
        share * v[own[f]] + (1.0 - share) * v[nb[f]]
    })
}

/// The coefficient `r_at` of the cells on the faces of a fluid with these densities in the cells: [`mean_by_way`] of r_at ρ over that of ρ.
pub(super) fn mean_by_mass(m: &FvMesh, r_at: &[f64], density: &[f64]) -> Vec<f64> {
    let of_mass: Vec<f64> = r_at.iter().zip(density).map(|(r, d)| r * d).collect();
    mean_by_way(m, &of_mass).iter().zip(&mean_by_way(m, density)).map(|(r, d)| r / d).collect()
}

/// The part that the owner has in the coefficient `on_faces` ([`mean_by_way`] of `r_at`) of every inner face.
pub(super) fn owners_part(m: &FvMesh, r_at: &[f64], on_faces: &[f64]) -> Vec<f64> {
    let own = m.mesh.owner();
    crate::team::map(m.n_internal(), crate::par::MIN_LEN, |f| m.share_of_way(f) * r_at[own[f]] / on_faces[f])
}

/// What to add to the slopes of HbyA in the cells, one list for each component of the velocity, to have the push of the pressure in them with one coefficient on
/// both sides of every face (see above). `r_at` is the coefficient, `g` the slope of the pressure that pushes, and the velocity is empty on the patches `empty`.
///
/// From the cell c to its neighbour o the push rises by r_o g_o − r_c g_c, and with one r for both by r (g_o − g_c). The harmonic mean 2 r_c r_o/(r_c + r_o) makes
/// that (r_c − r_o)/(r_c + r_o) · (r_c g_c + r_o g_o) more. Between [`ALIKE`] and [`UNLIKE`] a part of it counts.
pub(super) fn without_the_change(m: &FvMesh, r_at: &[f64], g: &[V3], empty: Vec<bool>) -> [Vec<V3>; 3] {
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    grad::least_squares3_of_rises(m, empty, |c, f| {
        if f >= ni {
            return [0.0; 3];
        }
        let (there, o) = if own[f] == c { (m.from_neighbour(f, g[nb[f]]), nb[f]) } else { (m.from_owner(f, g[own[f]]), own[f]) };
        let (rc, ro) = (r_at[c], r_at[o]);
        let longer = m.weight[f].max(1.0 - m.weight[f]);
        let alike = ((UNLIKE - longer / (1.0 - longer)) / (UNLIKE - ALIKE)).clamp(0.0, 1.0);
        let change = alike * (rc - ro) / (rc + ro);
        [0, 1, 2].map(|i| change * (rc * g[c][i] + ro * there[i]))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Bc, ScalarField};
    use crate::ops;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::geom::dot;

    /// An even slope of the pressure pushes every cell by the cell's own coefficient. With one coefficient for both cells of every face that gives HbyA no slope,
    /// however much the coefficients differ, in a cell that is about as thick as those round it. Coefficients that are all the same change nothing.
    #[test]
    fn an_even_push_gives_hbya_no_slope() {
        for (shape, grows) in [(CellShape::Hex, 4.0), (CellShape::Tet, 4.0), (CellShape::Poly, 1.5)] {
            let mesh = BlockMesh::new([5, 4, 3], [0.0; 3], [1.0, 0.7, 0.2]).grading([grows, 0.5, 1.0]).shape(shape).distort(0.2).build().unwrap();
            let m = FvMesh::new(mesh);
            let (n, g) = (m.n_cells(), [3.0, -2.0, 0.5]);
            let r_at: Vec<f64> = (0..n).map(|c| 10f64.powf(((c * 7919) % 101) as f64 / 50.0 - 1.0)).collect();
            let change = without_the_change(&m, &r_at, &vec![g; n], vec![false; m.mesh.patches().len()]);
            let as_thick = |f: usize| f >= m.n_internal() || m.weight[f].max(1.0 - m.weight[f]) <= ALIKE / (ALIKE + 1.0);
            let like: Vec<bool> = (0..n).map(|c| m.mesh.cell_faces(c).iter().all(|f| as_thick(*f))).collect();
            assert!(3 * like.iter().filter(|x| **x).count() > n, "{shape:?}: few cells to look at");
            for (i, change) in change.iter().enumerate() {
                let mut push = ScalarField::uniform(&m, "push", 0.0, Bc::ZeroGradient);
                push.cells = r_at.iter().map(|r| r * g[i]).collect();
                push.update_boundary(&m, None);
                let slope = grad::least_squares(&m, &push);
                let most = slope.iter().map(|s| dot(*s, *s).sqrt()).fold(0.0, f64::max);
                let of = |c: usize| [0, 1, 2].map(|k| slope[c][k] + change[c][k]);
                let left = (0..n).filter(|c| like[*c]).map(|c| dot(of(c), of(c)).sqrt()).fold(0.0, f64::max);
                assert!(left < 1e-12 * most, "{shape:?}, component {i}: a slope of {left:e} is left of {most:e}");
            }
            let uneven: Vec<V3> = m.mesh.cell_centres().iter().map(|x| [x[1].sin(), x[0] * x[2], 1.0 + x[0]]).collect();
            let change = without_the_change(&m, &vec![0.3; n], &uneven, vec![false; m.mesh.patches().len()]);
            assert!(change.iter().flatten().all(|d| *d == [0.0; 3]), "{shape:?}: an even coefficient changes the slopes");
        }
    }

    /// Eight cells in a row, narrow and wide ones in turn, the wide ones nine times as wide.
    fn in_turn() -> FvMesh {
        let mut mesh = BlockMesh::new([8, 1, 1], [0.0; 3], [8.0, 1.0, 1.0]).build().unwrap();
        let at = |x: f64| (x / 2.0).floor() * 10.0 + x % 2.0;
        let points = mesh.points().iter().map(|p| [at(p[0].round()), p[1], p[2]]).collect();
        mesh.set_points(points);
        FvMesh::new(mesh)
    }

    /// Boxes of all sizes from one to nine, in a closed room.
    fn uneven() -> FvMesh {
        let mut mesh = BlockMesh::new([6, 5, 4], [0.0; 3], [6.0, 5.0, 4.0]).build().unwrap();
        let at = |x: f64| (0..x.round() as usize).map(|k| [1.0, 9.0, 2.0, 5.0, 1.5, 8.0][k]).sum::<f64>();
        let points = mesh.points().iter().map(|p| [at(p[0]), at(p[1]), at(p[2])]).collect();
        mesh.set_points(points);
        FvMesh::new(mesh)
    }

    /// Numbers between −1 and 1 without any order.
    fn noise(n: usize, seed: u64) -> Vec<f64> {
        let mut x = seed;
        let mut next = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) as f64 / (1u64 << 30) as f64 - 1.0
        };
        (0..n).map(|_| next()).collect()
    }

    #[test]
    fn a_wide_cell_counts_by_its_share_of_the_way() {
        // where friction rules, the coefficient goes with the square of the width: nine tenths of 81 and one of 1, not the other way round
        let m = in_turn();
        let r: Vec<f64> = m.mesh.cell_volumes().iter().map(|v| v * v).collect();
        let on_faces = mean_by_way(&m, &r);
        let part = owners_part(&m, &r, &on_faces);
        for f in 0..m.n_internal() {
            let wide = if m.mesh.cell_volumes()[m.mesh.owner()[f]] > 1.01 { part[f] } else { 1.0 - part[f] };
            assert!((on_faces[f] - 73.0).abs() < 1e-9 && (wide - 72.9 / 73.0).abs() < 1e-9, "face {f}: {}, {wide} of it from the wide cell", on_faces[f]);
        }
    }

    #[test]
    fn a_push_moves_light_and_heavy_fluid_through_a_face_by_the_mean_of_their_densities() {
        let m = uneven();
        let density: Vec<f64> = noise(m.n_cells(), 3).iter().map(|x| 10f64.powf(1.5 * x)).collect();
        let (dt, mean) = (0.3, mean_by_way(&m, &density));
        let r_at: Vec<f64> = density.iter().map(|d| dt / d).collect();
        let on_faces = mean_by_mass(&m, &r_at, &density);
        assert!(on_faces.iter().zip(&mean).all(|(r, d)| (r * d / dt - 1.0).abs() < 1e-12));
        // and in one fluid by the way
        let same = mean_by_mass(&m, &r_at, &vec![2.5; m.n_cells()]);
        assert!(same.iter().zip(&mean_by_way(&m, &r_at)).all(|(a, b)| (a / b - 1.0).abs() < 1e-12));
    }

    #[test]
    fn the_pressure_does_the_work_on_the_cells_that_it_takes_to_push_the_fluid_through_the_faces() {
        let m = uneven();
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let n = m.n_cells();
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        p.cells = noise(n, 1);
        // (nothing goes through the walls, and what the pressure is on them does no work)
        let u: Vec<V3> = (0..n).map(|c| std::array::from_fn(|i| noise(n, 2 + i as u64)[c])).collect();
        let on_faces: Vec<Vec<f64>> = (0..3).map(|i| mean_by_way(&m, &u.iter().map(|u| u[i]).collect::<Vec<f64>>())).collect();
        let sf = m.mesh.face_areas();
        let p_f = ops::interpolate(&m, &p.cells);
        let (mut on_cells, mut through) = (0.0, 0.0);
        for f in 0..m.mesh.n_faces() {
            if f < ni {
                on_cells += p_f[f] * (dot(u[own[f]], sf[f]) - dot(u[nb[f]], sf[f]));
                through += dot([on_faces[0][f], on_faces[1][f], on_faces[2][f]], sf[f]) * (p.cells[nb[f]] - p.cells[own[f]]);
            } else {
                on_cells += p.cells[own[f]] * dot(u[own[f]], sf[f]);
            }
        }
        assert!((on_cells - through).abs() < 1e-9 * through.abs(), "{on_cells} on the cells, {through} through the faces");
    }

    #[test]
    fn a_pressure_that_goes_up_and_down_moves_the_fluid_in_the_cells_no_more_than_through_the_faces() {
        let m = uneven();
        let (own, nb, sf, vol) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas(), m.mesh.cell_volumes());
        let r: Vec<f64> = noise(m.n_cells(), 9).iter().map(|x| 10f64.powf(2.0 * x)).collect();
        let r_f = mean_by_way(&m, &r);
        for seed in 0..20 {
            let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
            p.cells = noise(m.n_cells(), 100 + seed);
            p.update_boundary(&m, None);
            let g = grad::green_gauss(&m, &p);
            let in_cells: f64 = (0..m.n_cells()).map(|c| r[c] * vol[c] * dot(g[c], g[c])).sum();
            let on_faces: f64 = (0..m.n_internal()).map(|f| r_f[f] * dot(sf[f], sf[f]) / dot(sf[f], m.delta[f]) * (p.cells[nb[f]] - p.cells[own[f]]).powi(2)).sum();
            assert!(in_cells <= on_faces, "seed {seed}: {in_cells} in the cells, {on_faces} on the faces");
        }
    }
}
