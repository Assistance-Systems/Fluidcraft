// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where a fluid is so thick that the pressure correctors of a time step leave out some of its friction.
//!
//! A corrector finds the velocity of a cell from the ones its neighbours had before (u = (H − V ∇p)/A), so friction
//! comes one cell further with every corrector. After n of them the share θⁿ of it is left out, θ = λ/(1 + λ), where
//! λ = ν Δt Σ |S|²/(d·S)/V says how far friction reaches in the step (4 ν Δt/h² on square cells of size h). At the
//! steps water and air take that is next to nothing. A thick fluid flows slowly, so its steps are long, and there
//! friction comes many steps late: the flow is slow to start and slow to stop.
//!
//! The solver of a free surface (`vof::inter::friction`) and the one of two fluids (`eulerian::friction`) finish the
//! friction at the end of such a step.

use crate::{ops, par, FvMesh};
use fluidcraft_mesh::geom::dot;
use rayon::prelude::*;

/// The share of the friction inside a fluid that the correctors may leave out of a step, on average over the mesh.
pub(crate) const FRICTION_LEFT_OUT: f64 = 0.01;

/// The kinematic viscosity times the time step, m², from which `passes` correctors leave out more than
/// [`FRICTION_LEFT_OUT`] of the friction on mesh `m`, on average over its volume. Friction comes late through the faces
/// between cells, and through those on the boundary that `late` names. Infinite with no passes, where it is not theirs to
/// bring.
pub(crate) fn thick_from(m: &FvMesh, passes: usize, late: &(dyn Fn(usize) -> bool + Sync)) -> f64 {
    if passes == 0 {
        return f64::INFINITY;
    }
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    let vol = m.mesh.cell_volumes();
    // λ/(ν Δt) of every cell
    let reach: Vec<f64> = par::map(m.n_cells(), |c| {
        let faces = m.mesh.cell_faces(c).iter().filter(|f| **f < ni || late(**f));
        faces.map(|&f| dot(sf[f], sf[f]) / ops::diffusion_ds(m.delta[f], sf[f])).sum::<f64>() / vol[c]
    });
    let (low, high) = reach.iter().filter(|g| **g > 0.0).fold((f64::INFINITY, 0.0f64), |(lo, hi), g| (lo.min(*g), hi.max(*g)));
    if high == 0.0 {
        return f64::INFINITY;
    }
    // where each cell would leave out just that much
    let theta = FRICTION_LEFT_OUT.powf(1.0 / passes as f64);
    let lambda = theta / (1.0 - theta);
    let total: f64 = vol.iter().sum();
    let left_out = |x: f64| -> f64 {
        let shares: Vec<f64> = reach
            .par_chunks(par::MIN_LEN)
            .zip(vol.par_chunks(par::MIN_LEN))
            .map(|(g, v)| g.iter().zip(v).map(|(g, v)| v * (x * g / (1.0 + x * g)).powi(passes as i32)).sum::<f64>())
            .collect();
        shares.iter().sum::<f64>() / total
    };
    // it grows with x, so halve the range (in the logarithm) until the ends are 0.1 % apart
    let (mut lo, mut hi) = (lambda / high, lambda / low);
    while hi > 1.001 * lo {
        let mid = (lo * hi).sqrt();
        if left_out(mid) > FRICTION_LEFT_OUT {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PatchKind;
    use fluidcraft_mesh::block::BlockMesh;

    /// A closed square of 1 m in `n` × `n` cells.
    fn square(n: usize) -> FvMesh {
        let mut mesh = BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 0.1);
        for side in 0..4 {
            mesh = mesh.side(side, "walls", PatchKind::Wall);
        }
        FvMesh::new(mesh.build().unwrap())
    }

    #[test]
    fn the_friction_left_out_sets_where_a_fluid_is_thick() {
        let inside = |m: &FvMesh, passes: usize| thick_from(m, passes, &|_| false);
        // on even cells θ³ = 0.01 means θ = 0.215 and λ = 4 ν Δt/h² = 0.2746; the cells at the walls have one neighbour less
        for n in [20, 80] {
            let from = 4.0 * inside(&square(n), 3) * (n * n) as f64;
            assert!(from > 0.2746 && from < 0.2746 * (1.0 + 2.0 / n as f64), "{n} cells: {from}");
        }
        // more correctors reach further
        let m = square(20);
        assert!(inside(&m, 2) < inside(&m, 3) && inside(&m, 3) < inside(&m, 6));
        assert_eq!(inside(&m, 0), f64::INFINITY);
        // friction that comes late at the walls too makes it thick sooner
        let ni = m.n_internal();
        assert!(thick_from(&m, 3, &|f| f >= ni && m.face_patch[f - ni] == 0) < inside(&m, 3));
        // a mesh of one cell has no friction between cells
        assert_eq!(inside(&square(1), 3), f64::INFINITY);
    }
}
