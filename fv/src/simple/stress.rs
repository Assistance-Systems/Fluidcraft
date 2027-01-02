// SPDX-License-Identifier: AGPL-3.0-or-later
//! The half of the turbulent stress that the Laplacian of the momentum equation leaves out.
//!
//! An eddy viscosity gives the stress ν_t (∇u + (∇u)ᵀ), and with a density that varies ⅔ ν_t (∇·u) less in every direction
//! (Boussinesq's hypothesis; Pope, *Turbulent Flows*, 2000, §4.4). ∇·(ν_t ∇u) is the first half of it. The second, ∇·(ν_t (∇u)ᵀ), is
//! zero where ν_t is the same everywhere and (∇u)ᵀ·∇ν_t where it is not. Without it the stress is not symmetric: a fluid that turns as a solid body has
//! no strain, but it had the stress ν_t times its rotation, and in a channel that turns about its span the friction on the two
//! walls came out 5 to 77 % apart, though such a model does not feel the frame turn (`fv/tests/rotating_channel.rs`).
//!
//! It goes through the faces, so that what it gives one cell it takes from the next: a face with the area vector S passes on
//! ν_t [(∇u)ᵀ·S − (∇·u) S]. The part taken off is zero in the flow. With it the bracket is (S × ∇) × u, in which only the slopes along
//! the face count, and over a closed surface it adds up to nothing whatever the flow does (Stokes' theorem).
//!
//! A molecular viscosity that varies has a term of its own ([`crate::viscosity`], [`crate::properties`],
//! [`Simple::dilatation_stress`]), and a Reynolds stress model gives the whole stress itself ([`crate::turbulence::rsm`]).

use super::Simple;
use crate::turbulence::TurbBc;
use crate::V3;
use fluidcraft_mesh::geom::{cross, dot};

/// How the second half of the stress goes through a boundary face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Through {
    /// Not at all, but for what a wall that turns has: a no-slip wall, and the sides of a 2D mesh.
    Nothing,
    /// As in the cell behind the face.
    All,
    /// Only along the normal: a plane of symmetry or a slip wall takes up no friction.
    Normal,
}

impl Simple {
    /// The eddy viscosity on every face (over the reference density), from the momentum equation's ν + ν_t there, `nu_f`; on no-slip walls what the law
    /// of the wall has over ν. None without a model whose stress is made with it.
    pub(super) fn eddy_viscosity_on_faces(&self, nu_f: &[f64]) -> Option<Vec<f64>> {
        self.turbulence.as_ref().filter(|t| !t.model.gives_the_whole_stress())?;
        let nut: Vec<f64> = nu_f.iter().map(|v| v - self.settings.nu).collect();
        Some(match &self.density {
            Some(d) => d.on_faces(&nut),
            None => nut,
        })
    }

    /// How the second half of the stress goes through every boundary face.
    pub(crate) fn stress_through_sides(&self) -> Vec<Through> {
        let of = |b: usize| match self.kinds[self.m.face_patch[b]] {
            TurbBc::Empty | TurbBc::Wall => Through::Nothing,
            _ if self.no_flux[b] => Through::Normal,
            _ => Through::All,
        };
        (0..self.m.face_patch.len()).map(of).collect()
    }

    /// What the second half of the turbulent stress gives every cell, times its volume, with the eddy viscosity `nut` on
    /// the faces and the gradients `g` of the velocity's components.
    pub(super) fn transposed_stress(&self, nut: &[f64], g: &[Vec<V3>; 3]) -> Vec<V3> {
        let m = &self.m;
        let (own, nb, sf, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas(), m.n_internal());
        // what the fluid grows by, from the fluxes: zero to the pressure equation's tolerance unless the density varies
        let growth = self.density.as_ref().map(|_| self.dilatation());
        let through = |g: [V3; 3], growth: f64, s: V3| -> V3 {
            let along = g[0][0] + g[1][1] + g[2][2] - growth / 3.0;
            [0, 1, 2].map(|i| g[0][i] * s[0] + g[1][i] * s[1] + g[2][i] * s[2] - along * s[i])
        };
        let of_cell = |c: usize| ([g[0][c], g[1][c], g[2][c]], growth.as_ref().map_or(0.0, |t| t[c]));
        let sides = self.stress_through_sides();
        let on_face: Vec<V3> = crate::team::map(m.mesh.n_faces(), 2048, |f| {
            let s = sf[f];
            let v = if f < ni {
                let (w, (gp, tp), (gn, tn)) = (m.weight[f], of_cell(own[f]), of_cell(nb[f]));
                let (a, b) = (through(gp, tp, s), through(m.tensor_from_neighbour(f, gn), tn, s));
                [0, 1, 2].map(|i| w * a[i] + (1.0 - w) * b[i])
            } else {
                let (gp, tp) = of_cell(own[f]);
                match sides[f - ni] {
                    // the velocity along a wall is the wall's own, which changes along it only where the wall turns
                    Through::Nothing => self.wall_spin.as_ref().map_or([0.0; 3], |spin| cross(s, spin[f - ni])),
                    Through::Normal => {
                        let v = through(gp, tp, s);
                        s.map(|x| x * dot(v, s) / dot(s, s))
                    }
                    Through::All => through(gp, tp, s),
                }
            };
            v.map(|x| x * nut[f])
        });
        crate::team::map(m.n_cells(), 2048, |c| {
            let mut sum = [0.0; 3];
            for &f in m.mesh.cell_faces(c) {
                let v = if own[f] == c { on_face[f] } else { m.from_owner(f, on_face[f]).map(|x| -x) };
                (0..3).for_each(|i| sum[i] += v[i]);
            }
            sum
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use crate::simple::{FlowBc, Settings};
    use crate::{ops, FvMesh};
    use fluidcraft_mesh::block::{BlockMesh, CellShape, SIDE_NAMES};

    /// A box of uneven cells of `shape` with the velocity `u` in it and on all its sides, and the gradients of that.
    fn boxed(shape: CellShape, u: fn(V3) -> V3) -> (Simple, [Vec<V3>; 3]) {
        let mesh = BlockMesh::new([5, 4, 6], [-0.4, 0.1, 0.2], [0.6, 0.8, 1.5]).grading([3.0, 1.0, 0.4]).distort(0.2).shape(shape).build().unwrap();
        let bcs = SIDE_NAMES.map(|side| (side, FlowBc::inlet(u)));
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
        s.set_velocity(u);
        for (i, c) in s.u.iter_mut().enumerate() {
            c.bcs.fill(Bc::Fixed);
            c.boundary = s.m.mesh.face_centres()[s.m.n_internal()..].iter().map(|x| u(*x)[i]).collect();
        }
        let g = crate::periodic::velocity_gradients(&s.m, &s.u);
        (s, g)
    }

    /// The most of the force `f`, over the volume of its cell.
    fn most(m: &FvMesh, f: &[V3]) -> f64 {
        f.iter().zip(m.mesh.cell_volumes()).fold(0.0, |most, (f, v)| f.iter().fold(most, |most, f| most.max(f.abs() / v)))
    }

    #[test]
    fn a_fluid_that_turns_as_a_solid_body_has_no_turbulent_friction() {
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
            let (s, g) = boxed(shape, |x| cross([0.3, -1.1, 0.7], x));
            // an eddy viscosity that changes by half from place to place
            let nut: Vec<f64> = s.m.mesh.face_centres().iter().map(|x| 1.0 + 0.5 * (3.0 * x[0] + 2.0 * x[1]).sin() * (4.0 * x[2]).cos()).collect();
            let second = s.transposed_stress(&nut, &g);
            let first: Vec<Vec<f64>> = (0..3)
                .map(|i| {
                    let a = ops::laplacian(&s.m, &nut, &s.u[i], Some(&g[i]));
                    let mut lost = vec![0.0; s.m.n_cells()];
                    a.mul(&s.m, &s.u[i].cells, &mut lost);
                    lost.iter().zip(&a.source).map(|(l, b)| b - l).collect()
                })
                .collect();
            let both: Vec<V3> = (0..s.m.n_cells()).map(|c| [0, 1, 2].map(|i| first[i][c] + second[c][i])).collect();
            let (half, left) = (most(&s.m, &second), most(&s.m, &both));
            assert!(half > 0.5 && left < 1e-10 * half, "{shape:?}: {left:e} left of {half} m/s²");
        }
    }

    #[test]
    fn an_even_eddy_viscosity_has_no_second_half() {
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
            // a velocity that rises evenly in every direction, and by which the fluid neither grows nor shrinks
            let (s, g) = boxed(shape, |x| [0.4 * x[0] + 2.0 * x[1] - x[2], x[0] - 1.3 * x[1] + 0.5 * x[2], 3.0 * x[0] + x[1] + 0.9 * x[2]]);
            let left = most(&s.m, &s.transposed_stress(&vec![1.0; s.m.mesh.n_faces()], &g));
            assert!(left < 1e-10, "{shape:?}: {left:e} m/s²");
        }
    }
}
