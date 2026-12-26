// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the Reynolds stress models share ([`super::earsm`], [`super::rsm`]): small tensor
//! algebra, the symmetry planes of a run, the velocity gradient of a wall cell, and the
//! divergence of a cell stress tensor as a force per unit mass on the momentum equation.
//!
//! # Symmetry planes
//!
//! A plane of symmetry normal to axis a mirrors the flow, so a stress there is its own mirror
//! image M T M (M = I − 2 e_a e_aᵀ): the components with exactly one index a (the shear
//! stresses across the plane) vanish, the others have zero normal gradient. A cell tensor's
//! value on such a plane is the mean ½ (T + M T M), and its traction on the plane is normal to
//! it. The pressure-based solver closes a symmetry plane normal to x, y or z; a patch of kind
//! symmetry gets zero-gradient velocity and no flux through its faces, any other patch with
//! the symmetry (or slip) condition a fixed normal velocity of zero and zero-gradient
//! tangential components. [`symmetry_axes`] finds the planes from the mesh and those
//! conditions.
//!
//! # The wall-normal normal stress goes into the pressure
//!
//! In incompressible flow an isotropic stress φ δ_ij only shifts the pressure (by −ρ φ): the
//! velocity field is the same with or without it, as the solver's pressure already holds the
//! ⅔ ρ k of the two-equation models. The models take the stress's normal component along the
//! wall normal, φ = n·T·n (n the direction of the wall-distance gradient), out of the
//! explicit stress before its divergence ([`without_wall_normal_stress`]). Kept in, the
//! wall-normal stress, which falls from its log-layer value to zero across the few cells of
//! the sublayer and buffer layer, is a cell-centred force that a collocated solver balances
//! with its pressure only on the wide stencil: it drives a wall-normal velocity that
//! alternates in sign from cell to cell (on the TMR flat plate with y+ ≈ 1, ten times the true
//! one, and its gradient a thousand times), as the quadratic constitutive relation's stress
//! does ([`super::qcr`]). Taken out, the solver's pressure is p + ρ (R_nn − ⅔ k) plus ⅔ ρ k,
//! p + ρ R_nn: the true pressure on walls and in the free stream, and the sum that stays
//! constant across a thin boundary layer inside it. Where the wall normal turns (the
//! bisector of a corner) φ is still continuous, and the secondary flow of the square duct is
//! the same with and without it to a few per cent (the test of the corner vortices). With a
//! variable density the shift enters the equation of state too, by a fraction of the order of
//! the turbulent Mach number squared.
//!
//! # The wall cell's velocity gradient
//!
//! Where a wall law carries the wall shear (y+ beyond the sublayer), the least-squares
//! gradient of a wall cell averages the steep slope between the wall and the cell centre into
//! its strain. The models take the wall law's own shear there instead, dU/dy = u_τ/(κ d) along
//! the wall-parallel direction of the flow, blended with the cell's gradient by the weight of
//! the wall law (0 in the sublayer, 1 in the log layer, [`super::sst::wall_law_weight`]), as
//! the all-y+ treatment of the eddy-viscosity models blends their production. A corner cell,
//! on two walls, takes both walls' shears.

use super::qcr::M3;
use super::{TurbBc, WallState, WallTreatment, KAPPA};
use crate::field::{Bc, ScalarField};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;
use std::borrow::Cow;

/// The identity.
pub const I3: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// The six independent components of a symmetric tensor, in field order: xx, yy, zz, xy, xz,
/// yz.
pub const COMPONENTS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The names of the six stress components in scenes, in [`COMPONENTS`] order: R_ij = ⟨u_i' u_j'⟩
/// (kinematic, m²/s²).
pub const STRESS_NAMES: [&str; 6] = [
    "Reynolds stress xx",
    "Reynolds stress yy",
    "Reynolds stress zz",
    "Reynolds stress xy",
    "Reynolds stress xz",
    "Reynolds stress yz",
];

/// The six stress fields for scenes from k and the anisotropy a of every cell:
/// R_ij = k (a_ij + ⅔ δ_ij).
pub fn stress_fields(
    k: &[f64],
    a: &[M3],
) -> Vec<(&'static str, &'static str, Cow<'static, [f64]>)> {
    COMPONENTS
        .iter()
        .zip(STRESS_NAMES)
        .map(|(&(i, j), name)| {
            let iso = if i == j { 2.0 / 3.0 } else { 0.0 };
            let v: Vec<f64> = k.iter().zip(a).map(|(k, a)| k * (a[i][j] + iso)).collect();
            (name, "m²/s²", Cow::Owned(v))
        })
        .collect()
}

/// a b.
pub fn mul(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

/// Σ wᵢ Aᵢ.
pub fn combine(terms: &[(f64, &M3)]) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for (w, a) in terms {
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] += w * a[i][j];
            }
        }
    }
    c
}

/// tr a.
pub fn trace(a: &M3) -> f64 {
    a[0][0] + a[1][1] + a[2][2]
}

/// a_ij b_ij.
pub fn ddot(a: &M3, b: &M3) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            s += a[i][j] * b[i][j];
        }
    }
    s
}

/// The strain rate S_ij = ½ (g_ij + g_ji) and the rotation rate W_ij = ½ (g_ij − g_ji) of a
/// velocity gradient g_ij = ∂u_i/∂x_j.
pub fn strain_rotation(g: &M3) -> (M3, M3) {
    let mut s = [[0.0; 3]; 3];
    let mut w = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            s[i][j] = 0.5 * (g[i][j] + g[j][i]);
            w[i][j] = 0.5 * (g[i][j] - g[j][i]);
        }
    }
    (s, w)
}

/// The trace-free part a − ⅓ tr(a) I.
pub fn deviator(a: &M3) -> M3 {
    let t = trace(a) / 3.0;
    let mut d = *a;
    for i in 0..3 {
        d[i][i] -= t;
    }
    d
}

/// The velocity gradient of every cell, g[c][i][j] = ∂u_i/∂x_j, from the per-component
/// gradients of a [`FlowState`].
pub fn cell_gradients(grad_u: &[Vec<V3>], n: usize) -> Vec<M3> {
    (0..n)
        .map(|c| [grad_u[0][c], grad_u[1][c], grad_u[2][c]])
        .collect()
}

/// The axis each patch is a plane of symmetry normal to (None: not a symmetry plane, or one
/// that is not normal to x, y or z), from the mesh, the turbulence kind of each patch and the
/// velocity's conditions (see the module notes).
pub fn symmetry_axes(m: &FvMesh, u: &[ScalarField; 3], kinds: &[TurbBc]) -> Vec<Option<usize>> {
    let sf = m.mesh.face_areas();
    m.mesh
        .patches()
        .iter()
        .enumerate()
        .map(|(p, patch)| {
            if !matches!(kinds.get(p), Some(TurbBc::ZeroGradient)) {
                return None;
            }
            let aligned = |a: usize| {
                patch
                    .faces()
                    .all(|f| (sf[f][a].abs() / norm(sf[f]).max(1e-300) - 1.0).abs() < 1e-6)
            };
            if patch.kind == PatchKind::Symmetry {
                return (0..3).find(|&a| aligned(a));
            }
            let fixed: Vec<usize> = (0..3)
                .filter(|&i| matches!(u[i].bcs.get(p), Some(Bc::Fixed)))
                .collect();
            match fixed[..] {
                [a] if aligned(a) => Some(a),
                _ => None,
            }
        })
        .collect()
}

/// ½ (T + M T M) with M the mirror in the plane normal to `axis`: the components with exactly
/// one index `axis` vanish, the others stay.
pub fn mirrored(t: &M3, axis: usize) -> M3 {
    let mut o = *t;
    for i in 0..3 {
        for j in 0..3 {
            if (i == axis) != (j == axis) {
                o[i][j] = 0.0;
            }
        }
    }
    o
}

/// Give the six stress fields their conditions on the symmetry planes `sym` ([`symmetry_axes`]):
/// the shear stresses across a plane are zero on it, the other components have zero normal
/// gradient.
pub fn set_symmetry_conditions(m: &FvMesh, fields: &mut [&mut ScalarField], sym: &[Option<usize>]) {
    let ni = m.n_internal();
    for (p, axis) in sym.iter().enumerate() {
        let Some(a) = *axis else { continue };
        for (field, (i, j)) in fields.iter_mut().zip(COMPONENTS) {
            if (i == a) != (j == a) {
                field.bcs[p] = Bc::Fixed;
                for f in m.mesh.patches()[p].faces() {
                    field.boundary[f - ni] = 0.0;
                }
            } else {
                field.bcs[p] = Bc::ZeroGradient;
            }
        }
    }
}

fn times(t: &M3, s: V3) -> V3 {
    [0, 1, 2].map(|i| t[i][0] * s[0] + t[i][1] * s[1] + t[i][2] * s[2])
}

/// The unit wall normal of every cell (pointing away from the nearest wall), the direction of
/// the gradient of the wall distance `y`; zero without walls, and where the gradient vanishes
/// (on a ridge of the wall distance, where both directions give the same normal stress).
pub fn wall_normals(m: &FvMesh, y: &[f64], kinds: &[TurbBc]) -> Vec<V3> {
    let n = m.n_cells();
    if !kinds.contains(&TurbBc::Wall) || y.len() != n {
        return vec![[0.0; 3]; n];
    }
    let ni = m.n_internal();
    let mut f = ScalarField::uniform(m, "wall distance", 0.0, Bc::ZeroGradient);
    f.cells.copy_from_slice(y);
    for (p, k) in kinds.iter().enumerate() {
        if *k == TurbBc::Wall {
            f.bcs[p] = Bc::Fixed;
            for face in m.mesh.patches()[p].faces() {
                f.boundary[face - ni] = 0.0;
            }
        }
    }
    let g0 = crate::grad::least_squares(m, &f);
    f.update_boundary(m, Some(&g0));
    crate::grad::least_squares(m, &f)
        .into_iter()
        .map(|g| {
            let l = norm(g);
            if l > 1e-6 {
                g.map(|v| v / l)
            } else {
                [0.0; 3]
            }
        })
        .collect()
}

/// Take the normal stress along each cell's wall normal `normals` out of the stress tensors
/// `t` as an isotropic part, T − (n·T·n) I, which the pressure takes over (see the module
/// notes).
pub fn without_wall_normal_stress(t: &mut [M3], normals: &[V3]) {
    for (x, n) in t.iter_mut().zip(normals) {
        let tn = times(x, *n);
        let phi = dot(tn, *n);
        for i in 0..3 {
            x[i][i] -= phi;
        }
    }
}

/// ∂T_ij/∂x_j per cell (Gauss) for the cell tensors `t`, as [`super::qcr::divergence`]: the
/// face traction is the weighted mean of the two cells' tensors times the face area vector,
/// zero on empty faces, the owner's tensor on open boundaries. On the symmetry planes `sym`
/// the tensor is mirrored, so only its normal traction acts there. On no-slip walls only the
/// normal traction of the wall cell's tensor acts, (n·T·n) n: the wall shear is the wall
/// treatment's, through the implicit viscous flux, and the normal stress goes over into the
/// pressure. Taking the normal stress to zero on the wall face instead would put its whole
/// drop between the wall cell's centre and the wall into one cell-centred force, which a
/// collocated solver does not balance with its pressure (with [`without_wall_normal_stress`]
/// the wall-normal stress is zero there anyway).
pub fn divergence(m: &FvMesh, t: &[M3], kinds: &[TurbBc], sym: &[Option<usize>]) -> Vec<V3> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let ni = m.n_internal();
    let mut out = vec![[0.0; 3]; m.n_cells()];
    for f in 0..ni {
        let (p, q, w) = (own[f], nb[f], m.weight[f]);
        let tp = times(&t[p], sf[f]);
        let tq = m.from_neighbour(f, times(&t[q], m.from_owner(f, sf[f])));
        let tf = [0, 1, 2].map(|i| w * tp[i] + (1.0 - w) * tq[i]);
        let back = m.from_owner(f, tf);
        for i in 0..3 {
            out[p][i] += tf[i];
            out[q][i] -= back[i];
        }
    }
    for (k, patch) in m.mesh.patches().iter().enumerate() {
        let wall = match kinds.get(k) {
            Some(TurbBc::Empty) => continue,
            Some(TurbBc::Wall) => true,
            _ => false,
        };
        let axis = sym.get(k).copied().flatten();
        for f in patch.faces() {
            let p = own[f];
            let tp = if wall {
                let a = norm(sf[f]).max(1e-300);
                let n = sf[f].map(|v| v / a);
                let tn = times(&t[p], n);
                let nn = dot(tn, n);
                n.map(|v| nn * v * a)
            } else {
                match axis {
                    Some(a) => times(&mirrored(&t[p], a), sf[f]),
                    None => times(&t[p], sf[f]),
                }
            };
            for i in 0..3 {
                out[p][i] += tp[i];
            }
        }
    }
    let vol = m.mesh.cell_volumes();
    for (c, v) in out.iter_mut().enumerate() {
        for x in v.iter_mut() {
            *x /= vol[c];
        }
    }
    out
}

/// The wall-law weight of every cell next to a wall (0 elsewhere and with a resolved sublayer)
/// and, in those cells, the velocity gradient blended towards the wall law's shear
/// u_τ/(κ d) t ⊗ n (t the direction of the flow along the wall, n the wall normal into the
/// fluid) by that weight. A cell on several wall faces (a corner) takes the largest weight w
/// and the sum of the faces' wall-law shears, each by its weight: (1 − w) g + Σ w_f g_f, the
/// shear across each of two perpendicular walls (and the same for either of a corner's mirror
/// images, which the first face alone would not give), but only of those that govern it
/// ([`super::wall::WallFace::governs`], `y` the wall distance). `g` holds the cells' gradients; `u`
/// is the velocity with its boundary values, `nu` the kinematic viscosity.
pub fn wall_gradients(
    m: &FvMesh,
    u: &[ScalarField; 3],
    wall: &WallState,
    y: &[f64],
    nu: f64,
    g: &mut [M3],
) -> Vec<f64> {
    let n = m.n_cells();
    let ni = m.n_internal();
    let mut weight = vec![0.0; n];
    // the sum of the faces' wall-law shears by their weights
    let mut law: Vec<Option<M3>> = vec![None; n];
    for (i, w) in wall.faces.iter().enumerate() {
        let (d, y_plus) = wall.effective(i, nu);
        let wt = match wall.treatment_at(i) {
            WallTreatment::LowYPlus => 0.0,
            WallTreatment::AllYPlus => super::sst::wall_law_weight(y_plus),
            WallTreatment::WallFunctions if y_plus >= 11.06 => 1.0,
            WallTreatment::WallFunctions => 0.0,
        };
        if wt <= 0.0 || !w.governs(y) {
            continue;
        }
        let c = w.cell;
        let du: V3 = [0, 1, 2].map(|k| u[k].cells[c] - u[k].boundary[w.face - ni]);
        let dn = dot(du, w.n);
        let tang = [0, 1, 2].map(|k| du[k] - dn * w.n[k]);
        let ut = norm(tang);
        if ut.is_nan() || ut <= 1e-300 {
            continue;
        }
        let shear = wall.u_tau[i] / (KAPPA * d);
        let mut gl = [[0.0; 3]; 3];
        for a in 0..3 {
            for b in 0..3 {
                // n points out of the fluid; the wall normal into the fluid is −n
                gl[a][b] = shear * (tang[a] / ut) * (-w.n[b]);
            }
        }
        let sum = law[c].get_or_insert([[0.0; 3]; 3]);
        for a in 0..3 {
            for b in 0..3 {
                sum[a][b] += wt * gl[a][b];
            }
        }
        weight[c] = f64::max(weight[c], wt);
    }
    for c in 0..n {
        if let Some(gl) = law[c] {
            let wt = weight[c];
            for a in 0..3 {
                for b in 0..3 {
                    g[c][a][b] = (1.0 - wt) * g[c][a][b] + gl[a][b];
                }
            }
        }
    }
    weight
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    #[test]
    fn mirror_removes_the_shear_across_the_plane() {
        let t = [[1.0, 2.0, 3.0], [2.0, 4.0, 5.0], [3.0, 5.0, 6.0]];
        let m = mirrored(&t, 1);
        assert_eq!(m, [[1.0, 0.0, 3.0], [0.0, 4.0, 0.0], [3.0, 0.0, 6.0]]);
        // the mean of T and its mirror image M T M
        let mut s = [[0.0; 3]; 3];
        let sign = [1.0, -1.0, 1.0];
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] = 0.5 * (t[i][j] + sign[i] * sign[j] * t[i][j]);
            }
        }
        assert_eq!(s, m);
    }

    /// A uniform tensor has no divergence, closed by walls, symmetry planes or open
    /// boundaries alike as long as its traction on the walls and planes is what they carry;
    /// a tensor that grows along x has the divergence of its first column.
    #[test]
    fn divergence_of_simple_fields() {
        let mesh = BlockMesh::new([6, 4, 3], [0.0; 3], [3.0, 1.0, 1.0])
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Patch)
            .side(3, "top", PatchKind::Patch)
            .side(4, "front", PatchKind::Patch)
            .side(5, "back", PatchKind::Patch)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let n = m.n_cells();
        let kinds = vec![TurbBc::ZeroGradient; 6];
        let sym = vec![None; 6];
        let t = vec![[[1.0, 0.5, 0.2], [0.5, 2.0, 0.1], [0.2, 0.1, 3.0]]; n];
        for d in divergence(&m, &t, &kinds, &sym) {
            assert!(d.iter().all(|v| v.abs() < 1e-12), "{d:?}");
        }
        let cc = m.mesh.cell_centres();
        let t: Vec<M3> = (0..n)
            .map(|c| {
                [
                    [2.0 * cc[c][0], 0.0, 0.0],
                    [3.0 * cc[c][0], 0.0, 0.0],
                    [0.0; 3],
                ]
            })
            .collect();
        let div = divergence(&m, &t, &kinds, &sym);
        // (the boundary faces take the cell's tensor: exact in the cells off the ends)
        for (c, d) in div
            .iter()
            .enumerate()
            .filter(|(c, _)| cc[*c][0] > 0.5 && cc[*c][0] < 2.5)
        {
            assert!(
                (d[0] - 2.0).abs() < 1e-9 && (d[1] - 3.0).abs() < 1e-9 && d[2].abs() < 1e-12,
                "{c}: {d:?}"
            );
        }
        // on a symmetry plane normal to y the shear traction T_xy vanishes: a uniform T_xy then
        // pushes the cells next to the plane (by T_xy/Δy along x), and only them
        let sym: Vec<Option<usize>> = (0..6).map(|p| (p == 2).then_some(1)).collect();
        let t = vec![[[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]]; n];
        let div = divergence(&m, &t, &kinds, &sym);
        let next_to_plane = |c: usize| cc[c][1] < 0.25;
        for c in 0..n {
            if next_to_plane(c) {
                assert!((div[c][0] - 4.0).abs() < 1e-9, "{c}: {:?}", div[c]);
            } else {
                assert!(div[c][0].abs() < 1e-12, "{c}: {:?}", div[c]);
            }
        }
    }
}
