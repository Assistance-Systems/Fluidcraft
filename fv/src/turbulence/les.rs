// SPDX-License-Identifier: AGPL-3.0-or-later
//! Large-eddy simulation (LES): subgrid-scale models. A transient run resolves the large eddies
//! on the mesh; the model gives the eddy viscosity ν_t of the eddies smaller than the mesh,
//! which drain the energy the resolved ones pass down the cascade. The models are algebraic:
//! no transport equations, ν_t comes from the resolved velocity gradient in every outer
//! iteration, and they plug into the momentum equation through [`RansModel`] like the RANS
//! models.
//!
//! The filter width is Δ = V^(1/3), V the cell volume ([`CellSizes`]; on a one-cell-thick 2D
//! mesh the cell area's square root, the thickness being no resolved length).
//!
//! * [`Subgrid::Wale`] (default), the wall-adapting local eddy viscosity of Nicoud & Ducros
//!   (1999): ν_t = (C_w Δ)² (S^d_ij S^d_ij)^{3/2} / ((S_ij S_ij)^{5/2} + (S^d_ij S^d_ij)^{5/4}),
//!   S^d_ij the traceless symmetric part of the square of the velocity gradient g_ij = ∂u_i/∂x_j,
//!   S^d_ij = ½ (g_ik g_kj + g_jk g_ki) − ⅓ δ_ij g_kl g_lk. It is zero in pure shear, so laminar
//!   flow and the viscous sublayer need no damping, and it grows like y³ from a wall, as the
//!   subgrid viscosity should. C_w = 0.325 by default: Nicoud & Ducros relate the constants by
//!   C_w² ≈ 10.6 C_s², and 0.325 matches C_s = 0.1, the Smagorinsky constant of wall-bounded
//!   shear flows (they quote C_w = 0.5–0.6 for C_s = 0.18 in isotropic turbulence).
//! * [`Subgrid::Smagorinsky`] (Smagorinsky 1963): ν_t = (C_s Δ D)² |S|, |S| = √(2 S_ij S_ij),
//!   with van Driest's (1956) damping D = 1 − exp(−y⁺/A⁺), A⁺ = 26, towards walls (y⁺ from the
//!   friction velocity of the nearest wall face). C_s = 0.1 by default, Deardorff's (1970) value
//!   for channel flow; Lilly (1967) derived C_s ≈ 0.17 for isotropic turbulence in the inertial
//!   range, the value for decaying isotropic turbulence.
//! * [`Subgrid::DynamicSmagorinsky`] (Germano, Piomelli, Moin & Cabot 1991, with Lilly's 1992
//!   least-squares form): C = C_s² is computed from the resolved flow. With the test filter ^
//!   (twice the grid filter, α = Δ̂/Δ = 2), L_ij = (u_i u_j)^ − û_i û_j and
//!   M_ij = 2 Δ² ((|S| S_ij)^ − α² |Ŝ| Ŝ_ij), C = ⟨L_ij M_ij⟩ / ⟨M_ij M_ij⟩. On an unstructured
//!   mesh the test filter is the volume-weighted mean over a cell and its face neighbours, the
//!   filtered strain rate is the filtered S_ij (filtering and differentiation commute for a
//!   uniform filter), and ⟨⟩ is the same filter applied to the numerator and the denominator
//!   (local averaging, as Zang, Street & Koseff 1993 did without homogeneous directions).
//!   C is clipped to 0 ≤ C ≤ 0.09 (no backscatter, C_s ≤ 0.3), which keeps ν + ν_t ≥ ν.
//!
//! References: J. Smagorinsky, "General circulation experiments with the primitive equations.
//! I. The basic experiment", Mon. Weather Rev. 91 (1963) 99–164; D. K. Lilly, "The
//! representation of small-scale turbulence in numerical simulation experiments", Proc. IBM
//! Scientific Computing Symposium on Environmental Sciences (1967) 195–210; J. W. Deardorff,
//! "A numerical study of three-dimensional turbulent channel flow at large Reynolds numbers",
//! J. Fluid Mech. 41 (1970) 453–480; E. R. van Driest, "On turbulent flow near a wall",
//! J. Aeronaut. Sci. 23 (1956) 1007–1011; F. Nicoud & F. Ducros, "Subgrid-scale stress
//! modelling based on the square of the velocity gradient tensor", Flow Turbul. Combust. 62
//! (1999) 183–200; M. Germano, U. Piomelli, P. Moin & W. H. Cabot, "A dynamic subgrid-scale
//! eddy viscosity model", Phys. Fluids A 3 (1991) 1760–1765; D. K. Lilly, "A proposed
//! modification of the Germano subgrid-scale closure method", Phys. Fluids A 4 (1992) 633–635;
//! Y. Zang, R. L. Street & J. R. Koseff, "A dynamic mixed subgrid-scale model and its
//! application to turbulent recirculating flows", Phys. Fluids A 5 (1993) 3186–3196.

use super::{FlowState, Model, RansModel, ScaleResolvingSettings, WallState};
use crate::field::ScalarField;
use crate::{FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::PolyMesh;
use rayon::prelude::*;
use std::borrow::Cow;

/// The subgrid-scale models.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Subgrid {
    /// Wall-adapting local eddy viscosity (Nicoud & Ducros 1999).
    #[default]
    Wale,
    /// Smagorinsky (1963) with van Driest (1956) damping near walls.
    Smagorinsky,
    /// Dynamic Smagorinsky (Germano et al. 1991; Lilly 1992).
    DynamicSmagorinsky,
}

impl Subgrid {
    /// The model constant used unless the case gives one: C_w for WALE, C_s for Smagorinsky
    /// (the dynamic model computes its own, this is only its starting value).
    pub fn default_constant(self) -> f64 {
        match self {
            Subgrid::Wale => C_W,
            Subgrid::Smagorinsky | Subgrid::DynamicSmagorinsky => C_S,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Subgrid::Wale => "WALE (Nicoud & Ducros 1999)",
            Subgrid::Smagorinsky => "Smagorinsky with van Driest damping",
            Subgrid::DynamicSmagorinsky => "dynamic Smagorinsky (Germano 1991, Lilly 1992)",
        }
    }
}

/// WALE constant (Nicoud & Ducros 1999; see the module notes).
pub const C_W: f64 = 0.325;
/// Smagorinsky constant for wall-bounded flows (Deardorff 1970).
pub const C_S: f64 = 0.1;
/// Van Driest's damping constant A⁺.
pub const A_PLUS: f64 = 26.0;
/// Test-to-grid filter width ratio of the dynamic model.
pub const TEST_FILTER_RATIO: f64 = 2.0;
/// Largest dynamic coefficient C = C_s² (C_s ≤ 0.3).
pub const C_DYNAMIC_MAX: f64 = 0.09;

/// Lengths of each cell for the filter widths of scale-resolving models.
#[derive(Clone, Debug)]
pub struct CellSizes {
    /// V^(1/3), the LES filter width (√(V / thickness) on a 2D mesh), m.
    pub cube_root: Vec<f64>,
    /// The longest edge of the cell, h_max of detached-eddy simulation (Spalart et al. 1997),
    /// m. Edges across the thickness of a 2D mesh do not count.
    pub h_max: Vec<f64>,
}

/// [`CellSizes`] of every cell of `m`.
pub fn cell_sizes(m: &FvMesh) -> CellSizes {
    cell_sizes_of(&m.mesh)
}

/// [`cell_sizes`] of a mesh that no solver has taken yet.
pub fn cell_sizes_of(mesh: &PolyMesh) -> CellSizes {
    let mut front = vec![false; mesh.n_faces()];
    for p in mesh.patches().iter().filter(|p| p.kind == PatchKind::Empty) {
        front[p.faces()].fill(true);
    }
    let (pts, fc, sf, cc, vol) = (
        mesh.points(),
        mesh.face_centres(),
        mesh.face_areas(),
        mesh.cell_centres(),
        mesh.cell_volumes(),
    );
    let empty = |f: usize| front[f];
    let (cube_root, h_max): (Vec<f64>, Vec<f64>) = (0..mesh.n_cells())
        .into_par_iter()
        .map(|c| {
            // the thickness and its direction, on a 2D mesh
            let mut thin: Option<(f64, V3)> = None;
            for &f in mesh.cell_faces(c) {
                if empty(f) {
                    let a = norm(sf[f]);
                    let n = [sf[f][0] / a, sf[f][1] / a, sf[f][2] / a];
                    let t = 2.0 * dot(sub(fc[f], cc[c]), n).abs();
                    thin = Some((thin.map_or(t, |(s, _)| s.max(t)), n));
                }
            }
            let mut h = 0.0f64;
            for &f in mesh.cell_faces(c) {
                if empty(f) {
                    continue;
                }
                let face = mesh.face(f);
                for k in 0..face.len() {
                    let e = sub(pts[face[(k + 1) % face.len()]], pts[face[k]]);
                    let l = norm(e);
                    if let Some((_, n)) = thin {
                        if dot(e, n).abs() > 0.9 * l {
                            continue;
                        }
                    }
                    h = h.max(l);
                }
            }
            let cube = match thin {
                Some((t, _)) if t > 0.0 => (vol[c] / t).sqrt(),
                _ => vol[c].cbrt(),
            };
            (cube, if h > 0.0 { h } else { cube })
        })
        .unzip();
    CellSizes { cube_root, h_max }
}

/// For every cell the wall face nearest to its centre (an index into `wall.faces`), or
/// `usize::MAX` without walls; see [`nearest_faces`].
pub fn nearest_wall_faces(m: &FvMesh, wall: &WallState) -> Vec<usize> {
    nearest_faces(&m.mesh, &wall.faces.iter().map(|w| w.face).collect::<Vec<_>>()).0
}

/// For every cell the one of the boundary faces `faces` nearest to its centre (its place in the
/// list) and how far off that face's centre is, or `usize::MAX` and infinity without faces. Grown
/// outward from the cells of the faces through the face neighbours (Dijkstra's order, by the
/// distance from each cell centre to the candidate face centre), so it is exact wherever the
/// nearest face of a cell is also the nearest of the neighbour it was reached from, which holds
/// away from concave corners.
pub fn nearest_faces(mesh: &PolyMesh, faces: &[usize]) -> (Vec<usize>, Vec<f64>) {
    use std::cmp::Ordering;
    use std::collections::BinaryHeap;
    #[derive(PartialEq)]
    struct Item(f64, usize, usize);
    impl Eq for Item {}
    impl PartialOrd for Item {
        fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
            Some(self.cmp(o))
        }
    }
    impl Ord for Item {
        // a min-heap on the distance
        fn cmp(&self, o: &Self) -> Ordering {
            o.0.total_cmp(&self.0)
        }
    }
    let n = mesh.n_cells();
    let mut best = vec![usize::MAX; n];
    let mut dist = vec![f64::INFINITY; n];
    let (cc, fc) = (mesh.cell_centres(), mesh.face_centres());
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let ni = mesh.n_internal_faces();
    let mut heap = BinaryHeap::new();
    for (i, &f) in faces.iter().enumerate() {
        let c = own[f];
        let d = norm(sub(cc[c], fc[f]));
        if d < dist[c] {
            dist[c] = d;
            best[c] = i;
            heap.push(Item(d, c, i));
        }
    }
    while let Some(Item(d, c, i)) = heap.pop() {
        if d > dist[c] || best[c] != i {
            continue;
        }
        let x = fc[faces[i]];
        for &f in mesh.cell_faces(c) {
            if f >= ni {
                continue;
            }
            let o = if own[f] == c { nb[f] } else { own[f] };
            let dn = norm(sub(cc[o], x));
            if dn < dist[o] {
                dist[o] = dn;
                best[o] = i;
                heap.push(Item(dn, o, i));
            }
        }
    }
    (best, dist)
}

/// The velocity gradient of one cell, g[i][j] = ∂u_i/∂x_j.
pub type Gradient = [[f64; 3]; 3];

/// The velocity gradient of cell `c` from the per-component gradients.
pub fn gradient_of(grad_u: &[Vec<V3>], c: usize) -> Gradient {
    [grad_u[0][c], grad_u[1][c], grad_u[2][c]]
}

/// S_ij S_ij of a velocity gradient (S the strain-rate tensor).
pub fn strain_squared(g: &Gradient) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let sij = 0.5 * (g[i][j] + g[j][i]);
            s += sij * sij;
        }
    }
    s
}

/// WALE's S^d_ij S^d_ij of a velocity gradient.
pub fn wale_sd_squared(g: &Gradient) -> f64 {
    let mut g2 = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            g2[i][j] = (0..3).map(|k| g[i][k] * g[k][j]).sum();
        }
    }
    let tr = (g2[0][0] + g2[1][1] + g2[2][2]) / 3.0;
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let sd = 0.5 * (g2[i][j] + g2[j][i]) - if i == j { tr } else { 0.0 };
            s += sd * sd;
        }
    }
    s
}

/// WALE eddy viscosity (m²/s) for constant `cw`, filter width `delta` and velocity gradient `g`.
pub fn wale_nut(cw: f64, delta: f64, g: &Gradient) -> f64 {
    let ss = strain_squared(g);
    let sd = wale_sd_squared(g);
    let den = ss.powf(2.5) + sd.powf(1.25);
    if den <= 0.0 || !den.is_finite() {
        return 0.0;
    }
    (cw * delta).powi(2) * sd.powf(1.5) / den
}

/// Smagorinsky eddy viscosity (C_s Δ D)² |S| (m²/s), with `damping` D (1 far from walls).
pub fn smagorinsky_nut(cs: f64, delta: f64, damping: f64, g: &Gradient) -> f64 {
    let s = (2.0 * strain_squared(g)).sqrt();
    (cs * delta * damping).powi(2) * s
}

/// Van Driest's damping 1 − exp(−y⁺/A⁺).
pub fn van_driest(y_plus: f64) -> f64 {
    1.0 - (-y_plus.max(0.0) / A_PLUS).exp()
}

/// The test filter of the dynamic model: the volume-weighted mean of a cell field over each
/// cell and its face neighbours.
pub fn test_filter(m: &FvMesh, v: &[f64]) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let vol = m.mesh.cell_volumes();
    let ni = m.n_internal();
    (0..m.n_cells())
        .into_par_iter()
        .map(|c| {
            let (mut s, mut w) = (vol[c] * v[c], vol[c]);
            for &f in m.mesh.cell_faces(c) {
                if f < ni {
                    let o = if own[f] == c { nb[f] } else { own[f] };
                    s += vol[o] * v[o];
                    w += vol[o];
                }
            }
            s / w
        })
        .collect()
}

/// [`test_filter`] of the `K` components of a vector or a tensor; `turned(f, o, v)` gives `v` of cell `o` as the cell on
/// the other side of face `f` sees it (`v` itself, but across a rotational period).
fn test_filter_turned<const K: usize>(m: &FvMesh, v: &[[f64; K]], turned: impl Fn(usize, usize, [f64; K]) -> [f64; K] + Sync) -> Vec<[f64; K]> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let vol = m.mesh.cell_volumes();
    let ni = m.n_internal();
    (0..m.n_cells())
        .into_par_iter()
        .map(|c| {
            let (mut s, mut w) = (v[c].map(|x| vol[c] * x), vol[c]);
            for &f in m.mesh.cell_faces(c) {
                if f < ni {
                    let o = if own[f] == c { nb[f] } else { own[f] };
                    for (s, x) in s.iter_mut().zip(turned(f, o, v[o])) {
                        *s += vol[o] * x;
                    }
                    w += vol[o];
                }
            }
            s.map(|s| s / w)
        })
        .collect()
}

/// The six components (xx, yy, zz, xy, xz, yz) `s` of a symmetric tensor in cell `o`, as the cell on the other side of face
/// `f` sees them.
fn turned6(m: &FvMesh, f: usize, o: usize, s: [f64; 6]) -> [f64; 6] {
    if m.rotation(f).is_none() {
        return s;
    }
    let full = [[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]];
    let t = if m.mesh.owner()[f] == o { m.tensor_from_owner(f, full) } else { m.tensor_from_neighbour(f, full) };
    [t[0][0], t[1][1], t[2][2], t[0][1], t[0][2], t[1][2]]
}

/// The traceless strain-rate tensor of a velocity gradient, as its six components
/// (xx, yy, zz, xy, xz, yz).
fn strain6(g: &Gradient) -> [f64; 6] {
    let tr = (g[0][0] + g[1][1] + g[2][2]) / 3.0;
    [
        g[0][0] - tr,
        g[1][1] - tr,
        g[2][2] - tr,
        0.5 * (g[0][1] + g[1][0]),
        0.5 * (g[0][2] + g[2][0]),
        0.5 * (g[1][2] + g[2][1]),
    ]
}

/// The contraction a_ij b_ij of two symmetric tensors given by their six components.
fn contract6(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + 2.0 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5])
}

/// The dynamic coefficient C = C_s² in every cell (Germano et al. 1991, Lilly 1992), clipped
/// to [0, [`C_DYNAMIC_MAX`]]. `u` are the cell velocities, `grad_u` their gradients, `delta`
/// the grid filter widths.
pub fn dynamic_coefficient(
    m: &FvMesh,
    u: &[ScalarField; 3],
    grad_u: &[Vec<V3>],
    delta: &[f64],
) -> Vec<f64> {
    let n = m.n_cells();
    let s: Vec<[f64; 6]> = (0..n).map(|c| strain6(&gradient_of(grad_u, c))).collect();
    let mag: Vec<f64> = s.iter().map(|t| (2.0 * contract6(t, t)).sqrt()).collect();
    let pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];
    let own = m.mesh.owner();
    let v: Vec<V3> = (0..n).map(|c| [u[0].cells[c], u[1].cells[c], u[2].cells[c]]).collect();
    let uh = test_filter_turned(m, &v, |f, o, v| if own[f] == o { m.from_owner(f, v) } else { m.from_neighbour(f, v) });
    let six = |t: &[[f64; 6]]| test_filter_turned(m, t, |f, o, t| turned6(m, f, o, t));
    let uuh = six(&v.iter().map(|v| pairs.map(|(i, j)| v[i] * v[j])).collect::<Vec<_>>());
    let sh = six(&s);
    let msh = six(&s.iter().zip(&mag).map(|(s, mag)| s.map(|s| mag * s)).collect::<Vec<_>>());
    let l: Vec<[f64; 6]> = uuh.iter().zip(&uh).map(|(uu, u)| std::array::from_fn(|k| uu[k] - u[pairs[k].0] * u[pairs[k].1])).collect();
    let a2 = TEST_FILTER_RATIO * TEST_FILTER_RATIO;
    let mut num = vec![0.0; n];
    let mut den = vec![0.0; n];
    for c in 0..n {
        // L is made traceless like M, so its isotropic part (a pressure) does not enter
        let tr = (l[c][0] + l[c][1] + l[c][2]) / 3.0;
        let mut lc = l[c];
        for t in lc.iter_mut().take(3) {
            *t -= tr;
        }
        let smag = (2.0 * contract6(&sh[c], &sh[c])).sqrt();
        let d2 = 2.0 * delta[c] * delta[c];
        let mm: [f64; 6] = std::array::from_fn(|k| d2 * (msh[c][k] - a2 * smag * sh[c][k]));
        num[c] = contract6(&lc, &mm);
        den[c] = contract6(&mm, &mm);
    }
    let num = test_filter(m, &num);
    let den = test_filter(m, &den);
    (0..n)
        .map(|c| {
            if den[c] > 1e-300 {
                (num[c] / den[c]).clamp(0.0, C_DYNAMIC_MAX)
            } else {
                0.0
            }
        })
        .collect()
}

/// An LES subgrid model behind the [`RansModel`] interface: no transported fields, ν_t from the
/// resolved velocity in every outer iteration.
pub struct Les {
    pub subgrid: Subgrid,
    /// C_w (WALE) or C_s (Smagorinsky).
    pub constant: f64,
    pub sizes: CellSizes,
    /// Eddy (subgrid) viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    /// The dynamic model's C_s = √C in every cell (empty for the others).
    pub dynamic_cs: Vec<f64>,
    /// The nearest wall face of each cell (van Driest damping), found on the first update.
    nearest: Option<Vec<usize>>,
}

impl Les {
    pub fn new(m: &FvMesh, subgrid: Subgrid) -> Les {
        Les {
            subgrid,
            constant: subgrid.default_constant(),
            sizes: cell_sizes(m),
            nut: vec![0.0; m.n_cells()],
            dynamic_cs: vec![],
            nearest: None,
        }
    }

    /// Van Driest's damping in every cell, from the friction velocity of its nearest wall face
    /// and its wall distance (1 everywhere without walls).
    fn damping(&mut self, flow: &FlowState) -> Vec<f64> {
        let n = flow.m.n_cells();
        if flow.wall.faces.is_empty() {
            return vec![1.0; n];
        }
        let near = self
            .nearest
            .get_or_insert_with(|| nearest_wall_faces(flow.m, flow.wall));
        (0..n)
            .map(|c| match near[c] {
                usize::MAX => 1.0,
                i => van_driest(flow.y[c] * flow.wall.u_tau[i] / flow.nu_wall(i)),
            })
            .collect()
    }
}

impl RansModel for Les {
    fn model(&self) -> Model {
        Model::Les(self.subgrid)
    }

    fn update(&mut self, flow: &FlowState) {
        let n = flow.m.n_cells();
        let g = flow.grad_u;
        let damping = (self.subgrid == Subgrid::Smagorinsky).then(|| self.damping(flow));
        let delta = &self.sizes.cube_root;
        let cs = self.constant;
        self.nut = match self.subgrid {
            Subgrid::Wale => (0..n)
                .into_par_iter()
                .map(|c| wale_nut(cs, delta[c], &gradient_of(g, c)))
                .collect(),
            Subgrid::Smagorinsky => {
                let d = damping.unwrap_or_default();
                (0..n)
                    .map(|c| {
                        smagorinsky_nut(
                            cs,
                            delta[c],
                            d.get(c).copied().unwrap_or(1.0),
                            &gradient_of(g, c),
                        )
                    })
                    .collect()
            }
            Subgrid::DynamicSmagorinsky => {
                let cc = dynamic_coefficient(flow.m, flow.u, g, delta);
                let nut = (0..n)
                    .map(|c| smagorinsky_nut(cc[c].sqrt(), delta[c], 1.0, &gradient_of(g, c)))
                    .collect();
                self.dynamic_cs = cc.iter().map(|v| v.sqrt()).collect();
                nut
            }
        };
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn residuals(&self) -> [f64; 2] {
        [0.0; 2]
    }

    fn fields(&self) -> Vec<&ScalarField> {
        vec![]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![]
    }

    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        let mut v = vec![(
            "Subgrid filter width",
            "m",
            Cow::Borrowed(&self.sizes.cube_root[..]),
        )];
        if !self.dynamic_cs.is_empty() {
            v.push((
                "Dynamic Smagorinsky coefficient",
                "",
                Cow::Borrowed(&self.dynamic_cs[..]),
            ));
        }
        v
    }

    fn configure(&mut self, s: &ScaleResolvingSettings) {
        if let Some(c) = s.constant.filter(|c| c.is_finite() && *c > 0.0) {
            self.constant = c;
        }
    }

    fn set_relaxation(&mut self, _alpha: f64) {}

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use fluidcraft_mesh::block::BlockMesh;

    fn cube(n: usize) -> FvMesh {
        FvMesh::new(
            BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3])
                .build()
                .unwrap(),
        )
    }

    #[test]
    fn smagorinsky_on_linear_shear() {
        // u = γ y: |S| = γ, so ν_t = (C_s Δ)² γ
        let gamma = 3.0;
        let g = [[0.0, gamma, 0.0], [0.0; 3], [0.0; 3]];
        let (cs, delta) = (0.17, 0.02);
        let nut = smagorinsky_nut(cs, delta, 1.0, &g);
        assert!(
            (nut / ((cs * delta).powi(2) * gamma) - 1.0).abs() < 1e-12,
            "{nut}"
        );
        // and through the model, on a mesh, from the cell gradients of the field
        let m = cube(4);
        let mut les = Les::new(&m, Subgrid::Smagorinsky);
        les.constant = cs;
        let n = m.n_cells();
        let grad_u = vec![
            vec![[0.0, gamma, 0.0]; n],
            vec![[0.0; 3]; n],
            vec![[0.0; 3]; n],
        ];
        let u = [0, 1, 2].map(|_| ScalarField::uniform(&m, "u", 0.0, Bc::ZeroGradient));
        let flux = vec![0.0; m.mesh.n_faces()];
        let y = vec![1.0; n];
        let wall = WallState::new(&m, vec![], super::super::WallTreatment::LowYPlus, 1e-5);
        let flow = FlowState {
            m: &m,
            flux: &flux,
            u: &u,
            grad_u: &grad_u,
            nu: 1e-5,
            nu_cells: None,
            time: None,
            old_volumes: (None, None),
            y: &y,
            wall: &wall,
            convection: crate::ops::Convection::LimitedLinear,
            curvature: None,
        };
        les.update(&flow);
        let d = 0.25; // V^(1/3) of the 4³ cells of a unit cube
        for c in 0..n {
            assert!(
                (les.nut[c] / ((cs * d).powi(2) * gamma) - 1.0).abs() < 1e-9,
                "cell {c}: {}",
                les.nut[c]
            );
        }
    }

    #[test]
    fn van_driest_damps_towards_the_wall() {
        assert_eq!(van_driest(0.0), 0.0);
        assert!((van_driest(26.0) - (1.0 - (-1.0f64).exp())).abs() < 1e-15);
        assert!(van_driest(500.0) > 0.999);
    }

    #[test]
    fn wale_vanishes_in_pure_shear_but_not_with_strain_and_rotation() {
        let shear = [[0.0, 5.0, 0.0], [0.0; 3], [0.0; 3]];
        assert_eq!(wale_sd_squared(&shear), 0.0);
        assert_eq!(wale_nut(C_W, 0.1, &shear), 0.0);
        // a plane strain with rotation: u = (a x + b y, c x − a y, 0), b ≠ c. In 2D the square
        // of a traceless gradient is −det(g) times the unit tensor, so WALE acts where
        // det(g) = −a² − b c ≠ 0, which pure shear (a = c = 0) is not.
        let g = [[1.0, 2.0, 0.0], [0.5, -1.0, 0.0], [0.0; 3]];
        let nut = wale_nut(C_W, 0.1, &g);
        assert!(nut > 0.0 && nut.is_finite(), "{nut}");
        // pure rotation is not shear: the model acts there too, with only S^d left
        let rot = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]];
        assert!(wale_nut(C_W, 0.1, &rot) > 0.0);
        // ν_t scales with Δ² and with the velocity gradient
        let g2 = g.map(|r| r.map(|v| 2.0 * v));
        assert!((wale_nut(C_W, 0.2, &g2) / nut - 8.0).abs() < 1e-9);
    }

    #[test]
    fn filter_widths_of_hexahedra_and_a_2d_mesh() {
        let m = FvMesh::new(
            BlockMesh::new([2, 4, 8], [0.0; 3], [1.0, 1.0, 1.0])
                .build()
                .unwrap(),
        );
        let s = cell_sizes(&m);
        let v: f64 = 0.5 * 0.25 * 0.125;
        assert!(s.cube_root.iter().all(|d| (d - v.cbrt()).abs() < 1e-12));
        assert!(
            s.h_max.iter().all(|h| (h - 0.5).abs() < 1e-12),
            "{:?}",
            &s.h_max[..2]
        );
        // a 2D mesh: the thickness is not a length of the flow
        let m = FvMesh::new(
            BlockMesh::new_2d(4, 2, [0.0, 0.0], [1.0, 1.0], 7.0)
                .build()
                .unwrap(),
        );
        let s = cell_sizes(&m);
        assert!(
            s.cube_root
                .iter()
                .all(|d| (d - (0.25f64 * 0.5).sqrt()).abs() < 1e-12),
            "{:?}",
            s.cube_root
        );
        assert!(
            s.h_max.iter().all(|h| (h - 0.5).abs() < 1e-12),
            "{:?}",
            s.h_max
        );
    }

    #[test]
    fn the_test_filter_keeps_linear_fields_inside_and_constants_everywhere() {
        let m = cube(5);
        let one = test_filter(&m, &vec![2.0; m.n_cells()]);
        assert!(one.iter().all(|v| (v - 2.0).abs() < 1e-12));
        let cc = m.mesh.cell_centres();
        let lin: Vec<f64> = cc.iter().map(|x| x[0] + 2.0 * x[1]).collect();
        let f = test_filter(&m, &lin);
        // a cell with all six neighbours: the mean of a linear field is its centre value
        let inner = (0..m.n_cells())
            .find(|&c| cc[c].iter().all(|x| (x - 0.5).abs() < 0.1))
            .unwrap();
        assert!((f[inner] - lin[inner]).abs() < 1e-12);
    }

    #[test]
    fn dynamic_coefficient_is_bounded_and_finite() {
        let m = cube(6);
        let cc = m.mesh.cell_centres();
        // a smooth flow with structure at the scale of the cells
        let k = 2.0 * std::f64::consts::PI;
        let mut u = [0, 1, 2].map(|_| ScalarField::uniform(&m, "u", 0.0, Bc::ZeroGradient));
        for (c, x) in cc.iter().enumerate() {
            u[0].cells[c] = (k * x[1]).sin() * (k * x[2]).cos();
            u[1].cells[c] = (k * x[2]).sin() * (k * x[0]).cos();
            u[2].cells[c] = (k * x[0]).sin() * (k * x[1]).cos();
        }
        let grad_u: Vec<Vec<V3>> = (0..3)
            .map(|i| crate::grad::least_squares(&m, &u[i]))
            .collect();
        let delta = cell_sizes(&m).cube_root;
        let c = dynamic_coefficient(&m, &u, &grad_u, &delta);
        assert!(c
            .iter()
            .all(|v| v.is_finite() && (0.0..=C_DYNAMIC_MAX).contains(v)));
        assert!(
            c.iter().any(|v| *v > 0.0),
            "the resolved stresses of this field drain energy"
        );
    }
}
