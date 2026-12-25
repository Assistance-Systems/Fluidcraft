// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface tension at the free surface and the contact angle at walls, for the volume-of-fluid
//! solver ([`super::inter::TwoPhase`]).
//!
//! # The force
//!
//! The continuum surface force (CSF) of Brackbill, Kothe & Zemach (1992) turns the pressure
//! jump σκ across the interface into a force per unit volume where the volume fraction changes,
//!
//! ```text
//! F = σ κ ∇α,   κ = −∇·n̂,   n̂ = ∇α̃ / |∇α̃|
//! ```
//!
//! with σ the surface tension (N/m) and κ the curvature (1/m; a sphere of radius R has κ = 2/R,
//! a cylinder, as a drop on a 2D mesh, 1/R); n̂ points into the liquid. The normal and the
//! curvature come from a smoothed volume fraction α̃, without which the curvature of a sharp
//! volume fraction is noise: [`SMOOTHING_PASSES`] passes in which every mesh point takes the
//! mean of the cells around it and every cell the mean of its points. On a uniform Cartesian
//! mesh one pass is the binomial filter ¼(1, 2, 1) in each direction, so four passes are a
//! nearly isotropic kernel of standard deviation √2 cells reaching four cells out: a discrete
//! form of the kernel smoothing of Lafaurie et al. (1994) and Williams, Kothe & Puckett (1998).
//! The cell gradient is Gauss's (the face values of α̃), the face normal the interpolated
//! gradient normalised there, and κ_P = −(1/V_P) Σ_f n̂_f·S_f. [`CURVATURE_PASSES`] passes of
//! averaging over each cell and its face neighbours, weighted by |∇α̃|, then give the cells at
//! the interface the curvature of the band around it rather than the noise of its edges.
//!
//! The force is put in the momentum equation the way the pressure gradient is ("balanced
//! force", Francois et al. 2006): on every face as σ κ_f (α_N − α_P) |S_f|²/(d·S_f), with the
//! same face difference as the implicit part of the pressure Laplacian, so it reaches the face
//! fluxes and, through the same reconstruction from face forces, the cell velocities exactly as
//! the pressure does. A drop at rest then holds the Laplace jump Δp = σκ in pressure and the
//! remaining "spurious currents" come only from the error of κ, not from a mismatch between the
//! discrete force and the discrete pressure gradient. κ_f is the linear interpolate of the cell
//! curvatures. The force is zero on boundary faces.
//!
//! # The contact angle
//!
//! At a wall the interface meets the solid at the static contact angle θ, measured through the
//! liquid (the wall adhesion of Brackbill et al. 1992): the normal at the wall is
//!
//! ```text
//! n̂_wall = n_w cos θ + t_w sin θ
//! ```
//!
//! with n_w the unit wall normal pointing into the wall and t_w the unit vector along the wall,
//! normal to the contact line, pointing into the liquid. As t_w lies in the wall, n̂_wall
//! crosses a wall face as cos θ |S_f|, and that is all the curvature takes from it. θ < 90°
//! wets the wall (water on clean glass), θ > 90° does not (water on a waxed surface). The
//! default, 90°, has no wetting effect: the surface meets the wall square, as at a symmetry
//! plane, which always takes 90°. At open boundaries the normal is the cell's (zero gradient).
//!
//! The angle acts only where the fluid that wets the wall (the liquid below 90°, the gas above)
//! fills more than half of the wall cells, by the smoothed volume fraction, and on the few wall
//! cells beyond, over which the curvature at the contact line is averaged
//! ([`SurfaceTension::wetted`]); the other wall cells take 90°. Acting all along the wall, its
//! pull drew a film of the wetting fluid along the wall ahead of the contact line, out of the
//! little of it that the advection smears into the wall cells: in a slot 2 mm wide with walls
//! at 30°, a film of water crept 2 mm up the walls, to the top of the slot, in 4 ms. Kept to
//! the wetted part, the meniscus rings about its static depth, alike on 10 and 20 cells across
//! the half slot, with no film. On a no-slip wall the contact line moves at all only through
//! the slip of about one cell that the discretisation gives it (Renardy, Renardy & Li 2001), so
//! how fast it moves depends on the mesh.
//!
//! # The time step
//!
//! An explicit surface tension force must resolve the fastest capillary waves the mesh holds:
//! Δt < √(ρ_avg Δx³ / (2π σ)), ρ_avg the mean of the two densities and Δx the cell size
//! (Brackbill et al. 1992; Denner & van Wachem 2015 derive it from the dispersion of capillary
//! waves). [`SurfaceTension::capillary_time_step`] gives it from the smallest cells the
//! interface crosses; the automatic time step of [`super::run`] keeps below it.
//!
//! # Sources
//!
//! * J. U. Brackbill, D. B. Kothe, C. Zemach, *A continuum method for modeling surface
//!   tension*, J. Comput. Phys. 100 (1992) 335–354.
//! * B. Lafaurie, C. Nardone, R. Scardovelli, S. Zaleski, G. Zanetti, *Modelling merging and
//!   fragmentation in multiphase flows with SURFER*, J. Comput. Phys. 113 (1994) 134–147.
//! * M. W. Williams, D. B. Kothe, E. G. Puckett, *Accuracy and convergence of continuum surface
//!   tension models*, in W. Shyy, R. Narayanan (eds.), Fluid Dynamics at Interfaces, Cambridge
//!   University Press (1998) 294–305.
//! * M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian, M. W. Williams,
//!   *A balanced-force algorithm for continuous and sharp interfacial surface tension models
//!   within a volume tracking framework*, J. Comput. Phys. 213 (2006) 141–173.
//! * M. Renardy, Y. Renardy, J. Li, *Numerical simulation of moving contact line problems using
//!   a volume-of-fluid method*, J. Comput. Phys. 171 (2001) 243–263.
//! * F. Denner, B. G. M. van Wachem, *Numerical time-step restrictions as a result of capillary
//!   waves*, J. Comput. Phys. 285 (2015) 24–40.

use super::inter::TwoPhase;
use crate::{FvMesh, PatchKind, V3};
use fluidcraft_case::{Issue, NodePath};
use fluidcraft_mesh::geom::dot;
use serde_json::json;

/// Smoothing passes of the volume fraction (through the mesh points) before the curvature.
/// Measured on a 2D drop at rest of 5, 10 and 20 cells across the radius: with four passes (and
/// [`CURVATURE_PASSES`]) the Laplace pressure jump is within 2.5 % of σ/R on all three, with two
/// passes 4 % low.
pub const SMOOTHING_PASSES: usize = 4;

/// Passes of |∇α̃|-weighted averaging of the curvature over the interface band.
pub const CURVATURE_PASSES: usize = 2;

/// A compressed list of lists (the points of each cell, the cells around each point).
#[derive(Clone, Debug, Default)]
struct Lists {
    start: Vec<usize>,
    items: Vec<usize>,
}

impl Lists {
    fn from(lists: impl Iterator<Item = Vec<usize>>) -> Lists {
        let mut l = Lists { start: vec![0], items: vec![] };
        for x in lists {
            l.items.extend(x);
            l.start.push(l.items.len());
        }
        l
    }

    fn get(&self, i: usize) -> &[usize] {
        &self.items[self.start[i]..self.start[i + 1]]
    }

    fn len(&self) -> usize {
        self.start.len() - 1
    }
}

/// Surface tension of a free-surface run, with the contact angle of each boundary patch.
#[derive(Clone, Debug)]
pub struct SurfaceTension {
    /// Surface tension coefficient σ, N/m.
    pub sigma: f64,
    /// Passes of smoothing of α before the normal and the curvature.
    pub smoothing: usize,
    /// Passes of |∇α̃|-weighted averaging of the curvature over neighbouring cells.
    pub curvature_passes: usize,
    /// The points of each cell and the cells around each point.
    cell_points: Lists,
    point_cells: Lists,
    /// For each patch of the mesh: the contact angle (radians) on walls and symmetry planes
    /// (90°, π/2, where none is set), None on open boundaries, where the interface keeps its own
    /// normal.
    pub angles: Vec<Option<f64>>,
}

impl SurfaceTension {
    /// σ (N/m) on mesh `m`, with every wall and symmetry patch at 90° and the others open; set
    /// angles with [`SurfaceTension::set_angle`].
    pub fn new(sigma: f64, m: &FvMesh) -> SurfaceTension {
        let angles = m.mesh.patches().iter().map(|p| matches!(p.kind, PatchKind::Wall | PatchKind::Symmetry).then_some(0.5 * std::f64::consts::PI)).collect();
        let cell_points = Lists::from((0..m.n_cells()).map(|c| m.mesh.cell_points(c)));
        let mut around = vec![vec![]; m.mesh.n_points()];
        for c in 0..cell_points.len() {
            for &p in cell_points.get(c) {
                around[p].push(c);
            }
        }
        SurfaceTension { sigma, smoothing: SMOOTHING_PASSES, curvature_passes: CURVATURE_PASSES, cell_points, point_cells: Lists::from(around.into_iter()), angles }
    }

    /// The patch `k` is a wall (or symmetry plane) with contact angle `theta` (radians), or open
    /// (None).
    pub fn set_angle(&mut self, k: usize, theta: Option<f64>) {
        if let Some(a) = self.angles.get_mut(k) {
            *a = theta;
        }
    }

    /// The patch of boundary face `f`, and whether it is empty (the front and back of a 2D mesh).
    fn patch_of(m: &FvMesh, f: usize) -> (usize, bool) {
        let k = m.face_patch[f - m.n_internal()];
        (k, m.mesh.patches()[k].kind == PatchKind::Empty)
    }

    /// α smoothed by [`SurfaceTension::smoothing`] passes of cell–point–cell averaging (each
    /// point the mean of the cells around it, each cell the mean of its points; on a 2D mesh
    /// the points of the front and back carry the same values).
    pub fn smoothed(&self, alpha: &[f64]) -> Vec<f64> {
        let mut a: Vec<f64> = alpha.iter().map(|x| x.clamp(0.0, 1.0)).collect();
        let mean = |l: &[usize], v: &[f64]| {
            if l.is_empty() {
                0.0
            } else {
                l.iter().map(|&i| v[i]).sum::<f64>() / l.len() as f64
            }
        };
        for _ in 0..self.smoothing {
            let at: Vec<f64> = (0..self.point_cells.len()).map(|p| mean(self.point_cells.get(p), &a)).collect();
            a = (0..self.cell_points.len()).map(|c| mean(self.cell_points.get(c), &at)).collect();
        }
        a
    }

    /// The interface normal's gradient: the Gauss gradient of the smoothed α at every cell.
    fn gradient(m: &FvMesh, a: &[f64]) -> Vec<V3> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let ni = m.n_internal();
        let mut g = vec![[0.0; 3]; m.n_cells()];
        for f in 0..m.mesh.n_faces() {
            let s = sf[f];
            if f < ni {
                let w = m.weight[f];
                let af = w * a[own[f]] + (1.0 - w) * a[nb[f]];
                for i in 0..3 {
                    g[own[f]][i] += af * s[i];
                    g[nb[f]][i] -= af * s[i];
                }
            } else {
                for i in 0..3 {
                    g[own[f]][i] += a[own[f]] * s[i];
                }
            }
        }
        for (c, gc) in g.iter_mut().enumerate() {
            for x in gc.iter_mut() {
                *x /= vol[c];
            }
        }
        g
    }

    /// The cells on a wall where its contact angle acts: those that the fluid wetting it (the
    /// liquid below 90°, the gas above) fills more than half of, by the smoothed volume fraction
    /// `smoothed`, and the [`SurfaceTension::curvature_passes`] + 1 wall cells beyond them along
    /// the wall, over which the curvature of the contact line is averaged. Not further: on the
    /// wall cells of the other fluid the wall's pull would draw a film of the wetting fluid
    /// along the wall, ahead of the contact line, out of the little of it that the advection
    /// smears there.
    pub fn wetted(&self, m: &FvMesh, smoothed: &[f64]) -> Vec<bool> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        let n = m.n_cells();
        let (mut wall, mut on) = (vec![false; n], vec![false; n]);
        for f in ni..m.mesh.n_faces() {
            let (k, empty) = Self::patch_of(m, f);
            let Some(theta) = self.angles.get(k).copied().flatten() else {
                continue;
            };
            if empty {
                continue;
            }
            let c = own[f];
            wall[c] = true;
            let liquid = smoothed[c] >= 0.5;
            on[c] |= if theta < 0.5 * std::f64::consts::PI { liquid } else { !liquid };
        }
        for _ in 0..=self.curvature_passes {
            let mut next = on.clone();
            for f in 0..ni {
                let (o, b) = (own[f], nb[f]);
                if wall[o] && wall[b] && (on[o] || on[b]) {
                    next[o] = true;
                    next[b] = true;
                }
            }
            on = next;
        }
        on
    }

    /// The curvature κ = −∇·n̂ of the interface at every cell, 1/m (meaningful where the
    /// interface is; noise far from it, where ∇α is zero and the force with it).
    pub fn curvature(&self, m: &FvMesh, alpha: &[f64]) -> Vec<f64> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let ni = m.n_internal();
        let n = m.n_cells();
        let a = self.smoothed(alpha);
        let g = Self::gradient(m, &a);
        let wetted = self.wetted(m, &a);
        // a small length scale that keeps n̂ finite where α̃ is flat
        let h = (vol.iter().sum::<f64>() / n.max(1) as f64).cbrt();
        let delta = 1e-8 / h.max(1e-300);
        let unit = |v: V3| {
            let l = dot(v, v).sqrt() + delta;
            v.map(|x| x / l)
        };
        let mut div = vec![0.0; n];
        for f in 0..m.mesh.n_faces() {
            let s = sf[f];
            if f < ni {
                let w = m.weight[f];
                let gf = [0, 1, 2].map(|i| w * g[own[f]][i] + (1.0 - w) * g[nb[f]][i]);
                let flux = dot(unit(gf), s);
                div[own[f]] += flux;
                div[nb[f]] -= flux;
                continue;
            }
            let c = own[f];
            let (k, empty) = Self::patch_of(m, f);
            div[c] += match self.angles.get(k).copied().flatten() {
                // a wall: n̂ = n_w cos θ + t_w sin θ crosses the face as cos θ |S| (t_w lies in
                // it); 90° where the fluid that does not wet the wall is (see `wetted`)
                Some(theta) if !empty => {
                    let cos = if wetted[c] { theta.cos() } else { 0.0 };
                    cos * dot(s, s).sqrt()
                }
                // open boundaries (and the front and back of a 2D mesh): the cell's normal
                _ => dot(unit(g[c]), s),
            };
        }
        let raw: Vec<f64> = (0..n).map(|c| -div[c] / vol[c]).collect();
        // the band's curvature: each cell takes the mean of its own and its neighbours'
        // curvatures weighted by |∇α̃|, so the cells next to the interface, where the force
        // acts, carry the curvature of the band instead of the noise of its edges
        let w: Vec<f64> = g.iter().map(|v| dot(*v, *v).sqrt()).collect();
        let mut k = raw;
        for _ in 0..self.curvature_passes {
            let (mut sum, mut wsum) = (vec![0.0; n], vec![0.0; n]);
            for c in 0..n {
                sum[c] += w[c] * k[c];
                wsum[c] += w[c];
            }
            for f in 0..ni {
                let (o, b) = (own[f], nb[f]);
                sum[o] += w[b] * k[b];
                wsum[o] += w[b];
                sum[b] += w[o] * k[o];
                wsum[b] += w[o];
            }
            k = (0..n).map(|c| if wsum[c] > 0.0 { sum[c] / wsum[c] } else { k[c] }).collect();
        }
        k
    }

    /// Add the surface tension's face force to `phi` (the gravity face flux of the step), in the
    /// pressure Laplacian's form: σ κ_f (α_N − α_P) |S|²/(d·S) · rAU_f.
    pub fn add_face_flux(&self, s: &TwoPhase, r_auf: &[f64], phi: &mut [f64]) {
        let m = &s.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let a = &s.alpha.cells;
        let kappa = self.curvature(m, a);
        for f in 0..m.n_internal() {
            let (o, n) = (own[f], nb[f]);
            let jump = a[n].clamp(0.0, 1.0) - a[o].clamp(0.0, 1.0);
            if jump == 0.0 {
                continue;
            }
            let w = m.weight[f];
            let k = w * kappa[o] + (1.0 - w) * kappa[n];
            let sv = sf[f];
            let coef = dot(sv, sv) / crate::ops::diffusion_ds(m.delta[f], sv);
            phi[f] += self.sigma * k * jump * coef * r_auf[f];
        }
    }

    /// The surface tension force per unit volume at the cells, σ κ ∇α (N/m³), for scenes: the
    /// cell's curvature times its Gauss gradient of α.
    pub fn cell_force(&self, m: &FvMesh, alpha: &[f64]) -> Vec<V3> {
        let kappa = self.curvature(m, alpha);
        let a: Vec<f64> = alpha.iter().map(|x| x.clamp(0.0, 1.0)).collect();
        let g = Self::gradient(m, &a);
        g.iter().zip(&kappa).map(|(g, k)| g.map(|x| self.sigma * k * x)).collect()
    }

    /// The capillary time-step limit √(ρ_avg Δx³ / (2π σ)) (Brackbill et al. 1992), with ρ_avg
    /// the mean of the two densities and Δx the smallest cell the interface crosses (the
    /// smallest cell of all while there is no interface); infinite without surface tension.
    pub fn capillary_time_step(&self, s: &TwoPhase) -> f64 {
        if self.sigma.is_nan() || self.sigma <= 0.0 {
            return f64::INFINITY;
        }
        let ph = s.settings.phases;
        let rho = 0.5 * (ph.rho_water + ph.rho_air);
        let dx = smallest_cell(s, true).or(smallest_cell(s, false)).unwrap_or(0.0);
        (rho * dx.powi(3) / (2.0 * std::f64::consts::PI * self.sigma)).sqrt()
    }
}

/// Preflight of a run with surface tension (part of [`super::help::check`]): a time step `dt`
/// above the capillary limit makes the capillary waves of the smallest cells at the surface
/// grow without bound.
pub fn preflight(s: &TwoPhase, dt: Option<f64>, physics: &str) -> Vec<Issue> {
    let (Some(dt), Some(limit)) = (dt, s.capillary_time_step()) else {
        return vec![];
    };
    if dt <= limit * (1.0 + 1e-9) {
        return vec![];
    }
    vec![Issue::warning(
        NodePath::from("solver/time step"),
        format!(
            "The time step, {dt:.3e} s, is above the capillary limit of the cells at the free surface, {limit:.3e} s: the shortest capillary waves grow from step to step and the surface breaks up into noise."
        ),
    )
    .rule("vof.surface_tension.time_step")
    .fix(
        "Let FluidCraft choose the time step",
        "value.reset",
        json!({ "node": format!("physics/{physics}"), "field": "time_step" }),
    )]
}

/// The size of a cell: the cube root of its volume in 3D, the square root of its area in 2D (one
/// cell thick).
pub fn cell_size(s: &TwoPhase, c: usize) -> f64 {
    let vol = s.m.mesh.cell_volumes()[c];
    if s.dims == 2 {
        let (lo, hi) = s.m.mesh.bounds();
        (vol / (hi[2] - lo[2]).max(1e-300)).sqrt()
    } else {
        vol.cbrt()
    }
}

/// The smallest cell, of those the interface crosses (0.001 < α < 0.999) when `interface`; None
/// when there is none.
fn smallest_cell(s: &TwoPhase, interface: bool) -> Option<f64> {
    let a = &s.alpha.cells;
    (0..s.m.n_cells()).filter(|&c| !interface || (a[c] > 1e-3 && a[c] < 1.0 - 1e-3)).map(|c| cell_size(s, c)).reduce(f64::min)
}

impl TwoPhase {
    /// The curvature of the interface (1/m) where it is (0.01 < α < 0.99), zero elsewhere; None
    /// without surface tension.
    pub fn interface_curvature(&self) -> Option<Vec<f64>> {
        let st = self.surface_tension.as_ref()?;
        let k = st.curvature(&self.m, &self.alpha.cells);
        Some(k.iter().zip(&self.alpha.cells).map(|(k, a)| if *a > 0.01 && *a < 0.99 { *k } else { 0.0 }).collect())
    }

    /// The capillary time-step limit of [`SurfaceTension::capillary_time_step`]; None without
    /// surface tension.
    pub fn capillary_time_step(&self) -> Option<f64> {
        self.surface_tension.as_ref().map(|st| st.capillary_time_step(self))
    }

    /// The surface tension force per unit volume, σ κ ∇α (N/m³, three components per cell),
    /// for scenes; None without surface tension.
    pub fn surface_tension_force(&self) -> Option<Vec<f64>> {
        let st = self.surface_tension.as_ref()?;
        Some(st.cell_force(&self.m, &self.alpha.cells).into_iter().flatten().collect())
    }

    /// The largest speed in the cells the interface crosses (0.01 < α < 0.99), m/s: at a
    /// droplet or bubble at rest, the "spurious currents" of the curvature's error.
    pub fn interface_speed(&self) -> f64 {
        let a = &self.alpha.cells;
        (0..self.m.n_cells())
            .filter(|&c| a[c] > 0.01 && a[c] < 0.99)
            .map(|c| {
                let u = [0, 1, 2].map(|i| self.u[i].cells[c]);
                dot(u, u).sqrt()
            })
            .fold(0.0, f64::max)
    }

    /// The surface tension's line for the run's notes: σ, the contact angles other than 90°,
    /// the capillary time-step limit and the largest speed at the interface; empty without
    /// surface tension.
    pub fn surface_tension_report(&self) -> Vec<String> {
        let Some(st) = &self.surface_tension else {
            return vec![];
        };
        let patches = self.m.mesh.patches();
        let mut angles: Vec<(i64, Vec<&str>)> = vec![];
        for (k, a) in st.angles.iter().enumerate() {
            let Some(theta) = a else { continue };
            let deg = theta.to_degrees().round() as i64;
            if deg == 90 || patches[k].kind == PatchKind::Empty {
                continue;
            }
            match angles.iter_mut().find(|x| x.0 == deg) {
                Some(x) => x.1.push(&patches[k].name),
                None => angles.push((deg, vec![&patches[k].name])),
            }
        }
        let walls = if angles.is_empty() {
            "contact angle 90° at every wall".to_string()
        } else {
            angles.iter().map(|(d, w)| format!("contact angle {d}° at {}", w.join(", "))).collect::<Vec<_>>().join(", ")
        };
        vec![format!(
            "Surface tension: σ {} N/m, {walls}, capillary time-step limit {:.3e} s, largest speed at the interface {:.3e} m/s",
            st.sigma,
            st.capillary_time_step(self),
            self.interface_speed()
        )]
    }
}
