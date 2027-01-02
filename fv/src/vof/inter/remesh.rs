// SPDX-License-Identifier: AGPL-3.0-or-later
//! Replacing the mesh of a running free-surface case by one with the same cells and partly new
//! faces: a sliding zone turned and its interfaces glued again ([`crate::vof::sliding`]), as
//! [`crate::simple::Simple::replace_mesh`] does for single-phase runs.

use super::TwoPhase;
use crate::turbulence::{wall_distance, WallState};
use crate::{par, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};

impl TwoPhase {
    /// Replace the mesh by `m` for the time step `dt` about to be taken (before
    /// [`TwoPhase::step`]). `m` has the same cells in the same order and with the same volumes
    /// (some of them turned rigidly) and the same patches with the same faces in the same order
    /// (so every boundary value keeps its place); each of its faces either comes from a face of
    /// the current mesh (`from[f] = Some(face)`, moved or not) or is new (`None`: a piece of an
    /// interface glued again). `swept[f]` is the volume face `f` swept in the turn (zero on new
    /// faces) and `walls` the velocity of the wall faces that move or turn (face, velocity at the
    /// end of the step): each takes its velocity's part along the face, and the normal velocity
    /// of its swept volume over the step, so that the wall's flux is exactly its mesh flux and
    /// nothing crosses a wall relative to its faces.
    ///
    /// * The swept volumes over `dt` become the mesh flux: a rigid turn keeps every cell's volume
    ///   and its faces sweep nothing net, so the space conservation law holds (Demirdžić and Perić
    ///   1988) and α, the mixture's momentum and the temperature are carried by the flux relative
    ///   to the faces, as on any moving mesh.
    /// * Face fluxes follow their faces: each keeps its part that is not the cell velocities'
    ///   (the transient Rhie–Chow correction) and forms the velocities' part again on the moved
    ///   face, as [`TwoPhase::move_mesh`] does; a new piece gets the interpolated velocities'
    ///   flux; the wall faces carry the walls' velocities. So do the fluxes of the earlier time
    ///   level (BDF2).
    /// * On faces that have turned, or are new, those fluxes no longer add up to nothing in every cell. The step makes the
    ///   flux that carries α divergence free first ([`TwoPhase::projection`], weight 1/ρ): the
    ///   fraction then goes through the interface's pieces
    ///   of this step with a flux that conserves every cell's volume, which keeps α bounded,
    ///   while each piece's flux leaves one cell and enters the other in full, which conserves
    ///   the mass of every fluid to round-off (Rai 1986). The momentum equations start from the fluxes as they are: water that
    ///   turns with the zone goes straight on until something turns it, and what those fluxes are off is what the pressure
    ///   has to push it inwards for (see [`TwoPhase::step`]).
    /// * The wall state and the wall distance of a turbulence model and the point lists of
    ///   surface tension are built again on the new mesh.
    pub fn replace_mesh(&mut self, m: FvMesh, from: &[Option<usize>], swept: &[f64], walls: &[(usize, V3)], dt: f64) {
        let nf = m.mesh.n_faces();
        assert_eq!(m.n_cells(), self.m.n_cells(), "the new mesh must have the same cells");
        assert_eq!(m.mesh.patches().len(), self.m.mesh.patches().len(), "the new mesh must have the same patches");
        assert_eq!(m.mesh.n_faces() - m.n_internal(), self.m.mesh.n_faces() - self.m.n_internal(), "the new mesh must have the same boundary faces");
        assert!(from.len() == nf && swept.len() == nf, "one entry per face of the new mesh");
        let uc: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.u[i].cells.clone());
        let before = self.face_flux(&uc);
        let previous = self.previous.take();
        let before_previous = previous.as_ref().map(|p| self.face_flux(&p.u));
        self.m = m.keep_straight();
        let ni = self.m.n_internal();
        let sf = self.m.mesh.face_areas();
        for &(f, v) in walls {
            let a = norm(sf[f]);
            let n = if a > 0.0 { [sf[f][0] / a, sf[f][1] / a, sf[f][2] / a] } else { [0.0; 3] };
            let vn = dot(v, n);
            let normal = if a > 0.0 { swept[f] / dt / a } else { 0.0 };
            for i in 0..3 {
                self.u[i].boundary[f - ni] = v[i] - vn * n[i] + normal * n[i];
            }
        }
        self.refresh_gravity_heights();
        let up = super::height_axis(self.settings.gravity);
        self.top = self.m.mesh.points().iter().map(|&x| dot(x, up)).fold(f64::NEG_INFINITY, f64::max);
        self.reference = self.m.mesh.points().to_vec();
        let after = self.face_flux(&uc);
        let follow = |old: &[f64], b: &[f64], a: &[f64]| -> Vec<f64> { par::map(nf, |f| from[f].map_or(a[f], |o| old[o] + a[f] - b[o])) };
        self.flux = follow(&self.flux, &before, &after);
        self.mesh_flux = swept.iter().map(|v| v / dt).collect();
        if let (Some(mut p), Some(b)) = (previous, before_previous) {
            let a = self.face_flux(&p.u);
            p.flux = follow(&p.flux, &b, &a);
            self.previous = Some(p);
        }
        self.turned = true;
        if let Some(st) = self.surface_tension.as_mut() {
            let mut fresh = crate::vof::surface_tension::SurfaceTension::new(st.sigma, &self.m);
            fresh.smoothing = st.smoothing;
            fresh.curvature_passes = st.curvature_passes;
            fresh.angles = std::mem::take(&mut st.angles);
            *st = fresh;
        }
        let nu = self.settings.phases.mu_water / self.settings.phases.rho_water;
        if let Some(t) = self.turbulence.as_mut() {
            let law = t.wall.law.clone();
            let rough = t.wall.roughness_by_patch();
            t.y = wall_distance(&self.m, &t.wall.patches);
            t.wall = WallState::new(&self.m, t.wall.patches.clone(), t.wall.treatment, nu);
            t.wall.law = law;
            if !rough.is_empty() {
                t.wall.set_roughness(&self.m, &t.y, &rough);
            }
            t.refresh_wall(&self.m, &self.u, nu);
        }
        self.update_boundaries();
    }

    /// Make the face fluxes from the cell velocities again, divergence free (weight 1/ρ), and
    /// drop the earlier time level: after reading velocities written on another mesh of the same
    /// cells (a start from another run).
    pub fn flux_from_velocity(&mut self) {
        let uc: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.u[i].cells.clone());
        self.flux = self.face_flux(&uc);
        self.correct_flux();
        self.previous = None;
    }

    /// Put mesh `m` in place of the current one as it stands, carrying nothing over: for a
    /// restart that goes on where a sliding zone stood when the checkpoint was written (whose
    /// face data the checkpoint holds). `m` has the same cells and patches. The face fluxes are
    /// zero and the earlier time level is dropped until the checkpoint is read.
    pub fn restore_mesh(&mut self, m: FvMesh) {
        assert_eq!(m.n_cells(), self.m.n_cells(), "the new mesh must have the same cells");
        assert_eq!(m.mesh.patches().len(), self.m.mesh.patches().len(), "the new mesh must have the same patches");
        let nf = m.mesh.n_faces();
        self.m = m.keep_straight();
        self.flux = vec![0.0; nf];
        self.mesh_flux = vec![0.0; nf];
        self.previous = None;
        self.refresh_gravity_heights();
        self.reference = self.m.mesh.points().to_vec();
        if let Some(st) = self.surface_tension.as_mut() {
            let mut fresh = crate::vof::surface_tension::SurfaceTension::new(st.sigma, &self.m);
            fresh.smoothing = st.smoothing;
            fresh.curvature_passes = st.curvature_passes;
            fresh.angles = std::mem::take(&mut st.angles);
            *st = fresh;
        }
        let nu = self.settings.phases.mu_water / self.settings.phases.rho_water;
        if let Some(t) = self.turbulence.as_mut() {
            let law = t.wall.law.clone();
            t.y = wall_distance(&self.m, &t.wall.patches);
            t.wall = WallState::new(&self.m, t.wall.patches.clone(), t.wall.treatment, nu);
            t.wall.law = law;
        }
    }
}
