// SPDX-License-Identifier: AGPL-3.0-or-later
//! Replacing the mesh of a running transient case by one with the same cells and partly new
//! faces: a sliding interface glued again after its zone has turned ([`crate::interface`]).

use super::{set_wall_velocity, MeshMotionState, Simple};
use crate::ops::TimeScheme;
use crate::turbulence::WallState;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};

impl Simple {
    /// Replace the mesh by `m` within the current time step: call it after
    /// [`Simple::begin_step`] and before the first [`Simple::iterate`] of the step, as
    /// [`Simple::move_mesh`]. `m` has the same cells in the same order and with the same volumes
    /// (some of them turned rigidly), and the same patches in the same order; each of its faces
    /// either comes from a face of the current mesh (`from[f] = Some(face)`, moved or not) or is
    /// new (`None`, such as the pieces of an interface glued again). `swept[f]` is the volume
    /// face `f` swept this step (zero for new faces) and `wall[f]` the velocity of the faces of
    /// [`super::FlowBc::MovingWall`] patches at the end of the step (when `None`, their face
    /// centres' displacement over the step, as [`Simple::move_mesh`] gives it).
    ///
    /// Face data follow their faces. The flux of the old time levels keeps its transient
    /// Rhie–Chow part (the flux minus the old velocities' interpolated flux) and forms the
    /// velocities' part again on the moved faces, as [`Simple::move_mesh`] does; new faces get
    /// the interpolated velocities' flux. The swept volumes become the mesh flux (combined like
    /// the time scheme), so the space conservation law holds as long as every cell's faces sweep
    /// what its volume changes (nothing, for a zone that turns rigidly). The wall state of a
    /// turbulence model is built again on the new faces; the wall distance is kept.
    pub fn replace_mesh(&mut self, mut m: FvMesh, from: &[Option<usize>], swept: &[f64], wall: Option<&[V3]>) {
        let t = self.transient.as_ref().expect("replacing the mesh needs a transient run: call start_transient first");
        let (dt, scheme) = (t.dt, t.scheme);
        let nf = m.mesh.n_faces();
        assert_eq!(m.n_cells(), self.m.n_cells(), "the new mesh must have the same cells");
        assert_eq!(m.mesh.patches().len(), self.m.mesh.patches().len(), "the new mesh must have the same patches");
        assert!(from.len() == nf && swept.len() == nf, "one entry per face of the new mesh");
        if self.motion.is_none() {
            self.motion = Some(MeshMotionState {
                reference: vec![],
                mesh_flux: vec![],
                swept: None,
                swept_old: None,
                vol_old: Some(self.m.mesh.cell_volumes().to_vec()),
                vol_old_old: None,
                walls: vec![],
            });
        }
        self.walls_as_before();
        let olds = self.old_flux_levels();
        let before: Vec<Option<Vec<f64>>> = olds.iter().map(|v| v.as_ref().map(|v| self.face_flux(v))).collect();
        let fc_old = self.m.mesh.face_centres().to_vec();
        let ni_old = self.m.n_internal();
        m.tell_sides(self.m.sides().to_vec());
        self.m = m;
        let bdf2 = scheme == TimeScheme::Bdf2 && self.u[0].old_old.is_some();
        let mm = self.motion.as_mut().unwrap();
        mm.swept_old = mm.swept_old.as_ref().map(|v| (0..nf).map(|f| from[f].map_or(0.0, |o| v[o])).collect());
        mm.mesh_flux = (0..nf)
            .map(|f| match (bdf2, mm.swept_old.as_deref()) {
                (true, Some(p)) => (1.5 * swept[f] - 0.5 * p[f]) / dt,
                _ => swept[f] / dt,
            })
            .collect();
        mm.swept = Some(swept.to_vec());
        mm.reference = self.m.mesh.points().to_vec();
        self.see_who_sends();
        let after: Vec<Option<Vec<f64>>> = olds.iter().map(|v| v.as_ref().map(|v| self.face_flux(v))).collect();
        let now: Vec<Vec<f64>> = self.u.iter().map(|c| c.cells.clone()).collect();
        let fresh = self.face_flux(&now);
        self.flux = (0..nf).map(|f| from[f].map_or(fresh[f], |o| self.flux[o])).collect();
        // (what the bodies in the flow make the pressure fall by is made again from the fluxes)
        self.resisted = None;
        self.walls = (self.m.n_internal()..nf).map(|f| from[f].map_or(0.0, |o| o.checked_sub(ni_old).map_or(0.0, |b| self.walls[b]))).collect();
        let t = self.transient.as_mut().unwrap();
        for (level, (b, a)) in [&mut t.flux_old, &mut t.flux_old_old].into_iter().zip(before.into_iter().zip(after)) {
            let Some(fl) = level.as_mut() else { continue };
            *fl = match (b, a) {
                (Some(b), Some(a)) => (0..nf).map(|f| from[f].map_or(a[f], |o| fl[o] + a[f] - b[o])).collect(),
                _ => (0..nf).map(|f| from[f].map_or(fresh[f], |o| fl[o])).collect(),
            };
        }
        let fc_new = self.m.mesh.face_centres();
        let vel: Vec<V3> = match wall {
            Some(w) => w.to_vec(),
            None => (0..nf).map(|f| from[f].map_or([0.0; 3], |o| [0, 1, 2].map(|i| (fc_new[f][i] - fc_old[o][i]) / dt))).collect(),
        };
        for &k in &self.moving_walls {
            set_wall_velocity(&self.m, &mut self.u, k, Some(&vel));
        }
        self.close_moving_walls();
        if let Some(tb) = self.turbulence.as_mut() {
            let law = tb.wall.law.clone();
            let rough = tb.wall.roughness_by_patch();
            tb.wall = WallState::new(&self.m, tb.wall.patches.clone(), tb.wall.treatment, self.settings.nu);
            tb.wall.law = law;
            if !rough.is_empty() {
                tb.wall.set_roughness(&self.m, &tb.y, &rough);
            }
            tb.refresh_wall(&self.m, &self.u, self.settings.nu);
        }
    }

    /// Put mesh `m` in place of the current one as it stands, carrying nothing over: for a
    /// restart that goes on from a mesh that has moved (a sliding zone turned to the angle of the
    /// checkpoint), whose face data the checkpoint holds. `m` has the same cells and patches.
    /// The face fluxes are zero, and the mesh motion and the old fluxes are dropped, until the
    /// checkpoint is read ([`Simple::load_motion`]).
    pub fn restore_mesh(&mut self, mut m: FvMesh) {
        assert_eq!(m.n_cells(), self.m.n_cells(), "the new mesh must have the same cells");
        assert_eq!(m.mesh.patches().len(), self.m.mesh.patches().len(), "the new mesh must have the same patches");
        self.flux = vec![0.0; m.mesh.n_faces()];
        self.resisted = None;
        self.walls = vec![0.0; m.mesh.n_faces() - m.n_internal()];
        m.tell_sides(self.m.sides().to_vec());
        self.m = m;
        self.motion = None;
        if let Some(t) = self.transient.as_mut() {
            t.flux_old = None;
            t.flux_old_old = None;
        }
        self.see_who_sends();
    }

    /// Make the face fluxes from the cell velocities again (as [`Simple::set_velocity`] does),
    /// such as after reading velocities written on another mesh of the same cells.
    pub fn flux_from_velocity(&mut self) {
        self.update_flux_from_u();
    }

    /// Write the state of the mesh motion (this step's mesh flux, the swept volumes and the old
    /// cell volumes) for a restart on the moved mesh; nothing while the mesh has not moved.
    pub fn save_motion(&self, w: &mut Writer) {
        let Some(mm) = &self.motion else { return };
        w.f64s("motion.mesh_flux", &mm.mesh_flux);
        for (name, v) in [("motion.swept", &mm.swept), ("motion.swept_old", &mm.swept_old), ("motion.vol_old", &mm.vol_old), ("motion.vol_old_old", &mm.vol_old_old)] {
            if let Some(v) = v {
                w.f64s(name, v);
            }
        }
    }

    /// Read what [`Simple::save_motion`] wrote (no mesh motion when the checkpoint has none),
    /// on the mesh it was written on.
    pub fn load_motion(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        if !r.has("motion.mesh_flux") {
            self.motion = None;
            return Ok(());
        }
        let (nf, n) = (self.m.mesh.n_faces(), self.m.n_cells());
        let read = |name: &str, len: usize| -> Result<Option<Vec<f64>>, CheckpointError> {
            if !r.has(name) {
                return Ok(None);
            }
            let v = r.f64s(name)?;
            if v.len() != len {
                return Err(CheckpointError::Mismatch(format!("{name} has {} values for {len} faces or cells: the checkpoint is for another mesh", v.len())));
            }
            Ok(Some(v))
        };
        let mesh_flux = read("motion.mesh_flux", nf)?.unwrap_or_default();
        self.motion = Some(MeshMotionState {
            reference: self.m.mesh.points().to_vec(),
            mesh_flux,
            swept: read("motion.swept", nf)?,
            swept_old: read("motion.swept_old", nf)?,
            vol_old: read("motion.vol_old", n)?,
            vol_old_old: read("motion.vol_old_old", n)?,
            walls: vec![],
        });
        Ok(())
    }
}
