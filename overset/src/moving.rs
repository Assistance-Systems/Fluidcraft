// SPDX-License-Identifier: AGPL-3.0-or-later
//! A moving body mesh in a transient flow (PIMPLE): each time step the body mesh is placed,
//! the assembly is redone, the flow mesh moves with swept-volume fluxes (GCL), cells that the
//! body uncovers get values from their neighbours, and the new interpolation takes over.
//!
//! STAR-CCM+: overset mesh with a DFBI or prescribed-motion region; Fluent: overset mesh with a
//! moving cell zone.

use crate::assembly::{Assembly, CellKind, Settings};
use crate::composite::Composite;
use crate::contract::rigid_of;
use crate::transform::Rigid;
use fluidcraft_case::{RigidBodyState, Transform};
use fluidcraft_fv::constraint::{BodyMeshMotion, MeshMove};
use fluidcraft_fv::simple::Simple;
use std::sync::Arc;

/// The overset meshes of a moving-body flow.
pub struct MovingOverset {
    pub composite: Composite,
    pub assembly: Arc<Assembly>,
    /// For each component, the body (index into the run engine's body states) that carries
    /// it, or `None` for a fixed mesh. Used by the [`BodyMeshMotion`] interface.
    pub body_of: Vec<Option<usize>>,
    /// Body pose at which each component sits at its placement in `composite` as built.
    pub reference: Vec<RigidBodyState>,
    base: Vec<Rigid>,
    start_known: Vec<bool>,
}

impl MovingOverset {
    /// Meshes as placed in `composite`; component 1 (the first body mesh) follows body 0 at
    /// its default pose. Change `body_of` and `reference` for other set-ups.
    pub fn new(composite: Composite, settings: Settings) -> MovingOverset {
        let assembly = Arc::new(Assembly::new(&composite, settings));
        let n = composite.n_components();
        let body_of = (0..n).map(|k| (k == 1).then_some(0)).collect();
        let base = composite.components.iter().map(|c| c.placement).collect();
        let start_known = known_cells(&assembly);
        MovingOverset { composite, assembly, body_of, reference: vec![RigidBodyState::default(); n], base, start_known }
    }

    /// Component `k` follows body `body`, which is at `pose` for the placement as built.
    pub fn with_body(mut self, k: usize, body: usize, pose: RigidBodyState) -> MovingOverset {
        self.body_of[k] = Some(body);
        self.reference[k] = pose;
        self
    }

    /// Hand the interpolation to the flow (once, before the first step).
    pub fn attach(&self, flow: &mut Simple) {
        flow.set_constraint(self.assembly.clone());
    }

    /// Move component `k` to `placement` in the current time step: call it after
    /// [`Simple::begin_step`] and before the first outer iteration. Returns the number of cells
    /// the body uncovered (they were inside the solid and are solved from now on).
    pub fn place(&mut self, flow: &mut Simple, k: usize, placement: Rigid) -> usize {
        // Cells whose values mean something now: solved, interpolated and filled cells. The
        // rest are holes inside the solid.
        let known = known_cells(&self.assembly);
        // The flow holds the other reference to the assembly; release it to rebuild in place.
        flow.constraint = None;
        self.composite.place(k, placement);
        let a = Arc::get_mut(&mut self.assembly).expect("the assembly is shared outside the flow");
        a.assemble(&self.composite);
        flow.move_mesh(self.composite.mesh.points().to_vec());
        let uncovered: Vec<usize> = (0..known.len()).filter(|&c| !known[c] && a.kinds[c] == CellKind::Active).collect();
        flow.fill_uncovered(&uncovered, &known);
        flow.set_constraint(self.assembly.clone());
        uncovered.len()
    }
}

/// Cells whose values mean something: solved, interpolated and filled cells (the rest are
/// holes inside a solid).
fn known_cells(a: &Assembly) -> Vec<bool> {
    let mut known: Vec<bool> = a.kinds.iter().map(|k| *k == CellKind::Active).collect();
    for s in a.stencils.iter().chain(&a.hole_fill) {
        known[s.receptor] = true;
    }
    known
}

impl BodyMeshMotion for MovingOverset {
    fn begin_step(&mut self) {
        self.start_known = known_cells(&self.assembly);
    }

    fn update(&mut self, bodies: &[RigidBodyState]) -> MeshMove {
        let mut moved = Vec::new();
        for k in 0..self.composite.n_components() {
            if let Some(b) = self.body_of[k] {
                if let Some(state) = bodies.get(b) {
                    moved.push((self.composite.parts[k].cells.clone(), *state));
                    let t = Transform::between(&self.reference[k], state);
                    let p = self.base[k].then(&rigid_of(&t));
                    self.composite.place(k, p);
                }
            }
        }
        let a = Arc::get_mut(&mut self.assembly).expect("the solver still holds the overset assembly: drop its constraint before update");
        a.assemble(&self.composite);
        let uncovered = (0..self.start_known.len()).filter(|&c| !self.start_known[c] && a.kinds[c] == CellKind::Active).collect();
        MeshMove { points: self.composite.mesh.points().to_vec(), constraint: self.assembly.clone(), uncovered, known: self.start_known.clone(), bodies: moved }
    }
}
