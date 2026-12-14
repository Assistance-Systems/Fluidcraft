// SPDX-License-Identifier: AGPL-3.0-or-later
//! The shared `OversetAssembly` contract (`fluidcraft-case`) on top of [`Composite`] and
//! [`Assembly`]: bodies move the component meshes, the assembly reclassifies, and solvers read
//! per-zone cell types and zone-local donor stencils.

use crate::assembly::{Assembly, CellKind, Settings};
use crate::composite::Composite;
use crate::transform::Rigid;
use fluidcraft_case::motion::rotate;
use fluidcraft_case::{CellType, CheckpointError, Checkpointable, DonorStencil, OversetAssembly, Reader, RigidBodyState, Writer};
use fluidcraft_mesh::PolyMesh;

/// An overset case: the composite mesh, its assembly, and which body moves which component.
pub struct Overset {
    pub composite: Composite,
    pub assembly: Assembly,
    /// For each component, the body (index into the `bodies` passed to `classify`) that carries
    /// it, or `None` for a fixed mesh.
    pub body_of: Vec<Option<usize>>,
    /// Body pose at which each component sits at its current reference placement.
    pub reference: Vec<RigidBodyState>,
    base: Vec<Rigid>,
    stencils: Vec<DonorStencil>,
}

impl Overset {
    /// `body_of[k]` names the body that carries component `k`; the bodies are taken to be at
    /// their default pose (origin, no rotation) for the placements in `composite`.
    pub fn new(composite: Composite, settings: Settings, body_of: Vec<Option<usize>>) -> Overset {
        assert_eq!(body_of.len(), composite.n_components());
        let assembly = Assembly::new(&composite, settings);
        let base = composite.components.iter().map(|c| c.placement).collect();
        let reference = vec![RigidBodyState::default(); composite.n_components()];
        let mut o = Overset { composite, assembly, body_of, reference, base, stencils: Vec::new() };
        o.refresh_stencils();
        o
    }

    pub(crate) fn refresh_stencils(&mut self) {
        let parts = &self.composite.parts;
        self.stencils = self
            .assembly
            .stencils
            .iter()
            .map(|s| {
                let zone = self.composite.component_of(s.receptor);
                DonorStencil {
                    zone,
                    acceptor: s.receptor - parts[zone].cells.start,
                    donor_zone: s.component,
                    donors: s.donors.iter().map(|(d, w)| (d - parts[s.component].cells.start, *w)).collect(),
                }
            })
            .collect();
    }

    /// Placement of component `k` when its body is at `state`.
    fn placement(&self, k: usize, state: &RigidBodyState) -> Rigid {
        let t = fluidcraft_case::Transform::between(&self.reference[k], state);
        rigid_of(&t).then_after(&self.base[k])
    }

    /// Cell types of one zone.
    pub fn cell_types(&self, zone: usize) -> Vec<CellType> {
        self.assembly.kinds[self.composite.parts[zone].cells.clone()].iter().map(|k| cell_type(*k)).collect()
    }
}

impl Rigid {
    /// Apply `first`, then `self`.
    fn then_after(&self, first: &Rigid) -> Rigid {
        first.then(self)
    }
}

/// The contract's cell type.
pub fn cell_type(k: CellKind) -> CellType {
    match k {
        CellKind::Active => CellType::Active,
        CellKind::Fringe => CellType::Fringe,
        CellKind::Orphan => CellType::Orphan,
        CellKind::Hole => CellType::Hole,
    }
}

/// Rotation matrix of a quaternion transform.
pub fn rigid_of(t: &fluidcraft_case::Transform) -> Rigid {
    let cols = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| rotate(t.rotation, e));
    let mut rot = [[0.0; 3]; 3];
    for (i, row) in rot.iter_mut().enumerate() {
        for (j, r) in row.iter_mut().enumerate() {
            *r = cols[j][i];
        }
    }
    Rigid { rot, trans: t.translation }
}

impl OversetAssembly for Overset {
    fn classify(&mut self, meshes: &[&PolyMesh], bodies: &[RigidBodyState]) -> Vec<Vec<CellType>> {
        assert_eq!(meshes.len(), self.composite.n_components(), "one mesh per overset component");
        for k in 0..self.composite.n_components() {
            if let Some(b) = self.body_of[k] {
                let p = self.placement(k, &bodies[b]);
                self.composite.place(k, p);
            }
        }
        self.assembly.assemble(&self.composite);
        self.refresh_stencils();
        (0..self.composite.n_components()).map(|z| self.cell_types(z)).collect()
    }

    fn stencils(&self) -> &[DonorStencil] {
        &self.stencils
    }
}

impl Checkpointable for Overset {
    /// The placements; the assembly is rebuilt from them on load (it is deterministic).
    fn save(&self, w: &mut Writer) {
        for (k, c) in self.composite.components.iter().enumerate() {
            let p = c.placement;
            let flat: Vec<f64> = p.rot.iter().flatten().copied().chain(p.trans).collect();
            w.f64s(&format!("placement/{k}"), &flat);
        }
        w.u64("overlap", self.assembly.overlap.value as u64);
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        for k in 0..self.composite.n_components() {
            let mut flat = [0.0; 12];
            r.f64s_into(&format!("placement/{k}"), &mut flat)?;
            let rot = [[flat[0], flat[1], flat[2]], [flat[3], flat[4], flat[5]], [flat[6], flat[7], flat[8]]];
            self.composite.place(k, Rigid { rot, trans: [flat[9], flat[10], flat[11]] });
        }
        self.assembly.assemble(&self.composite);
        self.refresh_stencils();
        Ok(())
    }
}
