// SPDX-License-Identifier: AGPL-3.0-or-later
//! Overset (chimera) assembly: which cells are holes or fringes, and the donor stencils that
//! feed fringe cells. Classification and donor search run every time step (and possibly every
//! outer iteration), so they are solver work owned by the overset stream (`fluidcraft-overset`);
//! solvers consume only [`CellType`]s and [`DonorStencil`]s.

use crate::checkpoint::Checkpointable;
use crate::field::CellType;
use crate::motion::RigidBodyState;
use fluidcraft_mesh::PolyMesh;
use serde::{Deserialize, Serialize};

/// Fringe cell `acceptor` of zone `zone` takes Σ wᵢ·φ(donorᵢ) from cells of `donor_zone`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DonorStencil {
    pub zone: usize,
    pub acceptor: usize,
    pub donor_zone: usize,
    pub donors: Vec<(usize, f64)>,
}

impl DonorStencil {
    pub fn interpolate(&self, donor_values: &[f64]) -> f64 {
        self.donors.iter().map(|&(c, w)| w * donor_values[c]).sum()
    }

    /// Weights must sum to one (so constants are reproduced) and be finite.
    pub fn check(&self) -> Result<(), String> {
        if self.donors.is_empty() {
            return Err(format!("fringe cell {} of zone {} has no donor; the meshes may not overlap enough there", self.acceptor, self.zone));
        }
        let s: f64 = self.donors.iter().map(|d| d.1).sum();
        if !s.is_finite() || (s - 1.0).abs() > 1e-9 {
            return Err(format!("donor weights of cell {} sum to {s}, not 1", self.acceptor));
        }
        Ok(())
    }
}

pub trait OversetAssembly: Checkpointable {
    /// Classify the cells of every component mesh for the bodies at `bodies`; one mask per mesh.
    fn classify(&mut self, meshes: &[&PolyMesh], bodies: &[RigidBodyState]) -> Vec<Vec<CellType>>;
    /// Donor stencils from the last classification.
    fn stencils(&self) -> &[DonorStencil];
    /// Correct the mass imbalance that interpolation at fringes causes, given the face fluxes
    /// of the latest outer iteration; returns the correction applied (kg/s). Default: none.
    /// (`matrix_rows` for implicit overset coupling is added when its signature is settled.)
    fn mass_correction(&mut self, _flux: &[f64]) -> f64 {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stencil() {
        let s = DonorStencil { zone: 1, acceptor: 7, donor_zone: 0, donors: vec![(0, 0.25), (1, 0.75)] };
        assert!(s.check().is_ok());
        assert!((s.interpolate(&[2.0, 4.0]) - 3.5).abs() < 1e-15);
        let bad = DonorStencil { donors: vec![(0, 0.5)], ..s.clone() };
        assert!(bad.check().is_err());
        assert!(DonorStencil { donors: vec![], ..s }.check().unwrap_err().contains("no donor"));
    }
}
