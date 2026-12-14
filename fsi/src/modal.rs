// SPDX-License-Identifier: AGPL-3.0-or-later
//! A linear structure described by its natural modes: the displacement is a sum of mode shapes
//! φ_k times amplitudes η_k, and each amplitude is an independent damped oscillator,
//! m_k η̈_k + 2 ζ_k ω_k m_k η̇_k + ω_k² m_k η_k = φ_kᵀ F (Clough & Penzien 1993, Dynamics of
//! Structures, 2nd ed., ch. 12; Bathe 2014, Finite Element Procedures, §9.3). Few modes carry
//! most of the response of a flexible structure in a flow, so this is cheap and well suited to
//! wings, panels and fins whose modes an FE program has computed.
//!
//! The modes come from a mode file (format below) or from a beam ([`crate::beam`]). Mode file,
//! JSON (`"fluidcraft-modes"`, version 1):
//!
//! ```json
//! { "format": "fluidcraft-modes", "version": 1,
//!   "nodes": [[x, y, z], ...],
//!   "modes": [ { "frequency": 2.5, "damping": 0.01, "mass": 1.0,
//!                "shape": [[dx, dy, dz], ...] }, ... ] }
//! ```
//!
//! Positions in metres as built; `frequency` in Hz; `damping` a share of critical (optional);
//! `mass` the modal mass φᵀ M φ of the shape as given (optional, 1 for mass-normalised modes).
//! The wet surface follows the nodes through the interface mapping (radial basis functions by
//! default).

use crate::beam::BeamModel;
use crate::linalg::gen_eigen;
use crate::structure::{LinearDynamics, StructuralSolver, DEFAULT_RHO_INF, V3};
use crate::transfer::{weights, Mapping, Transfer};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::fsi::ModalSpec;
use serde::{Deserialize, Serialize};
use std::path::Path;

/// A mode file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModeFile {
    pub format: String,
    pub version: u32,
    pub nodes: Vec<V3>,
    pub modes: Vec<ModeShape>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModeShape {
    /// Hz
    pub frequency: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass: Option<f64>,
    pub shape: Vec<V3>,
}

pub const MODE_FORMAT: &str = "fluidcraft-modes";

impl ModeFile {
    pub fn read(path: &Path) -> Result<ModeFile, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read the mode file {}: {e}", path.display()))?;
        let f: ModeFile = serde_json::from_str(&text).map_err(|e| format!("the mode file {} is not a FluidCraft mode file: {e}", path.display()))?;
        f.check()?;
        Ok(f)
    }

    pub fn check(&self) -> Result<(), String> {
        if self.format != MODE_FORMAT || self.version != 1 {
            return Err(format!("the mode file has format \"{}\" version {}; FluidCraft reads \"{MODE_FORMAT}\" version 1", self.format, self.version));
        }
        if self.nodes.is_empty() || self.modes.is_empty() {
            return Err("the mode file has no nodes or no modes".into());
        }
        for (k, m) in self.modes.iter().enumerate() {
            if m.shape.len() != self.nodes.len() {
                return Err(format!("mode {} has {} shape values for {} nodes", k + 1, m.shape.len(), self.nodes.len()));
            }
            if !(m.frequency.is_finite() && m.frequency > 0.0) || m.mass.is_some_and(|x| !(x.is_finite() && x > 0.0)) {
                return Err(format!("mode {} needs a frequency and a modal mass above zero", k + 1));
            }
        }
        Ok(())
    }
}

/// What the mode shapes are given on.
#[derive(Clone, Debug)]
enum Base {
    /// Node translations (3 per node).
    Nodes(Vec<V3>),
    /// A beam's free unknowns.
    Beam(Box<BeamModel>),
}

/// The modal structural solver.
pub struct Modal {
    base: Base,
    /// Mode shapes on the base unknowns, row-major n_base × n_modes.
    phi: Vec<f64>,
    n_modes: usize,
    freqs: Vec<f64>,
    scale: Vec<f64>,
    pub dynamics: LinearDynamics,
}

impl Modal {
    /// From frequencies (Hz), damping ratios, modal masses and shapes on `base`.
    fn build(base: Base, n_base: usize, shapes: Vec<Vec<f64>>, freqs: Vec<f64>, damping: Vec<f64>, masses: Vec<f64>) -> Modal {
        let n = shapes.len();
        let mut phi = vec![0.0; n_base * n];
        for (k, s) in shapes.iter().enumerate() {
            for b in 0..n_base {
                phi[b * n + k] = s[b];
            }
        }
        let tau = 2.0 * std::f64::consts::PI;
        let mut m = vec![0.0; n * n];
        let mut c = vec![0.0; n * n];
        let mut kk = vec![0.0; n * n];
        for k in 0..n {
            let w = tau * freqs[k];
            m[k * n + k] = masses[k];
            c[k * n + k] = 2.0 * damping[k] * w * masses[k];
            kk[k * n + k] = w * w * masses[k];
        }
        // metres per unit amplitude: the largest translation in the shape
        let scale = shapes
            .iter()
            .map(|s| match &base {
                Base::Nodes(_) => s.chunks(3).map(|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()).fold(0.0, f64::max),
                Base::Beam(b) => b.free.iter().zip(s).filter(|(d, _)| *d % 6 < 3).map(|(_, v)| v.abs()).fold(0.0, f64::max),
            })
            .map(|x| if x > 0.0 { x } else { 1.0 })
            .collect();
        Modal { base, phi, n_modes: n, freqs, scale, dynamics: LinearDynamics::new(n, m, c, kk, DEFAULT_RHO_INF) }
    }

    /// From the case: a mode file (relative to `dir`) or a beam's lowest modes.
    pub fn new(spec: &ModalSpec, dir: &Path) -> Result<Modal, String> {
        if let Some(b) = &spec.beam {
            let model = BeamModel::new(b)?;
            let (k, m) = model.reduced();
            let nb = model.free.len();
            let (vals, vecs) = gen_eigen(nb, &k, &m).map_err(|e| format!("the beam's modes could not be found: {e}"))?;
            let keep = if spec.modes == 0 { 6 } else { spec.modes }.min(nb);
            let shapes = (0..keep).map(|j| (0..nb).map(|i| vecs[i * nb + j]).collect()).collect();
            let freqs = vals.iter().take(keep).map(|l| l.max(0.0).sqrt() / (2.0 * std::f64::consts::PI)).collect();
            return Ok(Modal::build(Base::Beam(Box::new(model)), nb, shapes, freqs, vec![spec.damping_ratio; keep], vec![1.0; keep]));
        }
        let file = spec.file.as_ref().ok_or("the modal model needs a mode file or a beam")?;
        let path = if file.is_absolute() { file.clone() } else { dir.join(file) };
        Ok(Modal::from_file(&ModeFile::read(&path)?, spec.modes, spec.damping_ratio))
    }

    pub fn from_file(f: &ModeFile, modes: usize, damping_ratio: f64) -> Modal {
        let keep = if modes == 0 { f.modes.len() } else { modes.min(f.modes.len()) };
        let mut idx: Vec<usize> = (0..f.modes.len()).collect();
        idx.sort_by(|&a, &b| f.modes[a].frequency.total_cmp(&f.modes[b].frequency));
        idx.truncate(keep);
        let shapes = idx.iter().map(|&k| f.modes[k].shape.iter().flat_map(|v| v.iter().copied()).collect()).collect();
        let freqs = idx.iter().map(|&k| f.modes[k].frequency).collect();
        let damping = idx.iter().map(|&k| f.modes[k].damping.unwrap_or(damping_ratio)).collect();
        let masses = idx.iter().map(|&k| f.modes[k].mass.unwrap_or(1.0)).collect();
        Modal::build(Base::Nodes(f.nodes.clone()), 3 * f.nodes.len(), shapes, freqs, damping, masses)
    }

    /// Where the structure moves most: a beam's tip (or middle), or the node with the largest
    /// translation in the lowest mode.
    fn point_to_watch(&self) -> Option<V3> {
        match &self.base {
            Base::Beam(b) => Some(b.monitor_point()),
            Base::Nodes(nodes) => {
                let n = self.n_modes;
                if n == 0 {
                    return None;
                }
                let size = |i: usize| (0..3).map(|c| self.phi[(3 * i + c) * n].powi(2)).sum::<f64>();
                (0..nodes.len()).max_by(|&a, &b| size(a).total_cmp(&size(b))).map(|i| nodes[i])
            }
        }
    }
}

impl StructuralSolver for Modal {
    fn name(&self) -> String {
        format!("modal model, {} modes", self.n_modes)
    }
    fn dofs(&self) -> usize {
        self.n_modes
    }
    fn dof_scale(&self) -> Vec<f64> {
        self.scale.clone()
    }
    fn monitor_point(&self) -> Option<V3> {
        self.point_to_watch()
    }
    fn transfer(&self, points: &[V3], mapping: Mapping) -> Result<Transfer, String> {
        let base = match &self.base {
            Base::Nodes(nodes) => Transfer::from_weights(nodes.len(), &weights(nodes, points, mapping)?),
            Base::Beam(b) => b.transfer(points),
        };
        Ok(base.compose(&self.phi, self.n_modes))
    }
    fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String> {
        self.dynamics.begin_step(dt)
    }
    fn solve(&mut self, forces: &[f64]) -> Result<Vec<f64>, String> {
        self.dynamics.solve(forces)
    }
    fn end_step(&mut self) -> Result<(), String> {
        self.dynamics.end_step();
        Ok(())
    }
    fn displacement(&self) -> Vec<f64> {
        self.dynamics.d.clone()
    }
    fn frequencies(&self) -> Vec<f64> {
        self.freqs.clone()
    }
    fn save(&self, w: &mut Writer) {
        self.dynamics.save(w)
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.dynamics.load(r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::beam::Beam;
    use fluidcraft_case::fsi::{BeamSpec, BeamSupport};

    fn beam() -> BeamSpec {
        BeamSpec {
            root: [0.0; 3],
            tip: [1.0, 0.0, 0.0],
            normal: [0.0, 1.0, 0.0],
            support: BeamSupport::Cantilever,
            elements: 12,
            youngs_modulus: 7.0e10,
            poisson_ratio: 0.33,
            density: 2700.0,
            area: 2e-3,
            second_moment: [1e-8, 4e-8],
            torsion_constant: None,
            damping_ratio: 0.0,
        }
    }

    #[test]
    fn modes_of_a_beam_reproduce_its_static_deflection() {
        // a tip load on a cantilever: the static modal solution with all modes equals the beam's
        let spec = ModalSpec { file: None, beam: Some(beam()), modes: 1000, damping_ratio: 0.0 };
        let mut m = Modal::new(&spec, Path::new(".")).unwrap();
        let mut b = Beam::new(&beam()).unwrap();
        let tip = [[1.0, 0.0, 0.0]];
        let load = [[0.0, 2.0, 0.5]];
        m.begin_step(None).unwrap();
        b.begin_step(None).unwrap();
        let tm = m.transfer(&tip, Mapping::Rbf).unwrap();
        let tb = b.transfer(&tip, Mapping::Rbf).unwrap();
        let um = tm.displacements(&m.solve(&tm.forces(&load)).unwrap())[0];
        let ub = tb.displacements(&b.solve(&tb.forces(&load)).unwrap())[0];
        for i in 0..3 {
            assert!((um[i] - ub[i]).abs() < 1e-7 * ub[1].abs(), "{um:?} vs {ub:?}");
        }
        assert!((m.frequencies()[0] - b.frequencies()[0]).abs() < 1e-9 * b.frequencies()[0]);
    }

    #[test]
    fn mode_file_round_trip_and_checks() {
        let f = ModeFile {
            format: MODE_FORMAT.into(),
            version: 1,
            nodes: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.3]],
            modes: vec![ModeShape { frequency: 3.0, damping: Some(0.02), mass: Some(2.0), shape: vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]] }],
        };
        f.check().unwrap();
        let text = serde_json::to_string(&f).unwrap();
        let back: ModeFile = serde_json::from_str(&text).unwrap();
        assert_eq!(back, f);
        let mut m = Modal::from_file(&f, 0, 0.0);
        assert_eq!(m.dofs(), 1);
        // static: k η = Q with k = ω² m
        m.begin_step(None).unwrap();
        let eta = m.solve(&[1.0]).unwrap()[0];
        let w = 2.0 * std::f64::consts::PI * 3.0;
        assert!((eta - 1.0 / (w * w * 2.0)).abs() < 1e-15);
        let bad = ModeFile { version: 2, ..f.clone() };
        assert!(bad.check().is_err());
    }
}
