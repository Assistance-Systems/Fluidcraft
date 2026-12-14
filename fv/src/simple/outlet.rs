// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the outlets of the pressure-based solver do beyond a fixed pressure with zero-gradient
//! velocity:
//!
//! - flow-split outlets ([`super::FlowBc::Outflow`]): zero-gradient outflow whose face fluxes
//!   are scaled every iteration, so that each takes its share of everything that comes in
//!   through the other boundaries (the mass conservation correction of an outflow boundary);
//! - backflow prevention at pressure outlets: faces where the flow would come in are closed,
//!   like a wall, for that iteration;
//! - a target flow through a pressure outlet: its pressure is adjusted every iteration by a
//!   relaxed proportional correction of the flow's relative error, scaled with the dynamic
//!   pressure of the target flow;
//! - a report of what an outlet does: its flow, pressure and the faces the flow comes back in
//!   through.

use super::Simple;
use crate::{grad, ops};
use fluidcraft_mesh::geom::norm;

/// Relaxation of the pressure correction towards a target flow.
const TARGET_RELAX: f64 = 0.3;

/// A number with four significant digits.
fn sig(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let d = (3 - x.abs().log10().floor() as i32).max(0) as usize;
    format!("{x:.d$}")
}

/// A flow-split outlet patch and its split.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Split {
    pub patch: usize,
    pub split: f64,
}

/// A flow a pressure outlet is to reach (volume flow, m³/s, positive out).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Target {
    pub patch: usize,
    pub flow: f64,
}

/// The outlet controls of a [`Simple`].
#[derive(Clone, Debug, Default)]
pub struct OutletControls {
    pub(crate) outflows: Vec<Split>,
    /// Patches of kind [`super::FlowBc::Outlet`].
    pub(crate) pressure_outlets: Vec<usize>,
    /// Pressure outlets that close the faces the flow would come in through.
    pub(crate) prevent: Vec<usize>,
    pub(crate) targets: Vec<Target>,
    /// The case's names of the outlets' boundaries, for the log (else the patch's name).
    pub(crate) labels: Vec<(usize, String)>,
}

/// What an outlet does now, for the run log.
#[derive(Clone, Debug, PartialEq)]
pub struct OutletReport {
    pub patch: String,
    /// Volume flow out through the patch, m³/s (net: backflow counts against it).
    pub volume_flow: f64,
    /// Volume flow coming back in through the patch, m³/s (positive).
    pub backflow: f64,
    /// Faces of the patch, and those the flow comes in through.
    pub faces: usize,
    pub reversed_faces: usize,
    /// Faces closed to backflow (outlets that prevent it).
    pub closed_faces: usize,
    /// Mean pressure on the patch, m²/s² (kinematic).
    pub pressure: f64,
    /// The flow the patch is adjusted to (m³/s), if it has a target.
    pub target: Option<f64>,
    /// Whether it is a flow-split outlet (no pressure of its own).
    pub outflow: bool,
}

impl Simple {
    fn patch_index(&self, name: &str) -> Result<usize, String> {
        self.m.mesh.patches().iter().position(|p| p.name == name).ok_or_else(|| format!("no patch named {name}"))
    }

    /// Close the faces of pressure outlet `patch` where the flow would come in.
    pub fn prevent_backflow(&mut self, patch: &str) -> Result<(), String> {
        let k = self.patch_index(patch)?;
        if !self.outlets.pressure_outlets.contains(&k) {
            return Err(format!("patch {patch} is not a pressure outlet"));
        }
        if !self.outlets.prevent.contains(&k) {
            self.outlets.prevent.push(k);
        }
        Ok(())
    }

    /// Adjust the pressure of outlet `patch` every iteration until the volume flow out through
    /// it is `volume_flow` (m³/s).
    pub fn set_outlet_target(&mut self, patch: &str, volume_flow: f64) -> Result<(), String> {
        let k = self.patch_index(patch)?;
        if !self.outlets.pressure_outlets.contains(&k) {
            return Err(format!("patch {patch} is not a pressure outlet"));
        }
        if !(volume_flow.is_finite() && volume_flow > 0.0) {
            return Err("the target flow must be above zero".into());
        }
        self.outlets.targets.retain(|t| t.patch != k);
        self.outlets.targets.push(Target { patch: k, flow: volume_flow });
        Ok(())
    }

    /// Name patch `patch` after the boundary `name` of the case in reports.
    pub fn name_outlet(&mut self, patch: &str, name: &str) {
        if let Ok(k) = self.patch_index(patch) {
            self.outlets.labels.retain(|l| l.0 != k);
            self.outlets.labels.push((k, name.to_string()));
        }
    }

    /// Whether any outlet control is in use.
    pub fn has_outlet_controls(&self) -> bool {
        !self.outlets.outflows.is_empty() || !self.outlets.prevent.is_empty() || !self.outlets.targets.is_empty()
    }

    fn patch_flux(&self, k: usize) -> (f64, f64, usize, usize, f64) {
        let (mut net, mut back, mut faces, mut reversed, mut area) = (0.0, 0.0, 0, 0, 0.0);
        for f in self.m.mesh.patches()[k].faces() {
            let q = self.flux[f];
            net += q;
            faces += 1;
            area += norm(self.m.mesh.face_areas()[f]);
            if q < 0.0 {
                back -= q;
                reversed += 1;
            }
        }
        (net, back, faces, reversed, area)
    }

    /// What every pressure outlet and flow-split outlet does with the current fluxes.
    pub fn outlet_reports(&self) -> Vec<OutletReport> {
        let ni = self.m.n_internal();
        let mut v = Vec::new();
        let ks = self.outlets.pressure_outlets.iter().map(|k| (*k, false)).chain(self.outlets.outflows.iter().map(|s| (s.patch, true)));
        for (k, outflow) in ks {
            let (net, back, faces, reversed, _) = self.patch_flux(k);
            let p = self.m.mesh.patches()[k].faces().map(|f| self.p.boundary[f - ni]).sum::<f64>() / faces.max(1) as f64;
            let target = self.outlets.targets.iter().find(|t| t.patch == k).map(|t| t.flow);
            let closed = if self.outlets.prevent.contains(&k) { self.m.mesh.patches()[k].faces().filter(|&f| self.flux[f] == 0.0).count() } else { 0 };
            v.push(OutletReport { patch: self.outlets.labels.iter().find(|l| l.0 == k).map_or_else(|| self.m.mesh.patches()[k].name.clone(), |l| l.1.clone()), volume_flow: net, backflow: back, faces, reversed_faces: reversed, closed_faces: closed, pressure: p, target, outflow });
        }
        v
    }

    /// The outlets' lines for the run log, in SI units (`rho`: the density, kg/m³): the flow
    /// and the share of every flow-split outlet; the flow and adjusted pressure of an outlet with
    /// a target; the faces the flow comes back in through (or that are closed to it).
    pub fn outlet_lines(&self, rho: f64) -> Vec<String> {
        let reports = self.outlet_reports();
        let split_total: f64 = reports.iter().filter(|r| r.outflow).map(|r| r.volume_flow).sum();
        let mut v = Vec::new();
        for r in &reports {
            let mdot = r.volume_flow * rho;
            if r.outflow {
                let share = if split_total.abs() > 0.0 { format!(", {:.1} % of the outflow", 100.0 * r.volume_flow / split_total) } else { String::new() };
                v.push(format!("Flow-split outlet {}: {} kg/s out{share}", r.patch, sig(mdot)));
                continue;
            }
            let mut line = String::new();
            if let Some(t) = r.target {
                line = format!(
                    "Outlet {}: {} kg/s out, target {} kg/s; its pressure was adjusted to {} Pa",
                    r.patch,
                    sig(mdot),
                    sig(t * rho),
                    sig(r.pressure * rho)
                );
            }
            if r.reversed_faces > 0 {
                let back = format!("the flow comes back in through {} of {} faces ({} kg/s); consider Prevent backflow, or move the outlet further from the wake", r.reversed_faces, r.faces, sig(r.backflow * rho));
                line = if line.is_empty() { format!("Outlet {}: {back}", r.patch) } else { format!("{line}; {back}") };
            } else if r.closed_faces > 0 {
                let closed = format!("{} of {} faces are closed to backflow", r.closed_faces, r.faces);
                line = if line.is_empty() { format!("Outlet {}: {closed}", r.patch) } else { format!("{line}; {closed}") };
            }
            if !line.is_empty() {
                v.push(line);
            }
        }
        v
    }

    /// Move the pressure of the outlets that have a target flow towards it: a relaxed
    /// proportional correction of the relative error, scaled with the dynamic pressure of the
    /// target flow (raising the pressure lets less out).
    pub(crate) fn adjust_outlet_targets(&mut self) {
        let ni = self.m.n_internal();
        for t in self.outlets.targets.clone() {
            let (net, _, _, _, area) = self.patch_flux(t.patch);
            if area <= 0.0 {
                continue;
            }
            let u = t.flow / area;
            let e = ((net - t.flow) / t.flow).clamp(-1.0, 1.0);
            let dp = TARGET_RELAX * e * u * u;
            for f in self.m.mesh.patches()[t.patch].faces() {
                self.p.boundary[f - ni] += dp;
            }
        }
    }

    /// Scale the boundary fluxes of the flow-split outlets (`flux`: the fluxes before the
    /// pressure equation) so that each takes its share of what comes in through the other
    /// boundaries.
    pub(crate) fn split_outflows(&self, flux: &mut [f64]) {
        let o = &self.outlets.outflows;
        if o.is_empty() {
            return;
        }
        let m = &self.m;
        let mut is_outflow = vec![false; m.mesh.patches().len()];
        for s in o {
            is_outflow[s.patch] = true;
        }
        // what comes in through everything else
        let mut inflow = 0.0;
        for (k, p) in m.mesh.patches().iter().enumerate() {
            if !is_outflow[k] {
                inflow -= p.faces().map(|f| flux[f]).sum::<f64>();
            }
        }
        let total: f64 = o.iter().map(|s| s.split).sum();
        for s in o {
            let want = inflow * s.split / total;
            let faces: Vec<usize> = m.mesh.patches()[s.patch].faces().collect();
            let have: f64 = faces.iter().map(|&f| flux[f]).sum();
            let area: f64 = faces.iter().map(|&f| norm(m.mesh.face_areas()[f])).sum();
            if have > 1e-12 * want.abs().max(1e-300) {
                // the flux profile is kept, only its size follows the split
                for &f in &faces {
                    flux[f] *= want / have;
                }
            } else {
                // no outflow to scale (the start, or a wake flowing in): spread it over the area
                for &f in &faces {
                    flux[f] = want * norm(m.mesh.face_areas()[f]) / area.max(1e-300);
                }
            }
        }
    }

    /// Close the faces of the outlets that prevent backflow where the flow would come in, from
    /// the pressure of the last iteration: their flux goes to zero. Returns the faces closed;
    /// the pressure equation leaves them out too (their coefficient is zero).
    pub(crate) fn close_backflow(&self, flux: &mut [f64], r_at: &[f64]) -> Vec<usize> {
        if self.outlets.prevent.is_empty() {
            return Vec::new();
        }
        let m = &self.m;
        let r_at_f = ops::interpolate(m, r_at);
        let r_at_f = match &self.density {
            Some(d) => d.on_faces(&r_at_f),
            None => r_at_f,
        };
        let g = grad::least_squares(m, &self.p);
        let corr = ops::laplacian_flux(m, &r_at_f, &self.p, Some(&g));
        let mut closed = Vec::new();
        for &k in &self.outlets.prevent {
            for f in m.mesh.patches()[k].faces() {
                if flux[f] - corr[f] < 0.0 {
                    flux[f] = 0.0;
                    closed.push(f);
                }
            }
        }
        closed
    }
}

#[cfg(test)]
mod tests {
    use crate::simple::{FlowBc, Settings, Simple};
    use crate::FvMesh;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PatchKind;

    /// A T-shaped channel: 2 m long and 0.2 m wide, the flow comes in at X−, leaves at the end
    /// (X+, "end") and through a side opening in the Y+ wall (1.5 < x < 2, "side").
    fn t_channel(bc_end: FlowBc, bc_side: FlowBc, speed: f64) -> Simple {
        let mesh = BlockMesh::new_2d(80, 8, [0.0, 0.0], [2.0, 0.2], 0.1)
            .shape(CellShape::Hex)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "end", PatchKind::Patch)
            .side(2, "floor", PatchKind::Wall)
            .side(3, "roof", PatchKind::Wall)
            .build()
            .unwrap()
            .split_patch("roof", "side", |x| x[0] > 1.5)
            .unwrap();
        let bcs = [("inlet", FlowBc::inlet(move |_| [speed, 0.0, 0.0])), ("end", bc_end), ("side", bc_side), ("floor", FlowBc::Wall([0.0; 3])), ("roof", FlowBc::Wall([0.0; 3]))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
        s.set_velocity(|_| [speed, 0.0, 0.0]);
        s
    }

    fn flow_of(s: &Simple, patch: &str) -> f64 {
        s.outlet_reports().into_iter().find(|r| r.patch == patch).unwrap().volume_flow
    }

    #[test]
    fn flow_split_outlets_share_the_inflow_as_the_splits_say() {
        // 0.2 m × 0.1 m inlet at 1 m/s: 0.02 m³/s
        for (end, side) in [(0.25, 0.75), (0.5, 0.5), (0.9, 0.1)] {
            let mut s = t_channel(FlowBc::Outflow(end), FlowBc::Outflow(side), 1.0);
            for _ in 0..300 {
                s.iterate();
            }
            let q = 0.02;
            let (a, b) = (flow_of(&s, "end"), flow_of(&s, "side"));
            assert!((a - end * q).abs() < 0.01 * q, "end {a} against {}", end * q);
            assert!((b - side * q).abs() < 0.01 * q, "side {b} against {}", side * q);
            let r = s.iterate();
            assert!(r.continuity < 1e-3, "continuity {}", r.continuity);
            assert!(s.outlet_reports().iter().all(|r| r.outflow));
        }
    }

    #[test]
    fn a_single_flow_split_outlet_takes_everything() {
        let mut s = t_channel(FlowBc::Outflow(1.0), FlowBc::Wall([0.0; 3]), 1.0);
        for _ in 0..200 {
            s.iterate();
        }
        assert!((flow_of(&s, "end") - 0.02).abs() < 2e-4);
    }

    #[test]
    fn an_outlet_reaches_its_target_flow() {
        // two pressure outlets at the same pressure: the target sets how the inflow divides
        let mut s = t_channel(FlowBc::Outlet(0.0), FlowBc::Outlet(0.0), 1.0);
        let natural = {
            let mut n = t_channel(FlowBc::Outlet(0.0), FlowBc::Outlet(0.0), 1.0);
            for _ in 0..300 {
                n.iterate();
            }
            flow_of(&n, "side")
        };
        let target = 0.02 * 0.6;
        assert!((natural - target).abs() > 0.1 * target, "the target must differ from what the pressure gives: {natural}");
        s.set_outlet_target("side", target).unwrap();
        for _ in 0..600 {
            s.iterate();
        }
        let b = flow_of(&s, "side");
        assert!((b - target).abs() < 0.03 * target, "side {b} against {target}");
        let rep = s.outlet_reports().into_iter().find(|r| r.patch == "side").unwrap();
        assert_eq!(rep.target, Some(target));
        assert!(rep.pressure.abs() > 1e-6, "the outlet pressure was adjusted: {}", rep.pressure);
        assert!(s.set_outlet_target("floor", 1.0).is_err());
    }

    #[test]
    fn preventing_backflow_closes_the_faces_the_flow_comes_in_through() {
        // the side opening is at a higher pressure than the channel: flow is pushed in through it
        let run = |prevent: bool| {
            let mut s = t_channel(FlowBc::Outlet(0.0), FlowBc::Outlet(0.02), 0.1);
            if prevent {
                s.prevent_backflow("side").unwrap();
            }
            for _ in 0..400 {
                s.iterate();
            }
            s.outlet_reports().into_iter().find(|r| r.patch == "side").unwrap()
        };
        let normal = run(false);
        assert!(normal.reversed_faces > 0 && normal.backflow > 0.0, "{normal:?}");
        let held = run(true);
        assert_eq!(held.reversed_faces, 0, "{held:?}");
        // what still leaves goes through faces that are open: nothing comes in
        assert!(held.backflow < 1e-9 && held.volume_flow >= 0.0 && held.volume_flow < normal.backflow, "{held:?}");
    }
}
