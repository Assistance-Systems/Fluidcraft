// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the outlets of the pressure-based solver do beyond a fixed pressure with zero-gradient
//! velocity:
//!
//! - flow-split outlets ([`super::FlowBc::Outflow`]): zero-gradient outflow whose face fluxes
//!   are set every iteration, so that each takes its share of everything that comes in
//!   through the other boundaries (the mass conservation correction of an outflow boundary). What
//!   comes back in through one was at rest outside;
//! - backflow prevention at pressure outlets: faces where the flow would come in are closed for
//!   that iteration. They are walls that the flow slides along: nothing passes them, and the pressure
//!   on them is that of the cells behind them, not the outlet's. They open again when the flow would go
//!   out against the outlet's pressure. (A domain that something flows into keeps an opening, unless a
//!   gas is followed in time: its pressure rises until the outlet opens);
//! - a target flow through a pressure outlet: its pressure is adjusted every iteration by a
//!   relaxed proportional correction of the flow's relative error, scaled with the dynamic
//!   pressure of the target flow;
//! - a report of what an outlet does: its flow, pressure and the faces the flow comes back in
//!   through.

use super::ways::Ways;
use super::Simple;
use crate::{ops, Bc, FvMesh, ScalarField};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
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
    /// The connected part of the mesh each cell is in, for the outlets that prevent backflow.
    parts: Vec<usize>,
    /// The faces closed now (those that the pressure has as [`ScalarField::shut`]), and the outlet's pressure outside
    /// each: the pressure's own value there is that of the cell behind the face.
    outside: Vec<(usize, f64)>,
    pub(crate) targets: Vec<Target>,
    /// The case's names of the outlets' boundaries, for the log (else the patch's name).
    pub(crate) labels: Vec<(usize, String)>,
}

/// An outlet face that is closed for an iteration.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Closed {
    pub face: usize,
    /// Its flux before the pressure equation.
    flux: f64,
    /// The flux it would have with the pressure of the last iteration (below zero: into the domain).
    through: f64,
}

impl OutletControls {
    /// Make walls of the faces `closed` for the pressure `p` too, and outlets again of those that were closed before.
    ///
    /// Up to 0.13.0 a closed face kept the outlet's pressure, which pushed the fluid in the cell behind it away from a
    /// face that lets nothing through: beside a closed outlet the velocity was wrong, and a gas was lost once the
    /// pressure outside was some tenths of a bar above that inside.
    pub(crate) fn close(&mut self, m: &FvMesh, p: &mut ScalarField, closed: &[Closed]) {
        if closed.is_empty() && self.outside.is_empty() {
            return;
        }
        let (ni, own) = (m.n_internal(), m.mesh.owner());
        let mut shut = vec![false; if closed.is_empty() { 0 } else { p.boundary.len() }];
        for c in closed {
            shut[c.face - ni] = true;
        }
        let mut outside = Vec::with_capacity(closed.len());
        for &(f, given) in &self.outside {
            if shut.get(f - ni) == Some(&true) {
                outside.push((f, given));
            } else {
                p.boundary[f - ni] = given;
            }
        }
        for c in closed.iter().filter(|c| p.shut.get(c.face - ni) != Some(&true)) {
            outside.push((c.face, p.boundary[c.face - ni]));
            p.boundary[c.face - ni] = p.cells[own[c.face]];
        }
        (self.outside, p.shut) = (outside, shut);
    }

    /// Give the closed face `f` the pressure `given` outside. Returns whether it is closed: an open one has the
    /// outlet's pressure itself.
    pub(super) fn set_outside(&mut self, f: usize, given: f64) -> bool {
        let closed = self.outside.iter_mut().find(|o| o.0 == f);
        closed.map(|o| o.1 = given).is_some()
    }

    /// The pressure `p` with the outlets' own on their closed faces too, as if all were open.
    fn all_open(&self, m: &FvMesh, p: &ScalarField) -> ScalarField {
        let mut p = p.clone();
        p.shut.clear();
        for &(f, given) in &self.outside {
            p.boundary[f - m.n_internal()] = given;
        }
        p
    }

    /// Write which faces are closed, for a run that goes on another day.
    pub(crate) fn save(&self, w: &mut Writer) {
        if !self.outside.is_empty() {
            w.u64s("outlets.closed", &self.outside.iter().map(|(f, _)| *f as u64).collect::<Vec<u64>>());
            w.f64s("outlets.outside", &self.outside.iter().map(|(_, p)| *p).collect::<Vec<f64>>());
        }
    }

    /// Read what [`OutletControls::save`] wrote (a file from before it has the outlets' pressure on every face).
    pub(crate) fn load(&mut self, m: &FvMesh, p: &mut ScalarField, r: &Reader) -> Result<(), CheckpointError> {
        self.outside.clear();
        p.shut.clear();
        if r.has("outlets.closed") {
            let ni = m.n_internal();
            p.shut = vec![false; p.boundary.len()];
            for (f, given) in r.u64s("outlets.closed")?.into_iter().zip(r.f64s("outlets.outside")?) {
                let f = f as usize;
                *f.checked_sub(ni).and_then(|b| p.shut.get_mut(b)).ok_or_else(|| CheckpointError::Mismatch("a closed outlet face is not on the boundary of the mesh".into()))? =
                    true;
                self.outside.push((f, given));
            }
        }
        Ok(())
    }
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
    /// Whether it prevents backflow.
    pub prevents: bool,
    /// Faces closed to backflow (outlets that prevent it).
    pub closed_faces: usize,
    /// Mean pressure outside the outlet, m²/s² (kinematic).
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
        self.outlets.parts = crate::mixing::case::connected_parts(&self.m.mesh);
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
        let mut v = Vec::new();
        let ks = self.outlets.pressure_outlets.iter().map(|k| (*k, false)).chain(self.outlets.outflows.iter().map(|s| (s.patch, true)));
        for (k, outflow) in ks {
            let (net, back, faces, reversed, _) = self.patch_flux(k);
            let p = self.pressure_outside(k);
            let target = self.outlets.targets.iter().find(|t| t.patch == k).map(|t| t.flow);
            let prevents = self.outlets.prevent.contains(&k);
            let closed = self.outlets.outside.iter().filter(|(f, _)| self.m.face_patch[f - self.m.n_internal()] == k).count();
            v.push(OutletReport {
                patch: self.outlets.labels.iter().find(|l| l.0 == k).map_or_else(|| self.m.mesh.patches()[k].name.clone(), |l| l.1.clone()),
                volume_flow: net,
                backflow: back,
                faces,
                reversed_faces: reversed,
                prevents,
                closed_faces: closed,
                pressure: p,
                target,
                outflow,
            });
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
                let what_now = if r.prevents {
                    "nothing else lets fluid in or out, so its faces are not all closed"
                } else {
                    "consider Prevent backflow, or move the outlet further from the wake"
                };
                let back = format!("the flow comes back in through {} of {} faces ({} kg/s); {what_now}", r.reversed_faces, r.faces, sig(r.backflow * rho));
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
            if let Some(o) = self.openings.iter_mut().find(|o| o.patch == t.patch) {
                o.pressure += dp;
            }
            for f in self.m.mesh.patches()[t.patch].faces().filter(|f| self.p.shut.get(f - ni) != Some(&true)) {
                self.p.boundary[f - ni] += dp;
            }
            // (a closed face has the pressure of the cell behind it)
            for (_, outside) in self.outlets.outside.iter_mut().filter(|(f, _)| self.m.face_patch[f - ni] == t.patch) {
                *outside += dp;
            }
        }
    }

    /// Give each flow-split outlet its share of what has to leave, in `flux`, the volume fluxes before the pressure equation. `leaves` is
    /// the right side of that equation: how much more goes out of every cell than comes in, of the mass where the density varies and of
    /// the volume where it does not, with what the cells store and what is put into them. All of a connected part of the mesh together
    /// must come to nothing, as the pressure cannot help where every flow through the sides is given.
    ///
    /// The fluid goes on through the outlet as it goes in the cells behind it, all of it faster or slower by the same speed. This is what
    /// another pressure outside does to an outlet. (Its fluxes were made as many times larger until 2026-12-30, those that come back in
    /// too. And as much volume as came in had to leave, also where the fluid gets lighter on its way: in a duct that warmed air
    /// by 200 K, 57 % of the mass vanished in one cell, and the pressure rose for as long as the run went on.)
    pub(crate) fn split_outflows(&self, flux: &mut [f64], leaves: impl Fn(&[f64]) -> Vec<f64>) {
        let splits = &self.outlets.outflows;
        if splits.is_empty() {
            return;
        }
        let (m, parts) = (&self.m, self.m.parts());
        // the mass that a volume takes along through face `f`
        let mass = |f: usize| self.density.as_ref().map_or(1.0, |d| d.mass_through(f));
        let part = |f: usize| parts[m.mesh.owner()[f]];
        let n = parts.iter().max().map_or(0, |p| p + 1);
        // what goes out through the split outlets of every part of the mesh, once the rest of the balance is taken from it, and their shares
        let mut out = vec![0.0f64; n];
        leaves(flux).iter().zip(parts).for_each(|(l, p)| out[*p] -= l);
        let mut shares = vec![0.0f64; n];
        let sums: Vec<Vec<[f64; 2]>> = splits
            .iter()
            .map(|s| {
                let mut sums = vec![[0.0f64; 2]; n];
                for f in m.mesh.patches()[s.patch].faces() {
                    let sum = &mut sums[part(f)];
                    *sum = [sum[0] + mass(f) * flux[f], sum[1] + mass(f) * norm(m.mesh.face_areas()[f])];
                }
                for (p, [goes, room]) in sums.iter().enumerate().filter(|(_, s)| s[1] > 0.0) {
                    out[p] += goes;
                    shares[p] += if *room > 0.0 { s.split } else { 0.0 };
                }
                sums
            })
            .collect();
        for (s, sums) in splits.iter().zip(&sums) {
            for f in m.mesh.patches()[s.patch].faces() {
                let (p, [goes, room]) = (part(f), sums[part(f)]);
                flux[f] += (out[p] * s.split / shares[p] - goes) / room * norm(m.mesh.face_areas()[f]);
            }
        }
    }

    /// Close the faces of the outlets that prevent backflow where the flow would come in, from
    /// the pressure of the last iteration and the outlet's own: their flux goes to zero. Returns the
    /// faces closed ([`OutletControls::close`] makes walls of them for the pressure too). `flux`: the
    /// volume fluxes before the pressure equation, whose coefficient `r_at_f` is, without a density. `ways`: the forces that the pressure
    /// holds up, whose push is in those fluxes.
    pub(crate) fn close_backflow(&self, flux: &mut [f64], r_at_f: &[f64], ways: Option<&Ways>) -> Vec<Closed> {
        if self.outlets.prevent.is_empty() {
            return Vec::new();
        }
        let m = &self.m;
        let p = self.outlets.all_open(m, &self.p);
        let corr = ops::laplacian_flux(m, r_at_f, &p, Some(&self.pressure_slopes(&p, ways)));
        let mut closed = Vec::new();
        for &k in &self.outlets.prevent {
            for f in m.mesh.patches()[k].faces() {
                let through = flux[f] - corr[f];
                if through < 0.0 {
                    closed.push(Closed { face: f, flux: flux[f], through });
                    flux[f] = 0.0;
                }
            }
        }
        closed
    }

    /// Open faces of `closed` again where they are all the openings that a connected part of the mesh has. What flows
    /// into such a part (`source`: what leaves each cell before the pressure acts) has no way out, and its pressure
    /// equation no solution: the run was lost in a few iterations. All its faces open then, and once the flow goes out,
    /// those it still comes in through close as before. Where nothing flows in, one face opens: nothing passes it, and
    /// it holds the level of the part's pressure. Returns whether any face opened.
    pub(crate) fn leave_a_way_out(&self, closed: &mut Vec<Closed>, flux: &mut [f64], source: &[f64]) -> bool {
        // cells that take their pressure from another mesh hold its level, and a gas in time takes what flows in: its
        // pressure rises until the outlet opens
        let fills = self.transient.is_some() && self.density.as_ref().is_some_and(|d| d.compressible.is_some());
        if closed.is_empty() || self.constraint.is_some() || fills {
            return false;
        }
        let (m, parts) = (&self.m, &self.outlets.parts);
        let n = parts.iter().max().map_or(0, |p| p + 1);
        let mut shut = vec![false; m.mesh.n_faces()];
        let mut is_open = vec![true; n];
        for c in closed.iter() {
            shut[c.face] = true;
            is_open[parts[m.mesh.owner()[c.face]]] = false;
        }
        for (p, _) in m.mesh.patches().iter().zip(&self.p.bcs).filter(|(_, bc)| **bc == Bc::Fixed) {
            for f in p.faces().filter(|f| !shut[*f]) {
                is_open[parts[m.mesh.owner()[f]]] = true;
            }
        }
        if is_open.iter().all(|o| *o) {
            return false;
        }
        let (mut net, mut size) = (vec![0.0; n], vec![0.0; n]);
        for (s, p) in source.iter().zip(parts) {
            net[*p] += s;
            size[*p] += s.abs();
        }
        let part = |c: &Closed| parts[m.mesh.owner()[c.face]];
        // the face the flow is nearest to going out through
        let mut best: Vec<Option<Closed>> = vec![None; n];
        for c in closed.iter() {
            let b = &mut best[part(c)];
            if b.is_none_or(|b| c.through > b.through) {
                *b = Some(*c);
            }
        }
        closed.retain(|c| {
            let p = part(c);
            let opens = !is_open[p] && (net[p].abs() > 1e-9 * size[p] || best[p].is_some_and(|b| b.face == c.face));
            if opens {
                flux[c.face] = c.flux;
            }
            !opens
        });
        true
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

    /// The flow starts backwards, so it would come in through every face of the only outlet. Something has to let the
    /// inlet's flow out all the same: the run was lost after three iterations.
    #[test]
    fn the_only_outlet_is_never_closed_while_something_flows_in() {
        let run = |prevent: bool| {
            let mut s = t_channel(FlowBc::Outlet(0.0), FlowBc::Wall([0.0; 3]), 1.0);
            s.set_velocity(|_| [-1.0, 0.0, 0.0]);
            if prevent {
                s.prevent_backflow("end").unwrap();
            }
            let fastest = (0..400)
                .map(|_| {
                    s.iterate();
                    s.u[0].cells.iter().fold(0.0f64, |a, u| a.max(u.abs()))
                })
                .fold(0.0, f64::max);
            (s, fastest)
        };
        let ((plain, _), (held, fastest)) = (run(false), run(true));
        assert!(fastest < 5.0, "the fastest it ever was: {fastest} m/s");
        let (a, b) = (flow_of(&plain, "end"), flow_of(&held, "end"));
        assert!((a - 0.02).abs() < 1e-6 && (b - 0.02).abs() < 1e-6, "{a} and {b} m³/s go out of the 0.02 that come in");
        let far = plain.u[0].cells.iter().zip(&held.u[0].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(far < 1e-3, "the same flow with and without: {far} m/s apart");
        let r = held.outlet_reports().into_iter().find(|r| r.patch == "end").unwrap();
        assert!(r.prevents && r.closed_faces == 0 && r.reversed_faces == 0, "{r:?}");
    }

    /// A box whose lid slides, with an opening in its floor that lets nothing in: nothing goes out either, and the
    /// pressure keeps the opening's level.
    #[test]
    fn an_opening_of_a_box_that_nothing_flows_into_holds_its_pressure() {
        let mesh = BlockMesh::new_2d(20, 20, [0.0, 0.0], [1.0, 1.0], 0.1)
            .side(0, "left", PatchKind::Wall)
            .side(1, "right", PatchKind::Wall)
            .side(2, "floor", PatchKind::Wall)
            .side(3, "lid", PatchKind::Wall)
            .build()
            .unwrap()
            .split_patch("floor", "drain", |x| x[0] > 0.7)
            .unwrap();
        let still = || FlowBc::Wall([0.0; 3]);
        let bcs = [("left", still()), ("right", still()), ("floor", still()), ("lid", FlowBc::Wall([1.0, 0.0, 0.0])), ("drain", FlowBc::Outlet(3.0))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
        s.prevent_backflow("drain").unwrap();
        for _ in 0..600 {
            s.iterate();
        }
        let r = s.outlet_reports().into_iter().find(|r| r.patch == "drain").unwrap();
        assert!(r.volume_flow.abs() < 1e-12 && r.backflow < 1e-12, "{r:?}");
        let (lo, hi) = s.p.cells.iter().fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(*p), b.max(*p)));
        assert!(lo > 1.0 && hi < 5.0, "the pressure is that of the opening, 3, give or take the flow's: {lo} to {hi}");
        assert!(s.iterate().continuity < 1e-6);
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
