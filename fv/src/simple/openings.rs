// SPDX-License-Identifier: AGPL-3.0-or-later
//! Openings with a given pressure: pressure outlets and total-pressure inlets.
//!
//! What goes out through an opening finds the given pressure there. What comes in was at rest outside, at that pressure, and
//! has got its speed on the way to the opening, so there the pressure is lower by what the speed took (Bernoulli):
//! p = p0 − ½ ρ u². It brings the momentum of its own way in, along the direction given or else straight through the face,
//! whatever the fluid does that goes past inside. This is the directional do-nothing condition (Bruneau and Fabrie 1994, Int. J.
//! Numer. Meth. Fluids 19, 693–705; Braack and Mucha 2014, J. Comput. Math. 32, 507–521).
//!
//! Up to 0.14.0 what came in had the velocity of the fluid inside. A jet that blew along a total-pressure inlet then lowered the
//! pressure there with its own speed, drew in fluid that was as fast, and ran away. An outlet kept its pressure where the fluid
//! came back in: between openings at 10 and 0 Pa the air in a duct went faster in every iteration, 30 m/s after 1500 of them, where
//! all that pressure makes 4.1, and warm air that rose through a chimney drew in ever more.

use super::Simple;
use crate::V3;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_mesh::geom::{dot, norm};

/// Under-relaxation of the pressure on the faces of an opening that fluid comes in through.
pub const TOTAL_PRESSURE_RELAX: f64 = 0.3;

/// A direction given to a total-pressure inlet counts on the faces that it enters by at least this share of its length. On the
/// others the fluid comes in straight.
const SLANTED_INFLOW: f64 = 0.1;

/// An opening with a given pressure.
#[derive(Clone, Debug)]
pub(crate) struct Opening {
    pub patch: usize,
    /// The pressure outside over the density, m²/s².
    pub pressure: f64,
    /// The same on every face of the patch, where it changes from one to the other; else empty.
    pub on_faces: Vec<f64>,
    /// The direction in which the fluid comes in, a unit vector. None: straight through each face.
    pub direction: Option<V3>,
    /// Others write the pressure on its faces ([`Simple::leave_pressure_on`]).
    pub held: bool,
}

impl Opening {
    pub fn new(patch: usize, pressure: f64) -> Opening {
        Opening { patch, pressure, on_faces: Vec::new(), direction: None, held: false }
    }
}

impl Simple {
    /// Whether what comes in through opening `o` takes the pressure outside for its total pressure. An outlet that lets nothing
    /// in is closed there instead.
    fn breathes(&self, o: &Opening) -> bool {
        !o.held && !self.outlets.prevent.contains(&o.patch)
    }

    /// Leave the pressure on the outlets `patches` to who writes it on their faces. A mixing plane does, on the side that the flow
    /// leaves by: it has the pressures of the bands behind the plane, and what comes back there comes from the next row of blades with the
    /// swirl it has, not from still surroundings ([`crate::mixing`]).
    pub(crate) fn leave_pressure_on(&mut self, patches: &[String]) {
        let named = self.m.mesh.patches();
        for o in &mut self.openings {
            o.held |= patches.contains(&named[o.patch].name);
        }
    }

    /// Whether the flow itself decides which way it goes through patch `k`: an outlet or a total-pressure inlet.
    pub(crate) fn goes_both_ways(&self, k: usize) -> bool {
        self.openings.iter().any(|o| o.patch == k) || self.outlets.outflows.iter().any(|o| o.patch == k)
    }

    /// The faces of opening `o` with the pressure outside.
    fn faces_of<'a>(&'a self, o: &'a Opening) -> impl Iterator<Item = (usize, f64)> + 'a {
        self.m.mesh.patches()[o.patch].faces().enumerate().map(|(i, f)| (f, o.on_faces.get(i).copied().unwrap_or(o.pressure)))
    }

    /// The faces of the openings that fluid may come in through, with the pressure outside, for the solver on the graphics card.
    #[cfg(feature = "gpu")]
    pub(crate) fn breathing_faces(&self) -> Vec<(usize, f64)> {
        self.openings.iter().filter(|o| self.breathes(o)).flat_map(|o| self.faces_of(o)).collect()
    }

    /// Start the pressure at that of the openings: their mean by area, in each part of the mesh. What all of them have in common
    /// moves nothing, but the first iterations could not know that from cells at zero: a duct of tetrahedra with 5000 Pa at its outlet
    /// had air coming back in there, and took 50 iterations more than one with 0 Pa.
    pub fn start_at_the_openings(&mut self) {
        let n = self.m.parts().iter().max().map_or(0, |p| p + 1);
        let mut sums = vec![(0.0f64, 0.0f64); n];
        for (f, p) in self.openings.iter().filter(|o| !o.held).flat_map(|o| self.faces_of(o)) {
            let (area, s) = (norm(self.m.mesh.face_areas()[f]), &mut sums[self.m.parts()[self.m.mesh.owner()[f]]]);
            *s = (s.0 + area * p, s.1 + area);
        }
        for (p, k) in self.p.cells.iter_mut().zip(self.m.parts()) {
            if sums[*k].1 > 0.0 {
                *p = sums[*k].0 / sums[*k].1;
            }
        }
        self.p.update_boundary(&self.m, None);
    }

    /// The faces of the openings with the pressure outside, where only that moves the fluid at the start: a draught between
    /// openings whose pressures differ. None where something else does, and where they are the same.
    pub(super) fn draught(&self) -> Option<Vec<(usize, f64)>> {
        if self.flux.iter().any(|f| *f != 0.0) {
            return None;
        }
        let outside: Vec<(usize, f64)> = self.openings.iter().filter(|o| !o.held).flat_map(|o| self.faces_of(o)).collect();
        let (lo, hi) = outside.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x.1), hi.max(x.1)));
        (hi > lo).then_some(outside)
    }

    /// Give the potential flow between the openings (`outside`: [`Simple::draught`]), which has the right ways but not yet any
    /// speed, the one that the pressures make of it: what they do to the fluid on its way in and out is the energy that it leaves
    /// with (Bernoulli). The pressure in the cells is what the speed leaves there of that outside. A run from rest got to hundreds
    /// of metres a second in its first iteration, as nothing flows through the cells yet that would hold the fluid back.
    pub(super) fn draw(&mut self, outside: &[(usize, f64)]) {
        let (ni, areas) = (self.m.n_internal(), self.m.mesh.face_areas());
        let part_of = |f: usize| self.m.parts()[self.m.mesh.owner()[f]];
        let n = self.m.parts().iter().max().map_or(0, |p| p + 1);
        let (mut work, mut energy, mut comes_in, mut brings) = (vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n]);
        for &(f, p) in outside {
            let (k, q) = (part_of(f), self.flux[f]);
            work[k] -= q * p;
            if q > 0.0 {
                energy[k] += q * self.taken(f - ni, [q / norm(areas[f]), 0.0, 0.0]);
            } else {
                comes_in[k] -= q;
                brings[k] -= q * p;
            }
        }
        let by: Vec<f64> = work.iter().zip(&energy).map(|(w, e)| if *w > 0.0 && *e > 0.0 { (w / e).sqrt() } else { 0.0 }).collect();
        let head: Vec<f64> = brings.iter().zip(&comes_in).map(|(b, q)| if *q > 0.0 { b / q } else { 0.0 }).collect();
        let faces: Vec<f64> = (0..self.m.mesh.n_faces()).map(|f| by[part_of(f)]).collect();
        self.flux.iter_mut().zip(&faces).for_each(|(q, by)| *q *= by);
        for c in 0..self.m.n_cells() {
            let k = self.m.parts()[c];
            self.u.iter_mut().for_each(|u| u.cells[c] *= by[k]);
            let u: V3 = std::array::from_fn(|i| self.u[i].cells[c]);
            self.p.cells[c] = head[k] - 0.5 * self.density.as_ref().map_or(1.0, |d| d.cells[c]) * dot(u, u);
        }
        self.p.update_boundary(&self.m, None);
        for &(f, p) in outside {
            let u = (-self.flux[f] / norm(self.m.mesh.face_areas()[f])).max(0.0);
            self.p.boundary[f - ni] = p - self.taken(f - ni, [u, 0.0, 0.0]);
        }
    }

    /// The velocity of what comes in through face `f` of opening `o`. None where the fluid goes out.
    fn inflow(&self, o: &Opening, f: usize) -> Option<V3> {
        let s = self.m.mesh.face_areas()[f];
        let area = norm(s);
        let speed = -self.flux[f] / area;
        if speed.is_nan() || speed <= 0.0 {
            return None;
        }
        let into = s.map(|s| -s / area);
        let (e, along) = o.direction.map(|e| (e, dot(e, into))).filter(|x| x.1 > SLANTED_INFLOW).unwrap_or((into, 1.0));
        Some(e.map(|e| e * speed / along))
    }

    /// What the speed `u` of the fluid that comes in through boundary face `b` (index face − internal faces) has taken of its
    /// pressure, over the reference density.
    fn taken(&self, b: usize, u: V3) -> f64 {
        0.5 * self.density.as_ref().map_or(1.0, |d| d.boundary[b]) * dot(u, u)
    }

    /// Set the pressure on the faces of the openings by what comes in through them, under-relaxed. Returns the faces of the openings and
    /// of the flow-split outlets that the fluid comes in through, with the velocity that it brings.
    pub(super) fn breathe(&mut self) -> Vec<(usize, V3)> {
        let ni = self.m.n_internal();
        let mut inflows = Vec::new();
        let openings = std::mem::take(&mut self.openings);
        for o in &openings {
            if !self.breathes(o) {
                continue;
            }
            for (i, f) in self.m.mesh.patches()[o.patch].faces().enumerate() {
                let outside = o.on_faces.get(i).copied().unwrap_or(o.pressure);
                let u = self.inflow(o, f);
                let taken = u.map_or(0.0, |u| self.taken(f - ni, u));
                inflows.extend(u.map(|u| (f, u)));
                let p = &mut self.p.boundary[f - ni];
                *p += TOTAL_PRESSURE_RELAX * (outside - taken - *p);
            }
        }
        self.openings = openings;
        // Nothing says what the pressure is outside an outlet that takes a share of the flow. What comes back in there was at rest too, and has
        // to get its speed inside
        for s in &self.outlets.outflows {
            inflows.extend(self.m.mesh.patches()[s.patch].faces().filter(|f| self.flux[*f] < 0.0).map(|f| (f, [0.0; 3])));
        }
        inflows
    }

    /// Let the fluid come in through opening `patch` along `direction`, not straight through its faces.
    pub fn set_inflow_direction(&mut self, patch: &str, direction: V3) -> Result<(), String> {
        let k = self.opening(patch)?;
        let l = norm(direction);
        if !(l.is_finite() && l > 0.0) {
            return Err(format!("the direction of what comes in through {patch} is not one: {direction:?}"));
        }
        self.openings[k].direction = Some(direction.map(|d| d / l));
        Ok(())
    }

    /// The place of the opening `patch` in the list.
    fn opening(&self, patch: &str) -> Result<usize, String> {
        let k = self.m.mesh.patches().iter().position(|p| p.name == patch).ok_or_else(|| format!("no patch {patch}"))?;
        self.openings.iter().position(|o| o.patch == k).ok_or_else(|| format!("patch {patch} has no given pressure"))
    }

    /// The kinematic pressure (over the density) at each face of outlet patch `patch`, or the total
    /// pressure at each face of a total-pressure one: `f(x)` at the face centre, in place of the one
    /// number the patch was built with.
    pub fn set_pressure(&mut self, patch: &str, f: impl Fn(V3) -> f64) -> Result<(), String> {
        let k = self.opening(patch)?;
        let ni = self.m.n_internal();
        let faces = self.m.mesh.patches()[self.openings[k].patch].faces();
        let on_faces: Vec<f64> = faces.clone().map(|fi| f(self.m.mesh.face_centres()[fi])).collect();
        for (fi, &outside) in faces.zip(&on_faces) {
            if self.outlets.set_outside(fi, outside) {
                continue;
            }
            let o = &self.openings[k];
            let taken = self.inflow(o, fi).filter(|_| self.breathes(o)).map_or(0.0, |u| self.taken(fi - ni, u));
            self.p.boundary[fi - ni] = outside - taken;
        }
        self.openings[k].on_faces = on_faces;
        Ok(())
    }

    /// The mean pressure outside patch `k` (that inside, of a patch without a given pressure).
    pub(super) fn pressure_outside(&self, k: usize) -> f64 {
        let faces = self.m.mesh.patches()[k].faces();
        let n = faces.len().max(1) as f64;
        match self.openings.iter().find(|o| o.patch == k && !o.held) {
            Some(o) if o.on_faces.is_empty() => o.pressure,
            Some(o) => o.on_faces.iter().sum::<f64>() / n,
            None => faces.map(|f| self.p.boundary[f - self.m.n_internal()]).sum::<f64>() / n,
        }
    }

    /// Write the pressures that the outlets with a target flow have come to, for a run that goes on another day.
    pub(crate) fn save_openings(&self, w: &mut Writer) {
        let at: Vec<f64> = self.outlets.targets.iter().map(|t| self.pressure_outside(t.patch)).collect();
        if !at.is_empty() {
            w.f64s("outlets.target_pressures", &at);
        }
    }

    /// Read what [`Simple::save_openings`] wrote, after the pressure. A file from before it has them on the faces that the fluid
    /// goes out through, which have the most of the patch.
    pub(crate) fn load_openings(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        let ni = self.m.n_internal();
        let saved = if r.has("outlets.target_pressures") { r.f64s("outlets.target_pressures")? } else { Vec::new() };
        for (i, t) in self.outlets.targets.iter().enumerate() {
            let most = || self.m.mesh.patches()[t.patch].faces().map(|f| self.p.boundary[f - ni]).fold(f64::NEG_INFINITY, f64::max);
            let at = saved.get(i).copied().unwrap_or_else(most);
            if let Some(o) = self.openings.iter_mut().find(|o| o.patch == t.patch) {
                o.pressure = at;
            }
        }
        Ok(())
    }
}
