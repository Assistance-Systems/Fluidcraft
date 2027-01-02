// SPDX-License-Identifier: AGPL-3.0-or-later
//! Conjugate heat transfer: heat conduction in solids, coupled to the fluid's energy equation
//! through the walls they share.
//!
//! * [`solid`]   – conduction in a solid on its own mesh ([`SolidRegion`])
//! * [`mapping`] – overlap areas between the fluid's wall faces and a solid's boundary faces,
//!   which need not match ([`mapping::Overlap`])
//! * [`contact`] – solids that touch each other: where, and the solve of them together
//!   ([`contact::Contact`])
//! * [`case`]    – the solids of a case ([`fluidcraft_case::solid`]) built for a fluid run
//!
//! **Coupling.** Each fluid–solid face pair (fluid face i, solid face j, overlap area A_ij)
//! carries the heat
//!
//! ```text
//! Q_ij = U_ij A_ij (T_s,j − T_f,i),     1/U_ij = 1/h_f,i + 1/h_s,j
//! ```
//!
//! from the solid's wall cell temperature T_s,j to the fluid's T_f,i (each extrapolated to the
//! point under the face centre), through the two half cells in series: h_s = k_n/d_n on the
//! solid side, h_f = ρ c_p Γ_w/d_n on the fluid side, where Γ_w is the fluid's wall diffusivity,
//! the molecular one where the viscous sublayer is resolved and the one of the thermal law of
//! the wall (Kader 1981) on coarser meshes ([`crate::scalar`]), so the fluid keeps its wall law.
//! This is the series-resistance (harmonic mean) interface conductance of Patankar (1980,
//! *Numerical Heat Transfer and Fluid Flow*, §4.2-3), which makes a piecewise-linear profile
//! through two materials exact.
//!
//! In a steady run the fluid's temperature and the solids' are solved as one system ([`joined`]).
//!
//! In a run in time they take turns. Inside every outer iteration the fluid is solved first, with
//! the interface temperatures on its walls; then each solid, with the fluid as a convective
//! environment (the conductance U and the temperature T_f of the fluid's wall cells, implicit in
//! the solid's own temperature); then the wall temperature each fluid face sees is set from the
//! heat its pairs carry,
//! T_w,i = T_f,i + Σ_j Q_ij / (h_f,i A_i). Both sides thus see the other through a Robin
//! (mixed) condition with the physical conductance, which is the stable choice of the
//! partitioned schemes analysed by Giles (1997, Int. J. Numer. Meth. Fluids 25, 421–436) and
//! Verstraete & Scholl (2016, Int. J. Heat Mass Transfer 101, 852–869): a pure flux or
//! temperature hand-over can diverge when the conductances of the two sides differ, while a
//! Robin condition with the neighbour's conductance does not. Each pair's heat leaves one side
//! and enters the other with the same number, so the heat balance closes to round-off once
//! the iteration has converged, whatever the face sizes on either side.
//!
//! **Thin walls** (shell conduction) sit on fluid wall faces: each face has a wall temperature
//! in the middle of the wall's thickness t, linked to the fluid through 1/(1/h_f + t/(2k)) and
//! to the outside condition through the other half of the wall, with the heat it stores
//! (ρ c_p t per unit area) and makes (q''' t). Heat goes through the wall, not along it.

pub mod case;
pub mod contact;
pub(crate) mod joined;
pub mod mapping;
pub mod solid;

pub use contact::Contact;
pub use solid::{SolidBc, SolidRegion};

use crate::ops::{ddt_coefficients, TimeScheme};
use crate::simple::Simple;
use crate::{field::ScalarField, grad, FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_mesh::geom::{dot, norm, scale, sub};
use mapping::{Overlap, Polygon, Reach, Side};

/// One fluid–solid interface: the fluid's wall faces and a solid's boundary faces on one surface.
#[derive(Clone, Debug)]
pub struct Interface {
    /// The surface it is on ("Block/surface").
    pub name: String,
    /// Index of the solid in [`Cht::solids`].
    pub solid: usize,
    /// Faces of the fluid mesh and of the solid's mesh.
    pub fluid_faces: Vec<usize>,
    pub solid_faces: Vec<usize>,
    /// Overlap of fluid faces (side A) and solid faces (side B).
    pub overlap: Overlap,
    /// Fluid side of each fluid face this iteration: wall cell temperature (K) and conductance
    /// (W/(m²·K)).
    fluid_t: Vec<f64>,
    fluid_h: Vec<f64>,
    /// Heat each pair carries from the solid into the fluid, W.
    flows: Vec<f64>,
}

impl Interface {
    /// Heat from the solid into the fluid through this interface, W.
    pub fn heat_flow(&self) -> f64 {
        self.flows.iter().sum()
    }

    /// Heat into the fluid through each fluid face, W.
    pub fn fluid_face_heat(&self) -> Vec<f64> {
        let mut q = vec![0.0; self.fluid_faces.len()];
        for (&(i, _, _), f) in self.overlap.pairs.iter().zip(&self.flows) {
            q[i] += f;
        }
        q
    }
}

/// A thin wall on fluid wall faces (no mesh of its own).
#[derive(Clone, Debug)]
pub struct ThinWall {
    pub name: String,
    /// Boundary faces of the fluid mesh it covers.
    pub faces: Vec<usize>,
    /// m
    pub thickness: f64,
    /// W/(m·K)
    pub conductivity: f64,
    /// J/(m³·K)
    pub rho_cp: f64,
    /// W/m³
    pub source: f64,
    /// The condition on its other side (an interface counts as adiabatic).
    pub outside: SolidBc,
    /// Temperature in the middle of the wall at each face, K.
    pub t: Vec<f64>,
    /// Area of each face, m².
    pub areas: Vec<f64>,
    old: Option<Vec<f64>>,
    old_old: Option<Vec<f64>>,
    fluid_t: Vec<f64>,
    fluid_h: Vec<f64>,
    /// Heat flux into the fluid through each face, W/m².
    flux: Vec<f64>,
}

impl ThinWall {
    /// Heat from the wall into the fluid, W.
    pub fn heat_flow(&self) -> f64 {
        self.flux.iter().zip(&self.areas).map(|(q, a)| q * a).sum()
    }

    /// Heat flux into the fluid through each face, W/m².
    pub fn flux(&self) -> &[f64] {
        &self.flux
    }

    /// Heat flux of each face into the fluid, W/m², from its current temperatures.
    fn update_flux(&mut self) {
        let half = 2.0 * self.conductivity / self.thickness;
        self.flux = (0..self.faces.len())
            .map(|i| {
                let hf = self.fluid_h[i];
                let gf = if hf > 0.0 {
                    1.0 / (1.0 / hf + 1.0 / half)
                } else {
                    0.0
                };
                gf * (self.t[i] - self.fluid_t[i])
            })
            .collect();
    }

    /// Conductance (W/(m²·K)) and temperature of the outside, and heat flux into the wall from
    /// it (W/m²).
    fn outside(&self) -> (f64, f64, f64) {
        let half = 2.0 * self.conductivity / self.thickness;
        match self.outside {
            SolidBc::Temperature(v) => (half, v, 0.0),
            SolidBc::Convection { h, ambient } => {
                (solid::convection_conductance(h, half), ambient, 0.0)
            }
            SolidBc::HeatFlux(q) => (0.0, 0.0, q),
            SolidBc::Adiabatic | SolidBc::Interface => (0.0, 0.0, 0.0),
        }
    }
}

/// The solids of a run and their coupling to the fluid.
pub struct Cht {
    pub solids: Vec<SolidRegion>,
    pub interfaces: Vec<Interface>,
    /// Where the solids touch each other ([`Cht::connect`]).
    pub contacts: Vec<Contact>,
    /// The solids that pass heat to each other, solved together.
    groups: Vec<contact::Group>,
    pub thin_walls: Vec<ThinWall>,
    /// ρ c_p of the fluid, J/(m³·K): the fluid's kinematic heat fluxes times this are W/m².
    pub rho_cp: f64,
    /// Index of the fluid's temperature among its scalars.
    pub scalar: usize,
    /// Whether the fluid is inside the parts, so that each of their walls has a side the fluid does
    /// not reach, and ends ([`Cht::connect`]).
    pub fluid_inside: bool,
    time: Option<(f64, TimeScheme)>,
    joined: Option<joined::Joined>,
    /// Whether the last solve of the fluid's temperature has found the solids' too.
    found: bool,
    /// The temperatures that the solids were on their way to, where the last solve went only a share of it ([`joined`]):
    /// the fluid's cells, then those of each solid.
    aim: Vec<f64>,
}

/// What [`Cht::connect`] found.
#[derive(Clone, Debug, Default)]
pub struct Connected {
    /// The contacts, and the solids that touch nothing somewhere, in words.
    pub notes: Vec<String>,
    /// For each solid whether what its faces touch was found anew: another solid touches it, it
    /// has a condition for the outside, or the fluid is inside the parts. What
    /// [`Cht::add_solid`] noted of its faces does not hold for such a solid.
    pub anew: Vec<bool>,
}

/// An area in the unit it reads best in.
fn area_text(a: f64) -> String {
    let (v, unit) = match a {
        a if a < 1e-4 => (a * 1e6, "mm²"),
        a if a < 0.1 => (a * 1e4, "cm²"),
        a => (a, "m²"),
    };
    let decimals = (2 - v.max(1e-9).log10().floor() as i32).clamp(0, 3) as usize;
    format!("{v:.decimals$} {unit}")
}

/// The polygons of faces `faces` of a mesh.
fn polygons(m: &FvMesh, faces: &[usize]) -> Vec<Polygon> {
    let pts = m.mesh.points();
    faces
        .iter()
        .map(|&f| m.mesh.face(f).iter().map(|&p| pts[p]).collect())
        .collect()
}

/// Unit normal, normal distance and tangential offset of boundary face `f`.
fn wall_geometry(m: &FvMesh, f: usize) -> (f64, f64, V3) {
    let s = m.mesh.face_areas()[f];
    let a = norm(s);
    let n = scale(s, 1.0 / a);
    let d = m.delta[f];
    let dn = dot(d, n).max(1e-300);
    (a, dn, sub(d, scale(n, dn)))
}

impl Cht {
    /// No solids yet, for the fluid temperature `scalar` of a fluid with `rho_cp` (J/(m³·K)).
    pub fn new(rho_cp: f64, scalar: usize) -> Cht {
        Cht {
            solids: vec![],
            interfaces: vec![],
            contacts: vec![],
            groups: vec![],
            thin_walls: vec![],
            rho_cp,
            scalar,
            fluid_inside: false,
            time: None,
            joined: None,
            found: false,
            aim: vec![],
        }
    }

    /// Add solid `s`, exchanging heat with the fluid on the surfaces `interfaces`: each is a
    /// patch of the fluid mesh (a wall) and of the solid's mesh. The fluid's patches must hold
    /// a fixed temperature (the coupling sets it). Returns notes on faces that found no
    /// partner on the other side.
    pub fn add_solid(
        &mut self,
        flow: &mut Simple,
        mut s: SolidRegion,
        interfaces: &[String],
    ) -> Result<Vec<String>, String> {
        let k = self.solids.len();
        let mut notes = vec![];
        for name in interfaces {
            let fluid = flow
                .m
                .mesh
                .patch(name)
                .ok_or_else(|| {
                    format!(
                        "solid {}: the fluid mesh has no surface {name} to exchange heat through",
                        s.name
                    )
                })?
                .clone();
            let kp =
                s.m.mesh
                    .patches()
                    .iter()
                    .position(|p| p.name == *name)
                    .ok_or_else(|| format!("solid {}: its mesh has no surface {name}", s.name))?;
            s.bcs[kp] = SolidBc::Interface;
            let solid_faces: Vec<usize> = s.m.mesh.patches()[kp].faces().collect();
            let fluid_faces: Vec<usize> = fluid.faces().collect();
            fix_fluid_patch(flow, self.scalar, name)?;
            let overlap = Overlap::facing(
                &polygons(&flow.m, &fluid_faces),
                &polygons(&s.m, &solid_faces),
                0.0,
            );
            for (side, share) in [
                ("the fluid's", overlap.unmatched_a),
                ("the solid's", overlap.unmatched_b),
            ] {
                if share > 0.01 {
                    notes.push(format!("{:.0}% of {side} faces on {name} found no face on the other side; they exchange no heat", 100.0 * share));
                }
            }
            let n = overlap.pairs.len();
            self.interfaces.push(Interface {
                name: name.clone(),
                solid: k,
                fluid_t: vec![0.0; fluid_faces.len()],
                fluid_h: vec![0.0; fluid_faces.len()],
                fluid_faces,
                solid_faces,
                overlap,
                flows: vec![0.0; n],
            });
        }
        if let Some((dt, scheme)) = self.time {
            s.set_time_step(dt, scheme);
        }
        self.solids.push(s);
        Ok(notes)
    }

    /// Find where the solids touch each other, once all are added, and let them pass heat there:
    /// `joint` gives the thermal resistance between two solids (their names), m²·K/W, zero for a
    /// perfect contact and infinite for one that no heat crosses. A solid that touches another has
    /// its faces shared out between the fluid and the other solid; so has one with a condition for
    /// the outside ([`SolidRegion::outside`]), which then holds where nothing touches it.
    /// Solids of which neither is true stay as [`Cht::add_solid`] made them.
    pub fn connect(
        &mut self,
        flow: &Simple,
        joint: &dyn Fn(&str, &str) -> f64,
    ) -> Result<Connected, String> {
        let n = self.solids.len();
        let open: Vec<contact::Open> = self.solids.iter().map(contact::Open::of).collect();
        let exposed: Vec<bool> = self
            .solids
            .iter()
            .map(|s| self.fluid_inside || !matches!(s.outside, SolidBc::Adiabatic | SolidBc::Interface))
            .collect();
        let look: Vec<bool> = (0..n)
            .map(|k| exposed[k] || (0..n).any(|o| o != k && contact::near(&open[k], &open[o])))
            .collect();
        // the fluid's wall on each open patch of the solids to look at: its interface and its faces
        let walls: Vec<Vec<Option<(usize, Side)>>> = (0..n)
            .map(|k| {
                let wall = |&(patch, _): &(usize, std::ops::Range<usize>)| {
                    let name = &self.solids[k].m.mesh.patches()[patch].name;
                    let i = self.interfaces.iter().position(|i| i.solid == k && i.name == *name)?;
                    Some((i, Side::new(polygons(&flow.m, &self.interfaces[i].fluid_faces))))
                };
                if look[k] { open[k].patches.iter().map(wall).collect() } else { vec![] }
            })
            .collect();
        let touched: Vec<contact::Touched> =
            (0..n).map(|k| if look[k] { contact::touched(k, &open, &walls[k]) } else { contact::Touched::nothing(n) }).collect();
        let solids = &self.solids;
        self.contacts = contact::contacts(solids, &open, &touched, &|a, b| joint(&solids[a].name, &solids[b].name));
        let anew: Vec<bool> = (0..n)
            .map(|k| exposed[k] || self.contacts.iter().any(|c| c.solids.contains(&k)))
            .collect();
        let mut notes: Vec<String> = self.contacts.iter().map(|c| c.describe(&self.solids)).collect();
        for k in (0..n).filter(|&k| anew[k]) {
            for (p, (_, range)) in open[k].patches.iter().enumerate() {
                let Some((i, wall)) = &walls[k][p] else { continue };
                // the fluid's faces give all they have to the nearest faces of the solid, whose own
                // samples say which of them have the fluid in front
                let faces = Side::new(polygons(&self.solids[k].m, &open[k].faces[range.clone()]));
                let reach = Reach { far: 2.0 * (wall.size + faces.size), aside: f64::INFINITY, normals: contact::ONE_SURFACE };
                let given = mapping::shares(wall, 0..wall.areas.len(), &[(&faces, reach)], 1);
                let lost = given.bare.iter().sum::<f64>() / wall.areas.iter().sum::<f64>().max(1e-300);
                let it = &mut self.interfaces[*i];
                it.overlap = Overlap::of_shares(&given.with[0], &touched[k].fluid[p], wall.areas.clone(), faces.areas.clone());
                it.overlap.unmatched_a = lost;
                it.flows = vec![0.0; it.overlap.pairs.len()];
                if lost > 0.01 {
                    notes.push(format!("solid {}: {:.0}% of the fluid's faces on {} found no face on the other side; they exchange no heat", self.solids[k].name, 100.0 * lost, it.name));
                }
            }
            let s = &mut self.solids[k];
            s.expose(&open[k].faces, &touched[k].bare);
            let (bare, all) = (s.bare_area(), open[k].side.areas.iter().sum::<f64>().max(1e-300));
            let share = 100.0 * bare / all;
            notes.extend(match s.outside {
                SolidBc::Adiabatic | SolidBc::Interface if share >= 1.0 => Some(format!("solid {}: {share:.0}% of its surface ({}) touches neither the fluid nor another solid; no heat crosses it there", s.name, area_text(bare))),
                SolidBc::Adiabatic | SolidBc::Interface => None,
                _ if bare > 0.0 => Some(format!("solid {}: the condition for its outside holds on {share:.0}% of its surface ({})", s.name, area_text(bare))),
                _ => Some(format!("solid {}: the condition for its outside holds nowhere, as every face touches the fluid or another solid", s.name)),
            });
        }
        self.groups = contact::groups(&self.solids, &self.contacts)?;
        Ok(Connected { notes, anew })
    }

    /// Add a thin wall of `thickness` (m) on the fluid's wall `patches`, starting at `initial`
    /// (K).
    #[allow(clippy::too_many_arguments)]
    pub fn add_thin_wall(
        &mut self,
        flow: &mut Simple,
        name: &str,
        patches: &[String],
        thickness: f64,
        conductivity: f64,
        rho_cp: f64,
        source: f64,
        outside: SolidBc,
        initial: f64,
    ) -> Result<(), String> {
        if !(thickness > 0.0 && conductivity > 0.0 && rho_cp > 0.0) {
            return Err(format!(
                "thin wall {name}: the thickness, conductivity and ρ c_p must be above zero"
            ));
        }
        let mut faces = vec![];
        for p in patches {
            let patch = flow
                .m
                .mesh
                .patch(p)
                .ok_or_else(|| format!("thin wall {name}: the fluid mesh has no surface {p}"))?
                .clone();
            fix_fluid_patch(flow, self.scalar, p)?;
            faces.extend(patch.faces());
        }
        let n = faces.len();
        let areas = faces
            .iter()
            .map(|&f| norm(flow.m.mesh.face_areas()[f]))
            .collect();
        self.thin_walls.push(ThinWall {
            name: name.into(),
            faces,
            thickness,
            conductivity,
            rho_cp,
            source,
            outside,
            t: vec![initial; n],
            areas,
            old: None,
            old_old: None,
            fluid_t: vec![initial; n],
            fluid_h: vec![0.0; n],
            flux: vec![0.0; n],
        });
        Ok(())
    }

    /// Wall cell temperature (K) and conductance (W/(m²·K)) of the fluid at each of `faces`,
    /// from the temperature gradient `g` and the face diffusivities `gamma` the fluid's energy
    /// equation uses (on walls, the thermal wall law's).
    fn fluid_side(&self, m: &FvMesh, field: &ScalarField, g: &[V3], gamma: &[f64], faces: &[usize]) -> (Vec<f64>, Vec<f64>) {
        let own = m.mesh.owner();
        let mut t = Vec::with_capacity(faces.len());
        let mut h = Vec::with_capacity(faces.len());
        for &f in faces {
            let (_, dn, tang) = wall_geometry(m, f);
            let c = own[f];
            t.push(field.cells[c] + dot(g[c], tang));
            h.push(self.rho_cp * gamma[f] / dn);
        }
        (t, h)
    }

    /// Read the fluid's side of every interface and thin wall.
    fn read_fluid(&mut self, flow: &Simple) {
        let (m, field) = (&flow.m, &flow.scalars[self.scalar].field);
        let g = grad::least_squares(m, field);
        let gamma = flow.scalar_face_diffusivity(self.scalar);
        for k in 0..self.interfaces.len() {
            let (t, h) = self.fluid_side(m, field, &g, &gamma, &self.interfaces[k].fluid_faces);
            self.interfaces[k].fluid_t = t;
            self.interfaces[k].fluid_h = h;
        }
        for k in 0..self.thin_walls.len() {
            let (t, h) = self.fluid_side(m, field, &g, &gamma, &self.thin_walls[k].faces);
            self.thin_walls[k].fluid_t = t;
            self.thin_walls[k].fluid_h = h;
        }
    }

    /// Series conductance of each pair of interface `k`, W/K (U_ij A_ij).
    fn pair_conductance(&self, k: usize) -> Vec<f64> {
        let it = &self.interfaces[k];
        let s = &self.solids[it.solid];
        it.overlap
            .pairs
            .iter()
            .map(|&(i, j, a)| {
                let (hf, hs) = (it.fluid_h[i], s.wall_conductance(it.solid_faces[j]));
                if hf <= 0.0 || hs <= 0.0 {
                    0.0
                } else {
                    a / (1.0 / hf + 1.0 / hs)
                }
            })
            .collect()
    }

    /// One coupled pass after the fluid's outer iteration: read the fluid's wall cells, solve
    /// every solid and thin wall with them, and work out the heat each pair carries. The solids
    /// that were solved with the fluid ([`joined`]) only have their surfaces brought up to date.
    /// Returns the largest initial residual of the solids' solves. Follow with [`Cht::to_fluid`].
    pub fn solve_solids(&mut self, flow: &Simple) -> f64 {
        self.read_fluid(flow);
        // the fluid as each solid's convective surroundings
        for s in self.solids.iter_mut() {
            s.clear_coupling();
        }
        let mut sums: Vec<std::collections::HashMap<usize, (f64, f64)>> =
            vec![Default::default(); self.solids.len()];
        for k in 0..self.interfaces.len() {
            let u = self.pair_conductance(k);
            let it = &self.interfaces[k];
            for (&(i, j, _), ua) in it.overlap.pairs.iter().zip(u) {
                let e = sums[it.solid]
                    .entry(it.solid_faces[j])
                    .or_insert((0.0, 0.0));
                e.0 += ua;
                e.1 += ua * it.fluid_t[i];
            }
        }
        // what was solved with the fluid only needs its surfaces brought up to date
        let found = std::mem::take(&mut self.found);
        let mut worst: f64 = 0.0;
        for (k, (s, sum)) in self.solids.iter_mut().zip(sums).enumerate() {
            for (f, (c, ct)) in sum {
                s.set_coupling(f, c, ct);
            }
            if !self.groups.iter().any(|g| g.solids.contains(&k)) {
                worst = worst.max(if found { s.settle() } else { s.solve(2) });
            }
        }
        for g in &self.groups {
            if found {
                g.refresh(&mut self.solids, &self.contacts);
            } else {
                worst = worst.max(g.solve(&mut self.solids, &self.contacts, 2));
            }
        }
        self.update_flows();
        self.solve_thin_walls();
        worst
    }

    /// The heat each interface pair and each pair of touching faces carries with the current
    /// temperatures.
    fn update_flows(&mut self) {
        let grads: Vec<Vec<V3>> = self.solids.iter().map(|s| s.gradient()).collect();
        for k in 0..self.interfaces.len() {
            let u = self.pair_conductance(k);
            let it = &self.interfaces[k];
            let s = &self.solids[it.solid];
            let flows: Vec<f64> = it
                .overlap
                .pairs
                .iter()
                .zip(u)
                .map(|(&(i, j, _), ua)| {
                    ua * (s.wall_cell_temperature(it.solid_faces[j], &grads[it.solid])
                        - it.fluid_t[i])
                })
                .collect();
            self.interfaces[k].flows = flows;
        }
        contact::update_flows(&self.solids, &mut self.contacts, &grads);
    }

    /// The temperature in the middle of each thin wall's faces, from its heat balance.
    fn solve_thin_walls(&mut self) {
        let time = self.time;
        for w in self.thin_walls.iter_mut() {
            let (go, to, qo) = w.outside();
            let half = 2.0 * w.conductivity / w.thickness;
            let store = w.rho_cp * w.thickness;
            let made = w.source * w.thickness;
            for i in 0..w.faces.len() {
                let hf = w.fluid_h[i];
                let gf = if hf > 0.0 {
                    1.0 / (1.0 / hf + 1.0 / half)
                } else {
                    0.0
                };
                let (mut diag, mut rhs) = (gf + go, gf * w.fluid_t[i] + go * to + made + qo);
                if let (Some((dt, scheme)), Some(old)) = (time, w.old.as_ref()) {
                    let (c0, c1, c2) = ddt_coefficients(scheme, w.old_old.is_some());
                    diag += c0 * store / dt;
                    rhs += c1 * store / dt * old[i]
                        - w.old_old.as_ref().map_or(0.0, |oo| c2 * store / dt * oo[i]);
                }
                if diag > 0.0 {
                    w.t[i] = rhs / diag;
                }
            }
        }
        for w in self.thin_walls.iter_mut() {
            w.update_flux();
        }
    }

    /// Put the interface temperatures on the fluid's walls: each fluid face gets the
    /// temperature that drives exactly the heat its pairs carry into the fluid.
    pub fn to_fluid(&self, flow: &mut Simple) {
        let ni = flow.m.n_internal();
        let areas: Vec<f64> = flow.m.mesh.face_areas().iter().map(|s| norm(*s)).collect();
        let field = &mut flow.scalars[self.scalar].field;
        for it in &self.interfaces {
            let q = it.fluid_face_heat();
            for (i, &f) in it.fluid_faces.iter().enumerate() {
                let h = it.fluid_h[i];
                if h > 0.0 {
                    field.boundary[f - ni] = it.fluid_t[i] + q[i] / (h * areas[f]);
                }
            }
        }
        for w in &self.thin_walls {
            for (i, &f) in w.faces.iter().enumerate() {
                let h = w.fluid_h[i];
                if h > 0.0 {
                    field.boundary[f - ni] = w.fluid_t[i] + w.flux[i] / h;
                }
            }
        }
    }

    /// Work out the pairs' heat from the current temperatures without solving (at the start of
    /// a run), and put the interface temperatures on the fluid's walls.
    pub fn start(&mut self, flow: &mut Simple) {
        self.read_fluid(flow);
        for g in &self.groups {
            g.refresh(&mut self.solids, &self.contacts);
        }
        self.update_flows();
        for w in self.thin_walls.iter_mut() {
            w.update_flux();
        }
        self.to_fluid(flow);
    }

    /// Start a time step of `dt` with `scheme`: the current temperatures become the old level.
    pub fn begin_step(&mut self, dt: f64, scheme: TimeScheme) {
        let changed = self.time.is_some_and(|(d, _)| d != dt);
        self.time = Some((dt, scheme));
        for s in self.solids.iter_mut() {
            s.set_time_step(dt, scheme);
            s.begin_step();
        }
        for w in self.thin_walls.iter_mut() {
            if changed {
                w.old = None;
            }
            w.old_old = w.old.take();
            w.old = Some(w.t.clone());
        }
    }

    /// Why a steady state has no temperatures, if so: a solid, or solids that pass heat to each
    /// other, make or are given heat that has nowhere to go.
    pub fn trapped_heat(&self) -> Option<String> {
        let apart = (0..self.solids.len()).filter(|k| !self.groups.iter().any(|g| g.solids.contains(k))).map(|k| vec![k]);
        for members in apart.chain(self.groups.iter().map(|g| g.solids.clone())) {
            let wet = |k: &usize| self.interfaces.iter().any(|i| i.solid == *k && !i.overlap.pairs.is_empty());
            if members.iter().any(|k| wet(k) || contact::lets_heat_out(&self.solids[*k])) {
                continue;
            }
            let given: Vec<f64> = members.iter().map(|&k| self.solids[k].heat_generated() + self.solids[k].heat_given()).collect();
            let (net, all) = (given.iter().sum::<f64>(), given.iter().map(|q| q.abs()).sum::<f64>());
            if net.abs() <= 1e-9 * all {
                continue;
            }
            let names: Vec<&str> = members.iter().map(|&k| self.solids[k].name.as_str()).collect();
            return Some(match &names[..] {
                [one] => format!("solid {one} takes up {net:.4} W and touches neither the fluid nor a solid that leads the heat away, so a steady run has no answer: give its outside a temperature or convection (solid.outside), or move the part so that it touches what cools it"),
                all => format!("solids {} touch each other, take up {net:.4} W and touch nothing that leads the heat away, so a steady run has no answer: give the outside of one of them a temperature or convection (solid.outside), or move the parts so that the fluid reaches them", all.join(", ")),
            });
        }
        None
    }

    /// What the solids and the thin walls say at the end of a run: the heat each passes to the
    /// fluid and to the solids that touch it, the heat it makes, how hot it is, and the step in the
    /// temperature across each joint with a resistance.
    pub fn report_lines(&self) -> Vec<String> {
        let mut v = vec![];
        for (k, s) in self.solids.iter().enumerate() {
            let mut line = format!("Solid {}: {:.4} W into the fluid", s.name, self.solid_heat_flow(k));
            for c in self.contacts.iter().filter(|c| c.solids.contains(&k) && c.resistance.is_finite()) {
                let (other, q) = if c.solids[0] == k { (c.solids[1], c.heat_flow()) } else { (c.solids[0], -c.heat_flow()) };
                line += &format!(", {q:.4} W to {}", self.solids[other].name);
            }
            if s.source != 0.0 {
                line += &format!(" (it makes {:.4} W)", s.heat_generated());
            }
            line += &format!(", mean temperature {:.2} K, hottest {:.2} K", s.mean_temperature(), s.hottest());
            v.push(line);
        }
        for c in self.contacts.iter().filter(|c| c.resistance.is_finite() && c.resistance > 0.0) {
            let [(a, ta), (b, tb)] = c.sides(&self.solids);
            v.push(format!("Contact between {a} and {b}: {ta:.2} K on {a} and {tb:.2} K on {b}, a step of {:.2} K over {}", (ta - tb).abs(), area_text(c.area())));
        }
        for w in &self.thin_walls {
            let area: f64 = w.areas.iter().sum();
            let mut line = format!("Solid {}: {:.4} W into the fluid", w.name, w.heat_flow());
            if w.source != 0.0 {
                line += &format!(" (it makes {:.4} W)", w.source * w.thickness * area);
            }
            let mean = w.t.iter().zip(&w.areas).map(|(t, a)| t * a).sum::<f64>() / area.max(1e-300);
            v.push(format!("{line}, mean temperature {mean:.2} K"));
        }
        v
    }

    /// Heat from solid `k` into the fluid through all its interfaces, W.
    pub fn solid_heat_flow(&self, k: usize) -> f64 {
        self.interfaces
            .iter()
            .filter(|i| i.solid == k)
            .map(Interface::heat_flow)
            .sum()
    }

    /// Heat into the fluid through the fluid faces of interface `k` as the fluid's own
    /// discretisation has it with its current temperatures, W: Σ h_f A (T_w − T_f). Equal to
    /// the interface's [`Interface::heat_flow`] once the coupling has converged.
    pub fn fluid_heat_in(&self, flow: &Simple, k: usize) -> f64 {
        let it = &self.interfaces[k];
        let field = &flow.scalars[self.scalar].field;
        let g = grad::least_squares(&flow.m, field);
        let gamma = flow.scalar_face_diffusivity(self.scalar);
        let (t, h) = self.fluid_side(&flow.m, field, &g, &gamma, &it.fluid_faces);
        let ni = flow.m.n_internal();
        it.fluid_faces
            .iter()
            .enumerate()
            .map(|(i, &f)| {
                h[i] * norm(flow.m.mesh.face_areas()[f]) * (field.boundary[f - ni] - t[i])
            })
            .sum()
    }

    /// Names and heat flows (W, into the fluid) of every solid and thin wall.
    pub fn heat_flows(&self) -> Vec<(String, f64)> {
        let mut v: Vec<(String, f64)> = self
            .solids
            .iter()
            .enumerate()
            .map(|(k, s)| (s.name.clone(), self.solid_heat_flow(k)))
            .collect();
        v.extend(
            self.thin_walls
                .iter()
                .map(|w| (w.name.clone(), w.heat_flow())),
        );
        v
    }

    /// Heat flux into the fluid (W/m²) on each fluid boundary face of a solid's interfaces or a
    /// thin wall, as (face, flux).
    pub fn fluid_wall_flux(&self, flow: &Simple) -> Vec<(usize, f64)> {
        let mut v = vec![];
        for it in &self.interfaces {
            for (i, q) in it.fluid_face_heat().into_iter().enumerate() {
                let f = it.fluid_faces[i];
                v.push((f, q / norm(flow.m.mesh.face_areas()[f]).max(1e-300)));
            }
        }
        for w in &self.thin_walls {
            v.extend(w.faces.iter().copied().zip(w.flux.iter().copied()));
        }
        v
    }

    /// Largest initial residual of the solids' last solves.
    pub fn residual(&self) -> f64 {
        self.solids.iter().map(|s| s.residual).fold(0.0, f64::max)
    }

    /// Index of the solid called `name`.
    pub fn solid_index(&self, name: &str) -> Option<usize> {
        self.solids.iter().position(|s| s.name == name)
    }

    /// Heat out of the solids through their surface `surface` where it does not touch the
    /// fluid (a given temperature, heat flux or convection), with the area-weighted temperature
    /// there: (heat W, Σ T A, area m²). None when no solid has a surface of that name.
    pub fn surface_heat(&self, surface: &str) -> Option<(f64, f64, f64)> {
        let mut found = None;
        for s in &self.solids {
            let Some(k) = s.m.mesh.patches().iter().position(|p| p.name == surface) else {
                continue;
            };
            let ni = s.m.n_internal();
            let (mut q, mut ta, mut a) = found.unwrap_or((0.0, 0.0, 0.0));
            for (f, heat) in s.boundary_heat(&[k]) {
                let area = norm(s.m.mesh.face_areas()[f]);
                q += heat;
                ta += s.t.boundary[f - ni] * area;
                a += area;
            }
            found = Some((q, ta, a));
        }
        found
    }

    /// Heat flux out of solid `k` (W/m², into the fluid on its interfaces) and its temperature
    /// (K) on each of its boundary faces, by boundary face (face − internal faces); NaN on
    /// faces of 2D meshes' front and back.
    pub fn solid_wall_fields(&self, k: usize) -> (Vec<f64>, Vec<f64>) {
        let s = &self.solids[k];
        let ni = s.m.n_internal();
        let nb = s.m.mesh.n_faces() - ni;
        let mut q = vec![f64::NAN; nb];
        let mut t = vec![f64::NAN; nb];
        for (f, heat) in s.boundary_heat(&[]) {
            q[f - ni] = heat / norm(s.m.mesh.face_areas()[f]).max(1e-300);
            t[f - ni] = s.t.boundary[f - ni];
        }
        (q, t)
    }

    /// Write the temperatures of the solids and thin walls, with their older time levels.
    pub fn save(&self, w: &mut Writer) {
        let mut put =
            |name: String, now: &[f64], old: &Option<Vec<f64>>, old_old: &Option<Vec<f64>>| {
                w.f64s(&name, now);
                if let Some(o) = old {
                    w.f64s(&format!("{name}.old"), o);
                }
                if let Some(o) = old_old {
                    w.f64s(&format!("{name}.old_old"), o);
                }
            };
        for s in &self.solids {
            put(
                format!("solid.{}", s.name),
                &s.t.cells,
                &s.t.old,
                &s.t.old_old,
            );
        }
        for tw in &self.thin_walls {
            put(
                format!("thin_wall.{}", tw.name),
                &tw.t,
                &tw.old,
                &tw.old_old,
            );
        }
        for s in &self.solids {
            w.f64s(&format!("solid.{}.boundary", s.name), &s.t.boundary);
        }
        if !self.aim.is_empty() {
            w.f64s("solids.aim", &self.aim);
        }
    }

    /// Read what [`Cht::save`] wrote. A solid or thin wall the checkpoint does not have keeps
    /// its starting temperature.
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        let get = |r: &Reader, name: &str, n: usize| -> Result<Option<Vec<f64>>, CheckpointError> {
            if !r.has(name) {
                return Ok(None);
            }
            let v = r.f64s(name)?;
            if v.len() != n {
                return Err(CheckpointError::Mismatch(format!(
                    "{name} is for another mesh"
                )));
            }
            Ok(Some(v))
        };
        for s in self.solids.iter_mut() {
            let name = format!("solid.{}", s.name);
            let n = s.t.cells.len();
            let Some(now) = get(r, &name, n)? else {
                continue;
            };
            s.t.cells = now;
            s.t.old = get(r, &format!("{name}.old"), n)?;
            s.t.old_old = get(r, &format!("{name}.old_old"), n)?;
            if let Some(b) = get(r, &format!("{name}.boundary"), s.t.boundary.len())? {
                s.t.boundary = b;
            }
        }
        for tw in self.thin_walls.iter_mut() {
            let name = format!("thin_wall.{}", tw.name);
            let n = tw.t.len();
            let Some(now) = get(r, &name, n)? else {
                continue;
            };
            tw.t = now;
            tw.old = get(r, &format!("{name}.old"), n)?;
            tw.old_old = get(r, &format!("{name}.old_old"), n)?;
        }
        self.aim = if r.has("solids.aim") { r.f64s("solids.aim")? } else { vec![] };
        Ok(())
    }
}

/// Make the fluid temperature fixed on patch `name` (the coupling sets its values).
fn fix_fluid_patch(flow: &mut Simple, scalar: usize, name: &str) -> Result<(), String> {
    let k = flow
        .m
        .mesh
        .patches()
        .iter()
        .position(|p| p.name == name)
        .ok_or_else(|| format!("the fluid mesh has no surface {name}"))?;
    if flow.kinds[k] != crate::turbulence::TurbBc::Wall {
        return Err(format!(
            "surface {name} exchanges heat with a solid, so it must be a no-slip wall of the fluid"
        ));
    }
    let s = flow
        .scalars
        .get_mut(scalar)
        .ok_or("the fluid has no temperature: switch the energy equation on")?;
    if s.field.bcs[k] != crate::field::Bc::Fixed {
        return Err(format!("surface {name} exchanges heat with a solid: its fluid temperature must be a fixed value the coupling sets"));
    }
    Ok(())
}

#[cfg(test)]
mod tests;
