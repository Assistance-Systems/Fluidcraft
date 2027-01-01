// SPDX-License-Identifier: AGPL-3.0-or-later
//! Physics zones in free-surface runs: porous media, nets and plants, propeller disks and fans
//! ([`fluidcraft_case::zones`]) acting on the mixture of the volume-of-fluid solver
//! ([`super::inter::TwoPhase`]), through the same momentum sources as the single-phase solver
//! ([`crate::sources::MomentumSource`], [`crate::porous`], [`crate::actuator_disk`]).
//!
//! # The force on a mixture
//!
//! A single-phase source gives a force per unit mass, f = su − sp·u, for one fluid of kinematic
//! viscosity ν. The free-surface momentum equation is written per unit volume
//! (∂(ρu)/∂t + ∇·(ρφu) − ∇·(μ∇u) = −∇p_rgh − (g·x)∇ρ + F), and a cell holds a share β_k of
//! each fluid k (β = α and 1 − α with two fluids; the fractions of [`super::multi`] with more).
//! There are two kinds of zone:
//!
//! * **A resistance law per unit mass** (porous media, nets, vegetation). Each fluid in the cell takes the
//!   law with its own density and viscosity, F = Σ_k β_k ρ_k f(u; ν_k), and the implicit parts
//!   add up the same way, so the equation stays diagonally dominant. For a Darcy–Forchheimer
//!   medium this is exactly the mixture's own law, F = −(μ_m D + ½ ρ_m C2 |u|) u with
//!   μ_m = Σ β_k μ_k and ρ_m = Σ β_k ρ_k as the solver defines them: the viscous (Darcy) term
//!   follows the cell's viscosity and the inertial (Forchheimer) term its density, as the
//!   porous-media law is stated for any fluid (Fluent theory guide, "Porous media conditions";
//!   Nield & Bejan, *Convection in Porous Media*, ch. 1). Water feels the full resistance, air a
//!   thousandth of it. A net's drag and lift coefficients take each fluid's twine Reynolds
//!   number.
//! * **A force set per unit volume** (propeller disks, fans). The thrust and torque, given or
//!   from the open-water or fan curve, are spread over the zone's cells as in single-phase runs
//!   and push the fluid the zone works in: a propeller disk the liquid, a fan the fluid that
//!   fills most of it at the start (an air fan above the water, a water jet below it). A cell
//!   gets its share of that fluid's force, F = β_w ρ_w f, with f built for the working fluid's
//!   density ρ_w. Fully in its fluid the cells take exactly the thrust and torque. Where the
//!   other fluid comes into the zone (the surface dips into a propeller disk, which then draws
//!   air: "ventilation"), that share is left out, as a propeller blade in air loses its thrust,
//!   instead of accelerating a gas a thousand times lighter with the force meant for the water.
//!   The open-water curve's T = ρ n² D⁴ KT and the momentum-theory advance speed take ρ_w.
//!
//! The forces that are set are evaluated once per time step (per outer iteration of a moving-body
//! step), from the velocities at its start and the fractions after the α step, like the
//! single-phase solver's once per outer iteration. What a resistance law takes stands on the faces
//! of the cells, against the new fluxes, as the pressure that has to overcome it does
//! (`vof/inter/filters.rs`). There the law is a straight line, from what it gives at the
//! velocities of the start with its slope there.
//!
//! # Reports, fields and warnings
//!
//! Each zone reports what it reports in single-phase runs, in SI units with the working fluid's
//! density, except that the forces of a porous zone or net (force, drag, lift, pressure drop) are
//! those it actually puts on both fluids; a zone that holds more than one fluid adds the share of
//! each. Fields: "Zone resistance" (the implicit rate per unit mass of the mixture, 1/s) and the
//! force fields of disks and fans ("Propeller force", "Fan force", N/m³). The sources' build and
//! operating-point warnings go to the run's output, with one more for a disk or fan that crosses
//! the free surface at the start.
//!
//! Rotating zones are not built here: a frozen rotor is a frame of the momentum equation and a
//! sliding mesh turns the zone's cells ([`super::rotation`], [`super::sliding`]).

// SolverError carries the issue list a user sees; it is built once per run, so its size does not matter
#![allow(clippy::result_large_err)]

use super::inter::{filters, TwoPhase};
use crate::field::ScalarField;
use crate::sources::{MomentumSource, SourceContext};
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::setup::Region;
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::zones::ZoneModel;
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{dot, sub};

/// A fluid of the mixture: name, density (kg/m³) and dynamic viscosity (Pa·s).
#[derive(Clone, Debug, PartialEq)]
pub struct ZoneFluid {
    pub name: String,
    pub rho: f64,
    pub mu: f64,
}

impl ZoneFluid {
    fn nu(&self) -> f64 {
        self.mu / self.rho
    }
}

/// What kind of model a zone is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZoneKind {
    Porous,
    Net,
    Disk,
    Fan,
    Vegetation,
}

impl ZoneKind {
    fn label(self) -> &'static str {
        match self {
            ZoneKind::Porous => "porous zone",
            ZoneKind::Net => "net",
            ZoneKind::Disk => "propeller disk",
            ZoneKind::Fan => "fan",
            ZoneKind::Vegetation => "vegetation",
        }
    }
}

/// One physics zone of a free-surface run.
pub struct VofZone {
    pub name: String,
    pub kind: ZoneKind,
    source: Box<dyn MomentumSource>,
    /// The fluid a disk or fan pushes (index into [`VofZones::fluids`]); None for a resistance
    /// law, which acts on every fluid.
    pub works_in: Option<usize>,
    /// The cells whose centres lie in the zone's shape.
    pub cells: Vec<usize>,
}

/// What the bodies that stand in the flow and only hold it back ([`MomentumSource::resists`]: filters, nets, plants) do to the mixture
/// in every cell.
pub(crate) struct HeldBack {
    /// The velocities that it is for.
    pub velocity: Vec<V3>,
    /// The force on the fluids, N/m³.
    pub force: Vec<V3>,
    /// How strongly the fluids are held, kg/(m³·s): in the direction in which they are held most.
    pub hold: Vec<f64>,
    /// How the force changes with the velocity, −R, as the numbers xx, yy, zz, xy, xz and yz of R, kg/(m³·s).
    pub matrix: Vec<[f64; 6]>,
}

/// The physics zones of a free-surface run ([`TwoPhase::zones`]).
pub struct VofZones {
    pub zones: Vec<VofZone>,
    /// The fluids in the solver's order: the liquid first, the gas last (more fluids: the ones
    /// in between in their order).
    pub fluids: Vec<ZoneFluid>,
    /// The speed and direction of the flow into the region (its fastest inlet), for a net's drag
    /// and lift.
    stream: Option<(f64, V3)>,
    /// What building the zones found (a disk across the free surface).
    notes: Vec<String>,
    /// The plants of the vegetation zones, by zone name, for the turbulence model
    /// ([`VofZones::join_turbulence`]).
    canopies: Vec<(String, std::sync::Arc<crate::vegetation::Canopy>)>,
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// Every fluid's volume fraction in every cell: α and 1 − α with two fluids, the fractions of
/// [`super::multi::Multiphase`] with more.
pub fn fractions(s: &TwoPhase) -> Vec<Vec<f64>> {
    match &s.multiphase {
        Some(mp) => mp.fractions.iter().map(|f| f.cells.iter().map(|b| b.clamp(0.0, 1.0)).collect()).collect(),
        None => {
            let a: Vec<f64> = s.alpha.cells.iter().map(|a| a.clamp(0.0, 1.0)).collect();
            let g = a.iter().map(|a| 1.0 - a).collect();
            vec![a, g]
        }
    }
}

/// The share of the volume of `cells` that each fluid fills.
fn shares(m: &FvMesh, cells: &[usize], fr: &[Vec<f64>]) -> Vec<f64> {
    let vol = m.mesh.cell_volumes();
    let total: f64 = cells.iter().map(|&c| vol[c]).sum::<f64>().max(1e-300);
    fr.iter().map(|b| cells.iter().map(|&c| b[c] * vol[c]).sum::<f64>() / total).collect()
}

/// Build the physics zones of region `reg` for free-surface run `s` (started: its fractions are
/// those of the start), its fluids `fluids` in the solver's order. None without zones. Errors
/// name the zone's node (`node` is the region's) and say what to change.
pub fn build(s: &TwoPhase, reg: &Region, fluids: Vec<ZoneFluid>, node: &str) -> Result<Option<VofZones>, SolverError> {
    if reg.zones.is_empty() {
        return Ok(None);
    }
    let m = &s.m;
    let fr = fractions(s);
    let liquid = fluids[0].clone();
    let mut out = VofZones { zones: vec![], stream: crate::porous::free_stream(reg), notes: vec![], canopies: vec![], fluids };
    // frozen rotors and sliding meshes are super::rotation's
    for z in reg.zones.iter().filter(|z| !matches!(z.model, ZoneModel::Rotating(_))) {
        let znode = format!("{node}/zones/{}", z.name);
        if let Some(p) = z.problem() {
            return Err(err(p, &znode, "fix the zone's settings"));
        }
        // plants, which cells they fill in part take in part
        if let ZoneModel::Vegetation(v) = &z.model {
            let up = fluidcraft_case::vegetation::up(Some(s.settings.gravity));
            let source = crate::vegetation::Leaves::from_zone(z, v, m, up).map_err(|e| err(e, &znode, "move the zone into the flow"))?.without_heat();
            let canopy = source.canopy();
            out.zones.push(VofZone { name: z.name.clone(), kind: ZoneKind::Vegetation, source: Box::new(source), works_in: None, cells: canopy.cells.clone() });
            out.canopies.push((z.name.clone(), canopy));
            continue;
        }
        let cells = crate::sources::cells_in(m, &z.shape);
        if cells.is_empty() {
            return Err(err(format!("physics zone {} holds no cell centre", z.name), &znode, "make the zone larger or refine the mesh in it"));
        }
        let share = shares(m, &cells, &fr);
        // the fluid that fills most of the zone at the start
        let most = (0..share.len()).max_by(|a, b| share[*a].total_cmp(&share[*b])).unwrap_or(0);
        let (kind, works_in, source): (ZoneKind, Option<usize>, Box<dyn MomentumSource>) = match &z.model {
            ZoneModel::Porous(p) => {
                let (src, _) = crate::porous::PorousSource::from_zone(z, p, cells.clone(), m, liquid.nu(), liquid.rho).map_err(|e| err(e, &znode, "fix the zone's settings"))?;
                (ZoneKind::Porous, None, Box::new(src))
            }
            ZoneModel::Net(n) => {
                let src = crate::porous::NetSource::from_zone(z, n, cells.clone(), m, reg).map_err(|e| err(e, &znode, "fix the net's settings"))?;
                (ZoneKind::Net, None, Box::new(src))
            }
            ZoneModel::ActuatorDisk(d) => {
                // a propeller pushes the liquid
                let src = crate::actuator_disk::PropellerDisk::build(&z.name, &z.shape, d, &cells, m, Some(reg), liquid.rho).map_err(|e| err(e.message, &znode, &e.hint))?;
                (ZoneKind::Disk, Some(0), Box::new(src))
            }
            ZoneModel::Fan(f) => {
                let rho = out.fluids[most].rho;
                let src = crate::actuator_disk::FanZone::build(&z.name, &z.shape, f, &cells, m, rho).map_err(|e| err(e.message, &znode, &e.hint))?;
                (ZoneKind::Fan, Some(most), Box::new(src))
            }
            ZoneModel::ActuatorLine(_) => {
                return Err(err(
                    format!("physics zone {} is an actuator line, which the free-surface solver does not take yet", z.name),
                    &znode,
                    "delete the actuator line (setup.delete), or model the rotor as a propeller disk (a zone with the actuator_disk model, which can take the blade sections), which free-surface runs take",
                ))
            }
            ZoneModel::Rotating(_) | ZoneModel::Vegetation(_) => continue,
        };
        if let Some(k) = works_in {
            let inside = share[k];
            if inside < 0.99 {
                let other: Vec<String> =
                    out.fluids.iter().zip(&share).enumerate().filter(|(j, (_, x))| *j != k && **x > 0.005).map(|(_, (f, x))| format!("{:.0} % {}", 100.0 * x, f.name)).collect();
                out.notes.push(format!(
                    "{} \"{}\" works in {} but holds {} at the start: it pushes only on the {} in its cells, so it applies {:.0} % of its force there, as a propeller that draws air loses thrust; move it {} if it should push all the time",
                    kind.label(),
                    z.name,
                    out.fluids[k].name,
                    other.join(" and "),
                    out.fluids[k].name,
                    100.0 * inside,
                    if k == 0 { "below the free surface" } else { "clear of the liquid" }
                ));
            }
        }
        out.zones.push(VofZone { name: z.name.clone(), kind, source, works_in, cells });
    }
    Ok((!out.zones.is_empty()).then_some(out))
}

/// Add source `s`'s force per unit volume in the cells' share of one fluid (fractions `beta`,
/// density `rho`) to `su` (explicit, per component, N/m³) and `sp` (implicit, kg/(m³·s)). The
/// free-surface solver shares one diagonal between the three velocity components, so the
/// implicit part is the largest of the source's three, and what the other components' own
/// implicit parts lack is made explicit at the current velocity, as a porous medium splits its
/// anisotropic resistance ([`crate::porous`]): su_i + (sp_max − sp_i) u_i − sp_max u_i is the
/// source's su_i − sp_i u_i.
fn accumulate(s: &dyn MomentumSource, ctx: &SourceContext, beta: &[f64], rho: f64, su: &mut [Vec<f64>; 3], sp: &mut [f64]) {
    let n = ctx.mesh.n_cells();
    let mut a = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
    let mut b = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
    for i in 0..3 {
        s.add(ctx, i, &mut a[i], &mut b[i]);
    }
    for c in 0..n {
        let bmax = b[0][c].max(b[1][c]).max(b[2][c]);
        if bmax == 0.0 && a.iter().all(|x| x[c] == 0.0) {
            continue;
        }
        let w = beta[c] * rho;
        for i in 0..3 {
            su[i][c] += w * (a[i][c] + (bmax - b[i][c]) * ctx.u[i].cells[c]);
        }
        sp[c] += w * bmax;
    }
}

/// The velocities `u` with `k` times `velocity` in the cells.
fn going(u: &[ScalarField; 3], velocity: &[V3], k: f64) -> [ScalarField; 3] {
    std::array::from_fn(|i| {
        let mut u = u[i].clone();
        u.cells = velocity.iter().map(|v| k * v[i]).collect();
        u
    })
}

/// R·v of the numbers xx, yy, zz, xy, xz and yz of R.
pub(super) fn times(r: &[f64; 6], v: V3) -> V3 {
    [r[0] * v[0] + r[3] * v[1] + r[4] * v[2], r[3] * v[0] + r[1] * v[1] + r[5] * v[2], r[4] * v[0] + r[5] * v[1] + r[2] * v[2]]
}

/// The context of fluid `k`: its kinematic viscosity.
fn context<'a>(m: &'a FvMesh, u: &'a [ScalarField; 3], flux: &'a [f64], nu: f64, time: Option<(f64, f64)>) -> SourceContext<'a> {
    SourceContext { mesh: m, u, flux, nu, time }
}

impl VofZones {
    /// Give turbulence model `t` the plants of the vegetation zones; a model that takes only
    /// their drag says so in the notes.
    pub fn join_turbulence(&mut self, t: Option<&mut crate::turbulence::Turbulence>) {
        let why = crate::vegetation::join_turbulence(t, self.canopies.iter().map(|c| c.1.clone()).collect());
        for (name, _) in self.canopies.iter().filter(|c| why.is_some() && c.1.makes_turbulence()) {
            self.notes.push(format!("vegetation \"{name}\": {}", why.as_deref().unwrap_or_default()));
        }
    }

    /// The force per unit volume of zone `z` on the mixture with fractions `fr`: explicit part per
    /// component (N/m³) and implicit coefficient (kg/(m³·s)).
    fn applied(&self, z: &VofZone, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64], fr: &[Vec<f64>], time: Option<(f64, f64)>) -> ([Vec<f64>; 3], Vec<f64>) {
        let n = m.n_cells();
        let mut su = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        let mut sp = vec![0.0; n];
        match z.works_in {
            Some(k) => {
                let ctx = context(m, u, flux, self.fluids[k].nu(), time);
                accumulate(&*z.source, &ctx, &fr[k], self.fluids[k].rho, &mut su, &mut sp);
            }
            None => {
                for (k, f) in self.fluids.iter().enumerate() {
                    // a fluid that is in none of the zone's cells adds nothing
                    if z.cells.iter().all(|&c| fr[k][c] == 0.0) && z.kind != ZoneKind::Net {
                        continue;
                    }
                    let ctx = context(m, u, flux, f.nu(), time);
                    accumulate(&*z.source, &ctx, &fr[k], f.rho, &mut su, &mut sp);
                }
            }
        }
        (su, sp)
    }

    /// The force of the bodies that only hold the fluids back on the mixture (N/m³), and how strongly they hold it (kg/(m³·s)).
    fn holds(&self, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64], fr: &[Vec<f64>], time: Option<(f64, f64)>) -> (Vec<V3>, Vec<f64>) {
        let n = m.n_cells();
        let (mut force, mut hold) = (vec![[0.0; 3]; n], vec![0.0; n]);
        for z in self.zones.iter().filter(|z| z.source.resists()) {
            let (su, sp) = self.applied(z, m, u, flux, fr, time);
            for c in 0..n {
                (0..3).for_each(|i| force[c][i] += su[i][c] - sp[c] * u[i].cells[c]);
                hold[c] += sp[c];
            }
        }
        (force, hold)
    }

    /// What the bodies that only hold the fluids back do to the mixture with fractions `fr` where it goes as the fluxes make it go; `None`
    /// without any. `u` gives the velocities on the boundary.
    pub(super) fn held_back(&self, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64], fr: &[Vec<f64>], time: Option<(f64, f64)>) -> Option<HeldBack> {
        if !self.zones.iter().any(|z| z.source.resists()) {
            return None;
        }
        let velocity = filters::velocities(m, flux);
        // A force that grows as the square of the velocity changes twice as fast with it as the force over the velocity says.
        const MORE: f64 = 1e-3;
        let faster = self.holds(m, &going(u, &velocity, 1.0 + MORE), flux, fr, time).0;
        let u = going(u, &velocity, 1.0);
        let (force, hold) = self.holds(m, &u, flux, fr, time);
        let mut matrix = vec![[0.0; 6]; m.n_cells()];
        for z in self.zones.iter().filter(|z| z.source.resists()) {
            for (f, beta) in self.fluids.iter().zip(fr) {
                let mut of_one = vec![[0.0; 6]; m.n_cells()];
                z.source.resistance(&context(m, &u, flux, f.nu(), time), &mut of_one);
                for ((all, one), beta) in matrix.iter_mut().zip(&of_one).zip(beta) {
                    (0..6).for_each(|k| all[k] += beta * f.rho * one[k]);
                }
            }
        }
        for (c, r) in matrix.iter_mut().enumerate() {
            let v = velocity[c];
            let vv = dot(v, v);
            if *r == [0.0; 6] || vv <= 0.0 {
                continue;
            }
            let along = -dot(sub(faster[c], force[c]), v) / (MORE * vv);
            let over = (along - dot(times(r, v), v) / vv).max(0.0) / vv;
            for (r, (i, j)) in r.iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]) {
                *r += over * v[i] * v[j];
            }
        }
        Some(HeldBack { velocity, force, hold, matrix })
    }

    /// Let every zone see the flow at the start of the step (a disk's inflow, a fan's operating
    /// point), then the summed force per unit volume on the mixture with fractions `fr` of those that push it (the others:
    /// [`VofZones::held_back`]).
    pub fn evaluate(&mut self, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64], fr: &[Vec<f64>], time: Option<(f64, f64)>) -> ([Vec<f64>; 3], Vec<f64>) {
        for z in self.zones.iter_mut() {
            let k = z.works_in.unwrap_or(0);
            let ctx = context(m, u, flux, self.fluids[k].nu(), time);
            z.source.prepare(&ctx);
        }
        let n = m.n_cells();
        let mut su = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        let mut sp = vec![0.0; n];
        for z in self.zones.iter().filter(|z| !z.source.resists()) {
            let (a, b) = self.applied(z, m, u, flux, fr, time);
            for c in 0..n {
                for i in 0..3 {
                    su[i][c] += a[i][c];
                }
                sp[c] += b[c];
            }
        }
        (su, sp)
    }

    /// The velocities `u` with those that the fluxes make in the cells: what a body that only holds the fluids back goes by. `None` without
    /// such a body.
    fn by_the_fluxes(&self, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64]) -> Option<[ScalarField; 3]> {
        self.zones.iter().any(|z| z.source.resists()).then(|| going(u, &filters::velocities(m, flux), 1.0))
    }

    /// Write what the zones go on from besides the flow (the thrust a propeller disk gave last) for a restart file.
    pub fn save(&self, w: &mut Writer) {
        for (k, z) in self.zones.iter().enumerate() {
            z.source.save(w, &format!("zone.{k}"));
        }
    }

    /// Read what [`VofZones::save`] wrote (a file without it leaves the zones as they were built).
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        self.zones.iter_mut().enumerate().try_for_each(|(k, z)| z.source.load(r, &format!("zone.{k}")))
    }

    /// What building the zones found and what their latest evaluation found (an operating
    /// point beyond its curve), for the run's output window.
    pub fn warnings(&self) -> Vec<String> {
        let mut v = self.notes.clone();
        v.extend(self.zones.iter().flat_map(|z| z.source.warnings()));
        v
    }

    /// One line per zone in SI units, as the single-phase solver gives them
    /// ([`crate::porous::report_lines`]), with the forces of porous zones and nets from what acts
    /// on each fluid and the share of each fluid in a zone that holds more than one.
    pub fn report_lines(&self, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64], fr: &[Vec<f64>], time: Option<(f64, f64)>) -> Vec<String> {
        let vol = m.mesh.cell_volumes();
        let mut lines = vec![];
        let by_the_fluxes = self.by_the_fluxes(m, u, flux);
        for z in &self.zones {
            let k = z.works_in.unwrap_or(0);
            let u = by_the_fluxes.as_ref().filter(|_| z.source.resists()).unwrap_or(u);
            let ctx = context(m, u, flux, self.fluids[k].nu(), time);
            let (su, sp) = self.applied(z, m, u, flux, fr, time);
            // the force on the fluid (N) and the power it takes from the flow (W)
            let (mut force, mut power) = ([0.0; 3], 0.0);
            for c in 0..m.n_cells() {
                if sp[c] == 0.0 && su.iter().all(|s| s[c] == 0.0) {
                    continue;
                }
                let uc = [u[0].cells[c], u[1].cells[c], u[2].cells[c]];
                for i in 0..3 {
                    let f = su[i][c] - sp[c] * uc[i];
                    force[i] += vol[c] * f;
                    power -= vol[c] * f * uc[i];
                }
            }
            let mut rows: Vec<(String, String, f64, &'static str)> = vec![];
            let report = z.source.report(&ctx);
            let flow_rate = report.iter().find(|r| r.0 == "flow rate").map(|r| r.1);
            let (_, dir) = self.stream.unwrap_or((0.0, [1.0, 0.0, 0.0]));
            for (label, value, unit) in report {
                let si = match (z.works_in, label.as_str()) {
                    // a resistance law: its forces on both fluids, from what acts on each
                    (None, "force x") => Some((-force[0], "N")),
                    (None, "force y") => Some((-force[1], "N")),
                    (None, "force z") => Some((-force[2], "N")),
                    (None, "drag") => Some((-(force[0] * dir[0] + force[1] * dir[1] + force[2] * dir[2]), "N")),
                    (None, "lift") => {
                        let d = -(force[0] * dir[0] + force[1] * dir[1] + force[2] * dir[2]);
                        let l = [0, 1, 2].map(|i| -force[i] - d * dir[i]);
                        Some(((l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt(), "N"))
                    }
                    (None, "pressure drop") => Some((flow_rate.filter(|q| *q > 0.0).map_or(0.0, |q| power / q), "Pa")),
                    _ => None,
                };
                match si {
                    Some((v, u)) => rows.push((z.name.clone(), label, v, u)),
                    None => rows.push((z.name.clone(), label, value, unit)),
                }
            }
            // a disk or fan: the share of its force that acts (the rest falls on the other fluid)
            if let Some(k) = z.works_in {
                let full = self.applied(z, m, u, flux, &all_of(&self.fluids, k, m.n_cells()), time).0;
                let total: V3 = [0, 1, 2].map(|i| z.cells.iter().map(|&c| vol[c] * full[i][c]).sum::<f64>());
                let t2 = total.iter().map(|x| x * x).sum::<f64>();
                if t2 > 0.0 {
                    let share = (0..3).map(|i| force[i] * total[i]).sum::<f64>() / t2;
                    if share < 0.999 {
                        rows.push((z.name.clone(), format!("force applied in {} (the rest of the zone holds another fluid)", self.fluids[k].name), 100.0 * share, "%"));
                    }
                }
            }
            // the share of each fluid in a zone that holds more than one
            let share = shares(m, &z.cells, fr);
            if share.iter().filter(|x| **x > 0.001).count() > 1 {
                for (f, x) in self.fluids.iter().zip(&share) {
                    rows.push((z.name.clone(), format!("volume in {}", f.name), 100.0 * x, "%"));
                }
            }
            lines.extend(crate::porous::report_lines(&rows, self.fluids[k].rho));
        }
        lines
    }

    /// The zones' fields for scenes: "Zone resistance" (1/s, with `rho` the mixture's density
    /// per cell) and the force fields of the sources that show one (N/m³, three components).
    pub fn field(&self, name: &str, m: &FvMesh, u: &[ScalarField; 3], flux: &[f64], fr: &[Vec<f64>], rho: &[f64]) -> Option<Vec<f64>> {
        let n = m.n_cells();
        if name == "Zone resistance" {
            let mut r = vec![0.0; n];
            let by_the_fluxes = self.by_the_fluxes(m, u, flux);
            for z in &self.zones {
                let u = by_the_fluxes.as_ref().filter(|_| z.source.resists()).unwrap_or(u);
                let (_, sp) = self.applied(z, m, u, flux, fr, None);
                for c in 0..n {
                    r[c] += sp[c] / rho[c].max(1e-300);
                }
            }
            return Some(r);
        }
        let mine: Vec<&VofZone> = self.zones.iter().filter(|z| z.source.force_field() == Some(name)).collect();
        if mine.is_empty() {
            return None;
        }
        let mut f = vec![0.0; 3 * n];
        for z in mine {
            let (su, sp) = self.applied(z, m, u, flux, fr, None);
            for c in 0..n {
                for i in 0..3 {
                    f[3 * c + i] += su[i][c] - sp[c] * u[i].cells[c];
                }
            }
        }
        Some(f)
    }

    /// The names of [`VofZones::field`]'s fields with their units and components.
    pub fn field_names(&self) -> Vec<(&'static str, &'static str, usize)> {
        let mut v = vec![("Zone resistance", "1/s", 1)];
        for z in &self.zones {
            if let Some(f) = z.source.force_field() {
                if !v.iter().any(|x| x.0 == f) {
                    v.push((f, "N/m³", 3));
                }
            }
        }
        v
    }
}

/// Fractions with every cell full of fluid `k` of `fluids`.
fn all_of(fluids: &[ZoneFluid], k: usize, n: usize) -> Vec<Vec<f64>> {
    (0..fluids.len()).map(|j| vec![if j == k { 1.0 } else { 0.0 }; n]).collect()
}

impl TwoPhase {
    /// The physics zones' force per unit volume for a step of `dt` from the current state:
    /// explicit part per velocity component (N/m³) and implicit coefficient (kg/(m³·s)); None
    /// without zones. Called once per step, after the α step.
    pub(crate) fn zone_terms(&mut self, dt: f64) -> Option<([Vec<f64>; 3], Vec<f64>)> {
        let mut z = self.zones.take()?;
        let fr = fractions(self);
        let terms = z.evaluate(&self.m, &self.u, &self.flux, &fr, Some((dt, self.time + dt)));
        self.zones = Some(z);
        Some(terms)
    }

    /// The zones' lines for the run's notes ([`VofZones::report_lines`]); empty without zones.
    pub fn zone_report_lines(&self) -> Vec<String> {
        let Some(z) = &self.zones else { return vec![] };
        z.report_lines(&self.m, &self.u, &self.flux, &fractions(self), None)
    }

    /// The zones' warnings ([`VofZones::warnings`]); empty without zones.
    pub fn zone_warnings(&self) -> Vec<String> {
        self.zones.as_ref().map(|z| z.warnings()).unwrap_or_default()
    }

    /// A field of the zones for scenes ([`VofZones::field`]); None without zones or for
    /// another name.
    pub fn zone_field(&self, name: &str) -> Option<Vec<f64>> {
        let z = self.zones.as_ref()?;
        z.field(name, &self.m, &self.u, &self.flux, &fractions(self), &self.rho)
    }

    /// The fields [`TwoPhase::zone_field`] gives, as (name, unit, components).
    pub fn zone_field_names(&self) -> Vec<(&'static str, &'static str, usize)> {
        self.zones.as_ref().map(|z| z.field_names()).unwrap_or_default()
    }
}
