// SPDX-License-Identifier: AGPL-3.0-or-later
//! The physics zones of a case ([`fluidcraft_case::zones`]) in the lattice Boltzmann wind tunnel:
//! what they do to the flow in the lattice's units, how hard fans and propellers push as the flow
//! changes, and what a run says of them. The step itself is in [`crate::solver::zones`].
//!
//! # What each zone is to the lattice
//!
//! On cells of Δx and steps of Δt (the coarsest grid's):
//!
//! * a **porous medium** holds the flow back along its principal directions with
//!   D = ν/K · Δt and E = ½ C₂ · Δx (Darcy's and Forchheimer's parts), with the fluid's own
//!   viscosity also in a simplified starting run. A direction that would take all of the speed in
//!   less than a step takes it in one: it only straightens the flow, or lets next to nothing
//!   through;
//! * **plants** hold it back with E = C_d a · Δx. The eddies they shed and those they break up are
//!   in the flow itself here: the constants that turbulence models have for them are not used;
//! * a **fan** pushes with the pressure rise of its curve times its area A;
//! * a **propeller disk** pushes with its thrust and turns the flow with its torque.
//!
//! # Loads that follow the flow
//!
//! A fan's push and that of a propeller on its open-water curve depend on the flow through them,
//! so they are found again at every whole multiple of a fixed number of steps, from the mean
//! velocity V through the disk there. Between two such looks the flow goes half of the disk's radius
//! on ([`TunnelZones::next_look`]). What a look finds holds from the next one on: the steps up to
//! that may already be under way on the graphics card. So a run gives the same numbers however many
//! steps the lattice is asked for at a time, which follows the speed of the computer.
//!
//! * Where a fan's curve falls, Δp = a − b Q, the part −A² b V of its push goes into the step as a
//!   resistance: it answers the flow at once, each part of the fan the speed there, and a steep
//!   curve does not make the flow swing.
//! * Everything else moves towards its new value as 1 − e^(−t U/2R), a diameter of the flow's way.
//!   A propeller's new value is where its curve meets momentum theory
//!   ([`fluidcraft_case::zones::settled_point`]), or its curve at the speed measured upstream.
//!
//! # How fast the lattice may run
//!
//! The lattice's fluid is slightly compressible: nothing in it may move faster than about a tenth
//! of a cell in a step, and what a medium across the whole tunnel holds up makes the fluid before
//! it denser. A slipstream, a fan's jet or such a medium slows the free stream on the lattice down
//! and so shortens the time step ([`lattice_speed`]).

use crate::geometry::{dot, V3};
use crate::refine::Refined;
use crate::solver::{Act, Action, Collision, Disk, Face, ForceZone, Load, ZoneLoad};
use crate::tunnel::{TunnelFaces, TunnelOpts, U_LAT};
use fluidcraft_case::setup::{unit, ZoneShape};
use fluidcraft_case::zones::{self, ActuatorDisk, DiskMode, DiskOnMesh, Distribution, Fan, Figure, Inflow, OperatingPoint, PhysicsZone, Porous, ZoneModel};
use std::collections::VecDeque;
use std::f64::consts::PI;

/// What a zone is that the lattice Boltzmann method leaves out of the flow; None for one it takes.
pub fn left_out(z: &PhysicsZone) -> Option<&'static str> {
    match &z.model {
        ZoneModel::Porous(_) | ZoneModel::Vegetation(_) | ZoneModel::Fan(_) => None,
        ZoneModel::ActuatorDisk(d) if d.mode != DiskMode::BladeElement => None,
        ZoneModel::ActuatorDisk(_) => Some("a propeller disk on blade elements"),
        ZoneModel::Rotating(_) => Some("a rotating zone"),
        ZoneModel::Net(_) => Some("a net"),
        ZoneModel::ActuatorLine(_) => Some("an actuator line"),
    }
}

/// The zones of `o` that the lattice takes.
fn taken(o: &TunnelOpts) -> impl Iterator<Item = &PhysicsZone> {
    o.zones.iter().filter(|z| left_out(z).is_none())
}

/// Whether anything of `o` acts in the flow besides its parts.
pub fn any(o: &TunnelOpts) -> bool {
    taken(o).next().is_some() || rough_ground(o).is_some()
}

/// The roughness length of the ground that takes its friction off the air on it ([`TunnelFaces::rough_ground`]), m.
fn rough_ground(o: &TunnelOpts) -> Option<f64> {
    o.faces.as_ref()?.rough_ground
}

/// The fastest anything in the flow may be, lattice units ([`crate::tunnel::WIND_PEAK_LAT`]).
const PEAK: f64 = crate::tunnel::WIND_PEAK_LAT;
/// The slowest free stream the zones make of the lattice's: ten times the steps of [`U_LAT`].
const SLOWEST: f64 = 0.1 * U_LAT;
/// How much more of the thrust than its mean there is on a square metre at two thirds of the blade
/// ([`Distribution::Optimum`]; 1.26 without a hub, 1.32 with one a fifth of the propeller).
const DENSEST: f64 = 1.3;

/// A disk's cylinder: its centre, unit axis, radius and thickness.
fn cylinder(z: &PhysicsZone) -> Result<(V3, V3, f64, f64), String> {
    let ZoneShape::Cylinder { centre, axis, radius, length } = &z.shape else {
        return Err(format!("zone \"{}\": a propeller disk or fan needs a cylinder (its axis is the direction it pushes)", z.name));
    };
    let axis = unit(*axis).ok_or_else(|| format!("zone \"{}\": the zone's axis is zero", z.name))?;
    Ok((*centre, axis, *radius, *length))
}

/// The area of a disk between its hub and its rim, m².
fn ring(radius: f64, hub: f64) -> f64 {
    PI * (radius * radius - hub * hub)
}

/// The most a propeller disk pushes the fluid with, N.
fn most_thrust(d: &ActuatorDisk, diameter: f64, rho: f64) -> f64 {
    match d.mode {
        DiskMode::OpenWater => d.open_water.iter().map(|p| p.kt).fold(0.0, f64::max) * rho * d.rps().powi(2) * diameter.powi(4),
        _ => d.thrust.max(0.0),
    }
}

/// The fastest flow that `z` makes of a free stream at `u` (m/s) in fluid of density `rho`: a
/// propeller's slipstream or a fan's jet, by momentum theory.
fn fastest(z: &PhysicsZone, u: f64, rho: f64) -> f64 {
    let Ok((_, _, radius, _)) = cylinder(z) else { return u };
    let jet = |rise: f64| (u * u + 2.0 * rise.max(0.0) / rho).sqrt();
    match &z.model {
        ZoneModel::Fan(f) => {
            // no more goes through it than its curve gives against no pressure at all
            let open = f.curve.iter().find(|p| p.pressure_rise <= 0.0).map_or(f64::INFINITY, |p| p.flow / ring(radius, f.hub_radius));
            jet(f.curve.iter().map(|p| p.pressure_rise).fold(0.0, f64::max)).min(open).max(u)
        }
        ZoneModel::ActuatorDisk(d) => {
            let densest = if d.distribution == Distribution::Optimum { DENSEST } else { 1.0 };
            jet(densest * most_thrust(d, 2.0 * radius, rho) / ring(radius, d.hub_radius))
        }
        _ => u,
    }
}

/// The resistances of a medium along x, viscous (1/m²) and inertial (1/m).
fn along_x(p: &Porous, o: &TunnelOpts) -> Option<(f64, f64)> {
    let (r, frame) = (p.resistance(o.nu, o.rho).ok()?, p.frame()?);
    let along = |r: V3| (0..3).map(|k| r[k] * frame[k][0] * frame[k][0]).sum::<f64>();
    Some((along(r.viscous), along(r.inertial)))
}

/// The fastest the free stream may be on cells of `dx` (m) in a tunnel of `size` (m) with the zones
/// of `o` in it, in lattice units: at most [`U_LAT`], and at least a tenth of that.
pub(crate) fn lattice_speed(o: &TunnelOpts, size: V3, dx: f64) -> f64 {
    let limit = |z: &PhysicsZone| -> f64 {
        let ZoneModel::Porous(p) = &z.model else { return PEAK * o.speed / fastest(z, o.speed, o.rho).max(1e-300) };
        let (lo, hi) = z.shape.bounds();
        if (1..3).any(|a| hi[a] - lo[a] < 0.95 * size[a]) {
            // the flow has a way round it
            return U_LAT;
        }
        let Some((viscous, inertial)) = along_x(p, o) else { return U_LAT };
        // half of the speed in a step
        let half = 0.5 / (viscous * o.nu * dx / o.speed + 0.5 * inertial * dx).max(1e-300);
        // the dynamic pressures it takes, and the lattice's fluid a fiftieth denser before it
        let loss = (hi[0] - lo[0]).min(size[0]) * (2.0 * viscous * o.nu / o.speed + inertial);
        let dense = if o.collision == Collision::Cumulant { (0.02 / (1.5 * loss.max(1e-300))).sqrt() } else { f64::INFINITY };
        half.min(dense)
    };
    taken(o).map(limit).fold(U_LAT, f64::min).max(SLOWEST)
}

/// What a zone of the lattice is.
enum What {
    Medium,
    Plants,
    Fan { fan: Fan, axis: V3, radius: f64, thickness: f64, area: f64 },
    Propeller {
        disk: ActuatorDisk,
        centre: V3,
        axis: V3,
        radius: f64,
        thickness: f64,
        area: f64,
        /// The zone that measures the speed upstream, when its curve is read there.
        plane: Option<usize>,
    },
    /// The plane upstream of a propeller, `diameters` from it.
    Plane { diameters: f64 },
    /// The rough ground under a wind with gusts.
    Ground,
}

struct Zone {
    name: String,
    what: What,
}

impl Zone {
    /// The radius of a disk whose load changes with the flow.
    fn follows(&self) -> Option<f64> {
        match &self.what {
            What::Fan { fan, radius, .. } if fan.curve.len() > 1 => Some(*radius),
            What::Propeller { disk, radius, .. } if disk.mode == DiskMode::OpenWater => Some(*radius),
            _ => None,
        }
    }
}

/// What a zone did at one time, or on average over some, in SI units.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Did {
    /// The force on the fluid, N, and the torque of a propeller in the sense it turns, N·m.
    force: V3,
    torque: f64,
    /// The mean velocity and the mean speed in the zone, m/s.
    velocity: V3,
    speed: f64,
    /// The power given to the fluid, W, and the flow into the zone, m³/s.
    power: f64,
    inflow: f64,
}

impl Did {
    /// Add `k` times `o`.
    fn add(&mut self, k: f64, o: &Did) {
        for a in 0..3 {
            self.force[a] += k * o.force[a];
            self.velocity[a] += k * o.velocity[a];
        }
        self.torque += k * o.torque;
        self.speed += k * o.speed;
        self.power += k * o.power;
        self.inflow += k * o.inflow;
    }
}

/// The cells the free stream passes between two looks at zones that do not follow the flow.
const LOOK: f64 = 8.0;

/// What the zones did at the look at step `end`, and how many steps it stands for.
struct Stretch {
    end: usize,
    steps: f64,
    did: Vec<Did>,
}

/// The stretches kept of a run: when there are more, each two neighbours become one.
const MOST_STRETCHES: usize = 2048;

/// The zones of a case in its tunnel.
pub struct TunnelZones {
    zones: Vec<Zone>,
    /// The coarsest grid's spacing (m) and time step (s), the fluid's density (kg/m³) and the free
    /// stream in lattice units.
    dx: f64,
    dt: f64,
    rho: f64,
    u: f64,
    /// Steps from one look at the zones to the next, and whether any load changes with the flow.
    stretch: usize,
    follows: bool,
    /// How hard the disks push now.
    loads: Vec<Load>,
    /// What the looks so far say for later: how hard they push from which step on.
    coming: VecDeque<(usize, Vec<Load>)>,
    /// The chunks of steps under way: their length, and how hard the disks push in them.
    under_way: VecDeque<(usize, Vec<Load>)>,
    /// Steps done, and the step that the run started or went on from.
    step: usize,
    from: usize,
    history: Vec<Stretch>,
}

impl TunnelZones {
    /// The zones of `o` on a lattice of spacing `dx` and time step `dt` (the coarsest grid's) with a free
    /// stream of `u` in its units, without those it leaves out ([`left_out`]); the same as the
    /// lattice takes them; and what the user has to know of them.
    pub(crate) fn new(o: &TunnelOpts, ground: Option<ForceZone>, dx: f64, dt: f64, u: f64) -> Result<(TunnelZones, Vec<ForceZone>, Vec<String>), String> {
        let (mut zones, mut acting, mut planes, mut notes) = (vec![], vec![], vec![], vec![]);
        let count = taken(o).count();
        for z in taken(o) {
            if let Some(p) = z.model.problem() {
                return Err(format!("zone \"{}\": {p}", z.name));
            }
            let (what, action) = match &z.model {
                ZoneModel::Porous(p) => {
                    let (act, softest) = medium(p, o, dx, dt, u).map_err(|e| format!("zone \"{}\": {e}", z.name))?;
                    if softest > 1.0 {
                        notes.push(format!(
                            "porous zone \"{}\" holds the flow back so hard that next to nothing goes through it: the lattice takes it {softest:.1} times more open than it is, and lets less than a hundredth of the free stream through where the flow has a way round",
                            z.name
                        ));
                    }
                    (What::Medium, Action::Law(Box::new(move |_, _| act)))
                }
                ZoneModel::Vegetation(v) => {
                    let resistance = v.resistance_in(&z.shape, o.up);
                    // (no leaves are so dense that the air stops within a step)
                    (What::Plants, Action::Law(Box::new(move |p, _| Act::even(0.0, (resistance(p) * dx).min(1.0 / u)))))
                }
                ZoneModel::Fan(f) => {
                    let (_, axis, radius, thickness) = cylinder(z)?;
                    let area = ring(radius, f.hub_radius);
                    (What::Fan { fan: f.clone(), axis, radius, thickness, area }, disk(f.hub_radius, |_| (1.0, 0.0)))
                }
                ZoneModel::ActuatorDisk(d) => {
                    let (centre, axis, radius, thickness) = cylinder(z)?;
                    let plane = (d.mode == DiskMode::OpenWater && d.inflow == Inflow::Upstream).then(|| {
                        let away = d.upstream_diameters * 2.0 * radius;
                        // a slab as thick as the disk, and at least two cells
                        let shape = ZoneShape::Cylinder { centre: std::array::from_fn(|a| centre[a] - away * axis[a]), axis, radius, length: thickness.max(2.0 * dx) };
                        planes.push((z.name.clone(), d.upstream_diameters, shape, d.hub_radius));
                        count + planes.len() - 1
                    });
                    let (distribution, hub) = (d.distribution, d.hub_radius);
                    let what = What::Propeller { disk: d.clone(), centre, axis, radius, thickness, area: ring(radius, hub), plane };
                    (what, disk(hub, move |r| zones::radial_shape(distribution, r, hub, radius)))
                }
                ZoneModel::Rotating(_) | ZoneModel::Net(_) | ZoneModel::ActuatorLine(_) => continue,
            };
            acting.push(ForceZone { name: z.name.clone(), shape: z.shape.clone(), action, through: matches!(what, What::Medium) });
            zones.push(Zone { name: z.name.clone(), what });
        }
        for (name, diameters, shape, hub) in planes {
            acting.push(ForceZone { name: name.clone(), shape, action: Action::Measure { hub }, through: false });
            zones.push(Zone { name, what: What::Plane { diameters } });
        }
        if let Some(ground) = ground {
            zones.push(Zone { name: ground.name.clone(), what: What::Ground });
            acting.push(ground);
        }
        let loads = vec![Load::default(); zones.len()];
        // the smallest disk whose load changes with the flow says how often to look
        let least = zones.iter().filter_map(Zone::follows).min_by(f64::total_cmp);
        let stretch = match least.map_or(LOOK * dx, |radius| 0.5 * radius) {
            // (ground that takes friction has no figures)
            _ if zones.iter().all(|z| matches!(z.what, What::Ground)) => usize::MAX,
            way => ((way / (dx * u)).round() as usize).max(1),
        };
        let (coming, under_way) = (VecDeque::new(), VecDeque::new());
        Ok((TunnelZones { zones, dx, dt, rho: o.rho, u, stretch, follows: least.is_some(), loads, coming, under_way, step: 0, from: 0, history: vec![] }, acting, notes))
    }

    pub fn is_empty(&self) -> bool {
        self.zones.is_empty()
    }

    /// A newton in the lattice's unit of force, over the density: cells⁴ per step².
    fn force(&self) -> f64 {
        self.dt * self.dt / (self.rho * self.dx.powi(4))
    }

    /// The lattice's unit of speed, m/s.
    fn speed(&self) -> f64 {
        self.dx / self.dt
    }

    /// The mean velocity in the zone along `axis`, m/s.
    fn along(&self, l: &ZoneLoad, axis: V3) -> f64 {
        dot(l.mean_velocity(), axis) * self.speed()
    }

    /// The share of its way to a new value that a load goes from one look to the next: the flow's way
    /// over a diameter 2 `radius` counts as one time constant. All of it at the `start`.
    fn share(&self, start: bool, radius: f64) -> f64 {
        if start {
            1.0
        } else {
            1.0 - (-(self.stretch as f64) * self.u * self.dx / (2.0 * radius)).exp()
        }
    }

    /// How hard zone `k` shall push where a look (or the `start`) finds `now`.
    fn load(&self, k: usize, now: &[ZoneLoad], start: bool) -> Load {
        let old = self.coming.back().map_or(&self.loads, |(_, loads)| loads)[k];
        match &self.zones[k].what {
            What::Medium | What::Plants | What::Plane { .. } | What::Ground => old,
            What::Fan { fan, axis, radius, area, .. } => {
                let v = self.along(&now[k], *axis);
                let (rise, steep) = (fan.pressure_rise(area * v).0, fan.piece(area * v).1);
                // what the thrust loses for each cell per step more, and how much of it the step can take:
                // half of the speed in each cell
                let falls = area * area * steep * self.force() * self.speed();
                let per_speed = falls.clamp(0.0, 0.5 * now[k].volume);
                let v = v / self.speed();
                let (was, new) = (old.thrust - old.per_speed * v, area * rise * self.force());
                let share = if per_speed == falls { 1.0 } else { self.share(start, *radius) };
                Load { thrust: was + share * (new - was) + per_speed * v, per_speed, torque: 0.0 }
            }
            What::Propeller { disk, axis, radius, area, plane, .. } => {
                let (v, diameter) = (self.along(&now[k], *axis), 2.0 * radius);
                let p = match (disk.mode, plane) {
                    (DiskMode::OpenWater, Some(plane)) => zones::operating_point(disk, diameter, self.rho, v, self.along(&now[*plane], *axis)),
                    (DiskMode::OpenWater, None) => zones::settled_point(disk, diameter, *area, self.rho, v),
                    _ => OperatingPoint { thrust: disk.thrust, torque: disk.torque, ..Default::default() },
                };
                let share = if disk.mode == DiskMode::OpenWater { self.share(start, *radius) } else { 1.0 };
                let to = |old: f64, new: f64| old + share * (new - old);
                Load { thrust: to(old.thrust, p.thrust * self.force()), per_speed: 0.0, torque: to(old.torque, disk.rotation.sign() * p.torque * self.force() / self.dx) }
            }
        }
    }

    /// The disks take the loads they have in the flow the run starts from, `now`.
    pub(crate) fn start(&mut self, now: &[ZoneLoad]) -> &[Load] {
        self.coming.clear();
        self.loads = (0..self.zones.len()).map(|k| self.load(k, now, true)).collect();
        &self.loads
    }

    /// The steps from `step` to the next look at the zones: no chunk of steps may go past it.
    pub fn next_look(&self, step: usize) -> usize {
        self.stretch - step % self.stretch
    }

    /// The lattice, at `step`, is asked for `steps` more, not past the next look: how hard the disks
    /// push from there on, where that changes.
    pub(crate) fn ask(&mut self, step: usize, steps: usize) -> Option<&[Load]> {
        if self.is_empty() {
            return None;
        }
        let due = self.coming.iter().take_while(|(from, _)| *from <= step).count();
        if let Some((_, loads)) = self.coming.drain(..due).next_back() {
            self.loads = loads;
        }
        self.under_way.push_back((steps, self.loads.clone()));
        (due > 0).then_some(&self.loads)
    }

    /// The oldest chunk asked for is done, and `now` is what the zones do at its end.
    pub(crate) fn answered(&mut self, now: &[ZoneLoad]) {
        let Some((steps, pushed)) = self.under_way.pop_front() else { return };
        self.step += steps;
        let did = self.zones.iter().zip(now).zip(&pushed).map(|((z, l), p)| self.did(z, l, p)).collect();
        // what counts is the look at the end of a stretch: until then the newest chunk stands for it
        let start = (self.step.saturating_sub(1) / self.stretch * self.stretch).max(self.from);
        if self.history.last().is_some_and(|s| s.end > start) {
            self.history.pop();
        }
        self.history.push(Stretch { end: self.step, steps: (self.step - start) as f64, did });
        if self.step % self.stretch != 0 {
            return;
        }
        if self.history.len() > MOST_STRETCHES {
            self.halve();
        }
        if self.follows {
            let loads = (0..self.zones.len()).map(|k| self.load(k, now, false)).collect();
            self.coming.push_back((self.step + self.stretch, loads));
        }
    }

    fn did(&self, z: &Zone, l: &ZoneLoad, pushed: &Load) -> Did {
        let (newton, metre, speed) = (1.0 / self.force(), self.dx, self.speed());
        let turns = if let What::Propeller { disk, .. } = &z.what { disk.rotation.sign() } else { 1.0 };
        Did {
            force: l.force.map(|f| f * newton),
            torque: turns * pushed.torque * newton * metre,
            velocity: l.mean_velocity().map(|v| v * speed),
            speed: l.mean_speed() * speed,
            power: l.power * newton * speed,
            inflow: l.inflow * metre * metre * speed,
        }
    }

    /// Make one stretch of each two neighbours.
    fn halve(&mut self) {
        let old = std::mem::take(&mut self.history);
        self.history = old
            .chunks(2)
            .map(|two| {
                let steps: f64 = two.iter().map(|s| s.steps).sum();
                let mut did = vec![Did::default(); self.zones.len()];
                for s in two {
                    did.iter_mut().zip(&s.did).for_each(|(sum, d)| sum.add(s.steps / steps.max(1.0), d));
                }
                Stretch { end: two.iter().map(|s| s.end).max().unwrap_or(0), steps, did }
            })
            .collect();
    }

    /// The loads of the disks as numbers, for a restart file made at `step`: those they push with from
    /// there on, and then each step from which others hold with those.
    pub(crate) fn state(&self, step: usize) -> Vec<f64> {
        let numbers = |loads: &[Load]| loads.iter().flat_map(|l| [l.thrust, l.per_speed, l.torque]).collect::<Vec<_>>();
        let now = self.coming.iter().rev().find(|(from, _)| *from <= step).map_or(&self.loads, |(_, loads)| loads);
        let later = self.coming.iter().filter(|(from, _)| *from > step);
        numbers(now).into_iter().chain(later.flat_map(|(from, loads)| [vec![*from as f64], numbers(loads)].concat())).collect()
    }

    /// Go on from step `step` of a saved run, with nothing under way: with the loads of
    /// [`TunnelZones::state`], or those the flow `now` gives when they do not fit these zones.
    pub(crate) fn go_on(&mut self, step: usize, state: Option<&[f64]>, now: &[ZoneLoad]) -> &[Load] {
        (self.step, self.from, self.under_way, self.history) = (step, step, VecDeque::new(), vec![]);
        let n = 3 * self.zones.len();
        let loads = |s: &[f64]| s.chunks(3).map(|l| Load { thrust: l[0], per_speed: l[1], torque: l[2] }).collect::<Vec<_>>();
        match state.filter(|s| s.len() >= n && (s.len() - n) % (n + 1) == 0) {
            Some(s) => {
                self.loads = loads(&s[..n]);
                self.coming = s[n..].chunks(n + 1).map(|c| (c[0] as usize, loads(&c[1..]))).collect();
            }
            None => {
                self.start(now);
            }
        }
        &self.loads
    }

    /// What there is to say of the zones as they lie on the lattice `s`, whose outer faces are
    /// `faces`. An error when the tunnel holds nothing of one: the run would go on without it.
    pub(crate) fn on_lattice(&self, s: &Refined, faces: &TunnelFaces) -> Result<Vec<String>, String> {
        let mut v = vec![];
        // per grid level, how many of its cells each zone has
        let cells = s.zone_cells();
        let held = |k: usize| cells.iter().map(|c| c[k]).sum::<f64>();
        for (k, z) in self.zones.iter().enumerate() {
            if held(k) <= 0.0 {
                return Err(match &z.what {
                    What::Plane { diameters } => format!(
                        "the plane {diameters} diameters upstream of propeller disk \"{}\", where its advance speed is measured, lies outside the tunnel or in a part: move the plane closer (upstream_diameters), or measure the advance speed at the disk (inflow disk)",
                        z.name
                    ),
                    _ => format!("zone \"{}\" has no fluid of the tunnel in it: it lies outside the tunnel or inside a part. Move it, or make the tunnel larger", z.name),
                });
            }
            let (radius, thickness, area, propeller) = match &z.what {
                What::Fan { radius, thickness, area, .. } => (radius, thickness, area, None),
                What::Propeller { radius, thickness, area, centre, .. } => (radius, thickness, area, Some(centre)),
                _ => continue,
            };
            // the volume of the disk that each level holds, and the coarsest one with a tenth of it
            let volume: Vec<f64> = cells.iter().zip(&s.levels).map(|(c, lv)| c[k] * lv.solver.grid.dx.powi(3)).collect();
            let all: f64 = volume.iter().sum();
            let dx = volume.iter().zip(&s.levels).find(|(v, _)| **v >= 0.1 * all).map_or(self.dx, |(_, lv)| lv.solver.grid.dx);
            let on = DiskOnMesh { cells: held(k).round() as usize, along_radius: radius / dx, through: None, filled: all / (area * thickness) };
            let what = format!("{} \"{}\"", if propeller.is_some() { "propeller disk" } else { "fan" }, z.name);
            v.extend(on.warnings(&what, propeller.is_some(), "make the lattice finer there (more cells across the part, or grid refinement with the disk in its boxes)"));
            let Some(centre) = propeller else { continue };
            let (lo, hi) = s.levels[0].solver.room();
            for (a, side) in (0..3).flat_map(|a| [(a, 0), (a, 1)]) {
                let (gap, inwards) = if side == 0 { (centre[a] - lo[a], 1.0) } else { (hi[a] - centre[a], -1.0) };
                let inlet = match faces.kinds[a][side] {
                    // (the free stream along a side is not an inlet)
                    Face::Velocity if faces.velocity[a][side][a] * inwards > 0.0 => true,
                    Face::Pressure => false,
                    _ => continue,
                };
                v.extend(zones::too_close(&what, if inlet { "the tunnel's inlet" } else { "the tunnel's outlet" }, inlet, gap / (2.0 * radius)));
            }
        }
        Ok(v)
    }

    /// What each zone did on average over the last quarter of the run up to here (over what there is
    /// of it since a restart). None before the first steps are done.
    fn mean(&self) -> Option<Vec<Did>> {
        let from = 0.75 * self.history.last()?.end as f64;
        let last: Vec<&Stretch> = self.history.iter().filter(|s| s.end as f64 > from).collect();
        let steps: f64 = last.iter().map(|s| s.steps).sum();
        let mut mean = vec![Did::default(); self.zones.len()];
        for s in last {
            mean.iter_mut().zip(&s.did).for_each(|(m, d)| m.add(s.steps / steps.max(1.0), d));
        }
        Some(mean)
    }

    /// Where propeller `k` worked on average, given what the zones did.
    fn point(&self, k: usize, did: &[Did]) -> Option<OperatingPoint> {
        let What::Propeller { disk, axis, radius, area, plane, .. } = &self.zones[k].what else { return None };
        let (thrust, torque, v) = (dot(did[k].force, *axis), did[k].torque, dot(did[k].velocity, *axis));
        let v_a = plane.map_or_else(|| zones::advance_speed(v, thrust, self.rho, *area), |p| dot(did[p].velocity, *axis));
        let p = zones::operating_point(disk, 2.0 * radius, self.rho, v, v_a);
        // the coefficients of the thrust and the torque it had, which follow the flow with a delay
        let unit = self.rho * disk.rps().powi(2) * (2.0 * radius).powi(4);
        let coefficients = p.coefficients.map(|(j, _, _)| (j, thrust / unit, torque / (unit * 2.0 * radius)));
        Some(OperatingPoint { thrust, torque, coefficients, ..p })
    }

    /// What each zone did, on average over the last quarter of the run up to here: its name and a figure
    /// in SI units, as the finite volumes report them. Nothing before the first steps are done.
    pub fn figures(&self) -> Vec<(String, Figure)> {
        let Some(did) = self.mean() else { return vec![] };
        let of = |k: usize| -> Vec<Figure> {
            let d = &did[k];
            // on the medium or the leaves, not on the fluid
            let forces = || ["force x", "force y", "force z"].into_iter().zip(d.force).map(|(l, f)| (l.to_string(), 0.0 - f, "N"));
            match &self.zones[k].what {
                What::Medium => {
                    let drop = if d.inflow > 0.0 { 0.0 - d.power / d.inflow } else { 0.0 };
                    [("pressure drop".to_string(), drop, "Pa")].into_iter().chain(forces()).chain([("flow rate".to_string(), d.inflow, "m³/s")]).collect()
                }
                What::Plants => forces().chain([("mean speed among the leaves".to_string(), d.speed, "m/s")]).collect(),
                What::Fan { axis, area, .. } => Fan::figures(area * dot(d.velocity, *axis), dot(d.force, *axis) / area, *area),
                What::Propeller { disk, .. } => self.point(k, &did).map_or(vec![], |p| p.figures(disk.rps())),
                What::Plane { .. } | What::Ground => vec![],
            }
        };
        self.zones.iter().enumerate().flat_map(|(k, z)| of(k).into_iter().map(|f| (z.name.clone(), f))).collect()
    }

    /// [`TunnelZones::figures`] as a line per zone, for a run's output.
    pub fn lines(&self) -> Vec<String> {
        let rows: Vec<_> = self.figures().into_iter().map(|(zone, (label, value, unit))| (zone, label, value, unit)).collect();
        zones::report_lines(&rows, self.rho).into_iter().map(|l| format!("{l} (mean over the last quarter of the run)")).collect()
    }

    /// What a run found out about its zones: a fan or a propeller beyond its curve.
    pub fn warnings(&self) -> Vec<String> {
        let Some(did) = self.mean() else { return vec![] };
        let of = |(k, z): (usize, &Zone)| match &z.what {
            What::Fan { fan, axis, area, .. } => fan.beyond_curve(&z.name, area * dot(did[k].velocity, *axis)),
            What::Propeller { disk, .. } => {
                let p = self.point(k, &did).filter(|p| p.beyond_curve)?;
                disk.beyond_curve(&z.name, p.coefficients?.0)
            }
            _ => None,
        };
        self.zones.iter().enumerate().filter_map(of).collect()
    }
}

/// A disk whose load is found from the flow, with the thrust and the turning force per volume at a
/// distance from the axis as `shape` gives them.
fn disk(hub: f64, shape: impl Fn(f64) -> (f64, f64) + Send + Sync + 'static) -> Action {
    Action::Disk(Disk { hub, shape: Box::new(shape), load: Load::default() })
}

/// What porous medium `p` does to the fluid of `o` on cells of `dx` and steps of `dt` with a free stream
/// of `u` in lattice units, and the share of the speed it takes in a step where it is softest,
/// before that is held at one.
fn medium(p: &Porous, o: &TunnelOpts, dx: f64, dt: f64, u: f64) -> Result<(Act, f64), String> {
    let r = p.resistance(o.nu, o.rho)?;
    let frame = p.frame().ok_or("the two principal directions of the porous medium must not be parallel")?;
    let (mut linear, mut quadratic) = (r.viscous.map(|v| v * o.nu * dt), r.inertial.map(|c| 0.5 * c * dx));
    let mut softest = f64::INFINITY;
    for k in 0..3 {
        let takes = linear[k] + quadratic[k] * u;
        softest = softest.min(takes);
        if takes > 1.0 {
            linear[k] /= takes;
            quadratic[k] /= takes;
        }
    }
    Ok((Act::along(frame, linear, quadratic), softest))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::vegetation::Vegetation;
    use fluidcraft_case::zones::{FanPoint, OpenWaterPoint};

    fn zone(name: &str, shape: ZoneShape, model: ZoneModel) -> PhysicsZone {
        PhysicsZone { name: name.into(), shape, model, refine: Default::default(), provenance: Default::default() }
    }

    /// A stream of 10 m/s in a tunnel with `zones`.
    fn opts(zones: Vec<PhysicsZone>) -> TunnelOpts {
        TunnelOpts { speed: 10.0, rho: 1.2, nu: 1.5e-5, zones, ..Default::default() }
    }

    /// A medium that is the same in every direction where `viscous` and `inertial` are.
    fn porous(viscous: V3, inertial: V3) -> Porous {
        Porous { viscous, inertial, direction_1: [1.0, 0.0, 0.0], direction_2: [0.0, 1.0, 0.0], porosity: 1.0, fit: None }
    }

    const RADIUS: f64 = 0.5;

    fn on_disk(model: ZoneModel) -> PhysicsZone {
        zone("Disk", ZoneShape::Cylinder { centre: [0.0; 3], axis: [2.0, 0.0, 0.0], radius: RADIUS, length: 0.1 }, model)
    }

    fn fan(curve: &[(f64, f64)]) -> PhysicsZone {
        on_disk(ZoneModel::Fan(Fan { curve: curve.iter().map(|&(flow, pressure_rise)| FanPoint { flow, pressure_rise }).collect(), hub_radius: 0.0 }))
    }

    /// The disk with fluid at `v` (m/s) in it, on cells of `DX` and steps of `DT`.
    fn flowing(v: f64) -> Vec<ZoneLoad> {
        let volume = PI * RADIUS * RADIUS * 0.1 / DX.powi(3);
        vec![ZoneLoad { volume, velocity: [v * DT / DX * volume, 0.0, 0.0], ..Default::default() }]
    }

    /// Cells of 5 cm, and steps for a stream of 10 m/s at 0.05 of a cell.
    const DX: f64 = 0.05;
    const DT: f64 = DX * U_LAT / 10.0;

    fn on(z: PhysicsZone) -> TunnelZones {
        TunnelZones::new(&opts(vec![z]), None, DX, DT, U_LAT).unwrap().0
    }

    /// The push of load `l` on fluid at `v` (m/s), N.
    fn newtons(z: &TunnelZones, l: Load, v: f64) -> f64 {
        (l.thrust - l.per_speed * v / z.speed()) / z.force()
    }

    /// The free stream takes smaller steps when a jet is faster than the lattice's fluid may be, or a medium across the
    /// tunnel would stop it within a step; not for anything the flow has a way round.
    #[test]
    fn a_jet_or_a_dense_filter_slows_the_lattice_down() {
        let (size, area) = ([10.0, 4.0, 4.0], PI * RADIUS * RADIUS);
        let speed = |z: PhysicsZone, collision| lattice_speed(&TunnelOpts { collision, ..opts(vec![z]) }, size, 0.1);
        let trt = |z| speed(z, Collision::Trt);
        let is = |got: f64, want: f64| assert!((got / want - 1.0).abs() < 1e-9, "{got}, not {want}");
        assert_eq!(lattice_speed(&opts(vec![]), size, 0.1), U_LAT);
        // eight dynamic pressures: a slipstream of three times the stream, and denser at two thirds of the blades
        let push = |distribution| on_disk(ZoneModel::ActuatorDisk(ActuatorDisk { thrust: 8.0 * 60.0 * area, distribution, ..Default::default() }));
        is(trt(push(Distribution::Uniform)), PEAK / 3.0);
        is(trt(push(Distribution::Optimum)), PEAK / (1.0 + 8.0 * DENSEST).sqrt());
        // a brake, and a propeller that adds a little
        assert_eq!(trt(on_disk(ZoneModel::ActuatorDisk(ActuatorDisk { thrust: -30.0, ..Default::default() }))), U_LAT);
        // the same pressure from a fan, and one through which no more than 20 m/s goes
        is(trt(fan(&[(0.0, 480.0), (100.0, 0.0)])), PEAK / 3.0);
        is(trt(fan(&[(0.0, 48000.0), (25.0 * area, 0.0)])), PEAK / 2.5);
        // never less than a tenth
        is(trt(fan(&[(0.0, 1e9)])), 0.1 * U_LAT);
        let filter = |inertial: f64, half: f64| {
            zone("Filter", ZoneShape::Box { min: [0.0, -half, -half], max: [0.2, half, half] }, ZoneModel::Porous(porous([0.0; 3], [inertial; 3])))
        };
        // ½ C dx = 25 for each cell's way: half of the speed in a step at 0.02
        is(trt(filter(500.0, 2.0)), 0.02);
        assert_eq!(trt(filter(500.0, 1.0)), U_LAT);
        // the fluid before a filter that takes 20 dynamic pressures is 30 u² denser with the cumulant collision
        is(speed(filter(100.0, 2.0), Collision::Cumulant), (0.02f64 / 30.0).sqrt());
        assert_eq!(trt(filter(100.0, 2.0)), U_LAT);
    }

    /// The zones after `chunks` of steps in which the flow is at `v` m/s, and how hard they push from there on, N.
    fn after(z: &mut TunnelZones, chunks: &[usize], v: f64) -> f64 {
        for &n in chunks {
            assert!(n <= z.next_look(z.step), "{n} steps go past the next look, {} from here", z.next_look(z.step));
            z.ask(z.step, n);
            z.answered(&flowing(v));
        }
        z.ask(z.step, 1);
        z.under_way.clear();
        newtons(z, z.loads[0], v)
    }

    /// A fan starts on its curve. Where that falls, the step itself takes care of it; where it rises, the push goes
    /// after the flow. What a look finds holds from the next one on, however the steps are cut up.
    #[test]
    fn a_fan_s_push_follows_the_flow() {
        let area = PI * RADIUS * RADIUS;
        let flow = |v: f64| area * v;
        let is = |got: f64, want: f64| assert!((got / want - 1.0).abs() < 1e-9, "{got} N, not {want}");
        let mut falling = on(fan(&[(0.0, 100.0), (flow(20.0), 20.0)]));
        let l = falling.start(&flowing(10.0))[0];
        // 60 Pa at 10 m/s, and 4 Pa less for each m/s more without being asked again
        is(newtons(&falling, l, 10.0), 60.0 * area);
        is(newtons(&falling, l, 15.0), 40.0 * area);
        is(after(&mut falling, &[100, 100], 15.0), 40.0 * area);
        let rising = |chunks: &[usize]| {
            let mut z = on(fan(&[(0.0, 20.0), (flow(20.0), 100.0)]));
            let l = z.start(&flowing(5.0))[0];
            is(newtons(&z, l, 5.0), 40.0 * area);
            assert_eq!(l.per_speed, 0.0);
            after(&mut z, chunks, 15.0)
        };
        // the flow goes half of the disk's radius, a fourth of its diameter, in 100 steps: the look then holds from step 200 on
        for before in [&[][..], &[100], &[30, 70, 99]] {
            is(rising(before), 40.0 * area);
        }
        for once in [&[100, 100][..], &[30, 70, 1, 99], &[100, 100, 60]] {
            is(rising(once), (80.0 - 40.0 * (-0.25f64).exp()) * area);
        }
        is(rising(&[100, 100, 100]), (80.0 - 40.0 * (-0.5f64).exp()) * area);
        // a curve too steep for the step: the push is right where it was found, and gives way with half of the speed a step
        let mut steep = on(fan(&[(0.0, 2e6), (flow(20.0), 0.0)]));
        let l = steep.start(&flowing(19.0))[0];
        is(newtons(&steep, l, 19.0), 1e5 * area);
        is(l.per_speed, 0.5 * flowing(1.0)[0].volume);
        // half of the disk's radius on the way; a fan that always gives the same is only looked at for its figures
        assert_eq!((steep.next_look(0), steep.next_look(30), steep.next_look(200)), (100, 70, 100));
        let same = on(fan(&[(0.0, 50.0)]));
        assert!(!same.follows && same.next_look(0) == (LOOK / U_LAT).round() as usize);
    }

    /// A propeller turns the fluid the way it goes round, and its load on a curve is taken up where a saved run left it.
    #[test]
    fn a_propeller_s_load_comes_back_from_a_saved_run() {
        let row = |j: f64, kt: f64| OpenWaterPoint { j, kt, kq: 0.1 * kt };
        let d = ActuatorDisk { mode: DiskMode::OpenWater, rpm: 1200.0, open_water: vec![row(0.0, 0.6), row(1.2, 0.0)], ..Default::default() };
        let of = |rotation| on(on_disk(ZoneModel::ActuatorDisk(ActuatorDisk { rotation, ..d.clone() })));
        let mut z = of(fluidcraft_case::zones::Rotation::Clockwise);
        let l = z.start(&flowing(12.0))[0];
        let p = zones::settled_point(&d, 2.0 * RADIUS, PI * RADIUS * RADIUS, 1.2, 12.0);
        assert!(p.thrust > 10.0 && (newtons(&z, l, 0.0) / p.thrust - 1.0).abs() < 1e-9, "{p:?}");
        let mut other = of(fluidcraft_case::zones::Rotation::Anticlockwise);
        assert!(l.torque != 0.0 && other.start(&flowing(12.0))[0].torque == -l.torque);
        // saved between two looks: the first of them already says how it pushes from the second on
        after(&mut z, &[100, 30], 14.0);
        let state = z.state(130);
        assert_eq!(other.go_on(130, Some(&state), &flowing(9.0)), [l]);
        assert_eq!(other.figures(), vec![]);
        let pushed = after(&mut z, &[70], 9.0);
        assert!(pushed < newtons(&z, l, 9.0) && after(&mut other, &[70], 9.0) == pushed);
        // and saved at a look
        let state = z.state(200);
        assert_eq!(other.go_on(200, Some(&state), &flowing(12.0)), z.loads);
        assert_eq!(after(&mut other, &[50, 50], 11.0), after(&mut z, &[100], 11.0));
        // the state of other zones is not taken: the load is the flow's
        assert_eq!(z.go_on(20, Some(&state[1..]), &flowing(12.0)), [l]);
        assert_eq!(z.state(20).len(), 3);
    }

    /// A run reports the mean over its last quarter, whatever the stretches it was taken in and however many there were.
    #[test]
    fn the_figures_are_the_mean_of_the_last_quarter() {
        let hedge = || on(zone("Hedge", ZoneShape::Box { min: [0.0; 3], max: [1.0; 3] }, ZoneModel::Vegetation(Vegetation::default())));
        let force = |z: &TunnelZones| z.figures().into_iter().find(|(_, (l, _, _))| l == "force x").unwrap().1 .1;
        let mut z = hedge();
        assert!(z.figures().is_empty() && z.lines().is_empty());
        let unit = z.force();
        let go = |z: &mut TunnelZones, steps: usize, newtons: f64| {
            assert!(steps <= z.next_look(z.step) && z.ask(z.step, steps).is_none());
            z.answered(&[ZoneLoad { force: [-newtons * unit, 0.0, 0.0], ..Default::default() }]);
        };
        // a look every 160 steps; of these 600 the last three stretches end after the 450th, the last of them cut short
        for (steps, newtons) in [(160, 50.0), (100, 70.0), (60, 9.0), (160, 2.0), (30, 80.0), (90, 6.0)] {
            go(&mut z, steps, newtons);
        }
        assert_eq!(z.history.iter().map(|s| (s.end, s.steps)).collect::<Vec<_>>(), [(160, 160.0), (320, 160.0), (480, 160.0), (600, 120.0)]);
        assert!((force(&z) - (160.0 * 2.0 + 120.0 * 6.0) / 280.0).abs() < 1e-9, "{}", force(&z));
        assert!(z.lines()[0].ends_with("(mean over the last quarter of the run)"));
        // a force that grows by a newton with each stretch, more of them than are kept
        let mut z = hedge();
        let many = 10 * MOST_STRETCHES;
        for n in 1..=many {
            go(&mut z, 7, 0.0);
            go(&mut z, 153, n as f64);
        }
        assert!(z.history.len() <= MOST_STRETCHES && z.history.iter().map(|s| s.steps).sum::<f64>() == 160.0 * many as f64);
        assert!((force(&z) / (0.875 * many as f64) - 1.0).abs() < 2e-3, "{}", force(&z));
    }

    /// Next to nothing goes through a medium that takes more than all of the speed in a step, and the case says so; a medium
    /// that straightens the flow lets it through as it should.
    #[test]
    fn a_medium_takes_no_more_than_all_of_the_speed() {
        let of = |viscous: V3| medium(&porous(viscous, [0.0; 3]), &opts(vec![]), DX, DT, U_LAT).unwrap();
        // ν/K Δt = 1.5e-5 × 2.5e-4 / K
        let (act, softest) = of([4e7, 4e10, 4e10]);
        assert!((softest - 0.15).abs() < 1e-9, "{softest}");
        for (got, want) in act.linear.iter().zip([0.15, 1.0, 1.0, 0.0, 0.0, 0.0]) {
            assert!((got - want).abs() < 1e-6, "{:?}", act.linear);
        }
        assert!((of([4e10; 3]).1 - 150.0).abs() < 1e-6);
        let rock = zone("Rock", ZoneShape::Sphere { centre: [0.0; 3], radius: 1.0 }, ZoneModel::Porous(porous([4e10; 3], [0.0; 3])));
        let notes = TunnelZones::new(&opts(vec![rock]), None, DX, DT, U_LAT).unwrap().2;
        assert!(notes.len() == 1 && notes[0].contains("porous zone \"Rock\"") && notes[0].contains("150.0 times more open"), "{notes:?}");
    }

    /// What the lattice does not take stays out of it, and is not counted.
    #[test]
    fn some_zones_are_left_out() {
        let blades = on_disk(ZoneModel::ActuatorDisk(ActuatorDisk { mode: DiskMode::BladeElement, ..Default::default() }));
        assert_eq!(left_out(&blades), Some("a propeller disk on blade elements"));
        assert!(left_out(&fan(&[(0.0, 1.0)])).is_none());
        let o = opts(vec![blades]);
        assert!(!any(&o) && TunnelZones::new(&o, None, DX, DT, U_LAT).unwrap().0.is_empty());
    }
}
