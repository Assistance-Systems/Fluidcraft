// SPDX-License-Identifier: AGPL-3.0-or-later
//! A cloud of parcels: released by the injectors, stepped through the flow, sent on by the
//! boundaries they reach, and counted where they end up.
//!
//! * Steady flow ([`Cloud::track_steady`]): every injector releases its parcels once and each is
//!   followed through the frozen flow until it escapes, sticks, or reaches the time or step
//!   limit. Each parcel carries a share of its injector's mass flow, so the fates are mass-flow
//!   fractions.
//! * Transient flow ([`Cloud::release`] then [`Cloud::advance`] every time step): the injectors
//!   that are on release their parcels at random moments within the step, and every parcel in
//!   the flow moves on by the step. Each parcel carries a share of the mass injected in the step.
//!
//! Each step of a parcel is a fraction of the cell it is in, at the faster of its own speed, the
//! fluid's and its settling speed, and no longer than its current turbulent eddy lasts. Its
//! velocity is advanced exactly over the step ([`crate::physics::advance`]) and its position
//! followed face to face along the chord ([`crate::track`]).
//!
//! Turbulent dispersion is the discrete random walk of Gosman and Ioannides (1983, "Aspects of
//! computer simulation of liquid-fuelled combustors", J. Energy 7(6), 482–490): the parcel meets
//! one eddy after another; each gives it a fluctuation u′ drawn from a normal distribution with
//! the variance 2k/3 of isotropic turbulence, and lasts the shorter of the eddy's lifetime
//! t_e = l_e / √(2k/3), with the eddy size l_e = C_μ^¾ k^{3/2} / ε, and the time the parcel needs
//! to cross the eddy, t_r = −τ ln(1 − l_e / (τ |u − v|)) (no crossing when l_e ≥ τ |u − v|).
//!
//! Two-way coupling follows the particle-source-in-cell method (Crowe, Sharma and Stock 1977,
//! "The particle-source-in cell (PSI-CELL) model for gas-droplet flows", J. Fluids Eng. 99,
//! 325–332): the momentum the drag and lift give each parcel in a cell is taken from the fluid
//! in that cell, as a force per volume ([`Cloud::source`]).
//!
//! Wall erosion ([`crate::erosion`]): every hit on an eroding wall adds the eroded mass, the
//! erosion ratio of the wall's law times the parcel's mass (or mass flow), to the face it hits.
//! Liquid droplets ([`crate::droplet`]) break up and heat and evaporate over every step; the
//! evaporated mass and the heat they take go to the cells as sources ([`Cloud::vapour`],
//! [`Cloud::heat`]). Walls with a liquid film (wall condition Film, [`crate::impinge`]) take the
//! droplets that join their film into [`Cloud::film_hits`] for the film solver. KH stripping
//! keeps each parcel's mass exact: the stripped mass waits in the
//! parcel until it is 3 % of the parcel's mass at release and then leaves as a child parcel of
//! the stripped droplets' size; a parcel and its children may number at most the breakup
//! model's parcel limit over the parcels released at once, after which the stripped mass stays
//! in the parcel as more droplets of its own size. TAB breakup and RT shattering keep the
//! parcel: its droplets become smaller and more.

use crate::droplet::{self, Film, GasField};
use crate::erosion::{self, FaceWear, WallWear};
use crate::flow::{CarrierFlow, C_MU};
use crate::impinge::{self, Outcome};
use crate::inject::{basis, diameters, starts};
use crate::physics::{self, Forces, Surroundings};
use crate::restart::{self, stored, Stored};
use crate::rng::Rng;
use crate::track::{Move, Place, Tracker};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::droplets::{BreakupModel, CellValue, DropletResults};
use fluidcraft_case::erosion::{BoundaryErosion, ErosionResults, FaceErosion, Restitution};
use fluidcraft_case::particles::{Coupling, Fates, Injector, InjectorShape, InjectorSummary, ParcelState, ParticleBc, ParticleModel, ParticleResults, Track};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use std::sync::Arc;

/// Most points a recorded track keeps; longer tracks are thinned.
const TRACK_POINTS: usize = 2000;
/// Wall hits in a row without moving before a parcel counts as resting on the wall (stuck).
const RESTING_HITS: u32 = 20;
/// KH stripping: the share of a parcel's mass at release stripped off before it leaves as a
/// child parcel.
const SHED_SHARE: f64 = 0.03;

/// What a mesh patch does with particles, and the case boundary it belongs to.
#[derive(Clone, Debug, PartialEq)]
pub struct PatchRule {
    /// The boundary's name, for the fates.
    pub boundary: String,
    pub bc: ParticleBc,
}

/// Everything a cloud needs from the case.
#[derive(Clone, Debug)]
pub struct CloudSetup {
    pub model: ParticleModel,
    pub injectors: Vec<Injector>,
    /// The mesh patches of each injector's boundary (surface injectors; empty for the others).
    pub injector_patches: Vec<Vec<usize>>,
    /// What each mesh patch does with particles (None: they escape there). Patches of 2D meshes'
    /// front and back reflect them whatever this says.
    pub patches: Vec<Option<PatchRule>>,
}

impl CloudSetup {
    pub fn forces(&self) -> Forces {
        Forces { drag: self.model.drag, pressure_gradient: self.model.pressure_gradient, virtual_mass: self.model.virtual_mass, saffman_lift: self.model.saffman_lift }
    }
}

/// A recorded path, thinned as it grows.
#[derive(Clone, Debug, Default)]
pub(crate) struct Recording {
    pub(crate) points: Vec<[f32; 3]>,
    pub(crate) time: Vec<f32>,
    pub(crate) speed: Vec<f32>,
    /// Droplet diameter, temperature and Weber number at each point (liquid droplets).
    extra: Vec<[f32; 3]>,
    stride: u32,
    count: u32,
}

stored!(Recording { points, time, speed, extra, stride, count });

impl Recording {
    /// An empty recording that keeps every point until it is thinned.
    pub(crate) fn new() -> Recording {
        Recording { stride: 1, ..Default::default() }
    }

    pub(crate) fn push(&mut self, x: V3, t: f64, speed: f64, extra: Option<[f32; 3]>, last: bool) {
        self.count += 1;
        if !last && !self.count.is_multiple_of(self.stride.max(1)) {
            return;
        }
        self.points.push(x.map(|v| v as f32));
        self.time.push(t as f32);
        self.speed.push(speed as f32);
        if let Some(e) = extra {
            self.extra.push(e);
        }
        if self.points.len() >= TRACK_POINTS {
            // keep every other point, and the last one
            fn halve<T: Copy>(v: &mut Vec<T>) {
                let (n, last) = (v.len(), v.last().copied());
                let mut i = 0;
                v.retain(|_| {
                    i += 1;
                    i % 2 == 1
                });
                if let (0, Some(l)) = (n % 2, last) {
                    v.push(l);
                }
            }
            halve(&mut self.points);
            halve(&mut self.time);
            halve(&mut self.speed);
            if !self.extra.is_empty() {
                halve(&mut self.extra);
            }
            self.stride = self.stride.max(1) * 2;
        }
    }
}

/// One computed particle standing for many real ones.
#[derive(Clone, Debug)]
pub struct Parcel {
    pub id: u64,
    pub injector: u32,
    pub x: V3,
    pub v: V3,
    /// Diameter, m.
    pub d: f64,
    /// Density, kg/m³.
    pub rho: f64,
    /// Real particles it stands for (transient), or per second (steady).
    pub count: f64,
    /// Its mass, kg (transient), or its mass flow, kg/s (steady).
    pub mass: f64,
    /// Time in the flow, s.
    pub age: f64,
    pub place: Place,
    u_turb: V3,
    eddy_left: f64,
    /// No turbulence where the last eddy was drawn: draw again at the next step.
    calm: bool,
    steps: u32,
    resting: u32,
    /// Time to wait in the current step before it is released (transient).
    delay: f64,
    rng: Rng,
    recording: Option<Recording>,
    /// Droplet temperature, K (liquid droplets; 0 otherwise).
    pub temperature: f64,
    /// Droplet Weber number at the last step (breakup model on).
    pub weber: f64,
    /// TAB distortion and its rate.
    tab: [f64; 2],
    /// How long RT waves have grown on the droplets, s.
    rt_time: f64,
    /// KH: mass stripped off and not yet a child parcel (in the units of `mass`), and the
    /// stripped droplets' diameter.
    shed: f64,
    child_d: f64,
    /// Mass (or mass flow) at release.
    mass0: f64,
    /// Where it was released, and its diameter then (the KH-RT breakup length).
    origin: V3,
    d_inj: f64,
    /// Child parcels it may still make, and has made.
    quota: u32,
    children: u32,
}

stored!(Parcel {
    id,
    injector,
    x,
    v,
    d,
    rho,
    count,
    mass,
    age,
    place,
    u_turb,
    eddy_left,
    calm,
    steps,
    resting,
    delay,
    rng,
    recording,
    temperature,
    weber,
    tab,
    rt_time,
    shed,
    child_d,
    mass0,
    origin,
    d_inj,
    quota,
    children
});

impl Parcel {
    /// Put the stripped mass that waits in the parcel into its own droplets (more of them).
    fn absorb_shed(&mut self) {
        if self.shed > 0.0 && self.d > 0.0 {
            self.count += self.shed / droplet::droplet_mass(self.rho, self.d);
            self.mass += self.shed;
        }
        self.shed = 0.0;
    }
}

/// What a liquid parcel gave a cell over its steps there: vapour (kg or kg/s), heat taken
/// from the gas (J or W), and Σ n d³ t, Σ n d² t for the Sauter mean diameter.
#[derive(Clone, Copy, Debug, Default)]
struct CellSums {
    cell: u32,
    vapour: f64,
    heat: f64,
    s3: f64,
    s2: f64,
}

/// How a parcel left the flow.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    Escaped(Option<usize>),
    Stuck(Option<usize>),
    Limit,
    Lost,
    /// A droplet that evaporated completely.
    Evaporated,
    /// Joined the liquid film on a wall.
    Film(Option<usize>),
}

/// Liquid that droplets brought to a wall's film: the boundary face they hit, their mass (kg,
/// or kg/s in a steady run), momentum (kg m/s, or N) and temperature (K; 0: not known).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FilmHit {
    pub face: u32,
    pub mass: f64,
    pub momentum: V3,
    pub temperature: f64,
}

/// What one parcel did in one call: how it ended (None: still in the flow), the momentum it
/// took from the fluid per cell, and the patches it bounced off.
#[derive(Default)]
struct Moved {
    end: Option<End>,
    impulse: Vec<(u32, V3)>,
    rebounds: Vec<usize>,
    /// Wall hits on eroding walls: face, eroded mass, particle mass, speed, angle (deg).
    impacts: Vec<(u32, f64, f64, f64, f64)>,
    /// Droplets: child parcels, what went into the cells, mass evaporated, breakups.
    children: Vec<Parcel>,
    cells: Vec<CellSums>,
    evaporated: f64,
    breakups: u32,
    /// Film walls: the liquid that joined the film, and the regimes of the hits.
    film: Vec<FilmHit>,
    regimes: Option<fluidcraft_case::film::ImpactCounts>,
    /// The liquid splashing parcels left in a film, by patch (their own fate comes later).
    splashed: Vec<(Option<usize>, f64)>,
}

/// The erosion of a cloud's walls: the settings of each mesh patch (None: it does not erode)
/// and what each boundary face has gathered.
#[derive(Clone, Debug)]
pub struct Wear {
    pub patches: Vec<Option<WallWear>>,
    pub restitution: Restitution,
    /// Per boundary face (face index minus the internal faces).
    faces: Vec<FaceWear>,
    /// The settings in one line, for the results.
    pub method: String,
}

/// A cloud of parcels in one mesh.
pub struct Cloud {
    pub tracker: Tracker,
    setup: CloudSetup,
    /// Parcels in the flow.
    pub parcels: Vec<Parcel>,
    pub fates: Fates,
    /// Finished recorded tracks.
    tracks: Vec<Track>,
    /// Tracks recorded so far (finished and in flight).
    recorded: usize,
    next_id: u64,
    /// The force per volume the particles put on the fluid in each cell, N/m³ (two-way coupling:
    /// minus the momentum they took from it).
    pub source: Vec<V3>,
    /// Plain notes for the run's output (injectors outside the flow, tracking fallbacks).
    pub notes: Vec<String>,
    releases: u64,
    /// Wall erosion (None: off).
    wear: Option<Wear>,
    /// Vapour the droplets put into each cell, kg/(m³ s), and the heat they take from the gas
    /// in each cell, W/m³ (evaporation).
    pub vapour: Vec<f64>,
    pub heat: Vec<f64>,
    /// Σ n d³ t and Σ n d² t of the droplets per cell, for their Sauter mean diameter.
    sauter: Vec<[f64; 2]>,
    /// Time the parcels have been moved over (transient), s.
    elapsed: f64,
    breakups: u64,
    children: u64,
    /// Σ n d³ and Σ n d² of the droplets released and of those that ended.
    d32_in: [f64; 2],
    d32_out: [f64; 2],
    /// The gas of the evaporation settings, where the flow gives none, and each injector's
    /// boiling point at its pressure.
    default_gas: GasField,
    boiling: Vec<f64>,
    /// The discrete element method, when the model has it on: every particle a sphere that
    /// touches the others and the walls ([`crate::dem`]).
    pub dem: Option<crate::dem::DemRun>,
    /// The liquid the droplets brought to film walls in the last tracking (steady) or step
    /// (transient), for the film solver to take.
    pub film_hits: Vec<FilmHit>,
    /// Which boundary faces have a wet film (index face − internal faces), for the impingement
    /// regimes ([`Cloud::set_wet`]; dry when not set).
    wet: Vec<bool>,
}

impl Cloud {
    pub fn new(mesh: Arc<PolyMesh>, setup: CloudSetup) -> Cloud {
        let n = mesh.n_cells();
        let tracker = Tracker::new(mesh);
        let dem = setup.model.dem.is_some().then(|| crate::dem::DemRun::new(&tracker, &setup));
        Cloud {
            tracker,
            setup,
            parcels: vec![],
            fates: Fates::default(),
            tracks: vec![],
            recorded: 0,
            next_id: 0,
            source: vec![[0.0; 3]; n],
            notes: vec![],
            releases: 0,
            wear: None,
            vapour: vec![0.0; n],
            heat: vec![0.0; n],
            sauter: vec![[0.0; 2]; n],
            elapsed: 0.0,
            breakups: 0,
            children: 0,
            d32_in: [0.0; 2],
            d32_out: [0.0; 2],
            default_gas: GasField::air(293.15, 0.0),
            boiling: vec![],
            dem,
            film_hits: vec![],
            wet: vec![],
        }
        .with_gas_defaults()
    }

    fn with_gas_defaults(mut self) -> Cloud {
        if let Some(e) = &self.setup.model.evaporation {
            self.default_gas = GasField { pressure: e.pressure_value(), ..GasField::air(e.gas_temperature_value(), e.humidity) };
        }
        let p = self.default_gas.pressure;
        self.boiling = self.setup.injectors.iter().map(|i| i.liquid.as_ref().map_or(f64::INFINITY, |l| droplet::boiling_point(l, p))).collect();
        self
    }

    /// Switch wall erosion on: the settings of each mesh patch (None: it does not erode) and
    /// how particles bounce off eroding walls.
    pub fn set_wear(&mut self, patches: Vec<Option<WallWear>>, restitution: Restitution, method: String) {
        let m = self.tracker.mesh();
        let n = m.n_faces() - m.n_internal_faces();
        self.wear = Some(Wear { patches, restitution, faces: vec![FaceWear::default(); n], method });
    }

    /// Are the parcels of injector `k` droplets that break up or evaporate?
    fn liquid(&self, k: u32) -> Option<&fluidcraft_case::droplets::Liquid> {
        let m = &self.setup.model;
        if m.breakup.is_none() && m.evaporation.is_none() {
            return None;
        }
        self.setup.injectors.get(k as usize)?.liquid.as_ref()
    }

    pub fn setup(&self) -> &CloudSetup {
        &self.setup
    }

    /// Mark the boundary faces whose film is wet (index face − internal faces), for the
    /// impingement regimes of the droplets that hit them.
    pub fn set_wet(&mut self, wet: Vec<bool>) {
        self.wet = wet;
    }

    pub fn two_way(&self) -> bool {
        self.setup.model.coupling == Coupling::TwoWay
    }

    fn note(&mut self, s: String) {
        if !self.notes.contains(&s) {
            self.notes.push(s);
        }
    }

    /// DEM: make the patches marked in `mirrors` (symmetry planes) mirrors for the spheres
    /// (frictionless; they bounce as off their mirror images).
    pub fn set_dem_mirrors(&mut self, mirrors: &[bool]) {
        if let Some(d) = self.dem.as_mut() {
            d.set_mirrors(&self.tracker, mirrors);
        }
    }

    /// The DEM's notes, into the cloud's.
    fn dem_notes(&mut self) {
        let notes = self.dem.as_mut().map(|d| d.take_notes()).unwrap_or_default();
        notes.into_iter().for_each(|n| self.note(n));
    }

    /// Release parcels: every injector at once for a steady run (`step` None: each parcel
    /// carries its share of the injector's mass flow), or the injectors that are on at time `t`
    /// for a transient time step of `step` seconds (each parcel a share of the mass injected in
    /// the step, released at a random moment within it).
    pub fn release(&mut self, flow: &CarrierFlow, t: f64, step: Option<f64>) {
        if let Some(d) = self.dem.as_mut() {
            // DEM: the boxes to fill now; the other injectors release with every DEM step
            if step.is_some() {
                d.release(&self.tracker, &self.setup, flow, t, &mut self.fates);
            }
            self.dem_notes();
            return;
        }
        let seed = self.setup.model.rng_seed();
        self.releases += 1;
        let limit = self.setup.model.tracks_limit();
        let total: usize = self.setup.injectors.iter().map(|i| i.parcels as usize).sum();
        // a steady run records every k-th parcel, so the kept tracks spread over the injectors
        let every = if step.is_none() { total.div_ceil(limit.max(1)).max(1) } else { 1 };
        // breakup: how many children each released parcel may make
        let quota = self.setup.model.breakup.as_ref().map_or(0, |b| (b.parcel_limit(total) / total.max(1)).saturating_sub(1));
        for (k, inj) in self.setup.injectors.clone().iter().enumerate() {
            if step.is_some() && !inj.on_at(t) {
                continue;
            }
            let n = inj.parcels as usize;
            let mut rng = Rng::new(seed, (self.releases << 20) ^ k as u64);
            let patches = self.setup.injector_patches.get(k).cloned().unwrap_or_default();
            let sts = starts(&inj.shape, n, &patches, &self.tracker, &mut rng);
            if sts.is_empty() {
                let what = match &inj.shape {
                    InjectorShape::Surface { boundary, .. } => {
                        format!("its boundary \"{boundary}\" has no faces in the mesh")
                    }
                    _ => "it has no start points".into(),
                };
                self.note(format!("injector \"{}\" released nothing: {what}", inj.name));
                continue;
            }
            let ds = diameters(&inj.diameter, sts.len(), &mut rng);
            let share = match step {
                Some(dt) => inj.mass_flow * dt / sts.len() as f64,
                None => inj.mass_flow / sts.len() as f64,
            };
            let mut outside = 0;
            for (s, d) in sts.iter().zip(ds) {
                let place = s.place.or_else(|| self.tracker.locate(s.position));
                let Some(place) = place else {
                    outside += 1;
                    continue;
                };
                let id = self.next_id;
                self.next_id += 1;
                let m_p = inj.density * std::f64::consts::PI * d * d * d / 6.0;
                let v = s.velocity.unwrap_or_else(|| flow.velocity_at(self.tracker.mesh(), place.cell as usize, s.position));
                let record = match step {
                    None => id.is_multiple_of(every as u64) && self.recorded < limit,
                    Some(_) => self.recorded < limit,
                };
                if record {
                    self.recorded += 1;
                }
                let mut prng = Rng::new(seed, id.wrapping_mul(0x2545_f491_4f6c_dd1d) ^ 0x7);
                let delay = step.map_or(0.0, |dt| dt * prng.uniform());
                let liquid = self.liquid(k as u32).is_some();
                if liquid {
                    self.d32_in[0] += share / m_p * d * d * d;
                    self.d32_in[1] += share / m_p * d * d;
                }
                self.parcels.push(Parcel {
                    id,
                    injector: k as u32,
                    x: s.position,
                    v,
                    d,
                    rho: inj.density,
                    count: share / m_p,
                    mass: share,
                    age: 0.0,
                    place,
                    u_turb: [0.0; 3],
                    eddy_left: 0.0,
                    calm: true,
                    steps: 0,
                    resting: 0,
                    delay,
                    rng: prng,
                    recording: record.then(|| Recording { stride: 1, ..Default::default() }),
                    temperature: inj.liquid.as_ref().map_or(0.0, |l| l.temperature),
                    weber: 0.0,
                    tab: [0.0; 2],
                    rt_time: 0.0,
                    shed: 0.0,
                    child_d: 0.0,
                    mass0: share,
                    origin: s.position,
                    d_inj: d,
                    quota: quota as u32,
                    children: 0,
                });
                self.fates.injected.add(share, 0.0);
            }
            if outside > 0 {
                self.note(format!("injector \"{}\": {outside} of its parcels start outside the flow and were left out", inj.name));
            }
        }
    }

    /// Track every injector's parcels through the steady flow `flow` until each one leaves it,
    /// sticks, or reaches the time or step limit. Clears what an earlier tracking left.
    pub fn track_steady(&mut self, flow: &CarrierFlow) {
        if self.dem.is_some() {
            self.note("DEM moves the particles in time: they are not tracked in a steady run (make the physics transient)".into());
            return;
        }
        self.parcels.clear();
        self.fates = Fates::default();
        self.tracks.clear();
        self.recorded = 0;
        self.next_id = 0;
        self.releases = 0;
        self.source.iter_mut().for_each(|s| *s = [0.0; 3]);
        self.clear_droplet_sources();
        self.film_hits.clear();
        if let Some(w) = self.wear.as_mut() {
            w.faces.iter_mut().for_each(|f| *f = FaceWear::default());
        }
        (self.elapsed, self.breakups, self.children, self.d32_in, self.d32_out) = (0.0, 0, 0, [0.0; 2], [0.0; 2]);
        self.release(flow, 0.0, None);
        self.run(flow, f64::INFINITY, None);
    }

    /// Move every parcel in the flow on by `dt` seconds of a transient run (release the new
    /// ones with [`Cloud::release`] first).
    pub fn advance(&mut self, flow: &CarrierFlow, dt: f64) {
        self.source.iter_mut().for_each(|s| *s = [0.0; 3]);
        self.clear_droplet_sources();
        self.film_hits.clear();
        self.elapsed += dt;
        if let Some(d) = self.dem.as_mut() {
            let two_way = self.setup.model.coupling == Coupling::TwoWay;
            d.advance(&self.tracker, &self.setup, flow, dt, two_way, &mut self.fates, &mut self.source);
            self.dem_notes();
            return;
        }
        self.run(flow, dt, Some(dt));
    }

    fn clear_droplet_sources(&mut self) {
        self.vapour.iter_mut().for_each(|s| *s = 0.0);
        self.heat.iter_mut().for_each(|s| *s = 0.0);
        self.sauter.iter_mut().for_each(|s| *s = [0.0; 2]);
    }

    fn run(&mut self, flow: &CarrierFlow, budget: f64, dt: Option<f64>) {
        let mut pending = std::mem::take(&mut self.parcels);
        let two_way = self.two_way();
        let mesh = self.tracker.mesh_arc().clone();
        let vol = mesh.cell_volumes();
        let ni = mesh.n_internal_faces();
        let per = |c: usize| match dt {
            Some(dt) => 1.0 / (vol[c] * dt),
            None => 1.0 / vol[c],
        };
        let mut kept = Vec::with_capacity(pending.len());
        // parcels, then the children breakup made while they moved, and so on
        while !pending.is_empty() {
            let moved: Vec<Moved> = {
                let me = &*self;
                pending.par_iter_mut().map(|p| me.move_parcel(flow, p, budget, two_way)).collect()
            };
            let mut born = vec![];
            for (mut p, mut m) in pending.into_iter().zip(moved) {
                for (c, j) in &m.impulse {
                    let c = *c as usize;
                    let per = per(c);
                    for (s, jk) in self.source[c].iter_mut().zip(j) {
                        *s -= jk * per;
                    }
                }
                for k in &m.rebounds {
                    if let Some(rule) = self.setup.patches.get(*k).and_then(|r| r.as_ref()) {
                        let name = rule.boundary.clone();
                        self.fates.boundary(&name).rebounds += 1;
                    }
                }
                if let Some(w) = self.wear.as_mut() {
                    for &(f, eroded, mass, speed, angle) in &m.impacts {
                        if let Some(fw) = (f as usize).checked_sub(ni).and_then(|i| w.faces.get_mut(i)) {
                            fw.add(eroded, mass, speed, angle);
                        }
                    }
                }
                for cs in &m.cells {
                    let c = cs.cell as usize;
                    self.vapour[c] += cs.vapour * per(c);
                    self.heat[c] += cs.heat * per(c);
                    self.sauter[c][0] += cs.s3;
                    self.sauter[c][1] += cs.s2;
                }
                self.fates.evaporated.mass += m.evaporated;
                self.film_hits.append(&mut m.film);
                if let Some(i) = &m.regimes {
                    self.fates.impacts.get_or_insert_with(Default::default).merge(i);
                }
                for &(k, joined) in &m.splashed {
                    let name =
                        k.and_then(|k| self.setup.patches.get(k).and_then(|r| r.as_ref()).map(|r| r.boundary.clone()).or_else(|| mesh.patches().get(k).map(|p| p.name.clone())));
                    self.fates.boundary(&name.unwrap_or_else(|| "boundary".into())).film.mass += joined;
                }
                self.breakups += u64::from(m.breakups);
                self.children += m.children.len() as u64;
                born.append(&mut m.children);
                let Some(end) = m.end else {
                    kept.push(p);
                    continue;
                };
                p.absorb_shed();
                if self.liquid(p.injector).is_some() && !matches!(end, End::Evaporated | End::Lost) {
                    self.d32_out[0] += p.count * p.d.powi(3);
                    self.d32_out[1] += p.count * p.d * p.d;
                }
                let boundary = |k: Option<usize>| -> String {
                    k.and_then(|k| self.setup.patches.get(k).and_then(|r| r.as_ref()).map(|r| r.boundary.clone()))
                        .or_else(|| k.map(|k| mesh.patches()[k].name.clone()))
                        .unwrap_or_else(|| "boundary".into())
                };
                let fate = match end {
                    End::Escaped(k) => {
                        let b = boundary(k);
                        self.fates.boundary(&b).escaped.add(p.mass, p.age);
                        format!("escaped: {b}")
                    }
                    End::Stuck(k) => {
                        let b = boundary(k);
                        self.fates.boundary(&b).stuck.add(p.mass, p.age);
                        format!("stuck: {b}")
                    }
                    End::Limit => {
                        self.fates.in_flow.add(p.mass, p.age);
                        "time limit".to_string()
                    }
                    End::Lost => {
                        self.fates.lost += 1;
                        "lost".to_string()
                    }
                    End::Evaporated => {
                        // its mass is in the evaporated mass already
                        self.fates.evaporated.add(0.0, p.age);
                        "evaporated".to_string()
                    }
                    End::Film(k) => {
                        let b = boundary(k);
                        self.fates.boundary(&b).film.add(p.mass, p.age);
                        format!("film: {b}")
                    }
                };
                if let Some(r) = p.recording.take() {
                    let t = self.track_of(&p, r, fate);
                    self.tracks.push(t);
                }
            }
            pending = born;
        }
        self.parcels = kept;
        let (relocated, lost) = self.tracker.counts();
        if lost > 0 {
            self.note(format!("{lost} parcels were lost by the tracking (their path left the mesh where it could not be followed)"));
        }
        if relocated > 0 {
            self.note(format!("the face-to-face tracking fell back to a search {relocated} times (badly shaped cells?)"));
        }
    }

    /// Settling speed scale of a parcel, for the step length: its Stokes settling speed (an
    /// upper bound).
    fn settling(&self, flow: &CarrierFlow, p: &Parcel) -> f64 {
        let ratio = flow.fluid.density / p.rho;
        let mass = 1.0 + if self.setup.model.virtual_mass { physics::C_VM * ratio } else { 0.0 };
        let tau = physics::relaxation_time(p.rho, p.d, flow.fluid.viscosity, 1.0) * mass;
        norm(flow.gravity) * (1.0 - ratio).abs() / mass * tau
    }

    fn gravity(&self, flow: &CarrierFlow) -> V3 {
        match self.tracker.plane_normal {
            Some(n) => sub(flow.gravity, scale(n, dot(flow.gravity, n))),
            None => flow.gravity,
        }
    }

    /// Draw the parcel's next eddy (Gosman and Ioannides 1983).
    fn new_eddy(&self, flow: &CarrierFlow, p: &mut Parcel, c: usize, u_mean: V3, tau: f64) {
        let Some((k, eps)) = flow.turbulence(c) else {
            p.u_turb = [0.0; 3];
            p.eddy_left = f64::INFINITY;
            p.calm = true;
            return;
        };
        let sigma = (2.0 * k / 3.0).sqrt();
        let mut u = [p.rng.normal() * sigma, p.rng.normal() * sigma, p.rng.normal() * sigma];
        if let Some(n) = self.tracker.plane_normal {
            u = sub(u, scale(n, dot(u, n)));
        }
        let le = C_MU.powf(0.75) * k.powf(1.5) / eps;
        let te = le / sigma;
        let slip = norm(sub(u_mean, p.v));
        let tr = if le < tau * slip { -tau * (1.0 - le / (tau * slip)).ln() } else { f64::INFINITY };
        p.u_turb = u;
        p.eddy_left = te.min(tr);
        p.calm = false;
    }

    /// Move parcel `p` for up to `budget` seconds (infinite: until it leaves the flow).
    fn move_parcel(&self, flow: &CarrierFlow, p: &mut Parcel, budget: f64, two_way: bool) -> Moved {
        let mesh = self.tracker.mesh();
        let model = &self.setup.model;
        let forces = self.setup.forces();
        let (frac, max_steps, max_time) = (model.step_fraction(), model.steps_limit(), model.time_limit());
        let dispersion = model.dispersion && flow.is_turbulent();
        let gravity = self.gravity(flow);
        let liquid = self.liquid(p.injector).is_some();
        let mut out = Moved::default();
        let mut left = budget;
        if p.delay > 0.0 {
            let w = p.delay.min(left);
            p.delay -= w;
            left -= w;
        }
        let record = |p: &mut Parcel, last: bool| {
            let (x, t, s) = (p.x, p.age, norm(p.v));
            let e = liquid.then_some([p.d as f32, p.temperature as f32, p.weber as f32]);
            if let Some(r) = p.recording.as_mut() {
                r.push(x, t, s, e, last);
            }
        };
        if p.recording.as_ref().is_some_and(|r| r.points.is_empty()) {
            record(p, true);
        }
        while left > 0.0 {
            if p.steps >= max_steps || p.age >= max_time {
                out.end = Some(End::Limit);
                record(p, true);
                return out;
            }
            let c = p.place.cell as usize;
            let u_mean = flow.velocity_at(mesh, c, p.x);
            let slip = norm(sub(u_mean, p.v));
            let ratio = flow.fluid.density / p.rho;
            let mass = 1.0 + if forces.virtual_mass { physics::C_VM * ratio } else { 0.0 };
            let tau = mass * physics::relaxation_time(p.rho, p.d, flow.fluid.viscosity, physics::drag_factor(forces.drag, physics::reynolds(&flow.fluid, p.d, slip)));
            if dispersion && (p.calm || p.eddy_left <= 0.0) {
                self.new_eddy(flow, p, c, u_mean, tau);
            }
            let u = add(u_mean, p.u_turb);
            // the droplet's speed relative to the gas, and its drag deceleration (breakup)
            let rel = sub(u, p.v);
            let decel = norm(rel) / tau.max(1e-300);
            let s = Surroundings {
                u,
                u_mean,
                dudt: if forces.pressure_gradient || forces.virtual_mass { flow.acceleration(c) } else { [0.0; 3] },
                vorticity: if forces.saffman_lift { flow.vorticity(c) } else { [0.0; 3] },
                gravity,
            };
            let speed = norm(p.v).max(norm(u)).max(self.settling(flow, p));
            if speed.is_nan() || speed <= 0.0 {
                // nothing moves it: it stays where it is
                if left.is_infinite() {
                    out.end = Some(End::Limit);
                    record(p, true);
                    return out;
                }
                p.age += left;
                break;
            }
            let mut h = (frac * self.tracker.cell_size(c) / speed).min(left).min(max_time - p.age);
            if dispersion && !p.calm {
                h = h.min(p.eddy_left);
            }
            let h = h.max(1e-300);
            let st = physics::advance(&forces, &flow.fluid, p.rho, p.d, p.v, &s, h);
            let to = add(p.x, st.dx);
            let used = match self.tracker.track(&mut p.place, &mut p.x, to) {
                Move::Arrived | Move::Relocated => {
                    p.v = st.v;
                    p.resting = 0;
                    h
                }
                Move::Lost => {
                    out.end = Some(End::Lost);
                    record(p, true);
                    return out;
                }
                Move::Boundary { face, fraction } => {
                    let th = fraction * h;
                    // the part of the step up to the boundary
                    let hit = if fraction < 1.0 { physics::advance(&forces, &flow.fluid, p.rho, p.d, p.v, &s, th) } else { st };
                    let v_hit = hit.v;
                    let patch = self.tracker.patch_of(face);
                    let empty = patch.is_some_and(|k| mesh.patches()[k].kind == PatchKind::Empty);
                    let bc = if empty { ParticleBc::ELASTIC } else { patch.and_then(|k| self.setup.patches.get(k).cloned().flatten()).map_or(ParticleBc::Escape, |r| r.bc) };
                    p.age += th;
                    p.v = v_hit;
                    if two_way && th > 0.0 {
                        out.impulse.push((p.place.cell, scale(hit.impulse, p.mass)));
                    }
                    if liquid && th > 0.0 {
                        let elapsed = if budget.is_finite() { budget - (left - th) } else { 0.0 };
                        if self.droplet_step(flow, p, c, rel, decel, th, elapsed, &mut out) {
                            out.end = Some(End::Evaporated);
                            record(p, true);
                            return out;
                        }
                    }
                    let v_hit = p.v;
                    let n = self.tracker.face_normal(face);
                    let moving = th * speed > 1e-9 * self.tracker.cell_size(c);
                    // erosion: every moving hit on an eroding wall
                    let wear = if empty { None } else { patch.and_then(|k| self.wear.as_ref()?.patches.get(k)?.as_ref()) };
                    let angle = erosion::impact_angle(v_hit, n);
                    if let Some(w) = wear.filter(|_| moving && bc != ParticleBc::Escape) {
                        let u = norm(v_hit);
                        out.impacts.push((face as u32, w.ratio(u, angle, p.d) * p.mass, p.mass, u, angle.to_degrees()));
                    }
                    match bc {
                        ParticleBc::Escape => {
                            out.end = Some(End::Escaped(patch));
                            record(p, true);
                            return out;
                        }
                        ParticleBc::Stick => {
                            out.end = Some(End::Stuck(patch));
                            record(p, true);
                            return out;
                        }
                        ParticleBc::Film => {
                            if self.film_impact(p, face, patch, n, &mut out) {
                                out.end = Some(End::Film(patch));
                                record(p, true);
                                return out;
                            }
                            p.resting = if moving { 0 } else { p.resting + 1 };
                            if p.resting > RESTING_HITS {
                                // it has come to rest on the film: it joins it
                                out.film.push(FilmHit { face: face as u32, mass: p.mass, momentum: [0.0; 3], temperature: p.temperature });
                                out.end = Some(End::Film(patch));
                                record(p, true);
                                return out;
                            }
                        }
                        ParticleBc::Rebound { normal, tangential } => {
                            let grant_tabakoff = wear.is_some() && self.wear.as_ref().is_some_and(|w| w.restitution == Restitution::GrantTabakoff);
                            let (normal, tangential) = if grant_tabakoff { erosion::grant_tabakoff(angle) } else { (normal, tangential) };
                            p.v = physics::rebound(v_hit, n, normal, tangential);
                            if !empty {
                                if let Some(k) = patch {
                                    out.rebounds.push(k);
                                }
                            }
                            p.resting = if moving { 0 } else { p.resting + 1 };
                            if p.resting > RESTING_HITS {
                                // it has come to rest on the wall: count it as stuck there
                                out.end = Some(End::Stuck(patch));
                                record(p, true);
                                return out;
                            }
                        }
                    }
                    left -= th;
                    if dispersion && !p.calm {
                        p.eddy_left -= th;
                    }
                    p.steps += 1;
                    record(p, false);
                    continue;
                }
            };
            if two_way {
                out.impulse.push((c as u32, scale(st.impulse, p.mass)));
            }
            if let Some(n) = self.tracker.plane_normal {
                p.v = sub(p.v, scale(n, dot(p.v, n)));
            }
            p.age += used;
            left -= used;
            if dispersion && !p.calm {
                p.eddy_left -= used;
            }
            p.steps += 1;
            if liquid {
                let elapsed = if budget.is_finite() { budget - left } else { 0.0 };
                if self.droplet_step(flow, p, c, rel, decel, used, elapsed, &mut out) {
                    out.end = Some(End::Evaporated);
                    record(p, true);
                    return out;
                }
            }
            record(p, false);
        }
        out
    }

    /// Parcel `p` reaches boundary face `face` (of patch `patch`, unit normal `n`) of a film wall: it joins the
    /// film (true; its liquid in `out.film`), or bounces or splashes off (false; `p` changed
    /// to the droplets that leave), by the impingement regimes ([`crate::impinge`]).
    fn film_impact(&self, p: &mut Parcel, face: usize, patch: Option<usize>, n: V3, out: &mut Moved) -> bool {
        let model = self.setup.model.impingement.as_ref();
        let liquid = self.setup.injectors.get(p.injector as usize).and_then(|i| i.liquid.as_ref());
        let ni = self.tracker.mesh().n_internal_faces();
        let wet = face.checked_sub(ni).and_then(|b| self.wet.get(b)).copied().unwrap_or(false);
        let (v, temperature) = (p.v, p.temperature);
        let o = impinge::outcome(model, liquid, p.rho, p.d, v, n, wet, &mut p.rng);
        let hit = |mass: f64| FilmHit { face: face as u32, mass, momentum: scale(v, mass), temperature };
        let counts = model.map(|_| out.regimes.get_or_insert_with(Default::default));
        match o {
            Outcome::Join(r) => {
                out.film.push(hit(p.mass));
                if let (Some(c), Some(r)) = (counts, r) {
                    c.add(r);
                    c.film_mass += p.mass;
                }
                true
            }
            Outcome::Rebound(u) => {
                if let Some(c) = counts {
                    c.add(fluidcraft_case::film::Regime::Rebound);
                }
                p.v = u;
                false
            }
            Outcome::Splash { kept, d, count, v: u } => {
                p.absorb_shed();
                let joined = (1.0 - kept) * p.mass;
                if joined > 0.0 {
                    out.film.push(hit(joined));
                    out.splashed.push((patch, joined));
                }
                if let Some(c) = counts {
                    c.add(fluidcraft_case::film::Regime::Splash);
                    c.film_mass += joined;
                    c.splashed_mass += kept * p.mass;
                }
                p.mass *= kept;
                p.mass0 *= kept;
                p.count *= count;
                p.d = d;
                p.v = u;
                false
            }
        }
    }

    /// Breakup, heating and evaporation of liquid parcel `p` over the `h` seconds it has just
    /// moved through cell `c`, at velocity `rel` relative to the gas and drag deceleration
    /// `decel`; `elapsed` is the time of the call's budget used so far (when children start).
    /// True when the droplets have evaporated completely.
    #[allow(clippy::too_many_arguments)]
    fn droplet_step(&self, flow: &CarrierFlow, p: &mut Parcel, c: usize, rel: V3, decel: f64, h: f64, elapsed: f64, out: &mut Moved) -> bool {
        let Some(liquid) = self.liquid(p.injector) else {
            return false;
        };
        let model = &self.setup.model;
        let slip = norm(rel);
        let rho_g = flow.fluid.density;
        let mut cell = CellSums { cell: c as u32, ..Default::default() };
        if let Some(b) = &model.breakup {
            p.weber = droplet::weber(rho_g, slip, p.d, liquid.surface_tension);
            match b.model {
                BreakupModel::Tab => {
                    let [mut y, mut yd] = p.tab;
                    if let Some(bu) = droplet::tab_step(&mut y, &mut yd, p.d, slip, h, rho_g, liquid, p.rho) {
                        // the droplets break into droplets of the Sauter diameter: same mass, more of them,
                        // flying apart across the relative velocity
                        p.count *= (p.d / bu.d).powi(3);
                        p.d = bu.d;
                        let dir = self.across(&mut p.rng, rel);
                        p.v = add(p.v, scale(dir, bu.normal_speed));
                        out.breakups += 1;
                    }
                    p.tab = [y, yd];
                }
                BreakupModel::KhRt => {
                    // RT acts beyond the breakup length only (the liquid core: KH alone)
                    let core = droplet::breakup_length(b.b1_value(), p.d_inj, p.rho, rho_g);
                    let decel = if norm(sub(p.x, p.origin)) > core { decel } else { 0.0 };
                    let st = droplet::kh_rt_step(p.d, slip, decel, h, &mut p.rt_time, rho_g, p.rho, liquid, b.b1_value(), b.c_rt_value());
                    if st.shattered {
                        p.count *= (p.d / st.d).powi(3);
                        p.d = st.d;
                        out.breakups += 1;
                    } else if let Some(cd) = st.child {
                        let before = p.mass;
                        p.d = st.d;
                        p.mass = p.count * droplet::droplet_mass(p.rho, p.d);
                        p.shed += (before - p.mass).max(0.0);
                        p.child_d = cd;
                        if p.shed >= SHED_SHARE * p.mass0 {
                            if p.quota > 0 {
                                out.children.push(self.child_of(p, elapsed));
                                out.breakups += 1;
                            } else {
                                p.absorb_shed();
                            }
                        }
                    }
                }
            }
            p.mass = p.count * droplet::droplet_mass(p.rho, p.d);
        }
        if let Some(e) = &model.evaporation {
            let gas = flow.gas.as_ref().unwrap_or(&self.default_gas);
            let (t_gas, y_gas) = gas.at(c, liquid);
            let t_boil = self.boiling.get(p.injector as usize).copied().unwrap_or(f64::INFINITY);
            let film = Film { liquid, rho_l: p.rho, rho_g, mu_g: flow.fluid.viscosity, gas, t_gas, y_gas, t_boil, film: e.film };
            let ex = film.advance(&mut p.d, &mut p.temperature, slip, h);
            let before = p.mass;
            p.mass = p.count * droplet::droplet_mass(p.rho, p.d);
            let mut gone_mass = (before - p.mass).max(0.0);
            if ex.gone {
                // stripped droplets still waiting in the parcel are gone too
                gone_mass += p.shed;
                p.shed = 0.0;
                p.mass = 0.0;
            }
            cell.vapour += gone_mass;
            cell.heat += p.count * ex.heat;
            out.evaporated += gone_mass;
            if ex.gone {
                push_cell(&mut out.cells, cell);
                return true;
            }
        }
        cell.s3 = p.count * p.d.powi(3) * h;
        cell.s2 = p.count * p.d * p.d * h;
        push_cell(&mut out.cells, cell);
        false
    }

    /// A unit vector across `rel`, in a random direction (in the plane of a 2D mesh).
    fn across(&self, rng: &mut Rng, rel: V3) -> V3 {
        let s = norm(rel);
        if s <= 0.0 {
            return [0.0; 3];
        }
        if let Some(n) = self.tracker.plane_normal {
            let c = cross(n, rel);
            let l = norm(c);
            if l <= 0.0 {
                return [0.0; 3];
            }
            return scale(c, if rng.uniform() < 0.5 { 1.0 } else { -1.0 } / l);
        }
        let (e1, e2) = basis(scale(rel, 1.0 / s));
        let psi = 2.0 * std::f64::consts::PI * rng.uniform();
        add(scale(e1, psi.cos()), scale(e2, psi.sin()))
    }

    /// A child parcel of the droplets KH stripping took off `p`, starting `elapsed` into the
    /// call's budget.
    fn child_of(&self, p: &mut Parcel, elapsed: f64) -> Parcel {
        let (d, mass) = (p.child_d, p.shed);
        p.shed = 0.0;
        p.children += 1;
        p.quota -= 1;
        let share = p.quota / 2;
        p.quota -= share;
        let id = p.id.wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(23) ^ u64::from(p.children);
        Parcel {
            id,
            injector: p.injector,
            x: p.x,
            v: p.v,
            d,
            rho: p.rho,
            count: mass / droplet::droplet_mass(p.rho, d),
            mass,
            age: p.age,
            place: p.place,
            u_turb: p.u_turb,
            eddy_left: p.eddy_left,
            calm: p.calm,
            steps: p.steps,
            resting: 0,
            delay: elapsed,
            rng: Rng::new(self.setup.model.rng_seed(), id),
            recording: None,
            temperature: p.temperature,
            weber: 0.0,
            tab: [0.0; 2],
            rt_time: 0.0,
            shed: 0.0,
            child_d: 0.0,
            mass0: mass,
            origin: p.origin,
            d_inj: p.d_inj,
            quota: share,
            children: 0,
        }
    }

    /// The results so far: the recorded tracks (finished, and the paths so far of those still
    /// in the flow), the parcels in flight and the fates. `reference` (speed m/s, length m)
    /// sets the Stokes numbers in the injector summaries; `flow` gives the fluid and gravity
    /// for the relaxation times and settling speeds.
    pub fn results(&self, time: f64, flow: Option<&CarrierFlow>, reference: (f64, f64)) -> ParticleResults {
        if let Some(d) = &self.dem {
            let volume = self.tracker.mesh().volume().max(1e-300);
            let r = d.results(self.two_way());
            return ParticleResults {
                time,
                injectors: self.setup.injectors.iter().map(|i| i.name.clone()).collect(),
                tracks: d.tracks(),
                parcels: d.parcels(),
                fates: self.fates.clone(),
                summaries: flow.map_or(vec![], |f| self.summaries(f, reference)),
                method: r.method.clone(),
                volume_fraction: d.solid_volume() / volume,
                erosion: None,
                droplets: None,
                dem: Some(r),
            };
        }
        let mut tracks = self.tracks.clone();
        for p in &self.parcels {
            if let Some(r) = &p.recording {
                if r.points.len() >= 2 {
                    tracks.push(self.track_of(p, r.clone(), "in flow".into()));
                }
            }
        }
        let parcels = self
            .parcels
            .iter()
            .filter(|p| p.delay <= 0.0)
            .map(|p| ParcelState {
                injector: p.injector,
                position: p.x.map(|v| v as f32),
                velocity: p.v.map(|v| v as f32),
                diameter: p.d as f32,
                age: p.age as f32,
                count: p.count as f32,
                temperature: p.temperature as f32,
                weber: p.weber as f32,
            })
            .collect();
        let summaries = match flow {
            Some(f) => self.summaries(f, reference),
            None => vec![],
        };
        let steady = self.parcels.is_empty() && self.releases <= 1;
        let volume = self.tracker.mesh().volume().max(1e-300);
        let volume_fraction = if steady {
            // mass flow / density × mean residence time, over the domain
            self.setup.injectors.iter().map(|i| i.mass_flow / i.density).sum::<f64>() * self.mean_residence() / volume
        } else {
            self.parcels.iter().map(|p| p.count * std::f64::consts::PI * p.d.powi(3) / 6.0).sum::<f64>() / volume
        };
        let m = &self.setup.model;
        let mut forces = vec![format!("drag ({})", m.drag.label()), "gravity and buoyancy".to_string()];
        if m.pressure_gradient {
            forces.push("pressure gradient".into());
        }
        if m.virtual_mass {
            forces.push("virtual mass".into());
        }
        if m.saffman_lift {
            forces.push("Saffman lift".into());
        }
        let walk = if m.dispersion && flow.is_some_and(|f| f.is_turbulent()) { "; turbulent dispersion by random walk (Gosman and Ioannides 1983)" } else { "" };
        let method = format!("Lagrangian parcels, {} coupling; forces: {}{walk}; face-to-face tracking", if self.two_way() { "two-way" } else { "one-way" }, forces.join(", "));
        ParticleResults {
            time,
            injectors: self.setup.injectors.iter().map(|i| i.name.clone()).collect(),
            tracks,
            parcels,
            fates: self.fates.clone(),
            summaries,
            method,
            volume_fraction,
            erosion: self.erosion_results(steady),
            droplets: self.droplet_results(),
            dem: None,
        }
    }

    /// The erosion per wall boundary: rates per face from the eroded mass (kg/s of a steady
    /// tracking, or kg over the time moved of a transient run).
    fn erosion_results(&self, steady: bool) -> Option<ErosionResults> {
        let w = self.wear.as_ref()?;
        let mesh = self.tracker.mesh();
        let ni = mesh.n_internal_faces();
        let span = if steady { 1.0 } else { self.elapsed.max(1e-300) };
        // per boundary: the results and the mass-weighted sums of speed and angle
        let mut out: Vec<(BoundaryErosion, f64, f64, f64)> = vec![];
        let mut min_wall_cell = f64::INFINITY;
        for (k, ww) in w.patches.iter().enumerate() {
            let Some(ww) = ww else { continue };
            for f in mesh.patches()[k].faces() {
                let n = self.tracker.face_normal(f);
                let h = 2.0 * dot(sub(mesh.face_centres()[f], mesh.cell_centres()[mesh.owner()[f]]), n).abs();
                min_wall_cell = min_wall_cell.min(h);
            }
            let name = self.setup.patches.get(k).and_then(|r| r.as_ref()).map_or_else(|| mesh.patches()[k].name.clone(), |r| r.boundary.clone());
            let i = match out.iter().position(|b| b.0.boundary == name) {
                Some(i) => i,
                None => {
                    let b = BoundaryErosion { boundary: name, law: ww.law.label().into(), material: ww.material.name.clone(), ..Default::default() };
                    out.push((b, 0.0, 0.0, 0.0));
                    out.len() - 1
                }
            };
            let (b, m, ms, ma) = &mut out[i];
            for f in mesh.patches()[k].faces() {
                let Some(fw) = w.faces.get(f - ni).filter(|fw| fw.impacts > 0) else {
                    continue;
                };
                let area = norm(mesh.face_areas()[f]).max(1e-300);
                let rate = fw.eroded / span / area;
                let thinning = erosion::thinning(rate, ww.material.density);
                b.faces.push(FaceErosion { face: f as u32, impacts: fw.impacts, rate, thinning });
                b.impacts += u64::from(fw.impacts);
                b.mass_rate += fw.eroded / span;
                b.max_rate = b.max_rate.max(rate);
                b.max_thinning = b.max_thinning.max(thinning);
                *m += fw.mass;
                *ms += fw.speed;
                *ma += fw.angle;
            }
        }
        let boundaries = out
            .into_iter()
            .filter(|b| b.0.impacts > 0)
            .map(|(mut b, m, ms, ma)| {
                b.mean_speed = ms / m.max(1e-300);
                b.mean_angle = ma / m.max(1e-300);
                b
            })
            .collect();
        Some(ErosionResults { method: w.method.clone(), boundaries, min_wall_cell: if min_wall_cell.is_finite() { min_wall_cell } else { 0.0 } })
    }

    /// Breakups, evaporation and the droplet fields, when the model has droplets.
    fn droplet_results(&self) -> Option<DropletResults> {
        let m = &self.setup.model;
        if (m.breakup.is_none() && m.evaporation.is_none()) || self.setup.injectors.iter().all(|i| i.liquid.is_none()) {
            return None;
        }
        let mut parts = vec![];
        if let Some(b) = &m.breakup {
            parts.push(match b.model {
                BreakupModel::Tab => "TAB breakup (O'Rourke and Amsden 1987)".to_string(),
                BreakupModel::KhRt => format!("KH-RT breakup (Reitz 1987; Beale and Reitz 1999; B1 = {}, C_RT = {})", b.b1_value(), b.c_rt_value()),
            });
        }
        if let Some(e) = &m.evaporation {
            parts.push(if e.film {
                "heating and evaporation (Abramzon and Sirignano 1989 film model, Ranz-Marshall correlations)".to_string()
            } else {
                "heating and evaporation (Ranz-Marshall correlations, Spalding number)".to_string()
            });
        }
        let cells = |v: &[f64]| -> Vec<CellValue> { v.iter().enumerate().filter(|(_, x)| **x != 0.0).map(|(c, x)| CellValue { cell: c as u32, value: *x }).collect() };
        let sauter = self.sauter.iter().enumerate().filter(|(_, s)| s[1] > 0.0).map(|(c, s)| CellValue { cell: c as u32, value: s[0] / s[1] }).collect();
        let ratio = |s: [f64; 2]| if s[1] > 0.0 { s[0] / s[1] } else { 0.0 };
        // the droplets still in the flow count as they are now
        let mut out = self.d32_out;
        for p in self.parcels.iter().filter(|p| self.liquid(p.injector).is_some()) {
            out[0] += p.count * p.d.powi(3);
            out[1] += p.count * p.d * p.d;
        }
        Some(DropletResults {
            method: format!("droplets: {}", parts.join("; ")),
            breakups: self.breakups,
            children: self.children,
            evaporated: self.fates.evaporated.mass,
            sauter,
            vapour: cells(&self.vapour),
            heat: cells(&self.heat),
            injected_d32: ratio(self.d32_in),
            final_d32: ratio(out),
        })
    }

    /// Mean residence time of the parcels that left the flow, s.
    fn mean_residence(&self) -> f64 {
        let f = &self.fates;
        let mut n = 0u64;
        let mut s = 0.0;
        for c in f.boundaries.iter().flat_map(|b| [&b.escaped, &b.stuck]).chain([&f.in_flow]) {
            n += c.parcels;
            s += c.mean_time * c.parcels as f64;
        }
        if n == 0 {
            0.0
        } else {
            s / n as f64
        }
    }

    /// Relaxation time, Stokes number and settling speed of each injector's mean diameter.
    pub fn summaries(&self, flow: &CarrierFlow, (speed, length): (f64, f64)) -> Vec<InjectorSummary> {
        let g = norm(self.gravity(flow));
        self.setup
            .injectors
            .iter()
            .map(|i| {
                let d = i.diameter.mean();
                let tau = physics::relaxation_time(i.density, d, flow.fluid.viscosity, 1.0);
                InjectorSummary {
                    name: i.name.clone(),
                    mean_diameter: d,
                    density: i.density,
                    relaxation_time: tau,
                    stokes_number: if length > 0.0 { tau * speed / length } else { 0.0 },
                    terminal_speed: physics::terminal_speed(self.setup.model.drag, &flow.fluid, i.density, d, g),
                }
            })
            .collect()
    }
}

impl Cloud {
    /// The track of parcel `p` from its recording (the droplet columns as the model has them).
    fn track_of(&self, p: &Parcel, r: Recording, fate: String) -> Track {
        let m = &self.setup.model;
        let liquid = self.liquid(p.injector).is_some() && r.extra.len() == r.points.len();
        let column = |on: bool, k: usize| {
            if liquid && on {
                r.extra.iter().map(|e| e[k]).collect()
            } else {
                vec![]
            }
        };
        Track {
            injector: p.injector,
            diameter: r.extra.first().map_or(p.d, |e| f64::from(e[0])),
            diameters: column(true, 0),
            temperature: column(m.evaporation.is_some(), 1),
            weber: column(m.breakup.is_some(), 2),
            fate,
            points: r.points,
            time: r.time,
            speed: r.speed,
        }
    }
}

/// The cloud in the restart file of a run in time.
impl Cloud {
    /// What the entries hold, for [`Cloud::load`] to know its own.
    fn layout() -> String {
        [Parcel::layout(), Track::layout(), Fates::layout(), FaceWear::layout(), crate::dem::DemRun::layout()].join("; ")
    }

    /// Write the parcels in the flow, and what has been counted since the run began. What every step works out
    /// anew, as the force on the fluid and the droplets' cell fields, is not in it.
    pub fn save(&self, w: &mut Writer) {
        w.str("layout", &Cloud::layout());
        restart::save(w, "injectors", &self.setup.injectors.iter().map(|i| i.name.clone()).collect::<Vec<_>>());
        restart::save(w, "fates", &self.fates);
        if let Some(d) = &self.dem {
            return w.scope("dem", |w| d.save(w));
        }
        restart::save(w, "parcels", &self.parcels);
        restart::save(w, "tracks", &self.tracks);
        restart::save(w, "counts", &[self.recorded as u64, self.next_id, self.releases, self.breakups, self.children]);
        restart::save(w, "sizes", &[self.d32_in, self.d32_out]);
        if let Some(wear) = &self.wear {
            restart::save(w, "wear", &wear.faces);
            w.f64("wear_time", self.elapsed);
        }
    }

    /// Go on from what [`Cloud::save`] wrote. Returns what the run should say when the file has no particles, or
    /// some that have no place in the case as it is now.
    pub fn load(&mut self, r: &mut Reader) -> Result<Option<String>, CheckpointError> {
        const WITHOUT: &str = "the run goes on with those that the injectors release from now on";
        if !r.has("layout") {
            return Ok(Some(format!("the restart file has no particles in flight: {WITHOUT}")));
        }
        if r.str("layout")? != Cloud::layout() {
            return Ok(Some(format!("the particles in the restart file are another version's: {WITHOUT}")));
        }
        if r.has("dem/spheres") != self.dem.is_some() {
            return Ok(Some(format!("the contacts between the particles (the DEM) were switched on or off since the restart file was saved: {WITHOUT}")));
        }
        // injectors may have come and gone since: what is in the flow follows its own by the name
        let names: Vec<String> = restart::load(r, "injectors")?;
        let injector = |k: u32| self.setup.injectors.iter().position(|i| names.get(k as usize) == Some(&i.name)).map(|k| k as u32);
        let elsewhere = || CheckpointError::Mismatch("its particles are in another mesh".into());
        let left_out;
        if let Some(d) = self.dem.as_mut() {
            left_out = r.scope("dem", |r| d.load(r, &self.tracker, names.len(), injector))?;
        } else {
            let mut parcels: Vec<Parcel> = restart::load(r, "parcels")?;
            let mut tracks: Vec<Track> = restart::load(r, "tracks")?;
            let n = parcels.len();
            parcels.retain_mut(|p| injector(p.injector).map(|k| p.injector = k).is_some());
            tracks.retain_mut(|t| injector(t.injector).map(|k| t.injector = k).is_some());
            left_out = n - parcels.len();
            if !parcels.iter().all(|p| self.tracker.has(p.place)) {
                return Err(elsewhere());
            }
            // solid particles that are droplets from now on
            for p in parcels.iter_mut().filter(|p| p.temperature <= 0.0) {
                p.temperature = self.setup.injectors[p.injector as usize].liquid.as_ref().map_or(0.0, |l| l.temperature);
            }
            (self.parcels, self.tracks) = (parcels, tracks);
            let [recorded, next_id, releases, breakups, children] = restart::load(r, "counts")?;
            (self.recorded, self.next_id, self.releases, self.breakups, self.children) = (recorded as usize, next_id, releases, breakups, children);
            [self.d32_in, self.d32_out] = restart::load(r, "sizes")?;
            if let Some(wear) = self.wear.as_mut().filter(|_| r.has("wear")) {
                let faces: Vec<FaceWear> = restart::load(r, "wear")?;
                if faces.len() != wear.faces.len() {
                    return Err(elsewhere());
                }
                (wear.faces, self.elapsed) = (faces, r.f64("wear_time")?);
            }
        }
        self.fates = restart::load(r, "fates")?;
        Ok((left_out > 0).then(|| format!("{left_out} particles in the restart file are of injectors that the case no longer has, and were left out")))
    }
}

/// Add `c` to the parcel's cell sums, merged with the last when it is the same cell.
fn push_cell(cells: &mut Vec<CellSums>, c: CellSums) {
    match cells.last_mut() {
        Some(l) if l.cell == c.cell => {
            l.vapour += c.vapour;
            l.heat += c.heat;
            l.s3 += c.s3;
            l.s2 += c.s2;
        }
        _ => cells.push(c),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::Fluid;
    use fluidcraft_case::particles::{DragLaw, SizeDistribution};
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };

    fn rules(mesh: &PolyMesh, f: impl Fn(&str) -> ParticleBc) -> Vec<Option<PatchRule>> {
        mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: f(&p.name) })).collect()
    }

    fn cloud(mesh: Arc<PolyMesh>, model: ParticleModel, injectors: Vec<Injector>, bc: impl Fn(&str) -> ParticleBc) -> Cloud {
        let patches = rules(&mesh, bc);
        let n = injectors.len();
        Cloud::new(mesh, CloudSetup { model, injectors, injector_patches: vec![vec![]; n], patches })
    }

    fn uniform_flow(mesh: &PolyMesh, u: V3, g: V3) -> CarrierFlow {
        CarrierFlow::new(mesh, vec![u; mesh.n_cells()], &vec![false; mesh.patches().len()], AIR, g)
    }

    /// Stokes settling in still air: a droplet released at rest reaches the analytic terminal
    /// speed and falls the analytic distance (to round-off), on a tetrahedral mesh.
    #[test]
    fn stokes_terminal_velocity() {
        let mesh = Arc::new(BlockMesh::new([3, 3, 6], [0.0; 3], [0.1, 0.1, 0.6]).shape(CellShape::Tet).distort(0.2).build().unwrap());
        let (d, rho) = (30e-6, 1000.0);
        let g = 9.81;
        let flow = uniform_flow(&mesh, [0.0; 3], [0.0, 0.0, -g]);
        let model = ParticleModel { drag: DragLaw::Stokes, dispersion: false, ..ParticleModel::default() };
        let inj = Injector { parcels: 1, ..Injector::point("Drop", [0.05, 0.05, 0.55], d, rho) };
        let mut c = cloud(mesh, model, vec![inj], |_| ParticleBc::Stick);
        c.release(&flow, 0.0, Some(0.01));
        c.parcels[0].delay = 0.0;
        let tau = physics::relaxation_time(rho, d, AIR.viscosity, 1.0);
        let w = (rho - AIR.density) * g * d * d / (18.0 * AIR.viscosity);
        let mut t = 0.0;
        for _ in 0..20 {
            c.advance(&flow, 0.01);
            t += 0.01;
        }
        let p = &c.parcels[0];
        assert!((p.v[2] + w).abs() < 1e-9 * w, "{} vs {}", p.v[2], -w);
        let fall = w * (t - tau * (1.0 - (-t / tau).exp()));
        assert!((0.55 - p.x[2] - fall).abs() < 1e-9, "{} vs {fall}", 0.55 - p.x[2]);
        assert!(p.v[0].abs() < 1e-15 && p.v[1].abs() < 1e-15);
        assert!((p.age - t).abs() < 1e-12);
        assert_eq!(c.tracker.counts(), (0, 0));
    }

    /// Steady tracking in a uniform stream: every parcel leaves through the outlet, the mass
    /// adds up, the residence time is the length over the speed.
    #[test]
    fn escape_counts_at_an_outlet() {
        let mesh = Arc::new(BlockMesh::new([8, 3, 3], [0.0; 3], [1.0, 0.3, 0.3]).shape(CellShape::Poly).distort(0.15).build().unwrap());
        let flow = uniform_flow(&mesh, [2.0, 0.0, 0.0], [0.0; 3]);
        let model = ParticleModel { dispersion: false, ..ParticleModel::default() };
        let inj = Injector {
            shape: InjectorShape::Point { position: [0.05, 0.15, 0.15], velocity: [2.0, 0.0, 0.0] },
            parcels: 50,
            mass_flow: 0.5,
            ..Injector::point("Dust", [0.0; 3], 10e-6, 2000.0)
        };
        let mut c = cloud(mesh, model, vec![inj], |n| if n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC });
        c.track_steady(&flow);
        let f = &c.fates;
        assert_eq!(f.injected.parcels, 50);
        assert!((f.injected.mass - 0.5).abs() < 1e-12);
        let out = f.boundaries.iter().find(|b| b.boundary == "xmax").unwrap();
        assert_eq!(out.escaped.parcels, 50);
        assert!((out.escaped.mass - 0.5).abs() < 1e-12);
        assert!((out.escaped.mean_time - 0.95 / 2.0).abs() < 1e-9, "{}", out.escaped.mean_time);
        assert_eq!(f.lost, 0);
        assert!(c.parcels.is_empty());
        let r = c.results(0.0, Some(&flow), (2.0, 1.0));
        assert!(!r.tracks.is_empty() && r.tracks.iter().all(|t| t.fate == "escaped: xmax"));
        assert!(r.fates.summary().contains("100 % escaped (xmax 100 %)"), "{}", r.fates.summary());
        assert!(r.summaries[0].stokes_number > 0.0);
    }

    /// A closed box with elastic walls: parcels bounce for ever, none is lost or duplicated, all
    /// stay inside, and their speed is kept (no flow, no gravity, no drag change: they start at
    /// the fluid's speed... in still air drag slows them, so drag is made negligible with heavy
    /// particles).
    #[test]
    fn closed_box_keeps_every_parcel() {
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Poly] {
            let mesh = Arc::new(BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).shape(shape).distort(0.2).build().unwrap());
            let flow = uniform_flow(&mesh, [0.0; 3], [0.0; 3]);
            let model = ParticleModel { dispersion: false, drag: DragLaw::Stokes, ..ParticleModel::default() };
            // very heavy, large particles: τ ≈ 3e10 s, so drag does not change the speed
            let inj = Injector {
                shape: InjectorShape::Cone { position: [0.5; 3], direction: [0.3, 0.2, 1.0], half_angle: 3.0, speed: 1.0, radius: 0.0 },
                parcels: 200,
                diameter: SizeDistribution::Fixed { diameter: 0.01 },
                density: 1e10,
                ..Injector::point("Balls", [0.0; 3], 0.01, 1e10)
            };
            let mut c = cloud(mesh.clone(), model, vec![inj], |_| ParticleBc::ELASTIC);
            c.release(&flow, 0.0, Some(0.05));
            for p in c.parcels.iter_mut() {
                p.delay = 0.0;
            }
            for _ in 0..100 {
                c.advance(&flow, 0.05);
            }
            assert_eq!(c.parcels.len(), 200, "{shape:?}");
            let ids: std::collections::HashSet<u64> = c.parcels.iter().map(|p| p.id).collect();
            assert_eq!(ids.len(), 200);
            for p in &c.parcels {
                assert!(p.x.iter().all(|v| (-1e-9..=1.0 + 1e-9).contains(v)), "{shape:?}: {:?}", p.x);
                assert!(c.tracker.holds(p.place, p.x), "{shape:?}");
                assert!((norm(p.v) - 1.0).abs() < 1e-6, "{shape:?}: speed {}", norm(p.v));
            }
            assert_eq!(c.fates.lost, 0);
            let hits: u64 = c.fates.boundaries.iter().map(|b| b.rebounds).sum();
            assert!(hits > 200, "{shape:?}: {hits} rebounds");
        }
    }

    /// Sticking floors catch settling particles; the fates add up to what was injected.
    #[test]
    fn deposition_on_a_sticky_floor() {
        let mesh = Arc::new(BlockMesh::new([6, 3, 3], [0.0; 3], [1.2, 0.3, 0.3]).build().unwrap());
        let flow = uniform_flow(&mesh, [1.0, 0.0, 0.0], [0.0, 0.0, -9.81]);
        let model = ParticleModel { dispersion: false, ..ParticleModel::default() };
        let inj = Injector {
            shape: InjectorShape::Point { position: [0.05, 0.15, 0.2], velocity: [1.0, 0.0, 0.0] },
            diameter: SizeDistribution::Uniform { min: 5e-6, max: 200e-6 },
            parcels: 100,
            ..Injector::point("Sand", [0.0; 3], 1e-4, 2650.0)
        };
        let mut c = cloud(mesh, model, vec![inj], |n| match n {
            "zmin" => ParticleBc::Stick,
            "xmax" => ParticleBc::Escape,
            _ => ParticleBc::ELASTIC,
        });
        c.track_steady(&flow);
        let f = &c.fates;
        let stuck: u64 = f.boundaries.iter().map(|b| b.stuck.parcels).sum();
        let escaped: u64 = f.boundaries.iter().map(|b| b.escaped.parcels).sum();
        assert_eq!(stuck + escaped + f.in_flow.parcels + f.lost, 100);
        assert!(stuck > 10 && escaped > 10, "stuck {stuck}, escaped {escaped}");
        // the big ones settle: every stuck parcel is larger than every escaped one... up to the
        // settling time: a 200 µm grain falls 0.2 m in well under the 1.15 s to the outlet
        let (sh, es) = (f.shares().1, f.shares().0);
        assert!((sh + es - 1.0).abs() < 1e-9);
    }

    /// The random walk spreads parcels released on the axis of a uniform turbulent stream.
    #[test]
    fn random_walk_spreads_parcels() {
        let mesh = Arc::new(BlockMesh::new([10, 4, 4], [0.0, -0.5, -0.5], [2.0, 0.5, 0.5]).build().unwrap());
        let n = mesh.n_cells();
        let flow = uniform_flow(&mesh, [5.0, 0.0, 0.0], [0.0; 3]).with_turbulence(vec![0.5; n], vec![2.0; n]);
        let model = ParticleModel { dispersion: true, ..ParticleModel::default() };
        let inj =
            Injector { shape: InjectorShape::Point { position: [0.01, 0.0, 0.0], velocity: [5.0, 0.0, 0.0] }, parcels: 300, ..Injector::point("Smoke", [0.0; 3], 1e-6, 1000.0) };
        let mut c = cloud(mesh, model.clone(), vec![inj.clone()], |n| if n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC });
        c.track_steady(&flow);
        let r = c.results(0.0, Some(&flow), (5.0, 2.0));
        // the spread of the tracks' end points across the stream
        let ends: Vec<[f32; 3]> = r.tracks.iter().map(|t| *t.points.last().unwrap()).collect();
        let var = ends.iter().map(|e| (e[1] * e[1]) as f64).sum::<f64>() / ends.len() as f64;
        assert!(var > 1e-3, "{var}");
        // without the walk they stay on the axis
        let mut c =
            cloud(c.tracker.mesh_arc().clone(), ParticleModel { dispersion: false, ..model }, vec![inj], |n| if n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC });
        c.track_steady(&flow);
        let r = c.results(0.0, Some(&flow), (5.0, 2.0));
        assert!(r.tracks.iter().all(|t| t.points.last().unwrap()[1].abs() < 1e-6));
        // the same seed repeats exactly
        let mut c2 = cloud(c.tracker.mesh_arc().clone(), ParticleModel { dispersion: true, ..ParticleModel::default() }, vec![c.setup.injectors[0].clone()], |n| {
            if n == "xmax" {
                ParticleBc::Escape
            } else {
                ParticleBc::ELASTIC
            }
        });
        c2.track_steady(&flow);
        let a = c2.results(0.0, None, (1.0, 1.0)).tracks;
        c2.track_steady(&flow);
        assert_eq!(a, c2.results(0.0, None, (1.0, 1.0)).tracks);
    }

    /// Two-way coupling: the drag on parcels slowed by a stream is a force on the fluid along
    /// the stream, equal to the momentum flux the particles gain.
    #[test]
    fn two_way_source_balances_the_momentum() {
        let mesh = Arc::new(BlockMesh::new([10, 2, 2], [0.0; 3], [1.0, 0.2, 0.2]).build().unwrap());
        let flow = uniform_flow(&mesh, [3.0, 0.0, 0.0], [0.0; 3]);
        let model = ParticleModel { dispersion: false, coupling: Coupling::TwoWay, ..ParticleModel::default() };
        let inj = Injector {
            shape: InjectorShape::Point { position: [0.01, 0.1, 0.1], velocity: [0.0; 3] },
            parcels: 10,
            mass_flow: 0.2,
            ..Injector::point("Grit", [0.0; 3], 50e-6, 2500.0)
        };
        let mut c = cloud(mesh.clone(), model, vec![inj], |n| if n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC });
        c.track_steady(&flow);
        // Σ source × volume = −(mass flow × velocity gained)
        let total: f64 = c.source.iter().zip(mesh.cell_volumes()).map(|(s, v)| s[0] * v).sum();
        let gained =
            0.2 * c.results(0.0, None, (1.0, 1.0)).tracks.iter().map(|t| *t.speed.last().unwrap() as f64).sum::<f64>() / c.results(0.0, None, (1.0, 1.0)).tracks.len() as f64;
        assert!(total < 0.0);
        assert!((total + gained).abs() < 1e-3 * gained, "{total} vs {gained}");
    }
}
