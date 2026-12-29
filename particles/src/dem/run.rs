// SPDX-License-Identifier: AGPL-3.0-or-later
//! The DEM in a run: the spheres the injectors release, the boxes they fill, the forces of the
//! flow on them and theirs on the flow, and what the run gives back.
//!
//! * Injection: with the DEM every computed particle is one real sphere. An injector releases
//!   as many as its mass flow brings in each DEM step (the share of a sphere left over waits
//!   for the next step). A new sphere enters only where it touches no other sphere and no wall;
//!   until then it waits at its injector (a point injector releases one sphere at a time, as
//!   fast as they make room for each other).
//! * Filling a box ([`InjectorShape::Fill`]): random sequential insertion, the largest spheres
//!   first, each at the first of many random places where it touches nothing; it jams at about
//!   38 % of the volume (Torquato, Uche and Stillinger 2006, Phys. Rev. E 74, 061308). The
//!   spheres then settle under gravity without the flow, until they have fallen the box's
//!   height and their kinetic energy has died away, so the run starts from a packed bed. In an
//!   empty domain no sphere leaves while they settle: the openings are closed until they rest.
//! * The flow's forces: drag, buoyancy and (when the model has them) the pressure gradient and
//!   Saffman lift. The flow solver's velocity u is taken as the superficial velocity (the flow
//!   rate per area of the mixture), so the slip that drives the drag is w = u − ε v with ε the
//!   fluid's volume fraction in the sphere's cell, and the drag is that of Di Felice (1994),
//!   "The voidage function for fluid-particle interaction systems", Int. J. Multiphase Flow
//!   20(1), 153–159: F = 3π μ d f(Re) ε^{−χ} w with Re = ρ d |w| / μ, f the drag law's factor
//!   C_D Re / 24 and χ = 3.7 − 0.65 exp(−(1.5 − log₁₀ Re)² / 2). ε is counted per cell by
//!   the particle centroid method (each sphere wholly in the cell of its centre), never below
//!   the voidage of random close packing, 0.36 (Scott and Kilgour 1969, "The density of random
//!   close packing of spheres", J. Phys. D 2, 863–866). Without the voidage correction ε = 1.
//! * Two-way coupling: the momentum the drag gives the spheres in each cell is taken from the
//!   fluid there (Crowe, Sharma and Stock 1977, the particle-source-in-cell method). The flow
//!   equations themselves keep no volume fraction (the fluid is not displaced by the spheres),
//!   which is right for dilute flow and an approximation in a packed bed.

use super::contact::Material;
use super::{Engine, Fate, Particle, Pull, PullFn, Side};
use crate::cloud::{CloudSetup, Recording};
use crate::flow::CarrierFlow;
use crate::inject::{diameters, starts};
use crate::physics::{drag_factor, reynolds, saffman_lift};
use crate::restart::{self, stored, Stored};
use crate::rng::Rng;
use crate::track::{Place, Tracker};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::dem::{rayleigh_time, Dem, DemMaterial, DemResults, WallLoad};
use fluidcraft_case::droplets::CellValue;
use fluidcraft_case::particles::{Fates, Injector, InjectorShape, ParcelState, ParticleBc, Track};
use fluidcraft_mesh::geom::{add, dot, norm, scale, sub, V3};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;

/// The fluid volume fraction is never taken below random close packing's.
pub const MIN_VOIDAGE: f64 = 0.36;
/// Places tried for each sphere of a box fill before it is left out.
const FILL_TRIES: usize = 2000;
/// Most spheres at once in a run; injectors wait beyond it.
pub const MAX_PARTICLES: usize = 500_000;
/// Most DEM steps in one flow step.
pub const MAX_SUBSTEPS: u64 = 1_000_000;
/// Most waiting spheres tried each DEM step.
const TRIES_PER_STEP: usize = 256;

/// A sphere waiting at its injector for room.
#[derive(Clone, Copy, Debug)]
struct Waiting {
    injector: u32,
    d: f64,
}

stored!(Waiting { injector, d });

/// One row of the run's history (the CSV).
#[derive(Clone, Debug, Default)]
struct Sample {
    time: f64,
    particles: u64,
    contacts: u64,
    wall_contacts: u64,
    kinetic: f64,
    rotational: f64,
    max_overlap: f64,
    waiting: u64,
    /// Mean force on each wall boundary over the flow step, N.
    walls: Vec<V3>,
}

stored!(Sample { time, particles, contacts, wall_contacts, kinetic, rotational, max_overlap, waiting, walls });

/// Spheres placed so far, hashed by bins at least one largest diameter wide, to find room for
/// a new one.
struct Occupancy {
    inv: f64,
    bins: HashMap<[i64; 3], Vec<(V3, f64)>>,
}

impl Occupancy {
    fn new(width: f64) -> Occupancy {
        Occupancy { inv: 1.0 / width.max(1e-300), bins: HashMap::new() }
    }

    fn key(&self, x: V3) -> [i64; 3] {
        x.map(|c| (c * self.inv).floor() as i64)
    }

    fn add(&mut self, x: V3, r: f64) {
        self.bins.entry(self.key(x)).or_default().push((x, r));
    }

    /// Does a sphere of radius `r` at `x` touch none of the spheres placed?
    fn free(&self, x: V3, r: f64) -> bool {
        let b = self.key(x);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(v) = self.bins.get(&[b[0] + dx, b[1] + dy, b[2] + dz]) {
                        if v.iter().any(|(y, s)| norm(sub(x, *y)) < r + s) {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }
}

/// The DEM of a cloud: the engine and what a run needs round it.
pub struct DemRun {
    pub engine: Engine,
    pub settings: Dem,
    /// Each injector's particle material (an index into the engine's materials).
    materials: Vec<u16>,
    /// The case boundary of each mesh patch.
    boundaries: Vec<Option<String>>,
    /// The wall boundaries, for the wall loads (in the order of the CSV's columns).
    wall_names: Vec<String>,
    /// The largest DEM step, s, and the Rayleigh time it follows from.
    pub time_step: f64,
    pub rayleigh: f64,
    /// DEM steps in the last flow step and its length, s.
    substeps: u64,
    last_dt: f64,
    /// Start of the flow step under way, s.
    t0: f64,
    waiting: Vec<Waiting>,
    /// Per injector: mass owed to the flow (released at the next DEM steps), kg; the diameter
    /// of its next sphere; whether its box was filled.
    owed: Vec<f64>,
    next_d: Vec<Option<f64>>,
    filled: Vec<bool>,
    next_id: u64,
    recordings: HashMap<u64, Recording>,
    recorded: usize,
    tracks_limit: usize,
    /// Finished tracks.
    tracks: Vec<Track>,
    /// The smallest cell's size over the largest sphere's diameter.
    cell_diameters: f64,
    /// The fluid's volume fraction in each cell (for the drag) and the spheres' (unclamped).
    voidage: Vec<f64>,
    solids: Vec<f64>,
    history: Vec<Sample>,
    rng: Rng,
    notes: Vec<String>,
}

/// The index of `m` in `list`, added when missing.
fn index_of(list: &mut Vec<DemMaterial>, m: &DemMaterial) -> u16 {
    match list.iter().position(|x| x == m) {
        Some(i) => i as u16,
        None => {
            list.push(m.clone());
            (list.len() - 1) as u16
        }
    }
}

impl DemRun {
    /// The DEM of cloud setup `setup` on the tracker's mesh: the particle material of each
    /// injector, the wall material of each wall, and the DEM step.
    pub fn new(tracker: &Tracker, setup: &CloudSetup) -> DemRun {
        let settings = setup.model.dem.clone().unwrap_or_default();
        let mut mats = vec![settings.particles.clone()];
        let materials: Vec<u16> = setup.injectors.iter().map(|i| i.material.as_ref().map_or(0, |m| index_of(&mut mats, m))).collect();
        let mut wmats = vec![settings.wall.clone()];
        let mesh = tracker.mesh();
        let mut sides = Vec::with_capacity(mesh.patches().len());
        let mut boundaries = Vec::with_capacity(mesh.patches().len());
        let mut wall_names: Vec<String> = vec![];
        for (k, p) in mesh.patches().iter().enumerate() {
            let rule = setup.patches.get(k).and_then(|r| r.as_ref());
            boundaries.push(rule.map(|r| r.boundary.clone()));
            let side = match rule {
                _ if p.kind == PatchKind::Empty => Side::Empty,
                None => Side::Open,
                Some(r) => {
                    let w = index_of(&mut wmats, settings.wall_material(&r.boundary));
                    match r.bc {
                        ParticleBc::Escape => Side::Open,
                        // DEM spheres on a film wall stick to it (they do not join the film)
                        ParticleBc::Stick | ParticleBc::Film => Side::Sticky(w),
                        ParticleBc::Rebound { .. } => Side::Wall(w),
                    }
                }
            };
            if matches!(side, Side::Wall(_) | Side::Sticky(_)) {
                let name = rule.map_or_else(|| p.name.clone(), |r| r.boundary.clone());
                if !wall_names.contains(&name) {
                    wall_names.push(name);
                }
            }
            sides.push(side);
        }
        let rayleigh = setup
            .injectors
            .iter()
            .zip(&materials)
            .map(|(i, &m)| {
                let mat = &mats[m as usize];
                rayleigh_time(0.5 * i.diameter.range().0, i.density, mat.shear_modulus(), mat.poisson)
            })
            .fold(f64::INFINITY, f64::min);
        let time_step = if settings.time_step > 0.0 { settings.time_step } else { settings.rayleigh_share() * rayleigh };
        let engine = Engine::new(mesh, sides, mats.iter().map(Material::from).collect(), wmats.iter().map(Material::from).collect());
        let n = setup.injectors.len();
        // cell size: the cube root of its volume, or in 2D the square root of its area
        let depth = engine.plane_normal.map(|n| {
            let (lo, hi) = mesh.bounds();
            dot(sub(hi, lo), n).abs()
        });
        let cell = mesh.cell_volumes().iter().map(|v| depth.filter(|t| *t > 0.0).map_or(v.cbrt(), |t| (v / t).sqrt())).fold(f64::INFINITY, f64::min);
        let d_max = setup.injectors.iter().map(|i| i.diameter.range().1).fold(0.0, f64::max);
        let cell_diameters = if d_max > 0.0 && cell.is_finite() { cell / d_max } else { 0.0 };
        DemRun {
            engine,
            materials,
            boundaries,
            wall_names,
            time_step,
            rayleigh,
            substeps: 0,
            last_dt: 0.0,
            t0: 0.0,
            waiting: vec![],
            owed: vec![0.0; n],
            next_d: vec![None; n],
            filled: vec![false; n],
            next_id: 0,
            recordings: HashMap::new(),
            recorded: 0,
            tracks_limit: setup.model.tracks_limit(),
            tracks: vec![],
            cell_diameters,
            voidage: vec![1.0; mesh.n_cells()],
            solids: vec![0.0; mesh.n_cells()],
            history: vec![],
            rng: Rng::new(setup.model.rng_seed(), 0xD3_0000),
            notes: vec![],
            settings,
        }
    }

    /// Make the patches marked in `mirrors` (symmetry planes) mirrors: frictionless planes the
    /// spheres bounce off as off their mirror images.
    pub fn set_mirrors(&mut self, tracker: &Tracker, mirrors: &[bool]) {
        let mut sides = self.engine.sides.clone();
        let mut changed = false;
        for (s, m) in sides.iter_mut().zip(mirrors) {
            if *m && *s != Side::Empty && *s != Side::Mirror {
                *s = Side::Mirror;
                changed = true;
            }
        }
        if changed {
            self.engine.set_sides(tracker.mesh(), sides);
        }
    }

    /// Notes since the last call (boxes not filled, injectors held back).
    pub fn take_notes(&mut self) -> Vec<String> {
        std::mem::take(&mut self.notes)
    }

    fn note(&mut self, s: String) {
        if !self.notes.contains(&s) {
            self.notes.push(s);
        }
    }

    /// Start of a flow step at time `t`: the injectors that fill a box and are on fill it now
    /// (and let it settle).
    pub fn release(&mut self, tracker: &Tracker, setup: &CloudSetup, flow: &CarrierFlow, t: f64, fates: &mut Fates) {
        self.t0 = t;
        // spheres already on their way must not meet a wall across an opening they are passing
        let empty = self.engine.particles.is_empty();
        for (k, inj) in setup.injectors.iter().enumerate() {
            let InjectorShape::Fill { min, max, settle } = inj.shape else {
                continue;
            };
            if self.filled[k] || !inj.on_at(t) {
                continue;
            }
            self.filled[k] = true;
            // a bed that settles does so with the openings closed, from its placing on: or a silo's
            // orifice drains it before the run starts, and a sphere placed across an opening would
            // start deep in the wall that closes it
            let sides = self.engine.sides.clone();
            let shut = settle && empty && sides.contains(&Side::Open);
            if shut {
                self.engine.set_sides(tracker.mesh(), sides.iter().map(|s| if *s == Side::Open { Side::Wall(0) } else { *s }).collect());
            }
            let placed = self.fill(k, inj, min, max, tracker, setup, fates);
            if placed > 0 && settle {
                self.settle(inj, min, max, tracker, flow, shut, fates);
            }
            if shut {
                self.engine.set_sides(tracker.mesh(), sides);
            }
        }
    }

    /// A new sphere of injector `k` (density `rho`), diameter `d`, at `x` with velocity `v`, in
    /// the place the tracker found.
    fn sphere(&self, k: usize, rho: f64, d: f64, x: V3, v: V3, place: Place) -> Particle {
        let m = rho * std::f64::consts::PI * d * d * d / 6.0;
        Particle { id: 0, injector: k as u32, material: self.materials[k], x, v, w: [0.0; 3], r: 0.5 * d, m, rho, place, age: 0.0 }
    }

    /// Add sphere `p` (numbered here), its track recorded while there are tracks to keep.
    fn add(&mut self, mut p: Particle, fates: &mut Fates) {
        p.id = self.next_id;
        self.next_id += 1;
        if self.recorded < self.tracks_limit {
            self.recorded += 1;
            let mut r = Recording::new();
            r.push(p.x, 0.0, norm(p.v), None, false);
            self.recordings.insert(p.id, r);
        }
        fates.injected.add(p.m, 0.0);
        self.engine.add(p);
    }

    /// The spheres placed, for finding room for new ones of diameter up to `d_new`.
    fn occupancy(&self, d_new: f64) -> Occupancy {
        let r_max = self.engine.particles.iter().map(|p| p.r).fold(0.5 * d_new, f64::max);
        let mut o = Occupancy::new(2.0 * r_max);
        for p in &self.engine.particles {
            o.add(p.x, p.r);
        }
        o
    }

    /// `x` moved onto the middle plane of a 2D mesh.
    fn in_plane(&self, tracker: &Tracker, x: V3) -> V3 {
        match self.engine.plane_normal {
            Some(n) => {
                let (lo, hi) = tracker.mesh().bounds();
                let mid = scale(add(lo, hi), 0.5);
                sub(x, scale(n, dot(sub(x, mid), n)))
            }
            None => x,
        }
    }

    /// Fill box (`min`, `max`) with injector `k`'s spheres by random sequential insertion,
    /// largest first. Returns how many found room.
    #[allow(clippy::too_many_arguments)]
    fn fill(&mut self, k: usize, inj: &Injector, min: V3, max: V3, tracker: &Tracker, setup: &CloudSetup, fates: &mut Fates) -> usize {
        let n = (inj.parcels as usize).min(MAX_PARTICLES.saturating_sub(self.engine.particles.len()));
        let mut rng = Rng::new(setup.model.rng_seed(), 0xF1_0000 ^ k as u64);
        let mut ds = diameters(&inj.diameter, n, &mut rng);
        ds.sort_by(|a, b| b.total_cmp(a));
        let mut occ = self.occupancy(ds.first().copied().unwrap_or(0.0));
        let mut placed = 0;
        for d in ds {
            let r = 0.5 * d;
            let mut done = false;
            for _ in 0..FILL_TRIES {
                let x: V3 = std::array::from_fn(|a| {
                    let (lo, hi) = (min[a] + r, max[a] - r);
                    if hi > lo {
                        lo + rng.uniform() * (hi - lo)
                    } else {
                        0.5 * (min[a] + max[a])
                    }
                });
                let x = self.in_plane(tracker, x);
                if !occ.free(x, r) || self.engine.hits_wall(x, r) {
                    continue;
                }
                let Some(place) = tracker.locate(x) else {
                    continue;
                };
                occ.add(x, r);
                let p = self.sphere(k, inj.density, d, x, [0.0; 3], place);
                self.add(p, fates);
                done = true;
                break;
            }
            placed += usize::from(done);
        }
        let asked = inj.parcels as usize;
        if placed < asked {
            self.note(format!(
                "injector \"{}\" placed {placed} of its {asked} particles in its box: there was no room for the rest (random insertion fills about {:.0} % of a box; make the box larger or ask for fewer)",
                inj.name,
                100.0 * fluidcraft_case::dem::INSERTION_LIMIT
            ));
        }
        placed
    }

    /// Let the spheres settle under gravity alone (no flow) until they have had the time to
    /// fall the height of the injector's box and their motion has died away (the rms speed
    /// below 1 % of √(g d)), at most twenty fall times; then they start the run at rest.
    /// (Spin about the contact normal is left out of the test: no torque resists it, so a
    /// sphere on the floor may keep turning on the spot.) `shut`: the openings are closed for
    /// it ([`Self::release`]), which the note says.
    #[allow(clippy::too_many_arguments)]
    fn settle(&mut self, inj: &Injector, min: V3, max: V3, tracker: &Tracker, flow: &CarrierFlow, shut: bool, fates: &mut Fates) {
        let mut g = flow.gravity;
        if let Some(n) = self.engine.plane_normal {
            g = sub(g, scale(n, dot(g, n)));
        }
        let gm = norm(g);
        if gm <= 0.0 {
            self.note(format!("injector \"{}\": there is no gravity, so its particles stay where they were placed in the box", inj.name));
            return;
        }
        let height: f64 = (0..3).map(|a| (g[a] / gm).abs() * (max[a] - min[a])).sum();
        let fall = (2.0 * height / gm).sqrt();
        let h = self.time_step.min(fall / 50.0);
        let (t_min, t_max) = (fall, 20.0 * fall);
        let max_steps = (t_max / h).ceil() as u64;
        self.engine.gravity = flow.gravity;
        let mut t = 0.0;
        let mut steps = 0u64;
        let mut settled = false;
        while steps < max_steps.min(MAX_SUBSTEPS * 20) {
            let gone = self.engine.step(tracker, h, None, false);
            self.finish(gone, fates);
            t += h;
            steps += 1;
            if t >= t_min && steps.is_multiple_of(50) {
                let scale_e: f64 = self.engine.particles.iter().map(|p| 0.5 * p.m * gm * p.diameter()).sum();
                if self.engine.kinetic_energy().0 <= 1e-4 * scale_e {
                    settled = true;
                    break;
                }
            }
        }
        for p in &mut self.engine.particles {
            p.age = 0.0;
            if settled {
                (p.v, p.w) = ([0.0; 3], [0.0; 3]);
            }
        }
        self.engine.clear_counters();
        self.engine.counters.passes = 0;
        let shut = if shut { ", with the openings closed so that none left through them" } else { "" };
        self.note(if settled {
            format!("injector \"{}\": its particles settled into a packed bed in {t:.3} s of DEM time ({steps} DEM steps) before the run{shut}", inj.name)
        } else {
            format!("injector \"{}\": its particles were still moving after {t:.3} s of settling ({steps} DEM steps){shut}; the run starts from there", inj.name)
        });
    }

    /// The fluid volume fraction per cell from the spheres' centres.
    fn update_voidage(&mut self, tracker: &Tracker) {
        let vol = tracker.mesh().cell_volumes();
        self.solids.iter_mut().for_each(|s| *s = 0.0);
        for p in &self.engine.particles {
            self.solids[p.place.cell as usize] += p.volume();
        }
        for ((s, e), v) in self.solids.iter_mut().zip(self.voidage.iter_mut()).zip(vol) {
            *s /= v.abs().max(1e-300);
            *e = (1.0 - *s).clamp(MIN_VOIDAGE, 1.0);
        }
    }

    /// Spheres the mass flows of the point, cone and surface injectors owe over a DEM step of
    /// `h` seconds at time `t`, into the waiting line; then as many waiting spheres as find
    /// room enter.
    #[allow(clippy::too_many_arguments)]
    fn inject(&mut self, tracker: &Tracker, setup: &CloudSetup, flow: &CarrierFlow, t: f64, h: f64, fates: &mut Fates) {
        for (k, inj) in setup.injectors.iter().enumerate() {
            if matches!(inj.shape, InjectorShape::Fill { .. }) || !inj.on_at(t) || inj.mass_flow <= 0.0 {
                continue;
            }
            self.owed[k] += inj.mass_flow * h;
            loop {
                let d = match self.next_d[k] {
                    Some(d) => d,
                    None => {
                        let d = diameters(&inj.diameter, 1, &mut self.rng)[0];
                        self.next_d[k] = Some(d);
                        d
                    }
                };
                let m = inj.density * std::f64::consts::PI * d * d * d / 6.0;
                if self.owed[k] < m {
                    break;
                }
                self.owed[k] -= m;
                self.next_d[k] = None;
                if self.waiting.len() >= MAX_PARTICLES {
                    self.note(format!("injector \"{}\" cannot release its particles as fast as its mass flow asks: more than {MAX_PARTICLES} wait for room", inj.name));
                    continue;
                }
                self.waiting.push(Waiting { injector: k as u32, d });
            }
        }
        if self.waiting.is_empty() {
            return;
        }
        let room = MAX_PARTICLES.saturating_sub(self.engine.particles.len());
        if room == 0 {
            self.note(format!("there are {MAX_PARTICLES} particles in the flow, the most a run takes: the injectors wait"));
            return;
        }
        let d_max = self.waiting.iter().map(|w| w.d).fold(0.0, f64::max);
        let mut occ = self.occupancy(d_max);
        let mut blocked: Vec<u32> = vec![];
        let mut kept = Vec::with_capacity(self.waiting.len());
        let mut tried = 0;
        for w in std::mem::take(&mut self.waiting) {
            let k = w.injector as usize;
            let inj = &setup.injectors[k];
            if tried >= TRIES_PER_STEP.min(room) || blocked.contains(&w.injector) {
                kept.push(w);
                continue;
            }
            tried += 1;
            let patches = setup.injector_patches.get(k).map_or(&[][..], |v| &v[..]);
            let s = starts(&inj.shape, 1, patches, tracker, &mut self.rng);
            let Some(s) = s.first() else {
                kept.push(w);
                blocked.push(w.injector);
                continue;
            };
            let r = 0.5 * w.d;
            let x = self.in_plane(tracker, s.position);
            let place = s.place.filter(|_| x == s.position).or_else(|| tracker.locate(x));
            let fits = place.is_some() && occ.free(x, r) && !self.engine.hits_wall(x, r);
            let Some(place) = place.filter(|_| fits) else {
                kept.push(w);
                if matches!(inj.shape, InjectorShape::Point { .. }) {
                    blocked.push(w.injector);
                }
                continue;
            };
            let v = match s.velocity {
                Some(v) => v,
                None if self.settings.dry => [0.0; 3],
                None => flow.velocity_at(tracker.mesh(), place.cell as usize, x),
            };
            occ.add(x, r);
            let p = self.sphere(k, inj.density, w.d, x, v, place);
            self.add(p, fates);
        }
        self.waiting = kept;
    }

    /// The spheres that left the engine: into the fates, their tracks finished.
    fn finish(&mut self, gone: Vec<(Particle, Fate)>, fates: &mut Fates) {
        for (p, f) in gone {
            let boundary = |k: usize| self.boundaries.get(k).cloned().flatten().unwrap_or_else(|| "boundary".into());
            let fate = match f {
                Fate::Escaped(k) => {
                    let b = boundary(k);
                    fates.boundary(&b).escaped.add(p.m, p.age);
                    format!("escaped: {b}")
                }
                Fate::Stuck(k) => {
                    let b = boundary(k);
                    fates.boundary(&b).stuck.add(p.m, p.age);
                    format!("stuck: {b}")
                }
                Fate::Lost => {
                    fates.lost += 1;
                    "lost".to_string()
                }
            };
            if let Some(mut r) = self.recordings.remove(&p.id) {
                r.push(p.x, p.age, norm(p.v), None, true);
                self.tracks.push(track_of(&p, r, fate));
            }
        }
    }

    /// Move the spheres on by a flow step of `dt` seconds through `flow`, in as many DEM steps
    /// as the DEM step asks. With `two_way` the drag's momentum per cell goes into `source`
    /// as a force per volume on the fluid, N/m³ (added).
    #[allow(clippy::too_many_arguments)]
    pub fn advance(&mut self, tracker: &Tracker, setup: &CloudSetup, flow: &CarrierFlow, dt: f64, two_way: bool, fates: &mut Fates, source: &mut [V3]) {
        if dt <= 0.0 {
            return;
        }
        let mut n_sub = (dt / self.time_step).ceil().max(1.0);
        if !n_sub.is_finite() || n_sub > MAX_SUBSTEPS as f64 {
            n_sub = MAX_SUBSTEPS as f64;
            self.note(format!(
                "the DEM step the particles need ({:.3e} s) would take more than {MAX_SUBSTEPS} DEM steps per flow step of {dt:.3e} s: the DEM step was made longer, so contacts may be missed or blow up; take a shorter flow time step or softer particles",
                self.time_step
            ));
        }
        let n_sub = n_sub as u64;
        let h = dt / n_sub as f64;
        self.engine.gravity = flow.gravity;
        self.engine.clear_counters();
        let dry = self.settings.dry;
        if !dry && self.settings.voidage {
            self.update_voidage(tracker);
        }
        let model = &setup.model;
        let (law, pg, lift) = (model.drag, model.pressure_gradient, model.saffman_lift);
        let fluid = flow.fluid;
        let mesh = tracker.mesh();
        let correct = self.settings.voidage;
        for s in 0..n_sub {
            let t = self.t0 + s as f64 * h;
            self.inject(tracker, setup, flow, t, h, fates);
            let voidage = &self.voidage;
            let pull = move |p: &Particle| -> Pull {
                let c = p.place.cell as usize;
                let u = flow.velocity_at(mesh, c, p.x);
                let eps = if correct { voidage[c] } else { 1.0 };
                let w = sub(u, scale(p.v, eps));
                let d = p.diameter();
                let re = reynolds(&fluid, d, norm(w));
                let chi = if correct { felice_exponent(re) } else { 0.0 };
                let beta = 3.0 * std::f64::consts::PI * fluid.viscosity * d * drag_factor(law, re) * eps.powf(-chi);
                let vol = p.volume();
                let mut other = scale(flow.gravity, -fluid.density * vol);
                if pg {
                    other = add(other, scale(flow.acceleration(c), fluid.density * vol));
                }
                if lift {
                    other = add(other, saffman_lift(&fluid, d, sub(u, p.v), flow.vorticity(c)));
                }
                Pull { beta, u, eps, other }
            };
            let gone = self.engine.step(tracker, h, if dry { None } else { Some(&pull as &PullFn) }, two_way && !dry);
            self.finish(gone, fates);
        }
        if two_way && !dry {
            let vol = mesh.cell_volumes();
            for (c, j) in self.engine.take_drag() {
                let c = c as usize;
                let per = 1.0 / (vol[c].abs().max(1e-300) * dt);
                for (s, jk) in source[c].iter_mut().zip(j) {
                    *s -= jk * per;
                }
            }
        }
        for p in &self.engine.particles {
            if let Some(r) = self.recordings.get_mut(&p.id) {
                r.push(p.x, p.age, norm(p.v), None, false);
            }
        }
        self.t0 += dt;
        self.last_dt = dt;
        self.substeps = n_sub;
        self.update_voidage(tracker);
        let row = self.sample();
        self.history.push(row);
    }

    /// The wall loads of the last flow step: the mean force on each wall boundary and its
    /// contacts at the end.
    fn wall_loads(&self) -> Vec<WallLoad> {
        let c = &self.engine.counters;
        let span = if c.elapsed > 0.0 { c.elapsed } else { 1.0 };
        let mut out: Vec<WallLoad> = self.wall_names.iter().map(|b| WallLoad { boundary: b.clone(), ..Default::default() }).collect();
        for (k, side) in self.engine.sides.iter().enumerate() {
            if !matches!(side, Side::Wall(_) | Side::Sticky(_) | Side::Mirror) {
                continue;
            }
            let Some(name) = self.boundaries.get(k).cloned().flatten() else {
                continue;
            };
            let i = match out.iter().position(|w| w.boundary == name) {
                Some(i) => i,
                None => {
                    out.push(WallLoad { boundary: name, ..Default::default() });
                    out.len() - 1
                }
            };
            let imp = c.wall_impulse.get(k).copied().unwrap_or([0.0; 3]);
            out[i].force = add(out[i].force, scale(imp, 1.0 / span));
            out[i].contacts += c.touching.get(k).copied().unwrap_or(0);
        }
        out
    }

    fn sample(&self) -> Sample {
        let c = &self.engine.counters;
        let (e, er) = self.engine.kinetic_energy();
        let loads = self.wall_loads();
        Sample {
            time: self.t0,
            particles: self.engine.particles.len() as u64,
            contacts: c.contacts,
            wall_contacts: c.wall_contacts,
            kinetic: e + er,
            rotational: er,
            max_overlap: c.max_overlap,
            waiting: self.waiting.len() as u64,
            walls: self.wall_names.iter().map(|n| loads.iter().find(|w| &w.boundary == n).map_or([0.0; 3], |w| w.force)).collect(),
        }
    }

    /// What the DEM gives back now (`two_way`: the coupling, for the method line).
    pub fn results(&self, two_way: bool) -> DemResults {
        let c = &self.engine.counters;
        let n = self.engine.particles.len() as u64;
        let (e, er) = self.engine.kinetic_energy();
        let h = if self.substeps > 0 { self.last_dt / self.substeps as f64 } else { self.time_step };
        let coupling = if self.settings.dry {
            ""
        } else if two_way {
            "; two-way coupling"
        } else {
            "; one-way coupling"
        };
        let step = if self.settings.time_step > 0.0 {
            format!("DEM step {h:.3e} s (set)")
        } else {
            format!("DEM step {h:.3e} s ({} of the Rayleigh time {:.3e} s)", self.settings.rayleigh_share(), self.rayleigh)
        };
        DemResults {
            method: format!("{}{coupling}; {step}", self.settings.describe()),
            particles: n,
            contacts: c.contacts,
            wall_contacts: c.wall_contacts,
            coordination: if n > 0 { 2.0 * c.contacts as f64 / n as f64 } else { 0.0 },
            kinetic_energy: e + er,
            rotational_energy: er,
            time_step: h,
            rayleigh_time: if self.rayleigh.is_finite() { self.rayleigh } else { 0.0 },
            substeps: self.substeps,
            max_overlap: c.max_overlap,
            wall_passes: c.passes,
            waiting: self.waiting.len() as u64,
            cell_diameters: self.cell_diameters,
            walls: self.wall_loads(),
            solids: self.solids.iter().enumerate().filter(|(_, s)| **s > 0.0).map(|(k, s)| CellValue { cell: k as u32, value: s.min(1.0) }).collect(),
        }
    }

    /// The spheres in the flow, as parcels of one particle each.
    pub fn parcels(&self) -> Vec<ParcelState> {
        self.engine
            .particles
            .iter()
            .map(|p| ParcelState {
                injector: p.injector,
                position: p.x.map(|v| v as f32),
                velocity: p.v.map(|v| v as f32),
                diameter: p.diameter() as f32,
                age: p.age as f32,
                count: 1.0,
                temperature: 0.0,
                weber: 0.0,
            })
            .collect()
    }

    /// The recorded tracks: finished, and so far of the spheres still in the flow.
    pub fn tracks(&self) -> Vec<Track> {
        let mut v = self.tracks.clone();
        for p in &self.engine.particles {
            if let Some(r) = self.recordings.get(&p.id).filter(|r| r.points.len() >= 2) {
                v.push(track_of(p, r.clone(), "in flow".into()));
            }
        }
        v
    }

    /// The spheres' volume, m³.
    pub fn solid_volume(&self) -> f64 {
        self.engine.particles.iter().map(|p| p.volume()).sum()
    }

    /// The run's history as CSV: one row per flow step.
    pub fn csv(&self) -> String {
        let mut s = String::from("time [s],particles,contacts,wall contacts,coordination number,kinetic energy [J],rotational energy [J],max overlap,waiting");
        for n in &self.wall_names {
            let n = n.replace([',', '"'], " ");
            s.push_str(&format!(",{n} Fx [N],{n} Fy [N],{n} Fz [N]"));
        }
        s.push('\n');
        for r in &self.history {
            let z = if r.particles > 0 { 2.0 * r.contacts as f64 / r.particles as f64 } else { 0.0 };
            s.push_str(&format!(
                "{:.9e},{},{},{},{z:.4},{:.6e},{:.6e},{:.4e},{}",
                r.time, r.particles, r.contacts, r.wall_contacts, r.kinetic, r.rotational, r.max_overlap, r.waiting
            ));
            for f in &r.walls {
                s.push_str(&format!(",{:.6e},{:.6e},{:.6e}", f[0], f[1], f[2]));
            }
            s.push('\n');
        }
        s
    }
}

/// The DEM in the restart file of a run ([`crate::cloud::Cloud::save`]).
impl DemRun {
    pub(crate) fn layout() -> String {
        [Particle::layout(), super::Memory::layout(), Waiting::layout(), Recording::layout(), Sample::layout()].join("; ")
    }

    pub(crate) fn save(&self, w: &mut Writer) {
        restart::save(w, "spheres", &self.engine.particles);
        restart::save(w, "contacts", &self.engine.mem);
        restart::save(w, "waiting", &self.waiting);
        restart::save(w, "injection", &(0..self.owed.len()).map(|k| (self.owed[k], self.next_d[k], self.filled[k])).collect::<Vec<_>>());
        restart::save(w, "chance", &self.rng);
        restart::save(w, "counts", &[self.next_id, self.recorded as u64, self.engine.counters.passes]);
        let mut paths: Vec<(u64, Recording)> = self.recordings.iter().map(|(id, r)| (*id, r.clone())).collect();
        paths.sort_by_key(|p| p.0);
        restart::save(w, "paths", &paths);
        restart::save(w, "tracks", &self.tracks);
        restart::save(w, "history", &self.history);
    }

    /// Go on from what [`DemRun::save`] wrote, with the number each of the file's `n` injectors has now (None: it is
    /// gone). Returns how many spheres were left out with theirs.
    pub(crate) fn load(&mut self, r: &Reader, tracker: &Tracker, n: usize, injector: impl Fn(u32) -> Option<u32>) -> Result<usize, CheckpointError> {
        let spheres: Vec<Particle> = restart::load(r, "spheres")?;
        let contacts: Vec<super::Memory> = restart::load(r, "contacts")?;
        if contacts.len() != spheres.len() || !spheres.iter().all(|p| tracker.has(p.place)) {
            return Err(CheckpointError::Mismatch("its particles are in another mesh".into()));
        }
        let before = spheres.len();
        (self.engine.particles, self.engine.mem) = spheres
            .into_iter()
            .zip(contacts)
            .filter_map(|(p, m)| {
                let k = injector(p.injector)?;
                Some((Particle { injector: k, material: self.materials[k as usize], ..p }, m))
            })
            .unzip();
        self.waiting = restart::load::<Vec<Waiting>>(r, "waiting")?.into_iter().filter_map(|w| Some(Waiting { injector: injector(w.injector)?, ..w })).collect();
        let injection: Vec<(f64, Option<f64>, bool)> = restart::load(r, "injection")?;
        for (k, (owed, next_d, filled)) in injection.into_iter().take(n).enumerate() {
            if let Some(k) = injector(k as u32) {
                let k = k as usize;
                (self.owed[k], self.next_d[k], self.filled[k]) = (owed, next_d, filled);
            }
        }
        self.rng = restart::load(r, "chance")?;
        let [next_id, recorded, passes] = restart::load(r, "counts")?;
        (self.next_id, self.recorded, self.engine.counters.passes) = (next_id, recorded as usize, passes);
        self.recordings = restart::load::<Vec<(u64, Recording)>>(r, "paths")?.into_iter().collect();
        self.tracks = restart::load::<Vec<Track>>(r, "tracks")?.into_iter().filter_map(|t| Some(Track { injector: injector(t.injector)?, ..t })).collect();
        // its rows have a column for each wall: another number of walls starts them anew
        self.history = restart::load::<Vec<Sample>>(r, "history")?.into_iter().filter(|s| s.walls.len() == self.wall_names.len()).collect();
        Ok(before - self.engine.particles.len())
    }
}

/// Di Felice's exponent χ = 3.7 − 0.65 exp(−(1.5 − log₁₀ Re)² / 2) of the voidage function
/// ε^{−χ} at particle Reynolds number `re` (3.7 in creeping flow, least, 3.05, at Re ≈ 32).
pub fn felice_exponent(re: f64) -> f64 {
    let l = 1.5 - re.max(1e-12).log10();
    3.7 - 0.65 * (-0.5 * l * l).exp()
}

/// The track of sphere `p` from its recording.
fn track_of(p: &Particle, r: Recording, fate: String) -> Track {
    Track { injector: p.injector, diameter: p.diameter(), fate, points: r.points, time: r.time, speed: r.speed, ..Default::default() }
}
