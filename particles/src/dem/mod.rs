// SPDX-License-Identifier: AGPL-3.0-or-later
//! The discrete element method (DEM): every particle a real sphere that touches, pushes and
//! rubs the others and the walls (Cundall and Strack 1979, "A discrete numerical model for
//! granular assemblies", Géotechnique 29(1), 47–65).
//!
//! | Module | What it does |
//! |---|---|
//! | [`contact`] | the Hertz–Mindlin contact force with Tsuji damping, Coulomb friction and rolling resistance |
//! | [`grid`] | the broad phase: hashed bins one diameter wide, so contacts cost O(N) |
//! | [`walls`] | the mesh's walls as triangles, and where a sphere touches them |
//! | [`run`] | the DEM in a run: injection, filling a box, settling, the flow's forces and the results |
//!
//! [`Engine`] holds the spheres and moves them on by one DEM step at a time:
//!
//! 1. the spheres are sorted into the grid's bins, and every pair closer than the sum of
//!    their radii, and every sphere closer to a wall triangle than its radius, gives a contact
//!    force and torque ([`contact::hertz_mindlin`]); each pair is worked out once, by the
//!    sphere with the lower number, and the force goes to both;
//! 2. velocities and spins are advanced by the central-difference (leapfrog) scheme Cundall
//!    and Strack used, velocities at half steps and positions at whole steps:
//!    v^{n+½} = v^{n−½} + h F^n/m, ω^{n+½} = ω^{n−½} + h T^n/I, x^{n+1} = x^n + h v^{n+½}, with
//!    I = (2/5) m R² of a solid sphere; the drag of the flow, when there is one, is taken
//!    implicitly in the velocity (it never overshoots, however small the particle);
//! 3. each sphere is followed through the mesh's cells along its step ([`crate::track`]):
//!    through an open boundary it leaves, on a sticky wall it stays, and should its centre
//!    reach a wall (a contact the step missed) it is held there and counted.
//!
//! The DEM step is a share of the Rayleigh time of the smallest, softest sphere (Li, Xu and
//! Thornton 2005, "A comparison of discrete element simulations and experiments for
//! 'sandpiles' composed of spherical particles", Powder Technol. 160, 219–228), so every
//! contact lasts many steps; the flow's time step is cut into as many DEM steps as it takes.

pub mod contact;
pub mod grid;
pub mod run;
pub mod walls;

use crate::track::{Move, Place, Tracker};
use contact::{hertz_mindlin, lever, torque, Law, Material, Touch};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use grid::Grid;
use rayon::prelude::*;
use walls::{WallTouch, Walls};

pub use run::DemRun;

/// Below this many spheres a step runs on one thread.
const PARALLEL: usize = 384;

/// What a mesh patch is to the spheres.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// They leave through it (when their centre crosses it).
    Open,
    /// A wall of wall material `k`.
    Wall(u16),
    /// A symmetry plane: a frictionless plane the spheres bounce off with their own
    /// restitution, as off their mirror images.
    Mirror,
    /// A wall of wall material `k` that keeps every sphere that touches it (deposition).
    Sticky(u16),
    /// The front or back of a 2D mesh: the spheres move in its plane.
    Empty,
}

/// One sphere.
#[derive(Clone, Debug, PartialEq)]
pub struct Particle {
    pub id: u64,
    pub injector: u32,
    /// Its material (an index into the engine's particle materials).
    pub material: u16,
    pub x: V3,
    /// Velocity, m/s (at the half step before the next).
    pub v: V3,
    /// Spin, rad/s.
    pub w: V3,
    /// Radius, m.
    pub r: f64,
    /// Mass, kg, and density, kg/m³.
    pub m: f64,
    pub rho: f64,
    pub place: Place,
    /// Time since it was released, s.
    pub age: f64,
}

crate::restart::stored!(Particle { id, injector, material, x, v, w, r, m, rho, place, age });

impl Particle {
    /// Moment of inertia of a solid sphere, (2/5) m r².
    pub fn inertia(&self) -> f64 {
        0.4 * self.m * self.r * self.r
    }

    pub fn diameter(&self) -> f64 {
        2.0 * self.r
    }

    pub fn volume(&self) -> f64 {
        4.0 / 3.0 * std::f64::consts::PI * self.r.powi(3)
    }

    /// Kinetic energy of translation and of rotation, J.
    pub fn energy(&self) -> (f64, f64) {
        (0.5 * self.m * dot(self.v, self.v), 0.5 * self.inertia() * dot(self.w, self.w))
    }
}

/// How a sphere left the engine.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fate {
    /// Through the open boundary of patch `k`.
    Escaped(usize),
    /// Kept by the sticky wall of patch `k`.
    Stuck(usize),
    /// The tracking could not follow it.
    Lost,
}

/// The flow's pull on one sphere over a step: the drag β (u − ε v) with β in N s/m, the fluid
/// velocity u and the fluid volume fraction ε it sees, and the other fluid forces (buoyancy,
/// pressure gradient), N.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Pull {
    pub beta: f64,
    pub u: V3,
    pub eps: f64,
    pub other: V3,
}

/// The pull of the flow on a sphere, asked once per sphere and step.
pub type PullFn<'a> = dyn Fn(&Particle) -> Pull + Sync + 'a;

/// One pair force a sphere worked out, to be given to both.
#[derive(Clone, Copy, Debug)]
struct PairForce {
    j: u32,
    /// Force on this sphere (the other gets its opposite), N.
    f: V3,
    /// Torques on this sphere and on the other, N m.
    ti: V3,
    tj: V3,
}

/// A sphere's contact memory and its share of a step's work.
#[derive(Clone, Debug, Default)]
struct Memory {
    /// Tangential springs of its contacts with spheres of higher number: (number, spring, still
    /// touching).
    pairs: Vec<(u64, V3, bool)>,
    /// Tangential springs of its wall contacts: (patch, normal, spring, still touching).
    walls: Vec<(u32, V3, V3, bool)>,
    /// The wall triangles near it, gathered at `near_at` within `near_reach`.
    near: Vec<u32>,
    near_at: V3,
    near_reach: f64,
    touches: Vec<WallTouch>,
    /// This step: the pair forces it worked out, its wall force and torque, and the force on
    /// each wall patch.
    out: Vec<PairForce>,
    f: V3,
    t: V3,
    on_walls: Vec<(u32, V3)>,
    /// Largest overlap over its radius this step, and its wall contacts.
    overlap: f64,
    wall_contacts: u32,
    /// A sticky wall it touches.
    stuck: Option<u32>,
    /// How it leaves at the end of the step.
    fate: Option<Fate>,
    /// Its centre reached a wall this step.
    passed: bool,
    /// The momentum the fluid gave it by drag, per cell, N s (two-way coupling).
    drag: Vec<(u32, V3)>,
}

// the rest is a step's own work, done afresh in every step
crate::restart::stored!(Memory { pairs, walls, near, near_at, near_reach, ..Memory::default() });

/// What the engine counted since the counters were last cleared.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Counters {
    /// Particle–particle and particle–wall contacts at the last step.
    pub contacts: u64,
    pub wall_contacts: u64,
    /// Contacts with each patch at the last step.
    pub touching: Vec<u64>,
    /// Momentum the spheres gave each patch, N s (force on the wall times time).
    pub wall_impulse: Vec<V3>,
    /// Time stepped, s.
    pub elapsed: f64,
    /// Largest overlap over the smaller radius.
    pub max_overlap: f64,
    /// Spheres whose centre reached a wall.
    pub passes: u64,
}

/// The spheres of a mesh and how they touch.
pub struct Engine {
    pub particles: Vec<Particle>,
    mem: Vec<Memory>,
    /// Contact laws between particle materials (n × n) and of each particle material with each
    /// wall material (n × walls), then with a mirror (n).
    laws_pp: Vec<Law>,
    laws_pw: Vec<Law>,
    n_mat: usize,
    n_wall: usize,
    pub materials: Vec<Material>,
    pub wall_materials: Vec<Material>,
    /// What each mesh patch is to the spheres.
    pub sides: Vec<Side>,
    walls: Walls,
    grid: Grid,
    xs: Vec<V3>,
    /// Each sphere's force and torque this step.
    force: Vec<(V3, V3)>,
    /// The drag momentum of spheres that left, not taken yet.
    left_drag: Vec<(u32, V3)>,
    pub gravity: V3,
    /// The normal of a 2D mesh's plane: the spheres move in it.
    pub plane_normal: Option<V3>,
    pub counters: Counters,
}

impl Engine {
    /// An engine on `mesh` whose patches are `sides`, with spheres of `materials` and walls of
    /// `wall_materials`.
    pub fn new(mesh: &PolyMesh, sides: Vec<Side>, materials: Vec<Material>, wall_materials: Vec<Material>) -> Engine {
        let mut e = Engine {
            particles: vec![],
            mem: vec![],
            laws_pp: vec![],
            laws_pw: vec![],
            n_mat: 0,
            n_wall: 0,
            materials: vec![],
            wall_materials: vec![],
            sides: vec![],
            walls: Walls::new(vec![]),
            grid: Grid::default(),
            xs: vec![],
            force: vec![],
            left_drag: vec![],
            gravity: [0.0; 3],
            plane_normal: mesh.patches().iter().find(|p| p.kind == PatchKind::Empty && p.len > 0).map(|p| {
                let s = mesh.face_areas()[p.start];
                scale(s, 1.0 / norm(s))
            }),
            counters: Counters::default(),
        };
        e.set_sides(mesh, sides);
        e.set_materials(materials, wall_materials);
        e
    }

    /// Change what the mesh patches are to the spheres (and so the walls).
    pub fn set_sides(&mut self, mesh: &PolyMesh, sides: Vec<Side>) {
        let on: Vec<bool> = sides.iter().map(|s| matches!(s, Side::Wall(_) | Side::Mirror | Side::Sticky(_))).collect();
        self.walls = Walls::from_mesh(mesh, &on);
        self.sides = sides;
        self.mem.iter_mut().for_each(|m| m.near_reach = 0.0);
        self.clear_counters();
    }

    /// Change the materials (and so the contact laws).
    pub fn set_materials(&mut self, materials: Vec<Material>, wall_materials: Vec<Material>) {
        let (n, nw) = (materials.len(), wall_materials.len());
        let mut pp = Vec::with_capacity(n * n);
        for a in &materials {
            for b in &materials {
                pp.push(Law::between(a, b, false));
            }
        }
        let mut pw = Vec::with_capacity(n * (nw + 1));
        for a in &materials {
            for w in &wall_materials {
                pw.push(Law::between(a, w, true));
            }
            pw.push(Law::mirror(a));
        }
        (self.laws_pp, self.laws_pw, self.n_mat, self.n_wall, self.materials, self.wall_materials) = (pp, pw, n, nw, materials, wall_materials);
    }

    /// The walls the spheres touch.
    pub fn walls(&self) -> &Walls {
        &self.walls
    }

    /// Add sphere `p` (its place found already).
    pub fn add(&mut self, p: Particle) {
        self.particles.push(p);
        self.mem.push(Memory::default());
    }

    /// Clear the counters of contacts, wall forces and passes.
    pub fn clear_counters(&mut self) {
        let n = self.sides.len();
        self.counters = Counters { touching: vec![0; n], wall_impulse: vec![[0.0; 3]; n], passes: self.counters.passes, ..Default::default() };
    }

    /// Kinetic energy of translation and rotation of all spheres, J.
    pub fn kinetic_energy(&self) -> (f64, f64) {
        self.particles.iter().map(|p| p.energy()).fold((0.0, 0.0), |a, e| (a.0 + e.0, a.1 + e.1))
    }

    /// The momentum the fluid gave the spheres by drag since the last call, per cell, N s;
    /// cleared.
    pub fn take_drag(&mut self) -> Vec<(u32, V3)> {
        let mut v = std::mem::take(&mut self.left_drag);
        for m in &mut self.mem {
            v.append(&mut m.drag);
        }
        v
    }

    /// Does a sphere of radius `r` at `x` overlap a wall of the engine?
    pub fn hits_wall(&self, x: V3, r: f64) -> bool {
        let mut near = vec![];
        let mut t = vec![];
        self.walls.near(x, r, &mut near);
        self.walls.touches(x, r, &near, &mut t);
        !t.is_empty()
    }

    /// Move every sphere on by one step of `h` seconds, with the flow's pull `pull` (None: dry,
    /// gravity and contacts only); `drag` keeps the momentum the drag gives each sphere, per
    /// cell, for the fluid ([`Engine::take_drag`]). Returns the spheres that left, and how.
    pub fn step(&mut self, tracker: &Tracker, h: f64, pull: Option<&PullFn>, drag: bool) -> Vec<(Particle, Fate)> {
        let n = self.particles.len();
        self.counters.elapsed += h;
        if n == 0 {
            self.counters.touching.iter_mut().for_each(|t| *t = 0);
            (self.counters.contacts, self.counters.wall_contacts) = (0, 0);
            return vec![];
        }
        // 1. the broad phase: bins one largest diameter wide
        let r_max = self.particles.iter().map(|p| p.r).fold(0.0, f64::max);
        self.xs.clear();
        self.xs.extend(self.particles.iter().map(|p| p.x));
        self.grid.rebuild(&self.xs, 2.0 * r_max);
        // 2. contacts, each sphere with the walls and the spheres of higher number
        let Engine { particles, mem, laws_pp, laws_pw, n_mat, n_wall, sides, walls, grid, .. } = self;
        let ctx = Ctx { laws_pp, laws_pw, n_mat: *n_mat, n_wall: *n_wall, sides, particles, grid, walls, h };
        if n < PARALLEL {
            mem.iter_mut().enumerate().for_each(|(i, m)| ctx.contacts(i, m));
        } else {
            mem.par_iter_mut().enumerate().for_each(|(i, m)| ctx.contacts(i, m));
        }
        // 3. the pair forces to both spheres, the wall forces to the walls
        self.force.clear();
        self.force.extend(self.mem.iter().map(|m| (m.f, m.t)));
        let force = &mut self.force;
        let c = &mut self.counters;
        c.touching.iter_mut().for_each(|t| *t = 0);
        (c.contacts, c.wall_contacts) = (0, 0);
        for (i, m) in self.mem.iter().enumerate() {
            c.contacts += m.out.len() as u64;
            c.wall_contacts += u64::from(m.wall_contacts);
            c.max_overlap = c.max_overlap.max(m.overlap);
            for pf in &m.out {
                let j = pf.j as usize;
                force[i].0 = add(force[i].0, pf.f);
                force[i].1 = add(force[i].1, pf.ti);
                force[j].0 = sub(force[j].0, pf.f);
                force[j].1 = add(force[j].1, pf.tj);
            }
            for (k, f) in &m.on_walls {
                let k = *k as usize;
                c.wall_impulse[k] = add(c.wall_impulse[k], scale(*f, h));
                c.touching[k] += 1;
            }
        }
        // 4. velocities, spins and positions
        let (gravity, plane, sides) = (self.gravity, self.plane_normal, &self.sides);
        let advance = |(p, (m, (f, t))): (&mut Particle, (&mut Memory, &(V3, V3)))| {
            let mut f = add(*f, scale(gravity, p.m));
            let mut t = *t;
            let pl = pull.map(|pull| pull(p)).unwrap_or_default();
            f = add(f, pl.other);
            if let Some(nz) = plane {
                f = sub(f, scale(nz, dot(f, nz)));
                t = scale(nz, dot(t, nz));
            }
            // v^{n+½} with the drag β (u − ε v^{n+½}) taken implicitly
            let a = pl.beta * h / p.m;
            p.v = scale(add(p.v, scale(add(f, scale(pl.u, pl.beta)), h / p.m)), 1.0 / (1.0 + a * pl.eps));
            if drag && pl.beta > 0.0 {
                let j = scale(sub(pl.u, scale(p.v, pl.eps)), pl.beta * h);
                match m.drag.last_mut() {
                    Some((c, s)) if *c == p.place.cell => *s = add(*s, j),
                    _ => m.drag.push((p.place.cell, j)),
                }
            }
            p.w = add(p.w, scale(t, h / p.inertia()));
            if let Some(nz) = plane {
                p.v = sub(p.v, scale(nz, dot(p.v, nz)));
                p.w = scale(nz, dot(p.w, nz));
            }
            p.age += h;
            if let Some(k) = m.stuck {
                m.fate = Some(Fate::Stuck(k as usize));
                return;
            }
            let to = add(p.x, scale(p.v, h));
            match tracker.track(&mut p.place, &mut p.x, to) {
                Move::Arrived | Move::Relocated => {}
                Move::Lost => m.fate = Some(Fate::Lost),
                Move::Boundary { face, .. } => {
                    let k = tracker.patch_of(face);
                    match k.map(|k| sides[k]) {
                        Some(Side::Sticky(_)) => m.fate = Some(Fate::Stuck(k.unwrap_or(0))),
                        Some(Side::Open) | None => m.fate = Some(Fate::Escaped(k.unwrap_or(usize::MAX))),
                        Some(side) => {
                            // held on the boundary, moving away from it or along it only (a
                            // 2D mesh's front and back reflect)
                            let n_out = tracker.face_normal(face);
                            let vn = dot(p.v, n_out);
                            let empty = side == Side::Empty;
                            if vn > 0.0 {
                                p.v = sub(p.v, scale(n_out, vn * if empty { 2.0 } else { 1.0 }));
                            }
                            m.passed |= !empty;
                        }
                    }
                }
            }
        };
        if n < PARALLEL {
            self.particles.iter_mut().zip(self.mem.iter_mut().zip(self.force.iter())).for_each(advance);
        } else {
            self.particles.par_iter_mut().zip(self.mem.par_iter_mut().zip(self.force.par_iter())).for_each(advance);
        }
        // 5. the spheres that left
        let mut gone = vec![];
        if self.mem.iter().any(|m| m.fate.is_some() || m.passed) {
            let mut keep_p = Vec::with_capacity(n);
            let mut keep_m = Vec::with_capacity(n);
            for (p, mut m) in std::mem::take(&mut self.particles).into_iter().zip(std::mem::take(&mut self.mem)) {
                if m.passed {
                    self.counters.passes += 1;
                    m.passed = false;
                }
                match m.fate {
                    Some(f) => {
                        // the drag it took still goes to the fluid
                        self.left_drag.append(&mut m.drag);
                        gone.push((p, f));
                    }
                    None => {
                        keep_p.push(p);
                        keep_m.push(m);
                    }
                }
            }
            (self.particles, self.mem) = (keep_p, keep_m);
        }
        gone
    }
}

/// What a sphere's contacts need of the engine, borrowed apart from the spheres' memories.
struct Ctx<'a> {
    laws_pp: &'a [Law],
    laws_pw: &'a [Law],
    n_mat: usize,
    n_wall: usize,
    sides: &'a [Side],
    particles: &'a [Particle],
    grid: &'a Grid,
    walls: &'a Walls,
    h: f64,
}

impl Ctx<'_> {
    /// The contacts of sphere `i` with the walls and with the spheres of higher number: its
    /// wall force and torque into `m.f`, `m.t`, the pair forces into `m.out`.
    fn contacts(&self, i: usize, m: &mut Memory) {
        let (particles, h) = (self.particles, self.h);
        let p = &particles[i];
        m.out.clear();
        m.on_walls.clear();
        m.f = [0.0; 3];
        m.t = [0.0; 3];
        m.overlap = 0.0;
        m.wall_contacts = 0;
        m.stuck = None;
        m.fate = None;
        // pairs
        m.pairs.iter_mut().for_each(|s| s.2 = false);
        let ip = p.inertia();
        self.grid.around(p.x, |j| {
            let q = &particles[j];
            if q.id <= p.id {
                return;
            }
            let d = sub(p.x, q.x);
            let dist = norm(d);
            let overlap = p.r + q.r - dist;
            if overlap <= 0.0 || dist <= 0.0 {
                return;
            }
            let n = scale(d, 1.0 / dist);
            let (ai, aj) = (lever(p.r, overlap, n), lever(q.r, overlap, scale(n, -1.0)));
            // velocities of the contact point on each sphere: v + ω × arm
            let vi = add(p.v, cross(p.w, ai));
            let vj = add(q.v, cross(q.w, aj));
            let iq = q.inertia();
            let c =
                Touch { n, overlap, v_rel: sub(vi, vj), w_rel: sub(p.w, q.w), r_eff: p.r * q.r / (p.r + q.r), m_eff: p.m * q.m / (p.m + q.m), i_eff: 1.0 / (1.0 / ip + 1.0 / iq) };
            let k = match m.pairs.iter().position(|s| s.0 == q.id) {
                Some(k) => k,
                None => {
                    m.pairs.push((q.id, [0.0; 3], false));
                    m.pairs.len() - 1
                }
            };
            let law = &self.laws_pp[p.material as usize * self.n_mat + q.material as usize];
            let push = hertz_mindlin(law, &c, &mut m.pairs[k].1, h);
            m.pairs[k].2 = true;
            let f = push.force(n);
            m.out.push(PairForce { j: j as u32, f, ti: add(torque(ai, push.tangential), push.rolling), tj: sub(torque(aj, scale(push.tangential, -1.0)), push.rolling) });
            m.overlap = m.overlap.max(overlap / p.r.min(q.r));
        });
        m.pairs.retain(|s| s.2);
        // walls
        if self.walls.is_empty() {
            return;
        }
        let skin = 0.5 * p.r;
        if m.near_reach <= 0.0 || norm(sub(p.x, m.near_at)) > m.near_reach - p.r {
            m.near_at = p.x;
            m.near_reach = p.r + skin;
            self.walls.near(p.x, m.near_reach, &mut m.near);
        }
        let mut touches = std::mem::take(&mut m.touches);
        self.walls.touches(p.x, p.r, &m.near, &mut touches);
        m.walls.iter_mut().for_each(|s| s.3 = false);
        let row = p.material as usize * (self.n_wall + 1);
        for t in &touches {
            let side = self.sides.get(t.patch as usize).copied().unwrap_or(Side::Open);
            let law = match side {
                Side::Wall(w) | Side::Sticky(w) => &self.laws_pw[row + (w as usize).min(self.n_wall.saturating_sub(1))],
                Side::Mirror => &self.laws_pw[row + self.n_wall],
                Side::Open | Side::Empty => continue,
            };
            if let Side::Sticky(_) = side {
                m.stuck = Some(t.patch);
            }
            let arm = lever(p.r, t.overlap, t.n);
            let c = Touch { n: t.n, overlap: t.overlap, v_rel: add(p.v, cross(p.w, arm)), w_rel: p.w, r_eff: p.r, m_eff: p.m, i_eff: ip };
            // the spring of this wall contact: the same patch, nearly the same normal
            let k = m
                .walls
                .iter()
                .enumerate()
                .filter(|(_, s)| !s.3 && s.0 == t.patch && dot(s.1, t.n) > 0.9)
                .max_by(|a, b| dot(a.1 .1, t.n).total_cmp(&dot(b.1 .1, t.n)))
                .map(|(k, _)| k);
            let k = match k {
                Some(k) => k,
                None => {
                    m.walls.push((t.patch, t.n, [0.0; 3], false));
                    m.walls.len() - 1
                }
            };
            let push = hertz_mindlin(law, &c, &mut m.walls[k].2, h);
            m.walls[k].1 = t.n;
            m.walls[k].3 = true;
            let f = push.force(t.n);
            m.f = add(m.f, f);
            m.t = add(m.t, add(torque(arm, push.tangential), push.rolling));
            m.on_walls.push((t.patch, scale(f, -1.0)));
            m.wall_contacts += 1;
            m.overlap = m.overlap.max(t.overlap / p.r);
        }
        m.walls.retain(|s| s.3);
        m.touches = touches;
    }
}

#[cfg(test)]
mod tests;
