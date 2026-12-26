// SPDX-License-Identifier: AGPL-3.0-or-later
//! Volumes in which something acts on the fluid: the leaves of trees, a porous filter, the push of
//! a propeller disk or a fan. None of them is a wall and none has cells of its own: the step
//! accelerates the fluid in the cells the volume covers.
//!
//! # The force
//!
//! Per unit volume and density, in lattice units ([`Act`]):
//!
//! ```text
//! f = g − (D + E |u|) · u
//! ```
//!
//! g is a push. D is a resistance that grows with the speed (Darcy's), E one that grows with its
//! square (Forchheimer's, and the drag of leaves). Both are symmetric tensors, so that a medium
//! can hold the flow back more across than along. A cell takes the mean of the three over its
//! volume: one a zone covers in part takes that part's share, and a hedge thinner than a cell
//! keeps all of its leaves.
//!
//! # In the step
//!
//! The cell collides as it does without the force, at the velocity v = Σ c g/ρ of its
//! populations. Then all the fluid in it is accelerated by f. On D3Q19 the populations gain what
//! the equilibrium gains from v to v + f,
//!
//! ```text
//! w ρ [3 c·f + 9 (c·u)(c·f) − 3 u·f],     u = v + f/2,
//! ```
//!
//! which is the source term of Guo, Zheng & Shi (2002, Phys. Rev. E 65, 046308) with the
//! collision taken before it; in the cumulant collision the central moments stay as they are and
//! only the velocity they are taken about moves, from v to v + f. The fluid's velocity is the
//! mean of the one before and the one after, u, which makes the scheme second-order in the force.
//! f depends on that same u, so the step solves for it, as Guo & Zhao (2002, Phys. Rev. E 66,
//! 036304) do for porous media:
//!
//! ```text
//! (I + ½ D + ½ E |u|) · u = v + ½ g                                            [`Law::meet`]
//! ```
//!
//! A resistance therefore never turns the flow round, however strong it is.
//!
//! The populations the solver stores are those after the collision, and their velocity is
//! v* = v + f = u + f/2. The velocity to show, and to hand to a finer or coarser grid, is u:
//!
//! ```text
//! (I − ½ D − ½ E |u|) · u = v* − ½ g                                        [`Law::recover`]
//! ```
//!
//! This has one answer as long as ½ D + E |u| is below 1: past it a faster fluid would leave with a
//! lower velocity, and the speed there is what is shown. Only a medium that takes some 40 dynamic
//! pressures per cell comes that far, and the step itself is as exact there as elsewhere.

use super::FLUID;
use crate::geometry::{cross, dot, sub, Grid, V3};
use crate::refine::GHOST;
use fluidcraft_case::setup::ZoneShape;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

/// A symmetric tensor: xx, yy, zz, xy, xz, yz.
pub type Sym = [f64; 6];

/// What acts on the fluid at a point, per unit volume and density, in lattice units:
/// f = `push` − (`linear` + `quadratic` |u|) · u.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Act {
    /// g, cells per step².
    pub push: V3,
    /// D, per step.
    pub linear: Sym,
    /// E, per cell.
    pub quadratic: Sym,
}

impl Act {
    /// The same resistance in every direction.
    pub fn even(linear: f64, quadratic: f64) -> Act {
        let all = |x: f64| [x, x, x, 0.0, 0.0, 0.0];
        Act { push: [0.0; 3], linear: all(linear), quadratic: all(quadratic) }
    }

    /// Resistances of their own along three perpendicular unit vectors.
    pub fn along(frame: [V3; 3], linear: V3, quadratic: V3) -> Act {
        if (1..3).all(|k| linear[k] == linear[0] && quadratic[k] == quadratic[0]) {
            return Act::even(linear[0], quadratic[0]);
        }
        let tensor = |r: V3| {
            let at = |a: usize, b: usize| (0..3).map(|k| r[k] * frame[k][a] * frame[k][b]).sum::<f64>();
            [at(0, 0), at(1, 1), at(2, 2), at(0, 1), at(0, 2), at(1, 2)]
        };
        Act { push: [0.0; 3], linear: tensor(linear), quadratic: tensor(quadratic) }
    }

    /// Add `k` times `o`.
    fn add(&mut self, k: f64, o: &Act) {
        for i in 0..3 {
            self.push[i] += k * o.push[i];
        }
        for i in 0..6 {
            self.linear[i] += k * o.linear[i];
            self.quadratic[i] += k * o.quadratic[i];
        }
    }

    /// The share of the speed the resistances take out of the fluid in one step at speed `u`: at
    /// least the most in any direction (the largest row sum of D + E |u|).
    pub fn per_step(&self, u: f64) -> f64 {
        let t: Sym = std::array::from_fn(|i| (self.linear[i] + self.quadratic[i] * u).abs());
        (t[0] + t[3] + t[4]).max(t[1] + t[3] + t[5]).max(t[2] + t[4] + t[5])
    }
}

/// What a zone does to the fluid in it, in the lattice units of the coarsest grid.
pub enum Action {
    /// A law that may differ from point to point (m) and with the size of the cells (m).
    Law(Box<dyn Fn(V3, f64) -> Act + Send + Sync>),
    /// A disk that pushes along its axis and turns the flow about it.
    Disk(Disk),
    /// Nothing: the flow in the zone is measured, for a cylinder further than `hub` (m) from its axis.
    Measure { hub: f64 },
}

/// A disk whose push adds up to a given thrust and torque, however the cells cut it. Its zone is a
/// cylinder.
pub struct Disk {
    /// No force closer to the axis than this, m.
    pub hub: f64,
    /// The thrust and the tangential force per volume at a distance from the axis (m), each up to
    /// a factor of its own.
    pub shape: Box<dyn Fn(f64) -> (f64, f64) + Send + Sync>,
    pub load: Load,
}

/// How hard a disk pushes, over the fluid's density.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Load {
    /// The thrust on the fluid along the disk's axis in still fluid, cells⁴ per step².
    pub thrust: f64,
    /// What the thrust loses per unit of the mean velocity along the axis through the disk (the
    /// slope of a fan's curve), cells³ per step.
    pub per_speed: f64,
    /// The torque on the fluid, right-handed about the axis, cells⁵ per step².
    pub torque: f64,
}

/// A volume in which something acts on the fluid.
pub struct ForceZone {
    pub name: String,
    pub shape: ZoneShape,
    pub action: Action,
    /// Measure the flow through it as well ([`ZoneLoad::inflow`]).
    pub through: bool,
}

/// [`Act`] as the step takes it: 16 floats, the same on the GPU (`zones.wgsl`).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct Law {
    push: [f32; 3],
    /// 1 when the resistances are the same in every direction, else 0.
    even: f32,
    linear: [f32; 6],
    quadratic: [f32; 6],
}

/// Newton steps for the speed where the resistances differ with the direction. Each doubles the
/// right digits; with as much resistance as a zone may have, this is past the last one.
const NEWTON: usize = 6;

impl Law {
    fn of(a: &Act) -> Law {
        let even = |t: &Sym| t[0] == t[1] && t[0] == t[2] && t[3..] == [0.0; 3];
        Law {
            push: a.push.map(|v| v as f32),
            even: if even(&a.linear) && even(&a.quadratic) { 1.0 } else { 0.0 },
            linear: a.linear.map(|v| v as f32),
            quadratic: a.quadratic.map(|v| v as f32),
        }
    }

    fn act(&self) -> Act {
        Act { push: self.push.map(|v| v as f64), linear: self.linear.map(|v| v as f64), quadratic: self.quadratic.map(|v| v as f64) }
    }

    /// Whether it does anything to the fluid.
    fn acts(&self) -> bool {
        self.push.iter().chain(&self.linear).chain(&self.quadratic).any(|&v| v != 0.0)
    }

    /// `D + E s`.
    #[inline]
    fn resistance(&self, s: f64) -> Sym {
        std::array::from_fn(|i| self.linear[i] as f64 + self.quadratic[i] as f64 * s)
    }

    /// The force f per unit volume and density at velocity `u`.
    #[inline]
    pub(crate) fn force(&self, u: V3) -> V3 {
        let r = times(&self.resistance(dot(u, u).sqrt()), u);
        std::array::from_fn(|a| self.push[a] as f64 - r[a])
    }

    /// The fluid's velocity u where the populations before the collision have velocity `v`: u = v + f(u)/2.
    #[inline]
    pub(crate) fn meet(&self, v: V3) -> V3 {
        self.velocity(v, 1.0)
    }

    /// The fluid's velocity u where the populations after the collision have velocity `v`: u = v − f(u)/2.
    #[inline]
    pub(crate) fn recover(&self, v: V3) -> V3 {
        self.velocity(v, -1.0)
    }

    /// The velocity of the populations after the collision where the fluid's is `u`.
    #[inline]
    pub(crate) fn after(&self, u: V3) -> V3 {
        let f = self.force(u);
        std::array::from_fn(|a| u[a] + 0.5 * f[a])
    }

    /// The u with u = v + ½ `sign` f(u).
    #[inline]
    fn velocity(&self, v: V3, sign: f64) -> V3 {
        let h = 0.5 * sign;
        let b: V3 = std::array::from_fn(|a| v[a] + h * self.push[a] as f64);
        let size = dot(b, b).sqrt();
        if self.even != 0.0 {
            // h E |u|² + (1 + h D) |u| = |b|
            let a = 1.0 + h * self.linear[0] as f64;
            let k = 2.0 / (a + (a * a + 4.0 * h * self.quadratic[0] as f64 * size).max(0.0).sqrt());
            return b.map(|x| x * k);
        }
        if size == 0.0 {
            return b;
        }
        // Newton for the speed s at which M(s) u = b has |u| = s, M(s) = I + h (D + E s)
        let m = |s: f64| -> Sym {
            let r = self.resistance(s);
            std::array::from_fn(|i| if i < 3 { 1.0 + h * r[i] } else { h * r[i] })
        };
        let top = if sign < 0.0 { self.fastest() } else { f64::INFINITY };
        let speed = |u: V3| dot(u, u).sqrt();
        let mut s = speed(divide(&m(0.0), b)).min(top);
        for _ in 0..NEWTON {
            let at = m(s);
            let u = divide(&at, b);
            let size = speed(u);
            let du = divide(&at, times(&self.quadratic.map(|e| -h * e as f64), u));
            let slope = dot(u, du) / size - 1.0;
            s = if slope < 0.0 { (s - (size - s) / slope).clamp(0.0, top) } else { top };
        }
        divide(&m(s), b)
    }

    /// The fastest the fluid may be for its velocity to be read back: from there on a faster fluid
    /// leaves with a lower velocity, and ½ D + E |u| is 1 (at most: by the row sums).
    fn fastest(&self) -> f64 {
        let row = |t: &[f32; 6], a: usize| [[0, 3, 4], [1, 3, 5], [2, 4, 5]][a].iter().map(|&i| t[i].abs() as f64).sum::<f64>();
        (0..3).map(|a| (1.0 - 0.5 * row(&self.linear, a)).max(0.0) / row(&self.quadratic, a).max(1e-30)).fold(f64::INFINITY, f64::min)
    }

    fn bits(&self) -> [u32; 16] {
        let mut b = [0; 16];
        let v = self.push.iter().chain([&self.even]).chain(&self.linear).chain(&self.quadratic);
        b.iter_mut().zip(v).for_each(|(b, v)| *b = v.to_bits());
        b
    }
}

/// T · u.
#[inline]
fn times(t: &Sym, u: V3) -> V3 {
    [t[0] * u[0] + t[3] * u[1] + t[4] * u[2], t[3] * u[0] + t[1] * u[1] + t[5] * u[2], t[4] * u[0] + t[5] * u[1] + t[2] * u[2]]
}

/// T⁻¹ · b.
#[inline]
fn divide(t: &Sym, b: V3) -> V3 {
    let co = [
        t[1] * t[2] - t[5] * t[5],
        t[0] * t[2] - t[4] * t[4],
        t[0] * t[1] - t[3] * t[3],
        t[4] * t[5] - t[3] * t[2],
        t[3] * t[5] - t[4] * t[1],
        t[3] * t[4] - t[0] * t[5],
    ];
    let det = t[0] * co[0] + t[3] * co[3] + t[4] * co[4];
    times(&co, b).map(|x| x / det)
}

/// One cell of a zone.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ZoneCell {
    pub(crate) cell: u32,
    /// What the zone itself does there, a place in [`ZoneTable::laws`].
    pub(crate) law: u32,
    /// The share of the cell's volume in the zone.
    pub(crate) share: f32,
}

/// The part of a zone's surface in one cell that faces one way, as an area into the zone (cells²).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Opening {
    pub(crate) cell: u32,
    pub(crate) area: [f32; 3],
}

/// The law of cells that take the same part of a disk's load.
struct Part {
    law: u32,
    /// Push along the axis per unit of thrust, and the push per unit of torque.
    thrust: f64,
    torque: V3,
}

/// The zones laid out on one grid, as the step reads them.
#[derive(Default)]
pub(crate) struct ZoneTable {
    pub(crate) zones: Arc<Vec<ForceZone>>,
    /// The grid's level: 0 the coarsest, each further one twice as fine.
    level: u32,
    /// Where all the fluid begins and ends ([`Solver::room`] of the coarsest grid): a disk's load
    /// goes to its cells in there, on whichever level they are.
    pub(crate) room: (V3, V3),
    /// How hard each zone's disk pushes now (nothing for the other zones).
    loads: Vec<Load>,
    /// Per zone, the laws a disk's load sets.
    parts: Vec<Vec<Part>>,
    /// Laws of cells in several zones, each the sum of the zones' own.
    sums: Vec<(u32, Vec<u32>)>,
    /// Per cell of the grid: 0 where nothing acts, else the place of its law in `laws` + 1.
    /// Empty without zones.
    pub(crate) of: Vec<u32>,
    pub(crate) laws: Vec<Law>,
    /// Per zone, its cells.
    pub(crate) cells: Vec<Vec<ZoneCell>>,
    /// Per zone, its surface when the flow through it is measured.
    pub(crate) openings: Vec<Vec<Opening>>,
}

/// What a zone does to the flow, summed over its cells (lattice units).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ZoneLoad {
    /// The force of the zone on the fluid (the reference density is 1), cells⁴ per step².
    pub force: V3,
    /// ∫ u dV and ∫ |u| dV over the fluid in the zone.
    pub velocity: V3,
    pub speed: f64,
    /// The fluid's volume in the zone, cells.
    pub volume: f64,
    /// ∫ f·u dV: the power the zone gives the fluid (what it takes is below zero), cells⁵ per step³.
    pub power: f64,
    /// The flow into the zone through its surface, cells³ per step, for a zone measured for it
    /// ([`ForceZone::through`]).
    pub inflow: f64,
}

impl ZoneLoad {
    pub(crate) fn add(&mut self, o: &ZoneLoad) {
        for a in 0..3 {
            self.force[a] += o.force[a];
            self.velocity[a] += o.velocity[a];
        }
        self.speed += o.speed;
        self.volume += o.volume;
        self.power += o.power;
        self.inflow += o.inflow;
    }

    /// The load of a zone's part on a grid `levels` times refined, in the units of the coarsest.
    pub(crate) fn from_finer(&self, levels: u32) -> ZoneLoad {
        // forces go with cells⁴/step², volumes with cells³; power with cells⁵/step³ and flows with
        // cells³/step, as forces do
        let (f, v) = (0.25f64.powi(levels as i32), 0.125f64.powi(levels as i32));
        ZoneLoad {
            force: self.force.map(|x| x * f),
            velocity: self.velocity.map(|x| x * v),
            speed: self.speed * v,
            volume: self.volume * v,
            power: self.power * f,
            inflow: self.inflow * f,
        }
    }

    /// The mean velocity in the zone.
    pub fn mean_velocity(&self) -> V3 {
        self.velocity.map(|x| x / self.volume.max(1e-300))
    }

    /// The mean speed in the zone.
    pub fn mean_speed(&self) -> f64 {
        self.speed / self.volume.max(1e-300)
    }
}

/// A cell a zone covers: the share of its volume, and means over the whole cell.
struct Cut {
    cell: [i64; 3],
    share: f64,
    /// What acts there (a law's zone).
    act: Act,
    /// The disk's force along the axis and around it, each up to a factor (a disk's zone).
    axial: f64,
    around: V3,
}

impl ZoneTable {
    /// Lay `zones` out on the fluid cells of `g`, a grid `level` times refined of a coarsest one whose
    /// fluid fills `room`. `loads` are how hard the disks push, when it is no longer what they
    /// started with.
    pub(crate) fn new(g: &Grid, flags: &[u8], zones: Arc<Vec<ForceZone>>, level: u32, room: (V3, V3), loads: Option<&[Load]>) -> ZoneTable {
        if zones.is_empty() {
            return ZoneTable::default();
        }
        // an acceleration times step² over the cell's width, a rate times the step and a drag per
        // length times the width are all half as large on a grid twice as fine
        let scale = 0.5f64.powi(level as i32);
        let d = g.dims();
        let fluid = |c: [i64; 3]| -> Option<usize> {
            if (0..3).any(|a| c[a] < 0 || c[a] >= d[a] as i64) {
                return None;
            }
            let i = g.idx(c[0] as usize, c[1] as usize, c[2] as usize);
            matches!(flags[i], FLUID | GHOST).then_some(i)
        };
        let mut t = ZoneTable { level, room, of: vec![0; g.n()], ..Default::default() };
        // cells in more than one zone, and the laws there
        let mut over: BTreeMap<usize, Vec<u32>> = BTreeMap::new();
        for z in zones.iter() {
            let cuts = z.cut(g, room);
            let mut known: HashMap<Vec<u64>, u32> = HashMap::new();
            let mut parts = vec![];
            let mut list = Vec::with_capacity(cuts.len());
            let load = match &z.action {
                Action::Law(_) | Action::Measure { .. } => {
                    for c in &cuts {
                        let Some(i) = fluid(c.cell) else { continue };
                        let mut act = Act::default();
                        act.add(scale, &c.act);
                        let law = Law::of(&act);
                        let k = *known.entry(law.bits().map(u64::from).to_vec()).or_insert_with(|| t.push_law(law));
                        list.push((i, k, c.share));
                    }
                    Load::default()
                }
                Action::Disk(k) => {
                    let (centre, axis) = axis_of(&z.shape);
                    // a cell a finer grid does not hold is fluid of a coarser one
                    let counts = |c: &&Cut| fluid(c.cell).is_some() || level > 0 && (0..3).any(|a| c.cell[a] < 0 || c.cell[a] >= d[a] as i64);
                    let arm = |c: &Cut| -> V3 { std::array::from_fn(|a| (g.origin[a] - centre[a]) / g.dx + c.cell[a] as f64) };
                    let thrust: f64 = cuts.iter().filter(counts).map(|c| c.axial).sum();
                    let torque: f64 = cuts.iter().filter(counts).map(|c| dot(cross(arm(c), c.around), axis)).sum();
                    let share = |x: f64, of: f64| if of.abs() > 0.0 { x / of } else { 0.0 };
                    for c in &cuts {
                        let Some(i) = fluid(c.cell) else { continue };
                        let unit = [share(c.axial, thrust), share(c.around[0], torque), share(c.around[1], torque), share(c.around[2], torque)];
                        let law = *known.entry(unit.map(f64::to_bits).to_vec()).or_insert_with(|| {
                            let law = t.push_law(Law::default());
                            parts.push(Part { law, thrust: unit[0], torque: [unit[1], unit[2], unit[3]] });
                            law
                        });
                        list.push((i, law, c.share));
                    }
                    k.load
                }
            };
            // (a zone that only measures the flow leaves the step as it is)
            let acts = |law: u32| matches!(z.action, Action::Disk(_)) || t.laws[law as usize].acts();
            for &(i, law, _) in list.iter().filter(|c| acts(c.1)) {
                if let Some(v) = over.get_mut(&i) {
                    v.push(law);
                } else if t.of[i] != 0 {
                    over.insert(i, vec![t.of[i] - 1, law]);
                } else {
                    t.of[i] = law + 1;
                }
            }
            t.cells.push(list.into_iter().map(|(i, law, share)| ZoneCell { cell: i as u32, law, share: share as f32 }).collect());
            t.parts.push(parts);
            t.loads.push(load);
            t.openings.push(if z.through { z.openings(g, room, fluid) } else { vec![] });
        }
        let mut known: HashMap<Vec<u32>, u32> = HashMap::new();
        for (i, laws) in over {
            let k = *known.entry(laws.clone()).or_insert_with(|| {
                let k = t.push_law(Law::default());
                t.sums.push((k, laws));
                k
            });
            t.of[i] = k + 1;
        }
        t.zones = zones;
        let loads = loads.map_or_else(|| t.loads.clone(), |l| l.to_vec());
        t.set_loads(&loads);
        t
    }

    fn push_law(&mut self, l: Law) -> u32 {
        self.laws.push(l);
        self.laws.len() as u32 - 1
    }

    /// Let the disks push as hard as `loads` says, one per zone (what it says of other zones counts for nothing).
    pub(crate) fn set_loads(&mut self, loads: &[Load]) {
        assert_eq!(loads.len(), self.loads.len());
        self.loads = loads.to_vec();
        // the thrust goes with cells⁴/step² and what it loses per speed with cells³/step: 16/4 and
        // 8/2; the torque with cells⁵/step²: 32/4
        let (four, eight) = (4f64.powi(self.level as i32), 8f64.powi(self.level as i32));
        for ((z, load), parts) in self.zones.iter().zip(loads).zip(&self.parts) {
            let (_, axis) = axis_of(&z.shape);
            for p in parts {
                let push = std::array::from_fn(|a| four * load.thrust * p.thrust * axis[a] + eight * load.torque * p.torque[a]);
                let k = four * load.per_speed * p.thrust;
                let linear = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].map(|(a, b)| k * axis[a] * axis[b]);
                self.laws[p.law as usize] = Law::of(&Act { push, linear, quadratic: [0.0; 6] });
            }
        }
        for (k, laws) in &self.sums {
            let mut sum = Act::default();
            laws.iter().for_each(|&l| sum.add(1.0, &self.laws[l as usize].act()));
            self.laws[*k as usize] = Law::of(&sum);
        }
    }

    pub(crate) fn loads(&self) -> &[Load] {
        &self.loads
    }

    /// What acts in cell `idx`, if anything does.
    #[inline(always)]
    pub(crate) fn at(&self, idx: usize) -> Option<&Law> {
        match self.of.get(idx) {
            None | Some(0) => None,
            Some(&k) => Some(&self.laws[k as usize - 1]),
        }
    }

    /// What the zones do to the flow over the cells `counted` says yes to, where `state` gives a
    /// cell's density and velocity.
    pub(crate) fn act_on(&self, counted: impl Fn(usize) -> bool + Sync, state: impl Fn(usize) -> (f64, V3) + Sync) -> Vec<ZoneLoad> {
        const CHUNK: usize = 4096;
        self.cells
            .iter()
            .zip(&self.openings)
            .map(|(list, openings)| {
                // in fixed chunks added in order: the same sum however the threads run
                let parts: Vec<ZoneLoad> = list
                    .par_chunks(CHUNK)
                    .map(|cells| {
                        let mut l = ZoneLoad::default();
                        for c in cells.iter().filter(|c| counted(c.cell as usize)) {
                            let (rho, u) = state(c.cell as usize);
                            let share = c.share as f64;
                            let f = self.laws[c.law as usize].force(u);
                            l.add(&ZoneLoad {
                                force: f.map(|x| rho * x),
                                velocity: u.map(|x| x * share),
                                speed: share * dot(u, u).sqrt(),
                                volume: share,
                                power: rho * dot(f, u),
                                inflow: 0.0,
                            });
                        }
                        l
                    })
                    .collect();
                let mut sum = ZoneLoad::default();
                parts.iter().for_each(|p| sum.add(p));
                sum.inflow = openings.iter().filter(|o| counted(o.cell as usize)).map(|o| dot(state(o.cell as usize).1, o.area.map(f64::from)).max(0.0)).sum();
                sum
            })
            .collect()
    }
}

/// The centre and the unit axis of a cylinder (the first axis for other shapes, which no disk has).
fn axis_of(s: &ZoneShape) -> (V3, V3) {
    match s {
        ZoneShape::Cylinder { centre, axis, .. } => (*centre, fluidcraft_case::setup::unit(*axis).unwrap_or([1.0, 0.0, 0.0])),
        _ => ([0.0; 3], [1.0, 0.0, 0.0]),
    }
}

/// Where the cells of `g` begin and end, m.
pub(crate) fn ends(g: &Grid) -> (V3, V3) {
    let d = g.dims();
    (g.origin.map(|x| x - 0.5 * g.dx), std::array::from_fn(|a| g.origin[a] + (d[a] as f64 - 0.5) * g.dx))
}

impl ForceZone {
    /// The cells of `g` the zone covers, and for a disk also the cells it would cover did the grid
    /// fill all of `room`: its load is spread over all of them.
    fn cut(&self, g: &Grid, room: (V3, V3)) -> Vec<Cut> {
        let (lo, hi) = self.shape.bounds();
        let (from, to) = if matches!(self.action, Action::Disk(_)) { room } else { ends(g) };
        // (cells whose centres lie in there)
        let first: [i64; 3] = std::array::from_fn(|a| (((lo[a] - g.origin[a]) / g.dx - 0.5).floor() as i64).max(((from[a] - g.origin[a]) / g.dx).ceil() as i64));
        let last: [i64; 3] = std::array::from_fn(|a| (((hi[a] - g.origin[a]) / g.dx + 0.5).ceil() as i64).min(((to[a] - g.origin[a]) / g.dx).floor() as i64));
        if (0..3).any(|a| last[a] < first[a]) {
            return vec![];
        }
        // points a side looked at in the cells the zone's surface goes through: more of them where
        // it is thin, and most of its cells are such
        let thin = (0..3).any(|a| hi[a] - lo[a] < 4.0 * g.dx) || matches!(self.shape, ZoneShape::Cylinder { length, .. } if length < 4.0 * g.dx);
        let n = if thin { 8 } else { 4 };
        let row = |y: i64, z: i64| (first[0]..=last[0]).filter_map(move |x| self.cut_cell(g, [x, y, z], n));
        (first[2]..=last[2]).into_par_iter().flat_map_iter(|z| (first[1]..=last[1]).flat_map(move |y| row(y, z)).collect::<Vec<_>>()).collect()
    }

    /// The surface on `g` of what `room` holds of the zone, cell by cell, where `fluid` gives the
    /// place of a cell that is fluid. In one cell the sides of a thin zone face opposite ways, and
    /// each has an entry.
    fn openings(&self, g: &Grid, room: (V3, V3), fluid: impl Fn([i64; 3]) -> Option<usize>) -> Vec<Opening> {
        let mut sum: BTreeMap<(usize, [i8; 3]), V3> = BTreeMap::new();
        for (p, into) in self.shape.surface(g.dx, room, ends(g)) {
            // the flow just inside: where the surface lies between two cells, that of the zone's
            let step = 0.01 * g.dx / dot(into, into).sqrt();
            let Some(i) = fluid(std::array::from_fn(|a| ((p[a] + step * into[a] - g.origin[a]) / g.dx).round() as i64)) else { continue };
            let way = into.map(|x| if x > 0.0 { 1 } else if x < 0.0 { -1 } else { 0 });
            let area = sum.entry((i, way)).or_default();
            (0..3).for_each(|a| area[a] += into[a] / (g.dx * g.dx));
        }
        sum.into_iter().map(|((i, _), area)| Opening { cell: i as u32, area: area.map(|x| x as f32) }).collect()
    }

    /// Cell `cell` of `g` as the zone covers it, None when it does not.
    fn cut_cell(&self, g: &Grid, cell: [i64; 3], n: usize) -> Option<Cut> {
        let centre: V3 = std::array::from_fn(|a| g.origin[a] + cell[a] as f64 * g.dx);
        // no point of the cell is further from its centre
        let reach = 0.5 * 3f64.sqrt() * g.dx;
        let gap = self.shape.distance(centre);
        if gap >= reach {
            return None;
        }
        let mut cut = Cut { cell, share: 0.0, act: Act::default(), axial: 0.0, around: [0.0; 3] };
        let (middle, axis) = axis_of(&self.shape);
        // the way from the axis to a point, and how far it is
        let from_axis = |p: V3| {
            let d = sub(p, middle);
            let along = dot(d, axis);
            let out: V3 = std::array::from_fn(|a| d[a] - along * axis[a]);
            (out, dot(out, out).sqrt())
        };
        let look = |cut: &mut Cut, weight: f64, p: V3| match &self.action {
            Action::Law(f) => {
                cut.share += weight;
                cut.act.add(weight, &f(p, g.dx));
            }
            Action::Measure { hub } => {
                if *hub <= 0.0 || from_axis(p).1 >= *hub {
                    cut.share += weight;
                }
            }
            Action::Disk(k) => {
                let (out, r) = from_axis(p);
                if r < k.hub {
                    return;
                }
                cut.share += weight;
                let (axial, around) = (k.shape)(r);
                cut.axial += weight * axial;
                if r > 0.0 {
                    let e = cross(axis, out);
                    (0..3).for_each(|a| cut.around[a] += weight * around * e[a] / r);
                }
            }
        };
        if gap <= -reach && matches!(self.action, Action::Law(_)) {
            look(&mut cut, 1.0, centre);
            return Some(cut);
        }
        // the part of the cell in the box around the zone, looked at point by point
        let (lo, hi) = self.shape.bounds();
        let lo: V3 = std::array::from_fn(|a| (centre[a] - 0.5 * g.dx).max(lo[a]));
        let hi: V3 = std::array::from_fn(|a| (centre[a] + 0.5 * g.dx).min(hi[a]));
        if (0..3).any(|a| hi[a] <= lo[a]) {
            return None;
        }
        let weight = (0..3).map(|a| (hi[a] - lo[a]) / g.dx).product::<f64>() / (n * n * n) as f64;
        for k in 0..n * n * n {
            let i = [k % n, (k / n) % n, k / (n * n)];
            let p: V3 = std::array::from_fn(|a| lo[a] + (hi[a] - lo[a]) * (i[a] as f64 + 0.5) / n as f64);
            if self.shape.contains(p) {
                look(&mut cut, weight, p);
            }
        }
        (cut.share > 0.0).then_some(cut)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: V3, b: V3, limit: f64) -> bool {
        (0..3).all(|k| (a[k] - b[k]).abs() < limit)
    }

    /// Unit vectors along no axis.
    fn turned() -> [V3; 3] {
        let a = [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0];
        let b = [2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0];
        [a, b, cross(a, b)]
    }

    #[test]
    fn a_velocity_is_found_before_and_after_the_force() {
        let push = [2e-3, -1e-3, 5e-4];
        let acts = [
            Act { push, ..Default::default() },
            Act::even(0.4, 0.0),
            Act { push, ..Act::even(0.1, 5.0) },
            // different along each direction
            Act::along(turned(), [0.1, 0.4, 0.0], [3.0, 0.0, 6.0]),
            Act { push, ..Act::along(turned(), [0.0, 0.25, 0.0], [0.0, 5.0, 0.2]) },
        ];
        for a in acts {
            let l = Law::of(&a);
            for u in [[0.05, 0.0, 0.0], [-0.03, 0.08, 0.02], [0.0, 0.0, 1e-7], [0.1, 0.1, -0.05], [0.0; 3]] {
                let f = l.force(u);
                // f is what the law says
                let s = dot(u, u).sqrt();
                let r: Sym = std::array::from_fn(|i| a.linear[i] + a.quadratic[i] * s);
                let t = times(&r, u);
                assert!(close(f, [0, 1, 2].map(|k| a.push[k] - t[k]), 1e-8), "{a:?} at {u:?}");
                let (before, after) = ([0, 1, 2].map(|k| u[k] - 0.5 * f[k]), l.after(u));
                assert!(close(l.meet(before), u, 1e-13), "{a:?}: {:?} before, not {u:?}", l.meet(before));
                assert!(close(l.recover(after), u, 1e-13), "{a:?}: {:?} after, not {u:?}", l.recover(after));
            }
        }
    }

    #[test]
    fn no_resistance_turns_the_flow_round_or_breaks_down() {
        let even = Act::even(50.0, 1e3);
        let across = Act::along(turned(), [0.0, 50.0, 0.0], [1e3, 0.0, 20.0]);
        for l in [Law::of(&even), Law::of(&across)] {
            for v in [[0.05, 0.02, -0.01], [0.3, -0.3, 0.2]] {
                let u = l.meet(v);
                assert!(dot(u, v) > 0.0 && dot(u, u) < dot(v, v), "{u:?} from {v:?}");
                // past the fastest that can be read back there is still a number
                assert!(l.recover(v).iter().all(|x| x.is_finite()), "{:?}", l.recover(v));
            }
        }
        assert!((even.per_step(0.05) - 100.0).abs() < 1e-9);
        // the row sums hold the largest eigenvalue
        assert!(across.per_step(0.0) >= 50.0 - 1e-9);
    }

    fn zone(shape: ZoneShape, action: Action) -> ForceZone {
        ForceZone { name: "Zone".into(), shape, action, through: true }
    }

    fn holds(a: Act) -> Action {
        Action::Law(Box::new(move |_, _| a))
    }

    #[test]
    fn the_cells_share_the_zone_s_volume() {
        let g = Grid::new([40, 36, 32], [0.3, -0.2, 0.1], 0.25);
        let axis = [1.0, 0.7, 0.4];
        let shapes = [
            (ZoneShape::Box { min: [2.03, 1.11, 2.0], max: [5.4, 1.2, 6.77] }, 1e-6),
            (ZoneShape::Sphere { centre: [5.1, 4.0, 4.05], radius: 2.2 }, 2e-3),
            (ZoneShape::Cylinder { centre: [5.0, 4.0, 4.0], axis, radius: 2.0, length: 3.0 }, 2e-3),
            // a slanted disk thinner than a cell
            (ZoneShape::Cylinder { centre: [5.0, 4.0, 4.0], axis, radius: 2.0, length: 0.2 }, 1e-2),
        ];
        for (shape, limit) in shapes {
            let volume = shape.volume();
            let t = ZoneTable::new(&g, &vec![FLUID; g.n()], Arc::new(vec![zone(shape, holds(Act::even(0.1, 0.0)))]), 0, ends(&g), None);
            let sum: f64 = t.cells[0].iter().map(|c| c.share as f64).sum();
            let got = sum * g.dx.powi(3);
            assert!((got / volume - 1.0).abs() < limit, "{:?}: {got}, not {volume}", t.zones[0].shape);
            // what a cell holds back goes with its share
            for c in &t.cells[0] {
                assert!((t.laws[c.law as usize].linear[0] - 0.1 * c.share).abs() < 1e-6);
                assert_eq!(t.of[c.cell as usize], c.law + 1);
            }
        }
    }

    /// The force of a table's disk on still fluid and its moment about `about` (lattice units of the grid).
    fn push_of(t: &ZoneTable, g: &Grid, about: V3) -> (V3, V3) {
        let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
        for c in &t.cells[0] {
            let f = t.laws[c.law as usize].force([0.0; 3]);
            let p = g.coords3(c.cell as usize);
            let x = g.center(p[0], p[1], p[2]);
            let m = cross(std::array::from_fn(|a| (x[a] - about[a]) / g.dx), f);
            for a in 0..3 {
                force[a] += f[a];
                moment[a] += m[a];
            }
        }
        (force, moment)
    }

    #[test]
    fn a_disk_pushes_with_its_thrust_and_torque() {
        let axis = [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0];
        let centre = [0.07, 0.02, -0.04];
        let disk = |load| {
            let shape = Box::new(|r: f64| (r * (1.0 - r).max(0.0).sqrt(), (1.0 - r).max(0.0).sqrt()));
            zone(ZoneShape::Cylinder { centre, axis: axis.map(|x| 3.0 * x), radius: 1.0, length: 0.3 }, Action::Disk(Disk { hub: 0.2, shape, load }))
        };
        let load = Load { thrust: 0.8, per_speed: 0.0, torque: -2.5 };
        let along = |v: V3| axis.map(|x| x * dot(v, axis));
        // the same disk on two grids: the force in m⁴/s² must not change with the cells
        for level in 0..2u32 {
            let k = (1usize << level) as f64;
            let n = 28 << level;
            let g = Grid::new([n; 3], [-1.4 + 0.05 / k; 3], 0.1 / k);
            let mut t = ZoneTable::new(&g, &vec![FLUID; g.n()], Arc::new(vec![disk(load)]), level, ends(&g), None);
            let (f, m) = push_of(&t, &g, centre);
            let (thrust, torque) = (load.thrust * 4f64.powi(level as i32), load.torque * 8f64.powi(level as i32));
            assert!((dot(f, axis) / thrust - 1.0).abs() < 1e-5, "level {level}: {f:?} for {thrust}");
            assert!((dot(m, axis) / torque - 1.0).abs() < 1e-5, "level {level}: {m:?} for {torque}");
            // and nothing across the axis but what the cells leave of a sum around it
            assert!(close(f, along(f), 0.02 * thrust), "level {level}: {f:?}");
            // twice the thrust, and none of it left when the fluid runs through at the right speed
            t.set_loads(&[Load { thrust: 1.6, per_speed: 20.0, torque: 0.0 }]);
            let l = t.act_on(|_| true, |_| (1.0, axis.map(|x| 0.05 * x)))[0].from_finer(level);
            assert!((dot(l.force, axis) - 0.6).abs() < 1e-5, "level {level}: {l:?}");
            assert_eq!(t.loads()[0].thrust, 1.6);
        }
        // on a finer grid that holds only half of the disk, its cells push with half of the thrust
        let g = Grid::new([28, 56, 56], [centre[0] + 0.025, -1.375, -1.375], 0.05);
        let half = |room| {
            let t = ZoneTable::new(&g, &vec![FLUID; g.n()], Arc::new(vec![disk(load)]), 1, room, None);
            dot(push_of(&t, &g, centre).0, axis) / (4.0 * load.thrust)
        };
        let all = half(([-2.0; 3], [2.0; 3]));
        assert!((all - 0.5).abs() < 0.03, "{all} of the thrust on half of the disk");
        // and with all of it when there is no more of the tunnel than that
        let all = half(ends(&g));
        assert!((all - 1.0).abs() < 1e-5, "{all} of the thrust on what the tunnel holds of the disk");
    }

    /// A zone in the wrong unit, a thousand times as large as the tunnel, takes no more time than the tunnel's cells.
    #[test]
    fn a_vast_zone_is_cut_where_the_grid_ends() {
        let g = Grid::new([12; 3], [0.5; 3], 1.0);
        let all = |k: usize| -> (V3, V3) { (std::array::from_fn(|a| if a == k { 3.0 } else { -1e9 }), [1e9; 3]) };
        let (min, max) = all(0);
        let load = Load { thrust: 1.0, ..Default::default() };
        let axis = [1.0, 0.0, 0.0];
        let vast = |r: f64| ZoneShape::Cylinder { centre: [6.0; 3], axis, radius: r, length: 2.0 };
        let zones = vec![
            zone(ZoneShape::Box { min, max }, holds(Act::even(0.1, 0.0))),
            zone(vast(1e9), Action::Disk(Disk { hub: 0.0, shape: Box::new(|_| (1.0, 0.0)), load })),
            zone(ZoneShape::Sphere { centre: [6.0; 3], radius: 1e9 }, holds(Act::even(0.1, 0.0))),
        ];
        let t = ZoneTable::new(&g, &vec![FLUID; g.n()], Arc::new(zones), 0, ends(&g), None);
        let l = t.act_on(|_| true, |_| (1.0, [0.05, 0.0, 0.0]));
        assert!((l[0].volume - 9.0 * 144.0).abs() < 1e-6 && (l[1].volume - 288.0).abs() < 1e-3, "{l:?}");
        // the stream comes in through what the tunnel holds of the zone's sides
        assert!((l[0].inflow / (0.05 * 144.0) - 1.0).abs() < 1e-5 && (l[1].force[0] - 1.0).abs() < 1e-5, "{l:?}");
        assert!((l[0].power / (-0.1 * 0.05 * 0.05 * l[0].volume) - 1.0).abs() < 1e-5, "{l:?}");
        // and into one that reaches out of it on every side where the tunnel begins
        assert!((l[2].volume - 1728.0).abs() < 1e-6 && (l[2].inflow / (0.05 * 144.0) - 1.0).abs() < 1e-5, "{l:?}");
    }

    #[test]
    fn a_zone_that_only_measures_leaves_the_step_alone() {
        let g = Grid::new([8; 3], [0.5; 3], 1.0);
        let shape = ZoneShape::Box { min: [2.0; 3], max: [5.0; 3] };
        let ring = ZoneShape::Cylinder { centre: [4.0; 3], axis: [0.0, 0.0, 1.0], radius: 3.0, length: 2.0 };
        let zones = vec![zone(shape.clone(), holds(Act::default())), zone(shape, Action::Measure { hub: 0.0 }), zone(ring, Action::Measure { hub: 1.5 })];
        let t = ZoneTable::new(&g, &vec![FLUID; g.n()], Arc::new(zones), 0, ends(&g), None);
        assert!(t.of.iter().all(|&k| k == 0) && t.at(g.idx(3, 3, 3)).is_none());
        let l = t.act_on(|_| true, |_| (1.0, [0.03, 0.04, 0.0]));
        assert!(l.iter().all(|l| (l.mean_speed() - 0.05).abs() < 1e-9 && l.force == [0.0; 3]), "{l:?}");
        assert!(l[0].volume == 27.0 && l[1].volume == 27.0 && (l[2].volume / (2.0 * std::f64::consts::PI * (9.0 - 2.25)) - 1.0).abs() < 0.02, "{l:?}");
    }

    #[test]
    fn zones_over_each_other_add_up() {
        let g = Grid::new([10, 4, 4], [0.5; 3], 1.0);
        let slab = |a: f64, b: f64| ZoneShape::Box { min: [a, -1.0, -1.0], max: [b, 9.0, 9.0] };
        let push = Act { push: [1e-3, 0.0, 0.0], ..Default::default() };
        let zones = vec![zone(slab(1.0, 6.0), holds(Act::even(0.1, 0.0))), zone(slab(4.0, 9.0), holds(Act::even(0.0, 2.0))), zone(slab(5.0, 7.0), holds(push))];
        let mut flags = vec![FLUID; g.n()];
        flags[g.idx(5, 0, 0)] = crate::solver::BODY;
        let t = ZoneTable::new(&g, &flags, Arc::new(zones), 0, ends(&g), None);
        let u = [0.05, 0.02, 0.0];
        let speed = dot(u, u).sqrt();
        for x in 0..10 {
            let want = [
                -if (1..6).contains(&x) { 0.1 } else { 0.0 } * u[0] - if (4..9).contains(&x) { 2.0 * speed } else { 0.0 } * u[0] + if (5..7).contains(&x) { 1e-3 } else { 0.0 },
                -if (1..6).contains(&x) { 0.1 } else { 0.0 } * u[1] - if (4..9).contains(&x) { 2.0 * speed } else { 0.0 } * u[1],
                0.0,
            ];
            let f = t.at(g.idx(x, 1, 1)).map_or([0.0; 3], |l| l.force(u));
            assert!(close(f, want, 1e-8), "cell {x}: {f:?}, not {want:?}");
        }
        assert!(t.at(g.idx(5, 0, 0)).is_none(), "nothing acts in a part");
        // each zone's own force, also where they lie over each other
        let l = t.act_on(|_| true, |_| (1.0, u));
        assert!((l[0].force[1] + 0.1 * u[1] * 79.0).abs() < 1e-7 && (l[2].force[0] - 1e-3 * 31.0).abs() < 1e-7, "{l:?}");
        assert_eq!((l[0].volume, l[1].volume, l[2].volume), (79.0, 79.0, 31.0));
    }
}
