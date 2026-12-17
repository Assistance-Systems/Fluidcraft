// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mooring lines and spring couplings that hold a free body ("Catenary coupling" and "Linear
//! spring coupling" of a DFBI body in STAR-CCM+, external forces on a six-DOF body in Fluent).
//!
//! Each line runs from an anchor fixed in the world to a fairlead on the body. Every coupling
//! iteration the lines are evaluated at the body's trial pose and velocity, and their forces at
//! the fairleads, with the moments about the centre of gravity, are added to the fluid loads
//! before the 6-DOF model takes them ([`Moored`]), so an implicit coupling stays implicit:
//! the lines and the flow see the same trial motion and converge together. Gravity and the
//! body's buoyancy are not touched.
//!
//! The lines:
//! * [`catenary`]: the quasi-static elastic catenary with the part on the seabed (Irvine 1981;
//!   Faltinsen 1990, ch. 8; Jonkman 2007, sec. 4.2).
//! * a linear spring and damper along the line between the fairlead and a fixed point, T = k (ℓ
//!   − ℓ₀) + c ℓ̇, pushing as well as pulling unless it is "tension only" (a rope, slack when
//!   shorter than its rest length);
//! * a taut elastic line, straight and weightless, T = EA/L (ℓ − L) + c ℓ̇ when stretched and
//!   slack (no force) below its unstretched length.
//!
//! Without CFD, [`MooringSystem::offset_curve`] gives the restoring force against an offset of
//! the body (the mooring's static offset–tension curve), [`MooringSystem::stiffness`] its
//! stiffness and [`natural_periods`] the periods of the moored body on its lines alone.

pub mod catenary;
pub mod dynamic;
pub mod setup;

use crate::contract::{BodyLoads, CheckpointError, Checkpointable, MotionModel, Reader, RigidBodyState, Writer};
use crate::math::{Mat3, Vec3};
use crate::sixdof::SixDof;
use crate::state::Kinematics;
use catenary::{CatenaryLine, Shape};
use dynamic::{DynamicLine, Env, Path, Water};

/// One line as a run uses it.
#[derive(Clone, Debug, PartialEq)]
pub struct Line {
    pub name: String,
    /// Fixed end, world coordinates, m.
    pub anchor: Vec3,
    /// End on the body, in the body's geometry coordinates (the frame its CG is given in), m.
    pub fairlead: Vec3,
    pub kind: LineKind,
    /// Minimum breaking load, N.
    pub mbl: Option<f64>,
}

/// What the line is.
#[derive(Clone, Debug, PartialEq)]
pub enum LineKind {
    /// Quasi-static elastic catenary; `last` is the last solution (H, V), the next one's start.
    Catenary { line: CatenaryLine, last: Option<(f64, f64)> },
    /// Linear spring and damper along the line.
    Spring { stiffness: f64, rest: f64, damping: f64, tension_only: bool },
    /// Straight weightless elastic line, slack below its unstretched length.
    Taut { ea: f64, length: f64, damping: f64 },
    /// Lumped-mass line with its own motion (see [`dynamic`]); the statics are its catenary's.
    Dynamic { line: Box<DynamicLine> },
}

impl LineKind {
    pub fn label(&self) -> &'static str {
        match self {
            LineKind::Catenary { .. } => "catenary line",
            LineKind::Spring { .. } => "spring",
            LineKind::Taut { .. } => "taut line",
            LineKind::Dynamic { .. } => "dynamic line",
        }
    }
}

/// How a line was at one moment.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LineState {
    /// Tension at the fairlead, N (negative: a spring pushing).
    pub tension: f64,
    /// Tension at the anchor, N.
    pub anchor_tension: f64,
    /// The line's force on the body at the fairlead, world frame, N.
    pub force: Vec3,
    /// The fairlead in the world, m.
    pub fairlead: Vec3,
    /// Length resting on the seabed (catenary), m.
    pub laid: f64,
    /// No tension: a rope or taut line shorter than its length, or a catenary lying in a heap.
    pub slack: bool,
    /// Pulled straight past its unstretched length (a catenary that no longer hangs).
    pub taut: bool,
    /// The anchor is lifted: a catenary with no part on the seabed pulls its anchor up.
    pub uplift: bool,
    /// Rate of rise of the tension over the last coupling step, N/s (dynamic lines).
    pub rise_rate: f64,
}

/// The coupling step in progress: the dynamic lines' fairleads where they started.
#[derive(Clone, Debug, PartialEq)]
struct StepInfo {
    t0: f64,
    dt: f64,
    starts: Vec<(Vec3, Vec3)>,
    /// The fairlead motion of each line's last trial (position, velocity): the same trial is
    /// not advanced twice.
    trial: Vec<Option<(Vec3, Vec3)>>,
}

/// The lines of one body.
#[derive(Clone, Debug, PartialEq)]
pub struct MooringSystem {
    pub lines: Vec<Line>,
    /// The body's centre of gravity in its geometry coordinates, m: the fairleads' origin.
    pub cg: Vec3,
    /// Unit vector up (against gravity): the catenaries hang along it.
    pub up: Vec3,
    states: Vec<LineState>,
    notes: Vec<String>,
    /// The water the dynamic lines move in (None: still water, plus the lines' own current).
    water: Option<Water>,
    step: Option<StepInfo>,
    /// Evaluate dynamic lines by their statics (offset curves, pretensions).
    statics: bool,
}

impl MooringSystem {
    pub fn new(lines: Vec<Line>, cg: Vec3, up: Vec3) -> MooringSystem {
        let n = lines.len();
        let up = if up.norm() > 0.0 { up.normalized() } else { Vec3::Z };
        MooringSystem { lines, cg, up, states: vec![LineState::default(); n], notes: vec![], water: None, step: None, statics: false }
    }

    pub fn is_empty(&self) -> bool {
        self.lines.is_empty()
    }

    /// The lines' states at the last evaluation.
    pub fn states(&self) -> &[LineState] {
        &self.states
    }

    /// What the lines had to say since the last call (a line that could not be solved), once.
    pub fn take_notes(&mut self) -> Vec<String> {
        std::mem::take(&mut self.notes)
    }

    fn note(&mut self, n: String) {
        if !self.notes.contains(&n) {
            self.notes.push(n);
        }
    }

    /// The lines' loads on the body at kinematics `k` (world frame, moment about the CG), and
    /// keep each line's state.
    pub fn loads(&mut self, k: &Kinematics) -> BodyLoads {
        let (mut f, mut m) = (Vec3::ZERO, Vec3::ZERO);
        let (cg, up) = (self.cg, self.up);
        let mut notes = vec![];
        let (water, statics) = (self.water.clone(), self.statics);
        for (i, line) in self.lines.iter_mut().enumerate() {
            let r = k.quat.rotate(line.fairlead - cg);
            let (s, note) = if matches!(line.kind, LineKind::Dynamic { .. }) {
                evaluate_dynamic(line, k.pos + r, k.vel + k.omega.cross(r), up, water.as_ref(), self.step.as_mut().filter(|_| !statics), statics, i)
            } else {
                evaluate(line, k.pos + r, k.vel + k.omega.cross(r), up)
            };
            f += s.force;
            m += r.cross(s.force);
            self.states[i] = s;
            notes.extend(note);
        }
        for n in notes {
            self.note(n);
        }
        crate::state::loads(f, m)
    }

    /// The lines' loads with the body at rest at kinematics `k` (velocities ignored).
    pub fn static_loads(&mut self, k: &Kinematics) -> BodyLoads {
        self.statics = true;
        let l = self.loads(&Kinematics { pos: k.pos, quat: k.quat, ..Default::default() });
        self.statics = false;
        l
    }

    /// True when a line has a motion of its own (a dynamic line).
    pub fn has_dynamic(&self) -> bool {
        self.lines.iter().any(|l| matches!(l.kind, LineKind::Dynamic { .. }))
    }

    /// The water velocity the dynamic lines' nodes feel (waves, current), in the world frame.
    pub fn set_water(&mut self, w: Option<Water>) {
        self.water = w;
    }

    fn fairlead_of(&self, line: &Line, k: &Kinematics) -> (Vec3, Vec3) {
        let r = k.quat.rotate(line.fairlead - self.cg);
        (k.pos + r, k.vel + k.omega.cross(r))
    }

    /// Place the dynamic lines' nodes on their catenaries for the body at `k` (the ones not
    /// started yet).
    pub fn init_dynamic(&mut self, k: &Kinematics) {
        let (up, water) = (self.up, self.water.clone());
        let mut notes = vec![];
        for i in 0..self.lines.len() {
            let (f, _) = self.fairlead_of(&self.lines[i], k);
            let line = &mut self.lines[i];
            let anchor = line.anchor;
            if let LineKind::Dynamic { line: d } = &mut line.kind {
                if !d.started() {
                    let env = Env { up, anchor, water: water.as_ref() };
                    notes.extend(d.start(&env, f).map(|n| format!("mooring line \"{}\": {n}", line.name)));
                }
            }
        }
        for n in notes {
            self.note(n);
        }
    }

    /// A coupling step of `dt` from time `t0` begins, the body committed at `k`: the dynamic
    /// lines' fairleads are where they are, and each trial of the step advances the lines from
    /// there.
    pub fn begin_step(&mut self, k: &Kinematics, t0: f64, dt: f64) {
        if !self.has_dynamic() {
            return;
        }
        self.init_dynamic(k);
        let starts = self.lines.iter().map(|l| self.fairlead_of(l, k)).collect();
        self.step = Some(StepInfo { t0, dt, starts, trial: vec![None; self.lines.len()] });
    }

    /// The step ends: the dynamic lines keep the state of the last trial (`accept`) or go back.
    pub fn end_step(&mut self, accept: bool) {
        if self.step.take().is_none() {
            return;
        }
        for l in self.lines.iter_mut() {
            if let LineKind::Dynamic { line: d } = &mut l.kind {
                if accept {
                    d.accept();
                } else {
                    d.rollback();
                }
            }
        }
    }

    /// The node polylines of the dynamic lines (world frame), per line (None for the others).
    pub fn shapes(&self) -> Vec<Option<Vec<Vec3>>> {
        self.lines
            .iter()
            .map(|l| match &l.kind {
                LineKind::Dynamic { line } if line.started() => Some(line.nodes().to_vec()),
                _ => None,
            })
            .collect()
    }

    /// The largest tension rise rate of each dynamic line so far, N/s (None for the others).
    pub fn rise_rates(&self) -> Vec<Option<f64>> {
        self.lines
            .iter()
            .map(|l| match &l.kind {
                LineKind::Dynamic { line } => Some(line.max_rise_rate),
                _ => None,
            })
            .collect()
    }

    /// The static offset–tension curve: the lines' restoring force and moment (about the CG)
    /// with the body moved from `k0` by each offset along the unit direction `dir` (its
    /// orientation kept), and each line's tension there.
    pub fn offset_curve(&mut self, k0: &Kinematics, dir: Vec3, offsets: &[f64]) -> Vec<OffsetPoint> {
        let d = if dir.norm() > 0.0 { dir.normalized() } else { Vec3::X };
        let saved = self.states.clone();
        let out = offsets
            .iter()
            .map(|&o| {
                let l = self.static_loads(&Kinematics { pos: k0.pos + d * o, quat: k0.quat, ..Default::default() });
                OffsetPoint {
                    offset: o,
                    force: l.force,
                    moment: l.moment,
                    tensions: self.states.iter().map(|s| s.tension).collect(),
                    slack: self.states.iter().map(|s| s.slack).collect(),
                    taut: self.states.iter().map(|s| s.taut).collect(),
                }
            })
            .collect();
        self.states = saved;
        out
    }

    /// The mooring's translational stiffness at `k0`: K[i][j] = −∂F_i/∂x_j, N/m, by central
    /// differences with steps `h` (m).
    pub fn stiffness(&mut self, k0: &Kinematics, h: f64) -> Mat3 {
        let mut kk = Mat3::ZERO;
        let saved = self.states.clone();
        for j in 0..3 {
            let mut e = Vec3::ZERO;
            e[j] = 1.0;
            let c = self.offset_curve(k0, e, &[-h, h]);
            for i in 0..3 {
                kk.0[i][j] = -(c[1].force[i] - c[0].force[i]) / (2.0 * h);
            }
        }
        self.states = saved;
        kk
    }

    /// Each line's tension with the body at rest at `k0` (the pretension at the start).
    pub fn pretensions(&mut self, k0: &Kinematics) -> Vec<LineState> {
        let saved = self.states.clone();
        self.static_loads(k0);
        let out = self.states.clone();
        self.states = saved;
        out
    }
}

/// One point of the offset–tension curve.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct OffsetPoint {
    /// Offset from the start position, m.
    pub offset: f64,
    /// Total force of the lines on the body, N (world frame).
    pub force: [f64; 3],
    /// Their moment about the CG, N·m.
    pub moment: [f64; 3],
    /// Each line's tension at the fairlead, N.
    pub tensions: Vec<f64>,
    pub slack: Vec<bool>,
    pub taut: Vec<bool>,
}

/// One line at fairlead `f` (world) moving at `vf`: its state, and a note when it could not be
/// solved as given.
fn evaluate(line: &mut Line, f: Vec3, vf: Vec3, up: Vec3) -> (LineState, Option<String>) {
    let d = f - line.anchor;
    let mut s = LineState { fairlead: f, ..Default::default() };
    let along = |len: f64| if len > 1e-12 { d / len } else { Vec3::ZERO };
    match &mut line.kind {
        LineKind::Catenary { line: c, last } => {
            let z = d.dot(up);
            let hv = d - up * z;
            let x = hv.norm();
            let eh = if x > 1e-12 { hv / x } else { Vec3::ZERO };
            match catenary::solve(c, x, z, *last) {
                Ok(sol) => {
                    *last = (sol.h > 0.0).then_some((sol.h, sol.v));
                    s.tension = sol.tension();
                    s.anchor_tension = sol.anchor_tension();
                    s.force = -(eh * sol.h) - up * sol.v;
                    s.laid = sol.laid;
                    s.slack = sol.shape == Shape::Slack && sol.h == 0.0;
                    s.taut = sol.shape == Shape::Taut;
                    s.uplift = c.seabed && sol.shape == Shape::Suspended && sol.anchor_v > 0.0;
                    (s, None)
                }
                Err(e) => {
                    // an inextensible line that cannot reach: it holds the body as a rod would,
                    // which a run cannot represent; leave it out and say so
                    *last = None;
                    s.taut = true;
                    (s, Some(format!("mooring line \"{}\": {e}; it is left out while it cannot reach", line.name)))
                }
            }
        }
        LineKind::Spring { stiffness, rest, damping, tension_only } => {
            let len = d.norm();
            let e = along(len);
            let rate = vf.dot(e);
            let mut t = *stiffness * (len - *rest) + *damping * rate;
            if *tension_only {
                if len <= *rest {
                    t = 0.0;
                    s.slack = true;
                } else {
                    t = t.max(0.0);
                }
            }
            s.tension = t;
            s.anchor_tension = t;
            s.force = -(e * t);
            (s, None)
        }
        LineKind::Taut { ea, length, damping } => {
            let len = d.norm();
            let e = along(len);
            if len <= *length {
                s.slack = true;
            } else {
                let t = (*ea / *length * (len - *length) + *damping * vf.dot(e)).max(0.0);
                s.tension = t;
                s.anchor_tension = t;
                s.force = -(e * t);
                s.slack = t == 0.0;
            }
            (s, None)
        }
        LineKind::Dynamic { .. } => (s, None),
    }
}

/// A dynamic line at fairlead `f` moving at `vf`: during a coupling step the line advances from
/// the step's start to this trial (the fairlead on a smooth path), and its force on the body is
/// what it carries at the end; outside a step it is the line's last state, or, for the statics
/// (offset curves, pretensions, a line not started), the force of the quasi-static catenary of
/// the same line (clump weights are left out there).
#[allow(clippy::too_many_arguments)]
fn evaluate_dynamic(line: &mut Line, f: Vec3, vf: Vec3, up: Vec3, water: Option<&Water>, step: Option<&mut StepInfo>, statics: bool, idx: usize) -> (LineState, Option<String>) {
    let anchor = line.anchor;
    let mut s = LineState { fairlead: f, ..Default::default() };
    let LineKind::Dynamic { line: d } = &mut line.kind else { unreachable!("a dynamic line") };
    let env = Env { up, anchor, water };
    if !statics && d.started() {
        if let Some(st) = step {
            let (p0, v0) = st.starts[idx];
            if st.trial[idx] != Some((f, vf)) {
                d.advance(&env, st.t0, &Path { p0, v0, p1: f, v1: vf, dt: st.dt });
                st.trial[idx] = Some((f, vf));
            }
        }
        s.force = d.fairlead_force();
        s.tension = s.force.norm();
        s.anchor_tension = d.anchor_tension();
        s.laid = d.laid(&env);
        s.slack = d.segment_tensions().last().is_some_and(|t| *t <= 0.0);
        s.rise_rate = d.rise_rate;
        let note = d
            .failed
            .then(|| format!("mooring line \"{}\": the dynamic line became unstable (a node's position is not a number): use more segments or a shorter time step", line.name));
        return (s, note);
    }
    // the quasi-static line of the same weight and stiffness
    let mut tmp = match d.catenary() {
        Some(c) => Line { name: line.name.clone(), anchor, fairlead: line.fairlead, kind: LineKind::Catenary { line: c, last: d.last }, mbl: None },
        None => Line { name: line.name.clone(), anchor, fairlead: line.fairlead, kind: LineKind::Taut { ea: d.ea, length: d.length, damping: 0.0 }, mbl: None },
    };
    let out = evaluate(&mut tmp, f, vf, up);
    if let LineKind::Catenary { last, .. } = tmp.kind {
        d.last = last;
    }
    out
}

/// Periods of the moored body on its lines alone (no hydrostatics, no added mass), s, along
/// the world axes x, y, z: 2π √(m / K_ii), None where the lines give no stiffness.
pub fn natural_periods(mass: f64, k: &Mat3) -> [Option<f64>; 3] {
    std::array::from_fn(|i| {
        let kii = k.0[i][i];
        (kii > 0.0 && mass > 0.0).then(|| 2.0 * std::f64::consts::PI * (mass / kii).sqrt())
    })
}

/// A free body held by its lines, as one [`MotionModel`]: the 6-DOF model with the lines'
/// loads at the trial motion added to the loads it is given, every coupling iteration.
pub struct Moored<'a> {
    pub body: &'a mut SixDof,
    pub mooring: &'a mut MooringSystem,
}

fn sum(a: &BodyLoads, b: &BodyLoads) -> BodyLoads {
    BodyLoads { force: std::array::from_fn(|i| a.force[i] + b.force[i]), moment: std::array::from_fn(|i| a.moment[i] + b.moment[i]) }
}

impl MotionModel for Moored<'_> {
    fn predict(&mut self, dt: f64) -> RigidBodyState {
        let k = self.body.committed();
        self.mooring.begin_step(&k, self.body.time(), dt);
        self.body.predict(dt)
    }
    fn correct(&mut self, loads: &BodyLoads) -> RigidBodyState {
        let k = self.body.kinematics();
        let m = self.mooring.loads(&k);
        self.body.correct(&sum(loads, &m))
    }
    fn commit(&mut self) {
        self.body.commit();
        // the record follows the committed motion
        let k = self.body.committed();
        self.mooring.loads(&k);
        self.mooring.end_step(true);
    }
    fn rollback(&mut self) {
        self.body.rollback();
        self.mooring.end_step(false);
    }
    fn state(&self) -> RigidBodyState {
        self.body.state()
    }
}

impl Checkpointable for MooringSystem {
    /// The dynamic lines' committed states (nothing for the other lines).
    fn save(&self, w: &mut Writer) {
        w.u64("lines", self.lines.len() as u64);
        for (i, l) in self.lines.iter().enumerate() {
            if let LineKind::Dynamic { line } = &l.kind {
                w.scope(&format!("line{i}"), |w| line.save(w));
            }
        }
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        if r.u64("lines")? as usize != self.lines.len() {
            return Err(CheckpointError::Mismatch("the restart file's mooring lines are not this case's".into()));
        }
        let (up, water) = (self.up, self.water.clone());
        for (i, l) in self.lines.iter_mut().enumerate() {
            let anchor = l.anchor;
            if let LineKind::Dynamic { line } = &mut l.kind {
                r.scope(&format!("line{i}"), |r| line.load(r))?;
                if line.started() {
                    let env = Env { up, anchor, water: water.as_ref() };
                    line.refresh(&env, 0.0);
                }
            }
        }
        Ok(())
    }
}

impl Checkpointable for Moored<'_> {
    fn save(&self, w: &mut Writer) {
        self.body.save(w);
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.body.load(r)
    }
}

impl MooringSystem {
    /// Start the body's 6-DOF model with the lines' loads at its starting motion, so its first
    /// step starts from the right accelerations.
    pub fn start(&mut self, body: &mut SixDof) {
        let k = body.committed();
        self.init_dynamic(&k);
        let l = self.loads(&k);
        body.set_initial_loads(l);
    }

    /// Advance `body` one step of `dt` held by these lines, with other loads (the fluid's) from
    /// `loads` at each trial motion, iterating `iters` times: [`SixDof::advance`] with the lines'
    /// loads added. For tests and for runs without CFD.
    pub fn advance(&mut self, body: &mut SixDof, dt: f64, mut loads: impl FnMut(&Kinematics) -> BodyLoads, iters: usize) -> Kinematics {
        let mut m = Moored { body, mooring: self };
        m.predict(dt);
        for _ in 0..iters.max(1) {
            let l = loads(&m.body.kinematics());
            m.correct(&l);
        }
        m.commit();
        m.body.committed()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;
    use crate::state::NO_LOADS;

    fn spring(k: f64, rest: f64, c: f64, tension_only: bool, anchor: Vec3, fairlead: Vec3) -> Line {
        Line { name: "s".into(), anchor, fairlead, kind: LineKind::Spring { stiffness: k, rest, damping: c, tension_only }, mbl: None }
    }

    #[test]
    fn spring_and_damper_loads_and_moment_about_the_cg() {
        // a spring from (10, 0, 1) to a fairlead 1 m above the CG, stretched by 1 m (the body's
        // geometry has its CG at (0, 1, 0); the body starts with its CG at the origin)
        let mut m = MooringSystem::new(vec![spring(100.0, 9.0, 0.0, false, v3(10.0, 0.0, 1.0), v3(0.0, 1.0, 1.0))], v3(0.0, 1.0, 0.0), Vec3::Z);
        let k = Kinematics { pos: v3(0.0, 0.0, 0.0), ..Default::default() };
        let l = m.loads(&k);
        // the fairlead is at (0, 0, 1): pulled +x by 100 N, which turns the body about +y
        assert!((Vec3::from(l.force) - v3(100.0, 0.0, 0.0)).norm() < 1e-9, "{:?}", l.force);
        assert!((Vec3::from(l.moment) - v3(0.0, 100.0, 0.0)).norm() < 1e-9, "{:?}", l.moment);
        // compressed by 1 m it pushes, unless it is a rope
        let k = Kinematics { pos: v3(2.0, 0.0, 0.0), ..Default::default() };
        assert!((m.loads(&k).force[0] + 100.0).abs() < 1e-9);
        m.lines[0].kind = LineKind::Spring { stiffness: 100.0, rest: 9.0, damping: 0.0, tension_only: true };
        assert_eq!(m.loads(&k).force, [0.0; 3]);
        assert!(m.states()[0].slack);
        // damping along the line: moving towards the anchor at 2 m/s while stretched by 1 m
        m.lines[0].kind = LineKind::Spring { stiffness: 100.0, rest: 9.0, damping: 30.0, tension_only: false };
        let k = Kinematics { vel: v3(2.0, 0.0, 0.0), ..Default::default() };
        assert!((m.loads(&k).force[0] - (100.0 - 60.0)).abs() < 1e-9);
        // a turning body: the fairlead's own speed counts (ω × r)
        let k = Kinematics { omega: v3(0.0, 2.0, 0.0), ..Default::default() };
        // r = (0, 0, 1) → v = ω × r = (2, 0, 0): the same 2 m/s towards the anchor
        assert!((m.loads(&k).force[0] - 40.0).abs() < 1e-9);
    }

    #[test]
    fn taut_line_is_slack_below_its_length() {
        let line = Line { name: "t".into(), anchor: v3(0.0, 0.0, -10.0), fairlead: Vec3::ZERO, kind: LineKind::Taut { ea: 1e6, length: 10.0, damping: 0.0 }, mbl: None };
        let mut m = MooringSystem::new(vec![line], Vec3::ZERO, Vec3::Z);
        let up = |z: f64| Kinematics { pos: v3(0.0, 0.0, z), ..Default::default() };
        assert_eq!(m.loads(&up(-0.5)).force, [0.0; 3]);
        assert!(m.states()[0].slack);
        // stretched 1 %: 1e4 N downwards
        let l = m.loads(&up(0.1));
        assert!((l.force[2] + 1e4).abs() < 1e-6, "{:?}", l.force);
        assert!(!m.states()[0].slack);
    }

    #[test]
    fn mass_on_a_spring_decays_at_the_analytic_period() {
        // heave on a spring with a light damper, in vacuum (no gravity): m ẍ + c ẋ + k x = 0.
        // The trapezoidal 6-DOF integrator keeps the period to O((ω Δt)²).
        let (mass, k, c) = (1000.0f64, 4.0e4f64, 400.0f64);
        let wn = (k / mass).sqrt();
        let zeta = c / (2.0 * (k * mass).sqrt());
        let wd = wn * (1.0 - zeta * zeta).sqrt();
        let line = spring(k, 10.0, c, false, v3(0.0, 0.0, -10.0), Vec3::ZERO);
        let mut m = MooringSystem::new(vec![line], Vec3::ZERO, Vec3::Z);
        let x0 = 0.2;
        let mut body = SixDof::new(mass, Mat3::diag(v3(1e3, 1e3, 1e3)), Kinematics { pos: v3(0.0, 0.0, x0), ..Default::default() }).with_gravity(Vec3::ZERO);
        m.start(&mut body);
        let period = 2.0 * std::f64::consts::PI / wd;
        let dt = period / 200.0;
        let mut t = 0.0;
        let mut last = (0.0, x0);
        let mut crossings = vec![];
        let mut worst: f64 = 0.0;
        while t < 4.0 * period {
            let s = m.advance(&mut body, dt, |_| NO_LOADS, 2);
            t += dt;
            let x = s.pos.z;
            // the exact damped motion from rest at x0
            let exact = x0 * (-zeta * wn * t).exp() * ((wd * t).cos() + zeta * wn / wd * (wd * t).sin());
            worst = worst.max((x - exact).abs());
            if last.1 > 0.0 && x <= 0.0 {
                // downward zero crossing, by linear interpolation
                crossings.push(last.0 + dt * last.1 / (last.1 - x));
            }
            last = (t, x);
        }
        let measured = (crossings[crossings.len() - 1] - crossings[0]) / (crossings.len() - 1) as f64;
        assert!((measured / period - 1.0).abs() < 2e-4, "period {measured} vs {period}");
        assert!(worst < 2e-3 * x0, "largest error {worst}");
        // natural period from the stiffness, as the advisor computes it
        let kk = m.stiffness(&Kinematics::default(), 1e-3);
        let tn = natural_periods(mass, &kk)[2].unwrap();
        assert!((tn / (2.0 * std::f64::consts::PI / wn) - 1.0).abs() < 1e-9, "{tn}");
        // a vertical spring at its rest length holds nothing sideways (only to third order)
        assert!(natural_periods(mass, &kk)[0].is_none_or(|t| t > 1e3 * tn), "{kk:?}");
    }

    #[test]
    fn moored_body_in_the_coupling_loop_matches_the_closure() {
        // the MotionModel adapter (what a CFD run uses) and the loads closure agree to round-off
        let line = spring(5e3, 1.0, 50.0, true, v3(5.0, 0.0, 0.0), v3(0.5, 0.0, 0.2));
        let mk = || SixDof::new(200.0, Mat3::diag(v3(50.0, 60.0, 70.0)), Kinematics { pos: v3(0.0, 0.0, 0.0), ..Default::default() }).with_gravity(Vec3::ZERO);
        let (mut a, mut b) = (mk(), mk());
        let (mut ma, mut mb) = (MooringSystem::new(vec![line.clone()], Vec3::ZERO, Vec3::Z), MooringSystem::new(vec![line], Vec3::ZERO, Vec3::Z));
        for _ in 0..50 {
            ma.advance(&mut a, 0.01, |_| NO_LOADS, 3);
            let mut adapter = Moored { body: &mut b, mooring: &mut mb };
            adapter.predict(0.01);
            for _ in 0..3 {
                adapter.correct(&NO_LOADS);
            }
            adapter.commit();
        }
        assert_eq!(a.committed(), b.committed());
        assert!(a.committed().pos.x > 0.5, "pulled towards the anchor: {:?}", a.committed().pos);
        assert!(a.committed().omega.norm() > 0.0, "a fairlead off the CG turns the body");
    }

    #[test]
    fn spread_mooring_offset_curve_is_symmetric_and_stiffens() {
        // four catenaries at 90°: the restoring force against surge is odd in the offset and
        // grows faster than linearly; sway is the same by symmetry
        let chain = CatenaryLine { length: 835.5, weight: 1065.0, ea: 7.536e8, seabed_friction: 0.0, seabed: true };
        let lines: Vec<Line> = (0..4)
            .map(|i| {
                let a = std::f64::consts::FRAC_PI_2 * i as f64;
                let (c, s) = (a.cos(), a.sin());
                Line {
                    name: format!("L{i}"),
                    anchor: v3(837.6 * c, 837.6 * s, -200.0),
                    fairlead: v3(40.9 * c, 40.9 * s, -14.0),
                    kind: LineKind::Catenary { line: chain, last: None },
                    mbl: None,
                }
            })
            .collect();
        let mut m = MooringSystem::new(lines, Vec3::ZERO, Vec3::Z);
        let k0 = Kinematics::default();
        let offs = [-20.0, -10.0, 0.0, 10.0, 20.0];
        let c = m.offset_curve(&k0, Vec3::X, &offs);
        assert!(c[2].force[0].abs() < 1e-6 * c[2].tensions[0], "balanced at the start: {:?}", c[2].force);
        assert!((c[0].force[0] + c[4].force[0]).abs() < 1e-6 * c[4].force[0].abs());
        assert!(c[3].force[0] < 0.0 && c[4].force[0] < 2.0 * c[3].force[0], "restoring and stiffening: {} {}", c[3].force[0], c[4].force[0]);
        // the line towards which the body moves slackens, the one behind tightens
        assert!(c[4].tensions[2] > c[2].tensions[2] && c[4].tensions[0] < c[2].tensions[0]);
        let kk = m.stiffness(&k0, 0.5);
        assert!((kk.0[0][0] / kk.0[1][1] - 1.0).abs() < 1e-6 && kk.0[0][0] > 0.0, "{kk:?}");
        // the lines pull the body down by their vertical tension
        let l = m.static_loads(&k0);
        assert!(l.force[2] < 0.0);
        let p = m.pretensions(&k0);
        assert!(p.iter().all(|s| s.tension > 0.0 && !s.slack && !s.taut && s.laid > 0.0));
    }
}
