// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mooring lines in a run and without one (`fluidcraft_motion::mooring`).
//!
//! In a run ([`MooringRun`]): the moving body's lines, built from the case, add their loads at
//! the fairleads to the fluid loads every coupling iteration ([`coupled`]); `mooring.csv` in the
//! run folder records each line's tension, anchor tension, fairlead position and acceleration,
//! length on the seabed and whether it is slack or pulled taut, every time step; at the end the
//! run says each line's largest tension, its share of the breaking load, and when it went slack
//! or taut.
//!
//! Without a run: `body.mooring_curve` gives a body's offset–tension curves (surge, sway,
//! heave), each line's pretension, the mooring's stiffness and the periods of the body on its
//! lines; [`advice_facts`] gives the advisor the same at the start plus the latest run's record.

use crate::commands::{cmd, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft_advisor::{MooringFacts, MooringLineFacts, MooringRunFacts};
use fluidcraft_case::mooring::{LineType, Sea};
use fluidcraft_case::motion::MotionModel;
use fluidcraft_case::setup::Setup;
pub use fluidcraft_motion::mooring::setup::{summary, LineShape, LineSummary, Summary};
pub use fluidcraft_motion::mooring::OffsetPoint;
use fluidcraft_motion::mooring::{setup as lines, Moored, MooringSystem};
use fluidcraft_motion::{Kinematics, SixDof, Vec3};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
use std::io::Write;
use std::path::Path;

/// The record of a run's lines, in its folder.
pub const FILE: &str = "mooring.csv";
/// The column dynamic lines add at the end of each row, one per dynamic line after all the lines'
/// own columns: the rate at which its tension rose over the time step (snap loads).
const RISE: &str = "tension rise rate [N/s]";
/// Columns of each line in [`FILE`], after the time.
const COLUMNS: [&str; 9] = ["tension [N]", "anchor tension [N]", "fairlead x [m]", "fairlead y [m]", "fairlead z [m]", "fairlead acceleration [m/s²]", "laid [m]", "slack", "taut"];

fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}

/// A force in N, kN or MN.
pub fn force(n: f64) -> String {
    match n.abs() {
        a if a >= 1e6 => format!("{:.3} MN", n / 1e6),
        a if a >= 1e3 => format!("{:.2} kN", n / 1e3),
        _ => format!("{n:.1} N"),
    }
}

/// What a run saw of one line.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LineRecord {
    pub name: String,
    /// Recorded time steps.
    pub steps: usize,
    /// Largest tension at the fairlead, N, and when.
    pub max: f64,
    pub max_at: f64,
    /// Mean tension, N.
    pub mean: f64,
    /// Steps slack, and steps pulled straight (a catenary that no longer hangs).
    pub slack: usize,
    pub taut: usize,
    /// When it first went slack, or was first pulled straight, s.
    pub first_slack: Option<f64>,
    pub first_taut: Option<f64>,
    /// Dynamic lines: the largest rate of rise of the tension over a time step, N/s, and when.
    pub max_rise: f64,
    pub max_rise_at: f64,
    /// A dynamic line.
    pub dynamic: bool,
    /// Times it took up its load again after being slack.
    pub reengaged: usize,
    /// Largest acceleration of its fairlead, m/s².
    pub max_acceleration: f64,
    sum: f64,
    was_slack: bool,
}

impl LineRecord {
    fn new(name: &str) -> LineRecord {
        LineRecord { name: name.into(), max: f64::NEG_INFINITY, ..Default::default() }
    }

    fn add(&mut self, t: f64, tension: f64, acc: f64, slack: bool, taut: bool, rise: Option<f64>) {
        if let Some(r) = rise.filter(|r| r.is_finite()) {
            self.dynamic = true;
            if r > self.max_rise {
                (self.max_rise, self.max_rise_at) = (r, t);
            }
        }
        if tension.is_finite() {
            if tension > self.max {
                (self.max, self.max_at) = (tension, t);
            }
            self.sum += tension;
        }
        self.steps += 1;
        self.mean = self.sum / self.steps as f64;
        if slack {
            self.slack += 1;
            self.first_slack.get_or_insert(t);
        } else if self.was_slack {
            self.reengaged += 1;
        }
        if taut {
            self.taut += 1;
            self.first_taut.get_or_insert(t);
        }
        self.was_slack = slack;
        if acc.is_finite() {
            self.max_acceleration = self.max_acceleration.max(acc);
        }
    }
}

/// A run's record of its lines ([`FILE`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Record {
    pub lines: Vec<LineRecord>,
    /// Recorded rows, and the largest time between two, s.
    pub rows: usize,
    pub max_dt: f64,
}

/// The record of a run folder's lines; None without one.
pub fn read(dir: &Path) -> Option<Record> {
    let text = std::fs::read_to_string(dir.join(FILE)).ok()?;
    let mut rows = text.split_inclusive('\n').filter(|l| l.ends_with('\n'));
    let head: Vec<&str> = rows.next()?.trim_end().split(',').collect();
    let n = head.iter().filter(|h| h.trim().ends_with(" anchor tension [N]")).count();
    let extra: Vec<usize> = (1 + n * COLUMNS.len()..head.len()).collect();
    let mut r = Record {
        lines: (0..n).map(|k| LineRecord::new(head[1 + k * COLUMNS.len()].trim().strip_suffix(" tension [N]").unwrap_or(head[1 + k * COLUMNS.len()]))).collect(),
        ..Default::default()
    };
    let mut last: Option<f64> = None;
    for line in rows {
        let v: Vec<f64> = line.trim_end().split(',').map(|x| x.trim().parse().unwrap_or(f64::NAN)).collect();
        if v.len() != head.len() || !v[0].is_finite() {
            continue;
        }
        let t = v[0];
        if let Some(p) = last {
            if t <= p {
                continue;
            }
            r.max_dt = r.max_dt.max(t - p);
        }
        last = Some(t);
        r.rows += 1;
        for (k, l) in r.lines.iter_mut().enumerate() {
            let c = &v[1 + k * COLUMNS.len()..1 + (k + 1) * COLUMNS.len()];
            let rise = extra.iter().find(|&&j| head[j].trim().strip_suffix(&format!(" {RISE}")) == Some(l.name.as_str())).map(|&j| v[j]);
            l.add(t, c[0], c[5], c[7] != 0.0, c[8] != 0.0, rise);
        }
    }
    Some(r)
}

/// The moving body's lines during a run.
pub struct MooringRun {
    pub system: MooringSystem,
    /// The body they hold.
    pub body: String,
    cg: Vec3,
    out: Option<std::io::BufWriter<std::fs::File>>,
    record: Record,
    last: Option<f64>,
    /// Indices of the dynamic lines.
    dynamic: Vec<usize>,
}

impl MooringRun {
    /// The lines of the run's moving body `moving` (None: the run moves no body), recorded in
    /// `dir` when given. None when the body has no lines; Err when a line cannot be used.
    pub fn new(setup: &Setup, moving: Option<&str>, dir: Option<&Path>) -> Result<Option<MooringRun>, String> {
        let Some(body) = moving.and_then(|m| setup.bodies.by_name(m)) else { return Ok(None) };
        let Some(system) = lines::system(setup, body)? else { return Ok(None) };
        let names: Vec<String> = system.lines.iter().map(|l| l.name.replace(',', ";")).collect();
        let dynamic: Vec<usize> = system.lines.iter().enumerate().filter(|(_, l)| matches!(l.kind, fluidcraft_motion::mooring::LineKind::Dynamic { .. })).map(|(i, _)| i).collect();
        let out = match dir {
            Some(d) => {
                let mut f = std::io::BufWriter::new(std::fs::File::create(d.join(FILE)).map_err(|e| format!("could not write the mooring record: {e}"))?);
                let head: Vec<String> = std::iter::once("time [s]".to_string())
                    .chain(names.iter().flat_map(|n| COLUMNS.iter().map(move |c| format!("{n} {c}"))))
                    .chain(dynamic.iter().map(|&i| format!("{} {RISE}", names[i])))
                    .collect();
                writeln!(f, "{}", head.join(",")).map_err(|e| format!("could not write the mooring record: {e}"))?;
                Some(f)
            }
            None => None,
        };
        let record = Record { lines: names.iter().map(|n| LineRecord::new(n)).collect(), ..Default::default() };
        Ok(Some(MooringRun { cg: body.cg.into(), system, body: body.name.clone(), out, record, last: None, dynamic }))
    }

    /// Start: the body's first accelerations take the lines' loads (not on a run that continues
    /// from a restart file, whose body has its own), and the record its first row. Returns a
    /// note on the lines' tensions at the start.
    pub fn start(&mut self, body: &mut SixDof, resumed: bool) -> String {
        if resumed {
            self.system.loads(&body.committed());
        } else {
            self.system.start(body);
        }
        self.record(body.time(), &body.committed());
        let each: Vec<String> = self.system.lines.iter().zip(self.system.states()).map(|(l, s)| format!("{} {}", l.name, force(s.tension))).collect();
        let mut note =
            format!("body \"{}\" is held by {} mooring line{} (tension at the start: {})", self.body, each.len(), if each.len() == 1 { "" } else { "s" }, each.join(", "));
        for l in &self.system.lines {
            if let fluidcraft_motion::mooring::LineKind::Dynamic { line: d } = &l.kind {
                note.push_str(&format!(
                    "; dynamic line \"{}\": {} segments of {:.1} m, own time step {:.1e} s{}{}",
                    l.name,
                    d.segments,
                    d.l0(),
                    d.stable_dt(),
                    if resumed {
                        ", state from the restart file"
                    } else if d.settle {
                        ", settled on its own equilibrium"
                    } else {
                        ", started on its catenary"
                    },
                    if d.clumps.is_empty() {
                        String::new()
                    } else {
                        format!(", {} clump weight{} or buoy{}", d.clumps.len(), if d.clumps.len() == 1 { "" } else { "s" }, if d.clumps.len() == 1 { "" } else { "s" })
                    }
                ));
            }
        }
        note
    }

    /// Record the lines after a committed time step at kinematics `k` (the lines were evaluated
    /// there as the step was committed). Returns what the lines had to say (a line that could
    /// not be solved), once.
    pub fn record(&mut self, time: f64, k: &Kinematics) -> Vec<String> {
        if self.last.is_some_and(|t| time <= t) {
            return self.system.take_notes();
        }
        if let Some(p) = self.last {
            self.record.max_dt = self.record.max_dt.max(time - p);
        }
        self.last = Some(time);
        self.record.rows += 1;
        let mut row = format!("{time:e}");
        let mut extra = String::new();
        for (i, ((l, s), r)) in self.system.lines.iter().zip(self.system.states()).zip(self.record.lines.iter_mut()).enumerate() {
            let acc = k.point_acceleration(l.fairlead - self.cg).norm();
            let dynamic = self.dynamic.contains(&i);
            r.add(time, s.tension, acc, s.slack, s.taut, dynamic.then_some(s.rise_rate));
            if dynamic {
                extra.push_str(&format!(",{:e}", s.rise_rate));
            }
            for v in [s.tension, s.anchor_tension, s.fairlead.x, s.fairlead.y, s.fairlead.z, acc, s.laid, f64::from(u8::from(s.slack)), f64::from(u8::from(s.taut))] {
                row.push_str(&format!(",{v:e}"));
            }
        }
        row.push_str(&extra);
        let r = self.out.as_mut().map_or(Ok(()), |f| writeln!(f, "{row}"));
        let mut notes = self.system.take_notes();
        notes.extend(self.lost(r));
        notes
    }

    /// The note on a write of the record that failed. The record ends there: a full disk would fail
    /// every row after it too.
    fn lost(&mut self, r: std::io::Result<()>) -> Option<String> {
        let e = r.err()?;
        self.out = None;
        Some(format!("writing the record of the mooring lines ({FILE}) failed: {e}. The run goes on, but the rest of their history is missing from its folder"))
    }

    /// Whether a restart file needs the lines' state (a dynamic line has its own).
    pub fn has_state(&self) -> bool {
        self.system.has_dynamic()
    }

    /// The lines' state for a restart file.
    pub fn save(&self, w: &mut fluidcraft_case::checkpoint::Writer) {
        if self.has_state() {
            w.object("mooring", &self.system);
        }
    }

    /// Continue from a restart file's lines (a file without them leaves the lines to start on
    /// their catenaries, which is said).
    pub fn load(&mut self, r: &mut fluidcraft_case::checkpoint::Reader) -> Result<Option<String>, fluidcraft_case::checkpoint::CheckpointError> {
        if !self.has_state() {
            return Ok(None);
        }
        if r.has("mooring/lines") {
            r.object("mooring", &mut self.system)?;
            Ok(None)
        } else {
            Ok(Some("the restart file has no state of the dynamic mooring lines: they start on their catenaries".into()))
        }
    }

    /// What the run's notes say about the lines at its end: each line's largest tension and its
    /// share of the breaking load, and when it went slack or was pulled straight.
    pub fn notes(&mut self) -> Vec<String> {
        let r = self.out.as_mut().map_or(Ok(()), |f| f.flush());
        let mut v: Vec<String> = self.lost(r).into_iter().collect();
        for (l, r) in self.system.lines.iter().zip(&self.record.lines) {
            if r.steps == 0 {
                continue;
            }
            let mut n = format!("mooring line \"{}\" ({}): largest tension {} at t = {:.4} s", l.name, l.kind.label(), force(r.max), r.max_at);
            if let Some(mbl) = l.mbl {
                n.push_str(&format!(", {:.0} % of its breaking load ({})", 100.0 * r.max / mbl, force(mbl)));
            }
            n.push_str(&format!("; mean {}", force(r.mean)));
            let pct = |k: usize| 100.0 * k as f64 / r.steps as f64;
            if let Some(t) = r.first_slack {
                n.push_str(&format!("; slack in {:.0} % of the time steps, first at t = {t:.4} s", pct(r.slack)));
                if r.reengaged > 0 {
                    n.push_str(&format!(", taking up its load again {} time{} (snap loads)", r.reengaged, if r.reengaged == 1 { "" } else { "s" }));
                }
            }
            if r.dynamic {
                n.push_str(&format!("; snap load: tension rose by up to {}/s at t = {:.4} s", force(r.max_rise), r.max_rise_at));
            }
            if let Some(t) = r.first_taut {
                n.push_str(&format!("; pulled straight in {:.0} % of the time steps, first at t = {t:.4} s", pct(r.taut)));
            }
            v.push(n);
        }
        v
    }
}

/// The run's moving bodies as `step_coupled` takes them: the free body, with its lines' loads
/// added at each trial motion when it has lines. `held` keeps the pairing for the step.
pub fn coupled<'a>(body: &'a mut Option<SixDof>, mooring: &'a mut Option<MooringRun>, held: &'a mut Option<Moored<'a>>) -> Vec<&'a mut dyn MotionModel> {
    match (body.as_mut(), mooring.as_mut()) {
        (Some(b), Some(m)) => vec![held.insert(Moored { body: b, mooring: &mut m.system }) as &mut dyn MotionModel],
        (Some(b), None) => vec![b as &mut dyn MotionModel],
        _ => vec![],
    }
}

/// What the advisor needs about the setup's mooring lines: each body's lines at the start (their
/// pretension and the shortest period of the body on them) in `physics` (with or without
/// waves). The latest run's record comes from [`add_run`].
pub fn advice_facts(setup: &Setup, physics: Option<&fluidcraft_case::setup::Continuum>) -> Vec<MooringFacts> {
    let mut out = vec![];
    for b in setup.bodies.iter().filter(|b| !b.mooring.is_empty()) {
        let Ok(Some(s)) = lines::summary(setup, b, None, 1) else { continue };
        let period = s.periods.iter().zip(["x", "y", "z"]).filter_map(|(p, a)| p.map(|p| (p, a.to_string()))).min_by(|a, b| a.0.total_cmp(&b.0));
        let lines = b
            .mooring
            .iter()
            .zip(&s.lines)
            .map(|(l, st)| MooringLineFacts {
                name: l.name.clone(),
                kind: l.kind.key().into(),
                mbl: l.mbl,
                pretension: st.pretension,
                dynamic: (l.kind == LineType::Dynamic).then(|| l.resolve_dynamic(&Sea::of(setup)).ok()).flatten().map(|r| fluidcraft_advisor::DynamicLineFacts {
                    segments: r.segments,
                    segment_length: r.segment_length(l.length),
                    mass_per_length: r.mass_per_length,
                    drag_normal: r.drag_normal,
                    drag_tangential: r.drag_tangential,
                    diameter: r.diameter,
                    wave_period: physics.and_then(|p| p.waves.as_ref()).map(|w| w.period()),
                    max_rise_rate: None,
                }),
                ..Default::default()
            })
            .collect();
        out.push(MooringFacts { body: b.name.clone(), physics: physics.map(|p| p.name.clone()), lines, period, waves: physics.is_some_and(|p| p.waves.is_some()), run: None });
    }
    out
}

/// Add the record of the run in `dir` to the facts of the body it moved.
pub fn add_run(facts: &mut [MooringFacts], setup: &Setup, dir: &Path) {
    let Some(r) = read(dir) else { return };
    // the run's lines are the moving body's: the one whose lines it recorded
    let Some(m) = facts.iter_mut().find(|m| m.lines.iter().any(|l| r.lines.iter().any(|x| x.name == l.name.replace(',', ";")))) else { return };
    m.run = Some(MooringRunFacts { steps: r.rows, max_dt: r.max_dt, gravity: Sea::of(setup).g() });
    for l in m.lines.iter_mut() {
        if let Some(x) = r.lines.iter().find(|x| x.name == l.name.replace(',', ";")).filter(|x| x.steps > 0) {
            l.max_tension = Some(x.max);
            l.mean_tension = Some(x.mean);
            l.steps = x.steps;
            l.slack_steps = x.slack;
            l.taut_steps = x.taut;
            l.reengaged = x.reengaged;
            l.fairlead_acceleration = Some(x.max_acceleration);
            if let Some(d) = l.dynamic.as_mut() {
                d.max_rise_rate = x.dynamic.then_some(x.max_rise);
            }
        }
    }
}

/// `body.mooring_curve`'s parameters.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CurveParams {
    /// The body.
    pub body: String,
    /// The largest offset of the curves, m. Default: a tenth of the lines' mean depth (for
    /// catenaries) or length (springs and taut lines), rounded down to 1, 2 or 5 times a power
    /// of ten.
    #[serde(default)]
    pub max_offset: Option<f64>,
    /// Points on each side of the start position (default 5, at most 50).
    #[serde(default)]
    pub points: Option<usize>,
}

pub fn commands() -> Vec<CommandSpec> {
    vec![cmd(
        "body.mooring_curve",
        true,
        "A body's mooring without a run: each line's tension at the start (pretension), the static offset–tension curves (the lines' restoring force and moment, and each line's tension, as the body is moved along x, y and up from where it starts), the mooring's stiffness matrix and the periods of the body's mass on its lines alone. Lines are added with body.mooring_add.",
        curve,
    )]
}

fn curve(s: &mut Session, p: CurveParams) -> Result<Output, ApiError> {
    let b = s.case.setup.bodies.by_name(&p.body).ok_or_else(|| bad(format!("no body named \"{}\"", p.body)))?;
    let sum = lines::summary(&s.case.setup, b, p.max_offset, p.points.unwrap_or(5))
        .map_err(bad)?
        .ok_or_else(|| bad(format!("body \"{}\" has no mooring lines: add one with body.mooring_add", p.body)))?;
    let kinds: Vec<&str> = b.mooring.iter().map(|l| l.kind.label()).collect();
    let catenaries = b.mooring.iter().any(|l| l.kind == LineType::Catenary);
    Ok(json!({
        "summary": sum,
        "kinds": kinds,
        "note": if catenaries { "Quasi-static: each catenary takes the shape of a line at rest at every offset; the periods leave out added mass and the water plane's stiffness, which sets the heave period of a floating body." } else { "The periods leave out added mass and the water plane's stiffness, which sets the heave period of a floating body." },
    })
    .into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::mooring::MooringLine;
    use fluidcraft_motion::Mat3;

    #[test]
    fn a_run_records_its_lines_and_the_advisor_reads_them() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-mooring-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut setup = Setup::default();
        setup.bodies.add(fluidcraft_case::setup::Body {
            name: "Buoy".into(),
            surfaces: vec![],
            mass: 1000.0,
            cg: [0.0, 0.0, 0.0],
            inertia: [1e3, 1e3, 1e3],
            motion: fluidcraft_case::setup::BodyMotion::Free { dofs: [true; 6] },
            initial_velocity: [0.0; 3],
            launch: None,
            mooring: Default::default(),
            provenance: Default::default(),
        });
        // two ropes 10 m out on either side, 0.5 m short of reaching the body at its CG
        for (name, x) in [("Rope, aft", -10.0), ("Rope fore", 10.0)] {
            let mut rope = MooringLine::spring(name, [x, 0.0, 0.0], [0.0, 0.0, 0.0], 9.5, 4.0e4);
            rope.tension_only = true;
            rope.mbl = Some(1.0e5);
            fluidcraft_case::mooring::add(&mut setup, "Buoy", rope).unwrap();
        }
        let mut run = MooringRun::new(&setup, Some("Buoy"), Some(&dir)).unwrap().unwrap();
        // in vacuum, let go 0.8 m forward: the fore rope is slack until the body swings back
        // past 0.5 m, and each rope goes slack and takes up its load again as it swings
        let start = Kinematics { pos: fluidcraft_motion::v3(0.8, 0.0, 0.0), ..Default::default() };
        let mut body = SixDof::new(1000.0, Mat3::diag(fluidcraft_motion::v3(1e3, 1e3, 1e3)), start).with_gravity(Vec3::ZERO);
        let note = run.start(&mut body, false);
        assert!(note.contains("2 mooring lines") && note.contains("Rope, aft 52.00 kN") && note.contains("Rope fore 0.0 N"), "{note}");
        let both = 2.0 * std::f64::consts::PI * (1000.0f64 / 8.0e4).sqrt();
        let dt = both / 100.0;
        for _ in 0..300 {
            let mut held = None;
            let (mut b, mut m) = (Some(body), Some(run));
            for x in coupled(&mut b, &mut m, &mut held) {
                x.predict(dt);
                for _ in 0..2 {
                    x.correct(&fluidcraft_motion::NO_LOADS);
                }
                x.commit();
            }
            (body, run) = (b.unwrap(), m.unwrap());
            assert!(run.record(body.time(), &body.committed()).is_empty());
        }
        let notes = run.notes();
        assert!(notes[0].starts_with("mooring line \"Rope, aft\" (spring): largest tension 5"), "{notes:?}");
        assert!(notes.iter().all(|n| n.contains("% of its breaking load (100.00 kN)") && n.contains("snap loads")), "{notes:?}");
        drop(run);
        // the record as the advisor reads it
        let r = read(&dir).unwrap();
        assert_eq!(r.rows, 301);
        assert_eq!(r.lines.iter().map(|l| l.name.as_str()).collect::<Vec<_>>(), ["Rope; aft", "Rope fore"]);
        assert!((r.max_dt - dt).abs() < 1e-9, "{}", r.max_dt);
        assert!(r.lines.iter().all(|l| l.slack > 0 && l.reengaged > 0 && l.max > 5.0e4), "{r:?}");
        let mut f = advice_facts(&setup, None);
        add_run(&mut f, &setup, &dir);
        let l = &f[0].lines[0];
        assert_eq!(l.steps, 301);
        assert!(l.reengaged > 0 && l.fairlead_acceleration.unwrap() > 50.0, "{l:?}");
        // without a run: both ropes 0.5 m stretched at the drawn CG, 20 kN each, and the period
        // on both ropes along x, 2π √(m / 2k)
        assert!(f[0].lines.iter().all(|l| (l.pretension - 2.0e4).abs() < 1e-6), "{:?}", f[0].lines);
        let (t, axis) = f[0].period.clone().unwrap();
        assert!((t / both - 1.0).abs() < 1e-6 && axis == "x", "{t} {axis}");
        // a record that cannot be written (a file open for reading only) is told once, and the lines go on
        let mut run = MooringRun::new(&setup, Some("Buoy"), Some(&dir)).unwrap().unwrap();
        run.out = Some(std::io::BufWriter::with_capacity(0, std::fs::File::open(dir.join(FILE)).unwrap()));
        let said = run.record(0.1, &Kinematics::default());
        assert!(said.len() == 1 && said[0].starts_with("writing the record of the mooring lines"), "{said:?}");
        assert!(run.record(0.2, &Kinematics::default()).is_empty());
        assert_eq!(run.record.lines[0].steps, 2);
        std::fs::remove_dir_all(&dir).ok();
    }
}
