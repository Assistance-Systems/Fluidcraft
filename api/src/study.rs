// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs a parameter study: every variant of the design table in turn, on a copy of the case,
//! in the background. The session's own case is never changed. Each variant's goals are the
//! window means of the case's reports (the same numbers the HTML report quotes), read back from
//! the variant's run folder so a study, a report and `results.get` share one source.

use crate::commands::execute;
use crate::guard::lock;
use crate::report::StoredRun;
use crate::run::RunState;
use crate::session::{Part, Session};
use fluidcraft::case::Case;
use fluidcraft_report::goals::{ConvergenceRule, GoalStats};
use fluidcraft_report::study::{design, Design, Outcome, Parameter, Variant, Worst};
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

/// Settings a study may vary: the numeric inputs of `case.set`. A study can also vary any value
/// of a part, named `Part/value` as parts.list gives it (`Ball/radius`, `Wing/rotate.y`,
/// `Wing/param.span`).
pub const KEYS: [(&str, &str, &str); 6] = [
    ("speed", "Inlet speed", "m/s"),
    ("nu", "Kinematic viscosity", "m²/s"),
    ("rho", "Density", "kg/m³"),
    ("scale", "Scale from STL to metres", ""),
    ("cells", "Cells across the part", ""),
    ("flow_throughs", "Flow-throughs", ""),
];

/// What the study is.
#[derive(Clone, Debug, Serialize)]
pub struct StudySpec {
    pub name: String,
    pub parameters: Vec<Parameter>,
    pub design: Design,
    pub senses: BTreeMap<String, Worst>,
}

/// Where a study is.
#[derive(Clone, Debug, Serialize)]
pub struct StudyProgress {
    pub spec: StudySpec,
    pub variants: Vec<Variant>,
    pub outcomes: Vec<Outcome>,
    /// "running", "finished" or "stopped".
    pub state: String,
    /// Index of the variant being run.
    pub current: Option<usize>,
    pub elapsed_s: f64,
    /// Goal → unit.
    pub units: BTreeMap<String, String>,
    #[serde(skip)]
    pub seq: u64,
}

type Shared = Arc<(Mutex<StudyProgress>, Condvar)>;

pub struct StudyHandle {
    shared: Shared,
    stop: Arc<AtomicBool>,
}

/// Check the parameters against `case` and fill in labels and units: the known keys, and part
/// values (`Part/value`), every value of which the part must be able to take.
pub fn check(params: &mut [Parameter], case: &Case) -> Result<(), String> {
    for p in params.iter_mut() {
        if p.key.contains('/') {
            let (_, var) = fluidcraft::parts::split_target(&p.key)?;
            if case.tunnel.parts.is_empty() {
                return Err(format!("`{}`: the case has no parts, so no part value can vary (parts.add makes its geometry from parts)", p.key));
            }
            let mut parts = case.tunnel.parts.clone();
            for v in p.values.expand().map_err(|e| format!("{}: {e}", p.key))? {
                fluidcraft::parts::set(&mut parts, &p.key, &v.to_string()).map_err(|e| format!("{} = {v}: {e}", p.key))?;
            }
            if p.label.is_empty() {
                p.label = p.key.clone();
            }
            if p.unit.is_empty() {
                p.unit = fluidcraft::parts::unit(var).to_string();
            }
            continue;
        }
        if p.key == "scale" && !case.tunnel.parts.is_empty() {
            return Err("`scale` is the unit of an STL part; a case made of parts varies a part's scale as Part/scale (parts.list)".into());
        }
        let Some((_, label, unit)) = KEYS.iter().find(|k| k.0 == p.key) else {
            let keys: Vec<&str> = KEYS.iter().map(|k| k.0).collect();
            return Err(format!("`{}` cannot be varied in a study; use one of {}, or a part's value as Part/value (parts.list)", p.key, keys.join(", ")));
        };
        if p.label.is_empty() {
            p.label = label.to_string();
        }
        if p.unit.is_empty() {
            p.unit = unit.to_string();
        }
        if p.key == "cells" {
            if let Some(v) = p.values.expand()?.iter().find(|v| v.fract() != 0.0) {
                return Err(format!("cells must be whole numbers, got {v}"));
            }
        }
    }
    Ok(())
}

/// A session holding a copy of `base`'s case and part with the variant's settings applied.
/// Part values change the case's parts, but the variant's geometry is not made from them: the
/// base's part size stands in (what a plan needs; the grid follows the part's size only
/// through `cells`), and the surface names a part's file gave last stand in for the variant's
/// ([`fluidcraft::parts::planning`]). The study makes each variant's geometry when it runs it.
pub fn variant_session(base: &Session, params: &[Parameter], v: &Variant) -> Result<Session, String> {
    variant(&base.case, base.case_path.as_ref(), base.part.as_ref(), params, v, false)
}

/// The case, its file and its part a study's variants start from.
type Base = (Case, Option<PathBuf>, Option<Part>);

/// A session for one variant. With `make_parts`, a variant that changes part values gets its
/// geometry made from them (a parametric part is rebuilt by SolidCraft).
fn variant(case: &Case, case_path: Option<&PathBuf>, part: Option<&Part>, params: &[Parameter], v: &Variant, make_parts: bool) -> Result<Session, String> {
    let make = || -> Result<Session, String> {
        let mut s = Session::default();
        s.case = case.clone();
        s.case_path = case_path.cloned();
        s.part = part.cloned();
        let mut settings = serde_json::Map::new();
        let mut parts = false;
        for (k, val) in v.settings(params) {
            if k.contains('/') {
                // a plain decimal (`5e-6` would read as the unit "e-6"), as the check wrote it
                let text = match &val {
                    serde_json::Value::Number(n) => n.as_f64().map_or_else(|| n.to_string(), |x| x.to_string()),
                    other => other.to_string(),
                };
                fluidcraft::parts::set(&mut s.case.tunnel.parts, &k, &text)?;
                parts = true;
            } else {
                settings.insert(k, val);
            }
        }
        // the geometry first: the automatic choices case.set refreshes follow the part's size
        if parts && make_parts {
            s.remake_part()?;
        }
        execute(&mut s, "case.set", serde_json::Value::Object(settings)).map_err(|e| e.message)?;
        Ok(s)
    };
    // a plan makes no part: a SolidCraft design rebuilt for each variant's values would take
    // seconds at every change of the plan (Studio plans at every edit of the study's table)
    if make_parts {
        make()
    } else {
        fluidcraft::parts::planning(make)
    }
}

/// Lay out the variants of a study of `case`.
pub fn plan(params: &mut [Parameter], d: Design, case: &Case) -> Result<Vec<Variant>, String> {
    check(params, case)?;
    design(params, d)
}

impl StudyHandle {
    /// Start running the study on copies of `base`'s case.
    pub fn start(base: &Session, spec: StudySpec, variants: Vec<Variant>) -> StudyHandle {
        let units: BTreeMap<String, String> = base.case.reports.iter().map(|r| (r.name.clone(), r.unit().to_string())).collect();
        let progress = StudyProgress { spec: spec.clone(), variants: variants.clone(), outcomes: vec![], state: "running".into(), current: None, elapsed_s: 0.0, units, seq: 0 };
        let shared: Shared = Arc::new((Mutex::new(progress), Condvar::new()));
        let stop = Arc::new(AtomicBool::new(false));
        // each variant's session is made when its turn comes, on the study's thread: a part
        // value may need SolidCraft to rebuild a design
        let from: Base = (base.case.clone(), base.case_path.clone(), base.part.clone());
        let params = spec.parameters.clone();
        let (sh, st) = (shared.clone(), stop.clone());
        std::thread::spawn(move || run_all(from, params, variants, sh, st));
        StudyHandle { shared, stop }
    }

    pub fn progress<T>(&self, f: impl FnOnce(&StudyProgress) -> T) -> T {
        f(&lock(&self.shared.0))
    }

    pub fn running(&self) -> bool {
        self.progress(|p| p.state == "running")
    }

    pub fn stop(&self) {
        self.stop.store(true, Ordering::SeqCst);
    }

    /// Wait up to `t` for the next variant to finish (or the study to end).
    pub fn wait_change(&self, t: Duration) {
        let (m, cv) = &*self.shared;
        let g = lock(m);
        let seq = g.seq;
        let _ = cv.wait_timeout_while(g, t, |p| p.seq == seq && p.state == "running");
    }
}

fn update(sh: &Shared, f: impl FnOnce(&mut StudyProgress)) {
    let (m, cv) = &**sh;
    let mut g = lock(m);
    f(&mut g);
    g.seq += 1;
    cv.notify_all();
}

fn run_all(from: Base, params: Vec<Parameter>, variants: Vec<Variant>, sh: Shared, stop: Arc<AtomicBool>) {
    let t0 = Instant::now();
    for (i, v) in variants.iter().enumerate() {
        if stop.load(Ordering::SeqCst) {
            break;
        }
        update(&sh, |p| {
            p.current = Some(i);
            p.elapsed_s = t0.elapsed().as_secs_f64();
        });
        // a variant that fails, also by a fault of the program, leaves the others to run
        let out = crate::guard::attempt(|| variant(&from.0, from.1.as_ref(), from.2.as_ref(), &params, v, true).map(|mut s| run_one(&mut s, &v.id, &stop)));
        let out = out.unwrap_or_else(|e| Outcome { id: v.id.clone(), state: "failed".into(), goals: BTreeMap::new(), error: Some(e), run: None });
        update(&sh, |p| {
            p.outcomes.push(out);
            p.elapsed_s = t0.elapsed().as_secs_f64();
        });
    }
    update(&sh, |p| {
        p.current = None;
        p.state = if stop.load(Ordering::SeqCst) { "stopped".into() } else { "finished".into() };
        p.elapsed_s = t0.elapsed().as_secs_f64();
    });
}

fn run_one(s: &mut Session, id: &str, stop: &AtomicBool) -> Outcome {
    if let Err(e) = s.start_run() {
        return Outcome { id: id.into(), state: "failed".into(), goals: BTreeMap::new(), error: Some(e), run: None };
    }
    let r = s.run.as_ref().unwrap();
    let w = r.watch();
    while r.progress(|p| p.state.active()) {
        if stop.load(Ordering::SeqCst) {
            r.request(crate::run::RunRequest::Stop);
        }
        w.wait_end(Duration::from_millis(500));
    }
    let (state, error) = r.progress(|p| {
        let state = match p.state {
            RunState::Finished => "finished",
            RunState::Stopped => "stopped",
            _ => "failed",
        };
        (state, p.error.clone())
    });
    // Goals come from the run folder (one source with reports and results.get); a session
    // that records nothing falls back to the samples in memory.
    if let Some(st) = s.run_dir.as_deref().and_then(|d| StoredRun::load(d).ok()) {
        return Outcome { id: id.into(), state: state.into(), goals: st.goal_means(), error, run: Some(st.manifest.run) };
    }
    let goals = r.progress(|p| {
        let mut goals = BTreeMap::new();
        if let Some(ctx) = p.ctx {
            let t: Vec<f64> = p.samples.iter().map(|x| x.time).collect();
            let reports = s.case.reports_with_parameters();
            let series = fluidcraft::reports::Series::new(&reports, &p.samples, &ctx);
            for rep in s.case.reports.iter() {
                // (by name: `reports` also has one for each surface of a report split by surface)
                let Some(y) = series.of(&rep.name) else { continue };
                if let Some(m) = GoalStats::of(&t, &y, ConvergenceRule::default()).mean {
                    goals.insert(rep.name.clone(), m);
                }
            }
        }
        goals
    });
    Outcome { id: id.into(), state: state.into(), goals, error, run: None }
}

/// Grid uncertainty of every goal from a study that varies `cells` (the lattice resolution)
/// and nothing else. The representative cell size of a variant is 1/cells; LBM is second
/// order in space and time together, so the formal order is 2.
pub fn grid_uncertainty(p: &StudyProgress) -> Result<Vec<fluidcraft_report::uncertainty::Estimate>, String> {
    let params = &p.spec.parameters;
    let ci = params.iter().position(|x| x.key == "cells").ok_or("the study does not vary `cells`: run one with three or more grid resolutions")?;
    let others_fixed = (0..params.len()).filter(|&i| i != ci).all(|i| p.variants.iter().all(|v| v.values[i] == p.variants[0].values[i]));
    if !others_fixed {
        return Err("the study varies more than `cells`; an uncertainty estimate needs a grid family with everything else fixed".into());
    }
    let done: Vec<(f64, &Outcome)> = p.variants.iter().filter_map(|v| p.outcomes.iter().find(|o| o.id == v.id && o.state == "finished").map(|o| (1.0 / v.values[ci], o))).collect();
    if done.len() < 3 {
        return Err(format!("{} finished grids; three are needed", done.len()));
    }
    let mut names: Vec<&String> = done.iter().flat_map(|(_, o)| o.goals.keys()).collect();
    names.sort();
    names.dedup();
    Ok(names
        .into_iter()
        .map(|g| {
            let pts: Vec<(f64, f64)> = done.iter().filter_map(|(h, o)| o.goals.get(g).map(|v| (*h, *v))).collect();
            fluidcraft_report::uncertainty::estimate(g, p.units.get(g).map_or("", |u| u.as_str()), &pts, None, 2.0)
        })
        .collect())
}
