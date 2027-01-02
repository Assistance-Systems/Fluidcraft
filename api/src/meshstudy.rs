// SPDX-License-Identifier: AGPL-3.0-or-later
//! How far the mesh decides a run's answer, from the runs its case has anyway.
//!
//! A Draft, a Standard and a Final of one set-up differ in nothing but how fine the cells are, and
//! that is a grid study: the numerical uncertainty of the answer follows from how far it moved from
//! one to the next ([`fluidcraft_report::uncertainty`]). Two of them give a first idea, in whatever
//! order they were made. So nobody has to set a study up to learn how far to trust a number; running
//! at another fidelity is enough.

use crate::changes::Bears;
use crate::report_table::{at_a_glance, number, Row, Trend};
use crate::runs::{self, CaseRun};
use crate::session::Session;
use fluidcraft::case::{values_in, Case};
use fluidcraft::preflight::{level_of, own_surface_size, Level};
use fluidcraft::reports::gives_temperatures;
use fluidcraft_case::results::{self, RunManifest};
use fluidcraft_report::model::Light;
use fluidcraft_report::uncertainty::{estimate, Estimate};
use serde::Serialize;
use std::sync::Arc;

/// The cells of the next grid of a study are at most this share as many: 1.2 times as large, so that
/// what differs between them is more than what each run still moves by.
const COARSER: f64 = 1.0 / (1.2 * 1.2 * 1.2);

/// The order the solvers' schemes should have: second, in space and in time.
const ORDER: f64 = 2.0;

/// A run of a mesh study.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Grid {
    pub run: u32,
    /// "Draft", "Standard" or "Final"; none with cells of the user's own.
    pub fidelity: Option<&'static str>,
    pub cells: f64,
}

/// The run with the finest cells of a mesh study, where that is not the one it is asked of.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Finest {
    pub run: u32,
    /// What its main report gave: "331.5 Pa".
    pub gave: String,
}

/// What the runs of a case that differ only in how fine their cells are say of its answer.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct MeshStudy {
    /// Two or three, the coarsest first.
    pub grids: Vec<Grid>,
    /// For each report of the answer, how far a finer mesh may still move it; the main one first.
    pub estimates: Vec<Estimate>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub finest: Option<Finest>,
    /// [`MeshStudy::words`].
    pub in_words: String,
}

impl MeshStudy {
    /// The study of `run` with those of `others`, the finest first, that solve the same on clearly
    /// more cells or fewer; none when there is none of them, or no value to compare.
    fn of(run: &CaseRun, others: &[Arc<CaseRun>]) -> Option<MeshStudy> {
        let answer = run.answer()?;
        let coarser = |a: &CaseRun, b: &CaseRun| a.cells().zip(b.cells()).is_some_and(|(x, y)| x <= COARSER * y);
        let others = || others.iter().map(Arc::as_ref);
        let mut grids: Vec<&CaseRun> = vec![];
        for r in others().filter(|r| coarser(run, r)).chain([run]).chain(others().filter(|r| coarser(r, run))) {
            // the newest of those as fine as each other
            if grids.len() < 3 && grids.last().is_none_or(|g| coarser(r, g)) {
                grids.push(r);
            }
        }
        if grids.len() < 2 {
            return None;
        }
        let finest = Some(grids[0]).filter(|r| r.folder != run.folder);
        // cells of a 2D mesh lie side by side in two directions
        let directions = if run.case.two_d().is_some() { 2.0 } else { 3.0 };
        let size = |r: &CaseRun| r.cells().map_or(f64::NAN, |n| (1.0 / n).powf(1.0 / directions));
        let mut estimates = vec![];
        for f in &answer.values {
            // (a value that was still on its way says nothing of the mesh)
            let row = |r: &CaseRun| r.rows.iter().find(|x| x.name == f.report && x.trend != Some(Trend::Changing)).cloned();
            let of: Option<Vec<(f64, Row)>> = grids.iter().map(|r| Some((size(r), row(r)?))).collect();
            let Some(of) = of else { continue };
            let Some(points) = of.iter().map(|(h, r)| Some((*h, runs::value(r)?))).collect::<Option<Vec<_>>>() else { continue };
            let unit = of[0].1.unit.clone();
            let mut e = estimate(&f.report, &unit, &points, None, ORDER);
            if finest.is_some() {
                let Some(own) = row(run).and_then(|r| runs::value(&r)) else { continue };
                e = e.of_a_coarser(own);
            }
            estimates.push(judged(&run.case, e));
        }
        let main = estimates.first().map(|e| e.goal.clone());
        let finest = finest.and_then(|r| Some(Finest { run: r.run, gave: at_a_glance(r.rows.iter().find(|x| Some(&x.name) == main.as_ref())?)? }));
        let grids: Vec<Grid> = grids.iter().rev().map(|r| Grid { run: r.run, fidelity: level_of(&r.case).map(Level::label), cells: r.cells().unwrap_or_default() }).collect();
        let mut m = MeshStudy { grids, estimates, finest, in_words: String::new() };
        m.in_words = m.words()?;
        Some(m)
    }

    /// The estimates for a report's page, each saying which runs it is from.
    pub fn for_a_report(self) -> Vec<Estimate> {
        let runs: Vec<String> = self.grids.iter().map(|g| g.fidelity.map_or_else(|| g.run.to_string(), |f| format!("{} ({f})", g.run))).collect();
        let from = and(&runs);
        self.estimates.into_iter().map(|e| Estimate { rule: format!("{}. From runs {from}", e.rule), ..e }).collect()
    }

    /// The estimate of the main report.
    pub fn main(&self) -> Option<&Estimate> {
        self.estimates.first()
    }

    /// Whether it gives the numerical uncertainty of the answer: three grids, and a main report that a
    /// finer mesh can move by 15 % at most. Two grids cannot show that the answer comes to rest, and
    /// a number known no closer is no result to hand over.
    pub fn verifies(&self) -> bool {
        self.grids.len() >= 3 && self.main().is_some_and(|e| e.light != Light::Red)
    }

    /// "Draft and Standard", "Draft, Standard and Final", "runs 3, 5 and 8".
    fn grids_in_words(&self) -> String {
        let levels: Option<Vec<String>> = self.grids.iter().map(|g| g.fidelity.map(str::to_string)).collect();
        match levels {
            Some(l) => and(&l),
            None => format!("runs {}", and(&self.grids.iter().map(|g| g.run.to_string()).collect::<Vec<_>>())),
        }
    }

    /// How far a finer mesh may still move the main number, for someone who does not know what a
    /// grid study is; none without an estimate.
    fn words(&self) -> Option<String> {
        let e = self.main()?;
        let from = self.grids_in_words();
        let finest = self.finest.as_ref().map(|f| format!(" Run {}, with finer cells, gave {}.", f.run, f.gave)).unwrap_or_default();
        let by = match move_of(e) {
            Some(by) if self.grids.len() < 3 => format!("A finer mesh may still move it by about {by}: a first idea, from {from}."),
            Some(by) if e.u == Some(0.0) => format!("A finer mesh moves it by {by}, from {from}."),
            Some(by) => format!("A finer mesh may still move it by about {by}, from {from}."),
            None => format!("{from} do not come closer to each other yet, so how far the mesh decides it cannot be told."),
        };
        Some(by + &finest)
    }
}

/// Estimate `e` of a report of `case`; that of a temperature is judged by how far it has come from the
/// one the flow starts at, since a share of a temperature says nothing.
pub(crate) fn judged(case: &Case, e: Estimate) -> Estimate {
    let warm = case.reports.by_name(&e.goal).filter(|r| gives_temperatures(&case.reports.0, r));
    match warm.and_then(|r| Some(values_in(&case.reports, r, &e.unit).of(case.start_temperature()?))) {
        Some(start) => {
            let come = e.value - start;
            e.relative_to(come)
        }
        None => e,
    }
}

/// "a, b and c".
pub fn and(list: &[String]) -> String {
    match list {
        [init @ .., last] if !init.is_empty() => format!("{} and {last}", init.join(", ")),
        _ => list.concat(),
    }
}

/// How far a finer mesh may move a value: "12 %", for a temperature "3.1 K"; none when that is not
/// known.
pub fn move_of(e: &Estimate) -> Option<String> {
    let u = e.u?;
    Some(match (e.unit.as_str(), e.u_rel) {
        (unit @ ("K" | "°C" | "°F"), _) => fluidcraft_advisor::degrees(u, unit),
        // about zero a share says nothing
        (_, Some(share)) if share < 1.0 => match 100.0 * share {
            p if p < 0.1 => "less than 0.1 %".into(),
            p if p < 9.95 => format!("{p:.1} %"),
            p => format!("{p:.0} %"),
        },
        (unit, _) => format!("{}{}", number(u), if unit.is_empty() { String::new() } else { format!(" {unit}") }),
    })
}

/// Whether `other` solves what `r` does on other cells: only how fine they are differs, and with it how
/// long the run was. Where somebody gave both one size of cells on the walls, only the cells far from them
/// differ, and that says little of the mesh.
fn same_but_the_cells(r: &CaseRun, other: &CaseRun, names: &[&str]) -> bool {
    let walls = own_surface_size(&r.case);
    (walls.is_none() || walls != own_surface_size(&other.case)) && r.changed_since(other, names).iter().all(|c| matches!(c.bears, Bears::Cells | Bears::Length))
}

/// What the runs of the case say of how far the mesh decides the answer of `run`, one of them; none
/// when no other of them differs only in how fine its cells are.
pub fn of_run(s: &Session, run: &CaseRun) -> Option<MeshStudy> {
    let cells = run.cells().filter(|_| run.counts())?;
    let names: Vec<String> = run.answer()?.values.into_iter().map(|f| f.report).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    // what a run says when it starts rules most of them out, without reading its values
    let other_cells = |n: f64| n <= COARSER * cells || cells <= COARSER * n;
    let could = |m: &RunManifest| runs::cells_said(&m.summary).is_some_and(other_cells) && m.shape.as_ref().zip(run.manifest.shape.as_ref()).is_none_or(|(a, b)| a == b);
    let mut others: Vec<Arc<CaseRun>> = vec![];
    for (n, dir) in s.runs_of_case().iter().rev().filter(|r| r.1 != run.folder) {
        if !results::read_manifest(dir).is_ok_and(|m| could(&m)) {
            continue;
        }
        let Ok(r) = runs::stored(s, *n, dir) else { continue };
        if r.counts() && same_but_the_cells(run, &r, &names) {
            others.push(r);
        }
    }
    // the finest first; of those as fine as each other the newest
    others.sort_by(|a, b| b.cells().partial_cmp(&a.cells()).unwrap_or(std::cmp::Ordering::Equal));
    MeshStudy::of(run, &others)
}

/// [`of_run`] for the run whose answer the case shows ([`runs::shown`]).
pub fn of_shown(s: &Session) -> Option<MeshStudy> {
    of_run(s, &*runs::shown(s)?)
}

impl Session {
    /// The mesh study of the run whose answer the case shows ([`runs::shown`]) once it has ended, kept
    /// until something changes: Studio asks for the advisor's facts in every frame.
    pub(crate) fn own_mesh_study(&self) -> Option<Arc<MeshStudy>> {
        let key = self.shown_key()?;
        if let Some((_, m)) = self.runs_read.lock().ok()?.study.as_ref().filter(|(k, _)| *k == key) {
            return m.clone();
        }
        let m = runs::shown(self).and_then(|r| of_run(self, &r)).map(Arc::new);
        self.runs_read.lock().ok()?.study = Some((key, m.clone()));
        m
    }
}

/// The fidelities that the case has not run at yet with its set-up as it is now, and that a study of
/// its answer lacks: none for a mesh that has no fidelity.
pub fn left(s: &Session, study: Option<&MeshStudy>) -> Vec<&'static str> {
    let Some(now) = level_of(&s.case) else { return vec![] };
    let ran = |l: Level| l == now || study.is_some_and(|m| m.grids.iter().any(|g| g.fidelity == Some(l.label())));
    if study.is_some_and(|m| m.grids.len() >= 3) {
        return vec![];
    }
    Level::ALL.into_iter().filter(|l| !ran(*l)).map(Level::label).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{execute, Session};
    use fluidcraft::case::Case;
    use serde_json::json;

    /// A wind tunnel at `level`.
    fn case(level: &str) -> Case {
        let mut s = Session::default();
        execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 20.0, "fluid": "Air"}})).unwrap();
        execute(&mut s, "case.level", json!({ "level": level })).unwrap();
        s.case.clone()
    }

    /// Run `n` of the case at `level`, on that many cells, with this drag coefficient at its end.
    fn run(n: u32, level: &str, cells: usize, drag: f64) -> Arc<CaseRun> {
        let case = case(level);
        let none = crate::report_table::rows(&case.reports, &[], None, "", case.solver.method.run_kind());
        let rows = none
            .into_iter()
            .map(|r| if r.name == "Drag coefficient" { Row { latest: Some(drag), step: Some(400), trend: Some(Trend::Settled), source: format!("run {n}"), ..r } } else { r })
            .collect();
        let summary = format!("finite volumes; {cells} cells; steady");
        let manifest = RunManifest { state: "finished".into(), finished_ms: Some(1), summary, ..RunManifest::new(n, "fv_rans") };
        Arc::new(CaseRun { run: n, folder: format!("runs/{n:03}").into(), manifest, case, rows })
    }

    #[test]
    fn the_runs_at_three_fidelities_are_a_mesh_study() {
        let (draft, standard, last) = (run(1, "draft", 40_000, 0.420), run(2, "standard", 300_000, 0.360), run(4, "final", 2_300_000, 0.345));
        // alone a run says nothing of its mesh
        assert_eq!(MeshStudy::of(&standard, &[]), None);
        // two give a first idea: three times the difference over r² - 1, with cells about half the size
        let m = MeshStudy::of(&standard, std::slice::from_ref(&draft)).unwrap();
        assert_eq!(m.grids.iter().map(|g| (g.run, g.fidelity)).collect::<Vec<_>>(), [(1, Some("Draft")), (2, Some("Standard"))]);
        let r = (300_000f64 / 40_000.0).cbrt();
        assert!((m.main().unwrap().u.unwrap() - 3.0 * 0.06 / (r * r - 1.0)).abs() < 1e-9, "{m:?}");
        assert_eq!(m.in_words, "A finer mesh may still move it by about 18 %: a first idea, from Draft and Standard.");
        assert!(!m.verifies());
        // three show the order at which it comes to rest
        let m = MeshStudy::of(&last, &[standard.clone(), draft.clone()]).unwrap();
        let e = m.main().unwrap();
        assert!(e.order.unwrap() > 1.5 && e.extrapolated.unwrap() < 0.345 && e.value == 0.345, "{e:?}");
        assert_eq!(m.in_words, "A finer mesh may still move it by about 1.8 %, from Draft, Standard and Final.");
        assert!(m.verifies());
        assert!(m.clone().for_a_report()[0].rule.ends_with(". From runs 1 (Draft), 2 (Standard) and 4 (Final)"), "{m:?}");
        // moving more the finer it gets, it comes to no rest
        let far = run(5, "final", 2_300_000, 0.200);
        let m = MeshStudy::of(&far, &[standard, draft]).unwrap();
        assert_eq!(m.in_words, "Draft, Standard and Final do not come closer to each other yet, so how far the mesh decides it cannot be told.");
        assert!(!m.verifies() && move_of(m.main().unwrap()).is_none());
    }

    /// Whoever starts with Final and then runs at Draft and Standard has the same three runs as one who
    /// went the other way: the box is told of the last run, and what the finest one gave.
    #[test]
    fn a_finer_run_made_before_counts_too() {
        let (last, draft, standard) = (run(1, "final", 2_300_000, 0.345), run(2, "draft", 40_000, 0.420), run(3, "standard", 300_000, 0.360));
        let m = MeshStudy::of(&draft, std::slice::from_ref(&last)).unwrap();
        assert_eq!(m.grids.iter().map(|g| (g.run, g.fidelity)).collect::<Vec<_>>(), [(2, Some("Draft")), (1, Some("Final"))]);
        // the finer cells have moved it by 0.075, and may move that one's by three times as much over r² - 1
        let r = (2_300_000f64 / 40_000.0).cbrt();
        let e = m.main().unwrap();
        assert!(e.value == 0.420 && (e.u.unwrap() - 0.075 * (1.0 + 3.0 / (r * r - 1.0))).abs() < 1e-9, "{e:?}");
        assert_eq!(m.in_words, "A finer mesh may still move it by about 22 %: a first idea, from Draft and Final. Run 1, with finer cells, gave 0.3450.");
        assert!(!m.verifies());

        let m = MeshStudy::of(&standard, &[last.clone(), draft.clone()]).unwrap();
        let best = MeshStudy::of(&last, &[standard, draft]).unwrap();
        let (own, finest) = (m.main().unwrap(), best.main().unwrap());
        assert!(own.value == 0.360 && (own.u.unwrap() - 0.015 - finest.u.unwrap()).abs() < 1e-9, "{own:?} {finest:?}");
        assert_eq!(m.in_words, "A finer mesh may still move it by about 5.9 %, from Draft, Standard and Final. Run 1, with finer cells, gave 0.3450.");
        assert!(m.verifies() && best.verifies() && best.finest.is_none());
        assert!(m.for_a_report()[0].rule.ends_with(", and |f − f₁| for a run on coarser cells than the finest. From runs 2 (Draft), 3 (Standard) and 1 (Final)"));
    }

    #[test]
    fn a_run_still_on_its_way_and_one_as_fine_are_no_other_mesh() {
        let (draft, standard) = (run(1, "draft", 40_000, 0.420), run(2, "standard", 300_000, 0.360));
        let mut moving = (*draft).clone();
        moving.rows.iter_mut().for_each(|r| r.trend = Some(Trend::Changing));
        assert_eq!(MeshStudy::of(&standard, &[Arc::new(moving)]), None);
        let as_fine = run(3, "standard", 280_000, 0.361);
        assert_eq!(MeshStudy::of(&standard, std::slice::from_ref(&as_fine)), None);
        let m = MeshStudy::of(&standard, &[as_fine, draft]).unwrap();
        assert_eq!(m.grids.iter().map(|g| g.run).collect::<Vec<_>>(), [1, 2]);
    }

    #[test]
    fn only_the_cells_may_differ() {
        let (draft, standard) = (run(1, "draft", 40_000, 0.420), run(2, "standard", 300_000, 0.360));
        assert!(same_but_the_cells(&standard, &draft, &["Drag coefficient"]));
        let mut faster = (*draft).clone();
        faster.case.set_free_stream_speed(25.0);
        faster.case.sync_setup();
        assert!(!same_but_the_cells(&standard, &faster, &["Drag coefficient"]));
        // another part under the same name
        let part = |r: &CaseRun, shape: &str| {
            let mut r = r.clone();
            r.manifest.shape = Some(shape.into());
            r
        };
        assert!(same_but_the_cells(&part(&standard, "a"), &part(&draft, "a"), &[]));
        assert!(!same_but_the_cells(&part(&standard, "a"), &part(&draft, "b"), &[]));
        // another version of FluidCraft, whose mesh and solver may be others
        let by = |r: &CaseRun, version: &str| {
            let mut r = r.clone();
            r.manifest.fluidcraft_version = version.into();
            r
        };
        assert!(same_but_the_cells(&by(&standard, "0.14.0"), &by(&draft, "0.14.0"), &[]));
        assert!(!same_but_the_cells(&by(&standard, "0.14.0"), &by(&draft, "0.13.0"), &[]));
        // the cells on the walls have the size that somebody gave them: only those far from them are others
        let walls = |r: &CaseRun, size: &str| {
            let mut s = Session::default();
            s.case = r.case.clone();
            let mesh = format!("meshes/{}", s.case.solver.mesh);
            execute(&mut s, "value.set", json!({"node": mesh, "field": "surface_size", "value": size})).unwrap();
            CaseRun { case: s.case.clone(), ..r.clone() }
        };
        assert!(!same_but_the_cells(&walls(&standard, "2 mm"), &walls(&draft, "2 mm"), &[]));
        assert!(same_but_the_cells(&walls(&standard, "5 %"), &walls(&draft, "5 %"), &[]));
    }

    #[test]
    fn how_far_a_value_may_move_reads_as_its_kind() {
        let of = |unit: &str, value: f64, u: f64, size: f64| {
            move_of(&Estimate { u: Some(u), ..estimate("X", unit, &[(1.0, value), (2.0, value)], None, 2.0) }.relative_to(size)).unwrap()
        };
        assert_eq!(of("", 0.3, 0.036, 0.3), "12 %");
        assert_eq!(of("N", 10.0, 0.123, 10.0), "1.2 %");
        assert_eq!(of("N", 10.0, 0.001, 10.0), "less than 0.1 %");
        assert_eq!(of("N", 0.001, 0.02, 0.001), "0.02000 N", "a share of a force about zero says nothing");
        assert_eq!((of("K", 350.0, 3.1, 20.0), of("°C", 76.9, 3.1, 20.0), of("°F", 170.3, 5.6, 36.0)), ("3.1 K".into(), "3.1 °C".into(), "5.6 °F".into()));
    }
}
