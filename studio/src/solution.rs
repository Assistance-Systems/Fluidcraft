//! Solution control as in STAR-CCM+, on the ribbon: Initialize, Run (which goes on with a
//! solution that exists), Step a few steps, Stop, and Start over from the initial conditions;
//! the Clear solution dialog; and the question what to do instead when Run is pressed for a run
//! that has met its stopping criterion. They are the commands `run.initialize`, `run.more`,
//! `run.step` and `run.clear` of the command layer, so they are journaled and an agent can do
//! the same.

use crate::quantity::{Num, Range, Typed};
use eframe::egui::{self, RichText};
use fluidcraft::case::RunKind;
use fluidcraft::preflight::Level;
use fluidcraft_case::units::Dim;
use serde_json::json;
use std::path::PathBuf;

/// What the user asked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Act {
    /// Set the solution up from the initial conditions without running it.
    Initialize,
    /// Go on with the solution when there is one that fits the case, else start a run.
    Run,
    /// Run the Step count of steps, whatever the stopping criteria say.
    Step,
    Stop,
    /// Clear the solution, then run from the initial conditions.
    StartOver,
}

impl Act {
    #[cfg(test)]
    pub const ALL: [Act; 5] = [Act::Initialize, Act::Run, Act::Step, Act::Stop, Act::StartOver];

    /// The command of the command layer this action runs (`goes_on`: a solution exists that fits
    /// the case, which Run goes on with), so it is journaled and an agent has it too.
    pub fn command(self, goes_on: bool) -> &'static str {
        match self {
            Act::Initialize => "run.initialize",
            Act::Run if goes_on => "run.more",
            Act::Run | Act::StartOver => "run.start",
            Act::Step => "run.step",
            Act::Stop => "run.stop",
        }
    }
}

impl Pick {
    /// The command behind the menu entry: the dialog's own (`run.clear`), the job list's, or the
    /// action's.
    #[cfg(test)]
    pub fn command(self, goes_on: bool) -> &'static str {
        match self {
            Pick::Act(a) => a.command(goes_on),
            Pick::Clear => "run.clear",
            Pick::Jobs => "job.list",
        }
    }
}

/// What the Solution menu asked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pick {
    Act(Act),
    /// Clear solution… (the dialog).
    Clear,
    /// Jobs… (runs in the background).
    Jobs,
}

/// The Solution menu, as in STAR-CCM+: Initialize, Run, Step, Stop, Start over, Clear
/// solution…, and Jobs…. `has_solution`: the latest run's solution is in memory (it can be
/// cleared).
pub fn menu(ui: &mut egui::Ui, st: &State, has_solution: bool) -> Option<Pick> {
    let can = !st.running && st.blocker.is_none();
    // Run's and Step's keys, as the keymap has them (⌘ on a Mac)
    let (run_keys, step_keys) = (crate::keys::text(ui.ctx(), crate::keys::Do::Run), crate::keys::text(ui.ctx(), crate::keys::Do::Step));
    let item = |ui: &mut egui::Ui, on: bool, label: &str, keys: &str, tip: &str| {
        ui.add_enabled(on, egui::Button::new(label).shortcut_text(keys)).on_hover_text(tip).on_disabled_hover_text(tip).clicked()
    };
    let mut pick = None;
    if item(ui, can && !st.goes_on(), "Initialize", "", &st.initialize_tip()) {
        pick = Some(Pick::Act(Act::Initialize));
    }
    if item(ui, can, "Run", &run_keys, &st.run_tip()) {
        pick = Some(Pick::Act(Act::Run));
    }
    if item(ui, can, &format!("Step ({} {})", st.step_size, st.words(st.step_size)), &step_keys, &st.step_tip()) {
        pick = Some(Pick::Act(Act::Step));
    }
    if item(ui, st.running, "Stop", "", "Stop the run after the step it is in; Run goes on from there") {
        pick = Some(Pick::Act(Act::Stop));
    }
    if item(ui, can && st.live, "Start over", "", "Clear the solution and run from the initial conditions: a new run, in a new result folder") {
        pick = Some(Pick::Act(Act::StartOver));
    }
    ui.separator();
    let tip = format!("Clear the solution of run {}: its flow in memory, or only the history its plots show. Its folder on disk stays.", st.run);
    if item(ui, !st.running && has_solution, "Clear solution…", "", &tip) {
        pick = Some(Pick::Clear);
    }
    ui.separator();
    if item(ui, true, "Jobs…", "", "Runs that go on in the background, also when Studio is closed") {
        pick = Some(Pick::Jobs);
    }
    pick
}

/// What a step of a run of this kind is, in words.
pub fn step_word(kind: RunKind) -> &'static str {
    match kind {
        RunKind::Steady => "iteration",
        RunKind::Transient => "time step",
        RunKind::Lattice => "step",
    }
}

/// Where the solution is that a run can go on from.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Kept {
    /// In memory, once a run has ended ([`State::live`]).
    #[default]
    InMemory,
    /// In the newest restart file of this run, in a case opened again: Run starts afresh there, and
    /// going on from the file makes a new run.
    OfRun(u32),
    /// In this restart file (Saved states…).
    InFile(PathBuf),
}

/// Where the case's solution stands, for the buttons' words and hover texts.
#[derive(Clone)]
pub struct State {
    pub running: bool,
    /// The latest run has ended with its solution in memory.
    pub live: bool,
    /// Why that solution no longer fits the case (the setup changed since its run started).
    pub outdated: Option<String>,
    /// The latest step of the solution.
    pub step: usize,
    /// What a step is: "iteration", "time step" or "step".
    pub what: &'static str,
    /// Why no run can start now (an error in the case, a missing part).
    pub blocker: Option<String>,
    /// The count Step runs.
    pub step_size: usize,
    /// The number of the run whose solution it is.
    pub run: u64,
    pub kept: Kept,
}

impl State {
    /// Run goes on with the solution rather than starting afresh.
    pub fn goes_on(&self) -> bool {
        self.live && self.outdated.is_none()
    }

    /// The word for `n` steps.
    fn words(&self, n: usize) -> String {
        if n == 1 {
            self.what.to_string()
        } else {
            format!("{}s", self.what)
        }
    }

    /// What Run does now, as a hover text.
    pub fn run_tip(&self) -> String {
        if let Some(b) = &self.blocker {
            return b.clone();
        }
        let key = crate::keys::plain(crate::keys::Do::Run);
        match (&self.outdated, self.live) {
            (_, false) => format!("Initialise the solution and run until the stopping criteria are met ({key})"),
            (Some(why), true) => format!("{why}: Run starts a new run from the initial conditions ({key})"),
            (None, true) => format!(
                "Continue the solution of run {} from {} {} until the stopping criteria are met; Maximum steps counts every step of the run ({key}). To start from the initial conditions: Start over",
                self.run, self.what, self.step
            ),
        }
    }

    /// What Initialize does now, as a hover text.
    pub fn initialize_tip(&self) -> String {
        if let Some(b) = &self.blocker {
            return b.clone();
        }
        if self.goes_on() {
            format!("Run {} has a solution: Run and Step go on with it. To initialise again, Clear solution… first", self.run)
        } else {
            "Initialise the solution from the initial conditions without running it, to look at the start; Run and Step go on from it".into()
        }
    }

    /// What Step does now, as a hover text.
    pub fn step_tip(&self) -> String {
        if let Some(b) = &self.blocker {
            return b.clone();
        }
        let (n, what, key) = (self.step_size, self.words(self.step_size), crate::keys::plain(crate::keys::Do::Step));
        if self.goes_on() {
            format!("Run {n} more {what} of the solution, whatever the stopping criteria say ({key})")
        } else {
            format!("Initialise the solution and run {n} {what}, whatever the stopping criteria say ({key})")
        }
    }
}

/// A run that Run or Continue has nothing left to do for: it has met its stopping criterion.
struct Done {
    /// The criterion's name ("a and b" for criteria that end the run together).
    why: String,
    /// The steps that "Run more" goes on with.
    more: usize,
    /// The run.
    st: State,
}

/// What to do with a run that is done ([`done_dialog`]).
#[derive(Clone, Debug, PartialEq)]
pub enum Next {
    /// Go on from there for this many steps, whatever the stopping criteria say.
    More(usize, Kept),
    /// Run the case at this fidelity.
    At(Level),
    /// Run it again from the initial conditions.
    StartOver,
}

/// The solution's state in the window between frames.
#[derive(Default)]
pub struct SolutionUi {
    /// The Clear solution dialog, while it is open: (fields, history) ticked.
    clear: Option<(bool, bool)>,
    /// The question what to do with a run that is done, while it is open.
    done: Option<Done>,
    /// Open the Numerics section once, at this value: a run diverged and its error asks to change it
    /// ([`named_value`]).
    pub show_numerics: Option<&'static str>,
}

/// The value of the solver that the error of a failed run asks to change ("lower Energy
/// under-relaxation … (value.set on solvers/solver, field energy_relaxation)").
pub fn named_value(error: &str) -> Option<&'static str> {
    fluidcraft_case::numerics::FIELDS.into_iter().find(|f| error.contains(&format!("field {f}")))
}

impl SolutionUi {
    /// Open the Clear solution dialog, both boxes ticked.
    pub fn ask_clear(&mut self) {
        self.clear = Some((true, true));
    }

    /// Ask what to do with the run of `st`, which Run or Continue cannot go on with: its criterion
    /// `why` is met already.
    pub fn ask_next(&mut self, why: &str, st: State) {
        self.done = Some(Done { why: why.to_string(), more: more_steps(&st), st });
    }

    /// One of the dialogs is open: it has the keys.
    pub fn asking(&self) -> bool {
        self.clear.is_some() || self.done.is_some()
    }
}

/// How many steps "Run more" starts out with: 200 iterations, which is what a steady run settles
/// over, or a fifth of the steps a run in time has taken (two digits).
fn more_steps(st: &State) -> usize {
    if st.what == step_word(RunKind::Steady) {
        return 200;
    }
    let n = (st.step / 5).max(10);
    let unit = 10usize.pow(n.ilog10() - 1);
    n / unit * unit
}

/// The advisor's rules for a finished run that has not come to rest: its forces still change, or its
/// residuals have not fallen far enough. To run it longer helps with both.
pub const RUN_LONGER: [&str; 2] = ["bp.convergence.settled", "bp.convergence.residuals"];

/// The button beside the advice to run longer: it goes on with the finished run, whatever the
/// criterion that ended it says. Returns for how many steps, once pressed; there is none when there
/// is no solution to go on from.
pub fn longer_button(ui: &mut egui::Ui, st: &State) -> Option<usize> {
    let from_file = st.kept != Kept::InMemory;
    if st.running || !(st.goes_on() || from_file) {
        return None;
    }
    let n = more_steps(st);
    let tip =
        format!("Go on from {} {}{}, whatever the stopping criteria say", st.what, st.step, if from_file { format!(" of run {}, as a new run", st.run) } else { String::new() });
    ui.button(format!("Run {n} more {}", st.words(n))).on_hover_text(tip).clicked().then_some(n)
}

/// The question what to do with a finished run while it is open: Run or Continue was pressed, and
/// its stopping criterion is met. `finer` is the next fidelity up with what it costs, when the case
/// has one. Returns what was picked.
pub fn done_dialog(ctx: &egui::Context, sol: &mut SolutionUi, finer: Option<(Level, String)>) -> Option<Next> {
    let done = sol.done.as_mut()?;
    let st = &done.st;
    let (mut picked, mut cancel) = (None, false);
    let m = crate::modal::new(ctx, "run is finished").show(ctx, |ui| {
        ui.set_width(520.0);
        ui.heading(format!("Run {} is finished", st.run));
        ui.add_space(4.0);
        ui.label(format!("It has met its stopping criterion \"{}\" at {} {}. What next?", done.why, st.what, st.step));
        ui.add_space(8.0);
        egui::Grid::new("run is finished choices").num_columns(2).spacing([12.0, 10.0]).show(ui, |ui| {
            let button = |ui: &mut egui::Ui, text: String| ui.add(egui::Button::new(text).min_size(egui::vec2(170.0, 0.0))).clicked();
            if let Some((level, cost)) = &finer {
                if button(ui, format!("Run at {}", level.label())) {
                    picked = Some(Next::At(*level));
                }
                ui.label(format!("A new run on a finer mesh, for a better answer{}", if cost.is_empty() { ".".into() } else { format!(": {cost}.") }));
                ui.end_row();
            }
            if button(ui, format!("Run {} more {}", done.more, st.words(done.more))) {
                picked = Some(Next::More(done.more, st.kept.clone()));
            }
            ui.horizontal(|ui| {
                let new = if st.kept == Kept::InMemory { "" } else { ", as a new run" };
                ui.label(format!("Go on from here{new}, whatever the criterion says. How many:"));
                ui.add(egui::DragValue::new(&mut done.more).range(1..=1_000_000).speed(5));
            });
            ui.end_row();
            if button(ui, "Start over".into()) {
                picked = Some(Next::StartOver);
            }
            ui.label("The same case again from its initial conditions, as a new run.");
            ui.end_row();
        });
        ui.add_space(4.0);
        ui.label(RichText::new("To let Run itself go on further, change or switch off the criterion under Stopping criteria in the tree.").weak());
        ui.add_space(8.0);
        cancel = ui.button("Cancel").clicked();
    });
    if picked.is_some() || cancel || m.should_close() {
        sol.done = None;
    }
    picked
}

/// The Clear solution dialog of run `run` while it is open (STAR-CCM+'s Clear Solution, with
/// Fields and History). Returns what to clear, (fields, history), once confirmed.
pub fn clear_dialog(ctx: &egui::Context, sol: &mut SolutionUi, run: u64) -> Option<(bool, bool)> {
    let (mut fields, mut history) = sol.clear?;
    let mut answer = None;
    let m = crate::modal::new(ctx, "clear solution").show(ctx, |ui| {
        ui.set_width(420.0);
        ui.heading("Clear solution");
        ui.add_space(4.0);
        ui.label(format!("Clear the solution of run {run}? Its folder on disk stays."));
        ui.add_space(4.0);
        ui.checkbox(&mut fields, "Fields")
            .on_hover_text("The flow in memory: Run then starts from the initial conditions, as a new run. Its history goes with it.");
        if fields {
            history = true;
        }
        ui.add_enabled(!fields, egui::Checkbox::new(&mut history, "History"))
            .on_hover_text("The samples, residuals and report histories the plots and monitors show. With the fields kept, Run goes on with the flow and the plots start again.")
            .on_disabled_hover_text("Goes with the fields");
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            if ui.add_enabled(fields || history, egui::Button::new(RichText::new("Clear").strong())).clicked() {
                answer = Some(true);
            }
            if ui.button("Cancel").clicked() {
                answer = Some(false);
            }
        });
    });
    sol.clear = match answer {
        None if !m.should_close() => Some((fields, history)),
        _ => None,
    };
    answer.filter(|a| *a).map(|_| (fields, history))
}

/// The Step count, typed (or dragged), handed over when the edit ends, so one change is one undo
/// step. Returns the new count.
pub fn step_count(ui: &mut egui::Ui, st: &State) -> Option<usize> {
    let words = st.words(st.step_size);
    let tip = format!("How many {}s each Step runs", st.what);
    let count = Num::new(egui::Id::unique("solution step count"), Some(st.step_size as f64), &words, Dim::NONE).whole().range(Range::between(1.0, 1_000_000.0)).drag(0.0).width(28.0).fit();
    let shown = ui.add_enabled_ui(!st.running, |ui| count.show(ui));
    shown.response.on_hover_text(&tip).on_disabled_hover_text(&tip);
    match shown.inner.typed {
        Some(Typed::Value(n)) => Some(n.round() as usize).filter(|n| *n != st.step_size),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every toolbar and Solution-menu action, the Run on and Fidelity pickers and the run summary's
    /// buttons run a command of the command layer, so each is journaled and an agent can do the same.
    #[test]
    fn every_toolbar_action_maps_to_a_registered_command() {
        let known: std::collections::HashSet<&str> = fluidcraft_api::registry().iter().map(|c| c.id).collect();
        let mut used: Vec<&str> = vec![];
        for goes_on in [false, true] {
            for a in Act::ALL {
                used.push(a.command(goes_on));
            }
            for p in [Pick::Clear, Pick::Jobs] {
                used.push(p.command(goes_on));
            }
        }
        // what the question about a finished run offers: Run more is run.more with steps, Start
        // over an Act, and a finer level the level picker's
        // the run summary's and the level picker's buttons, and the Run on and CPU threads rows
        used.extend(["case.level", "case.set", "value.set", "value.reset", "mesh.make", "scene.add", "mesh.clear"]);
        for id in &used {
            assert!(known.contains(id), "{id} is not a registered command");
        }
        let a = crate::preflight::Action::Level(fluidcraft::preflight::Level::Draft);
        assert!(crate::preflight::command_of(&a).is_some_and(|(id, _)| known.contains(id)));
    }

    fn state(live: bool, outdated: Option<&str>) -> State {
        State { running: false, live, outdated: outdated.map(String::from), step: 40, what: "iteration", blocker: None, step_size: 5, run: 2, kept: Kept::InMemory }
    }

    #[test]
    fn a_finished_run_goes_on_for_as_long_as_it_takes_to_settle() {
        assert_eq!(more_steps(&state(true, None)), 200, "iterations of a steady run");
        let in_time = |step: usize| more_steps(&State { step, what: "time step", ..state(true, None) });
        assert_eq!([in_time(3), in_time(700), in_time(12_345)], [10, 140, 2400]);
    }

    /// The text in the shapes drawn.
    fn texts(shapes: &[egui::epaint::ClippedShape]) -> String {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let mut out = vec![];
        shapes.iter().for_each(|s| walk(&s.shape, &mut out));
        out.join("\n")
    }

    #[test]
    fn the_question_about_a_finished_run_offers_a_finer_one() {
        let texts = |kept: Kept, finer: Option<(Level, String)>| {
            let mut sol = SolutionUi::default();
            sol.ask_next("Drag coefficient converged", State { step: 250, live: kept == Kept::InMemory, kept, ..state(true, None) });
            assert!(sol.asking());
            let ctx = egui::Context::default();
            let mut out = String::new();
            for _ in 0..3 {
                let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(900.0, 700.0))), ..Default::default() };
                let mut shown = ctx.run_ui(input, |ui| assert_eq!(done_dialog(ui.ctx(), &mut sol, finer.clone()), None));
                out = texts(&std::mem::take(&mut shown.shapes));
                shown.drop_without_applying_deltas();
            }
            assert!(sol.asking(), "it stays until it is answered");
            out
        };
        let t = texts(Kept::InMemory, Some((Level::Standard, "about 160 k cells, 2 to 16 min on the CPU".into())));
        for want in
            ["Run 2 is finished", "\"Drag coefficient converged\" at iteration 250", "Run at Standard", "2 to 16 min on the CPU", "Run 200 more iterations", "Start over", "Cancel"]
        {
            assert!(t.contains(want), "{want}: {t}");
        }
        assert!(!texts(Kept::InMemory, None).contains("Run at") && !t.contains("new run,"), "{t}");
        // from a restart file it is another run
        assert!(texts(Kept::OfRun(2), None).contains("Go on from here, as a new run, whatever the criterion says"));
    }

    /// The advice to run longer has the button that does it, where there is a solution to go on from: in
    /// memory, or in the restart file of a case opened again.
    #[test]
    fn the_advice_to_run_longer_has_its_button() {
        let advice = RUN_LONGER.map(|r| fluidcraft_advisor::plain(r).expect("a rule of the advisor"));
        assert!(advice[0].ends_with("Run longer.") && advice[1].contains("may not be finished"), "{advice:?}");
        let shown = |st: State| {
            let ctx = egui::Context::default();
            let mut shown = ctx.run_ui(egui::RawInput::default(), |ui| assert_eq!(longer_button(ui, &st), None));
            let out = texts(&std::mem::take(&mut shown.shapes));
            shown.drop_without_applying_deltas();
            out
        };
        assert_eq!(shown(state(true, None)), "Run 200 more iterations");
        assert_eq!(shown(State { step: 5160, what: "step", ..state(true, None) }), "Run 1000 more steps");
        assert_eq!(shown(State { kept: Kept::OfRun(2), ..state(false, None) }), "Run 200 more iterations");
        for st in [State { running: true, ..state(true, None) }, state(true, Some("the mesh changed since run 2 started")), state(false, None)] {
            assert_eq!(shown(st), "");
        }
    }

    /// A run that failed opens the Numerics section at the value its error asks to change, whichever of
    /// the equations it was.
    #[test]
    fn a_failed_run_opens_the_numerics_at_the_value_to_change() {
        use fluidcraft_case::numerics::{FIELDS, LINEAR_FIELDS};
        let rows: Vec<_> = FIELDS.iter().filter(|f| !LINEAR_FIELDS.contains(f)).map(|f| json!({"field": f, "value": 0.7})).collect();
        for (what, value, field) in
            [("flow", "Momentum", "momentum_relaxation"), ("temperature", "Energy", "energy_relaxation"), ("turbulence", "Turbulence", "turbulence_relaxation")]
        {
            let error = format!(
                "the {what} diverged (at solvers/solver). lower {value} under-relaxation (now 0.7) under Solver > Numerics (value.set on solvers/solver, field {field}), or check the mesh quality near this point"
            );
            let mut sol = SolutionUi { show_numerics: named_value(&error), ..Default::default() };
            let ctx = egui::Context::default();
            let mut in_sight = false;
            // a panel with room for a few of the rows, for the second or two it takes to open and scroll
            for i in 0..40 {
                let input =
                    egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 100.0))), time: Some(0.05 * i as f64), ..Default::default() };
                let mut shown = ctx.run_ui(input, |ui| {
                    egui::ScrollArea::vertical().show(ui, |ui| assert_eq!(numerics(ui, false, false, &rows, &mut sol), None));
                });
                in_sight = std::mem::take(&mut shown.shapes)
                    .iter()
                    .any(|s| matches!(&s.shape, egui::Shape::Text(t) if t.galley.text() == field && s.clip_rect.contains_rect(t.visual_bounding_rect())));
                shown.drop_without_applying_deltas();
            }
            assert!(in_sight, "{field}");
        }
        // a run in time is asked for a shorter time step, which the physics has
        let in_time =
            "the flow diverged (at physics/Fluid). set a shorter Time step on the physics (physics/Fluid, value.set, field time_step), or check the mesh quality near this point";
        assert_eq!(named_value(in_time), None);
    }

    #[test]
    fn the_hover_texts_say_what_run_and_step_do_now() {
        let fresh = state(false, None);
        assert!(!fresh.goes_on());
        assert!(fresh.run_tip().starts_with("Initialise the solution"), "{}", fresh.run_tip());
        assert!(fresh.step_tip().contains("run 5 iterations"), "{}", fresh.step_tip());
        let live = state(true, None);
        assert!(live.goes_on());
        assert!(live.run_tip().contains("Continue the solution of run 2 from iteration 40") && live.run_tip().contains("Start over"), "{}", live.run_tip());
        assert!(live.step_tip().starts_with("Run 5 more iterations of the solution"), "{}", live.step_tip());
        let changed = state(true, Some("the mesh changed since run 2 started"));
        assert!(!changed.goes_on());
        assert!(changed.run_tip().starts_with("the mesh changed since run 2 started: Run starts a new run"), "{}", changed.run_tip());
        let one = State { step_size: 1, what: "time step", ..state(true, None) };
        assert!(one.step_tip().starts_with("Run 1 more time step of"), "{}", one.step_tip());
        assert!(fresh.initialize_tip().starts_with("Initialise the solution from the initial conditions"), "{}", fresh.initialize_tip());
        assert!(live.initialize_tip().starts_with("Run 2 has a solution"), "{}", live.initialize_tip());
        let blocked = State { blocker: Some("Import a part first".into()), ..state(true, None) };
        assert_eq!((blocked.run_tip(), blocked.step_tip()), ("Import a part first".to_string(), "Import a part first".to_string()));
    }
}

/// A numerics value asked for by the field or its badge, as (field, value to set or `None` to
/// hand it back): Keep sets the value shown (`now`) as yours.
fn asked(field: &str, typed: Option<Typed>, now: serde_json::Value) -> Option<(String, Option<serde_json::Value>)> {
    match typed? {
        Typed::Value(v) if v.fract() == 0.0 && v >= 0.0 && now.is_u64() => Some((field.to_string(), Some(json!(v as u64)))),
        Typed::Value(v) => Some((field.to_string(), Some(json!(v)))),
        Typed::Reset => Some((field.to_string(), None)),
        Typed::Keep => Some((field.to_string(), Some(now))),
        Typed::Bind(_) | Typed::Other(_) | Typed::Given(_) => None,
    }
}

/// The "CPU threads" row of the Solver panel of a finite-volume run, from its `value.list` row:
/// Auto (all the cores) until set. Returns a value to set (`Some`) or hand back (`None`).
pub fn threads_row(ui: &mut egui::Ui, r: &serde_json::Value) -> Option<(String, Option<serde_json::Value>)> {
    let now = r["value"].as_f64().unwrap_or(1.0);
    let explain = r["explain"].as_str().unwrap_or("");
    let locked = r["locked"] == true;
    crate::app::field(ui, "CPU threads").on_hover_text(format!("How many threads of this computer the run uses. {explain} (STAR-CCM+: Compute Processes; Fluent: Solver Processes)"));
    let mut out = None;
    crate::app::in_row(ui, |ui| {
        let n = Num::new(egui::Id::unique("fv threads"), Some(now), "", Dim::NONE).width(56.0).fit().source(!locked).whole().range(Range::between(1.0, 1024.0));
        let shown = ui.scope(|ui| n.show(ui));
        shown.response.on_hover_text(explain);
        let badge = crate::quantity::source(ui, !locked, explain);
        let typed = match shown.inner.typed {
            Some(Typed::Value(v)) => Some(Typed::Value(v.round())),
            t => t,
        };
        out = asked("threads", typed.or(badge), json!(now.round() as u64));
    });
    ui.end_row();
    out
}

/// The Numerics section of the Solver panel for a pressure-based finite-volume run:
/// how pressure and velocity are coupled, and each numerics value as `value.list` gives it
/// (`rows`), Auto until set. Returns a value to set (`Some`) or hand back (`None`), by field.
/// `running`: the case runs, and takes a change from its next iteration (time step).
pub fn numerics(ui: &mut egui::Ui, transient: bool, running: bool, rows: &[serde_json::Value], sol: &mut SolutionUi) -> Option<(String, Option<serde_json::Value>)> {
    numerics_fold(ui, transient, running, rows, sol, false)
}

/// The Expert fold of the Solver panel: the linear solvers' tolerances and most iterations, from
/// their `value.list` rows; as [`numerics`].
pub fn expert(ui: &mut egui::Ui, transient: bool, running: bool, rows: &[serde_json::Value], sol: &mut SolutionUi) -> Option<(String, Option<serde_json::Value>)> {
    numerics_fold(ui, transient, running, rows, sol, true)
}

fn numerics_fold(ui: &mut egui::Ui, transient: bool, running: bool, rows: &[serde_json::Value], sol: &mut SolutionUi, expert: bool) -> Option<(String, Option<serde_json::Value>)> {
    let mut out = None;
    let at = if expert { None } else { sol.show_numerics };
    let (title, id) = if expert { ("Linear solvers (expert)", "fv_expert") } else { ("Numerics", "fv_numerics") };
    egui::CollapsingHeader::new(title).id_salt(id).open(at.map(|_| true)).show(ui, |ui| {
        if expert {
            ui.weak("How accurately each linear system of the pressure and momentum equations is solved inside an iteration: the factor its residual must fall by, and the most iterations it may take. The defaults suit most cases; set one to lock it, Reset hands it back. (STAR-CCM+: linear solver tolerance and maximum cycles; Fluent: solver termination criteria)");
        } else {
            ui.weak("Automatic values are the solver's own; set one to lock it, Reset hands it back.");
        }
        if running {
            ui.weak(format!("The running case takes a change from its next {}.", if transient { "time step" } else { "iteration" }));
        }
        // a width at all is what makes a note in the second column wrap at the edge of the panel
        let wide = ui.clip_rect().width();
        egui::Grid::new(if expert { "fv_expert_grid" } else { "fv_numerics_grid" }).num_columns(2).max_col_width(wide).striped(true).spacing([10.0, 6.0]).show(ui, |ui| {
            if !expert {
                crate::app::field(ui, "Pressure-velocity coupling");
                let (coupling, how) = if transient {
                    ("PIMPLE (transient)", "Each time step iterates the pressure correction and the momentum until its inner residuals are low (or it has taken the most inner iterations)")
                } else {
                    ("SIMPLEC (steady)", "One pressure correction an iteration, with a velocity correction consistent with it, so the pressure needs little or no under-relaxation")
                };
                ui.label(coupling).on_hover_text(how);
                ui.end_row();
            }
            // the first time the rows are drawn is to measure them: they are not yet where they will be
            let placed = !ui.is_sizing_pass();
            if placed && !expert {
                sol.show_numerics = None;
            }
            for r in rows {
                let field = r["field"].as_str().unwrap_or("").to_string();
                let count = r["value"].is_u64();
                let now = r["value"].as_f64().unwrap_or(0.0);
                let explain = r["explain"].as_str().unwrap_or("");
                let label = crate::app::field(ui, r["label"].as_str().unwrap_or(&field)).on_hover_text(explain);
                if placed && at == Some(field.as_str()) {
                    label.scroll_to_me(Some(egui::Align::Center));
                }
                let used = r["used"] != false;
                let locked = r["locked"] == true;
                crate::app::in_row(ui, |ui| {
                    if let Some(choices) = r["choices"].as_array() {
                        // an order: first or second
                        let id = r["value"].as_str().unwrap_or("");
                        ui.add_enabled_ui(used, |ui| {
                            egui::ComboBox::from_id_salt(("fv_numerics_pick", field.as_str())).selected_text(r["value_label"].as_str().unwrap_or(id)).show_ui(ui, |ui| {
                                for c in choices {
                                    let pick = c["id"].as_str().unwrap_or("");
                                    if ui.selectable_label(pick == id, c["label"].as_str().unwrap_or(pick)).clicked() && pick != id {
                                        out = Some((field.clone(), Some(json!(pick))));
                                    }
                                }
                            })
                        })
                        .response
                        .on_hover_text(explain);
                        let badge = asked(&field, crate::quantity::source(ui, !locked, explain), json!(id));
                        out = out.take().or(badge);
                        return;
                    }
                    // a number typed (Enter, Tab or a click elsewhere hands it over), so one change
                    // is one undo step; a value outside the solver's range is refused in words
                    let n = Num::new(egui::Id::unique(("fv numerics value", field.as_str())), Some(now), "", Dim::NONE).width(56.0).fit().source(!locked);
                    let n = match field.as_str() {
                        "mesh_correction_passes" => n.whole().range(Range::between(0.0, 5.0)),
                        "thin_layer_gradient" => n.whole().range(Range::between(0.0, 1.0)),
                        "pressure_max_iterations" | "momentum_max_iterations" => n.whole().range(Range::between(1.0, 100_000.0)),
                        _ if count => n.whole().range(Range::between(0.0, 100_000.0)),
                        _ => n.range(Range::above_to(0.0, 1.0)),
                    };
                    let shown = ui.add_enabled_ui(used, |ui| n.show(ui));
                    shown.response.on_hover_text(explain).on_disabled_hover_text(explain);
                    // FluidCraft's value as yours: a count as a whole number, as value.set takes it
                    let keep = if count { json!(now.round() as u64) } else { json!(now) };
                    let badge = crate::quantity::source(ui, !locked, explain);
                    let typed = match shown.inner.typed {
                        Some(Typed::Value(v)) if count => Some(Typed::Value(v.round())),
                        t => t,
                    };
                    out = asked(&field, typed.or(badge), keep).or(out.take());
                });
                ui.end_row();
            }
        });
    });
    out
}
