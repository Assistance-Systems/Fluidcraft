// SPDX-License-Identifier: AGPL-3.0-or-later
//! Notices when a run, a study or a background job ends: a note in the corner of the window with
//! Open results and Show log, and the taskbar button asks for attention when Studio is not the
//! window in front, so a run that finishes while you work in another program is not missed. A run or
//! a study you stop yourself, or a job you cancel, gives no notice. View state only: nothing here
//! changes the case.

use eframe::egui::{self, RichText};
use fluidcraft_api::jobs::Job;
use std::collections::HashMap;
use std::path::PathBuf;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

/// How often the job queue is read while jobs wait or run.
const JOB_POLL: Duration = Duration::from_secs(3);
/// Notices shown at most; older ones go.
const MAX: usize = 3;

/// What a notice is about.
#[derive(Clone, Debug, PartialEq)]
pub enum Source {
    /// Studio's own run; its lines in the log start at `log_from`.
    Run { log_from: usize },
    /// A background job, with the folder of its results.
    Job { id: String, run_dir: Option<PathBuf> },
    /// The case's parameter study.
    Study,
    /// The case's study of the wind comfort.
    WindComfort,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Notice {
    pub title: String,
    /// Why it ended, or the error.
    pub detail: String,
    pub failed: bool,
    pub source: Source,
}

/// What a notice's button asked for.
#[derive(Clone, Debug, PartialEq)]
pub enum Act {
    Results(Source),
    Log(Source),
}

/// The notices on screen and the watch on the job queue.
#[derive(Default)]
pub struct Notices {
    list: Vec<Notice>,
    /// Where the log of the run going now starts.
    log_from: usize,
    jobs: JobWatch,
    /// The log of a run, opened by Show log: (title, lines).
    log: Option<(String, Vec<(bool, String)>)>,
}

impl Notices {
    /// Studio's run began; its lines in the log start at `from`. The notices of the runs before
    /// it go: "Run failed" beside a run that goes on reads as if this one had.
    pub fn run_began(&mut self, from: usize) {
        self.log_from = from;
        self.forget_runs();
    }

    /// A study of the case began: the notices before it go, as with a run.
    pub fn study_began(&mut self) {
        self.forget_runs();
    }

    /// A case was opened or made: the notices of Studio's own runs are about the case before,
    /// so they go.
    pub fn case_changed(&mut self) {
        self.forget_runs();
    }

    /// Take the notices of the case's own runs and studies away (a background job goes on with its own).
    fn forget_runs(&mut self) {
        self.list.retain(|n| matches!(n.source, Source::Job { .. }));
    }

    /// Studio's run ended by itself: finished (`why` is the stopping criterion that ended it) or
    /// `failed` (`why` is the error).
    pub fn run_ended(&mut self, ctx: &egui::Context, failed: bool, why: &str) {
        let title = if failed { "Run failed" } else { "Run finished" };
        self.push(ctx, Notice { title: title.into(), detail: why.into(), failed, source: Source::Run { log_from: self.log_from } });
    }

    /// Add a notice; when Studio is not the window in front, its taskbar button asks for
    /// attention too.
    pub fn push(&mut self, ctx: &egui::Context, n: Notice) {
        if !ctx.input(|i| i.focused) {
            let how = if n.failed { egui::UserAttentionType::Critical } else { egui::UserAttentionType::Informational };
            ctx.send_viewport_cmd(egui::ViewportCommand::RequestUserAttention(how));
        }
        self.list.push(n);
        if self.list.len() > MAX {
            self.list.remove(0);
        }
        ctx.request_repaint();
    }

    #[cfg(test)]
    pub fn list(&self) -> &[Notice] {
        &self.list
    }

    /// Read the job queue now and then (every few seconds while a job waits or runs) and give a
    /// notice for each job that finished or failed since.
    pub fn watch_jobs(&mut self, ctx: &egui::Context) {
        if self.jobs.last.is_some_and(|t| t.elapsed() < JOB_POLL) {
            return;
        }
        self.jobs.last = Some(Instant::now());
        let list = fluidcraft_api::jobs::list(&fluidcraft_api::jobs::jobs_dir());
        for j in self.jobs.update(&list) {
            self.push(ctx, job_notice(&j));
        }
        if list.iter().any(|j| !j.done()) {
            ctx.request_repaint_after(JOB_POLL);
        }
    }

    /// Show the notices (and the log window Show log opened); returns what a button asked for.
    /// `log` is Studio's log, for a run's Show log.
    pub fn show(&mut self, ctx: &egui::Context, log: &[(bool, String)]) -> Option<Act> {
        let mut act = None;
        if !self.list.is_empty() {
            let mut close = None;
            egui::Area::new(egui::Id::unique("fluidcraft_notices")).order(egui::Order::Foreground).anchor(egui::Align2::RIGHT_BOTTOM, egui::vec2(-16.0, -48.0)).show(ctx, |ui| {
                for (i, n) in self.list.iter().enumerate().rev() {
                    egui::Frame::popup(ui.style()).show(ui, |ui| {
                        ui.set_width(300.0);
                        ui.horizontal(|ui| {
                            let color = if n.failed { ui.visuals().error_fg_color } else { ui.visuals().strong_text_color() };
                            ui.label(RichText::new(&n.title).strong().color(color));
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("×").on_hover_text("Close").clicked() {
                                    close = Some(i);
                                }
                            });
                        });
                        if !n.detail.is_empty() {
                            ui.label(&n.detail);
                        }
                        ui.horizontal(|ui| {
                            let results = match &n.source {
                                Source::Run { .. } => !n.failed,
                                Source::Job { run_dir, .. } => run_dir.is_some(),
                                // (its table says of each run how it went)
                                Source::Study | Source::WindComfort => true,
                            };
                            if results && ui.button("Open results").on_hover_text(results_tip(&n.source)).clicked() {
                                act = Some(Act::Results(n.source.clone()));
                                close = Some(i);
                            }
                            if let Some(tip) = log_tip(&n.source) {
                                if ui.button("Show log").on_hover_text(tip).clicked() {
                                    act = Some(Act::Log(n.source.clone()));
                                    close = Some(i);
                                }
                            }
                        });
                    });
                    ui.add_space(4.0);
                }
            });
            if let Some(i) = close {
                self.list.remove(i);
            }
        }
        if let Some(Act::Log(Source::Run { log_from })) = &act {
            self.log = Some(("Log of the run".into(), log.get(*log_from..).unwrap_or_default().to_vec()));
        }
        self.log_window(ctx);
        act
    }

    fn log_window(&mut self, ctx: &egui::Context) {
        let Some((title, lines)) = &self.log else { return };
        let mut open = true;
        crate::modal::window(ctx, title.as_str()).id(egui::Id::unique("run_log")).open(&mut open).default_size([520.0, 300.0]).show(ctx, |ui| {
            egui::ScrollArea::vertical().stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
                if lines.is_empty() {
                    ui.weak("The run wrote nothing to the log.");
                }
                for (err, m) in lines {
                    if *err {
                        ui.colored_label(ui.visuals().error_fg_color, m);
                    } else {
                        ui.monospace(m);
                    }
                }
            });
        });
        if !open {
            self.log = None;
        }
    }
}

fn results_tip(s: &Source) -> &'static str {
    match s {
        Source::Run { .. } => "Show the case's plots",
        Source::Job { .. } => "Open the job's saved states (File > Saved states…)",
        Source::Study => "Show what each run of the study answered",
        Source::WindComfort => "Show how the wind is round the buildings",
    }
}

/// What Show log shows; none for a study, whose runs have a log each.
fn log_tip(s: &Source) -> Option<&'static str> {
    match s {
        Source::Run { .. } => Some("What the run wrote to the output window"),
        Source::Job { .. } => Some("The job queue: each job's state and why it ended (Tools > Jobs)"),
        Source::Study | Source::WindComfort => None,
    }
}

/// The notice for a job that ended.
fn job_notice(j: &Job) -> Notice {
    let failed = j.state == "failed";
    let how = match j.state.as_str() {
        "failed" => "failed",
        "stopped" => "stopped",
        _ => "finished",
    };
    Notice {
        title: format!("Job \"{}\" {how}", j.name),
        detail: j.reason.clone().unwrap_or_default(),
        failed,
        source: Source::Job { id: j.id.clone(), run_dir: j.run_dir.clone() },
    }
}

/// The job queue as last read.
#[derive(Default)]
struct JobWatch {
    last: Option<Instant>,
    /// Each job's state at the last look; None before the first.
    seen: Option<HashMap<String, String>>,
    /// When the watch began (ms since 1970): a job that came and went between two looks counts
    /// when it ended after this.
    since_ms: u64,
}

impl JobWatch {
    /// Take in the queue as it is now; returns the jobs that ended since the last look (finished,
    /// failed or stopped; not cancelled).
    fn update(&mut self, list: &[Job]) -> Vec<Job> {
        let now: HashMap<String, String> = list.iter().map(|j| (j.id.clone(), j.state.clone())).collect();
        let Some(seen) = self.seen.replace(now) else {
            // the first look: what has ended already is old news
            self.since_ms = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_millis() as u64);
            return vec![];
        };
        let ends = |j: &&Job| matches!(j.state.as_str(), "finished" | "failed" | "stopped");
        list.iter()
            .filter(ends)
            .filter(|j| match seen.get(&j.id) {
                Some(was) => matches!(was.as_str(), "queued" | "running"),
                None => j.finished_ms.is_some_and(|t| t >= self.since_ms),
            })
            .cloned()
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn job(id: &str, state: &str, finished_ms: Option<u64>) -> Job {
        serde_json::from_value(serde_json::json!({
            "id": id, "name": format!("case {id}"), "case_file": null, "history_every_s": null, "state": state,
            "submitted_ms": 1, "started_ms": null, "finished_ms": finished_ms, "pid": null, "run_dir": "/results/x", "reason": "report converged"
        }))
        .unwrap()
    }

    #[test]
    fn a_job_that_ends_while_studio_watches_gets_a_notice() {
        let mut w = JobWatch::default();
        // what had ended before Studio looked is not news
        assert!(w.update(&[job("a", "finished", Some(5)), job("b", "running", None), job("c", "queued", None)]).is_empty());
        // b finishes, c fails, a new job d comes and goes between two looks, e is cancelled
        let late = w.since_ms + 10;
        let ended = w.update(&[job("a", "finished", Some(5)), job("b", "finished", Some(late)), job("c", "failed", Some(late)), job("d", "finished", Some(late)), job("e", "cancelled", Some(late))]);
        let ids: Vec<&str> = ended.iter().map(|j| j.id.as_str()).collect();
        assert_eq!(ids, ["b", "c", "d"]);
        // told once
        assert!(w.update(&[job("b", "finished", Some(late))]).is_empty());
        let n = job_notice(&ended[1]);
        assert!(n.failed);
        assert_eq!(n.title, "Job \"case c\" failed");
        assert_eq!(n.source, Source::Job { id: "c".into(), run_dir: Some("/results/x".into()) });
    }

    #[test]
    fn a_run_that_ends_shows_a_notice_with_its_log() {
        let ctx = egui::Context::default();
        let mut n = Notices::default();
        n.run_began(2);
        n.run_ended(&ctx, false, "report converged");
        assert_eq!(n.list()[0].title, "Run finished");
        assert_eq!(n.list()[0].source, Source::Run { log_from: 2 });
        for i in 0..4 {
            n.run_ended(&ctx, true, &format!("error {i}"));
        }
        assert_eq!(n.list().len(), MAX, "the oldest go");
        assert_eq!(n.list()[MAX - 1].detail, "error 3");
        // drawn without asking for anything
        let log = vec![(false, "before".to_string()), (false, "older".to_string()), (false, "run started".to_string())];
        let out = ctx.run_ui(egui::RawInput::default(), |ui| assert_eq!(n.show(ui.ctx(), &log), None));
        out.drop_without_applying_deltas();
    }

    #[test]
    fn a_new_case_takes_the_notices_of_the_runs_before_it() {
        let ctx = egui::Context::default();
        let mut n = Notices::default();
        n.run_ended(&ctx, false, "report converged");
        n.push(&ctx, Notice { title: "Job \"case c\" failed".into(), detail: String::new(), failed: true, source: Source::Job { id: "c".into(), run_dir: None } });
        n.run_ended(&ctx, true, "diverged");
        n.case_changed();
        // the jobs run on in the background, whatever case is open
        assert_eq!(n.list().len(), 1);
        assert_eq!(n.list()[0].source, Source::Job { id: "c".into(), run_dir: None });
    }

    #[test]
    fn a_new_run_takes_the_notice_of_the_one_before_it() {
        let ctx = egui::Context::default();
        let mut n = Notices::default();
        n.run_ended(&ctx, true, "diverged");
        n.push(&ctx, Notice { title: "Job \"case c\" failed".into(), detail: String::new(), failed: true, source: Source::Job { id: "c".into(), run_dir: None } });
        n.run_began(7);
        assert_eq!(n.list().iter().map(|n| n.title.as_str()).collect::<Vec<_>>(), ["Job \"case c\" failed"], "only the job's");
        n.run_ended(&ctx, false, "report converged");
        assert_eq!(n.list()[1].source, Source::Run { log_from: 7 });
        // so does a study, and its own goes with the next run
        n.study_began();
        n.push(&ctx, Notice { title: "Study of Inlet speed finished".into(), detail: String::new(), failed: false, source: Source::Study });
        assert_eq!(n.list().iter().map(|n| n.title.as_str()).collect::<Vec<_>>(), ["Job \"case c\" failed", "Study of Inlet speed finished"]);
        n.run_began(9);
        assert_eq!(n.list().len(), 1);
    }
}
