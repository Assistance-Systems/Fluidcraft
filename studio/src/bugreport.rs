//! Report a problem. Nothing is sent by FluidCraft itself: Studio writes a crash report to a file
//! at an internal error, offers it at the next start, and Help > Report a problem builds a bug report
//! the user can read, copy, or open as a prefilled GitHub issue. What leaves the computer is what
//! the user sees in the preview and sends on GitHub's own page. Home folder and user name are
//! replaced before anything is shown.

use eframe::egui;
use std::path::PathBuf;

/// The issue form the report is put into (`.github/ISSUE_TEMPLATE/bug_report.yml`).
const NEW_ISSUE: &str = "https://github.com/Assistance-Systems/fluidcraft/issues/new";
/// A browser address must stay well below the ~8 kB GitHub accepts.
const MAX_URL: usize = 6500;
/// Crash files kept; older ones are deleted.
const KEEP: usize = 5;

/// Where crash reports are written, beside the control and recovery folders.
pub fn crash_dir() -> PathBuf {
    let c = fluidcraft_api::control::control_dir();
    c.parent().map(|p| p.join("crashes")).unwrap_or_else(|| c.join("crashes"))
}

/// Replace the home folder and the user name by `~` and `<user>`, so a path or a message names
/// no one.
pub fn sanitize(text: &str) -> String {
    sanitize_with(text, &private_words())
}

fn private_words() -> Private {
    let mut v: Vec<String> = ["HOME", "USERPROFILE"].iter().filter_map(|k| std::env::var(k).ok()).collect();
    v.retain(|s| s.len() > 3);
    let mut names: Vec<String> = ["USER", "USERNAME", "LOGNAME"].iter().filter_map(|k| std::env::var(k).ok()).collect();
    names.retain(|s| s.len() > 2 && !matches!(s.as_str(), "root" | "user" | "admin"));
    v.sort_by_key(|s| std::cmp::Reverse(s.len()));
    (v, names)
}

/// Home folders (longest first) and bare user names.
type Private = (Vec<String>, Vec<String>);

fn sanitize_with(text: &str, (homes, names): &Private) -> String {
    let mut s = text.to_string();
    for w in homes {
        s = s.replace(w.as_str(), "~");
        s = s.replace(&w.replace('\\', "/"), "~");
    }
    for n in names {
        s = s.replace(n.as_str(), "<user>");
    }
    s
}

/// What is known about the computer, without anything personal.
pub fn system_info() -> String {
    format!("FluidCraft Studio {}, {} {}", env!("CARGO_PKG_VERSION"), std::env::consts::OS, std::env::consts::ARCH)
}

/// The crash report says this of an error that did not close Studio: only the run, the command or
/// the drawing it was in ended ([`fluidcraft_api::guard`]).
const WENT_ON: &str = "FluidCraft went on after it.";

/// Install the panic hook: the crash is written to a file (and the usual message still goes to
/// the console). Called once at the start of `main`, which keeps what it returns: it does the same
/// for an error that comes to the main thread from one of its worker threads.
#[must_use]
pub fn install_panic_hook() -> fluidcraft_api::guard::EndsProgram<impl Fn()> {
    fluidcraft_api::guard::install_hook(|info, ends| {
        let file = write_crash(info, ends);
        if ends {
            show_crash_box(file);
        }
    });
    fluidcraft_api::guard::EndsProgram(|| show_crash_box(latest_crash().map(|c| c.0)))
}

fn write_crash(info: &std::panic::PanicHookInfo<'_>, ends: bool) -> Option<PathBuf> {
    let msg = if let Some(s) = info.payload().downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = info.payload().downcast_ref::<String>() {
        s.clone()
    } else {
        "(no message)".into()
    };
    let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
    let thread = std::thread::current().name().unwrap_or("unnamed").to_string();
    let bt = std::backtrace::Backtrace::force_capture();
    let went_on = if ends { String::new() } else { format!("\n{WENT_ON}") };
    let text = format!("{}\nPanic in thread '{thread}' at {at}\n{msg}{went_on}\n\nBacktrace:\n{bt}\n", system_info());
    let dir = crash_dir();
    if std::fs::create_dir_all(&dir).is_err() {
        return None;
    }
    let stamp = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let file = dir.join(format!("crash-{stamp}.txt"));
    let ok = std::fs::write(&file, sanitize(&text)).is_ok();
    prune(&dir);
    ok.then_some(file)
}

/// Tell the user, in a native message box, that Studio is about to close (without this the window
/// just vanishes). Never panics and never waits for more
/// than a minute; skipped when there is no display.
fn show_crash_box(file: Option<PathBuf>) {
    let place = match &file {
        Some(f) => format!(" A crash file was written to {}.", sanitize(&f.display().to_string())),
        None => String::new(),
    };
    let text = format!(
        "FluidCraft hit an internal error and has to close. Your case is autosaved and will be offered when you start again.{place}"
    );
    let _ = std::panic::catch_unwind(|| {
        #[cfg(target_os = "linux")]
        if std::env::var_os("DISPLAY").is_none() && std::env::var_os("WAYLAND_DISPLAY").is_none() {
            return;
        }
        let (tx, rx) = std::sync::mpsc::channel::<()>();
        let spawned = std::thread::Builder::new().name("crash-box".into()).spawn(move || {
            #[cfg(target_os = "macos")]
            {
                let esc = text.replace('\\', " ").replace('"', "'");
                let _ = std::process::Command::new("osascript")
                    .args(["-e", &format!("display dialog \"{esc}\" with title \"FluidCraft\" buttons {{\"OK\"}} default button 1 with icon stop")])
                    .output();
            }
            #[cfg(not(target_os = "macos"))]
            {
                let _ = rfd::MessageDialog::new()
                    .set_level(rfd::MessageLevel::Error)
                    .set_title("FluidCraft")
                    .set_description(text)
                    .set_buttons(rfd::MessageButtons::Ok)
                    .show();
            }
            let _ = tx.send(());
        });
        if spawned.is_ok() {
            let _ = rx.recv_timeout(std::time::Duration::from_secs(60));
        }
    });
}

fn prune(dir: &std::path::Path) {
    let mut files = crash_files(dir);
    files.sort();
    while files.len() > KEEP {
        let _ = std::fs::remove_file(files.remove(0));
    }
}

fn crash_files(dir: &std::path::Path) -> Vec<PathBuf> {
    std::fs::read_dir(dir)
        .map(|d| d.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "txt")).collect())
        .unwrap_or_default()
}

/// The newest crash report not yet handled, with its file.
pub fn latest_crash() -> Option<(PathBuf, String)> {
    let mut files = crash_files(&crash_dir());
    files.sort();
    let p = files.pop()?;
    let t = std::fs::read_to_string(&p).ok()?;
    Some((p, t))
}

/// Percent-encode for a URL query value.
pub fn encode(s: &str) -> String {
    let mut o = String::with_capacity(s.len() * 2);
    for b in s.bytes() {
        match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => o.push(b as char),
            _ => o.push_str(&format!("%{b:02X}")),
        }
    }
    o
}

/// The prefilled GitHub issue: the description, the version and computer, and `log` cut so the
/// address stays short. The bool says the log was cut.
pub fn issue_url(what: &str, log: &str) -> (String, bool) {
    let head = format!(
        "{NEW_ISSUE}?template=bug_report.yml&title={}&what={}&version={}&system={}&part=Studio%20(desktop%20app)",
        encode("[Studio] "),
        encode(what.trim()),
        encode(env!("CARGO_PKG_VERSION")),
        encode(&format!("{} {}", std::env::consts::OS, std::env::consts::ARCH)),
    );
    let mut room = MAX_URL.saturating_sub(head.len() + "&log=".len());
    let mut cut = false;
    let mut keep = String::new();
    // keep the start of the text (the panic message) and as much more as fits
    for c in log.chars() {
        let e = encode(&c.to_string());
        if e.len() > room {
            cut = true;
            break;
        }
        room -= e.len();
        keep.push(c);
    }
    (format!("{head}&log={}", encode(&keep)), cut)
}

/// The window and its state.
#[derive(Default)]
pub struct BugReport {
    pub open: bool,
    description: String,
    include_log: bool,
    crash: Option<(PathBuf, String)>,
    /// The start-up question about a crash from last time was asked.
    asked: bool,
    note: String,
}

impl BugReport {
    /// At start-up: opens the window if the last run left a crash report.
    pub fn check_for_crash(&mut self) {
        if self.asked {
            return;
        }
        self.asked = true;
        if let Some(c) = latest_crash() {
            self.crash = Some(c);
            self.include_log = true;
            self.open = true;
        }
    }

    pub fn open_new(&mut self) {
        self.open = true;
        self.include_log = true;
        // an internal error of this session, which ended a run or a command
        if self.crash.is_none() {
            self.crash = latest_crash();
        }
    }

    /// The text of the report as the user sees it: what they wrote, the computer, the crash and
    /// the last lines of Studio's log.
    fn text(&self, log: &[String]) -> String {
        let mut t = String::new();
        if !self.description.trim().is_empty() {
            t.push_str(self.description.trim());
            t.push_str("\n\n");
        }
        t.push_str(&system_info());
        t.push('\n');
        if let Some((_, c)) = &self.crash {
            t.push_str("\n--- Crash report ---\n");
            t.push_str(c.trim_end());
            t.push('\n');
        }
        if self.include_log && !log.is_empty() {
            t.push_str("\n--- Last lines of the log ---\n");
            let from = log.len().saturating_sub(40);
            t.push_str(&sanitize(&log[from..].join("\n")));
            t.push('\n');
        }
        t
    }

    pub fn show(&mut self, ctx: &egui::Context, log: &[String]) {
        if !self.open {
            return;
        }
        let mut open = self.open;
        let crashed = self.crash.is_some();
        egui::Window::new("Report a problem").open(&mut open).default_pos([160.0, 140.0]).default_width(560.0).show(ctx, |ui| {
            if let Some((_, c)) = &self.crash {
                let what = if c.contains(WENT_ON) { "FluidCraft hit an internal error." } else { "FluidCraft stopped unexpectedly last time." };
                ui.colored_label(ui.visuals().warn_fg_color, format!("{what} A crash report was saved on this computer."));
            } else {
                ui.label("Something wrong or confusing? Tell us what happened.");
            }
            ui.weak("Nothing is sent from here. You see exactly what would be reported, and send it yourself on GitHub (a free GitHub account is needed), or copy it into an email.");
            ui.add_space(4.0);
            ui.label("What happened, and what did you expect?");
            ui.add(egui::TextEdit::multiline(&mut self.description).desired_rows(4).desired_width(f32::INFINITY));
            ui.checkbox(&mut self.include_log, "Include the last lines of Studio's log");
            let text = self.text(log);
            egui::CollapsingHeader::new("Preview: this is all that is reported").default_open(crashed).show(ui, |ui| {
                egui::ScrollArea::vertical().max_height(220.0).show(ui, |ui| {
                    ui.add(egui::Label::new(egui::RichText::new(&text).monospace().small()).selectable(true));
                });
            });
            ui.weak("Home folder and user name are replaced by ~ and <user>. Add the case file by hand on GitHub if it matters; it is never included here.");
            ui.horizontal(|ui| {
                if ui.button("Open on GitHub").on_hover_text("Opens a prefilled issue in your browser; you can edit it before you send it").clicked() {
                    let log_part = text.split_once("\n--- ").map(|(_, r)| format!("--- {r}")).unwrap_or_default();
                    let (url, cut) = issue_url(&self.description, &log_part);
                    ctx.open_url(egui::OpenUrl::new_tab(url));
                    self.note = if cut { "Opened. The report was long, so it was cut: use Copy report and paste the whole text into the issue.".into() } else { "Opened in your browser.".into() };
                }
                if ui.button("Copy report").clicked() {
                    ctx.copy_text(text.clone());
                    self.note = "Copied.".into();
                }
                if ui.button("Save as file…").clicked() {
                    if let Some(p) = rfd::FileDialog::new().set_file_name("fluidcraft-report.txt").save_file() {
                        self.note = match std::fs::write(&p, &text) {
                            Ok(()) => format!("Saved {}", p.display()),
                            Err(e) => format!("Could not save: {e}"),
                        };
                    }
                }
                if crashed && ui.button("Dismiss crash").on_hover_text("Deletes the saved crash report").clicked() {
                    if let Some((p, _)) = self.crash.take() {
                        let _ = std::fs::remove_file(p);
                    }
                }
            });
            if !self.note.is_empty() {
                ui.weak(&self.note);
            }
        });
        self.open = open;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn home_and_user_are_hidden() {
        let w = (vec!["/home/ola".to_string()], vec!["ola".to_string()]);
        assert_eq!(sanitize_with("at /home/ola/cases/a.toml by ola", &w), "at ~/cases/a.toml by <user>");
    }

    #[test]
    fn windows_home_in_both_slashes() {
        let w = (vec!["C:\\Users\\Ola".to_string()], vec![]);
        assert_eq!(sanitize_with("C:\\Users\\Ola\\x and C:/Users/Ola/y", &w), "~\\x and ~/y");
    }

    #[test]
    fn encoding() {
        assert_eq!(encode("a b&c/ø"), "a%20b%26c%2F%C3%B8");
    }

    #[test]
    fn long_log_is_cut_and_url_stays_short() {
        let log = "x".repeat(20000);
        let (u, cut) = issue_url("it broke", &log);
        assert!(cut);
        assert!(u.len() <= MAX_URL + 10);
        assert!(u.contains("what=it%20broke"));
        let (u, cut) = issue_url("it broke", "short");
        assert!(!cut && u.ends_with("log=short"));
    }
}
