// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tells the user when a newer FluidCraft has been released. At start (and from Settings >
//! Appearance > Check now) Studio asks GitHub for the latest release of the project, once, in a
//! background thread. What leaves the computer is a plain request for a public page: no case, no
//! user name, no identifier, only the program name and version in the User-Agent line, as any
//! browser would send. It can be switched off in Settings. Nothing is downloaded or installed:
//! the note links to the release page.
//!
//! The request is made with the `curl` program that Windows 10 and later, macOS and most Linux
//! installs have, so Studio needs no HTTP library of its own. If curl is missing or there is no
//! network, nothing happens and nothing is shown.

use eframe::egui::{self, RichText};
use fluidcraft_api::guard;
use std::sync::mpsc::{channel, Receiver};

/// The public release information (GitHub's "latest release", never a draft or pre-release).
const LATEST_API: &str = "https://api.github.com/repos/Assistance-Systems/fluidcraft/releases/latest";
/// Where the release page lives when the answer names none.
const RELEASES_PAGE: &str = "https://github.com/Assistance-Systems/fluidcraft/releases/latest";

/// A release that is newer than this program.
#[derive(Clone, Debug, PartialEq)]
pub struct Newer {
    /// Version without the leading `v`.
    pub version: String,
    pub url: String,
}

/// `0.12.0` or `v0.12.0-alpha` to its three numbers; anything else is `None`.
fn parse_version(s: &str) -> Option<(u64, u64, u64)> {
    let s = s.trim().trim_start_matches(['v', 'V']);
    let core = s.split(['-', '+']).next()?;
    let mut it = core.split('.');
    let a = it.next()?.parse().ok()?;
    let b = it.next().unwrap_or("0").parse().ok()?;
    let c = it.next().unwrap_or("0").parse().ok()?;
    if it.next().is_some() {
        return None;
    }
    Some((a, b, c))
}

/// The newer release named by GitHub's answer, if it is newer than `current`.
pub fn newer_from_json(text: &str, current: &str) -> Option<Newer> {
    let j: serde_json::Value = serde_json::from_str(text).ok()?;
    if j["draft"].as_bool() == Some(true) || j["prerelease"].as_bool() == Some(true) {
        return None;
    }
    let tag = j["tag_name"].as_str()?;
    if parse_version(tag)? <= parse_version(current)? {
        return None;
    }
    let url = j["html_url"].as_str().filter(|u| u.starts_with("https://github.com/")).unwrap_or(RELEASES_PAGE);
    Some(Newer { version: tag.trim_start_matches(['v', 'V']).to_string(), url: url.to_string() })
}

/// Ask GitHub (blocking; run it in a thread). `None` on any failure.
fn fetch_latest() -> Option<String> {
    let mut cmd = std::process::Command::new("curl");
    cmd.args(["--silent", "--show-error", "--fail", "--location", "--max-time", "15", "--header", "Accept: application/vnd.github+json", "--user-agent"])
        .arg(format!("FluidCraft-Studio/{}", env!("CARGO_PKG_VERSION")))
        .arg(LATEST_API)
        .stdin(std::process::Stdio::null())
        .stderr(std::process::Stdio::null());
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(0x0800_0000); // CREATE_NO_WINDOW: no console flash
    }
    let out = cmd.output().ok()?;
    if !out.status.success() {
        return None;
    }
    String::from_utf8(out.stdout).ok()
}

/// What Studio keeps about the check.
#[derive(Default)]
pub struct UpdateCheck {
    rx: Option<Receiver<Option<Newer>>>,
    /// A newer release found and not yet dismissed.
    pub found: Option<Newer>,
    /// The user asked (Check now) and wants an answer even when there is nothing new.
    asked: bool,
    /// Answer to "Check now" when nothing new was found or the check failed.
    pub message: Option<String>,
}

impl UpdateCheck {
    /// Start a check unless one runs.
    pub fn start(&mut self, ctx: &egui::Context, asked: bool) {
        if self.rx.is_some() {
            return;
        }
        self.asked = asked;
        self.message = asked.then(|| "Checking for a newer version…".to_string());
        let (tx, rx) = channel();
        self.rx = Some(rx);
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let answer = guard::caught(|| fetch_latest().and_then(|t| newer_from_json(&t, env!("CARGO_PKG_VERSION"))));
            let _ = tx.send(answer.ok().flatten());
            ctx.request_repaint();
        });
    }

    /// Pick up the answer when it has come. `skipped` is the version the user chose to ignore.
    pub fn poll(&mut self, skipped: &str) {
        let Some(rx) = &self.rx else { return };
        let Ok(answer) = rx.try_recv() else { return };
        self.rx = None;
        match answer {
            Some(n) if self.asked || n.version != skipped => {
                self.message = None;
                self.found = Some(n);
            }
            Some(_) => {}
            None => {
                if self.asked {
                    self.message = Some("FluidCraft is up to date, or the check could not reach GitHub.".to_string());
                }
            }
        }
        self.asked = false;
    }

    pub fn running(&self) -> bool {
        self.rx.is_some()
    }

    /// The note in the corner. Returns the version to skip when the user chose that.
    pub fn show(&mut self, ctx: &egui::Context) -> Option<String> {
        let n = self.found.clone()?;
        let mut skip = None;
        let mut close = false;
        egui::Area::new(egui::Id::unique("update_note")).anchor(egui::Align2::RIGHT_BOTTOM, [-16.0, -40.0]).order(egui::Order::Foreground).show(ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.set_max_width(320.0);
                ui.label(RichText::new(format!("FluidCraft {} is out", n.version)).strong());
                ui.label(format!("You have {}. Download the new version to get fixes and new features; your cases keep working.", env!("CARGO_PKG_VERSION")));
                ui.horizontal(|ui| {
                    if ui.button("Download").clicked() {
                        ctx.open_url(egui::OpenUrl::new_tab(&n.url));
                        close = true;
                    }
                    if ui.button("Later").clicked() {
                        close = true;
                    }
                    if ui.button("Skip this version").on_hover_text("Do not remind me about this version again").clicked() {
                        skip = Some(n.version.clone());
                        close = true;
                    }
                });
            });
        });
        if close {
            self.found = None;
        }
        skip
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rel(tag: &str, extra: &str) -> String {
        format!("{{\"tag_name\":\"{tag}\",\"html_url\":\"https://github.com/Assistance-Systems/fluidcraft/releases/tag/{tag}\"{extra}}}")
    }

    #[test]
    fn versions_compare_by_number_not_by_text() {
        assert_eq!(parse_version("v0.12.0"), Some((0, 12, 0)));
        assert_eq!(parse_version("0.9"), Some((0, 9, 0)));
        assert_eq!(parse_version("nonsense"), None);
        assert!(newer_from_json(&rel("v0.12.0", ""), "0.11.0").is_some());
        assert!(newer_from_json(&rel("v0.10.0", ""), "0.9.0").is_some());
        assert!(newer_from_json(&rel("v0.9.0", ""), "0.10.0").is_none());
        assert!(newer_from_json(&rel("v0.12.0", ""), "0.12.0").is_none());
    }

    #[test]
    fn drafts_prereleases_and_garbage_are_ignored() {
        assert!(newer_from_json(&rel("v9.0.0", ",\"prerelease\":true"), "0.1.0").is_none());
        assert!(newer_from_json(&rel("v9.0.0", ",\"draft\":true"), "0.1.0").is_none());
        assert!(newer_from_json("{\"message\":\"Not Found\"}", "0.1.0").is_none());
        assert!(newer_from_json("<html>", "0.1.0").is_none());
        let n = newer_from_json(&rel("v1.0.0", ""), "0.12.0").unwrap();
        assert_eq!(n.version, "1.0.0");
        assert!(n.url.ends_with("v1.0.0"));
        // a link that does not go to GitHub is replaced by the releases page
        let evil = "{\"tag_name\":\"v1.0.0\",\"html_url\":\"https://evil.example/x\"}";
        assert_eq!(newer_from_json(evil, "0.12.0").unwrap().url, RELEASES_PAGE);
    }
}
