// SPDX-License-Identifier: AGPL-3.0-or-later
//! The far field in Studio, below the far-field noise settings: it is computed from the latest
//! run's record in the background (what `acoustics.compute` does, also while the run goes on),
//! then each microphone's levels and its sound: the spectrum in narrow bands (Welch's method,
//! Hann window) or third-octave bands (IEC 61260), with or without A-weighting (IEC 61672-1),
//! and the pressure through time. The highest frequency the run resolves is drawn on the
//! spectrum, with the limit that sets it.

use eframe::egui;
use egui_plot::{Bar, BarChart, GridInput, GridMark, HoverPosition, Legend, Line, Plot, PlotPoints, VLine};
use fluidcraft_acoustics::fwh::Signal;
use fluidcraft_acoustics::{farfield, record, signal};
use fluidcraft_api::{guard, Session};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant, SystemTime};

/// What is plotted.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Show {
    #[default]
    Narrow,
    Bands,
    Pressure,
}

/// A microphone's spectrum, for the far field it was taken from and the settings it was taken
/// with.
#[derive(Clone, Debug, PartialEq)]
struct Key {
    dir: PathBuf,
    time: SystemTime,
    mic: usize,
    blocks: u32,
    skip: f64,
}

type Computed = Result<Arc<(farfield::Spectrum, Signal)>, String>;

/// What the panel keeps between frames, in egui's memory.
#[derive(Default)]
struct View {
    /// The far field being computed: the run's number and the job.
    job: Option<(u32, JoinHandle<Result<farfield::FarField, String>>)>,
    /// What the last computation said (ok, text).
    message: Option<(bool, String)>,
    /// When the runs were last looked at, the latest one with a record and the latest one with
    /// a far field.
    runs: Option<(Instant, Option<(u32, PathBuf)>, Option<(u32, PathBuf)>)>,
    /// The far field shown: its run folder, when it was written, and itself.
    shown: Option<(PathBuf, SystemTime, Arc<farfield::FarField>)>,
    mic: usize,
    show: Show,
    a_weighted: bool,
    log_f: bool,
    spectrum: Option<(Key, Computed)>,
}

/// The far field of the case's far-field noise: compute it, and show its levels and sound.
pub fn results(ui: &mut egui::Ui, session: &Session) {
    let Some(a) = session.case.setup.acoustics.clone() else { return };
    let id = egui::Id::unique("fluidcraft far field");
    let view = ui.data_mut(|d| d.get_temp_mut_or_insert_with(id, || Arc::new(Mutex::new(View { log_f: true, ..View::default() }))).clone());
    let mut v = view.lock().unwrap_or_else(|e| e.into_inner());
    // a finished computation
    if v.job.as_ref().is_some_and(|j| j.1.is_finished()) {
        if let Some((n, job)) = v.job.take() {
            v.message = Some(match job.join() {
                Ok(Ok(f)) => {
                    let loud = f.microphones.iter().map(|m| m.oaspl_db).filter(|x| x.is_finite()).fold(f64::NEG_INFINITY, f64::max);
                    (true, format!("run {n}: the sound at {} microphones, the loudest {loud:.1} dB", f.microphones.len()))
                }
                Ok(Err(e)) => (false, e),
                Err(_) => (false, "the computation stopped unexpectedly".into()),
            });
            v.runs = None;
        }
    }
    if v.job.is_some() {
        ui.ctx().request_repaint_after(Duration::from_millis(250));
    }
    // the runs, looked at every few seconds
    if v.runs.as_ref().is_none_or(|r| r.0.elapsed() > Duration::from_secs(3)) {
        let runs = session.runs_newest_first();
        let rec = runs.iter().find(|r| !record::sources(&r.1).is_empty()).cloned();
        let ff = runs.iter().find(|r| r.1.join(record::DIR).join(farfield::FILE).is_file()).cloned();
        v.runs = Some((Instant::now(), rec, ff));
    }
    let (rec, ff) = v.runs.as_ref().map(|r| (r.1.clone(), r.2.clone())).unwrap_or_default();

    ui.add_space(8.0);
    ui.separator();
    ui.strong("Far field");
    crate::app::in_row(ui, |ui| {
        let running = v.job.is_some();
        let can = rec.is_some() && !running && !a.receivers.is_empty() && !a.sources.is_empty();
        let b = ui.add_enabled(can, egui::Button::new("Compute far field"));
        let b = if rec.is_none() {
            b.on_disabled_hover_text("No run has recorded the source surfaces yet: run the case transient on the finite-volume solver")
        } else if a.receivers.is_empty() {
            b.on_disabled_hover_text("Add a receiver first (right-click Far-field noise)")
        } else {
            b.on_hover_text("From the latest run's record, also while it runs, at the case's receivers: they can be changed after the run. (STAR-CCM+: FW-H receivers; Fluent: Acoustic signals > Compute)")
        };
        if b.clicked() {
            if let Some((n, dir)) = rec.clone() {
                let set = a.clone();
                v.job = Some((n, std::thread::spawn(move || guard::attempt(|| farfield::compute(&dir, &set, None, None)))));
                v.message = None;
            }
        }
        if running {
            ui.spinner();
            ui.weak("computing the sound at the microphones…");
        }
    });
    if let Some((ok, m)) = &v.message {
        let c = if *ok { crate::preflight::OK } else { crate::preflight::ERR };
        ui.colored_label(c, m);
    }
    let Some((n, dir)) = ff else {
        ui.weak(match rec {
            Some((r, _)) => format!("Run {r} has recorded the source surfaces: compute the far field."),
            None => "Run the case transient: it records the source surfaces, and the far field is computed from that.".into(),
        });
        return;
    };
    if let Some((r, _)) = &rec {
        if *r > n {
            ui.weak(format!("Run {r} has a newer record than this far field (run {n}): compute it again."));
        }
    }
    let file = dir.join(record::DIR).join(farfield::FILE);
    let time = std::fs::metadata(&file).and_then(|m| m.modified()).unwrap_or(SystemTime::UNIX_EPOCH);
    if v.shown.as_ref().is_none_or(|s| s.0 != dir || s.1 != time) {
        match farfield::read(&dir) {
            Ok(f) => {
                v.shown = Some((dir.clone(), time, Arc::new(f)));
                v.mic = 0;
            }
            Err(e) => {
                ui.colored_label(crate::preflight::ERR, e);
                return;
            }
        }
    }
    let Some(f) = v.shown.as_ref().map(|s| s.2.clone()) else { return };
    if f.microphones.is_empty() {
        ui.weak("This far field has no microphones.");
        return;
    }
    v.mic = v.mic.min(f.microphones.len() - 1);
    resolution(ui, &f);
    for note in &f.notes {
        ui.weak(note);
    }
    ui.add_space(4.0);
    // the microphone
    let mut mic = v.mic;
    egui::ComboBox::from_id_salt("far field microphone").width(260.0).selected_text(label(&f.microphones[mic])).show_ui(ui, |ui| {
        for (k, m) in f.microphones.iter().enumerate() {
            ui.selectable_value(&mut mic, k, label(m));
        }
    });
    v.mic = mic;
    let m = &f.microphones[mic];
    let wide = ui.clip_rect().width();
    egui::Grid::new("far field levels").num_columns(2).max_col_width(wide).striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
        let row = |ui: &mut egui::Ui, k: &str, t: String| {
            crate::app::field(ui, k);
            ui.label(t);
            ui.end_row();
        };
        row(ui, "Position", crate::quantity::point(m.position));
        row(ui, "Sound pressure level", format!("{:.1} dB  ({:.1} dB(A)) re {}", m.oaspl_db, m.oaspl_a_db, pressure(f.reference_pressure)));
        row(ui, "Loudest line", format!("{:.1} Hz at {:.1} dB", m.peak_hz, m.peak_db));
        row(ui, "RMS pressure", format!("{:.4e} Pa", m.p_rms_pa));
    });
    crate::app::in_row(ui, |ui| {
        ui.selectable_value(&mut v.show, Show::Narrow, "Spectrum").on_hover_text("Narrow-band levels: the power in each line of the spectrum (Welch's method, Hann window)");
        ui.selectable_value(&mut v.show, Show::Bands, "Third octaves").on_hover_text("The spectrum in third-octave bands (IEC 61260)");
        ui.selectable_value(&mut v.show, Show::Pressure, "Pressure").on_hover_text("The acoustic pressure through time, with its thickness and loading parts");
        if v.show != Show::Pressure {
            ui.checkbox(&mut v.a_weighted, "A-weighted");
            ui.checkbox(&mut v.log_f, "Log frequency");
        }
    });
    // the spectrum and signal, read once for each microphone and setting
    let key = Key { dir: dir.clone(), time, mic, blocks: a.spectrum.blocks, skip: a.spectrum.skip };
    if v.spectrum.as_ref().is_none_or(|s| s.0 != key) {
        let got = farfield::read_signal(&dir, mic).and_then(|sig| farfield::spectrum(&sig, f.reference_pressure, key.blocks, key.skip).map(|sp| Arc::new((sp, sig))));
        v.spectrum = Some((key, got));
    }
    let got = match v.spectrum.as_ref().map(|s| &s.1) {
        Some(Ok(x)) => x.clone(),
        Some(Err(e)) => {
            ui.colored_label(crate::preflight::ERR, e);
            return;
        }
        None => return,
    };
    let (sp, sig) = (&got.0, &got.1);
    match v.show {
        Show::Narrow => narrow(ui, sp, f.reference_pressure, f.resolution.highest_hz, v.a_weighted, v.log_f),
        Show::Bands => bands(ui, sp, f.reference_pressure, v.a_weighted, v.log_f),
        Show::Pressure => pressure_plot(ui, sig),
    }
    ui.weak(format!(
        "{} blocks of {} samples, lines {:.3} Hz apart; the spectrum's levels: {:.1} dB, {:.1} dB(A). Blocks and the start left out are set above.",
        sp.psd.blocks, sp.psd.block_len, sp.psd.df, sp.oaspl_db, sp.oaspl_a_db
    ));
}

/// A microphone in the picker: its name and level.
fn label(m: &farfield::Microphone) -> String {
    format!("{}  ({:.1} dB)", m.name, m.oaspl_db)
}

/// A reference pressure in µPa.
fn pressure(p: f64) -> String {
    format!("{} µPa", p * 1e6)
}

/// The frequencies the result can be trusted at, and the limit that sets them.
fn resolution(ui: &mut egui::Ui, f: &farfield::FarField) {
    let r = &f.resolution;
    let mut limits =
        vec![(r.nyquist_hz, "half the recording rate (Nyquist)"), (r.record_limit_hz, "8 samples a period of the record"), (r.time_step_limit_hz, "20 time steps a period")];
    if let Some(m) = r.mesh_limit_hz {
        limits.push((m, "20 cells a wavelength at the source surfaces"));
    }
    let why = limits.iter().filter(|l| l.0.is_finite()).min_by(|a, b| a.0.total_cmp(&b.0)).map_or("", |l| l.1);
    crate::app::field(ui, "Highest frequency of interest").on_hover_text("The highest frequency this run resolves");
    ui.label(format!("Resolved up to {:.0} Hz ({why}); lines {:.3} Hz apart from a {:.4} s record in {} blocks.", r.highest_hz, r.df_hz, r.record_s, r.blocks));
}

/// x of a frequency on the axis: log10(f) on a log axis.
fn fx(f: f64, log: bool) -> f64 {
    if log {
        f.max(1e-9).log10()
    } else {
        f
    }
}

/// Grid lines at 1–9 × 10^k on a log10 axis (heavier at the decades).
fn log_marks(input: GridInput) -> Vec<GridMark> {
    let (lo, hi) = input.bounds;
    if !(lo.is_finite() && hi.is_finite()) || hi - lo > 12.0 {
        return vec![];
    }
    let mut v = vec![];
    for d in (lo.floor() as i32)..=(hi.ceil() as i32) {
        for k in 1..10 {
            let x = d as f64 + (k as f64).log10();
            if (lo..=hi).contains(&x) {
                v.push(GridMark { value: x, step_size: if k == 1 { 1.0 } else { 0.1 } });
            }
        }
    }
    v
}

/// A frequency for an axis label: "50", "2k".
fn hz(f: f64) -> String {
    if f >= 1000.0 {
        format!("{}k", signal_round(f / 1000.0))
    } else {
        signal_round(f)
    }
}

fn signal_round(x: f64) -> String {
    let s = format!("{x:.2}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// A plot of level against frequency, the frequency axis log or not.
fn level_plot(id: &str, log: bool) -> Plot<'static> {
    let p = Plot::new(id).grid_spacing(crate::plotview::GRID).height(240.0).legend(Legend::default()).allow_scroll(false).y_axis_label("level [dB]");
    if !log {
        return p.x_axis_label("frequency [Hz]");
    }
    p.x_axis_label("frequency [Hz]")
        .x_grid_spacer(log_marks)
        .x_axis_formatter(|m, _| {
            let f = 10f64.powf(m.value);
            let k = (f / 10f64.powf(m.value.floor())).round();
            if [1.0, 2.0, 5.0].contains(&k) {
                hz(f)
            } else {
                String::new()
            }
        })
        .label_formatter(|pos: &HoverPosition<'_>| {
            Some(match pos {
                HoverPosition::NearDataPoint { plot_name, position, .. } => format!("{plot_name}\n{:.1} Hz\n{:.1} dB", 10f64.powf(position.x), position.y),
                HoverPosition::Elsewhere { position } => format!("{:.1} Hz\n{:.1} dB", 10f64.powf(position.x), position.y),
            })
        })
}

/// The narrow-band spectrum: each line's level (with A-weighting if asked), and the highest
/// resolved frequency.
fn narrow(ui: &mut egui::Ui, sp: &farfield::Spectrum, p_ref: f64, highest: f64, a_weighted: bool, log: bool) {
    let df = sp.psd.df;
    let lines: Vec<(f64, f64)> = sp.psd.freq.iter().copied().zip(sp.psd.density.iter().copied()).skip(1).collect();
    let lines = signal::thin(&lines, 4096);
    let pts: Vec<[f64; 2]> = lines
        .iter()
        .map(|(f, g)| {
            let w = if a_weighted { signal::a_weighting(*f) } else { 0.0 };
            [fx(*f, log), signal::level(g * df, p_ref) + w]
        })
        .filter(|p| p[1].is_finite())
        .collect();
    let name = if a_weighted { "dB(A) per line" } else { "dB per line" };
    level_plot("far field spectrum", log).show(ui, |p| {
        p.line(Line::new(name, PlotPoints::from(pts)));
        if highest.is_finite() && highest > 0.0 {
            p.vline(VLine::new("highest resolved frequency", fx(highest, log)));
        }
    });
}

/// The third-octave bands' levels (with A-weighting if asked).
fn bands(ui: &mut egui::Ui, sp: &farfield::Spectrum, p_ref: f64, a_weighted: bool, log: bool) {
    let bars: Vec<Bar> = sp
        .bands
        .iter()
        .filter_map(|b| {
            let ms = if a_weighted { b.mean_square_a } else { b.mean_square };
            let l = signal::level(ms, p_ref);
            l.is_finite().then(|| {
                let (x0, x1) = (fx(b.lower, log), fx(b.upper, log));
                Bar::new(0.5 * (x0 + x1), l).width(0.9 * (x1 - x0)).name(format!("{} Hz", b.nominal))
            })
        })
        .collect();
    let name = if a_weighted { "third octaves, dB(A)" } else { "third octaves, dB" };
    level_plot("far field bands", log).show(ui, |p| p.bar_chart(BarChart::new(name, bars)));
}

/// The pressure through time, and its thickness and loading parts.
fn pressure_plot(ui: &mut egui::Ui, sig: &Signal) {
    let idx = signal::thin(&(0..sig.len()).collect::<Vec<_>>(), 4000);
    let series = |v: &[f64]| -> Vec<[f64; 2]> { idx.iter().map(|k| [sig.time(*k), v[*k]]).collect() };
    Plot::new("far field pressure")
        .grid_spacing(crate::plotview::GRID)
        .height(240.0)
        .legend(Legend::default())
        .allow_scroll(false)
        .x_axis_label("reception time [s]")
        .y_axis_label("acoustic pressure [Pa]")
        .show(ui, |p| {
            p.line(Line::new("pressure", PlotPoints::from(series(&sig.p))));
            p.line(Line::new("thickness", PlotPoints::from(series(&sig.thickness))));
            p.line(Line::new("loading", PlotPoints::from(series(&sig.loading))));
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The log axis has its grid at 1–9 × 10^k and labels at 1, 2 and 5.
    #[test]
    fn log_frequency_axis() {
        let m = log_marks(GridInput { bounds: (1.0, 3.0), base_step_size: 0.01 });
        assert_eq!(m.len(), 19);
        assert_eq!(m.iter().filter(|g| g.step_size == 1.0).count(), 3);
        assert_eq!((hz(20.0), hz(2000.0), hz(1250.0)), ("20".to_string(), "2k".to_string(), "1.25k".to_string()));
        assert!((fx(1000.0, true) - 3.0).abs() < 1e-12 && fx(1000.0, false) == 1000.0);
    }
}
