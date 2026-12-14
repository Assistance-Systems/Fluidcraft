// SPDX-License-Identifier: AGPL-3.0-or-later
//! From a run's surface record to the sound at the case's receivers: the acoustic pressure at
//! every microphone (Ffowcs Williams–Hawkings or Curle, see [`crate::fwh`]), its levels and
//! spectra, and what the record and the run can resolve.
//!
//! The result goes in the run folder next to the record: `acoustics/farfield.json` (the
//! summary: levels at each microphone, the frequency range, notes) and
//! `acoustics/signals.bin` (each microphone's pressure: reception time of the first sample and
//! the spacing as f64, the sample count as u64, then the pressure, its thickness and its
//! loading part as f32 each, little-endian). Spectra are made from the signals when asked, with
//! the case's spectrum settings at that time, so changing them needs no new far-field run.
//!
//! **What is resolved.** The record's sampling rate sets the Nyquist frequency `1/(2 Δt_s)`;
//! FW-H's time derivatives and the interpolation to reception times are within about 1 % up to
//! 8 samples a period, `1/(8 Δt_s)`. The run itself resolves a wave over about 20 time steps
//! and 20 cells of a second-order scheme (Tam & Webb 1993, J. Comput. Phys. 107, 262–281;
//! Colonius & Lele 2004, Prog. Aerosp. Sci. 40, 345–416): `1/(20 Δt)`; through the cells round
//! a permeable surface, where the sound itself must cross the mesh, `c₀/(20 Δx)`; on walls,
//! where the flow's pressure patterns are carried past at about the stream's speed,
//! `|U|/(20 Δx)`. The frequency resolution is the Welch block's, `Δf = f_s / L`.

use crate::fwh::{self, Medium, Signal, V3};
use crate::record;
use crate::signal::{self, Band, Psd};
use fluidcraft_case::acoustics::{AcousticMethod, Acoustics};
use serde::{Deserialize, Serialize};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

pub const FILE: &str = "farfield.json";
pub const SIGNALS: &str = "signals.bin";
const MAGIC: &[u8; 4] = b"FCAS";
const VERSION: u32 = 1;
/// Points per wavelength and time steps per period a second-order scheme needs.
pub const POINTS_PER_WAVE: f64 = 20.0;
/// Samples per period for FW-H's derivatives and interpolation to stay within about 1 %.
pub const SAMPLES_PER_PERIOD: f64 = 8.0;

/// The longest time step that resolves the highest frequency of interest of the case's
/// far-field noise ([`POINTS_PER_WAVE`] steps a period; Tam & Webb 1993), for a run whose time
/// step is automatic; None without sources or a highest frequency.
pub fn auto_time_step(a: Option<&Acoustics>) -> Option<f64> {
    let a = a.filter(|a| !a.sources.is_empty())?;
    a.max_frequency.filter(|f| f.is_finite() && *f > 0.0).map(|f| 1.0 / (POINTS_PER_WAVE * f))
}

/// One source's part in a far-field result.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SourceInfo {
    pub name: String,
    pub panels: usize,
    pub permeable: bool,
    pub moving: bool,
    pub samples: usize,
    pub from_s: f64,
    pub to_s: f64,
}

/// The levels at one microphone.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Microphone {
    pub receiver: String,
    pub name: String,
    pub position: V3,
    /// Reception time of the first sample, s, and the number of samples.
    pub t0_s: f64,
    pub samples: usize,
    /// Root-mean-square acoustic pressure, Pa, and the overall levels, dB and dB(A).
    pub p_rms_pa: f64,
    pub oaspl_db: f64,
    pub oaspl_a_db: f64,
    /// The loudest narrow band: its frequency, Hz, and its level, dB.
    pub peak_hz: f64,
    pub peak_db: f64,
}

/// The frequencies the result can be trusted at.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Resolution {
    /// The record's sample spacing, s, and the run's time step, s.
    pub sample_interval_s: f64,
    pub time_step_s: f64,
    /// Half the sampling rate: nothing above it is resolved at all, Hz.
    pub nyquist_hz: f64,
    /// 8 samples a period of the record, Hz.
    pub record_limit_hz: f64,
    /// 20 time steps a period, Hz.
    pub time_step_limit_hz: f64,
    /// 20 cells a wavelength at the source surfaces (permeable: of the sound; walls: of the
    /// flow's pressure patterns carried at the stream's speed), Hz; None when unknown.
    pub mesh_limit_hz: Option<f64>,
    /// The lowest of the limits above, Hz.
    pub highest_hz: f64,
    /// Length of the receivers' records, s, and the spectra's line spacing (frequency
    /// resolution), Hz, with the blocks averaged and their length in samples.
    pub record_s: f64,
    pub df_hz: f64,
    pub blocks: usize,
    pub block_len: usize,
}

/// A far-field result.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FarField {
    pub version: u32,
    pub method: AcousticMethod,
    pub speed_of_sound: f64,
    pub density: f64,
    pub mean_flow: V3,
    pub reference_pressure: f64,
    pub blocks: u32,
    pub skip_s: f64,
    pub sources: Vec<SourceInfo>,
    pub microphones: Vec<Microphone>,
    pub resolution: Resolution,
    pub notes: Vec<String>,
}

/// A spectrum of a microphone's pressure.
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum {
    pub psd: Psd,
    pub bands: Vec<Band>,
    /// Mean square of the record (skip left out), Pa², and its levels.
    pub mean_square: f64,
    pub oaspl_db: f64,
    pub oaspl_a_db: f64,
}

/// The spectrum of `sig` with its first `skip` s of reception time left out, by Welch's method
/// in `blocks` blocks; the third-octave bands from 10 Hz (or the line spacing) up to the
/// Nyquist frequency.
pub fn spectrum(sig: &Signal, p_ref: f64, blocks: u32, skip: f64) -> Result<Spectrum, String> {
    let first = if skip > 0.0 { ((skip / sig.dt).ceil() as usize).min(sig.len()) } else { 0 };
    let x = &sig.p[first..];
    let psd = signal::welch(x, 1.0 / sig.dt, blocks)
        .ok_or_else(|| format!("the microphone's record holds {} samples after the {skip} s left out; a spectrum needs 16 at least: run longer or leave out less", x.len()))?;
    let ms = signal::mean_square(x);
    let bands = signal::third_octaves(&psd, psd.df.max(10.0), psd.nyquist());
    let oaspl_a_db = signal::level(psd.weighted_mean_square(signal::a_weighting), p_ref);
    Ok(Spectrum { oaspl_db: signal::level(ms, p_ref), oaspl_a_db, mean_square: ms, psd, bands })
}

/// Cubic Lagrange interpolation of an evenly sampled signal at `t` (None outside it).
fn interpolate(t0: f64, dt: f64, v: &[f64], t: f64) -> Option<f64> {
    let n = v.len();
    if n < 4 {
        return None;
    }
    let x = (t - t0) / dt;
    if x < -1e-9 || x > (n - 1) as f64 + 1e-9 {
        return None;
    }
    let i = (x.floor() as isize - 1).clamp(0, n as isize - 4) as usize;
    let mut s = 0.0;
    for m in 0..4 {
        let mut w = 1.0;
        for l in 0..4 {
            if l != m {
                w *= (x - (i + l) as f64) / ((i + m) as f64 - (i + l) as f64);
            }
        }
        s += w * v[i + m];
    }
    Some(s)
}

/// Adds the sources' signals at a microphone on the times all of them cover.
fn add_up(parts: &[&Signal]) -> Signal {
    let Some(first) = parts.first() else { return Signal::default() };
    if parts.len() == 1 {
        return (*first).clone();
    }
    let dt = first.dt;
    let start = parts.iter().map(|s| s.t0).fold(f64::NEG_INFINITY, f64::max);
    let end = parts.iter().map(|s| s.time(s.len().saturating_sub(1))).fold(f64::INFINITY, f64::min);
    // the first source's sample times inside the common span
    let k0 = ((start - first.t0) / dt - 1e-9).ceil().max(0.0) as usize;
    let mut out = Signal { t0: first.time(k0), dt, ..Signal::default() };
    let mut k = k0;
    while k < first.len() && first.time(k) <= end + 1e-9 * dt {
        let t = first.time(k);
        let (mut p, mut th, mut lo) = (0.0, 0.0, 0.0);
        for s in parts {
            p += interpolate(s.t0, s.dt, &s.p, t).unwrap_or(0.0);
            th += interpolate(s.t0, s.dt, &s.thickness, t).unwrap_or(0.0);
            lo += interpolate(s.t0, s.dt, &s.loading, t).unwrap_or(0.0);
        }
        out.p.push(p);
        out.thickness.push(th);
        out.loading.push(lo);
        k += 1;
    }
    out
}

/// The far field of the run in `run` from its surface record, with the case's acoustics `a`
/// (method, medium, receivers, spectrum settings), over the source times from `from` to `to`
/// (s, both optional). Writes `farfield.json` and `signals.bin` in the run's `acoustics`
/// folder. Errors: no record, no microphone, a record too short.
pub fn compute(run: &Path, a: &Acoustics, from: Option<f64>, to: Option<f64>) -> Result<FarField, String> {
    let dirs = record::sources(run);
    if dirs.is_empty() {
        return Err(format!(
            "run {} has no far-field record: a transient run of a case with acoustics sources makes one (the case's acoustics: add a source surface, then run)",
            run.display()
        ));
    }
    let mics = a.microphones();
    if mics.is_empty() {
        return Err("the case has no receiver: add one (acoustics.receiver) where the sound is to be heard".into());
    }
    let positions: Vec<V3> = mics.iter().map(|m| m.2).collect();
    let medium = Medium { c0: a.speed_of_sound.value, rho0: a.density.value, flow: a.mean_flow.value };
    let mut notes = vec![];
    let mut sources = vec![];
    let mut per_source: Vec<Vec<Signal>> = vec![];
    let (mut dt_record, mut time_step) = (0.0, 0.0);
    let mut mesh_limit: Option<f64> = None;
    for dir in &dirs {
        let (h, mut s) = record::read(dir, from, to)?;
        if a.method == AcousticMethod::Curle && h.permeable {
            notes.push(format!("\"{}\" is a permeable surface: Curle's compact dipole takes walls only, so it is left out", h.name));
            continue;
        }
        if let Some(n) = record::make_even(&mut s) {
            notes.push(format!("\"{}\": {n}", h.name));
        }
        notes.extend(h.notes.iter().map(|n| format!("\"{}\" (recorded): {n}", h.name)));
        let k = s.times.len();
        if k < 2 {
            return Err(format!("the record of \"{}\" holds {k} sample{} in the time asked for: run longer, or widen from_s/to_s", h.name, if k == 1 { "" } else { "s" }));
        }
        let signals = match a.method {
            AcousticMethod::Fwh => fwh::solve(&s, &medium, &positions),
            AcousticMethod::Curle => {
                if h.moving {
                    notes.push(format!("\"{}\" moves: Curle's dipole stays at the walls' centre at the start; FW-H follows moving walls", h.name));
                }
                let (force, centre) = fwh::wall_force(&s);
                fwh::curle(&s.times, &force, centre, &medium, &positions)
            }
        }
        .map_err(|e| format!("\"{}\": {e}", h.name))?;
        dt_record = (s.times[k - 1] - s.times[0]) / (k - 1) as f64;
        time_step = h.time_step;
        let speed = (medium.flow[0].powi(2) + medium.flow[1].powi(2) + medium.flow[2].powi(2)).sqrt();
        let limit = if h.permeable {
            (h.cell_size_max > 0.0).then(|| medium.c0 / (POINTS_PER_WAVE * h.cell_size_max))
        } else {
            (h.cell_size_mean > 0.0 && speed > 0.0).then(|| speed / (POINTS_PER_WAVE * h.cell_size_mean))
        };
        if let Some(l) = limit {
            mesh_limit = Some(mesh_limit.map_or(l, |m: f64| m.min(l)));
        }
        sources.push(SourceInfo { name: h.name.clone(), panels: h.panels, permeable: h.permeable, moving: h.moving, samples: k, from_s: s.times[0], to_s: s.times[k - 1] });
        per_source.push(signals);
    }
    if per_source.is_empty() {
        return Err("no source left to compute: Curle's compact dipole takes walls sources only (or switch the method to FW-H)".into());
    }
    let signals: Vec<Signal> = (0..mics.len()).map(|m| add_up(&per_source.iter().map(|v| &v[m]).collect::<Vec<_>>())).collect();
    let p_ref = a.reference_pressure.value;
    let mut microphones = vec![];
    let mut first_psd: Option<Psd> = None;
    for ((receiver, name, position), sig) in mics.iter().zip(&signals) {
        let sp = spectrum(sig, p_ref, a.spectrum.blocks, a.spectrum.skip).map_err(|e| format!("{name}: {e}"))?;
        let peak = sp.psd.density.iter().enumerate().skip(1).max_by(|x, y| x.1.total_cmp(y.1)).map_or(0, |p| p.0);
        microphones.push(Microphone {
            receiver: receiver.clone(),
            name: name.clone(),
            position: *position,
            t0_s: sig.t0,
            samples: sig.len(),
            p_rms_pa: sp.mean_square.sqrt(),
            oaspl_db: sp.oaspl_db,
            oaspl_a_db: sp.oaspl_a_db,
            peak_hz: sp.psd.freq.get(peak).copied().unwrap_or(0.0),
            peak_db: signal::level(sp.psd.density.get(peak).copied().unwrap_or(0.0) * sp.psd.df, p_ref),
        });
        first_psd.get_or_insert(sp.psd);
    }
    let psd = first_psd.expect("one microphone at least");
    let nyquist = 0.5 / dt_record;
    let record_limit = 1.0 / (SAMPLES_PER_PERIOD * dt_record);
    let time_step_limit = if time_step > 0.0 { 1.0 / (POINTS_PER_WAVE * time_step) } else { f64::INFINITY };
    let highest = [nyquist, record_limit, time_step_limit, mesh_limit.unwrap_or(f64::INFINITY)].into_iter().fold(f64::INFINITY, f64::min);
    let record_s = signals.iter().map(|s| s.dt * s.len().saturating_sub(1) as f64).fold(f64::INFINITY, f64::min);
    if let Some(f) = a.max_frequency.filter(|f| *f > highest) {
        notes.push(format!("the highest frequency of interest ({f:.0} Hz) is above what this run resolves ({highest:.0} Hz): see the resolution"));
    }
    let resolution = Resolution {
        sample_interval_s: dt_record,
        time_step_s: time_step,
        nyquist_hz: nyquist,
        record_limit_hz: record_limit,
        time_step_limit_hz: time_step_limit,
        mesh_limit_hz: mesh_limit,
        highest_hz: highest,
        record_s,
        df_hz: psd.df,
        blocks: psd.blocks,
        block_len: psd.block_len,
    };
    let result = FarField {
        version: VERSION,
        method: a.method,
        speed_of_sound: medium.c0,
        density: medium.rho0,
        mean_flow: medium.flow,
        reference_pressure: p_ref,
        blocks: a.spectrum.blocks,
        skip_s: a.spectrum.skip,
        sources,
        microphones,
        resolution,
        notes,
    };
    write(run, &result, &signals).map_err(|e| format!("the far field could not be written in {}: {e}", run.join(record::DIR).display()))?;
    Ok(result)
}

fn write(run: &Path, f: &FarField, signals: &[Signal]) -> std::io::Result<()> {
    let dir = run.join(record::DIR);
    std::fs::create_dir_all(&dir)?;
    let mut b = std::io::BufWriter::new(std::fs::File::create(dir.join(SIGNALS))?);
    b.write_all(MAGIC)?;
    b.write_all(&VERSION.to_le_bytes())?;
    b.write_all(&(signals.len() as u32).to_le_bytes())?;
    for s in signals {
        b.write_all(&s.t0.to_le_bytes())?;
        b.write_all(&s.dt.to_le_bytes())?;
        b.write_all(&(s.len() as u64).to_le_bytes())?;
        for v in s.p.iter().chain(&s.thickness).chain(&s.loading) {
            b.write_all(&(*v as f32).to_le_bytes())?;
        }
    }
    b.flush()?;
    std::fs::write(dir.join(FILE), serde_json::to_vec_pretty(f).map_err(std::io::Error::other)?)
}

/// The far-field result of a run, when one was computed.
pub fn read(run: &Path) -> Result<FarField, String> {
    let path = run.join(record::DIR).join(FILE);
    let b = std::fs::read(&path).map_err(|_| format!("run {} has no far-field result: compute it first (acoustics.compute)", run.display()))?;
    serde_json::from_slice(&b).map_err(|e| format!("{} is not a far-field result: {e}", path.display()))
}

/// The pressure at microphone `index` (from 0) of a run's far-field result.
pub fn read_signal(run: &Path, index: usize) -> Result<Signal, String> {
    let path: PathBuf = run.join(record::DIR).join(SIGNALS);
    let bad = || format!("{} is not a far-field signal file", path.display());
    let mut f = std::io::BufReader::new(std::fs::File::open(&path).map_err(|_| format!("run {} has no far-field result: compute it first (acoustics.compute)", run.display()))?);
    let mut head = [0u8; 12];
    f.read_exact(&mut head).map_err(|_| bad())?;
    if &head[..4] != MAGIC {
        return Err(bad());
    }
    let count = u32::from_le_bytes(head[8..12].try_into().expect("4 bytes")) as usize;
    if index >= count {
        return Err(format!("the far-field result has {count} microphones; there is no number {}", index + 1));
    }
    for k in 0..=index {
        let mut h = [0u8; 24];
        f.read_exact(&mut h).map_err(|_| bad())?;
        let t0 = f64::from_le_bytes(h[..8].try_into().expect("8 bytes"));
        let dt = f64::from_le_bytes(h[8..16].try_into().expect("8 bytes"));
        let n = u64::from_le_bytes(h[16..24].try_into().expect("8 bytes")) as usize;
        let mut v = vec![0u8; 12 * n];
        f.read_exact(&mut v).map_err(|_| bad())?;
        if k == index {
            let all: Vec<f64> = v.as_chunks::<4>().0.iter().map(|c| f32::from_le_bytes(*c) as f64).collect();
            return Ok(Signal { t0, dt, p: all[..n].to_vec(), thickness: all[n..2 * n].to_vec(), loading: all[2 * n..].to_vec() });
        }
    }
    Err(bad())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analytic::{Field, Monopole};
    use crate::record::{Geometry, Header, Sample, Writer};
    use fluidcraft_case::acoustics::{Receiver, ReceiverShape};
    use fluidcraft_case::Resolved;

    /// A monopole's flow recorded on a permeable sphere gives, at a receiver 10 m away, its
    /// own level and tone; the result and the signal read back from the run folder.
    #[test]
    fn a_recorded_monopole_is_heard_at_its_level() {
        let run = std::env::temp_dir().join(format!("fluidcraft-acoustics-farfield-{}", std::process::id()));
        let (c0, rho0, f) = (340.0, 1.2, 200.0);
        let omega = 2.0 * std::f64::consts::PI * f;
        let mono = Monopole { centre: [0.0; 3], q: 4.0 * std::f64::consts::PI / (rho0 * omega), omega, c0, rho0 };
        let set = crate::geometry::sphere([0.0; 3], 0.5, 0.06);
        let dt = 1.0 / (f * 20.0);
        let g = Geometry { area: set.area.clone(), centre: set.centre.clone(), normal: set.normal.clone() };
        let header = Header {
            version: 1,
            name: "Sphere".into(),
            permeable: true,
            moving: false,
            density: true,
            panels: 0,
            p_shift: 0.0,
            u_shift: [0.0; 3],
            rho0,
            time_step: dt / 4.0,
            every: 4,
            chunk_samples: 0,
            patches: vec![],
            cell_size_max: 0.01,
            cell_size_mean: 0.01,
            notes: vec![],
        };
        let mut w = Writer::create(&run.join("acoustics/01-sphere"), header, &g).unwrap();
        for k in 0..800 {
            let t = k as f64 * dt;
            let v: Vec<(f64, V3, f64)> = set.centre.iter().map(|x| mono.at(*x, t)).collect();
            let p: Vec<f32> = v.iter().map(|x| x.0 as f32).collect();
            let rho: Vec<f32> = v.iter().map(|x| x.2 as f32).collect();
            let u: Vec<[f32; 3]> = v.iter().map(|x| x.1.map(|c| c as f32)).collect();
            w.push(&Sample { time: t, p: &p, rho: Some(&rho), u: Some(&u), centre: None, normal: None }).unwrap();
        }
        w.flush().unwrap();
        let a = Acoustics {
            receivers: vec![Receiver { name: "Mic".into(), shape: ReceiverShape::Point { position: [0.0, 0.0, 10.0] } }],
            speed_of_sound: Resolved::user(c0),
            density: Resolved::user(rho0),
            max_frequency: Some(2000.0),
            ..Acoustics::default()
        };
        let r = compute(&run, &a, None, None).unwrap();
        // p = ρ q ω / (4π r) = 0.1 Pa amplitude at 10 m: 20 log10(0.1/√2 / 20 µPa) = 70.97 dB
        let want = signal::level(0.01 / 2.0, 20e-6);
        let m = &r.microphones[0];
        assert!((m.oaspl_db - want).abs() < 0.1, "{} vs {want}", m.oaspl_db);
        assert!((m.peak_hz - f).abs() <= r.resolution.df_hz, "{}", m.peak_hz);
        assert_eq!(r.resolution.nyquist_hz, 0.5 / dt);
        assert!((r.resolution.time_step_limit_hz - 1.0 / (20.0 * dt / 4.0)).abs() < 1e-6);
        assert!((r.resolution.highest_hz - f * 20.0 / 8.0).abs() < 1e-6, "{:?}", r.resolution);
        assert!(r.notes.iter().any(|n| n.contains("2000 Hz")), "{:?}", r.notes);
        assert_eq!(read(&run).unwrap(), r);
        let sig = read_signal(&run, 0).unwrap();
        assert_eq!(sig.len(), m.samples);
        assert!(read_signal(&run, 1).is_err());
        // one block: lines fine enough for the tone's window to stay in its third-octave band
        let sp = spectrum(&sig, 20e-6, 1, 0.0).unwrap();
        assert!((sp.oaspl_db - want).abs() < 0.1);
        let band = sp.bands.iter().find(|b| b.nominal == 200.0).unwrap();
        assert!((signal::level(band.mean_square, 20e-6) - want).abs() < 0.3);
        // Curle takes walls only
        let curle = Acoustics { method: AcousticMethod::Curle, ..a.clone() };
        assert!(compute(&run, &curle, None, None).unwrap_err().contains("walls"));
        let _ = std::fs::remove_dir_all(&run);
    }

    #[test]
    fn signals_add_up_where_all_cover() {
        let a = Signal { t0: 0.0, dt: 0.1, p: vec![1.0; 11], thickness: vec![0.0; 11], loading: vec![1.0; 11] };
        let b = Signal { t0: 0.25, dt: 0.1, p: (0..11).map(|k| 0.25 + 0.1 * k as f64).collect(), thickness: vec![0.0; 11], loading: vec![0.0; 11] };
        let s = add_up(&[&a, &b]);
        assert!((s.t0 - 0.3).abs() < 1e-12 && s.len() == 8, "{} {}", s.t0, s.len());
        for i in 0..s.len() {
            assert!((s.p[i] - (1.0 + s.time(i))).abs() < 1e-12);
        }
    }
}
