// SPDX-License-Identifier: AGPL-3.0-or-later
//! Far-field noise commands: compute the sound at the case's receivers from a run's surface
//! record (`acoustics.compute`), and fetch a microphone's spectrum (`acoustics.spectrum`) or
//! pressure (`acoustics.signal`). The case's sources and receivers are set with the setup
//! commands `acoustics.set`, `acoustics.source` and `acoustics.receiver`; a transient
//! finite-volume run records the sources (see [`fluidcraft_acoustics::recorder`]).

use crate::commands::{cmd, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft_acoustics::{farfield, record, signal};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}
fn state(m: impl Into<String>) -> ApiError {
    ApiError { code: "state", message: m.into() }
}

pub fn commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "acoustics.compute",
            false,
            "Compute the far-field noise of a run (Ffowcs Williams–Hawkings or Curle, as the case's acoustics say) at the case's receivers, from the source surfaces the run recorded; receivers can be added after the run. Gives each microphone's levels (OASPL, dB(A), loudest tone) and the frequencies the run resolves, and keeps the result in the run folder for acoustics.spectrum and acoustics.signal.",
            compute,
        ),
        cmd(
            "acoustics.spectrum",
            true,
            "The sound spectrum at one microphone of a computed far field (acoustics.compute): narrow-band levels (Welch's method, Hann window), third-octave bands with and without A-weighting, the overall levels and the frequency resolution.",
            spectrum,
        ),
        cmd("acoustics.signal", true, "The acoustic pressure through time at one microphone of a computed far field (acoustics.compute), with its thickness and loading parts.", signal_cmd),
        cmd(
            "acoustics.around_part",
            false,
            "Switch far-field noise on (if it is off) and add a source surface and receivers sized and placed from the part's bounding box: the part's walls or a permeable cylinder round the part and its near wake, and a directivity arc, a sphere or one microphone 10 part lengths out. With neither source nor receiver given: the walls and an arc. Change them afterwards with acoustics.source and acoustics.receiver.",
            around_part,
        ),
    ]
}

/// A source surface [`around_part`] adds.
#[derive(Deserialize, JsonSchema, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum AroundSource {
    /// The walls of every part ("<part>/*").
    Walls,
    /// A closed permeable cylinder along the flow round the part and its near wake (half a
    /// part length upstream, three downstream).
    Permeable,
}

/// A receiver [`around_part`] adds, 10 part lengths from the part's centre.
#[derive(Deserialize, JsonSchema, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum AroundReceiver {
    /// 36 microphones every 10° round the part in the plane of the flow (x) and z.
    Arc,
    /// 100 microphones spread evenly all round.
    Sphere,
    /// One microphone above the part (+z).
    Point,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct AroundPart {
    /// The source surface to add (named "Walls" or "Permeable surface").
    pub source: Option<AroundSource>,
    /// The receiver to add (named "Arc", "Sphere" or "Microphone").
    pub receiver: Option<AroundReceiver>,
    /// FW-H or Curle; default as set (FW-H when off).
    pub method: Option<fluidcraft_case::acoustics::AcousticMethod>,
    /// Highest frequency of interest, Hz.
    pub max_frequency: Option<f64>,
}

/// The parts' bounding box in metres: the session's part, else the setup's parts' files.
fn part_box(s: &Session) -> Option<([f64; 3], [f64; 3])> {
    if let Some(b) = s.part_box() {
        return Some(b);
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in s.case.setup.parts.iter() {
        let Ok(tris) = fluidcraft::stl::read_stl(&p.file) else { continue };
        if tris.is_empty() {
            continue;
        }
        let (a, b) = fluidcraft::geometry::TriMesh::new(tris).aabb();
        for i in 0..3 {
            lo[i] = lo[i].min(a[i] * p.scale);
            hi[i] = hi[i].max(b[i] * p.scale);
        }
    }
    (0..3).all(|i| lo[i] <= hi[i]).then_some((lo, hi))
}

fn around_part(s: &mut Session, p: AroundPart) -> Result<Output, ApiError> {
    use fluidcraft_case::acoustics::{ReceiverShape, SourceShape};
    use fluidcraft_case::setup::SetupEdit;
    if p.max_frequency.is_some_and(|f| !(f.is_finite() && f > 0.0)) {
        return Err(bad("max_frequency must be above zero, Hz"));
    }
    let (source, receiver) = match (p.source, p.receiver) {
        (None, None) => (Some(AroundSource::Walls), Some(AroundReceiver::Arc)),
        x => x,
    };
    let walls: Vec<String> = s.case.setup.parts.iter().map(|x| format!("{}/*", x.name)).collect();
    if source == Some(AroundSource::Walls) && walls.is_empty() {
        return Err(state(
            "the case has no part whose walls could make the sound: import one first (geometry.import), or name the walls of an imported mesh yourself with acoustics.source",
        ));
    }
    let need_box = source == Some(AroundSource::Permeable) || receiver.is_some();
    let (lo, hi) = match part_box(s) {
        Some(b) => b,
        None if !need_box => ([0.0; 3], [0.0; 3]),
        None => {
            return Err(state(
                "the part's size is not known: import the part first (geometry.import), or place sources and receivers yourself with acoustics.source and acoustics.receiver",
            ))
        }
    };
    let c: [f64; 3] = std::array::from_fn(|i| 0.5 * (lo[i] + hi[i]));
    let size: [f64; 3] = std::array::from_fn(|i| hi[i] - lo[i]);
    let l = size.iter().fold(0.0f64, |a, b| a.max(*b)).max(1e-6);
    // the settings first, so the sources' automatic panels follow the highest frequency
    let mut a = s.case.setup.acoustics.clone().unwrap_or_default();
    if let Some(m) = p.method {
        a.method = m;
    }
    if let Some(f) = p.max_frequency {
        a.max_frequency = Some(f);
    }
    s.case.setup.apply(SetupEdit::SetAcoustics { acoustics: Some(a) }).map_err(bad)?;
    let mut added = vec![];
    let mut node = "acoustics".to_string();
    if let Some(src) = source {
        let (name, shape) = match src {
            AroundSource::Walls => ("Walls", SourceShape::Walls { surfaces: walls }),
            AroundSource::Permeable => {
                // along the flow far away (the inlet's), else +x
                let u = fluidcraft_case::acoustics::inflow_velocity(&s.case.setup).unwrap_or([1.0, 0.0, 0.0]);
                let n = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
                let d = if n > 0.0 { u.map(|x| x / n) } else { [1.0, 0.0, 0.0] };
                let half = 0.5 * (0..3).map(|i| d[i].abs() * size[i]).sum::<f64>();
                let diag = 0.5 * (size[0] * size[0] + size[1] * size[1] + size[2] * size[2]).sqrt();
                let base: [f64; 3] = std::array::from_fn(|i| c[i] - d[i] * (half + 0.5 * l));
                let axis = d.map(|x| x * (2.0 * half + 3.5 * l));
                ("Permeable surface", SourceShape::Cylinder { base, axis, radius: diag + 0.5 * l, caps: true })
            }
        };
        let d = s.case.setup.apply(SetupEdit::SetAcousticSource { name: name.into(), source: Some(shape), panel_size: None }).map_err(bad)?;
        node = d.node.0.clone();
        added.push(name);
    }
    if let Some(r) = receiver {
        let far = 10.0 * l;
        let (name, shape) = match r {
            AroundReceiver::Arc => {
                ("Arc", ReceiverShape::Arc { center: c, normal: [0.0, -1.0, 0.0], start: [1.0, 0.0, 0.0], radius: far, from_deg: 0.0, to_deg: 350.0, count: 36 })
            }
            AroundReceiver::Sphere => ("Sphere", ReceiverShape::Sphere { center: c, radius: far, count: 100 }),
            AroundReceiver::Point => ("Microphone", ReceiverShape::Point { position: [c[0], c[1], c[2] + far] }),
        };
        let d = s.case.setup.apply(SetupEdit::SetAcousticReceiver { name: name.into(), receiver: Some(shape) }).map_err(bad)?;
        if source.is_none() {
            node = d.node.0.clone();
        }
        added.push(name);
    }
    Ok(json!({"node": node, "added": added, "part_length_m": l, "centre": c, "issues": s.case.issues().iter().filter(|i| i.node.0.starts_with("acoustics")).map(|i| i.message.clone()).collect::<Vec<_>>()}).into())
}

/// `acoustics.set`'s parameters with the settings they leave out taken from the case's current
/// far-field noise, so the command changes what it is given and keeps the rest (sources and
/// receivers included); `"acoustics": null` switches it off.
pub(crate) fn merged(s: &Session, mut v: Value) -> Value {
    fn merge(base: &mut Value, patch: Value) {
        // an automatic value ({value, source, locked}) is replaced whole, as are lists
        let resolved = base.get("source").is_some() && base.get("value").is_some();
        match (base, patch) {
            (Value::Object(b), Value::Object(p)) if !resolved => {
                for (k, x) in p {
                    match b.get_mut(&k) {
                        Some(old) if old.is_object() && x.is_object() => merge(old, x),
                        _ => {
                            b.insert(k, x);
                        }
                    }
                }
            }
            (b, p) => *b = p,
        }
    }
    let Some(old) = s.case.setup.acoustics.as_ref().and_then(|a| serde_json::to_value(a).ok()) else { return v };
    if let Some(new) = v.get_mut("acoustics").filter(|x| x.is_object()) {
        let mut base = old;
        merge(&mut base, std::mem::take(new));
        *new = base;
    }
    v
}

/// Each source's name, whether it is permeable, and the largest and mean cell size at its panels,
/// from the latest run's far-field record (none without one): for the advisor.
pub fn record_cells(out: &Path) -> Vec<(String, bool, f64, f64)> {
    let Some((_, dir)) = fluidcraft_case::results::list(out).into_iter().last() else { return vec![] };
    record::sources(&dir).iter().filter_map(|d| record::read_header(d).ok()).map(|h| (h.name, h.permeable, h.cell_size_max, h.cell_size_mean)).collect()
}

/// The run `run` (default: the latest one for which `has` holds).
fn run_dir(s: &Session, run: Option<u32>, has: impl Fn(&Path) -> bool, missing: &str) -> Result<(u32, PathBuf), ApiError> {
    let out = s.output_dir();
    let runs = fluidcraft_case::results::list(&out);
    match run {
        Some(n) => runs.into_iter().find(|r| r.0 == n).ok_or_else(|| bad(format!("no run {n} in {}", out.display()))),
        None => runs.into_iter().rev().find(|r| has(&r.1)).ok_or_else(|| state(format!("no run in {} {missing}", out.display()))),
    }
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Compute {
    /// Run number (results.list); default the latest run with a far-field record.
    pub run: Option<u32>,
    /// Use the record from this source time on, s (leave out the flow's start-up).
    pub from_s: Option<f64>,
    /// Use the record up to this source time, s.
    pub to_s: Option<f64>,
}

fn compute(s: &mut Session, p: Compute) -> Result<Output, ApiError> {
    let a = s.case.setup.acoustics.clone().ok_or_else(|| {
        state("the case has no far-field noise: set it up with acoustics.set, a source (acoustics.source) and a receiver (acoustics.receiver), then run it transient")
    })?;
    if let (Some(a), Some(b)) = (p.from_s, p.to_s) {
        if b <= a {
            return Err(bad("to_s must come after from_s"));
        }
    }
    let (n, dir) = run_dir(s, p.run, |d| !record::sources(d).is_empty(), "has a far-field record yet: run the case transient with its acoustics sources")?;
    let r = farfield::compute(&dir, &a, p.from_s, p.to_s).map_err(state)?;
    Ok(json!({"run": n, "folder": dir, "far_field": r, "next": "acoustics.spectrum for a microphone's spectrum, acoustics.signal for its pressure"}).into())
}

/// The run folder, its far-field result and the microphone's index in it.
fn microphone(s: &Session, run: Option<u32>, mic: Option<&str>) -> Result<(u32, PathBuf, farfield::FarField, usize), ApiError> {
    let (n, dir) = run_dir(s, run, |d| d.join(record::DIR).join(farfield::FILE).is_file(), "has a computed far field yet: acoustics.compute makes one")?;
    let f = farfield::read(&dir).map_err(state)?;
    let i = match mic {
        None => 0,
        Some(m) => f
            .microphones
            .iter()
            .position(|x| x.name == m)
            .or_else(|| m.trim().parse::<usize>().ok().filter(|k| (1..=f.microphones.len()).contains(k)).map(|k| k - 1))
            .ok_or_else(|| bad(format!("no microphone \"{m}\" in run {n}'s far field; it has {}", names(&f))))?,
    };
    if f.microphones.is_empty() {
        return Err(state(format!("run {n}'s far field has no microphones")));
    }
    Ok((n, dir, f, i))
}

fn names(f: &farfield::FarField) -> String {
    let v: Vec<&str> = f.microphones.iter().map(|m| m.name.as_str()).take(8).collect();
    let more = f.microphones.len().saturating_sub(v.len());
    format!("{}{}", v.join(", "), if more > 0 { format!(" and {more} more") } else { String::new() })
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct SpectrumParams {
    /// Run number (results.list); default the latest with a computed far field.
    pub run: Option<u32>,
    /// The microphone: its name or its number from 1; default the first.
    pub microphone: Option<String>,
    /// Blocks the record is cut into and averaged over (Welch); default the case's setting.
    pub blocks: Option<u32>,
    /// Leave out the first seconds of the microphone's record; default the case's setting.
    pub skip_s: Option<f64>,
    /// At most this many narrow-band lines (default 2048), evenly picked.
    pub max_lines: Option<usize>,
}

fn finite(v: f64) -> Value {
    if v.is_finite() {
        json!(v)
    } else {
        Value::Null
    }
}

fn spectrum(s: &mut Session, p: SpectrumParams) -> Result<Output, ApiError> {
    if p.blocks.is_some_and(|b| b == 0 || b > 1000) {
        return Err(bad("blocks must be between 1 and 1000"));
    }
    if p.skip_s.is_some_and(|x| !(x.is_finite() && x >= 0.0)) {
        return Err(bad("skip_s must be 0 or more"));
    }
    let (n, dir, f, i) = microphone(s, p.run, p.microphone.as_deref())?;
    let sig = farfield::read_signal(&dir, i).map_err(state)?;
    let case = s.case.setup.acoustics.as_ref();
    let blocks = p.blocks.or(case.map(|a| a.spectrum.blocks)).unwrap_or(f.blocks);
    let skip = p.skip_s.or(case.map(|a| a.spectrum.skip)).unwrap_or(f.skip_s);
    let p_ref = f.reference_pressure;
    let sp = farfield::spectrum(&sig, p_ref, blocks, skip).map_err(state)?;
    let max = p.max_lines.unwrap_or(2048).max(2);
    let lines: Vec<(f64, f64)> = sp.psd.freq.iter().copied().zip(sp.psd.density.iter().copied()).skip(1).collect();
    let lines = signal::thin(&lines, max);
    let df = sp.psd.df;
    let m = &f.microphones[i];
    Ok(json!({
        "run": n,
        "microphone": m.name,
        "receiver": m.receiver,
        "position": m.position,
        "reference_pressure_pa": p_ref,
        "oaspl_db": finite(sp.oaspl_db),
        "oaspl_a_db": finite(sp.oaspl_a_db),
        "df_hz": df,
        "nyquist_hz": sp.psd.nyquist(),
        "blocks": sp.psd.blocks,
        "block_len": sp.psd.block_len,
        "resolution": f.resolution,
        "lines": {
            "freq_hz": lines.iter().map(|l| l.0).collect::<Vec<_>>(),
            "level_db": lines.iter().map(|l| finite(signal::level(l.1 * df, p_ref))).collect::<Vec<_>>(),
            "psd_pa2_per_hz": lines.iter().map(|l| l.1).collect::<Vec<_>>(),
        },
        "bands": sp.bands.iter().map(|b| json!({
            "nominal_hz": b.nominal,
            "centre_hz": b.centre,
            "lower_hz": b.lower,
            "upper_hz": b.upper,
            "level_db": finite(signal::level(b.mean_square, p_ref)),
            "level_a_db": finite(signal::level(b.mean_square_a, p_ref)),
        })).collect::<Vec<_>>(),
    })
    .into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct SignalParams {
    /// Run number (results.list); default the latest with a computed far field.
    pub run: Option<u32>,
    /// The microphone: its name or its number from 1; default the first.
    pub microphone: Option<String>,
    /// At most this many samples (default 4000), evenly picked.
    pub max_points: Option<usize>,
}

fn signal_cmd(s: &mut Session, p: SignalParams) -> Result<Output, ApiError> {
    let (n, dir, f, i) = microphone(s, p.run, p.microphone.as_deref())?;
    let sig = farfield::read_signal(&dir, i).map_err(state)?;
    let max = p.max_points.unwrap_or(4000).max(2);
    let idx: Vec<usize> = signal::thin(&(0..sig.len()).collect::<Vec<_>>(), max);
    Ok(json!({
        "run": n,
        "microphone": f.microphones[i].name,
        "t0_s": sig.t0,
        "dt_s": sig.dt,
        "samples": sig.len(),
        "time_s": idx.iter().map(|k| sig.time(*k)).collect::<Vec<_>>(),
        "p_pa": idx.iter().map(|k| sig.p[*k]).collect::<Vec<_>>(),
        "thickness_pa": idx.iter().map(|k| sig.thickness[*k]).collect::<Vec<_>>(),
        "loading_pa": idx.iter().map(|k| sig.loading[*k]).collect::<Vec<_>>(),
    })
    .into())
}

#[cfg(test)]
mod tests {
    use crate::commands::execute;
    use crate::session::Session;
    use fluidcraft_acoustics::analytic::{Field, Monopole};
    use fluidcraft_acoustics::record::{Geometry, Header, Sample, Writer};
    use serde_json::json;
    use std::sync::Arc;

    /// Far-field noise through the commands: set up acoustics, a receiver and a source with the
    /// setup commands, explain an automatic value, then compute the far field of a run's record
    /// (a monopole's flow on a permeable sphere) and fetch its spectrum and signal.
    #[test]
    fn far_field_noise_through_the_commands() {
        let out = std::env::temp_dir().join(format!("fluidcraft-api-acoustics-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut s = Session::new(Arc::new(|| {}));
        s.case.tunnel.out = out.clone();
        execute(&mut s, "acoustics.set", json!({"acoustics": {"max_frequency": 1000.0}})).unwrap();
        execute(&mut s, "acoustics.receiver", json!({"name": "Mic", "receiver": {"type": "point", "position": [0.0, 0.0, 10.0]}})).unwrap();
        execute(&mut s, "acoustics.source", json!({"name": "Sphere", "source": {"type": "sphere", "center": [0.0, 0.0, 0.0], "radius": 0.5}})).unwrap();
        let a = s.case.setup.acoustics.clone().unwrap();
        assert_eq!((a.receivers.len(), a.sources.len()), (1, 1));
        let why = execute(&mut s, "value.explain", json!({"node": "acoustics/sources/Sphere", "field": "panel_size"})).unwrap();
        assert!(why.json["explain"].as_str().unwrap().contains("automatic"), "{}", why.json);
        // no run yet
        assert_eq!(execute(&mut s, "acoustics.compute", json!({})).unwrap_err().code, "state");
        // a run folder with a record of a monopole: 0.1 Pa at 10 m, 200 Hz
        let run = out.join("runs").join("001");
        std::fs::create_dir_all(&run).unwrap();
        std::fs::write(run.join("run.json"), "{}").unwrap();
        let c0 = a.speed_of_sound.value;
        let (rho0, f) = (1.2, 200.0);
        let omega = 2.0 * std::f64::consts::PI * f;
        let mono = Monopole { centre: [0.0; 3], q: 4.0 * std::f64::consts::PI / (rho0 * omega), omega, c0, rho0 };
        let set = fluidcraft_acoustics::geometry::sphere([0.0; 3], 0.5, 0.08);
        let dt = 1.0 / (f * 20.0);
        let g = Geometry { area: set.area.clone(), centre: set.centre.clone(), normal: set.normal.clone() };
        let h = Header {
            version: 1,
            name: "Sphere".into(),
            permeable: true,
            moving: false,
            density: false,
            panels: 0,
            p_shift: 0.0,
            u_shift: [0.0; 3],
            rho0,
            time_step: dt,
            every: 1,
            chunk_samples: 0,
            patches: vec![],
            cell_size_max: 0.01,
            cell_size_mean: 0.01,
            notes: vec![],
        };
        let mut w = Writer::create(&run.join("acoustics/01-sphere"), h, &g).unwrap();
        for k in 0..400 {
            let t = k as f64 * dt;
            let v: Vec<_> = set.centre.iter().map(|x| mono.at(*x, t)).collect();
            let p: Vec<f32> = v.iter().map(|x| x.0 as f32).collect();
            let u: Vec<[f32; 3]> = v.iter().map(|x| x.1.map(|c| c as f32)).collect();
            w.push(&Sample { time: t, p: &p, rho: None, u: Some(&u), centre: None, normal: None }).unwrap();
        }
        w.flush().unwrap();
        let r = execute(&mut s, "acoustics.compute", json!({})).unwrap().json;
        let mic = &r["far_field"]["microphones"][0];
        let level = mic["oaspl_db"].as_f64().unwrap();
        assert!((level - 70.97).abs() < 0.2, "{level}");
        let sp = execute(&mut s, "acoustics.spectrum", json!({"microphone": "Mic", "blocks": 2})).unwrap().json;
        assert!(sp["lines"]["freq_hz"].as_array().unwrap().len() > 10);
        assert!(sp["bands"].as_array().unwrap().iter().any(|b| b["nominal_hz"] == 200.0));
        assert!((sp["oaspl_db"].as_f64().unwrap() - level).abs() < 0.01);
        let sig = execute(&mut s, "acoustics.signal", json!({"microphone": "1", "max_points": 50})).unwrap().json;
        assert_eq!(sig["p_pa"].as_array().unwrap().len(), 50);
        assert_eq!(execute(&mut s, "acoustics.spectrum", json!({"microphone": "Nope"})).unwrap_err().code, "bad_params");
        let _ = std::fs::remove_dir_all(&out);
    }

    /// Far-field noise round an imported part in one command: its walls and a directivity arc
    /// 10 part lengths out, then a permeable cylinder round the part and its wake.
    #[test]
    fn far_field_noise_round_the_part() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-api-acoustics-part-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([2.0, 0.0, 0.0], 0.5, 2)).unwrap();
        let mut s = Session::new(Arc::new(|| {}));
        // no part yet
        assert_eq!(execute(&mut s, "acoustics.around_part", json!({})).unwrap_err().code, "state");
        execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
        let r = execute(&mut s, "acoustics.around_part", json!({"max_frequency": 500.0})).unwrap().json;
        assert_eq!(r["added"], json!(["Walls", "Arc"]), "{r}");
        let a = s.case.setup.acoustics.clone().unwrap();
        assert_eq!(a.max_frequency, Some(500.0));
        let fluidcraft_case::acoustics::SourceShape::Walls { surfaces } = &a.sources[0].shape else { panic!("{:?}", a.sources) };
        assert_eq!(surfaces, &vec!["Part/*".to_string()]);
        let mics = a.receivers[0].microphones();
        assert_eq!(mics.len(), 36);
        // 10 part lengths (1 m) from the ball's centre
        let d = |p: [f64; 3]| ((p[0] - 2.0).powi(2) + p[1].powi(2) + p[2].powi(2)).sqrt();
        assert!(mics.iter().all(|m| (d(m.1) - 10.0).abs() < 0.05), "{mics:?}");
        // a permeable cylinder round the ball and its wake, with automatic panels
        execute(&mut s, "acoustics.around_part", json!({"source": "permeable"})).unwrap();
        let a = s.case.setup.acoustics.clone().unwrap();
        let p = a.sources.iter().find(|x| x.name == "Permeable surface").unwrap();
        assert!(p.shape.contains([2.0, 0.0, 0.0]) && p.shape.contains([5.0, 0.0, 0.0]) && !p.shape.contains([0.8, 0.0, 0.0]), "{:?}", p.shape);
        assert!(p.panel_size.as_ref().is_some_and(|x| x.is_auto() && x.value > 0.0));
        assert_eq!((a.sources.len(), a.receivers.len()), (2, 1));
        // the case file keeps it all, in [setup.acoustics]
        let text = s.case.to_toml().unwrap();
        assert!(text.contains("[setup.acoustics]") && text.contains("[[setup.acoustics.sources]]"), "{text}");
        assert_eq!(fluidcraft::case::Case::from_toml(&text).unwrap().setup.acoustics, s.case.setup.acoustics);
        // one undo takes the whole command back
        execute(&mut s, "case.undo", json!({})).unwrap();
        assert_eq!(s.case.setup.acoustics.as_ref().unwrap().sources.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The advisor's far-field noise checks through the commands: from a lattice Boltzmann case
    /// to a transient finite-volume one whose time step and recording resolve the highest
    /// frequency of interest, each fix offered is a command that works and clears its advice.
    #[test]
    fn far_field_noise_advice_fixes_work() {
        let mut s = Session::new(Arc::new(|| {}));
        s.case.tunnel.out = std::env::temp_dir().join(format!("fluidcraft-api-acoustics-advice-{}", std::process::id()));
        execute(&mut s, "acoustics.set", json!({"acoustics": {"sample_every": 50}})).unwrap();
        execute(&mut s, "acoustics.source", json!({"name": "Sphere", "source": {"type": "sphere", "center": [0.0, 0.0, 0.0], "radius": 0.5}})).unwrap();
        let noise = |s: &mut Session, rule: &str| -> Option<serde_json::Value> {
            let a = execute(s, "advice.list", json!({})).unwrap().json;
            a["advice"].as_array().unwrap().iter().find(|i| i["rule"] == rule).cloned()
        };
        let fix = |s: &mut Session, rule: &str| {
            let i = noise(s, rule).unwrap_or_else(|| panic!("no {rule}"));
            let f = &i["fix"];
            execute(s, f["command"].as_str().unwrap_or_else(|| panic!("{rule} has no fix: {i}")), f["params"].clone())
                .unwrap_or_else(|e| panic!("the fix of {rule} fails: {}", e.message));
            assert!(noise(s, rule).is_none(), "{rule} stays after its fix");
        };
        // on the lattice Boltzmann method nothing is recorded
        fix(&mut s, "bp.acoustics.solver");
        let physics = s.case.setup.physics.0[0].name.clone();
        // a steady run hears nothing
        execute(&mut s, "physics.set", json!({"name": physics, "time": "steady"})).unwrap();
        fix(&mut s, "bp.acoustics.transient");
        // without a highest frequency of interest there is nothing to check against
        assert_eq!(noise(&mut s, "bp.acoustics.max_frequency").unwrap()["severity"], "info");
        execute(&mut s, "acoustics.set", json!({"acoustics": {"max_frequency": 2000.0}})).unwrap();
        assert!(noise(&mut s, "bp.acoustics.max_frequency").is_none());
        // acoustics.set changes what it is given and keeps the rest
        let a = s.case.setup.acoustics.as_ref().unwrap();
        assert_eq!((a.sources.len(), a.sample_every.value, a.max_frequency), (1, 50, Some(2000.0)));
        // the automatic time step follows it (2.5e-5 s), but recording every 50 steps does not
        assert!(noise(&mut s, "bp.acoustics.time_step").is_none());
        fix(&mut s, "bp.acoustics.sampling");
        assert_eq!(s.case.setup.acoustics.as_ref().unwrap().sample_every.value, 2);
        // a time step you set is checked
        execute(&mut s, "value.set", json!({"node": format!("physics/{physics}"), "field": "time_step", "value": 1e-3})).unwrap();
        fix(&mut s, "bp.acoustics.time_step");
        assert!((s.case.setup.physics.0[0].time_step.value - 2.5e-5).abs() < 1e-12);
    }
}
