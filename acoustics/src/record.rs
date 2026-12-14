// SPDX-License-Identifier: AGPL-3.0-or-later
//! The record of a source surface that a transient run writes in its folder, one folder a
//! source, `<run>/acoustics/<NN>-<name>/`:
//!
//! * `surface.json` – what was recorded ([`Header`]);
//! * `panels.bin` – each panel's area (m²), centre (m) and unit normal into the fluid at the
//!   start, 7 little-endian f64 a panel;
//! * `chunk-00000.bin`, `chunk-00001.bin`, … – the samples, [`Header::chunk_samples`] a file:
//!   each sample is its time (f64), then for every panel the pressure (f32, minus
//!   [`Header::p_shift`]), on a permeable surface the density minus [`Header::rho0`] (f32, when
//!   the solver has a density) and the velocity minus [`Header::u_shift`] (3 × f32), and for
//!   moving panels their centre (3 × f64) and unit normal (3 × f32).
//!
//! Samples have a fixed size, so a sample cut short by a run that stopped is left out when the
//! record is read, and a record can be read while the run goes on.

use crate::fwh::{Flow, Motion, Surface, V3};
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// The folder of a run's acoustic records.
pub const DIR: &str = "acoustics";
pub const VERSION: u32 = 1;
/// About this many bytes go in one chunk file.
const CHUNK_BYTES: usize = 64 << 20;
/// The most a record may take in memory when the far field is computed from it.
pub const MAX_READ_BYTES: usize = 6 << 30;

/// What a source surface's record holds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Header {
    pub version: u32,
    /// The source surface's name in the case.
    pub name: String,
    /// A permeable surface (density and velocity recorded) rather than solid walls.
    pub permeable: bool,
    /// The panels move: their centres and normals are in every sample.
    pub moving: bool,
    /// The density is recorded (else it follows from the pressure, ρ₀ + p'/c₀²).
    pub density: bool,
    pub panels: usize,
    /// Added to the recorded pressure to give the pressure above the far field's, Pa.
    pub p_shift: f64,
    /// Added to the recorded velocity, m/s.
    pub u_shift: V3,
    /// Added to the recorded density, kg/m³.
    pub rho0: f64,
    /// The run's time step, s, and the steps between samples.
    pub time_step: f64,
    pub every: u32,
    pub chunk_samples: usize,
    /// The mesh surfaces a walls source covers.
    #[serde(default)]
    pub patches: Vec<String>,
    /// Size of the largest and the average cell at the panels (cube root of the volume), m.
    #[serde(default)]
    pub cell_size_max: f64,
    #[serde(default)]
    pub cell_size_mean: f64,
    /// What the run told the user about this record.
    #[serde(default)]
    pub notes: Vec<String>,
}

impl Header {
    /// Bytes a sample takes in a chunk file.
    pub fn sample_bytes(&self) -> usize {
        let per = 4 + if self.permeable { 12 + if self.density { 4 } else { 0 } } else { 0 } + if self.moving { 24 + 12 } else { 0 };
        8 + self.panels * per
    }

    /// Bytes a sample takes in memory when read.
    pub fn memory_bytes(&self) -> usize {
        self.sample_bytes() - 8
    }
}

/// The panels at the start: areas, centres, unit normals into the fluid.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Geometry {
    pub area: Vec<f64>,
    pub centre: Vec<V3>,
    pub normal: Vec<V3>,
}

/// One sample of the flow on a surface's panels.
#[derive(Clone, Copy, Debug)]
pub struct Sample<'a> {
    pub time: f64,
    /// Pressure minus the header's p_shift.
    pub p: &'a [f32],
    /// Density minus rho0 (permeable surfaces of solvers with a density).
    pub rho: Option<&'a [f32]>,
    /// Velocity minus u_shift (permeable surfaces).
    pub u: Option<&'a [[f32; 3]]>,
    /// Centres and normals of moving panels.
    pub centre: Option<&'a [V3]>,
    pub normal: Option<&'a [[f32; 3]]>,
}

/// Writes a source surface's record.
pub struct Writer {
    pub dir: PathBuf,
    pub header: Header,
    file: Option<BufWriter<File>>,
    in_chunk: usize,
    chunk: usize,
    pub samples: u64,
}

fn io_err(e: impl std::fmt::Display) -> std::io::Error {
    std::io::Error::other(e.to_string())
}

impl Writer {
    /// Make the record's folder `dir` with its header and panels. The header's chunk size is
    /// set here.
    pub fn create(dir: &Path, mut header: Header, geometry: &Geometry) -> std::io::Result<Writer> {
        std::fs::create_dir_all(dir)?;
        header.version = VERSION;
        header.panels = geometry.area.len();
        header.chunk_samples = (CHUNK_BYTES / header.sample_bytes().max(1)).max(1);
        std::fs::write(dir.join("surface.json"), serde_json::to_vec_pretty(&header).map_err(io_err)?)?;
        let mut g = Vec::with_capacity(geometry.area.len() * 56);
        for ((a, c), n) in geometry.area.iter().zip(&geometry.centre).zip(&geometry.normal) {
            for v in [*a, c[0], c[1], c[2], n[0], n[1], n[2]] {
                g.extend_from_slice(&v.to_le_bytes());
            }
        }
        std::fs::write(dir.join("panels.bin"), g)?;
        Ok(Writer { dir: dir.to_path_buf(), header, file: None, in_chunk: 0, chunk: 0, samples: 0 })
    }

    /// Add a sample at the end of the record.
    pub fn push(&mut self, s: &Sample) -> std::io::Result<()> {
        let h = &self.header;
        let n = h.panels;
        let bad = s.p.len() != n
            || h.permeable != s.u.is_some()
            || s.u.is_some_and(|u| u.len() != n)
            || (h.permeable && h.density) != s.rho.is_some()
            || s.rho.is_some_and(|r| r.len() != n)
            || h.moving != (s.centre.is_some() && s.normal.is_some())
            || s.centre.is_some_and(|c| c.len() != n)
            || s.normal.is_some_and(|c| c.len() != n);
        if bad {
            return Err(io_err(format!("a sample of {} does not fit its record", h.name)));
        }
        if self.file.is_none() || self.in_chunk >= h.chunk_samples {
            if let Some(mut f) = self.file.take() {
                f.flush()?;
                self.chunk += 1;
            }
            self.file = Some(BufWriter::with_capacity(1 << 20, File::create(self.dir.join(chunk_name(self.chunk)))?));
            self.in_chunk = 0;
        }
        let mut buf = Vec::with_capacity(h.sample_bytes());
        buf.extend_from_slice(&s.time.to_le_bytes());
        for v in s.p {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        if let Some(r) = s.rho {
            r.iter().for_each(|v| buf.extend_from_slice(&v.to_le_bytes()));
        }
        if let Some(u) = s.u {
            u.iter().flatten().for_each(|v| buf.extend_from_slice(&v.to_le_bytes()));
        }
        if let (Some(c), Some(nn)) = (s.centre, s.normal) {
            c.iter().flatten().for_each(|v| buf.extend_from_slice(&v.to_le_bytes()));
            nn.iter().flatten().for_each(|v| buf.extend_from_slice(&v.to_le_bytes()));
        }
        let f = self.file.as_mut().expect("chunk open");
        f.write_all(&buf)?;
        self.in_chunk += 1;
        self.samples += 1;
        Ok(())
    }

    /// Write what is buffered, so the record can be read while the run goes on.
    pub fn flush(&mut self) -> std::io::Result<()> {
        match self.file.as_mut() {
            Some(f) => f.flush(),
            None => Ok(()),
        }
    }

    /// Add notes to the header (rewritten).
    pub fn note(&mut self, note: String) -> std::io::Result<()> {
        self.header.notes.push(note);
        std::fs::write(self.dir.join("surface.json"), serde_json::to_vec_pretty(&self.header).map_err(io_err)?)
    }
}

fn chunk_name(k: usize) -> String {
    format!("chunk-{k:05}.bin")
}

/// The folder name of source `index` (from 0) called `name`: `01-front-walls`.
pub fn folder_name(index: usize, name: &str) -> String {
    let slug: String = name.chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '-' }).collect();
    let slug = slug.split('-').filter(|s| !s.is_empty()).collect::<Vec<_>>().join("-");
    format!("{:02}-{}", index + 1, if slug.is_empty() { "source".into() } else { slug })
}

/// The source records of a run, in the order of the case's sources.
pub fn sources(run: &Path) -> Vec<PathBuf> {
    let Ok(rd) = std::fs::read_dir(run.join(DIR)) else { return vec![] };
    let mut v: Vec<PathBuf> = rd.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.join("surface.json").is_file()).collect();
    v.sort();
    v
}

pub fn read_header(dir: &Path) -> Result<Header, String> {
    let bytes = std::fs::read(dir.join("surface.json")).map_err(|e| format!("cannot read {}: {e}", dir.join("surface.json").display()))?;
    let h: Header = serde_json::from_slice(&bytes).map_err(|e| format!("{} is not an acoustic record header: {e}", dir.join("surface.json").display()))?;
    if h.version > VERSION {
        return Err(format!("{} was written by a newer FluidCraft (record version {})", dir.display(), h.version));
    }
    Ok(h)
}

fn f64s(b: &[u8]) -> impl Iterator<Item = f64> + '_ {
    b.as_chunks::<8>().0.iter().map(|c| f64::from_le_bytes(*c))
}
fn f32s(b: &[u8]) -> impl Iterator<Item = f32> + '_ {
    b.as_chunks::<4>().0.iter().map(|c| f32::from_le_bytes(*c))
}

/// The panels' geometry at the start.
pub fn read_geometry(dir: &Path, h: &Header) -> Result<Geometry, String> {
    let b = std::fs::read(dir.join("panels.bin")).map_err(|e| format!("cannot read the panels of {}: {e}", h.name))?;
    if b.len() != h.panels * 56 {
        return Err(format!("the panels of {} do not match its header", h.name));
    }
    let v: Vec<f64> = f64s(&b).collect();
    let mut g = Geometry::default();
    for p in v.as_chunks::<7>().0.iter() {
        g.area.push(p[0]);
        g.centre.push([p[1], p[2], p[3]]);
        g.normal.push([p[4], p[5], p[6]]);
    }
    Ok(g)
}

/// The times of the samples a record holds (whole samples only).
pub fn read_times(dir: &Path, h: &Header) -> Result<Vec<f64>, String> {
    let mut t = vec![];
    for_each_sample(dir, h, |time, _| {
        t.push(time);
        true
    })?;
    Ok(t)
}

/// Calls `f(time, bytes after the time)` for every whole sample, in order, until it returns
/// false.
fn for_each_sample(dir: &Path, h: &Header, mut f: impl FnMut(f64, &[u8]) -> bool) -> Result<(), String> {
    let size = h.sample_bytes();
    let mut buf = vec![0u8; size];
    for k in 0.. {
        let path = dir.join(chunk_name(k));
        let Ok(file) = File::open(&path) else { break };
        let mut r = std::io::BufReader::with_capacity(1 << 20, file);
        loop {
            match r.read_exact(&mut buf) {
                Ok(()) => {
                    let time = f64::from_le_bytes(buf[..8].try_into().expect("8 bytes"));
                    if !f(time, &buf[8..]) {
                        return Ok(());
                    }
                }
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(format!("cannot read {}: {e}", path.display())),
            }
        }
    }
    Ok(())
}

/// The record of the source in `dir` as a surface for [`crate::fwh`], the samples from `from`
/// to `to` (s, both optional) only. Errors: no record, or one too big to read at once.
pub fn read(dir: &Path, from: Option<f64>, to: Option<f64>) -> Result<(Header, Surface), String> {
    let h = read_header(dir)?;
    let g = read_geometry(dir, &h)?;
    let times = read_times(dir, &h)?;
    let keep = |t: f64| from.is_none_or(|a| t >= a - 1e-12) && to.is_none_or(|b| t <= b + 1e-12);
    let count = times.iter().filter(|t| keep(**t)).count();
    let bytes = count.saturating_mul(h.memory_bytes());
    if bytes > MAX_READ_BYTES {
        return Err(format!(
            "the record of {} holds {count} samples of {} panels, {:.1} GB, more than the {:.0} GB the far field reads at once: compute it over a shorter time (from_s, to_s)",
            h.name,
            h.panels,
            bytes as f64 / 1e9,
            MAX_READ_BYTES as f64 / 1e9
        ));
    }
    let n = h.panels;
    let mut s = Surface {
        times: Vec::with_capacity(count),
        area: g.area,
        centre: g.centre,
        normal: g.normal,
        motion: if h.moving { Motion::Sampled { centre: Vec::with_capacity(count * n), normal: Vec::with_capacity(count * n) } } else { Motion::Fixed },
        flow: Flow::Walls { p: vec![] },
        p_shift: h.p_shift,
        u_shift: h.u_shift,
    };
    let (mut p, mut rho, mut u) = (Vec::with_capacity(count * n), vec![], vec![]);
    if h.permeable {
        u.reserve(count * n);
        if h.density {
            rho.reserve(count * n);
        }
    }
    for_each_sample(dir, &h, |time, b| {
        if !keep(time) {
            return true;
        }
        s.times.push(time);
        let mut at = 0;
        let mut take = |len: usize| {
            let part = &b[at..at + len];
            at += len;
            part
        };
        p.extend(f32s(take(4 * n)));
        if h.permeable {
            if h.density {
                rho.extend(f32s(take(4 * n)));
            }
            let v: Vec<f32> = f32s(take(12 * n)).collect();
            u.extend(v.as_chunks::<3>().0);
        }
        if let Motion::Sampled { centre, normal } = &mut s.motion {
            let c: Vec<f64> = f64s(take(24 * n)).collect();
            centre.extend(c.as_chunks::<3>().0);
            let v: Vec<f32> = f32s(take(12 * n)).collect();
            normal.extend(v.as_chunks::<3>().0);
        }
        true
    })?;
    s.flow = if h.permeable { Flow::Permeable { rho: h.density.then_some(rho), u, p } } else { Flow::Walls { p } };
    for (i, ((pos, nn), a)) in s.centre.iter().zip(&s.normal).zip(&s.area).enumerate() {
        if !(pos.iter().chain(nn).all(|v| v.is_finite()) && a.is_finite()) {
            return Err(format!("panel {} of {} has no position", i + 1, h.name));
        }
    }
    Ok((h, s))
}

/// Puts the surface's samples on evenly spaced times (their mean spacing) by linear
/// interpolation, when they are not (a run whose time step changed). Returns a note when it
/// did.
pub fn make_even(s: &mut Surface) -> Option<String> {
    let k = s.times.len();
    if k < 3 || crate::fwh::evenly_spaced(&s.times) {
        return None;
    }
    let (t0, t1) = (s.times[0], s.times[k - 1]);
    let dt = (t1 - t0) / (k - 1) as f64;
    let n = s.area.len();
    let grid: Vec<f64> = (0..k).map(|i| t0 + i as f64 * dt).collect();
    // for each new time: the sample before it and the weight of the one after
    let mut at = Vec::with_capacity(k);
    let mut j = 0;
    for &t in &grid {
        while j + 2 < k && s.times[j + 1] <= t {
            j += 1;
        }
        let w = ((t - s.times[j]) / (s.times[j + 1] - s.times[j])).clamp(0.0, 1.0);
        at.push((j, w));
    }
    fn lerp<T: Copy>(v: &[T], n: usize, at: &[(usize, f64)], mix: impl Fn(T, T, f64) -> T) -> Vec<T> {
        let mut out = Vec::with_capacity(v.len());
        for &(j, w) in at {
            for p in 0..n {
                out.push(mix(v[j * n + p], v[(j + 1) * n + p], w));
            }
        }
        out
    }
    let f1 = |a: f32, b: f32, w: f64| (a as f64 + (b as f64 - a as f64) * w) as f32;
    let f3 = |a: [f32; 3], b: [f32; 3], w: f64| std::array::from_fn(|i| f1(a[i], b[i], w));
    let d3 = |a: V3, b: V3, w: f64| std::array::from_fn(|i| a[i] + (b[i] - a[i]) * w);
    s.flow = match &s.flow {
        Flow::Walls { p } => Flow::Walls { p: lerp(p, n, &at, f1) },
        Flow::Permeable { rho, u, p } => Flow::Permeable { rho: rho.as_ref().map(|r| lerp(r, n, &at, f1)), u: lerp(u, n, &at, f3), p: lerp(p, n, &at, f1) },
    };
    if let Motion::Sampled { centre, normal } = &s.motion {
        s.motion = Motion::Sampled { centre: lerp(centre, n, &at, d3), normal: lerp(normal, n, &at, f3) };
    }
    s.times = grid;
    Some(format!("the record's samples were not evenly spaced in time (the time step changed): they were interpolated to every {dt:.3e} s"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header(permeable: bool, density: bool, moving: bool) -> Header {
        Header {
            version: VERSION,
            name: "Box".into(),
            permeable,
            moving,
            density,
            panels: 0,
            p_shift: 101.0,
            u_shift: [10.0, 0.0, 0.0],
            rho0: 1.2,
            time_step: 1e-3,
            every: 2,
            chunk_samples: 0,
            patches: vec![],
            cell_size_max: 0.1,
            cell_size_mean: 0.05,
            notes: vec![],
        }
    }

    /// Every kind of record goes in and comes out as it was written, a sample cut short at the
    /// end is left out, and a time window keeps its samples only.
    #[test]
    fn records_read_back_as_written() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-acoustics-record-{}", std::process::id()));
        let g = Geometry { area: vec![0.5, 0.25], centre: vec![[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]], normal: vec![[1.0, 0.0, 0.0], [0.0, 0.0, -1.0]] };
        for (permeable, density, moving) in [(false, false, false), (false, false, true), (true, false, false), (true, true, true)] {
            let d = dir.join(format!("{permeable}-{density}-{moving}"));
            let mut w = Writer::create(&d, header(permeable, density, moving), &g).unwrap();
            for k in 0..5 {
                let t = 0.002 * k as f64;
                let p = [k as f32, -(k as f32)];
                let rho = [0.01 * k as f32, 0.0];
                let u = [[1.0, 2.0, k as f32], [0.0; 3]];
                let c = [[0.0, 1.0, 2.0 + t], [3.0, 4.0, 5.0 + t]];
                let n = [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0]];
                let s = Sample {
                    time: t,
                    p: &p,
                    rho: (permeable && density).then_some(&rho[..]),
                    u: permeable.then_some(&u[..]),
                    centre: moving.then_some(&c[..]),
                    normal: moving.then_some(&n[..]),
                };
                w.push(&s).unwrap();
            }
            w.flush().unwrap();
            // a sample cut short
            let mut f = std::fs::OpenOptions::new().append(true).open(d.join("chunk-00000.bin")).unwrap();
            f.write_all(&[1, 2, 3]).unwrap();
            drop(f);
            let (h, s) = read(&d, None, None).unwrap();
            assert_eq!((h.panels, s.times.len()), (2, 5));
            assert_eq!(s.area, g.area);
            match (&s.flow, permeable) {
                (Flow::Walls { p }, false) => assert_eq!(p[6..8], [3.0, -3.0]),
                (Flow::Permeable { rho, u, p }, true) => {
                    assert_eq!(p[6..8], [3.0, -3.0]);
                    assert_eq!(u[6], [1.0, 2.0, 3.0]);
                    assert_eq!(rho.as_ref().map(|r| (r[6] - 0.03).abs() < 1e-7), density.then_some(true));
                }
                _ => panic!("wrong kind"),
            }
            match &s.motion {
                Motion::Sampled { centre, normal } => {
                    assert!(moving);
                    assert!((centre[9][2] - 5.008).abs() < 1e-12 && centre[9][..2] == [3.0, 4.0]);
                    assert_eq!(normal[9], [0.0, 0.0, -1.0]);
                }
                Motion::Fixed => assert!(!moving),
                _ => panic!("wrong motion"),
            }
            assert_eq!((s.p_shift, s.u_shift), (101.0, [10.0, 0.0, 0.0]));
            let (_, part) = read(&d, Some(0.003), Some(0.006)).unwrap();
            assert!(part.times.len() == 2 && (part.times[0] - 0.004).abs() < 1e-12 && (part.times[1] - 0.006).abs() < 1e-12, "{:?}", part.times);
        }
        assert_eq!(sources(&dir.join("nothing")), Vec::<PathBuf>::new());
        assert_eq!(folder_name(0, "Front walls #1"), "01-front-walls-1");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Uneven samples are put on even times; even ones are left as they are.
    #[test]
    fn uneven_samples_are_made_even() {
        let times = vec![0.0, 0.1, 0.25, 0.3, 0.4];
        let p: Vec<f32> = times.iter().map(|t| (10.0 * t) as f32).collect();
        let mut s = Surface {
            times: times.clone(),
            area: vec![1.0],
            centre: vec![[0.0; 3]],
            normal: vec![[1.0, 0.0, 0.0]],
            motion: Motion::Fixed,
            flow: Flow::Walls { p },
            p_shift: 0.0,
            u_shift: [0.0; 3],
        };
        assert!(make_even(&mut s).is_some());
        assert_eq!(s.times.len(), 5);
        let Flow::Walls { p } = &s.flow else { panic!() };
        for (t, v) in s.times.iter().zip(p) {
            assert!((10.0 * t - *v as f64).abs() < 1e-5, "{t} {v}");
        }
        assert!(make_even(&mut s).is_none());
    }
}
