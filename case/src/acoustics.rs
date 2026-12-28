// SPDX-License-Identifier: AGPL-3.0-or-later
//! Far-field noise in the run model ("Aeroacoustics" / "Hydroacoustics"): where the sound comes
//! from (source surfaces), where it is heard (receivers), and how it gets there. STAR-CCM+ calls
//! this the "Ffowcs Williams-Hawkings" model with its "Receivers"; Fluent "Acoustics > Ffowcs
//! Williams & Hawkings" with "Sources" and "Receivers".
//!
//! A transient run records the pressure on the source surfaces (and, on a permeable surface, the
//! density and velocity too) every few time steps in the run folder; the far field is computed
//! from that record afterwards (`acoustics.compute`), by
//!
//! * the Ffowcs Williams–Hawkings acoustic analogy (Ffowcs Williams & Hawkings 1969, Phil. Trans.
//!   R. Soc. A 264) in Farassat's formulation 1A (Farassat 2007, NASA/TM-2007-214853; Brentner &
//!   Farassat 2003, Prog. Aerosp. Sci. 39), on solid walls (loading noise from the wall
//!   pressure, thickness noise when they move) or on a permeable surface around the sources, the
//!   quadrupoles outside it neglected; or
//! * Curle's compact dipole (Curle 1955, Proc. R. Soc. Lond. A 231): the walls' total force, for
//!   bodies much smaller than the wavelength.
//!
//! The far field is still fluid with the speed of sound and density of the region's fluid, or
//! moves at the inlet's velocity past the body as in a wind tunnel (the receivers then move with
//! the body, as microphones in the tunnel do). Levels are in decibels re 20 µPa in gases and
//! 1 µPa in water (ISO 1683:2015).

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Phases, Setup};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// How the far field is computed from the recorded surfaces.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum AcousticMethod {
    /// Ffowcs Williams–Hawkings, Farassat's formulation 1A: surfaces of any size, at rest or
    /// moving, solid or permeable ("FW-H" in STAR-CCM+ and Fluent).
    #[default]
    Fwh,
    /// Curle's compact dipole: the walls' total force radiates from one point. Only for bodies
    /// much smaller than the wavelength (k a ≪ 1) that do not move ("Curle" in Fluent's broadband
    /// models; "compact" FW-H).
    Curle,
}

impl AcousticMethod {
    pub fn label(self) -> &'static str {
        match self {
            AcousticMethod::Fwh => "Ffowcs Williams–Hawkings (FW-H, formulation 1A)",
            AcousticMethod::Curle => "Curle (compact dipole)",
        }
    }
}

/// The shape of a source surface.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SourceShape {
    /// Solid walls ("impermeable" FW-H surface): the part surfaces named, "<part>/<surface>",
    /// or every surface of a part as "<part>/*". Their pressure makes the loading noise; when
    /// they move, they also make thickness noise.
    Walls { surfaces: Vec<String> },
    /// A permeable ("porous") sphere around the sources: the flow's density, velocity and
    /// pressure on it carry the sound of everything inside, turbulence in the wake included.
    Sphere { center: [f64; 3], radius: f64 },
    /// A permeable cylinder from `base` along `axis` (a vector: its length is the cylinder's),
    /// closed by its two end caps unless `caps` is false.
    Cylinder {
        base: [f64; 3],
        axis: [f64; 3],
        radius: f64,
        #[serde(default = "yes")]
        caps: bool,
    },
    /// A permeable box between two corners.
    Box { min: [f64; 3], max: [f64; 3] },
}

fn yes() -> bool {
    true
}

impl SourceShape {
    /// A permeable data surface rather than solid walls.
    pub fn permeable(&self) -> bool {
        !matches!(self, SourceShape::Walls { .. })
    }

    /// A length that sizes the shape (its radius, or half its smallest side), m; None for walls.
    pub fn size(&self) -> Option<f64> {
        match self {
            SourceShape::Walls { .. } => None,
            SourceShape::Sphere { radius, .. } | SourceShape::Cylinder { radius, .. } => Some(*radius),
            SourceShape::Box { min, max } => Some((0..3).map(|i| (max[i] - min[i]).abs()).fold(f64::INFINITY, f64::min) / 2.0),
        }
    }

    /// Whether `p` lies inside the permeable shape (walls: never).
    pub fn contains(&self, p: [f64; 3]) -> bool {
        match self {
            SourceShape::Walls { .. } => false,
            SourceShape::Sphere { center, radius } => dist(p, *center) < *radius,
            SourceShape::Cylinder { base, axis, radius, .. } => {
                let l2 = dot(*axis, *axis);
                if l2 <= 0.0 {
                    return false;
                }
                let d = sub(p, *base);
                let s = dot(d, *axis) / l2;
                let radial = sub(d, scale(*axis, s));
                (0.0..=1.0).contains(&s) && dot(radial, radial).sqrt() < *radius
            }
            SourceShape::Box { min, max } => (0..3).all(|i| p[i] > min[i].min(max[i]) && p[i] < max[i].max(min[i])),
        }
    }

    /// What is wrong with the shape, in plain words.
    pub fn problem(&self) -> Option<String> {
        let finite = |v: &[f64; 3]| v.iter().all(|x| x.is_finite());
        match self {
            SourceShape::Walls { surfaces } if surfaces.is_empty() => Some("it names no wall surface: pick the part surfaces whose sound you want".into()),
            SourceShape::Walls { .. } => None,
            SourceShape::Sphere { center, radius } => {
                (!(finite(center) && radius.is_finite() && *radius > 0.0)).then(|| "the sphere needs a centre and a radius above zero".into())
            }
            SourceShape::Cylinder { base, axis, radius, .. } => (!(finite(base) && finite(axis) && dot(*axis, *axis) > 0.0 && radius.is_finite() && *radius > 0.0))
                .then(|| "the cylinder needs a base point, an axis with a length and a radius above zero".into()),
            SourceShape::Box { min, max } => {
                (!(finite(min) && finite(max) && (0..3).all(|i| max[i] > min[i]))).then(|| "the box's max corner must lie above its min corner along x, y and z".into())
            }
        }
    }
}

/// Where the sound comes from: solid walls or a permeable surface around the sources.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SourceSurface {
    pub name: String,
    pub shape: SourceShape,
    /// Side of the panels a permeable surface is cut into, m (walls use the mesh faces).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub panel_size: Option<Resolved<f64>>,
}

/// Where the sound is heard.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ReceiverShape {
    /// One microphone.
    Point { position: [f64; 3] },
    /// `count` microphones evenly spaced from `from` to `to`.
    Line { from: [f64; 3], to: [f64; 3], count: usize },
    /// `count` microphones on a circular arc ("directivity arc") of `radius` round `center`,
    /// in the plane normal to `normal`, from the angle `from_deg` to `to_deg` measured from the
    /// direction `start` (turning right-handed about `normal`).
    Arc { center: [f64; 3], normal: [f64; 3], start: [f64; 3], radius: f64, from_deg: f64, to_deg: f64, count: usize },
    /// `count` microphones spread evenly over a sphere (a Fibonacci lattice): the directivity
    /// all round, and the sound power through it.
    Sphere { center: [f64; 3], radius: f64, count: usize },
}

/// The most microphones one receiver may hold.
pub const MAX_RECEIVER_POINTS: usize = 2000;

impl ReceiverShape {
    /// The microphones' positions, m.
    pub fn points(&self) -> Vec<[f64; 3]> {
        match self {
            ReceiverShape::Point { position } => vec![*position],
            ReceiverShape::Line { from, to, count } => {
                let n = (*count).clamp(1, MAX_RECEIVER_POINTS);
                if n == 1 {
                    return vec![*from];
                }
                (0..n).map(|k| add(*from, scale(sub(*to, *from), k as f64 / (n - 1) as f64))).collect()
            }
            ReceiverShape::Arc { center, normal, start, radius, from_deg, to_deg, count } => {
                let n = (*count).clamp(1, MAX_RECEIVER_POINTS);
                let nn = unit(*normal);
                // the start direction made normal to the arc's axis
                let e1 = unit(sub(*start, scale(nn, dot(*start, nn))));
                let e2 = cross(nn, e1);
                (0..n)
                    .map(|k| {
                        let a = if n == 1 { *from_deg } else { from_deg + (to_deg - from_deg) * k as f64 / (n - 1) as f64 }.to_radians();
                        add(*center, scale(add(scale(e1, a.cos()), scale(e2, a.sin())), *radius))
                    })
                    .collect()
            }
            ReceiverShape::Sphere { center, radius, count } => {
                fibonacci_sphere((*count).clamp(1, MAX_RECEIVER_POINTS)).into_iter().map(|d| add(*center, scale(d, *radius))).collect()
            }
        }
    }

    pub fn problem(&self) -> Option<String> {
        let finite = |v: &[f64; 3]| v.iter().all(|x| x.is_finite());
        let count = |c: usize| (c == 0 || c > MAX_RECEIVER_POINTS).then(|| format!("give between 1 and {MAX_RECEIVER_POINTS} microphones"));
        match self {
            ReceiverShape::Point { position } => (!finite(position)).then(|| "the position must be three numbers".into()),
            ReceiverShape::Line { from, to, count: c } => (!(finite(from) && finite(to))).then(|| "the line needs two end points".into()).or_else(|| count(*c)),
            ReceiverShape::Arc { center, normal, start, radius, from_deg, to_deg, count: c } => {
                let n = unit(*normal);
                let along = sub(*start, scale(n, dot(*start, n)));
                if !(finite(center) && finite(normal) && finite(start) && from_deg.is_finite() && to_deg.is_finite()) || dot(*normal, *normal) == 0.0 {
                    Some("the arc needs a centre, a normal and a start direction".into())
                } else if dot(along, along) < 1e-12 * dot(*start, *start).max(1e-300) {
                    Some("the arc's start direction must not be along its normal".into())
                } else if !(radius.is_finite() && *radius > 0.0) {
                    Some("the arc's radius must be above zero".into())
                } else {
                    count(*c)
                }
            }
            ReceiverShape::Sphere { center, radius, count: c } => {
                if !(finite(center) && radius.is_finite() && *radius > 0.0) {
                    Some("the sphere needs a centre and a radius above zero".into())
                } else {
                    count(*c)
                }
            }
        }
    }
}

/// `n` directions spread evenly over the unit sphere (the golden-angle spiral).
pub fn fibonacci_sphere(n: usize) -> Vec<[f64; 3]> {
    let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    (0..n)
        .map(|k| {
            let z = 1.0 - 2.0 * (k as f64 + 0.5) / n as f64;
            let r = (1.0 - z * z).max(0.0).sqrt();
            let phi = golden * k as f64;
            [r * phi.cos(), r * phi.sin(), z]
        })
        .collect()
}

/// A named group of microphones.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Receiver {
    pub name: String,
    pub shape: ReceiverShape,
}

impl Receiver {
    /// The microphones' names and positions: the receiver's name for one, "<name> #k" (from 1)
    /// for several.
    pub fn microphones(&self) -> Vec<(String, [f64; 3])> {
        let p = self.shape.points();
        if p.len() == 1 {
            return vec![(self.name.clone(), p[0])];
        }
        p.into_iter().enumerate().map(|(k, x)| (format!("{} #{}", self.name, k + 1), x)).collect()
    }
}

/// How the recorded pressures are turned into spectra.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SpectrumSettings {
    /// Blocks the receiver's pressure record is cut into, half overlapping, each with a Hann
    /// window; their spectra are averaged (Welch 1967). More blocks give a smoother spectrum
    /// with a coarser frequency resolution.
    #[serde(default = "SpectrumSettings::default_blocks")]
    pub blocks: u32,
    /// Leave out the start of the receiver's record, s of reception time (the start-up of the
    /// flow, before it settles); 0 keeps it all.
    #[serde(default)]
    pub skip: f64,
}

impl SpectrumSettings {
    pub const BLOCKS: u32 = 8;
    fn default_blocks() -> u32 {
        SpectrumSettings::BLOCKS
    }
}

impl Default for SpectrumSettings {
    fn default() -> Self {
        SpectrumSettings { blocks: SpectrumSettings::BLOCKS, skip: 0.0 }
    }
}

/// Far-field noise of a case.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Acoustics {
    #[serde(default)]
    pub method: AcousticMethod,
    /// Where the sound comes from.
    #[serde(default)]
    pub sources: Vec<SourceSurface>,
    /// Where it is heard.
    #[serde(default)]
    pub receivers: Vec<Receiver>,
    /// Speed of sound in the far field, m/s (automatic: from the region's fluid).
    #[serde(default = "Acoustics::auto_sound_speed")]
    pub speed_of_sound: Resolved<f64>,
    /// Density of the far field, kg/m³ (automatic: the region's fluid).
    #[serde(default = "Acoustics::auto_density")]
    pub density: Resolved<f64>,
    /// Reference pressure of the levels in dB, Pa (automatic: 20 µPa in a gas, 1 µPa in a
    /// liquid).
    #[serde(default = "Acoustics::auto_reference")]
    pub reference_pressure: Resolved<f64>,
    /// Velocity of the far field past the body, m/s, in the mesh's axes (automatic: the inlet's;
    /// zero without an inlet). Receivers keep their place relative to the body, as microphones in
    /// a wind tunnel do.
    #[serde(default = "Acoustics::still")]
    pub mean_flow: Resolved<[f64; 3]>,
    /// Record the surfaces every this many time steps (automatic: from the highest frequency of
    /// interest, else every step).
    #[serde(default = "Acoustics::every_step")]
    pub sample_every: Resolved<u32>,
    /// Start recording at this time, s (0: from the start of the run).
    #[serde(default)]
    pub start: f64,
    /// Highest frequency of interest, Hz: the advisor checks the time step and the cells
    /// against it, and the record's sampling and panel sizes follow it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_frequency: Option<f64>,
    #[serde(default)]
    pub spectrum: SpectrumSettings,
}

impl Default for Acoustics {
    fn default() -> Self {
        Acoustics {
            method: AcousticMethod::Fwh,
            sources: vec![],
            receivers: vec![],
            speed_of_sound: Acoustics::auto_sound_speed(),
            density: Acoustics::auto_density(),
            reference_pressure: Acoustics::auto_reference(),
            mean_flow: Acoustics::still(),
            sample_every: Acoustics::every_step(),
            start: 0.0,
            max_frequency: None,
            spectrum: SpectrumSettings::default(),
        }
    }
}

/// Speed of sound in air at 15 °C (ISA sea level), m/s: √(γ R T) with γ = 1.4,
/// R = 287.05 J/(kg K), T = 288.15 K.
pub const AIR_SOUND_SPEED: f64 = 340.29;
/// Speed of sound in pure water at 20 °C, m/s (Del Grosso & Mader 1972, J. Acoust. Soc. Am. 52).
pub const WATER_SOUND_SPEED: f64 = 1482.3;
/// Speed of sound in sea water at 15 °C and 35 g/kg at the surface, m/s (Mackenzie 1981,
/// J. Acoust. Soc. Am. 70, nine-term equation).
pub const SEA_WATER_SOUND_SPEED: f64 = 1506.7;
/// Reference sound pressure in gases and in water, Pa (ISO 1683:2015).
pub const P_REF_AIR: f64 = 20e-6;
pub const P_REF_WATER: f64 = 1e-6;

/// What the far field is made of, from the region's fluid.
#[derive(Clone, Debug, PartialEq)]
pub struct Medium {
    pub fluid: String,
    pub liquid: bool,
    pub density: f64,
    pub sound_speed: Resolved<f64>,
}

impl Acoustics {
    fn auto_sound_speed() -> Resolved<f64> {
        Resolved::auto(AIR_SOUND_SPEED, "acoustics.sound_speed", "air at 15 °C: c = √(γ R T)", vec![])
    }
    fn auto_density() -> Resolved<f64> {
        Resolved::auto(1.225, "acoustics.density", "the region's fluid's density", vec![])
    }
    fn auto_reference() -> Resolved<f64> {
        Resolved::auto(P_REF_AIR, "acoustics.reference_pressure", "20 µPa in a gas (ISO 1683)", vec![])
    }
    fn still() -> Resolved<[f64; 3]> {
        Resolved::auto([0.0; 3], "acoustics.mean_flow", "the fluid far away is at rest (no inlet)", vec![])
    }
    fn every_step() -> Resolved<u32> {
        Resolved::auto(1, "acoustics.sample_every", "every time step", vec![])
    }

    /// The microphones of all receivers, in order: (receiver, microphone name, position).
    pub fn microphones(&self) -> Vec<(String, String, [f64; 3])> {
        self.receivers.iter().flat_map(|r| r.microphones().into_iter().map(move |(n, x)| (r.name.clone(), n, x))).collect()
    }

    /// The highest frequency the record resolves with `dt` between time steps: half the
    /// sampling rate (Nyquist), Hz.
    pub fn nyquist(&self, dt: f64) -> f64 {
        0.5 / (dt * self.sample_every.value.max(1) as f64)
    }
}

/// The far field's fluid: the first region's single phase, or the gas of a free surface (sound
/// in air above water); None when the setup has no region with a known material.
pub fn medium(s: &Setup) -> Option<Medium> {
    let r = s.regions.get(0)?;
    let c = s.physics.by_name(&r.physics)?;
    let name = match &c.phases {
        Phases::Single { material } => material.clone(),
        Phases::FreeSurface { gas, .. } => gas.clone(),
    };
    let m = s.material(&name)?;
    let liquid = m.density > 100.0;
    let lower = name.to_lowercase();
    let input = |v: String| vec![Input::new("fluid", format!("{name} ({v})")).at(NodePath::new(&["materials", &name]))];
    let sound_speed = if !liquid {
        let t = c.energy.as_ref().map_or(crate::thermal::Energy::STANDARD_TEMPERATURE, |e| e.initial_temperature);
        let gas = s.gas(c).and_then(|g| g.ok()).unwrap_or(crate::gas::IdealGas::AIR);
        let v = gas.sound_speed(t);
        Resolved::auto((v * 100.0).round() / 100.0, "acoustics.sound_speed", "a gas: c = √(γ R T) at the physics' temperature", {
            let mut i = input(format!("γ = {}", gas.gamma));
            i.push(Input::new("temperature", format!("{t} K")));
            i
        })
    } else if lower.contains("sea") {
        Resolved::auto(SEA_WATER_SOUND_SPEED, "acoustics.sound_speed", "sea water at 15 °C, 35 g/kg (Mackenzie 1981)", input("sea water".into()))
    } else {
        Resolved::auto(WATER_SOUND_SPEED, "acoustics.sound_speed", "fresh water at 20 °C (Del Grosso & Mader 1972); set it for another liquid", input("a liquid".into()))
    };
    // an ideal gas's density is the free stream's
    let density = s.free_stream(r).map_or(m.density, |f| f.density);
    Some(Medium { fluid: name, liquid, density, sound_speed })
}

/// The velocity of the flow into the first region (the first inlet's or free stream's), m/s.
pub fn inflow_velocity(s: &Setup) -> Option<[f64; 3]> {
    let r = s.regions.get(0)?;
    if let Some(f) = s.free_stream(r) {
        return Some(f.velocity);
    }
    r.boundaries.iter().find_map(|b| match &b.kind {
        BoundaryKind::Inlet { speed, .. } => b.inflow_direction().map(|d| scale(d, *speed)),
        _ => None,
    })
}

/// The automatic panel size of a permeable surface: 32 panels round its circumference (a box:
/// 16 along its shortest side), and at least 8 per wavelength of the highest frequency of
/// interest.
pub fn auto_panel_size(shape: &SourceShape, c0: f64, f_max: Option<f64>) -> Option<Resolved<f64>> {
    let size = shape.size()?;
    let (around, how) = match shape {
        SourceShape::Box { .. } => (size * 2.0 / 16.0, "16 panels along the box's shortest side"),
        _ => (2.0 * std::f64::consts::PI * size / 32.0, "32 panels round the circumference"),
    };
    let mut inputs = vec![Input::new("size", format!("{size} m"))];
    let mut v = around;
    let mut formula = how.to_string();
    if let Some(f) = f_max.filter(|f| f.is_finite() && *f > 0.0) {
        let w = c0 / f / 8.0;
        inputs.push(Input::new("highest frequency of interest", format!("{f} Hz")).at("acoustics"));
        if w < v {
            v = w;
            formula = "8 panels per wavelength of the highest frequency of interest, λ = c / f".into();
        }
    }
    Some(Resolved::auto(sig3(v), "acoustics.panel_size", formula, inputs))
}

/// The automatic recording interval in time steps: at least 16 samples a period of the highest
/// frequency of interest (Nyquist needs 2; the time derivatives and interpolation of FW-H
/// want more), else every step.
pub fn auto_sample_every(dt: Option<f64>, f_max: Option<f64>) -> Resolved<u32> {
    match (dt.filter(|d| d.is_finite() && *d > 0.0), f_max.filter(|f| f.is_finite() && *f > 0.0)) {
        (Some(dt), Some(f)) => {
            let n = ((1.0 / (16.0 * f * dt)).floor() as u32).max(1);
            Resolved::auto(
                n,
                "acoustics.sample_every",
                "16 samples a period of the highest frequency of interest: n = 1 / (16 f Δt)",
                vec![Input::new("time step", format!("{dt:e} s")), Input::new("highest frequency of interest", format!("{f} Hz")).at("acoustics")],
            )
        }
        _ => Acoustics::every_step(),
    }
}

fn sig3(v: f64) -> f64 {
    if v == 0.0 || !v.is_finite() {
        return v;
    }
    let e = 10f64.powf(v.abs().log10().floor() - 2.0);
    (v / e).round() * e
}

/// Recompute the automatic values of the setup's acoustics (none: nothing to do).
pub fn refresh(s: &mut Setup) {
    let Some(a) = s.acoustics.as_ref() else { return };
    let medium = medium(s);
    let flow = inflow_velocity(s);
    let dt = s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics)).map(|c| c.time_step.value).filter(|d| *d > 0.0);
    let f_max = a.max_frequency;
    let mut a = a.clone();
    if let Some(m) = &medium {
        a.speed_of_sound.refresh(m.sound_speed.clone());
        a.density.refresh(Resolved::auto(
            m.density,
            "acoustics.density",
            "the region's fluid's density",
            vec![Input::new("fluid", &m.fluid).at(NodePath::new(&["materials", &m.fluid]))],
        ));
        let (p, why) = if m.liquid { (P_REF_WATER, "1 µPa in a liquid (ISO 1683)") } else { (P_REF_AIR, "20 µPa in a gas (ISO 1683)") };
        a.reference_pressure.refresh(Resolved::auto(p, "acoustics.reference_pressure", why, vec![Input::new("fluid", &m.fluid)]));
    }
    match flow {
        Some(u) if u.iter().any(|x| *x != 0.0) => {
            a.mean_flow.refresh(Resolved::auto(
                u,
                "acoustics.mean_flow",
                "the inlet's velocity: the fluid far away streams past the body and the receivers keep their place relative to it, as microphones in a wind tunnel",
                vec![Input::new("inflow", format!("{:.4} m/s", (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt()))],
            ));
        }
        _ => {
            a.mean_flow.refresh(Acoustics::still());
        }
    }
    a.sample_every.refresh(auto_sample_every(dt, f_max));
    let c0 = a.speed_of_sound.value;
    for src in a.sources.iter_mut() {
        match auto_panel_size(&src.shape, c0, f_max) {
            Some(auto) => match src.panel_size.as_mut() {
                Some(p) => {
                    p.refresh(auto);
                }
                None => src.panel_size = Some(auto),
            },
            None => src.panel_size = None,
        }
    }
    s.acoustics = Some(a);
}

/// Whether surface `s` ("<part>/<surface>") is one a walls source names (exactly, or as
/// "<part>/*").
pub fn names_surface(names: &[String], s: &str) -> bool {
    names.iter().any(|n| n == s || n.strip_suffix("/*").is_some_and(|p| s.split_once('/').is_some_and(|(part, _)| part == p)))
}

/// Problems with the setup's acoustics, at tree nodes under `acoustics`.
pub fn issues(s: &Setup) -> Vec<Issue> {
    let Some(a) = &s.acoustics else { return vec![] };
    let mut v = vec![];
    let node = NodePath::from("acoustics");
    if a.sources.is_empty() {
        v.push(
            Issue::warning(node.clone(), "far-field noise has no source surface: add the part's walls, or a permeable surface round the part and its wake")
                .rule("acoustics.no_source")
                .fix(
                    "Use the part's walls",
                    "acoustics.source",
                    json!({"name": "Walls", "source": {"type": "walls", "surfaces": s.parts.iter().map(|p| format!("{}/*", p.name)).collect::<Vec<_>>()}}),
                ),
        );
    }
    if a.receivers.is_empty() {
        v.push(Issue::warning(node.clone(), "far-field noise has no receiver: add a microphone where the sound should be heard").rule("acoustics.no_receiver"));
    }
    for (what, x) in [("speed of sound", a.speed_of_sound.value), ("far-field density", a.density.value), ("reference pressure", a.reference_pressure.value)] {
        if !(x.is_finite() && x > 0.0) {
            v.push(Issue::error(node.clone(), format!("the {what} must be above zero")).rule("acoustics.medium"));
        }
    }
    let u = a.mean_flow.value;
    let m = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt() / a.speed_of_sound.value.max(1e-300);
    if m.is_nan() || m >= 1.0 {
        v.push(
            Issue::error(node.clone(), format!("the mean flow past the receivers is at Mach {m:.2}: the far-field formulation here is for subsonic flow")).rule("acoustics.medium"),
        );
    }
    if let Some(f) = a.max_frequency {
        if !(f.is_finite() && f > 0.0) {
            v.push(Issue::error(node.clone(), "the highest frequency of interest must be above zero").rule("acoustics.max_frequency"));
        }
    }
    if a.spectrum.blocks == 0 || !(a.spectrum.skip.is_finite() && a.spectrum.skip >= 0.0) || !(a.start.is_finite() && a.start >= 0.0) {
        v.push(Issue::error(node.clone(), "the spectrum needs at least one block, and the start and the time left out zero or more").rule("acoustics.spectrum"));
    }
    let surfaces = s.named_surfaces();
    let mut names: Vec<&str> = vec![];
    for src in &a.sources {
        let n = NodePath::new(&["acoustics", "sources", &src.name]);
        if names.contains(&src.name.as_str()) {
            v.push(Issue::error(n.clone(), format!("two source surfaces are called \"{}\"", src.name)).rule("acoustics.duplicate"));
        }
        names.push(&src.name);
        if let Some(p) = src.shape.problem() {
            v.push(Issue::error(n.clone(), format!("source surface \"{}\": {p}", src.name)).rule("acoustics.source_shape"));
        }
        if let SourceShape::Walls { surfaces: chosen } = &src.shape {
            for c in chosen {
                let found = if let Some(part) = c.strip_suffix("/*") { s.parts.iter().any(|p| p.name == part) } else { surfaces.iter().any(|x| x == c) };
                if !found {
                    v.push(
                        Issue::error(n.clone(), format!("source surface \"{}\" names \"{c}\", which is not a surface of the parts or of an imported mesh", src.name))
                            .rule("acoustics.surface_unknown"),
                    );
                }
            }
        }
        if let Some(p) = &src.panel_size {
            if !(p.value.is_finite() && p.value > 0.0) {
                v.push(Issue::error(n.clone(), "the panel size must be above zero").rule("acoustics.panel_size"));
            }
        }
        if a.method == AcousticMethod::Curle && src.shape.permeable() {
            v.push(
                Issue::warning(n.clone(), format!("Curle's compact dipole takes the walls' force: the permeable surface \"{}\" is left out (use FW-H for it)", src.name))
                    .rule("acoustics.curle_permeable"),
            );
        }
    }
    let mut rnames: Vec<&str> = vec![];
    for r in &a.receivers {
        let n = NodePath::new(&["acoustics", "receivers", &r.name]);
        if rnames.contains(&r.name.as_str()) {
            v.push(Issue::error(n.clone(), format!("two receivers are called \"{}\"", r.name)).rule("acoustics.duplicate"));
        }
        rnames.push(&r.name);
        if let Some(p) = r.shape.problem() {
            v.push(Issue::error(n.clone(), format!("receiver \"{}\": {p}", r.name)).rule("acoustics.receiver_shape"));
            continue;
        }
        if a.method == AcousticMethod::Fwh {
            let inside: Vec<&SourceSurface> = a.sources.iter().filter(|src| src.shape.permeable() && r.shape.points().iter().any(|x| src.shape.contains(*x))).collect();
            if let Some(src) = inside.first() {
                v.push(
                    Issue::warning(
                        n.clone(),
                        format!("receiver \"{}\" lies inside the permeable surface \"{}\": FW-H gives the sound outside it only; move the receiver out", r.name, src.name),
                    )
                    .rule("acoustics.receiver_inside"),
                );
            }
        }
    }
    v
}

/// Switch far-field noise on with `a` (None: off). Returns the node it touched.
pub fn set(s: &mut Setup, a: Option<Acoustics>) -> NodePath {
    s.acoustics = a;
    NodePath::from("acoustics")
}

/// Add or replace the source surface `name` (None: remove it).
pub fn set_source(s: &mut Setup, name: &str, shape: Option<SourceShape>, panel_size: Option<f64>) -> Result<NodePath, String> {
    let name = name.trim();
    if name.is_empty() || name.contains('/') {
        return Err("give the source surface a name without \"/\"".into());
    }
    let a = s.acoustics.get_or_insert_with(Acoustics::default);
    let at = a.sources.iter().position(|x| x.name == name);
    match (shape, at) {
        (None, Some(i)) => {
            a.sources.remove(i);
            return Ok(NodePath::from("acoustics"));
        }
        (None, None) => return Err(format!("no source surface named \"{name}\"")),
        (Some(shape), at) => {
            if panel_size.is_some_and(|p| !(p.is_finite() && p > 0.0)) {
                return Err("the panel size must be above zero".into());
            }
            let panel_size = match (panel_size, shape.permeable()) {
                (Some(p), true) => Some(Resolved::user(p)),
                // the automatic size is set by the next refresh
                _ => at.and_then(|i| a.sources[i].panel_size.clone()).filter(|p| p.locked && shape.permeable()),
            };
            let new = SourceSurface { name: name.to_string(), shape, panel_size };
            match at {
                Some(i) => a.sources[i] = new,
                None => a.sources.push(new),
            }
        }
    }
    Ok(NodePath::new(&["acoustics", "sources", name]))
}

/// Add or replace the receiver `name` (None: remove it).
pub fn set_receiver(s: &mut Setup, name: &str, shape: Option<ReceiverShape>) -> Result<NodePath, String> {
    let name = name.trim();
    if name.is_empty() || name.contains('/') {
        return Err("give the receiver a name without \"/\"".into());
    }
    let a = s.acoustics.get_or_insert_with(Acoustics::default);
    let at = a.receivers.iter().position(|x| x.name == name);
    match (shape, at) {
        (None, Some(i)) => {
            a.receivers.remove(i);
            Ok(NodePath::from("acoustics"))
        }
        (None, None) => Err(format!("no receiver named \"{name}\"")),
        (Some(shape), Some(i)) => {
            a.receivers[i].shape = shape;
            Ok(NodePath::new(&["acoustics", "receivers", name]))
        }
        (Some(shape), None) => {
            a.receivers.push(Receiver { name: name.to_string(), shape });
            Ok(NodePath::new(&["acoustics", "receivers", name]))
        }
    }
}

// ------------------------------------------------------------------ small vector helpers

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = dot(a, a).sqrt();
    if n > 0.0 {
        scale(a, 1.0 / n)
    } else {
        a
    }
}
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::templates::wind_tunnel;

    fn tunnel() -> Setup {
        wind_tunnel("part.stl".into(), 1.0, 30.0, crate::setup::material("Air").unwrap())
    }

    #[test]
    fn receivers_lay_out_their_microphones() {
        let line = ReceiverShape::Line { from: [0.0; 3], to: [3.0, 0.0, 0.0], count: 4 };
        assert_eq!(line.points(), vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]]);
        let arc = ReceiverShape::Arc { center: [1.0, 0.0, 0.0], normal: [0.0, 0.0, 1.0], start: [1.0, 0.0, 0.0], radius: 2.0, from_deg: 0.0, to_deg: 90.0, count: 3 };
        let p = arc.points();
        assert!((p[2][0] - 1.0).abs() < 1e-12 && (p[2][1] - 2.0).abs() < 1e-12, "{p:?}");
        assert!((p[1][0] - (1.0 + 2f64.sqrt())).abs() < 1e-12, "{p:?}");
        let sphere = ReceiverShape::Sphere { center: [0.0; 3], radius: 3.0, count: 100 };
        let p = sphere.points();
        assert_eq!(p.len(), 100);
        assert!(p.iter().all(|x| (dot(*x, *x).sqrt() - 3.0).abs() < 1e-9));
        let mean: [f64; 3] = std::array::from_fn(|i| p.iter().map(|x| x[i]).sum::<f64>() / 100.0);
        assert!(dot(mean, mean).sqrt() < 0.05, "evenly spread: {mean:?}");
        let r = Receiver { name: "Mic".into(), shape: line };
        assert_eq!(r.microphones()[3].0, "Mic #4");
        assert!(ReceiverShape::Arc { center: [0.0; 3], normal: [0.0, 0.0, 1.0], start: [0.0, 0.0, 2.0], radius: 1.0, from_deg: 0.0, to_deg: 1.0, count: 2 }.problem().is_some());
    }

    #[test]
    fn automatic_values_follow_the_fluid_and_the_inlet() {
        let mut s = tunnel();
        set_receiver(&mut s, "Mic", Some(ReceiverShape::Point { position: [0.0, 5.0, 0.0] })).unwrap();
        set_source(&mut s, "Around", Some(SourceShape::Sphere { center: [0.0; 3], radius: 1.0 }), None).unwrap();
        refresh(&mut s);
        let a = s.acoustics.as_ref().unwrap();
        assert!((a.speed_of_sound.value - 340.29).abs() < 0.05, "{}", a.speed_of_sound.value);
        assert_eq!(a.reference_pressure.value, 20e-6);
        assert!((a.mean_flow.value[0] - 30.0).abs() < 1e-9, "{:?}", a.mean_flow.value);
        let p = a.sources[0].panel_size.as_ref().unwrap();
        assert!(p.is_auto() && (p.value - 2.0 * std::f64::consts::PI / 32.0).abs() < 1e-3, "{p:?}");
        // water: 1482 m/s and 1 µPa
        let water = crate::setup::material("Water").unwrap();
        let mut w = wind_tunnel("part.stl".into(), 1.0, 2.0, water);
        w.acoustics = Some(Acoustics::default());
        refresh(&mut w);
        let a = w.acoustics.as_ref().unwrap();
        assert_eq!((a.speed_of_sound.value, a.reference_pressure.value), (WATER_SOUND_SPEED, P_REF_WATER));
        assert!((a.density.value - 998.2).abs() < 1e-9);
        // a value you set stays
        let mut a = a.clone();
        a.speed_of_sound.set(1450.0);
        w.acoustics = Some(a);
        refresh(&mut w);
        assert_eq!(w.acoustics.as_ref().unwrap().speed_of_sound.value, 1450.0);
        // the highest frequency of interest sets the sampling and the panels
        assert_eq!(auto_sample_every(Some(1e-5), Some(1000.0)).value, 6);
        let fine = auto_panel_size(&SourceShape::Sphere { center: [0.0; 3], radius: 1.0 }, 340.0, Some(1000.0)).unwrap();
        assert!((fine.value - 0.0425).abs() < 1e-6, "{fine:?}");
    }

    #[test]
    fn checks_name_what_is_wrong() {
        let mut s = tunnel();
        s.acoustics = Some(Acoustics::default());
        refresh(&mut s);
        let rules: Vec<String> = issues(&s).into_iter().map(|i| i.rule).collect();
        assert!(rules.contains(&"acoustics.no_source".to_string()) && rules.contains(&"acoustics.no_receiver".to_string()), "{rules:?}");
        set_source(&mut s, "Walls", Some(SourceShape::Walls { surfaces: vec!["Nope/x".into()] }), None).unwrap();
        set_source(&mut s, "Ball", Some(SourceShape::Sphere { center: [0.0; 3], radius: 2.0 }), None).unwrap();
        set_receiver(&mut s, "Close", Some(ReceiverShape::Point { position: [0.5, 0.0, 0.0] })).unwrap();
        refresh(&mut s);
        let rules: Vec<String> = issues(&s).into_iter().map(|i| i.rule).collect();
        assert!(rules.contains(&"acoustics.surface_unknown".to_string()) && rules.contains(&"acoustics.receiver_inside".to_string()), "{rules:?}");
        let part = s.parts.get(0).unwrap().name.clone();
        set_source(&mut s, "Walls", Some(SourceShape::Walls { surfaces: vec![format!("{part}/*")] }), None).unwrap();
        set_receiver(&mut s, "Close", Some(ReceiverShape::Point { position: [0.0, 10.0, 0.0] })).unwrap();
        assert!(issues(&s).is_empty(), "{:?}", issues(&s));
        // removing
        set_source(&mut s, "Ball", None, None).unwrap();
        assert!(set_receiver(&mut s, "Nope", None).is_err());
        assert_eq!(s.acoustics.as_ref().unwrap().sources.len(), 1);
        assert!(names_surface(&[format!("{part}/*")], &format!("{part}/surface")));
    }

    #[test]
    fn old_and_short_case_files_read() {
        // every field has a default: `{}` is far-field noise with automatic values
        let a: Acoustics = serde_json::from_str("{}").unwrap();
        assert_eq!(a, Acoustics::default());
        let a: Acoustics =
            serde_json::from_value(json!({"method": "curle", "receivers": [{"name": "M", "shape": {"type": "point", "position": [0, 1, 0]}}], "speed_of_sound": 343.0})).unwrap();
        assert_eq!(a.method, AcousticMethod::Curle);
        assert!(a.speed_of_sound.locked && a.speed_of_sound.value == 343.0);
        let back: Acoustics = serde_json::from_value(serde_json::to_value(&a).unwrap()).unwrap();
        assert_eq!(back, a);
        // a setup without acoustics has none, and writes none
        let s: Setup = serde_json::from_str("{}").unwrap();
        assert!(s.acoustics.is_none());
        assert!(serde_json::to_value(&s).unwrap().get("acoustics").is_none());
    }
}
