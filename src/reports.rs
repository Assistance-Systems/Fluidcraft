// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the reports beyond forces, moments and probes compute.
//!
//! Surface statistics ("Surface statistic" and "Pressure drop" reports) reduce the faces of
//! boundaries and derived parts to one number per sample. Each face brings its area A, the value
//! φ of the report's field there, its mass flux ṁ (kg/s, positive out of the fluid on a boundary,
//! along the surface's normal on a derived part) and its volume flux u·n A (m³/s):
//!
//! | Statistic | Value | STAR-CCM+ / Fluent |
//! |---|---|---|
//! | Area average | Σ φ A / Σ A | Surface Average / Area-Weighted Average |
//! | Mass flow average | Σ φ \|ṁ\| / Σ \|ṁ\| | Mass Flow Averaged / Mass-Weighted Average |
//! | Mass flow | Σ ṁ | Mass Flow / Mass Flow Rate |
//! | Volume flow | Σ u·n A | Volume Flow / Volume Flow Rate |
//! | Integral | Σ φ A | Surface Integral / Integral |
//! | Minimum, Maximum | over the faces | Minimum / Facet Minimum, Maximum / Facet Maximum |
//! | Standard deviation | √(Σ (φ − φ̄)² A / Σ A), φ̄ the area average | Surface Standard Deviation / Standard Deviation |
//! | Uniformity index | 1 − Σ \|φ − φ̄\| A / (2 \|φ̄\| Σ A) | Surface Uniformity / Uniformity Index (area-weighted) |
//! | Area | Σ A | Surface Area / Area |
//!
//! Faces whose value is not a number (outside the flow) are left out of the statistics of the
//! field; the flows and the area take every face.

use crate::case::{ObjectList, Report, ReportContext, ReportKind};
use crate::tunnel::Sample;
use fluidcraft_case::params::Values;
use fluidcraft_case::scene::FieldRef;
use fluidcraft_case::units::{parse_unit, Dim, Quantity};
use serde::{Deserialize, Deserializer, Serialize};
use std::cell::RefCell;
use std::rc::Rc;

/// What a surface statistic report computes over its faces.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SurfaceStat {
    /// Σ φ A / Σ A.
    #[default]
    AreaAverage,
    /// Σ φ |ṁ| / Σ |ṁ|: the value the flow carries through.
    MassFlowAverage,
    /// Σ ṁ, kg/s: positive out of the fluid (an inlet's is negative), along the normal of a
    /// derived part.
    MassFlow,
    /// Σ u·n A, m³/s, signed like the mass flow.
    VolumeFlow,
    /// Σ φ A.
    Integral,
    Minimum,
    Maximum,
    /// Area-weighted: √(Σ (φ − φ̄)² A / Σ A).
    StandardDeviation,
    /// Area-weighted: 1 − Σ |φ − φ̄| A / (2 |φ̄| Σ A); 1 for a uniform field.
    UniformityIndex,
    /// Σ A, m².
    Area,
}

impl SurfaceStat {
    pub const ALL: [SurfaceStat; 10] = [
        SurfaceStat::AreaAverage,
        SurfaceStat::MassFlowAverage,
        SurfaceStat::MassFlow,
        SurfaceStat::VolumeFlow,
        SurfaceStat::Integral,
        SurfaceStat::Minimum,
        SurfaceStat::Maximum,
        SurfaceStat::StandardDeviation,
        SurfaceStat::UniformityIndex,
        SurfaceStat::Area,
    ];

    pub fn label(self) -> &'static str {
        match self {
            SurfaceStat::AreaAverage => "Area average",
            SurfaceStat::MassFlowAverage => "Mass flow average",
            SurfaceStat::MassFlow => "Mass flow",
            SurfaceStat::VolumeFlow => "Volume flow",
            SurfaceStat::Integral => "Integral",
            SurfaceStat::Minimum => "Minimum",
            SurfaceStat::Maximum => "Maximum",
            SurfaceStat::StandardDeviation => "Standard deviation",
            SurfaceStat::UniformityIndex => "Uniformity index",
            SurfaceStat::Area => "Area",
        }
    }

    /// Whether it reads the report's field (the flows and the area do not).
    pub fn uses_field(self) -> bool {
        !matches!(self, SurfaceStat::MassFlow | SurfaceStat::VolumeFlow | SurfaceStat::Area)
    }

    /// Whether it needs the flow through the faces (mass flow average, mass and volume flow).
    pub fn uses_flux(self) -> bool {
        matches!(self, SurfaceStat::MassFlowAverage | SurfaceStat::MassFlow | SurfaceStat::VolumeFlow)
    }

    /// The SI unit of its values for a field in `field_unit` ("" when the field's unit is not
    /// known or it has none).
    pub fn unit(self, field_unit: &str) -> String {
        match self {
            SurfaceStat::MassFlow => "kg/s".into(),
            SurfaceStat::VolumeFlow => "m³/s".into(),
            SurfaceStat::Area => "m²".into(),
            SurfaceStat::UniformityIndex => String::new(),
            SurfaceStat::Integral => integral_unit(field_unit),
            _ => field_unit.into(),
        }
    }

    /// The statistic over `faces`; NaN when there is nothing to take it over.
    pub fn of(self, faces: &[FaceSample]) -> f64 {
        let valued = || faces.iter().filter(|f| f.value.is_finite() && f.area.is_finite());
        let area: f64 = valued().map(|f| f.area).sum();
        let average = || if area > 0.0 { valued().map(|f| f.value * f.area).sum::<f64>() / area } else { f64::NAN };
        match self {
            SurfaceStat::Area => {
                if faces.is_empty() {
                    f64::NAN
                } else {
                    faces.iter().map(|f| f.area).sum()
                }
            }
            SurfaceStat::MassFlow => sum_or_nan(faces.iter().map(|f| f.mass_flux)),
            SurfaceStat::VolumeFlow => sum_or_nan(faces.iter().map(|f| f.volume_flux)),
            SurfaceStat::Integral => sum_or_nan(valued().map(|f| f.value * f.area)),
            SurfaceStat::AreaAverage => average(),
            SurfaceStat::MassFlowAverage => {
                let (mut num, mut den) = (0.0, 0.0);
                for f in valued().filter(|f| f.mass_flux.is_finite()) {
                    num += f.value * f.mass_flux.abs();
                    den += f.mass_flux.abs();
                }
                if den > 0.0 {
                    num / den
                } else {
                    f64::NAN
                }
            }
            SurfaceStat::Minimum => valued().map(|f| f.value).reduce(f64::min).unwrap_or(f64::NAN),
            SurfaceStat::Maximum => valued().map(|f| f.value).reduce(f64::max).unwrap_or(f64::NAN),
            SurfaceStat::StandardDeviation => {
                let m = average();
                (valued().map(|f| (f.value - m) * (f.value - m) * f.area).sum::<f64>() / area).sqrt()
            }
            SurfaceStat::UniformityIndex => {
                let m = average();
                1.0 - valued().map(|f| (f.value - m).abs() * f.area).sum::<f64>() / (2.0 * m.abs() * area)
            }
        }
    }
}

/// The sum of `v`, NaN when it is empty.
fn sum_or_nan(v: impl Iterator<Item = f64>) -> f64 {
    v.fold(None, |s: Option<f64>, x| Some(s.unwrap_or(0.0) + x)).unwrap_or(f64::NAN)
}

/// The unit of a field's integral over an area: "Pa" gives "N", "m/s" gives "m³/s"; "" when the
/// field's unit is not known.
pub fn integral_unit(field_unit: &str) -> String {
    use fluidcraft_case::units::{parse_unit, Dim};
    if field_unit.trim().is_empty() {
        return "m²".into();
    }
    match parse_unit(field_unit) {
        Ok((f, d)) if (f - 1.0).abs() < 1e-12 => d.times(Dim::AREA, 1).map(fluidcraft_case::params::unit_of).unwrap_or_default(),
        _ => String::new(),
    }
}

/// One face of a surface statistic: its area (m²), the field's value there, the mass flux
/// through it (kg/s) and the volume flux (m³/s), both positive out of the fluid.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FaceSample {
    pub area: f64,
    pub value: f64,
    pub mass_flux: f64,
    pub volume_flux: f64,
}

/// Which pressure a pressure drop takes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PressureKind {
    /// p + ½ ρ |u|²: what the flow loses on its way.
    #[default]
    Total,
    /// p alone.
    Static,
}

impl PressureKind {
    pub fn label(self) -> &'static str {
        match self {
            PressureKind::Total => "Total pressure",
            PressureKind::Static => "Static pressure",
        }
    }

    /// The field it reads.
    pub fn field(self) -> &'static str {
        match self {
            PressureKind::Total => "Total pressure",
            PressureKind::Static => "Pressure",
        }
    }
}

/// How a pressure drop averages the pressure over each side.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Weighting {
    /// By the mass flow through each face ([`SurfaceStat::MassFlowAverage`]).
    #[default]
    MassFlow,
    /// By each face's area ([`SurfaceStat::AreaAverage`]).
    Area,
}

impl Weighting {
    pub fn label(self) -> &'static str {
        match self {
            Weighting::MassFlow => "Mass flow average",
            Weighting::Area => "Area average",
        }
    }

    /// The statistic that averages a side.
    pub fn statistic(self) -> SurfaceStat {
        match self {
            Weighting::MassFlow => SurfaceStat::MassFlowAverage,
            Weighting::Area => SurfaceStat::AreaAverage,
        }
    }
}

/// A field as a case file or a command gives it, optional: left out or null for none.
pub fn opt_field_ref<'de, D: Deserializer<'de>>(d: D) -> Result<Option<FieldRef>, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Either {
        Name(String),
        Ref(FieldRef),
    }
    Ok(Option::<Either>::deserialize(d)?.map(|e| match e {
        Either::Name(n) => FieldRef::new(n),
        Either::Ref(r) => r,
    }))
}

// ----------------------------------------------------------------------------------------
// Force breakdown, centre of pressure, volume and system reports

/// Which part of the force on a surface a force, moment or coefficient report takes: the whole
/// of it, the pressure's, or the wall shear's (Fluent: Force Report with Pressure, Viscous or
/// Total; STAR-CCM+: Force Report with Pressure and Shear).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ForcePart {
    /// Pressure and shear together.
    #[default]
    Total,
    /// The pressure force: the pressure on the wall, along its normal.
    Pressure,
    /// The shear force: the friction of the flow along the wall.
    Shear,
}

impl ForcePart {
    pub const ALL: [ForcePart; 3] = [ForcePart::Total, ForcePart::Pressure, ForcePart::Shear];

    pub fn is_total(&self) -> bool {
        *self == ForcePart::Total
    }

    pub fn label(self) -> &'static str {
        match self {
            ForcePart::Total => "Total",
            ForcePart::Pressure => "Pressure",
            ForcePart::Shear => "Shear",
        }
    }
}

/// An axis of the case's frame, X, Y or Z.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum CopAxis {
    #[default]
    #[serde(alias = "X")]
    X,
    #[serde(alias = "Y")]
    Y,
    #[serde(alias = "Z")]
    Z,
}

impl CopAxis {
    pub const ALL: [CopAxis; 3] = [CopAxis::X, CopAxis::Y, CopAxis::Z];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        ["X", "Y", "Z"][self.index()]
    }
}

/// The plane a centre of pressure is found on: the points whose coordinate along `axis` is
/// `value` (m).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CopPlane {
    pub axis: CopAxis,
    #[serde(default)]
    pub value: f64,
}

impl Default for CopPlane {
    fn default() -> CopPlane {
        CopPlane { axis: CopAxis::Z, value: 0.0 }
    }
}

/// The point on `plane` where the moment of the force along `direction` vanishes ("Centre of
/// pressure"), and its coordinate along `coordinate`, from the force `f` (N) and its moment `m`
/// (N m) about the origin. Only the force's part along `direction` counts: its moment about any
/// point is at right angles to it, so the centres of pressure of that force lie on the line
/// `p = (d × m) / (f · d) + t d`, which the plane cuts. NaN when the force along `direction` is
/// zero or that line runs along the plane.
pub fn centre_of_pressure(f: [f64; 3], m: [f64; 3], direction: [f64; 3], plane: CopPlane, coordinate: CopAxis) -> f64 {
    let n = (direction[0] * direction[0] + direction[1] * direction[1] + direction[2] * direction[2]).sqrt();
    if n <= 0.0 || n.is_nan() {
        return f64::NAN;
    }
    let d = direction.map(|x| x / n);
    let fd = f[0] * d[0] + f[1] * d[1] + f[2] * d[2];
    if fd.abs() <= 1e-300 || fd.is_nan() {
        return f64::NAN;
    }
    // the moment about the origin at right angles to d: that of the force along d
    let md = m[0] * d[0] + m[1] * d[1] + m[2] * d[2];
    let mp = [m[0] - md * d[0], m[1] - md * d[1], m[2] - md * d[2]];
    let p0 = [(d[1] * mp[2] - d[2] * mp[1]) / fd, (d[2] * mp[0] - d[0] * mp[2]) / fd, (d[0] * mp[1] - d[1] * mp[0]) / fd];
    let a = plane.axis.index();
    if d[a].abs() < 1e-9 {
        return f64::NAN;
    }
    let t = (plane.value - p0[a]) / d[a];
    p0[coordinate.index()] + t * d[coordinate.index()]
}

/// What a volume report computes over the cells of its parts ("Volume average", "Volume
/// integral", … reports; Fluent: Volume Integrals).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum VolumeStat {
    /// Σ φ V / Σ V
    #[default]
    VolumeAverage,
    /// Σ φ ρ V / Σ ρ V
    MassAverage,
    /// Σ φ V
    VolumeIntegral,
    /// Σ φ ρ V
    MassIntegral,
    Minimum,
    Maximum,
    /// Σ V, m³
    Volume,
    /// Σ ρ V, kg
    Mass,
}

impl VolumeStat {
    pub const ALL: [VolumeStat; 8] = [
        VolumeStat::VolumeAverage,
        VolumeStat::MassAverage,
        VolumeStat::VolumeIntegral,
        VolumeStat::MassIntegral,
        VolumeStat::Minimum,
        VolumeStat::Maximum,
        VolumeStat::Volume,
        VolumeStat::Mass,
    ];

    pub fn label(self) -> &'static str {
        match self {
            VolumeStat::VolumeAverage => "Volume average",
            VolumeStat::MassAverage => "Mass average",
            VolumeStat::VolumeIntegral => "Volume integral",
            VolumeStat::MassIntegral => "Mass integral",
            VolumeStat::Minimum => "Minimum",
            VolumeStat::Maximum => "Maximum",
            VolumeStat::Volume => "Volume",
            VolumeStat::Mass => "Mass",
        }
    }

    /// Whether it reads the field (the volume and the mass do not).
    pub fn uses_field(self) -> bool {
        !matches!(self, VolumeStat::Volume | VolumeStat::Mass)
    }

    /// Whether the cells count by their mass ρ V.
    pub fn by_mass(self) -> bool {
        matches!(self, VolumeStat::MassAverage | VolumeStat::MassIntegral | VolumeStat::Mass)
    }

    /// The unit of its values for a field of unit `field_unit`.
    pub fn unit(self, field_unit: &str) -> String {
        let times = |dim: fluidcraft_case::units::Dim| match parse_unit(field_unit) {
            Ok((f, d)) if (f - 1.0).abs() < 1e-12 => d.times(dim, 1).map(fluidcraft_case::params::unit_of).unwrap_or_default(),
            _ if field_unit.trim().is_empty() => fluidcraft_case::params::unit_of(dim),
            _ => String::new(),
        };
        match self {
            VolumeStat::Volume => "m³".into(),
            VolumeStat::Mass => "kg".into(),
            VolumeStat::VolumeIntegral => times(Dim::VOLUME),
            VolumeStat::MassIntegral => times(Dim::MASS),
            _ => field_unit.into(),
        }
    }

    /// The statistic of cells with (volume m³, density kg/m³, value) `cells`; NaN when there are
    /// none. Cells whose value is not a number leave the field's statistics out; the volume and
    /// the mass take every cell.
    pub fn of(self, cells: &[(f64, f64, f64)]) -> f64 {
        let valued = || cells.iter().filter(|c| c.2.is_finite());
        let weight = |c: &(f64, f64, f64)| if self.by_mass() { c.0 * c.1 } else { c.0 };
        match self {
            VolumeStat::Volume | VolumeStat::Mass => sum_or_nan(cells.iter().map(weight)),
            VolumeStat::VolumeIntegral | VolumeStat::MassIntegral => sum_or_nan(valued().map(|c| weight(c) * c.2)),
            VolumeStat::VolumeAverage | VolumeStat::MassAverage => {
                let w: f64 = valued().map(weight).sum();
                if w > 0.0 {
                    valued().map(|c| weight(c) * c.2).sum::<f64>() / w
                } else {
                    f64::NAN
                }
            }
            VolumeStat::Minimum => valued().map(|c| c.2).reduce(f64::min).unwrap_or(f64::NAN),
            VolumeStat::Maximum => valued().map(|c| c.2).reduce(f64::max).unwrap_or(f64::NAN),
        }
    }
}

/// What a system report reads from the run's progress.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SystemQuantity {
    /// Cells of the mesh the run solves on.
    #[default]
    CellCount,
    /// Wall-clock time of a step (an iteration of a steady run), s.
    StepTime,
    /// Wall-clock time since the run started, s.
    ElapsedTime,
    /// Memory the run holds, bytes.
    Memory,
    /// Million cell updates per second.
    Mlups,
}

impl SystemQuantity {
    pub const ALL: [SystemQuantity; 5] = [SystemQuantity::CellCount, SystemQuantity::StepTime, SystemQuantity::ElapsedTime, SystemQuantity::Memory, SystemQuantity::Mlups];

    pub fn label(self) -> &'static str {
        match self {
            SystemQuantity::CellCount => "Cell count",
            SystemQuantity::StepTime => "Step time",
            SystemQuantity::ElapsedTime => "Elapsed time",
            SystemQuantity::Memory => "Memory",
            SystemQuantity::Mlups => "MLUPS",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            SystemQuantity::CellCount => "",
            SystemQuantity::StepTime | SystemQuantity::ElapsedTime => "s",
            SystemQuantity::Memory => "B",
            SystemQuantity::Mlups => "",
        }
    }
}

// ----------------------------------------------------------------------------------------
// Histograms and plot sampling

/// What each value of a histogram counts for.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum HistogramWeighting {
    /// One for each cell or face: how many of them have a value in the bin.
    #[default]
    Count,
    /// The cell's volume, m³ (cells of regions and derived parts).
    Volume,
    /// The face's area, m² (boundaries and derived surfaces).
    Area,
    /// The mass flow through the face, kg/s, taken as a size (boundaries and derived surfaces).
    MassFlow,
}

impl HistogramWeighting {
    pub const ALL: [HistogramWeighting; 4] = [HistogramWeighting::Count, HistogramWeighting::Volume, HistogramWeighting::Area, HistogramWeighting::MassFlow];

    pub fn label(self) -> &'static str {
        match self {
            HistogramWeighting::Count => "Count",
            HistogramWeighting::Volume => "Volume",
            HistogramWeighting::Area => "Area",
            HistogramWeighting::MassFlow => "Mass flow",
        }
    }

    /// The unit of the weights.
    pub fn unit(self) -> &'static str {
        match self {
            HistogramWeighting::Count => "",
            HistogramWeighting::Volume => "m³",
            HistogramWeighting::Area => "m²",
            HistogramWeighting::MassFlow => "kg/s",
        }
    }
}

/// The values a histogram's bins cover.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum HistogramRange {
    /// From the smallest to the largest value.
    #[default]
    Auto,
    /// From `min` to `max`; values outside are left out.
    Fixed { min: f64, max: f64 },
}

fn twenty() -> usize {
    20
}

/// What a histogram plot draws ([`crate::case::Monitor::histogram`]): how a field's values
/// spread over the cells of regions and derived parts, or the faces of boundaries and derived
/// surfaces, in bins, each bin holding the cells' count, volume, or the faces' area or mass flow.
/// Typical uses: the wall y+ on a hull, the cell size, the velocity's uniformity at an outlet
/// (STAR-CCM+: histogram plot; Fluent: Histogram).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Histogram {
    /// The field, by name or with a component; "Pressure" when left out.
    #[serde(default = "pressure", deserialize_with = "field_ref")]
    pub field: FieldRef,
    /// Regions and derived parts that hold cells (box, sphere, cylinder, threshold), or
    /// boundaries (`Inlet`, `<region>/<boundary>`) and derived surfaces, or mesh surfaces
    /// (`Hull/*`). Empty: the cells of every region.
    #[serde(default)]
    pub parts: Vec<String>,
    /// How many bins; 20 when left out.
    #[serde(default = "twenty")]
    pub bins: usize,
    #[serde(default)]
    pub range: HistogramRange,
    #[serde(default)]
    pub weighting: HistogramWeighting,
    /// Each bin holds its own weight and that of the bins before it.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub cumulative: bool,
    /// The stored run it is read from (its number in the output folder); the session's run, or
    /// the latest stored run, when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run: Option<u32>,
    /// A saved step of that run; its latest fields when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub step: Option<u64>,
}

impl Default for Histogram {
    fn default() -> Histogram {
        Histogram { field: pressure(), parts: vec![], bins: 20, range: HistogramRange::Auto, weighting: HistogramWeighting::Count, cumulative: false, run: None, step: None }
    }
}

/// The bins of a histogram: `bins + 1` edges and the weight in each bin.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Bins {
    pub edges: Vec<f64>,
    pub weights: Vec<f64>,
    /// Weight of the values the range leaves out (a fixed range).
    pub outside: f64,
    /// Values given, and values that were not numbers.
    pub values: usize,
    pub skipped: usize,
}

/// Sort `values` ((value, weight) pairs) into `bins` bins over `range`; the last bin takes its upper
/// edge. Values that are not numbers are left out and counted. A range with no spread (every
/// value the same) gets one bin width of 1 around it so the bins can be drawn.
pub fn histogram(values: &[(f64, f64)], bins: usize, range: HistogramRange, cumulative: bool) -> Bins {
    let n = bins.clamp(1, 10_000);
    let finite: Vec<(f64, f64)> = values.iter().copied().filter(|v| v.0.is_finite() && v.1.is_finite()).collect();
    let skipped = values.len() - finite.len();
    let (mut lo, mut hi) = match range {
        HistogramRange::Fixed { min, max } if min < max => (min, max),
        _ => finite.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v.0), b.max(v.0))),
    };
    if !lo.is_finite() || !hi.is_finite() {
        return Bins { skipped, values: values.len(), ..Default::default() };
    }
    if hi <= lo {
        (lo, hi) = (lo - 0.5, hi + 0.5);
    }
    let width = (hi - lo) / n as f64;
    let edges: Vec<f64> = (0..=n).map(|k| if k == n { hi } else { lo + k as f64 * width }).collect();
    let mut weights = vec![0.0; n];
    let mut outside = 0.0;
    for (v, w) in finite {
        if v < lo || v > hi {
            outside += w;
            continue;
        }
        let k = (((v - lo) / width) as usize).min(n - 1);
        weights[k] += w;
    }
    if cumulative {
        let mut run = 0.0;
        for w in &mut weights {
            run += *w;
            *w = run;
        }
    }
    Bins { edges, weights, outside, values: values.len(), skipped }
}

/// How often a monitor plot draws a report's samples.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SampleEvery {
    /// Every n-th sample.
    Steps(usize),
    /// The first sample after each interval of this many seconds of simulated time.
    Time(f64),
}

impl Default for SampleEvery {
    fn default() -> SampleEvery {
        SampleEvery::Steps(1)
    }
}

/// Where a monitor plot starts drawing.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SampleStart {
    /// From this step (a steady run's iteration) on.
    Step(usize),
    /// From this time (s) on.
    Time(f64),
}

/// How a monitor plot samples the run's samples: every n-th one or one every so many seconds,
/// from a step or a time on. The run keeps all of them; this only decides what the plot draws.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Sampling {
    #[serde(default)]
    pub every: SampleEvery,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start: Option<SampleStart>,
}

impl Sampling {
    pub fn is_default(&self) -> bool {
        *self == Sampling::default()
    }

    /// The indices of the samples the plot draws, in order.
    pub fn pick(&self, samples: &[Sample]) -> Vec<usize> {
        let from = |s: &Sample| match self.start {
            None => true,
            Some(SampleStart::Step(k)) => s.step >= k,
            Some(SampleStart::Time(t)) => s.time >= t - 1e-12 * t.abs(),
        };
        let mut out = vec![];
        let mut next = f64::NEG_INFINITY;
        let mut count = 0usize;
        for (i, s) in samples.iter().enumerate().filter(|(_, s)| from(s)) {
            let keep = match self.every {
                SampleEvery::Steps(n) => {
                    count += 1;
                    (count - 1).is_multiple_of(n.max(1))
                }
                SampleEvery::Time(dt) => {
                    let due = s.time >= next - 1e-9 * dt.abs();
                    if due && dt > 0.0 {
                        next = if next.is_finite() { next + dt * (((s.time - next) / dt).floor() + 1.0) } else { s.time + dt };
                    }
                    due || dt <= 0.0
                }
            };
            if keep {
                out.push(i);
            }
        }
        // the latest sample always shows, so the plot ends where the run is
        if let Some(last) = samples.len().checked_sub(1).filter(|l| from(&samples[*l])) {
            if out.last() != Some(&last) {
                out.push(last);
            }
        }
        out
    }
}

/// The SI unit of the fields every finite-volume run has, for reports that name them before a
/// run: "Pa" for "Pressure"; None for others.
pub fn known_unit(field: &str) -> Option<&'static str> {
    Some(match field {
        "Pressure" | "Total pressure" | "Pressure without hydrostatics" | "Absolute pressure" | "Wall shear stress" => "Pa",
        "Velocity" | "Relative velocity" => "m/s",
        "Temperature" | "Wall temperature" => "K",
        "Density" => "kg/m³",
        "Pressure coefficient" | "Water fraction" | "Vapour fraction" | "Wall y+" | "Turbulent viscosity ratio" => "",
        "Turbulent kinetic energy" => "m²/s²",
        "Wall heat flux" => "W/m²",
        _ => return None,
    })
}

/// Whether the values of `r`, one of `reports`, are temperatures ([`FieldRef::is_temperature`]): the average,
/// lowest or highest of one in a place, or the mean, lowest or highest of such a report over a
/// stretch of the run. An expression in kelvin may give a difference, and a standard deviation is
/// one.
pub fn gives_temperatures(reports: &[Report], r: &Report) -> bool {
    use {SampleStat as Of, SurfaceStat as On, VolumeStat as In};
    let mut r = r;
    // (a loop of statistics has no value; no more steps than there are reports)
    for _ in 0..=reports.len() {
        if r.unit() != "K" {
            return false;
        }
        let field = match &r.kind {
            ReportKind::Volume { statistic: In::VolumeAverage | In::MassAverage | In::Minimum | In::Maximum, field, .. } => field,
            ReportKind::Surface { statistic: On::AreaAverage | On::MassFlowAverage | On::Minimum | On::Maximum, field, .. } => field,
            ReportKind::Probe { field: Some(field), .. } => field,
            ReportKind::Statistic { of, statistic: Of::Mean | Of::Minimum | Of::Maximum, .. } => match reports.iter().find(|x| x.name == *of) {
                Some(x) => {
                    r = x;
                    continue;
                }
                None => return false,
            },
            _ => return false,
        };
        return field.is_temperature();
    }
    false
}

/// The field a surface statistic reads when it names none.
pub fn pressure() -> FieldRef {
    FieldRef::new("Pressure")
}

/// A field as a case file or a command gives it: its name alone (`"Pressure"`) or the name with a
/// component (`{ name = "Velocity", component = "x" }`).
pub fn field_ref<'de, D: Deserializer<'de>>(d: D) -> Result<FieldRef, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Either {
        Name(String),
        Ref(FieldRef),
    }
    Ok(match Either::deserialize(d)? {
        Either::Name(n) => FieldRef::new(n),
        Either::Ref(r) => r,
    })
}

// ----------------------------------------------------------------------------------------
// Statistics over a window of samples

/// What a statistic report computes over its window of samples.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SampleStat {
    #[default]
    Mean,
    Minimum,
    Maximum,
    /// √(Σ (x − x̄)² / n), over the n samples of the window.
    StandardDeviation,
    /// Root mean square, √(Σ x² / n).
    Rms,
    Sum,
}

impl SampleStat {
    pub const ALL: [SampleStat; 6] = [SampleStat::Mean, SampleStat::Minimum, SampleStat::Maximum, SampleStat::StandardDeviation, SampleStat::Rms, SampleStat::Sum];

    pub fn label(self) -> &'static str {
        match self {
            SampleStat::Mean => "Mean",
            SampleStat::Minimum => "Minimum",
            SampleStat::Maximum => "Maximum",
            SampleStat::StandardDeviation => "Standard deviation",
            SampleStat::Rms => "RMS",
            SampleStat::Sum => "Sum",
        }
    }
}

/// The samples a statistic is taken over, ending at the sample it is the value of.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Window {
    /// Every sample so far.
    #[default]
    All,
    /// The last n samples.
    LastSamples(usize),
    /// The samples of the last t seconds of simulated time (on a steady run, of its time
    /// counter, which counts iterations).
    LastTime(f64),
    /// The samples from this step (a steady run's iteration) on.
    SinceStep(usize),
    /// The samples from this time (s) on.
    SinceTime(f64),
}

impl Window {
    /// In words: "all samples", "the last 100 samples", "the last 2 s", "since step 500".
    pub fn describe(&self) -> String {
        match self {
            Window::All => "all samples".into(),
            Window::LastSamples(n) => format!("the last {n} samples"),
            Window::LastTime(t) => format!("the last {t} s"),
            Window::SinceStep(k) => format!("since step {k}"),
            Window::SinceTime(t) => format!("since {t} s"),
        }
    }

    /// Where the window that ends at the last sample of `samples` starts: the values from there
    /// on are the ones a statistic over it takes now.
    pub fn first(&self, samples: &[Sample]) -> usize {
        self.starts(samples).last().copied().unwrap_or(0)
    }

    /// Where the window that ends at each sample of `samples` starts (its first sample; one past
    /// the end when it holds none). It never moves back, so running statistics take one pass.
    fn starts(&self, samples: &[Sample]) -> Vec<usize> {
        let n = samples.len();
        let mut lo = 0;
        (0..n)
            .map(|i| match *self {
                Window::All => 0,
                Window::LastSamples(k) => (i + 1).saturating_sub(k.max(1)),
                Window::LastTime(t) => {
                    while lo < i && samples[lo].time < samples[i].time - t - 1e-9 * t.abs() {
                        lo += 1;
                    }
                    lo
                }
                Window::SinceStep(k) => {
                    while lo <= i && samples[lo].step < k {
                        lo += 1;
                    }
                    lo
                }
                Window::SinceTime(t) => {
                    while lo <= i && samples[lo].time < t {
                        lo += 1;
                    }
                    lo
                }
            })
            .collect()
    }
}

/// `stat` of `values` (one per sample of `samples`) over `window`, at every sample: the
/// statistic of the window that ends there. Values that are not numbers are left out; a window
/// without any gives NaN.
pub fn running(stat: SampleStat, window: &Window, samples: &[Sample], values: &[f64]) -> Vec<f64> {
    let n = samples.len().min(values.len());
    let starts = window.starts(&samples[..n]);
    match stat {
        SampleStat::Minimum | SampleStat::Maximum => {
            // a deque of candidates, their values in order: the front is the window's extreme
            let better = |a: f64, b: f64| if stat == SampleStat::Minimum { a <= b } else { a >= b };
            let mut q: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
            (0..n)
                .map(|i| {
                    if values[i].is_finite() {
                        while q.back().is_some_and(|&j| better(values[i], values[j])) {
                            q.pop_back();
                        }
                        q.push_back(i);
                    }
                    while q.front().is_some_and(|&j| j < starts[i]) {
                        q.pop_front();
                    }
                    q.front().map_or(f64::NAN, |&j| values[j])
                })
                .collect()
        }
        _ => {
            // sums from the first sample, of the values less the first one (so a large mean does
            // not swamp a small spread)
            let shift = values[..n].iter().copied().find(|v| v.is_finite()).unwrap_or(0.0);
            let (mut s1, mut s2, mut c) = (vec![0.0; n + 1], vec![0.0; n + 1], vec![0usize; n + 1]);
            for i in 0..n {
                let (x, ok) = (values[i] - shift, values[i].is_finite());
                s1[i + 1] = s1[i] + if ok { x } else { 0.0 };
                s2[i + 1] = s2[i] + if ok { x * x } else { 0.0 };
                c[i + 1] = c[i] + usize::from(ok);
            }
            (0..n)
                .map(|i| {
                    let lo = starts[i].min(i + 1);
                    let k = c[i + 1] - c[lo];
                    if k == 0 {
                        return f64::NAN;
                    }
                    let (a, b) = (s1[i + 1] - s1[lo], s2[i + 1] - s2[lo]);
                    let m = a / k as f64;
                    match stat {
                        SampleStat::Mean => shift + m,
                        SampleStat::Sum => a + shift * k as f64,
                        SampleStat::StandardDeviation => (b / k as f64 - m * m).max(0.0).sqrt(),
                        // Σ x² = Σ (y + s)² = Σ y² + 2 s Σ y + k s²
                        _ => ((b + 2.0 * shift * a + k as f64 * shift * shift) / k as f64).max(0.0).sqrt(),
                    }
                })
                .collect()
        }
    }
}

/// The values of a case's reports through a run, at every sample: each report's own value, with
/// statistics of other reports, running averages ([`Report::average_over`]) and expression reports
/// computed from the values of the others. Each report is computed once, when first asked for; a
/// report that depends on itself, through others or not, has no values.
pub struct Series<'a> {
    reports: &'a ObjectList<Report>,
    samples: &'a [Sample],
    ctx: &'a ReportContext,
    done: RefCell<Vec<Option<Rc<Vec<f64>>>>>,
    busy: RefCell<Vec<bool>>,
}

impl<'a> Series<'a> {
    pub fn new(reports: &'a ObjectList<Report>, samples: &'a [Sample], ctx: &'a ReportContext) -> Series<'a> {
        let n = reports.len();
        Series { reports, samples, ctx, done: RefCell::new(vec![None; n]), busy: RefCell::new(vec![false; n]) }
    }

    /// The values of report `name` at every sample, in its SI unit; None when there is no such
    /// report.
    pub fn of(&self, name: &str) -> Option<Rc<Vec<f64>>> {
        self.reports.find(name).map(|i| self.at(i))
    }

    /// The values of `r`, which need not be one of the reports (a report being set up).
    pub fn of_report(&self, r: &Report) -> Vec<f64> {
        match self.reports.find(&r.name) {
            Some(i) if self.reports.get(i) == Some(r) => self.at(i).to_vec(),
            _ => self.compute(r),
        }
    }

    /// The values of the `i`th report.
    pub fn at(&self, i: usize) -> Rc<Vec<f64>> {
        if let Some(v) = self.done.borrow()[i].clone() {
            return v;
        }
        let nan = || Rc::new(vec![f64::NAN; self.samples.len()]);
        if std::mem::replace(&mut self.busy.borrow_mut()[i], true) {
            // it depends on itself
            return nan();
        }
        let v = Rc::new(self.compute(self.reports.get(i).expect("a report of the list")));
        self.busy.borrow_mut()[i] = false;
        self.done.borrow_mut()[i] = Some(v.clone());
        v
    }

    fn compute(&self, r: &Report) -> Vec<f64> {
        let own = match &r.kind {
            ReportKind::Statistic { of, statistic, window, .. } => match self.of(of) {
                Some(v) => running(*statistic, window, self.samples, &v),
                None => vec![f64::NAN; self.samples.len()],
            },
            ReportKind::Expression { expression, parameters, .. } => self.expression(expression, parameters),
            _ => self.samples.iter().map(|s| r.value(s, self.ctx)).collect(),
        };
        match &r.average_over {
            Some(w) => running(SampleStat::Mean, w, self.samples, &own),
            None => own,
        }
    }
}

impl Series<'_> {
    /// The values of expression `text` at every sample: the reports it names from their values
    /// (in SI, with their units' dimensions), the parameters from `parameters`, Time and Step from
    /// the sample. NaN where it does not work out.
    fn expression(&self, text: &str, parameters: &[(String, Quantity)]) -> Vec<f64> {
        enum Src {
            Report(Rc<Vec<f64>>, f64, Dim),
            Fixed(Quantity),
            Time,
            Step,
        }
        let n = self.samples.len();
        let Ok(e) = fluidcraft_case::params::parse(text) else { return vec![f64::NAN; n] };
        let srcs: Vec<(String, Src)> = fluidcraft_case::params::references(text)
            .into_iter()
            .filter_map(|name| {
                let src = match self.reports.find(&name) {
                    Some(i) => {
                        let (f, d) = parse_unit(&self.reports.get(i)?.unit()).unwrap_or((1.0, Dim::NONE));
                        Src::Report(self.at(i), f, d)
                    }
                    None => match parameters.iter().find(|(p, _)| *p == name) {
                        Some((_, q)) => Src::Fixed(*q),
                        None if name == TIME => Src::Time,
                        None if name == STEP => Src::Step,
                        None => return None,
                    },
                };
                Some((name, src))
            })
            .collect();
        (0..n)
            .map(|k| {
                let lookup = |name: &str| match srcs.iter().find(|(x, _)| x == name).map(|(_, s)| s) {
                    Some(Src::Report(v, f, d)) => Ok(Quantity { si: v[k] * f, dim: *d }),
                    Some(Src::Fixed(q)) => Ok(*q),
                    Some(Src::Time) => Ok(Quantity { si: self.samples[k].time, dim: Dim::TIME }),
                    Some(Src::Step) => Ok(Quantity { si: self.samples[k].step as f64, dim: Dim::NONE }),
                    None => Err((format!("there is no report or parameter \"{name}\""), String::new())),
                };
                e.eval(&lookup).map_or(f64::NAN, |q| q.si)
            })
            .collect()
    }
}

/// The names an expression report can use besides reports and parameters: the sample's
/// physical time (s; a steady run counts iterations) and its step.
pub const TIME: &str = "Time";
pub const STEP: &str = "Step";

/// What is wrong with an expression report's expression, where (characters `start..end`), and
/// what to write instead.
#[derive(Clone, Debug, PartialEq)]
pub struct ExpressionError {
    pub message: String,
    pub hint: String,
    /// The expression put right, when that is clear (a name spelt nearly right).
    pub fixed: Option<String>,
    pub start: usize,
    pub end: usize,
}

impl std::fmt::Display for ExpressionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)?;
        if !self.hint.is_empty() {
            write!(f, "; {}", self.hint)?;
        }
        Ok(())
    }
}

impl From<fluidcraft_case::params::ExprError> for ExpressionError {
    fn from(e: fluidcraft_case::params::ExprError) -> Self {
        ExpressionError { message: e.message, hint: e.hint, fixed: None, start: e.start, end: e.end }
    }
}

/// The dimension of the values of expression `text` of report `name` among `reports` (which
/// holds it as it will be), with the parameters `params`; or what is wrong with it: it does not
/// parse, names what is neither a report nor a parameter, goes round in a loop, uses a
/// parameter with a problem, or its units do not work out.
pub fn expression_dim(reports: &ObjectList<Report>, params: &Values, name: &str, text: &str) -> Result<Dim, ExpressionError> {
    use fluidcraft_case::params::{closest, parse, reference, reference_spans, rename_reference};
    let e = parse(text)?;
    let spans = reference_spans(text);
    let builtin = [TIME, STEP];
    let known = |r: &str| reports.find(r).is_some() || params.get(r).is_some() || builtin.contains(&r);
    if let Some((r, a, b)) = spans.iter().find(|(r, ..)| !known(r)) {
        let names = reports.iter().map(|o| o.name.as_str()).filter(|n| *n != name).chain(params.names()).chain(builtin);
        let near = closest(r, names);
        let others: Vec<String> = reports.iter().filter(|o| o.name != name).map(|o| reference(&o.name)).collect();
        let hint = match near {
            Some(n) => format!("did you mean {}?", reference(n)),
            None if others.is_empty() => "add the report first, or a parameter (Tools > Parameters)".into(),
            None => format!("the reports are {}; parameters come from Tools > Parameters", others.join(", ")),
        };
        return Err(ExpressionError { message: format!("there is no report or parameter \"{r}\""), hint, fixed: near.map(|n| rename_reference(text, r, n)), start: *a, end: *b });
    }
    if let Some(path) = report_loop(reports, name) {
        let at = spans.iter().find(|(r, ..)| Some(r) == path.get(1)).map_or((0, text.chars().count()), |(_, a, b)| (*a, *b));
        let message = if path.len() == 2 { format!("it uses itself ({})", reference(name)) } else { describe_loop(&path) };
        return Err(ExpressionError { message, hint: "use reports that do not use this one".into(), fixed: None, start: at.0, end: at.1 });
    }
    for (r, a, b) in spans.iter().filter(|(r, ..)| reports.find(r).is_none()) {
        if let Some(Err(p)) = params.get(r) {
            return Err(ExpressionError { message: format!("it uses {}, which has a problem: {}", reference(r), p.message), hint: format!("put {} right first", reference(r)), fixed: None, start: *a, end: *b });
        }
    }
    // the units, with a few values for the reports so a function's domain does not stand in
    // the way of what the units do
    let mut first = None;
    for x in [1.0, 0.37, 2.9] {
        let lookup = |n: &str| match reports.by_name(n) {
            Some(o) => Ok(Quantity { si: x, dim: parse_unit(&o.unit()).map_or(Dim::NONE, |u| u.1) }),
            None => match params.get(n) {
                Some(Ok(q)) => Ok(*q),
                _ if n == TIME => Ok(Quantity { si: x, dim: Dim::TIME }),
                _ => Ok(Quantity { si: x, dim: Dim::NONE }),
            },
        };
        match e.eval(&lookup) {
            Ok(q) => return Ok(q.dim),
            Err(err) => {
                first.get_or_insert(err);
            }
        }
    }
    Err(first.expect("tried").into())
}

/// The SI unit an expression report's values are in, for dimension `d`: "N", "Pa", "W", "m/s".
pub fn unit_text(d: Dim) -> String {
    let read = |u: &str| parse_unit(u).map(|x| x.1) == Ok(d);
    let named = fluidcraft_case::params::unit_of(d);
    if read(&named) {
        return named;
    }
    let si = d.si_unit();
    if read(&si) {
        si
    } else {
        named
    }
}

/// The values of report `r` of `reports` at every sample of `samples` (see [`Series`]).
pub fn series_of(reports: &ObjectList<Report>, r: &Report, samples: &[Sample], ctx: &ReportContext) -> Vec<f64> {
    Series::new(reports, samples, ctx).of_report(r)
}

/// The reports `r` needs the values of, directly: the report a statistic is taken of, the
/// names an expression uses (parameters too: they need nothing).
pub fn needs(r: &Report) -> Vec<String> {
    match &r.kind {
        ReportKind::Statistic { of, .. } => vec![of.clone()],
        ReportKind::Expression { expression, .. } => fluidcraft_case::params::references(expression),
        _ => vec![],
    }
}

/// The loop of reports that `name` is part of, if it depends on itself: ["A", "B", "A"].
pub fn report_loop(reports: &ObjectList<Report>, name: &str) -> Option<Vec<String>> {
    fn walk(reports: &ObjectList<Report>, at: &str, path: &mut Vec<String>, goal: &str) -> bool {
        let Some(r) = reports.by_name(at) else { return false };
        for n in needs(r) {
            if n == goal {
                path.push(n);
                return true;
            }
            if path.contains(&n) {
                continue;
            }
            path.push(n.clone());
            if walk(reports, &n, path, goal) {
                return true;
            }
            path.pop();
        }
        false
    }
    let mut path = vec![name.to_string()];
    walk(reports, name, &mut path, name).then_some(path)
}

/// "a loop: A uses B, which uses A", as the case check and refusals say it.
pub fn describe_loop(path: &[String]) -> String {
    let mut s = String::from("a loop: ");
    for (k, n) in path.iter().enumerate() {
        match k {
            0 => s.push_str(&format!("\"{n}\"")),
            1 => s.push_str(&format!(" uses \"{n}\"")),
            _ => s.push_str(&format!(", which uses \"{n}\"")),
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn face(area: f64, value: f64, mass_flux: f64) -> FaceSample {
        FaceSample { area, value, mass_flux, volume_flux: mass_flux / 1.2 }
    }

    #[test]
    fn surface_statistics_follow_their_definitions() {
        // two faces: 1 m² at 10, 3 m² at 20; mass fluxes 1 and −3 kg/s
        let f = [face(1.0, 10.0, 1.0), face(3.0, 20.0, -3.0)];
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12 * b.abs().max(1.0);
        assert!(close(SurfaceStat::Area.of(&f), 4.0));
        assert!(close(SurfaceStat::AreaAverage.of(&f), 17.5));
        assert!(close(SurfaceStat::Integral.of(&f), 70.0));
        // |ṁ|-weighted: (10·1 + 20·3) / 4
        assert!(close(SurfaceStat::MassFlowAverage.of(&f), 17.5));
        assert!(close(SurfaceStat::MassFlow.of(&f), -2.0));
        assert!(close(SurfaceStat::VolumeFlow.of(&f), -2.0 / 1.2));
        assert_eq!(SurfaceStat::Minimum.of(&f), 10.0);
        assert_eq!(SurfaceStat::Maximum.of(&f), 20.0);
        // area-weighted: √((7.5²·1 + 2.5²·3) / 4)
        assert!(close(SurfaceStat::StandardDeviation.of(&f), ((56.25 + 18.75) / 4.0f64).sqrt()));
        // 1 − (7.5·1 + 2.5·3) / (2 · 17.5 · 4)
        assert!(close(SurfaceStat::UniformityIndex.of(&f), 1.0 - 15.0 / 140.0));
        // a uniform field is uniform; no faces, no value
        assert!(close(SurfaceStat::UniformityIndex.of(&[face(1.0, 5.0, 0.0), face(2.0, 5.0, 0.0)]), 1.0));
        for s in SurfaceStat::ALL {
            assert!(s.of(&[]).is_nan(), "{s:?}");
        }
        // a face outside the flow counts for the area and the flows, not for the field
        let g = [face(1.0, 10.0, 1.0), face(1.0, f64::NAN, 1.0)];
        assert_eq!(SurfaceStat::AreaAverage.of(&g), 10.0);
        assert_eq!(SurfaceStat::Area.of(&g), 2.0);
        assert_eq!(SurfaceStat::MassFlow.of(&g), 2.0);
    }

    #[test]
    fn units_follow_the_statistic_and_the_field() {
        assert_eq!(SurfaceStat::AreaAverage.unit("Pa"), "Pa");
        assert_eq!(SurfaceStat::MassFlow.unit("Pa"), "kg/s");
        assert_eq!(SurfaceStat::VolumeFlow.unit(""), "m³/s");
        assert_eq!(SurfaceStat::Integral.unit("Pa"), "N");
        assert_eq!(SurfaceStat::Integral.unit("m/s"), "m³/s");
        assert_eq!(SurfaceStat::Integral.unit(""), "m²");
        assert_eq!(SurfaceStat::UniformityIndex.unit("Pa"), "");
    }

    /// Samples at steps 1, 2, … and times 0.5, 1, … s whose force along X is `fx`.
    fn samples(fx: &[f64]) -> Vec<Sample> {
        fx.iter()
            .enumerate()
            .map(|(i, v)| Sample {
                step: i + 1,
                time: 0.5 * (i + 1) as f64,
                force: [*v, 0.0, 0.0],
                moment: [0.0; 3],
                cd: 0.0,
                probes: [(0, f64::NAN); crate::case::MAX_PROBES],
                loads: [(0, f64::NAN); crate::case::MAX_SURFACE_REPORTS],
                courant: [f64::NAN; 2],
                surface_stats: vec![],
            })
            .collect()
    }

    fn same(a: &[f64], b: &[f64]) -> bool {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x.is_nan() && y.is_nan()) || (x - y).abs() < 1e-9 * y.abs().max(1.0))
    }

    #[test]
    fn running_statistics_take_the_window_that_ends_at_each_sample() {
        let v = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let s = samples(&v);
        let run = |stat, w: Window| running(stat, &w, &s, &v);
        assert!(same(&run(SampleStat::Mean, Window::All), &[1.0, 1.5, 2.0, 2.5, 3.0, 3.5]));
        assert!(same(&run(SampleStat::Mean, Window::LastSamples(2)), &[1.0, 1.5, 2.5, 3.5, 4.5, 5.5]));
        assert!(same(&run(SampleStat::Sum, Window::LastSamples(2)), &[1.0, 3.0, 5.0, 7.0, 9.0, 11.0]));
        assert!(same(&run(SampleStat::Minimum, Window::LastSamples(3)), &[1.0, 1.0, 1.0, 2.0, 3.0, 4.0]));
        assert!(same(&run(SampleStat::Maximum, Window::All), &v));
        assert!(same(&run(SampleStat::Rms, Window::LastSamples(1)), &v));
        // √(((1−1.5)² + (2−1.5)²) / 2)
        assert!(same(&run(SampleStat::StandardDeviation, Window::All)[..2], &[0.0, 0.5]));
        assert!(same(&run(SampleStat::Rms, Window::LastSamples(2))[..2], &[1.0, (2.5f64).sqrt()]));
        // the last 1 s: the samples at t − 1, t − 0.5 and t
        assert!(same(&run(SampleStat::Mean, Window::LastTime(1.0)), &[1.0, 1.5, 2.0, 3.0, 4.0, 5.0]));
        // from step 4 (t = 2 s) on: nothing before it
        let nan = f64::NAN;
        assert!(same(&run(SampleStat::Mean, Window::SinceStep(4)), &[nan, nan, nan, 4.0, 4.5, 5.0]));
        assert!(same(&run(SampleStat::Maximum, Window::SinceTime(2.0)), &[nan, nan, nan, 4.0, 5.0, 6.0]));
        assert_eq!(Window::LastSamples(2).first(&s), 4);
        assert_eq!(Window::SinceTime(2.0).first(&s), 3);
        // a value that is not a number is left out
        let w = [1.0, nan, 3.0];
        assert!(same(&running(SampleStat::Mean, &Window::All, &s[..3], &w), &[1.0, 1.0, 2.0]));
        assert!(same(&running(SampleStat::Minimum, &Window::LastSamples(1), &s[..3], &w), &[1.0, nan, 3.0]));
        // a large mean does not swamp a small spread
        let big: Vec<f64> = (0..6).map(|i| 1e9 + if i % 2 == 0 { 1.0 } else { -1.0 }).collect();
        assert!((running(SampleStat::StandardDeviation, &Window::All, &s, &big)[5] - 1.0).abs() < 1e-6);
    }

    #[test]
    fn statistics_and_running_averages_come_from_the_other_reports() {
        use crate::case::{ReportContext, ReportKind as K};
        let s = samples(&[2.0, 4.0, 6.0, 8.0]);
        let ctx = ReportContext::new(1.2, 10.0, 1.0, 1.0);
        let stat = |name: &str, of: &str, statistic, window| Report::new(name, K::Statistic { of: of.into(), statistic, window, unit: "N".into() });
        let mut reports = ObjectList::default();
        reports.add(Report::force("Fx", [1.0, 0.0, 0.0]));
        reports.add(stat("Mean Fx", "Fx", SampleStat::Mean, Window::LastSamples(2)));
        reports.add(stat("Largest mean", "Mean Fx", SampleStat::Maximum, Window::All));
        reports.add(Report { average_over: Some(Window::All), ..Report::force("Fx, averaged", [1.0, 0.0, 0.0]) });
        let series = Series::new(&reports, &s, &ctx);
        assert!(same(&series.of("Fx").unwrap(), &[2.0, 4.0, 6.0, 8.0]));
        assert!(same(&series.of("Mean Fx").unwrap(), &[2.0, 3.0, 5.0, 7.0]));
        assert!(same(&series.of("Largest mean").unwrap(), &[2.0, 3.0, 5.0, 7.0]));
        assert!(same(&series.of("Fx, averaged").unwrap(), &[2.0, 3.0, 4.0, 5.0]));
        assert!(series.of("No such report").is_none());
        // a report being set up, not one of the list
        let other = stat("Sum Fx", "Fx", SampleStat::Sum, Window::All);
        assert!(same(&series.of_report(&other), &[2.0, 6.0, 12.0, 20.0]));
        assert!(same(&series_of(&reports, &other, &s, &ctx), &[2.0, 6.0, 12.0, 20.0]));
        assert!(reports.by_name("Mean Fx").unwrap().needs_history() && !reports.by_name("Fx").unwrap().needs_history());

        // A of B of A: a loop, named; neither has a value
        reports.add(stat("A", "B", SampleStat::Mean, Window::All));
        reports.add(stat("B", "A", SampleStat::Mean, Window::All));
        let path = report_loop(&reports, "A").unwrap();
        assert_eq!(path, ["A", "B", "A"]);
        assert_eq!(describe_loop(&path), "a loop: \"A\" uses \"B\", which uses \"A\"");
        assert_eq!(report_loop(&reports, "Largest mean"), None);
        let series = Series::new(&reports, &s, &ctx);
        assert!(series.of("A").unwrap().iter().chain(series.of("B").unwrap().iter()).all(|v| v.is_nan()));
        // and one of itself
        reports.add(stat("C", "C", SampleStat::Mean, Window::All));
        assert_eq!(report_loop(&reports, "C").unwrap(), ["C", "C"]);
    }

    #[test]
    fn expressions_take_reports_parameters_and_the_sample() {
        use crate::case::{ReportContext, ReportKind as K};
        let s = samples(&[2.0, 4.0, 6.0]);
        let ctx = ReportContext::new(1.2, 10.0, 1.0, 1.0);
        // in N, as the case fills it in for what they use
        let expr = |name: &str, text: &str| Report::new(name, K::Expression { expression: text.into(), unit: "N".into(), parameters: vec![] });
        let mut reports = ObjectList::default();
        reports.add(Report::force("Fx", [1.0, 0.0, 0.0]));
        reports.add(expr("Half", "${Fx} / 2"));
        // a parameter as the case hands it over, and the sample's time and step
        let mut scaled = expr("Scaled", "${Half} * k + Step * 1 N");
        if let K::Expression { parameters, .. } = &mut scaled.kind {
            parameters.push(("k".into(), Quantity { si: 3.0, dim: Dim::NONE }));
        }
        reports.add(scaled);
        reports.add(expr("Impulse", "Fx * Time"));
        let series = Series::new(&reports, &s, &ctx);
        assert!(same(&series.of("Half").unwrap(), &[1.0, 2.0, 3.0]));
        assert!(same(&series.of("Scaled").unwrap(), &[4.0, 8.0, 12.0]));
        assert!(same(&series.of("Impulse").unwrap(), &[1.0, 4.0, 9.0]));
        // without the parameter's value it has none
        reports.add(expr("Unbound", "${Fx} * k"));
        assert!(Series::new(&reports, &s, &ctx).of("Unbound").unwrap().iter().all(|v| v.is_nan()));

        // what it gives, and what is wrong
        let k = Values::of(&[fluidcraft_case::params::Parameter::new("k", "3"), fluidcraft_case::params::Parameter::new("A", "2 m^2")]);
        let dim = |text: &str| expression_dim(&reports, &k, "New", text);
        assert_eq!(dim("${Fx} / A"), Ok(Dim::PRESSURE));
        assert_eq!(unit_text(dim("${Fx} / A").unwrap()), "Pa");
        assert_eq!(unit_text(dim("Fx * Time").unwrap()), "m·kg/s");
        assert_eq!(unit_text(dim("${Half} / ${Fx}").unwrap()), "");
        assert_eq!(unit_text(dim("${Half} * 1 m/s").unwrap()), "W");
        let e = dim("${Fy} / 2").unwrap_err();
        assert_eq!((e.message.as_str(), e.hint.as_str(), e.fixed.as_deref(), e.start, e.end), ("there is no report or parameter \"Fy\"", "did you mean ${Fx}?", Some("${Fx} / 2"), 0, 5));
        let e = dim("${Fx} + A").unwrap_err();
        assert!(e.message.contains("cannot add a force") && e.start == 6, "{e:?}");
        assert!(dim("${Fx} +").is_err());
        // a loop: Half of Twice of Half
        reports.add(expr("Twice", "2 * ${Half}"));
        let mut looped = reports.clone();
        if let Some(K::Expression { expression, .. }) = looped.find("Half").and_then(|i| looped.get_mut(i)).map(|r| &mut r.kind) {
            *expression = "${Twice} / 4".into();
        }
        let e = expression_dim(&looped, &k, "Half", "${Twice} / 4").unwrap_err();
        assert_eq!(e.message, "a loop: \"Half\" uses \"Twice\", which uses \"Half\"");
        assert_eq!((e.start, e.end), (0, 8));
        assert!(Series::new(&looped, &s, &ctx).of("Half").unwrap().iter().all(|v| v.is_nan()));
        if let Some(K::Expression { expression, .. }) = looped.find("Half").and_then(|i| looped.get_mut(i)).map(|r| &mut r.kind) {
            *expression = "${Half} * 2".into();
        }
        let e = expression_dim(&looped, &k, "Half", "${Half} * 2").unwrap_err();
        assert_eq!(e.message, "it uses itself (${Half})");
    }

    #[test]
    fn a_window_reads_and_says_what_it_takes() {
        let w: Window = serde_json::from_str(r#"{"last_time": 2.0}"#).unwrap();
        assert_eq!(w, Window::LastTime(2.0));
        assert_eq!(serde_json::from_str::<Window>(r#""all""#).unwrap(), Window::All);
        assert_eq!(serde_json::from_str::<Window>(r#"{"last_samples": 50}"#).unwrap(), Window::LastSamples(50));
        assert_eq!(serde_json::from_str::<Window>(r#"{"since_step": 500}"#).unwrap(), Window::SinceStep(500));
        assert_eq!(Window::LastSamples(100).describe(), "the last 100 samples");
        assert_eq!(Window::SinceTime(1.5).describe(), "since 1.5 s");
        assert_eq!(serde_json::from_str::<SampleStat>(r#""standard_deviation""#).unwrap(), SampleStat::StandardDeviation);
    }

    #[test]
    fn a_field_is_its_name_or_a_name_with_a_component() {
        #[derive(Deserialize)]
        struct T {
            #[serde(deserialize_with = "field_ref")]
            f: FieldRef,
        }
        let a: T = serde_json::from_str(r#"{"f": "Total pressure"}"#).unwrap();
        assert_eq!(a.f, FieldRef::new("Total pressure"));
        let b: T = serde_json::from_str(r#"{"f": {"name": "Velocity", "component": "x"}}"#).unwrap();
        assert_eq!(b.f, FieldRef::component("Velocity", fluidcraft_case::scene::Component::X));
    }

    #[test]
    fn a_centre_of_pressure_is_where_the_moment_of_the_force_vanishes() {
        // a force of 10 N along Z acting at x = 0.3, y = −0.2: the moment about the origin is
        // r × F = (y F, −x F, 0) = (−2, −3, 0)
        let (f, m) = ([0.0, 0.0, 10.0], [-2.0, -3.0, 0.0]);
        let on_z = CopPlane { axis: CopAxis::Z, value: 0.0 };
        assert!((centre_of_pressure(f, m, [0.0, 0.0, 1.0], on_z, CopAxis::X) - 0.3).abs() < 1e-12);
        assert!((centre_of_pressure(f, m, [0.0, 0.0, 1.0], on_z, CopAxis::Y) + 0.2).abs() < 1e-12);
        // on another plane across Z the point is the same in X and Y (it slides along the force)
        let up = CopPlane { axis: CopAxis::Z, value: 0.7 };
        assert!((centre_of_pressure(f, m, [0.0, 0.0, 1.0], up, CopAxis::X) - 0.3).abs() < 1e-12);
        assert!((centre_of_pressure(f, m, [0.0, 0.0, 1.0], up, CopAxis::Z) - 0.7).abs() < 1e-12);
        // a plane the force runs along has no point; no force, no point
        let along = CopPlane { axis: CopAxis::X, value: 0.0 };
        assert!(centre_of_pressure(f, m, [0.0, 0.0, 1.0], along, CopAxis::Y).is_nan());
        assert!(centre_of_pressure([0.0; 3], m, [0.0, 0.0, 1.0], on_z, CopAxis::X).is_nan());
        // moments of other force components do not move it: a drag along X acting at z = 0.4
        // adds (0, z Fx, 0) = (0, 2, 0) with Fx = 5; the lift's own point is found from its part
        let (f2, m2) = ([5.0, 0.0, 10.0], [-2.0, -3.0 + 2.0, 0.0]);
        assert!((centre_of_pressure(f2, m2, [0.0, 0.0, 1.0], on_z, CopAxis::Y) + 0.2).abs() < 1e-12);
        assert_eq!(CopAxis::X.label(), "X");
        assert_eq!(serde_json::from_str::<CopPlane>(r#"{"axis": "Y", "value": 0.2}"#).unwrap(), CopPlane { axis: CopAxis::Y, value: 0.2 });
    }

    #[test]
    fn volume_statistics_follow_their_definitions() {
        // cells: (volume, density, value)
        let c = [(1.0, 1.0, 10.0), (3.0, 2.0, 20.0), (2.0, 1.0, f64::NAN)];
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12 * b.abs().max(1.0);
        // a cell without a value leaves the field's statistics out, not the volume
        assert!(close(VolumeStat::Volume.of(&c), 6.0));
        assert!(close(VolumeStat::Mass.of(&c), 1.0 + 6.0 + 2.0));
        assert!(close(VolumeStat::VolumeIntegral.of(&c), 10.0 + 60.0));
        assert!(close(VolumeStat::VolumeAverage.of(&c), 70.0 / 4.0));
        assert!(close(VolumeStat::MassIntegral.of(&c), 10.0 + 120.0));
        assert!(close(VolumeStat::MassAverage.of(&c), 130.0 / 7.0));
        assert_eq!((VolumeStat::Minimum.of(&c), VolumeStat::Maximum.of(&c)), (10.0, 20.0));
        assert!(VolumeStat::VolumeAverage.of(&[]).is_nan());
        assert_eq!((VolumeStat::VolumeIntegral.unit("m/s"), VolumeStat::MassIntegral.unit("m/s"), VolumeStat::Volume.unit("m/s")), ("m⁴/s".to_string(), "m·kg/s".to_string(), "m³".to_string()));
        assert_eq!(VolumeStat::VolumeAverage.unit("Pa"), "Pa");
    }

    #[test]
    fn a_histogram_sorts_weighted_values_into_bins() {
        let v: Vec<(f64, f64)> = vec![(0.0, 1.0), (0.4, 2.0), (0.5, 1.0), (1.0, 4.0), (f64::NAN, 9.0)];
        let h = histogram(&v, 2, HistogramRange::Auto, false);
        assert_eq!(h.edges, [0.0, 0.5, 1.0]);
        // the last bin takes its upper edge
        assert_eq!(h.weights, [3.0, 5.0]);
        assert_eq!((h.skipped, h.values), (1, 5));
        let c = histogram(&v, 2, HistogramRange::Auto, true);
        assert_eq!(c.weights, [3.0, 8.0]);
        // a fixed range leaves the rest out
        let f = histogram(&v, 1, HistogramRange::Fixed { min: 0.0, max: 0.45 }, false);
        assert_eq!((f.weights.clone(), f.outside), (vec![3.0], 5.0));
        // one value only: a bin around it
        let one = histogram(&[(2.0, 1.0)], 4, HistogramRange::Auto, false);
        assert_eq!((one.edges[0], one.edges[4], one.weights.iter().sum::<f64>()), (1.5, 2.5, 1.0));
        assert!(histogram(&[], 4, HistogramRange::Auto, false).edges.is_empty());
        let h: Histogram = serde_json::from_str(r#"{"field": "Wall y+", "parts": ["Hull/*"]}"#).unwrap();
        assert_eq!((h.bins, h.range, h.weighting), (20, HistogramRange::Auto, HistogramWeighting::Count));
        let h: Histogram = serde_json::from_str(r#"{"range": {"fixed": {"min": 0.0, "max": 100.0}}, "weighting": "mass_flow", "cumulative": true}"#).unwrap();
        assert_eq!((h.range, h.weighting, h.cumulative), (HistogramRange::Fixed { min: 0.0, max: 100.0 }, HistogramWeighting::MassFlow, true));
    }

    #[test]
    fn a_plot_samples_every_n_steps_or_every_so_many_seconds_from_a_start() {
        let samples: Vec<Sample> = (0..20).map(|k| Sample { step: k * 10, time: k as f64 * 0.1, force: [0.0; 3], moment: [0.0; 3], cd: 0.0, probes: Default::default(), loads: Default::default(), courant: [f64::NAN; 2], surface_stats: vec![] }).collect();
        let pick = |s: Sampling| s.pick(&samples);
        assert_eq!(pick(Sampling::default()).len(), 20);
        assert_eq!(pick(Sampling { every: SampleEvery::Steps(5), start: None }), [0, 5, 10, 15, 19]);
        // from step 100 on (the sample with step 100 is the tenth)
        assert_eq!(pick(Sampling { every: SampleEvery::Steps(4), start: Some(SampleStart::Step(100)) }), [10, 14, 18, 19]);
        // one a second of simulated time: at 0, 1.0 (sample 10) and the last
        assert_eq!(pick(Sampling { every: SampleEvery::Time(0.5), start: None }), [0, 5, 10, 15, 19]);
        assert_eq!(pick(Sampling { every: SampleEvery::Time(0.25), start: Some(SampleStart::Time(1.0)) }), [10, 13, 15, 18, 19]);
        assert!(Sampling::default().is_default());
        let s: Sampling = serde_json::from_str(r#"{"every": {"time": 0.5}, "start": {"step": 200}}"#).unwrap();
        assert_eq!((s.every, s.start), (SampleEvery::Time(0.5), Some(SampleStart::Step(200))));
    }
}
