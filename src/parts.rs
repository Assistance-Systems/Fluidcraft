//! Geometry parts: what a case's solid bodies are made from.
//!
//! A part keeps where its geometry comes from, so the geometry can always be made again with
//! other values instead of being frozen into triangles at import:
//!
//! * **Parametric** – a SolidCraft design (`.sc`) with values for some of its parameters. Each
//!   run asks SolidCraft to rebuild the design with those values and export it with the CAD
//!   face of every triangle, so a parameter study changes the real model.
//! * **Discrete** – a file whose shape cannot change: a triangle file (STL, 3MF; OBJ is not
//!   read yet) or a STEP file, which SolidCraft turns into triangles with the CAD face of each.
//!   Placement (position, rotation, scale) can still change, so a study can turn or move a
//!   scanned or exported part.
//! * **Buildings** – an OpenStreetMap area (Overpass or GeoJSON file) drawn up into closed
//!   building solids ([`crate::buildings`]).
//! * **Box, sphere, cylinder** – simple shapes defined in FluidCraft, for test bodies, and
//!   later for refinement zones and probes.
//!
//! Every part produces a [`Surface`] in metres whose triangles belong to named surface groups
//! (`Part/Face`), from CAD face names, 3MF face tags or STL solid names. Boundary conditions and
//! reports are bound to those names, not to triangle numbers, so they survive geometry changes.
//!
//! The lattice Boltzmann solver needs no body-fitted mesh: the surface is voxelised on the
//! lattice, so a new design point costs only the rebuild in SolidCraft and the voxelisation.

use crate::buildings::{self, Crop};
use crate::geometry::{cross, dot, sub, TriMesh, V3};
use crate::{solidcraft, stl, threemf};
use fluidcraft_case::Resolved;
use serde::{Deserialize, Serialize};
use std::cell::Cell;
use std::collections::{BTreeMap, HashMap};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

/// Length unit of a file's coordinates: a triangle file's, or a mesh file's.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum LengthUnit {
    M,
    Cm,
    #[default]
    Mm,
    /// Micrometres (µm), for parts of a microfluidic chip.
    #[serde(alias = "µm", alias = "μm")]
    Um,
    In,
    Ft,
}

impl LengthUnit {
    /// Every unit, in the order a list offers them.
    pub const ALL: [LengthUnit; 6] = [LengthUnit::M, LengthUnit::Cm, LengthUnit::Mm, LengthUnit::Um, LengthUnit::In, LengthUnit::Ft];

    pub fn metres(self) -> f64 {
        match self {
            LengthUnit::M => 1.0,
            LengthUnit::Cm => 0.01,
            LengthUnit::Mm => 0.001,
            LengthUnit::Um => 1e-6,
            LengthUnit::In => 0.0254,
            LengthUnit::Ft => 0.3048,
        }
    }

    /// The unit as it is written: m, cm, mm, µm, in, ft.
    pub fn label(self) -> &'static str {
        match self {
            LengthUnit::M => "m",
            LengthUnit::Cm => "cm",
            LengthUnit::Mm => "mm",
            LengthUnit::Um => "µm",
            LengthUnit::In => "in",
            LengthUnit::Ft => "ft",
        }
    }

    /// The unit whose metres are `metres` (a case's scale), if one is.
    pub fn of_metres(metres: f64) -> Option<LengthUnit> {
        LengthUnit::ALL.into_iter().find(|u| (u.metres() - metres).abs() <= 1e-12 * metres.abs())
    }

    /// The unit a triangle file of this largest size (in its own units) is likely in: CAD
    /// exports are usually in millimetres, so a part larger than 20 units is taken to be in
    /// mm, else in m.
    pub fn guess(largest: f64) -> LengthUnit {
        LengthUnit::guess_beyond(largest, 20.0)
    }

    /// [`LengthUnit::guess`] for a part that may be `metres` large: mm for one larger than as many of
    /// its units, else m.
    pub fn guess_beyond(largest: f64, metres: f64) -> LengthUnit {
        if largest > metres {
            LengthUnit::Mm
        } else {
            LengthUnit::M
        }
    }

    /// A unit by its symbol or name ("mm", "millimetres", "µm", "inch", "feet").
    pub fn parse(text: &str) -> Option<LengthUnit> {
        let t = text.trim().to_lowercase();
        Some(match t.trim_end_matches('s') {
            "m" | "metre" | "meter" => LengthUnit::M,
            "cm" | "centimetre" | "centimeter" => LengthUnit::Cm,
            "mm" | "millimetre" | "millimeter" => LengthUnit::Mm,
            "um" | "µm" | "μm" | "micrometre" | "micrometer" | "micron" => LengthUnit::Um,
            "in" | "inch" | "inche" | "\"" => LengthUnit::In,
            "ft" | "foot" | "feet" | "'" => LengthUnit::Ft,
            _ => return None,
        })
    }
}

/// Whether a part file carries its own length unit: a 3MF or STEP file does; an STL file does
/// not, so its part says which unit it is in.
pub fn file_has_unit(file: &Path) -> bool {
    file.extension().is_some_and(|e| ["3mf", "step", "stp"].iter().any(|x| e.eq_ignore_ascii_case(x)))
}

/// Whether a part file is a STEP file (`.step` or `.stp`), which SolidCraft reads.
pub fn is_step(file: &Path) -> bool {
    file.extension().is_some_and(|e| e.eq_ignore_ascii_case("step") || e.eq_ignore_ascii_case("stp"))
}

/// Axis of a cylinder.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Axis {
    X,
    Y,
    #[default]
    Z,
}

/// Where a part's geometry comes from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PartSource {
    /// A SolidCraft design rebuilt with these parameter values (expressions with units, as
    /// SolidCraft takes them, e.g. `"24 mm"` or `"2*width"`). Parameters not listed keep the
    /// values saved in the design.
    Parametric {
        design: PathBuf,
        #[serde(default)]
        parameters: BTreeMap<String, String>,
        /// Bodies to use; empty for all.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        bodies: Vec<String>,
    },
    /// A file whose shape cannot change: an STL or 3MF triangle file (3MF face tags are kept),
    /// or a STEP file (`.step`, `.stp`), which SolidCraft reads: each CAD face is a surface named
    /// as SolidCraft numbers it on import (`F3:face:0`, ...); face names stored in the STEP file
    /// are not kept.
    Discrete {
        file: PathBuf,
        /// Unit of an STL file; 3MF and STEP files carry their own.
        #[serde(default)]
        unit: LengthUnit,
        /// One solid of an STL file, named as the part's surface would be (`Wheel`, or `Solid2`
        /// for a second solid without a name); none for all of them.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        solid: Option<String>,
    },
    /// The buildings of a map file: an Overpass API reply with `out geom`, or GeoJSON, in
    /// longitude and latitude. Metres, ground at z = 0, x east and y north (or turned so the wind
    /// runs along +x); see [`crate::buildings`]. Only the lattice Boltzmann solver takes them,
    /// since buildings may overlap.
    Buildings {
        file: PathBuf,
        /// The part of the file to take.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        crop: Option<Crop>,
        /// The bearing the wind comes from, degrees clockwise from north; the model is turned so
        /// that wind runs along +x.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wind_from: Option<f64>,
        /// Height of a building that says neither its height nor its levels, m.
        #[serde(default = "default_height")]
        default_height: f64,
        /// Height of one level, m.
        #[serde(default = "level_height")]
        level_height: f64,
    },
    /// A box of this size (m), centred on the origin.
    Box { size: [f64; 3] },
    /// A sphere of this radius (m) about the origin.
    Sphere { radius: f64 },
    /// A cylinder of this radius and length (m) along an axis, centred on the origin.
    Cylinder {
        radius: f64,
        length: f64,
        #[serde(default)]
        axis: Axis,
    },
}

fn default_height() -> f64 {
    buildings::DEFAULT_HEIGHT
}

fn level_height() -> f64 {
    buildings::LEVEL_HEIGHT
}

/// What a part turns and scales about.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Pivot {
    /// The centre of the part's box as its source makes it, before it is placed: the part turns
    /// in place (STAR-CCM+ users rotate about a point of the part). What a new part takes.
    #[serde(alias = "center")]
    Centre,
    /// The origin of the part's own coordinates (0, 0, 0 of its file or shape): a part far from
    /// it swings round. What a placement saved before there was a pivot keeps.
    #[default]
    Origin,
}

/// Where a part sits: scaled about its pivot, then turned about X, then Y, then Z, each about
/// an axis through the pivot, then moved by `translate`. The pivot is the part's centre (what a
/// new part takes: [`Placement::centred`]) or the origin (a placement saved before there was a
/// pivot, which [`Placement::default`] is).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Placement {
    /// Offset, m.
    pub translate: [f64; 3],
    /// Rotation about X, Y and Z, degrees, applied in that order.
    pub rotate: [f64; 3],
    pub scale: f64,
    /// What it turns and scales about: `centre` (the part's centre) or `origin` (the default,
    /// which a placement saved before there was a pivot keeps).
    pub pivot: Pivot,
    /// The frame `translate` and `rotate` are written in (None: the lab, the global axes). The
    /// frame's origin moves the part too. A cylindrical frame places like a Cartesian one with
    /// the same axes. Resolved to the lab placement when a run starts ([`Placement::in_lab`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frame: Option<String>,
}

impl Default for Placement {
    fn default() -> Self {
        Placement { translate: [0.0; 3], rotate: [0.0; 3], scale: 1.0, pivot: Pivot::Origin, frame: None }
    }
}

impl Placement {
    /// A new part's placement: where its source puts it, turned and scaled about its centre.
    pub fn centred() -> Placement {
        Placement { pivot: Pivot::Centre, ..Placement::default() }
    }

    /// Whether it leaves the part as its source makes it (whatever the pivot).
    pub fn is_identity(&self) -> bool {
        self.translate == [0.0; 3] && self.rotate == [0.0; 3] && self.scale == 1.0
    }

    /// Whether a case file can leave it out: where the source puts it, about the origin.
    pub fn is_default(&self) -> bool {
        self.is_identity() && self.pivot == Pivot::Origin && self.frame.is_none()
    }

    /// The same placement written in the lab: `translate` and `rotate` as read along the axes of
    /// `frame` become the ones along the global axes, and the frame's origin is added to the
    /// move. The part ends up where it was meant to be in the frame; the reference is dropped.
    /// None when the frame's axes are zero or along each other.
    pub fn in_lab(&self, frame: &fluidcraft_case::setup::Frame) -> Option<Placement> {
        let ax = frame.axes()?;
        // columns of A are the frame's axes: A v turns frame coordinates into lab ones
        let a = [0, 1, 2].map(|i| [0, 1, 2].map(|j| ax[j][i]));
        let at = [0, 1, 2].map(|i| [0, 1, 2].map(|j| a[j][i]));
        let m = mat_mul(a, mat_mul(self.matrix(), at));
        let t = [0, 1, 2].map(|i| (0..3).map(|j| a[i][j] * self.translate[j]).sum::<f64>() + frame.origin[i]);
        Some(Placement { translate: t, rotate: euler_degrees(&m), frame: None, ..self.clone() })
    }

    /// Point `p` placed, turned and scaled about the origin.
    pub fn apply(&self, p: V3) -> V3 {
        self.apply_about(p, [0.0; 3])
    }

    /// Point `p` placed, turned and scaled about the point `pivot` (in the part's own
    /// coordinates, m).
    pub fn apply_about(&self, p: V3, pivot: V3) -> V3 {
        let mut v = [0, 1, 2].map(|a| (p[a] - pivot[a]) * self.scale);
        for (axis, deg) in self.rotate.iter().enumerate() {
            if *deg == 0.0 {
                continue;
            }
            let (s, c) = deg.to_radians().sin_cos();
            let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
            let (a, b) = (v[i], v[j]);
            v[i] = c * a - s * b;
            v[j] = s * a + c * b;
        }
        [0, 1, 2].map(|a| v[a] + pivot[a] + self.translate[a])
    }

    /// The same placement turned `degrees` further about the axis `axis` (0 X, 1 Y, 2 Z) of the
    /// case through the pivot, after what it turns already: the angles about X, Y and Z that
    /// do it, applied in that order. "Rotate 90° about Z" on a part already turned.
    pub fn turned(&self, axis: usize, degrees: f64) -> Placement {
        let r = mat_mul(rotation(axis, degrees), self.matrix());
        Placement { rotate: euler_degrees(&r), ..self.clone() }
    }

    /// The rotation as a matrix: Rz Ry Rx.
    fn matrix(&self) -> [[f64; 3]; 3] {
        let [x, y, z] = [0, 1, 2].map(|a| rotation(a, self.rotate[a]));
        mat_mul(z, mat_mul(y, x))
    }
}

/// The angles about X, Y and Z, degrees, applied in that order, that make the rotation matrix
/// `r` = Rz(c) Ry(b) Rx(a).
fn euler_degrees(r: &[[f64; 3]; 3]) -> [f64; 3] {
    let sb = (-r[2][0]).clamp(-1.0, 1.0);
    let b = sb.asin();
    let (a, c) = if sb.abs() < 1.0 - 1e-12 {
        (r[2][1].atan2(r[2][2]), r[1][0].atan2(r[0][0]))
    } else {
        // turned a quarter about Y: only a + c or a − c is fixed, so X takes none
        (0.0, (-r[0][1]).atan2(r[1][1]))
    };
    // whole angles stay whole: 90, not 89.99999999999999
    let clean = |x: f64| {
        let d = x.to_degrees();
        let r = (d * 1e9).round() / 1e9;
        if r == 0.0 {
            0.0
        } else {
            r
        }
    };
    [clean(a), clean(b), clean(c)]
}

/// The rotation by `degrees` about axis `axis` (0 X, 1 Y, 2 Z), right-handed.
fn rotation(axis: usize, degrees: f64) -> [[f64; 3]; 3] {
    let (s, c) = degrees.to_radians().sin_cos();
    let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
    let mut m = [[0.0; 3]; 3];
    m[axis][axis] = 1.0;
    m[i][i] = c;
    m[i][j] = -s;
    m[j][i] = s;
    m[j][j] = c;
    m
}

fn mat_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    m
}

/// A solid body of a case.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Part {
    pub name: String,
    pub source: PartSource,
    #[serde(default, skip_serializing_if = "Placement::is_default")]
    pub placement: Placement,
    /// What was done to the part's surfaces (rename, split, combine), replayed on the surface the
    /// source makes each time, so a re-import keeps it ([`crate::surfaceops`]).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub surface_ops: Vec<crate::surfaceops::SurfaceOp>,
    /// The angle in degrees between neighbouring triangles above which their edge is a feature
    /// edge of the part (a feature curve), and the angle split by angle suggests. Automatic: 30.
    #[serde(default = "auto_feature_angle", skip_serializing_if = "Resolved::is_auto")]
    pub feature_angle: Resolved<f64>,
}

/// The automatic feature angle: 30 degrees.
pub fn auto_feature_angle() -> Resolved<f64> {
    Resolved::auto(
        crate::surfaceops::FEATURE_ANGLE_DEG,
        "feature_angle",
        "an edge between triangles whose normals differ by more than 30 degrees is a feature edge (a sharp edge of the part)",
        vec![],
    )
}

/// Where a triangle of a part sits when the part's openings are closed
/// ([`crate::surfaceops::SurfaceOp::CloseOpenings`]). The hollows of a part (the bore of a pipe,
/// the inside of a tank) are numbered from 0, the largest first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// The outside of the part.
    Outside,
    /// The wall of a hollow, wound into it.
    Hollow(u32),
    /// A wall without a thickness: the hollow on one side and the outside of the part, which it is
    /// wound to, on the other.
    Sheet(u32),
    /// A lid on an opening of a hollow, wound out of it.
    Lid(u32),
}

impl Side {
    /// The hollow it bounds.
    pub fn hollow(self) -> Option<u32> {
        match self {
            Side::Outside => None,
            Side::Hollow(n) | Side::Sheet(n) | Side::Lid(n) => Some(n),
        }
    }

    fn renumbered(self, by: u32) -> Side {
        match self {
            Side::Outside => Side::Outside,
            Side::Hollow(n) => Side::Hollow(n + by),
            Side::Sheet(n) => Side::Sheet(n + by),
            Side::Lid(n) => Side::Lid(n + by),
        }
    }
}

/// Triangles in metres, each in a named surface group.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Surface {
    pub tris: Vec<[V3; 3]>,
    /// Group of each triangle, an index into `groups`.
    pub tri_group: Vec<u32>,
    pub groups: Vec<String>,
    /// Triangles that make outward-wound solids which may overlap (a part from map data), for
    /// [`crate::geometry::TriMesh::with_solids`].
    pub solids: Vec<Range<usize>>,
    /// The triangles of each part and, when its file says which they are, of each body of a part,
    /// for [`crate::geometry::TriMesh::with_parts`]. Empty: they are one part.
    pub parts: Vec<Range<usize>>,
    /// Where each triangle sits, when the openings of a part in it are closed; empty otherwise.
    pub sides: Vec<Side>,
}

impl Surface {
    fn push_group(&mut self, name: String, tris: impl IntoIterator<Item = [V3; 3]>) {
        let g = self.groups.len() as u32;
        self.groups.push(name);
        for t in tris {
            self.tris.push(t);
            self.tri_group.push(g);
        }
    }

    /// Add another surface, keeping its groups.
    pub fn append(&mut self, other: Surface) {
        let (off, first) = (self.groups.len() as u32, self.tris.len());
        if !(self.sides.is_empty() && other.sides.is_empty()) {
            let by = self.hollows();
            self.sides.resize(first, Side::Outside);
            self.sides.extend(other.sides.iter().map(|s| s.renumbered(by)));
            self.sides.resize(first + other.tris.len(), Side::Outside);
        }
        self.solids.extend(other.solids.into_iter().map(|r| r.start + first..r.end + first));
        self.parts.extend(other.parts.into_iter().map(|r| r.start + first..r.end + first));
        self.groups.extend(other.groups);
        self.tris.extend(other.tris);
        self.tri_group.extend(other.tri_group.into_iter().map(|g| g + off));
    }

    /// The surface as the lattice Boltzmann solver takes it, with its groups if it has any.
    pub fn mesh(self) -> TriMesh {
        let mesh = TriMesh::new(self.tris).with_solids(&self.solids).with_parts(&self.parts);
        if self.groups.is_empty() {
            mesh
        } else {
            mesh.with_groups(self.tri_group, self.groups)
        }
    }

    /// Triangle count of each group.
    pub fn group_sizes(&self) -> Vec<usize> {
        let mut n = vec![0; self.groups.len()];
        for &g in &self.tri_group {
            n[g as usize] += 1;
        }
        n
    }

    pub fn aabb(&self) -> (V3, V3) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for v in self.tris.iter().flatten() {
            for a in 0..3 {
                lo[a] = lo[a].min(v[a]);
                hi[a] = hi[a].max(v[a]);
            }
        }
        (lo, hi)
    }

    /// How many hollows its closed parts have.
    pub fn hollows(&self) -> u32 {
        self.sides.iter().filter_map(|s| s.hollow()).max().map_or(0, |n| n + 1)
    }

    /// The names of the surfaces with a lid in them, in their order.
    pub fn openings(&self) -> Vec<String> {
        let mut lid = vec![false; self.groups.len()];
        for (g, _) in self.tri_group.iter().zip(&self.sides).filter(|(_, s)| matches!(s, Side::Lid(_))) {
            lid[*g as usize] = true;
        }
        self.groups.iter().zip(lid).filter(|(_, l)| *l).map(|(g, _)| g.clone()).collect()
    }

    /// Put the lids of `found` on the part's openings, each a surface with the name `name` gives its
    /// number (from 1).
    pub(crate) fn close(&mut self, found: &fluidcraft_mesh::hollow::Hollows, name: impl Fn(usize) -> String) {
        let back = |t: [V3; 3]| [t[0], t[2], t[1]];
        self.sides = vec![Side::Outside; self.tris.len()];
        for &t in &found.inward {
            self.tris[t] = back(self.tris[t]);
        }
        let mut lids = 0;
        for (n, h) in found.hollows.iter().enumerate() {
            let n = n as u32;
            for w in &h.walls {
                // into the hollow, but a sheet to the outside, as the lids are
                if w.into == w.sheet {
                    self.tris[w.triangle] = back(self.tris[w.triangle]);
                }
                self.sides[w.triangle] = if w.sheet { Side::Sheet(n) } else { Side::Hollow(n) };
            }
            for o in &h.openings {
                lids += 1;
                self.push_group(name(lids), o.lid.iter().copied());
                self.sides.resize(self.tris.len(), Side::Lid(n));
            }
        }
        // its bodies are closed by the lids together, so they are read as one
        self.parts = std::iter::once(0..self.tris.len()).collect();
    }

    /// The part as the flow around it sees it: with lids on its openings it is a closed body, and
    /// what is behind them is left out. Its surfaces keep their names, those with nothing on the
    /// outside too.
    pub fn outside(mut self) -> Surface {
        if self.sides.is_empty() {
            return self;
        }
        let keep: Vec<bool> = self.sides.iter().map(|s| !matches!(s, Side::Hollow(_))).collect();
        // solids and parts are runs of triangles: what is left of each is one still
        let before: Vec<usize> = std::iter::once(0).chain(keep.iter().scan(0, |n, k| { *n += usize::from(*k); Some(*n) })).collect();
        for r in self.solids.iter_mut().chain(&mut self.parts) {
            *r = before[r.start]..before[r.end];
        }
        let mut k = keep.iter();
        self.tris.retain(|_| *k.next().unwrap_or(&true));
        let mut k = keep.iter();
        self.tri_group.retain(|_| *k.next().unwrap_or(&true));
        self.sides.clear();
        self
    }
}

/// The surface names of parts made before ([`Part::surface_names`]), by part and its file's
/// change time and length, or why the part could not be made.
type Known = HashMap<String, Result<Vec<String>, String>>;
static KNOWN: OnceLock<Mutex<Known>> = OnceLock::new();
/// The surface names each part's file gave last outside a plan, whatever the design's parameter
/// values: they stand in for names not known while a study is planned ([`planning`]).
static LAST: OnceLock<Mutex<HashMap<String, Vec<String>>>> = OnceLock::new();

thread_local! {
    /// Whether this thread plans a study ([`planning`]).
    static PLANNING: Cell<bool> = const { Cell::new(false) };
}

/// Try the parts that could not be made again at the next [`Part::surface_names`]. Opening a
/// case and starting a run do this (the run's mesh makes them anyway). Otherwise a part that
/// could not be made is tried again once its file changes, or once it is made for something
/// else ([`Part::surface`]: the case's geometry, a mesh): making a SolidCraft design that fails
/// can take seconds, and the setup follows the parts at every command.
pub fn forget_failed_surface_names() {
    if let Some(Ok(mut k)) = KNOWN.get().map(Mutex::lock) {
        k.retain(|_, r| r.is_ok());
    }
}

/// Run `f` as a study's plan: a part with a file whose names are not known for its values and
/// file as they are ([`Part::surface_names`]) is not made for them. The names its file gave last
/// stand in, and a part never made has none, as when it cannot be made. A SolidCraft design
/// rebuilt for each variant's values would take seconds at every change of the plan; the study
/// makes each variant's geometry when it runs it.
pub fn planning<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            PLANNING.with(|p| p.set(self.0));
        }
    }
    let _restore = Restore(PLANNING.with(|p| p.replace(true)));
    f()
}

/// Whether this thread plans a study ([`planning`]).
pub fn is_planning() -> bool {
    PLANNING.with(Cell::get)
}

/// Remember what making a part gave, by [`Part::names_key`].
fn remember(key: String, made: Result<Vec<String>, String>) {
    if let Ok(mut k) = KNOWN.get_or_init(Default::default).lock() {
        if k.len() > 256 {
            k.clear();
        }
        k.insert(key, made);
    }
}

impl Part {
    /// The part where it stands: one placed in a frame of `setup` with the placement that gives it in the lab
    /// ([`Placement::in_lab`]). An error says what is wrong with the frame.
    pub fn in_lab(&self, setup: &fluidcraft_case::setup::Setup) -> Result<Part, String> {
        let of = |e: String| format!("part \"{}\": {e}", self.name);
        let placement = match setup.frame_named(self.placement.frame.as_deref()).map_err(of)? {
            None => Placement { frame: None, ..self.placement.clone() },
            Some(f) => self.placement.in_lab(f).ok_or_else(|| of(format!("frame \"{}\" has axes that are zero or along each other", f.name)))?,
        };
        Ok(Part { placement, ..self.clone() })
    }

    /// Make the part's surface as the flow around it sees it. Relative paths are taken from `base`
    /// (the case file's folder). A part whose openings are closed is a closed body: what lies
    /// behind its lids is left out ([`Surface::outside`]; [`Part::whole`] has it).
    /// Its surface names are remembered for [`Part::surface_names`], also when the part could
    /// not be made before.
    pub fn surface(&self, base: &Path) -> Result<Surface, String> {
        self.whole(base).map(Surface::outside)
    }

    /// As [`Part::surface`], with the inside of a part whose openings are closed
    /// ([`Surface::sides`]).
    pub fn whole(&self, base: &Path) -> Result<Surface, String> {
        let key = self.names_key(base);
        let s = self.make(base)?;
        let names = self.group_names(&s);
        self.note_last(base, &names);
        remember(key, Ok(names));
        Ok(s)
    }

    fn make(&self, base: &Path) -> Result<Surface, String> {
        self.check()?;
        let abs = |p: &Path| if p.is_relative() { base.join(p) } else { p.to_path_buf() };
        let mut s = match &self.source {
            PartSource::Parametric { design, parameters, bodies } => {
                let design = abs(design);
                let built = solidcraft::rebuild(&design, parameters).map_err(|e| format!("part \"{}\": {e}", self.name))?;
                let mut s = Surface::default();
                let mut found = 0;
                for b in built {
                    if !bodies.is_empty() && !bodies.contains(&b.body.name) {
                        continue;
                    }
                    found += 1;
                    s.append(body_surface(&self.name, &b.body, &b.face_names));
                }
                if found == 0 {
                    return Err(format!("part \"{}\": the design has none of the bodies {:?}", self.name, bodies));
                }
                s
            }
            PartSource::Discrete { file, unit, solid } => discrete(&self.name, &abs(file), *unit, solid.as_deref()).map_err(|e| format!("part \"{}\": {e}", self.name))?,
            PartSource::Buildings { file, crop, wind_from, default_height, level_height } => {
                let o = buildings::Options { crop: *crop, wind_from: *wind_from, default_height: *default_height, level_height: *level_height };
                let built = buildings::read(&abs(file), &o).map_err(|e| format!("part \"{}\": {e}", self.name))?;
                let mut s = Surface::default();
                for (g, tris) in [("Walls", built.walls), ("Roofs", built.roofs), ("Bottoms", built.bottoms)] {
                    s.push_group(format!("{}/{g}", self.name), tris);
                }
                s.solids = std::iter::once(0..s.tris.len()).collect();
                s
            }
            PartSource::Box { size } => {
                let mut s = Surface::default();
                for (g, tris) in box_faces(*size) {
                    s.push_group(format!("{}/{g}", self.name), tris);
                }
                s
            }
            PartSource::Sphere { radius } => {
                let mut s = Surface::default();
                s.push_group(format!("{}/Surface", self.name), stl::icosphere([0.0; 3], *radius, 5));
                s
            }
            PartSource::Cylinder { radius, length, axis } => {
                let mut s = Surface::default();
                for (g, tris) in cylinder_faces(*radius, *length, *axis, 96) {
                    s.push_group(format!("{}/{g}", self.name), tris);
                }
                s
            }
        };
        if s.tris.is_empty() {
            return Err(format!("part \"{}\" has no triangles", self.name));
        }
        if s.parts.is_empty() {
            s.parts = std::iter::once(0..s.tris.len()).collect();
        }
        if !self.surface_ops.is_empty() {
            // operations that name a surface the file no longer has are skipped
            crate::surfaceops::apply_all(&self.surface_ops, &format!("{}/", self.name), &mut s);
        }
        if !self.placement.is_identity() {
            let pivot = match self.placement.pivot {
                Pivot::Origin => [0.0; 3],
                Pivot::Centre => {
                    let (lo, hi) = s.aabb();
                    [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]))
                }
            };
            for t in &mut s.tris {
                *t = t.map(|v| self.placement.apply_about(v, pivot));
            }
        }
        Ok(s)
    }

    /// The names of the part's surfaces without the part's name (`Surface`, `XMin`,
    /// `Body1/F1:top`), each once, in the order [`Part::surface`] makes them. They are
    /// remembered for the part's source and its file as last changed (its time and length: a
    /// copy can keep the time), so a case's setup can follow its parts without making them
    /// again each time; a part that could not be made is tried again when its file changes,
    /// once [`Part::surface`] made it, or after [`forget_failed_surface_names`]. While a study is
    /// planned ([`planning`]), the names a part's file gave last stand in for names not known.
    pub fn surface_names(&self, base: &Path) -> Result<Vec<String>, String> {
        // sizes and placement: quick to check, and the names do not depend on them
        self.check()?;
        let key = self.names_key(base);
        let planning = is_planning();
        let names = match KNOWN.get().and_then(|k| k.lock().ok()?.get(&key).cloned()) {
            Some(known) => known,
            None => {
                if planning {
                    if let Some(last) = self.last_key(base) {
                        let known = LAST.get().and_then(|l| l.lock().ok()?.get(&last).cloned());
                        return known.ok_or_else(|| format!("part \"{}\" is not made while a study is planned", self.name));
                    }
                }
                let made = self.make(base).map(|s| self.group_names(&s));
                remember(key, made.clone());
                made
            }
        };
        // the names a plan takes are those of the case planned, not those of a variant
        if let (Ok(n), false) = (&names, planning) {
            self.note_last(base, n);
        }
        names
    }

    /// Why the part cannot be made, as far as that is known without making it: sizes or a
    /// placement that make no solid, or the failure [`Part::surface_names`] remembered for the
    /// part's file as it is now (SolidCraft not installed, the file gone or unreadable). `None`
    /// when the part was made, or has not been tried yet. A case's issues ask this at every
    /// look at the case, and a study's variants are not made, so nothing is made here.
    pub fn problem(&self, base: &Path) -> Option<String> {
        if let Err(e) = self.check() {
            return Some(e);
        }
        let known = KNOWN.get()?.lock().ok()?;
        // asked for every check of a case, also each frame of a window: nothing failed, no key
        if !known.values().any(|r| r.is_err()) {
            return None;
        }
        known.get(&self.names_key(base))?.as_ref().err().cloned()
    }

    /// The key of the part's names in [`KNOWN`]: its name, source and the operations kept on its
    /// surfaces (the same part without its last one, after an undo, has other names), and its
    /// file as last changed (its time and length: a copy can keep the time).
    pub(crate) fn names_key(&self, base: &Path) -> String {
        let file = self.file(base);
        let changed = file.as_ref().and_then(|f| std::fs::metadata(f).ok()).map(|m| (m.modified().ok(), m.len()));
        format!("{}|{file:?}|{changed:?}", serde_json::to_string(&(&self.name, &self.source, &self.surface_ops)).unwrap_or_default())
    }

    /// The key of the names the part's file gave last ([`LAST`]): the part's name, its source
    /// without the design's parameter values, and its file. None for a shape, which has no file.
    fn last_key(&self, base: &Path) -> Option<String> {
        let file = self.file(base)?;
        let mut source = self.source.clone();
        if let PartSource::Parametric { parameters, .. } = &mut source {
            parameters.clear();
        }
        Some(format!("{}|{file:?}", serde_json::to_string(&(&self.name, &source)).unwrap_or_default()))
    }

    /// Remember `names` as the ones the part's file gave last.
    fn note_last(&self, base: &Path, names: &[String]) {
        let Some(key) = self.last_key(base) else { return };
        if let Ok(mut l) = LAST.get_or_init(Default::default).lock() {
            if l.len() > 256 {
                l.clear();
            }
            l.insert(key, names.to_vec());
        }
    }

    /// The part's file (a design, or a triangle or STEP file), taken from `base` when relative.
    fn file(&self, base: &Path) -> Option<PathBuf> {
        match &self.source {
            PartSource::Parametric { design: f, .. } | PartSource::Discrete { file: f, .. } | PartSource::Buildings { file: f, .. } => Some(if f.is_relative() { base.join(f) } else { f.clone() }),
            _ => None,
        }
    }

    /// The names of the surface groups of `s` without the part's name, each once.
    fn group_names(&self, s: &Surface) -> Vec<String> {
        let head = format!("{}/", self.name);
        let mut names: Vec<String> = vec![];
        for g in &s.groups {
            let n = g.strip_prefix(&head).map_or_else(|| g.clone(), str::to_string);
            if !names.contains(&n) {
                names.push(n);
            }
        }
        names
    }

    /// Whether the part's sizes and placement can make a solid: sizes and the scale positive,
    /// every number finite.
    pub fn check(&self) -> Result<(), String> {
        let err = |what: &str| Err(format!("part \"{}\": {what}", self.name));
        let sizes: Vec<f64> = match &self.source {
            PartSource::Box { size } => size.to_vec(),
            PartSource::Sphere { radius } => vec![*radius],
            PartSource::Cylinder { radius, length, .. } => vec![*radius, *length],
            PartSource::Parametric { .. } | PartSource::Discrete { .. } | PartSource::Buildings { .. } => vec![],
        };
        if sizes.iter().any(|s| !(s.is_finite() && *s > 0.0)) {
            return err("its sizes must be positive");
        }
        let p = &self.placement;
        if !(p.scale.is_finite() && p.scale > 0.0) {
            return err("its scale must be positive");
        }
        if p.translate.iter().chain(&p.rotate).any(|v| !v.is_finite()) {
            return err("its placement must be finite numbers");
        }
        Ok(())
    }

    /// The values a parameter study can change on this part, with their current values:
    /// the listed design parameters (`param.NAME`; others in the design can be set too),
    /// placement (`translate.x`, `rotate.z`, `scale`) and shape sizes (`radius`, `size.x`,
    /// `length`).
    pub fn variables(&self) -> Vec<(String, String)> {
        let mut v = vec![];
        match &self.source {
            PartSource::Parametric { parameters, .. } => v.extend(parameters.iter().map(|(k, e)| (format!("param.{k}"), e.clone()))),
            PartSource::Discrete { .. } | PartSource::Buildings { .. } => {}
            PartSource::Box { size } => v.extend(["x", "y", "z"].iter().zip(size).map(|(a, s)| (format!("size.{a}"), s.to_string()))),
            PartSource::Sphere { radius } => v.push(("radius".into(), radius.to_string())),
            PartSource::Cylinder { radius, length, .. } => v.extend([("radius".into(), radius.to_string()), ("length".into(), length.to_string())]),
        }
        let p = &self.placement;
        for (i, a) in ["x", "y", "z"].iter().enumerate() {
            v.push((format!("translate.{a}"), p.translate[i].to_string()));
        }
        for (i, a) in ["x", "y", "z"].iter().enumerate() {
            v.push((format!("rotate.{a}"), p.rotate[i].to_string()));
        }
        v.push(("scale".into(), p.scale.to_string()));
        v
    }

    /// Set one of [`Part::variables`]. Design parameters take SolidCraft expressions; the
    /// others take a number, optionally with a unit (`"12 mm"`, `"5 deg"`).
    pub fn set(&mut self, var: &str, value: &str) -> Result<(), String> {
        if let Some(name) = var.strip_prefix("param.") {
            return match &mut self.source {
                PartSource::Parametric { parameters, .. } => {
                    if name.is_empty() || value.trim().is_empty() {
                        return Err(format!("{var}: needs a parameter name and a value"));
                    }
                    parameters.insert(name.to_string(), value.trim().to_string());
                    Ok(())
                }
                _ => Err(format!("part \"{}\" is not parametric, so it has no design parameter {name}", self.name)),
            };
        }
        let axis = |s: &str| match s {
            "x" => Ok(0),
            "y" => Ok(1),
            "z" => Ok(2),
            _ => Err(format!("{var}: the axis must be x, y or z")),
        };
        let (field, sub) = var.split_once('.').map_or((var, None), |(f, s)| (f, Some(s)));
        let need_axis = || sub.ok_or_else(|| format!("{var}: say which axis, e.g. {field}.x")).and_then(axis);
        match (field, &mut self.source) {
            ("translate", _) => self.placement.translate[need_axis()?] = quantity(value, Quantity::Length)?,
            ("rotate", _) => self.placement.rotate[need_axis()?] = quantity(value, Quantity::Angle)?,
            ("scale", _) => self.placement.scale = positive(var, quantity(value, Quantity::Number)?)?,
            ("size", PartSource::Box { size }) => size[need_axis()?] = positive(var, quantity(value, Quantity::Length)?)?,
            ("radius", PartSource::Sphere { radius }) | ("radius", PartSource::Cylinder { radius, .. }) => *radius = positive(var, quantity(value, Quantity::Length)?)?,
            ("length", PartSource::Cylinder { length, .. }) => *length = positive(var, quantity(value, Quantity::Length)?)?,
            _ => return Err(format!("part \"{}\" has no value {var}; it has {}", self.name, self.variables().into_iter().map(|v| v.0).collect::<Vec<_>>().join(", "))),
        }
        Ok(())
    }
}

fn positive(var: &str, v: f64) -> Result<f64, String> {
    if v > 0.0 {
        Ok(v)
    } else {
        Err(format!("{var} must be positive"))
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Quantity {
    Length,
    Angle,
    Number,
}

/// A number with an optional unit: lengths in m (default), cm, mm or in; angles in deg
/// (default) or rad.
fn quantity(text: &str, q: Quantity) -> Result<f64, String> {
    let t = text.trim();
    let split = t.find(|c: char| c.is_alphabetic() || c == '°').unwrap_or(t.len());
    let (n, u) = (t[..split].trim(), t[split..].trim());
    let v: f64 = n.parse().map_err(|_| format!("\"{text}\" is not a number"))?;
    let f = match (q, u) {
        (_, "") => 1.0,
        (Quantity::Length, "m") => 1.0,
        (Quantity::Length, "cm") => 0.01,
        (Quantity::Length, "mm") => 0.001,
        (Quantity::Length, "in") => 0.0254,
        (Quantity::Angle, "deg" | "°") => 1.0,
        (Quantity::Angle, "rad") => 180.0 / std::f64::consts::PI,
        _ => return Err(format!("\"{text}\": unknown unit {u}")),
    };
    let v = v * f;
    if v.is_finite() {
        Ok(v)
    } else {
        Err(format!("\"{text}\" is not finite"))
    }
}

/// Groups of one 3MF body: CAD faces by name when known, else numbered; an untagged body is
/// one group.
fn body_surface(part: &str, b: &threemf::Body, face_names: &[Option<String>]) -> Surface {
    let mut s = Surface { parts: std::iter::once(0..b.tris.len()).collect(), ..Default::default() };
    let body = if b.name.is_empty() { "Body" } else { b.name.as_str() };
    if b.tri_face.is_empty() {
        s.push_group(format!("{part}/{body}"), b.tris.iter().copied());
        return s;
    }
    // several CAD faces may share a name (a face split by a later feature keeps its name)
    let mut by_name: BTreeMap<String, u32> = BTreeMap::new();
    let mut map = vec![0u32; b.faces.max(1) as usize];
    for (f, slot) in map.iter_mut().enumerate() {
        let n = match face_names.get(f).cloned().flatten() {
            Some(n) => format!("{part}/{body}/{n}"),
            None => format!("{part}/{body}/Face{}", f + 1),
        };
        let next = by_name.len() as u32;
        *slot = *by_name.entry(n).or_insert(next);
    }
    let mut names = vec![String::new(); by_name.len()];
    for (n, g) in by_name {
        names[g as usize] = n;
    }
    s.groups = names;
    s.tris = b.tris.clone();
    s.tri_group = b.tri_face.iter().map(|&f| map.get(f as usize).copied().unwrap_or(0)).collect();
    // drop names no triangle uses, keeping order
    let used = s.group_sizes();
    let mut renum = vec![u32::MAX; s.groups.len()];
    let mut kept = vec![];
    for (g, n) in s.groups.iter().enumerate() {
        if used[g] > 0 {
            renum[g] = kept.len() as u32;
            kept.push(n.clone());
        }
    }
    s.groups = kept;
    for g in &mut s.tri_group {
        *g = renum[*g as usize];
    }
    s
}

/// The solids of an STL file in its own units, each named as a part's surface names it: one
/// word ("Exhaust stack" becomes "Exhaust_stack"), `Surface` for the one solid of a file without
/// a name, `Solid2` for a second solid without one; solids of the same name are one.
pub fn stl_solids(file: &Path) -> Result<Vec<(String, Vec<[V3; 3]>)>, String> {
    let solids = stl::read_stl_solids(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let one = solids.len() == 1;
    let mut groups: Vec<(String, Vec<[V3; 3]>)> = vec![];
    for (i, (name, tris)) in solids.into_iter().enumerate() {
        let name = name.split_whitespace().collect::<Vec<_>>().join("_").replace('/', "_");
        let g = match (name.is_empty(), one) {
            (true, true) => "Surface".to_string(),
            (true, false) => format!("Solid{}", i + 1),
            (false, _) => name,
        };
        match groups.iter_mut().find(|(n, _)| *n == g) {
            Some((_, v)) => v.extend(tris),
            None => groups.push((g, tris)),
        }
    }
    Ok(groups)
}

fn discrete(part: &str, file: &Path, unit: LengthUnit, solid: Option<&str>) -> Result<Surface, String> {
    let ext = file.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    if solid.is_some() && ext != "stl" {
        return Err(format!("{}: one solid of a file is taken from an STL file only", file.display()));
    }
    let mut s = Surface::default();
    match ext.as_str() {
        "3mf" => {
            for b in threemf::read(file).map_err(|e| format!("{}: {e}", file.display()))? {
                s.append(body_surface(part, &b, &[]));
            }
        }
        "stl" => {
            let k = unit.metres();
            let mut groups = stl_solids(file)?;
            if let Some(one) = solid {
                let names: Vec<String> = groups.iter().map(|(n, _)| n.clone()).collect();
                groups.retain(|(n, _)| n == one);
                if groups.is_empty() {
                    return Err(format!("{} has no solid \"{one}\"; its solids are {}", file.display(), names.join(", ")));
                }
            }
            for (g, tris) in groups {
                s.push_group(format!("{part}/{g}"), tris.into_iter().map(|t| t.map(|v| v.map(|c| c * k))));
            }
        }
        "step" | "stp" => {
            // a CAD file: SolidCraft reads it and exports its bodies with their faces' names
            let without = "FluidCraft reads STEP files through SolidCraft. Without it, save the part as STL or 3MF in your CAD program and import that file";
            solidcraft::cli().map_err(|e| format!("{}: {without}. {e}", file.display()))?;
            for b in solidcraft::rebuild(file, &BTreeMap::new())? {
                s.append(body_surface(part, &b.body, &b.face_names));
            }
        }
        other => return Err(format!("{}: FluidCraft reads STL, 3MF and STEP files, not .{other}. Export the part as STL or 3MF from your CAD or mesh program and import that.", file.display())),
    }
    Ok(s)
}

fn quad(a: V3, b: V3, c: V3, d: V3) -> [[V3; 3]; 2] {
    [[a, b, c], [a, c, d]]
}

fn box_faces(size: [f64; 3]) -> Vec<(&'static str, Vec<[V3; 3]>)> {
    let h = size.map(|s| s / 2.0);
    let p = |x: f64, y: f64, z: f64| [x * h[0], y * h[1], z * h[2]];
    vec![
        ("XMin", quad(p(-1., -1., -1.), p(-1., -1., 1.), p(-1., 1., 1.), p(-1., 1., -1.)).to_vec()),
        ("XMax", quad(p(1., -1., -1.), p(1., 1., -1.), p(1., 1., 1.), p(1., -1., 1.)).to_vec()),
        ("YMin", quad(p(-1., -1., -1.), p(1., -1., -1.), p(1., -1., 1.), p(-1., -1., 1.)).to_vec()),
        ("YMax", quad(p(-1., 1., -1.), p(-1., 1., 1.), p(1., 1., 1.), p(1., 1., -1.)).to_vec()),
        ("ZMin", quad(p(-1., -1., -1.), p(-1., 1., -1.), p(1., 1., -1.), p(1., -1., -1.)).to_vec()),
        ("ZMax", quad(p(-1., -1., 1.), p(1., -1., 1.), p(1., 1., 1.), p(-1., 1., 1.)).to_vec()),
    ]
}

fn cylinder_faces(r: f64, len: f64, axis: Axis, n: usize) -> Vec<(&'static str, Vec<[V3; 3]>)> {
    // built along z, then turned onto the axis (z → x or y, keeping the winding)
    let turn = |v: V3| match axis {
        Axis::Z => v,
        Axis::X => [v[2], v[0], v[1]],
        Axis::Y => [v[1], v[2], v[0]],
    };
    let h = len / 2.0;
    let ring = |k: usize, z: f64| {
        let a = 2.0 * std::f64::consts::PI * k as f64 / n as f64;
        [r * a.cos(), r * a.sin(), z]
    };
    let (mut side, mut bottom, mut top) = (vec![], vec![], vec![]);
    for k in 0..n {
        let (a0, a1, b0, b1) = (ring(k, -h), ring(k + 1, -h), ring(k, h), ring(k + 1, h));
        side.extend(quad(a0, a1, b1, b0));
        bottom.push([[0.0, 0.0, -h], a1, a0]);
        top.push([[0.0, 0.0, h], b0, b1]);
    }
    let t = |v: Vec<[V3; 3]>| v.into_iter().map(|tri| tri.map(turn)).collect();
    vec![("Side", t(side)), ("Bottom", t(bottom)), ("Top", t(top))]
}

/// Enclosed volume of a closed surface, m³ (positive for outward winding).
pub fn volume(tris: &[[V3; 3]]) -> f64 {
    tris.iter().map(|t| dot(t[0], cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum::<f64>() / 6.0
}

/// All parts of a case, merged into one surface. Relative paths are taken from `base`.
pub fn surface(parts: &[Part], base: &Path) -> Result<Surface, String> {
    let mut s = Surface::default();
    for p in parts {
        s.append(p.surface(base)?);
    }
    if s.tris.is_empty() {
        return Err("the case has no parts".into());
    }
    Ok(s)
}

/// Make the parts' relative file paths absolute, from `base` (the case file's folder).
pub fn resolve_paths(parts: &mut [Part], base: &Path) {
    for p in parts {
        let path = match &mut p.source {
            PartSource::Parametric { design, .. } => design,
            PartSource::Discrete { file, .. } | PartSource::Buildings { file, .. } => file,
            _ => continue,
        };
        crate::case::from_folder(base, path);
    }
}

/// Unit of one of [`Part::variables`] when it is given as a bare number: `m` for lengths,
/// `deg` for rotations, none for the scale and for design parameters (a bare number there is
/// in SolidCraft's own units, millimetres and degrees).
pub fn unit(var: &str) -> &'static str {
    match var.split('.').next().unwrap_or("") {
        "translate" | "size" | "radius" | "length" => "m",
        "rotate" => "deg",
        _ => "",
    }
}

/// A part name that none of `parts` has: `base`, else `base 2`, `base 3`, … (a copy of
/// `Box 2` is `Box 3`, not `Box 2 2`).
pub fn unique_name(parts: &[Part], base: &str) -> String {
    let taken = |n: &str| parts.iter().any(|p| p.name == n);
    if !taken(base) {
        return base.to_string();
    }
    let stem = match base.rsplit_once(' ') {
        Some((s, n)) if !s.trim().is_empty() && !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()) => s,
        _ => base,
    };
    (2..).map(|i| format!("{stem} {i}")).find(|n| !taken(n)).unwrap_or_default()
}

/// Whether `name` can name a part: not empty, no spaces at either end, and none of `/` (it
/// separates the part from its surface or value) or `*` (it stands for any name in patterns).
pub fn check_name(name: &str) -> Result<(), String> {
    if name.trim().is_empty() {
        return Err("a part needs a name".into());
    }
    if name.trim() != name {
        return Err(format!("\"{name}\": a part name cannot start or end with a space"));
    }
    if name.contains(['/', '*']) {
        return Err(format!("\"{name}\": a part name cannot have / or * in it"));
    }
    Ok(())
}

/// `Part/variable` split into the part and its variable.
pub fn split_target(target: &str) -> Result<(&str, &str), String> {
    target.split_once('/').filter(|(p, v)| !p.is_empty() && !v.is_empty()).ok_or_else(|| format!("\"{target}\": write the part and its value as Part/value, e.g. Wing/param.span or Wing/rotate.y"))
}

/// Set `Part/variable` = `value` in a list of parts.
pub fn set(parts: &mut [Part], target: &str, value: &str) -> Result<(), String> {
    let (part, var) = split_target(target)?;
    let p = parts.iter_mut().find(|p| p.name == part).ok_or_else(|| format!("there is no part \"{part}\""))?;
    p.set(var, value)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fluidcraft-parts-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn shapes_are_closed_with_named_faces() {
        let b = Part { name: "Block".into(), source: PartSource::Box { size: [1.0, 2.0, 3.0] }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let s = b.surface(Path::new(".")).unwrap();
        assert_eq!(s.groups.len(), 6);
        assert_eq!(s.groups[1], "Block/XMax");
        assert!((volume(&s.tris) - 6.0).abs() < 1e-12);
        let c = Part { name: "Rod".into(), source: PartSource::Cylinder { radius: 1.0, length: 2.0, axis: Axis::X }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let s = c.surface(Path::new(".")).unwrap();
        let v = volume(&s.tris);
        assert!(v > 0.0 && (v - 2.0 * std::f64::consts::PI).abs() / v < 2e-3, "{v}");
        let (lo, hi) = s.aabb();
        assert!((hi[0] - lo[0] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn placement_and_study_values() {
        let mut p = Part { name: "Block".into(), source: PartSource::Box { size: [2.0, 2.0, 2.0] }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        p.set("rotate.z", "90 deg").unwrap();
        p.set("translate.x", "500 mm").unwrap();
        p.set("size.x", "4").unwrap();
        let q = p.placement.apply([1.0, 0.0, 0.0]);
        assert!((q[0] - 0.5).abs() < 1e-12 && (q[1] - 1.0).abs() < 1e-12, "{q:?}");
        let (lo, hi) = p.surface(Path::new(".")).unwrap().aabb();
        assert!((hi[1] - lo[1] - 4.0).abs() < 1e-12, "the 4 m side now lies along y");
        assert!(p.set("param.span", "1").is_err(), "a box has no design parameters");
        assert!(p.set("radius", "1").is_err());
        assert!(p.set("size.x", "-1").is_err());
        assert!(p.set("translate.x", "1 parsec").is_err());
        let mut parts = vec![p];
        set(&mut parts, "Block/scale", "2").unwrap();
        assert_eq!(parts[0].placement.scale, 2.0);
        assert!(set(&mut parts, "Nope/scale", "2").is_err());
        assert!(set(&mut parts, "scale", "2").is_err());
    }

    /// SET-14: a new part turns about its centre, one that says the origin swings round it; a
    /// quarter turn about an axis of the case comes after the turns it has; a placement saved
    /// before there was a pivot keeps turning about the origin, and a case file keeps the pivot.
    #[test]
    fn a_part_turns_about_its_pivot() {
        let d = tmp("pivot");
        std::fs::write(d.join("tri.stl"), "solid t\nfacet normal 0 0 1\nouter loop\nvertex 10 0 0\nvertex 11 0 0\nvertex 10 1 0\nendloop\nendfacet\nendsolid t\n").unwrap();
        let mut p = Part { name: "T".into(), source: PartSource::Discrete { file: "tri.stl".into(), unit: LengthUnit::M, solid: None }, placement: Placement::centred(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let centre = |p: &Part| {
            let (lo, hi) = p.surface(&d).unwrap().aabb();
            [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]))
        };
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|i| (a[i] - b[i]).abs() < 1e-9);
        p.placement.rotate = [0.0, 0.0, 90.0];
        assert!(near(centre(&p), [10.5, 0.5, 0.0]), "about its centre it turns in place: {:?}", centre(&p));
        p.placement.scale = 2.0;
        assert!(near(centre(&p), [10.5, 0.5, 0.0]), "and grows in place: {:?}", centre(&p));
        p.placement.scale = 1.0;
        p.placement.pivot = Pivot::Origin;
        assert!(near(centre(&p), [-0.5, 10.5, 0.0]), "about the origin it swings round: {:?}", centre(&p));
        // a quarter turn about X after one about Z: the angles that do both
        let z = Placement { rotate: [0.0, 0.0, 90.0], ..Placement::default() };
        let x = Placement { rotate: [90.0, 0.0, 0.0], ..Placement::default() };
        let both = z.turned(0, 90.0);
        for v in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.3, -0.7, 0.2]] {
            assert!(near(both.apply(v), x.apply(z.apply(v))), "{v:?}: {:?} ({:?})", both.apply(v), both.rotate);
        }
        assert_eq!(Placement::centred().turned(2, 90.0), Placement { rotate: [0.0, 0.0, 90.0], ..Placement::centred() }, "whole angles stay whole, the pivot stays");
        let y = Placement { rotate: [0.0, 90.0, 0.0], ..Placement::default() }.turned(2, 30.0);
        for v in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.2, 0.5, -0.4]] {
            let want = Placement { rotate: [0.0, 0.0, 30.0], ..Placement::default() }.apply(Placement { rotate: [0.0, 90.0, 0.0], ..Placement::default() }.apply(v));
            assert!(near(y.apply(v), want), "a quarter turn about Y first: {v:?} {:?}", y.rotate);
        }
        // as saved: without a pivot about the origin, as before there was one
        let read = |j: serde_json::Value| serde_json::from_value::<Placement>(j).unwrap().pivot;
        assert_eq!(read(serde_json::json!({"rotate": [0.0, 5.0, 0.0]})), Pivot::Origin);
        assert_eq!(read(serde_json::json!({"translate": [1.0, 0.0, 0.0]})), Pivot::Origin);
        assert_eq!(read(serde_json::json!({"rotate": [0.0, 5.0, 0.0], "pivot": "center"})), Pivot::Centre);
        let saved = |pl: Placement| serde_json::to_value(Part { placement: pl, ..p.clone() }).unwrap();
        assert_eq!(saved(Placement::centred())["placement"]["pivot"], "centre", "a new part keeps its pivot");
        assert!(saved(Placement::default()).get("placement").is_none(), "a part where its source puts it, as before");
        assert_eq!(saved(Placement { scale: 2.0, ..Placement::default() })["placement"]["pivot"], "origin");
        let back: Part = serde_json::from_value(saved(Placement::centred())).unwrap();
        assert_eq!(back.placement, Placement::centred());
    }

    /// SET-15: a part's file may be in micrometres or feet too; a part may take one solid of
    /// an STL file.
    #[test]
    fn units_include_micrometres_and_feet_and_a_part_takes_one_solid() {
        let read = |j: &str| serde_json::from_value::<LengthUnit>(serde_json::json!(j)).unwrap();
        assert_eq!(read("ft").metres(), 0.3048);
        assert_eq!((read("um"), read("µm")), (LengthUnit::Um, LengthUnit::Um));
        assert_eq!(serde_json::to_value(LengthUnit::Um).unwrap(), "um");
        assert_eq!(LengthUnit::ALL.map(LengthUnit::label), ["m", "cm", "mm", "µm", "in", "ft"]);
        assert_eq!(LengthUnit::of_metres(0.3048), Some(LengthUnit::Ft));
        assert_eq!(LengthUnit::of_metres(0.5), None);
        assert_eq!((LengthUnit::guess(25.0), LengthUnit::guess(2.0)), (LengthUnit::Mm, LengthUnit::M));
        let d = tmp("solids");
        std::fs::write(
            d.join("two.stl"),
            "solid Left\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid Left\n\
             solid Right\nfacet normal 0 0 1\nouter loop\nvertex 2 0 0\nvertex 3 0 0\nvertex 2 1 0\nendloop\nendfacet\nendsolid Right\n",
        )
        .unwrap();
        let part = |solid: Option<&str>| Part { name: "P".into(), source: PartSource::Discrete { file: "two.stl".into(), unit: LengthUnit::Ft, solid: solid.map(str::to_string) }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        assert_eq!(part(None).surface_names(&d).unwrap(), ["Left", "Right"]);
        let right = part(Some("Right")).surface(&d).unwrap();
        assert_eq!(right.groups, ["P/Right"]);
        assert!((right.aabb().0[0] - 2.0 * 0.3048).abs() < 1e-12, "in feet: {:?}", right.aabb());
        let e = part(Some("Middle")).surface(&d).unwrap_err();
        assert!(e.contains("Left, Right"), "{e}");
        assert_eq!(serde_json::to_value(&part(None).source).unwrap().get("solid"), None, "a whole file says no solid");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn length_units_by_name() {
        for u in LengthUnit::ALL {
            assert_eq!(LengthUnit::parse(u.label()), Some(u));
        }
        assert_eq!(LengthUnit::parse("microns"), Some(LengthUnit::Um));
        assert_eq!(LengthUnit::parse(" Millimetres "), Some(LengthUnit::Mm));
        assert_eq!(LengthUnit::parse("inches"), Some(LengthUnit::In));
        assert_eq!(LengthUnit::parse("feet"), Some(LengthUnit::Ft));
        assert_eq!(LengthUnit::parse("furlong"), None);
        assert_eq!(LengthUnit::Ft.metres(), 0.3048);
        assert_eq!(serde_json::to_string(&LengthUnit::Ft).unwrap(), "\"ft\"");
    }

    #[test]
    fn names_and_units_of_values() {
        assert_eq!(unit("radius"), "m");
        assert_eq!(unit("size.y"), "m");
        assert_eq!(unit("rotate.z"), "deg");
        assert_eq!(unit("scale"), "");
        assert_eq!(unit("param.length"), "", "a design parameter is a SolidCraft expression");
        let ball = |n: &str| Part { name: n.into(), source: PartSource::Sphere { radius: 1.0 }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let parts = vec![ball("Sphere"), ball("Sphere 2")];
        assert_eq!(unique_name(&parts, "Box"), "Box");
        assert_eq!(unique_name(&parts, "Sphere"), "Sphere 3");
        assert_eq!(unique_name(&parts, "Sphere 2"), "Sphere 3", "a copy of a numbered part");
        assert_eq!(unique_name(&[ball("2"), ball("2 2")], "2"), "2 3");
        assert!(check_name("Wing").is_ok() && check_name("Wing 2").is_ok());
        for bad in ["", " ", " Wing", "Wing/tip", "W*"] {
            assert!(check_name(bad).is_err(), "{bad:?}");
        }
        // a part that cannot make a solid says so before it is made
        let mut b = ball("B");
        b.source = PartSource::Sphere { radius: 0.0 };
        assert!(b.surface(Path::new(".")).unwrap_err().contains("positive"));
        let mut b = ball("B");
        b.placement.scale = f64::NAN;
        assert!(b.check().is_err());
        b.placement.scale = 1.0;
        b.placement.rotate[2] = f64::INFINITY;
        assert!(b.check().is_err());
        assert!(ball("B").check().is_ok());
    }

    #[test]
    fn discrete_parts_keep_surface_names() {
        let d = tmp("discrete");
        let stl = d.join("two.stl");
        std::fs::write(
            &stl,
            "solid wing\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1000 0 0\nvertex 0 1000 0\nendloop\nendfacet\nendsolid wing\n\
             solid flap\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid flap\n\
             solid wing\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 2 0 0\nvertex 0 2 0\nendloop\nendfacet\nendsolid wing\n\
             solid flap tip/2\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 3 0 0\nvertex 0 3 0\nendloop\nendfacet\nendsolid flap tip/2\n",
        )
        .unwrap();
        let p = Part { name: "W".into(), source: PartSource::Discrete { file: "two.stl".into(), unit: LengthUnit::Mm, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let s = p.surface(&d).unwrap();
        // solids of one name are one surface, and a name is one word without a /
        assert_eq!(s.groups, vec!["W/wing", "W/flap", "W/flap_tip_2"]);
        assert_eq!(s.tri_group, vec![0, 0, 1, 2]);
        assert!((s.tris[0][1][0] - 1.0).abs() < 1e-12, "mm converted to m");
        assert_eq!(p.surface_names(&d).unwrap(), ["wing", "flap", "flap_tip_2"]);

        let f = d.join("tagged.3mf");
        let body = threemf::Body { name: "Body1".into(), tris: vec![[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]; 3], tri_face: vec![0, 2, 2], faces: 3 };
        threemf::write(&f, &[body]).unwrap();
        let p = Part { name: "T".into(), source: PartSource::Discrete { file: f, unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let s = p.surface(&d).unwrap();
        assert_eq!(s.groups, vec!["T/Body1/Face1", "T/Body1/Face3"]);
        assert_eq!(s.tri_group, vec![0, 1, 1]);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A part's file written again and given its old change time (a copy that keeps the time)
    /// gives its new names: they are remembered by the file's length too.
    #[test]
    fn surface_names_follow_a_file_copied_with_its_time() {
        let d = tmp("copied");
        let stl = d.join("w.stl");
        let solids = |names: &[&str]| -> String {
            names.iter().map(|n| format!("solid {n}\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid {n}\n")).collect()
        };
        std::fs::write(&stl, solids(&["main", "flap"])).unwrap();
        let p = Part { name: "W".into(), source: PartSource::Discrete { file: stl.clone(), unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        assert_eq!(p.surface_names(&d).unwrap(), ["main", "flap"]);
        let t = std::fs::metadata(&stl).unwrap().modified().unwrap();
        std::fs::write(&stl, solids(&["main", "slat", "tab"])).unwrap();
        std::fs::File::options().write(true).open(&stl).unwrap().set_modified(t).unwrap();
        assert_eq!(std::fs::metadata(&stl).unwrap().modified().unwrap(), t);
        assert_eq!(p.surface_names(&d).unwrap(), ["main", "slat", "tab"]);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The names a part has depend on the operations kept on its surfaces: the same part and
    /// file without them (an undo took them away) has the file's own names, whatever was made
    /// last.
    #[test]
    fn surface_names_follow_the_operations_kept_on_the_part() {
        let d = tmp("ops-key");
        let stl = d.join("w.stl");
        std::fs::write(&stl, "solid main\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid main\n").unwrap();
        let plain = Part { name: "W".into(), source: PartSource::Discrete { file: stl, unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let renamed = Part { surface_ops: vec![crate::surfaceops::SurfaceOp::Rename { from: "main".into(), to: "body".into() }], ..plain.clone() };
        renamed.surface(&d).unwrap();
        assert_eq!(renamed.surface_names(&d).unwrap(), ["body"]);
        assert_eq!(plain.surface_names(&d).unwrap(), ["main"], "without the operation: the file's name");
        plain.surface(&d).unwrap();
        assert_eq!(renamed.surface_names(&d).unwrap(), ["body"], "made the other way last: still its own");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A part that could not be made is known once it is made for something else (a run's
    /// mesh), and a study's plan takes the names a part's file gave last instead of making it
    /// again for its new ones.
    #[test]
    fn surface_names_follow_the_part_as_made_last() {
        let d = tmp("made-last");
        let stl = d.join("w.stl");
        let solids = |names: &[&str]| -> String {
            names.iter().map(|n| format!("solid {n}\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid {n}\n")).collect()
        };
        let good = solids(&["main", "flap"]);
        // no STL, as long as the good one: the good one keeps its time below
        std::fs::write(&stl, "x".repeat(good.len())).unwrap();
        let t = std::fs::metadata(&stl).unwrap().modified().unwrap();
        let p = Part { name: "W".into(), source: PartSource::Discrete { file: stl.clone(), unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        assert!(p.surface_names(&d).is_err());
        std::fs::write(&stl, &good).unwrap();
        std::fs::File::options().write(true).open(&stl).unwrap().set_modified(t).unwrap();
        assert!(p.surface_names(&d).is_err(), "the same time and length: not made again at once");
        p.surface(&d).unwrap();
        assert_eq!(p.surface_names(&d).unwrap(), ["main", "flap"], "made since");
        std::fs::write(&stl, solids(&["main", "slat", "tab"])).unwrap();
        assert_eq!(planning(|| p.surface_names(&d)).unwrap(), ["main", "flap"], "a plan takes the names the file gave last");
        assert_eq!(p.surface_names(&d).unwrap(), ["main", "slat", "tab"], "outside a plan the part is made again");
        assert_eq!(planning(|| p.surface_names(&d)).unwrap(), ["main", "slat", "tab"], "names known are taken");
        // a part never made has no names in a plan
        let q = Part { name: "Q".into(), ..p.clone() };
        assert!(planning(|| q.surface_names(&d)).is_err(), "a plan makes no part with a file");
        assert_eq!(q.surface_names(&d).unwrap(), ["main", "slat", "tab"]);
        assert_eq!(planning(|| q.surface_names(&d)).unwrap(), ["main", "slat", "tab"]);
        // a shape has no file: a plan makes it
        let b = Part { name: "B".into(), source: PartSource::Sphere { radius: 1.0 }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        assert_eq!(planning(|| b.surface_names(&d)).unwrap(), ["Surface"]);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn cad_face_names_group_triangles() {
        let b = threemf::Body { name: "Wing".into(), tris: vec![[[0.0; 3]; 3]; 4], tri_face: vec![0, 1, 2, 1], faces: 3 };
        let names = vec![Some("F1:top".to_string()), None, Some("F1:top".to_string())];
        let s = body_surface("P", &b, &names);
        assert_eq!(s.groups, vec!["P/Wing/F1:top", "P/Wing/Face2"]);
        assert_eq!(s.tri_group, vec![0, 1, 0, 1]);
    }

    /// A STEP file is a part, read through SolidCraft when it is installed (skipped otherwise):
    /// the wing design exported as STEP gives the design's shape, with a surface for each CAD
    /// face.
    #[test]
    fn a_step_file_is_a_part() {
        let _env = solidcraft::lock_cli_env();
        let cli = match solidcraft::cli() {
            Ok(cli) => cli,
            Err(e) => {
                eprintln!("a_step_file_is_a_part: skipped: {e}");
                return;
            }
        };
        let dir = std::env::temp_dir().join(format!("fluidcraft-step-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/parts/wing.sc");
        for (ext, step) in [("step", true), ("stp", false)] {
            let file = dir.join(format!("wing.{ext}"));
            if step {
                let o = std::process::Command::new(&cli).arg("run").arg("--quiet").arg("--in").arg(&design).arg("--out").arg(&file).output().unwrap();
                assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            } else {
                // other bytes than the .step file (its header names the file), so SolidCraft
                // reads the .stp file instead of the result cached for the .step file
                let step = std::fs::read_to_string(dir.join("wing.step")).unwrap();
                let stp = step.replacen("'wing.step'", "'wing.stp'", 1);
                assert_ne!(stp, step, "the STEP header names wing.step");
                std::fs::write(&file, stp).unwrap();
            }
            let part = Part { name: "Wing".into(), source: PartSource::Discrete { file: format!("wing.{ext}").into(), unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
            let s = part.surface(&dir).unwrap();
            // a straight wing with a rounded section: two ends, two flat sides, two round edges
            assert_eq!(s.groups.len(), 6, "{:?}", s.groups);
            assert!(s.groups.iter().all(|g| g.starts_with("Wing/")), "{:?}", s.groups);
            let (lo, hi) = s.aabb();
            let size: Vec<f64> = (0..3).map(|a| hi[a] - lo[a]).collect();
            assert!((size[0] - 0.1).abs() < 1e-4 && (size[1] - 0.3).abs() < 1e-4 && (size[2] - 0.012).abs() < 1e-4, "{size:?} m: the design's chord, span and thickness");
            let made = Part { source: PartSource::Parametric { design: design.clone(), parameters: BTreeMap::new(), bodies: vec![] }, ..part.clone() }.surface(&dir).unwrap();
            let (v, want) = (volume(&s.tris), volume(&made.tris));
            assert!((v - want).abs() < 1e-3 * want, "{v} m³, the design {want} m³");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Without SolidCraft a STEP part says that SolidCraft reads it, what works without, and why SolidCraft
    /// was not found; a file of another kind says what FluidCraft reads. Needs no SolidCraft.
    #[test]
    fn a_part_file_says_what_reads_it() {
        let _env = solidcraft::lock_cli_env();
        let base = std::env::temp_dir();
        let missing = base.join(format!("fluidcraft-no-solidcraft-cli-{}", std::process::id()));
        let _cli = solidcraft::CliEnv::set(&missing);
        let part = |file: &str| Part { name: "P".into(), source: PartSource::Discrete { file: file.into(), unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        for file in ["bracket.step", "BRACKET.STP"] {
            let e = part(file).surface(&base).unwrap_err();
            assert!(e.contains("reads STEP files through SolidCraft") && e.contains(solidcraft::CLI_ENV), "{e}");
            assert!(e.contains("save the part as STL or 3MF"), "what works without it: {e}");
        }
        let e = part("x.iges").surface(&base).unwrap_err();
        assert!(e.contains("FluidCraft reads STL, 3MF and STEP files, not .iges"), "{e}");
    }

    #[test]
    fn which_files_carry_their_unit() {
        for (f, own, step) in [("a.stl", false, false), ("a.STL", false, false), ("a.3mf", true, false), ("a.step", true, true), ("A.STP", true, true), ("a", false, false)] {
            assert_eq!(file_has_unit(Path::new(f)), own, "{f}");
            assert_eq!(is_step(Path::new(f)), step, "{f}");
        }
    }

    #[test]
    fn case_toml_shape() {
        let p = Part {
            name: "Wing".into(),
            source: PartSource::Parametric { design: "wing.sc".into(), parameters: [("span".to_string(), "300 mm".to_string())].into(), bodies: vec![] },
            placement: Placement { rotate: [0.0, 5.0, 0.0], ..Default::default() },
            surface_ops: vec![],
            feature_angle: auto_feature_angle(),
        };
        #[derive(Serialize, Deserialize)]
        struct W {
            parts: Vec<Part>,
        }
        let t = toml::to_string(&W { parts: vec![p.clone()] }).unwrap();
        assert!(t.contains("type = \"parametric\""), "{t}");
        let back: W = toml::from_str(&t).unwrap();
        assert_eq!(back.parts[0], p);
    }

    #[test]
    fn a_placement_in_a_frame_becomes_the_lab_placement() {
        use fluidcraft_case::setup::Frame;
        // a frame at (1, 2, 3) with X along +Y and Z along +Z: its X is the lab Y, its Y the lab −X
        let f = Frame { name: "Duct".into(), origin: [1.0, 2.0, 3.0], x: [0.0, 1.0, 0.0], ..Frame::lab() };
        let p = Placement { translate: [1.0, 0.0, 0.0], rotate: [0.0, 0.0, 90.0], frame: Some("Duct".into()), ..Placement::default() };
        let lab = p.in_lab(&f).unwrap();
        assert_eq!(lab.frame, None);
        // 1 m along the frame's X is 1 m along the lab Y, after the frame's origin
        for (a, b) in lab.translate.iter().zip([1.0, 3.0, 3.0]) {
            assert!((a - b).abs() < 1e-12, "{:?}", lab.translate);
        }
        // a quarter turn about the frame's Z is one about the lab Z (they are parallel)
        assert!((lab.rotate[2] - 90.0).abs() < 1e-9 && lab.rotate[0].abs() < 1e-9 && lab.rotate[1].abs() < 1e-9, "{:?}", lab.rotate);
        // a turn about the frame's X (the lab Y) is a turn about the lab Y
        let q = Placement { rotate: [30.0, 0.0, 0.0], frame: Some("Duct".into()), ..Placement::default() };
        let lab = q.in_lab(&f).unwrap();
        let moved = lab.apply([1.0, 0.0, 0.0]);
        let want = Placement { rotate: [0.0, 30.0, 0.0], translate: [1.0, 2.0, 3.0], ..Placement::default() }.apply([1.0, 0.0, 0.0]);
        for (a, b) in moved.iter().zip(want) {
            assert!((a - b).abs() < 1e-9, "{moved:?} {want:?}");
        }
        // a placement without a frame is as it was, and a frame in a file keeps the file small
        assert!(Placement::default().is_default());
        assert!(!p.is_default());
        assert!(!serde_json::to_string(&Placement::default()).unwrap().contains("frame"));
    }

    /// Two buildings of a map file that overlap: the part keeps them through a save, and the
    /// voxels of its mesh are their union.
    #[test]
    fn a_buildings_part_round_trips_and_voxelises() {
        let d = std::env::temp_dir().join(format!("fc-buildings-part-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        // about 111 m a 0.001° north, 55.8 m a 0.001° east at 60° N
        let square = |west: f64| {
            let (e, s, n) = (west + 0.001, 59.9995, 60.0005);
            format!(r#"{{"type":"Feature","properties":{{"height":"20"}},"geometry":{{"type":"Polygon","coordinates":[[[{west},{s}],[{e},{s}],[{e},{n}],[{west},{n}],[{west},{s}]]]}}}}"#)
        };
        std::fs::write(d.join("map.geojson"), format!(r#"{{"type":"FeatureCollection","features":[{},{}]}}"#, square(10.0), square(10.0005))).unwrap();
        let source: PartSource = serde_json::from_str(r#"{"type":"buildings","file":"map.geojson"}"#).unwrap();
        assert_eq!(source, PartSource::Buildings { file: "map.geojson".into(), crop: None, wind_from: None, default_height: 10.0, level_height: 3.0 });
        let part = Part { name: "City".into(), source, placement: Placement::centred(), surface_ops: vec![], feature_angle: auto_feature_angle() };
        let again: Part = serde_json::from_str(&serde_json::to_string(&part).unwrap()).unwrap();
        assert_eq!(again, part);

        let s = part.surface(&d).unwrap();
        assert_eq!(s.groups, ["City/Walls", "City/Roofs", "City/Bottoms"]);
        assert_eq!(s.solids.len(), 1);
        assert_eq!(s.solids[0], 0..s.tris.len());
        let both = surface(&[part.clone(), Part { name: "Two".into(), ..part.clone() }], &d).unwrap();
        assert_eq!(both.solids, [0..s.tris.len(), s.tris.len()..2 * s.tris.len()], "a second part's solids come after the first's triangles");

        let mesh = s.clone().mesh();
        let (lo, hi) = s.aabb();
        let grid = crate::geometry::Grid::new([60, 80, 15], [lo[0] - 2.0 + 0.3, lo[1] - 2.0 + 0.3, -1.0], 2.0);
        use crate::geometry::Shape;
        assert!(mesh.inside([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 10.0]), "where the two overlap is solid");
        let volume = mesh.voxelize(&grid).len() as f64 * 8.0;
        let exact = (hi[0] - lo[0]) * (hi[1] - lo[1]) * 20.0;
        assert!((volume / exact - 1.0).abs() < 0.08, "{volume} against {exact}");
        let _ = std::fs::remove_dir_all(&d);
    }
}
