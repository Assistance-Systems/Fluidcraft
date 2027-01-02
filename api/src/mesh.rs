// SPDX-License-Identifier: AGPL-3.0-or-later
//! A mesh object's mesh, made one way for everybody: runs, `mesh.make`, `mesh.generate` and
//! Studio's mesh scenes all go through [`recipe`] and [`Recipe::make`], so a mesh scene shows
//! the surface names the solver will see.
//!
//! **Generated meshes.** Generate mesh (`mesh.make`) keeps the mesh with the case: the mesh
//! object gets a [`MeshState`] (what it was made from, its size and quality), and the mesh
//! itself is kept in memory and, once the case has a file, in `<case name>.meshes/` next to it
//! ([`crate::meshfile`]). Every input the mesh is made from goes into a digest ([`Inputs`]); while
//! the settings, the part and the flow give the same digest the mesh is up to date, and a run
//! uses it instead of meshing again. When they do not, [`status`] names what changed ("base
//! size changed: 0.250 m → 0.200 m"), and a run meshes first and says why.
//!
//! Undo of `mesh.make` or `mesh.clear` puts the previous [`MeshState`] back; the files of the
//! case's mesh folder follow the case when it is saved ([`keep_with_case`]): the meshes the
//! saved case names are written there, the others removed. Until then a file may outlive the
//! state that named it, and an undone state finds its mesh in memory or in its file.

pub(crate) mod ownfiles;
mod planned;
pub use planned::estimate_cells;

use crate::automesh::{length, QualityRow};
use crate::meshjob::{self, Job};
use fluidcraft::case::{Case, MeshCheck, MeshKind, MeshState, PolySource};
use fluidcraft::preflight::{level_of, set_level, Level};
use fluidcraft_case::motion::RigidBodyState;
use fluidcraft_fv::auto_mesh::{MeshPlan, QualitySummary};
use fluidcraft_mesh::layers::LayerReport;
use fluidcraft_mesh::octree::OctreeSpec;
use fluidcraft_mesh::progress::{Progress, Stage};
use fluidcraft_mesh::snap::SnapReport;
use fluidcraft_mesh::{PatchKind, PolyMesh, V3};
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

/// The part's bounding box in metres.
pub type PartBox = ([f64; 3], [f64; 3]);

/// Why a lattice has nothing to generate and keep.
pub const LATTICE_MADE_BY_RUN: &str = "a lattice is laid out by the lattice Boltzmann solver at the start of each run, in a moment: there is nothing to generate and keep";
/// Why an overset drop has nothing to generate and keep.
pub const OVERSET_MADE_BY_RUN: &str =
    "an overset drop meshes its sea and its hull zone at the start of each run, in the boat's starting pose: there is nothing to generate and keep (Studio's mesh scene shows them)";

// ---------------------------------------------------------------------------------------- digest

/// A 64-bit digest after FNV-1a, the same on every machine and in every build (std's hasher is not
/// promised to be), so a case file's digest stays valid.
#[derive(Clone, Copy)]
pub struct Digest {
    at: u64,
    /// Numbers count in full ([`Digest::f64`]).
    full: bool,
}

impl Default for Digest {
    fn default() -> Self {
        Digest { at: 0xcbf2_9ce4_8422_2325, full: true }
    }
}

impl Digest {
    const PRIME: u64 = 0x0000_0100_0000_01b3;

    /// One that takes numbers as FluidCraft 0.14.0 and those before it did, for what they have kept.
    pub(crate) fn as_in_0_14() -> Digest {
        Digest { full: false, ..Default::default() }
    }

    pub fn bytes(&mut self, b: &[u8]) -> &mut Self {
        for &x in b {
            self.word(x as u64);
        }
        self
    }

    /// A whole word at a time (geometry: millions of numbers).
    pub fn word(&mut self, w: u64) -> &mut Self {
        self.at ^= w;
        self.at = self.at.wrapping_mul(Self::PRIME);
        self
    }

    /// A number. Multiplied only, the highest bit of a word, where a number has its sign, stays the highest of the digest and
    /// nothing else changes with it. So two signs turned round took each other out, and a part that had been turned half round
    /// had the digest it had before. The upper half is folded into the lower for that.
    pub fn f64(&mut self, v: f64) -> &mut Self {
        self.word(v.to_bits());
        if self.full {
            self.at ^= self.at >> 32;
        }
        self
    }

    pub fn point(&mut self, p: V3) -> &mut Self {
        self.f64(p[0]).f64(p[1]).f64(p[2])
    }

    pub fn text(&mut self, s: &str) -> &mut Self {
        self.word(s.len() as u64).bytes(s.as_bytes())
    }

    pub fn tris(&mut self, t: &[[V3; 3]]) -> &mut Self {
        self.word(t.len() as u64);
        for tri in t {
            for p in tri {
                self.point(*p);
            }
        }
        self
    }

    /// Anything serialisable, through its JSON form.
    pub fn json<T: Serialize>(&mut self, v: &T) -> &mut Self {
        let s = serde_json::to_string(v).unwrap_or_default();
        self.text(&s)
    }

    pub fn hex(&self) -> String {
        format!("{:016x}", self.at)
    }

    /// As an input value: `#` and the hex digits.
    pub fn tag(&self) -> String {
        format!("#{}", self.hex())
    }
}

// ---------------------------------------------------------------------------------------- inputs

/// Everything a mesh is made from, input by input: (what, value). Lengths read "0.25 m" (every
/// digit, so any change shows), counts and ratios as plain numbers, and geometry and other large
/// inputs as a digest ("#…").
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Inputs(pub Vec<(String, String)>);

/// The input that says how the digests of geometry are taken ([`Digest::f64`]). FluidCraft 0.14.0 and those before it had
/// others of the same geometry and wrote nothing: a mesh of theirs is made again.
const DIGESTS: (&str, &str) = ("digests of geometry", "2");

impl Inputs {
    /// A mesh of this `kind`, which is made from geometry.
    fn made_of_geometry(&mut self, kind: &str) {
        self.add("mesh type", kind.into());
        self.add(DIGESTS.0, DIGESTS.1.into());
    }

    fn add(&mut self, what: &str, v: String) {
        self.0.push((what.to_string(), v));
    }

    fn length(&mut self, what: &str, v: f64) {
        self.add(what, format!("{v} m"));
    }

    fn number(&mut self, what: &str, v: impl std::fmt::Display) {
        self.add(what, v.to_string());
    }

    fn digest(&mut self, what: &str, d: &Digest) {
        self.add(what, d.tag());
    }

    /// The digest of all inputs together: the generated mesh's `inputs_hash`.
    pub fn hash(&self) -> String {
        let mut d = Digest::default();
        for (k, v) in self.map() {
            d.text(&k).text(&v);
        }
        d.hex()
    }

    pub fn map(&self) -> BTreeMap<String, String> {
        self.0.iter().cloned().collect()
    }

    /// What differs from `before` (the inputs a generated mesh was made from), in words.
    pub fn changes(&self, before: &BTreeMap<String, String>) -> Vec<String> {
        let now = self.map();
        let mut out = vec![];
        let shown = |v: &str| match v.strip_suffix(" m").and_then(|x| x.parse::<f64>().ok()) {
            Some(m) => length(m),
            None => v.to_string(),
        };
        // where a surface has no setting of its own, it has the mesh's
        let usual = |k: &str, map: &BTreeMap<String, String>| match k {
            _ if k.starts_with("cell size on ") => map.get("surface cell size").cloned(),
            _ if k.starts_with("prism layers on ") => Some("as the mesh".to_string()),
            // a mesh file's, when they are not set
            "mesh unit" => Some("m".to_string()),
            // an automated mesh's wake, when you did not set it
            "wake refinement" => Some("automatic".to_string()),
            // and its kind of cells
            "mesher" => Some(fluidcraft::case::Mesher::Trimmed.label().to_string()),
            "adaptive mesh quality" | "curvature refinement" | "gap refinement" => Some("off".into()),
            "minimum surface size" => Some("automatic".to_string()),
            "2D thickness" => Some(format!("{} m", fluidcraft::case::THICKNESS_2D)),
            _ => None,
        };
        // made by a version with other digests of the same geometry: they do not tell whether that has changed
        let same = |k: &str| before.get(k) == now.get(k);
        let another = same("mesh type") && !same(DIGESTS.0);
        if another {
            out.push("another version of FluidCraft made it".to_string());
        }
        for (k, v) in self.0.iter().filter(|(k, v)| k != DIGESTS.0 && !(another && v.starts_with('#'))) {
            match before.get(k).cloned().or_else(|| usual(k, before)) {
                Some(b) if &b == v => {}
                Some(b) if b.starts_with('#') || v.starts_with('#') => out.push(format!("{k} changed")),
                Some(b) => out.push(format!("{k} changed: {} → {}", shown(&b), shown(v))),
                None => out.push(format!("{k} is new")),
            }
        }
        for (k, b) in before.iter().filter(|(k, _)| !now.contains_key(*k) && *k != DIGESTS.0) {
            match usual(k, &now) {
                Some(v) if &v == b => {}
                Some(v) => out.push(format!("{k} changed: {} → {}", shown(b), shown(&v))),
                None => out.push(format!("{k} changed")),
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------------------- recipe

/// How a mesh object's mesh is made, worked out without meshing (cheap: it reads the part).
pub enum Recipe {
    /// The automated mesh around the parts, from its plan.
    Auto(Box<MeshPlan>),
    /// The automated mesh of a lifeboat drop: the sea from its plan with the hull cut in, drawn in
    /// the pose `reference`.
    Sea { spec: Box<OctreeSpec>, reference: RigidBodyState },
    /// A block around the part, its sides named after the tunnel's surfaces: the box of the
    /// region's `domain` (an automatic one: the tunnel's own).
    Block { cells: [usize; 3], part_box: PartBox, domain: Option<fluidcraft_case::setup::Domain> },
    /// A mesh file, its coordinates in `unit`, a 2D one extruded `thickness_2d` thick (m).
    File { path: PathBuf, unit: fluidcraft::parts::LengthUnit, thickness_2d: Option<f64> },
}

/// The case's part box in metres, read from its part.
pub fn part_box_of(case: &Case) -> Option<PartBox> {
    let tris = fluidcraft::tunnel::read_part(&case.in_lab().tunnel_opts()).ok()?;
    let s = case.tunnel.scale;
    let (lo, hi) = fluidcraft::geometry::TriMesh::new(tris).aabb();
    Some((lo.map(|v| v * s), hi.map(|v| v * s)))
}

/// The recipe of mesh `name` of the case. `part_box` (m) saves reading the part for a block
/// mesh; it is read when needed and not given.
pub fn recipe(case: &Case, name: &str, part_box: Option<PartBox>) -> Result<Recipe, String> {
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    let MeshKind::Polyhedral { source } = &m.kind else { return Err(LATTICE_MADE_BY_RUN.into()) };
    match source {
        PolySource::Automated { .. } => {
            // the automated mesher meshes the solver's mesh: make it this one
            let mut c = case.clone();
            c.solver.mesh = name.to_string();
            c.inlets_follow_the_mesh();
            c.sync_setup();
            if c.meshes_from_sea_plan() {
                if crate::fv::meshes_overset(&c) {
                    return Err(OVERSET_MADE_BY_RUN.into());
                }
                let (spec, reference) = crate::fv::whole_domain_spec(&c)?;
                return Ok(Recipe::Sea { spec: Box::new(spec), reference });
            }
            Ok(Recipe::Auto(Box::new(crate::fv::automated_plan(&c)?)))
        }
        PolySource::Block { cells } => {
            let b = part_box.or_else(|| part_box_of(case)).ok_or("a block mesh is made around the part: import the part first")?;
            Ok(Recipe::Block { cells: *cells, part_box: b, domain: case.setup.regions.get(0).map(|r| r.domain.clone()) })
        }
        PolySource::File { path, unit, thickness_2d, .. } => Ok(Recipe::File { path: path.clone(), unit: *unit, thickness_2d: *thickness_2d }),
    }
}

/// The files the mesh `path` is read from: the file itself, or those of an OpenFOAM `polyMesh` folder.
pub(crate) fn files_of(path: &Path) -> Vec<PathBuf> {
    if !path.is_dir() {
        return vec![path.to_path_buf()];
    }
    let dir = if path.join("constant/polyMesh").is_dir() { path.join("constant/polyMesh") } else { path.to_path_buf() };
    ["points", "faces", "owner", "neighbour", "boundary", "cellZones", "faceZones"].map(|f| dir.join(f)).into()
}

/// The digest of a file, or of an OpenFOAM `polyMesh` folder's files: size and time of change.
fn file_digest(path: &Path) -> Digest {
    let mut d = Digest::default();
    for p in files_of(path) {
        d.text(&p.display().to_string());
        if let Ok(m) = std::fs::metadata(p) {
            d.word(m.len());
            let t = m.modified().ok().and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map_or(0, |t| t.as_nanos() as u64);
            d.word(t);
        }
    }
    d
}

fn spec_digest(s: &OctreeSpec, surfaces: bool) -> Digest {
    let mut d = Digest::default();
    d.point(s.min).point(s.max).f64(s.base_size).word(s.buffer_layers as u64).word(s.two_d as u64).word(s.max_cells as u64).word(s.band_flat_outside as u64);
    for b in &s.boxes {
        d.point(b.min).point(b.max).f64(b.size);
    }
    for b in &s.spheres {
        d.point(b.centre).f64(b.radius).f64(b.size);
    }
    for c in &s.cylinders {
        d.point(c.centre).point(c.axis).f64(c.radius).f64(c.length).f64(c.size);
    }
    for b in &s.turned_boxes {
        d.point(b.centre).point(b.extent).f64(b.turn).f64(b.size);
    }
    if let Some(b) = &s.band {
        d.f64(b.z).f64(b.half_thickness).f64(b.dz).f64(b.dx).f64(b.wave_height);
        for v in b.horizontal.iter().flatten() {
            d.f64(*v);
        }
    }
    for g in &s.joined {
        d.word(g.len() as u64);
        for i in g {
            d.word(*i as u64);
        }
    }
    if surfaces {
        for x in &s.surfaces {
            d.text(&x.name).tris(&x.triangles).f64(x.size.unwrap_or(-1.0)).word(x.remove_inside as u64);
        }
    }
    d
}

impl Recipe {
    /// Every input of the mesh, for [`Inputs::hash`] and to say what changed.
    pub fn inputs(&self) -> Inputs {
        let mut i = Inputs::default();
        match self {
            Recipe::Auto(p) => {
                i.made_of_geometry("automated");
                // the kind of cells, only when it is not the trimmed one (so a mesh made before
                // stays up to date)
                if !p.controls.mesher.is_default() {
                    i.add("mesher", p.controls.mesher.label().to_string());
                }
                if p.controls.adaptive_quality {
                    i.add("adaptive mesh quality", "on".into());
                }
                let mut g = Digest::default();
                for (n, t) in &p.parts {
                    g.text(n).tris(t);
                }
                i.digest("part geometry", &g);
                let mut b = Digest::default();
                b.point(p.min).point(p.max);
                i.digest("fluid box", &b);
                // which of the surfaces are walls and openings of the fluid inside the parts
                if let Some(w) = &p.inside {
                    let mut d = Digest::default();
                    d.text(&format!("{:?} {:?} {:?}", w.bounds, w.volumes, w.solids));
                    i.digest("walls and openings", &d);
                }
                i.length("base size", p.base_size.value);
                i.length("surface cell size", p.surface_size.value);
                // finer cells where a surface curves or lies close to another, only when they are asked
                // for (so a mesh made without them stays up to date)
                for (what, v, of) in [("curvature refinement", p.curvature.value, "points per circle"), ("gap refinement", p.proximity.value, "cells per gap")] {
                    if let Some(v) = v {
                        i.add(what, format!("{v} {of}"));
                    }
                }
                let usual = p.min_surface_size.is_auto() && p.min_surface_size.value == p.surface_size.value / 8.0;
                if p.curvature.value.or(p.proximity.value).is_some() && !usual {
                    i.length("minimum surface size", p.min_surface_size.value);
                }
                i.length("wake cell size", p.wake_size.value);
                let mut w = Digest::default();
                for (lo, hi) in p.wake_boxes() {
                    w.point(lo).point(hi);
                }
                i.digest("wake box", &w);
                // a wake refinement you set says how (only then, so a mesh made before stays up to date)
                if !p.controls.wake.is_auto() {
                    i.add("wake refinement", crate::automesh::wake_text(p));
                }
                i.number("growth rate", p.growth.value);
                i.number("prism layers", p.prism_layers.value);
                // without layers, their thickness and ratio make no difference
                if p.prism_layers.value > 0 {
                    i.length("first layer thickness", p.first_layer.value);
                    i.number("prism layer ratio", p.prism_ratio.value);
                }
                let mut z = Digest::default();
                z.json(&p.zones);
                // a cylinder is refined as one since, not over its bounding box: a mesh made
                // before is made again
                if p.zones.iter().any(|z| matches!(z.shape, fluidcraft_case::setup::ZoneShape::Cylinder { .. })) {
                    z.text("cylinders refined as cylinders");
                }
                i.digest("refinement zones", &z);
                // the refinements physics zones ask for (only when there are some, so a mesh
                // made before stays up to date), by shape and cell size: renaming a zone
                // changes no cell
                if !p.physics_zones.is_empty() {
                    let mut l = Digest::default();
                    l.json(&p.physics_zones.iter().map(|l| (&l.zone.shape, l.zone.size)).collect::<Vec<_>>());
                    i.digest("refinement from physics zones", &l);
                }
                // a surface a surface control sets apart (only those, so a mesh made before
                // surface controls stays up to date)
                for ((n, _), s) in p.parts.iter().zip(&p.surfaces) {
                    if s.size != p.surface_size.value {
                        i.length(&format!("cell size on {n}"), s.size);
                    }
                    if !s.layers && p.prism_layers.value > 0 {
                        i.add(&format!("prism layers on {n}"), "none".into());
                    }
                }
            }
            Recipe::Sea { spec, reference } => {
                i.made_of_geometry("sea plan");
                i.digest("sea mesh plan", &spec_digest(spec, false));
                let mut h = Digest::default();
                for s in &spec.surfaces {
                    h.text(&s.name).tris(&s.triangles).f64(s.size.unwrap_or(-1.0));
                }
                i.digest("hull geometry", &h);
                let mut r = Digest::default();
                r.json(reference);
                i.digest("boat pose", &r);
            }
            Recipe::Block { cells, part_box, domain } => {
                i.made_of_geometry("block");
                i.add("cells", format!("{} × {} × {}", cells[0], cells[1], cells[2]));
                let mut b = Digest::default();
                b.point(part_box.0).point(part_box.1);
                i.digest("part size and place", &b);
                // the region's domain sizes the block (an automatic one: the tunnel's own)
                let shown = match domain.as_ref().filter(|d| !d.automatic) {
                    Some(d) => {
                        let unit = if d.unit == fluidcraft_case::setup::DomainUnit::Metres { "m" } else { "part lengths" };
                        let sides: Vec<String> = fluidcraft_case::setup::AXIS_SIDES.iter().zip(d.sides()).map(|(a, v)| format!("{a} {v}")).collect();
                        format!("{} {unit}", sides.join(", "))
                    }
                    None => "automatic".into(),
                };
                i.add("domain", shown);
            }
            Recipe::File { path, unit, thickness_2d } => {
                i.add("mesh type", "file".into());
                i.add("mesh file", path.display().to_string());
                i.digest("file contents", &file_digest(path));
                // only when set, so a mesh kept before they could be set stays up to date
                if *unit != fluidcraft::parts::LengthUnit::M {
                    i.add("mesh unit", unit.label().into());
                }
                if let Some(t) = thickness_2d {
                    i.length("2D thickness", *t);
                }
            }
        }
        i
    }

    /// The cells the mesh will have, before meshing: exact for a block, about for an automated
    /// mesh (from its plan), unknown for a file or a sea plan. (cells, exact)
    pub fn planned_cells(&self) -> Option<(usize, bool)> {
        match self {
            Recipe::Auto(p) => Some((estimate_cells(p), false)),
            Recipe::Block { cells, .. } => Some((cells.iter().product(), true)),
            Recipe::Sea { .. } | Recipe::File { .. } => None,
        }
    }

    /// The most cells the mesher makes, for a mesh made by the octree mesher (automated, sea):
    /// above it meshing stops with an error. The tetrahedral and polyhedral meshers stop sooner
    /// than the trimmed one ([`fluidcraft_fv::auto_mesh::cell_limit`]).
    pub fn cell_limit(&self) -> Option<usize> {
        match self {
            Recipe::Auto(p) => Some(fluidcraft_fv::auto_mesh::cell_limit(p.controls.mesher)),
            Recipe::Sea { .. } => Some(fluidcraft_mesh::octree::MAX_CELLS),
            _ => None,
        }
    }

    /// Make the mesh now and check it.
    pub fn make(&self) -> Result<Made, String> {
        self.make_with(&Progress::NONE)
    }

    /// [`Recipe::make`], reporting each stage to `progress` and stopping with "meshing was
    /// cancelled" when it is cancelled ([`crate::meshjob`] makes meshes this way).
    pub fn make_with(&self, progress: &Progress) -> Result<Made, String> {
        let t = std::time::Instant::now();
        let inputs = self.inputs();
        // "meshing was cancelled" as it is; other errors say what was being made
        let error = |e: fluidcraft_mesh::MeshError, what: &str| if matches!(e, fluidcraft_mesh::MeshError::Cancelled) { e.to_string() } else { format!("{what}: {e}") };
        let mut adaptation = None;
        let (mesh, quality, snap, layers, mut warnings, reference) = match self {
            Recipe::Auto(p) => {
                // how far refining is, against the cells the plan expects
                let a = fluidcraft_fv::auto_mesh::generate_with(p, &progress.expecting(estimate_cells(p)))?;
                adaptation = a.adaptation;
                (a.mesh, Some(a.quality), Some(a.snap), Some(a.layers), a.warnings, None)
            }
            Recipe::Sea { spec, reference } => {
                let m = fluidcraft_mesh::octree::generate_with(spec, progress).map_err(|e| error(e, "meshing the sea"))?;
                (m.mesh, None, None, None, m.warnings, Some(*reference))
            }
            Recipe::Block { cells, part_box, domain } => (fluidcraft::model::poly_mesh(&PolySource::Block { cells: *cells }, Some(*part_box), domain.as_ref())?, None, None, None, vec![], None),
            Recipe::File { path, unit, thickness_2d } => {
                progress.at(Stage::Read, 0.0);
                let source = PolySource::File { path: path.clone(), unit: *unit, thickness_2d: *thickness_2d, surfaces: vec![] };
                let m = fluidcraft::model::poly_mesh(&source, None, None)?;
                progress.at(Stage::Read, 1.0);
                (m, None, None, None, vec![], None)
            }
        };
        if progress.cancelled() {
            return Err(fluidcraft_mesh::MeshError::Cancelled.to_string());
        }
        // the automated mesher checks its mesh and warns about bad cells itself; the sea's mesher
        // leaves its checks to the mesh scene
        let quality = match quality {
            Some(q) => q,
            None => {
                progress.at(Stage::Check, 0.0);
                let q = fluidcraft_fv::auto_mesh::summary(&mesh);
                if q.bad_cells > 0 && !matches!(self, Recipe::Sea { .. }) {
                    warnings.push(fluidcraft_fv::auto_mesh::bad_cells_told(q.bad_cells, None));
                }
                q
            }
        };
        let mut rows = crate::automesh::quality_rows(&quality);
        let walls: Vec<usize> = mesh.patches().iter().filter(|p| p.kind == PatchKind::Wall).flat_map(|p| p.faces()).collect();
        rows.push(crate::automesh::free_cell_row(fluidcraft_fv::scale_resolving::smallest_free_cell(&mesh, &walls)));
        rows.extend(audit_rows(&fluidcraft_mesh::quality::audit::inspect(&mesh)));
        rows.extend(snap.as_ref().map(crate::automesh::snap_rows).unwrap_or_default());
        rows.extend(layers.as_ref().map(crate::automesh::layer_rows).unwrap_or_default());
        if let Some(a) = adaptation {
            rows.extend(adaptation_rows(a));
        }
        Ok(Made {
            mesh: Arc::new(mesh),
            quality,
            checks: rows.into_iter().map(check).collect(),
            warnings,
            hash: inputs.hash(),
            inputs: inputs.map(),
            reference,
            made_at_ms: fluidcraft_case::results::now_ms(),
            seconds: t.elapsed().as_secs_f64(),
        })
    }
}

// ---------------------------------------------------------------------------------------- made

/// A mesh made (or taken from the store) with its checks.
pub struct Made {
    pub mesh: Arc<PolyMesh>,
    pub quality: QualitySummary,
    /// Every check with a verdict: the cells, then the wall and the prism layers of an automated
    /// mesh.
    pub checks: Vec<MeshCheck>,
    pub warnings: Vec<String>,
    /// The digest of its inputs, and the inputs one by one.
    pub hash: String,
    pub inputs: BTreeMap<String, String>,
    /// The pose a sea mesh is drawn in (the whole-domain motion's reference).
    pub reference: Option<RigidBodyState>,
    /// When it was made (ms since 1970) and how long that took (s).
    pub made_at_ms: u64,
    pub seconds: f64,
}

pub(crate) fn check(r: QualityRow) -> MeshCheck {
    MeshCheck { field: r.field.into(), label: r.label.into(), value: r.value, text: r.text, ok: r.ok, limit: r.limit.into() }
}

fn adaptation_rows(a: fluidcraft_fv::auto_mesh::Adaptation) -> [QualityRow; 3] {
    let row = |field, label, n: usize, hint| QualityRow {
        field, label, value: n as f64, text: n.to_string(), ok: true, limit: "", hint,
    };
    [
        row("split_wall_cells", "Wall cells refined", a.split_wall_cells,
            "Coarse cells divided after locating the wall. Extra splits for mesh balance are excluded."),
        row("relaxation_passes", "Wall smoothing limit", a.relaxation_passes,
            "Maximum smoothing passes in the accepted attempt. Motion can settle earlier."),
        row("adaptive_attempts", "Meshing attempts", a.attempts,
            "Number of attempts including the one that met all adaptive quality limits."),
    ]
}

/// Store raw counts (including the smaller side only for volume jumps) so
/// preflight, the advisor and Studio can use the same evidence after reload.
fn audit_rows(a: &fluidcraft_mesh::quality::audit::Audit) -> [QualityRow; 5] {
    let row = |field, label, n: usize, hint| QualityRow {
        field, label, value: n as f64, text: n.to_string(), ok: n == 0, limit: "none", hint,
    };
    [
        row("invalid_cells", "Invalid cells", a.invalid_cells.len(),
            "Cells with non-positive volume, non-finite geometry or failed closure. Repair the mesh before running."),
        row("invalid_internal_faces", "Invalid internal faces", a.invalid_internal.len(),
            "Faces with invalid geometry or a non-positive projection from owner to neighbour. Check for folded cells."),
        row("invalid_boundary_faces", "Invalid boundary faces", a.invalid_boundary.len(),
            "Boundary faces with invalid geometry or a non-positive outward projection from the owner. Check wall orientation."),
        row("severe_boundary_faces", "Boundary faces above 70°", a.severe_boundary,
            "Angle between the outward normal and the line from the owner centre to the face centre. Check wall alignment."),
        row("volume_jump_cells", "Cells at volume jumps", a.worst_jumps().count(),
            "Smaller cells at or below 1% of a neighbour's volume, counted once each. Inspect Volume change in the mesh scene."),
    ]
}

/// Every kind of check row, for what a field means.
fn all_rows() -> Vec<QualityRow> {
    let mut rows = crate::automesh::check_rows(&Default::default());
    rows.push(crate::automesh::free_cell_row(0.0));
    rows.extend(audit_rows(&Default::default()));
    rows.extend(adaptation_rows(fluidcraft_fv::auto_mesh::Adaptation { split_wall_cells: 0, relaxation_passes: 0, attempts: 0 }));
    rows.extend(crate::automesh::snap_rows(&SnapReport::default()));
    rows.extend(crate::automesh::layer_rows(&LayerReport { layers: 1, ..Default::default() }));
    rows
}

/// What a check means and what to do about it, by its field (for hover texts and MCP answers).
pub fn check_hint(field: &str) -> &'static str {
    all_rows().into_iter().find(|r| r.field == field).map_or("", |r| r.hint)
}

/// What a check is judged by, by its field ("below 70°"); empty for a number that is only
/// information.
pub fn check_limit(field: &str) -> &'static str {
    all_rows().into_iter().find(|r| r.field == field).map_or("", |r| r.limit)
}

/// Checks as JSON, each with its limit and hint.
pub fn checks_json(checks: &[MeshCheck]) -> serde_json::Value {
    let rows: Vec<serde_json::Value> = checks
        .iter()
        .map(|c| {
            let limit = if c.limit.is_empty() { check_limit(&c.field) } else { c.limit.as_str() };
            serde_json::json!({"field": c.field, "label": c.label, "value": c.value, "text": c.text, "ok": c.ok, "limit": limit, "hint": check_hint(&c.field)})
        })
        .collect();
    serde_json::Value::Array(rows)
}

impl Made {
    /// The state a mesh object keeps of it.
    pub fn state(&self) -> MeshState {
        MeshState {
            inputs_hash: self.hash.clone(),
            inputs: self.inputs.clone(),
            cells: self.mesh.n_cells(),
            faces: self.mesh.n_faces(),
            points: self.mesh.n_points(),
            quality: self.checks.clone(),
            warnings: self.warnings.clone(),
            made_at_ms: self.made_at_ms,
            seconds: self.seconds,
            file: None,
        }
    }
}

/// Make mesh `name` of the case now (see [`recipe`]).
pub fn make(case: &Case, name: &str, part_box: Option<PartBox>) -> Result<Made, String> {
    recipe(case, name, part_box)?.make()
}

/// A mesh as JSON for `mesh.make` and `mesh.generate`: its size, its surfaces (the boundaries
/// the solver binds), its checks and warnings, the plan's sizes for an automated mesh, and where
/// it came from (made now, or kept in memory or in a file).
pub fn made_json(name: &str, m: &Made, r: &Recipe, source: Source) -> serde_json::Value {
    let mesh = &m.mesh;
    let surfaces: Vec<serde_json::Value> = mesh.patches().iter().map(|p| serde_json::json!({"name": p.name, "type": p.kind.foam_name(), "faces": p.len})).collect();
    let mut v = serde_json::json!({
        "mesh": name,
        "cells": mesh.n_cells(),
        "faces": mesh.n_faces(),
        "points": mesh.n_points(),
        "surfaces": surfaces,
        "quality": checks_json(&m.checks),
        "quality_ok": m.checks.iter().all(|c| c.ok),
        "fit_to_run": MeshCheck::before_a_run(&m.checks, matches!(r, Recipe::Auto(_) | Recipe::Sea { .. })).is_empty(),
        "warnings": m.warnings,
        "seconds": m.seconds,
        "source": source,
    });
    if let Recipe::Auto(p) = r {
        v["sizes"] = serde_json::json!(crate::automesh::plan_rows(p));
    }
    v
}

// ---------------------------------------------------------------------------------------- store

/// Generated meshes kept in memory, newest last, up to this many cells together (the newest is
/// always kept).
const KEEP_CELLS: usize = 12_000_000;

fn store() -> &'static Mutex<Vec<Arc<Made>>> {
    static S: OnceLock<Mutex<Vec<Arc<Made>>>> = OnceLock::new();
    S.get_or_init(Default::default)
}

/// Keep a mesh in memory, by its inputs digest.
pub fn remember(m: Arc<Made>) {
    let mut s = store().lock().unwrap_or_else(|e| e.into_inner());
    s.retain(|x| x.hash != m.hash);
    s.push(m);
    while s.len() > 1 && s.iter().map(|x| x.mesh.n_cells()).sum::<usize>() > KEEP_CELLS {
        s.remove(0);
    }
}

/// The mesh made from inputs with this digest, if it is in memory.
pub fn recall(hash: &str) -> Option<Arc<Made>> {
    let s = store().lock().unwrap_or_else(|e| e.into_inner());
    s.iter().rev().find(|m| m.hash == hash).cloned()
}

/// Let go of a mesh in memory that nobody will ask for again.
pub(crate) fn forget(hash: &str) {
    store().lock().unwrap_or_else(|e| e.into_inner()).retain(|m| m.hash != hash);
}

/// The folder a case file keeps its generated meshes in: `<case name>.meshes` beside it.
pub fn mesh_dir(case_file: &Path) -> PathBuf {
    let name = case_file.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let stem = name.strip_suffix(".fluidcraft.toml").or_else(|| name.strip_suffix(".toml")).unwrap_or(&name).to_string();
    case_file.with_file_name(format!("{stem}.meshes"))
}

/// The file name of a generated mesh in the case's mesh folder.
pub fn file_name(hash: &str) -> String {
    format!("{hash}.{}", crate::meshfile::EXTENSION)
}

/// Where the generated mesh of `st` is stored: its own file (a job's copy of the case), or the
/// mesh folder of the case file.
pub fn stored_file(case_file: Option<&Path>, st: &MeshState) -> Option<PathBuf> {
    st.file.clone().or_else(|| case_file.map(|c| mesh_dir(c).join(file_name(&st.inputs_hash))))
}

/// Whether the generated mesh of `st` can be had (in memory, or in its file); why not.
pub(crate) fn available(case_file: Option<&Path>, st: &MeshState) -> Result<(), String> {
    if recall(&st.inputs_hash).is_some() {
        return Ok(());
    }
    let Some(path) = stored_file(case_file, st) else {
        return Err("its mesh was not kept (the case was never saved, and FluidCraft was closed since)".into());
    };
    match crate::meshfile::read_hash(&path) {
        Ok(h) if h == st.inputs_hash => Ok(()),
        Ok(_) => Err(format!("its file {} holds another mesh", path.display())),
        Err(_) if !path.exists() => Err(format!("its file {} is missing", path.display())),
        Err(e) => Err(e),
    }
}

/// The quality a generated mesh's state keeps, when it has every number.
fn kept_summary(st: &MeshState) -> Option<QualitySummary> {
    let v = |f: &str| st.quality.iter().find(|q| q.field == f).map(|q| q.value);
    Some(QualitySummary {
        cells: st.cells,
        max_non_orthogonality: v("max_non_orthogonality")?,
        max_skewness: v("max_skewness")?,
        min_volume: v("min_volume")?,
        bad_cells: v("bad_cells")? as usize,
        detail: None,
    })
}

/// The generated mesh of `st`: from memory, or read from its file (and then kept in memory).
pub fn load(case_file: Option<&Path>, st: &MeshState) -> Result<Arc<Made>, String> {
    if let Some(m) = recall(&st.inputs_hash) {
        return Ok(m);
    }
    available(case_file, st)?;
    let path = stored_file(case_file, st).expect("available");
    let (mesh, hash) = crate::meshfile::read(&path)?;
    if hash != st.inputs_hash {
        return Err(format!("{} holds another mesh", path.display()));
    }
    // the checks were made with the mesh: they need not be made again
    let quality = kept_summary(st).filter(|q| q.cells == mesh.n_cells()).unwrap_or_else(|| fluidcraft_fv::auto_mesh::summary(&mesh));
    let mut checks = if st.quality.is_empty() { crate::automesh::quality_rows(&quality).into_iter().map(check).collect() } else { st.quality.clone() };
    // Legacy reports have no face orientation or smaller-side counts.
    if !checks.iter().any(|c| c.field == "volume_jump_cells") {
        let rows = audit_rows(&fluidcraft_mesh::quality::audit::inspect(&mesh));
        checks.extend(rows.into_iter().map(check));
    }
    let m = Arc::new(Made {
        mesh: Arc::new(mesh),
        quality,
        checks,
        warnings: st.warnings.clone(),
        hash,
        inputs: st.inputs.clone(),
        reference: None,
        made_at_ms: st.made_at_ms,
        seconds: st.seconds,
    });
    remember(m.clone());
    Ok(m)
}

/// Where a mesh came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Source {
    /// Made now.
    Made,
    /// Already in memory.
    Memory,
    /// Read from the case's mesh folder.
    File,
}

/// The mesh of `name` for the settings as they are now: the one kept when it is up to date (in
/// memory, or in its file found by `case_file`), else made now and kept in memory. With `keep`
/// and a case file, the mesh is also written to the case's mesh folder when it is not there.
pub fn obtain(case: &Case, case_file: Option<&Path>, keep: bool, name: &str, part_box: Option<PartBox>) -> Result<(Arc<Made>, Recipe, Source), String> {
    let r = recipe(case, name, part_box)?;
    let hash = r.inputs().hash();
    let (m, how) = match recall(&hash) {
        Some(m) => (m, Source::Memory),
        None => {
            let kept = case.meshes.by_name(name).and_then(|m| m.generated.as_ref()).filter(|st| st.inputs_hash == hash).and_then(|st| load(case_file, st).ok());
            match kept {
                Some(m) => (m, Source::File),
                None => {
                    let m = Arc::new(r.make()?);
                    remember(m.clone());
                    (m, Source::Made)
                }
            }
        }
    };
    if let Some(c) = case_file.filter(|_| keep) {
        let path = mesh_dir(c).join(file_name(&m.hash));
        if crate::meshfile::read_hash(&path).ok().as_deref() != Some(m.hash.as_str()) {
            crate::meshfile::write(&path, &m.mesh, &m.hash)?;
        }
    }
    Ok((m, r, how))
}

/// The mesh a run of the case uses: the generated mesh of the solver's mesh when it is up to
/// date, the same mesh when an earlier run made it and it is still in memory, else made now by a
/// job in the background ([`crate::meshjob`]). It stays in memory for the next run. Says which in
/// `note` ("meshing first: …" with the reason). `watch` is called before a mesh has to be made,
/// and then with the job, ten times a second for as long as it is at it; true ends it with
/// [`crate::meshjob::CANCELLED`], as Cancel on the job does. A copy of the case a run or job works
/// on names the generated mesh's file ([`for_run_copy`]).
pub fn for_run(case: &Case, part_box: Option<PartBox>, note: &dyn Fn(String), watch: &mut dyn FnMut(Option<&Arc<Job>>) -> bool) -> Result<(Arc<Made>, Arc<Recipe>), String> {
    let name = case.solver.mesh.clone();
    let r = Arc::new(recipe(case, &name, part_box)?);
    let inputs = r.inputs();
    let hash = inputs.hash();
    let st = case.meshes.by_name(&name).and_then(|m| m.generated.as_ref());
    let first = match st {
        Some(st) if st.inputs_hash == hash => match load(None, st) {
            Ok(m) => {
                note(format!("uses the generated mesh \"{name}\" ({} cells) without meshing again", m.mesh.n_cells()));
                return Ok((m, r));
            }
            Err(e) => format!("the generated mesh \"{name}\" is up to date but cannot be used: {e}"),
        },
        Some(st) => {
            let why = inputs.changes(&st.inputs);
            format!("the generated mesh \"{name}\" is out of date ({})", if why.is_empty() { "its settings changed".into() } else { why.join("; ") })
        }
        None => format!("\"{name}\" has no generated mesh"),
    };
    if let Some(m) = recall(&hash) {
        note(format!("uses the mesh \"{name}\" made before ({} cells) without meshing again", m.mesh.n_cells()));
        return Ok((m, r));
    }
    if watch(None) {
        return Err(meshjob::CANCELLED.into());
    }
    note(format!("meshing first: {first}"));
    // the same mesh being made already (Generate mesh, another run): taken when it is made, not
    // made twice
    let going = meshjob::join(&hash);
    if going.is_some() {
        note(format!("waits for the mesh \"{name}\", which is being made already"));
    }
    let job = going.unwrap_or_else(|| meshjob::start_on(&name, r.clone(), Some(rayon::current_num_threads())));
    loop {
        if watch(Some(&job)) {
            // the mesher goes on for whoever else waits for this mesh (Generate mesh, another run)
            job.leave();
            if job.cancelled() {
                job.wait(None);
            }
            return Err(meshjob::CANCELLED.into());
        }
        if let Some(made) = job.wait(Some(std::time::Duration::from_millis(100))) {
            return made.map(|m| (m, r));
        }
    }
}

/// Make the case copy a run or a job works on name the file of its solver's generated mesh,
/// which it cannot find by the case file (it has none). A mesh only in memory is written to
/// `spare` (a job, which runs in another process), when given.
pub fn for_run_copy(copy: &mut Case, case_file: Option<&Path>, spare: Option<&Path>) {
    let solver = copy.solver.mesh.clone();
    for m in copy.meshes.0.iter_mut().filter(|m| m.name == solver) {
        let Some(st) = m.generated.as_mut() else { continue };
        if st.file.is_some() {
            continue;
        }
        let path = stored_file(case_file, st).filter(|p| crate::meshfile::read_hash(p).ok().as_deref() == Some(st.inputs_hash.as_str()));
        let path = path.or_else(|| {
            let dir = spare?;
            let m = recall(&st.inputs_hash)?;
            let p = dir.join(file_name(&st.inputs_hash));
            crate::meshfile::write(&p, &m.mesh, &m.hash).ok().map(|_| p)
        });
        if let Some(p) = path {
            st.file = Some(if p.is_relative() { std::env::current_dir().map(|d| d.join(&p)).unwrap_or(p) } else { p });
        }
    }
}

/// Keep the generated meshes with the case saved to `path` (from `from`, the file it had): the
/// ones it names are written to its mesh folder (from memory, or copied from the old folder);
/// other mesh files in that folder go. Returns notes on what could not be kept.
pub fn keep_with_case(case: &Case, from: Option<&Path>, path: &Path) -> Vec<String> {
    let dir = mesh_dir(path);
    let mut notes = vec![];
    let mut wanted = std::collections::HashSet::new();
    for m in case.meshes.iter() {
        let Some(st) = m.generated.as_ref() else { continue };
        let target = dir.join(file_name(&st.inputs_hash));
        wanted.insert(file_name(&st.inputs_hash));
        if crate::meshfile::read_hash(&target).ok().as_deref() == Some(st.inputs_hash.as_str()) {
            continue;
        }
        let r = match recall(&st.inputs_hash) {
            Some(made) => crate::meshfile::write(&target, &made.mesh, &made.hash),
            None => match stored_file(from, st).filter(|p| crate::meshfile::read_hash(p).ok().as_deref() == Some(st.inputs_hash.as_str())) {
                Some(old) => std::fs::create_dir_all(&dir).and_then(|_| std::fs::copy(&old, &target)).map(|_| ()).map_err(|e| format!("{}: {e}", target.display())),
                None => Err("it is neither in memory nor in a file any more: generate it again".into()),
            },
        };
        if let Err(e) = r {
            notes.push(format!("the generated mesh of \"{}\" was not kept with the case: {e}", m.name));
        }
    }
    // the folder holds the meshes the saved case names, nothing else
    if let Ok(list) = std::fs::read_dir(&dir) {
        for e in list.flatten() {
            let n = e.file_name().to_string_lossy().into_owned();
            let ours = n.ends_with(&format!(".{}", crate::meshfile::EXTENSION)) || n.ends_with(&format!(".{}.part", crate::meshfile::EXTENSION));
            if ours && !wanted.contains(&n) {
                let _ = std::fs::remove_file(e.path());
            }
        }
        let _ = std::fs::remove_dir(&dir);
    }
    notes
}

// ---------------------------------------------------------------------------------------- status

/// Where a mesh object stands: generated or not, up to date or why not, its size and quality.
#[derive(Clone, Debug, Default, Serialize)]
pub struct MeshStatus {
    pub mesh: String,
    /// What kind of mesh it is.
    #[serde(rename = "type")]
    pub kind: String,
    /// The solver runs on it.
    pub solver: bool,
    /// It has a generated mesh kept with the case.
    pub generated: bool,
    /// The generated mesh matches the settings as they are now (false when there is none).
    pub up_to_date: bool,
    /// Why it is not up to date: what changed, or that it is not generated.
    pub why: Vec<String>,
    /// The size of the generated mesh.
    pub cells: Option<usize>,
    pub faces: Option<usize>,
    pub points: Option<usize>,
    /// The cells it will have before meshing: exact for a block or a lattice, about for an
    /// automated mesh (from its plan).
    pub planned_cells: Option<usize>,
    pub planned_exact: bool,
    /// The cells of this very mesh as a run made it, when it is still in memory: the next run
    /// starts on it without meshing. None when it is generated (`cells` has them then).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub in_memory: Option<usize>,
    /// About how many cells an automated mesh would have at each fidelity (`case.level` sets it).
    /// Empty for other meshes.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub levels: Vec<LevelCells>,
    /// The fidelity the case had when this was worked out ([`level_of`]): that of `cells` and `planned_cells`.
    #[serde(skip)]
    pub level: Option<Level>,
    /// The most cells the mesher makes (automated and sea meshes): above it meshing stops, and
    /// what that means for this mesh ([`cell_limit_text`]).
    pub cell_limit: Option<usize>,
    pub cell_limit_text: Option<String>,
    /// The quality checks of the generated mesh, with their verdicts.
    pub quality: Vec<MeshCheck>,
    pub quality_ok: Option<bool>,
    /// No check that can stop or spoil a run fails ([`MeshCheck::before_a_run`]).
    pub fit_to_run: Option<bool>,
    pub warnings: Vec<String>,
    /// When it was made (ms since 1970) and how long it took (s).
    pub made_at_ms: Option<u64>,
    pub seconds: Option<f64>,
    /// Where the generated mesh is kept: a file, or "memory" until the case is saved.
    pub stored: Option<String>,
    /// The solver makes this mesh at the start of each run (a lattice, an overset drop): there
    /// is nothing to generate and keep.
    pub made_by_run: bool,
    /// Why the mesh cannot be made as the case is now (no part, a bad setting).
    pub problem: Option<String>,
}

/// About how many cells an automated mesh has at a fidelity.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct LevelCells {
    pub level: Level,
    pub cells: usize,
}

/// The cells of the automated mesh of `p` at each fidelity.
fn level_cells(p: MeshPlan) -> Vec<LevelCells> {
    let mut plan = p;
    let mut out = vec![];
    for level in Level::ALL {
        plan = plan.at(level.into());
        out.push(LevelCells { level, cells: estimate_cells(&plan) });
    }
    out
}

/// [`level_cells`] of a case that gets other sizes when a fidelity is picked than its mesh has now: one with cell sizes
/// of its own, which are automatic again then ([`set_level`]), and one whose cells follow the buildings
/// ([`fluidcraft::wind_site`]).
fn level_cells_once_picked(case: &Case, part_box: Option<PartBox>) -> Vec<LevelCells> {
    let cells = |level: Level| {
        let mut c = case.clone();
        set_level(&mut c, level).ok()?;
        let cells = recipe(&c, &c.solver.mesh, part_box).ok()?.planned_cells()?.0;
        Some(LevelCells { level, cells })
    };
    Level::ALL.into_iter().filter_map(cells).collect()
}

/// What the mesher's cell limit means for a mesh planned with about `planned` cells: "the mesher
/// stops above 20 M cells", and what to do when the plan comes near it.
pub fn cell_limit_text(planned: Option<usize>, limit: usize) -> String {
    let m = |n: usize| match n {
        10_000_000.. => format!("{:.0} M", n as f64 / 1e6),
        1_000_000.. => format!("{:.1} M", n as f64 / 1e6),
        _ => crate::meshcheck::count(n),
    };
    match planned {
        Some(n) if n > limit => format!("about {} cells planned, above the mesher's limit of {} cells: meshing would stop; a larger base size or larger refinement sizes keep it under", m(n), m(limit)),
        Some(n) if n as f64 > 0.8 * limit as f64 => format!("about {} cells planned, near the mesher's limit of {} cells (the count is an estimate): meshing stops above it", m(n), m(limit)),
        _ => format!("the mesher stops above {} cells", m(limit)),
    }
}

/// Where the generated mesh of `st` is kept, in words: its file, or memory until the case is
/// saved.
pub fn stored_text(case_file: Option<&Path>, st: &MeshState) -> String {
    match stored_file(case_file, st) {
        Some(p) if p.is_file() => p.display().to_string(),
        _ if recall(&st.inputs_hash).is_some() => "memory (saving the case keeps it in a file next to the case)".into(),
        _ => "nowhere: it is lost".into(),
    }
}

/// Cells of the lattice with `cells` across the part (every refinement level together).
fn lattice_cells(case: &Case, cells: usize, part_box: Option<PartBox>) -> Option<usize> {
    let (lo, hi) = part_box?;
    let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
    let mut o = case.tunnel_opts();
    o.cells = cells;
    match fluidcraft::tunnel::level_grids(size, &o) {
        Ok(g) => Some(fluidcraft::tunnel::level_cells(&g).0),
        Err(_) => {
            let (d, _) = fluidcraft::tunnel::layout(size, cells, o.domain.as_ref(), o.faces.as_ref());
            Some(fluidcraft::tunnel::cells_in(d))
        }
    }
}

/// Where mesh `name` stands (see [`MeshStatus`]). `case_file` finds its stored mesh; `part_box`
/// (m) saves reading the part.
pub fn status(case: &Case, case_file: Option<&Path>, part_box: Option<PartBox>, name: &str) -> Result<MeshStatus, String> {
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    let mut s = MeshStatus {
        mesh: name.to_string(),
        kind: m.kind.describe().into(),
        solver: case.solver.mesh == name,
        generated: m.generated.is_some(),
        level: level_of(case),
        ..Default::default()
    };
    if let Some(st) = &m.generated {
        s.cells = Some(st.cells);
        s.faces = Some(st.faces);
        s.points = Some(st.points);
        s.quality = st.quality.clone();
        s.quality_ok = Some(st.quality.iter().all(|q| q.ok));
        s.fit_to_run = Some(m.to_look_at().is_empty());
        s.warnings = st.warnings.clone();
        s.made_at_ms = Some(st.made_at_ms);
        s.seconds = Some(st.seconds);
        s.stored = Some(stored_text(case_file, st));
    }
    if let MeshKind::Lattice { cells } = m.kind {
        s.made_by_run = true;
        s.planned_cells = lattice_cells(case, cells, part_box.or_else(|| part_box_of(case)));
        s.planned_exact = true;
        s.why = vec![LATTICE_MADE_BY_RUN.into()];
        return Ok(s);
    }
    let r = match recipe(case, name, part_box) {
        Ok(r) => r,
        Err(e) => {
            s.made_by_run = e == OVERSET_MADE_BY_RUN;
            s.why = vec![e.clone()];
            if !s.made_by_run {
                s.problem = Some(e);
            }
            return Ok(s);
        }
    };
    if let Some((n, exact)) = r.planned_cells() {
        s.planned_cells = Some(n);
        s.planned_exact = exact;
    }
    s.cell_limit = r.cell_limit();
    s.cell_limit_text = s.cell_limit.map(|l| cell_limit_text(s.planned_cells, l));
    let inputs = r.inputs();
    if !m.generated.as_ref().is_some_and(|st| st.inputs_hash == inputs.hash()) {
        s.in_memory = recall(&inputs.hash()).map(|m| m.mesh.n_cells());
    }
    match &m.generated {
        None => s.why = vec!["not generated yet: a run makes the mesh first".into()],
        Some(st) if st.inputs_hash != inputs.hash() => {
            s.why = inputs.changes(&st.inputs);
            if s.why.is_empty() {
                s.why.push("its settings changed".into());
            }
        }
        Some(st) => match available(case_file, st) {
            Ok(()) => s.up_to_date = true,
            Err(e) => s.why = vec![format!("its stored copy cannot be used: {e}")],
        },
    }
    if let Recipe::Auto(p) = r {
        let as_planned = !s.solver || (level_of(case).is_some() && !fluidcraft::wind_site::sized(case));
        s.levels = if as_planned { level_cells(*p) } else { level_cells_once_picked(case, part_box) };
    }
    Ok(s)
}

/// The problem a run's preflight lists when the generated mesh of the solver is out of date (rule
/// `mesh.out_of_date`): the run makes it first, in about as long as it took last time. A tip, and
/// a warning when that takes a minute or more. `st` is the solver's mesh as [`status`] gives it;
/// None for a mesh that is up to date, not generated (a run makes it, as it always did), made by
/// the run itself or not the solver's.
pub fn stale_issue(st: &MeshStatus) -> Option<fluidcraft::case::CaseIssue> {
    use fluidcraft::case::{CaseIssue, NodePath};
    if !st.solver || !st.generated || st.up_to_date || st.made_by_run || st.problem.is_some() {
        return None;
    }
    let why = if st.why.is_empty() { "its settings changed".to_string() } else { st.why.join("; ") };
    let secs = st.seconds.filter(|s| *s > 0.0);
    let about = secs.map(|s| format!(" (about {})", fluidcraft::preflight::duration(s))).unwrap_or_default();
    let message = format!("mesh \"{}\" is out of date ({why}): it will be made first{about}", st.mesh);
    let node = NodePath::new(&["meshes", &st.mesh]);
    let issue = if secs.is_some_and(|s| s >= 60.0) { CaseIssue::warning(node, message) } else { CaseIssue::info(node, message) };
    Some(issue.rule("mesh.out_of_date").fix("Generate the mesh now", "mesh.make", serde_json::json!({ "mesh": st.mesh })).hint("Right-click the mesh, then Generate mesh, makes it and keeps it for the next runs."))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cells told for a fidelity are those its mesh is planned with when it is picked. In a study of the wind round
    /// buildings they go by the buildings: by the length of this street Draft had more cells than Final. And a cell size of
    /// your own goes back to automatic then: with 2.5 mm on the walls of this box, Draft was told to have those cells too.
    #[test]
    fn a_fidelity_tells_the_cells_that_picking_it_gives() {
        use serde_json::json;
        let run = |s: &mut crate::Session, id: &str, p: serde_json::Value| drop(crate::execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")));
        let look = |s: &crate::Session| status(&s.case, None, None, &s.case.solver.mesh).unwrap();
        let mut s = crate::Session::default();
        run(&mut s, "parts.add", json!({"name": "Box", "source": {"type": "box", "size": [0.4, 0.2, 0.2]}}));
        run(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
        run(&mut s, "case.level", json!({"level": "standard"}));
        let told = look(&s).levels;
        assert_eq!((told.len(), look(&s).planned_cells), (3, Some(told[1].cells)));
        let mesh = format!("meshes/{}", s.case.solver.mesh);
        run(&mut s, "value.set", json!({"node": mesh, "field": "surface_size", "value": "2.5 mm"}));
        let own = look(&s);
        assert!(own.planned_cells.unwrap() > 2 * told[1].cells, "{own:?}");
        assert_eq!(own.levels, told);

        let mut s = crate::Session::default();
        for (name, y) in [("North side", 14.0), ("South side", -14.0)] {
            run(&mut s, "parts.add", json!({"name": name, "source": {"type": "box", "size": [90.0, 12.0, 10.0]}, "placement": {"translate": [0.0, y, 5.0]}}));
        }
        run(&mut s, "wind_comfort.prepare", json!({"land": "farmland", "level": "draft"}));
        let told = look(&s).levels;
        assert_eq!(told.len(), 3);
        assert!(told.windows(2).all(|w| w[0].cells < w[1].cells), "{told:?}");
        for l in [told[1], told[2], told[0]] {
            let before = look(&s);
            run(&mut s, "case.level", json!({"level": l.level}));
            let now = look(&s);
            assert_eq!((now.planned_cells, &now.levels), (Some(l.cells), &told));
            // what a run costs, as the fidelity is picked and when the mesh has been looked at again
            for st in [&before, &now] {
                assert_eq!(crate::cost::estimate(&s.case, st, None).unwrap().cells, l.cells);
            }
        }
    }

    #[test]
    fn inputs_say_what_changed() {
        let mut a = Inputs::default();
        a.add("mesh type", "automated".into());
        a.length("base size", 0.25);
        a.number("prism layers", 5);
        a.digest("part geometry", Digest::default().text("ball"));
        let mut b = a.clone();
        assert_eq!(a.hash(), b.hash());
        b.0[1].1 = "0.2 m".into();
        b.0[2].1 = "7".into();
        b.0[3].1 = Digest::default().text("cube").tag();
        assert_ne!(a.hash(), b.hash());
        assert_eq!(b.changes(&a.map()), ["base size changed: 0.250 m → 0.200 m", "prism layers changed: 5 → 7", "part geometry changed"]);
        // a surface's own setting, compared with the mesh's where one side has none
        let mut d = a.clone();
        d.length("surface cell size", 0.03125);
        let mut e = d.clone();
        e.length("cell size on Ball/Surface", 0.02);
        e.add("prism layers on Ball/Surface", "none".into());
        assert_eq!(e.changes(&d.map()), ["cell size on Ball/Surface changed: 31.25 mm → 20.00 mm", "prism layers on Ball/Surface changed: as the mesh → none"]);
        assert_eq!(d.changes(&e.map()), ["cell size on Ball/Surface changed: 20.00 mm → 31.25 mm", "prism layers on Ball/Surface changed: none → as the mesh"]);
        // the kind of cells is an input only when it is not the trimmed one: a mesh made before
        // it could be chosen stays up to date, and the trimmed mesher is what a missing one means
        let mut m = a.clone();
        m.add("mesher", fluidcraft::case::Mesher::Polyhedral.label().into());
        assert_ne!(a.hash(), m.hash());
        assert_eq!(m.changes(&a.map()), ["mesher changed: Trimmed (hexahedra) → Polyhedra"]);
        assert_eq!(a.changes(&m.map()), ["mesher changed: Polyhedra → Trimmed (hexahedra)"]);
        // every digit counts: a tiny change is a change
        let mut c = a.clone();
        c.0[1].1 = format!("{} m", 0.25 + 1e-12);
        assert_ne!(a.hash(), c.hash());
        assert_eq!(Digest::default().text("x").hex().len(), 16);
        // a mesh made when the digests of the same geometry were others is made again, and what can be told is
        let (mut made, mut now) = (Inputs::default(), Inputs::default());
        made.add("mesh type", "automated".into());
        now.made_of_geometry("automated");
        for (i, size, d) in [(&mut made, 0.25, Digest::as_in_0_14()), (&mut now, 0.2, Digest::default())] {
            i.length("base size", size);
            i.digest("part geometry", d.clone().point([1.0, 2.0, 3.0]));
        }
        assert_eq!(now.changes(&made.map()), ["another version of FluidCraft made it", "base size changed: 0.250 m → 0.200 m"]);
        assert_eq!(now.changes(&now.map()), Vec::<String>::new());
    }

    /// A part that faces the wrong way is turned half round in CAD: every x and every y gets the other sign.
    #[test]
    fn a_part_that_is_turned_half_round_or_mirrored_has_another_digest() {
        let at = |k: usize| (k as f64).sin();
        let part: Vec<[V3; 3]> = (0..40).map(|t| [0, 1, 2].map(|c| [0, 1, 2].map(|a| at(9 * t + 3 * c + a)))).collect();
        let of = |mut d: Digest, times: V3| d.tris(&part.iter().map(|t| t.map(|p| [0, 1, 2].map(|a| times[a] * p[a]))).collect::<Vec<_>>()).hex();
        let forms = [[1.0; 3], [-1.0, -1.0, 1.0], [-1.0, 1.0, -1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [-1.0; 3], [2.0; 3], [0.5; 3]];
        let all: std::collections::BTreeSet<String> = forms.iter().map(|f| of(Digest::default(), *f)).collect();
        assert_eq!(all.len(), forms.len());
        // (until 0.14.0 it had not, and an earlier mesh was taken for its own)
        assert_eq!(of(Digest::as_in_0_14(), forms[0]), of(Digest::as_in_0_14(), forms[1]));
    }

    #[test]
    fn mesh_folder_sits_beside_the_case() {
        assert_eq!(mesh_dir(Path::new("/w/wing.fluidcraft.toml")), Path::new("/w/wing.meshes"));
        assert_eq!(mesh_dir(Path::new("/w/old.toml")), Path::new("/w/old.meshes"));
        assert_eq!(file_name("00ff"), "00ff.fcmesh");
    }
}
