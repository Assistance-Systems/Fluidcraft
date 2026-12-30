// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field data out of runs, the same for every solver: snapshots of every zone and field (sent
//! live to scenes, given on request, and saved as post files: the solution history), and VTK
//! files of finite-volume fields for ParaView.
//!
//! The run loops ([`crate::run`] for the lattice, [`crate::fv`] for finite volumes) take the
//! snapshots; [`fields_due`] decides when scenes get a live one.

use fluidcraft::case::{Case, ObjectList, Scene, SolverMethod, UpdateUnit};
use fluidcraft::tunnel::TunnelCase;
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::motion::Transform;
use fluidcraft_case::results::RunWriter;
use fluidcraft_case::setup::{BoundaryKind, Phases};
use fluidcraft_mesh::vtk::{write_vtu, CellField};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_post::data::next_revision;
use fluidcraft_post::io::ValueType;
pub use fluidcraft_post::{Field, FieldKind, FieldSet, Reference, Zone, ZoneMesh};
use std::borrow::Cow;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

/// Live snapshots are sent at most this often, whatever the scenes ask for.
pub const MIN_INTERVAL: Duration = Duration::from_millis(500);

/// When the last live snapshot was sent.
#[derive(Clone, Copy, Debug)]
pub struct Sent {
    pub step: usize,
    /// Physical time, s.
    pub time: f64,
    pub at: Instant,
}

impl Sent {
    pub fn now(step: usize, time: f64) -> Sent {
        Sent { step, time, at: Instant::now() }
    }
}

/// True for a scene that shows solution fields, and so wants live snapshots: a field scene, and
/// a velocity-plane scene when `planes` (a run that draws no plane pictures of its own: the
/// lattice run sends those itself, cheaper than whole fields).
fn wants_fields(s: &Scene, planes: bool) -> bool {
    use fluidcraft::case::SceneKind;
    match s.kind {
        SceneKind::Field(_) => true,
        SceneKind::VelocityHorizontal | SceneKind::VelocityVertical => planes,
        SceneKind::Geometry | SceneKind::Mesh { .. } => false,
    }
}

/// The one place that decides when a run sends live fields ([`crate::run::RunEvent::Fields`]):
/// when a scene that shows fields is due by its update setting at step `step` (physical time
/// `time`, s), counted from the last snapshot sent, and never sooner than [`MIN_INTERVAL`] after it.
/// `planes`: the velocity-plane scenes are drawn from these fields too (see [`wants_fields`]).
pub fn fields_due(scenes: &ObjectList<Scene>, step: usize, time: f64, last: &Sent, planes: bool) -> bool {
    let wall = last.at.elapsed();
    wall >= MIN_INTERVAL
        && scenes.iter().filter(|s| wants_fields(s, planes)).any(|s| match s.update.unit {
            UpdateUnit::Steps => step >= last.step + (s.update.every.round() as usize).max(1),
            UpdateUnit::SimSeconds => time + 1e-12 >= last.time + s.update.every,
            UpdateUnit::WallSeconds => wall.as_secs_f64() >= s.update.wall().unwrap_or(1.0),
        })
}

// ---------------------------------------------------------------- snapshots

/// Reference values of a lattice Boltzmann tunnel, as its reports use them: the fluid, the inlet
/// speed, the part's largest size across the flow and its frontal area. `nu` is the kinematic
/// viscosity, m²/s.
pub fn lbm_reference(case: &TunnelCase, nu: f64) -> Reference {
    let c = case.report_context();
    // the lattice pressure is p − p∞ already (src/lbm.rs), so the far field is at 0
    Reference { density: c.rho, speed: c.speed, pressure: 0.0, viscosity: nu, length: case.length, area: c.frontal_area }
}

/// Every grid level of a lattice Boltzmann tunnel now, one zone per level, at the last step
/// submitted (downloads the field from the GPU). `nu`: see [`lbm_reference`].
pub fn lbm_snapshot(case: &mut TunnelCase, nu: f64) -> FieldSet {
    let reference = lbm_reference(case, nu);
    let carries = case.carries().clone();
    let (shown, over_time) = (carries.shown(), carries.over_time());
    let zone = |l: fluidcraft::lbm::LevelFields| {
        let flow = [Field::new("Velocity", "m/s", FieldKind::Vector, l.velocity), Field::new("Pressure", "Pa", FieldKind::Scalar, l.pressure)];
        let carried = shown.iter().zip(l.carried).map(|((_, name, unit), v)| Field::new(name, *unit, FieldKind::Scalar, v));
        // (as the finite volumes name them: fluidcraft_fv::stats)
        let means = l.means.into_iter().flat_map(|m| {
            let carried = over_time.iter().zip(m.carried).map(|((_, name, unit), v)| Field::new(name, *unit, FieldKind::Scalar, v));
            [
                Field::new("Mean velocity", "m/s", FieldKind::Vector, m.velocity),
                Field::new("Mean pressure", "Pa", FieldKind::Scalar, m.pressure),
                Field::new("Velocity RMS", "m/s", FieldKind::Vector, m.velocity_rms),
                Field::new("Reynolds shear stresses (u'v', u'w', v'w')", "m²/s²", FieldKind::Vector, m.shear),
                Field::new("Resolved turbulent kinetic energy", "m²/s²", FieldKind::Scalar, m.energy),
                Field::new("Pressure RMS", "Pa", FieldKind::Scalar, m.pressure_rms),
            ]
            .into_iter()
            .chain(carried)
        });
        Zone {
            name: l.name,
            mesh: ZoneMesh::Lattice { dims: l.dims, origin: l.origin, spacing: l.spacing },
            transform: Transform::default(),
            mask: Arc::new(l.mask),
            fields: flow.into_iter().chain(carried).chain(means).collect(),
        }
    };
    let zones = fluidcraft::lbm::tunnel_fields(case).into_iter().map(zone).collect();
    FieldSet { zones, time: case.step as f64 * case.dt, steady: false, step: case.step as u64, reference, revision: next_revision(), particles: None }
}

/// The pressure of the undisturbed stream, relative to the reference pressure, Pa: the pressure
/// the pressure coefficients are measured from ([`Reference::pressure`]). A density-based case has
/// a free stream of its own, which its first region gives ([`fluidcraft_case::setup::Setup::free_stream`]),
/// at 0 for air at sea level and at a non-zero gauge pressure at altitude. That needs a free-stream
/// boundary or an inlet with a speed: a case with only a total-pressure inlet has no undisturbed
/// stream (the gas at rest that [`fluidcraft_case::setup::Setup::free_stream`] makes up there is not
/// one to measure from), and measures from 0. The lattice, the pressure-based and the free-surface
/// solvers measure from a gauge pressure of 0.
pub fn far_field_pressure(case: &Case) -> f64 {
    if !matches!(case.solver.method, SolverMethod::FvDensity { .. }) {
        return 0.0;
    }
    let setup = &case.setup;
    let Some(region) = setup.regions.get(0) else { return 0.0 };
    let Some(phys) = setup.physics.by_name(&region.physics) else { return 0.0 };
    // the boundaries that give the stream a speed, as Setup::free_stream picks them before it falls back
    let has_stream = region.boundaries.iter().any(|b| match b.kind {
        BoundaryKind::FreeStream { direction, .. } => direction.iter().map(|c| c * c).sum::<f64>() > 0.0,
        BoundaryKind::Inlet { .. } => b.inflow_direction().is_some(),
        _ => false,
    });
    if !has_stream {
        return 0.0;
    }
    setup.free_stream(region).map(|f| f.pressure - phys.equation_of_state.reference_pressure()).filter(|p| p.is_finite()).unwrap_or(0.0)
}

/// Reference values of a finite-volume case: the fluid of its first region and its inlet speed
/// (as [`crate::fv`]'s reports take them), the pressure of the undisturbed stream
/// ([`far_field_pressure`]), and the part's reference length and frontal area along X
/// ([`fluidcraft::reference`]; 1 m and 1 m² without a part, `part_box` None).
pub fn fv_reference(case: &Case, part_box: Option<([f64; 3], [f64; 3])>) -> Reference {
    let ctx = crate::fv::context(case, part_box);
    Reference { density: ctx.rho, speed: ctx.speed, pressure: far_field_pressure(case), viscosity: fv_viscosity(case), length: ctx.length, area: ctx.frontal_area }
}

/// The kinematic viscosity, m²/s, of the first region's fluid (the liquid of a free surface).
pub(crate) fn fv_viscosity(case: &Case) -> f64 {
    let setup = &case.setup;
    let material = setup.regions.get(0).and_then(|r| setup.physics.by_name(&r.physics)).and_then(|p| match &p.phases {
        Phases::Single { material } => setup.material(material),
        Phases::FreeSurface { liquid, .. } => setup.material(liquid),
    });
    material.map_or(case.tunnel.nu, |m| m.nu())
}

/// The two reference values of a live snapshot of `case` that do not depend on the part: the
/// pressure the pressure coefficients are measured from, Pa ([`far_field_pressure`]; 0 for the
/// lattice), and the kinematic viscosity, m²/s, of the first region's fluid (the tunnel's for the
/// lattice). A run keeps them in its `run.json`, and a saved state takes them from there.
pub fn pressure_and_viscosity(case: &Case) -> (f64, f64) {
    if case.solver.method.is_fv() {
        (far_field_pressure(case), fv_viscosity(case))
    } else {
        (0.0, case.tunnel.nu)
    }
}

/// The reference values a live snapshot of `case` carries, worked out from the case alone, the
/// part read from its files (once): for a saved state whose run kept none. A finite-volume case
/// without a part gives 1 m and 1 m² for the part's size, as its runs do; a lattice case without a
/// part has no run to take them from, so None.
pub fn case_reference(case: &Case) -> Option<Reference> {
    let part = crate::session::case_part_geometry(case);
    if case.solver.method.is_fv() {
        return Some(fv_reference(case, part.map(|g| (g.lo, g.hi))));
    }
    let r = part?.reference();
    let (pressure, viscosity) = pressure_and_viscosity(case);
    Some(Reference { density: case.tunnel.rho, speed: case.tunnel.speed, pressure, viscosity, length: r.length, area: r.frontal_area })
}

/// Takes snapshots of a solver's fields, sharing the meshes that did not change between them.
pub struct Snapshots {
    pub reference: Reference,
    meshes: Vec<Option<Arc<PolyMesh>>>,
    /// A steady run, whose snapshots say the iteration instead of a time ([`FieldSet::steady`]).
    pub steady: bool,
    /// The run's latest particle results, put on every snapshot.
    pub particles: Option<Arc<fluidcraft_case::particles::ParticleResults>>,
}

impl Snapshots {
    pub fn new(reference: Reference) -> Snapshots {
        Snapshots { reference, meshes: vec![], steady: false, particles: None }
    }

    /// Every zone and field of `src` now.
    pub fn take(&mut self, src: &dyn FieldSource, time: f64, step: u64) -> FieldSet {
        let mut s = FieldSet::from_source(src, time, step, self.reference, &mut self.meshes);
        s.revision = next_revision();
        s.steady = self.steady;
        s.particles = self.particles.clone();
        s
    }

    /// The velocity of every zone of `src` now and the energy of its turbulence, and nothing else.
    pub(crate) fn wind(&mut self, src: &dyn FieldSource, time: f64, step: u64) -> FieldSet {
        FieldSet::from_source(&WindOf(src), time, step, self.reference, &mut self.meshes)
    }
}

/// The velocity of a source and the energy of its turbulence, as if it had no other field.
struct WindOf<'a>(&'a dyn FieldSource);

impl FieldSource for WindOf<'_> {
    fn zones(&self) -> Vec<ZoneInfo> {
        self.0.zones()
    }

    fn names(&self, zone: usize) -> Vec<FieldInfo> {
        use crate::wind_points::{ENERGY, VELOCITY};
        self.0.names(zone).into_iter().filter(|f| f.name == VELOCITY || f.name == ENERGY).collect()
    }

    fn cell_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        self.0.cell_values(zone, name)
    }

    fn cell_mask(&self, zone: usize) -> Cow<'_, [CellType]> {
        self.0.cell_mask(zone)
    }

    fn mesh_view(&self, zone: usize) -> MeshView<'_> {
        self.0.mesh_view(zone)
    }
}

// ---------------------------------------------------------------- the mesh before a run

/// Before a run: the finite-volume mesh the run would use as fields to draw a field scene from,
/// one zone with no solver fields, whose derived fields (cell volume and size, non-orthogonality,
/// skewness, volume change and aspect ratio) colour it and threshold it, as STAR-CCM+'s mesh field
/// functions work in any scene. With `make` false only a generated mesh that is up to date (or one
/// in memory) is used, none is made: the error says what to do.
pub fn mesh_set(case: &Case, case_file: Option<&Path>, part_box: Option<([f64; 3], [f64; 3])>, make: bool) -> Result<FieldSet, String> {
    let name = case.solver.mesh.clone();
    let m = case.meshes.by_name(&name).ok_or_else(|| format!("the solver's mesh \"{name}\" is not in the case"))?;
    if matches!(m.kind, fluidcraft::case::MeshKind::Lattice { .. }) {
        return Err(format!("the lattice \"{name}\" is laid out by its run: run the case to see it in a field scene (a mesh scene shows it now)"));
    }
    if !make {
        let st = crate::mesh::status(case, case_file, part_box, &name)?;
        if st.made_by_run {
            return Err(format!("\"{name}\" is made by each run: run the case to see it in a field scene"));
        }
        if !st.up_to_date {
            return Err(format!("generate the mesh \"{name}\" (right-click it, Generate mesh) to see its cells and their quality here before a run"));
        }
    }
    let (made, _, _) = crate::mesh::obtain(case, case_file, false, &name, part_box)?;
    let n = made.mesh.n_cells();
    let zone = Zone { name: "Fluid".into(), mesh: ZoneMesh::Poly(made.mesh.clone()), transform: Transform::default(), mask: Arc::new(vec![CellType::Active; n]), fields: vec![] };
    Ok(FieldSet { zones: vec![zone], time: 0.0, steady: false, step: 0, reference: fv_reference(case, part_box), revision: next_revision(), particles: None })
}

// ---------------------------------------------------------------- post files

/// Save `set` as a post file of the run that `w` writes (`post/<step>.fcpf`) and list it in the
/// run's manifest, keeping the newest `keep` (0: all). Like for the run's other result files, a
/// failure is told in the output window (through `sink`) and does not stop the run.
pub fn save_post(w: &mut RunWriter, set: &FieldSet, keep: usize, sink: &dyn Fn(crate::run::RunEvent)) {
    let r = fluidcraft_post::io::write(&w.dir.join("post"), set, ValueType::F32).and_then(|p| {
        if let Some(r) = &set.particles {
            crate::particles::save(&crate::particles::beside(&p), r).map_err(std::io::Error::other)?;
        }
        let name = p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        w.add_post_keeping(set.step, set.time, format!("post/{name}"), keep)
    });
    crate::run::written(w, &format!("the fields of step {}", set.step), r, sink);
}

/// The folder of run `run` in the output folder `output`.
pub fn run_folder(output: &Path, run: u32) -> Result<PathBuf, String> {
    fluidcraft_case::results::list(output).into_iter().find(|r| r.0 == run).map(|r| r.1).ok_or_else(|| format!("there is no run {run} in {}", output.display()))
}

/// The saved fields of run `run` in the output folder `output` at time step `step`, or its latest
/// saved fields when `step` is None.
pub fn load(output: &Path, run: u32, step: Option<u64>) -> Result<FieldSet, String> {
    let dir = run_folder(output, run)?;
    let m = fluidcraft_case::results::read_manifest(&dir).map_err(|e| format!("run {run}: {e}"))?;
    if m.post.is_empty() {
        return Err(format!("run {run} saved no fields: a run saves them at its end and as run.save_fields says"));
    }
    let entry = m.post_file(step).ok_or_else(|| {
        let steps: Vec<String> = m.post.iter().map(|h| h.step.to_string()).collect();
        format!("run {run} saved no fields at step {}; it saved steps {}", step.unwrap_or_default(), steps.join(", "))
    })?;
    read_post(&dir.join(&entry.file))
}

/// Post file `file` with the particles saved beside it ([`save_post`]).
pub fn read_post(file: &Path) -> Result<FieldSet, String> {
    let mut set = fluidcraft_post::io::read(file)?;
    let particles = crate::particles::beside(file);
    if particles.is_file() {
        set.particles = crate::particles::read(&particles).ok().map(Arc::new);
    }
    Ok(set)
}

// ---------------------------------------------------------------- VTK

/// Write `set` for ParaView and VisIt: a `.vtu` file per polyhedral zone (a `.vti` file per
/// lattice zone) with all its fields; with several zones the pieces go into a folder named after
/// `path` and a `.vtm` file groups them (the file to open). The extension of `path` is replaced
/// to fit; the file to open is returned. Zones with cells that are not all solved (overset, solid)
/// also get a "Cell type" field: 0 solved, 1 solid, 2 cut out, 3 interpolated, 4 no donor.
pub fn write_vtk(set: &FieldSet, path: &Path) -> Result<PathBuf, String> {
    let ext = |z: &Zone| match z.mesh {
        ZoneMesh::Lattice { .. } => "vti",
        ZoneMesh::Poly(_) => "vtu",
    };
    match set.zones.as_slice() {
        [] => Err("there are no fields to write: the solver has no zones yet".into()),
        [z] => {
            let p = path.with_extension(ext(z));
            write_zone(z, &p)?;
            Ok(p)
        }
        zones => {
            let vtm = path.with_extension("vtm");
            let folder = vtm.with_extension("");
            let stem = folder.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
            std::fs::create_dir_all(&folder).map_err(|e| format!("{}: {e}", folder.display()))?;
            let mut blocks = String::new();
            for (i, z) in zones.iter().enumerate() {
                let safe: String = z.name.chars().map(|c| if c.is_alphanumeric() || c == '-' { c } else { '_' }).collect();
                let file = format!("{i}_{safe}.{}", ext(z));
                write_zone(z, &folder.join(&file))?;
                blocks.push_str(&format!("    <DataSet index=\"{i}\" name=\"{}\" file=\"{}/{}\"/>\n", xml(&z.name), xml(&stem), xml(&file)));
            }
            let text = format!(
                "<?xml version=\"1.0\"?>\n<VTKFile type=\"vtkMultiBlockDataSet\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n  <vtkMultiBlockDataSet>\n{blocks}  </vtkMultiBlockDataSet>\n</VTKFile>\n"
            );
            std::fs::write(&vtm, text).map_err(|e| format!("{}: {e}", vtm.display()))?;
            Ok(vtm)
        }
    }
}

fn xml(s: &str) -> String {
    s.replace('&', "&amp;").replace('"', "&quot;").replace('<', "&lt;").replace('>', "&gt;")
}

/// The values a VTK file gets for one zone, by name.
enum Values<'a> {
    Scalar(&'a [f64]),
    Owned(Vec<f64>),
    Vector(Vec<[f64; 3]>),
}

/// `set` with only the fields `names`, in that order: solver fields, derived fields (vorticity,
/// Q-criterion, pressure coefficient, …) and field functions, computed now as the scenes compute
/// them (`functions`: the case's field functions and parameters, [`crate::scenes::functions`]).
/// A field one zone cannot give is left out of that zone (a note says so); a name no zone can
/// give is an error that says why ("did you mean …", the field function's mistake).
pub fn with_fields(set: &FieldSet, functions: &[fluidcraft_case::scene::FieldFunction], names: &[String]) -> Result<(FieldSet, Vec<String>), String> {
    let ev = fluidcraft_post::Evaluator::new(set, functions);
    let mut zones: Vec<Zone> = set.zones.iter().map(|z| Zone { fields: vec![], ..z.clone() }).collect();
    let mut notes = vec![];
    for name in names {
        let mut first_err = None;
        for (zi, z) in zones.iter_mut().enumerate() {
            match ev.field(zi, name) {
                Ok(f) if f.values.len() == z.n_cells() * f.kind.components() => z.fields.push(Field { name: name.clone(), ..f }),
                Ok(f) => {
                    first_err.get_or_insert_with(|| format!("\"{name}\" has {} values for the {} cells of {}", f.values.len(), z.n_cells(), z.name));
                }
                Err(e) => {
                    first_err.get_or_insert(e);
                }
            }
        }
        let missing: Vec<&str> = zones.iter().filter(|z| !z.fields.iter().any(|f| f.name == *name)).map(|z| z.name.as_str()).collect();
        if missing.len() == zones.len() {
            return Err(first_err.unwrap_or_else(|| format!("no field \"{name}\" in this solution")));
        }
        if !missing.is_empty() {
            notes.push(format!("\"{name}\" is not in {}: left out there", missing.join(", ")));
        }
    }
    Ok((FieldSet { zones, ..set.clone() }, notes))
}

fn write_zone(z: &Zone, path: &Path) -> Result<(), String> {
    let n = z.n_cells();
    let mut arrays: Vec<(String, Values)> = vec![];
    for f in &z.fields {
        if f.values.len() != n * f.kind.components() {
            return Err(format!("field \"{}\" of {} has {} values for {n} cells", f.name, z.name, f.values.len()));
        }
        match f.kind {
            FieldKind::Scalar => arrays.push((f.name.clone(), Values::Scalar(&f.values))),
            FieldKind::Vector => arrays.push((f.name.clone(), Values::Vector(f.values.as_chunks::<3>().0.to_vec()))),
            FieldKind::Tensor => {
                for (k, c) in ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"].iter().enumerate() {
                    arrays.push((format!("{} {c}", f.name), Values::Owned(f.values.iter().skip(k).step_by(9).copied().collect())));
                }
            }
        }
    }
    if z.mask.iter().any(|t| *t != CellType::Active) {
        arrays.push(("Cell type".into(), Values::Owned((0..n).map(|c| z.mask.get(c).copied().unwrap_or_default() as u8 as f64).collect())));
    }
    // the .vtu writer puts names into the file as they are: a field function's name may hold
    // characters XML keeps for itself (the .vti writer below escapes them itself)
    if matches!(z.mesh, ZoneMesh::Poly(_)) {
        for (name, _) in &mut arrays {
            *name = xml(name);
        }
    }
    let fields: Vec<CellField> = arrays
        .iter()
        .map(|(name, v)| match v {
            Values::Scalar(s) => CellField::Scalar(name, s),
            Values::Owned(s) => CellField::Scalar(name, s),
            Values::Vector(v) => CellField::Vector(name, v),
        })
        .collect();
    let r = match &z.mesh {
        ZoneMesh::Poly(m) if z.transform == Transform::default() => write_vtu(path, m, &fields),
        ZoneMesh::Poly(m) => {
            let mut placed = (**m).clone();
            placed.set_points(m.points().iter().map(|p| z.transform.apply(*p)).collect());
            write_vtu(path, &placed, &fields)
        }
        ZoneMesh::Lattice { dims, origin, spacing } => write_vti(path, *dims, *origin, *spacing, &fields),
    };
    r.map_err(|e| format!("{}: {e}", path.display()))
}

/// A lattice as VTK image data (cells x fastest, then y, then z, as the lattice orders them).
fn write_vti(path: &Path, dims: [usize; 3], origin: [f64; 3], spacing: f64, fields: &[CellField]) -> std::io::Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    let [nx, ny, nz] = dims;
    let [x, y, z] = origin;
    writeln!(w, "<?xml version=\"1.0\"?>\n<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">")?;
    writeln!(
        w,
        "<ImageData WholeExtent=\"0 {nx} 0 {ny} 0 {nz}\" Origin=\"{x} {y} {z}\" Spacing=\"{spacing} {spacing} {spacing}\">\n<Piece Extent=\"0 {nx} 0 {ny} 0 {nz}\">\n<CellData>"
    )?;
    for f in fields {
        match f {
            CellField::Scalar(name, v) => {
                writeln!(w, "<DataArray type=\"Float64\" Name=\"{}\" format=\"ascii\">", xml(name))?;
                for x in v.iter() {
                    writeln!(w, "{x}")?;
                }
            }
            CellField::Vector(name, v) => {
                writeln!(w, "<DataArray type=\"Float64\" Name=\"{}\" NumberOfComponents=\"3\" format=\"ascii\">", xml(name))?;
                for x in v.iter() {
                    writeln!(w, "{} {} {}", x[0], x[1], x[2])?;
                }
            }
        }
        writeln!(w, "</DataArray>")?;
    }
    writeln!(w, "</CellData>\n</Piece>\n</ImageData>\n</VTKFile>")?;
    w.flush()
}

// ---------------------------------------------------------------- time series

/// One file of a ParaView collection: the time it shows and the file. Files with the same time
/// and different `part` numbers are read together as the blocks of that moment.
#[derive(Clone, Debug, PartialEq)]
pub struct PvdEntry {
    /// Physical time, s.
    pub time: f64,
    pub part: usize,
    pub file: PathBuf,
}

/// The path of `file` as a collection file in `dir` names it: relative to `dir` when it is
/// inside it, with forward slashes (what ParaView reads on every system).
fn relative_name(file: &Path, dir: &Path) -> String {
    match file.strip_prefix(dir) {
        Ok(rel) => rel.components().map(|c| c.as_os_str().to_string_lossy().into_owned()).collect::<Vec<_>>().join("/"),
        Err(_) => file.to_string_lossy().into_owned(),
    }
}

/// Write a ParaView collection file (`.pvd`, ParaView's XML collection format): one `DataSet`
/// per entry with its time step, so ParaView plays the files as a time series. The extension of
/// `path` is set to `.pvd`; the file written is returned.
pub fn write_pvd(path: &Path, entries: &[PvdEntry]) -> Result<PathBuf, String> {
    let pvd = path.with_extension("pvd");
    let dir = pvd.parent().map(Path::to_path_buf).unwrap_or_default();
    let mut text = String::from("<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n  <Collection>\n");
    for e in entries {
        let file = relative_name(&e.file, &dir);
        text.push_str(&format!("    <DataSet timestep=\"{:e}\" group=\"\" part=\"{}\" file=\"{}\"/>\n", e.time, e.part, xml(&file)));
    }
    text.push_str("  </Collection>\n</VTKFile>\n");
    std::fs::write(&pvd, text).map_err(|e| format!("{}: {e}", pvd.display()))?;
    Ok(pvd)
}

// ---------------------------------------------------------------- surfaces and lines

/// Values at the points of a [`PolyData`]: `components` per point (1, 3 or 9).
#[derive(Clone, Debug, PartialEq)]
pub struct PointArray {
    pub name: String,
    pub components: usize,
    pub values: Vec<f64>,
}

/// Surfaces, lines and single points with values at their points, in the global frame (m): what
/// a `.vtp` file holds (VTK polygonal data).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PolyData {
    pub points: Vec<[f64; 3]>,
    /// Point indices, three per triangle.
    pub triangles: Vec<[u32; 3]>,
    /// Polylines, each the point indices along it.
    pub lines: Vec<Vec<u32>>,
    /// Single points (a point probe).
    pub verts: Vec<u32>,
    pub point_data: Vec<PointArray>,
}

impl PolyData {
    /// Whether it has nothing to draw.
    pub fn is_empty(&self) -> bool {
        self.triangles.is_empty() && self.lines.is_empty() && self.verts.is_empty()
    }
}

/// Write `d` as a `.vtp` file for ParaView (VTK XML polygonal data, ASCII). Point arrays whose
/// length does not fit the points are an error.
pub fn write_vtp(path: &Path, d: &PolyData) -> Result<(), String> {
    let n = d.points.len();
    for a in &d.point_data {
        if a.values.len() != n * a.components {
            return Err(format!("\"{}\" has {} values for {n} points", a.name, a.values.len()));
        }
    }
    let write = || -> std::io::Result<()> {
        let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
        writeln!(w, "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n<PolyData>")?;
        writeln!(
            w,
            "<Piece NumberOfPoints=\"{n}\" NumberOfVerts=\"{}\" NumberOfLines=\"{}\" NumberOfStrips=\"0\" NumberOfPolys=\"{}\">",
            d.verts.len(),
            d.lines.len(),
            d.triangles.len()
        )?;
        writeln!(w, "<PointData>")?;
        for a in &d.point_data {
            writeln!(w, "<DataArray type=\"Float64\" Name=\"{}\" NumberOfComponents=\"{}\" format=\"ascii\">", xml(&a.name), a.components)?;
            for p in a.values.chunks(a.components.max(1)) {
                writeln!(w, "{}", p.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(" "))?;
            }
            writeln!(w, "</DataArray>")?;
        }
        writeln!(w, "</PointData>\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">")?;
        for p in &d.points {
            writeln!(w, "{} {} {}", p[0], p[1], p[2])?;
        }
        writeln!(w, "</DataArray>\n</Points>")?;
        // connectivity and offsets of each kind of cell, as VTK reads them
        let mut cells = |tag: &str, list: &mut dyn Iterator<Item = &[u32]>| -> std::io::Result<()> {
            let (mut conn, mut offsets, mut end) = (String::new(), String::new(), 0usize);
            for c in list {
                end += c.len();
                conn.push_str(&c.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(" "));
                conn.push('\n');
                offsets.push_str(&format!("{end}\n"));
            }
            writeln!(w, "<{tag}>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n{conn}</DataArray>")?;
            writeln!(w, "<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n{offsets}</DataArray>\n</{tag}>")
        };
        cells("Verts", &mut d.verts.chunks(1))?;
        cells("Lines", &mut d.lines.iter().map(|l| l.as_slice()))?;
        cells("Polys", &mut d.triangles.iter().map(|t| t.as_slice()))?;
        writeln!(w, "</Piece>\n</PolyData>\n</VTKFile>")?;
        w.flush()
    };
    write().map_err(|e| format!("{}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::{SceneKind, SceneUpdate};
    use fluidcraft_mesh::block::BlockMesh;

    fn scenes(updates: &[SceneUpdate]) -> ObjectList<Scene> {
        use fluidcraft_case::scene::{ColorBy, Displayer, FieldScene, Shape};
        let field = || SceneKind::Field(FieldScene::with(Displayer::new("Part", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [0.8; 3] })));
        updates.iter().enumerate().map(|(i, u)| Scene { name: format!("S{i}"), kind: field(), update: *u, in_report: true, group: None }).collect()
    }

    fn ago(s: f64) -> Instant {
        Instant::now().checked_sub(Duration::from_secs_f64(s)).unwrap()
    }

    #[test]
    fn fields_are_due_by_the_scenes_update_settings() {
        let every = |every: f64, unit: UpdateUnit| SceneUpdate { every, unit };
        let last = |s: f64| Sent { step: 100, time: 1.0, at: ago(s) };
        let steps = scenes(&[every(10.0, UpdateUnit::Steps)]);
        assert!(!fields_due(&steps, 109, 1.0, &last(5.0), false));
        assert!(fields_due(&steps, 110, 1.0, &last(5.0), false));
        assert!(!fields_due(&steps, 500, 1.0, &last(0.1), false), "never more than twice a second");
        let sim = scenes(&[every(0.25, UpdateUnit::SimSeconds)]);
        assert!(!fields_due(&sim, 200, 1.2, &last(5.0), false));
        assert!(fields_due(&sim, 101, 1.25, &last(5.0), false));
        let wall = scenes(&[every(2.0, UpdateUnit::WallSeconds)]);
        assert!(!fields_due(&wall, 1000, 9.0, &last(1.0), false));
        assert!(fields_due(&wall, 101, 1.0, &last(2.5), false));
        // the first scene that is due counts; no scenes, no live fields
        let both = scenes(&[every(2.0, UpdateUnit::WallSeconds), every(10.0, UpdateUnit::Steps)]);
        assert!(fields_due(&both, 110, 1.0, &last(1.0), false));
        assert!(!fields_due(&ObjectList::default(), 1000, 9.0, &last(100.0), false));
        // geometry scenes need no field snapshots (nor a lattice run's velocity planes: it draws them itself)
        let geometry: ObjectList<Scene> = [Scene { name: "G".into(), kind: SceneKind::Geometry, update: every(2.0, UpdateUnit::WallSeconds), in_report: true, group: None }].into_iter().collect();
        assert!(!fields_due(&geometry, 1000, 9.0, &last(100.0), false));
        assert!(!fields_due(&geometry, 1000, 9.0, &last(100.0), true));
        // a velocity plane wants fields only from a run that draws no plane pictures (finite volumes)
        let plane: ObjectList<Scene> = [Scene { name: "V".into(), kind: SceneKind::VelocityHorizontal, update: every(10.0, UpdateUnit::Steps), in_report: true, group: None }].into_iter().collect();
        assert!(!fields_due(&plane, 110, 1.0, &last(5.0), false));
        assert!(fields_due(&plane, 110, 1.0, &last(5.0), true));
    }

    fn two_zones() -> FieldSet {
        let m = Arc::new(BlockMesh::new([3, 2, 1], [0.0; 3], [3.0, 2.0, 1.0]).build().unwrap());
        let n = m.n_cells();
        let mut mask = vec![CellType::Active; n];
        (mask[0], mask[1], mask[2]) = (CellType::Hole, CellType::Fringe, CellType::Orphan);
        let sea = Zone {
            name: "Sea <background>".into(),
            mesh: ZoneMesh::Poly(m),
            transform: Transform::default(),
            mask: Arc::new(mask),
            fields: vec![Field::new("Pressure", "Pa", FieldKind::Scalar, vec![1.5; n]), Field::new("Velocity", "m/s", FieldKind::Vector, vec![0.25; 3 * n])],
        };
        let hull = Zone {
            name: "Hull zone".into(),
            mesh: ZoneMesh::Poly(Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap())),
            transform: Transform { rotation: [1.0, 0.0, 0.0, 0.0], translation: [10.0, 0.0, 0.0] },
            mask: Arc::new(vec![CellType::Active; 8]),
            fields: vec![Field::new("Velocity gradient", "1/s", FieldKind::Tensor, (0..72).map(f64::from).collect())],
        };
        let tunnel = Zone {
            name: "Tunnel".into(),
            mesh: ZoneMesh::Lattice { dims: [2, 1, 1], origin: [0.0; 3], spacing: 0.5 },
            transform: Transform::default(),
            mask: Arc::new(vec![CellType::Active, CellType::Solid]),
            fields: vec![Field::new("Pressure", "Pa", FieldKind::Scalar, vec![1.0, 2.0])],
        };
        FieldSet { zones: vec![sea, hull, tunnel], ..Default::default() }
    }

    fn cells_in(path: &Path) -> String {
        let text = std::fs::read_to_string(path).unwrap();
        let at = text.find("NumberOfCells=\"").unwrap() + 15;
        text[at..at + text[at..].find('"').unwrap()].to_string()
    }

    #[test]
    fn vtk_files_for_one_zone_and_for_several() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-fields-vtk-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut set = two_zones();
        let all = write_vtk(&set, &dir.join("flow.vtk")).unwrap();
        assert_eq!(all, dir.join("flow.vtm"));
        let vtm = std::fs::read_to_string(&all).unwrap();
        assert_eq!(vtm.matches("<DataSet ").count(), 3, "{vtm}");
        assert!(vtm.contains("name=\"Sea &lt;background&gt;\" file=\"flow/0_Sea__background_.vtu\""), "{vtm}");
        let sea = std::fs::read_to_string(dir.join("flow/0_Sea__background_.vtu")).unwrap();
        assert_eq!(cells_in(&dir.join("flow/0_Sea__background_.vtu")), "6");
        assert!(sea.contains("Name=\"Cell type\"") && sea.contains("Name=\"Velocity\" NumberOfComponents=\"3\""), "overset cells are marked");
        let hull = std::fs::read_to_string(dir.join("flow/1_Hull_zone.vtu")).unwrap();
        assert!(hull.contains("Name=\"Velocity gradient xy\"") && !hull.contains("Cell type"));
        assert!(hull.contains("\n10 0 0\n"), "the zone is written where its transform puts it");
        let tunnel = std::fs::read_to_string(dir.join("flow/2_Tunnel.vti")).unwrap();
        assert!(tunnel.contains("WholeExtent=\"0 2 0 1 0 1\"") && tunnel.contains("Name=\"Cell type\""), "{tunnel}");

        set.zones.truncate(1);
        let one = write_vtk(&set, &dir.join("single.vtk")).unwrap();
        assert_eq!(one, dir.join("single.vtu"));
        assert_eq!(cells_in(&one), "6");
        assert!(write_vtk(&FieldSet::default(), &dir.join("none.vtk")).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_time_series_collection_lists_its_files_with_their_times() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-fields-pvd-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let e = |time: f64, part: usize, f: &str| PvdEntry { time, part, file: dir.join(f) };
        let entries = [e(0.5, 0, "flow/flow_000010.vtu"), e(1.0, 0, "flow/flow_000020.vtm"), e(1.0, 1, "flow/flow_000020_Plane & cut.vtp")];
        let pvd = write_pvd(&dir.join("flow.vtk"), &entries).unwrap();
        assert_eq!(pvd, dir.join("flow.pvd"));
        let text = std::fs::read_to_string(&pvd).unwrap();
        assert!(text.starts_with("<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\""), "{text}");
        assert!(text.contains("<DataSet timestep=\"5e-1\" group=\"\" part=\"0\" file=\"flow/flow_000010.vtu\"/>"), "{text}");
        assert!(text.contains("<DataSet timestep=\"1e0\" group=\"\" part=\"1\" file=\"flow/flow_000020_Plane &amp; cut.vtp\"/>"), "{text}");
        assert_eq!(text.matches("<DataSet ").count(), 3);
        // a file outside the collection's folder keeps its whole path
        let out = write_pvd(&dir.join("other.pvd"), &[PvdEntry { time: 0.0, part: 0, file: PathBuf::from("/elsewhere/a.vtu") }]).unwrap();
        assert!(std::fs::read_to_string(out).unwrap().contains("file=\"/elsewhere/a.vtu\""));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn surfaces_lines_and_points_with_values_make_a_vtp_file() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-fields-vtp-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let d = PolyData {
            points: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [2.0, 2.0, 2.0], [3.0, 2.0, 2.0], [5.0, 5.0, 5.0]],
            triangles: vec![[0, 1, 2]],
            lines: vec![vec![3, 4]],
            verts: vec![5],
            point_data: vec![
                PointArray { name: "Pressure <Pa>".into(), components: 1, values: vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0] },
                PointArray { name: "Velocity".into(), components: 3, values: (0..18).map(f64::from).collect() },
            ],
        };
        assert!(!d.is_empty() && PolyData::default().is_empty());
        let path = dir.join("part.vtp");
        write_vtp(&path, &d).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("<VTKFile type=\"PolyData\""), "{text}");
        assert!(text.contains("<Piece NumberOfPoints=\"6\" NumberOfVerts=\"1\" NumberOfLines=\"1\" NumberOfStrips=\"0\" NumberOfPolys=\"1\">"), "{text}");
        assert!(text.contains("Name=\"Pressure &lt;Pa&gt;\" NumberOfComponents=\"1\""), "names are escaped: {text}");
        assert!(text.contains("Name=\"Velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n0 1 2\n3 4 5\n"), "{text}");
        // each kind of cell: its connectivity, then where each ends
        assert!(text.contains("<Polys>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n0 1 2\n</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n3\n</DataArray>\n</Polys>"), "{text}");
        assert!(text.contains("<Lines>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n3 4\n</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n2\n"), "{text}");
        assert!(text.contains("<Verts>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n5\n"), "{text}");
        // values that do not fit the points are refused
        let mut wrong = d.clone();
        wrong.point_data[0].values.pop();
        assert!(write_vtp(&dir.join("wrong.vtp"), &wrong).unwrap_err().contains("5 values for 6 points"));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
