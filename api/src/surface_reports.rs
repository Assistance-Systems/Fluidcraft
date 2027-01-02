// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface statistics and pressure drops ([`ReportKind::Surface`], [`ReportKind::PressureDrop`]),
//! probes of any field, volume statistics ([`ReportKind::Volume`]) and the pressure, shear and
//! per-surface forces and centres of pressure of a finite-volume solution, at every sample of a
//! run ([`Recorder`]) or from saved fields ([`compute`]).
//!
//! A report's parts are boundaries of the setup (by name, or `<region>/<boundary>`), derived parts
//! and mesh surfaces (`domain/x-`, `Part/*`). On boundary faces the value of a field is the
//! solver's own value there where it gives one (velocity, pressure, the mass flux, and the total
//! pressure made from them), otherwise its value in the cell next to the face; mass fluxes are
//! positive out of the fluid. On a derived part each triangle takes the mean of its corners and
//! its flow goes along the part's normal (planes, sample grids) or out of it (spheres, boxes,
//! cylinders). The statistics themselves are [`fluidcraft::reports::SurfaceStat`].

use crate::fields::Snapshots;
use fluidcraft::case::{Case, LoadKind, ObjectList, ProbeSpec, RefArea, Report, ReportKind, SurfaceLoadSpec};
use fluidcraft::reports::{FaceSample, ForcePart, SurfaceStat, VolumeStat};
use fluidcraft::tunnel::Sample;
use fluidcraft_case::boundary_values::BoundaryValues;
use fluidcraft_case::solver::SurfaceLoad;
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::scene::{Component, DerivedPart, FieldFunction, FieldRef, PartShape};
use fluidcraft_post::scene::{part_values, Built, Geometry, Parts};
use fluidcraft_post::{Evaluator, FieldKind, FieldSet, Values, ZoneMesh};
use std::borrow::Cow;
use std::collections::{BTreeMap, HashSet};
use std::path::PathBuf;

/// What one distinct report computes.
#[derive(Clone, Debug, PartialEq)]
enum What {
    Surface { statistic: SurfaceStat, field: FieldRef, parts: Vec<String> },
    /// The average of `field` (by `statistic`) over `from` minus that over `to`.
    Drop { from: Vec<String>, to: Vec<String>, field: FieldRef, statistic: SurfaceStat },
    /// A field at a point: given, or where the point derived part `part` is. Interpolated, or that of
    /// the cell whose centre is nearest (`by_cell`), as the finite-volume solver samples its points.
    Probe {
        field: FieldRef,
        at: [f64; 3],
        part: Option<String>,
        by_cell: bool,
    },
    /// A statistic of a field over the cells of regions and derived parts.
    Volume { statistic: VolumeStat, field: FieldRef, parts: Vec<String> },
    /// The force or moment on the surfaces the patterns match (all walls when none), the whole of
    /// it, its pressure or its shear.
    Load { load: LoadKind, surfaces: Vec<String>, part: ForcePart },
    /// The centre of pressure of the force on those surfaces.
    Cop { direction: [f64; 3], plane: fluidcraft::reports::CopPlane, coordinate: fluidcraft::reports::CopAxis, surfaces: Vec<String>, part: ForcePart },
}

impl What {
    /// The boundaries, derived parts and regions it is taken on.
    fn on(&self) -> Vec<&String> {
        match self {
            What::Surface { parts, .. } | What::Volume { parts, .. } => parts.iter().collect(),
            What::Drop { from, to, .. } => from.iter().chain(to).collect(),
            What::Probe { part, .. } => part.iter().collect(),
            What::Load { .. } | What::Cop { .. } => vec![],
        }
    }

    /// The field it reads.
    fn field(&self) -> Option<&FieldRef> {
        match self {
            What::Surface { statistic, field, .. } => statistic.uses_field().then_some(field),
            What::Volume { statistic, field, .. } => statistic.uses_field().then_some(field),
            What::Drop { field, .. } | What::Probe { field, .. } => Some(field),
            What::Load { .. } | What::Cop { .. } => None,
        }
    }

    /// The derived parts and field functions it reads.
    fn of(&self, parts: &[DerivedPart], functions: &[FieldFunction]) -> Of {
        let parts: Vec<DerivedPart> = self.on().into_iter().filter_map(|n| parts.iter().find(|d| d.name == *n)).cloned().collect();
        let mut read = vec![];
        self.field().into_iter().chain(parts.iter().filter_map(|d| d.field())).for_each(|f| functions_in(&f.name, functions, &mut read));
        Of { functions: read.into_iter().cloned().collect(), parts }
    }

    /// Whether the fields of a run's cells give just what the run itself does: at points, in cells
    /// and on derived parts. What is on the faces of a boundary is kept beside them, by the runs that
    /// keep it ([`BoundaryValues`]).
    fn is_in_cells(&self, parts: &[DerivedPart]) -> bool {
        match self {
            What::Probe { .. } | What::Volume { .. } => true,
            What::Surface { .. } | What::Drop { .. } => self.on().into_iter().all(|p| parts.iter().any(|d| d.name == *p)),
            What::Load { .. } | What::Cop { .. } => false,
        }
    }

    /// A key for what it gives a value of, whatever the derived parts and field functions are
    /// called: the shape of each part, and the expression of each function with what that reads.
    fn content(&self, parts: &[DerivedPart], functions: &[FieldFunction]) -> u64 {
        use std::hash::{Hash, Hasher};
        let field = |f: &FieldRef| format!("{:?}", FieldRef { name: definition(&f.name, functions, 0), ..f.clone() });
        let part = |name: &String| parts.iter().find(|d| d.name == *name).map_or_else(|| name.clone(), |d| format!("{:?} {:?}", d.shape, d.field().map(field)));
        let what = match self {
            What::Surface { statistic, .. } => format!("surface {statistic:?}"),
            What::Volume { statistic, .. } => format!("volume {statistic:?}"),
            What::Drop { from, statistic, .. } => format!("drop {statistic:?} from {}", from.len()),
            What::Probe { at, part, .. } => format!("probe {:?}", part.is_none().then_some(at)),
            What::Load { .. } | What::Cop { .. } => format!("{self:?}"),
        };
        let mut h = std::collections::hash_map::DefaultHasher::new();
        (what, self.on().into_iter().map(part).collect::<Vec<_>>(), self.field().map(field)).hash(&mut h);
        h.finish()
    }
}

/// What the field `name` is: the expression of a field function and, in turn, what that reads; the
/// name of one the solver gives.
fn definition(name: &str, functions: &[FieldFunction], depth: usize) -> String {
    let Some(f) = functions.iter().find(|f| f.name == name).filter(|_| depth < 8) else { return name.into() };
    let read = functions.iter().filter(|g| fluidcraft_post::expr::reads(f, g));
    read.fold(f.expression.clone(), |all, g| format!("{all}; {} = {}", g.name, definition(&g.name, functions, depth + 1)))
}

/// What the values of a report are of, besides the report: the derived parts and field functions it
/// reads as they were when the values were taken. A run keeps it with the report's definition.
#[derive(Default, serde::Serialize, serde::Deserialize)]
struct Of {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    parts: Vec<DerivedPart>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    functions: Vec<FieldFunction>,
}

/// Put the field functions that `name` is worked out from in `found`, itself first when it is one.
fn functions_in<'a>(name: &str, all: &'a [FieldFunction], found: &mut Vec<&'a FieldFunction>) {
    let Some(f) = all.iter().find(|f| f.name == name).filter(|f| !found.iter().any(|g| g.name == f.name)) else { return };
    found.push(f);
    all.iter().filter(|g| fluidcraft_post::expr::reads(f, g)).for_each(|g| functions_in(&g.name, all, found));
}

/// All that the values of the reports `names` of `case` are worked out with, each as its list in the case and its name:
/// those reports and the ones they read, the derived parts they are taken on, and the field functions they read.
pub(crate) fn worked_out_with(case: &Case, names: &[&str]) -> HashSet<(&'static str, String)> {
    let mut left: Vec<String> = names.iter().map(|n| n.to_string()).collect();
    let mut reports: Vec<Report> = vec![];
    while let Some(name) = left.pop() {
        let Some(r) = case.reports.by_name(&name).filter(|r| reports.iter().all(|x| x.name != r.name)) else { continue };
        left.extend(fluidcraft::reports::needs(r));
        if let ReportKind::ForceCoefficient { reference_area: RefArea::Report { report }, .. } | ReportKind::MomentCoefficient { reference_area: RefArea::Report { report }, .. } =
            &r.kind
        {
            left.push(report.clone());
        }
        reports.push(r.clone());
    }
    let mut found: HashSet<_> = reports.iter().map(|r| ("reports", r.name.clone())).collect();
    for s in specs(case, &ObjectList(reports)) {
        let of = s.what.of(&case.derived_parts.0, &case.field_functions.0);
        found.extend(of.parts.into_iter().map(|p| ("derived_parts", p.name)));
        found.extend(of.functions.into_iter().map(|f| ("field_functions", f.name)));
    }
    found
}

/// Where a run's sample keeps what the solver gives for a report, by the key it has there.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum Slot {
    /// A point probe ([`Sample::probes`]).
    Probe(u64),
    /// A force or moment on named surfaces ([`Sample::loads`]).
    Load(u64),
    /// What the recorder or the run itself gives ([`Sample::surface_stats`]).
    Recorded(u64),
}

impl Slot {
    /// None for a report worked out from the force on the whole part, from the part's geometry or
    /// from other reports.
    pub fn of(r: &Report) -> Option<Slot> {
        match &r.kind {
            ReportKind::Probe { at, quantity, field: None, at_part: None, .. } => Some(Slot::Probe(ProbeSpec { at: *at, quantity: *quantity }.key())),
            _ => r.surface_load().map(|l| Slot::Load(l.key())).or_else(|| r.solver_key().map(Slot::Recorded)),
        }
    }

    pub fn key(self) -> u64 {
        match self {
            Slot::Probe(k) | Slot::Load(k) | Slot::Recorded(k) => k,
        }
    }

    /// What `s` has there: NaN when the solver could give no value, None when it was not asked.
    pub fn held(self, s: &Sample) -> Option<f64> {
        let at = |v: &[(u64, f64)]| v.iter().find(|(k, _)| *k == self.key()).map(|(_, v)| *v);
        match self {
            Slot::Probe(_) => at(&s.probes).or_else(|| at(&s.surface_stats)),
            Slot::Load(_) => at(&s.loads).or_else(|| at(&s.surface_stats)),
            Slot::Recorded(_) => at(&s.surface_stats),
        }
    }

    /// Give `s` the value `v` there, unless it has one. The slots of a stored run are those of the
    /// reports it started with: a probe or a load that came later and finds none free goes with the
    /// recorded values.
    pub fn put(self, s: &mut Sample, v: f64) {
        if self.held(s).is_some_and(f64::is_finite) {
            return;
        }
        let slots: &mut [(u64, f64)] = match self {
            Slot::Probe(_) => &mut s.probes,
            Slot::Load(_) => &mut s.loads,
            Slot::Recorded(_) => &mut [],
        };
        match slots.iter_mut().find(|(k, _)| [self.key(), 0].contains(k)) {
            Some(slot) => *slot = (self.key(), v),
            None => s.surface_stats.push((self.key(), v)),
        }
    }
}

/// Where a run's samples keep what the solver gives for each of `reports`: none too for a load on
/// named surfaces past those a sample has room for.
pub fn slots(reports: &ObjectList<Report>) -> Vec<Option<Slot>> {
    let loads = fluidcraft::case::surface_load_specs(reports);
    let has_room = |s: &Slot| !matches!(s, Slot::Load(k) if !loads.iter().any(|l| l.key() == *k));
    normalised(reports).iter().map(|r| Slot::of(r).filter(has_room)).collect()
}

/// Give the values `samples` have under the key `from` the key `to` instead. Whether there were any.
fn rekey(samples: &mut [Sample], from: u64, to: u64) -> bool {
    let mut any = false;
    for (k, _) in samples.iter_mut().flat_map(|s| s.surface_stats.iter_mut()).filter(|(k, _)| *k == from) {
        (*k, any) = (to, true);
    }
    any
}

/// Give the values `samples` have under the key `from` the key `to` too. Whether there were any.
fn share(samples: &mut [Sample], from: u64, to: u64) -> bool {
    let mut any = false;
    for s in samples {
        if let Some(v) = Slot::Recorded(from).held(s) {
            s.surface_stats.push((to, v));
            any = true;
        }
    }
    any
}

/// More probes than this make a run say so: each is read at every sample.
pub const PROBE_SOFT_LIMIT: usize = 64;

/// `reports` with the point probes the sample has no slot for (past [`fluidcraft::case::MAX_PROBES`])
/// and those on point parts read as probes of a field, so the recorder computes them.
pub fn normalised(reports: &ObjectList<Report>) -> ObjectList<Report> {
    let slots = fluidcraft::case::probe_specs(reports);
    ObjectList(
        reports
            .iter()
            .map(|r| match &r.kind {
                ReportKind::Probe { at, quantity, field: None, at_part, .. } if at_part.is_some() || !slots.contains(&fluidcraft::case::ProbeSpec { at: *at, quantity: *quantity }) => {
                    Report { kind: ReportKind::Probe { at: *at, quantity: *quantity, field: Some(quantity.as_field()), at_part: at_part.clone(), field_unit: String::new() }, ..r.clone() }
                }
                _ => r.clone(),
            })
            .collect(),
    )
}

#[derive(Clone, Debug)]
struct Spec {
    key: u64,
    /// The first report that computes it, for notes.
    name: String,
    what: What,
}

/// The surface statistics of a run: what they compute and where, from the case as it ran.
#[derive(Clone)]
pub struct Recorder {
    specs: Vec<Spec>,
    /// (region, boundary, surfaces) of every boundary of the setup.
    boundaries: Vec<(String, String, Vec<String>)>,
    parts: Vec<DerivedPart>,
    meshes: Vec<Geometry>,
    functions: Vec<FieldFunction>,
    /// The fluid's density, kg/m³, where the solution has no density field.
    rho: f64,
    /// The case's regions, by name.
    regions: Vec<String>,
    /// The solids that are meshed, each a zone of its own, with their density, kg/m³.
    solids: Vec<(String, f64)>,
    /// What the values the run's samples have under each report's key are of ([`What::content`]).
    taken: BTreeMap<u64, u64>,
    /// Notes already given, so each is given once.
    said: HashSet<String>,
}

/// Whether `reports` has any report the recorder computes.
pub fn any(reports: &ObjectList<Report>) -> bool {
    normalised(reports).iter().any(|r| r.solver_key().is_some() && !matches!(r.kind, ReportKind::System { .. }))
}

/// The names of the regions of `case`.
fn regions(case: &Case) -> Vec<String> {
    case.setup.regions.iter().map(|r| r.name.clone()).collect()
}

/// The triangles of the derived parts `parts` of `case` that are surfaces from files.
fn meshes(case: &Case, parts: &[DerivedPart]) -> Vec<Geometry> {
    if parts.iter().any(|p| matches!(p.shape, PartShape::Stl { .. })) {
        crate::scenes::part_meshes(case)
    } else {
        vec![]
    }
}

/// The solids of `case` that are meshed, with their density, kg/m³ (a thin wall has no cells).
fn solids(case: &Case) -> Vec<(String, f64)> {
    case.setup.solids.iter().filter(|s| s.part_name().is_some()).map(|s| (s.name.clone(), s.properties.value.density)).collect()
}

/// The zones of the solution `set` that are the region or solid `name` of the case: the one of its
/// name. A case's only region is also all the zones that are no solids, for the solvers that call
/// them something else (the free-surface solver "Fluid", a lattice its grid levels).
fn zones_of<'a>(set: &'a FieldSet, regions: &[String], solids: &[(String, f64)], name: &str) -> Vec<&'a str> {
    let all = || set.zones.iter().map(|z| z.name.as_str());
    let own: Vec<&str> = all().filter(|z| *z == name).collect();
    match own.is_empty() && matches!(regions, [only] if only == name) {
        true => all().filter(|z| !solids.iter().any(|s| s.0 == *z)).collect(),
        false => own,
    }
}

/// The distinct statistics of `reports` (pressure drops with their sides resolved).
fn specs(case: &Case, reports: &ObjectList<Report>) -> Vec<Spec> {
    let mut v: Vec<Spec> = vec![];
    for r in normalised(reports).iter() {
        let Some(key) = r.solver_key() else { continue };
        if v.iter().any(|s| s.key == key) {
            continue;
        }
        let what = match &r.kind {
            ReportKind::Surface { statistic, field, parts, .. } => What::Surface { statistic: *statistic, field: field.clone(), parts: parts.clone() },
            ReportKind::PressureDrop { from, to, pressure, weighting } => {
                let (from, to) = case.pressure_drop_sides(from, to);
                What::Drop { from, to, field: FieldRef::new(pressure.field()), statistic: weighting.statistic() }
            }
            ReportKind::Probe { at, field: Some(field), at_part, .. } => What::Probe { field: field.clone(), at: *at, part: at_part.clone(), by_cell: false },
            ReportKind::Volume { statistic, field, parts, .. } => What::Volume { statistic: *statistic, field: field.clone(), parts: parts.clone() },
            ReportKind::CentreOfPressure { direction, plane, coordinate, .. } => {
                What::Cop { direction: *direction, plane: *plane, coordinate: Report::cop_coordinate(*plane, *coordinate), surfaces: r.surfaces.clone(), part: r.part }
            }
            // forces, moments and their coefficients with a split or a value for each surface
            ReportKind::System { .. } => continue,
            _ => match r.load_kind_any() {
                Some(load) => What::Load { load, surfaces: r.surfaces.clone(), part: r.part },
                None => continue,
            },
        };
        v.push(Spec { key, name: r.name.clone(), what });
    }
    v
}

impl Recorder {
    /// For the reports of `reports` that are computed on boundary faces and derived parts, with
    /// the boundaries, derived parts and field functions of `case`; None when there are none.
    pub fn new(case: &Case, reports: &ObjectList<Report>, rho: f64) -> Option<Recorder> {
        let specs = specs(case, reports);
        if specs.is_empty() {
            return None;
        }
        let boundaries = case.setup.regions.iter().flat_map(|r| r.boundaries.iter().map(move |b| (r.name.clone(), b.name.clone(), b.surfaces.clone()))).collect();
        let (parts, functions) = (crate::scenes::derived_parts(case), crate::scenes::functions(case));
        let taken = specs.iter().map(|s| (s.key, s.what.content(&parts, &functions))).collect();
        Some(Recorder { specs, boundaries, meshes: meshes(case, &parts), parts, functions, rho, regions: regions(case), solids: solids(case), taken, said: HashSet::new() })
    }

    /// For a run of `case` read back from its folder, whose values are of what `taken` has
    /// ([`read_into`]).
    pub fn stored(case: &Case, taken: BTreeMap<u64, u64>) -> Recorder {
        let boundaries = case.setup.regions.iter().flat_map(|r| r.boundaries.iter().map(move |b| (r.name.clone(), b.name.clone(), b.surfaces.clone()))).collect();
        let (parts, functions) = (crate::scenes::derived_parts(case), crate::scenes::functions(case));
        Recorder {
            specs: vec![],
            boundaries,
            meshes: meshes(case, &parts),
            parts,
            functions,
            rho: f64::NAN,
            regions: regions(case),
            solids: solids(case),
            taken,
            said: HashSet::new(),
        }
    }

    /// The recorder of a run (`now`, None while the run has no such reports) after its reports
    /// changed to `reports`, on `case`: the one the run started with, and the derived parts and
    /// field functions of now ([`crate::run::ReportsOn`]). The values that the run's `samples` have
    /// of a derived part from before it was moved, or of a field function from before it was
    /// changed, are put aside, and are back when it is put back. Whether any sample has changed.
    pub fn follow(now: &mut Option<Recorder>, case: &Case, reports: &ObjectList<Report>, rho: f64, samples: &mut [Sample]) -> bool {
        match now {
            Some(r) => r.take(case, reports, samples),
            None => {
                *now = Recorder::new(case, reports, rho);
                false
            }
        }
    }

    /// Read the values in `samples` as `reports` ask for them now, on the derived parts and field
    /// functions that `case` has now ([`Recorder::follow`]).
    pub fn take(&mut self, case: &Case, reports: &ObjectList<Report>, samples: &mut [Sample]) -> bool {
        let parts = crate::scenes::derived_parts(case);
        if parts != self.parts {
            self.meshes = meshes(case, &parts);
            self.parts = parts;
        }
        self.functions = crate::scenes::functions(case);
        self.specs = specs(case, reports);
        let mut changed = false;
        for s in &self.specs {
            let of = s.what.content(&self.parts, &self.functions);
            let was = self.taken.insert(s.key, of);
            if was == Some(of) {
                continue;
            }
            // values of something else wait under what they are of, which is no report's key
            if let Some(was) = was {
                changed |= rekey(samples, s.key, was);
            }
            // values of just this: those put aside, or another report's (a part that got a new name)
            let same = self.taken.iter().find(|(k, x)| **x == of && **k != s.key).map(|(k, _)| *k);
            changed |= rekey(samples, of, s.key) || same.is_some_and(|k| share(samples, k, s.key));
        }
        changed
    }

    /// What `reports` ask for that a stored run has no value of at its last sample `last`, and what
    /// it saved can give: the fields of its cells, and those on its boundaries when it has the file
    /// `boundaries` of them; none when there is nothing.
    pub fn lacking(&self, reports: &ObjectList<Report>, last: &Sample, boundaries: Option<&PathBuf>) -> Option<Lacking> {
        let mut of: Vec<(Slot, Spec)> = vec![];
        for r in normalised(reports).iter() {
            let Some(slot) = Slot::of(r).filter(|s| s.held(last).is_none() && !of.iter().any(|x| x.0 == *s)) else { continue };
            let what = match &r.kind {
                ReportKind::Probe { at, quantity, field: None, .. } => Some(What::Probe { field: quantity.as_field(), at: *at, part: None, by_cell: true }),
                _ => match r.surface_load() {
                    Some(l) => Some(What::Load { load: l.load, surfaces: l.surfaces, part: ForcePart::Total }),
                    None => self.specs.iter().find(|s| s.key == slot.key()).map(|s| s.what.clone()),
                },
            };
            if let Some(what) = what.filter(|w| boundaries.is_some() || w.is_in_cells(&self.parts)) {
                of.push((slot, Spec { key: slot.key(), name: r.name.clone(), what }));
            }
        }
        (!of.is_empty()).then(|| Lacking { rec: self.clone(), of, boundaries: boundaries.cloned() })
    }

    /// Whether there is nothing to compute.
    pub fn is_empty(&self) -> bool {
        self.specs.is_empty()
    }

    /// Whether the run has to give the solver's loads on its surfaces at every sample.
    pub fn needs_loads(&self) -> bool {
        self.specs.iter().any(|s| matches!(s.what, What::Load { .. } | What::Cop { .. }))
    }

    /// The value of every report of the run now, by [`Report::solver_key`], and notes on what
    /// could not be found (each once). `loads` are the solver's forces on its wall surfaces.
    pub fn sample(&mut self, src: &dyn FieldSource, snaps: &mut Snapshots, time: f64, step: u64, loads: &[SurfaceLoad]) -> (Vec<(u64, f64)>, Vec<String>) {
        let need = self.specs.iter().any(|s| self.needs_set(src, s));
        let set = need.then(|| snaps.take(src, time, step));
        let (values, mut notes) = self.values(&self.specs, src, set.as_ref(), loads);
        let probes = self.specs.iter().filter(|s| matches!(s.what, What::Probe { .. })).count();
        if probes > PROBE_SOFT_LIMIT {
            notes.push(format!("this run reads {probes} probes at every sample, which slows it: a line probe or a sample grid (derived parts) reads many points at a time, and a report's sampling interval can be longer"));
        }
        (values, self.fresh(notes))
    }

    /// The values of the reports that are not among `known`, those a run has at its last sample,
    /// from the solution it ended with: `src`, and its fields `set`. Notes and `loads` as
    /// [`Recorder::sample`] has them.
    pub fn complete(&mut self, known: &[(u64, f64)], src: &dyn FieldSource, set: &FieldSet, loads: &[SurfaceLoad]) -> (Vec<(u64, f64)>, Vec<String>) {
        let new: Vec<Spec> = self.specs.iter().filter(|s| !known.iter().any(|(k, _)| *k == s.key)).cloned().collect();
        let (values, notes) = self.values(&new, src, Some(set), loads);
        (values, self.fresh(notes))
    }

    /// Those of `notes` that were not given yet.
    fn fresh(&mut self, notes: Vec<String>) -> Vec<String> {
        notes.into_iter().filter(|n| self.said.insert(n.clone())).collect()
    }

    /// Whether `s` needs the solution as a field set: a derived part, a probe or volume
    /// statistic, or a field the solver does not give.
    fn needs_set(&self, src: &dyn FieldSource, s: &Spec) -> bool {
        if matches!(s.what, What::Probe { .. } | What::Volume { .. }) {
            return true;
        }
        let solver_field = |n: &str| src.names(0).iter().any(|f| f.name == n) || src.boundary_names(0).iter().any(|f| f.name == n);
        let on_faces = |f: &FieldRef| solver_field(&f.name) || (f.name == "Total pressure" && solver_field("Pressure") && solver_field("Velocity"));
        s.what.on().into_iter().any(|p| self.parts.iter().any(|d| d.name == *p)) || s.what.field().is_some_and(|f| !on_faces(f))
    }

    /// The value of each of `specs`, and a note for each that has none.
    fn values(&self, specs: &[Spec], src: &dyn FieldSource, set: Option<&FieldSet>, loads: &[SurfaceLoad]) -> (Vec<(u64, f64)>, Vec<String>) {
        let ev = set.map(|s| Evaluator::new(s, &self.functions));
        let sol = Solution { src, set, ev: ev.as_ref(), rho: self.rho, rec: self };
        // one sampler for each field the probes read
        let mut samplers: Vec<(FieldRef, Result<fluidcraft_post::interp::Sampler<1>, String>)> = vec![];
        if let (Some(set), Some(ev)) = (set, ev.as_ref()) {
            for f in specs.iter().filter_map(|s| if let What::Probe { field, .. } = &s.what { Some(field) } else { None }) {
                if !samplers.iter().any(|(g, _)| g == f) {
                    samplers.push((f.clone(), fluidcraft_post::interp::Sampler::scalar(set, ev as &dyn Values, f)));
                }
            }
        }
        let mut notes = vec![];
        let values = specs
            .iter()
            .map(|s| {
                let v = match &s.what {
                    What::Surface { statistic, field, parts } => sol.faces(parts, statistic.uses_field().then_some(field), statistic.uses_flux()).map(|f| statistic.of(&f)),
                    What::Drop { from, to, field, statistic } => {
                        let side = |p: &[String]| sol.faces(p, Some(field), *statistic == SurfaceStat::MassFlowAverage).map(|f| statistic.of(&f));
                        side(from).and_then(|a| side(to).map(|b| a - b))
                    }
                    What::Probe { field, at, part, by_cell } => self.probe(&samplers, field, *at, part.as_deref(), *by_cell),
                    What::Volume { statistic, field, parts } => self.volume(set, ev.as_ref(), *statistic, field, parts),
                    What::Load { load, surfaces, part } => load_of(loads, surfaces, *part).map(|(f, m)| SurfaceLoadSpec { surfaces: vec![], load: *load }.of_total(f, m)),
                    What::Cop { direction, plane, coordinate, surfaces, part } => {
                        load_of(loads, surfaces, *part).map(|(f, m)| fluidcraft::reports::centre_of_pressure(f, m, *direction, *plane, *coordinate))
                    }
                };
                match v {
                    Ok(v) => (s.key, v),
                    Err(e) => {
                        notes.push(format!("report \"{}\" has no value: {e}", s.name));
                        (s.key, f64::NAN)
                    }
                }
            })
            .collect();
        (values, notes)
    }

    /// A field at a point, or where the point part is.
    fn probe(
        &self,
        samplers: &[(FieldRef, Result<fluidcraft_post::interp::Sampler<1>, String>)],
        field: &FieldRef,
        at: [f64; 3],
        part: Option<&str>,
        by_cell: bool,
    ) -> Result<f64, String> {
        let p = match part {
            Some(n) => match self.parts.iter().find(|d| d.name == n).map(|d| &d.shape) {
                Some(PartShape::Point { at }) => *at,
                Some(_) => return Err(format!("derived part \"{n}\" is not a point probe")),
                None => return Err(format!("there is no derived part \"{n}\" (a point probe)")),
            },
            None => at,
        };
        match samplers.iter().find(|(f, _)| f == field).map(|(_, s)| s) {
            // the nearest centre is looked for among all the cells, so only for the points that ask for it
            Some(Ok(s)) => Ok(by_cell.then(|| s.nearest(p)).flatten().or_else(|| s.at(p)).map_or(f64::NAN, |v| v[0])),
            Some(Err(e)) => Err(e.clone()),
            None => Err("the solution's fields are not available".into()),
        }
    }

    /// A statistic of `field` over the cells of regions and derived parts `parts`.
    fn volume(&self, set: Option<&FieldSet>, ev: Option<&Evaluator>, statistic: VolumeStat, field: &FieldRef, parts: &[String]) -> Result<f64, String> {
        let (Some(set), Some(ev)) = (set, ev) else { return Err("it needs the solution's fields".into()) };
        if parts.is_empty() {
            return Err("it is taken on no region or derived part".into());
        }
        let mut regions: Vec<&str> = vec![];
        let mut derived: Vec<&DerivedPart> = vec![];
        for p in parts {
            let zones = zones_of(set, &self.regions, &self.solids, p);
            if !zones.is_empty() {
                regions.extend(zones);
            } else if let Some(d) = self.parts.iter().find(|d| d.name == *p) {
                if !fluidcraft_post::volume::selects_cells(&d.shape) {
                    return Err(format!("derived part \"{p}\" is a {}, which holds no cells: a box, sphere, cylinder or threshold does", d.shape.label().to_lowercase()));
                }
                derived.push(d);
            } else {
                let zones: Vec<&str> = set.zones.iter().map(|z| z.name.as_str()).collect();
                return Err(format!("no region, solid or derived part is called \"{p}\" (the solution has {})", zones.join(", ")));
            }
        }
        // a solid has a density of its own, which the solution does not give
        let rho = |zone: &str| self.solids.iter().find(|s| s.0 == zone).map_or(self.rho, |s| s.1);
        let cells = fluidcraft_post::volume::cells(set, ev as &dyn Values, &regions, &derived, statistic.uses_field().then_some(field), &rho)?;
        if cells.is_empty() {
            return Err("its parts hold no cells".into());
        }
        Ok(statistic.of(&cells))
    }
}

/// What the reports of a case ask for and a stored run of it has no value of ([`Recorder::lacking`]).
pub struct Lacking {
    rec: Recorder,
    of: Vec<(Slot, Spec)>,
    /// The file with what the flow had on its boundaries when the run ended.
    boundaries: Option<PathBuf>,
}

impl Lacking {
    /// The values, from the fields the run saved with its last sample: NaN where they have none (a
    /// point outside the mesh, a boundary when the file of what was there cannot be read).
    pub fn from(mut self, saved: &FieldSet) -> Vec<(Slot, f64)> {
        self.rec.rho = saved.reference.density;
        let in_cells: Vec<bool> = self.of.iter().map(|(_, s)| s.what.is_in_cells(&self.rec.parts)).collect();
        let faces = saved.zones.first().map_or(0, |z| match &z.mesh {
            ZoneMesh::Poly(m) => m.n_faces() - m.n_internal_faces(),
            ZoneMesh::Lattice { .. } => 0,
        });
        let file = self.boundaries.filter(|_| in_cells.contains(&false));
        let on = file.and_then(|f| BoundaryValues::read(&f).ok()).filter(|on| on.fits(faces));
        let kept = on.is_some();
        let flow = Ended { cells: crate::particles::SetSource(saved), on: on.unwrap_or_default() };
        let (slots, specs): (Vec<Slot>, Vec<Spec>) = self.of.into_iter().unzip();
        let (values, _) = self.rec.values(&specs, &flow, Some(saved), &flow.on.loads);
        slots.into_iter().zip(values).zip(in_cells).map(|((slot, (_, v)), in_cells)| (slot, if kept || in_cells { v } else { f64::NAN })).collect()
    }

    /// What each of the values is of, in the order [`Lacking::from`] gives them: where it is kept, and a key for all that it is
    /// worked out with.
    pub fn wanted(&self) -> Vec<(Slot, u64)> {
        self.of.iter().map(|(slot, s)| (*slot, s.what.content(&self.rec.parts, &self.rec.functions))).collect()
    }

    /// Whether the value kept at `slot` is one of them.
    pub fn has(&self, slot: Slot) -> bool {
        self.of.iter().any(|x| x.0 == slot)
    }
}

/// The flow a stored run ended with, read as a solver's fields: those of its cells, and what it kept
/// of its boundaries.
struct Ended<'a> {
    cells: crate::particles::SetSource<'a>,
    on: BoundaryValues,
}

impl FieldSource for Ended<'_> {
    fn zones(&self) -> Vec<ZoneInfo> {
        self.cells.zones()
    }
    fn names(&self, zone: usize) -> Vec<FieldInfo> {
        self.cells.names(zone)
    }
    fn cell_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        self.cells.cell_values(zone, name)
    }
    fn cell_mask(&self, zone: usize) -> Cow<'_, [CellType]> {
        self.cells.cell_mask(zone)
    }
    fn mesh_view(&self, zone: usize) -> MeshView<'_> {
        self.cells.mesh_view(zone)
    }
    fn boundary_names(&self, zone: usize) -> Vec<FieldInfo> {
        self.on.fields.iter().filter(|_| zone == 0).map(|(i, _)| i.clone()).collect()
    }
    fn boundary_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        self.on.fields.iter().find(|(i, _)| zone == 0 && i.name == name).map(|(_, v)| Cow::Borrowed(v.as_slice()))
    }
}

/// The force (N) and its moment about the origin (N m) of the loads on the surfaces `patterns`
/// match (the whole part when none: its walls, and the tunnel's own no-slip sides such as a moving
/// road only when the case has no other, as the solver's total takes them), as `part` takes them.
fn load_of(loads: &[SurfaceLoad], patterns: &[String], part: ForcePart) -> Result<([f64; 3], [f64; 3]), String> {
    if loads.is_empty() {
        return Err("this solver gives no forces on the surfaces of the part".into());
    }
    let part_has_walls = loads.iter().any(|l| !l.surface.starts_with("domain/"));
    let picked: Vec<&SurfaceLoad> = loads
        .iter()
        .filter(|l| if patterns.is_empty() { !part_has_walls || !l.surface.starts_with("domain/") } else { patterns.iter().any(|p| fluidcraft::case::surface_matches(p, &l.surface)) })
        .collect();
    if picked.is_empty() {
        let walls: Vec<&str> = loads.iter().take(8).map(|l| l.surface.as_str()).collect();
        return Err(format!("no wall surface matches {} (the walls are {})", patterns.join(", "), walls.join(", ")));
    }
    if part != ForcePart::Total && picked.iter().any(|l| !l.split) {
        return Err("this solver does not split the force into pressure and shear".into());
    }
    let (mut f, mut m) = ([0.0; 3], [0.0; 3]);
    for l in picked {
        for a in 0..3 {
            match part {
                ForcePart::Total => {
                    f[a] += l.force[a];
                    m[a] += l.moment[a];
                }
                ForcePart::Pressure => {
                    f[a] += l.pressure_force[a];
                    m[a] += l.pressure_moment[a];
                }
                ForcePart::Shear => {
                    f[a] += l.force[a] - l.pressure_force[a];
                    m[a] += l.moment[a] - l.pressure_moment[a];
                }
            }
        }
    }
    Ok((f, m))
}

/// The value of every Surface statistic and Pressure drop report of `case` from saved fields
/// `set` (a post file or the live snapshot), by report name, with notes on what could not be
/// computed. Values on boundaries come from the cells next to them: saved fields keep no values
/// on faces.
pub fn compute(case: &Case, set: &FieldSet) -> (Vec<(String, f64)>, Vec<String>) {
    let rho = set.reference.density;
    let reports = case.with_breakdowns(&case.reports);
    let Some(rec) = Recorder::new(case, &reports, rho) else { return (vec![], vec![]) };
    let src = crate::particles::SetSource(set);
    let (values, notes) = rec.values(&rec.specs, &src, Some(set), &[]);
    let named = normalised(&reports).iter().filter_map(|r| r.solver_key().and_then(|k| values.iter().find(|(x, _)| *x == k)).map(|(_, v)| (r.name.clone(), *v))).collect();
    (named, notes)
}

/// The (value, weight) pairs a histogram bins, and notes.
pub type HistogramValues = (Vec<(f64, f64)>, Vec<String>);

/// The (value, weight) pairs a histogram bins ([`fluidcraft::reports::Histogram`]) from the
/// fields `set`, and notes: the cells of regions and cell-selecting derived parts (each weighted by
/// 1 or its volume), or the faces of boundaries, mesh surfaces and derived surfaces (by 1, their
/// area or the mass flow through them; the values of the cells next to them where the solver gave
/// none on the face). No part: the cells of every region.
pub fn histogram_values(case: &Case, set: &FieldSet, h: &fluidcraft::reports::Histogram) -> Result<HistogramValues, String> {
    use fluidcraft::reports::HistogramWeighting as W;
    let rho = set.reference.density;
    let functions = crate::scenes::functions(case);
    let ev = Evaluator::new(set, &functions);
    let parts = crate::scenes::derived_parts(case);
    let (regions, solids) = (regions(case), solids(case));
    let zones = |p: &str| zones_of(set, &regions, &solids, p);
    // regions, solids and cell-selecting derived parts take cells; anything else is a surface
    let cell_part = |p: &String| !zones(p).is_empty() || parts.iter().any(|d| d.name == *p && fluidcraft_post::volume::selects_cells(&d.shape));
    if h.parts.iter().all(cell_part) {
        if matches!(h.weighting, W::Area | W::MassFlow) {
            return Err(format!("the {} of a histogram is taken on boundaries and surfaces: pick some, or weight by count or volume", h.weighting.label().to_lowercase()));
        }
        let regions: Vec<&str> = if h.parts.is_empty() { set.zones.iter().map(|z| z.name.as_str()).collect() } else { h.parts.iter().flat_map(|p| zones(p)).collect() };
        let derived: Vec<&DerivedPart> = h.parts.iter().filter_map(|p| parts.iter().find(|d| d.name == *p && zones(p).is_empty())).collect();
        let cells = fluidcraft_post::volume::cells(set, &ev as &dyn Values, &regions, &derived, Some(&h.field), &|_| rho)?;
        let weight = |v: f64| if h.weighting == W::Volume { v } else { 1.0 };
        return Ok((cells.into_iter().map(|(v, _, x)| (x, weight(v))).collect(), vec![]));
    }
    if h.weighting == W::Volume {
        return Err("the volume of a histogram is taken on regions and derived parts that hold cells: weight by count, area or mass flow on boundaries and surfaces".into());
    }
    let rec = Recorder {
        specs: vec![],
        boundaries: case.setup.regions.iter().flat_map(|r| r.boundaries.iter().map(move |b| (r.name.clone(), b.name.clone(), b.surfaces.clone()))).collect(),
        parts: parts.clone(),
        meshes: meshes(case, &parts),
        functions: functions.clone(),
        rho,
        taken: BTreeMap::new(),
        regions: vec![],
        solids: vec![],
        said: HashSet::new(),
    };
    let src = crate::particles::SetSource(set);
    let sol = Solution { src: &src, set: Some(set), ev: Some(&ev), rho, rec: &rec };
    let faces = sol.faces(&h.parts, Some(&h.field), h.weighting == W::MassFlow)?;
    let weight = |f: &FaceSample| match h.weighting {
        W::Count => 1.0,
        W::Area => f.area,
        _ => f.mass_flux.abs(),
    };
    Ok((faces.iter().map(|f| (f.value, weight(f))).collect(), vec![]))
}

/// The values of the system reports of `reports` ([`ReportKind::System`]), by
/// [`Report::solver_key`], from what the run reads about itself: `read` gives each quantity.
pub fn system_values(reports: &ObjectList<Report>, read: impl Fn(fluidcraft::reports::SystemQuantity) -> f64) -> Vec<(u64, f64)> {
    let mut v: Vec<(u64, f64)> = vec![];
    for r in reports.iter() {
        if let (ReportKind::System { quantity }, Some(k)) = (&r.kind, r.solver_key()) {
            if !v.iter().any(|(x, _)| *x == k) {
                v.push((k, read(*quantity)));
            }
        }
    }
    v
}

/// One solution, as the statistics read it.
struct Solution<'a> {
    src: &'a dyn FieldSource,
    set: Option<&'a FieldSet>,
    ev: Option<&'a Evaluator<'a>>,
    rho: f64,
    rec: &'a Recorder,
}

impl Solution<'_> {
    /// The faces of `parts` (each face once), with the value of `field` when given and the flow
    /// through them when `flux` is set.
    fn faces(&self, parts: &[String], field: Option<&FieldRef>, flux: bool) -> Result<Vec<FaceSample>, String> {
        if parts.is_empty() {
            return Err("it is taken on no part".into());
        }
        let mut out = vec![];
        let mut boundary_faces: Vec<usize> = vec![];
        for p in parts {
            if let Some(d) = self.rec.parts.iter().find(|d| d.name == *p) {
                out.extend(self.part_faces(d, field, flux)?);
                continue;
            }
            let faces = self.boundary_faces(p)?;
            if faces.is_empty() {
                return Err(format!("no boundary, derived part or mesh surface is called \"{p}\""));
            }
            boundary_faces.extend(faces);
        }
        boundary_faces.sort_unstable();
        boundary_faces.dedup();
        if !boundary_faces.is_empty() {
            out.extend(self.on_boundary(&boundary_faces, field, flux)?);
        }
        Ok(out)
    }

    /// The mesh faces (zone 0) of a boundary, by its name or as `<region>/<boundary>`, or of the
    /// mesh surfaces `name` matches.
    fn boundary_faces(&self, name: &str) -> Result<Vec<usize>, String> {
        let MeshView::Poly { mesh, .. } = self.src.mesh_view(0) else {
            return Err("it needs the finite-volume solver: the lattice has no boundary faces".into());
        };
        let bound: Vec<&(String, String, Vec<String>)> = self.rec.boundaries.iter().filter(|(r, b, _)| b == name || format!("{r}/{b}") == name).collect();
        let picked = mesh.patches().iter().filter(|p| {
            if bound.is_empty() {
                fluidcraft::case::surface_matches(name, &p.name)
            } else {
                bound.iter().any(|(_, b, s)| p.name == *b || s.contains(&p.name))
            }
        });
        Ok(picked.flat_map(|p| p.faces()).collect())
    }

    /// The solver's values of field `name` on boundary faces, when it gives them.
    fn face_field(&self, name: &str) -> Option<Vec<f64>> {
        self.src.boundary_names(0).iter().any(|f| f.name == name).then(|| self.src.boundary_values(0, name).map(|v| v.into_owned())).flatten()
    }

    /// One number per cell of zone 0 of `field`.
    fn cells(&self, field: &FieldRef) -> Result<Vec<f64>, String> {
        if let Some(info) = self.src.names(0).into_iter().find(|f| f.name == field.name) {
            let v = self.src.cell_values(0, &field.name).ok_or_else(|| format!("the solution has no values of \"{}\"", field.name))?;
            let kind = FieldKind::of_components(info.components).ok_or_else(|| format!("\"{}\" has {} components", field.name, info.components))?;
            let n = info.components.max(1);
            return v.chunks_exact(n).map(|c| fluidcraft_post::data::component_of(c, kind, field.component).ok_or_else(|| format!("\"{}\" has no component {:?}", field.name, field.component))).collect();
        }
        match self.ev {
            Some(ev) => ev.scalar(0, field),
            None => Err(format!("the solution has no field \"{}\"", field.name)),
        }
    }

    /// The faces `faces` of zone 0's mesh.
    fn on_boundary(&self, faces: &[usize], field: Option<&FieldRef>, flux: bool) -> Result<Vec<FaceSample>, String> {
        let MeshView::Poly { mesh, .. } = self.src.mesh_view(0) else {
            return Err("it needs the finite-volume solver: the lattice has no boundary faces".into());
        };
        let (ni, own, sf) = (mesh.n_internal_faces(), mesh.owner(), mesh.face_areas());
        let density = self.src.names(0).iter().any(|f| f.name == "Density").then(|| self.cells(&FieldRef::new("Density")).ok()).flatten();
        let rho = |c: usize| density.as_ref().map_or(self.rho, |d| d[c]);
        // the velocity on the faces: the solver's, else the cells'
        let u_faces = self.face_field("Velocity");
        let p_faces = self.face_field("Pressure");
        let need_u = flux || field.is_some_and(|f| f.name == "Total pressure" || f.name == "Velocity");
        let u_cells = if need_u && u_faces.is_none() { self.cells(&FieldRef::component("Velocity", Component::X)).ok().zip(self.cells(&FieldRef::component("Velocity", Component::Y)).ok()).zip(self.cells(&FieldRef::component("Velocity", Component::Z)).ok()) } else { None };
        let velocity = |f: usize| -> Option<[f64; 3]> {
            let b = f - ni;
            if let Some(u) = u_faces.as_ref().map(|u| [u[3 * b], u[3 * b + 1], u[3 * b + 2]]).filter(|u| u.iter().all(|x| x.is_finite())) {
                return Some(u);
            }
            u_cells.as_ref().map(|((x, y), z)| [x[own[f]], y[own[f]], z[own[f]]])
        };
        let mass = if flux { self.face_field("Mass flux") } else { None };
        // the field: the solver's own value on the face where it gives one, else the cell's
        enum Source {
            None,
            Faces(Vec<f64>, usize),
            Total,
            Cells(Vec<f64>),
        }
        let source = match field {
            None => Source::None,
            Some(f) => {
                let on_faces = self.src.boundary_names(0).into_iter().find(|i| i.name == f.name).and_then(|i| self.face_field(&f.name).map(|v| (v, i.components.max(1))));
                match on_faces {
                    Some((v, n)) if f.component == Component::Magnitude || n == 3 => Source::Faces(v, n),
                    _ if f.name == "Total pressure" && p_faces.is_some() && (u_faces.is_some() || u_cells.is_some()) => Source::Total,
                    _ => Source::Cells(self.cells(f)?),
                }
            }
        };
        let cell_fallback = match (&source, field) {
            (Source::Faces(..) | Source::Total, Some(f)) => self.cells(f).ok(),
            _ => None,
        };
        let mut out = Vec::with_capacity(faces.len());
        for &f in faces {
            let (s, c, b) = (sf[f], own[f], f - ni);
            let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            let u = if flux || matches!(source, Source::Total) { velocity(f) } else { None };
            let q = u.map_or(f64::NAN, |u| u[0] * s[0] + u[1] * s[1] + u[2] * s[2]);
            let m = mass.as_ref().map(|m| m[b]).filter(|m| m.is_finite()).unwrap_or(rho(c) * q);
            let value = match &source {
                Source::None => f64::NAN,
                Source::Faces(v, n) => {
                    let x = if *n == 1 { v[b] } else { fluidcraft_post::data::component_of(&v[n * b..n * b + n], FieldKind::of_components(*n).unwrap_or(FieldKind::Scalar), field.map_or(Component::Magnitude, |f| f.component)).unwrap_or(f64::NAN) };
                    if x.is_finite() {
                        x
                    } else {
                        cell_fallback.as_ref().map_or(f64::NAN, |v| v[c])
                    }
                }
                Source::Total => {
                    let p = p_faces.as_ref().map_or(f64::NAN, |p| p[b]);
                    match u {
                        Some(u) if p.is_finite() => p + 0.5 * rho(c) * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]),
                        _ => cell_fallback.as_ref().map_or(f64::NAN, |v| v[c]),
                    }
                }
                Source::Cells(v) => v[c],
            };
            out.push(FaceSample { area, value, mass_flux: m, volume_flux: q });
        }
        Ok(out)
    }

    /// The triangles of derived part `d`, each with the mean of its corners.
    fn part_faces(&self, d: &DerivedPart, field: Option<&FieldRef>, flux: bool) -> Result<Vec<FaceSample>, String> {
        let (Some(set), Some(ev)) = (self.set, self.ev) else { return Err(format!("derived part \"{}\" needs the solution's fields", d.name)) };
        if !d.shape.is_surface() {
            return Err(format!("derived part \"{}\" is a {}, not a surface", d.name, d.shape.label().to_lowercase()));
        }
        let parts = Parts { defs: &self.rec.parts, meshes: &self.rec.meshes };
        let built = |f: &FieldRef| -> Result<fluidcraft_post::geom::Valued<fluidcraft_post::TriSurface>, String> {
            match part_values(set, ev as &dyn Values, &[], Parts { defs: parts.defs, meshes: parts.meshes }, &d.name, f)? {
                (Built::Surface(t, _), _) => Ok(t),
                _ => Err(format!("derived part \"{}\" is not a surface", d.name)),
            }
        };
        let base = built(field.unwrap_or(&FieldRef::new("Velocity")))?;
        let comps = if flux { Some([Component::X, Component::Y, Component::Z].map(|c| built(&FieldRef::component("Velocity", c)).map(|t| t.values))) } else { None };
        let comps = match comps {
            Some([Ok(x), Ok(y), Ok(z)]) => Some([x, y, z]),
            Some(_) => return Err(format!("the flow through derived part \"{}\" needs the velocity", d.name)),
            None => None,
        };
        let density = if flux && ev.info("Density").is_some() { built(&FieldRef::new("Density")).ok().map(|t| t.values) } else { None };
        let pos = |i: u32| base.prim.positions[i as usize].map(|x| x as f64);
        // which way the flow through it counts
        let towards: Box<dyn Fn([f64; 3]) -> Option<[f64; 3]>> = match &d.shape {
            PartShape::Plane { normal, .. } => {
                let n = *normal;
                Box::new(move |_| Some(n))
            }
            PartShape::Grid { u, v, .. } => {
                let n = fluidcraft_post::geom::cross(*u, *v);
                Box::new(move |_| Some(n))
            }
            PartShape::Sphere { centre, .. } => {
                let c = *centre;
                Box::new(move |x| Some(fluidcraft_post::geom::sub(x, c)))
            }
            PartShape::Cuboid { min, max } => {
                let c = [0, 1, 2].map(|k| 0.5 * (min[k] + max[k]));
                Box::new(move |x| Some(fluidcraft_post::geom::sub(x, c)))
            }
            PartShape::TurnedBox { centre, .. } => {
                let c = *centre;
                Box::new(move |x| Some(fluidcraft_post::geom::sub(x, c)))
            }
            PartShape::Cylinder { from, to, .. } => {
                let (a, b) = (*from, *to);
                Box::new(move |x| {
                    // out of the axis
                    let ax = fluidcraft_post::geom::sub(b, a);
                    let l2 = fluidcraft_post::geom::dot(ax, ax).max(1e-300);
                    let t = (fluidcraft_post::geom::dot(fluidcraft_post::geom::sub(x, a), ax) / l2).clamp(0.0, 1.0);
                    let p = [0, 1, 2].map(|k| a[k] + t * ax[k]);
                    Some(fluidcraft_post::geom::sub(x, p))
                })
            }
            _ => Box::new(|_| None),
        };
        let mut out = vec![];
        for tri in base.prim.indices.as_chunks::<3>().0 {
            let (a, b, c) = (pos(tri[0]), pos(tri[1]), pos(tri[2]));
            let mut n = fluidcraft_post::geom::cross(fluidcraft_post::geom::sub(b, a), fluidcraft_post::geom::sub(c, a));
            let twice = fluidcraft_post::geom::norm(n);
            if twice.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                continue;
            }
            let centre = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0);
            if towards(centre).is_some_and(|t| fluidcraft_post::geom::dot(t, n) < 0.0) {
                n = n.map(|x| -x);
            }
            let area = 0.5 * twice;
            let mean = |v: &[f64]| tri.iter().map(|i| v.get(*i as usize).copied().unwrap_or(f64::NAN)).sum::<f64>() / 3.0;
            let value = if field.is_some() { mean(&base.values) } else { f64::NAN };
            let (q, m) = match &comps {
                Some([x, y, z]) => {
                    let u = [mean(x), mean(y), mean(z)];
                    let q = 0.5 * (u[0] * n[0] + u[1] * n[1] + u[2] * n[2]);
                    let rho = density.as_ref().map_or(self.rho, |r| mean(r));
                    (q, rho * q)
                }
                None => (f64::NAN, f64::NAN),
            };
            out.push(FaceSample { area, value, mass_flux: m, volume_flux: q });
        }
        if out.is_empty() {
            return Err(format!("derived part \"{}\" cuts no cells of the mesh", d.name));
        }
        Ok(out)
    }
}

/// The field unit a Surface statistic report of `case` keeps, as the case's fields give it:
/// from a run's fields when there are any, else the fields a run will give, the derived fields
/// and the field functions ("" when not known).
pub fn field_unit(case: &Case, field: &str, set: Option<&FieldSet>) -> String {
    if let Some(i) = crate::scenes::catalog(case, set).into_iter().find(|i| i.name == field) {
        return i.unit;
    }
    fluidcraft::reports::known_unit(field).unwrap_or_default().to_string()
}

/// A Surface statistic, Pressure drop, probe or volume report as the case keeps it: its field's
/// unit filled in. Refused, with the reason: a part list that is not a list of names, a field
/// the case does not know.
pub fn complete(case: &Case, r: &mut Report, set: Option<&FieldSet>) -> Result<(), String> {
    let name = r.name.clone();
    let check = |field: &FieldRef| -> Result<String, String> {
        let known = crate::scenes::catalog(case, set);
        if !known.iter().any(|i| i.name == field.name) && fluidcraft::reports::known_unit(&field.name).is_none() {
            let names: Vec<&str> = known.iter().map(|i| i.name.as_str()).collect();
            let hint = fluidcraft_post::expr::suggest(&field.name, &names).map(|s| format!("; did you mean \"{s}\"?")).unwrap_or_default();
            return Err(format!("report \"{name}\": the case has no field \"{}\"{hint}", field.name));
        }
        Ok(field_unit(case, &field.name, set))
    };
    match &mut r.kind {
        ReportKind::Surface { statistic, field, parts, field_unit: unit } => {
            if parts.iter().any(|p| p.trim().is_empty()) {
                return Err(format!("report \"{name}\": a part's name is empty"));
            }
            if statistic.uses_field() {
                check(field)?;
            }
            *unit = field_unit(case, &field.name, set);
        }
        ReportKind::Volume { statistic, field, parts, field_unit: unit } => {
            if parts.is_empty() || parts.iter().any(|p| p.trim().is_empty()) {
                return Err(format!("report \"{name}\": give the regions or derived parts it is taken on (\"parts\")"));
            }
            if statistic.uses_field() {
                check(field)?;
            }
            *unit = field_unit(case, &field.name, set);
        }
        ReportKind::Probe { field, quantity, at_part, field_unit: unit, .. } => {
            if let Some(p) = at_part.as_deref() {
                match case.derived_parts.by_name(p) {
                    Some(d) if matches!(d.shape, PartShape::Point { .. }) => {}
                    Some(_) => return Err(format!("report \"{name}\": derived part \"{p}\" is not a point probe")),
                    None => return Err(format!("report \"{name}\": the case has no derived part \"{p}\" (a point probe)")),
                }
                field.get_or_insert_with(|| quantity.as_field());
            }
            if let Some(f) = field.as_ref() {
                *unit = check(f)?;
            }
        }
        _ => {}
    }
    Ok(())
}

/// The point probes and the loads on named surfaces that a run's `samples.csv` has columns for:
/// those it started with.
pub type Started = (Vec<ProbeSpec>, Vec<SurfaceLoadSpec>);

/// Sample `s` as a line of `samples.csv`, whose columns for probes and loads are `started`: `courant` for a finite-volume run in
/// time, which has the flow's Courant number too.
pub fn line_of(s: &Sample, started: &Started, courant: bool) -> Vec<f64> {
    let mut v = vec![s.force[0], s.force[1], s.force[2], s.cd, s.moment[0], s.moment[1], s.moment[2]];
    v.extend(started.0.iter().map(|p| s.probe(p.key())));
    v.extend(started.1.iter().map(|l| s.load(l.key())));
    if courant {
        v.extend(s.courant);
    }
    v
}

/// The columns of `reports.csv` for `reports`: one per distinct value the solver gives that has
/// none in `samples.csv` ([`Started`]), named after the first report that reads it, with its
/// definition and what the values are of as `rec` has it (`of`, [`Of`]).
fn columns(reports: &ObjectList<Report>, started: &Started, rec: Option<&Recorder>) -> Vec<(Slot, fluidcraft_case::results::Column, serde_json::Value)> {
    let mut v: Vec<(Slot, fluidcraft_case::results::Column, serde_json::Value)> = vec![];
    for r in normalised(reports).iter() {
        let Some(slot) = Slot::of(r) else { continue };
        let has_its_own = match slot {
            Slot::Probe(k) => started.0.iter().any(|p| p.key() == k),
            Slot::Load(k) => started.1.iter().any(|l| l.key() == k),
            Slot::Recorded(_) => false,
        };
        if !has_its_own && !v.iter().any(|c| c.0 == slot) {
            // a coefficient's column holds the force or moment it divides
            let raw = r.raw_load_key().is_some() || matches!(slot, Slot::Load(_));
            let unit = match r.load_kind_any() {
                Some(LoadKind::Force { .. }) if raw => "N".into(),
                Some(LoadKind::Moment { .. }) if raw => "N m".into(),
                _ => r.unit().into_owned(),
            };
            let mut def = serde_json::to_value(r).unwrap_or_default();
            let spec = rec.and_then(|x| Some((x, x.specs.iter().find(|s| s.key == slot.key())?)));
            if let Some(of) = spec.map(|(x, s)| s.what.of(&x.parts, &x.functions)).filter(|of| !of.parts.is_empty() || !of.functions.is_empty()) {
                def["of"] = serde_json::to_value(of).unwrap_or_default();
            }
            v.push((slot, fluidcraft_case::results::Column { name: r.name.clone(), unit }, def));
        }
    }
    v
}

/// Where a sample keeps the value of the report defined by `def`, a column of `reports.csv`.
fn slot_of(def: &serde_json::Value) -> Option<Slot> {
    let r: Report = serde_json::from_value(def.clone()).ok()?;
    normalised(&ObjectList(vec![r])).0.first().and_then(Slot::of)
}

/// Write the values a run keeps in its folder (`reports.csv`) again from all its `samples`, once
/// its reports have changed to `reports`, computed by `rec`. A report that went keeps its column.
pub fn rewrite_values(
    w: &mut fluidcraft_case::results::RunWriter,
    reports: &ObjectList<Report>,
    started: &Started,
    rec: Option<&Recorder>,
    samples: &[Sample],
    sink: &dyn Fn(crate::run::RunEvent),
) {
    let mut cols = columns(reports, started, rec);
    for (c, def) in w.report_columns() {
        if let Some(slot) = slot_of(def).filter(|slot| !cols.iter().any(|x| x.0 == *slot || x.1.name == c.name)) {
            cols.push((slot, c.clone(), def.clone()));
        }
    }
    if cols.is_empty() {
        return;
    }
    let rows = samples.iter().map(|s| (s.step as u64, s.time, cols.iter().map(|c| c.0.held(s).unwrap_or(f64::NAN)).collect())).collect();
    let r = w.rewrite_report_values(cols.into_iter().map(|(_, c, d)| (c, d)).collect(), rows);
    crate::run::written(w, "reports.csv", r, sink);
}

/// Keep the values the solver and `rec` give for `reports` at `sample` in the run folder
/// (`reports.csv`), but those in `samples.csv`; nothing when there are none. Like the run's other
/// files, a failure does not stop the run.
pub fn write_values(
    w: &mut fluidcraft_case::results::RunWriter,
    reports: &ObjectList<Report>,
    started: &Started,
    rec: Option<&Recorder>,
    sample: &Sample,
    sink: &dyn Fn(crate::run::RunEvent),
) {
    let cols = columns(reports, started, rec);
    if cols.is_empty() {
        return;
    }
    let values: Vec<f64> = cols.iter().map(|c| c.0.held(sample).unwrap_or(f64::NAN)).collect();
    let cols: Vec<(fluidcraft_case::results::Column, serde_json::Value)> = cols.into_iter().map(|(_, c, d)| (c, d)).collect();
    let r = w.report_values(sample.step as u64, sample.time, &cols, &values);
    crate::run::written(w, "reports.csv", r, sink);
}

/// Put the values a run of `case` kept in its folder `dir` (`reports.csv`) on its samples, matched by
/// step. What the values under each report's key are of ([`What::content`]): the derived parts and
/// field functions the run kept with them, or those of its case in a run from before it did.
pub fn read_into(dir: &std::path::Path, case: &Case, samples: &mut [Sample]) -> Result<BTreeMap<u64, u64>, String> {
    let (defs, _, rows) = fluidcraft_case::results::read_reports(dir).map_err(|e| format!("{}: {e}", dir.join("reports.csv").display()))?;
    let slots: Vec<Option<Slot>> = defs.iter().map(slot_of).collect();
    let at: std::collections::HashMap<usize, usize> = samples.iter().enumerate().map(|(i, s)| (s.step, i)).collect();
    for row in rows {
        let Some(&i) = row.first().and_then(|s| at.get(&(*s as usize))) else { continue };
        for (slot, v) in slots.iter().zip(row.iter().skip(2)) {
            if let (Some(slot), true) = (slot, v.is_finite()) {
                slot.put(&mut samples[i], *v);
            }
        }
    }
    let (parts, functions) = (crate::scenes::derived_parts(case), crate::scenes::functions(case));
    let mut taken = BTreeMap::new();
    for def in &defs {
        let Ok(r) = serde_json::from_value::<Report>(def.clone()) else { continue };
        let kept: Option<Of> = def.get("of").and_then(|of| serde_json::from_value(of.clone()).ok());
        for s in specs(case, &ObjectList(vec![r])) {
            taken.insert(s.key, kept.as_ref().map_or_else(|| s.what.content(&parts, &functions), |of| s.what.content(&of.parts, &of.functions)));
        }
    }
    Ok(taken)
}
