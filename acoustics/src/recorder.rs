// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a transient run records for far-field noise: every [`Acoustics::sample_every`] time
//! steps from [`Acoustics::start`] on, the flow on each source surface of the case, written to
//! the run folder as [`crate::record`] describes.
//!
//! * **Walls**: the mesh faces of the part surfaces the source names, each face a panel (centre,
//!   area, unit normal into the fluid), with the pressure of the cell beside it: across a
//!   boundary layer the pressure hardly changes (∂p/∂n ≈ 0, Prandtl's boundary-layer
//!   approximation), so the wall cell's pressure stands for the wall's. On a body the run moves,
//!   the faces' centres and normals are recorded every sample too.
//! * **Permeable** surfaces: cut into panels ([`crate::geometry`]); each panel takes the
//!   pressure, velocity and (when the solver has one) density of the cell it lies in, carried to
//!   its centre by the cell's gradient (Green–Gauss, from the face neighbours), so a field that
//!   varies linearly is sampled exactly. Panels outside the fluid (inside a solid or beyond the
//!   mesh) take the nearest cell's values, and the run says how many there are.
//!
//! The pressure is kept as its departure from the first sample's mean over the surface and the
//! velocity as its departure from the far field's stream, so single precision keeps the small
//! acoustic part.

use crate::geometry;
use crate::record::{folder_name, Geometry, Header, Sample, Writer};
use fluidcraft_case::acoustics::{names_surface, Acoustics, SourceShape};
use fluidcraft_case::field::{FieldSource, MeshView};
use fluidcraft_case::motion::{qconj, rotate, Transform};
use fluidcraft_case::setup::Setup;
use fluidcraft_mesh::search::{Aabb, CellIndex};
use fluidcraft_mesh::PolyMesh;
use std::path::{Path, PathBuf};

type V3 = [f64; 3];

/// The record stops when it reaches this size (all sources together), bytes.
pub const MAX_RECORD_BYTES: u64 = 16 << 30;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// Records a run's source surfaces.
pub struct Recorder {
    dir: PathBuf,
    every: u32,
    start: f64,
    /// Time steps seen since the recording started.
    seen: u64,
    sources: Vec<Source>,
    u_shift: V3,
    rho0: f64,
    time_step: f64,
    written: u64,
    off: bool,
    /// The cell search of each zone, made when a permeable surface first needs it.
    index: Vec<Option<CellIndex>>,
}

struct Source {
    name: String,
    folder: String,
    shape: SourceShape,
    panel_size: f64,
    moving: bool,
    state: State,
}

enum State {
    New,
    On(Box<(Layout, Writer)>),
    Off,
}

struct Layout {
    zone: usize,
    kind: Kind,
}

enum Kind {
    /// Mesh faces and their wall cells.
    Walls { faces: Vec<usize>, owner: Vec<usize> },
    /// Panel j lies in `cells[slot[j]]`, `offset[j]` from its centre.
    Permeable { cells: Vec<usize>, slot: Vec<usize>, offset: Vec<V3> },
}

impl Recorder {
    /// The recorder of the case's far-field noise sources for a transient run writing to
    /// `run`, with time step `time_step`; `moving` are the part surfaces of the body the run
    /// moves. None when the case has no acoustics or no source.
    pub fn new(setup: &Setup, run: &Path, time_step: f64, moving: &[String]) -> Option<Recorder> {
        let a: &Acoustics = setup.acoustics.as_ref()?;
        if a.sources.is_empty() {
            return None;
        }
        let sources = a
            .sources
            .iter()
            .enumerate()
            .map(|(i, s)| Source {
                name: s.name.clone(),
                folder: folder_name(i, &s.name),
                shape: s.shape.clone(),
                panel_size: s.panel_size.as_ref().map_or(0.0, |p| p.value),
                moving: match &s.shape {
                    SourceShape::Walls { surfaces } => moving.iter().any(|m| names_surface(surfaces, m) || surfaces.contains(m)),
                    _ => false,
                },
                state: State::New,
            })
            .collect();
        Some(Recorder {
            dir: run.join(crate::record::DIR),
            every: a.sample_every.value.max(1),
            start: a.start,
            seen: 0,
            sources,
            u_shift: a.mean_flow.value,
            rho0: a.density.value,
            time_step,
            written: 0,
            off: false,
            index: vec![],
        })
    }

    /// After a time step that ended at `time`: record the sources when a sample is due.
    /// Returns what the run should tell the user (a source that cannot be recorded, how big
    /// the record grows, a record that stopped).
    pub fn record(&mut self, fields: &dyn FieldSource, time: f64) -> Vec<String> {
        if self.off || time < self.start - 1e-9 * self.time_step.abs() {
            return vec![];
        }
        self.seen += 1;
        if !(self.seen - 1).is_multiple_of(self.every as u64) {
            return vec![];
        }
        let mut notes = vec![];
        let mut fresh = false;
        for k in 0..self.sources.len() {
            if matches!(self.sources[k].state, State::New) {
                fresh = true;
                let (shape, size) = (self.sources[k].shape.clone(), self.sources[k].panel_size);
                let laid = match &shape {
                    SourceShape::Walls { surfaces } => walls(fields, surfaces),
                    shape => self.permeable(fields, shape, size),
                };
                let source = &mut self.sources[k];
                match laid {
                    Ok((layout, geometry, mut header, note)) => {
                        header.name = source.name.clone();
                        header.moving = source.moving && !header.permeable;
                        header.u_shift = if header.permeable { self.u_shift } else { [0.0; 3] };
                        header.rho0 = self.rho0;
                        header.time_step = self.time_step;
                        header.every = self.every;
                        // the pressure's mean over the surface now, so the record keeps departures
                        header.p_shift = sample(fields, &layout, header.permeable, header.density, 0.0, [0.0; 3], 0.0).map_or(0.0, |v| {
                            let n = v.p.len().max(1) as f64;
                            v.p.iter().map(|x| *x as f64).sum::<f64>() / n
                        });
                        if let Some(n) = note.clone() {
                            header.notes.push(n);
                        }
                        match Writer::create(&self.dir.join(&source.folder), header, &geometry) {
                            Ok(w) => {
                                notes.extend(note.map(|n| format!("far-field noise, \"{}\": {n}", source.name)));
                                source.state = State::On(Box::new((layout, w)));
                            }
                            Err(e) => {
                                notes.push(format!("far-field noise: \"{}\" is not recorded: its files could not be written in the run folder ({e})", source.name));
                                source.state = State::Off;
                            }
                        }
                    }
                    Err(e) => {
                        notes.push(format!("far-field noise: \"{}\" is not recorded: {e}", source.name));
                        source.state = State::Off;
                    }
                }
            }
        }
        if fresh {
            let on: Vec<&Writer> = self.sources.iter().filter_map(|s| if let State::On(b) = &s.state { Some(&b.1) } else { None }).collect();
            if !on.is_empty() {
                let bytes: usize = on.iter().map(|w| w.header.sample_bytes()).sum();
                let panels: usize = on.iter().map(|w| w.header.panels).sum();
                notes.push(format!(
                    "far-field noise: recording {panels} panels on {} source surface{} every {} time step{} from t = {:.4} s, {:.2} MB a sample",
                    on.len(),
                    if on.len() == 1 { "" } else { "s" },
                    self.every,
                    if self.every == 1 { "" } else { "s" },
                    time,
                    bytes as f64 / 1e6
                ));
            }
        }
        for s in self.sources.iter_mut() {
            let State::On(b) = &mut s.state else { continue };
            let (layout, w) = &mut **b;
            let h = &w.header;
            let (moving, size) = (h.moving, h.sample_bytes() as u64);
            let Some(v) = sample(fields, layout, h.permeable, h.density, h.p_shift, h.u_shift, h.rho0) else {
                notes.push(format!("far-field noise: \"{}\" stops at t = {time:.4} s: the solver no longer gives its pressure", s.name));
                s.state = State::Off;
                continue;
            };
            let moved = moving.then(|| faces_now(fields, layout));
            let smp = Sample { time, p: &v.p, rho: v.rho.as_deref(), u: v.u.as_deref(), centre: moved.as_ref().map(|m| &m.0[..]), normal: moved.as_ref().map(|m| &m.1[..]) };
            if let Err(e) = w.push(&smp).and_then(|_| w.flush()) {
                notes.push(format!("far-field noise: \"{}\" stops at t = {time:.4} s: the record could not be written ({e})", s.name));
                s.state = State::Off;
                continue;
            }
            self.written += size;
        }
        if self.written > MAX_RECORD_BYTES {
            self.off = true;
            notes.push(format!(
                "far-field noise: the record reached {:.0} GB and stops at t = {time:.4} s: make the panels larger, record less often (sample_every) or start later",
                MAX_RECORD_BYTES as f64 / 1e9
            ));
        }
        notes
    }

    /// The cell holding `x` in a zone (through the zone's placement), else the nearest cell
    /// centre; the bool says whether it was found inside.
    fn locate(&mut self, fields: &dyn FieldSource, x: V3) -> Option<(usize, usize, bool)> {
        let zones = fields.zones().len();
        if self.index.len() != zones {
            self.index = (0..zones).map(|_| None).collect();
        }
        let mut nearest: Option<(f64, usize, usize)> = None;
        for (z, cached) in self.index.iter_mut().enumerate() {
            let MeshView::Poly { mesh, transform } = fields.mesh_view(z) else { continue };
            let local = to_local(&transform, x);
            let index = cached.get_or_insert_with(|| CellIndex::new(mesh));
            if let Some(c) = index.locate(local) {
                return Some((z, c, true));
            }
            // the nearest cell centre, in boxes growing round the point
            let b = index.bounds();
            let mut d = 1e-3 * b.diagonal().max(1e-12);
            while d <= 2.0 * b.diagonal() {
                let near = index.cells_in_box(&Aabb { lo: local, hi: local }.inflate(d));
                if let Some((dist, c)) = near.into_iter().map(|c| (norm(sub(index.centre(c), local)), c)).min_by(|a, b| a.0.total_cmp(&b.0)) {
                    if nearest.is_none_or(|n| dist < n.0) {
                        nearest = Some((dist, z, c));
                    }
                    break;
                }
                d *= 2.0;
            }
        }
        nearest.map(|(_, z, c)| (z, c, false))
    }

    fn permeable(&mut self, fields: &dyn FieldSource, shape: &SourceShape, size: f64) -> Result<(Layout, Geometry, Header, Option<String>), String> {
        let set = match geometry::panels(shape, size) {
            Some(Ok(s)) => s,
            Some(Err(e)) => return Err(e),
            None => return Err("not a permeable surface".into()),
        };
        let mut zone = None;
        let (mut cells, mut slot, mut offset) = (vec![], vec![], vec![]);
        let mut seen = std::collections::HashMap::new();
        let mut outside = 0;
        for x in &set.centre {
            let Some((z, c, inside)) = self.locate(fields, *x) else {
                return Err("the run's mesh is not one the far field can sample (a polyhedral finite-volume mesh)".into());
            };
            if zone.is_some_and(|zz| zz != z) {
                return Err("the surface crosses from one mesh zone into another: keep it in one".into());
            }
            zone = Some(z);
            outside += usize::from(!inside);
            let MeshView::Poly { mesh, transform } = fields.mesh_view(z) else { unreachable!("located in a polyhedral zone") };
            let i = *seen.entry(c).or_insert_with(|| {
                cells.push(c);
                cells.len() - 1
            });
            slot.push(i);
            offset.push(sub(to_local(&transform, *x), mesh.cell_centres()[c]));
        }
        let z = zone.ok_or("the surface has no panels")?;
        let MeshView::Poly { mesh, .. } = fields.mesh_view(z) else { unreachable!("located in a polyhedral zone") };
        let (max, mean) = cell_sizes(mesh, &cells);
        let density = fields.names(z).iter().any(|f| f.name == "Density" && f.components == 1);
        let note = (outside > 0).then(|| {
            format!(
                "{outside} of its {} panels lie outside the fluid (inside a solid or beyond the mesh) and take the nearest cell's flow: keep a permeable surface in the fluid, round the body and its wake",
                set.len()
            )
        });
        let geometry = Geometry { area: set.area, centre: set.centre, normal: set.normal };
        let header = header(true, density, max, mean, vec![]);
        Ok((Layout { zone: z, kind: Kind::Permeable { cells, slot, offset } }, geometry, header, note))
    }
}

/// `x` in the coordinates of a zone placed by `t`.
fn to_local(t: &Transform, x: V3) -> V3 {
    rotate(qconj(t.rotation), sub(x, t.translation))
}

fn header(permeable: bool, density: bool, cell_size_max: f64, cell_size_mean: f64, patches: Vec<String>) -> Header {
    Header {
        version: crate::record::VERSION,
        name: String::new(),
        permeable,
        moving: false,
        density,
        panels: 0,
        p_shift: 0.0,
        u_shift: [0.0; 3],
        rho0: 0.0,
        time_step: 0.0,
        every: 1,
        chunk_samples: 0,
        patches,
        cell_size_max,
        cell_size_mean,
        notes: vec![],
    }
}

/// The largest and the mean cell size (cube root of the volume) of `cells`.
fn cell_sizes(mesh: &PolyMesh, cells: &[usize]) -> (f64, f64) {
    let v = mesh.cell_volumes();
    let sizes: Vec<f64> = cells.iter().map(|c| v[*c].abs().cbrt()).collect();
    let max = sizes.iter().copied().fold(0.0, f64::max);
    (max, if sizes.is_empty() { 0.0 } else { sizes.iter().sum::<f64>() / sizes.len() as f64 })
}

/// The faces of the mesh surfaces a walls source names.
fn walls(fields: &dyn FieldSource, surfaces: &[String]) -> Result<(Layout, Geometry, Header, Option<String>), String> {
    let mut known = vec![];
    for z in 0..fields.zones().len() {
        let MeshView::Poly { mesh, transform } = fields.mesh_view(z) else { continue };
        let patches: Vec<_> = mesh.patches().iter().filter(|p| names_surface(surfaces, &p.name)).collect();
        known.extend(mesh.patches().iter().map(|p| p.name.clone()));
        if patches.is_empty() {
            continue;
        }
        let faces: Vec<usize> = patches.iter().flat_map(|p| p.faces()).collect();
        let owner: Vec<usize> = faces.iter().map(|f| mesh.owner()[*f]).collect();
        let (fc, fa) = (mesh.face_centres(), mesh.face_areas());
        let mut g = Geometry::default();
        for f in &faces {
            let a = norm(fa[*f]);
            g.area.push(a);
            g.centre.push(transform.apply(fc[*f]));
            // the mesh's boundary normals point out of the fluid
            let n = if a > 0.0 { fa[*f].map(|v| -v / a) } else { [1.0, 0.0, 0.0] };
            g.normal.push(rotate(transform.rotation, n));
        }
        let (max, mean) = cell_sizes(mesh, &owner);
        let names = patches.iter().map(|p| p.name.clone()).collect();
        return Ok((Layout { zone: z, kind: Kind::Walls { faces, owner } }, g, header(false, false, max, mean, names), None));
    }
    if known.is_empty() {
        return Err("the run's mesh is not one the far field can sample (a polyhedral finite-volume mesh)".into());
    }
    Err(format!("the mesh has no surface it names ({}); its surfaces are {}", surfaces.join(", "), known.join(", ")))
}

/// One sample's values on a layout.
struct Values {
    p: Vec<f32>,
    rho: Option<Vec<f32>>,
    u: Option<Vec<[f32; 3]>>,
}

/// The flow on the layout's panels now, minus the shifts. None without a pressure field.
fn sample(fields: &dyn FieldSource, l: &Layout, permeable: bool, density: bool, p_shift: f64, u_shift: V3, rho0: f64) -> Option<Values> {
    let z = l.zone;
    let p = fields.cell_values(z, "Pressure")?;
    match &l.kind {
        Kind::Walls { owner, .. } => Some(Values { p: owner.iter().map(|c| (p.get(*c).copied().unwrap_or(f64::NAN) - p_shift) as f32).collect(), rho: None, u: None }),
        Kind::Permeable { cells, slot, offset } => {
            let MeshView::Poly { mesh, .. } = fields.mesh_view(z) else { return None };
            let u = fields.cell_values(z, "Velocity")?;
            let rho = if density { fields.cell_values(z, "Density") } else { None };
            // the cell values [p, ux, uy, uz, ρ] and their gradients at the panels' cells
            let n_cells = mesh.n_cells();
            let value = |c: usize| -> [f64; 5] {
                if c >= n_cells || p.len() < n_cells || u.len() < 3 * n_cells {
                    return [f64::NAN; 5];
                }
                [p[c], u[3 * c], u[3 * c + 1], u[3 * c + 2], rho.as_ref().map_or(0.0, |r| r.get(c).copied().unwrap_or(f64::NAN))]
            };
            let grads: Vec<([f64; 5], [V3; 5])> = cells.iter().map(|c| (value(*c), gradient(mesh, *c, &value))).collect();
            let at = |j: usize| -> [f64; 5] {
                let (v, g) = &grads[slot[j]];
                std::array::from_fn(|i| v[i] + dot(g[i], offset[j]))
            };
            let all: Vec<[f64; 5]> = (0..slot.len()).map(at).collect();
            Some(Values {
                p: all.iter().map(|v| (v[0] - p_shift) as f32).collect(),
                u: permeable.then(|| all.iter().map(|v| [(v[1] - u_shift[0]) as f32, (v[2] - u_shift[1]) as f32, (v[3] - u_shift[2]) as f32]).collect()),
                rho: (permeable && density).then(|| all.iter().map(|v| (v[4] - rho0) as f32).collect()),
            })
        }
    }
}

/// The Green–Gauss gradient of the values in cell `c`: the face values (the mean of the two
/// cells; the cell's own on a boundary face) times the outward face areas, over the volume.
fn gradient<const N: usize>(mesh: &PolyMesh, c: usize, value: &dyn Fn(usize) -> [f64; N]) -> [V3; N] {
    let (own, nei, sf) = (mesh.owner(), mesh.neighbour(), mesh.face_areas());
    let vol = mesh.cell_volumes()[c];
    let vc = value(c);
    let mut g = [[0.0; 3]; N];
    if vol <= 0.0 {
        return g;
    }
    for &f in mesh.cell_faces(c) {
        if f >= nei.len() {
            continue; // a boundary face: the cell's own value, which adds nothing
        }
        let (other, sign) = if own[f] == c { (nei[f], 1.0) } else { (own[f], -1.0) };
        let vo = value(other);
        for i in 0..N {
            let d = 0.5 * (vo[i] - vc[i]) * sign / vol;
            for k in 0..3 {
                g[i][k] += d * sf[f][k];
            }
        }
    }
    g
}

/// The centres and unit normals (into the fluid) of a walls layout's faces now.
fn faces_now(fields: &dyn FieldSource, l: &Layout) -> (Vec<V3>, Vec<[f32; 3]>) {
    let Kind::Walls { faces, .. } = &l.kind else { return (vec![], vec![]) };
    let MeshView::Poly { mesh, transform } = fields.mesh_view(l.zone) else { return (vec![], vec![]) };
    let (fc, fa) = (mesh.face_centres(), mesh.face_areas());
    let centre = faces.iter().map(|f| transform.apply(fc[*f])).collect();
    let normal = faces
        .iter()
        .map(|f| {
            let a = norm(fa[*f]).max(1e-300);
            rotate(transform.rotation, fa[*f].map(|v| -v / a)).map(|v| v as f32)
        })
        .collect();
    (centre, normal)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::acoustics::{Acoustics, SourceSurface};
    use fluidcraft_case::field::{CellType, FieldInfo, ZoneInfo};
    use fluidcraft_case::Resolved;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;
    use std::borrow::Cow;

    /// A box of fluid with linear fields that change in time.
    struct Linear {
        mesh: PolyMesh,
        p: Vec<f64>,
        u: Vec<f64>,
        rho: Vec<f64>,
    }

    impl Linear {
        fn new() -> Linear {
            let mesh = BlockMesh::new([10, 10, 10], [-1.0; 3], [1.0; 3]).side(0, "Box/xmin", PatchKind::Wall).side(1, "Box/xmax", PatchKind::Wall).build().unwrap();
            let mut l = Linear { mesh, p: vec![], u: vec![], rho: vec![] };
            l.at(0.0);
            l
        }
        /// p = 100 + 1000 t + 3x − 2y, u = (10 + z, 0.5 x, t), ρ = 1.2 + 0.01 y
        fn at(&mut self, t: f64) {
            let c = self.mesh.cell_centres();
            self.p = c.iter().map(|x| 100.0 + 1000.0 * t + 3.0 * x[0] - 2.0 * x[1]).collect();
            self.u = c.iter().flat_map(|x| [10.0 + x[2], 0.5 * x[0], t]).collect();
            self.rho = c.iter().map(|x| 1.2 + 0.01 * x[1]).collect();
        }
    }

    impl FieldSource for Linear {
        fn zones(&self) -> Vec<ZoneInfo> {
            vec![ZoneInfo { name: "Fluid".into(), cells: self.mesh.n_cells() }]
        }
        fn names(&self, _: usize) -> Vec<FieldInfo> {
            ["Pressure", "Density"].map(|n| FieldInfo { name: n.into(), unit: String::new(), components: 1 }).into_iter().collect()
        }
        fn cell_values(&self, _: usize, name: &str) -> Option<Cow<'_, [f64]>> {
            match name {
                "Pressure" => Some(Cow::Borrowed(&self.p)),
                "Velocity" => Some(Cow::Borrowed(&self.u)),
                "Density" => Some(Cow::Borrowed(&self.rho)),
                _ => None,
            }
        }
        fn cell_mask(&self, _: usize) -> Cow<'_, [CellType]> {
            Cow::Owned(vec![CellType::Active; self.mesh.n_cells()])
        }
        fn mesh_view(&self, _: usize) -> MeshView<'_> {
            MeshView::Poly { mesh: &self.mesh, transform: Transform::default() }
        }
    }

    fn setup(sources: Vec<SourceSurface>) -> Setup {
        let acoustics =
            Acoustics { sources, sample_every: Resolved::user(2), start: 0.002, mean_flow: Resolved::user([10.0, 0.0, 0.0]), density: Resolved::user(1.2), ..Acoustics::default() };
        Setup { acoustics: Some(acoustics), ..Setup::default() }
    }

    /// Walls and a permeable sphere recorded every second step from the start time: the wall
    /// faces carry their cells' pressure, the sphere's panels the linear fields exactly, and
    /// the record reads back as written; a surface the mesh lacks is left out with a note.
    #[test]
    fn records_walls_and_permeable_panels() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-acoustics-recorder-{}", std::process::id()));
        let sphere = SourceShape::Sphere { center: [0.1, 0.0, -0.1], radius: 0.5 };
        let s = setup(vec![
            SourceSurface { name: "Walls".into(), shape: SourceShape::Walls { surfaces: vec!["Box/xmin".into()] }, panel_size: None },
            SourceSurface { name: "Sphere".into(), shape: sphere, panel_size: Some(Resolved::user(0.1)) },
            SourceSurface { name: "Lost".into(), shape: SourceShape::Walls { surfaces: vec!["Wing/*".into()] }, panel_size: None },
        ]);
        let mut r = Recorder::new(&s, &dir, 1e-3, &[]).unwrap();
        let mut f = Linear::new();
        let mut notes = vec![];
        for k in 1..=9 {
            let t = k as f64 * 1e-3;
            f.at(t);
            notes.extend(r.record(&f, t));
        }
        assert!(notes.iter().any(|n| n.contains("\"Lost\" is not recorded") && n.contains("Box/xmax")), "{notes:?}");
        assert!(notes.iter().any(|n| n.contains("recording")), "{notes:?}");
        let records = crate::record::sources(&dir);
        assert_eq!(records.len(), 2);
        let (h, w) = crate::record::read(&records[0], None, None).unwrap();
        // steps at t = 2, 4, 6, 8 ms
        assert_eq!(w.times.len(), 4);
        assert!((w.times[0] - 0.002).abs() < 1e-12 && (w.times[3] - 0.008).abs() < 1e-12);
        assert_eq!(h.panels, 100);
        assert!(w.normal.iter().all(|n| (n[0] - 1.0).abs() < 1e-12), "into the fluid: +x on xmin");
        let crate::fwh::Flow::Walls { p } = &w.flow else { panic!("walls") };
        // the wall cell's pressure (its centre 0.1 m in from the wall)
        for (j, c) in w.centre.iter().enumerate() {
            let want = 100.0 + 1000.0 * 0.004 + 3.0 * (c[0] + 0.1) - 2.0 * c[1];
            assert!((p[100 + j] as f64 + w.p_shift - want).abs() < 1e-4, "{} vs {want}", p[100 + j] as f64 + w.p_shift);
        }
        let (h, sp) = crate::record::read(&records[1], None, None).unwrap();
        assert!(h.permeable && h.density && !h.moving && h.notes.is_empty(), "{h:?}");
        let crate::fwh::Flow::Permeable { rho: Some(rho), u, p } = &sp.flow else { panic!("permeable with density") };
        let n = h.panels;
        for (j, x) in sp.centre.iter().enumerate() {
            let k = 2 * n + j; // t = 6 ms
            let want_p = 100.0 + 6.0 + 3.0 * x[0] - 2.0 * x[1];
            assert!((p[k] as f64 + sp.p_shift - want_p).abs() < 1e-3, "p at {x:?}");
            let want_u = [10.0 + x[2], 0.5 * x[0], 0.006];
            for i in 0..3 {
                assert!((u[k][i] as f64 + sp.u_shift[i] - want_u[i]).abs() < 1e-5, "u at {x:?}");
            }
            assert!((rho[k] as f64 + h.rho0 - (1.2 + 0.01 * x[1])).abs() < 1e-6);
        }
        assert!((h.cell_size_max - 0.2).abs() < 1e-9);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Without acoustics, or without sources, nothing is recorded.
    #[test]
    fn nothing_to_record() {
        assert!(Recorder::new(&Setup::default(), Path::new("/nowhere"), 1e-3, &[]).is_none());
        assert!(Recorder::new(&setup(vec![]), Path::new("/nowhere"), 1e-3, &[]).is_none());
    }
}
