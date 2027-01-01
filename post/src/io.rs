// SPDX-License-Identifier: AGPL-3.0-or-later
//! Post files: a [`FieldSet`] on disk, so the time steps of a run can be looked at after the run
//! (the solution history; STAR-CCM+: solution history, Fluent: data files saved during the run).
//!
//! A run writes `<run folder>/post/<step>.fcpf` at every history save and at its end, one time
//! step per file:
//!
//! | Bytes | What |
//! |---|---|
//! | 4 | `FCPF` |
//! | 4 | format version, [`VERSION`] |
//! | 8 | length of the header |
//! | header | JSON ([`Header`]): step, time, reference values, value type, and per zone its name, cell count, transform, mesh and fields (name, unit, kind) |
//! | per zone | the zone's own mesh points when they moved (f64 x, y, z), the cell mask (one byte per cell, the [`CellType`] code), then the values of each field in header order (f32 or f64, interleaved per cell) |
//! | 8 | checksum of everything before it |
//!
//! Numbers are little endian. A polyhedral mesh is not repeated in every time step: it goes once
//! into `mesh-<hash>.fcpm` next to the time steps, named after a hash of its cells and faces, and
//! the time steps refer to it. When the points of a mesh move (a body mesh following a boat), the
//! time step still refers to that file and stores only the points.
//!
//! A mesh file is `FCPM`, the version and the length of a JSON header (counts, patches, zones and
//! the hashes of the topology and of the points), the header, then the points (f64), the number
//! of points of each face, the points of the faces, the owner and neighbour cells and the items of
//! the cell and face zones (u32 each), and a checksum.
//!
//! A damaged, cut-short or foreign file gives an error message that says so; reading never panics.

use crate::data::{next_revision, Field, FieldKind, FieldSet, Reference, Zone, ZoneMesh};
use fluidcraft_case::field::CellType;
use fluidcraft_case::motion::Transform;
use fluidcraft_case::restart::{move_into_place, PATIENCE};
use fluidcraft_mesh::{Patch, PatchKind, PolyMesh, Zone as ItemZone};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock, Weak};
use std::time::SystemTime;

/// Version of the post and mesh file formats this build writes (and the newest it reads).
pub const VERSION: u32 = 1;
const MAGIC: &[u8; 4] = b"FCPF";
const MESH_MAGIC: &[u8; 4] = b"FCPM";
/// Bytes converted at a time when writing or reading values.
const CHUNK: usize = 1 << 16;

/// How the values of a post file are stored.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ValueType {
    /// 4 bytes per value, about 7 significant digits: plenty for pictures and most reports.
    #[default]
    F32,
    /// 8 bytes per value: the solver's numbers exactly.
    F64,
}

impl ValueType {
    fn bytes(self) -> u64 {
        match self {
            ValueType::F32 => 4,
            ValueType::F64 => 8,
        }
    }
}

/// What a post file holds, as its header says: everything but the values.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Header {
    /// The program that wrote the file, e.g. "FluidCraft 0.2.0".
    #[serde(default)]
    pub writer: String,
    pub step: u64,
    /// Physical time, s (steady runs: the iteration).
    pub time: f64,
    /// A steady run ([`FieldSet::steady`]).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub steady: bool,
    pub values: ValueType,
    pub reference: ReferenceValues,
    pub zones: Vec<ZoneHeader>,
}

/// [`Reference`] as a post file stores it.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub struct ReferenceValues {
    pub density: f64,
    pub speed: f64,
    pub pressure: f64,
    pub viscosity: f64,
    pub length: f64,
    pub area: f64,
}

impl From<Reference> for ReferenceValues {
    fn from(r: Reference) -> Self {
        ReferenceValues { density: r.density, speed: r.speed, pressure: r.pressure, viscosity: r.viscosity, length: r.length, area: r.area }
    }
}

impl From<ReferenceValues> for Reference {
    fn from(r: ReferenceValues) -> Self {
        Reference { density: r.density, speed: r.speed, pressure: r.pressure, viscosity: r.viscosity, length: r.length, area: r.area }
    }
}

/// One zone of a post file.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ZoneHeader {
    pub name: String,
    pub cells: usize,
    /// Places the zone in the global frame at this time step (moving bodies).
    pub transform: Transform,
    pub mesh: MeshHeader,
    pub fields: Vec<FieldHeader>,
}

/// The cells of a zone in a post file.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum MeshHeader {
    Lattice {
        dims: [usize; 3],
        origin: [f64; 3],
        spacing: f64,
    },
    /// A polyhedral mesh in `file`, next to the post file. With `moved_points` this time step
    /// stores its own points (`points` of them) because the mesh moved.
    Poly {
        file: String,
        points: usize,
        moved_points: bool,
    },
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct FieldHeader {
    pub name: String,
    pub unit: String,
    pub kind: KindName,
}

/// [`FieldKind`] as a post file names it.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum KindName {
    Scalar,
    Vector,
    Tensor,
}

impl From<FieldKind> for KindName {
    fn from(k: FieldKind) -> Self {
        match k {
            FieldKind::Scalar => KindName::Scalar,
            FieldKind::Vector => KindName::Vector,
            FieldKind::Tensor => KindName::Tensor,
        }
    }
}

impl From<KindName> for FieldKind {
    fn from(k: KindName) -> Self {
        match k {
            KindName::Scalar => FieldKind::Scalar,
            KindName::Vector => FieldKind::Vector,
            KindName::Tensor => FieldKind::Tensor,
        }
    }
}

/// The name of the post file of time step `step`, e.g. "000400.fcpf".
pub fn file_name(step: u64) -> String {
    format!("{step:06}.fcpf")
}

/// Write `set` to `dir/<step>.fcpf` (making `dir` when needed) and return the file's path. Its
/// polyhedral meshes go to mesh files in `dir` that later time steps share. The file appears
/// complete or not at all.
pub fn write(dir: &Path, set: &FieldSet, values: ValueType) -> std::io::Result<PathBuf> {
    std::fs::create_dir_all(dir)?;
    let mut zones = Vec::with_capacity(set.zones.len());
    for z in &set.zones {
        let cells = z.n_cells();
        for f in &z.fields {
            if f.values.len() != cells * f.kind.components() {
                return Err(invalid(format!("field \"{}\" of zone \"{}\" has {} values for {cells} cells", f.name, z.name, f.values.len())));
            }
        }
        let mesh = match &z.mesh {
            ZoneMesh::Lattice { dims, origin, spacing } => MeshHeader::Lattice { dims: *dims, origin: *origin, spacing: *spacing },
            ZoneMesh::Poly(m) => {
                let (file, moved_points) = store_mesh(dir, m)?;
                MeshHeader::Poly { file, points: m.n_points(), moved_points }
            }
        };
        let fields = z.fields.iter().map(|f| FieldHeader { name: f.name.clone(), unit: f.unit.clone(), kind: f.kind.into() }).collect();
        zones.push(ZoneHeader { name: z.name.clone(), cells, transform: z.transform, mesh, fields });
    }
    let header =
        Header { writer: format!("FluidCraft {}", env!("CARGO_PKG_VERSION")), step: set.step, time: set.time, steady: set.steady, values, reference: set.reference.into(), zones };
    let path = dir.join(file_name(set.step));
    write_atomically(&path, |out| {
        out.start(MAGIC, &serde_json::to_vec(&header)?)?;
        for (z, h) in set.zones.iter().zip(&header.zones) {
            if let (ZoneMesh::Poly(m), MeshHeader::Poly { moved_points: true, .. }) = (&z.mesh, &h.mesh) {
                out.values(m.points().iter().flatten().copied(), ValueType::F64)?;
            }
            out.mask(&z.mask, h.cells)?;
            for f in &z.fields {
                out.values(f.values.iter().copied(), values)?;
            }
        }
        Ok(())
    })?;
    Ok(path)
}

/// Read a post file written by [`write`], with the mesh files next to it. Meshes already in
/// memory from another time step of the same run are shared, not read again.
pub fn read(path: &Path) -> Result<FieldSet, String> {
    let mut inp = In::open(path)?;
    let header: Header = inp.header(MAGIC, "post")?;
    let vt = header.values.bytes();
    // the rest of the file, from the header: checked before anything is allocated
    let mut body = Some(0u64);
    for z in &header.zones {
        let cells = z.cells as u64;
        let mut add = |n: Option<u64>| body = body.and_then(|b| b.checked_add(n?));
        match &z.mesh {
            MeshHeader::Lattice { dims, .. } => {
                if dims.iter().try_fold(1u64, |a, d| a.checked_mul(*d as u64)) != Some(cells) {
                    return Err(inp.damaged(&format!("zone \"{}\" has {} cells but a lattice of {dims:?}", z.name, z.cells)));
                }
            }
            MeshHeader::Poly { points, moved_points: true, .. } => add((*points as u64).checked_mul(24)),
            MeshHeader::Poly { .. } => {}
        }
        add(Some(cells));
        for f in &z.fields {
            add(cells.checked_mul(FieldKind::from(f.kind).components() as u64 * vt));
        }
    }
    let body = body.ok_or_else(|| inp.damaged("its header gives sizes too large for any file"))?;
    inp.expect(body)?;
    let dir = path.parent().unwrap_or(Path::new("."));
    let mut zones = Vec::with_capacity(header.zones.len());
    for z in header.zones {
        let mesh = match z.mesh {
            MeshHeader::Lattice { dims, origin, spacing } => ZoneMesh::Lattice { dims, origin, spacing },
            MeshHeader::Poly { file, points, moved_points } => {
                if file.is_empty() || file.contains(['/', '\\']) || file == ".." {
                    return Err(inp.damaged(&format!("zone \"{}\" names its mesh file as \"{file}\"", z.name)));
                }
                let base = cached_mesh(&dir.join(&file))?;
                if base.n_cells() != z.cells || base.n_points() != points {
                    return Err(inp.damaged(&format!("its zone \"{}\" does not fit the mesh in {file}", z.name)));
                }
                if moved_points {
                    let p = inp.values(3 * points, ValueType::F64)?;
                    let mut m = (*base).clone();
                    m.set_points(p.as_chunks::<3>().0.to_vec());
                    ZoneMesh::Poly(Arc::new(m))
                } else {
                    ZoneMesh::Poly(base)
                }
            }
        };
        let mask = inp.mask(z.cells)?;
        let mut fields = Vec::with_capacity(z.fields.len());
        for f in z.fields {
            let kind = FieldKind::from(f.kind);
            let v = inp.values(z.cells * kind.components(), header.values)?;
            fields.push(Field::new(f.name, f.unit, kind, v));
        }
        zones.push(Zone { name: z.name, mesh, transform: z.transform, mask: Arc::new(mask), fields });
    }
    inp.checksum()?;
    Ok(FieldSet { zones, time: header.time, steady: header.steady, step: header.step, reference: header.reference.into(), revision: next_revision(), particles: None })
}

/// The header of a post file alone: step, time, zones and fields, without reading the values
/// (the checksum is not checked).
pub fn read_header(path: &Path) -> Result<Header, String> {
    In::open(path)?.header(MAGIC, "post")
}

// ---------------------------------------------------------------- meshes

#[derive(Serialize, Deserialize)]
struct MeshFileHeader {
    points: usize,
    faces: usize,
    internal_faces: usize,
    face_points: usize,
    cells: usize,
    patches: Vec<PatchHeader>,
    cell_zones: Vec<ItemsHeader>,
    face_zones: Vec<ItemsHeader>,
    /// Hash of the faces and cells (the file's name) and of the points, in hex.
    topology_hash: String,
    points_hash: String,
}

#[derive(Serialize, Deserialize)]
struct PatchHeader {
    name: String,
    /// OpenFOAM's name of the kind: "patch", "wall", "symmetryPlane", "empty".
    kind: String,
    start: usize,
    len: usize,
}

#[derive(Serialize, Deserialize)]
struct ItemsHeader {
    name: String,
    items: usize,
}

fn patch_code(k: PatchKind) -> u64 {
    match k {
        PatchKind::Patch => 0,
        PatchKind::Wall => 1,
        PatchKind::Symmetry => 2,
        PatchKind::Empty => 3,
    }
}

/// Hash of the faces, cells, patches and zones of `m` (not its points).
fn topology_hash(m: &PolyMesh) -> u64 {
    let mut h = Hash::new();
    for n in [m.n_points(), m.n_faces(), m.n_internal_faces(), m.n_cells(), m.patches().len(), m.cell_zones.len(), m.face_zones.len()] {
        h.num(n as u64);
    }
    for f in m.faces() {
        h.num(f.len() as u64);
        f.iter().for_each(|p| h.num(*p as u64));
    }
    m.owner().iter().chain(m.neighbour()).for_each(|c| h.num(*c as u64));
    for p in m.patches() {
        h.text(&p.name);
        [patch_code(p.kind), p.start as u64, p.len as u64].into_iter().for_each(|x| h.num(x));
    }
    for z in m.cell_zones.iter().chain(&m.face_zones) {
        h.text(&z.name);
        h.num(z.items.len() as u64);
        z.items.iter().for_each(|i| h.num(*i as u64));
    }
    h.finish()
}

fn points_hash(m: &PolyMesh) -> u64 {
    let mut h = Hash::new();
    m.points().iter().flatten().for_each(|x| h.num(x.to_bits()));
    h.finish()
}

/// Make sure `dir` has the mesh file of `m`'s topology; returns its name and whether `m`'s points
/// differ from the ones in it (then the time step stores its own).
fn store_mesh(dir: &Path, m: &PolyMesh) -> std::io::Result<(String, bool)> {
    let (topology, points) = (format!("{:016x}", topology_hash(m)), format!("{:016x}", points_hash(m)));
    let file = format!("mesh-{topology}.fcpm");
    let path = dir.join(&file);
    if let Ok(h) = In::open(&path).and_then(|mut i| i.header::<MeshFileHeader>(MESH_MAGIC, "mesh")) {
        if h.topology_hash == topology && h.cells == m.n_cells() && h.points == m.n_points() {
            return Ok((file, h.points_hash != points));
        }
    }
    let header = MeshFileHeader {
        points: m.n_points(),
        faces: m.n_faces(),
        internal_faces: m.n_internal_faces(),
        face_points: m.faces().map(<[usize]>::len).sum(),
        cells: m.n_cells(),
        patches: m.patches().iter().map(|p| PatchHeader { name: p.name.clone(), kind: p.kind.foam_name().into(), start: p.start, len: p.len }).collect(),
        cell_zones: m.cell_zones.iter().map(|z| ItemsHeader { name: z.name.clone(), items: z.items.len() }).collect(),
        face_zones: m.face_zones.iter().map(|z| ItemsHeader { name: z.name.clone(), items: z.items.len() }).collect(),
        topology_hash: topology,
        points_hash: points,
    };
    write_atomically(&path, |out| {
        out.start(MESH_MAGIC, &serde_json::to_vec(&header)?)?;
        out.values(m.points().iter().flatten().copied(), ValueType::F64)?;
        out.u32s(m.faces().map(<[usize]>::len))?;
        out.u32s(m.faces().flatten().copied())?;
        out.u32s(m.owner().iter().copied())?;
        out.u32s(m.neighbour().iter().copied())?;
        for z in m.cell_zones.iter().chain(&m.face_zones) {
            out.u32s(z.items.iter().copied())?;
        }
        Ok(())
    })?;
    Ok((file, false))
}

/// Write `m` as a mesh file in `dir` (`mesh-<hash>.fcpm`, kept when it is there already) and
/// return its path: a mesh read slowly from elsewhere (a large `.vtu`) is read fast from it next time.
pub fn write_mesh_file(dir: &Path, m: &PolyMesh) -> std::io::Result<PathBuf> {
    std::fs::create_dir_all(dir)?;
    store_mesh(dir, m).map(|(file, _)| dir.join(file))
}

/// Read a mesh file written by [`write`] or [`write_mesh_file`], shared with every other reader
/// of the same file in this process while any holds it.
pub fn read_mesh_file(path: &Path) -> Result<Arc<PolyMesh>, String> {
    cached_mesh(path)
}

fn read_mesh(path: &Path) -> Result<PolyMesh, String> {
    let mut inp = In::open(path)?;
    let h: MeshFileHeader = inp.header(MESH_MAGIC, "mesh")?;
    let items: Option<u64> = h.cell_zones.iter().chain(&h.face_zones).try_fold(0u64, |a, z| a.checked_add(z.items as u64));
    let words = [Some(h.faces as u64), Some(h.face_points as u64), Some(h.faces as u64), Some(h.internal_faces as u64), items].into_iter().try_fold(0u64, |a, n| a.checked_add(n?));
    let body = words.and_then(|w| w.checked_mul(4)).and_then(|w| w.checked_add((h.points as u64).checked_mul(24)?));
    inp.expect(body.ok_or_else(|| inp.damaged("its header gives sizes too large for any file"))?)?;
    let p = inp.values(3 * h.points, ValueType::F64)?;
    let sizes = inp.u32s(h.faces)?;
    let flat = inp.u32s(h.face_points)?;
    if sizes.iter().sum::<usize>() != flat.len() {
        return Err(inp.damaged("its faces do not add up to its face points"));
    }
    let owner = inp.u32s(h.faces)?;
    let neighbour = inp.u32s(h.internal_faces)?;
    let mut zones = Vec::with_capacity(h.cell_zones.len() + h.face_zones.len());
    for z in h.cell_zones.iter().chain(&h.face_zones) {
        zones.push(ItemZone { name: z.name.clone(), items: inp.u32s(z.items)? });
    }
    inp.checksum()?;
    let mut faces = Vec::with_capacity(sizes.len());
    let mut at = 0;
    for n in sizes {
        faces.push(flat[at..at + n].to_vec());
        at += n;
    }
    let patches = h.patches.into_iter().map(|p| Patch { kind: PatchKind::from_foam(&p.kind), name: p.name, start: p.start, len: p.len }).collect();
    let mut m = PolyMesh::new(p.as_chunks::<3>().0.to_vec(), faces, owner, neighbour, patches).map_err(|e| inp.damaged(&e.to_string()))?;
    if m.n_cells() != h.cells {
        return Err(inp.damaged(&format!("its faces make {} cells, its header says {}", m.n_cells(), h.cells)));
    }
    let face_zones = zones.split_off(h.cell_zones.len());
    if zones.iter().any(|z| z.items.iter().any(|c| *c >= m.n_cells())) || face_zones.iter().any(|z| z.items.iter().any(|f| *f >= m.n_faces())) {
        return Err(inp.damaged("a zone lists a cell or face the mesh does not have"));
    }
    (m.cell_zones, m.face_zones) = (zones, face_zones);
    Ok(m)
}

/// A mesh file read once and shared while any snapshot holds it, so browsing the time steps of
/// a run reads its mesh once. A file changed on disk since is read again.
fn cached_mesh(path: &Path) -> Result<Arc<PolyMesh>, String> {
    type Cache = Mutex<HashMap<PathBuf, (Weak<PolyMesh>, u64, Option<SystemTime>)>>;
    static CACHE: OnceLock<Cache> = OnceLock::new();
    let key = path.canonicalize().unwrap_or_else(|_| path.to_path_buf());
    let stamp = std::fs::metadata(path).map(|m| (m.len(), m.modified().ok())).ok();
    let cache = CACHE.get_or_init(Default::default);
    if let (Some((len, time)), Ok(c)) = (stamp, cache.lock()) {
        if let Some(m) = c.get(&key).filter(|e| e.1 == len && e.2 == time).and_then(|e| e.0.upgrade()) {
            return Ok(m);
        }
    }
    let m = Arc::new(read_mesh(path)?);
    if let (Some((len, time)), Ok(mut c)) = (stamp, cache.lock()) {
        c.retain(|_, e| e.0.strong_count() > 0);
        c.insert(key, (Arc::downgrade(&m), len, time));
    }
    Ok(m)
}

// ---------------------------------------------------------------- bytes

fn invalid(m: String) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidInput, m)
}

/// Write `path` through a temporary file, so it appears complete or not at all.
fn write_atomically(path: &Path, f: impl FnOnce(&mut Out) -> std::io::Result<()>) -> std::io::Result<()> {
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    let r = Out::create(&tmp).and_then(|mut out| {
        f(&mut out)?;
        out.finish()?;
        move_into_place(&tmp, path, PATIENCE)
    });
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r
}

/// A 64-bit hash of a stream of bytes or numbers: names mesh files after their content and finds
/// damaged files. Each 8-byte word goes through a rotation, an exclusive or and a multiplication
/// by an odd number, each one to one, so changing any one word always changes the result.
#[derive(Clone)]
struct Hash {
    h: u64,
    tail: [u8; 8],
    n: usize,
    len: u64,
}

impl Hash {
    fn new() -> Hash {
        Hash { h: 0x243F_6A88_85A3_08D3, tail: [0; 8], n: 0, len: 0 }
    }

    fn word(&mut self, w: u64) {
        self.h = (self.h.rotate_left(5) ^ w).wrapping_mul(0x517C_C1B7_2722_0A95);
    }

    /// One number (for hashes of numbers only, not mixed with [`Hash::bytes`]).
    fn num(&mut self, x: u64) {
        self.len += 8;
        self.word(x);
    }

    fn text(&mut self, s: &str) {
        self.num(s.len() as u64);
        s.bytes().for_each(|b| self.num(b as u64));
    }

    fn bytes(&mut self, mut b: &[u8]) {
        self.len += b.len() as u64;
        if self.n > 0 {
            let k = (8 - self.n).min(b.len());
            self.tail[self.n..self.n + k].copy_from_slice(&b[..k]);
            self.n += k;
            b = &b[k..];
            if self.n < 8 {
                return;
            }
            self.word(u64::from_le_bytes(self.tail));
            self.n = 0;
        }
        let (words, rest) = b.as_chunks::<8>();
        for w in words {
            self.word(u64::from_le_bytes(*w));
        }
        self.tail[..rest.len()].copy_from_slice(rest);
        self.n = rest.len();
    }

    fn finish(&self) -> u64 {
        let mut s = self.clone();
        if s.n > 0 {
            s.tail[s.n..].fill(0);
            s.word(u64::from_le_bytes(s.tail));
        }
        s.word(self.len);
        // splitmix64's finaliser spreads every bit over the whole result
        let mut x = s.h;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^ (x >> 31)
    }
}

/// A file being written, with the checksum of what went into it.
struct Out {
    w: BufWriter<File>,
    hash: Hash,
    buf: Vec<u8>,
}

impl Out {
    fn create(path: &Path) -> std::io::Result<Out> {
        Ok(Out { w: BufWriter::with_capacity(CHUNK, File::create(path)?), hash: Hash::new(), buf: Vec::with_capacity(CHUNK + 8) })
    }

    fn bytes(&mut self, b: &[u8]) -> std::io::Result<()> {
        self.hash.bytes(b);
        self.w.write_all(b)
    }

    /// Magic, version and the JSON header.
    fn start(&mut self, magic: &[u8; 4], header: &[u8]) -> std::io::Result<()> {
        self.bytes(magic)?;
        self.bytes(&VERSION.to_le_bytes())?;
        self.bytes(&(header.len() as u64).to_le_bytes())?;
        self.bytes(header)
    }

    /// Write what `f` puts in the buffer, a chunk at a time.
    fn chunked<T>(&mut self, items: impl IntoIterator<Item = T>, mut f: impl FnMut(&mut Vec<u8>, T) -> std::io::Result<()>) -> std::io::Result<()> {
        let mut buf = std::mem::take(&mut self.buf);
        buf.clear();
        let mut r = Ok(());
        for x in items {
            r = f(&mut buf, x);
            if r.is_err() {
                break;
            }
            if buf.len() >= CHUNK {
                r = self.bytes(&buf);
                buf.clear();
                if r.is_err() {
                    break;
                }
            }
        }
        if r.is_ok() {
            r = self.bytes(&buf);
        }
        buf.clear();
        self.buf = buf;
        r
    }

    fn values(&mut self, v: impl IntoIterator<Item = f64>, vt: ValueType) -> std::io::Result<()> {
        self.chunked(v, |b, x| {
            match vt {
                ValueType::F32 => b.extend_from_slice(&(x as f32).to_le_bytes()),
                ValueType::F64 => b.extend_from_slice(&x.to_le_bytes()),
            }
            Ok(())
        })
    }

    fn u32s(&mut self, v: impl IntoIterator<Item = usize>) -> std::io::Result<()> {
        self.chunked(v, |b, x| {
            let x = u32::try_from(x).map_err(|_| invalid(format!("the mesh is too large for a post file ({x} does not fit in 32 bits)")))?;
            b.extend_from_slice(&x.to_le_bytes());
            Ok(())
        })
    }

    /// One byte per cell; cells the mask does not reach are active.
    fn mask(&mut self, mask: &[CellType], cells: usize) -> std::io::Result<()> {
        self.chunked(0..cells, |b, c| {
            b.push(mask.get(c).copied().unwrap_or_default() as u8);
            Ok(())
        })
    }

    fn finish(mut self) -> std::io::Result<()> {
        let h = self.hash.finish();
        self.w.write_all(&h.to_le_bytes())?;
        self.w.flush()
    }
}

/// A file being read, with the checksum of what came out of it and the bytes still to come, so
/// sizes are checked before anything is allocated.
struct In {
    r: BufReader<File>,
    hash: Hash,
    left: u64,
    name: String,
}

impl In {
    fn open(path: &Path) -> Result<In, String> {
        let name = path.file_name().map_or_else(|| path.display().to_string(), |n| n.to_string_lossy().into_owned());
        let f = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let left = f.metadata().map_err(|e| format!("{}: {e}", path.display()))?.len();
        Ok(In { r: BufReader::with_capacity(CHUNK, f), hash: Hash::new(), left, name })
    }

    fn short(&self) -> String {
        format!("{} is cut short: it ends before all of its data (was it written while the disk was full, or copied only in part?)", self.name)
    }

    fn damaged(&self, what: &str) -> String {
        format!("{} is damaged: {what}", self.name)
    }

    fn exact(&mut self, buf: &mut [u8]) -> Result<(), String> {
        if buf.len() as u64 > self.left || self.r.read_exact(buf).is_err() {
            return Err(self.short());
        }
        self.left -= buf.len() as u64;
        self.hash.bytes(buf);
        Ok(())
    }

    fn word<const N: usize>(&mut self) -> Result<[u8; N], String> {
        let mut b = [0u8; N];
        self.exact(&mut b)?;
        Ok(b)
    }

    /// Magic, version and the JSON header.
    fn header<T: DeserializeOwned>(&mut self, magic: &[u8; 4], what: &str) -> Result<T, String> {
        if self.left < 16 || self.word::<4>()? != *magic {
            return Err(format!("{} is not a FluidCraft {what} file", self.name));
        }
        let v = u32::from_le_bytes(self.word()?);
        if v > VERSION {
            return Err(format!("{} was written by a newer FluidCraft (format {v}; this one reads up to {VERSION}): update FluidCraft to open it", self.name));
        }
        if v == 0 {
            return Err(self.damaged("its format version is 0"));
        }
        let n = u64::from_le_bytes(self.word()?);
        if n > self.left {
            return Err(self.short());
        }
        let mut b = vec![0u8; n as usize];
        self.exact(&mut b)?;
        serde_json::from_slice(&b).map_err(|e| self.damaged(&format!("its header cannot be read ({e})")))
    }

    /// The rest of the file must be `body` bytes and the checksum.
    fn expect(&self, body: u64) -> Result<(), String> {
        match self.left.checked_sub(8) {
            Some(l) if l == body => Ok(()),
            Some(l) if l > body => Err(self.damaged("it is longer than its header says")),
            _ => Err(self.short()),
        }
    }

    fn checksum(&mut self) -> Result<(), String> {
        let want = self.hash.finish();
        let mut b = [0u8; 8];
        if self.left != 8 || self.r.read_exact(&mut b).is_err() {
            return Err(self.short());
        }
        self.left = 0;
        if u64::from_le_bytes(b) != want {
            return Err(self.damaged("its checksum does not match its contents"));
        }
        Ok(())
    }

    /// Read `n` items of `size` bytes, converting each with `f`.
    fn items<T>(&mut self, n: usize, size: usize, f: impl Fn(&[u8]) -> T) -> Result<Vec<T>, String> {
        let total = (n as u64).checked_mul(size as u64).filter(|t| *t <= self.left).ok_or_else(|| self.short())?;
        let mut out = Vec::with_capacity(n);
        let mut buf = vec![0u8; CHUNK.min(total as usize)];
        let mut left = n;
        while left > 0 {
            let k = left.min(CHUNK / size);
            let b = &mut buf[..k * size];
            self.exact(b)?;
            out.extend(b.chunks_exact(size).map(&f));
            left -= k;
        }
        Ok(out)
    }

    fn values(&mut self, n: usize, vt: ValueType) -> Result<Vec<f64>, String> {
        match vt {
            ValueType::F32 => self.items(n, 4, |b| f32::from_le_bytes(b.try_into().unwrap()) as f64),
            ValueType::F64 => self.items(n, 8, |b| f64::from_le_bytes(b.try_into().unwrap())),
        }
    }

    fn u32s(&mut self, n: usize) -> Result<Vec<usize>, String> {
        self.items(n, 4, |b| u32::from_le_bytes(b.try_into().unwrap()) as usize)
    }

    fn mask(&mut self, cells: usize) -> Result<Vec<CellType>, String> {
        let codes = self.items(cells, 1, |b| b[0])?;
        let all = [CellType::Active, CellType::Solid, CellType::Hole, CellType::Fringe, CellType::Orphan];
        codes.into_iter().map(|c| all.get(c as usize).copied().ok_or_else(|| self.damaged(&format!("unknown cell type {c}")))).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fluidcraft-post-io-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    /// Values that are not exact in f32.
    fn ramp(n: usize, k: f64) -> Vec<f64> {
        (0..n).map(|i| (i as f64 + k) / 3.0).collect()
    }

    fn lattice_set() -> FieldSet {
        let mesh = ZoneMesh::Lattice { dims: [3, 2, 2], origin: [-0.5, 0.25, 1.0], spacing: 0.125 };
        let mut mask = vec![CellType::Active; 12];
        (mask[3], mask[7], mask[11]) = (CellType::Solid, CellType::Hole, CellType::Fringe);
        let fields = vec![
            Field::new("Velocity", "m/s", FieldKind::Vector, ramp(36, 1.0)),
            Field::new("Pressure", "Pa", FieldKind::Scalar, ramp(12, -7.0)),
            Field::new("Velocity gradient", "1/s", FieldKind::Tensor, ramp(108, 0.5)),
        ];
        let transform = Transform { rotation: [0.6, 0.8, 0.0, 0.0], translation: [1.0, 2.0, 3.0] };
        let zone = Zone { name: "Tunnel".into(), mesh, transform, mask: Arc::new(mask), fields };
        let reference = Reference { density: 998.0, speed: 2.5, pressure: 1.0, viscosity: 1e-6, length: 0.3, area: 0.07 };
        FieldSet { zones: vec![zone], time: 0.125, steady: false, step: 400, reference, revision: 7, particles: None }
    }

    fn poly_mesh(shift: f64) -> PolyMesh {
        let mut m = BlockMesh::new([4, 2, 2], [0.0; 3], [2.0, 1.0, 1.0]).shape(CellShape::Poly).build().unwrap();
        if shift != 0.0 {
            m.set_points(m.points().iter().map(|p| [p[0] + shift, p[1], p[2] - shift]).collect());
        }
        m.cell_zones.push(ItemZone { name: "Porous".into(), items: vec![0, 2] });
        m.face_zones.push(ItemZone { name: "Screen".into(), items: vec![1] });
        m
    }

    fn poly_set(mesh: Arc<PolyMesh>, step: u64) -> FieldSet {
        let n = mesh.n_cells();
        let mut mask = vec![CellType::Active; n];
        mask[1] = CellType::Orphan;
        let fields = vec![Field::new("Water fraction", "", FieldKind::Scalar, ramp(n, step as f64)), Field::new("Velocity", "m/s", FieldKind::Vector, ramp(3 * n, 2.0))];
        let zone = Zone { name: "Fluid".into(), mesh: ZoneMesh::Poly(mesh), transform: Transform::default(), mask: Arc::new(mask), fields };
        FieldSet { zones: vec![zone], time: step as f64 * 1e-3, step, ..Default::default() }
    }

    /// Everything but the values matches; the values compare with `same`.
    fn assert_same(a: &FieldSet, b: &FieldSet, same: impl Fn(f64, f64) -> bool) {
        assert_eq!((a.step, a.time, a.reference), (b.step, b.time, b.reference));
        assert_eq!(a.zones.len(), b.zones.len());
        for (x, y) in a.zones.iter().zip(&b.zones) {
            assert_eq!((&x.name, x.transform, &x.mask), (&y.name, y.transform, &y.mask));
            match (&x.mesh, &y.mesh) {
                (ZoneMesh::Lattice { dims, origin, spacing }, ZoneMesh::Lattice { dims: d, origin: o, spacing: s }) => assert_eq!((dims, origin, spacing), (d, o, s)),
                (ZoneMesh::Poly(m), ZoneMesh::Poly(n)) => {
                    assert_eq!((m.points(), m.owner(), m.neighbour(), m.patches()), (n.points(), n.owner(), n.neighbour(), n.patches()));
                    assert!(m.faces().eq(n.faces()));
                    assert_eq!((&m.cell_zones, &m.face_zones), (&n.cell_zones, &n.face_zones));
                    assert_eq!(m.cell_centres(), n.cell_centres());
                }
                _ => panic!("the mesh kind changed"),
            }
            assert_eq!(x.fields.len(), y.fields.len());
            for (f, g) in x.fields.iter().zip(&y.fields) {
                assert_eq!((&f.name, &f.unit, f.kind, f.values.len()), (&g.name, &g.unit, g.kind, g.values.len()));
                assert!(f.values.iter().zip(g.values.iter()).all(|(u, v)| same(*u, *v)), "{}", f.name);
            }
        }
    }

    #[test]
    fn a_lattice_zone_round_trips_in_f64_and_f32() {
        let dir = tmp("lattice");
        let set = lattice_set();
        let p = write(&dir, &set, ValueType::F64).unwrap();
        assert_eq!(p, dir.join("000400.fcpf"));
        let back = read(&p).unwrap();
        assert_same(&set, &back, |a, b| a == b);
        assert!(back.revision > 0 && read(&p).unwrap().revision > back.revision, "every read is a new revision");
        let h = read_header(&p).unwrap();
        assert_eq!((h.step, h.values, h.zones[0].fields[2].kind), (400, ValueType::F64, KindName::Tensor));
        assert_eq!(h.zones[0].mesh, MeshHeader::Lattice { dims: [3, 2, 2], origin: [-0.5, 0.25, 1.0], spacing: 0.125 });

        let p32 = write(&dir.join("f32"), &set, ValueType::F32).unwrap();
        assert!(std::fs::metadata(&p32).unwrap().len() < std::fs::metadata(&p).unwrap().len());
        let back = read(&p32).unwrap();
        assert_same(&set, &back, |a, b| (a as f32) as f64 == b);
        assert!(back.zones[0].fields[1].values.iter().zip(set.zones[0].fields[1].values.iter()).any(|(a, b)| a != b), "f32 rounds");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_post_file_keeps_that_the_run_was_steady() {
        let dir = tmp("steady");
        for steady in [false, true] {
            let set = FieldSet { steady, ..lattice_set() };
            assert_eq!(read(&write(&dir, &set, ValueType::F32).unwrap()).unwrap().steady, steady);
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn time_steps_share_one_mesh_file() {
        let dir = tmp("poly");
        let mesh = Arc::new(poly_mesh(0.0));
        let a = write(&dir, &poly_set(mesh.clone(), 10), ValueType::F64).unwrap();
        let b = write(&dir, &poly_set(mesh.clone(), 20), ValueType::F32).unwrap();
        let files = |ext: &str| std::fs::read_dir(&dir).unwrap().flatten().filter(|e| e.path().extension().is_some_and(|x| x == ext)).count();
        assert_eq!((files("fcpf"), files("fcpm"), files("tmp")), (2, 1, 0));
        let (ra, rb) = (read(&a).unwrap(), read(&b).unwrap());
        assert_same(&poly_set(mesh.clone(), 10), &ra, |x, y| x == y);
        assert_same(&poly_set(mesh.clone(), 20), &rb, |x, y| (x as f32) as f64 == y);
        let (ZoneMesh::Poly(ma), ZoneMesh::Poly(mb)) = (&ra.zones[0].mesh, &rb.zones[0].mesh) else { panic!() };
        assert!(Arc::ptr_eq(ma, mb), "the mesh is read once for both time steps");
        assert_eq!(read_header(&a).unwrap().zones[0].mesh, MeshHeader::Poly { file: store_mesh(&dir, &mesh).unwrap().0, points: mesh.n_points(), moved_points: false });

        // a moved mesh keeps the mesh file and stores its points with the time step
        let moved = Arc::new(poly_mesh(0.25));
        let c = write(&dir, &poly_set(moved.clone(), 30), ValueType::F32).unwrap();
        assert_eq!(files("fcpm"), 1);
        let MeshHeader::Poly { moved_points, .. } = &read_header(&c).unwrap().zones[0].mesh else { panic!() };
        assert!(moved_points);
        assert_same(&poly_set(moved, 30), &read(&c).unwrap(), |x, y| (x as f32) as f64 == y);
        assert_same(&poly_set(mesh, 10), &read(&a).unwrap(), |x, y| x == y);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn damaged_and_foreign_files_give_errors() {
        let dir = tmp("damaged");
        let p = write(&dir, &poly_set(Arc::new(poly_mesh(0.0)), 5), ValueType::F32).unwrap();
        let good = std::fs::read(&p).unwrap();
        let bad = dir.join("bad.fcpf");
        let check = |bytes: &[u8], want: &str| {
            std::fs::write(&bad, bytes).unwrap();
            let e = read(&bad).unwrap_err();
            assert!(e.contains("bad.fcpf") && e.contains(want), "{want}: {e}");
        };
        for n in 0..good.len() {
            std::fs::write(&bad, &good[..n]).unwrap();
            let e = read(&bad).unwrap_err();
            assert!(e.contains("cut short") || e.contains("not a FluidCraft post file") || e.contains("damaged"), "{n}: {e}");
        }
        let mut flipped = good.clone();
        let at = good.len() - 20;
        flipped[at] ^= 0x10;
        check(&flipped, "checksum");
        check(&[good.as_slice(), b"extra".as_slice()].concat(), "longer than its header says");
        check(b"PK\x03\x04 a zip file, not a post file", "not a FluidCraft post file");
        let mut newer = good.clone();
        newer[4] = 9;
        check(&newer, "newer FluidCraft");
        // the mesh file is damaged: the time step cannot be read either
        let mesh = std::fs::read_dir(&dir).unwrap().flatten().map(|e| e.path()).find(|p| p.extension().is_some_and(|x| x == "fcpm")).unwrap();
        let mut m = std::fs::read(&mesh).unwrap();
        let at = m.len() / 2;
        m[at] ^= 1;
        std::fs::write(&mesh, &m).unwrap();
        assert!(read(&p).unwrap_err().contains("damaged"));
        std::fs::remove_file(&mesh).unwrap();
        assert!(read(&p).unwrap_err().contains(".fcpm"));
        assert!(read(&dir.join("missing.fcpf")).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Its place can be taken: by a folder of its name, or on Windows by a program that has the old file open.
    #[test]
    fn a_file_that_finds_no_place_leaves_nothing_beside_it() {
        let d = tmp("no-place");
        let path = d.join("flow.fcpost");
        std::fs::create_dir_all(path.join("in the way")).unwrap();
        assert!(write_atomically(&path, |_| Ok(())).is_err());
        assert_eq!(std::fs::read_dir(&d).unwrap().map(|e| e.unwrap().file_name()).collect::<Vec<_>>(), ["flow.fcpost"]);
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn hashes_see_every_change() {
        let mut a = Hash::new();
        a.bytes(b"0123456789abcdefXYZ");
        let mut b = Hash::new();
        for chunk in b"0123456789abcdefXYZ".chunks(3) {
            b.bytes(chunk);
        }
        assert_eq!(a.finish(), b.finish(), "the same bytes in any pieces");
        let mut c = Hash::new();
        c.bytes(b"0123456789abcdefXYz");
        assert_ne!(a.finish(), c.finish());
        assert_ne!(topology_hash(&poly_mesh(0.0)), topology_hash(&BlockMesh::new([4, 2, 2], [0.0; 3], [2.0, 1.0, 1.0]).build().unwrap()));
        assert_eq!(topology_hash(&poly_mesh(0.0)), topology_hash(&poly_mesh(0.5)), "moving points keeps the topology");
        assert_ne!(points_hash(&poly_mesh(0.0)), points_hash(&poly_mesh(0.5)));
    }
}
