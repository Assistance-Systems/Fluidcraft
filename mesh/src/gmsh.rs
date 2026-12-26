//! Gmsh `.msh` files, ASCII formats 2.2 and 4.1, linear elements.
//!
//! Volume elements (tetrahedra, hexahedra, prisms, pyramids) become cells. Surface elements
//! (triangles, quadrilaterals) that carry a physical group name label the boundary faces they
//! cover; the physical name becomes the patch name. Boundary faces without a label go into a
//! patch called `defaultFaces`.
//!
//! A file with only surface elements is a 2D mesh: it is extruded one cell in z, the line
//! elements' physical groups become the side patches and the front and back become one
//! `frontAndBack` patch of kind `Empty`.
//!
//! A patch whose name starts with `wall` or contains `wall` gets the kind `Wall`; names
//! containing `symmetry` get `Symmetry`; everything else is `Patch`. The case file can
//! override this.

use crate::build::{build, PatchSpec};
use crate::geom::V3;
use crate::{MeshError, PatchKind, PolyMesh};
use std::collections::HashMap;
use std::path::Path;

struct Element {
    kind: u32,
    nodes: Vec<usize>,
    physical: Option<i64>,
}

struct Raw {
    nodes: HashMap<usize, V3>,
    elements: Vec<Element>,
    /// (dimension, physical tag) -> name
    names: HashMap<(u32, i64), String>,
}

/// Read a Gmsh mesh. `thickness` is the extrusion depth used if the file is 2D. The cells are
/// renumbered when their order in the file scatters neighbours ([`crate::renumber::if_better`]).
pub fn read(path: &Path, thickness: f64) -> Result<PolyMesh, MeshError> {
    let bytes =
        std::fs::read(path).map_err(|e| MeshError::Io(format!("{}: {e}", path.display())))?;
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
    if let Some(msg) = foreign_format(&bytes[..bytes.len().min(HEAD)], ext) {
        return Err(MeshError::Parse(msg));
    }
    let text = String::from_utf8(bytes).map_err(|_| {
        MeshError::Parse(format!(
            "{} is not a text file. {SUPPORTED}",
            path.display()
        ))
    })?;
    // the cells in an order that keeps neighbours' numbers close, when the file's order does not
    crate::renumber::if_better(parse(&text, thickness)?)
}

/// How many bytes of a file's start the format check looks at.
const HEAD: usize = 512;

/// What FluidCraft reads, as the last sentence of the messages about files it cannot read.
const SUPPORTED: &str = "FluidCraft reads Gmsh (.msh, text format 2.2 or 4.1) and OpenFOAM polyMesh folders for now. Convert it with a mesh converter (for example Gmsh or meshio) or let FluidCraft mesh the geometry itself.";

/// Check the start of the file `path` (any extension) for a mesh format FluidCraft does not read.
/// `Err` has the message to show; a file that cannot be opened passes (the reader reports that).
pub fn check_format(path: &Path) -> Result<(), MeshError> {
    use std::io::Read;
    let mut head = Vec::with_capacity(HEAD);
    if let Ok(f) = std::fs::File::open(path) {
        let _ = f.take(HEAD as u64).read_to_end(&mut head);
    }
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
    foreign_format(&head, ext).map_or(Ok(()), |m| Err(MeshError::Parse(m)))
}

/// Recognise, from the first bytes of a file and its extension, a mesh format FluidCraft does not
/// read, and say so in plain words. `None` for a file that may be a Gmsh text file.
pub fn foreign_format(head: &[u8], ext: &str) -> Option<String> {
    let ext = ext.to_ascii_lowercase();
    let this = |what: &str| Some(format!("This looks like {what}. {SUPPORTED}"));
    if head.starts_with(b"\x89HDF\r\n\x1a\n")
        || head.windows(12).take(64).any(|w| w == b"ADF Database")
        || ext == "cgns"
    {
        return this("a CGNS file");
    }
    if matches!(ext.as_str(), "ccm" | "ccmg" | "sim") {
        return this("a STAR-CCM+ file");
    }
    let text = String::from_utf8_lossy(head);
    let first = text
        .lines()
        .map(str::trim)
        .find(|l| !l.is_empty())
        .unwrap_or("");
    if first == "$MeshFormat" {
        // "version file-type data-size": file-type 1 is binary
        let l = text
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .nth(1)
            .unwrap_or("");
        if l.split_whitespace().nth(1) == Some("1") {
            return Some("This is a binary Gmsh file. FluidCraft reads Gmsh (.msh) in text format 2.2 or 4.1 only. Save it again as text (in Gmsh, untick Binary when saving the mesh), or let FluidCraft mesh the geometry itself.".into());
        }
        return None;
    }
    // Fluent mesh and case files are text made of numbered sections: (0 "comment"), (2 3), (10 ...)
    if let Some(rest) = first.strip_prefix('(') {
        let digits = rest.chars().take_while(char::is_ascii_digit).count();
        if digits > 0 && (rest.len() == digits || rest[digits..].starts_with([' ', '\t', '"'])) {
            return this("a Fluent mesh");
        }
    }
    None
}

pub fn parse(text: &str, thickness: f64) -> Result<PolyMesh, MeshError> {
    let raw = parse_raw(text)?;
    to_mesh(raw, thickness)
}

fn elem_dim(kind: u32) -> Option<u32> {
    match kind {
        15 => Some(0),
        1 => Some(1),
        2 | 3 => Some(2),
        4..=7 => Some(3),
        _ => None,
    }
}

fn elem_nodes(kind: u32) -> usize {
    match kind {
        15 => 1,
        1 => 2,
        2 => 3,
        3 => 4,
        4 => 4,
        5 => 8,
        6 => 6,
        7 => 5,
        _ => 0,
    }
}

/// The lines of the file that are not blank, with their numbers so that an error can say where it
/// is. What the file says about itself (how many nodes follow, how many numbers a line has) is
/// never taken on trust: a damaged file ends in an error, not in a crash.
struct Lines<'a> {
    rest: std::str::Lines<'a>,
    /// The line taken last, counted from 1.
    at: usize,
    /// Bytes in the file: no list in it can have more entries.
    size: usize,
}

impl<'a> Lines<'a> {
    fn new(text: &'a str) -> Lines<'a> {
        Lines { rest: text.lines(), at: 0, size: text.len() }
    }

    fn next(&mut self) -> Option<&'a str> {
        loop {
            let l = self.rest.next()?.trim();
            self.at += 1;
            if !l.is_empty() {
                return Some(l);
            }
        }
    }

    /// An error at the line taken last.
    fn bad(&self, why: &str) -> MeshError {
        MeshError::Parse(format!("line {}: {why}", self.at))
    }

    /// The next line of the list of `what`.
    fn take(&mut self, what: &str) -> Result<&'a str, MeshError> {
        match self.next() {
            Some(l) if l.starts_with('$') => Err(self.bad(&format!("the list of {what} has fewer entries than the file says"))),
            Some(l) => Ok(l),
            None => Err(MeshError::Parse(format!("the file ends inside its list of {what}, so it is cut short. Save or copy it again"))),
        }
    }

    fn int(&self, s: &str) -> Result<i64, MeshError> {
        s.parse().map_err(|_| self.bad(&format!("expected a whole number, found {s}")))
    }

    fn coordinate(&self, s: &str) -> Result<f64, MeshError> {
        s.parse().ok().filter(|x: &f64| x.is_finite()).ok_or_else(|| self.bad(&format!("expected a coordinate, found {s}")))
    }

    /// The next line of the list of `what` as whole numbers, at least `least` of them.
    fn ints(&mut self, what: &str, least: usize) -> Result<Vec<i64>, MeshError> {
        let l = self.take(what)?;
        let v = l.split_whitespace().map(|s| self.int(s)).collect::<Result<Vec<_>, _>>()?;
        if v.len() < least {
            return Err(self.bad(&format!("{} numbers in the list of {what}, where at least {least} belong", v.len())));
        }
        Ok(v)
    }

    /// The number at the start of the next line, which says how many `what` follow.
    fn count(&mut self, what: &str) -> Result<usize, MeshError> {
        let n = self.ints(what, 1)?[0];
        self.checked_count(n, what)
    }

    /// `n` as the count of `what`, when the file has room for that many.
    fn checked_count(&self, n: i64, what: &str) -> Result<usize, MeshError> {
        usize::try_from(n).ok().filter(|&n| n <= self.size).ok_or_else(|| self.bad(&format!("{n} {what} cannot be in this file")))
    }
}

/// The first three words of a node's line, as its coordinates.
fn node(lines: &Lines, words: &[&str]) -> Result<V3, MeshError> {
    let &[x, y, z, ..] = words else { return Err(lines.bad("a node needs three coordinates")) };
    Ok([lines.coordinate(x)?, lines.coordinate(y)?, lines.coordinate(z)?])
}

/// The node numbers of an element.
fn tags(numbers: &[i64]) -> Vec<usize> {
    numbers.iter().map(|&x| x as usize).collect()
}

fn parse_raw(text: &str) -> Result<Raw, MeshError> {
    let mut lines = Lines::new(text);
    let mut version = 0.0;
    let mut raw = Raw {
        nodes: HashMap::new(),
        elements: Vec::new(),
        names: HashMap::new(),
    };
    // Format 4: physical tags of each entity, keyed by (dim, entity tag).
    let mut entity_phys: HashMap<(u32, i64), i64> = HashMap::new();
    let perr = |s: &str| MeshError::Parse(s.to_string());

    while let Some(line) = lines.next() {
        match line {
            "$MeshFormat" => {
                let mut f = lines.take("format numbers")?.split_whitespace();
                let v = f.next().unwrap_or("");
                version = v.parse().map_err(|_| lines.bad(&format!("expected the format version, found {v}")))?;
                if f.next() != Some("0") {
                    return Err(perr("This is a binary Gmsh file. FluidCraft reads Gmsh (.msh) in text format 2.2 or 4.1 only. Save it again as text (in Gmsh, untick Binary when saving the mesh), or let FluidCraft mesh the geometry itself."));
                }
                if !(2.0..3.0).contains(&version) && !(4.0..5.0).contains(&version) {
                    return Err(perr(&format!("unsupported .msh version {version}; use 2.2 or 4.1")));
                }
            }
            "$PhysicalNames" => {
                for _ in 0..lines.count("physical names")? {
                    let l = lines.take("physical names")?;
                    let mut it = l.splitn(3, char::is_whitespace);
                    let dim = lines.int(it.next().unwrap_or(""))? as u32;
                    let tag = lines.int(it.next().unwrap_or("").trim())?;
                    let name = it.next().unwrap_or("").trim().trim_matches('"').to_string();
                    raw.names.insert((dim, tag), name);
                }
            }
            "$Entities" if version >= 4.0 => {
                let counts = lines.ints("entities", 1)?;
                let counts = counts.iter().map(|&n| lines.checked_count(n, "entities")).collect::<Result<Vec<_>, _>>()?;
                for (dim, n) in counts.into_iter().enumerate() {
                    for _ in 0..n {
                        let f: Vec<&str> = lines.take("entities")?.split_whitespace().collect();
                        // points: tag x y z nPhys …; others: tag minx miny minz maxx maxy maxz nPhys …
                        let at = if dim == 0 { 4 } else { 7 };
                        let word = |k: usize| f.get(k).copied().ok_or_else(|| lines.bad("an entity with too few numbers"));
                        let tag = lines.int(word(0)?)?;
                        if lines.int(word(at)?)? > 0 {
                            entity_phys.insert((dim as u32, tag), lines.int(word(at + 1)?)?);
                        }
                    }
                }
            }
            "$Nodes" => {
                if version >= 4.0 {
                    for _ in 0..lines.count("nodes")? {
                        let b = lines.ints("nodes", 4)?;
                        if b[2] != 0 {
                            return Err(perr("parametric nodes are not supported"));
                        }
                        let n = lines.checked_count(b[3], "nodes")?;
                        let mut tags = Vec::with_capacity(n);
                        for _ in 0..n {
                            let l = lines.take("nodes")?;
                            tags.push(lines.int(l)? as usize);
                        }
                        for t in tags {
                            let c: Vec<&str> = lines.take("nodes")?.split_whitespace().collect();
                            raw.nodes.insert(t, node(&lines, &c)?);
                        }
                    }
                } else {
                    for _ in 0..lines.count("nodes")? {
                        let f: Vec<&str> = lines.take("nodes")?.split_whitespace().collect();
                        raw.nodes.insert(lines.int(f[0])? as usize, node(&lines, &f[1..])?);
                    }
                }
            }
            "$Elements" => {
                if version >= 4.0 {
                    for _ in 0..lines.count("elements")? {
                        let b = lines.ints("elements", 4)?;
                        let (dim, etag, kind, n) = (b[0] as u32, b[1], b[2] as u32, b[3]);
                        let phys = entity_phys.get(&(dim, etag)).copied();
                        for _ in 0..lines.checked_count(n, "elements")? {
                            let f = lines.ints("elements", 1)?;
                            push_element(&mut raw, kind, tags(&f[1..]), phys).map_err(|e| lines.bad(&e))?;
                        }
                    }
                } else {
                    for _ in 0..lines.count("elements")? {
                        let f = lines.ints("elements", 3)?;
                        let kind = f[1] as u32;
                        let (Some(t), Some(nodes)) = (f.get(3..), usize::try_from(f[2]).ok().and_then(|n| f.get(3..)?.get(n..))) else {
                            return Err(lines.bad(&format!("an element says it has {} tags, and the line ends before them", f[2])));
                        };
                        let phys = t.first().copied().filter(|&p| f[2] > 0 && p != 0);
                        push_element(&mut raw, kind, tags(nodes), phys).map_err(|e| lines.bad(&e))?;
                    }
                }
            }
            _ => {}
        }
    }
    if version == 0.0 {
        return Err(perr(&format!("no $MeshFormat section, so this is not a Gmsh text file. {SUPPORTED}")));
    }
    Ok(raw)
}

fn push_element(raw: &mut Raw, kind: u32, nodes: Vec<usize>, physical: Option<i64>) -> Result<(), String> {
    if elem_dim(kind).is_none() {
        return Err(format!("element type {kind} is not supported (only linear lines, triangles, quads, tetrahedra, hexahedra, prisms and pyramids)"));
    }
    if nodes.len() != elem_nodes(kind) {
        return Err(format!("element type {kind} with {} nodes", nodes.len()));
    }
    raw.elements.push(Element { kind, nodes, physical });
    Ok(())
}

/// Faces of a volume element, as indices into its node list.
fn local_faces(kind: u32) -> &'static [&'static [usize]] {
    match kind {
        4 => &[&[0, 2, 1], &[0, 1, 3], &[0, 3, 2], &[1, 2, 3]],
        5 => &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
        6 => &[&[0, 2, 1], &[3, 4, 5], &[0, 1, 4, 3], &[1, 2, 5, 4], &[2, 0, 3, 5]],
        7 => &[&[0, 3, 2, 1], &[0, 1, 4], &[1, 2, 4], &[2, 3, 4], &[3, 0, 4]],
        _ => &[],
    }
}

fn kind_for_name(name: &str) -> PatchKind {
    let l = name.to_ascii_lowercase();
    if l.contains("wall") {
        PatchKind::Wall
    } else if l.contains("symmetry") {
        PatchKind::Symmetry
    } else {
        PatchKind::Patch
    }
}

fn to_mesh(raw: Raw, thickness: f64) -> Result<PolyMesh, MeshError> {
    let is3d = raw.elements.iter().any(|e| elem_dim(e.kind) == Some(3));
    let cell_dim = if is3d { 3 } else { 2 };
    let face_dim = cell_dim - 1;

    // Renumber the nodes that cells use.
    let mut index: HashMap<usize, usize> = HashMap::new();
    let mut points: Vec<V3> = Vec::new();
    for e in raw.elements.iter().filter(|e| elem_dim(e.kind) == Some(cell_dim)) {
        for &n in &e.nodes {
            if let std::collections::hash_map::Entry::Vacant(v) = index.entry(n) {
                let p = *raw
                    .nodes
                    .get(&n)
                    .ok_or_else(|| MeshError::Parse(format!("element uses unknown node {n}")))?;
                v.insert(points.len());
                points.push(p);
            }
        }
    }
    if points.is_empty() {
        return Err(MeshError::Parse("the file has no 2D or 3D elements".into()));
    }

    // Patches from the physical names of the boundary elements, in order of first appearance.
    let mut specs: Vec<PatchSpec> = Vec::new();
    let mut label: HashMap<Vec<usize>, usize> = HashMap::new();
    for e in raw.elements.iter().filter(|e| elem_dim(e.kind) == Some(face_dim)) {
        let Some(tag) = e.physical else { continue };
        let name = raw
            .names
            .get(&(face_dim, tag))
            .cloned()
            .unwrap_or_else(|| format!("patch{tag}"));
        let k = match specs.iter().position(|s| s.name == name) {
            Some(k) => k,
            None => {
                specs.push(PatchSpec::new(name.clone(), kind_for_name(&name)));
                specs.len() - 1
            }
        };
        let mut key: Vec<usize> = Vec::with_capacity(e.nodes.len());
        for n in &e.nodes {
            match index.get(n) {
                Some(&i) => key.push(i),
                None => break, // not on the mesh (e.g. a construction line)
            }
        }
        if key.len() == e.nodes.len() {
            key.sort_unstable();
            label.insert(key, k);
        }
    }
    let default = specs.len();
    specs.push(PatchSpec::new("defaultFaces", PatchKind::Wall));

    if is3d {
        let cells: Vec<Vec<Vec<usize>>> = raw
            .elements
            .iter()
            .filter(|e| elem_dim(e.kind) == Some(3))
            .map(|e| {
                local_faces(e.kind)
                    .iter()
                    .map(|lf| lf.iter().map(|&i| index[&e.nodes[i]]).collect())
                    .collect()
            })
            .collect();
        let mesh = build(points, &cells, &specs, |f, _| {
            let mut k = f.to_vec();
            k.sort_unstable();
            label.get(&k).copied().unwrap_or(default)
        })?;
        Ok(drop_empty_default(mesh))
    } else {
        // Extrude: point p -> p (z = 0) and p + n (z = thickness).
        let n = points.len();
        let mut all = points.clone();
        for p in &mut all {
            p[2] = 0.0;
        }
        for p in &points {
            all.push([p[0], p[1], thickness]);
        }
        let empty = specs.len();
        specs.push(PatchSpec::new("frontAndBack", PatchKind::Empty));
        let cells: Vec<Vec<Vec<usize>>> = raw
            .elements
            .iter()
            .filter(|e| elem_dim(e.kind) == Some(2))
            .map(|e| {
                let base: Vec<usize> = e.nodes.iter().map(|x| index[x]).collect();
                let top: Vec<usize> = base.iter().map(|&i| i + n).collect();
                let mut faces = vec![base.clone(), top];
                for i in 0..base.len() {
                    let (a, b) = (base[i], base[(i + 1) % base.len()]);
                    faces.push(vec![a, b, b + n, a + n]);
                }
                faces
            })
            .collect();
        let mesh = build(all, &cells, &specs, |f, pts| {
            if pts.iter().all(|p| p[2] == 0.0) || pts.iter().all(|p| p[2] == thickness) {
                return empty;
            }
            // A side face: its two base points identify the line element.
            let mut k: Vec<usize> = f.iter().copied().filter(|&i| i < n).collect();
            k.sort_unstable();
            label.get(&k).copied().unwrap_or(default)
        })?;
        Ok(drop_empty_default(mesh))
    }
}

/// Remove the `defaultFaces` patch if nothing landed in it.
fn drop_empty_default(m: PolyMesh) -> PolyMesh {
    if m.patch("defaultFaces").map(|p| p.len) != Some(0) {
        return m;
    }
    let patches: Vec<_> = m
        .patches()
        .iter()
        .filter(|p| p.name != "defaultFaces")
        .cloned()
        .collect();
    let mut fixed = Vec::new();
    let mut start = m.n_internal_faces();
    for mut p in patches {
        p.start = start;
        start += p.len;
        fixed.push(p);
    }
    let faces: Vec<Vec<usize>> = m.faces().map(|f| f.to_vec()).collect();
    let mut out = PolyMesh::new(
        m.points().to_vec(),
        faces,
        m.owner().to_vec(),
        m.neighbour().to_vec(),
        fixed,
    )
    .expect("removing an empty patch keeps the mesh valid");
    out.cell_zones = m.cell_zones.clone();
    out.face_zones = m.face_zones.clone();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn foreign_mesh_formats_are_named_from_their_first_bytes() {
        let fluent = foreign_format(b"(0 \"Grid:\")\n(2 3)\n(10 (0 1 5 1 3))\n", "msh").unwrap();
        assert!(
            fluent.starts_with("This looks like a Fluent mesh. FluidCraft reads Gmsh"),
            "{fluent}"
        );
        assert!(foreign_format(b"\n(2 3)\n", "cas")
            .unwrap()
            .contains("Fluent mesh"));
        assert!(foreign_format(b"\x89HDF\r\n\x1a\n\0\0", "cgns")
            .unwrap()
            .contains("CGNS"));
        assert!(foreign_format(b"@(#)ADF Database Version 2", "bin")
            .unwrap()
            .contains("CGNS"));
        assert!(foreign_format(b"", "cgns").unwrap().contains("CGNS"));
        assert!(foreign_format(b"\0\0", "ccm")
            .unwrap()
            .contains("STAR-CCM+"));
        let bin = foreign_format(b"$MeshFormat\n4.1 1 8\n\x01\0\0\0", "msh").unwrap();
        assert!(bin.contains("binary Gmsh") && bin.contains("text"), "{bin}");
        // Gmsh text files and plain junk pass the check
        assert_eq!(
            foreign_format(b"$MeshFormat\n4.1 0 8\n$EndMeshFormat\n", "msh"),
            None
        );
        assert_eq!(foreign_format(b"$MeshFormat\n2.2 0 8\n", "msh"), None);
        assert_eq!(foreign_format(b"hello", "msh"), None);
    }

    #[test]
    fn reading_a_foreign_file_gives_the_plain_message() {
        let d =
            std::env::temp_dir().join(format!("fluidcraft-gmsh-foreign-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let f = d.join("pipe.msh");
        std::fs::write(&f, "(0 \"Fluent mesh\")\n(2 3)\n").unwrap();
        let e = read(&f, 1.0).unwrap_err().to_string();
        assert!(
            e.contains("This looks like a Fluent mesh") && e.contains("meshio"),
            "{e}"
        );
        assert!(check_format(&f).is_err());
        let b = d.join("bin.msh");
        std::fs::write(&b, b"$MeshFormat\n4.1 1 8\n\xff\xfe\x00").unwrap();
        assert!(read(&b, 1.0)
            .unwrap_err()
            .to_string()
            .contains("binary Gmsh"));
        let g = d.join("ok.msh");
        std::fs::write(&g, "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n").unwrap();
        assert!(check_format(&g).is_ok());
        std::fs::remove_dir_all(&d).ok();
    }

    /// A file that is cut short, edited by hand or spoiled on the way ends in an error that says
    /// where, never in a crash or in memory for a list that cannot be in the file.
    #[test]
    fn damaged_files_are_refused_with_the_line() {
        let v2 = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n$EndNodes\n$Elements\n1\n1 4 2 1 1 1 2 3 4\n$EndElements\n";
        let v4 = "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Entities\n1 0 0 1\n1 0 0 0 0\n1 0 0 0 1 1 1 1 7 0\n$EndEntities\n$Nodes\n1 4 1 4\n3 1 0 4\n1\n2\n3\n4\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n$EndNodes\n$Elements\n1 1 1 1\n3 1 4 1\n1 1 2 3 4\n$EndElements\n";
        for good in [v2, v4] {
            assert_eq!(parse(good, 1.0).unwrap().n_cells(), 1);
        }
        for (good, from, to, says) in [
            (v2, "\n2 1 0 0", "\n2 1 0", "line 7: a node needs three coordinates"),
            (v2, "\n2 1 0 0", "\n2 nan 0 0", "line 7: expected a coordinate, found nan"),
            (v2, "\n2 1 0 0", "\n2 1e999 0 0", "line 7: expected a coordinate, found 1e999"),
            (v2, "$Nodes\n4", "$Nodes\n9000000000000000000", "line 5: 9000000000000000000 nodes cannot be in this file"),
            (v2, "$Nodes\n4", "$Nodes\n-1", "line 5: -1 nodes cannot be in this file"),
            (v2, "$Nodes\n4", "$Nodes\n5", "line 10: the list of nodes has fewer entries than the file says"),
            (v2, "1 4 2 1 1 1 2 3 4", "1 4", "line 13: 2 numbers in the list of elements, where at least 3 belong"),
            (v2, "1 4 2 1 1 1 2 3 4", "1 4 9223372036854775807 1 1 1 2 3 4", "line 13: an element says it has 9223372036854775807 tags"),
            (v2, "1 4 2 1 1 1 2 3 4", "1 4 -2 1 1 1 2 3 4", "line 13: an element says it has -2 tags"),
            (v2, "1 4 2 1 1 1 2 3 4", "1 4 2 1 1 1 2 3", "line 13: element type 4 with 3 nodes"),
            (v2, "1 4 2 1 1 1 2 3 4", "1 4 2 1 1 1 2 3 9", "unknown node 9"),
            (v2, "1 4 2 1 1 1 2 3 4\n$EndElements\n", "", "the file ends inside its list of elements, so it is cut short"),
            (v4, "3 1 0 4", "3 1 0", "line 11: 3 numbers in the list of nodes, where at least 4 belong"),
            (v4, "3 1 0 4", "3 1 0 9000000000000000000", "line 11: 9000000000000000000 nodes cannot be in this file"),
            (v4, "3 1 4 1", "3 1 4", "line 23: 3 numbers in the list of elements"),
            (v4, "1 1 1 1 7 0", "1 1 1 1", "line 7: an entity with too few numbers"),
            (v4, "$EndMeshFormat\n$Entities\n1 0 0 1", "$EndMeshFormat\n$Entities\n1 0 0 99999999", "line 5: 99999999 entities cannot be in this file"),
            (v4, "\n0 1 0\n", "\n0 1\n", "line 18: a node needs three coordinates"),
        ] {
            assert!(good.contains(from), "{from:?}");
            let e = parse(&good.replacen(from, to, 1), 1.0).expect_err(says).to_string();
            assert!(e.contains(says), "{e}\nshould say: {says}");
        }
        // cut anywhere: an error or, past the last element, the same mesh
        for good in [v2, v4] {
            for k in 0..good.len() {
                if let Ok(m) = parse(&good[..k], 1.0) {
                    assert_eq!(m.n_cells(), 1, "cut at {k}");
                }
            }
        }
    }
}
