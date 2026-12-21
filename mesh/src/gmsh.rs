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

fn parse_raw(text: &str) -> Result<Raw, MeshError> {
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    let mut version = 0.0;
    let mut raw = Raw {
        nodes: HashMap::new(),
        elements: Vec::new(),
        names: HashMap::new(),
    };
    // Format 4: physical tags of each entity, keyed by (dim, entity tag).
    let mut entity_phys: HashMap<(u32, i64), i64> = HashMap::new();
    let perr = |s: &str| MeshError::Parse(s.to_string());
    let num = |s: &str| -> Result<f64, MeshError> { s.parse::<f64>().map_err(|_| perr(&format!("bad number {s}"))) };
    let int = |s: &str| -> Result<i64, MeshError> { s.parse::<i64>().map_err(|_| perr(&format!("bad integer {s}"))) };

    while let Some(line) = lines.next() {
        match line {
            "$MeshFormat" => {
                let l = lines.next().ok_or_else(|| perr("empty $MeshFormat"))?;
                let f: Vec<&str> = l.split_whitespace().collect();
                version = num(f[0])?;
                if f.get(1) != Some(&"0") {
                    return Err(perr("This is a binary Gmsh file. FluidCraft reads Gmsh (.msh) in text format 2.2 or 4.1 only. Save it again as text (in Gmsh, untick Binary when saving the mesh), or let FluidCraft mesh the geometry itself."));
                }
                if !(2.0..3.0).contains(&version) && !(4.0..5.0).contains(&version) {
                    return Err(perr(&format!("unsupported .msh version {version}; use 2.2 or 4.1")));
                }
            }
            "$PhysicalNames" => {
                let n = int(lines.next().ok_or_else(|| perr("bad $PhysicalNames"))?)?;
                for _ in 0..n {
                    let l = lines.next().ok_or_else(|| perr("bad $PhysicalNames"))?;
                    let mut it = l.splitn(3, char::is_whitespace);
                    let dim = int(it.next().unwrap_or(""))? as u32;
                    let tag = int(it.next().unwrap_or("").trim())?;
                    let name = it.next().unwrap_or("").trim().trim_matches('"').to_string();
                    raw.names.insert((dim, tag), name);
                }
            }
            "$Entities" if version >= 4.0 => {
                let counts: Vec<i64> = lines
                    .next()
                    .ok_or_else(|| perr("bad $Entities"))?
                    .split_whitespace()
                    .map(int)
                    .collect::<Result<_, _>>()?;
                for (dim, &n) in counts.iter().enumerate() {
                    for _ in 0..n {
                        let f: Vec<&str> = lines
                            .next()
                            .ok_or_else(|| perr("bad $Entities"))?
                            .split_whitespace()
                            .collect();
                        let tag = int(f[0])?;
                        // points: tag x y z nPhys …; others: tag minx miny minz maxx maxy maxz nPhys …
                        let at = if dim == 0 { 4 } else { 7 };
                        let np = int(f.get(at).ok_or_else(|| perr("bad entity line"))?)?;
                        if np > 0 {
                            entity_phys.insert((dim as u32, tag), int(f[at + 1])?);
                        }
                    }
                }
            }
            "$Nodes" => {
                if version >= 4.0 {
                    let h: Vec<i64> = lines
                        .next()
                        .ok_or_else(|| perr("bad $Nodes"))?
                        .split_whitespace()
                        .map(int)
                        .collect::<Result<_, _>>()?;
                    for _ in 0..h[0] {
                        let b: Vec<i64> = lines
                            .next()
                            .ok_or_else(|| perr("bad node block"))?
                            .split_whitespace()
                            .map(int)
                            .collect::<Result<_, _>>()?;
                        if b[2] != 0 {
                            return Err(perr("parametric nodes are not supported"));
                        }
                        let n = b[3] as usize;
                        let mut tags = Vec::with_capacity(n);
                        for _ in 0..n {
                            tags.push(int(lines.next().ok_or_else(|| perr("bad node tags"))?)? as usize);
                        }
                        for t in tags {
                            let c: Vec<f64> = lines
                                .next()
                                .ok_or_else(|| perr("bad node coordinates"))?
                                .split_whitespace()
                                .map(num)
                                .collect::<Result<_, _>>()?;
                            raw.nodes.insert(t, [c[0], c[1], c[2]]);
                        }
                    }
                } else {
                    let n = int(lines.next().ok_or_else(|| perr("bad $Nodes"))?)?;
                    for _ in 0..n {
                        let f: Vec<&str> = lines
                            .next()
                            .ok_or_else(|| perr("bad node"))?
                            .split_whitespace()
                            .collect();
                        raw.nodes
                            .insert(int(f[0])? as usize, [num(f[1])?, num(f[2])?, num(f[3])?]);
                    }
                }
            }
            "$Elements" => {
                if version >= 4.0 {
                    let h: Vec<i64> = lines
                        .next()
                        .ok_or_else(|| perr("bad $Elements"))?
                        .split_whitespace()
                        .map(int)
                        .collect::<Result<_, _>>()?;
                    for _ in 0..h[0] {
                        let b: Vec<i64> = lines
                            .next()
                            .ok_or_else(|| perr("bad element block"))?
                            .split_whitespace()
                            .map(int)
                            .collect::<Result<_, _>>()?;
                        let (dim, etag, kind, n) = (b[0] as u32, b[1], b[2] as u32, b[3]);
                        let phys = entity_phys.get(&(dim, etag)).copied();
                        for _ in 0..n {
                            let f: Vec<i64> = lines
                                .next()
                                .ok_or_else(|| perr("bad element"))?
                                .split_whitespace()
                                .map(int)
                                .collect::<Result<_, _>>()?;
                            push_element(&mut raw, kind, f[1..].iter().map(|&x| x as usize).collect(), phys)?;
                        }
                    }
                } else {
                    let n = int(lines.next().ok_or_else(|| perr("bad $Elements"))?)?;
                    for _ in 0..n {
                        let f: Vec<i64> = lines
                            .next()
                            .ok_or_else(|| perr("bad element"))?
                            .split_whitespace()
                            .map(int)
                            .collect::<Result<_, _>>()?;
                        let kind = f[1] as u32;
                        let ntags = f[2] as usize;
                        let phys = if ntags > 0 && f[3] != 0 { Some(f[3]) } else { None };
                        push_element(
                            &mut raw,
                            kind,
                            f[3 + ntags..].iter().map(|&x| x as usize).collect(),
                            phys,
                        )?;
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

fn push_element(raw: &mut Raw, kind: u32, nodes: Vec<usize>, physical: Option<i64>) -> Result<(), MeshError> {
    if elem_dim(kind).is_none() {
        return Err(MeshError::Parse(format!(
            "element type {kind} is not supported (only linear lines, triangles, quads, tetrahedra, hexahedra, prisms and pyramids)"
        )));
    }
    if nodes.len() != elem_nodes(kind) {
        return Err(MeshError::Parse(format!(
            "element type {kind} with {} nodes",
            nodes.len()
        )));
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
}
