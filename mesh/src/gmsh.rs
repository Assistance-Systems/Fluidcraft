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

/// Read a Gmsh mesh. `thickness` is the extrusion depth used if the file is 2D.
pub fn read(path: &Path, thickness: f64) -> Result<PolyMesh, MeshError> {
    let text = std::fs::read_to_string(path).map_err(|e| MeshError::Io(format!("{}: {e}", path.display())))?;
    parse(&text, thickness)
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
                    return Err(perr("binary .msh files are not supported; save as ASCII"));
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
        return Err(perr("no $MeshFormat section; is this a Gmsh .msh file?"));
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
