// SPDX-License-Identifier: AGPL-3.0-or-later
//! 3D models from files for show only (a scene's "3D model" displayer): Wavefront OBJ with its
//! materials, or STL. A model takes no part in the simulation; it is drawn over the flow as it
//! is, so a scene can show a detailed ship, car or Santa's sleigh where the solver saw a simpler
//! shape.
//!
//! OBJ: `v`, `vn`, `f` (triangles or polygons, `v`, `v/vt`, `v//vn`, `v/vt/vn`, negative
//! indices), `usemtl` and `mtllib`. MTL: `newmtl`, `Kd` (colour), `Ke` (glow, drawn unlit and
//! made emissive in Blender), `d` / `Tr` (opacity), `Pr` / `Ns` (roughness), `Pm` (metallic).
//! Faces without a material, and STL files, take the displayer's colour.
//!
//! Files are read once and kept while they do not change ([`load`]).

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::SystemTime;

/// How a group of a model's faces looks.
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    pub name: String,
    /// Red, green, blue, 0..1.
    pub color: [f32; 3],
    /// Light the surface gives off, red, green, blue (0 = none).
    pub emission: [f32; 3],
    pub opacity: f32,
    pub roughness: f32,
    pub metallic: f32,
}

impl Material {
    fn named(name: &str) -> Material {
        Material { name: name.to_string(), color: [0.75, 0.75, 0.78], emission: [0.0; 3], opacity: 1.0, roughness: 0.45, metallic: 0.0 }
    }

    /// Does it glow?
    pub fn glows(&self) -> bool {
        self.emission.iter().any(|c| *c > 0.0)
    }
}

/// Faces of one material.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Group {
    /// None = the displayer's colour.
    pub material: Option<Material>,
    pub positions: Vec<[f32; 3]>,
    /// One per position, or empty (flat shading).
    pub normals: Vec<[f32; 3]>,
    /// Three per triangle.
    pub indices: Vec<u32>,
}

/// A model: its faces by material.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Model {
    pub groups: Vec<Group>,
}

impl Model {
    pub fn triangles(&self) -> usize {
        self.groups.iter().map(|g| g.indices.len() / 3).sum()
    }
}

type Cache = Mutex<HashMap<PathBuf, (Option<SystemTime>, Arc<Model>)>>;

fn cache() -> &'static Cache {
    static C: std::sync::OnceLock<Cache> = std::sync::OnceLock::new();
    C.get_or_init(|| Mutex::new(HashMap::new()))
}

fn modified(path: &Path) -> Option<SystemTime> {
    std::fs::metadata(path).and_then(|m| m.modified()).ok()
}

/// The model in `path`, read once and kept until the file changes. Err with a reason for people.
pub fn load(path: &Path) -> Result<Arc<Model>, String> {
    let stamp = modified(path);
    if let Some((t, m)) = cache().lock().unwrap_or_else(|e| e.into_inner()).get(path) {
        if *t == stamp && stamp.is_some() {
            return Ok(m.clone());
        }
    }
    let m = Arc::new(read(path)?);
    cache().lock().unwrap_or_else(|e| e.into_inner()).insert(path.to_path_buf(), (stamp, m.clone()));
    Ok(m)
}

/// Read a model file, by its extension: `.obj` or `.stl`.
pub fn read(path: &Path) -> Result<Model, String> {
    let ext = path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    let bytes = std::fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let m = match ext.as_str() {
        "obj" => {
            let text = String::from_utf8_lossy(&bytes);
            let dir = path.parent().unwrap_or(Path::new("."));
            parse_obj(&text, &|name| std::fs::read_to_string(dir.join(name)).ok())
        }
        "stl" => parse_stl(&bytes)?,
        _ => return Err(format!("{}: a 3D model must be an .obj or .stl file", path.display())),
    };
    if m.triangles() == 0 {
        return Err(format!("{} has no faces", path.display()));
    }
    Ok(m)
}

/// Materials of an MTL file's text, by name.
pub fn parse_mtl(text: &str) -> HashMap<String, Material> {
    let mut out = HashMap::new();
    let mut cur: Option<Material> = None;
    let nums = |rest: &[&str]| -> Vec<f32> { rest.iter().filter_map(|t| t.parse().ok()).collect() };
    for line in text.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        let Some((&key, rest)) = t.split_first() else {
            continue;
        };
        if key == "newmtl" {
            if let Some(m) = cur.take() {
                out.insert(m.name.clone(), m);
            }
            cur = Some(Material::named(&rest.join(" ")));
            continue;
        }
        let Some(m) = cur.as_mut() else { continue };
        let v = nums(rest);
        match key {
            "Kd" if v.len() >= 3 => m.color = [v[0], v[1], v[2]].map(|c| c.clamp(0.0, 1.0)),
            "Ke" if v.len() >= 3 => m.emission = [v[0], v[1], v[2]].map(|c| c.max(0.0)),
            "d" if !v.is_empty() => m.opacity = v[0].clamp(0.0, 1.0),
            "Tr" if !v.is_empty() => m.opacity = (1.0 - v[0]).clamp(0.0, 1.0),
            "Pr" if !v.is_empty() => m.roughness = v[0].clamp(0.0, 1.0),
            "Pm" if !v.is_empty() => m.metallic = v[0].clamp(0.0, 1.0),
            // Phong exponent 0..1000 → roughness, as Blender reads it
            "Ns" if !v.is_empty() => m.roughness = (1.0 - (v[0].clamp(0.0, 1000.0) / 1000.0).sqrt()).clamp(0.0, 1.0),
            _ => {}
        }
    }
    if let Some(m) = cur {
        out.insert(m.name.clone(), m);
    }
    out
}

/// A face corner of an OBJ file: position and normal indices.
type Corner = (usize, Option<usize>);

/// A model from an OBJ file's text; `mtl` reads a material library by its name in the file.
pub fn parse_obj(text: &str, mtl: &dyn Fn(&str) -> Option<String>) -> Model {
    let mut v: Vec<[f32; 3]> = vec![];
    let mut vn: Vec<[f32; 3]> = vec![];
    let mut materials: HashMap<String, Material> = HashMap::new();
    // faces by material name ("" = none): corners as (position, normal) indices
    let mut order: Vec<String> = vec![];
    let mut faces: HashMap<String, Vec<[Corner; 3]>> = HashMap::new();
    let mut current = String::new();
    let index = |tok: &str, n: usize| -> Option<usize> {
        let i: i64 = tok.parse().ok()?;
        let k = if i < 0 { n as i64 + i } else { i - 1 };
        (k >= 0 && (k as usize) < n).then_some(k as usize)
    };
    for line in text.lines() {
        let line = line.split('#').next().unwrap_or("");
        let t: Vec<&str> = line.split_whitespace().collect();
        let Some((&key, rest)) = t.split_first() else {
            continue;
        };
        match key {
            "v" | "vn" if rest.len() >= 3 => {
                let p: Vec<f32> = rest[..3].iter().map(|s| s.parse().unwrap_or(0.0)).collect();
                if key == "v" {
                    v.push([p[0], p[1], p[2]])
                } else {
                    vn.push([p[0], p[1], p[2]])
                }
            }
            "mtllib" => {
                for name in rest {
                    if let Some(text) = mtl(name) {
                        materials.extend(parse_mtl(&text));
                    }
                }
            }
            "usemtl" => current = rest.join(" "),
            "f" if rest.len() >= 3 => {
                let corners: Vec<(usize, Option<usize>)> = rest
                    .iter()
                    .filter_map(|c| {
                        let mut it = c.split('/');
                        let p = index(it.next()?, v.len())?;
                        let n = it.nth(1).and_then(|s| index(s, vn.len()));
                        Some((p, n))
                    })
                    .collect();
                if corners.len() < 3 {
                    continue;
                }
                if !faces.contains_key(&current) {
                    order.push(current.clone());
                }
                let list = faces.entry(current.clone()).or_default();
                for k in 1..corners.len() - 1 {
                    list.push([corners[0], corners[k], corners[k + 1]]);
                }
            }
            _ => {}
        }
    }
    let mut model = Model::default();
    for name in order {
        let tris = &faces[&name];
        let mut g = Group { material: (!name.is_empty()).then(|| materials.get(&name).cloned().unwrap_or_else(|| Material::named(&name))), ..Group::default() };
        let with_normals = tris.iter().all(|t| t.iter().all(|c| c.1.is_some()));
        let mut seen: HashMap<(usize, Option<usize>), u32> = HashMap::new();
        for t in tris {
            for c in t {
                let i = *seen.entry(*c).or_insert_with(|| {
                    g.positions.push(v[c.0]);
                    if with_normals {
                        g.normals.push(vn[c.1.unwrap()]);
                    }
                    g.positions.len() as u32 - 1
                });
                g.indices.push(i);
            }
        }
        if !with_normals {
            g.normals = smooth_normals(&g.positions, &g.indices);
        }
        model.groups.push(g);
    }
    model
}

/// Normals at the corners of a welded surface, from the faces around them (weighted by area),
/// so a model without normals is shaded smooth.
pub fn smooth_normals(positions: &[[f32; 3]], indices: &[u32]) -> Vec<[f32; 3]> {
    let mut n = vec![[0.0f32; 3]; positions.len()];
    for t in indices.as_chunks::<3>().0.iter() {
        let [a, b, c] = [t[0] as usize, t[1] as usize, t[2] as usize];
        let (p, q, r) = (positions[a], positions[b], positions[c]);
        let u = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let v = [r[0] - p[0], r[1] - p[1], r[2] - p[2]];
        let f = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        for i in [a, b, c] {
            for k in 0..3 {
                n[i][k] += f[k];
            }
        }
    }
    for v in &mut n {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if l > 0.0 {
            *v = v.map(|x| x / l);
        }
    }
    n
}

/// A model from an STL file (binary or ASCII), one group in the displayer's colour.
pub fn parse_stl(bytes: &[u8]) -> Result<Model, String> {
    let mut g = Group::default();
    let ascii = bytes.starts_with(b"solid") && std::str::from_utf8(&bytes[..bytes.len().min(1024)]).is_ok_and(|s| s.contains("facet"));
    if ascii {
        let text = String::from_utf8_lossy(bytes);
        for line in text.lines() {
            let t: Vec<&str> = line.split_whitespace().collect();
            if t.first() == Some(&"vertex") && t.len() >= 4 {
                let p: Vec<f32> = t[1..4].iter().map(|s| s.parse().unwrap_or(0.0)).collect();
                g.indices.push(g.positions.len() as u32);
                g.positions.push([p[0], p[1], p[2]]);
            }
        }
        let n = g.indices.len() / 3 * 3;
        g.indices.truncate(n);
        g.positions.truncate(n);
    } else {
        if bytes.len() < 84 {
            return Err("the STL file is too short".into());
        }
        let n = u32::from_le_bytes(bytes[80..84].try_into().unwrap()) as usize;
        if bytes.len() < 84 + 50 * n {
            return Err("the STL file is cut short".into());
        }
        let f = |o: usize| f32::from_le_bytes(bytes[o..o + 4].try_into().unwrap());
        for k in 0..n {
            let o = 84 + 50 * k + 12;
            for c in 0..3 {
                let q = o + 12 * c;
                g.indices.push(g.positions.len() as u32);
                g.positions.push([f(q), f(q + 4), f(q + 8)]);
            }
        }
    }
    Ok(Model { groups: vec![g] })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn obj_faces_keep_their_materials_and_polygons_become_triangles() {
        let mtl = "newmtl Red\nKd 0.8 0.1 0.1\nNs 250\nnewmtl Glow\nKd 1 0 0\nKe 2 0.2 0.1\nd 0.5\n";
        let obj = "mtllib m.mtl\nv 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nvn 0 0 1\n\
                   f 1 2 3 4\nusemtl Red\nf 1//1 2//1 3//1\nusemtl Glow\nf -4 -3 -1\n";
        let m = parse_obj(obj, &|name| (name == "m.mtl").then(|| mtl.to_string()));
        assert_eq!(m.groups.len(), 3);
        assert!(m.groups[0].material.is_none(), "faces before usemtl take the displayer's colour");
        assert_eq!(m.groups[0].indices.len(), 6, "a quad is two triangles");
        let red = m.groups[1].material.as_ref().unwrap();
        assert_eq!(red.color, [0.8, 0.1, 0.1]);
        assert!((red.roughness - 0.5).abs() < 1e-6);
        assert_eq!(m.groups[1].normals.len(), m.groups[1].positions.len());
        assert_eq!(m.groups[0].normals[0], [0.0, 0.0, 1.0], "normals from the faces when the file has none");
        let glow = m.groups[2].material.as_ref().unwrap();
        assert!(glow.glows() && glow.opacity == 0.5);
        assert_eq!(m.groups[2].positions, vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], "negative indices count from the end");
        assert_eq!(m.triangles(), 4);
    }

    #[test]
    fn stl_both_ways() {
        let ascii = "solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid x\n";
        assert_eq!(parse_stl(ascii.as_bytes()).unwrap().triangles(), 1);
        let mut b = vec![0u8; 80];
        b.extend(1u32.to_le_bytes());
        for v in [[0.0f32, 0.0, 1.0], [0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]] {
            for x in v {
                b.extend(x.to_le_bytes());
            }
        }
        b.extend([0, 0]);
        let m = parse_stl(&b).unwrap();
        assert_eq!(m.groups[0].positions[1], [2.0, 0.0, 0.0]);
    }
}
