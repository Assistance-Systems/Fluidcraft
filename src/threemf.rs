//! 3MF reading (3MF Core specification): a zip package whose model part holds mesh objects,
//! placed by build items, possibly through components with transforms.
//!
//! SolidCraft can write "3MF with face tags": every triangle carries the index of the CAD
//! (B-rep) face it lies on, in a namespace of its own (`ft:face` on triangles, `ft:faces` on
//! objects). FluidCraft reads those tags, so boundary conditions and reports can be bound to
//! CAD faces rather than to triangles. Other readers ignore the tags, and a file without them
//! reads as one face per body.
//!
//! Coordinates are returned in metres, converted from the model's `unit`.

use crate::geometry::V3;
use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;
use std::collections::HashMap;
use std::io::{self, Read};
use std::path::Path;

/// SolidCraft's face-tag namespace, version 1 (2026-10).
pub const FACE_TAGS_NS: &str = "https://github.com/bherbruck/solidcraft/formats/3mf-face-tags/2026/10";

const MAX_PART_BYTES: u64 = 1 << 30;
const MAX_ELEMENTS: usize = 50_000_000;
const MAX_DEPTH: usize = 16;

/// One placed body of a 3MF file, in metres.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Body {
    pub name: String,
    pub tris: Vec<[V3; 3]>,
    /// The CAD face of each triangle, or empty when the object has no face tags.
    pub tri_face: Vec<u32>,
    /// Number of CAD faces (`ft:faces`), 0 when untagged.
    pub faces: u32,
}

#[derive(Default)]
struct Object {
    name: String,
    verts: Vec<V3>,
    tris: Vec<[u32; 3]>,
    tri_face: Vec<u32>,
    faces: u32,
    components: Vec<(String, [f64; 12])>,
}

const IDENTITY: [f64; 12] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];

fn bad(m: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, m.into())
}

/// Read every build item of a 3MF file as bodies, in metres.
pub fn read(path: &Path) -> io::Result<Vec<Body>> {
    let file = std::fs::File::open(path)?;
    let mut zip = zip::ZipArchive::new(file).map_err(|e| bad(format!("not a 3MF package: {e}")))?;
    let model_path = model_part(&mut zip).unwrap_or_else(|| "3D/3dmodel.model".to_string());
    let xml = read_entry(&mut zip, &model_path)?;
    parse_model(&xml)
}

fn read_entry<R: io::Read + io::Seek>(zip: &mut zip::ZipArchive<R>, name: &str) -> io::Result<String> {
    let name = name.trim_start_matches('/');
    let idx = (0..zip.len())
        .find(|&i| zip.name_for_index(i).and_then(|r| r.ok()).is_some_and(|n| n.trim_start_matches('/').eq_ignore_ascii_case(name)))
        .ok_or_else(|| bad(format!("3MF package has no part {name}")))?;
    let entry = zip.by_index(idx).map_err(|e| bad(e.to_string()))?;
    let mut s = String::new();
    entry.take(MAX_PART_BYTES).read_to_string(&mut s)?;
    Ok(s)
}

/// The model part named by the package relationships.
fn model_part<R: io::Read + io::Seek>(zip: &mut zip::ZipArchive<R>) -> Option<String> {
    let rels = read_entry(zip, "_rels/.rels").ok()?;
    let mut r = Reader::from_str(&rels);
    loop {
        match r.read_event() {
            Ok(Event::Start(e)) | Ok(Event::Empty(e)) if e.local_name().as_ref() == "Relationship" => {
                let a = attrs(&e);
                if a.get("Type").is_some_and(|t| t.ends_with("/3dmodel")) {
                    return a.get("Target").cloned();
                }
            }
            Ok(Event::Eof) | Err(_) => return None,
            _ => {}
        }
    }
}

fn unescape(s: &str) -> String {
    if !s.contains('&') {
        return s.to_string();
    }
    s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&apos;", "'").replace("&amp;", "&")
}

/// Attributes by their full (prefixed) name.
fn attrs(e: &BytesStart) -> HashMap<String, String> {
    e.attributes()
        .flatten()
        .map(|a| (a.key.as_ref().to_string(), unescape(&a.value)))
        .collect()
}

fn unit_to_metres(u: &str) -> io::Result<f64> {
    Ok(match u {
        "micron" => 1e-6,
        "millimeter" | "" => 1e-3,
        "centimeter" => 1e-2,
        "inch" => 0.0254,
        "foot" => 0.3048,
        "meter" => 1.0,
        other => return Err(bad(format!("unknown 3MF unit {other}"))),
    })
}

fn num(a: &HashMap<String, String>, k: &str) -> io::Result<f64> {
    let v: f64 = a.get(k).ok_or_else(|| bad(format!("missing {k}")))?.trim().parse().map_err(|_| bad(format!("bad number in {k}")))?;
    if v.is_finite() {
        Ok(v)
    } else {
        Err(bad(format!("{k} is not finite")))
    }
}

fn index(a: &HashMap<String, String>, k: &str) -> io::Result<u32> {
    a.get(k).ok_or_else(|| bad(format!("missing {k}")))?.trim().parse().map_err(|_| bad(format!("bad index in {k}")))
}

fn transform(a: &HashMap<String, String>) -> io::Result<[f64; 12]> {
    let Some(t) = a.get("transform") else { return Ok(IDENTITY) };
    let v: Vec<f64> = t.split_whitespace().map(|s| s.parse::<f64>().unwrap_or(f64::NAN)).collect();
    if v.len() != 12 || v.iter().any(|x| !x.is_finite()) {
        return Err(bad("a transform needs 12 finite numbers"));
    }
    let mut m = [0.0; 12];
    m.copy_from_slice(&v);
    Ok(m)
}

/// `outer` after `inner`: points go through `inner` first (3MF row-vector convention).
fn compose(inner: &[f64; 12], outer: &[f64; 12]) -> [f64; 12] {
    let mut m = [0.0; 12];
    for r in 0..4 {
        for c in 0..3 {
            let mut s = if r == 3 { outer[9 + c] } else { 0.0 };
            for k in 0..3 {
                s += inner[3 * r + k] * outer[3 * k + c];
            }
            m[3 * r + c] = s;
        }
    }
    m
}

fn apply(m: &[f64; 12], p: V3) -> V3 {
    [0, 1, 2].map(|c| p[0] * m[c] + p[1] * m[3 + c] + p[2] * m[6 + c] + m[9 + c])
}

/// Parse a 3MF model part.
pub fn parse_model(xml: &str) -> io::Result<Vec<Body>> {
    let mut r = Reader::from_str(xml);
    let mut scale = 1e-3;
    let mut ft_prefix: Option<String> = None;
    let mut objects: HashMap<String, Object> = HashMap::new();
    let mut cur: Option<(String, Object)> = None;
    let mut build: Vec<(String, [f64; 12])> = vec![];
    let mut count = 0usize;
    loop {
        let ev = r.read_event().map_err(|e| bad(format!("3MF model: {e}")))?;
        let (e, empty) = match &ev {
            Event::Start(e) => (e, false),
            Event::Empty(e) => (e, true),
            Event::End(e) => {
                if e.local_name().as_ref() == "object" {
                    if let Some((id, o)) = cur.take() {
                        objects.insert(id, o);
                    }
                }
                continue;
            }
            Event::Eof => break,
            _ => continue,
        };
        let a = attrs(e);
        match e.local_name().as_ref() {
            "model" => {
                scale = unit_to_metres(a.get("unit").map(String::as_str).unwrap_or(""))?;
                ft_prefix = a.iter().find(|(k, v)| k.starts_with("xmlns:") && v.as_str() == FACE_TAGS_NS).map(|(k, _)| k["xmlns:".len()..].to_string());
            }
            "object" => {
                let id = a.get("id").cloned().ok_or_else(|| bad("object without id"))?;
                let faces = ft_prefix.as_ref().and_then(|p| a.get(&format!("{p}:faces"))).and_then(|v| v.trim().parse().ok()).unwrap_or(0);
                let o = Object { name: a.get("name").cloned().unwrap_or_default(), faces, ..Default::default() };
                if empty {
                    objects.insert(id, o);
                } else {
                    cur = Some((id, o));
                }
            }
            "vertex" => {
                if let Some((_, o)) = cur.as_mut() {
                    o.verts.push([num(&a, "x")? * scale, num(&a, "y")? * scale, num(&a, "z")? * scale]);
                    count += 1;
                }
            }
            "triangle" => {
                if let Some((_, o)) = cur.as_mut() {
                    o.tris.push([index(&a, "v1")?, index(&a, "v2")?, index(&a, "v3")?]);
                    if let Some(f) = ft_prefix.as_ref().and_then(|p| a.get(&format!("{p}:face"))) {
                        o.tri_face.push(f.trim().parse().map_err(|_| bad("bad face tag"))?);
                    }
                    count += 1;
                }
            }
            "component" => {
                if let Some((_, o)) = cur.as_mut() {
                    let id = a.get("objectid").cloned().ok_or_else(|| bad("component without objectid"))?;
                    let mut t = transform(&a)?;
                    // translations are in model units; the vertices are already in metres
                    for v in &mut t[9..] {
                        *v *= scale;
                    }
                    o.components.push((id, t));
                }
            }
            "item" => {
                let id = a.get("objectid").cloned().ok_or_else(|| bad("build item without objectid"))?;
                let mut t = transform(&a)?;
                for v in &mut t[9..] {
                    *v *= scale;
                }
                build.push((id, t));
            }
            _ => {}
        }
        if count > MAX_ELEMENTS {
            return Err(bad("3MF model is too large"));
        }
    }
    let mut out = vec![];
    for (id, t) in &build {
        let base = objects.get(id).map(|o| o.name.clone()).unwrap_or_default();
        flatten(&objects, id, t, &base, 0, &mut out)?;
    }
    // unnamed bodies get numbered names
    let mut n = 0;
    for b in &mut out {
        if b.name.is_empty() {
            n += 1;
            b.name = format!("Body{n}");
        }
    }
    Ok(out)
}

fn flatten(objects: &HashMap<String, Object>, id: &str, t: &[f64; 12], name: &str, depth: usize, out: &mut Vec<Body>) -> io::Result<()> {
    if depth > MAX_DEPTH {
        return Err(bad("3MF components nest too deeply"));
    }
    let o = objects.get(id).ok_or_else(|| bad(format!("3MF build refers to missing object {id}")))?;
    if !o.tris.is_empty() {
        let tagged = !o.tri_face.is_empty();
        if tagged && o.tri_face.len() != o.tris.len() {
            return Err(bad(format!("object {id}: some triangles have face tags and some do not")));
        }
        let mut tris = Vec::with_capacity(o.tris.len());
        for tri in &o.tris {
            let v = |i: u32| o.verts.get(i as usize).copied().ok_or_else(|| bad(format!("object {id}: vertex index {i} out of range")));
            tris.push([apply(t, v(tri[0])?), apply(t, v(tri[1])?), apply(t, v(tri[2])?)]);
        }
        let faces = if tagged { o.faces.max(o.tri_face.iter().max().map_or(0, |m| m + 1)) } else { 0 };
        out.push(Body { name: name.to_string(), tris, tri_face: o.tri_face.clone(), faces });
    }
    for (cid, ct) in &o.components {
        let child = objects.get(cid).map(|c| c.name.as_str()).unwrap_or("");
        let n = match (name.is_empty(), child.is_empty()) {
            (_, true) => name.to_string(),
            (true, false) => child.to_string(),
            (false, false) => format!("{name}/{child}"),
        };
        flatten(objects, cid, &compose(ct, t), &n, depth + 1, out)?;
    }
    Ok(())
}

/// Write a 3MF package (millimetres) with face tags, for tests and for handing tagged
/// geometry to other tools.
pub fn write(path: &Path, bodies: &[Body]) -> io::Result<()> {
    use std::fmt::Write as _;
    use std::io::Write as _;
    let mut m = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    let _ = write!(
        m,
        "<model unit=\"millimeter\" xml:lang=\"en-US\" xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\" xmlns:ft=\"{FACE_TAGS_NS}\">\n<resources>\n"
    );
    for (i, b) in bodies.iter().enumerate() {
        let name = b.name.replace('&', "&amp;").replace('<', "&lt;").replace('"', "&quot;");
        let faces = if b.tri_face.is_empty() { String::new() } else { format!(" ft:faces=\"{}\"", b.faces) };
        let _ = write!(m, "<object id=\"{}\" type=\"model\" name=\"{name}\"{faces}><mesh><vertices>\n", i + 1);
        for t in &b.tris {
            for v in t {
                let _ = writeln!(m, "<vertex x=\"{}\" y=\"{}\" z=\"{}\"/>", v[0] * 1e3, v[1] * 1e3, v[2] * 1e3);
            }
        }
        m += "</vertices><triangles>\n";
        for (k, _) in b.tris.iter().enumerate() {
            let tag = b.tri_face.get(k).map(|f| format!(" ft:face=\"{f}\"")).unwrap_or_default();
            let _ = writeln!(m, "<triangle v1=\"{}\" v2=\"{}\" v3=\"{}\"{tag}/>", 3 * k, 3 * k + 1, 3 * k + 2);
        }
        m += "</triangles></mesh></object>\n";
    }
    m += "</resources>\n<build>\n";
    for i in 0..bodies.len() {
        let _ = writeln!(m, "<item objectid=\"{}\"/>", i + 1);
    }
    m += "</build>\n</model>\n";
    let file = std::fs::File::create(path)?;
    let mut z = zip::ZipWriter::new(file);
    let opt = zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Deflated);
    let ct = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\"><Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/><Default Extension=\"model\" ContentType=\"application/vnd.ms-package.3dmanufacturing-3dmodel+xml\"/></Types>\n";
    let rels = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\"><Relationship Target=\"/3D/3dmodel.model\" Id=\"rel0\" Type=\"http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel\"/></Relationships>\n";
    for (name, body) in [("[Content_Types].xml", ct), ("_rels/.rels", rels), ("3D/3dmodel.model", m.as_str())] {
        z.start_file(name, opt).map_err(io::Error::other)?;
        z.write_all(body.as_bytes())?;
    }
    z.finish().map_err(io::Error::other)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_tags_units_and_transforms() {
        let xml = format!(
            r#"<?xml version="1.0"?>
<model unit="centimeter" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:t="{FACE_TAGS_NS}">
 <resources>
  <object id="1" type="model" name="Fin &amp; tail" t:faces="3">
   <mesh>
    <vertices><vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/><vertex x="0" y="1" z="0"/></vertices>
    <triangles><triangle v1="0" v2="1" v3="2" t:face="2"/></triangles>
   </mesh>
  </object>
  <object id="2" type="model"><components><component objectid="1" transform="1 0 0 0 1 0 0 0 1 10 0 0"/></components></object>
 </resources>
 <build><item objectid="1"/><item objectid="2" transform="1 0 0 0 1 0 0 0 1 0 0 5"/></build>
</model>"#
        );
        let b = parse_model(&xml).unwrap();
        assert_eq!(b.len(), 2);
        assert_eq!(b[0].name, "Fin & tail");
        assert_eq!(b[0].tri_face, vec![2]);
        assert_eq!(b[0].faces, 3);
        assert!((b[0].tris[0][1][0] - 0.01).abs() < 1e-15);
        // component moved 10 cm in x, item 5 cm in z
        let p = b[1].tris[0][1];
        assert!((p[0] - 0.11).abs() < 1e-12 && (p[2] - 0.05).abs() < 1e-12, "{p:?}");
        assert_eq!(b[1].name, "Fin & tail");
    }

    #[test]
    fn untagged_and_round_trip() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-3mf-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.3mf");
        let body = Body { name: "Box".into(), tris: vec![[[0.0, 0.0, 0.0], [0.001, 0.0, 0.0], [0.0, 0.002, 0.0]]], tri_face: vec![1], faces: 2 };
        write(&p, std::slice::from_ref(&body)).unwrap();
        let back = read(&p).unwrap();
        assert_eq!(back.len(), 1);
        assert_eq!(back[0].tri_face, vec![1]);
        assert_eq!(back[0].faces, 2);
        for a in 0..3 {
            assert!((back[0].tris[0][2][a] - body.tris[0][2][a]).abs() < 1e-15);
        }
        let plain = Body { tri_face: vec![], faces: 0, ..body };
        write(&p, &[plain]).unwrap();
        assert!(read(&p).unwrap()[0].tri_face.is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hostile_input_is_an_error() {
        assert!(parse_model("<model><resources><object id=\"1\"><mesh><vertices/><triangles><triangle v1=\"0\" v2=\"1\" v3=\"2\"/></triangles></mesh></object></resources><build><item objectid=\"1\"/></build></model>").is_err());
        assert!(parse_model("<model><build><item objectid=\"9\"/></build></model>").is_err());
        assert!(parse_model("<model unit=\"parsec\"/>").is_err());
    }
}
