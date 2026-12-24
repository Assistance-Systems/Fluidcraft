//! STL input/output (binary and ASCII) and an icosphere generator for test geometry.

use crate::geometry::V3;
use std::fs;
use std::io::{self, Write};
use std::path::Path;

fn damaged(why: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, why)
}

/// The triangles of a binary STL file, or `None` when it is not one. Bytes after the last triangle,
/// which some programs write, are left out. (A text file is not taken for a binary one: letters
/// where the number of triangles belongs would need a file of gigabytes.)
fn binary(bytes: &[u8]) -> io::Result<Option<Vec<[V3; 3]>>> {
    let f32_at = |b: &[u8], o: usize| f32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]]) as f64;
    let Some(said) = bytes.get(80..84).map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize) else { return Ok(None) };
    let triangles = bytes[84..].chunks_exact(50);
    let room = triangles.len();
    if said == 0 || said > room {
        // what a text file never has: a byte 0
        if !bytes.contains(&0) {
            return Ok(None);
        }
        return Err(damaged(match said {
            0 => "the STL file has no triangles".to_string(),
            _ => format!("not a valid STL file, or one that is cut short: it says it has {said} triangles and has room for {room}. Export or copy it again"),
        }));
    }
    let mut out = Vec::with_capacity(said);
    for (k, b) in triangles.take(said).enumerate() {
        let t = [0, 1, 2].map(|v| [0, 1, 2].map(|a| f32_at(b, 12 + 12 * v + 4 * a)));
        if !t.iter().flatten().all(|x| x.is_finite()) {
            return Err(damaged(format!("triangle {} of the STL file has a corner that is not a number. Export or copy it again", k + 1)));
        }
        out.push(t);
    }
    Ok(Some(out))
}

/// The corner of a `vertex` line, from its words after the first.
fn corner<'a>(words: impl Iterator<Item = &'a str>, line: &str) -> io::Result<V3> {
    let v: Vec<f64> = words.take(3).map(|s| s.parse().unwrap_or(f64::NAN)).collect();
    match v[..] {
        [x, y, z] if v.iter().all(|c| c.is_finite()) => Ok([x, y, z]),
        _ => Err(damaged(format!("bad vertex line: {line}"))),
    }
}

/// The triangles of an STL file, binary or text.
pub fn read_stl(path: &Path) -> io::Result<Vec<[V3; 3]>> {
    let bytes = fs::read(path)?;
    if let Some(tris) = binary(&bytes)? {
        return Ok(tris);
    }
    let text = String::from_utf8_lossy(&bytes);
    let mut verts = Vec::new();
    for line in text.lines() {
        let mut it = line.split_whitespace();
        if it.next() == Some("vertex") {
            verts.push(corner(it, line)?);
        }
    }
    if verts.is_empty() || verts.len() % 3 != 0 {
        return Err(damaged("not a valid STL file"));
    }
    Ok(verts.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect())
}

/// Read an STL file as named solids. An ASCII file with several `solid NAME … endsolid`
/// blocks gives one entry per block, so a part exported in pieces keeps its surface names;
/// a binary file or unnamed solid gives one entry with an empty name.
pub fn read_stl_solids(path: &Path) -> io::Result<Vec<(String, Vec<[V3; 3]>)>> {
    let bytes = fs::read(path)?;
    if let Some(tris) = binary(&bytes)? {
        return Ok(vec![(String::new(), tris)]);
    }
    let text = String::from_utf8_lossy(&bytes);
    let mut out: Vec<(String, Vec<V3>)> = vec![];
    for line in text.lines() {
        let t = line.trim_start();
        let mut it = t.split_whitespace();
        match it.next() {
            Some("solid") => out.push((t["solid".len()..].trim().to_string(), vec![])),
            Some("vertex") => {
                let v = corner(it, line)?;
                if out.is_empty() {
                    out.push((String::new(), vec![]));
                }
                if let Some(last) = out.last_mut() {
                    last.1.push(v);
                }
            }
            _ => {}
        }
    }
    let mut solids = vec![];
    for (name, verts) in out {
        if verts.len() % 3 != 0 {
            return Err(damaged("not a valid STL file"));
        }
        if !verts.is_empty() {
            solids.push((name, verts.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect()));
        }
    }
    if solids.is_empty() {
        return Err(damaged("not a valid STL file"));
    }
    Ok(solids)
}

pub fn write_stl(path: &Path, tris: &[[V3; 3]]) -> io::Result<()> {
    let mut buf = Vec::with_capacity(84 + 50 * tris.len());
    let mut header = [0u8; 80];
    let tag = b"fluidcraft binary STL";
    header[..tag.len()].copy_from_slice(tag);
    buf.extend_from_slice(&header);
    buf.extend_from_slice(&(tris.len() as u32).to_le_bytes());
    for t in tris {
        let e1 = crate::geometry::sub(t[1], t[0]);
        let e2 = crate::geometry::sub(t[2], t[0]);
        let n = crate::geometry::cross(e1, e2);
        let l = crate::geometry::dot(n, n).sqrt().max(1e-300);
        for v in [[n[0] / l, n[1] / l, n[2] / l], t[0], t[1], t[2]] {
            for c in v {
                buf.extend_from_slice(&(c as f32).to_le_bytes());
            }
        }
        buf.extend_from_slice(&[0, 0]);
    }
    fs::File::create(path)?.write_all(&buf)
}

/// Icosphere with `subdiv` levels of subdivision (20·4^subdiv triangles), outward-facing.
pub fn icosphere(center: V3, r: f64, subdiv: u32) -> Vec<[V3; 3]> {
    let t = (1.0 + 5f64.sqrt()) / 2.0;
    let raw = [
        [-1.0, t, 0.0],
        [1.0, t, 0.0],
        [-1.0, -t, 0.0],
        [1.0, -t, 0.0],
        [0.0, -1.0, t],
        [0.0, 1.0, t],
        [0.0, -1.0, -t],
        [0.0, 1.0, -t],
        [t, 0.0, -1.0],
        [t, 0.0, 1.0],
        [-t, 0.0, -1.0],
        [-t, 0.0, 1.0],
    ];
    let norm = |v: V3| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let v: Vec<V3> = raw.iter().map(|&p| norm(p)).collect();
    let faces = [
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    let mut tris: Vec<[V3; 3]> = faces.iter().map(|f| [v[f[0]], v[f[1]], v[f[2]]]).collect();
    for _ in 0..subdiv {
        let mut next = Vec::with_capacity(tris.len() * 4);
        for [a, b, c] in tris {
            let m = |p: V3, q: V3| norm([(p[0] + q[0]) * 0.5, (p[1] + q[1]) * 0.5, (p[2] + q[2]) * 0.5]);
            let (ab, bc, ca) = (m(a, b), m(b, c), m(c, a));
            next.extend_from_slice(&[[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]);
        }
        tris = next;
    }
    tris.into_iter()
        .map(|t| t.map(|p| [center[0] + r * p[0], center[1] + r * p[1], center[2] + r * p[2]]))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A binary file that is cut short, or has a corner that is not a number, is refused with what
    /// is wrong; bytes after the last triangle are left out.
    #[test]
    fn damaged_binary_files_are_refused() {
        let f = std::env::temp_dir().join(format!("fluidcraft-stl-damaged-{}.stl", std::process::id()));
        let tris = icosphere([0.0; 3], 1.0, 0);
        write_stl(&f, &tris).unwrap();
        let good = fs::read(&f).unwrap();
        let both = |bytes: &[u8]| {
            fs::write(&f, bytes).unwrap();
            let (a, b) = (read_stl(&f), read_stl_solids(&f));
            assert_eq!(a.as_ref().map_err(|e| e.to_string()).cloned(), b.map(|s| s.into_iter().flat_map(|(_, t)| t).collect()).map_err(|e| e.to_string()));
            a.map(|t| t.len()).map_err(|e| e.to_string())
        };
        assert_eq!(both(&good), Ok(20));
        assert_eq!(both(&[&good[..], b"made by a program that signs its files"].concat()), Ok(20));
        assert!(both(&good[..good.len() - 1]).unwrap_err().contains("it says it has 20 triangles and has room for 19"));
        assert!(both(&good[..84]).unwrap_err().contains("room for 0"));
        assert!(both(&good[..60]).is_err());
        let with = |at: usize, v: &[u8]| {
            let mut b = good.clone();
            b[at..at + v.len()].copy_from_slice(v);
            b
        };
        for bad in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
            assert!(both(&with(84 + 50 * 6 + 12 + 16, &bad.to_le_bytes())).unwrap_err().contains("triangle 7 of the STL file has a corner that is not a number"));
        }
        assert!(both(&with(80, &u32::MAX.to_le_bytes())).unwrap_err().contains("4294967295 triangles"));
        assert!(both(&with(80, &[0; 4])).unwrap_err().contains("no triangles"));
        // a spoiled normal does not matter: it is not used
        assert_eq!(both(&with(84, &f32::NAN.to_le_bytes())), Ok(20));
        // text files are read as text, whatever their length
        let text = format!("solid {}\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid\n", "a".repeat(100));
        assert_eq!(both(text.as_bytes()), Ok(1));
        assert!(both(text.replace("vertex 1 0 0", "vertex 1 0 nan").as_bytes()).unwrap_err().contains("bad vertex line"));
        fs::remove_file(&f).ok();
    }
}
