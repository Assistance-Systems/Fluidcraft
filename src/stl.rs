//! STL input/output (binary and ASCII) and an icosphere generator for test geometry.

use crate::geometry::V3;
use std::fs;
use std::io::{self, Write};
use std::path::Path;

pub fn read_stl(path: &Path) -> io::Result<Vec<[V3; 3]>> {
    let bytes = fs::read(path)?;
    if bytes.len() >= 84 {
        let n = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
        if 84 + 50 * n == bytes.len() {
            let f = |o: usize| f32::from_le_bytes([bytes[o], bytes[o + 1], bytes[o + 2], bytes[o + 3]]) as f64;
            return Ok((0..n)
                .map(|t| {
                    let b = 84 + 50 * t + 12;
                    let v = |k: usize| [f(b + 12 * k), f(b + 12 * k + 4), f(b + 12 * k + 8)];
                    [v(0), v(1), v(2)]
                })
                .collect());
        }
    }
    let text = String::from_utf8_lossy(&bytes);
    let mut verts = Vec::new();
    for line in text.lines() {
        let mut it = line.split_whitespace();
        if it.next() == Some("vertex") {
            let v: Vec<f64> = it.take(3).map(|s| s.parse().unwrap_or(f64::NAN)).collect();
            if v.len() == 3 && v.iter().all(|x| x.is_finite()) {
                verts.push([v[0], v[1], v[2]]);
            } else {
                return Err(io::Error::new(io::ErrorKind::InvalidData, format!("bad vertex line: {line}")));
            }
        }
    }
    if verts.is_empty() || verts.len() % 3 != 0 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "not a valid STL file"));
    }
    Ok(verts.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect())
}

/// Read an STL file as named solids. An ASCII file with several `solid NAME … endsolid`
/// blocks gives one entry per block, so a part exported in pieces keeps its surface names;
/// a binary file or unnamed solid gives one entry with an empty name.
pub fn read_stl_solids(path: &Path) -> io::Result<Vec<(String, Vec<[V3; 3]>)>> {
    let bytes = fs::read(path)?;
    let binary = bytes.len() >= 84 && {
        let n = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
        84 + 50 * n == bytes.len()
    };
    if binary {
        return Ok(vec![(String::new(), read_stl(path)?)]);
    }
    let text = String::from_utf8_lossy(&bytes);
    let mut out: Vec<(String, Vec<V3>)> = vec![];
    for line in text.lines() {
        let t = line.trim_start();
        let mut it = t.split_whitespace();
        match it.next() {
            Some("solid") => out.push((t["solid".len()..].trim().to_string(), vec![])),
            Some("vertex") => {
                let v: Vec<f64> = it.take(3).map(|s| s.parse().unwrap_or(f64::NAN)).collect();
                if v.len() != 3 || !v.iter().all(|x| x.is_finite()) {
                    return Err(io::Error::new(io::ErrorKind::InvalidData, format!("bad vertex line: {line}")));
                }
                if out.is_empty() {
                    out.push((String::new(), vec![]));
                }
                if let Some(last) = out.last_mut() {
                    last.1.push([v[0], v[1], v[2]]);
                }
            }
            _ => {}
        }
    }
    let mut solids = vec![];
    for (name, verts) in out {
        if verts.len() % 3 != 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "not a valid STL file"));
        }
        if !verts.is_empty() {
            solids.push((name, verts.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect()));
        }
    }
    if solids.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "not a valid STL file"));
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
