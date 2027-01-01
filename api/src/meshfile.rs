// SPDX-License-Identifier: AGPL-3.0-or-later
//! FluidCraft's own file for a generated mesh (`.fcmesh`), kept next to the case file so a run
//! uses the mesh instead of making it again.
//!
//! A plain little-endian binary layout:
//!
//! | what | layout |
//! |---|---|
//! | magic | the 8 bytes `FCMESH01` (the digits are the layout version) |
//! | inputs hash | text: `u32` byte count, then UTF-8 |
//! | counts | `u64` points, faces, internal faces, face points; `u32` patches, cell zones, face zones |
//! | points | `3 × f64` per point, metres |
//! | faces | `u32` point count per face, then all faces' point indices as `u32` |
//! | owner, neighbour | `u32` per face, `u32` per internal face |
//! | patches | text name, text kind (`patch`, `wall`, `symmetryPlane`, `empty`), `u64` start, `u64` length |
//! | zones | cell zones, then face zones: text name, `u64` count, `u32` items |
//! | end | the 4 bytes `END.` |
//!
//! The inputs hash is the one the case's mesh object keeps ([`fluidcraft::case::MeshState`]),
//! so a file left over from other settings is never taken for the mesh of these ones.

use fluidcraft_case::restart::{move_into_place, PATIENCE};
use fluidcraft_mesh::{Patch, PatchKind, PolyMesh, Zone};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

const MAGIC: &[u8; 8] = b"FCMESH01";
const END: &[u8; 4] = b"END.";

/// File extension of a stored mesh.
pub const EXTENSION: &str = "fcmesh";

struct W<T: Write>(T);

impl<T: Write> W<T> {
    fn u32(&mut self, v: usize) -> std::io::Result<()> {
        let v = u32::try_from(v).map_err(|_| std::io::Error::other("the mesh is too large for a .fcmesh file (more than 4 billion items)"))?;
        self.0.write_all(&v.to_le_bytes())
    }
    fn u64(&mut self, v: usize) -> std::io::Result<()> {
        self.0.write_all(&(v as u64).to_le_bytes())
    }
    fn f64(&mut self, v: f64) -> std::io::Result<()> {
        self.0.write_all(&v.to_le_bytes())
    }
    fn text(&mut self, s: &str) -> std::io::Result<()> {
        self.u32(s.len())?;
        self.0.write_all(s.as_bytes())
    }
}

/// Write `mesh` to `path`, tagged with `inputs_hash`. Writes a temporary file first and moves it
/// into place, so a reader never sees half a mesh.
pub fn write(path: &Path, mesh: &PolyMesh, inputs_hash: &str) -> Result<(), String> {
    let tmp = path.with_extension(format!("{EXTENSION}.part"));
    let r = (|| -> std::io::Result<()> {
        if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(d)?;
        }
        let mut w = W(BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp)?));
        w.0.write_all(MAGIC)?;
        w.text(inputs_hash)?;
        let n_face_points: usize = mesh.faces().map(<[usize]>::len).sum();
        w.u64(mesh.n_points())?;
        w.u64(mesh.n_faces())?;
        w.u64(mesh.n_internal_faces())?;
        w.u64(n_face_points)?;
        w.u32(mesh.patches().len())?;
        w.u32(mesh.cell_zones.len())?;
        w.u32(mesh.face_zones.len())?;
        for p in mesh.points() {
            for c in p {
                w.f64(*c)?;
            }
        }
        for f in mesh.faces() {
            w.u32(f.len())?;
        }
        for f in mesh.faces() {
            for &p in f {
                w.u32(p)?;
            }
        }
        for &c in mesh.owner() {
            w.u32(c)?;
        }
        for &c in mesh.neighbour() {
            w.u32(c)?;
        }
        for p in mesh.patches() {
            w.text(&p.name)?;
            w.text(p.kind.foam_name())?;
            w.u64(p.start)?;
            w.u64(p.len)?;
        }
        for z in mesh.cell_zones.iter().chain(&mesh.face_zones) {
            w.text(&z.name)?;
            w.u64(z.items.len())?;
            for &i in &z.items {
                w.u32(i)?;
            }
        }
        w.0.write_all(END)?;
        w.0.flush()?;
        drop(w);
        move_into_place(&tmp, path, PATIENCE)
    })();
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r.map_err(|e| format!("{}: {e}", path.display()))
}

struct R<T: Read>(T);

impl<T: Read> R<T> {
    fn bytes(&mut self, n: usize) -> std::io::Result<Vec<u8>> {
        let mut b = vec![0u8; n];
        self.0.read_exact(&mut b)?;
        Ok(b)
    }
    fn u32(&mut self) -> std::io::Result<usize> {
        let mut b = [0u8; 4];
        self.0.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b) as usize)
    }
    fn u64(&mut self) -> std::io::Result<usize> {
        let mut b = [0u8; 8];
        self.0.read_exact(&mut b)?;
        usize::try_from(u64::from_le_bytes(b)).map_err(|_| std::io::Error::other("count too large"))
    }
    fn text(&mut self) -> std::io::Result<String> {
        let n = self.u32()?;
        if n > 1 << 20 {
            return Err(std::io::Error::other("text too long"));
        }
        String::from_utf8(self.bytes(n)?).map_err(|_| std::io::Error::other("text is not UTF-8"))
    }
    /// `n` little-endian `u32`s.
    fn u32s(&mut self, n: usize) -> std::io::Result<Vec<usize>> {
        let mut out = Vec::with_capacity(n);
        let mut buf = vec![0u8; 4 * n.min(1 << 18)];
        let mut left = n;
        while left > 0 {
            let k = left.min(1 << 18);
            self.0.read_exact(&mut buf[..4 * k])?;
            out.extend(buf[..4 * k].as_chunks::<4>().0.iter().map(|c| u32::from_le_bytes(*c) as usize));
            left -= k;
        }
        Ok(out)
    }
}

/// The inputs hash a stored mesh was made for, read from the file's start only.
pub fn read_hash(path: &Path) -> Result<String, String> {
    let r = (|| -> std::io::Result<String> {
        let mut r = R(BufReader::new(std::fs::File::open(path)?));
        if &r.bytes(8)?[..] != MAGIC {
            return Err(std::io::Error::other("not a FluidCraft mesh file"));
        }
        r.text()
    })();
    r.map_err(|e| format!("{}: {e}", path.display()))
}

/// Read a stored mesh and the inputs hash it was made for.
pub fn read(path: &Path) -> Result<(PolyMesh, String), String> {
    let r = (|| -> Result<(PolyMesh, String), String> {
        let io = |e: std::io::Error| e.to_string();
        let mut r = R(BufReader::with_capacity(1 << 20, std::fs::File::open(path).map_err(io)?));
        if &r.bytes(8).map_err(io)?[..] != MAGIC {
            return Err("not a FluidCraft mesh file (or one of a newer FluidCraft)".into());
        }
        let hash = r.text().map_err(io)?;
        let (np, nf, ni, nfp) = (r.u64().map_err(io)?, r.u64().map_err(io)?, r.u64().map_err(io)?, r.u64().map_err(io)?);
        let (npatch, ncz, nfz) = (r.u32().map_err(io)?, r.u32().map_err(io)?, r.u32().map_err(io)?);
        // a damaged count would ask for absurd memory: the file must hold that much
        let size = std::fs::metadata(path).map_err(io)?.len() as usize;
        if np.saturating_mul(24).saturating_add(nf.saturating_mul(8)).saturating_add(nfp.saturating_mul(4)) > size || ni > nf {
            return Err("the file is shorter than its counts say: it is damaged".into());
        }
        let mut points = Vec::with_capacity(np);
        let raw = r.bytes(24 * np).map_err(io)?;
        for c in raw.as_chunks::<24>().0 {
            let f = |k: usize| f64::from_le_bytes(c[8 * k..8 * k + 8].try_into().unwrap());
            points.push([f(0), f(1), f(2)]);
        }
        let sizes = r.u32s(nf).map_err(io)?;
        if sizes.iter().sum::<usize>() != nfp {
            return Err("the face sizes do not add up: the file is damaged".into());
        }
        let flat = r.u32s(nfp).map_err(io)?;
        let mut faces = Vec::with_capacity(nf);
        let mut at = 0;
        for n in sizes {
            faces.push(flat[at..at + n].to_vec());
            at += n;
        }
        let owner = r.u32s(nf).map_err(io)?;
        let neighbour = r.u32s(ni).map_err(io)?;
        let mut patches = Vec::with_capacity(npatch);
        for _ in 0..npatch {
            let name = r.text().map_err(io)?;
            let kind = PatchKind::from_foam(&r.text().map_err(io)?);
            let (start, len) = (r.u64().map_err(io)?, r.u64().map_err(io)?);
            patches.push(Patch { name, kind, start, len });
        }
        let mut zones = vec![];
        for _ in 0..ncz + nfz {
            let name = r.text().map_err(io)?;
            let n = r.u64().map_err(io)?;
            if n > size {
                return Err("a zone is longer than the file: it is damaged".into());
            }
            zones.push(Zone { name, items: r.u32s(n).map_err(io)? });
        }
        if &r.bytes(4).map_err(io)?[..] != END {
            return Err("the file does not end where its counts say: it is damaged".into());
        }
        let mut mesh = PolyMesh::new(points, faces, owner, neighbour, patches).map_err(|e| e.to_string())?;
        mesh.face_zones = zones.split_off(ncz);
        mesh.cell_zones = zones;
        Ok((mesh, hash))
    })();
    r.map_err(|e| format!("{}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    #[test]
    fn a_mesh_reads_back_as_it_was_written() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-fcmesh-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut m = BlockMesh::new([3, 2, 2], [0.0; 3], [3.0, 1.0, 1.0]).side(0, "domain/x-", PatchKind::Patch).side(2, "wall", PatchKind::Wall).build().unwrap();
        m.cell_zones.push(Zone { name: "porous".into(), items: vec![0, 4, 7] });
        m.face_zones.push(Zone { name: "baffle".into(), items: vec![2] });
        let path = dir.join("m.fcmesh");
        write(&path, &m, "abc123").unwrap();
        assert_eq!(read_hash(&path).unwrap(), "abc123");
        let (back, hash) = read(&path).unwrap();
        assert_eq!(hash, "abc123");
        assert_eq!((back.n_cells(), back.n_faces(), back.n_points(), back.n_internal_faces()), (m.n_cells(), m.n_faces(), m.n_points(), m.n_internal_faces()));
        assert_eq!(back.points(), m.points());
        assert_eq!(back.owner(), m.owner());
        assert_eq!(back.neighbour(), m.neighbour());
        assert_eq!(back.patches(), m.patches());
        assert!(back.faces().zip(m.faces()).all(|(a, b)| a == b));
        assert_eq!((back.cell_zones.clone(), back.face_zones.clone()), (m.cell_zones.clone(), m.face_zones.clone()));
        assert!((back.volume() - 3.0).abs() < 1e-12);
        // a cut-off file is refused with a reason
        let bytes = std::fs::read(&path).unwrap();
        let cut = dir.join("cut.fcmesh");
        std::fs::write(&cut, &bytes[..bytes.len() - 10]).unwrap();
        assert!(read(&cut).unwrap_err().contains("cut.fcmesh"));
        std::fs::write(&cut, b"something else").unwrap();
        assert!(read_hash(&cut).unwrap_err().contains("not a FluidCraft mesh file"));
        std::fs::remove_dir_all(&dir).ok();
    }
}
