//! A mesh's topology on the device: owner, neighbour and the cells' faces as 32-bit indices.
//!
//! The topology depends on the mesh only, so it is uploaded once and kept (see [`MeshKey`]).
//! Besides the plain arrays other kernels will want (`owner`, `neighbour`, the cells' faces in a
//! compressed-row layout), the matrix product has its own layout of the *internal* faces of each
//! cell, in increasing face order (the order of the serial face loop and of [`crate::par`]): an
//! entry is the face with a bit that says whether the cell is its neighbour, and the cell on the
//! other side. A row's matrix product then reads the face's coefficient and the other cell's value
//! and nothing else, and needs no atomics.
//!
//! # Chunks
//!
//! A shader binds at most [`GpuContext::max_binding_bytes`] of one buffer (128 MiB through
//! Direct3D 12). The vectors are bound whole, but the entries and the faces' coefficients grow with
//! the face count, so the matrix product runs in *chunks* of consecutive rows whose entries and
//! faces fit in one window of each array; every chunk binds its windows of the same buffers. A mesh
//! that fits is one chunk. Windows are small for meshes whose faces are numbered with the cells (the
//! cell-by-cell numbering of the block mesher, or after bandwidth reduction); a mesh whose cells
//! reach faces all over the numbering can need windows larger than the limit, and then the upload
//! says so instead of failing in the driver.

use super::context::GpuContext;
use crate::FvMesh;
use std::sync::Arc;

/// What a cached upload is keyed by: the mesh's addressing, sizes and a sample of it (as the
/// compressed rows of the mixed-precision solver are in [`crate::solve`]).
pub type MeshKey = [usize; 5];

/// The key of `m`: the addresses of its owner and neighbour lists, the cell and internal-face
/// counts and a sample of the addressing.
pub fn mesh_key(m: &FvMesh) -> MeshKey {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sample = (0..nb.len()).step_by(61).fold(0usize, |h, f| h.rotate_left(7) ^ own[f] ^ nb[f].rotate_left(29));
    [own.as_ptr() as usize, nb.as_ptr() as usize, m.n_cells(), nb.len(), sample]
}

/// Rows `c0..c1` of the matrix product and the windows of the entries and the faces they use.
/// The window starts are aligned to the device's storage-buffer offset alignment (so they can be
/// a little before the first entry or face used).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Chunk {
    pub c0: u32,
    pub c1: u32,
    /// First entry and number of entries of the window.
    pub e_base: u32,
    pub e_len: u32,
    /// First face and number of faces of the window.
    pub f_base: u32,
    pub f_len: u32,
}

pub struct GpuMesh {
    pub ctx: Arc<GpuContext>,
    pub key: MeshKey,
    pub n_cells: usize,
    pub n_faces: usize,
    pub n_internal: usize,
    /// Entries of the matrix product: two per internal face.
    pub n_entries: usize,
    /// Owner cell of every face (`u32 × n_faces`).
    pub owner: wgpu::Buffer,
    /// Neighbour cell of every internal face (`u32 × n_internal`).
    pub neighbour: wgpu::Buffer,
    /// Cell `c` has the faces `cell_faces[cell_start[c] .. cell_start[c + 1]]`, in increasing
    /// order, boundary faces included (`u32 × (n_cells + 1)` and `u32 × cell_start[n_cells]`).
    pub cell_start: wgpu::Buffer,
    pub cell_faces: wgpu::Buffer,
    /// Row `c` of the matrix product has the entries `row_start[c] .. row_start[c + 1]` (global
    /// entry numbers, `u32 × (n_cells + 1)`).
    pub row_start: wgpu::Buffer,
    /// `(face | neighbour_bit << 31, other cell)` per entry (`vec2<u32> × n_entries`).
    pub entries: wgpu::Buffer,
    pub chunks: Vec<Chunk>,
    /// Bytes of the largest window the chunks were made for.
    pub budget: u64,
}

fn u32s(v: &[u32]) -> &[u8] {
    bytemuck::cast_slice(v)
}

fn align_down(v: usize, g: usize) -> usize {
    v / g * g
}

impl GpuMesh {
    /// Upload `m`, with windows as large as the device binds.
    pub fn upload(ctx: &Arc<GpuContext>, m: &FvMesh) -> Result<GpuMesh, String> {
        Self::upload_with_budget(ctx, m, ctx.max_binding_bytes())
    }

    /// Upload `m` with windows of at most `budget` bytes (a smaller budget than the device's makes
    /// more chunks: for tests, or to leave room).
    pub fn upload_with_budget(ctx: &Arc<GpuContext>, m: &FvMesh, budget: u64) -> Result<GpuMesh, String> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (n, ni, nf) = (m.n_cells(), m.n_internal(), own.len());
        if nf >= 1 << 31 || n >= 1 << 31 {
            return Err(format!("mesh with {n} cells and {nf} faces does not fit 32-bit indices on the GPU"));
        }
        // the topology in 32-bit numbers
        let owner: Vec<u32> = own.iter().map(|&c| c as u32).collect();
        let neighbour: Vec<u32> = nb.iter().map(|&c| c as u32).collect();
        let mut cell_start = Vec::with_capacity(n + 1);
        let mut cell_faces: Vec<u32> = Vec::with_capacity(2 * nf);
        let mut row_start = Vec::with_capacity(n + 1);
        let mut entries: Vec<u32> = Vec::with_capacity(4 * ni);
        for c in 0..n {
            cell_start.push(cell_faces.len() as u32);
            row_start.push((entries.len() / 2) as u32);
            for &f in m.mesh.cell_faces(c) {
                cell_faces.push(f as u32);
                if f < ni {
                    if own[f] == c {
                        entries.extend_from_slice(&[f as u32, nb[f] as u32]);
                    } else {
                        entries.extend_from_slice(&[f as u32 | 1 << 31, own[f] as u32]);
                    }
                }
            }
        }
        cell_start.push(cell_faces.len() as u32);
        row_start.push((entries.len() / 2) as u32);
        let n_entries = entries.len() / 2;
        if cell_faces.len() >= u32::MAX as usize {
            return Err("the cells' faces do not fit 32-bit indices on the GPU".into());
        }

        // windows
        let align = ctx.limits.min_storage_buffer_offset_alignment.max(4) as usize;
        let (ge, gf) = ((align / 8).max(1), (align / 4).max(1));
        let cap = (budget / 8) as usize;
        let chunks = make_chunks(&row_start, &entries, ni, ge, gf, cap)?;

        // buffers: padded at the end so that an aligned window of a few entries stays inside
        let max_buffer = ctx.limits.max_buffer_size;
        let sized = |name: &str, bytes: usize| -> Result<(), String> {
            if bytes as u64 > max_buffer {
                Err(format!(
                    "{name} needs {} MiB but the device allows buffers of {} MiB",
                    bytes >> 20,
                    max_buffer >> 20
                ))
            } else {
                Ok(())
            }
        };
        sized("the entries of the matrix product", (n_entries + ge + 4) * 8)?;
        sized("the cells' faces", cell_faces.len() * 4)?;
        sized("the faces' owners", nf * 4)?;
        let pad = |mut v: Vec<u32>, extra: usize| {
            v.resize(v.len() + extra, 0);
            v
        };
        let entries = pad(entries, 2 * (ge + 4));
        Ok(GpuMesh {
            ctx: ctx.clone(),
            key: mesh_key(m),
            n_cells: n,
            n_faces: nf,
            n_internal: ni,
            n_entries,
            owner: ctx.storage_from("owner", u32s(&owner)),
            neighbour: ctx.storage_from("neighbour", u32s(&neighbour)),
            cell_start: ctx.storage_from("cell_start", u32s(&cell_start)),
            cell_faces: ctx.storage_from("cell_faces", u32s(&cell_faces)),
            row_start: ctx.storage_from("row_start", u32s(&row_start)),
            entries: ctx.storage_from("entries", u32s(&entries)),
            chunks,
            budget,
        })
    }

    /// Bytes of device memory the topology takes.
    pub fn bytes(&self) -> usize {
        4 * (self.n_faces + self.n_internal + 2 * (self.n_cells + 1) + 2 * self.n_faces) + 8 * self.n_entries
    }
}

/// Split the rows into chunks whose entries and faces fit windows of `cap` elements (`ge`, `gf`:
/// the alignment of window starts in entries and faces).
fn make_chunks(row_start: &[u32], entries: &[u32], ni: usize, ge: usize, gf: usize, cap: usize) -> Result<Vec<Chunk>, String> {
    let n = row_start.len() - 1;
    let n_entries = row_start[n] as usize;
    let whole = Chunk { c0: 0, c1: n as u32, e_base: 0, e_len: n_entries as u32, f_base: 0, f_len: ni as u32 };
    if n_entries + ge <= cap && ni + gf <= cap {
        return Ok(vec![whole]);
    }
    let mut chunks = Vec::new();
    let mut c0 = 0usize;
    // the faces the chunk's rows touch: smallest and one past the largest
    let (mut fmin, mut fmax) = (usize::MAX, 0usize);
    let close = |c0: usize, c1: usize, fmin: usize, fmax: usize| -> Chunk {
        let e_base = align_down(row_start[c0] as usize, ge);
        let (f_base, f_end) = if fmin == usize::MAX { (0, 0) } else { (align_down(fmin, gf), fmax) };
        Chunk {
            c0: c0 as u32,
            c1: c1 as u32,
            e_base: e_base as u32,
            e_len: (row_start[c1] as usize - e_base) as u32,
            f_base: f_base as u32,
            f_len: (f_end - f_base) as u32,
        }
    };
    let mut c = 0usize;
    while c < n {
        let (a, b) = (row_start[c] as usize, row_start[c + 1] as usize);
        let (mut cmin, mut cmax) = (usize::MAX, 0usize);
        for k in a..b {
            let f = (entries[2 * k] & 0x7fff_ffff) as usize;
            cmin = cmin.min(f);
            cmax = cmax.max(f + 1);
        }
        let (nmin, nmax) = (fmin.min(cmin), fmax.max(cmax));
        let e_len = b - align_down(row_start[c0] as usize, ge);
        let f_len = if nmin == usize::MAX { 0 } else { nmax - align_down(nmin, gf) };
        if e_len + ge > cap || f_len + gf > cap {
            if c == c0 {
                return Err(format!(
                    "cell {c} alone needs windows of {e_len} entries and {f_len} faces, over the {cap} the device binds: \
                     renumber the faces with the cells or use a device with larger storage-buffer bindings"
                ));
            }
            chunks.push(close(c0, c, fmin, fmax));
            c0 = c;
            (fmin, fmax) = (usize::MAX, 0);
            continue;
        }
        (fmin, fmax) = (nmin, nmax);
        c += 1;
    }
    chunks.push(close(c0, n, fmin, fmax));
    Ok(chunks)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1-D chain of `n` cells, faces numbered with the cells: window sizes stay small.
    fn chain(n: usize) -> (Vec<u32>, Vec<u32>) {
        let mut row = vec![0u32];
        let mut ent = Vec::new();
        for c in 0..n {
            if c > 0 {
                ent.extend_from_slice(&[(c - 1) as u32 | 1 << 31, (c - 1) as u32]);
            }
            if c + 1 < n {
                ent.extend_from_slice(&[c as u32, (c + 1) as u32]);
            }
            row.push((ent.len() / 2) as u32);
        }
        (row, ent)
    }

    #[test]
    fn chunks_cover_all_rows_in_order() {
        let (row, ent) = chain(1000);
        let chunks = make_chunks(&row, &ent, 999, 2, 4, 100).unwrap();
        assert!(chunks.len() > 10);
        assert_eq!(chunks[0].c0, 0);
        assert_eq!(chunks.last().unwrap().c1, 1000);
        for w in chunks.windows(2) {
            assert_eq!(w[0].c1, w[1].c0);
        }
        for c in &chunks {
            assert!(c.e_len as usize + 2 <= 100 && c.f_len as usize + 4 <= 100, "{c:?}");
            // every entry of the chunk's rows lies in its window
            for k in row[c.c0 as usize] as usize..row[c.c1 as usize] as usize {
                assert!(k >= c.e_base as usize && k < (c.e_base + c.e_len) as usize);
                let f = (ent[2 * k] & 0x7fff_ffff) as usize;
                assert!(f >= c.f_base as usize && f < (c.f_base + c.f_len) as usize);
            }
            assert_eq!(c.e_base % 2, 0);
            assert_eq!(c.f_base % 4, 0);
        }
    }

    #[test]
    fn one_chunk_when_it_fits() {
        let (row, ent) = chain(100);
        assert_eq!(make_chunks(&row, &ent, 99, 2, 4, 10_000).unwrap().len(), 1);
    }

    #[test]
    fn a_window_over_the_limit_is_an_error() {
        let (row, ent) = chain(100);
        assert!(make_chunks(&row, &ent, 99, 2, 4, 3).is_err());
    }
}
