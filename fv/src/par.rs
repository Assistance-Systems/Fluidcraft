//! Parallel loops over cells and faces whose results do not depend on the thread count.
//!
//! A face loop that adds into its two cells ("scatter") cannot run in parallel without races.
//! These helpers turn it around: every cell gathers its own faces. `cell_faces` lists a cell's
//! faces in increasing face order, the order of the serial face loop, so each cell adds the same
//! numbers in the same order and the sums are bit for bit those of the serial loop.

use crate::FvMesh;

/// Items per parallel task: enough work per task that scheduling costs little.
pub const MIN_LEN: usize = 2048;

/// Per cell Σ over its faces of `face[f]` (owner) or `−face[f]` (neighbour): the net outflow
/// of a face quantity given positive out of the owner. Boundary faces count for their owner.
pub fn net_out(m: &FvMesh, face: &[f64]) -> Vec<f64> {
    let own = m.mesh.owner();
    let ni = m.n_internal();
    crate::team::map(m.n_cells(), MIN_LEN, |c| {
        let mut s = 0.0;
        for &f in m.mesh.cell_faces(c) {
            if own[f] == c {
                s += face[f];
            } else if f < ni {
                s -= face[f];
            }
        }
        s
    })
}

/// `(0..n).map(f).collect()` in parallel.
pub fn map<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    crate::team::map(n, MIN_LEN, f)
}

/// `for i in 0..v.len() { v[i] = f(i, v[i]) }` in parallel.
pub fn update<T: Send + Copy>(v: &mut [T], f: impl Fn(usize, T) -> T + Sync + Send) {
    crate::team::chunks_mut(v, MIN_LEN, |k, xs| {
        for (j, x) in xs.iter_mut().enumerate() {
            *x = f(k * MIN_LEN + j, *x);
        }
    });
}
