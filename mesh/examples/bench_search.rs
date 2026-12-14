// SPDX-License-Identifier: AGPL-3.0-or-later
//! Benchmark of the spatial search: `cargo run --release -p fluidcraft-mesh --example bench_search [n]`.
//! Builds an n³ block (default 60, distorted, hexahedra and tetrahedra), then times index
//! construction, point location and inside/outside tests on its boundary.

use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::search::{CellIndex, SurfaceIndex};
use std::time::Instant;

fn main() {
    let n: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(60);
    for shape in [CellShape::Hex, CellShape::Tet] {
        let m = BlockMesh::new([n; 3], [0.0; 3], [1.0; 3]).shape(shape).distort(0.2).build().unwrap();
        let t = Instant::now();
        let idx = CellIndex::new(&m);
        let t_build = t.elapsed().as_secs_f64();
        let q = 200_000;
        let mut s = 12345u64;
        let pts: Vec<[f64; 3]> = (0..q)
            .map(|_| {
                [0; 3].map(|_| {
                    s ^= s << 13;
                    s ^= s >> 7;
                    s ^= s << 17;
                    (s >> 11) as f64 / (1u64 << 53) as f64
                })
            })
            .collect();
        let t = Instant::now();
        let found = pts.iter().filter(|p| idx.locate(**p).is_some()).count();
        let t_loc = t.elapsed().as_secs_f64();
        let names: Vec<&str> = m.patches().iter().map(|p| p.name.as_str()).collect();
        let t = Instant::now();
        let surf = SurfaceIndex::from_patches(&m, &names);
        let t_sbuild = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let inside = pts.iter().take(q / 10).filter(|p| surf.inside(**p)).count();
        let t_in = t.elapsed().as_secs_f64();
        println!(
            "{shape:?}: {} cells, index {:.2} s, locate {:.2} µs/pt ({found}/{q} found); surface {} tris, build {:.2} s, inside {:.2} µs/pt ({inside}/{})",
            m.n_cells(),
            t_build,
            t_loc / q as f64 * 1e6,
            surf.n_triangles(),
            t_sbuild,
            t_in / (q / 10) as f64 * 1e6,
            q / 10
        );
    }
}
