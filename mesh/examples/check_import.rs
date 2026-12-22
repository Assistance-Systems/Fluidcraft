// SPDX-License-Identifier: AGPL-3.0-or-later
//! Inspect an imported Gmsh volume or a 2D mesh extruded to the DFG depth.
use fluidcraft_mesh::{gmsh, quality};
use std::path::Path;

fn main() {
    let path = std::env::args().nth(1).expect("pass a Gmsh file");
    let mesh = gmsh::read(Path::new(&path), 0.01).expect("Gmsh import");
    let q = quality::check(&mesh);
    let a = quality::audit::inspect(&mesh);
    println!("cells={} max_angle={} bad_cells={} invalid_cells={} invalid_internal={} invalid_boundary={} jumps={}",q.n_cells,q.max_non_orthogonality,q.n_bad_cells,a.invalid_cells.len(),a.invalid_internal.len(),a.invalid_boundary.len(),a.worst_jumps().count());
    for &f in a
        .invalid_internal
        .iter()
        .chain(&a.invalid_boundary)
        .take(100)
    {
        println!(
            "face={f} owner={} neighbour={:?} centre={:?}",
            mesh.owner()[f],
            mesh.neighbour().get(f),
            mesh.face_centres()[f]
        );
    }
    for &c in a.invalid_cells.iter().take(100) {
        println!(
            "cell={c} centre={:?} volume={}",
            mesh.cell_centres()[c],
            mesh.cell_volumes()[c]
        );
    }
    if !a.valid() {
        std::process::exit(1);
    }
}
