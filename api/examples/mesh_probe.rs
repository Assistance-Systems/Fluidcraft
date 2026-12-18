// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mesh a case with the automated mesher and print the snap and prism layer reports: `cargo run --release -p fluidcraft-api --example mesh_probe -- case.fluidcraft.toml`
use fluidcraft::case::Case;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let case = Case::load(std::path::Path::new(&p)).unwrap();
    let t = std::time::Instant::now();
    let (plan, m) = fluidcraft_api::fv::automated_mesh(&case).unwrap();
    println!("layers planned {} first {:.3e} total {:.3e} ratio {}", plan.prism_layers.value, plan.first_layer.value, plan.total_thickness.value, plan.prism_ratio.value);
    println!("cells {} time {:?}", m.mesh.n_cells(), t.elapsed());
    println!("snap {:?}", m.snap);
    println!("layers {:?}", m.layers);
    for w in &m.warnings { println!("W: {w}"); }
}
