// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mesh study of the differentially heated cavity (de Vahl Davis 1983) at Ra = 10³ … 10⁶:
//! `cargo run --release -p fluidcraft-fv --example heated_cavity [ra …]`. Prints one line per
//! run with the mean, largest and smallest Nusselt numbers of the hot wall, the velocity maxima
//! on the mid-planes and their deviation from the benchmark.

#[allow(dead_code)]
#[path = "../tests/common/cavity.rs"]
mod cavity;

use cavity::{cavity, DE_VAHL_DAVIS};
use fluidcraft_mesh::block::CellShape;

fn main() {
    let args: Vec<f64> = std::env::args().skip(1).filter_map(|a| a.parse().ok()).collect();
    let ras = if args.is_empty() {
        vec![1e3, 1e4, 1e5, 1e6]
    } else {
        args
    };
    println!(
        "| Ra | mesh | iterations | Nu mean | err | Nu max | Nu min | u_max (y) | err | v_max (x) | err | Nu cold |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|");
    for ra in ras {
        let b = DE_VAHL_DAVIS
            .iter()
            .find(|b| b.ra == ra)
            .expect("Ra must be 1e3, 1e4, 1e5 or 1e6");
        let meshes: &[usize] = if ra < 2e4 { &[20, 40, 80] } else { &[40, 80, 160] };
        for &n in meshes {
            let t = std::time::Instant::now();
            let r = cavity(ra, n, CellShape::Hex);
            let pct = |a: f64, b: f64| 100.0 * (a / b - 1.0);
            println!(
                "| {ra:.0e} | {n}² | {} | {:.4} | {:+.2} % | {:.3} | {:.3} | {:.3} ({:.3}) | {:+.2} % | {:.3} ({:.4}) | {:+.2} % | {:.4} |  ({:.0} s)",
                r.iterations, r.nu_mean, pct(r.nu_mean, b.nu_mean), r.nu_max, r.nu_min, r.u_max, r.y_u_max, pct(r.u_max, b.u_max), r.v_max, r.x_v_max, pct(r.v_max, b.v_max), r.nu_cold, t.elapsed().as_secs_f64()
            );
        }
    }
}
