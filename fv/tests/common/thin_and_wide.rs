// SPDX-License-Identifier: AGPL-3.0-or-later
//! Small meshes where thin cells and thick ones meet: for noise in a fluid at rest (`noise_dies_out.rs`), and for the comparison of the graphics card with
//! the processor (`gpu/testing.rs` of the crate). Their sides have the names of [`SIDE_NAMES`], and the floor is `ymin`.

use fluidcraft_mesh::block::{BlockMesh, SIDE_NAMES};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh, V3};

/// A number between 0 and 1 that `k` has for good.
pub fn any(k: u64) -> f64 {
    let mut x = k.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xBF58_476D_1CE4_E5B9;
    x ^= x >> 31;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 29;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

/// A plane mesh one cell thick of the tiles [x from, x to, y from, y to] that fill a room between them. They need not meet corner to corner: where
/// others have their corners on a side of one, that side is several faces.
fn patchwork(tiles: &[[f64; 4]]) -> PolyMesh {
    let mut corners: Vec<[f64; 2]> = tiles.iter().flat_map(|t| [[t[0], t[2]], [t[1], t[2]], [t[1], t[3]], [t[0], t[3]]]).collect();
    corners.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    corners.dedup();
    let n = corners.len();
    let on = |x: [f64; 2], y: [f64; 2]| -> Vec<usize> { (0..n).filter(|k| (x[0]..=x[1]).contains(&corners[*k][0]) && (y[0]..=y[1]).contains(&corners[*k][1])).collect() };
    let cell = |t: &[f64; 4]| {
        // round the tile: along the bottom, up, back along the top, and down (the corners are in the order of x, and then of y)
        let (bottom, right, mut top, mut left) = (on([t[0], t[1]], [t[2]; 2]), on([t[1]; 2], [t[2], t[3]]), on([t[0], t[1]], [t[3]; 2]), on([t[0]; 2], [t[2], t[3]]));
        top.reverse();
        left.reverse();
        let round: Vec<usize> = [bottom, right, top, left].iter().flat_map(|side| side[..side.len() - 1].to_vec()).collect();
        let mut faces: Vec<Vec<usize>> = (0..round.len()).map(|k| (round[k], round[(k + 1) % round.len()])).map(|(a, b)| vec![a, b, b + n, a + n]).collect();
        faces.push(round.clone());
        faces.push(round.iter().map(|k| k + n).collect());
        faces
    };
    let cells: Vec<_> = tiles.iter().map(cell).collect();
    let points = [0.0, 1.0].iter().flat_map(|z| corners.iter().map(|x| [x[0], x[1], *z])).collect();
    let sides: Vec<_> = SIDE_NAMES.iter().enumerate().map(|(k, name)| PatchSpec::new(*name, if k < 4 { PatchKind::Patch } else { PatchKind::Empty })).collect();
    // (a side of the room is where all corners of a face are as far one way as the room goes)
    let ends = [corners[0][0], corners[n - 1][0], corners[0][1], corners[n - 1][1], 0.0, 1.0];
    build(points, &cells, &sides, |_, p| (0..6).find(|side| p.iter().all(|x| x[side / 2] == ends[*side])).unwrap()).unwrap()
}

/// A room of 5 × 5 m in cells of 1 m, half of them split into 8 × 8, with five layers of 1 mm on the floor.
fn wide_beside_narrow() -> PolyMesh {
    let mut tiles = vec![];
    for (j, i) in (0..5).flat_map(|j| (0..5).map(move |i| (j, i))) {
        let parts = if any(3000 + 5 * j + i) < 0.5 { 8 } else { 1 };
        let at = |whole: u64, part: u64| whole as f64 + part as f64 / parts as f64;
        for (b, a) in (0..parts).flat_map(|b| (0..parts).map(move |a| (b, a))) {
            let (x, y) = ([at(i, a), at(i, a + 1)], [at(j, b), at(j, b + 1)]);
            let layers = if j == 0 && b == 0 { 5 } else { 0 };
            tiles.extend((0..layers).map(|k| [x[0], x[1], 1e-3 * k as f64, 1e-3 * (k + 1) as f64]));
            tiles.push([x[0], x[1], y[0].max(1e-3 * layers as f64), y[1]]);
        }
    }
    patchwork(&tiles)
}

/// A room of 5 × 4 × 5 m in cells of 1 m over `layers` layers, on a floor whose corners lie up to `crooked` m above each other. Layer `k` is `thick(corner, k)` m thick at a corner,
/// and there the layers go up to `lean` times as far along the floor as they go up.
fn over_layers(layers: usize, crooked: f64, lean: f64, thick: impl Fn(u64, u64) -> f64) -> PolyMesh {
    let mut mesh = BlockMesh::new([5, 4 + layers, 5], [0.0; 3], [5.0, 4.0 + layers as f64, 5.0]).build().unwrap();
    let at = |p: &V3| {
        let corner = 100_000 + 100 * p[0].round() as u64 + p[2].round() as u64;
        let (floor, row) = (crooked * any(corner), p[1].round() as usize);
        let up: f64 = (0..row.min(layers)).map(|k| thick(corner, k as u64)).sum();
        // (the sides of the room stay where they are)
        let along = |x: f64, k: u64| if row > layers || !(0.5..=4.5).contains(&x) { x } else { x + lean * up * (2.0 * any(100 * corner + k) - 1.0) };
        [along(p[0], 90), floor + up + row.saturating_sub(layers) as f64 / 4.0 * (4.0 - floor - up), along(p[2], 91)]
    };
    let points = mesh.points().iter().map(at).collect();
    mesh.set_points(points);
    mesh
}

/// What the meshes are called.
pub const NAMES: [&str; 4] = ["wide cells beside narrow ones", "one layer over a crooked floor", "nine uneven layers", "nine layers that lean along a crooked floor"];

/// The meshes, with layers from `thin` m thick on, up to a hundred times that.
pub fn meshes(thin: f64) -> [(&'static str, PolyMesh); 4] {
    let [beside, one, uneven_ones, leaning] = NAMES;
    // how many times as thick a layer is at one corner as at another
    let uneven = |most: f64, corner: u64, k: u64| thin * most.powf(any(100 * corner + 7 + k));
    let grows = |corner: u64, k: u64| uneven(100.0, corner, 0) * 1.2f64.powi(k as i32 - 8) * (0.95 + 0.1 * any(100 * corner + 50 + k));
    [
        (beside, wide_beside_narrow()),
        (one, over_layers(1, 0.2, 0.0, |corner, k| uneven(10.0, corner, k))),
        (uneven_ones, over_layers(9, 0.0, 0.0, |corner, k| uneven(100.0, corner, k))),
        (leaning, over_layers(9, 0.8, 2.0, grows)),
    ]
}
