// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Cell values" fill: every triangle of a section, surface, isosurface or threshold in the one
//! colour of the cell it lies in, instead of the smooth colours blended from the cell corners
//! ([`crate::interp`]). The picture shows exactly the values the solver holds, and so shows
//! the cells; the smooth fill is the nicer picture of the same field.
//!
//! The cell of a triangle is the one holding its centre. A triangle on a cell face (a boundary
//! face, a threshold face, a plane along cell faces) has its centre on the face, so the centre
//! is nudged a little to either side, and for a part drawn on a lattice, whose triangles can
//! lie inside solid cells, stepped out along the normal half a cell at a time until it meets a
//! drawn cell. A triangle that meets none keeps the mean of its smooth corner values.

use crate::geom::{add, cross, norm, scale, sub, unit, Valued, V3};
use crate::interp::{Location, Sampler};
use crate::prim::TriSurface;
use rayon::prelude::*;

/// The triangles of `t` (values per vertex) refilled flat, one value per triangle from the cells
/// of `cells`. Vertices are no longer shared, so neighbouring triangles can differ; positions
/// and normals (the shading) stay as they were. A surface without values is returned as it is.
pub fn flat(t: &Valued<TriSurface>, cells: &Sampler<1>) -> Valued<TriSurface> {
    let p = &t.prim;
    let n_tri = p.indices.len() / 3;
    if t.values.len() != p.positions.len() || n_tri == 0 || cells.is_empty() {
        return t.clone();
    }
    let pos = |i: u32| p.positions[i as usize].map(|x| x as f64);
    let h = std::sync::OnceLock::new();
    let step = || *h.get_or_init(|| cells.smallest_cell());
    let values: Vec<f64> = p
        .indices
        .par_chunks(3 * 512)
        .flat_map_iter(|chunk| {
            let mut hint: Option<Location> = None;
            chunk
                .as_chunks::<3>()
                .0
                .iter()
                .map(|tri| {
                    let corner = [pos(tri[0]), pos(tri[1]), pos(tri[2])];
                    let mean = tri.iter().map(|i| t.values[*i as usize]).sum::<f64>() / 3.0;
                    if mean.is_nan() {
                        return f64::NAN; // a zone without the field stays "no value"
                    }
                    match cell_of(cells, corner, &mut hint, step) {
                        Some(at) => cells.cell_value(at)[0],
                        None => mean,
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let mut out = TriSurface { scale: p.scale, color: p.color, ..Default::default() };
    let normals = p.normals.len() == p.positions.len();
    let mut vals = Vec::with_capacity(3 * n_tri);
    for (k, tri) in p.indices.as_chunks::<3>().0.iter().enumerate() {
        for &i in tri {
            out.positions.push(p.positions[i as usize]);
            if normals {
                out.normals.push(p.normals[i as usize]);
            }
            vals.push(values[k]);
        }
    }
    out.indices = (0..3 * n_tri as u32).collect();
    Valued { prim: out, values: vals }
}

/// The drawn cell a triangle lies in (see the module notes); `hint` carries the last one found,
/// as neighbouring triangles mostly lie in neighbouring cells.
fn cell_of(cells: &Sampler<1>, c: [V3; 3], hint: &mut Option<Location>, step: impl Fn() -> f64) -> Option<Location> {
    let centre = scale(add(add(c[0], c[1]), c[2]), 1.0 / 3.0);
    let n = unit(cross(sub(c[1], c[0]), sub(c[2], c[0])));
    let size = norm(sub(c[1], c[0])).max(norm(sub(c[2], c[1]))).max(norm(sub(c[0], c[2])));
    let mut try_at = |q: V3| {
        let at = cells.locate(q, *hint);
        if at.is_some() {
            *hint = at;
        }
        at
    };
    // inside a cell, or just off a face: behind it first (a threshold's faces face out of the
    // chosen cells), then in front (a boundary face faces the fluid)
    let nudge = 1e-3 * size;
    for d in [0.0, -nudge, nudge] {
        if let Some(at) = try_at(add(centre, scale(n, d))) {
            return Some(at);
        }
    }
    // a part on a lattice: out along the normal, half a cell at a time, up to four cells
    let h = step();
    if !(h.is_finite() && h > 0.0) {
        return None;
    }
    for k in 1..=8 {
        for dir in [1.0, -1.0] {
            if let Some(at) = try_at(add(centre, scale(n, dir * 0.5 * h * k as f64))) {
                return Some(at);
            }
        }
    }
    None
}
