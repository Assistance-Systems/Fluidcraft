// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solids whose fins stand across the stream, for `bp.cht.fins_across`.

use fluidcraft::case::Case;
use fluidcraft::parts::Placement;
use fluidcraft::reference::PartGeometry;
use fluidcraft_advisor::AcrossStream;
use fluidcraft_mesh::geom::{cross, dot, norm, sub};

/// Fins stand across the stream when it meets this many of them one behind another, on average over what it sees of the
/// part.
const IN_A_ROW: f64 = 3.0;

/// A quarter turn lets the stream in between them when it then meets no more than this: 1 is a part without gaps in its
/// way.
const TURNED: f64 = 1.5;

/// This much of the part's surface at least stands square to the stream, within 26°. A row of tubes has 0.29.
const SQUARE_ON: f64 = 0.4;

/// The part `part` of `case`, `g` holding its surface, where its fins stand across the stream and a quarter turn would
/// let the stream in between them.
pub(super) fn across(case: &Case, g: &PartGeometry, part: &str) -> Option<AcrossStream> {
    if case.fluid_inside() {
        return None;
    }
    let stream = super::thin::stream(case)?;
    let own: Vec<bool> = g.groups.iter().map(|n| n.strip_prefix(part).is_some_and(|r| r.starts_with('/'))).collect();
    let of_the_part = g.tris.iter().zip(&g.tri_group).filter(|(_, k)| own.get(**k as usize) == Some(&true));
    // (each as long as twice the triangle's area)
    let faces: Vec<[f64; 3]> = of_the_part.map(|(t, _)| cross(sub(t[1], t[0]), sub(t[2], t[0]))).collect();
    let area = |f: &dyn Fn(&[f64; 3]) -> f64| 0.5 * faces.iter().map(f).sum::<f64>();
    let square = area(&|n| if dot(*n, stream).abs() > 0.9 * norm(*n) { norm(*n) } else { 0.0 });
    if square < SQUARE_ON * area(&|n| norm(*n)) {
        return None;
    }
    // a line along the stream goes in through one face and out through another at each fin
    let surfaces = [format!("{part}/*")];
    let in_a_row = |w: [f64; 3]| Some(0.5 * area(&|n| dot(*n, w).abs()) / g.projected_area(w, &surfaces).filter(|a| *a > 0.0)?);
    let now = in_a_row(stream).filter(|n| *n >= IN_A_ROW)?;
    // about the vertical first, which leaves what is up; the part turned one way is the stream turned the other
    let axis = [2, 1, 0].into_iter().find(|a| in_a_row(Placement::default().turned(*a, -90.0).apply(stream)).is_some_and(|n| n <= TURNED))?;
    let placement = &case.tunnel.parts.iter().find(|p| p.name == part)?.placement;
    let turned = placement.frame.is_none().then(|| serde_json::to_value(placement.turned(axis, 90.0)).ok()).flatten();
    Some(AcrossStream { part: part.into(), in_a_row: now, axis, turned })
}
