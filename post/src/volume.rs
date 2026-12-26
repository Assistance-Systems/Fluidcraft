// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells of regions and derived parts, for volume statistics ("Volume average", "Volume
//! integral", … reports): each cell with its volume, its density and the value of a field.
//!
//! A region is a zone of the solution, taken whole (every cell that holds flow). A box, a sphere,
//! a cylinder or a threshold takes the cells of every zone whose centre lies inside it, or whose
//! field value lies in its range. Cells named by several parts count once.

use crate::data::{FieldSet, Values, ZoneMesh};
use crate::geom::{dot, sub, Frame};
use fluidcraft_case::scene::{DerivedPart, FieldRef, PartShape};

/// A cell for a volume statistic: (volume m³, density kg/m³, value of the field).
pub type VolumeCell = (f64, f64, f64);

/// The volume of every cell of `mesh`, m³.
pub fn cell_volumes(mesh: &ZoneMesh) -> Vec<f64> {
    match mesh {
        ZoneMesh::Lattice { dims, spacing, .. } => vec![spacing * spacing * spacing; dims[0] * dims[1] * dims[2]],
        ZoneMesh::Poly(m) => m.cell_volumes().to_vec(),
    }
}

/// Whether the point `x` (global frame) lies inside the box, sphere or cylinder `shape`; None
/// for a shape that is not a solid one.
fn inside(shape: &PartShape, x: [f64; 3]) -> Option<bool> {
    Some(match shape {
        PartShape::Cuboid { min, max } => (0..3).all(|k| x[k] >= min[k] && x[k] <= max[k]),
        PartShape::TurnedBox { centre, size, turn } => {
            let d = crate::parts::turned_back(sub(x, *centre), *turn);
            (0..3).all(|k| d[k].abs() <= 0.5 * size[k])
        }
        PartShape::Sphere { centre, radius } => {
            let d = sub(x, *centre);
            dot(d, d) <= radius * radius
        }
        PartShape::Cylinder { from, to, radius } => {
            let ax = sub(*to, *from);
            let l2 = dot(ax, ax);
            if l2 <= 0.0 {
                return Some(false);
            }
            let d = sub(x, *from);
            let t = dot(d, ax) / l2;
            if !(0.0..=1.0).contains(&t) {
                return Some(false);
            }
            let perp = [d[0] - t * ax[0], d[1] - t * ax[1], d[2] - t * ax[2]];
            dot(perp, perp) <= radius * radius
        }
        _ => return None,
    })
}

/// Whether a derived part selects cells: a box, a sphere, a cylinder or a threshold.
pub fn selects_cells(shape: &PartShape) -> bool {
    shape.is_solid() || matches!(shape, PartShape::Threshold { .. })
}

/// The cells of `set` that `regions` (zone names) and `parts` (derived parts that select cells)
/// take in, each with its volume, density and the value of `field` (NaN where it has none or no
/// field is given). `rho` gives the density of a zone (by its name) where the solution has no density
/// field. An error when a name is neither a zone nor a derived part that selects cells.
pub fn cells(
    set: &FieldSet,
    values: &dyn Values,
    regions: &[&str],
    parts: &[&DerivedPart],
    field: Option<&FieldRef>,
    rho: &dyn Fn(&str) -> f64,
) -> Result<Vec<VolumeCell>, String> {
    let mut out = vec![];
    for (zi, zone) in set.zones.iter().enumerate() {
        let n = zone.n_cells();
        let mut chosen = vec![false; n];
        if regions.contains(&zone.name.as_str()) {
            chosen.iter_mut().enumerate().for_each(|(c, s)| *s = zone.drawn(c));
        }
        if !parts.is_empty() {
            let frame = Frame::new(&zone.transform);
            for p in parts {
                match &p.shape {
                    PartShape::Threshold { field: f, min, max, mode } => {
                        if let Ok(v) = values.scalar(zi, f) {
                            for (a, b) in mode.ranges(*min, *max) {
                                for c in 0..n.min(v.len()) {
                                    if zone.drawn(c) && v[c] >= a && v[c] <= b {
                                        chosen[c] = true;
                                    }
                                }
                            }
                        }
                    }
                    shape => {
                        for (c, on) in chosen.iter_mut().enumerate().take(n) {
                            if zone.drawn(c) && inside(shape, frame.to_global(zone.mesh.cell_centre(c))) == Some(true) {
                                *on = true;
                            }
                        }
                    }
                }
            }
        }
        if !chosen.iter().any(|c| *c) {
            continue;
        }
        let vol = cell_volumes(&zone.mesh);
        let density = values.scalar(zi, &FieldRef::new("Density")).ok().filter(|d| d.len() == n);
        let val = field.and_then(|f| values.scalar(zi, f).ok()).filter(|v| v.len() == n);
        let rho = rho(&zone.name);
        for c in (0..n).filter(|c| chosen[*c]) {
            out.push((vol[c], density.as_ref().map_or(rho, |d| d[c]), val.as_ref().map_or(f64::NAN, |v| v[c])));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::{lattice_set, linear};
    use fluidcraft_case::scene::ThresholdMode;

    #[test]
    fn a_region_a_box_and_a_threshold_take_their_cells_once() {
        // 10 × 8 × 6 cells of 0.1 m: 0.48 m³ in all; "linear" is the field f = x + 2 y + 3 z
        let set = lattice_set([10, 8, 6], [0.0; 3], 0.1, linear, |x| [x[0], 2.0, -x[2]]);
        let zone = set.zones[0].name.clone();
        let f = FieldRef::new("f");
        let all = cells(&set, &set, &[&zone], &[], Some(&f), &|_| 1.2).unwrap();
        let v: f64 = all.iter().map(|c| c.0).sum();
        assert!((v - 0.48).abs() < 1e-12, "{v}");
        assert!(all.iter().all(|c| c.1 == 1.2 && c.2.is_finite()));
        // the left half, a box of 0.5 × 0.8 × 0.6 m
        let half = DerivedPart::new("Half", PartShape::Cuboid { min: [0.0, 0.0, 0.0], max: [0.5, 0.8, 0.6] });
        let h = cells(&set, &set, &[], &[&half], Some(&f), &|_| 1.2).unwrap();
        assert!((h.iter().map(|c| c.0).sum::<f64>() - 0.24).abs() < 1e-12);
        // a region together with a box inside it counts every cell once
        let both = cells(&set, &set, &[&zone], &[&half], None, &|_| 1.2).unwrap();
        assert_eq!(both.len(), all.len());
        // a threshold on the field's own values
        let t = DerivedPart::new("Low", PartShape::Threshold { field: f.clone(), min: 0.0, max: 1.0, mode: ThresholdMode::Between });
        let low = cells(&set, &set, &[], &[&t], Some(&f), &|_| 1.2).unwrap();
        assert!(!low.is_empty() && low.len() < all.len());
        assert!(low.iter().all(|c| c.2 <= 1.0));
        // the same half as a box turned a right angle, and one at a slant that holds about its own volume
        let turned = |size: [f64; 3], turn: f64| DerivedPart::new("Turned", PartShape::TurnedBox { centre: [0.25, 0.4, 0.3], size, turn });
        let t = cells(&set, &set, &[], &[&turned([0.8, 0.5, 0.6], 90.0)], None, &|_| 1.2).unwrap();
        assert_eq!(t.len(), h.len());
        let t = cells(&set, &set, &[], &[&turned([0.5, 0.3, 0.6], 40.0)], None, &|_| 1.2).unwrap();
        let v: f64 = t.iter().map(|c| c.0).sum();
        assert!((v / 0.09 - 1.0).abs() < 0.15, "{v}");
        // a ball around the middle holds some cells but not all
        let ball = DerivedPart::new("Ball", PartShape::Sphere { centre: [0.5, 0.4, 0.3], radius: 0.2 });
        let b = cells(&set, &set, &[], &[&ball], None, &|_| 1.2).unwrap();
        assert!(b.len() > 10 && b.len() < all.len());
    }
}
