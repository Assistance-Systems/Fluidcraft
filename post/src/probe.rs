// SPDX-License-Identifier: AGPL-3.0-or-later
//! Probes: a field's value at a point ("Point probe"), or along a line as (distance, value)
//! pairs for a plot ("Line probe"). Values are read as [`crate::interp`] describes, the same
//! corner values sections and isosurfaces are drawn with; NaN outside the flow.

use crate::data::{FieldSet, Values};
use crate::geom::{add, norm, scale, sub, V3};
use crate::interp::Sampler;
use fluidcraft_case::scene::FieldRef;

/// The value of `field` at global point `p`: NaN outside the flow (outside every zone, or in a
/// cell that is not drawn). An error when no zone has the field.
pub fn value_at(set: &FieldSet, values: &dyn Values, field: &FieldRef, p: V3) -> Result<f64, String> {
    let s = Sampler::scalar(set, values, field)?;
    Ok(s.at(p).map_or(f64::NAN, |v| v[0]))
}

/// The vector `name` at global point `p`, in the global frame; NaN outside the flow.
pub fn vector_at(set: &FieldSet, values: &dyn Values, name: &str, p: V3) -> Result<V3, String> {
    let s = Sampler::vector(set, values, name)?;
    Ok(s.at(p).unwrap_or([f64::NAN; 3]))
}

/// `n` samples of `field` from `from` to `to`, both ends included, as (distance from `from`,
/// value) pairs; the value is NaN where the line runs outside the flow. One sample is the
/// line's midpoint.
pub fn along_line(set: &FieldSet, values: &dyn Values, field: &FieldRef, from: V3, to: V3, n: usize) -> Result<Vec<(f64, f64)>, String> {
    let s = Sampler::scalar(set, values, field)?;
    let d = sub(to, from);
    let len = norm(d);
    let ts: Vec<f64> = match n {
        0 => vec![],
        1 => vec![0.5],
        _ => (0..n).map(|i| i as f64 / (n - 1) as f64).collect(),
    };
    let mut hint = None;
    Ok(ts
        .into_iter()
        .map(|t| {
            let p = add(from, scale(d, t));
            hint = s.locate(p, hint);
            (t * len, hint.map_or(f64::NAN, |h| s.value(h, p)[0]))
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::{lattice_set, linear, poly_set};
    use fluidcraft_case::scene::Component;

    #[test]
    fn probes_of_a_linear_field_are_exact() {
        let lat = lattice_set([10, 8, 6], [0.0; 3], 0.1, linear, |x| [x[0], 2.0, -x[2]]);
        let poly = poly_set([10, 8, 6], [0.0; 3], [1.0, 0.8, 0.6], 0.3, linear, |x| [x[0], 2.0, -x[2]]);
        for set in [lat, poly] {
            let f = FieldRef::new("f");
            for p in [[0.5, 0.4, 0.3], [0.0, 0.0, 0.0], [1.0, 0.8, 0.6], [0.123, 0.777, 0.01]] {
                let v = value_at(&set, &set, &f, p).unwrap();
                assert!((v - linear(p)).abs() < 1e-9, "{p:?}: {v} vs {}", linear(p));
            }
            assert!(value_at(&set, &set, &f, [2.0, 0.0, 0.0]).unwrap().is_nan());
            let u = vector_at(&set, &set, "Velocity", [0.3, 0.2, 0.1]).unwrap();
            assert!((u[0] - 0.3).abs() < 1e-9 && (u[1] - 2.0).abs() < 1e-9 && (u[2] + 0.1).abs() < 1e-9);
            assert!((value_at(&set, &set, &FieldRef::component("Velocity", Component::X), [0.3, 0.2, 0.1]).unwrap() - 0.3).abs() < 1e-9);
            // a line from outside, through the box, out again
            let line = along_line(&set, &set, &f, [-0.5, 0.4, 0.3], [1.5, 0.4, 0.3], 21).unwrap();
            assert_eq!(line.len(), 21);
            for (d, v) in &line {
                let x = -0.5 + d;
                if (0.0..=1.0).contains(&x) {
                    assert!((v - linear([x, 0.4, 0.3])).abs() < 1e-9, "{x}: {v}");
                } else {
                    assert!(v.is_nan(), "{x}: {v}");
                }
            }
            assert!(along_line(&set, &set, &FieldRef::new("Q-criterion"), [0.0; 3], [1.0; 3], 3).unwrap_err().contains("Q-criterion"));
        }
    }
}
