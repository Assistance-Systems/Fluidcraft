// SPDX-License-Identifier: AGPL-3.0-or-later
//! Permeable source surfaces cut into panels: a sphere in latitude rings, a cylinder in rings
//! along its axis with its end caps in polar rings, a box in a grid on each side. Every panel
//! has its centre on the surface, its unit normal pointing out of the enclosed volume (into the
//! fluid the sound leaves through) and its exact area, so the panels add up to the surface's
//! area.

use fluidcraft_case::acoustics::SourceShape;

pub type V3 = [f64; 3];

/// Panels of a surface: centres (m), unit normals out of the enclosed volume, areas (m²).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PanelSet {
    pub centre: Vec<V3>,
    pub normal: Vec<V3>,
    pub area: Vec<f64>,
}

impl PanelSet {
    pub fn len(&self) -> usize {
        self.area.len()
    }
    pub fn is_empty(&self) -> bool {
        self.area.is_empty()
    }
    fn push(&mut self, c: V3, n: V3, a: f64) {
        self.centre.push(c);
        self.normal.push(n);
        self.area.push(a);
    }
}

/// The most panels a permeable surface is cut into.
pub const MAX_PANELS: usize = 200_000;

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: V3) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
fn unit(a: V3) -> V3 {
    let n = norm(a);
    [a[0] / n, a[1] / n, a[2] / n]
}
fn at(o: V3, terms: &[(V3, f64)]) -> V3 {
    let mut p = o;
    for (d, s) in terms {
        for i in 0..3 {
            p[i] += d[i] * s;
        }
    }
    p
}

/// Two unit vectors normal to `a` and to each other, (e1, e2, a) right-handed.
fn frame(a: V3) -> (V3, V3) {
    let a = unit(a);
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let e1 = unit(cross(t, a));
    (e1, cross(a, e1))
}

/// A sphere in latitude rings about z, panels about `size` across.
pub fn sphere(center: V3, radius: f64, size: f64) -> PanelSet {
    let mut s = PanelSet::default();
    let rings = ((std::f64::consts::PI * radius / size).round() as usize).max(4);
    let dth = std::f64::consts::PI / rings as f64;
    for i in 0..rings {
        let (t0, t1) = (i as f64 * dth, (i + 1) as f64 * dth);
        let tm = 0.5 * (t0 + t1);
        let around = ((2.0 * std::f64::consts::PI * radius * tm.sin() / size).round() as usize).max(3);
        let dph = 2.0 * std::f64::consts::PI / around as f64;
        let area = radius * radius * (t0.cos() - t1.cos()) * dph;
        for k in 0..around {
            let ph = (k as f64 + 0.5) * dph;
            let n = [tm.sin() * ph.cos(), tm.sin() * ph.sin(), tm.cos()];
            s.push(at(center, &[(n, radius)]), n, area);
        }
    }
    s
}

/// A disc of `radius` round `c` normal to `n`, in polar rings.
fn disc(s: &mut PanelSet, c: V3, n: V3, radius: f64, size: f64) {
    let (e1, e2) = frame(n);
    let rings = ((radius / size).round() as usize).max(1);
    let dr = radius / rings as f64;
    for i in 0..rings {
        let (r0, r1) = (i as f64 * dr, (i + 1) as f64 * dr);
        let rm = 0.5 * (r0 + r1);
        let around = ((2.0 * std::f64::consts::PI * rm / size).round() as usize).max(if i == 0 { 3 } else { 6 });
        let dph = 2.0 * std::f64::consts::PI / around as f64;
        let area = 0.5 * (r1 * r1 - r0 * r0) * dph;
        // the centroid of the ring segment's radius: 2/3 (r1³ − r0³)/(r1² − r0²)
        let rc = 2.0 / 3.0 * (r1.powi(3) - r0.powi(3)) / (r1 * r1 - r0 * r0);
        for k in 0..around {
            let ph = (k as f64 + 0.5) * dph;
            s.push(at(c, &[(e1, rc * ph.cos()), (e2, rc * ph.sin())]), n, area);
        }
    }
}

/// A cylinder from `base` along `axis` (its length is the cylinder's), with its end caps.
pub fn cylinder(base: V3, axis: V3, radius: f64, caps: bool, size: f64) -> PanelSet {
    let mut s = PanelSet::default();
    let len = norm(axis);
    let a = unit(axis);
    let (e1, e2) = frame(a);
    let around = ((2.0 * std::f64::consts::PI * radius / size).round() as usize).max(6);
    let along = ((len / size).round() as usize).max(1);
    let (dph, dz) = (2.0 * std::f64::consts::PI / around as f64, len / along as f64);
    for i in 0..along {
        for k in 0..around {
            let ph = (k as f64 + 0.5) * dph;
            let n = at([0.0; 3], &[(e1, ph.cos()), (e2, ph.sin())]);
            s.push(at(base, &[(a, (i as f64 + 0.5) * dz), (n, radius)]), n, radius * dph * dz);
        }
    }
    if caps {
        disc(&mut s, base, [-a[0], -a[1], -a[2]], radius, size);
        disc(&mut s, at(base, &[(a, len)]), a, radius, size);
    }
    s
}

/// A box between `min` and `max`, each side in a grid.
pub fn cuboid(min: V3, max: V3, size: f64) -> PanelSet {
    let mut s = PanelSet::default();
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let (nu, nv) = (((max[u] - min[u]) / size).round().max(1.0) as usize, ((max[v] - min[v]) / size).round().max(1.0) as usize);
        let (du, dv) = ((max[u] - min[u]) / nu as f64, (max[v] - min[v]) / nv as f64);
        for (side, x) in [(-1.0, min[axis]), (1.0, max[axis])] {
            let mut n = [0.0; 3];
            n[axis] = side;
            for i in 0..nu {
                for k in 0..nv {
                    let mut c = [0.0; 3];
                    c[axis] = x;
                    c[u] = min[u] + (i as f64 + 0.5) * du;
                    c[v] = min[v] + (k as f64 + 0.5) * dv;
                    s.push(c, n, du * dv);
                }
            }
        }
    }
    s
}

/// The panels of a permeable source shape with panels about `size` across; None for walls (they
/// use the mesh's faces). An error when the size would make more than [`MAX_PANELS`].
pub fn panels(shape: &SourceShape, size: f64) -> Option<Result<PanelSet, String>> {
    if !(size.is_finite() && size > 0.0) {
        return Some(Err("the panel size must be above zero".into()));
    }
    let area = match shape {
        SourceShape::Walls { .. } => return None,
        SourceShape::Sphere { radius, .. } => 4.0 * std::f64::consts::PI * radius * radius,
        SourceShape::Cylinder { axis, radius, .. } => 2.0 * std::f64::consts::PI * radius * (radius + norm(*axis)),
        SourceShape::Box { min, max } => {
            let d = [max[0] - min[0], max[1] - min[1], max[2] - min[2]];
            2.0 * (d[0] * d[1] + d[1] * d[2] + d[2] * d[0])
        }
    };
    if area / (size * size) > MAX_PANELS as f64 {
        return Some(Err(format!("panels of {size} m would cut the surface into about {:.0} of them, more than {MAX_PANELS}: make them larger", area / (size * size))));
    }
    Some(Ok(match shape {
        SourceShape::Walls { .. } => unreachable!(),
        SourceShape::Sphere { center, radius } => sphere(*center, *radius, size),
        SourceShape::Cylinder { base, axis, radius, caps } => cylinder(*base, *axis, *radius, *caps, size),
        SourceShape::Box { min, max } => cuboid(*min, *max, size),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The panels add up to the surface's area, enclose nothing on their own (Σ n dS = 0) and
    /// give the enclosed volume by the divergence theorem (⅓ Σ x·n dS).
    fn closed(s: &PanelSet, area: f64, volume: f64, tol: f64) {
        let a: f64 = s.area.iter().sum();
        assert!((a - area).abs() < 1e-9 * area, "area {a} vs {area}");
        let sn: V3 = std::array::from_fn(|i| s.normal.iter().zip(&s.area).map(|(n, a)| n[i] * a).sum::<f64>());
        assert!(norm(sn) < 1e-9 * area, "Σ n dS = {sn:?}");
        let v: f64 = s.centre.iter().zip(&s.normal).zip(&s.area).map(|((c, n), a)| (c[0] * n[0] + c[1] * n[1] + c[2] * n[2]) * a).sum::<f64>() / 3.0;
        assert!((v - volume).abs() < tol * volume, "volume {v} vs {volume}");
        assert!(s.normal.iter().all(|n| (norm(*n) - 1.0).abs() < 1e-12));
    }

    #[test]
    fn surfaces_are_closed_with_their_exact_areas() {
        let pi = std::f64::consts::PI;
        closed(&sphere([1.0, 2.0, 3.0], 2.0, 0.2), 16.0 * pi, 32.0 / 3.0 * pi, 1e-2);
        closed(&cylinder([0.0, 0.0, -1.0], [0.0, 2.0, 2.0], 0.5, true, 0.05), 2.0 * pi * 0.5 * (0.5 + 8f64.sqrt()), pi * 0.25 * 8f64.sqrt(), 1e-2);
        closed(&cuboid([0.0; 3], [1.0, 2.0, 3.0], 0.25), 22.0, 6.0, 1e-12);
        assert!(panels(&SourceShape::Walls { surfaces: vec![] }, 1.0).is_none());
        assert!(panels(&SourceShape::Sphere { center: [0.0; 3], radius: 1.0 }, 1e-4).unwrap().is_err());
    }
}
