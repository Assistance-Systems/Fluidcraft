// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where an injector's parcels start, how fast, and how big.
//!
//! Sizes are drawn by inverting the distribution's cumulative mass fraction at stratified
//! points (one random point in each of n equal slices of the mass), so even a few parcels cover
//! the whole distribution. Every parcel of an injector carries the same mass. Cone directions
//! are spread evenly over the cone's solid angle; surface injectors spread their parcels over
//! the boundary's faces by area.

use crate::rng::Rng;
use crate::track::{Place, Tracker};
use fluidcraft_case::particles::{InjectorShape, SizeDistribution};
use fluidcraft_mesh::geom::{add, cross, norm, scale, sub, V3};

/// `n` diameters from `dist`, m (stratified over the mass distribution).
pub fn diameters(dist: &SizeDistribution, n: usize, rng: &mut Rng) -> Vec<f64> {
    let u = |k: usize, rng: &mut Rng| (k as f64 + rng.uniform()) / n.max(1) as f64;
    match *dist {
        SizeDistribution::Fixed { diameter } => vec![diameter; n],
        SizeDistribution::Uniform { min, max } => (0..n).map(|k| min + u(k, rng) * (max - min)).collect(),
        SizeDistribution::RosinRammler { size, spread, min, max } => {
            // mass fraction below d: F(d) = 1 − exp(−(d/size)^spread), cut to [F(min), F(max)]
            let cdf = |d: f64| 1.0 - (-(d / size).powf(spread)).exp();
            let (f0, f1) = (if min > 0.0 { cdf(min) } else { 0.0 }, if max > 0.0 { cdf(max) } else { 1.0 });
            (0..n)
                .map(|k| {
                    let f = (f0 + u(k, rng) * (f1 - f0)).clamp(0.0, 1.0 - 1e-16);
                    size * (-(1.0 - f).ln()).powf(1.0 / spread)
                })
                .collect()
        }
    }
}

/// Two unit vectors at right angles to unit vector `a` and to each other.
pub fn basis(a: V3) -> (V3, V3) {
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let e1 = cross(a, t);
    let e1 = scale(e1, 1.0 / norm(e1));
    (e1, cross(a, e1))
}

/// Where a parcel starts: a point and the velocity it starts with (None: the fluid's there).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Start {
    pub position: V3,
    pub velocity: Option<V3>,
    /// The cell and tetrahedron it starts in, when known.
    pub place: Option<Place>,
}

/// Start points of `n` parcels of injector shape `shape`. `patches` are the mesh patches of a
/// surface injector's boundary. Points outside the mesh have no place; the caller says so.
pub fn starts(shape: &InjectorShape, n: usize, patches: &[usize], tracker: &Tracker, rng: &mut Rng) -> Vec<Start> {
    match shape {
        InjectorShape::Point { position, velocity } => {
            let place = tracker.locate(*position);
            vec![Start { position: *position, velocity: Some(*velocity), place }; n]
        }
        InjectorShape::Cone { position, direction, half_angle, speed, radius } => {
            let a = scale(*direction, 1.0 / norm(*direction).max(1e-300));
            let (e1, e2) = basis(a);
            let cos_max = half_angle.cos();
            (0..n)
                .map(|k| {
                    // even over the solid angle: cos of the angle from the axis uniform in [cos θ, 1]
                    let c = 1.0 - (k as f64 + rng.uniform()) / n.max(1) as f64 * (1.0 - cos_max);
                    let s = (1.0 - c * c).max(0.0).sqrt();
                    let psi = 2.0 * std::f64::consts::PI * rng.uniform();
                    let radial = add(scale(e1, psi.cos()), scale(e2, psi.sin()));
                    let dir = add(scale(a, c), scale(radial, s));
                    let at = add(*position, scale(radial, radius * rng.uniform().sqrt()));
                    Start { position: at, velocity: Some(scale(dir, *speed)), place: None }
                })
                .collect()
        }
        InjectorShape::Surface { speed, .. } => surface_starts(patches, *speed, n, tracker, rng),
        // at rest, anywhere in the box (the DEM places them where they touch nothing)
        InjectorShape::Fill { min, max, .. } => (0..n)
            .map(|_| {
                let position: V3 = std::array::from_fn(|a| min[a] + rng.uniform() * (max[a] - min[a]));
                Start { position, velocity: Some([0.0; 3]), place: tracker.locate(position) }
            })
            .collect(),
    }
}

/// `n` start points spread over the faces of `patches` by area, a little inside the flow, each
/// placed by a short walk from its cell's centre.
fn surface_starts(patches: &[usize], speed: Option<f64>, n: usize, tracker: &Tracker, rng: &mut Rng) -> Vec<Start> {
    let m = tracker.mesh();
    let faces: Vec<usize> = patches.iter().flat_map(|&p| m.patches()[p].faces()).collect();
    let areas: Vec<f64> = faces.iter().map(|&f| norm(m.face_areas()[f])).collect();
    let total: f64 = areas.iter().sum();
    if faces.is_empty() || total.is_nan() || total <= 0.0 {
        return vec![];
    }
    let mut out = Vec::with_capacity(n);
    let (mut acc, mut fi) = (0.0, 0usize);
    for k in 0..n {
        // stratified over the area
        let target = (k as f64 + rng.uniform()) / n as f64 * total;
        while fi + 1 < faces.len() && acc + areas[fi] < target {
            acc += areas[fi];
            fi += 1;
        }
        let f = faces[fi];
        let pts = m.face(f);
        let centre = m.face_centres()[f];
        // a point of the face: a triangle of its fan round the centre, picked by area
        let tri: Vec<f64> = (0..pts.len()).map(|i| 0.5 * norm(cross(sub(m.points()[pts[i]], centre), sub(m.points()[pts[(i + 1) % pts.len()]], centre)))).collect();
        let mut pick = rng.uniform() * tri.iter().sum::<f64>();
        let mut t = 0;
        while t + 1 < tri.len() && pick > tri[t] {
            pick -= tri[t];
            t += 1;
        }
        let (r1, r2) = (rng.uniform().sqrt(), rng.uniform());
        let (b, c) = (m.points()[pts[t]], m.points()[pts[(t + 1) % pts.len()]]);
        let on_face = add(add(scale(centre, 1.0 - r1), scale(b, r1 * (1.0 - r2))), scale(c, r1 * r2));
        let owner = m.owner()[f];
        let normal = tracker.face_normal(f);
        // a thousandth of a cell inside, reached from the cell's centre
        let inside = sub(on_face, scale(normal, 1e-3 * tracker.cell_size(owner)));
        let (mut place, mut x) = tracker.at_centre(owner);
        let ok = matches!(tracker.track(&mut place, &mut x, inside), crate::track::Move::Arrived | crate::track::Move::Relocated);
        let velocity = speed.map(|s| scale(normal, -s));
        out.push(Start { position: x, velocity, place: ok.then_some(place) });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::particles::gamma;
    use fluidcraft_mesh::block::BlockMesh;
    use std::sync::Arc;

    #[test]
    fn rosin_rammler_sampling_has_the_right_mean() {
        let mut r = Rng::new(3, 0);
        let (size, spread) = (100e-6, 3.5);
        let d = diameters(&SizeDistribution::RosinRammler { size, spread, min: 0.0, max: 0.0 }, 20_000, &mut r);
        let mean = d.iter().sum::<f64>() / d.len() as f64;
        let want = size * gamma(1.0 + 1.0 / spread);
        assert!((mean - want).abs() < 0.002 * want, "{mean} vs {want}");
        // the mass fraction above `size` is e⁻¹
        let above = d.iter().filter(|x| **x > size).count() as f64 / d.len() as f64;
        assert!((above - (-1.0f64).exp()).abs() < 0.002, "{above}");
        // a few parcels still cover the distribution
        let few = diameters(&SizeDistribution::RosinRammler { size, spread, min: 0.0, max: 0.0 }, 10, &mut r);
        let m10 = few.iter().sum::<f64>() / 10.0;
        assert!((m10 - want).abs() < 0.05 * want, "{m10}");
        // cut-offs hold
        let cut = diameters(&SizeDistribution::RosinRammler { size, spread, min: 50e-6, max: 120e-6 }, 1000, &mut r);
        assert!(cut.iter().all(|x| (50e-6..=120e-6 + 1e-18).contains(x)));
        let u = diameters(&SizeDistribution::Uniform { min: 1.0, max: 3.0 }, 1000, &mut r);
        assert!((u.iter().sum::<f64>() / 1000.0 - 2.0).abs() < 1e-3);
    }

    #[test]
    fn cone_directions_fill_the_cone() {
        let m = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap());
        let t = Tracker::new(m);
        let mut r = Rng::new(4, 0);
        let half = 20f64.to_radians();
        let s = starts(&InjectorShape::Cone { position: [0.5; 3], direction: [0.0, 0.0, 2.0], half_angle: half, speed: 3.0, radius: 0.01 }, 2000, &[], &t, &mut r);
        let mut widest: f64 = 0.0;
        for st in &s {
            let v = st.velocity.unwrap();
            assert!((norm(v) - 3.0).abs() < 1e-12);
            let angle = (v[2] / 3.0).acos();
            assert!(angle <= half + 1e-12);
            widest = widest.max(angle);
            assert!(norm(sub(st.position, [0.5; 3])) <= 0.01 + 1e-12);
        }
        assert!(widest > 0.98 * half);
        // even over the solid angle: half the parcels within the angle that halves 1 − cos θ
        let mid = (1.0 - 0.5 * (1.0 - half.cos())).acos();
        let inner = s.iter().filter(|st| (st.velocity.unwrap()[2] / 3.0).acos() < mid).count();
        assert!((inner as f64 / 2000.0 - 0.5).abs() < 0.01, "{inner}");
    }

    #[test]
    fn surface_starts_lie_on_the_boundary_inside_the_flow() {
        let m = Arc::new(BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).distort(0.2).build().unwrap());
        let t = Tracker::new(m.clone());
        let xmin = m.patches().iter().position(|p| p.name == "xmin").unwrap();
        let mut r = Rng::new(5, 0);
        let s = starts(&InjectorShape::Surface { boundary: "Inlet".into(), speed: Some(2.0) }, 500, &[xmin], &t, &mut r);
        assert_eq!(s.len(), 500);
        for st in &s {
            assert!(st.position[0] > 0.0 && st.position[0] < 1e-3, "{:?}", st.position);
            assert!(st.place.is_some_and(|p| t.holds(p, st.position)));
            assert!(norm(sub(st.velocity.unwrap(), [2.0, 0.0, 0.0])) < 1e-12, "{:?}", st.velocity);
        }
        // spread evenly: a quarter in each quadrant of the face
        let q = s.iter().filter(|st| st.position[1] < 0.5 && st.position[2] < 0.5).count();
        assert!((q as f64 / 500.0 - 0.25).abs() < 0.03, "{q}");
    }
}
