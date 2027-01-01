// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reference values of force and moment coefficients, one rule for every solver: the reference
//! area is the part's projected (frontal) area along the drag direction X, and the reference
//! length its larger extent across the flow (Y or Z). The lattice Boltzmann tunnel, the
//! finite-volume solvers, the Frontal area report and Studio's panels all take them from here.
//!
//! The projected area is the area of the shadow the walls cast on a plane square to a direction,
//! sampled on a grid of [`CELLS`] points across the shadow's larger side: a point counts when a
//! line through it along the direction hits a triangle. Overlapping surfaces count once.

use crate::case::surface_matches;
use crate::geometry::{add, cross, sub, V3};
use fluidcraft_mesh::shells::Closed;
use rayon::prelude::*;
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

/// Grid points across the larger side of a shadow: 400, so the area is within a few tenths of
/// a per cent for smooth shapes.
pub const CELLS: usize = 400;

/// The drag direction the reference area is taken along.
pub const DRAG: V3 = [1.0, 0.0, 0.0];

/// The part's reference values: frontal area along X, m², and reference length (its larger
/// extent along Y or Z), m.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PartReference {
    pub frontal_area: f64,
    pub length: f64,
}

/// The reference length of a part with bounding box `lo`–`hi`: its larger extent across the flow
/// (along Y or Z), m.
pub fn reference_length(lo: V3, hi: V3) -> f64 {
    (hi[1] - lo[1]).max(hi[2] - lo[2])
}

/// Bounding box of triangles (`([∞; 3], [−∞; 3])` for none).
pub fn bounds(tris: &[[V3; 3]]) -> (V3, V3) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in tris.iter().flatten() {
        for a in 0..3 {
            lo[a] = lo[a].min(v[a]);
            hi[a] = hi[a].max(v[a]);
        }
    }
    (lo, hi)
}

/// Reference area and length of triangles in metres.
pub fn of_triangles(tris: &[[V3; 3]]) -> PartReference {
    let (lo, hi) = bounds(tris);
    PartReference { frontal_area: projected_area(tris, DRAG), length: reference_length(lo, hi) }
}

/// Two directions square to `n` and to each other. Along an axis they are the next two axes in
/// turn (X: Y and Z; Y: Z and X; Z: X and Y), so a shadow along X is sampled in the Y–Z plane.
fn plane_axes(n: V3) -> (V3, V3) {
    let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    let n = if l > 0.0 { n.map(|v| v / l) } else { DRAG };
    let axis = (0..3).find(|&a| (n[a].abs() - 1.0).abs() < 1e-12);
    if let Some(a) = axis {
        let mut u = [0.0; 3];
        let mut v = [0.0; 3];
        u[(a + 1) % 3] = 1.0;
        v[(a + 2) % 3] = 1.0;
        return (u, v);
    }
    // the axis least along n, made square to it
    let k = (0..3).min_by(|&a, &b| n[a].abs().total_cmp(&n[b].abs())).unwrap_or(0);
    let mut e = [0.0; 3];
    e[k] = 1.0;
    let d = e[0] * n[0] + e[1] * n[1] + e[2] * n[2];
    let u = [e[0] - d * n[0], e[1] - d * n[1], e[2] - d * n[2]];
    let lu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let u = u.map(|c| c / lu);
    let v = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]];
    (u, v)
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Whether the point (`pu`, `pv`) of the plane lies in triangle `t` (its corners in plane
/// coordinates); on an edge counts.
fn covers(t: &[[f64; 2]; 3], pu: f64, pv: f64) -> bool {
    let e = |a: [f64; 2], b: [f64; 2]| (b[0] - a[0]) * (pv - a[1]) - (b[1] - a[1]) * (pu - a[0]);
    let (d1, d2, d3) = (e(t[0], t[1]), e(t[1], t[2]), e(t[2], t[0]));
    let neg = d1 < 0.0 || d2 < 0.0 || d3 < 0.0;
    let pos = d1 > 0.0 || d2 > 0.0 || d3 > 0.0;
    !(neg && pos) && (d1 + d2 + d3).abs() >= 1e-300
}

/// Projected area of triangles (m) along direction `normal`: the area of their shadow on a plane
/// square to it, m² ("Frontal area" along `normal`). 0 for no triangles.
pub fn projected_area(tris: &[[V3; 3]], normal: V3) -> f64 {
    if tris.is_empty() {
        return 0.0;
    }
    let (u, v) = plane_axes(normal);
    let flat: Vec<[[f64; 2]; 3]> = tris.iter().map(|t| t.map(|p| [dot(p, u), dot(p, v)])).collect();
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in flat.iter().flatten() {
        for a in 0..2 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let l = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if !(l > 0.0 && l.is_finite()) {
        return 0.0;
    }
    let h = l / CELLS as f64;
    let nu = ((hi[0] - lo[0]) / h).ceil() as usize + 1;
    let nv = ((hi[1] - lo[1]) / h).ceil() as usize + 1;
    // the triangles over each grid point's column, so each point tests only its neighbours
    let mut cols: Vec<Vec<u32>> = vec![Vec::new(); nu * nv];
    for (ti, t) in flat.iter().enumerate() {
        let span = |a: usize, n: usize| {
            let mn = t.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min);
            let mx = t.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max);
            let i0 = ((mn - lo[a]) / h).floor().max(0.0) as usize;
            let i1 = (((mx - lo[a]) / h).ceil() as usize).min(n - 1);
            (i0, i1)
        };
        let (j0, j1) = span(0, nu);
        let (k0, k1) = span(1, nv);
        for k in k0..=k1 {
            for j in j0..=j1 {
                cols[j + nu * k].push(ti as u32);
            }
        }
    }
    let hits = (0..nu * nv)
        .into_par_iter()
        .filter(|&c| {
            let (j, k) = (c % nu, c / nu);
            // the grid point a hair off the centre, so a point on a shared edge is not missed
            let (pu, pv) = (lo[0] + (j as f64 + 0.5) * h + 1.234_567e-9, lo[1] + (k as f64 + 0.5) * h + 2.345_678e-9);
            cols[c].iter().any(|&t| covers(&flat[t as usize], pu, pv))
        })
        .count();
    hits as f64 * h * h
}

/// A direction in words for the panels: "X", "−Z", or the vector.
pub fn direction_name(d: V3) -> String {
    crate::case::axis_name(d).map(|n| n.trim_start_matches('+').to_string()).unwrap_or_else(|| format!("({:.3}, {:.3}, {:.3})", d[0], d[1], d[2]))
}

/// The case's part as the solvers see it: triangles in metres, each on a named surface
/// (`<part>/<surface>`), read once and kept while the part and its files stay the same.
pub struct PartGeometry {
    pub tris: Vec<[V3; 3]>,
    /// Surface of each triangle, an index into `groups`.
    pub tri_group: Vec<u32>,
    pub groups: Vec<String>,
    pub lo: V3,
    pub hi: V3,
    /// Projected areas worked out so far, by direction and surface patterns.
    areas: Mutex<Vec<Area>>,
    /// How far surfaces reach from an axis, worked out so far.
    reaches: Mutex<Vec<(String, V3, V3, f64)>>,
    /// The areas of surfaces and what way they face, worked out so far.
    openings: Mutex<Vec<(String, (f64, V3))>>,
    /// What the surfaces close, once it has been asked for.
    closed: OnceLock<Option<Closed>>,
    /// How many pieces they are in, once it has been asked for.
    apart: OnceLock<usize>,
}

/// A projected area worked out: direction, surface patterns, area (None: no surface matched).
type Area = (V3, Vec<String>, Option<f64>);

impl PartGeometry {
    pub fn new(s: crate::parts::Surface) -> PartGeometry {
        let (lo, hi) = bounds(&s.tris);
        PartGeometry {
            tris: s.tris,
            tri_group: s.tri_group,
            groups: s.groups,
            lo,
            hi,
            areas: Mutex::new(vec![]),
            reaches: Mutex::new(vec![]),
            openings: Mutex::new(vec![]),
            closed: OnceLock::new(),
            apart: OnceLock::new(),
        }
    }

    /// The mean thickness and the area of what the part's surfaces close, where it is thin: less than a tenth of its length
    /// thick. None for a thicker part and for surfaces that close nothing.
    pub fn thin(&self) -> Option<Closed> {
        let length = (0..3).map(|a| self.hi[a] - self.lo[a]).fold(0.0, f64::max);
        *self.closed.get_or_init(|| Closed::thinner_than(&[&self.tris], 0.1 * length))
    }

    /// How many pieces its triangles are in that share no edge with one another.
    pub fn pieces_apart(&self) -> usize {
        *self.apart.get_or_init(|| crate::surfaceops::pieces_apart(&self.tris))
    }

    /// Projected area along `normal` of the surfaces `patterns` match (`*` for any run of
    /// characters; none: the whole part), m². None when no surface matches.
    pub fn projected_area(&self, normal: V3, patterns: &[String]) -> Option<f64> {
        if let Some(a) = self.areas.lock().ok().and_then(|l| l.iter().find(|(n, p, _)| *n == normal && p.as_slice() == patterns).map(|e| e.2)) {
            return a;
        }
        let a = if patterns.is_empty() {
            Some(projected_area(&self.tris, normal))
        } else {
            let picked: Vec<bool> = self.groups.iter().map(|g| patterns.iter().any(|p| surface_matches(p, g))).collect();
            let tris: Vec<[V3; 3]> = self.tris.iter().zip(&self.tri_group).filter(|(_, g)| picked.get(**g as usize) == Some(&true)).map(|(t, _)| *t).collect();
            (!tris.is_empty()).then(|| projected_area(&tris, normal))
        };
        if let Ok(mut l) = self.areas.lock() {
            l.push((normal, patterns.to_vec(), a));
        }
        a
    }

    /// How far the surface `surface` reaches from the axis through `about` along the unit vector `axis`, m; 0 when the part
    /// has no such surface.
    pub(crate) fn reach(&self, surface: &str, about: V3, axis: V3) -> f64 {
        let known = self.reaches.lock().ok().and_then(|l| l.iter().find(|(s, p, a, _)| s == surface && *p == about && *a == axis).map(|e| e.3));
        known.unwrap_or_else(|| {
            let on = |g: &u32| self.groups.get(*g as usize).is_some_and(|n| n == surface);
            let corners = self.tris.iter().zip(&self.tri_group).filter(|(_, g)| on(g)).flat_map(|(t, _)| t);
            let far = corners.map(|x| crate::moving::from_axis(*x, about, axis)).fold(0.0, f64::max);
            if let Ok(mut l) = self.reaches.lock() {
                l.push((surface.to_string(), about, axis, far));
            }
            far
        })
    }

    /// The area of the surface `surface`, m², and the sum of the unit normals of it, each times its area; 0 when the part has no
    /// such surface.
    pub(crate) fn opening(&self, surface: &str) -> (f64, V3) {
        let known = self.openings.lock().ok().and_then(|l| l.iter().find(|(s, _)| s == surface).map(|e| e.1));
        known.unwrap_or_else(|| {
            let on = |g: &u32| self.groups.get(*g as usize).is_some_and(|n| n == surface);
            let mut sum = (0.0, [0.0; 3]);
            for (t, _) in self.tris.iter().zip(&self.tri_group).filter(|(_, g)| on(g)) {
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0])).map(|v| 0.5 * v);
                sum = (sum.0 + dot(n, n).sqrt(), add(sum.1, n));
            }
            if let Ok(mut l) = self.openings.lock() {
                l.push((surface.to_string(), sum));
            }
            sum
        })
    }

    /// The reference values of the whole part: frontal area along X and reference length.
    pub fn reference(&self) -> PartReference {
        PartReference { frontal_area: self.projected_area(DRAG, &[]).unwrap_or(0.0), length: reference_length(self.lo, self.hi) }
    }
}

/// Values of the reports that need no run (Frontal area reports) on `part`: (report name, m²),
/// for [`crate::case::ReportContext::with_statics`]. A report whose surfaces match none of the
/// part's has no value and is left out.
pub fn static_values(reports: &crate::case::ObjectList<crate::case::Report>, part: &PartGeometry) -> Vec<(String, f64)> {
    reports
        .iter()
        .filter_map(|r| match r.kind {
            crate::case::ReportKind::FrontalArea { normal } => part.projected_area(normal, &r.surfaces).map(|a| (r.name.clone(), a)),
            _ => None,
        })
        .collect()
}

/// What a file looks like on disk, so a part read from it is read again when it changes.
fn stamp(p: &Path) -> String {
    match std::fs::metadata(p) {
        Ok(m) => format!("{}:{:?}:{}", p.display(), m.modified().ok(), m.len()),
        Err(_) => format!("{}:-", p.display()),
    }
}

/// Everything the part's triangles depend on.
fn geometry_key(o: &crate::tunnel::TunnelOpts, plain: Option<(&str, &[String])>) -> String {
    let mut k = format!("{}|{}|{:?}|{}", stamp(&o.stl), o.scale, plain, serde_json::to_string(&o.parts).unwrap_or_default());
    for p in &o.parts {
        match &p.source {
            crate::parts::PartSource::Parametric { design, .. } => k += &stamp(design),
            crate::parts::PartSource::Discrete { file, .. } | crate::parts::PartSource::Buildings { file, .. } => k += &stamp(file),
            _ => {}
        }
    }
    k
}

type Memo = Mutex<Option<(String, Arc<PartGeometry>)>>;

/// The case's part (`o` as [`crate::case::Case::tunnel_opts`] gives it, `plain` as
/// [`crate::case::Case::plain_part`]) in metres with its named surfaces. Read once: later calls
/// with the same part and unchanged files share it, also across threads.
pub fn part_geometry(o: &crate::tunnel::TunnelOpts, plain: Option<(&str, &[String])>) -> Result<Arc<PartGeometry>, String> {
    static MEMO: OnceLock<Memo> = OnceLock::new();
    let memo = MEMO.get_or_init(|| Mutex::new(None));
    let key = geometry_key(o, plain);
    if let Some((k, g)) = memo.lock().ok().and_then(|m| m.clone()) {
        if k == key {
            return Ok(g);
        }
    }
    let mut s = crate::tunnel::read_surface(o, plain)?;
    for t in &mut s.tris {
        *t = t.map(|v| v.map(|c| c * o.scale));
    }
    let g = Arc::new(PartGeometry::new(s));
    if let Ok(mut m) = memo.lock() {
        *m = Some((key, g.clone()));
    }
    Ok(g)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sphere(r: f64) -> Vec<[V3; 3]> {
        crate::stl::icosphere([0.0; 3], r, 5)
    }

    #[test]
    fn a_sphere_casts_a_circle_from_every_side() {
        let s = sphere(0.5);
        let circle = std::f64::consts::PI * 0.25;
        for n in [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 2.0], [1.0, 1.0, 1.0]] {
            let a = projected_area(&s, n);
            assert!((a / circle - 1.0).abs() < 0.01, "{n:?}: {a} against {circle}");
        }
        let r = of_triangles(&s);
        assert!((r.length - 1.0).abs() < 1e-9, "{r:?}");
    }

    /// The lattice Boltzmann tunnel's frontal area before it moved here (a shadow along x on the
    /// part's y–z bounding box, `l / 400` apart): the shared rule gives it to the last bit, so LBM
    /// coefficients do not change.
    #[test]
    fn along_x_it_is_the_lattice_solvers_old_area() {
        fn old(tris: &[[V3; 3]]) -> f64 {
            let (lo, hi) = bounds(tris);
            let h = (hi[1] - lo[1]).max(hi[2] - lo[2]) / 400.0;
            let ny = ((hi[1] - lo[1]) / h).ceil() as usize + 1;
            let nz = ((hi[2] - lo[2]) / h).ceil() as usize + 1;
            let ray = |t: &[V3; 3], py: f64, pz: f64| {
                let e = |a: V3, b: V3| (b[1] - a[1]) * (pz - a[2]) - (b[2] - a[2]) * (py - a[1]);
                let (d1, d2, d3) = (e(t[0], t[1]), e(t[1], t[2]), e(t[2], t[0]));
                let neg = d1 < 0.0 || d2 < 0.0 || d3 < 0.0;
                let pos = d1 > 0.0 || d2 > 0.0 || d3 > 0.0;
                !(neg && pos) && (d1 + d2 + d3).abs() >= 1e-300
            };
            let mut hits = 0;
            for k in 0..nz {
                for j in 0..ny {
                    let (py, pz) = (lo[1] + (j as f64 + 0.5) * h + 1.234_567e-9, lo[2] + (k as f64 + 0.5) * h + 2.345_678e-9);
                    hits += tris.iter().any(|t| ray(t, py, pz)) as usize;
                }
            }
            hits as f64 * h * h
        }
        let mut s = crate::stl::icosphere([0.0; 3], 0.3, 2);
        // an off-centre, stretched shape too
        s.extend(crate::stl::icosphere([0.2, 0.25, -0.1], 0.17, 2).into_iter().map(|t| t.map(|v| [v[0] * 2.0, v[1], v[2] * 0.6])));
        assert_eq!(projected_area(&s, DRAG), old(&s));
        assert_eq!(projected_area(&s, [-1.0, 0.0, 0.0]), old(&s));
    }

    #[test]
    fn a_box_casts_its_faces() {
        // 1 × 2 × 3 m: along X the 2 × 3 face, along Y 1 × 3, along Z 1 × 2
        let s = crate::parts::Part { name: "B".into(), source: crate::parts::PartSource::Box { size: [1.0, 2.0, 3.0] }, placement: Default::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let tris = s.surface(Path::new(".")).unwrap().tris;
        for (n, want) in [([1.0, 0.0, 0.0], 6.0), ([0.0, 1.0, 0.0], 3.0), ([0.0, 0.0, -1.0], 2.0)] {
            let a = projected_area(&tris, n);
            assert!((a / want - 1.0).abs() < 0.01, "{n:?}: {a} against {want}");
        }
        assert_eq!(of_triangles(&tris).length, 3.0);
        assert_eq!(projected_area(&[], DRAG), 0.0);
    }

    #[test]
    fn named_surfaces_pick_their_triangles() {
        let p = crate::parts::Part { name: "B".into(), source: crate::parts::PartSource::Box { size: [1.0, 2.0, 3.0] }, placement: Default::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let g = PartGeometry::new(p.surface(Path::new(".")).unwrap());
        let whole = g.projected_area(DRAG, &[]).unwrap();
        assert!((whole / 6.0 - 1.0).abs() < 0.01, "{whole}");
        // one face of the box seen along X is the whole shadow; a face along the flow casts none
        assert!((g.projected_area(DRAG, &["B/XMax".into()]).unwrap() / 6.0 - 1.0).abs() < 0.01);
        assert!(g.projected_area(DRAG, &["B/YMin".into()]).unwrap() < 0.05);
        assert!((g.projected_area([0.0, 1.0, 0.0], &["B/Y*".into()]).unwrap() / 3.0 - 1.0).abs() < 0.01);
        assert_eq!(g.projected_area(DRAG, &["Nothing/*".into()]), None);
        // asked again: the same number, from the memo
        assert_eq!(g.projected_area(DRAG, &[]), Some(whole));
        assert_eq!(g.reference(), PartReference { frontal_area: whole, length: 3.0 });
    }
}
