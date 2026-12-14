// SPDX-License-Identifier: AGPL-3.0-or-later
//! Polygon clipping in a plane.
//!
//! [`clip_convex`] keeps the part of a polygon inside a convex polygon by clipping it against
//! the clip polygon's edges one at a time, the re-entrant polygon clipping of Sutherland and
//! Hodgman (1974): each pass walks the subject's edges and keeps the points on the inner side of
//! one clip edge, adding the crossing point wherever an edge crosses it. The result of clipping
//! against all edges is the intersection, a convex polygon when both are convex. A non-convex
//! clip polygon is cut into a fan of triangles around its centroid first ([`overlap`]).
//!
//! Source: I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", Communications of
//! the ACM 17(1), 32–42, 1974.

/// A point in the plane.
pub type P2 = [f64; 2];

/// Twice the signed area of a polygon: positive when its points run counter-clockwise.
pub fn area2(poly: &[P2]) -> f64 {
    let n = poly.len();
    (0..n).map(|i| cross(poly[i], poly[(i + 1) % n])).sum()
}

/// Signed area of a polygon (positive counter-clockwise).
pub fn area(poly: &[P2]) -> f64 {
    0.5 * area2(poly)
}

/// Area centroid of a polygon (the mean of its points when its area is zero).
pub fn centroid(poly: &[P2]) -> P2 {
    let n = poly.len();
    let a2 = area2(poly);
    if a2.abs() <= 1e-300 {
        let s = poly.iter().fold([0.0, 0.0], |s, p| [s[0] + p[0], s[1] + p[1]]);
        return [s[0] / n.max(1) as f64, s[1] / n.max(1) as f64];
    }
    let mut c = [0.0; 2];
    for i in 0..n {
        let (p, q) = (poly[i], poly[(i + 1) % n]);
        let w = cross(p, q);
        c[0] += (p[0] + q[0]) * w;
        c[1] += (p[1] + q[1]) * w;
    }
    [c[0] / (3.0 * a2), c[1] / (3.0 * a2)]
}

fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

/// Whether a counter-clockwise polygon is convex (collinear points allowed).
pub fn is_convex(poly: &[P2]) -> bool {
    let n = poly.len();
    let scale = poly.iter().map(|p| p[0].abs().max(p[1].abs())).fold(0.0, f64::max).max(1e-300);
    (0..n).all(|i| {
        let (a, b, c) = (poly[i], poly[(i + 1) % n], poly[(i + 2) % n]);
        cross(sub(b, a), sub(c, b)) >= -1e-12 * scale * scale
    })
}

/// The part of `subject` inside the convex, counter-clockwise polygon `clip` (Sutherland and
/// Hodgman 1974). Points on a clip edge count as inside. Empty when the two do not overlap.
pub fn clip_convex(subject: &[P2], clip: &[P2]) -> Vec<P2> {
    let mut out: Vec<P2> = subject.to_vec();
    let n = clip.len();
    // a tolerance relative to the clip polygon's size, so that edges that coincide (matching
    // meshes) neither drop the shared part nor leave slivers
    let size = clip.iter().map(|p| p[0].abs().max(p[1].abs())).fold(0.0, f64::max).max(1e-300);
    for i in 0..n {
        if out.is_empty() {
            break;
        }
        let (a, b) = (clip[i], clip[(i + 1) % n]);
        let e = sub(b, a);
        let len = (e[0] * e[0] + e[1] * e[1]).sqrt().max(1e-300);
        let eps = 1e-12 * size;
        // signed distance of p from the edge's line, positive inside (left of a → b)
        let side = |p: P2| cross(e, sub(p, a)) / len;
        let input = std::mem::take(&mut out);
        let m = input.len();
        for k in 0..m {
            let (p, q) = (input[k], input[(k + 1) % m]);
            let (sp, sq) = (side(p), side(q));
            let (pin, qin) = (sp >= -eps, sq >= -eps);
            if pin {
                out.push(p);
            }
            if pin != qin && (sp - sq).abs() > 0.0 {
                // strictly on opposite sides: add where p → q crosses the edge line
                if (sp > eps && sq < -eps) || (sp < -eps && sq > eps) {
                    let t = sp / (sp - sq);
                    out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
                }
            }
        }
    }
    tidy(out, size)
}

/// Drop repeated points and degenerate results.
fn tidy(poly: Vec<P2>, size: f64) -> Vec<P2> {
    let eps = 1e-12 * size;
    let mut out: Vec<P2> = Vec::with_capacity(poly.len());
    for p in poly {
        if out.last().is_none_or(|q: &P2| (p[0] - q[0]).abs() > eps || (p[1] - q[1]).abs() > eps) {
            out.push(p);
        }
    }
    while out.len() > 1 {
        let (f, l) = (out[0], out[out.len() - 1]);
        if (f[0] - l[0]).abs() <= eps && (f[1] - l[1]).abs() <= eps {
            out.pop();
        } else {
            break;
        }
    }
    if out.len() < 3 || area(&out).abs() <= 1e-14 * size * size {
        return vec![];
    }
    out
}

/// The overlap of two counter-clockwise polygons, in convex pieces. `clip` may be non-convex
/// if it is star-shaped about its centroid (as mesh faces are): it is then cut into a fan of
/// triangles about the centroid and `subject` is clipped by each.
pub fn overlap(subject: &[P2], clip: &[P2]) -> Vec<Vec<P2>> {
    if is_convex(clip) {
        let p = clip_convex(subject, clip);
        return if p.is_empty() { vec![] } else { vec![p] };
    }
    let c = centroid(clip);
    let n = clip.len();
    (0..n).map(|i| clip_convex(subject, &[c, clip[i], clip[(i + 1) % n]])).filter(|p| !p.is_empty()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(x0: f64, y0: f64, s: f64) -> Vec<P2> {
        vec![[x0, y0], [x0 + s, y0], [x0 + s, y0 + s], [x0, y0 + s]]
    }

    #[test]
    fn overlapping_squares() {
        let a = square(0.0, 0.0, 1.0);
        let b = square(0.5, 0.25, 1.0);
        let o = clip_convex(&b, &a);
        assert!((area(&o) - 0.5 * 0.75).abs() < 1e-14, "{o:?}");
        let c = centroid(&o);
        assert!((c[0] - 0.75).abs() < 1e-14 && (c[1] - 0.625).abs() < 1e-14);
        // apart or touching along an edge: nothing
        assert!(clip_convex(&square(2.0, 0.0, 1.0), &a).is_empty());
        assert!(clip_convex(&square(1.0, 0.0, 1.0), &a).is_empty());
        // identical: the whole square, no slivers or repeated points
        let s = clip_convex(&a, &a);
        assert_eq!(s.len(), 4);
        assert!((area(&s) - 1.0).abs() < 1e-14);
    }

    #[test]
    fn pieces_of_a_split_face_add_up() {
        // a unit square cut by a staggered grid of 0.3-wide squares: the overlaps tile it
        let a = square(0.0, 0.0, 1.0);
        let mut total = 0.0;
        for i in -1..5 {
            for j in -1..5 {
                let b = square(0.1 + 0.3 * i as f64, -0.05 + 0.3 * j as f64, 0.3);
                for p in overlap(&b, &a) {
                    total += area(&p);
                }
            }
        }
        assert!((total - 1.0).abs() < 1e-12, "{total}");
    }

    #[test]
    fn a_non_convex_clip_polygon_is_cut_into_a_fan() {
        // an L shape (star-shaped about its centroid)
        let l = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0]];
        assert!(!is_convex(&l));
        let big = square(-1.0, -1.0, 5.0);
        let pieces = overlap(&big, &l);
        let total: f64 = pieces.iter().map(|p| area(p)).sum();
        assert!((total - 3.0).abs() < 1e-12, "{total}");
    }
}
