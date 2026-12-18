// SPDX-License-Identifier: AGPL-3.0-or-later
//! A 2D O-grid around a NACA four-digit section, written as a Gmsh 2.2 file of quadrilaterals
//! (the 2D mesh [`crate::gmsh`] extrudes one cell thick). The wall is `wall_airfoil`, the outer
//! circle is split into `inlet` (the half the flow comes from) and `outlet`.
//!
//! The grid is algebraic: layer `j` of point `i` lies a distance `d_j` out along the surface
//! normal (so the first layers are orthogonal to the wall), blended into the point of the outer
//! circle at the same angle as the layers get farther out. The distances grow geometrically from
//! the first cell height, and never faster than the cells around the airfoil are wide.

use crate::geom::V3;
use std::fmt::Write as _;

/// Passes of smoothing of the wall normals.
const SMOOTHING: usize = 0;

/// What to make.
#[derive(Clone, Debug, PartialEq)]
pub struct AirfoilSpec {
    /// The section: "0012", "2412", "NACA 4415".
    pub code: String,
    /// The chord, m; the leading edge is at the origin and the trailing edge at (chord, 0).
    pub chord: f64,
    /// A sharp trailing edge (the last coefficient of the thickness −0.1036, as NASA's Turbulence
    /// Modeling Resource has it) instead of the blunt one of the original formula (−0.1015).
    pub sharp: bool,
    /// Points around the wall (even, at least 40; a blunt trailing edge adds one).
    pub around: usize,
    /// Height of the first cell, m.
    pub first: f64,
    /// Growth of the cell height layer by layer (1.02 to 1.5).
    pub growth: f64,
    /// Radius of the outer circle, in chords.
    pub radius: f64,
    /// Angle of attack, degrees: it turns which half of the outer circle is the inlet; the
    /// airfoil stays along X.
    pub alpha_deg: f64,
}

impl AirfoilSpec {
    pub fn new(code: &str, chord: f64) -> AirfoilSpec {
        AirfoilSpec { code: code.into(), chord, sharp: true, around: 240, first: 1e-5 * chord, growth: 1.15, radius: 100.0, alpha_deg: 0.0 }
    }
}

/// The result: the file's text and what is in it.
#[derive(Clone, Debug)]
pub struct Airfoil {
    pub msh: String,
    pub cells: usize,
    pub layers: usize,
    /// The wall's points, (x, y) in m, round from the trailing edge over the top to the bottom.
    pub wall: Vec<[f64; 2]>,
}

/// The digits of a section name: (max camber, its place, thickness) as fractions of the chord.
pub fn parse_naca4(code: &str) -> Result<(f64, f64, f64), String> {
    let digits: String = code.chars().filter(|c| c.is_ascii_digit()).collect();
    if digits.len() != 4 || !code.to_ascii_lowercase().replace("naca", "").trim().chars().all(|c| c.is_ascii_digit()) {
        return Err(format!("\"{code}\" is not a NACA four-digit section (like 0012 or 2412)"));
    }
    let d: Vec<f64> = digits.chars().map(|c| c.to_digit(10).unwrap() as f64).collect();
    let (m, p, t) = (d[0] / 100.0, d[1] / 10.0, (d[2] * 10.0 + d[3]) / 100.0);
    if t <= 0.0 {
        return Err("the thickness (the last two digits) must be above 0".into());
    }
    if (m > 0.0) != (p > 0.0) {
        return Err("a cambered section needs both the camber and its place (like 2412); an uncambered one neither (0012)".into());
    }
    Ok((m, p, t))
}

/// The points of the section round from the trailing edge over the top to the leading edge and
/// back along the bottom, chord 1, `n` points (even), the trailing edge once.
pub fn section(code: &str, sharp: bool, n: usize) -> Result<Vec<[f64; 2]>, String> {
    let (m, p, t) = parse_naca4(code)?;
    let last = if sharp { -0.1036 } else { -0.1015 };
    let half = |x: f64| 5.0 * t * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) + last * x.powi(4));
    let camber = |x: f64| -> (f64, f64) {
        if m == 0.0 {
            (0.0, 0.0)
        } else if x < p {
            (m / (p * p) * (2.0 * p * x - x * x), 2.0 * m / (p * p) * (p - x))
        } else {
            (m / ((1.0 - p) * (1.0 - p)) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x), 2.0 * m / ((1.0 - p) * (1.0 - p)) * (p - x))
        }
    };
    let side = n / 2;
    // from the trailing edge (1) to the leading edge (0): a cosine spacing, which crowds the points at both
    // ends, mixed with an even one so that the cells at the trailing edge are not too small
    let xs: Vec<f64> = (0..=side)
        .map(|i| {
            let u = i as f64 / side as f64;
            0.75 * 0.5 * (1.0 + (std::f64::consts::PI * u).cos()) + 0.25 * (1.0 - u)
        })
        .collect();
    let point = |x: f64, upper: bool| -> [f64; 2] {
        let (yc, dy) = camber(x);
        let th = dy.atan();
        let s = if upper { 1.0 } else { -1.0 };
        let y = half(x);
        [x - s * y * th.sin(), yc + s * y * th.cos()]
    };
    let mut pts: Vec<[f64; 2]> = xs.iter().map(|&x| point(x, true)).collect();
    // a sharp edge is one point; a blunt one has its lower corner too
    pts.extend(xs.iter().rev().skip(1).take(if sharp { side - 1 } else { side }).map(|&x| point(x, false)));
    Ok(pts)
}

/// Make the mesh file.
pub fn generate(spec: &AirfoilSpec) -> Result<Airfoil, String> {
    if !(spec.chord > 0.0 && spec.chord.is_finite()) {
        return Err("the chord must be above 0 m".into());
    }
    if spec.around < 40 || spec.around % 2 != 0 || spec.around > 4000 {
        return Err("points around the wall must be an even number from 40 to 4000".into());
    }
    if !(1.02..=1.5).contains(&spec.growth) {
        return Err("the growth must be between 1.02 and 1.5".into());
    }
    if !(spec.first > 0.0 && spec.first < 0.05 * spec.chord) {
        return Err("the first cell must be above 0 and below 5 % of the chord".into());
    }
    if !(5.0..=2000.0).contains(&spec.radius) {
        return Err("the outer circle must be 5 to 2000 chords out".into());
    }
    let unit = section(&spec.code, spec.sharp, spec.around)?;
    let c = spec.chord;
    let s: Vec<[f64; 2]> = unit.iter().map(|p| [p[0] * c, p[1] * c]).collect();
    let n = s.len();
    // outward unit normals; at the trailing edge the average of both sides, along +X
    let mut nrm: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let (a, b) = (s[(i + n - 1) % n], s[(i + 1) % n]);
            let t = [b[0] - a[0], b[1] - a[1]];
            let l = t[0].hypot(t[1]).max(1e-300);
            // the points go counter-clockwise (over the top towards the leading edge), so outward is the tangent turned by -90 degrees
            [t[1] / l, -t[0] / l]
        })
        .collect();
    // a few passes of smoothing along the wall make the layers fan out gently at the edges
    for _ in 0..SMOOTHING {
        let old = nrm.clone();
        for i in 0..n {
            let (a, b, k) = (old[(i + n - 1) % n], old[(i + 1) % n], old[i]);
            let v = [a[0] + 2.0 * k[0] + b[0], a[1] + 2.0 * k[1] + b[1]];
            let l = v[0].hypot(v[1]).max(1e-300);
            nrm[i] = [v[0] / l, v[1] / l];
        }
    }
    let centre = [0.5 * c, 0.0];
    let r_out = spec.radius * c;
    // wall-normal distances: geometric, never much taller than wide
    let mut dist = vec![0.0];
    let (mut d, mut h) = (0.0, spec.first);
    while d < r_out - 0.5 * h {
        d += h;
        dist.push(d);
        let wide = 0.8 * 2.0 * std::f64::consts::PI * (0.5 * c + d) / n as f64;
        h = (h * spec.growth).min(wide.max(spec.first));
        if dist.len() > 600 {
            return Err("too many layers: raise the growth or the first cell, or bring the outer circle closer".into());
        }
    }
    let m = dist.len() - 1;
    let top = *dist.last().unwrap();
    let sigma: Vec<f64> = dist.iter().map(|d| d / top).collect();
    // march out from the wall layer by layer, each step along the normal of the layer before
    // (smoothed more the farther out, so the corners of the wall round off into a circle), turning
    // towards the direction away from the centre as the layers go out
    let mut at: Vec<Vec<[f64; 2]>> = vec![s.clone()];
    for j in 1..=m {
        let sg = 0.5 * (sigma[j] + sigma[j - 1]);
        let w = sg * sg * sg * (sg * (6.0 * sg - 15.0) + 10.0);
        let step = dist[j] - dist[j - 1];
        let prev = &at[j - 1];
        let mut dir: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let (a, b) = (prev[(i + n - 1) % n], prev[(i + 1) % n]);
                let t = [b[0] - a[0], b[1] - a[1]];
                let l = t[0].hypot(t[1]).max(1e-300);
                [t[1] / l, -t[0] / l]
            })
            .collect();
        for _ in 0..(2 + j / 3).min(60) {
            let old = dir.clone();
            for i in 0..n {
                let (a, b, k) = (old[(i + n - 1) % n], old[(i + 1) % n], old[i]);
                let v = [a[0] + 2.0 * k[0] + b[0], a[1] + 2.0 * k[1] + b[1]];
                let l = v[0].hypot(v[1]).max(1e-300);
                dir[i] = [v[0] / l, v[1] / l];
            }
        }
        let row: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let away = [prev[i][0] - centre[0], prev[i][1] - centre[1]];
                let l = away[0].hypot(away[1]).max(1e-300);
                let v = [(1.0 - w) * dir[i][0] + w * away[0] / l, (1.0 - w) * dir[i][1] + w * away[1] / l];
                let lv = v[0].hypot(v[1]).max(1e-300);
                [prev[i][0] + step * v[0] / lv, prev[i][1] + step * v[1] / lv]
            })
            .collect();
        at.push(row);
    }
    // stretch the layers radially so that the last one lies on the circle
    let radius_of = |p: [f64; 2]| (p[0] - centre[0]).hypot(p[1] - centre[1]);
    let scale: Vec<f64> = (0..n).map(|i| r_out / radius_of(at[m][i])).collect();
    let mut nodes: Vec<V3> = Vec::with_capacity(n * (m + 1));
    for j in 0..=m {
        let sg = sigma[j];
        let w = sg * sg * sg * (sg * (6.0 * sg - 15.0) + 10.0);
        for i in 0..n {
            let f = 1.0 + (scale[i] - 1.0) * w;
            let p = at[j][i];
            nodes.push([centre[0] + (p[0] - centre[0]) * f, centre[1] + (p[1] - centre[1]) * f, 0.0]);
        }
    }
    let id = |i: usize, j: usize| j * n + (i % n) + 1;
    let alpha = spec.alpha_deg.to_radians();
    let flow = [alpha.cos(), alpha.sin()];
    let mut out = String::new();
    out.push_str("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n4\n1 1 \"wall_airfoil\"\n1 2 \"inlet\"\n1 3 \"outlet\"\n2 4 \"fluid\"\n$EndPhysicalNames\n");
    let _ = writeln!(out, "$Nodes\n{}", nodes.len());
    for (k, p) in nodes.iter().enumerate() {
        let _ = writeln!(out, "{} {:.9e} {:.9e} 0", k + 1, p[0], p[1]);
    }
    out.push_str("$EndNodes\n");
    let mut elems: Vec<String> = vec![];
    for i in 0..n {
        elems.push(format!("1 2 1 1 {} {}", id(i, 0), id(i + 1, 0)));
    }
    for i in 0..n {
        // the outer segment's outward normal against the flow: the flow comes in here
        let (a, b) = (&nodes[id(i, m) - 1], &nodes[id(i + 1, m) - 1]);
        let (mx, my) = (0.5 * (a[0] + b[0]) - centre[0], 0.5 * (a[1] + b[1]) - centre[1]);
        let inlet = mx * flow[0] + my * flow[1] < 0.0;
        elems.push(format!("1 2 {} {} {} {}", if inlet { 2 } else { 3 }, if inlet { 2 } else { 3 }, id(i, m), id(i + 1, m)));
    }
    for j in 0..m {
        for i in 0..n {
            elems.push(format!("3 2 4 4 {} {} {} {}", id(i, j), id(i, j + 1), id(i + 1, j + 1), id(i + 1, j)));
        }
    }
    let _ = writeln!(out, "$Elements\n{}", elems.len());
    for (k, e) in elems.iter().enumerate() {
        // "type ntags phys geom nodes…"; the line elements' tag lists are [phys, geom]
        let _ = writeln!(out, "{} {}", k + 1, e);
    }
    out.push_str("$EndElements\n");
    Ok(Airfoil { msh: out, cells: n * m, layers: m, wall: s })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_section_names_are_read() {
        assert_eq!(parse_naca4("0012").unwrap(), (0.0, 0.0, 0.12));
        assert_eq!(parse_naca4("NACA 2412").unwrap(), (0.02, 0.4, 0.12));
        assert!(parse_naca4("23012").is_err() && parse_naca4("0000").is_err() && parse_naca4("2012").is_err());
    }

    #[test]
    fn a_sharp_0012_closes_at_the_trailing_edge_and_is_12_percent_thick() {
        let s = section("0012", true, 200).unwrap();
        assert_eq!(s.len(), 200);
        assert!((s[0][0] - 1.0).abs() < 1e-12 && s[0][1].abs() < 1e-9, "{:?}", s[0]);
        let thick = s.iter().map(|p| p[1]).fold(f64::MIN, f64::max) * 2.0;
        assert!((thick - 0.12).abs() < 2e-3, "{thick}");
    }
}
