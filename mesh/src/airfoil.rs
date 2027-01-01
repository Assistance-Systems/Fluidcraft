// SPDX-License-Identifier: AGPL-3.0-or-later
//! A 2D O-grid around a NACA four-digit section, written as a Gmsh 2.2 file of quadrilaterals
//! (the 2D mesh [`crate::gmsh`] extrudes one cell thick). The wall is `wall_airfoil`, the outer
//! circle is split into `inlet` (the half the flow comes from) and `outlet`.
//!
//! The grid is marched out layer by layer: each step goes along the normal of the layer before it
//! (smoothed more the farther out, so the corners of the wall round off), turning towards the
//! direction away from the centre as the layers go out, and the last layers are stretched onto the
//! circle. The distances grow geometrically from the first cell height, and never faster than the
//! cells around the airfoil are wide.

use crate::geom::V3;
use std::fmt::Write as _;

/// What to make.
#[derive(Clone, Debug, PartialEq)]
pub struct AirfoilSpec {
    /// The section: "0012", "2412", "NACA 4415".
    pub code: String,
    /// The chord, m; the leading edge is at the origin and the trailing edge at (chord, 0).
    pub chord: f64,
    /// A sharp trailing edge (the last coefficient of the thickness −0.1036, as NASA's Turbulence
    /// Modeling Resource has it) instead of the blunt one of the original formula (−0.1015), which
    /// is 0.25 % of the chord thick. The default is the blunt one: an O-grid has only two cells at a
    /// sharp edge, each with an angle of 173°, and they come out skewed (skewness 3.4, a wall cell
    /// at 64° non-orthogonality); the blunt edge has two corners of about 90°.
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
        AirfoilSpec { code: code.into(), chord, sharp: false, around: 240, first: 1e-5 * chord, growth: 1.15, radius: 100.0, alpha_deg: 0.0 }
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
    let point = |x: f64, upper: bool| -> [f64; 2] {
        let (yc, dy) = camber(x);
        let th = dy.atan();
        let s = if upper { 1.0 } else { -1.0 };
        let y = half(x);
        [x - s * y * th.sin(), yc + s * y * th.cos()]
    };
    let nose = 0.5 * (5.0 * t * 0.2969) * (5.0 * t * 0.2969);
    let mut pts: Vec<[f64; 2]> = spaced(side, nose, |x| point(x, true)).into_iter().rev().map(|x| point(x, true)).collect();
    // a sharp edge is one point; a blunt one has its lower corner too
    pts.extend(spaced(side, nose, |x| point(x, false)).into_iter().skip(1).take(if sharp { side - 1 } else { side }).map(|x| point(x, false)));
    Ok(pts)
}

/// Where along the chord (0 to 1) the ends of the `cells` cells of one side lie, from the leading edge to the
/// trailing edge. Along the wall they start at a tenth of the nose's radius, so that it turns by about as many
/// degrees from one to the next round a thin section as round a thick one, and at 0.2 % of the chord at the trailing
/// edge, and grow by a tenth from one to the next up to 1.25 % of the chord in between. That takes about a hundred
/// cells; with another number they are all smaller or larger by the same factor.
///
/// The pressure drag of a section is the small difference between the forces that push its front back and its rear
/// forward. Cells that turn by 20 or 30° at the nose make most of the error in it.
fn spaced(cells: usize, nose: f64, point: impl Fn(f64) -> [f64; 2]) -> Vec<f64> {
    const FINE: usize = 20_000;
    // x = v², which goes evenly along a round nose
    let x = |i: usize| (i as f64 / FINE as f64).powi(2);
    let mut along = vec![0.0; FINE + 1];
    let mut last = point(0.0);
    for i in 1..=FINE {
        let p = point(x(i));
        along[i] = along[i - 1] + (p[0] - last[0]).hypot(p[1] - last[1]);
        last = p;
    }
    let size = |i: usize| (0.1 * nose + 0.1 * along[i]).min(0.002 + 0.1 * (along[FINE] - along[i])).min(0.0125);
    // cells of that size from the leading edge to each fine point
    let mut count = vec![0.0; FINE + 1];
    for i in 1..=FINE {
        count[i] = count[i - 1] + 0.5 * (along[i] - along[i - 1]) * (1.0 / size(i) + 1.0 / size(i - 1));
    }
    (0..=cells)
        .map(|k| {
            let want = count[FINE] * (k as f64 / cells as f64);
            let i = count.partition_point(|c| *c < want).clamp(1, FINE);
            let v = (i - 1) as f64 + (want - count[i - 1]) / (count[i] - count[i - 1]);
            (v / FINE as f64).powi(2)
        })
        .collect()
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

    /// The cells round the section are fine enough to turn with it at the nose, whatever its thickness, and
    /// none is much larger than the one before it. Until 2026-12-25 the wall turned by 30° at the nose of a
    /// 0012 with 240 points and by 21° with 480, and the drag of tutorial 2 was a quarter too high.
    #[test]
    fn the_wall_turns_little_by_little_round_the_nose() {
        for (code, sharp) in [("0006", false), ("0012", false), ("0012", true), ("0024", false), ("2412", false), ("4415", false)] {
            let turns = |n: usize| -> f64 {
                let s = section(code, sharp, n).unwrap();
                assert_eq!(s.len(), if sharp { n } else { n + 1 });
                let nose = (0..s.len()).find(|i| s[*i] == [0.0, 0.0]).unwrap();
                assert_eq!(nose, n / 2);
                assert!((s[0][0] - 1.0).abs() < 2e-3 && s.iter().all(|p| p[0] < 1.0 + 2e-3), "{code}: {:?}", s[0]);
                let long: Vec<f64> = s.windows(2).map(|w| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1])).collect();
                let step = long.windows(2).map(|w| (w[1] / w[0]).max(w[0] / w[1])).fold(0.0, f64::max);
                let along: Vec<f64> = s.windows(2).map(|w| (w[1][1] - w[0][1]).atan2(w[1][0] - w[0][0]).to_degrees()).collect();
                let turn = along.windows(2).map(|w| (w[1] - w[0]).rem_euclid(360.0)).map(|a| a.min(360.0 - a)).fold(0.0, f64::max);
                println!("{code} {n}: {:.5} at the nose, {:.5} at the tail, step {step:.2}, turn {turn:.1}", long[nose], long[0]);
                assert!(step < 1.0 + 0.12 * 240.0 / n as f64, "{code} with {n} points: a cell {step} times the one beside it");
                turn
            };
            let (some, twice) = (turns(240), turns(480));
            assert!(some < 7.5 && twice < 0.55 * some, "{code}: {some}° with 240 points, {twice}° with 480");
        }
    }
}
