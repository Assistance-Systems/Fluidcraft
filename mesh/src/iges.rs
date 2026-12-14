// SPDX-License-Identifier: AGPL-3.0-or-later
//! Read IGES surface geometry and turn it into triangles for the mesher.
//!
//! IGES (Initial Graphics Exchange Specification, version 5.3, US Product Data Association,
//! 1996) is still the format most published ship hulls come in (the KCS, KVLCC2 and DTMB 5415
//! of the Tokyo and Gothenburg CFD workshops). A file has fixed 80-column records: column 73
//! tells the section (S start, G global, D directory entry, P parameter data, T terminate).
//! Every entity has two D lines (its type, a pointer to its parameter lines and a pointer to a
//! transformation matrix) and P lines holding comma-separated parameters ended by the record
//! delimiter `;`, with the D line number of their entity in columns 66–72.
//!
//! Read here:
//!
//! * type 128, rational B-spline surface (degrees M1, M2; control points with weights; knot
//!   vectors; parameter range), the entity hull lines are exported as;
//! * type 124, transformation matrix (a 3 × 4 matrix [R | t]), applied to the surfaces that
//!   point to one.
//!
//! Other entities (curves, trimmed surfaces) are counted and skipped. Untrimmed surfaces are
//! enough for hull lines; a trimmed surface (type 144) is reported so the caller can tell the
//! user the import is incomplete.
//!
//! Surfaces are evaluated with the Cox–de Boor recursion (L. Piegl & W. Tiller, *The NURBS
//! Book*, 2nd ed., Springer 1997, algorithms A2.2 and A4.3) on a regular parameter grid and
//! split into triangles.

use crate::geom::V3;
use std::collections::HashMap;
use std::fmt;

/// A rational B-spline surface (IGES type 128).
#[derive(Clone, Debug)]
pub struct NurbsSurface {
    /// D line number of the entity in the file.
    pub entity: usize,
    pub degree: [usize; 2],
    /// Knot vectors in u and v.
    pub knots: [Vec<f64>; 2],
    /// Control points, `points[j][i]` for u index i and v index j, with their weights.
    pub points: Vec<Vec<V3>>,
    pub weights: Vec<Vec<f64>>,
    /// Parameter range (u0, u1, v0, v1).
    pub range: [f64; 4],
}

/// What a file held.
#[derive(Clone, Debug, Default)]
pub struct IgesModel {
    pub surfaces: Vec<NurbsSurface>,
    /// Entity types that were skipped, with their counts.
    pub skipped: Vec<(i64, usize)>,
    /// Model unit from the global section, as its IGES code (1 inch, 2 mm, 6 m, …) and name.
    pub unit: (i64, String),
}

impl IgesModel {
    /// Scale factor from the file's unit to metres, if the unit is known.
    pub fn metres_per_unit(&self) -> Option<f64> {
        Some(match self.unit.0 {
            1 => 0.0254,
            2 => 1e-3,
            4 => 0.3048,
            5 => 1609.344,
            6 => 1.0,
            7 => 1000.0,
            8 => 2.54e-5,
            9 => 1e-6,
            10 => 1e-2,
            11 => 2.54e-8,
            _ => return None,
        })
    }

    /// Whether the file had trimmed surfaces (type 144), which this reader does not trim.
    pub fn has_trimmed_surfaces(&self) -> bool {
        self.skipped.iter().any(|(t, _)| *t == 144)
    }
}

#[derive(Debug)]
pub struct IgesError(pub String);

impl fmt::Display for IgesError {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "IGES: {}", self.0)
    }
}

impl std::error::Error for IgesError {}

fn err<T>(m: impl Into<String>) -> Result<T, IgesError> {
    Err(IgesError(m.into()))
}

/// Parse IGES text.
pub fn parse(text: &str) -> Result<IgesModel, IgesError> {
    let mut global = String::new();
    let mut dir: Vec<String> = Vec::new();
    let mut params: HashMap<usize, String> = HashMap::new();
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if line.len() < 73 {
            continue;
        }
        let Some(section) = line.as_bytes().get(72).map(|&b| b as char) else {
            continue;
        };
        match section {
            'G' => global.push_str(&line[..72]),
            'D' => dir.push(line[..72.min(line.len())].to_string()),
            'P' => {
                let de: usize = line.get(64..72).unwrap_or("").trim().parse().map_err(|_| {
                    IgesError(format!("parameter line without a directory pointer: {line}"))
                })?;
                params.entry(de).or_default().push_str(&line[..64]);
            }
            _ => {}
        }
    }
    if !dir.len().is_multiple_of(2) {
        return err("odd number of directory lines");
    }
    let field = |l: &str, i: usize| -> i64 { l.get(8 * i..8 * i + 8).unwrap_or("").trim().parse().unwrap_or(0) };
    let (pdelim, rdelim) = delimiters(&global);
    let unit = global_unit(&global, pdelim, rdelim);
    let mut matrices: HashMap<usize, [[f64; 4]; 3]> = HashMap::new();
    let mut entities = Vec::new();
    for k in 0..dir.len() / 2 {
        let de = 2 * k + 1;
        let kind = field(&dir[2 * k], 0);
        let transform = field(&dir[2 * k], 6).max(0) as usize;
        let p = params.get(&de).cloned().unwrap_or_default();
        let values = split_params(&p, pdelim, rdelim);
        if kind == 124 {
            let v = numbers(&values[1..])?;
            if v.len() < 12 {
                return err(format!("transformation matrix {de} has {} values", v.len()));
            }
            matrices.insert(
                de,
                [
                    [v[0], v[1], v[2], v[3]],
                    [v[4], v[5], v[6], v[7]],
                    [v[8], v[9], v[10], v[11]],
                ],
            );
        }
        entities.push((de, kind, transform, values));
    }
    let mut model = IgesModel { unit, ..Default::default() };
    let mut skipped: HashMap<i64, usize> = HashMap::new();
    for (de, kind, transform, values) in entities {
        match kind {
            128 => {
                let mut s = surface(de, &values)?;
                if transform != 0 {
                    let t = matrices
                        .get(&transform)
                        .ok_or_else(|| IgesError(format!("surface {de} points to missing matrix {transform}")))?;
                    for row in s.points.iter_mut() {
                        for p in row.iter_mut() {
                            *p = [0, 1, 2].map(|r| t[r][0] * p[0] + t[r][1] * p[1] + t[r][2] * p[2] + t[r][3]);
                        }
                    }
                }
                model.surfaces.push(s);
            }
            124 => {}
            t => *skipped.entry(t).or_default() += 1,
        }
    }
    model.skipped = skipped.into_iter().collect();
    model.skipped.sort();
    Ok(model)
}

/// Parameter and record delimiters from the start of the global section (`1H,` and `1H;`
/// by default).
fn delimiters(g: &str) -> (char, char) {
    let mut pd = ',';
    let mut rd = ';';
    let b: Vec<char> = g.chars().collect();
    if b.len() >= 3 && b[0] == '1' && (b[1] == 'H' || b[1] == 'h') {
        pd = b[2];
        // then the parameter delimiter, then the record delimiter
        if b.len() >= 7 && b[4] == '1' && (b[5] == 'H' || b[5] == 'h') {
            rd = b[6];
        }
    }
    (pd, rd)
}

/// Unit flag (global parameter 14) and unit name (15).
fn global_unit(g: &str, pd: char, rd: char) -> (i64, String) {
    let v = split_params(g, pd, rd);
    let flag = v.get(13).and_then(|s| s.trim().parse().ok()).unwrap_or(0);
    let name = v.get(14).map(|s| hollerith(s)).unwrap_or_default();
    (flag, name)
}

fn hollerith(s: &str) -> String {
    let s = s.trim();
    match s.find(['H', 'h']) {
        Some(i) if s[..i].chars().all(|c| c.is_ascii_digit()) && i > 0 => s[i + 1..].to_string(),
        _ => s.to_string(),
    }
}

/// Split parameter data at the delimiters, skipping Hollerith strings (`nH…`) so that a
/// delimiter inside a string does not split it.
fn split_params(p: &str, pd: char, rd: char) -> Vec<String> {
    let c: Vec<char> = p.chars().collect();
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut i = 0;
    while i < c.len() {
        let ch = c[i];
        if ch == rd {
            break;
        }
        if ch == pd {
            out.push(std::mem::take(&mut cur));
            i += 1;
            continue;
        }
        if (ch == 'H' || ch == 'h') && !cur.trim().is_empty() && cur.trim().chars().all(|d| d.is_ascii_digit()) {
            let n: usize = cur.trim().parse().unwrap_or(0);
            cur.push(ch);
            for k in 0..n {
                if let Some(&x) = c.get(i + 1 + k) {
                    cur.push(x);
                }
            }
            i += 1 + n;
            continue;
        }
        cur.push(ch);
        i += 1;
    }
    out.push(cur);
    out
}

fn numbers(v: &[String]) -> Result<Vec<f64>, IgesError> {
    v.iter()
        .map(|s| {
            let t = s.trim().replace(['D', 'd'], "E");
            if t.is_empty() {
                Ok(0.0)
            } else {
                t.parse::<f64>().map_err(|_| IgesError(format!("not a number: {s}")))
            }
        })
        .collect()
}

fn surface(de: usize, values: &[String]) -> Result<NurbsSurface, IgesError> {
    let v = numbers(values.get(1..).unwrap_or(&[]))?;
    let bad = || IgesError(format!("B-spline surface {de}: too few parameters"));
    if v.len() < 9 {
        return Err(bad());
    }
    let (k1, k2, m1, m2) = (v[0] as usize, v[1] as usize, v[2] as usize, v[3] as usize);
    // knot counts: N + 2M + 1 = K + M + 2
    let (a, b) = (k1 + m1 + 2, k2 + m2 + 2);
    let np = (k1 + 1) * (k2 + 1);
    let need = 9 + a + b + np + 3 * np + 4;
    if v.len() < need {
        return Err(bad());
    }
    let mut i = 9;
    let s = v[i..i + a].to_vec();
    i += a;
    let t = v[i..i + b].to_vec();
    i += b;
    let w: Vec<f64> = v[i..i + np].to_vec();
    i += np;
    let c: Vec<f64> = v[i..i + 3 * np].to_vec();
    i += 3 * np;
    let range = [v[i], v[i + 1], v[i + 2], v[i + 3]];
    let points = (0..=k2)
        .map(|j| (0..=k1).map(|ii| {
            let q = 3 * (j * (k1 + 1) + ii);
            [c[q], c[q + 1], c[q + 2]]
        }).collect())
        .collect();
    let weights = (0..=k2).map(|j| w[j * (k1 + 1)..(j + 1) * (k1 + 1)].to_vec()).collect();
    Ok(NurbsSurface {
        entity: de,
        degree: [m1, m2],
        knots: [s, t],
        points,
        weights,
        range,
    })
}

/// Values of all B-spline basis functions of degree `p` at `u` (zero outside their span).
fn basis(knots: &[f64], p: usize, u: f64) -> Vec<f64> {
    let n = knots.len() - p - 1;
    // knot span: knots[k] <= u < knots[k+1], the last span closed at the end
    let mut k = n - 1;
    if u < knots[n] {
        k = p;
        while k + 1 < knots.len() && knots[k + 1] <= u {
            k += 1;
        }
        k = k.min(n - 1);
    }
    let mut nb = vec![0.0; knots.len() - 1];
    nb[k] = 1.0;
    for d in 1..=p {
        let mut next = vec![0.0; knots.len() - 1 - d];
        for i in 0..next.len() {
            let mut val = 0.0;
            let l = knots[i + d] - knots[i];
            if l > 0.0 {
                val += (u - knots[i]) / l * nb[i];
            }
            let r = knots[i + d + 1] - knots[i + 1];
            if r > 0.0 {
                val += (knots[i + d + 1] - u) / r * nb[i + 1];
            }
            next[i] = val;
        }
        nb = next;
    }
    nb
}

impl NurbsSurface {
    /// Point at parameters (u, v).
    pub fn eval(&self, u: f64, v: f64) -> V3 {
        let bu = basis(&self.knots[0], self.degree[0], u);
        let bv = basis(&self.knots[1], self.degree[1], v);
        let (mut x, mut wsum) = ([0.0; 3], 0.0);
        for (j, row) in self.points.iter().enumerate() {
            if bv[j] == 0.0 {
                continue;
            }
            for (i, p) in row.iter().enumerate() {
                let w = bu[i] * bv[j] * self.weights[j][i];
                if w == 0.0 {
                    continue;
                }
                wsum += w;
                for a in 0..3 {
                    x[a] += w * p[a];
                }
            }
        }
        x.map(|c| c / wsum)
    }

    /// Points on an `nu` × `nv` grid over the parameter range, `grid[j][i]`.
    pub fn grid(&self, nu: usize, nv: usize) -> Vec<Vec<V3>> {
        let [u0, u1, v0, v1] = self.range;
        (0..nv)
            .map(|j| {
                let v = v0 + (v1 - v0) * j as f64 / (nv - 1) as f64;
                (0..nu)
                    .map(|i| self.eval(u0 + (u1 - u0) * i as f64 / (nu - 1) as f64, v))
                    .collect()
            })
            .collect()
    }

    /// Approximate size of the surface along u and v (length of the control polygon through its
    /// middle row and column).
    fn extent(&self) -> [f64; 2] {
        let len = |pts: &[V3]| pts.windows(2).map(|w| crate::geom::norm(crate::geom::sub(w[1], w[0]))).sum::<f64>();
        let row = &self.points[self.points.len() / 2];
        let col: Vec<V3> = self.points.iter().map(|r| r[r.len() / 2]).collect();
        [len(row), len(&col)]
    }

    /// Triangles on a grid fine enough that no grid step is longer than `size` (at least
    /// `min_steps` steps each way). Degenerate triangles (at a collapsed edge) are left out.
    pub fn triangles(&self, size: f64, min_steps: usize) -> Vec<[V3; 3]> {
        let e = self.extent();
        let steps = |l: f64| ((l / size).ceil() as usize).max(min_steps).min(2000);
        let (nu, nv) = (steps(e[0]) + 1, steps(e[1]) + 1);
        let g = self.grid(nu, nv);
        let mut out = Vec::with_capacity(2 * nu * nv);
        for j in 0..nv - 1 {
            for i in 0..nu - 1 {
                let (a, b, c, d) = (g[j][i], g[j][i + 1], g[j + 1][i + 1], g[j + 1][i]);
                for t in [[a, b, c], [a, c, d]] {
                    let n = crate::geom::cross(crate::geom::sub(t[1], t[0]), crate::geom::sub(t[2], t[0]));
                    if crate::geom::norm(n) > 1e-14 * (size * size).max(1e-30) {
                        out.push(t);
                    }
                }
            }
        }
        out
    }
}

/// All surfaces of a model as triangles (see [`NurbsSurface::triangles`]), in file units.
pub fn triangulate(model: &IgesModel, size: f64, min_steps: usize) -> Vec<[V3; 3]> {
    model.surfaces.iter().flat_map(|s| s.triangles(size, min_steps)).collect()
}

/// Close a half hull given on one side of the centre plane y = 0 (y ≥ 0, the usual way hull
/// lines are published) into a solid: cut it at the height `deck` (z up), mirror it to the
/// other side and put a flat lid on the cut. The result encloses the hull below `deck`, ready
/// for the inside test of the mesher. Triangles are oriented as given; the mirrored ones are
/// flipped so both sides face the same way.
pub fn close_half_hull(half: &[[V3; 3]], deck: f64) -> Vec<[V3; 3]> {
    let below = clip_below(half, deck);
    let mut out = below.clone();
    for t in &below {
        let m = |p: V3| [p[0], -p[1], p[2]];
        out.push([m(t[0]), m(t[2]), m(t[1])]);
    }
    // Lid: the cut outline is the set of points at the deck height; take the half breadth
    // at each x along it and cover the strip between neighbouring stations.
    let mut cut: Vec<(f64, f64)> = below
        .iter()
        .flatten()
        .filter(|p| (p[2] - deck).abs() < 1e-9 * deck.abs().max(1.0) && p[1] >= 0.0)
        .map(|p| (p[0], p[1]))
        .collect();
    cut.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut stations: Vec<(f64, f64)> = Vec::new();
    for (x, y) in cut {
        match stations.last_mut() {
            Some(s) if (x - s.0).abs() < 1e-9 * x.abs().max(1.0) => s.1 = s.1.max(y),
            _ => stations.push((x, y)),
        }
    }
    for w in stations.windows(2) {
        let (a, b) = (w[0], w[1]);
        let (p, q, r, s) = ([a.0, a.1, deck], [b.0, b.1, deck], [b.0, -b.1, deck], [a.0, -a.1, deck]);
        out.push([p, r, q]);
        out.push([p, s, r]);
    }
    out
}

/// A closed hull from the surfaces of a half hull (y ≥ 0): each surface triangulated
/// ([`NurbsSurface::triangles`]), turned so that its normals point out of the hull (IGES
/// surfaces come with whatever orientation the CAD system gave them), then cut at `deck`,
/// mirrored and closed with a lid ([`close_half_hull`]). In file units.
pub fn closed_hull(model: &IgesModel, size: f64, min_steps: usize, deck: f64) -> Vec<[V3; 3]> {
    let parts: Vec<Vec<[V3; 3]>> = model.surfaces.iter().map(|s| s.triangles(size, min_steps)).collect();
    let all: Vec<[V3; 3]> = parts.iter().flatten().copied().collect();
    let solid = close_half_hull(&all, deck);
    let index = crate::search::SurfaceIndex::from_triangles(solid, None);
    let lo = all.iter().flatten().fold([f64::INFINITY; 3], |a, p| [0, 1, 2].map(|i| a[i].min(p[i])));
    let hi = all.iter().flatten().fold([f64::NEG_INFINITY; 3], |a, p| [0, 1, 2].map(|i| a[i].max(p[i])));
    let diag = crate::geom::norm(crate::geom::sub(hi, lo));
    let mut oriented = Vec::with_capacity(all.len());
    for part in parts {
        // vote over a spread of triangles below the deck: a point just off the surface along
        // the normal must lie outside the hull
        let below: Vec<&[V3; 3]> = part.iter().filter(|t| t.iter().all(|p| p[2] < deck)).collect();
        let step = (below.len() / 15).max(1);
        let (mut out, mut inn) = (0, 0);
        for t in below.iter().step_by(step) {
            let n = crate::geom::cross(crate::geom::sub(t[1], t[0]), crate::geom::sub(t[2], t[0]));
            let l = crate::geom::norm(n);
            if l == 0.0 {
                continue;
            }
            let c = [0, 1, 2].map(|i| (t[0][i] + t[1][i] + t[2][i]) / 3.0);
            let e = 1e-4 * diag;
            let ahead = [0, 1, 2].map(|i| c[i] + e * n[i] / l);
            let behind = [0, 1, 2].map(|i| c[i] - e * n[i] / l);
            match (index.inside(ahead), index.inside(behind)) {
                (false, true) => out += 1,
                (true, false) => inn += 1,
                _ => {}
            }
        }
        if inn > out {
            oriented.extend(part.into_iter().map(|t| [t[0], t[2], t[1]]));
        } else {
            oriented.extend(part);
        }
    }
    close_half_hull(&oriented, deck)
}

/// The parts of triangles at or below height `z`.
pub fn clip_below(tris: &[[V3; 3]], z: f64) -> Vec<[V3; 3]> {
    let mut out = Vec::new();
    for t in tris {
        let below: Vec<bool> = t.iter().map(|p| p[2] <= z).collect();
        if below.iter().all(|&b| b) {
            out.push(*t);
            continue;
        }
        if !below.iter().any(|&b| b) {
            continue;
        }
        let mut poly: Vec<V3> = Vec::new();
        for k in 0..3 {
            let (p, q) = (t[k], t[(k + 1) % 3]);
            if p[2] <= z {
                poly.push(p);
            }
            if (p[2] <= z) != (q[2] <= z) {
                let s = (z - p[2]) / (q[2] - p[2]);
                let mut x = [0, 1, 2].map(|i| p[i] + s * (q[i] - p[i]));
                x[2] = z;
                poly.push(x);
            }
        }
        for k in 1..poly.len().saturating_sub(1) {
            out.push([poly[0], poly[k], poly[k + 1]]);
        }
    }
    out
}

/// Area of the triangles below height `z` (a wetted surface when z is the waterline).
pub fn area_below(tris: &[[V3; 3]], z: f64) -> f64 {
    clip_below(tris, z)
        .iter()
        .map(|t| 0.5 * crate::geom::norm(crate::geom::cross(crate::geom::sub(t[1], t[0]), crate::geom::sub(t[2], t[0]))))
        .sum()
}

/// Volume enclosed by a closed, consistently oriented triangle surface (divergence theorem;
/// positive when the normals point out).
pub fn enclosed_volume(tris: &[[V3; 3]]) -> f64 {
    tris.iter()
        .map(|t| crate::geom::dot(t[0], crate::geom::cross(t[1], t[2])))
        .sum::<f64>()
        / 6.0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A bilinear patch written as an IGES type 128 entity (degree 1 × 1, 2 × 2 points).
    fn flat_patch() -> String {
        let pd = "128,1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,0.,0.,0.,2.,0.,0.,0.,3.,0.,2.,3.,0.,0.,1.,0.,1.;";
        let mut s = String::new();
        s.push_str(&format!("{:<72}S{:>7}\n", "test", 1));
        s.push_str(&format!("{:<72}G{:>7}\n", "1H,,1H;,,,,,,,,,,,,6,1HM;", 1));
        s.push_str(&format!("{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n", 128, 1, 0, 1, 0, 0, 0, 0, "00000000", 1));
        s.push_str(&format!("{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n", 128, 0, 0, 2, 0, "", "", "", 0, 2));
        for (k, chunk) in pd.as_bytes().chunks(64).enumerate() {
            s.push_str(&format!("{:<64}{:>8}P{:>7}\n", std::str::from_utf8(chunk).unwrap(), 1, k + 1));
        }
        s
    }

    #[test]
    fn reads_and_evaluates_a_bilinear_patch() {
        let m = parse(&flat_patch()).unwrap();
        assert_eq!(m.surfaces.len(), 1);
        assert_eq!(m.metres_per_unit(), Some(1.0));
        let s = &m.surfaces[0];
        let p = s.eval(0.5, 0.5);
        assert!((p[0] - 1.0).abs() < 1e-12 && (p[1] - 1.5).abs() < 1e-12 && p[2].abs() < 1e-12, "{p:?}");
        let area: f64 = s
            .triangles(0.25, 2)
            .iter()
            .map(|t| 0.5 * crate::geom::norm(crate::geom::cross(crate::geom::sub(t[1], t[0]), crate::geom::sub(t[2], t[0]))))
            .sum();
        assert!((area - 6.0).abs() < 1e-9, "area {area}");
    }

    #[test]
    fn cubic_basis_is_a_partition_of_unity() {
        let k = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
        for u in [0.0, 0.3, 1.0, 2.5, 3.0] {
            let b = basis(&k, 3, u);
            assert!((b.iter().sum::<f64>() - 1.0).abs() < 1e-12, "u {u}: {b:?}");
        }
    }

    #[test]
    fn closing_a_half_box_gives_its_volume() {
        // half of a 4 × 2 × 2 box (y ≥ 0): bottom, side, two ends; open at y = 0 and the top
        let q = |a: V3, b: V3, c: V3, d: V3| vec![[a, b, c], [a, c, d]];
        let mut half = Vec::new();
        half.extend(q([0., 0., 0.], [0., 1., 0.], [4., 1., 0.], [4., 0., 0.])); // bottom, normal -z
        half.extend(q([0., 1., 0.], [0., 1., 3.], [4., 1., 3.], [4., 1., 0.])); // side, +y
        half.extend(q([0., 0., 0.], [0., 0., 3.], [0., 1., 3.], [0., 1., 0.])); // aft end, -x
        half.extend(q([4., 0., 0.], [4., 1., 0.], [4., 1., 3.], [4., 0., 3.])); // fore end, +x
        let solid = close_half_hull(&half, 2.0);
        let v = enclosed_volume(&solid);
        assert!((v - 16.0).abs() < 1e-9, "volume {v}");
        assert!((area_below(&half, 1.0) - (4.0 + 4.0 + 2.0)).abs() < 1e-9);
    }
}
