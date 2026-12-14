// SPDX-License-Identifier: AGPL-3.0-or-later
//! Colour maps, colour bands and colour-bar ticks.

use fluidcraft_case::scene::Colormap;

/// Control points (position, r, g, b) of each map, colours 0..255.
fn stops(map: &Colormap) -> &'static [(f32, [u8; 3])] {
    match map {
        // STAR-CCM+'s "blue-red": blue, cyan, green, yellow, red
        Colormap::BlueRed => &[(0.0, [0, 0, 255]), (0.25, [0, 255, 255]), (0.5, [0, 255, 0]), (0.75, [255, 255, 0]), (1.0, [255, 0, 0])],
        // Moreland's diverging cool-warm
        Colormap::CoolWarm => &[(0.0, [59, 76, 192]), (0.25, [141, 176, 254]), (0.5, [221, 221, 221]), (0.75, [244, 154, 123]), (1.0, [180, 4, 38])],
        Colormap::Viridis => &[
            (0.0, [68, 1, 84]),
            (0.1, [72, 36, 117]),
            (0.2, [65, 68, 135]),
            (0.3, [53, 95, 141]),
            (0.4, [42, 120, 142]),
            (0.5, [33, 145, 140]),
            (0.6, [34, 168, 132]),
            (0.7, [68, 191, 112]),
            (0.8, [122, 209, 81]),
            (0.9, [189, 223, 38]),
            (1.0, [253, 231, 37]),
        ],
        Colormap::Plasma => &[
            (0.0, [13, 8, 135]),
            (0.1, [65, 4, 157]),
            (0.2, [106, 0, 168]),
            (0.3, [143, 13, 164]),
            (0.4, [177, 42, 144]),
            (0.5, [204, 71, 120]),
            (0.6, [225, 100, 98]),
            (0.7, [242, 132, 75]),
            (0.8, [252, 166, 54]),
            (0.9, [252, 206, 37]),
            (1.0, [240, 249, 33]),
        ],
        Colormap::Grayscale => &[(0.0, [20, 20, 20]), (1.0, [240, 240, 240])],
        // a custom map is read from its own colours (see `custom_stops`)
        Colormap::Custom(_) => &[(0.0, [20, 20, 20]), (1.0, [240, 240, 240])],
    }
}

/// The colours of a custom map as control points, in order of place, with the ends held to 0 and 1.
fn custom_stops(points: &[fluidcraft_case::scene::ColorStop]) -> Vec<(f32, [u8; 3])> {
    let mut v: Vec<(f32, [u8; 3])> = points.iter().filter(|p| p.at.is_finite()).map(|p| (p.at.clamp(0.0, 1.0), p.rgb.map(|c| (c.clamp(0.0, 1.0) * 255.0).round() as u8))).collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    match v.len() {
        0 => return vec![(0.0, [20, 20, 20]), (1.0, [240, 240, 240])],
        1 => v.push((1.0, v[0].1)),
        _ => {}
    }
    if v[0].0 > 0.0 {
        v.insert(0, (0.0, v[0].1));
    }
    if v[v.len() - 1].0 < 1.0 {
        v.push((1.0, v[v.len() - 1].1));
    }
    v
}

/// Colour of position `t` (0..1, clamped) on `map`. NaN gives the "no value" grey.
pub fn rgb(map: &Colormap, t: f32) -> [u8; 3] {
    if t.is_nan() {
        return NO_VALUE;
    }
    match map {
        Colormap::Custom(points) => at(&custom_stops(points), t),
        _ => at(stops(map), t),
    }
}

/// Colour of position `t` along control points.
fn at(s: &[(f32, [u8; 3])], t: f32) -> [u8; 3] {
    let t = t.clamp(0.0, 1.0);
    let i = s.iter().position(|(p, _)| *p >= t).unwrap_or(s.len() - 1).max(1);
    let (p0, c0) = s[i - 1];
    let (p1, c1) = s[i];
    let f = if p1 > p0 { (t - p0) / (p1 - p0) } else { 0.0 };
    [0, 1, 2].map(|k| (c0[k] as f32 + f * (c1[k] as f32 - c0[k] as f32)).round() as u8)
}

/// Grey for vertices without a value.
pub const NO_VALUE: [u8; 3] = [128, 128, 128];

/// The map as `n` RGBA texels, for a 1D lookup texture.
pub fn lut(map: &Colormap, n: usize) -> Vec<[u8; 4]> {
    let custom = if let Colormap::Custom(p) = map { Some(custom_stops(p)) } else { None };
    (0..n)
        .map(|i| {
            let t = i as f32 / (n.max(2) - 1) as f32;
            let c = match &custom {
                Some(s) => at(s, t),
                None => rgb(map, t),
            };
            [c[0], c[1], c[2], 255]
        })
        .collect()
}

/// Snap a scale position to the middle of its band when the scale has `levels` bands (0 = smooth).
pub fn banded(t: f32, levels: u32) -> f32 {
    if levels == 0 || t.is_nan() {
        return t;
    }
    let n = levels as f32;
    (((t * n).floor().min(n - 1.0) + 0.5) / n).clamp(0.0, 1.0)
}

/// Round numbers for a colour bar from `min` to `max`, about `target` of them. A log scale gets
/// powers of ten (and 2 and 5 times them when there are few decades).
pub fn ticks(min: f64, max: f64, target: usize, log: bool) -> Vec<f64> {
    if !(min.is_finite() && max.is_finite()) || max < min {
        return vec![];
    }
    if max == min {
        return vec![min];
    }
    if log && min > 0.0 {
        let (a, b) = (min.log10().floor() as i32, max.log10().ceil() as i32);
        let few = (b - a) <= 2;
        let mut v = vec![];
        for e in a..=b {
            for m in if few { &[1.0, 2.0, 5.0][..] } else { &[1.0][..] } {
                let x = m * 10f64.powi(e);
                if x >= min * (1.0 - 1e-9) && x <= max * (1.0 + 1e-9) {
                    v.push(x);
                }
            }
        }
        return v;
    }
    let mut step = nice_step((max - min) / target.max(2).saturating_sub(1) as f64);
    // a short bar asks for few ticks, and a step that rounds up past the range can leave one or
    // none (only 0 on a bar from -47 to 31): go to finer steps until there are two
    for _ in 0..64 {
        let v = multiples(min, max, step);
        if v.len() >= 2 {
            return v;
        }
        step = finer(step);
    }
    vec![min, max]
}

/// Whole multiples of `step` from `min` to `max`, rounded to the step's decimals: no "-0" and no
/// 0.6000000000000001.
fn multiples(min: f64, max: f64, step: f64) -> Vec<f64> {
    let decimals = (-step.log10().floor()).max(0.0) as i32;
    let f = 10f64.powi(decimals);
    let (a, b) = ((min / step - 1e-9).ceil() as i64, (max / step + 1e-9).floor() as i64);
    (a..=b).map(|k| (k as f64 * step * f).round() / f + 0.0).collect()
}

/// The next nice step below `step`: 10 → 5 → 2 → 1 → 0.5 …
fn finer(step: f64) -> f64 {
    let p = 10f64.powf(step.log10().floor());
    let m = (step / p).round();
    p * if m >= 5.0 {
        2.0
    } else if m >= 2.0 {
        1.0
    } else {
        0.5
    }
}

/// 1, 2 or 5 times a power of ten, the nearest to `raw` (Heckbert's nice numbers).
pub fn nice_step(raw: f64) -> f64 {
    if raw <= 0.0 || !raw.is_finite() {
        return 1.0;
    }
    let p = 10f64.powf(raw.log10().floor());
    let m = raw / p;
    p * if m < 1.5 {
        1.0
    } else if m < 3.0 {
        2.0
    } else if m < 7.0 {
        5.0
    } else {
        10.0
    }
}

/// A tick label: plain decimals for everyday sizes, scientific otherwise.
/// `v` as a colour bar writes it: in the scale's number format, or plainly ([`label`]) for Auto.
pub fn label_in(format: &fluidcraft_case::scene::NumberFormat, v: f64) -> String {
    format.write(v).unwrap_or_else(|| label(v))
}

pub fn label(v: f64) -> String {
    let a = v.abs();
    if v == 0.0 {
        "0".into()
    } else if (1e-3..1e5).contains(&a) {
        let s = format!("{v:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        format!("{v:.2e}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_hit_their_ends_and_middles() {
        assert_eq!(rgb(&Colormap::BlueRed, 0.0), [0, 0, 255]);
        assert_eq!(rgb(&Colormap::BlueRed, 1.0), [255, 0, 0]);
        assert_eq!(rgb(&Colormap::BlueRed, 0.5), [0, 255, 0]);
        assert_eq!(rgb(&Colormap::Viridis, 1.0), [253, 231, 37]);
        assert_eq!(rgb(&Colormap::CoolWarm, f32::NAN), NO_VALUE);
        assert_eq!(lut(&Colormap::Grayscale, 256).len(), 256);
    }

    #[test]
    fn bands_and_ticks() {
        assert_eq!(banded(0.05, 10), 0.05);
        assert_eq!(banded(0.99, 10), 0.95);
        assert_eq!(banded(1.0, 4), 0.875);
        assert_eq!(ticks(0.0, 1.0, 6, false), vec![0.0, 0.2, 0.4, 0.6, 0.8, 1.0]);
        assert_eq!(ticks(-3.3, 7.1, 6, false), vec![-2.0, 0.0, 2.0, 4.0, 6.0]);
        assert_eq!(ticks(1.0, 1000.0, 6, true), vec![1.0, 10.0, 100.0, 1000.0]);
        // a short bar still gets two numbers at least
        assert_eq!(ticks(-47.0, 31.0, 2, false), vec![-40.0, -20.0, 0.0, 20.0]);
        assert_eq!(ticks(0.02, 0.9, 2, false), vec![0.2, 0.4, 0.6, 0.8]);
        assert!(ticks(101325.1, 101325.3, 2, false).len() >= 2);
        assert_eq!(label(0.25), "0.25");
        assert_eq!(label(12345678.0), "1.23e7");
    }
}
