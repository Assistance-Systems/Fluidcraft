// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-REP-04 (computation): hull pressure panels (Trykkpaneler).
//!
//! Panels are boxes in the hull's geometry coordinates, independent of the mesh, so the same
//! panels can be compared between grids and between FluidCraft and other codes. Each time step
//! the solver hands over its wall faces (centre, area, pressure); a face belongs to the panel
//! that contains its centre, and the panel pressure is the area-weighted mean. Per panel the
//! history gives the peak, its time and the 10–90 % rise time before the peak.

use crate::math::{v3, Vec3};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Panel {
    pub name: String,
    /// Box corners in geometry coordinates [m].
    pub min: Vec3,
    pub max: Vec3,
}

impl Panel {
    pub fn contains(&self, p: Vec3) -> bool {
        p.x >= self.min.x && p.x < self.max.x && p.y >= self.min.y && p.y < self.max.y && p.z >= self.min.z && p.z < self.max.z
    }
}

/// A regular grid of panels over the hull's bounding box: `nx` along the length, `nz` in
/// height, split into port (y ≥ 0) and starboard when `split_sides`. Names like `P03-02`
/// (side, station from aft, row from the keel).
pub fn panel_grid(bbox_min: Vec3, bbox_max: Vec3, nx: usize, nz: usize, split_sides: bool) -> Vec<Panel> {
    let eps = 1e-9 * (bbox_max - bbox_min).norm().max(1.0);
    let (lo, hi) = (bbox_min - v3(eps, eps, eps), bbox_max + v3(eps, eps, eps));
    let mut out = vec![];
    let sides: Vec<(&str, f64, f64)> = if split_sides { vec![("S", lo.y, 0.0), ("P", 0.0, hi.y)] } else { vec![("H", lo.y, hi.y)] };
    for (tag, y0, y1) in sides {
        for i in 0..nx {
            for k in 0..nz {
                let x0 = lo.x + (hi.x - lo.x) * i as f64 / nx as f64;
                let x1 = lo.x + (hi.x - lo.x) * (i + 1) as f64 / nx as f64;
                let z0 = lo.z + (hi.z - lo.z) * k as f64 / nz as f64;
                let z1 = lo.z + (hi.z - lo.z) * (k + 1) as f64 / nz as f64;
                out.push(Panel { name: format!("{tag}{:02}-{:02}", i + 1, k + 1), min: v3(x0, y0, z0), max: v3(x1, y1, z1) });
            }
        }
    }
    out
}

/// One wall face at one time: centre in geometry coordinates, area, pressure [Pa].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FaceSample {
    pub center: Vec3,
    pub area: f64,
    pub pressure: f64,
}

/// Per-panel results.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PanelSummary {
    pub name: String,
    /// Peak area-averaged pressure [Pa].
    pub peak: f64,
    pub t_peak: f64,
    /// 10–90 % rise time before the peak [s] (None when the rise starts before the record).
    pub rise_time: Option<f64>,
    /// Wetted face area that fell in the panel at the peak [m²].
    pub area_at_peak: f64,
}

/// Time histories of all panels.
#[derive(Clone, Debug, Default)]
pub struct PanelHistory {
    pub panels: Vec<Panel>,
    pub times: Vec<f64>,
    /// pressures[step][panel]; NaN when no face fell in the panel.
    pub pressures: Vec<Vec<f64>>,
    pub areas: Vec<Vec<f64>>,
}

impl PanelHistory {
    pub fn new(panels: Vec<Panel>) -> PanelHistory {
        PanelHistory { panels, ..Default::default() }
    }

    /// Add one time step. Faces outside every panel are ignored; a face on a shared boundary
    /// goes to the first panel (half-open boxes, so normally exactly one).
    pub fn push(&mut self, t: f64, faces: &[FaceSample]) {
        let n = self.panels.len();
        let (mut pa, mut a) = (vec![0.0; n], vec![0.0; n]);
        for f in faces {
            if let Some(j) = self.panels.iter().position(|p| p.contains(f.center)) {
                pa[j] += f.pressure * f.area;
                a[j] += f.area;
            }
        }
        self.times.push(t);
        self.pressures.push((0..n).map(|j| if a[j] > 0.0 { pa[j] / a[j] } else { f64::NAN }).collect());
        self.areas.push(a);
    }

    pub fn summary(&self) -> Vec<PanelSummary> {
        (0..self.panels.len())
            .map(|j| {
                let p: Vec<f64> = self.pressures.iter().map(|r| r[j]).collect();
                let (ip, peak) = p.iter().copied().enumerate().filter(|(_, v)| v.is_finite()).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap_or((0, f64::NAN));
                let cross = |level: f64| -> Option<f64> {
                    // last upward crossing of `level` before the peak, linearly interpolated
                    (1..=ip).rev().find_map(|i| {
                        let (a, b) = (p[i - 1], p[i]);
                        (a.is_finite() && b.is_finite() && a < level && b >= level).then(|| self.times[i - 1] + (level - a) / (b - a) * (self.times[i] - self.times[i - 1]))
                    })
                };
                let rise = match (cross(0.1 * peak), cross(0.9 * peak)) {
                    (Some(a), Some(b)) if peak > 0.0 => Some(b - a),
                    _ => None,
                };
                PanelSummary {
                    name: self.panels[j].name.clone(),
                    peak,
                    t_peak: self.times.get(ip).copied().unwrap_or(f64::NAN),
                    rise_time: rise,
                    area_at_peak: self.areas.get(ip).map_or(0.0, |r| r[j]),
                }
            })
            .collect()
    }

    /// CSV: time and one column per panel [Pa].
    pub fn to_csv(&self) -> String {
        let mut s = String::from("# area-averaged hull panel pressure [Pa]; empty = no wall face in the panel\nt");
        for p in &self.panels {
            s += &format!(",{}", p.name);
        }
        s.push('\n');
        for (t, row) in self.times.iter().zip(&self.pressures) {
            s += &t.to_string();
            for v in row {
                if v.is_finite() {
                    s += &format!(",{v}");
                } else {
                    s.push(',');
                }
            }
            s.push('\n');
        }
        s
    }

    /// CSV with one line per panel: peak, time of peak, rise time, box.
    pub fn summary_csv(&self) -> String {
        let mut s = String::from("panel,peak_pa,t_peak_s,rise_time_s,xmin,xmax,ymin,ymax,zmin,zmax\n");
        for (p, r) in self.panels.iter().zip(self.summary()) {
            s += &format!(
                "{},{},{},{},{},{},{},{},{},{}\n",
                r.name,
                r.peak,
                r.t_peak,
                r.rise_time.map_or(String::new(), |v| v.to_string()),
                p.min.x,
                p.max.x,
                p.min.y,
                p.max.y,
                p.min.z,
                p.max.z
            );
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_covers_box_once() {
        let g = panel_grid(v3(-4.0, -1.0, 0.0), v3(4.0, 1.0, 2.0), 8, 2, true);
        assert_eq!(g.len(), 32);
        for p in [v3(-4.0, -1.0, 0.0), v3(3.99, 0.99, 1.99), v3(0.0, 0.0, 1.0), v3(4.0, 1.0, 2.0)] {
            assert_eq!(g.iter().filter(|q| q.contains(p)).count(), 1, "{p:?}");
        }
    }

    #[test]
    fn area_average_peak_and_rise_time() {
        let panels = vec![Panel { name: "A".into(), min: v3(0.0, -1.0, -1.0), max: v3(1.0, 1.0, 1.0) }];
        let mut h = PanelHistory::new(panels);
        // two faces of different area; pressure ramps linearly 0 → 100 kPa over 1 ms, then drops
        for i in 0..=30 {
            let t = i as f64 * 1e-4;
            let p = if t <= 1e-3 + 1e-12 { 1e8 * t } else { 1e5 * (1.0 - (t - 1e-3) / 2e-3) };
            let faces = [
                FaceSample { center: v3(0.2, 0.0, 0.0), area: 1.0, pressure: p },
                FaceSample { center: v3(0.7, 0.0, 0.0), area: 3.0, pressure: p * 0.5 },
                FaceSample { center: v3(5.0, 0.0, 0.0), area: 9.0, pressure: 1e9 },
            ];
            h.push(t, &faces);
        }
        let s = &h.summary()[0];
        // area-weighted mean of p and p/2 with areas 1 and 3 = 0.625 p
        assert!((s.peak - 0.625e5).abs() < 1e-6, "{}", s.peak);
        assert!((s.t_peak - 1e-3).abs() < 1e-12);
        assert!((s.rise_time.unwrap() - 0.8e-3).abs() < 1e-9, "{:?}", s.rise_time);
        assert!(h.to_csv().lines().count() == 33 && h.summary_csv().contains("A,62500"));
    }
}
