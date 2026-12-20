// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cell counts for one mesh and metric, independent of the current section and visibility mask.

use super::{Metric, Scale, Shade};
use crate::preflight::WARN;
use eframe::egui::{self, Rect, Sense};

const BINS: usize = 20;

/// Cache only counts and bin edges. Painting costs the same for a million cells as for a block.
pub(super) struct Distribution {
    scale: Option<Scale>,
    edges: Vec<f64>,
    counts: Vec<usize>,
    failed: Vec<usize>,
    skipped: usize,
}

impl Distribution {
    pub(super) fn new(metric: Metric, shade: &Shade) -> Self {
        let scale = Scale::of(metric, std::iter::once(shade));
        let mut edges = Vec::new();
        if let Some(s) = scale {
            edges.push(s.lo);
            if s.lo < s.hi {
                for i in 1..BINS {
                    let t = i as f64 / BINS as f64;
                    edges.push(if s.log {
                        ((1.0 - t) * s.lo.ln() + t * s.hi.ln()).exp()
                    } else {
                        (1.0 - t) * s.lo + t * s.hi
                    });
                }
            }
            edges.push(s.hi);
        }
        let mut counts = vec![0; edges.len().saturating_sub(1)];
        let mut failed = vec![0; counts.len()];
        let mut skipped = 0;
        for &x in &shade.values {
            if !x.is_finite() {
                skipped += 1;
                continue;
            }
            // Split on interior edges only. The final bin includes the maximum.
            let i = edges[1..counts.len()].partition_point(|&edge| edge <= x);
            counts[i] += 1;
            failed[i] += usize::from(metric.fails(x));
        }
        Self { scale, edges, counts, failed, skipped }
    }

    pub(super) fn ui(&self, ui: &mut egui::Ui) {
        let Some(s) = self.scale else {
            ui.weak(format!("No finite values ({} excluded)", self.skipped));
            return;
        };
        let m = s.metric;
        let total = self.counts.iter().sum::<usize>();
        let failures = self.failed.iter().sum::<usize>();
        let width = (ui.available_width() * 0.37).clamp(100.0, 280.0);
        ui.horizontal_wrapped(|ui| {
            ui.weak(m.text(s.lo));
            if self.counts.len() > 1 {
                let (r, response) = ui.allocate_exact_size(egui::vec2(width, 34.0), Sense::hover());
                let peak = self.counts.iter().max().copied().unwrap_or(1) as f32;
                let dx = r.width() / self.counts.len() as f32;
                for (i, &n) in self.counts.iter().enumerate() {
                    if n == 0 {
                        continue;
                    }
                    let x = r.left() + i as f32 * dx;
                    let h = (r.height() * n as f32 / peak).max(1.0);
                    let bar = Rect::from_min_size(egui::pos2(x, r.bottom() - h), egui::vec2(dx - 1.0, h));
                    let colour = if self.failed[i] > 0 { WARN } else { ui.visuals().selection.bg_fill };
                    ui.painter().rect_filled(bar, 0.0, colour);
                }
                if let Some(p) = response.hover_pos() {
                    let i = (((p.x - r.left()) / dx) as usize).min(self.counts.len() - 1);
                    let end = if i + 1 == self.counts.len() { ']' } else { ')' };
                    response.on_hover_text(format!(
                        "[{}, {}{end}\n{} cells, {} failing\nHighlighted bars contain failures.",
                        m.text(self.edges[i]), m.text(self.edges[i + 1]), self.counts[i], self.failed[i]
                    ));
                }
                ui.weak(m.text(s.hi));
                if s.log {
                    ui.weak("log scale");
                }
            } else {
                ui.weak("uniform");
            }
            ui.label(format!("{failures} of {total} cells fail ({})", m.bad_when()));
            if self.skipped != 0 {
                ui.colored_label(WARN, format!("{} non-finite excluded", self.skipped));
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quality_bins_count_endpoints_and_exact_failures() {
        let shade = Shade::new(vec![0.0, 0.01, 0.011, 0.5, 1.0, f64::NAN, f64::INFINITY]);
        let d = Distribution::new(Metric::VolumeChange, &shade);
        assert_eq!(d.counts.iter().sum::<usize>(), 5);
        assert_eq!((d.counts[0], d.failed[0], d.skipped), (3, 2, 2));
        assert_eq!((d.counts[BINS / 2], d.counts[BINS - 1]), (1, 1));
    }

    #[test]
    fn log_uniform_and_missing_ranges() {
        let values = |v| Distribution::new(Metric::CellVolume, &Shade::new(v));
        let d = values(vec![1e-6, 1e-2]);
        assert!(d.scale.unwrap().log);
        assert!((d.edges[BINS / 2] - 1e-4).abs() < 1e-12);
        assert_eq!(values(vec![1.0, 1.0 + 1e-12]).counts, [2]);
        let missing = values(vec![f64::NAN]);
        assert!(missing.scale.is_none() && missing.counts.is_empty() && missing.skipped == 1);
        assert!(values(vec![]).counts.is_empty());
    }
}
