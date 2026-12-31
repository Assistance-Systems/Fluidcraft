// SPDX-License-Identifier: AGPL-3.0-or-later
//! Inspect two neighbours without changing the mesh scene's camera or visibility.
use super::{edge_quad, fan, rgb, rgba, Layer, Polygons, V3};
use eframe::egui::{self, Sense, Shape, Vec2};
use fluidcraft::meshview::VolumePair;
use fluidcraft_case::units::point;

pub(super) const COLOURS: [[u8; 3]; 2] = [[219, 105, 22], [36, 143, 193]];

pub(super) struct Inspection {
    name: String,
    pair: VolumePair,
    shapes: Polygons,
    yaw: f32,
    pitch: f32,
    zoom: f32,
    pan: Vec2,
}

impl Inspection {
    pub(super) fn new(layer: &Layer, pair: VolumePair) -> Self {
        Self {
            name: layer.name.clone(),
            shapes: layer.mesh.cell_shapes(&pair.cells),
            pair,
            yaw: -0.6,
            pitch: -0.35,
            zoom: 1.0,
            pan: Vec2::ZERO,
        }
    }

    /// Return true to exit the isolated view.
    pub(super) fn ui(&mut self, ui: &mut egui::Ui) -> bool {
        let pair = self.pair;
        let mut close = false;
        ui.horizontal_wrapped(|ui| {
            close = ui.button("Back to mesh").clicked();
            ui.strong(self.name.as_str());
            ui.label(format!("Face {}  ·  Volume change {:.5e}  ·  {:.2}:1", pair.face, pair.volumes[0] / pair.volumes[1], pair.volumes[1] / pair.volumes[0]));
        });
        for (i, colour) in COLOURS.iter().enumerate() {
            ui.horizontal_wrapped(|ui| {
                let (key, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), Sense::hover());
                ui.painter().rect_filled(key, 2.0, rgb(*colour));
                ui.strong(format!("Cell {}", pair.cells[i]));
                ui.monospace(format!("{:.5e} m³   {}", pair.volumes[i], point(pair.centres[i], "m", |x| format!("{x:.6e}"))));
            });
        }
        ui.weak("Only these two cells are shown. Dots mark their centres. Drag to orbit, scroll to zoom, double-click to fit.");
        let (rect, resp) = ui.allocate_exact_size(ui.available_size().max(egui::vec2(10.0, 10.0)), Sense::click_and_drag());
        let painter = ui.painter_at(rect);
        crate::theme::paint_ground(&painter, rect, ui.visuals());
        crate::viewport::orbit_input(ui, rect, &resp, &mut self.yaw, &mut self.pitch, &mut self.zoom, &mut self.pan, (0.2, 200.0));
        if resp.double_clicked() {
            self.pan = Vec2::ZERO;
            self.zoom = 1.0;
        }
        let (mut lo, mut hi) = ([f32::MAX; 3], [f32::MIN; 3]);
        for p in &self.shapes.verts {
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
        let centre = [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
        let extent = (0..3).map(|a| (hi[a] - lo[a]).powi(2)).sum::<f32>().sqrt();
        if !extent.is_finite() || extent <= 0.0 || !self.shapes.verts.iter().flatten().all(|v| v.is_finite()) {
            painter.text(rect.center(), egui::Align2::CENTER_CENTER, "Cell geometry unavailable", egui::FontId::proportional(14.0), ui.visuals().text_color());
            return close;
        }
        let scale = self.zoom * 0.86 * rect.width().min(rect.height()) / extent;
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        let project = |p: V3| {
            let [x, y, z] = [0, 1, 2].map(|a| p[a] - centre[a]);
            rect.center() + self.pan + Vec2::new(cy * x - sy * y, sp * (sy * x + cy * y) - cp * z) * scale
        };

        // Transparent faces expose even a thin neighbour on the far side. Draw the
        // smaller cell's edges last so they remain visible along the shared face.
        let mut mesh = egui::Mesh::default();
        let mut points = Vec::new();
        for i in [1, 0] {
            for face in self.shapes.polys.iter().filter(|p| p.cell == pair.cells[i]) {
                points.clear();
                points.extend(self.shapes.points(face).iter().map(|&p| project(p)));
                fan(&mut mesh, &points, rgba(COLOURS[i], 22));
                for k in 0..points.len() {
                    edge_quad(&mut mesh, points[k], points[(k + 1) % points.len()], 0.85, rgb(COLOURS[i]));
                }
            }
        }
        painter.add(Shape::mesh(mesh));
        for (i, point) in pair.centres.iter().enumerate() {
            let p = project(point.map(|x| x as f32));
            if p.x.is_finite() && p.y.is_finite() {
                painter.circle_filled(p, 4.5, ui.visuals().text_color());
                painter.circle_filled(p, 3.5, rgb(COLOURS[i]));
            }
        }
        close
    }
}
