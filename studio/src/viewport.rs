//! Interactive 3D preview of the part inside its wind tunnel.
//!
//! Drawn with egui's painter (CPU-side projection, flat shading, depth-sorted triangles),
//! which is enough to check geometry, scale and orientation. Left-drag to orbit, right-drag to pan, scroll to zoom,
//! double-click to reset.

use eframe::egui::{self, Color32, Pos2, Rect, Sense, Shape, Stroke, Vec2};
use fluidcraft::case::ZoneShape;

type V3 = [f32; 3];

/// A boundary picked in the simulation tree, drawn highlighted in the 3D views.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Highlight {
    /// A boundary: the sides of the tunnel it covers (bit `2 · axis + side`: −X 1, +X 2, −Y 4,
    /// +Y 8, −Z 16, +Z 32) and whether it covers surfaces of the part.
    Boundary { faces: u8, part: bool },
    /// The whole tunnel region.
    Domain,
}

impl Highlight {
    #[cfg(test)]
    pub const INLET: Highlight = Highlight::Boundary { faces: 1, part: false };
    #[cfg(test)]
    pub const OUTLET: Highlight = Highlight::Boundary { faces: 2, part: false };
    #[cfg(test)]
    pub const SIDES: Highlight = Highlight::Boundary { faces: 60, part: false };
    #[cfg(test)]
    pub const PART: Highlight = Highlight::Boundary { faces: 0, part: true };

    /// The highlight of a boundary on these surfaces (the region's sides "domain/x-", …, and
    /// part surfaces "Part/surface"); none when it covers none.
    pub fn of_surfaces(surfaces: &[String]) -> Option<Highlight> {
        let (mut faces, mut part) = (0u8, false);
        for s in surfaces {
            match fluidcraft_case::setup::DOMAIN_SURFACES.iter().position(|d| d == s) {
                Some(i) => faces |= 1 << i,
                None => part = true,
            }
        }
        (faces != 0 || part).then_some(Highlight::Boundary { faces, part })
    }

    /// The sides of the tunnel it picks, as (axis, side).
    pub fn sides(self) -> Vec<(usize, usize)> {
        match self {
            Highlight::Boundary { faces, .. } => (0..6).filter(|i| (faces >> i) & 1 == 1).map(|i| (i / 2, i % 2)).collect(),
            Highlight::Domain => vec![],
        }
    }

    /// Whether it picks the part.
    pub fn part(self) -> bool {
        matches!(self, Highlight::Boundary { part: true, .. })
    }

    /// Does a mesh legend entry (cell or patch kind) belong to this boundary? Sides go by the
    /// lattice's words for them ("Velocity inlet", "Tunnel sides"), a block mesh's patch names
    /// ("xmin") and an automated mesh's ("domain/x-").
    pub fn matches_kind(self, name: &str) -> bool {
        const SIDES: [[&str; 2]; 6] = [["xmin", "domain/x-"], ["xmax", "domain/x+"], ["ymin", "domain/y-"], ["ymax", "domain/y+"], ["zmin", "domain/z-"], ["zmax", "domain/z+"]];
        let Highlight::Boundary { faces, part } = self else { return false };
        let n = name.to_lowercase();
        let first = n.split_whitespace().next().unwrap_or("");
        let side = (0..6).any(|i| (faces >> i) & 1 == 1 && SIDES[i].contains(&first));
        let words = (faces & 1 != 0 && n.contains("inlet"))
            || (faces & 2 != 0 && n.contains("outlet"))
            || (faces & 60 == 60 && (n.contains("side") || ["top", "bottom", "front", "back", "symmetry", "farfield"].contains(&first)));
        side || words || (part && (n.contains("part") || n.contains("body") || n.ends_with("(wall)")))
    }
}

/// Highlight colour for picked faces (the CAD-style pink/magenta).
pub const PICK: [u8; 3] = [236, 64, 196];

/// Colour of a mesh setting's see-through preview (the wake refinement, a refinement zone): a
/// calm teal.
pub const PREVIEW: [u8; 3] = [40, 170, 160];

/// Shapes drawn see-through over the part in the geometry scene, in the part's units, so a mesh
/// setting shows where it acts: its faces translucent, its edges drawn.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Preview {
    pub tris: Vec<[[f64; 3]; 3]>,
    pub lines: Vec<[[f64; 3]; 2]>,
}

impl Preview {
    /// A stack of boxes along `axis` (each `(min, max)`), as one shape: the sides of each box,
    /// the near end of the first and the far end of the last, and every edge.
    pub fn stack(boxes: &[([f64; 3], [f64; 3])], axis: usize) -> Preview {
        let mut p = Preview::default();
        for (k, (lo, hi)) in boxes.iter().enumerate() {
            let corner = |i: usize| [0, 1, 2].map(|a| if (i >> a) & 1 == 0 { lo[a] } else { hi[a] });
            for i in 0..8usize {
                for b in [1usize, 2, 4] {
                    if i & b == 0 {
                        p.lines.push([corner(i), corner(i | b)]);
                    }
                }
            }
            for a in 0..3 {
                for side in 0..2usize {
                    // the ends along the stack only where it starts and ends
                    if a == axis && !((side == 0 && k == 0) || (side == 1 && k + 1 == boxes.len())) {
                        continue;
                    }
                    let (u, v) = (1 << ((a + 1) % 3), 1 << ((a + 2) % 3));
                    let base = side << a;
                    let q = [corner(base), corner(base | u), corner(base | u | v), corner(base | v)];
                    p.tris.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
                }
            }
        }
        p
    }

    /// A refinement zone's shape: a box, also a turned one, with its twelve edges, a sphere with its three circles
    /// about X, Y and Z, a cylinder with its two end circles and four lines along its side, each
    /// with see-through faces.
    pub fn shape(shape: &ZoneShape) -> Preview {
        use std::f64::consts::TAU;
        const N: usize = 48;
        let mut p = Preview::default();
        // a circle of radius `r` about `c`, in the plane of unit vectors `u` and `v`
        let ring = |c: [f64; 3], u: [f64; 3], v: [f64; 3], r: f64| -> Vec<[f64; 3]> {
            (0..=N).map(|k| (TAU * k as f64 / N as f64).sin_cos()).map(|(s, co)| [0, 1, 2].map(|a| c[a] + r * (co * u[a] + s * v[a]))).collect()
        };
        let edges = |p: &mut Preview, pts: &[[f64; 3]]| p.lines.extend(pts.windows(2).map(|w| [w[0], w[1]]));
        match *shape {
            ZoneShape::Box { min, max } => return Preview::stack(&[(min, max)], 0),
            ZoneShape::TurnedBox { centre, size, turn } => {
                let half = size.map(|s| 0.5 * s);
                p = Preview::stack(&[(half.map(|h| -h), half)], 0);
                let place = |v: &mut [f64; 3]| {
                    let d = fluidcraft_case::setup::turned_by(*v, turn);
                    *v = [0, 1, 2].map(|a| centre[a] + d[a]);
                };
                p.tris.iter_mut().flatten().for_each(place);
                p.lines.iter_mut().flatten().for_each(place);
            }
            ZoneShape::Sphere { centre, radius } => {
                let (nt, np) = (12, 24);
                let at = |i: usize, j: usize| {
                    let (st, ct) = (std::f64::consts::PI * i as f64 / nt as f64).sin_cos();
                    let (sp, cp) = (TAU * j as f64 / np as f64).sin_cos();
                    [centre[0] + radius * st * cp, centre[1] + radius * st * sp, centre[2] + radius * ct]
                };
                for i in 0..nt {
                    for j in 0..np {
                        let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
                        // no flat triangles at the poles
                        if i + 1 < nt {
                            p.tris.push([a, b, c]);
                        }
                        if i > 0 {
                            p.tris.push([a, c, d]);
                        }
                    }
                }
                let e = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                for (u, v) in [(1, 2), (0, 2), (0, 1)] {
                    edges(&mut p, &ring(centre, e[u], e[v], radius));
                }
            }
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let a = fluidcraft_case::setup::unit(axis).unwrap_or([1.0, 0.0, 0.0]);
                // two directions across the axis
                let w = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let cross = |x: [f64; 3], y: [f64; 3]| [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
                let u = fluidcraft_case::setup::unit(cross(a, w)).unwrap_or([0.0, 1.0, 0.0]);
                let v = cross(a, u);
                let end = |s: f64| [0, 1, 2].map(|k| centre[k] + s * 0.5 * length * a[k]);
                let (e0, e1) = (end(-1.0), end(1.0));
                let (r0, r1) = (ring(e0, u, v, radius), ring(e1, u, v, radius));
                for k in 0..N {
                    p.tris.extend([[r0[k], r1[k], r1[k + 1]], [r0[k], r1[k + 1], r0[k + 1]], [e0, r0[k + 1], r0[k]], [e1, r1[k], r1[k + 1]]]);
                }
                edges(&mut p, &r0);
                edges(&mut p, &r1);
                p.lines.extend((0..4).map(|q| [r0[q * N / 4], r1[q * N / 4]]));
            }
        }
        p
    }

    /// The same shapes with every point divided by `k` (metres to the part's units).
    pub fn scaled(mut self, k: f64) -> Preview {
        let f = |p: &mut [f64; 3]| *p = p.map(|v| v / k);
        self.tris.iter_mut().flatten().for_each(f);
        self.lines.iter_mut().flatten().for_each(f);
        self
    }
}

pub struct Viewport {
    tris: Vec<[V3; 3]>,
    normals: Vec<V3>,
    /// The surface of each triangle (an index into the part's surfaces).
    surface: Vec<u32>,
    /// Bounds in STL units.
    lo: V3,
    hi: V3,
    yaw: f32,
    pitch: f32,
    zoom: f32,
    /// Screen offset of the view centre (right-drag), in points.
    pan: Vec2,
}

/// The mouse in a 3D view, in the style picked in Tools > Options ([`crate::mouse`]): by default
/// left-drag orbits, right- or middle-drag pans, the wheel zooms about the cursor. `pan` is the
/// screen offset of the view centre. These views have no roll.
#[allow(clippy::too_many_arguments)]
pub fn orbit_input(ui: &egui::Ui, rect: Rect, resp: &egui::Response, yaw: &mut f32, pitch: &mut f32, zoom: &mut f32, pan: &mut Vec2, zoom_range: (f32, f32)) {
    crate::mouse::input(ui, rect, resp, yaw, pitch, None, zoom, pan, zoom_range);
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: V3) -> V3 {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt().max(1e-30);
    [a[0] / l, a[1] / l, a[2] / l]
}

const MAX_TRIS: usize = 300_000;

impl Viewport {
    /// The part's triangles and the surface of each (`surface` empty: all one surface).
    pub fn new(tris: &[[[f64; 3]; 3]], surface: &[u32]) -> Viewport {
        // very large meshes are decimated for display only; the solver always gets every triangle
        let stride = tris.len().div_ceil(MAX_TRIS).max(1);
        let surface: Vec<u32> = (0..tris.len()).step_by(stride).map(|i| surface.get(i).copied().unwrap_or(0)).collect();
        let tris: Vec<[V3; 3]> = tris.iter().step_by(stride).map(|t| t.map(|p| p.map(|v| v as f32))).collect();
        let mut lo = [f32::MAX; 3];
        let mut hi = [f32::MIN; 3];
        for t in &tris {
            for p in t {
                for a in 0..3 {
                    lo[a] = lo[a].min(p[a]);
                    hi[a] = hi[a].max(p[a]);
                }
            }
        }
        let normals = tris.iter().map(|t| norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).collect();
        let mut v = Viewport { tris, normals, surface, lo, hi, yaw: 0.0, pitch: 0.0, zoom: 1.0, pan: Vec2::ZERO };
        v.reset();
        v
    }

    fn reset(&mut self) {
        self.yaw = -0.6;
        self.pitch = -0.35;
        self.zoom = 1.0;
        self.pan = Vec2::ZERO;
    }

    pub fn triangle_count(&self) -> usize {
        self.tris.len()
    }

    /// Draw the part and, when `tunnel` is true, the tunnel outline (same layout as
    /// [`fluidcraft::tunnel::layout`]), with an arrow where the wind comes in when `wind` is.
    /// `highlight` draws those sides of the tunnel in the pick colour, `picked` the surfaces of
    /// the part it says (by surface index; a part highlight picks them all), and `preview`
    /// see-through over the part.
    pub fn ui(&mut self, ui: &mut egui::Ui, (tunnel, wind): (bool, bool), highlight: Option<Highlight>, picked: &[bool], preview: Option<&Preview>) {
        let (rect, resp) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        orbit_input(ui, rect, &resp, &mut self.yaw, &mut self.pitch, &mut self.zoom, &mut self.pan, (0.2, 50.0));
        if resp.double_clicked() {
            self.reset();
        }
        let painter = ui.painter_at(rect);
        crate::theme::paint_ground(&painter, rect, ui.visuals());

        let c = [0, 1, 2].map(|a| 0.5 * (self.lo[a] + self.hi[a]));
        let size = [0, 1, 2].map(|a| self.hi[a] - self.lo[a]);
        let l = size[1].max(size[2]).max(1e-30);
        // the frame must hold the tunnel when it is shown, else just the part
        let extent = if tunnel { size[0] + 7.0 * l } else { size.iter().cloned().fold(0.0, f32::max) };
        let scale = self.zoom * 0.8 * rect.width().min(rect.height() * 1.6) / extent.max(1e-30);
        let (sy, cy, sp, cp) = (self.yaw.sin(), self.yaw.cos(), self.pitch.sin(), self.pitch.cos());
        // CAD convention on screen: z up. Returns screen position and depth (larger = nearer).
        let centre = if tunnel { [c[0] + 1.5 * l, c[1], c[2]] } else { c };
        let project = |p: V3| -> (Pos2, f32) {
            let q = sub(p, centre);
            let x1 = cy * q[0] - sy * q[1];
            let y1 = sy * q[0] + cy * q[1];
            let z2 = cp * q[2] - sp * y1;
            let d = sp * q[2] + cp * y1;
            (rect.center() + self.pan + Vec2::new(x1, -z2) * scale, -d)
        };
        // direction the camera looks along (the depth axis of `project`)
        let view = [cp * sy, cp * cy, sp];

        let pick = Color32::from_rgb(PICK[0], PICK[1], PICK[2]);
        // translucent highlighted tunnel faces, cut into tiles so they depth-sort with the part
        let mut faces: Vec<[V3; 3]> = vec![];
        if tunnel {
            let lo = [self.lo[0] - 2.0 * l, c[1] - 0.5 * size[1] - 1.5 * l, c[2] - 0.5 * size[2] - 1.5 * l];
            let hi = [self.hi[0] + 5.0 * l, c[1] + 0.5 * size[1] + 1.5 * l, c[2] + 0.5 * size[2] + 1.5 * l];
            let corner = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
            let weak = Stroke::new(1.0, ui.visuals().weak_text_color());
            // box faces as (axis, side); the picked ones are filled and their edges drawn bold
            let sides = highlight.map_or(vec![], |h| h.sides());
            let bold = |i: usize, j: usize| {
                // an edge is on a face when both corners share that face's coordinate
                highlight == Some(Highlight::Domain) || sides.iter().any(|&(a, s)| (i >> a) & 1 == s && (j >> a) & 1 == s)
            };
            for i in 0..8usize {
                for b in [1usize, 2, 4] {
                    if i & b == 0 {
                        let st = if bold(i, i | b) { Stroke::new(2.5, pick) } else { weak };
                        painter.line_segment([project(corner(i)).0, project(corner(i | b)).0], st);
                    }
                }
            }
            const TILES: usize = 8;
            for &(a, side) in &sides {
                let (u, v) = ((a + 1) % 3, (a + 2) % 3);
                let at = |fu: f32, fv: f32| {
                    let mut p = [0.0f32; 3];
                    p[a] = if side == 0 { lo[a] } else { hi[a] };
                    p[u] = lo[u] + fu * (hi[u] - lo[u]);
                    p[v] = lo[v] + fv * (hi[v] - lo[v]);
                    p
                };
                let t = 1.0 / TILES as f32;
                for iu in 0..TILES {
                    for iv in 0..TILES {
                        let (u0, v0) = (iu as f32 * t, iv as f32 * t);
                        let (p00, p10, p11, p01) = (at(u0, v0), at(u0 + t, v0), at(u0 + t, v0 + t), at(u0, v0 + t));
                        faces.push([p00, p10, p11]);
                        faces.push([p00, p11, p01]);
                    }
                }
            }
            // inflow arrow
            if wind {
                let a0 = project([lo[0] - 0.8 * l, c[1], c[2]]).0;
                let a1 = project([lo[0] + 0.2 * l, c[1], c[2]]).0;
                painter.arrow(a0, a1 - a0, Stroke::new(2.0, Color32::from_rgb(90, 160, 255)));
            }
        }

        // a preview's faces after the tiles
        let n_tiles = faces.len();
        if let Some(p) = preview {
            faces.extend(p.tris.iter().map(|t| t.map(|q| q.map(|v| v as f32))));
        }
        // part triangles are 0..n, highlighted tunnel tiles follow; painted far to near
        let n_part = self.tris.len();
        let tri = |i: usize| if i < n_part { self.tris[i] } else { faces[i - n_part] };
        let mut order: Vec<(f32, usize)> = (0..n_part + faces.len())
            .map(|i| {
                let t = tri(i);
                ((project(t[0]).1 + project(t[1]).1 + project(t[2]).1) / 3.0, i)
            })
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut mesh = egui::Mesh::default();
        let whole = highlight.is_some_and(|h| h.part());
        let tile = Color32::from_rgba_unmultiplied(PICK[0], PICK[1], PICK[2], 70);
        let see_through = Color32::from_rgba_unmultiplied(PREVIEW[0], PREVIEW[1], PREVIEW[2], 50);
        for (_, i) in order {
            let col = if i < n_part {
                let picked = whole || picked.get(self.surface[i] as usize).copied().unwrap_or(false);
                let base = if picked { PICK.map(|c| c as f32) } else { [150.0f32, 170.0, 190.0] };
                let n = self.normals[i];
                let lit = (n[0] * view[0] + n[1] * view[1] + n[2] * view[2]).abs();
                let k = 0.35 + 0.65 * lit;
                Color32::from_rgb((base[0] * k) as u8, (base[1] * k) as u8, (base[2] * k) as u8)
            } else if i < n_part + n_tiles {
                tile
            } else {
                see_through
            };
            let v0 = mesh.vertices.len() as u32;
            for p in tri(i) {
                mesh.colored_vertex(project(p).0, col);
            }
            mesh.add_triangle(v0, v0 + 1, v0 + 2);
        }
        painter.add(Shape::mesh(mesh));
        if let Some(p) = preview {
            let edge = Stroke::new(1.5, Color32::from_rgb(PREVIEW[0], PREVIEW[1], PREVIEW[2]));
            for l in &p.lines {
                painter.line_segment(l.map(|q| project(q.map(|v| v as f32)).0), edge);
            }
        }

        // axis triad
        let o = rect.left_bottom() + Vec2::new(36.0, -36.0);
        for (a, col, name) in [(0, Color32::from_rgb(230, 80, 80), "X"), (1, Color32::from_rgb(80, 200, 100), "Y"), (2, Color32::from_rgb(90, 140, 255), "Z")] {
            let mut e = [0.0f32; 3];
            e[a] = 1.0;
            let x1 = cy * e[0] - sy * e[1];
            let y1 = sy * e[0] + cy * e[1];
            let z2 = cp * e[2] - sp * y1;
            let tip = o + Vec2::new(x1, -z2) * 26.0;
            painter.line_segment([o, tip], Stroke::new(2.0, col));
            painter.text(tip, egui::Align2::CENTER_CENTER, name, egui::FontId::proportional(12.0), col);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Highlight, Preview};

    #[test]
    fn a_zone_previews_as_its_shape() {
        use fluidcraft::case::ZoneShape;
        let near = |p: [f64; 3], q: [f64; 3], d: f64| (0..3).map(|a| (p[a] - q[a]).powi(2)).sum::<f64>().sqrt() - d;
        // a sphere: three circles and faces, every point on it
        let c = [1.0, 2.0, 3.0];
        let p = Preview::shape(&ZoneShape::Sphere { centre: c, radius: 0.5 });
        assert_eq!(p.lines.len(), 3 * 48);
        assert!(p.tris.len() > 100);
        assert!(p.lines.iter().flatten().chain(p.tris.iter().flatten()).all(|q| near(*q, c, 0.5).abs() < 1e-12));
        // a tilted cylinder: two end circles and four lines along it, its points on its side or ends
        let a = [0.0, 0.6, 0.8];
        let p = Preview::shape(&ZoneShape::Cylinder { centre: c, axis: [0.0, 3.0, 4.0], radius: 0.4, length: 2.0 });
        assert_eq!(p.lines.len(), 2 * 48 + 4);
        for q in p.lines.iter().flatten() {
            let d = [0, 1, 2].map(|k| q[k] - c[k]);
            let along: f64 = (0..3).map(|k| d[k] * a[k]).sum();
            let radial = ((0..3).map(|k| d[k] * d[k]).sum::<f64>() - along * along).max(0.0).sqrt();
            assert!((along.abs() - 1.0).abs() < 1e-9 && (radial - 0.4).abs() < 1e-9, "{q:?}");
        }
        assert_eq!(p.tris.len(), 4 * 48);
        // a box: its edges and faces
        let p = Preview::shape(&ZoneShape::Box { min: [0.0; 3], max: [1.0, 2.0, 3.0] });
        assert_eq!((p.lines.len(), p.tris.len()), (12, 12));
    }

    #[test]
    fn a_stack_of_boxes_previews_as_one_shape() {
        let p = Preview::stack(&[([0.0; 3], [1.0, 1.0, 1.0]), ([1.0, -0.5, -0.5], [2.0, 1.5, 1.5])], 0);
        assert_eq!(p.lines.len(), 24, "twelve edges a box");
        // four sides each, the near end of the first and the far end of the last: no wall between them
        assert_eq!(p.tris.len(), 2 * (4 + 4 + 2));
        let ends: Vec<f64> = p.tris.iter().filter(|t| t.iter().all(|q| q[0] == t[0][0])).map(|t| t[0][0]).collect();
        assert!(ends.iter().all(|x| *x == 0.0 || *x == 2.0) && ends.len() == 4, "{ends:?}");
        let mm = p.scaled(1e-3);
        assert_eq!(mm.lines[0][1], [1000.0, 0.0, 0.0]);
    }

    #[test]
    fn boundary_names_match_mesh_legends() {
        // lattice legend
        assert!(Highlight::INLET.matches_kind("Velocity inlet"));
        assert!(Highlight::OUTLET.matches_kind("Pressure outlet"));
        assert!(Highlight::SIDES.matches_kind("Velocity boundary on a side"));
        assert!(Highlight::PART.matches_kind("Part (solid, measured)"));
        assert!(!Highlight::INLET.matches_kind("Fluid"));
        // block mesh patches
        assert!(Highlight::INLET.matches_kind("xmin (patch)"));
        assert!(Highlight::OUTLET.matches_kind("xmax (patch)"));
        assert!(Highlight::SIDES.matches_kind("zmax (patch)"));
        assert!(Highlight::PART.matches_kind("body (wall)"));
        assert!(!Highlight::SIDES.matches_kind("xmin (patch)"));
        // one side of the tunnel, split off the others: only its own patch
        let top = Highlight::of_surfaces(&["domain/z+".into()]).unwrap();
        assert!(top.matches_kind("zmax (patch)") && top.matches_kind("domain/z+ (patch)"));
        assert!(!top.matches_kind("zmin (patch)") && !top.matches_kind("Tunnel sides"));
        assert_eq!(top.sides(), [(2, 1)]);
        assert_eq!(Highlight::of_surfaces(&["domain/x-".into()]), Some(Highlight::INLET));
        assert_eq!(Highlight::of_surfaces(&["Part/surface".into(), "domain/x+".into()]), Some(Highlight::Boundary { faces: 2, part: true }));
        assert_eq!(Highlight::of_surfaces(&[]), None);
    }
}
