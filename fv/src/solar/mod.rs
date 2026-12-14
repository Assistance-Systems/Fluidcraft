// SPDX-License-Identifier: AGPL-3.0-or-later
//! The solar load of a finite-volume run ([`fluidcraft_case::solar`] has the sun, the sky and
//! their sources): the sunshine every no-slip wall face takes, with the shadows of the model's
//! own walls, and the heat it gives the fluid next to it.
//!
//! On each wall face, on the side the fluid is on (and for glazing on its outer side too):
//!
//! * the **direct sun** E_bn (n·s) where a ray from the face towards the sun leaves the model
//!   (an opaque wall in the way casts a shadow; glazing lets its transmissivity through),
//! * the **sky's diffuse light**, isotropic, E_dh (1 + n·u)/2 times the share of the face's
//!   view of the sky that is open (rays spread with the cosine law over the half of the face's
//!   hemisphere above the horizon: those that leave the model, through glazing at its
//!   transmissivity),
//! * the **ground's reflection** ρ_g E_th (1 − n·u)/2 times the share of its view below the
//!   horizon that reaches the ground: rays that leave the model, or end on a wall facing up
//!   that sees the sky straight up (the model's own ground).
//!
//! A face with nothing in its way gets the isotropic sky's values exactly (a flat roof:
//! α (E_bn cos θ + E_dh)). Light reflected between the walls is left out.
//!
//! The wall absorbs the share α of it, its solar absorptivity; the heat goes into the energy
//! equation of the cell next to the face, q A / (ρ c_p V) in kelvin per second. Walls with a
//! fixed temperature take what they absorb themselves (their temperature is held), so it shows
//! in the flux and does not warm the fluid. Glazing's absorbed share (on both its sides) warms
//! the fluid next to it. The outer side of an opaque wall is outside the model: the sun it takes
//! there is not counted.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

pub mod rays;

use crate::simple::Simple;
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, ThermalBc};
use fluidcraft_case::solar::{SolarLoad, SolarState, SunPosition};
use fluidcraft_case::solver::{ReportQuantity, SolverError};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::{PatchKind, V3};
use rayon::prelude::*;

/// The sunshine a wall face absorbs, W/m² (wall faces, and the cells next to the walls for
/// scenes).
pub const FLUX: &str = "Solar heat flux";
/// 1 where the direct sun reaches a wall face, 0 in the shade.
pub const SUNLIT: &str = "Sunlit";
/// The sunshine a surface absorbs in all, W (reports).
pub const FLOW: &str = "Solar heat flow";

/// Rays from each side of a face for the share of the sky and the ground it sees.
pub const SKY_RAYS: usize = 64;
/// The sun moves this far (degrees) before its shadows are traced again.
const RETRACE_DEG: f64 = 0.1;

/// A wall face that takes the sun.
#[derive(Clone, Debug)]
struct Wall {
    /// Mesh face.
    face: usize,
    /// Mesh patch.
    patch: usize,
    alpha: f64,
    tau: f64,
    /// It gives what it absorbs to the fluid (not a wall with a fixed temperature).
    heats: bool,
}

/// The solar load of a run.
#[derive(Clone, Debug)]
pub struct SolarRun {
    pub load: SolarLoad,
    /// Up in the model.
    pub up: V3,
    walls: Vec<Wall>,
    tracer: rays::Tracer,
    /// The open share of each face's view of the sky and of the ground: [the fluid's side, the
    /// outer side (glazing only)].
    sky: Vec<[f64; 2]>,
    ground: Vec<[f64; 2]>,
    /// The direct sun's share on each face, (n·s) times what gets past the walls in the way.
    direct: Vec<[f64; 2]>,
    /// Where the sun is now and how strong it shines.
    pub state: SolarState,
    /// The sunshine each wall face absorbs, W/m².
    pub flux: Vec<f64>,
    /// Whether the direct sun reaches each wall face.
    pub sunlit: Vec<bool>,
    /// Heat into each cell, K/s.
    heat: Vec<f64>,
    temperature: Option<usize>,
    /// ρ c_p of the fluid, J/(m³·K), with the energy equation on.
    rho_cp: Option<f64>,
    /// The boundary of each mesh patch, by name ("" for none).
    boundary_of: Vec<String>,
}

/// What the walls take, by boundary.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Totals {
    /// All the walls absorb, W.
    pub absorbed: f64,
    /// The part of it that warms the fluid, W.
    pub to_fluid: f64,
    /// Wall area in all and in the direct sun, m².
    pub area: f64,
    pub sunlit_area: f64,
    /// By boundary: name, absorbed W, area m², sunlit area m², loudest first.
    pub boundaries: Vec<(String, f64, f64, f64)>,
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError {
        node: Some(NodePath(node.into())),
        hint: Some(hint.into()),
        ..SolverError::new(message)
    }
}

impl SolarRun {
    /// The physics' solar load on the walls of `flow` (None without one). `boundaries` are
    /// (mesh patch, case boundary); `rho_cp` is ρ c_p of the fluid, J/(m³·K), when the energy
    /// equation is on.
    pub fn build(
        flow: &Simple,
        phys: &Continuum,
        boundaries: &[(String, Boundary)],
        rho_cp: Option<f64>,
        pnode: &str,
    ) -> Result<Option<SolarRun>, SolverError> {
        let Some(load) = phys.solar.clone() else {
            return Ok(None);
        };
        let node = format!("{pnode}/solar");
        let up = load.up_for(phys).value;
        let state = load
            .state(up, 0.0)
            .map_err(|e| err(e, &node, "fix the solar load (solar.set)"))?;
        let m = &flow.m;
        let patches = m.mesh.patches();
        let two_d = patches
            .iter()
            .any(|p| p.kind == PatchKind::Empty && !p.faces().is_empty());
        let mut walls = vec![];
        let mut boundary_of = vec![String::new(); patches.len()];
        for (k, p) in patches.iter().enumerate() {
            let Some((_, b)) = boundaries.iter().find(|(name, _)| *name == p.name) else {
                continue;
            };
            boundary_of[k] = b.name.clone();
            if !matches!(b.kind, BoundaryKind::Wall { slip: false }) || p.kind == PatchKind::Empty {
                continue;
            }
            let s = b.solar.unwrap_or_default();
            let heats = !matches!(b.thermal, Some(ThermalBc::Temperature { .. }));
            for f in p.faces() {
                walls.push(Wall {
                    face: f,
                    patch: k,
                    alpha: s.absorptivity,
                    tau: s.transmissivity,
                    heats,
                });
            }
        }
        let faces: Vec<usize> = walls.iter().map(|w| w.face).collect();
        let tau: Vec<f64> = walls.iter().map(|w| w.tau).collect();
        let tracer = rays::Tracer::new(&m.mesh, &faces, &tau, two_d);
        let n = walls.len();
        let mut run = SolarRun {
            load,
            up,
            walls,
            tracer,
            sky: vec![[1.0; 2]; n],
            ground: vec![[1.0; 2]; n],
            direct: vec![[0.0; 2]; n],
            state,
            flux: vec![0.0; n],
            sunlit: vec![false; n],
            heat: vec![0.0; m.n_cells()],
            temperature: flow.scalar_index("T"),
            rho_cp: rho_cp.filter(|_| flow.scalar_index("T").is_some()),
            boundary_of,
        };
        if run.load.shading {
            run.views(flow);
        }
        run.trace_direct(flow);
        run.update(flow);
        Ok(Some(run))
    }

    /// The unit normal of wall `i` into the fluid, its centre and its area.
    fn geometry(&self, flow: &Simple, i: usize) -> (V3, V3, f64) {
        let f = self.walls[i].face;
        let sf = flow.m.mesh.face_areas()[f];
        let a = norm(sf).max(1e-300);
        (
            [-sf[0] / a, -sf[1] / a, -sf[2] / a],
            flow.m.mesh.face_centres()[f],
            a,
        )
    }

    /// The sides of wall `i` that take light: the fluid's, and the outer one of glazing.
    fn sides(&self, i: usize) -> usize {
        if self.walls[i].tau > 0.0 {
            2
        } else {
            1
        }
    }

    /// A point just off wall `i` on the side with normal `n`.
    fn start(&self, c: V3, n: V3, area: f64) -> V3 {
        let d = 1e-6 * area.sqrt();
        [c[0] + d * n[0], c[1] + d * n[1], c[2] + d * n[2]]
    }

    /// The open share of every face's view of the sky and of the ground.
    fn views(&mut self, flow: &Simple) {
        let up = self.up;
        let n = self.walls.len();
        // the model's own ground: walls facing up that see the sky straight up
        let ground_like: Vec<bool> = (0..n)
            .into_par_iter()
            .map(|i| {
                let (nin, c, a) = self.geometry(flow, i);
                dot(nin, up) > 0.5
                    && self
                        .tracer
                        .follow(self.start(c, nin, a), up, i as u32)
                        .stopped_by
                        .is_none()
            })
            .collect();
        let views: Vec<([f64; 2], [f64; 2])> = (0..n)
            .into_par_iter()
            .map(|i| {
                let (nin, c, a) = self.geometry(flow, i);
                let (mut sky, mut ground) = ([1.0; 2], [1.0; 2]);
                for side in 0..self.sides(i) {
                    let ns = if side == 0 { nin } else { nin.map(|v| -v) };
                    let o = self.start(c, ns, a);
                    let (mut s_open, mut s_all, mut g_open, mut g_all) = (0.0, 0usize, 0.0, 0usize);
                    for d in rays::cosine_directions(ns, SKY_RAYS) {
                        let p = self.tracer.follow(o, d, i as u32);
                        if dot(d, up) > 0.0 {
                            s_all += 1;
                            if p.stopped_by.is_none() {
                                s_open += p.through;
                            }
                        } else {
                            g_all += 1;
                            match p.stopped_by {
                                None => g_open += p.through,
                                Some(j) if ground_like[j as usize] => g_open += p.through,
                                Some(_) => {}
                            }
                        }
                    }
                    if s_all > 0 {
                        sky[side] = s_open / s_all as f64;
                    }
                    if g_all > 0 {
                        ground[side] = g_open / g_all as f64;
                    }
                }
                (sky, ground)
            })
            .collect();
        for (i, (s, g)) in views.into_iter().enumerate() {
            self.sky[i] = s;
            self.ground[i] = g;
        }
    }

    /// The direct sun's share on every face for the sun where it is now.
    fn trace_direct(&mut self, flow: &Simple) {
        let s = self.state.towards;
        let lit = self.state.direct_normal > 0.0;
        let direct: Vec<[f64; 2]> = (0..self.walls.len())
            .into_par_iter()
            .map(|i| {
                let (nin, c, a) = self.geometry(flow, i);
                let mut out = [0.0; 2];
                for (side, v) in out.iter_mut().enumerate().take(self.sides(i)) {
                    let ns = if side == 0 { nin } else { nin.map(|x| -x) };
                    let cos = dot(ns, s);
                    if !lit || cos <= 1e-12 {
                        continue;
                    }
                    let through = if self.load.shading {
                        let p = self.tracer.follow(self.start(c, ns, a), s, i as u32);
                        if p.stopped_by.is_some() {
                            0.0
                        } else {
                            p.through
                        }
                    } else {
                        1.0
                    };
                    *v = cos * through;
                }
                out
            })
            .collect();
        self.direct = direct;
    }

    /// The flux on every face and the heat into the cells, from the views, the direct shares
    /// and the sunshine now.
    fn update(&mut self, flow: &Simple) {
        let st = &self.state;
        let (b, d) = (st.direct_normal, st.diffuse_horizontal);
        let on_ground = b * st.elevation.to_radians().sin().max(0.0) + d;
        let rho_g = self.load.ground_reflectance;
        let m = &flow.m;
        let own = m.mesh.owner();
        let vol = m.mesh.cell_volumes();
        self.heat.iter_mut().for_each(|h| *h = 0.0);
        for i in 0..self.walls.len() {
            let (nin, _, a) = self.geometry(flow, i);
            let mut e = 0.0;
            for side in 0..self.sides(i) {
                let ns = if side == 0 { nin } else { nin.map(|x| -x) };
                let tilt = dot(ns, self.up);
                e += b * self.direct[i][side]
                    + d * 0.5 * (1.0 + tilt) * self.sky[i][side]
                    + rho_g * on_ground * 0.5 * (1.0 - tilt) * self.ground[i][side];
            }
            let w = &self.walls[i];
            let q = w.alpha * e;
            self.flux[i] = q;
            self.sunlit[i] = self.direct[i][0] > 0.0 || (w.tau > 0.0 && self.direct[i][1] > 0.0);
            if w.heats {
                self.heat[own[w.face]] += q * a;
            }
        }
        if let Some(rho_cp) = self.rho_cp {
            for (h, v) in self.heat.iter_mut().zip(vol) {
                *h /= rho_cp * v;
            }
        }
    }

    /// Move the sun on to `seconds` of run time (a transient run whose sun follows the run's
    /// time): its shadows are traced again once it has moved by a tenth of a degree.
    pub fn at_time(&mut self, flow: &Simple, seconds: f64) {
        if !self.load.follow_run_time || matches!(self.load.sun, SunPosition::Direction { .. }) {
            return;
        }
        let Ok(next) = self.load.state(self.up, seconds) else {
            return;
        };
        let moved = dot(next.towards, self.state.towards)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        let rise_or_set = (next.direct_normal > 0.0) != (self.state.direct_normal > 0.0);
        self.state = next;
        if moved > RETRACE_DEG || rise_or_set {
            self.trace_direct(flow);
        }
        self.update(flow);
    }

    /// Put the heat into the temperature equation's source: on top of the source that is there
    /// already (`on_top`: a fire's, set again before each outer iteration), or as the whole
    /// source.
    pub fn add_heat(&self, flow: &mut Simple, on_top: bool) {
        let (Some(t), Some(_)) = (self.temperature, self.rho_cp) else {
            return;
        };
        let src = &mut flow.scalars[t].cell_source;
        match (on_top, src.as_mut()) {
            (true, Some(v)) => v.iter_mut().zip(&self.heat).for_each(|(a, h)| *a += h),
            _ => *src = Some(self.heat.clone()),
        }
    }

    /// Whether the run heats the fluid (the energy equation is on).
    pub fn heats(&self) -> bool {
        self.rho_cp.is_some()
    }

    /// Add the fields: the absorbed flux and the sunlit flag on the wall faces, and for scenes
    /// that colour walls by the cells next to them, in those cells (area-weighted; NaN
    /// elsewhere).
    pub fn fields(
        &self,
        flow: &Simple,
        cells: &mut Vec<(FieldInfo, Vec<f64>)>,
        faces: &mut Vec<(FieldInfo, Vec<f64>)>,
    ) {
        if self.walls.is_empty() {
            return;
        }
        let info = |name: &str, unit: &str| FieldInfo {
            name: name.into(),
            unit: unit.into(),
            components: 1,
        };
        let m = &flow.m;
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let n = m.n_cells();
        let own = m.mesh.owner();
        let (mut on_faces, mut lit_faces) = (vec![f64::NAN; nb], vec![f64::NAN; nb]);
        let (mut sum, mut lit, mut area) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for (i, w) in self.walls.iter().enumerate() {
            let (_, _, a) = self.geometry(flow, i);
            let l = if self.sunlit[i] { 1.0 } else { 0.0 };
            on_faces[w.face - ni] = self.flux[i];
            lit_faces[w.face - ni] = l;
            let c = own[w.face];
            sum[c] += self.flux[i] * a;
            lit[c] += l * a;
            area[c] += a;
        }
        let mean = |s: &[f64]| {
            s.iter()
                .zip(&area)
                .map(|(s, a)| if *a > 0.0 { s / a } else { f64::NAN })
                .collect::<Vec<f64>>()
        };
        cells.push((info(FLUX, "W/m²"), mean(&sum)));
        cells.push((info(SUNLIT, ""), mean(&lit)));
        faces.push((info(FLUX, "W/m²"), on_faces));
        faces.push((info(SUNLIT, ""), lit_faces));
    }

    /// What the walls absorb in all and by boundary.
    pub fn totals(&self, flow: &Simple) -> Totals {
        let mut t = Totals::default();
        for (i, w) in self.walls.iter().enumerate() {
            let (_, _, a) = self.geometry(flow, i);
            let q = self.flux[i] * a;
            let lit = if self.sunlit[i] { a } else { 0.0 };
            t.absorbed += q;
            t.area += a;
            t.sunlit_area += lit;
            if w.heats {
                t.to_fluid += q;
            }
            let name = match self.boundary_of[w.patch].as_str() {
                "" => flow.m.mesh.patches()[w.patch].name.clone(),
                b => b.to_string(),
            };
            match t.boundaries.iter_mut().find(|b| b.0 == name) {
                Some(b) => {
                    b.1 += q;
                    b.2 += a;
                    b.3 += lit;
                }
                None => t.boundaries.push((name, q, a, lit)),
            }
        }
        t.boundaries.sort_by(|a, b| b.1.total_cmp(&a.1));
        t
    }

    /// Lines for the run notes: where the sun is and how strong, what the walls absorb.
    pub fn report(&self, flow: &Simple) -> Vec<String> {
        let st = &self.state;
        let watts = |w: f64| {
            if w.abs() >= 1e4 {
                format!("{:.1} kW", w / 1e3)
            } else {
                format!("{w:.0} W")
            }
        };
        let when = st
            .when
            .as_ref()
            .map(|w| format!(" on {w}"))
            .unwrap_or_default();
        let mut lines = vec![format!(
            "Solar load: the sun {:.1}° above the horizon, azimuth {:.1}° (from north towards east){when}; direct normal {:.0} W/m², diffuse horizontal {:.0} W/m² ({}).",
            st.elevation, st.azimuth, st.direct_normal, st.diffuse_horizontal, st.source
        )];
        if st.elevation <= 0.0 {
            lines.push(
                "Solar load: the sun is below the horizon, so no direct sun reaches the walls."
                    .into(),
            );
        }
        let t = self.totals(flow);
        if t.area <= 0.0 {
            lines.push("Solar load: the region has no no-slip walls to take the sun.".into());
            return lines;
        }
        let warm = if !self.heats() {
            "; the energy equation is off, so it warms nothing".to_string()
        } else if (t.absorbed - t.to_fluid).abs() > 1e-9 * t.absorbed.abs().max(1.0) {
            format!(
                "; {} of it warms the fluid (walls with a fixed temperature keep the rest)",
                watts(t.to_fluid)
            )
        } else {
            "; all of it warms the fluid next to the walls".into()
        };
        lines.push(format!(
            "Solar load: the walls absorb {} in all{warm}. {:.1} m² of {:.1} m² of wall is in the direct sun{}.",
            watts(t.absorbed),
            t.sunlit_area,
            t.area,
            if self.load.shading { "" } else { " (shadows off)" }
        ));
        let by: Vec<String> = t
            .boundaries
            .iter()
            .take(6)
            .map(|(name, q, a, lit)| {
                format!(
                    "{name} {} ({:.0} W/m², {:.0} % sunlit)",
                    watts(*q),
                    q / a.max(1e-300),
                    100.0 * lit / a.max(1e-300)
                )
            })
            .collect();
        lines.push(format!("Solar load by wall: {}.", by.join(", ")));
        lines
    }

    /// Whether a report is about the solar load: the average absorbed flux (W/m²), what a
    /// surface absorbs in all (W) or its sunlit share of area, over a boundary or mesh surface.
    pub fn answers(q: &ReportQuantity) -> bool {
        matches!(q, ReportQuantity::SurfaceAverage { field, .. } if field == FLUX || field == FLOW || field == SUNLIT)
    }

    /// The value and unit of a report [`SolarRun::answers`].
    pub fn sample(&self, flow: &Simple, q: &ReportQuantity) -> Option<(f64, String)> {
        let ReportQuantity::SurfaceAverage { field, surface, .. } = q else {
            return None;
        };
        let patches = flow.m.mesh.patches();
        let (mut sum, mut lit, mut area) = (0.0, 0.0, 0.0);
        let mut found = false;
        for (i, w) in self.walls.iter().enumerate() {
            if patches[w.patch].name != *surface && self.boundary_of[w.patch] != *surface {
                continue;
            }
            found = true;
            let (_, _, a) = self.geometry(flow, i);
            sum += self.flux[i] * a;
            lit += if self.sunlit[i] { a } else { 0.0 };
            area += a;
        }
        if !found {
            return None;
        }
        Some(match field.as_str() {
            FLOW => (sum, "W".into()),
            SUNLIT => (lit / area.max(1e-300), String::new()),
            _ => (sum / area.max(1e-300), "W/m²".into()),
        })
    }

    /// The wall faces with their absorbed flux (W/m²) and whether they are sunlit, by mesh face.
    pub fn faces(&self) -> impl Iterator<Item = (usize, f64, bool)> + '_ {
        self.walls
            .iter()
            .enumerate()
            .map(|(i, w)| (w.face, self.flux[i], self.sunlit[i]))
    }

    /// The heat put into each cell, K/s (zero without the energy equation).
    pub fn heat(&self) -> &[f64] {
        &self.heat
    }
}
