// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotors as actuator lines ([`fluidcraft_case::blades::ActuatorLine`]): each blade is a line of
//! points from the hub to the tip that turns with the rotor every time step; at each point the
//! blade section takes its lift and drag in the flow the CFD gives there, and a Gaussian spreads
//! the point's force over the cells around it (the actuator line model of Sørensen & Shen 2002;
//! STAR-CCM+ and Fluent do not offer it as such, the research codes call it "ALM"). The
//! section's force, the tip and hub losses and the polars are those of
//! [`fluidcraft_case::blades`]; the report and the spanwise table those of the blade-element
//! disk ([`crate::blade_element`]).
//!
//! # The lines
//!
//! Blade b (0 to B − 1) points along e_r(ψ_b) = cos ψ_b e₁ + sin ψ_b e₂ in the rotor plane,
//!
//! ```text
//! ψ_b = s (ψ₀ + Ω t + 2π b / B)
//! ```
//!
//! with s the sense the rotor turns (+1 right-handed about the axis **a**, anticlockwise seen
//! from behind), ψ₀ the starting azimuth, e₁ the plane's upward direction (the vertical z
//! projected on the plane; x when the axis lies within about 6° of the vertical) and e₂ = a ×
//! e₁. t is the time at the end of the step being solved for, so the rotor's angle follows from
//! the simulation time alone: a run restarted from a checkpoint (which stores the time) goes on
//! with its blades where they were; only the averaging over the current revolution starts again.
//!
//! Each line holds N points at the middles of N equal stretches from the hub to the tip: N as
//! given, or one per cell along the blade (cells the size of the rotor's own: the cube root of
//! the mean volume of the zone's cells), at least [`LEAST_POINTS`].
//!
//! # The force at a point
//!
//! The velocity at a point is that of the nearest cell centre carried to the point with the
//! cell's least-squares gradient (a linear reconstruction). It holds the induction of the
//! rotor and its wake (Sørensen & Shen 2002), so no induction factors are needed; with a
//! Gaussian force the line's own bound vortex induces nothing at its centre. With it the
//! section takes its lift and drag (the inflow angle from the axial velocity and Ω r less the
//! flow's velocity along the blade's motion), and the point's force is the section's force per
//! unit span times its stretch, F = f Δr (Troldborg 2008, eqs. 2.2–2.5).
//!
//! # Spreading the force
//!
//! A point's force reaches the cells around it through the Gaussian of Sørensen & Shen (2002),
//! η(d) = exp(−(d/ε)²) / (ε³ π^{3/2}), normalised on the mesh:
//!
//! ```text
//! f_c = F exp(−(d_c/ε)²) / Σ_k exp(−(d_k/ε)²) V_k
//! ```
//!
//! so the cells' forces add up to the point's force exactly, on stretched meshes and next to
//! walls (where part of the Gaussian would fall outside the fluid) as well (tested). Cells
//! farther than [`REACH`] ε take none (the Gaussian is below 5·10⁻⁶ of its peak there). ε
//! defaults to twice the cell size at the rotor (Troldborg 2008: 1.5 cells left the loading
//! oscillating); Martínez-Tossas, Churchfield & Meneveau (2017) find the best ε about 0.14 to
//! 0.25 of the chord, which few meshes can resolve (it needs cells several times smaller), so the
//! width is in practice set by the mesh and the loads near the tip come out somewhat high.
//!
//! # Report
//!
//! Thrust, torque, power and the coefficients (J, KT, KQ, η₀ for a propeller; λ, C_T, C_P for a
//! turbine) at the latest time step and averaged over the last full revolution (to within a
//! time step), and at the end of the run the loading along the blades averaged over the blades
//! and that revolution. The lines show in scenes as the field "Actuator line force".
//!
//! # Time step
//!
//! Left to FluidCraft, a run's time step is the one in which the blade tips move one cell
//! (Troldborg 2008, §3.3: the tip should not move more than one grid spacing per step), or the
//! scale-resolving model's when that is shorter: the tips move λ times faster than the flow, so
//! a time step from the flow's Courant number would let the lines jump over cells.
//!
//! # Warnings
//!
//! A blade tip that moves more than one cell per time step (Troldborg 2008 kept it within one
//! cell, so the force does not jump over cells), ε below two cells, fewer than
//! [`LEAST_CELLS_ALONG_RADIUS`] cells along the radius, fewer than [`LEAST_POINTS`] points, points
//! with no cell near them (outside the fluid), a steady run (the blades then stand still), and
//! those of the blade-element disk: α beyond the polars, the thin-aerofoil default, Shen's
//! correction without a free-stream speed, a blade table that starts outside the hub.
//!
//! # Limits
//!
//! Rigid, straight blades in the rotor plane (no cone, tilt, yaw, sweep or bending); no tower
//! or nacelle; no dynamic stall; Prandtl's or Shen's tip factor rather than the smearing
//! correction of Meyer Forsting, Pirrung & Ramos-García (2019); the force acts at the end of the
//! step's time and is explicit within each outer iteration.
//!
//! # Sources
//!
//! * Sørensen, J. N. & Shen, W. Z. (2002), Numerical modeling of wind turbine wakes, Journal of
//!   Fluids Engineering 124(2), 393–399.
//! * Troldborg, N. (2008), Actuator line modeling of wind turbine wakes, PhD thesis, Technical
//!   University of Denmark.
//! * Martínez-Tossas, L. A., Churchfield, M. J. & Meneveau, C. (2017), Optimal smoothing length
//!   scale for actuator line models of wind turbine blades based on Gaussian body force
//!   distribution, Wind Energy 20(6), 1083–1096.
//! * Shen, W. Z., Sørensen, J. N. & Mikkelsen, R. (2005), Tip loss correction for
//!   actuator/Navier–Stokes computations, Journal of Solar Energy Engineering 127(2), 209–213.
//! * Meyer Forsting, A. R., Pirrung, G. R. & Ramos-García, N. (2019), A vortex-based tip/smearing
//!   correction for the actuator line, Wind Energy Science 4, 369–383.

use crate::actuator_disk::BuildError;
use crate::blade_element::{blade_warnings, reference_speed, root_warning, rotor_report, span_table, RotorLoads, SpanRow};
use crate::sources::{MomentumSource, SourceContext};
use crate::{FvMesh, V3};
use fluidcraft_case::blades::{ActuatorLine, RotorSize, SectionFlow, Station, WIDTH_CELLS};
use fluidcraft_case::setup::{unit, Region, ZoneShape};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub};
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;

pub use fluidcraft_case::blades::LEAST_POINTS;
/// Cells farther from a point than this many Gaussian widths take none of its force.
pub const REACH: f64 = 3.5;
/// Fewer cells than this along the rotor's radius (30 across its diameter) and the run warns.
pub const LEAST_CELLS_ALONG_RADIUS: f64 = 15.0;
/// The most cubes along each side of the search grid.
const MOST_CUBES: f64 = 100.0;

/// Points sorted into cubes, to find those near a place quickly.
struct Grid {
    lo: V3,
    h: f64,
    n: [usize; 3],
    /// Where each cube's points start in `items` (one more entry than cubes).
    start: Vec<usize>,
    items: Vec<usize>,
}

impl Grid {
    /// `points` sorted into cubes of side at least `h` (at most [`MOST_CUBES`] along a side).
    fn new(points: &[V3], h: f64) -> Grid {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in points {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        if points.is_empty() {
            (lo, hi) = ([0.0; 3], [0.0; 3]);
        }
        let h = (0..3).map(|i| (hi[i] - lo[i]) / MOST_CUBES).fold(h, f64::max).max(1e-300);
        let n: [usize; 3] = std::array::from_fn(|i| ((hi[i] - lo[i]) / h).floor() as usize + 1);
        let mut g = Grid { lo, h, n, start: vec![0; n[0] * n[1] * n[2] + 1], items: vec![0; points.len()] };
        for p in points {
            let c = g.cube(*p);
            g.start[c + 1] += 1;
        }
        for k in 1..g.start.len() {
            g.start[k] += g.start[k - 1];
        }
        let mut fill = g.start.clone();
        for (j, p) in points.iter().enumerate() {
            let c = g.cube(*p);
            g.items[fill[c]] = j;
            fill[c] += 1;
        }
        g
    }

    fn cube(&self, p: V3) -> usize {
        let k: [usize; 3] = std::array::from_fn(|i| (((p[i] - self.lo[i]) / self.h).floor().max(0.0) as usize).min(self.n[i] - 1));
        (k[2] * self.n[1] + k[1]) * self.n[0] + k[0]
    }

    /// Call `f` with the points whose cubes come within `reach` of `p` (and maybe a few more).
    fn near(&self, p: V3, reach: f64, mut f: impl FnMut(usize)) {
        let mut lo = [0usize; 3];
        let mut hi = [0usize; 3];
        for i in 0..3 {
            let a = ((p[i] - reach - self.lo[i]) / self.h).floor();
            let b = ((p[i] + reach - self.lo[i]) / self.h).floor();
            if b < 0.0 || a > (self.n[i] - 1) as f64 {
                return;
            }
            lo[i] = a.max(0.0) as usize;
            hi[i] = (b as usize).min(self.n[i] - 1);
        }
        for z in lo[2]..=hi[2] {
            for y in lo[1]..=hi[1] {
                for x in lo[0]..=hi[0] {
                    let c = (z * self.n[1] + y) * self.n[0] + x;
                    for &j in &self.items[self.start[c]..self.start[c + 1]] {
                        f(j);
                    }
                }
            }
        }
    }
}

/// The rotor plane's directions: e₁ (the vertical z projected on the plane, or x when the axis
/// `a` lies within about 6° of the vertical) and e₂ = a × e₁.
pub fn plane(a: V3) -> [V3; 2] {
    let up = sub([0.0, 0.0, 1.0], scale(a, a[2]));
    let e1 = (if norm(up) > 0.1 { unit(up) } else { unit(sub([1.0, 0.0, 0.0], scale(a, a[0]))) }).unwrap_or([0.0, 0.0, 1.0]);
    [e1, cross(a, e1)]
}

/// One time step of the lines: its time and step, the rotor's loads on the fluid and the
/// loading at each point (all blades).
#[derive(Clone, Debug, Default)]
struct Step {
    time: f64,
    dt: f64,
    loads: RotorLoads,
    rows: Vec<SpanRow>,
}

/// A rotor as actuator lines: [`fluidcraft_case::blades::ActuatorLine`] as a
/// [`MomentumSource`].
pub struct LineRotor {
    name: String,
    line: ActuatorLine,
    rho: f64,
    omega: f64,
    sense: f64,
    centre: V3,
    axis: V3,
    plane: [V3; 2],
    radius: f64,
    size: RotorSize,
    speed: Option<f64>,
    /// Each point's radius and stretch (m), and the blade there.
    points: Vec<(f64, f64, Station)>,
    /// Gaussian width ε and the cell size at the rotor, m.
    width: f64,
    cell: f64,
    /// The cells the Gaussians reach, their centres and volumes, sorted into cubes.
    cells: Vec<usize>,
    centres: Vec<V3>,
    vols: Vec<f64>,
    grid: Grid,
    /// How far from a point its nearest cell centre is looked for, m.
    search: f64,
    /// Kinematic force (m/s²) in each of `cells` at the latest evaluation.
    force: Vec<V3>,
    latest: Option<Step>,
    /// The running average over the current revolution (its time in `dt`), and the last full
    /// revolution's.
    running: Step,
    revolution: Option<Step>,
    /// Points with no cell near them, the blade tips' travel per step in cells, and whether the
    /// run is steady, at the latest evaluation.
    lost: usize,
    travel: f64,
    steady: bool,
    built: Vec<String>,
}

impl LineRotor {
    /// The lines of zone `name` (shape `shape`, cells `cells` inside it, settings `line`) on mesh
    /// `m` in fluid of density `rho`; `region` gives the free-stream speed when the blades do not.
    pub fn build(name: &str, shape: &ZoneShape, line: &ActuatorLine, cells: &[usize], m: &FvMesh, region: Option<&Region>, rho: f64) -> Result<LineRotor, BuildError> {
        let fail = |message: &str, hint: &str| BuildError { message: message.into(), hint: hint.into() };
        if let Some(p) = line.problem() {
            return Err(fail(&p, "fix the actuator line's settings"));
        }
        let ZoneShape::Cylinder { centre, axis, radius, .. } = shape else {
            return Err(fail(
                "an actuator line needs a cylinder: its centre is the hub's, its axis points downstream and its radius is the tip's",
                "make the zone's shape a cylinder",
            ));
        };
        let (centre, radius) = (*centre, *radius);
        let Some(a) = unit(*axis) else { return Err(fail("the zone's axis is zero", "give the cylinder an axis direction")) };
        if m.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty) {
            return Err(fail("an actuator line needs a 3-D mesh: its blades turn through the rotor's plane", "mesh the case in 3-D"));
        }
        let hub = line.hub_radius;
        if hub >= radius {
            return Err(fail("the hub is as large as the rotor", "make the hub radius smaller than the zone's radius (the tip's)"));
        }
        let vols = m.mesh.cell_volumes();
        if cells.is_empty() {
            return Err(fail("no cell centre lies in the rotor's cylinder", "refine the mesh at the rotor, or make the cylinder thicker"));
        }
        let cell = (cells.iter().map(|&c| vols[c]).sum::<f64>() / cells.len() as f64).cbrt();
        let width = line.width.unwrap_or(WIDTH_CELLS * cell);
        let n = line.points.map_or_else(|| (((radius - hub) / cell).round() as usize).max(LEAST_POINTS as usize), |n| n as usize);
        let dr = (radius - hub) / n as f64;
        let points = (0..n)
            .map(|k| {
                let r = hub + (k as f64 + 0.5) * dr;
                (r, dr, line.blades.station(r / radius))
            })
            .collect();
        // the cells the Gaussians reach, and those a point may lie in: a slab about the
        // rotor's disk
        let search = (REACH * width).max(2.0 * cell);
        let cc = m.mesh.cell_centres();
        let near: Vec<usize> = (0..m.n_cells())
            .filter(|&c| {
                let d = sub(cc[c], centre);
                let along = dot(d, a);
                along.abs() <= search && norm(sub(d, scale(a, along))) <= radius + search
            })
            .collect();
        let centres: Vec<V3> = near.iter().map(|&c| cc[c]).collect();
        let grid = Grid::new(&centres, search);
        let what = format!("actuator line \"{name}\"");
        let mut built = vec![];
        if width < 0.95 * WIDTH_CELLS * cell {
            built.push(format!(
                "{what}: its Gaussian width ε = {width:.3e} m is {:.1} cells at the rotor, and Troldborg (2008) found the loading oscillating below 2 cells (at 1.5): widen it to at least {:.3e} m, or leave it to FluidCraft",
                width / cell,
                WIDTH_CELLS * cell
            ));
        }
        if radius / cell < LEAST_CELLS_ALONG_RADIUS {
            built.push(format!(
                "{what}: the rotor's radius spans only about {:.0} cells, too few to carry the blades' loading and the tip vortices; refine the mesh around the rotor (a refinement zone) to at least {LEAST_CELLS_ALONG_RADIUS:.0} cells along the radius, 30 across the rotor (Troldborg 2008 resolved the radius with about 30)",
                radius / cell
            ));
        }
        if n < LEAST_POINTS as usize {
            built.push(format!(
                "{what}: each blade has only {n} points, which samples its loading coarsely: use at least {LEAST_POINTS}, or leave it to FluidCraft (one per cell along the blade)"
            ));
        }
        built.extend(root_warning(&what, &line.blades, hub, radius));
        let omega = line.omega();
        let speed = reference_speed(&line.blades, region);
        let size = RotorSize { tip: radius, hub, tsr: speed.map(|u| omega * radius / u) };
        Ok(LineRotor {
            name: name.into(),
            line: line.clone(),
            rho,
            omega,
            sense: line.rotation.sign(),
            centre,
            axis: a,
            plane: plane(a),
            radius,
            size,
            speed,
            points,
            width,
            cell,
            force: vec![[0.0; 3]; near.len()],
            vols: near.iter().map(|&c| vols[c]).collect(),
            cells: near,
            centres,
            grid,
            search,
            latest: None,
            running: Step::default(),
            revolution: None,
            lost: 0,
            travel: 0.0,
            steady: false,
            built,
        })
    }

    /// Where blade `b`'s line points at time `t`: the unit vector along it.
    pub fn blade_direction(&self, b: usize, t: f64) -> V3 {
        let count = self.line.blades.count.max(1) as f64;
        let psi = self.sense * (self.line.azimuth.to_radians() + self.omega * t + 2.0 * PI * b as f64 / count);
        add(scale(self.plane[0], psi.cos()), scale(self.plane[1], psi.sin()))
    }

    /// The rotor's loads on the fluid at the latest time step, and averaged over the last full
    /// revolution.
    pub fn loads(&self) -> (Option<RotorLoads>, Option<RotorLoads>) {
        (self.latest.as_ref().map(|s| s.loads), self.revolution.as_ref().map(|s| s.loads))
    }

    /// The Gaussian width ε and the number of points along each blade.
    pub fn resolution(&self) -> (f64, usize) {
        (self.width, self.points.len())
    }

    /// The cell nearest `x` among those the lines reach (an index into them), and the velocity
    /// at `x` reconstructed from it.
    fn velocity_at(&self, ctx: &SourceContext, x: V3) -> Option<(usize, V3)> {
        let mut best: Option<(usize, f64)> = None;
        self.grid.near(x, self.search, |j| {
            let d = sub(self.centres[j], x);
            let d2 = dot(d, d);
            if best.is_none_or(|b| d2 < b.1) {
                best = Some((j, d2));
            }
        });
        let (j, d2) = best?;
        if d2 > self.search * self.search {
            return None;
        }
        let c = self.cells[j];
        let dx = sub(x, self.centres[j]);
        Some((j, std::array::from_fn(|i| ctx.u[i].cells[c] + dot(crate::grad::least_squares_at(ctx.mesh, &ctx.u[i], c), dx))))
    }

    /// Take the step just finished (`s`) into the running average over the revolution, and
    /// close the revolution when it is complete.
    fn commit(&mut self, s: &Step) {
        let (t, w) = (self.running.dt, self.running.dt + s.dt);
        if s.dt <= 0.0 {
            return;
        }
        let mix = |a: f64, b: f64| (t * a + s.dt * b) / w;
        let r = &mut self.running;
        r.loads = RotorLoads { axial: mix(r.loads.axial, s.loads.axial), torque: mix(r.loads.torque, s.loads.torque) };
        r.rows = if r.rows.len() == s.rows.len() { r.rows.iter().zip(&s.rows).map(|(a, b)| SpanRow::mean([(t, *a), (s.dt, *b)])).collect() } else { s.rows.clone() };
        r.dt = w;
        r.time = s.time;
        if r.dt >= 2.0 * PI / self.omega * (1.0 - 1e-9) {
            self.revolution = Some(std::mem::take(&mut self.running));
        }
    }
}

/// Spread the force `f` (N) at `x` over the cells around it (centres `centres`, volumes `vols`,
/// sorted into `grid`) with a Gaussian of width `width`, normalised on the cells; into
/// `force` as force per unit mass for fluid of density `rho`. With no cell within the
/// Gaussian's reach, cell `nearest` takes it all.
#[allow(clippy::too_many_arguments)]
fn spread(grid: &Grid, centres: &[V3], vols: &[f64], width: f64, x: V3, f: V3, nearest: usize, rho: f64, scratch: &mut Vec<(usize, f64)>, force: &mut [V3]) {
    scratch.clear();
    let cut = REACH * width;
    let mut total = 0.0;
    grid.near(x, cut, |j| {
        let d = sub(centres[j], x);
        let d2 = dot(d, d);
        if d2 <= cut * cut {
            let w = (-d2 / (width * width)).exp();
            if w > 0.0 {
                scratch.push((j, w));
                total += w * vols[j];
            }
        }
    });
    if total <= 0.0 {
        scratch.clear();
        scratch.push((nearest, 1.0));
        total = vols[nearest];
    }
    for &(j, w) in scratch.iter() {
        let k = w / (total * rho);
        force[j] = add(force[j], scale(f, k));
    }
}

impl MomentumSource for LineRotor {
    fn name(&self) -> &str {
        &self.name
    }

    fn prepare(&mut self, ctx: &SourceContext) {
        let (dt, t) = ctx.time.unwrap_or((0.0, 0.0));
        self.steady = ctx.time.is_none();
        // a new time step: the last one's loads go into the revolution's average
        if let Some(s) = self.latest.take() {
            if s.time != t {
                self.commit(&s);
            }
        }
        let a = self.axis;
        let blades = self.line.blades.count as usize;
        // the points' forces from the flow at the start of the outer iteration
        let mut found: Vec<(usize, V3, V3, usize)> = vec![];
        let mut each: Vec<Vec<(f64, SpanRow)>> = vec![Vec::with_capacity(blades); self.points.len()];
        let mut loads = RotorLoads::default();
        let mut lost = 0;
        for b in 0..blades {
            let er = self.blade_direction(b, t);
            let em = scale(cross(a, er), self.sense);
            for (k, &(r, dr, st)) in self.points.iter().enumerate() {
                let x = add(self.centre, scale(er, r));
                let Some((j, u)) = self.velocity_at(ctx, x) else {
                    lost += 1;
                    continue;
                };
                let flow = SectionFlow { r, omega: self.omega, axial: dot(u, a), tangential: dot(u, em), rho: self.rho };
                let l = self.line.blades.load(&st, &flow, &self.size);
                let f = add(scale(a, l.axial * dr), scale(em, l.tangential * dr));
                loads.axial += dot(f, a);
                loads.torque += r * dot(f, em);
                found.push((k, x, f, j));
                each[k].push((
                    1.0,
                    SpanRow { r, dr, axial: l.axial, torque: l.tangential * r, alpha: l.alpha, phi: l.phi.to_degrees(), loss: l.loss, cl: l.cl, cd: l.cd, beyond: l.beyond },
                ));
            }
        }
        // spread over the cells
        self.force.iter_mut().for_each(|f| *f = [0.0; 3]);
        let mut scratch = vec![];
        for &(_, x, f, j) in &found {
            spread(&self.grid, &self.centres, &self.vols, self.width, x, f, j, self.rho, &mut scratch, &mut self.force);
        }
        // the loading at each point: the sum over the blades there
        let rows = each
            .into_iter()
            .zip(&self.points)
            .map(|(v, &(r, dr, _))| {
                let n = v.len() as f64;
                let m = SpanRow::mean(v);
                SpanRow { r, dr, axial: m.axial * n, torque: m.torque * n, ..m }
            })
            .collect();
        self.lost = lost;
        self.travel = self.omega * self.radius * dt / self.cell;
        self.latest = Some(Step { time: t, dt, loads, rows });
    }

    fn add(&self, _ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        for (k, &c) in self.cells.iter().enumerate() {
            su[c] += self.force[k][i];
        }
    }

    fn report(&self, _ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        let kind = self.line.blades.kind;
        let mut v = vec![];
        if let Some(s) = &self.latest {
            v.extend(rotor_report(kind, self.radius, self.omega, self.rho, self.speed, s.loads, ""));
        }
        if let Some(s) = &self.revolution {
            v.extend(rotor_report(kind, self.radius, self.omega, self.rho, self.speed, s.loads, ", revolution average"));
        }
        v
    }

    fn warnings(&self) -> Vec<String> {
        let what = format!("actuator line \"{}\"", self.name);
        let mut v = self.built.clone();
        if self.steady {
            v.push(format!("{what}: the run is steady, so its blades stand at their starting azimuth: make the physics transient"));
        }
        if self.travel > 1.01 {
            v.push(format!(
                "{what}: the blade tips move {:.1} cells per time step, and Troldborg (2008) kept them within one cell per step so the lines do not jump over cells: take a time step of at most {:.3e} s (a cell over the tip speed Ω R)",
                self.travel,
                self.cell / (self.omega * self.radius)
            ));
        }
        if self.lost > 0 {
            v.push(format!(
                "{what}: {} of its points lie where no cell is near (outside the fluid), and their force is left out: make the zone's cylinder fit the rotor inside the fluid",
                self.lost
            ));
        }
        let rows = self.revolution.as_ref().or(self.latest.as_ref()).map(|s| s.rows.as_slice()).unwrap_or(&[]);
        v.extend(blade_warnings(&what, &self.line.blades, self.radius, self.speed, rows));
        v
    }

    fn force_field(&self) -> Option<&'static str> {
        Some("Actuator line force")
    }

    fn max_dt(&self) -> Option<f64> {
        Some(self.cell / (self.omega * self.radius))
    }

    fn table(&self) -> Vec<String> {
        let kind = self.line.blades.kind;
        match (&self.revolution, &self.latest) {
            (Some(s), _) => span_table(&self.name, "all blades, averaged over the last revolution", kind, self.radius, &s.rows),
            (None, Some(s)) => span_table(&self.name, "all blades, at the last time step", kind, self.radius, &s.rows),
            _ => vec![],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Bc, ScalarField};
    use fluidcraft_case::blades::{BladeSection, Blades, Polar, PolarPoint, RotorKind, TipLoss};
    use fluidcraft_case::zones::Rotation;
    use fluidcraft_mesh::block::BlockMesh;

    fn line(blades: u32, rotation: Rotation) -> ActuatorLine {
        let polar =
            Polar { name: "Flat".into(), rows: vec![PolarPoint { alpha: -20.0, cl: -2.0, cd: 0.01 }, PolarPoint { alpha: 20.0, cl: 2.0, cd: 0.01 }], source: String::new() };
        let b = Blades {
            count: blades,
            kind: RotorKind::Turbine,
            sections: vec![BladeSection { r: 0.1, chord: 0.1, twist: 5.0, aerofoil: String::new() }, BladeSection { r: 1.0, chord: 0.05, twist: 0.0, aerofoil: String::new() }],
            polars: vec![polar],
            tip_loss: TipLoss::Prandtl,
            reference_speed: Some(1.0),
            ..Blades::default()
        };
        ActuatorLine { rpm: 60.0, rotation, hub_radius: 0.05, blades: b, points: None, width: None, azimuth: 0.0 }
    }

    fn cube(n: usize) -> FvMesh {
        FvMesh::new(BlockMesh::new([n, n, n], [-1.0; 3], [1.0; 3]).build().unwrap())
    }

    /// The total force of `s` on the fluid (N) and its moment about `centre` (N·m).
    fn totals(s: &LineRotor, m: &FvMesh, rho: f64, centre: V3) -> (V3, V3) {
        let n = m.n_cells();
        let u = [0, 1, 2].map(|_| ScalarField::uniform(m, "u", 0.0, Bc::ZeroGradient));
        let ctx = SourceContext { mesh: m, u: &u, flux: &[], nu: 1e-6, time: None };
        let f: Vec<Vec<f64>> = (0..3)
            .map(|i| {
                let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
                s.add(&ctx, i, &mut su, &mut sp);
                su
            })
            .collect();
        let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
        let (mut total, mut moment) = ([0.0; 3], [0.0; 3]);
        for c in 0..n {
            let fc: V3 = std::array::from_fn(|i| rho * f[i][c] * vol[c]);
            total = add(total, fc);
            moment = add(moment, cross(sub(cc[c], centre), fc));
        }
        (total, moment)
    }

    #[test]
    fn a_points_force_reaches_the_mesh_whole() {
        // a point force spread on a uniform mesh, on a stretched one and next to a wall adds up
        // to the force exactly; on the uniform mesh its centre stays at the point
        let stretched = FvMesh::new(BlockMesh::new([14, 14, 14], [-1.0; 3], [1.0; 3]).grading([4.0, 0.3, 2.0]).build().unwrap());
        for (m, x) in [(cube(14), [0.03, -0.11, 0.07]), (stretched, [0.03, -0.11, 0.07]), (cube(14), [0.98, 0.0, 0.0])] {
            let cc = m.mesh.cell_centres().to_vec();
            let vols = m.mesh.cell_volumes().to_vec();
            let all: Vec<usize> = (0..m.n_cells()).collect();
            let width = 0.3;
            let grid = Grid::new(&cc, REACH * width);
            let mut force = vec![[0.0; 3]; m.n_cells()];
            let f = [3.0, -1.0, 0.5];
            spread(&grid, &cc, &vols, width, x, f, 0, 1.2, &mut vec![], &mut force);
            let mut sum = [0.0; 3];
            let mut first = [0.0; 3];
            for c in all {
                sum = add(sum, scale(force[c], 1.2 * vols[c]));
                first = add(first, scale(cc[c], 1.2 * vols[c] * force[c][0]));
            }
            for i in 0..3 {
                assert!((sum[i] - f[i]).abs() < 1e-12, "{sum:?}");
            }
            if x[0] < 0.5 && m.n_cells() == 14 * 14 * 14 && vols[0] == vols[1] {
                let centre = scale(first, 1.0 / f[0]);
                assert!(norm(sub(centre, x)) < 0.02, "{centre:?}");
            }
        }
    }

    #[test]
    fn the_search_grid_finds_every_point_within_reach() {
        let m = cube(10);
        let cc = m.mesh.cell_centres().to_vec();
        let grid = Grid::new(&cc, 0.25);
        let x = [0.12, -0.33, 0.71];
        let mut seen = vec![];
        grid.near(x, 0.5, |j| seen.push(j));
        for (j, c) in cc.iter().enumerate() {
            if norm(sub(*c, x)) <= 0.5 {
                assert!(seen.contains(&j), "{j}");
            }
        }
        // far outside: nothing
        let mut none = 0;
        grid.near([5.0, 5.0, 5.0], 0.5, |_| none += 1);
        assert_eq!(none, 0);
    }

    #[test]
    fn the_blades_turn_from_their_azimuth_in_their_sense() {
        let m = cube(8);
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.8, length: 0.3 };
        let cells = crate::sources::cells_in(&m, &shape);
        // axis x: e₁ = z, e₂ = x × z = −y; anticlockwise seen from behind is right-handed about x
        let s = LineRotor::build("Rotor", &shape, &line(1, Rotation::Anticlockwise), &cells, &m, None, 1.0).unwrap();
        let close = |a: V3, b: V3| norm(sub(a, b)) < 1e-12;
        assert!(close(s.blade_direction(0, 0.0), [0.0, 0.0, 1.0]));
        // 60 rpm: a quarter turn in a quarter second
        assert!(close(s.blade_direction(0, 0.25), [0.0, -1.0, 0.0]));
        let c = LineRotor::build("Rotor", &shape, &line(3, Rotation::Clockwise), &cells, &m, None, 1.0).unwrap();
        assert!(close(c.blade_direction(0, 0.25), [0.0, 1.0, 0.0]));
        // the blades are spread evenly, the starting azimuth counted the way the rotor turns
        let mut l = line(3, Rotation::Anticlockwise);
        l.azimuth = 90.0;
        let s = LineRotor::build("Rotor", &shape, &l, &cells, &m, None, 1.0).unwrap();
        assert!(close(s.blade_direction(0, 0.0), [0.0, -1.0, 0.0]));
        let b1 = s.blade_direction(1, 0.0);
        assert!((dot(b1, [0.0, -1.0, 0.0]) + 0.5).abs() < 1e-12);
        // a vertical axis takes x as its upward direction
        let p = plane([0.0, 0.0, 1.0]);
        assert!(close(p[0], [1.0, 0.0, 0.0]) && close(p[1], [0.0, 1.0, 0.0]));
    }

    #[test]
    fn a_line_turning_a_revolution_keeps_its_force() {
        // a three-bladed turbine in an even flow along its axis: at every step the cells' forces
        // add up to the points' forces, the thrust stays the same as the blades turn, and after a
        // revolution its average is the steps'
        let m = cube(20);
        let rho = 1.2;
        let shape = ZoneShape::Cylinder { centre: [0.02, -0.03, 0.01], axis: [1.0, 0.0, 0.0], radius: 0.6, length: 0.2 };
        let cells = crate::sources::cells_in(&m, &shape);
        let mut s = LineRotor::build("Rotor", &shape, &line(3, Rotation::Anticlockwise), &cells, &m, None, rho).unwrap();
        let u = [1.0, 0.0, 0.0].map(|v| ScalarField::uniform(&m, "u", v, Bc::ZeroGradient));
        let steps = 48;
        let dt = 1.0 / steps as f64;
        let mut first = None;
        for k in 1..=steps + 1 {
            let t = k as f64 * dt;
            // two outer iterations per step
            for _ in 0..2 {
                s.prepare(&SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: Some((dt, t)) });
            }
            let loads = s.loads().0.unwrap();
            let (total, moment) = totals(&s, &m, rho, [0.02, -0.03, 0.01]);
            assert!((total[0] - loads.axial).abs() < 1e-12 * loads.axial.abs(), "{total:?} vs {loads:?}");
            // three blades 120° apart: no net force across the axis
            assert!(total[1].abs() < 1e-9 * loads.axial.abs() && total[2].abs() < 1e-9 * loads.axial.abs(), "{total:?}");
            // the torque about the axis is the points' within the Gaussian's smearing
            assert!((moment[0] - loads.torque).abs() < 0.05 * loads.torque.abs(), "{moment:?} vs {loads:?}");
            let f = *first.get_or_insert(loads.axial);
            assert!((loads.axial - f).abs() < 1e-9 * f.abs(), "{} vs {f}", loads.axial);
            assert_eq!(s.loads().1.is_some(), k > steps, "step {k}");
        }
        let avg = s.loads().1.unwrap();
        assert!((avg.axial - first.unwrap()).abs() < 1e-9 * avg.axial.abs());
        assert!(avg.axial < 0.0, "a turbine brakes the flow");
        let r = s.report(&SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: None });
        assert!(r.iter().any(|x| x.0 == "Power coefficient CP, revolution average"), "{r:?}");
        let t = s.table();
        assert!(t[0].contains("averaged over the last revolution") && t.len() > 3, "{t:?}");
        // the tips (0.6 · 2π m/s) move 0.79 of a 0.1 m cell per 1/48 s step
        assert!(!s.warnings().iter().any(|w| w.contains("cells per time step")), "{:?}", s.warnings());
    }

    #[test]
    fn coarse_and_steady_lines_are_warned_about() {
        let m = cube(8);
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.8, length: 0.3 };
        let cells = crate::sources::cells_in(&m, &shape);
        let mut l = line(2, Rotation::Clockwise);
        l.width = Some(0.1);
        l.points = Some(8);
        let mut s = LineRotor::build("Rotor", &shape, &l, &cells, &m, None, 1.0).unwrap();
        let u = [1.0, 0.0, 0.0].map(|v| ScalarField::uniform(&m, "u", v, Bc::ZeroGradient));
        s.prepare(&SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: None });
        let w = s.warnings().join("\n");
        for expected in ["Gaussian width", "radius spans only", "only 8 points", "the run is steady"] {
            assert!(w.contains(expected), "{expected}: {w}");
        }
        // a big time step: the tips jump cells
        s.prepare(&SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: Some((0.1, 0.1)) });
        assert!(s.warnings().iter().any(|w| w.contains("cells per time step")));
        // a 2-D mesh is refused
        let flat = FvMesh::new(BlockMesh::new_2d(8, 8, [-1.0, -1.0], [1.0, 1.0], 0.1).build().unwrap());
        let cells = crate::sources::cells_in(&flat, &shape);
        assert!(LineRotor::build("Rotor", &shape, &l, &cells, &flat, None, 1.0).err().unwrap().message.contains("3-D"));
    }
}
