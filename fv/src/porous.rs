// SPDX-License-Identifier: AGPL-3.0-or-later
//! Porous media and nets as momentum sources ([`crate::sources`]): the solver side of the zone
//! models [`fluidcraft_case::zones::Porous`] and [`fluidcraft_case::zones::Net`].
//!
//! **Porous medium** (Darcy–Forchheimer, superficial velocity). Per unit mass the medium pushes
//! on the fluid with
//!
//! ```text
//! f = −R u,   R = Σ_k r_k e_k e_kᵀ,   r_k = ν D_k + ½ C2_k |u|
//! ```
//!
//! with the principal directions e_k, the viscous resistance D = 1/K (1/m²) and the inertial
//! resistance C2 (1/m) along each, ν the fluid's kinematic viscosity (Fluent theory guide,
//! "Porous media conditions", in kinematic form). With a single fluid the solver takes R itself
//! ([`MomentumSource::resistance`]) and lets the force act through the cells' faces
//! (`simple/resistance.rs`). The free-surface solver puts the largest r_k on the matrix diagonal of
//! every velocity component (the same for all three) and the rest, `(r_max − r_k)(e_k·u) e_k`,
//! explicitly ([`MomentumSource::add`]): once a step has settled the force is exactly −R u.
//! A medium with a transverse resistance much above its axial one converges more slowly along its axis.
//!
//! **Net or screen.** Per unit of net area the net takes the force ½ ρ U² (C_D e_D + C_L e_L)
//! with the drag along the flow and the lift across it, in the plane of the flow and the net's
//! normal ([`fluidcraft_case::porous::screen_coefficients`]); spread over the net layer's
//! thickness t, the force per unit mass on the fluid is
//!
//! ```text
//! f = −κ |u| / (2 t) · (C_D u + C_L |u| e_L)
//! ```
//!
//! with the cell's velocity u and κ = 1 (the coefficients act at the local speed) or, for a net
//! in open water, κ = 1/(1 − a)² with the momentum-theory slow-down a of the flow at the net
//! ([`fluidcraft_case::porous::open_water_speed_ratio`]), so that the force at the local speed
//! is the one the coefficients give at the speed far upstream. The drag part is implicit, the
//! lift explicit. A cage (cylinder zone) puts the net on the cylinder's side, normals radial,
//! and across its bottom, normals along the axis; a flat panel (thin box) across the box's
//! thinnest side.

use crate::sources::{MomentumSource, SourceContext};
use crate::FvMesh;
use fluidcraft_case::porous::{self as formula, ScreenModel};
use fluidcraft_case::setup::{BoundaryKind, Region, ZoneShape};
pub use fluidcraft_case::zones::report_lines;
use fluidcraft_case::zones::{Net, PhysicsZone, Porous};

type V3 = [f64; 3];

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

fn velocity(ctx: &SourceContext, c: usize) -> V3 {
    [ctx.u[0].cells[c], ctx.u[1].cells[c], ctx.u[2].cells[c]]
}

/// Cells of the net layer, at most this many cells across, are too few to carry the force
/// smoothly; the automatic layer is this many cells thick.
pub const LAYER_CELLS: f64 = 3.0;

/// The speed and direction of the flow into region `reg`: its fastest inlet. None without an
/// inlet (or with a zero one).
pub fn free_stream(reg: &Region) -> Option<(f64, V3)> {
    reg.boundaries
        .iter()
        .filter_map(|b| match b.kind {
            BoundaryKind::Inlet { speed, .. } => {
                let e = b.inflow_direction()?;
                (speed.abs() > 0.0).then(|| (speed.abs(), e.map(|d| d * speed.signum())))
            }
            _ => None,
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
}

/// The volume flux into the cells marked `inside` from the cells and boundaries around them,
/// m³/s.
fn inflow(m: &FvMesh, inside: &[bool], flux: &[f64]) -> f64 {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let mut q = 0.0;
    for f in 0..m.mesh.n_faces() {
        let o = inside[own[f]];
        let n = f < ni && inside[nb[f]];
        if o && !n {
            // positive out of the owner: out of the zone
            q += (-flux[f]).max(0.0);
        } else if n && !o {
            q += flux[f].max(0.0);
        }
    }
    q
}

/// A porous medium on some cells.
pub struct PorousSource {
    name: String,
    cells: Vec<usize>,
    inside: Vec<bool>,
    /// The principal directions as unit vectors.
    frame: [V3; 3],
    /// Viscous resistance 1/K along each, 1/m².
    viscous: V3,
    /// Inertial resistance C2 along each, 1/m.
    inertial: V3,
}

impl PorousSource {
    /// A medium on `cells` of a mesh of `n_cells` cells.
    pub fn new(name: &str, cells: Vec<usize>, n_cells: usize, frame: [V3; 3], viscous: V3, inertial: V3) -> PorousSource {
        let mut inside = vec![false; n_cells];
        for &c in &cells {
            inside[c] = true;
        }
        PorousSource { name: name.into(), cells, inside, frame, viscous, inertial }
    }

    /// The medium of zone `z` (model `p`) on its `cells`, in a fluid of kinematic viscosity
    /// `nu` and density `rho`; also says where its resistances came from.
    pub fn from_zone(z: &PhysicsZone, p: &Porous, cells: Vec<usize>, m: &FvMesh, nu: f64, rho: f64) -> Result<(PorousSource, String), String> {
        let r = p.resistance(nu, rho)?;
        let frame = p.frame().ok_or("the principal directions of the porous medium must not be zero or parallel")?;
        Ok((PorousSource::new(&z.name, cells, m.n_cells(), frame, r.viscous, r.inertial), r.why))
    }

    /// The resistance rates r_k (1/s) along the principal directions at speed `s`.
    fn rates(&self, nu: f64, s: f64) -> V3 {
        [0, 1, 2].map(|k| nu * self.viscous[k] + 0.5 * self.inertial[k] * s)
    }

    /// R u: the force per unit mass the fluid at velocity `u` puts on the medium, m/s².
    fn resistance(&self, nu: f64, u: V3) -> V3 {
        let r = self.rates(nu, norm(u));
        let mut f = [0.0; 3];
        for (k, e) in self.frame.iter().enumerate() {
            let a = r[k] * dot(*e, u);
            for i in 0..3 {
                f[i] += a * e[i];
            }
        }
        f
    }
}

impl MomentumSource for PorousSource {
    fn name(&self) -> &str {
        &self.name
    }

    fn resists(&self) -> bool {
        true
    }

    fn resistance(&self, ctx: &SourceContext, cells: &mut [[f64; 6]]) {
        for &c in &self.cells {
            let r = self.rates(ctx.nu, norm(velocity(ctx, c)));
            for (r, e) in r.iter().zip(&self.frame) {
                for (to, (i, j)) in cells[c].iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]) {
                    *to += r * e[i] * e[j];
                }
            }
        }
    }

    fn add(&self, ctx: &SourceContext, i: usize, su: &mut [f64], sp: &mut [f64]) {
        for &c in &self.cells {
            let u = velocity(ctx, c);
            let r = self.rates(ctx.nu, norm(u));
            let rmax = r[0].max(r[1]).max(r[2]);
            // f = −R u = (r_max I − R) u − r_max u: the remainder explicit, r_max implicit
            let mut e = 0.0;
            for (k, dir) in self.frame.iter().enumerate() {
                e += (rmax - r[k]) * dot(*dir, u) * dir[i];
            }
            su[c] += e;
            sp[c] += rmax;
        }
    }

    /// The pressure drop across the medium (the power it takes over the flow through it, a
    /// flow-weighted mean, m²/s² per unit density), the force on it (m⁴/s² per unit density) and
    /// the flow through it (m³/s).
    fn report(&self, ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        let vol = ctx.mesh.mesh.cell_volumes();
        let (mut force, mut power) = ([0.0; 3], 0.0);
        for &c in &self.cells {
            let u = velocity(ctx, c);
            let f = self.resistance(ctx.nu, u);
            for i in 0..3 {
                force[i] += vol[c] * f[i];
            }
            power += vol[c] * dot(f, u);
        }
        let q = inflow(ctx.mesh, &self.inside, ctx.flux);
        let dp = if q > 0.0 { power / q } else { 0.0 };
        vec![
            ("pressure drop".into(), dp, "m²/s²"),
            ("force x".into(), force[0], "m⁴/s²"),
            ("force y".into(), force[1], "m⁴/s²"),
            ("force z".into(), force[2], "m⁴/s²"),
            ("flow rate".into(), q, "m³/s"),
        ]
    }
}

/// How a net's cells lie: the cells of its layer with their unit normals and the force's
/// spread (1 / thickness, 1/m), and the cells it encloses (a cage's inside).
#[derive(Clone, Debug, Default)]
pub struct NetLayer {
    pub cells: Vec<usize>,
    pub normals: Vec<V3>,
    /// 1/t of each cell's part of the net (side or bottom), 1/m.
    pub inv_thickness: Vec<f64>,
    /// The cells inside a cage, within its net (empty for a panel).
    pub interior: Vec<usize>,
    /// The net's area, m² (within the mesh for a panel).
    pub area: f64,
    /// The layer's thickness, m.
    pub thickness: f64,
    /// Cells across the layer (its thickness over the cells' width along the normal).
    pub cells_across: f64,
}

/// The width of cell `c` along unit direction `n`: the extent of its corners along n (a cube
/// of side h: h along an edge, h√2 along a face diagonal).
fn width_along(m: &FvMesh, c: usize, n: V3) -> f64 {
    let pts = m.mesh.points();
    let (lo, hi) = m.mesh.cell_points(c).iter().map(|&p| dot(pts[p], n)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
    (hi - lo).max(0.0)
}

fn median(mut v: Vec<f64>) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    Some(v[v.len() / 2])
}

/// The net layer of a cage: the side of the cylinder (`centre`, unit `axis`, `radius`,
/// `length`) and, with `bottom`, its end at centre − ½ length · axis, `thickness` thick (None:
/// [`LAYER_CELLS`] cells of the mesh where the net crosses it).
pub fn cage_layer(m: &FvMesh, centre: V3, axis: V3, radius: f64, length: f64, thickness: Option<f64>, bottom: bool) -> Result<NetLayer, String> {
    let cc = m.mesh.cell_centres();
    // each cell's place: (along the axis, radial vector, radius)
    let place = |c: usize| {
        let d = [cc[c][0] - centre[0], cc[c][1] - centre[1], cc[c][2] - centre[2]];
        let along = dot(d, axis);
        let rv = [d[0] - along * axis[0], d[1] - along * axis[1], d[2] - along * axis[2]];
        (along, rv, norm(rv))
    };
    let half = 0.5 * length;
    // the cells the side surface passes through, and their width across it
    let mut widths = vec![];
    for c in 0..m.n_cells() {
        let (along, rv, r) = place(c);
        if along.abs() > half || r <= 0.0 || (r - radius).abs() > 0.5 * radius {
            continue;
        }
        let w = width_along(m, c, rv.map(|x| x / r));
        if (r - radius).abs() <= 0.5 * w {
            widths.push(w);
        }
    }
    let h = median(widths).ok_or("the cage's side does not cross the mesh: check its centre, radius and axis")?;
    let t = thickness.unwrap_or(LAYER_CELLS * h);
    let mut layer = NetLayer { thickness: t, cells_across: t / h, area: std::f64::consts::TAU * radius * length, ..Default::default() };
    if bottom {
        layer.area += std::f64::consts::PI * radius * radius;
    }
    for c in 0..m.n_cells() {
        let (along, rv, r) = place(c);
        if along.abs() <= half && (r - radius).abs() <= 0.5 * t && r > 0.0 {
            layer.cells.push(c);
            layer.normals.push(rv.map(|x| x / r));
            layer.inv_thickness.push(1.0 / t);
        } else if bottom && (along + half).abs() <= 0.5 * t && r <= radius {
            layer.cells.push(c);
            layer.normals.push(axis);
            layer.inv_thickness.push(1.0 / t);
        } else if r < radius - 0.5 * t && along < half && along > -half + if bottom { 0.5 * t } else { 0.0 } {
            layer.interior.push(c);
        }
    }
    if layer.cells.is_empty() {
        return Err("the cage's net layer holds no cell centre: make it thicker or refine the mesh at the net".into());
    }
    Ok(layer)
}

/// The net layer of a flat panel: the box's cells (`cells`), across its thinnest side. The
/// force is spread over the cells' volume over the panel's area within the mesh, so the total
/// force is the screen formula's whatever the cells cut off.
pub fn panel_layer(m: &FvMesh, min: V3, max: V3, cells: Vec<usize>) -> Result<NetLayer, String> {
    let side = [0, 1, 2].map(|a| max[a] - min[a]);
    let k = (0..3).min_by(|a, b| side[*a].total_cmp(&side[*b])).unwrap_or(0);
    let mut n = [0.0; 3];
    n[k] = 1.0;
    let (lo, hi) = m.mesh.bounds();
    let area: f64 = (0..3).filter(|a| *a != k).map(|a| (max[a].min(hi[a]) - min[a].max(lo[a])).max(0.0)).product();
    flat_layer(m, n, area, cells)
}

/// The net layer of a flat panel in a box turned `turn` degrees about the vertical, as [`panel_layer`]'s. Its
/// area within the mesh is counted on a grid of points over the panel.
fn turned_panel_layer(m: &FvMesh, centre: V3, size: V3, turn: f64, cells: Vec<usize>) -> Result<NetLayer, String> {
    const POINTS: usize = 64;
    let axes = fluidcraft_case::setup::box_axes(turn);
    let k = (0..3).min_by(|a, b| size[*a].total_cmp(&size[*b])).unwrap_or(0);
    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
    let (lo, hi) = m.mesh.bounds();
    let at = |a: usize, along: f64| axes[a].map(|x| x * along * size[a]);
    let share = |n: usize| (n as f64 + 0.5) / POINTS as f64 - 0.5;
    let within = (0..POINTS * POINTS)
        .filter(|n| {
            let (p, q) = (at(i, share(n % POINTS)), at(j, share(n / POINTS)));
            (0..3).all(|a| (lo[a]..=hi[a]).contains(&(centre[a] + p[a] + q[a])))
        })
        .count();
    flat_layer(m, axes[k], size[i] * size[j] * within as f64 / (POINTS * POINTS) as f64, cells)
}

/// The layer `cells` of a flat net of `area` within the mesh, with the normal `n`.
fn flat_layer(m: &FvMesh, n: V3, area: f64, cells: Vec<usize>) -> Result<NetLayer, String> {
    let vol = m.mesh.cell_volumes();
    let total: f64 = cells.iter().map(|c| vol[*c]).sum();
    if area <= 0.0 || total <= 0.0 {
        return Err("the net panel lies outside the mesh".into());
    }
    let t = total / area;
    let h = median(cells.iter().map(|c| width_along(m, *c, n)).collect()).unwrap_or(t);
    Ok(NetLayer { normals: vec![n; cells.len()], inv_thickness: vec![1.0 / t; cells.len()], cells, interior: vec![], area, thickness: t, cells_across: t / h })
}

/// A net or screen on the cells of its layer.
pub struct NetSource {
    name: String,
    layer: NetLayer,
    sn: f64,
    twine: f64,
    screen: ScreenModel,
    open_water: bool,
    /// The speed and direction of the flow into the region, for drag and lift and the flow
    /// reduction.
    stream: Option<(f64, V3)>,
}

impl NetSource {
    pub fn new(name: &str, net: &Net, layer: NetLayer, stream: Option<(f64, V3)>) -> NetSource {
        NetSource { name: name.into(), layer, sn: net.sn(), twine: net.twine_diameter, screen: net.screen, open_water: net.open_water, stream }
    }

    /// The net of zone `z` (model `n`): a cage on a cylinder, a panel in a box (`cells` are the
    /// box's).
    pub fn from_zone(z: &PhysicsZone, n: &Net, cells: Vec<usize>, m: &FvMesh, reg: &Region) -> Result<NetSource, String> {
        if let Some(p) = z.problem() {
            return Err(p);
        }
        let layer = match z.shape {
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let a = fluidcraft_case::setup::unit(axis).ok_or("the cage's axis must not be zero")?;
                cage_layer(m, centre, a, radius, length, n.thickness, n.bottom)?
            }
            ZoneShape::Box { min, max } => panel_layer(m, min, max, cells)?,
            ZoneShape::TurnedBox { centre, size, turn } => turned_panel_layer(m, centre, size, turn, cells)?,
            ZoneShape::Sphere { .. } => return Err("a net needs a cylinder (a cage) or a thin box (a flat panel)".into()),
        };
        Ok(NetSource::new(&z.name, n, layer, free_stream(reg)))
    }

    pub fn layer(&self) -> &NetLayer {
        &self.layer
    }

    /// The force per unit mass on the fluid at velocity `u` in the layer's `k`-th cell, as its
    /// implicit rate (1/s) and explicit part (m/s²): f = e − rate·u.
    fn force(&self, k: usize, u: V3, nu: f64) -> (f64, V3) {
        let s = norm(u);
        if s <= 1e-12 {
            return (0.0, [0.0; 3]);
        }
        let eu = u.map(|x| x / s);
        let mut n = self.layer.normals[k];
        if dot(n, eu) < 0.0 {
            n = n.map(|x| -x);
        }
        let cos = dot(n, eu).clamp(0.0, 1.0);
        let theta = cos.acos();
        // the coefficients at the speed far upstream: in open water the flow at the net is slower
        let coef = |speed: f64| formula::screen_coefficients(self.screen, self.sn, theta, formula::twine_reynolds(speed, self.twine, nu, self.sn));
        let (mut cd, mut cl) = coef(s);
        let mut kappa = 1.0;
        if self.open_water {
            let ratio = formula::open_water_speed_ratio(cd);
            (cd, cl) = coef(s / ratio);
            let ratio = formula::open_water_speed_ratio(cd);
            kappa = 1.0 / (ratio * ratio);
        }
        let el = [n[0] - cos * eu[0], n[1] - cos * eu[1], n[2] - cos * eu[2]];
        let ln = norm(el);
        let g = 0.5 * kappa * s * self.layer.inv_thickness[k];
        let lift = if ln > 1e-9 { el.map(|x| -g * cl * s * x / ln) } else { [0.0; 3] };
        (g * cd, lift)
    }

    /// The force the fluid puts on the net, m⁴/s² per unit density.
    fn net_force(&self, ctx: &SourceContext) -> V3 {
        let vol = ctx.mesh.mesh.cell_volumes();
        let mut f = [0.0; 3];
        for (k, &c) in self.layer.cells.iter().enumerate() {
            let u = velocity(ctx, c);
            let (rate, e) = self.force(k, u, ctx.nu);
            for i in 0..3 {
                f[i] -= vol[c] * (e[i] - rate * u[i]);
            }
        }
        f
    }
}

impl MomentumSource for NetSource {
    fn name(&self) -> &str {
        &self.name
    }

    fn resists(&self) -> bool {
        true
    }

    fn add(&self, ctx: &SourceContext, i: usize, su: &mut [f64], sp: &mut [f64]) {
        for (k, &c) in self.layer.cells.iter().enumerate() {
            let (rate, e) = self.force(k, velocity(ctx, c), ctx.nu);
            su[c] += e[i];
            sp[c] += rate;
        }
    }

    /// Drag (along the flow into the region) and lift (across it) on the net, m⁴/s² per unit
    /// density; the mean speed through the net and, for a cage, inside it, as shares of the
    /// speed into the region; the layer's cells across.
    fn report(&self, ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        let f = self.net_force(ctx);
        let vol = ctx.mesh.mesh.cell_volumes();
        let mut v = vec![];
        let (speed, dir) = self.stream.unwrap_or((0.0, [1.0, 0.0, 0.0]));
        let drag = dot(f, dir);
        let lift = norm([f[0] - drag * dir[0], f[1] - drag * dir[1], f[2] - drag * dir[2]]);
        v.push(("drag".into(), drag, "m⁴/s²"));
        v.push(("lift".into(), lift, "m⁴/s²"));
        for (i, axis) in ["x", "y", "z"].iter().enumerate() {
            v.push((format!("force {axis}"), f[i], "m⁴/s²"));
        }
        let mean = |cells: &[usize]| {
            let (mut a, mut w) = (0.0, 0.0);
            for &c in cells {
                a += vol[c] * dot(velocity(ctx, c), dir);
                w += vol[c];
            }
            (w > 0.0).then(|| a / w)
        };
        if speed > 0.0 {
            if let Some(m) = mean(&self.layer.cells) {
                v.push(("speed through the net".into(), 100.0 * m / speed, "%"));
            }
            if let Some(m) = mean(&self.layer.interior) {
                v.push(("speed inside".into(), 100.0 * m / speed, "%"));
            }
        }
        v.push(("net solidity".into(), self.sn, ""));
        v.push(("cells across the net layer".into(), self.layer.cells_across, ""));
        v
    }
}

/// How strongly the physics zones hold the flow back in each cell: the implicit part of their
/// force per unit mass and velocity (1/s), as a field for scenes. None without zones.
pub fn zone_resistance(flow: &crate::simple::Simple) -> Option<Vec<f64>> {
    if flow.sources.is_empty() {
        return None;
    }
    let n = flow.m.n_cells();
    let ctx = SourceContext { mesh: &flow.m, u: &flow.u, flux: &flow.flux, nu: flow.settings.nu, time: None };
    let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
    for s in &flow.sources {
        s.add(&ctx, 0, &mut su, &mut sp);
    }
    Some(sp)
}

/// The momentum source of porous or net zone `z` with cells `cells` (the centres inside its
/// shape) in region `reg`, its fluid `mat`. An error for the other zone models.
pub fn zone_source(z: &PhysicsZone, cells: Vec<usize>, m: &FvMesh, reg: &Region, mat: &fluidcraft_case::setup::Material) -> Result<Box<dyn MomentumSource>, String> {
    use fluidcraft_case::zones::ZoneModel;
    match &z.model {
        ZoneModel::Porous(p) => PorousSource::from_zone(z, p, cells, m, mat.nu(), mat.density).map(|(s, _)| Box::new(s) as Box<dyn MomentumSource>),
        ZoneModel::Net(n) => NetSource::from_zone(z, n, cells, m, reg).map(|s| Box::new(s) as Box<dyn MomentumSource>),
        other => Err(format!("{} is not a porous zone or a net", other.label())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::ScalarField;
    use crate::simple::{FlowBc, Settings, Simple};
    use crate::sources::cells_in;
    use fluidcraft_case::zones::{PorousFit, ZoneModel};
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PatchKind;

    /// Plug flow at u = 1 through a slip channel 1 m long, 40 × 2 cells.
    fn channel(nu: f64) -> Simple {
        let mesh = BlockMesh::new_2d(40, 2, [0.0, 0.0], [1.0, 0.1], 0.1)
            .shape(CellShape::Hex)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, ..Default::default() }).unwrap();
        s.set_velocity(|_| [1.0, 0.0, 0.0]);
        s
    }

    fn zone(shape: ZoneShape, model: ZoneModel) -> PhysicsZone {
        PhysicsZone { name: "Zone".into(), shape, model, refine: Default::default(), provenance: Default::default() }
    }

    fn porous(viscous: V3, inertial: V3, fit: Option<PorousFit>) -> Porous {
        Porous { viscous, inertial, direction_1: [1.0, 0.0, 0.0], direction_2: [0.0, 1.0, 0.0], porosity: 0.5, fit }
    }

    /// The zone over 0.25 < x < 0.75 of the channel, run to convergence; the inlet and outlet
    /// pressures (kinematic) and the report.
    type ReportRows = Vec<(String, String, f64, &'static str)>;

    fn run_zone(nu: f64, p: Porous) -> (f64, f64, ReportRows) {
        let mut s = channel(nu);
        let z = zone(ZoneShape::Box { min: [0.25, -1.0, -1.0], max: [0.75, 1.0, 1.0] }, ZoneModel::Porous(p.clone()));
        let cells = cells_in(&s.m, &z.shape);
        assert_eq!(cells.len(), 40);
        let (src, _) = PorousSource::from_zone(&z, &p, cells, &s.m, nu, 1000.0).unwrap();
        s.add_momentum_source(Box::new(src));
        for _ in 0..400 {
            s.iterate();
        }
        let cc = s.m.mesh.cell_centres().to_vec();
        let at = |x: f64| (0..s.m.n_cells()).filter(|c| (cc[*c][0] - x).abs() < 0.013).map(|c| s.p.cells[c]).sum::<f64>() / 2.0;
        (at(0.0125), at(0.9875), s.source_report())
    }

    fn reported(r: &[(String, String, f64, &'static str)], label: &str) -> f64 {
        r.iter().find(|x| x.1 == label).unwrap_or_else(|| panic!("no {label} in {r:?}")).2
    }

    #[test]
    fn reports_read_in_si_units() {
        let r = vec![
            ("Bed".to_string(), "pressure drop".to_string(), 0.01234, "m²/s²"),
            ("Bed".to_string(), "force x".to_string(), 2.0, "m⁴/s²"),
            ("Cage".to_string(), "speed inside".to_string(), 85.04, "%"),
            ("Cage".to_string(), "net solidity".to_string(), 0.1838, ""),
        ];
        let l = report_lines(&r, 1000.0);
        assert_eq!(l, vec!["Zone Bed: pressure drop 12.34 Pa, force x 2000 N".to_string(), "Zone Cage: speed inside 85.0 %, net solidity 0.1838".to_string()]);
    }

    #[test]
    fn darcy_zone_takes_the_exact_pressure_drop() {
        // Δp = ν D u L = 1e-3 · 2e4 · 1 · 0.5 = 10 m²/s²
        let (p_in, p_out, r) = run_zone(1e-3, porous([2e4, 2e4, 2e4], [0.0; 3], None));
        assert!((p_in - p_out - 10.0).abs() < 0.25, "Δp = {}", p_in - p_out);
        assert!((reported(&r, "pressure drop") - 10.0).abs() < 0.3, "{r:?}");
        // the force on the medium: Δp times the cross-section (0.1 × 0.1)
        assert!((reported(&r, "force x") - 0.1).abs() < 3e-3, "{r:?}");
        assert!((reported(&r, "flow rate") - 0.01).abs() < 2e-4, "{r:?}");
    }

    #[test]
    fn forchheimer_zone_takes_the_exact_pressure_drop() {
        // Δp = ½ C2 u² L = 0.5 · 40 · 1 · 0.5 = 10 m²/s²
        let (p_in, p_out, r) = run_zone(1e-3, porous([0.0; 3], [40.0, 40.0, 40.0], None));
        assert!((p_in - p_out - 10.0).abs() < 0.3, "Δp = {}", p_in - p_out);
        assert!((reported(&r, "pressure drop") - 10.0).abs() < 0.4, "{r:?}");
    }

    #[test]
    fn a_fitted_zone_reproduces_its_measurement() {
        // a 0.1 m sample: 8 Pa at 1 m/s and 30 Pa at 2 m/s in water (ρ = 1000): Δp/L = 50 u + 30 u²
        // (Pa/m); over the 0.5 m zone at 1 m/s, 40 Pa = 0.04 m²/s²
        let fit = PorousFit::Measured { points: vec![[1.0, 8.0], [2.0, 22.0]], thickness: 0.1, transverse: 1.0 };
        let (p_in, p_out, _) = run_zone(1e-6, porous([0.0; 3], [0.0; 3], Some(fit)));
        // 8 Pa/0.1 m = 80 Pa/m at 1 m/s → 40 Pa over 0.5 m
        assert!((p_in - p_out - 0.04).abs() < 2e-3, "Δp = {}", p_in - p_out);
    }

    #[test]
    fn anisotropic_resistance_follows_the_rotated_principal_directions() {
        let s = channel(1e-3);
        let n = s.m.n_cells();
        let cells: Vec<usize> = (0..n).collect();
        let q = 0.5f64.sqrt();
        // no resistance along (1, 1, 0)/√2, 1/K = 1e3 across it (in the plane) and 2e3 along z
        let src = PorousSource::new("p", cells, n, [[q, q, 0.0], [-q, q, 0.0], [0.0, 0.0, 1.0]], [0.0, 1e3, 2e3], [0.0, 4.0, 0.0]);
        let field = |v: f64| ScalarField::uniform(&s.m, "u", v, crate::field::Bc::ZeroGradient);
        let u = [field(2.0), field(0.0), field(0.5)];
        let flux = vec![0.0; s.m.mesh.n_faces()];
        let ctx = SourceContext { mesh: &s.m, u: &u, flux: &flux, nu: 1e-3, time: None };
        let speed = (4.25f64).sqrt();
        // r = (0, 1 + 2·|u|, 2): f = −r₂ (e₂·u) e₂ − r₃ u_z e_z, e₂·u = −√2
        let r2 = 1.0 + 2.0 * speed;
        let want = [-r2 * 1.0, r2 * 1.0, -2.0 * 0.5];
        for i in 0..3 {
            let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
            src.add(&ctx, i, &mut su, &mut sp);
            let uc = [2.0, 0.0, 0.5][i];
            assert!((su[3] - sp[3] * uc - want[i]).abs() < 1e-12, "f_{i} = {} want {}", su[3] - sp[3] * uc, want[i]);
            // the same implicit rate on every component: the largest principal rate
            assert!((sp[3] - r2.max(2.0)).abs() < 1e-12);
        }
    }

    #[test]
    fn an_ergun_bed_uses_its_coefficients() {
        let s = channel(1e-6);
        let p = porous([0.0; 3], [0.0; 3], Some(PorousFit::PackedBed { diameter: 5e-3 }));
        let z = zone(ZoneShape::Box { min: [0.0, -1.0, -1.0], max: [1.0, 1.0, 1.0] }, ZoneModel::Porous(p.clone()));
        let (src, why) = PorousSource::from_zone(&z, &p, cells_in(&s.m, &z.shape), &s.m, 1e-6, 1000.0).unwrap();
        assert!(why.contains("Ergun"));
        let (d, c2) = formula::ergun(5e-3, 0.5);
        assert_eq!(src.viscous, [d; 3]);
        assert_eq!(src.inertial, [c2; 3]);
    }

    /// A region whose inlet blows at 2 m/s along `dir`.
    fn region(dir: V3) -> Region {
        serde_json::from_value(serde_json::json!({"name": "R", "physics": "P",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [{"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": 2.0, "direction": dir}]}))
        .unwrap()
    }

    fn net(sn: f64, open_water: bool) -> Net {
        Net { solidity: Some(sn), twine_diameter: 2e-3, bar_length: 2e-2, screen: ScreenModel::Loland, thickness: None, bottom: true, open_water }
    }

    #[test]
    fn a_cage_puts_its_net_on_the_side_and_bottom_with_radial_and_axial_normals() {
        // 20³ cells of 0.1 m; a cage of radius 0.6 m, 1 m deep, axis up through the middle
        let m = FvMesh::new(BlockMesh::new([20, 20, 20], [-1.0; 3], [1.0; 3]).build().unwrap());
        let layer = cage_layer(&m, [0.0, 0.0, 0.2], [0.0, 0.0, 1.0], 0.6, 1.0, None, true).unwrap();
        // three cells across: 0.1 m cells, wider along the oblique normals (up to 0.14 m)
        assert!(layer.thickness >= 0.3 - 1e-9 && layer.thickness <= 0.43, "{}", layer.thickness);
        assert!((layer.cells_across - 3.0).abs() < 1e-9);
        let cc = m.mesh.cell_centres();
        let ht = 0.5 * layer.thickness;
        let (mut side, mut bottom) = (0, 0);
        for (k, &c) in layer.cells.iter().enumerate() {
            let p = cc[c];
            let n = layer.normals[k];
            let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
            if (r - 0.6).abs() <= ht && (p[2] - 0.2).abs() <= 0.5 {
                // radial
                assert!((n[0] - p[0] / r).abs() < 1e-12 && (n[1] - p[1] / r).abs() < 1e-12 && n[2] == 0.0, "{p:?} {n:?}");
                side += 1;
            } else {
                // the bottom, 0.5 m below the centre
                assert!((p[2] + 0.3).abs() <= ht && r <= 0.6 && n == [0.0, 0.0, 1.0], "{p:?} {n:?}");
                bottom += 1;
            }
        }
        assert!(side > 0 && bottom > 0);
        // the side layer holds about its share of the volume: 2π R L t
        let vol: f64 = layer.cells.iter().zip(&layer.normals).filter(|(_, n)| n[2] == 0.0).map(|(c, _)| m.mesh.cell_volumes()[*c]).sum();
        let want = std::f64::consts::TAU * 0.6 * 1.0 * layer.thickness;
        assert!((vol / want - 1.0).abs() < 0.15, "{vol} vs {want}");
        // the inside lies within the net
        for &c in &layer.interior {
            let p = cc[c];
            assert!((p[0] * p[0] + p[1] * p[1]).sqrt() < 0.6 - ht && p[2] > -0.3 + ht && p[2] < 0.7);
        }
        assert!(!layer.interior.is_empty());
        // a cage away from the mesh says so
        assert!(cage_layer(&m, [5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.6, 1.0, None, true).is_err());
    }

    #[test]
    fn a_net_panel_in_uniform_flow_takes_the_screen_formula_force() {
        // a panel across x (box 0.1 thick in x), the flow at 30° from its normal
        let s = channel(1e-6);
        let n = s.m.n_cells();
        let z = zone(ZoneShape::Box { min: [0.45, -1.0, -1.0], max: [0.55, 1.0, 1.0] }, ZoneModel::Net(net(0.2, false)));
        let ZoneModel::Net(nm) = &z.model else { unreachable!() };
        let theta = 30f64.to_radians();
        let reg = region([theta.cos(), theta.sin(), 0.0]);
        let src = NetSource::from_zone(&z, nm, cells_in(&s.m, &z.shape), &s.m, &reg).unwrap();
        // the panel: 0.1 × 0.1 m within the 2D mesh (1 m long, 0.1 m high and deep), its layer
        // four columns of two cells, 0.1 m thick
        assert!((src.layer().area - 0.01).abs() < 1e-12, "{}", src.layer().area);
        assert!((src.layer().thickness - 0.1).abs() < 1e-12 && (src.layer().cells_across - 4.0).abs() < 1e-9);
        let u0 = [2.0 * theta.cos(), 2.0 * theta.sin(), 0.0];
        let field = |v: f64| ScalarField::uniform(&s.m, "u", v, crate::field::Bc::ZeroGradient);
        let u = [field(u0[0]), field(u0[1]), field(0.0)];
        let flux = vec![0.0; s.m.mesh.n_faces()];
        let ctx = SourceContext { mesh: &s.m, u: &u, flux: &flux, nu: 1e-6, time: None };
        let r = src.report(&ctx);
        let get = |l: &str| r.iter().find(|x| x.0 == l).unwrap().1;
        let (cd, cl) = formula::screen_coefficients(ScreenModel::Loland, 0.2, theta, 0.0);
        // ½ C U² A per unit density
        assert!((get("drag") - 0.5 * cd * 4.0 * 0.01).abs() < 1e-9, "drag {} want {}", get("drag"), 0.5 * cd * 4.0 * 0.01);
        assert!((get("lift") - 0.5 * cl * 4.0 * 0.01).abs() < 1e-9, "lift {} want {}", get("lift"), 0.5 * cl * 4.0 * 0.01);
        // the lift turns the force on the net towards the net's normal (+x): it is mostly normal
        let f = [get("force x"), get("force y")];
        assert!(f[0] > 0.0 && f[1] > 0.0 && f[0] / f[1] > theta.cos() / theta.sin());
        assert!((get("speed through the net") - 100.0).abs() < 1e-6);
        // the explicit and implicit parts add up to the same force on the fluid
        let vol = s.m.mesh.cell_volumes();
        let mut total = [0.0; 3];
        for i in 0..3 {
            let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
            src.add(&ctx, i, &mut su, &mut sp);
            total[i] = (0..n).map(|c| vol[c] * (su[c] - sp[c] * u0[i])).sum();
        }
        assert!((total[0] + get("force x")).abs() < 1e-12 && (total[1] + get("force y")).abs() < 1e-12);
        // in open water the same local speed means a faster stream upstream: more force
        let open = NetSource::from_zone(&z, &net(0.2, true), cells_in(&s.m, &z.shape), &s.m, &reg).unwrap();
        let r = open.report(&ctx);
        assert!(r.iter().find(|x| x.0 == "drag").unwrap().1 > 1.05 * get("drag"));
    }

    #[test]
    fn a_net_panel_at_a_slant_meets_the_flow_at_its_own_angle() {
        // 20³ cells of 0.1 m; a panel 1.2 m long and 1 m high, 0.3 m of cells deep, its face turned 30 degrees
        let m = FvMesh::new(BlockMesh::new([20, 20, 20], [-1.0; 3], [1.0; 3]).build().unwrap());
        let slant = ZoneShape::TurnedBox { centre: [0.02, 0.01, 0.0], size: [0.3, 1.2, 1.0], turn: 30.0 };
        let reg = region([1.0, 0.0, 0.0]);
        let of = |shape: ZoneShape| {
            let z = zone(shape, ZoneModel::Net(net(0.2, false)));
            NetSource::from_zone(&z, &net(0.2, false), cells_in(&m, &z.shape), &m, &reg)
        };
        let src = of(slant.clone()).unwrap();
        // the net is the panel's two long sides, with the normal through its short one
        let theta = 30f64.to_radians();
        assert!((src.layer().area - 1.2).abs() < 1e-12, "{}", src.layer().area);
        assert!(src.layer().normals.iter().all(|n| (n[0] - theta.cos()).abs() < 1e-12 && (n[1] - theta.sin()).abs() < 1e-12 && n[2] == 0.0));
        assert!((src.layer().thickness - 0.3).abs() < 0.02, "{}", src.layer().thickness);
        // so a flow along x meets it 30 degrees from that normal
        let field = |v: f64| ScalarField::uniform(&m, "u", v, crate::field::Bc::ZeroGradient);
        let u = [field(2.0), field(0.0), field(0.0)];
        let flux = vec![0.0; m.mesh.n_faces()];
        let r = src.report(&SourceContext { mesh: &m, u: &u, flux: &flux, nu: 1e-6, time: None });
        let get = |l: &str| r.iter().find(|x| x.0 == l).unwrap().1;
        let (cd, cl) = formula::screen_coefficients(ScreenModel::Loland, 0.2, theta, 0.0);
        assert!((get("drag") - 0.5 * cd * 4.0 * 1.2).abs() < 1e-9, "drag {} want {}", get("drag"), 0.5 * cd * 4.0 * 1.2);
        assert!((get("lift") - 0.5 * cl * 4.0 * 1.2).abs() < 1e-9, "lift {} want {}", get("lift"), 0.5 * cl * 4.0 * 1.2);
        // half of a panel that crosses the mesh's side is counted
        let half = of(ZoneShape::TurnedBox { centre: [0.0, 0.0, 1.0], size: [0.3, 1.2, 1.0], turn: 30.0 }).unwrap();
        assert!((half.layer().area - 0.6).abs() < 1e-9, "{}", half.layer().area);
        // a turn of a right angle is the box along the axes
        let across = of(ZoneShape::TurnedBox { centre: [0.0; 3], size: [1.2, 0.3, 1.0], turn: 90.0 }).unwrap();
        let plain = of(ZoneShape::Box { min: [-0.15, -0.6, -0.5], max: [0.15, 0.6, 0.5] }).unwrap();
        assert!((across.layer().area - plain.layer().area).abs() < 1e-12 && across.layer().cells == plain.layer().cells);
    }

    #[test]
    fn a_net_across_a_slip_channel_takes_half_cd_u_squared() {
        // all the flow passes through: Δp = ½ C_D(0) u², u = 1
        let mut s = channel(1e-3);
        let z = zone(ZoneShape::Box { min: [0.45, -1.0, -1.0], max: [0.55, 1.0, 1.0] }, ZoneModel::Net(net(0.25, false)));
        let reg = region([1.0, 0.0, 0.0]);
        let ZoneModel::Net(nm) = &z.model else { unreachable!() };
        let src = NetSource::from_zone(&z, nm, cells_in(&s.m, &z.shape), &s.m, &reg).unwrap();
        s.add_momentum_source(Box::new(src));
        for _ in 0..300 {
            s.iterate();
        }
        let cc = s.m.mesh.cell_centres().to_vec();
        let at = |x: f64| (0..s.m.n_cells()).filter(|c| (cc[*c][0] - x).abs() < 0.013).map(|c| s.p.cells[c]).sum::<f64>() / 2.0;
        let (cd, _) = formula::screen_coefficients(ScreenModel::Loland, 0.25, 0.0, 0.0);
        let dp = at(0.0125) - at(0.9875);
        // the channel's own viscous loss is nil (slip walls, plug flow)
        assert!((dp - 0.5 * cd).abs() < 0.02 * 0.5 * cd, "Δp = {dp}, ½ C_D = {}", 0.5 * cd);
        let r = s.source_report();
        assert!((reported(&r, "drag") - 0.5 * cd * 0.01).abs() < 0.03 * 0.5 * cd * 0.01, "{r:?}");
    }
}
