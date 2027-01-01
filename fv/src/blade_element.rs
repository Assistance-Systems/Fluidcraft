// SPDX-License-Identifier: AGPL-3.0-or-later
//! Propeller disks on their blade elements ([`fluidcraft_case::zones::DiskMode::BladeElement`]):
//! the thrust and torque of a rotor computed every outer iteration from its blade sections in the
//! flow the CFD gives at the disk ("Virtual Disk" with the "Blade Element Method" in STAR-CCM+,
//! the "Virtual Blade Model" in Fluent, the generalized actuator disc of the wind-energy
//! literature). The section's force, the tip and hub losses and the polars are those of
//! [`fluidcraft_case::blades`].
//!
//! # The force
//!
//! The disk (the zone's cylinder outside its hub) is cut into annuli about one cell wide. In
//! each annulus, between radii r₀ and r₁, the sections of the B blades see the axial and
//! tangential velocity of the flow there (averaged around the annulus, or each cell's own:
//! [`fluidcraft_case::blades::Sampling`]), and their force is integrated over the annulus' span
//! at a few points, so the tip loss's fall to zero at the tip is followed:
//!
//! ```text
//! F_x = B ∫ f_x dr,   Q = B ∫ r f_t dr        (r₀ to r₁)
//! ```
//!
//! Over a revolution the blades sweep the whole annulus, so its time-averaged force is spread
//! over the annulus' cells (the actuator disc of Sørensen & Myken 1992 and Mikkelsen 2003 takes
//! the blades' loads averaged over a revolution as a force per unit area of the rotor disc;
//! Zori & Rajagopalan 1995 put a helicopter rotor's time-averaged blade loads into the cells it
//! sweeps), uniformly through the disk's thickness:
//!
//! ```text
//! f_c = F_x a / V_j  +  Q / (Σ_k r_k V_k) e_m,c
//! ```
//!
//! with V_j the volume of the annulus' cells and the sum over them, so the discrete integrals
//! Σ f·a V and Σ r (f·e_m) V are the annulus' axial force and torque exactly, whatever the mesh
//! (tested). With cell-by-cell sampling each cell's force is that of the annulus' span at the
//! cell's own velocity, and the annulus' force the cells' average.
//!
//! The velocity at the disk holds the rotor's own induction (the axial slow-down or speed-up and
//! the swirl), which the CFD computes: there are no induction factors and no momentum balance,
//! unlike blade-element momentum theory. Averaged through the disk's thickness, the swirl is
//! taken about halfway through its growth across the rotor, where blade-element theory takes it
//! (Glauert 1935). It is the mean round the turn; what the blades meet near their tips follows
//! from it ([`Blades::load_on_a_disk`]). The force is explicit and updated every outer iteration
//! from the velocities at its start ([`MomentumSource::prepare`]).
//!
//! # Report
//!
//! Thrust T (on the rotor: upstream for a propeller, downstream for a turbine), torque Q (the
//! shaft's: driving a propeller, driven by a turbine) and power P = Ω Q; with a free-stream
//! speed U (the blades' reference speed, else the region's fastest inlet) a propeller's advance
//! ratio J = U/(nD), KT = T/(ρ n² D⁴), KQ = Q/(ρ n² D⁵) and open-water efficiency η₀ = J KT /
//! (2π KQ), or a turbine's tip speed ratio λ = Ω R/U, C_T = T/(½ ρ U² π R²) and C_P = P/(½ ρ U³
//! π R²). At the end of a run, a table of the loading along the radius: dT/dr, dQ/dr, α, φ, the
//! loss factor, C_L and C_D.
//!
//! # Warnings
//!
//! The disk warns as a propeller disk does about its cells ([`crate::actuator_disk`]), and also
//! when the angle of attack leaves the polars somewhere along the blade (the coefficients are
//! held at the table's ends), when the blade has no polars (thin-aerofoil theory: no stall),
//! when Shen's correction has no free-stream speed (Prandtl's factor is used), and when the
//! blade's table starts well outside the hub (its first section is held down to the hub).
//!
//! # Sources
//!
//! * Sørensen, J. N. & Myken, A. (1992), Unsteady actuator disc model for horizontal axis wind
//!   turbines, Journal of Wind Engineering and Industrial Aerodynamics 39, 139–149.
//! * Mikkelsen, R. (2003), Actuator disc methods applied to wind turbines, PhD thesis,
//!   MEK-FM-PHD 2003-02, Technical University of Denmark.
//! * Zori, L. A. J. & Rajagopalan, R. G. (1995), Navier–Stokes calculations of rotor–airframe
//!   interaction in forward flight, Journal of the American Helicopter Society 40(2), 57–67.
//! * Glauert, H. (1935), Airplane propellers, in Durand, W. F. (ed.), Aerodynamic Theory, vol. IV,
//!   division L, Springer.
//! * Carlton, J. (2019), Marine Propellers and Propulsion, 4th ed., Butterworth-Heinemann (the
//!   propeller's coefficients); Burton, T., Jenkins, N., Sharpe, D. & Bossanyi, E. (2011), Wind
//!   Energy Handbook, 2nd ed., Wiley (the turbine's).

use crate::actuator_disk::{BuildError, DiskCells};
use crate::sources::{MomentumSource, SourceContext};
use crate::{FvMesh, V3};
use fluidcraft_case::blades::{Blades, RotorKind, RotorSize, Sampling, SectionFlow, TipLoss, BEYOND_POLARS, THIN_AEROFOIL_CD};
use fluidcraft_case::setup::{BoundaryKind, Region, ZoneShape};
use fluidcraft_case::zones::ActuatorDisk;
use fluidcraft_mesh::geom::{dot, scale};
use std::f64::consts::PI;

/// Points per annulus at which the blades' force is integrated over its span.
const SPAN_POINTS: usize = 4;
/// The most annuli a disk is cut into.
const MOST_ANNULI: usize = 400;
/// The most rows of the spanwise loading table at the end of a run (neighbouring annuli or
/// points are merged beyond it).
pub const TABLE_ROWS: usize = 20;

/// The free-stream speed of a rotor (m/s): its blades' reference speed, else the fastest inlet
/// of `region`; None when neither is known.
pub fn reference_speed(blades: &Blades, region: Option<&Region>) -> Option<f64> {
    blades.reference_speed.or_else(|| {
        region?
            .boundaries
            .iter()
            .filter_map(|b| match b.kind {
                BoundaryKind::Inlet { speed, .. } if speed > 0.0 => Some(speed),
                _ => None,
            })
            .reduce(f64::max)
    })
}

/// The loads of a rotor on the fluid: the force along its axis (N, downstream positive) and
/// the torque about it in the sense the rotor turns (N·m).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct RotorLoads {
    pub axial: f64,
    pub torque: f64,
}

/// The figures a rotor reports: its thrust, torque and power, and with a free-stream speed its
/// coefficients (see the module documentation). `kind` is what it does, `radius` its tip radius
/// (m), `omega` its rotation speed (rad/s), `rho` the fluid's density, `speed` the free-stream
/// speed, `loads` its loads on the fluid; `suffix` follows every label (", revolution
/// average").
pub fn rotor_report(kind: RotorKind, radius: f64, omega: f64, rho: f64, speed: Option<f64>, loads: RotorLoads, suffix: &str) -> Vec<(String, f64, &'static str)> {
    // a turbine is pushed downstream and drives its shaft; a propeller pushes the fluid
    // downstream and is driven
    let sigma = kind.sigma();
    let (thrust, torque) = (-sigma * loads.axial, -sigma * loads.torque);
    let power = omega * torque;
    let row = |label: &str, v: f64, unit: &'static str| (format!("{label}{suffix}"), v, unit);
    let mut v = vec![row("Thrust", thrust, "N"), row("Torque", torque, "N·m"), row("Power", power, "W")];
    let Some(u) = speed.filter(|u| *u > 0.0) else { return v };
    match kind {
        RotorKind::Propeller => {
            let (n, d) = (omega / (2.0 * PI), 2.0 * radius);
            let (j, kt, kq) = (u / (n * d), thrust / (rho * n * n * d.powi(4)), torque / (rho * n * n * d.powi(5)));
            v.push(row("Advance ratio J", j, ""));
            v.push(row("Thrust coefficient KT", kt, ""));
            v.push(row("Torque coefficient KQ", kq, ""));
            if kq.abs() > 1e-12 {
                v.push(row("Open-water efficiency", j * kt / (2.0 * PI * kq), ""));
            }
        }
        RotorKind::Turbine => {
            let q = 0.5 * rho * u * u * PI * radius * radius;
            v.push(row("Tip speed ratio", omega * radius / u, ""));
            v.push(row("Thrust coefficient CT", thrust / q, ""));
            v.push(row("Power coefficient CP", power / (q * u), ""));
        }
    }
    v
}

/// The loading of a stretch of a rotor's blades along the radius.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SpanRow {
    /// Middle and length of the stretch, m.
    pub r: f64,
    pub dr: f64,
    /// Force of all blades on the fluid along the axis per unit radius (N/m, downstream
    /// positive), and their torque on it about the axis per unit radius, in the sense the rotor
    /// turns (N·m/m).
    pub axial: f64,
    pub torque: f64,
    /// Angle of attack and inflow angle (degrees), loss factor, lift and drag coefficients:
    /// averages along the stretch.
    pub alpha: f64,
    pub phi: f64,
    pub loss: f64,
    pub cl: f64,
    pub cd: f64,
    /// Somewhere along the stretch α lay beyond the polar.
    pub beyond: bool,
}

impl SpanRow {
    /// The weighted average of `rows` (weight, row), lengths included; `beyond` if any has it.
    pub fn mean(rows: impl IntoIterator<Item = (f64, SpanRow)>) -> SpanRow {
        let mut m = SpanRow::default();
        let mut total = 0.0;
        for (w, r) in rows {
            total += w;
            m.r += w * r.r;
            m.dr += w * r.dr;
            m.axial += w * r.axial;
            m.torque += w * r.torque;
            m.alpha += w * r.alpha;
            m.phi += w * r.phi;
            m.loss += w * r.loss;
            m.cl += w * r.cl;
            m.cd += w * r.cd;
            m.beyond |= r.beyond;
        }
        if total > 0.0 {
            let b = m.beyond;
            m = SpanRow {
                r: m.r / total,
                dr: m.dr / total,
                axial: m.axial / total,
                torque: m.torque / total,
                alpha: m.alpha / total,
                phi: m.phi / total,
                loss: m.loss / total,
                cl: m.cl / total,
                cd: m.cd / total,
                beyond: b,
            };
        }
        m
    }
}

/// The blades' loading between radii `r0` and `r1` (m) in the flow `axial`, `tangential` (m/s,
/// held along the stretch): `blades.count` blades on a rotor of `size` turning at `omega`
/// (rad/s) in fluid of density `rho`, integrated at [`SPAN_POINTS`] points.
#[allow(clippy::too_many_arguments)] // the rotor, the stretch and its flow, as the formulas name them
pub fn span_load(blades: &Blades, size: &RotorSize, omega: f64, rho: f64, r0: f64, r1: f64, axial: f64, tangential: f64) -> SpanRow {
    let dr = (r1 - r0) / SPAN_POINTS as f64;
    let b = blades.count as f64;
    let rows = (0..SPAN_POINTS).map(|k| {
        let r = r0 + (k as f64 + 0.5) * dr;
        let st = blades.station(r / size.tip);
        let l = blades.load_on_a_disk(&st, &SectionFlow { r, omega, axial, tangential, rho }, size);
        let row = SpanRow {
            r,
            dr: r1 - r0,
            axial: b * l.axial,
            torque: b * l.tangential * r,
            alpha: l.alpha,
            phi: l.phi.to_degrees(),
            loss: l.loss,
            cl: l.cl,
            cd: l.cd,
            beyond: l.beyond,
        };
        (1.0, row)
    });
    SpanRow::mean(rows)
}

/// The lines of a rotor's spanwise loading table for the run's output: a header naming `zone`
/// and `what` the figures are, then a row per stretch of `rows` (merged to at most
/// [`TABLE_ROWS`]) for a rotor of `kind` with tip radius `radius`: r/R, dT/dr (N/m), dQ/dr
/// (N·m/m), α and φ (degrees), the loss factor F, C_L and C_D.
pub fn span_table(zone: &str, what: &str, kind: RotorKind, radius: f64, rows: &[SpanRow]) -> Vec<String> {
    if rows.is_empty() {
        return vec![];
    }
    let sigma = kind.sigma();
    let per = rows.len().div_ceil(TABLE_ROWS);
    let mut lines = vec![format!("Zone {zone}: loading along the blades, {what} (r/R, dT/dr N/m, dQ/dr N·m/m, α °, φ °, F, CL, CD):")];
    for group in rows.chunks(per) {
        // lengths weigh the merged stretches
        let m = SpanRow::mean(group.iter().map(|r| (r.dr, *r)));
        lines.push(format!(
            "  {:.3}  {}  {}  {:.2}  {:.2}  {:.3}  {:.3}  {:.4}{}",
            m.r / radius,
            fig(-sigma * m.axial),
            fig(-sigma * m.torque),
            m.alpha,
            m.phi,
            m.loss,
            m.cl,
            m.cd,
            if m.beyond { "  (α beyond the polar)" } else { "" }
        ));
    }
    lines
}

/// `x` to four significant digits.
fn fig(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    if x.abs() >= 1e6 || x.abs() < 1e-3 {
        return format!("{x:.3e}");
    }
    let digits = (3 - x.abs().log10().floor() as i32).max(0) as usize;
    format!("{x:.digits$}")
}

/// The warnings about a rotor's blades and the run so far: `what` names it ("blade-element disk
/// \"Rotor\""), `rows` its latest loading along the radius (`radius` its tip radius), `speed`
/// its free-stream speed. α beyond the polars, the thin-aerofoil default, Shen's correction
/// without a free-stream speed.
pub fn blade_warnings(what: &str, blades: &Blades, radius: f64, speed: Option<f64>, rows: &[SpanRow]) -> Vec<String> {
    let mut v = vec![];
    let out: Vec<&SpanRow> = rows.iter().filter(|r| r.beyond).collect();
    if let (Some(first), Some(last)) = (out.first(), out.last()) {
        let (lo, hi) = out.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), r| (a.min(r.alpha), b.max(r.alpha)));
        let table = match blades.alpha_range() {
            Some((a, b)) => format!("its polars cover {a}° to {b}°"),
            None => format!("the thin-aerofoil default holds to ±{}°", fluidcraft_case::blades::THIN_AEROFOIL_RANGE),
        };
        let place = if last.r - first.r < 1e-9 * radius {
            format!("at r/R = {:.2}", first.r / radius)
        } else {
            format!("between r/R = {:.2} and {:.2}", first.r / radius, last.r / radius)
        };
        let alpha = if hi - lo < 0.05 { format!("{lo:.1}°") } else { format!("{lo:.1}° to {hi:.1}°") };
        v.push(format!(
            "{what}: {place} the angle of attack ({alpha}) {BEYOND_POLARS} ({table}), so the lift and drag are held at the table's ends there: extend the polars (post-stall data), or check the pitch, the rotation rate and its sense"
        ));
    }
    if blades.uses_default_polar() {
        v.push(format!(
            "{what}: the blade has no polars, so its sections take thin-aerofoil theory (C_L = 2π α, C_D = {THIN_AEROFOIL_CD}): no camber, no stall and a guessed drag; give the sections' measured polars for loads to trust"
        ));
    }
    if blades.tip_loss == TipLoss::Shen && speed.is_none() {
        v.push(format!(
            "{what}: Shen's tip correction needs the free-stream speed for the tip speed ratio, and the region has no inlet to take it from, so Prandtl's factor is used: give the blades' reference speed"
        ));
    }
    v
}

/// The warning when the blade's table starts well outside the hub (`hub`, m) of a rotor of tip
/// radius `radius`: its first section is held down to the hub.
pub fn root_warning(what: &str, blades: &Blades, hub: f64, radius: f64) -> Option<String> {
    let root = blades.sections.first()?.r * radius;
    (root - hub > 0.05 * radius).then(|| {
        format!(
            "{what}: the blade's table starts at r/R = {:.2}, outside the hub (r/R = {:.2}), and its first section is held down to the hub, where it pushes too: set the hub radius to where the blade starts",
            root / radius,
            hub / radius
        )
    })
}

/// An annulus of the disk: its radii (m), its cells (indices into the disk's), their volume
/// (m³) and Σ r V (m⁴).
#[derive(Clone, Debug)]
struct Annulus {
    r0: f64,
    r1: f64,
    cells: Vec<usize>,
    volume: f64,
    moment: f64,
}

/// The disk's cells cut into `n` annuli of equal width between its hub and tip; an annulus
/// without a cell centre is merged into the next one out (the outermost into the last one
/// with cells), so the whole span keeps its force.
fn annuli(d: &DiskCells, n: usize) -> Vec<Annulus> {
    let (inner, outer) = (d.hub, d.radius);
    let w = (outer - inner) / n as f64;
    let mut members: Vec<Vec<usize>> = vec![vec![]; n];
    for (k, &r) in d.r.iter().enumerate() {
        let j = ((r - inner) / w).floor().clamp(0.0, (n - 1) as f64) as usize;
        members[j].push(k);
    }
    let mut out: Vec<Annulus> = vec![];
    let mut start = inner;
    for (j, cells) in members.into_iter().enumerate() {
        if cells.is_empty() {
            continue;
        }
        let end = inner + (j + 1) as f64 * w;
        let volume = cells.iter().map(|&k| d.vol[k]).sum();
        let moment = cells.iter().map(|&k| d.r[k] * d.vol[k]).sum();
        out.push(Annulus { r0: start, r1: end, cells, volume, moment });
        start = end;
    }
    if let Some(last) = out.last_mut() {
        last.r1 = outer;
    }
    out
}

/// A propeller disk on its blade elements: [`fluidcraft_case::zones::ActuatorDisk`] in mode
/// [`fluidcraft_case::zones::DiskMode::BladeElement`] as a [`MomentumSource`].
pub struct BladeDisk {
    name: String,
    blades: Blades,
    cells: DiskCells,
    rho: f64,
    omega: f64,
    size: RotorSize,
    speed: Option<f64>,
    annuli: Vec<Annulus>,
    /// Each cell's direction of motion (unit, zero on the axis).
    motion: Vec<V3>,
    /// Kinematic force per cell (m/s²) of the latest evaluation.
    force: Vec<V3>,
    /// The latest loading of each annulus, and the rotor's loads.
    rows: Vec<SpanRow>,
    loads: RotorLoads,
    built: Vec<String>,
}

impl BladeDisk {
    /// The disk of zone `name` (shape `shape`, cells `cells`, settings `disk`) on mesh `m` in
    /// fluid of density `rho`; `region` gives the free-stream speed when the blades do not, and
    /// its inlets and outlets are checked for their distance.
    pub fn build(name: &str, shape: &ZoneShape, disk: &ActuatorDisk, cells: &[usize], m: &FvMesh, region: Option<&Region>, rho: f64) -> Result<BladeDisk, BuildError> {
        let fail = |message: &str, hint: &str| BuildError { message: message.into(), hint: hint.into() };
        let blades =
            disk.blades.clone().ok_or_else(|| fail("a disk on its blade elements needs its blades", "give the blades (sections and polars), or start from a published rotor"))?;
        if let Some(p) = fluidcraft_case::blades::disk_problem(disk) {
            return Err(fail(&p, "fix the disk's blades"));
        }
        let d = DiskCells::new(m, shape, disk.hub_radius, cells)?;
        let (_, across) = d.cell_sizes(m);
        let n = ((d.radius - d.hub) / across).round().clamp(1.0, MOST_ANNULI as f64) as usize;
        let annuli = annuli(&d, n);
        let what = format!("blade-element disk \"{name}\"");
        let mut built = crate::actuator_disk::mesh_warnings(&what, &d, m, region, true);
        built.extend(root_warning(&what, &blades, d.hub, d.radius));
        let omega = disk.rps() * 2.0 * PI;
        let speed = reference_speed(&blades, region);
        let size = RotorSize { tip: d.radius, hub: d.hub, tsr: speed.map(|u| omega * d.radius / u) };
        let sense = disk.rotation.sign();
        let motion = d.tangent.iter().map(|t| scale(*t, sense)).collect();
        let force = vec![[0.0; 3]; d.cells.len()];
        let rows = vec![SpanRow::default(); annuli.len()];
        Ok(BladeDisk { name: name.into(), blades, cells: d, rho, omega, size, speed, annuli, motion, force, rows, loads: RotorLoads::default(), built })
    }

    /// The rotor's loads on the fluid at the latest evaluation.
    pub fn loads(&self) -> RotorLoads {
        self.loads
    }

    /// The loading of each annulus at the latest evaluation, from the hub out.
    pub fn rows(&self) -> &[SpanRow] {
        &self.rows
    }

    /// The cells the force acts on.
    pub fn cells(&self) -> &DiskCells {
        &self.cells
    }
}

impl MomentumSource for BladeDisk {
    fn name(&self) -> &str {
        &self.name
    }

    fn prepare(&mut self, ctx: &SourceContext) {
        let d = &self.cells;
        let a = d.axis;
        let velocity = |k: usize| -> V3 { std::array::from_fn(|i| ctx.u[i].cells[d.cells[k]]) };
        let mut loads = RotorLoads::default();
        for (j, an) in self.annuli.iter().enumerate() {
            let load = |vx: f64, vt: f64| span_load(&self.blades, &self.size, self.omega, self.rho, an.r0, an.r1, vx, vt);
            let len = an.r1 - an.r0;
            // the torque is spread by r V over the annulus' cells, so it integrates exactly
            let spread = if an.moment > 0.0 { 1.0 / an.moment } else { 0.0 };
            let row = match self.blades.sampling {
                Sampling::Annulus => {
                    let (mut vx, mut vt) = (0.0, 0.0);
                    for &k in &an.cells {
                        let u = velocity(k);
                        vx += d.vol[k] * dot(u, a);
                        vt += d.vol[k] * dot(u, self.motion[k]);
                    }
                    let row = load(vx / an.volume, vt / an.volume);
                    for &k in &an.cells {
                        let (fa, ft) = (row.axial * len / an.volume, row.torque * len * spread);
                        self.force[k] = std::array::from_fn(|i| (fa * a[i] + ft * self.motion[k][i]) / self.rho);
                    }
                    if spread == 0.0 {
                        SpanRow { torque: 0.0, ..row }
                    } else {
                        row
                    }
                }
                Sampling::Cell => {
                    let mut each = Vec::with_capacity(an.cells.len());
                    let mut torque = 0.0;
                    for &k in &an.cells {
                        let u = velocity(k);
                        let row = load(dot(u, a), dot(u, self.motion[k]));
                        let (fa, ft) = (row.axial * len / an.volume, row.torque * len * spread);
                        self.force[k] = std::array::from_fn(|i| (fa * a[i] + ft * self.motion[k][i]) / self.rho);
                        torque += row.torque * d.r[k] * d.vol[k] * spread;
                        each.push((d.vol[k], row));
                    }
                    // the annulus' force is its cells' average by volume, its torque by r V
                    SpanRow { torque, ..SpanRow::mean(each) }
                }
            };
            loads.axial += row.axial * len;
            loads.torque += row.torque * len;
            self.rows[j] = row;
        }
        self.loads = loads;
    }

    fn add(&self, _ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        for (k, &c) in self.cells.cells.iter().enumerate() {
            su[c] += self.force[k][i];
        }
    }

    fn report(&self, _ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        rotor_report(self.blades.kind, self.cells.radius, self.omega, self.rho, self.speed, self.loads, "")
    }

    fn warnings(&self) -> Vec<String> {
        let mut v = self.built.clone();
        v.extend(blade_warnings(&format!("blade-element disk \"{}\"", self.name), &self.blades, self.cells.radius, self.speed, &self.rows));
        v
    }

    fn force_field(&self) -> Option<&'static str> {
        Some("Propeller force")
    }

    fn table(&self) -> Vec<String> {
        span_table(&self.name, "averaged around the disk", self.blades.kind, self.cells.radius, &self.rows)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Bc, ScalarField};
    use fluidcraft_case::blades::{BladeSection, Polar, PolarPoint};
    use fluidcraft_case::zones::{DiskMode, Rotation};
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::geom::{cross, sub};

    /// A blade of chord 0.1 R and twist 10° from r/R = 0.2 to the tip, C_L = 0.1 α°, C_D = 0.01.
    pub(crate) fn blades(kind: RotorKind, tip_loss: TipLoss) -> Blades {
        let polar =
            Polar { name: "Flat".into(), rows: vec![PolarPoint { alpha: -20.0, cl: -2.0, cd: 0.01 }, PolarPoint { alpha: 20.0, cl: 2.0, cd: 0.01 }], source: String::new() };
        Blades {
            count: 3,
            kind,
            sections: vec![BladeSection { r: 0.2, chord: 0.1, twist: 10.0, aerofoil: String::new() }, BladeSection { r: 1.0, chord: 0.1, twist: 10.0, aerofoil: String::new() }],
            polars: vec![polar],
            tip_loss,
            ..Blades::default()
        }
    }

    fn disk(kind: RotorKind, sampling: Sampling, rotation: Rotation) -> ActuatorDisk {
        let mut b = blades(kind, TipLoss::Prandtl);
        b.sampling = sampling;
        b.reference_speed = Some(1.0);
        ActuatorDisk { mode: DiskMode::BladeElement, rpm: 60.0, hub_radius: 0.15, rotation, blades: Some(b), ..Default::default() }
    }

    /// The force `s` puts on the fluid (ρ = rho): along `axis` and its torque about the
    /// centre in the sense `sense`.
    fn integrals(s: &dyn MomentumSource, m: &FvMesh, rho: f64, centre: V3, axis: V3, sense: f64, u: &[ScalarField; 3]) -> (f64, f64) {
        let n = m.n_cells();
        let ctx = SourceContext { mesh: m, u, flux: &[], nu: 1e-6, time: None };
        let f: Vec<Vec<f64>> = (0..3)
            .map(|i| {
                let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
                s.add(&ctx, i, &mut su, &mut sp);
                su
            })
            .collect();
        let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
        let (mut axial, mut torque) = (0.0, 0.0);
        for c in 0..n {
            let fc: V3 = std::array::from_fn(|i| rho * f[i][c] * vol[c]);
            axial += dot(fc, axis);
            torque += sense * dot(cross(sub(cc[c], centre), fc), axis);
        }
        (axial, torque)
    }

    #[test]
    fn the_disks_force_integrates_to_its_reported_thrust_and_torque() {
        let m = FvMesh::new(BlockMesh::new([16, 16, 16], [-1.0; 3], [1.0; 3]).build().unwrap());
        let rho = 1000.0;
        // an oblique axis, off the mesh's lines, so cells are cut at every radius
        let axis = fluidcraft_case::setup::unit([1.0, 0.4, -0.3]).unwrap();
        let centre = [0.05, -0.02, 0.03];
        let shape = ZoneShape::Cylinder { centre, axis, radius: 0.8, length: 0.4 };
        let cells = crate::sources::cells_in(&m, &shape);
        // a uniform flow along the axis with a little swirl and a cross flow
        let u0 = [0.9 * axis[0] + 0.1, 0.9 * axis[1] - 0.2, 0.9 * axis[2]];
        let u = u0.map(|v| ScalarField::uniform(&m, "u", v, Bc::ZeroGradient));
        let ctx = SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: None };
        for kind in RotorKind::ALL {
            for sampling in Sampling::ALL {
                for rotation in Rotation::ALL {
                    let d = disk(kind, sampling, rotation);
                    let mut s = BladeDisk::build("Rotor", &shape, &d, &cells, &m, None, rho).unwrap();
                    s.prepare(&ctx);
                    let l = s.loads();
                    assert!(l.axial.abs() > 1.0 && l.torque.abs() > 0.1, "{kind:?} {sampling:?}: {l:?}");
                    let (axial, torque) = integrals(&s, &m, rho, centre, axis, rotation.sign(), &u);
                    assert!((axial - l.axial).abs() < 1e-9 * l.axial.abs(), "{kind:?} {sampling:?} {rotation:?}: {axial} vs {}", l.axial);
                    assert!((torque - l.torque).abs() < 1e-9 * l.torque.abs(), "{kind:?} {sampling:?} {rotation:?}: {torque} vs {}", l.torque);
                    // the report's thrust and torque are the rotor's: a turbine is pushed
                    // downstream and driven, a propeller pushes the fluid downstream
                    let r = s.report(&ctx);
                    let get = |what: &str| r.iter().find(|x| x.0 == what).unwrap().1;
                    assert_eq!(get("Thrust"), -kind.sigma() * l.axial);
                    assert!((get("Power") - 2.0 * PI * get("Torque")).abs() < 1e-9 * get("Power").abs());
                    match kind {
                        RotorKind::Turbine => assert!(l.axial < 0.0 && get("Power coefficient CP").is_finite()),
                        RotorKind::Propeller => assert!(get("Advance ratio J") > 0.0),
                    }
                }
            }
        }
    }

    #[test]
    fn an_even_flow_loads_each_annulus_as_the_hand_formula() {
        // a flow along the axis at 1 m/s through a disk turning at 2π rad/s: each annulus takes
        // B ∫ f dr of its sections at V_x = 1, V_t = Ω r (no swirl yet)
        let m = FvMesh::new(BlockMesh::new([4, 24, 24], [-0.1, -1.0, -1.0], [0.1, 1.0, 1.0]).build().unwrap());
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.9, length: 0.2 };
        let cells = crate::sources::cells_in(&m, &shape);
        let mut d = disk(RotorKind::Turbine, Sampling::Annulus, Rotation::Clockwise);
        d.blades.as_mut().unwrap().tip_loss = TipLoss::None;
        let mut s = BladeDisk::build("Rotor", &shape, &d, &cells, &m, None, 1.2).unwrap();
        let u = [1.0, 0.0, 0.0].map(|v| ScalarField::uniform(&m, "u", v, Bc::ZeroGradient));
        s.prepare(&SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: None });
        let mut total = 0.0;
        for (an, row) in s.annuli.iter().zip(s.rows()) {
            // the hand formula at the annulus' points
            let h = (an.r1 - an.r0) / SPAN_POINTS as f64;
            let mut fx = 0.0;
            for k in 0..SPAN_POINTS {
                let r = an.r0 + (k as f64 + 0.5) * h;
                let phi = (1.0f64).atan2(2.0 * PI * r);
                let alpha = phi.to_degrees() - 10.0;
                // the polar is held at its ends, ±20°
                let cl = (0.1 * alpha).clamp(-2.0, 2.0);
                let w2 = 1.0 + (2.0 * PI * r).powi(2);
                let q = 0.5 * 1.2 * w2 * 0.1 * 0.9;
                fx += -3.0 * q * (cl * phi.cos() + 0.01 * phi.sin()) * h;
            }
            assert!((row.axial * (an.r1 - an.r0) - fx).abs() < 1e-12 * fx.abs().max(1e-9), "{row:?} vs {fx}");
            total += fx;
        }
        // the annuli reach from the hub to the tip
        assert_eq!(s.annuli.first().unwrap().r0, 0.15);
        assert_eq!(s.annuli.last().unwrap().r1, 0.9);
        assert!((s.loads().axial - total).abs() < 1e-9 * total.abs());
        // the table at the end of the run reads one line per annulus (or merged ones)
        let t = s.table();
        assert!(t[0].starts_with("Zone Rotor: loading along the blades") && t.len() <= TABLE_ROWS + 1 && t.len() > 2, "{t:?}");
    }

    #[test]
    fn annuli_without_cells_are_merged_outward() {
        let m = FvMesh::new(BlockMesh::new([2, 8, 8], [-0.1, -1.0, -1.0], [0.1, 1.0, 1.0]).build().unwrap());
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 1.0, length: 0.2 };
        let cells = crate::sources::cells_in(&m, &shape);
        let d = DiskCells::new(&m, &shape, 0.0, &cells).unwrap();
        // 40 annuli of 0.025 m on cells 0.25 m across: most are empty
        let a = annuli(&d, 40);
        assert!(a.len() < 40 && a.len() > 2, "{}", a.len());
        assert_eq!(a[0].r0, 0.0);
        assert_eq!(a.last().unwrap().r1, 1.0);
        for w in a.windows(2) {
            assert_eq!(w[0].r1, w[1].r0);
        }
        assert_eq!(a.iter().map(|x| x.cells.len()).sum::<usize>(), d.cells.len());
        for x in &a {
            assert!(x.cells.iter().all(|&k| d.r[k] >= x.r0 - 1e-12 && (d.r[k] < x.r1 + 1e-12)));
        }
    }

    #[test]
    fn coefficients_are_reported_for_propellers_and_turbines() {
        // a propeller of D = 0.2 m at n = 10 rev/s in water at 1.5 m/s pushing the fluid with
        // 40 N and taking 1.2 N·m: J = 0.75, KT = 40/(1000·100·0.2⁴) = 0.25, KQ = 1.2/(1000·100·0.2⁵)
        // = 0.0375
        let loads = RotorLoads { axial: 40.0, torque: 1.2 };
        let r = rotor_report(RotorKind::Propeller, 0.1, 20.0 * PI, 1000.0, Some(1.5), loads, "");
        let get = |what: &str| r.iter().find(|x| x.0 == what).unwrap().1;
        assert!((get("Advance ratio J") - 0.75).abs() < 1e-12 && (get("Thrust coefficient KT") - 0.25).abs() < 1e-12);
        assert!((get("Torque coefficient KQ") - 0.0375).abs() < 1e-12);
        assert!((get("Open-water efficiency") - 0.75 * 0.25 / (2.0 * PI * 0.0375)).abs() < 1e-12);
        assert!((get("Power") - 20.0 * PI * 1.2).abs() < 1e-9);
        // a turbine of R = 1 m braking air at 10 m/s by 100 N and driven with 10 N·m at 60
        // rad/s: λ = 6, C_T = 100/(½·1.2·100·π), C_P = 600/(½·1.2·1000·π)
        let loads = RotorLoads { axial: -100.0, torque: -10.0 };
        let r = rotor_report(RotorKind::Turbine, 1.0, 60.0, 1.2, Some(10.0), loads, ", revolution average");
        let get = |what: &str| r.iter().find(|x| x.0 == format!("{what}, revolution average")).unwrap().1;
        assert!((get("Tip speed ratio") - 6.0).abs() < 1e-12 && get("Thrust") == 100.0 && get("Torque") == 10.0);
        assert!((get("Thrust coefficient CT") - 100.0 / (60.0 * PI)).abs() < 1e-12);
        assert!((get("Power coefficient CP") - 600.0 / (600.0 * PI)).abs() < 1e-12);
        // without a free-stream speed: thrust, torque and power only
        assert_eq!(rotor_report(RotorKind::Turbine, 1.0, 60.0, 1.2, None, loads, "").len(), 3);
    }

    #[test]
    fn the_disk_warns_about_its_blades() {
        let m = FvMesh::new(BlockMesh::new([4, 24, 24], [-0.1, -1.0, -1.0], [0.1, 1.0, 1.0]).build().unwrap());
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.9, length: 0.2 };
        let cells = crate::sources::cells_in(&m, &shape);
        // no polars, Shen without a speed, a blade starting at 0.2 R on a hub of 0.0: three
        // warnings; a slow rotor in a fast flow puts α beyond the thin-aerofoil range
        let mut d = disk(RotorKind::Propeller, Sampling::Annulus, Rotation::Clockwise);
        d.hub_radius = 0.0;
        let b = d.blades.as_mut().unwrap();
        b.polars.clear();
        b.tip_loss = TipLoss::Shen;
        b.reference_speed = None;
        let mut s = BladeDisk::build("Rotor", &shape, &d, &cells, &m, None, 1.0).unwrap();
        let u = [5.0, 0.0, 0.0].map(|v| ScalarField::uniform(&m, "u", v, Bc::ZeroGradient));
        s.prepare(&SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: None });
        let w = s.warnings().join("\n");
        for expected in ["thin-aerofoil", "Shen's tip correction", "set the hub radius", "beyond the blade's polars"] {
            assert!(w.contains(expected), "{expected}: {w}");
        }
    }
}
