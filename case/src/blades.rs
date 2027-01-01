// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotor blades for the blade-element models of a rotor: the propeller disk whose thrust and
//! torque come from its blade sections ([`crate::zones::DiskMode::BladeElement`], STAR-CCM+'s
//! "Virtual Disk" with the "Blade Element Method", Fluent's "Virtual Blade Model") and the
//! actuator line ([`crate::zones::ActuatorLine`], the "actuator line model" of the research
//! codes). Both take the same [`Blades`]: the number of blades, what the rotor does with the
//! flow (a propeller pushes it, a turbine takes power from it), the blade's chord and twist
//! along the radius, and the lift and drag of its sections (aerofoil or hydrofoil polars).
//!
//! # A blade section in the flow
//!
//! The zone's cylinder is the rotor: its axis **a** points downstream (the way the flow passes
//! through the rotor, for a propeller and a turbine alike), its radius is the tip radius R. A
//! section at radius r moves with the speed Ω r along **e_m** = s **a** × **e_r** (s = +1 when
//! the rotor turns right-handed about **a**, anticlockwise seen from behind). With the flow
//! velocity **u** there the section sees the axial and tangential speeds
//!
//! ```text
//! V_x = u·a,   V_t = Ω r − u·e_m,   W = √(V_x² + V_t²),   φ = atan2(V_x, V_t)
//! ```
//!
//! (the relative velocity and inflow angle of Sørensen & Shen 2002 and Troldborg 2008, eqs.
//! 2.2–2.3), with the velocity the CFD gives at the blade, its own induction included: no
//! induction factors and no momentum balance are needed, the flow solver does that part. The
//! section's angle of attack is
//!
//! ```text
//! α = σ (φ − θ),   θ = twist + pitch
//! ```
//!
//! with σ = +1 for a turbine (its sections' pressure side faces upstream: α = φ − θ as in wind
//! turbine aerodynamics, Hansen 2015, ch. 6) and σ = −1 for a propeller, fan or helicopter rotor
//! (pressure side downstream: α = θ − φ, the propeller's geometric pitch angle less the
//! advance angle, Carlton 2019, ch. 8), so a polar is used at the angles it was measured at in
//! both. The force per unit span that one blade puts on the fluid is the reaction to the lift
//! (across the relative velocity) and the drag (along it):
//!
//! ```text
//! f = −½ ρ W² c F [C_L σ (cos φ a + sin φ e_m) + C_D (sin φ a − cos φ e_m)]
//! ```
//!
//! For a turbine its axial part brakes the flow and its tangential part swirls the wake against
//! the rotation; a propeller pushes the flow downstream and swirls it with the rotation. F is
//! the tip and hub loss below; c the chord.
//!
//! # Tip and hub loss
//!
//! A disk of body forces is a rotor with infinitely many blades; a real rotor's load falls off
//! towards the tip, where the flow passes round it between the blades. Two factors say how much:
//!
//! * Prandtl's factor (Glauert 1935): F = (2/π) acos(exp(−B (R − r) / (2 r |sin φ|)));
//! * or the correction of Shen, Mikkelsen, Sørensen & Bak (2005): F₁ = (2/π) acos(exp(−g B
//!   (R − r) / (2 r |sin φ|))), g = exp(−0.125 (B λ − 21)) + 0.1, λ = Ω R / U∞ the tip speed
//!   ratio, which also takes the force to zero at the tip; it was derived for actuator
//!   disc and line computations as well (Shen, Sørensen & Mikkelsen 2005);
//! * and, if asked, Prandtl's hub loss in the form of the AeroDyn theory manual (Moriarty &
//!   Hansen 2005, eq. 13): F_hub = (2/π) acos(exp(−B (r − R_hub) / (2 R_hub |sin φ|))).
//!
//! Along an actuator line, which leaves its own vortices in the flow, the force is multiplied by
//! the factor ([`Blades::load`]).
//!
//! A disk's flow is the mean round the turn, and there Prandtl's factor is taken as Glauert meant
//! it ([`Blades::load_on_a_disk`]): the velocity that a blade's lift induces is, averaged round the
//! turn, F times the one at the blade itself. The mean one follows from the lift by the momentum of
//! the annulus, w = B f_L / (4π r ρ |V_x|) (half of what the flow has gained far behind it), so the
//! blade meets the disk's velocity and (1/F − 1) w more. That is across the blade's relative
//! velocity, as the lift is, so it takes the angle δ off the angle of attack, and W cos δ is left of
//! the relative velocity W:
//!
//! ```text
//! sin δ / cos² δ = (1/F − 1) B c C_L(α − δ) / (8π r s),   s = |sin φ|
//! ```
//!
//! In still air, where a propeller starts, V_x is nothing at first and the momentum's w has no
//! bound. A rotor that hovers in it ends with V_x = w = √(B f_L/(4π r ρ)), so no less than that is
//! taken for |V_x|: s is at least ½ cos δ √(B c |C_L|/(2π r)). A turbine's blades come there where
//! they would stop more than half of the stream, which momentum theory does not hold for either.
//!
//! The lift goes to zero at the tip and turns with the flow that the blade meets, and the drag
//! stays. A force multiplied by F keeps the disk's direction and loses the drag, so a turbine takes
//! too much power (Pirrung & van der Laan 2018). On the wind turbine of `fv-blade-ntnu-bt1` that was
//! 8 % at its design point, 17 % at a third more speed and 43 % at two thirds more. Shen's factor
//! was derived for the force, and multiplies it on a disk too.
//!
//! # Sections and polars
//!
//! The blade is a table along the radius ([`BladeSection`]: r/R, chord/R, twist and the name of
//! the section's polar), linear between rows and held at the end rows beyond them, so a table
//! of aerodynamic node centres (as the NREL 5-MW's) reaches from the hub to the tip. A polar
//! ([`Polar`]) is C_L and C_D against α, linear between rows and held at its end rows beyond
//! them (the run warns when α leaves the table). Between two sections with different polars the
//! coefficients are blended linearly in r. A section without a polar name uses the blade's
//! first polar; a blade without polars uses thin-aerofoil theory, C_L = 2π α (α in radians) and
//! a fixed C_D = [`THIN_AEROFOIL_CD`], which is flagged as a default wherever it is used: it
//! knows no camber and no stall, so the run warns beyond |α| = [`THIN_AEROFOIL_RANGE`].
//!
//! Sweep, cone, the Reynolds-number dependence of the polars and rotational augmentation are
//! not modelled (give polars measured or corrected for the rotor's Reynolds number).
//!
//! # Sources
//!
//! * Glauert, H. (1935), Airplane propellers, in Durand, W. F. (ed.), Aerodynamic Theory,
//!   vol. IV, division L, Springer, 169–360 (blade-element theory; Prandtl's tip-loss factor).
//! * Sørensen, J. N. & Shen, W. Z. (2002), Numerical modeling of wind turbine wakes, Journal of
//!   Fluids Engineering 124(2), 393–399.
//! * Troldborg, N. (2008), Actuator line modeling of wind turbine wakes, PhD thesis, Technical
//!   University of Denmark (eqs. 2.2–2.4).
//! * Shen, W. Z., Mikkelsen, R., Sørensen, J. N. & Bak, C. (2005), Tip loss corrections for
//!   wind turbine computations, Wind Energy 8(4), 457–475.
//! * Shen, W. Z., Sørensen, J. N. & Mikkelsen, R. (2005), Tip loss correction for
//!   actuator/Navier–Stokes computations, Journal of Solar Energy Engineering 127(2), 209–213.
//! * Pirrung, G. R. & van der Laan, M. P. (2018), A simple improvement of a tip loss model for
//!   actuator disc and actuator line simulations, Wind Energy Science Discussions,
//!   doi:10.5194/wes-2018-59 (later in Wind Energy 23(4), 1154–1163, 2020).
//! * Moriarty, P. J. & Hansen, A. C. (2005), AeroDyn theory manual, NREL/TP-500-36881 (hub
//!   loss, eq. 13).
//! * Hansen, M. O. L. (2015), Aerodynamics of Wind Turbines, 3rd ed., Routledge, ch. 6.
//! * Carlton, J. (2019), Marine Propellers and Propulsion, 4th ed., Butterworth-Heinemann,
//!   ch. 8 (blade-element theory of propellers).
//! * Abbott, I. H. & von Doenhoff, A. E. (1959), Theory of Wing Sections, Dover (thin-aerofoil
//!   theory; section drag of smooth aerofoils).

use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// The drag coefficient of the thin-aerofoil default: a round figure between the drag of smooth
/// NACA sections at Reynolds numbers of millions (about 0.005 to 0.008 near their design lift,
/// Abbott & von Doenhoff 1959) and of model rotors at 10⁵ (0.02 and more).
pub const THIN_AEROFOIL_CD: f64 = 0.01;
/// Beyond this angle of attack (degrees, either way) the thin-aerofoil default is past where
/// common aerofoils stall, which it does not know.
pub const THIN_AEROFOIL_RANGE: f64 = 10.0;
/// The words of a run's warning that a rotor's angle of attack left its polars somewhere along
/// the blade (the advisor finds them in the run's notes).
pub const BEYOND_POLARS: &str = "lies beyond the blade's polars";

/// What a rotor does with the flow, which sets the side of the rotor plane its sections'
/// pressure side faces.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RotorKind {
    /// Driven by its shaft, it pushes the flow downstream: a ship or aircraft propeller, a fan,
    /// a helicopter rotor or a drone's rotor. α = θ − φ.
    #[default]
    Propeller,
    /// Driven by the flow, it takes power from it: a wind or tidal turbine. α = φ − θ.
    Turbine,
}

impl RotorKind {
    pub const ALL: [RotorKind; 2] = [RotorKind::Propeller, RotorKind::Turbine];

    pub fn id(self) -> &'static str {
        match self {
            RotorKind::Propeller => "propeller",
            RotorKind::Turbine => "turbine",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            RotorKind::Propeller => "Propeller, fan or rotor (pushes the flow)",
            RotorKind::Turbine => "Turbine (takes power from the flow)",
        }
    }

    /// σ in α = σ (φ − θ): +1 for a turbine, −1 for a propeller.
    pub fn sigma(self) -> f64 {
        match self {
            RotorKind::Propeller => -1.0,
            RotorKind::Turbine => 1.0,
        }
    }
}

/// How the load falls off towards the tip of a rotor with a finite number of blades.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum TipLoss {
    /// No correction: the sections' forces as the polars give them up to the tip.
    None,
    /// Prandtl's tip-loss factor (Glauert 1935).
    #[default]
    Prandtl,
    /// The correction of Shen et al. (2005), which also takes the force to zero at the tip; it
    /// needs the free-stream speed for the tip speed ratio.
    Shen,
}

impl TipLoss {
    pub const ALL: [TipLoss; 3] = [TipLoss::None, TipLoss::Prandtl, TipLoss::Shen];

    pub fn id(self) -> &'static str {
        match self {
            TipLoss::None => "none",
            TipLoss::Prandtl => "prandtl",
            TipLoss::Shen => "shen",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            TipLoss::None => "None",
            TipLoss::Prandtl => "Prandtl (Glauert 1935)",
            TipLoss::Shen => "Shen et al. (2005)",
        }
    }
}

/// Which velocity the sections of a blade-element disk see.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Sampling {
    /// The velocity averaged around each annulus of the disk: an even inflow (open water, a
    /// wind turbine in a uniform wind).
    #[default]
    Annulus,
    /// Each cell's own velocity: an uneven inflow, a propeller behind a hull or a turbine in a
    /// sheared wind, where a blade's load changes as it turns.
    Cell,
}

impl Sampling {
    pub const ALL: [Sampling; 2] = [Sampling::Annulus, Sampling::Cell];

    pub fn id(self) -> &'static str {
        match self {
            Sampling::Annulus => "annulus",
            Sampling::Cell => "cell",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Sampling::Annulus => "Averaged around each annulus (even inflow)",
            Sampling::Cell => "Cell by cell (uneven inflow, behind a hull)",
        }
    }
}

/// One row of a blade's table along its radius.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct BladeSection {
    /// Radius over the tip radius, r/R.
    pub r: f64,
    /// Chord over the tip radius, c/R.
    pub chord: f64,
    /// Twist, degrees: the angle between the section's chord and the plane of rotation, which
    /// with the blade's pitch is the section's pitch angle θ. A propeller of pitch P has θ =
    /// atan(P / (2π r)).
    pub twist: f64,
    /// The name of the section's polar among the blade's; empty: the blade's first polar (or
    /// the thin-aerofoil default when the blade has none).
    #[serde(default)]
    pub aerofoil: String,
}

/// One row of a polar.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PolarPoint {
    /// Angle of attack, degrees.
    pub alpha: f64,
    /// Lift coefficient C_L.
    pub cl: f64,
    /// Drag coefficient C_D.
    pub cd: f64,
}

/// The lift and drag coefficients of an aerofoil (or hydrofoil) section against its angle of
/// attack ("airfoil polar", "lift and drag table").
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Polar {
    pub name: String,
    /// Rows of α (degrees, increasing), C_L and C_D.
    #[serde(default)]
    pub rows: Vec<PolarPoint>,
    /// Where the numbers come from (a report's table, a measurement, a panel code), for the
    /// record; empty when not said.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub source: String,
}

impl Polar {
    /// C_L and C_D at `alpha` (degrees): linear between rows, the end row's beyond them; and
    /// whether `alpha` lies within the table. None without rows.
    pub fn at(&self, alpha: f64) -> Option<(f64, f64, bool)> {
        let (first, last) = (self.rows.first()?, self.rows.last()?);
        if alpha <= first.alpha {
            return Some((first.cl, first.cd, alpha >= first.alpha));
        }
        if alpha >= last.alpha {
            return Some((last.cl, last.cd, alpha <= last.alpha));
        }
        let k = self.rows.partition_point(|p| p.alpha <= alpha).clamp(1, self.rows.len() - 1);
        let (a, b) = (&self.rows[k - 1], &self.rows[k]);
        let t = (alpha - a.alpha) / (b.alpha - a.alpha);
        Some((a.cl + t * (b.cl - a.cl), a.cd + t * (b.cd - a.cd), true))
    }

    /// The range of angles of attack the table covers, degrees.
    pub fn range(&self) -> Option<(f64, f64)> {
        Some((self.rows.first()?.alpha, self.rows.last()?.alpha))
    }

    fn problem(&self) -> Option<String> {
        let what = format!("polar \"{}\"", self.name);
        if self.rows.len() < 2 {
            let from = if self.source.is_empty() { String::new() } else { format!(" ({})", self.source) };
            return Some(format!("{what} needs at least two rows of angle of attack, lift and drag coefficient{from}"));
        }
        let mut last = f64::NEG_INFINITY;
        for p in &self.rows {
            if !(p.alpha.is_finite() && p.cl.is_finite() && p.cd.is_finite()) {
                return Some(format!("{what}: its angles of attack, lift and drag coefficients must be numbers"));
            }
            if p.alpha <= last {
                return Some(format!("{what}: the angles of attack must increase from row to row"));
            }
            if p.cd < 0.0 {
                return Some(format!("{what}: a drag coefficient cannot be below zero (α = {}°)", p.alpha));
            }
            last = p.alpha;
        }
        let (lo, hi) = (self.rows[0].alpha, last);
        if lo < -180.0 || hi > 180.0 {
            return Some(format!("{what}: its angles of attack must lie between −180° and 180° (it runs from {lo}° to {hi}°)"));
        }
        None
    }
}

/// A rotor's blades for the blade-element disk and the actuator line: see the module
/// documentation for how a section's force follows from them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Blades {
    /// Number of blades, B.
    pub count: u32,
    /// What the rotor does with the flow: a propeller (fan, helicopter rotor) pushes it, a
    /// turbine takes power from it.
    pub kind: RotorKind,
    /// Collective blade pitch, degrees, added to every section's twist (a turbine's pitch
    /// setting, a controllable-pitch propeller's).
    pub pitch: f64,
    /// The blade along its radius: r/R increasing, from the root to the tip.
    pub sections: Vec<BladeSection>,
    /// The sections' polars, by name.
    pub polars: Vec<Polar>,
    /// How the load falls off towards the tip.
    pub tip_loss: TipLoss,
    /// Prandtl's hub loss too.
    pub hub_loss: bool,
    /// The free-stream speed, m/s, for the tip speed ratio, the coefficients (C_T, C_P; J, KT,
    /// KQ) and Shen's tip correction. None: the speed of the region's fastest inlet.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_speed: Option<f64>,
    /// Blade-element disk only: which velocity its sections see (averaged around each annulus,
    /// or each cell's own).
    pub sampling: Sampling,
}

impl Default for Blades {
    fn default() -> Self {
        Blades {
            count: 3,
            kind: RotorKind::default(),
            pitch: 0.0,
            sections: Vec::new(),
            polars: Vec::new(),
            tip_loss: TipLoss::default(),
            hub_loss: false,
            reference_speed: None,
            sampling: Sampling::default(),
        }
    }
}

/// Where a radius falls in a blade's table: its chord, its pitch angle and the polars to blend.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Station {
    /// Chord over the tip radius, c/R.
    pub chord: f64,
    /// Pitch angle θ = twist + pitch, radians.
    pub theta: f64,
    /// The two neighbouring sections' polars (index into [`Blades::polars`], None for the
    /// thin-aerofoil default) and the weight of the second, 0 to 1.
    pub polars: [Option<usize>; 2],
    pub blend: f64,
}

/// What one blade section feels in the flow, and the force it puts on the fluid.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SectionLoad {
    /// Inflow angle φ between the relative velocity and the plane of rotation, radians.
    pub phi: f64,
    /// Angle of attack α, degrees.
    pub alpha: f64,
    pub cl: f64,
    pub cd: f64,
    /// Tip and hub loss factor F (1: no loss).
    pub loss: f64,
    /// Relative speed W, m/s.
    pub speed: f64,
    /// Force per unit span on the fluid of one blade, N/m: along the axis (downstream positive)
    /// and along the blade's motion.
    pub axial: f64,
    pub tangential: f64,
    /// α lay beyond the section's polar (or past the thin-aerofoil default's range).
    pub beyond: bool,
}

/// What the flow and the rotor's motion are at a blade section.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SectionFlow {
    /// Radius of the section, m.
    pub r: f64,
    /// Rotation speed Ω, rad/s (above 0; the sense is in the direction of motion).
    pub omega: f64,
    /// The flow's velocity along the rotor's axis and along the section's motion, m/s.
    pub axial: f64,
    pub tangential: f64,
    /// Fluid density, kg/m³.
    pub rho: f64,
}

impl SectionFlow {
    /// The square of the flow's speed past the section (m²/s²), and its angle φ with the plane of
    /// rotation (radians).
    fn relative(&self) -> (f64, f64) {
        let across = self.omega * self.r - self.tangential;
        (self.axial * self.axial + across * across, self.axial.atan2(across))
    }
}

/// The rotor around a section: its tip and hub radius (m) and tip speed ratio (for Shen's
/// correction; None when the free-stream speed is not known).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RotorSize {
    pub tip: f64,
    pub hub: f64,
    pub tsr: Option<f64>,
}

/// Prandtl's tip-loss factor (Glauert 1935) of a `blades`-bladed rotor of tip radius `tip` at
/// radius `r` and inflow angle `phi` (radians).
pub fn prandtl_tip(blades: f64, r: f64, tip: f64, phi: f64) -> f64 {
    loss_factor(blades * (tip - r) / (2.0 * r * phi.sin().abs()))
}

/// The tip correction F₁ of Shen, Mikkelsen, Sørensen & Bak (2005) at tip speed ratio `tsr`.
pub fn shen_tip(blades: f64, r: f64, tip: f64, phi: f64, tsr: f64) -> f64 {
    let g = (-0.125 * (blades * tsr - 21.0)).exp() + 0.1;
    loss_factor(g * blades * (tip - r) / (2.0 * r * phi.sin().abs()))
}

/// Prandtl's hub-loss factor in the form of Moriarty & Hansen (2005, eq. 13).
pub fn prandtl_hub(blades: f64, r: f64, hub: f64, phi: f64) -> f64 {
    if hub <= 0.0 {
        return 1.0;
    }
    loss_factor(blades * (r - hub) / (2.0 * hub * phi.sin().abs()))
}

/// (2/π) acos(exp(−f)), 1 when f is infinite (φ = 0) and 0 at f = 0.
fn loss_factor(f: f64) -> f64 {
    if f.is_nan() {
        return 1.0;
    }
    (2.0 / PI) * (-f.max(0.0)).exp().clamp(0.0, 1.0).acos()
}

impl Blades {
    /// What is wrong with the blades, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.count < 1 {
            return Some("a rotor needs at least one blade".into());
        }
        if !self.pitch.is_finite() {
            return Some("the blade pitch must be a number (degrees)".into());
        }
        if self.reference_speed.is_some_and(|u| !(u.is_finite() && u > 0.0)) {
            return Some("the reference (free-stream) speed must be above 0 m/s, or left to the inlet".into());
        }
        if self.sections.len() < 2 {
            return Some("the blade needs at least two sections along its radius (r/R, chord/R, twist), or a published rotor to start from".into());
        }
        let mut last = f64::NEG_INFINITY;
        for (k, s) in self.sections.iter().enumerate() {
            if !(s.r.is_finite() && s.chord.is_finite() && s.twist.is_finite()) {
                return Some(format!("blade section {}: its r/R, chord and twist must be numbers", k + 1));
            }
            if s.r <= last {
                return Some(format!("blade section {} (r/R = {}): the radii must increase from row to row", k + 1, s.r));
            }
            if !(s.r >= 0.0 && s.r <= 1.0) {
                return Some(format!("blade section {} (r/R = {}): r/R must lie between 0 and 1 (the zone's radius is the tip's)", k + 1, s.r));
            }
            if s.chord <= 0.0 && s.r < 1.0 {
                return Some(format!("blade section {} (r/R = {}): the chord must be above 0", k + 1, s.r));
            }
            if s.chord < 0.0 {
                return Some(format!("blade section {} (r/R = {}): the chord cannot be below 0", k + 1, s.r));
            }
            if !s.aerofoil.is_empty() && self.polar_index(&s.aerofoil).is_none() {
                return Some(format!("blade section {} (r/R = {}) names aerofoil \"{}\", which the blade's polars do not include", k + 1, s.r, s.aerofoil));
            }
            last = s.r;
        }
        let mut names = std::collections::HashSet::new();
        for p in &self.polars {
            if p.name.trim().is_empty() {
                return Some("every polar needs a name, which the sections use".into());
            }
            if !names.insert(p.name.as_str()) {
                return Some(format!("two polars are named \"{}\"", p.name));
            }
            if let Some(e) = p.problem() {
                return Some(e);
            }
        }
        None
    }

    /// The index of the polar named `name`.
    pub fn polar_index(&self, name: &str) -> Option<usize> {
        self.polars.iter().position(|p| p.name == name)
    }

    /// The polar of section `s`: its own, the blade's first when it names none, or None for the
    /// thin-aerofoil default.
    fn polar_of(&self, s: &BladeSection) -> Option<usize> {
        if s.aerofoil.is_empty() {
            (!self.polars.is_empty()).then_some(0)
        } else {
            self.polar_index(&s.aerofoil)
        }
    }

    /// Whether some section uses the thin-aerofoil default (no polar at all).
    pub fn uses_default_polar(&self) -> bool {
        self.polars.is_empty() && !self.sections.is_empty()
    }

    /// The blade at `x` = r/R: linear between the sections, the end sections' beyond them.
    pub fn station(&self, x: f64) -> Station {
        let n = self.sections.len();
        let pitch = self.pitch.to_radians();
        let at = |s: &BladeSection| Station { chord: s.chord, theta: s.twist.to_radians() + pitch, polars: [self.polar_of(s); 2], blend: 0.0 };
        match n {
            0 => Station { chord: 0.0, theta: pitch, polars: [None; 2], blend: 0.0 },
            _ if x <= self.sections[0].r => at(&self.sections[0]),
            _ if x >= self.sections[n - 1].r => at(&self.sections[n - 1]),
            _ => {
                let k = self.sections.partition_point(|s| s.r <= x).clamp(1, n - 1);
                let (a, b) = (&self.sections[k - 1], &self.sections[k]);
                let t = (x - a.r) / (b.r - a.r);
                Station {
                    chord: a.chord + t * (b.chord - a.chord),
                    theta: (a.twist + t * (b.twist - a.twist)).to_radians() + pitch,
                    polars: [self.polar_of(a), self.polar_of(b)],
                    blend: t,
                }
            }
        }
    }

    /// C_L and C_D at angle of attack `alpha` (degrees) at station `st`, and whether `alpha`
    /// lies beyond the polars there (or past the thin-aerofoil default's range).
    pub fn coefficients(&self, st: &Station, alpha: f64) -> (f64, f64, bool) {
        let one = |p: Option<usize>| -> (f64, f64, bool) {
            match p.and_then(|i| self.polars.get(i)).and_then(|p| p.at(alpha)) {
                Some(v) => (v.0, v.1, !v.2),
                None => (2.0 * PI * alpha.to_radians(), THIN_AEROFOIL_CD, alpha.abs() > THIN_AEROFOIL_RANGE),
            }
        };
        let a = one(st.polars[0]);
        if st.polars[1] == st.polars[0] || st.blend <= 0.0 {
            return a;
        }
        let b = one(st.polars[1]);
        let t = st.blend;
        ((1.0 - t) * a.0 + t * b.0, (1.0 - t) * a.1 + t * b.1, (t < 1.0 && a.2) || b.2)
    }

    /// The tip and hub loss factor at radius `r` and inflow angle `phi` (radians) of the rotor
    /// `size`. Shen's correction without a tip speed ratio falls back to Prandtl's factor.
    pub fn loss(&self, r: f64, phi: f64, size: &RotorSize) -> f64 {
        let b = self.count as f64;
        let tip = match (self.tip_loss, size.tsr) {
            (TipLoss::None, _) => 1.0,
            (TipLoss::Shen, Some(tsr)) => shen_tip(b, r, size.tip, phi, tsr),
            (TipLoss::Prandtl, _) | (TipLoss::Shen, None) => prandtl_tip(b, r, size.tip, phi),
        };
        let hub = if self.hub_loss { prandtl_hub(b, r, size.hub, phi) } else { 1.0 };
        tip * hub
    }

    /// The angle of attack (degrees, in (−180°, 180°]) at the inflow angle `phi` (radians).
    fn attack(&self, st: &Station, phi: f64) -> f64 {
        let mut alpha = (self.kind.sigma() * (phi - st.theta)).to_degrees();
        alpha -= 360.0 * ((alpha + 180.0) / 360.0).floor();
        if alpha <= -180.0 {
            alpha += 360.0;
        }
        alpha
    }

    /// The load of one blade's section at station `st` in the flow `flow` that the blade itself
    /// meets, on a rotor of `size`: the sections' force times the loss factor.
    pub fn load(&self, st: &Station, flow: &SectionFlow, size: &RotorSize) -> SectionLoad {
        let (w2, phi) = flow.relative();
        self.force(st, flow.rho, w2, phi, size.tip, self.loss(flow.r, phi, size))
    }

    /// The load of one blade's section of a disk, where `flow` is the mean round the turn: the flow
    /// at the blade follows from it by Prandtl's factor (see the module documentation). Shen's
    /// factor multiplies the force.
    pub fn load_on_a_disk(&self, st: &Station, flow: &SectionFlow, size: &RotorSize) -> SectionLoad {
        if self.tip_loss == TipLoss::Shen && size.tsr.is_some() {
            return self.load(st, flow, size);
        }
        let (w2, phi) = flow.relative();
        let sigma = self.kind.sigma();
        let solidity = self.count as f64 * st.chord * size.tip / (2.0 * PI * flow.r);
        // the relation for δ times 4 F s, and F
        let lack = |delta: f64| {
            let own = phi - sigma * delta;
            let loss = self.loss(flow.r, own, size);
            let lift = self.coefficients(st, self.attack(st, own)).0;
            let s = phi.sin().abs().max(0.5 * delta.cos() * (solidity * lift.abs()).sqrt());
            (4.0 * s * loss * delta.sin() / delta.cos().powi(2) - (1.0 - loss) * solidity * lift, loss)
        };
        // δ has the lift's sign: what the relation lacks at 0 it has too much of towards 90°. Between the two the straight line and the middle
        // take turns, so it comes nearer every time and fast at the end.
        let (mut near, mut delta) = ((0.0, lack(0.0).0), 0.0);
        if near.1 != 0.0 && near.1.is_finite() {
            delta = -1.5 * near.1.signum();
            let (mut far, mut turn) = ((delta, lack(delta).0), 0);
            while (far.1 < 0.0) != (near.1 < 0.0) && f64::abs(far.0 - near.0) > 1e-10 {
                delta = if turn % 2 == 0 { near.0 - near.1 * (far.0 - near.0) / (far.1 - near.1) } else { 0.5 * (near.0 + far.0) };
                turn += 1;
                let left = lack(delta).0;
                if left.abs() < 1e-11 {
                    break;
                }
                if (left < 0.0) == (near.1 < 0.0) {
                    near = (delta, left);
                } else {
                    far = (delta, left);
                }
            }
        }
        SectionLoad { loss: lack(delta).1, ..self.force(st, flow.rho, w2 * delta.cos().powi(2), phi - sigma * delta, size.tip, 1.0) }
    }

    /// `share` of the force of one blade's section in fluid of density `rho`, at the square `w2` of the
    /// relative speed and the inflow angle `phi`, on a rotor of radius `tip`.
    fn force(&self, st: &Station, rho: f64, w2: f64, phi: f64, tip: f64, share: f64) -> SectionLoad {
        let sigma = self.kind.sigma();
        let alpha = self.attack(st, phi);
        let (cl, cd, beyond) = self.coefficients(st, alpha);
        let q = 0.5 * rho * w2 * st.chord * tip * share;
        let (s, c) = phi.sin_cos();
        SectionLoad { phi, alpha, cl, cd, loss: share, speed: w2.sqrt(), axial: -q * (sigma * cl * c + cd * s), tangential: -q * (sigma * cl * s - cd * c), beyond }
    }

    /// The blades' solidity B ∫ c dr / (π R²) from `hub` (r/R) to the tip.
    pub fn solidity(&self, hub: f64) -> f64 {
        let n = 200;
        let h = (1.0 - hub) / n as f64;
        let b = self.count as f64;
        (0..n).map(|k| self.station(hub + (k as f64 + 0.5) * h).chord * h).sum::<f64>() * b / PI
    }

    /// The range of angles of attack all the blade's polars cover together (None without
    /// polars: the thin-aerofoil default's ± [`THIN_AEROFOIL_RANGE`]).
    pub fn alpha_range(&self) -> Option<(f64, f64)> {
        let mut r: Option<(f64, f64)> = None;
        for p in &self.polars {
            if let Some((lo, hi)) = p.range() {
                r = Some(r.map_or((lo, hi), |(a, b)| (a.max(lo), b.min(hi))));
            }
        }
        r
    }
}

/// What is wrong with a propeller disk on its blade elements ([`crate::zones::DiskMode::BladeElement`]),
/// if anything.
pub fn disk_problem(d: &crate::zones::ActuatorDisk) -> Option<String> {
    if d.rpm <= 0.0 {
        return Some("a disk on its blade elements needs the rotation rate (rpm)".into());
    }
    match &d.blades {
        None => Some(
            "a disk on its blade elements needs its blades: their number, the sections along the radius (r/R, chord, twist) and their polars, or a published rotor to start from"
                .into(),
        ),
        Some(b) => b.problem(),
    }
}

/// A rotor as one line of forces per blade that turns with the rotor every time step (the
/// actuator line model of Sørensen & Shen 2002): at points along each line the blade sections
/// take their lift and drag at the velocity the flow has there, the rotor's own induction
/// included, and a Gaussian of width ε spreads each point's force over the cells around it
/// (Troldborg 2008). The zone's cylinder is the rotor: its centre the hub's, its axis pointing
/// downstream, its radius the tip's. Transient runs only.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ActuatorLine {
    /// Rotation rate, revolutions per minute (above 0).
    pub rpm: f64,
    /// Which way the rotor turns, seen from behind (from downstream, looking upstream). A wind
    /// turbine turning clockwise seen from upwind turns anticlockwise seen from behind.
    #[serde(default)]
    pub rotation: crate::zones::Rotation,
    /// Radius of the hub, m: the lines run from it to the tip.
    #[serde(default)]
    pub hub_radius: f64,
    /// The blades.
    #[serde(default)]
    pub blades: Blades,
    /// Points along each line. None: about one per cell along the blade, at least
    /// [`LEAST_POINTS`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points: Option<u32>,
    /// Width ε of the Gaussian that spreads each point's force over the cells, m. None: twice
    /// the cell size at the rotor (Troldborg 2008).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub width: Option<f64>,
    /// Where the first blade points at time 0, degrees about the axis from the rotor plane's
    /// upward direction (the vertical z seen in the plane; the x direction when the axis is
    /// vertical), counted the way the rotor turns.
    #[serde(default)]
    pub azimuth: f64,
}

/// The fewest points along an actuator line FluidCraft picks by itself.
pub const LEAST_POINTS: u32 = 20;
/// The automatic Gaussian width of an actuator line, in cells at the rotor (Troldborg 2008,
/// §3.2: 2 cells, where 1.5 left the loading oscillating).
pub const WIDTH_CELLS: f64 = 2.0;

impl ActuatorLine {
    pub fn problem(&self) -> Option<String> {
        if !(self.rpm.is_finite() && self.rpm > 0.0) {
            return Some("an actuator line needs its rotation rate above 0 rpm (the sense is set by the rotation)".into());
        }
        if !(self.hub_radius.is_finite() && self.hub_radius >= 0.0) {
            return Some("the hub radius must be zero or above".into());
        }
        if !self.azimuth.is_finite() {
            return Some("the starting azimuth must be a number (degrees)".into());
        }
        if self.points.is_some_and(|n| n < 2) {
            return Some("an actuator line needs at least two points along each blade (or leave it to FluidCraft)".into());
        }
        if self.width.is_some_and(|w| !(w.is_finite() && w > 0.0)) {
            return Some("the Gaussian width ε must be above 0 m (or left to FluidCraft: two cells)".into());
        }
        self.blades.problem()
    }

    /// Angular speed Ω, rad/s.
    pub fn omega(&self) -> f64 {
        self.rpm * std::f64::consts::TAU / 60.0
    }
}

/// The set-up issues of region `r`'s actuator lines (rule `zone.actuator_line_steady`): they
/// turn with time, so they need transient physics (`transient`). `node` is the region's node.
pub fn issues(r: &crate::setup::Region, transient: bool, node: &crate::NodePath) -> Vec<crate::Issue> {
    let mut v = vec![];
    if transient {
        return v;
    }
    for z in r.zones.iter() {
        if matches!(z.model, crate::zones::ZoneModel::ActuatorLine(_)) {
            v.push(
                crate::Issue::error(
                    node.child("zones").child(&z.name),
                    format!("zone \"{}\" is an actuator line, whose blades turn with time: it needs transient physics (a steady run cannot move them)", z.name),
                )
                .rule("zone.actuator_line_steady")
                .fix("Make the physics transient", "physics.set", serde_json::json!({"name": r.physics, "time": "transient"})),
            );
        }
    }
    v
}

/// A rotor whose blade geometry is published, to start a blade from.
pub struct BladePreset {
    /// Its id in commands (`zone.blade_preset`).
    pub id: &'static str,
    /// Its name on the button.
    pub label: &'static str,
    /// Where the numbers come from, and what is left to type, for the button's tooltip.
    pub source: &'static str,
    /// Tip radius of the published rotor, m.
    pub radius: f64,
    /// Hub radius over tip radius.
    pub hub_ratio: f64,
    /// The sense it turns, when published.
    pub rotation: Option<crate::zones::Rotation>,
    pub blades: fn() -> Blades,
}

/// The published rotors a blade can start from.
pub fn presets() -> [BladePreset; 2] {
    [NREL_5MW, NTNU_BT1]
}

/// The preset with id `id`.
pub fn preset(id: &str) -> Option<BladePreset> {
    presets().into_iter().find(|p| p.id == id)
}

/// The NREL offshore 5-MW baseline wind turbine (Jonkman, Butterfield, Musial & Scott 2009,
/// NREL/TP-500-38060): three blades of 61.5 m on a 3 m hub, R = 63 m, clockwise seen from
/// upwind (anticlockwise seen from behind), rated 12.1 rpm at 11.4 m/s.
pub const NREL_5MW: BladePreset = BladePreset {
    id: "nrel_5mw",
    label: "NREL 5-MW",
    source: "The NREL offshore 5-MW reference wind turbine (Jonkman et al. 2009, NREL/TP-500-38060): 3 blades, R = 63 m, hub radius 1.5 m, rated 12.1 rpm at 11.4 m/s. Sets the blade from Table 3-1 (radius, chord, twist and aerofoil of its 17 nodes), the two root cylinders' polars (C_D 0.50 and 0.35, §3), a turbine turning clockwise seen from upwind, and Prandtl's tip loss. The DU and NACA 64 polars are in the report's Appendix B and still have to be typed in.",
    radius: 63.0,
    hub_ratio: 1.5 / 63.0,
    rotation: Some(crate::zones::Rotation::Anticlockwise),
    blades: nrel_5mw,
};

/// Table 3-1 of Jonkman et al. (2009): node radius (m), twist (degrees), chord (m), aerofoil.
const NREL_5MW_NODES: [(f64, f64, f64, &str); 17] = [
    (2.8667, 13.308, 3.542, "Cylinder1"),
    (5.6000, 13.308, 3.854, "Cylinder1"),
    (8.3333, 13.308, 4.167, "Cylinder2"),
    (11.7500, 13.308, 4.557, "DU40_A17"),
    (15.8500, 11.480, 4.652, "DU35_A17"),
    (19.9500, 10.162, 4.458, "DU35_A17"),
    (24.0500, 9.011, 4.249, "DU30_A17"),
    (28.1500, 7.795, 4.007, "DU25_A17"),
    (32.2500, 6.544, 3.748, "DU25_A17"),
    (36.3500, 5.361, 3.502, "DU21_A17"),
    (40.4500, 4.188, 3.256, "DU21_A17"),
    (44.5500, 3.125, 3.010, "NACA64_A17"),
    (48.6500, 2.319, 2.764, "NACA64_A17"),
    (52.7500, 1.526, 2.518, "NACA64_A17"),
    (56.1667, 0.863, 2.313, "NACA64_A17"),
    (58.9000, 0.370, 2.086, "NACA64_A17"),
    (61.6333, 0.106, 1.419, "NACA64_A17"),
];

fn nrel_5mw() -> Blades {
    let r = 63.0;
    let sections = NREL_5MW_NODES.iter().map(|&(x, twist, c, a)| BladeSection { r: x / r, chord: c / r, twist, aerofoil: a.into() }).collect();
    let cylinder = |name: &str, cd: f64| Polar {
        name: name.into(),
        rows: vec![PolarPoint { alpha: -180.0, cl: 0.0, cd }, PolarPoint { alpha: 180.0, cl: 0.0, cd }],
        source: format!("Jonkman et al. (2009), NREL/TP-500-38060, §3: a cylinder with a drag coefficient of {cd}"),
    };
    let mut polars = vec![cylinder("Cylinder1", 0.50), cylinder("Cylinder2", 0.35)];
    for name in ["DU40_A17", "DU35_A17", "DU30_A17", "DU25_A17", "DU21_A17", "NACA64_A17"] {
        polars.push(Polar { name: name.into(), rows: vec![], source: format!("type it from Jonkman et al. (2009), NREL/TP-500-38060, Appendix B, AeroDyn file {name}.dat") });
    }
    Blades { count: 3, kind: RotorKind::Turbine, pitch: 0.0, sections, polars, tip_loss: TipLoss::Prandtl, ..Blades::default() }
}

/// The NTNU "Blind test 1" model wind turbine (Krogstad, Eriksen & Melheim 2011, the workshop's
/// invitation; Krogstad & Eriksen 2013, Renewable Energy 50, 325–333): three blades of the NREL
/// S826 section, D = 0.894 m, design tip speed ratio 6 at 10 m/s.
pub const NTNU_BT1: BladePreset = BladePreset {
    id: "ntnu_blind_test_1",
    label: "NTNU Blind test 1",
    source: "The NTNU model wind turbine of the \"Blind test 1\" workshop (Krogstad, Eriksen & Melheim 2011; Krogstad & Eriksen 2013, Renewable Energy 50): 3 blades of the NREL S826 section, D = 0.894 m, nacelle 90 mm across, design tip speed ratio 6 at 10 m/s (1282 rpm). Sets the blade from the invitation's Table 3 (radius, chord, twist; the hub-fixing cylinder inside r = 0.049 m) and a turbine with Prandtl's tip loss. The S826 polar at the rotor's Reynolds number (about 10⁵) and the root cylinder's drag still have to be typed in; the rotation sense is not published.",
    radius: 0.447,
    hub_ratio: 0.045 / 0.447,
    rotation: None,
    blades: ntnu_bt1,
};

/// Table 3 of Krogstad, Eriksen & Melheim (2011): radius (m), chord (m), twist (degrees).
const NTNU_BT1_STATIONS: [(f64, f64, f64); 30] = [
    (0.0075, 0.0135, 120.0),
    (0.0225, 0.0135, 120.0),
    (0.049, 0.0135, 120.0),
    (0.055, 0.0495, 38.0),
    (0.0675, 0.081433, 37.055),
    (0.0825, 0.080111, 32.544),
    (0.0975, 0.077012, 28.677),
    (0.1125, 0.073126, 25.262),
    (0.1275, 0.069008, 22.430),
    (0.1425, 0.064952, 19.988),
    (0.1575, 0.061102, 18.034),
    (0.1725, 0.057520, 16.349),
    (0.1875, 0.054223, 14.663),
    (0.2025, 0.051204, 13.067),
    (0.2175, 0.048447, 11.829),
    (0.2325, 0.045931, 10.753),
    (0.2475, 0.043632, 9.8177),
    (0.2625, 0.041529, 8.8827),
    (0.2775, 0.039601, 7.9877),
    (0.2925, 0.037831, 7.2527),
    (0.3075, 0.036201, 6.5650),
    (0.3225, 0.034697, 5.9187),
    (0.3375, 0.033306, 5.3045),
    (0.3525, 0.032017, 4.7185),
    (0.3675, 0.030819, 4.1316),
    (0.3825, 0.029704, 3.5439),
    (0.3975, 0.028664, 2.9433),
    (0.4125, 0.027691, 2.2185),
    (0.4275, 0.026780, 1.0970),
    (0.4425, 0.025926, -0.7167),
];

fn ntnu_bt1() -> Blades {
    let r = 0.447;
    let sections =
        NTNU_BT1_STATIONS.iter().map(|&(x, c, twist)| BladeSection { r: x / r, chord: c / r, twist, aerofoil: if x <= 0.049 { "Cylinder" } else { "S826" }.into() }).collect();
    let polars = vec![
        Polar { name: "Cylinder".into(), rows: vec![], source: "the hub-fixing cylinder's drag (C_L = 0) at the rotor's Reynolds number: not published with the rotor".into() },
        Polar {
            name: "S826".into(),
            rows: vec![],
            source: "the NREL S826 at Re ≈ 10⁵ (the invitation refers to Somers 2005, NREL/SR-500-36344, and XFOIL; measured polars: Sarmast & Mikkelsen 2013, DTU)".into(),
        },
    ];
    Blades { count: 3, kind: RotorKind::Turbine, pitch: 0.0, sections, polars, tip_loss: TipLoss::Prandtl, ..Blades::default() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// A two-section blade of chord 0.1 R and twist 10°, with one polar C_L = 0.1 α°, C_D = 0.01.
    fn blade(kind: RotorKind) -> Blades {
        let polar =
            Polar { name: "Flat".into(), rows: vec![PolarPoint { alpha: -20.0, cl: -2.0, cd: 0.01 }, PolarPoint { alpha: 20.0, cl: 2.0, cd: 0.01 }], source: String::new() };
        Blades {
            count: 3,
            kind,
            sections: vec![BladeSection { r: 0.2, chord: 0.1, twist: 10.0, aerofoil: String::new() }, BladeSection { r: 1.0, chord: 0.1, twist: 10.0, aerofoil: String::new() }],
            polars: vec![polar],
            tip_loss: TipLoss::None,
            ..Blades::default()
        }
    }

    #[test]
    fn a_turbine_section_takes_the_hand_formula() {
        // U = 10 m/s at r = 5 m of a 10 m rotor turning at 4 rad/s, no swirl: V_t = 20 m/s,
        // φ = atan(10/20) = 26.565°, α = φ − 10° = 16.565°, C_L = 1.6565, C_D = 0.01
        let b = blade(RotorKind::Turbine);
        let st = b.station(0.5);
        let flow = SectionFlow { r: 5.0, omega: 4.0, axial: 10.0, tangential: 0.0, rho: 1.225 };
        let size = RotorSize { tip: 10.0, hub: 1.0, tsr: Some(4.0) };
        let l = b.load(&st, &flow, &size);
        let phi = (10.0f64).atan2(20.0);
        let alpha = phi.to_degrees() - 10.0;
        assert!((l.alpha - alpha).abs() < 1e-12 && (l.phi - phi).abs() < 1e-15, "{l:?}");
        let (cl, cd) = (0.1 * alpha, 0.01);
        let q = 0.5 * 1.225 * 500.0 * 1.0;
        // the flow is braked along the axis and swirled against the rotation
        assert!((l.axial + q * (cl * phi.cos() + cd * phi.sin())).abs() < 1e-9, "{l:?}");
        assert!((l.tangential + q * (cl * phi.sin() - cd * phi.cos())).abs() < 1e-9, "{l:?}");
        assert!(l.axial < 0.0 && l.tangential < 0.0 && !l.beyond && l.loss == 1.0);
        assert!((l.speed - 500f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn a_propeller_section_pushes_and_swirls_with_the_rotation() {
        // 2 m/s into a section at r = 0.1 m turning at 100 rad/s: φ = atan(2/10) = 11.31°,
        // α = θ − φ = 10° − 11.31° = −1.31°; at θ = 20° (pitch 10°) α = 8.69°
        let mut b = blade(RotorKind::Propeller);
        b.pitch = 10.0;
        let st = b.station(0.5);
        assert!((st.theta - 20f64.to_radians()).abs() < 1e-15);
        let flow = SectionFlow { r: 0.1, omega: 100.0, axial: 2.0, tangential: 0.0, rho: 1000.0 };
        let l = b.load(&st, &flow, &RotorSize { tip: 0.2, hub: 0.02, tsr: None });
        let phi = (2.0f64).atan2(10.0);
        let alpha = 20.0 - phi.to_degrees();
        assert!((l.alpha - alpha).abs() < 1e-12, "{l:?}");
        let (cl, cd) = (0.1 * alpha, 0.01);
        let q = 0.5 * 1000.0 * 104.0 * 0.1 * 0.2;
        // dT = ½ρW²c (C_L cos φ − C_D sin φ), dQ/r = ½ρW²c (C_L sin φ + C_D cos φ)
        assert!((l.axial - q * (cl * phi.cos() - cd * phi.sin())).abs() < 1e-9, "{l:?}");
        assert!((l.tangential - q * (cl * phi.sin() + cd * phi.cos())).abs() < 1e-9, "{l:?}");
        assert!(l.axial > 0.0 && l.tangential > 0.0);
        // the lift is across the relative velocity and the drag along it: the force's part along
        // W = (V_x a − V_t e_m)/W is the drag, ½ρW²c C_D, the same for both rotor kinds
        let w = [2.0 / 104f64.sqrt(), -10.0 / 104f64.sqrt()];
        let along = -(l.axial * w[0] + l.tangential * w[1]);
        assert!((along - q * cd).abs() < 1e-9, "{along}");
    }

    #[test]
    fn tip_and_hub_losses_take_their_published_values() {
        // Prandtl: B = 3, r/R = 0.9, φ = 10°: f = 3 · 0.1 / (2 · 0.9 · sin 10°) = 0.95980,
        // F = (2/π) acos(e^−f) = 0.74980
        let f = prandtl_tip(3.0, 0.9, 1.0, 10f64.to_radians());
        let x = 3.0 * 0.1 / (2.0 * 0.9 * 10f64.to_radians().sin());
        assert!((x - 0.959_80).abs() < 1e-5);
        assert!((f - (2.0 / PI) * (-x).exp().acos()).abs() < 1e-15 && (f - 0.749_80).abs() < 1e-5, "{f}");
        // nothing at the tip, nothing lost inboard, nothing lost when φ = 0
        assert_eq!(prandtl_tip(3.0, 1.0, 1.0, 0.2), 0.0);
        assert!(prandtl_tip(3.0, 0.3, 1.0, 0.2) > 0.9999);
        assert_eq!(prandtl_tip(3.0, 0.9, 1.0, 0.0), 1.0);
        // Shen: g = exp(−0.125 (3 · 7 − 21)) + 0.1 = 1.1 at λ = 7, so F₁ = F with f × 1.1
        let g = shen_tip(3.0, 0.9, 1.0, 10f64.to_radians(), 7.0);
        assert!((g - (2.0 / PI) * (-1.1 * x).exp().acos()).abs() < 1e-15, "{g}");
        assert!(g > f);
        // the hub loss with R_hub in the denominator (Moriarty & Hansen 2005, eq. 13)
        let h = prandtl_hub(3.0, 0.15, 0.1, 10f64.to_radians());
        let fh = 3.0 * 0.05 / (2.0 * 0.1 * 10f64.to_radians().sin());
        assert!((h - (2.0 / PI) * (-fh).exp().acos()).abs() < 1e-15);
        assert_eq!(prandtl_hub(3.0, 0.15, 0.0, 0.2), 1.0);
        // Shen without a tip speed ratio falls back to Prandtl
        let mut b = blade(RotorKind::Turbine);
        b.tip_loss = TipLoss::Shen;
        let size = RotorSize { tip: 1.0, hub: 0.1, tsr: None };
        assert_eq!(b.loss(0.9, 10f64.to_radians(), &size), f);
        b.hub_loss = true;
        assert!((b.loss(0.15, 10f64.to_radians(), &RotorSize { tsr: Some(7.0), ..size }) - shen_tip(3.0, 0.15, 1.0, 10f64.to_radians(), 7.0) * h).abs() < 1e-15);
    }

    #[test]
    fn a_disks_blades_meet_the_mean_flow_and_what_their_own_lift_adds() {
        for kind in RotorKind::ALL {
            let b = Blades { tip_loss: TipLoss::Prandtl, pitch: if kind == RotorKind::Turbine { -5.0 } else { 10.0 }, ..blade(kind) };
            let size = RotorSize { tip: 10.0, hub: 1.0, tsr: None };
            let st = b.station(0.9);
            let mean = SectionFlow { r: 9.0, omega: 4.0, axial: 8.0, tangential: 0.4, rho: 1.225 };
            let l = b.load_on_a_disk(&st, &mean, &size);
            let q = 0.5 * 1.225 * l.speed * l.speed * 1.0;
            let (s, c) = l.phi.sin_cos();
            // the force is the lift and the drag of the section at the flow the blade meets, whole
            let lift = [l.axial + q * l.cd * s, l.tangential - q * l.cd * c];
            assert!((l.alpha - kind.sigma() * (l.phi.to_degrees() - 10.0 - b.pitch)).abs() < 1e-9 && (l.cl - 0.1 * l.alpha).abs() < 1e-12, "{l:?}");
            assert!((lift[0] + q * l.cl * kind.sigma() * c).abs() < 1e-9 * q && (lift[1] + q * l.cl * kind.sigma() * s).abs() < 1e-9 * q, "{l:?}");
            // round the turn the lift induces w = B f / (4π r ρ V_x), and 1/F times as much at the blade
            let f = prandtl_tip(3.0, 9.0, 10.0, l.phi);
            assert!((l.loss - f).abs() < 1e-9 && f < 0.9, "{l:?}");
            let own = [l.speed * s, 36.0 - l.speed * c];
            for (i, mean) in [8.0, 0.4].into_iter().enumerate() {
                let w = 3.0 * lift[i] / (4.0 * PI * 9.0 * 1.225 * 8.0);
                assert!((own[i] - mean - (1.0 / f - 1.0) * w).abs() < 1e-6 && w.abs() > 0.01, "{kind:?} {i}: {} and {w}", own[i] - mean);
            }
            // a turbine's blade meets slower air than the disk, a propeller's faster
            assert!((own[0] - 8.0) * kind.sigma() < -0.1, "{own:?}");
            // at the very tip nothing is left of the lift, and all of the drag
            let l = b.load_on_a_disk(&b.station(1.0), &SectionFlow { r: 10.0, ..mean }, &size);
            assert!(l.cl.abs() < 1e-6 && l.tangential > 0.0 && (l.axial.hypot(l.tangential) - 0.5 * 1.225 * l.speed * l.speed * 0.01).abs() < 1e-3, "{l:?}");
            // in still air a propeller's lift is there from the start, and where the air goes through as fast as a hovering rotor pushes it the
            // relation is the momentum's again
            if kind == RotorKind::Propeller {
                let (st, plain) = (b.station(0.8), Blades { tip_loss: TipLoss::None, ..b.clone() });
                let still = |axial: f64| SectionFlow { r: 8.0, omega: 4.0, axial, tangential: 0.0, rho: 1.225 };
                let share = |axial: f64| b.load_on_a_disk(&st, &still(axial), &size).axial / plain.load(&st, &still(axial), &size).axial;
                assert!([0.0, 1e-9, 1e-3, 0.1, 1.0].into_iter().all(|axial| share(axial) > 0.95), "{:?}", [0.0, 1e-9, 1e-3, 0.1, 1.0].map(share));
            }
            // a polar without a zero of the lift: next to the tip the blade's flow turns until hardly anything is left of the force
            let lifting = Polar { name: "Flat".into(), rows: [0.0, 20.0].map(|alpha| PolarPoint { alpha, cl: 1.0, cd: 0.01 }).into(), source: String::new() };
            let (end, tip) = (Blades { polars: vec![lifting], ..b.clone() }, SectionFlow { r: 10.0 - 1e-9, ..mean });
            let l = end.load_on_a_disk(&end.station(1.0), &tip, &size);
            assert!(l.axial.abs() < 0.02 * end.load(&end.station(0.9), &mean, &size).axial.abs(), "{l:?}");
            // where the factor takes nothing, and without one, a disk's blade meets the disk's flow; Shen's factor multiplies the force
            let inboard = SectionFlow { r: 2.0, ..mean };
            let (on_a_disk, on_a_line) = (b.load_on_a_disk(&b.station(0.2), &inboard, &size), b.load(&b.station(0.2), &inboard, &size));
            assert!((on_a_disk.axial / on_a_line.axial - 1.0).abs() < 1e-3 && (on_a_disk.alpha - on_a_line.alpha).abs() < 0.01, "{on_a_disk:?} {on_a_line:?}");
            for tip_loss in [TipLoss::None, TipLoss::Shen] {
                let (b, size) = (Blades { tip_loss, ..b.clone() }, RotorSize { tsr: Some(5.0), ..size });
                assert_eq!(b.load_on_a_disk(&st, &mean, &size), b.load(&st, &mean, &size));
            }
        }
    }

    #[test]
    fn polars_are_interpolated_blended_and_held_at_their_ends() {
        let p = Polar {
            name: "A".into(),
            rows: vec![PolarPoint { alpha: -10.0, cl: -0.8, cd: 0.02 }, PolarPoint { alpha: 0.0, cl: 0.2, cd: 0.01 }, PolarPoint { alpha: 10.0, cl: 1.2, cd: 0.03 }],
            source: String::new(),
        };
        let (cl, cd, inside) = p.at(5.0).unwrap();
        assert!((cl - 0.7).abs() < 1e-12 && (cd - 0.02).abs() < 1e-12 && inside);
        assert_eq!(p.at(-10.0), Some((-0.8, 0.02, true)));
        assert_eq!(p.at(15.0), Some((1.2, 0.03, false)));
        assert_eq!(p.at(-30.0), Some((-0.8, 0.02, false)));
        let mut q = p.clone();
        q.name = "B".into();
        q.rows.iter_mut().for_each(|r| r.cl += 1.0);
        let b = Blades {
            sections: vec![BladeSection { r: 0.2, chord: 0.2, twist: 20.0, aerofoil: "A".into() }, BladeSection { r: 0.6, chord: 0.1, twist: 10.0, aerofoil: "B".into() }],
            polars: vec![p, q],
            ..Blades::default()
        };
        assert!(b.problem().is_none(), "{:?}", b.problem());
        // a quarter of the way: chord, twist and the polars blended by r
        let st = b.station(0.3);
        assert!((st.chord - 0.175).abs() < 1e-15 && (st.theta - 17.5f64.to_radians()).abs() < 1e-15);
        assert!(st.polars == [Some(0), Some(1)] && (st.blend - 0.25).abs() < 1e-12, "{st:?}");
        let (cl, _, beyond) = b.coefficients(&st, 5.0);
        assert!((cl - 0.95).abs() < 1e-12 && !beyond);
        assert!(b.coefficients(&st, 12.0).2);
        // held at the end sections beyond the table
        assert_eq!(b.station(0.05).chord, 0.2);
        assert_eq!(b.station(1.0).theta, 10f64.to_radians());
        // no polars: thin-aerofoil theory, flagged past ±10°
        let thin = Blades { polars: vec![], sections: b.sections.iter().map(|s| BladeSection { aerofoil: String::new(), ..s.clone() }).collect(), ..b.clone() };
        assert!(thin.uses_default_polar() && thin.problem().is_none());
        let (cl, cd, beyond) = thin.coefficients(&thin.station(0.4), 5.0);
        assert!((cl - 2.0 * PI * 5f64.to_radians()).abs() < 1e-12 && cd == THIN_AEROFOIL_CD && !beyond);
        assert!(thin.coefficients(&thin.station(0.4), -12.0).2);
        assert_eq!(b.alpha_range(), Some((-10.0, 10.0)));
    }

    #[test]
    fn blade_problems_are_found() {
        let ok = blade(RotorKind::Turbine);
        assert!(ok.problem().is_none());
        let bad = |f: &dyn Fn(&mut Blades)| {
            let mut b = ok.clone();
            f(&mut b);
            b.problem().unwrap_or_default()
        };
        assert!(bad(&|b| b.count = 0).contains("at least one blade"));
        assert!(bad(&|b| b.sections.truncate(1)).contains("at least two sections"));
        assert!(bad(&|b| b.sections[1].r = 0.1).contains("increase"));
        assert!(bad(&|b| b.sections[1].r = 1.2).contains("between 0 and 1"));
        assert!(bad(&|b| b.sections[0].chord = 0.0).contains("chord must be above 0"));
        assert!(bad(&|b| b.sections[0].aerofoil = "NACA 0012".into()).contains("\"NACA 0012\""));
        assert!(bad(&|b| b.polars[0].rows.truncate(1)).contains("at least two rows"));
        assert!(bad(&|b| b.polars[0].rows[1].alpha = -30.0).contains("increase"));
        assert!(bad(&|b| b.polars[0].rows[0].alpha = -200.0).contains("−180°"));
        assert!(bad(&|b| b.polars[0].rows[0].cd = -0.1).contains("below zero"));
        assert!(bad(&|b| b.polars.push(b.polars[0].clone())).contains("two polars"));
        assert!(bad(&|b| b.reference_speed = Some(0.0)).contains("reference"));
        // a chord of zero at the tip is a rounded tip, not a mistake
        assert!(bad(&|b| b.sections[1].chord = 0.0).is_empty());
    }

    #[test]
    fn blades_load_with_defaults_and_round_trip() {
        let b: Blades = serde_json::from_value(json!({"sections": [{"r": 0.2, "chord": 0.1, "twist": 5}, {"r": 1, "chord": 0.05, "twist": 0}]})).unwrap();
        assert_eq!((b.count, b.kind, b.tip_loss, b.sampling, b.hub_loss), (3, RotorKind::Propeller, TipLoss::Prandtl, Sampling::Annulus, false));
        assert!(b.problem().is_none() && b.uses_default_polar());
        let j = serde_json::to_value(&b).unwrap();
        assert_eq!(j["kind"], "propeller");
        assert_eq!(j["tip_loss"], "prandtl");
        assert!(j.get("reference_speed").is_none());
        assert_eq!(serde_json::from_value::<Blades>(j).unwrap(), b);
        // solidity of a constant chord c/R = 0.1, three blades from r/R = 0.2: 3 · 0.1 · 0.8 / π
        let mut s = blade(RotorKind::Turbine);
        s.sections[0].r = 0.0;
        assert!((s.solidity(0.2) - 3.0 * 0.1 * 0.8 / PI).abs() < 1e-12);
    }

    #[test]
    fn the_published_rotors_load_as_typed() {
        let n = (NREL_5MW.blades)();
        assert_eq!((n.count, n.sections.len(), n.kind), (3, 17, RotorKind::Turbine));
        // Table 3-1: node 5 at 15.85 m, chord 4.652 m, twist 11.480°, DU35_A17
        let s = &n.sections[4];
        assert!((s.r * 63.0 - 15.85).abs() < 1e-12 && (s.chord * 63.0 - 4.652).abs() < 1e-12 && s.twist == 11.48 && s.aerofoil == "DU35_A17");
        // the DU and NACA polars are still to be typed: the check says where they are
        let p = n.problem().unwrap();
        assert!(p.contains("DU40_A17") && p.contains("Appendix B"), "{p}");
        let t = (NTNU_BT1.blades)();
        assert_eq!(t.sections.len(), 30);
        assert!((t.sections[29].r * 0.447 - 0.4425).abs() < 1e-12 && t.sections[29].twist == -0.7167);
        assert!(t.problem().unwrap().contains("Cylinder"));
        assert_eq!(preset("nrel_5mw").map(|p| p.radius), Some(63.0));
        assert!(preset("kp505").is_none());
    }
}
