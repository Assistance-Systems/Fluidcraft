// SPDX-License-Identifier: AGPL-3.0-or-later
//! Eulerian multiphase, the two-fluid model, of a physics: a dispersed phase (gas bubbles in a
//! liquid, drops in a gas or a liquid, solid particles) that moves through the physics' fluid
//! with a velocity of its own ("Eulerian Multiphase (EMP)" with "Phase Interaction" models in
//! STAR-CCM+, the "Eulerian" multiphase model in Fluent).
//!
//! Each phase k has a volume fraction α_k and a velocity u_k, and both share one pressure p
//! (Ishii & Hibiki 2011, *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer, ch. 9;
//! Drew & Passman 1999, *Theory of Multicomponent Fluids*, Springer):
//!
//! ```text
//! ∂α_k/∂t + ∇·(α_k u_k) = 0                                   continuity (constant ρ_k)
//! ∂(α_k ρ_k u_k)/∂t + ∇·(α_k ρ_k u_k u_k) = −α_k ∇p + ∇·(α_k μ_eff,k ∇u_k) + α_k ρ_k g + M_k
//! Σ α_k = 1,  M_c = −M_d
//! ```
//!
//! where M_d, the force of the continuous phase on the dispersed one per unit volume, is the
//! sum of the interphase forces of [`Interaction`]: drag K (u_c − u_d), lift, virtual mass,
//! turbulent dispersion and wall lubrication. The solver is [`fluidcraft_fv::eulerian`]; here are
//! the case contract (what the user sets, with automatic choices that say where they come
//! from), the commands, the set-up checks, and the formulas the solver and the advisor share:
//! the drag laws and the slip velocity of a uniform swarm ([`Pair::uniform_slip`]), the lift
//! coefficient, the Eötvös number, the relaxation time behind the Stokes number.
//!
//! * [`Eulerian`] – the model of a physics: its dispersed phases ([`DispersedPhase`], one for
//!   now), bubble-induced turbulence, how the dispersed phases feel the continuous phase's
//!   turbulence and the walls.
//! * [`Interaction`] – the forces between a dispersed phase and the continuous one, each with a
//!   published model picked automatically from what the phases are ([`PairKind`]).
//! * [`PhaseBc`] – what a boundary does with the phases: what comes in of each dispersed phase
//!   (volume fraction and velocity), or degassing (the dispersed phase leaves, the continuous
//!   one sees a slip wall).
//!
//! Written from the papers and books cited at each formula, not from any CFD code.

use crate::issue::{Issue, NodePath};
use crate::mixture::{Dispersed, FractionStart, PhaseProperties};
use crate::multiphase::StartRegion;
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Continuum, Phases, Setup, Time, Turbulence};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Virtual-mass (added-mass) coefficient of a sphere: C_vm = ½ (Auton, Hunt & Prud'homme 1988,
/// *The force exerted on a body in inviscid unsteady non-uniform rotational flow*, J. Fluid
/// Mech. 197, 241–257).
pub const VIRTUAL_MASS: f64 = 0.5;
/// Turbulent Prandtl (Schmidt) number of the volume fraction in Burns et al.'s (2004)
/// turbulent dispersion: σ_TD = 0.9.
pub const BURNS_PRANDTL: f64 = 0.9;
/// Lopez de Bertodano's turbulent dispersion coefficient C_TD; values from 0.1 to 1 are used
/// for bubbly flows (Lopez de Bertodano, Lahey & Jones 1994, J. Fluids Eng. 116, 128–134).
pub const LOPEZ_DE_BERTODANO: f64 = 0.1;
/// Antal, Lahey & Flaherty's (1991) wall-lubrication coefficients: C_w1 = −0.01, C_w2 = 0.05
/// (the force acts within five bubble diameters of the wall).
pub const ANTAL_C1: f64 = -0.01;
pub const ANTAL_C2: f64 = 0.05;
/// Sato's bubble-induced eddy viscosity coefficient, ν_BIT = C_μb α_d d |u_r|: C_μb = 0.6 (Sato,
/// Sadatomi & Sekoguchi 1981, *Momentum and heat transfer in two-phase bubble flow — I*, Int. J.
/// Multiphase Flow 7(2), 167–177; Sato & Sekoguchi 1975, Int. J. Multiphase Flow 2(1), 79–95).
pub const SATO: f64 = 0.6;
/// Packing limit of solid spheres (as the mixture model takes it): random close packing is
/// about 0.64 (Scott & Kilgour 1969, J. Phys. D 2, 863); Ishii & Zuber (1979) take 0.62.
pub const PACKING_LIMIT: f64 = crate::mixture::PACKING_LIMIT;
/// The drag grows without bound over this last span of volume fraction below the packing
/// limit, so that a packed bed moves with the fluid in it (a numerical ramp).
pub const PACKING_RAMP: f64 = 0.05;
/// The drag grows at most this many times at the packing limit.
pub const PACKING_DRAG: f64 = 1e6;
/// A continuous phase lighter than this (kg/m³) is a gas, heavier a liquid.
pub const GAS_DENSITY_BELOW: f64 = 100.0;
/// Gidaspow (1994) uses Wen & Yu's drag above this continuous-phase fraction and Ergun's below.
pub const GIDASPOW_SWITCH: f64 = 0.8;
/// Standard gravity, m/s², for the Eötvös numbers of a run without gravity.
pub const G0: f64 = 9.80665;

/// The plain-words label as the display form, for [`Resolved::explain`].
macro_rules! display_label {
    ($($t:ty),*) => {
        $(impl std::fmt::Display for $t {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str(self.label())
            }
        })*
    };
}

display_label!(DragLaw, LiftModel, TurbulentDispersion, WallLubrication, BubbleInducedTurbulence);

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_default<T: Default + PartialEq>(x: &T) -> bool {
    *x == T::default()
}

// ------------------------------------------------------------------ what the phases are

/// What a pair of phases is: the automatic interaction models follow it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PairKind {
    /// Gas bubbles in a liquid (bubble columns, aeration, plumes).
    BubblesInLiquid,
    /// Liquid drops in another liquid (oil in water, extraction).
    DropsInLiquid,
    /// Liquid drops in a gas (sprays, mist, rain).
    DropsInGas,
    /// Solid particles in a liquid (slurries, sediment).
    ParticlesInLiquid,
    /// Solid particles in a gas (fluidised beds, dust, pneumatic conveying).
    ParticlesInGas,
    /// Gas bubbles in a gas: not a dispersed flow.
    GasInGas,
}

impl PairKind {
    /// The pair of a dispersed phase `d` in a continuous fluid of density `rho_c`.
    pub fn of(d: &Dispersed, rho_c: f64) -> PairKind {
        let liquid = rho_c >= GAS_DENSITY_BELOW;
        match (d, liquid) {
            (Dispersed::Bubbles { .. }, true) => PairKind::BubblesInLiquid,
            (Dispersed::Bubbles { .. }, false) => PairKind::GasInGas,
            (Dispersed::Material { .. }, true) => PairKind::DropsInLiquid,
            (Dispersed::Material { .. }, false) => PairKind::DropsInGas,
            (Dispersed::Particles { .. }, true) => PairKind::ParticlesInLiquid,
            (Dispersed::Particles { .. }, false) => PairKind::ParticlesInGas,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            PairKind::BubblesInLiquid => "bubbles in a liquid",
            PairKind::DropsInLiquid => "drops in a liquid",
            PairKind::DropsInGas => "drops in a gas",
            PairKind::ParticlesInLiquid => "particles in a liquid",
            PairKind::ParticlesInGas => "particles in a gas",
            PairKind::GasInGas => "gas in a gas",
        }
    }

    pub fn particles(self) -> bool {
        matches!(self, PairKind::ParticlesInLiquid | PairKind::ParticlesInGas)
    }

    pub fn in_liquid(self) -> bool {
        matches!(self, PairKind::BubblesInLiquid | PairKind::DropsInLiquid | PairKind::ParticlesInLiquid)
    }
}

// ------------------------------------------------------------------ interphase forces

/// How clean the liquid round bubbles is, for Tomiyama's drag: surfactants make a bubble's
/// surface rigid and its drag that of a solid sphere.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Contamination {
    /// Purified water.
    Pure,
    /// Tap water and most industrial liquids.
    #[default]
    Slightly,
    /// Contaminated liquids (surfactants).
    Fully,
}

/// The drag law between a dispersed phase and the continuous one ("Drag Force" of a phase
/// interaction in STAR-CCM+, "drag" in Fluent's phase interaction). The drag force per unit
/// volume on the dispersed phase is K (u_c − u_d); K = ¾ C_D α_d ρ_c |u_r| / d for the
/// single-particle laws.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DragLaw {
    /// Schiller & Naumann (1933): C_D = 24/Re (1 + 0.15 Re^0.687) up to Re = 1000, 0.44 above.
    /// Solid spheres, small drops and small bubbles in dilute flow.
    SchillerNaumann,
    /// Ishii & Zuber (1979), single-particle limit: 24/Re (1 + 0.1 Re^0.75), and for bubbles and
    /// drops the distorted regime (2/3) √Eo up to the cap regime's 8/3 (solid particles:
    /// Newton's 0.45), whichever is larger.
    IshiiZuber,
    /// Tomiyama, Kataoka, Zun & Sakaguchi (1998) for single bubbles: the larger of the viscous
    /// and the deformed-bubble drag (8/3) Eo/(Eo + 4), with the viscous part for a pure, slightly
    /// or fully contaminated liquid.
    Tomiyama {
        #[serde(default)]
        contamination: Contamination,
    },
    /// Wen & Yu (1966): Schiller–Naumann with Re and C_D taken at the continuous-phase fraction
    /// and K multiplied by α_c^−2.65: hindered by the crowd (dilute to moderately dense
    /// particle flows).
    WenYu,
    /// Gidaspow (1994): Wen & Yu above α_c = 0.8, Ergun's packed bed below, K = 150 α_d² μ_c /
    /// (α_c d²) + 1.75 α_d ρ_c |u_r| / d (Ergun 1952). Dense particle flows, fluidised beds.
    Gidaspow,
}

impl DragLaw {
    pub fn id(self) -> &'static str {
        match self {
            DragLaw::SchillerNaumann => "schiller_naumann",
            DragLaw::IshiiZuber => "ishii_zuber",
            DragLaw::Tomiyama { .. } => "tomiyama",
            DragLaw::WenYu => "wen_yu",
            DragLaw::Gidaspow => "gidaspow",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            DragLaw::SchillerNaumann => "Schiller–Naumann (spheres)",
            DragLaw::IshiiZuber => "Ishii–Zuber (distorted bubbles and drops)",
            DragLaw::Tomiyama { .. } => "Tomiyama (bubbles)",
            DragLaw::WenYu => "Wen–Yu (particles)",
            DragLaw::Gidaspow => "Gidaspow (dense particles)",
        }
    }

    pub const ALL: [DragLaw; 5] = [DragLaw::SchillerNaumann, DragLaw::IshiiZuber, DragLaw::Tomiyama { contamination: Contamination::Slightly }, DragLaw::WenYu, DragLaw::Gidaspow];
}

/// The lift force on the dispersed phase in a shear flow, F_L = −C_L α_d ρ_c (u_d − u_c) ×
/// (∇ × u_c) ("Lift Force").
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum LiftModel {
    #[default]
    None,
    /// Tomiyama, Tamai, Zun & Hosokawa (2002): C_L = min(0.288 tanh(0.121 Re), f(Eo_d)) below
    /// Eo_d = 4, f(Eo_d) = 0.00105 Eo_d³ − 0.0159 Eo_d² − 0.0204 Eo_d + 0.474 up to 10.7, held
    /// there above; Eo_d with the bubble's largest horizontal size (Wellek et al. 1966). Small
    /// bubbles move towards the wall of an upward pipe flow, large ones (above about 5.8 mm in
    /// water) towards its centre.
    Tomiyama,
    /// A constant lift coefficient you give.
    Constant { coefficient: f64 },
}

impl LiftModel {
    pub fn id(self) -> &'static str {
        match self {
            LiftModel::None => "none",
            LiftModel::Tomiyama => "tomiyama",
            LiftModel::Constant { .. } => "constant",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            LiftModel::None => "None",
            LiftModel::Tomiyama => "Tomiyama (sign change for large bubbles)",
            LiftModel::Constant { .. } => "Constant coefficient",
        }
    }
}

/// Turbulent dispersion: the continuous phase's eddies spread the dispersed phase from where
/// it is dense to where it is dilute ("Turbulent Dispersion Force"). Needs a turbulence model.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum TurbulentDispersion {
    #[default]
    None,
    /// Burns, Frank, Hamill & Shi (2004), the Favre-averaged drag: F = −K (ν_t,c/σ_TD)
    /// (∇α_d/α_d − ∇α_c/α_c), σ_TD = 0.9 by default.
    Burns {
        #[serde(default = "TurbulentDispersion::burns_prandtl")]
        prandtl: f64,
    },
    /// Lopez de Bertodano (1991): F = −C_TD ρ_c k_c ∇α_d.
    LopezDeBertodano {
        #[serde(default = "TurbulentDispersion::ldb_coefficient")]
        coefficient: f64,
    },
}

impl TurbulentDispersion {
    fn burns_prandtl() -> f64 {
        BURNS_PRANDTL
    }

    fn ldb_coefficient() -> f64 {
        LOPEZ_DE_BERTODANO
    }

    pub fn burns() -> TurbulentDispersion {
        TurbulentDispersion::Burns { prandtl: BURNS_PRANDTL }
    }

    pub fn id(self) -> &'static str {
        match self {
            TurbulentDispersion::None => "none",
            TurbulentDispersion::Burns { .. } => "burns",
            TurbulentDispersion::LopezDeBertodano { .. } => "lopez_de_bertodano",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            TurbulentDispersion::None => "None",
            TurbulentDispersion::Burns { .. } => "Burns (Favre-averaged drag)",
            TurbulentDispersion::LopezDeBertodano { .. } => "Lopez de Bertodano",
        }
    }
}

/// Wall lubrication: a liquid film between a bubble and the wall pushes the bubble away from it
/// ("Wall Lubrication Force").
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum WallLubrication {
    #[default]
    None,
    /// Antal, Lahey & Flaherty (1991): F = α_d ρ_c |u_r,∥|²/d · max(0, C_w1 + C_w2 d/y_w) away
    /// from the wall, C_w1 = −0.01, C_w2 = 0.05.
    Antal {
        #[serde(default = "WallLubrication::c1")]
        c1: f64,
        #[serde(default = "WallLubrication::c2")]
        c2: f64,
    },
}

impl WallLubrication {
    fn c1() -> f64 {
        ANTAL_C1
    }

    fn c2() -> f64 {
        ANTAL_C2
    }

    pub fn antal() -> WallLubrication {
        WallLubrication::Antal { c1: ANTAL_C1, c2: ANTAL_C2 }
    }

    pub fn id(self) -> &'static str {
        match self {
            WallLubrication::None => "none",
            WallLubrication::Antal { .. } => "antal",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            WallLubrication::None => "None",
            WallLubrication::Antal { .. } => "Antal (bubbles near walls)",
        }
    }
}

/// The interaction of a dispersed phase with the continuous one: the interphase forces, each
/// automatic from what the phases are unless you set it ([`Interaction::auto`]).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Interaction {
    /// The drag law.
    #[serde(default = "Interaction::drag_default")]
    pub drag: Resolved<DragLaw>,
    /// The lift force.
    #[serde(default = "Interaction::lift_default")]
    pub lift: Resolved<LiftModel>,
    /// The virtual-mass coefficient C_vm (0: none): the dispersed phase drags fluid along as it
    /// accelerates, F_VM = C_vm α_d ρ_c (Du_c/Dt − Du_d/Dt).
    #[serde(default = "Interaction::virtual_mass_default")]
    pub virtual_mass: Resolved<f64>,
    /// Turbulent dispersion.
    #[serde(default = "Interaction::dispersion_default")]
    pub turbulent_dispersion: Resolved<TurbulentDispersion>,
    /// Wall lubrication.
    #[serde(default = "Interaction::lubrication_default")]
    pub wall_lubrication: Resolved<WallLubrication>,
    /// Surface tension between the phases, N/m, for the Eötvös number of bubbles and drops
    /// (water against air at 20 °C by default).
    #[serde(default = "Interaction::tension_default")]
    pub surface_tension: f64,
}

impl Default for Interaction {
    fn default() -> Self {
        Interaction::auto(PairKind::BubblesInLiquid, false)
    }
}

impl Interaction {
    fn drag_default() -> Resolved<DragLaw> {
        Interaction::auto(PairKind::BubblesInLiquid, false).drag
    }

    fn lift_default() -> Resolved<LiftModel> {
        Interaction::auto(PairKind::BubblesInLiquid, false).lift
    }

    fn virtual_mass_default() -> Resolved<f64> {
        Interaction::auto(PairKind::BubblesInLiquid, false).virtual_mass
    }

    fn dispersion_default() -> Resolved<TurbulentDispersion> {
        Interaction::auto(PairKind::BubblesInLiquid, false).turbulent_dispersion
    }

    fn lubrication_default() -> Resolved<WallLubrication> {
        Interaction::auto(PairKind::BubblesInLiquid, false).wall_lubrication
    }

    fn tension_default() -> f64 {
        crate::mixture::WATER_AIR_TENSION
    }

    /// The automatic interaction models of a pair `kind`, in a turbulent flow when `turbulent`.
    pub fn auto(kind: PairKind, turbulent: bool) -> Interaction {
        let pair = Input::new("phases", kind.label());
        let drag = match kind {
            PairKind::BubblesInLiquid | PairKind::GasInGas => Resolved::auto(
                DragLaw::Tomiyama { contamination: Contamination::Slightly },
                "eulerian.drag",
                "bubbles in a liquid: Tomiyama et al. (1998), slightly contaminated (tap water), which covers spherical, deformed and cap bubbles",
                vec![pair.clone()],
            ),
            PairKind::DropsInLiquid => Resolved::auto(DragLaw::IshiiZuber, "eulerian.drag", "drops in a liquid deform: Ishii & Zuber (1979)", vec![pair.clone()]),
            PairKind::DropsInGas => Resolved::auto(DragLaw::SchillerNaumann, "eulerian.drag", "small drops in a gas stay round: Schiller & Naumann (1933)", vec![pair.clone()]),
            PairKind::ParticlesInLiquid | PairKind::ParticlesInGas => Resolved::auto(
                DragLaw::Gidaspow,
                "eulerian.drag",
                "solid particles: Gidaspow (1994), Wen & Yu's hindered drag in dilute regions and Ergun's packed bed in dense ones",
                vec![pair.clone()],
            ),
        };
        let lift = match kind {
            PairKind::BubblesInLiquid => Resolved::auto(
                LiftModel::Tomiyama,
                "eulerian.lift",
                "bubbles in a liquid: Tomiyama et al. (2002), whose sign change sends small bubbles to the walls and large ones to the middle",
                vec![pair.clone()],
            ),
            _ => Resolved::auto(LiftModel::None, "eulerian.lift", "no lift: it matters for bubbles in a sheared liquid", vec![pair.clone()]),
        };
        let virtual_mass = if kind.in_liquid() {
            Resolved::auto(VIRTUAL_MASS, "eulerian.virtual_mass", "a sphere accelerating in a liquid: C_vm = 0.5 (Auton, Hunt & Prud'homme 1988)", vec![pair.clone()])
        } else {
            Resolved::auto(0.0, "eulerian.virtual_mass", "in a gas the fluid carried along is negligible against the drops' or particles' own mass", vec![pair.clone()])
        };
        let turb = Input::new("turbulence", if turbulent { "on" } else { "laminar" });
        let turbulent_dispersion = if turbulent {
            Resolved::auto(
                TurbulentDispersion::burns(),
                "eulerian.turbulent_dispersion",
                "turbulent flow: Burns et al. (2004), the Favre-averaged drag, σ_TD = 0.9",
                vec![pair.clone(), turb],
            )
        } else {
            Resolved::auto(TurbulentDispersion::None, "eulerian.turbulent_dispersion", "laminar flow: no eddies to spread the dispersed phase", vec![turb])
        };
        let wall_lubrication = match kind {
            PairKind::BubblesInLiquid => Resolved::auto(
                WallLubrication::antal(),
                "eulerian.wall_lubrication",
                "bubbles in a liquid: Antal, Lahey & Flaherty (1991), which keeps them off the walls",
                vec![pair],
            ),
            _ => Resolved::auto(WallLubrication::None, "eulerian.wall_lubrication", "none: it is a force on bubbles near walls", vec![pair]),
        };
        Interaction { drag, lift, virtual_mass, turbulent_dispersion, wall_lubrication, surface_tension: crate::mixture::WATER_AIR_TENSION }
    }

    /// Bring the automatic models up to date with the pair `kind` (values you set stay).
    pub fn refresh(&mut self, kind: PairKind, turbulent: bool) {
        let a = Interaction::auto(kind, turbulent);
        self.drag.refresh(a.drag);
        self.lift.refresh(a.lift);
        self.virtual_mass.refresh(a.virtual_mass);
        self.turbulent_dispersion.refresh(a.turbulent_dispersion);
        self.wall_lubrication.refresh(a.wall_lubrication);
    }

    /// What is wrong with the settings on their own, if anything.
    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if !pos(self.surface_tension) {
            return Some("the surface tension must be above zero (N/m; water against air 0.0727)".into());
        }
        let vm = self.virtual_mass.value;
        if !(vm.is_finite() && (0.0..=2.0).contains(&vm)) {
            return Some("the virtual-mass coefficient must be between 0 and 2 (0.5 for a sphere)".into());
        }
        if let LiftModel::Constant { coefficient } = self.lift.value {
            if !(coefficient.is_finite() && coefficient.abs() <= 2.0) {
                return Some("the lift coefficient must be between −2 and 2 (Tomiyama's lies between −0.3 and 0.3)".into());
            }
        }
        match self.turbulent_dispersion.value {
            TurbulentDispersion::Burns { prandtl } if !pos(prandtl) => return Some("the turbulent dispersion's Prandtl number must be above zero (0.9)".into()),
            TurbulentDispersion::LopezDeBertodano { coefficient } if !(coefficient.is_finite() && coefficient >= 0.0) => {
                return Some("the turbulent dispersion coefficient must be zero or more (0.1 to 1)".into())
            }
            _ => {}
        }
        if let WallLubrication::Antal { c1, c2 } = self.wall_lubrication.value {
            if !(c1.is_finite() && c2.is_finite() && c2 > 0.0 && c1 < 0.0) {
                return Some("Antal's wall-lubrication coefficients need C_w1 below zero and C_w2 above (−0.01 and 0.05)".into());
            }
        }
        None
    }
}

// ------------------------------------------------------------------ the phases

/// A dispersed phase: bubbles, drops or particles of one diameter.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DispersedPhase {
    /// Its name ("Air", "Sand"); boundaries and fields name it.
    pub name: String,
    /// What it is: bubbles of a gas of the gas library, drops of a material, solid particles.
    pub material: Dispersed,
    /// Diameter of the bubbles, drops or particles, m.
    pub diameter: f64,
    /// Its volume fraction everywhere at the start.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub initial: f64,
    /// Regions where it starts at another fraction, in order (a later one over an earlier one).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub start: Vec<FractionStart>,
    /// The packing limit: its fraction stays below it (solid particles 0.62; bubbles and drops
    /// none, 1).
    #[serde(default = "DispersedPhase::packing_default")]
    pub packing_limit: Resolved<f64>,
    /// Its interaction with the continuous phase.
    #[serde(default)]
    pub interaction: Interaction,
    /// Specific heat and conductivity of the phase, for heat between the phases (None: a gas
    /// from the gas library's specific heat at a Prandtl number of 0.71, drops from their
    /// material's heat properties; solid particles need them).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<crate::setup::ThermalProperties>,
    /// Its temperature at the start, K (None: the energy equation's starting temperature).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
}

impl DispersedPhase {
    fn packing_default() -> Resolved<f64> {
        DispersedPhase::auto_packing(false)
    }

    /// The automatic packing limit: 0.62 for solid particles, none (1) for bubbles and drops.
    pub fn auto_packing(particles: bool) -> Resolved<f64> {
        if particles {
            Resolved::auto(PACKING_LIMIT, "eulerian.packing", "solid spheres pack to about 0.62 (Ishii & Zuber 1979; Scott & Kilgour 1969)", vec![])
        } else {
            Resolved::auto(1.0, "eulerian.packing", "bubbles and drops do not pack: no limit below 1", vec![])
        }
    }

    /// A phase `name` of `material` with bubbles, drops or particles of `diameter` m, and the
    /// automatic interaction for bubbles in a liquid (refreshed against the case).
    pub fn new(name: &str, material: Dispersed, diameter: f64) -> DispersedPhase {
        let particles = matches!(material, Dispersed::Particles { .. });
        DispersedPhase {
            name: name.into(),
            material,
            diameter,
            initial: 0.0,
            start: vec![],
            packing_limit: DispersedPhase::auto_packing(particles),
            interaction: Interaction::default(),
            thermal: None,
            temperature: None,
        }
    }

    /// Air bubbles of 3 mm.
    pub fn air_bubbles() -> DispersedPhase {
        DispersedPhase::new("Air", Dispersed::air_bubbles(), 3e-3)
    }

    /// Quartz sand of 0.2 mm.
    pub fn sand() -> DispersedPhase {
        DispersedPhase::new("Sand", Dispersed::sand(), 2e-4)
    }

    /// What is wrong with it on its own, if anything.
    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if self.name.trim().is_empty() {
            return Some("give the dispersed phase a name".into());
        }
        match &self.material {
            Dispersed::Bubbles { gas } if crate::species::library_gas(gas).is_none() => {
                return Some(format!("\"{gas}\" is not in the gas library: use air, n2, o2, co2, h2, he, ch4, nh3, h2o or c3h8"));
            }
            Dispersed::Material { material } if material.trim().is_empty() => return Some(format!("{}: name the material of the drops", self.name)),
            Dispersed::Particles { name, density } => {
                if name.trim().is_empty() {
                    return Some("give the particles a name".into());
                }
                if !pos(*density) {
                    return Some(format!("the density of {name} must be above zero (kg/m³; quartz sand 2650)"));
                }
            }
            _ => {}
        }
        if !pos(self.diameter) {
            return Some(format!("{}: the dispersed phase needs a diameter above zero (m; bubbles 1 to 10 mm, sand 0.1 to 1 mm)", self.name));
        }
        if self.diameter > 0.1 {
            return Some(format!("{}: the diameter is {} m; it is in metres (3 mm is 0.003)", self.name, self.diameter));
        }
        let packing = self.packing_limit.value;
        if !(packing > 0.0 && packing <= 1.0) {
            return Some(format!("{}: the packing limit is a volume fraction above 0 and at most 1 (spheres 0.62)", self.name));
        }
        let fraction_ok = |a: f64| a.is_finite() && (0.0..=packing).contains(&a);
        if !fraction_ok(self.initial) {
            return Some(format!("{}: the starting volume fraction must be between 0 and {packing}", self.name));
        }
        for s in &self.start {
            if !fraction_ok(s.fraction) {
                return Some(format!("{}: a start region's volume fraction must be between 0 and {packing}", self.name));
            }
            match s.region {
                StartRegion::Layer { from, to } if !(from.is_finite() && to.is_finite() && from < to) => {
                    return Some("a start layer must go from a lower height to a higher one (m)".into())
                }
                StartRegion::Box { min, max } if !(0..3).all(|i| min[i].is_finite() && max[i].is_finite() && min[i] < max[i]) => {
                    return Some("a start box needs a lower corner below its upper corner in x, y and z (m)".into())
                }
                _ => {}
            }
        }
        if let Some(t) = &self.thermal {
            if !(t.specific_heat.is_finite() && t.specific_heat > 0.0 && t.conductivity.is_finite() && t.conductivity > 0.0) {
                return Some(format!("{}: the specific heat (J/(kg·K)) and the conductivity (W/(m·K)) must be above zero", self.name));
            }
        }
        if self.temperature.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
            return Some(format!("{}: the starting temperature must be above 0 K", self.name));
        }
        self.interaction.problem().map(|p| format!("{}: {p}", self.name))
    }

    /// Density, viscosity and kind of the phase at `temperature` K (gas bubbles at 1 atm).
    pub fn properties(&self, setup: &Setup, temperature: f64) -> Result<PhaseProperties, String> {
        match &self.material {
            Dispersed::Bubbles { gas } => {
                let g = crate::species::library_gas(gas).ok_or_else(|| format!("\"{gas}\" is not in the gas library"))?;
                let rho = crate::species::ideal_gas_density(crate::species::STANDARD_PRESSURE, g.properties.molar_mass, temperature);
                Ok(PhaseProperties { density: rho, viscosity: g.properties.viscosity_at(temperature), fluid: true })
            }
            Dispersed::Material { material } => {
                let m = setup.material(material).ok_or_else(|| format!("material \"{material}\" is not defined: add it under materials"))?;
                Ok(PhaseProperties { density: m.density, viscosity: m.viscosity, fluid: true })
            }
            // solid particles: their "viscosity" in the momentum equation is the continuous
            // phase's (they have no shear stress of their own in this model)
            Dispersed::Particles { density, .. } => Ok(PhaseProperties { density: *density, viscosity: f64::INFINITY, fluid: false }),
        }
    }

    /// The phase pair with the continuous fluid of physics `phys`, resolved from `setup`.
    pub fn pair(&self, setup: &Setup, phys: &Continuum) -> Result<Pair, String> {
        let Phases::Single { material } = &phys.phases else {
            return Err("the Eulerian model needs one continuous fluid, not a free surface".into());
        };
        let c = setup.material(material).ok_or_else(|| format!("material \"{material}\" is not defined"))?;
        let t = phys.energy.as_ref().map_or(crate::species::STANDARD_TEMPERATURE, |e| e.reference());
        let d = self.properties(setup, t)?;
        let g = phys.gravity.map_or(0.0, |g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt());
        let i = &self.interaction;
        Ok(Pair {
            drag: i.drag.value,
            lift: i.lift.value,
            virtual_mass: i.virtual_mass.value,
            dispersion: i.turbulent_dispersion.value,
            lubrication: i.wall_lubrication.value,
            diameter: self.diameter,
            rho_c: c.density,
            mu_c: c.viscosity,
            rho_d: d.density,
            mu_d: if d.viscosity.is_finite() { d.viscosity } else { c.viscosity },
            fluid: d.fluid,
            surface_tension: i.surface_tension,
            gravity: g,
            packing: self.packing_limit.value,
            kind: PairKind::of(&self.material, c.density),
        })
    }
}

impl crate::objects::Named for DispersedPhase {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, n: String) {
        self.name = n;
    }
}

/// How a dispersed phase feels the continuous phase's turbulence.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DispersedTurbulence {
    /// It follows the continuous phase's eddies: ν_t,d = ν_t,c (a Tchen-type response with
    /// coefficient 1, for particles and bubbles that respond fast against the eddies' time).
    #[default]
    FollowContinuous,
    /// Laminar: no eddy viscosity of its own.
    Laminar,
}

/// Bubble-induced turbulence of the continuous phase.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BubbleInducedTurbulence {
    #[default]
    None,
    /// Sato & Sekoguchi (1975): an extra eddy viscosity of the continuous phase, ν_BIT = C_μb α_d
    /// d |u_r|, C_μb = 0.6.
    Sato {
        #[serde(default = "BubbleInducedTurbulence::sato_default")]
        coefficient: f64,
    },
}

impl BubbleInducedTurbulence {
    fn sato_default() -> f64 {
        SATO
    }

    pub fn sato() -> BubbleInducedTurbulence {
        BubbleInducedTurbulence::Sato { coefficient: SATO }
    }

    pub fn label(self) -> &'static str {
        match self {
            BubbleInducedTurbulence::None => "None",
            BubbleInducedTurbulence::Sato { .. } => "Sato (bubble-induced eddy viscosity)",
        }
    }
}

/// The dispersed phase at no-slip walls.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DispersedWall {
    /// Free slip: bubbles and particles slide along the wall (no flow through it).
    #[default]
    FreeSlip,
    /// No slip, as the continuous phase.
    NoSlip,
}

/// The Eulerian multiphase model of a physics. See the module documentation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Eulerian {
    /// The dispersed phases (one for now); the continuous phase is the physics' fluid.
    pub phases: Vec<DispersedPhase>,
    /// Bubble-induced turbulence of the continuous phase (automatic: Sato's for bubbles in a
    /// turbulent liquid).
    #[serde(default = "Eulerian::bit_default")]
    pub bubble_induced_turbulence: Resolved<BubbleInducedTurbulence>,
    /// How the dispersed phases feel the continuous phase's turbulence.
    #[serde(default, skip_serializing_if = "is_default")]
    pub dispersed_turbulence: DispersedTurbulence,
    /// The dispersed phases at no-slip walls (free slip by default).
    #[serde(default, skip_serializing_if = "is_default")]
    pub dispersed_at_walls: DispersedWall,
    /// Bubble or drop sizes that change: a population balance of size classes with break-up and
    /// coalescence ([`crate::eulerian_pop`]); None: one diameter.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub population: Option<crate::eulerian_pop::PopulationBalance>,
    /// Heat between the phases when the physics has the energy equation.
    #[serde(default, skip_serializing_if = "is_default")]
    pub heat: crate::eulerian_pop::HeatTransfer,
    /// The dispersed gas as an ideal gas at the local pressure (and temperature): bubbles grow
    /// as they rise.
    #[serde(default, skip_serializing_if = "is_default")]
    pub gas_expansion: bool,
}

impl Eulerian {
    fn bit_default() -> Resolved<BubbleInducedTurbulence> {
        Eulerian::auto_bit(None, false)
    }

    /// The model with one dispersed phase.
    pub fn with(phase: DispersedPhase) -> Eulerian {
        Eulerian {
            phases: vec![phase],
            bubble_induced_turbulence: Eulerian::bit_default(),
            dispersed_turbulence: DispersedTurbulence::default(),
            dispersed_at_walls: DispersedWall::default(),
            population: None,
            heat: Default::default(),
            gas_expansion: false,
        }
    }

    /// Air bubbles of 3 mm in the physics' liquid: bubble columns, aeration, plumes.
    pub fn air_bubbles() -> Eulerian {
        Eulerian::with(DispersedPhase::air_bubbles())
    }

    /// Sand of 0.2 mm in the physics' liquid: slurries and sediment.
    pub fn sand() -> Eulerian {
        Eulerian::with(DispersedPhase::sand())
    }

    /// The usual dispersed phase in fluid `continuous`: air bubbles in a liquid, water drops of
    /// 0.1 mm in a gas.
    pub fn default_for(continuous: Option<&crate::setup::Material>) -> Eulerian {
        match continuous {
            Some(m) if m.density < GAS_DENSITY_BELOW => Eulerian::with(DispersedPhase::new("Water", Dispersed::Material { material: "Water".into() }, 1e-4)),
            _ => Eulerian::air_bubbles(),
        }
    }

    /// The automatic bubble-induced turbulence for pair `kind` in a turbulent flow when
    /// `turbulent`.
    pub fn auto_bit(kind: Option<PairKind>, turbulent: bool) -> Resolved<BubbleInducedTurbulence> {
        if kind == Some(PairKind::BubblesInLiquid) && turbulent {
            Resolved::auto(
                BubbleInducedTurbulence::sato(),
                "eulerian.bubble_induced_turbulence",
                "bubbles in a turbulent liquid stir it: Sato & Sekoguchi's (1975) extra eddy viscosity, C_μb = 0.6",
                vec![],
            )
        } else {
            Resolved::auto(BubbleInducedTurbulence::None, "eulerian.bubble_induced_turbulence", "only bubbles in a turbulent liquid", vec![])
        }
    }

    /// The dispersed phase called `name`.
    pub fn phase(&self, name: &str) -> Option<&DispersedPhase> {
        self.phases.iter().find(|p| p.name == name)
    }

    /// What is wrong with the settings on their own (not against the case), if anything.
    pub fn problem(&self) -> Option<String> {
        if self.phases.is_empty() {
            return Some("the Eulerian model needs a dispersed phase (bubbles, drops or particles)".into());
        }
        if self.phases.len() > 1 {
            return Some("the Eulerian model takes one dispersed phase for now".into());
        }
        for (i, p) in self.phases.iter().enumerate() {
            if let Some(e) = p.problem() {
                return Some(e);
            }
            if self.phases[..i].iter().any(|o| o.name == p.name) {
                return Some(format!("two dispersed phases are called {}", p.name));
            }
        }
        if let BubbleInducedTurbulence::Sato { coefficient } = self.bubble_induced_turbulence.value {
            if !(coefficient.is_finite() && coefficient >= 0.0) {
                return Some("Sato's coefficient must be zero or more (0.6)".into());
            }
        }
        if let Some(pop) = &self.population {
            if let Some(p) = pop.problem(self.phases[0].diameter) {
                return Some(p);
            }
            if matches!(self.phases[0].material, Dispersed::Particles { .. }) {
                return Some("the population balance is for bubbles and drops, not solid particles (which do not break up or coalesce)".into());
            }
        }
        if let Some(p) = self.heat.problem() {
            return Some(p);
        }
        if self.gas_expansion && !matches!(self.phases[0].material, Dispersed::Bubbles { .. }) {
            return Some("gas expansion is for bubbles of a gas of the gas library (drops and particles keep their density)".into());
        }
        None
    }

    /// Bring the automatic choices up to date with physics `phys` of `setup`.
    pub fn refresh(&mut self, setup: &Setup, phys: &Continuum) {
        let turbulent = phys.turbulence != Turbulence::Laminar;
        let rho_c = match &phys.phases {
            Phases::Single { material } => setup.material(material).map(|m| m.density),
            _ => None,
        };
        let mut first = None;
        for p in self.phases.iter_mut() {
            let particles = matches!(p.material, Dispersed::Particles { .. });
            p.packing_limit.refresh(DispersedPhase::auto_packing(particles));
            if let Some(rho_c) = rho_c {
                let kind = PairKind::of(&p.material, rho_c);
                p.interaction.refresh(kind, turbulent);
                first.get_or_insert(kind);
            }
        }
        self.bubble_induced_turbulence.refresh(Eulerian::auto_bit(first, turbulent));
    }
}

/// What a boundary does with the phases of the Eulerian model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PhaseBc {
    /// What comes in of each dispersed phase through an inlet, or back in through an outlet:
    /// its volume fraction and velocity (phases not listed: their starting fraction, with the
    /// continuous phase's velocity). The continuous phase comes in at the boundary's own
    /// velocity.
    Inflow { phases: Vec<PhaseInflow> },
    /// Degassing ("Degassing boundary"): the dispersed phase leaves with its own velocity and
    /// the continuous phase sees a slip wall: the free surface at the top of a bubble column.
    /// Put it on a wall or a symmetry plane.
    Degassing,
}

/// What comes in of one dispersed phase.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PhaseInflow {
    /// The dispersed phase.
    pub phase: String,
    /// Its volume fraction coming in, 0 to 1.
    pub fraction: f64,
    /// Its velocity, m/s (None: the continuous phase's at the boundary).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity: Option<[f64; 3]>,
    /// Its temperature coming in, K (None: its starting temperature); with heat between the phases.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// The diameter of its bubbles or drops coming in, m (None: the phase's diameter); with the
    /// population balance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diameter: Option<f64>,
}

impl PhaseBc {
    /// A gas inlet: `phase` comes in alone (fraction 1) at `velocity`.
    pub fn gas_inlet(phase: &str, velocity: [f64; 3]) -> PhaseBc {
        PhaseBc::Inflow { phases: vec![PhaseInflow { phase: phase.into(), fraction: 1.0, velocity: Some(velocity), temperature: None, diameter: None }] }
    }

    /// The inflow of phase `name`, if listed.
    pub fn inflow(&self, name: &str) -> Option<&PhaseInflow> {
        match self {
            PhaseBc::Inflow { phases } => phases.iter().find(|p| p.phase == name),
            PhaseBc::Degassing => None,
        }
    }

    /// What is wrong with it on its own, if anything.
    pub fn problem(&self) -> Option<String> {
        if let PhaseBc::Inflow { phases } = self {
            let mut total = 0.0;
            for (i, p) in phases.iter().enumerate() {
                if !(p.fraction.is_finite() && (0.0..=1.0).contains(&p.fraction)) {
                    return Some(format!("{}: the volume fraction coming in must be between 0 and 1", p.phase));
                }
                if p.velocity.is_some_and(|v| !v.iter().all(|x| x.is_finite())) {
                    return Some(format!("{}: the velocity must be three numbers (m/s)", p.phase));
                }
                if phases[..i].iter().any(|o| o.phase == p.phase) {
                    return Some(format!("{} is listed twice", p.phase));
                }
                if p.temperature.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
                    return Some(format!("{}: the temperature coming in must be above 0 K", p.phase));
                }
                if p.diameter.is_some_and(|d| !(d.is_finite() && d > 0.0 && d <= 0.1)) {
                    return Some(format!("{}: the diameter coming in must be above zero and in metres (3 mm is 0.003)", p.phase));
                }
                total += p.fraction;
            }
            if total > 1.0 + 1e-12 {
                return Some("the dispersed phases' fractions coming in add up to more than 1".into());
            }
        }
        None
    }
}

// ------------------------------------------------------------------ the phase pair, resolved

/// A dispersed phase and the continuous one with their interaction, resolved from the case:
/// the formulas the solver and the advisor share.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    pub drag: DragLaw,
    pub lift: LiftModel,
    /// C_vm
    pub virtual_mass: f64,
    pub dispersion: TurbulentDispersion,
    pub lubrication: WallLubrication,
    /// m
    pub diameter: f64,
    /// Continuous phase: density (kg/m³) and viscosity (Pa·s).
    pub rho_c: f64,
    pub mu_c: f64,
    /// Dispersed phase: density (kg/m³) and viscosity (Pa·s; solid particles: the continuous
    /// phase's).
    pub rho_d: f64,
    pub mu_d: f64,
    /// Bubbles or drops, which deform.
    pub fluid: bool,
    /// N/m
    pub surface_tension: f64,
    /// The physics' gravity, m/s² (0 without).
    pub gravity: f64,
    /// The packing limit α_max (1: none).
    pub packing: f64,
    pub kind: PairKind,
}

impl Pair {
    /// The acceleration of the Eötvös numbers: gravity, or standard gravity without it.
    fn g(&self) -> f64 {
        if self.gravity > 0.0 {
            self.gravity
        } else {
            G0
        }
    }

    /// Eötvös number g |ρ_c − ρ_d| d²/σ: buoyancy against surface tension (Clift, Grace & Weber
    /// 1978, *Bubbles, Drops, and Particles*); above about 1 a bubble is no longer round.
    pub fn eotvos(&self) -> f64 {
        crate::mixture::eotvos(self.g(), (self.rho_c - self.rho_d).abs(), self.diameter, self.surface_tension)
    }

    /// Particle Reynolds number ρ_c |u_r| d / μ_c at slip speed `ur` m/s.
    pub fn reynolds(&self, ur: f64) -> f64 {
        self.rho_c * ur.abs() * self.diameter / self.mu_c
    }

    /// C_D·Re of the single-particle laws at Reynolds number `re` (finite as Re → 0).
    fn cd_re(&self, re: f64) -> f64 {
        let re = re.max(0.0);
        let sn = |re: f64| if re >= 1000.0 { 0.44 * re } else { 24.0 * (1.0 + 0.15 * re.powf(0.687)) };
        match self.drag {
            DragLaw::SchillerNaumann | DragLaw::WenYu | DragLaw::Gidaspow => sn(re),
            DragLaw::IshiiZuber => {
                let viscous = 24.0 * (1.0 + 0.1 * re.powf(0.75));
                let inertial = if self.fluid { (2.0 / 3.0 * self.eotvos().sqrt()).min(8.0 / 3.0) } else { 0.45 };
                viscous.max(inertial * re)
            }
            DragLaw::Tomiyama { contamination } => {
                let eo = self.eotvos();
                let deformed = 8.0 / 3.0 * eo / (eo + 4.0) * re;
                let viscous = match contamination {
                    Contamination::Pure => (16.0 * (1.0 + 0.15 * re.powf(0.687))).min(48.0),
                    Contamination::Slightly => (24.0 * (1.0 + 0.15 * re.powf(0.687))).min(72.0),
                    Contamination::Fully => 24.0 * (1.0 + 0.15 * re.powf(0.687)),
                };
                viscous.max(deformed)
            }
        }
    }

    /// The drag coefficient C_D at slip speed `ur` m/s (of one particle; Wen–Yu and Gidaspow at
    /// the continuous-phase fraction `alpha_c`).
    pub fn drag_coefficient(&self, ur: f64, alpha_c: f64) -> f64 {
        let re = match self.drag {
            DragLaw::WenYu | DragLaw::Gidaspow => alpha_c.clamp(0.0, 1.0) * self.reynolds(ur),
            _ => self.reynolds(ur),
        };
        self.cd_re(re) / re.max(1e-300)
    }

    /// K/α_d, kg/(m³ s): the drag per unit volume and unit dispersed fraction, at dispersed
    /// fraction `alpha_d` and slip speed `ur` m/s (finite as α_d → 0; the drag force on the
    /// dispersed phase is K (u_c − u_d)). Below the packing limit it grows without bound over
    /// the last [`PACKING_RAMP`], so a packed bed moves with its fluid.
    pub fn drag_per_fraction(&self, alpha_d: f64, ur: f64) -> f64 {
        let a = alpha_d.clamp(0.0, 1.0);
        let ac = (1.0 - a).max(1e-6);
        let ur = ur.abs();
        let d2 = self.diameter * self.diameter;
        let k = match self.drag {
            DragLaw::SchillerNaumann | DragLaw::IshiiZuber | DragLaw::Tomiyama { .. } => 0.75 * self.cd_re(self.reynolds(ur)) * self.mu_c / d2,
            DragLaw::WenYu => self.wen_yu(ac, ur),
            DragLaw::Gidaspow if ac > GIDASPOW_SWITCH => self.wen_yu(ac, ur),
            DragLaw::Gidaspow => 150.0 * a * self.mu_c / (ac * d2) + 1.75 * self.rho_c * ur / self.diameter,
        };
        k * self.packing_factor(a)
    }

    /// Wen & Yu's K/α_d: ¾ C_D(α_c Re) α_c ρ_c |u_r| α_c^−2.65 / d.
    fn wen_yu(&self, ac: f64, ur: f64) -> f64 {
        0.75 * self.cd_re(ac * self.reynolds(ur)) * self.mu_c / (self.diameter * self.diameter) * ac.powf(-2.65)
    }

    /// How much the drag grows near the packing limit: 1 below the last [`PACKING_RAMP`], then
    /// up to [`PACKING_DRAG`] at the limit.
    pub fn packing_factor(&self, alpha_d: f64) -> f64 {
        if self.packing >= 1.0 {
            return 1.0;
        }
        let ramp = PACKING_RAMP.min(0.5 * self.packing);
        let r = ((self.packing - alpha_d) / ramp).clamp(1.0 / PACKING_DRAG, 1.0);
        1.0 / r
    }

    /// The slip speed |u_d − u_c| of a uniform swarm at fraction `alpha_d` that drag holds
    /// against buoyancy, m/s: K u_r = α_d α_c |ρ_d − ρ_c| g (the steady balance of both phases'
    /// momentum with the mixture's hydrostatic pressure gradient ∇p = ρ_m g), solved with the
    /// drag law. At α_d → 0 it is one particle's terminal velocity. Exact for the model: a
    /// uniform swarm in a closed column settles or rises at it.
    pub fn uniform_slip(&self, alpha_d: f64) -> f64 {
        let a = alpha_d.clamp(0.0, 1.0);
        let dr = (self.rho_d - self.rho_c).abs();
        if !(self.gravity > 0.0 && dr > 0.0 && self.diameter > 0.0 && self.mu_c > 0.0) {
            return 0.0;
        }
        let target = (1.0 - a) * dr * self.gravity;
        if target <= 0.0 {
            return 0.0;
        }
        // (K/α_d) u rises monotonically with u for every law: bisection in ln u
        let f = |u: f64| self.drag_per_fraction(a, u) * u - target;
        let (mut lo, mut hi) = (1e-14_f64.ln(), 1e4_f64.ln());
        if f(hi.exp()) < 0.0 {
            return hi.exp();
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid.exp()) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo < 1e-14 {
                break;
            }
        }
        (0.5 * (lo + hi)).exp()
    }

    /// One particle's or bubble's terminal velocity in the still continuous phase, m/s.
    pub fn terminal(&self) -> f64 {
        self.uniform_slip(0.0)
    }

    /// The relaxation time of one particle or bubble, s: how fast its slip follows the forces,
    /// (ρ_d + C_vm ρ_c) / (K/α_d) at the terminal velocity. Against a flow time it gives the
    /// Stokes number.
    pub fn relaxation_time(&self) -> f64 {
        let k = self.drag_per_fraction(0.0, self.terminal());
        (self.rho_d + self.virtual_mass * self.rho_c) / k.max(1e-300)
    }

    /// Tomiyama et al.'s (2002) lift coefficient at slip speed `ur` (Eo_d with the largest
    /// horizontal size of the deformed bubble, d_H = d (1 + 0.163 Eo^0.757)^(1/3), Wellek,
    /// Agrawal & Skelland 1966, AIChE J. 12, 854–862); the constant you gave; 0 without lift.
    pub fn lift_coefficient(&self, ur: f64) -> f64 {
        match self.lift {
            LiftModel::None => 0.0,
            LiftModel::Constant { coefficient } => coefficient,
            LiftModel::Tomiyama => tomiyama_lift(self.reynolds(ur), self.eotvos_horizontal()),
        }
    }

    /// The Eötvös number with the bubble's largest horizontal size (Tomiyama et al. 2002).
    pub fn eotvos_horizontal(&self) -> f64 {
        let eo = self.eotvos();
        let dh = self.diameter * (1.0 + 0.163 * eo.powf(0.757)).cbrt();
        crate::mixture::eotvos(self.g(), (self.rho_c - self.rho_d).abs(), dh, self.surface_tension)
    }

    /// The bubble diameter at which Tomiyama's lift changes sign (f(Eo_d) = 0 at Eo_d ≈ 6.0, about
    /// 5.8 mm for air in water), m; None when the phases are not bubbles in a liquid.
    pub fn lift_reversal_diameter(&self) -> Option<f64> {
        if self.kind != PairKind::BubblesInLiquid {
            return None;
        }
        // the root of f between Eo_d = 4 (f > 0) and 10.7 (f < 0)
        let (mut lo, mut hi) = (4.0_f64, 10.7_f64);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if tomiyama_f(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let root = 0.5 * (lo + hi);
        // the diameter with that Eo_d (it grows with the diameter)
        let eod = |d: f64| Pair { diameter: d, ..*self }.eotvos_horizontal();
        let (mut lo, mut hi) = (1e-6_f64, 1.0_f64);
        for _ in 0..200 {
            let mid = (lo * hi).sqrt();
            if eod(mid) < root {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some((lo * hi).sqrt())
    }
}

/// Tomiyama et al.'s (2002) f(Eo_d) = 0.00105 Eo_d³ − 0.0159 Eo_d² − 0.0204 Eo_d + 0.474.
pub fn tomiyama_f(eod: f64) -> f64 {
    0.00105 * eod.powi(3) - 0.0159 * eod * eod - 0.0204 * eod + 0.474
}

/// Tomiyama, Tamai, Zun & Hosokawa (2002), *Transverse migration of single bubbles in simple
/// shear flows*, Chem. Eng. Sci. 57, 1849–1858: C_L = min(0.288 tanh(0.121 Re), f(Eo_d)) for
/// Eo_d < 4, f(Eo_d) for 4 ≤ Eo_d ≤ 10.7; above 10.7 held at f(10.7) ≈ −0.28 (their data end
/// there).
pub fn tomiyama_lift(re: f64, eod: f64) -> f64 {
    if eod < 4.0 {
        (0.288 * (0.121 * re.max(0.0)).tanh()).min(tomiyama_f(eod))
    } else {
        tomiyama_f(eod.min(10.7))
    }
}

/// The 1-D estimate of a bubble column's gas hold-up at superficial gas velocity `j_g` m/s with
/// the liquid at rest on average: the bubbles rise at the slip of a uniform swarm, so α_g =
/// j_g / u_r(α_g) (the drift-flux relation α_g = j_g / (j_g + u_gj), u_gj = α_c u_r, with the
/// liquid's superficial velocity zero), solved by fixed point.
pub fn column_holdup(pair: &Pair, j_g: f64) -> f64 {
    let mut a: f64 = 0.0;
    for _ in 0..200 {
        let ur = pair.uniform_slip(a).max(1e-12);
        let next = (j_g / ur).min(pair.packing.min(0.99));
        if (next - a).abs() < 1e-14 {
            return next;
        }
        a = 0.5 * (a + next);
    }
    a
}

// ------------------------------------------------------------------ commands

fn physics_mut<'a>(setup: &'a mut Setup, name: &str) -> Result<&'a mut Continuum, String> {
    let i = setup.physics.find(name).ok_or_else(|| format!("no physics named \"{name}\""))?;
    Ok(setup.physics.get_mut(i).expect("found"))
}

fn check_materials(setup: &Setup, e: &Eulerian) -> Result<(), String> {
    for p in &e.phases {
        if let Dispersed::Material { material } = &p.material {
            if setup.material(material).is_none() {
                return Err(format!("material \"{material}\" is not defined: add it first (material.add)"));
            }
        }
    }
    Ok(())
}

/// `eulerian.set`: switch the Eulerian model on with its settings, or off (None); off clears
/// the boundaries' phase conditions of the physics' regions. A physics with the mixture model
/// is refused: one or the other.
pub fn set(setup: &mut Setup, physics: &str, eulerian: Option<Eulerian>) -> Result<NodePath, String> {
    if let Some(p) = eulerian.as_ref().and_then(|e| e.problem()) {
        return Err(p);
    }
    if let Some(e) = &eulerian {
        check_materials(setup, e)?;
    }
    let c = physics_mut(setup, physics)?;
    if eulerian.is_some() && c.mixture.is_some() {
        return Err(format!(
            "physics \"{physics}\" has the mixture model: switch it off first (mixture.set with null); a physics takes the mixture or the Eulerian model, not both"
        ));
    }
    let off = eulerian.is_none();
    c.eulerian = eulerian;
    c.provenance.touch();
    if off {
        for r in setup.regions.0.iter_mut().filter(|r| r.physics == physics) {
            for b in r.boundaries.0.iter_mut() {
                b.eulerian = None;
            }
        }
    }
    refresh(setup);
    Ok(NodePath::new(&["physics", physics, "eulerian"]))
}

/// `eulerian.phase`: add a dispersed phase to a physics' Eulerian model, or replace the one of
/// that name (one dispersed phase for now).
pub fn set_phase(setup: &mut Setup, physics: &str, phase: DispersedPhase) -> Result<NodePath, String> {
    if let Some(p) = phase.problem() {
        return Err(p);
    }
    if let Dispersed::Material { material } = &phase.material {
        if setup.material(material).is_none() {
            return Err(format!("material \"{material}\" is not defined: add it first (material.add)"));
        }
    }
    let c = physics_mut(setup, physics)?;
    let e = c.eulerian.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no Eulerian model: switch it on first (eulerian.set)"))?;
    let name = phase.name.clone();
    match e.phases.iter().position(|p| p.name == name) {
        Some(i) => e.phases[i] = phase,
        None if e.phases.is_empty() => e.phases.push(phase),
        None => {
            return Err(format!("the Eulerian model takes one dispersed phase for now, and physics \"{physics}\" has {}: change that one (give the same name)", e.phases[0].name))
        }
    }
    c.provenance.touch();
    refresh(setup);
    Ok(NodePath::new(&["physics", physics, "eulerian", &name]))
}

/// `eulerian.interaction`: set the interaction models (drag, lift, virtual mass, turbulent
/// dispersion, wall lubrication, surface tension) of a dispersed phase with the continuous one.
/// Models left out are automatic.
pub fn set_interaction(setup: &mut Setup, physics: &str, phase: &str, interaction: Interaction) -> Result<NodePath, String> {
    if let Some(p) = interaction.problem() {
        return Err(p);
    }
    let c = physics_mut(setup, physics)?;
    let e = c.eulerian.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no Eulerian model: switch it on first (eulerian.set)"))?;
    let p = e.phases.iter_mut().find(|p| p.name == phase).ok_or_else(|| format!("the Eulerian model of physics \"{physics}\" has no dispersed phase \"{phase}\""))?;
    p.interaction = interaction;
    c.provenance.touch();
    refresh(setup);
    Ok(NodePath::new(&["physics", physics, "eulerian", phase]))
}

/// `eulerian.population`: switch the population balance (bubble or drop sizes that change by
/// break-up and coalescence) of the dispersed phase on with its settings, or off (None).
pub fn set_population(setup: &mut Setup, physics: &str, population: Option<crate::eulerian_pop::PopulationBalance>) -> Result<NodePath, String> {
    let c = physics_mut(setup, physics)?;
    let e = c.eulerian.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no Eulerian model: switch it on first (eulerian.set)"))?;
    let mut next = e.clone();
    next.population = population;
    if let Some(p) = next.problem() {
        return Err(p);
    }
    *e = next;
    c.provenance.touch();
    refresh(setup);
    Ok(NodePath::new(&["physics", physics, "eulerian"]))
}

/// `eulerian.heat`: the interphase heat transfer model of the Eulerian model.
pub fn set_heat(setup: &mut Setup, physics: &str, heat: crate::eulerian_pop::HeatTransfer) -> Result<NodePath, String> {
    if let Some(p) = heat.problem() {
        return Err(p);
    }
    let c = physics_mut(setup, physics)?;
    let e = c.eulerian.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no Eulerian model: switch it on first (eulerian.set)"))?;
    e.heat = heat;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "eulerian"]))
}

/// `eulerian.expansion`: the dispersed gas as an ideal gas at the local pressure.
pub fn set_expansion(setup: &mut Setup, physics: &str, enabled: bool) -> Result<NodePath, String> {
    let c = physics_mut(setup, physics)?;
    let e = c.eulerian.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no Eulerian model: switch it on first (eulerian.set)"))?;
    let mut next = e.clone();
    next.gas_expansion = enabled;
    if let Some(p) = next.problem() {
        return Err(p);
    }
    *e = next;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "eulerian"]))
}

/// `boundary.eulerian`: what a boundary does with the phases (None: the default for its kind:
/// inlets bring each dispersed phase's starting fraction at the continuous phase's velocity,
/// walls let none through).
pub fn set_boundary(setup: &mut Setup, region: &str, name: &str, bc: Option<PhaseBc>) -> Result<NodePath, String> {
    if let Some(p) = bc.as_ref().and_then(|b| b.problem()) {
        return Err(p);
    }
    let ri = setup.regions.find(region).ok_or_else(|| format!("no region named \"{region}\""))?;
    let physics = setup.regions.get(ri).expect("found").physics.clone();
    if let (Some(PhaseBc::Inflow { phases }), Some(e)) = (&bc, setup.physics.by_name(&physics).and_then(|c| c.eulerian.as_ref())) {
        if let Some(p) = phases.iter().find(|p| e.phase(&p.phase).is_none()) {
            return Err(format!("the Eulerian model of physics \"{physics}\" has no dispersed phase \"{}\"", p.phase));
        }
    }
    let r = setup.regions.get_mut(ri).expect("found");
    let bi = r.boundaries.find(name).ok_or_else(|| format!("no boundary named \"{name}\""))?;
    let b = r.boundaries.get_mut(bi).expect("found");
    match &bc {
        Some(PhaseBc::Degassing) if !matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry) => {
            return Err(format!(
                "boundary \"{name}\" is not a wall: degassing belongs on the liquid's surface as a wall (or a symmetry plane), which the continuous phase does not cross"
            ))
        }
        Some(PhaseBc::Inflow { .. }) if !matches!(b.kind, BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. }) => {
            return Err(format!("boundary \"{name}\" is not an inlet or an outlet: phases come in through inlets (and back through outlets)"))
        }
        _ => {}
    }
    b.eulerian = bc;
    b.provenance.touch();
    Ok(NodePath::new(&["regions", region, name]))
}

/// The automatic values of every physics' Eulerian model: the interaction models from what the
/// phases are, the packing limits, bubble-induced turbulence.
pub fn refresh(setup: &mut Setup) {
    let fresh: Vec<Option<Eulerian>> = setup
        .physics
        .0
        .iter()
        .map(|c| {
            c.eulerian.as_ref().map(|e| {
                let mut e = e.clone();
                e.refresh(setup, c);
                e
            })
        })
        .collect();
    for (c, e) in setup.physics.0.iter_mut().zip(fresh) {
        if let Some(e) = e {
            if c.eulerian.as_ref() != Some(&e) {
                c.eulerian = Some(e);
            }
        }
    }
}

// ------------------------------------------------------------------ case checks

/// The highest side of the domain against gravity `g`: the domain surface a bubble column's
/// liquid surface is on ("domain/z+" for gravity along −Z).
pub fn top_surface(g: [f64; 3]) -> Option<&'static str> {
    let (i, gi) = g.iter().enumerate().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))?;
    if *gi == 0.0 {
        return None;
    }
    let k = 2 * i + usize::from(*gi < 0.0);
    crate::setup::DOMAIN_SURFACES.get(k).copied()
}

/// The turbulence models the Eulerian solver runs with.
pub fn turbulence_supported(t: Turbulence) -> bool {
    matches!(t, Turbulence::Laminar | Turbulence::KOmegaSst | Turbulence::KOmega | Turbulence::StandardKEpsilon | Turbulence::RealizableKEpsilon | Turbulence::RngKEpsilon)
}

/// The case check's findings on the Eulerian models and the boundaries' phase conditions.
pub fn issues(setup: &Setup) -> Vec<Issue> {
    let mut v = vec![];
    for c in setup.physics.iter() {
        let Some(e) = &c.eulerian else { continue };
        let node = NodePath::new(&["physics", &c.name, "eulerian"]);
        let off = json!({"physics": c.name, "eulerian": null});
        if let Some(p) = e.problem() {
            v.push(Issue::error(node.clone(), p).rule("eulerian.settings"));
        }
        if c.mixture.is_some() {
            v.push(
                Issue::error(node.clone(), "this physics has both the mixture and the Eulerian multiphase model: it takes one of them")
                    .rule("eulerian.mixture")
                    .fix("Switch the mixture model off", "mixture.set", json!({"physics": c.name, "mixture": null}))
                    .hint("the mixture model is lighter for small bubbles or particles that follow the flow; the Eulerian model gives each phase its own velocity"),
            );
        }
        if c.free_surface() {
            v.push(
                Issue::error(node.clone(), "the Eulerian model works with one continuous fluid; with a free surface it is not available yet").rule("eulerian.free_surface").fix(
                    "Switch the Eulerian model off",
                    "eulerian.set",
                    off.clone(),
                ),
            );
            continue;
        }
        if c.time != Time::Transient {
            v.push(Issue::error(node.clone(), "the Eulerian model runs in time (transient) only").rule("eulerian.steady").fix(
                "Run in time",
                "physics.set",
                json!({"name": c.name, "time": "transient"}),
            ));
        }
        if !c.equation_of_state.is_constant_density() {
            v.push(
                Issue::error(node.clone(), "the Eulerian model keeps the density of each phase constant; this physics is an ideal gas, whose density follows pressure and temperature")
                    .rule("eulerian.compressible")
                    .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": {"type": "constant_density"}})),
            );
        }
        // (gases, reactions and fires bring a density model with them, and are said themselves)
        if !c.density.is_constant() && c.species.is_none() && c.fires.is_empty() {
            v.push(Issue::error(node.clone(), "each phase of the Eulerian model has a constant density: the density model must be constant").rule("eulerian.density_model").fix(
                "Use constant density",
                "density.set",
                json!({"physics": c.name, "density": crate::species::DensityModel::Constant}),
            ));
        }
        if let Some(en) = &c.energy {
            if en.buoyancy {
                let mut plain = en.clone();
                plain.buoyancy = false;
                v.push(
                    Issue::error(node.clone(), "temperature-driven buoyancy (Boussinesq) of the continuous phase is not carried with the Eulerian model yet")
                        .rule("eulerian.energy_buoyancy")
                        .fix("Switch the buoyancy off", "energy.set", json!({"physics": c.name, "energy": plain})),
                );
            }
            if en.radiation.is_some() {
                let mut plain = en.clone();
                plain.radiation = None;
                v.push(
                    Issue::error(node.clone(), "thermal radiation is not carried with the Eulerian model")
                        .rule("eulerian.energy_radiation")
                        .fix("Switch radiation off", "energy.set", json!({"physics": c.name, "energy": plain})),
                );
            }
            if let Phases::Single { material } = &c.phases {
                if setup.material(material).is_some_and(|m| m.thermal.is_none()) {
                    v.push(
                        Issue::error(node.clone(), format!("heat between the phases needs the specific heat and the conductivity of {material}"))
                            .rule("eulerian.energy_properties")
                            .hint("give the material heat properties (material.set with thermal), or pick Water or Air from the library"),
                    );
                }
            }
            for p in &e.phases {
                let missing = match &p.material {
                    Dispersed::Particles { .. } => p.thermal.is_none(),
                    Dispersed::Material { material } => p.thermal.is_none() && setup.material(material).is_some_and(|m| m.thermal.is_none()),
                    Dispersed::Bubbles { .. } => false,
                };
                if missing {
                    v.push(
                        Issue::error(node.child(&p.name), format!("heat between the phases needs the specific heat and the conductivity of {}", p.name))
                            .rule("eulerian.particles_thermal")
                            .hint("set its specific heat and conductivity (eulerian.phase with thermal: sand 800 J/(kg·K) and 1.4 W/(m·K))"),
                    );
                }
            }
        } else {
            for p in &e.phases {
                if p.temperature.is_some() || p.thermal.is_some() {
                    v.push(
                        Issue::warning(node.child(&p.name), format!("{} has a temperature or heat properties, but the physics has no energy equation: they are ignored", p.name))
                            .rule("eulerian.heat_unused")
                            .fix("Switch heat on", "energy.set", json!({"physics": c.name, "energy": crate::setup::Energy::at(crate::setup::Energy::STANDARD_TEMPERATURE)})),
                    );
                }
            }
        }
        if let Some(pop) = &e.population {
            let laminar = c.turbulence == Turbulence::Laminar;
            if laminar && pop.dissipation_floor <= 0.0 && pop.needs_dissipation() {
                let mut with_floor = pop.clone();
                with_floor.dissipation_floor = 0.01;
                v.push(
                    Issue::warning(node.clone(), "the population balance of a laminar run has no break-up or coalescence: both are driven by the turbulent dissipation rate")
                        .rule("eulerian.population_laminar")
                        .fix("Hold the dissipation rate at 0.01 m²/s³ at least", "eulerian.population", json!({"physics": c.name, "population": with_floor}))
                        .hint("or choose a turbulence model; a bubble column's own turbulence is a few 0.01 to 0.1 m²/s³"),
                );
            }
        }
        if c.species.is_some() {
            v.push(Issue::error(node.clone(), "gas mixtures and the Eulerian model together are not available yet").rule("eulerian.species").fix(
                "Remove the gases",
                "species.set",
                json!({"physics": c.name, "species": null}),
            ));
        }
        if c.particles.is_some() {
            v.push(Issue::error(node.clone(), "Lagrangian particles do not ride on the Eulerian model's flow yet").rule("eulerian.particles").fix(
                "Switch the particles off",
                "particles.set",
                json!({"physics": c.name, "particles": null}),
            ));
        }
        let null = |field: &str| {
            let mut p = json!({"physics": c.name});
            p[field] = serde_json::Value::Null;
            p
        };
        let named = |name: &str| json!({"physics": c.name, "name": name});
        let mut unsupported: Vec<(String, String, &str, serde_json::Value)> = vec![];
        unsupported.extend(c.fires.iter().map(|f| (format!("fire \"{}\"", f.name), format!("Remove {}", f.name), "fire.remove", named(&f.name))));
        unsupported.extend(c.scalars.iter().map(|s| (format!("scalar \"{}\"", s.name), format!("Remove {}", s.name), "scalar.remove", named(&s.name))));
        for (on, what, command, field) in [
            (c.film.is_some(), "a liquid film", "film.set", "film"),
            (c.solar.is_some(), "a solar load", "solar.set", "solar"),
            (c.cavitation.is_some(), "cavitation", "cavitation.set", "cavitation"),
            (c.multiphase.is_some(), "more free-surface fluids", "multiphase.set", "multiphase"),
        ] {
            if on {
                unsupported.push((what.into(), format!("Take {what} away"), command, null(field)));
            }
        }
        for (what, label, command, params) in unsupported {
            v.push(
                Issue::error(node.clone(), format!("{what} does not run with the Eulerian model yet"))
                    .rule("eulerian.unsupported")
                    .fix(label, command, params)
                    .hint("Or switch the Eulerian model off (eulerian.set with eulerian null)."),
            );
        }
        if !turbulence_supported(c.turbulence) {
            v.push(
                Issue::error(
                    node.clone(),
                    format!("the Eulerian model runs laminar, with k-ε (standard, RNG, realizable) or with k-ω (SST or standard), not with {}", c.turbulence.id()),
                )
                .rule("eulerian.turbulence")
                .fix("Use k-ω SST", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()})),
            );
        }
        let g = c.gravity.unwrap_or([0.0; 3]);
        if g == [0.0; 3] {
            v.push(Issue::warning(node.clone(), "without gravity the phases do not separate: bubbles do not rise and particles do not settle").rule("eulerian.gravity_off").fix(
                "Switch gravity on",
                "physics.set",
                json!({"name": c.name, "gravity": crate::setup::STANDARD_GRAVITY}),
            ));
        }
        for p in &e.phases {
            let pn = node.child(&p.name);
            if let Dispersed::Material { material } = &p.material {
                if setup.material(material).is_none() {
                    v.push(Issue::error(pn.clone(), format!("the drops' material \"{material}\" is not defined: add it under materials")).rule("eulerian.material_unknown"));
                }
            }
            if let Ok(pair) = p.pair(setup, c) {
                if pair.kind == PairKind::GasInGas {
                    v.push(Issue::error(pn.clone(), format!("{} are bubbles of a gas in a gas, which is not a dispersed flow", p.name)).rule("eulerian.gas_in_gas"));
                }
                if (pair.rho_d - pair.rho_c).abs() <= 1e-9 * pair.rho_c {
                    v.push(
                        Issue::info(pn.clone(), format!("{} is as dense as the continuous phase: it has no slip and simply goes with the flow", p.name)).rule("eulerian.no_slip"),
                    );
                }
            }
        }
        let regions: Vec<&crate::setup::Region> = setup.regions.iter().filter(|r| r.physics == c.name).collect();
        // a column of bubbles needs a top they can leave through
        let bubbles = e.phases.iter().any(|p| p.pair(setup, c).is_ok_and(|q| q.kind == PairKind::BubblesInLiquid));
        if bubbles && g != [0.0; 3] {
            for r in &regions {
                let open = r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Outlet { .. }) || matches!(b.eulerian, Some(PhaseBc::Degassing)));
                if open {
                    continue;
                }
                let top = top_surface(g);
                let wall =
                    top.and_then(|t| r.boundaries.iter().find(|b| b.surfaces.iter().any(|s| s == t) && matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry)));
                let mut issue = Issue::warning(
                    NodePath::new(&["regions", &r.name]),
                    format!("bubbles in region {} have no way out: give the liquid's surface at the top a degassing condition, or an outlet", r.name),
                )
                .rule("eulerian.no_degassing");
                if let Some(b) = wall {
                    issue = issue.fix(format!("Make {} degassing", b.name), "boundary.eulerian", json!({"region": r.name, "name": b.name, "eulerian": {"type": "degassing"}}));
                }
                v.push(issue);
            }
        }
        // a closed domain with an inlet: what comes in cannot leave
        for r in &regions {
            let inlet = r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Inlet { .. }));
            let out = r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::Outlet { .. }) || matches!(b.eulerian, Some(PhaseBc::Degassing)));
            if inlet && !out {
                v.push(
                    Issue::error(NodePath::new(&["regions", &r.name]), format!("region {} has an inlet but no outlet or degassing boundary: what comes in cannot leave", r.name))
                        .rule("eulerian.no_way_out"),
                );
            }
        }
    }
    for r in setup.regions.iter() {
        let phys = setup.physics.by_name(&r.physics);
        let model = phys.and_then(|c| c.eulerian.as_ref());
        for b in r.boundaries.iter() {
            let Some(bc) = &b.eulerian else { continue };
            let bn = NodePath::new(&["regions", &r.name, &b.name]);
            let clear = json!({"region": r.name, "name": b.name, "eulerian": null});
            let Some(e) = model else {
                v.push(
                    Issue::warning(bn, format!("boundary \"{}\" has a phase condition, but physics \"{}\" has no Eulerian model; it is ignored", b.name, r.physics))
                        .rule("boundary.eulerian_unused")
                        .fix("Remove the condition", "boundary.eulerian", clear),
                );
                continue;
            };
            if let Some(p) = bc.problem() {
                v.push(Issue::error(bn.clone(), format!("boundary \"{}\": {p}", b.name)).rule("boundary.eulerian_settings"));
            }
            match bc {
                PhaseBc::Degassing if !matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry) => {
                    v.push(Issue::error(bn.clone(), format!("boundary \"{}\" degasses but is not a wall or a symmetry plane", b.name)).rule("boundary.eulerian_degassing").fix(
                        "Remove the condition",
                        "boundary.eulerian",
                        clear.clone(),
                    ))
                }
                PhaseBc::Inflow { .. } if !matches!(b.kind, BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. }) => {
                    v.push(Issue::error(bn.clone(), format!("boundary \"{}\" lets phases in but is not an inlet or an outlet", b.name)).rule("boundary.eulerian_inflow").fix(
                        "Remove the condition",
                        "boundary.eulerian",
                        clear.clone(),
                    ))
                }
                PhaseBc::Inflow { phases } => {
                    for p in phases {
                        if e.phase(&p.phase).is_none() {
                            v.push(
                                Issue::error(bn.clone(), format!("boundary \"{}\" names dispersed phase \"{}\", which physics \"{}\" does not have", b.name, p.phase, r.physics))
                                    .rule("boundary.eulerian_phase_unknown")
                                    .fix("Remove the condition", "boundary.eulerian", clear.clone()),
                            );
                        }
                    }
                }
                _ => {}
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::SetupEdit;

    fn water() -> Setup {
        serde_json::from_value(json!({
            "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Column", "physics": "Water",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Sparger", "surfaces": ["domain/y-"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0]},
                            {"name": "Walls", "surfaces": ["domain/x-", "domain/x+"], "type": "wall"},
                            {"name": "Surface", "surfaces": ["domain/y+"], "type": "wall", "slip": true}]}]
        }))
        .unwrap()
    }

    fn edit(s: &mut Setup, v: serde_json::Value) -> Result<(), String> {
        let e: SetupEdit = serde_json::from_value(v).map_err(|e| e.to_string())?;
        s.apply(e).map(|_| ())
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues().into_iter().map(|i| i.rule).collect()
    }

    fn pair(e: &Eulerian, s: &Setup) -> Pair {
        e.phases[0].pair(s, s.physics.by_name("Water").unwrap()).unwrap()
    }

    #[test]
    fn the_automatic_models_follow_the_phases() {
        let mut s = water();
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::air_bubbles()})).unwrap();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        let i = &e.phases[0].interaction;
        assert_eq!(i.drag.value, DragLaw::Tomiyama { contamination: Contamination::Slightly });
        assert_eq!(i.lift.value, LiftModel::Tomiyama);
        assert_eq!(i.virtual_mass.value, 0.5);
        assert_eq!(i.wall_lubrication.value, WallLubrication::antal());
        // laminar: no turbulent dispersion, no bubble-induced turbulence
        assert_eq!(i.turbulent_dispersion.value, TurbulentDispersion::None);
        assert_eq!(e.bubble_induced_turbulence.value, BubbleInducedTurbulence::None);
        assert_eq!(e.phases[0].packing_limit.value, 1.0);
        // turbulent: Burns and Sato
        edit(&mut s, json!({"command": "physics.set", "name": "Water", "turbulence": "k_omega_sst"})).unwrap();
        s.refresh_auto();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        assert_eq!(e.phases[0].interaction.turbulent_dispersion.value, TurbulentDispersion::burns());
        assert_eq!(e.bubble_induced_turbulence.value, BubbleInducedTurbulence::sato());
        // sand in water: Gidaspow, no lift, packing 0.62
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::sand()})).unwrap();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        assert_eq!(e.phases[0].interaction.drag.value, DragLaw::Gidaspow);
        assert_eq!(e.phases[0].interaction.lift.value, LiftModel::None);
        assert_eq!(e.phases[0].packing_limit.value, PACKING_LIMIT);
        assert!(e.phases[0].interaction.drag.explain("drag").contains("Gidaspow"));
        // a law you set stays
        let mut i = e.phases[0].interaction.clone();
        i.drag = Resolved::user(DragLaw::SchillerNaumann);
        edit(&mut s, json!({"command": "eulerian.interaction", "physics": "Water", "phase": "Sand", "interaction": i})).unwrap();
        s.refresh_auto();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        assert_eq!(e.phases[0].interaction.drag.value, DragLaw::SchillerNaumann);
        // a bare law in a case file is yours too, and models left out are automatic
        let i: Interaction = serde_json::from_value(json!({"drag": {"type": "ishii_zuber"}})).unwrap();
        assert!(i.drag.locked && !i.lift.locked);
    }

    #[test]
    fn the_uniform_slip_balances_drag_and_buoyancy() {
        let mut s = water();
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::sand()})).unwrap();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        let mut p = pair(&e, &s);
        // Stokes: tiny particles, Schiller–Naumann tends to Stokes' law
        p.diameter = 2e-6;
        p.drag = DragLaw::SchillerNaumann;
        let stokes = (p.rho_d - p.rho_c) * p.gravity * p.diameter * p.diameter / (18.0 * p.mu_c);
        assert!((p.terminal() / stokes - 1.0).abs() < 1e-3, "{} {stokes}", p.terminal());
        // exact balance at a fraction, every law
        for law in DragLaw::ALL {
            p.drag = law;
            p.diameter = 2e-4;
            for a in [0.0, 0.05, 0.3] {
                let u = p.uniform_slip(a);
                let lhs = p.drag_per_fraction(a, u) * u;
                let rhs = (1.0 - a) * (p.rho_d - p.rho_c) * p.gravity;
                assert!((lhs / rhs - 1.0).abs() < 1e-9, "{law:?} {a}: {lhs} {rhs}");
            }
            // hindered: slower in a crowd
            assert!(p.uniform_slip(0.3) < p.uniform_slip(0.0), "{law:?}");
        }
        // at the packing limit the drag locks the bed to its fluid
        p.drag = DragLaw::Gidaspow;
        assert!(p.uniform_slip(PACKING_LIMIT) < 1e-5 * p.terminal());
    }

    #[test]
    fn bubbles_rise_at_published_speeds_and_lift_turns_over() {
        let mut s = water();
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::air_bubbles()})).unwrap();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        let p = pair(&e, &s);
        // 3 mm air bubbles in tap water rise at about 0.2 to 0.25 m/s (Clift, Grace & Weber 1978)
        let u = p.terminal();
        assert!((0.18..0.3).contains(&u), "{u}");
        // the relaxation time is short: a few milliseconds
        assert!(p.relaxation_time() < 0.05, "{}", p.relaxation_time());
        // Tomiyama's lift: positive for small bubbles, negative for large; the reversal near
        // 5.8 mm in water
        let small = Pair { diameter: 3e-3, ..p };
        let large = Pair { diameter: 8e-3, ..p };
        assert!(small.lift_coefficient(0.2) > 0.0 && large.lift_coefficient(0.2) < 0.0);
        let d = p.lift_reversal_diameter().unwrap();
        assert!((5.0e-3..6.5e-3).contains(&d), "{d}");
        assert!((tomiyama_f(10.7) + 0.278).abs() < 0.01);
        // the 1-D hold-up: α = j_g / u_r(α)
        let a = column_holdup(&p, 0.01);
        assert!((a * p.uniform_slip(a) / 0.01 - 1.0).abs() < 1e-9, "{a}");
    }

    #[test]
    fn commands_and_checks() {
        let mut s = water();
        // steady physics, no way out, both models
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::air_bubbles()})).unwrap();
        let r = rules(&s);
        assert!(r.contains(&"eulerian.no_degassing".to_string()), "{r:?}");
        assert!(r.contains(&"eulerian.no_way_out".to_string()), "{r:?}");
        // the fix makes the top degassing
        let issue = s.issues().into_iter().find(|i| i.rule == "eulerian.no_degassing").unwrap();
        let fix = issue.fix.clone().unwrap();
        assert_eq!(fix.command, "boundary.eulerian");
        let mut p = fix.params.clone();
        p["command"] = json!("boundary.eulerian");
        edit(&mut s, p).unwrap();
        let r = rules(&s);
        assert!(!r.contains(&"eulerian.no_degassing".to_string()) && !r.contains(&"eulerian.no_way_out".to_string()), "{r:?}");
        // a gas inlet
        edit(&mut s, json!({"command": "boundary.eulerian", "region": "Column", "name": "Sparger", "eulerian": PhaseBc::gas_inlet("Air", [0.0, 0.1, 0.0])})).unwrap();
        // an unknown phase, a fraction above 1, an inflow on a wall, degassing on an inlet
        assert!(edit(&mut s, json!({"command": "boundary.eulerian", "region": "Column", "name": "Sparger", "eulerian": PhaseBc::gas_inlet("Steam", [0.0; 3])})).is_err());
        assert!(edit(
            &mut s,
            json!({"command": "boundary.eulerian", "region": "Column", "name": "Sparger", "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.5}]}})
        )
        .is_err());
        assert!(edit(&mut s, json!({"command": "boundary.eulerian", "region": "Column", "name": "Walls", "eulerian": PhaseBc::gas_inlet("Air", [0.0; 3])})).is_err());
        assert!(edit(&mut s, json!({"command": "boundary.eulerian", "region": "Column", "name": "Sparger", "eulerian": {"type": "degassing"}})).is_err());
        assert!(rules(&s).iter().all(|r| !r.starts_with("eulerian.") && !r.starts_with("boundary.eulerian")), "{:?}", rules(&s));
        // a dispersed phase without a diameter, a second phase
        let mut bad = DispersedPhase::air_bubbles();
        bad.diameter = 0.0;
        assert!(edit(&mut s, json!({"command": "eulerian.phase", "physics": "Water", "phase": bad})).unwrap_err().contains("diameter"));
        assert!(edit(&mut s, json!({"command": "eulerian.phase", "physics": "Water", "phase": DispersedPhase::sand()})).unwrap_err().contains("one dispersed phase"));
        let mut big = DispersedPhase::air_bubbles();
        big.diameter = 6e-3;
        edit(&mut s, json!({"command": "eulerian.phase", "physics": "Water", "phase": big})).unwrap();
        assert_eq!(s.physics.by_name("Water").unwrap().eulerian.as_ref().unwrap().phases[0].diameter, 6e-3);
        // the mixture model as well: refused by the command, an error with a fix in a file
        let mut both = s.clone();
        both.physics.0[0].mixture = Some(crate::mixture::Mixture::air_bubbles());
        let issue = both.issues().into_iter().find(|i| i.rule == "eulerian.mixture").unwrap();
        assert_eq!(issue.fix.as_ref().unwrap().command, "mixture.set");
        assert!(edit(&mut both, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::air_bubbles()})).unwrap_err().contains("mixture"));
        // steady runs are refused with a fix
        s.physics.0[0].time = Time::Steady;
        assert!(rules(&s).contains(&"eulerian.steady".to_string()));
        s.physics.0[0].time = Time::Transient;
        // the model off takes the boundary conditions with it
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": null})).unwrap();
        let r = s.regions.by_name("Column").unwrap();
        assert!(r.boundaries.iter().all(|b| b.eulerian.is_none()));
        // a condition left without the model is a warning that removes it
        s.regions.0[0].boundaries.0[2].eulerian = Some(PhaseBc::Degassing);
        assert!(rules(&s).contains(&"boundary.eulerian_unused".to_string()));
        // the case file round trip
        let mut s = water();
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::air_bubbles()})).unwrap();
        let text = serde_json::to_string(&s).unwrap();
        let back: Setup = serde_json::from_str(&text).unwrap();
        assert_eq!(back.physics.by_name("Water").unwrap().eulerian, s.physics.by_name("Water").unwrap().eulerian);
    }

    #[test]
    fn population_heat_and_expansion_are_commands_with_checks() {
        use crate::eulerian_pop::{Breakup, HeatTransfer, PopulationBalance};
        let mut s = water();
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::air_bubbles()})).unwrap();
        edit(&mut s, json!({"command": "eulerian.population", "physics": "Water", "population": PopulationBalance::default()})).unwrap();
        // laminar: the check says the balance is idle, and its fix holds a dissipation rate
        let issue = s.issues().into_iter().find(|i| i.rule == "eulerian.population_laminar").unwrap();
        let fix = issue.fix.unwrap();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        edit(&mut s, p).unwrap();
        assert!(!rules(&s).contains(&"eulerian.population_laminar".to_string()));
        // a smallest class above the phase's diameter, a bad Nusselt number
        let bad = PopulationBalance { smallest: Some(0.01), ..Default::default() };
        assert!(edit(&mut s, json!({"command": "eulerian.population", "physics": "Water", "population": bad})).unwrap_err().contains("between the smallest"));
        assert!(edit(&mut s, json!({"command": "eulerian.heat", "physics": "Water", "heat": HeatTransfer::Constant { value: -1.0 }})).is_err());
        edit(&mut s, json!({"command": "eulerian.expansion", "physics": "Water", "enabled": true})).unwrap();
        let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
        assert!(e.gas_expansion && e.population.as_ref().unwrap().breakup == Breakup::luo_svendsen());
        // sand has no break-up and no expansion
        edit(&mut s, json!({"command": "eulerian.set", "physics": "Water", "eulerian": Eulerian::sand()})).unwrap();
        assert!(edit(&mut s, json!({"command": "eulerian.expansion", "physics": "Water", "enabled": true})).is_err());
        assert!(edit(&mut s, json!({"command": "eulerian.population", "physics": "Water", "population": PopulationBalance::default()})).is_err());
        // heat: sand needs its heat properties; buoyancy is refused
        edit(&mut s, json!({"command": "energy.set", "physics": "Water", "energy": {"initial_temperature": 300.0}})).unwrap();
        assert!(rules(&s).contains(&"eulerian.particles_thermal".to_string()), "{:?}", rules(&s));
        let mut sand = DispersedPhase::sand();
        sand.thermal = Some(crate::setup::ThermalProperties { specific_heat: 800.0, conductivity: 1.4, expansion: 0.0 });
        edit(&mut s, json!({"command": "eulerian.phase", "physics": "Water", "phase": sand})).unwrap();
        assert!(!rules(&s).contains(&"eulerian.particles_thermal".to_string()));
        edit(&mut s, json!({"command": "energy.set", "physics": "Water", "energy": {"initial_temperature": 300.0, "buoyancy": true}})).unwrap();
        assert!(rules(&s).contains(&"eulerian.energy_buoyancy".to_string()));
        // the case file round trip keeps the options
        let text = serde_json::to_string(&s).unwrap();
        let back: Setup = serde_json::from_str(&text).unwrap();
        assert_eq!(back.physics.by_name("Water").unwrap().eulerian, s.physics.by_name("Water").unwrap().eulerian);
    }

    #[test]
    fn the_top_of_the_domain_is_against_gravity() {
        assert_eq!(top_surface([0.0, 0.0, -9.81]), Some("domain/z+"));
        assert_eq!(top_surface([0.0, -9.81, 0.0]), Some("domain/y+"));
        assert_eq!(top_surface([9.81, 0.0, 0.0]), Some("domain/x-"));
        assert_eq!(top_surface([0.0; 3]), None);
    }
}
