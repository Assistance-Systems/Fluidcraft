// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scale-resolving turbulence in the run model: large-eddy simulation (LES) and detached-eddy
//! simulation (DES, hybrid RANS-LES). The physics' turbulence picks LES or DES
//! ([`crate::setup::Turbulence::Les`], [`crate::setup::Turbulence::Des`]); the details live
//! here: the subgrid model of LES ("Subgrid scale model" in STAR-CCM+ and Fluent), the DES
//! formulation and the RANS model under it ("Detached eddy simulation" with the SST or
//! Spalart–Allmaras model and its "DDES"/"IDDES" option), and the time statistics a run
//! gathers (mean flow, RMS and resolved Reynolds stresses: STAR-CCM+ "field mean" and "field
//! variance" monitors, Fluent "data sampling for time statistics").
//!
//! Both need a transient run, a fine mesh where the eddies are to be resolved and a time step
//! with a Courant number of about 1 or less there; the finite-volume solver switches momentum
//! to a low-dissipation convection scheme (bounded central differencing for LES, the hybrid
//! central/upwind blend of Travin et al. 2000 for DES).

use crate::resolved::Resolved;
use serde::{Deserialize, Serialize};

/// The subgrid-scale model of a large-eddy simulation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SubgridModel {
    /// WALE, the wall-adapting local eddy viscosity (Nicoud & Ducros 1999): no subgrid
    /// viscosity in pure shear, so it needs no wall damping and leaves laminar regions alone.
    /// The usual choice.
    #[default]
    Wale,
    /// Smagorinsky (1963) with van Driest (1956) damping near walls: the classic model, too
    /// dissipative in laminar and transitional regions.
    Smagorinsky,
    /// Dynamic Smagorinsky (Germano et al. 1991, Lilly 1992): the constant is computed from the
    /// resolved flow in every cell.
    DynamicSmagorinsky,
}

impl SubgridModel {
    pub const ALL: [SubgridModel; 3] = [
        SubgridModel::Wale,
        SubgridModel::Smagorinsky,
        SubgridModel::DynamicSmagorinsky,
    ];

    pub fn id(self) -> &'static str {
        match self {
            SubgridModel::Wale => "wale",
            SubgridModel::Smagorinsky => "smagorinsky",
            SubgridModel::DynamicSmagorinsky => "dynamic_smagorinsky",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            SubgridModel::Wale => "WALE",
            SubgridModel::Smagorinsky => "Smagorinsky (van Driest damping)",
            SubgridModel::DynamicSmagorinsky => "Dynamic Smagorinsky",
        }
    }

    /// The automatic model constant and where it comes from; `None` for the dynamic model,
    /// which computes its own.
    pub fn constant(self) -> Option<(f64, &'static str)> {
        match self {
            SubgridModel::Wale => Some((0.325, "C_w = 0.325: Nicoud & Ducros (1999) relate it to Smagorinsky's by C_w² ≈ 10.6 C_s², and C_s = 0.1 suits wall-bounded shear flows")),
            SubgridModel::Smagorinsky => Some((0.1, "C_s = 0.1, Deardorff's (1970) value for wall-bounded flows (Lilly's 1967 theory gives 0.17 for isotropic turbulence)")),
            SubgridModel::DynamicSmagorinsky => None,
        }
    }
}

/// The detached-eddy formulation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DesVariant {
    /// The original DES (Spalart et al. 1997; Strelets 2001): the switch to LES follows the
    /// mesh only, so a fine mesh inside an attached boundary layer can thin its modelled stress
    /// and separate it early (grid-induced separation).
    Des,
    /// Delayed DES (Spalart et al. 2006; for SST Gritskevich et al. 2012): attached boundary
    /// layers are shielded and stay RANS whatever the mesh. The usual choice.
    #[default]
    Ddes,
    /// Improved delayed DES (Shur et al. 2008; Gritskevich et al. 2012): DDES, and wall-modelled
    /// LES inside boundary layers where the inflow brings resolved turbulence and the mesh is
    /// fine enough.
    Iddes,
}

impl DesVariant {
    pub const ALL: [DesVariant; 3] = [DesVariant::Des, DesVariant::Ddes, DesVariant::Iddes];

    pub fn id(self) -> &'static str {
        match self {
            DesVariant::Des => "des",
            DesVariant::Ddes => "ddes",
            DesVariant::Iddes => "iddes",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            DesVariant::Des => "DES (original)",
            DesVariant::Ddes => "Delayed DES (DDES)",
            DesVariant::Iddes => "Improved delayed DES (IDDES)",
        }
    }
}

/// The RANS model under a detached-eddy simulation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DesBase {
    /// k-ω SST (Strelets 2001; Gritskevich et al. 2012).
    #[default]
    KOmegaSst,
    /// Spalart–Allmaras (Spalart et al. 1997, 2006).
    SpalartAllmaras,
}

impl DesBase {
    pub const ALL: [DesBase; 2] = [DesBase::KOmegaSst, DesBase::SpalartAllmaras];

    pub fn id(self) -> &'static str {
        match self {
            DesBase::KOmegaSst => "k_omega_sst",
            DesBase::SpalartAllmaras => "spalart_allmaras",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            DesBase::KOmegaSst => "k-ω SST",
            DesBase::SpalartAllmaras => "Spalart–Allmaras",
        }
    }
}

/// Whether a run averages the flow through time.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Statistics {
    /// On for LES and DES, off for other runs.
    #[default]
    Auto,
    /// On for any transient run (the mean flow of an unsteady RANS run too).
    On,
    Off,
}

impl Statistics {
    pub const ALL: [Statistics; 3] = [Statistics::Auto, Statistics::On, Statistics::Off];

    pub fn id(self) -> &'static str {
        match self {
            Statistics::Auto => "auto",
            Statistics::On => "on",
            Statistics::Off => "off",
        }
    }
}

/// Settings of LES and DES, and the time statistics of transient runs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ScaleResolving {
    /// Subgrid-scale model of an LES.
    #[serde(default)]
    pub subgrid: SubgridModel,
    /// Constant of the subgrid model (C_w of WALE, C_s of Smagorinsky). Automatic: the
    /// published value of the model.
    #[serde(default = "ScaleResolving::auto_constant")]
    pub constant: Resolved<f64>,
    /// DES formulation.
    #[serde(default)]
    pub des: DesVariant,
    /// The RANS model under a DES.
    #[serde(default)]
    pub des_base: DesBase,
    /// Time statistics: mean velocity and pressure, RMS and resolved Reynolds stresses.
    #[serde(default)]
    pub statistics: Statistics,
    /// When the averaging starts, s of simulated time. Automatic: chosen by the solver, after
    /// the start-up has been washed out of the domain.
    #[serde(default = "ScaleResolving::auto_statistics_start")]
    pub statistics_start: Resolved<f64>,
    /// Synthetic turbulence at the inlets (the synthetic eddy method of Jarrin et al. 2006):
    /// velocity fluctuations with each inlet's turbulence intensity and length scale, so the
    /// eddies are resolved from the inlet on. Off: a steady inflow, the eddies grow downstream.
    #[serde(default)]
    pub synthetic_inflow: bool,
}

impl Default for ScaleResolving {
    fn default() -> ScaleResolving {
        let mut s = ScaleResolving {
            subgrid: SubgridModel::default(),
            constant: ScaleResolving::auto_constant(),
            des: DesVariant::default(),
            des_base: DesBase::default(),
            statistics: Statistics::default(),
            statistics_start: ScaleResolving::auto_statistics_start(),
            synthetic_inflow: false,
        };
        s.refresh();
        s
    }
}

impl ScaleResolving {
    /// Flow-through times of the domain the automatic statistics start waits.
    pub const WASH_OUT_FLOW_THROUGHS: f64 = 2.0;

    fn auto_constant() -> Resolved<f64> {
        let (c, why) = SubgridModel::Wale.constant().unwrap_or((0.0, ""));
        Resolved::auto(c, "les.constant", why, vec![])
    }

    fn auto_statistics_start() -> Resolved<f64> {
        Resolved::auto(
            0.0,
            "statistics.start",
            "chosen by the solver: two flow-through times of the domain (its length along the inflow over the inlet speed), so the start-up has left it",
            vec![],
        )
    }

    /// Bring the automatic values up to date (the constant follows the subgrid model).
    pub fn refresh(&mut self) {
        let fresh = match self.subgrid.constant() {
            Some((c, why)) => Resolved::auto(c, "les.constant", why, vec![]),
            None => Resolved::auto(
                0.0,
                "les.constant",
                "the dynamic model computes its constant from the resolved flow in every cell",
                vec![],
            ),
        };
        self.constant.refresh(fresh);
    }

    /// The model constant the solver uses: the case's, or the model's default.
    pub fn constant(&self) -> Option<f64> {
        if self.subgrid == SubgridModel::DynamicSmagorinsky && !self.constant.locked {
            return None;
        }
        Some(self.constant.value).filter(|c| c.is_finite() && *c > 0.0)
    }

    /// Whether a run gathers statistics; `scale_resolving`: the physics is LES or DES.
    pub fn statistics_on(&self, scale_resolving: bool) -> bool {
        match self.statistics {
            Statistics::Auto => scale_resolving,
            Statistics::On => true,
            Statistics::Off => false,
        }
    }

    /// The start of the averaging the case gives (`None`: the solver chooses).
    pub fn statistics_start(&self) -> Option<f64> {
        (self.statistics_start.locked || self.statistics_start.value > 0.0)
            .then_some(self.statistics_start.value)
            .filter(|t| t.is_finite() && *t >= 0.0)
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.constant.locked && !(self.constant.value.is_finite() && self.constant.value > 0.0) {
            return Some("the subgrid model constant must be above zero (WALE 0.325, Smagorinsky 0.1 to 0.2)".into());
        }
        if !(self.statistics_start.value.is_finite() && self.statistics_start.value >= 0.0) {
            return Some("the statistics start time must be zero or more".into());
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_and_the_constant_following_the_model() {
        let mut s = ScaleResolving::default();
        assert_eq!(
            (s.subgrid, s.des, s.des_base, s.statistics),
            (
                SubgridModel::Wale,
                DesVariant::Ddes,
                DesBase::KOmegaSst,
                Statistics::Auto
            )
        );
        assert_eq!(s.constant(), Some(0.325));
        s.subgrid = SubgridModel::Smagorinsky;
        s.refresh();
        assert_eq!(s.constant(), Some(0.1));
        s.subgrid = SubgridModel::DynamicSmagorinsky;
        s.refresh();
        assert_eq!(s.constant(), None);
        // a constant you set is kept
        s.subgrid = SubgridModel::Smagorinsky;
        s.constant.set(0.17);
        s.refresh();
        assert_eq!(s.constant(), Some(0.17));
        assert!(s.statistics_on(true) && !s.statistics_on(false));
        assert_eq!(s.statistics_start(), None);
        s.statistics_start.set(0.0);
        assert_eq!(s.statistics_start(), Some(0.0));
    }

    #[test]
    fn des_makes_the_run_transient_and_the_command_sets_the_details() {
        use crate::setup::{material, templates::wind_tunnel, SetupEdit, Time, Turbulence};
        use serde_json::json;
        let mut s = wind_tunnel("p.stl".into(), 1.0, 2.0, material("Air").unwrap());
        let e: SetupEdit = serde_json::from_value(json!({"command": "physics.set", "name": "Fluid", "time": "steady", "turbulence": "des"})).unwrap();
        let done = s.apply(e).unwrap();
        let c = s.physics.get(0).unwrap();
        assert_eq!((c.turbulence, c.time), (Turbulence::Des, Time::Transient));
        assert!(
            done.changes
                .iter()
                .any(|ch| ch.field == "time" && ch.reason.contains("detached-eddy")),
            "{:?}",
            done.changes
        );
        let ch = c.choices(false);
        assert!(ch
            .iter()
            .any(|x| x.field == "time" && x.value == "steady" && !x.allowed));
        assert!(
            ch.iter()
                .filter(|x| x.field == "wall_treatment")
                .all(|x| x.allowed),
            "DES has a RANS model at the wall"
        );
        assert!(
            c.scale_resolving.is_none(),
            "the defaults stay out of the file until changed"
        );
        let e: SetupEdit = serde_json::from_value(json!({"command": "scale_resolving.set", "physics": "Fluid", "des": "iddes", "des_base": "spalart_allmaras", "subgrid": "smagorinsky", "statistics_start": 0.5, "synthetic_inflow": true})).unwrap();
        assert_eq!(e.id(), "scale_resolving.set");
        let done = s.apply(e).unwrap();
        assert_eq!(done.node.0, "physics/Fluid/scale_resolving");
        let sr = s.physics.get(0).unwrap().scale_resolving.clone().unwrap();
        assert_eq!(
            (sr.des, sr.des_base, sr.subgrid),
            (
                DesVariant::Iddes,
                DesBase::SpalartAllmaras,
                SubgridModel::Smagorinsky
            )
        );
        assert_eq!(
            (sr.constant(), sr.statistics_start()),
            (Some(0.1), Some(0.5))
        );
        assert!(sr.synthetic_inflow);
        for bad in [json!({"constant": -1.0}), json!({"statistics_start": -2.0})] {
            let mut j = json!({"command": "scale_resolving.set", "physics": "Fluid"});
            j.as_object_mut()
                .unwrap()
                .extend(bad.as_object().unwrap().clone());
            assert!(s.apply(serde_json::from_value(j).unwrap()).is_err());
        }
        // a steady LES or DES is flagged with a fix
        s.physics.get_mut(0).unwrap().time = Time::Steady;
        let i = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "physics.needs_transient")
            .expect("flagged");
        assert_eq!(i.fix.unwrap().params["time"], "transient");
    }

    #[test]
    fn old_and_short_files_read() {
        let s: ScaleResolving = serde_json::from_str("{}").unwrap();
        assert_eq!(s.constant(), Some(0.325));
        assert!(!s.synthetic_inflow);
        let s: ScaleResolving = serde_json::from_str(r#"{"subgrid": "dynamic_smagorinsky", "des": "iddes", "des_base": "spalart_allmaras", "statistics": "on"}"#).unwrap();
        assert_eq!(
            (s.subgrid, s.des, s.des_base, s.statistics),
            (
                SubgridModel::DynamicSmagorinsky,
                DesVariant::Iddes,
                DesBase::SpalartAllmaras,
                Statistics::On
            )
        );
        let j = serde_json::to_value(ScaleResolving::default()).unwrap();
        assert_eq!(j["subgrid"], "wale");
        assert_eq!(j["des"], "ddes");
    }
}
