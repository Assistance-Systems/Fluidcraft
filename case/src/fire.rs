// SPDX-License-Identifier: AGPL-3.0-or-later
//! Fires as sources of heat and smoke: the "simple fire" of fire-safety engineering, without
//! combustion chemistry (in STAR-CCM+ and Fluent a fire set up as energy and species source
//! terms in a volume; a burner with a heat release rate per unit area in fire models).
//!
//! A fire gives off heat at a heat release rate Q(t) that you prescribe (HRR: constant, a
//! t-squared growth curve, or a table), in a volume or over a burner on a boundary. The
//! radiative fraction χ_r of it leaves as thermal radiation: into the radiation model when the
//! physics has one that the fluid takes part in (P-1, discrete ordinates), otherwise it is left
//! out of the run, and the run says so. The rest, (1 − χ_r) Q, heats the gas of the fire's
//! cells. The fuel's mass, Q/ΔH_c per second, enters there as well, burned with the oxygen of
//! the air it uses, as one gas of combustion products (CO2, H2O, CO, soot, the nitrogen and
//! argon of that air and any fuel left unburned) that the flow carries: a mixture carried as
//! one gas, so a fire costs one transport equation.
//!
//! Oxygen and mass balance. The oxygen a fire uses is tied to its heat by Huggett's constant:
//! 13.1 MJ released per kg of O2 consumed, within about ±5 % for most organic fuels (Huggett,
//! *Estimation of rate of heat release by means of oxygen consumption measurements*, Fire and
//! Materials 4 (1980) 61–65), the principle of oxygen-consumption calorimetry. Burning a fuel
//! C_c H_h O_o N_n whole, less the carbon its CO and soot yields hold, takes
//! (c + h/4 − o/2) mol O2 per mol, less ½ mol per mol of CO and 1 mol per mol of soot carbon.
//! Where Huggett's rule says less oxygen goes (wood: ΔH_c / 13.1 MJ/kg = 0.95 kg O2 per kg,
//! while burning it whole takes 1.33 kg), only that share χ_b of the fuel burns, and the rest
//! leaves unburned with the products: χ_b is the fuel's combustion efficiency. Products per kg
//! of fuel are 1 kg plus the air used, exactly (the element balances close with the same atomic
//! weights): the carrier gas (air) loses the air the fire uses, the products gain the fuel and
//! that air, and the continuity equation gains the fuel's mass.
//!
//! What it does not do: no combustion chemistry (no flame model, mixture fraction or reaction
//! rates), no flame spread over surfaces, no extinction when the oxygen runs out, and the fire
//! does not answer to its ventilation: the heat release rate is what you give.
//!
//! The module also holds the fire-safety correlations that set-ups and checks use: the
//! characteristic fire diameter D*, Heskestad's flame height, McCaffrey's plume, visibility
//! through smoke, Purser's fractional effective dose and the Janssens–Tran smoke layer height.
//!
//! Written from the papers, standards and handbooks cited at each item, not from any CFD code.

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Change, Continuum, Setup, ZoneShape, STANDARD_GRAVITY};
use crate::species::{wilke_viscosity, Component, DensityModel, GasProperties};
use crate::thermal::Energy;
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::fmt;

/// Heat released per kilogram of oxygen consumed, J/kg: 13.1 MJ/kg, within about ±5 % for most
/// organic fuels (Huggett 1980, Fire and Materials 4, 61–65).
pub const HEAT_PER_OXYGEN: f64 = 13.1e6;
/// Mass fraction of oxygen in dry air: 20.946 % by volume (ISO 2533), with the molar masses of
/// O2 and of dry air (28.9647 g/mol).
pub const AIR_OXYGEN: f64 = 0.2314;
/// The heat release rate that names a t-squared growth class, W: 1055 kW (1000 BTU/s), which a
/// fire of the class reaches at its growth time (NFPA 92 and NFPA 72; SFPE Handbook of Fire
/// Protection Engineering).
pub const T_SQUARED_REFERENCE: f64 = 1.055e6;
/// Mass-specific extinction coefficient of the smoke of flaming fires, m²/kg: 8.7 m²/g for a
/// wide range of fuels (Mulholland & Croarkin, *Specific extinction coefficient of flame
/// generated smoke*, Fire and Materials 24 (2000) 227–230).
pub const MASS_EXTINCTION: f64 = 8700.0;
/// Visibility factor C of V = C/K for a sign that reflects light (Jin, *Visibility through
/// fire smoke*, Journal of Fire & Flammability 9 (1978) 135–155): 3.
pub const SIGN_REFLECTING: f64 = 3.0;
/// Visibility factor C for a sign that gives off light (Jin 1978): 8.
pub const SIGN_LIGHT_EMITTING: f64 = 8.0;
/// The longest visibility the fields show, m: clean air would give an infinite one, and a
/// fire-safety check asks only whether a few metres to some tens of metres are kept.
pub const VISIBILITY_MAX: f64 = 30.0;
/// The radiative fraction of the design fires of C/VM2 (MBIE, *C/VM2 Verification Method:
/// Framework for Fire Safety Design*, 2nd ed. 2025, Table 2.3.2.1): 0.35.
pub const RADIATIVE_FRACTION: f64 = 0.35;
/// The room temperature a fire's physics starts at when it brings heat in, K (20 °C).
pub const ROOM_TEMPERATURE: f64 = 293.15;
/// Purser's fractional effective dose: breathing rate at light activity, L/min, and the
/// carboxyhaemoglobin level that incapacitates, % (Purser, *Assessment of hazards to occupants
/// from smoke, toxic gases, and heat*, SFPE Handbook of Fire Protection Engineering, 4th ed.
/// 2008, section 2, chapter 6).
pub const BREATHING_RATE: f64 = 25.0;
pub const INCAPACITATING_COHB: f64 = 30.0;

// Standard atomic weights (IUPAC, conventional values), kg/mol. The products' molar masses are
// made of the same numbers, so the element balances close exactly.
const M_C: f64 = 0.012_011;
const M_H: f64 = 0.001_008;
const M_O: f64 = 0.015_999;
const M_N: f64 = 0.014_007;
const M_O2: f64 = 2.0 * M_O;
const M_CO2: f64 = M_C + 2.0 * M_O;
/// Molar mass of carbon monoxide, kg/mol.
pub const M_CO: f64 = M_C + M_O;
const M_H2O: f64 = 2.0 * M_H + M_O;
const M_N2: f64 = 2.0 * M_N;
/// Molar mass of dry air, kg/mol (ISO 2533).
const M_AIR: f64 = 0.028_964_7;

/// Molar mass of what dry air leaves when its oxygen is taken out (nitrogen, argon, a little
/// CO2), kg/mol: 1/M_air = Y_O2/M_O2 + (1 − Y_O2)/M_rest.
pub fn inert_air_molar_mass() -> f64 {
    (1.0 - AIR_OXYGEN) / (1.0 / M_AIR - AIR_OXYGEN / M_O2)
}

/// Molar mass of oxygen, kg/mol.
pub fn oxygen_molar_mass() -> f64 {
    M_O2
}

/// Molar mass of carbon dioxide, kg/mol.
pub fn carbon_dioxide_molar_mass() -> f64 {
    M_CO2
}

/// A fuel's chemical formula, C_c H_h O_o N_n: atoms per molecule, or per carbon atom for wood
/// and polymers ("CH1.7O0.74N0.002").
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Formula {
    /// Carbon atoms.
    pub c: f64,
    /// Hydrogen atoms.
    #[serde(default)]
    pub h: f64,
    /// Oxygen atoms.
    #[serde(default)]
    pub o: f64,
    /// Nitrogen atoms.
    #[serde(default)]
    pub n: f64,
}

impl Formula {
    pub const fn new(c: f64, h: f64, o: f64, n: f64) -> Formula {
        Formula { c, h, o, n }
    }

    /// Molar mass of one molecule (or formula unit), kg/mol.
    pub fn molar_mass(&self) -> f64 {
        self.c * M_C + self.h * M_H + self.o * M_O + self.n * M_N
    }

    /// Moles of O2 that burn one mole of the fuel to CO2, H2O and N2: c + h/4 − o/2.
    pub fn oxygen(&self) -> f64 {
        self.c + self.h / 4.0 - self.o / 2.0
    }

    /// What is wrong with the formula, if anything.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x >= 0.0;
        if !(ok(self.c) && ok(self.h) && ok(self.o) && ok(self.n)) {
            return Some("the formula's atom counts must be zero or more".into());
        }
        if self.c <= 0.0 {
            return Some("the fuel's formula needs carbon (its smoke and CO are made of it): C1 or more".into());
        }
        if self.oxygen() <= 0.0 {
            return Some(format!("{self} holds enough oxygen to burn without air: check the formula"));
        }
        None
    }

    /// Read a formula such as "C3H8", "CH1.7O0.74N0.002" or "C2H5OH" (C, H, O and N only).
    pub fn parse(text: &str) -> Result<Formula, String> {
        let mut f = Formula::new(0.0, 0.0, 0.0, 0.0);
        let chars: Vec<char> = text.trim().chars().filter(|c| !c.is_whitespace()).collect();
        if chars.is_empty() {
            return Err("give the fuel's formula, e.g. C3H8 or CH1.7O0.74".into());
        }
        let mut i = 0;
        while i < chars.len() {
            let atom = chars[i].to_ascii_uppercase();
            i += 1;
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '.') {
                i += 1;
            }
            let digits: String = chars[start..i].iter().collect();
            let count = if digits.is_empty() { 1.0 } else { digits.parse::<f64>().map_err(|_| format!("\"{digits}\" in {text} is not a number"))? };
            match atom {
                'C' => f.c += count,
                'H' => f.h += count,
                'O' => f.o += count,
                'N' => f.n += count,
                other => return Err(format!("\"{other}\" in {text}: a fuel formula takes C, H, O and N only")),
            }
        }
        Ok(f)
    }
}

impl fmt::Display for Formula {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (atom, n) in [("C", self.c), ("H", self.h), ("O", self.o), ("N", self.n)] {
            if n <= 0.0 {
                continue;
            }
            if (n - 1.0).abs() < 1e-12 {
                write!(f, "{atom}")?;
            } else {
                let s = format!("{n:.3}");
                write!(f, "{atom}{}", s.trim_end_matches('0').trim_end_matches('.'))?;
            }
        }
        Ok(())
    }
}

/// A fuel of the built-in list: what burns, with its effective heat of combustion and the
/// yields of soot and CO of a well-ventilated fire.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FuelPreset {
    /// The name in case files and commands ("wood").
    pub id: &'static str,
    /// Plain name ("Wood (red oak)").
    pub name: &'static str,
    pub formula: Formula,
    /// Effective (chemical) heat of combustion, J/kg: the heat a kilogram of fuel lost gives in a
    /// real, well-ventilated fire (less than burning it whole).
    pub heat_of_combustion: f64,
    /// Soot made per kilogram of fuel, kg/kg.
    pub soot_yield: f64,
    /// CO made per kilogram of fuel, kg/kg.
    pub co_yield: f64,
    /// Where the numbers come from.
    pub source: &'static str,
}

/// The built-in fuels.
///
/// Sources: the C/VM2 design fire (MBIE 2025, Table 2.3.2.1: ΔH_c 20 MJ/kg, Y_soot 0.07 and
/// Y_CO 0.04 kg/kg, the generic fuel CH2O0.5 of its note 2); the armchair of BRANZ Study Report
/// SR185 (Robbins & Wade 2007, Table 12: ΔH_c 20 MJ/kg, Y_CO 0.04, Y_soot 0.20); soot yields of
/// flaming fires from Tewarson as tabulated by Butler & Mulholland (*Generation and transport of
/// smoke components*, Fire Technology 40 (2004) 149–176, Table 1); heats of combustion and CO
/// yields of well-ventilated fires from Tewarson (SFPE Handbook, 3rd ed. 2002, section 3,
/// chapter 4); formulas of wood, PMMA, polystyrene and nylon from Tewarson (*Smoke emissions in
/// fires*, Fire Safety Science 9 (2008) 1153–1164, Table 2); methane's heat of combustion from
/// Drysdale (*An Introduction to Fire Dynamics*, Table 1.13).
pub const FUELS: [FuelPreset; 12] = [
    FuelPreset {
        id: "design_fire",
        name: "Design fire (C/VM2)",
        formula: Formula::new(1.0, 2.0, 0.5, 0.0),
        heat_of_combustion: 20.0e6,
        soot_yield: 0.07,
        co_yield: 0.04,
        source: "C/VM2 (MBIE, 2nd ed. 2025), Table 2.3.2.1, pre-flashover design fire; generic fuel CH2O0.5 of its note 2",
    },
    FuelPreset {
        id: "upholstered_furniture",
        name: "Upholstered furniture (polyurethane)",
        formula: Formula::new(1.0, 2.0, 0.5, 0.0),
        heat_of_combustion: 20.0e6,
        soot_yield: 0.20,
        co_yield: 0.04,
        source: "BRANZ Study Report SR185 (Robbins & Wade 2007), Table 12, armchair; formula: C/VM2's generic fuel CH2O0.5",
    },
    FuelPreset {
        id: "wood",
        name: "Wood (red oak)",
        formula: Formula::new(1.0, 1.7, 0.74, 0.002),
        heat_of_combustion: 12.4e6,
        soot_yield: 0.015,
        co_yield: 0.004,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002); formula: Tewarson (2008), Table 2",
    },
    FuelPreset {
        id: "heptane",
        name: "Heptane",
        formula: Formula::new(7.0, 16.0, 0.0, 0.0),
        heat_of_combustion: 41.2e6,
        soot_yield: 0.037,
        co_yield: 0.010,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002)",
    },
    FuelPreset {
        id: "propane",
        name: "Propane",
        formula: Formula::new(3.0, 8.0, 0.0, 0.0),
        heat_of_combustion: 43.7e6,
        soot_yield: 0.024,
        co_yield: 0.005,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002)",
    },
    FuelPreset {
        id: "methane",
        name: "Methane (gas burner)",
        formula: Formula::new(1.0, 4.0, 0.0, 0.0),
        heat_of_combustion: 50.0e6,
        soot_yield: 0.0,
        co_yield: 0.0,
        source: "ΔH_c: Drysdale, An Introduction to Fire Dynamics, Table 1.13; soot and CO taken as nil (a clean gas burner)",
    },
    FuelPreset {
        id: "ethanol",
        name: "Ethanol",
        formula: Formula::new(2.0, 6.0, 1.0, 0.0),
        heat_of_combustion: 25.6e6,
        soot_yield: 0.008,
        co_yield: 0.001,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002)",
    },
    FuelPreset {
        id: "pmma",
        name: "PMMA (acrylic)",
        formula: Formula::new(1.0, 1.6, 0.4, 0.0),
        heat_of_combustion: 24.2e6,
        soot_yield: 0.022,
        co_yield: 0.010,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002); formula: Tewarson (2008), Table 2",
    },
    FuelPreset {
        id: "polystyrene",
        name: "Polystyrene",
        formula: Formula::new(1.0, 1.0, 0.0, 0.0),
        heat_of_combustion: 27.0e6,
        soot_yield: 0.164,
        co_yield: 0.060,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002); formula: Tewarson (2008), Table 2",
    },
    FuelPreset {
        id: "polypropylene",
        name: "Polypropylene",
        formula: Formula::new(1.0, 2.0, 0.0, 0.0),
        heat_of_combustion: 38.6e6,
        soot_yield: 0.059,
        co_yield: 0.024,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002); formula: Tewarson (2008), Table 2",
    },
    FuelPreset {
        id: "polyethylene",
        name: "Polyethylene",
        formula: Formula::new(1.0, 2.0, 0.0, 0.0),
        heat_of_combustion: 38.4e6,
        soot_yield: 0.060,
        co_yield: 0.024,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002)",
    },
    FuelPreset {
        id: "nylon",
        name: "Nylon",
        formula: Formula::new(1.0, 1.8, 0.17, 0.17),
        heat_of_combustion: 27.1e6,
        soot_yield: 0.075,
        co_yield: 0.038,
        source: "soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002); formula: Tewarson (2008), Table 2",
    },
];

/// A built-in fuel by id or name (case does not matter).
pub fn fuel_preset(name: &str) -> Option<&'static FuelPreset> {
    let n = name.trim().to_lowercase().replace([' ', '-'], "_");
    FUELS.iter().find(|f| f.id == n || f.name.to_lowercase().replace([' ', '-'], "_") == n)
}

/// What burns: a preset of [`FUELS`] whose values fill in what you leave out, or values of your
/// own (each one you give is locked, as with every automatic value).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Fuel {
    /// The preset ("design_fire", "upholstered_furniture", "wood", "heptane", "propane",
    /// "methane", "ethanol", "pmma", "polystyrene", "polypropylene", "polyethylene", "nylon"), or a
    /// name of your own with all four values given.
    #[serde(default = "Fuel::default_preset")]
    pub preset: String,
    /// The fuel's formula, C H O N.
    #[serde(default = "Fuel::unknown_formula")]
    pub formula: Resolved<Formula>,
    /// Effective heat of combustion, J/kg (20 MJ/kg for the C/VM2 design fire).
    #[serde(default = "Fuel::unknown")]
    pub heat_of_combustion: Resolved<f64>,
    /// Soot made per kilogram of fuel burnt, kg/kg.
    #[serde(default = "Fuel::unknown")]
    pub soot_yield: Resolved<f64>,
    /// CO made per kilogram of fuel burnt, kg/kg.
    #[serde(default = "Fuel::unknown")]
    pub co_yield: Resolved<f64>,
}

impl Default for Fuel {
    fn default() -> Self {
        Fuel::preset(FUELS[0].id)
    }
}

impl Fuel {
    fn default_preset() -> String {
        FUELS[0].id.into()
    }

    fn unknown_formula() -> Resolved<Formula> {
        Resolved::auto(Formula::new(1.0, 2.0, 0.5, 0.0), "fire.fuel", "not worked out yet", vec![])
    }

    fn unknown() -> Resolved<f64> {
        Resolved::auto(0.0, "fire.fuel", "not worked out yet", vec![])
    }

    /// The preset `id` with its values.
    pub fn preset(id: &str) -> Fuel {
        let mut f = Fuel { preset: id.into(), formula: Fuel::unknown_formula(), heat_of_combustion: Fuel::unknown(), soot_yield: Fuel::unknown(), co_yield: Fuel::unknown() };
        f.refresh();
        f
    }

    /// Fill the values you did not give from the preset.
    pub fn refresh(&mut self) {
        let Some(p) = fuel_preset(&self.preset) else {
            return;
        };
        let inputs = || vec![Input::new("fuel", p.name)];
        let why = |what: &str| format!("the {what} of {} ({})", p.name, p.source);
        self.formula.refresh(Resolved::auto(p.formula, "fire.fuel", why("formula"), inputs()));
        self.heat_of_combustion.refresh(Resolved::auto(p.heat_of_combustion, "fire.fuel", why("effective heat of combustion"), inputs()));
        self.soot_yield.refresh(Resolved::auto(p.soot_yield, "fire.fuel", why("soot yield"), inputs()));
        self.co_yield.refresh(Resolved::auto(p.co_yield, "fire.fuel", why("CO yield"), inputs()));
    }

    /// The name to show: the preset's, or the one you gave.
    pub fn label(&self) -> String {
        match fuel_preset(&self.preset) {
            Some(p) => p.name.to_string(),
            None => self.preset.clone(),
        }
    }

    /// What is wrong with the fuel, if anything.
    pub fn problem(&self) -> Option<String> {
        let known = fuel_preset(&self.preset).is_some();
        let given = |r: &Resolved<f64>| !r.is_auto();
        if !known && !(given(&self.heat_of_combustion) && given(&self.soot_yield) && given(&self.co_yield) && !self.formula.is_auto()) {
            let ids: Vec<&str> = FUELS.iter().map(|f| f.id).collect();
            return Some(format!("fuel \"{}\" is not a preset ({}): pick one, or give its formula, heat of combustion and soot and CO yields", self.preset, ids.join(", ")));
        }
        if let Some(p) = self.formula.value.problem() {
            return Some(p);
        }
        let h = self.heat_of_combustion.value;
        if !(h.is_finite() && h > 0.0) {
            return Some("the heat of combustion must be above zero (J/kg: 20 MJ/kg is 2e7)".into());
        }
        if h > 150e6 {
            return Some(format!("the heat of combustion is {h} J/kg, more than any fuel gives (hydrogen: 1.2e8): it is in J/kg, not kJ/kg"));
        }
        for (name, y) in [("soot", self.soot_yield.value), ("CO", self.co_yield.value)] {
            if !(y.is_finite() && (0.0..=1.0).contains(&y)) {
                return Some(format!("the {name} yield is in kg per kg of fuel and must be between 0 and 1"));
            }
        }
        None
    }
}

/// How fast a t-squared fire grows: the growth classes of NFPA 92 and NFPA 72, named by the time
/// t_g the fire takes to reach 1055 kW (Q = α t², α = 1055 kW / t_g²).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Growth {
    /// 600 s to 1055 kW (α = 0.00293 kW/s²).
    Slow,
    /// 300 s to 1055 kW (α = 0.01172 kW/s²).
    #[default]
    Medium,
    /// 150 s to 1055 kW (α = 0.0469 kW/s²; the C/VM2 design fire of most buildings).
    Fast,
    /// 75 s to 1055 kW (α = 0.1876 kW/s²).
    UltraFast,
}

impl Growth {
    pub const ALL: [Growth; 4] = [Growth::Slow, Growth::Medium, Growth::Fast, Growth::UltraFast];

    /// The growth time t_g, s: the time to reach 1055 kW.
    pub fn time(self) -> f64 {
        match self {
            Growth::Slow => 600.0,
            Growth::Medium => 300.0,
            Growth::Fast => 150.0,
            Growth::UltraFast => 75.0,
        }
    }

    /// The growth coefficient α = 1055 kW / t_g², W/s².
    pub fn alpha(self) -> f64 {
        T_SQUARED_REFERENCE / (self.time() * self.time())
    }

    /// The name in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            Growth::Slow => "slow",
            Growth::Medium => "medium",
            Growth::Fast => "fast",
            Growth::UltraFast => "ultra_fast",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            Growth::Slow => "Slow (600 s to 1 MW)",
            Growth::Medium => "Medium (300 s to 1 MW)",
            Growth::Fast => "Fast (150 s to 1 MW)",
            Growth::UltraFast => "Ultra-fast (75 s to 1 MW)",
        }
    }
}

/// How a fire's heat release rate (HRR) follows time.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum HrrCurve {
    /// The same heat release rate from the start, W.
    Constant { hrr: f64 },
    /// A t-squared fire: Q = α (t − start)² from `start` until it reaches `peak` (W), then
    /// steady at the peak. α comes from the growth class unless you give it (W/s²).
    TSquared {
        #[serde(default)]
        growth: Growth,
        #[serde(default = "HrrCurve::unknown_alpha")]
        alpha: Resolved<f64>,
        /// The heat release rate it levels off at, W.
        peak: f64,
        /// When it starts, s.
        #[serde(default)]
        start: f64,
    },
    /// A table of (time s, heat release rate W), linear in between; the first value holds
    /// before the first time and the last after the last.
    Table { points: Vec<[f64; 2]> },
}

impl HrrCurve {
    fn unknown_alpha() -> Resolved<f64> {
        Resolved::auto(Growth::Medium.alpha(), "fire.t_squared", "not worked out yet", vec![])
    }

    /// A t-squared fire of growth class `growth` up to `peak` W, from t = 0.
    pub fn t_squared(growth: Growth, peak: f64) -> HrrCurve {
        let mut c = HrrCurve::TSquared { growth, alpha: HrrCurve::unknown_alpha(), peak, start: 0.0 };
        c.refresh();
        c
    }

    /// The type's id ("constant", "t_squared", "table").
    pub fn id(&self) -> &'static str {
        match self {
            HrrCurve::Constant { .. } => "constant",
            HrrCurve::TSquared { .. } => "t_squared",
            HrrCurve::Table { .. } => "table",
        }
    }

    /// Bring α up to date with the growth class (unless you gave it).
    pub fn refresh(&mut self) {
        if let HrrCurve::TSquared { growth, alpha, .. } = self {
            alpha.refresh(Resolved::auto(
                growth.alpha(),
                "fire.t_squared",
                "α = 1055 kW / t_g², with t_g the growth class's time to reach 1055 kW (NFPA 92, NFPA 72)",
                vec![Input::new("growth class", growth.label()), Input::new("t_g", format!("{} s", growth.time()))],
            ));
        }
    }

    /// The heat release rate at time `t` s, W.
    pub fn at(&self, t: f64) -> f64 {
        match self {
            HrrCurve::Constant { hrr } => *hrr,
            HrrCurve::TSquared { alpha, peak, start, .. } => {
                let dt = (t - start).max(0.0);
                (alpha.value * dt * dt).min(*peak)
            }
            HrrCurve::Table { points } => table_at(points, t),
        }
    }

    /// The heat released from `t0` to `t1` s, J (exactly: the curve's integral).
    pub fn energy(&self, t0: f64, t1: f64) -> f64 {
        if t1 <= t0 {
            return 0.0;
        }
        match self {
            HrrCurve::Constant { hrr } => hrr * (t1 - t0),
            HrrCurve::TSquared { alpha, peak, start, .. } => {
                let a = alpha.value;
                if a.is_nan() || a <= 0.0 {
                    return 0.0;
                }
                // the integral from the start: α τ³/3 while growing, then the peak's share
                let top = (peak / a).sqrt();
                let f = |t: f64| {
                    let tau = (t - start).max(0.0);
                    if tau <= top {
                        a * tau.powi(3) / 3.0
                    } else {
                        a * top.powi(3) / 3.0 + peak * (tau - top)
                    }
                };
                f(t1) - f(t0)
            }
            HrrCurve::Table { points } => {
                // linear between the points, so the trapezoids between the breaks are exact
                let mut ts = vec![t0];
                ts.extend(points.iter().map(|p| p[0]).filter(|&t| t > t0 && t < t1));
                ts.push(t1);
                ts.windows(2).map(|w| 0.5 * (table_at(points, w[0]) + table_at(points, w[1])) * (w[1] - w[0])).sum()
            }
        }
    }

    /// The highest heat release rate, W.
    pub fn peak(&self) -> f64 {
        match self {
            HrrCurve::Constant { hrr } => *hrr,
            HrrCurve::TSquared { peak, .. } => *peak,
            HrrCurve::Table { points } => points.iter().map(|p| p[1]).fold(0.0, f64::max),
        }
    }

    /// Whether the heat release rate changes in time.
    pub fn changes(&self) -> bool {
        match self {
            HrrCurve::Constant { .. } => false,
            HrrCurve::TSquared { .. } => true,
            HrrCurve::Table { points } => points.windows(2).any(|w| w[0][1] != w[1][1]),
        }
    }

    /// When the heat release rate reaches its peak, s (0 for a constant one).
    pub fn time_to_peak(&self) -> f64 {
        match self {
            HrrCurve::Constant { .. } => 0.0,
            HrrCurve::TSquared { alpha, peak, start, .. } => start + (peak / alpha.value.max(1e-300)).sqrt(),
            HrrCurve::Table { points } => {
                let p = self.peak();
                points.iter().find(|q| q[1] >= p).map_or(0.0, |q| q[0])
            }
        }
    }

    /// What is wrong with the curve, if anything.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x >= 0.0;
        match self {
            HrrCurve::Constant { hrr } if !(ok(*hrr) && *hrr > 0.0) => Some("the heat release rate must be above zero (W: 500 kW is 5e5)".into()),
            HrrCurve::TSquared { alpha, peak, start, .. } => {
                if !(ok(*peak) && *peak > 0.0) {
                    Some("the peak heat release rate must be above zero (W: 1 MW is 1e6)".into())
                } else if !(alpha.value.is_finite() && alpha.value > 0.0) {
                    Some("the growth coefficient α must be above zero (W/s²; a fast fire has 46.9)".into())
                } else if !ok(*start) {
                    Some("the start time must be zero or more (s)".into())
                } else {
                    None
                }
            }
            HrrCurve::Table { points } => {
                if points.is_empty() {
                    Some("give the table at least one point (time s, heat release rate W)".into())
                } else if points.iter().any(|p| !p[0].is_finite() || !ok(p[1])) {
                    Some("the table's heat release rates must be zero or more (W) and its times numbers (s)".into())
                } else if points.windows(2).any(|w| w[1][0] <= w[0][0]) {
                    Some("the table's times must rise from point to point".into())
                } else if self.peak() <= 0.0 {
                    Some("the table never releases heat: give it a heat release rate above zero".into())
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    /// In words, for lists: "t² fast to 1.5 MW", "1 MW steady".
    pub fn summary(&self) -> String {
        match self {
            HrrCurve::Constant { hrr } => format!("{} steady", power(*hrr)),
            HrrCurve::TSquared { growth, alpha, peak, .. } => {
                if alpha.is_auto() {
                    format!("t² {} to {}", growth.id().replace('_', "-"), power(*peak))
                } else {
                    format!("t² (α {:.4} kW/s²) to {}", alpha.value / 1e3, power(*peak))
                }
            }
            HrrCurve::Table { points } => format!("table of {} points, peak {}", points.len(), power(self.peak())),
        }
    }
}

/// The value of a (time, value) table at `t`: linear in between, the end values beyond.
fn table_at(points: &[[f64; 2]], t: f64) -> f64 {
    let (Some(first), Some(last)) = (points.first(), points.last()) else {
        return 0.0;
    };
    if t <= first[0] {
        return first[1];
    }
    if t >= last[0] {
        return last[1];
    }
    for w in points.windows(2) {
        if t >= w[0][0] && t <= w[1][0] {
            let s = (t - w[0][0]) / (w[1][0] - w[0][0]).max(1e-300);
            return w[0][1] + s * (w[1][1] - w[0][1]);
        }
    }
    last[1]
}

/// A power in W as "850 kW" or "1.5 MW".
pub fn power(w: f64) -> String {
    if w.abs() >= 1e6 {
        format!("{} MW", trim(w / 1e6))
    } else {
        format!("{} kW", trim(w / 1e3))
    }
}

fn trim(x: f64) -> String {
    let s = format!("{x:.2}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// Where a fire gives off its heat and smoke.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum FireShape {
    /// The cells of a box with sides along x, y and z (a burning sofa, a stack of pallets).
    Box { min: [f64; 3], max: [f64; 3] },
    /// The cells of a cylinder: axis through `centre` along `axis`, `length` long in all (half on
    /// each side of the centre), `radius` wide (a pool fire with its flame, a waste bin).
    Cylinder { centre: [f64; 3], axis: [f64; 3], radius: f64, length: f64 },
    /// The cells of a ball.
    Sphere { centre: [f64; 3], radius: f64 },
    /// A burner on a boundary (a wall or floor surface of its own): the heat and smoke go into
    /// the cells over it up to the flame height (Heskestad's mean flame height at the peak heat
    /// release rate unless you give it, m), and at least the first layer of cells.
    Burner {
        boundary: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        flame_height: Option<f64>,
    },
}

impl FireShape {
    /// The volume shape (None for a burner).
    pub fn zone(&self) -> Option<ZoneShape> {
        match self {
            FireShape::Box { min, max } => Some(ZoneShape::Box { min: *min, max: *max }),
            FireShape::Cylinder { centre, axis, radius, length } => Some(ZoneShape::Cylinder { centre: *centre, axis: *axis, radius: *radius, length: *length }),
            FireShape::Sphere { centre, radius } => Some(ZoneShape::Sphere { centre: *centre, radius: *radius }),
            FireShape::Burner { .. } => None,
        }
    }

    /// The type's id ("box", "cylinder", "sphere", "burner").
    pub fn id(&self) -> &'static str {
        match self {
            FireShape::Box { .. } => "box",
            FireShape::Cylinder { .. } => "cylinder",
            FireShape::Sphere { .. } => "sphere",
            FireShape::Burner { .. } => "burner",
        }
    }

    /// What is wrong with the shape, if anything.
    pub fn problem(&self) -> Option<String> {
        match self {
            FireShape::Burner { boundary, flame_height } => {
                if boundary.trim().is_empty() {
                    Some("name the boundary the burner sits on".into())
                } else if flame_height.is_some_and(|h| !(h.is_finite() && h > 0.0)) {
                    Some("the flame height must be above zero (m), or left out for Heskestad's".into())
                } else {
                    None
                }
            }
            _ => self.zone().and_then(|z| z.problem()),
        }
    }
}

/// A fire: a source of heat and smoke with a prescribed heat release rate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Fire {
    pub name: String,
    /// Where it burns: a box, cylinder or ball of cells, or a burner on a boundary.
    pub shape: FireShape,
    /// Its heat release rate against time.
    pub hrr: HrrCurve,
    /// What burns (the C/VM2 design fire by default).
    #[serde(default)]
    pub fuel: Fuel,
    /// Share of the heat that leaves as thermal radiation, χ_r (0.35 by default, the C/VM2
    /// design-fire value).
    #[serde(default = "Fire::unknown_radiative_fraction")]
    pub radiative_fraction: Resolved<f64>,
}

/// What a fire's burning makes, per kilogram of fuel, and the lumped products gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Products {
    /// Share of the fuel that burns, χ_b (the combustion efficiency; the rest leaves unburned).
    pub burned: f64,
    /// Oxygen used, kg per kg of fuel.
    pub oxygen: f64,
    /// Air used, kg per kg of fuel: its oxygen burns, its nitrogen and argon join the products.
    pub air: f64,
    /// Mass fractions of the products gas.
    pub co2: f64,
    pub h2o: f64,
    pub co: f64,
    pub soot: f64,
    /// Nitrogen and argon (of the air used and of the fuel).
    pub inert: f64,
    /// Fuel that did not burn.
    pub unburned: f64,
    /// The products as one ideal gas (soot carries mass but, as particles, no moles).
    pub gas: GasProperties,
}

impl Products {
    /// Kilograms of products per kilogram of fuel: the fuel and the air it used.
    pub fn per_fuel(&self) -> f64 {
        1.0 + self.air
    }
}

impl Fire {
    fn unknown_radiative_fraction() -> Resolved<f64> {
        Resolved::auto(RADIATIVE_FRACTION, "fire.radiative_fraction", "not worked out yet", vec![])
    }

    /// A fire with the defaults: the C/VM2 design fuel and radiative fraction.
    pub fn new(name: &str, shape: FireShape, hrr: HrrCurve) -> Fire {
        let mut f = Fire { name: name.into(), shape, hrr, fuel: Fuel::default(), radiative_fraction: Fire::unknown_radiative_fraction() };
        f.refresh();
        f
    }

    /// Bring the automatic values up to date: the fuel's from its preset, α from the growth
    /// class, the radiative fraction.
    pub fn refresh(&mut self) {
        self.fuel.refresh();
        self.hrr.refresh();
        self.radiative_fraction.refresh(Resolved::auto(
            RADIATIVE_FRACTION,
            "fire.radiative_fraction",
            "χ_r = 0.35, the radiative fraction of the C/VM2 design fires (MBIE 2025, Table 2.3.2.1); sooty fires radiate more, clean gas flames less",
            vec![],
        ));
    }

    /// The name of its products gas in the mixture ("Sofa products").
    pub fn products_name(&self) -> String {
        format!("{} products", self.name)
    }

    /// Fuel burnt per second at heat release rate `q` W, kg/s: Q/ΔH_c.
    pub fn fuel_rate(&self, q: f64) -> f64 {
        q / self.fuel.heat_of_combustion.value
    }

    /// Mean flame height of a burner of area `area` m² at the peak heat release rate, m:
    /// the given one, or Heskestad's (at least zero).
    pub fn flame_height(&self, area: f64) -> f64 {
        match self.shape {
            FireShape::Burner { flame_height: Some(h), .. } => h,
            _ => heskestad_flame_height(self.hrr.peak(), (4.0 * area / std::f64::consts::PI).sqrt()).max(0.0),
        }
    }

    /// What its burning makes, per kilogram of fuel (see the module's notes on oxygen).
    pub fn products(&self) -> Result<Products, String> {
        let f = self.fuel.formula.value;
        if let Some(p) = f.problem() {
            return Err(p);
        }
        let dh = self.fuel.heat_of_combustion.value;
        let (ys, yco) = (self.fuel.soot_yield.value, self.fuel.co_yield.value);
        let mf = f.molar_mass();
        let nf = 1.0 / mf; // mol of fuel per kg
        let (n_soot, n_co) = (ys / M_C, yco / M_CO);
        // the share that burns: Huggett's oxygen, plus what the CO and soot leave unused
        let whole = nf * f.oxygen();
        let burned = ((dh / HEAT_PER_OXYGEN / M_O2 + 0.5 * n_co + n_soot) / whole).min(1.0);
        let carbon = burned * nf * f.c;
        if n_co + n_soot > carbon * (1.0 + 1e-9) {
            return Err(format!(
                "the soot and CO yields hold {:.3} kg of carbon per kg of fuel, more than the burning fuel has ({:.3}): lower them",
                n_soot * M_C + n_co * M_C,
                carbon * M_C
            ));
        }
        let n_o2 = burned * whole - 0.5 * n_co - n_soot;
        let oxygen = n_o2 * M_O2;
        let air = oxygen / AIR_OXYGEN;
        let m_co2 = (carbon - n_co - n_soot) * M_CO2;
        let m_h2o = burned * nf * f.h / 2.0 * M_H2O;
        let m_co = n_co * M_CO;
        let m_soot = n_soot * M_C;
        let m_n2 = burned * nf * f.n / 2.0 * M_N2;
        let m_rest = air - oxygen;
        let m_fuel = 1.0 - burned;
        let total = m_co2 + m_h2o + m_co + m_soot + m_n2 + m_rest + m_fuel;
        // the unburned fuel's true make-up (tars, monomers, CO-rich gases) is unknown: it counts
        // with at least the molar mass of air, so a polymer's light formula unit (CH2: 14 g/mol)
        // does not lighten the smoke
        let m_unburned = mf.max(M_AIR);
        // (mass, molar mass, c_p, viscosity at 300 K, Fuller diffusion volume) of each gas
        let lib = |id: &str| crate::species::library_gas(id).map(|g| g.properties).expect("library gas");
        let (co2, h2o, n2) = (lib("co2"), lib("h2o"), lib("n2"));
        let fuel_volume = 15.9 * f.c + 2.31 * f.h + 6.11 * f.o + 4.54 * f.n;
        let gases = [
            (m_co2, M_CO2, co2.specific_heat, co2.viscosity, co2.diffusion_volume),
            (m_h2o, M_H2O, h2o.specific_heat, h2o.viscosity, h2o.diffusion_volume),
            // CO at 300 K: Incropera & DeWitt, Table A.4; diffusion volume: Poling et al., Table 11-1
            (m_co, M_CO, 1043.0, 1.75e-5, 18.0),
            (
                m_n2 + m_rest,
                M_N2 * m_n2 / (m_n2 + m_rest).max(1e-300) + inert_air_molar_mass() * m_rest / (m_n2 + m_rest).max(1e-300),
                n2.specific_heat,
                n2.viscosity,
                n2.diffusion_volume,
            ),
            (m_fuel, m_unburned, 1500.0, 1.0e-5, fuel_volume),
        ];
        let moles: Vec<f64> = gases.iter().map(|g| g.0 / g.1).collect();
        let n_total: f64 = moles.iter().sum();
        let x: Vec<f64> = moles.iter().map(|n| n / n_total).collect();
        let m: Vec<f64> = gases.iter().map(|g| g.1).collect();
        let mu: Vec<f64> = gases.iter().map(|g| g.3).collect();
        // soot's specific heat: graphite at 300 K, 709 J/(kg·K) (Incropera & DeWitt, Table A.3)
        let cp = (gases.iter().map(|g| g.0 * g.2).sum::<f64>() + m_soot * 709.0) / total;
        let gas = GasProperties {
            molar_mass: total / n_total,
            specific_heat: cp,
            viscosity: wilke_viscosity(&x, &mu, &m),
            diffusion_volume: gases.iter().zip(&x).map(|(g, x)| g.4 * x).sum(),
            flammability: None,
        };
        Ok(Products {
            burned,
            oxygen,
            air,
            co2: m_co2 / total,
            h2o: m_h2o / total,
            co: m_co / total,
            soot: m_soot / total,
            inert: (m_n2 + m_rest) / total,
            unburned: m_fuel / total,
            gas,
        })
    }

    /// What is wrong with the fire, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.name.trim().is_empty() {
            return Some("give the fire a name".into());
        }
        if let Some(p) = self.shape.problem() {
            return Some(p);
        }
        if let Some(p) = self.hrr.problem() {
            return Some(p);
        }
        if let Some(p) = self.fuel.problem() {
            return Some(p);
        }
        let x = self.radiative_fraction.value;
        if !(x.is_finite() && (0.0..1.0).contains(&x)) {
            return Some("the radiative fraction is a share of the heat, from 0 up to (not including) 1: 0.35 is usual".into());
        }
        self.products().err()
    }

    /// In words, for lists: "t² fast to 1.5 MW, Design fire (C/VM2)".
    pub fn summary(&self) -> String {
        format!("{}, {}", self.hrr.summary(), self.fuel.label())
    }
}

/// The physics `c` with each fire's products as a gas of its mixture (a mixture in air comes
/// with the first): what the solver transports. None when the physics has no fire.
pub fn with_products(c: &Continuum) -> Result<Option<Continuum>, String> {
    if c.fires.is_empty() {
        return Ok(None);
    }
    let mut out = c.clone();
    let mut sp = out.species.take().unwrap_or_default();
    for f in &c.fires {
        let mut f = f.clone();
        f.refresh();
        if let Some(p) = f.problem() {
            return Err(format!("fire \"{}\": {p}", f.name));
        }
        let products = f.products()?;
        let mut comp = Component::of(&f.products_name());
        comp.properties = Some(products.gas);
        sp.components.push(comp);
    }
    out.species = Some(sp);
    Ok(Some(out))
}

/// The dependency rules of fires: heat comes on (at 20 °C), the density becomes an ideal gas
/// that follows the temperature, and gravity comes on. Returns what changed.
pub fn resolve(c: &mut Continuum) -> Vec<Change> {
    let mut out = vec![];
    if c.fires.is_empty() {
        return out;
    }
    for f in c.fires.iter_mut() {
        f.refresh();
    }
    // a free surface or a compressible gas cannot take a fire: the case check says so
    if c.free_surface() || !c.equation_of_state.is_constant_density() {
        return out;
    }
    if c.energy.is_none() {
        c.energy = Some(Energy::at(ROOM_TEMPERATURE));
        out.push(Change {
            field: "energy".into(),
            value: format!("on, {}", In(ROOM_TEMPERATURE, "K")),
            reason: "a fire heats the gas, so the run solves for its temperature".into(),
        });
    }
    if matches!(c.density, DensityModel::Constant | DensityModel::Boussinesq) {
        c.density = DensityModel::ideal_gas();
        out.push(Change {
            field: "density".into(),
            value: "ideal_gas".into(),
            reason: "a fire heats gas by hundreds of degrees, far beyond what constant or Boussinesq density covers: the density follows the temperature and the smoke".into(),
        });
    }
    if c.gravity.is_none() {
        c.gravity = Some(STANDARD_GRAVITY);
        out.push(Change { field: "gravity".into(), value: "9.81 m/s² down".into(), reason: "hot smoke rises by its buoyancy, which needs gravity".into() });
    }
    out
}

/// The case check's findings on the fires of physics `c`.
pub fn issues(s: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    if c.fires.is_empty() {
        return v;
    }
    let node = NodePath::new(&["physics", &c.name, "fires"]);
    let mut seen: Vec<&str> = vec![];
    for f in &c.fires {
        let fnode = node.child(&f.name);
        let mut f2 = f.clone();
        f2.refresh();
        if let Some(p) = f2.problem() {
            v.push(Issue::error(fnode.clone(), format!("fire \"{}\": {p}", f.name)).rule("fire.settings"));
        }
        if seen.contains(&f.name.as_str()) {
            v.push(Issue::error(fnode.clone(), format!("two fires are called \"{}\": give each its own name", f.name)).rule("fire.names"));
        }
        seen.push(&f.name);
        if c.species.as_ref().is_some_and(|sp| sp.component(&f.products_name()).is_some()) {
            v.push(
                Issue::error(fnode.clone(), format!("the mixture already has a gas called \"{}\", the name of the fire's smoke: rename the fire", f.products_name()))
                    .rule("fire.names"),
            );
        }
        if let FireShape::Burner { boundary, .. } = &f.shape {
            let found = s.regions.0.iter().filter(|r| r.physics == c.name).flat_map(|r| r.boundaries.0.iter()).find(|b| &b.name == boundary);
            match found {
                None => v.push(
                    Issue::error(
                        fnode.clone(),
                        format!("fire \"{}\" burns on boundary \"{boundary}\", which no region of physics \"{}\" has: give the burner a boundary of its own", f.name, c.name),
                    )
                    .rule("fire.burner_boundary"),
                ),
                Some(b) if !matches!(b.kind, BoundaryKind::Wall { .. }) => v.push(
                    Issue::error(fnode.clone(), format!("fire \"{}\" burns on boundary \"{boundary}\", which is not a wall: a burner sits on a wall or floor surface", f.name))
                        .rule("fire.burner_kind"),
                ),
                Some(_) => {}
            }
        }
    }
    if c.free_surface() {
        v.push(
            Issue::error(node.clone(), "fires burn in a gas: this physics has a free surface (two fluids)")
                .rule("fire.free_surface")
                .hint("Use one-fluid physics of air for a fire."),
        );
    }
    if !c.equation_of_state.is_constant_density() {
        v.push(
            Issue::error(node.clone(), "fires run at low Mach number with the density model of the gas mixture; this physics is an ideal gas, whose density follows pressure and temperature, and the two do not combine yet")
                .rule("fire.compressible")
                .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": {"type": "constant_density"}})),
        );
    }
    if matches!(c.density, DensityModel::Polynomial { .. }) {
        v.push(Issue::error(node.clone(), "a fire's hot gas needs the ideal-gas density; the density polynomial is for liquids").rule("fire.density").fix(
            "Use the ideal-gas density",
            "density.set",
            json!({"physics": c.name, "density": DensityModel::ideal_gas()}),
        ));
    }
    if let crate::setup::Phases::Single { material } = &c.phases {
        if s.material(material).is_some_and(|m| m.density > 10.0) {
            v.push(
                Issue::error(node.clone(), format!("fires burn in air, and the fluid of physics \"{}\" is {material}", c.name))
                    .rule("fire.gas")
                    .fix("Use air", "physics.set", json!({"name": c.name, "phases": crate::setup::Phases::Single { material: "Air".into() }})),
            );
        }
    }
    // the fire's gases expand: the low-Mach solver holds the thermodynamic pressure, so the
    // expansion must leave through an opening
    let open = s.regions.0.iter().filter(|r| r.physics == c.name).flat_map(|r| r.boundaries.0.iter()).any(|b| matches!(b.kind, BoundaryKind::Outlet { .. }));
    if !open {
        v.push(
            Issue::error(node.clone(), "a fire's hot gases expand and need a way out: no boundary of this physics is an opening (outlet)")
                .rule("fire.no_opening")
                .hint("Make a door, window or vent an outlet at 0 Pa (ambient pressure), or put the fire in a domain whose open sides are outlets."),
        );
    }
    let radiation = c.energy.as_ref().and_then(|e| e.radiation.as_ref());
    let into_radiation = radiation.is_some_and(|r| r.model != crate::radiation::RadiationModel::SurfaceToSurface);
    if !into_radiation {
        let why = if radiation.is_some() { "surface-to-surface radiation has no gas to carry it" } else { "the physics has no radiation" };
        v.push(
            Issue::info(node.clone(), format!("the fires' radiative fraction leaves the run as radiation that reaches nothing ({why}): the gas gets (1 − χ_r) of the heat"))
                .rule("fire.radiation_lost"),
        );
    }
    v
}

/// Add fire `fire` to physics `physics`, or replace the one of that name.
pub fn set(s: &mut Setup, physics: &str, mut fire: Fire) -> Result<NodePath, String> {
    if fire.name.trim().is_empty() {
        return Err("give the fire a name".into());
    }
    fire.refresh();
    if let Some(p) = fire.problem() {
        return Err(format!("fire \"{}\": {p}", fire.name));
    }
    let i = s.physics.find(physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    let c = s.physics.get_mut(i).expect("found above");
    if c.free_surface() {
        return Err("fires burn in a gas: this physics has a free surface (two fluids)".into());
    }
    let name = fire.name.clone();
    match c.fires.iter_mut().find(|f| f.name == name) {
        Some(f) => *f = fire,
        None => c.fires.push(fire),
    }
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "fires", &name]))
}

/// Remove fire `name` from physics `physics`.
pub fn remove(s: &mut Setup, physics: &str, name: &str) -> Result<NodePath, String> {
    let i = s.physics.find(physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    let c = s.physics.get_mut(i).expect("found above");
    let n = c.fires.len();
    c.fires.retain(|f| f.name != name);
    if c.fires.len() == n {
        return Err(format!("physics \"{physics}\" has no fire \"{name}\""));
    }
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "fires"]))
}

// ---------------------------------------------------------------------------------------------
// Correlations of fire-safety engineering

/// Characteristic fire diameter D* = (Q / (ρ∞ c_p T∞ √g))^(2/5), m, of a fire of `q` W in
/// surroundings of density `rho` (kg/m³), specific heat `cp` (J/(kg·K)) and temperature `t` (K)
/// under gravity `g` (m/s²): the length scale of buoyant fire plumes; D*/δx, with δx the cell
/// size, measures how well a mesh resolves a fire (U.S. NRC NUREG-1824 / EPRI 1011999,
/// *Verification and Validation of Selected Fire Models for Nuclear Power Plant Applications*,
/// 2007, vol. 7).
pub fn characteristic_diameter(q: f64, rho: f64, cp: f64, t: f64, g: f64) -> f64 {
    (q.max(0.0) / (rho * cp * t * g.sqrt())).powf(0.4)
}

/// D* in standard surroundings: air at 20 °C (1.204 kg/m³, 1005 J/(kg·K)) and g = 9.81 m/s².
pub fn characteristic_diameter_in_air(q: f64) -> f64 {
    characteristic_diameter(q, 1.204, 1005.0, ROOM_TEMPERATURE, 9.81)
}

/// Heskestad's mean flame height L = 0.235 Q^(2/5) − 1.02 D, m, of a fire of `q` W (Q in kW in
/// the formula) and diameter `d` m (Heskestad, *Luminous heights of turbulent diffusion flames*,
/// Fire Safety Journal 5 (1983) 103–108; SFPE Handbook, *Fire plumes, flame height, and air
/// entrainment*). It may come out negative for a very wide, weak fire: the flames are then
/// a sheet of small flamelets.
pub fn heskestad_flame_height(q: f64, d: f64) -> f64 {
    0.235 * (q.max(0.0) / 1e3).powf(0.4) - 1.02 * d
}

/// The three regions of McCaffrey's fire plume, by height over the fire's power z/Q^(2/5).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlumeRegion {
    /// z/Q^(2/5) < 0.08 m/kW^(2/5): the continuous flame.
    Flame,
    /// 0.08 to 0.20: the intermittent flame.
    Intermittent,
    /// above 0.20: the buoyant plume.
    Plume,
}

/// McCaffrey's centreline velocity (m/s) and temperature rise (K) at height `z` m over a fire of
/// `q` W in surroundings at `t_amb` K: u = κ (z/Q^(2/5))^η Q^(1/5) and
/// ΔT = (κ/C)² (z/Q^(2/5))^(2η−1) T∞ / (2g), with Q in kW, C = 0.9 and κ, η = 6.8 m^½/s, ½ in
/// the continuous flame, 1.9 m/(kW^(1/5) s), 0 in the intermittent flame and 1.1
/// m^(4/3)/(kW^(1/3) s), −⅓ in the plume (McCaffrey, *Purely buoyant diffusion flames: some
/// experimental results*, NBSIR 79-1910, National Bureau of Standards, 1979; constants as in
/// Drysdale, *An Introduction to Fire Dynamics*, ch. 4).
pub fn mccaffrey_centreline(q: f64, z: f64, t_amb: f64) -> (f64, f64, PlumeRegion) {
    let qk = (q / 1e3).max(1e-300);
    let s = z.max(0.0) / qk.powf(0.4);
    let (kappa, eta, region) = if s < 0.08 {
        (6.8, 0.5, PlumeRegion::Flame)
    } else if s < 0.20 {
        (1.9, 0.0, PlumeRegion::Intermittent)
    } else {
        (1.1, -1.0 / 3.0, PlumeRegion::Plume)
    };
    let g = 9.81;
    let u = kappa * s.powf(eta) * qk.powf(0.2);
    let dt = (kappa / 0.9_f64).powi(2) * s.powf(2.0 * eta - 1.0) * t_amb / (2.0 * g);
    (u, dt, region)
}

/// Extinction coefficient of smoke, 1/m: K = K_m ρ_soot, with `soot_density` the mass of soot
/// per volume (kg/m³) and K_m = 8700 m²/kg (Mulholland & Croarkin 2000).
pub fn extinction(soot_density: f64) -> f64 {
    MASS_EXTINCTION * soot_density.max(0.0)
}

/// Visibility through smoke of soot density `soot_density` kg/m³, m: V = C/K (Jin 1978), with
/// C = 3 for signs that reflect light and 8 for signs that give it, at most 30 m.
pub fn visibility(soot_density: f64, c: f64) -> f64 {
    let k = extinction(soot_density);
    if k <= c / VISIBILITY_MAX {
        VISIBILITY_MAX
    } else {
        c / k
    }
}

/// Purser's fractional effective dose of the asphyxiant gases per minute of exposure:
/// 3.317e-5 [CO]^1.036 V / D for carbon monoxide ([CO] in ppm, V = 25 L/min, D = 30 % COHb),
/// times the hyperventilation that CO2 brings, exp(0.1903 %CO2 + 2.0004) / 7.1, plus
/// 1 / exp(8.13 − 0.54 (20.9 − %O2)) for the lack of oxygen (Purser, SFPE Handbook, 4th ed.
/// 2008, section 2, chapter 6). Incapacitation is expected near a dose of 1. HCN and irritants
/// are left out (the fires here make neither).
pub fn fed_per_minute(co_ppm: f64, co2_percent: f64, o2_percent: f64) -> f64 {
    let co = 3.317e-5 * co_ppm.max(0.0).powf(1.036) * BREATHING_RATE / INCAPACITATING_COHB;
    let hv = (0.1903 * co2_percent.max(0.0) + 2.0004).exp() / 7.1;
    let o2 = 1.0 / (8.13 - 0.54 * (20.9 - o2_percent.min(20.9))).exp();
    co * hv + o2
}

/// The smoke layer of a temperature profile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layer {
    /// Height of the interface above the floor, m.
    pub height: f64,
    /// Mean temperature of the hot upper layer, K.
    pub upper: f64,
    /// Temperature of the cool lower layer, K.
    pub lower: f64,
}

/// The smoke layer height of a vertical temperature profile by the integral method of Janssens &
/// Tran (*Data reduction of room tests for zone model validation*, Journal of Fire Sciences 10
/// (1992) 528–555): with I₁ = ∫₀ᴴ T dz and I₂ = ∫₀ᴴ 1/T dz,
///
/// ```text
/// z_int = T_l (I₁ I₂ − H²) / (I₁ + I₂ T_l² − 2 T_l H)
/// ```
///
/// where T_l is the temperature at the floor and H the ceiling height; the upper layer's
/// temperature is the mean above z_int. `z` are heights above the floor (rising), `t` the
/// temperatures (K) there, `ceiling` the height H; the profile holds its end values down to the
/// floor and up to the ceiling. None when the profile is flat (no layer) or too short.
pub fn janssens_tran(z: &[f64], t: &[f64], ceiling: f64) -> Option<Layer> {
    if z.len() < 2 || z.len() != t.len() || ceiling.is_nan() || ceiling <= 0.0 {
        return None;
    }
    // trapezoids over the profile, with its ends held to the floor and the ceiling
    let mut pts: Vec<(f64, f64)> = vec![(0.0, t[0])];
    pts.extend(z.iter().zip(t).filter(|(z, _)| **z > 0.0 && **z < ceiling).map(|(z, t)| (*z, *t)));
    pts.push((ceiling, *t.last()?));
    let integral = |f: &dyn Fn(f64) -> f64, lo: f64| -> f64 {
        pts.windows(2)
            .map(|w| {
                let (a, b) = (w[0].0.max(lo), w[1].0.max(lo));
                if b <= a {
                    return 0.0;
                }
                // the profile's value at a and b (linear between the points)
                let at = |x: f64| w[0].1 + (w[1].1 - w[0].1) * (x - w[0].0) / (w[1].0 - w[0].0).max(1e-300);
                0.5 * (f(at(a)) + f(at(b))) * (b - a)
            })
            .sum()
    };
    let h = ceiling;
    let i1 = integral(&|t| t, 0.0);
    let i2 = integral(&|t| 1.0 / t, 0.0);
    let tl = t[0];
    let den = i1 + i2 * tl * tl - 2.0 * tl * h;
    let limit = 1e-9 * i1.abs();
    if den.is_nan() || limit.is_nan() || den.abs() <= limit {
        return None;
    }
    let zi = (tl * (i1 * i2 - h * h) / den).clamp(0.0, h);
    let upper = if h - zi > 1e-12 { integral(&|t| t, zi) / (h - zi) } else { *t.last()? };
    Some(Layer { height: zi, upper, lower: tl })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs().max(1e-300)
    }

    #[test]
    fn t_squared_classes_reach_1055_kw_at_their_growth_times() {
        // NFPA 92: α = 0.00293, 0.01172, 0.0469, 0.1876 kW/s² for slow, medium, fast, ultra-fast
        for (g, alpha_kw) in [(Growth::Slow, 0.00293), (Growth::Medium, 0.01172), (Growth::Fast, 0.0469), (Growth::UltraFast, 0.1876)] {
            assert!(close(g.alpha() / 1e3, alpha_kw, 2e-3), "{g:?}: {}", g.alpha() / 1e3);
            let c = HrrCurve::t_squared(g, 5e6);
            assert!(close(c.at(g.time()), T_SQUARED_REFERENCE, 1e-12));
        }
        // it levels off at the peak, and its energy is the exact integral
        let c = HrrCurve::t_squared(Growth::Fast, 1e6);
        let top = (1e6 / Growth::Fast.alpha()).sqrt();
        assert!(close(c.time_to_peak(), top, 1e-12));
        assert_eq!(c.at(top + 100.0), 1e6);
        let a = Growth::Fast.alpha();
        assert!(close(c.energy(0.0, 100.0), a * 1e6 / 3.0, 1e-12));
        assert!(close(c.energy(0.0, top + 50.0), a * top.powi(3) / 3.0 + 1e6 * 50.0, 1e-12));
        let numeric: f64 = (0..20000).map(|k| c.at((k as f64 + 0.5) * 0.01) * 0.01).sum();
        assert!(close(c.energy(0.0, 200.0), numeric, 1e-6));
        // a start time shifts it
        let mut d = c.clone();
        if let HrrCurve::TSquared { start, .. } = &mut d {
            *start = 30.0;
        }
        assert_eq!(d.at(29.0), 0.0);
        assert!(close(d.at(130.0), c.at(100.0), 1e-12));
        assert!(c.changes() && !HrrCurve::Constant { hrr: 1e5 }.changes());
        assert_eq!(c.summary(), "t² fast to 1 MW");
    }

    #[test]
    fn a_given_alpha_is_kept() {
        let mut c = HrrCurve::t_squared(Growth::Fast, 1e6);
        if let HrrCurve::TSquared { alpha, .. } = &mut c {
            alpha.set(20.0);
        }
        c.refresh();
        assert!(close(c.at(10.0), 2000.0, 1e-12));
        assert!(c.summary().contains("α"));
    }

    #[test]
    fn tables_interpolate_and_integrate_exactly() {
        let c = HrrCurve::Table { points: vec![[0.0, 0.0], [100.0, 1e6], [200.0, 1e6], [300.0, 0.0]] };
        assert!(c.problem().is_none());
        assert_eq!(c.at(50.0), 5e5);
        assert_eq!(c.at(150.0), 1e6);
        assert_eq!(c.at(400.0), 0.0);
        assert!(close(c.energy(0.0, 300.0), 2e8, 1e-12));
        assert!(close(c.energy(50.0, 150.0), 0.5 * (5e5 + 1e6) * 50.0 + 1e6 * 50.0, 1e-12));
        assert_eq!(c.peak(), 1e6);
        assert_eq!(c.time_to_peak(), 100.0);
        assert!(HrrCurve::Table { points: vec![[0.0, 1.0], [0.0, 2.0]] }.problem().is_some());
        assert!(HrrCurve::Constant { hrr: -1.0 }.problem().is_some());
    }

    #[test]
    fn formulas_read_and_show() {
        let f = Formula::parse("C3H8").unwrap();
        assert_eq!(f, Formula::new(3.0, 8.0, 0.0, 0.0));
        assert!(close(f.molar_mass(), 0.044_097, 1e-4));
        assert_eq!(f.oxygen(), 5.0);
        assert_eq!(Formula::parse("C2H5OH").unwrap(), Formula::new(2.0, 6.0, 1.0, 0.0));
        assert_eq!(Formula::parse("CH1.7O0.74N0.002").unwrap().to_string(), "CH1.7O0.74N0.002");
        assert!(Formula::parse("CH1.5Cl0.5").is_err());
        assert!(Formula::new(0.0, 2.0, 0.0, 0.0).problem().is_some());
    }

    #[test]
    fn presets_fill_the_fuel_and_given_values_stay() {
        for p in FUELS {
            let f = Fuel::preset(p.id);
            assert!(f.problem().is_none(), "{}: {:?}", p.id, f.problem());
            assert_eq!(f.heat_of_combustion.value, p.heat_of_combustion);
            let fire = Fire { fuel: f, ..Fire::new("F", FireShape::Sphere { centre: [0.0; 3], radius: 0.5 }, HrrCurve::Constant { hrr: 1e5 }) };
            assert!(fire.problem().is_none(), "{}: {:?}", p.id, fire.problem());
        }
        assert_eq!(fuel_preset("Wood (red oak)").unwrap().id, "wood");
        assert_eq!(fuel_preset("Design fire (C/VM2)").unwrap().id, "design_fire");
        // from a case file: the preset alone, then one value of your own
        let mut f: Fuel = serde_json::from_str(r#"{"preset": "wood", "soot_yield": 0.03}"#).unwrap();
        f.refresh();
        assert_eq!(f.heat_of_combustion.value, 12.4e6);
        assert_eq!(f.soot_yield.value, 0.03);
        assert!(!f.soot_yield.is_auto());
        // a fuel of your own needs all its values
        let mut own: Fuel = serde_json::from_str(r#"{"preset": "cable", "heat_of_combustion": 2.4e7, "soot_yield": 0.1, "co_yield": 0.05}"#).unwrap();
        own.refresh();
        assert!(own.problem().unwrap().contains("formula"));
        own.formula.set(Formula::new(1.0, 1.5, 0.1, 0.0));
        assert!(own.problem().is_none());
        assert_eq!(own.label(), "cable");
    }

    #[test]
    fn products_balance_mass_and_oxygen() {
        for p in FUELS {
            let fire = Fire { fuel: Fuel::preset(p.id), ..Fire::new("F", FireShape::Sphere { centre: [0.0; 3], radius: 0.5 }, HrrCurve::Constant { hrr: 1e6 }) };
            let pr = fire.products().unwrap();
            let sum = pr.co2 + pr.h2o + pr.co + pr.soot + pr.inert + pr.unburned;
            assert!(close(sum, 1.0, 1e-12), "{}: {sum}", p.id);
            // the yields per kg of fuel come back out
            assert!(close(pr.soot * pr.per_fuel(), p.soot_yield, 1e-9) || p.soot_yield == 0.0, "{}", p.id);
            assert!(close(pr.co * pr.per_fuel(), p.co_yield, 1e-9) || p.co_yield == 0.0, "{}", p.id);
            // Huggett: 13.1 MJ per kg of O2, unless the fuel burns whole on less
            let q_per_o2 = p.heat_of_combustion / pr.oxygen;
            if pr.burned < 1.0 {
                assert!(close(q_per_o2, HEAT_PER_OXYGEN, 1e-9), "{}: {q_per_o2}", p.id);
            } else {
                assert!(q_per_o2 > HEAT_PER_OXYGEN, "{}", p.id);
            }
            // smoke is a little lighter than air or about as heavy: water vapour against CO2
            assert!(pr.gas.molar_mass > 0.026 && pr.gas.molar_mass < 0.032, "{}: {}", p.id, pr.gas.molar_mass);
            assert!(pr.gas.problem().is_none(), "{}", p.id);
        }
        // the C/VM2 design fire: about 1.5 kg CO2 and 0.82 kg H2O per kg of fuel (its Table
        // 2.3.2.1 gives those yields for CH2O0.5)
        let fire = Fire::new("F", FireShape::Sphere { centre: [0.0; 3], radius: 0.5 }, HrrCurve::Constant { hrr: 1e6 });
        let pr = fire.products().unwrap();
        assert!(close(pr.co2 * pr.per_fuel(), 1.5, 0.1), "{}", pr.co2 * pr.per_fuel());
        assert!(close(pr.h2o * pr.per_fuel(), 0.82, 0.1), "{}", pr.h2o * pr.per_fuel());
        // wood burns about three quarters of its mass (Tewarson's combustion efficiency 0.73)
        let wood = Fire { fuel: Fuel::preset("wood"), ..fire.clone() };
        let w = wood.products().unwrap();
        assert!(w.burned > 0.70 && w.burned < 0.80, "{}", w.burned);
        // the air's oxygen share
        let m_o2_air = AIR_OXYGEN * M_AIR / M_O2;
        assert!(close(m_o2_air, 0.20946, 1e-3), "{m_o2_air}");
    }

    #[test]
    fn soot_and_co_cannot_hold_more_carbon_than_the_fuel() {
        let mut fire = Fire::new("F", FireShape::Sphere { centre: [0.0; 3], radius: 0.5 }, HrrCurve::Constant { hrr: 1e6 });
        fire.fuel.soot_yield.set(0.9);
        assert!(fire.problem().unwrap().contains("carbon"));
        fire.fuel.soot_yield.set(0.05);
        fire.radiative_fraction.set(1.2);
        assert!(fire.problem().unwrap().contains("radiative fraction"));
    }

    #[test]
    fn correlations() {
        // D* of a 1 MW fire in air at 20 °C: about 0.96 m
        let d = characteristic_diameter_in_air(1e6);
        assert!(close(d, 0.9588, 1e-3), "{d}");
        assert!(close(characteristic_diameter(32e6, 1.204, 1005.0, 293.15, 9.81) / d, 32f64.powf(0.4), 1e-12));
        // Heskestad: 1000 kW over 1 m: 0.235 · 1000^0.4 − 1.02 = 2.70 m
        assert!(close(heskestad_flame_height(1e6, 1.0), 0.235 * 1000f64.powf(0.4) - 1.02, 1e-12));
        assert!(close(heskestad_flame_height(1e6, 1.0), 2.7045, 1e-3));
        // McCaffrey: about 850 K above ambient in the continuous flame, whatever the power
        let (_, dt1, r1) = mccaffrey_centreline(100e3, 0.1, 293.15);
        let (_, dt2, _) = mccaffrey_centreline(400e3, 0.2, 293.15);
        assert_eq!(r1, PlumeRegion::Flame);
        assert!(close(dt1, dt2, 1e-12) && close(dt1, (6.8 / 0.9f64).powi(2) * 293.15 / 19.62, 1e-12), "{dt1}");
        // the plume: ΔT ∝ z^(−5/3), u ∝ z^(−1/3) at a given power
        let (u1, t1, r) = mccaffrey_centreline(100e3, 2.0, 293.15);
        let (u2, t2, _) = mccaffrey_centreline(100e3, 4.0, 293.15);
        assert_eq!(r, PlumeRegion::Plume);
        assert!(close(t1 / t2, 2f64.powf(5.0 / 3.0), 1e-9) && close(u1 / u2, 2f64.powf(1.0 / 3.0), 1e-9));
        // the intermittent region: a velocity of 1.9 Q^(1/5)
        let (u, _, r) = mccaffrey_centreline(100e3, 0.13 * 100f64.powf(0.4), 293.15);
        assert_eq!(r, PlumeRegion::Intermittent);
        assert!(close(u, 1.9 * 100f64.powf(0.2), 1e-9));
        // visibility: 0.1 g/m³ of soot gives K = 0.87 1/m, so 3.4 m for a reflecting sign and
        // 9.2 m for a lit one; clean air shows the cap
        assert!(close(extinction(1e-4), 0.87, 1e-12));
        assert!(close(visibility(1e-4, SIGN_REFLECTING), 3.0 / 0.87, 1e-12));
        assert!(close(visibility(1e-4, SIGN_LIGHT_EMITTING), 8.0 / 0.87, 1e-12));
        assert_eq!(visibility(0.0, SIGN_REFLECTING), VISIBILITY_MAX);
        // Purser: 1000 ppm of CO for 30 min without CO2 nearly incapacitates
        let fed = 30.0 * fed_per_minute(1000.0, 0.0, 20.9);
        let co = 3.317e-5 * 1000f64.powf(1.036) * 25.0 / 30.0 * (2.0004f64.exp() / 7.1) * 30.0;
        assert!(close(fed, co + 30.0 / 8.13f64.exp(), 1e-12), "{fed}");
        assert!(fed > 0.8 && fed < 1.3, "{fed}");
        // CO2 makes CO worse; less oxygen adds its own dose
        assert!(fed_per_minute(1000.0, 3.0, 20.9) > fed_per_minute(1000.0, 0.0, 20.9));
        assert!(fed_per_minute(0.0, 0.0, 12.0) > 50.0 * fed_per_minute(0.0, 0.0, 20.9));
    }

    #[test]
    fn janssens_tran_finds_a_sharp_interface() {
        // two layers: 300 K below 1.8 m, 500 K above, in a 3 m room
        let z: Vec<f64> = (0..=300).map(|k| k as f64 * 0.01).collect();
        let t: Vec<f64> = z.iter().map(|z| if *z < 1.8 { 300.0 } else { 500.0 }).collect();
        let l = janssens_tran(&z, &t, 3.0).unwrap();
        assert!((l.height - 1.8).abs() < 0.02, "{l:?}");
        assert!((l.upper - 500.0).abs() < 2.0 && l.lower == 300.0, "{l:?}");
        // a smooth layer lies between its edges
        let t: Vec<f64> = z.iter().map(|z| 300.0 + 200.0 / (1.0 + (-(z - 2.0) / 0.1).exp())).collect();
        let l = janssens_tran(&z, &t, 3.0).unwrap();
        assert!(l.height > 1.7 && l.height < 2.3, "{l:?}");
        // no layer in a uniform room
        let flat = vec![300.0; z.len()];
        assert!(janssens_tran(&z, &flat, 3.0).is_none_or(|l| l.height <= 3.0));
    }

    #[test]
    fn fires_read_from_case_files_with_defaults() {
        let f: Fire = serde_json::from_str(
            r#"{"name": "Sofa", "shape": {"type": "box", "min": [0, 0, 0], "max": [1, 1, 0.5]},
                "hrr": {"type": "t_squared", "growth": "fast", "peak": 1.5e6}}"#,
        )
        .unwrap();
        let mut f = f;
        f.refresh();
        assert!(f.problem().is_none(), "{:?}", f.problem());
        assert_eq!(f.fuel.preset, "design_fire");
        assert_eq!(f.radiative_fraction.value, 0.35);
        assert!(close(f.hrr.at(150.0), 1.055e6, 1e-12));
        assert_eq!(f.summary(), "t² fast to 1.5 MW, Design fire (C/VM2)");
        let back: Fire = serde_json::from_str(&serde_json::to_string(&f).unwrap()).unwrap();
        assert_eq!(back, f);
        let b: Fire =
            serde_json::from_str(r#"{"name": "Pan", "shape": {"type": "burner", "boundary": "Burner"}, "hrr": {"type": "constant", "hrr": 1e5}, "fuel": {"preset": "methane"}}"#)
                .unwrap();
        assert!(b.shape.zone().is_none());
        // a 100 kW burner of 0.3 m × 0.3 m: Heskestad's flame is about 0.8 m tall
        let h = b.flame_height(0.09);
        assert!(close(h, 0.235 * 100f64.powf(0.4) - 1.02 * (0.36 / std::f64::consts::PI).sqrt(), 1e-12), "{h}");
    }

    fn tunnel() -> Setup {
        crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 1.0, crate::setup::material("air").unwrap())
    }

    #[test]
    fn products_join_the_mixture() {
        let mut c: Continuum = tunnel().physics.0[0].clone();
        assert!(with_products(&c).unwrap().is_none());
        c.fires.push(Fire::new("Sofa", FireShape::Box { min: [0.0; 3], max: [1.0, 1.0, 0.5] }, HrrCurve::Constant { hrr: 5e5 }));
        let p = with_products(&c).unwrap().unwrap();
        let sp = p.species.unwrap();
        assert_eq!(sp.carrier, "air");
        assert_eq!(sp.components.len(), 1);
        assert_eq!(sp.components[0].label(), "Sofa products");
        assert!(sp.problem().is_none(), "{:?}", sp.problem());
    }

    #[test]
    fn fire_commands_bring_their_dependencies_and_checks() {
        let mut s = tunnel();
        let fire = Fire::new("Sofa", FireShape::Box { min: [0.0; 3], max: [1.0, 1.0, 0.5] }, HrrCurve::t_squared(Growth::Fast, 1e6));
        let done = s.apply(crate::setup::SetupEdit::SetFire { physics: "Fluid".into(), fire: fire.clone() }).unwrap();
        assert_eq!(done.node, NodePath::new(&["physics", "Fluid", "fires", "Sofa"]));
        let fields: Vec<&str> = done.changes.iter().map(|c| c.field.as_str()).collect();
        assert!(fields.contains(&"energy") && fields.contains(&"density") && fields.contains(&"gravity"), "{fields:?}");
        let c = s.physics.by_name("Fluid").unwrap();
        assert_eq!(c.density, DensityModel::ideal_gas());
        assert_eq!(c.energy.as_ref().unwrap().initial_temperature, ROOM_TEMPERATURE);
        // the tunnel has an outlet, so only the note on the radiative fraction
        let rules: Vec<String> = s.issues().into_iter().filter(|i| i.rule.starts_with("fire.")).map(|i| i.rule).collect();
        assert_eq!(rules, vec!["fire.radiation_lost".to_string()]);
        // a burner on a boundary that is not a wall, and no opening
        let burner = Fire {
            shape: FireShape::Burner { boundary: "Inlet".into(), flame_height: None },
            ..Fire::new("Pan", FireShape::Sphere { centre: [0.0; 3], radius: 0.1 }, HrrCurve::Constant { hrr: 1e5 })
        };
        s.apply(crate::setup::SetupEdit::SetFire { physics: "Fluid".into(), fire: burner }).unwrap();
        s.regions.0[0].boundaries.0.retain(|b| b.name != "Outlet");
        let rules: Vec<String> = s.issues().into_iter().map(|i| i.rule).collect();
        assert!(rules.contains(&"fire.burner_kind".to_string()) && rules.contains(&"fire.no_opening".to_string()), "{rules:?}");
        // a bad fire is refused, with the reason
        let mut bad = fire.clone();
        bad.hrr = HrrCurve::Constant { hrr: 0.0 };
        let e = s.apply(crate::setup::SetupEdit::SetFire { physics: "Fluid".into(), fire: bad }).unwrap_err();
        assert!(e.contains("above zero"), "{e}");
        s.apply(crate::setup::SetupEdit::RemoveFire { physics: "Fluid".into(), name: "Sofa".into() }).unwrap();
        assert!(s.apply(crate::setup::SetupEdit::RemoveFire { physics: "Fluid".into(), name: "Sofa".into() }).is_err());
        assert_eq!(s.physics.by_name("Fluid").unwrap().fires.len(), 1);
    }
}
