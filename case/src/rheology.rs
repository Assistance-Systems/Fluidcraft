// SPDX-License-Identifier: AGPL-3.0-or-later
//! Non-Newtonian fluids whose viscosity follows the shear rate ("generalized Newtonian
//! fluids"): blood, polymer solutions, slurries, drilling mud, fresh concrete. The viscous
//! stress is τ = 2 μ(γ̇) S with the rate of strain S = ½(∇u + ∇uᵀ) and the shear rate
//! γ̇ = √(2 S:S), the magnitude of the rate-of-strain tensor (Bird, Armstrong & Hassager 1987,
//! *Dynamics of Polymeric Liquids*, vol. 1, 2nd ed., ch. 4, "The generalized Newtonian
//! fluid"; Chhabra & Richardson 2008, *Non-Newtonian Flow and Applied Rheology*, 2nd ed.,
//! ch. 1). The laws are the ones STAR-CCM+ and Fluent offer as "non-Newtonian viscosity".
//!
//! Yield-stress laws (Bingham, Herschel–Bulkley, Casson) have no finite viscosity where the
//! material does not flow. They are regularised after Papanastasiou (1987, J. Rheol. 31,
//! 385–404): the yield term is multiplied by 1 − exp(−m γ̇), which leaves the law as it is
//! where the material flows and makes the unyielded regions (plugs) a very viscous liquid
//! that creeps. The exponent m is automatic unless set ([`NonNewtonian::regularisation`]).
//!
//! Every law's viscosity is held between a lowest and a highest value
//! ([`NonNewtonian::bounds`]): a power law's viscosity goes to zero or to infinity at rest,
//! which no solver can take.
//!
//! For users: docs/models/non-newtonian.md.

use serde::{Deserialize, Serialize};

/// Shear rates (1/s) between which the automatic viscosity bounds hold the law: from slow
/// creep (10⁻³ 1/s) to fast flow through narrow gaps (10⁵ 1/s).
pub const AUTO_SHEAR_RATES: (f64, f64) = (1e-3, 1e5);

/// The automatic regularisation of a yield-stress law: m = [`REGULARISATION_FACTOR`] / γ̇_y,
/// with γ̇_y the shear rate at which the viscous stress equals the yield stress. The
/// regularised law then stays within 0.01 % of the ideal one above γ̇_y / 100, and a plug is
/// about 1000 times as viscous as the material flowing at γ̇_y.
pub const REGULARISATION_FACTOR: f64 = 1000.0;

/// Automatic under-relaxation of the viscosity between iterations (in its logarithm).
pub const AUTO_RELAXATION: f64 = 0.5;

/// How a non-Newtonian fluid's viscosity μ (Pa·s) follows the shear rate γ̇ (1/s).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "law", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ViscosityLaw {
    /// Ostwald–de Waele power law μ = K γ̇ⁿ⁻¹: shear-thinning below n = 1 (polymer solutions,
    /// pastes), shear-thickening above (dense suspensions). Bird, Armstrong & Hassager (1987),
    /// §4.1.
    PowerLaw {
        /// Consistency index K, Pa·sⁿ (the viscosity at a shear rate of 1/s).
        consistency: f64,
        /// Power-law index n (1: Newtonian).
        index: f64,
    },
    /// Carreau (1972, Trans. Soc. Rheol. 16, 99–127): μ = μ∞ + (μ₀ − μ∞) [1 + (λγ̇)²]^((n−1)/2).
    /// A plateau μ₀ at rest, a power law above γ̇ ≈ 1/λ and a plateau μ∞ at high shear: the
    /// usual law for blood and polymer solutions.
    Carreau {
        /// μ₀, Pa·s.
        zero_shear: f64,
        /// μ∞, Pa·s.
        infinite_shear: f64,
        /// λ, s.
        time_constant: f64,
        /// Power-law index n.
        index: f64,
    },
    /// Carreau–Yasuda (Yasuda, Armstrong & Cohen 1981, Rheol. Acta 20, 163–178):
    /// μ = μ∞ + (μ₀ − μ∞) [1 + (λγ̇)ᵃ]^((n−1)/a). The parameter a sets how sharp the turn from
    /// the zero-shear plateau to the power law is; a = 2 is Carreau's law.
    CarreauYasuda {
        /// μ₀, Pa·s.
        zero_shear: f64,
        /// μ∞, Pa·s.
        infinite_shear: f64,
        /// λ, s.
        time_constant: f64,
        /// Power-law index n.
        index: f64,
        /// Transition parameter a.
        a: f64,
    },
    /// Cross (1965, J. Colloid Sci. 20, 417–437): μ = μ∞ + (μ₀ − μ∞) / (1 + (λγ̇)ᵐ). At high
    /// shear rates μ falls like γ̇⁻ᵐ, so m = 1 − n of a power law.
    Cross {
        /// μ₀, Pa·s.
        zero_shear: f64,
        /// μ∞, Pa·s.
        infinite_shear: f64,
        /// λ, s.
        time_constant: f64,
        /// Cross exponent m.
        exponent: f64,
    },
    /// Herschel–Bulkley (1926, Kolloid-Z. 39, 291–300): no flow below the yield stress τ_y,
    /// τ = τ_y + K γ̇ⁿ above it (drilling mud, food pastes): μ = K γ̇ⁿ⁻¹ + τ_y (1 − e^(−mγ̇)) / γ̇,
    /// regularised.
    HerschelBulkley {
        /// τ_y, Pa.
        yield_stress: f64,
        /// Consistency index K, Pa·sⁿ.
        consistency: f64,
        /// Power-law index n.
        index: f64,
    },
    /// Bingham plastic (Bingham 1922, *Fluidity and Plasticity*): no flow below the yield
    /// stress τ_y, τ = τ_y + μ_p γ̇ above it (fresh concrete, mortar, toothpaste):
    /// μ = μ_p + τ_y (1 − e^(−mγ̇)) / γ̇, regularised (Papanastasiou 1987).
    Bingham {
        /// τ_y, Pa.
        yield_stress: f64,
        /// Plastic viscosity μ_p, Pa·s.
        plastic_viscosity: f64,
    },
    /// Casson (1959, in *Rheology of Disperse Systems*, Pergamon, 84–104): √τ = √τ_y + √(μ_c γ̇)
    /// above the yield stress (blood at low shear, chocolate, printing ink):
    /// μ = (√μ_c + √(τ_y/γ̇) (1 − e^(−√(mγ̇))))², regularised like Papanastasiou's Bingham law.
    Casson {
        /// τ_y, Pa.
        yield_stress: f64,
        /// Casson viscosity μ_c, Pa·s.
        plastic_viscosity: f64,
    },
}

/// (1 − e^(−m γ̇)) / γ̇, which is m at rest.
fn yield_term(m: f64, g: f64) -> f64 {
    if g > 0.0 {
        -(-m * g).exp_m1() / g
    } else {
        m
    }
}

impl ViscosityLaw {
    /// Every law, by id, in the order a picker shows them.
    pub const IDS: [&'static str; 7] = ["power_law", "carreau", "carreau_yasuda", "cross", "herschel_bulkley", "bingham", "casson"];

    /// The law's id, as the case file and the commands write it.
    pub fn id(&self) -> &'static str {
        match self {
            ViscosityLaw::PowerLaw { .. } => "power_law",
            ViscosityLaw::Carreau { .. } => "carreau",
            ViscosityLaw::CarreauYasuda { .. } => "carreau_yasuda",
            ViscosityLaw::Cross { .. } => "cross",
            ViscosityLaw::HerschelBulkley { .. } => "herschel_bulkley",
            ViscosityLaw::Bingham { .. } => "bingham",
            ViscosityLaw::Casson { .. } => "casson",
        }
    }

    /// Plain name.
    pub fn label(&self) -> &'static str {
        label_of(self.id()).unwrap_or("Non-Newtonian")
    }

    /// The viscosity (Pa·s) at shear rate `g` (1/s), with the yield term of a yield-stress law
    /// regularised with exponent `m` (s). Not bounded: see [`NonNewtonian::viscosity`].
    pub fn viscosity(&self, g: f64, m: f64) -> f64 {
        let g = g.max(0.0);
        match *self {
            ViscosityLaw::PowerLaw { consistency, index } => consistency * g.powf(index - 1.0),
            ViscosityLaw::Carreau { zero_shear, infinite_shear, time_constant, index } => {
                infinite_shear + (zero_shear - infinite_shear) * (1.0 + (time_constant * g).powi(2)).powf(0.5 * (index - 1.0))
            }
            ViscosityLaw::CarreauYasuda { zero_shear, infinite_shear, time_constant, index, a } => {
                infinite_shear + (zero_shear - infinite_shear) * (1.0 + (time_constant * g).powf(a)).powf((index - 1.0) / a)
            }
            ViscosityLaw::Cross { zero_shear, infinite_shear, time_constant, exponent } => {
                infinite_shear + (zero_shear - infinite_shear) / (1.0 + (time_constant * g).powf(exponent))
            }
            ViscosityLaw::HerschelBulkley { yield_stress, consistency, index } => consistency * g.powf(index - 1.0) + yield_stress * yield_term(m, g),
            ViscosityLaw::Bingham { yield_stress, plastic_viscosity } => plastic_viscosity + yield_stress * yield_term(m, g),
            ViscosityLaw::Casson { yield_stress, plastic_viscosity } => {
                let y = if g > 0.0 { (yield_stress / g).sqrt() * -(-(m * g).sqrt()).exp_m1() } else { (yield_stress * m).sqrt() };
                (plastic_viscosity.sqrt() + y).powi(2)
            }
        }
    }

    /// The yield stress τ_y (Pa) of a yield-stress law.
    pub fn yield_stress(&self) -> Option<f64> {
        match *self {
            ViscosityLaw::HerschelBulkley { yield_stress, .. } | ViscosityLaw::Bingham { yield_stress, .. } | ViscosityLaw::Casson { yield_stress, .. } => Some(yield_stress),
            _ => None,
        }
    }

    /// The shear rate γ̇_y (1/s) at which the viscous stress equals the yield stress: K γ̇ⁿ = τ_y
    /// (Herschel–Bulkley), μ_p γ̇ = τ_y (Bingham), μ_c γ̇ = τ_y (Casson). None without a yield
    /// stress.
    pub fn yield_shear_rate(&self) -> Option<f64> {
        let g = match *self {
            ViscosityLaw::HerschelBulkley { yield_stress, consistency, index } => (yield_stress / consistency).powf(1.0 / index),
            ViscosityLaw::Bingham { yield_stress, plastic_viscosity } | ViscosityLaw::Casson { yield_stress, plastic_viscosity } => yield_stress / plastic_viscosity,
            _ => return None,
        };
        (g.is_finite() && g > 0.0).then_some(g)
    }

    /// The parameters as (key, label, value, unit), for a property panel. The keys are the
    /// case file's.
    pub fn parameters(&self) -> Vec<(&'static str, &'static str, f64, &'static str)> {
        match *self {
            ViscosityLaw::PowerLaw { consistency, index } => vec![("consistency", "Consistency K", consistency, "Pa·sⁿ"), ("index", "Power-law index n", index, "")],
            ViscosityLaw::Carreau { zero_shear, infinite_shear, time_constant, index } => vec![
                ("zero_shear", "Zero-shear viscosity μ₀", zero_shear, "Pa·s"),
                ("infinite_shear", "Infinite-shear viscosity μ∞", infinite_shear, "Pa·s"),
                ("time_constant", "Time constant λ", time_constant, "s"),
                ("index", "Power-law index n", index, ""),
            ],
            ViscosityLaw::CarreauYasuda { zero_shear, infinite_shear, time_constant, index, a } => vec![
                ("zero_shear", "Zero-shear viscosity μ₀", zero_shear, "Pa·s"),
                ("infinite_shear", "Infinite-shear viscosity μ∞", infinite_shear, "Pa·s"),
                ("time_constant", "Time constant λ", time_constant, "s"),
                ("index", "Power-law index n", index, ""),
                ("a", "Transition parameter a", a, ""),
            ],
            ViscosityLaw::Cross { zero_shear, infinite_shear, time_constant, exponent } => vec![
                ("zero_shear", "Zero-shear viscosity μ₀", zero_shear, "Pa·s"),
                ("infinite_shear", "Infinite-shear viscosity μ∞", infinite_shear, "Pa·s"),
                ("time_constant", "Time constant λ", time_constant, "s"),
                ("exponent", "Cross exponent m", exponent, ""),
            ],
            ViscosityLaw::HerschelBulkley { yield_stress, consistency, index } => {
                vec![("yield_stress", "Yield stress τ_y", yield_stress, "Pa"), ("consistency", "Consistency K", consistency, "Pa·sⁿ"), ("index", "Power-law index n", index, "")]
            }
            ViscosityLaw::Bingham { yield_stress, plastic_viscosity } => {
                vec![("yield_stress", "Yield stress τ_y", yield_stress, "Pa"), ("plastic_viscosity", "Plastic viscosity μ_p", plastic_viscosity, "Pa·s")]
            }
            ViscosityLaw::Casson { yield_stress, plastic_viscosity } => {
                vec![("yield_stress", "Yield stress τ_y", yield_stress, "Pa"), ("plastic_viscosity", "Casson viscosity μ_c", plastic_viscosity, "Pa·s")]
            }
        }
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        let positive = |x: f64| x.is_finite() && x > 0.0;
        let non_negative = |x: f64| x.is_finite() && x >= 0.0;
        let label = self.label();
        let plateaus = |zero: f64, inf: f64| -> Option<String> {
            if !positive(zero) {
                return Some(format!("{label}: the zero-shear viscosity μ₀ must be above 0 Pa·s"));
            }
            if !non_negative(inf) {
                return Some(format!("{label}: the infinite-shear viscosity μ∞ must be 0 Pa·s or more"));
            }
            None
        };
        match *self {
            ViscosityLaw::PowerLaw { consistency, index } | ViscosityLaw::HerschelBulkley { consistency, index, .. } => {
                if !positive(consistency) {
                    return Some(format!("{label}: the consistency K must be above 0 Pa·sⁿ"));
                }
                if !positive(index) {
                    return Some(format!("{label}: the power-law index n must be above 0 (1 is Newtonian, below 1 shear-thinning)"));
                }
            }
            ViscosityLaw::Carreau { zero_shear, infinite_shear, time_constant, index } => {
                if let Some(p) = plateaus(zero_shear, infinite_shear) {
                    return Some(p);
                }
                if !positive(time_constant) || !non_negative(index) {
                    return Some(format!("{label}: the time constant λ must be above 0 s and the power-law index n 0 or more"));
                }
            }
            ViscosityLaw::CarreauYasuda { zero_shear, infinite_shear, time_constant, index, a } => {
                if let Some(p) = plateaus(zero_shear, infinite_shear) {
                    return Some(p);
                }
                if !positive(time_constant) || !non_negative(index) || !positive(a) {
                    return Some(format!("{label}: the time constant λ and the parameter a must be above 0, the power-law index n 0 or more"));
                }
            }
            ViscosityLaw::Cross { zero_shear, infinite_shear, time_constant, exponent } => {
                if let Some(p) = plateaus(zero_shear, infinite_shear) {
                    return Some(p);
                }
                if !positive(time_constant) || !positive(exponent) {
                    return Some(format!("{label}: the time constant λ and the exponent m must be above 0"));
                }
            }
            ViscosityLaw::Bingham { plastic_viscosity, .. } | ViscosityLaw::Casson { plastic_viscosity, .. } if !positive(plastic_viscosity) => {
                return Some(format!("{label}: the plastic viscosity must be above 0 Pa·s"));
            }
            _ => {}
        }
        if self.yield_stress().is_some_and(|t| !non_negative(t)) {
            return Some(format!("{label}: the yield stress must be 0 Pa or more"));
        }
        None
    }

    /// A law of kind `id` to start from when a user picks it for a material whose viscosity is
    /// `mu` (Pa·s): the same viscosity at a shear rate of 1/s, shear-thinning, and for the
    /// yield-stress laws a yield stress of 10 Pa.
    pub fn starting(id: &str, mu: f64) -> Option<ViscosityLaw> {
        let mu = if mu.is_finite() && mu > 0.0 { mu } else { 1e-3 };
        Some(match id {
            "power_law" => ViscosityLaw::PowerLaw { consistency: mu, index: 0.5 },
            "carreau" => ViscosityLaw::Carreau { zero_shear: 10.0 * mu, infinite_shear: 0.1 * mu, time_constant: 1.0, index: 0.5 },
            "carreau_yasuda" => ViscosityLaw::CarreauYasuda { zero_shear: 10.0 * mu, infinite_shear: 0.1 * mu, time_constant: 1.0, index: 0.5, a: 2.0 },
            "cross" => ViscosityLaw::Cross { zero_shear: 10.0 * mu, infinite_shear: 0.1 * mu, time_constant: 1.0, exponent: 0.5 },
            "herschel_bulkley" => ViscosityLaw::HerschelBulkley { yield_stress: 10.0, consistency: mu, index: 0.5 },
            "bingham" => ViscosityLaw::Bingham { yield_stress: 10.0, plastic_viscosity: mu },
            "casson" => ViscosityLaw::Casson { yield_stress: 10.0, plastic_viscosity: mu },
            _ => return None,
        })
    }

    /// The law as a local power law at shear rate `g`: (K', n') with n' = d ln τ / d ln γ̇ and
    /// τ = K' γ̇ⁿ' there (Metzner & Reed 1955 use these for any time-independent fluid).
    pub fn local_power_law(&self, g: f64, m: f64) -> (f64, f64) {
        let g = g.max(1e-12);
        let tau = |x: f64| self.viscosity(x, m) * x;
        let h = 0.01;
        let n = ((tau(g * (1.0 + h)).ln() - tau(g / (1.0 + h)).ln()) / (2.0 * (1.0 + h).ln())).max(1e-3);
        (tau(g) / g.powf(n), n)
    }
}

/// The plain name of a law by id.
pub fn label_of(id: &str) -> Option<&'static str> {
    Some(match id {
        "newtonian" => "Newtonian (constant)",
        "power_law" => "Power law (Ostwald–de Waele)",
        "carreau" => "Carreau",
        "carreau_yasuda" => "Carreau–Yasuda",
        "cross" => "Cross",
        "herschel_bulkley" => "Herschel–Bulkley",
        "bingham" => "Bingham plastic",
        "casson" => "Casson",
        _ => return None,
    })
}

/// A material's non-Newtonian viscosity: the law, and what keeps a run with it robust.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct NonNewtonian {
    #[serde(flatten)]
    pub law: ViscosityLaw,
    /// Lowest viscosity a run uses, Pa·s (None: automatic, see [`NonNewtonian::bounds`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_viscosity: Option<f64>,
    /// Highest viscosity a run uses, Pa·s (None: automatic).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_viscosity: Option<f64>,
    /// Papanastasiou's regularisation exponent m of a yield-stress law, s (None: automatic,
    /// see [`NonNewtonian::regularisation`]). Larger is closer to the ideal law, with stiffer
    /// plugs and slower convergence.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regularisation: Option<f64>,
    /// Under-relaxation of the viscosity from one iteration to the next, 0–1 (None: automatic,
    /// 0.5). Lower it when a strongly shear-thinning or yield-stress run oscillates.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relaxation: Option<f64>,
}

impl NonNewtonian {
    /// A law with automatic bounds, regularisation and relaxation.
    pub fn new(law: ViscosityLaw) -> NonNewtonian {
        NonNewtonian { law, min_viscosity: None, max_viscosity: None, regularisation: None, relaxation: None }
    }

    /// The regularisation exponent m (s): as set, or automatic, m = 1000 / γ̇_y with γ̇_y the
    /// shear rate at which the viscous stress equals the yield stress
    /// ([`ViscosityLaw::yield_shear_rate`]). Unused (1 s) by laws without a yield stress.
    pub fn regularisation(&self) -> f64 {
        if let Some(m) = self.regularisation.filter(|m| m.is_finite() && *m > 0.0) {
            return m;
        }
        self.law.yield_shear_rate().map_or(1.0, |g| REGULARISATION_FACTOR / g)
    }

    /// The viscosity relaxation factor, as set or automatic (0.5).
    pub fn relaxation(&self) -> f64 {
        self.relaxation.filter(|r| r.is_finite() && *r > 0.0).map_or(AUTO_RELAXATION, |r| r.min(1.0))
    }

    /// The lowest and highest viscosity (Pa·s) a run uses: as set, or automatic, the law's
    /// viscosity at the shear rates [`AUTO_SHEAR_RATES`] and at rest where that is finite (the
    /// zero-shear plateau of the Carreau and Cross laws, a regularised plug).
    pub fn bounds(&self) -> (f64, f64) {
        let m = self.regularisation();
        let mut lo = f64::INFINITY;
        let mut hi = 0.0f64;
        for g in [0.0, AUTO_SHEAR_RATES.0, AUTO_SHEAR_RATES.1] {
            let mu = self.law.viscosity(g, m);
            if mu.is_finite() && mu > 0.0 {
                lo = lo.min(mu);
                hi = hi.max(mu);
            }
        }
        if !(lo.is_finite() && hi > 0.0) {
            (lo, hi) = (1e-6, 1e6);
        }
        let lo = self.min_viscosity.filter(|v| v.is_finite() && *v > 0.0).unwrap_or(lo);
        let hi = self.max_viscosity.filter(|v| v.is_finite() && *v > 0.0).unwrap_or(hi).max(lo);
        (lo, hi)
    }

    /// The viscosity (Pa·s) at shear rate `g` (1/s): the regularised law within the bounds.
    pub fn viscosity(&self, g: f64) -> f64 {
        let (lo, hi) = self.bounds();
        self.viscosity_within(g, self.regularisation(), lo, hi)
    }

    /// [`NonNewtonian::viscosity`] with the regularisation and bounds already worked out (for
    /// a solver that evaluates it in every cell).
    pub fn viscosity_within(&self, g: f64, m: f64, lo: f64, hi: f64) -> f64 {
        let mu = self.law.viscosity(g, m);
        // max/min rather than clamp: a NaN shear rate must not panic here
        if mu.is_nan() {
            hi
        } else {
            mu.max(lo).min(hi)
        }
    }

    /// The viscosity (Pa·s) Metzner & Reed (1955, AIChE J. 1, 434–440) put in the Reynolds number
    /// of flow at mean speed `v` (m/s) through a pipe of diameter `d` (m), from the law as a
    /// local power law (K', n') at the nominal wall shear rate 8V/D:
    /// μ_MR = K' ((3n'+1)/(4n'))^n' (8V/D)^(n'−1), so that Re_MR = ρ V D / μ_MR is the Reynolds
    /// number at which a power-law fluid in a pipe turns turbulent near 2100, like a Newtonian
    /// one. Exact for a power law (n' = n, K' = K).
    pub fn metzner_reed_viscosity(&self, v: f64, d: f64) -> Option<f64> {
        if !(v.is_finite() && v > 0.0 && d.is_finite() && d > 0.0) {
            return None;
        }
        let g = 8.0 * v / d;
        let (k, n) = self.law.local_power_law(g, self.regularisation());
        let mu = k * ((3.0 * n + 1.0) / (4.0 * n)).powf(n) * g.powf(n - 1.0);
        let (lo, hi) = self.bounds();
        (mu.is_finite() && mu > 0.0).then(|| mu.max(lo).min(hi))
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        if let Some(p) = self.law.problem() {
            return Some(p);
        }
        let bad = |v: Option<f64>| v.is_some_and(|v| !(v.is_finite() && v > 0.0));
        if bad(self.min_viscosity) || bad(self.max_viscosity) {
            return Some("the viscosity bounds must be above 0 Pa·s".into());
        }
        if let (Some(lo), Some(hi)) = (self.min_viscosity, self.max_viscosity) {
            if lo >= hi {
                return Some(format!("the lowest viscosity ({lo} Pa·s) must be below the highest ({hi} Pa·s)"));
            }
        }
        if bad(self.regularisation) {
            return Some("the regularisation exponent m must be above 0 s".into());
        }
        if self.relaxation.is_some_and(|r| !(r.is_finite() && r > 0.0 && r <= 1.0)) {
            return Some("the viscosity relaxation must be above 0 and at most 1".into());
        }
        None
    }

    /// Why the bounds are what they are, in plain words.
    pub fn explain_bounds(&self) -> String {
        let (lo, hi) = self.bounds();
        let how = match (self.min_viscosity.is_some(), self.max_viscosity.is_some()) {
            (true, true) => "both set by you".to_string(),
            (a, b) => {
                let which = match (a, b) {
                    (true, false) => "the highest is automatic",
                    (false, true) => "the lowest is automatic",
                    _ => "automatic",
                };
                format!("{which}: the law's viscosity at shear rates of {} and {} 1/s, and at rest where it is finite there", AUTO_SHEAR_RATES.0, AUTO_SHEAR_RATES.1)
            }
        };
        format!("viscosity held between {lo:.4e} and {hi:.4e} Pa·s ({how})")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs().max(1e-300)
    }

    #[test]
    fn each_law_gives_its_viscosity_at_known_shear_rates() {
        let m = 0.0;
        // power law: K γ̇^(n-1)
        let p = ViscosityLaw::PowerLaw { consistency: 2.0, index: 0.5 };
        assert!(close(p.viscosity(1.0, m), 2.0, 1e-14));
        assert!(close(p.viscosity(100.0, m), 0.2, 1e-14));
        assert!(p.viscosity(0.0, m).is_infinite(), "shear-thinning power law is infinite at rest");
        let thick = ViscosityLaw::PowerLaw { consistency: 2.0, index: 1.5 };
        assert!(close(thick.viscosity(4.0, m), 4.0, 1e-14));
        // Carreau, blood (Cho & Kensey 1991): μ₀ at rest, μ∞ + (μ₀−μ∞)(1+λ²)^((n−1)/2) at 1/s
        let c = ViscosityLaw::Carreau { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568 };
        assert!(close(c.viscosity(0.0, m), 0.056, 1e-14));
        let want = 0.00345 + (0.056 - 0.00345) * (1.0f64 + 3.313 * 3.313).powf(0.5 * (0.3568 - 1.0));
        assert!(close(c.viscosity(1.0, m), want, 1e-14));
        assert!(close(c.viscosity(1e9, m), 0.00345, 1e-3));
        // Carreau–Yasuda with a = 2 is Carreau
        let cy = ViscosityLaw::CarreauYasuda { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568, a: 2.0 };
        for g in [0.0, 0.1, 1.0, 10.0, 1000.0] {
            assert!(close(cy.viscosity(g, m), c.viscosity(g, m), 1e-12));
        }
        // Cross: halfway between the plateaus at λγ̇ = 1
        let x = ViscosityLaw::Cross { zero_shear: 11.6, infinite_shear: 2.09e-3, time_constant: 58.7, exponent: 0.675 };
        assert!(close(x.viscosity(1.0 / 58.7, m), 2.09e-3 + 0.5 * (11.6 - 2.09e-3), 1e-12));
        // Bingham: the stress μγ̇ is τ_y + μ_p γ̇ where the material flows, and the plug's
        // viscosity at rest is μ_p + τ_y m
        let b = ViscosityLaw::Bingham { yield_stress: 400.0, plastic_viscosity: 20.0 };
        let mb = 50.0;
        assert!(close(b.viscosity(10.0, mb) * 10.0, 400.0 + 200.0, 1e-12));
        assert!(close(b.viscosity(0.0, mb), 20.0 + 400.0 * 50.0, 1e-14));
        assert!(close(b.viscosity(1e-9, mb), 20.0 + 400.0 * 50.0, 1e-6), "continuous at rest");
        // Herschel–Bulkley: τ = τ_y + K γ̇ⁿ where the material flows
        let hb = ViscosityLaw::HerschelBulkley { yield_stress: 1.963, consistency: 0.09558, index: 0.6287 };
        let g = 50.0;
        assert!(close(hb.viscosity(g, 100.0) * g, 1.963 + 0.09558 * g.powf(0.6287), 1e-12));
        // Casson: √τ = √τ_y + √(μ_c γ̇) where the material flows, finite at rest
        let cs = ViscosityLaw::Casson { yield_stress: 4.0, plastic_viscosity: 0.01 };
        let g = 100.0;
        assert!(close((cs.viscosity(g, 1e4) * g).sqrt(), 2.0 + (0.01f64 * g).sqrt(), 1e-12));
        assert!(close(cs.viscosity(0.0, 1e4), (0.1f64 + 200.0).powi(2), 1e-12));
        assert!(close(cs.viscosity(1e-12, 1e4), (0.1f64 + 200.0).powi(2), 1e-4));
    }

    #[test]
    fn bounds_regularisation_and_checks() {
        // a shear-thinning power law: infinite at rest, so the highest viscosity is the law at
        // 1e-3 1/s and the lowest at 1e5 1/s
        let p = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 1.0, index: 0.5 });
        let (lo, hi) = p.bounds();
        assert!(close(lo, 1e5f64.powf(-0.5), 1e-12) && close(hi, 1e-3f64.powf(-0.5), 1e-12), "{lo} {hi}");
        assert_eq!(p.viscosity(0.0), hi);
        assert_eq!(p.viscosity(f64::NAN), hi, "a NaN shear rate does not panic");
        // shear-thickening: zero at rest, so the lowest is the law at 1e-3 1/s
        let t = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 1.0, index: 1.5 });
        assert!(close(t.bounds().0, 1e-3f64.powf(0.5), 1e-12));
        // Carreau: its own plateau at rest is the highest
        let c = NonNewtonian::new(ViscosityLaw::Carreau { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568 });
        assert!(close(c.bounds().1, 0.056, 1e-14));
        // set bounds win
        let set = NonNewtonian { min_viscosity: Some(0.01), max_viscosity: Some(0.02), ..c };
        assert_eq!(set.bounds(), (0.01, 0.02));
        assert_eq!(set.viscosity(0.0), 0.02);
        // automatic regularisation: m = 1000 / γ̇_y, γ̇_y = τ_y/μ_p
        let b = NonNewtonian::new(ViscosityLaw::Bingham { yield_stress: 400.0, plastic_viscosity: 20.0 });
        assert!(close(b.regularisation(), 1000.0 / 20.0, 1e-14));
        assert!(close(b.bounds().1, 20.0 + 400.0 * 50.0, 1e-14));
        // within 0.01 % of the ideal Bingham stress above γ̇_y / 100
        let g = 0.2;
        assert!(close(b.viscosity(g) * g, 400.0 + 20.0 * g, 1e-4));
        assert_eq!(NonNewtonian { regularisation: Some(10.0), ..b }.regularisation(), 10.0);
        // relaxation
        assert_eq!(b.relaxation(), AUTO_RELAXATION);
        assert_eq!(NonNewtonian { relaxation: Some(0.3), ..b }.relaxation(), 0.3);
        // checks
        assert!(b.problem().is_none() && c.problem().is_none() && p.problem().is_none());
        assert!(NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: -1.0, index: 0.5 }).problem().is_some());
        assert!(NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 1.0, index: 0.0 }).problem().is_some());
        assert!(NonNewtonian::new(ViscosityLaw::Carreau { zero_shear: 0.0, infinite_shear: 0.0, time_constant: 1.0, index: 0.5 }).problem().is_some());
        assert!(NonNewtonian::new(ViscosityLaw::Bingham { yield_stress: -1.0, plastic_viscosity: 1.0 }).problem().is_some());
        assert!(NonNewtonian { min_viscosity: Some(2.0), max_viscosity: Some(1.0), ..b }.problem().is_some());
        assert!(NonNewtonian { relaxation: Some(1.5), ..b }.problem().is_some());
        for id in ViscosityLaw::IDS {
            let l = ViscosityLaw::starting(id, 1e-3).unwrap();
            assert_eq!(l.id(), id);
            assert!(l.problem().is_none(), "{id}");
            assert!(label_of(id).is_some());
            assert!(!l.parameters().is_empty());
        }
    }

    #[test]
    fn metzner_reed_viscosity_of_a_power_law() {
        // power law: K ((3n+1)/4n)^n (8V/D)^(n−1), exactly
        let p = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 0.5, index: 0.6 });
        let (v, d) = (1.2f64, 0.05f64);
        let want = 0.5 * ((3.0 * 0.6 + 1.0) / (4.0 * 0.6f64)).powf(0.6) * (8.0 * v / d).powf(-0.4);
        assert!(close(p.metzner_reed_viscosity(v, d).unwrap(), want, 1e-6));
        // a Newtonian-like law gives its viscosity
        let n = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 0.01, index: 1.0 });
        assert!(close(n.metzner_reed_viscosity(v, d).unwrap(), 0.01, 1e-6));
        assert!(p.metzner_reed_viscosity(0.0, d).is_none());
    }

    #[test]
    fn written_and_read_with_the_law_inline() {
        let b = NonNewtonian { regularisation: Some(20.0), ..NonNewtonian::new(ViscosityLaw::Bingham { yield_stress: 400.0, plastic_viscosity: 20.0 }) };
        let j = serde_json::to_value(b).unwrap();
        assert_eq!(j["law"], "bingham");
        assert_eq!(j["yield_stress"], 400.0);
        assert!(j.get("min_viscosity").is_none(), "automatic values are not written");
        let back: NonNewtonian = serde_json::from_value(j).unwrap();
        assert_eq!(back, b);
        let read: NonNewtonian = serde_json::from_str(r#"{"law": "power_law", "consistency": 0.1, "index": 0.5}"#).unwrap();
        assert_eq!(read, NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 0.1, index: 0.5 }));
    }
}
