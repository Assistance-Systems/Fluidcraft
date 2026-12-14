// SPDX-License-Identifier: AGPL-3.0-or-later
//! How well the grid resolves the flow: the cell size against the absolute scales of
//! turbulence (Kolmogorov η, Taylor λ, the integral scale) and of the wall (y+, boundary-layer
//! thickness). Each criterion says what it is for, what it requires, what the grid has, and how
//! far off it is, with a traffic light.
//!
//! Without a measured dissipation field the scales are estimated from the inlet speed and the
//! body size (ε ≈ U³/ℓ₀); every estimate is a [`Resolved`] auto value with its formula, so the
//! user sees what the verdict rests on and can override it. When the solver provides local cell
//! size and dissipation, [`field_view`] gives the distribution of Δx/η per grid level and over
//! all cells (the measured counterpart of the estimate).
//!
//! Sources: S. B. Pope, *Turbulent Flows* (2000), ch. 6 (scales; λ/ℓ₀ ≈ √10·Re^-1/2) and ch. 9/13
//! (DNS needs k_max·η ≥ 1.5, i.e. Δx ≲ 2η; LES that resolves 80 % of the turbulent kinetic
//! energy needs the filter well inside the inertial range, commonly ≥ 12 cells per integral
//! scale); H. Choi & P. Moin, Phys. Fluids 24 (2012) (wall-resolved LES spacing in wall units); H. Schlichting, *Boundary-Layer Theory* (flat-plate δ and c_f, laminar Blasius and
//! turbulent 1/7-power law). Clean-room: formulas from these books only.

use crate::html::num;
use crate::model::{source, Input, Light, Resolved, Setting, Source};
use serde::Serialize;

/// What the assessment needs.
#[derive(Clone, Debug, PartialEq)]
pub struct Inputs {
    /// Inlet (free-stream) speed U [m/s].
    pub speed: f64,
    /// Body size L [m] (the reference length).
    pub length: f64,
    /// Kinematic viscosity ν [m²/s].
    pub nu: f64,
    /// Cell size Δx [m] (near the body, for a refined grid).
    pub dx: f64,
    /// Integral length scale ℓ₀ of the turbulence [m]; auto: the body size.
    pub integral: Option<Resolved<f64>>,
    /// Dissipation rate ε [m²/s³]; auto: U³/ℓ₀.
    pub dissipation: Option<Resolved<f64>>,
    /// The solver models the wall (wall functions); false for LBM without a wall model.
    pub wall_model: bool,
}

/// One criterion.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Criterion {
    /// Stable id, e.g. "res.dns".
    pub id: String,
    pub name: String,
    /// What meeting it buys, in plain words.
    pub purpose: String,
    pub required: String,
    pub actual: String,
    /// How far from meeting it: ≤ 1 is met; 3 means the cells are 3× too large.
    pub ratio: f64,
    pub light: Light,
    pub formula: String,
}

/// The scales and the verdict.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Resolution {
    /// The estimated scales with their source (η, λ, ℓ₀, ε, δ, u_τ, first-cell y+).
    pub scales: Vec<Setting>,
    pub criteria: Vec<Criterion>,
    /// One sentence: what this grid can be trusted for.
    pub verdict: String,
    /// Δx/η measured over the cells, per grid level, when the solver provided its fields.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub field: Option<FieldView>,
}

/// Δx/η on one grid level, from the solver's own cell sizes and dissipation rates.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct LevelRow {
    /// 0 = coarsest.
    pub level: u8,
    /// Cell size [m].
    pub dx: f64,
    /// Fluid cells on this level (cells covered by a finer level are counted there).
    pub cells: usize,
    /// Δx/η: 50th, 90th and 99th percentile over the cells with ε > 0.
    pub ratio: [f64; 3],
    /// Share of the cells with Δx/η ≤ 2 (DNS-resolved).
    pub dns_share: f64,
    pub light: Light,
}

/// The measured resolution field: per level and over all cells.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct FieldView {
    pub levels: Vec<LevelRow>,
    /// Over all cells: 50th, 90th, 99th percentile of Δx/η.
    pub overall: [f64; 3],
    pub dns_share: f64,
    pub light: Light,
    /// Plain-words reading of the numbers.
    pub verdict: String,
    /// How the lights are set.
    pub rule: String,
}

/// Δx/η at or below which the dissipation range is resolved (DNS; Pope 2000 §9.1, k_max·η ≥ 1.5).
pub const FIELD_DNS: f64 = 2.0;
/// Δx/η at or below which the peak of the dissipation spectrum (κη ≈ 0.26, wavelength ≈ 24 η;
/// Pope 2000 §6.5) still has two cells per wavelength: most of the dissipation is on the grid.
pub const FIELD_DISSIPATION_PEAK: f64 = 12.0;

fn field_light(p90: f64) -> Light {
    if !p90.is_finite() {
        Light::Grey
    } else if p90 <= FIELD_DNS {
        Light::Green
    } else if p90 <= FIELD_DISSIPATION_PEAK {
        Light::Yellow
    } else {
        Light::Red
    }
}

fn ratios(dx: &[f64], eps: &[f64], nu: f64, keep: impl Fn(usize) -> bool) -> Vec<f64> {
    let mut r: Vec<f64> =
        (0..dx.len().min(eps.len())).filter(|&i| keep(i) && dx[i].is_finite() && eps[i].is_finite() && eps[i] > 0.0).map(|i| dx[i] / (nu.powi(3) / eps[i]).powf(0.25)).collect();
    r.sort_by(f64::total_cmp);
    r
}

fn percentiles(r: &[f64]) -> [f64; 3] {
    let p = |q: f64| r[((r.len() - 1) as f64 * q).round() as usize];
    [p(0.5), p(0.9), p(0.99)]
}

/// The measured resolution, per grid level and over all cells: `dx`, `eps` and `level` are per
/// fluid cell (the finest level that holds it), `nu` the physical viscosity. The light of a level
/// follows the 90th percentile of Δx/η: green ≤ 2 (DNS), yellow ≤ 12 (the dissipation peak is on
/// the grid), red above (the dissipation happens below the grid; the result rests on the
/// subgrid model). None when no cell has ε > 0 (a flow at rest).
pub fn field_view(dx: &[f64], eps: &[f64], level: &[u8], nu: f64, nb: bool) -> Option<FieldView> {
    let all = ratios(dx, eps, nu, |_| true);
    if all.is_empty() {
        return None;
    }
    let share = |r: &[f64]| r.iter().filter(|x| **x <= FIELD_DNS).count() as f64 / r.len().max(1) as f64;
    let mut lv: Vec<u8> = level.to_vec();
    lv.sort();
    lv.dedup();
    let levels: Vec<LevelRow> = lv
        .into_iter()
        .filter_map(|l| {
            let idx = |i: usize| level.get(i) == Some(&l);
            let cells = (0..level.len()).filter(|&i| idx(i)).count();
            let r = ratios(dx, eps, nu, idx);
            let size = (0..level.len()).find(|&i| idx(i)).map_or(f64::NAN, |i| dx[i]);
            (!r.is_empty()).then(|| {
                let p = percentiles(&r);
                LevelRow { level: l, dx: size, cells, ratio: p, dns_share: share(&r), light: field_light(p[1]) }
            })
        })
        .collect();
    let overall = percentiles(&all);
    let light = field_light(overall[1]);
    let pct = |x: f64| format!("{:.0} %", 100.0 * x);
    let verdict = match (light, nb) {
        (Light::Green, false) => format!("Measured: 90 % of the cells have Δx ≤ {} η, so the grid resolves the smallest eddies (DNS-like) nearly everywhere.", num(overall[1])),
        (Light::Green, true) => format!("Målt: 90 % av cellene har Δx ≤ {} η, så gitteret løser opp de minste virvlene (DNS-aktig) nesten overalt.", num(overall[1])),
        (Light::Yellow, false) => format!(
            "Measured: {} of the cells are DNS-resolved; in 90 % Δx ≤ {} η, so most of the dissipation is on the grid but the smallest eddies are not.",
            pct(share(&all)),
            num(overall[1])
        ),
        (Light::Yellow, true) => format!(
            "Målt: {} av cellene er DNS-oppløst; i 90 % er Δx ≤ {} η, så det meste av dissipasjonen ligger på gitteret, men ikke de minste virvlene.",
            pct(share(&all)),
            num(overall[1])
        ),
        (_, false) => format!(
            "Measured: Δx is {} η in the median cell and more than {} η in 10 % of the cells: there the dissipation happens below the grid, and the result rests on the subgrid model (or on numerical damping without one).",
            num(overall[0]),
            num(overall[1])
        ),
        (_, true) => format!(
            "Målt: Δx er {} η i mediancellen og mer enn {} η i 10 % av cellene: der skjer dissipasjonen under gitteret, og resultatet hviler på subgrid-modellen (eller på numerisk demping uten en).",
            num(overall[0]),
            num(overall[1])
        ),
    };
    let rule = if nb {
        "η = (ν³/ε)^¼ i hver celle, ε = 2(ν + ν_t) S:S fra løseren. Lys etter 90-persentilen: grønn ≤ 2 (DNS), gul ≤ 12 (dissipasjonstoppen ved bølgelengde ≈ 24 η har to celler), rød over.".into()
    } else {
        "η = (ν³/ε)^¼ in each cell, ε = 2(ν + ν_t) S:S from the solver. Light from the 90th percentile: green ≤ 2 (DNS), yellow ≤ 12 (the dissipation peak at wavelength ≈ 24 η has two cells), red above.".into()
    };
    Some(FieldView { levels, overall, dns_share: share(&all), light, verdict, rule })
}

fn light(ratio: f64) -> Light {
    if !ratio.is_finite() {
        Light::Grey
    } else if ratio <= 1.0 {
        Light::Green
    } else if ratio <= 2.0 {
        Light::Yellow
    } else {
        Light::Red
    }
}

/// Reynolds number above which the flat-plate boundary layer is taken as turbulent.
pub const RE_TRANSITION: f64 = 5e5;

/// Assess the grid. `nb` picks Norwegian text.
pub fn assess(i: &Inputs, nb: bool) -> Resolution {
    let (u, l, nu, dx) = (i.speed, i.length, i.nu, i.dx);
    let tr = |en: &str, no: &str| if nb { no.to_string() } else { en.to_string() };
    let re = u * l / nu;
    let ell = i.integral.clone().unwrap_or_else(|| {
        Resolved::auto(
            l,
            "res.integral_scale",
            tr("ℓ₀ ≈ L: the largest eddies are about the size of the body", "ℓ₀ ≈ L: de største virvlene er omtrent like store som legemet"),
            vec![Input::new("L", format!("{} m", num(l)))],
        )
    });
    let eps = i.dissipation.clone().unwrap_or_else(|| {
        Resolved::auto(
            u.powi(3) / ell.value,
            "res.dissipation",
            tr("ε ≈ U³/ℓ₀: energy fed in at the large scales is dissipated at the small ones", "ε ≈ U³/ℓ₀: energien som tilføres i de store virvlene, dissiperes i de små"),
            vec![Input::new("U", format!("{} m/s", num(u))), Input::new("ℓ₀", format!("{} m", num(ell.value)))],
        )
    });
    let eta = (nu.powi(3) / eps.value).powf(0.25);
    let re_l = u * ell.value / nu;
    let lambda = 10f64.sqrt() * ell.value / re_l.sqrt();
    let turbulent_bl = re > RE_TRANSITION;
    let (delta, cf) = if turbulent_bl { (0.37 * l / re.powf(0.2), 0.0592 / re.powf(0.2)) } else { (5.0 * l / re.sqrt(), 0.664 / re.sqrt()) };
    let u_tau = u * (cf / 2.0).sqrt();
    let y_plus = 0.5 * dx * u_tau / nu;

    let m = |v: f64| format!("{} m", num(v));
    let sc = |name: &str, value: f64, unit: &str, src: Source| Setting::new(&tr("Scales", "Skalaer"), name, num(value), unit, src);
    let scales = vec![
        sc(&tr("Reynolds number", "Reynoldstall"), re, "", source::auto("flow.reynolds", "Re = U·L/ν", &[("U", num(u)), ("L", num(l)), ("ν", num(nu))])),
        Setting::resolved_num(&tr("Scales", "Skalaer"), &tr("Integral scale ℓ₀", "Integralskala ℓ₀"), &ell, "m"),
        Setting::resolved_num(&tr("Scales", "Skalaer"), &tr("Dissipation rate ε", "Dissipasjonsrate ε"), &eps, "m²/s³"),
        sc(&tr("Kolmogorov scale η", "Kolmogorov-skala η"), eta, "m", source::auto("res.kolmogorov", "η = (ν³/ε)^¼", &[("ν", num(nu)), ("ε", num(eps.value))])),
        sc(&tr("Taylor microscale λ", "Taylor-mikroskala λ"), lambda, "m", source::auto("res.taylor", "λ ≈ √10 · ℓ₀ · Re_ℓ^-½", &[("ℓ₀", num(ell.value)), ("Re_ℓ", num(re_l))])),
        sc(
            &tr("Boundary-layer thickness δ", "Grensesjikttykkelse δ"),
            delta,
            "m",
            source::auto(
                "res.bl_thickness",
                if turbulent_bl {
                    tr("turbulent flat plate: δ ≈ 0.37·L·Re^-⅕", "turbulent flat plate: δ ≈ 0,37·L·Re^-⅕")
                } else {
                    tr("laminar flat plate (Blasius): δ ≈ 5·L/√Re", "laminær flat plate (Blasius): δ ≈ 5·L/√Re")
                },
                &[("L", m(l)), ("Re", num(re))],
            ),
        ),
        sc(
            &tr("Friction velocity u_τ", "Friksjonshastighet u_τ"),
            u_tau,
            "m/s",
            source::auto("res.friction_velocity", tr("u_τ = U·√(c_f/2), flat-plate c_f", "u_τ = U·√(c_f/2), c_f for flat plate"), &[("U", num(u)), ("c_f", num(cf))]),
        ),
        sc(&tr("First-cell y+", "y+ for første celle"), y_plus, "", source::auto("res.y_plus", "y+ = (Δx/2)·u_τ/ν", &[("Δx", m(dx)), ("u_τ", num(u_tau)), ("ν", num(nu))])),
    ];

    let mut criteria = vec![];
    let mut push = |id: &str, name: String, purpose: String, required: String, actual: String, ratio: f64, formula: &str| {
        criteria.push(Criterion { id: id.into(), name, purpose, required, actual, ratio, light: light(ratio), formula: formula.into() });
    };
    push(
        "res.cells_on_body",
        tr("Cells across the body", "Celler over legemet"),
        tr("The shape and the separation points are captured.", "Formen og avløsningspunktene fanges opp."),
        "≥ 64".into(),
        num(l / dx),
        64.0 / (l / dx),
        "L/Δx ≥ 64",
    );
    push(
        "res.les",
        tr("LES: 80 % of the turbulent energy resolved", "LES: 80 % av den turbulente energien oppløst"),
        tr(
            "The large, energy-carrying eddies are computed; only the small ones are modelled. Forces and wake are trustworthy.",
            "De store, energibærende virvlene beregnes; bare de små modelleres. Krefter og kjølvann er til å stole på.",
        ),
        format!("Δx ≤ ℓ₀/12 = {}", m(ell.value / 12.0)),
        m(dx),
        dx / (ell.value / 12.0),
        "Δx ≤ ℓ₀/12 (Pope)",
    );
    push(
        "res.taylor",
        tr("Taylor microscale", "Taylor-mikroskala"),
        tr(
            "The grid reaches the scales where dissipation starts; little is left to the subgrid model.",
            "Gitteret når skalaene der dissipasjonen starter; lite overlates til feltmodellen.",
        ),
        format!("Δx ≤ λ = {}", m(lambda)),
        m(dx),
        dx / lambda,
        "Δx ≤ λ",
    );
    push(
        "res.dns",
        tr("DNS: Kolmogorov scale", "DNS: Kolmogorov-skala"),
        tr("Every eddy down to the smallest is computed; no turbulence model at all.", "Alle virvler ned til de minste beregnes; ingen turbulensmodell i det hele tatt."),
        format!("Δx ≤ 2η = {}", m(2.0 * eta)),
        format!("{} = {} η", m(dx), num(dx / eta)),
        dx / (2.0 * eta),
        "k_max·η ≥ 1.5 ⇔ Δx ≲ 2η (Pope)",
    );
    if i.wall_model {
        let r = if y_plus < 30.0 { 30.0 / y_plus } else { y_plus / 300.0 };
        push(
            "res.wall",
            tr("Wall: first cell in the log layer", "Vegg: første celle i log-laget"),
            tr("Wall functions work as intended.", "Veggfunksjonene virker som tenkt."),
            "30 ≤ y+ ≤ 300".into(),
            num(y_plus),
            r,
            "30 ≤ y+ ≤ 300",
        );
    } else {
        push(
            "res.wall",
            tr("Wall fully resolved (DNS level)", "Veggen fullt oppløst (DNS-nivå)"),
            tr(
                "The viscous sublayer itself is resolved: the strictest wall requirement, needed for DNS.",
                "Selve det viskøse undersjiktet er oppløst: det strengeste veggkravet, som DNS trenger.",
            ),
            "y+ ≤ 1".into(),
            num(y_plus),
            y_plus,
            "y+ = (Δx/2)·u_τ/ν ≤ 1",
        );
    }
    let dplus = dx * u_tau / nu;
    push(
        "res.wall_les",
        tr("LES at the wall (wall-resolved)", "LES ved veggen (vegg-oppløst)"),
        tr(
            "The streaks and small eddies near the wall are computed, so separation and friction come out right without a wall model.",
            "Stripene og de små virvlene ved veggen beregnes, så avløsning og friksjon blir riktige uten veggmodell.",
        ),
        "Δx⁺ ≤ 20".into(),
        num(dplus),
        dplus / 20.0,
        "Δx⁺ = Δx·u_τ/ν ≤ 20 (Choi & Moin 2012)",
    );
    push(
        "res.boundary_layer",
        tr("Cells across the boundary layer", "Celler over grensesjiktet"),
        tr("The velocity profile at the wall is resolved, not just its edge.", "Hastighetsprofilen ved veggen oppløses, ikke bare kanten av den."),
        "δ/Δx ≥ 10".into(),
        num(delta / dx),
        10.0 / (delta / dx),
        "δ/Δx ≥ 10",
    );

    let ratio = |id: &str| criteria.iter().find(|c| c.id == id).map_or(f64::INFINITY, |c| c.ratio);
    let met = |id: &str| ratio(id) <= 1.0;
    // LES of the wake needs both enough cells per integral scale and enough on the body
    let les_factor = ratio("res.les").max(ratio("res.cells_on_body"));
    let level = if met("res.dns") {
        tr("This grid resolves all turbulent scales (DNS level).", "Dette gitteret oppløser alle turbulente skalaer (DNS-nivå).")
    } else if les_factor <= 1.0 {
        format!(
            "{} {}",
            tr(
                "This grid is LES-adequate for the wake: the energy-carrying eddies are resolved.",
                "Dette gitteret holder for LES i kjølvannet: de energibærende virvlene er oppløst."
            ),
            if nb {
                format!("For DNS må cellene ned med en faktor {}.", num(dx / (2.0 * eta)))
            } else {
                format!("For DNS the cells must shrink by a factor {}.", num(dx / (2.0 * eta)))
            }
        )
    } else {
        if nb {
            format!("Dette gitteret gir de store trekkene, men er for grovt for LES (cellene må ned med en faktor {}). Bruk tallene som trender.", num(les_factor))
        } else {
            format!("This grid gives the large features but is too coarse for LES (cells must shrink by a factor {}). Use the numbers as trends.", num(les_factor))
        }
    };
    let wall = if met("res.wall") || met("res.wall_les") {
        String::new()
    } else if nb {
        format!(" Veggen er underoppløst (y+ = {}), så friksjonsmotstand og avløsning er usikre.", num(y_plus))
    } else {
        format!(" The wall is under-resolved (y+ = {}), so friction drag and separation are uncertain.", num(y_plus))
    };
    let bl = if met("res.boundary_layer") {
        String::new()
    } else if nb {
        format!(" Grensesjiktet har bare {} celler over seg (minst 10 trengs).", num(delta / dx))
    } else {
        format!(" The boundary layer is only {} cells thick (10 or more are needed).", num(delta / dx))
    };
    Resolution { scales, criteria, verdict: level + &wall + &bl, field: None }
}

/// Δx/η over the cells, from local cell sizes and dissipation rates (a solver's fields), as
/// the 50th, 90th and 99th percentile. Cells with ε ≤ 0 or non-finite values are skipped.
pub fn field_ratio(dx: &[f64], eps: &[f64], nu: f64) -> Option<[f64; 3]> {
    let mut r: Vec<f64> = dx.iter().zip(eps).filter(|(d, e)| d.is_finite() && e.is_finite() && **e > 0.0).map(|(d, e)| d / (nu.powi(3) / e).powf(0.25)).collect();
    if r.is_empty() {
        return None;
    }
    r.sort_by(f64::total_cmp);
    let p = |q: f64| r[((r.len() - 1) as f64 * q).round() as usize];
    Some([p(0.5), p(0.9), p(0.99)])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ellipsoid(dx: f64) -> Inputs {
        // a 0.2 m body in air at 10 m/s: Re ≈ 1.3e5
        Inputs { speed: 10.0, length: 0.2, nu: 1.5e-5, dx, integral: None, dissipation: None, wall_model: false }
    }

    #[test]
    fn scales_follow_the_textbook_relations() {
        let r = assess(&ellipsoid(1e-3), false);
        let get = |n: &str| r.scales.iter().find(|s| s.name.starts_with(n)).unwrap().value.value.parse::<f64>().unwrap();
        let re: f64 = 10.0 * 0.2 / 1.5e-5;
        // η = L·Re^-¾ when ε = U³/L
        assert!((get("Kolmogorov") / (0.2 * re.powf(-0.75)) - 1.0).abs() < 1e-3);
        assert!((get("Taylor") / (10f64.sqrt() * 0.2 / re.sqrt()) - 1.0).abs() < 1e-3);
        assert!(get("Kolmogorov") < get("Taylor"));
    }

    #[test]
    fn verdicts_by_grid() {
        let coarse = assess(&ellipsoid(0.2 / 16.0), false);
        assert!(coarse.verdict.contains("too coarse for LES"), "{}", coarse.verdict);
        let les = assess(&ellipsoid(0.2 / 200.0), false);
        assert!(les.verdict.contains("LES-adequate"), "{}", les.verdict);
        let dns = les.criteria.iter().find(|c| c.id == "res.dns").unwrap();
        assert_eq!(dns.light, Light::Red);
        // a laminar case at tiny Re is DNS-resolved on a modest grid
        let lam = assess(&Inputs { speed: 0.01, length: 0.2, nu: 1e-4, dx: 0.2 / 64.0, integral: None, dissipation: None, wall_model: false }, true);
        assert!(lam.verdict.contains("DNS"), "{}", lam.verdict);
    }

    #[test]
    fn overrides_are_used_and_shown_as_user() {
        let mut i = ellipsoid(1e-3);
        i.dissipation = Some(Resolved::user(50.0));
        let r = assess(&i, false);
        let e = r.scales.iter().find(|s| s.name.starts_with("Dissipation")).unwrap();
        assert_eq!(e.value.source, Source::User);
        assert_eq!(e.value.value, "50.00");
    }

    #[test]
    fn field_percentiles() {
        let dx = vec![1e-3; 100];
        let eps: Vec<f64> = (1..=100).map(|k| k as f64).collect();
        let [p50, p90, p99] = field_ratio(&dx, &eps, 1.5e-5).unwrap();
        assert!(p50 < p90 && p90 < p99);
        assert!(field_ratio(&[1.0], &[0.0], 1e-5).is_none());
    }

    #[test]
    fn field_view_per_level() {
        // ν = 1e-6, ε = 1 → η = 1e-4.5 ≈ 3.16e-5 m; level 1 at 1.5η, level 0 at 20η
        let nu = 1e-6;
        let eta = (nu * nu * nu / 1.0f64).powf(0.25);
        let mut dx = vec![20.0 * eta; 100];
        let mut lv = vec![0u8; 100];
        dx.extend(vec![1.5 * eta; 300]);
        lv.extend(vec![1u8; 300]);
        let eps = vec![1.0; dx.len()];
        let f = field_view(&dx, &eps, &lv, nu, false).unwrap();
        assert_eq!(f.levels.len(), 2);
        assert_eq!(f.levels[0].light, Light::Red);
        assert_eq!(f.levels[1].light, Light::Green);
        assert_eq!(f.levels[1].cells, 300);
        assert!((f.levels[1].ratio[0] - 1.5).abs() < 1e-9);
        assert!((f.dns_share - 0.75).abs() < 1e-12);
        // 90th percentile falls in the coarse cells
        assert_eq!(f.light, Light::Red);
        assert!(f.verdict.contains("subgrid"));
        // a flow at rest has no η
        assert!(field_view(&dx, &vec![0.0; dx.len()], &lv, nu, true).is_none());
    }
}
