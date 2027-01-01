// SPDX-License-Identifier: AGPL-3.0-or-later
//! Numerical uncertainty of a goal from a family of grids (and time steps): REP-06a.
//!
//! The grid part follows the generalised Richardson extrapolation of the Grid Convergence Index
//! (Roache 1998; the procedure of Celik et al., J. Fluids Eng. 130, 2008, for non-constant
//! refinement ratios) with safety factors in the spirit of Eça & Hoekstra (J. Comput. Phys.
//! 262, 2014): 1.25 when the observed order is credible (0.5 ≤ p ≤ 2.1 for a second-order
//! method), 3 otherwise. The time-step part uses two step sizes and the scheme's formal order with
//! the safety factor 3, because two points cannot confirm an order; so do two grids, which give a
//! first idea. The two are combined as √(U_grid² + U_Δt²).
//!
//! Three grids whose differences change sign (oscillatory convergence) cannot confirm an order
//! either, so they too take the formal one with the safety factor 3, as Celik et al. apply one
//! formula whatever the sign. The scatter of all three counts only where the differences do not
//! shrink. It used to count always, and then a coarse first grid decided the estimate whatever the
//! finer two said: 402, 321 and 332 Pa for the pressure drop of a pipe bend gave 37 %, where
//! 402, 321 and 320 Pa give 0.5 %.
//!
//! Every estimate carries the convergence type, the observed order and the rule that was used,
//! so the report states how the number came about. Clean-room: from the papers only.

use crate::model::Light;
use serde::{Deserialize, Serialize};

/// How the solutions approach each other as the grid is refined.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Convergence {
    /// Differences shrink with the same sign: extrapolation is meaningful.
    Monotonic,
    /// Differences change sign: no order can be told, and the scheme's is taken.
    Oscillatory,
    /// Differences grow: the grids are not in the asymptotic range; no estimate.
    Divergent,
    /// The finer grids give the same value (to round-off).
    Converged,
    /// Two grids: how they approach each other cannot be told, and the scheme's order is taken.
    TwoGrids,
}

/// The uncertainty of one goal.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Estimate {
    pub goal: String,
    pub unit: String,
    /// Value on the finest grid (and smallest time step).
    pub value: f64,
    /// Richardson-extrapolated value, when monotonic.
    pub extrapolated: Option<f64>,
    pub convergence: Convergence,
    /// Observed order of grid convergence, when monotonic.
    pub order: Option<f64>,
    pub safety_factor: f64,
    pub u_grid: Option<f64>,
    pub u_dt: Option<f64>,
    /// Combined uncertainty, absolute.
    pub u: Option<f64>,
    /// Combined uncertainty relative to |value|.
    pub u_rel: Option<f64>,
    pub light: Light,
    /// How the estimate was made, in plain words.
    pub rule: String,
}

/// Relative uncertainty below this is green, below `YELLOW` yellow.
pub const GREEN: f64 = 0.05;
pub const YELLOW: f64 = 0.15;

fn light(u_rel: Option<f64>) -> Light {
    match u_rel {
        Some(x) if x <= GREEN => Light::Green,
        Some(x) if x <= YELLOW => Light::Yellow,
        _ => Light::Red,
    }
}

impl Estimate {
    /// The estimate with its share taken of `size` instead of the value: for a temperature how far it
    /// is from the one the flow starts at, since 3 K of 350 K says nothing.
    pub fn relative_to(self, size: f64) -> Estimate {
        let u_rel = self.u.map(|u| u / size.abs().max(1e-300));
        Estimate { u_rel, light: light(u_rel), ..self }
    }

    /// The estimate for a run on coarser cells, which gave `value`: the finest cells have moved it that
    /// far already, and finer ones may move it on by as much as they may move the finest one's.
    pub fn of_a_coarser(self, value: f64) -> Estimate {
        let moved = (value - self.value).abs();
        let rule = match self.u {
            Some(_) => format!("{}, and |f − f₁| for a run on coarser cells than the finest", self.rule),
            None => self.rule,
        };
        Estimate { value, u_grid: self.u_grid.map(|u| u + moved), u: self.u.map(|u| u + moved), rule, ..self }.relative_to(value)
    }
}

/// Observed order p for three grids h1 < h2 < h3 (finest first) with solutions f1, f2, f3,
/// solved by fixed-point iteration for non-constant ratios (Celik et al. 2008).
fn observed_order(h: [f64; 3], f: [f64; 3]) -> Option<f64> {
    let (r21, r32) = (h[1] / h[0], h[2] / h[1]);
    let (e21, e32) = (f[1] - f[0], f[2] - f[1]);
    if e21 == 0.0 || e32 == 0.0 {
        return None;
    }
    let s = (e32 / e21).signum();
    let mut p = (e32 / e21).abs().ln() / r21.ln();
    for _ in 0..100 {
        let q = ((r21.powf(p) - s) / (r32.powf(p) - s)).ln();
        let np = ((e32 / e21).abs().ln() + q).abs() / r21.ln();
        if !np.is_finite() {
            return None;
        }
        if (np - p).abs() < 1e-10 {
            return Some(np);
        }
        p = np;
    }
    p.is_finite().then_some(p)
}

/// Grid uncertainty from three or more grids, or a first idea of it from two. `h` is a
/// representative cell size of each grid (any order), `f` the goal on each. Only the three finest
/// are used for the order.
pub fn grid(h: &[f64], f: &[f64], formal_order: f64) -> (Convergence, Option<f64>, Option<f64>, f64, Option<f64>, String) {
    let mut pairs: Vec<(f64, f64)> = h.iter().copied().zip(f.iter().copied()).filter(|(a, b)| a.is_finite() && b.is_finite() && *a > 0.0).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    if let [fine, coarse] = pairs[..] {
        // (the form is the time step's: two sizes and the formal order)
        let u = time_step([fine.0, coarse.0], [fine.1, coarse.1], formal_order);
        return (
            Convergence::TwoGrids,
            None,
            None,
            3.0,
            u,
            format!("GCI for two grids: U = 3·|f₂ − f₁|/(r^p − 1) with the order p = {formal_order} the scheme should have; a third grid would show the order it has"),
        );
    }
    if pairs.len() < 3 {
        return (Convergence::Divergent, None, None, 3.0, None, "needs two grids, and three to show the order".into());
    }
    let hh = [pairs[0].0, pairs[1].0, pairs[2].0];
    let ff = [pairs[0].1, pairs[1].1, pairs[2].1];
    let (e21, e32) = (ff[1] - ff[0], ff[2] - ff[1]);
    let scale = ff.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-300);
    if e21.abs() <= 1e-12 * scale {
        return (Convergence::Converged, None, Some(ff[0]), 1.25, Some(0.0), "the two finest grids agree to round-off".into());
    }
    let ratio = e21 / e32; // 0 < ratio < 1: monotonic; < 0: oscillatory; ≥ 1: divergent
    let r21 = hh[1] / hh[0];
    if ratio < 0.0 {
        // values that swing less and less end between the last two of them; where they do not swing
        // less, the last two lie the farthest apart
        let (least, name) = if ratio > -1.0 { (e21.abs(), "|f₂ − f₁|") } else { (1.5 * e21.abs(), "3·(max − min)/2") };
        let u = (3.0 * e21.abs() / (r21.powf(formal_order) - 1.0)).max(least);
        let rule = format!("oscillatory: U = 3·|f₂ − f₁|/(r^p − 1) with the order p = {formal_order} the scheme should have, and at least {name}");
        return (Convergence::Oscillatory, None, None, 3.0, Some(u), rule);
    }
    if ratio >= 1.0 {
        return (Convergence::Divergent, None, None, 3.0, None, "differences grow with refinement: the grids are not fine enough for an estimate".into());
    }
    let Some(p) = observed_order(hh, ff) else {
        return (Convergence::Divergent, None, None, 3.0, None, "the observed order could not be computed".into());
    };
    let credible = (0.5..=formal_order + 0.1).contains(&p);
    let (pu, fs) = if credible { (p, 1.25) } else { (p.clamp(0.5, formal_order), 3.0) };
    let err = e21 / (r21.powf(pu) - 1.0);
    let extrap = ff[0] - err;
    let rule = if credible {
        format!("GCI: U = 1.25·|f₂ − f₁|/(r^p − 1) with the observed order p = {:.2}", p)
    } else {
        format!("GCI with safety factor 3: observed order {:.2} is outside 0.5–{:.1}, so p = {:.2} is used", p, formal_order + 0.1, pu)
    };
    (Convergence::Monotonic, Some(p), Some(extrap), fs, Some(fs * err.abs()), rule)
}

/// Time-step uncertainty from two step sizes (dt, dt/2 or any pair), with the scheme's
/// formal order and safety factor 3.
pub fn time_step(dt: [f64; 2], f: [f64; 2], formal_order: f64) -> Option<f64> {
    let (i, j) = if dt[0] < dt[1] { (0, 1) } else { (1, 0) };
    let r = dt[j] / dt[i];
    (r > 1.0 && f.iter().all(|v| v.is_finite())).then(|| 3.0 * (f[j] - f[i]).abs() / (r.powf(formal_order) - 1.0))
}

/// The full estimate of one goal. `grids` are (cell size, value) pairs at the smallest time
/// step; `steps` optionally two (Δt, value) pairs on the finest grid.
pub fn estimate(goal: &str, unit: &str, grids: &[(f64, f64)], steps: Option<[(f64, f64); 2]>, formal_order: f64) -> Estimate {
    let h: Vec<f64> = grids.iter().map(|g| g.0).collect();
    let f: Vec<f64> = grids.iter().map(|g| g.1).collect();
    let (conv, order, extrap, fs, ug, mut rule) = grid(&h, &f, formal_order);
    let value = grids.iter().filter(|g| g.0.is_finite() && g.1.is_finite()).min_by(|a, b| a.0.total_cmp(&b.0)).map_or(f64::NAN, |g| g.1);
    let udt = steps.and_then(|s| time_step([s[0].0, s[1].0], [s[0].1, s[1].1], formal_order));
    if udt.is_some() {
        rule += &format!("; Δt: 3·|f(Δt) − f(Δt/r)|/(r^{formal_order} − 1); combined as √(U_grid² + U_Δt²)");
    }
    let u = ug.map(|g| (g * g + udt.unwrap_or(0.0).powi(2)).sqrt());
    let e = Estimate {
        goal: goal.into(),
        unit: unit.into(),
        value,
        extrapolated: extrap,
        convergence: conv,
        order,
        safety_factor: fs,
        u_grid: ug,
        u_dt: udt,
        u,
        u_rel: None,
        light: Light::Red,
        rule,
    };
    e.relative_to(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// f(h) = 1 + 0.3 h^p on grids h = 1, 1.5, 2.25 (and a non-constant ratio set).
    fn family(p: f64, hs: [f64; 3]) -> Vec<(f64, f64)> {
        hs.iter().map(|&h| (h, 1.0 + 0.3 * h.powf(p))).collect()
    }

    #[test]
    fn recovers_order_and_extrapolates() {
        for hs in [[1.0, 1.5, 2.25], [1.0, 1.3, 2.0]] {
            let e = estimate("Cd", "", &family(2.0, hs), None, 2.0);
            assert_eq!(e.convergence, Convergence::Monotonic);
            assert!((e.order.unwrap() - 2.0).abs() < 1e-6, "{e:?}");
            assert!((e.extrapolated.unwrap() - 1.0).abs() < 1e-9);
            // GCI with 1.25: 1.25 × the true error of the finest grid
            assert!((e.u.unwrap() - 1.25 * 0.3).abs() < 1e-9, "{e:?}");
            assert_eq!(e.safety_factor, 1.25);
        }
    }

    #[test]
    fn low_order_gets_safety_factor_three() {
        let e = estimate("Cd", "", &family(0.3, [1.0, 1.5, 2.25]), None, 2.0);
        assert_eq!(e.safety_factor, 3.0);
        assert!(e.rule.contains("outside"));
    }

    #[test]
    fn oscillatory_divergent_and_converged() {
        let osc = estimate("a", "", &[(1.0, 1.00), (1.5, 1.02), (2.25, 0.99)], None, 2.0);
        assert_eq!(osc.convergence, Convergence::Oscillatory);
        assert!((osc.u.unwrap() - 3.0 * 0.02 / 1.25).abs() < 1e-12, "{osc:?}");
        let div = estimate("a", "", &[(1.0, 1.0), (1.5, 1.1), (2.25, 1.15)], None, 2.0);
        assert_eq!(div.convergence, Convergence::Divergent);
        assert_eq!(div.light, Light::Red);
        let same = estimate("a", "", &[(1.0, 2.0), (1.5, 2.0), (2.25, 2.1)], None, 2.0);
        assert_eq!(same.convergence, Convergence::Converged);
    }

    /// A pipe bend's pressure drop at Draft, Standard and Final: the last two are 3 % apart, and a
    /// Draft far off on the other side does not make them worth less.
    #[test]
    fn a_coarse_first_grid_does_not_decide_what_the_finer_two_say() {
        let of = |last: f64| estimate("Pressure drop", "Pa", &[(3.51, 402.2), (1.724, 320.7), (1.0, last)], None, 2.0);
        let bend = of(331.5);
        assert_eq!((bend.convergence, bend.light), (Convergence::Oscillatory, Light::Green), "{bend:?}");
        assert!((bend.u.unwrap() - 3.0 * 10.8 / (1.724f64.powi(2) - 1.0)).abs() < 1e-9, "{bend:?}");
        // nothing jumps where the last difference changes sign
        let (before, after) = (of(320.6), of(320.8));
        assert_ne!(before.convergence, after.convergence);
        assert!((before.u.unwrap() - after.u.unwrap()).abs() < 1e-9, "{before:?} {after:?}");
        // cells much smaller each time: still no less than the last two are apart, where the end lies
        let wide = estimate("a", "", &[(9.0, 1.2), (3.0, 0.9), (1.0, 1.0)], None, 2.0);
        assert!((wide.u.unwrap() - 0.1).abs() < 1e-12, "{wide:?}");
        // and values that swing more and more are known no closer than half of how far they swing, three times
        let worse = estimate("a", "", &[(4.0, 1.05), (2.0, 1.1), (1.0, 0.9)], None, 2.0);
        assert!((worse.u.unwrap() - 0.3).abs() < 1e-12 && worse.rule.contains("max"), "{worse:?}");
    }

    /// Two grids give three times the difference over r^p − 1, and say that the order is taken.
    #[test]
    fn two_grids_give_a_first_idea() {
        let e = estimate("Cd", "", &[(2.0, 1.12), (1.0, 1.0)], None, 2.0);
        assert_eq!((e.convergence, e.value, e.order, e.extrapolated), (Convergence::TwoGrids, 1.0, None, None));
        assert!((e.u.unwrap() - 0.12).abs() < 1e-12, "r = 2: 3 · 0.12 / 3: {e:?}");
        assert_eq!(e.light, Light::Yellow);
        assert!(e.rule.contains("two grids") && e.rule.contains("p = 2"), "{}", e.rule);
        assert_eq!(estimate("Cd", "", &[(1.0, 1.0)], None, 2.0).u, None);
    }

    /// 3 K of 350 K is little, and of the 20 K the air has made it warmer it is not.
    #[test]
    fn a_temperature_is_judged_by_how_far_it_has_come() {
        let e = estimate("Chip", "K", &[(2.0, 353.0), (1.0, 350.0)], None, 2.0);
        assert_eq!(e.light, Light::Green);
        let e = e.relative_to(350.0 - 330.0);
        assert!((e.u_rel.unwrap() - 0.15).abs() < 1e-9 && e.light != Light::Green, "{e:?}");
    }

    #[test]
    fn time_step_adds_in_quadrature() {
        let g = family(2.0, [1.0, 1.5, 2.25]);
        let e = estimate("a", "", &g, Some([(1e-3, 1.30), (5e-4, 1.31)]), 2.0);
        let udt = 3.0 * 0.01 / 3.0;
        assert!((e.u_dt.unwrap() - udt).abs() < 1e-12);
        assert!((e.u.unwrap() - ((1.25f64 * 0.3).powi(2) + udt * udt).sqrt()).abs() < 1e-12);
    }
}
