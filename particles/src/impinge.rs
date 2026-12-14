// SPDX-License-Identifier: AGPL-3.0-or-later
//! Droplets that reach a wall with a liquid film (the wall condition
//! [`fluidcraft_case::particles::ParticleBc::Film`]).
//!
//! Without impingement regimes every droplet joins the film where it hits: its mass, its
//! momentum along the wall and its heat go into the film's cell (deposition).
//!
//! With the regimes of Bai and Gosman (1995, "Development of methodology for spray impingement
//! simulation", SAE Technical Paper 950283; cold walls) the outcome follows from the droplet's
//! Weber number across the wall We = ρ_l v_n² d / σ, its Laplace number La = ρ_l σ d / μ_l² and
//! whether the wall is wet ([`fluidcraft_case::film::regime`]):
//!
//! * wet wall: stick (We < 2), rebound (2 ≤ We < 20), spread (20 ≤ We < 1320 La^−0.183), splash
//!   above; dry wall: adhesion below 2630 La^−0.183, splash above;
//! * stick, spread and adhesion: the droplet joins the film;
//! * rebound: it bounces off with the restitution of Bai and Gosman (after Matsumoto and Saito
//!   1970): e_n = 0.993 − 1.76 θ + 1.56 θ² − 0.49 θ³ across the wall (θ the impact angle from
//!   the wall, rad) and 5/7 along it;
//! * splash: a share r_m of its mass leaves again, r_m = 0.2 + 0.6 ξ on a dry wall and
//!   0.2 + 0.9 ξ on a wet one (ξ uniform in [0, 1]), as N_s = 5 (We/We_c − 1) droplets per
//!   droplet (at least one), of the same size; the rest joins the film.
//!
//! Simplifications (FluidCraft's): the splashed droplets leave with the rebound's velocity
//! (Bai and Gosman's energy balance for their speed and their spread of angles is not modelled),
//! a splash takes no liquid from the film (r_m is at most 1), and walls are taken below the
//! liquid's boiling point (the hot-wall regimes of Bai, Rusche and Gosman 2002 are not
//! modelled).

use crate::physics;
use crate::rng::Rng;
use fluidcraft_case::droplets::Liquid;
use fluidcraft_case::film::{laplace, regime, splash_weber, weber, Impingement, Regime};
use fluidcraft_mesh::geom::{dot, V3};

/// Bai and Gosman (1995): the splashed droplets per droplet, N_s = 5 (We/We_c − 1).
pub const SPLASH_COUNT: f64 = 5.0;

/// What a droplet parcel does at a film wall.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Outcome {
    /// It joins the film, whole (the regime that said so, None without regimes).
    Join(Option<Regime>),
    /// It bounces off with this velocity.
    Rebound(V3),
    /// The share `kept` of its mass leaves again as droplets of diameter `d`, `count` times as
    /// many as before, with velocity `v`; the rest joins the film.
    Splash { kept: f64, d: f64, count: f64, v: V3 },
}

/// Bai and Gosman's (1995) normal restitution at impact angle `theta` from the wall (rad).
pub fn normal_restitution(theta: f64) -> f64 {
    (0.993 - 1.76 * theta + 1.56 * theta * theta - 0.49 * theta * theta * theta).clamp(0.0, 1.0)
}

/// Bai and Gosman's (1995) tangential restitution.
pub const TANGENTIAL_RESTITUTION: f64 = 5.0 / 7.0;

/// The outcome for a droplet of density `rho`, diameter `d` and velocity `v` reaching a wall of
/// unit normal `n` (either side), wet or not, with the impingement settings `model` (None: it
/// joins the film) and the droplet's `liquid` (None: no surface tension known, so it joins the
/// film).
#[allow(clippy::too_many_arguments)]
pub fn outcome(model: Option<&Impingement>, liquid: Option<&Liquid>, rho: f64, d: f64, v: V3, n: V3, wet: bool, rng: &mut Rng) -> Outcome {
    let (Some(_), Some(l)) = (model, liquid) else {
        return Outcome::Join(None);
    };
    let vn = dot(v, n).abs();
    let we = weber(rho, vn, d, l.surface_tension);
    let la = laplace(rho, l.surface_tension, d, l.viscosity);
    let theta = crate::erosion::impact_angle(v, n);
    let bounce = physics::rebound(v, n, normal_restitution(theta), TANGENTIAL_RESTITUTION);
    match regime(we, la, wet) {
        Regime::Rebound => Outcome::Rebound(bounce),
        Regime::Splash => {
            let ratio = if wet { 0.2 + 0.9 * rng.uniform() } else { 0.2 + 0.6 * rng.uniform() };
            let kept = ratio.min(1.0);
            let count = (SPLASH_COUNT * (we / splash_weber(la, wet) - 1.0)).max(1.0);
            Outcome::Splash { kept, d: d * (kept / count).cbrt(), count, v: bounce }
        }
        r => Outcome::Join(Some(r)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regimes_give_outcomes() {
        let water = Liquid::water();
        let model = Impingement::default();
        let n = [0.0, 0.0, 1.0];
        let mut rng = Rng::new(1, 2);
        // without the regimes, or without the droplet's liquid, it joins the film
        assert_eq!(outcome(None, Some(&water), 998.0, 1e-4, [0.0, 0.0, -30.0], n, true, &mut rng), Outcome::Join(None));
        assert_eq!(outcome(Some(&model), None, 998.0, 1e-4, [0.0, 0.0, -30.0], n, true, &mut rng), Outcome::Join(None));
        // 100 µm water droplets: We = 998 v² 1e-4 / 0.0728 = 1.37 v²
        let at = |speed: f64, wet: bool, rng: &mut Rng| outcome(Some(&model), Some(&water), 998.0, 1e-4, [0.5 * speed, 0.0, -speed], n, wet, rng);
        assert_eq!(at(1.0, true, &mut rng), Outcome::Join(Some(Regime::Stick)));
        assert!(matches!(at(3.0, true, &mut rng), Outcome::Rebound(v) if v[2] > 0.0 && v[2] < 3.0 && (v[0] - 1.5 * 5.0 / 7.0).abs() < 1e-12));
        assert_eq!(at(6.0, true, &mut rng), Outcome::Join(Some(Regime::Spread)));
        assert_eq!(at(6.0, false, &mut rng), Outcome::Join(Some(Regime::Adhesion)));
        match at(30.0, true, &mut rng) {
            Outcome::Splash { kept, d, count, v } => {
                assert!((0.2..=1.0).contains(&kept));
                assert!(count >= 1.0);
                // the splashed droplets carry the kept mass
                assert!((count * d.powi(3) / 1e-12 - kept).abs() < 1e-9);
                assert!(v[2] > 0.0);
            }
            o => panic!("{o:?}"),
        }
        // a grazing droplet's speed across the wall is what counts
        assert_eq!(outcome(Some(&model), Some(&water), 998.0, 1e-4, [30.0, 0.0, -0.5], n, true, &mut rng), Outcome::Join(Some(Regime::Stick)));
    }

    #[test]
    fn restitution_falls_with_the_angle() {
        assert!((normal_restitution(0.0) - 0.993).abs() < 1e-12);
        let steep = normal_restitution(std::f64::consts::FRAC_PI_2);
        assert!(steep < normal_restitution(0.3) && steep >= 0.0);
    }
}
