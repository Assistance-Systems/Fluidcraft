// SPDX-License-Identifier: AGPL-3.0-or-later
//! Soft-sphere contact forces: two touching spheres (or a sphere and a wall) overlap a little,
//! and the overlap and how fast it changes give the force between them (Cundall and Strack
//! 1979, "A discrete numerical model for granular assemblies", Géotechnique 29(1), 47–65).
//!
//! For spheres of radii R₁, R₂, masses m₁, m₂ and materials (E, ν) the contact has the
//! effective radius R* = R₁R₂/(R₁ + R₂) (R* = R₁ on a wall), mass m* = m₁m₂/(m₁ + m₂) (m* = m₁
//! on a wall), Young's modulus 1/E* = (1 − ν₁²)/E₁ + (1 − ν₂²)/E₂ and shear modulus
//! 1/G* = (2 − ν₁)/G₁ + (2 − ν₂)/G₂ (Johnson 1985, "Contact Mechanics", Cambridge University
//! Press, §4.2 and §7.2).
//!
//! * Normal (Hertz): f_n = k δ^{3/2} + η_n δ̇ with k = (4/3) E* √R*, never pulling (f_n ≥ 0).
//!   The dashpot η_n = α √(m* k) δ^{1/4} is that of Tsuji, Tanaka and Ishida (1992), "Lagrangian
//!   numerical simulation of plug flow of cohesionless particles in a horizontal pipe", Powder
//!   Technol. 71, 239–250: with it the coefficient of restitution depends on α alone, not on
//!   the impact speed. α is found here for the material's restitution by solving the contact's
//!   dimensionless equation x'' = −x^{3/2} − α x^{1/4} x' (force kept at or above zero) for the
//!   rebound speed ([`damping_for`]), so a head-on impact gives the restitution exactly, as
//!   Thornton, Cummins and Cleary (2013), "An investigation of the comparative behaviour of
//!   alternative contact force models during inelastic collisions", Powder Technol. 233,
//!   30–46, ask of a damping model.
//! * Tangential (Mindlin's no-slip model): a spring of stiffness k_t = 8 G* √(R* δ) on the
//!   tangential displacement ξ since the contact began, and a dashpot with the normal one's
//!   damping ratio, η_t = α √((2/3) m* k_t), together at most the Coulomb friction μ f_n; when
//!   sliding, the spring is cut back to carry μ f_n (Mindlin 1949, "Compliance of elastic
//!   bodies in contact", J. Appl. Mech. 16, 259–268). ξ is turned with the contact plane.
//! * Rolling resistance (model A of Ai, Chen, Rotter and Ooi 2011, "Assessment of rolling
//!   resistance models in discrete element simulations", Powder Technol. 206, 269–282): a
//!   torque μ_r R* f_n against the relative rolling (the relative spin without its twist about
//!   the normal), cut back so it never reverses the rolling within one step.

use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};

/// The contact properties of a material (particles or a wall).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Material {
    /// Young's modulus, Pa.
    pub young: f64,
    pub poisson: f64,
    /// Coefficient of restitution of a head-on impact.
    pub restitution: f64,
    /// Coefficient of sliding friction.
    pub friction: f64,
    /// Coefficient of rolling friction.
    pub rolling: f64,
}

impl Material {
    pub fn shear_modulus(&self) -> f64 {
        self.young / (2.0 * (1.0 + self.poisson))
    }
}

impl From<&fluidcraft_case::dem::DemMaterial> for Material {
    fn from(m: &fluidcraft_case::dem::DemMaterial) -> Material {
        Material { young: m.young, poisson: m.poisson, restitution: m.restitution, friction: m.friction, rolling: m.rolling }
    }
}

/// How two materials touch: the effective moduli, the damping and the friction of the pair.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Law {
    /// Effective Young's modulus E*, Pa.
    pub e_star: f64,
    /// Effective shear modulus G*, Pa.
    pub g_star: f64,
    /// Tsuji's damping coefficient α for the pair's restitution.
    pub alpha: f64,
    pub restitution: f64,
    pub friction: f64,
    pub rolling: f64,
}

impl Law {
    /// The law of a particle of material `a` touching material `b` (another particle, or a
    /// wall: then `wall` is true and the wall's restitution and friction coefficients are the
    /// pair's; two particle materials take the mean of theirs).
    pub fn between(a: &Material, b: &Material, wall: bool) -> Law {
        let e_star = 1.0 / ((1.0 - a.poisson * a.poisson) / a.young + (1.0 - b.poisson * b.poisson) / b.young);
        let g_star = 1.0 / ((2.0 - a.poisson) / a.shear_modulus() + (2.0 - b.poisson) / b.shear_modulus());
        let (restitution, friction, rolling) =
            if wall { (b.restitution, b.friction, b.rolling) } else { (0.5 * (a.restitution + b.restitution), 0.5 * (a.friction + b.friction), 0.5 * (a.rolling + b.rolling)) };
        Law { e_star, g_star, alpha: damping_for(restitution), restitution, friction, rolling }
    }

    /// A symmetry plane for a particle of material `a`. There the sphere meets its mirror
    /// image: the two flatten equally, so seen from one side the plane is rigid (E* = E/(1 − ν²),
    /// G* = G/(2 − ν)) and the pair's restitution is the material's own; the image's surface
    /// moves with the sphere's at the contact, so nothing slides or rolls (frictionless).
    pub fn mirror(a: &Material) -> Law {
        let e_star = a.young / (1.0 - a.poisson * a.poisson);
        let g_star = a.shear_modulus() / (2.0 - a.poisson);
        Law { e_star, g_star, alpha: damping_for(a.restitution), restitution: a.restitution, friction: 0.0, rolling: 0.0 }
    }

    /// Hertz's constant k = (4/3) E* √R*: the elastic force is k δ^{3/2}.
    pub fn hertz(&self, r_eff: f64) -> f64 {
        4.0 / 3.0 * self.e_star * r_eff.sqrt()
    }
}

/// The state of one contact the force needs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Touch {
    /// Unit normal from the other body to this particle.
    pub n: V3,
    /// Overlap δ > 0, m.
    pub overlap: f64,
    /// Velocity of this particle's surface at the contact relative to the other body's, m/s.
    pub v_rel: V3,
    /// This particle's spin less the other's, rad/s (the rolling resistance).
    pub w_rel: V3,
    /// Effective radius R* and mass m*.
    pub r_eff: f64,
    pub m_eff: f64,
    /// Effective moment of inertia against relative rolling, 1/(1/I₁ + 1/I₂) (I₁ on a wall).
    pub i_eff: f64,
}

/// The force of one contact on the particle.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Push {
    /// Normal force f_n ≥ 0 along the normal, N.
    pub normal: f64,
    /// Tangential force, N.
    pub tangential: V3,
    /// Rolling-resistance torque on the particle, N m (the other body gets its opposite).
    pub rolling: V3,
    /// The contact slides (the Coulomb limit holds).
    pub sliding: bool,
}

impl Push {
    /// Normal and tangential force together, N.
    pub fn force(&self, n: V3) -> V3 {
        add(scale(n, self.normal), self.tangential)
    }
}

/// The Hertz–Mindlin force of contact `c` under law `law` over a step `dt`, with the contact's
/// tangential spring `spring` (its displacement, m; updated).
pub fn hertz_mindlin(law: &Law, c: &Touch, spring: &mut V3, dt: f64) -> Push {
    let d = c.overlap.max(0.0);
    let k = law.hertz(c.r_eff);
    let sd = d.sqrt();
    // normal: the overlap grows at −v·n
    let vn = dot(c.v_rel, c.n);
    let eta_n = law.alpha * (c.m_eff * k).sqrt() * sd.sqrt();
    let normal = (k * d * sd - eta_n * vn).max(0.0);
    // tangential: the spring turned into the contact plane, keeping its length, then stretched
    let vt = sub(c.v_rel, scale(c.n, vn));
    let len = norm(*spring);
    let mut xi = sub(*spring, scale(c.n, dot(*spring, c.n)));
    let l2 = norm(xi);
    if l2 > 0.0 && len > 0.0 {
        xi = scale(xi, len / l2);
    }
    xi = add(xi, scale(vt, dt));
    let kt = 8.0 * law.g_star * (c.r_eff * d).sqrt();
    let eta_t = law.alpha * (2.0 / 3.0 * c.m_eff * kt).sqrt();
    let mut ft = sub(scale(xi, -kt), scale(vt, eta_t));
    let limit = law.friction * normal;
    let f = norm(ft);
    let mut sliding = false;
    if f > limit {
        sliding = true;
        ft = if f > 0.0 { scale(ft, limit / f) } else { [0.0; 3] };
        // the spring carries the friction force alone
        xi = if kt > 0.0 { scale(ft, -1.0 / kt) } else { [0.0; 3] };
    }
    *spring = xi;
    // rolling resistance against the relative rolling (twist about the normal left out)
    let mut rolling = [0.0; 3];
    if law.rolling > 0.0 && normal > 0.0 {
        let wr = sub(c.w_rel, scale(c.n, dot(c.w_rel, c.n)));
        let w = norm(wr);
        if w > 0.0 {
            let m = (law.rolling * c.r_eff * normal).min(c.i_eff * w / dt.max(1e-300));
            rolling = scale(wr, -m / w);
        }
    }
    Push { normal, tangential: ft, rolling, sliding }
}

/// The rebound speed over the impact speed of the dimensionless damped Hertz contact
/// x'' = −max(0, x^{3/2} + α x^{1/4} x'), x(0) = 0, x'(0) = 1, integrated by fourth-order
/// Runge–Kutta until the overlap x is back at zero.
pub fn restitution_of(alpha: f64) -> f64 {
    let acc = |x: f64, y: f64| {
        let x = x.max(0.0);
        -(x * x.sqrt() + alpha * x.sqrt().sqrt() * y).max(0.0)
    };
    let h = 2e-3;
    let (mut x, mut y) = (0.0f64, 1.0f64);
    // the overlap comes back to zero within a few units of time unless the damping is huge
    for _ in 0..2_000_000 {
        let (k1x, k1y) = (y, acc(x, y));
        let (k2x, k2y) = (y + 0.5 * h * k1y, acc(x + 0.5 * h * k1x, y + 0.5 * h * k1y));
        let (k3x, k3y) = (y + 0.5 * h * k2y, acc(x + 0.5 * h * k2x, y + 0.5 * h * k2y));
        let (k4x, k4y) = (y + h * k3y, acc(x + h * k3x, y + h * k3y));
        let nx = x + h / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
        let ny = y + h / 6.0 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
        if nx <= 0.0 && ny < 0.0 {
            // back at zero overlap within the step: the speed there, by linear interpolation
            let s = x / (x - nx);
            return -(y + s * (ny - y));
        }
        if ny >= 0.0 && nx <= 0.0 {
            // stuck at zero overlap with no speed: no rebound
            return 0.0;
        }
        (x, y) = (nx, ny);
    }
    0.0
}

/// Tsuji's damping coefficient α that gives coefficient of restitution `e` (0.01 to 1):
/// [`restitution_of`] inverted by bisection.
pub fn damping_for(e: f64) -> f64 {
    let e = e.clamp(0.01, 1.0);
    if e >= 1.0 {
        return 0.0;
    }
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    while restitution_of(hi) > e {
        hi *= 2.0;
        if hi > 1e3 {
            return hi;
        }
    }
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        if restitution_of(mid) > e {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-10 * hi {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// 2 ∫₀¹ (1 − s^{5/2})^{-1/2} ds = 2 √π Γ(7/5) / Γ(9/10): the duration of an elastic Hertz
/// impact in units of its largest overlap over the impact speed (Johnson 1985, §11.4).
pub fn hertz_time_factor() -> f64 {
    use fluidcraft_case::particles::gamma;
    2.0 * std::f64::consts::PI.sqrt() * gamma(1.4) / gamma(0.9)
}

/// The largest overlap of an elastic Hertz impact at speed `v`: (15 m* v² / (16 E* √R*))^{2/5}.
pub fn hertz_max_overlap(m_eff: f64, r_eff: f64, e_star: f64, v: f64) -> f64 {
    (15.0 * m_eff * v * v / (16.0 * e_star * r_eff.sqrt())).powf(0.4)
}

/// How long an elastic Hertz impact at speed `v` lasts, s.
pub fn hertz_contact_time(m_eff: f64, r_eff: f64, e_star: f64, v: f64) -> f64 {
    hertz_time_factor() * hertz_max_overlap(m_eff, r_eff, e_star, v) / v
}

/// The largest force of an elastic Hertz impact at speed `v`, N.
pub fn hertz_max_force(m_eff: f64, r_eff: f64, e_star: f64, v: f64) -> f64 {
    4.0 / 3.0 * e_star * r_eff.sqrt() * hertz_max_overlap(m_eff, r_eff, e_star, v).powf(1.5)
}

/// The lever arm from a particle's centre to its contact point: the radius less half the
/// overlap, along −n.
pub fn lever(r: f64, overlap: f64, n: V3) -> V3 {
    scale(n, -(r - 0.5 * overlap))
}

/// The torque of tangential force `ft` at lever arm `arm`.
pub fn torque(arm: V3, ft: V3) -> V3 {
    cross(arm, ft)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn damping_gives_the_restitution() {
        assert_eq!(damping_for(1.0), 0.0);
        assert!((restitution_of(0.0) - 1.0).abs() < 1e-6, "{}", restitution_of(0.0));
        let mut last = 0.0;
        for e in [0.95, 0.9, 0.7, 0.5, 0.3, 0.1] {
            let a = damping_for(e);
            assert!(a > last, "α grows as e falls");
            last = a;
            assert!((restitution_of(a) - e).abs() < 1e-7, "{e}: {}", restitution_of(a));
        }
    }

    #[test]
    fn hertz_factor() {
        // 2 ∫₀¹ (1 − s^{5/2})^{-1/2} ds = 2.9432...
        assert!((hertz_time_factor() - 2.943_25).abs() < 1e-4, "{}", hertz_time_factor());
    }

    #[test]
    fn sliding_contact_carries_the_coulomb_force() {
        let m = Material { young: 1e9, poisson: 0.3, restitution: 0.8, friction: 0.25, rolling: 0.0 };
        let law = Law::between(&m, &m, false);
        let c = Touch { n: [0.0, 0.0, 1.0], overlap: 1e-5, v_rel: [3.0, 0.0, -0.01], w_rel: [0.0; 3], r_eff: 0.005, m_eff: 1e-3, i_eff: 1e-9 };
        let mut s = [0.0; 3];
        let mut p = hertz_mindlin(&law, &c, &mut s, 1e-4);
        for _ in 0..20 {
            p = hertz_mindlin(&law, &c, &mut s, 1e-4);
        }
        assert!(p.sliding);
        assert!((norm(p.tangential) - 0.25 * p.normal).abs() < 1e-12 * p.normal);
        assert!(p.tangential[0] < 0.0, "friction opposes the slip");
        // the spring holds the friction force
        let kt = 8.0 * law.g_star * (c.r_eff * c.overlap).sqrt();
        assert!((norm(s) * kt - 0.25 * p.normal).abs() < 1e-9 * p.normal);
    }
}
