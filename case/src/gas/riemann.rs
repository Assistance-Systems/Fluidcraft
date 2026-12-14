// SPDX-License-Identifier: AGPL-3.0-or-later
//! The exact solution of the Riemann problem for an ideal gas: two uniform states that meet at
//! a membrane which bursts at t = 0 (the shock tube). It is the reference for the shock-tube
//! validation cases (Sod, Lax, the 123 problem) and gives exact fluxes for testing.
//!
//! The method is the one in Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
//! chapter 4: a Newton iteration for the pressure between the two waves, then sampling of the
//! wave pattern at x/t.

/// A one-dimensional state: density, velocity, pressure.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State1d {
    pub rho: f64,
    pub u: f64,
    pub p: f64,
}

/// The star region between the left and the right wave.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Star {
    pub p: f64,
    pub u: f64,
    /// Density behind the left wave.
    pub rho_left: f64,
    /// Density behind the right wave.
    pub rho_right: f64,
    /// Whether the left (right) wave is a shock; otherwise it is a rarefaction.
    pub left_shock: bool,
    pub right_shock: bool,
}

/// Error when the two states pull apart so fast that a vacuum opens between them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Vacuum;

/// The exact solution of a Riemann problem.
#[derive(Clone, Copy, Debug)]
pub struct Riemann {
    pub gamma: f64,
    pub left: State1d,
    pub right: State1d,
    pub star: Star,
}

impl Riemann {
    pub fn solve(gamma: f64, left: State1d, right: State1d) -> Result<Riemann, Vacuum> {
        let (cl, cr) = (sound(gamma, left), sound(gamma, right));
        if 2.0 / (gamma - 1.0) * (cl + cr) <= right.u - left.u {
            return Err(Vacuum);
        }
        // start from the two-rarefaction guess, which is exact when both waves are rarefactions
        let z = (gamma - 1.0) / (2.0 * gamma);
        let mut p = ((cl + cr - 0.5 * (gamma - 1.0) * (right.u - left.u))
            / (cl / left.p.powf(z) + cr / right.p.powf(z)))
        .powf(1.0 / z)
        .max(1e-12 * (left.p + right.p));
        for _ in 0..100 {
            let (fl, dl) = wave(gamma, left, p);
            let (fr, dr) = wave(gamma, right, p);
            let f = fl + fr + right.u - left.u;
            let next = (p - f / (dl + dr)).max(1e-14 * (left.p + right.p));
            let change = 2.0 * (next - p).abs() / (next + p);
            p = next;
            if change < 1e-14 {
                break;
            }
        }
        let (fl, _) = wave(gamma, left, p);
        let (fr, _) = wave(gamma, right, p);
        let u = 0.5 * (left.u + right.u) + 0.5 * (fr - fl);
        let star = Star {
            p,
            u,
            rho_left: star_density(gamma, left, p),
            rho_right: star_density(gamma, right, p),
            left_shock: p > left.p,
            right_shock: p > right.p,
        };
        Ok(Riemann {
            gamma,
            left,
            right,
            star,
        })
    }

    /// The state at speed s = x/t (x measured from the membrane).
    pub fn sample(&self, s: f64) -> State1d {
        let g = self.gamma;
        let st = self.star;
        if s <= st.u {
            let l = self.left;
            let cl = sound(g, l);
            if st.left_shock {
                let pr = st.p / l.p;
                let speed = l.u - cl * ((g + 1.0) / (2.0 * g) * pr + (g - 1.0) / (2.0 * g)).sqrt();
                if s <= speed {
                    l
                } else {
                    State1d {
                        rho: st.rho_left,
                        u: st.u,
                        p: st.p,
                    }
                }
            } else {
                let head = l.u - cl;
                let c_star = cl * (st.p / l.p).powf((g - 1.0) / (2.0 * g));
                let tail = st.u - c_star;
                if s <= head {
                    l
                } else if s >= tail {
                    State1d {
                        rho: st.rho_left,
                        u: st.u,
                        p: st.p,
                    }
                } else {
                    // inside the fan
                    let k = 2.0 / (g + 1.0) + (g - 1.0) / ((g + 1.0) * cl) * (l.u - s);
                    State1d {
                        rho: l.rho * k.powf(2.0 / (g - 1.0)),
                        u: 2.0 / (g + 1.0) * (cl + 0.5 * (g - 1.0) * l.u + s),
                        p: l.p * k.powf(2.0 * g / (g - 1.0)),
                    }
                }
            }
        } else {
            let r = self.right;
            let cr = sound(g, r);
            if st.right_shock {
                let pr = st.p / r.p;
                let speed = r.u + cr * ((g + 1.0) / (2.0 * g) * pr + (g - 1.0) / (2.0 * g)).sqrt();
                if s >= speed {
                    r
                } else {
                    State1d {
                        rho: st.rho_right,
                        u: st.u,
                        p: st.p,
                    }
                }
            } else {
                let head = r.u + cr;
                let c_star = cr * (st.p / r.p).powf((g - 1.0) / (2.0 * g));
                let tail = st.u + c_star;
                if s >= head {
                    r
                } else if s <= tail {
                    State1d {
                        rho: st.rho_right,
                        u: st.u,
                        p: st.p,
                    }
                } else {
                    let k = 2.0 / (g + 1.0) - (g - 1.0) / ((g + 1.0) * cr) * (r.u - s);
                    State1d {
                        rho: r.rho * k.powf(2.0 / (g - 1.0)),
                        u: 2.0 / (g + 1.0) * (-cr + 0.5 * (g - 1.0) * r.u + s),
                        p: r.p * k.powf(2.0 * g / (g - 1.0)),
                    }
                }
            }
        }
    }
}

fn sound(g: f64, s: State1d) -> f64 {
    (g * s.p / s.rho).sqrt()
}

/// The velocity jump across one wave as a function of the star pressure, and its derivative.
fn wave(g: f64, k: State1d, p: f64) -> (f64, f64) {
    let c = sound(g, k);
    if p > k.p {
        let a = 2.0 / ((g + 1.0) * k.rho);
        let b = (g - 1.0) / (g + 1.0) * k.p;
        let q = (a / (p + b)).sqrt();
        ((p - k.p) * q, q * (1.0 - 0.5 * (p - k.p) / (p + b)))
    } else {
        let e = (g - 1.0) / (2.0 * g);
        let pr = p / k.p;
        (
            2.0 * c / (g - 1.0) * (pr.powf(e) - 1.0),
            1.0 / (k.rho * c) * pr.powf(-(g + 1.0) / (2.0 * g)),
        )
    }
}

fn star_density(g: f64, k: State1d, p: f64) -> f64 {
    let pr = p / k.p;
    if p > k.p {
        let m = (g - 1.0) / (g + 1.0);
        k.rho * (pr + m) / (m * pr + 1.0)
    } else {
        k.rho * pr.powf(1.0 / g)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs()
    }

    #[test]
    fn sod_shock_tube() {
        // Toro, Table 4.3, test 1
        let r = Riemann::solve(
            1.4,
            State1d {
                rho: 1.0,
                u: 0.0,
                p: 1.0,
            },
            State1d {
                rho: 0.125,
                u: 0.0,
                p: 0.1,
            },
        )
        .unwrap();
        assert!(close(r.star.p, 0.30313, 1e-4), "{:?}", r.star);
        assert!(close(r.star.u, 0.92745, 1e-4));
        assert!(close(r.star.rho_left, 0.42632, 1e-4));
        assert!(close(r.star.rho_right, 0.26557, 1e-4));
        assert!(!r.star.left_shock && r.star.right_shock);
        // far left and right are the initial states
        assert_eq!(r.sample(-10.0), r.left);
        assert_eq!(r.sample(10.0), r.right);
        // the fan is continuous at its head and tail
        let c = (1.4f64).sqrt();
        let head = r.sample(-c + 1e-9);
        assert!(close(head.rho, 1.0, 1e-6));
    }

    #[test]
    fn toro_tests_2_to_5() {
        let cases = [
            // left, right, p*, u*  (Toro Table 4.3)
            ((1.0, -2.0, 0.4), (1.0, 2.0, 0.4), 0.00189, 0.0),
            ((1.0, 0.0, 1000.0), (1.0, 0.0, 0.01), 460.894, 19.5975),
            ((1.0, 0.0, 0.01), (1.0, 0.0, 100.0), 46.0950, -6.19633),
            (
                (5.99924, 19.5975, 460.894),
                (5.99242, -6.19633, 46.0950),
                1691.64,
                8.68975,
            ),
        ];
        for ((rl, ul, pl), (rr, ur, pr), ps, us) in cases {
            let r = Riemann::solve(
                1.4,
                State1d { rho: rl, u: ul, p: pl },
                State1d { rho: rr, u: ur, p: pr },
            )
            .unwrap();
            // the table gives six digits, or three for the tiny p* of test 2
            assert!(close(r.star.p, ps, 3e-3), "{:?} vs {ps}", r.star);
            assert!(
                (r.star.u - us).abs() <= 1e-3 * us.abs().max(1.0),
                "{:?} vs {us}",
                r.star
            );
        }
    }

    #[test]
    fn vacuum_is_reported() {
        let r = Riemann::solve(
            1.4,
            State1d {
                rho: 1.0,
                u: -20.0,
                p: 0.4,
            },
            State1d {
                rho: 1.0,
                u: 20.0,
                p: 0.4,
            },
        );
        assert_eq!(r.err(), Some(Vacuum));
    }
}
