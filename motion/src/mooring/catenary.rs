// SPDX-License-Identifier: AGPL-3.0-or-later
//! The quasi-static elastic catenary: the tension at the fairlead of a heavy, elastic line from
//! an anchor to a fairlead, with the part lying on the seabed.
//!
//! The line has unstretched length L, weight per length in water w (its weight less its
//! buoyancy), axial stiffness EA (may be infinite: an inextensible line) and, on the seabed,
//! a friction coefficient C_B. The anchor sits on a flat seabed, the fairlead is x away from it
//! horizontally and z above it. With H the horizontal and V the vertical tension at the
//! fairlead, the line's shape gives x and z (Irvine 1981, *Cable Structures*, ch. 2, the elastic
//! catenary; Faltinsen 1990, *Sea Loads on Ships and Offshore Structures*, ch. 8; the same
//! equations in Jonkman 2007, NREL/TP-500-41958, sec. 4.2).
//!
//! Fully suspended (V ≥ wL, the line lifts off the seabed at the anchor; V_A = V − wL):
//!
//!   x = H/w [asinh(V/H) − asinh(V_A/H)] + H L / EA
//!   z = H/w [√(1 + (V/H)²) − √(1 + (V_A/H)²)] + (V L − w L²/2) / EA
//!
//! Part of it on the seabed (V < wL), the length L_B = L − V/w lying on the seabed:
//!
//!   x = L_B + H/w asinh(V/H) + H L / EA + C_B w/(2 EA) [−L_B² + (L_B − H/(C_B w)) max(L_B − H/(C_B w), 0)]
//!   z = H/w [√(1 + (V/H)²) − 1] + V² / (2 EA w)
//!
//! The two branches meet with continuous values and slopes at V = wL. Given the fairlead's x
//! and z, H and V are found by Newton iterations on these two equations with their exact
//! Jacobian, from the starting guess of Peyrot & Goulois (1979, *Computers & Structures* 10,
//! 805–813) or the last solution, with a backtracking line search that keeps H > 0. If Newton
//! does not converge, a bracketed search (the vertical tension for a given H from the z
//! equation, then H from the x equation, both monotonic) finds the solution, so the solver does
//! not fail on any line that has one. Two shapes are handled before the iterations: a line so
//! slack that some of it lies in a heap on the seabed (H = 0: the fairlead holds the hanging part
//! only), and a fairlead right above the anchor. A line stretched taut past its unstretched
//! length is still an elastic catenary with little sag; only when no catenary fits (an
//! inextensible line shorter than the distance, or numbers no search can bracket) the line is
//! taken as a straight elastic bar ([`Shape::Taut`]) and says so.

/// A line as the catenary sees it. SI units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CatenaryLine {
    /// Unstretched length, m.
    pub length: f64,
    /// Weight per length in water (weight less buoyancy), N/m; above zero.
    pub weight: f64,
    /// Axial stiffness EA, N; `f64::INFINITY` for an inextensible line.
    pub ea: f64,
    /// Friction coefficient of the part on the seabed (0: none).
    pub seabed_friction: f64,
    /// Whether the anchor lies on a seabed the line can rest on (true for an anchored line).
    /// Without it the line is anchored in mid-water and always hangs free.
    pub seabed: bool,
}

/// How the line lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Shape {
    /// Fully suspended: the line pulls the anchor up as well as along.
    Suspended,
    /// Part of the line rests on the seabed, the rest hangs as a catenary.
    Touchdown,
    /// So slack that some of the line lies in a heap on the seabed: no horizontal tension.
    Slack,
    /// Pulled straight: stretched past its unstretched length as a straight elastic bar,
    /// because no catenary fits.
    Taut,
}

impl Shape {
    pub fn label(self) -> &'static str {
        match self {
            Shape::Suspended => "fully suspended",
            Shape::Touchdown => "resting on the seabed",
            Shape::Slack => "slack",
            Shape::Taut => "taut",
        }
    }
}

/// The catenary through a fairlead: tensions at both ends and how the line lies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Catenary {
    /// Horizontal tension at the fairlead, N.
    pub h: f64,
    /// Vertical tension at the fairlead, N (upwards on the line's end, so the line pulls the
    /// fairlead down by it).
    pub v: f64,
    /// Horizontal and vertical tension at the anchor, N.
    pub anchor_h: f64,
    pub anchor_v: f64,
    /// Unstretched length resting on the seabed, m.
    pub laid: f64,
    pub shape: Shape,
    /// Newton iterations taken (0 for the shapes found directly).
    pub iterations: usize,
}

impl Catenary {
    /// Tension at the fairlead, N.
    pub fn tension(&self) -> f64 {
        self.h.hypot(self.v)
    }
    /// Tension at the anchor, N.
    pub fn anchor_tension(&self) -> f64 {
        self.anchor_h.hypot(self.anchor_v)
    }
}

/// Why no catenary was found.
#[derive(Clone, Debug, PartialEq)]
pub enum CatenaryError {
    /// The inputs cannot describe a line (non-positive length or weight, NaN).
    Invalid(String),
    /// An inextensible line that cannot reach: the distance exceeds its length.
    CannotReach { distance: f64, length: f64 },
}

impl std::fmt::Display for CatenaryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            CatenaryError::Invalid(m) => write!(f, "{m}"),
            CatenaryError::CannotReach { distance, length } => write!(
                f,
                "the line cannot reach: the fairlead is {distance:.3} m from the anchor but the line is {length:.3} m long and does not stretch (give it an axial stiffness EA, or lengthen it)"
            ),
        }
    }
}

/// x, z and their Jacobian [[∂x/∂H, ∂x/∂V], [∂z/∂H, ∂z/∂V]] at (H, V), H > 0.
pub fn shape_at(line: &CatenaryLine, h: f64, v: f64) -> (f64, f64, [[f64; 2]; 2]) {
    let (l, w) = (line.length, line.weight);
    let c = 1.0 / line.ea; // compliance; 0 for an inextensible line
    let a = v / h;
    let sa = (1.0 + a * a).sqrt();
    if !line.seabed || v >= w * l {
        // fully suspended
        let va = v - w * l;
        let b = va / h;
        let sb = (1.0 + b * b).sqrt();
        let x = h / w * (a.asinh() - b.asinh()) + h * l * c;
        let z = h / w * (sa - sb) + (v * l - 0.5 * w * l * l) * c;
        let dxdh = (a.asinh() - b.asinh() - a / sa + b / sb) / w + l * c;
        let dxdv = (1.0 / sa - 1.0 / sb) / w;
        let dzdh = (1.0 / sa - 1.0 / sb) / w;
        let dzdv = (a / sa - b / sb) / w + l * c;
        return (x, z, [[dxdh, dxdv], [dzdh, dzdv]]);
    }
    // part of it on the seabed
    let lb = l - v / w;
    let mut x = lb + h / w * a.asinh() + h * l * c;
    let z = h / w * (sa - 1.0) + 0.5 * v * v * c / w;
    let mut dxdh = (a.asinh() - a / sa) / w + l * c;
    let mut dxdv = (1.0 / sa - 1.0) / w;
    let dzdh = (1.0 / sa - 1.0) / w;
    let dzdv = a / sa / w + v * c / w;
    let cb = line.seabed_friction;
    if cb > 0.0 && c > 0.0 {
        // the tension falls by C_B w per metre along the seabed towards the anchor
        let free = h / (cb * w); // length over which friction takes all of H
        if lb <= free {
            x -= 0.5 * cb * w * lb * lb * c;
            dxdv += cb * lb * c;
        } else {
            x += -lb * h * c + 0.5 * h * h * c / (cb * w);
            dxdh += -lb * c + h * c / (cb * w);
            dxdv += h * c / w;
        }
    }
    (x, z, [[dxdh, dxdv], [dzdh, dzdv]])
}

/// The length that hangs straight down from a fairlead `z` above the seabed when nothing pulls
/// it sideways (H = 0), stretched by its own weight: z = s + w s² / (2 EA).
fn hanging_length(line: &CatenaryLine, z: f64) -> f64 {
    let c = 1.0 / line.ea;
    let k = line.weight * c; // w / EA
    if k <= 0.0 {
        return z;
    }
    // positive root of k/2 s² + s − z = 0, in the stable form
    2.0 * z / (1.0 + (1.0 + 2.0 * k * z).sqrt())
}

/// The starting guess of Peyrot & Goulois (1979).
pub fn initial_guess(line: &CatenaryLine, x: f64, z: f64) -> (f64, f64) {
    let (l, w) = (line.length, line.weight);
    let lambda = if x <= 1e-12 * l {
        1.0e6
    } else if (x * x + z * z).sqrt() >= l {
        0.2
    } else {
        (3.0 * ((l * l - z * z) / (x * x) - 1.0)).sqrt()
    };
    let h = (w * x / (2.0 * lambda)).abs().max(1e-6 * w * l);
    let v = 0.5 * w * (z / lambda.tanh() + l);
    (h, v)
}

/// Solve the catenary from an anchor to a fairlead `x` away horizontally and `z` above it
/// (`z` ≥ 0 when the line rests on a seabed). `guess` is the last solution's (H, V), if any:
/// near it Newton converges in a couple of iterations.
pub fn solve(line: &CatenaryLine, x: f64, z: f64, guess: Option<(f64, f64)>) -> Result<Catenary, CatenaryError> {
    let (l, w) = (line.length, line.weight);
    if !(l.is_finite() && l > 0.0) {
        return Err(CatenaryError::Invalid(format!("the line's length must be above zero (it is {l} m)")));
    }
    if !(w.is_finite() && w > 0.0) {
        return Err(CatenaryError::Invalid(format!("the line's weight in water must be above zero (it is {w} N/m): a catenary needs a line that sinks")));
    }
    if !(line.ea > 0.0) || line.ea.is_nan() {
        return Err(CatenaryError::Invalid(format!("the line's axial stiffness EA must be above zero (it is {} N)", line.ea)));
    }
    if !(x.is_finite() && z.is_finite()) {
        return Err(CatenaryError::Invalid("the fairlead's position is not a number".into()));
    }
    let x = x.abs();
    let c = 1.0 / line.ea;
    let dist = x.hypot(z);
    let taut = || -> Result<Catenary, CatenaryError> { straight(line, x, z) };
    // the fairlead at or below the seabed: the line lies on it, pulled tight if it is too short
    if line.seabed && z <= 1e-9 * l {
        let h = if x > l && c > 0.0 { (x / l - 1.0) / c } else { 0.0 };
        if x > l && c == 0.0 {
            return Err(CatenaryError::CannotReach { distance: dist, length: l });
        }
        let shape = if h > 0.0 { Shape::Taut } else { Shape::Slack };
        return Ok(Catenary { h, v: 0.0, anchor_h: h, anchor_v: 0.0, laid: l, shape, iterations: 0 });
    }
    if line.seabed {
        // hanging straight down with the rest on the seabed (and, if x is short, some of it in a
        // heap): no horizontal tension
        let s = hanging_length(line, z);
        if s <= l && x <= (l - s) * (1.0 + 1e-12) {
            return Ok(Catenary { h: 0.0, v: w * s, anchor_h: 0.0, anchor_v: 0.0, laid: l - s, shape: Shape::Slack, iterations: 0 });
        }
    }
    if x <= 1e-9 * l {
        // right above the anchor, the whole line hanging and stretched: a vertical bar
        if c == 0.0 && z > l * (1.0 + 1e-12) {
            return Err(CatenaryError::CannotReach { distance: dist, length: l });
        }
        // z = L + (V_A L + w L²/2)/EA with V = V_A + wL
        let va = if c > 0.0 { (z - l) / (l * c) - 0.5 * w * l } else { 0.0 };
        let va = if line.seabed { va.max(0.0) } else { va };
        return Ok(Catenary { h: 0.0, v: va + w * l, anchor_h: 0.0, anchor_v: va, laid: 0.0, shape: if z > l { Shape::Taut } else { Shape::Suspended }, iterations: 0 });
    }
    if c == 0.0 && dist >= l * (1.0 - 1e-12) {
        return Err(CatenaryError::CannotReach { distance: dist, length: l });
    }
    let start = guess.filter(|(h, v)| h.is_finite() && v.is_finite() && *h > 0.0).unwrap_or_else(|| initial_guess(line, x, z));
    let found = newton(line, x, z, start).or_else(|| bracketed(line, x, z));
    match found {
        Some((h, v, n)) => Ok(finish(line, h, v, n)),
        None => taut(),
    }
}

/// The ends' tensions and the shape at a solution (H, V).
fn finish(line: &CatenaryLine, h: f64, v: f64, iterations: usize) -> Catenary {
    let (l, w) = (line.length, line.weight);
    if !line.seabed || v >= w * l {
        return Catenary { h, v, anchor_h: h, anchor_v: v - w * l, laid: 0.0, shape: Shape::Suspended, iterations };
    }
    let laid = l - v / w;
    // friction on the laid part takes up horizontal tension towards the anchor (Jonkman 2007,
    // sec. 4.2); an inextensible line keeps its shape, but its anchor feels less too
    let anchor_h = if line.seabed_friction > 0.0 { (h - line.seabed_friction * w * laid).max(0.0) } else { h };
    Catenary { h, v, anchor_h, anchor_v: 0.0, laid, shape: Shape::Touchdown, iterations }
}

/// Newton iterations with backtracking; None when they do not converge.
fn newton(line: &CatenaryLine, x: f64, z: f64, start: (f64, f64)) -> Option<(f64, f64, usize)> {
    let l = line.length;
    let tol = 1e-10 * l.max(x.hypot(z));
    let (mut h, mut v) = start;
    if line.seabed {
        v = v.max(1e-9 * line.weight * l);
    }
    let resid = |h: f64, v: f64| {
        let (xx, zz, j) = shape_at(line, h, v);
        (xx - x, zz - z, j)
    };
    let (mut rx, mut rz, mut j) = resid(h, v);
    for it in 1..=100 {
        let norm = rx.hypot(rz);
        if !norm.is_finite() {
            return None;
        }
        if norm <= tol {
            return Some((h, v, it - 1));
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !(det.is_finite() && det.abs() > 0.0) {
            return None;
        }
        let dh = -(j[1][1] * rx - j[0][1] * rz) / det;
        let dv = -(-j[1][0] * rx + j[0][0] * rz) / det;
        // keep H above zero (and V above zero on a seabed): at most 90 % of the way down
        let mut lam = 1.0f64;
        if h + dh <= 0.0 {
            lam = lam.min(0.9 * h / -dh);
        }
        if line.seabed && v + dv <= 0.0 {
            lam = lam.min(0.9 * v / -dv);
        }
        let mut accepted = false;
        for _ in 0..40 {
            let (hn, vn) = (h + lam * dh, v + lam * dv);
            let (nx, nz, nj) = resid(hn, vn);
            let nn = nx.hypot(nz);
            if nn.is_finite() && nn < (1.0 - 1e-4 * lam) * norm {
                (h, v, rx, rz, j) = (hn, vn, nx, nz, nj);
                accepted = true;
                break;
            }
            lam *= 0.5;
        }
        if !accepted {
            // a step too small to make progress: done if already close, else give up
            return (norm <= 1e3 * tol).then_some((h, v, it));
        }
    }
    (rx.hypot(rz) <= 1e3 * tol).then_some((h, v, 100))
}

/// The vertical tension that puts the fairlead at height z for a horizontal tension h (z grows
/// with V at a fixed H), by bisection; None if no V reaches z.
fn v_for_z(line: &CatenaryLine, h: f64, z: f64) -> Option<f64> {
    let (l, w) = (line.length, line.weight);
    let zf = |v: f64| shape_at(line, h, v).1 - z;
    let mut lo = if line.seabed { 0.0 } else { -1e3 * (w * l + h) };
    let mut hi = (w * l).max(h).max(1.0);
    let mut n = 0;
    while zf(hi) < 0.0 {
        hi *= 2.0;
        n += 1;
        if n > 200 {
            return None;
        }
    }
    if !line.seabed {
        let mut k = 0;
        while zf(lo) > 0.0 {
            lo *= 2.0;
            k += 1;
            if k > 200 {
                return None;
            }
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if zf(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
        if hi - lo <= 1e-14 * hi.abs().max(1.0) {
            break;
        }
    }
    Some(0.5 * (lo + hi))
}

/// The slow but sure way: H by bisection (in log scale) on the x equation, with V from the z
/// equation for each H. Then a few Newton steps polish it.
fn bracketed(line: &CatenaryLine, x: f64, z: f64) -> Option<(f64, f64, usize)> {
    let (l, w) = (line.length, line.weight);
    let g = |h: f64| v_for_z(line, h, z).map(|v| (shape_at(line, h, v).0 - x, v));
    let mut lo = 1e-12 * w * l;
    let mut hi = w * l;
    let mut n = 0;
    loop {
        match g(hi) {
            Some((r, _)) if r > 0.0 => break,
            Some(_) => hi *= 4.0,
            None => return None,
        }
        n += 1;
        if n > 100 || !hi.is_finite() {
            return None;
        }
    }
    match g(lo) {
        Some((r, _)) if r < 0.0 => {}
        _ => return None,
    }
    for _ in 0..200 {
        let mid = (lo * hi).sqrt();
        match g(mid) {
            Some((r, _)) if r > 0.0 => hi = mid,
            Some(_) => lo = mid,
            None => return None,
        }
        if hi / lo - 1.0 <= 1e-13 {
            break;
        }
    }
    let h = (lo * hi).sqrt();
    let v = v_for_z(line, h, z)?;
    Some(newton(line, x, z, (h, v)).unwrap_or((h, v, 0)))
}

/// The straight elastic bar: what is left when no catenary fits a line stretched past its
/// length. The tension along the chord is EA times the strain; the fairlead also carries half
/// the line's weight.
fn straight(line: &CatenaryLine, x: f64, z: f64) -> Result<Catenary, CatenaryError> {
    let (l, w) = (line.length, line.weight);
    let d = x.hypot(z);
    if !line.ea.is_finite() {
        return Err(CatenaryError::CannotReach { distance: d, length: l });
    }
    let t = (line.ea * (d / l - 1.0)).max(0.0);
    let (ch, sv) = if d > 0.0 { (x / d, z / d) } else { (0.0, 1.0) };
    let (h, v) = (t * ch, t * sv + 0.5 * w * l);
    Ok(Catenary { h, v, anchor_h: h, anchor_v: t * sv - 0.5 * w * l, laid: 0.0, shape: Shape::Taut, iterations: 0 })
}

/// Points along the line from the anchor (0, 0) to the fairlead (x, z), in the line's vertical
/// plane, at `n` + 1 even steps of unstretched length: for drawing the line and for starting a
/// dynamic line from the catenary.
pub fn profile(line: &CatenaryLine, sol: &Catenary, x: f64, z: f64, n: usize) -> Vec<(f64, f64)> {
    let (l, w) = (line.length, line.weight);
    let c = 1.0 / line.ea;
    let n = n.max(1);
    let h = sol.h;
    match sol.shape {
        Shape::Taut => (0..=n).map(|i| (x * i as f64 / n as f64, z * i as f64 / n as f64)).collect(),
        Shape::Slack if h == 0.0 => {
            // straight along the seabed (the heap at its end), then straight up
            let hang = sol.v / w;
            let flat = (l - hang).min(x.max(0.0));
            (0..=n)
                .map(|i| {
                    let s = l * i as f64 / n as f64;
                    if s <= l - hang {
                        ((s).min(flat), 0.0)
                    } else {
                        let up = s - (l - hang);
                        (x, (up + 0.5 * w * up * up * c).min(z))
                    }
                })
                .collect()
        }
        _ if h <= 0.0 => (0..=n).map(|i| (x, z * i as f64 / n as f64)).collect(),
        Shape::Suspended => {
            let va = sol.anchor_v;
            (0..=n)
                .map(|i| {
                    let s = l * i as f64 / n as f64;
                    let (p, q) = (va / h, (va + w * s) / h);
                    (h / w * (q.asinh() - p.asinh()) + h * s * c, h / w * ((1.0 + q * q).sqrt() - (1.0 + p * p).sqrt()) + (va * s + 0.5 * w * s * s) * c)
                })
                .collect()
        }
        _ => {
            let lb = sol.laid;
            // the seabed part stretches by the (friction-reduced) tension it carries
            let cb = line.seabed_friction;
            let t_at = |s: f64| if cb > 0.0 { (h - cb * w * (lb - s)).max(0.0) } else { h };
            (0..=n)
                .map(|i| {
                    let s = l * i as f64 / n as f64;
                    if s <= lb {
                        // ∫₀ˢ (1 + T/EA) ds by the trapezoid on a fine grid of the linear tension
                        let k = 16;
                        let stretch: f64 = (0..k).map(|j| 0.5 * (t_at(s * j as f64 / k as f64) + t_at(s * (j + 1) as f64 / k as f64)) * s / k as f64).sum();
                        (s + stretch * c, 0.0)
                    } else {
                        let on_bed = {
                            let k = 64;
                            let stretch: f64 = (0..k).map(|j| 0.5 * (t_at(lb * j as f64 / k as f64) + t_at(lb * (j + 1) as f64 / k as f64)) * lb / k as f64).sum();
                            lb + stretch * c
                        };
                        let sp = s - lb;
                        let q = w * sp / h;
                        (on_bed + h / w * q.asinh() + h * sp * c, h / w * ((1.0 + q * q).sqrt() - 1.0) + 0.5 * w * sp * sp * c)
                    }
                })
                .collect()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(ea: f64) -> CatenaryLine {
        CatenaryLine { length: 835.5, weight: 1065.0, ea, seabed_friction: 0.0, seabed: true }
    }

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    /// Forward then back: the shape at (H, V) gives (x, z); solving at (x, z) must give (H, V).
    fn round_trip(line: CatenaryLine, h: f64, v: f64) {
        let (x, z, _) = shape_at(&line, h, v);
        let s = solve(&line, x, z, None).unwrap_or_else(|e| panic!("{e}"));
        assert!(close(s.h, h, 1e-8) && close(s.v, v, 1e-8), "H {} vs {h}, V {} vs {v} ({:?})", s.h, s.v, s.shape);
        // from a warm start it takes a couple of iterations
        let again = solve(&line, x * (1.0 + 1e-4), z, Some((s.h, s.v))).unwrap();
        assert!(again.iterations <= 4, "{} iterations from a warm start", again.iterations);
    }

    #[test]
    fn inverse_of_the_closed_form_in_every_branch() {
        for ea in [f64::INFINITY, 7.536e8, 5e6] {
            let l = chain(ea);
            let wl = l.weight * l.length;
            // on the seabed, little and much of it
            round_trip(l, 0.2 * wl, 0.3 * wl);
            round_trip(l, 2.0 * wl, 0.9 * wl);
            round_trip(l, 1e-3 * wl, 0.05 * wl);
            // fully suspended, the anchor pulled up
            round_trip(l, 0.5 * wl, 1.3 * wl);
            round_trip(l, 5.0 * wl, 3.0 * wl);
        }
        // with seabed friction, both cases of the friction term
        let mut f = chain(7.536e8);
        f.seabed_friction = 1.0;
        let wl = f.weight * f.length;
        round_trip(f, 0.1 * wl, 0.3 * wl); // friction takes all of H before the anchor
        round_trip(f, 2.0 * wl, 0.5 * wl); // H reaches the anchor

        // a line hanging free from a point in mid-water dips below it
        let mid = CatenaryLine { seabed: false, ..chain(7.536e8) };
        round_trip(mid, 0.3 * wl, 0.2 * wl);
    }

    #[test]
    fn inextensible_hanging_chain_matches_the_classical_catenary() {
        // a chain of length L between two points at the same height, span 2d: L = 2a sinh(d/a),
        // H = w a, V = wL/2 at each end (Irvine 1981, ch. 1)
        let (a, d, w) = (40.0f64, 50.0f64, 300.0);
        let len = 2.0 * a * (d / a).sinh();
        let line = CatenaryLine { length: len, weight: w, ea: f64::INFINITY, seabed_friction: 0.0, seabed: false };
        let s = solve(&line, 2.0 * d, 0.0, None).unwrap();
        assert!(close(s.h, w * a, 1e-9) && close(s.v, 0.5 * w * len, 1e-9), "{s:?}");
        assert!(close(s.anchor_v, -0.5 * w * len, 1e-9));
        // the sag at mid-span: a (cosh(d/a) − 1) below the ends
        let p = profile(&line, &s, 2.0 * d, 0.0, 2);
        assert!(close(p[1].0, d, 1e-9) && close(p[1].1, -a * ((d / a).cosh() - 1.0), 1e-9), "{:?}", p[1]);
    }

    #[test]
    fn inextensible_line_on_the_seabed_matches_the_touchdown_formulas() {
        // from the touchdown point, a catenary of parameter a = H/w rising z: hanging length
        // √(z (z + 2a)), horizontal span a acosh(1 + z/a) (Faltinsen 1990, ch. 8)
        let (w, z, len) = (1065.0, 200.0, 835.5);
        for a in [100.0f64, 400.0, 1500.0] {
            let hang = (z * (z + 2.0 * a)).sqrt();
            let x = len - hang + a * (1.0 + z / a).acosh();
            let line = CatenaryLine { length: len, weight: w, ea: f64::INFINITY, seabed_friction: 0.0, seabed: true };
            let s = solve(&line, x, z, None).unwrap();
            assert_eq!(s.shape, Shape::Touchdown);
            assert!(close(s.h, w * a, 1e-9), "a {a}: H {} vs {}", s.h, w * a);
            assert!(close(s.v, w * hang, 1e-9), "a {a}: V {} vs {}", s.v, w * hang);
            assert!(close(s.laid, len - hang, 1e-9), "laid {} vs {}", s.laid, len - hang);
            assert!(close(s.tension(), w * (a + z), 1e-9), "T = w (a + z) at the fairlead");
            // the profile ends at the fairlead
            let p = profile(&line, &s, x, z, 50);
            assert!(close(p[50].0, x, 1e-9) && close(p[50].1, z, 1e-9), "{:?}", p[50]);
        }
    }

    #[test]
    fn elastic_stretch_of_the_laid_part() {
        // with EA the seabed part stretches by H L_B/EA without friction; the solver and the
        // forward equations agree with an independent count of the stretch
        let line = chain(7.536e8);
        let (h, v) = (1.0e6, 3.0e5);
        let (x, z, _) = shape_at(&line, h, v);
        let lb = line.length - v / line.weight;
        let hang = v / line.weight;
        let inext = CatenaryLine { ea: f64::INFINITY, ..line };
        let (x0, z0, _) = shape_at(&inext, h, v);
        assert!(close(x - x0, h * line.length / line.ea, 1e-9), "stretch along x");
        assert!(close(z - z0, 0.5 * line.weight * hang * hang / line.ea, 1e-9), "stretch along z");
        let s = solve(&line, x, z, None).unwrap();
        assert!(close(s.laid, lb, 1e-8));
    }

    #[test]
    fn slack_and_vertical_and_taut_lines() {
        let line = chain(7.536e8);
        let w = line.weight;
        // fairlead 100 m above the anchor and only 50 m away: most of the chain lies in a heap
        let s = solve(&line, 50.0, 100.0, None).unwrap();
        assert_eq!(s.shape, Shape::Slack);
        assert_eq!(s.h, 0.0);
        let hang = hanging_length(&line, 100.0);
        assert!(close(s.v, w * hang, 1e-12) && hang < 100.0 && hang > 99.99, "{hang}");
        // right above the anchor, taut: a vertical bar carrying its weight
        let short = CatenaryLine { length: 100.0, ..line };
        let z = 100.5;
        let s = solve(&short, 0.0, z, None).unwrap();
        let va = (z / 100.0 - 1.0) * line.ea - 0.5 * w * 100.0;
        assert!(close(s.v, va + w * 100.0, 1e-12) && s.h == 0.0 && s.shape == Shape::Taut, "{s:?}");
        // stretched past its length at an angle: still an elastic catenary with little sag, and
        // its tension close to the straight bar's
        let s = solve(&short, 80.0, 60.5, None).unwrap();
        let d = 80f64.hypot(60.5);
        let bar = line.ea * (d / 100.0 - 1.0);
        assert!(s.tension() > 0.9 * bar && s.tension() < 1.1 * bar + w * 100.0, "{} vs {bar}", s.tension());
        // an inextensible line cannot reach
        let stiff = CatenaryLine { ea: f64::INFINITY, ..short };
        assert!(matches!(solve(&stiff, 80.0, 60.5, None), Err(CatenaryError::CannotReach { .. })));
        // on the seabed and too short: pulled along the seabed
        let s = solve(&short, 101.0, 0.0, None).unwrap();
        assert!(close(s.h, line.ea * 0.01, 1e-12) && s.shape == Shape::Taut);
    }

    #[test]
    fn a_hard_start_still_converges() {
        // a wildly wrong warm start (from a very different position) must not stop the solver
        let line = chain(7.536e8);
        let (h, v) = (1.2e6, 4.5e5);
        let (x, z, _) = shape_at(&line, h, v);
        for g in [(1.0, 1.0), (1e12, 1e12), (1e3, 1e9), (1e9, 1e-3)] {
            let s = solve(&line, x, z, Some(g)).unwrap();
            assert!(close(s.h, h, 1e-7) && close(s.v, v, 1e-7), "from {g:?}: {s:?}");
        }
    }

    #[test]
    fn horizontal_tension_grows_with_offset() {
        // the restoring force of a catenary mooring rises with the offset, ever more steeply
        let line = chain(7.536e8);
        let hs: Vec<f64> = (0..8).map(|k| solve(&line, 780.0 + 5.0 * k as f64, 186.0, None).unwrap().h).collect();
        for k in 1..hs.len() {
            assert!(hs[k] > hs[k - 1]);
            if k > 1 {
                assert!(hs[k] - hs[k - 1] > hs[k - 1] - hs[k - 2], "stiffening");
            }
        }
    }

    #[test]
    fn bad_inputs_say_what_is_wrong() {
        let line = CatenaryLine { weight: 0.0, ..chain(1e8) };
        assert!(matches!(solve(&line, 1.0, 1.0, None), Err(CatenaryError::Invalid(m)) if m.contains("sinks")));
        let line = CatenaryLine { length: -1.0, ..chain(1e8) };
        assert!(solve(&line, 1.0, 1.0, None).is_err());
    }
}
