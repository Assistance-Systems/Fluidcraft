//! The cycles: multicolour Gauss–Seidel smoothing, restriction by summation, prolongation by
//! injection of the aggregate's value, V, W and F cycles, the coarsest solve.
//!
//! Every parallel loop here gives each output entry its own sum over a fixed list in a fixed
//! order, so the numbers are the same on any number of threads.

use super::numeric::{cholesky_solve, LevelN, Numeric};
use super::setup::{ColourRows, LevelS, Structure, Transfer, NONE};
use super::{AmgSettings, Cycle, Real};

/// Levels with fewer rows than this are processed on the calling thread.
const PAR_MIN: usize = 1 << 12;
const CHUNK: usize = 1024;
/// Symmetric sweeps (this many forward, then as many backward) when the coarsest level has no
/// factorisation.
const COARSE_SWEEPS: usize = 4;

/// Work vectors of one level below the finest: right-hand side, solution, residual, correction.
pub struct LevelWs<T> {
    b: Vec<T>,
    x: Vec<T>,
    r: Vec<T>,
    e: Vec<T>,
    /// A·(first K-cycle correction), and A·(second)
    v: Vec<T>,
    u: Vec<T>,
}

/// Work vectors of a cycle, kept for the solve.
pub struct Ws<T> {
    lv: Vec<LevelWs<T>>,
    tmp: Vec<T>,
}

impl<T: Real> Ws<T> {
    pub(crate) fn new(s: &Structure) -> Ws<T> {
        let v = |n: usize| vec![T::default(); n];
        Ws {
            lv: s.levels[1..]
                .iter()
                .map(|l| LevelWs { b: v(l.pat.n), x: v(l.pat.n), r: v(l.pat.n), e: v(l.pat.n), v: v(l.pat.n), u: v(l.pat.n) })
                .collect(),
            tmp: Vec::new(),
        }
    }
}

pub(crate) struct Ctx<'a, T> {
    pub s: &'a Structure,
    pub n: &'a Numeric<T>,
    pub st: &'a AmgSettings,
}

/// `b_i − (A x)_i` of row `i`.
#[inline]
fn residual_row<T: Real>(sl: &LevelS, ln: &LevelN<T>, b: &[T], x: &[T], i: usize) -> T {
    let xi = x[i];
    let mut s = T::default();
    let r = sl.pat.start[i]..sl.pat.start[i + 1];
    // zipped slices: one bounds check per row instead of two per entry
    for (&v, &c) in ln.val[r.clone()].iter().zip(&sl.pat.col[r]) {
        s += v * (x[c as usize] - xi);
    }
    b[i] - ln.excess[i] * xi - s
}

fn zero<T: Real>(x: &mut [T]) {
    if x.len() >= PAR_MIN {
        crate::team::chunks_mut(x, CHUNK, |_, c| c.fill(T::default()));
    } else {
        x.fill(T::default());
    }
}

/// One Gauss–Seidel sweep through the colours (in order, or in reverse order), reading the
/// rows in colour order ([`ColourRows`]): each row the same sum in the same order as
/// [`residual_row`].
fn sweep<T: Real>(sl: &LevelS, cr: &ColourRows, ln: &LevelN<T>, b: &[T], x: &mut [T], forward: bool, tmp: &mut Vec<T>) {
    let nc = sl.cstart.len() - 1;
    for step in 0..nc {
        let c = if forward { step } else { nc - 1 - step };
        let (k0, k1) = (sl.cstart[c], sl.cstart[c + 1]);
        let rows = &sl.order[k0..k1];
        tmp.resize(rows.len(), T::default());
        {
            let xr: &[T] = x;
            // the new value of the colour's `j`-th row
            let new = |j: usize| {
                let k = k0 + j;
                let i = rows[j] as usize;
                let xi = xr[i];
                let mut s = T::default();
                let e = cr.ptr[k] as usize..cr.ptr[k + 1] as usize;
                for (&v, &col) in ln.cval[e.clone()].iter().zip(&cr.col[e]) {
                    s += v * (xr[col as usize] - xi);
                }
                xi + (b[i] - ln.cexcess[k] * xi - s) * ln.cinvd[k]
            };
            if rows.len() >= PAR_MIN {
                crate::team::chunks_mut(tmp, CHUNK, |q, t| {
                    for (o2, o) in t.iter_mut().enumerate() {
                        *o = new(q * CHUNK + o2);
                    }
                });
            } else {
                for (j, o) in tmp.iter_mut().enumerate() {
                    *o = new(j);
                }
            }
        }
        for (o, &i) in tmp.iter().zip(rows) {
            x[i as usize] = *o;
        }
    }
}

/// r = b − A x.
fn residual<T: Real>(sl: &LevelS, ln: &LevelN<T>, b: &[T], x: &[T], r: &mut [T]) {
    let f = |(c, out): (usize, &mut [T])| {
        for (j, o) in out.iter_mut().enumerate() {
            *o = residual_row(sl, ln, b, x, c * CHUNK + j);
        }
    };
    if r.len() >= PAR_MIN {
        crate::team::chunks_mut(r, CHUNK, |k, c| f((k, c)));
    } else {
        r.chunks_mut(CHUNK).enumerate().for_each(f);
    }
}

/// bc = Pᵀ (b − A x): each aggregate adds up the residuals of its rows.
fn restrict<T: Real>(sl: &LevelS, ln: &LevelN<T>, tr: &Transfer, b: &[T], x: &[T], bc: &mut [T]) {
    let f = |(c, out): (usize, &mut [T])| {
        for (j, o) in out.iter_mut().enumerate() {
            let a = c * CHUNK + j;
            let mut s = T::default();
            for &i in &tr.members[tr.mstart[a]..tr.mstart[a + 1]] {
                s += residual_row(sl, ln, b, x, i as usize);
            }
            *o = s;
        }
    };
    if bc.len() >= PAR_MIN {
        crate::team::chunks_mut(bc, CHUNK, |k, c| f((k, c)));
    } else {
        bc.chunks_mut(CHUNK).enumerate().for_each(f);
    }
}

/// x += P xc.
fn prolong<T: Real>(tr: &Transfer, xc: &[T], x: &mut [T]) {
    let f = |(c, out): (usize, &mut [T])| {
        for (j, o) in out.iter_mut().enumerate() {
            let g = tr.agg[c * CHUNK + j];
            if g != NONE {
                *o += xc[g as usize];
            }
        }
    };
    if x.len() >= PAR_MIN {
        crate::team::chunks_mut(x, CHUNK, |k, c| f((k, c)));
    } else {
        x.chunks_mut(CHUNK).enumerate().for_each(f);
    }
}

fn add<T: Real>(x: &mut [T], e: &[T]) {
    if x.len() >= PAR_MIN {
        crate::team::chunks_mut(x, CHUNK, |k, x| x.iter_mut().zip(&e[k * CHUNK..]).for_each(|(a, b)| *a += *b));
    } else {
        x.iter_mut().zip(e).for_each(|(a, b)| *a += *b);
    }
}

impl<T: Real> Ctx<'_, T> {
    /// z = B r: one cycle from a zero start.
    pub fn apply(&self, ws: &mut Ws<T>, r: &[T], z: &mut [T]) {
        let Ws { lv, tmp } = ws;
        if self.s.levels.len() == 1 {
            self.direct(0, r, z, tmp);
        } else {
            self.cycle(0, self.st.cycle, r, z, lv, tmp);
        }
    }

    /// A cycle on level `l` (not the coarsest): `x` = approximate solution of `A_l x = b`, from
    /// zero. `ws[0]` holds the vectors of level `l + 1`.
    fn cycle(&self, l: usize, kind: Cycle, b: &[T], x: &mut [T], ws: &mut [LevelWs<T>], tmp: &mut Vec<T>) {
        let (sl, ln) = (&self.s.levels[l], &self.n.levels[l]);
        let tr = sl.tr.as_ref().expect("a level below the coarsest");
        zero(x);
        for _ in 0..self.st.pre_sweeps {
            sweep(sl, &self.s.crows[l], ln, b, x, true, tmp);
        }
        let (w, rest) = ws.split_first_mut().expect("work vectors");
        restrict(sl, ln, tr, b, x, &mut w.b);
        self.coarse(l + 1, kind, w, rest, tmp);
        prolong(tr, &w.x, x);
        for _ in 0..self.st.post_sweeps {
            sweep(sl, &self.s.crows[l], ln, b, x, false, tmp);
        }
    }

    /// The coarse problem of level `l`: `w.x` from `w.b`, by one or more cycles of `kind`.
    fn coarse(&self, l: usize, kind: Cycle, w: &mut LevelWs<T>, rest: &mut [LevelWs<T>], tmp: &mut Vec<T>) {
        if l + 1 == self.s.levels.len() {
            self.direct(l, &w.b, &mut w.x, tmp);
            return;
        }
        let (sl, ln) = (&self.s.levels[l], &self.n.levels[l]);
        if self.st.k_cycle {
            self.kcycle(l, kind, w, rest, tmp);
            return;
        }
        match kind {
            Cycle::V => self.cycle(l, Cycle::V, &w.b, &mut w.x, rest, tmp),
            Cycle::W => {
                // two passes: x = B b, then x += B (b − A x); the sum is 2B − BAB, symmetric
                self.cycle(l, Cycle::W, &w.b, &mut w.x, rest, tmp);
                residual(sl, ln, &w.b, &w.x, &mut w.r);
                self.cycle(l, Cycle::W, &w.r, &mut w.e, rest, tmp);
                add(&mut w.x, &w.e);
            }
            Cycle::F => {
                // V, F, V in correction form: (I − VA)(I − FA)(I − VA), symmetric
                self.cycle(l, Cycle::V, &w.b, &mut w.x, rest, tmp);
                residual(sl, ln, &w.b, &w.x, &mut w.r);
                self.cycle(l, Cycle::F, &w.r, &mut w.e, rest, tmp);
                add(&mut w.x, &w.e);
                residual(sl, ln, &w.b, &w.x, &mut w.r);
                self.cycle(l, Cycle::V, &w.r, &mut w.e, rest, tmp);
                add(&mut w.x, &w.e);
            }
        }
    }

    /// The K-cycle on coarse level `l` (Notay's flexible-CG coarse solve): two steps of CG on `A_l x = b`, each
    /// preconditioned by one cycle of `kind` from the level below. Not one fixed operator, so the outer CG must be flexible.
    fn kcycle(&self, l: usize, kind: Cycle, w: &mut LevelWs<T>, rest: &mut [LevelWs<T>], tmp: &mut Vec<T>) {
        let (sl, ln) = (&self.s.levels[l], &self.n.levels[l]);
        // c = B b
        self.cycle(l, kind, &w.b, &mut w.x, rest, tmp);
        matvec(sl, ln, &w.x, &mut w.v);
        let rho1 = dot(&w.x, &w.v);
        let alpha1 = dot(&w.x, &w.b);
        if rho1.is_nan() || rho1 <= 0.0 || !alpha1.is_finite() {
            return;
        }
        let a1 = alpha1 / rho1;
        // r = b − a1 v
        for ((r, b), v) in w.r.iter_mut().zip(&w.b).zip(&w.v) {
            *r = T::from_f64(b.to_f64() - a1 * v.to_f64());
        }
        // the first step is enough when it took the residual down by 4 (Notay's tolerance)
        if dot(&w.r, &w.r) <= 0.0625 * dot(&w.b, &w.b) {
            for x in w.x.iter_mut() {
                *x = T::from_f64(a1 * x.to_f64());
            }
            return;
        }
        self.cycle(l, kind, &w.r, &mut w.e, rest, tmp);
        matvec(sl, ln, &w.e, &mut w.u);
        let gamma = dot(&w.e, &w.v);
        let beta = dot(&w.e, &w.u);
        let alpha2 = dot(&w.e, &w.r);
        let rho2 = beta - gamma * gamma / rho1;
        if rho2.is_nan() || rho2 <= 0.0 || !alpha2.is_finite() {
            for x in w.x.iter_mut() {
                *x = T::from_f64(a1 * x.to_f64());
            }
            return;
        }
        let (ca, cb) = (a1 - gamma * alpha2 / (rho1 * rho2), alpha2 / rho2);
        for (x, t) in w.x.iter_mut().zip(&w.e) {
            *x = T::from_f64(ca * x.to_f64() + cb * t.to_f64());
        }
    }

    /// The coarsest level: a dense Cholesky solve, or symmetric Gauss–Seidel sweeps.
    fn direct(&self, l: usize, b: &[T], x: &mut [T], tmp: &mut Vec<T>) {
        let n = b.len();
        if let Some(chol) = &self.n.chol {
            let mut y: Vec<f64> = b.iter().map(|v| v.to_f64()).collect();
            cholesky_solve(n, chol, &mut y);
            for (o, v) in x.iter_mut().zip(&y) {
                *o = T::from_f64(*v);
            }
        } else {
            let (sl, ln) = (&self.s.levels[l], &self.n.levels[l]);
            zero(x);
            for _ in 0..COARSE_SWEEPS {
                sweep(sl, &self.s.crows[l], ln, b, x, true, tmp);
            }
            for _ in 0..COARSE_SWEEPS {
                sweep(sl, &self.s.crows[l], ln, b, x, false, tmp);
            }
        }
    }
}

/// out = A x.
fn matvec<T: Real>(sl: &LevelS, ln: &LevelN<T>, x: &[T], out: &mut [T]) {
    let f = |(c, o): (usize, &mut [T])| {
        for (j, o) in o.iter_mut().enumerate() {
            let i = c * CHUNK + j;
            let xi = x[i];
            let mut s = T::default();
            let r = sl.pat.start[i]..sl.pat.start[i + 1];
            for (&v, &col) in ln.val[r.clone()].iter().zip(&sl.pat.col[r]) {
                s += v * (x[col as usize] - xi);
            }
            *o = ln.excess[i] * xi + s;
        }
    };
    if out.len() >= PAR_MIN {
        crate::team::chunks_mut(out, CHUNK, |k, c| f((k, c)));
    } else {
        out.chunks_mut(CHUNK).enumerate().for_each(f);
    }
}

/// Σ aᵢ bᵢ in 64 bits, in a fixed order.
fn dot<T: Real>(a: &[T], b: &[T]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x.to_f64() * y.to_f64()).sum()
}
