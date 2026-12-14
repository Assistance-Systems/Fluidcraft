//! Velocity sets: D3Q19 (TRT collision) and D3Q27 (cumulant collision).
//!
//! The `Q`, `C`, `W`, `OPP` constants are D3Q19. [`Lat`] describes either set at run time,
//! and the [`Lattice`] trait lets hot loops be compiled once per set with the tables as
//! constants.
//!
//! Populations are stored *shifted* by their lattice weight (`g_i = f_i - w_i`), which keeps
//! single-precision round-off small when the density stays close to 1.

pub const Q: usize = 19;

/// Lattice velocities. Opposite directions are stored as neighbouring pairs (1,2), (3,4), …
pub const C: [[i32; 3]; Q] = [
    [0, 0, 0],
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
    [1, 1, 0],
    [-1, -1, 0],
    [1, -1, 0],
    [-1, 1, 0],
    [1, 0, 1],
    [-1, 0, -1],
    [1, 0, -1],
    [-1, 0, 1],
    [0, 1, 1],
    [0, -1, -1],
    [0, 1, -1],
    [0, -1, 1],
];

const W0: f32 = 1.0 / 3.0;
const W1: f32 = 1.0 / 18.0;
const W2: f32 = 1.0 / 36.0;

pub const W: [f32; Q] = [
    W0, W1, W1, W1, W1, W1, W1, W2, W2, W2, W2, W2, W2, W2, W2, W2, W2, W2, W2,
];

/// [`W`] in double precision, for runs that store populations as f64.
pub const W64: [f64; Q] = [
    1.0 / 3.0,
    1.0 / 18.0,
    1.0 / 18.0,
    1.0 / 18.0,
    1.0 / 18.0,
    1.0 / 18.0,
    1.0 / 18.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
];

pub const OPP: [usize; Q] = [0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17];

/// The largest velocity set; per-cell scratch arrays are this long.
pub const QMAX: usize = 27;

/// D3Q27: the D3Q19 directions followed by the eight corners, opposite pairs adjacent.
pub const C27: [[i32; 3]; 27] = [
    [0, 0, 0],
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
    [1, 1, 0],
    [-1, -1, 0],
    [1, -1, 0],
    [-1, 1, 0],
    [1, 0, 1],
    [-1, 0, -1],
    [1, 0, -1],
    [-1, 0, 1],
    [0, 1, 1],
    [0, -1, -1],
    [0, 1, -1],
    [0, -1, 1],
    [1, 1, 1],
    [-1, -1, -1],
    [1, 1, -1],
    [-1, -1, 1],
    [1, -1, 1],
    [-1, 1, -1],
    [-1, 1, 1],
    [1, -1, -1],
];

const V0: f32 = 8.0 / 27.0;
const V1: f32 = 2.0 / 27.0;
const V2: f32 = 1.0 / 54.0;
const V3: f32 = 1.0 / 216.0;

pub const W27: [f32; 27] = [
    V0, V1, V1, V1, V1, V1, V1, V2, V2, V2, V2, V2, V2, V2, V2, V2, V2, V2, V2, V3, V3, V3, V3, V3, V3, V3, V3,
];

/// [`W27`] in double precision.
pub const W27_64: [f64; 27] = {
    let mut t = [1.0 / 216.0; 27];
    t[0] = 8.0 / 27.0;
    let mut i = 1;
    while i < 7 {
        t[i] = 2.0 / 27.0;
        i += 1;
    }
    while i < 19 {
        t[i] = 1.0 / 54.0;
        i += 1;
    }
    t
};

pub const OPP27: [usize; 27] = [
    0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17, 20, 19, 22, 21, 24, 23, 26, 25,
];

/// A velocity set, usable at run time.
#[derive(Debug)]
pub struct Lat {
    pub name: &'static str,
    pub q: usize,
    pub c: &'static [[i32; 3]],
    pub w: &'static [f32],
    pub w64: &'static [f64],
    pub opp: &'static [usize],
}

pub static D3Q19: Lat = Lat { name: "D3Q19", q: Q, c: &C, w: &W, w64: &W64, opp: &OPP };
pub static D3Q27: Lat = Lat { name: "D3Q27", q: 27, c: &C27, w: &W27, w64: &W27_64, opp: &OPP27 };

/// Compile-time choice of velocity set for the hot loops.
pub trait Lattice: Send + Sync + 'static {
    const Q: usize;
    const C: &'static [[i32; 3]];
    const W: &'static [f32];
    const OPP: &'static [usize];
}

pub struct Q19;
pub struct Q27;

impl Lattice for Q19 {
    const Q: usize = Q;
    const C: &'static [[i32; 3]] = &C;
    const W: &'static [f32] = &W;
    const OPP: &'static [usize] = &OPP;
}

impl Lattice for Q27 {
    const Q: usize = 27;
    const C: &'static [[i32; 3]] = &C27;
    const W: &'static [f32] = &W27;
    const OPP: &'static [usize] = &OPP27;
}

impl Lat {
    /// Index of the direction with velocity `c`.
    pub fn dir_of(&self, c: [i32; 3]) -> usize {
        self.c.iter().position(|v| *v == c).expect("not a lattice direction")
    }

    /// `mirror_table()[mask][i]` is direction `i` reflected across the axes in `mask`
    /// (bit 0 = x, bit 1 = y, bit 2 = z). Used for symmetry planes.
    pub fn mirror_table(&self) -> [[u8; QMAX]; 8] {
        let mut t = [[0u8; QMAX]; 8];
        for (mask, row) in t.iter_mut().enumerate() {
            for (i, m) in row.iter_mut().enumerate().take(self.q) {
                let mut c = self.c[i];
                for (a, ca) in c.iter_mut().enumerate() {
                    if mask & (1 << a) != 0 {
                        *ca = -*ca;
                    }
                }
                *m = self.dir_of(c) as u8;
            }
        }
        t
    }

    /// Shifted second-order equilibrium, `f_eq - w`.
    #[inline(always)]
    pub fn geq(&self, i: usize, drho: f32, rho: f32, u: [f32; 3], usq: f32) -> f32 {
        let c = self.c[i];
        let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
        self.w[i] * drho + self.w[i] * rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * usq)
    }

    /// [`Lat::geq`] in double precision.
    #[inline(always)]
    pub fn geq64(&self, i: usize, drho: f64, rho: f64, u: [f64; 3], usq: f64) -> f64 {
        let c = self.c[i];
        let cu = c[0] as f64 * u[0] + c[1] as f64 * u[1] + c[2] as f64 * u[2];
        self.w64[i] * drho + self.w64[i] * rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * usq)
    }
}

/// Index of the D3Q19 direction with velocity `c`.
pub fn dir_of(c: [i32; 3]) -> usize {
    D3Q19.dir_of(c)
}

/// D3Q19 mirror table (see [`Lat::mirror_table`]).
pub fn mirror_table() -> [[u8; Q]; 8] {
    let t = D3Q19.mirror_table();
    t.map(|row| std::array::from_fn(|i| row[i]))
}

/// Shifted second-order equilibrium, `f_eq - w`.
#[inline(always)]
pub fn geq(i: usize, drho: f32, rho: f32, u: [f32; 3], usq: f32) -> f32 {
    let c = C[i];
    let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
    W[i] * drho + W[i] * rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * usq)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weights_and_isotropy() {
        let s: f32 = W.iter().sum();
        assert!((s - 1.0).abs() < 1e-6);
        for a in 0..3 {
            for b in 0..3 {
                let m: f32 = (0..Q).map(|i| W[i] * (C[i][a] * C[i][b]) as f32).sum();
                let expect = if a == b { 1.0 / 3.0 } else { 0.0 };
                assert!((m - expect).abs() < 1e-6);
            }
        }
        for i in 0..Q {
            let o = OPP[i];
            for a in 0..3 {
                assert_eq!(C[i][a], -C[o][a]);
            }
        }
    }

    #[test]
    fn equilibrium_moments() {
        let rho = 1.02f32;
        let u = [0.05f32, -0.02, 0.01];
        let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        let mut m0 = 0.0;
        let mut m1 = [0.0f32; 3];
        for i in 0..Q {
            let g = geq(i, rho - 1.0, rho, u, usq);
            m0 += g;
            for a in 0..3 {
                m1[a] += C[i][a] as f32 * g;
            }
        }
        assert!((m0 - (rho - 1.0)).abs() < 1e-6);
        for a in 0..3 {
            assert!((m1[a] - rho * u[a]).abs() < 1e-6);
        }
    }

    #[test]
    fn d3q27_tables() {
        let l = &D3Q27;
        let s: f32 = l.w.iter().sum();
        assert!((s - 1.0).abs() < 1e-6);
        for a in 0..3 {
            for b in 0..3 {
                let m: f32 = (0..27).map(|i| l.w[i] * (l.c[i][a] * l.c[i][b]) as f32).sum();
                assert!((m - if a == b { 1.0 / 3.0 } else { 0.0 }).abs() < 1e-6);
                for c in 0..3 {
                    for d in 0..3 {
                        let m4: f32 = (0..27).map(|i| l.w[i] * (l.c[i][a] * l.c[i][b] * l.c[i][c] * l.c[i][d]) as f32).sum();
                        let k = |x: usize, y: usize| if x == y { 1.0 } else { 0.0 };
                        let e = (k(a, b) * k(c, d) + k(a, c) * k(b, d) + k(a, d) * k(b, c)) / 9.0;
                        assert!((m4 - e).abs() < 1e-6, "fourth-order isotropy");
                    }
                }
            }
        }
        for i in 0..27 {
            assert_eq!(l.c[l.opp[i]], l.c[i].map(|v| -v));
            assert_eq!(l.opp[i], if i == 0 { 0 } else if i % 2 == 1 { i + 1 } else { i - 1 });
        }
        let t = l.mirror_table();
        for i in 0..27 {
            assert_eq!(t[7][i] as usize, l.opp[i]);
        }
    }

    #[test]
    fn mirrors() {
        let t = mirror_table();
        for i in 0..Q {
            assert_eq!(t[0][i] as usize, i);
            assert_eq!(t[7][i] as usize, OPP[i]);
        }
    }
}
