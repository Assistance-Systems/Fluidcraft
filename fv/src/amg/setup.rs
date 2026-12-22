//! The structure of the hierarchy: aggregation, coarse patterns, Galerkin sum lists, colouring.
//! Built once per mesh (see the module documentation for when it is made again).

use super::AmgSettings;
use crate::matrix::LduMatrix;
use crate::FvMesh;

/// "No coarse unknown": a row left out of the coarse levels.
pub(crate) const NONE: u32 = u32::MAX;
const UNSET: u32 = u32::MAX - 1;
/// Marks a fine entry that falls on the diagonal of its aggregate.
const ON_DIAG: u32 = u32::MAX - 1;
/// Set in the source of a level-0 entry that comes from `lower` (in the neighbour's row).
const LOWER: u32 = 1 << 31;
const MAX_LEVELS: usize = 40;
/// The dense Cholesky of the coarsest level is never made above this many unknowns.
const DENSE_MAX: usize = 6000;
/// The aggregation is made again when this fraction of the fine level's entries changed from
/// strong to weak or back.
pub(crate) const FLIP_LIMIT: f64 = 0.03;

/// The off-diagonal pattern of one level in compressed rows. Slot numbering of the values:
/// entry `k` is slot `k`, the diagonal of row `i` is slot `nnz + i`.
pub(crate) struct Pattern {
    pub n: usize,
    pub start: Vec<usize>,
    pub col: Vec<u32>,
}

impl Pattern {
    pub fn nnz(&self) -> usize {
        self.col.len()
    }
}

/// Values of one level in 64 bits: the `nnz` off-diagonal entries, then the `n` diagonal entries.
pub(crate) struct Vals {
    pub nnz: usize,
    pub v: Vec<f64>,
}

impl Vals {
    pub fn off(&self) -> &[f64] {
        &self.v[..self.nnz]
    }
    pub fn diag(&self) -> &[f64] {
        &self.v[self.nnz..]
    }
}

/// How a level maps onto the next coarser one.
pub(crate) struct Transfer {
    /// Coarse unknown of each fine row, or [`NONE`].
    pub agg: Vec<u32>,
    /// The fine rows of each aggregate, in increasing order.
    pub mstart: Vec<usize>,
    pub members: Vec<u32>,
    /// For each coarse slot, the fine slots whose values add up to it, in increasing order.
    pub gstart: Vec<usize>,
    pub gidx: Vec<u32>,
}

pub(crate) struct LevelS {
    pub pat: Pattern,
    /// The rows sorted by colour, and where each colour starts.
    pub order: Vec<u32>,
    pub cstart: Vec<usize>,
    pub tr: Option<Transfer>,
}

#[derive(PartialEq, Eq, Clone, Copy)]
pub(crate) struct Key {
    mesh: [usize; 5],
    theta: u64,
    max_coarse: usize,
}

impl Key {
    fn of(m: &FvMesh, st: &AmgSettings) -> Key {
        Key::of_topology(m.mesh.owner(), m.mesh.neighbour(), m.n_cells(), st)
    }

    fn of_topology(own: &[usize], nb: &[usize], n: usize, st: &AmgSettings) -> Key {
        let sample = (0..nb.len()).step_by(61).fold(0usize, |h, f| h.rotate_left(7) ^ own[f] ^ nb[f].rotate_left(29));
        Key {
            mesh: [own.as_ptr() as usize, nb.as_ptr() as usize, n, nb.len(), sample],
            theta: st.theta.to_bits(),
            max_coarse: st.max_coarse,
        }
    }
}

/// A level's rows in its smoother's colour order ([`LevelS::order`]): row `k` of this layout is
/// row `order[k]` of the level, with its entries in the same order, so a sweep reads its rows one
/// after the other instead of jumping through the matrix.
pub(crate) struct ColourRows {
    /// Row `k`'s entries are `ptr[k] .. ptr[k + 1]`.
    pub ptr: Vec<u32>,
    pub col: Vec<u32>,
    /// The slot of each entry in the level's own pattern.
    pub slot: Vec<u32>,
}

impl ColourRows {
    fn of(p: &Pattern, order: &[u32]) -> ColourRows {
        let mut ptr = Vec::with_capacity(order.len() + 1);
        let (mut col, mut slot) = (Vec::with_capacity(p.nnz()), Vec::with_capacity(p.nnz()));
        ptr.push(0);
        for &i in order {
            let row = p.start[i as usize]..p.start[i as usize + 1];
            col.extend_from_slice(&p.col[row.clone()]);
            slot.extend(row.map(|k| k as u32));
            ptr.push(col.len() as u32);
        }
        ColourRows { ptr, col, slot }
    }
}

pub(crate) struct Structure {
    key: Key,
    /// A number no other structure built in this process has: lets a copy of the structure on
    /// another device (see the `gpu` module) tell whether it is still this one.
    #[cfg_attr(not(feature = "gpu"), allow(dead_code))]
    pub id: u64,
    pub levels: Vec<LevelS>,
    /// Per level its rows in colour order, for the CPU's sweeps.
    pub crows: Vec<ColourRows>,
    /// The face (with [`LOWER`]) each level-0 entry takes its value from.
    src0: Vec<u32>,
    /// Which level-0 rows have no off-diagonal entries, and which entries were strong.
    iso0: Vec<u8>,
    strong0: Vec<u8>,
    st: AmgSettings,
    /// Whether the coarsest level gets a dense Cholesky factorisation.
    pub direct: bool,
}

/// Can AMG take this matrix: finite numbers, and a positive diagonal wherever a row couples?
pub(crate) fn suitable(a: &LduMatrix) -> bool {
    a.diag.iter().all(|d| d.is_finite())
        && a.upper.iter().chain(&a.lower).all(|v| v.is_finite())
        && a.diag.iter().all(|d| *d >= 0.0)
}

impl Structure {
    /// Whether this structure still fits `a` and the settings `st` (only the strength threshold
    /// and the coarsest size matter): (reusable, matrix suitable).
    pub fn check(&self, a: &LduMatrix, m: &FvMesh, st: &AmgSettings) -> (bool, bool) {
        if !suitable(a) {
            return (false, false);
        }
        if Key::of(m, st) != self.key || a.diag.len() != self.levels[0].pat.n {
            return (false, true);
        }
        let p = &self.levels[0].pat;
        let v = vals0(a, p, &self.src0);
        let (iso, strong) = flags(p, &v, self.st.theta);
        if iso != self.iso0 {
            return (false, true);
        }
        let flips = crate::team::sum_chunks(strong.len(), 4096, |r| strong[r.clone()].iter().zip(&self.strong0[r]).filter(|(a, b)| a != b).count() as f64) as usize;
        (flips as f64 <= FLIP_LIMIT * p.nnz().max(1) as f64, true)
    }

    /// Σ nonzeros of all levels / nonzeros of the first.
    pub fn complexity(&self) -> f64 {
        let w = |l: &LevelS| (l.pat.nnz() + l.pat.n) as f64;
        self.levels.iter().map(w).sum::<f64>() / w(&self.levels[0]).max(1.0)
    }

    pub fn build(a: &LduMatrix, m: &FvMesh, st: &AmgSettings) -> Option<Structure> {
        Self::build_topology(a, m.mesh.owner(), m.mesh.neighbour(), m.n_cells(), st)
    }

    /// [`Structure::build`] from the mesh's owner and neighbour lists and its cell count (the GPU
    /// keeps these on the host to build the hierarchy of a matrix that lives on the device).
    pub fn build_topology(a: &LduMatrix, own: &[usize], nb: &[usize], n: usize, st: &AmgSettings) -> Option<Structure> {
        let (pat0, src0) = level0(own, nb, n)?;
        if pat0.n != a.diag.len() {
            return None;
        }
        let v0 = vals0(a, &pat0, &src0);
        let (iso0, strong0) = flags(&pat0, &v0, st.theta);
        let (mut pat, mut vals, mut iso, mut strong) = (pat0, v0, iso0.clone(), strong0.clone());
        let mut levels: Vec<LevelS> = Vec::new();
        loop {
            let n = pat.n;
            let mut next = None;
            if n > st.max_coarse && levels.len() + 1 < MAX_LEVELS {
                let (agg, nc) = aggregate(&pat, &vals, &strong, &iso);
                let active = iso.iter().filter(|&&f| f == 0).count();
                // stop when the coarsening stalls: fewer than a ninth of the rows go
                if nc > 0 && nc * 10 <= active * 9 && pat.nnz() + 2 * n + nc < u32::MAX as usize / 2 {
                    next = Some(coarsen(&pat, agg, nc));
                }
            }
            let (order, cstart) = colour(&pat);
            match next {
                Some((cp, tr)) => {
                    let cv = sum_values(&tr, &cp, &vals);
                    let (ciso, cstrong) = flags(&cp, &cv, st.theta);
                    levels.push(LevelS { pat: std::mem::replace(&mut pat, cp), order, cstart, tr: Some(tr) });
                    (vals, iso, strong) = (cv, ciso, cstrong);
                }
                None => {
                    levels.push(LevelS { pat, order, cstart, tr: None });
                    break;
                }
            }
        }
        let n_last = levels.last().map_or(0, |l| l.pat.n);
        let direct = n_last <= st.max_coarse.clamp(1, DENSE_MAX);
        static NEXT_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);
        let id = NEXT_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let crows = levels.iter().map(|l| ColourRows::of(&l.pat, &l.order)).collect();
        Some(Structure { key: Key::of_topology(own, nb, n, st), id, levels, crows, src0, iso0, strong0, st: *st, direct })
    }

    /// Level-0 values of `a` (for the numeric fill).
    pub fn values0(&self, a: &LduMatrix) -> Vals {
        vals0(a, &self.levels[0].pat, &self.src0)
    }

    /// What the matrix on the device is checked against, and how its level 0 is filled (the GPU
    /// keeps its hierarchy's values on the device, so it cannot call [`Structure::check`]): the
    /// face (with the top bit set for `lower`) each level-0 entry takes its value from, the rows without
    /// off-diagonal entries, the strong entries, and the strength threshold.
    #[cfg(feature = "gpu")]
    pub fn fine_flags(&self) -> (&[u32], &[u8], &[u8], f64) {
        (&self.src0, &self.iso0, &self.strong0, self.st.theta)
    }
}

/// The level-0 pattern from the mesh's faces: row `own` has the entry `nb` (value `upper`), row
/// `nb` has the entry `own` (value `lower`). None when the mesh is too big for 32-bit indices.
fn level0(own: &[usize], nb: &[usize], n: usize) -> Option<(Pattern, Vec<u32>)> {
    let ni = nb.len();
    if ni >= (1 << 31) || 2 * ni + 2 * n + 2 >= u32::MAX as usize {
        return None;
    }
    let mut start = vec![0usize; n + 1];
    for f in 0..ni {
        start[own[f] + 1] += 1;
        start[nb[f] + 1] += 1;
    }
    for i in 0..n {
        start[i + 1] += start[i];
    }
    let mut next = start[..n].to_vec();
    let mut col = vec![0u32; 2 * ni];
    let mut src = vec![0u32; 2 * ni];
    for f in 0..ni {
        let k = next[own[f]];
        (col[k], src[k]) = (nb[f] as u32, f as u32);
        next[own[f]] += 1;
        let k = next[nb[f]];
        (col[k], src[k]) = (own[f] as u32, f as u32 | LOWER);
        next[nb[f]] += 1;
    }
    Some((Pattern { n, start, col }, src))
}

fn vals0(a: &LduMatrix, p: &Pattern, src: &[u32]) -> Vals {
    let nnz = p.nnz();
    let mut v = vec![0.0; nnz + p.n];
    crate::team::chunks_mut(&mut v[..nnz], 4096, |k, xs| {
        for (x, &s) in xs.iter_mut().zip(&src[k * 4096..]) {
            *x = if s & LOWER != 0 { a.lower[(s & !LOWER) as usize] } else { a.upper[s as usize] };
        }
    });
    v[nnz..].copy_from_slice(&a.diag);
    Vals { nnz, v }
}

/// Rows without a nonzero off-diagonal entry, and the strong connections (`−a_ij ≥ θ max_k −a_ik`).
fn flags(p: &Pattern, v: &Vals, theta: f64) -> (Vec<u8>, Vec<u8>) {
    let off = v.off();
    let mut iso = vec![0u8; p.n];
    let mut strong = vec![0u8; p.nnz()];
    for (i, flag) in iso.iter_mut().enumerate() {
        let (a, b) = (p.start[i], p.start[i + 1]);
        let mut mx = 0.0f64;
        let mut any = false;
        for &x in &off[a..b] {
            mx = mx.max(-x);
            any |= x != 0.0;
        }
        *flag = !any as u8;
        for (s, &x) in strong[a..b].iter_mut().zip(&off[a..b]) {
            *s = (x < 0.0 && -x >= theta * mx) as u8;
        }
    }
    (iso, strong)
}

/// Plain aggregation. Phase 1: an unaggregated row whose strong neighbours are all unaggregated
/// starts an aggregate with them. Phase 2: each row left over joins the aggregate of the
/// neighbour it couples to most (or becomes an aggregate of its own).
fn aggregate(p: &Pattern, v: &Vals, strong: &[u8], iso: &[u8]) -> (Vec<u32>, usize) {
    let n = p.n;
    let off = v.off();
    let mut agg: Vec<u32> = iso.iter().map(|&f| if f != 0 { NONE } else { UNSET }).collect();
    let mut nc = 0u32;
    for i in 0..n {
        if agg[i] != UNSET {
            continue;
        }
        let (a, b) = (p.start[i], p.start[i + 1]);
        let free = (a..b).all(|k| strong[k] == 0 || matches!(agg[p.col[k] as usize], UNSET | NONE));
        if free {
            agg[i] = nc;
            for (&j, &st) in p.col[a..b].iter().zip(&strong[a..b]) {
                if st != 0 && agg[j as usize] == UNSET {
                    agg[j as usize] = nc;
                }
            }
            nc += 1;
        }
    }
    for i in 0..n {
        if agg[i] != UNSET {
            continue;
        }
        let mut best = (f64::NEG_INFINITY, NONE);
        for k in p.start[i]..p.start[i + 1] {
            let g = agg[p.col[k] as usize];
            if g < UNSET && -off[k] > best.0 {
                best = (-off[k], g);
            }
        }
        if best.1 != NONE {
            agg[i] = best.1;
        } else {
            agg[i] = nc;
            nc += 1;
        }
    }
    (agg, nc as usize)
}

/// The coarse pattern, the members of each aggregate and the Galerkin sum lists.
fn coarsen(p: &Pattern, agg: Vec<u32>, nc: usize) -> (Pattern, Transfer) {
    let (n, nnz) = (p.n, p.nnz());
    let mut mstart = vec![0usize; nc + 1];
    for &g in &agg {
        if g != NONE {
            mstart[g as usize + 1] += 1;
        }
    }
    for c in 0..nc {
        mstart[c + 1] += mstart[c];
    }
    let mut members = vec![0u32; mstart[nc]];
    let mut next = mstart[..nc].to_vec();
    for (i, &g) in agg.iter().enumerate() {
        if g != NONE {
            members[next[g as usize]] = i as u32;
            next[g as usize] += 1;
        }
    }
    // the coarse rows: each distinct neighbouring aggregate once, in the order first met
    let mut cstart = Vec::with_capacity(nc + 1);
    cstart.push(0usize);
    let mut ccol: Vec<u32> = Vec::new();
    let mut target = vec![NONE; nnz];
    let mut stamp = vec![NONE; nc];
    let mut at = vec![0u32; nc];
    for c in 0..nc {
        for &i in &members[mstart[c]..mstart[c + 1]] {
            let i = i as usize;
            for k in p.start[i]..p.start[i + 1] {
                let j = agg[p.col[k] as usize];
                if j == NONE {
                    continue;
                }
                if j as usize == c {
                    target[k] = ON_DIAG;
                } else {
                    if stamp[j as usize] != c as u32 {
                        stamp[j as usize] = c as u32;
                        at[j as usize] = ccol.len() as u32;
                        ccol.push(j);
                    }
                    target[k] = at[j as usize];
                }
            }
        }
        cstart.push(ccol.len());
    }
    let nnz_c = ccol.len();
    let slot_of = |k: usize, row: usize, target: &[u32]| -> Option<usize> {
        match target[k] {
            NONE => None,
            ON_DIAG => Some(nnz_c + agg[row] as usize),
            t => Some(t as usize),
        }
    };
    // inverse lists, fine slots in increasing order
    let mut gstart = vec![0usize; nnz_c + nc + 1];
    for i in 0..n {
        for k in p.start[i]..p.start[i + 1] {
            if let Some(s) = slot_of(k, i, &target) {
                gstart[s + 1] += 1;
            }
        }
        if agg[i] != NONE {
            gstart[nnz_c + agg[i] as usize + 1] += 1;
        }
    }
    for s in 0..nnz_c + nc {
        gstart[s + 1] += gstart[s];
    }
    let mut gidx = vec![0u32; gstart[nnz_c + nc]];
    let mut next = gstart[..nnz_c + nc].to_vec();
    for i in 0..n {
        for k in p.start[i]..p.start[i + 1] {
            if let Some(s) = slot_of(k, i, &target) {
                gidx[next[s]] = k as u32;
                next[s] += 1;
            }
        }
    }
    for (i, &g) in agg.iter().enumerate() {
        if g != NONE {
            let s = nnz_c + g as usize;
            gidx[next[s]] = (nnz + i) as u32;
            next[s] += 1;
        }
    }
    (Pattern { n: nc, start: cstart, col: ccol }, Transfer { agg, mstart, members, gstart, gidx })
}

/// The coarse values: every coarse slot is the sum of its fine slots, in a fixed order.
pub(crate) fn sum_values(tr: &Transfer, coarse: &Pattern, fine: &Vals) -> Vals {
    let total = coarse.nnz() + coarse.n;
    let mut v = vec![0.0; total];
    crate::team::chunks_mut(&mut v, 4096, |c, out| {
        for (j, o) in out.iter_mut().enumerate() {
            let s = c * 4096 + j;
            let mut sum = 0.0;
            for &g in &tr.gidx[tr.gstart[s]..tr.gstart[s + 1]] {
                sum += fine.v[g as usize];
            }
            *o = sum;
        }
    });
    Vals { nnz: coarse.nnz(), v }
}

/// Greedy colouring in row order: each row takes the lowest colour none of its neighbours has.
fn colour(p: &Pattern) -> (Vec<u32>, Vec<usize>) {
    let n = p.n;
    let max_deg = (0..n).map(|i| p.start[i + 1] - p.start[i]).max().unwrap_or(0);
    let mut colour = vec![NONE; n];
    let mut mark = vec![NONE; max_deg + 2];
    let mut ncol = 0usize;
    for i in 0..n {
        for k in p.start[i]..p.start[i + 1] {
            let c = colour[p.col[k] as usize];
            if c != NONE {
                mark[c as usize] = i as u32;
            }
        }
        let mut c = 0;
        while mark[c] == i as u32 {
            c += 1;
        }
        colour[i] = c as u32;
        ncol = ncol.max(c + 1);
    }
    let mut cstart = vec![0usize; ncol + 1];
    for &c in &colour {
        cstart[c as usize + 1] += 1;
    }
    for c in 0..ncol {
        cstart[c + 1] += cstart[c];
    }
    let mut next = cstart[..ncol].to_vec();
    let mut order = vec![0u32; n];
    for (i, &c) in colour.iter().enumerate() {
        order[next[c as usize]] = i as u32;
        next[c as usize] += 1;
    }
    (order, cstart)
}
