// SPDX-License-Identifier: AGPL-3.0-or-later
// What a step does to the things the fluid carries (carried.rs), written once for a float type `R`. `solver.rs` includes
// this file after kernel.rs, once in single and once in double precision.

use crate::refine::GHOST;

/// What a step needs to know of the things that are carried, and of what lets them into the cells.
pub(super) struct Carry<'a> {
    pub(super) what: &'a [super::carried::Rates],
    /// What [`stirred`] says of each cell.
    pub(super) stirs: &'a [R],
    /// Whether cells are worked out side by side where they can be: the answer is the same, and a test holds one against the other.
    pub(super) side_by_side: bool,
}

/// How many cells of a row are worked out side by side, where nothing but fluid is round them.
const LANE: usize = 16;
type Lane = [R; LANE];

/// (`R::min` and `R::max` also look for what is no number, which keeps the cells of a lane from being taken together)
#[inline(always)]
fn less(a: R, b: R) -> R {
    if a < b { a } else { b }
}

#[inline(always)]
fn more(a: R, b: R) -> R {
    if a > b { a } else { b }
}

/// How much more the fluid has that goes from a cell to the next in a step than the cell itself, where the stream goes the part `way`
/// of the link: from the change `on` from the cell to the next, the one `before` it and the one `after` it.
///
/// This is the mean of a curve of the third degree through the four cells, over the stretch of it that goes past the middle of the
/// link.
#[inline(always)]
fn curve(before: R, on: R, after: R, way: R) -> R {
    let bends = 0.5 * ((1.0 + 0.5 * way) * (on - before) + (1.0 - 0.5 * way) * (after - on));
    0.5 * (1.0 - way) * on - (1.0 - way * way) / 6.0 * bends
}

/// That between the cell and the next, so that what comes into a cell takes it no further than what it comes from, and at most `most`
/// from the cell.
#[inline(always)]
fn held(adds: R, on: R, most: R) -> R {
    let adds = less(more(if on > 0.0 { adds } else { -adds }, 0.0), less(on.abs(), most));
    if on > 0.0 { adds } else { -adds }
}

/// That of a cell with others round it: no further from it than twice what it has more than the one before it, so that what goes out does
/// not take it further than that one either.
#[inline(always)]
pub(super) fn ahead(before: R, on: R, after: R, way: R) -> R {
    let adds = held(curve(before, on, after, way), on, 2.0 * before.abs());
    // (their product may be too small for a number of this kind)
    if (before > 0.0) == (on > 0.0) { adds } else { 0.0 }
}

/// That of a cell at a wall or a mirror. What lies behind it says nothing of how far the cell may go, so it is no further from it than twice
/// what `up` in it is from the least or the most that there is anywhere, `range`. The air over the ground has the most of what is let out
/// there in the cells on the ground. If those lost as much as they have in the middle, and not what they have at their top, an eddy would
/// lift far too much out of them.
#[inline(always)]
pub(super) fn by_wall(before: R, on: R, after: R, way: R, up: R, range: [R; 2]) -> R {
    let room = if on > 0.0 { up - range[0] } else { range[1] - up };
    held(curve(before, on, after, way), on, 2.0 * more(room, 0.0))
}

/// What there is of a thing in a cell after a step, `v`: none where that is less than a [`trace`] of it. What spreads into clean fluid thins
/// out round it without an end, and a processor takes a hundred times as long with a number that is too small for its kind.
///
/// [`trace`]: super::carried::Rates::trace
#[inline(always)]
fn left(v: R, trace: R) -> R {
    if v.abs() < trace { 0.0 } else { v }
}

/// The viscosity that the eddies have in each cell after a step that left the populations `f`, and the square of the speed there.
///
/// The turbulence model gives a cell the relaxation time τ from its stress Π before the collision,
/// (2τ − τ₀)² = τ₀² + K |Π| with K = 18 √2 C_s² / ρ. The collision leaves (1 − 1/τ) Π of that, so what is left has
/// K |Π'| = 4 (1 − τ)(τ − τ₀), and that gives τ.
pub(super) fn stirred<L: Lattice>(c: &Ctx, f: &[R], out: &mut [R]) {
    out.par_chunks_mut(2).with_min_len(4096).enumerate().for_each(|(idx, out)| {
        out.fill(0.0);
        if is_solid(c.flags[idx]) || c.flags[idx] == VEL {
            return;
        }
        let (drho, j, p) = sums::<L>(&f[idx * L::Q..][..L::Q]);
        let rho = 1.0 + drho;
        let (re, u) = eq_state(rho, j, c.relax.inc);
        out[1] = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        if !c.relax.les {
            return;
        }
        let (xx, yy, zz) = (p[0] - re * u[0] * u[0], p[1] - re * u[1] * u[1], p[2] - re * u[2] * u[2]);
        let (xy, xz, yz) = (p[3] - re * u[0] * u[1], p[4] - re * u[0] * u[2], p[5] - re * u[1] * u[2]);
        let mean = (xx + yy + zz) / 3.0;
        let (xx, yy, zz) = (xx - mean, yy - mean, zz - mean);
        let left = (xx * xx + yy * yy + zz * zz + 2.0 * (xy * xy + xz * xz + yz * yz)).sqrt();
        let tau0 = (c.relax.tau0 + 3.0 * f64::from(c.nu_extra.get(idx).copied().unwrap_or(0.0))) as R;
        if tau0 < 1.0 {
            let k = (18.0 * std::f64::consts::SQRT_2 * c.relax.cs2) as R / rho;
            // (with 1 − τ₀, since τ₀ is so near a half that τ − τ₀ would lose what it has)
            let room = 1.0 - tau0;
            let root = (room * room - k * left).max(0.0).sqrt();
            out[0] = k * left / (6.0 * (room + root));
        }
    });
}

/// The sums of the populations `f` of a cell, of them times c, and of them times c c: xx, yy, zz, xy, xz, yz.
#[inline(always)]
fn sums<L: Lattice>(f: &[R]) -> (R, [R; 3], [R; 6]) {
    let (mut all, mut j, mut p) = (f[0], [0.0 as R; 3], [0.0 as R; 6]);
    // (each link with the one the other way)
    for i in (1..L::Q).step_by(2) {
        let [x, y, z] = L::C[i];
        let (both, on) = (f[i] + f[i + 1], f[i] - f[i + 1]);
        all += both;
        for (a, c) in [x, y, z].into_iter().enumerate() {
            if c != 0 {
                j[a] += c as R * on;
                p[a] += both;
            }
        }
        for (k, cc) in [x * y, x * z, y * z].into_iter().enumerate() {
            if cc != 0 {
                p[3 + k] += cc as R * both;
            }
        }
    }
    (all, j, p)
}

/// What the links of a step need, of the flow and of what is carried.
fn kernel<'a>(c: &'a Ctx, src: &'a [R]) -> Kernel<'a> {
    Kernel {
        src,
        flags: c.flags,
        bnd: c.bnd,
        qs: c.qs,
        mirror: c.mirror,
        relax: Rx::of(&c.relax),
        uv: c.uv,
        moving: c.moving,
        tight: c.tight,
        nu_extra: c.nu_extra,
        ramp: c.ramp as R,
        zones: c.zones,
    }
}

/// What is round a link: where what comes along it comes from, which axes a mirror turns on the way, the cell beyond that one and the cell
/// on the other side, and whether each of those two is an image in a mirror.
type Near = (usize, usize, [usize; 2], [bool; 2]);

/// That of the link `i` into the cell `p`.
#[inline(always)]
fn around<L: Lattice>(c: &Ctx, p: [usize; 3], i: usize) -> Near {
    let dims = c.grid.dims();
    let (nb, mask) = resolve(dims, &c.faces, p, L::C[i], -1);
    let (beyond, before) = resolve(dims, &c.faces, c.grid.coords3(nb), L::C[c.mirror[mask][i] as usize], -1);
    let (other, behind) = resolve(dims, &c.faces, p, L::C[i], 1);
    (nb, mask, [beyond, other], [before != 0, behind != 0])
}

/// Which stretches of [`LANE`] cells of the rows of the grid a step leaves as they are, one row after the other: all of their cells have as much
/// of each of the `n` things as the first cell with fluid in it, and so have all the cells that those look at. In a run with smoke that is
/// most often the clean air round it, and it need not be worked out.
fn quiet(c: &Ctx, now: &[R], n: usize) -> Vec<bool> {
    let [nx, ny, nz] = c.grid.dims();
    let wide = nx.div_ceil(LANE);
    let mut same = vec![false; wide * ny * nz];
    let Some(first) = c.flags.iter().position(|f| *f == FLUID) else { return same };
    let plain = &now[first * n..][..n];
    same.par_chunks_mut(wide).zip(now.par_chunks(nx * n)).for_each(|(same, row)| {
        for (same, cells) in same.iter_mut().zip(row.chunks(LANE * n)) {
            *same = cells.chunks_exact(n).all(|v| v == plain);
        }
    });
    // up to `far` from the place `k` of `of` along the axis `a`
    let near = |a: usize, k: usize, of: usize, far: isize| {
        let round = c.faces[a][0] == Face::Periodic;
        let at = move |d: isize| if round { (k as isize + d).rem_euclid(of as isize) } else { (k as isize + d).clamp(0, of as isize - 1) };
        (-far..=far).map(move |d| at(d) as usize)
    };
    // (a cell looks at two on each side, which may lie past a last stretch of one)
    let beside = if nx % LANE == 1 { 2 } else { 1 };
    let mut quiet = vec![true; same.len()];
    quiet.par_chunks_mut(wide).enumerate().for_each_init(Vec::new, |across, (row, quiet)| {
        for z in near(2, row / ny, nz, 2) {
            for y in near(1, row % ny, ny, 2) {
                quiet.iter_mut().zip(&same[(y + ny * z) * wide..]).for_each(|(q, same)| *q &= *same);
            }
        }
        across.clear();
        across.extend_from_slice(quiet);
        for (k, q) in quiet.iter_mut().enumerate() {
            *q = near(0, k, wide, beside).all(|k| across[k]);
        }
    });
    quiet
}

/// One step of what the fluid carries, from `now` into `next`, with the populations `src` that stream in it and the ones `dst`
/// that it leaves. Both hold the values of a cell one after the other.
pub(super) fn carry<L: Lattice>(c: &Ctx, x: &Carry, src: &[R], dst: &[R], now: &[R], next: &mut [R]) {
    let g = c.grid;
    let (nx, ny, nz) = (g.nx, g.ny, g.nz);
    let n = x.what.len();
    let k = kernel(c, src);
    let steps: [isize; QMAX] = std::array::from_fn(|i| if i < L::Q { L::C[i][0] as isize + nx as isize * (L::C[i][1] as isize + ny as isize * L::C[i][2] as isize) } else { 0 });
    // (all that a cell's links lead to, and one further)
    let reach: Vec<isize> = [-2, -1, 0, 1, 2].iter().flat_map(|k| steps[1..L::Q].iter().step_by(2).map(move |s| k * s)).collect();
    let quiet = if x.side_by_side { quiet(c, now, n) } else { vec![] };
    let wide = nx.div_ceil(LANE);
    next.par_chunks_mut(nx * n).enumerate().for_each(|(row, out)| {
        let (y, z) = (row % ny, row / ny);
        let deep = y >= 2 && y + 2 < ny && z >= 2 && z + 2 < nz;
        let mut cx = 0;
        while cx < nx {
            let idx = cx + row * nx;
            if quiet.get(row * wide + cx / LANE).is_some_and(|q| *q) {
                let end = nx.min((cx / LANE + 1) * LANE);
                out[cx * n..end * n].copy_from_slice(&now[idx * n..(idx + end - cx) * n]);
                cx = end;
                continue;
            }
            if c.flags[idx] != FLUID {
                cx += 1;
                continue;
            }
            let inside = deep && cx >= 2 && cx + 2 < nx;
            if inside && x.side_by_side && nx >= LANE + 4 {
                // (the last lane of a row goes back over cells that have been taken, as far as it must)
                let skip = cx - cx.min(nx - 2 - LANE);
                let mut walls = [0u8; LANE];
                for s in &reach {
                    let flags = &c.flags[((idx - skip) as isize + s) as usize..][..LANE];
                    walls.iter_mut().zip(flags).for_each(|(w, f)| *w |= *f);
                }
                let len = walls[skip..].iter().take_while(|w| **w == FLUID).count();
                if len > 2 {
                    carry_lane::<L>(&k, x, dst, now, &steps, idx - skip, skip, &mut out[cx * n..(cx + len) * n]);
                    cx += len;
                    continue;
                }
            }
            let out = &mut out[cx * n..][..n];
            if inside {
                let at = |s: isize| (idx as isize + s) as usize;
                carry_cell::<L>(&k, x, dst, now, idx, out, |i| (at(-steps[i]), 0, [at(-2 * steps[i]), at(steps[i])], [false; 2]));
            } else {
                carry_cell::<L>(&k, x, dst, now, idx, out, |i| around::<L>(c, [cx, y, z], i));
            }
            cx += 1;
        }
    });
}

// (what the flags of a lane's cells add up to says whether all are fluid)
const _: () = assert!(FLUID == 0);

/// The amount of the thing `s` of `n` in the cells of a lane from `at` on.
#[inline(always)]
fn lane(now: &[R], at: usize, n: usize, s: usize) -> Lane {
    let mut lane = [0.0; LANE];
    lane.iter_mut().zip(now[at * n + s..].iter().step_by(n)).for_each(|(l, v)| *l = *v);
    lane
}

/// What [`carry_cell`] does, for a lane of cells from `idx` on that have nothing but fluid as far round them as it looks, but for the
/// first `skip` and those after the ones of `out`: the same sums in the same order.
fn carry_lane<L: Lattice>(k: &Kernel, x: &Carry, dst: &[R], now: &[R], steps: &[isize; QMAX], idx: usize, skip: usize, out: &mut [R]) {
    let n = x.what.len();
    let at = |s: isize| (idx as isize + s) as usize;
    // of the flow along each link: how much comes, how far it goes, and how much the eddies spread
    let mut links = [[[0.0 as R; LANE]; 4]; QMAX];
    let mine = [lane(x.stirs, idx, 2, 0), lane(x.stirs, idx, 2, 1)];
    let here = &k.src[idx * L::Q..][..LANE * L::Q];
    for i in 1..L::Q {
        let (w, nb) = (w::<L>(i), at(-steps[i]));
        let theirs = [lane(x.stirs, nb, 2, 0), lane(x.stirs, nb, 2, 1)];
        let there = &k.src[nb * L::Q..][..LANE * L::Q];
        let [comes, way, eddy, too_much] = &mut links[i];
        for c in 0..LANE {
            comes[c] = there[c * L::Q + i] - here[c * L::Q + L::OPP[i]];
        }
        for c in 0..LANE {
            way[c] = less(comes[c].abs() / (6.0 * w), 1.0);
            eddy[c] = 0.5 * (mine[0][c] + theirs[0][c]);
            too_much[c] = 0.25 * more(0.5 * (mine[1][c] + theirs[1][c]) - way[c] * way[c], 0.0);
        }
    }
    let mut rho = [0.0 as R; LANE];
    for (rho, f) in rho.iter_mut().zip(dst[idx * L::Q..].chunks_exact(L::Q)) {
        *rho = 1.0 + f.iter().sum::<R>();
    }
    for (s, what) in x.what.iter().enumerate() {
        let (still, eddies) = (what.still as R, what.eddies as R);
        let own = lane(now, idx, n, s);
        let mut comes_in = [0.0 as R; LANE];
        // (each link with the one the other way, which reads the same cells)
        for i in (1..L::Q).step_by(2) {
            let [far, near, next, last] = [-2, -1, 1, 2].map(|k| lane(now, at(k * steps[i]), n, s));
            for (i, there, beyond, other) in [(i, &near, &far, &next), (i + 1, &next, &last, &near)] {
                let ([comes, way, eddy, too_much], w) = (&links[i], w::<L>(i));
                for c in 0..LANE {
                    let (v, there) = (own[c], there[c]);
                    let here = comes[c] > 0.0;
                    let (up, on) = if here { (there, v - there) } else { (v, there - v) };
                    let (far, next) = if here { (beyond[c], other[c]) } else { (other[c], beyond[c]) };
                    let has = up + ahead(up - far, on, next - (up + on), way[c]);
                    let spreads = more(still + eddies * eddy[c] - too_much[c], 0.0);
                    comes_in[c] += comes[c] * (has - v) + 6.0 * w * spreads * (there - v);
                }
            }
        }
        for (c, out) in out[s..].iter_mut().step_by(n).enumerate() {
            *out = left(own[skip + c] + comes_in[skip + c] / rho[skip + c], what.trace as R);
        }
    }
}

/// `near` tells of a link of the cell what [`around`] does.
#[inline(always)]
fn carry_cell<L: Lattice>(k: &Kernel, x: &Carry, dst: &[R], now: &[R], idx: usize, out: &mut [R], near: impl Fn(usize) -> Near) {
    let own = &now[idx * x.what.len()..][..x.what.len()];
    out.fill(0.0);
    for i in 1..L::Q {
        along::<L>(k, x, now, idx, i, near(i), |s, comes, has, spreads| out[s] += comes * (has - own[s]) + spreads);
    }
    let rho = 1.0 + dst[idx * L::Q..][..L::Q].iter().sum::<R>();
    for ((o, v), what) in out.iter_mut().zip(own).zip(x.what) {
        *o = left(*v + *o / rho, what.trace as R);
    }
}

/// What comes in a step into the cell `idx` along the link `i`, whose cells are `near` ([`around`]): `each` gets for each thing its
/// number, how much fluid comes, what that has of it, and how much spreads along the link besides.
#[inline(always)]
fn along<L: Lattice>(k: &Kernel, x: &Carry, now: &[R], idx: usize, i: usize, near: Near, mut each: impl FnMut(usize, R, R, R)) {
    let n = x.what.len();
    let own = &now[idx * n..][..n];
    let (nb, mask, ends, images) = near;
    let kind = k.flags[nb];
    if is_solid(kind) {
        return;
    }
    let w = w::<L>(i);
    if kind == VEL {
        // what comes in has what is outside, and what goes out has what is here
        let comes = push::<L>(k, idx, i).max(0.0);
        (0..n).for_each(|s| each(s, comes, now[nb * n + s], 0.0));
        return;
    }
    let comes = k.src[nb * L::Q + k.mirror[mask][i] as usize] - k.src[idx * L::Q + L::OPP[i]];
    // how far the stream goes along the link
    let way = less(comes.abs() / (6.0 * w), 1.0);
    let here = comes > 0.0;
    // the cell further up the stream, and the one further on (a wall there tells nothing)
    let (far, next, image) = if here { (ends[0], ends[1], images[0]) } else { (ends[1], ends[0], images[1]) };
    let tells = |at: usize| !is_solid(k.flags[at]) && k.flags[at] != VEL;
    let at_edge = image || is_solid(k.flags[far]);
    // (past the rim of a level there is none, and a straight line from there is safe since the parent has what it is to be)
    let rim = kind == GHOST;
    let (knows, sees) = (tells(far), tells(next) && !rim);
    let eddy = 0.5 * (x.stirs[2 * idx] + x.stirs[2 * nb]);
    let too_much = 0.25 * more(0.5 * (x.stirs[2 * idx + 1] + x.stirs[2 * nb + 1]) - way * way, 0.0);
    for (s, what) in x.what.iter().enumerate() {
        let (v, there) = (own[s], now[nb * n + s]);
        let (up, on) = if here { (there, v - there) } else { (v, there - v) };
        let has = if rim && here {
            up + 0.5 * (1.0 - way) * on
        } else if knows || at_edge {
            let before = if knows { up - now[far * n + s] } else { on };
            // (where nothing tells how it goes on, it bends as before)
            let after = if sees { now[next * n + s] - (up + on) } else { 2.0 * on - before };
            up + if at_edge { by_wall(before, on, after, way, up, what.range.map(|v| v as R)) } else { ahead(before, on, after, way) }
        } else {
            up
        };
        let spreads = more(what.still as R + what.eddies as R * eddy - too_much, 0.0);
        each(s, comes, has, 6.0 * w * spreads * (there - v));
    }
}

/// What comes along the links of `toll` in the step that `src` streams in, into its `came`.
pub(super) fn collect<L: Lattice>(c: &Ctx, x: &Carry, src: &[R], now: &[R], toll: &mut super::carried::Toll) {
    let n = x.what.len();
    let k = kernel(c, src);
    let super::carried::Toll { links, first, than, came, .. } = toll;
    came.par_chunks_mut(n).zip(than.par_chunks(n)).zip(first.par_windows(2)).with_min_len(64).for_each(|((came, than), of)| {
        for way in &links[of[0] as usize..of[1] as usize] {
            let (cell, i, part) = (way.cell as usize, way.dir as usize, f64::from(way.part));
            along::<L>(&k, x, now, cell, i, around::<L>(c, c.grid.coords3(cell), i), |s, comes, has, spreads| {
                came[s] += part * (f64::from(comes) * (f64::from(has) - than[s]) + f64::from(spreads));
            });
        }
    });
}

/// Give the fluid the force of what it carries, for each thing its acceleration for one of it over a level, and that.
pub(super) fn lift<L: Lattice>(flags: &[u8], lifts: &[([f64; 3], f64)], now: &[R], dst: &mut [R]) {
    let n = lifts.len();
    dst.par_chunks_mut(L::Q).zip(now.par_chunks(n)).zip(flags).for_each(|((f, now), flag)| {
        if *flag != FLUID {
            return;
        }
        let mut b = [0.0 as R; 3];
        for (v, (by, level)) in now.iter().zip(lifts) {
            for a in 0..3 {
                b[a] += by[a] as R * (*v - *level as R);
            }
        }
        if b == [0.0; 3] {
            return;
        }
        let rho = 1.0 + f.iter().sum::<R>();
        for (i, f) in f.iter_mut().enumerate().skip(1) {
            let along = L::C[i][0] as R * b[0] + L::C[i][1] as R * b[1] + L::C[i][2] as R * b[2];
            *f += 3.0 * w::<L>(i) * rho * along;
        }
    });
}
