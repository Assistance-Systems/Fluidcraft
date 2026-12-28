// Kernels of the level gravity flux on the device (vof/inter.rs `level_gravity_flux`, `cut_level`,
// `level_potential`, vof/init.rs `group_level`).  Concatenated after fv.wgsl, simple.wgsl, turb.wgsl and
// alpha.wgsl, so it uses their helpers (`V`, `dotv`, `subv`, `cc_at`, `fc_at`, `sf_at`, `dl_at`, `gid`) and the
// roles of fvk.rs.  The names here start with `lg_` or `k_lg_`.
//
// Two kernels:
//
//   k_lg_level  one thread per cell, run over the cells at the free surface only: the local level of the level
//               surface that holds the water of a cut cell and its face neighbours above and below (`cut_level`
//               and `group_level`: the bisection by regula falsi with the Illinois step on the water volume of the
//               group, each cell clipped exactly by the plane).
//   k_lg_face   one thread per face: the gravity flux (Phi_n - Phi_o) |S|^2/(d.S) rAUf.
//
// The kernel of the levels binds index roles to its own data (the roles are only names of bindings):
//
//   own   the group of every cell: starts[nc + 1] (absolute indices into this array) then the entries; an entry is
//         the cell (low 27 bits) and the number of times it counts in the group minus one (high 5 bits).  The
//         group is the cell itself and, for each of its faces, the neighbour above or below the face, or the
//         cell again for a boundary face and a face that does not look up or down (`cut_level`); the repeats
//         are listed once with their count, so a cell is clipped once per evaluation, however often it counts.
//   nbr   the points of every face: starts[nf + 1] (absolute indices into `fpat`)
//   fpat  the points of the faces, one run per face in the order of `Mesh::face`
//   ib    the points (3 planes of p.i0 points)
//   ic    per cell, 4 planes of nc: the lowest and the highest height of the cell's points, the sum of the volumes
//         of the tetrahedra (cell centre, face centre, two points of the face) that `cell_fraction_below` clips
//         (`total`), and the cell volume
//   ia    the phase fraction of the cells;  oa  the level of the cut cells;  ob  how much it counts (0 to 1)
//   sc    up (3 numbers), the tolerance of the water volume (relative) and of the bracket (relative to its span),
//         the share of air and of water that a column needs for its level to count in full (CLEARLY_CUT)
//
// There are no atomics and nothing depends on the scheduling.  The cut cells of a workgroup are gathered into its
// first threads by a scan in shared memory (so a warp in which one cell in thirty is cut does not run 32 lanes
// for it): the result of a cell does not depend on which thread computes it.

const LG_MAX: u32 = 32u;
const LG_CELL_MASK: u32 = 0x07ffffffu;

var<workgroup> lg_scan: array<u32, 256>;
var<workgroup> lg_list: array<u32, 256>;

// the group of the cell in work: its distinct cells, how often each counts, its height range and volume
var<private> lg_cell: array<u32, 32>;
var<private> lg_mult: array<real, 32>;
var<private> lg_lo: array<real, 32>;
var<private> lg_hi: array<real, 32>;
var<private> lg_vol: array<real, 32>;
var<private> lg_ng: u32;
var<private> lg_up: V;
// how much the level of the cell in work counts
var<private> lg_clear: real;

// cut cells: 1e-10 < alpha < 1 - 1e-10
fn lg_cut(a: real) -> bool { return a > real(1e-10) && a < real(1.0) - real(1e-10); }

fn lg_height(x: V) -> real { return x.x * lg_up.x + x.y * lg_up.y + x.z * lg_up.z; }

// init::tet_volume
fn lg_tet(a: V, b: V, c: V, d: V) -> real {
    let u = subv(b, a);
    let v = subv(c, a);
    let w = subv(d, a);
    let cr = V(v.y * w.z - v.z * w.y, v.z * w.x - v.x * w.z, v.x * w.y - v.y * w.x);
    return abs(u.x * cr.x + u.y * cr.y + u.z * cr.z) / real(6);
}

// the point of the edge between vertices a (value ea) and b (value eb) where the linear function is zero:
// init::positive_volume's `cut`
fn lg_edge(a: V, ea: real, b: V, eb: real) -> V {
    let s = ea / (ea - eb);
    return V(a.x + (b.x - a.x) * s, a.y + (b.y - a.y) * s, a.z + (b.z - a.z) * s);
}

// init::positive_volume: the volume of the part of the tetrahedron (a, b, c, d) where the linear function with the
// vertex values (da, db, dc, dd) is positive, by clipping.  The vertices are put in order of the value (a stable
// sort, as the CPU's) only when the plane cuts the tetrahedron.
fn lg_positive(a: V, b: V, c: V, d: V, da: real, db: real, dc: real, dd: real) -> real {
    var npos = 0u;
    if (da > real(0)) { npos = npos + 1u; }
    if (db > real(0)) { npos = npos + 1u; }
    if (dc > real(0)) { npos = npos + 1u; }
    if (dd > real(0)) { npos = npos + 1u; }
    if (npos == 0u) { return real(0); }
    if (npos == 4u) { return lg_tet(a, b, c, d); }
    var t = array<V, 4>(a, b, c, d);
    var ev = array<real, 4>(da, db, dc, dd);
    var idx = array<u32, 4>(0u, 1u, 2u, 3u);
    for (var i = 1u; i < 4u; i = i + 1u) {
        var j = i;
        loop {
            if (j == 0u) { break; }
            if (!(ev[idx[j - 1u]] > ev[idx[j]])) { break; }
            let tmp = idx[j - 1u];
            idx[j - 1u] = idx[j];
            idx[j] = tmp;
            j = j - 1u;
        }
    }
    let v0 = t[idx[0]];
    let v1 = t[idx[1]];
    let v2 = t[idx[2]];
    let v3 = t[idx[3]];
    let e0 = ev[idx[0]];
    let e1 = ev[idx[1]];
    let e2 = ev[idx[2]];
    let e3 = ev[idx[3]];
    if (npos == 1u) {
        return lg_tet(v3, lg_edge(v3, e3, v0, e0), lg_edge(v3, e3, v1, e1), lg_edge(v3, e3, v2, e2));
    }
    if (npos == 3u) {
        return lg_tet(a, b, c, d) - lg_tet(v0, lg_edge(v0, e0, v1, e1), lg_edge(v0, e0, v2, e2), lg_edge(v0, e0, v3, e3));
    }
    // positive vertices v2, v3: the prism (v2, p20, p21) - (v3, p30, p31) as three tetrahedra
    let pa = v2;
    let pb = lg_edge(v2, e2, v0, e0);
    let pc = lg_edge(v2, e2, v1, e1);
    let qa = v3;
    let qb = lg_edge(v3, e3, v0, e0);
    let qc = lg_edge(v3, e3, v1, e1);
    return lg_tet(pa, pb, pc, qa) + lg_tet(pb, pc, qa, qb) + lg_tet(pc, qa, qb, qc);
}

fn lg_point(i: u32) -> V { return V(ib[i], ib[p.i0 + i], ib[2u * p.i0 + i]); }

// init::cell_fraction_below: the share of the volume of cell c below the plane height = l, from the tetrahedra
// (cell centre, face centre, two points of a face) that the faces' point loops give
fn lg_fraction(c: u32, l: real) -> real {
    let c0 = cc_at(c);
    let hc = l - lg_height(c0);
    var wet = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let fcv = fc_at(f);
        let hf = l - lg_height(fcv);
        let s0 = nbr[f];
        let n = nbr[f + 1u] - s0;
        var pa = lg_point(fpat[s0]);
        var ha = l - lg_height(pa);
        for (var j = 0u; j < n; j = j + 1u) {
            var jn = j + 1u;
            if (jn == n) { jn = 0u; }
            let pb = lg_point(fpat[s0 + jn]);
            let hb = l - lg_height(pb);
            wet = wet + lg_positive(c0, fcv, pa, pb, hc, hf, ha, hb);
            pa = pb;
            ha = hb;
        }
    }
    let total = ic[2u * p.nc + c];
    if (total > real(0)) { return clamp(wet / total, real(0), real(1)); }
    if (hc > real(0)) { return real(1); }
    return real(0);
}

// the water volume below the plane at height l, minus the group's water (the `excess` of group_level)
fn lg_excess(l: real, water: real) -> real {
    var v = -water;
    for (var k = 0u; k < lg_ng; k = k + 1u) {
        var t = real(0);
        if (l <= lg_lo[k]) {
            t = real(0);
        } else if (l >= lg_hi[k]) {
            t = lg_vol[k];
        } else {
            t = lg_fraction(lg_cell[k], l) * lg_vol[k];
        }
        v = v + lg_mult[k] * t;
    }
    return v;
}

// init::group_level for the group of cell c (the local level of a cut cell), and lg_clear, how much it counts (cut_level)
fn lg_cell_level(c: u32) -> real {
    let k0 = own[c];
    lg_ng = own[c + 1u] - k0;
    var water = real(0);
    var all = real(0);
    var lo = BIG;
    var hi = -BIG;
    for (var k = 0u; k < lg_ng; k = k + 1u) {
        let e = own[k0 + k];
        let cell = e & LG_CELL_MASK;
        let mult = real((e >> 27u) + 1u);
        lg_cell[k] = cell;
        lg_mult[k] = mult;
        lg_lo[k] = ic[cell];
        lg_hi[k] = ic[p.nc + cell];
        lg_vol[k] = ic[3u * p.nc + cell];
        water = water + mult * (clamp(ia[cell], real(0), real(1)) * lg_vol[k]);
        all = all + mult * lg_vol[k];
        lo = min(lo, lg_lo[k]);
        hi = max(hi, lg_hi[k]);
    }
    let share = water / all;
    let clear = min(min(share, real(1) - share) / sc[5], real(1));
    lg_clear = clear * clear;
    let span = hi - lo;
    let tolv = sc[3];
    let tolr = sc[4];
    var flo = -water;
    var fhi = lg_excess(hi, water);
    if (flo >= real(0)) { return lo; }
    if (fhi <= real(0)) { return hi; }
    // regula falsi with the Illinois step (the excess is monotone and piecewise smooth)
    var side = 0;
    for (var it = 0u; it < 100u; it = it + 1u) {
        let mid = lo - flo * (hi - lo) / (fhi - flo);
        // the bracket cannot shrink further in this precision
        if (!(mid > lo && mid < hi)) { return mid; }
        let fm = lg_excess(mid, water);
        if (abs(fm) <= tolv * max(water, TINY) || hi - lo < tolr * span) { return mid; }
        if (fm < real(0)) {
            lo = mid;
            flo = fm;
            if (side == -1) { fhi = fhi * real(0.5); }
            side = -1;
        } else {
            hi = mid;
            fhi = fm;
            if (side == 1) { flo = flo * real(0.5); }
            side = 1;
        }
    }
    return real(0.5) * (lo + hi);
}

// The levels of the cut cells.  p.i0 the number of points.  ia alpha, ib points, ic the cell data, oa the levels, ob how
// much they count (both written for the cut cells only); own, nbr, fpat as above, cst/cfc/cc/fc the mesh.
@compute @workgroup_size(256)
fn k_lg_level(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let base = grp * WG;
    let c0 = base + l.x;
    var flag = 0u;
    if (c0 < p.n && lg_cut(ia[c0])) { flag = 1u; }
    // inclusive scan of the flags, then the cut cells of the workgroup in its first threads
    lg_scan[l.x] = flag;
    for (var s = 1u; s < 256u; s = s << 1u) {
        workgroupBarrier();
        var v = lg_scan[l.x];
        if (l.x >= s) { v = v + lg_scan[l.x - s]; }
        workgroupBarrier();
        lg_scan[l.x] = v;
    }
    workgroupBarrier();
    if (flag == 1u) { lg_list[lg_scan[l.x] - 1u] = l.x; }
    workgroupBarrier();
    let count = lg_scan[255];
    if (l.x < count) {
        lg_up = V(sc[0], sc[1], sc[2]);
        let c = base + lg_list[l.x];
        oa[c] = lg_cell_level(c);
        ob[c] = lg_clear;
    }
}

// the hydrostatic p_rgh of a cell (level_potential) above the air value, for a level surface at height l:
// h the height of the cell centre, rho_c its density; sc = (up, g, rho_water, rho_air)
fn lg_potential(rho_c: real, h: real, l: real) -> real {
    let g = sc[3];
    var side = sc[5];
    if (h < l) { side = sc[4]; }
    return (rho_c - side) * g * h + (side - sc[5]) * g * l;
}

// Phi_n - Phi_o of a face for a level surface at height l
fn lg_step(rho_o: real, rho_n: real, ho: real, hn: real, l: real) -> real { return lg_potential(rho_n, hn, l) - lg_potential(rho_o, ho, l); }

// The gravity flux of every face (level_gravity_flux): zero on boundary faces, on faces between cells of equal
// density of which the owner is not cut, and where there is no level; else (Phi_n - Phi_o) |S|^2/(d.S) rAUf.  A
// level counts by how clearly the column of its cell is cut; between two cells of mostly water, or of mostly air, the
// rest is their force in that fluid, without a level.
// ia the cells' density, ib alpha, ic the levels (of the cut cells), id rAUf, ie how much the levels count; oa the flux.
@compute @workgroup_size(256)
fn k_lg_face(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (f >= p.ni) { oa[f] = real(0); return; }
    let o = own[f];
    let n = nbr[f];
    let ao = ib[o];
    let an = ib[n];
    let cut_o = lg_cut(ao);
    let cut_n = lg_cut(an);
    let ro = ia[o];
    let rn = ia[n];
    if (ro == rn && !cut_o) { oa[f] = real(0); return; }
    // the levels of the two and how much they count: nothing where a cell is not cut
    var lo = real(0);
    var ln = real(0);
    var wo = real(0);
    var wn = real(0);
    var k = real(0);
    if (cut_o) { lo = ic[o]; wo = ie[o]; k = k + real(1); }
    if (cut_n) { ln = ic[n]; wn = ie[n]; k = k + real(1); }
    let up = V(sc[0], sc[1], sc[2]);
    let ho = dotv(cc_at(o), up);
    let hn = dotv(cc_at(n), up);
    // the fluid that both cells are mostly made of
    let wet = ao > real(0.5) && an > real(0.5);
    let dry = ao < real(0.5) && an < real(0.5);
    let clear = max(wo, wn);
    var force = real(0);
    if (clear >= real(1) || (clear > real(0) && !(wet || dry))) {
        force = lg_step(ro, rn, ho, hn, (wo * lo + wn * ln) / (wo + wn));
    } else if (wet || dry) {
        if (k == real(0)) { oa[f] = real(0); return; }
        var fluid = sc[5];
        if (wet) { fluid = sc[4]; }
        force = (rn - fluid) * sc[3] * hn - (ro - fluid) * sc[3] * ho;
        if (clear > real(0)) {
            force = force + clear * (lg_step(ro, rn, ho, hn, (wo * lo + wn * ln) / (wo + wn)) - force);
        }
    } else if (k > real(0)) {
        force = lg_step(ro, rn, ho, hn, (lo + ln) / k);
    } else if ((ao - real(0.5)) * (an - real(0.5)) < real(0)) {
        let t = (real(0.5) - ao) / (an - ao);
        force = lg_step(ro, rn, ho, hn, ho + t * (hn - ho));
    } else {
        oa[f] = real(0);
        return;
    }
    let s = sf_at(f);
    let coef = dotv(s, s) / diffusion_ds(dl_at(f), s);
    oa[f] = force * coef * id[f];
}
