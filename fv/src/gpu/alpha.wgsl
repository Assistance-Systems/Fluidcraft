// Kernels of the phase-fraction transport on the device (vof/alpha.rs), and the mixture properties
// from the phase fraction (vof/inter.rs `Phases`).  Concatenated after fv.wgsl, simple.wgsl and turb.wgsl,
// so it uses the helpers of fv.wgsl (`gid`, `dotv`, `sf_at`, `bc_kind`, ...) and the roles of fvk.rs.
// The names here start with `a_` or `k_a_` so that they do not meet another file's.
//
// Roles as in fv.wgsl.  Every kernel of a sub-step reads the control block `ig` (or `oa` for the kernels
// that write it), real numbers:
//
//    0 dt of the flow step (from the host)         1 largest Courant number of the cells (before sub-cycling)
//    2 number of sub-steps n                        3 dt / n
//    4 smallest alpha     5 largest alpha           6 volume sum(alpha V)         7 net outflow through the boundary
//    8 sub-steps asked for (from the host)          9 AlphaSettings::max_courant (from the host)
//   10 AlphaSettings::max_sub_cycles (host)        11 1 for the divergent form (host)
//   12 Courant number at the free surface           13 largest Courant number of `k_a_co` alone
//
// A sub-step is encoded for a given index k (`p.i0`) and does nothing when k >= n: the host encodes the
// number of sub-steps it expects before it knows the Courant number, and what is left over costs only
// the launches.  No float atomics: a cell gathers its faces in increasing face order, the sums over cells and
// faces are trees of fixed shape (a workgroup of 256, then one workgroup over the partial sums).

var<workgroup> a_s0: array<real, 256>; // sum
var<workgroup> a_s1: array<real, 256>; // min
var<workgroup> a_s2: array<real, 256>; // max
var<workgroup> a_s3: array<real, 256>; // second sum

// reduce the four arrays at once (a_s0 and a_s3 by sum, a_s1 by min, a_s2 by max): the result is in [0]
fn a_reduce(l: u32) {
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l < s) {
            a_s0[l] = a_s0[l] + a_s0[l + s];
            a_s1[l] = min(a_s1[l], a_s1[l + s]);
            a_s2[l] = max(a_s2[l], a_s2[l + s]);
            a_s3[l] = a_s3[l] + a_s3[l + s];
        }
        workgroupBarrier();
    }
}

fn a_neutral(l: u32) {
    a_s0[l] = real(0);
    a_s1[l] = BIG;
    a_s2[l] = -BIG;
    a_s3[l] = real(0);
}

// the sum of a_s0 (the kernels that need no more than that do not pay for four arrays)
fn a_reduce_sum(l: u32) {
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l < s) { a_s0[l] = a_s0[l] + a_s0[l + s]; }
        workgroupBarrier();
    }
}

// the maximum of a_s2
fn a_reduce_max(l: u32) {
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l < s) { a_s2[l] = max(a_s2[l], a_s2[l + s]); }
        workgroupBarrier();
    }
}

// ---- the compressive face value (alpha::compressive) ----------------------------------------------

// the normalised face value from the donor's normalised value ad, the face Courant number c0 and
// the cosine of the angle between the surface normal and the donor-acceptor line; scheme 0 upwind,
// 1 HRIC, 2 CICSAM
fn a_compressive(scheme: u32, ad: real, c0: real, ct: real) -> real {
    if (!(ad >= real(0) && ad <= real(1)) || scheme == 0u) { return ad; }
    if (scheme == 1u) {
        var af = real(1);
        if (ad < real(0.5)) { af = real(2) * ad; }
        if (c0 >= real(0.3)) {
            if (c0 < real(0.7)) {
                af = ad + (af - ad) * (real(0.7) - c0) / real(0.4);
            } else {
                af = ad;
            }
        }
        let w = sqrt(max(ct, real(0)));
        return af * w + ad * (real(1) - w);
    }
    let c = clamp(c0, real(1e-12), real(1));
    let cbc = min(ad / c, real(1));
    let uq = min(c * ad + (real(1) - c) * (real(6) * ad + real(3)) / real(8), cbc);
    let g = min(ct * ct, real(1));
    return g * cbc + (real(1) - g) * uq;
}

// ---- Courant numbers --------------------------------------------------------------------------------

// The Courant numbers dt (sum of the outflow) / V of the cells (alpha::cell_courant) and the largest of
// each workgroup.  p.i0 = 1: also write the cells' numbers; p.i1 = 1: the maximum is of the larger of
// the outflow and the inflow number (the divergent flux).  ia flux, ig control (dt); oa the cells'
// numbers, ob the maxima of the workgroups.
@compute @workgroup_size(256)
fn k_a_co(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_s2[l.x] = real(0);
    if (c < p.n) {
        var oo = real(0);
        var oi = real(0);
        for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
            let f = cfc[k];
            let fl = ia[f];
            if (own[f] == c) {
                if (fl > real(0)) { oo = oo + fl; }
                if (fl < real(0)) { oi = oi - fl; }
            } else if (f < p.ni) {
                if (fl <= real(0)) { oo = oo - fl; }
                if (fl >= real(0)) { oi = oi + fl; }
            }
        }
        let dt = ig[0];
        let co = oo * dt / vol[c];
        var best = co;
        if (p.i1 == 1u) { best = max(co, oi * dt / vol[c]); }
        a_s2[l.x] = best;
        if (p.i0 == 1u) { oa[c] = co; }
    }
    a_reduce_max(l.x);
    if (l.x == 0u && grp * WG < p.n) { ob[grp] = a_s2[0]; }
}

// The Courant number of the cells at the free surface (alpha::interface_courant): the largest of each
// workgroup over the cells whose alpha is mixed or has a neighbour more than 0.01 away.
// ia flux, ib alpha, ig control (dt); oa the maxima of the workgroups.
@compute @workgroup_size(256)
fn k_a_ico(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_s2[l.x] = real(0);
    if (c < p.n) {
        var oo = real(0);
        let a = ib[c];
        var near = a > real(0.01) && a < real(0.99);
        for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
            let f = cfc[k];
            let fl = ia[f];
            if (own[f] == c) {
                if (fl > real(0)) { oo = oo + fl; }
            } else if (f < p.ni) {
                if (fl <= real(0)) { oo = oo - fl; }
            }
            if (f < p.ni) {
                if (abs(ib[own[f]] - ib[nbr[f]]) > real(0.01)) { near = true; }
            }
        }
        if (near) { a_s2[l.x] = oo * ig[0] / vol[c]; }
    }
    a_reduce_max(l.x);
    if (l.x == 0u && grp * WG < p.n) { oa[grp] = a_s2[0]; }
}

// The cells at the free surface as 1 (alpha::interface_cells), else 0.  ia alpha; oa flags.
@compute @workgroup_size(256)
fn k_a_near(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let a = ia[c];
    var near = a > real(0.01) && a < real(0.99);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (abs(ia[own[f]] - ia[nbr[f]]) > real(0.01)) { near = true; }
        }
    }
    oa[c] = select(real(0), real(1), near);
}

// The largest of p.i0 partial maxima into oa[p.i1] (one workgroup).  ia the maxima; oa the control block.
@compute @workgroup_size(256)
fn k_a_maxfin(@builtin(local_invocation_id) l: vec3<u32>) {
    var best = real(0);
    for (var k = l.x; k < p.i0; k = k + WG) { best = max(best, ia[k]); }
    a_s2[l.x] = best;
    a_reduce_max(l.x);
    if (l.x == 0u) { oa[p.i1] = a_s2[0]; }
}

// The largest Courant number of the flow step, and from it the number of sub-steps and the sub-step
// (the rule of advance_substeps and advance_divergent).  ia the maxima of the workgroups (p.i0 of
// them); oa the control block.
@compute @workgroup_size(256)
fn k_a_cofin(@builtin(local_invocation_id) l: vec3<u32>) {
    var best = real(0);
    for (var k = l.x; k < p.i0; k = k + WG) { best = max(best, ia[k]); }
    a_s2[l.x] = best;
    a_reduce_max(l.x);
    if (l.x == 0u) {
        let co = a_s2[0];
        let dt = oa[0];
        let subs = oa[8];
        let mc = oa[9];
        let maxs = oa[10];
        var n: real;
        if (oa[11] > real(0.5) || subs <= real(1)) {
            n = min(max(ceil(co / mc), real(1)), max(maxs, real(1)));
        } else {
            let forced = ceil(co / real(1));
            n = min(max(subs, forced), max(maxs, subs));
        }
        oa[1] = co;
        oa[2] = n;
        oa[3] = dt / n;
    }
}

// ---- the sub-step -----------------------------------------------------------------------------------

// The boundary values of the patches that are not fixed from the cell values (alpha.update_boundary
// without a gradient), for the scheme that has no gradient kernel.  p.i0 the sub-step.
// ia alpha, ic conditions, ig control; ob boundary values.
@compute @workgroup_size(256)
fn k_a_bnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    let f = p.ni + i;
    let kind = bc_kind(f);
    if (kind == K_FIXED) { return; }
    let c = own[f];
    if (kind == K_GRAD) {
        let s = sf_at(f);
        let nrm = scalev(s, real(1) / sqrt(dotv(s, s)));
        ob[i] = ia[c] + bc_grad(f) * dotv(dl_at(f), nrm);
    } else {
        ob[i] = ia[c];
    }
}

// The boundary values of the patches that are not fixed from the cell values (as `k_a_bnd`), written by
// the cell that owns the face, and the least-squares gradient of alpha with them: one kernel for
// `alpha.update_boundary(m, None)` and `grad::least_squares`.  p.i0 the sub-step.
// ia alpha, ic conditions, ig control; ob boundary values (read and written), oa gradient.
@compute @workgroup_size(256)
fn k_a_grad(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    var a: array<real, 9>;
    var b: array<real, 3>;
    let vc = ia[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        var d: V;
        var dphi: real;
        if (f < p.ni) {
            let dd = dl_at(f);
            if (own[f] == c) {
                d = dd;
                dphi = ia[nbr[f]] - vc;
            } else {
                d = negv(dd);
                dphi = ia[own[f]] - vc;
            }
        } else {
            // the boundary value (update_boundary), then the gradient's use of it
            var bv = ob[f - p.ni];
            let kind = bc_kind(f);
            if (kind != K_FIXED) {
                if (kind == K_GRAD) {
                    let s0 = sf_at(f);
                    let nrm0 = scalev(s0, real(1) / sqrt(dotv(s0, s0)));
                    bv = vc + bc_grad(f) * dotv(dl_at(f), nrm0);
                } else {
                    bv = vc;
                }
                ob[f - p.ni] = bv;
            }
            if (kind == K_EMPTY) {
                // no variation across the thickness of a 2D mesh: d phi / dn = 0
                let s = sf_at(f);
                let l = sqrt(dotv(s, s));
                let nrm = V(s.x / l, s.y / l, s.z / l);
                let dd = dl_at(f);
                let dd2 = dotv(dd, dd);
                let w = real(1) / dd2;
                a[0] = a[0] + w * nrm.x * nrm.x * dd2;
                a[1] = a[1] + w * nrm.x * nrm.y * dd2;
                a[2] = a[2] + w * nrm.x * nrm.z * dd2;
                a[3] = a[3] + w * nrm.y * nrm.x * dd2;
                a[4] = a[4] + w * nrm.y * nrm.y * dd2;
                a[5] = a[5] + w * nrm.y * nrm.z * dd2;
                a[6] = a[6] + w * nrm.z * nrm.x * dd2;
                a[7] = a[7] + w * nrm.z * nrm.y * dd2;
                a[8] = a[8] + w * nrm.z * nrm.z * dd2;
                continue;
            }
            d = dl_at(f);
            dphi = bv - vc;
        }
        let w = real(1) / dotv(d, d);
        a[0] = a[0] + w * d.x * d.x;
        a[1] = a[1] + w * d.x * d.y;
        a[2] = a[2] + w * d.x * d.z;
        a[3] = a[3] + w * d.y * d.x;
        a[4] = a[4] + w * d.y * d.y;
        a[5] = a[5] + w * d.y * d.z;
        a[6] = a[6] + w * d.z * d.x;
        a[7] = a[7] + w * d.z * d.y;
        a[8] = a[8] + w * d.z * d.z;
        b[0] = b[0] + w * d.x * dphi;
        b[1] = b[1] + w * d.y * dphi;
        b[2] = b[2] + w * d.z * dphi;
    }
    let r = solve3(a, b);
    oa[c] = r.x;
    oa[p.nc + c] = r.y;
    oa[2u * p.nc + c] = r.z;
}

// That gradient in the cells of crushed stacks, after `k_a_grad` (see `k_grad_by_faces`).  own, nbr, cst, cfc;
// p.i0 the sub-step.  ia alpha, ib boundary values, ig control, ih the list, p.i1 numbers for each cell; oa gradient.
@compute @workgroup_size(256)
fn k_a_grad_by_faces(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    var at = i * p.i1;
    let c = whole(ih[at], ih[at + 1u]);
    at = at + 2u;
    let vc = ia[c];
    var r = V(real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        var x: real;
        if (f >= p.ni) {
            x = ib[f - p.ni] - vc;
        } else if (own[f] == c) {
            x = ia[nbr[f]] - vc;
        } else {
            x = ia[own[f]] - vc;
        }
        r = V(r.x + ih[at] * x, r.y + ih[at + 1u] * x, r.z + ih[at + 2u] * x);
        at = at + 3u;
    }
    oa[c] = r.x;
    oa[p.nc + c] = r.y;
    oa[2u * p.nc + c] = r.z;
}

// The low-order (upwind) flux and the antidiffusive correction of every face, positive out of the owner.
// On an inner face the correction is flux (compressive face value - donor value); on a boundary face
// the second array holds the value of alpha that flows in, clamped to [0, 1], or -1 where nothing
// flows in or the patch is empty (what the limiter needs of the boundary).
// p.i0 the sub-step, p.i1 the scheme (0 upwind, 1 HRIC, 2 CICSAM).
// ia alpha, ib boundary alpha, ic conditions, id flux, ie gradient, ig control; oa low-order flux,
// ob antidiffusive flux.
@compute @workgroup_size(256)
fn k_a_face(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    let fl = id[f];
    if (f >= p.ni) {
        var low = real(0);
        var inflow = real(-1);
        if (bc_kind(f) != K_EMPTY) {
            if (fl > real(0)) {
                low = fl * ia[own[f]];
            } else {
                let bv = clamp(ib[f - p.ni], real(0), real(1));
                low = fl * bv;
                if (fl < real(0)) { inflow = bv; }
            }
        }
        oa[f] = low;
        ob[f] = inflow;
        return;
    }
    if (fl == real(0)) {
        oa[f] = real(0);
        ob[f] = real(0);
        return;
    }
    var d = nbr[f];
    var acc = own[f];
    if (fl > real(0)) {
        d = own[f];
        acc = nbr[f];
    }
    let ad0 = ia[d];
    oa[f] = fl * ad0;
    if (p.i1 == 0u) {
        ob[f] = real(0);
        return;
    }
    let dv = subv(cc_at(acc), cc_at(d));
    let gd = gr_at(d);
    let au = clamp(ia[acc] - real(2) * dotv(dv, gd), real(0), real(1));
    let den = ia[acc] - au;
    if (abs(den) < real(1e-9)) {
        ob[f] = real(0);
        return;
    }
    let ad = (ad0 - au) / den;
    let c = abs(fl) * ig[3] / vol[d];
    let gn = sqrt(dotv(gd, gd));
    var ct = real(0);
    if (gn > TINY) { ct = abs(dotv(gd, dv) / (gn * sqrt(dotv(dv, dv)))); }
    let af = a_compressive(p.i1, ad, c, ct);
    let face = au + af * den;
    ob[f] = fl * (face - ad0);
}

// The cells' values after the low-order step: alpha - dt/V (net outflow of the low-order flux); with
// p.i1 = 1 the divergent form alpha - dt/V (net - alpha div F).  p.i0 the sub-step.
// ia low-order flux, ib alpha, id flux, ig control; oa the low-order values.
@compute @workgroup_size(256)
fn k_a_pre(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    var net = real(0);
    var dv = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (own[f] == c) {
            net = net + ia[f];
            if (p.i1 == 1u) { dv = dv + id[f]; }
        } else if (f < p.ni) {
            net = net - ia[f];
            if (p.i1 == 1u) { dv = dv - id[f]; }
        }
    }
    let a = ib[c];
    let r = ig[3] / vol[c];
    if (p.i1 == 1u) {
        oa[c] = a - r * (net - a * dv);
    } else {
        oa[c] = a - r * net;
    }
}

// Zalesak's limiter: the factors R+ and R- of every cell, from the range its neighbours (and the
// inflow boundary values) allow and the sums of the antidiffusive fluxes into and out of it.
// p.i0 the sub-step.  ia alpha, ib low-order values, ic antidiffusive flux (and the inflow values on the
// boundary faces), ig control; oa R+, ob R-.
@compute @workgroup_size(256)
fn k_a_lim(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    let t = ib[c];
    var hi = max(ia[c], t);
    var lo = min(ia[c], t);
    var pp = real(0);
    var pm = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni) {
            let bv = ic[f];
            if (bv >= real(0)) {
                hi = max(hi, bv);
                lo = min(lo, bv);
            }
            continue;
        }
        var o = own[f];
        if (own[f] == c) { o = nbr[f]; }
        hi = max(hi, max(ia[o], ib[o]));
        lo = min(lo, min(ia[o], ib[o]));
        let x = ic[f];
        if (own[f] == c) {
            if (x > real(0)) { pm = pm + x; } else { pp = pp - x; }
        } else if (x > real(0)) {
            pp = pp + x;
        } else {
            pm = pm - x;
        }
    }
    var rp = real(0);
    var rm = real(0);
    if (pp > TINY) { rp = min(max(min(hi, real(1)) - t, real(0)) * vol[c] / ig[3] / pp, real(1)); }
    if (pm > TINY) { rm = min(max(t - max(lo, real(0)), real(0)) * vol[c] / ig[3] / pm, real(1)); }
    oa[c] = rp;
    ob[c] = rm;
}

// The face flux of alpha of the sub-step: the low-order flux plus the limited antidiffusive flux (p.i1 = 1:
// limited by the factors of the cells it joins; 0: not limited), written over the low-order flux; the mean
// over the sub-steps of it (the second array); the sum over the boundary faces times the sub-step, kept
// per workgroup (the third array) for the workgroups that have boundary faces (the faces are in the order of
// the mesh: the boundary faces are the last ones; p.i2 is the first workgroup that has one).
// p.i0 the sub-step.
// ia antidiffusive flux, ib R+, ic R-, ig control; oa low-order flux (becomes the total), ob mean flux,
// oc outflow per workgroup.
@compute @workgroup_size(256)
fn k_a_total(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let f = grp * WG + l.x;
    let nsub = ig[2];
    let on = real(p.i0) < nsub;
    var v = real(0);
    if (on && f < p.n) {
        var t = oa[f];
        if (f < p.ni) {
            let x = ia[f];
            var kk = real(1);
            if (p.i1 == 1u) {
                let po = own[f];
                let nn = nbr[f];
                if (x > real(0)) { kk = min(ic[po], ib[nn]); } else { kk = min(ib[po], ic[nn]); }
            }
            t = t + kk * x;
            oa[f] = t;
        } else {
            v = t;
        }
        let w = t / nsub;
        if (p.i0 == 0u) { ob[f] = w; } else { ob[f] = ob[f] + w; }
    }
    // the workgroups with boundary faces add them up (a uniform branch: it depends on the workgroup only)
    if (grp >= p.i2) {
        a_s0[l.x] = v;
        a_reduce_sum(l.x);
        if (l.x == 0u && on) {
            let s = a_s0[0] * ig[3];
            if (p.i0 == 0u) { oc[grp] = s; } else { oc[grp] = oc[grp] + s; }
        }
    }
}

// The new alpha: alpha - dt/V (net outflow of the total flux), in place; with p.i1 = 1 the divergent form,
// and the volume alpha div F dt that the compensation put in, summed over the sub-steps.  p.i0 the
// sub-step.  ia total flux, id flux, ig control; oa alpha, ob compensation.
@compute @workgroup_size(256)
fn k_a_upd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    var net = real(0);
    var dv = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (own[f] == c) {
            net = net + ia[f];
            if (p.i1 == 1u) { dv = dv + id[f]; }
        } else if (f < p.ni) {
            net = net - ia[f];
            if (p.i1 == 1u) { dv = dv - id[f]; }
        }
    }
    let x = oa[c];
    let dts = ig[3];
    let r = dts / vol[c];
    if (p.i1 == 1u) {
        let comp = x * dv * dts;
        if (p.i0 == 0u) { ob[c] = comp; } else { ob[c] = ob[c] + comp; }
        oa[c] = x - r * (net - x * dv);
    } else {
        oa[c] = x - r * net;
    }
}

// ---- statistics ---------------------------------------------------------------------------------------

// The smallest and largest alpha and the volume sum(alpha V) of each workgroup, in three planes of p.i0
// workgroups.  ia alpha; oa the partial results.
@compute @workgroup_size(256)
fn k_a_stat(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_neutral(l.x);
    if (c < p.n) {
        let a = ia[c];
        a_s0[l.x] = a * vol[c];
        a_s1[l.x] = a;
        a_s2[l.x] = a;
    }
    a_reduce(l.x);
    if (l.x == 0u && grp * WG < p.n) {
        oa[grp] = a_s1[0];
        oa[p.i0 + grp] = a_s2[0];
        oa[2u * p.i0 + grp] = a_s0[0];
    }
}

// The statistics of the step into the control block: the minimum, maximum and volume of alpha from the p.i0
// partial results of `k_a_stat`, and the net outflow from the sums of the boundary faces of the workgroups p.i2 to p.i1 - 1.
// ia the partial results, ib the outflows of the workgroups; oa the control block.
@compute @workgroup_size(256)
fn k_a_statfin(@builtin(local_invocation_id) l: vec3<u32>) {
    a_neutral(l.x);
    for (var k = l.x; k < p.i0; k = k + WG) {
        a_s1[l.x] = min(a_s1[l.x], ia[k]);
        a_s2[l.x] = max(a_s2[l.x], ia[p.i0 + k]);
        a_s0[l.x] = a_s0[l.x] + ia[2u * p.i0 + k];
    }
    for (var k = p.i2 + l.x; k < p.i1; k = k + WG) { a_s3[l.x] = a_s3[l.x] + ib[k]; }
    a_reduce(l.x);
    if (l.x == 0u) {
        oa[4] = a_s1[0];
        oa[5] = a_s2[0];
        oa[6] = a_s0[0];
        oa[7] = a_s3[0];
    }
}

// ---- the mixture ----------------------------------------------------------------------------------------

// The mixture density and viscosity of every cell from alpha (Phases::rho, Phases::mu: alpha clamped to
// [0, 1], linear in alpha); with p.i0 = 1 the viscosity also takes the eddy viscosity, mu + rho nu_t.
// ia alpha, ib eddy viscosity (p.i0 = 1); sc [rho water, rho air, mu water, mu air]; oa density, ob viscosity.
@compute @workgroup_size(256)
fn k_a_mix_cells(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let a = clamp(ia[c], real(0), real(1));
    let rho = a * sc[0] + (real(1) - a) * sc[1];
    var mu = a * sc[2] + (real(1) - a) * sc[3];
    if (p.i0 == 1u) { mu = mu + rho * ib[c]; }
    oa[c] = rho;
    ob[c] = mu;
}

// The mixture density and viscosity of every face: the cells' values interpolated linearly on an inner
// face, the mixture of the boundary value of alpha on a boundary face.
// ia density of the cells, ib boundary alpha, ic viscosity of the cells; sc as above; oa face density,
// ob face viscosity.
@compute @workgroup_size(256)
fn k_a_mix_faces(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (f < p.ni) {
        let w = wt[f];
        oa[f] = w * ia[own[f]] + (real(1) - w) * ia[nbr[f]];
        ob[f] = w * ic[own[f]] + (real(1) - w) * ic[nbr[f]];
    } else {
        let a = clamp(ib[f - p.ni], real(0), real(1));
        oa[f] = a * sc[0] + (real(1) - a) * sc[1];
        ob[f] = a * sc[2] + (real(1) - a) * sc[3];
    }
}

// The mass flux of the momentum equation from the volume flux and the alpha flux:
// rho_air F + (rho_water - rho_air) F_alpha.  ia volume flux, ib alpha flux; sc [rho water, rho air];
// oa mass flux.
@compute @workgroup_size(256)
fn k_a_rho_flux(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = sc[1] * ia[f] + (sc[0] - sc[1]) * ib[f];
}
