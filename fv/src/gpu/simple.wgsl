// Kernels of the SIMPLEC iteration on the device (GpuSimple), after the operators of fv.wgsl, whose
// head (precision, roles, the parameter block, helpers) is in front of this source.
//
// Role convention as in fv.wgsl; the inputs `ih` .. `il` and the outputs `og`, `oh`, `oi` are the
// additional roles these kernels need. The arithmetic is written in the order of `Simple::iterate`.

// b.source - vol * gp[component]: the right-hand side of a momentum equation.
// vol; ia source; ie gp (3 planes of nc), p.i0 the component; oa out. One thread per cell.
@compute @workgroup_size(256)
fn k_bsrc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c] - vol[c] * ie[p.i0 * p.nc + c];
}

// The largest and the smallest diagonal of the velocity components' momentum matrices: beside a symmetry plane or a slip
// wall they differ, and the pressure equation has one coefficient for all components (`Simple::iterate`).
// ia, ib, ic the diagonals (a 2D mesh's second one twice); oa the largest, ob the smallest. One thread per cell.
@compute @workgroup_size(256)
fn k_diag_span(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = max(max(ia[c], ib[c]), ic[c]);
    ob[c] = min(min(ia[c], ib[c]), ic[c]);
}

// The SIMPLEC coefficients from the first momentum matrix and the components' diagonals: h1 = -(sum of the off-diagonal
// entries of the row), r_a = V / most, r_at = V / max(least - h1, 1e-30 least); oa r_at, ob r_a - r_at.
// own, nbr, cst, cfc, vol; ia upper, ib lower, ic the largest diagonal, id the smallest.
@compute @workgroup_size(256)
fn k_ratat(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var h1 = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) {
                h1 = h1 - ia[f];
            } else {
                h1 = h1 - ib[f];
            }
        }
    }
    let r_a = vol[c] / ic[c];
    let r_at = vol[c] / max(id[c] - h1, real(1e-30) * id[c]);
    oa[c] = r_at;
    ob[c] = r_a - r_at;
}

// HbyA of one component: (source - sum of the off-diagonal entries times the new velocity
// + (most - a_P) times the new velocity) / most - (r_a - r_at) gp.   own, nbr, cst, cfc; ia source, ib upper, ic lower,
// id diag, ie the new velocity, ig r_a - r_at, ih gp (3 planes of nc), ii the largest diagonal of the components,
// p.i0 the component; oa out.
@compute @workgroup_size(256)
fn k_hbya(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var h = ia[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) {
                h = h - ib[f] * ie[nbr[f]];
            } else {
                h = h - ic[f] * ie[own[f]];
            }
        }
    }
    oa[c] = (h + (ii[c] - id[c]) * ie[c]) / ii[c] - ig[c] * ih[p.i0 * p.nc + c];
}

// The boundary values of HbyA's field: those of the velocity, shifted by the change of the owner
// cell's value where the patch is not fixed (a fixed or empty patch keeps them).
// own, fpat; ia HbyA, ib the new velocity, ic its conditions, id its boundary values; oa out.
// One thread per boundary face.
@compute @workgroup_size(256)
fn k_shift_bnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let kind = bc_kind(f);
    if (kind == K_FIXED || kind == K_EMPTY) {
        oa[i] = id[i];
    } else {
        let c = own[f];
        oa[i] = id[i] + (ia[c] - ib[c]);
    }
}

// One component of the face velocity of Rhie-Chow's HbyA, written to plane p.i0 of the face vector:
// on an inner face the linear interpolation of the cells' values, each extrapolated to the face
// with its gradient (so that linear fields are exact on skewed faces); on a boundary face the
// boundary value, 0 on a closed (symmetry) face and on an empty patch. p.i1 = 1: the component is not
// solved (a 2D mesh's z), its inner face values are 0.
// own, nbr, fpat, wt, cc, fc, fcn; ia HbyA, ib boundary values, ic conditions, id 1 on the closed faces
// (one per boundary face), ie the gradient of the field (3 planes of nc); oa out (3 planes of nf).
@compute @workgroup_size(256)
fn k_flux_vf(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var v = real(0);
    if (f < p.ni) {
        if (p.i1 == 0u) {
            let pc = own[f];
            let q = nbr[f];
            let w = wt[f];
            let xp = fc_at(f);
            let xn = fcv_at(f, q);
            let gp = V(ie[pc], ie[p.nc + pc], ie[2u * p.nc + pc]);
            let gq = V(ie[q], ie[p.nc + q], ie[2u * p.nc + q]);
            let ep = dotv(gp, subv(xp, cc_at(pc)));
            let en = dotv(gq, subv(xn, cc_at(q)));
            v = w * (ia[pc] + ep) + (real(1) - w) * (ia[q] + en);
        }
    } else {
        let closed = id[f - p.ni] != real(0) || bc_kind(f) == K_EMPTY;
        if (!closed) { v = ib[f - p.ni]; }
    }
    oa[p.i0 * p.nf + f] = v;
}

// oa -= ia (one thread per item).
@compute @workgroup_size(256)
fn k_sub(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = oa[i] - ia[i];
}

// Pin the level of a pressure without a fixed value in cell 0: source += diag p_old, diag *= 2. With p.i0 = 1 only the
// diagonal is doubled and with p.i0 = 2 only the source is changed, with the diagonal of the pinned matrix (twice the
// unpinned one: the product is the same as the first form's), so the two halves can be made apart.
// ia p_old; oa source; ob diag. One thread.
@compute @workgroup_size(256)
fn k_pin(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= 1u) { return; }
    if (p.i0 == 2u) {
        oa[0] = oa[0] + ob[0] * real(0.5) * ia[0];
        return;
    }
    if (p.i0 == 0u) {
        oa[0] = oa[0] + ob[0] * ia[0];
    }
    ob[0] = ob[0] * real(2);
}

// The corrected face flux: HbyA's flux less the pressure's, 0 on the closed faces.
// ia HbyA's flux, ib the pressure's, ic 1 on the closed faces (one per boundary face); oa flux.
@compute @workgroup_size(256)
fn k_flux_corr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var v = ia[f] - ib[f];
    if (f >= p.ni && ic[f - p.ni] != real(0)) { v = real(0); }
    oa[f] = v;
}

// Pressure under-relaxation: p = p_old + alpha (p - p_old).  ia p_old; oa p; sc[0] alpha.
@compute @workgroup_size(256)
fn k_prelax(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c] + sc[0] * (oa[c] - ia[c]);
}

// The velocity from HbyA and the new pressure gradient: u = HbyA - r_at gp.
// ia HbyA, ib r_at, ie gp (3 planes of nc), p.i0 the component; oa u.
@compute @workgroup_size(256)
fn k_ucorr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c] - ib[c] * ie[p.i0 * p.nc + c];
}

// ---- sums of absolute values (the continuity residual) -------------------------------------------
//
// Two passes with a fixed shape (a tree over each workgroup of 256, then one workgroup over the
// partial sums), so that the sum does not depend on the scheduling.

var<workgroup> shared_sum: array<real, 256>;

fn tree_sum(l: u32) -> real {
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l < s) { shared_sum[l] = shared_sum[l] + shared_sum[l + s]; }
        workgroupBarrier();
    }
    return shared_sum[0];
}

// oa[group] = sum of |ia[i]| over the group's 256 items (i < p.n).
@compute @workgroup_size(256)
fn k_red_abs(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let i = grp * WG + l.x;
    var v = real(0);
    if (i < p.n) { v = abs(ia[i]); }
    shared_sum[l.x] = v;
    let s = tree_sum(l.x);
    if (l.x == 0u && grp * WG < p.n) { oa[grp] = s; }
}

// oa[p.i0] = sum of ia[0 .. p.i1], by one workgroup (dispatched over 256 threads).
@compute @workgroup_size(256)
fn k_red_fin(@builtin(local_invocation_id) l: vec3<u32>) {
    var v = real(0);
    for (var k = l.x; k < p.i1; k = k + WG) { v = v + ia[k]; }
    shared_sum[l.x] = v;
    let s = tree_sum(l.x);
    if (l.x == 0u) { oa[p.i0] = s; }
}

// ---- transient runs -------------------------------------------------------------------------------

// The diagonal the old time levels' part of HbyA is carried on the faces with (`Simple::old_share`): the largest of the momentum
// matrices' diagonals, in which what flows and diffuses through the cell counts by one over the life of the fluxes' surplus.
// vol; ia the largest diagonal (the time term and the relaxation in it), ib that life in every cell, ic the density ratio of a gas
// (p.i0 = 1, else not read); sc[0] the relaxation, sc[1] c0/dt; oa out. One thread per cell.
@compute @workgroup_size(256)
fn k_old_diag(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var inertia = sc[1] * vol[c];
    if (p.i0 == 1u) { inertia = inertia * ic[c]; }
    let through = max(sc[0] * ia[c] - inertia, real(0));
    oa[c] = (inertia + through / ib[c]) / sc[0];
}

// The coefficient of the transient Rhie-Chow term in the cells, V / a / dt, with the diagonal a of k_old_diag;
// `Simple::iterate` interpolates it to the faces. vol; ia that diagonal; sc[0] dt; oa out. One thread per cell.
@compute @workgroup_size(256)
fn k_rdt(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = vol[c] / ia[c] / sc[0];
}

// One time level's share of the flux of HbyA, carried on the inner faces with the old flux instead
// of the interpolated old velocity: oa += c coef (F_old - F(u_old)) with c = sc[0]. ia the face
// coefficient (r_a / dt interpolated), ib the old flux, ic the flux of the old velocity (gradient
// corrected, as HbyA's); oa the flux of HbyA. One thread per inner face (p.n = n_internal).
@compute @workgroup_size(256)
fn k_rc_add(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = oa[f] + sc[0] * ia[f] * (ib[f] - ic[f]);
}

// What the latest fluxes have over the flux of the latest velocity on the inner faces, times the share c = sc[0] of
// that velocity which the relaxation puts into HbyA (`Simple::iterate`: "relaxed"): oa = c (F - F(u)). ib the flux, ic the
// flux of the velocity (gradient corrected, as HbyA's). One thread per inner face (p.n = n_internal).
@compute @workgroup_size(256)
fn k_relaxed(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = sc[0] * (ib[f] - ic[f]);
}

// oa += ia (one thread per item).
@compute @workgroup_size(256)
fn k_add(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = oa[i] + ia[i];
}

// The pressure's coefficient on the lopsided inner faces (`pressure_coefficient`): the resistances of the two cells'
// shares of the way one after the other. own, nbr, wt; ia r_at; oa r_at_f. One thread per inner face.
@compute @workgroup_size(256)
fn k_lopsided(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let w = wt[f];
    if (!lopsided(w)) { return; }
    oa[f] = real(1) / ((real(1) - w) / ia[own[f]] + w / ia[nbr[f]]);
}

// The flux of HbyA through the inner faces beside the cells of crushed stacks (`beside_crushed`): that of the cells'
// velocities HbyA - r_at grad p, and what the pressure equation takes out for the pressure it starts from. own, nbr, wt,
// sf; ia r_at, ib, ic, id HbyA, ie the pressure gradient, ih the pressure's flux with that gradient; ig the list, a
// face's number for each thread; oa the flux of HbyA.
@compute @workgroup_size(256)
fn k_beside_crushed(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = whole(ig[2u * i], ig[2u * i + 1u]);
    let w = wt[f];
    let v = real(1) - w;
    let a = own[f];
    let b = nbr[f];
    let ga = gr_at(a);
    let gb = gr_at(b);
    let u = V(w * (ib[a] - ia[a] * ga.x) + v * (ib[b] - ia[b] * gb.x),
              w * (ic[a] - ia[a] * ga.y) + v * (ic[b] - ia[b] * gb.y),
              w * (id[a] - ia[a] * ga.z) + v * (id[b] - ia[b] * gb.z));
    oa[f] = dotv(u, sf_at(f)) + ih[f];
}

// The Courant number of every cell, 0.5 sum |F| dt / V over its faces in increasing face order
// (Simple::courant_stats): own, cst, cfc, vol; ia flux; sc[0] dt; oa out.
@compute @workgroup_size(256)
fn k_courant(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        s = s + abs(ia[cfc[k]]);
    }
    oa[c] = real(0.5) * s * sc[0] / vol[c];
}

// oa[group] = largest ia[i] over the group's 256 items (i < p.n; the numbers are not negative).
@compute @workgroup_size(256)
fn k_red_max(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let i = grp * WG + l.x;
    var v = real(0);
    if (i < p.n) { v = ia[i]; }
    shared_sum[l.x] = v;
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l.x < s) { shared_sum[l.x] = max(shared_sum[l.x], shared_sum[l.x + s]); }
        workgroupBarrier();
    }
    if (l.x == 0u && grp * WG < p.n) { oa[grp] = shared_sum[0]; }
}

// oa[p.i0] = largest of ia[0 .. p.i1], by one workgroup (dispatched over 256 threads).
@compute @workgroup_size(256)
fn k_red_maxfin(@builtin(local_invocation_id) l: vec3<u32>) {
    var v = real(0);
    for (var k = l.x; k < p.i1; k = k + WG) { v = max(v, ia[k]); }
    shared_sum[l.x] = v;
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l.x < s) { shared_sum[l.x] = max(shared_sum[l.x], shared_sum[l.x + s]); }
        workgroupBarrier();
    }
    if (l.x == 0u) { oa[p.i0] = shared_sum[0]; }
}
