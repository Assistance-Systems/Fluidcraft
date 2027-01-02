// How far a steady run goes in an iteration (simple/steady.rs), what a narrow and a wide cell have of the pressure equation's coefficient on the face between
// them (simple/coefficient.rs), and how HbyA goes to the faces of cells with few sides and of layers that bend (simple/parts.rs).

// What holds the fluid of a cell back in an iteration of a steady run (Simple::hold).  vol; ia the size of the cells, ib a gas's density (p.i0 = 1,
// else not read), ie the pressure's force, p.i1 how many components are solved; oa.
@compute @workgroup_size(256)
fn k_hold(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var r = real(1);
    if (p.i0 == 1u) { r = ib[c]; }
    var push = gr_at(c);
    if (p.i1 < 3u) { push.z = real(0); }
    oa[c] = vol[c] * sqrt(r * sqrt(dotv(push, push)) / (real(2) * ia[c]));
}

// implicit under-relaxation with factor sc[0], or by what holds a cell back where that is more (LduMatrix::relax_held).
// ia upper, ib lower, ic old values, id the hold (p.i1 = 1, else not read); oa diag, ob source, oc what the diagonal got (plane p.i0).
@compute @workgroup_size(256)
fn k_relax_held(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var off = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) { off = off + abs(ia[f]); } else { off = off + abs(ib[f]); }
        }
    }
    let d0 = oa[c];
    let least = max(abs(d0), off);
    var d = least / sc[0];
    if (p.i1 == 1u) { d = max(d, least + id[c]); }
    ob[c] = ob[c] + (d - d0) * ic[c];
    oc[p.i0 * p.nc + c] = d - d0;
    oa[c] = d;
}

// What the owner has of the pressure equation's coefficient on the inner faces (simple::coefficient::owners_part).  own, wt; ia r_at, ib the coefficient on
// the faces; oa.
@compute @workgroup_size(256)
fn k_owners_part(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = (real(1) - wt[f]) * ia[own[f]] / ib[f];
}

// How much less the push of the pressure in component p.i0 of HbyA rises by from cell c over the inner face f with one coefficient for both of its cells,
// where they are about as thick as each other (simple::coefficient::without_the_change).  ia r_at, ie the slope of the pressure that pushes.
fn change_over(f: u32, c: u32) -> real {
    var o = own[f];
    if (o == c) { o = nbr[f]; }
    let at = p.i0 * p.nc;
    let longer = max(wt[f], real(1) - wt[f]);
    let alike = min((UNLIKE - longer / max(real(1) - longer, TINY)) / (UNLIKE - ALIKE), real(1));
    if (!(alike > real(0))) { return real(0); }
    return alike * (ia[c] - ia[o]) / (ia[c] + ia[o]) * (ia[c] * ie[at + c] + ia[o] * ie[at + o]);
}

// The slopes of HbyA's component p.i0 with one coefficient for both cells of every face, in all cells but those of crushed stacks.  own, nbr, wt, cst, cfc, mrk;
// ia and ie as above, id the weighted differences (3 planes of nf), ig the inverse matrices (6 planes of nc); oa the slopes, added to.
@compute @workgroup_size(256)
fn k_without_change(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if ((mrk[c] & BY_FACES) != 0u) { return; }
    var b = V(real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni) { continue; }
        // (towards the neighbour, or back)
        var x = change_over(f, c);
        if (own[f] != c) { x = -x; }
        b = V(b.x + id[f] * x, b.y + id[p.nf + f] * x, b.z + id[2u * p.nf + f] * x);
    }
    let n = p.nc;
    oa[c] = oa[c] + (ig[c] * b.x + ig[n + c] * b.y + ig[2u * n + c] * b.z);
    oa[n + c] = oa[n + c] + (ig[n + c] * b.x + ig[3u * n + c] * b.y + ig[4u * n + c] * b.z);
    oa[2u * n + c] = oa[2u * n + c] + (ig[2u * n + c] * b.x + ig[4u * n + c] * b.y + ig[5u * n + c] * b.z);
}

// The same in the cells of crushed stacks, with the vectors of k_grad_by_faces: ig the list, p.i1 numbers for each cell.
@compute @workgroup_size(256)
fn k_without_change_by_faces(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    var at = i * p.i1;
    let c = whole(ig[at], ig[at + 1u]);
    at = at + 2u;
    var r = V(oa[c], oa[p.nc + c], oa[2u * p.nc + c]);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let x = change_over(f, c);
            r = V(r.x + ig[at] * x, r.y + ig[at + 1u] * x, r.z + ig[at + 2u] * x);
        }
        at = at + 3u;
    }
    oa[c] = r.x;
    oa[p.nc + c] = r.y;
    oa[2u * p.nc + c] = r.z;
}

// What HbyA has on the boundary over the cell behind it, per area of the face, where the speed is given or nothing goes through
// (Simple::across_given_sides).  own, sf; ia r_at, ib what the pressure has there of its own, ic the way across the cell times the area (0 where
// the rule does not hold), ie the pressure's force; oa. One thread per boundary face.
@compute @workgroup_size(256)
fn k_across(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    let f = p.ni + b;
    let far = ic[b];
    if (far <= real(0)) {
        oa[b] = real(0);
        return;
    }
    let s = sf_at(f);
    let c = own[f];
    oa[b] = ia[c] * (ib[b] / far - dotv(gr_at(c), s) / dotv(s, s));
}

// The velocity in the cells behind the faces of the boundary.  own; ia component p.i0; oa three planes. One thread per boundary face.
@compute @workgroup_size(256)
fn k_behind_sides(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    oa[p.i0 * p.n + b] = ia[own[p.ni + b]];
}

// The boundary values that the slopes of HbyA, or of a velocity from before, are made with: they lie over the cell behind them by what the new velocity
// has there, and by `across` (p.i1 = 1, else not read). For a velocity of a time level before it is the velocity that the iteration started from which counts
// where a value is given (p.i2 = 1, else not read).
// own, fpat, sf; ia HbyA, ib the new velocity, ic its conditions, id its boundary values, ie across, ig what k_behind_sides gives, p.i0 the component; oa. One
// thread per boundary face.
@compute @workgroup_size(256)
fn k_shift_sides(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    let f = p.ni + b;
    if (bc_kind(f) == K_EMPTY) {
        oa[b] = id[b];
        return;
    }
    let c = own[f];
    var now = ib[c];
    if (p.i2 == 1u && bc_kind(f) == K_FIXED) { now = ig[p.i0 * p.n + b]; }
    var v = id[b] + (ia[c] - now);
    if (p.i1 == 1u) { v = v + ie[b] * sf_part(f, p.i0); }
    oa[b] = v;
}

// Put the given values back where the velocity has one, for the flux.  fpat; ic conditions, id the velocity's boundary values; oa. One thread per
// boundary face.
@compute @workgroup_size(256)
fn k_given_sides(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    if (bc_kind(p.ni + b) == K_FIXED) { oa[b] = id[b]; }
}

// ---- HbyA by its parts ---------------------------------------------------------------------------
//
// These put a flux together component by component. p.i0 is the component and p.i4 = 1 says that the mesh has layers that bend. The two cells of a face
// count by their shares of the way (simple/coefficient.rs). Where a layer goes over a sharp edge (grad::edges) each of them has its whole flux instead, in an array of
// its own of two planes, and k_parts_over_edges puts out what the side that the stream comes from sends.

// whether a velocity goes to inner face f with the slopes that are held in the cells that overreach, and HbyA by its parts
fn by_parts(f: u32) -> bool {
    let a = own[f];
    let b = nbr[f];
    if (((mrk[a] | mrk[b]) & FEW_SIDES) != 0u) { return true; }
    return p.i4 == 1u && (is_side(f, a) || is_side(f, b));
}

// whether a layer goes over a sharp edge through inner face f
fn parts_over_edge(f: u32) -> bool {
    if (p.i4 != 1u) { return false; }
    return over_edge(f);
}

// What the slopes ie add to the flux through these faces, from the owner and from the neighbour, times the plane p.i1 of the cells' shares ia (p.i3 = 1:
// all of it).  p.i2 = 0: added to oa, or over an edge to ob; 1: put in the first and the second plane of oa (of inner faces); 2: added there.  One thread per
// inner face.
@compute @workgroup_size(256)
fn k_parts_slopes(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var mine = real(0);
    var theirs = real(0);
    let apart = parts_over_edge(f);
    if (by_parts(f)) {
        let a = own[f];
        let b = nbr[f];
        let w = real(1) - wt[f];
        var x = subv(fc_at(f), cc_at(a));
        var y = subv(fcv_at(f, b), cc_at(b));
        if (p.i4 == 1u) {
            x = way_at(f, a, x);
            y = way_at(f, b, y);
        }
        let s = sf_part(f, p.i0);
        mine = s * dotv(gr_at(a), x);
        theirs = s * dotv(gr_at(b), y);
        if (!apart) {
            mine = w * mine;
            theirs = (real(1) - w) * theirs;
        }
        if (p.i3 == 0u) {
            mine = mine * ia[p.i1 * p.nc + a];
            theirs = theirs * ia[p.i1 * p.nc + b];
        }
    }
    if (p.i2 == 0u) {
        if (apart) {
            ob[f] = ob[f] + mine;
            ob[p.ni + f] = ob[p.ni + f] + theirs;
        } else {
            oa[f] = oa[f] + (mine + theirs);
        }
        return;
    }
    if (p.i2 == 2u) {
        mine = mine + oa[f];
        theirs = theirs + oa[p.ni + f];
    }
    oa[f] = mine;
    oa[p.ni + f] = theirs;
}

// The values ia of the cells, and on the other inner faces their slopes ie, in the flux oa, or over an edge in ob. One thread per inner face.
@compute @workgroup_size(256)
fn k_parts_values(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let a = own[f];
    let b = nbr[f];
    let w = real(1) - wt[f];
    var mine = ia[a];
    var theirs = ia[b];
    if (!by_parts(f)) {
        mine = mine + dotv(gr_at(a), subv(fc_at(f), cc_at(a)));
        theirs = theirs + dotv(gr_at(b), subv(fcv_at(f, b), cc_at(b)));
    }
    if (parts_over_edge(f)) {
        ob[f] = ob[f] + sf_part(f, p.i0) * mine;
        ob[p.ni + f] = ob[p.ni + f] + sf_part(f, p.i0) * theirs;
    } else {
        oa[f] = oa[f] + sf_part(f, p.i0) * (w * mine + (real(1) - w) * theirs);
    }
}

// The flux oa where a layer goes over a sharp edge, by the shares ib of the owners in what comes over it (Edges::senders).  ia what k_parts_values and
// k_parts_slopes have put in ob. One thread per inner face.
@compute @workgroup_size(256)
fn k_parts_over_edges(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (over_edge(f)) { oa[f] = ib[f] * ia[f] + (real(1) - ib[f]) * ia[p.ni + f]; }
}

// The boundary faces' share of the flux oa.  fpat, sf; ia the boundary values, ic the conditions, id 1 on the closed faces. One thread per boundary face.
@compute @workgroup_size(256)
fn k_parts_sides(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    let f = p.ni + b;
    if (id[b] != real(0) || bc_kind(f) == K_EMPTY) { return; }
    oa[f] = oa[f] + sf_part(f, p.i0) * ia[b];
}

// The flux that the slopes of the latest velocity make of what the equations keep of it: ib the planes of k_parts_slopes, made with what was
// kept, ia the diagonal; oa, and over an edge ob. Nothing on the boundary. One thread per face.
@compute @workgroup_size(256)
fn k_parts_first(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = real(0);
    if (f >= p.ni) { return; }
    let mine = ib[f] / ia[own[f]];
    let theirs = ib[p.ni + f] / ia[nbr[f]];
    if (parts_over_edge(f)) {
        ob[f] = mine;
        ob[p.ni + f] = theirs;
    } else {
        oa[f] = mine + theirs;
    }
}

// What the fluid brings into a cell from the cells beside it and from outside, and what a step in time has of the velocity before it, as parts of the
// diagonal.  own, cst, cfc, vol; ia upper, ib lower, ic the flux that carries, id a gas's density (p.i0 = 1, else not read); sc[0] c0/dt, 0 in a
// steady run; oa.
@compute @workgroup_size(256)
fn k_parts_brought(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni) {
            s = s + max(-ic[f], real(0));
        } else if (own[f] == c) {
            s = s - ia[f];
        } else {
            s = s - ib[f];
        }
    }
    var r = real(1);
    if (p.i0 == 1u) { r = id[c]; }
    oa[c] = s + sc[0] * vol[c] * r;
}

// How much of what an equation keeps of the latest velocity goes with HbyA's own slopes in the cell c, where it keeps `kept` of its diagonal `diag`
// (simple/parts.rs, with_its_own; sc[0] and sc[1] are MUCH).
fn with_its_own(c: u32, kept: real, diag: real) -> real {
    if ((mrk[c] & BESIDE_MIRROR) == 0u) { return real(0); }
    return min(max((kept / diag - sc[0]) / (sc[1] - sc[0]), real(0)), real(1));
}

// What of ia, kept of the latest velocity (plane p.i0), goes with the slopes of that; id the diagonal of its equation; oa.
@compute @workgroup_size(256)
fn k_parts_kept(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let kept = ia[p.i0 * p.nc + c];
    oa[c] = (real(1) - with_its_own(c, kept, id[c])) * kept;
}

// The share of HbyA that goes with its own slopes (p.i1 = 1), or with those of the velocity that the momentum equation gave (Parts::shares).
// mrk; ia what the equations kept (plane p.i0), ib the diagonal, ic what k_parts_brought gives, id the diagonal of this component's equation; oa.
@compute @workgroup_size(256)
fn k_parts_share(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let kept = ia[p.i0 * p.nc + c];
    let resists = max((ib[c] - kept - ic[c]) / ib[c], real(0));
    if (p.i1 == 1u) { oa[c] = resists + with_its_own(c, kept, id[c]) * (kept / ib[c]); } else { oa[c] = real(1) - kept / ib[c] - resists; }
}
