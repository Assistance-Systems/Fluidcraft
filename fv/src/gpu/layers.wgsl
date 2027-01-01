// The cells that need care: thin ones in layers that bend, those that overreach, and those with few sides or faces that are not flat.
//
// The marks of a cell (`mrk`: OVERREACHES, LAYER, GIVES_WAY, THIN_BOX, FEW_SIDES, BY_FACES) are made by fvk.rs from geom.rs. `acr` has the normal that the
// thin cells of layers that bend lie across (3 planes of nc) and the least area that a lid of them has, seen along it (one more), and zero in the others. After
// that it has a bit for every inner face, OVER_EDGES in a number: whether a layer goes over a sharp edge of the wall through it (grad::edges).

fn across_at(c: u32) -> V { return V(acr[c], acr[p.nc + c], acr[2u * p.nc + c]); }

// whether a layer goes over a sharp edge of the wall through inner face f (Edges::goes_over). Only on a mesh with layers that bend
fn over_edge(f: u32) -> bool { return ((u32(acr[4u * p.nc + f / OVER_EDGES]) >> (f % OVER_EDGES)) & 1u) != 0u; }

// whether inner face f is a side of the layer that cell c lies in, where the layer goes on (BentLayers::has_side); not in the cells that are in
// no such layer
fn is_side(f: u32, c: u32) -> bool {
    let lid = acr[3u * p.nc + c];
    if (lid == real(0)) { return false; }
    let s = sf_at(f);
    let over = abs(dotv(s, across_at(c)));
    return over < lid || over <= SIDE * sqrt(dotv(s, s));
}

// the way v from the centre of cell c to its inner face f, or to the centre behind it, as convection goes it (FvMesh::way)
fn way_at(f: u32, c: u32, v: V) -> V {
    if (!is_side(f, c)) { return v; }
    let n = across_at(c);
    return subv(v, scalev(n, dotv(v, n)));
}

// ---- slopes for the convection (grad::for_convection) ---------------------------------------------

// The gradient ie, limited (grad::barth_jespersen) in the cells with (mrk & p.i0) = p.i1, and as it is in the others.
// ia phi, ib boundary values; oa.
@compute @workgroup_size(256)
fn k_bj_marked(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if ((mrk[c] & p.i0) == p.i1) {
        limit_gradient(c);
        return;
    }
    oa[c] = ie[c];
    oa[p.nc + c] = ie[p.nc + c];
    oa[2u * p.nc + c] = ie[2u * p.nc + c];
}

// The part ia of the gradient ie that every cell keeps (periodic::slopes_to_faces).  oa.
@compute @workgroup_size(256)
fn k_kept_slopes(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    for (var i = 0u; i < 3u; i = i + 1u) { oa[i * p.nc + c] = ia[c] * ie[i * p.nc + c]; }
}

// In the thin cells of layers that bend: the slope along the layer from the values on their sides against the mean of those, and across it that of the least
// squares, which stands in oa (BentLayers::slope).  ia phi, ib boundary values, ic conditions; oa.
@compute @workgroup_size(256)
fn k_layer_slope(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = across_at(c);
    if (n.x == real(0) && n.y == real(0) && n.z == real(0)) { return; }
    let vc = ia[c];
    var says = V(real(0), real(0), real(0));
    var open = V(real(0), real(0), real(0));
    var mean = real(0);
    var all_sides = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        // (the wall and the lid say nothing of what changes along the layer)
        if (!is_side(f, c)) { continue; }
        // how much more the face has than the cell, and its area along the layer, outwards
        var more = real(0);
        var out = real(1);
        if (f >= p.ni) {
            if (bc_kind(f) == K_EMPTY) { continue; }
            more = ib[f - p.ni] - vc;
        } else {
            let mine = own[f] == c;
            if (!mine) { out = real(-1); }
            // (no side of a sharp edge sees the other)
            if (!over_edge(f)) {
                if (mine) { more = (real(1) - wt[f]) * (ia[nbr[f]] - vc); } else { more = wt[f] * (ia[own[f]] - vc); }
            }
        }
        let s = sf_at(f);
        let a = scalev(subv(s, scalev(n, dotv(s, n))), out);
        let wide = sqrt(dotv(a, a));
        says = addv(says, scalev(a, more));
        open = addv(open, a);
        mean = mean + wide * more;
        all_sides = all_sides + wide;
    }
    if (all_sides > real(0)) { mean = mean / all_sides; }
    let along = subv(says, scalev(open, mean));
    let off = dotv(V(oa[c], oa[p.nc + c], oa[2u * p.nc + c]), n);
    oa[c] = along.x / vol[c] + off * n.x;
    oa[p.nc + c] = along.y / vol[c] + off * n.y;
    oa[2u * p.nc + c] = along.z / vol[c] + off * n.z;
}

// ---- convection along such layers ------------------------------------------------------------------
//
// The kernels of fv.wgsl with the ways of `way_at`. They fill the source scratch `oe` only and run after `k_conv_up`, which fills the rest. Over a sharp edge every
// scheme is upwind.

// The correction of a scheme that carries the upwind cell's value to the face with its gradient: 1 linear upwind, 5 the hybrid blend with the
// weight s of linear upwind.  ia phi (5).
fn reach_corr(f: u32, up: u32, gv: V) -> real {
    return dotv(gv, way_at(f, up, subv(fcv_at(f, up), cc_at(up))));
}

fn central_corr(f: u32, up: u32) -> real {
    let w = wt[f];
    return w * ia[own[f]] + (real(1) - w) * ia[nbr[f]] - ia[up];
}

// The correction of a scheme that asks the gradient how far it may go to the next cell's value: 2 central, 3 bounded central, 4 limited linear
// (`split_corr` in fv.wgsl).
fn blend_corr(code: u32, f: u32, owner_up: bool, gv: V) -> real {
    var up = nbr[f];
    var dn = own[f];
    var d = negv(dl_at(f));
    if (owner_up) {
        up = own[f];
        dn = nbr[f];
        d = dl_at(f);
    }
    if (code == 0u) { return real(0); }
    if (code == 2u) { return central_corr(f, up); }
    let along = way_at(f, up, d);
    if (code == 3u) { return bounded_weight(ia[up], ia[dn], dotv(gv, along)) * central_corr(f, up); }
    return limited_linear(gv, along, ia[own[f]], ia[nbr[f]], wt[f], owner_up);
}

// inner faces, linear upwind.  id flux, ie gradient; oe.
@compute @workgroup_size(256)
fn k_ways_lu(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    if (over_edge(f)) {
        oe[f] = real(0);
    } else {
        oe[f] = -fl * reach_corr(f, up, gr_at(up));
    }
}

// inner faces, the scheme p.i0 (2 central, 3 bounded central, 4 limited linear).  ia phi, id flux, ie gradient; oe.
@compute @workgroup_size(256)
fn k_ways_blend(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    if (over_edge(f)) {
        oe[f] = real(0);
    } else {
        oe[f] = -fl * blend_corr(p.i0, f, fl >= real(0), gr_at(up));
    }
}

// inner faces, what a component of the velocity adds to what the scheme weighs (`k_conv_change`).  ia the component p.i0, id flux, ie its
// gradient; oa.
@compute @workgroup_size(256)
fn k_ways_change(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (over_edge(f)) {
        // (a change that goes back as the scheme looks on: nothing beyond upwind)
        oa[f] = real(1);
        oa[p.n + f] = real(-1);
    } else if (id[f] >= real(0)) {
        weigh_change(f, own[f], nbr[f], way_at(f, own[f], dl_at(f)));
    } else {
        weigh_change(f, nbr[f], own[f], way_at(f, nbr[f], negv(dl_at(f))));
    }
}

// inner faces, the hybrid scheme of detached-eddy simulation (`k_conv_hybrid`).  ia phi, id flux, ie gradient, ig sigma; oe.
@compute @workgroup_size(256)
fn k_ways_hybrid(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    let s = clamp(max(ig[own[f]], ig[nbr[f]]), real(0), real(1));
    if (over_edge(f)) {
        oe[f] = real(0);
    } else {
        oe[f] = -fl * ((real(1) - s) * central_corr(f, up) + s * reach_corr(f, up, gr_at(up)));
    }
}

// The owner's share in what comes over each inner face that a layer goes over a sharp edge through (Edges::senders); oa keeps what it has on the others.
// own, nbr, sf, acr; ia, ib and ic the velocity, id how far the side that sends counts for more (Edges::long); oa. One thread per inner face.
@compute @workgroup_size(256)
fn k_who_sends(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (!over_edge(f)) { return; }
    let s = sf_at(f);
    let a = V(ia[own[f]], ib[own[f]], ic[own[f]]);
    let b = V(ia[nbr[f]], ib[nbr[f]], ic[nbr[f]]);
    let most = (sqrt(dotv(a, a)) + sqrt(dotv(b, b))) * sqrt(dotv(s, s));
    var share = real(0.5);
    if (most > real(0)) {
        let sent = max(dotv(a, s), real(0)) / most;
        let back = max(-dotv(b, s), real(0)) / most;
        let least = LEAST_SENT * LEAST_SENT;
        share = (sent * sent + real(0.5) * least) / (sent * sent + back * back + least);
        share = real(0.5) + id[f] * (share - real(0.5));
    }
    oa[f] = share;
}

// How hard the pressure pushes the fluid in the cells beside the sharp edges (Edges::push_beside). lst and id the cells with their faces and the vectors of these
// (Edges::pushes; 3 planes of p.i0), ia the pressure, ib its values on the boundary, ie its slope, ig the shares of k_who_sends; oa. One thread for every such cell.
@compute @workgroup_size(256)
fn k_push_beside(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let at = lst[k];
    let c = lst[at];
    let faces = lst[at + 1u];
    let first = lst[at + 2u];
    let n = push_vector(first);
    let across = dotv(gr_at(c), n);
    var push = V(across * n.x, across * n.y, across * n.z);
    for (var i = 0u; i < faces; i = i + 1u) {
        let behind = lst[at + 3u + 2u * i];
        let side = lst[at + 4u + 2u * i];
        var rise = -ia[c];
        if (behind < p.nc) { rise = rise + ia[behind]; } else { rise = rise + ib[behind - p.nc]; }
        if (side != 0xffffffffu) {
            let share = ig[side >> 1u];
            if ((side & 1u) == 1u) { rise = rise * share; } else { rise = rise * (real(1) - share); }
        }
        let v = push_vector(first + 1u + i);
        push = V(push.x + rise * v.x, push.y + rise * v.y, push.z + rise * v.z);
    }
    oa[c] = push.x;
    oa[p.nc + c] = push.y;
    oa[2u * p.nc + c] = push.z;
}

fn push_vector(i: u32) -> V { return V(id[i], id[p.i0 + i], id[2u * p.i0 + i]); }

// What passes the corners of the cells behind the sharp edges (Edges::passing). One thread goes through a stack of cells that hang together, from the wall out.
// lst the stacks (Edges::stacks), ia, ib and ic the velocity, id the flux that carries it, p.i0 the number of lids; oa for every lid the share of what goes through it
// and the velocity that this has, 4 planes.
@compute @workgroup_size(256)
fn k_passing(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let s = gid(g, nw);
    if (s >= p.n) { return; }
    var at = lst[s];
    let end = lst[s + 1u];
    while (at < end) {
        let over = lst[at];
        let below = lst[at + 1u];
        let lids = lst[at + 2u];
        let first = lst[at + 3u];
        at = at + 4u;
        // what comes over the edge, and what has passed the cells below
        var much = real(0);
        var brings = V(real(0), real(0), real(0));
        for (var k = 0u; k < over; k = k + 1u) {
            let comes = -leaves(lst[at]);
            let o = lst[at + 1u];
            if (comes > real(0)) {
                much = much + comes;
                brings = V(brings.x + comes * ia[o], brings.y + comes * ib[o], brings.z + comes * ic[o]);
            }
            at = at + 2u;
        }
        for (var k = 0u; k < below; k = k + 1u) {
            let lid = lst[at + 1u];
            let comes = oa[lid] * abs(id[lst[at] >> 1u]);
            much = much + comes;
            brings = V(brings.x + comes * oa[p.i0 + lid], brings.y + comes * oa[2u * p.i0 + lid], brings.z + comes * oa[3u * p.i0 + lid]);
            at = at + 2u;
        }
        var goes = real(0);
        for (var k = 0u; k < lids; k = k + 1u) { goes = goes + max(leaves(lst[at + k]), real(0)); }
        var share = real(0);
        if (much > real(0) && goes > real(0)) {
            share = min(much / goes, real(1));
            brings = V(brings.x / much, brings.y / much, brings.z / much);
        }
        for (var k = 0u; k < lids; k = k + 1u) {
            let lid = first + k;
            oa[lid] = real(0);
            if (leaves(lst[at + k]) > real(0)) { oa[lid] = share; }
            oa[p.i0 + lid] = brings.x;
            oa[2u * p.i0 + lid] = brings.y;
            oa[3u * p.i0 + lid] = brings.z;
        }
        at = at + lids;
    }
}

// how much of the flux id leaves the cell through its side, a face of the stacks
fn leaves(side: u32) -> real {
    let fl = id[side >> 1u];
    if ((side & 1u) == 1u) { return fl; }
    return -fl;
}

// What passes goes with its own velocity, in what a scheme has put in the source scratch for component p.i0 of it (Edges::let_pass).
// own, nbr; lst the lids, ia the component, ib what k_passing gives, id the flux; oe. One thread for every lid.
@compute @workgroup_size(256)
fn k_let_pass(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let share = ib[k];
    if (!(share > real(0))) { return; }
    let f = lst[k];
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    oe[f] = (real(1) - share) * oe[f] - fl * share * (ib[(p.i0 + 1u) * p.n + k] - ia[up]);
}

// The momentum convection of a scale-resolving free-surface run (`k_conv_split` in fv.wgsl) in two steps, for the faces of cells that the surface
// cuts and the ones beside them (p.i1 = 1) and for the others (p.i1 = 0), each with its own gradient `ie` and scheme p.i0. The split array `ih` is
// negative in the cells the surface cuts.
fn at_the_surface(f: u32) -> bool { return ih[own[f]] < real(0) || ih[nbr[f]] < real(0); }

// p.i0 = 1 linear upwind, or 5 the hybrid blend with the larger of the cells' `ih`.  ia phi, id flux, ie gradient, ih split; oe.
@compute @workgroup_size(256)
fn k_split_reach(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n || at_the_surface(f) != (p.i1 != 0u)) { return; }
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    var s = real(1);
    if (p.i0 == 5u) { s = clamp(max(ih[own[f]], ih[nbr[f]]), real(0), real(1)); }
    oe[f] = -fl * ((real(1) - s) * central_corr(f, up) + s * reach_corr(f, up, gr_at(up)));
}

// p.i0 = 0 upwind, 2 central, 3 bounded central, 4 limited linear.  ia phi, id flux, ie gradient, ih split; oe.
@compute @workgroup_size(256)
fn k_split_blend(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n || at_the_surface(f) != (p.i1 != 0u)) { return; }
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    oe[f] = -fl * blend_corr(p.i0, f, fl >= real(0), gr_at(up));
}

// `k_bound_face` of fv.wgsl.  ia phi, id gamma, ie gradient, ig limited gradient, ih flux, p.i1 = 1 on a poor mesh; oa, ob.
@compute @workgroup_size(256)
fn k_ways_bound(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (f >= p.ni) {
        ob[f] = conducts(f);
        return;
    }
    let scheme = !over_edge(f);
    if (ih[f] >= real(0)) {
        bound_face(f, way_at(f, own[f], dl_at(f)), scheme);
    } else {
        bound_face(f, way_at(f, nbr[f], negv(dl_at(f))), scheme);
    }
}
