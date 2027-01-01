// The cells that need care: thin ones in layers that bend, those that overreach, and those with few sides or faces that are not flat.
//
// The marks of a cell (`mrk`: OVERREACHES, LAYER, GIVES_WAY, THIN_BOX, FEW_SIDES, BY_FACES) are made by fvk.rs from geom.rs. `acr` has the normal that the
// thin cells of layers that bend lie across (3 planes of nc) and the least area that a lid of them has, seen along it (one more), with a minus in the
// cells at a sharp edge, and zero in the others.

fn across_at(c: u32) -> V { return V(acr[c], acr[p.nc + c], acr[2u * p.nc + c]); }

// whether inner face f is a side of the layer that cell c lies in, where the layer goes on (BentLayers::has_side); not in the cells that are in
// no such layer
fn is_side(f: u32, c: u32) -> bool {
    let lid = abs(acr[3u * p.nc + c]);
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

// whether HbyA goes along the layer in cell c (BentLayers::leads): in the cells of such layers, but not at a sharp edge
fn leads(c: u32) -> bool { return acr[3u * p.nc + c] > real(0); }

// the way v from the centre of cell c to its inner face f as HbyA goes it (FvMesh::way_of_hbya)
fn way_of_hbya(f: u32, c: u32, v: V) -> V {
    if (!leads(c)) { return v; }
    return way_at(f, c, v);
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

// In the thin cells of layers that bend: the slope along the layer from the values on the faces, and across it that of the least squares, which
// stands in oa (BentLayers::slope).  ia phi, ib boundary values, ic conditions; oa.  p.i0 = 1: not at a sharp edge.
@compute @workgroup_size(256)
fn k_layer_slope(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = across_at(c);
    if ((n.x == real(0) && n.y == real(0) && n.z == real(0)) || (p.i0 == 1u && !leads(c))) { return; }
    let vc = ia[c];
    var s = V(real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        // how much more the face has than the cell, along the outward normal
        var over: real;
        if (f >= p.ni) {
            if (bc_kind(f) == K_EMPTY) { continue; }
            over = ib[f - p.ni] - vc;
        } else if (own[f] == c) {
            over = (real(1) - wt[f]) * (ia[nbr[f]] - vc);
        } else {
            over = -wt[f] * (ia[own[f]] - vc);
        }
        let a = sf_at(f);
        s.x = s.x + over * a.x;
        s.y = s.y + over * a.y;
        s.z = s.z + over * a.z;
    }
    let vl = vol[c];
    s = V(s.x / vl, s.y / vl, s.z / vl);
    let off = dotv(V(oa[c], oa[p.nc + c], oa[2u * p.nc + c]), n) - dotv(s, n);
    oa[c] = s.x + off * n.x;
    oa[p.nc + c] = s.y + off * n.y;
    oa[2u * p.nc + c] = s.z + off * n.z;
}

// ---- convection along such layers ------------------------------------------------------------------
//
// The kernels of fv.wgsl with the ways of `way_at`. They fill the source scratch `oe` only and run after `k_conv_up`, which fills the rest.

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
    oe[f] = -fl * reach_corr(f, up, gr_at(up));
}

// inner faces, the scheme p.i0 (3 bounded central, 4 limited linear).  ia phi, id flux, ie gradient; oe.
@compute @workgroup_size(256)
fn k_ways_blend(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let fl = id[f];
    var up = nbr[f];
    if (fl >= real(0)) { up = own[f]; }
    oe[f] = -fl * blend_corr(p.i0, f, fl >= real(0), gr_at(up));
}

// inner faces, what a component of the velocity adds to what the scheme weighs (`k_conv_change`).  ia the component p.i0, id flux, ie its
// gradient; oa.
@compute @workgroup_size(256)
fn k_ways_change(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (id[f] >= real(0)) {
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
    oe[f] = -fl * ((real(1) - s) * central_corr(f, up) + s * reach_corr(f, up, gr_at(up)));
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
    let owner_up = ih[f] >= real(0);
    if (owner_up) {
        bound_face(f, way_at(f, own[f], dl_at(f)));
    } else {
        bound_face(f, way_at(f, nbr[f], negv(dl_at(f))));
    }
}
