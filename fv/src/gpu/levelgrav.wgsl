// Kernels of the level gravity flux on the device (vof/inter/gravity.rs `level_gravity_flux`, vof/init.rs `group_level` of one
// cell).  Concatenated after fv.wgsl, simple.wgsl, turb.wgsl and alpha.wgsl, so it uses their helpers (`V`, `dotv`,
// `subv`, `cc_at`, `fc_at`, `sf_at`, `dl_at`, `gid`) and the roles of fvk.rs.  The names here start with `lg_` or `k_lg_`.
//
// Two kernels:
//
//   k_lg_level  one thread per cell, run over the cells at the free surface only: how high the water of a cut cell stands
//               when it lies still at the bottom of the cell (regula falsi with the Illinois step on the share of the
//               cell below the plane, the cell clipped exactly by it).
//   k_lg_face   one thread per face: the weight between the two centres, each half of the way in its own cell, as a flux.
//
// The kernel of the levels binds index roles to its own data (the roles are only names of bindings):
//
//   nbr   the points of every face: starts[nf + 1] (absolute indices into `fpat`)
//   fpat  the points of the faces, one run per face in the order of `Mesh::face`
//   ib    the points (3 planes of p.i0 points)
//   ic    per cell, 3 planes of nc: the lowest and the highest height of the cell's points, and the sum of the volumes
//         of the tetrahedra (cell centre, face centre, two points of the face) that `cell_fraction_below` clips (`total`)
//   ia    the phase fraction of the cells;  oa  the level of the cut cells
//   sc    up (3 numbers), the tolerances of the share below the plane and of the bracket (relative to its span)
//
// There are no atomics and nothing depends on the scheduling.  The cut cells of a workgroup are gathered into its
// first threads by a scan in shared memory (so a warp in which one cell in thirty is cut does not run 32 lanes
// for it): the result of a cell does not depend on which thread computes it.

var<workgroup> lg_scan: array<u32, 256>;
var<workgroup> lg_list: array<u32, 256>;

var<private> lg_up: V;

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

// init::group_level of cell c alone: the height up to which its share a of water fills it
fn lg_cell_level(c: u32, a: real) -> real {
    var lo = ic[c];
    var hi = ic[p.nc + c];
    let span = hi - lo;
    var flo = -a;
    var fhi = real(1) - a;
    // regula falsi with the Illinois step (the share below the plane is monotone and piecewise smooth)
    var side = 0;
    for (var it = 0u; it < 100u; it = it + 1u) {
        let mid = lo - flo * (hi - lo) / (fhi - flo);
        // the bracket cannot shrink further in this precision
        if (!(mid > lo && mid < hi)) { return mid; }
        let fm = lg_fraction(c, mid) - a;
        if (abs(fm) <= sc[3] || hi - lo < sc[4] * span) { return mid; }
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

// The levels of the cut cells.  p.i0 the number of points.  ia alpha, ib points, ic the cell data, oa the levels (written
// for the cut cells only); nbr, fpat as above, cst/cfc/cc/fc the mesh.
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
        oa[c] = lg_cell_level(c, ia[c]);
    }
}

// By how much what stands between the heights `from` and `to` in a cell, in which the share a of water lies still up to the
// height l, weighs less than the mixture does, over (rho_water - rho_air) g.  Nothing in a cell of one fluid.
fn lg_less(a: real, l: real, from_h: real, to_h: real) -> real {
    if (!lg_cut(a)) { return real(0); }
    return a * (to_h - from_h) - (min(to_h, l) - min(from_h, l));
}

// The gravity flux of every face (level_gravity_flux), zero on the boundary faces: the weight of the two cells' mixtures
// between their centres, less what each half of the way weighs less, times |S|^2/(d.S) rAUf.
// own, nbr, cc, fc, sf, dlt; ia the cells' density, ib alpha, ic the levels (of the cut cells), id rAUf; sc [up (3 numbers),
// g, rho_water - rho_air]; oa the flux.
@compute @workgroup_size(256)
fn k_lg_face(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (f >= p.ni) { oa[f] = real(0); return; }
    let o = own[f];
    let n = nbr[f];
    let up = V(sc[0], sc[1], sc[2]);
    let ho = dotv(cc_at(o), up);
    let hn = dotv(cc_at(n), up);
    let hf = dotv(fc_at(f), up);
    let less = lg_less(ib[o], ic[o], ho, hf) + lg_less(ib[n], ic[n], hf, hn);
    let force = sc[3] * (hf * (ia[n] - ia[o]) + sc[4] * less);
    let s = sf_at(f);
    let coef = dotv(s, s) / diffusion_ds(dl_at(f), s);
    oa[f] = force * coef * id[f];
}
