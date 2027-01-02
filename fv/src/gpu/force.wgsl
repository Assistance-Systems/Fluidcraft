// The pressure's force on the fluid in every cell (Simple::net_gradient): its values on the faces times their areas, over the volume.
//
// `id` of the first kernel is what the pressure has on the closed faces of its own (`Simple::walls`), one number per boundary face.

// What every face of the boundary tells of the slope in its cell (grad::slopes_of_rises): the rise to it where the pressure is given, what it has of its
// own where it is not, and nothing on the empty sides. Thread i is face ni + i.  ia p, ib boundary values, ic conditions, id; oa (nb).
@compute @workgroup_size(256)
fn k_force_sides(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let kind = bc_kind(f);
    var tells = ib[i] - ia[own[f]];
    if (kind == K_ZERO) { tells = id[i]; }
    if (kind == K_EMPTY) { tells = real(0); }
    oa[i] = tells;
}

// The slope of the pressure, with a row along the normal of every face where it is not given.  ia p, ib what the boundary's faces tell, id the
// weighted differences (3 planes of nf), ie the inverse matrices (6 planes of nc), ig the vectors of the boundary's faces (3 planes of nb); oa.
@compute @workgroup_size(256)
fn k_force_slope(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let vc = ia[c];
    let nb = p.nf - p.ni;
    var b = V(real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni) {
            let i = f - p.ni;
            b = V(b.x + ig[i] * ib[i], b.y + ig[nb + i] * ib[i], b.z + ig[2u * nb + i] * ib[i]);
            continue;
        }
        // (towards the neighbour, or back)
        var over = vc - ia[own[f]];
        if (own[f] == c) { over = ia[nbr[f]] - vc; }
        b = V(b.x + id[f] * over, b.y + id[p.nf + f] * over, b.z + id[2u * p.nf + f] * over);
    }
    let n = p.nc;
    oa[c] = ie[c] * b.x + ie[n + c] * b.y + ie[2u * n + c] * b.z;
    oa[n + c] = ie[n + c] * b.x + ie[3u * n + c] * b.y + ie[4u * n + c] * b.z;
    oa[2u * n + c] = ie[2u * n + c] * b.x + ie[4u * n + c] * b.y + ie[5u * n + c] * b.z;
}

// The slope held to what the pressure rises by over the faces, in the cells that give way (grad::held_to_rises).  ia p, ib boundary values, ic
// conditions; oa the slope.
@compute @workgroup_size(256)
fn k_force_held(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if ((mrk[c] & GIVES_WAY) == 0u) { return; }
    var lo = real(0);
    var hi = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        var rise: real;
        if (f >= p.ni) {
            if (bc_kind(f) == K_EMPTY) { continue; }
            rise = ib[f - p.ni] - ia[c];
        } else if (own[f] == c) {
            rise = ia[nbr[f]] - ia[c];
        } else {
            rise = ia[own[f]] - ia[c];
        }
        lo = min(lo, rise);
        hi = max(hi, rise);
    }
    let s = V(oa[c], oa[p.nc + c], oa[2u * p.nc + c]);
    let share = share_between(c, s, lo, hi);
    oa[c] = s.x * share;
    oa[p.nc + c] = s.y * share;
    oa[2u * p.nc + c] = s.z * share;
}

// How much more the pressure is on every face than in its owner: along the line between the two centres, and from there to the middle of the face
// with the mean of the two slopes, but not beside a cell of a crushed stack (grad::through_faces).  ia p, ib boundary values, ic conditions, ie
// slope; oa (nf).
@compute @workgroup_size(256)
fn k_force_faces(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let c = own[f];
    if (f >= p.ni) {
        oa[f] = real(0);
        if (bc_kind(f) != K_EMPTY) { oa[f] = ib[f - p.ni] - ia[c]; }
        return;
    }
    let w = wt[f];
    let u = real(1) - w;
    if (((mrk[c] | mrk[nbr[f]]) & BY_FACES) != 0u) {
        oa[f] = u * (ia[nbr[f]] - ia[c]);
        return;
    }
    let near = gr_at(c);
    let far = gr_at(nbr[f]);
    let off = subv(subv(fc_at(f), cc_at(c)), scalev(dl_at(f), u));
    oa[f] = u * (ia[nbr[f]] - ia[c]) + dotv(V(w * near.x + u * far.x, w * near.y + u * far.y, w * near.z + u * far.z), off);
}

// The force on every cell from what the faces have more than their owners; thin boxes keep the slope.  ia p, id the faces, ie slope; oa.
@compute @workgroup_size(256)
fn k_force_cells(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = gr_at(c);
    if ((mrk[c] & THIN_BOX) == 0u) {
        s = V(real(0), real(0), real(0));
        for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
            let f = cfc[k];
            // over the cell's own pressure, along the face's area vector out of it
            var over = id[f];
            if (own[f] != c) { over = ia[c] - ia[own[f]] - id[f]; }
            let a = sf_at(f);
            s = V(s.x + over * a.x, s.y + over * a.y, s.z + over * a.z);
        }
        let vl = vol[c];
        s = V(s.x / vl, s.y / vl, s.z / vl);
    }
    oa[c] = s.x;
    oa[p.nc + c] = s.y;
    oa[2u * p.nc + c] = s.z;
}

// What the slope pushes aside through the faces that are not flat (grad::warped), and with p.i0 = 1 on the volume `ig` that the pyramids over
// the faces leave out.  ie slope; oa the force, which it is added to.
@compute @workgroup_size(256)
fn k_force_warped(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if ((mrk[c] & THIN_BOX) != 0u) { return; }
    let here = gr_at(c);
    var s = V(real(0), real(0), real(0));
    if (p.i0 != 0u) { s = scalev(here, ig[c]); }
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let at = wpl[f];
        if (at == 0xffffffffu) { continue; }
        var on = here;
        var way = real(1);
        if (f < p.ni) {
            // mostly the slope in the larger of the two cells
            let w = real(1) - wt[f];
            let a = gr_at(own[f]);
            let b = gr_at(nbr[f]);
            on = V(w * a.x + (real(1) - w) * b.x, w * a.y + (real(1) - w) * b.y, w * a.z + (real(1) - w) * b.z);
            if (own[f] != c) { way = real(-1); }
        }
        let push = V(dotv(warped_row(at, 0u), on), dotv(warped_row(at, 1u), on), dotv(warped_row(at, 2u), on));
        s = V(s.x + way * push.x, s.y + way * push.y, s.z + way * push.z);
    }
    let vl = vol[c];
    oa[c] = oa[c] + s.x / vl;
    oa[p.nc + c] = oa[p.nc + c] + s.y / vl;
    oa[2u * p.nc + c] = oa[2u * p.nc + c] + s.z / vl;
}

fn warped_row(at: u32, row: u32) -> V {
    let i = 9u * at + 3u * row;
    return V(real(bitcast<f32>(wsk[i])), real(bitcast<f32>(wsk[i + 1u])), real(bitcast<f32>(wsk[i + 2u])));
}
