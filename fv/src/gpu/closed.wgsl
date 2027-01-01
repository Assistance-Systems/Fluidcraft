// The pressure on the closed sides of the cells (simple/walls.rs).
//
// `lst` is the table of these cells and of the faces of their sides (closed.rs): p.i10 cells, where the faces of each begin (one more than
// there are cells), p.i11 faces, each as its place on the boundary, the place of its cell in the table, for every face of the boundary a bit
// for each component of the velocity that is given there, where the faces begin that let fluid in over the sharp edges of the side of each face of the table (one
// more than there are of these), those faces with two bits that say which way the wall with the edge looks (closed_edge_way), and what k_closed_tells reads.

fn closed_first(j: u32) -> u32 { return lst[p.i10 + j]; }
fn closed_face(q: u32) -> u32 { return lst[2u * p.i10 + 1u + q]; }
fn closed_cell(q: u32) -> u32 { return lst[2u * p.i10 + 1u + p.i11 + q]; }
fn closed_gives(b: u32) -> u32 { return lst[2u * p.i10 + 1u + 2u * p.i11 + b]; }
fn closed_over(q: u32) -> u32 { return lst[2u * p.i10 + 1u + 2u * p.i11 + p.nf - p.ni + q]; }
fn closed_edge_word(k: u32) -> u32 { return lst[2u * p.i10 + 2u + 3u * p.i11 + p.nf - p.ni + k]; }
fn closed_edge(k: u32) -> u32 { return closed_edge_word(k) & 0x3fffffffu; }
// 0: the way of the face of the table, 2: the other way, 1: there are edges of walls that look both ways
fn closed_edge_way(k: u32) -> u32 { return closed_edge_word(k) >> 30u; }

// The velocities that an iteration starts from, and what comes into the cells.  own, cst, cfc; ia, ib, ic the velocity, id the flux that carries;
// oa four planes. One thread per cell of the table.
@compute @workgroup_size(256)
fn k_closed_before(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = lst[j];
    var s = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (own[f] == c) { s = s + max(-id[f], real(0)); } else { s = s + max(id[f], real(0)); }
    }
    oa[j] = ia[c];
    oa[p.n + j] = ib[c];
    oa[2u * p.n + j] = ic[c];
    oa[3u * p.n + j] = s;
}

// What comes into the cells over the sharp edges of their sides.  own; ia the flux that carries; oa. One thread per face of the table.
@compute @workgroup_size(256)
fn k_closed_comes(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let q = gid(g, nw);
    if (q >= p.n) { return; }
    let c = lst[closed_cell(q)];
    let to = closed_over(q + 1u);
    for (var k = closed_over(q); k < to; k = k + 1u) {
        let f = closed_edge(k);
        if (own[f] == c) { oa[k] = max(-ia[f], real(0)); } else { oa[k] = max(ia[f], real(0)); }
    }
}

// The friction on the cells from its part in the equation of component p.i0 (Simple::friction_of).  ia diagonal, ib source; oa what it holds them with
// (three planes) and what it pulls them with beside the cells next to them (three).
@compute @workgroup_size(256)
fn k_closed_friction(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    oa[p.i0 * p.n + j] = ia[lst[j]];
    oa[(3u + p.i0) * p.n + j] = ib[lst[j]];
}

// The velocity that the fluxes make in the cells (`velocity_in`), and what is lost of a push in the rounding of the pressure round them.
// own, nbr, cst, cfc, vol, sf, cc, fc, fcn; ia flux, ib pressure; oa three planes and one.
@compute @workgroup_size(256)
fn k_closed_flow(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = lst[j];
    let x0 = cc_at(c);
    var a: array<real, 9>;
    var b: array<real, 3>;
    for (var i = 0u; i < 9u; i = i + 1u) { a[i] = real(0); }
    for (var i = 0u; i < 3u; i = i + 1u) { b[i] = real(0); }
    var around = abs(ib[c]);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let s = sf_at(f);
        var x = subv(fc_at(f), x0);
        var out = real(1) / vol[c];
        if (own[f] != c) {
            x = subv(fcv_at(f, c), x0);
            out = -out;
        }
        if (f < p.ni) {
            if (own[f] == c) { around = max(around, abs(ib[nbr[f]])); } else { around = max(around, abs(ib[own[f]])); }
        }
        let through = out * ia[f];
        b[0] = b[0] + through * x.x;
        b[1] = b[1] + through * x.y;
        b[2] = b[2] + through * x.z;
        a[0] = a[0] + out * s.x * x.x;
        a[1] = a[1] + out * s.y * x.x;
        a[2] = a[2] + out * s.z * x.x;
        a[3] = a[3] + out * s.x * x.y;
        a[4] = a[4] + out * s.y * x.y;
        a[5] = a[5] + out * s.z * x.y;
        a[6] = a[6] + out * s.x * x.z;
        a[7] = a[7] + out * s.y * x.z;
        a[8] = a[8] + out * s.z * x.z;
    }
    let v = solve3(a, b);
    oa[j] = v.x;
    oa[p.n + j] = v.y;
    oa[2u * p.n + j] = v.z;
    oa[3u * p.n + j] = LOST_IN_ROUNDING * around;
}

// How fast friction pulls the cells: what the cells beside them do.  own, nbr, cst, cfc, sf, dlt; ia the viscosity on the faces, ib, ic, id the velocity;
// oa three planes.
@compute @workgroup_size(256)
fn k_closed_pulls(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = lst[j];
    var v = V(real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni) { continue; }
        var o = own[f];
        if (o == c) { o = nbr[f]; }
        let s = sf_at(f);
        let rubs = ia[f] * dotv(s, s) / diffusion_ds(dl_at(f), s);
        v = V(v.x + rubs * ib[o], v.y + rubs * ic[o], v.z + rubs * id[o]);
    }
    oa[j] = v.x;
    oa[p.n + j] = v.y;
    oa[2u * p.n + j] = v.z;
}

// How much comes into the cells over the sharp edges of their sides, and that times how much faster it goes than the fluxes say of the cell, where that is away
// from the wall with the edge (Simple::over_the_edges).  own, nbr; ia what k_closed_comes gives, ib, ic, id the velocity, ie what k_closed_flow gives, ig what a push
// asks of the faces, p.i0 how many components are solved; oa three planes for the second and one for the first. One thread per face of the table.
@compute @workgroup_size(256)
fn k_closed_brings(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let q = gid(g, nw);
    if (q >= p.n) { return; }
    let j = closed_cell(q);
    let c = lst[j];
    let there = V(ie[j], ie[p.i10 + j], ie[2u * p.i10 + j]);
    let asks = V(ig[q], ig[p.n + q], ig[2u * p.n + q]);
    var came = real(0);
    var brings = V(real(0), real(0), real(0));
    let to = closed_over(q + 1u);
    for (var k = closed_over(q); k < to; k = k + 1u) {
        let f = closed_edge(k);
        var o = own[f];
        if (o == c) { o = nbr[f]; }
        came = came + ia[k];
        var faster = V(ib[o] - there.x, ic[o] - there.y, real(0));
        if (p.i0 == 3u) { faster.z = id[o] - there.z; }
        let way = closed_edge_way(k);
        let to_it = dotv(asks, faster);
        if (way == 1u || (way == 0u && to_it < real(0)) || (way == 2u && to_it > real(0))) {
            brings = V(brings.x + ia[k] * faster.x, brings.y + ia[k] * faster.y, brings.z + ia[k] * faster.z);
        }
    }
    oa[q] = brings.x;
    oa[p.n + q] = brings.y;
    oa[2u * p.n + q] = brings.z;
    oa[3u * p.n + q] = came;
}

// How the cells go (Simple::goes).  vol; ia what k_closed_flow gives, ib k_closed_friction, ic k_closed_pulls, id k_closed_before, ie what the equations
// kept, ig r_at, ih, ii, ij the velocity, or HbyA with ik the force of the pressure (p.i1 = 1, else not read), p.i0 how many components are solved; oa
// three planes each of: how much faster than the fluxes say they go, how much faster friction alone would have them go, the push that would keep them at
// the velocity of the fluxes, and what it takes to change their velocity without what the equations kept; and plane 16: all that it takes.
@compute @workgroup_size(256)
fn k_closed_goes(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = lst[j];
    let whole = vol[c] / ig[c];
    oa[16u * p.n + j] = whole;
    for (var i = 0u; i < 3u; i = i + 1u) {
        var off = real(0);
        var beside = real(0);
        var push = real(0);
        var held = real(0);
        if (i < p.i0) {
            var u = ih[c];
            if (i == 1u) { u = ii[c]; }
            if (i == 2u) { u = ij[c]; }
            if (p.i1 == 1u) { u = u - ig[c] * ik[i * p.nc + c]; }
            let there = ia[i * p.n + j];
            let holds = ib[i * p.n + j];
            let kept = ie[i * p.nc + c];
            off = u - there;
            if (holds > real(0)) { beside = (ib[(3u + i) * p.n + j] + ic[i * p.n + j]) / holds - there; }
            push = off * whole + kept * (there - id[i * p.n + j]);
            held = whole - kept;
        }
        oa[i * p.n + j] = off;
        oa[(3u + i) * p.n + j] = beside;
        oa[(6u + i) * p.n + j] = push;
        oa[(9u + i) * p.n + j] = held;
    }
}

// What the cells go on with from the time step before, in a run in time.  vol; ia what k_closed_flow gives for the fluxes then, ib, ic, id the velocity then, ie a
// gas's density (p.i1 = 1, else not read), p.i0 how many components are solved; sc 1/dt, and 1 in the first step of a run; oa the planes 12 to 15 of
// k_closed_goes: how much faster than their fluxes said the cells went, and what keeps them going like that; and 17: 1 where nobody knows where that came from.
@compute @workgroup_size(256)
fn k_closed_went(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = lst[j];
    var inertia = vol[c] * sc[0];
    if (p.i1 == 1u) { inertia = inertia * ie[c]; }
    oa[12u * p.n + j] = ib[c] - ia[j];
    oa[13u * p.n + j] = ic[c] - ia[p.n + j];
    if (p.i0 == 3u) { oa[14u * p.n + j] = id[c] - ia[2u * p.n + j]; }
    oa[15u * p.n + j] = inertia;
    oa[17u * p.n + j] = sc[1];
}

fn closed_goes(j: u32, plane: u32) -> V {
    return V(ib[plane * p.i10 + j], ib[(plane + 1u) * p.i10 + j], ib[(plane + 2u) * p.i10 + j]);
}

// How much more pressure each face of the table gets, how much slower along its normal the cell goes with that, and how much less pressure it would get for a
// velocity more that the fluxes make in the cell (Simple::asked_by).  own, cst, cfc, sf, dlt; ia the viscosity on the faces, ib what k_closed_goes and
// k_closed_went give, ic k_closed_flow, id k_closed_before, ie what a push asks of the faces (three planes), how many times its area the pressure there
// pushes with, what it has to rise by for a push (three planes) and the normals of their sides (three), ig what k_closed_brings gives; oa one plane, one
// and three. One thread per face of the table.
@compute @workgroup_size(256)
fn k_closed_gets(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let q = gid(g, nw);
    if (q >= p.n) { return; }
    let j = closed_cell(q);
    let c = lst[j];
    let asks = V(ie[q], ie[p.n + q], ie[2u * p.n + q]);
    // what friction does to the velocity along the normal: through the faces that lie along it, and through those across it (Simple::friction_beside)
    let normal = V(ie[7u * p.n + q], ie[8u * p.n + q], ie[9u * p.n + q]);
    var across = real(0);
    var along = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        var part = real(1);
        if (f >= p.ni) {
            let gives = closed_gives(f - p.ni);
            part = real(0);
            if ((gives & 1u) != 0u) { part = part + normal.x * normal.x; }
            if ((gives & 2u) != 0u) { part = part + normal.y * normal.y; }
            if ((gives & 4u) != 0u) { part = part + normal.z * normal.z; }
        }
        let s = sf_at(f);
        let ss = dotv(s, s);
        let to = dotv(normal, s);
        let facing = min(to * to / ss, real(1));
        let rubs = part * ia[f] * ss / diffusion_ds(dl_at(f), s);
        across = across + rubs * (real(1) - facing);
        along = along + rubs * facing;
    }
    // how much faster than its fluxes say friction and what comes over an edge have the cell go: in a steady flow (times `steady`), and with its inertia
    let beside = closed_goes(j, 3u);
    let went = closed_goes(j, 12u);
    let steady = across + LENGTHWISE * (along + id[3u * p.i10 + j]);
    let last = V(across * beside.x + LENGTHWISE * ig[q], across * beside.y + LENGTHWISE * ig[p.n + q], across * beside.z + LENGTHWISE * ig[2u * p.n + q]);
    let inertia = LENGTHWISE * ib[15u * p.i10 + j];
    var goes_on = inertia;
    if (ib[17u * p.i10 + j] != real(0)) {
        // (in the first step of a run no more of it goes on than would last)
        let had = dotv(asks, went);
        var lasts = real(0);
        if (steady > real(0)) { lasts = dotv(asks, last) / steady; }
        if (had != real(0)) { goes_on = inertia * (max(min(had, max(lasts, real(0))), min(lasts, real(0))) / had); }
    }
    let all = steady + inertia;
    var faster = V(real(0), real(0), real(0));
    var stays = real(1);
    if (all > real(0)) {
        faster = V((last.x + goes_on * went.x) / all, (last.y + goes_on * went.y) / all, (last.z + goes_on * went.z) / all);
        stays = real(1) - (across + LENGTHWISE * ig[3u * p.n + q]) / all;
    }
    let push = closed_goes(j, 6u);
    let held = closed_goes(j, 9u);
    let pushes = ie[3u * p.n + q];
    let takes = V(push.x - faster.x * held.x, push.y - faster.y * held.y, push.z - faster.z * held.z);
    var more = dotv(V(ie[4u * p.n + q], ie[5u * p.n + q], ie[6u * p.n + q]), takes) / pushes;
    var slower = dotv(asks, closed_goes(j, 0u)) - dotv(asks, faster);
    if (!(max(abs(more), abs(slower * ib[16u * p.i10 + j] / pushes)) > ic[3u * p.i10 + j])) {
        more = real(0);
        slower = real(0);
        stays = real(0);
    }
    oa[q] = more;
    oa[p.n + q] = slower;
    oa[2u * p.n + q] = stays * asks.x * held.x / pushes;
    oa[3u * p.n + q] = stays * asks.y * held.y / pushes;
    oa[4u * p.n + q] = stays * asks.z * held.z / pushes;
}

// What the faces get before the pressure is solved for, in a run in time, with what that changes itself: the velocity that a cell's faces make together is
// solved for, and a cell where they answer to more than they push gets nothing (Simple::foresee_closed_sides).  ia r_at, ib the velocity that a unit of
// r_at times the push on each face makes in its cell by the fluxes it changes (three planes) and 1 where it changes any; oa what k_closed_gets gives,
// whose first plane becomes this. One thread per cell of the table.
@compute @workgroup_size(256)
fn k_closed_foresee(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let r = ia[lst[j]];
    let first = closed_first(j);
    let to = closed_first(j + 1u);
    // how much faster all of it makes the fluid in the cell, and what that takes back
    var both = array<real, 9>(real(1), real(0), real(0), real(0), real(1), real(0), real(0), real(0), real(1));
    var turned = array<real, 3>(real(0), real(0), real(0));
    for (var q = first; q < to; q = q + 1u) {
        for (var x = 0u; x < 3u; x = x + 1u) {
            let turns = r * ib[3u * p.i11 + q] * ib[x * p.i11 + q];
            turned[x] = turned[x] + turns * oa[q];
            for (var y = 0u; y < 3u; y = y + 1u) { both[3u * x + y] = both[3u * x + y] + turns * oa[(2u + y) * p.i11 + q]; }
        }
    }
    let left = both[0] * (both[4] * both[8] - both[5] * both[7]) - both[1] * (both[3] * both[8] - both[5] * both[6])
        + both[2] * (both[3] * both[7] - both[4] * both[6]);
    var faster = V(real(0), real(0), real(0));
    if (left >= LEAST_LEFT) { faster = solve3(both, turned); }
    for (var q = first; q < to; q = q + 1u) {
        let answers = V(oa[2u * p.i11 + q], oa[3u * p.i11 + q], oa[4u * p.i11 + q]);
        var more = real(0);
        if (left >= LEAST_LEFT) { more = ib[3u * p.i11 + q] * (oa[q] - dotv(answers, faster)); }
        oa[q] = more;
    }
}

// What HbyA is the more for with that, through the faces inside the mesh that are told of it.  ia r_at, ib what k_closed_foresee gives, ic how much more
// goes through for a unit of r_at times each push, p.i0 where the last part of the table begins: these faces, where those of the table begin that tell each
// (one more than there are of these), and those; oa the flux. One thread per face that is told.
@compute @workgroup_size(256)
fn k_closed_tells(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    var more = real(0);
    let to = lst[p.i0 + p.n + k + 1u];
    for (var e = lst[p.i0 + p.n + k]; e < to; e = e + 1u) {
        let q = lst[p.i0 + 2u * p.n + 1u + e];
        more = more + ic[e] * ia[lst[closed_cell(q)]] * ib[q];
    }
    let f = lst[p.i0 + k];
    oa[f] = oa[f] + more;
}

// Give the faces what they get.  ia what k_closed_gets gives; oa what the pressure has there of its own, ob its boundary values. One thread per face.
@compute @workgroup_size(256)
fn k_closed_push(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let q = gid(g, nw);
    if (q >= p.n) { return; }
    let b = closed_face(q);
    oa[b] = oa[b] + ia[q];
    ob[b] = ob[b] + ia[q];
}

// Give the cells their velocity.  sf; ia what k_closed_gets gives, p.i0 how many components are solved; oa, ob, oc the velocity. One thread per cell.
@compute @workgroup_size(256)
fn k_closed_turn(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = lst[j];
    let to = closed_first(j + 1u);
    for (var q = closed_first(j); q < to; q = q + 1u) {
        let slower = ia[p.i11 + q];
        let s = sf_at(p.ni + closed_face(q));
        oa[c] = oa[c] - slower * s.x;
        ob[c] = ob[c] - slower * s.y;
        if (p.i0 == 3u) { oc[c] = oc[c] - slower * s.z; }
    }
}

// Add what the pressure has on the closed sides of its own to its boundary values where nobody gives them (`put_on`).  fpat; ia that, ic the
// conditions; oa. One thread per boundary face.
@compute @workgroup_size(256)
fn k_put_on(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    if (bc_kind(p.ni + b) == K_ZERO) { oa[b] = oa[b] + ia[b]; }
}
