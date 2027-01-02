// SPDX-License-Identifier: AGPL-3.0-or-later
// The half of the turbulent stress that the Laplacian of the momentum equations leaves out (simple/stress.rs, gpu/simple/stress.rs).
//
// A face with the area vector S passes on nu_t [(grad u)^T S - (div u) S], and where the density varies a third of what the fluid
// grows by there times nu_t S more. The slopes come one component of the velocity after the other: component j gives
// nu_t (g_j[i] S_j - g_j[j] S_i) to component i. Both cells of a face make the same number of it.
//
// lst: how it goes through the boundary faces, 0 not at all (walls, the sides of a 2D mesh), 1 as in the cell behind the face, 2 only
// along the normal (planes of symmetry and slip walls).

// The eddy viscosity on face f, over the reference density: what the momentum's viscosity there, ia, has over the fluid's own, which is
// sc[0] or with p.i2 = 1 ib, times the density ic with p.i3 = 1.
fn eddy_at(f: u32) -> real {
    var nut = ia[f];
    if (p.i2 == 1u) { nut = nut - ib[f]; } else { nut = nut - sc[0]; }
    if (p.i3 == 1u) { nut = nut * ic[f]; }
    return nut;
}

fn part_of(v: V, j: u32) -> real {
    if (j == 0u) { return v.x; }
    if (j == 1u) { return v.y; }
    return v.z;
}

fn stress_add(c: u32, v: V, more: bool) {
    if (more) {
        oa[c] = oa[c] + v.x;
        oa[p.nc + c] = oa[p.nc + c] + v.y;
        oa[2u * p.nc + c] = oa[2u * p.nc + c] + v.z;
    } else {
        oa[c] = v.x;
        oa[p.nc + c] = v.y;
        oa[2u * p.nc + c] = v.z;
    }
}

// What component p.i0 of the velocity gives every cell, times its volume, added to oa (3 planes) or with p.i1 = 0 put there.
// ie the gradient of the component (3 planes). One thread per cell.
@compute @workgroup_size(256)
fn k_stress_slopes(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let j = p.i0;
    let mine = gr_at(c);
    var sum = V(real(0), real(0), real(0));
    for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
        let f = cfc[q];
        let s = sf_at(f);
        var gr = mine;
        var way = 1u;
        if (f < p.ni) {
            let w = wt[f];
            let a = scalev(gr_at(own[f]), w);
            let b = scalev(gr_at(nbr[f]), real(1) - w);
            gr = V(a.x + b.x, a.y + b.y, a.z + b.z);
        } else {
            way = lst[f - p.ni];
        }
        if (way == 0u) { continue; }
        var v = subv(scalev(gr, part_of(s, j)), scalev(s, part_of(gr, j)));
        if (way == 2u) { v = scalev(s, dotv(v, s) / dotv(s, s)); }
        var nut = eddy_at(f);
        if (own[f] != c) { nut = -nut; }
        sum = V(sum.x + nut * v.x, sum.y + nut * v.y, sum.z + nut * v.z);
    }
    stress_add(c, sum, p.i1 == 1u);
}

// The third of what the fluid grows by, id in every cell, added to oa. One thread per cell.
@compute @workgroup_size(256)
fn k_stress_growth(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var sum = V(real(0), real(0), real(0));
    for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
        let f = cfc[q];
        var grows = id[c];
        if (f < p.ni) {
            let w = wt[f];
            grows = w * id[own[f]] + (real(1) - w) * id[nbr[f]];
        } else if (lst[f - p.ni] == 0u) {
            continue;
        }
        var share = eddy_at(f) * grows / real(3);
        if (own[f] != c) { share = -share; }
        let s = sf_at(f);
        sum = V(sum.x + share * s.x, sum.y + share * s.y, sum.z + share * s.z);
    }
    stress_add(c, sum, true);
}

// Plane p.i0 of ia (planes of nc) added to oa. One thread per cell.
@compute @workgroup_size(256)
fn k_add_plane(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = oa[c] + ia[p.i0 * p.nc + c];
}
