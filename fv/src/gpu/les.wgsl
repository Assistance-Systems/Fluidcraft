// Kernels of the subgrid models of large-eddy simulation on the device (les.rs), after the operators of fv.wgsl, whose
// head (precision, roles, the parameter block, helpers) and the math library of turb.rs are in front of this source.
// The arithmetic is written in the order of turbulence/les.rs.

const L_A_PLUS: real = 26.0;

// The eddy viscosity of every cell from its velocity gradient: p.i0 = 0 WALE (Nicoud and Ducros 1999),
//   nu_t = (C_w delta)^2 Sd^(3/2) / (S^(5/2) + Sd^(5/4)),  S = S_ij S_ij, Sd = Sd_ij Sd_ij,
// p.i0 = 1 Smagorinsky with van Driest's damping, nu_t = (C_s delta D)^2 sqrt(2 S_ij S_ij), D = 1 - exp(-y+ / 26),
// y+ = y u_tau / nu from the cell's nearest wall face. The powers are made of square roots (a 64-bit shader has no pow).
// ia, ib, ic gradients of the three velocity components (3 planes of nc each: ia[j nc + c] = du_x / dx_j); id the filter
// width delta (cells); ie the wall distance (cells); ig the nearest wall face of every cell as a boundary face number
// (any negative number: none); ih the friction velocity of the wall faces (a boundary array); sc [C_w or C_s, nu];
// oa nu_t.
fn l_nut_at(c: u32, cs: real, nu_wall: real) {
    var gg = array<real, 9>(
        ia[c], ia[p.nc + c], ia[2u * p.nc + c],
        ib[c], ib[p.nc + c], ib[2u * p.nc + c],
        ic[c], ic[p.nc + c], ic[2u * p.nc + c]);
    var ss = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let sij = real(0.5) * (gg[3u * i + j] + gg[3u * j + i]);
            ss = ss + sij * sij;
        }
    }
    let delta = id[c];
    if (p.i0 == 1u) {
        var damping = real(1);
        if (ig[c] >= real(0)) {
            let yp = ie[c] * ih[u32(ig[c])] / nu_wall;
            damping = real(1) - rexp(-max(yp, real(0)) / L_A_PLUS);
        }
        let a = cs * delta * damping;
        oa[c] = a * a * sqrt(real(2) * ss);
        return;
    }
    var g2 = array<real, 9>(real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0));
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            var t = real(0);
            for (var k = 0u; k < 3u; k = k + 1u) {
                t = t + gg[3u * i + k] * gg[3u * k + j];
            }
            g2[3u * i + j] = t;
        }
    }
    let tr = (g2[0] + g2[4] + g2[8]) / real(3);
    var sd = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            var d = real(0.5) * (g2[3u * i + j] + g2[3u * j + i]);
            if (i == j) { d = d - tr; }
            sd = sd + d * d;
        }
    }
    let ss25 = ss * ss * sqrt(ss);
    let sd125 = sd * sqrt(sqrt(sd));
    let den = ss25 + sd125;
    if (!(den > real(0)) || !finite(den)) {
        oa[c] = real(0);
        return;
    }
    let a = cs * delta;
    oa[c] = a * a * (sd * sqrt(sd)) / den;
}

@compute @workgroup_size(256)
fn k_l_nut(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    l_nut_at(c, sc[0], sc[1]);
}

// The same with the molecular viscosity of every wall face (a non-Newtonian fluid): the damping takes the viscosity at the
// cell's nearest wall face, from the array ii (a boundary array, the face's number is ig); sc [C_w or C_s].
@compute @workgroup_size(256)
fn k_l_nut_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var nu_wall = real(1);
    if (ig[c] >= real(0)) { nu_wall = ii[u32(ig[c])]; }
    l_nut_at(c, sc[0], nu_wall);
}
