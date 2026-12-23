// Kernels of the realizable k-epsilon model with the two-layer wall treatment on the device (ke.rs), after
// turbulence/rke.rs. The head of fv.wgsl (precision, roles, the parameter block, helpers), the math library of turb.rs
// (rexp, rlog, rtanh, ratan2, racos, rcos), the wall state and wall geometry of turb.wgsl (k_t_wall_state, wall_geom,
// spalding_slope, T_KAPPA) and its operators (k_t_loss, k_t_freeze_rows, k_t_freeze_faces, k_t_floor, k_t_nu_eff) are in
// front of this source. The arithmetic is written in the order of the host's.
//
// Role convention as in fv.wgsl. "nb" is the number of boundary faces (p.nf - p.ni); a "boundary array" has one entry
// per boundary face (face f is entry f - p.ni). p.i0 is the wall treatment where a kernel takes it (0 low y+, 1 all y+,
// 2 wall functions). Scalars: sc [nu, exp(-kappa B), c_l = kappa C_mu^(-3/4), A_eps = 2 c_l, C_mu^(1/4), C_mu^(3/4),
// artanh(0.98)], nu first (set_viscosity changes it) in every kernel that has them.

const KE_CMU: real = 0.09;
const KE_A0: real = 4.0;
const KE_C1_MIN: real = 0.43;
const KE_C2: real = 1.9;
const KE_SIGMA_K: real = 1.0;
const KE_SIGMA_EPS: real = 1.2;
const KE_A_MU: real = 70.0;
const KE_RE_Y_STAR: real = 60.0;
const KE_DELTA_RE_Y: real = 10.0;
const KE_SQRT_6: real = 2.449489742783178;
const KE_K_FLOOR: real = 1e-16;
const KE_EPS_FLOOR: real = 1e-20;

// e^x - 1 without the loss of the digits of a small x.
fn rexpm1(x: real) -> real {
    if (abs(x) < real(0.5)) {
        var term = x;
        var sum = x;
        for (var i = 2; i <= 18; i = i + 1) {
            term = term * x / real(i);
            sum = sum + term;
        }
        return sum;
    }
    return rexp(x) - real(1);
}

// The two-layer blend lambda = 1/2 [1 + tanh((Re_y - Re_y*) artanh(0.98) / Delta Re_y)].
fn ke_blend(re_y: real, at98: real) -> real {
    return real(0.5) * (real(1) + rtanh((re_y - KE_RE_Y_STAR) * at98 / KE_DELTA_RE_Y));
}

// Wolfstein's length c_l y (1 - exp(-Re_y / a)).
fn ke_length(y: real, re_y: real, a: real, cl: real) -> real {
    return cl * y * -rexpm1(-re_y / a);
}

// epsilon of the near-wall layer, k^(3/2) / l_eps.
fn ke_two_layer_eps(k0: real, y: real, nu: real, cl: real, a_eps: real) -> real {
    let k = max(k0, KE_K_FLOOR);
    return max(k * sqrt(k) / ke_length(y, sqrt(k) * y / nu, a_eps, cl), KE_EPS_FLOOR);
}

// d epsilon / dk of the dissipation the k equation sees (two_layer_slope of rke.rs).
fn ke_two_layer_slope(k: real, eps: real, y: real, nu: real, blended: bool, cl: real, a_eps: real, at98: real) -> real {
    let re_y = sqrt(k) * y / nu;
    let x = re_y / a_eps;
    var g = real(1);
    if (x > real(1e-12)) { g = x / rexpm1(x); }
    if (!blended) { return (real(1.5) - real(0.5) * g) * eps / k; }
    let lambda = ke_blend(re_y, at98);
    let e2 = ke_two_layer_eps(k, y, nu, cl, a_eps);
    let a = KE_DELTA_RE_Y / at98;
    return (real(1) - lambda) / k * (re_y / a * (eps - e2) + (real(1.5) - real(0.5) * g) * e2);
}

// C_mu = 1 / (A0 + A_s U* k / eps) (rke::c_mu).
fn ke_c_mu(s2: real, w2: real, w: real, k: real, eps: real) -> real {
    let u_star = sqrt(max(real(0.5) * (s2 + w2), real(0)));
    let phi = racos(KE_SQRT_6 * w) / real(3);
    let a_s = KE_SQRT_6 * rcos(phi);
    return real(1) / (KE_A0 + a_s * u_star * max(k, real(0)) / max(eps, KE_EPS_FLOOR));
}

// S^2 = 2 S_ij S_ij, W^2 = 2 W_ij W_ij and W = S_ij S_jk S_ki / (S_mn S_mn)^(3/2) of the trace-free strain, per cell (invariants of
// rke.rs). ia, ib, ic gradients of the three velocity components (3 planes of nc each); oa S^2, ob W^2, oc W.
@compute @workgroup_size(256)
fn k_ke_inv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var gu = array<real, 9>(
        ia[c], ia[p.nc + c], ia[2u * p.nc + c],
        ib[c], ib[p.nc + c], ib[2u * p.nc + c],
        ic[c], ic[p.nc + c], ic[2u * p.nc + c]);
    var s = array<real, 9>(real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0));
    var ss = real(0);
    var ww = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let sij = real(0.5) * (gu[3u * i + j] + gu[3u * j + i]);
            let o = real(0.5) * (gu[3u * i + j] - gu[3u * j + i]);
            s[3u * i + j] = sij;
            ss = ss + sij * sij;
            ww = ww + o * o;
        }
    }
    oa[c] = real(2) * ss;
    ob[c] = real(2) * ww;
    let tr = (s[0] + s[4] + s[8]) / real(3);
    for (var i = 0u; i < 3u; i = i + 1u) { s[4u * i] = s[4u * i] - tr; }
    var dd = real(0);
    var ddd = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            dd = dd + s[3u * i + j] * s[3u * i + j];
            for (var l = 0u; l < 3u; l = l + 1u) {
                ddd = ddd + s[3u * i + j] * s[3u * j + l] * s[3u * l + i];
            }
        }
    }
    var w3 = real(0);
    if (dd > TINY) { w3 = ddd / (dd * sqrt(dd)); }
    oc[c] = w3;
}

// What the wall law gives in the cells next to walls, the mean over the wall faces that govern each cell (WallCells::new of rke.rs):
// oa 1 in those cells (0 elsewhere), ob |dU/dy| of Spalding's law at the cell centre, oc 1 / (kappa d), od the production per sqrt(k) with the wall law
// through the whole wall layer (all y+), oe that of the standard wall function. cst, cfc, sf, dlt; ia 1 on those faces
// (WallFace::governs), ib u_tau, ic the speed along the wall (boundary arrays); sc [nu, exp(-kappa B), _, _, C_mu^(1/4)].
@compute @workgroup_size(256)
fn k_ke_wall(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let nu = sc[0];
    let c4 = sc[4];
    var count = 0u;
    var shear = real(0);
    var inv_ky = real(0);
    var p_all = real(0);
    var p_log = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni && ia[f - p.ni] != real(0)) {
            let b = f - p.ni;
            let ut = ib[b];
            let d = wall_geom(f).d;
            count = count + 1u;
            inv_ky = inv_ky + real(1) / (T_KAPPA * d);
            if (ut > real(0) && finite(ut)) {
                let gs = ut * ut / (nu * spalding_slope(ic[b] / ut, sc[1]));
                shear = shear + gs;
                p_all = p_all + c4 * max(ut * ut - nu * gs, real(0)) * gs / ut;
                p_log = p_log + c4 * ut * ut / (T_KAPPA * d);
            }
        }
    }
    if (count > 0u) {
        let n = real(count);
        oa[c] = real(1);
        ob[c] = shear / n;
        oc[c] = inv_ky / n;
        od[c] = p_all / n;
        oe[c] = p_log / n;
    } else {
        oa[c] = real(0);
        ob[c] = real(0);
        oc[c] = real(0);
        od[c] = real(0);
        oe[c] = real(0);
    }
}

// C_mu in the cells next to walls from the wall law's velocity gradient, as simple shear: S^2 = W^2 = shear^2, W = 0.
// ia 1 in those cells, ib the shear; oa S^2, ob W^2, oc W (written in those cells only).
@compute @workgroup_size(256)
fn k_ke_wall_inv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (ia[c] != real(0)) {
        let s2 = ib[c] * ib[c];
        oa[c] = s2;
        ob[c] = s2;
        oc[c] = real(0);
    }
}

// The diffusivities nu + nu_t / sigma_k and nu + nu_t / sigma_eps (cells). ia nu_t; sc [nu]; oa gamma_k, ob gamma_eps.
@compute @workgroup_size(256)
fn k_ke_gam(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = sc[0] + ia[c] / KE_SIGMA_K;
    ob[c] = sc[0] + ia[c] / KE_SIGMA_EPS;
}

// The sources of the k equation: the production nu_t S^2 (from the wall law in the cells next to walls, per sqrt(k)) and the dissipation
// linearised about the current k with the implicit coefficient max(eps / k, d eps / d k): source += V (P + d k - eps),
// diagonal += V d. vol; ia nu_t, ib S^2, ic k, id eps, ie the wall distance, ig 1 in the cells next to walls, ih the wall production per
// sqrt(k) of the treatment (unused with low y+); sc [nu, _, c_l, A_eps, _, _, artanh(0.98)]; p.i0 the treatment; oa diagonal, ob source.
@compute @workgroup_size(256)
fn k_ke_src_k(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let nu = sc[0];
    let wall = ig[c] != real(0);
    let k0 = ic[c];
    let k = max(k0, KE_K_FLOOR);
    let e = id[c];
    var su = ia[c] * ib[c];
    if (p.i0 != 0u && wall) { su = ih[c] * sqrt(max(k0, real(0))); }
    var d: real;
    if (p.i0 != 2u) {
        d = max(ke_two_layer_slope(k, e, ie[c], nu, !wall, sc[2], sc[3], sc[6]), e / k);
    } else if (wall) {
        d = real(1.5) * e / k;
    } else {
        d = e / k;
    }
    su = su + (d * k - e);
    ob[c] = ob[c] + vol[c] * su;
    oa[c] = oa[c] + vol[c] * d;
}

// The two layers from the new k: the blend lambda under-relaxed from the last update's (ic), epsilon and nu_t of the near-wall layer.
// With wall functions lambda = 1 and both are 0. ia k, ib the wall distance, ic the last lambda; sc [nu, _, c_l, A_eps, _, _, artanh(0.98)];
// p.i0 the treatment; oa lambda, ob epsilon of the near-wall layer, oc nu_t of it.
@compute @workgroup_size(256)
fn k_ke_two_layer(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (p.i0 == 2u) {
        oa[c] = real(1);
        ob[c] = real(0);
        oc[c] = real(0);
        return;
    }
    let nu = sc[0];
    let k = ia[c];
    let y = ib[c];
    let re_y = sqrt(k) * y / nu;
    oa[c] = ic[c] + real(0.5) * (ke_blend(re_y, sc[6]) - ic[c]);
    ob[c] = ke_two_layer_eps(k, y, nu, sc[2], sc[3]);
    oc[c] = KE_CMU * sqrt(k) * ke_length(y, re_y, KE_A_MU, sc[2]);
}

// The cells next to walls hold epsilon: the near-wall layer's, or with wall functions C_mu^(3/4) k^(3/2) / (kappa y).
// ia 1 in those cells, ib k, ic epsilon of the near-wall layer, id 1 / (kappa d); sc [_, _, _, _, _, C_mu^(3/4)]; p.i0 the treatment;
// oa epsilon (written in those cells only).
@compute @workgroup_size(256)
fn k_ke_hold(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (ia[c] == real(0)) { return; }
    let k = ib[c];
    if (p.i0 != 2u) {
        oa[c] = ic[c];
    } else {
        oa[c] = sc[5] * k * sqrt(k) * id[c];
    }
}

// The sources of the epsilon equation: C1 S epsilon and C2 epsilon^2 / (k + sqrt(nu epsilon)), C1 = max(0.43, eta / (eta + 5)),
// eta = S k / epsilon: source += V su, diagonal += V sp. vol; ia k, ib epsilon, ic S^2; sc [nu]; oa diagonal, ob source.
@compute @workgroup_size(256)
fn k_ke_src_e(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let k = ia[c];
    let e = ib[c];
    let s = sqrt(ic[c]);
    let eta = s * k / e;
    let su = max(KE_C1_MIN, eta / (eta + real(5))) * s * e;
    let sp = KE_C2 * e / (k + sqrt(sc[0] * e));
    ob[c] = ob[c] + vol[c] * su;
    oa[c] = oa[c] + vol[c] * sp;
}

// The two-layer blend in the matrix of epsilon, the couplings first: each coefficient is scaled by lambda of the cell whose row it is in.
// own, nbr; ia lambda (cells); oa upper, ob lower.
@compute @workgroup_size(256)
fn k_ke_blend_faces(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = oa[f] * ia[own[f]];
    ob[f] = ob[f] * ia[nbr[f]];
}

// ... then the source: lambda (source) + (1 - lambda) diagonal epsilon_2layer. ia lambda, ib epsilon of the near-wall layer; oa diagonal (read),
// ob source.
@compute @workgroup_size(256)
fn k_ke_blend_cells(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    ob[c] = ia[c] * ob[c] + (real(1) - ia[c]) * oa[c] * ib[c];
}

// The eddy viscosity lambda C_mu k^2 / epsilon + (1 - lambda) nu_t of the near-wall layer, with the realizable C_mu, and the blend kept for the
// next update (the copy is the same each time the step runs). ia S^2, ib W^2, ic W, id k, ie epsilon, ig lambda, ih nu_t of the near-wall layer;
// oa nu_t, ob C_mu, oc the last lambda.
@compute @workgroup_size(256)
fn k_ke_nut(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let k = id[c];
    let e = ie[c];
    let cmu = ke_c_mu(ia[c], ib[c], ic[c], k, e);
    let lam = ig[c];
    ob[c] = cmu;
    oa[c] = lam * cmu * k * k / e + (real(1) - lam) * ih[c];
    oc[c] = lam;
}
