// Kernels of the Spalart-Allmaras model on the device (sa.rs), after turbulence/sa.rs and the wall state of
// turbulence/wall.rs. The head of fv.wgsl (precision, roles, the parameter block, helpers), the math library
// of turb.rs (rexp, rlog, rpow, ratan2, SA_TOL) and the wall geometry of turb.wgsl (wall_geom) are in front of
// this source. The arithmetic is written in the order of the host's.
//
// Role convention as in fv.wgsl. "nb" is the number of boundary faces (p.nf - p.ni); a "boundary array" has one
// entry per boundary face (face f is entry f - p.ni).

const SA_CB1: real = 0.1355;
const SA_SIGMA: real = 2.0 / 3.0;
const SA_CB2: real = 0.622;
const SA_CW2: real = 0.3;
const SA_CW3: real = 2.0;
const SA_CV1: real = 7.1;
const SA_CV2: real = 0.7;
const SA_CV3: real = 0.9;
// products of constants are written with abstract literals (evaluated in 64-bit numbers, in the host's order)
const SA_CW1: real = 0.1355 / (0.41 * 0.41) + (1.0 + 0.622) / (2.0 / 3.0);
const SA_KAPPA2: real = 0.41 * 0.41;
const SA_CV1_3: real = 7.1 * 7.1 * 7.1;
const SA_CV2_2: real = 0.7 * 0.7;
const SA_CV3_2CV2: real = 0.9 - 2.0 * 0.7;
const SA_CV3_CV2: real = 0.9 - 0.7;
const SA_C6: real = 64.0;
const SA_CB2_SIGMA: real = 0.622 / (2.0 / 3.0);
const SA_R_MAX: real = 10.0;

fn sa_fv1(chi: real) -> real {
    let c3 = chi * chi * chi;
    return c3 / (c3 + SA_CV1_3);
}

// ln(1 + t) without the loss of the digits of t when it is small: the series below 0.02, the logarithm above.
fn rlog1p(t: real) -> real {
    if (abs(t) < real(0.02)) {
        var term = t;
        var sum = t;
        for (var i = 2; i <= 14; i = i + 1) {
            term = -term * t;
            sum = sum + term / real(i);
        }
        return sum;
    }
    return rlog(real(1) + t);
}

// Phi(chi) of the model's law of the wall, the integral of 1 / (1 + t f_v1(t)): the two quadratic factors of
// t^4 + t^3 + c_v1^3 as constants of the host (SaWallLaw: a, b, w, lambda, mu of each), at sc[o ..].
fn sa_phi_at(chi0: real, o: u32) -> real {
    let chi = max(chi0, real(0));
    var sum = real(0);
    for (var k = 0u; k < 2u; k = k + 1u) {
        let a = sc[o + 5u * k];
        let b = sc[o + 5u * k + 1u];
        let w = sc[o + 5u * k + 2u];
        let lambda = sc[o + 5u * k + 3u];
        let mu = sc[o + 5u * k + 4u];
        let t = real(0.5) * lambda * rlog1p(chi * (chi + a) / b) + mu * ratan2(chi / w, real(1) + (chi + real(0.5) * a) * real(0.5) * a / (w * w));
        sum = sum + t;
    }
    return sum;
}

// u+ at y+, Phi(kappa y+) / kappa.
fn sa_u_plus(yp: real, o: u32) -> real { return sa_phi_at(T_KAPPA * yp, o) / T_KAPPA; }

// The friction velocity from the speed u along the wall at distance d (SaWallLaw::friction_velocity): Newton's
// method on ln(y+ u+(y+)) = ln(u d / nu) in ln y+, from the laminar y+.
fn sa_friction_velocity(u: real, d: real, nu: real, o: u32) -> real {
    let re = u * d / nu;
    if (!(re > real(0)) || !finite(re)) { return real(0); }
    let ln_re = rlog(re);
    var s = real(0.5) * ln_re;
    for (var it = 0; it < 100; it = it + 1) {
        let yp = rexp(s);
        let up = sa_u_plus(yp, o);
        let chi = T_KAPPA * yp;
        let slope = real(1) + yp / (up * (real(1) + chi * sa_fv1(chi)));
        let step = (s + rlog(up) - ln_re) / slope;
        s = s - step;
        if (abs(step) <= SA_TOL * max(abs(s), real(1))) { break; }
    }
    return rexp(s) * nu / d;
}

// u_tau, y+, the viscosity of the wall flux and the speed along the wall of every wall face, with the model's
// law of the wall (WallState::update). sf, dlt; ia 1 on wall faces; ib the velocity differences (3 planes of nb,
// k_t_wall_du); sc [nu, the law's constants (10)]; p.i0 the treatment (0 low y+, 1 all y+, 2 wall functions);
// oa u_tau, ob y+, oc nu_w (nu on the other faces), od u_t.
@compute @workgroup_size(256)
fn k_sa_wall_state(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nu = sc[0];
    let nb = p.nf - p.ni;
    if (ia[i] == real(0)) {
        oa[i] = real(0);
        ob[i] = real(0);
        oc[i] = nu;
        od[i] = real(0);
        return;
    }
    let w = wall_geom(p.ni + i);
    let du = V(ib[i], ib[nb + i], ib[2u * nb + i]);
    let dn = dotv(du, w.n);
    let tv = V(du.x - dn * w.n.x, du.y - dn * w.n.y, du.z - dn * w.n.z);
    let ut = sqrt(dotv(tv, tv));
    var utau: real;
    if (p.i0 == 0u) {
        utau = sqrt(nu * ut / w.d);
    } else {
        utau = sa_friction_velocity(ut, w.d, nu, 1u);
    }
    var nuw = nu;
    if (p.i0 != 0u && ut > TINY) {
        nuw = max(utau * utau * w.d / ut, nu);
    }
    oa[i] = utau;
    ob[i] = w.d * utau / nu;
    oc[i] = nuw;
    od[i] = ut;
}

// The cells next to walls of a wall treatment with a wall law: nu~ = kappa u_tau d, the mean over the cell's wall
// faces that govern it (SpalartAllmaras::wall_cells), held there. cst, cfc, sf, dlt; ia 1 on those faces, ib u_tau (boundary arrays);
// oa 1 in the held cells (0 elsewhere), ob nu~ (cells; written in the held cells only).
@compute @workgroup_size(256)
fn k_sa_nw_cell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var sum = real(0);
    var count = 0u;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni && ia[f - p.ni] != real(0)) {
            let d = wall_geom(f).d;
            sum = sum + T_KAPPA * ib[f - p.ni] * (d + real(0));
            count = count + 1u;
        }
    }
    oa[c] = select(real(0), real(1), count > 0u);
    if (count > 0u) { ob[c] = sum / real(count); }
}

// The diffusivity (nu + nu~) / sigma on every face: the cells' values interpolated on inner faces, the boundary
// value on boundary faces. own, nbr, wt; ia nu~ (cells), ib nu~ (boundary values); sc [nu]; oa the face values.
@compute @workgroup_size(256)
fn k_sa_gam(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var v: real;
    if (f < p.ni) {
        let w = wt[f];
        v = w * ia[own[f]] + (real(1) - w) * ia[nbr[f]];
    } else {
        v = ib[f - p.ni];
    }
    oa[f] = (sc[0] + max(v, real(0))) / SA_SIGMA;
}

// The production and destruction of nu~ linearised about the current value, added to the matrix (SpalartAllmaras::update):
// source += V su, diagonal += V sp. vol; ia nu~, ib the squared vorticity, ic the wall distance, ie grad nu~ (3 planes of
// nc); sc [nu]; oa diagonal, ob source (both added to).
@compute @workgroup_size(256)
fn k_sa_src(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let nu = sc[0];
    let x = max(ia[c], real(0));
    let omega = sqrt(max(ib[c], real(0)));
    let d = ic[c];
    let kd2 = SA_KAPPA2 * d * d;
    let chi = x / nu;
    let c13 = SA_CV1_3;
    let f1 = sa_fv1(chi);
    let c3 = chi * chi * chi;
    let df1 = real(3) * chi * chi * c13 / ((c3 + c13) * (c3 + c13));
    let q = real(1) + chi * f1;
    let f2 = real(1) - chi / q;
    let df2 = -(real(1) - chi * chi * df1) / (q * q);
    let s_bar = x * f2 / kd2;
    let ds_bar = (f2 + chi * df2) / kd2;
    var st: real;
    var dst: real;
    if (s_bar >= -SA_CV2 * omega) {
        st = omega + s_bar;
        dst = ds_bar;
    } else {
        let den = SA_CV3_2CV2 * omega - s_bar;
        st = omega + omega * (SA_CV2_2 * omega + SA_CV3 * s_bar) / den;
        let t = omega * SA_CV3_CV2 / den;
        dst = t * t * ds_bar;
    }
    var r: real;
    var dr: real;
    if (st * kd2 > real(0) && x < SA_R_MAX * st * kd2) {
        r = x / (st * kd2);
        dr = (real(1) - x * dst / st) / (st * kd2);
    } else {
        r = SA_R_MAX;
        dr = real(0);
    }
    let r2 = r * r;
    let r3 = r2 * r;
    let r5 = r2 * r3;
    let g1 = r + SA_CW2 * (r3 * r3 - r);
    let dg = real(1) + SA_CW2 * (real(6) * r5 - real(1));
    let c6 = SA_C6;
    let g3 = g1 * g1 * g1;
    let g6 = g3 * g3;
    let sixth = real(1) / real(6);
    let f_w = g1 * rpow((real(1) + c6) / (g6 + c6), sixth);
    let df_w = dg * rpow(real(1) + c6, sixth) * c6 * rpow(g6 + c6, -real(7) / real(6));
    let production = SA_CB1 * st * x;
    let destruction = SA_CW1 * f_w * x * x / (d * d);
    let d_production = SA_CB1 * (st + x * dst);
    let d_destruction = SA_CW1 * (df_w * dr * x * x + real(2) * f_w * x) / (d * d);
    var sp_d: real;
    if (x > real(0)) {
        sp_d = max(d_destruction, destruction / x);
    } else {
        sp_d = max(d_destruction, real(0));
    }
    let sp_p = max(-d_production, real(0));
    let gx = ie[c];
    let gy = ie[p.nc + c];
    let gz = ie[2u * p.nc + c];
    let su = production + sp_p * x + (sp_d * x - destruction) + SA_CB2_SIGMA * (gx * gx + gy * gy + gz * gz);
    let sp = sp_d + sp_p;
    ob[c] = ob[c] + vol[c] * su;
    oa[c] = oa[c] + vol[c] * sp;
}

// nu_t = nu~ f_v1(nu~ / nu).  ia nu~ (cells); sc [nu]; oa nu_t.
@compute @workgroup_size(256)
fn k_sa_nut(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let nt = ia[c];
    oa[c] = nt * sa_fv1(nt / sc[0]);
}

// (nu + nu_t) / nu averaged harmonically between chi = x and y, nu~ linear between them (mean_ratio of sa.rs).
fn sa_mean_ratio(x: real, y: real) -> real {
    if (abs(y - x) <= real(1e-3) * (real(1) + min(x, y))) {
        let gx = real(1) / (real(1) + x * sa_fv1(x));
        let gm = real(1) / (real(1) + real(0.5) * (x + y) * sa_fv1(real(0.5) * (x + y)));
        let gy = real(1) / (real(1) + y * sa_fv1(y));
        return real(6) / (gx + real(4) * gm + gy);
    }
    return (y - x) / (sa_phi_at(y, 1u) - sa_phi_at(x, 1u));
}

// The viscosity of the momentum flux on every face, nu + nu_t as the model gives it (SpalartAllmaras::face_nut, then the
// wall treatment's viscosity on wall faces as Simple::iterate has it): inner faces nu (mean ratio - 1, at least 0),
// the owner's nu_t on the other boundary faces. own, nbr; ia nu~ (cells), ib 1 on wall faces (boundary array), ic nu_w
// (boundary array), id nu_t (cells); sc [nu, the law's constants (10)]; oa the face viscosity.
@compute @workgroup_size(256)
fn k_sa_nu_eff(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let nu = sc[0];
    if (f < p.ni) {
        let x = max(ia[own[f]], real(0)) / nu;
        let y = max(ia[nbr[f]], real(0)) / nu;
        oa[f] = nu + nu * max(sa_mean_ratio(x, y) - real(1), real(0));
    } else if (ib[f - p.ni] != real(0)) {
        oa[f] = ic[f - p.ni];
    } else {
        oa[f] = nu + id[own[f]];
    }
}
