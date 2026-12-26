// Kernels of the k-omega SST model on the device (turb.rs), after the operators of fv.wgsl, whose head
// (precision, roles, the parameter block, helpers), LOSS_LIMIT of turbulence/mod.rs and the math library
// of turb.rs (rexp, rlog, rtanh, SPALD_TOL) are in front of this source. The arithmetic is written in the order of
// turbulence/sst.rs, turbulence/wall.rs and turbulence/mod.rs (`solve_transport`).
//
// Role convention as in fv.wgsl. "nb" below is the number of boundary faces (p.nf - p.ni); a
// "boundary array" has one entry per boundary face (face f is entry f - p.ni).

const T_A1: real = 0.31;
const T_BETA_STAR: real = 0.09;
const T_KAPPA: real = 0.41;
const T_B: real = 5.2;
const T_Y_PLUS_LAM: real = 11.06;
// inner (k-omega) and outer (k-epsilon) constants
const T_SIGMA_K0: real = 0.85;
const T_SIGMA_K1: real = 1.0;
const T_SIGMA_W0: real = 0.5;
const T_SIGMA_W1: real = 0.856;
const T_BETA0: real = 0.075;
const T_BETA1: real = 0.0828;
const T_GAMMA0: real = 5.0 / 9.0;
const T_GAMMA1: real = 0.44;

fn t_blend(f: real, a: real, b: real) -> real { return f * a + (real(1) - f) * b; }

// ---- the law of the wall (Spalding), turbulence/wall.rs ---------------------------------------------

fn spalding_y_plus(up: real, ekb: real) -> real {
    let ku = T_KAPPA * up;
    return up + ekb * (rexp(ku) - real(1) - ku - ku * ku / real(2) - ku * ku * ku / real(6));
}

fn spalding_slope(up: real, ekb: real) -> real {
    let ku = T_KAPPA * up;
    return real(1) + ekb * T_KAPPA * (rexp(ku) - real(1) - ku - ku * ku / real(2));
}

// the friction velocity from the speed u along the wall at distance d (wall::friction_velocity);
// ekb = exp(-kappa B)
fn friction_velocity(u: real, d: real, nu: real, ekb: real) -> real {
    let re = u * d / nu;
    if (!(re > real(0)) || !finite(re)) { return real(0); }
    var up = sqrt(re);
    let lg = rlog(re) / T_KAPPA + T_B;
    if (lg > real(1) && lg < up && lg * spalding_y_plus(lg, ekb) >= re) { up = lg; }
    for (var it = 0; it < 100; it = it + 1) {
        let yp = spalding_y_plus(up, ekb);
        let gg = up * yp - re;
        let dg = yp + up * spalding_slope(up, ekb);
        let step = gg / dg;
        up = up - step;
        if (abs(step) <= SPALD_TOL * up) { break; }
    }
    return u / up;
}

// the wall-normal distance and unit normal of boundary face f: d = max(|delta . n|, tiny)
struct WallGeom { n: V, t: V, d: real }

fn wall_geom(f: u32) -> WallGeom {
    let s = sf_at(f);
    let area = sqrt(dotv(s, s));
    let nrm = V(s.x / area, s.y / area, s.z / area);
    let dl = dl_at(f);
    let dn = dotv(dl, nrm);
    let t = V(dl.x - dn * nrm.x, dl.y - dn * nrm.y, dl.z - dn * nrm.z);
    return WallGeom(nrm, t, max(abs(dn), TINY));
}

// ---- the wall state (WallState::update), one thread per boundary face ------------------------------------

// The velocity difference of component p.i0 between the cell next to a wall face (moved onto the wall
// normal through the face centre with its gradient) and the face.
// own, sf, dlt; ia 1 on wall faces; ib the component's cell values, ic its boundary values, ie its
// gradient (3 planes of nc); oa the difference (3 planes of nb, plane p.i0).
@compute @workgroup_size(256)
fn k_t_wall_du(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nb = p.nf - p.ni;
    var v = real(0);
    if (ia[i] != real(0)) {
        let f = p.ni + i;
        let c = own[f];
        let w = wall_geom(f);
        v = ib[c] + dotv(gr_at(c), w.t) - ic[i];
    }
    oa[p.i0 * nb + i] = v;
}

// u_tau, y+, the viscosity of the wall flux and the speed along the wall of every wall face.
// sf, dlt; ia 1 on wall faces; ib the velocity differences (3 planes of nb); sc [nu, exp(-kappa B)];
// p.i0 the treatment (0 low y+, 1 all y+, 2 wall functions); oa u_tau, ob y+, oc nu_w (nu on the
// other faces), od u_t.
fn t_wall_state_at(i: u32, nu: real, ekb: real) {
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
        utau = friction_velocity(ut, w.d, nu, ekb);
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

@compute @workgroup_size(256)
fn k_t_wall_state(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    t_wall_state_at(i, sc[0], sc[1]);
}

// The same with a molecular viscosity that varies from face to face (a non-Newtonian fluid): the viscosity at every boundary
// face is the array ic (the wall state of the host takes the viscosity of each wall face, WallState::update) and the kernel
// keeps it in oe (WallState::nu_mol).  sf, dlt; ia 1 on wall faces; ib the velocity differences; ic the viscosity of the
// boundary faces; sc [exp(-kappa B)]; oa u_tau, ob y+, oc nu_w, od u_t, oe the viscosity.
@compute @workgroup_size(256)
fn k_t_wall_state_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nu = ic[i];
    t_wall_state_at(i, nu, sc[0]);
    oe[i] = nu;
}

// ---- strain rate --------------------------------------------------------------------------------------

// S^2 = 2 S_ij S_ij from the gradients of the three velocity components (ia, ib, ic: 3 planes of nc
// each, ia[j nc + c] = du_x / dx_j); oa S^2.
@compute @workgroup_size(256)
fn k_t_strain(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var gu = array<real, 9>(
        ia[c], ia[p.nc + c], ia[2u * p.nc + c],
        ib[c], ib[p.nc + c], ib[2u * p.nc + c],
        ic[c], ic[p.nc + c], ic[2u * p.nc + c]);
    var s = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let sij = real(0.5) * (gu[3u * i + j] + gu[3u * j + i]);
            s = s + real(2) * sij * sij;
        }
    }
    oa[c] = s;
}

// W^2 = 2 W_ij W_ij, W the rotation-rate tensor (FlowState::vorticity_squared); the gradients as in k_t_strain.
// ia, ib, ic gradients of the three components; oa W^2.
@compute @workgroup_size(256)
fn k_t_vort(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var gu = array<real, 9>(
        ia[c], ia[p.nc + c], ia[2u * p.nc + c],
        ib[c], ib[p.nc + c], ib[2u * p.nc + c],
        ic[c], ic[p.nc + c], ic[2u * p.nc + c]);
    var s = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let wij = real(0.5) * (gu[3u * i + j] - gu[3u * j + i]);
            s = s + real(2) * wij * wij;
        }
    }
    oa[c] = s;
}

// ---- near-wall values (KOmegaSst::near_wall) --------------------------------------------------------------

// What the wall treatment sets on each wall face: omega's and k's values on the face, and the cell's
// omega, the weight of the log-layer form and the log-layer production, per face (the cell takes the
// largest of its wall faces' in k_t_nw_cell).
// own, sf, dlt; ia 1 on wall faces, ib u_tau, ic y+, id k (cells); sc [nu]; p.i0 the treatment;
// oa omega on the face, ob k on the face (only wall faces are written), oc omega of the cell, od
// weight, oe production (boundary arrays).
fn t_nw_face_at(i: u32, nu: real) {
    if (ia[i] == real(0)) { return; }
    let f = p.ni + i;
    let c = own[f];
    let d = wall_geom(f).d;
    let utau = ib[i];
    let yp = ic[i];
    let w_vis = real(6) * nu / (T_BETA0 * d * d);
    var bs = T_BETA_STAR;
    let w_log = utau / (sqrt(bs) * T_KAPPA * d);
    var w_cell: real;
    var w_face: real;
    var wg: real;
    if (p.i0 == 0u) {
        w_cell = w_vis;
        w_face = real(10) * w_vis;
        wg = real(0);
    } else if (p.i0 == 1u) {
        w_cell = sqrt(w_vis * w_vis + w_log * w_log);
        let wf = real(10) * w_vis;
        w_face = sqrt(wf * wf + w_log * w_log);
        let q = T_Y_PLUS_LAM / max(yp, real(1e-12));
        let q2 = q * q;
        wg = real(1) / (real(1) + q2 * q2);
    } else if (yp >= T_Y_PLUS_LAM) {
        w_cell = w_log;
        w_face = w_log;
        wg = real(1);
    } else {
        w_cell = w_vis;
        w_face = real(10) * w_vis;
        wg = real(0);
    }
    oa[i] = w_face;
    ob[i] = wg * max(id[c], real(0));
    oc[i] = w_cell;
    od[i] = wg;
    oe[i] = utau * utau * utau / (T_KAPPA * d);
}

@compute @workgroup_size(256)
fn k_t_nw_face(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    t_nw_face_at(i, sc[0]);
}

// The same with the molecular viscosity of every wall face from the array ie (a non-Newtonian fluid; boundary array).
@compute @workgroup_size(256)
fn k_t_nw_face_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    t_nw_face_at(i, ie[i]);
}

// The cells next to walls: held at omega of the wall treatment (the largest of their wall faces'), with
// the weight and the production of the largest.
// own, cst, cfc; ia 1 on the wall faces that govern their cell (WallFace::governs), ib omega of the cell per face, ic weight, id production (boundary
// arrays); oa 1 in the held cells (0 elsewhere), ob omega (cells; written in the held cells only), oc
// weight, od production (cells).
@compute @workgroup_size(256)
fn k_t_nw_cell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var held = false;
    var w = real(0);
    var wg = real(0);
    var pr = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f >= p.ni && ia[f - p.ni] != real(0)) {
            let b = f - p.ni;
            held = true;
            w = max(w, ib[b]);
            wg = max(wg, ic[b]);
            pr = max(pr, id[b]);
        }
    }
    oa[c] = select(real(0), real(1), held);
    oc[c] = wg;
    od[c] = pr;
    if (held) { ob[c] = w; }
}

// ---- blending function and cross diffusion ---------------------------------------------------------------

// F1 and the cross-diffusion term.  ia k, ib omega, ic the wall distance (cells), ie grad k, ig grad
// omega (3 planes of nc); sc [nu]; oa F1, ob the cross diffusion term.
fn t_f1_at(c: u32, nu: real) {
    let k = max(ia[c], real(0));
    let w = ib[c];
    let y = ic[c];
    let kw = ie[c] * ig[c] + ie[p.nc + c] * ig[p.nc + c] + ie[2u * p.nc + c] * ig[2u * p.nc + c];
    let cd = max(real(2) * T_SIGMA_W1 / w * kw, real(1e-10));
    let a = min(max(sqrt(k) / (T_BETA_STAR * w * y), real(500) * nu / (y * y * w)), real(4) * T_SIGMA_W1 * k / (cd * y * y));
    let a2 = a * a;
    let f = rtanh(a2 * a2);
    oa[c] = f;
    ob[c] = real(2) * (real(1) - f) * T_SIGMA_W1 / w * kw;
}

@compute @workgroup_size(256)
fn k_t_f1(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    t_f1_at(c, sc[0]);
}

// The same with the molecular viscosity of every cell from the array ih (a non-Newtonian fluid).
@compute @workgroup_size(256)
fn k_t_f1_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    t_f1_at(c, ih[c]);
}

// The production of k, limited, blended with the log layer's in the wall cells.
// ia nu_t, ib S^2, ic k, id omega, ie weight, ig log-layer production (cells); oa production.
@compute @workgroup_size(256)
fn k_t_prod(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let pr = min(ia[c] * ib[c], real(10) * T_BETA_STAR * max(ic[c], real(0)) * id[c]);
    let wg = ie[c];
    oa[c] = (real(1) - wg) * pr + wg * ig[c];
}

// The diffusivities of k and omega, nu + (blend of the sigmas) nu_t.  ia F1, ib nu_t; sc [nu];
// oa gamma_k, ob gamma_omega.
@compute @workgroup_size(256)
fn k_t_gam(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let f = ia[c];
    oa[c] = sc[0] + t_blend(f, T_SIGMA_K0, T_SIGMA_K1) * ib[c];
    ob[c] = sc[0] + t_blend(f, T_SIGMA_W0, T_SIGMA_W1) * ib[c];
}

// The same with the molecular viscosity of every cell from the array ic (a non-Newtonian fluid).
@compute @workgroup_size(256)
fn k_t_gam_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let f = ia[c];
    oa[c] = ic[c] + t_blend(f, T_SIGMA_K0, T_SIGMA_K1) * ib[c];
    ob[c] = ic[c] + t_blend(f, T_SIGMA_W0, T_SIGMA_W1) * ib[c];
}

// The near-wall flux factor of the omega diffusivity on the inner faces (sst::near_wall_flux): the
// flux of the profile omega ~ 1/y^2 instead of a straight line, bounded by that of the exact profile at
// the wall distances and by 1.  own, nbr, wt; ia the wall distance (cells), ib omega (cells);
// oa the face diffusivity (in place).
fn nwf_factor(p0: real, q0: real, w: real) -> real {
    let f = w * p0 + (real(1) - w) * q0;
    return real(2) * p0 * p0 * q0 * q0 / (f * f * f * (p0 + q0));
}

@compute @workgroup_size(256)
fn k_t_nwflux(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let o = own[f];
    let n = nbr[f];
    let w = wt[f];
    let exact = nwf_factor(ia[o], ia[n], w);
    let cells = nwf_factor(real(1) / sqrt(max(ib[o], TINY)), real(1) / sqrt(max(ib[n], TINY)), w);
    if (finite(exact) && finite(cells)) {
        oa[f] = oa[f] * clamp(cells, min(exact, real(1)), max(exact, real(1)));
    }
}

// The integral of psi^-4 over y in [ya, yb] with psi linear from pa to pb (sst::near_wall_source_factor), in the form
// (yb - ya) (pa^2 + pa pb + pb^2) / (3 pa^3 pb^3): the CPU's difference quotient (1/pa^3 - 1/pb^3) / (pb - pa) is the same number
// but loses every digit in single precision where psi hardly changes over the cell, and this one has no such place.
fn nws_integral(ya: real, yb: real, pa: real, pb: real) -> real {
    return (yb - ya) * (pa * pa + pa * pb + pb * pb) / (real(3) * pa * pa * pa * pb * pb * pb);
}

// The factor on the production and the destruction of omega of every cell: their mean over the cell for the profile of
// omega around it, not the centre value (sst::near_wall_source_factor).  psi = omega^(-1/2) at the cell's lowest and
// highest face in wall distance, linear between them and the centre; 1 in the held cells.
// own, nbr, wt, cst, cfc; ia the wall distance (cells), ib omega, ic 1 in the held cells; oa the factor.
@compute @workgroup_size(256)
fn k_t_nwsrc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = real(1);
    if (ic[c] != real(0)) { return; }
    let yc = ia[c];
    let pc = real(1) / sqrt(max(ib[c], TINY));
    var ly = BIG;
    var hy = -BIG;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let yf = wt[f] * ia[own[f]] + (real(1) - wt[f]) * ia[nbr[f]];
            ly = min(ly, yf);
            hy = max(hy, yf);
        }
    }
    // the centre has to lie inside the range of the faces, not at its end (the tolerance is the host's)
    let tol = real(1e-5) * yc;
    if (!(ly < yc - tol && hy > yc + tol) || !(pc > real(0)) || !finite(pc)) { return; }
    // psi at either end: the mean over the faces that lie there within the tolerance
    var ls = real(0);
    var ln = real(0);
    var hs = real(0);
    var hn = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let o = own[f];
            let q = nbr[f];
            let w = wt[f];
            let yf = w * ia[o] + (real(1) - w) * ia[q];
            let pf = w * (real(1) / sqrt(max(ib[o], TINY))) + (real(1) - w) * (real(1) / sqrt(max(ib[q], TINY)));
            if (yf <= ly + tol) {
                ls = ls + pf;
                ln = ln + real(1);
            }
            if (yf >= hy - tol) {
                hs = hs + pf;
                hn = hn + real(1);
            }
        }
    }
    let lp = ls / ln;
    let hp = hs / hn;
    if (!(lp > real(0)) || !(hp > real(0))) { return; }
    let pl = lp / pc;
    let ph = hp / pc;
    let cells = (nws_integral(ly, yc, pl, real(1)) + nws_integral(yc, hy, real(1), ph)) / (hy - ly);
    let rl = yc / ly;
    let rh = yc / hy;
    let exact = yc * yc * (rl * rl + rl * rh + rh * rh) / (real(3) * ly * hy);
    if (finite(cells) && finite(exact)) { oa[c] = clamp(cells, real(1), max(exact, real(1))); }
}

// ---- the matrices of the transport equations (solve_transport) ----------------------------------------------

// The explicit parts of the scheme that take more out of a cell than they put in are linearised in the
// cell value: where the plain (upwind, no non-orthogonal part) matrix's source is larger than the
// scheme's, the difference moves to the diagonal, at most LOSS_LIMIT times what is there already
// (`implicit_losses`).
// ia the plain matrix's source, ib the field; oa the matrix's source, ob its diagonal, oc the diagonal as it came (k_tame_rows).
@compute @workgroup_size(256)
fn k_t_loss(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let loss = ia[c] - oa[c];
    oc[c] = ob[c];
    if (loss > real(0) && ib[c] > real(0)) {
        oa[c] = oa[c] + loss;
        ob[c] = ob[c] + min(loss / ib[c], LOSS_LIMIT * abs(ob[c]));
    }
}

// The sources of the k equation: P - beta* omega k, as source += V P, diagonal += V beta* omega.
// vol; ia production, ib omega; oa diagonal, ob source.
@compute @workgroup_size(256)
fn k_t_srck(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    ob[c] = ob[c] + vol[c] * ia[c];
    oa[c] = oa[c] + vol[c] * (T_BETA_STAR * ib[c]);
}

// The sources of the k equation of a detached-eddy simulation: the destruction beta* omega k takes the factor l_RANS / l of the
// hybrid length (sst.rs: sp_k = (beta* omega) factor).  vol; ia production, ib omega, ic the factor; oa diagonal, ob source.
@compute @workgroup_size(256)
fn k_t_srck_des(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    ob[c] = ob[c] + vol[c] * ia[c];
    oa[c] = oa[c] + vol[c] * (T_BETA_STAR * ib[c] * ic[c]);
}

// The sources of the omega equation: gamma P / nu_t + max(cross, 0) and beta omega + max(-cross, 0) / omega, the production and
// the destruction with the mean over the cell for the profile of omega (k_t_nwsrc).
// vol; ia F1, ib production, ic nu_t, id S^2, ie cross diffusion, ig omega (cells), ih the mean's factor; oa diagonal, ob source.
@compute @workgroup_size(256)
fn k_t_srcw(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let f = ia[c];
    let w = ig[c];
    var ratio = id[c];
    if (ic[c] > real(0)) { ratio = ib[c] / ic[c]; }
    let mean = ih[c];
    let pw = t_blend(f, T_GAMMA0, T_GAMMA1) * mean * ratio;
    let cross = ie[c];
    let su = pw + max(cross, real(0));
    let sp = t_blend(f, T_BETA0, T_BETA1) * w * mean + max(-cross, real(0)) / w;
    ob[c] = ob[c] + vol[c] * su;
    oa[c] = oa[c] + vol[c] * sp;
}

// LduMatrix::freeze, first the rows: a held cell's row becomes diag x = diag x_old (diag 1 if it is 0),
// and the coupling of the other cells to a held neighbour moves to their source.
// own, nbr, cst, cfc; ia 1 in the held cells, ib upper, ic lower, id the field; oa diagonal, ob source.
@compute @workgroup_size(256)
fn k_t_freeze_rows(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (ia[c] != real(0)) {
        var d = oa[c];
        if (d == real(0)) { d = real(1); }
        oa[c] = d;
        ob[c] = d * id[c];
        return;
    }
    var s = ob[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) {
                if (ia[nbr[f]] != real(0)) { s = s - ib[f] * id[nbr[f]]; }
            } else {
                if (ia[own[f]] != real(0)) { s = s - ic[f] * id[own[f]]; }
            }
        }
    }
    ob[c] = s;
}

// ... then the faces: the coefficients between a held cell and any other are zero.
// own, nbr; ia 1 in the held cells; oa upper, ob lower.
@compute @workgroup_size(256)
fn k_t_freeze_faces(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (ia[own[f]] != real(0) || ia[nbr[f]] != real(0)) {
        oa[f] = real(0);
        ob[f] = real(0);
    }
}

// ---- the eddy viscosity -------------------------------------------------------------------------------------

// oa = max(oa, sc[0]) (the floor of a transported quantity).
@compute @workgroup_size(256)
fn k_t_floor(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = max(oa[c], sc[0]);
}

// nu_t = a1 k / max(a1 omega, F2 S).  ia k, ib omega, ic the wall distance, id S^2 (cells); sc [nu]; oa nu_t.
fn t_nut_at(c: u32, nu: real) {
    let k = ia[c];
    let w = ib[c];
    let y = ic[c];
    let arg2 = max(real(2) * sqrt(k) / (T_BETA_STAR * w * y), real(500) * nu / (y * y * w));
    let f2 = rtanh(arg2 * arg2);
    oa[c] = T_A1 * k / max(T_A1 * w, f2 * sqrt(id[c]));
}

@compute @workgroup_size(256)
fn k_t_nut(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    t_nut_at(c, sc[0]);
}

// The same with the molecular viscosity of every cell from the array ie (a non-Newtonian fluid).
@compute @workgroup_size(256)
fn k_t_nut_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    t_nut_at(c, ie[c]);
}

// The viscosity of the momentum flux on every face: nu + nu_t interpolated linearly on inner faces,
// the owner's nu + nu_t on boundary faces, and on the wall faces the wall treatment's.
// own, nbr, wt; ia nu_t (cells), ib 1 on wall faces, ic nu_w (boundary arrays); sc [nu]; oa the face
// viscosity.
@compute @workgroup_size(256)
fn k_t_nu_eff(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let nu = sc[0];
    if (f < p.ni) {
        let w = wt[f];
        oa[f] = w * (nu + ia[own[f]]) + (real(1) - w) * (nu + ia[nbr[f]]);
    } else if (ib[f - p.ni] != real(0)) {
        oa[f] = ic[f - p.ni];
    } else {
        oa[f] = nu + ia[own[f]];
    }
}

// The viscosity of the momentum flux on every face when the molecular viscosity varies (a non-Newtonian fluid), as the
// host makes it (Simple::iterate): nu + nu_t of the reference viscosity nu on the faces as above, and on the wall faces the wall
// state's viscosity moved by the reference less the molecular viscosity the wall state used (Turbulence::wall_nu); then the
// reference taken out and the face's own laminar viscosity put in (LaminarViscosity::replace).
// own, nbr, wt; ia nu_t (cells), ib 1 on wall faces, ic nu_w, id the molecular viscosity of the wall state (boundary arrays),
// ie the laminar viscosity of every face; sc [nu]; oa the face viscosity.
@compute @workgroup_size(256)
fn k_t_nu_eff_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let nu = sc[0];
    var t: real;
    if (f < p.ni) {
        let w = wt[f];
        t = w * (nu + ia[own[f]]) + (real(1) - w) * (nu + ia[nbr[f]]);
    } else if (ib[f - p.ni] != real(0)) {
        t = ic[f - p.ni] + (nu - id[f - p.ni]);
    } else {
        t = nu + ia[own[f]];
    }
    oa[f] = t - nu + ie[f];
}

// ---- detached-eddy simulation on SST (turbulence/des.rs) ----------------------------------------------------

const D_C_DES0: real = 0.78;
const D_C_DES1: real = 0.61;
// the constants of the shielding and IDDES functions of SST (Gritskevich et al. 2012) and C_w
const D_C_D1: real = 20.0;
const D_C_DT1: real = 20.0;
const D_C_L: real = 5.0;
const D_C_T: real = 1.87;
const D_C_W: real = 0.15;

fn d_cube(x: real) -> real { return x * x * x; }
fn d_pow10(x: real) -> real {
    let x2 = x * x;
    let x4 = x2 * x2;
    let x8 = x4 * x4;
    return x8 * x2;
}

// r_of: viscosity / (kappa^2 d^2 max(uij, 1e-10))
fn d_r(viscosity: real, uij: real, d: real) -> real {
    return viscosity / (T_KAPPA * T_KAPPA * d * d * max(uij, real(1e-10)));
}

// The upwind weight of the hybrid convection (des::hybrid_blend); cmu15 = C_mu^1.5.
fn d_hybrid_blend(nu: real, nut: real, s: real, w: real, c_des_delta: real, tau: real, cmu15: real) -> real {
    let sw = real(0.5) * (s * s + w * w);
    let kk = max(sqrt(sw), real(0.1) / max(tau, TINY));
    let l_turb = sqrt((nu + max(nut, real(0))) / (cmu15 * kk));
    let b = real(2) * w * max(w, s) / max(sw, real(1e-20));
    let b2 = b * b;
    let gg = rtanh(b2 * b2);
    let lg = l_turb * gg;
    if (lg <= TINY) { return real(1); }
    let a = max(c_des_delta / lg - real(0.5), real(0));
    return rtanh(d_cube(a));
}

// The factor l_RANS / l of the destruction of k, the shielding and the LES region of every cell (Des::sst); p.i0 the variant
// (0 DES, 1 DDES, 2 IDDES).  ia k, ib omega, ic nu_t of the last update, id F1, ie S^2, ig W^2, ih the wall distance, ii h_max
// (cells); oa factor, oc shielding, od LES region.
fn t_des_core(c: u32, nu: real) {
    let k = ia[c];
    let nut = ic[c];
    let f1 = id[c];
    let s2 = ie[c];
    let w2 = ig[c];
    let d = ih[c];
    let h = ii[c];
    let l_rans = sqrt(max(k, real(0))) / (T_BETA_STAR * max(ib[c], TINY));
    let c_des = f1 * D_C_DES0 + (real(1) - f1) * D_C_DES1;
    let uij = sqrt(real(0.5) * (max(s2, real(0)) + max(w2, real(0))));
    var l: real;
    var shield: real;
    if (p.i0 == 0u) {
        l = min(l_rans, c_des * h);
        shield = real(1);
    } else if (p.i0 == 1u) {
        let fd = real(1) - rtanh(d_cube(D_C_D1 * d_r(nut + nu, uij, d)));
        l = l_rans - fd * max(l_rans - c_des * h, real(0));
        shield = fd;
    } else {
        let r_dt = d_r(nut, uij, d);
        let r_dl = d_r(nu, uij, d);
        let alpha = real(0.25) - d / h;
        let f_b = min(real(2) * rexp(real(-9) * alpha * alpha), real(1));
        let f_dt = real(1) - rtanh(d_cube(D_C_DT1 * r_dt));
        let ft = max(real(1) - f_dt, f_b);
        var f_e1: real;
        if (alpha >= real(0)) {
            f_e1 = real(2) * rexp(real(-11.09) * alpha * alpha);
        } else {
            f_e1 = real(2) * rexp(real(-9) * alpha * alpha);
        }
        let f_t = rtanh(d_cube(D_C_T * D_C_T * r_dt));
        let f_l = rtanh(d_pow10(D_C_L * D_C_L * r_dl));
        let f_e2 = real(1) - max(f_t, f_l);
        let fe = max(f_e1 - real(1), real(0)) * f_e2;
        let delta = min(D_C_W * max(d, h), h);
        let l_les = c_des * delta;
        l = ft * (real(1) + fe) * l_rans + (real(1) - ft) * l_les;
        shield = real(1) - ft;
    }
    oc[c] = shield;
    oa[c] = real(1);
    if (l < real(0.999) * l_rans) { od[c] = real(1); } else { od[c] = real(0); }
    l = max(l, TINY);
    if (l_rans > real(0)) { oa[c] = l_rans / l; }
}

// The upwind weight of the hybrid convection of the cell (the sigma of Des::sst).  ic nu_t, id F1, ie S^2, ig W^2, ii h_max.
fn t_des_sigma(c: u32, nu: real, tau: real, cmu15: real) -> real {
    let f1 = id[c];
    let c_des = f1 * D_C_DES0 + (real(1) - f1) * D_C_DES1;
    return d_hybrid_blend(nu, ic[c], sqrt(max(ie[c], real(0))), sqrt(max(ig[c], real(0))), c_des * ii[c], tau, cmu15);
}

// ia k, ib omega, ic nu_t of the last update, id F1, ie S^2, ig W^2, ih the wall distance, ii h_max (cells);
// sc [nu, tau, C_mu^1.5]; oa factor, ob sigma, oc shielding, od LES region.
@compute @workgroup_size(256)
fn k_t_des(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    t_des_core(c, sc[0]);
    ob[c] = t_des_sigma(c, sc[0], sc[1], sc[2]);
}

// The same with the molecular viscosity of every cell from the array ij (a non-Newtonian fluid), in two kernels (the first
// binds one array more than the second and no constants, so neither goes over the 13 storage buffers the device operators
// stay within): the factor, shielding and LES region here, with the roles of k_t_des but for sc and ob; ij the viscosity.
@compute @workgroup_size(256)
fn k_t_des_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    t_des_core(c, ij[c]);
}

// ... and the upwind weight here: ic nu_t, id F1, ie S^2, ig W^2, ii h_max, ij the viscosity (cells); sc [tau, C_mu^1.5]; oa sigma.
@compute @workgroup_size(256)
fn k_t_des_sigma_v(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = t_des_sigma(c, ij[c], sc[0], sc[1]);
}

// ---- tests of the math library ------------------------------------------------------------------------------

// oa = exp(ia), ob = log(|ia| + 1), oc = tanh(ia) (the library of turb.rs against the host's).
@compute @workgroup_size(256)
fn k_t_math(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = rexp(ia[i]);
    ob[i] = rlog(abs(ia[i]) + real(1));
    oc[i] = rtanh(ia[i]);
}
