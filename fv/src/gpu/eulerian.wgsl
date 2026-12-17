// Kernels of the Eulerian two-fluid solver on the device (eulerian/mod.rs, `TwoFluid`).  Concatenated after viscosity.wgsl, so it
// uses the helpers of fv.wgsl (`gid`, `dotv`, `sf_at`, `dl_at`, `bc_kind`, `V`), the reductions of simple.wgsl and alpha.wgsl
// (`a_s0` .. `a_s3`, `a_reduce_max`, `a_reduce_sum`) and the 64-bit mathematics of the prelude (`rexp`, `rlog`).  Names start with
// `eu_` or `k_eu_` so that they do not meet another file's.  Roles as in fv.wgsl; no kernel binds more than 13 arrays.
//
// The arrays (cells nc, faces nf, inner faces ni, boundary faces nb; a number per plane is `x[k * count + i]`):
//
//    u6      the velocities of the cells, continuous x y z then dispersed x y z (6 planes of nc); old6 the same at the start of the step
//    ub6     the same on the boundary faces (6 planes of nb)
//    pair8   per cell: 0 B_d = K/rho_d   1 B_c = K a/(ac rho_c)   2 c_vm,d   3 c_vm,c   4 nu_c   5 nu_d   6 nu_bit   7 K  (K = K/alpha_d times ... as `drag_per_fraction`)
//    f6      the explicit forces per unit mass, continuous (3 planes) then dispersed (3)
//    e2      the diagonal of each phase's momentum operator without the coupling (2 planes of nc)
//    h6      H of each phase and component (6 planes of nc)
//    hbya6   H/A of the two phases after the partial elimination of drag (6 planes), d4 its D_c, D_d, R_c, R_d (4 planes of nc)
//    ctl     the control block of the step (real numbers):
//              0 dt   1 largest sub-step Courant number   2 sub-steps n   3 dt / n   4 smallest alpha   5 largest alpha   6 volume of the
//              dispersed phase   7 0   8 (dt / n) / dt   9 volume added by keeping alpha in [0, 1]   10 Courant number of the step
//              11 largest |div flux| dt / V   12 non-finite flag   16 largest alpha before the sub-steps
//
// Every kernel that is encoded for a sub-step index k (`p.i0`) does nothing when k >= n (the host encodes the number of sub-steps it
// expects before it knows the count).  No float atomics: a cell gathers its faces in increasing face order, which is the order of the
// CPU's face loops, so the sums are the CPU's.

const EU_ALPHA_MIN: real = 1e-6;

// ---- packing ---------------------------------------------------------------------------------------------------------------

// The six velocity components of the cells in one array.  ia, ib, ic, id, ie, ig the components (uc x y z, ud x y z); oa u6.
@compute @workgroup_size(256)
fn k_eu_pack(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c];
    oa[p.nc + c] = ib[c];
    oa[2u * p.nc + c] = ic[c];
    oa[3u * p.nc + c] = id[c];
    oa[4u * p.nc + c] = ie[c];
    oa[5u * p.nc + c] = ig[c];
}

// The same for the boundary values (thread i is boundary face i, p.n = nb).  ia .. ig the components; oa ub6.
@compute @workgroup_size(256)
fn k_eu_packb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = ia[i];
    oa[p.n + i] = ib[i];
    oa[2u * p.n + i] = ic[i];
    oa[3u * p.n + i] = id[i];
    oa[4u * p.n + i] = ie[i];
    oa[5u * p.n + i] = ig[i];
}

// |S|^2 / (d.S) of every face (the CPU's `coef`), once per mesh.  sf, dlt; oa coef.
@compute @workgroup_size(256)
fn k_eu_coef(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let s = sf_at(f);
    let d = dl_at(f);
    oa[f] = dotv(s, s) / dotv(d, s);
}

// ---- the phase pair: drag laws, virtual mass (case/src/eulerian.rs `Pair`) ----------------------------------------------------
//
// sc: 0 rho_c  1 mu_c  2 rho_d  3 mu_d  4 d  5 Eotvos number  6 packing limit  7 ramp of the packing drag, min(0.05, packing / 2)
//     8 C_vm  9 Sato's coefficient  10 1 for bubbles and drops  11 1 / PACKING_DRAG
// p.i0 the law (0 Schiller-Naumann, 1 Ishii-Zuber, 2 Tomiyama, 3 Wen-Yu, 4 Gidaspow), p.i1 Tomiyama's contamination (0 pure, 1 slightly, 2 fully)

fn eu_pow(x: real, y: real) -> real { return rexp(y * rlog(x)); }

fn eu_sn(re: real) -> real {
    if (re >= real(1000)) { return real(0.44) * re; }
    return real(24) * (real(1) + real(0.15) * eu_pow(re, real(0.687)));
}

// C_D Re of the laws at the Reynolds number re0 (`Pair::cd_re`)
fn eu_cd_re(re0: real, law: u32, contamination: u32) -> real {
    let re = max(re0, real(0));
    if (law == 1u) {
        let viscous = real(24) * (real(1) + real(0.1) * eu_pow(re, real(0.75)));
        var inertial = real(0.45);
        if (sc[10] > real(0.5)) { inertial = min(real(2) / real(3) * sqrt(sc[5]), real(8) / real(3)); }
        return max(viscous, inertial * re);
    }
    if (law == 2u) {
        let eo = sc[5];
        let deformed = real(8) / real(3) * eo / (eo + real(4)) * re;
        let v = real(1) + real(0.15) * eu_pow(re, real(0.687));
        var viscous: real;
        if (contamination == 0u) {
            viscous = min(real(16) * v, real(48));
        } else if (contamination == 1u) {
            viscous = min(real(24) * v, real(72));
        } else {
            viscous = real(24) * v;
        }
        return max(viscous, deformed);
    }
    return eu_sn(re);
}

// how much the drag grows near the packing limit (`Pair::packing_factor`)
fn eu_packing_factor(a: real) -> real {
    let pk = sc[6];
    if (pk >= real(1)) { return real(1); }
    let r = clamp((pk - a) / sc[7], sc[11], real(1));
    return real(1) / r;
}

// K / alpha_d at the dispersed fraction alpha_d and the slip speed ur0 (`Pair::drag_per_fraction`)
fn eu_drag(alpha_d: real, ur0: real) -> real {
    let law = p.i0;
    let a = clamp(alpha_d, real(0), real(1));
    let ac = max(real(1) - a, EU_ALPHA_MIN);
    let ur = abs(ur0);
    let d = sc[4];
    let d2 = d * d;
    let re = sc[0] * ur * d / sc[1];
    var k: real;
    if (law == 3u || (law == 4u && ac > real(0.8))) {
        k = real(0.75) * eu_cd_re(ac * re, law, p.i1) * sc[1] / (d * d) * eu_pow(ac, real(-2.65));
    } else if (law == 4u) {
        k = real(150) * a * sc[1] / (ac * d2) + real(1.75) * sc[0] * ur / d;
    } else {
        k = real(0.75) * eu_cd_re(re, law, p.i1) * sc[1] / d2;
    }
    return k * eu_packing_factor(a);
}

// The drag law of the pair at one slip speed per item (for the tests: the sweep of the laws): ia alpha_d, ib |u_r|; oa K / alpha_d.
@compute @workgroup_size(256)
fn k_eu_dragsweep(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = eu_drag(ia[i], ib[i]);
}

// The drag, the virtual-mass factors and the viscosities of the cells (the first loop of `TwoFluid::correct`).  ia u6, ib alpha;
// oa pair8.  The eddy viscosity is zero here (laminar flow), so nu_c = mu_c / rho_c + nu_bit and nu_d = mu_d / rho_d.
@compute @workgroup_size(256)
fn k_eu_pair(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let a = ib[c];
    let ac = max(real(1) - a, EU_ALPHA_MIN);
    let ur = V(ia[3u * n + c] - ia[c], ia[4u * n + c] - ia[n + c], ia[5u * n + c] - ia[2u * n + c]);
    let urm = sqrt(dotv(ur, ur));
    let rc = sc[0];
    let rd = sc[2];
    let kd = eu_drag(a, urm);
    let nu_bit = sc[9] * a * sc[4] * urm;
    oa[c] = kd / rd;
    oa[n + c] = kd * a / ac / rc;
    oa[2u * n + c] = sc[8] * rc / rd;
    oa[3u * n + c] = sc[8] * a / ac;
    oa[4u * n + c] = sc[1] / rc + nu_bit;
    oa[5u * n + c] = sc[3] / rd;
    oa[6u * n + c] = nu_bit;
    oa[7u * n + c] = kd;
}

// u . grad(u_i) of the three components
fn eu_conv(u: V, g0: V, g1: V, g2: V) -> V { return V(dotv(u, g0), dotv(u, g1), dotv(u, g2)); }

// The explicit forces per unit mass of the virtual mass: the convective parts of the other phase's acceleration (f_d from the
// continuous phase's velocity and gradient, f_c from the dispersed phase's).  ia u6, ib pair8, ic id ie the gradients of uc x y z,
// ig ih ii the gradients of ud x y z (3 planes each); oa f6.
@compute @workgroup_size(256)
fn k_eu_force(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let uc = V(ia[c], ia[n + c], ia[2u * n + c]);
    let ud = V(ia[3u * n + c], ia[4u * n + c], ia[5u * n + c]);
    let cvd = ib[2u * n + c];
    let cvc = ib[3u * n + c];
    let fd = eu_conv(uc, V(ic[c], ic[n + c], ic[2u * n + c]), V(id[c], id[n + c], id[2u * n + c]), V(ie[c], ie[n + c], ie[2u * n + c]));
    let fc = eu_conv(ud, V(ig[c], ig[n + c], ig[2u * n + c]), V(ih[c], ih[n + c], ih[2u * n + c]), V(ii[c], ii[n + c], ii[2u * n + c]));
    oa[c] = real(0) + fc.x * cvc;
    oa[n + c] = real(0) + fc.y * cvc;
    oa[2u * n + c] = real(0) + fc.z * cvc;
    oa[3u * n + c] = real(0) + fd.x * cvd;
    oa[4u * n + c] = real(0) + fd.y * cvd;
    oa[5u * n + c] = real(0) + fd.z * cvd;
}

// ---- the momentum operator of a phase (`operator` in eulerian/mod.rs) ----------------------------------------------------------
//
// Per phase p.i0 (0 continuous, 1 dispersed): the face kernel makes the off-diagonal coefficients of the inner faces, the boundary
// kernel the diagonal share and the source of the boundary faces, the cell kernel adds up the diagonal and H.

// The off-diagonals of the inner faces (thread f, p.n = ni): upwind convection in non-conservative form (only what flows in counts)
// and the diffusion alpha_k,f nu_k,f |S|^2/(d.S), divided by the fraction of the cell the row belongs to.
// wt; ia alpha, ib pair8, ic the phase's volume flux, id coef; oa upper, ob lower.
@compute @workgroup_size(256)
fn k_eu_opface(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let ph = p.i0;
    let po = own[f];
    let q = nbr[f];
    let w = wt[f];
    let ap = ia[po];
    let aq = ia[q];
    let af = w * ap + (real(1) - w) * aq;
    let nu = (4u + ph) * p.nc;
    let nuf = w * ib[nu + po] + (real(1) - w) * ib[nu + q];
    var gam: real;
    var fp: real;
    var fq: real;
    if (ph == 0u) {
        gam = (real(1) - af) * nuf;
        fp = max(real(1) - ap, EU_ALPHA_MIN);
        fq = max(real(1) - aq, EU_ALPHA_MIN);
    } else {
        gam = af * nuf;
        fp = max(ap, EU_ALPHA_MIN);
        fq = max(aq, EU_ALPHA_MIN);
    }
    let cvo = (3u - ph) * p.nc;
    let d = gam * id[f];
    let gf = ic[f];
    var cp = real(0);
    var cq = real(0);
    if (gf >= real(0)) { cq = gf; } else { cp = -gf; }
    let tp = ((real(1) + ib[cvo + po]) * cp + d) / fp;
    let tq = ((real(1) + ib[cvo + q]) * cq + d) / fq;
    oa[f] = -tp;
    ob[f] = -tq;
}

// The boundary faces (thread i is face ni + i, p.n = nb): what flows in is convected with the face's velocity, and a fixed-velocity
// patch adds the diffusion; the share of the diagonal t (plane p.i0 of oa) and of the source of each component (t times the boundary
// velocity, planes 3 p.i0 + k of ob).  Empty faces do nothing.  own, fpat; ia alpha, ib pair8, ic the phase's conditions,
// id the phase's flux, ie coef, ig the boundary velocities (6 planes of nb); oa t, ob t u_b.
@compute @workgroup_size(256)
fn k_eu_opbnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let ph = p.i0;
    var t = real(0);
    var s0 = real(0);
    var s1 = real(0);
    var s2 = real(0);
    let kind = bc_kind(f);
    if (kind != K_EMPTY) {
        let po = own[f];
        let ap = ia[po];
        let nu = ib[(4u + ph) * p.nc + po];
        var gam: real;
        var fp: real;
        if (ph == 0u) {
            gam = (real(1) - ap) * nu;
            fp = max(real(1) - ap, EU_ALPHA_MIN);
        } else {
            gam = ap * nu;
            fp = max(ap, EU_ALPHA_MIN);
        }
        let inflow = max(-id[f], real(0)) * (real(1) + ib[(3u - ph) * p.nc + po]);
        var d = real(0);
        if (kind == K_FIXED) { d = gam * ie[f]; }
        t = (inflow + d) / fp;
        s0 = t * ig[(3u * ph) * p.n + i];
        s1 = t * ig[(3u * ph + 1u) * p.n + i];
        s2 = t * ig[(3u * ph + 2u) * p.n + i];
    }
    oa[ph * p.n + i] = t;
    ob[(3u * ph) * p.n + i] = s0;
    ob[(3u * ph + 1u) * p.n + i] = s1;
    ob[(3u * ph + 2u) * p.n + i] = s2;
}

// The diagonal e of the phase's operator (the time term V/dt and the shares of the faces, in increasing face order) and H, the
// boundary source less the neighbours' contributions, of each component.  own, nbr, cst, cfc, vol; ia upper, ib lower, ic t (2 planes
// of nb), id t u_b (6 planes of nb), ie u6, ig ctl (dt); oa e2 (plane p.i0), ob h6 (planes 3 p.i0 + k).
@compute @workgroup_size(256)
fn k_eu_opcell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let ph = p.i0;
    let nb = p.nf - p.ni;
    var e = vol[c] / ig[0];
    var s0 = real(0);
    var s1 = real(0);
    var s2 = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) { e = e - ia[f]; } else { e = e - ib[f]; }
        } else {
            let i = f - p.ni;
            e = e + ic[ph * nb + i];
            s0 = s0 + id[(3u * ph) * nb + i];
            s1 = s1 + id[(3u * ph + 1u) * nb + i];
            s2 = s2 + id[(3u * ph + 2u) * nb + i];
        }
    }
    let u0 = (3u * ph) * p.nc;
    let u1 = (3u * ph + 1u) * p.nc;
    let u2 = (3u * ph + 2u) * p.nc;
    var h0 = s0;
    var h1 = s1;
    var h2 = s2;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) {
                let q = nbr[f];
                h0 = h0 - ia[f] * ie[u0 + q];
                h1 = h1 - ia[f] * ie[u1 + q];
                h2 = h2 - ia[f] * ie[u2 + q];
            } else {
                let q = own[f];
                h0 = h0 - ib[f] * ie[u0 + q];
                h1 = h1 - ib[f] * ie[u1 + q];
                h2 = h2 - ib[f] * ie[u2 + q];
            }
        }
    }
    oa[ph * p.nc + c] = e;
    ob[u0 + c] = h0;
    ob[u1 + c] = h1;
    ob[u2 + c] = h2;
}

// ---- the partial elimination of drag ---------------------------------------------------------------------------------------------
//
// Each cell's 2 x 2 system of the two phases' velocities with drag and the virtual-mass acceleration is solved in terms of the pressure
// gradient: u_k = HbyA_k - D_k grad p + R_k f_b.  vol; ia h6, ib e2, ic pair8, id old6, ie f6, ig ctl (dt); sc [rho_c, rho_d];
// oa hbya6, ob d4 (D_c, D_d, R_c, R_d).
@compute @workgroup_size(256)
fn k_eu_elim(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let dt = ig[0];
    let rc = sc[0];
    let rd = sc[1];
    let v = vol[c];
    let bd = ic[c];
    let bc = ic[n + c];
    let cvd = ic[2u * n + c];
    let cvc = ic[3u * n + c];
    let b_c = v * (bc + cvc / dt);
    let b_d = v * (bd + cvd / dt);
    let e_c = ib[c];
    let e_d = ib[n + c];
    let a_c = e_c + b_c;
    let a_d = e_d + b_d;
    let det = b_c * e_d + e_c * b_d + e_c * e_d;
    for (var i = 0u; i < 3u; i = i + 1u) {
        let oc_ = id[i * n + c];
        let od_ = id[(3u + i) * n + c];
        let h_c = ia[i * n + c] + v * ((real(1) + cvc) * oc_ / dt - cvc * od_ / dt + ie[i * n + c]);
        let h_d = ia[(3u + i) * n + c] + v * ((real(1) + cvd) * od_ / dt - cvd * oc_ / dt + ie[(3u + i) * n + c]);
        oa[i * n + c] = (a_d * h_c + b_c * h_d) / det;
        oa[(3u + i) * n + c] = (a_c * h_d + b_d * h_c) / det;
    }
    ob[c] = v * (a_d / rc + b_c / rd) / det;
    ob[n + c] = v * (a_c / rd + b_d / rc) / det;
    ob[2u * n + c] = v * b_c / det;
    ob[3u * n + c] = v * a_c / det;
}

// ---- the pressure equation -------------------------------------------------------------------------------------------------------
//
// The predicted face fluxes of the phases, the coefficient of the pressure equation's face (the fraction-weighted sum of the phases'
// D, without |S|^2/(d.S), which the Laplacian operator multiplies in) and the mixture's predicted flux.  Thread f, p.n = ni.
// own, nbr, wt, sf; ia hbya6, ib d4, ic alpha; sc the buoyancy per unit mass f_b (3); oa star_c, ob star_d, oc gamma, od phi.
@compute @workgroup_size(256)
fn k_eu_pface(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let n = p.nc;
    let po = own[f];
    let q = nbr[f];
    let w = wt[f];
    let v = real(1) - w;
    let s = sf_at(f);
    let hc = V(w * ia[po] + v * ia[q], w * ia[n + po] + v * ia[n + q], w * ia[2u * n + po] + v * ia[2u * n + q]);
    let hd = V(w * ia[3u * n + po] + v * ia[3u * n + q], w * ia[4u * n + po] + v * ia[4u * n + q], w * ia[5u * n + po] + v * ia[5u * n + q]);
    let sb = sc[0] * s.x + sc[1] * s.y + sc[2] * s.z;
    let rcf = w * ib[2u * n + po] + v * ib[2u * n + q];
    let rdf = w * ib[3u * n + po] + v * ib[3u * n + q];
    let star_c = dotv(hc, s) + rcf * sb;
    let star_d = dotv(hd, s) + rdf * sb;
    let dfc = w * ib[po] + v * ib[q];
    let dfd = w * ib[n + po] + v * ib[n + q];
    let af = w * ic[po] + v * ic[q];
    oa[f] = star_c;
    ob[f] = star_d;
    oc[f] = (real(1) - af) * dfc + af * dfd;
    od[f] = (real(1) - af) * star_c + af * star_d;
}

// The source of the pressure equation: minus the divergence of the predicted mixture flux (every cell adds its inner faces' phi, and
// the fixed flux of the boundary faces that are not empty, in increasing face order), on top of what is in the source.
// own, cst, cfc, fpat; ia phi, ib the fixed fluxes of the boundary faces, ic the pressure's conditions; oa source.
@compute @workgroup_size(256)
fn k_eu_psrc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = oa[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) { s = s - ia[f]; } else { s = s + ia[f]; }
        } else if (bc_kind(f) != K_EMPTY) {
            s = s - ib[f - p.ni];
        }
    }
    oa[c] = s;
}

// The corrected fluxes of the inner faces: the predicted flux less D_f times the pressure difference, and the mixture's.  Thread f,
// p.n = ni.  own, nbr, wt; ia p, ib star_c, ic star_d, id d4, ie alpha, ig coef; oa phi_c, ob phi_d, oc flux.
@compute @workgroup_size(256)
fn k_eu_flux(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let n = p.nc;
    let po = own[f];
    let q = nbr[f];
    let w = wt[f];
    let v = real(1) - w;
    let dp = (ia[q] - ia[po]) * ig[f];
    let dfc = w * id[po] + v * id[q];
    let dfd = w * id[n + po] + v * id[n + q];
    let pc = ib[f] - dfc * dp;
    let pd = ic[f] - dfd * dp;
    let af = w * ie[po] + v * ie[q];
    oa[f] = pc;
    ob[f] = pd;
    oc[f] = (real(1) - af) * pc + af * pd;
}

// The pressure on the boundary faces, for the cell gradient: what makes the face's flux the fixed one (the cell's value plus
// (ext - fixed flux) / (D_f |S|^2/(d.S))), the cell's on empty faces.  Thread i is face ni + i, p.n = nb.  own, fpat, sf; ia p, ib hbya6,
// ic the pressure's conditions, id d4, ie alpha, ig coef, ih the fixed fluxes; sc f_b (3); oa the boundary values.
@compute @workgroup_size(256)
fn k_eu_pbnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let n = p.nc;
    let po = own[f];
    if (bc_kind(f) == K_EMPTY) {
        oa[i] = ia[po];
        return;
    }
    let s = sf_at(f);
    let af = ie[po];
    let sb = sc[0] * s.x + sc[1] * s.y + sc[2] * s.z;
    let hc = V(ib[po], ib[n + po], ib[2u * n + po]);
    let hd = V(ib[3u * n + po], ib[4u * n + po], ib[5u * n + po]);
    let ext = (real(1) - af) * (dotv(hc, s) + id[2u * n + po] * sb) + af * (dotv(hd, s) + id[3u * n + po] * sb);
    let gamma = ((real(1) - af) * id[po] + af * id[n + po]) * ig[f];
    var corr = real(0);
    if (gamma > real(0)) { corr = (ext - ih[i]) / gamma; }
    oa[i] = ia[po] + corr;
}

// The velocities from HbyA and the pressure gradient: u_k = HbyA_k - D_k grad p + R_k f_b, into the six component arrays of the cells,
// and the flag of a cell with a number that is not finite.  ia hbya6, ib d4, ic gp, id p; sc f_b (3); oa .. og the components
// (uc x y z, ud x y z), oh the flag.
@compute @workgroup_size(256)
fn k_eu_ucorr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let dc = ib[c];
    let dd = ib[n + c];
    let rcf = ib[2u * n + c];
    let rdf = ib[3u * n + c];
    let ux = ia[c] - dc * ic[c] + rcf * sc[0];
    let uy = ia[n + c] - dc * ic[n + c] + rcf * sc[1];
    let uz = ia[2u * n + c] - dc * ic[2u * n + c] + rcf * sc[2];
    let vx = ia[3u * n + c] - dd * ic[c] + rdf * sc[0];
    let vy = ia[4u * n + c] - dd * ic[n + c] + rdf * sc[1];
    let vz = ia[5u * n + c] - dd * ic[2u * n + c] + rdf * sc[2];
    oa[c] = ux;
    ob[c] = uy;
    oc[c] = uz;
    od[c] = vx;
    oe[c] = vy;
    og[c] = vz;
    let ok = finite(id[c]) && finite(ux) && finite(uy) && finite(uz) && finite(vx) && finite(vy) && finite(vz);
    oh[c] = select(real(1), real(0), ok);
}

// ---- the transport of the volume fraction ------------------------------------------------------------------------------------------

// How fast each cell's fluxes change with its fractions, times dt / V: sum of |flux| + lip |phi_d - phi_c| over the inner faces
// (the boundary faces of the closed box carry nothing).  own, cst, cfc, vol; ia flux, ib phi_c, ic phi_d, ig ctl (dt, largest alpha);
// sc [packing limit, ramp]; oa the numbers.
@compute @workgroup_size(256)
fn k_eu_rate(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let pk = sc[0];
    let ramp = sc[1];
    var lip = real(1);
    if (pk < real(1) && ig[16] > pk - real(2) * ramp) { lip = real(1) + real(1) / ramp; }
    var rate = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            rate = rate + (abs(ia[f]) + lip * abs(ic[f] - ib[f]));
        }
    }
    oa[c] = rate * ig[0] / vol[c];
}

// The number of sub-steps from the largest of the p.i0 workgroup maxima: n = clamp(ceil(worst / 0.45), 1, 1000), the sub-step dt / n
// and the weight of a sub-step's flux in the step's, 1 / n.  ia the maxima; oa ctl.
@compute @workgroup_size(256)
fn k_eu_nsub(@builtin(local_invocation_id) l: vec3<u32>) {
    var best = real(0);
    for (var k = l.x; k < p.i0; k = k + WG) { best = max(best, ia[k]); }
    a_s2[l.x] = best;
    a_reduce_max(l.x);
    if (l.x == 0u) {
        let worst = a_s2[0];
        let dt = oa[0];
        let n = min(max(ceil(worst / real(0.45)), real(1)), real(1000));
        let h = dt / n;
        oa[1] = worst;
        oa[2] = n;
        oa[3] = h;
        oa[8] = h / dt;
    }
}

// The face flux of the volume fraction in sub-step p.i0 (the upwind flux of the mixture and the monotone drift flux alpha_D (1 - alpha_R)
// s(alpha_R) phi_r, `TwoFluid::drift`), and the step's mean of it, gd += w g.  Thread f, p.n = ni.  own, nbr; ia alpha, ib flux, ic phi_c,
// id phi_d, ig ctl; sc [packing limit, ramp]; oa g, ob gd.
fn eu_stop(a: real) -> real {
    let pk = sc[0];
    if (pk >= real(1)) { return real(1); }
    return clamp((pk - a) / sc[1], real(0), real(1));
}

@compute @workgroup_size(256)
fn k_eu_aface(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    let ap = ia[own[f]];
    let aq = ia[nbr[f]];
    let fl = ib[f];
    var up = aq;
    if (fl >= real(0)) { up = ap; }
    let phi_r = id[f] - ic[f];
    var drift: real;
    if (phi_r >= real(0)) {
        drift = ap * (real(1) - aq) * eu_stop(aq) * phi_r;
    } else {
        drift = aq * (real(1) - ap) * eu_stop(ap) * phi_r;
    }
    let gf = up * fl + drift;
    oa[f] = gf;
    ob[f] = ob[f] + ig[8] * gf;
}

// The new volume fraction of sub-step p.i0, clipped to [0, 1] with the volume that took booked per cell (the sum over the sub-steps).
// own, cst, cfc, vol; ia g, ig ctl; oa alpha, ob clipped volume.
@compute @workgroup_size(256)
fn k_eu_aupd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    var change = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (own[f] == c) {
            change = change - ia[f];
        } else if (f < p.ni) {
            change = change + ia[f];
        }
    }
    var a = oa[c] + ig[3] * change / vol[c];
    if (a < real(0)) {
        ob[c] = ob[c] - a * vol[c];
        a = real(0);
    } else if (a > real(1)) {
        ob[c] = ob[c] - (a - real(1)) * vol[c];
        a = real(1);
    }
    oa[c] = a;
}

// The continuous phase's flux through the inner faces: the mixture's less the dispersed phase's.  Thread f, p.n = ni.  ia flux, ib gd; oa gc.
@compute @workgroup_size(256)
fn k_eu_gc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = ia[f] - ib[f];
}

// ---- statistics ------------------------------------------------------------------------------------------------------------------------

// The sum of ia over each workgroup of 256 items (i < p.n): oa[group].
@compute @workgroup_size(256)
fn k_eu_rsum(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let i = grp * WG + l.x;
    a_s0[l.x] = real(0);
    if (i < p.n) { a_s0[l.x] = ia[i]; }
    a_reduce_sum(l.x);
    if (l.x == 0u && grp * WG < p.n) { oa[grp] = a_s0[0]; }
}

// Per cell: the Courant number of the step, 0.5 max(sum |phi_c|, sum |phi_d|) dt / V over the faces that are not empty, and the
// continuity error |div flux| dt / V.  own, cst, cfc, fpat, vol; ia phi_c, ib phi_d, ic the pressure's conditions, id flux, ig ctl (dt);
// oa the Courant numbers, ob the continuity errors.
@compute @workgroup_size(256)
fn k_eu_cstat(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var sc_ = real(0);
    var sd_ = real(0);
    var dv = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni || bc_kind(f) != K_EMPTY) {
            sc_ = sc_ + abs(ia[f]);
            sd_ = sd_ + abs(ib[f]);
        }
        if (own[f] == c) {
            dv = dv + id[f];
        } else if (f < p.ni) {
            dv = dv - id[f];
        }
    }
    oa[c] = real(0.5) * max(sc_, sd_) * ig[0] / vol[c];
    ob[c] = abs(dv * ig[0] / vol[c]);
}
