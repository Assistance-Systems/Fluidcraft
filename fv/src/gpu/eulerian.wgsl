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
//    f6      the explicit forces per unit mass, continuous (3 planes) then dispersed (3): the convective parts of the virtual mass, the lift and the
//            wall lubrication (work packages E1 and E3)
//    wall4   (wall lubrication, work package E3) per cell, four planes of nc: the distance to the nearest no-slip wall (0 where there is none)
//            and the unit vector away from the wall, from the CPU solver's set-up (`TwoFluid::wall_y`, `wall_n`), uploaded once
//    e2      the diagonal of each phase's momentum operator without the coupling (2 planes of nc)
//    h6      H of each phase and component (6 planes of nc)
//    hbya6   H/A of the two phases after the partial elimination of drag (6 planes), d4 its D_c, D_d, R_c, R_d (4 planes of nc)
//    ik      (the open boundaries, work package E2) per boundary face, three planes of nb: the kind of its patch as a whole number (0 wall, slip or
//            empty: nothing crosses it, 1 inlet, 2 pressure outlet, 3 degassing), then the dispersed fraction the patch carries (an inlet's, an
//            outlet's for what flows back in), then (turbulence, work package E4) 1 on the faces of no-slip walls
//    nub     (turbulence) the continuous phase's viscosity of the momentum flux through each boundary face: the wall treatment's on a no-slip wall's,
//            the owner cell's elsewhere (`TwoFluid::viscous`), nb
//    dcell   (turbulent dispersion) the cells' diffusivity of the volume fraction, m^2/s, and dcf its face value times |S|^2/(d.S) on the inner faces
//    afb     the dispersed fraction the pressure equation weights the phases with on each boundary face (`TwoFluid::face_alpha`), nb
//    ffix    the flux through each boundary face that the pressure does not decide (`fixed_flux` of the CPU): an inlet's, a degassing
//            face's with its share of the level flux, an outlet's predicted flux; nb
//    level   the level flux of each degassing face (the CPU's `level`), nb
//    bsum    the faces' shares of the five sums of the level flux (degassing outflow, inflow, level weight, area), 4 planes of nb
//    bacc    the ledger's per-face accumulators of a step (dispersed in, dispersed out, continuous in, continuous out, level in, level out), 6 planes of nb
//    frac    (the population balance, work package E6) the volume fraction of the size classes, 8 classes to an array, 8 planes of nc each (class 8 k + j of
//            chunk k is plane j; the planes of a last chunk past the last class are zero); share the donor shares of the chunk in the sub-step, 8 planes of nc;
//            tot the running total of the classes of a cell; dia the cells' diameters, 4 planes of nc: the Sauter mean diameter d32, the diameter the
//            interphase forces use (d32 times the cube root of the volume scale of the gas, 1 until the gas is on the device), and the Eotvos numbers of that
//            diameter and of the bubble's largest horizontal size (Tomiyama's lift); poptab the class table: 0 the diameter of the settings (cells without
//            dispersed phase), 1 g |rho_c - rho_d|, 2 the surface tension, 3 free, then the class diameters (ncl), their volumes (ncl), the default
//            shares (ncl), each patch's inlet shares (ncl per patch) and one flag per patch (1 where the patch has shares of its own)
//    ctl     the control block of the step (real numbers):
//              0 dt   1 largest sub-step Courant number   2 sub-steps n   3 dt / n   4 smallest alpha   5 largest alpha   6 volume of the
//              dispersed phase   7 0   8 (dt / n) / dt   9 volume added by keeping alpha in [0, 1]   10 Courant number of the step
//              11 largest |div flux| dt / V   12 non-finite flag   13 Courant number of the face fluxes at a step of 1 s (`courant(1)`, for
//              the time-step control `max_dt`)   16 largest alpha before the sub-steps
//              17 .. 22 what crossed the boundaries in the step's sub-steps (volumes, split by sign per face and sub-step as the CPU's ledger
//              does): dispersed in, dispersed out, continuous in, continuous out, level in, level out
//              23 .. 28 the level flux of the last corrector: the dispersed phase's outflow through the degassing faces, the inlets' inflow, the
//              level weight, the degassing area, the expansion of the gas (0 until the gas is on the device), the level flux of the whole surface
//              29 30 the volumes of the dispersed and the continuous phase (`volumes`)
//              14 15 31 are free (work package E4 took none)
//
// Every kernel that is encoded for a sub-step index k (`p.i0`) does nothing when k >= n (the host encodes the number of sub-steps it
// expects before it knows the count).  No float atomics: a cell gathers its faces in increasing face order, which is the order of the
// CPU's face loops, so the sums are the CPU's; the sums over faces and cells are trees of fixed shape.

const EU_ALPHA_MIN: real = 1e-6;

// the kinds of the boundary faces (`ik`)
const BK_INLET: u32 = 1u;
const BK_OUTLET: u32 = 2u;
const BK_DEGAS: u32 = 3u;

// the kind and the fraction of the patch of boundary face i (the i-th after the inner faces)
fn bk_kind(i: u32) -> u32 { return u32(ik[i]); }
fn bk_alpha(i: u32) -> real { return ik[p.nf - p.ni + i]; }
// 1 on the faces of no-slip walls (the third plane of the kinds)
fn bk_wall(i: u32) -> real { return ik[2u * (p.nf - p.ni) + i]; }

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

// C_D Re of the laws at the Reynolds number re0 and the Eotvos number eo (`Pair::cd_re`)
fn eu_cd_re(re0: real, law: u32, contamination: u32, eo: real) -> real {
    let re = max(re0, real(0));
    if (law == 1u) {
        let viscous = real(24) * (real(1) + real(0.1) * eu_pow(re, real(0.75)));
        var inertial = real(0.45);
        if (sc[10] > real(0.5)) { inertial = min(real(2) / real(3) * sqrt(eo), real(8) / real(3)); }
        return max(viscous, inertial * re);
    }
    if (law == 2u) {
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

// K / alpha_d at the dispersed fraction alpha_d and the slip speed ur0 of bubbles of diameter d and Eotvos number eo (`Pair::drag_per_fraction`;
// the constants of the pair are sc[4] and sc[5], the cells of a population balance have their own)
fn eu_drag(alpha_d: real, ur0: real, d: real, eo: real) -> real {
    let law = p.i0;
    let a = clamp(alpha_d, real(0), real(1));
    let ac = max(real(1) - a, EU_ALPHA_MIN);
    let ur = abs(ur0);
    let d2 = d * d;
    let re = sc[0] * ur * d / sc[1];
    var k: real;
    if (law == 3u || (law == 4u && ac > real(0.8))) {
        k = real(0.75) * eu_cd_re(ac * re, law, p.i1, eo) * sc[1] / (d * d) * eu_pow(ac, real(-2.65));
    } else if (law == 4u) {
        k = real(150) * a * sc[1] / (ac * d2) + real(1.75) * sc[0] * ur / d;
    } else {
        k = real(0.75) * eu_cd_re(re, law, p.i1, eo) * sc[1] / d2;
    }
    return k * eu_packing_factor(a);
}

// The drag law of the pair at one slip speed per item (for the tests: the sweep of the laws): ia alpha_d, ib |u_r|; oa K / alpha_d.
@compute @workgroup_size(256)
fn k_eu_dragsweep(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = eu_drag(ia[i], ib[i], sc[4], sc[5]);
}

// The drag, the virtual-mass factors and the viscosities of the cells (the first loop of `TwoFluid::correct`).  ia u6, ib alpha, ic the
// turbulence's eddy viscosity (read when p.i2 is 1, any array otherwise), id the cells' diameters `dia` (read when p.i4 is 1, any array otherwise: with a
// population balance the diameter and the Eotvos number of a cell are its own, planes 1 and 2 of `dia`; else the pair's, sc[4] and sc[5]); oa pair8.  The
// continuous phase's viscosity is (mu_c / rho_c + nu_t) + nu_bit, Sato's bubble-induced part last as on the host, and the dispersed phase's mu_d / rho_d,
// plus nu_t when p.i3 is 1 (the continuous phase's eddy viscosity in the dispersed phase).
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
    var diam = sc[4];
    var eotv = sc[5];
    if (p.i4 == 1u) {
        diam = id[n + c];
        eotv = id[2u * n + c];
    }
    let kd = eu_drag(a, urm, diam, eotv);
    let nu_bit = sc[9] * a * diam * urm;
    var nut = real(0);
    if (p.i2 == 1u) { nut = ic[c]; }
    var nu_d = sc[3] / rd;
    if (p.i3 == 1u) { nu_d = nu_d + nut; }
    oa[c] = kd / rd;
    oa[n + c] = kd * a / ac / rc;
    oa[2u * n + c] = sc[8] * rc / rd;
    oa[3u * n + c] = sc[8] * a / ac;
    oa[4u * n + c] = (sc[1] / rc + nut) + nu_bit;
    oa[5u * n + c] = nu_d;
    oa[6u * n + c] = nu_bit;
    oa[7u * n + c] = kd;
}

// The continuous phase's viscosity of the momentum flux through every boundary face (`TwoFluid::viscous`): the wall treatment's on the faces of
// no-slip walls (the turbulence's `wall_nu`), the owner cell's elsewhere.  Thread i is boundary face i, p.n = nb.  own; ia the turbulence's wall
// viscosity of the boundary faces, ib pair8, ik the kinds; oa the viscosities.
@compute @workgroup_size(256)
fn k_eu_bnu(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    var nu = ib[4u * p.nc + own[p.ni + i]];
    if (bk_wall(i) > real(0.5)) { nu = ia[i]; }
    oa[i] = nu;
}

// ---- turbulent dispersion (`TwoFluid::dispersion_diffusivity`) -----------------------------------------------------------------
//
// The diffusivity of the volume fraction in the cells, m^2/s: Burns et al.'s nu_t / sigma / max(alpha_c, 0.2), or Lopez de Bertodano's
// C rho_c k / (K / alpha_d) with the drag law's K / alpha_d at the cell's slip speed.  ia ib ic the continuous phase's velocity components, id ie ig
// the dispersed phase's, ih alpha, ii nu_t, ij k, ik the cells' diameters `dia` (read when p.i3 is 1, a population balance: then the drag law has the
// cell's own diameter and Eotvos number as in k_eu_pair; any array otherwise); oa the cells' numbers; sc the pair's constants (see k_eu_pair) and, in
// slot 12, sigma or C; p.i0 and p.i1 the drag law as in k_eu_pair, p.i2 the model (1 Burns, 2 Lopez de Bertodano).
const EU_TD_ALPHA_C_FLOOR: real = 0.2;

@compute @workgroup_size(256)
fn k_eu_dcell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let a = ih[c];
    var d: real;
    if (p.i2 == 1u) {
        d = ii[c] / sc[12] / max(real(1) - a, EU_TD_ALPHA_C_FLOOR);
    } else {
        let ur = V(id[c] - ia[c], ie[c] - ib[c], ig[c] - ic[c]);
        var diam = sc[4];
        var eotv = sc[5];
        if (p.i3 == 1u) {
            diam = ik[p.nc + c];
            eotv = ik[2u * p.nc + c];
        }
        let kd = eu_drag(a, sqrt(dotv(ur, ur)), diam, eotv);
        d = sc[12] * sc[0] * ij[c] / max(kd, TINY);
    }
    oa[c] = d;
}

// The face diffusivity of the inner faces times |S|^2/(d.S), the weighted mean of the two cells' (`TwoFluid::dispersion_diffusivity`, then
// `d[f] * coef[f]` as the transport forms it).  Thread f, p.n = ni.  own, nbr, wt; ia the cells' diffusivities, ib coef; oa the numbers.
@compute @workgroup_size(256)
fn k_eu_dface(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let w = wt[f];
    let d = w * ia[own[f]] + (real(1) - w) * ia[nbr[f]];
    oa[f] = d * ib[f];
}

// u . grad(u_i) of the three components
fn eu_conv(u: V, g0: V, g1: V, g2: V) -> V { return V(dotv(u, g0), dotv(u, g1), dotv(u, g2)); }

// ---- the explicit forces: virtual mass, lift, wall lubrication (the first loop of `TwoFluid::correct`) --------------------------------------
//
// sc of k_eu_force and k_eu_liftsweep: 0 rho_c  1 rho_d  2 d  3 mu_c  4 the lift coefficient of the constant model  5 Eo_d, the Eotvos number of the
// bubble's largest horizontal size (`Pair::eotvos_horizontal`, set up on the host)  6 C_w1  7 C_w2 (Antal's)
// p.i0 1 with virtual mass, p.i1 the lift model (0 none, 1 constant, 2 Tomiyama's), p.i2 1 with wall lubrication

// tanh.  The prelude's `rtanh` is made of exp and loses its relative accuracy for small arguments (1 - 2 / (e^2x + 1) cancels), so below 0.1 the
// series of tanh stands in (its terms to x^15: the next is below 1e-19 of the value at 0.1).
fn eu_tanh(x: real) -> real {
    if (abs(x) >= real(0.1)) { return rtanh(x); }
    let z = x * x;
    var s = real(-929569) / real(638512875);
    s = real(21844) / real(6081075) + z * s;
    s = real(-1382) / real(155925) + z * s;
    s = real(62) / real(2835) + z * s;
    s = real(-17) / real(315) + z * s;
    s = real(2) / real(15) + z * s;
    s = real(-1) / real(3) + z * s;
    return x * (real(1) + z * s);
}

// Tomiyama's f(Eo_d) = 0.00105 Eo_d^3 - 0.0159 Eo_d^2 - 0.0204 Eo_d + 0.474 (`tomiyama_f`)
fn eu_tomiyama_f(eod: real) -> real {
    return real(0.00105) * (eod * eod * eod) - real(0.0159) * eod * eod - real(0.0204) * eod + real(0.474);
}

// The lift coefficient C_L at the slip speed ur >= 0 of bubbles of diameter d whose largest horizontal size has the Eotvos number eod
// (`Pair::lift_coefficient`; the pair's are sc[2] and sc[5]): none, the constant, or Tomiyama et al.'s min(0.288 tanh(0.121 Re), f(Eo_d)) below
// Eo_d = 4 and f(min(Eo_d, 10.7)) above (`tomiyama_lift`).
fn eu_lift(ur: real, d: real, eod: real) -> real {
    if (p.i1 == 1u) { return sc[4]; }
    if (p.i1 != 2u) { return real(0); }
    if (eod < real(4)) {
        let re = sc[0] * ur * d / sc[3];
        return min(real(0.288) * eu_tanh(real(0.121) * max(re, real(0))), eu_tomiyama_f(eod));
    }
    return eu_tomiyama_f(min(eod, real(10.7)));
}

// The lift coefficient at one slip speed per item (for the tests: the sweep of the models).  ia |u_r|; oa C_L.
@compute @workgroup_size(256)
fn k_eu_liftsweep(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = eu_lift(abs(ia[i]), sc[2], sc[5]);
}

// The explicit forces per unit mass, added in the CPU's order: the convective parts of the virtual mass (the other phase's acceleration: f_d from
// the continuous phase's velocity and gradient, f_c from the dispersed phase's), the lift force -C_L alpha_d rho_c (u_d - u_c) x curl u_c (on the
// dispersed phase, the opposite share on the continuous one) and Antal's wall lubrication along the unit vector away from the nearest no-slip wall,
// alpha_d rho_c |u_r,par|^2 / d max(0, C_w1 + C_w2 d / y).  ia u6, ib pair8, ic id ie the gradients of uc x y z, ig ih ii the gradients of ud x y z
// (3 planes each; the first three only are read without virtual mass), ij alpha, ik wall4, il the cells' diameters `dia` (read when p.i3 is 1, a
// population balance: then the cell's own diameter, plane 1, and Eotvos number of the largest horizontal size, plane 3, replace sc[2] and sc[5]; any
// array otherwise); sc and p.i0 .. p.i2 as above; oa f6.
@compute @workgroup_size(256)
fn k_eu_force(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let u_c = V(ia[c], ia[n + c], ia[2u * n + c]);
    let u_d = V(ia[3u * n + c], ia[4u * n + c], ia[5u * n + c]);
    let a = ij[c];
    let ac = max(real(1) - a, EU_ALPHA_MIN);
    let rc = sc[0];
    let rd = sc[1];
    var diam = sc[2];
    var eodh = sc[5];
    if (p.i3 == 1u) {
        diam = il[n + c];
        eodh = il[3u * n + c];
    }
    var f_c = V(real(0), real(0), real(0));
    var f_d = V(real(0), real(0), real(0));
    if (p.i0 == 1u) {
        let cvd = ib[2u * n + c];
        let cvc = ib[3u * n + c];
        let conv_d = eu_conv(u_c, V(ic[c], ic[n + c], ic[2u * n + c]), V(id[c], id[n + c], id[2u * n + c]), V(ie[c], ie[n + c], ie[2u * n + c]));
        let conv_c = eu_conv(u_d, V(ig[c], ig[n + c], ig[2u * n + c]), V(ih[c], ih[n + c], ih[2u * n + c]), V(ii[c], ii[n + c], ii[2u * n + c]));
        f_d = V(f_d.x + conv_d.x * cvd, f_d.y + conv_d.y * cvd, f_d.z + conv_d.z * cvd);
        f_c = V(f_c.x + conv_c.x * cvc, f_c.y + conv_c.y * cvc, f_c.z + conv_c.z * cvc);
    }
    let ur = subv(u_d, u_c);
    if (p.i1 != 0u) {
        let cl = eu_lift(sqrt(dotv(ur, ur)), diam, eodh);
        if (cl != real(0)) {
            // the curl of the continuous phase's velocity: gradient i, plane j is d u_i / d x_j
            let w = V(ie[n + c] - id[2u * n + c], ic[2u * n + c] - ie[c], id[c] - ic[n + c]);
            let lift = V(ur.y * w.z - ur.z * w.y, ur.z * w.x - ur.x * w.z, ur.x * w.y - ur.y * w.x);
            let kd = -cl * rc / rd;
            let kc = cl * a / ac;
            f_d = V(f_d.x + lift.x * kd, f_d.y + lift.y * kd, f_d.z + lift.z * kd);
            f_c = V(f_c.x + lift.x * kc, f_c.y + lift.y * kc, f_c.z + lift.z * kc);
        }
    }
    if (p.i2 == 1u) {
        // y is 0 where the case has no no-slip wall
        let y = ik[c];
        let strength = max(sc[6] + sc[7] * diam / max(y, TINY), real(0));
        if (strength > real(0) && y > real(0)) {
            let nl = V(ik[n + c], ik[2u * n + c], ik[3u * n + c]);
            let un = dotv(ur, nl);
            let par = V(ur.x - nl.x * un, ur.y - nl.y * un, ur.z - nl.z * un);
            let mag = dotv(par, par) / diam * strength;
            let fw = V(nl.x * mag, nl.y * mag, nl.z * mag);
            let kd = rc / rd;
            let kc = -a / ac;
            f_d = V(f_d.x + fw.x * kd, f_d.y + fw.y * kd, f_d.z + fw.z * kd);
            f_c = V(f_c.x + fw.x * kc, f_c.y + fw.y * kc, f_c.z + fw.z * kc);
        }
    }
    oa[c] = f_c.x;
    oa[n + c] = f_c.y;
    oa[2u * n + c] = f_c.z;
    oa[3u * n + c] = f_d.x;
    oa[4u * n + c] = f_d.y;
    oa[5u * n + c] = f_d.z;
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
// velocity, planes 3 p.i0 + k of ob).  Empty faces do nothing.  The diffusivity takes the face's fraction (an inlet's own), the division
// the cell's.  The continuous phase's viscosity is the one of the owner cell (pair8), or with a turbulence model (p.i1 = 1) the face's own
// (ii, from `k_eu_bnu`: the wall treatment's on a no-slip wall).  own, fpat; ia alpha, ib pair8, ic the phase's conditions, id the phase's flux,
// ie coef, ig the boundary velocities (6 planes of nb), ih afb, ii the faces' viscosities (read when p.i1 is 1); oa t, ob t u_b.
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
        let af = ih[i];
        var nu = ib[(4u + ph) * p.nc + po];
        if (ph == 0u && p.i1 == 1u) { nu = ii[i]; }
        var gam: real;
        var fp: real;
        if (ph == 0u) {
            gam = (real(1) - af) * nu;
            fp = max(real(1) - ap, EU_ALPHA_MIN);
        } else {
            gam = af * nu;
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

// ---- the open boundaries in the pressure equation (work package E2) -----------------------------------------------------------------
//
// The dispersed fraction of the boundary faces first (`TwoFluid::face_alpha`: an inlet's own, an outlet's for what flows back in, the
// cell's elsewhere), from the mixture flux of the last correction.  Thread i is face ni + i (p.n = nb).  own; ia alpha, ib flux, ik kinds; oa afb.
@compute @workgroup_size(256)
fn k_eu_afb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let kind = bk_kind(i);
    var a = ia[own[f]];
    if (kind == BK_INLET || (kind == BK_OUTLET && ib[f] < real(0))) { a = bk_alpha(i); }
    oa[i] = a;
}

// The predicted fluxes of the inlet and degassing faces and the faces' shares of the sums of the level flux: an inlet brings its patch's
// velocities (the mixture flux at the patch's fraction is its fixed flux), a degassing face lets the dispersed phase out with the velocity of
// its cell (never in) and the continuous phase not at all by itself (the level flux, from the sums, makes up the face's volume).  Per face
// the four terms of `bsum`: the dispersed phase's outflow through degassing faces, the fixed flux of the inlets, the degassing faces' level
// weight (continuous fraction times area) and their area.  Thread i is face ni + i (p.n = nb).  own, sf; ia u6, ib ub6, ic alpha, ik kinds;
// oa star_c, ob star_d (only these faces' entries are written), oc bsum.
@compute @workgroup_size(256)
fn k_eu_bstar(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nb = p.n;
    let f = p.ni + i;
    let kind = bk_kind(i);
    var degas_out = real(0);
    var inflow = real(0);
    var weight = real(0);
    var area = real(0);
    if (kind == BK_INLET) {
        let s = sf_at(f);
        let star_c = dotv(V(ib[i], ib[nb + i], ib[2u * nb + i]), s);
        let star_d = dotv(V(ib[3u * nb + i], ib[4u * nb + i], ib[5u * nb + i]), s);
        let a = bk_alpha(i);
        oa[f] = star_c;
        ob[f] = star_d;
        inflow = (real(1) - a) * star_c + a * star_d;
    } else if (kind == BK_DEGAS) {
        let s = sf_at(f);
        let po = own[f];
        let n = p.nc;
        let star_d = max(dotv(V(ia[3u * n + po], ia[4u * n + po], ia[5u * n + po]), s), real(0));
        let a = ic[po];
        let len = sqrt(dotv(s, s));
        oa[f] = real(0);
        ob[f] = star_d;
        degas_out = a * star_d;
        weight = (real(1) - a) * len;
        area = len;
    }
    oc[i] = degas_out;
    oc[nb + i] = inflow;
    oc[2u * nb + i] = weight;
    oc[3u * nb + i] = area;
}

// The sums of p.i1 planes of p.i0 numbers of ia into oa[p.i2 + plane], by one workgroup (dispatched over 256 threads): every thread adds each
// 256th number, then a tree of fixed shape, so the result does not depend on the scheduling.
@compute @workgroup_size(256)
fn k_eu_bsum(@builtin(local_invocation_id) l: vec3<u32>) {
    for (var q = 0u; q < p.i1; q = q + 1u) {
        var v = real(0);
        for (var k = l.x; k < p.i0; k = k + WG) { v = v + ia[q * p.i0 + k]; }
        a_s0[l.x] = v;
        a_reduce_sum(l.x);
        if (l.x == 0u) { oa[p.i2 + q] = a_s0[0]; }
        workgroupBarrier();
    }
}

// The level flux of the whole degassing surface: what the expansion of the gas leaves over after the inlets' inflow and the dispersed phase's
// outflow, when no boundary holds the pressure (p.i0 = 1), else none.  oa the control block (reads 23, 24 and 27, writes 28).  One thread.
@compute @workgroup_size(256)
fn k_eu_lvl(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= 1u) { return; }
    var t = real(0);
    if (p.i0 == 1u) { t = oa[27] - (oa[24] + oa[23]); }
    oa[28] = t;
}

// The fixed fluxes of the inlet and degassing faces and the phase fluxes through them, which the pressure does not change: an inlet's mixture
// flux at its patch's fraction, with the patch's phase fluxes; a degassing face's dispersed flux and its share of the level flux (by the
// continuous fraction of its cell, or by area when there is none), the continuous phase making up that share; nothing through the others.
// The pressure outlets' are made by `k_eu_obnd` and `k_eu_fout`.  Thread i is face ni + i (p.n = nb).  own, sf; ia alpha, ib star_c, ic star_d,
// ie ctl (reads 25, 26, 28), ik kinds; oa ffix, ob level, oc phi_c, od phi_d, oe flux.
@compute @workgroup_size(256)
fn k_eu_bfix(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let kind = bk_kind(i);
    if (kind == BK_OUTLET) { return; }
    var fixed = real(0);
    var lv = real(0);
    var pc = real(0);
    var pd = real(0);
    if (kind == BK_INLET) {
        let a = bk_alpha(i);
        pc = ib[f];
        pd = ic[f];
        fixed = (real(1) - a) * pc + a * pd;
    } else if (kind == BK_DEGAS) {
        let ap = ia[own[f]];
        let s = sf_at(f);
        let len = sqrt(dotv(s, s));
        let weight = ie[25];
        let area = ie[26];
        var share: real;
        if (weight > real(1e-12) * area) {
            share = (real(1) - ap) * len / weight;
        } else {
            share = len / max(area, TINY);
        }
        lv = ie[28] * share;
        fixed = ap * ic[f] + lv;
        pc = lv / max(real(1) - ap, EU_ALPHA_MIN);
        pd = ic[f];
    }
    oa[i] = fixed;
    ob[i] = lv;
    oc[f] = pc;
    od[f] = pd;
    oe[f] = fixed;
}

// The pressure outlets (thread i is face ni + i, p.n = nb; the other faces do nothing): the face's predicted fluxes from its cell's HbyA, the
// coefficient of the pressure equation there (the pressure on the face is the patch's, a fixed value of the Laplacian) and the predicted
// mixture flux, which the source takes off.  own, sf; ia hbya6, ib d4, ic afb, ik kinds; sc the buoyancy per unit mass f_b (3); oa star_c,
// ob star_d, oc gamma, od ffix.
@compute @workgroup_size(256)
fn k_eu_obnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    if (bk_kind(i) != BK_OUTLET) { return; }
    let f = p.ni + i;
    let n = p.nc;
    let po = own[f];
    let s = sf_at(f);
    let sb = sc[0] * s.x + sc[1] * s.y + sc[2] * s.z;
    let hc = V(ia[po], ia[n + po], ia[2u * n + po]);
    let hd = V(ia[3u * n + po], ia[4u * n + po], ia[5u * n + po]);
    let star_c = dotv(hc, s) + ib[2u * n + po] * sb;
    let star_d = dotv(hd, s) + ib[3u * n + po] * sb;
    let af = ic[i];
    oa[f] = star_c;
    ob[f] = star_d;
    oc[f] = (real(1) - af) * ib[po] + af * ib[n + po];
    od[i] = (real(1) - af) * star_c + af * star_d;
}

// The corrected fluxes through the pressure outlets: the predicted flux less D times the pressure difference to the patch's pressure, and the
// mixture's.  Thread i is face ni + i (p.n = nb; the other faces do nothing).  own; ia p, ib the pressure on the boundary faces, ic star_c,
// id star_d, ie d4, ig coef, ih afb, ik kinds; oa phi_c, ob phi_d, oc flux.
@compute @workgroup_size(256)
fn k_eu_fout(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    if (bk_kind(i) != BK_OUTLET) { return; }
    let f = p.ni + i;
    let n = p.nc;
    let po = own[f];
    let dp = (ib[i] - ia[po]) * ig[f];
    let pc = ic[f] - ie[po] * dp;
    let pd = id[f] - ie[n + po] * dp;
    let af = ih[i];
    oa[f] = pc;
    ob[f] = pd;
    oc[f] = (real(1) - af) * pc + af * pd;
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
// (ext - fixed flux) / (D_f |S|^2/(d.S))), the cell's on empty faces, the patch's own on the faces of a pressure outlet (a fixed value of
// the pressure's field, left as it is).  Thread i is face ni + i, p.n = nb.  own, fpat, sf; ia p, ib hbya6, ic the pressure's conditions,
// id d4, ie afb, ig coef, ih the fixed fluxes; sc f_b (3); oa the boundary values.
@compute @workgroup_size(256)
fn k_eu_pbnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let n = p.nc;
    let po = own[f];
    let kind = bc_kind(f);
    if (kind == K_FIXED) { return; }
    if (kind == K_EMPTY) {
        oa[i] = ia[po];
        return;
    }
    let s = sf_at(f);
    let af = ie[i];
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

// How fast each cell's fluxes change with its fractions, times dt / V: sum of |flux| + lip |phi_d - phi_c| over the inner faces and the
// pressure outlets, and what a degassing face lets the dispersed phase out with, max(phi_d, 0) (the other boundary faces carry nothing that
// depends on the cell's fraction).  own, cst, cfc, vol; ia flux, ib phi_c, ic phi_d, ig ctl (dt, largest alpha), ik kinds; sc [packing
// limit, ramp]; oa the numbers.  With turbulent dispersion (p.i0 = 1) an inner face adds 2 D |S|^2/(d.S) (id: the face's number, `k_eu_dface`).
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
            var r = abs(ia[f]) + lip * abs(ic[f] - ib[f]);
            if (p.i0 == 1u) { r = r + real(2) * id[f]; }
            rate = rate + r;
        } else {
            let kind = bk_kind(f - p.ni);
            if (kind == BK_OUTLET) {
                rate = rate + (abs(ia[f]) + lip * abs(ic[f] - ib[f]));
            } else if (kind == BK_DEGAS) {
                rate = rate + max(ic[f], real(0));
            }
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

// The monotone drift flux alpha_D (1 - alpha_R) s(alpha_R) phi_r of a face whose relative flux is phi_r (out of the owner when positive) between
// the owner's fraction ap and the other side's an (`TwoFluid::drift`); sc [packing limit, ramp].
fn eu_stop(a: real) -> real {
    let pk = sc[0];
    if (pk >= real(1)) { return real(1); }
    return clamp((pk - a) / sc[1], real(0), real(1));
}

fn eu_drift(ap: real, an: real, phi_r: real) -> real {
    if (phi_r >= real(0)) { return ap * (real(1) - an) * eu_stop(an) * phi_r; }
    return an * (real(1) - ap) * eu_stop(ap) * phi_r;
}

// The face flux of the volume fraction in sub-step p.i0 (the upwind flux of the mixture and the monotone drift flux), and the step's mean of
// it, gd += w g.  Thread f, p.n = ni.  With turbulent dispersion (p.i1 = 1) the flux also has the drift down the gradient, D |S|^2/(d.S) (aq - ap)
// less (ih: the face's number, `k_eu_dface`; any array otherwise).  own, nbr; ia alpha, ib flux, ic phi_c, id phi_d, ig ctl, ih the dispersion's
// face numbers; sc [packing limit, ramp]; oa g, ob gd.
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
    var gf = up * fl + eu_drift(ap, aq, id[f] - ic[f]);
    if (p.i1 == 1u) { gf = gf - ih[f] * (aq - ap); }
    oa[f] = gf;
    ob[f] = ob[f] + ig[8] * gf;
}

// The boundary faces' share of sub-step p.i0 (thread i is face ni + i, p.n = nb).  An inlet lets the patch's fraction in with the face's
// phase fluxes; a pressure outlet carries the cell's fraction out (the patch's back in) with the mixture's flux and the drift flux, the
// continuous phase the rest; a degassing face lets the dispersed phase out with what the cell has; the others nothing.  The dispersed flux
// is the face's entry of g, the step's means of both phases' fluxes add up in gd and gc, and what crossed is booked per face and sign in
// the ledger's accumulators (volumes: the flux times the sub-step), as the CPU's ledger is: continuous through a degassing face is the
// level flux.  own; ia alpha, ib flux, ic phi_c, id phi_d, ig ctl, ik kinds; sc [packing limit, ramp]; oa g, ob gd, oc gc, od bacc (6 planes
// of nb: dispersed in, dispersed out, continuous in, continuous out, level in, level out).
@compute @workgroup_size(256)
fn k_eu_abnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    let nb = p.n;
    let f = p.ni + i;
    let kind = bk_kind(i);
    let ap = ia[own[f]];
    let al = bk_alpha(i);
    var gd = real(0);
    var gc = real(0);
    if (kind == BK_INLET) {
        gd = al * id[f];
        gc = (real(1) - al) * ic[f];
    } else if (kind == BK_OUTLET) {
        var up = al;
        if (ib[f] >= real(0)) { up = ap; }
        gd = up * ib[f] + eu_drift(ap, al, id[f] - ic[f]);
        gc = ib[f] - gd;
    } else if (kind == BK_DEGAS) {
        gd = ap * max(id[f], real(0));
        gc = ib[f] - gd;
    }
    oa[f] = gd;
    ob[f] = ob[f] + ig[8] * gd;
    oc[f] = oc[f] + ig[8] * gc;
    let h = ig[3];
    if (gd >= real(0)) { od[nb + i] = od[nb + i] + gd * h; } else { od[i] = od[i] - gd * h; }
    if (kind == BK_DEGAS) {
        if (gc >= real(0)) { od[5u * nb + i] = od[5u * nb + i] + gc * h; } else { od[4u * nb + i] = od[4u * nb + i] - gc * h; }
    } else {
        if (gc >= real(0)) { od[3u * nb + i] = od[3u * nb + i] + gc * h; } else { od[2u * nb + i] = od[2u * nb + i] - gc * h; }
    }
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

// ---- the size classes of a population balance (work package E6, `PopBal` in eulerian/popbal.rs) ----------------------------------
//
// The transport of the classes in a sub-step and the Sauter mean diameter.  The classes are carried in chunks of 8: chunk k holds classes 8 k to 8 k + 7
// in the 8 planes of its array `frac`, one op per chunk with p.i0 the first class of the chunk, p.i1 the number of classes in it (8, fewer in the last
// chunk), p.i2 the number of classes in all (`ncl`), p.i3 the sub-step (as in k_eu_aface: nothing happens when it is not below the count n of the control
// block), p.i4 the number of patches, p.i5 the flags of `k_eu_d32`.  Every kernel binds the class table `poptab` as `ic` (see the head of this file).
//
// A sub-step is `k_eu_popshare` and `k_eu_popadv` for every chunk, run after the fluxes of the volume fraction and before its update (they need the
// fractions the sub-step began with), then, after the update, `k_eu_renorm` for every chunk.  The host's `advect` changes every cell by what flows
// through its faces in the shares of the donor cells, with the fractions the sub-step began with; the donors' shares are made first (`k_eu_popshare`)
// because the cells next to a donor change the classes of their own cells in the same dispatch.

const PT_HEAD: u32 = 4u;

// the class table: the diameter of class i, its default share, the share of patch pt's inlet, and 1 where the patch has shares of its own
fn pt_dia(i: u32) -> real { return ic[PT_HEAD + i]; }
fn pt_def(i: u32) -> real { return ic[PT_HEAD + 2u * p.i2 + i]; }
fn pt_inlet(pt: u32, i: u32) -> real { return ic[PT_HEAD + 3u * p.i2 + pt * p.i2 + i]; }
fn pt_has(pt: u32) -> real { return ic[PT_HEAD + (3u + p.i4) * p.i2 + pt]; }

// The share of each class in each cell's dispersed volume at the start of the sub-step (`PopBal::share_at`): the class's fraction over the cell's,
// the default share where there is no dispersed volume to speak of (above 1e-12).  ia alpha, ib frac, ig ctl, ic poptab; oa share.
@compute @workgroup_size(256)
fn k_eu_popshare(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i3) >= ig[2]) { return; }
    let a = ia[c];
    for (var j = 0u; j < p.i1; j = j + 1u) {
        if (a > real(1e-12)) {
            oa[j * p.nc + c] = ib[j * p.nc + c] / a;
        } else {
            oa[j * p.nc + c] = pt_def(p.i0 + j);
        }
    }
}

// The classes of a chunk carried with the dispersed volume flux of the faces (`PopBal::advect`): every face with a flux gives its class shares to the
// cell the flux goes into and takes them from the cell it comes out of, in increasing face order as the host's loop over the faces does.  The donor
// of an inner face is the owner when the flux is out of it (g >= 0), else the neighbour; a boundary face lets what flows out take the owner's shares
// and what flows in bring the patch's inlet shares where it has some (an inlet) and the default shares else.  The new fraction is
// max(0, frac + (h change) / V), h the sub-step; the cell's total of the classes, kept for `k_eu_renorm`, runs on from the chunk before (chunk 0
// starts it) in class order.  own, nbr, cst, cfc, fpat, vol; ia g (the face fluxes of the sub-step, `k_eu_aface` and `k_eu_abnd`), ib share, ig ctl,
// ic poptab; oa frac (read and written: a cell changes only its own classes), ob tot.
@compute @workgroup_size(256)
fn k_eu_popadv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i3) >= ig[2]) { return; }
    let n = p.nc;
    let m = p.i1;
    var change = array<real, 8>(real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let gf = ia[f];
        if (gf == real(0)) { continue; }
        let mine = own[f] == c;
        if (f < p.ni) {
            var donor = own[f];
            if (gf < real(0)) { donor = nbr[f]; }
            for (var j = 0u; j < m; j = j + 1u) {
                let q = gf * ib[j * n + donor];
                if (mine) { change[j] = change[j] - q; } else { change[j] = change[j] + q; }
            }
        } else if (gf >= real(0)) {
            for (var j = 0u; j < m; j = j + 1u) {
                let q = gf * ib[j * n + c];
                change[j] = change[j] - q;
            }
        } else {
            let pt = fpat[f - p.ni];
            let own_shares = pt_has(pt) > real(0.5);
            for (var j = 0u; j < m; j = j + 1u) {
                var share = pt_def(p.i0 + j);
                if (own_shares) { share = pt_inlet(pt, p.i0 + j); }
                let q = gf * share;
                change[j] = change[j] - q;
            }
        }
    }
    let h = ig[3];
    let v = vol[c];
    var total = real(0);
    if (p.i0 > 0u) { total = ob[c]; }
    for (var j = 0u; j < m; j = j + 1u) {
        let fr = max(oa[j * n + c] + (h * change[j]) / v, real(0));
        oa[j * n + c] = fr;
        total = total + fr;
    }
    ob[c] = total;
}

// The classes of a chunk scaled to sum to the cell's new volume fraction (`PopBal::renormalise`), after the update of the fractions: by alpha over the
// total of the classes, or where the total is nothing (below TINY) and there is dispersed volume, alpha times the default shares.  ia alpha (new),
// ib tot, ig ctl, ic poptab; oa frac.
@compute @workgroup_size(256)
fn k_eu_renorm(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i3) >= ig[2]) { return; }
    let a = ia[c];
    let t = ib[c];
    if (t > TINY) {
        let k = a / t;
        for (var j = 0u; j < p.i1; j = j + 1u) {
            oa[j * p.nc + c] = oa[j * p.nc + c] * k;
        }
    } else if (a > real(0)) {
        for (var j = 0u; j < p.i1; j = j + 1u) {
            oa[j * p.nc + c] = a * pt_def(p.i0 + j);
        }
    }
}

// The cube root of x >= 1 (the host's `cbrt`): the exponential of a third of the logarithm and a Newton step.
fn eu_cbrt(x: real) -> real {
    let y = rexp(rlog(x) / real(3));
    return y - (y * y * y - x) / (real(3) * y * y);
}

// The Sauter mean diameter of the cells and what follows from it (`PopBal::update_d32`, `TwoFluid::pair_at`), chunk by chunk: the sums of the
// classes' fractions and of fractions over diameters run on in planes 2 and 3 of `dia` from the chunk before in class order (chunk 0 starts them), and
// the last chunk (bit 0 of p.i5) ends them: d32 = sum / sum of fractions over diameters, the diameter of the settings (poptab 0) where that is not above
// TINY, into plane 0.  Plane 1 is the diameter the interphase forces use, d32 times the cube root of the volume scale of the gas (1 without gas
// expansion, which is not on the device: this is where its per-cell scale comes in), plane 2 its Eotvos number g |rho_c - rho_d| d^2 / sigma (poptab
// 1 and 2, the host's order of operations) and plane 3, with Tomiyama's lift (bit 1 of p.i5), the Eotvos number of the bubble's largest horizontal size
// d (1 + 0.163 Eo^0.757)^(1/3) (`Pair::eotvos_horizontal`), else 0.  ia frac, ic poptab; oa dia.
@compute @workgroup_size(256)
fn k_eu_d32(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    var v = real(0);
    var a = real(0);
    if (p.i0 > 0u) {
        v = oa[2u * n + c];
        a = oa[3u * n + c];
    }
    for (var j = 0u; j < p.i1; j = j + 1u) {
        let fr = ia[j * n + c];
        v = v + fr;
        a = a + fr / pt_dia(p.i0 + j);
    }
    if ((p.i5 & 1u) == 0u) {
        oa[2u * n + c] = v;
        oa[3u * n + c] = a;
        return;
    }
    var d32 = ic[0];
    if (a > TINY) { d32 = v / a; }
    let scale_cbrt = real(1);
    let d = d32 * scale_cbrt;
    let eo = ic[1] * d * d / ic[2];
    var eoh = real(0);
    if ((p.i5 & 2u) != 0u) {
        let dh = d * eu_cbrt(real(1) + real(0.163) * eu_pow(eo, real(0.757)));
        eoh = ic[1] * dh * dh / ic[2];
    }
    oa[c] = d32;
    oa[n + c] = d;
    oa[2u * n + c] = eo;
    oa[3u * n + c] = eoh;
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

// The volumes of the two phases of each workgroup of 256 cells, sum(alpha V) and sum((1 - alpha) V), in two planes of the p.i0 workgroups
// (`TwoFluid::volumes`).  vol; ia alpha; oa the partial sums.
@compute @workgroup_size(256)
fn k_eu_vsum(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_neutral(l.x);
    if (c < p.n) {
        a_s0[l.x] = ia[c] * vol[c];
        a_s3[l.x] = (real(1) - ia[c]) * vol[c];
    }
    a_reduce(l.x);
    if (l.x == 0u && grp * WG < p.n) {
        oa[grp] = a_s0[0];
        oa[p.i0 + grp] = a_s3[0];
    }
}

// The two volumes into the control block (slots p.i1 and p.i1 + 1) from the p.i0 partial sums of `k_eu_vsum`, by one workgroup.  ia the
// partial sums; oa ctl.
@compute @workgroup_size(256)
fn k_eu_vfin(@builtin(local_invocation_id) l: vec3<u32>) {
    a_neutral(l.x);
    for (var k = l.x; k < p.i0; k = k + WG) {
        a_s0[l.x] = a_s0[l.x] + ia[k];
        a_s3[l.x] = a_s3[l.x] + ia[p.i0 + k];
    }
    a_reduce(l.x);
    if (l.x == 0u) {
        oa[p.i1] = a_s0[0];
        oa[p.i1 + 1u] = a_s3[0];
    }
}

// Per cell: the Courant number of the step, 0.5 max(sum |phi_c|, sum |phi_d|) dt / V over the faces that are not empty, the same at a step of
// 1 s (`courant(1)`, which the time-step control `max_dt` takes the largest of), and the continuity error |div flux| dt / V.  own, cst, cfc,
// fpat, vol; ia phi_c, ib phi_d, ic the pressure's conditions, id flux, ig ctl (dt); oa the Courant numbers, ob the continuity errors, oc the
// Courant numbers at a step of 1 s.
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
    oc[c] = real(0.5) * max(sc_, sd_) * real(1) / vol[c];
}
