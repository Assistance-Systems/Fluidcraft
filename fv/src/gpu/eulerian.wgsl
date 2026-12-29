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
//    hbya6   the velocities of the two phases after the partial elimination of drag where the pressure carries the mixture (6 planes): H/A and the
//            slip the weight gives them there
//    d4      how the net force on the mixture, grad p - alpha (rho_d - rho_c) g, changes them, D_c and D_d, then (1 - alpha) D_c + alpha D_d, and the
//            weight of the mixture beyond the continuous phase's, alpha (rho_d - rho_c), kg/m^3 (4 planes of nc)
//    carried the pressure difference across each face, from its owner to the other side, that carries that weight between the two sides, Pa (nf)
//    ik      (the open boundaries, work package E2) per boundary face, three planes of nb: the kind of its patch as a whole number (0 wall or slip:
//            nothing crosses it, 1 inlet, 2 pressure outlet, 3 degassing, 4 empty), then the dispersed fraction the patch carries (an inlet's, an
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
//    dia     (work packages E6 and E9) six planes of nc; see `frac` below for the first four; plane 4 the gas density of the cell (the pair's constant until the gas
//            is started) and plane 5 the two flags of the expanding gas (work package E9): number 0 says the gas is started, number 1 that the compressibility's pressure
//            `p_used` is valid.  Every kernel that takes the gas's density from the cell (the pair, the forces, the elimination,
//            the heat's heat capacity, the diameters and the volume scale) reads these two planes when its gas flag is on.
//    gst     (work package E9) the gas state of the cells, five planes of nc: 0 the gas mass per volume of mixture alpha rho, 1 the dilatation, 2 the compressibility,
//            3 the pressure the density was taken at, 4 the offset rho_c |g| (top - x.up) that makes the static pressure of the pressure p (a geometry: the host writes it)
//    frac    (the population balance, work package E6) the volume fraction of the size classes, 8 classes to an array, 8 planes of nc each (class 8 k + j of
//            chunk k is plane j; the planes of a last chunk past the last class are zero); share the donor shares of the chunk in the sub-step, 8 planes of nc;
//            tot the running total of the classes of a cell; dia the cells' diameters, 4 planes of nc: the Sauter mean diameter d32, the diameter the
//            interphase forces use (d32 times the cube root of the volume scale of the gas, 1 without gas expansion), and the Eotvos numbers of that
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
//              level weight, the degassing area, the expansion of the gas (sum of dilatation times volume; 0 without gas), the level flux of the whole surface
//              29 30 the volumes of the dispersed and the continuous phase (`volumes`)
//              14 15 the gas mass that came in and went out through the boundaries in the step's sub-steps (work package E9)   31 the gas mass at the start

//
// Every kernel that is encoded for a sub-step index k (`p.i0`) does nothing when k >= n (the host encodes the number of sub-steps it
// expects before it knows the count).  No float atomics: a cell gathers its faces in increasing face order, which is the order of the
// CPU's face loops, so the sums are the CPU's; the sums over faces and cells are trees of fixed shape.

const EU_ALPHA_MIN: real = 1e-6;

// the kinds of the boundary faces (`ik`)
const BK_INLET: u32 = 1u;
const BK_OUTLET: u32 = 2u;
const BK_DEGAS: u32 = 3u;
const BK_EMPTY: u32 = 4u;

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
    oa[f] = dotv(s, s) / diffusion_ds(d, s);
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
// population balance the diameter and the Eotvos number of a cell are its own, planes 1 and 2 of `dia`; else the pair's, sc[4] and sc[5]); oa pair8.  With
// expanding gas (p.i5 = 1, work package E9) the dispersed phase's density is the cell's own, plane 4 of `dia`, from the moment the flag in plane 5 says the gas
// is started (the pair's sc[2] before).  The continuous phase's viscosity is (mu_c / rho_c + nu_t) + nu_bit, Sato's bubble-induced part last as on the host, and the dispersed phase's mu_d / rho_d,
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
    var rd = sc[2];
    if (p.i5 == 1u && id[5u * n] > real(0.5)) { rd = id[4u * n + c]; }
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
    // the added mass is liquid that goes with the bubbles or particles: no more than there is
    var vm = sc[8];
    if (vm * a > ac) { vm = ac / a; }
    oa[2u * n + c] = vm * rc / rd;
    oa[3u * n + c] = vm * a / ac;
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
// array otherwise); sc and p.i0 .. p.i2 as above, p.i4 1 with expanding gas (work package E9: the dispersed phase's density is the cell's own, plane 4 of
// `dia`, once the flag in its plane 5 says the gas is started); oa f6.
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
    var rd = sc[1];
    if (p.i4 == 1u && il[5u * n] > real(0.5)) { rd = il[4u * n + c]; }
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
// Each cell's 2 x 2 system of the two phases' velocities with drag and the virtual-mass acceleration is solved in terms of the net force on the
// mixture, N = grad p - alpha (rho_d - rho_c) g: u_k = h_k - D_k N, with h_k the velocity where the pressure carries the mixture (H/A and the slip the
// weight gives the phases there).  vol; ia h6, ib e2, ic pair8, id old6, ie f6, ig ctl (dt), ih dia (read when p.i0 is 1, expanding gas: the
// dispersed phase's density is the cell's own, plane 4, once the flag in plane 5 says the gas is started), ii alpha; sc [rho_c, rho_d, gravity (3)];
// oa hbya6 (h_k), ob d4 (D_c, D_d, (1 - alpha) D_c + alpha D_d, alpha (rho_d - rho_c)).
@compute @workgroup_size(256)
fn k_eu_elim(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let dt = ig[0];
    let rc = sc[0];
    var rd = sc[1];
    if (p.i0 == 1u && ih[5u * n] > real(0.5)) { rd = ih[4u * n + c]; }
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
    // the slip: what the buoyancy (1 - rho_c / rho_d) g gives the phases, less D_k times the weight that is part of N (written out, so that nothing
    // cancels)
    let a = ii[c];
    let spare = max(real(1) - a, EU_ALPHA_MIN) - (real(1) - a);
    let kb = v * (real(1) - rc / rd) / det;
    let s_c = -kb * (a * rd / rc * e_d + spare * b_c);
    let s_d = kb * ((real(1) - a) * e_c - spare * b_c);
    for (var i = 0u; i < 3u; i = i + 1u) {
        let oc_ = id[i * n + c];
        let od_ = id[(3u + i) * n + c];
        let h_c = ia[i * n + c] + v * ((real(1) + cvc) * oc_ / dt - cvc * od_ / dt + ie[i * n + c]);
        let h_d = ia[(3u + i) * n + c] + v * ((real(1) + cvd) * od_ / dt - cvd * oc_ / dt + ie[(3u + i) * n + c]);
        oa[i * n + c] = (a_d * h_c + b_c * h_d) / det + s_c * sc[2u + i];
        oa[(3u + i) * n + c] = (a_c * h_d + b_d * h_c) / det + s_d * sc[2u + i];
    }
    let d_c = v * (a_d / rc + b_c / rd) / det;
    let d_d = v * (a_c / rd + b_d / rc) / det;
    ob[c] = d_c;
    ob[n + c] = d_d;
    ob[2u * n + c] = (real(1) - a) * d_c + a * d_d;
    ob[3u * n + c] = a * (rd - rc);
}

// ---- the pressure equation -------------------------------------------------------------------------------------------------------
//
// The pressure difference across every face that carries the weight the mixture has beyond the continuous phase's between its two sides (`carried` in
// `TwoFluid::correct`): what the pressure's own difference has beside it is the net force on the mixture, on the faces and, made of them, in the cells.
// Thread f, p.n = nf.  own, nbr, wt, dlt; ia d4 (the weight, plane 3); sc gravity (3); oa carried.
@compute @workgroup_size(256)
fn k_eu_carry(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let n = p.nc;
    var heavier = ia[3u * n + own[f]];
    if (f < p.ni) {
        let w = wt[f];
        heavier = w * heavier + (real(1) - w) * ia[3u * n + nbr[f]];
    }
    oa[f] = heavier * dotv(V(sc[0], sc[1], sc[2]), dl_at(f));
}

// The predicted face fluxes of the phases, the coefficient of the pressure equation's face (the mixture's D, without |S|^2/(d.S), which the Laplacian
// operator multiplies in) and the mixture's predicted flux.  The volume that goes through and the slip are interpolated between what the two cells have of
// each, not the phases' velocities with the face's fraction (a phase that is absent has a velocity too, and it would count as volume).  Thread f, p.n = ni.
// own, nbr, wt, sf; ia hbya6, ib d4, ic alpha, id carried, ie coef; oa star_c, ob star_d, oc gamma, od phi.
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
    // the two cells' phases through the face
    let pc = dotv(V(ia[po], ia[n + po], ia[2u * n + po]), s);
    let pd = dotv(V(ia[3u * n + po], ia[4u * n + po], ia[5u * n + po]), s);
    let qc = dotv(V(ia[q], ia[n + q], ia[2u * n + q]), s);
    let qd = dotv(V(ia[3u * n + q], ia[4u * n + q], ia[5u * n + q]), s);
    let ap = ic[po];
    let aq = ic[q];
    let volume = w * ((real(1) - ap) * pc + ap * pd) + v * ((real(1) - aq) * qc + aq * qd);
    let slip = w * (pd - pc) + v * (qd - qc);
    let d = w * ib[2u * n + po] + v * ib[2u * n + q];
    let d_slip = w * (ib[n + po] - ib[po]) + v * (ib[n + q] - ib[q]);
    let af = w * ap + v * aq;
    let load = ie[f] * id[f];
    oa[f] = volume - af * slip + (d - af * d_slip) * load;
    ob[f] = volume + (real(1) - af) * slip + (d + (real(1) - af) * d_slip) * load;
    oc[f] = d;
    od[f] = volume + d * load;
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

// The pressure outlets (thread i is face ni + i, p.n = nb; the other faces do nothing): the face's predicted fluxes from its cell's velocities, the
// coefficient of the pressure equation there (the pressure on the face is the patch's, a fixed value of the Laplacian) and the predicted
// mixture flux, which the source takes off.  own, sf; ia hbya6, ib d4, ic afb, id carried, ie coef, ik kinds; oa star_c, ob star_d, oc gamma, od ffix.
@compute @workgroup_size(256)
fn k_eu_obnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    if (bk_kind(i) != BK_OUTLET) { return; }
    let f = p.ni + i;
    let n = p.nc;
    let po = own[f];
    let s = sf_at(f);
    let hc = V(ia[po], ia[n + po], ia[2u * n + po]);
    let hd = V(ia[3u * n + po], ia[4u * n + po], ia[5u * n + po]);
    let load = ie[f] * id[f];
    let star_c = dotv(hc, s) + ib[po] * load;
    let star_d = dotv(hd, s) + ib[n + po] * load;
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
    // the phases' own D, as `k_eu_pface` has them
    let d = w * id[2u * n + po] + v * id[2u * n + q];
    let d_slip = w * (id[n + po] - id[po]) + v * (id[n + q] - id[q]);
    let af = w * ie[po] + v * ie[q];
    let pc = ib[f] - (d - af * d_slip) * dp;
    let pd = ic[f] - (d + (real(1) - af) * d_slip) * dp;
    oa[f] = pc;
    ob[f] = pd;
    oc[f] = (real(1) - af) * pc + af * pd;
}

// The pressure on the boundary faces, for the net force on the mixture in the cells beside them (`TwoFluid::correct`): at an inlet the one that gives the
// cell's phases together the volume that comes in there; at a wall, a slip plane and a degassing surface the one that leaves their volume's velocity towards
// the face as it was before the step; the cell's on empty faces; a pressure outlet has its patch's own (a fixed value of the pressure's field, left as it is).
// Thread i is face ni + i, p.n = nb.  own, sf; ia p, ib the fixed fluxes, ic d4, id hbya6, ie old6, ig alpha, ih carried, ii coef, ik kinds; oa the
// boundary values.
@compute @workgroup_size(256)
fn k_eu_pbnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let kind = bk_kind(i);
    if (kind == BK_OUTLET) { return; }
    let f = p.ni + i;
    let n = p.nc;
    let c = own[f];
    if (kind == BK_EMPTY) {
        oa[i] = ia[c];
        return;
    }
    let s = sf_at(f);
    let a = ig[c];
    let volume = (real(1) - a) * dotv(V(id[c], id[n + c], id[2u * n + c]), s) + a * dotv(V(id[3u * n + c], id[4u * n + c], id[5u * n + c]), s);
    var kept = ib[i];
    if (kind != BK_INLET) {
        kept = (real(1) - a) * dotv(V(ie[c], ie[n + c], ie[2u * n + c]), s) + a * dotv(V(ie[3u * n + c], ie[4u * n + c], ie[5u * n + c]), s);
    }
    oa[i] = ia[c] + ih[f] + (volume - kept) / (ic[2u * n + c] * ii[f]);
}

// The net force on the mixture in the cells, Pa/m: the least-squares gradient of the pressure (`k_grad_ls`) with the difference across every face less what
// the face carries, so that it is zero in a cell whose faces are all in balance.  The two sides of a face see its difference and its vector turned round, and
// the products the same.  own, nbr, cst, cfc, fpat, sf, dlt; ia p, ib the pressure on the boundary faces, ic its conditions, id carried; oa the net force.
@compute @workgroup_size(256)
fn k_eu_net(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var a: array<real, 9>;
    var b: array<real, 3>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        var d = dl_at(f);
        var w: real;
        if (f >= p.ni && bc_kind(f) == K_EMPTY) {
            // no variation across the thickness of a 2D mesh
            d = sf_at(f);
            w = real(1) / dotv(d, d);
        } else {
            w = real(1) / dotv(d, d);
            var other: real;
            if (f < p.ni) { other = ia[nbr[f]]; } else { other = ib[f - p.ni]; }
            let dp = w * (other - ia[own[f]] - id[f]);
            b[0] = b[0] + d.x * dp;
            b[1] = b[1] + d.y * dp;
            b[2] = b[2] + d.z * dp;
        }
        a[0] = a[0] + w * d.x * d.x;
        a[1] = a[1] + w * d.x * d.y;
        a[2] = a[2] + w * d.x * d.z;
        a[4] = a[4] + w * d.y * d.y;
        a[5] = a[5] + w * d.y * d.z;
        a[8] = a[8] + w * d.z * d.z;
    }
    a[3] = a[1];
    a[6] = a[2];
    a[7] = a[5];
    let r = solve3(a, b);
    oa[c] = r.x;
    oa[p.nc + c] = r.y;
    oa[2u * p.nc + c] = r.z;
}

// The velocities u_k = h_k - D_k N from the net force on the mixture, into the six component arrays of the cells, and the flag of a cell with a number that
// is not finite.  ia hbya6, ib d4, ic the net force, id p; oa .. og the components (uc x y z, ud x y z), oh the flag.
@compute @workgroup_size(256)
fn k_eu_ucorr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let dc = ib[c];
    let dd = ib[n + c];
    let ux = ia[c] - dc * ic[c];
    let uy = ia[n + c] - dc * ic[n + c];
    let uz = ia[2u * n + c] - dc * ic[2u * n + c];
    let vx = ia[3u * n + c] - dd * ic[c];
    let vy = ia[4u * n + c] - dd * ic[n + c];
    let vz = ia[5u * n + c] - dd * ic[2u * n + c];
    oa[c] = ux;
    ob[c] = uy;
    oc[c] = uz;
    od[c] = vx;
    oe[c] = vy;
    og[c] = vz;
    // numbers, and speeds a flow can have (RUNAWAY^2)
    let ok = finite(id[c]) && finite(ux) && finite(uy) && finite(uz) && finite(vx) && finite(vy) && finite(vz)
        && ux * ux + uy * uy + uz * uz < real(1e12) && vx * vx + vy * vy + vz * vz < real(1e12);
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
// ib tot, ig ctl, ic poptab; oa frac.  p.i3 is the sub-step (nothing happens when it is not below the count of the control block), or 0xffffffff for a
// renormalisation outside the sub-steps (the gas's, work package E9, which runs once after the transport).
@compute @workgroup_size(256)
fn k_eu_renorm(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (p.i3 != 0xffffffffu && real(p.i3) >= ig[2]) { return; }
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

// The cube root of x > 0 (the host's `cbrt`): the exponential of a third of the logarithm and a Newton step.  The prelude's logarithm takes 1e-30 to 1e30; the
// ratios of densities of the gas's volume scale and the class sizes' ratios are far inside that, and below 1 the result is as good as above it (measured against
// the host's `cbrt` on the diameters of 6 x 30 cells, 1e-16 to 2.4e-16 of the diameter in 64-bit numbers).
fn eu_cbrt(x: real) -> real {
    let y = rexp(rlog(x) / real(3));
    return y - (y * y * y - x) / (real(3) * y * y);
}

// The Sauter mean diameter of the cells and what follows from it (`PopBal::update_d32`, `TwoFluid::pair_at`), chunk by chunk: the sums of the
// classes' fractions and of fractions over diameters run on in planes 2 and 3 of `dia` from the chunk before in class order (chunk 0 starts them), and
// the last chunk (bit 0 of p.i5) ends them: d32 = sum / sum of fractions over diameters, the diameter of the settings (poptab 0) where that is not above
// TINY, into plane 0.  Plane 1 is the diameter the interphase forces use, d32 times the cube root of the volume scale of the gas (rho_d of the settings over the
// cell's own, plane 4 of `dia`, once the flag in plane 5 says the gas is started, and with the flag of bit 2 of p.i5; 1 without gas expansion), plane 2 its Eotvos
// number g |rho_c - rho_d| d^2 / sigma (poptab 1 and 2, the host's order of operations; with the gas started g |rho_c - rho_d| of the cell, from the scalars
// rho_c, g and rho_d of the settings) and plane 3, with Tomiyama's lift (bit 1 of p.i5), the Eotvos number of the bubble's largest horizontal size
// d (1 + 0.163 Eo^0.757)^(1/3) (`Pair::eotvos_horizontal`), else 0.  A case with gas expansion and no population balance runs it with no classes (p.i1 = 0): the
// diameter is then the settings' (poptab 0).  ia frac, ic poptab; sc [rho_c, g, rho_d] (read with the flag of bit 2); oa dia.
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
    var scale_cbrt = real(1);
    var gdr = ic[1];
    if ((p.i5 & 4u) != 0u && oa[5u * n] > real(0.5)) {
        let rho = oa[4u * n + c];
        scale_cbrt = eu_cbrt(sc[2] / rho);
        gdr = sc[1] * abs(sc[0] - rho);
    }
    let d = d32 * scale_cbrt;
    let eo = gdr * d * d / ic[2];
    var eoh = real(0);
    if ((p.i5 & 2u) != 0u) {
        let dh = d * eu_cbrt(real(1) + real(0.163) * eu_pow(eo, real(0.757)));
        eoh = gdr * dh * dh / ic[2];
    }
    oa[c] = d32;
    oa[n + c] = d;
    oa[2u * n + c] = eo;
    oa[3u * n + c] = eoh;
}

// ---- the sources of the population balance (work package E7, `PopBal::sources` and `cell_sources` in eulerian/popbal.rs) -----------------
//
// Once in a step, after the transport and before the first corrector (`population_step`), coalescence and break-up move volume between the classes of
// every cell over the step.  Three kernels, then the Sauter diameters again (`k_eu_d32`):
//
//   k_eu_popeps   per cell the dissipation rate the kernels take, eps = 0.09 k^2 / nu_t where nu_t is above TINY and 0 else (`popbal::dissipation`; 0
//                 without turbulence: p.i0 = 0), and in a second plane the volume of a bubble against its reference volume, `scale` (1 without expanding
//                 gas; with it, once the gas is started, the cell's own: the dispersed density of the settings over the cell's own, plane 4 of `dia`;
//                 work package E9).  ia k, ib nu_t; oa popeps (2 planes of the p.n items).
//   k_eu_pop_src  one thread per cell, `cell_sources` of the host: the cell's classes (up to PS_NC) in private arrays, the coalescence rates of the pairs
//                 (Prince and Blanch's from the cell's dissipation rate and the diameters, or the constant one), the break-up rates of each class at the
//                 quadrature's nodes of the daughters' volume fraction (Luo and Svendsen's integral, or the constant frequency), then the adaptive inner
//                 loop (at most 400 steps of the length 0.2 / the fastest loss rate, the last one takes what is left of the step), where the fixed-pivot
//                 destination of a new bubble is read from the table (it depends on the class volumes only, and its weights are ratios), and at the end the
//                 classes are scaled to the cell's dispersed fraction.  A cell with a total of the classes below 1e-12, or without a dissipation rate where a
//                 kernel needs one, is left alone, and so is one in which no rate is above zero (the host's early return).
//                 p.i0 the number of classes, p.i1 the coalescence kernel (0 none, 1 constant, 2 Prince and Blanch), p.i2 the break-up kernel (0 none, 1
//                 constant, 2 Luo and Svendsen), p.i3 1 where a kernel needs the dissipation rate.  The classes are read and written in place in the chunks
//                 (the five arrays oa .. oe of 8 planes each: class 8 k + j is plane j of chunk k; the chunks past the case's last are any arrays of
//                 the same kind); the item count p.n is the planes' stride.  ia popeps, ib the table, ic ctl (dt in slot 0), id the flag that says the
//                 sources ran in this step (they do nothing when it is not 0: the first corrector's plan can run twice, a solve that is refused runs its
//                 assembly again, and the sources are not idempotent).
//   k_eu_popdone  sets the flag (one thread).  oa the flag.
//
// The table (`ib`), in the solver's precision: 0 rho_c, 1 the surface tension, 2 the larger of it and 1e-12, 3 nu_c, 4 the floor of the dissipation rate,
// 5 ln(initial film / final film), 6 Prince and Blanch's factor, 7 the constant coalescence rate, 8 the constant break-up frequency, 9 Luo and Svendsen's
// coefficient, 10 their beta; from PS_HEAD: the class volumes (nc), the diameters (nc), the 10 nodes f of the daughters' volume fraction on (0, 1/2) with
// their weights and the numbers f^(2/3) + (1 - f)^(2/3) - 1, the 5 nodes and weights of the 10-point Gauss rule on [-1, 1] (the inner rule's), then per
// pair j <= k (row by row) the destination of a bubble of the two classes' volumes, (class, weight there, weight in the next class), and per class k, node m
// and daughter (f, then 1 - f) the destination of the daughter (the same three numbers).

const PS_NC: u32 = 40u;
const PS_NT: u32 = 820u;
const PS_NB: u32 = 10u;
const PS_NQ: u32 = 10u;
const PS_HEAD: u32 = 16u;
const PS_PI: real = 3.141592653589793;

var<private> ps_a: array<real, 40>;
var<private> ps_n: array<real, 40>;
var<private> ps_dn: array<real, 40>;
var<private> ps_loss: array<real, 40>;
var<private> ps_xl: array<real, 40>;
var<private> ps_d: array<real, 40>;
var<private> ps_u2: array<real, 40>;
var<private> ps_h: array<real, 820>;
var<private> ps_g: array<real, 400>;
var<private> ps_q1: array<real, 10>;
var<private> ps_q2: array<real, 10>;

// The dissipation rate of each cell and the volume scale of its bubbles, rho_d of the settings (sc[0]) over the cell's own (plane 4 of `dia`, ic) once the gas is
// started (p.i1 = 1 with expanding gas and the flag in plane 5 of ic: work package E9), else 1 (`TwoFluid::volume_scale`).  ia k, ib nu_t, ic dia; oa popeps.
@compute @workgroup_size(256)
fn k_eu_popeps(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var e = real(0);
    if (p.i0 != 0u) {
        let nut = ib[c];
        if (nut > TINY) { e = real(0.09) * ia[c] * ia[c] / nut; }
    }
    oa[c] = e;
    var scale = real(1);
    if (p.i1 == 1u && ic[5u * p.n] > real(0.5)) { scale = sc[0] / ic[4u * p.n + c]; }
    oa[p.n + c] = scale;
}

// Class i of cell c in the chunks.
fn ps_get(i: u32, c: u32) -> real {
    let at = (i % 8u) * p.n + c;
    var v = real(0);
    switch (i / 8u) {
        case 0u: { v = oa[at]; }
        case 1u: { v = ob[at]; }
        case 2u: { v = oc[at]; }
        case 3u: { v = od[at]; }
        default: { v = oe[at]; }
    }
    return v;
}

fn ps_put(i: u32, c: u32, v: real) {
    let at = (i % 8u) * p.n + c;
    switch (i / 8u) {
        case 0u: { oa[at] = v; }
        case 1u: { ob[at] = v; }
        case 2u: { oc[at] = v; }
        case 3u: { od[at] = v; }
        default: { oe[at] = v; }
    }
}

@compute @workgroup_size(256)
fn k_eu_pop_src(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (id[0] != real(0)) { return; }
    let nc = p.i0;
    if (nc > PS_NC) { return; }
    // the classes of the cell and their total, in class order
    var total = real(0);
    for (var i = 0u; i < nc; i = i + 1u) {
        let v = ps_get(i, c);
        ps_a[i] = v;
        total = total + v;
    }
    let e = max(ia[c], ib[4]);
    if (total < real(1e-12) || (e <= real(0) && p.i3 != 0u)) { return; }
    let scale = ia[p.n + c];
    let dt = ic[0];
    let rho_c = ib[0];
    let cs = eu_cbrt(scale);
    for (var i = 0u; i < nc; i = i + 1u) {
        ps_xl[i] = ib[PS_HEAD + i] * scale;
        ps_d[i] = ib[PS_HEAD + nc + i] * cs;
    }
    let nodes = PS_HEAD + 2u * nc;
    let pairs = nodes + 40u;
    let brk = pairs + 3u * (nc * (nc + 1u) / 2u);

    // the coalescence rate of every pair of classes, h_jk (j <= k, row by row)
    var any_coal = false;
    if (p.i1 == 1u) { any_coal = ib[7] > real(0); }
    if (p.i1 == 2u) {
        let ce = eu_cbrt(e);
        for (var i = 0u; i < nc; i = i + 1u) {
            let u = real(1.4) * ce * eu_cbrt(ps_d[i]);
            ps_u2[i] = u * u;
        }
        var idx = 0u;
        for (var j = 0u; j < nc; j = j + 1u) {
            for (var k = j; k < nc; k = k + 1u) {
                let dj = ps_d[j];
                let dk = ps_d[k];
                let s = dj + dk;
                let theta = real(0.25) * PS_PI * (s * s) * sqrt(ps_u2[j] + ps_u2[k]);
                let r = real(0.5) / (real(1) / (real(0.5) * dj) + real(1) / (real(0.5) * dk));
                let t_drain = sqrt(r * r * r * rho_c / (real(16) * ib[2])) * ib[5];
                let tau = eu_pow(r, real(2) / real(3)) / ce;
                let lam = rexp(-(t_drain / tau));
                let h = ib[6] * theta * lam;
                ps_h[idx] = h;
                if (h > real(0)) { any_coal = true; }
                idx = idx + 1u;
            }
        }
    }

    // the break-up rate of every class at the nodes of the daughters' volume fraction, g_km at ps_g[10 k + m]
    var any_brk = false;
    if (p.i2 == 1u) {
        any_brk = true;
        for (var k = 0u; k < nc; k = k + 1u) {
            for (var m = 0u; m < PS_NB; m = m + 1u) {
                ps_g[PS_NB * k + m] = ib[nodes + PS_NB + m] * real(2) * ib[8];
            }
        }
    }
    if (p.i2 == 2u) {
        let nu = ib[3];
        let eta = sqrt(sqrt(nu * nu * nu / e));
        let e23 = eu_pow(e, real(2) / real(3));
        for (var k = 0u; k < nc; k = k + 1u) {
            let dk = ps_d[k];
            let xi_min = real(11.4) * eta / dk;
            if (xi_min >= real(1)) {
                for (var m = 0u; m < PS_NB; m = m + 1u) { ps_g[PS_NB * k + m] = real(0); }
                continue;
            }
            any_brk = true;
            let pre = ib[9] * max(real(1) - total, real(0)) * eu_cbrt(e / (dk * dk));
            let chi = real(12) * ib[1] / (ib[10] * rho_c * e23 * eu_pow(dk, real(5) / real(3)));
            // the inner rule on [ln xi_min, 0]: each node's weight times xi (1 + xi)^2 xi^(-11/3), and xi^(-11/3), with xi = exp(t) and
            // xi^(-11/3) = exp(-11 t / 3) (the same for every outer node)
            let lo = rlog(xi_min);
            let hh = real(0.5) * (real(0) - lo);
            let mm = real(0.5) * (lo + real(0));
            for (var q = 0u; q < 5u; q = q + 1u) {
                let gx = ib[nodes + 30u + q];
                let gw = ib[nodes + 35u + q];
                for (var side = 0u; side < 2u; side = side + 1u) {
                    var tq = mm - hh * gx;
                    if (side == 1u) { tq = mm + hh * gx; }
                    let wt = hh * gw;
                    let xi = rexp(tq);
                    let xm = rexp(tq * (real(-11) / real(3)));
                    let opx = real(1) + xi;
                    ps_q1[2u * q + side] = wt * xi * (opx * opx) * xm;
                    ps_q2[2u * q + side] = xm;
                }
            }
            for (var m = 0u; m < PS_NB; m = m + 1u) {
                let cf = ib[nodes + 2u * PS_NB + m];
                var integral = real(0);
                for (var q = 0u; q < PS_NQ; q = q + 1u) {
                    integral = integral + ps_q1[q] * rexp(-chi * cf * ps_q2[q]);
                }
                ps_g[PS_NB * k + m] = ib[nodes + PS_NB + m] * pre * integral;
            }
        }
    }
    if (!any_coal && !any_brk) { return; }

    // the inner loop
    var t = real(0);
    var guard = 0u;
    loop {
        if (!(t < dt && guard < 400u)) { break; }
        guard = guard + 1u;
        for (var i = 0u; i < nc; i = i + 1u) {
            ps_n[i] = ps_a[i] / ps_xl[i];
            ps_dn[i] = real(0);
            ps_loss[i] = real(0);
        }
        if (any_coal) {
            var idx = 0u;
            for (var j = 0u; j < nc; j = j + 1u) {
                let nj = ps_n[j];
                for (var k = j; k < nc; k = k + 1u) {
                    var hv = ib[7];
                    if (p.i1 == 2u) { hv = ps_h[idx]; }
                    // the loss rates, in the order of the host's sum over the partners k = 0, 1, ...
                    ps_loss[j] = ps_loss[j] + hv * ps_n[k];
                    if (k > j) { ps_loss[k] = ps_loss[k] + hv * nj; }
                    var half = real(1);
                    if (j == k) { half = real(0.5); }
                    let r = hv * nj * ps_n[k] * half;
                    if (r > real(0)) {
                        ps_dn[j] = ps_dn[j] - r;
                        ps_dn[k] = ps_dn[k] - r;
                        let at = pairs + 3u * idx;
                        let i0 = u32(ib[at]);
                        ps_dn[i0] = ps_dn[i0] + r * ib[at + 1u];
                        let w1 = ib[at + 2u];
                        if (w1 != real(0)) { ps_dn[i0 + 1u] = ps_dn[i0 + 1u] + r * w1; }
                    }
                    idx = idx + 1u;
                }
            }
        }
        if (any_brk) {
            for (var k = 0u; k < nc; k = k + 1u) {
                let nk = ps_n[k];
                for (var m = 0u; m < PS_NB; m = m + 1u) {
                    let gk = ps_g[PS_NB * k + m];
                    let r = gk * nk;
                    if (r > real(0)) {
                        ps_dn[k] = ps_dn[k] - r;
                        for (var side = 0u; side < 2u; side = side + 1u) {
                            let at = brk + 3u * ((PS_NB * k + m) * 2u + side);
                            let i0 = u32(ib[at]);
                            ps_dn[i0] = ps_dn[i0] + r * ib[at + 1u];
                            let w1 = ib[at + 2u];
                            if (w1 != real(0)) { ps_dn[i0 + 1u] = ps_dn[i0 + 1u] + r * w1; }
                        }
                        ps_loss[k] = ps_loss[k] + gk;
                    }
                }
            }
        }
        var fastest = real(0);
        for (var i = 0u; i < nc; i = i + 1u) { fastest = max(fastest, ps_loss[i]); }
        var h = dt - t;
        if (fastest > real(0)) { h = min(real(0.2) / fastest, dt - t); }
        if (guard == 400u) { h = dt - t; }
        for (var i = 0u; i < nc; i = i + 1u) {
            ps_a[i] = max(ps_a[i] + h * ps_dn[i] * ps_xl[i], real(0));
        }
        t = t + h;
    }
    // the scheme conserves the volume: scale away the round-off
    var after = real(0);
    for (var i = 0u; i < nc; i = i + 1u) { after = after + ps_a[i]; }
    var scale_back = real(1);
    if (after > real(0)) { scale_back = total / after; }
    for (var i = 0u; i < nc; i = i + 1u) {
        var v = ps_a[i];
        if (after > real(0)) { v = v * scale_back; }
        ps_put(i, c, v);
    }
}

// The flag that says the sources ran in this step.  oa the flag; one thread.
@compute @workgroup_size(256)
fn k_eu_popdone(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[0] = real(1);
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

// ---- heat between the phases (work package E8: `TwoFluid::heat_step` in eulerian/thermo.rs) -------------------------------------------------
//
// Once per step, after the transport and the population balance's sources and before the correctors: for each phase p.i0 (0 continuous, 1
// dispersed) the matrix of the implicit upwind convection with the phase's volume flux of the transport (`gc`, `gd`: the boundary faces' too) and the
// conduction between the cells, with the time term of the heat content (the fraction, floored at EU_ALPHA_MIN, times the volume over dt), two solves,
// and the exchange between the phases, integrated exactly over the step in each cell.  The matrices are made as the host makes them, in the order of
// its face loop: the inner faces' kernel makes the off-diagonals and the conduction coefficient d of the face, the boundary faces' the diagonal and
// source shares of every boundary face (its flux's, then its wall's), the cell kernel adds them to the time term in increasing face order.
//
//    tc td   the temperatures of the continuous and the dispersed phase (cells); q the heat of the last step, W/m^3; alpha_old the dispersed fraction before the
//            transport (the host's `alpha_old`)
//    tpar    the thermal condition of every boundary face, three planes of nb: the kind (0 none: an empty patch; 1 nothing but the phase's flux crosses; 2 a wall at a
//            given temperature; 3 a wall with a heat flux; 4 a wall with convection to the surroundings; 5 an inlet), then two numbers: the temperature of the
//            wall, its heat flux, or its heat transfer coefficient and the ambient temperature; the continuous and the dispersed phase's temperature of the inlet
//    hcell   two planes of nc: H = h a_i, W/(m^3 K), of the cell's slip and Sauter diameter (`interphase_coefficient`), and rho_d c_pd of the dispersed phase there
//    shares  three planes of nb: what the boundary face adds to the diagonal with the phase's flux, what it adds to the diagonal as a wall, what it adds to the source

// Per cell (the planes of the arrays have p.n = nc items, which a sweep of the tests may change): the interphase coefficient H = Nu k_c / d 6 alpha / d, with the particle Reynolds number of the cell's slip speed, rho_c |u_r| d / mu_c, and
// the Nusselt number of Ranz and Marshall, 2 + 0.6 Re^(1/2) Pr^(1/3) (p.i1 = 0; the cube root of Pr is a constant), or a constant one (p.i1 = 1); the
// diameter is the Sauter mean diameter the interphase forces use (the second plane of `dia`) with a population balance (p.i0 = 1) and the pair's otherwise;
// rho_d c_pd is the pair's constant, or with expanding gas (p.i2 = 1, work package E9) the cell's own density (plane 4 of `dia`) times c_pd (sc[7]) once the flag
// in plane 5 says the gas is started.  ia ib ic the continuous phase's velocity, id ie ig the dispersed phase's, ih alpha, ii dia (read when p.i0 is 1 or p.i2
// is 1); oa hcell; sc 0 rho_c, 1 mu_c, 2 k_c, 3 Pr^(1/3), 4 d, 5 Nu (constant model), 6 rho_d c_pd, 7 c_pd.  Binds 9 arrays and the constants.
@compute @workgroup_size(256)
fn k_eu_hprep(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let ur = V(id[c] - ia[c], ie[c] - ib[c], ig[c] - ic[c]);
    let urm = sqrt(dotv(ur, ur));
    var d = sc[4];
    if (p.i0 == 1u) { d = ii[p.n + c]; }
    let re = sc[0] * abs(urm) * d / sc[1];
    var nu = sc[5];
    if (p.i1 == 0u) { nu = real(2) + real(0.6) * sqrt(max(re, real(0))) * sc[3]; }
    oa[c] = nu * sc[2] / d * real(6) * ih[c] / d;
    var rcp = sc[6];
    if (p.i2 == 1u && ii[5u * p.n] > real(0.5)) { rcp = ii[4u * p.n + c] * sc[7]; }
    oa[p.n + c] = rcp;
}

// The time term of a phase's matrix: its fraction (1 - alpha, or alpha) floored, times the volume over dt, as the diagonal, and the same of the fraction
// before the transport times the old temperature as the source.  vol; ia alpha, ib alpha_old, ic the phase's old temperature, id ctl (dt); oa diag, ob
// source; p.i0 the phase.  Binds 7 arrays.
@compute @workgroup_size(256)
fn k_eu_hterm(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var a_new = ia[c];
    var a_old = ib[c];
    if (p.i0 == 0u) {
        a_new = real(1) - a_new;
        a_old = real(1) - a_old;
    }
    oa[c] = max(a_new, EU_ALPHA_MIN) * vol[c] / id[0];
    ob[c] = max(a_old, EU_ALPHA_MIN) * vol[c] / id[0] * ic[c];
}

// The inner faces (thread f, p.n = ni): the upwind convection, only what leaves a cell is on its diagonal and only what comes in is off it, and the
// conduction d = (the face's fraction of the phase) (the diffusivity per unit heat capacity, linear between the cells) |S|^2/(d.S) on both diagonals and
// in both triangles.  The continuous phase's diffusivity is k_c / (rho_c c_pc) plus the eddy viscosity over the turbulent Prandtl number (p.i1 = 1: id
// holds it), the dispersed phase's the eddy part alone and only where the case has it (p.i2 = 1).  own, nbr, wt; ia alpha, ib the phase's flux, ic coef,
// id nut; oa upper, ob lower, oc d; sc 0 k_c / (rho_c c_pc), 1 turbulent Prandtl number; p.i0 the phase.  Binds 11 arrays.
@compute @workgroup_size(256)
fn k_eu_hface(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    let q = nbr[f];
    let w = wt[f];
    let gf = ib[f];
    let fa = w * ia[po] + (real(1) - w) * ia[q];
    var af = fa;
    var dp = real(0);
    var dq = real(0);
    if (p.i0 == 0u) {
        af = real(1) - fa;
        dp = sc[0];
        dq = sc[0];
        if (p.i1 == 1u) {
            dp = dp + id[po] / sc[1];
            dq = dq + id[q] / sc[1];
        }
    } else if (p.i1 == 1u && p.i2 == 1u) {
        dp = id[po] / sc[1];
        dq = id[q] / sc[1];
    }
    let d = af * (w * dp + (real(1) - w) * dq) * ic[f];
    var up = real(0);
    var lo = real(0);
    if (gf >= real(0)) { lo = -gf; } else { up = gf; }
    if (d > real(0)) {
        up = up - d;
        lo = lo - d;
    }
    oa[f] = up;
    ob[f] = lo;
    oc[f] = d;
}

// The boundary faces (thread i is face ni + i, p.n = nb): nothing on the faces of empty patches; an inlet brings its temperature in with what flows in
// (a source, -g T) and otherwise what flows through carries the cell's temperature out (g on the diagonal, whatever its sign); a wall of the continuous phase
// adds its condition with the face's conduction through the wall treatment's effective conductivity, k_c plus rho_c c_pc (nu_w - nu_c)+ / Pr_t: a wall
// temperature T_w (cond on the diagonal, cond T_w on the source), a heat flux q (q |S| / (rho_c c_pc) on the source), or convection to the surroundings
// (the conductances of the outside, h |S|, and of the fluid next to the wall in series, g_eff / (rho_c c_pc) on the diagonal and times the ambient
// temperature on the source).  own, sf; ia alpha, ib the phase's flux, ic coef, id tpar, ie the turbulence's wall viscosity of the boundary faces (read
// when p.i1 = 1; nu_c otherwise); oa the shares; sc 0 rho_c c_pc, 1 k_c, 2 turbulent Prandtl number, 3 nu_c; p.i0 the phase.  Binds 9 arrays.
@compute @workgroup_size(256)
fn k_eu_hbnd(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    let kind = u32(id[i]);
    var dg = real(0);
    var dw = real(0);
    var s = real(0);
    if (kind != 0u) {
        let po = own[f];
        let gf = ib[f];
        if (kind == 5u && gf < real(0)) {
            var tin = id[p.n + i];
            if (p.i0 == 1u) { tin = id[2u * p.n + i]; }
            s = -(gf * tin);
        } else {
            dg = gf;
        }
        if (p.i0 == 0u && kind >= 2u && kind <= 4u) {
            let af = real(1) - ia[po];
            let sv = sf_at(f);
            let area = sqrt(dotv(sv, sv));
            var nuw = sc[3];
            if (p.i1 == 1u) { nuw = ie[i]; }
            let kw = sc[1] + sc[0] * max(nuw - sc[3], real(0)) / sc[2];
            let cond = af * kw * ic[f] / sc[0];
            if (kind == 2u) {
                dw = cond;
                s = cond * id[p.n + i];
            } else if (kind == 3u) {
                s = id[p.n + i] * area / sc[0];
            } else {
                let htc = id[p.n + i];
                var geff = real(0);
                if (htc * area > real(0)) {
                    geff = real(1) / (real(1) / (htc * area) + real(1) / max(af * kw * ic[f], TINY));
                }
                dw = geff / sc[0];
                s = geff / sc[0] * id[2u * p.n + i];
            }
        }
    }
    oa[i] = dg;
    oa[p.n + i] = dw;
    oa[2u * p.n + i] = s;
}

// The diagonal and the source of a phase's matrix: the time term (`k_eu_hterm`) and what every face of the cell adds to it, in increasing face order,
// as the host's loop over the faces does: the flux that leaves (the owner's side, g >= 0) or the one that comes in with its sign changed (the neighbour's
// side, g < 0) and the face's conduction d where it is above zero; a boundary face's shares.  own, nbr, cst, cfc; ia the phase's flux, ib d (inner faces),
// ic the shares of the boundary faces; oa diag, ob source (they hold the time term).  Binds 9 arrays.
@compute @workgroup_size(256)
fn k_eu_hcell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let nb = p.nf - p.ni;
    var diag = oa[c];
    var src = ob[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let gf = ia[f];
            if (own[f] == c) {
                if (gf >= real(0)) { diag = diag + gf; }
            } else {
                if (gf < real(0)) { diag = diag - gf; }
            }
            let d = ib[f];
            if (d > real(0)) { diag = diag + d; }
        } else {
            let i = f - p.ni;
            diag = diag + ic[i];
            diag = diag + ic[nb + i];
            src = src + ic[2u * nb + i];
        }
    }
    oa[c] = diag;
    ob[c] = src;
}

// The exchange between the phases over the step, exactly, in each cell (`heat_step`'s last loop): the heat-capacity-weighted mean of the two solved
// temperatures stays and their difference decays as exp(-dt H (1/C_c + 1/C_d)), C = alpha rho c_p; a cell without dispersed phase gives it the
// continuous phase's temperature; the heat of the cell is C_d times the change of the dispersed phase's temperature over dt.  Reads what the solves
// left and writes the answer elsewhere, so it can run again after every block of iterations.  ia the solved continuous temperature, ib the dispersed
// phase's, ic alpha, id hcell, ie ctl (dt); oa tc, ob td, oc q; sc 0 rho_c c_pc.  Binds 9 arrays.
@compute @workgroup_size(256)
fn k_eu_hexch(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let ad = ic[c];
    let t_c = ia[c];
    let before = ib[c];
    if (ad <= real(0)) {
        oa[c] = t_c;
        ob[c] = t_c;
        oc[c] = real(0);
        return;
    }
    let dt = ie[0];
    let cc = (real(1) - ad) * sc[0];
    let cd = ad * id[p.n + c];
    let mean = (cc * t_c + cd * before) / (cc + cd);
    let dtemp = (before - t_c) * rexp(-dt * id[c] * (real(1) / cc + real(1) / cd));
    let t_cn = mean - cd / (cc + cd) * dtemp;
    let t_dn = mean + cc / (cc + cd) * dtemp;
    oa[c] = t_cn;
    ob[c] = t_dn;
    oc[c] = cd * (t_dn - before) / dt;
}

// ---- expanding gas (work package E9: `GasState`, `init_gas`, `gas_update` and `gas_advect` in eulerian/thermo.rs) -----------------------------------------
//
// The dispersed phase is an ideal gas, rho_d = p_abs M / (R T_d) with p_abs = p_ref + the static pressure p + rho_c |g| (top - x.up); its mass alpha rho is
// carried with the dispersed volume flux and the donor cell's density, and the volume fraction follows from it.  The state is `gst` (see the head of this file) and
// planes 4 and 5 of `dia`: the density of every cell and the flags.  sc of the kernels that make the density: 0 p_ref, 1 M, 2 R, 3 the temperature of the
// settings (T_d is the heat's `td` of the cell where p.i0 is 1).
//
//   k_eu_gasinit  (`init_gas`, once, after the first projection) the density from the hydrostatic pressure, the mass alpha rho, and the flag that says it started.
//                 ia p, ib td, ic alpha; sc; oa gst (the mass, the offset), ob dia (the density, the flag).
//   k_eu_gas      (`gas_update`, after the transport) the density from the present pressure, the volume fraction from the mass (not above 1 - 1e-9), the dilatation
//                 (alpha - alpha_old) / dt + div(gd) / V with the divergence of the dispersed fluxes accumulated over the step (gathered over the cell's faces in increasing
//                 face order as the host's loop over the faces adds them), the compressibility alpha / p_abs, and the pressure the density was taken at.  Idempotent from
//                 the same pressure, mass, alpha_old and gd.  own, cst, cfc, vol; ia p, ib td, ic alpha_old, id gd, ie ctl (dt); sc; oa dia, ob alpha, og gst.  Binds 13.
//   k_eu_gasp     the gas's terms of the pressure equation: the dilatation the liquid must make room for, source += dilatation V, and, where the compressibility's
//                 pressure is valid (the flag of plane 5 of dia, number 1), the gas's response to the correction's pressure change, implicitly: diag += k,
//                 source += k p_used with k = compress V / dt.  vol; ia gst, ib dia, ic ctl (dt); oa source, ob diag.
//   k_eu_gpin     the pressure's level held in cell p.i0 (the cell highest against gravity) at the level 0: diag += diag, source += diag 0 (the host's `held`).  oa
//                 source, ob diag; one thread.
//   k_eu_gasadv   the gas mass carried in a sub-step with the sub-step's volume fluxes of the dispersed phase (`gas_advect`): each cell gathers its faces in increasing
//                 face order, an inner face carries the donor cell's density (the owner's where the flux is not negative), a boundary face the owner's, times
//                 td / td_in on an inlet that has a thermal condition (p.i1 = 1: the heat's temperature of the cell over the inlet's, `tpar`); the new mass is not
//                 below 0; each boundary face books what it carried in and out in its two accumulators (a sum over the sub-steps, split by the sign of the face's mass
//                 flux).  Nothing happens when the sub-step p.i0 is not below the count of the control block.  own, nbr, cst, cfc, vol; ia the face fluxes of the
//                 sub-step, ib dia, ic td, ie tpar, ig ctl (n and h in 2 and 3), ik kinds; oa gst (mass), ob the accumulators (2 planes of nb: in, out).  Binds 13.
//   k_eu_ctot     the running total of a cell's classes over a chunk (chunk 0 starts it): what the host's `renormalise` divides the new fraction by.  ia frac; oa tot.
//   k_eu_wsum     the sum over each workgroup of ia (plane p.i0 of the arrays of p.nc cells) times the cell's volume: oa[group].  vol.

@compute @workgroup_size(256)
fn k_eu_gasinit(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let ps = ia[c] + oa[4u * n + c];
    var t = sc[3];
    if (p.i0 == 1u) { t = ib[c]; }
    let rho = ((sc[0] + ps) * sc[1]) / (sc[2] * t);
    ob[4u * n + c] = rho;
    oa[c] = ic[c] * rho;
    if (c == 0u) { ob[5u * n] = real(1); }
}

@compute @workgroup_size(256)
fn k_eu_gas(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let ps = ia[c] + og[4u * n + c];
    var t = sc[3];
    if (p.i0 == 1u) { t = ib[c]; }
    let p_abs = sc[0] + ps;
    let rho = (p_abs * sc[1]) / (sc[2] * t);
    var div = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (own[f] == c) { div = div + id[f]; } else { div = div - id[f]; }
    }
    let a = clamp(og[c] / rho, real(0), real(1) - real(1e-9));
    og[n + c] = (a - ic[c]) / ie[0] + div / vol[c];
    og[2u * n + c] = a / p_abs;
    og[3u * n + c] = ia[c];
    ob[c] = a;
    oa[4u * n + c] = rho;
    if (c == 0u) { oa[5u * n + 1u] = real(1); }
}

@compute @workgroup_size(256)
fn k_eu_gasp(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    var s = oa[c] + ia[n + c] * vol[c];
    if (ib[5u * n + 1u] > real(0.5)) {
        let k = ia[2u * n + c] * vol[c] / ic[0];
        ob[c] = ob[c] + k;
        s = s + k * ia[3u * n + c];
    }
    oa[c] = s;
}

@compute @workgroup_size(256)
fn k_eu_gpin(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= 1u) { return; }
    let d0 = ob[p.i0];
    ob[p.i0] = d0 + d0;
    oa[p.i0] = oa[p.i0] + d0 * real(0);
}

@compute @workgroup_size(256)
fn k_eu_gasadv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    if (real(p.i0) >= ig[2]) { return; }
    let n = p.nc;
    let nbf = p.nf - p.ni;
    let h = ig[3];
    var change = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let gf = ia[f];
        if (gf == real(0)) { continue; }
        if (f < p.ni) {
            var donor = own[f];
            if (gf < real(0)) { donor = nbr[f]; }
            let mf = gf * ib[4u * n + donor];
            if (own[f] == c) { change = change - mf; } else { change = change + mf; }
        } else {
            let i = f - p.ni;
            var rho = ib[4u * n + c];
            if (p.i1 == 1u && bk_kind(i) == BK_INLET && ie[i] == real(5)) {
                rho = rho * ic[c] / ie[2u * nbf + i];
            }
            let mf = gf * rho;
            change = change - mf;
            if (mf >= real(0)) {
                ob[nbf + i] = ob[nbf + i] + mf * h;
            } else {
                ob[i] = ob[i] - mf * h;
            }
        }
    }
    oa[c] = max(oa[c] + h * change / vol[c], real(0));
}

@compute @workgroup_size(256)
fn k_eu_ctot(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var total = real(0);
    if (p.i0 > 0u) { total = oa[c]; }
    for (var j = 0u; j < p.i1; j = j + 1u) {
        total = total + ia[j * p.nc + c];
    }
    oa[c] = total;
}

@compute @workgroup_size(256)
fn k_eu_wsum(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_s0[l.x] = real(0);
    if (c < p.n) { a_s0[l.x] = ia[p.i0 * p.nc + c] * vol[c]; }
    a_reduce_sum(l.x);
    if (l.x == 0u && grp * WG < p.n) { oa[grp] = a_s0[0]; }
}
