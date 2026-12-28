// Kernels of the compressible gas of the pressure-based solver on the device (GpuPbGas), after the operators of
// fv.wgsl and the kernels of simple.wgsl, whose head (precision, roles, the parameter block, helpers) is in front of
// this source. The arithmetic is written in the order of the CPU's (density.rs, allmach.rs, simple.rs, scalar.rs).
//
// Role convention as in fv.wgsl: a kernel binds only the roles its doc line names, and the constants it reads are in
// `sc` (they can be changed after the op is made) or in the integers `p.i0 ..` (fixed when it is made).

// the laminar viscosity at temperature t (Viscosity::at): kind 0 constant mu0, 1 Sutherland (mu0 at t0, S), 2 power
// law (mu0 at t0, exponent). The constants are sc[4] .. sc[6] of the kernels that use it.
fn pg_mu(t: real, kind: u32) -> real {
    if (kind == 0u) { return sc[4]; }
    if (kind == 1u) {
        let x = t / sc[5];
        return sc[4] * x * sqrt(x) * (sc[5] + sc[6]) / (t + sc[6]);
    }
    return sc[4] * rexp(sc[6] * rlog(max(t, real(1)) / sc[5]));
}

// ---- the state of the gas ---------------------------------------------------------------------------------------------

// The density, its response to the pressure and the viscosity of every cell from the temperature and the pressure
// (VariableDensity::update): r = rho / rho_ref = r0 (1 + rho_ref p / P_ref) with r0 = kq / (T rho_ref), psi = r0 rho_ref /
// P_ref, mu over rho_ref. r is relaxed in place: r += alpha (r_new - r).
// ia T, ib p; oa r (read and written), ob psi, oc mu / rho_ref.
// sc: 0 kq = P_ref M / R_u, 1 rho_ref, 2 P_ref, 3 alpha, 4 mu0, 5 t0, 6 s or n; p.i0 the viscosity law.
@compute @workgroup_size(256)
fn k_pg_state(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let t = max(ia[c], real(1));
    let r0 = sc[0] / t / sc[1];
    let psi = r0 * sc[1] / sc[2];
    let r = r0 * max(real(1) + sc[1] * ib[c] / sc[2], real(0.01));
    oa[c] = oa[c] + sc[3] * (r - oa[c]);
    ob[c] = psi;
    oc[c] = pg_mu(t, p.i0) / sc[1];
}

// The same on the boundary faces, without the relaxation: thread i is boundary face ni + i. ia T, ib p (boundary
// values); oa r, ob mu / rho_ref. sc as k_pg_state.
@compute @workgroup_size(256)
fn k_pg_stateb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let t = max(ia[i], real(1));
    oa[i] = sc[0] / t / sc[1] * max(real(1) + sc[1] * ib[i] / sc[2], real(0.01));
    ob[i] = pg_mu(t, p.i0) / sc[1];
}

// oa = ia * ib (one thread per item).
@compute @workgroup_size(256)
fn k_pg_mul(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = ia[i] * ib[i];
}

// oa = ia / vol (the dilatation from the divergence of the volume flux).
@compute @workgroup_size(256)
fn k_pg_overvol(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c] / vol[c];
}

// ---- continuity ----------------------------------------------------------------------------------------------------------

// The continuity error of a cell, (div F) + V d(r)/dt (VariableDensity::continuity_error; no mass source in a gas):
// ia the divergence of the mass flux, ib r, ic the old r, id the old-old r. vol; oa out.
// sc: 0 dt, 1 c0, 2 c1, 3 c2 (the coefficients of the density's time levels), 4 an old level there is (else the rate is 0), 5 an old-old level.
@compute @workgroup_size(256)
fn k_pg_cont(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var rate = real(0);
    if (sc[4] != real(0)) {
        var s = sc[1] * ib[c] - sc[2] * ic[c];
        if (sc[5] != real(0)) { s = s + sc[3] * id[c]; }
        rate = s / sc[0];
    }
    oa[c] = ia[c] + vol[c] * rate;
}

// What variable density adds to the matrix of a convected field the solver assembled for density one
// (VariableDensity::add_terms): the density in the time term, and minus the field times the continuity error on the diagonal.
// vol; ia the field's old level, ib its old-old, ic r, id the old r, ie the old-old r, ig the continuity error; oa diag, ob source.
// sc: 0 dt, 1 c0, 2 c1, 3 c2 (the coefficients of the field's time levels), 4 the field has an old level (a transient step), 5 it has an
// old-old level, 6 the density has an old level, 7 an old-old level.
@compute @workgroup_size(256)
fn k_pg_terms(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var d = oa[c];
    var s = ob[c];
    if (sc[4] != real(0)) {
        let k = vol[c] / sc[0];
        var r1 = ic[c];
        if (sc[6] != real(0)) { r1 = id[c]; }
        var r2 = r1;
        if (sc[7] != real(0)) { r2 = ie[c]; }
        d = d + sc[1] * (ic[c] - real(1)) * k;
        s = s + sc[2] * (r1 - real(1)) * k * ia[c];
        if (sc[5] != real(0)) {
            s = s - sc[3] * (r2 - real(1)) * k * ib[c];
        }
    }
    oa[c] = d - ig[c];
    ob[c] = s;
}

// ---- the viscous force of the dilatation -------------------------------------------------------------------------------

// The Green-Gauss gradient of a cell field from its linear face values (allmach::cell_gradients; a boundary face takes its
// cell's value, so ia has the owner's value there): own, cst, cfc, sf, vol; ia the face values; oa 3 planes of nc.
@compute @workgroup_size(256)
fn k_pg_ggrad(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var gx = real(0);
    var gy = real(0);
    var gz = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let s = sf_at(f);
        if (own[f] == c) {
            gx = gx + ia[f] * s.x;
            gy = gy + ia[f] * s.y;
            gz = gz + ia[f] * s.z;
        } else if (f < p.ni) {
            gx = gx - ia[f] * s.x;
            gy = gy - ia[f] * s.y;
            gz = gz - ia[f] * s.z;
        }
    }
    oa[c] = gx / vol[c];
    oa[p.nc + c] = gy / vol[c];
    oa[2u * p.nc + c] = gz / vol[c];
}

// The explicit part of the viscous force of the dilatation for velocity component p.i0 (Simple::dilatation_stress), times the volume,
// added to the source: d_j mu d_i u_j + (mu / 3) d_i theta - (2 / 3) theta d_i mu. vol; ia the gradient of mu (3 planes), ib, ic, id the
// gradients of the velocity components (3 planes each: [k nc + c] = d u_j / d x_k), ie mu, ig the gradient of theta (3 planes), ih theta;
// ob source.
@compute @workgroup_size(256)
fn k_pg_dilsrc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let i = p.i0;
    let nc = p.nc;
    var tr = ia[c] * ib[i * nc + c];
    tr = tr + ia[nc + c] * ic[i * nc + c];
    tr = tr + ia[2u * nc + c] * id[i * nc + c];
    let force = tr + ie[c] / real(3) * ig[i * nc + c] - real(2) / real(3) * ih[c] * ia[i * nc + c];
    ob[c] = ob[c] + vol[c] * force;
}

// The face diffusivity of the momentum of a gas, r_f (nu_f - nu) + mu_f (VariableDensity::momentum_gamma): ia r_f, ib nu_f, ic mu_f; oa out.
// sc[0] the reference viscosity nu.
@compute @workgroup_size(256)
fn k_pg_gamma(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = ia[f] * (ib[f] - sc[0]) + ic[f];
}

// ---- the pressure equation ---------------------------------------------------------------------------------------------

// The volume flux the pressure equation's own flux leaves: f_star = flux_hbya - corr / r_f. ia flux_hbya, ib corr, ic r_f; oa out.
@compute @workgroup_size(256)
fn k_pg_fstar(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = ia[f] - ib[f] / ic[f];
}

// The flux psi_up F*_f of the density's response to the pressure (VariableDensity::compressibility_flux): psi of the cell the volume flux
// comes from, 0 where it comes in through the boundary. own, nbr; ia f_star, ib psi (cells); oa out.
@compute @workgroup_size(256)
fn k_pg_gflux(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let q = ia[f];
    if (q >= real(0)) {
        oa[f] = ib[own[f]] * q;
    } else if (f < p.ni) {
        oa[f] = ib[nbr[f]] * q;
    } else {
        oa[f] = real(0);
    }
}

// The cell-based entries of the upwind convection matrix of the pressure (made apart, from the flux of k_pg_gflux) join the pressure
// matrix, and C p its source (VariableDensity::add_compressibility): own, nbr, cst, cfc; ia C.diag, ib C.upper, ic C.lower, id p;
// oa diag, ob source (they add).
@compute @workgroup_size(256)
fn k_pg_addc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = ia[c] * id[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) {
                s = s + ib[f] * id[nbr[f]];
            } else {
                s = s + ic[f] * id[own[f]];
            }
        }
    }
    oa[c] = oa[c] + ia[c];
    ob[c] = ob[c] + s;
}

// The off-diagonal entries of the same matrix: ia C.upper, ib C.lower; oa upper, ob lower (they add). One thread per inner face.
@compute @workgroup_size(256)
fn k_pg_addoff(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = oa[f] + ia[f];
    ob[f] = ob[f] + ib[f];
}

// The density's response to the pressure in time: k = V psi rate, diag += k, source += k p. The rate is sc[0] = c0 / dt of a transient step
// (p.i0 = 1) or the cell's pseudo-time rate ic (a steady run, p.i0 = 2). vol; ia psi, ib p, ic the pseudo rate; oa diag, ob source.
@compute @workgroup_size(256)
fn k_pg_ptime(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var rate = sc[0];
    if (p.i0 == 2u) { rate = ic[c]; }
    let k = vol[c] * ia[c] * rate;
    oa[c] = oa[c] + k;
    ob[c] = ob[c] + k * ib[c];
}

// The part of the face mass flux that the density's response to the pressure adds, psi_up F*_f (p_up - p*_up) (VariableDensity::
// compressibility_correction); 0 where the flow comes in through the boundary and where the pressure is given. own, nbr, fpat;
// ia g (k_pg_gflux), ib f_star, ic the pressure's conditions, id p, ie p*; oa out.
@compute @workgroup_size(256)
fn k_pg_extra(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var up = own[f];
    if (ib[f] < real(0)) {
        if (f < p.ni) {
            up = nbr[f];
        } else {
            oa[f] = real(0);
            return;
        }
    }
    if (f >= p.ni && bc_kind(f) == K_FIXED) {
        oa[f] = real(0);
        return;
    }
    oa[f] = ia[f] * (id[up] - ie[up]);
}

// The corrected mass flux and volume flux (VariableDensity::set_fluxes_with): Phi = r_f flux_hbya - corr + extra, 0 through a closed
// face; flux = Phi / r_f. ia flux_hbya, ib corr, ic r_f, id 1 on the closed faces (one per boundary face), ie extra; oa Phi, ob flux.
@compute @workgroup_size(256)
fn k_pg_mass(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var phi = ic[f] * ia[f] - ib[f] + ie[f];
    if (f >= p.ni && id[f - p.ni] != real(0)) { phi = real(0); }
    oa[f] = phi;
    ob[f] = phi / ic[f];
}

// The coefficient of a time level of the density in the transient Rhie-Chow correction of the flux of HbyA, (V / a) (r_level - 1) / dt
// with the diagonal a of k_old_diag
// (Simple::variable_density_face_terms: the face coefficient is its interpolation, and the correction on the inner faces is
// flux_hbya += c coef_f (F_old - F(u_old)), the arithmetic of k_rc_add): vol; ia diag, ib r_level; oa out; sc[0] dt.
@compute @workgroup_size(256)
fn k_pg_rdt(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = vol[c] / ia[c] * (ib[c] - real(1)) / sc[0];
}

// ---- the energy equation -----------------------------------------------------------------------------------------------

// The viscous heating of every cell, mu_eff (2 S:S - 2/3 theta^2) with mu_eff = mu + r nu_t (Simple::set_energy_source): ia, ib, ic the
// gradients of the velocity components (3 planes each: [j nc + c] = d u_i / d x_j), id theta, ie mu, ig r, ih nu_t (p.i0 = 1; else not
// read); oa out.
@compute @workgroup_size(256)
fn k_pg_heat(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let nc = p.nc;
    var gm: array<real, 9>;
    for (var j = 0u; j < 3u; j = j + 1u) {
        gm[j] = ia[j * nc + c];
        gm[3u + j] = ib[j * nc + c];
        gm[6u + j] = ic[j * nc + c];
    }
    var ss = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let s = real(0.5) * (gm[i * 3u + j] + gm[j * 3u + i]);
            ss = ss + s * s;
        }
    }
    var mu_eff = ie[c];
    if (p.i0 == 1u) { mu_eff = mu_eff + ig[c] * ih[c]; }
    oa[c] = mu_eff * (real(2) * ss - real(2) / real(3) * id[c] * id[c]);
}

// The pressure work and the viscous heating of the temperature, per unit volume and time (Simple::set_energy_source):
// (dp/dt + u . grad p + heating) / c_p. ia heating, ib, ic, id the velocity, ie grad p (3 planes), ig p, ih the old p, ii the old-old p; oa out.
// sc: 0 c_p, 1 dt, 2 c0, 3 c1, 4 c2, 5 a transient step with an old level of p, 6 an old-old level.
@compute @workgroup_size(256)
fn k_pg_work(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var dpdt = real(0);
    if (sc[5] != real(0)) {
        var s = sc[2] * ig[c] - sc[3] * ih[c];
        if (sc[6] != real(0)) { s = s + sc[4] * ii[c]; }
        dpdt = s / sc[1];
    }
    oa[c] = (dpdt + ib[c] * ie[c] + ic[c] * ie[p.nc + c] + id[c] * ie[2u * p.nc + c] + ia[c]) / sc[0];
}

// The rate of the pseudo-time term of a steady run (Simple::set_energy_source): (|u| + sound) (half the area of the cell's faces) /
// (V cfl), with the sound speed sqrt(c_p / (c_p - R) / psi) and R = 1 / (psi T). vol; ia, ib, ic the velocity, id psi, ie T, ig half the
// area of the faces; oa out; sc: 0 c_p, 1 the acoustic Courant number.
@compute @workgroup_size(256)
fn k_pg_pseudo(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let r_gas = real(1) / (id[c] * ie[c]);
    let sound = sqrt(sc[0] / (sc[0] - r_gas) / id[c]);
    let speed = sqrt(ia[c] * ia[c] + ib[c] * ib[c] + ic[c] * ic[c]);
    oa[c] = (speed + sound) * ig[c] / (vol[c] * sc[1]);
}

// The face diffusivity of the temperature of a gas, mu_f / Pr + r_f (g_f - D) (Simple::scalar_face_diffusivity) where g_f - D is the
// eddy part of the face (ic, with p.i0 = 1; else 0: k_pg_turbg makes it). ia mu_f, ib r_f, ic g_f - D on the faces; oa out; sc: 0 Pr.
@compute @workgroup_size(256)
fn k_pg_gammat(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var turb = real(0);
    if (p.i0 == 1u) { turb = ic[f]; }
    oa[f] = ia[f] / sc[0] + ib[f] * turb;
}

// Kader's temperature law of the wall (scalar.rs kader_t_plus): T+ at y+ for the molecular Prandtl number pr, beta(pr) from the host.
fn kader_t_plus(yp: real, pr: real, beta: real) -> real {
    if (yp <= real(0)) { return real(0); }
    let pyp = pr * yp;
    let gam = real(0.01) * pyp * pyp * pyp * pyp / (real(1) + real(5) * pr * pr * pr * yp);
    return pyp * rexp(-gam) + (real(2.12) * rlog(real(1) + yp) + beta) * rexp(-real(1) / max(gam, TINY));
}

// The eddy part g_f - D of the temperature's face diffusivity (Simple::scalar_face_diffusivity): nu_t / Pr_t on the inner faces (ia, the
// cells' values interpolated) and on the boundary faces that are not walls (the cell's), and on a wall face what the wall lets through beyond
// the gas's own conduction mu_w / Pr (Simple::wall_diffusivity), over the density r_w that k_pg_gammat multiplies it with: nothing where the
// sublayer is resolved (p.i0 = 0), and with the all-y+ and wall-function treatments (p.i0 = 1) Kader's law,
// max(mu_w y+ / T+, mu_w / Pr) - mu_w / Pr with T+ at y+ mu_w / mu_f, mu_f the mean of the viscosities at the wall and in its cell, nothing
// where y+ or T+ is not positive. ia nu_t, ic mu and ie r on the faces; ig mu in the cells; ib 1 on the wall faces, id y+ (boundary arrays);
// oa out; sc: 0 Pr_t, 1 the gas's Prandtl number Pr, 2 beta(Pr) of Kader's law.
@compute @workgroup_size(256)
fn k_pg_turbg(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var v = ia[f] / sc[0];
    if (f >= p.ni && ib[f - p.ni] != real(0)) {
        v = real(0);
        if (p.i0 == 1u) {
            let mw = ic[f];
            let yp = id[f - p.ni];
            let tp = kader_t_plus(yp * mw / (real(0.5) * (mw + ig[own[f]])), sc[1], sc[2]);
            if (yp > real(0) && tp > real(0)) {
                v = (max(mw * yp / tp, mw / sc[1]) - mw / sc[1]) / ie[f];
            }
        }
    }
    oa[f] = v;
}

// The kinematic viscosity the turbulence model sees, mu / r over the cells or over the boundary faces (Simple::local_molecular_viscosity; a
// value that is not a positive number takes the reference sc[0]). ia mu, ib r; oa out.
@compute @workgroup_size(256)
fn k_pg_nu(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    var v = ia[i] / ib[i];
    if (!(v > real(0) && v < real(1e30))) { v = sc[0]; }
    oa[i] = v;
}

// Hold a cell field between sc[0] and sc[1] (the bounds of a scalar): oa = min(max(oa, lo), hi).
@compute @workgroup_size(256)
fn k_pg_clamp(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = min(max(oa[c], sc[0]), sc[1]);
}
