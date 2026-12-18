// Kernels of the non-Newtonian laminar viscosity on the device (viscosity.rs), after the operators of fv.wgsl, whose head
// (precision, roles, the parameter block, helpers) and the math library of turb.rs (rexp, rlog) are in front of this source.
// The arithmetic is written in the order of viscosity.rs and case/src/rheology.rs.
//
// The law is a constant of the op: p.i0 its kind (0 power law, 1 Carreau, 2 Carreau-Yasuda, 3 Cross, 4 Herschel-Bulkley,
// 5 Bingham, 6 Casson) and sc [m, lo, hi, rho, alpha, q0 .. q4]: the regularisation exponent, the bounds of the viscosity
// (Pa s), the density, the relaxation, and the law's own numbers (per kind, in the order of ViscosityLaw's fields:
// power law K n; Carreau mu0 mu_inf lambda n; Carreau-Yasuda the same and a; Cross mu0 mu_inf lambda m;
// Herschel-Bulkley tau_y K n; Bingham tau_y mu_p; Casson tau_y mu_c).
//
// Role convention as in fv.wgsl. "nb" below is the number of boundary faces (p.nf - p.ni).

// x^e as the host's powf for x >= 0: 0^e is a huge number for e < 0 (the host's infinity, which the upper bound takes),
// 0 for e > 0 and 1 for e = 0
fn nn_pow(x: real, e: real) -> real {
    if (!(x > real(0))) {
        if (e < real(0)) { return real(1e30); }
        if (e > real(0)) { return real(0); }
        return real(1);
    }
    return rexp(e * rlog(x));
}

// e^x - 1 without the loss of digits for small x (a Taylor series to x^18 / 18! below 1/2)
fn nn_expm1(x: real) -> real {
    if (abs(x) < real(0.5)) {
        var s = real(1);
        for (var k = 18; k >= 2; k = k - 1) {
            s = real(1) + x * s / real(k);
        }
        return x * s;
    }
    return rexp(x) - real(1);
}

// (1 - e^(-m g)) / g, which is m at rest
fn nn_yield_term(m: real, g: real) -> real {
    if (g > real(0)) { return -nn_expm1(-m * g) / g; }
    return m;
}

// ViscosityLaw::viscosity: the viscosity (Pa s) at the shear rate g0, not bounded
fn nn_mu(kind: u32, g0: real, m: real) -> real {
    let g = max(g0, real(0));
    let q0 = sc[5];
    let q1 = sc[6];
    let q2 = sc[7];
    let q3 = sc[8];
    let q4 = sc[9];
    if (kind == 0u) { return q0 * nn_pow(g, q1 - real(1)); }
    if (kind == 1u) {
        let x = q2 * g;
        return q1 + (q0 - q1) * nn_pow(real(1) + x * x, real(0.5) * (q3 - real(1)));
    }
    if (kind == 2u) { return q1 + (q0 - q1) * nn_pow(real(1) + nn_pow(q2 * g, q4), (q3 - real(1)) / q4); }
    if (kind == 3u) { return q1 + (q0 - q1) / (real(1) + nn_pow(q2 * g, q3)); }
    if (kind == 4u) { return q1 * nn_pow(g, q2 - real(1)) + q0 * nn_yield_term(m, g); }
    if (kind == 5u) { return q1 + q0 * nn_yield_term(m, g); }
    var y: real;
    if (g > real(0)) {
        y = sqrt(q0 / g) * -nn_expm1(-sqrt(m * g));
    } else {
        y = sqrt(q0 * m);
    }
    let r = sqrt(q1) + y;
    return r * r;
}

// Law::nu: the kinematic viscosity at the shear rate g, the law held between the bounds (a number that is not one is
// the upper bound)
fn nn_nu(g: real) -> real {
    let mu = nn_mu(p.i0, g, sc[0]);
    if (!finite(mu)) { return sc[2] / sc[3]; }
    return min(max(mu, sc[1]), sc[2]) / sc[3];
}

// Law::relax: `old` moved towards `goal` by the relaxation factor, in the logarithm
fn nn_relax(old: real, goal: real) -> real {
    let alpha = sc[4];
    if (alpha >= real(1) || !(old > real(0) && finite(old))) { return goal; }
    let l0 = rlog(old);
    return rexp(l0 + alpha * (rlog(goal) - l0));
}

// The law at the shear rates ia, for tests: oa the bounded kinematic viscosity.
@compute @workgroup_size(256)
fn k_nn_law(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = nn_nu(ia[i]);
}

// The relaxation of ia towards ib, for tests: oa.
@compute @workgroup_size(256)
fn k_nn_relax(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = nn_relax(ia[i], ib[i]);
}

// The shear rate and the relaxed viscosity of every cell (LaminarViscosity::update, first part): sqrt(S^2) from ia
// (S^2 = 2 S:S of k_t_strain), the law at it, the cell's value moved towards it in the logarithm.
// ia S^2; oa the viscosity (in place); ob the shear rate.
@compute @workgroup_size(256)
fn k_nn_cell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let gam = sqrt(max(ia[c], real(0)));
    ob[c] = gam;
    oa[c] = nn_relax(oa[c], nn_nu(gam));
}

fn nn_comp_grad(i: u32, c: u32, j: u32) -> real {
    if (i == 0u) { return ia[j * p.nc + c]; }
    if (i == 1u) { return ib[j * p.nc + c]; }
    return ic[j * p.nc + c];
}

fn nn_comp_val(i: u32, c: u32) -> real {
    if (i == 0u) { return id[c]; }
    if (i == 1u) { return ie[c]; }
    return ig[c];
}

// The viscosity of the momentum flux through every inner face from the law at the face's own shear rate: the cell
// gradients interpolated to the face, with their component along the line between the two centres replaced by the compact
// difference (LaminarViscosity::update, second part). Faces with two centres in one place keep their value.
// own, nbr, wt, dlt; ia, ib, ic the velocity gradients (3 planes of nc each: ia[j nc + c] = du_x / dx_j); id, ie, ig the
// velocity components in the cells; oa the face viscosity (in place).
@compute @workgroup_size(256)
fn k_nn_face(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let o = own[f];
    let c = nbr[f];
    let d = dl_at(f);
    let l = sqrt(dotv(d, d));
    if (!(l > real(0))) { return; }
    let e = V(d.x / l, d.y / l, d.z / l);
    let w = wt[f];
    var gm = array<real, 9>(real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0), real(0));
    for (var i = 0u; i < 3u; i = i + 1u) {
        let gi = V(
            w * nn_comp_grad(i, o, 0u) + (real(1) - w) * nn_comp_grad(i, c, 0u),
            w * nn_comp_grad(i, o, 1u) + (real(1) - w) * nn_comp_grad(i, c, 1u),
            w * nn_comp_grad(i, o, 2u) + (real(1) - w) * nn_comp_grad(i, c, 2u));
        let corr = (nn_comp_val(i, c) - nn_comp_val(i, o)) / l - dotv(gi, e);
        gm[3u * i] = gi.x + corr * e.x;
        gm[3u * i + 1u] = gi.y + corr * e.y;
        gm[3u * i + 2u] = gi.z + corr * e.z;
    }
    var s = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let sij = real(0.5) * (gm[3u * i + j] + gm[3u * j + i]);
            s = s + real(2) * sij * sij;
        }
    }
    oa[f] = nn_relax(oa[f], nn_nu(sqrt(s)));
}

// The viscosity of the momentum flux through every boundary face (LaminarViscosity::update, third part): on a no-slip wall
// the law at the wall shear rate, the tangential velocity difference of k_t_wall_du over the wall distance; on any other
// face the viscosity of its cell. A wall face with no distance to the wall keeps its value.
// own, sf, dlt; ia 1 on the no-slip wall faces; ib the velocity differences (3 planes of nb); ic the viscosity of the
// cells; oa the viscosity of every face (in place, the boundary faces only); ob the same on the boundary faces.
@compute @workgroup_size(256)
fn k_nn_wall(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nb = p.nf - p.ni;
    let f = p.ni + i;
    let c = own[f];
    if (ia[i] == real(0)) {
        oa[f] = ic[c];
        ob[i] = ic[c];
        return;
    }
    let s = sf_at(f);
    let a = sqrt(dotv(s, s));
    if (a > real(0)) {
        let nrm = V(s.x / a, s.y / a, s.z / a);
        let dn = dotv(dl_at(f), nrm);
        if (dn > real(0)) {
            let du = V(ib[i], ib[nb + i], ib[2u * nb + i]);
            let dun = dotv(du, nrm);
            let tv = V(du.x - dun * nrm.x, du.y - dun * nrm.y, du.z - dun * nrm.z);
            let ut = sqrt(dotv(tv, tv));
            oa[f] = nn_relax(oa[f], nn_nu(ut / dn));
        }
    }
    ob[i] = oa[f];
}

// The force a varying viscosity adds to the momentum equation of component p.i0, (grad u)^T . grad nu =
// sum_j du_j/dx_i dnu/dx_j per unit mass (LaminarViscosity::update, last part), and its volume integral added to the
// source (LaminarViscosity::add_transpose).
// vol; ia, ib, ic the velocity gradients (3 planes of nc each); id the gradient of the viscosity (3 planes of nc);
// oa the source (in place); ob the force.
@compute @workgroup_size(256)
fn k_nn_transpose(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let i = p.i0;
    let t = ia[i * p.nc + c] * id[c] + ib[i * p.nc + c] * id[p.nc + c] + ic[i * p.nc + c] * id[2u * p.nc + c];
    ob[c] = t;
    oa[c] = oa[c] + vol[c] * t;
}
