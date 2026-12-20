// Kernels of the density-based compressible solver on the device (compressible/mod.rs, `Euler`).  Concatenated after eulerian.wgsl, so it
// uses the helpers of fv.wgsl (`gid`, `dotv`, `sf_at`, `dl_at`, `V`, `WG`), the workgroup reductions of alpha.wgsl (`a_s0` .. `a_s3`,
// `a_reduce_sum`) and the 64-bit mathematics of the prelude (`rexp`, `rlog`).  Names start with `gas_` or `k_gas_`.  No kernel binds more than
// 13 arrays.  The arithmetic is the CPU's, operation for operation (a cell gathers its faces in increasing face order, as the CPU's loops
// do), so the 64-bit results agree to round-off.
//
// The roles the kernels bind (a convention of this file; a kernel names the ones it uses):
//   ia  W    the primitive variables of the cells, 7 planes of nc: rho u v w p T and the shock flag (1 in the cells of a strong shock)
//   ib  BG   per boundary face, 10 planes of nb: the ghost state (rho u v w p), the boundary values of u v w T for the viscous fluxes, 1 where the face
//            has a condition (0 on the faces of empty patches)
//   ic  G    the limited gradients of rho u v w p: 3 planes each (k * 3 + i), then the 5 limiters (planes 15 .. 19), nc each
//   id  GV   the unlimited gradients of u v w T (planes k * 3 + i) and, with the k-omega model, of k and omega (planes 12 .. 17)
//   ie  S    the conserved variables of the stage, 5 planes of nc (rho, rho u, rho v, rho w, rho E) and, with the k-omega model, rho k and rho omega
//   ig  BCT  per boundary face, 8 planes of nb, the conditions: 0 the kind, 1 the heat of a wall (0 adiabatic, 1 temperature, 2 heat flux), 2 .. 7 values
//   ih  MUT  the eddy viscosity of the cells (the stage's)
//   ii  FD   per face, 6 planes of nf: face centre minus the owner's centre, face centre minus the neighbour's centre
//   ij  LS   per cell, 10 planes of nc: the inverse least-squares matrix (row by row) and the cell's size
//   ik  FL   the face fluxes, 7 planes of nf: the five conserved ones (viscous flux taken off), then the fluxes of rho k and rho omega
//   sc       the constants (below)
// and for the k-omega model (the kernels `k_gas_sst_*` at the end of the file):
//   SPEC   k and omega of the cells (2 planes of nc), floored, the wall cells' omega held
//   GIVEN  per boundary face, 3 planes of nb: 0 what the face gives (0 no condition, 1 nothing given: zero gradient, 2 given, 3 given at a wall), k, omega
//   GM     the diffusivities mu + sigma mu_t of the k and of the omega equation in the cells (2 planes of nc)
//   CL     per cell, 7 planes of nc: the explicit sources of rho k and rho omega (0, 1), the implicit sinks (2, 3), the wall distance (4), whether the cell
//          is next to a wall (0 no, 1 yes, 2 with a wall held at a temperature) (5) and that temperature (6)
//   BCT    planes 8 .. 10 of the conditions: 1 where gas that comes in through the face brings k and omega, and those (k, omega)
// A number per plane is `x[k * count + i]`; nb is the number of boundary faces (`p.nf - p.ni`).

// the constants in `sc`
const SC_GAMMA: u32 = 0u;
const SC_R: u32 = 1u;
const SC_CP: u32 = 2u;
const SC_PR: u32 = 3u;
const SC_VKIND: u32 = 4u;  // 0 constant, 1 Sutherland, 2 power law
const SC_MU0: u32 = 5u;
const SC_T0: u32 = 6u;
const SC_VS: u32 = 7u;     // Sutherland's S or the power law's exponent
const SC_PRT: u32 = 8u;
const SC_CFL: u32 = 9u;
const SC_KV: u32 = 10u;    // Venkatakrishnan's K
const SC_LEN: u32 = 11u;   // the length scale of the domain
const SC_SRHO: u32 = 12u;  // the scales of rho, u and p of the limiter
const SC_SU: u32 = 13u;
const SC_SP: u32 = 14u;
const SC_SHOCK: u32 = 15u; // the pressure ratio of the shock switch
const SC_FLOOR_K: u32 = 16u; // the smallest k and omega the k-omega model keeps
const SC_FLOOR_W: u32 = 17u;
const SC_A: u32 = 20u;     // the stage's coefficient a of the Runge-Kutta update
const SC_TREM: u32 = 21u;  // the time left to the end of the step in time

// the kinds of the boundary conditions (`BCT`)
const BC_EMPTY: u32 = 0u;
const BC_FREE: u32 = 1u;
const BC_OUT: u32 = 2u;
const BC_PRESS: u32 = 3u;
const BC_STAG: u32 = 4u;
const BC_SLIP: u32 = 5u;
const BC_WALL: u32 = 6u;

struct GasW { rho: real, u: real, v: real, w: real, p: real }
struct GasPair { a: real, b: real }

fn gas_w(c: u32) -> GasW {
    return GasW(ia[c], ia[p.nc + c], ia[2u * p.nc + c], ia[3u * p.nc + c], ia[4u * p.nc + c]);
}

fn gas_bct(k: u32, i: u32) -> real { return ig[k * (p.nf - p.ni) + i]; }

fn gas_dot3(w: GasW, n: V) -> real { return w.u * n.x + w.v * n.y + w.w * n.z; }

fn gas_sound(w: GasW) -> real { return sqrt(sc[SC_GAMMA] * w.p / w.rho); }

// total energy per volume
fn gas_energy(w: GasW) -> real {
    return w.p / (sc[SC_GAMMA] - real(1)) + real(0.5) * w.rho * (w.u * w.u + w.v * w.v + w.w * w.w);
}

// total enthalpy per mass
fn gas_enthalpy(w: GasW) -> real { return (gas_energy(w) + w.p) / w.rho; }

// the viscosity at temperature t (Constant, Sutherland's law, the power law)
fn gas_mu(t: real) -> real {
    let kind = u32(sc[SC_VKIND]);
    if (kind == 0u) { return sc[SC_MU0]; }
    if (kind == 1u) {
        let x = t / sc[SC_T0];
        return sc[SC_MU0] * x * sqrt(x) * (sc[SC_T0] + sc[SC_VS]) / (t + sc[SC_VS]);
    }
    return sc[SC_MU0] * rexp(sc[SC_VS] * rlog(max(t, real(1)) / sc[SC_T0]));
}

fn gas_conductivity(mu: real) -> real { return mu * sc[SC_CP] / sc[SC_PR]; }

// the Mach number of an isentropic expansion to p / p0 (gas::mach_from_pressure_ratio)
fn gas_mach_from_ratio(pr: real) -> real {
    let g = sc[SC_GAMMA];
    let t0t = rexp(-(g - real(1)) / g * rlog(pr));
    return sqrt(max(real(2) * (t0t - real(1)) / (g - real(1)), real(0)));
}

// the state outside boundary face i (the i-th after the inner faces) seen from the cell inside with state w (Euler::ghost)
fn gas_ghost(i: u32, w: GasW, n: V) -> GasW {
    let kind = u32(gas_bct(0u, i));
    let un = gas_dot3(w, n);
    if (kind == BC_FREE) {
        return GasW(gas_bct(2u, i), gas_bct(3u, i), gas_bct(4u, i), gas_bct(5u, i), gas_bct(6u, i));
    }
    if (kind == BC_SLIP) {
        let t = real(2) * un;
        return GasW(w.rho, w.u - n.x * t, w.v - n.y * t, w.w - n.z * t, w.p);
    }
    if (kind == BC_WALL) {
        let vn = gas_bct(2u, i) * n.x + gas_bct(3u, i) * n.y + gas_bct(4u, i) * n.z;
        let t = real(2) * (un - vn);
        return GasW(w.rho, w.u - n.x * t, w.v - n.y * t, w.w - n.z * t, w.p);
    }
    if (kind == BC_PRESS) {
        if (un >= gas_sound(w)) { return w; }
        return GasW(w.rho, w.u, w.v, w.w, gas_bct(2u, i));
    }
    if (kind == BC_STAG) {
        let g = sc[SC_GAMMA];
        let p0 = gas_bct(2u, i);
        let t0 = gas_bct(3u, i);
        let pp = min(w.p, p0);
        let m = gas_mach_from_ratio(pp / p0);
        let t = t0 / (real(1) + real(0.5) * (g - real(1)) * m * m);
        let a = sqrt(g * sc[SC_R] * t);
        let s = -m * a;
        return GasW(pp / (sc[SC_R] * t), n.x * s, n.y * s, n.z * s, pp);
    }
    return w;
}

// ---- primitive variables --------------------------------------------------------------------------------------------------------------

// W from the conserved variables of the stage.  ie S, oa W (planes 0 .. 5).
@compute @workgroup_size(256)
fn k_gas_prim(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let rho = ie[c];
    let u = ie[n + c] / rho;
    let v = ie[2u * n + c] / rho;
    let w = ie[3u * n + c] / rho;
    let pr = (sc[SC_GAMMA] - real(1)) * (ie[4u * n + c] - real(0.5) * rho * (u * u + v * v + w * w));
    oa[c] = rho;
    oa[n + c] = u;
    oa[2u * n + c] = v;
    oa[3u * n + c] = w;
    oa[4u * n + c] = pr;
    oa[5u * n + c] = pr / (rho * sc[SC_R]);
}

// ---- the boundary: ghost states and the values of the viscous fluxes ------------------------------------------------------------------------

// BG of every boundary face (one thread per boundary face, p.n = nb).  ia W, ig BCT, oa BG; p.i0 1 when the flow is viscous.
@compute @workgroup_size(256)
fn k_gas_bface(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nb = p.nf - p.ni;
    let f = p.ni + i;
    let kind = u32(gas_bct(0u, i));
    if (kind == BC_EMPTY) {
        for (var k = 0u; k < 10u; k = k + 1u) { oa[k * nb + i] = real(0); }
        return;
    }
    let c = own[f];
    let w = gas_w(c);
    let s = sf_at(f);
    let area = sqrt(dotv(s, s));
    let ri = real(1) / area;
    let n = V(s.x * ri, s.y * ri, s.z * ri);
    let gh = gas_ghost(i, w, n);
    oa[i] = gh.rho;
    oa[nb + i] = gh.u;
    oa[2u * nb + i] = gh.v;
    oa[3u * nb + i] = gh.w;
    oa[4u * nb + i] = gh.p;
    oa[9u * nb + i] = real(1);
    let tc = ia[5u * p.nc + c];
    var bu = real(0);
    var bv = real(0);
    var bw = real(0);
    var bt = tc;
    if (kind == BC_WALL) {
        bu = gas_bct(2u, i);
        bv = gas_bct(3u, i);
        bw = gas_bct(4u, i);
        let heat = u32(gas_bct(1u, i));
        if (heat == 1u) {
            bt = gas_bct(5u, i);
        } else if (heat == 2u) {
            let k = gas_conductivity(gas_mu(tc));
            bt = tc + gas_bct(5u, i) * dotv(dl_at(f), n) / k;
        }
    } else if (kind == BC_SLIP) {
        let un = gas_dot3(w, n);
        bu = w.u - n.x * un;
        bv = w.v - n.y * un;
        bw = w.w - n.z * un;
    } else if (kind == BC_OUT) {
        bu = w.u;
        bv = w.v;
        bw = w.w;
    } else {
        let tg = gh.p / (gh.rho * sc[SC_R]);
        bu = real(0.5) * (w.u + gh.u);
        bv = real(0.5) * (w.v + gh.v);
        bw = real(0.5) * (w.w + gh.w);
        bt = real(0.5) * (tc + tg);
    }
    oa[5u * nb + i] = bu;
    oa[6u * nb + i] = bv;
    oa[7u * nb + i] = bw;
    oa[8u * nb + i] = bt;
}

// ---- cells at a strong shock ------------------------------------------------------------------------------------------------------------

// 1 in the cells with a face whose pressures differ by more than the switch ratio.  ia W, oa the flag (nc).
@compute @workgroup_size(256)
fn k_gas_shock_at(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var at = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let pa = ia[4u * p.nc + own[f]];
            let pb = ia[4u * p.nc + nbr[f]];
            if (min(pa, pb) < sc[SC_SHOCK] * max(pa, pb)) { at = real(1); }
        }
    }
    oa[c] = at;
}

// the flag of W (plane 6): the cell itself or one neighbour across an inner face is at a shock.  ib the flags (nc), oa W.
@compute @workgroup_size(256)
fn k_gas_shock(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = ib[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            var o = own[f];
            if (o == c) { o = nbr[f]; }
            if (ib[o] > real(0.5)) { s = real(1); }
        }
    }
    oa[6u * p.nc + c] = s;
}

// ---- gradients and limiters ------------------------------------------------------------------------------------------------------------

fn gas_ls(c: u32, r: u32, k: u32) -> real { return ij[(3u * r + k) * p.nc + c]; }

// the limited least-squares gradients of rho u v w p and the limiter of each (Euler::gradients).
// ia W, ib BG, ii FD, ij LS, sc; oa G.  p.i0 the limiter (1 Barth-Jespersen, 2 Venkatakrishnan).
@compute @workgroup_size(256)
fn k_gas_grad(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let nb = p.nf - p.ni;
    var wc: array<real, 5>;
    var lo: array<real, 5>;
    var hi: array<real, 5>;
    var b: array<real, 15>;
    for (var k = 0u; k < 5u; k = k + 1u) {
        wc[k] = ia[k * n + c];
        lo[k] = wc[k];
        hi[k] = wc[k];
    }
    for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
        let f = cfc[q];
        var d: V;
        var v: array<real, 5>;
        if (f < p.ni) {
            let dd = dl_at(f);
            var o: u32;
            if (own[f] == c) {
                d = dd;
                o = nbr[f];
            } else {
                d = negv(dd);
                o = own[f];
            }
            for (var k = 0u; k < 5u; k = k + 1u) { v[k] = ia[k * n + o]; }
        } else {
            let i = f - p.ni;
            if (ib[9u * nb + i] < real(0.5)) { continue; }
            d = dl_at(f);
            for (var k = 0u; k < 5u; k = k + 1u) { v[k] = real(0.5) * (wc[k] + ib[k * nb + i]); }
        }
        let wt = real(1) / dotv(d, d);
        for (var k = 0u; k < 5u; k = k + 1u) {
            let dv = v[k] - wc[k];
            b[3u * k] = b[3u * k] + wt * d.x * dv;
            b[3u * k + 1u] = b[3u * k + 1u] + wt * d.y * dv;
            b[3u * k + 2u] = b[3u * k + 2u] + wt * d.z * dv;
            lo[k] = min(lo[k], v[k]);
            hi[k] = max(hi[k], v[k]);
        }
    }
    var gr: array<real, 15>;
    for (var k = 0u; k < 5u; k = k + 1u) {
        for (var r = 0u; r < 3u; r = r + 1u) {
            gr[3u * k + r] = gas_ls(c, r, 0u) * b[3u * k] + gas_ls(c, r, 1u) * b[3u * k + 1u] + gas_ls(c, r, 2u) * b[3u * k + 2u];
            oa[(3u * k + r) * n + c] = gr[3u * k + r];
        }
    }
    var phi: array<real, 5>;
    for (var k = 0u; k < 5u; k = k + 1u) { phi[k] = real(1); }
    let h = ij[9u * n + c] / sc[SC_LEN];
    for (var k = 0u; k < 5u; k = k + 1u) {
        var scale = sc[SC_SRHO];
        if (k >= 1u && k <= 3u) { scale = sc[SC_SU]; }
        if (k == 4u) { scale = sc[SC_SP]; }
        let kh = sc[SC_KV] * h;
        let eps2 = kh * kh * kh * scale * scale;
        for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
            let f = cfc[q];
            if (f >= p.ni && ib[9u * nb + (f - p.ni)] < real(0.5)) { continue; }
            var side = 0u;
            if (f < p.ni && own[f] != c) { side = 1u; }
            let d2 = gr[3u * k] * ii[(3u * side) * p.nf + f] + gr[3u * k + 1u] * ii[(3u * side + 1u) * p.nf + f] + gr[3u * k + 2u] * ii[(3u * side + 2u) * p.nf + f];
            if (abs(d2) < TINY) { continue; }
            var dm = lo[k] - wc[k];
            if (d2 > real(0)) { dm = hi[k] - wc[k]; }
            var pp: real;
            if (p.i0 == 1u) {
                pp = min(dm / d2, real(1));
            } else {
                let dm2 = dm * dm;
                let d22 = d2 * d2;
                pp = (dm2 + eps2 + real(2) * d2 * dm) / (dm2 + real(2) * d22 + d2 * dm + eps2);
            }
            phi[k] = min(phi[k], max(pp, real(0)));
        }
        oa[(15u + k) * n + c] = phi[k];
    }
}

// the unlimited least-squares gradients of u v w T (Euler::viscous_gradients).  ia W, ib BG, ij LS; oa GV.
@compute @workgroup_size(256)
fn k_gas_vgrad(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let nb = p.nf - p.ni;
    var wc: array<real, 4>;
    var b: array<real, 12>;
    for (var k = 0u; k < 4u; k = k + 1u) { wc[k] = ia[(k + 1u) * n + c]; }
    wc[3] = ia[5u * n + c];
    for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
        let f = cfc[q];
        var d: V;
        var v: array<real, 4>;
        if (f < p.ni) {
            let dd = dl_at(f);
            var o: u32;
            if (own[f] == c) {
                d = dd;
                o = nbr[f];
            } else {
                d = negv(dd);
                o = own[f];
            }
            v[0] = ia[n + o];
            v[1] = ia[2u * n + o];
            v[2] = ia[3u * n + o];
            v[3] = ia[5u * n + o];
        } else {
            let i = f - p.ni;
            if (ib[9u * nb + i] < real(0.5)) { continue; }
            d = dl_at(f);
            for (var k = 0u; k < 4u; k = k + 1u) { v[k] = ib[(5u + k) * nb + i]; }
        }
        let wt = real(1) / dotv(d, d);
        for (var k = 0u; k < 4u; k = k + 1u) {
            let dv = v[k] - wc[k];
            b[3u * k] = b[3u * k] + wt * d.x * dv;
            b[3u * k + 1u] = b[3u * k + 1u] + wt * d.y * dv;
            b[3u * k + 2u] = b[3u * k + 2u] + wt * d.z * dv;
        }
    }
    for (var k = 0u; k < 4u; k = k + 1u) {
        for (var r = 0u; r < 3u; r = r + 1u) {
            oa[(3u * k + r) * n + c] = gas_ls(c, r, 0u) * b[3u * k] + gas_ls(c, r, 1u) * b[3u * k + 1u] + gas_ls(c, r, 2u) * b[3u * k + 2u];
        }
    }
}

// ---- Riemann fluxes (compressible/flux.rs) ---------------------------------------------------------------------------------------------

fn gas_physical(w: GasW, n: V) -> array<real, 5> {
    let un = gas_dot3(w, n);
    let e = gas_energy(w);
    return array<real, 5>(w.rho * un, w.rho * w.u * un + w.p * n.x, w.rho * w.v * un + w.p * n.y, w.rho * w.w * un + w.p * n.z, (e + w.p) * un);
}

fn gas_conserved(w: GasW) -> array<real, 5> {
    return array<real, 5>(w.rho, w.rho * w.u, w.rho * w.v, w.rho * w.w, gas_energy(w));
}

// the variables the HLL and Rusanov dissipation acts on: rho H in place of rho E
fn gas_dissipated(w: GasW) -> array<real, 5> {
    var u = gas_conserved(w);
    u[4] = u[4] + w.p;
    return u;
}

fn gas_einfeldt(l: GasW, r: GasW, n: V) -> GasPair {
    let sl = sqrt(l.rho);
    let sr = sqrt(r.rho);
    let wsum = sl + sr;
    let ux = (sl * l.u + sr * r.u) / wsum;
    let uy = (sl * l.v + sr * r.v) / wsum;
    let uz = (sl * l.w + sr * r.w) / wsum;
    let hl = (gas_energy(l) + l.p) / l.rho;
    let hr = (gas_energy(r) + r.p) / r.rho;
    let h = (sl * hl + sr * hr) / wsum;
    let c = sqrt(max((sc[SC_GAMMA] - real(1)) * (h - real(0.5) * (ux * ux + uy * uy + uz * uz)), TINY));
    let un = ux * n.x + uy * n.y + uz * n.z;
    let unl = gas_dot3(l, n);
    let unr = gas_dot3(r, n);
    return GasPair(min(unl - gas_sound(l), un - c), max(unr + gas_sound(r), un + c));
}

fn gas_ausm(l: GasW, r: GasW, n: V) -> array<real, 5> {
    let kp = real(0.25);
    let ku = real(0.75);
    let sigma = real(1);
    let beta = real(1) / real(8);
    let alpha = real(3) / real(16);
    let g = sc[SC_GAMMA];
    let ul = gas_dot3(l, n);
    let ur = gas_dot3(r, n);
    let hl = (gas_energy(l) + l.p) / l.rho;
    let hr = (gas_energy(r) + r.p) / r.rho;
    let csl = sqrt(real(2) * (g - real(1)) / (g + real(1)) * hl);
    let csr = sqrt(real(2) * (g - real(1)) / (g + real(1)) * hr);
    let cl = csl * csl / max(csl, ul);
    let cr = csr * csr / max(csr, -ur);
    let c = min(cl, cr);
    let ml = ul / c;
    let mr = ur / c;
    let mbar2 = real(0.5) * (ul * ul + ur * ur) / (c * c);
    let rho = real(0.5) * (l.rho + r.rho);
    // the split Mach numbers and pressures, as functions of the Mach number
    var m4p: real;
    var p5p: real;
    if (abs(ml) >= real(1)) {
        let m1p = real(0.5) * (ml + abs(ml));
        m4p = m1p;
        p5p = m1p / ml;
    } else {
        let m2p = real(0.25) * (ml + real(1)) * (ml + real(1));
        let m2m = -real(0.25) * (ml - real(1)) * (ml - real(1));
        m4p = m2p * (real(1) - real(16) * beta * m2m);
        p5p = m2p * ((real(2) - ml) - real(16) * alpha * ml * m2m);
    }
    var m4m: real;
    var p5m: real;
    if (abs(mr) >= real(1)) {
        let m1m = real(0.5) * (mr - abs(mr));
        m4m = m1m;
        p5m = m1m / mr;
    } else {
        let m2p = real(0.25) * (mr + real(1)) * (mr + real(1));
        let m2m = -real(0.25) * (mr - real(1)) * (mr - real(1));
        m4m = m2m * (real(1) + real(16) * beta * m2p);
        p5m = m2m * ((-real(2) - mr) + real(16) * alpha * mr * m2p);
    }
    let mp = -kp * max(real(1) - sigma * mbar2, real(0)) * (r.p - l.p) / (rho * c * c);
    let m_half = m4p + m4m + mp;
    let pu = -ku * p5p * p5m * (l.rho + r.rho) * c * (ur - ul);
    let p_half = p5p * l.p + p5m * r.p + pu;
    var mdot = c * m_half * r.rho;
    if (m_half > real(0)) { mdot = c * m_half * l.rho; }
    var k = r;
    var h = hr;
    if (mdot > real(0)) {
        k = l;
        h = hl;
    }
    return array<real, 5>(mdot, mdot * k.u + p_half * n.x, mdot * k.v + p_half * n.y, mdot * k.w + p_half * n.z, mdot * h);
}

// the flux through a face with unit normal n from state l to state r (flux::flux); scheme 0 HLLC, 1 HLLE, 2 Rusanov, 3 AUSM+-up
fn gas_flux(scheme: u32, l: GasW, r: GasW, n: V) -> array<real, 5> {
    if (scheme == 3u) { return gas_ausm(l, r, n); }
    if (scheme == 2u) {
        let s = max(abs(gas_dot3(l, n)) + gas_sound(l), abs(gas_dot3(r, n)) + gas_sound(r));
        var fl = gas_physical(l, n);
        var fr = gas_physical(r, n);
        var ul = gas_dissipated(l);
        var ur = gas_dissipated(r);
        var out: array<real, 5>;
        for (var k = 0u; k < 5u; k = k + 1u) { out[k] = real(0.5) * (fl[k] + fr[k]) - real(0.5) * s * (ur[k] - ul[k]); }
        return out;
    }
    let sp = gas_einfeldt(l, r, n);
    let sl = sp.a;
    let sr = sp.b;
    if (sl >= real(0)) { return gas_physical(l, n); }
    if (sr <= real(0)) { return gas_physical(r, n); }
    if (scheme == 1u) {
        var fl = gas_physical(l, n);
        var fr = gas_physical(r, n);
        var ul = gas_dissipated(l);
        var ur = gas_dissipated(r);
        var out: array<real, 5>;
        for (var k = 0u; k < 5u; k = k + 1u) { out[k] = (sr * fl[k] - sl * fr[k] + sl * sr * (ur[k] - ul[k])) / (sr - sl); }
        return out;
    }
    let unl = gas_dot3(l, n);
    let unr = gas_dot3(r, n);
    let ml = l.rho * (sl - unl);
    let mr = r.rho * (sr - unr);
    let sm = (r.p - l.p + ml * unl - mr * unr) / (ml - mr);
    var k = r;
    var s = sr;
    var un = unr;
    var m = mr;
    if (sm >= real(0)) {
        k = l;
        s = sl;
        un = unl;
        m = ml;
    }
    var f = gas_physical(k, n);
    var u = gas_conserved(k);
    let factor = m / (s - sm);
    let e = u[4] / k.rho + (sm - un) * (sm + k.p / m);
    var star = array<real, 5>(factor, factor * (k.u + (sm - un) * n.x), factor * (k.v + (sm - un) * n.y), factor * (k.w + (sm - un) * n.z), factor * e);
    var out: array<real, 5>;
    for (var q = 0u; q < 5u; q = q + 1u) { out[q] = f[q] + s * (star[q] - u[q]); }
    var h = gas_enthalpy(r);
    if (out[0] >= real(0)) { h = gas_enthalpy(l); }
    out[4] = out[0] * h;
    return out;
}

// the face value of the reconstruction of cell c at the face centre (Euler::residual `recon`): side 0 the owner, 1 the neighbour;
// the cell's own value where the reconstruction is not positive.  ia W, ic G, ii FD.
fn gas_recon(c: u32, f: u32, side: u32) -> GasW {
    let n = p.nc;
    let d = V(ii[(3u * side) * p.nf + f], ii[(3u * side + 1u) * p.nf + f], ii[(3u * side + 2u) * p.nf + f]);
    let w = gas_w(c);
    var base = array<real, 5>(w.rho, w.u, w.v, w.w, w.p);
    var q: array<real, 5>;
    for (var k = 0u; k < 5u; k = k + 1u) {
        let gd = ic[(3u * k) * n + c] * d.x + ic[(3u * k + 1u) * n + c] * d.y + ic[(3u * k + 2u) * n + c] * d.z;
        q[k] = base[k] + ic[(15u + k) * n + c] * gd;
    }
    if (q[0] > real(0) && q[4] > real(0)) { return GasW(q[0], q[1], q[2], q[3], q[4]); }
    return w;
}

// the gradient of the variable k of GV at cell c
fn gas_gv(c: u32, k: u32) -> V {
    return V(id[(3u * k) * p.nc + c], id[(3u * k + 1u) * p.nc + c], id[(3u * k + 2u) * p.nc + c]);
}

// the gradient at a face: the mean g with its component along d replaced by the difference diff over |d|
fn gas_correct(gm: V, diff: real, d: V) -> V {
    let l = sqrt(dotv(d, d));
    let ri = real(1) / l;
    let e = V(d.x * ri, d.y * ri, d.z * ri);
    let s = diff / l - dotv(gm, e);
    return V(gm.x + e.x * s, gm.y + e.y * s, gm.z + e.z * s);
}

// the viscous flux out of face f's owner (Euler::viscous_flux_faces), conserved units per second: [0, tau.S, u.tau.S + q S].
// ia W, ib BG, id GV, ig BCT, ih MUT, sc; p.i4 1 with the eddy viscosity.
fn gas_viscous(f: u32, o: u32, nbc: u32, n: V, area: real) -> array<real, 5> {
    let nc = p.nc;
    let nb = p.nf - p.ni;
    var gk: array<V, 4>;
    var val: array<real, 4>;
    var given = false;
    var given_heat = real(0);
    var kind = BC_EMPTY;
    if (f < p.ni) {
        var a: array<real, 4>;
        var b: array<real, 4>;
        a[0] = ia[nc + o];
        a[1] = ia[2u * nc + o];
        a[2] = ia[3u * nc + o];
        a[3] = ia[5u * nc + o];
        b[0] = ia[nc + nbc];
        b[1] = ia[2u * nc + nbc];
        b[2] = ia[3u * nc + nbc];
        b[3] = ia[5u * nc + nbc];
        let d = dl_at(f);
        for (var k = 0u; k < 4u; k = k + 1u) {
            let go = gas_gv(o, k);
            let gn = gas_gv(nbc, k);
            let mean = V((go.x + gn.x) * real(0.5), (go.y + gn.y) * real(0.5), (go.z + gn.z) * real(0.5));
            gk[k] = gas_correct(mean, b[k] - a[k], d);
            val[k] = real(0.5) * (a[k] + b[k]);
        }
    } else {
        let i = f - p.ni;
        kind = u32(gas_bct(0u, i));
        if (kind == BC_SLIP || kind == BC_OUT) { return array<real, 5>(real(0), real(0), real(0), real(0), real(0)); }
        if (kind == BC_WALL) {
            let heat = u32(gas_bct(1u, i));
            if (heat == 0u) {
                given = true;
            } else if (heat == 2u) {
                given = true;
                given_heat = gas_bct(5u, i);
            }
        }
        var a: array<real, 4>;
        a[0] = ia[nc + o];
        a[1] = ia[2u * nc + o];
        a[2] = ia[3u * nc + o];
        a[3] = ia[5u * nc + o];
        for (var k = 0u; k < 4u; k = k + 1u) { val[k] = ib[(5u + k) * nb + i]; }
        let d = dl_at(f);
        for (var k = 0u; k < 4u; k = k + 1u) { gk[k] = gas_correct(gas_gv(o, k), val[k] - a[k], d); }
    }
    let mu = gas_mu(val[3]);
    var mu_eff = mu;
    var cond = gas_conductivity(mu);
    if (p.i4 == 1u) {
        var mu_t = ih[o];
        if (f < p.ni) {
            mu_t = real(0.5) * (ih[o] + ih[nbc]);
        } else if (kind == BC_WALL) {
            mu_t = real(0);
        }
        mu_eff = mu + mu_t;
        cond = cond + sc[SC_CP] * mu_t / sc[SC_PRT];
    }
    let div = gk[0].x + gk[1].y + gk[2].z;
    var tau: array<real, 3>;
    for (var i = 0u; i < 3u; i = i + 1u) {
        var ni_ = n.x;
        if (i == 1u) { ni_ = n.y; }
        if (i == 2u) { ni_ = n.z; }
        let s = (gas_comp(gk[i], 0u) + gas_comp(gk[0], i)) * n.x + (gas_comp(gk[i], 1u) + gas_comp(gk[1], i)) * n.y + (gas_comp(gk[i], 2u) + gas_comp(gk[2], i)) * n.z;
        tau[i] = mu_eff * (s - real(2) / real(3) * div * ni_);
    }
    var heat = cond * dotv(gk[3], n);
    if (given) { heat = given_heat; }
    let work = val[0] * tau[0] + val[1] * tau[1] + val[2] * tau[2];
    return array<real, 5>(real(0), tau[0] * area, tau[1] * area, tau[2] * area, (work + heat) * area);
}

fn gas_comp(v: V, i: u32) -> real {
    if (i == 0u) { return v.x; }
    if (i == 1u) { return v.y; }
    return v.z;
}

// the flux of conserved variables through every face, the viscous flux taken off (Euler::residual's `fluxes`).
// ia W, ib BG, ic G, id GV, ig BCT, ih MUT, ii FD, sc; oa FL (planes 0 .. 4).
// p.i0 1 for second order, p.i1 1 for the shock switch, p.i2 the scheme, p.i3 1 for viscous flow, p.i4 1 with the eddy viscosity.
@compute @workgroup_size(256)
fn k_gas_flux(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.nf) { return; }
    let nf = p.nf;
    if (f >= p.ni && u32(gas_bct(0u, f - p.ni)) == BC_EMPTY) {
        for (var k = 0u; k < 5u; k = k + 1u) { oa[k * nf + f] = real(0); }
        return;
    }
    let o = own[f];
    let s = sf_at(f);
    let area = sqrt(dotv(s, s));
    let ri = real(1) / area;
    let n = V(s.x * ri, s.y * ri, s.z * ri);
    var nbc = o;
    var l: GasW;
    var r: GasW;
    if (f < p.ni) {
        nbc = nbr[f];
        if (p.i0 == 1u) {
            l = gas_recon(o, f, 0u);
            r = gas_recon(nbc, f, 1u);
        } else {
            l = gas_w(o);
            r = gas_w(nbc);
        }
    } else {
        if (p.i0 == 1u) { l = gas_recon(o, f, 0u); } else { l = gas_w(o); }
        r = gas_ghost(f - p.ni, l, n);
    }
    var scheme = p.i2;
    if (p.i1 == 1u) {
        var near = ia[6u * p.nc + o] > real(0.5);
        if (f < p.ni && ia[6u * p.nc + nbc] > real(0.5)) { near = true; }
        if (near) { scheme = 1u; }
    }
    var fl = gas_flux(scheme, l, r, n);
    if (p.i3 == 1u) {
        var v = gas_viscous(f, o, nbc, n, area);
        for (var k = 0u; k < 5u; k = k + 1u) { oa[k * nf + f] = fl[k] * area - v[k]; }
    } else {
        for (var k = 0u; k < 5u; k = k + 1u) { oa[k * nf + f] = fl[k] * area; }
    }
}

// ---- the loads on the boundary faces ------------------------------------------------------------------------------------------------------

// What the host's forces need of the state, for every boundary face that carries flux (one thread per face of the list, p.n = its length): the
// pressure of the cell by the face and, on a wall, what the gas does besides pushing on it (Euler::boundary_loads): the shear stress it drags
// the face with, the heat flux from the wall into the gas and the temperature of the wall.  ia W, ib BG, id GV, ie the list (the numbers of the
// boundary faces: the face less the internal ones), ig BCT, ih the eddy viscosity (not read: a wall has none), sc; oa WL, 7 planes of p.n: 0 the
// pressure, 1 .. 3 the shear stress, 4 the heat flux, 5 the temperature of the wall, 6 1 on a wall face and 0 elsewhere.  The faces that are
// not in the list (the front and back of a 2D mesh) carry no flux and have no loads.  p.i3 1 for viscous flow.  The arithmetic is
// `Euler::boundary_loads`'s.
@compute @workgroup_size(256)
fn k_gas_wall(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let m = p.n;
    let nb = p.nf - p.ni;
    let i = u32(ie[j]);
    let f = p.ni + i;
    let c = own[f];
    oa[j] = ia[4u * p.nc + c];
    for (var k = 1u; k < 7u; k = k + 1u) { oa[k * m + j] = real(0); }
    if (u32(gas_bct(0u, i)) != BC_WALL) { return; }
    oa[6u * m + j] = real(1);
    if (p.i3 == 0u) {
        // the gas next to a wall of inviscid flow: no shear, no heat, its own temperature
        oa[5u * m + j] = ia[5u * p.nc + c];
        return;
    }
    let s = sf_at(f);
    let area = sqrt(dotv(s, s));
    let ri = real(1) / area;
    let n = V(s.x * ri, s.y * ri, s.z * ri);
    let v = gas_viscous(f, c, c, n, area);
    let sx = -v[1] / area;
    let sy = -v[2] / area;
    let sz = -v[3] / area;
    oa[m + j] = sx;
    oa[2u * m + j] = sy;
    oa[3u * m + j] = sz;
    oa[4u * m + j] = v[4] / area + (gas_bct(2u, i) * sx + gas_bct(3u, i) * sy + gas_bct(4u, i) * sz);
    oa[5u * m + j] = ib[8u * nb + i];
}

// ---- the local time step ---------------------------------------------------------------------------------------------------------------

// the largest stable time step of every cell (compressible::local_dt) and, per workgroup, the smallest of them.
// ia W, ig BCT, ih the eddy viscosity the last step stored (with the k-omega model), sc; oa dt (nc), ob the minima (one per workgroup).
// p.i3 1 for viscous flow, p.i4 1 with the eddy viscosity.
@compute @workgroup_size(256)
fn k_gas_dt(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_s1[l.x] = BIG;
    if (c < p.n) {
        let w = gas_w(c);
        let a = gas_sound(w);
        var nu = real(0);
        if (p.i3 == 1u) {
            let mu = gas_mu(ia[5u * p.nc + c]);
            if (p.i4 == 1u) {
                let mu_t = ih[c];
                nu = max(real(4) / real(3) * (mu + mu_t), sc[SC_GAMMA] * (mu / sc[SC_PR] + mu_t / sc[SC_PRT])) / w.rho;
            } else {
                nu = max(real(4) / real(3), sc[SC_GAMMA] / sc[SC_PR]) * mu / w.rho;
            }
        }
        var sum = real(0);
        var diff = real(0);
        for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
            let f = cfc[k];
            if (f >= p.ni && u32(gas_bct(0u, f - p.ni)) == BC_EMPTY) { continue; }
            let s = sf_at(f);
            let area = sqrt(dotv(s, s));
            sum = sum + abs(w.u * s.x + w.v * s.y + w.w * s.z) + a * area;
            diff = diff + nu * area * area;
        }
        let dt = sc[SC_CFL] * real(2) * vol[c] / (sum + real(2) * diff / vol[c]);
        oa[c] = dt;
        a_s1[l.x] = dt;
    }
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l.x < s) { a_s1[l.x] = min(a_s1[l.x], a_s1[l.x + s]); }
        workgroupBarrier();
    }
    if (l.x == 0u && grp * WG < p.n) { ob[grp] = a_s1[0]; }
}

// ---- the Runge-Kutta stage ------------------------------------------------------------------------------------------------------------

// The conserved variables of the next stage: a u0 + (1 - a) (cur + dt / V r), r the net flux into the cell (the sum of the cell's face fluxes,
// minus on the faces it owns), and the checks of Euler::runge_kutta: per workgroup the sum of (r_rho / V)^2 (stage 0 only, p.i1 = 1) and the
// largest cell number + 1 of a cell whose density or pressure is not positive and finite (0 where there is none; accumulated over the stages).
// ie the stage's state (cur), ig the state the step started from (u0), ih the cells' time steps, ii the control block (0: the global time step),
// ik FL, sc (SC_A = a); oa the next state, ob the sums of squares, oc the largest bad cell.  p.i0 1: every cell takes the global time step.
@compute @workgroup_size(256)
fn k_gas_update(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_s0[l.x] = real(0);
    a_s2[l.x] = real(0);
    if (c < p.n) {
        let n = p.nc;
        let nf = p.nf;
        var r: array<real, 5>;
        for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
            let f = cfc[q];
            var s = real(1);
            if (own[f] == c) { s = real(-1); }
            for (var k = 0u; k < 5u; k = k + 1u) { r[k] = r[k] + s * ik[k * nf + f]; }
        }
        var dt = ih[c];
        if (p.i0 == 1u) { dt = ii[0]; }
        let a = sc[SC_A];
        var nx: array<real, 5>;
        for (var k = 0u; k < 5u; k = k + 1u) {
            nx[k] = a * ig[k * n + c] + (real(1) - a) * (ie[k * n + c] + dt / vol[c] * r[k]);
            oa[k * n + c] = nx[k];
        }
        if (p.i1 == 1u) {
            let rv = r[0] / vol[c];
            a_s0[l.x] = rv * rv;
        }
        let rho = nx[0];
        let uu = nx[1] / rho;
        let vv = nx[2] / rho;
        let ww = nx[3] / rho;
        let pr = (sc[SC_GAMMA] - real(1)) * (nx[4] - real(0.5) * rho * (uu * uu + vv * vv + ww * ww));
        if (!(rho > real(0) && pr > real(0) && pr < BIG)) { a_s2[l.x] = real(c) + real(1); }
    }
    a_reduce_sum(l.x);
    a_reduce_max(l.x);
    if (l.x == 0u && grp * WG < p.n) {
        if (p.i1 == 1u) { ob[grp] = a_s0[0]; }
        oc[grp] = max(oc[grp], a_s2[0]);
    }
}

// ---- the global time step ---------------------------------------------------------------------------------------------------------------

// The step of a run in time: the smallest of the workgroups' minima (ia, p.i0 of them) and the time left, into oa[0].  One workgroup.
@compute @workgroup_size(256)
fn k_gas_dt_global(@builtin(local_invocation_id) l: vec3<u32>) {
    var m = BIG;
    for (var i = l.x; i < p.i0; i = i + WG) { m = min(m, ia[i]); }
    a_s1[l.x] = m;
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l.x < s) { a_s1[l.x] = min(a_s1[l.x], a_s1[l.x + s]); }
        workgroupBarrier();
    }
    if (l.x == 0u) { oa[0] = min(a_s1[0], sc[SC_TREM]); }
}

// ---- the k-omega SST model (compressible/turbulence.rs) ---------------------------------------------------------------------------------

const SST_A1: real = 0.31;
const SST_BSTAR: real = 0.09;
const SST_SK1: real = 0.85;
const SST_SK2: real = 1.0;
const SST_SW1: real = 0.5;
const SST_SW2: real = 0.856;
const SST_B1: real = 0.075;
const SST_B2: real = 0.0828;
const SST_G2: real = 0.44;

// omega of a cell next to a no-slip wall, 6 nu / (beta_1 d^2): nu at the wall's temperature when the wall holds one (kind 2), else at the
// cell's.  pr and tc the cell's pressure and temperature, tw the wall's temperature, d the distance (Sst::held_omega).
fn gas_held_omega(pr: real, tc: real, kind: real, tw: real, d: real) -> real {
    var t = tc;
    if (kind > real(1.5)) { t = tw; }
    let nu = gas_mu(t) / (pr / (sc[SC_R] * t));
    return real(6) * nu / (SST_B1 * d * d);
}

// k and omega of the cells: floored, the wall cells' omega held.  ie the stage's state (planes 0, 5, 6), ia W, il CL (planes 4 .. 6); oa SPEC.
@compute @workgroup_size(256)
fn k_gas_sst_spec(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let rho = ia[c];
    let k = max(ie[5u * n + c] / rho, sc[SC_FLOOR_K]);
    var om = max(ie[6u * n + c] / rho, sc[SC_FLOOR_W]);
    let kind = il[5u * n + c];
    if (kind > real(0.5)) { om = gas_held_omega(ia[4u * n + c], ia[5u * n + c], kind, il[6u * n + c], il[4u * n + c]); }
    oa[c] = k;
    oa[n + c] = om;
}

// What each boundary face gives k and omega: nothing (zero gradient), 0 and ten times the held omega on a wall, the inflow where gas comes in.
// One thread per boundary face.  ia W, ib BG, ic SPEC, ig BCT; oa GIVEN.
@compute @workgroup_size(256)
fn k_gas_sst_given(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let nb = p.nf - p.ni;
    let f = p.ni + i;
    let kind = u32(gas_bct(0u, i));
    var flag = real(1);
    var gk = real(0);
    var gw = real(0);
    if (kind == BC_EMPTY) {
        flag = real(0);
    } else if (kind == BC_WALL) {
        flag = real(3);
        gw = real(10) * ic[p.nc + own[f]];
    } else if (gas_bct(8u, i) > real(0.5)) {
        let c = own[f];
        let s = sf_at(f);
        let ri = real(1) / sqrt(dotv(s, s));
        let n = V(s.x * ri, s.y * ri, s.z * ri);
        let through = real(0.5) * (ia[p.nc + c] + ib[nb + i]) * n.x + real(0.5) * (ia[2u * p.nc + c] + ib[2u * nb + i]) * n.y + real(0.5) * (ia[3u * p.nc + c] + ib[3u * nb + i]) * n.z;
        if (through < real(0)) {
            flag = real(2);
            gk = gas_bct(9u, i);
            gw = gas_bct(10u, i);
        }
    }
    oa[i] = flag;
    oa[nb + i] = gk;
    oa[2u * nb + i] = gw;
}

// The least-squares gradients of k and omega (GV planes 12 .. 14 and 15 .. 17), the boundary values the faces' GIVEN (or the cell's own).
// ia SPEC, ib GIVEN, ij LS; oa GV.
@compute @workgroup_size(256)
fn k_gas_sst_grad(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let nb = p.nf - p.ni;
    let sk = ia[c];
    let sw = ia[n + c];
    var b: array<real, 6>;
    for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
        let f = cfc[q];
        var d: V;
        var vk: real;
        var vw: real;
        if (f < p.ni) {
            let dd = dl_at(f);
            var o: u32;
            if (own[f] == c) {
                d = dd;
                o = nbr[f];
            } else {
                d = negv(dd);
                o = own[f];
            }
            vk = ia[o];
            vw = ia[n + o];
        } else {
            let i = f - p.ni;
            let flag = ib[i];
            if (flag < real(0.5)) { continue; }
            d = dl_at(f);
            vk = sk;
            vw = sw;
            if (flag > real(1.5)) {
                vk = ib[nb + i];
                vw = ib[2u * nb + i];
            }
        }
        let wt = real(1) / dotv(d, d);
        let dk = vk - sk;
        let dw = vw - sw;
        b[0] = b[0] + wt * d.x * dk;
        b[1] = b[1] + wt * d.y * dk;
        b[2] = b[2] + wt * d.z * dk;
        b[3] = b[3] + wt * d.x * dw;
        b[4] = b[4] + wt * d.y * dw;
        b[5] = b[5] + wt * d.z * dw;
    }
    for (var r = 0u; r < 3u; r = r + 1u) {
        oa[(12u + r) * n + c] = gas_ls(c, r, 0u) * b[0] + gas_ls(c, r, 1u) * b[1] + gas_ls(c, r, 2u) * b[2];
        oa[(15u + r) * n + c] = gas_ls(c, r, 0u) * b[3] + gas_ls(c, r, 1u) * b[4] + gas_ls(c, r, 2u) * b[5];
    }
}

// The integral of psi^-4 over y in [ya, yb] with psi linear from pa to pb (turbulence::sst::near_wall_source_factor), in the form
// (yb - ya) (pa^2 + pa pb + pb^2) / (3 pa^3 pb^3): the CPU's difference quotient (1/pa^3 - 1/pb^3) / (pb - pa) is the same number
// but loses every digit in single precision where psi hardly changes over the cell, and this one has no such place.
fn gas_mean_integral(ya: real, yb: real, pa: real, pb: real) -> real {
    return (yb - ya) * (pa * pa + pa * pb + pb * pb) / (real(3) * pa * pa * pa * pb * pb * pb);
}

// The factor on the production and the destruction of omega of cell c: their mean over the cell for the profile of omega around it,
// not the centre value (near_wall_source_factor).  psi = omega^(-1/2) at the cell's lowest and highest face in wall distance, linear
// between them and the centre; 1 in the held (wall) cells.  ib SPEC (omega, plane 1), oc CL (planes 4 and 5: the wall distance, the wall flag).
fn gas_source_mean(c: u32) -> real {
    let n = p.nc;
    if (oc[5u * n + c] > real(0.5)) { return real(1); }
    let yc = oc[4u * n + c];
    let pc = real(1) / sqrt(max(ib[n + c], TINY));
    var ly = BIG;
    var hy = -BIG;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let yf = wt[f] * oc[4u * n + own[f]] + (real(1) - wt[f]) * oc[4u * n + nbr[f]];
            ly = min(ly, yf);
            hy = max(hy, yf);
        }
    }
    // the centre has to lie inside the range of the faces, not at its end (the tolerance is the host's)
    let tol = real(1e-5) * yc;
    if (!(ly < yc - tol && hy > yc + tol) || !(pc > real(0)) || !finite(pc)) { return real(1); }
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
            let yf = w * oc[4u * n + o] + (real(1) - w) * oc[4u * n + q];
            let pf = w * (real(1) / sqrt(max(ib[n + o], TINY))) + (real(1) - w) * (real(1) / sqrt(max(ib[n + q], TINY)));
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
    if (!(lp > real(0)) || !(hp > real(0))) { return real(1); }
    let pl = lp / pc;
    let ph = hp / pc;
    let cells = (gas_mean_integral(ly, yc, pl, real(1)) + gas_mean_integral(yc, hy, real(1), ph)) / (hy - ly);
    let rl = yc / ly;
    let rh = yc / hy;
    let exact = yc * yc * (rl * rl + rl * rh + rh * rh) / (real(3) * ly * hy);
    if (finite(cells) && finite(exact)) { return clamp(cells, real(1), max(exact, real(1))); }
    return real(1);
}

// The closure of every cell: the eddy viscosity, the diffusivities, the sources and the sinks (Sst::closure's rows).
// own, nbr, wt, cst, cfc; ia W, ib SPEC, id GV; oc CL (reads the wall distance and the wall flag; writes the sources 0, 1 and the sinks 2, 3); oa MUT, ob GM.
@compute @workgroup_size(256)
fn k_gas_sst_cell(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    let mean = gas_source_mean(c);
    let rho = ia[c];
    let k = ib[c];
    let om = ib[n + c];
    let mu = gas_mu(ia[5u * n + c]);
    let nu = mu / rho;
    let d = oc[4u * n + c];
    var s2 = real(0);
    for (var i = 0u; i < 3u; i = i + 1u) {
        for (var j = 0u; j < 3u; j = j + 1u) {
            let s = real(0.5) * (id[(3u * i + j) * n + c] + id[(3u * j + i) * n + c]);
            s2 = s2 + real(2) * s * s;
        }
    }
    let div = id[c] + id[4u * n + c] + id[8u * n + c];
    let s2_traceless = max(s2 - real(2) / real(3) * div * div, real(0));
    let kw = id[12u * n + c] * id[15u * n + c] + id[13u * n + c] * id[16u * n + c] + id[14u * n + c] * id[17u * n + c];
    let cd = max(real(2) * SST_SW2 / om * kw, real(1e-10));
    let inner = max(sqrt(k) / (SST_BSTAR * om * d), real(500) * nu / (d * d * om));
    let x1 = min(inner, real(4) * SST_SW2 * k / (cd * d * d));
    let x2 = x1 * x1;
    let f1 = rtanh(x2 * x2);
    let arg2 = max(real(2) * sqrt(k) / (SST_BSTAR * om * d), real(500) * nu / (d * d * om));
    let f2 = rtanh(arg2 * arg2);
    let denominator = max(SST_A1 * om, f2 * sqrt(s2));
    let mu_t = rho * SST_A1 * k / denominator;
    let strain = min(s2_traceless, real(10) * SST_BSTAR * om * denominator / SST_A1);
    let cross = real(2) * (real(1) - f1) * rho * SST_SW2 / om * kw;
    oa[c] = mu_t;
    ob[c] = mu + (f1 * SST_SK1 + (real(1) - f1) * SST_SK2) * mu_t;
    ob[n + c] = mu + (f1 * SST_SW1 + (real(1) - f1) * SST_SW2) * mu_t;
    oc[c] = mu_t * strain;
    oc[n + c] = (f1 * (real(5) / real(9)) + (real(1) - f1) * SST_G2) * rho * strain * mean + max(cross, real(0));
    oc[2u * n + c] = SST_BSTAR * om;
    oc[3u * n + c] = (f1 * SST_B1 + (real(1) - f1) * SST_B2) * om * mean + max(-cross, real(0)) / (rho * om);
}

// the factor that scales the diffusivity of omega across a face to the flux of the near-wall profile (turbulence::sst::near_wall_flux)
fn gas_near_wall_factor(a: real, b: real, w: real) -> real {
    // the factor does not change when a and b are scaled together: keep them in range
    let s = max(a, b);
    let p1 = a / s;
    let q1 = b / s;
    let f = w * p1 + (real(1) - w) * q1;
    return real(2) * p1 * p1 * q1 * q1 / (f * f * f * (p1 + q1));
}

// the fluxes of rho k and rho omega through every face (Sst::transport): the mass flux (FL plane 0) carries the upwind value, the gradients
// diffuse it.  ib SPEC, ic GM, id GV, ie GIVEN, ig BG, ih CL (the wall distance); oa FL (reads plane 0, writes planes 5 and 6).
@compute @workgroup_size(256)
fn k_gas_sst_flux(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.nf) { return; }
    let nf = p.nf;
    let nc = p.nc;
    let nb = nf - p.ni;
    let o = own[f];
    let s = sf_at(f);
    let area = sqrt(dotv(s, s));
    let ri = real(1) / area;
    let n = V(s.x * ri, s.y * ri, s.z * ri);
    let mdot = oa[f];
    var out: array<real, 2>;
    if (f < p.ni) {
        let pc = nbr[f];
        let d = dl_at(f);
        let wgt = wt[f];
        // the diffusivity of omega: the interpolation, scaled by the near-wall profile's flux
        var gamma_w = wgt * ic[nc + o] + (real(1) - wgt) * ic[nc + pc];
        let exact = gas_near_wall_factor(ih[4u * nc + o], ih[4u * nc + pc], wgt);
        let cells = gas_near_wall_factor(real(1) / sqrt(max(ib[nc + o], TINY)), real(1) / sqrt(max(ib[nc + pc], TINY)), wgt);
        if (finite(exact) && finite(cells)) { gamma_w = gamma_w * clamp(cells, min(exact, real(1)), max(exact, real(1))); }
        for (var k = 0u; k < 2u; k = k + 1u) {
            var up = ib[k * nc + pc];
            if (mdot >= real(0)) { up = ib[k * nc + o]; }
            var gamma = wgt * ic[o] + (real(1) - wgt) * ic[pc];
            if (k == 1u) { gamma = gamma_w; }
            let go = gas_gv(o, 4u + k);
            let gp = gas_gv(pc, 4u + k);
            let mean = V((go.x + gp.x) * real(0.5), (go.y + gp.y) * real(0.5), (go.z + gp.z) * real(0.5));
            let gf = gas_correct(mean, ib[k * nc + pc] - ib[k * nc + o], d);
            out[k] = mdot * up - gamma * dotv(gf, n) * area;
        }
    } else {
        let i = f - p.ni;
        let flag = ie[i];
        if (flag > real(0.5)) {
            for (var k = 0u; k < 2u; k = k + 1u) {
                let spec = ib[k * nc + o];
                if (flag < real(1.5)) {
                    out[k] = mdot * spec;
                } else {
                    let val = ie[(1u + k) * nb + i];
                    var carried = spec;
                    if (mdot < real(0)) { carried = val; }
                    let d = dl_at(f);
                    let gf = gas_correct(gas_gv(o, 4u + k), val - spec, d);
                    var gamma = ic[k * nc + o];
                    if (flag > real(2.5)) { gamma = gas_mu(ig[8u * nb + i]); }
                    out[k] = mdot * carried - gamma * dotv(gf, n) * area;
                }
            }
        }
    }
    oa[5u * nf + f] = out[0];
    oa[6u * nf + f] = out[1];
}

// The k-omega variables of the next stage: the stage update with the destruction taken implicitly, the floors and the wall cells' omega
// (Euler::turbulence_stage).  ie the stage's state, ig the state the step started from, ih the cells' time steps, ii the control block,
// ik FL (planes 5, 6), il CL, oa the next state (planes 0 .. 4 are in; planes 5, 6 are made here), oc the largest bad cell as in k_gas_update.
// p.i0 1: every cell takes the global time step.
@compute @workgroup_size(256)
fn k_gas_sst_update(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let c = grp * WG + l.x;
    a_s2[l.x] = real(0);
    if (c < p.n) {
        let n = p.nc;
        let nf = p.nf;
        var r: array<real, 2>;
        for (var q = cst[c]; q < cst[c + 1u]; q = q + 1u) {
            let f = cfc[q];
            var s = real(1);
            if (own[f] == c) { s = real(-1); }
            r[0] = r[0] + s * ik[5u * nf + f];
            r[1] = r[1] + s * ik[6u * nf + f];
        }
        r[0] = r[0] + vol[c] * il[c];
        r[1] = r[1] + vol[c] * il[n + c];
        var dt = ih[c];
        if (p.i0 == 1u) { dt = ii[0]; }
        let a = sc[SC_A];
        let rho = oa[c];
        var nx: array<real, 2>;
        for (var k = 0u; k < 2u; k = k + 1u) {
            let q_exp = a * ig[(5u + k) * n + c] + (real(1) - a) * (ie[(5u + k) * n + c] + dt / vol[c] * r[k]);
            var fl = sc[SC_FLOOR_K];
            if (k == 1u) { fl = sc[SC_FLOOR_W]; }
            nx[k] = max(q_exp / (real(1) + (real(1) - a) * dt * il[(2u + k) * n + c]), rho * fl);
        }
        let kind = il[5u * n + c];
        if (kind > real(0.5)) {
            let uu = oa[n + c] / rho;
            let vv = oa[2u * n + c] / rho;
            let ww = oa[3u * n + c] / rho;
            let pr = (sc[SC_GAMMA] - real(1)) * (oa[4u * n + c] - real(0.5) * rho * (uu * uu + vv * vv + ww * ww));
            nx[1] = rho * gas_held_omega(pr, pr / (rho * sc[SC_R]), kind, il[6u * n + c], il[4u * n + c]);
        }
        oa[5u * n + c] = nx[0];
        oa[6u * n + c] = nx[1];
        if (!(finite(nx[0]) && finite(nx[1]))) { a_s2[l.x] = real(c) + real(1); }
    }
    a_reduce_max(l.x);
    if (l.x == 0u && grp * WG < p.n) { oc[grp] = max(oc[grp], a_s2[0]); }
}
