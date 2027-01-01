// Kernels of the two-phase VOF time step on the device (GpuTwoPhase), after the operators of fv.wgsl, the
// SIMPLEC kernels of simple.wgsl and the phase-fraction kernels of alpha.wgsl, whose head (precision, roles, the
// parameter block, helpers) is in front of this source. The names start with `k_tp_` or `tp_`.
//
// The arithmetic is written in the order of `TwoPhase::step` (vof/inter.rs), term by term, so that the 64-bit
// results agree with the CPU's to round-off.
//
// Roles as in fv.wgsl. The constants of the step (`tc`, eight real numbers) are bound as the input `il` wherever a
// kernel needs them:
//    0 dt   1 e0   2 e1   3 e2   (the BDF2 coefficients of `step`: ω/(1+ω), ω, ω²/(1+ω); zero for Euler)
//    4 h = ½ dt / dt_previous (the extrapolation of the α flux)   5 1 when a previous time level exists
//    6 λ, the relaxation of the momentum predictor of this outer iteration   7 spare
//    8 9 10 the velocity the damping zones relax the flow to (TwoPhase::set_damping_target)
//    11 12 13 the uniform acceleration of the frame (TwoPhase::set_frame_acceleration)

// ---- the α step's flux ----------------------------------------------------------------------------------

// The flux that carries α: the face flux extrapolated to the middle of the step, φ + h (φ - φ_previous), or φ
// when there is no previous level.  ia flux, ib previous flux, il tc; oa the extrapolated flux.
@compute @workgroup_size(256)
fn k_tp_rel(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (il[5] > real(0.5)) {
        oa[f] = ia[f] + il[4] * (ia[f] - ib[f]);
    } else {
        oa[f] = ia[f];
    }
}

// ---- boundary values that depend on the solution ----------------------------------------------------------

// The water fraction and p_rgh on the faces of the pressure-controlled patches (TwoPhase::update_boundaries):
// α is the cell's where the flux leaves and the outside value where it enters; p_rgh follows from the kind of
// the patch. One thread per boundary face (p.n = number of boundary faces); a face of another patch is left alone.
// The table `id` has six planes of p.n numbers per boundary face:
//   0 the kind: 0 not a pressure patch, 1 atmosphere (air outside), 2 calm water outside with the level
//     gravity's potential, 3 calm water outside with the column value of the mixture's gravity
//   1 the water fraction outside   2 p0 (kind 1), p_level (kind 2) or the column value (kind 3)
//   3 the still water level   4 g.x_f of the face   5 spare
// own, cc; ia α of the cells, ib the flux, ic ρ of the cells, id the table; oa α of the boundary faces,
// ob p_rgh of the boundary faces; sc [ρ_water, ρ_air, |g|, up x, up y, up z].
fn tp_rho(a: real) -> real {
    let c = clamp(a, real(0), real(1));
    return c * sc[0] + (real(1) - c) * sc[1];
}

@compute @workgroup_size(256)
fn k_tp_atm(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    let kind = u32(id[b]);
    if (kind == 0u) { return; }
    let f = p.ni + b;
    let c = own[f];
    let outside = id[p.n + b];
    var a = outside;
    if (ib[f] > real(0)) { a = ia[c]; }
    oa[b] = a;
    let ghf = id[4u * p.n + b];
    if (kind == 1u) {
        ob[b] = id[2u * p.n + b] - tp_rho(a) * ghf;
    } else if (kind == 2u) {
        // the calm water outside as a ghost cell in balance with the cell: the air value plus the cell's own
        // level potential for the outside level (TwoPhase::level_potential)
        let l = id[3u * p.n + b];
        let h = dotv(cc_at(c), V(sc[3], sc[4], sc[5]));
        var side = sc[1];
        if (h < l) { side = sc[0]; }
        let pot = (ic[c] - side) * sc[2] * h + (side - sc[1]) * sc[2] * l;
        ob[b] = id[2u * p.n + b] + sc[1] * sc[2] * l + pot;
    } else {
        ob[b] = id[2u * p.n + b] + (tp_rho(outside) - ic[c]) * ghf;
    }
}

// The viscosity of the momentum flux through the faces of no-slip walls when a wall treatment carries the shear:
// μ(α) ν_w / ν (TwoPhase::wall_mu). One thread per boundary face; other faces are left alone.
// ia the wall mask, ib the wall viscosity ν_w of the faces, ic α of the boundary faces; oa the viscosity of every
// face (the boundary face b is at p.ni + b); sc [μ_water, μ_air, ν].
@compute @workgroup_size(256)
fn k_tp_wallmu(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    if (ia[b] > real(0.5)) {
        let a = clamp(ic[b], real(0), real(1));
        let mu = a * sc[0] + (real(1) - a) * sc[1];
        oa[p.ni + b] = mu * ib[b] / sc[2];
    }
}

// ---- the momentum matrices --------------------------------------------------------------------------------

// The conservative time term of the momentum equation of one component with BDF2's second difference, the damping
// zones' sink -ρ σ (u - target) (implicit in u) and the frame's acceleration:
//   diag += ρ V ((1 + e0) / dt + σ)
//   source += ρ V (e1 u_old - e2 u_previous) / dt (with a previous level)
//             + ρ_old u_old V / dt + ρ V (σ target + a_frame)
// vol; ia ρ, ib ρ_old, ic u_old, id u_previous, ie σ (per cell), il tc; oa diag, ob source; p.i0 the component
// (which of the target velocity and the frame acceleration in tc). One thread per cell.
@compute @workgroup_size(256)
fn k_tp_time(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let rho = ia[c];
    let dt = il[0];
    let sigma = ie[c];
    oa[c] = oa[c] + rho * vol[c] * ((real(1) + il[1]) / dt + sigma);
    var s = ob[c];
    if (il[5] > real(0.5)) {
        s = s + rho * vol[c] * (il[2] * ic[c] - il[3] * id[c]) / dt;
    }
    s = s + (ib[c] * ic[c] * vol[c] / dt + rho * vol[c] * (sigma * il[8u + p.i0] + il[11u + p.i0]));
    ob[c] = s;
}

// What a force makes of a component of a cell's velocity, r_A = V / a_P, and the cell coefficients of its transient
// Rhie-Chow term: (ρ_old + e1 ρ) r_A / dt and -e2 ρ r_A / dt.  vol; ia the component's diagonal, ib ρ, ic ρ_old, il tc;
// oa r_A, ob, oc.
@compute @workgroup_size(256)
fn k_tp_rau(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let ra = vol[c] / ia[c];
    oa[c] = ra;
    ob[c] = (ic[c] + il[2] * ib[c]) * ra / il[0];
    oc[c] = -il[3] * ib[c] * ra / il[0];
}

// The flux of a cell vector (u0, u1, u2) through an inner face, linearly interpolated and not gradient corrected
// (TwoPhase::face_flux).
fn tp_lin(w: real, a: real, b: real) -> real {
    return w * a + (real(1) - w) * b;
}

// On the faces, a quantity of the cells of which each component of the velocity has its own (`through_faces` in
// vof/inter.rs): each component counts by how much of the face it goes through. With p.i0 = 1 it is the pressure's
// coefficient, for which a crushed cell and a much larger one stand one behind the other in the way (`k_lopsided`).
// p.i1 is the number of components the case has (2 or 3). One thread per face.
// own, nbr, wt, sf; ia, ib, ic the components' in the cells; oa the faces'.
@compute @workgroup_size(256)
fn k_tp_through(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    var x = V(ia[po], ib[po], ic[po]);
    if (f < p.ni) {
        let q = nbr[f];
        let w = wt[f];
        let y = V(ia[q], ib[q], ic[q]);
        if (p.i0 == 1u && lopsided(w)) {
            let v = real(1) - w;
            x = V(real(1) / (v / x.x + w / y.x), real(1) / (v / x.y + w / y.y), real(1) / (v / x.z + w / y.z));
        } else {
            x = V(tp_lin(w, x.x, y.x), tp_lin(w, x.y, y.y), tp_lin(w, x.z, y.z));
        }
    }
    let s = sf_at(f);
    var sum = x.x * s.x * s.x + x.y * s.y * s.y;
    var all = s.x * s.x + s.y * s.y;
    if (p.i1 == 3u) {
        sum = sum + x.z * s.z * s.z;
        all = all + s.z * s.z;
    }
    // (the empty faces of a 2D mesh lie across the components it has)
    if (all > real(0)) { oa[f] = sum / all; } else { oa[f] = x.x; }
}

// The old time level's share of the face flux of HbyA: ddt_coef_f (F_old - F(u_old)) on the inner faces; with
// p.i0 = 1 it is added to what is there (the level before). Between a crushed cell and a much larger one it also takes
// back what the weights of `k_tp_ffi` do to the old velocity, which counts by the distance to the face as in F(u_old).
// One thread per inner face (p.n = n_internal).
// own, nbr, wt, sf; ia, ib, ic the old velocity's components, id the old flux, ie the face coefficient, ig, ih, ii the
// components' coefficients in the cells; oa out.
@compute @workgroup_size(256)
fn k_tp_ddtcorr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    let q = nbr[f];
    let w = wt[f];
    let s = sf_at(f);
    let ff = tp_lin(w, ia[po], ia[q]) * s.x + tp_lin(w, ib[po], ib[q]) * s.y + tp_lin(w, ic[po], ic[q]) * s.z;
    var x = ie[f] * (id[f] - ff);
    if (lopsided(w)) {
        let o = ig[po] * ia[po] * s.x + ih[po] * ib[po] * s.y + ii[po] * ic[po] * s.z;
        let n = ig[q] * ia[q] * s.x + ih[q] * ib[q] * s.y + ii[q] * ic[q] * s.z;
        x = x - (real(1) - real(2) * w) * (o - n);
    }
    if (p.i0 == 1u) {
        oa[f] = oa[f] + x;
    } else {
        oa[f] = x;
    }
}

// The plain gravity flux -(g.x_f) (ρ_N - ρ_P) |S|² / (d.S) rAUf on the inner faces (TwoPhase::gravity_flux; the
// boundary faces' stay zero).  one thread per inner face (p.n = n_internal).
// own, nbr, sf, dlt; ia ρ, ib g.x_f, ic rAUf; oa phig.
@compute @workgroup_size(256)
fn k_tp_phig(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let s = sf_at(f);
    let coef = dotv(s, s) / diffusion_ds(dl_at(f), s);
    oa[f] = -ib[f] * (ia[nbr[f]] - ia[own[f]]) * coef * ic[f];
}

// ---- the momentum predictor --------------------------------------------------------------------------------

// The matrix of the predictor of one component, from the momentum matrix: the source with the cell force and the
// relaxation, the diagonal divided by the relaxation factor λ (a copy: HbyA of the correctors keeps the original).
// vol; ia source, ib diag, ic u (the start of the solve), id the cell force (3 planes of nc), p.i0 the component,
// il tc; oa source, ob diag.
@compute @workgroup_size(256)
fn k_tp_pred(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let lam = il[6];
    oa[c] = ia[c] + vol[c] * id[p.i0 * p.nc + c] + (real(1) - lam) / lam * ib[c] * ic[c];
    ob[c] = ib[c] / lam;
}

// ---- the PISO correctors ----------------------------------------------------------------------------------

// HbyA of one component: (source - sum of the off-diagonal entries times the velocity) / a_P.
// own, nbr, cst, cfc; ia source, ib upper, ic lower, id diag, ie the velocity; oa HbyA.
@compute @workgroup_size(256)
fn k_tp_hbya(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var h = ia[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) {
                h = h - ib[f] * ie[nbr[f]];
            } else {
                h = h - ic[f] * ie[own[f]];
            }
        }
    }
    oa[c] = h / id[c];
}

// The flux of HbyA through the inner faces, plus the gravity flux and the old levels' share:
// F(HbyA) + (phig + ddt_corr), between a crushed cell and a much larger one with the weights of their shares of the way
// (what the step does to the velocities stands against the pressure there, see `TwoPhase::step`). One thread per inner
// face (p.n = n_internal).
// own, nbr, wt, sf; ia, ib, ic HbyA's components; id phig, ie ddt_corr; oa the flux.
@compute @workgroup_size(256)
fn k_tp_ffi(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    let q = nbr[f];
    let w = way_weight(wt[f]);
    let s = sf_at(f);
    let ff = tp_lin(w, ia[po], ia[q]) * s.x + tp_lin(w, ib[po], ib[q]) * s.y + tp_lin(w, ic[po], ic[q]) * s.z;
    oa[f] = ff + (id[f] + ie[f]);
}

// The flux of HbyA through the boundary faces: the boundary value of a component with a fixed value, the owner's
// HbyA otherwise; none through an empty patch. One thread per boundary face (p.n = number of boundary faces);
// oa[p.ni + b]. own, sf; ia, ib, ic HbyA's components; id, ie, ig the velocity components' boundary values; ih the
// flags (four planes of p.n numbers: component x, y, z has a fixed value on the face, the face is empty).
@compute @workgroup_size(256)
fn k_tp_ffb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    let f = p.ni + b;
    if (ih[3u * p.n + b] > real(0.5)) {
        oa[f] = real(0);
        return;
    }
    let c = own[f];
    let s = sf_at(f);
    var vx = ia[c];
    var vy = ib[c];
    var vz = ic[c];
    if (ih[b] > real(0.5)) { vx = id[b]; }
    if (ih[p.n + b] > real(0.5)) { vy = ie[b]; }
    if (ih[2u * p.n + b] > real(0.5)) { vz = ig[b]; }
    oa[f] = vx * s.x + vy * s.y + vz * s.z;
}

// ---- the forces across slanted cells ----------------------------------------------------------------------

// How much the cells' forces count in `k_tp_askew`, 0 to 1, by how alike the densities of a cell and its neighbours are
// (TwoPhase::alike).  own, nbr, cst, cfc; ia ρ; sc [the ratio of the lighter to the heavier up to which they do not
// count, the one from which they count in full]; oa the share.
@compute @workgroup_size(256)
fn k_tp_alike(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var ratio = real(1);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            let a = ia[own[f]];
            let b = ia[nbr[f]];
            ratio = min(ratio, min(a, b) / max(a, b));
        }
    }
    oa[c] = clamp((ratio - sc[0]) / (sc[1] - sc[0]), real(0), real(1));
}

// The force per unit volume left along the line between the centres on the two sides of every face when the forces on the
// faces and the latest pressure are taken together, as a flux (TwoPhase::net_force). Zero on the boundary faces whose
// pressure is not given: `k_tp_net` lets nothing through them.  One thread per face.
// own, nbr, fpat, sf, dlt; ia the forces' fluxes phig, ib rAUf, ic the conditions of p_rgh, id its cells, ie its boundary
// values; oa the force.
@compute @workgroup_size(256)
fn k_tp_straight(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var other: real;
    if (f < p.ni) {
        other = id[nbr[f]];
    } else if (bc_kind(f) == K_FIXED) {
        other = ie[f - p.ni];
    } else {
        oa[f] = real(0);
        return;
    }
    let s = sf_at(f);
    let flux = ib[f] * dotv(s, s) / diffusion_ds(dl_at(f), s) * (other - id[own[f]]);
    oa[f] = select(real(0), (ia[f] - flux) / ib[f], ib[f] > real(0));
}

// That force in the cells: the weighted least-squares fit of the gradients to what the lines have of it, with nothing through the
// boundary faces whose pressure is not given (TwoPhase::fit_faces).  The two sides of a face see its line and the force
// along it turned round, and the products the same.  One thread per cell.
// cst, cfc, fpat, sf, dlt; ia the force along the lines, ic the conditions of p_rgh; oa the force (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_net(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var a: array<real, 9>;
    var b: array<real, 3>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let s = sf_at(f);
        let ss = dotv(s, s);
        var d = s;
        var w = real(1) / ss;
        if (f < p.ni || bc_kind(f) == K_FIXED) {
            d = dl_at(f);
            w = real(1) / dotv(d, d);
            let x = w * ia[f] * diffusion_ds(d, s) / ss;
            b[0] = b[0] + d.x * x;
            b[1] = b[1] + d.y * x;
            b[2] = b[2] + d.z * x;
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

// What the forces along the lines leave out where a line stands askew on its face, as the pressure's flux has it:
// -rAUf k . N with k = S - d |S|²/(d.S) and N the net force in the cells on the two sides, less where the densities differ
// and limited on a poor mesh (TwoPhase::askew_force).  One thread per face.
// own, nbr, fpat, wt, sf, dlt; ia N (3 planes of nc), ib how much a cell counts, ic the conditions of p_rgh, id the force
// along the lines, ie rAUf, p.i0 = 1 on a poor mesh; oa the flux.
@compute @workgroup_size(256)
fn k_tp_askew(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (f >= p.ni && bc_kind(f) != K_FIXED) {
        oa[f] = real(0);
        return;
    }
    let s = sf_at(f);
    let d = dl_at(f);
    let r = dotv(s, s) / diffusion_ds(d, s);
    let k = V(s.x - d.x * r, s.y - d.y * r, s.z - d.z * r);
    let po = own[f];
    let n = p.nc;
    var askew = dotv(k, V(ia[po], ia[n + po], ia[2u * n + po]));
    var share = ib[po];
    if (f < p.ni) {
        let q = nbr[f];
        askew = tp_lin(way_weight(wt[f]), askew, dotv(k, V(ia[q], ia[n + q], ia[2u * n + q])));
        share = min(share, ib[q]);
    }
    oa[f] = -(share * limited(askew, id[f], p.i0 != 0u) * ie[f]);
}

// The pressure equation's source: each cell adds its faces' fluxes of `k_tp_askew` in face order (the owner's sign for
// the owner, the opposite for the neighbour, boundary faces only for their owner), then -div.
// own, cst, cfc; ia the fluxes, ib div, ic the source the matrix's other terms made (the base); oa the source.
@compute @workgroup_size(256)
fn k_tp_psrc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var s = ic[c];
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (own[f] == c) {
            s = s + ia[f];
        } else if (f < p.ni) {
            s = s - ia[f];
        }
    }
    oa[c] = s - ib[c];
}

// oa += ia (one thread per item).
@compute @workgroup_size(256)
fn k_tp_add(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = oa[i] + ia[i];
}

// oa = ia - ib (one thread per item): the corrected flux, the flux of HbyA less the pressure's.
@compute @workgroup_size(256)
fn k_tp_diff(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = ia[i] - ib[i];
}

// The area |S_f| of every face (thread f, p.n = nf), for k_tp_recon_i.  sf; oa the area.
@compute @workgroup_size(256)
fn k_tp_area(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let s = sf_at(f);
    oa[f] = sqrt(dotv(s, s));
}

// The inverse of the matrix sum S_f S_f^T / |S_f| of every cell that `k_tp_recon` solves with (thread c), six planes of nc
// (xx, xy, xz, yy, yz, zz), zero where it is singular. On a poor mesh (p.i0 = 1) a seventh plane has the weight of the fit
// in the cell, zero but in the rough ones, whose matrix has it on its diagonal (TwoPhase::in_the_cells).
// cst, cfc, sf; ia the areas, ib 1 in the rough cells (p.i0 = 1); sc [the weight of the fit, of all faces' together]; oa
// the inverse.
@compute @workgroup_size(256)
fn k_tp_recon_inv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var t: array<real, 6>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let s = sf_at(f);
        let a = ia[f];
        t[0] = t[0] + s.x * s.x / a;
        t[1] = t[1] + s.x * s.y / a;
        t[2] = t[2] + s.x * s.z / a;
        t[3] = t[3] + s.y * s.y / a;
        t[4] = t[4] + s.y * s.z / a;
        t[5] = t[5] + s.z * s.z / a;
    }
    if (p.i0 != 0u) {
        let lean = sc[0] * (t[0] + t[3] + t[5]) * ib[c];
        t[0] = t[0] + lean;
        t[3] = t[3] + lean;
        t[5] = t[5] + lean;
        oa[6u * p.nc + c] = lean;
    }
    let r = inv_sym3(t[0], t[1], t[2], t[3], t[4], t[5]);
    for (var i = 0u; i < 6u; i = i + 1u) { oa[i * p.nc + c] = r[i]; }
}

// `k_tp_recon` with the inverse of the cell's matrix and the areas kept (made once for the mesh by the two kernels above):
// only the right-hand side is summed over the faces.  cst, cfc, sf; ia phig, ib the pressure flux, ic rAUf, id the areas,
// ie the inverse, ig the fit of `k_tp_net` (p.i0 = 1, a poor mesh); oa the vector (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_recon_i(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var b0 = real(0);
    var b1 = real(0);
    var b2 = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let s = sf_at(f);
        let a = id[f];
        var fo = real(0);
        if (ic[f] > real(0)) { fo = (ia[f] - ib[f]) / ic[f]; }
        b0 = b0 + s.x * fo / a;
        b1 = b1 + s.y * fo / a;
        b2 = b2 + s.z * fo / a;
    }
    let n = p.nc;
    if (p.i0 != 0u) {
        let lean = ie[6u * n + c];
        b0 = b0 + lean * ig[c];
        b1 = b1 + lean * ig[n + c];
        b2 = b2 + lean * ig[2u * n + c];
    }
    oa[c] = ie[c] * b0 + ie[n + c] * b1 + ie[2u * n + c] * b2;
    oa[n + c] = ie[n + c] * b0 + ie[3u * n + c] * b1 + ie[4u * n + c] * b2;
    oa[2u * n + c] = ie[2u * n + c] * b0 + ie[4u * n + c] * b1 + ie[5u * n + c] * b2;
}

// The cell vectors from the face forces (phig - p_flux) / rAUf (TwoPhase::in_the_cells): the least-squares inverse of
// sum S_f F_f / |S_f| = (sum S_f S_f^T / |S_f|) v, zero force where rAUf is not positive. In the rough cells of a poor mesh
// (p.i0 = 1) it leans on the fit of `k_tp_net`.
// cst, cfc, sf; ia phig, ib the pressure flux, ic rAUf, id 1 in the rough cells, ie the fit (3 planes of nc); sc [the
// weight of the fit]; oa the vector (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_recon(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var t: array<real, 9>;
    var b: array<real, 3>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let s = sf_at(f);
        let a = sqrt(dotv(s, s));
        var fo = real(0);
        if (ic[f] > real(0)) { fo = (ia[f] - ib[f]) / ic[f]; }
        t[0] = t[0] + s.x * s.x / a;
        t[1] = t[1] + s.x * s.y / a;
        t[2] = t[2] + s.x * s.z / a;
        t[3] = t[3] + s.y * s.x / a;
        t[4] = t[4] + s.y * s.y / a;
        t[5] = t[5] + s.y * s.z / a;
        t[6] = t[6] + s.z * s.x / a;
        t[7] = t[7] + s.z * s.y / a;
        t[8] = t[8] + s.z * s.z / a;
        b[0] = b[0] + s.x * fo / a;
        b[1] = b[1] + s.y * fo / a;
        b[2] = b[2] + s.z * fo / a;
    }
    if (p.i0 != 0u) {
        let lean = sc[0] * (t[0] + t[4] + t[8]) * id[c];
        t[0] = t[0] + lean;
        t[4] = t[4] + lean;
        t[8] = t[8] + lean;
        b[0] = b[0] + lean * ie[c];
        b[1] = b[1] + lean * ie[p.nc + c];
        b[2] = b[2] + lean * ie[2u * p.nc + c];
    }
    let r = solve3(t, b);
    oa[c] = r.x;
    oa[p.nc + c] = r.y;
    oa[2u * p.nc + c] = r.z;
}

struct Fit { v: V, found: bool }

// The velocity that the fluxes of a cell say, t v = b, by elimination from the largest pivot on (vof::inter::walls::fit): the
// inverse by cofactors loses twice as many digits in a thin cell that leans. Not found in a cell that is too thin.
fn fit(sums: array<real, 9>, right: array<real, 3>, too_thin: real) -> Fit {
    var t = sums;
    var b = right;
    var v: array<real, 3>;
    var o = array<u32, 3>(0u, 1u, 2u);
    let least = too_thin * (t[0] + t[4] + t[8]);
    for (var k = 0u; k < 3u; k = k + 1u) {
        for (var i = k + 1u; i < 3u; i = i + 1u) {
            if (t[4u * o[i]] > t[4u * o[k]]) {
                let other = o[i];
                o[i] = o[k];
                o[k] = other;
            }
        }
        let q = o[k];
        if (!(t[4u * q] > least)) { return Fit(V(real(0), real(0), real(0)), false); }
        for (var i = k + 1u; i < 3u; i = i + 1u) {
            let r = o[i];
            let share = t[3u * r + q] / t[4u * q];
            for (var j = k + 1u; j < 3u; j = j + 1u) { t[3u * r + o[j]] = t[3u * r + o[j]] - share * t[3u * q + o[j]]; }
            b[r] = b[r] - share * b[q];
        }
    }
    for (var k = 3u; k > 0u; k = k - 1u) {
        let q = o[k - 1u];
        var left = b[q];
        for (var j = k; j < 3u; j = j + 1u) { left = left - t[3u * q + o[j]] * v[o[j]]; }
        v[q] = left / t[4u * q];
    }
    return Fit(V(v[0], v[1], v[2]), true);
}

// The force with which a wall, a plane of symmetry or an inlet holds the cell beside it (TwoPhase::led_by_the_fluxes): with
// it the cell goes across such faces as fast as the fluxes through its faces say. One thread per boundary face (p.n = nb);
// the first face of a cell whose flux is given does it for the cell.
// own, cst, cfc, fpat, sf; ia the flux, ic the conditions of p_rgh, ib, id, ie HbyA, ig, ih, ii r_A for each component; sc
// [ONE_WALL, TOO_THIN]; oa the cell force (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_walls(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let c = own[p.ni + i];
    var t: array<real, 9>;
    var b: array<real, 3>;
    var w: array<real, 9>;
    var first = p.nf;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let sv = sf_at(f);
        let s = array<real, 3>(sv.x, sv.y, sv.z);
        let a = sqrt(dotv(sv, sv));
        var given = false;
        if (f >= p.ni) {
            let kind = bc_kind(f);
            given = kind != K_FIXED && kind != K_EMPTY;
        }
        if (given) { first = min(first, f); }
        for (var r = 0u; r < 3u; r = r + 1u) {
            for (var q = 0u; q < 3u; q = q + 1u) {
                t[3u * r + q] = t[3u * r + q] + s[r] * s[q] / a;
                if (given) { w[3u * r + q] = w[3u * r + q] + s[r] * s[q] / (a * a); }
            }
            b[r] = b[r] + s[r] * ia[f] / a;
        }
    }
    if (first != p.ni + i) { return; }
    let said = fit(t, b, sc[1]);
    // a cell too thin for the fit goes as the forces have it
    if (!said.found) { return; }
    let through = said.v;
    let n = p.nc;
    let r_a = V(ig[c], ih[c], ii[c]);
    let off = V(through.x - (ib[c] + r_a.x * oa[c]), through.y - (id[c] + r_a.y * oa[n + c]), through.z - (ie[c] + r_a.z * oa[2u * n + c]));
    var seen: array<real, 3>;
    for (var r = 0u; r < 3u; r = r + 1u) {
        seen[r] = w[3u * r] * off.x + w[3u * r + 1u] * off.y + w[3u * r + 2u] * off.z;
    }
    w[0] = w[0] + sc[0];
    w[4] = w[4] + sc[0];
    w[8] = w[8] + sc[0];
    let more = scalev(solve3(w, seen), real(1) + sc[0]);
    oa[c] = oa[c] + more.x / r_a.x;
    oa[n + c] = oa[n + c] + more.y / r_a.y;
    oa[2u * n + c] = oa[2u * n + c] + more.z / r_a.z;
}

// The velocity from HbyA and the cell force: u = HbyA + r_A f.  ia HbyA, ib r_A, ic the cell force (3 planes of nc),
// p.i0 the component; oa u.
@compute @workgroup_size(256)
fn k_tp_ucorr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c] + ib[c] * ic[p.i0 * p.nc + c];
}

// ---- the friction inside a thick fluid (vof/inter/friction.rs) ---------------------------------------------

// How much of a component of a cell's velocity is its neighbours', by its momentum matrix (TwoPhase::neighbours_share).
// own, cst, cfc; ia upper, ib lower, ic diag; oa the share.
@compute @workgroup_size(256)
fn k_tp_share(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var near = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni) {
            if (own[f] == c) { near = near + ia[f]; } else { near = near + ib[f]; }
        }
    }
    oa[c] = clamp(-near / ic[c], real(0), real(1));
}

// What the flux through an inner face is off the mean of its two cells' velocities, times the neighbours' share
// (TwoPhase::off_the_mean), and the flux of HbyA with it. One thread per inner face (p.n = n_internal).
// own, nbr, wt, sf; ia, ib, ic the velocity's components, id the flux, ie the share; oa what the flux is off, ob the flux
// of HbyA.
@compute @workgroup_size(256)
fn k_tp_offmean(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    let q = nbr[f];
    let w = wt[f];
    let s = sf_at(f);
    let mean = tp_lin(w, ia[po], ia[q]) * s.x + tp_lin(w, ib[po], ib[q]) * s.y + tp_lin(w, ic[po], ic[q]) * s.z;
    let off = ie[f] * (id[f] - mean);
    oa[f] = off;
    ob[f] = ob[f] + off;
}

// oa = max(oa, ia) (one thread per item): no cell moves less easily than it would with its neighbours held still.
@compute @workgroup_size(256)
fn k_tp_atleast(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = max(oa[i], ia[i]);
}

// The flux of what the velocities have gained from the friction the correctors left out, less what the last corrector gave
// the flux of HbyA in `k_tp_offmean` (TwoPhase::finish_friction). Between a crushed cell and a much larger one the gains
// count as in `k_tp_ffi`; through the boundary only where the pressure is given. One thread per face.
// own, nbr, fpat, wt, sf; ia, ib, id the gain's components, ic the conditions of p_rgh, ie that part; oa the flux.
@compute @workgroup_size(256)
fn k_tp_gained(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    let s = sf_at(f);
    if (f >= p.ni) {
        oa[f] = real(0);
        if (bc_kind(f) == K_FIXED) { oa[f] = ia[po] * s.x + ib[po] * s.y + id[po] * s.z; }
        return;
    }
    let q = nbr[f];
    let w = way_weight(wt[f]);
    oa[f] = tp_lin(w, ia[po], ia[q]) * s.x + tp_lin(w, ib[po], ib[q]) * s.y + tp_lin(w, id[po], id[q]) * s.z - ie[f];
}

// oa = ia + ib (one thread per item).
@compute @workgroup_size(256)
fn k_tp_sum(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    oa[i] = ia[i] + ib[i];
}

// ---- the largest speed ---------------------------------------------------------------------------------------

// The speed of every cell, |u|.  ia, ib, ic the components; oa the speed.
@compute @workgroup_size(256)
fn k_tp_speed(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = sqrt(ia[c] * ia[c] + ib[c] * ib[c] + ic[c] * ic[c]);
}

// ---- the force of the fluid on named wall patches (FreeSurfaceRun::wall_force_parts) -------------------------

// Per boundary face b (p.n = number of boundary faces; `mask` 1 on the faces of the chosen patches, else 0): the
// pressure force pf S_f of the face (planes 0..2 of oa, nb numbers each; zero off the mask) and the viscosity of
// the wall flux, μ(α_b) ν_w/ν with the wall treatment's ν_w (TwoPhase::wall_mu; without a model μ(α_b)), times
// the mask (ob). pf = p_rgh_b + ρ_cell g·x_f, the total pressure of TwoPhase::patch_pressure.
// own, sf; ia p_rgh of the boundary faces, ib ρ of the cells, ic g·x_f of every face, id mask, ie α of the boundary
// faces, ig ν_w of the boundary faces; sc [μ_water, μ_air, ν, 1 with a model].
@compute @workgroup_size(256)
fn k_tp_wprep(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    var mu_eff = real(0);
    if (id[b] > real(0.5)) {
        let f = p.ni + b;
        let pf = ia[b] + ib[own[f]] * ic[f];
        let a = clamp(ie[b], real(0), real(1));
        let mu = a * sc[0] + (real(1) - a) * sc[1];
        mu_eff = mu;
        if (sc[3] > real(0.5)) { mu_eff = mu * ig[b] / sc[2]; }
        let s = sf_at(f);
        oa[b] = pf * s.x;
        oa[p.n + b] = pf * s.y;
        oa[2u * p.n + b] = pf * s.z;
    } else {
        oa[b] = real(0);
        oa[p.n + b] = real(0);
        oa[2u * p.n + b] = real(0);
    }
    ob[b] = mu_eff;
}

// the gradient (ic) of cell c
fn tp_grad_c(c: u32) -> V { return V(ic[c], ic[p.nc + c], ic[2u * p.nc + c]); }

// The viscous force of component p.i0 on the face: μ_w (u_c + ∇u_c·t - u_wall)/d_n |S| (TwoPhase::wall_tractions),
// t the part of the centre-to-face vector along the face, into plane 3 + p.i0 of oa. Zero where the viscosity is.
// own, sf, dlt; ia u of the cells (the component), ib u of the boundary faces, ic its gradient, id the viscosity.
@compute @workgroup_size(256)
fn k_tp_wvisc(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let b = gid(g, nw);
    if (b >= p.n) { return; }
    let k = (3u + p.i0) * p.n + b;
    let mu = id[b];
    if (mu == real(0)) {
        oa[k] = real(0);
        return;
    }
    let f = p.ni + b;
    let c = own[f];
    let s = sf_at(f);
    let area = sqrt(dotv(s, s));
    let n = V(s.x / area, s.y / area, s.z / area);
    let d = dl_at(f);
    let dn = dotv(d, n);
    let dtv = V(d.x - dn * n.x, d.y - dn * n.y, d.z - dn * n.z);
    let du = ia[c] + dotv(tp_grad_c(c), dtv) - ib[b];
    oa[k] = mu * du / dn * area;
}

var<workgroup> tp_s: array<real, 256>;

// Sums of the six planes of ia (nb numbers each, p.i0 = nb) by workgroups of 256: one workgroup per (plane, part),
// p.i1 parts per plane; the partial sums go to oa[plane * p.i1 + part]. A tree of fixed shape: the same sum every time.
@compute @workgroup_size(256)
fn k_tp_wsum1(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wg: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let grp = wg.x + wg.y * nw.x;
    let plane = grp / p.i1;
    let part = grp % p.i1;
    let i = part * WG + l.x;
    var v = real(0);
    if (plane < 6u && i < p.i0) { v = ia[plane * p.i0 + i]; }
    tp_s[l.x] = v;
    workgroupBarrier();
    for (var s = 128u; s > 0u; s = s >> 1u) {
        if (l.x < s) { tp_s[l.x] = tp_s[l.x] + tp_s[l.x + s]; }
        workgroupBarrier();
    }
    if (l.x == 0u && plane < 6u) { oa[plane * p.i1 + part] = tp_s[0]; }
}

// The six sums from the partial sums (p.i1 per plane): oa[plane]. One workgroup.
@compute @workgroup_size(256)
fn k_tp_wsum2(@builtin(local_invocation_id) l: vec3<u32>) {
    for (var plane = 0u; plane < 6u; plane = plane + 1u) {
        var v = real(0);
        for (var k = l.x; k < p.i1; k = k + WG) { v = v + ia[plane * p.i1 + k]; }
        tp_s[l.x] = v;
        workgroupBarrier();
        for (var s = 128u; s > 0u; s = s >> 1u) {
            if (l.x < s) { tp_s[l.x] = tp_s[l.x] + tp_s[l.x + s]; }
            workgroupBarrier();
        }
        if (l.x == 0u) { oa[plane] = tp_s[0]; }
        workgroupBarrier();
    }
}

// The split of the momentum convection of a scale-resolving free-surface run (the `ih` of `k_conv_split`): -1 in the cells the
// surface cuts (sc[0] < alpha < sc[1]), else the upwind weight sigma of the hybrid scheme (p.i0 = 1) or 0.
// ia alpha (cells), ib sigma (cells); sc [0.01, 0.99]; oa the split.
@compute @workgroup_size(256)
fn k_tp_split(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let a = ia[c];
    if (a > sc[0] && a < sc[1]) {
        oa[c] = real(-1);
    } else if (p.i0 == 1u) {
        oa[c] = ib[c];
    } else {
        oa[c] = real(0);
    }
}
