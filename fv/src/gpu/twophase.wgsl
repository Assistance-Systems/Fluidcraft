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

// The pressure's coefficient on the way between two centres (`on_the_faces` in vof/inter.rs): the fluids of the two cells
// stand one behind the other, each for its share of the way.
fn tp_behind(w: real, a: real, b: real) -> real {
    return real(1) / ((real(1) - w) / a + w / b);
}

// It from the cells' r, on the boundary the cell's own; with p.i0 = 1 each by how heavy what it moves there is. One thread per face.
// own, nbr, wt; ia r, ih how the faces count (`counts_as`); oa the coefficient.
@compute @workgroup_size(256)
fn k_tp_behind(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let r = ia[own[f]] / moved(f, p.i0 != 0u);
    if (f < p.ni) { oa[f] = tp_behind(wt[f], r, ia[nbr[f]] / moved(p.nf + f, p.i0 != 0u)); } else { oa[f] = r; }
}

// ---- how the faces count in their cells (vof/inter/halves.rs and vof/inter/edges.rs) -----------------------

// `ih` has two numbers for every face, one for its owner and behind all of these one for its neighbour: how heavy the half of the way from
// the centre of that cell is, over the cell's mixture (TwoPhase::halves). A number under zero, -k, says that the face has the k-th of the entries
// of three behind the others: how heavy that half is, how heavy what a force on the face moves there is, and what the face is to the cell at a
// sharp edge (gpu/twophase/halves.rs), the sum of LEANS, a face on which the cell ends there, AWAY, its side away from the wall, and BEYOND, such a
// side of the cell on the other side of it.
const LEANS: u32 = 1u;
const AWAY: u32 = 2u;
const BEYOND: u32 = 4u;

// Where the k-th of the entries begins that the number `minus_k` says.
fn entry_of(minus_k: real) -> u32 {
    return 2u * p.nf + 3u * (u32(-minus_k) - 1u);
}

// How heavy that half of the way is (Halves::half), 1 if the halves do not count (`weigh`).
fn heavy(at: u32, weigh: bool) -> real {
    if (!weigh) { return real(1); }
    if (ih[at] > real(0)) { return ih[at]; }
    return ih[entry_of(ih[at])];
}

// How heavy what a force on the face moves there is (Halves::moved).
fn moved(at: u32, weigh: bool) -> real {
    if (!weigh) { return real(1); }
    if (ih[at] > real(0)) { return ih[at]; }
    return ih[entry_of(ih[at]) + 1u];
}

// The place of face f in its cell c.  own.
fn place_in(f: u32, c: u32) -> u32 {
    if (own[f] != c) { return p.nf + f; }
    return f;
}

// How face f counts in the fit of cell c, one of its two cells: its area, the size of that over how heavy that half of the way is, for the
// matrix of the fit, and over how heavy what a force on it moves is, for the sum of what the forces give, and whether one of the two is other
// than one.  own, sf; ih.
struct Counts { s: V, a: real, by: real, odd: bool }

fn counts_as(f: u32, c: u32, weigh: bool) -> Counts {
    let at = place_in(f, c);
    let s = sf_at(f);
    let size = sqrt(dotv(s, s));
    let half = heavy(at, weigh);
    let force = moved(at, weigh);
    return Counts(s, size / half, size / force, half != real(1) || force != real(1));
}

// Whether what goes through the faces (`ig`) comes into cell c over a sharp edge, through a face on which the cell ends there
// (TwoPhase::beyond_edges).  own, cst, cfc; ig, oa the numbers of `ih`.
fn comes_over(c: u32) -> bool {
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let number = oa[place_in(f, c)];
        if (number < real(0) && (u32(oa[entry_of(number) + 2u]) & LEANS) != 0u) {
            var into = ig[f];
            if (own[f] == c) { into = -into; }
            if (into > real(0)) { return true; }
        }
    }
    return false;
}

// Where in the cells the water lies: how heavy the halves of the way to their faces are, for what the cells' mass has a say in. One thread
// per cell.  own, nbr, cst, cfc, cc, fc; ia the water fraction, ib its gradient, ic the density, id the first component's diagonal, ie
// friction's part of it, ig the mass flux; sc [the density of water, of air, STEEPER]; oa the numbers of `ih`.
@compute @workgroup_size(256)
fn k_tp_halves(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let a = ia[c];
    let middle = cc_at(c);
    let inertia = real(1) - ie[c] / id[c];
    let step = sc[0] - sc[1];
    var slope = V(real(0), real(0), real(0));
    var most = real(0);
    // a mixture whose fluids stand side by side, each free to go at its own pace (TwoPhase::side_by_side)
    var apart = real(1);
    if (a > real(1e-10) && a < real(1) - real(1e-10)) {
        let ease = a / (inertia * (sc[0] / ic[c]) + (real(1) - inertia)) + (real(1) - a) / (inertia * (sc[1] / ic[c]) + (real(1) - inertia));
        apart = real(1) / max(ease, real(1));
        let rise = scalev(V(ib[c], ib[p.nc + c], ib[2u * p.nc + c]), step);
        var rises = real(0);
        for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
            let x = dotv(rise, subv(fc_at(cfc[k]), middle));
            rises = rises + x * x;
        }
        if (rises > real(0)) {
            let more = abs(step) * min(a, real(1) - a);
            let by = inertia / ic[c];
            slope = scalev(rise, by * min(more / sqrt(real(0.5) * rises), sc[2]));
            most = by * more;
        }
    }
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let at = place_in(f, c);
        // (a number under zero stands for something else, and 32-bit numbers may round what a very light gas leaves of it away)
        let m = max(real(1) + clamp(dotv(slope, subv(fc_at(f), middle)), -most, most), real(1e-6));
        if (oa[at] > real(0)) {
            oa[at] = m;
            continue;
        }
        let entry = entry_of(oa[at]);
        let is = u32(oa[entry + 2u]);
        oa[entry] = m;
        oa[entry + 1u] = m;
        var beyond = own[f];
        if (beyond == c) { beyond = nbr[f]; }
        if (((is & AWAY) != 0u && comes_over(c)) || ((is & BEYOND) != 0u && comes_over(beyond))) { oa[entry + 1u] = apart; }
    }
}

// From the cells' ia, each cell by its share of what the face moves (`k_tp_shares`); on the boundary the cell's own. One thread per
// face.  own, nbr; ia the cells', ih the owners' shares; oa the faces'.
@compute @workgroup_size(256)
fn k_tp_byshares(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let x = ia[own[f]];
    if (f < p.ni) { oa[f] = tp_lin(ih[f], x, ia[nbr[f]]); } else { oa[f] = x; }
}

// On the faces, a quantity of the cells of which each component of the velocity has its own (`through_faces` in
// vof/inter.rs): each component counts by how much of the face it goes through. With p.i0 = 1 it is the pressure's
// coefficient (`k_tp_behind`), with p.i0 = 3 as with halves that are all as heavy, else interpolated, with p.i0 = 2 as in `k_tp_byshares`.
// p.i1 is the number of components the case has (2 or 3). One thread per face.
// own, nbr, wt, sf; ia, ib, ic the components' in the cells, ih how the faces count (`counts_as`), or the owners' shares; oa the faces'.
@compute @workgroup_size(256)
fn k_tp_through(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let po = own[f];
    var x = V(ia[po], ib[po], ic[po]);
    x = scalev(x, real(1) / moved(f, p.i0 == 1u));
    if (f < p.ni) {
        let q = nbr[f];
        var w = wt[f];
        if (p.i0 == 2u) { w = ih[f]; }
        let y = scalev(V(ia[q], ib[q], ic[q]), real(1) / moved(p.nf + f, p.i0 == 1u));
        if (p.i0 == 1u || p.i0 == 3u) {
            x = V(tp_behind(w, x.x, y.x), tp_behind(w, x.y, y.y), tp_behind(w, x.z, y.z));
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

// The matrix of the predictor of one component, from the momentum matrix: the source with the cell force, which is the
// diagonal times what the velocity gains from the forces on the faces, and the relaxation; the diagonal divided by the
// relaxation factor λ (a copy: HbyA of the correctors keeps the original).
// ia source, ib diag, ic u (the start of the solve), id what the velocities gain (3 planes of nc), p.i0 the component,
// il tc; oa source, ob diag.
@compute @workgroup_size(256)
fn k_tp_pred(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let lam = il[6];
    oa[c] = ia[c] + ib[c] * id[p.i0 * p.nc + c] + (real(1) - lam) / lam * ib[c] * ic[c];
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

// What the forces on the faces and the latest pressure together add to the flux of every face along the line between the
// centres on its two sides (TwoPhase::gain). Zero on the boundary faces whose pressure is not given: `k_tp_net` lets
// nothing through them.  One thread per face.
// own, nbr, fpat, sf, dlt; ia the forces' fluxes phig, ib rAUf, ic the conditions of p_rgh, id its cells, ie its boundary
// values; oa the flux.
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
    oa[f] = ia[f] - ib[f] * dotv(s, s) / diffusion_ds(dl_at(f), s) * (other - id[own[f]]);
}

// The matrix of the fit of `k_tp_net` in cell c (grad::line_sums): the lines between the centres, and the normals of the boundary
// faces whose pressure is not given, each by how heavy its half of the way is (`weigh`).  own, cst, cfc, fpat, sf, dlt; ic the conditions of
// p_rgh, ih how the faces count.
fn line_sums(c: u32, weigh: bool) -> array<real, 9> {
    var a: array<real, 9>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        var d = sf_at(f);
        if (f < p.ni || bc_kind(f) == K_FIXED) { d = dl_at(f); }
        let w = heavy(place_in(f, c), weigh) / dotv(d, d);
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
    return a;
}

// What the velocities in the cells gain by it: the weighted least-squares fit of the gradients to what the lines have of it, with
// nothing through the boundary faces whose pressure is not given (TwoPhase::fit_faces).  The two sides of a face see its line
// and the flux along it turned round, and the products the same. With p.i0 = 1 each line by how heavy what it moves in the cell is: what
// comes out is the gain of the cell's momentum.  One thread per cell.
// own, cst, cfc, fpat, sf, dlt; ia the fluxes along the lines, ic the conditions of p_rgh, ih how the faces count; oa the gain (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_net(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var b: array<real, 3>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (f < p.ni || bc_kind(f) == K_FIXED) {
            let s = sf_at(f);
            let d = dl_at(f);
            let x = moved(place_in(f, c), p.i0 != 0u) * ia[f] * diffusion_ds(d, s) / (dotv(d, d) * dotv(s, s));
            b[0] = b[0] + d.x * x;
            b[1] = b[1] + d.y * x;
            b[2] = b[2] + d.z * x;
        }
    }
    let r = solve3(line_sums(c, p.i0 != 0u), b);
    oa[c] = r.x;
    oa[p.nc + c] = r.y;
    oa[2u * p.nc + c] = r.z;
}

// How much of what a face between two cells moves is its owner's (TwoPhase::shares_of_the_way): each cell counts by how near it is, and by how
// much its half of the way stands against a force across the face. One thread per inner face (p.n = n_internal).
// own, nbr, wt, sf; ia, ib, ic what a force makes of the components in the cells (r_A), p.i0 how many have one of their own, ih how the faces
// count; oa the share.
@compute @workgroup_size(256)
fn k_tp_shares(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let near = way_weight(wt[f]);
    let s = sf_at(f);
    let o = near * (moved(f, true) * stands(own[f], s));
    let n = (real(1) - near) * (moved(p.nf + f, true) * stands(nbr[f], s));
    oa[f] = o / (o + n);
}

fn stands(c: u32, s: V) -> real {
    if (p.i0 == 1u) { return real(1) / ia[c]; }
    var against = s.x * s.x / ia[c] + s.y * s.y / ib[c];
    if (p.i0 > 2u) { against = against + s.z * s.z / ic[c]; }
    return against;
}

// What the forces along the lines leave out where a line stands askew on its face, as the pressure's flux has it:
// -k . N with k = S - d |S|²/(d.S) and N what the velocities gain in the cells on the two sides by their shares, limited on a poor mesh
// (TwoPhase::askew_gain).  One thread per face.
// own, nbr, fpat, sf, dlt; ia N (3 planes of nc), ic the conditions of p_rgh, id the fluxes along the lines, ie the owners' shares, p.i0 = 1
// on a poor mesh; oa the flux.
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
    if (f < p.ni) {
        let q = nbr[f];
        askew = tp_lin(ie[f], askew, dotv(k, V(ia[q], ia[n + q], ia[2u * n + q])));
    }
    oa[f] = -limited(askew, id[f], p.i0 != 0u);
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

// The inverse of the matrix sum S_f S_f^T / |S_f| of every cell that `k_tp_recon` solves with (thread c), six planes of nc
// (xx, xy, xz, yy, yz, zz), zero where it is singular. On a poor mesh (p.i0 = 1) a seventh plane has the weight of the fit
// in the cell, zero but in the rough ones, whose matrix has it on its diagonal (TwoPhase::in_the_cells).
// cst, cfc, sf; ib 1 in the rough cells (p.i0 = 1); sc [the weight of the fit, of all faces' together]; oa the inverse.
@compute @workgroup_size(256)
fn k_tp_recon_inv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var t: array<real, 6>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let s = sf_at(cfc[k]);
        let a = sqrt(dotv(s, s));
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

// The least-squares fit of a cell, its sums over the faces and its right-hand side, each face by how it counts (inter::face_sums); `odd` if
// a face does otherwise than in the inverse that `k_tp_recon_inv` made.
struct Sums { t: array<real, 9>, b: V, odd: bool }

// What `k_tp_recon` fits, without the matrix.  own, cst, cfc, sf; ia, ib, ih.
fn forces_right(c: u32, weigh: bool) -> Sums {
    var r: Sums;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        let x = counts_as(f, c, weigh);
        let fo = ia[f] - ib[f];
        r.b = V(r.b.x + x.s.x * fo / x.by, r.b.y + x.s.y * fo / x.by, r.b.z + x.s.z * fo / x.by);
        r.odd = r.odd || x.odd;
    }
    return r;
}

// own, cst, cfc, sf; ih.
fn matrix_of(c: u32, weigh: bool) -> array<real, 9> {
    var t: array<real, 9>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let x = counts_as(cfc[k], c, weigh);
        t[0] = t[0] + x.s.x * x.s.x / x.a;
        t[1] = t[1] + x.s.x * x.s.y / x.a;
        t[2] = t[2] + x.s.x * x.s.z / x.a;
        t[4] = t[4] + x.s.y * x.s.y / x.a;
        t[5] = t[5] + x.s.y * x.s.z / x.a;
        t[8] = t[8] + x.s.z * x.s.z / x.a;
    }
    t[3] = t[1];
    t[6] = t[2];
    t[7] = t[5];
    return t;
}

// The vector of a cell by its sums, which lean on the vector `on` with the weight `rough` of all its faces' together.
fn fitted(sums: Sums, rough: real, on: V, too_thin: real) -> V {
    var t = sums.t;
    let lean = rough * (t[0] + t[4] + t[8]);
    t[0] = t[0] + lean;
    t[4] = t[4] + lean;
    t[8] = t[8] + lean;
    let b = V(sums.b.x + lean * on.x, sums.b.y + lean * on.y, sums.b.z + lean * on.z);
    let sides = sides_of(t, too_thin);
    if (sides.found) { return sides_up(sides, sides_down(sides, b)); }
    return solve3(t, array<real, 3>(b.x, b.y, b.z));
}

// `k_tp_recon` with the inverse of the cell's matrix kept (made once for the mesh by the kernel above): only the right-hand side is summed
// over the faces, and the matrix where the halves of the way are not all as heavy (p.i1 = 1: that counts).
// own, cst, cfc, sf; ia phig, ib the pressure flux, ie the inverse, ig the fit of `k_tp_net` (p.i0 = 1, a poor mesh), ih how the faces
// count; sc [the weight of the fit, TOO_THIN]; oa the vector (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_recon_i(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let n = p.nc;
    var sums = forces_right(c, p.i1 != 0u);
    if (sums.odd) {
        var rough = real(0);
        var on = V(real(0), real(0), real(0));
        if (p.i0 != 0u && ie[6u * n + c] > real(0)) {
            rough = sc[0];
            on = V(ig[c], ig[n + c], ig[2u * n + c]);
        }
        sums.t = matrix_of(c, true);
        let v = fitted(sums, rough, on, sc[1]);
        oa[c] = v.x;
        oa[n + c] = v.y;
        oa[2u * n + c] = v.z;
        return;
    }
    var b0 = sums.b.x;
    var b1 = sums.b.y;
    var b2 = sums.b.z;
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

// What the velocities in the cells gain by the forces on their faces, F = phig - p_flux (TwoPhase::in_the_cells): the
// least-squares inverse of sum S_f F_f / |S_f| = (sum S_f S_f^T / |S_f|) v, with p.i1 = 1 each face by how heavy its half of the way is.
// In the rough cells of a poor mesh (p.i0 = 1) it leans on the fit of `k_tp_net`.
// own, cst, cfc, sf; ia phig, ib the pressure flux, id 1 in the rough cells, ie the fit (3 planes of nc), ih how the faces count; sc [the
// weight of the fit, TOO_THIN]; oa the vector (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_recon(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    var sums = forces_right(c, p.i1 != 0u);
    sums.t = matrix_of(c, p.i1 != 0u);
    var rough = real(0);
    var on = V(real(0), real(0), real(0));
    if (p.i0 != 0u && id[c] > real(0.5)) {
        rough = sc[0];
        on = V(ie[c], ie[p.nc + c], ie[2u * p.nc + c]);
    }
    let v = fitted(sums, rough, on, sc[1]);
    oa[c] = v.x;
    oa[p.nc + c] = v.y;
    oa[2u * p.nc + c] = v.z;
}

// ---- the cells beside walls (vof/inter/walls.rs) ----------------------------------------------------------

// A cell's sums over its faces as a product, T = L L^T, taken apart from the largest pivot on (`Sides`): the order of the
// pivots and the columns of L, column k in l[3k..3k+3]. Not found in a cell that is too thin.
struct Sides { o: array<u32, 3>, l: array<real, 9>, found: bool }

fn sides_of(sums: array<real, 9>, too_thin: real) -> Sides {
    var t = sums;
    var r: Sides;
    r.o = array<u32, 3>(0u, 1u, 2u);
    r.found = false;
    let least = too_thin * (t[0] + t[4] + t[8]);
    for (var k = 0u; k < 3u; k = k + 1u) {
        for (var i = k + 1u; i < 3u; i = i + 1u) {
            if (t[4u * r.o[i]] > t[4u * r.o[k]]) {
                let other = r.o[i];
                r.o[i] = r.o[k];
                r.o[k] = other;
            }
        }
        let q = r.o[k];
        if (!(t[4u * q] > least)) { return r; }
        let root = sqrt(t[4u * q]);
        for (var i = k; i < 3u; i = i + 1u) { r.l[3u * k + r.o[i]] = t[3u * r.o[i] + q] / root; }
        for (var i = k + 1u; i < 3u; i = i + 1u) {
            for (var j = k + 1u; j < 3u; j = j + 1u) {
                let a = r.o[i];
                let b = r.o[j];
                t[3u * a + b] = t[3u * a + b] - r.l[3u * k + a] * r.l[3u * k + b];
            }
        }
    }
    r.found = true;
    return r;
}

// L^-1 b, L^-T x and L^T v
fn sides_down(sides: Sides, right: V) -> V {
    var r = sides;
    var b = array<real, 3>(right.x, right.y, right.z);
    var x: array<real, 3>;
    for (var k = 0u; k < 3u; k = k + 1u) {
        x[k] = b[r.o[k]] / r.l[3u * k + r.o[k]];
        for (var i = k + 1u; i < 3u; i = i + 1u) { b[r.o[i]] = b[r.o[i]] - r.l[3u * k + r.o[i]] * x[k]; }
    }
    return V(x[0], x[1], x[2]);
}

fn sides_up(sides: Sides, given: V) -> V {
    var r = sides;
    var x = array<real, 3>(given.x, given.y, given.z);
    var v: array<real, 3>;
    for (var n = 3u; n > 0u; n = n - 1u) {
        let k = n - 1u;
        var left = x[k];
        for (var i = n; i < 3u; i = i + 1u) { left = left - r.l[3u * k + r.o[i]] * v[r.o[i]]; }
        v[r.o[k]] = left / r.l[3u * k + r.o[k]];
    }
    return V(v[0], v[1], v[2]);
}

fn sides_onto(sides: Sides, given: V) -> V {
    var r = sides;
    var v = array<real, 3>(given.x, given.y, given.z);
    var x: array<real, 3>;
    for (var k = 0u; k < 3u; k = k + 1u) {
        for (var i = k; i < 3u; i = i + 1u) { x[k] = x[k] + r.l[3u * k + r.o[i]] * v[r.o[i]]; }
    }
    return V(x[0], x[1], x[2]);
}

// Whether the flux through a face is given, and not found with the pressure (ic the conditions of p_rgh).
fn flux_given(f: u32) -> bool {
    if (f < p.ni) { return false; }
    let kind = bc_kind(f);
    return kind != K_FIXED && kind != K_EMPTY;
}

// What the vector of cell c, a fit with the matrix that `sides` is made of and with nothing across the faces whose flux is given,
// lacks where it should be `off` more across those faces, and faster across each by what comes over an edge (TwoPhase::held_at_walls);
// if it is `told`, as much of it as the fluxes say. By the faces' normals and not their areas, which 32-bit numbers cannot square in
// small cells.
// cst, cfc, fpat, sf; ic the conditions of p_rgh, il for every face of the boundary what `k_tp_over` gives, then what `k_tp_say` gives.
fn held_at_walls(sides: Sides, off: V, c: u32, one_wall: real, told: bool) -> V {
    let way = sides_onto(sides, off);
    var a: array<real, 9>;
    var seen: array<real, 3>;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let f = cfc[k];
        if (!flux_given(f)) { continue; }
        let s = sf_at(f);
        let nv = sides_down(sides, scalev(s, real(1) / sqrt(dotv(s, s))));
        let long = dotv(nv, nv);
        var goes = dotv(nv, way) + il[f - p.ni];
        if (told) { goes = goes * il[(p.nf - p.ni) + (f - p.ni)]; }
        let x = goes / long;
        a[0] = a[0] + nv.x * nv.x / long;
        a[1] = a[1] + nv.x * nv.y / long;
        a[2] = a[2] + nv.x * nv.z / long;
        a[4] = a[4] + nv.y * nv.y / long;
        a[5] = a[5] + nv.y * nv.z / long;
        a[8] = a[8] + nv.z * nv.z / long;
        seen[0] = seen[0] + nv.x * x;
        seen[1] = seen[1] + nv.y * x;
        seen[2] = seen[2] + nv.z * x;
    }
    a[3] = a[1];
    a[6] = a[2];
    a[7] = a[5];
    a[0] = a[0] + one_wall;
    a[4] = a[4] + one_wall;
    a[8] = a[8] + one_wall;
    return scalev(sides_up(sides, solve3(a, seen)), real(1) + one_wall);
}

// The cell that boundary face i does the work of its walls for: the first of the cell's faces whose flux is given does it.  own, cst,
// cfc, fpat; ic the conditions of p_rgh.
fn first_given(i: u32) -> bool {
    let c = own[p.ni + i];
    var first = p.nf;
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        if (flux_given(cfc[k])) { first = min(first, cfc[k]); }
    }
    return first == p.ni + i;
}

// The least-squares fit of the fluxes ia of cell c, its sums and its right-hand side (inter::face_sums).  own, cst, cfc, sf; ih.
fn flux_sums(c: u32) -> Sums {
    var r: Sums;
    r.t = matrix_of(c, true);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let x = counts_as(cfc[k], c, true);
        let by = ia[cfc[k]] / x.a;
        r.b = V(r.b.x + by * x.s.x, r.b.y + by * x.s.y, r.b.z + by * x.s.z);
    }
    return r;
}

// What the cells beside a wall, a plane of symmetry or an inlet gain from its hold on them (TwoPhase::led_by_the_fluxes): with
// it a cell goes across such faces as fast as the fluxes through its faces say. One thread per boundary face (p.n = nb).
// own, cst, cfc, fpat, sf; ia the flux, ic the conditions of p_rgh, ib, id, ie HbyA, ig 1 in the rough cells (p.i0 = 1, a poor
// mesh), ih how the faces count, il what comes over the edges (`held_at_walls`); sc [ONE_WALL, TOO_THIN, the weight of the rough cells' fit]; oa what the
// velocities gain (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_walls(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || !first_given(i)) { return; }
    let c = own[p.ni + i];
    var sums = flux_sums(c);
    var sides = sides_of(sums.t, sc[1]);
    // a cell too thin for the fit goes as the forces have it
    if (!sides.found) { return; }
    let through = sides_up(sides, sides_down(sides, sums.b));
    if (p.i0 != 0u && ig[c] > real(0.5)) {
        // its velocity leans on another fit, and so does what it lacks
        let lean = sc[2] * (sums.t[0] + sums.t[4] + sums.t[8]);
        sums.t[0] = sums.t[0] + lean;
        sums.t[4] = sums.t[4] + lean;
        sums.t[8] = sums.t[8] + lean;
        sides = sides_of(sums.t, sc[1]);
        if (!sides.found) { return; }
    }
    let n = p.nc;
    let off = V(through.x - (ib[c] + oa[c]), through.y - (id[c] + oa[n + c]), through.z - (ie[c] + oa[2u * n + c]));
    let more = held_at_walls(sides, off, c, sc[0], false);
    oa[c] = oa[c] + more.x;
    oa[n + c] = oa[n + c] + more.y;
    oa[2u * n + c] = oa[2u * n + c] + more.z;
}

// The fluxes that tell the first corrector of a step how hard the walls push: those of the last step as they go on, with the
// speed that the walls have now.  ia the old flux, ib the one before it, ic HbyA's flux, il tc; oa the flux.
@compute @workgroup_size(256)
fn k_tp_ahead(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    if (f >= p.ni) {
        oa[f] = ic[f];
    } else if (il[5] > real(0.5)) {
        oa[f] = ia[f] + real(2) * il[4] * (ia[f] - ib[f]);
    } else {
        oa[f] = ia[f];
    }
}

// How much the fluxes say about how fast the cell beside a face of the boundary goes across it, where the flux is given
// (TwoPhase::say_of_the_fluxes). One thread per boundary face (p.n = nb).
// own, cst, cfc, fpat, sf, dlt; ia the viscosity, ib the first component's diagonal, id friction's part of it, ic the conditions of
// p_rgh, ie the flags of the velocities' conditions (`k_tp_ffb`); sc [LENGTHWISE]; oa what they say, behind what comes over the edges.
@compute @workgroup_size(256)
fn k_tp_say(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n) { return; }
    let f = p.ni + i;
    oa[p.n + i] = real(1);
    if (!flux_given(f)) { return; }
    let c = own[f];
    let does = friction_beside(f);
    let along = ib[c] - id[c] + does.along;
    oa[p.n + i] = sc[0] * along / (sc[0] * along + does.sides);
}

// What friction does to the velocity of the cell beside the face f of the boundary along the normal of that face: through the faces that
// lie along the normal, and through those across it (TwoPhase::friction_beside).
// own, cst, cfc, sf, dlt; ia the viscosity, ie the flags of the velocities' conditions (`k_tp_ffb`).
struct Rubs { along: real, sides: real }

fn friction_beside(f: u32) -> Rubs {
    let s = sf_at(f);
    let n = scalev(s, real(1) / sqrt(dotv(s, s)));
    // (a slip wall holds what goes across it only)
    var main = 0u;
    if (abs(n.y) >= abs(n.x)) { main = 1u; }
    if (abs(n.z) >= max(abs(n.x), abs(n.y))) { main = 2u; }
    let c = own[f];
    var r = Rubs(real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let h = cfc[k];
        if (h >= p.ni && ie[main * (p.nf - p.ni) + (h - p.ni)] < real(0.5)) { continue; }
        let a = sf_at(h);
        let area = dotv(a, a);
        let friction = ia[h] * area / diffusion_ds(dl_at(h), a);
        let x = dotv(n, a);
        let straight = x * x / area;
        r.along = r.along + straight * friction;
        r.sides = r.sides + (real(1) - straight) * friction;
    }
    return r;
}

// ---- what comes over a sharp edge ----

// `lst` is the table of the faces of walls behind sharp edges (TwoPhase::behind_sharp_edges): each as its place on the boundary, then
// where the faces begin that let fluid in over its edges (one more than there are of the first), then those faces. One thread for each of the first (p.n).

// What there is in all to make the cell beside such a face go like what comes into it and what is beside it, what it takes to change its
// velocity in one step, and behind these how much comes in through each of the other faces (TwoPhase::behind_edges).
// own, cst, cfc, sf, dlt, vol, lst; ia the viscosity, ib the mass flux, ic the density, ie the flags of the velocities' conditions
// (`k_tp_ffb`), il tc; sc [LENGTHWISE]; oa.
@compute @workgroup_size(256)
fn k_tp_edges(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let f = p.ni + lst[j];
    let c = own[f];
    let does = friction_beside(f);
    var brought = real(0);
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) { brought = brought + comes_in(cfc[k], c); }
    oa[j] = sc[0] * (does.along + brought) + does.sides;
    oa[p.n + j] = sc[0] * ic[c] * vol[c] / il[0];
    for (var k = lst[p.n + j]; k < lst[p.n + j + 1u]; k = k + 1u) { oa[2u * p.n + k] = sc[0] * comes_in(lst[2u * p.n + 1u + k], c); }
}

// How much comes into the cell c through its face f.  own; ib the flux.
fn comes_in(f: u32, c: u32) -> real {
    if (own[f] == c) { return max(-ib[f], real(0)); }
    return max(ib[f], real(0));
}

// How fast what comes over the edges goes across each of those faces (m/s), behind what `k_tp_edges` gives.
// own, nbr, sf, lst; ic, id, ie the velocity; oa.
@compute @workgroup_size(256)
fn k_tp_comes(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let c = own[p.ni + lst[j]];
    let s = sf_at(p.ni + lst[j]);
    let n = scalev(s, real(1) / sqrt(dotv(s, s)));
    let behind = 2u * p.n + lst[2u * p.n];
    for (var k = lst[p.n + j]; k < lst[p.n + j + 1u]; k = k + 1u) {
        let f = lst[2u * p.n + 1u + k];
        var a = own[f];
        if (a == c) { a = nbr[f]; }
        oa[behind + k] = ic[a] * n.x + id[a] * n.y + ie[a] * n.z;
    }
}

// How much faster than its fluxes say the cell beside each of those faces goes across it (m/s), with what comes over the edge
// (TwoPhase::over_the_edges).
// own, cst, cfc, sf, lst; ia the flux, ib that of the last step, ic what `k_tp_edges` and `k_tp_comes` give, ih how the faces count; sc
// [TOO_THIN]; oa for every face of the boundary.
@compute @workgroup_size(256)
fn k_tp_over(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let j = gid(g, nw);
    if (j >= p.n) { return; }
    let b = lst[j];
    let c = own[p.ni + b];
    let s = sf_at(p.ni + b);
    let n = scalev(s, real(1) / sqrt(dotv(s, s)));
    oa[b] = real(0);
    let sums = flux_sums(c);
    let sides = sides_of(sums.t, sc[0]);
    if (!sides.found) { return; }
    let there = dotv(sides_up(sides, sides_down(sides, sums.b)), n);
    var last = V(real(0), real(0), real(0));
    for (var k = cst[c]; k < cst[c + 1u]; k = k + 1u) {
        let x = counts_as(cfc[k], c, true);
        let by = ib[cfc[k]] / x.a;
        last = V(last.x + by * x.s.x, last.y + by * x.s.y, last.z + by * x.s.z);
    }
    let was = dotv(sides_up(sides, sides_down(sides, last)), n);
    let fast = 2u * p.n + lst[2u * p.n];
    var comes = real(0);
    var brings = real(0);
    for (var k = lst[p.n + j]; k < lst[p.n + j + 1u]; k = k + 1u) {
        comes = comes + ic[2u * p.n + k];
        brings = brings + ic[2u * p.n + k] * min(ic[fast + k] - there, real(0));
    }
    if (comes > real(0)) {
        let far = -brings / comes;
        if (far > real(0)) { oa[b] = -comes * far * far / (ic[j] * far + ic[p.n + j] * abs(there - was)); }
    }
}

// The push of the walls, for what the cells gain by the forces along the lines between the centres (TwoPhase::with_the_walls_push).
// One thread per boundary face (p.n = nb).
// own, cst, cfc, fpat, sf, dlt; ia the flux that says how fast a cell goes across the walls, ic the conditions of p_rgh, ib,
// id, ie HbyA, ih how the faces count, il what comes over the edges and what the fluxes say (`held_at_walls`); sc [ONE_WALL, TOO_THIN]; oa the gain of
// `k_tp_net` (3 planes of nc).
@compute @workgroup_size(256)
fn k_tp_push(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || !first_given(i)) { return; }
    let c = own[p.ni + i];
    let sides = sides_of(line_sums(c, true), sc[1]);
    let sums = flux_sums(c);
    let fluxes = sides_of(sums.t, sc[1]);
    if (!sides.found || !fluxes.found) { return; }
    let through = sides_up(fluxes, sides_down(fluxes, sums.b));
    let n = p.nc;
    let off = V(through.x - ib[c] - oa[c], through.y - id[c] - oa[n + c], through.z - ie[c] - oa[2u * n + c]);
    let more = held_at_walls(sides, off, c, sc[0], true);
    oa[c] = oa[c] + more.x;
    oa[n + c] = oa[n + c] + more.y;
    oa[2u * n + c] = oa[2u * n + c] + more.z;
}

// The velocity from HbyA and what it gains: u = HbyA + gain.  ia HbyA, ic the gain (3 planes of nc), p.i0 the component;
// oa u.
@compute @workgroup_size(256)
fn k_tp_ucorr(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    oa[c] = ia[c] + ic[p.i0 * p.nc + c];
}

// ---- the friction inside a thick fluid (vof/inter/friction.rs) ---------------------------------------------

// How much of what friction does beside an inner face is its owner's: by how the two cells stand against a force where friction is strong, and by how near
// they are elsewhere (TwoPhase::goes_on, friction::strong). One thread per inner face.
// wt; ia how much of the velocity there comes from the old level, and ib from the one before, with the owners' shares by how they stand in oa; oa the new shares.
@compute @workgroup_size(256)
fn k_tp_strong(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    var strong = clamp(real(1) - ia[f] - ib[f], real(0), real(1));
    for (var i = 0u; i < 4u; i = i + 1u) { strong = strong * strong; }
    let near = way_weight(wt[f]);
    oa[f] = near + strong * (oa[f] - near);
}

// How much of a face's flux goes on from what it is, and what it has of the old levels' (TwoPhase::off_the_mean). One thread per face.
// ia the old flux, ib the one before; oa how much of the velocity there comes from the old level, ob from the one before, and out of them the two.
@compute @workgroup_size(256)
fn k_tp_goeson(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    let old = oa[f];
    let before = ob[f];
    oa[f] = real(1) - old - before;
    ob[f] = old * ia[f] + before * ib[f];
}

// What friction and convection do by themselves to a component of the cells' velocities (TwoPhase::off_the_mean). One thread per cell.
// ia its HbyA, ib what it is, ic and ie how much of it comes from the old level and from the one before, id and ig what it was there; oa the
// gains (3 planes of nc, p.i0 is the component's).
@compute @workgroup_size(256)
fn k_tp_byitself(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let c = gid(g, nw);
    if (c >= p.n) { return; }
    let u = ib[c];
    oa[p.i0 * p.nc + c] = ia[c] - u + ic[c] * (u - id[c]) + ie[c] * (u - ig[c]);
}

// The flux of HbyA in a thick fluid: every flux between two cells, and through a face whose pressure is given, goes on from what it was, with what
// friction and convection do to the cells beside it (TwoPhase::off_the_mean).  One thread per face.
// own, nbr, fpat, sf; ia those gains (3 planes of nc), ib phig, ic the conditions of p_rgh, id the flux, ie the owners' shares, ig how much of
// the flux goes on and ih what it has of the old levels' (`k_tp_goeson`); oa how much more that is than the flux of HbyA was, ob the flux of HbyA.
@compute @workgroup_size(256)
fn k_tp_offmean(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let f = gid(g, nw);
    if (f >= p.n) { return; }
    oa[f] = real(0);
    if (f >= p.ni && bc_kind(f) != K_FIXED) { return; }
    let s = sf_at(f);
    let n = p.nc;
    let po = own[f];
    var gain = dotv(V(ia[po], ia[n + po], ia[2u * n + po]), s);
    if (f < p.ni) {
        let q = nbr[f];
        gain = tp_lin(ie[f], gain, dotv(V(ia[q], ia[n + q], ia[2u * n + q]), s));
    }
    let flux = ib[f] + (ig[f] * id[f] + ih[f] + gain);
    oa[f] = flux - ob[f];
    ob[f] = flux;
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
        if (bc_kind(f) == K_FIXED) { oa[f] = ia[po] * s.x + ib[po] * s.y + id[po] * s.z - ie[f]; }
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
