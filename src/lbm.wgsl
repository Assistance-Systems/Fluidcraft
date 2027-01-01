// FluidCraft GPU kernel: the same algorithm as src/solver.rs, one invocation per cell.
// `real` is f32 or f64 (the run's precision), set by gpu.rs; geometry tables, forces,
// residual sums and picked populations stay f32.
// D3Q19 with TRT or regularised LES, or D3Q27 with the cumulant collision;
// shifted populations (f - w), fused pull-streaming + collision,
// interpolated bounce-back (Bouzidi), velocity bounce-back faces, momentum-exchange forces.
// Where something acts on the fluid, `accelerate`, `leaving` and `shown` are those of zones.wgsl.

const FLUID: u32 = 0u;
const WALL: u32 = 1u;
const BODY: u32 = 2u;
const VEL: u32 = 3u;
const PRES: u32 = 4u;
const NONE: u32 = 0xffffffffu;
const MAGIC: real = 0.1875;

struct Params {
    nx: u32, ny: u32, nz: u32, n: u32,
    groups_x: u32,
    sym: u32,       // bit 2a+side: symmetry face
    periodic: u32,  // bit a: periodic axis
    misc: u32,      // bit 0: LES, bit 1: incompressible, bit 2: sponge, bit 3: a wall moves,
                    // bit 4: no wall may make or lose fluid, bit 5: the fluid outside the pressure faces is at rest
    n_pres: u32, ramp_steps: u32, p1: u32, p2: u32,
    wp: real, wm: real, tau0: real, cs2: real,
    // how much of its way the mean of the strain goes in a step; 0: Smagorinsky's model, which has none
    follows: real,
    // the point moments are taken about, in cells
    mx: real, my: real, mz: real,
}

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> src: array<real>;
@group(0) @binding(2) var<storage, read_write> dst: array<real>;
@group(0) @binding(3) var<storage, read> flags: array<u32>;
@group(0) @binding(4) var<storage, read> bnd: array<u32>;
@group(0) @binding(5) var<storage, read> qs: array<f32>;
@group(0) @binding(6) var<storage, read> uv: array<f32>;
// what the eddies of a cell have beside the flow: the extra viscosity of the damping layer, and after that of all cells the six
// parts of the mean of their strain, one part of all cells after the other. Either is left out where a run has none, but the
// first not where there is the second
@group(0) @binding(7) var<storage, read_write> eddies: array<f32>;
@group(0) @binding(8) var<storage, read_write> facc: array<f32>;
@group(0) @binding(9) var<storage, read> pres: array<u32>;
// time step counter, advanced by `tick` during the start-up ramp only
@group(0) @binding(10) var<storage, read_write> clock: array<u32>;
// `gather`: cells to copy out, and their populations (cell-major, Q per cell)
@group(0) @binding(11) var<storage, read> cells: array<u32>;
@group(0) @binding(12) var<storage, read_write> picked: array<f32>;
// `residual`: per workgroup sums of (Δρ², Δux², Δuy², Δuz², fluid cells) between the last two steps
@group(0) @binding(13) var<storage, read_write> racc: array<f32>;

var<workgroup> rsum: array<vec4<f32>, 256>;
var<workgroup> rcnt: array<f32, 256>;

// |S| = √(2 S:S) of the mean of the strain in a cell: `Steady::size` in src/solver/eddies.rs
fn steady_strain(idx: u32) -> real {
    if (P.follows == 0.0) { return 0.0; }
    let at = P.n + idx;
    let d = vec3<real>(real(eddies[at]), real(eddies[at + P.n]), real(eddies[at + 2u * P.n]));
    let o = vec3<real>(real(eddies[at + 3u * P.n]), real(eddies[at + 4u * P.n]), real(eddies[at + 5u * P.n]));
    return sqrt(2.0 * dot(d, d) + 4.0 * dot(o, o));
}

// τ with what the eddies add, in a cell of the density `rho` that a stress of the size `large` comes into, the parts (xx, yy, zz)
// in `d` and (xy, xz, yz) in `o`, where the fluid itself has `tau0`. The mean of the strain goes on: src/solver/eddies.rs
fn relaxes(idx: u32, tau0: real, rho: real, large: real, d: vec3<real>, o: vec3<real>) -> real {
    let more = 18.0 * 1.4142135623730951 * P.cs2 * large / rho;
    if (P.follows == 0.0) { return 0.5 * (tau0 + sqrt(tau0 * tau0 + more)); }
    let b = tau0 - 3.0 * P.cs2 * steady_strain(idx);
    let tau = max(tau0, 0.5 * (b + sqrt(b * b + more)));
    let strain = 1.5 / (rho * tau);
    for (var a = 0u; a < 3u; a++) {
        let at = P.n * (1u + a) + idx;
        let mean = vec2<real>(real(eddies[at]), real(eddies[at + 3u * P.n]));
        let on = P.follows * (strain * vec2<real>(d[a], o[a]) - mean);
        eddies[at] += f32(on.x);
        eddies[at + 3u * P.n] += f32(on.y);
    }
    return tau;
}

// Change of density and velocity over the last step: binding 1 (src) holds the newest
// populations, binding 2 (dst) the step before. Collision conserves ρ and j, so the moments of
// post-collision populations are the macroscopic fields of their step.
@compute @workgroup_size(256)
fn residual(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let gi = wg.y * P.groups_x + wg.x;
    let idx = gi * 256u + li;
    var d = vec4<real>(0.0);
    var c = 0.0;
    if (idx < P.n) {
        if (flags[idx] == FLUID) {
            var ra: real = 0.0;
            var rb: real = 0.0;
            var ja = vec3<real>(0.0);
            var jb = vec3<real>(0.0);
            for (var i = 0u; i < Q; i++) {
                let a = src[at(idx, i)];
                let b = dst[at(idx, i)];
                let e = vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i]));
                ra += a;
                rb += b;
                ja += e * a;
                jb += e * b;
            }
            var ua = ja;
            var ub = jb;
            if ((P.misc & 2u) == 0u) {
                ua = ja / (1.0 + ra);
                ub = jb / (1.0 + rb);
            }
            let dd = vec4<real>(ra - rb, shown(idx, ua) - shown(idx, ub));
            d = dd * dd;
            c = 1.0;
        }
    }
    rsum[li] = vec4<f32>(d);
    rcnt[li] = c;
    workgroupBarrier();
    var s = 128u;
    loop {
        if (s == 0u) { break; }
        if (li < s) {
            rsum[li] = rsum[li] + rsum[li + s];
            rcnt[li] = rcnt[li] + rcnt[li + s];
        }
        workgroupBarrier();
        s = s >> 1u;
    }
    if (li == 0u) {
        let o = gi * 8u;
        racc[o] = rsum[0].x;
        racc[o + 1u] = rsum[0].y;
        racc[o + 2u] = rsum[0].z;
        racc[o + 3u] = rsum[0].w;
        racc[o + 4u] = rcnt[0];
    }
}

// lattice tables (CX, CY, CZ, WT, DIR), Q and CUMULANT are generated by gpu.rs

var<workgroup> red: array<vec3<f32>, 256>;
var<workgroup> redt: array<vec3<f32>, 256>;

// storage index of population i of a cell: structure of arrays (SOA, coalesced on GPUs) or
// array of structures (the CPU layout); SOA is generated by gpu.rs
fn at(cell: u32, i: u32) -> u32 {
    if (SOA) { return i * P.n + cell; }
    return cell * Q + i;
}

// boundary-velocity ramp factor for the step being taken (same formula as Solver::ramp_at)
fn ramp_now() -> real {
    if (P.ramp_steps == 0u) { return 1.0; }
    let t = min(f32(clock[0] + 1u) / f32(P.ramp_steps), 1.0);
    let s = sin(1.5707964 * t);
    return real(s * s);
}

@compute @workgroup_size(1)
fn tick() {
    clock[0] = clock[0] + 1u;
}

// copy the populations of a few cells (a picture plane, probes) so only those are read back
@compute @workgroup_size(64)
fn gather(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = gid.y * 65535u * 64u + gid.x;
    if (k >= arrayLength(&cells)) { return; }
    let c = cells[k];
    for (var i = 0u; i < Q; i++) { picked[k * Q + i] = f32(src[at(c, i)]); }
}

fn opp(i: u32) -> u32 {
    if (i == 0u) { return 0u; }
    if ((i & 1u) == 1u) { return i + 1u; }
    return i - 1u;
}

fn mirror(i: u32, mask: u32) -> u32 {
    if (mask == 0u) { return i; }
    var cx = CX[i];
    var cy = CY[i];
    var cz = CZ[i];
    if ((mask & 1u) != 0u) { cx = -cx; }
    if ((mask & 2u) != 0u) { cy = -cy; }
    if ((mask & 4u) != 0u) { cz = -cz; }
    return DIR[u32((cx + 1) + 3 * (cy + 1) + 9 * (cz + 1))];
}

// one axis of the neighbour lookup; returns (coordinate, mirrored?)
fn wrap(v: i32, n: i32, axis: u32) -> vec2<i32> {
    if (v < 0) {
        if ((P.periodic & (1u << axis)) != 0u) { return vec2<i32>(v + n, 0); }
        if ((P.sym & (1u << (2u * axis))) != 0u) { return vec2<i32>(0, 1); }
        return vec2<i32>(0, 0);
    }
    if (v >= n) {
        if ((P.periodic & (1u << axis)) != 0u) { return vec2<i32>(v - n, 0); }
        if ((P.sym & (1u << (2u * axis + 1u))) != 0u) { return vec2<i32>(n - 1, 1); }
        return vec2<i32>(n - 1, 0);
    }
    return vec2<i32>(v, 0);
}

// neighbour of p at p + sgn * c_i: (cell index, mirror mask)
fn resolve(p: vec3<i32>, i: u32, sgn: i32) -> vec2<u32> {
    let wx = wrap(p.x + sgn * CX[i], i32(P.nx), 0u);
    let wy = wrap(p.y + sgn * CY[i], i32(P.ny), 1u);
    let wz = wrap(p.z + sgn * CZ[i], i32(P.nz), 2u);
    let mask = u32(wx.y) | (u32(wy.y) << 1u) | (u32(wz.y) << 2u);
    return vec2<u32>(u32(wx.x + i32(P.nx) * (wy.x + i32(P.ny) * wz.x)), mask);
}

fn collide(g: ptr<function, array<real, Q>>, idx: u32) {
    if (CUMULANT) {
        collide_cumulant(g, idx);
        return;
    }
    var drho: real = 0.0;
    for (var i = 0u; i < Q; i++) { drho += (*g)[i]; }
    let jx = ((*g)[1] - (*g)[2]) + ((*g)[7] - (*g)[8]) + ((*g)[9] - (*g)[10]) + ((*g)[11] - (*g)[12]) + ((*g)[13] - (*g)[14]);
    let jy = ((*g)[3] - (*g)[4]) + ((*g)[7] - (*g)[8]) - ((*g)[9] - (*g)[10]) + ((*g)[15] - (*g)[16]) + ((*g)[17] - (*g)[18]);
    let jz = ((*g)[5] - (*g)[6]) + ((*g)[11] - (*g)[12]) - ((*g)[13] - (*g)[14]) + ((*g)[15] - (*g)[16]) - ((*g)[17] - (*g)[18]);
    let rho = 1.0 + drho;
    var re: real = 1.0;
    var u = vec3<real>(jx, jy, jz);
    if ((P.misc & 2u) == 0u) {
        re = rho;
        u = u / rho;
    }
    let usq = dot(u, u);
    var cu = array<real, 9>(u.x, u.y, u.z, u.x + u.y, u.x - u.y, u.x + u.z, u.x - u.z, u.y + u.z, u.y - u.z);
    var eqp: array<real, 9>;
    var eqm: array<real, 9>;
    for (var p = 0u; p < 9u; p++) {
        let w = WT[2u * p + 1u];
        eqp[p] = w * drho + w * re * (4.5 * cu[p] * cu[p] - 1.5 * usq);
        eqm[p] = w * re * 3.0 * cu[p];
    }
    let eq0 = WT[0] * drho - WT[0] * re * 1.5 * usq;
    var tau0 = P.tau0;
    if ((P.misc & 4u) != 0u) { tau0 = tau0 + 3.0 * real(eddies[idx]); }

    if ((P.misc & 1u) != 0u) {
        // Smagorinsky LES with regularised collision
        var nn: array<real, 9>;
        for (var p = 0u; p < 9u; p++) {
            nn[p] = 2.0 * (0.5 * ((*g)[2u * p + 1u] + (*g)[2u * p + 2u]) - eqp[p]);
        }
        let pxx = nn[0] + nn[3] + nn[4] + nn[5] + nn[6];
        let pyy = nn[1] + nn[3] + nn[4] + nn[7] + nn[8];
        let pzz = nn[2] + nn[5] + nn[6] + nn[7] + nn[8];
        let pxy = nn[3] - nn[4];
        let pxz = nn[5] - nn[6];
        let pyz = nn[7] - nn[8];
        let pn = sqrt(pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz));
        let t3 = (pxx + pyy + pzz) / 3.0;
        let tau = relaxes(idx, tau0, rho, pn, vec3<real>(pxx - t3, pyy - t3, pzz - t3), vec3<real>(pxy, pxz, pyz));
        // deviatoric stress only: the bulk part relaxes in one step (damps pressure waves)
        let k = 1.0 - 1.0 / tau;
        var qp = array<real, 9>(pxx - t3, pyy - t3, pzz - t3,
                               pxx + pyy + 2.0 * pxy - 2.0 * t3, pxx + pyy - 2.0 * pxy - 2.0 * t3,
                               pxx + pzz + 2.0 * pxz - 2.0 * t3, pxx + pzz - 2.0 * pxz - 2.0 * t3,
                               pyy + pzz + 2.0 * pyz - 2.0 * t3, pyy + pzz - 2.0 * pyz - 2.0 * t3);
        dst[at(idx, 0u)] = eq0;
        for (var p = 0u; p < 9u; p++) {
            let ne = k * WT[2u * p + 1u] * 4.5 * qp[p];
            dst[at(idx, 2u * p + 1u)] = eqp[p] + eqm[p] + ne;
            dst[at(idx, 2u * p + 2u)] = eqp[p] - eqm[p] + ne;
        }
        return;
    }

    var wp = P.wp;
    var wm = P.wm;
    if ((P.misc & 4u) != 0u) {
        wp = 1.0 / tau0;
        wm = 1.0 / (MAGIC / (tau0 - 0.5) + 0.5);
    }
    dst[at(idx, 0u)] = (*g)[0] - wp * ((*g)[0] - eq0);
    for (var p = 0u; p < 9u; p++) {
        let i = 2u * p + 1u;
        let k = i + 1u;
        let a = wp * (0.5 * ((*g)[i] + (*g)[k]) - eqp[p]);
        let b = wm * (0.5 * ((*g)[i] - (*g)[k]) - eqm[p]);
        dst[at(idx, i)] = (*g)[i] - a - b;
        dst[at(idx, k)] = (*g)[k] - a + b;
    }
}

// what population i of boundary cell b gains as it bounces back half a cell away from a wall that moves with the
// velocity of that link
fn push(b: u32, i: u32) -> real {
    let o = (b * Q + i) * 3u;
    let cu = (real(CX[i]) * real(uv[o]) + real(CY[i]) * real(uv[o + 1u]) + real(CZ[i]) * real(uv[o + 2u])) * ramp_now();
    return 6.0 * WT[i] * cu;
}

// take the fluid that the walls have made in a cell out of it (solver/kernel.rs)
fn seal(g: ptr<function, array<real, Q>>, made: real) {
    var j = vec3<real>(0.0);
    for (var i = 1u; i < Q; i++) { j += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * (*g)[i]; }
    for (var i = 0u; i < Q; i++) {
        (*g)[i] -= made * WT[i] * (1.0 + 3.0 * (real(CX[i]) * j.x + real(CY[i]) * j.y + real(CZ[i]) * j.z));
    }
}

fn update(idx: u32) -> vec3<real> {
    var g: array<real, Q>;
    g[0] = src[at(idx, 0u)];
    let x = idx % P.nx;
    let r = idx / P.nx;
    let p = vec3<i32>(i32(x), i32(r % P.ny), i32(r / P.ny));
    let b = bnd[idx];
    var force = vec3<real>(0.0);
    var made: real = 0.0;
    for (var i = 1u; i < Q; i++) {
        let rr = resolve(p, i, -1);
        let nb = rr.x;
        if (b == NONE) {
            g[i] = src[at(nb, mirror(i, rr.y))];
            continue;
        }
        let fl = flags[nb];
        if (fl == VEL) {
            // velocity bounce-back: a wall moving with the prescribed velocity
            g[i] = src[at(idx, opp(i))] + push(b, i);
        } else if (fl == WALL || fl == BODY) {
            // interpolated bounce-back (surface_m in solver/kernel.rs and surface.wgsl repeat the expression)
            let d = opp(i);
            let q = real(qs[b * Q + d]);
            let gd = src[at(idx, d)];
            var v: real;
            if (q < 0.5) {
                let r2 = resolve(p, i, 1);
                let f2 = flags[r2.x];
                if (f2 == WALL || f2 == BODY || f2 == VEL) {
                    v = gd;
                } else {
                    v = 2.0 * q * gd + (1.0 - 2.0 * q) * src[at(r2.x, mirror(d, r2.y))];
                }
            } else {
                let a = 0.5 / q;
                v = a * gd + (1.0 - a) * src[at(idx, i)];
            }
            made += v - gd;
            if ((P.misc & 8u) != 0u) {
                // the wall takes the fluid with it (solver/walls.rs)
                if (q < 0.5) { v += push(b, i); } else { v += push(b, i) * 0.5 / q; }
            }
            g[i] = v;
            if (fl == BODY) {
                // momentum exchange without the constant 2 w_d term of the shifted populations:
                // it sums to zero over a closed body and would only cost float precision here
                let m = gd + v;
                force += vec3<real>(real(CX[d]), real(CY[d]), real(CZ[d])) * m;
            }
        } else {
            g[i] = src[at(nb, mirror(i, rr.y))];
        }
    }
    if ((P.misc & 16u) != 0u && made != 0.0) { seal(&g, made); }
    collide(&g, idx);
    if (!CUMULANT) { accelerate(&g, idx); }
    return force;
}

@compute @workgroup_size(256)
fn step_main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let gi = wg.y * P.groups_x + wg.x;
    let idx = gi * 256u + li;
    var f = vec3<real>(0.0);
    var t = vec3<real>(0.0);
    if (idx < P.n) {
        if (flags[idx] == FLUID) {
            f = update(idx);
            if (bnd[idx] != NONE) {
                // moment about the reference point; a link's force lies along its direction,
                // so the cell centre is as good a lever as the wall point
                let x = idx % P.nx;
                let r = idx / P.nx;
                let arm = vec3<real>(real(x) - P.mx, real(r % P.ny) - P.my, real(r / P.ny) - P.mz);
                t = cross(arm, f);
            }
        }
    }
    red[li] = vec3<f32>(f);
    redt[li] = vec3<f32>(t);
    workgroupBarrier();
    var s = 128u;
    loop {
        if (s == 0u) { break; }
        if (li < s) {
            red[li] = red[li] + red[li + s];
            redt[li] = redt[li] + redt[li + s];
        }
        workgroupBarrier();
        s = s >> 1u;
    }
    if (li == 0u) {
        // Kahan-compensated accumulation over time steps (FACC = 16 floats per group): force
        // sums in [o, o+3), compensation in [o+4, o+7); moment sums in [o+8, o+11),
        // compensation in [o+12, o+15)
        let o = gi * 16u;
        for (var a = 0u; a < 3u; a++) {
            let y = red[0][a] - facc[o + 4u + a];
            let t1 = facc[o + a] + y;
            facc[o + 4u + a] = (t1 - facc[o + a]) - y;
            facc[o + a] = t1;
            let yt = redt[0][a] - facc[o + 12u + a];
            let t2 = facc[o + 8u + a] + yt;
            facc[o + 12u + a] = (t2 - facc[o + 8u + a]) - yt;
            facc[o + 8u + a] = t2;
        }
    }
}

fn geq(i: u32, drho: real, re: real, u: vec3<real>, usq: real) -> real {
    let cu = real(CX[i]) * u.x + real(CY[i]) * u.y + real(CZ[i]) * u.z;
    return WT[i] * drho + WT[i] * re * (3.0 * cu + 4.5 * cu * cu - 1.5 * usq);
}

// where a cell is, in cells
fn place(cell: u32) -> vec3<i32> {
    let r = cell / P.nx;
    return vec3<i32>(i32(cell % P.nx), i32(r % P.ny), i32(r / P.ny));
}

// the velocity of a cell, as mirrors show it
fn velocity(cell: u32, mask: u32) -> vec3<real> {
    var drho: real = 0.0;
    var u = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        let f = dst[at(cell, i)];
        drho += f;
        u += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * f;
    }
    if ((P.misc & 2u) == 0u) { u = u / (1.0 + drho); }
    if ((mask & 1u) != 0u) { u.x = -u.x; }
    if ((mask & 2u) != 0u) { u.y = -u.y; }
    if ((mask & 4u) != 0u) { u.z = -u.z; }
    return u;
}

// The fluid at a pressure face with fluid at rest outside, where it has the velocity `u` and `way` is the way out: its equilibrium along
// the link i (x) and along the link the other way (y). It leaves with the velocity it has, and comes straight in, with the pressure that is
// left when it has got its speed.
fn equilibrium(i: u32, u: vec3<real>, way: vec3<real>) -> vec2<real> {
    var v = u;
    var less: real = 0.0;
    var re: real = 1.0;
    if (dot(way, u) <= 0.0) {
        v = across(u, way);
        less = -1.5 * dot(v, v);
        if ((P.misc & 2u) == 0u) { re = 1.0 + less; }
    }
    let vsq = dot(v, v);
    return vec2<real>(geq(i, less, re, v, vsq), geq(opp(i), less, re, v, vsq));
}

// the part of a velocity that goes across the face
fn across(u: vec3<real>, way: vec3<real>) -> vec3<real> {
    return way * (dot(way, u) / dot(way, way));
}

// what the cell ob outside such a face holds: still_cell in solver/kernel.rs
fn still(ob: u32, inner: u32) {
    let p = place(ob);
    let to = p - place(inner);
    let way = vec3<real>(real(to.x), real(to.y), real(to.z));
    let fluid = flags[inner] != WALL && flags[inner] != BODY;
    var beside = vec3<real>(0.0);
    if (fluid) { beside = velocity(inner, 0u); }
    var back: array<real, Q>;
    var asked: array<bool, Q>;
    var goes: real = 0.0;
    for (var i = 1u; i < Q; i++) {
        let there = resolve(p, i, 1);
        asked[i] = flags[there.x] == FLUID;
        if (asked[i]) {
            let out = dst[at(there.x, mirror(opp(i), there.y))];
            let u = velocity(there.x, there.y);
            var next = u;
            if (fluid) { next = beside; }
            let between = 0.5 * (u + next);
            // (twice the even part of the equilibrium at the face, as what x and y sum up to)
            let even = equilibrium(i, u, way) + 0.5 * (equilibrium(i, across(next, way), way) - equilibrium(i, across(u, way), way));
            // (the share that does not come back of what is off the equilibrium)
            let e = equilibrium(i, across(between, way), way);
            let lost = max((e.y - e.x) / (WT[i] + e.y), 0.0);
            back[i] = even.x + even.y - out + lost * (out - equilibrium(i, between, way).y);
            goes += out - back[i];
        }
    }
    // (the fluid at the face, with the velocity across it that all this takes through)
    var u = vec3<real>(0.0);
    var less: real = 0.0;
    if (fluid) {
        u = beside;
        if (dot(way, u) <= 0.0) {
            u = across(u, way);
            less = -1.5 * dot(u, u);
        }
    }
    var re: real = 1.0;
    if ((P.misc & 2u) == 0u) { re = 1.0 + less; }
    u += way * ((goes - dot(way, u)) / dot(way, way));
    let usq = dot(u, u);
    var own: array<real, Q>;
    for (var i = 0u; i < Q; i++) { own[i] = geq(i, less, re, u, usq); }
    for (var i = 1u; i < Q; i++) {
        if (asked[i]) {
            let more = back[i] - own[i];
            own[i] = back[i];
            own[opp(i)] += more;
            own[0] -= 2.0 * more;
        }
    }
    for (var i = 0u; i < Q; i++) { dst[at(ob, i)] = own[i]; }
}

// pressure faces: ρ = 1, velocity and stress extrapolated (regularised) from the interior, or with fluid at rest outside link by link
@compute @workgroup_size(64)
fn pressure(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = gid.x;
    if (k >= P.n_pres) { return; }
    let ob = pres[2u * k];
    let inner = pres[2u * k + 1u];
    if ((P.misc & 32u) != 0u) {
        still(ob, inner);
        return;
    }
    let fi = flags[inner];
    if (fi == WALL || fi == BODY) {
        for (var i = 0u; i < Q; i++) { dst[at(ob, i)] = 0.0; }
        return;
    }
    var gi: array<real, Q>;
    var drho: real = 0.0;
    var j = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        gi[i] = dst[at(inner, i)];
        drho += gi[i];
        j += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * gi[i];
    }
    let rho = 1.0 + drho;
    var ren: real = 1.0;
    var un = j;
    if ((P.misc & 2u) == 0u) {
        ren = rho;
        un = j / rho;
    }
    let usq = dot(un, un);
    var pxx: real = 0.0; var pyy: real = 0.0; var pzz: real = 0.0; var pxy: real = 0.0; var pxz: real = 0.0; var pyz: real = 0.0;
    for (var i = 1u; i < Q; i++) {
        let ne = gi[i] - geq(i, drho, ren, un, usq);
        let cx = real(CX[i]); let cy = real(CY[i]); let cz = real(CZ[i]);
        pxx += cx * cx * ne; pyy += cy * cy * ne; pzz += cz * cz * ne;
        pxy += cx * cy * ne; pxz += cx * cz * ne; pyz += cy * cz * ne;
    }
    let tr = (pxx + pyy + pzz) / 3.0;
    for (var i = 0u; i < Q; i++) {
        let cx = real(CX[i]); let cy = real(CY[i]); let cz = real(CZ[i]);
        let qp = cx * cx * pxx + cy * cy * pyy + cz * cz * pzz + 2.0 * (cx * cy * pxy + cx * cz * pxz + cy * cz * pyz) - tr;
        dst[at(ob, i)] = geq(i, 0.0, 1.0, un, usq) + WT[i] * 4.5 * qp;
    }
}

// ---- cumulant collision (D3Q27), see collide_cumulant in solver.rs
//
// Single precision needs care: the populations are stored shifted (g = f - w), and the
// central moments of the weights about u are known in closed form, t_a(u) per axis with
// t0 = 1, t1 = -u, t2 = 1/3 + u^2 (the D3Q27 weights factorise per axis). Everything below works
// with deviations d = central moments of g = K - t, so no step subtracts two numbers near 1.

fn chim(m: real, z: real, p: real, u: real) -> vec3<real> {
    let s = m + p;
    let d = p - m;
    let k0 = s + z;
    return vec3<real>(k0, d - u * k0, s - 2.0 * u * d + u * u * k0);
}

fn collide_cumulant(g: ptr<function, array<real, Q>>, idx: u32) {
    var k: array<real, 27>;
    var drho: real = 0.0;
    var j = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        let v = (*g)[i];
        k[u32((CX[i] + 1) + 3 * (CY[i] + 1) + 9 * (CZ[i] + 1))] = v;
        drho += v;
        j += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * v;
    }
    let rho = 1.0 + drho;
    let u = j / rho;
    // k[a + 3 b + 9 c]: a, b, c = order in x, y, z
    for (var o = 0u; o < 9u; o++) {
        let r = chim(k[o], k[o + 9u], k[o + 18u], u.z);
        k[o] = r.x; k[o + 9u] = r.y; k[o + 18u] = r.z;
    }
    for (var a = 0u; a < 3u; a++) {
        for (var c = 0u; c < 3u; c++) {
            let o = a + 9u * c;
            let r = chim(k[o], k[o + 3u], k[o + 6u], u.y);
            k[o] = r.x; k[o + 3u] = r.y; k[o + 6u] = r.z;
        }
    }
    for (var o = 0u; o < 27u; o += 3u) {
        let r = chim(k[o], k[o + 1u], k[o + 2u], u.x);
        k[o] = r.x; k[o + 1u] = r.y; k[o + 2u] = r.z;
    }

    // full second-order central moments, as deviations from the weights' moments
    let k110 = u.x * u.y + k[4];
    let k101 = u.x * u.z + k[10];
    let k011 = u.y * u.z + k[12];
    let dxx = u.x * u.x + k[2];
    let dyy = u.y * u.y + k[6];
    let dzz = u.z * u.z + k[18];
    let dtr = k[2] + k[6] + k[18];

    var tau0 = P.tau0;
    if ((P.misc & 4u) != 0u) { tau0 = tau0 + 3.0 * real(eddies[idx]); }
    var w1 = 1.0 / tau0;
    if ((P.misc & 1u) != 0u) {
        let t = (dxx + dyy + dzz) / 3.0;
        let pn = sqrt((dxx - t) * (dxx - t) + (dyy - t) * (dyy - t) + (dzz - t) * (dzz - t)
            + 2.0 * (k110 * k110 + k101 * k101 + k011 * k011));
        w1 = 1.0 / relaxes(idx, tau0, rho, pn, vec3<real>(dxx - t, dyy - t, dzz - t), vec3<real>(k110, k101, k011));
    }
    let mxxmyy = (1.0 - w1) * (dxx - dyy);
    let mxxmzz = (1.0 - w1) * (dxx - dzz);
    // From here on the moments are about the velocity v the fluid leaves with: its own, unless something
    // acts on it. The central moments themselves are the same about either.
    let v = leaving(idx, u);
    let usq = dot(u, u);
    // bulk part relaxes in one step (w2 = 1): trace → rho
    let trdev = drho - usq;
    let ex = (mxxmyy + mxxmzz + usq + trdev) / 3.0 - v.x * v.x;
    let ey = (trdev + usq + mxxmzz - 2.0 * mxxmyy) / 3.0 - v.y * v.y;
    let ez = (trdev + usq + mxxmyy - 2.0 * mxxmzz) / 3.0 - v.z * v.z;
    let c110 = (1.0 - w1) * k110;
    let c101 = (1.0 - w1) * k101;
    let c011 = (1.0 - w1) * k011;

    from_cumulants(&k, drho, v, vec3<real>(ex, ey, ez), vec3<real>(c110, c101, c011));
    for (var i = 0u; i < Q; i++) {
        dst[at(idx, i)] = k[u32((CX[i] + 1) + 3 * (CY[i] + 1) + 9 * (CZ[i] + 1))];
    }
}
