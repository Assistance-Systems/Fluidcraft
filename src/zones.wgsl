// SPDX-License-Identifier: AGPL-3.0-or-later
// Volumes in which something acts on the fluid (src/solver/zones.rs), for the kernel in lbm.wgsl and the
// laws of law.wgsl. gpu.rs adds both only to a run that has such volumes; any other gets functions that do
// nothing in place of `accelerate`, `leaving` and `shown`.

// per cell: 0 where nothing acts, else the place of its law in `laws` + 1
@group(0) @binding(14) var<storage, read> zone_of: array<u32>;
@group(0) @binding(15) var<storage, read> laws: array<array<f32, 16>>;
// `zone_sums`: per cell of a zone the cell, the zone's own law there and the cell's share in it; and per
// piece of a surface the flow goes in through the cell, marked, and the piece's area into the zone. Each
// list is filled up to whole workgroups with cells that have no share.
@group(0) @binding(16) var<storage, read> zone_cells: array<vec4<u32>>;
// per workgroup of cells: the force on the fluid and its power, and ∫ u dV with ∫ |u| dV; of pieces: the
// flow into the zone
@group(0) @binding(17) var<storage, read_write> zone_sum: array<vec4<f32>>;

const PIECE: u32 = 0x80000000u;

// the velocity the fluid leaves cell idx with that came in with v
fn leaving(idx: u32, v: vec3<real>) -> vec3<real> {
    let k = zone_of[idx];
    if (k == 0u) { return v; }
    let l = law_of(laws[k - 1u]);
    return law_after(l, law_velocity(l, v, 1.0));
}

// the fluid's velocity in cell idx, whose populations have the velocity v it leaves with
fn shown(idx: u32, v: vec3<real>) -> vec3<real> {
    let k = zone_of[idx];
    if (k == 0u) { return v; }
    return law_velocity(law_of(laws[k - 1u]), v, -1.0);
}

// Accelerate the fluid of cell idx, which came in as g and has collided into dst: the populations gain
// what the equilibrium gains from the velocity before to the one after.
fn accelerate(g: ptr<function, array<real, Q>>, idx: u32) {
    let k = zone_of[idx];
    if (k == 0u) { return; }
    let l = law_of(laws[k - 1u]);
    var drho: real = 0.0;
    var v = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        drho += (*g)[i];
        v += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * (*g)[i];
    }
    var rho: real = 1.0;
    if ((P.misc & 2u) == 0u) {
        rho = 1.0 + drho;
        v = v / rho;
    }
    let u = law_velocity(l, v, 1.0);
    let f = law_force(l, u);
    let uf = dot(u, f);
    for (var i = 0u; i < Q; i++) {
        let c = vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i]));
        let cf = dot(c, f);
        dst[at(idx, i)] += WT[i] * rho * (3.0 * cf + 9.0 * dot(c, u) * cf - 3.0 * uf);
    }
}

var<workgroup> zf: array<vec4<f32>, 256>;
var<workgroup> zu: array<vec4<f32>, 256>;

// What each zone does to the flow, from the newest populations in binding 1 (src).
@compute @workgroup_size(256)
fn zone_sums(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let gi = wg.y * 65535u + wg.x;
    let k = gi * 256u + li;
    var f = vec4<f32>(0.0);
    var m = vec4<f32>(0.0);
    if (k < arrayLength(&zone_cells)) {
        let c = zone_cells[k];
        let idx = c.x & ~PIECE;
        let piece = c.x != idx;
        let share = bitcast<f32>(c.z);
        if (piece || share > 0.0) {
            var drho: real = 0.0;
            var v = vec3<real>(0.0);
            for (var i = 0u; i < Q; i++) {
                let a = src[at(idx, i)];
                drho += a;
                v += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * a;
            }
            var rho: real = 1.0;
            if ((P.misc & 2u) == 0u) {
                rho = 1.0 + drho;
                v = v / rho;
            }
            let u = shown(idx, v);
            if (piece) {
                f.x = max(dot(vec3<f32>(u), bitcast<vec3<f32>>(c.yzw)), 0.0);
            } else {
                let push = rho * law_force(law_of(laws[c.y]), u);
                f = vec4<f32>(vec3<f32>(push), f32(dot(push, u)));
                m = share * vec4<f32>(vec3<f32>(u), f32(sqrt(dot(u, u))));
            }
        }
    }
    zf[li] = f;
    zu[li] = m;
    workgroupBarrier();
    var s = 128u;
    loop {
        if (s == 0u) { break; }
        if (li < s) {
            zf[li] = zf[li] + zf[li + s];
            zu[li] = zu[li] + zu[li + s];
        }
        workgroupBarrier();
        s = s >> 1u;
    }
    if (li == 0u && 2u * gi + 1u < arrayLength(&zone_sum)) {
        zone_sum[2u * gi] = zf[0];
        zone_sum[2u * gi + 1u] = zu[0];
    }
}
