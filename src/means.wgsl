// The flow over time (src/solver/means.rs): one look at it. Each value of a cell goes into its mean, and what two of them are off
// theirs into a sum.
//
// A cell has EACH numbers, one part of all cells after the other: the means of the velocity and of the density over 1, the seven
// sums, and then two for each of the THINGS that the fluid carries. Before this text stand those of lbm.wgsl and of `carries`, which is
// how much a cell has of a thing (src/gpu/means.rs).

@group(0) @binding(50) var<storage, read_write> means: array<f32>;
// how many looks there have been
@group(0) @binding(51) var<storage, read_write> looks: array<u32>;

@compute @workgroup_size(1)
fn count() {
    looks[0] += 1u;
}

// Take `now` into the mean number `k` of cell idx, for the share of this look. What it was off that comes back.
fn into_mean(idx: u32, k: u32, now: real, share: real) -> real {
    let which = k * P.n + idx;
    let off = now - real(means[which]);
    means[which] += f32(share * off);
    return off;
}

fn into_sum(idx: u32, k: u32, product: real) {
    means[k * P.n + idx] += f32(product);
}

@compute @workgroup_size(256)
fn look(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    if (flags[idx] == WALL || flags[idx] == BODY) { return; }
    var more: real = 0.0;
    var u = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        let f = src[at(idx, i)];
        more += f;
        u += f * vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i]));
    }
    if ((P.misc & 2u) == 0u) { u = u / (1.0 + more); }
    u = shown(idx, u);
    let share = real(1.0 / f32(looks[0]));
    let rest: real = 1.0 - share;
    let x = into_mean(idx, 0u, u.x, share);
    let y = into_mean(idx, 1u, u.y, share);
    let z = into_mean(idx, 2u, u.z, share);
    let r = into_mean(idx, 3u, more, share);
    into_sum(idx, 4u, rest * x * x);
    into_sum(idx, 5u, rest * y * y);
    into_sum(idx, 6u, rest * z * z);
    into_sum(idx, 7u, rest * x * y);
    into_sum(idx, 8u, rest * x * z);
    into_sum(idx, 9u, rest * y * z);
    into_sum(idx, 10u, rest * r * r);
    for (var k = 0u; k < THINGS; k++) {
        let off = into_mean(idx, 11u + 2u * k, carries(idx, k), share);
        into_sum(idx, 12u + 2u * k, rest * off * off);
    }
}

// What the cells `asked` for have: all EACH numbers of one after those of the other.
@group(0) @binding(52) var<storage, read> asked: array<u32>;
@group(0) @binding(53) var<storage, read_write> told: array<f32>;

@compute @workgroup_size(64)
fn tell(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = (wg.y * 65535u + wg.x) * 64u + li;
    let each = 11u + 2u * THINGS;
    if (k >= arrayLength(&asked) || (k + 1u) * each > arrayLength(&told)) { return; }
    for (var s = 0u; s < each; s++) { told[k * each + s] = means[s * P.n + asked[k]]; }
}
