// SPDX-License-Identifier: AGPL-3.0-or-later
// Forces per named surface: the gauge momentum exchange gd + v of every fluid -> body wall
// link, the expression of the interpolated bounce-back in lbm.wgsl (and of update and surface_m
// in solver/kernel.rs) without the constant 2 w_d term, Kahan-summed per link over a chunk. What the
// motion of a wall adds is `from_wall` where it changes from step to step (gpu/wall_law.rs puts that
// before this); where it is the same in all of them, gpu.rs adds it to the sums.
// gpu.rs dispatches it right after step_main, on the populations that step read, and prepends
// `alias real = f32;` or `f64`.
@group(0) @binding(0) var<storage, read> src: array<real>;
// per link: storage index of the outgoing population (NONE: skip the link), of the second
// population (NONE: none), and the wall distance q as f32 bits
@group(0) @binding(1) var<storage, read> links: array<u32>;
// per link: sum of gd + v, and its compensation
@group(0) @binding(2) var<storage, read_write> lacc: array<f32>;
const NONE: u32 = 0xffffffffu;

@compute @workgroup_size(64)
fn surface_links(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = gid.y * 65535u * 64u + gid.x;
    if (k >= arrayLength(&lacc) / 2u) { return; }
    let jd = links[3u * k];
    if (jd == NONE) { return; }
    let gd = src[jd];
    let j2 = links[3u * k + 1u];
    let q = real(bitcast<f32>(links[3u * k + 2u]));
    var v = gd;
    if (j2 != NONE) {
        if (q < 0.5) {
            v = 2.0 * q * gd + (1.0 - 2.0 * q) * src[j2];
        } else {
            let a = 0.5 / q;
            v = a * gd + (1.0 - a) * src[j2];
        }
    }
    let y = f32(gd + v) + from_wall(k) - lacc[2u * k + 1u];
    let t = lacc[2u * k] + y;
    lacc[2u * k + 1u] = (t - lacc[2u * k]) - y;
    lacc[2u * k] = t;
}
