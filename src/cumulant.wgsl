// SPDX-License-Identifier: AGPL-3.0-or-later
// What the cumulant collision (D3Q27) leaves in a cell, for the kernels that write one: `from_cumulants` in src/solver.rs.
// The header that gpu.rs generates (`real`) comes before it. Single precision needs the deviations that lbm.wgsl tells of.

fn chim_inv(k0: real, k1: real, k2: real, u: real) -> vec3<real> {
    let m = 0.5 * (k0 * (u * u - u) + k1 * (2.0 * u - 1.0) + k2);
    let p = 0.5 * (k0 * (u * u + u) + k1 * (2.0 * u + 1.0) + k2);
    return vec3<real>(m, k0 * (1.0 - u * u) - 2.0 * u * k1 - k2, p);
}

// The populations less the weights, by velocity (a + 3 b + 9 c for (a−1, b−1, c−1)), of a cell of density 1 + `drho` that
// is left with the velocity `v`. Of its second central moments `e` has xx, yy and zz, less those that the weights have about
// `v`, and `c` has xy, xz and yz.
fn from_cumulants(k: ptr<function, array<real, 27>>, drho: real, v: vec3<real>, e: vec3<real>, c: vec3<real>) {
    let rho = 1.0 + drho;
    let ax = 1.0 / 3.0 + v.x * v.x;
    let ay = 1.0 / 3.0 + v.y * v.y;
    let az = 1.0 / 3.0 + v.z * v.z;
    // post-collision deviations: every cumulant of order >= 3 is zero, so by default the full
    // moment is zero and the deviation is minus the weights' moment
    let tx = vec3<real>(1.0, -v.x, ax);
    let ty = vec3<real>(1.0, -v.y, ay);
    let tz = vec3<real>(1.0, -v.z, az);
    for (var o = 0u; o < 27u; o++) {
        (*k)[o] = -tx[o % 3u] * ty[(o / 3u) % 3u] * tz[o / 9u];
    }
    let ir = 1.0 / rho;
    (*k)[0] = drho;
    (*k)[2] = e.x; (*k)[6] = e.y; (*k)[18] = e.z;
    (*k)[4] = c.x - v.x * v.y;
    (*k)[10] = c.y - v.x * v.z;
    (*k)[12] = c.z - v.y * v.z;
    // fourth order
    (*k)[8] = (ax * e.y + ay * e.x + e.x * e.y + 2.0 * c.x * c.x - drho * ax * ay) * ir;
    (*k)[20] = (ax * e.z + az * e.x + e.x * e.z + 2.0 * c.y * c.y - drho * ax * az) * ir;
    (*k)[24] = (ay * e.z + az * e.y + e.y * e.z + 2.0 * c.z * c.z - drho * ay * az) * ir;
    (*k)[14] = (ax * (c.z - v.y * v.z) + e.x * c.z + 2.0 * c.x * c.y - drho * ax * v.y * v.z) * ir;
    (*k)[16] = (ay * (c.y - v.x * v.z) + e.y * c.y + 2.0 * c.x * c.z - drho * ay * v.x * v.z) * ir;
    (*k)[22] = (az * (c.x - v.x * v.y) + e.z * c.x + 2.0 * c.y * c.z - drho * az * v.x * v.y) * ir;
    // sixth order: (P + 2 S + 8 R) / rho^2 with P = c200 c020 c002, minus ax ay az
    let pdev = ax * ay * e.z + ax * az * e.y + ay * az * e.x + ax * e.y * e.z + ay * e.x * e.z + az * e.x * e.y + e.x * e.y * e.z
        - ax * ay * az * (2.0 * drho + drho * drho);
    let sv = (ax + e.x) * c.z * c.z + (ay + e.y) * c.y * c.y + (az + e.z) * c.x * c.x;
    (*k)[26] = (pdev + 2.0 * sv + 8.0 * c.x * c.y * c.z) * ir * ir;

    for (var o = 0u; o < 27u; o += 3u) {
        let r = chim_inv((*k)[o], (*k)[o + 1u], (*k)[o + 2u], v.x);
        (*k)[o] = r.x; (*k)[o + 1u] = r.y; (*k)[o + 2u] = r.z;
    }
    for (var a = 0u; a < 3u; a++) {
        for (var z = 0u; z < 3u; z++) {
            let o = a + 9u * z;
            let r = chim_inv((*k)[o], (*k)[o + 3u], (*k)[o + 6u], v.y);
            (*k)[o] = r.x; (*k)[o + 3u] = r.y; (*k)[o + 6u] = r.z;
        }
    }
    for (var o = 0u; o < 9u; o++) {
        let r = chim_inv((*k)[o], (*k)[o + 9u], (*k)[o + 18u], v.z);
        (*k)[o] = r.x; (*k)[o + 9u] = r.y; (*k)[o + 18u] = r.z;
    }
}
