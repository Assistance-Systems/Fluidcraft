// The gusts of a wind at a face it comes in through, before each step: the same sum as src/solver/gusts.rs, one
// invocation for each cell beside the face. Then the velocities that the links of these cells have in lbm.wgsl.

struct Face { waves: u32, cells: u32, axis: u32, groups_x: u32 }
struct Wave {
    a: vec3<f32>, start: u32,
    b: vec3<f32>, ahead: u32,
    across: vec2<u32>, flux_cos: f32, flux_sin: f32,
}
struct Cell { at: vec2<u32>, first: u32, links: u32 }
struct Link { mx: f32, my: f32, mz: f32, row: u32, dir: u32, comes_from: u32, mirrored: u32 }

@group(0) @binding(0) var<uniform> F: Face;
@group(0) @binding(1) var<storage, read> waves: array<Wave>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> links: array<Link>;
@group(0) @binding(4) var<storage, read_write> uv: array<f32>;
// the step being taken, and the flow the waves add through the face in it (the bits of a float)
@group(0) @binding(5) var<storage, read_write> now: array<u32>;
// the gust before each cell
@group(0) @binding(6) var<storage, read_write> gust: array<vec4<f32>>;
// how strong each wave is in each layer of cells, and how fast that grows with the height
@group(0) @binding(7) var<storage, read> layers: array<vec2<f32>>;

// the cosine and the sine of an angle in 2^-32 of a turn (`circle` in gusts.rs)
fn circle(turns: u32) -> vec2<f32> {
    let quarter = (turns + 0x20000000u) >> 30u;
    let y = f32(bitcast<i32>(turns - (quarter << 30u))) * 1.4629181e-9;
    let y2 = y * y;
    let s = y * (1.0 + y2 * (-0.16666667 + y2 * (0.008333333 + y2 * -0.0001984127)));
    let c = 1.0 + y2 * (-0.5 + y2 * (0.041666667 + y2 * (-0.0013888889 + y2 * 0.0000248016)));
    switch (quarter & 3u) {
        case 0u: { return vec2<f32>(c, s); }
        case 1u: { return vec2<f32>(-s, c); }
        case 2u: { return vec2<f32>(-c, -s); }
        default: { return vec2<f32>(s, -c); }
    }
}

@compute @workgroup_size(1)
fn next() {
    let step = now[0] + 1u;
    var flux = 0.0;
    for (var i = 0u; i < F.waves; i++) {
        let c = circle(waves[i].start - waves[i].ahead * step);
        flux += waves[i].flux_cos * c.x + waves[i].flux_sin * c.y;
    }
    now[0] = step;
    now[1] = bitcast<u32>(flux);
}

@compute @workgroup_size(64)
fn add_up(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = (wg.y * F.groups_x + wg.x) * 64u + li;
    if (k >= F.cells) { return; }
    let cell = cells[k];
    var u = vec3<f32>(0.0);
    for (var i = 0u; i < F.waves; i++) {
        let w = waves[i];
        let c = circle(w.start - w.ahead * now[0] + w.across.x * cell.at.x + w.across.y * cell.at.y);
        let strong = layers[cell.at.y * F.waves + i];
        u += w.a * (strong.x * c.x) + w.b * (strong.y * c.y);
    }
    // (compared, not `u[F.axis] -=`: the compiler of DirectX 12 takes no component of a vector by a number read from a buffer)
    u -= select(vec3<f32>(0.0), vec3<f32>(bitcast<f32>(now[1])), vec3<u32>(0u, 1u, 2u) == vec3<u32>(F.axis));
    gust[k] = vec4<f32>(u, 0.0);
}

@compute @workgroup_size(64)
fn blow(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = (wg.y * F.groups_x + wg.x) * 64u + li;
    if (k >= F.cells) { return; }
    let cell = cells[k];
    for (var i = cell.first; i < cell.first + cell.links; i++) {
        let l = links[i];
        let there = gust[l.comes_from].xyz;
        let turned = vec3<bool>((l.mirrored & 1u) != 0u, (l.mirrored & 2u) != 0u, (l.mirrored & 4u) != 0u);
        let u = 0.5 * (gust[k].xyz + select(there, -there, turned));
        let o = (l.row * Q + l.dir) * 3u;
        uv[o] = l.mx + u.x;
        uv[o + 1u] = l.my + u.y;
        uv[o + 2u] = l.mz + u.z;
    }
}
