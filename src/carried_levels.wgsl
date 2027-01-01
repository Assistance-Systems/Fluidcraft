// SPDX-License-Identifier: AGPL-3.0-or-later
// What the fluid carries on two levels: the same as src/refine/carried.rs. gpu/carried.rs puts lbm.wgsl and carried.wgsl before
// this. There `P`, `flags`, `src` and `now` are those of the parent, whose cells are twice as large as those of the box in it.

// the cells of the box, and how far its ghosts are from the start of the parent's step to its end
struct Box { n: u32, t: f32, unused1: u32, unused2: u32 }

@group(0) @binding(50) var<uniform> B: Box;
// of each ghost: its cell, and the cell of the parent that it is in, with a bit for each axis (from 29 on) along which it is on
// the far side of the middle of that
@group(0) @binding(51) var<storage, read> ghosts: array<vec2<u32>>;
// what each ghost has of each thing at the start of the parent's step, and at its end
@group(0) @binding(52) var<storage, read_write> rim: array<vec2<real>>;
@group(0) @binding(53) var<storage, read_write> of_box: array<real>;
@group(0) @binding(54) var<storage, read_write> of_parent: array<real>;
// a cell of the parent under the box (with a bit that does not matter here), and its eight children
@group(0) @binding(55) var<storage, read> under: array<array<u32, 9>>;
@group(0) @binding(56) var<storage, read> box_flags: array<u32>;

fn has_in_box(cell: u32, s: u32) -> u32 {
    if (SOA) { return s * B.n + cell; }
    return cell * THINGS + s;
}

fn limited(before: real, on: real) -> real {
    if (before * on <= 0.0) { return 0.0; }
    let most: real = 2.0 * min(abs(before), abs(on));
    return clamp(0.5 * (before + on), -most, most);
}

// the cells before and after another along an axis, and whether they tell anything (`next_to`)
struct Near { before: u32, following: u32, first: bool, last: bool }

fn next_to(cell: u32, axis: u32) -> Near {
    var step = array<u32, 3>(1u, 3u, 9u);
    let i = DIR[13u + step[axis]];
    let p = place(cell);
    let before = resolve(p, i, -1).x;
    let following = resolve(p, i, 1).x;
    return Near(before, following, tells(before), tells(following));
}

// how much of the thing s there is in a cell of the parent, `off` its middle: `Solver::beside`
fn beside(cell: u32, off: vec3<real>, s: u32) -> real {
    let own = now[has(cell, s)];
    var v = own;
    var least = own;
    var most = own;
    for (var a = 0u; a < 3u; a++) {
        let near = next_to(cell, a);
        let before = now[has(near.before, s)];
        let following = now[has(near.following, s)];
        if (near.first) {
            least = min(least, before);
            most = max(most, before);
        }
        if (near.last) {
            least = min(least, following);
            most = max(most, following);
        }
        if (near.first && near.last) { v += off[a] * limited(own - before, following - own); }
    }
    return clamp(v, least, most);
}

fn quarter(sides: u32) -> vec3<real> {
    return vec3<real>(select(vec3<f32>(-0.25), vec3<f32>(0.25), vec3<bool>((sides & 1u) != 0u, (sides & 2u) != 0u, (sides & 4u) != 0u)));
}

// what the ghosts have after the parent's present state: at the start of its step
@compute @workgroup_size(64)
fn look_first(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&ghosts)) { return; }
    let g = ghosts[k].y;
    for (var s = 0u; s < THINGS; s++) { rim[k * THINGS + s].x = beside(g & 0x1fffffffu, quarter(g >> 29u), s); }
}

// and at its end
@compute @workgroup_size(64)
fn look_last(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&ghosts)) { return; }
    let g = ghosts[k].y;
    for (var s = 0u; s < THINGS; s++) { rim[k * THINGS + s].y = beside(g & 0x1fffffffu, quarter(g >> 29u), s); }
}

// the ghosts at a time between
@compute @workgroup_size(64)
fn fill(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&ghosts)) { return; }
    for (var s = 0u; s < THINGS; s++) {
        let r = rim[k * THINGS + s];
        of_box[has_in_box(ghosts[k].x, s)] = r.x + real(B.t) * (r.y - r.x);
    }
}

// the parent's cells under the box have the mean of their children
@compute @workgroup_size(64)
fn sum_up(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&under)) { return; }
    let cell = under[k][0] & 0x7fffffffu;
    if (flags[cell] != FLUID) { return; }
    var first = NONE;
    var cells: real = 0.0;
    for (var i = 1u; i < 9u; i++) {
        let child = under[k][i];
        if (solid(box_flags[child])) { continue; }
        if (first == NONE) { first = child; }
        cells += 1.0;
    }
    if (first == NONE) { return; }
    for (var s = 0u; s < THINGS; s++) {
        let one = of_box[has_in_box(first, s)];
        var more: real = 0.0;
        for (var i = 1u; i < 9u; i++) {
            let child = under[k][i];
            if (!solid(box_flags[child])) { more += of_box[has_in_box(child, s)] - one; }
        }
        of_parent[has(cell, s)] = one + more / cells;
    }
}

// light fluid in the parent's cells beside the box got the push of its own inertia by what the parent's step gave the cells under the
// box, and those have what their children say now: the push for the difference, `Solver::push_beside_box`. First how much it is
@compute @workgroup_size(64)
fn weigh_beside(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k + 1u >= arrayLength(&places)) { return; }
    let cell = places[k].x;
    let p = place(cell);
    var slope = vec3<real>(0.0);
    for (var i = 1u; i < Q; i++) {
        let there = resolve(p, i, 1).x;
        if (flags[there] != FLUID) { continue; }
        var more = -surplus(there);
        for (var d = 0u; d < Q; d++) { more += dst[at(there, d)]; }
        slope += WT[i] * more * direction(i);
    }
    let quick: real = 1.0 / max(1.0 - lifted(cell).w, real(LIGHTEST));
    let b = -(quick - 1.0) * slope;
    stirs[swung_at(cell)] = b.xy;
    stirs[swung_at(cell) + 1u] = vec2<real>(b.z, 0.0);
}

// and they get it
@compute @workgroup_size(64)
fn push_beside(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k + 1u >= arrayLength(&places)) { return; }
    let cell = places[k].x;
    let b = vec3<real>(stirs[swung_at(cell)], stirs[swung_at(cell) + 1u].x);
    hasten(cell, b, speed(cell));
}

// what each of the parent's cells beside the box is to have more, for what went over the edge in the box's own steps in place of
// what the parent had worked out for its step: that in `own` from now on, and what is left of it in `owed`
@compute @workgroup_size(64)
fn reckon(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k + 1u >= arrayLength(&places)) { return; }
    let cell = places[k].x;
    var rho: real = 1.0;
    for (var i = 0u; i < Q; i++) { rho += src[at(cell, i)]; }
    for (var s = 0u; s < THINGS; s++) {
        let t = tolls[k * THINGS + s];
        let more = (0.125 * t.own - t.theirs) / rho + t.owed;
        let there = now[has(cell, s)];
        var least = there;
        var most = there;
        for (var a = 0u; a < 3u; a++) {
            let near = next_to(cell, a);
            let before = now[has(near.before, s)];
            let following = now[has(near.following, s)];
            if (near.first) {
                least = min(least, before);
                most = max(most, before);
            }
            if (near.last) {
                least = min(least, following);
                most = max(most, following);
            }
        }
        let gets = clamp(there + more, least, most) - there;
        tolls[k * THINGS + s].own = gets;
        tolls[k * THINGS + s].owed = more - gets;
    }
}

// and they get it
@compute @workgroup_size(64)
fn settle(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k + 1u >= arrayLength(&places)) { return; }
    for (var s = 0u; s < THINGS; s++) { of_parent[has(places[k].x, s)] += tolls[k * THINGS + s].own; }
}
