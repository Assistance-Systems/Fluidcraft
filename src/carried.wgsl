// SPDX-License-Identifier: AGPL-3.0-or-later
// What the fluid carries along: the same as src/solver/carry.rs and `Solver::carry` in src/solver/carried.rs, in passes after
// each step. `src` holds the populations that streamed in it, and `dst` the ones it leaves.
//
// gpu/carried.rs puts lbm.wgsl before this, and: THINGS, how many things there are; SOURCES, how many sources let them out, whose
// numbers come before those of the walls' mouths; NU, the viscosity; TRACE, how much of the range of a thing is a trace of it.

const GHOST: u32 = 5u;

// how fast a thing spreads in a fluid at rest, one over its Schmidt number, how much of it lifts nothing, the acceleration that one
// more of it gives, and the least and the most of it that there can be
struct Thing { still: real, eddies: real, level: real, x: real, y: real, z: real, least: real, most: real }
// a cell and its place in a list of what counts for it: from `first`, `count` of them
struct Spot { cell: u32, thing: u32, first: u32, count: u32 }
// what a cell has of a source or a mouth: which, and how much
struct Part { source: u32, much: f32 }
// `Hold`, with what the law of the wall found there: its place in `felt`, and the cell and the distance that it takes the flow at
struct Hold { law: u32, at: u32, y: f32, links: f32, far: f32, area: f32, value: f32, resists: f32 }
// `Drawn`
struct Drawn { cell: u32, row: u32, dir: u32, x: f32, y: f32, z: f32 }
// a link over the edge of a box: the cell it ends in, the direction of what comes along it, and how much of that counts
struct Way { cell: u32, dir: u32, part: f32 }
// what one of the parent's cells beside a box had of a thing before its step, how much more than that came over the edge by the
// parent's own reckoning and by the box's, and what the cell is still to have
struct Toll { had: real, theirs: real, own: real, owed: real }

@group(0) @binding(30) var<storage, read> things: array<Thing>;
// how much there is of each thing in each cell, before the step and after it
@group(0) @binding(31) var<storage, read> now: array<real>;
@group(0) @binding(32) var<storage, read_write> next: array<real>;
// the viscosity of the eddies in each cell, and the square of the speed there
@group(0) @binding(33) var<storage, read_write> stirs: array<vec2<real>>;
@group(0) @binding(34) var<storage, read> spots: array<Spot>;
@group(0) @binding(35) var<storage, read> parts: array<Part>;
// of each source and mouth: how much fluid it lets out, and of each thing how much that has, whether it says so, and how much
// it gives besides
@group(0) @binding(36) var<storage, read> lets: array<f32>;
// how much of the step each source is on for
@group(0) @binding(37) var<storage, read> on_for: array<f32>;
@group(0) @binding(38) var<storage, read> holds: array<Hold>;
// what the law of the wall works on (`Now` in wall_law.wgsl)
@group(0) @binding(39) var<storage, read> felt: array<f32>;
// what the fluid has that comes in through each pressure cell
@group(0) @binding(40) var<storage, read> outside: array<real>;
@group(0) @binding(41) var<storage, read> drawn: array<Drawn>;
@group(0) @binding(42) var<storage, read_write> pulls: array<f32>;
@group(0) @binding(43) var<storage, read> ways: array<Way>;
// the cell of the parent that each place is, and its first link
@group(0) @binding(44) var<storage, read> places: array<vec2<u32>>;
@group(0) @binding(45) var<storage, read_write> tolls: array<Toll>;

fn has(cell: u32, s: u32) -> u32 {
    if (SOA) { return s * P.n + cell; }
    return cell * THINGS + s;
}

fn place(cell: u32) -> vec3<i32> {
    let r = cell / P.nx;
    return vec3<i32>(i32(cell % P.nx), i32(r % P.ny), i32(r / P.ny));
}

fn solid(kind: u32) -> bool {
    return kind == WALL || kind == BODY;
}

// whether a cell tells how much there is round it
fn tells(cell: u32) -> bool {
    let kind = flags[cell];
    return !solid(kind) && kind != VEL;
}

fn direction(i: u32) -> vec3<real> {
    return vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i]));
}

// the density of a cell after the step
fn after(cell: u32) -> real {
    var drho: real = 0.0;
    for (var i = 0u; i < Q; i++) { drho += dst[at(cell, i)]; }
    return 1.0 + drho;
}

// the velocity that its populations hold then
fn leaves(cell: u32) -> vec3<real> {
    var drho: real = 0.0;
    var j = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        let f = dst[at(cell, i)];
        drho += f;
        j += direction(i) * f;
    }
    if ((P.misc & 2u) == 0u) { j = j / (1.0 + drho); }
    return j;
}

// before the step: the mouths that draw take out what goes with the pressure before them (`Solver::draw`)
@compute @workgroup_size(64)
fn draw(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = gid.x;
    if (k >= arrayLength(&drawn)) { return; }
    let d = drawn[k];
    if (d.row == NONE) { return; }
    var drho: real = 0.0;
    for (var i = 0u; i < Q; i++) { drho += src[at(d.cell, i)]; }
    let density = f32(1.0 + drho);
    let o = (d.row * Q + d.dir) * 3u;
    pulls[o] = d.x * density * density;
    pulls[o + 1u] = d.y * density * density;
    pulls[o + 2u] = d.z * density * density;
}

// the viscosity that the eddies have in each cell, and the square of the speed: `stirred`
@compute @workgroup_size(256)
fn stir(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    var eddy: real = 0.0;
    var fast: real = 0.0;
    if (tells(idx)) {
        var drho: real = 0.0;
        var j = vec3<real>(0.0);
        var straight = vec3<real>(0.0);
        var askew = vec3<real>(0.0);
        for (var i = 0u; i < Q; i++) {
            let f = src[at(idx, i)];
            let e = direction(i);
            drho += f;
            j += e * f;
            straight += e * e * f;
            askew += e.xxy * e.yzz * f;
        }
        let rho = 1.0 + drho;
        var re: real = 1.0;
        var u = j;
        if ((P.misc & 2u) == 0u) {
            re = rho;
            u = j / rho;
        }
        fast = dot(u, u);
        var tau0 = P.tau0;
        if ((P.misc & 4u) != 0u) { tau0 = tau0 + 3.0 * real(nu_extra[idx]); }
        if ((P.misc & 1u) != 0u && tau0 < 1.0) {
            let s = straight - re * u * u;
            let bent = s - vec3<real>((s.x + s.y + s.z) / 3.0);
            let o = askew - re * u.xxy * u.yzz;
            let left = sqrt(dot(bent, bent) + 2.0 * dot(o, o));
            let k = 18.0 * 1.4142135623730951 * P.cs2 / rho;
            let room = 1.0 - tau0;
            let most: real = max(room * room - k * left, 0.0);
            eddy = k * left / (6.0 * (room + sqrt(most)));
        }
    }
    stirs[idx] = vec2<real>(eddy, fast);
}

// how much more the fluid has that goes to the next cell than the cell itself: `curve`, `held`, `ahead` and `by_wall` in carry.rs
fn curve(before: real, on: real, beyond: real, way: real) -> real {
    let bends = 0.5 * ((1.0 + 0.5 * way) * (on - before) + (1.0 - 0.5 * way) * (beyond - on));
    return 0.5 * (1.0 - way) * on - (1.0 - way * way) / 6.0 * bends;
}

fn held(adds: real, on: real, most: real) -> real {
    let furthest = min(abs(on), most);
    if (on > 0.0) { return clamp(adds, 0.0, furthest); }
    return clamp(adds, -furthest, 0.0);
}

fn ahead(before: real, on: real, beyond: real, way: real) -> real {
    if ((before > 0.0) != (on > 0.0)) { return 0.0; }
    return held(curve(before, on, beyond, way), on, 2.0 * abs(before));
}

fn by_wall(before: real, on: real, beyond: real, way: real, up: real, s: u32) -> real {
    let room = select(things[s].most - up, up - things[s].least, on > 0.0);
    return held(curve(before, on, beyond, way), on, 2.0 * max(room, 0.0));
}

// what comes in a step into a cell along a link: how much fluid, what that has of each thing, and how much spreads besides
struct Comes { fluid: real, has: array<real, THINGS>, spreads: array<real, THINGS> }

// that of the link `i` into the cell `idx` at `p`: `along` in carry.rs
fn along(idx: u32, p: vec3<i32>, i: u32) -> Comes {
    var c: Comes;
    c.fluid = 0.0;
    let there = resolve(p, i, -1);
    let nb = there.x;
    let kind = flags[nb];
    if (solid(kind)) { return c; }
    let w = WT[i];
    if (kind == VEL) {
        let comes: real = max(push(bnd[idx], i), 0.0);
        c.fluid = comes;
        for (var s = 0u; s < THINGS; s++) { c.has[s] = now[has(nb, s)]; }
        return c;
    }
    let turned = mirror(i, there.y);
    let comes = src[at(nb, turned)] - src[at(idx, opp(i))];
    let far_along: real = min(abs(comes) / (6.0 * w), 1.0);
    let here = comes > 0.0;
    // (each a cell, and the axes that a mirror turns on the way there)
    let beyond = resolve(place(nb), turned, -1);
    let other = resolve(p, i, 1);
    // the cell further up the stream, and the one further on
    let far = select(other.x, beyond.x, here);
    let after_it = select(beyond.x, other.x, here);
    let at_edge = select(other.y, beyond.y, here) != 0u || solid(flags[far]);
    let rim = kind == GHOST;
    let knows = tells(far);
    let sees = tells(after_it) && !rim;
    let mine = stirs[idx];
    let theirs = stirs[nb];
    let eddy = 0.5 * (mine.x + theirs.x);
    let too_much = 0.25 * max(0.5 * (mine.y + theirs.y) - far_along * far_along, 0.0);
    c.fluid = comes;
    for (var s = 0u; s < THINGS; s++) {
        let v = now[has(idx, s)];
        let t = now[has(nb, s)];
        let up = select(v, t, here);
        let on = select(t - v, v - t, here);
        var brings = up;
        if (rim && here) {
            brings = up + 0.5 * (1.0 - far_along) * on;
        } else if (knows || at_edge) {
            var before = on;
            if (knows) { before = up - now[has(far, s)]; }
            var further = 2.0 * on - before;
            if (sees) { further = now[has(after_it, s)] - (up + on); }
            if (at_edge) { brings = up + by_wall(before, on, further, far_along, up, s); } else { brings = up + ahead(before, on, further, far_along); }
        }
        c.has[s] = brings;
        let spreads: real = max(things[s].still + things[s].eddies * eddy - too_much, 0.0);
        c.spreads[s] = 6.0 * w * spreads * (t - v);
    }
    return c;
}

// one step of what the fluid carries, from `now` into `next`
@compute @workgroup_size(256)
fn carry(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    if (flags[idx] != FLUID) { return; }
    let p = place(idx);
    var gets: array<real, THINGS>;
    for (var i = 1u; i < Q; i++) {
        let c = along(idx, p, i);
        for (var s = 0u; s < THINGS; s++) { gets[s] += c.fluid * (c.has[s] - now[has(idx, s)]) + c.spreads[s]; }
    }
    let rho = after(idx);
    for (var s = 0u; s < THINGS; s++) {
        let left = now[has(idx, s)] + gets[s] / rho;
        // (less than a trace of it is none: carry.rs)
        let trace = real(TRACE) * min(things[s].most - things[s].least, 1.0);
        next[has(idx, s)] = select(left, 0.0, abs(left) < trace);
    }
}

// what a source or a mouth is on for in this step
fn share(source: u32) -> f32 {
    if (source < SOURCES) { return on_for[source]; }
    return f32(ramp_now());
}

fn number(gid: vec3<u32>) -> u32 {
    return gid.y * 65535u * 64u + gid.x;
}

// before that: the sources let out their fluid, which goes along with the fluid there
@compute @workgroup_size(64)
fn let_out(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&spots)) { return; }
    let spot = spots[k];
    var much = 0.0;
    for (var i = spot.first; i < spot.first + spot.count; i++) {
        let source = parts[i].source;
        if (source < SOURCES) { much += on_for[source] * lets[source * (1u + 3u * THINGS)] * parts[i].much; }
    }
    if (much == 0.0) { return; }
    let u = leaves(spot.cell);
    for (var i = 0u; i < Q; i++) { dst[at(spot.cell, i)] += real(much) * WT[i] * (1.0 + 3.0 * dot(direction(i), u)); }
}

// and after it: what they give the cells, and what the fluid has that comes out of the mouths
@compute @workgroup_size(64)
fn give_out(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&spots)) { return; }
    let spot = spots[k];
    let rho = after(spot.cell);
    for (var s = 0u; s < THINGS; s++) {
        let there = now[has(spot.cell, s)];
        var gets: real = 0.0;
        for (var i = spot.first; i < spot.first + spot.count; i++) {
            let o = parts[i].source * (1u + 3u * THINGS);
            let of_it = o + 1u + 3u * s;
            var more = real(lets[of_it + 2u]);
            if (lets[of_it + 1u] > 0.0 && lets[o] > 0.0) { more += real(lets[o]) * (real(lets[of_it]) - there); }
            gets += real(share(parts[i].source) * parts[i].much) * more;
        }
        if (gets != 0.0) { next[has(spot.cell, s)] += gets / rho; }
    }
}

// C+ at the distance yp from a wall (`across_the_layer`)
fn across_the_layer(yp: f32, pr: f32) -> f32 {
    if (yp <= 0.0) { return 0.0; }
    let root = 3.85 * pow(pr, 1.0 / 3.0) - 1.3;
    let beta = root * root + 2.12 * log(pr);
    let far = pr * yp;
    let gamma = clamp(0.01 * far * far * far * far / (1.0 + 5.0 * pr * pr * far), 1e-30, 1e30);
    return far * exp(-gamma) + (2.12 * log(1.0 + yp) + beta) * exp(-1.0 / gamma);
}

// what goes through the walls beside a cell, by what the cell has after the step: `through`
@compute @workgroup_size(64)
fn hold(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&spots)) { return; }
    let spot = spots[k];
    if (spot.count == 0u) { return; }
    let thing = things[spot.thing];
    let still = f32(thing.still);
    let rho = after(spot.cell);
    let spreads = still + f32(stirs[spot.cell].x) * f32(thing.eddies);
    var all: real = 1.0;
    var gives = next[has(spot.cell, spot.thing)];
    for (var i = spot.first; i < spot.first + spot.count; i++) {
        let h = holds[i];
        var by = 0.0;
        if (spreads > 0.0) { by = h.links / (h.far / spreads + h.resists); }
        var more: real = 0.0;
        if (h.law != NONE && still > 0.0) {
            let friction = felt[h.law + FRICTION];
            let counts = felt[h.law + SHARE];
            if (counts > 0.0) {
                let layer = across_the_layer(h.y * friction / NU, NU / still) / friction;
                by = (1.0 - counts) * by;
                more = real(counts * h.area / (layer + h.resists)) * (real(h.value) - now[has(h.at, spot.thing)]);
            }
        }
        all += real(by) / rho;
        gives += (real(by) * real(h.value) + more) / rho;
    }
    next[has(spot.cell, spot.thing)] = gives / all;
}

// what goes out through a pressure side is as it is inside, and what comes in there as it is outside
@compute @workgroup_size(64)
fn open(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= P.n_pres) { return; }
    let ob = pres[2u * k];
    let inner = pres[2u * k + 1u];
    let way = place(ob) - place(inner);
    let u = shown(inner, leaves(inner));
    let out = dot(vec3<real>(real(way.x), real(way.y), real(way.z)), u);
    for (var s = 0u; s < THINGS; s++) {
        var v = outside[k * THINGS + s];
        if (out > 0.0) { v = next[has(inner, s)]; }
        next[has(ob, s)] = v;
    }
}

// what the fluid carries lifts it (`lift`)
@compute @workgroup_size(256)
fn lift(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    if (flags[idx] != FLUID) { return; }
    var b = vec3<real>(0.0);
    for (var s = 0u; s < THINGS; s++) {
        let t = things[s];
        b += vec3<real>(t.x, t.y, t.z) * (next[has(idx, s)] - t.level);
    }
    if (b.x == 0.0 && b.y == 0.0 && b.z == 0.0) { return; }
    let rho = after(idx);
    for (var i = 1u; i < Q; i++) { dst[at(idx, i)] += 3.0 * WT[i] * rho * dot(direction(i), b); }
}

// what comes along the links of the place k: the sum over them, less what the cell of the parent had
fn comes_over(k: u32) -> array<real, THINGS> {
    var sum: array<real, THINGS>;
    for (var l = places[k].y; l < places[k + 1u].y; l++) {
        let way = ways[l];
        let c = along(way.cell, place(way.cell), way.dir);
        let part = real(way.part);
        for (var s = 0u; s < THINGS; s++) { sum[s] += part * (c.fluid * (c.has[s] - tolls[k * THINGS + s].had) + c.spreads[s]); }
    }
    return sum;
}

// over the edge of the box in this level, by this level's own reckoning
@compute @workgroup_size(64)
fn toll_theirs(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k + 1u >= arrayLength(&places)) { return; }
    for (var s = 0u; s < THINGS; s++) { tolls[k * THINGS + s].had = now[has(places[k].x, s)]; }
    let sum = comes_over(k);
    for (var s = 0u; s < THINGS; s++) {
        tolls[k * THINGS + s].theirs = sum[s];
        tolls[k * THINGS + s].own = 0.0;
    }
}

// and over the edge of the box that this level is, in one of its two steps
@compute @workgroup_size(64)
fn toll_own(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k + 1u >= arrayLength(&places)) { return; }
    let sum = comes_over(k);
    for (var s = 0u; s < THINGS; s++) { tolls[k * THINGS + s].own += sum[s]; }
}

// copy how much there is of each thing in a few cells, so only those are read back
@group(0) @binding(46) var<storage, read> asked: array<u32>;
@group(0) @binding(47) var<storage, read_write> told: array<f32>;

@compute @workgroup_size(64)
fn tell(@builtin(global_invocation_id) gid: vec3<u32>) {
    let k = number(gid);
    if (k >= arrayLength(&asked) || (k + 1u) * THINGS > arrayLength(&told)) { return; }
    for (var s = 0u; s < THINGS; s++) { told[k * THINGS + s] = f32(now[has(asked[k], s)]); }
}
