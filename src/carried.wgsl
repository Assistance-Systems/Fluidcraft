// SPDX-License-Identifier: AGPL-3.0-or-later
// What the fluid carries along: the same as src/solver/carry.rs and `Solver::carry` in src/solver/carried.rs, in passes after
// each step. `src` holds the populations that streamed in it, and `dst` the ones it leaves.
//
// gpu/carried.rs puts lbm.wgsl before this, and: THINGS, how many things there are; SOURCES, how many sources let them out, whose
// numbers come before those of the walls' mouths; NU, the viscosity; TRACE, how much of the range of a thing is a trace of it;
// WEIGHED, whether anything makes the fluid lighter or heavier; LIGHTEST and SIEVE, those of carried.rs.

const GHOST: u32 = 5u;

// how fast a thing spreads in a fluid at rest, one over its Schmidt number, how much of it lifts nothing, the acceleration that one
// more of it gives, the least and the most of it that there can be, and how much of the fluid's density one more of it takes away
struct Thing { still: real, eddies: real, level: real, x: real, y: real, z: real, least: real, most: real, lighter: real }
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
// the viscosity of the eddies in each cell, and the square of the speed there. Where the fluid is weighed, there are behind those of
// all cells two for each with the speed after the step and how much more fluid there is then than at rest, and then two for each with
// what its neighbours' weight does to that speed (`states` and `swung` in carry.rs)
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

// where in `stirs` the state of a cell is, and what its neighbours do to that
fn state_at(cell: u32) -> u32 {
    return P.n + 2u * cell;
}

fn swung_at(cell: u32) -> u32 {
    return 3u * P.n + 2u * cell;
}

fn speed(cell: u32) -> vec3<real> {
    return vec3<real>(stirs[state_at(cell)], stirs[state_at(cell) + 1u].x);
}

fn surplus(cell: u32) -> real {
    return stirs[state_at(cell) + 1u].y;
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
        if ((P.misc & 4u) != 0u) { tau0 = tau0 + 3.0 * real(eddies[idx]); }
        if ((P.misc & 1u) != 0u && tau0 < 1.0) {
            let s = straight - re * u * u;
            let bent = s - vec3<real>((s.x + s.y + s.z) / 3.0);
            let o = askew - re * u.xxy * u.yzz;
            let left = sqrt(dot(bent, bent) + 2.0 * dot(o, o));
            let k = 18.0 * 1.4142135623730951 * P.cs2 / rho;
            let still = P.cs2 * steady_strain(idx);
            let room = 1.0 - tau0 + 3.0 * still;
            let most: real = max(room * room - k * left, 0.0);
            eddy = max(k * left / (6.0 * (room + sqrt(most))) - still, 0.0);
        }
    }
    stirs[idx] = vec2<real>(eddy, fast);
}

// how fast the fluid of each cell goes after the step, and how much more of it there is than at rest: `states` of `stirred`
@compute @workgroup_size(256)
fn weigh(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    var drho: real = 0.0;
    var u = vec3<real>(0.0);
    if (tells(idx)) {
        // (a step leaves the cells at the edge of a finer box alone, and they have what they have after it since `write_ghosts`)
        for (var i = 0u; i < Q; i++) {
            let f = dst[at(idx, i)];
            drho += f;
            u += direction(i) * f;
        }
        if ((P.misc & 2u) == 0u) { u = u / (1.0 + drho); }
    }
    stirs[state_at(idx)] = u.xy;
    stirs[state_at(idx) + 1u] = vec2<real>(u.z, drho);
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

// what comes in a step into a cell along a link: how much fluid, how much less than the lattice's own fluid all that weighs which comes,
// the cell it comes from, the axes that a mirror turns on the way, and whether that cell has a speed
struct Comes { fluid: real, lacks: real, nb: u32, turns: u32, goes: bool }

// that of the link `i` into the cell `idx` at `p`, and what the fluid that comes has of each thing and how much spreads besides: `along`
// in carry.rs. (Those are arrays of their own: the compiler of DirectX 12 has a whole loop unrolled for a write into an array of a
// struct, and gives up where it cannot tell how long the loop is.)
fn along(idx: u32, p: vec3<i32>, i: u32, brought: ptr<function, array<real, THINGS>>, spread: ptr<function, array<real, THINGS>>) -> Comes {
    var c: Comes;
    for (var s = 0u; s < THINGS; s++) {
        (*brought)[s] = 0.0;
        (*spread)[s] = 0.0;
    }
    let there = resolve(p, i, -1);
    let nb = there.x;
    let kind = flags[nb];
    if (solid(kind)) { return c; }
    let w = WT[i];
    if (kind == VEL) {
        let comes: real = max(push(bnd[idx], i), 0.0);
        c.fluid = comes;
        for (var s = 0u; s < THINGS; s++) { (*brought)[s] = now[has(nb, s)]; }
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
    c.nb = nb;
    c.turns = there.y;
    c.goes = true;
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
        (*brought)[s] = brings;
        let spreads: real = max(things[s].still + things[s].eddies * eddy - too_much, 0.0);
        (*spread)[s] = 6.0 * w * spreads * (t - v);
        if (WEIGHED) { c.lacks += things[s].lighter * (comes * (brings - things[s].level) + 6.0 * w * (spreads + (real(NU) + eddy)) * (t - v)); }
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
    var brought: array<real, THINGS>;
    var spread: array<real, THINGS>;
    // what comes would do this to the speed if all of it were as heavy as the lattice's own fluid, and that is so much too much
    var all = vec3<real>(0.0);
    var lacking = vec3<real>(0.0);
    for (var i = 1u; i < Q; i++) {
        let c = along(idx, p, i, &brought, &spread);
        for (var s = 0u; s < THINGS; s++) { gets[s] += c.fluid * (brought[s] - now[has(idx, s)]) + spread[s]; }
        if (WEIGHED && c.goes) {
            let turned = select(vec3<real>(1.0), vec3<real>(-1.0), (vec3<u32>(c.turns) & vec3<u32>(1u, 2u, 4u)) != vec3<u32>(0u));
            let faster = 0.5 * (turned * speed(c.nb) - speed(idx));
            all += c.fluid * faster;
            lacking += c.lacks * faster;
        }
    }
    let rho = after(idx);
    for (var s = 0u; s < THINGS; s++) {
        let left = now[has(idx, s)] + gets[s] / rho;
        // (less than a trace of it is none: carry.rs)
        let trace = real(TRACE) * min(things[s].most - things[s].least, 1.0);
        next[has(idx, s)] = select(left, 0.0, abs(left) < trace);
    }
    if (WEIGHED) {
        let swung = lifted(idx).w * all - lacking;
        stirs[swung_at(idx)] = swung.xy;
        stirs[swung_at(idx) + 1u] = vec2<real>(swung.z, 0.0);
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
    // (with fluid at rest outside the cell there tells how the fluid goes through the side)
    let teller = select(inner, ob, (P.misc & 32u) != 0u);
    let u = shown(teller, leaves(teller));
    let out = dot(vec3<real>(real(way.x), real(way.y), real(way.z)), u);
    for (var s = 0u; s < THINGS; s++) {
        var v = outside[k * THINGS + s];
        if (out > 0.0) { v = next[has(inner, s)]; }
        next[has(ob, s)] = v;
    }
}

// the lift of what a cell has after the step, and how much of the fluid's density that takes away
fn lifted(idx: u32) -> vec4<real> {
    var b = vec4<real>(0.0);
    for (var s = 0u; s < THINGS; s++) {
        let t = things[s];
        b += vec4<real>(t.x, t.y, t.z, t.lighter) * (next[has(idx, s)] - t.level);
    }
    return b;
}

// what the fluid carries lifts it (`lift`)
@compute @workgroup_size(256)
fn lift(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    if (flags[idx] != FLUID) { return; }
    let b = lifted(idx).xyz;
    if (b.x == 0.0 && b.y == 0.0 && b.z == 0.0) { return; }
    let rho = after(idx);
    for (var i = 1u; i < Q; i++) { dst[at(idx, i)] += 3.0 * WT[i] * rho * dot(direction(i), b); }
}

// how much more fluid than the cell idx the one `there` has, on the way c from it, where the fluid has the lift b (`slope`)
fn exceeds(idx: u32, there: vec2<u32>, c: vec3<real>, b: vec3<real>) -> real {
    let kind = flags[there.x];
    let weighs = 3.0 * c * b;
    // (a wall hides the pressure, and a mirror shows this side: what the fluid weighs goes on behind both)
    if (kind != FLUID && kind != PRES && kind != GHOST) { return weighs.x + weighs.y + weighs.z; }
    var over = surplus(there.x) - surplus(idx);
    if ((there.y & 1u) != 0u) { over += weighs.x; }
    if ((there.y & 2u) != 0u) { over += weighs.y; }
    if ((there.y & 4u) != 0u) { over += weighs.z; }
    return over;
}

// the slope of the pressure in the cell idx at p
fn slope_of(idx: u32, p: vec3<i32>, b: vec3<real>) -> vec3<real> {
    var slope = vec3<real>(0.0);
    for (var i = 1u; i < Q; i += 2u) {
        let c = direction(i);
        slope += WT[i] * (exceeds(idx, resolve(p, i, 1), c, b) - exceeds(idx, resolve(p, i, -1), -c, b)) * c;
    }
    return slope;
}

// the next cell along an axis from the place p, and whether it tells what it has (1), or a wall or a mirror is there that shows this
// side (2), or an open side with fluid at rest outside, which shows it too (3), or nothing (0): `further` in carry.rs
fn further(p: vec3<i32>, axis: u32, way: i32) -> vec2<u32> {
    let n = vec3<i32>(i32(P.nx), i32(P.ny), i32(P.nz));
    let w = wrap(p[axis] + way, n[axis], axis);
    let q = select(p, vec3<i32>(w.x), vec3<u32>(axis) == vec3<u32>(0u, 1u, 2u));
    let cell = u32(q.x + n.x * (q.y + n.y * q.z));
    if (w.y != 0) { return vec2<u32>(cell, 2u); }
    // (past any other side the last cell comes back)
    if (w.x == p[axis] && (P.periodic & (1u << axis)) == 0u) { return vec2<u32>(cell, 0u); }
    let kind = flags[cell];
    if (solid(kind)) { return vec2<u32>(cell, 2u); }
    if (kind == PRES && (P.misc & 32u) != 0u) { return vec2<u32>(cell, 3u); }
    return vec2<u32>(cell, u32(kind == FLUID || kind == PRES || kind == GHOST));
}

// the speeds along an axis of the next two cells on one side, and how many of them there are
struct Side { near: real, far: real, count: u32 }

fn on_the_side(idx: u32, p: vec3<i32>, axis: u32, way: i32) -> Side {
    let one = further(p, axis, way);
    if (one.y == 0u) { return Side(0.0, 0.0, 0u); }
    if (one.y > 1u) {
        // (behind it there is this cell, and then the one on the other side of this one: turned round, but not behind an open side)
        var own = speed(idx)[axis];
        let back = further(p, axis, -way);
        var last: real = 0.0;
        if (back.y == 1u) { last = speed(back.x)[axis]; }
        if (back.y == 2u) { last = -own; }
        if (back.y == 3u) { last = own; }
        if (one.y == 2u) {
            own = -own;
            last = -last;
        }
        return Side(own, last, select(2u, 1u, back.y == 0u));
    }
    let near = speed(one.x)[axis];
    let two = further(place(one.x), axis, way);
    if (two.y == 2u) { return Side(near, -near, 2u); }
    if (two.y == 3u) { return Side(near, near, 2u); }
    if (two.y == 0u) { return Side(near, 0.0, 1u); }
    return Side(near, speed(two.x)[axis], 2u);
}

// how much of the speed in the cell idx at p turns from cell to cell (`turning`)
fn turning(idx: u32, p: vec3<i32>) -> vec3<real> {
    let own = speed(idx);
    var turns = vec3<real>(0.0);
    for (var a = 0u; a < 3u; a++) {
        let l = on_the_side(idx, p, a, -1);
        let r = on_the_side(idx, p, a, 1);
        var much: real = 0.0;
        if (l.count == 2u && r.count == 2u) {
            much = (6.0 * own[a] - 4.0 * (l.near + r.near) + (l.far + r.far)) / 16.0;
        } else if (l.count == 1u && r.count == 2u) {
            much = (3.0 * (own[a] - r.near) + (r.far - l.near)) / 8.0;
        } else if (l.count == 2u && r.count == 1u) {
            much = (3.0 * (own[a] - l.near) + (l.far - r.near)) / 8.0;
        }
        turns = select(turns, vec3<real>(much), vec3<u32>(a) == vec3<u32>(0u, 1u, 2u));
    }
    return turns;
}

// give the fluid of a cell, which goes with u, the acceleration b: `hasten` in carry.rs
fn hasten(idx: u32, b: vec3<real>, u: vec3<real>) {
    let rho = 1.0 + surplus(idx);
    let goes = dot(u, b);
    for (var i = 0u; i < Q; i++) {
        let e = direction(i);
        let along_it = dot(e, b);
        dst[at(idx, i)] += 3.0 * WT[i] * rho * (along_it + 3.0 * dot(e, u) * along_it - goes);
    }
}

// and where that is lighter or heavier than the lattice's own fluid: its lift, what its neighbours' weight does to it, and its own
// inertia
@compute @workgroup_size(256)
fn lift_weighed(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wg.y * P.groups_x + wg.x) * 256u + li;
    if (idx >= P.n) { return; }
    if (flags[idx] != FLUID) { return; }
    let has_lift = lifted(idx);
    let quick: real = 1.0 / max(1.0 - has_lift.w, real(LIGHTEST));
    let o = swung_at(idx);
    var b = quick * (has_lift.xyz + vec3<real>(stirs[o], stirs[o + 1u].x));
    if (abs(has_lift.w) > 1e-4) { b -= (quick - 1.0) * slope_of(idx, place(idx), has_lift.xyz); }
    b -= real(SIEVE) * turning(idx, place(idx));
    // (light fluid gets so much in a step that what it does to the flow of momentum counts: the speed is that half-way)
    hasten(idx, b, speed(idx) + 0.5 * b);
}

// what comes along the links of the place k: the sum over them, less what the cell of the parent had
fn comes_over(k: u32) -> array<real, THINGS> {
    var sum: array<real, THINGS>;
    var brought: array<real, THINGS>;
    var spread: array<real, THINGS>;
    for (var l = places[k].y; l < places[k + 1u].y; l++) {
        let way = ways[l];
        let c = along(way.cell, place(way.cell), way.dir, &brought, &spread);
        let part = real(way.part);
        for (var s = 0u; s < THINGS; s++) { sum[s] += part * (c.fluid * (brought[s] - tolls[k * THINGS + s].had) + spread[s]); }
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
