// SPDX-License-Identifier: AGPL-3.0-or-later
// Walls that take the friction of the law of the wall: the same as src/solver/wall_law.rs, in five passes before each step
// and one after it, with one invocation for each cell beside such a wall. What a pass leaves in `now` the next one reads of
// the cells near by, too. The last one before the step writes the velocities that the links of the cell to the wall have in
// lbm.wgsl, and what the wall slides with besides its own into the place of the population that stays, which has no link:
// refine.wgsl reads it there. The one after it gives the fluid what it gets along the wall.
// gpu/wall_law.rs puts the lattice tables and `ramp_now` before this.

struct Head { cells: u32, groups_x: u32, n: u32, inc: u32, nu: f32, levels: f32 }
// `LawCell` in wall_law.rs
struct Cell {
    cell: u32, row: u32, first: u32, links: u32, first_near: u32, nears: u32,
    far: u32, y: f32, nx: f32, ny: f32, nz: f32, area: array<f32, 6>,
    all: f32, sx: f32, sy: f32, sz: f32, bx: f32, by: f32, bz: f32, most: f32, least: f32, slow: f32,
    hands: array<f32, 10>, body: f32, rough: f32, begins: f32,
}
// `Opening`
struct Opening { to: u32, x: f32, y: f32, z: f32 }
// a link to the wall: the direction it goes out in, the cell and the direction of the second population (NONE: there is
// none), how far along it the wall is, and the velocity the wall has itself
struct Link { d: u32, other: u32, second: u32, q: f32, ux: f32, uy: f32, uz: f32 }
// `Beside`: the density, the velocity along the wall, and what goes out along the links. Then what pushes into the wall's
// side, what of that goes over to the others, and the momentum along the wall that the fluid gets after the step; the speed
// along the wall where the links meet it, which stays from step to step; how much of all this counts; the friction velocity; and
// what the wall slides with besides its own, which is read back from here
struct Now {
    rho: f32, ux: f32, uy: f32, uz: f32, ox: f32, oy: f32, oz: f32, press: f32,
    push: f32, over: f32, gx: f32, gy: f32, gz: f32,
    vx: f32, vy: f32, vz: f32, share: f32, friction: f32, sx: f32, sy: f32, sz: f32,
}

@group(0) @binding(0) var<uniform> H: Head;
@group(0) @binding(1) var<storage, read> src: array<real>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> links: array<Link>;
@group(0) @binding(4) var<storage, read_write> uv: array<f32>;
@group(0) @binding(5) var<storage, read> clock: array<u32>;
@group(0) @binding(6) var<storage, read> near: array<Opening>;
@group(0) @binding(7) var<storage, read_write> now: array<Now>;
// the populations the step leaves, and per cell the momentum it got since these sums were read, with their compensations
@group(0) @binding(8) var<storage, read_write> next: array<real>;
@group(0) @binding(9) var<storage, read_write> given: array<array<f32, 6>>;

const NONE: u32 = 0xffffffffu;
const KAPPA: f32 = 0.41;
const ABOVE: f32 = 7.8;
const INTERCEPT: f32 = 5.62537;
const LOWER: f32 = 10.0383;
const FULL: f32 = 0.30771;
// `Rough::begins` of Nikuradse's sand; of land it is less, and of Colebrook's surfaces more
const SAND: f32 = 0.0;

fn at(cell: u32, i: u32) -> u32 {
    if (SOA) { return i * H.n + cell; }
    return cell * Q + i;
}

// the density less one, and the velocity
struct Moments { drho: f32, u: vec3<f32> }

fn moments(cell: u32) -> Moments {
    var d: real = 0.0;
    var j = vec3<real>(0.0);
    for (var i = 0u; i < Q; i++) {
        let f = src[at(cell, i)];
        d += f;
        j += vec3<real>(real(CX[i]), real(CY[i]), real(CZ[i])) * f;
    }
    if (H.inc == 0u) { j = j / (1.0 + d); }
    return Moments(f32(d), vec3<f32>(j));
}

// what goes out along the link, and what comes back along it while the wall stands still: `surface_m` in solver/kernel.rs.
// Their sum is the momentum the wall takes
fn taken(cell: u32, l: Link) -> vec2<f32> {
    let gd = src[at(cell, l.d)];
    if (l.second == NONE) { return vec2<f32>(f32(gd), f32(gd)); }
    let x = src[at(l.other, l.second)];
    let q = real(l.q);
    if (q < 0.5) { return vec2<f32>(f32(gd), f32(2.0 * q * gd + (1.0 - 2.0 * q) * x)); }
    let a = 0.5 / q;
    return vec2<f32>(f32(gd), f32(a * gd + (1.0 - a) * x));
}

// the speed over u_τ at the distance y over ν/u_τ from the wall, and how fast it grows with that
fn law(y: f32) -> vec2<f32> {
    let a = exp(-y / 11.0);
    let b = exp(-0.33 * y);
    let u = log(1.0 + KAPPA * y) / KAPPA + ABOVE * (1.0 - a - y / 11.0 * b);
    return vec2<f32>(u, 1.0 / (1.0 + KAPPA * y) + ABOVE / 11.0 * (a - b + 0.33 * y * b));
}

// how much less that speed is beside a rough wall, for sand of the height k over ν/u_τ, and how fast that grows with ln k:
// `Rough::less`
fn less(k: f32, begins: f32) -> vec2<f32> {
    if (begins > SAND) { return vec2<f32>(log(1.0 + begins * k), begins * k / (1.0 + begins * k)) / KAPPA; }
    let full = INTERCEPT - 8.5 + log(k) / KAPPA;
    if (full <= 0.0 || (begins == SAND && k <= 2.25)) { return vec2<f32>(0.0); }
    if (begins < SAND || k >= 90.0) { return vec2<f32>(full, 1.0 / KAPPA); }
    let turns = 1.57079633 / log(40.0);
    let a = turns * log(k / 2.25);
    return vec2<f32>(full * sin(a), sin(a) / KAPPA + full * turns * cos(a));
}

// the distance over ν/u_τ at which the speed beside a smooth wall is `up` times u_τ: `reached`
fn reached(up: f32) -> f32 {
    let x = KAPPA * up;
    let y = up + (exp(x) - 1.0 - x * (1.0 + x * (0.5 + x / 6.0))) / LOWER;
    let l = law(y);
    return max(y - (l.x - up) / l.y, 0.0);
}

// the speed over u_τ at the distance yp over ν/u_τ from a rough wall whose sand is `high` times that distance, and how fast
// it grows with ln yp while the sand stays: `over`
fn over(yp: f32, high: f32, begins: f32) -> vec2<f32> {
    let d = less(yp * high, begins);
    let origin = reached(d.x);
    let inner = law(origin);
    let l = law(yp + origin);
    return vec2<f32>(l.x - inner.x, l.y * yp + d.y * (l.y / inner.y - 1.0));
}

fn friction_velocity(u: f32, y: f32, rough: f32, begins: f32) -> f32 {
    let re = u * y / H.nu;
    if (re < 1e-9) { return 0.0; }
    var yp = select(pow(re, 0.875) / 6.372, sqrt(re), re < 140.0);
    if (rough > 0.0) {
        let high = rough / y;
        let origin = high * select(FULL, begins, begins > SAND) / LOWER;
        yp = max(yp, re * KAPPA / log(1.0 + 1.0 / origin));
        for (var i = 0u; i < 3u; i++) {
            let l = over(yp, high, begins);
            yp -= (yp * l.x - re) / (l.x + l.y);
        }
        return yp * H.nu / y;
    }
    for (var i = 0u; i < 2u; i++) {
        let l = law(yp);
        yp -= (yp * l.x - re) / (l.x + yp * l.y);
    }
    return yp * H.nu / y;
}

// a symmetric matrix of a cell, [xx, yy, zz, xy, xz, yz], times v
fn times(m: array<f32, 6>, v: vec3<f32>) -> vec3<f32> {
    return vec3<f32>(m[0] * v.x + m[3] * v.y + m[4] * v.z, m[3] * v.x + m[1] * v.y + m[5] * v.z, m[4] * v.x + m[5] * v.y + m[2] * v.z);
}

fn direction(d: u32) -> vec3<f32> {
    return vec3<f32>(f32(CX[d]), f32(CY[d]), f32(CZ[d]));
}

fn normal(k: u32) -> vec3<f32> {
    return vec3<f32>(cells[k].nx, cells[k].ny, cells[k].nz);
}

fn steps(k: u32) -> vec3<f32> {
    return vec3<f32>(cells[k].sx, cells[k].sy, cells[k].sz);
}

fn along(k: u32) -> vec3<f32> {
    return vec3<f32>(now[k].ux, now[k].uy, now[k].uz);
}

fn out(k: u32) -> vec3<f32> {
    return vec3<f32>(now[k].ox, now[k].oy, now[k].oz);
}

fn speed(k: u32) -> vec3<f32> {
    return vec3<f32>(now[k].vx, now[k].vy, now[k].vz);
}

// the part of v along the wall with the normal n
fn flat(v: vec3<f32>, n: vec3<f32>) -> vec3<f32> {
    return v - n * dot(v, n);
}

// the wall's own velocity beside a cell
fn moves(k: u32) -> vec3<f32> {
    let first = cells[k].first;
    let count = cells[k].links;
    var u = vec3<f32>(0.0);
    for (var i = first; i < first + count; i++) { u += vec3<f32>(links[i].ux, links[i].uy, links[i].uz); }
    return u * (ramp_now() / f32(count));
}

// what the stream along the wall presses on a link along e with the weight w with, and what the wall pushes on it (`into`:
// its velocity into the fluid)
fn presses(rho: f32, u: vec3<f32>, e: vec3<f32>, w: f32) -> f32 {
    let a = dot(e, u);
    return w * rho * (4.5 * a * a - 1.5 * dot(u, u));
}

fn pushes(rho: f32, into: vec3<f32>, e: vec3<f32>, w: f32) -> f32 {
    return 3.0 * w * rho * dot(e, into);
}

// how much of the speed between the cells k and j is that of k
fn counts(k: u32, j: u32) -> f32 {
    return cells[k].least / (cells[k].least + cells[j].least);
}

// what goes out of the cell k through an opening with the speeds along the wall
fn goes(k: u32, o: Opening) -> f32 {
    return dot(vec3<f32>(o.x, o.y, o.z), mix(speed(o.to), speed(k), counts(k, o.to)));
}

// how alike the walls beside the cells k and j lie
fn alike(k: u32, j: u32) -> f32 {
    let a = max(dot(normal(k), normal(j)), 0.0);
    return a * a;
}

// the momentum along the wall that a fluid with the density `between` and the velocity `mean` between the cells takes over
// from the cell k to the one that o opens to, besides what an even stream like that beside the cell k would
fn hands(k: u32, o: Opening, between: f32, mean: vec3<f32>) -> vec3<f32> {
    let u = along(k);
    let rho = now[k].rho;
    let p = between * mean * mean - rho * u * u;
    let q = 2.0 * (between * mean.xxy * mean.yzz - rho * u.xxy * u.yzz);
    let w = alike(k, o.to);
    var t: array<f32, 10>;
    for (var i = 0u; i < 10u; i++) { t[i] = w * (cells[k].hands[i] - cells[o.to].hands[i]); }
    let taken = vec3<f32>(
        t[0] * p.x + t[5] * p.y + t[7] * p.z + t[3] * q.x + t[4] * q.y + t[9] * q.z,
        t[3] * p.x + t[1] * p.y + t[8] * p.z + t[5] * q.x + t[9] * q.y + t[6] * q.z,
        t[4] * p.x + t[6] * p.y + t[2] * p.z + t[9] * q.x + t[7] * q.y + t[8] * q.z);
    return taken + times(array<f32, 6>(p.x, p.y, p.z, 0.5 * q.x, 0.5 * q.y, 0.5 * q.z), vec3<f32>(o.x, o.y, o.z));
}

// the speed along the wall with which the links of the cell k give back the momentum r, where that follows the speed `was`
// by `slow`
fn follows(k: u32, r: vec3<f32>, was: vec3<f32>, slow: f32) -> vec3<f32> {
    let a = vec3<f32>(cells[k].bx, cells[k].by, cells[k].bz);
    let b = cross(normal(k), a);
    var s = vec3<f32>(0.0);
    if (cells[k].most > 0.0) { s += a * ((dot(a, r) + slow * dot(a, was)) / (cells[k].most + slow)); }
    if (cells[k].least > 0.0) { s += b * ((dot(b, r) + slow * dot(b, was)) / (cells[k].least + slow)); }
    return s;
}

// the number of the cell an invocation has, or one that is too large
fn number(wg: vec3<u32>, li: u32) -> u32 {
    return (wg.y * H.groups_x + wg.x) * 64u + li;
}

// what goes out of the cell along its links, and the friction
@compute @workgroup_size(64)
fn look(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    let cell = cells[k].cell;
    let n = normal(k);
    let b = steps(k);
    let here = moments(cell);
    let rho = select(1.0 + here.drho, 1.0, H.inc != 0u);
    let u = flat(here.u, n);
    let into = n * dot(moves(k), n);
    var o = vec3<f32>(0.0);
    var press = 0.0;
    for (var i = cells[k].first; i < cells[k].first + cells[k].links; i++) {
        let l = links[i];
        let e = direction(l.d);
        let w = f32(WT[l.d]);
        let f = taken(cell, l).x - presses(rho, u, e, w) - pushes(rho, into, e, w);
        o += (e - b) * f;
        press += f;
    }
    now[k].rho = rho;
    now[k].ux = u.x;
    now[k].uy = u.y;
    now[k].uz = u.z;
    now[k].ox = o.x;
    now[k].oy = o.y;
    now[k].oz = o.z;
    now[k].press = press / (3.0 * cells[k].all);
    var far = u;
    if (cells[k].far != cell) { far = moments(cells[k].far).u; }
    far = flat(far - moves(k), n);
    let speed = length(far);
    var friction = 0.0;
    if (speed > 0.0) { friction = friction_velocity(speed, cells[k].y, cells[k].rough, cells[k].begins); }
    let share = smoothstep(4.0, 12.0, friction / H.nu);
    let drag = times(cells[k].area, far * (rho * friction * friction / max(speed, 1e-30)));
    now[k].share = share;
    now[k].friction = friction;
    now[k].gx = -share * drag.x;
    now[k].gy = -share * drag.y;
    now[k].gz = -share * drag.z;
    // (at first it is that of the fluid beside the wall)
    if (now[k].vx > 1e30) {
        now[k].vx = rho * u.x;
        now[k].vy = rho * u.y;
        now[k].vz = rho * u.z;
    }
}

// what pushes into the wall's side beside the cell, over what goes there already
@compute @workgroup_size(64)
fn push(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    var there = 0.0;
    for (var i = cells[k].first_near; i < cells[k].first_near + cells[k].nears; i++) { there += goes(k, near[i]); }
    now[k].push = now[k].press - there / (6.0 * cells[k].all);
}

// what of that goes over to the others at once, and what the fluid gets along the wall: less the friction, and what goes from
// cell to cell besides an even stream
@compute @workgroup_size(64)
fn level(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    let all = cells[k].all;
    var over = 0.0;
    var gets = vec3<f32>(now[k].gx, now[k].gy, now[k].gz);
    for (var i = cells[k].first_near; i < cells[k].first_near + cells[k].nears; i++) {
        let o = near[i];
        let part = H.levels * alike(k, o.to) * min(all, cells[o.to].all) * (now[k].push - now[o.to].push);
        over += part;
        let between = 0.5 * (now[k].rho + now[o.to].rho);
        let mean = 0.5 * (along(k) + along(o.to));
        let by = goes(k, o) + 6.0 * part - between * dot(vec3<f32>(o.x, o.y, o.z), mean);
        gets -= min(now[k].share, now[o.to].share) * (by * mean + hands(k, o, between, mean));
    }
    now[k].over = over / all;
    now[k].gx = gets.x;
    now[k].gy = gets.y;
    now[k].gz = gets.z;
}

// the speed along the wall with which the links leave the fluid its momentum
@compute @workgroup_size(64)
fn follow(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    let n = normal(k);
    let q = now[k].push - now[k].over;
    var pushed = vec3<f32>(0.0);
    for (var i = cells[k].first_near; i < cells[k].first_near + cells[k].nears; i++) {
        let o = near[i];
        pushed += counts(k, o.to) * (q - now[o.to].push + now[o.to].over) * vec3<f32>(o.x, o.y, o.z);
    }
    let v = follows(k, 2.0 * out(k) + flat(pushed, n), speed(k), cells[k].slow);
    now[k].vx = v.x;
    now[k].vy = v.y;
    now[k].vz = v.z;
}

// what comes back along each link, and so what the wall must do there in the step
@compute @workgroup_size(64)
fn slide(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    let cell = cells[k].cell;
    let share = now[k].share;
    let ramp = ramp_now();
    let n = normal(k);
    let b = steps(k);
    let u = along(k);
    let rho = now[k].rho;
    let own = moves(k);
    let into = n * dot(own, n);
    let v = speed(k);
    var there = 0.0;
    for (var i = cells[k].first_near; i < cells[k].first_near + cells[k].nears; i++) { there += goes(k, near[i]); }
    there = there / (6.0 * cells[k].all) + now[k].over;
    let press = 3.0 * now[k].press;
    let turns = 6.0 * follows(k, out(k), vec3<f32>(0.0), 0.0);
    let at = cells[k].row * Q * 3u;
    let slides = share * (v - flat(own, n));
    uv[at] = slides.x;
    uv[at + 1u] = slides.y;
    uv[at + 2u] = slides.z;
    now[k].sx = slides.x;
    now[k].sy = slides.y;
    now[k].sz = slides.z;
    // (the step takes `ramp` of it, and only what goes along the link counts)
    var up = 0.0;
    if (ramp > 1e-6) { up = 1.0 / ramp; }
    for (var i = cells[k].first; i < cells[k].first + cells[k].links; i++) {
        let l = links[i];
        let e = direction(l.d);
        let w = f32(WT[l.d]);
        let m = ramp * dot(e, vec3<f32>(l.ux, l.uy, l.uz));
        var brings = m;
        if (share > 0.0) {
            let f = taken(cell, l);
            let from_wall = pushes(rho, into, e, w);
            let rest = f.x - presses(rho, u, e, w) - from_wall - w * (press + dot(e - b, turns));
            let back = f.x - 2.0 * from_wall - 6.0 * w * (dot(e - b, v) + there) - 2.0 * rest;
            // the step has the wall where it is on the link, and turns round something else as well. This is what the wall
            // must do there for the same to come back
            brings = mix(m, (f.y - back) / (6.0 * w * select(0.5 / l.q, 1.0, l.q < 0.5)), share);
        }
        let p = at + 3u * DIR[u32((1 - CX[l.d]) + 3 * (1 - CY[l.d]) + 9 * (1 - CZ[l.d]))];
        let s = brings * up / dot(e, e) * e;
        uv[p] = s.x;
        uv[p + 1u] = s.y;
        uv[p + 2u] = s.z;
    }
}

// after the step: the fluid beside the wall gets its momentum along it
@compute @workgroup_size(64)
fn give(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    let gets = vec3<f32>(now[k].gx, now[k].gy, now[k].gz);
    for (var i = 0u; i < Q; i++) { next[at(cells[k].cell, i)] += real(3.0 * f32(WT[i]) * dot(direction(i), gets)); }
    for (var a = 0u; a < 3u; a++) {
        let y = gets[a] - given[k][3u + a];
        let t = given[k][a] + y;
        given[k][3u + a] = (t - given[k][a]) - y;
        given[k][a] = t;
    }
}
