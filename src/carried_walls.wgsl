// SPDX-License-Identifier: AGPL-3.0-or-later
// What the fluid carries goes along through the openings between the cells beside walls that take the friction of the law of the
// wall, after each step: `WallLaw::brought` and what `Solver::carry` does with it. gpu/wall_law.rs puts wall_law.wgsl before this,
// whose `now` still is what the walls did in the step and whose `next` are the populations it left; and THINGS, how many things
// there are.

// how much there is of each thing in each cell before the step, and after it
@group(0) @binding(10) var<storage, read> had: array<real>;
@group(0) @binding(11) var<storage, read_write> gets: array<real>;

fn has(cell: u32, s: u32) -> u32 {
    if (SOA) { return s * H.n + cell; }
    return cell * THINGS + s;
}

@compute @workgroup_size(64)
fn bring(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let k = number(wg, li);
    if (k >= H.cells) { return; }
    let cell = cells[k].cell;
    let share = now[k].share;
    if (share == 0.0) { return; }
    var sum: array<real, THINGS>;
    for (var i = cells[k].first_near; i < cells[k].first_near + cells[k].nears; i++) {
        let o = near[i];
        let over = H.levels * alike(k, o.to) * min(cells[k].all, cells[o.to].all) * (now[k].push - now[o.to].push);
        let goes_out = share * (goes(k, o) + 6.0 * over);
        if (goes_out < 0.0) {
            let other = cells[o.to].cell;
            for (var s = 0u; s < THINGS; s++) { sum[s] -= real(goes_out) * (had[has(other, s)] - had[has(cell, s)]); }
        }
    }
    var rho: real = 1.0;
    for (var i = 0u; i < Q; i++) { rho += next[at(cell, i)]; }
    for (var s = 0u; s < THINGS; s++) { gets[has(cell, s)] += sum[s] / rho; }
}
