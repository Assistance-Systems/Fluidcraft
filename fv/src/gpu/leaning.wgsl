// The slopes of the velocity in the cells whose sides lean over a no-slip wall (grad::walls), after the operators of fv.wgsl.
//
// `cst` is the table of these cells: their numbers, where the walls of each begin (one more than there are cells), and the walls'
// boundary faces. `ia` has eleven planes of the walls: a wall's share of the slope of its cell (3), the way to it (3), its normal (3), how much of
// its own change that slope takes to it, and 1 where the cell has no top over a wall. p.i1 is how many walls there are. One thread per cell.

fn lean_first(k: u32) -> u32 { return cst[p.n + k]; }
fn lean_vector(plane: u32, w: u32) -> V { return V(ia[plane * p.i1 + w], ia[(plane + 1u) * p.i1 + w], ia[(plane + 2u) * p.i1 + w]); }

// The slopes of component p.i0 in the leaning cells: ie the gradient (3 planes of nc), oa nine planes of the leaning cells.
@compute @workgroup_size(256)
fn k_lean_pick(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let s = gr_at(cst[k]);
    oa[(3u * p.i0) * p.n + k] = s.x;
    oa[(3u * p.i0 + 1u) * p.n + k] = s.y;
    oa[(3u * p.i0 + 2u) * p.n + k] = s.z;
}

// how much the velocity along wall w changes on the way to it from cell c
fn lean_change(w: u32, c: u32) -> V {
    let b = cst[2u * p.n + 1u + w];
    let d = V(ig[b] - ic[c], ih[b] - id[c], ii[b] - ie[c]);
    let n = lean_vector(6u, w);
    return subv(d, scalev(n, dotv(d, n)));
}

// What every wall counts too much with: its change of the velocity along it, less what counts of it by how much the other cells foretell, r
// (Wall::counts of grad::walls, LeaningCells::correct). ib the picked slopes; ic, id, ie the velocity in the cells and ig, ih, ii on the boundary
// faces; oa three planes of the walls.
@compute @workgroup_size(256)
fn k_lean_look(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let c = cst[k];
    let to = lean_first(k + 1u);
    // the slopes that the cells around give without the walls
    var bare: array<V, 3>;
    for (var i = 0u; i < 3u; i = i + 1u) {
        bare[i] = V(ib[(3u * i) * p.n + k], ib[(3u * i + 1u) * p.n + k], ib[(3u * i + 2u) * p.n + k]);
    }
    for (var w = lean_first(k); w < to; w = w + 1u) {
        let d = lean_change(w, c);
        let share = lean_vector(0u, w);
        bare[0] = subv(bare[0], scalev(share, d.x));
        bare[1] = subv(bare[1], scalev(share, d.y));
        bare[2] = subv(bare[2], scalev(share, d.z));
    }
    for (var w = lean_first(k); w < to; w = w + 1u) {
        let d = lean_change(w, c);
        let size = dotv(d, d);
        let rest = real(1) - ia[9u * p.i1 + w];
        var r = real(0);
        if (size > real(0) && rest > real(0) && rest * rest >= LEVEL2) {
            let way = lean_vector(3u, w);
            let foretold = (dotv(bare[0], way) * d.x + dotv(bare[1], way) * d.y + dotv(bare[2], way) * d.z) / rest;
            r = min(foretold / size, real(1));
        }
        var by = real(1) - max(r, real(0)) * max(r, real(0));
        if (ia[10u * p.i1 + w] == real(0)) { by = max(real(1) - max(STEEP * r, -(TURNS * r)), real(0)); }
        oa[w] = d.x * by;
        oa[p.i1 + w] = d.y * by;
        oa[2u * p.i1 + w] = d.z * by;
    }
}

// Take it off the slopes of component p.i0, or (p.i2 = 1) put it back. ib what k_lean_look gave; oa the gradient (3 planes of nc).
@compute @workgroup_size(256)
fn k_lean_off(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let c = cst[k];
    var s = V(real(0), real(0), real(0));
    for (var w = lean_first(k); w < lean_first(k + 1u); w = w + 1u) {
        let by = ib[p.i0 * p.i1 + w];
        let share = lean_vector(0u, w);
        s = V(s.x + share.x * by, s.y + share.y * by, s.z + share.z * by);
    }
    if (p.i2 != 0u) { s = negv(s); }
    oa[c] = oa[c] - s.x;
    oa[p.nc + c] = oa[p.nc + c] - s.y;
    oa[2u * p.nc + c] = oa[2u * p.nc + c] - s.z;
}
