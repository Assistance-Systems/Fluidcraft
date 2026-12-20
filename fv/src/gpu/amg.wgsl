// Kernels of the AMG cycle. `alias real = f32|f64;`, `TINY` and the scalar slot numbers are generated
// by kernels.rs and put in front of this source, as for kernels.wgsl.
//
// Group 0 is the vector group of kernels.wgsl: `u`, `v` (read), `w` (read-write), the scalars, the
// partial sums of the reductions and the parameters of the dispatch. Group 1 is one level of the
// hierarchy:
//   `start`  row starts of the level's compressed rows (global entry numbers),
//   `col`    the columns of the entries, `val` their values: windows of the whole arrays that start
//            at entry `p.i1` (the rows of one chunk of the level, see amg.rs),
//   `ei`     (excess, 1 / diagonal) of every row, interleaved: a row is evaluated as
//            `b_i - e_i x_i - sum_j a_ij (x_j - x_i)`, so that constants stay exact in 32 bits,
//   `ax`, `ay` what the kernel needs besides: the rows of a colour, the members of the aggregates,
//            the aggregate of each row.
// A kernel that does not use an entry has any small buffer bound to it.
//
// `p.guard != 0` makes a kernel do nothing once the Krylov method has stopped (`sc[ACTIVE] == 0`),
// as in kernels.wgsl.

struct P { n: u32, i0: u32, i1: u32, i2: u32, sgn: i32, guard: u32, b0: u32, b1: u32, b2: u32, b3: u32, b4: u32, b5: u32 }

@group(0) @binding(0) var<storage, read> u: array<real>;
@group(0) @binding(1) var<storage, read> v: array<real>;
@group(0) @binding(2) var<storage, read_write> w: array<real>;
@group(0) @binding(3) var<storage, read_write> sc: array<real>;
@group(0) @binding(4) var<storage, read_write> part: array<real>;
@group(0) @binding(5) var<uniform> p: P;

@group(1) @binding(0) var<storage, read> start: array<u32>;
@group(1) @binding(1) var<storage, read> col: array<u32>;
@group(1) @binding(2) var<storage, read> val: array<real>;
@group(1) @binding(3) var<storage, read> ei: array<real>;
@group(1) @binding(4) var<storage, read> ax: array<u32>;
@group(1) @binding(5) var<storage, read> ay: array<u32>;

const WG: u32 = 256u;
const NONE: u32 = 0xffffffffu;
var<workgroup> sh: array<real, 256>;
var<workgroup> sh2: array<real, 256>;

fn gid(g: vec3<u32>, nw: vec3<u32>) -> u32 {
    return g.x + g.y * nw.x * WG;
}

fn off() -> bool {
    return p.guard != 0u && sc[ACTIVE] == real(0);
}

// w = 0 (the rows 0 .. p.n)
@compute @workgroup_size(256)
fn a_zero(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    w[i] = real(0);
}

// One row of a Gauss-Seidel colour. Rows within the colour are independent.
fn smooth_row(r: u32) {
    let xi = w[r];
    var s = real(0);
    let hi = start[r + 1u] - p.i1;
    for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
        s = s + val[k] * (w[col[k]] - xi);
    }
    let res = u[r] - ei[2u * r] * xi - s;
    w[r] = xi + res * ei[2u * r + 1u];
}

@compute @workgroup_size(256)
fn a_smooth(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    smooth_row(ax[p.i0 + i]);
}

// One workgroup only. Each colour uses at most 256 lanes. All lanes reach
// every barrier, including the inactive lanes of a short or converged sweep.
@compute @workgroup_size(256)
fn a_smooth_small(@builtin(local_invocation_index) lane: u32) {
    let widths = array<u32, 6>(p.b0, p.b1, p.b2, p.b3, p.b4, p.b5);
    var first = p.i0;
    for (var j = 0u; j < p.i2; j = j + 1u) {
        let count = widths[j];
        if (p.sgn < 0) { first = first - count; }
        if (lane < count && !off()) {
            smooth_row(ax[first + lane]);
        }
        storageBarrier();
        if (p.sgn > 0) { first = first + count; }
    }
}

// The start of a cycle on a level: x = 0 and the first colour's Gauss-Seidel update of it, in one
// dispatch. One thread per entry of the order list (p.n rows, the first p.i0 of them the colour):
// from x = 0 the update of a row is `0 + (b - 0 - 0) / d`, whatever the neighbours' values are, so
// the rows of the colour get it (the same expression as a_smooth) and all others get zero.
@compute @workgroup_size(256)
fn a_zero_smooth(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    let r = ax[i];
    if (i < p.i0) {
        let xi = real(0);
        let res = u[r] - ei[2u * r] * xi - real(0);
        w[r] = xi + res * ei[2u * r + 1u];
    } else {
        w[r] = real(0);
    }
}

// The residual w = b - A x of the rows p.i0 .. p.i0 + p.n (one chunk of the level): b = u, x = v.
@compute @workgroup_size(256)
fn a_resid(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    let r = p.i0 + i;
    let xi = v[r];
    var s = real(0);
    let hi = start[r + 1u] - p.i1;
    for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
        s = s + val[k] * (v[col[k]] - xi);
    }
    w[r] = u[r] - ei[2u * r] * xi - s;
}

// The matrix product w = A u of the rows p.i0 .. p.i0 + p.n, in the form of the residual: the row's
// excess times u_r plus the sum of a_rc (u_c - u_r). A constant is then in the null space of a
// singular matrix to the last bit, which the plain form (diagonal times u_r plus the sum of a_rc u_c)
// in 32-bit numbers does not give.
@compute @workgroup_size(256)
fn a_spmv(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    let r = p.i0 + i;
    let xi = u[r];
    var s = real(0);
    let hi = start[r + 1u] - p.i1;
    for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
        s = s + val[k] * (u[col[k]] - xi);
    }
    w[r] = ei[2u * r] * xi + s;
}


// a_spmv with the partial sums of a dot product, as k_spmv_dot of kernels.wgsl: p.b1 = 1: u . w,
// 2: v . w, 3: w . w and v . w (the second sums from part[p.b2]).
@compute @workgroup_size(256)
fn a_spmv_dot(@builtin(global_invocation_id) g: vec3<u32>, @builtin(local_invocation_id) l: vec3<u32>,
              @builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    var a = real(0);
    var b = real(0);
    if (i < p.n && !off()) {
        let r = p.i0 + i;
        let xi = u[r];
        var s = real(0);
        let hi = start[r + 1u] - p.i1;
        for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
            s = s + val[k] * (u[col[k]] - xi);
        }
        let q = ei[2u * r] * xi + s;
        w[r] = q;
        if (p.b1 == 1u) {
            a = xi * q;
        } else if (p.b1 == 2u) {
            a = v[r] * q;
        } else {
            a = q * q;
            b = v[r] * q;
        }
    }
    let wgi = wid.x + wid.y * nw.x;
    sh[l.x] = a;
    sh2[l.x] = b;
    workgroupBarrier();
    for (var h = 128u; h > 0u; h = h >> 1u) {
        if (l.x < h) {
            sh[l.x] = sh[l.x] + sh[l.x + h];
            sh2[l.x] = sh2[l.x] + sh2[l.x + h];
        }
        workgroupBarrier();
    }
    if (l.x == 0u) {
        part[wgi] = sh[0];
        if (p.b1 == 3u) { part[p.b2 + wgi] = sh2[0]; }
    }
}

// Restriction of the residual: w[a] = the sum over the members r of aggregate a of
// (b - A x)[r], in the order of the members. ax = member starts, ay = members; b = u, x = v. The
// level's matrix is one window (p.i1 = its first entry).
@compute @workgroup_size(256)
fn a_restrict(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let a = gid(g, nw);
    if (a >= p.n || off()) { return; }
    var acc = real(0);
    for (var m = ax[a]; m < ax[a + 1u]; m = m + 1u) {
        let r = ay[m];
        let xi = v[r];
        var s = real(0);
        let hi = start[r + 1u] - p.i1;
        for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
            s = s + val[k] * (v[col[k]] - xi);
        }
        acc = acc + (u[r] - ei[2u * r] * xi - s);
    }
    w[a] = acc;
}

// The sum of v over the members of each aggregate (the restriction of a residual already made):
// w[a] = sum v[members of a]. ax = member starts, ay = members.
@compute @workgroup_size(256)
fn a_gather(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let a = gid(g, nw);
    if (a >= p.n || off()) { return; }
    var acc = real(0);
    for (var m = ax[a]; m < ax[a + 1u]; m = m + 1u) {
        acc = acc + v[ay[m]];
    }
    w[a] = acc;
}

// Prolongation: w[r] += u[aggregate of r], for the rows r = 0 .. p.n that are in an aggregate. ax = aggregates.
@compute @workgroup_size(256)
fn a_prolong(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let r = gid(g, nw);
    if (r >= p.n || off()) { return; }
    let a = ax[r];
    if (a != NONE) { w[r] = w[r] + u[a]; }
}

// The coarsest level: w = M u with the dense symmetric matrix M (the inverse of the level's matrix)
// of p.n rows in `val`. One workgroup per row: M is symmetric, so row i of M is column i and the
// workgroup reads it contiguously, 256 numbers at a time, and adds the partial sums in shared memory.
// The dispatch has p.n workgroups (in a grid when the device's row of workgroups is shorter).
@compute @workgroup_size(256)
fn a_dense(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) wid: vec3<u32>,
           @builtin(num_workgroups) nw: vec3<u32>) {
    let row = wid.x + wid.y * nw.x;
    var s = real(0);
    if (row < p.n && !off()) {
        for (var j = l.x; j < p.n; j = j + WG) {
            s = s + val[row * p.n + j] * u[j];
        }
    }
    sh[l.x] = s;
    workgroupBarrier();
    for (var h = 128u; h > 0u; h = h >> 1u) {
        if (l.x < h) { sh[l.x] = sh[l.x] + sh[l.x + h]; }
        workgroupBarrier();
    }
    if (l.x == 0u && row < p.n && !off()) { w[row] = sh[0]; }
}

// ---- the Chebyshev smoother (AmgSettings::smoother, see amg.rs)
//
// A step of the Chebyshev iteration on D^-1 A: d = cd d_old + cr D^-1 (b - A x), x_new = x + d. The matrix is read
// through the neighbours' values, so a step writes a second vector (x and x_new are two buffers that the cycle
// swaps) where a Gauss-Seidel sweep updates in place. The coefficients are f32 bit patterns in p.b0 (cd) and p.b1
// (cr); p.b2 != 0 stores d (the next step reads it), p.b3 != 0 reads the old d (`part`, the level's direction).

fn coef(bits: u32) -> real {
    return real(bitcast<f32>(bits));
}

// The first step from a zero start: d = cr D^-1 b, x_new = d. u = b, w = x_new, part = d (stored when p.b2 != 0).
@compute @workgroup_size(256)
fn a_cheb_zero(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    let dn = coef(p.b1) * (u[i] * ei[2u * i + 1u]);
    w[i] = dn;
    if (p.b2 != 0u) { part[i] = dn; }
}

// A step on the rows p.i0 .. p.i0 + p.n (one chunk of the level): u = b, v = x, w = x_new, part = d.
@compute @workgroup_size(256)
fn a_cheb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let i = gid(g, nw);
    if (i >= p.n || off()) { return; }
    let r = p.i0 + i;
    let xi = v[r];
    var s = real(0);
    let hi = start[r + 1u] - p.i1;
    for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
        s = s + val[k] * (v[col[k]] - xi);
    }
    let res = u[r] - ei[2u * r] * xi - s;
    var dn = coef(p.b1) * (res * ei[2u * r + 1u]);
    if (p.b3 != 0u) { dn = dn + coef(p.b0) * part[r]; }
    if (p.b2 != 0u) { part[r] = dn; }
    w[r] = xi + dn;
}

// The prolongation of the coarse correction and the first step after it (the step of a degree 1 smoother) in one
// dispatch, of a level in one chunk: the step works on x~ = v + P (coarse x), which is made where it is read (the
// row's own value and each neighbour's). u = b, v = x before the correction, w = x_new, part = the coarse x, ax =
// the aggregates. The numbers are those of a_prolong followed by a_cheb with p.b2 = p.b3 = 0.
@compute @workgroup_size(256)
fn a_prolong_cheb(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let r = gid(g, nw);
    if (r >= p.n || off()) { return; }
    var xi = v[r];
    let ar = ax[r];
    if (ar != NONE) { xi = xi + part[ar]; }
    var s = real(0);
    let hi = start[r + 1u] - p.i1;
    for (var k = start[r] - p.i1; k < hi; k = k + 1u) {
        let c = col[k];
        var xc = v[c];
        let ac = ax[c];
        if (ac != NONE) { xc = xc + part[ac]; }
        s = s + val[k] * (xc - xi);
    }
    let res = u[r] - ei[2u * r] * xi - s;
    let dn = coef(p.b1) * (res * ei[2u * r + 1u]);
    w[r] = xi + dn;
}
