// What comes in through the pressure outlets (simple::openings), after the operators of fv.wgsl.
//
// `cst` is the table of their faces: the cells behind them, each once (p.i1 of them), where the faces of each begin (one more), and
// the faces.

// The pressure on the outlets' faces: that outside, less what the speed of the fluid that comes in has taken of it, under-relaxed.
// sf; ia the flux; ib the pressure outside, face by face of the table; ic a gas's density on the boundary faces (p.i0 = 1, else not
// read); sc[0] the relaxation; oa the pressure's boundary values. One thread per face of the table.
@compute @workgroup_size(256)
fn k_breathe(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let f = cst[2u * p.i1 + 1u + k];
    let b = f - p.ni;
    var taken = real(0);
    if (ia[f] < real(0)) {
        let s = sf_at(f);
        let speed = -ia[f] / sqrt(dotv(s, s));
        taken = real(0.5) * speed * speed;
        if (p.i0 == 1u) { taken = taken * ic[b]; }
    }
    oa[b] = oa[b] + sc[0] * (ib[k] - taken - oa[b]);
}

// What comes in brings its own velocity into the cell behind, straight through the face, not that of the fluid there.
// sf; ia the flux that carries the momentum, ib the volume flux, ic the boundary values of the component p.i0; oa the source of its
// matrix. One thread per cell of the table.
@compute @workgroup_size(256)
fn k_inflow(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let k = gid(g, nw);
    if (k >= p.n) { return; }
    let c = cst[k];
    var s = oa[c];
    for (var j = cst[p.n + k]; j < cst[p.n + k + 1u]; j = j + 1u) {
        let f = cst[2u * p.n + 1u + j];
        if (ia[f] < real(0) && ib[f] < real(0)) {
            let a = sf_at(f);
            let u = ib[f] * sf_part(f, p.i0) / dotv(a, a);
            s = s - ia[f] * (u - ic[f - p.ni]);
        }
    }
    oa[c] = s;
}
