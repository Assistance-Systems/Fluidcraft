// The mean of the strain in the cells of the two levels that refine.wgsl couples, where the turbulence model counts the strain by
// what it has more than that (src/solver/eddies.rs).

const STEADY: bool = true;

// the extra viscosity of the damping layer and after it that mean, in the cells of the parent and in those of the child, as
// `eddies` in lbm.wgsl has them
@group(0) @binding(23) var<storage, read> peddies: array<f32>;
@group(0) @binding(24) var<storage, read_write> ceddies: array<f32>;

// |S| of such a mean: `size` in src/solver/eddies.rs
fn size_of(d: vec3<f32>, o: vec3<f32>) -> real {
    let a = vec3<real>(real(d.x), real(d.y), real(d.z));
    let b = vec3<real>(real(o.x), real(o.y), real(o.z));
    return sqrt(2.0 * dot(a, a) + 4.0 * dot(b, b));
}

fn parent_steady(cell: u32) -> real {
    let n = R.pn;
    let at = n + cell;
    return size_of(vec3<f32>(peddies[at], peddies[at + n], peddies[at + 2u * n]), vec3<f32>(peddies[at + 3u * n], peddies[at + 4u * n], peddies[at + 5u * n]));
}

fn child_steady(cell: u32) -> real {
    let n = R.cn;
    let at = n + cell;
    return size_of(vec3<f32>(ceddies[at], ceddies[at + n], ceddies[at + 2u * n]), vec3<f32>(ceddies[at + 3u * n], ceddies[at + 4u * n], ceddies[at + 5u * n]));
}

// give a cell of the child a mean of the size `size`: `sized` in src/solver/eddies.rs
fn set_child_steady(cell: u32, size: real) {
    for (var a = 1u; a < 7u; a++) { ceddies[R.cn * a + cell] = select(0.0, f32(0.5 * size), a == 4u); }
}
