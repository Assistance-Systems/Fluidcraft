// What the sides of the domain slide with beside the cells of the two levels that refine.wgsl couples, where they take the
// friction of the law of the wall: wall_law.wgsl leaves it in the place of the population that stays.

// what a cell of the parent says of the flow (refine.wgsl), and that after it
const SAID: u32 = 19u;

// per cell its row in the table of the velocities of the links (no row: 2³² − 1), and that table
@group(0) @binding(19) var<storage, read> pbnd: array<u32>;
@group(0) @binding(20) var<storage, read> puv: array<f32>;
@group(0) @binding(21) var<storage, read> cbnd: array<u32>;
@group(0) @binding(22) var<storage, read> cuv: array<f32>;

fn parent_slide(idx: u32) -> vec3<real> {
    let row = pbnd[idx];
    if (row == 0xffffffffu) { return vec3<real>(0.0); }
    let o = row * Q * 3u;
    return vec3<real>(real(puv[o]), real(puv[o + 1u]), real(puv[o + 2u]));
}

fn child_slide(idx: u32) -> vec3<real> {
    let row = cbnd[idx];
    if (row == 0xffffffffu) { return vec3<real>(0.0); }
    let o = row * Q * 3u;
    return vec3<real>(real(cuv[o]), real(cuv[o + 1u]), real(cuv[o + 2u]));
}
