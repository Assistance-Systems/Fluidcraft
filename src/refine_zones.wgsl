// SPDX-License-Identifier: AGPL-3.0-or-later
// What acts on the fluid of the two grid levels refine.wgsl couples, with the laws of law.wgsl. Levels hand
// each other the fluid's velocity; the populations have the one the fluid leaves with.

// per cell of the parent: 0 where nothing acts, else the place of its law + 1; and the child's
@group(0) @binding(12) var<storage, read> pzone: array<u32>;
@group(0) @binding(13) var<storage, read> plaws: array<array<f32, 16>>;
@group(0) @binding(14) var<storage, read> czone: array<u32>;
@group(0) @binding(15) var<storage, read> claws: array<array<f32, 16>>;

// the fluid's velocity in a cell whose populations have velocity v
fn parent_shown(idx: u32, v: vec3<real>) -> vec3<real> {
    let k = pzone[idx];
    if (k == 0u) { return v; }
    return law_velocity(law_of(plaws[k - 1u]), v, -1.0);
}

fn child_shown(idx: u32, v: vec3<real>) -> vec3<real> {
    let k = czone[idx];
    if (k == 0u) { return v; }
    return law_velocity(law_of(claws[k - 1u]), v, -1.0);
}

// the velocity of the populations of a cell whose fluid has velocity u
fn parent_after(idx: u32, u: vec3<real>) -> vec3<real> {
    let k = pzone[idx];
    if (k == 0u) { return u; }
    return law_after(law_of(plaws[k - 1u]), u);
}

fn child_after(idx: u32, u: vec3<real>) -> vec3<real> {
    let k = czone[idx];
    if (k == 0u) { return u; }
    return law_after(law_of(claws[k - 1u]), u);
}
