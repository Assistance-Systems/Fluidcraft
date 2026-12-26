// What the motion of the walls adds to the links of surface.wgsl, where they have other velocities in every step (the law of
// the wall, wall_law.wgsl). gpu/wall_law.rs puts `ramp_now` before this.

// where the velocity of the wall on the link is in `uv`, and what each component of it adds
struct Gain { at: u32, x: f32, y: f32, z: f32 }

@group(0) @binding(3) var<storage, read> uv: array<f32>;
@group(0) @binding(4) var<storage, read> gains: array<Gain>;
@group(0) @binding(5) var<storage, read> clock: array<u32>;

fn from_wall(k: u32) -> f32 {
    let g = gains[k];
    return ramp_now() * (g.x * uv[g.at] + g.y * uv[g.at + 1u] + g.z * uv[g.at + 2u]);
}

