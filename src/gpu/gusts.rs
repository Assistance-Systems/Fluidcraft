// SPDX-License-Identifier: AGPL-3.0-or-later
//! The gusts of a wind (`solver/gusts.rs`) on the GPU: before each step a pass writes the velocities of the links at the
//! faces the wind comes in through (`gusts.wgsl`).

use super::{entry, storage};
use crate::solver::Solver;
use wgpu::util::DeviceExt;

/// Cells a workgroup of `gusts.wgsl` takes.
const CELLS: u32 = 64;

/// The gusts at one face of the grid.
pub(crate) struct GustGpu {
    /// The step and the flow through the face, the gust before each cell, and the velocity of each link.
    passes: [(wgpu::ComputePipeline, wgpu::BindGroup, (u32, u32)); 3],
}

impl GustGpu {
    /// Those of `cpu`, whose links have their velocities in the buffer `uv`.
    pub fn new(device: &wgpu::Device, cpu: &Solver, uv: &wgpu::Buffer) -> Vec<GustGpu> {
        if cpu.gusts.is_empty() {
            return vec![];
        }
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gusts.wgsl"),
            source: wgpu::ShaderSource::Wgsl(format!("const Q: u32 = {}u;\n{}", cpu.lat.q, include_str!("../gusts.wgsl")).into()),
        });
        let pipe = |entry: &str| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(entry),
                layout: None,
                module: &module,
                entry_point: Some(entry),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let most = device.limits().max_compute_workgroups_per_dimension;
        cpu.gusts
            .iter()
            .map(|f| {
                let n = (f.cells.len() as u32).div_ceil(CELLS);
                let groups = (n.min(most), n.div_ceil(most));
                let head = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("gusts"),
                    contents: bytemuck::cast_slice(&[f.waves.len() as u32, f.cells.len() as u32, f.axis as u32, groups.0]),
                    usage: wgpu::BufferUsages::UNIFORM,
                });
                let none = wgpu::BufferUsages::empty();
                let waves = storage(device, "waves", bytemuck::cast_slice(&f.waves), none);
                let layers = storage(device, "waves by layer", bytemuck::cast_slice(&f.layers), none);
                let cells = storage(device, "gust cells", bytemuck::cast_slice(&f.cells), none);
                let links = storage(device, "gust links", bytemuck::cast_slice(&f.links), none);
                let now = storage(device, "gusts now", bytemuck::cast_slice(&[cpu.time as u32, 0, 0, 0]), none);
                let gust = storage(device, "gust", bytemuck::cast_slice(&vec![[0f32; 4]; f.cells.len()]), none);
                let pass = |name: &str, groups: (u32, u32), entries: &[wgpu::BindGroupEntry]| {
                    let p = pipe(name);
                    let bg = device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("gusts"), layout: &p.get_bind_group_layout(0), entries });
                    (p, bg, groups)
                };
                GustGpu {
                    passes: [
                        pass("next", (1, 1), &[entry(0, &head), entry(1, &waves), entry(5, &now)]),
                        pass("add_up", groups, &[entry(0, &head), entry(1, &waves), entry(2, &cells), entry(5, &now), entry(6, &gust), entry(7, &layers)]),
                        pass("blow", groups, &[entry(0, &head), entry(2, &cells), entry(3, &links), entry(4, uv), entry(6, &gust)]),
                    ],
                }
            })
            .collect()
    }

    /// The gusts of the step that `pass` takes after this.
    pub fn encode(&self, pass: &mut wgpu::ComputePass) {
        for (pipeline, group, (x, y)) in &self.passes {
            pass.set_pipeline(pipeline);
            pass.set_bind_group(0, group, &[]);
            pass.dispatch_workgroups(*x, *y, 1);
        }
    }
}
