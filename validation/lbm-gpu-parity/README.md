# GPU backend against CPU (`lbm-gpu-parity`)

Full write-up: [VALIDATION.md, section 5](../../VALIDATION.md#5-gpu-backend).

The DFG 2D-1 cylinder on 10 cells per D runs on the CPU and on the GPU (wgpu); the forces must
agree to single-precision round-off. The GPU run is skipped unless `--gpu` is given, so on a
machine without a GPU only the CPU run happens. In the cloud, lavapipe (mesa-vulkan-drivers)
serves as a software GPU.

`cargo xtask validate lbm-gpu-parity --gpu` (about 1 min).
