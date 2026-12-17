# Plane channel flow of a Bingham plastic (`fv-bingham-channel`)

**Status: verified.** Against the exact solution of a Bingham plastic in a plane channel the velocity is within 0.31 % of the plug speed over the middle half, the pressure gradient within 0.68 % (3.973 against 4 Pa/m) and the plug width exact, 0.5000 m (re-run 2026-12-17). Exact solution: no measurement is involved.


## Purpose
Checks a yield-stress fluid in the pressure-based finite-volume solver: the Papanastasiou
regularisation, the automatic regularisation exponent and viscosity bounds, the viscosity
evaluated on each face at the face's own shear rate (which keeps the edge of the plug sharp),
and the relaxation of a viscosity that changes by three orders of magnitude between the plug
and the walls.

## Reference
Exact solution of fully developed laminar flow of a Bingham plastic (τ = τ_y + μ_p γ̇ where
the fluid yields) between parallel plates 2H apart (Bird, Armstrong & Hassager 1987,
*Dynamics of Polymeric Liquids*, vol. 1, 2nd ed., ch. 4; Chhabra & Richardson 2008,
*Non-Newtonian Flow and Applied Rheology*, 2nd ed., ch. 3). With r = |y − H|:

* plug, r < y₀ = τ_y / G: u = U_p = G (H − y₀)² / (2 μ_p);
* outside: u = [G (H² − r²) − 2 τ_y (H − r)] / (2 μ_p).

Kind: exact. The regularised model approaches it as the exponent grows (Frigaard & Nouar
2005); at m = 1000/γ̇_y the difference is far below the discretisation error here.

## Set-up
Channel L = 2 m, 2H = 1 m, 16 × 32 cells (2D, one cell thick), τ_y = 1 Pa, μ_p = 0.5 Pa·s,
ρ = 1 kg/m³, G = 4 Pa/m, so the plug is half the channel wide and moves at 0.25 m/s. The inlet
gets the exact profile; outlet at p = 0; no-slip walls. Automatic regularisation (m = 500 s)
and bounds, viscosity and momentum relaxation 0.5, 1500 SIMPLEC iterations. The yield surface
lies on a face of the mesh. In Studio: a material with the viscosity model "Bingham plastic".

## Results
Velocity within 0.31 % of the plug speed over the middle half, G = 3.973 Pa/m against 4
(−0.68 %), plug width 0.5000 m against 0.5 m (cells whose stress μγ̇ stays below τ_y).

**On the GPU** (`fv/tests/gpu_non_newtonian.rs`, `the_bingham_channel_on_the_device`, software Vulkan with
64-bit numbers): the device's first six iterations equal the CPU's to 1.6e-12 in the velocity, 4.3e-11 in the pressure
and 1e-11 in the viscosity, and the case run to convergence on the device (1500 iterations) gives the same numbers:
velocity within 0.31 % of the plug speed, G = 3.9726 Pa/m (−0.68 %), plug width 0.5000 m.

## Tolerances
Asserted by the test: velocity within 1 %, G within 2 %, plug width within one cell. On a mesh
of 8 × 16 the velocity and G hold as well, but the cells next to a yield surface that lies on
a face count as yielded, so the plug looks two cells narrower; 16 × 32 shows it exactly.

## Known limitations
Status not-validated only because the case is new: the test compares with the exact solution
and passes, so it can become `verified` once reviewed. With cells eight times longer than they
are high, the pressure of the solver (Newtonian too) wiggles from column to column, so the mesh
keeps them at most four times longer.

## How to run
`cargo xtask validate fv-bingham-channel` (quick tier, a few seconds with optimisation).

## Sources (clean-room)
Bird, Armstrong & Hassager (1987), as above. Chhabra & Richardson (2008), as above.
Papanastasiou, T.C. (1987), Flows of materials with yield, *J. Rheol.* 31, 385–404.
Frigaard, I.A. & Nouar, C. (2005), On the usage of viscosity regularisation methods for
visco-plastic fluid flow computation, *J. Non-Newtonian Fluid Mech.* 127, 1–26.
