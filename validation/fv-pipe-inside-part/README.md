# Pipe flow meshed inside an imported pipe (`fv-pipe-inside-part`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the whole path of a flow inside a part, from the file to the pressure drop: a pipe is
imported with its wall thickness, `region.set` puts the fluid inside it, the openings get lids that
become the velocity inlet and the pressure outlet, the automated mesh fills the bore with trimmed
hexahedra and prism layers at the sizes it picks itself, and the pressure-based finite-volume solver
runs. The pipe lies along the mesh's X axis, and askew to all three axes, where the wall and both
openings cut the octree's cubes at an angle. Users rely on this for the pressure drop of pipes,
ducts, valves and manifolds.

## Reference
Darcy's friction factor f = (−dp/dx) D / (½ ρ U²) of fully developed flow in a smooth round pipe of
diameter D at the mean speed U, with Re = U D / ν:

* laminar: f = 64 / Re, exact (Hagen–Poiseuille; F. M. White, *Viscous Fluid Flow*, 3rd ed.,
  McGraw-Hill, 2006, sec. 3-3);
* turbulent: f = (0.790 ln Re − 1.64)⁻² for 3000 < Re < 5·10⁶ (B. S. Petukhov, *Advances in Heat
  Transfer* 6, 503–564, 1970; equation 8.21 of F. P. Incropera & D. P. DeWitt, *Fundamentals of Heat
  and Mass Transfer*).

Kind: exact (laminar) and an experimental correlation (turbulent). No data files; the values in
reference.csv follow from the formulas above.

## Set-up
* A straight pipe with a bore of 0.1 m, drawn as a polygon of 96 sides, in a wall 0.01 m thick, 6
  diameters long (laminar) and 20 diameters (turbulent), written to an STL file and imported.
* Straight along +X, or turned 25° towards +Y and 10° towards +Z.
* `region.set {"domain": {"fluid": "inside"}}`; every size of the mesh is automatic: cells of D/16,
  8 across each opening, prism layers sized for the friction expected.
* ρ = 1 kg/m³, 1 m/s normal to the inlet, 0 Pa at the outlet, steady. Laminar at Re 50 (200
  iterations); k-ω SST at Re 10⁵ with 5 % turbulence at the inlet, the sublayer resolved (400
  iterations).
* The friction factor is the slope of a straight line through the pressure of the cells between 60 %
  of the length and half a diameter before the outlet.

## Results
| Run | Cells | f | Reference | Deviation |
|---|---|---|---|---|
| laminar, along the axes | 28 416 | 1.28165 | 1.28 | +0.13 % |
| laminar, askew | 29 168 | 1.28037 | 1.28 | +0.03 % |
| turbulent, along the axes | 235 520 | 0.017580 | 0.017992 | −2.3 % |
| turbulent, askew | 215 536 | 0.018309 | 0.017992 | +1.8 % |

23 December 2026, 64-bit numbers on the CPU. With two threads the laminar runs take about a minute
each, the turbulent ones 25 (askew) and 43 minutes. The flow of the pipe that lies askew enters and
leaves through cells the openings cut, and its wall cuts the octree's cubes at every angle: that its
friction is as near the reference as the straight pipe's is what the case is for. The two turbulent
runs lie on either side of the correlation, 4 % from one another, which is the scatter to expect
between meshes of this size.

## Tolerances
Laminar 1.5 %: the error of 16 cells across the pipe with margin. Turbulent 3 % askew and 5 % along
the axes: the correlation is itself good to about 5 %, and 20 diameters are short of the length a
turbulent pipe needs to develop fully, which lowers the friction. The mesh's opening must let in the
flow of the pipe's own section within 0.5 %.

## Known limitations
* Status not validated: one mesh for each run, no grid study yet.
* The inlet has one speed over its area, so the flow develops along the pipe. A periodic pair would
  give the fully developed flow in a short piece, but a region inside a part has none yet.
* The rough pipe and the laminar–turbulent transition are not part of the case.

## How to run
`cargo xtask validate fv-pipe-inside-part` (quick tier: the laminar pipes); `--tier standard` adds the
turbulent pipe askew and `--tier full` the one along the axes. Directly:
`cargo test --release -p fluidcraft-api --test internal_flow -- --nocapture`, with
`--include-ignored` for the turbulent runs. Each prints its friction factor.

## Sources (clean-room)
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, sec. 3-3 (laminar pipe flow).
* B. S. Petukhov, "Heat transfer and friction in turbulent pipe flow with variable physical
  properties", *Advances in Heat Transfer* 6, 503–564, 1970 (the turbulent friction factor).
* F. P. Incropera & D. P. DeWitt, *Fundamentals of Heat and Mass Transfer*, chapter 8 (the hydraulic
  diameter; equations 8.19 and 8.21).
