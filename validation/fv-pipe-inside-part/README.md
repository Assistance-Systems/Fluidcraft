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
* The grid study sets the mesh's base size, which the other sizes follow, to 2, 1.4 and 0.7 times the
  automatic one. The turbulent pipe keeps its 12 wall layers and its first cell of 21 µm (y⁺ about 1) on
  the last two. On cells twice the size the mesh goes over to wall functions by itself, with 6 layers from
  0.63 mm (y⁺ about 30).
* ρ = 1 kg/m³, 1 m/s normal to the inlet, 0 Pa at the outlet, steady. Laminar at Re 50 (200
  iterations, 500 in the grid study); k-ω SST at Re 10⁵ with 5 % turbulence at the inlet, the sublayer
  resolved (400 iterations, 600 on the finest mesh).
* The friction factor is the slope of a straight line through the pressure of the cells between 60 %
  of the length and half a diameter before the outlet.

## Results
Laminar, Re 50, against f = 1.28:

| Cells over the automatic size | Along the axes: cells | f | Off by | Askew: cells | f | Off by |
|---|---|---|---|---|---|---|
| 2 | 4 416 | 1.28599 | +0.47 % | 4 538 | 1.28992 | +0.78 % |
| 1.4 | 10 404 | 1.28293 | +0.23 % | 10 620 | 1.27959 | −0.03 % |
| 1 (automatic) | 28 416 | 1.28165 | +0.13 % | 29 168 | 1.28037 | +0.03 % |
| 0.7 | 68 544 | 1.28214 | +0.17 % | 70 737 | 1.28157 | +0.12 % |

The friction comes to within 0.2 % of the exact one and stays there. It need not go to zero: the bore is
drawn with 96 flat sides, whose smaller section alone adds 0.07 %, and the flow may still be settling a
little between 3.6 and 5.5 diameters from the inlet.

Turbulent, Re 10⁵, k-ω SST, against f = 0.017992 (a correlation good to about 5 %):

| Cells over the automatic size | Along the axes: cells | f | Off by | Askew: cells | f | Off by |
|---|---|---|---|---|---|---|
| 2 | 27 520 | 0.019019 | +5.7 % | 26 021 | 0.020819 | +15.7 % |
| 1.4 | 96 992 | 0.017294 | −3.9 % | 100 568 | 0.018949 | +5.3 % |
| 1 (automatic) | 235 520 | 0.017580 | −2.3 % | 215 536 | 0.018359 | +2.0 % |
| 0.7 | | | | 504 916 | 0.017978 | −0.1 % |

The turbulent friction needs the automatic mesh or a finer one: with cells twice the size, and wall
functions, it is 6 to 16 % too high. From there on the pipe that lies askew comes nearer with every finer
mesh. The numbers on cells 2 and 1.4 times the size, and the askew one on the automatic mesh, stand still after
900 iterations. The tests stop at 400: the pipe along the axes on the automatic mesh is from there, and the
askew one is then at 0.018309 (+1.8 %) and still moves by 2 % in 100 iterations. The finest mesh had 600
iterations, and its friction moved by 0.9 % over the last 100.

23 to 26 December 2026, 64-bit numbers on the CPU. With two threads the laminar runs on the automatic
mesh take about a minute each, the turbulent ones 25 (askew) and 43 minutes. The finest mesh took 76 minutes on
four threads of a busy computer. The flow of the pipe that
lies askew enters and leaves through cells the openings cut, and its wall cuts the octree's cubes at every
angle: that its friction is as near the reference as the straight pipe's is what the case is for.

## Tolerances
Laminar 1.5 % on the automatic mesh: the error of 16 cells across the pipe with margin. In the grid study
1 % on cells twice the size and 0.4 % on 1.4 and 0.7 times. Turbulent 3 % askew and 5 % along the axes, and
5 % on the finest mesh: the correlation is itself good to about 5 %, and 20 diameters are short of the
length a turbulent pipe needs to develop fully, which lowers the friction. The mesh's opening must let in
the flow of the pipe's own section within 0.5 % (1 % on cells twice the size).

## Known limitations
* The turbulent runs on cells 2 and 1.4 times the automatic size were made by hand and are not a part of
  the case.
* The inlet has one speed over its area, so the flow develops along the pipe. A periodic pair would
  give the fully developed flow in a short piece, but a region inside a part has none yet.
* The rough pipe and the laminar–turbulent transition are not part of the case.

## How to run
`cargo xtask validate fv-pipe-inside-part` (quick tier: the laminar pipes); `--tier standard` adds the
laminar grid study and the turbulent pipe askew, and `--tier full` the turbulent one along the axes and
the finest mesh. Directly:
`cargo test --release -p fluidcraft-api --test internal_flow -- --nocapture`, with
`--include-ignored` for the turbulent runs. Each prints its friction factor.

## Sources (clean-room)
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, sec. 3-3 (laminar pipe flow).
* B. S. Petukhov, "Heat transfer and friction in turbulent pipe flow with variable physical
  properties", *Advances in Heat Transfer* 6, 503–564, 1970 (the turbulent friction factor).
* F. P. Incropera & D. P. DeWitt, *Fundamentals of Heat and Mass Transfer*, chapter 8 (the hydraulic
  diameter; equations 8.19 and 8.21).
