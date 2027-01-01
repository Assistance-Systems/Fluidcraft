<a href="README.md"><img src="site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Validation

Start with the [case catalogue](validation/README.md) to find a particular solver or flow.
The [summary table](#summary) gives the main results. The six examples below show how to
read them. A percentage is the signed difference from the named reference, divided by that
reference. A negative value means FluidCraft predicted less.

## Benchmark stories

### The cylinder that passed its drag check

The DFG cylinder sits 5 mm below the centre of a 410 mm channel. The small offset produces
very little lift. On the 2,808-cell mesh, the finite-volume solver gave a drag coefficient of
5.5790 against [FEATFLOW's 5.5795](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html).
The same run gave a lift coefficient of 0.00608 against
0.01062, a shortfall of 43%. Both results came from a converged solution.

The quick test checks drag and pressure drop to 0.5%. Both passed, although the pressure
drop of 0.11768 was just above the original paper's upper bound of 0.1176. Lift has no
pass criterion in that test. Increasing the number of faces on the cylinder from 60 to 122
brought the lift error down to +2.0%. With 248 faces it was −2.7%. Taking the smallest
error from those three runs would give a misleading impression of how well we know the lift.
[DFG 2D-1 data and rerun instructions](validation/fv-cylinder-2d1/README.md)

### Heat transfer improved with each refinement

Air rises along the hot side of a square cavity and falls along the cold side. At a Rayleigh
number of one million, the mean Nusselt number measures how much heat leaves the hot wall.
On a 40 × 40 mesh we got 8.9258 against [de Vahl Davis's 8.800](https://doi.org/10.1002/fld.1650030305). Doubling the resolution in
each direction gave 8.8495, then 8.8314. The error fell from 1.43% to 0.56% to 0.36%.
This is good evidence for heat transfer in a closed, laminar cavity. The next case shows
why we check turbulent mixing separately. [Heated cavity mesh study](validation/fv-heated-cavity/README.md)

### The plume moved further from the measurements

[Shabbir and George](https://ntrs.nasa.gov/citations/19930007195) measured how a rising
plume spreads as it draws in cooler fluid. Our
plume widened linearly with height, as theirs did. It was already too narrow on 54,000 cells.
With 128,000 cells the buoyancy half-width fell from 18% below the measured value to 22%
below it. The centreline buoyancy coefficient rose from 13.6 to 14.2 against 9.4 measured.

For an exhaust study this could give a hot spot that is too intense and covers too little
area. The next checks are the missing buoyancy terms in the SST turbulence equations and
the turbulent Prandtl number. Two meshes alone cannot isolate the cause.
[Plume measurements and model settings](validation/fv-buoyant-plume/README.md)

### The CPU and GPU agreed on a channel flow that was too fast

On a 48 × 64 × 48 grid, the first large eddy simulations gave bulk velocities of 24.0 on
the CPU and 24.2 on the GPU, in wall units. [Moser, Kim and Mansour's direct numerical
simulation](https://turbulence.oden.utexas.edu/MKM_1999.html) gives 17.54. The bounded
convection scheme was damping turbulent motion.
With plain central differencing on the same grid, the GPU run gave 17.07, just 2.7% low.

The mean speed tells only part of the story. At y⁺ = 5 the root mean square velocity
fluctuation normal to the wall was still 28% low. That estimate comes from one averaging
window of 25 time units. The corresponding full CPU run with the new scheme is still pending.
[Channel runs, sampling intervals and reference profiles](validation/fv-les-channel-retau395/README.md)

### The glass beads lifted too late

Pump liquid upwards through a bed of glass beads and the bed eventually lifts off the floor.
Once the beads were suspended, FluidCraft predicted the pressure drop to within 1.5% of
the bed's buoyant weight per unit area at 20–40 mm/s. A fit to six runs with the beads still
packed gave an estimated onset of 15.8 mm/s. Ergun's correlation predicts 5.2 mm/s.

In the current coupling, drag alone has to lift the beads. The pressure gradient should
carry part of that load. The case remains unvalidated because the onset of fluidisation
matters when choosing a flow rate.
[Fluidised bed force balance and onset](validation/dem-fluidised-bed/README.md)

### The car that kept its lift

The Ahmed body is a wind tunnel model shaped like a simple car. With its rear slant at 25° the
air follows the slant down and lifts the tail. At 35° it lets go at the edge of the roof, and
[Meile and others](https://www.akademiabaru.com/doc/CFDLV3_N1_P32_39.pdf) measured almost no
lift: a coefficient of 0.004, against 0.345 at 25°.

We put both in the wind tunnel template of version 0.13.0 and left the mesh as the program made it.
The drag coefficients were 0.295 and 0.284, 1.4% below and 1.9% above the measured ones. The lift
coefficients were 0.292 and 0.025. With half the base size they were 0.334 and 0.002.

Then we made the cells smaller still. At 25° the lift came within 0.4%. At 35° the air stayed
on the slant and gave a lift of 0.324, while the drag was only 2.9% high. The drag alone would
have let the wrong flow pass.

The program has changed since, and so has the mesh it makes. Now the air stays on the slant at 25° and lets go at 35°
on all three meshes. At 25° the program's own mesh gives 11% too little drag and 30% too little lift, and cells half
the size 3% and 19%. The template's ground has no friction, and the one in the wind tunnel stood still.
With such a ground and the smaller cells they are 3% and 6% low.
[Meshes, parts of the drag and how long to run](validation/fv-ahmed-body/README.md)

## Reading the results

**Verified** cases check the maths against exact, analytical or manufactured solutions.
**Validated** cases meet the stated tolerances for the quantities tested against published
references. **Partial** cases have gaps in coverage or agreement. **Not validated** includes
both pending comparisons and missed targets. A passing regression test can still describe
a known discrepancy.

Each [case folder](validation/README.md) names the reference data, sources and tolerances.
`cargo xtask validate` runs the quick checks. Use `--tier full` for the full suite and
follow the case instructions for additional example runs or finer grids. Some tests check
that a calculation runs or stays within its previous range. The case notes explain which
numbers can be compared directly with experiments and which come from other solvers.

Sections 1–7 cover the lattice Boltzmann solver: D3Q19 with TRT collision (Λ = 3/16) and the
incompressible equilibrium, in single precision, unless a section says otherwise. Curved walls
use interpolated bounce-back with exact wall distances. Forces come from momentum exchange.
Those runs were done on a 2-core cloud machine without a GPU, at 20–30 million lattice updates
per second, so the grids are kept modest. Their numbers come from `results/validation.jsonl`;
`python3 scripts/tables.py` regenerates those tables, and `python3 scripts/plot_validation.py`
redraws the charts.

![Grid convergence](results/convergence.png)

*Blue: FluidCraft. Dashed line: reference value. Grey band: the benchmark's accepted range for the cylinders, and ±3 % around the correlation for the sphere.*

## Summary

| Case | What it tests | Result on the finest grid |
|---|---|---|
| Plane Poiseuille flow | Wall placement, viscosity, pressure gradient | Exact to round-off with half-way walls. Arbitrary wall positions converge at second order |
| Cylinder, Re = 20 (DFG 2D-1) | Steady drag and lift on a curved body | C_D **−0.01 %**, C_L +0.33 % (40 cells per diameter) |
| Cylinder, Re = 100 (DFG 2D-2) | Unsteady vortex shedding | Strouhal number within **0.8 %**, peak C_D within 1.1 % |
| Sphere, Re = 100 | 3D drag, symmetry planes, STL import | C_D +2.9 % at 20 cells per diameter, converging toward the reference. STL mesh matches the analytic sphere within 0.1 % |
| GPU backend | Same results as the CPU | CPU and GPU agree to single-precision round-off (about 1e-7) |
| Square cylinder, Re = 22 000 (turbulent) | LES, vortex shedding | **Not validated yet.** The cumulant collision removes the grid-scale noise of TRT; on 10 cells per side C_D is −11 % and Strouhal +20 %, so the next step is a finer grid (see section 6) |
| Law of the wall, lattice Boltzmann solver | Friction on cells far larger than the layer beside the wall: turbulent channel, slanted walls and pipe at a friction Reynolds number of 2000 | Mean speed within 4 % with flat walls and 1 % with slanted ones (Lee & Moser), and within 3 % in the pipe (McKeon et al.). Walls that hold the fluid are 21 to 28 % off |
| Ahmed body, 25° slant, Re = 2.78·10⁶, lattice Boltzmann solver | A car-like body on 32 cells with the law of the wall | **Partial.** C_D 0.268 (measured 0.299), C_L 0.198 (measured 0.345) |
| Heated room, lattice Boltzmann solver | Heat along with the lattice's stream, and the lift it gives: air between a warm and a cold wall | Within **0.8 %** in a square room (de Vahl Davis) and 1.5 % in a cube (Tric et al.), at the Rayleigh numbers 10⁴ and 10⁵ |
| Gas in the wind over flat land, lattice Boltzmann solver | A leak near the ground 100 m up the wind of the masts, in gusts (Project Prairie Grass, run 57) | **Partial.** Mean height of the gas 3.8 m (measured 3.9). 10 to 39 % more than measured up to 10.5 m, and 34 to 40 % less at the plume's thin top. The grass took up some of the gas, and the run does not |
| Plume over a gas burner in still air, lattice Boltzmann solver | A fire of 57.5 kW on a burner of 0.30 m: the middle of the plume, 1.0 to 2.6 m up (McCaffrey 1979) | **Partial.** The plume is between 7 % too cold and 49 % too warm and rises between 18 % too slowly and 28 % too fast: it draws in too little air |
| Cumulant collision (D3Q27) | Same solver, collision for low viscosity | Cylinder Re = 20: C_D +2.1 % (10 cells), +0.36 % (20 cells). GPU and CPU agree to 3e-7 |
| Cylinder, Re = 20, finite-volume solver | SIMPLEC on Gmsh quadrilaterals | C_D +0.02 %, Δp −0.09 %, C_L −2.7 % (248 cylinder faces) |
| Cylinder, Re = 100, finite-volume solver | Transient (PIMPLE, BDF2) | max C_D 3.2218 and St 0.3006, both inside the benchmark band; max C_L −1.2 % below it (input h = D/20) |
| Lid-driven cavity, Re = 100, finite-volume solver | SIMPLEC against Ghia et al. | Centreline velocity within 0.005 of the reference on quads and polygons |
| Flat plate, finite-volume RANS (NASA TMR) | Turbulent skin friction with four RANS models and three wall treatments, against NASA's codes (k-ε, which TMR lacks, against TMR's SST and SA) | C_f at x = 0.97 with the sublayer resolved: k-ω SST −0.04 to −1.05 % (y+ 0.05 to 2; +1.4 % on the plate from the inlet), Spalart–Allmaras +0.3 to +2.3 %, realizable k-ε −1.3 to −3.4 %, Wilcox k-ω −0.6 to −2.8 %. First cell in the log layer (all y+, wall functions): SST +1.0 and +1.5 %, k-ε 0.0 to −2.4 %, k-ω +0.6 to +2.8 %, Spalart–Allmaras +0.7 to +0.9 %. In the buffer layer (first cell at y+ 3–10) up to +8 % for Spalart–Allmaras. k-ω SST validated since 2026-12-19 (the cell mean of its ω sources next to walls, section below); the other three partial |
| Backward-facing step, Re_H = 36 000, finite-volume solver | k-ω SST on separated flow: reattachment, C_f, C_p, velocity profiles (TMR case) | x_r/H 6.36 (coarse) to 6.40 (fine): 2.2–2.8 % short of CFL3D SST, 1.6–2.2 % past the experiment (CFL3D: 4.5 % past); C_f within 4 % of CFL3D on the attached walls (within 0.4 % ahead of the step) |
| Flat plate transition, ERCOFTAC T3A and T3A− (finite-volume RANS) | k-ω SST with Menter's γ transition model under decaying free-stream turbulence: transition against the measured places, skin friction against the station data (not shipped; the user fetches them) | T3A: transition ends at Re_x 2.6e5 (measured 2.7e5), starts 13 % late; turbulent C_f within 3 %, laminar C_f up to 12 % high. T3A−: starts 7 % early, then turns turbulent far quicker than measured. Partial |
| Ahmed body (a simple car) with slants of 25° and 35°, finite-volume RANS | The wind tunnel template and the automated mesh as they come, k-ω SST, against Meile et al. | Drag −1.4 and +1.9 %. Lift 15 % low at 25° (3 % with half the base size) and right at 35°, but on the finest mesh the flow stays on the 35° slant. **Partial** |
| Disc, half balls and cubes in the wind, finite-volume RANS | The same against Hoerner's handbook, with 2 and 5 lengths of room | With 5 lengths +2 to +7 %, and −23 % for half a ball with its round side first. With the template's 2 lengths a cube has 37 % too much drag. **Partial** |
| 6 m cube at Silsoe, finite-volume RANS | Wind over rough ground on a real building in real wind | Pressure on the front +7 %; suction 42 % too weak on the roof and 34 % on the back. **Partial** |
| Section NACA 0012, Re 6 million, finite-volume RANS | Lift and drag on the program's own mesh for a section, against Ladson (NASA) | Lift within 4.3 % up to 10°, drag −9 to +25 %. Stalls at 12°, in the tunnel after 17°. **Partial** |
| Heated cavity, Ra 10³–10⁶ (de Vahl Davis), finite-volume solver | Energy equation and Boussinesq buoyancy in natural convection | Mean Nusselt number +0.01 % (Ra 10³), +0.23 % (10⁴), +0.08 % (10⁵), +0.36 % (10⁶; +0.07 % against Le Quéré's spectral solution) |
| Heated flat plate, turbulent (Kays & Crawford), finite-volume solver | Turbulent heat transfer with k-ω SST, resolved sublayer and thermal wall function | Stanton number +3.4 to +9.5 % (resolved) and +0.7 to +5.5 % (wall function) against Kays & Crawford, Re_x 2.5·10⁶–7.5·10⁶ (+3 to +7 % and +1 to +3 % up to its range, 5·10⁶); wall function within 0.7 % of Reynolds' analogy |
| Heated plane channel, Re_Dh 2·10⁴–5·10⁵ (Gnielinski, Dittus–Boelter, Dean), finite-volume solver | Turbulent internal heat transfer and friction, resolved sublayer and thermal wall function | Fully developed Nu 0.0 to +5.7 % against Gnielinski (with the run's own f), −0.7 to +8.7 % against Dittus–Boelter; f −0.6 to +8.5 % against Dean (within 1 % with the sublayer resolved) |
| Round turbulent buoyant plume (Shabbir & George), finite-volume solver | Boussinesq buoyancy driving a free turbulent flow with k-ω SST | **Partial.** Self-similar, but too narrow: half-widths 14–22 % small, centreline buoyancy +45 to +51 %; finer mesh further off (SST lacks buoyancy terms) |
| Sod shock tube, density-based compressible solver | Shock, contact and rarefaction against the exact Riemann solution; four fluxes, three limiters | L1 error of ρ 0.0034 (HLLC, 200 cells) and 0.0018 (400 cells); star-region pressure within 0.01 % |
| Oblique shock on a 10° ramp at Mach 2, density-based solver | A steady attached shock against the θ-β-M relation | Wall pressure behind the shock +0.01 % (HLLC) and +0.02 % (HLLE) |
| Bow shock on a cylinder at Mach 3, density-based solver | A blunt body: detached shock and stagnation point | Stagnation pressure within 0.6 % and temperature within 0.2 % (HLLE, HLLC, AUSM+-up); stand-off +7.5 % from Billig's correlation on both grids. **Partial** |
| Heat flux at the stagnation point of a cylinder at Mach 3.5, density-based solver | Laminar thermal boundary layer against the stagnation-point similarity solution (Rudolph's nose, R = 5.5 cm) | −0.3 % with HLLC (−0.5 % on a finer mesh), +14 % with HLLE. A body ten times as large does not settle: its heat flux wanders ±3 % around the theory. **Partial** |
| Heated duct (Rayleigh flow), sound in a tube and Couette heating, pressure-based gas | Mass, momentum and energy of an ideal gas against exact solutions | Rayleigh-flow speed within 2.6·10⁻⁴ of the inlet speed at 80 cells (Mach 0.29; 6.6·10⁻⁴ from Mach 0.58 to 0.8); tube period +0.13 %; sound absorption +0.03 % |
| Converging nozzle, Mach 0.3 to 0.8, pressure-based gas | The isentropic area–Mach relation with a viscous wall | Mach number within 1.75 % (40 × 16 cells) and 0.42 % (80 × 24) |
| DFG cylinders at low Mach number, pressure-based gas | The gas against the incompressible solver and Schäfer & Turek | Drag and pressure difference equal to 10⁻⁶ at Mach 0.001, the vortex street to 10⁻⁴ at Mach 0.004; at Mach 0.06 and 0.2 the forces rise by the compressibility, as the square of the Mach number (+1 % and +12 % in drag) |
| Turbulent flat plate with k-ω SST and the gas, Mach 0.2 to 0.8 | Skin friction against the Turbulence Modeling Resource and van Driest II | −1.0 % of the Resource at Mach 0.2; −2.7, −2.8 and −3.1 % of van Driest II at Mach 0.2, 0.5 and 0.8. **Partial:** the two faster plates have no published value |
| Parts that turn, finite-volume solver: a disk in a casing, a stirred tank, a ship propeller, an axial fan, a wind turbine | Rotating zone (frozen rotor) and turning walls with k-ω SST against measured torque, thrust, power and pressure rise | At the design points: propeller thrust −2 %, torque +1 %; wind turbine power 0 %, thrust −3 %; disk −1.4 to +7.2 % at Re 1e6 to 1e7; fan pressure rise −19 to +21 % and power +1 to +8 % over its curve. **Partial**: the stirred tank's power is +3 % to −15 % as its blades get thinner, and the propeller's thrust falls too fast above its design point (see [rotating parts](#rotating-parts)) |
| Turbine of three blade rows, finite-volume solver | Rotating zone (frozen rotor) and two mixing planes with k-ω SST against the pressures and the flow NASA has published | At the design flow, on 237 636 cells: force round the axis on the rows −4, +4 and +2 %. **Partial**: the pressures round the airfoils are 0.25 or less off on average, where they range over 5 to 7 (see [the turbine](#rotating-parts-a-turbine-of-three-blade-rows-utrc)) |
| Initial conditions | Free stream and simplified-run initialisation | Same final C_D as starting from rest (within 1 %); the start-up transient drops from about 1 flow-through to about 0.15 with a simplified run costing about 1 % (section 7) |

## 1. Plane Poiseuille flow (exact solution)

This case is flow between two flat walls, driven by a velocity inlet and a pressure outlet. The
walls are placed either half-way between grid nodes (offset 0.5) or at arbitrary positions
(0.25 and 0.8), which exercises the interpolated bounce-back. The exact solution is
u(y) = 4U y(h − y)/h², with dp/dx = −8μU/h².

| channel width (cells) | wall offset | profile shape error | dp/dx error | raw profile error |
|---|---|---|---|---|
| 10 | 0.25 | 1.0796 % | -0.1879 % | 1.041 % |
| 10 | 0.5 | 0.0000 % | -0.0001 % | 0.492 % |
| 10 | 0.8 | 1.2583 % | -0.1504 % | 1.194 % |
| 20 | 0.25 | 0.2790 % | -0.0481 % | 0.269 % |
| 20 | 0.5 | 0.0001 % | -0.0002 % | 0.124 % |
| 20 | 0.8 | 0.3226 % | -0.0381 % | 0.314 % |

* **Half-way walls are exact.** The profile shape and the pressure gradient agree to
  single-precision round-off, as TRT with Λ = 3/16 promises.
* **Off-grid walls converge at second order.** The error drops by a factor of about 4 when
  the resolution doubles, which is the expected behaviour of linear interpolated bounce-back.
* The "raw profile" column includes the flow rate. The velocity inlet imposes its value on
  the lattice links, which gives a small flow-rate offset of order 1/h² (0.5 % at 10 cells,
  0.1 % at 20). It is negligible in the other cases.

## 2. Flow around a cylinder, Re = 20 (DFG benchmark 2D-1)

This is the steady case from Schäfer & Turek (1996): a cylinder of diameter 0.1 sitting
slightly off-centre in a 2.2 × 0.41 channel with a parabolic inflow. The reference values are
the high-accuracy results published with the FEATFLOW benchmark pages.

| cells per D | τ | C_D | error | C_L | error | Δp | error |
|---|---|---|---|---|---|---|---|
| 10 | 0.575 | 5.5823 | +0.05 % | 0.01142 | +7.53 % | 0.1096 | −6.78 % |
| 20 | 0.650 | 5.5826 | +0.06 % | 0.01061 | −0.09 % | 0.1139 | −3.07 % |
| 40 | 0.800 | 5.5788 | −0.01 % | 0.01065 | +0.33 % | 0.1157 | −1.53 % |
| reference | | 5.5795 | | 0.010619 | | 0.11752 | |

* **Drag is right on every grid**, within 0.06 %. Until 0.13.0 it converged from +0.63 % by +0.20 %
  to +0.02 %. Since then the inlet lets in the shear of an uneven flow and not only its speed, and
  the flow no longer adjusts on its first cells.
* **Lift is very small** (0.0106, a five-hundredth of the drag) and sensitive. It is within 0.4 % from 20
  cells per diameter on. On 10 cells it is 7.5 % high (0.0008, 0.01 % of the drag). With the inlet of
  0.13.0 it was 3 % low there.
* **Δp is sampled at the fluid nodes next to the surface**, not exactly on it, so it reads
  slightly low. The error halves with each refinement.

![Cylinder, Re = 20](results/cylinder_2d1_n40_speed.png)

## 3. Flow around a cylinder, Re = 100 (DFG benchmark 2D-2)

This is the same geometry with a faster inflow, which gives periodic vortex shedding. The
forces are recorded at every time step for 4 s, after 6 s of settling. The reference values
are the finest-level FEATFLOW results.

| cells per D | lattice u_max | τ | max C_D | error | max C_L | error | St | error |
|---|---|---|---|---|---|---|---|---|
| 20 | 0.075 | 0.530 | 3.3137 | +2.91 % | 0.9912 | +0.54 % | 0.2968 | −1.67 % |
| 40 | 0.075 | 0.560 | 3.2556 | +1.10 % | 1.0036 | +1.79 % | 0.2996 | −0.76 % |
| 20 | 0.0375 | 0.515 | 3.2932 | +2.27 % | 0.9683 | −1.78 % | 0.2981 | −1.24 % |
| reference | | | 3.2200 | | 0.9859 | | 0.3019 | |

* **The shedding frequency is right.** The Strouhal number is inside the benchmark band on
  every grid.
* **Peak drag converges** (+2.9 % → +1.1 %), but more slowly than in the steady case. At
  20 cells per diameter the result also depends on where the cylinder sits relative to the
  grid nodes: shifting the grid by half a cell changed peak C_D by about 2 %. Unsteady Re = 100 flow
  needs 40+ cells per diameter for 1–2 % accuracy.
* **Halving the lattice velocity (Mach number)** moves the drag and the Strouhal number by 0.6 % or
  less, so compressibility is not the limiting error. The lift moves by 2 %.
* Until 0.13.0 the drag was +4.3, +1.5 and +3.7 % on these three, the lift +2.4, +2.2 and +0.5 % and the
  Strouhal number −1.3, −0.7 and −0.8 %. The inlet has changed since (section 2).

![Vortex street, Re = 100](results/cylinder_2d2_n40_vorticity.png)
![Forces, Re = 100](results/cylinder_2d2_forces.png)

## 4. Sphere, Re = 100

This case is a sphere in uniform flow, the first fully 3D test. The wake is steady and
axisymmetric below Re ≈ 210, so the runs use a quarter of the domain with two symmetry
planes. The reference is the standard drag correlation of Schiller & Naumann (1933),
C_D = 24/Re · (1 + 0.15 Re^0.687) = 1.0917. Empirical correlations like this one are
accurate to a few percent.

| geometry | cells per D | inlet distance (D) | half-width (D) | τ | C_D | vs Schiller–Naumann |
|---|---|---|---|---|---|---|
| analytic | 12 | 6 | 4 | 0.518 | 1.1552 | +5.81 % |
| analytic | 12 | 9 | 4 | 0.518 | 1.1539 | +5.69 % |
| analytic | 16 | 6 | 4 | 0.524 | 1.1347 | +3.94 % |
| analytic | 20 | 6 | 4 | 0.530 | 1.1229 | +2.86 % |
| STL mesh | 16 | 6 | 4 | 0.524 | 1.1336 | +3.84 % |

Additional checks:

* **STL pipeline:** the sphere was written to a binary STL file (5120 triangles), read back,
  voxelised by ray parity and given wall distances by segment–triangle intersection. Its drag
  is within 0.1 % of the analytic sphere at the same resolution.
* **Symmetry planes:** a quarter domain and the full domain give the same drag to five digits
  (8 cells per diameter, Re = 50; `examples/symmetry_check.rs`).
* **Domain size:** moving the inlet from 3 to 6 diameters upstream lowered C_D by 1 %. Moving
  it from 6 to 9 diameters changed C_D by 0.1 %, so 6 is used. Widening the domain from 4 to
  6 diameters (half-width) changed C_D by 0.3 % (measured with the inlet at 3 diameters; see `results/domain_study_inlet3D/`).
* **Convergence:** the error falls from +5.8 % (12 cells per diameter) to +3.9 % (16) and +2.9 % (20),
  close to first order on these coarse grids. Richardson extrapolation from the three grids gives
  1.08–1.10, depending on whether order 1.1 (the observed rate) or 2 (the formal order) is assumed.
  That is within 1 % of the reference.

![Sphere, Re = 100](results/sphere_analytic_n20_up6_w4_speed.png)

## 5. GPU backend

The GPU kernel (`src/lbm.wgsl`) implements the same algorithm as the CPU solver. Two checks
were run on a software Vulkan driver (llvmpipe), since the build machine has no graphics card:

* **Step-by-step comparison** (`cargo run --release --features gpu --example gpu_check`): two
  small 3D cases run 400 steps on both backends. One case is laminar, with a sphere, symmetry
  planes, velocity faces, a pressure outlet and a start-up ramp. The other is LES, with a square
  prism, periodic span, free-slip walls and a sponge layer. Velocities agree to 4e-8 and 1e-7,
  and mean drag to 3e-7, which is single-precision round-off.
* **Benchmarks on the GPU path** (`validate … --gpu`):

| case | CPU | GPU |
|---|---|---|
| cylinder_2d1 (10 cells) C_D | 5.58226 | 5.58225 |
| cylinder_2d1 (10 cells) C_L | 0.011419 | 0.011420 |
| cylinder_2d1 (10 cells) delta_p | 0.109555 | 0.109555 |
| sphere_analytic (12 cells) C_D | 1.15516 | 1.15516 |

On the GPU, forces are summed per workgroup and accumulated over time steps with Kahan
summation. The constant 2w term of the momentum exchange is left out there, because it sums to
zero over a closed body and only costs precision. Speed on real graphics cards has not been
measured yet: run `cargo run --release --features gpu --example bench_gpu -- 128`.

## 6. Turbulent flow: square cylinder at Re = 22 000 (not validated yet)

This is the classic LES test case from Lyn et al. (1995) and the Rottach-Egern workshop
(Rodi et al. 1997). The experiment gives St = 0.133 ± 0.004 and C_D ≈ 2.1, where the drag was
inferred from the wake, with 7.1 % blockage. The run uses the workshop domain (inlet 4.5 D
upstream, outlet 14.5 D downstream, free-slip walls 6.5 D to each side, periodic span), with
Smagorinsky LES (C_s = 0.12), regularised collision and a sponge layer at the inlet and outlet.
To keep it affordable on 2 CPU cores, it uses 10 cells per side and a span of 1 D.

| cells per side | span (D) | C_s | τ | mean C_D | error | St | error | rms C_L |
|---|---|---|---|---|---|---|---|---|
| 10 | 1 | 0.12 | 0.50007 | 1.921 | -8.52 % | 0.166 | +24.90 % | 1.17 |
| experiment (Lyn et al.) | | | | ≈ 2.1 | | 0.133 ± 0.004 | | |

![Square cylinder, Re = 22 000](results/square_n10_vorticity.png)

**This result is not good enough yet.** Mean drag is 8.5 % low and the shedding frequency
25 % high. The vorticity picture shows why: besides the vortex street, the whole field carries
grid-scale (odd–even) velocity noise. `examples/noise_probe.rs` shows that this noise starts at
the body, spreads upstream and grows over time. With no body in the domain it does not appear.

The relaxation time here is τ = 0.50007, so grid-scale modes are almost undamped, and the
Smagorinsky model adds too little viscosity at small amplitudes to stop them. These variants
reduced the noise but did not remove it: TRT collision with Λ = 3/16, 1/4, 1/12 and
(τ − ½)/2, extra damping of the bulk stress, C_s up to 0.3, and a small viscosity floor.

### 6b. With the cumulant collision (D3Q27)

The cumulant collision of Geier et al. (2015) is available (`--cumulant`, or *Collision model*
under *Details* in the Solver panel of FluidCraft Studio). The deviatoric second-order cumulants
relax with the shear viscosity, the trace relaxes in one step, and every cumulant of order three
and higher is set to its equilibrium (zero). It runs on the CPU in double precision and on the
GPU in single precision, using deviations from the weights' central moments so that no step
subtracts two numbers close to 1.

**Grid-scale noise.** `examples/noise_probe.rs` measures the odd–even amplitude of u_y upstream
of the body (same set-up as above, C_s = 0.12):

| step | TRT | cumulant | cumulant, no LES model |
|---|---|---|---|
| 1000 | 3.9e-5 | 5.9e-6 | 5.8e-6 |
| 3000 | 4.9e-3 | 2.7e-6 | 3.2e-6 |
| 6000 | 1.7e-2 | 1.3e-6 | 1.2e-6 |

With TRT the noise grows by three orders of magnitude; with the cumulant collision it decays,
even without the Smagorinsky model.

![TRT vs cumulant, square cylinder at Re = 22 000](results/cumulant/square_trt_vs_cumulant.png)

**Forces** (10 cells per side, 4 D span, C_s = 0.12, τ = 0.50007):

| collision | mean C_D | error | St | error | rms C_L |
|---|---|---|---|---|---|
| TRT (1 D span) | 1.921 | −8.5 % | 0.166 | +24.9 % | 1.17 |
| cumulant | 1.870 | −11.0 % | 0.160 | +20.1 % | 1.08 |
| experiment (Lyn et al.) | ≈ 2.1 | | 0.133 ± 0.004 | | |

The flow field is now clean, but 10 cells per side is too coarse for the thin shear layers that
separate at the front corners, and the vortex street stays almost two-dimensional. That is a
resolution problem, not a stability one. Next:

1. **More cells:** 20–40 per side. On a CPU with 4 cores that takes about 10 hours; on a
   desktop GPU it should take minutes, so this run moves to a real GPU.
2. **A wall model**, so the boundary layer need not be resolved. The lattice has one now, the
   [law of the wall](docs/models/lattice-wall-law.md), but by itself only from a Reynolds number of
   500 000: at 22 000 much of the layer on the front of the square is laminar.
3. **Local grid refinement** around the body, which these runs do not use.

Laminar cases with the cumulant collision: the cylinder at Re = 20 gives C_D +2.08 % on 10 cells
and +0.36 % on 20 cells per diameter (TRT: +0.05 % and +0.06 %), and the sphere at Re = 100 on
12 cells gives +7.6 % (TRT: +5.8 %). TRT with its "magic" parameter places walls more exactly on
coarse grids, so it stays the default for laminar flow.

### 6c. With the law of the wall

From a Reynolds number of 500 000, or when *Wall treatment* in the physics says so, the lattice's walls take the friction of
[the law of the wall](docs/models/lattice-wall-law.md) instead of holding the fluid. Two cases check it:
[`lbm-wall-law`](validation/lbm-wall-law/README.md) and [`lbm-ahmed`](validation/lbm-ahmed/README.md).

**Between walls and in a pipe.** A push holds the friction at a friction Reynolds number of 2000, so the mean speed is the
answer. There are 8 cells from the wall to the middle, and 12 in the pipe. The layer in which the fluid sticks to the wall is a
50th of a cell. The rough pipe has sand on its wall, a 60th of the radius high, and a friction Reynolds number of 10 000.

| flow | collision | mean speed over u_τ | error | friction | walls that hold the fluid |
|---|---|---|---|---|---|
| between flat walls | TRT | 21.63 | −0.7 % | +1.5 % | +61.6 % |
| | cumulant | 20.91 | −4.1 % | +8.7 % | +92.1 % |
| between walls that rise 1 cell on 2 | TRT | 21.86 | +0.3 % | −0.6 % | |
| | cumulant | 21.60 | −0.9 % | +1.8 % | |
| all eddies simulated (Lee & Moser 2015) | | 21.80 | | | |
| in a round pipe | TRT | 20.31 | −1.5 % | +3.0 % | +89 % (8 cells to the middle) |
| | cumulant | 20.16 | −2.2 % | +4.5 % | |
| measured (McKeon et al. 2005) | | 20.61 | | | |
| in a rough pipe | TRT | 14.76 | −1.5 % | +3.0 % | |
| | cumulant | 14.36 | −4.1 % | +8.8 % | |
| measured (Nikuradse 1933) | | 14.98 | | | |

**The Ahmed body** with a slant of 25°, on 32 cells across it:

| | measured | law of the wall | walls that hold the air |
|---|---|---|---|
| C_D | 0.299 (Meile et al. 2011) | 0.268 | 0.715 |
| of it nose, slant, base and friction | 0.020, 0.140, 0.070, 0.055 (Ahmed et al. 1984) | 0.084, 0.094, 0.059, 0.030 | 0.552, 0.045, 0.065, 0.052 |
| C_L | 0.345 (Meile et al. 2011) | 0.198 | 0.303 |

The drag is near in part because errors cancel. The nose feels too much, since the air loses some of its speed to the
turbulence model on its way round the edges, and the slant, the base and the friction on the long sides are too weak. The lift is 43 %
too low: the vortices that pull at the slant are only a few cells wide.

With a slant of 35° the run is wrong: C_D 0.300 where 0.279 is measured, and C_L 0.327 where 0.004 is. The air leaves the real
body at the edge before the slant, and in the run it stays on it. On 32 cells the lattice does not tell which of the two happens.

### 6d. Smoke, gas and heat

The lattice's stream takes [smoke, gas and heat](docs/models/lattice-gas.md) along. In a closed room with a lid that stirs it, a
cloud has lost less than 10⁻¹³ of itself after 1 500 steps, and heat goes through a layer of still air as it should to eight
digits (`tests/carried.rs`). Three cases hold the solver against others and against measurements:
[`lbm-heated-cavity`](validation/lbm-heated-cavity/README.md), [`lbm-prairie-grass`](validation/lbm-prairie-grass/README.md) and
[`lbm-fire-mccaffrey-plume`](validation/lbm-fire-mccaffrey-plume/README.md).

**Air between a warm wall and a cold one.** The warm air rises along the one wall and sinks along the other, and takes heat
across. The Nusselt number is how many times more that is than still air would let through:

| room | Rayleigh number | cells between the walls | collision | Nusselt number | right | error |
|---|---|---|---|---|---|---|
| square | 10⁴ | 32 | TRT | 2.241 | 2.243 (de Vahl Davis 1983) | −0.1 % |
| | 10⁴ | 32 | cumulant | 2.226 | 2.243 | −0.8 % |
| | 10⁵ | 48 | TRT | 4.528 | 4.519 | +0.2 % |
| cube | 10⁴ | 32 | TRT | 2.046 | 2.054 (Tric et al. 2000) | −0.4 % |
| | 10⁴ | 32 | cumulant | 2.030 | 2.054 | −1.2 % |
| | 10⁵ | 48 | TRT | 4.351 | 4.337 | +0.3 % |
| | 10⁵ | 48 | cumulant | 4.272 | 4.337 | −1.5 % |

**Gas in the wind over flat land.** Sulphur dioxide was let out half a metre over mown grass, and measured on masts 100 m down the
wind (Project Prairie Grass, run 57; Barad 1958). The lattice has the wind with its gusts on cells of 1 m:

| height | 0.5 m | 1.0 m | 1.5 m | 2.5 m | 4.5 m | 7.5 m | 10.5 m | 13.5 m | 17.5 m |
|---|---|---|---|---|---|---|---|---|---|
| gas on the lattice, over the measured | 1.10 | 1.11 | 1.13 | 1.23 | 1.30 | 1.39 | 1.09 | 0.66 | 0.60 |

The gas is 3.8 m over the ground on the mean, and 3.9 m was measured. The grass had taken up a tenth or so of the gas in the field, and
takes up nothing in the run, so 1.1 is right near the ground. There is too much gas in the middle of the plume and too little at
its thin top. Cells of 2 m are too large for this: a quarter too little gas at the ground, and up to twice too much 5 to 11 m up.

**The plume over a gas burner.** Natural gas burned on a square burner of 0.30 m in still air, with 57.5 kW (McCaffrey 1979). On
the lattice the fire gives its heat evenly up to the height of the flames, 0.84 m, on cells of 3.75 cm: an eighth of the length
D* that a plume is measured by, and once more on cells of 3 cm. The middle of the plume over the flames, as a mean over fifteen
seconds:

| height over the burner | 1.0 m | 1.4 m | 1.8 m | 2.2 m | 2.6 m |
|---|---|---|---|---|---|
| warmer than the air, measured | 337 K | 190 K | 125 K | 89 K | 68 K |
| on cells of 3.75 cm | 427 K | 274 K | 174 K | 108 K | 72 K |
| on cells of 3 cm | 402 K | 283 K | 171 K | 95 K | 63 K |
| rises at, measured | 4.27 m/s | 3.80 m/s | 3.49 m/s | 3.26 m/s | 3.09 m/s |
| on cells of 3.75 cm | 5.00 m/s | 4.86 m/s | 4.21 m/s | 3.44 m/s | 2.89 m/s |
| on cells of 3 cm | 4.44 m/s | 4.52 m/s | 3.91 m/s | 2.98 m/s | 2.52 m/s |

The heat that goes up is right, but the plume is between 7 % too cold and 49 % too warm, and rises between 18 % too slowly and
28 % too fast: it draws in too little air on its way up. It leaves the flames with a smooth edge and starts to swell and to mix
about a metre up, about once a second, where a real one does so from the flames on, three times a second.

## 7. Initial conditions: start-up transient

Not a validation against reference data but a check of what the initial field buys. The
sphere from `examples/demo/sphere.stl` (scale 0.001, 10 m/s air, Re = 667) runs with the
cumulant collision, 16 cells across, 3 flow-throughs, once for each initial-condition mode:

```sh
fluidcraft tunnel examples/demo/sphere.stl --scale 0.001 --cells 16 --passes 3 --cumulant --init rest
fluidcraft tunnel examples/demo/sphere.stl --scale 0.001 --cells 16 --passes 3 --cumulant --init freestream
fluidcraft tunnel examples/demo/sphere.stl --scale 0.001 --cells 16 --passes 3 --cumulant --init precursor
```

![C_D start-up for the three modes](results/init/sphere_init_cd.png)

| Mode | Start-up of C_D | C_D, mean of last quarter | Extra cost |
|---|---|---|---|
| At rest, inlet ramped (before 0.3) | Overshoots to 1.58, within 5 % of the final level after about 1 flow-through | 0.734 | none |
| Free stream | One impulsive spike (2.7) in the first report, within 5 % after about 0.3 flow-throughs | 0.740 | none |
| Simplified run first (TRT, laminar, Re capped at 120, 8 cells across, 1 flow-through) | No spike; within 5 % from the second report (0.15 flow-throughs) | 0.734 | 2.5 s (about 1 % of the full run) |

All three end at the same C_D within 1 %, so the initial field changes how fast the run
settles, not where it settles. The slow drift from 0.69 to 0.75 over the second half is the
wake developing and shows in all three. CSV files and logs: `results/init/`. Run on a 4-core
cloud machine without a GPU.

## Known limitations

* **3D bodies need resolution.** At Re = 100, the sphere needs 20+ cells per diameter to get
  within a few percent, so detailed parts need many cells. Local grid refinement and the GPU
  backend (section 5) are there to bring the cost down; their speed-up is not measured here.
* **Turbulent flow round bodies is not validated yet in the lattice Boltzmann solver** (section 6).
  The LES mode switches on automatically in `tunnel` when the grid is too coarse for the Reynolds
  number. It runs without blowing up, but it develops grid-scale noise near bodies. A sphere at Re = 1000 on 16 cells per
  diameter gives C_D ≈ 0.75, against about 0.44 from standard correlations. Treat high-Re numbers
  as qualitative. The cumulant collision (section 6b) removes the grid-scale noise, but its
  turbulent results are not validated yet either. With the law of the wall (section 6c) the
  friction between walls and in pipes is right, and the drag of a car-like body is 10 % too low, but
  the parts of that drag are not right, and its lift is 43 % too low. The next validation target is
  the lift curve of the NACA 0012 airfoil, which the finite-volume solver already runs
  ([bodies in the wind](#bodies-in-the-wind-on-the-automated-mesh)).
* **The boundaries reflect sound.** Velocity inlets and the pressure outlet reflect pressure
  waves, so forces carry a slowly decaying acoustic ripple after start-up. The sphere runs
  therefore average C_D over 500-step blocks before testing for convergence.

## References

* G. Chesshire, W. D. Henshaw (1990), *Composite overlapping meshes for the solution of partial
  differential equations*, J. Comput. Phys. 90, 1–64 (interpolation order on overset grids).
* Y. Lee, J. D. Baeder (2003), *Implicit hole cutting – a new approach to overset grid
  connectivity*, AIAA 2003-4128 (cell priority by resolution).
* M. Schäfer, S. Turek (1996), *Benchmark computations of laminar flow around a cylinder*,
  Notes on Numerical Fluid Mechanics 52.
* FEATFLOW benchmark pages (TU Dortmund): DFG flow around cylinder, 2D-1 and 2D-2 reference
  values.
* L. Schiller, A. Naumann (1933), standard sphere drag correlation.
* D. A. Lyn, S. Einav, W. Rodi, J.-H. Park (1995), square cylinder at Re = 22 000; ERCOFTAC
  knowledge base, test case UFR 2-02.
* W. Rodi, J. H. Ferziger, M. Breuer, M. Pourquié (1997), LES workshop test cases.
* M. Bouzidi, M. Firdaouss, P. Lallemand (2001), interpolated bounce-back.
* I. Ginzburg et al., two-relaxation-time (TRT) collision and the Λ = 3/16 "magic" parameter.
* M. Geier, M. Schönherr, A. Pasquali, M. Krafczyk (2015), *The cumulant lattice Boltzmann
  equation in three dimensions: theory and validation*, Computers & Mathematics with
  Applications 70.
* X. He, L.-S. Luo (1997), incompressible lattice Boltzmann model.
* J. Latt et al. (2008), regularised boundary conditions.


## Finite-volume solver: verification of the discretisation

The finite-volume solver is first verified with manufactured solutions:
an exact solution φ = sin(2x + 0.5)·cos(1.5y + 0.3)·e^(0.7z) is chosen, the matching source
term is added, and the L2 error is measured on three meshes, each with twice the cells per
direction of the one before. `cargo test --release -p fluidcraft-fv -- --nocapture` prints this table.

| Equation | Mesh | Error, coarse → medium → fine | Order (finest pair) |
|---|---|---|---|
| Diffusion | hexahedra | 4.54e-3 → 1.15e-3 → 2.90e-4 | 1.99 |
| Diffusion | hexahedra, distorted 30 % | 4.74e-3 → 1.21e-3 → 3.05e-4 | 1.98 |
| Diffusion | tetrahedra | 3.39e-3 → 9.68e-4 → 2.56e-4 | 1.92 |
| Diffusion | tetrahedra, distorted 30 % | 3.39e-3 → 1.03e-3 → 2.73e-4 | 1.91 |
| Diffusion | triangular prisms, distorted 30 % | 2.66e-3 → 7.32e-4 → 2.02e-4 | 1.86 |
| Diffusion | polyhedra (10 faces) | 6.50e-3 → 2.15e-3 → 5.61e-4 | 1.94 |
| Diffusion | polyhedra, distorted 30 % | 6.48e-3 → 2.20e-3 → 5.77e-4 | 1.93 |
| Convection–diffusion, linear upwind | hexahedra | 5.80e-3 → 1.05e-3 → 2.39e-4 | 2.13 |
| Convection–diffusion, linear upwind | hexahedra, distorted 30 % | 6.07e-3 → 1.11e-3 → 2.75e-4 | 2.02 |
| Convection–diffusion, linear upwind | tetrahedra | 3.46e-3 → 8.23e-4 → 2.07e-4 | 1.99 |
| Convection–diffusion, linear upwind | triangular prisms | 3.01e-3 → 5.75e-4 → 1.58e-4 | 1.86 |
| Convection–diffusion, linear upwind | polyhedra, distorted 30 % | 1.97e-2 → 5.30e-3 → 1.07e-3 | 2.31 |
| Diffusion, 2D (empty front and back) | quadrilaterals, distorted 30 % | 6.68e-4 → 1.70e-4 (16 → 32 cells) | 1.97 |
| Diffusion, zero-gradient wall | hexahedra, distorted 20 % | 2.57e-3 → 8.23e-4 → 2.24e-4 | 1.88 |

Coarse meshes: hexahedra and polyhedra 6³ cells (polyhedra are pairs of those), tetrahedra
6 × 5³. The diffusion term uses the over-relaxed non-orthogonal correction, gradients are
weighted least squares (exact for linear fields on every mesh tested), and convection uses
linear upwind as a deferred correction on an upwind matrix.

## Finite-volume solver: laminar flow with SIMPLEC

SIMPLEC with Rhie–Chow face fluxes, linear upwind convection, least-squares gradients and
skewness-corrected face interpolation (exact for linear fields on any mesh).
`cargo test --release -p fluidcraft-fv --test simple -- --nocapture` prints these numbers.

**Plane Poiseuille flow**, 2D channel L = 2, H = 1, parabolic inlet, ν = 0.1 (Re = 10), mesh
16 × 8 and 32 × 16 cells. The pressure gradient is fitted in the middle half of the channel.

| Mesh | L2 velocity error | Order | dp/dx error |
|---|---|---|---|
| quadrilaterals | 6.53e-3 → 1.71e-3 | 1.94 | −2.2 % → −0.59 % |
| quadrilaterals, distorted 30 % | 6.46e-3 → 1.75e-3 | 1.88 | −2.2 % → −0.61 % |
| polygons (joined pairs) | 7.33e-3 → 1.90e-3 | 1.95 | −4.4 % → −0.55 % |
| polygons, distorted 30 % | 7.30e-3 → 1.95e-3 | 1.90 | −4.3 % → −0.58 % |
| triangles (prisms in 2D) | 1.03e-2 → 2.89e-3 | 1.84 | −0.7 % → +1.5 % |

**Lid-driven cavity, Re = 100**, compared with Ghia, Ghia & Shin (1982), u on the vertical
centreline at their 15 interior points:

| Mesh | Largest deviation from Ghia (lid speed = 1) |
|---|---|
| 64 × 64 quadrilaterals | 0.0046 |
| 48 × 48 polygons | 0.0049 |
| 48 × 48 cells split into triangles | 0.0199 |

Ghia's own values are given to about 1 %, so the quadrilateral and polygon results agree
within the accuracy of the reference.

**Known limitation:** on triangular cells the velocity converges at second order, but the
pressure gradient in the core of the channel is off by 1–2 % and does not converge with the
mesh. The wall shear force does converge (0.1577 → 0.1600 → 0.1604, exact 0.16), so the
error sits in the pressure gradient that the momentum equation sees. Imported tetrahedral
meshes are affected until this is fixed; the hex-dominant mesher produces mostly hexahedra and
prism layers, which are not affected.

**Cylinder, Re = 20 (DFG 2D-1)** uses the geometry of section 2 with the finite-volume
solver. The quick test runs the 2,808-cell mesh and checks drag and pressure drop to 0.5%.
The [mesh study](validation/fv-cylinder-2d1/README.md) uses the same SIMPLEC settings
for every grid. The [CSV file](validation/fv-cylinder-2d1/mesh-study.csv) includes the
iteration counts and errors before rounding for this table.

| Input h | Cells | Cylinder faces | C_D | error | C_L | error | Δp | error |
|---|---|---|---|---|---|---|---|---|
| 0.01 (D/10) | 2 808 | 60 | 5.5790 | −0.01 % | 0.00608 | −42.7 % | 0.11768 | +0.14 % |
| 0.005 (D/20) | 11 119 | 122 | 5.5767 | −0.05 % | 0.01084 | +2.0 % | 0.11732 | −0.17 % |
| 0.0025 (D/40) | 42 576 | 248 | 5.5808 | +0.02 % | 0.01034 | −2.7 % | 0.11741 | −0.09 % |
| reference | | | 5.5795 | | 0.010619 | | 0.11752 | |

We repeated the study on 19 December 2026 using the solver from commit
[`5de34c4a`](https://github.com/Assistance-Systems/fluidcraft/commit/5de34c4a413ff4441c16768dc78e2de52b0bbfe4).
The earlier table mixed runs from November and December. It also counted the requested
Gmsh nodes before subdivision. For example, 31 nodes give 30 segments, which Gmsh divides
into 60 faces. The face counts above come directly from the imported cylinder patch.

The small drag error on the first mesh did not carry over to lift. At the next refinement
the lift crossed the reference and drag moved slightly further away. The finest mesh gave
a lift error of −2.7%, slightly larger in magnitude than the middle grid’s +2.0%. These three
results do not establish monotonic convergence of the lift. The finite-volume
pressure probes extrapolate to the wall using the local gradient. The lattice Boltzmann
case in section 2 samples adjacent fluid nodes. The two discretisations have different
wall spacing and probe locations, so their nominal grid sizes cannot be compared directly.

**Cylinder, Re = 100 (DFG 2D-2)** with the transient solver: BDF2 in time, SIMPLEC outer
iterations inside each step until the residuals drop below 1e-5 (about 10 per step), started
from rest and run to t = 8 s. Values are taken over the last third of the run.
`cargo run --release -p fluidcraft-fv --example dfg2d2 -- mesh.msh dt t_end forces.csv`. The
suite reruns the coarse mesh as the case `fv-cylinder-2d2` (standard tier, about 4 minutes:
peak drag within 1 %, peak lift within 5 %, Strouhal number within 3 %).

| Input h and cell count | Δt | Courant number (max) | max C_D | max C_L | St |
|---|---|---|---|---|---|
| 0.01 (D/10), 2 808 cells | 0.01 | 4.8 | 3.2209 | 0.9511 | 0.2951 |
| 0.005 (D/20), 11 119 cells | 0.005 | about 5 | 3.2218 | 0.9782 | 0.3006 |
| Schäfer & Turek (1996) band | | | 3.22–3.24 | 0.99–1.01 | 0.295–0.305 |

The D/10 row was measured again on 2026-12-03 (max C_D read 3.2065 and max C_L 0.9502 on
2026-11-28); the D/20 row is the example run of 2026-11-28.

At D/20 the peak drag and the Strouhal number are inside the benchmark band and the peak
lift is 1.2 % below it, on a mesh with a quarter of the cells per diameter the LBM solver
needs for similar accuracy (section 3). The outer iterations make Courant numbers around 5
stable, so the time step is set by accuracy (about 60 steps per shedding period here), not
by stability.

The time schemes are checked on their own with the heat equation (test
`time_schemes_have_their_order`): Euler converges at order 1.07 and BDF2 at 2.09. A further
test starts the transient solver from the steady 2D-1 solution and checks that it stays
there (drag changes by 2.5e-4 at Courant numbers up to 4.8).

### Symmetry planes and slip walls

A fluid that comes up to a symmetry plane is slowed by its own friction, and what flows along the plane is not. Until 2026-12-25 the solvers
gave the friction to both. That hardly shows in fast flow, where friction is small, and it counts in slow or viscous flow. The check is
Kovasznay's flow behind a grid (1948), an exact solution of the steady Navier–Stokes equations with two symmetry planes in it: the errors with
symmetry planes (or slip walls) there against the errors with the exact velocities given there. Central differences, 96 × 32 cells:

| Reynolds number | Error (rms) of | Exact velocities given | Symmetry planes, before | Now |
|---|---|---|---|---|
| 20 | the speed across the stream | 3.5e-4 | 5.3e-3 | 3.1e-4 |
| 20 | the pressure | 5.5e-3 | 2.5e-2 | 5.5e-3 |
| 1 | the speed across the stream | 1.9e-3 | 7.7e-2 | 2.0e-3 |

A slip wall gives what a symmetry plane gives, and the stream along y what the stream along x gives, to 1e-7. (Slip walls that faced along x did
not settle before.) A vortex between slip walls that only friction slows down has 0.3691 of its speed left with one fluid, 0.3705 with a free
surface and 0.3697 with two fluids (0.331 before), whichever way it lies. Exact is 0.3679, and 0.3690 is right on these 16 × 16 cells.
The tests are in `fv/tests/symmetry_planes.rs`.

### Outlets that let nothing back in

An outlet that prevents backflow closes the faces the fluid would come in through. Up to 0.13.0 a closed face let nothing pass and still had the
pressure outside, which pushed the fluid in the cell behind it away. It is a wall now that the flow slides along, with the pressure of the fluid
behind it, and it opens when that is stronger than the one outside. Tests: `fv/tests/closed_outlets.rs`.

| | Right | Up to 0.13.0 | Now |
|---|---|---|---|
| A channel with an opening in its roof and 2.4 Pa outside it, Re 20 | a slip wall there | lost | 3e-4 m/s from the flow along a slip wall in the mean |
| Air of 600 K in a chimney of 1 m, 5.0 m²/s² outside its top (its draught is 4.9) | at rest | 25 m/s | below 1e-6 m/s |
| The same with 4.8 m²/s² | it flows | | it flows |
| A gas at rest in time, 0.6 bar more outside than inside | at rest | lost | 1e-8 m/s |
| Air blown at 5 m/s into a tube of 1 m until its outlet opens against 0.6 bar | after 67.2 ms | lost in the first step | after 67.5 ms, at most 9.1 m/s |

In the cell at the corner where the roof ends and the opening begins, the closed outlet and the slip wall are 0.06, 0.05 and 0.04 m/s apart with
80, 160 and 320 cells along the channel: a closed face takes the pressure of the cell behind it, a slip wall one that follows the slope there.

### k-ω SST: zero-pressure-gradient flat plate

The NASA Turbulence Modeling Resource (TMR) flat plate at Re = 5 million per unit length,
run incompressible with TMR's free stream (k = 9e-9 a², ω = 1e-6 a²/ν at M = 0.2, so
ν_t/ν = 0.009). The model is SST-2003 in low-Reynolds form (ω = 6ν/(β₁y²) in the wall cells).
The reference is TMR's incompressible SST set: C_f = 0.0027174 at x = 0.97 from FUN3D on the
finest grid (545 × 385 points), with SC/Tetra and GHOST within 0.4 % of it on the same grid.
Two layouts: the plate starting at the inlet (a block mesh), and TMR's own, with a symmetry
plane for −1/3 < x < 0 ahead of the plate, where the boundary layer has to turn turbulent by
itself from the low free-stream turbulence. Case files:
[`validation/fv-flat-plate-sst/`](validation/fv-flat-plate-sst/), test code
`fv/tests/turbulence.rs` (both layouts at y+ 1) and `fv/tests/wall_treatment.rs` (the wall
treatments).

| Mesh | Cells | y+ of the first cell at x = 1 | C_f at x = 0.97 | vs TMR |
|---|---|---|---|---|
| plate from the inlet, 60 × 80 | 4 800 | 1 | 0.002755 | +1.4 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 2 | 0.002689 | −1.05 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 1 | 0.002707 | −0.37 % |
| TMR layout, (32 + 120) × 80 | 12 160 | 1 | 0.002706 | −0.41 % |
| TMR layout, (16 + 60) × 160 | 12 160 | 1 | 0.002711 | −0.25 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 0.25 | 0.002716 | −0.05 % |
| TMR layout, (16 + 60) × 100 | 7 600 | 0.05 | 0.002716 | −0.04 % |
| FUN3D on TMR's 69 × 49 grid | 3 264 | | 0.002653 | −2.4 % |
| FUN3D on TMR's 137 × 97 grid | 13 056 | | 0.002691 | −1.0 % |

Three changes brought the model here. **Bounded convection of k and ω.** The unbounded
linear-upwind correction overshot at the leading edge, where ω falls by orders of magnitude
over a few cells; k and ω hit their floors, the production limiter (10 β* k ω) then switched
production off, and on TMR's layout the boundary layer stayed laminar over the whole plate
(C_f 89 % low). k and ω now use a TVD scheme, a limited blend of upwind and linear
interpolation (OpenFOAM users know it as limitedLinear). **The ω flux
next to walls.** Between the wall cell and its neighbour ω follows its 1/y² profile, not a
straight line, so its diffusion flux there uses that profile (bounded by the purely geometric
factor). This halved the sensitivity to the first cell's height: on the plate from the inlet
at y+ 1 the error went from about −5 % to −2.7 %, on TMR's layout from −6.5 % to −4.3 %.

What was left after that was a dependence on the first cell's height on TMR's layout, the
same at twice the resolution along the plate (−4.3 % at y+ 1, −2.2 % at y+ 0.25). Profiles at
x = 0.97 showed where it came from: in the buffer layer (y+ 1 to 10) ω was 10–30 % high and k
20–45 % low, ν_t about half of the profile on a fine mesh at y+ 5, and u+ carried the offset
into the log layer. **The cell mean of the ω sources next to walls** closes it. The sources
of ω (production γS², destruction βω²) were evaluated at the cell centre. In the viscous
sublayer ω = 6ν/(β₁y²), so ω^(−1/2) is linear in the wall distance, and the mean of the
destruction over the second cell of a mesh that grows by 12 % per cell is about 1.5 times its
value at the centre. With the centre value the discrete solution settled at an ω that was too
high to compensate, and ν_t too low. Both sources now carry the mean of ω² over the cell's
extent in the wall distance, taken from the profile ω^(−1/2) that is piecewise linear through
the cell's lowest face, centre and highest face, divided by its centre value; the factor is 1
in wall cells and in cells whose centre is not strictly inside that range (two walls at equal
distance, a symmetry plane), and it is bounded by the factor of the exact 1/y² profile. It is
exact for ω ∝ 1/y² and for ω ∝ 1/y (both sources scale with y⁻² there), so the log layer's
balance is untouched; correcting the destruction alone over-corrected (C_f +2.2 % at y+ 1)
because it unbalances the log layer. The cross-diffusion term is not changed. Test
`fv/tests/sst_near_wall.rs` checks the balance of the sources for both profiles (residual
4e-15) and that the middle of a channel does not depend on the last digit of the wall
distance. The result: C_f stays within 1.1 % of TMR from y+ 2 down to y+ 0.05 (a spread of 1
point, before 3), and neither 120 columns along the plate (−0.41 %) nor 160 rows (−0.25 %)
moves it by more than 0.15 points. At y+ 1 the plate from the inlet lies 1.8 points above
the one with TMR's layout; the two differ in how the boundary layer starts, as they did before
(1.6 points). The factor acts in every SST run with a resolved wall (the density-based
solver, the heated plate and the backward-facing step below): their C_f moved up by 3 to 6
points, and the tolerances of those cases were set again.

**Positive k and ω on rough meshes.** On the automated mesh of a sphere, where the snapped
prism layers thin to 15 % next to some wall cells, k and ω still went negative within three
iterations. The wall cells hold ω ∝ 1/d², up to 10⁶ times the value in the cell beside them,
and where the flow runs into such a cell the TVD face value lies near the mean of the two, so
the explicit correction takes far more out of the upwind cell than flows in. ω then sat at its
floor, the cross-diffusion term (∝ 1/ω) drove its neighbours to 10⁴⁰, and ν_t vanished around
the body: the run was in effect laminar. The explicit parts of the scheme (the TVD correction
and the non-orthogonal part of the diffusion) are now linearised in the cell value wherever
they are a net loss, Patankar's rule for negative source terms. The matrix stays an M-matrix,
k and ω stay positive, and a converged solution is that of the explicit scheme. This holds for
all four models, and no flat-plate or backward-facing-step result changed in any printed digit.

**Wall treatments.** With wall functions the momentum flux at the wall follows Spalding's
law of the wall (κ = 0.41, B = 5.2) and the wall cell takes the log-layer values
ω = u_τ/(√β* κ y) and production u_τ³/(κ y). All y+ (the default) blends the low-Reynolds and
log-layer values: ω in quadrature, the production and the k wall value with the weight
1/(1 + (11.06/y+)⁴), so it is the low-y+ model in the sublayer and wall functions in the log
layer, as STAR-CCM+'s and Fluent's all-y+ treatments are.

| Mesh | Wall treatment | Wall y+ (range) | C_f at x = 0.97 | vs TMR |
|---|---|---|---|---|
| TMR layout, (16 + 60) × 80, y+ 1 | low y+ | 1.0 (0.9–2.2) | 0.002707 | −0.4 % |
| TMR layout, (16 + 60) × 80, y+ 1 | all y+ | 1.0 (0.95–2.24) | 0.002707 | −0.4 % |
| TMR layout, (16 + 60) × 30, y+ 40 | all y+ | 41 (38–69) | 0.002745 | +1.0 % |
| TMR layout, (16 + 60) × 30, y+ 40 | wall functions | 41 (38–69) | 0.002758 | +1.5 % |

On 30 rows instead of 80 the two wall treatments land 1.0 and 1.5 % above the reference, the
resolved wall 0.4 % below it. That is the flat plate being the flow the law of the wall
describes (an equilibrium boundary layer, no pressure gradient), not a general result: with
pressure gradients and separation, wall functions lose accuracy (see the backward-facing
step). The factor on the ω sources acts above the wall cells of this coarse mesh too and moved
both results up by 1.7 points (they were −0.7 and −0.1 %); that was not looked into further.
All y+ does not change the y+ 1 result, since its weight is close to zero there. Expect
turbulent skin friction within about 1 % of TMR's at y+ 0.05–2 with a resolved wall and
within 1.5 % at y+ 30–70 on attached flow with wall functions or all y+. A RANS run reports
the wall y+ it ended with and says when the mesh does not suit the wall treatment. Status:
validated (partial before 2026-12-19: C_f 4–5 % low at y+ 1–2).

### Spalart–Allmaras: zero-pressure-gradient flat plate

The TMR flat plate of the previous section (Re = 5 million per unit length, run
incompressible), now with the Spalart–Allmaras model in TMR's "SA-noft2" form: no trip term,
and S̃ kept positive as in Allmaras, Johnson & Spalart (2012). The free stream is TMR's
ν̃ = 3ν (ν_t/ν = 0.21). The reference is TMR's incompressible SA set: C_f = 0.0027291 at
x = 0.97 from FUN3D on the finest grid (545 × 385 points), with SC/Tetra within 0.01 % of it on
the same grid. All three wall treatments are checked. Low y+ resolves the sublayer with ν̃ = 0
on the wall. All y+ and wall functions keep ν̃ = 0 on the wall and hold the wall cell at
ν̃ = κ u_τ d, with u_τ from SA's own law of the wall, which also gives the momentum wall flux:
SA's ν̃ follows κ u_τ y from the wall through the buffer layer into the log layer, so one
formula serves every y+ and the two treatments coincide for this model. Case files:
[`validation/fv-flat-plate-sa/`](validation/fv-flat-plate-sa/), test code
`fv/tests/turbulence_sa.rs`.

| Mesh | Cells | y+ of the first cell at x = 1 | Wall treatment | C_f at x = 0.97 | vs TMR |
|---|---|---|---|---|---|
| plate from the inlet, 60 × 80 | 4 800 | 1 | low y+ | 0.002792 | +2.3 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 2 | low y+ | 0.002768 | +1.4 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 1 | low y+ | 0.002745 | +0.6 % |
| TMR layout, (32 + 120) × 80 | 12 160 | 1 | low y+ | 0.002745 | +0.6 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 0.25 | low y+ | 0.002736 | +0.25 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 1 | all y+ | 0.002745 | +0.6 % |
| TMR layout, (16 + 60) × 50 | 3 800 | 10 | all y+ | 0.002861 | +4.9 % |
| TMR layout, (16 + 60) × 40 | 3 040 | 20 | all y+ | 0.002771 | +1.5 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 40 | all y+ | 0.002749 | +0.7 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 30 | wall functions | 0.002752 | +0.85 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 60 | wall functions | 0.002748 | +0.7 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 100 | wall functions | 0.002754 | +0.9 % |
| FUN3D on TMR's 69 × 49 grid | 3 264 | | | 0.002720 | −0.3 % |
| SC/Tetra on TMR's 137 × 97 grid | 13 056 | | | 0.002666 | −2.3 % |

C_f along the plate at y+ 0.25 on TMR's layout, against CFL3D on the finest grid. CFL3D runs
compressible at M = 0.2 and sits 0.87 % below the incompressible codes at x = 0.97, so about
+0.9 % here means agreement:

| x | 0.05 | 0.1 | 0.25 | 0.5 | 1.0 | 1.5 | 1.9 |
|---|---|---|---|---|---|---|---|
| FluidCraft | 0.004271 | 0.003853 | 0.003345 | 0.003013 | 0.002724 | 0.002573 | 0.002483 |
| CFL3D, M = 0.2 | 0.004182 | 0.003795 | 0.003304 | 0.002978 | 0.002694 | 0.002546 | 0.002467 |
| difference | +2.1 % | +1.5 % | +1.25 % | +1.2 % | +1.1 % | +1.1 % | +0.6 % |

On TMR's layout the boundary layer turns turbulent by itself right behind the leading edge: at
x = 0.05 C_f is already three times the laminar value, and once the 0.87 % compressibility
offset is taken off, the difference along the plate is +1.2 % at x = 0.05 and within 0.7 % from
x = 0.1 on. C_f depends little on the first cell's height (+0.25 %, +0.6 % and +1.4 % at y+
0.25, 1 and 2; for SST −0.05 %, −0.4 % and −1.05 % since 2026-12-19, −2.2 %, −4.3 % and −5.1 %
before): next to the wall ν̃ grows linearly (κ u_τ y), which the cells represent exactly,
where SST's ω grows like 1/y², which the cell mean of its sources now takes into account.

Two parts of the model make it accurate with the first cell in the buffer layer and beyond.
**The eddy viscosity on the faces of the momentum equation.** The momentum equation takes
ν + ν_t on a face from the cells, interpolated; next to a wall ν_t = ν̃ f_v1 grows like y⁴ while
ν̃ grows like y, so that overstates the viscosity between the wall cell and its neighbour. SA
supplies its own face values instead (`RansModel::face_nut`; the other models keep the
interpolated ones): the harmonic mean of ν + ν_t along the line between the two cell centres,
with ν̃ varying linearly along it, ν (χ_N − χ_P)/(Φ(χ_N) − Φ(χ_P)) with
Φ(χ) = ∫₀^χ dt/(1 + t f_v1(t)) in closed form. This is the interface diffusivity that gives the
exact flux through a layer of constant flux (Patankar 1980, §4.2-3). In SA's inner layer the
shear stress is constant and ν̃ = κ u_τ y is linear, so the discrete velocity differences there
are those of the model's own solution; away from walls ν̃ changes little from one cell to the
next and the mean is the face value. **SA's own law of the wall.** With constant stress and
ν̃ = κ u_τ y the velocity follows u+ = Φ(κ y+)/κ: u+ = y+ in the sublayer and
ln(y+)/κ + 5.03 in the log layer. TMR's SA solution follows it within 0.05 % up to y+ 50 and
0.2 % up to y+ 100. Spalding's law (κ = 0.41, B = 5.2), which the wall treatments used before
and the other models keep, lies up to 0.86 below it in the buffer layer:

| y+ | 1.02 | 4.96 | 9.98 | 19.8 | 49.8 | 100 | 203 |
|---|---|---|---|---|---|---|---|
| TMR's SA solution at x = 0.97, u+ | 1.021 | 4.916 | 8.943 | 12.160 | 14.654 | 16.359 | 18.120 |
| SA's law of the wall | 1.021 | 4.917 | 8.945 | 12.164 | 14.649 | 16.332 | 18.017 |
| Spalding's law | 1.021 | 4.841 | 8.354 | 11.349 | 14.335 | 16.271 | 18.085 |

With all y+ and wall functions, u_τ, y+ and the momentum wall flux now come from SA's law
(`RansModel::wall_law`, Spalding's by default), as Kalitzin, Medic, Iaccarino & Durbin (2005)
build wall functions from each model's own inner-layer solution. What each change does, alone
and together (TMR's layout, C_f at x = 0.97 against TMR; with low y+ the wall law plays no
part):

| First cell | Wall treatment | Before (cells' ν_t, Spalding) | ν_t of the face's ν̃, Spalding | ν_t of the face's ν̃, SA's law | Harmonic mean, Spalding | Harmonic mean, SA's law (now) |
|---|---|---|---|---|---|---|
| y+ 0.25 | low y+ | +0.26 % | +0.05 % | +0.05 % | +0.25 % | +0.25 % |
| y+ 1 | low y+ | +1.0 % | +0.3 % | +0.3 % | +0.6 % | +0.6 % |
| y+ 2 | low y+ | +2.9 % | +0.9 % | +0.9 % | +1.4 % | +1.4 % |
| y+ 5 | all y+ | +17.3 % | +10.3 % | +9.7 % | +8.9 % | +8.3 % |
| y+ 10 | all y+ | +14.3 % | +13.8 % | +9.5 % | +8.8 % | +4.9 % |
| y+ 20 | all y+ | +7.7 % | +8.4 % | +3.2 % | +6.6 % | +1.5 % |
| y+ 40 | all y+ | +3.9 % | +4.1 % | +1.45 % | +3.4 % | +0.7 % |
| y+ 30 | wall functions | +5.1 % | +5.4 % | +1.7 % | +4.5 % | +0.85 % |
| y+ 100 | wall functions | +1.9 % | +1.9 % | +1.5 % | +1.3 % | +0.9 % |

The ν_t of the face's interpolated ν̃ (the trial of an earlier version of this section) comes
closer at y+ ≤ 2 but is worse from y+ 5 up. For SA's exact profile it lies below the harmonic
mean where the cells are thin and ν_t rises steeply (by 1–2 % at y+ 4–9 with the first cell at
y+ 2), and above it where two cells span much of the buffer layer: by 5 % at y+ 22 with the
first cell at y+ 5, and by 27 % at y+ 20 with the first cell at y+ 10, which puts C_f 9.5 % high
there. Its better result at y+ 1–2 is a cancellation: with the first cell at y+ 2, ν̃ itself is
about 3 % high at y+ 11–16 with either face rule, and the low face viscosities below happen to
offset it. The harmonic mean is exact for the model's inner layer and is the one kept.

Two parts of the implementation mattered as well. **The source terms are linearised with their
exact slopes.** Near the leading edge the destruction term grows like a high power of ν̃ in the
wall cells (S̃ falls as ν̃ grows there, so r and f_w rise steeply). Treating only c_w1 f_w ν̃/d²
implicitly, with f_w from the previous iteration, made those cells alternate by 40 % from one
iteration to the next, and the run never converged. With the slopes of production and
destruction on the diagonal, and only non-negative parts left explicit, every case converges
fully. **With the wall laws the wall cell is held at ν̃ = κ u_τ d** instead of solving its
equation: at y+ 50 the wall cell's own velocity gradient is about three times the log-law
u_τ/(κ d), and so would be its production. Holding ν_t at κ u_τ d instead of ν̃ would put the
wall cell's ν_t 19 % above SA's own profile at y+ 30. With the wall laws, C_f is within 1 % of
TMR at y+ 30–100 and 1.5 % at y+ 20, and all y+ gives the low-y+ result at y+ 1.

**Known limitation: the first cell at y+ 3–8.** Between the resolved sublayer and y+ 10, C_f
is still high:

| Mesh | Cells | y+ of the first cell at x = 1 | Wall treatment | C_f at x = 0.97 | vs TMR |
|---|---|---|---|---|---|
| TMR layout, (16 + 60) × 80 | 6 080 | 2 | all y+ | 0.002769 | +1.45 % |
| TMR layout, (16 + 60) × 70 | 5 320 | 3 | all y+ | 0.002786 | +2.1 % |
| TMR layout, (16 + 60) × 60 | 4 560 | 5 | all y+ | 0.002956 | +8.3 % |
| TMR layout, (16 + 60) × 60 | 4 560 | 5 | low y+ | 0.002930 | +7.4 % |
| TMR layout, (16 + 60) × 55 | 4 180 | 7 | all y+ | 0.002937 | +7.6 % |
| TMR layout, (16 + 60) × 50 | 3 800 | 10 | all y+ | 0.002861 | +4.9 % |

The error sits in the second cell from the wall (with all y+ the first is held at
ν̃ = κ u_τ d). Its velocity gradient comes from least squares, which on these meshes is the
mean of the slopes below and above the cell, and the profile bends sharply there: for SA's
exact profile that mean is 44 % too high with the first cell at y+ 5 and 62 % at y+ 10 (22 %
and 42 % in the converged solutions). S̃ passes on a relative error of the vorticity multiplied
by χ/(1 + χ f_v1), 1.65 at y+ 16 where f_v2 < 0, so the second cell's ν̃ comes out 18–20 % high
and the velocity above it too low. We know of no documented remedy, so keep the first cell at
y+ ≤ 2 or y+ ≥ 10 with this model. With low y+ a run says at the end when more than a tenth of
its wall lies above y+ 2; with all y+ it does not flag this range yet. Status: partial (within
1.5 % of TMR with the first cell at y+ ≤ 2 and at y+ 20–100, 4.9 % at y+ 10, 2–8 % high at
y+ 3–8).

### Realizable k-ε (two-layer): zero-pressure-gradient flat plate

The TMR flat plate of the SST section (Re = 5 million per unit length, incompressible) with
the realizable k-ε model of Shih et al. (1995) in the two-layer form of STAR-CCM+'s
"Realizable K-Epsilon Two-Layer" model: near walls, where Re_y = √k y/ν is below about 60,
ε and ν_t come from k and the wall distance (Wolfstein's length scales), blended into the
transported ε and the k-ε ν_t with λ = ½[1 + tanh((Re_y − 60)/A)]. AllYPlus adds the wall law
(Spalding's) for the wall shear and the production in the cells next to walls; WallFunctions
are standard wall functions. TMR has no realizable k-ε results, so the references are TMR's
incompressible SST and SA (C_f = 0.0027174 and 0.0027291 at x = 0.97 from FUN3D on the
finest grid, SC/Tetra and GHOST within 0.4 %), White's correlation (0.0028745) and
Kármán–Schoenherr at the computed Re_θ, and the log law in the profile at x = 0.97. Case files:
[`validation/fv-flat-plate-rke/`](validation/fv-flat-plate-rke/), test code
`fv/tests/turbulence_rke.rs`.

| Mesh | y+ | Wall treatment | Free stream | C_f at x = 0.97 | vs SST | vs SA |
|---|---|---|---|---|---|---|
| plate from the inlet, 60 × 80 | 1 | LowYPlus | TMR | 0.002681 | −1.3 % | −1.8 % |
| plate from the inlet, 60 × 80 | 0.25 | LowYPlus | TMR | 0.002665 | −1.9 % | −2.4 % |
| TMR layout, (16 + 60) × 80 | 1 | LowYPlus | TMR | 0.002635 | −3.0 % | −3.4 % |
| TMR layout, (16 + 60) × 80 | 1 | LowYPlus | 1 %, ν_t/ν = 10 | 0.002637 | −3.0 % | −3.4 % |
| TMR layout, (16 + 60) × 80 | 0.25 | LowYPlus | TMR | 0.002622 (not converged) | −3.5 % | −3.9 % |
| TMR layout, (16 + 60) × 80 | 1 | AllYPlus | TMR | 0.002635 | −3.0 % | −3.4 % |
| TMR layout, (16 + 60) × 50 | 10 | AllYPlus | TMR | 0.002860 | +5.2 % | +4.8 % |
| TMR layout, (16 + 60) × 30 | 40 | AllYPlus | TMR | 0.002664 | −2.0 % | −2.4 % |
| TMR layout, (16 + 60) × 30 | 100 | AllYPlus | TMR | 0.002701 | −0.6 % | −1.0 % |
| TMR layout, (16 + 60) × 30 | 50 | WallFunctions | TMR | 0.002706 | −0.4 % | −0.9 % |
| TMR layout, (16 + 60) × 30 | 100 | WallFunctions | TMR | 0.002717 | −0.0 % | −0.5 % |

The boundary layer is turbulent from the leading edge with either free stream (C_f(0.05) is
3.2 times the laminar value; turbulent is 3.7). With the sublayer resolved C_f is 1.3–3.5 %
below TMR's SST (FluidCraft's own SST is 1.3 % lower still on the same meshes), and u+ lies
above the log law by 0.25 at y+ 30 to 0.78 at y+ 300 (TMR's SA: +0.08 to +0.25). Both come
from the model's ε sink C2 ε²/(k + √(νε)): √(νε)/k = √C_μ/√(κ y+), 5 % at y+ 100, lowers the
effective κ of the log layer to about 0.37. With the first cell in the log layer, AllYPlus
takes the production from the wall law, P = (u*/u_τ)(u_τ² − ν ∂U/∂y) ∂U/∂y with
u* = C_μ^(1/4)√k (the wall-function production in the log layer, zero in the sublayer), and
lands 0.6–2.5 % below SST and 0.5–2.5 % above the resolved result; the production
ν_t (∂U/∂y)² with the wall law's gradient had left k 45 % above equilibrium in the wall cell,
C_f 5 % low and the iteration unconverged on the 30-row meshes at y+ 30–40. Wall functions are
within 0.5 % of SST. First cells in the buffer layer (y+ 5–10) give C_f 4–5 % high.

TMR's free stream (k²/(νε) = 0.1) is outside what the model is built for: √(νε) dominates the
ε sink, ε hardly decays, and k falls to zero 0.1 behind the inlet; the two-layer blend then
holds k where Re_y ≈ 20–60, and the near-wall ν_t = C_μ √k l_μ gives ν_t/ν ≈ 1–5 in the free
stream instead of 0.009. The boundary layer is unaffected (C_f within 0.1 % of the 1 % free
stream), but on TMR's layout at y+ 0.25 that ν_t ahead of the plate excites an odd-even mode of
the pressure–velocity coupling in the flat cells of the symmetry plane, and the residuals stall
at 6e-5 (SST shows the same with the 1 % free stream). The y+ 0.25 check therefore uses the
plate from the inlet. AllYPlus at y+ 3–5 with TMR's free stream also stalls; at y+ 5 with the
1 % free stream it converges. Status: partial (every converged run within 5 % of SST and SA; TMR's
layout at y+ 0.25 and AllYPlus at y+ 3–5 with TMR's free stream do not converge).

### Wilcox 2006 k-ω: zero-pressure-gradient flat plate

The same TMR flat plate (Re = 5 million per unit length, incompressible, TMR's free stream
k = 9e-9 a², ω = 1e-6 a²/ν, so ν_t/ν = 0.009) with Wilcox's 2006 k-ω model as published: stress
limiter (C_lim = 7/8), cross diffusion (σ_d = 1/8 where ∇k·∇ω > 0), P = ν_t S², and Pope's
correction, which vanishes in 2D. TMR has no incompressible Wilcox2006 set, so the reference is
CFL3D's compressible (M = 0.2) C_f = 0.0027151 at x = 0.97 on the finest grid (545 × 385
points; FUN3D 0.0027177). For SST and Spalart–Allmaras the incompressible codes give about 1 %
more than CFL3D, so the like-for-like value is probably near 0.00274 and every error below is
about 1 % more negative against it. TMR ran the model with the k production limited to
20 β* k ω ("Wilcox2006-klim"); `KOmega2006::production_limit` switches that on, and here it
changes C_f by less than 1e-6. Case files:
[`validation/fv-flat-plate-kw/`](validation/fv-flat-plate-kw/), test code
`fv/tests/turbulence_kw.rs`.

| Mesh | Wall treatment | y+ of the first cell at x = 1 | C_f at x = 0.97 | vs CFL3D |
|---|---|---|---|---|
| plate from the inlet, 60 × 80 | low y+ | 1 | 0.002663 | −1.90 % |
| TMR layout, (16 + 60) × 80 | low y+ | 1 | 0.002640 | −2.76 % |
| TMR layout, (16 + 60) × 80 | low y+ | 0.25 | 0.002698 | −0.63 % |
| TMR layout, (16 + 60) × 80 | all y+ | 1 | 0.002640 | −2.76 % |
| TMR layout, (16 + 60) × 70 | all y+ | 2 | 0.002608 | −3.95 % |
| TMR layout, (16 + 60) × 60 | all y+ | 5 | 0.002691 | −0.90 % |
| TMR layout, (16 + 60) × 50 | all y+ | 10 | 0.002642 | −2.70 % |
| TMR layout, (16 + 60) × 40 | all y+ | 20 | 0.002700 | −0.54 % |
| TMR layout, (16 + 60) × 30 | all y+ | 40 | 0.002732 | +0.62 % |
| TMR layout, (16 + 60) × 25 | all y+ | 100 | 0.002789 | +2.73 % |
| TMR layout, (16 + 60) × 80 | wall functions | 1 | 0.002640 | −2.76 % |
| TMR layout, (16 + 60) × 70 | wall functions | 2 | 0.002609 | −3.90 % |
| TMR layout, (16 + 60) × 60 | wall functions | 5 | 0.002866 | +5.55 % |
| TMR layout, (16 + 60) × 50 | wall functions | 10 | 0.002714 | −0.03 % |
| TMR layout, (16 + 60) × 40 | wall functions | 20 | 0.002713 | −0.09 % |
| TMR layout, (16 + 60) × 30 | wall functions | 40 | 0.002741 | +0.94 % |
| TMR layout, (16 + 60) × 25 | wall functions | 100 | 0.002791 | +2.79 % |
| CFL3D on TMR's 69 × 49 grid | | | 0.002651 | −2.35 % |
| CFL3D on TMR's 137 × 97 grid | | | 0.002691 | −0.87 % |

On TMR's layout the boundary layer turns turbulent at the leading edge by itself, and the offset
to CFL3D is the same all along the plate (−2.8 ± 0.1 % from x = 0.25 to 1.5 at y+ 1). It comes
from the buffer layer, as for SST: with the first cell at y+ 1 (four cells below y+ 10), ω is
13–30 % high and ν_t 11–29 % low at y+ 5–10 against CFL3D; at y+ 0.25 the k, ω and ν_t profiles
agree with CFL3D's within 2 % from y+ 30 outwards and within 2–4 % at y+ 10.

**Free stream.** The cross diffusion of the 2006 model removes most of the 1988 model's
dependence on the free-stream ω. A hundredfold lower free-stream ω (ν_t/ν = 0.9 at the inlet)
raises C_f by 1.4 %; the same code with the 1988 constants (a temporary change) raises it by
7.0 %, to 7.9 % above CFL3D. A tenfold higher ω changes either by less than 0.5 %.

**Wall treatments.** Wall functions and all y+ put the wall cell in local equilibrium with
Spalding's law, the law the momentum wall flux already follows: ω = (1/√β*) dU/dy, production
τ_t dU/dy with τ_t = u_τ² − ν dU/dy, and no k flux into the wall, with dU/dy from Spalding's law
at the cell's u+. In the log layer these are the classic u_τ/(√β* κ y) and u_τ³/(κ y); nearer
the wall they follow the resolved model, whose velocity profile keeps within 1 % of Spalding's
law up to y+ ≈ 60. With the classic log-law form instead (a temporary change), C_f comes out
4–5 % high at y+ 40 and 100 and 16 % high at y+ 10. Wall functions take ω = max(ω_vis, ω_log);
all y+ takes ω = √(ω_vis² + ω_log²) and moves the k equation to the wall-law form with the
weight 1/(1 + (11.06/y+)⁴), as for SST. Both give the low-y+ result at y+ 1. Wall functions
miss with the first cell at y+ 5 (+5.5 %), where ω_vis and ω_log cross and their maximum is
25 % below the blend; at y+ 10–20 they come within 0.1 % of CFL3D. At y+ 40 and 100 both come
out high by about twice the gap between Spalding's u+ and the resolved model's at that height
(0.5 % and 1.4 %): C_f +0.6 to +0.9 % at y+ 40 and +2.7 to +2.8 % at y+ 100. With the first
cell at y+ 40, low y+ gives C_f 40 % low: it needs a resolved sublayer.

Expect turbulent skin friction 3–4 % low at y+ 1–2 with a resolved wall on meshes like TMR's
(12 % growth), within 1 % at y+ 0.25, within 3 % at y+ 5–100 with all y+ (the default), and
with wall functions within 3 % at y+ 10–100 but 5–6 % high at y+ ≈ 5, on attached flow.
Status: partial.

### k-ω SST: backward-facing step (Driver & Seegmiller)

The backward-facing step of Driver & Seegmiller (1985) at Re_H = 36 000, set up as in the NASA
Turbulence Modeling Resource (TMR, case 2DBFS): a boundary layer grown from a leading edge at
x/H = −110 leaves the step, the shear layer reattaches on the floor of a channel 9/8 as tall
as the inflow channel, and the flow recovers to the outlet at x/H = 50. Incompressible, TMR's
free stream (Tu = 0.061 %, ν_t/ν = 0.009), SST-2003 in low-Reynolds form, y+ ≈ 1 on every
wall (0.5 on the fine grid). References: the experiment (x_r/H = 6.26 ± 0.10; C_f and C_p on
the lower wall; u profiles at x/H = −4, 1, 4, 6 and 10) and TMR's CFL3D SST results on its
second-finest grid (x_r/H = 6.54). Case files:
[`validation/fv-backstep/`](validation/fv-backstep/), test code `fv/tests/backstep.rs`; the
mesh, the set-up and the post-processing are in `fv/tests/common/backstep.rs` and take any
model and wall treatment.

| Mesh | Cells | y+ | Wall treatment | x_r/H | vs experiment | vs CFL3D SST | C_f vs CFL3D ahead of the step |
|---|---|---|---|---|---|---|---|
| coarse | 11 744 | 1.00 | LowYPlus | 6.360 | +0.10 (+1.6 %) | −0.18 (−2.8 %) | −0.4 to +0.1 % |
| coarse | 11 744 | 1.00 | AllYPlus | 6.360 | +0.10 (+1.6 %) | −0.18 (−2.8 %) | −0.4 to +0.1 % |
| fine | 46 976 | 0.50 | LowYPlus | 6.397 | +0.14 (+2.2 %) | −0.15 (−2.2 %) | −0.3 to +0.2 % |
| CFL3D SSTm, TMR's second-finest grid | ≈ 320 000 | | | 6.543 | +0.28 (+4.5 %) | | |

Against CFL3D the reattachment is 2.2–2.8 % short (0.15–0.18 H), C_p agrees within 0.02 and
the velocity profiles within 0.010 rms. **C_f agrees with CFL3D's within 0.4 % ahead of the
step, within 3 % at the strongest backflow and within 3 % (coarse grid) and 4 % (fine grid) in
the recovery.** Before 2026-12-19 it was 6 % low ahead of the step and 8–10 % low in the
recovery at y+ ≈ 1 (3 % and 4–7 % at y+ ≈ 0.5): the flat plate's dependence on the height of
the wall cells (above), closed by the cell mean of the ω sources next to walls. The same
change moved the reattachment 0.09 H (coarse) and 0.04 H (fine) shorter, from +0.19 and
+0.17 H past the experiment to +0.10 and +0.14 H (the measured band is ±0.10 H), and farther
from CFL3D's 6.54; the shortfall against CFL3D has not been looked into (TMR's grid, its
time-accurate run and the details of its SST variant differ from ours). SST in CFL3D
reattaches +0.28 H late. Both give a backflow about a third stronger than measured (+36 %
here, +40 % in CFL3D), and the velocity profiles differ from the measured ones by as much as
CFL3D's do.

SIMPLEC with α_u = 0.8, α_p = 1.0 settles the coarse grid in about 1 900 iterations and the
fine grid in about 6 100; the run stops once the reattachment point and the recovery's wall
shear have stopped changing, with every residual below 3.3e-5 (the limit is 1e-3). The recovery
settles last, and more slowly the finer the grid: the coarse run leaves 1.4 % in C_f at
x/H = 32 and 2.1 % at x/H = 36 (found by continuing it to 4 000 iterations, where x_r stays at
6.360 and the recovery lies within 1.3 % of CFL3D's), the fine run's remainder has not been
measured since 2026-12-19 (then 2–5 % at x/H = 30–40). The mesh needs a thin first column at the step: with columns as wide
as the bubble's spacing (0.125 H), two or three cells at the step's edge run through a limit
cycle and the residuals level off at 1e-2, and no relaxation short of α_u = 0.5, α_p = 0.2
removes it. With a 0.002 H column the limit cycle is gone. On TMR's second-finest grid SST does
not converge readily to a steady state in CFL3D or FUN3D either; TMR's results come from a
time-accurate run. Status: partial. The target for validated (the fine grid within 0.05 H of
CFL3D's reattachment and within 5 % of its C_f) is met for C_f and missed for x_r (−0.15 H).

### k-ω SST with γ transition: ERCOFTAC T3A and T3A− flat plates

Zero-pressure-gradient flat plates under decaying free-stream turbulence, from the ERCOFTAC T3
series (Classic Collection case 020; Roach & Brierley): T3A with 3 % turbulence at the leading
edge, where the boundary layer is bypassed into turbulence early, and T3A− with 0.9 %, where it
stays laminar far down the plate. The measured places of transition are cited in
[`validation/fv-transition-plate/reference.csv`](validation/fv-transition-plate/reference.csv);
the station-by-station measurements are not in the repository (their wiki is licensed for
non-commercial use only). The tests assert transition against the cited values and C_f against
Blasius and the turbulent law; with the station data put in place by the user (the
[case README](validation/fv-transition-plate/README.md) says how) they compare and assert C_f
station by station too. The C_f differences from the measurements below are from such a
comparison.
The set-up follows the AIAA transition modeling workshop: the free stream is set at an inlet
ahead of the plate and decays on its way (T3A: 5.4 m/s, Tu 3.5 %, ν_t/ν 11.9, 0.04 m ahead;
T3A−: 19.8 m/s, 1.328 million per metre, Tu 1 %, ν_t/ν 9, 0.15 m ahead), with a symmetry
plane ahead of the plate and 0.5 m above it, and a 2 m plate. Model: k-ω SST with Menter's
one-equation γ transition model (Menter, Smirnov, Liu & Avancha 2015, as given on the NASA TMR
model page), low-y+ wall treatment, first cell 15 µm (y+ below 0.5). Runs and measurements are
compared at the same Re_x, since the measured free stream is 2–6 % slower than the nominal one
and not constant. Transition starts at the least C_f and ends where C_f first reaches 90 % of
the turbulent law 0.0592 Re_x^(−1/5), found the same way among the measured stations. Test
code: `fv/tests/transition.rs`.

| Case | Mesh along × across | Start of transition, Re_x | Measured | End, Re_x | Measured | Laminar C_f vs measured | Turbulent C_f vs measured |
|---|---|---|---|---|---|---|---|
| T3A | 69 × 60 | 1.52e5 | 1.35e5 (+13 %) | 2.62e5 | 2.74e5 (−4 %) | +8 to +12 % (+3 % just before transition) | −2 to +3 % (−6 % at the peak) |
| T3A− | 152 × 60 | 1.35e6 | 1.44e6 (−7 %) | 1.43e6 | after 2.0e6 | +3 to +9 % | |

The free stream decays as measured: Tu within 0.1 of a percentage point on both plates
(T3A 2.9 % at x = 0.06 m to 1.3 % at 1.1 m, T3A− 0.87 % to 0.52 %). On T3A the run turns
turbulent where the experiment does and then follows the measured C_f within 2–3 %; its rise
starts a little late and is a little quicker (Re_x 1.1e5 from start to end, measured 1.4e5).
The laminar part lies 8–12 % above the measurements near the leading edge: the model lets the
free-stream k into the laminar layer, where its eddy viscosity lifts C_f 10–20 % above Blasius
from the leading edge on, while the measured C_f stays within 3 % of Blasius up to x = 0.2 m
and rises above it only in the 0.2 m before transition. On T3A− the laminar C_f is 3–9 % above the measurements, which
lie 1–4 % below Blasius; the same solver without a turbulence model is 2–4 % above Blasius
on this mesh (`the_laminar_plate_follows_blasius`: the boundary layer's displacement narrows
the 0.5 m channel). Transition starts 7 % early, but the run is then turbulent within Re_x 1e5,
while the measured C_f has only reached 45 % of the turbulent value 6e5 later, where the
measurements end. The model's natural transition at low free-stream turbulence is too abrupt.

The onset on T3A− needs fine columns along the plate. With columns growing geometrically from
1 mm over a 3 m plate it moves from Re_x 1.14e6 on 100 columns (6 cm wide where it turns) to
1.35e6 on 250 (1.7 cm); the test mesh grows its columns by 1.1 from 1 mm to a width of
Re_x 2e4 (1.5 cm) and gets 1.35e6 with 152. On T3A, 100 and 200 geometric columns (with 60 and
100 rows) give C_f within 1.5 % of each other outside the transition region and its end within
2 %. SIMPLE with α_u 0.7 and α_p 0.3 converges every residual to 1e-7
in about 2 200 (T3A) and 2 800 (T3A−) iterations, 2 and 5 minutes on four cores. Status:
partial (T3A− transition length; laminar C_f near T3A's leading edge).

**The default sphere.** Studio's finite-volume sphere (1 m at 10 m/s in air, Re 6.7e5, inlet
Tu 1 %) now gets the transition model by itself. On its automated mesh (233 000 cells, 12 prism
layers from y+ 1) a steady run with γ stays bounded through 600 iterations: |u| peaks at
1.51 U, the pressure stays between −1.35 and 1.03 times ½ρU², and the residuals level off.
C_D wanders between 0.12 and 0.16 over the last 200 iterations (mean 0.13), where k-ω SST
alone gives 0.165–0.178 and the measured value is about 0.09 (Achenbach 1972). A steady run
cannot settle the unsteady wake, so this is a robustness check, not a validation
(`cargo run --release -p fluidcraft-api --example sphere_fv -- gamma 600`, 0.94 s per iteration
on four cores).

## Heat: transported scalars and Boussinesq buoyancy

The finite-volume solver carries temperature (the energy equation of an incompressible flow)
and any number of passive scalars (a gas, smoke, a tracer) with the flow
(`fv/src/scalar.rs`): convection with the bounded TVD scheme (limitedLinear), molecular plus
turbulent diffusion (ν_t/Pr_t, Pr_t = 0.85; ν_t/Sc_t, Sc_t = 0.7), the second-order parts of the two
held back where they would take a cell past all its neighbours (`ops::transport_bounded`: in one step from 1300 to
300 K beside the corner of a hot block, cells that are not boxes went far below 300 K), given values, given fluxes or
zero gradient at boundaries, and Kader's (1981) thermal law of the wall where a RANS wall
treatment puts the first cell above the conductive sublayer. Temperature and scalars can drive
buoyancy through the Boussinesq approximation, −g Σ β (φ − φ_ref), inside the SIMPLEC outer
iteration; at walls the pressure gets the hydrostatic gradient the body force needs, so a
stratified fluid at rest stays at rest. Tests in `fv/tests/scalar.rs`:

| Check | Result |
|---|---|
| Conduction through a slab, both faces held | exact to round-off |
| Heat flux into one face, the other held | exact to round-off; wall temperature from the flux, heat in = heat out |
| Convection–diffusion along a channel, Pe = 10, against the exact exponential profile | second order: 1.97 (hexahedra), 1.85 (polyhedra) |
| Stable linear stratification under gravity in a closed box | spurious velocity 1.7·10⁻⁴ of the buoyancy velocity scale on 12², 4.6·10⁻⁵ on 24² (second order; from the one-sided pressure gradient next to the top and bottom walls) |
| Heated cylinder in the DFG channel through the solver contract, with a tracer | heat from the cylinder equals the heat carried out within 10⁻⁹; restart from a checkpoint exact (`fv/tests/contract.rs`) |

### Heat: differentially heated cavity (de Vahl Davis 1983)

Air (Pr = 0.71) in a closed square, the left wall hot, the right wall cold, top and bottom
adiabatic, gravity downwards, Rayleigh numbers 10³ to 10⁶: the classic benchmark of natural
convection, with de Vahl Davis's extrapolated solution as reference (mean Nusselt number of the
hot wall, largest velocities on the two mid-planes in units of α/L). Steady SIMPLEC, uniform
meshes up to Ra 10⁴, meshes clustered towards the walls (tanh, strength 1.2) above. Case files:
[`validation/fv-heated-cavity/`](validation/fv-heated-cavity/); mesh study
`cargo run --release -p fluidcraft-fv --example heated_cavity`.

| Ra | Mesh | Iterations | Nu (ref) | Nu error | u_max error | v_max error |
|---|---|---|---|---|---|---|
| 10³ | 20² | 145 | 1.1230 (1.118) | +0.44 % | +1.67 % | +1.37 % |
| 10³ | 40² | 483 | 1.1191 | +0.10 % | +0.22 % | +0.53 % |
| 10³ | 80² | 1 710 | 1.1181 | +0.01 % | +0.13 % | +0.12 % |
| 10⁴ | 20² | 120 | 2.2983 (2.243) | +2.47 % | +0.68 % | +4.82 % |
| 10⁴ | 40² | 361 | 2.2583 | +0.68 % | +0.40 % | +0.61 % |
| 10⁴ | 80² | 1 197 | 2.2482 | +0.23 % | +0.12 % | +0.11 % |
| 10⁵ | 40² | 279 | 4.5359 (4.519) | +0.37 % | +0.73 % | +0.85 % |
| 10⁵ | 80² | 922 | 4.5253 | +0.14 % | +0.22 % | +0.23 % |
| 10⁵ | 160² | 3 141 | 4.5226 | +0.08 % | +0.09 % | +0.17 % |
| 10⁶ | 40² | 221 | 8.9258 (8.800) | +1.43 % | +2.34 % | +3.93 % |
| 10⁶ | 80² | 684 | 8.8495 | +0.56 % | +0.67 % | +1.26 % |
| 10⁶ | 160² | 2 254 | 8.8314 | +0.36 % | +0.39 % | +0.74 % |

Every quantity converges towards the benchmark at about second order; up to Ra 10⁵ the
finest meshes are within de Vahl Davis's own accuracy (about 0.1 %). At Ra 10⁶ the remaining
+0.36 % is mostly the benchmark's: de Vahl Davis extrapolated from 81² at most, and the later
pseudo-spectral solution of Le Quéré (1991), Comput. Fluids 20, gives Nu = 8.825, u_max = 64.83
and v_max = 220.6, from which FluidCraft's 160² result differs by +0.07 %, +0.08 % and +0.17 %. The hot and cold walls'
Nusselt numbers agree to four digits (energy is conserved). Status: validated.

### Heat: turbulent flat plate (Kays & Crawford)

Turbulent heat transfer from a plate at uniform temperature: the NASA TMR flat plate (k-ω SST,
Re = 5·10⁶ per unit length, the same set-up as the skin-friction case above) with the plate
held at T = 1, the inflow at T = 0, and air (Pr = 0.71, Pr_t = 0.85). Two references, both open
textbook results:

* Kays & Crawford, *Convective Heat and Mass Transfer* (3rd ed., 1993), §13: St Pr^0.4 =
  0.0287 Re_x^−0.2 for the isothermal turbulent plate, 5·10⁵ < Re_x < 5·10⁶, within a few
  per cent of the measurements.
* Reynolds' analogy in the same form, St Pr^0.4 = C_f/2, with the run's own skin friction. It
  checks the heat transfer against the momentum transfer of the same solution.

This case replaces the Vogel & Eaton heated step, whose measurements are not openly available.
Case files: [`validation/fv-heated-plate/`](validation/fv-heated-plate/), test
`fv/tests/heat_plate.rs`.

Stanton number St = q/(U ΔT) on the plate:

| Wall | x (Re_x) | St | Kays & Crawford | Reynolds' analogy |
|---|---|---|---|---|
| Resolved sublayer, y+ ≈ 1 (80 cells) | 0.5 (2.5·10⁶) | 1.7875·10⁻³ | +3.4 % | +4.5 % |
| | 0.97 (4.85·10⁶) | 1.6189·10⁻³ | +6.9 % | +4.3 % |
| | 1.5 (7.5·10⁶) | 1.5204·10⁻³ | +9.5 % | +4.1 % |
| Wall function, y+ ≈ 40 (30 cells) | 0.5 | 1.7408·10⁻³ | +0.7 % | −0.7 % |
| | 0.97 | 1.5633·10⁻³ | +3.2 % | −0.7 % |
| | 1.5 | 1.4648·10⁻³ | +5.5 % | −0.7 % |

The Stanton numbers are 3 to 7 % above the correlation up to its stated range (Re_x 5·10⁶), with the
sublayer resolved, and 1 to 3 % with the wall function; the difference grows downstream with
the Re_x^−0.2 power law, which is a fit to the middle of the range, and at x = 1.5 the plate
is past it. **They were closer to the correlation before 2026-12-19** (−0.5, +3.1 and +5.7 %
resolved; −0.9, +1.5 and +3.8 % with the wall function) because the skin friction was 4 % low then
(SST took the cell mean of its ω sources next to walls on that date, see the k-ω SST flat plate
above). The friction is TMR's now (−0.4 % at x = 0.97), which is 2.9 % above the 1/5-power-law
friction that the correlation rests on at x = 0.97 and 5.2 % above it at x = 1.5, so the heat
transfer that follows the friction is further from the correlation; against Reynolds' analogy
with the run's own friction it is where it was. With the wall function the
heat flux follows Reynolds' analogy to 0.7 %. With the sublayer resolved it is 4.1–4.5 %
above the analogy: the molecular Prandtl number then sets the conductive sublayer, which the
Pr^0.4 factor only approximates. The flow converges to round-off; the temperature residual
levels off near 10⁻⁵ from a few dozen cells at the edge of the thermal layer (T < 10⁻³, the
TVD limiter switching), and the wall heat flux moves by less than 10⁻⁷ (relative) over 50 further
iterations. Status: validated against the correlation (within 7 % up to its stated range, and within 4.5 % of
Reynolds' analogy with the run's own friction).

### Heat: heated plane channel (Gnielinski, Dittus–Boelter)

Turbulent heat transfer inside a duct: air (Pr = 0.71) enters a plane channel of height 2h with
uniform velocity at T = 0 and 5 % turbulence intensity; both walls are held at T = 1 from the
inlet. Half the channel is computed, with a symmetry plane on the centreline, 60 hydraulic
diameters long (D_h = 4h), k-ω SST. At 50 D_h the friction factor f = 8τ_w/(ρU_b²) and the
Nusselt number Nu = q D_h/(α(T_w − T_b)), with the mixing-cup temperature T_b, have stopped
changing (less than 1 % from 40 D_h). References, all open textbook correlations:

* Gnielinski (1976), Int. Chem. Eng. 16, 359: Nu = (f/8)(Re − 1000) Pr / (1 + 12.7 √(f/8)
  (Pr^(2/3) − 1)), good to about 10 %. Evaluated with the run's own f, it checks the heat
  transfer against the momentum transfer of the same solution.
* Dittus & Boelter (1930), as given by McAdams: Nu = 0.023 Re^0.8 Pr^0.4, good to 15–25 %.
* Dean (1978), J. Fluids Eng. 100, 215: the plane channel's own friction, C_f = 0.073
  Re_m^−0.25 with Re_m = U_b 2h/ν, about ±5 %.

The pipe correlations are used on the hydraulic diameter, which holds for a plane channel to
about 10 % in turbulent flow. Over this range Dean's channel friction is 0–12 % above
Petukhov's pipe friction at the same Re_Dh, f = (0.790 ln Re − 1.64)⁻², and Gnielinski with
the pipe's f gives a Nu 10–14 % below the computed values. This case replaces the Vattenfall T-junction, whose data are not
openly available. Case files: [`validation/fv-heated-channel/`](validation/fv-heated-channel/),
test `fv/tests/heat_channel.rs`.

| Re_Dh | Wall (rows) | f | vs Dean | Nu | vs Gnielinski (own f) | vs Dittus–Boelter |
|---|---|---|---|---|---|---|
| 2·10⁴ | resolved, y+ ≈ 1 (60) | 0.02901 | −0.6 % | 60.2 | +3.8 % | +8.7 % |
| 10⁵ | resolved, y+ ≈ 1 (60) | 0.01954 | +0.1 % | 208.2 | +5.7 % | +3.8 % |
| 10⁵ | wall function, y+ ≈ 40 (25) | 0.02035 | +4.2 % | 205.7 | 0.0 % | +2.5 % |
| 5·10⁵ | wall function, y+ ≈ 40 (25) | 0.01417 | +8.5 % | 721.4 | +2.4 % | −0.7 % |

Every Nusselt number is within the correlations' accuracy. The pattern matches the heated flat
plate. With the sublayer resolved the friction is Dean's within 1 %, as the flat plate's is TMR's:
it was 5.1 and 4.5 % low until 2026-12-19, when SST took the cell mean of its ω sources next to
walls (see the k-ω SST flat plate above). The heat transfer follows the friction, so against
Dittus–Boelter's fit, which is good to 15–25 % and had agreed to 0.5–4 % with a friction 5 % low, it
moved to +8.7 and +3.8 %; against Gnielinski with the run's own friction it is where it was (+3.8
and +5.7 %, before +4.5 and +6.5 %). With the wall function the friction is 4.2 and 8.5 % above
Dean's (3.1 and 7.2 % before; Dean is good to about 5 %) and the heat transfer follows Gnielinski
with the run's own friction to 2.4 %. Status: validated against the correlations.

**Liquids whose viscosity follows the temperature.** Water between 20 and 80 °C and an oil, heated and cooled by the
wall of a channel (half height 0.01 m, ten rows, 30 hydraulic diameters from the inlet), against Gnielinski's Nu
with Petukhov's f at the bulk's Reynolds and Prandtl numbers, times his factor (Pr/Pr_w)^0.11 for liquids
(`fv/tests/hot_walls.rs`, k-ω SST, all y+):

| | Wall | In | Speed | y+ of the first cell | Nu | Gnielinski | | until 2026-12-24 |
|---|---|---|---|---|---|---|---|---|
| Water, heated | 80 °C | 20 °C | 1.5 m/s | 98 | 499 | 457 | +9 % | −23 % |
| Water, cooled | 20 °C | 80 °C | 1 m/s | 28 | 352 | 354 | −1 % | +52 % |
| Oil, heated | 330 K | 285 K | 3 m/s | 103 | 789 | 727 | +9 % | −25 % |
| Oil, cooled | 275 K | 300 K | 2 m/s | 16 | 460 | 525 | −12 % | +72 % |

Until 2026-12-24 the thermal law of the wall took the Prandtl number of the fluid at the reference temperature, and y+
of the fluid at the wall. It takes both from the fluid at the mean of the wall and the cell now, as the correlations take
a fluid at its film temperature. The same test sends air, as an ideal gas at low Mach number and compressible, and as a
gas of property laws, and the oil between a thin and a thick cell, with a wall at a temperature, one that gives a heat
flux and one that takes heat from its surroundings: the heat and the shear a wall reports are the ones the equations have (within 1e-3),
they add up to what the stream carries off (within 6e-4), and in a cell of y+ below one the heat is the conduction of
the fluid itself (within 1e-3 for the gases and 2.1 % for the oil). A gas wall at 600 to 700 K gave twice the conduction there
before, and reported up to 28 % more or less heat than the stream took up.

Building this case found a bug: on a patch of kind `Symmetry` (a symmetry plane from Gmsh or
an OpenFOAM-format mesh, or built in code), the normal velocity was extrapolated from the
cells, so flow left through the plane: 7 % of the inflow at Re 10⁵ here, 34 % in a laminar
developing channel. The plane is now closed to flow (`fv/tests/simple.rs`,
`symmetry_plane_carries_no_flow`). Symmetry planes and slip walls set through the case
layer (Studio, octree meshes) were not affected, and the published RANS results (flat plates,
backward-facing step) are unchanged.

### Heat: round turbulent buoyant plume (Shabbir & George)

Warm fluid leaves a small disc in the floor slowly (radius 0.05, w₀ = 0.2, g β ΔT = 1),
rises under Boussinesq buoyancy and entrains the still surroundings. Far above the source the
plume depends only on its buoyancy flux F, and similarity (Morton, Taylor & Turner 1956) gives

  g β ΔT_c = B F^(2/3) (z − z₀)^(−5/3),   W_c = A F^(1/3) (z − z₀)^(−1/3),

with half-widths growing linearly with height. A quarter of the plume is computed with two
symmetry planes, open sides and top, k-ω SST; the measurements are taken 12 to 28 source
diameters up, with the virtual origin z₀ from the straight line of ΔT_c^(−3/5) against z.
Reference: Shabbir & George (1992), *Experiments on a round turbulent buoyant plume*, NASA TM
105955, openly available on NTRS (J. Fluid Mech. 275, 1994): B = 9.4, A = 3.4, half-widths
0.101 z (buoyancy) and 0.1075 z (velocity). Earlier experiments quoted there give B = 8.8 to
11.0 and A = 3.4 to 3.85. This case is relevant to exhaust plumes such as the helideck
demonstration. Case files: [`validation/fv-buoyant-plume/`](validation/fv-buoyant-plume/),
test `fv/tests/heat_plume.rs` (`--ignored`, about 10 minutes).

| Mesh | B (9.4) | A (3.4) | b_T/(z − z₀) (0.101) | b_W/(z − z₀) (0.1075) | z₀ |
|---|---|---|---|---|---|
| 30² × 60 | 13.6 (+45 %) | 4.35 (+28 %) | 0.083 (−18 %) | 0.092 (−14 %) | −0.05 |
| 40² × 80 | 14.2 (+51 %) | 4.38 (+29 %) | 0.078 (−22 %) | 0.086 (−20 %) | −0.07 |

The computed plume is self-similar: B is constant to 4 % over the heights, the half-widths grow
linearly from a virtual origin just below the source, and the velocity profile is wider than
the temperature profile, as measured. But it spreads too slowly. It is 14–22 % too narrow, so
it entrains too little, and its centreline buoyancy is about 50 % too high. The finer mesh moves
further from the data. Two modelling choices merit a closer look. SST has no buoyancy terms
in its k and ω equations yet, and its turbulent Prandtl number is the boundary-layer value 0.85,
where analysis of plume data gives about 0.6 (Craske, Salizzoni & van Reeuwijk 2017, *The
turbulent Prandtl number in a pure plume is 3/5*, J. Fluid Mech.). Both are next steps.
Status: partial.

For the helideck demonstration this means the computed plume is likely too concentrated:
too warm where it reaches the deck, over too small an area.

## Compressible flow: the density-based solver

The density-based solver (`fluidcraft_fv::compressible`) solves the Euler equations of an ideal
gas for mass, momentum and total energy together, explicitly in time, on the same polyhedral
meshes as the pressure-based solver. With viscosity and heat conduction it solves the laminar
Navier–Stokes equations (two cases below), and with the k-ω SST model the turbulent ones (the three k-ω SST cases). The whole solver runs on the GPU too
(the last section). The face fluxes come from an
approximate Riemann solver: HLLC (Toro, Spruce & Speares 1994; Batten et al. 1997), HLLE
(Einfeldt 1988), Rusanov, or AUSM+-up (Liou 2006). Second order comes from least-squares
gradients of ρ, u and p with the Venkatakrishnan (1995) or Barth–Jespersen (1989) limiter, and
time from three-stage SSP Runge–Kutta (Shu & Osher 1988), with a local time step per cell for
steady runs. Two choices were made from the cases below:

* Every flux dissipates the total enthalpy ρH where the textbook HLL family dissipates the total
  energy ρE, and the HLLC energy flux is the mass flux times the upwind H. A steady flow then
  keeps H = c_p T₀ along its streamlines. With ρE the stagnation point of the Mach 3 cylinder
  below ran 3 to 5 % hot in temperature, which matters for the nose temperature of the Santa
  example.
* HLLC and AUSM+-up switch to HLLE in the cells of a strong shock and their neighbours (a face
  pressure ratio below 0.7), after Quirk (1994). Pure HLLC grows a carbuncle on the Mach 3
  cylinder, the known failure of the sharpest Riemann solvers at strong shocks that lie along
  the grid: on the first mesh its stagnation pressure came out 11 % low.

The references here are exact: the Riemann problem and the normal- and oblique-shock relations,
computed by `fluidcraft_case::gas`, whose unit tests check them against Toro's and Anderson's
tables. Test file `fv/tests/euler.rs`.

### Compressible: Sod shock tube

The shock tube of Sod (Toro 2009, test 1 of table 4.3): left (ρ, u, p) = (1, 0, 1), right
(0.125, 0, 0.1), γ = 1.4, membrane at x = 0.5, one row of cells from 0 to 1, Courant number 0.5,
compared at t = 0.2 with the exact solution: a rarefaction, a contact surface and a shock.
Case files: [`validation/euler-sod-shock-tube/`](validation/euler-sod-shock-tube/).

| Flux | Limiter | Cells | L1 error of ρ | Star-region pressure |
|---|---|---|---|---|
| HLLC | Venkatakrishnan | 200 | 0.0034 | +0.010 % |
| HLLE | Venkatakrishnan | 200 | 0.0035 | 0.000 % |
| Rusanov | Venkatakrishnan | 200 | 0.0043 | −0.003 % |
| HLLC | Barth–Jespersen | 200 | 0.0028 | |
| HLLC | none (first order) | 200 | 0.0141 | |
| HLLC | Venkatakrishnan | 400 | 0.0018 | |

Doubling the cells cuts the error by 1.9; with a shock and a contact in the solution the L1
error falls at best in proportion to the cell size. Rusanov, the most diffusive flux, has a
quarter more error than HLLC and HLLE, and the Barth–Jespersen limiter, which never smooths an
extremum, is sharper than Venkatakrishnan's. Status: verified.

### Compressible: transient Sod shock tube through the case solver

The same shock tube, now as a run of a case, the way Studio, the command line and the MCP server drive the
density-based solver in a transient run: the wind-tunnel template with transient inviscid physics, a tube of
200 × 1 cells with Sod's states in air (left 1 bar and 300 K, right an eighth of the density and a tenth of the
pressure), and the run's own time step, 1/40 of the time to t = 0.2 √1.4 / a_left. That step is more than twice the
stable one, so the solver sub-cycles Runge–Kutta steps to reach it (198 of them for the 40 steps of the run), and the
first ten are first order, as the steady-state start is. Half-way a restart file is written; a fresh solver reads it
and runs the other half. Case files: [`validation/euler-sod-transient-case/`](validation/euler-sod-transient-case/),
test `a_transient_case_runs_the_sod_shock_tube_through_the_solver_contract` in `fv/tests/euler.rs`.

| Quantity | Computed | Exact |
|---|---|---|
| L1 error of the density, over the left density | 0.0052 | 0 (0.0034 for the direct run at Courant 0.5) |
| Pressure on the plateau between the fan and the shock | +0.016 % | star-region pressure of the Riemann problem |
| Mass change | 4·10⁻¹⁵ | 0 |
| Restart half-way: steps, time and every conservative variable at the end | equal to the uninterrupted run | bit for bit |

The restart check found a defect: the restart file stored the number of steps of the run where the solver counts
Runge–Kutta steps, so a restarted transient run read 40 steps as 40 Runge–Kutta steps and replayed its first-order
start. The file now stores both. Before this case the transient solver had been run only through the direct call of
the explicit scheme (`Euler::run_to`), never through the case's solver contract. Status: verified.

### Compressible: oblique shock on a ramp

Air at Mach 2 (1 bar, 300 K) meets a 10° ramp: the exact answer is an attached oblique shock at
β = 39.31° with p₂/p₁ = 1.7066 behind it (Anderson, *Modern Compressible Flow*, ch. 4). The
channel is 1.5 × 1 m with the ramp from x = 0.5 m, 90 × 60 cells, slip walls, supersonic
outflow, local time steps at Courant number 0.8. The pressure is averaged along the ramp wall
behind the shock (x 0.8–1.4 m). Case files:
[`validation/euler-oblique-shock-ramp/`](validation/euler-oblique-shock-ramp/).

| Flux | p₂/p₁ on the ramp | Error | Iterations to a residual drop of 10⁻⁴ |
|---|---|---|---|
| HLLC | 1.7067 | +0.01 % | 505 |
| HLLE | 1.7068 | +0.02 % | 503 |

Status: verified.

### Compressible: bow shock in front of a cylinder at Mach 3

Air at Mach 3 (1 bar, 250 K, total temperature 700 K) flows onto a circular cylinder of radius
R = 1 m. A detached bow shock stands in front of it, and the air comes to rest at the stagnation
point behind the normal part of the shock. The front half is meshed in polar cells out to
r/R = 3 + 3.5 (1 − cos θ), θ measured from the stagnation line: 3 R in front and 6.5 R at the
shoulders, where the flow leaves supersonic. Slip wall on the body, local time steps at Courant
number 0.6, Venkatakrishnan limiter, 12 000 iterations. References:

* the stand-off distance from Billig's correlation for cylinders, Δ/R = 0.386 exp(4.67/M²) =
  0.6485 at Mach 3 (Billig 1967, *J. Spacecraft Rockets* 4(6)), a fit to wind-tunnel
  measurements;
* the stagnation pressure from the Rayleigh pitot formula, p₀/p∞ = 12.061 (exact);
* the stagnation temperature, 700 K (exact: the total enthalpy is constant in steady inviscid
  flow).

Case files: [`validation/euler-cylinder-bow-shock/`](validation/euler-cylinder-bow-shock/), test
`bow_shock_in_front_of_a_cylinder_at_mach_3` (`--ignored`, about 4 minutes).

| Flux | Cells | Stand-off Δ/R | Stagnation p/p∞ | Stagnation T | Residual drop |
|---|---|---|---|---|---|
| HLLE | 120 × 80 | 0.6991 (+7.8 %) | 12.011 (−0.42 %) | 698.6 K (−0.21 %) | 2.5·10⁻⁴ |
| HLLE | 240 × 160 | 0.6973 (+7.5 %) | 11.996 (−0.54 %) | 698.7 K (−0.19 %) | 4.9·10⁻³ |
| HLLC with the switch | 120 × 80 | 0.6990 (+7.8 %) | 12.012 (−0.41 %) | 699.5 K (−0.07 %) | 5.7·10⁻⁴ |
| HLLC with the switch | 240 × 160 | 0.6974 (+7.5 %) | 12.056 (−0.04 %) | 700.3 K (+0.04 %) | 5.6·10⁻³ |
| AUSM+-up with the switch | 120 × 80 | 0.6993 (+7.8 %) | 11.995 (−0.55 %) | 699.7 K (−0.04 %) | 4.5·10⁻³ |
| HLLC without the switch | 120 × 80 | 0.7016 (+8.2 %) | 11.874 (−1.55 %) | 697.9 K (−0.30 %) | 3.3·10⁻² |

The residual levels off at these values, so the test runs a fixed 12 000 iterations. The same
check at other Mach numbers, HLLE on 120 × 80 cells:

| Mach | Stand-off Δ/R (Billig) | Stagnation p/p∞ (pitot) | Stagnation T (exact) |
|---|---|---|---|
| 2 | 1.3264 (1.2406, +6.9 %) | 5.627 (5.640, −0.23 %) | 449.1 K (450.0 K, −0.20 %) |
| 3 | 0.6991 (0.6485, +7.8 %) | 12.011 (12.061, −0.42 %) | 698.6 K (700.0 K, −0.21 %) |
| 6 | 0.4458 (0.4395, +1.4 %) | 46.088 (46.815, −1.55 %) | 2037 K (2050 K, −0.62 %) |

**Stand-off.** The shock stands 7.5 to 8 % further out than Billig's correlation gives, with
every flux, and the two grids differ by 0.3 %, so it is not a grid error. The difference is 7 %
at Mach 2 and 1.4 % at Mach 6. Billig's formula is a fit to measurements; whether the 7 to 8 %
at Mach 2 and 3 belongs to the solver or to the fit needs an exact inviscid reference, which
this case does not have yet.

**Stagnation pressure, and a lesson about the mesh.** Every flux with the switch comes within
0.6 % of the pitot value, HLLC within 0.04 % on the fine grid. Along the stagnation line the
total pressure behind the captured shock is 0.14 to 0.18 % below the normal-shock value (HLLE
and HLLC, 120 × 80; at Mach 6 it wanders by ±1.5 %). The first version of this mesh had its
outer boundary at 3 + 3.5 |sin θ|, which has a corner on the stagnation line: every row of cells
bent there, so the bow shock crossed the cells at ±33° just where the stagnation streamline
passes through it. On that mesh the total pressure right behind the shock was 5 to 6 % too
high on both grids and the stagnation pressure 1 to 5 % high, more with the fluxes that
dissipate less (HLLE +0.9 to +1.2 %, HLLC +3.6 to +4.6 %). The same corner made a false jet along
the stagnation line in the heat-flux case below. A mesh around a blunt body should run smoothly
across the stagnation streamline.

**Stagnation temperature.** Within 0.2 % at Mach 2 and 3 and 0.6 % at Mach 6, because every flux
keeps the total enthalpy. With the textbook ρE dissipation the same HLLE run gave 720.9 K at the
wall (+3.0 %, on the first mesh) and 6 % too much right behind the shock at first order.

Without the switch to HLLE at strong shocks HLLC does not settle: the residual stalls at
3·10⁻² and the total pressure behind the shock wanders by ±3 % along the stagnation line, the
start of the carbuncle (on the first mesh it grew into a full one, with the stagnation pressure
11 % low). The Santa example uses HLLE, the most robust of the four on blunt bodies. Status:
partial (the stand-off misses Billig's correlation by 7.5 %).

### Compressible: laminar flow, viscosity and heat conduction

With viscosity the solver adds the viscous fluxes of the Navier–Stokes equations to the
convective ones: the Stokes stress τ = μ(∇u + ∇uᵀ) − ⅔μ(∇·u)I and the heat conduction k∇T, with
μ(T) from the material (Sutherland's law for air) and k = μ c_p/Pr. The gradients at a face are
the mean of the two cells' least-squares gradients, with the component along the line between
the cell centres replaced by the difference of the two values (Blazek 2015, ch. 5, viscous
fluxes on unstructured meshes), so that the two cells couple directly. A wall holds the gas
(no slip; it may slide) and is held at a temperature, lets a given heat flux in, or none
(adiabatic); the local time step also respects the viscous limit. Test file `fv/tests/navier_stokes.rs`.

#### Compressible: Couette flow heated by friction

Air between a wall at rest and one sliding at U = 300 m/s, gap h = 20 μm, both walls at
300 K, constant μ = 1.8·10⁻⁵ Pa·s and Pr = 0.72. The exact steady flow (White, *Viscous Fluid
Flow*, 3rd ed., ch. 3): the velocity grows linearly across the gap, friction heats the gas to the
parabola T = T_w + Pr U²/(2 c_p) η(1 − η) (8.06 K at mid-gap), the shear is μU/h = 270 Pa on both
walls and each wall takes away μU²/(2h) = 40.5 kW/m², half the friction work. The flow runs along
z, out of the plane of a 2D mesh one cell wide and 16 cells across, so this checks the viscous
fluxes, the moving wall and the wall temperature without any inflow. Case files:
[`validation/ns-couette-heating/`](validation/ns-couette-heating/).

| Quantity | Computed | Exact |
|---|---|---|
| Velocity, worst cell | 2.7·10⁻¹⁰ U off | linear |
| Temperature, worst cell | 0.39 % of the rise off | parabola, 8.062 K rise |
| Wall shear, both walls | ±270.0000 Pa | ±270.0000 Pa |
| Heat flux into the gas, both walls | −40 500.0 W/m² | −40 500.0 W/m² |

Status: verified.

#### Compressible: laminar flat plate at Mach 2

Air at Mach 2 and 300 K along an insulated flat plate 1 m long at a Reynolds number of 10⁵, with
Sutherland's law and Pr = 0.72. The reference is the compressible similarity solution of the
laminar boundary layer in Howarth–Dorodnitsyn variables (White, *Viscous Fluid Flow*, 3rd ed.,
ch. 7), which the test solves from its two ordinary differential equations by shooting: it
gives c_f √Re_x = 0.6305 and an adiabatic wall at T_w/T_e = 1.6761 (recovery factor 0.845, near
the √Pr = 0.849 of the usual estimate), and Blasius' 0.664 in the incompressible limit, which
the test checks too. The mesh is 2D, 110 × 56 cells, the rows growing 1:40 from the plate (first
cell 0.5 mm, about fifty times thinner than the boundary layer at the plate's end) to the top at
0.3 m, which is high enough that what the free-stream top reflects of the Mach wave from the
leading edge lands behind the plate. The plate starts 0.1 m behind the inlet (slip wall ahead of
it); free stream at the inlet and the top, supersonic outflow, HLLC, until the density residual
has fallen eight orders. The values are means over x = 0.2 to 0.8 m. Case files:
[`validation/ns-flat-plate-mach2/`](validation/ns-flat-plate-mach2/), test
`laminar_flat_plate_at_mach_2_matches_the_similarity_solution` (`--ignored`, about 70 s).

| Quantity | Computed | Similarity solution | Error |
|---|---|---|---|
| Skin friction c_f √Re_x | 0.6309 | 0.6305 | +0.06 % |
| Adiabatic wall temperature T_w/T_e | 1.6730 | 1.6761 | −0.19 % |

The residual fell eight orders in 11 986 iterations (69 s on 4 cores). Behind x = 0.8 m the
reflection from the top arrives: c_f √Re_x is 3 % high at x = 0.9 m. With a top at 0.15 m it
came down at x ≈ 0.45 m instead, where c_f rose 2.6 % above the rest. The same similarity
solution with a constant viscosity gives c_f √Re_x = 0.550 at Mach 2 and 0.435 at Mach 3.5
(−13 % and −26 % against Sutherland's law), which is the advisor's reason to warn about a
constant viscosity in hot compressible flow.
Status: verified.

#### Compressible: heat flux at the stagnation point of a cylinder at Mach 3.5

Air at Mach 3.5 and −10 °C, as in the Santa example, but at 1 kPa (about 30 km up), flows onto
the front half of a circular cylinder held at 300 K: Rudolph's nose, R = 5.5 cm (Reynolds number
5·10⁴ on the radius), with Sutherland's law and Pr = 0.72. The reference is the laminar boundary
layer at a two-dimensional stagnation point with properties that change with temperature: the
similarity solution in Levy–Lees variables (White, *Viscous Fluid Flow*, 3rd ed., ch. 7), which
the test solves by shooting. At constant properties it gives Hiemenz's wall shear
f″(0) = 1.2326, which the test checks. The heat flux into the wall is q = c_p T₀ s √(ρ_e μ_e a):
the edge is the gas at rest at the total temperature T₀ = 907.9 K and the stagnation pressure,
a = du_e/dx is the velocity gradient along the wall at the stagnation point, and
s = C g′/Pr at the wall is 0.4708 for this wall (T_w/T₀ = 0.330). Fay & Riddell's (1958) formula
for a sphere is the axisymmetric counterpart of the same solution; both give the heat flux as
1/√R, since a goes as 1/R, which is why the nose is the hottest part of the team.

The test takes p_s and a from the run itself, from a fit of p = p_s − c sin²θ + d sin⁴θ to the
wall pressure within 20° of the stagnation line (a = √(2c/ρ_e)/R), so it checks the boundary
layer and leaves the shock layer to the inviscid case above. Newton's estimate,
a = √(2(p_s − p∞)/ρ_e)/R, gives 75.7 kW/m² at the pitot pressure. The mesh is polar, as for the
inviscid cylinder: 96 cells around the half, twice as fine at the stagnation line as on
average, the rows growing by 10 % from 10 μm at the wall (74 rows) out to
r/R = 3 + 3.5 (1 − cos θ). Free stream on the outer arc, supersonic outflow at the shoulders,
HLLC with the switch to HLLE at strong shocks, until the density residual has fallen six
orders. The heat flux at the stagnation point is the mean of the two wall faces next to the
line. Case files:
[`validation/ns-stagnation-heat-cylinder/`](validation/ns-stagnation-heat-cylinder/), test
`stagnation_point_heat_flux_on_a_cylinder_at_mach_3_5_matches_the_similarity_solution`
(`--ignored`, about 6 minutes).

| Flux | Mesh | q at the stagnation point | Similarity, the run's edge | Error | a / Newton | p_s / pitot | Iterations to 10⁻⁶ |
|---|---|---|---|---|---|---|---|
| HLLC | 96 × 74 | 74.5 kW/m² | 74.7 kW/m² | **−0.3 %** | 0.985 | 0.990 | 17 536 |
| HLLC | 96 × 144: 5 μm, rows growing 5 % | 74.7 kW/m² | 75.1 kW/m² | **−0.5 %** | 0.989 | 0.995 | 29 841 |
| HLLE | 96 × 74 | 85.0 kW/m² | 74.5 kW/m² | +14.0 % | 0.982 | 0.989 | 14 164 |
| AUSM+-up | 96 × 74 | | | | | | stalls at a third of the start |

The heat flux is highest at the line and falls smoothly along the wall: on the finer mesh
74.7 kW/m² at 0.5°, 73.2 at 10° and 64.4 at 26°.

**The flux.** HLLE smears the thermal boundary layer. Its dissipation does not vanish across a
contact surface: where the gas is slow it adds about (c/2)Δρ to the mass flux, and the density
changes steeply across a boundary layer cooled by the wall. That puts the heat flux 14 % too
high on the nose, and about 40 % on a body ten times as large (32.8 kW/m² after 42 000
iterations against about 23.6). HLLC keeps contact surfaces and shear layers sharp. The split is
the one Xie, Zhang, Tian & Li (2021, arXiv:2103.06374) describe for hypersonic heating: the
dissipative fluxes (HLL, HLLE, Rusanov) resist shock instabilities but smear boundary layers,
the sharp ones (HLLC, Roe) are more prone to shock instabilities. The advisor warns about HLLE
and Rusanov in laminar compressible flow (`bp.physics.laminar_gas_flux`).

**The mesh at the stagnation line.** The first mesh for this case had the corner of the Mach 3
cylinder's first mesh (outer boundary 3 + 3.5 |sin θ|), which bends every row at the line. With
HLLC the total pressure then rose along the stagnation line towards the wall instead of keeping
its value behind the shock, the wall pressure had a narrow peak at the line that grew taller and
narrower as the mesh was refined, and the heat flux there came out 87.3 kW/m², 17 % above the
smooth mesh's (every flux showed some of it). Errors of this kind are known from the
irregular grids of hypersonic codes: on a cylinder at Mach 17.6, Mazaheri & Kleb (2007, AIAA
2007-4462) found the heat flux up to 18 % off from irregularities in the grid and its alignment
with the bow shock, while the surface pressure hardly changed.

**A larger body does not settle.** At R = 0.55 m (Reynolds number 5·10⁵; first cell 31.6 μm, the
same cells across a boundary layer that grows as √R) HLLC does not converge. On the nose's mesh,
whose cells at the bow shock are about twice as deep across the shock as they are wide along
it, the shock bulges forward at the line (stand-off 0.62 R against the nose's 0.60 R) and a jet
runs down the line: after 60 000 iterations the heat flux at the stagnation point still swings
between 27 and 39 kW/m², against 23.6 from the similarity solution. With the rows' growth stopped
where the cells at the shock are as deep as they are wide (131 rows), the jet is gone and the
wall pressure falls from the line as Newton's estimate has it (a within 2 %), but the residual
stalls at 10⁻³ and the heat flux wanders between 23.0 and 24.3 kW/m² (mean 23.7, within 1 % of
the similarity solution). The nose on that mesh wanders by ±2 % around 74.6 kW/m², and the ratio
of the two means, 3.15, is the √10 = 3.16 of the 1/√R law. A blend of HLLE and HLLC tried for
this case (HLLE across compressions, HLLC across shear layers) did not settle the large body
either. Status: verified for the nose (the heat flux against the similarity solution, on two
meshes); partial for the larger body, where the run has to be averaged.

### Compressible k-ω SST: decay of k and ω against the exact solution

The k-ω SST model of the density-based solver (Menter, Kuntz & Langtry 2003, in the conservative form of the NASA
Turbulence Modeling Resource, see [the model's page](docs/models/compressible-sst.md)) carries ρk and ρω as two more
variables of each cell. Far from walls the blending function F1 is 0 and, without shear, the two equations reduce to
dk/dt = −β* ω k and dω/dt = −β₂ ω² along the gas's path (β* = 0.09, β₂ = 0.0828), with the exact solution
ω = ω₀/(1 + β₂ ω₀ t) and k = k₀ (1 + β₂ ω₀ t)^(−β*/β₂). That checks the source terms, the point-implicit destruction,
the time stepping and the transport of the two variables by the flow's mass flux. Case files:
[`validation/ns-sst-decay-exact/`](validation/ns-sst-decay-exact/), tests in `fv/tests/compressible_sst.rs`.

| Test | Set-up | Error against the exact solution |
|---|---|---|
| In time | closed box of gas at rest, 2 × 2 × 2 cells, k₀ 5, ω₀ 200, to β₂ ω₀ t = 2.5 (ω to 0.286 of its start, k to 0.256) | Courant 0.8 (394 steps): k +1.2·10⁻³, ω +9.5·10⁻⁴; Courant 0.4 (787 steps): +6.0·10⁻⁴, +4.7·10⁻⁴ |
| Along a stream | Mach 0.3 through 2 m, k₀ 1, ω₀ 2400, four flow-through times | worst along the channel, 20 cells: k 6.3 %, ω 5.9 %; 40 cells: 4.0 %, 3.7 % |
| Along a stream, through the case | the wind-tunnel template with k-ω SST, free-stream inlet with intensity 1 % and viscosity ratio 40 (k₀ 1.627, ω₀ 2560), 40 cells, steady | worst k 4.2 %, ω 3.9 %; ω at the outlet 0.20 of its inlet value |

In time the error is first order in the step (half the step, half the error). Along the stream it is the first-order
upwind transport of the model (the turbulence variables are first order in space by design, so that they stay
positive at shocks); the error falls with the cell size, by 1.6 from 20 to 40 cells. The case test also checks that the
inlet's k and ω are what the case works out from the intensity and the viscosity ratio. Status: verified.

### Compressible k-ω SST: a case on the solver contract

A case with k-ω SST runs on the density-based solver: the physics' turbulence choice builds the model, the plate gets
the turbulent fields and a wall y⁺, the friction of the boundary layer is that of a turbulent one, and a restart file
carries ρk and ρω. The wind-tunnel template at Mach 2, 300 K and 1 kPa over a plate held at 350 K on a coarse mesh
(40 × 24 cells, the first cell about nine wall units high), laminar and k-ω SST, 500 iterations each. Case files:
[`validation/ns-sst-case-coupling/`](validation/ns-sst-case-coupling/), test
`a_case_with_k_omega_sst_runs_with_turbulent_friction_and_a_wall_y_plus` in `fv/tests/compressible_sst.rs`.

| Quantity | Computed |
|---|---|
| Friction drag of the plate, laminar / k-ω SST | 0.0834 N / 0.3148 N: ratio 3.78 (the test asks for more than 2) |
| Wall y⁺ on the plate | 8.65 to 10.12, on the plate's faces and nowhere else |
| Fields | Turbulent kinetic energy, Specific dissipation rate, Turbulent viscosity (and its ratio), Wall distance, Wall y+ |
| Restart | the writer's ρk, ρω equal the reader's, and after one more step flow and turbulence are equal bit for bit |

There is no published value for this one: it is the regression check of the wiring from the case to the solver (the
numbers of the model are in the exact-decay and flat-plate cases). Status: partial: all of its checks pass, but none is a published value, so it does not count as validation of the model.

### Compressible k-ω SST: supersonic flat plates (NASA TMR 2DZPH)

The turbulent boundary layer of the density-based solver's k-ω SST, where density and viscosity change across the
layer: the NASA Turbulence Modeling Resource's case 2DZPH, a zero-pressure-gradient flat plate at high Mach number
([page](https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html)). Air at 300 K and 15 million per metre, fully
turbulent from the leading edge, skin friction c_f = τ_w/(½ρ∞U∞²) against Re_θ from 4000 to 13 000 and the velocity
profile u⁺ = u/u_τ against y⁺. Two references, both the Resource's own files: **van Driest II**, the compressible-flow
correlation (the test computes it from its formula and checks the Resource's file to 10⁻⁶), and the Resource's
**CFL3D** results with SST-Vm on its finest grid (the Resource's name for the standard SST with the vorticity in the
production and without the ⅔ρk terms in the momentum and energy equations; the files still say `sstv`; this solver
has the strain rate where SST-Vm has the vorticity and leaves out the same terms, which in a thin shear layer comes
to the same). Three plates: Mach 2 with the wall at the Resource's recovery temperature (T_w/T∞ 1.712), and Mach 5
with T_w/T∞ 2.725 and 5.45 (the recovery temperature); the cold Mach 5 plate (1.09) is not run. A slip floor 0.05 m
ahead of the leading edge, the Resource's free-stream k and ω at the inlet and the top, supersonic outflow, HLLC with
the HLLE switch at shocks, Venkatakrishnan limiter, local time steps at Courant 0.8 until the friction at three
quarters of the plate changes by less than 2·10⁻⁴ per 2000 iterations. The first cell is at y⁺ about 1 (0.9 to 1.2
from Re_θ = 2000 on) with 40 to 60 cells across the layer; one more run has a first cell a quarter as high. Case files:
[`validation/ns-sst-flat-plate-2dzph/`](validation/ns-sst-flat-plate-2dzph/), tests in
`fv/tests/compressible_sst_plate.rs` (`#[ignore]`d, four to nine minutes each on four cores).

c_f from Re_θ 5000 to 12 000 (six stations, the plates reach Re_θ 14 800 to 15 500), mean and (worst) difference; u⁺ at
y⁺ 10, 30, 100 and 300 at Re_θ 10 000, against CFL3D:

| Plate | Cells | First cell, y⁺ | Iterations | c_f against CFL3D | against van Driest II | u⁺ against CFL3D |
|---|---|---|---|---|---|---|
| Mach 2, T_w/T∞ 1.712 | 160 × 60 | 8 µm, 0.9–1.1 | 20 000 | +0.3 % (0.7 %) | −2.4 % (3.0 %) | −0.9, −0.6, −0.4, −0.2 % |
| Mach 2, T_w/T∞ 1.712 | 160 × 80 | 2 µm, 0.23–0.28 | 28 000 | +0.3 % (0.7 %) | −2.4 % (3.0 %) | −0.5, −0.6, −0.4, −0.2 % |
| Mach 5, T_w/T∞ 2.725 | 200 × 64 | 18 µm, 0.99–1.20 | 14 000 | −0.2 % (0.4 %) | +0.1 % (1.1 %) | −0.4, −0.1, +0.1, +0.3 % |
| Mach 5, T_w/T∞ 5.45 | 200 × 64 | 43 µm, 0.97–1.15 | 12 000 | −0.1 % (0.5 %) | −2.6 % (4.3 %) | −0.7, −0.2, 0.0, +0.2 % |

The Mach 2 plate with the finer wall, station by station:

| Re_θ | c_f | CFL3D SST-Vm | difference | van Driest II | difference |
|---|---|---|---|---|---|
| 4 994 | 0.002176 | 0.002160 | +0.7 % | 0.002244 | −3.0 % |
| 5 970 | 0.002105 | 0.002092 | +0.6 % | 0.002163 | −2.7 % |
| 7 026 | 0.002041 | 0.002033 | +0.4 % | 0.002094 | −2.5 % |
| 8 023 | 0.001992 | 0.001987 | +0.3 % | 0.002040 | −2.3 % |
| 9 970 | 0.001918 | 0.001915 | +0.1 % | 0.001956 | −2.0 % |
| 12 005 | 0.001857 | 0.001858 | −0.05 % | 0.001888 | −1.6 % |

The skin friction is within 0.7 % of CFL3D's SST-Vm at every station of every plate: the same at every Reynolds number
between Re_θ 5000 and 12 000, at Mach 2 and 5, at wall temperatures from 1.7 to 5.5 times that of the free stream, and
the same with the first cell at y⁺ about 1 as with one a quarter as high (the two Mach 2 plates differ by 0.1 point or
less at every station). The u⁺ profile is within 1 % of CFL3D's at every y⁺ from 10 to 300. **Before 2026-12-19 it was
4.7 to 5.2 % below CFL3D on the three plates with the first cell at y⁺ about 1 (1.8 % on the plate with the finer wall),
with u⁺ 3 to 4 % high.** The offset changed with neither the Mach number nor the wall temperature, which pointed away from
what is new in this solver (the variation of density and viscosity, the heat conduction), and it changed with the first
cell exactly as in the pressure-based solver on the incompressible plate (4.3 % low at y⁺ 1, 2.2 % at 0.25, 0.8 % at 0.05).
The cause was shared by both solvers: the production and the destruction of ω were taken at the cell centre, and in the
viscous sublayer, where ω ∝ 1/y², the centre value of the destruction in the second cell is two thirds of the cell's mean,
so the solution made up for it with an ω 20 to 30 % too high in the buffer layer. Both solvers now take the mean of the two
sources over the cell for the profile of ω around it (see the k-ω SST flat plate above). Against van Driest II the
differences are larger than to CFL3D on the Mach 2 plate and the hot Mach 5 plate, because the Resource's own CFL3D lies
below the correlation there: 3.7, 0.8 and 3.7 % below at Re_θ 5000 on the three plates (Mach 2, warm, hot) and 2.0 % below,
1.2 % above and 1.6 % below at Re_θ 10 000. A turbulence model is not expected to follow the correlation closer than the
scatter of such models, a few per cent.

Not covered: the plates are fully turbulent from the leading edge (the model has no transition); the cold Mach 5
plate and the Bachalo–Johnson transonic bump (separation) are not run; the solver is wall-resolved only (no wall
functions, the advisor asks for y⁺ of 2 or less); one mesh per plate with no study of the cell count along the plate
(the trial runs showed no dependence of the friction at y⁺ about 1 on it); the CFL3D u⁺ is read at its own station (Re_θ
about 10 350 at Mach 2 and 12 050 at Mach 5), where the solver's profile is taken at Re_θ 10 000, which moves the log
layer by less than half a per cent. Status: validated (partial before 2026-12-19). The target is the incompressible plate's,
within 3 % of CFL3D with the wall resolved: all four plates meet it (0.7 % worst), with the first cell at y⁺ about 1,
which is what the automated mesh and the advisor ask of this model, and at a quarter of it.

### Compressible flow on the GPU (density-based solver, `gpu` feature)

A model is done with validation *and* GPU support, or a written reason to stay on the CPU. The density-based solver is on the device whole:
inviscid, laminar and k-ω SST flow, steady (a local time step) and in time (the device finds its own stable step), the four flux schemes with
the shock switch, the limiters, hexahedral, tetrahedral and polyhedral meshes, slip and no-slip walls (adiabatic, held temperature, heat flux,
a wall that slides), free-stream, outflow and total-pressure boundaries, constant, Sutherland and power-law viscosity, ρk and ρω, and the
pressure, shear and heat flux of the wall faces for forces and wall reports. The case solver takes it as **Run on** (automatic from 50 000
cells) with 64-bit numbers only. Run on 2026-12-19 on a software Vulkan device (lavapipe, 64-bit shaders; the 32-bit kernels, which the
solver does not offer, in brackets) from the same start on both solvers, the largest difference of any field over the field's largest value
(`fv/tests/gpu_gas.rs`, `api/tests/fv_gpu_run.rs`):

| Case | Result |
|---|---|
| Ramp (oblique shock), 30 × 20 cells, 48 iterations (first order, Barth–Jespersen, Venkatakrishnan) | 3.6e-14 (1.0e-5) |
| HLLC, HLLE, Rusanov and AUSM+-up, each with and without the shock switch, 24 × 16 cells, 20 iterations | at most 2.5e-15 (2.0e-6) |
| Subsonic duct with a stagnation inlet and a pressure outlet, 24 × 8 cells, 40 iterations | 1.1e-14 (1.2e-5) |
| Couette flow (a wall that slides), 12 cells, 120 iterations | 0 (1.1e-5) |
| Laminar plate, 40 × 24 cells, 30 iterations: adiabatic, held at 450 K and a heat flux; Sutherland, power-law and constant viscosity | at most 4.0e-15 (2.3e-6) |
| Distorted tetrahedral and polyhedral blocks, 20 iterations | 2.2e-15 and 1.1e-15 (2.6e-6 and 8.4e-7) |
| k-ω SST plate, 40 × 24 cells, 36 iterations, adiabatic and held at 1.5 times the free stream's temperature | 1.4e-11 and 1.4e-11 (3.0e-3 and 2.0e-3: why the solver offers 64-bit numbers only) |
| k and ω decaying in a closed box and along a stream (the exact-decay cases) | 0 and 0 (1.0e-6 and 6.8e-7) |
| Sod's shock tube in time, 80 cells, 25 steps, HLLC and Rusanov | 0 and 4.4e-16 (2.1e-6 and 1.6e-6) |
| Pressure, shear and heat flux of the wall faces (the loads): ramp, Couette flow, plate adiabatic, held and with a heat flux, k-ω SST plate | at most 2.3e-14 (1.4e-4 at the sliding wall) |
| Through the case solver's contract: 40 steps of the ramp, the plate and the k-ω SST plate, 10 to 19 fields and the forces of every step | 7.6e-15, 2.2e-14 and 2.7e-14 |
| Sod through the contract in time, 8 steps (each of several stable ones), ten fields | at most 1.7e-14 (the Schlieren field) |
| A supersonic ball in a tunnel through the commands (inviscid, laminar, k-ω SST, 30 steps): the probes and the forces of the last step | within 1e-8 (the test's limit) |
| A restart file written on the GPU goes on on either device; a run that loses the device goes on on the CPU from the state it had; a state that turns unphysical is reported as the CPU reports it, with the place and the remedy | pass |
| **The Mach 2 plate of the Turbulence Modeling Resource (160 × 60 cells, first cell at y⁺ 1, 20 000 iterations), the CPU and the RTX 4070 Ti** | c_f 1.8e-13, Re_θ 1.2e-12 and y⁺ 8.8e-14 apart; residual down 6.7 orders; c_f 4.7 % below CFL3D (worst 4.8 %), 7.2 % below van Driest II (worst 8.1 %), u⁺ 2.8, 3.8, 3.5 and 3.2 % high at y⁺ 10, 30, 100 and 300: the CPU's verdict (`the_plate_at_mach_2_on_the_gpu_is_the_plate_of_the_cpu`) |

**Speed.** Measured on 2026-12-19 on an NVIDIA GeForce RTX 4070 Ti (12 GB) through Mesa's Direct3D 12 layer in WSL2, against an Intel Core i9-13900F,
with `gpu_gas_bench` (`fv/examples/gpu_gas_bench.rs`: the flat plate at Mach 2 of the agreement tests, 1.1 m long, graded towards the wall, in two
dimensions with one cell across and in three as a strip with symmetry planes; second order, HLLC, Venkatakrishnan; 100 iterations timed after 10 of
warm-up). The CPU time is its best over the thread counts tried, 4, 8, 16 and 32, and over the runs (the CPU solver gets slower with more threads on small
grids: the 9 600-cell plate takes 6.9 ms per iteration on 4 threads, 13.2 on 8, 67 on 16 and 148 on 32; fewer than 4 were not tried); the device times are the median of four to six runs,
which differ by a few per cent on the large grids and by up to a factor of two on the small ones. "Case solver" is the same iteration through
`GasSolver` with the forces of the walls taken after every iteration, as a run takes them; "32-bit" is the kernels' 32-bit numbers, which the case
solver does not offer:

| Grid (cells) | CPU, best (threads) | GPU, 64-bit | Case solver | GPU, 32-bit |
|---|---|---|---|---|
| k-ω SST, 2D 200 × 100 (20 000) | 12.8 ms (4) | 4.2 ms, **3.1×** | 7.1 ms, 1.8× | 2.2 ms, 5.9× |
| k-ω SST, 2D 400 × 200 (80 000) | 40.8 ms (8) | 5.8 ms, **7.0×** | 6.4 ms, 6.4× | 3.5 ms, 11.8× |
| k-ω SST, 2D 800 × 400 (320 000) | 144.5 ms (8) | 15.5 ms, **9.3×** (20.6 M cell-iterations/s) | 16.2 ms, 8.9× | 6.6 ms, 21.9× |
| k-ω SST, 3D 128 × 64 × 32 (262 144) | 135.8 ms (8) | 15.9 ms, **8.5×** | 17.4 ms, 7.8× | 7.2 ms, 18.9× |
| Laminar, 2D 400 × 200 (80 000) | 20.6 ms (8) | 4.3 ms, **4.8×** | 4.7 ms, 4.4× | 1.6 ms, 12.6× |
| Laminar, 2D 800 × 400 (320 000) | 80.5 ms (8) | 11.4 ms, **7.1×** | 11.8 ms, 6.8× | 4.0 ms, 20.3× |
| Inviscid, 2D 400 × 200 (80 000) | 13.2 ms (8) | 3.5 ms, **3.8×** | 3.8 ms, 3.5× | 1.5 ms, 8.6× |
| Inviscid, 2D 800 × 400 (320 000) | 55.9 ms (8) | 9.2 ms, **6.1×** (34.7 M cell-iterations/s) | 9.1 ms, 6.1× | 3.3 ms, 16.7× |
| k-ω SST, 3D 192 × 96 × 64 (1.18 M) | not measured at its best count | refused (below) | not used | 18.1 ms (65 M cell-iterations/s) |
| Mach 2 plate of the Turbulence Modeling Resource, 160 × 60 (9 600), 20 000 iterations | 6.9 ms each on 4 threads (138 s) | 2.6 ms each, 51 s, **2.7×** | | |

The gain is 3 to 9 times on grids of 20 000 to 320 000 cells and about 2.7 times on the smallest (the plate), where the device's fixed cost per
iteration (a submission and a read-back, about 1.5 ms in 32-bit and 3 ms in 64-bit numbers here) is a large part of the step; the automatic device
keeps the CPU below 50 000 cells for that reason. The 3D grid of 1.18 million cells ran in 32-bit numbers only: 64-bit numbers do not fit (see
below). The 32-bit rows are 2 to 3 times faster than the 64-bit ones (the kernels are limited by memory, not by 64-bit arithmetic), and agree with
the CPU to 1e-6 for inviscid and laminar flow but only to 3e-3 for k-ω SST after 36 iterations, so a 32-bit choice, if it comes, is for inviscid
and laminar flow only.

**Limits of the device found on the way.** (1) One array of the mesh must fit into one buffer that the driver lets a shader bind: 128 MiB through
Mesa's Direct3D 12 layer in WSL2 (the card's own drivers usually allow several times that; not measured). In 64-bit numbers that is about 0.6 million cells in 2D (the
face fluxes: 7 numbers on each of the 4 faces per cell, the front and back faces of a 2D cell included) and 0.8 million in 3D (the face fluxes and
the gradients). A bigger case is refused by name (`gas-boundary-ghosts: 2564800 items of 10 numbers take 195 MiB, over the 128 MiB a shader binds
in one buffer`) and runs on the CPU: the 1600 × 800 plate and the 192 × 96 × 64 strip did so. Splitting the arrays is the way past it. (2) After
6 impulsive-start iterations of the k-ω SST plate the card's 64-bit numbers differ from the CPU's by 3e-7 (200 × 100), 4e-8 (400 × 200) and 9e-9
(800 × 400), where the software device agrees to 3e-15 at the same grids: ω is 1e9 in the wall cells at the start, and sums of such numbers depend
on the order and on the fused multiplications of the hardware. The converged plate agrees to 1.8e-13 (above), so this is the start-up transient and
not a different answer.

**What stays on the CPU** (named in the run's output): a viscosity law other than a constant, Sutherland's law or a power law, a card without 64-bit
shader floats or a software adapter (unless you pick GPU), and a case whose arrays do not fit one buffer of the card (above). Not measured: the card
through a native Vulkan or Direct3D 12 driver (all runs went through WSL2's Direct3D 12 layer), the speed of a 3D case of more than 0.8 million cells
in 64-bit numbers, and a second graphics card. Status of the density-based solver's cases: they stay as they were (the plates **partial**, the decay
cases **verified**), now with the device behind them; the GPU rows are agreement with the CPU, not a new measurement of the physics.

## Compressible flow: the pressure-based solver (ideal gas, Mach 0 to 0.8)

The finite-volume solver that works on the pressure can let a gas compress (see [the model's page](docs/models/compressible-pressure-based.md)): the density follows the absolute pressure and the temperature, the energy equation carries the heat of the pressure work and of friction, and the pressure equation takes the density's response to the pressure. This is the first step of the all-Mach solver, for flow from Mach 0 to about 0.8; shock waves are the second step, and for now the density-based solver's. The cases below follow the order of the equations: exact solutions of the conservation laws, a nozzle against the isentropic relation, the limit of low Mach number against the incompressible solver and the published cylinder benchmarks, boundary layers against a similarity solution, the Turbulence Modeling Resource and van Driest II, and the way from the case to the solver. All numbers come from the CPU in double precision; the gas does not run on the GPU yet (a run that asks for the GPU goes to the CPU and says why).

### Compressible, pressure-based: exact flows (Rayleigh flow, Couette heating and sound)

Six closed-form answers, before any wall layer or body: air at 101 325 Pa and 300 K on one-cell-thick meshes, SIMPLEC, BDF2 in time. Case files: [`validation/fv-gas-exact-flows/`](validation/fv-gas-exact-flows/), tests in `fv/tests/compressible_pb.rs` (about two minutes together).

| Test | Reference | Result |
|---|---|---|
| Gas at rest | nothing in the equations may make a flow | speed 4.9·10⁻¹⁴ m/s; pressure 2.3·10⁻¹¹ and temperature 2.8·10⁻¹³ K from the start values |
| Rayleigh flow at Mach 0.29: a duct of 1 m with a uniform heat of 8.7 MW/m³, 100 m/s and 300 K in, the reference pressure out | the exact solution of mass, momentum and total enthalpy (Shapiro 1953, ch. 8): inlet pressure 104 585 Pa, outlet 126.84 m/s and 368.67 K | rms error over the cells, as a share of the inlet speed, T₀ and the pressure drop, with 20, 40 and 80 cells: speed 2.0·10⁻³, 7.2·10⁻⁴, 2.6·10⁻⁴; temperature 2.4·10⁻⁴, 8.2·10⁻⁵, 2.9·10⁻⁵; pressure 1.0·10⁻², 3.9·10⁻³, 1.6·10⁻³ |
| Rayleigh flow from Mach 0.58 to 0.8 (200 m/s in, 21 MW/m³) | exact: inlet pressure 131 195 Pa, outlet 298.03 m/s | speed 4.0·10⁻³, 1.6·10⁻³, 6.6·10⁻⁴; temperature 6.4·10⁻⁴, 2.7·10⁻⁴, 1.2·10⁻⁴; pressure 2.8·10⁻², 1.3·10⁻², 6.3·10⁻³ |
| Couette flow with friction heating: plates 2 mm apart at 300 K, one moving at 300 m/s (4 × 40 cells) | White (2006, §3-4.1): speed U y/H, a temperature parabola with 7.93 K at the centre, wall shear 2.7 Pa, wall heat μU²/(2H) = 405 W/m² on each plate | temperature 5.2·10⁻⁴ of the rise, speed 2.2·10⁻⁷ of the wall speed, wall shear 1.1·10⁻⁵, wall heat 1.2 % (the flux is taken over half a cell of 40) |
| First standing sound mode of a closed tube (1 m, 100 cells, 0.1 % of the pressure) | period 2L/c = 5.7626 ms (Kinsler & Frey 2000, §9.2) | 5.7704 ms: **+0.13 %** |
| Decay of that mode in a viscous, heat-conducting gas (tube 1 cm, 40 cells, viscosity 900 times air's) | Stokes–Kirchhoff rate Γ = k²/(2ρ) [4μ/3 + μ(γ−1)/Pr] = 1303.4 s⁻¹ (Kinsler & Frey §8.2) | 1303.7 s⁻¹: **+0.03 %** |

The error of the duct flows falls by 2.8 for each doubling of the cells at Mach 0.29 and by 2.1 to 2.5 from Mach 0.58 to 0.8: the cells at the inlet and the outlet take first-order boundary values, which keeps the order between one and two. The temperature of the duct is compared after a (1, 2, 1)/4 filter over the cells that are not at an end: the limited-linear scheme of the scalars leaves a constant ±0.6 K odd–even pattern in a flow with no diffusion at all (a half of a per cent of the rise), as it does in the solver's variable-density mode of low Mach number, and it does not reach the speed or the pressure. The steady Mach 0.8 run settles only with the pseudo-time term of the pressure equation (a sound transit time over five), which is why the solver has it. The absorption test is the check of the viscous stress: without the dilatation's share of it (1.56 in place of 1.90 in the bracket) the rate would be 18 % low, without the conduction of the temperature wave 30 % low. Status: verified.

### Compressible, pressure-based: converging nozzle (Mach 0.3 to 0.8)

The first flow of the gas in which density, speed and temperature all change a lot, with a viscous wall: a converging nozzle of 2 m, 0.2 m high at the inlet, the wall rising as 0.2·0.49·sin²(πx/4) so that the flow area falls to 51 % of the inlet's, a symmetry plane for the axis and a no-slip wall. Inlet Mach 0.3 at 300 K and 101 325 Pa, the outlet at the static pressure of the isentropic flow (Mach 0.8008 at the exit); the rows grow 1:30 from the wall. The reference is the isentropic area–Mach relation of Shapiro (1953, ch. 4), A/A* = (1/M)[(2/(γ+1))(1 + (γ−1)M²/2)]^((γ+1)/(2(γ−1))): A/A* 2.0351 at the inlet and 1.0379 at the exit, static pressure at the exit 0.6977 of the inlet's, static temperature 270.68 K, total pressure 1.0644 times the inlet's static pressure, constant in the core. Case files: [`validation/fv-gas-nozzle/`](validation/fv-gas-nozzle/), tests in `fv/tests/compressible_pb.rs` and `fv/tests/compressible_case.rs`.

| Mesh | Mach number, largest error | Static temperature, largest error | Total pressure, largest change over the pressure drop |
|---|---|---|---|
| 40 × 16 | 1.75 % | 1.49 K | 2.65 % |
| 80 × 24 | 0.42 % | 0.53 K | 1.15 % |
| 40 × 16, built from a case (ideal-gas material, boundary conditions, derived fields) | 1.62 % | 1.48 K | 2.51 % |

The errors are the largest in the row of cells next to the axis, outside the boundary layer, ahead of x = 0.95 L: the outlet takes a first-order boundary value, which shows in the last cells (+1.1 % in Mach number in the last cell on 80 cells). The error falls with the mesh by 4.2 in Mach number, 2.8 in temperature and 2.3 in total pressure. The wall's friction makes the pressure drop of the whole nozzle 3 % larger than the isentropic one (+2.8 % on 40 × 16, +3.0 % on 80 × 24), and the slope of the wall and the displacement of the boundary layer keep the core from being exactly one-dimensional, so the bounds are what the quasi-1-D solution can be asked for. The momentum convection is first-order upwind here: the second-order scheme limit-cycles in the thinnest wall cells of this stretched mesh (the incompressible solver does so too at this speed ratio). Status: validated.

### Compressible, pressure-based: low-Mach limit (DFG cylinders and cavity)

A gas that moves at a few thousandths of the speed of sound must be the incompressible fluid, and the user's first check is the one the solver is used for: switching on the ideal gas on a case that was incompressible must not change its answer where the Mach number is small, and must change it by the compressibility and nothing else where it is not. The same case is run by the incompressible solver and by the gas, on the same mesh, and both are held against the published numbers of the incompressible runs (the cases `fv-cylinder-2d1`, `fv-cylinder-2d2` and `fv-cavity-re100`). Case files: [`validation/fv-gas-low-mach-limit/`](validation/fv-gas-low-mach-limit/), tests in `fv/tests/compressible_pb.rs`.

| Case | Gas against the incompressible solver | Against Schäfer & Turek (1996) |
|---|---|---|
| DFG 2D-1, Re 20, coarse mesh, Mach 0.0009 at the peak of the inlet profile (steady) | drag 1.0·10⁻⁶, pressure difference 1.1·10⁻⁶ | C_D 5.5790 against 5.5795: −0.01 %; Δp 0.11768 against 0.11752: +0.14 % |
| Lid-driven cavity, Re 100, 32 × 32, lid at Mach 0.003, walls isothermal (steady) | centre-line speed 2.6·10⁻⁷ | (the incompressible solver's own agreement with Ghia et al., in `fv-cavity-re100`) |
| DFG 2D-2, Re 100, Mach 0.0043 at the peak, started at once, to 8 s (BDF2) | max C_D +0.002 %, max C_L +0.004 %, Strouhal number +0.000 %, the same 7 periods | max C_D 3.2209 against 3.2200: +0.03 %; max C_L 0.9511 against 0.9859: −3.5 %; St 0.2951 against 0.30188: −2.3 % (the incompressible solver's own errors on this coarse mesh) |

At higher speeds the gas should differ from the incompressible fluid by the compressibility, and a first-order law says how much: the difference grows as the square of the Mach number. The same vortex street at 20 and 70 times the speed (Mach 0.06 and 0.2 at the mean speed of the inlet, 0.09 and 0.3 at its peak; the kinematic viscosity raised in step, so that the Reynolds number stays 100), the inlet's speed rising over 6 s of the incompressible flow's time (0.3 s and 0.09 s of the gas's, at least eight times the time a sound wave takes to cross the channel), to 14 s:

| | Incompressible | Gas, Mach 0.06 | Gas, Mach 0.2 |
|---|---|---|---|
| max C_D | 3.2209 | 3.2538 (+1.02 %) | 3.6133 (+12.18 %) |
| max C_L | 0.9511 | 0.9673 (+1.70 %) | 1.1408 (+19.94 %) |
| Strouhal number | 0.2951 | 0.2954 (+0.125 %) | 0.2985 (+1.16 %) |
| periods in the last third | 13 | 13 | 13 |
| outer iterations per step | 9.4 | 10.6 | 11.1 |

The rise of the drag at Mach 0.2 is 11.9 times that at Mach 0.06 and the rise of the lift 11.7 times, for the 12.25 of the square of the speed ratio (3.5), so the gas differs from the incompressible fluid by a compressibility that grows as M² and by nothing else: a resonance between the shedding and the sound waves of the channel would break the law. There are no published values at these Mach numbers; the test asks for the same number of periods, the Strouhal number within 0.5 % and 2 %, the forces' rise between 8 and 17 % (drag) and 14 and 26 % (lift) at Mach 0.2, and the square law to 15 %.

**A start at once rings the channel.** The same street started at once at Mach 0.2 has forces 37 and 45 % too high: a jump of the inlet's speed by 70 m/s is a pressure wave of about 30 kPa, which the inlet and the outlet reflect and nothing damps in a run of this length. The solver has no non-reflecting boundary yet, so a case of this kind has to raise the speed of its inlet over a few sound crossings of the domain, as the runs above do. Status: validated (the limit and the published values it inherits); the two faster streets have no published value and are checked by the law.

### Compressible, pressure-based: laminar flat plate (Mach 0.05 to 0.8)

The first wall-bounded flow with a density and a viscosity that change: a laminar boundary layer on an adiabatic plate with no pressure gradient, Re_L = 10⁵, air at 300 K with Sutherland's law and Pr 0.71, 110 × 56 cells (the rows growing 1:40), the middle of the plate (0.2 L to 0.8 L) averaged. The reference is the compressible similarity solution (White 2006, ch. 7: (C f″)′ + f f″ = 0 and (C g′/Pr)′ + f g′ + (γ−1)M² C f″² = 0 in Howarth–Dorodnitsyn variables, with the Chapman–Rubesin factor of Sutherland's law), which the test solves itself and which the density-based solver's plate at Mach 2 is held to as well. Case files: [`validation/fv-gas-flat-plate-laminar/`](validation/fv-gas-flat-plate-laminar/), test in `fv/tests/compressible_pb.rs` (`#[ignore]`d, about 80 s).

| Mach number | c_f √Re_x | Similarity solution | Difference | Effect of the Mach number, off the solution's | Wall's temperature rise, as a share of the solution's |
|---|---|---|---|---|---|
| 0.05 | 0.6747 | 0.6641 | +1.60 % | | 95.1 % |
| 0.5 | 0.6727 | 0.6618 | +1.65 % | +0.04 % | 95.0 % |
| 0.8 | 0.6680 | 0.6583 | +1.48 % | −0.12 % | 94.9 % |

The +1.6 % is what the full equations add to the boundary-layer theory at this Reynolds number and leading edge: it is the same at Mach 0.05, where the compressible effects are nil. What the gas has to get right is the change with the Mach number, and the friction falls with it as the solution's does (by 0.35 % at Mach 0.5 and 1.1 % at 0.8) to 0.04 and 0.12 points. The wall's temperature rise is 5 % short of the friction heating: the energy equation of this solver is the one for the static temperature, which is exact for smooth flow and not conservative across a shock, and the shortfall falls with the mesh (10 % on half the cells in each direction, 3 % on twice as many). The conservative total-energy form of the second step removes it. Status: partial (the friction is right, the heating of the wall is not yet).

### Compressible, pressure-based k-ω SST: turbulent flat plates (Mach 0.2 to 0.8)

The k-ω SST model with the gas on the Turbulence Modeling Resource's zero-pressure-gradient plate (case 2DZP, [page](https://tmbwg.github.io/turbmodels/flatplate_val.html)): Re = 5 million per unit length, the Resource's layout and free-stream k and ω, 76 × 80 cells with the first cell at y⁺ about 1, adiabatic, Sutherland's viscosity, Pr 0.71 and Pr_t 0.9, run at Mach 0.2, 0.5 and 0.8 (the lengths scaled so that the Reynolds number per unit length is the same). The pressure-based solver carries k and ω without the density in their equations (the density-based solver carries ρk and ρω), and takes the gas's molecular viscosity cell by cell; the plates measure what that costs. The references are the Resource's c_f at x = 0.97 (0.0027174 from FUN3D; 0.0027109 to 0.0027212 for the other codes) and the van Driest II correlation of the Resource's page against the momentum-thickness Reynolds number from 5000 to 12 000; there is no published compressible-code result for this plate at Mach 0.5 and 0.8. The friction heats the gas with the effective viscosity (the molecular plus the turbulent one): the work of the Reynolds stress that the eddy viscosity stands for heats the gas as the work of the molecular stress does, and with the molecular viscosity alone a turbulent boundary layer recovered half the temperature rise. Case files: [`validation/fv-gas-flat-plate-sst/`](validation/fv-gas-flat-plate-sst/), tests in `fv/tests/compressible_pb_sst.rs` (`#[ignore]`d, about 70 s each).

| Mach number | c_f at x = 0.97 | Against the Resource's | Against van Driest II, mean (worst) from Re_θ 5000 to 12 000 | Wall's temperature rise, share of the recovery factor 0.89's | y⁺ of the first cell |
|---|---|---|---|---|---|
| 0.2 | 0.002691 | **−0.96 %** | −2.66 % (3.30 %) | 98.0 % | 0.94 to 1.03 |
| 0.5 | 0.002645 | (no reference) | −2.78 % (3.38 %) | 97.9 % | 0.89 to 0.98 |
| 0.8 | 0.002567 | (no reference) | −3.08 % (3.71 %) | 97.9 % | 0.81 to 0.89 |

The model's offset from the correlation changes by 0.4 points from Mach 0.2 to 0.8: the fall of the friction with the Mach number follows van Driest II. That is the cost of the kinematic transport of k and ω, at most 0.4 % of c_f up to Mach 0.8, where the density across the layer falls by 11 %. The density-based solver's offset from the same correlation at Mach 2 is −2.4 % (`ns-sst-flat-plate-2dzph`), so the offset is the model's, not the solver's. Not covered: the plates are fully turbulent from the leading edge (no transition model with the gas), no separated flow is run, the wall is resolved (no wall functions with the gas yet), the two faster plates have no published value. Status: partial (the Mach 0.2 plate meets the target of 3 % of the Resource's value with 1.0 %; the other two are checks of the trend).

### Compressible, pressure-based: the gas through the case solver

A case with the ideal gas reaches the solver the way a user's case does: the material's gas constant and heat-capacity ratio and the case's reference pressure and temperature set the density, the boundaries carry the speed and the temperature, the derived fields come out under their names, what the gas does not do yet is refused in plain words, and a restart file carries the state. A duct of 1 m by 0.1 m with slip walls, an inlet at Mach 0.5 and 300 K, an outlet at a gauge pressure of 5 kPa on 20 × 4 cells, started on its own solution so that the flow stays uniform; the refusals on an 8 × 2 mesh; the restart on a 16 × 4 duct at Mach 0.4. Case files: [`validation/fv-gas-case-coupling/`](validation/fv-gas-case-coupling/), tests in `fv/tests/compressible_case.rs` (the nozzle of the same file is in the nozzle's table above).

| Quantity | Exact | Computed |
|---|---|---|
| Density | (101 325 + 5 000) Pa / (R · 300 K) = 1.2347 kg/m³ | agrees to 1.3·10⁻¹⁵ (relative) |
| Mach number, total temperature, total pressure | 0.5; 315.0 K; 126 124 Pa | to 1.1·10⁻¹⁵, 1.2·10⁻¹⁵ and 6.7·10⁻¹⁶ |
| Mass flow through the outlet | density · speed · area = 2.1434 kg/s | to 6.7·10⁻¹⁶ |
| Speed, temperature and gauge pressure of the stream | 173.6 m/s, 300 K, 5000 Pa | to 2.1·10⁻¹⁵, 3.4·10⁻¹³ K and 2.2·10⁻¹¹ Pa from the set values |
| Refusals | total-pressure inlet, flow-rate inlet, far-field boundary, gravity, a turbulence model other than laminar and k-ω SST, a second density model, inviscid flow | each refused with its cause named; the test also asks for the way out (a one-click fix for gravity and for the turbulence model, a hint that names the velocity inlet for the total-pressure inlet), and the same case with a constant density builds |
| Restart | the density, the absolute pressure, the Mach number and the temperature of the state read back | equal to the writer's (difference 0.0), and the density 3.5·10⁻⁹ apart ten iterations later (the iteration's own memory, the limiter's start and the linear solvers' guesses, is not in the file) |

There is no published value for this one: it is the regression check of the wiring from the case to the solver (the numbers of the model are in the cases above). Status: partial: all of its checks pass, but none is a published value, so it does not count as validation of the model.

**What this release does not do (and says so).** The gas runs from Mach 0 to about 0.8; there are no shock waves (the advisor warns from a free-stream Mach number of 0.7 and offers the density-based solver). Not checked yet: the gas on the GPU, a case at Mach 0.8 and over a body (the cylinder runs to Mach 0.2), separated or transitional turbulent flow, and the wall temperature of the laminar plate to better than 5 %. The inlets are velocity inlets; the total conditions of a nozzle's reservoir are not an inlet yet.

## Free surface (VOF): transport of the phase fraction

The volume-of-fluid model carries the water fraction α (1 = water, 0 = air) with the flow.
The scheme has to keep the surface sharp, keep α between 0 and 1 and conserve the water
volume exactly. These tests use prescribed velocity fields, so they measure the α scheme
alone; the fluxes come from a stream function and are exactly divergence free. Case files:
[`validation/vof-advection/`](validation/vof-advection/), test code:
`fv/tests/vof_advection.rs` (`VOF_SURVEY=1` prints every number).

The error is E = Σ |α − α_exact| V / Σ α_exact V (Rider & Kothe 1998). "Surface cells" are
the cells with 0.01 < α < 0.99, a measure of how many cells the surface is smeared over.
The Courant number of each α sub-step is at most 0.25, which is also the limit the time-step
control keeps the interface Courant number to during water impact.

| Case | Mesh | Upwind | HRIC | CICSAM (default) |
|---|---|---|---|---|
| Zalesak slotted disk, 1 revolution | 50 × 50 | 1.38 | 0.356 | 0.119 |
| Zalesak slotted disk, 1 revolution | 100 × 100 | 1.17 | 0.149 | **0.051** (174 surface cells) |
| Single vortex, T = 4, out and back | 64 × 64 | – | 0.360 | **0.055** (99 surface cells) |
| Translation of a circle on triangles | 60 × 60 × 2 triangles | 0.358 | 0.135 | 0.135 |

In every run the water volume balance (change in volume plus outflow through the boundary)
holds to round-off (below 1e-14 relative), and α stays in [0, 1] to within 1e-16.

* **CICSAM is the default.** It keeps the disk's slot and corners and the vortex's thin
  filament far better than HRIC on these meshes. HRIC is kept as an option because STAR-CCM+
  uses it and users may want to compare.
* **Boundedness comes from a flux limiter**, not from a Courant-number condition on the
  scheme: the high-order part of each face flux is limited cell by cell (Zalesak 1979), so
  α cannot leave [0, 1] or the range of its neighbours even on polyhedra and triangles.
* **Upwind is not usable for free surfaces:** after one revolution the disk is smeared over
  4 000 cells and E > 1.
* **On triangles** both compressive schemes lose some sharpness (E = 0.135). The mesher makes
  hexahedra and prism layers, so this matters mainly for imported tetrahedral meshes.

The tolerances in `tolerances.toml` are regression bounds a little above these values. The
next section checks the two-phase flow solver built on this scheme (density and viscosity from
α, gravity with the p_rgh formulation) with a hydrostatic tank and a dam break.

Sources: Ubbink (1997, CICSAM), Muzaferija et al. (1998, HRIC), Jasak (1996, virtual upwind
value on unstructured meshes), Zalesak (1979, limiter and slotted disk), Rider & Kothe
(1998, single vortex).

## Free surface (VOF): two-phase flow

The two-phase solver (`fv::vof::TwoPhase`) solves one set of equations for the water–air
mixture, with density and viscosity from α, implicit Euler in time and PISO pressure
correctors on p_rgh = p − ρ g·x. Gravity enters as a face flux built with the same face
difference as the pressure Laplacian ("balanced force"), and the mass flux is built from the α
fluxes so momentum and mass travel together.

**Hydrostatic tank** ([`validation/vof-hydrostatic/`](validation/vof-hydrostatic/)): water at
rest in a 1 m tank, 20 × 20 cells, 50 steps of 0.01 s.

| Mesh | Surface | Largest velocity after 0.5 s |
|---|---|---|
| quadrilaterals | on a cell face / inside a cell row | 4e-10 / 1e-9 m/s |
| polygons | on a cell face / inside a cell row | 5e-10 / 6e-10 m/s |
| quadrilaterals, points moved 5 % at random | inside a cell row / on a row of faces, which is then uneven | 2e-3 / 5e-3 m/s |
| quadrilaterals, points moved 10 % at random | inside a cell row / on a row of faces | 1e-3 / 4e-3 m/s |

The water volume is constant to 2e-15, and the pressure is hydrostatic to within 0.06 % of
ρ g h outside the cells the surface cuts.

**Distorted cells at the surface:** when the points are moved at random, how much water a cell
holds under a perfectly flat surface is no longer a function of its height alone. What is left of
that is the few millimetres per second in the table (up to 1.3 cm/s in 0.14.0). Up to 0.13.0 it was 3 to 7 cm/s inside a row of
cells and 0.7 to 0.9 m/s on an uneven row of faces, since a slanted face had the wrong force along
itself (see "Cells that slant" below). The octree mesher makes a regular, layered refinement band
at the free surface all the same (WP-MSH-07, below).

### Dam break, Martin & Moyce (1952)

[`validation/vof-dam-break/`](validation/vof-dam-break/): a water column a × 2a (a = 2¼ in.)
collapses onto a dry floor. Two measurements are compared: the surge front Z = x/a against the
mean of their Table 2 (to T = 9.4, in a tank 15 a long so the front never reaches the far
wall), and the height of the residual column at the wall H = h/2a against their Table 6. Their
time origin is not known exactly, so (as in the paper) the computed front is shifted to pass
Z = 1.44 at T = 1.19, and the computed height is aligned at H = 0.67.

![Dam break against Martin & Moyce](results/dam-break/dam_break.png)

| Cells per a | Time shift | Largest deviation in Z, T ≤ 3.4 | Largest deviation in Z, T ≤ 9.4 | Largest deviation in H (H ≥ 0.2) |
|---|---|---|---|---|
| 8 | 0.23 | 2.6 % | 7.0 % | 0.047 |
| 16 | 0.30 | **2.4 %** | 7.5 % | **0.044** |
| 32 | 0.33 | 3.8 % | 7.5 % | 0.043 |

| Z | 1.44 | 2.00 | 2.56 | 3.00 | 3.44 | 4.00 |
|---|---|---|---|---|---|---|
| Martin & Moyce, T | 1.19 | ≈1.73 | 2.20 | 2.51 | 2.83 | ≈3.22 |
| FluidCraft 16/a, T (shifted) | 1.19 | 1.74 | 2.20 | 2.53 | 2.84 | 3.20 |

The gated grid (16 cells per a) stays within 5 % on the front to T = 3.4 and within 0.08 of the initial height on
the column, and so do the other two.
To Z ≈ 4 the front follows the record, at most 3.8 % behind it. By Z = 5 it is 7 to 8 % ahead, and to the end of the record at
Z = 14 it stays 2 to 7 % ahead on 16 and 32 cells per a (on 8 it ends 5 % behind). The water is by then 0.14 a deep on average, two cells of 16
per a, and thinner at its tip. The layer under it that friction holds back is about √(ν t) = 0.7 mm thick, a fifth of such a cell, so the floor's
friction is not resolved. The column follows the measurement to within 0.02 of the initial height to H ≈ 0.4 and
then drains a little more slowly than measured (0.04 to 0.05 at τ ≈ 3.4).
No wall friction model or surface tension is in the run, the 2¼ in. channel's side walls slow the real
front, and the experiment's release was not instantaneous, so a few per cent is the expected
level of agreement. The water volume is kept to 4e-14, with what leaves through the open top in the balance: spray from the film, late in the run, 0.07,
0.06 and 0.04 % of the water on 8, 16 and 32 cells per a.

Up to 0.14.0 the front was behind the record for longer (by 3.5 and 4.4 % on 16 and 32 cells per a) and closer to it late in the run (6.4 and 4.4 %), and
the column was up to 0.08 too high: the wall's own speed held back the water in the cells beside the floor ("Beside walls, and where faces turn" below).

Sources: Martin & Moyce (1952), Phil. Trans. R. Soc. A 244, 312–324, Tables 2 and 6;
Rusche (2002); Choi (1999).

### Open sides to calm sea and damping zones

[`validation/vof-open-boundaries/`](validation/vof-open-boundaries/):
the boundary conditions and start-up for a lifeboat domain, checked against exact answers.

| Check | Result | Gate |
|---|---|---|
| Calm water start, tilted plane through distorted / polygonal cells: wet volume | exact to 1e-12 | 1e-12 |
| Basin with one side open to calm sea at the same level (on a cell face / in a cell row): largest velocity after 0.5 s | 3e-9 / 3e-9 m/s | 1e-3 m/s |
| Basin started at 0.6 m, sea at 0.4 m / basin at 0.4 m, sea at 0.6 m: depth after 8 s, from the floor pressure and from the water's volume | 0.400 and 0.400 / 0.595 and 0.595 m | ±0.01 m |
| Water volume balance (inside change + net outflow) | 2e-15 | 1e-9 |
| Wave pulse in a 4 m channel, wave height left after 4–5 s, 1.5 m damping zone vs wall | 39 % (37 % with cells half and a third as large) | 40 % |

The outside pressure is the calm sea seen as a ghost cell in balance with it: the air value
plus the p_rgh that still water up to the sea's level gives the cell (`TwoPhase::level_potential`), so
the boundary face is balanced exactly when the cell holds the sea's level. Filling through the
open side pours water in over the basin's surface and mixes air into it. Up to 0.14.0 that air never came out again: after 30 s
the water's volume still stood at 0.569 m, with the floor pressure, which is what balances the sea, at 0.600 m ("The face between
water and air" below). Now it is out after 8 s. With the exact pressure at the face centre instead, calm water at a
level inside a cell row flowed at 0.7 m/s. A pressure boundary reflects surface waves, so an open
side needs a damping zone in front of it; without one the basin and the sea form an undamped
manometer (period about 2 s). Preflight warns about that.

### Still water on rotated cells, standing wave

[`validation/vof-rotated/`](validation/vof-rotated/):
with whole-domain motion the lifeboat's mesh pitches with the boat, so a level surface lies on
cells at an angle to gravity. Tank of 24 × 24 cells rotated about z, calm water filled exactly,
50 steps of 0.01 s; standing wave 2 m long, 0.5 m deep, 2 cm high on 40 × 24 cells.

| Check | Water spread over its cell | Water level in its cell (default) | Gate |
|---|---|---|---|
| Tank aligned: largest velocity | 2e-13 m/s | 2e-13 m/s | 1e-6 m/s |
| Tank rotated 0.4 rad | **0.8 m/s** | 3e-13 m/s | 1e-6 m/s |
| Tank rotated π/4 | 3e-13 m/s | 8e-15 m/s | 1e-6 m/s |
| Standing wave period (theory 1.182 s) | 1.187 s (+0.4 %) | 1.175 s (−0.6 %) | ±2 %, ±1.5 % |
| Crest after three periods / initial | 1.12 | 0.99 | > 0.85 |

The solver's pressure is p + ρ g h with the density ρ of the cell's mixture, so what weighs between the centres of two cells is a
force on their face. With the water spread over its cell that force puts the density's jump at the middle of the face. Where a level
surface cuts cells at an angle, the forces around a vertex then no longer add up to nothing, so no
pressure balances them and still water flows. The standard form (`Settings::level_gravity`, `fv/src/vof/inter/gravity.rs`) asks how the water
lies in the cell. The way from centre to centre goes through the middle of the face, and each half of it lies in a cell of its
own. Where that cell holds both fluids, its water lies still at its bottom, found exactly by clipping. Under a level surface all the cells
that it cuts then have the same level, the forces are the steps of one hydrostatic pressure from cell to cell, and the
balance is exact on any cells. A column of cells has all of its weight, however little water there is in each.

Up to 0.14.0 a cell's level was that of the water in it and in its neighbours above and below, and spray and films hung in the air
(see "The face between water and air" below). A first try with a sharp
(ghost-fluid) jump at α = ½ also held the tank at rest, but it made the wave 11 % slow and
damped it out within three periods, because waves lower than one cell need the sub-cell
response of α. Overset meshes use the level form too (see "On the level gravity term" there).

### Cells that slant

[`fv/tests/slanted_cells.rs`](fv/tests/slanted_cells.rs),
[`fv/tests/vof_traces.rs`](fv/tests/vof_traces.rs). On a mesh round a part the line between two cell
centres does not stand square to the face between them. The pressure equation has the force
along that line. Up to 0.13.0 the free-surface solver left out the rest: at an angle θ a face had
tan θ times the net force along itself too much, and a finer mesh did not mend it. Now each face
gets what is missing, k·F with k = S − d |S|²/(d·S) and F the net force of the cells on its two
sides. F is the pressure's gradient and all forces that stand against it taken together
(`TwoPhase::net_force`, `askew_force`), so it is nothing in still water, and it counts less where the
densities of the two cells differ. In the thin cells of a wall layer under a bend the velocity
leans on the least-squares fit of the forces with a tenth of the weight of the cell's faces
(`in_the_cells`), since only their smallest faces see the flow along the wall.

A vortex of Taylor and Green under water (ν = 10⁻³ m²/s) in a box with slip walls, 32 × 32 cells, after a second
(about half a turn) in 128 steps. The error of the velocity over the velocity, both as root mean squares:

| Cells | Slant in the mean | Up to 0.13.0 | Now |
|---|---|---|---|
| Straight | 0° | 2.3e-3 | 1.9e-3 |
| Rows and columns that wave | 11° (35° at most) | **1.0e-1** | **2.8e-3** |
| Corners moved at random by up to a fifth of a cell | 4° (10°) | 5.2e-3 | 2.2e-3 |
| Triangles | 0° | 3.4e-3 | 3.0e-3 |
| Triangles, waved | 8° (35°) | **6.5e-2** | **6.3e-3** |

| Check on waved cells | Up to 0.13.0 | Now |
|---|---|---|
| Still water, 24 × 24, 60 steps | 1.5e-7 m/s | 2.1e-7 m/s |
| Standing wave, level after (theory 0.25, 0.75, 1.25 periods) | 0.247, 0.747, 1.250 | 0.249, 0.743, 1.241 |
| Its lowest point after half a period / its start (0.97 on straight cells) | 0.915 | 0.942 |
| Water at 1 m/s over a ridge with thin wall layers, 72 shapes | 5 lost, many at 13 to 78 m/s | none lost, at most 5.9 m/s |
| A trace of 1e-10 of air deep in still water by a slanted wall | some cm/s | nothing |

The last row is another fault. Gravity's form for a level surface took any cell with a trace of the other fluid
for one that the surface cuts, and so for a level at the cell's own height. Now the water of a cell lies at the bottom of that cell, and a trace of
air at its top weighs as little as it is.

### Thick liquids with a free surface

[`fv/tests/thick_liquids.rs`](fv/tests/thick_liquids.rs), on the graphics card three tests in
[`fv/tests/gpu_twophase.rs`](fv/tests/gpu_twophase.rs). The pressure correctors of a time step bring
friction one cell further each. A liquid like honey flows slowly, so its steps are long, and up to
0.13.0 most of its friction came many steps late: the flow was slow to start and slow to stop. Where
the correctors leave out more than 1 % of the friction, the step now ends with the velocities of the
whole momentum equation and takes out of them what they have of a source
(`fv/src/vof/inter/friction.rs`). Water and air never come there at the steps a run takes.

A block of liquid 100 mm square, 1400 kg/m³, against the wall of a dry box is let go (60 × 30 cells
for 300 × 150 mm), with the steps a run chooses itself, at most 10 ms. The right numbers are this
solver's own with steps of 0.002 to 0.02 ms, too short to leave out any friction. Up to 0.14.0 the front
came within 1 % as far with such steps, and 3 % less far in the thickest liquid: the walls then held
the liquid beside them with less than they should (see "Beside walls" below). The rules for the face between water and air (its own
part below) moved it by another 0.9 mm at most.

| | Up to 0.13.0 | Now | Right |
|---|---|---|---|
| Honey (10 Pa s): its front after 50, 100 and 150 ms, mm | 103.1, 112.6, 131.8 | 107.1, 129.8, 154.0 | 107.9, 130.8, 154.8 |
| 100 Pa s | 100.3, 101.0, 101.8 | 101.5, 104.2, 107.7 | 101.7, 104.4, 108.1 |
| 1000 Pa s | 100.03, 100.10, 100.19 | 100.18, 100.39, 100.60 | 100.19, 100.39, 100.60 |
| 100 Pa s on a floor without friction | 100.7, 102.4, 105.0 | 108.1, 122.2, 137.0 | 108.8, 123.1, 138.0 |
| The share of its weight that the floor carries: honey, the same times | 0.61, 0.79, 0.99 | 0.79, 1.04, 1.02 | 0.80, 1.05, 1.03 |
| 100 Pa s, after 25, 50 and 75 ms | 0.55, 0.58, 0.61 | 0.79, 0.84, 0.86 | 0.81, 0.85, 0.87 |
| A vortex that friction should take to 0.368 (ν 0.01 m²/s, 16 × 16 cells; 0.369 on them), in 12, 25, 50 and 100 steps | 0.601, 0.473, 0.403, 0.377 | 0.370, 0.369, 0.369, 0.369 | |
| Frequency of a wave on a thick liquid, 128 cells per wavelength (the standing wave of `vof-standing-wave-viscous-decay`) | 23 % too low | +1.0 %, −0.2 % with the full viscous stress | |

A step that finishes its friction takes 1.7 to 2.2 times as long (110,592 cells on the processor). On
the graphics card the velocities stay within 4e-10 of the processor's over seven steps in 64-bit
numbers, and within 9e-3 in 32-bit numbers.

In cells much higher than they are wide such a liquid was thrown about all the same in these long steps. Under an open side, in
cells 0.1 mm wide and 9 mm high (1 Pa s, steps of 10 ms), a disturbance of 1e-9 m/s grew fivefold in every step, in 0.14.0 too.
While the pressure is made, a flux between two cells goes on from what it was, not from the mean of their velocities; now one
through an open side does so as well, and where friction is strong the two cells count by how much each stands against a force. In
24 steps the disturbance falls under 1e-15 m/s, under air too (`noise_dies_out_in_a_thick_liquid_in_narrow_cells`).

### Beside walls, and where faces turn

[`fv/tests/vof_walls.rs`](fv/tests/vof_walls.rs) and [`fv/tests/vof_rotation.rs`](fv/tests/vof_rotation.rs).
The velocity in a cell is built from the forces on its faces, and up to 0.14.0 a wall counted as a face
without one. So where a wall turns the water or pushes it, round a shaft, in a bend or in a box that
moves, the cells beside it got about half of the push. The fluxes through a cell's faces do know the push. After every pressure corrector such a cell
now takes the part of its velocity that goes across the wall from them, and the rest from the forces as
before (`fv/src/vof/inter/walls.rs`). The same goes for symmetry planes and inlets.

Where a mesh turns there were two faults more, in what its faces carry from one step to the next. With a
sliding mesh the fluxes were made divergence free on the turned faces before the pressure was solved for,
and that took away what the pressure has to turn the water with. Where the whole mesh turns, the fluxes
of the step before the last stayed on the faces as they had been. Now the momentum starts from the fluxes as
they are, only the flux that carries the fraction is made divergence free, and every stored flux
follows its face.

Five things more belong to walls and sides:

- **Cells that lean on their wall, and polygons beside one.** What such a cell lacks is a speed along its own sides, not one straight off the
  wall, so that is the way in which it is put right. And where the line between two centres stands askew on the face between them, the flux takes the rest
  of the force from what the two cells gain: that now has the push of the wall in it, before the pressure is solved for.
- **A side where the speed is given, and the water leaves.** What crosses it has the velocity of the cell that it comes from. Before, it took what the
  side says along itself with it, and what the last cells had more or less than that stayed in them.
- **Thick liquids beside very thin cells.** The layers at the walls of a nozzle end on a wall when the mesh takes them on into the jet. Friction
  between such cells says how fast they go, and the push that would give them the speed of their fluxes is far larger than the one that is there. So the
  leaning faces get as much of it as the fluxes have to say about the cell (`TwoPhase::say_of_the_fluxes`). And on a face between a crushed cell and
  a much larger one, how much of the speed is the neighbours' own now counts by the way through each of the two, as all else does there.
- **Sharp edges.** A stream that comes up the front of a plate leaves it at the edge and goes on as it came. The fluxes through the first cell behind
  the edge do not show that: nothing goes through its wall, and what comes in goes out on the other side, so their mean is half as fast. A cell held to
  that draws the stream round the edge. So what comes over an edge of more than 45° brings its velocity along, as much as that counts against
  friction and all else that comes into the cell (`TwoPhase::over_the_edges`). Layers of thin cells fan out round an edge, and a stream that shoots past it
  crosses only the ends of the long cells behind it. With one velocity for all that is in such a cell the water drew the air of the whole cell along, and
  the pressure that had to bring that air sucked at the wall behind the edge. So on the sides that the stream crosses there, water and air stand side by side,
  and each goes as the pressure makes it (`TwoPhase::beyond_edges`; [`fv/tests/vof_sharp_edges.rs`](fv/tests/vof_sharp_edges.rs)).
- **The layer that friction holds back.** It is far thinner than most cells, and says nothing of the flow in the rest of the cell. The slope of the
  velocity in a cell on a no-slip wall was made with the wall's own speed all the same, and convection took it through the top of the cell half as fast again
  as it was. Now the wall counts by how well the cells around foretell its speed (`fv/src/grad/walls.rs`): in full while the change of
  speed down to it is at most three times what they say, as in a layer that the cells resolve or nearly do, less the larger it is, and not at all where the flow slips
  over a layer too thin to see. That goes for what convection carries with the slope of the cell alone (linear upwind and the hybrid scheme); limited linear weighs the slope against the neighbour's, goes past neither, and keeps it on all but tetrahedra and
  triangles. Friction keeps the whole slope.

| | Up to 0.14.0 | Now | Right |
|---|---|---|---|
| A whirl without friction round a shaft of 8.5 mm, after 0.05 s: the speed of the water at the shaft, over the exact | 0.69 | 1.000 | 1 |
| The same in the ring of cells that is furthest off | 0.69 | 0.989 | 1 |
| At the shaft, where the cells lean by 30° the way the whirl turns, and the other way | 0.63, 0.68 | 1.03, 0.97 | 1 |
| Water that goes round in a closed box at up to 1 m/s and meets each no-slip wall head on, 24 × 24 cells: how far the cells along the walls are off after 0.5 s | 0.22 m/s | 0.002 m/s | 0 |
| The same: the pressure's rise at the walls over the exact | 1.050 | 1.0002 | 1 |
| Water in a closed box that is pushed until it moves at 1 m/s: its speed in the box | 0.57 m/s | 2e-10 m/s | 0 |
| The same with cells that lean by up to 21°, and with polygons, until it moves at 1.1 m/s | 0.54, 0.52 m/s | 0.0005, 0.004 m/s | 0 |
| A stream that speeds up at the inlet: the gain in the first cell over the inlet's, in the first step | 0.50 | 1.000 | 1 |
| A stream that goes 0.1 m/s along the side that it leaves through, where the side says 0: its speed along it in the last cell after 4 s | 0.52 m/s | 0.10 m/s | 0.10 m/s |
| A jet of oil (1e-4 m²/s) of 1 m/s beside cells 10 µm thin that end on the wall it comes out of: the highest speed in 0.3 s | 5.2 m/s | 1.03 m/s | |
| The same where those cells lean by 31° one way, and the other | lost | 1.03, 1.15 m/s | |
| A plate across a stream at Re 100 000 (k-ω SST), four, eight and 16 cells in its height: its drag over ½ρU² and its height | 2.46, 2.44, 2.46 | 2.53, 2.48, 2.49 | 2.45 (the solver for one fluid, 32 cells) |
| The same if the cells behind its edges are held to their fluxes | | 2.36, 2.39, 2.45 | 2.45 |
| Water that shoots past the square stern of a hull at 4 m/s, with three layers of thin cells on the hull, the first of them 4, 2 and 1 mm thick: how hard the stern is sucked at, over the stream's ½ρU² | 0.12, 0.62, 0.09 | 0.006, 0.008, 0.022 | 0 |
| Water that shoots up the front of a box with such layers (4 mm) in a dam break, in two dimensions: the pressure on the box's top behind its front edge | −1.14 kPa | −0.17 kPa | 0 |
| A full tank that turns as one body, its inner part a sliding mesh: the pressure's rise from ring to ring over the exact, in the first step | 0.19 to 1.07 | 0.98 to 1.00 | 1 |
| The same after 40 steps | 0.77 to 1.28 | 0.98 to 1.01 | 1 |
| Its speed round the axis over the exact, and outwards, after 40 steps | 0.988 to 0.999, 25 mm/s | 0.9998 to 1.0000, 0.4 mm/s | 1, 0 |
| A box of 1 m full of water that turns by 57° with its whole mesh: the water's speed in it | 1.3 m/s | 0.0014 m/s | 0 |
| The same: how far the fraction is off 1 | 0.38 | 1e-11 | 0 |
| A half-full tank that turns with its whole mesh: how far its surface is off the paraboloid, over the paraboloid's rise | 84 % | 0.9 % | 0 |

What was right has stayed so. A stream that meets walls head on has the pressure it should have there
(1.0002 of the exact rise), and water under air that is warm on top lies as still as before in a box that leans
and in a ring that lies on its side ([the half-full tank's page](validation/vof-rotating-tank-paraboloid/README.md)).

### The face between water and air

[`fv/tests/vof_faces.rs`](fv/tests/vof_faces.rs). Three rules of the solver were wrong up to 0.14.0 where water meets air.

**What a push does to a face.** The pressure speeds up the flux through a face by a coefficient, about Δt/ρ, that was the mean of the two cells' own.
Between a full cell and an empty one that is half of the air's, some four hundred times the water's, so all of the way between
the two centres counted as air. The pressure in the water was then that of a surface half a cell off: the last cell of water got
about half of the push that it should have, and the first cell of air one and a half times its own. Now water and air count one behind the
other, each with its share of the way (`TwoPhase::on_the_faces`), and a cell gains what the fluxes through its faces gain
(`TwoPhase::gain`), not the mean of the forces on them. The two belong together: either one alone is worse than before, or blows up.

**What hung in the air.** The weight between two centres was taken from a level plane through a cell and its neighbours above and below. Where water is
spread thinly over several cells that plane lies below every centre, and the water weighed nothing. Now every cell's water lies at its own
bottom (`fv/src/vof/inter/gravity.rs`, "Still water on rotated cells" above).

**Where in a cell the water lies.** A cell that the surface cuts has one density, that of its mixture, and the push on each of its faces met just that. But its
water lies at one end. On the way from its centre to the face there is mostly water at that end, and mostly air at the other. So the air beside a full cell had
to push some of its neighbour's water. Now each half of a cell counts by what lies in it, as the slope of the density between the cells around tells
(`fv/src/vof/inter/halves.rs`). And where the line between two centres stands askew on the face between them, the flux takes the rest of its gain from the two cells by how
heavy the halves are. By how near the cells are, as before, a face with water behind it takes a share of what the air beside it gains, which is hundreds of times as
much. Together with the rules above that lost a dam break with thin cells round a box, at the box's upright edges.

"Before" is the solver with the push of the walls above, and without the rules of this section and of the filters below.

| | Before | Now | Right |
|---|---|---|---|
| A plug of water six cells long that is pushed along a tube: how much too fast it speeds up | 20 % | 0.003 % | 0 |
| A block of water that falls through still air, 100, 33 and 10 % of water in its cells: its speed after 0.08 s over g t | 94, 67 and 0 % | 99.7, 99.4 and 97 % | 100 % |
| A film one cell thick on a wall, 10 % of water in its cells | 0 % | 98 % | 100 % |
| A standing wave without friction, a k = 0.1, on 16, 32 and 64 cells per wavelength: how fast it dies out | 0.117, 0.091, 0.088 1/s | 0.163, 0.040, 0.010 1/s | 0 |
| The same: its frequency | +7.4, +2.8, +1.2 % | −1.6, −0.7, −0.3 % | 0 |
| Regular waves along a tank, 50 cells per wavelength ("Numerical wave tank" below): their height at the end | −6.2 % | −3.0 % | 0 |
| A vortex without friction, its surface at up to 68°, on the grid of the tank without baffles: its depth at the shaft after 0.45 s | 57.5 mm | 59.8 mm | 60.2 mm |
| The whole tank without baffles, its turbine running and its surface free ("Rotating parts: a tank without baffles" below): the vortex at the shaft after 0.45 s | 61 mm | 66 mm | 68 mm under a lid |
| A dam of a liquid of 100 Pa·s on a slippery floor with three layers of cells 0.1 mm thin on it: how far its middle goes in 0.29 s | lost in step 6 | 102 mm | 103 mm without the layers |
| The wedge that is dropped on water, 30, 45 and 60 cells: the force in the first 10 ms over the measured | 1.12, 1.17, 1.18 | 1.07, 1.13, 1.12 | 1 |
| The same from 4 to 12 ms, over the exact force on a wedge without ends | 1.03, 1.05, 1.05 | 1.00, 1.00, 0.99 | 1 |

What got worse: the wave on 16 cells dies out faster than it did, and the wedge that enters at constant speed has a lower
peak pressure: 12, 4 and 2 % under the exact one on 60, 90 and 120 cells, where it was 7 and 5 % under and 1 % over ("Wedge water entry" below). On 180 cells it is 2 % over.

### Filters, nets and plants in the water

[`fv/tests/vof_filters.rs`](fv/tests/vof_filters.rs). A filter, a net or a field of plants holds the water back, and the pressure falls by as much on the way
through it. Up to 0.14.0 it did so in the equations of the cells that it fills. On the face where it ends all of the pressure's fall is on its own side, but
the flux there got the mean of its last cell and a free one: half of what the pressure has to stand against. So the cells at the ends of a tight filter went
astray, and its pressure drop came out short. Now it acts on the faces, against the flux through each, as the pressure does
(`fv/src/vof/inter/filters.rs`).

| | Before | Now | Right |
|---|---|---|---|
| A stream of 1 m/s through a tight filter, each cell of which takes 100 ρu² of the pressure, on boxes, prisms and tetrahedra, and through polyhedra that are all filter: the pressure drop over the right one | 0.952, 0.968, 0.970, 0.998 | 1.0000 | 1 |
| The same: how far the speed in any cell is off, m/s | 1.26, 1.84, 2.71, 0.59 | 0.000, 0.000, 0.019, 0.000 | 0 |
| Water that gets going under a head of 0.1 m through a filter in half of its way, tight and weak (400 and 4 1/s): how far any cell is off the exact steps, over the final speed | 1.8 and 0.08 | 0.003 | 0 |
| Water that seeps through a dam 1 m thick, from 1 m of water to 0.4 m: how much, over Dupuit's formula, which is exact there | 0.994 | 0.997 | 1 |

### Wedge water entry, Zhao & Faltinsen (1993)

**Wedge water entry, Zhao & Faltinsen (1993)** ([`validation/vof-wedge/`](validation/vof-wedge/)):
a 30° wedge entering calm water at a constant 1 m/s, no gravity, computed in the wedge's frame.
The pressure on the wedge is self-similar in η = z/(V t) − 1; the peak of the profile averaged
over t = 0.02–0.04 s is compared with the similarity solution, Cp_max = 6.927 at η = 0.4243.

| Cells | Averaged Cp_max | Error | η at the peak | Instantaneous peak, range | Force, F/(ρV³t) | Error | Water volume error |
|---|---|---|---|---|---|---|---|
| 60 × 60 | 6.12 | −11.7 % | 0.30 | 5.1–7.4 | 14.6 | +2.9 % | 5e-16 |
| 90 × 90 (test) | 6.63 | −4.3 % | 0.34 | 5.5–7.7 | 14.5 | +2.3 % | 3e-15 |
| 120 × 120 | 6.77 | −2.3 % | 0.34 | 5.9–7.5 | 14.5 | +2.2 % | 2e-16 |
| 180 × 180 | 7.06 | **+1.9 %** | 0.42 | 6.5–7.7 | 14.4 | +1.6 % | 5e-16 |
| 60 × 60, thin cells at the wedge | 6.58 | −5.0 % | 0.30 | 5.6–7.7 | 14.4 | +1.5 % | 1e-15 |
| 90 × 90, thin cells at the wedge | 6.94 | +0.2 % | 0.38 | 6.2–7.6 | 14.3 | +1.3 % | 2e-15 |
| 120 × 120, thin cells at the wedge | 7.09 | +2.3 % | 0.42 | 6.5–7.7 | 14.3 | +1.4 % | 2e-16 |
| Similarity solution | 6.927 | | 0.4243 | | 14.139 | | |

The force is 3 % over the similarity solution on the coarsest grid and 1.6 % on the finest. Up to 0.14.0 it was 4 to 6 % over it, on all of
them: the last cell of water got half of its push from the pressure, as if the surface lay half a cell farther out
("The face between water and air" above). The peak comes up to the right one as the cells get smaller, and so does the place where it stands. On 60 × 60 cells it is
12 % low, more than the brief allows (up to 0.14.0 6 %), so the case's own grids are 90, 120 and 180. The three below them have
cells at the wedge that grow tenfold away from it instead of threefold: the peak is 5 to 8 % higher there, within 2.3 % of the
right one from 90 cells on, and the force 1 % lower. Shorter steps (an interface Courant number of 0.1 instead of 0.25) move the peak by 1 % and the force not at all on 60 × 60 cells. The run starts from a potential-flow velocity field (weighted by 1/ρ) so the first
steps do not produce a pressure spike.

The force is that of the averaged profile on the whole wedge, per unit length: ∫Cp dη / tan β. The similarity
solution's is also what boundary elements give to 2 % (13.9), while the simpler asymptotic theory of the same paper
gives 18.8 and Wagner's 23.3, π³/(4 tan²β): both are far too high at this deadrise.

Sources: Zhao & Faltinsen (1993), J. Fluid Mech. 246, 593–612; values as tabulated by Iafrati
([arXiv:1212.6699](https://arxiv.org/abs/1212.6699)) and de Divitiis & de Socio ([arXiv:0901.3444](https://arxiv.org/abs/0901.3444), Table 1, also the forces).

### Wedge drop test on a moving mesh (Zhao, Faltinsen & Aarsnes 1996)

[`validation/vof-wedge-drop/`](validation/vof-wedge-drop/) (VAL-08). The MARINTEK drop test of
a 30° wedge 0.5 m wide: it enters calm water at 6.15 m/s, slows to 4.9 m/s in 25 ms, and the
vertical force on a 0.2 m measuring section in the middle of the 1 m long model is measured.
FluidCraft moves the whole mesh down along the measured speed (whole-domain motion through the
solver contract) into water at rest. The wedge has its knuckle and vertical sides, with air
beside them, so the flow leaves the knuckle as in the test. Half model, 2D, no gravity, the sides and
the bottom of the water 3 m away.

![Wedge drop test](results/wedge-drop/wedge_drop.png)

| Cells along the wedge | Cells | Impact phase (1–10 ms), computed / measured | 4–12 ms, computed / a wedge without ends | Peak, computed / measured | Peak time | Water volume error |
|---|---|---|---|---|---|---|
| 30 | 3 510 | 1.07 | 1.00 | 1.44 | +0.3 ms | 6e-15 |
| 45 | 7 122 | 1.13 | 1.00 | 1.42 | +0.4 ms | 6e-15 |
| 60 | 11 970 | 1.12 | 0.99 | 1.41 | +0.5 ms | 9e-15 |

Status **partial**. The force rises with the measured shape and timing, the flow leaves the
knuckle at about 14 ms and the force falls after it, on all three grids alike. Two gaps remain:

- *Impact phase 7 to 13 % high.* The flow is self-similar here, and the force on a wedge without ends is known,
  F/(ρV³t) = 14.1 (the case above). The runs are within 1 % of it, and the measurement is 11 to 13 % under it from 4 to 10 ms. The test was made on a
  3D model with water escaping past the rig's ends, which the paper names as one reason
  2D theory is high; the data cannot say how much of the difference that is.
- *Peak 1.4 to 1.5 times the measurement.* The measured force levels off at 5 kN from 12 ms on. That of a wedge without ends goes on
  rising until the flow comes to the knuckle, to 6.5 kN at 16 ms, and so does the computed one (6.6 to 6.8 kN at most as a mean over 1 ms, with
  shorter blows on top of it). What the computed peak has over the measured one is due to the ends of the model, or to a flow that leaves the
  knuckle sooner in the test; the data cannot tell. A 2D Fluent study of the same test (Rahaman et al. 2013) levels off at 5.7 kN.
  Lifeboat hulls have knuckles and spray rails, so this is an open item before the lifeboat drop.

Up to 0.14.0 this tank was narrower, with its sides and its bottom 0.75 m from the wedge. Water that has to rise in so narrow a tank pushes back,
and the peak was 1.8 to 1.9 times the measured one. In the tank of today the solver of 0.14.0 has 1.15 to 1.18 times the measured
force in the impact phase and a peak of 1.56 to 1.66 times the measured one.

The measured curves are digitised from the vector paths of their redrawing in Rahaman, Akimoto
& Ali (2013), Figs. 5 and 21 (open access). Sources: Zhao, Faltinsen & Aarsnes (1996), Proc.
21st Symp. Naval Hydrodynamics, 408–423; Rahaman, Akimoto & Ali (2013), J. Naval Arch. Marine
Eng. 10(1), 49–58.

## Waves: theories and numerical wave tank

**Wave theories** ([`validation/waves-theory/`](validation/waves-theory/)): the `fluidcraft-waves`
library gives linear (Airy), Stokes 2nd and 5th order (Fenton 1985) and stream-function
(Rienecker & Fenton 1981, Fenton 1988) regular waves, irregular seas from JONSWAP,
Pierson–Moskowitz or a tabulated spectrum (with directional spreading and focused waves), and
the automatic choice of theory. Checked against exact answers:

| Check | Result | Gate |
|---|---|---|
| Stream function: kinematic and Bernoulli conditions between the collocation points, kd 0.31 to deep water | < 1e-6 | 1e-6 |
| Stokes 5th order vs stream function, observed order of the difference (surface, velocity, λ) | 5.0, 5.0, 5.1 | > 4.7 |
| Stokes 2nd order, observed order | 2.0 | > 1.8 |
| Return current, Stokes 5 vs stream function | 0.02 % | 1 % |
| Breaking limit, deep water H/λ and shallow H/d | 0.1411, 0.833 | Fenton 1990 fit |

**Numerical wave tank** ([`validation/vof-wave-tank/`](validation/vof-wave-tank/)): a Stokes
5th-order wave (H = 0.04 m, T = 1 s, d = 0.5 m) made by the wave boundary and a 1 λ forcing
zone, absorbed by a 1.5 λ forcing zone towards calm water (Perić & Abdel-Maksoud 2016), with a
2 λ working section between.

| Cells per λ / per H | Courant | Time | Wave height | Reflection | RMS of η − η_exact |
|---|---|---|---|---|---|
| 50 / 8 (test) | 0.5 | BDF2 | −3.0 % | 0.8 % | 2.3 % of H |
| 50 / 8 | 0.15 | BDF2 | −1.5 % | 0.5 % | 1.6 % |
| 80 / 12 | 0.5 | BDF2 | −1.4 % | 0.6 % | 1.2 % |
| 50 / 8 | 0.5 | Euler | −3.5 % | 0.9 % | 2.2 % |
| 50 / 8, up to 0.14.0 | 0.5 | BDF2 | −6.5 % | 2.3 % | 3.5 % |

The volume balance closes to 4e-14 with the water the zones add or take booked, and the height
loss shrinks with the cells and the time step. Three corrections came out of the tank. Between a full and an
empty cell the water and the air now count with their share of the way each ("The face between water and air" above), which halves
the loss. The water of a cell lies at the bottom of that cell, where its level was once taken with
the side neighbours' (that alone took about 6 % of the height per wave length). And momentum is second order in time (BDF2 with
variable-step coefficients, the default of `Settings::time_scheme`) with the α step carrying
the flux extrapolated to the middle of the step. Without that extrapolation BDF2 made waves
grow by about 2π²/N per period at N steps per period, as much as backward Euler damped them.
The best-practice advisor asks for at least 60 cells per λ and 8 per H, an absorbing zone of
at least 1.5 λ (1 λ at a wave inlet) and 80 time steps per period.

### TalTech wedge free-fall slamming

[`validation/vof-taltech-wedge/`](validation/vof-taltech-wedge/): the open model test for the
free-fall lifeboat. A 1.5 m long aluminium wedge with a chine and a deadrise from 20° to 30°
along its length, dropped into calm water (TalTech, Data in Brief 56, 110818; data CC BY 4.0).
2D sections at the two pressure lines on a moving mesh along the measured drop speed (55 kg,
1 m drop, 4.02 m/s at impact), then the whole wedge in 3D.

![TalTech wedge](results/taltech-wedge/taltech_wedge.png)

| Cells along the bottom | P1 (27°, 83 mm) | P2 (167 mm) | P5 (23.5°, 83 mm) | P6 (167 mm) |
|---|---|---|---|---|
| 40 | 0.75 | 1.03 | 0.86 | 1.29 |
| 60 | 0.83 | 1.06 | 0.96 | 1.40 |
| 80 | 0.87 | 1.15 | 1.03 | 1.56 |

(computed peak over measured.) Next to the keel the section comes up to the measured slamming
pressure as the cells get smaller (0.87 and 1.03 of it on 80 cells), and the wetted width grows at about the measured rate. Farther out it is 1.15 to 3.4 × too high,
and the strip estimate of the total force is 2.4 × the m (a + g) from the drop's IMU.

The whole wedge in 3D (`fv/examples/taltech_wedge.rs`, octree mesh with 12.5 mm cells, 365 000
cells) moves along the measured speed or falls freely in heave. These runs are from a version before 0.13.0 and have not
been made again:

![TalTech wedge in 3D](results/taltech-wedge/3d/taltech_wedge_3d.png)

| 3D, 12.5 mm | P1 | P2 | P5 | P6 | Peak force | Impulse 0–30 ms |
|---|---|---|---|---|---|---|
| Measured speed | 0.72 | 0.87 | 0.78 | 1.12 | 12.6 kN | 201 N s |
| Free fall, 55 kg | 0.53 | 0.50 | 0.59 | 0.69 | 8.3 kN | 145 N s |
| Measured | 57.1 kPa | 30.6 kPa | 66.8 kPa | 35.6 kPa | 6.5 kN | 135 N s |

The 3D flow removes most of the 2D excess away from the keel (P6 1.12 against 1.80 in the sections of the same version) and a part
of the force (12.6 against 16.6 kN). With the measured speed the computed impulse is 1.5 × the
55 kg × change of speed, on both grids; the 82.5 kg drop gives 1.3 ×. Both match a falling mass
about 25 kg above the stated one, the same for both drops, which points to a part of the rig
falling with the wedge rather than to the flow. In free fall with the stated 55 kg the wedge
slows too fast (1.66 against 1.86 m/s at 30 ms) and the pressures drop with it. The keel
pressure still rises with the grid (0.62 → 0.72 at P1). Status **partial**: the rig mass, the
late measured peaks at the outer sensors (40–60 ms, wetted earlier in the computation) and a
finer grid are open. Details in the case README.

### 3D dam break against a box (MARIN, Kleefsman 2005)

[`validation/vof-kleefsman-dambreak/`](validation/vof-kleefsman-dambreak/): the green-water dam
break of MARIN (Kleefsman et al. 2005, J. Comput. Phys. 206, 363–393; SPHERIC test 2): 1.228 × 1 ×
0.55 m of water released in a 3.22 × 1 × 1 m tank against a 0.161 × 0.403 × 0.161 m box, with the
water height at four probes and the pressure at eight sensors on the box (1 kHz; data file of the
SPHERIC test case). `fv/examples/dambreak_box.rs` runs it on an octree mesh with the box cut out and no-slip walls
(80 mm cells, 27 700 cells, 3 s; 50 mm, 89 500 cells, stopped at 1.3 s; 30 mm, 974 000 cells, 2.5 s, 3 h 26 min on the GPU of a 4070 Ti), and on 80 mm with the
k-ω SST model and thin cells, the first of them 4 mm thick, along the floor (1.25 s) and along the floor and the box (3 s). The run on 30 mm is from the solver of
0.14.0, the others have the rules after it ("The face between water and air" and "Beside walls, and where faces turn", above):

| | measured | 80 mm | 50 mm | 80 mm, thin cells on the floor, SST | 80 mm, thin cells on the floor and the box, SST | 30 mm (0.14.0) |
|---|---|---|---|---|---|---|
| Water at H2 above 50 mm (s) | 0.406 | 0.382 | 0.414 | 0.407 | 0.407 | 0.396 |
| Water at H3, behind the box, above 50 mm (s) | 0.933 | 0.986 | 0.934 | 0.967 | 0.889 | 0.935 |
| Reservoir H4 below 0.40 m (s) | 0.584 | 0.598 | 0.609 | 0.597 | 0.597 | 0.607 |
| P1 peak, front, 21 mm up (kPa) | 9.86 | 7.67 | 8.38 | 7.19 | 7.42 | 11.76 |
| P2 peak, front, 61 mm up (kPa) | 7.60 | 5.56 | 6.87 | 6.18 | 6.19 | 8.02 |
| P3 peak, front, 101 mm up (kPa) | 6.32 | 4.80 | 4.32 | 5.23 | 5.07 | 4.55 |
| P4 peak, front, 141 mm up (kPa) | 6.87 | 3.73 | 2.64 | 4.14 | 4.14 | 3.30 |
| P1 less P4, 0.5 to 0.6 s (kPa) | 1.43 | 2.63 | 3.46 | 0.92 | 0.85 | |
| P1 less P4, 0.6 to 0.7 s (kPa) | 1.05 | 1.70 | 2.21 | 0.43 | 0.10 | |
| P1 to P4 from 0.8 to 1.2 s, mean over the measured mean | 1 | 1.13, 1.18, 0.94, 0.95 | 1.03, 1.14, 0.90, 0.89 | 1.05, 1.11, 0.93, 1.00 | 0.73, 0.78, 0.67, 0.78 | 1.04, 0.98, 0.80, 0.92 |
| Lowest on the top of the box, 0.4 to 1.0 s (kPa) | −0.01 | 0.00 | −0.00 | −0.40 | −0.04 | |

![Dam break with a box](results/kleefsman-dambreak/kleefsman_dambreak.png)

The release and the reservoir's level are right (the reservoir to 21 mm), the front to 0.024 s before the box and 0.053 s behind it, and the peaks on the two lowest front
sensors grow with the grid (P1 78, 85 and 119 % of the measurement on 80, 50 and 30 mm; P2 73, 90 and 105 %). P3 gives 68 to 76 % and P4 38 to 54 % of the measured
peak, a very short blow (cells of 3 to 8 cm smear it; the door's opening and the air are other candidates). Thin cells on the floor lift those two to 83 and 60 %.

**A pool in front of the box.** 0.2 s after the blow the pressure up the front of the box falls off as in still water in the experiment: a pool of slow water stands
there. The floor makes it. It has slowed down the lowest of the stream, and that comes to rest in front of the box while the rest goes over it. The layer is a
few millimetres (laminar) to two centimetres (turbulent) thick, so it has no room in the cells of the plain runs: there the stream turns up along the box, and the pressure
falls off 1.4 times as fast on 80 mm and 1.9 times on 50 mm. In two dimensions (`the_floor_makes_a_pool_in_front_of_the_box`) it falls off 1.7 times as fast as in still water on 40 mm cells, and 0.1 times with 4 mm cells
along the floor and the box. With thin cells on the floor here it falls off by 0.92 kPa from 0.5 to 0.6 s (measured 1.43, still water 1.18) and 0.43 from 0.6 to 0.7 s (measured 1.05): the eddy in the
pool is stronger than it was. So a stream that meets something standing on the ground wants a turbulence model and a few thin cells along the ground, the first at y+ up to about 200;
without a turbulence model the first cell has to be 1 to 2 mm. (Up to 0.14.0 coarse cells made a pool too, by an error: the scheme took the floor's own speed for the
slope of the flow in the cells on it, fault nine in "Beside walls, and where faces turn".)

From 0.8 to 1.2 s the mean pressure on the four front sensors is 0.94 to 1.18 of the measured on 80 mm, 0.89 to 1.14 on 50 mm, 0.93 to 1.11 with thin cells on the floor, 0.67 to 0.78 with them on the box too, and 0.80 to 1.04 on 30 mm.
The top of the box stays dry for the first second in the experiment. On 80 and 50 mm the water that passes does not suck at it, with thin cells on the floor only it sucks at it with up to 0.40 kPa, and with them on
the box too with up to 0.04 kPa (0.14.0: up to 0.31 kPa with the same cells). The peaks there before 2 s are 101 to 106 % of the measured on 80 mm and 99 to 128 % with thin cells on the box; in 0.14.0's run on 30 mm they read
50 to 115 % over. Status **partial**; the quick check `vof_kleefsman` (standard tier) holds the 80 mm numbers. The data file is the SPHERIC one, the numbering of its probes H1 and H3
is the reverse of the figure's (see the case's README).

### KCS in regular head waves (Tokyo 2015 Case 2.10)

[`validation/kcs-waves/`](validation/kcs-waves/): the KCS towed in regular head waves, free in
heave and pitch, against the FORCE Technology measurements of the workshop (model 2,
Fr = 0.261, five waves with λ/Lpp from 0.65 to 1.95). `reference.csv` cites the first-harmonic
heave and pitch and the mean C_T at λ/Lpp = 1.15; the measured harmonics of all conditions are
in the workshop's workbook, which states no terms of use and is not in the repository.
**Not validated yet**: the case runs on top of the calm-water
KCS, which does not yet give a trusted C_T, and the wave tank above.

## Finite-volume solver: moving meshes (WP-FV-08)

PIMPLE runs on moving meshes in ALE form: the convective flux is the flow flux minus the mesh
flux, and ∂/∂t uses the old cell volumes. The mesh flux is the volume each face sweeps
(`fluidcraft_motion::swept_volume`), combined like the time scheme (BDF2:
`(1.5 δV^{n+1} − 0.5 δV^n)/Δt`), so the space conservation law (GCL) holds to round-off for
rigid and deforming meshes. Whole-domain rigid motion comes in through the motion contract
(`Simple::apply(MeshUpdate::Rigid)`), a deforming mesh as `MeshUpdate::Deform` or
`Simple::move_mesh(points)`. Walls with `FlowBc::MovingWall` move with the mesh. Tests:
`fv/tests/moving.rs`.

| Test | Result |
|---|---|
| Uniform flow on a distorted 16² mesh whose interior points wobble (boundary fixed), 15 steps, Euler | max \|u − U\| 1.9e-14 |
| Same with BDF2 | 2.2e-14 |
| Uniform flow, whole domain rotating and translating through `MeshUpdate::Rigid`, BDF2 | 6.0e-15; cell volumes unchanged to 1e-14 |
| Piston: left wall moves at V, mesh squeezed, start from rest | outlet flux V·A to 1e-9 every step; cell velocity error decays to 1.2e-8 after 40 steps |

Without the GCL-consistent mesh flux the uniform-flow tests fail at the size of the mesh
velocity. The cell-velocity mode after the impulsive piston start decays by about 0.6 per
step: the transient Rhie–Chow term carries the start from rest; the fluxes themselves are exact
from the first step.

**Moving mesh (whole-domain rigid motion) and fluid–body coupling**: the same 30° wedge, 60 × 60,
computed in the earth frame with the whole mesh moving down at 1 m/s through the solver contract
(`FreeSurfaceRun::with_whole_domain_motion`, `step_coupled` with a prescribed body, two outer
iterations per step so every step is also redone once from its start). The averaged pressure peak
is 6.12 against 6.11 in the wedge's frame (+0.2 %). It lies at η = 0.22 against 0.34, on a top so flat that the two
profiles are nowhere more than 1.6 % of the highest pressure apart; the water volume error
is 5e-16. Freely falling (25 kg/m for the half model, no gravity, entering at 1 m/s, 6-DOF body
with Aitken coupling), the wedge slows to 0.82 m/s at t = 0.04 s. By von Kármán's momentum argument,
with the water that goes with the wedge as the similarity solution has it, it should be 0.84 m/s, and the
two stay within 2.6 % after the first quarter of the run. That is a check of the coupling, not a validation;
the drop test (VAL-08, partial) is the wedge drop on a moving mesh above.

## Overset meshes (2D, lagged coupling)

A body gets its own mesh, laid on top of a fixed background. FluidCraft cuts out the background
cells the body mesh covers near the body, marks two layers of *interpolated* (fringe) cells at
each hand-over and finds a solved *donor* cell for each on the other mesh. The overlap is
chosen automatically (the smallest that gives every interpolated cell a solved donor, plus one
layer) and reported with its rule. The solver holds interpolated and cut-out cells fixed during
each linear solve and refreshes them after every outer iteration (under a free surface the
pressure of the meshes is solved as one, see below). Case files:
[`validation/overset-2d/`](validation/overset-2d/), code: `overset/`.

![Overset cell types around the DFG cylinder](results/overset_cell_types.png)

*Left: the background channel; right: the cylinder's O-grid. Blue cells are solved, orange cells
are interpolated from the other mesh, grey background cells are cut out. Made with
`cargo run --release -p fluidcraft-overset --example overset_picture -- out.png out.vtu` (the VTU
has the cell types for ParaView).*

In Studio, `fluidcraft_api::overset_view::OversetView` (from `OversetSea::view()` for a
lifeboat drop) draws the overset meshes in the mesh scene with the same colours: solved,
interpolated, cut out (hidden like solid cells) and no donor (red), and the hover read-out
names the mesh and the kind. The solvers' cell mask (`FieldSource::cell_mask`) follows the
assembly too, so result views and colour scales skip cut-out cells. Tests:
`api/src/overset_view.rs`, `overset/tests/vof.rs::cell_mask_shows_the_overset_kinds`.

**Interpolation must be quadratic.** With an overlap of a fixed number of cells, the error made
at the interpolated cells is amplified by about one over the overlap width, i.e. by 1/h. Linear
interpolation (error h²) therefore made the Poisson solution only first order (orders 0.5 → 1.0
in our first run); quadratic least squares over two rings of donor cells (error h³, measured
order 2.9) gives second order, as Chesshire & Henshaw (1990) predict.

| Test | Result |
|---|---|
| Poisson, manufactured solution, background 40² → 80² → 160² with a rotated patch | L2 error 1.04e-4 → 2.60e-5 → 6.5e-6, order **2.00** |
| Poiseuille flow, 64 × 32 channel with a rotated patch in the middle | L2 velocity error 4.81e-4, single mesh 4.23e-4 |
| Poisson in 3D, unit-cube background 16³ → 32³ with a cube patch rotated about a skew axis | L2 error 6.51e-4 → 1.63e-4, order **2.00** |
| Hand-over mass imbalance, Poiseuille with patch (64 × 32) | 3.5e-5 of the throughflow (background), 4e-14 (patch) |
| Volume integral without double counting (cylinder case) | 1.58038 vs 1.58037 for a round wall (the wall is a polygon); was 1.5811 with sampled coverage |
| DFG 2D-1, Re = 20, h = 0.01, 96 cells around (9 884 cells), lagged | C_D 5.549 (−0.5 %), 546 iterations |
| Same, implicit momentum coupling (default) | C_D 5.562 (−0.3 %), 563 iterations, 28 s |
| DFG 2D-1, Re = 20, h = 0.005, 160 cells around (38 800 cells) | C_D **5.5645** (−0.27 %), C_L 0.0101 (−5 %), Δp 0.1172 (in range 0.1172–0.1176) |

The cylinder's O-grid reaches out to r = D (one diameter from the centre) and its outer cells match the background
size (ratio 1.6); the overlap check reports a ratio above 3 as a warning. C_L is a small
difference of two large numbers and sensitive to the pressure interpolation at the hand-over;
the benchmark gives 0.0104–0.0110. In this single-phase solver mass is not yet corrected
across the hand-over: the solved cells are divergence free to 1e-12, but the net flux into the
cut-out region is not forced to zero. The free-surface solver does that now (WP-FV-16, under
"Moving overset body with a free surface"); the same group-potential step can go into the
single-phase pressure correction.

**Implicit coupling.** By default (`Coupling::Implicit`) the interpolated cells are extra rows
`φ_r − Σ w φ_donor = 0` of the momentum systems, solved together with the flow cells by
BiCGStab, so the hand-over has no lag. Poiseuille with a patch converges in 408 outer
iterations instead of 778 (single mesh: 412). The pressure equation stays lagged: with implicit
rows there, continuity drifted upwards on DFG 2D-1 while the pressure solves reported converged,
so this needs the mass correction (FV-16) first. `Coupling::Lagged` is the fully lagged option.

### Overset with a free surface (VOF)

`TwoPhase::set_constraint` couples the free-surface solver to an overset assembly. The outer
boundary of a body mesh is `FreeSurfaceBc::Overset`, with no flux through it. The water volume
counts each point once, and the hydrostatic start iterates the hand-over between the meshes,
so set the constraint before `set_water`. The free surface is handed over as a surface rather
than as a field:

- **α** is not interpolated: a quadratic, or even a bounded, interpolation smears the surface
  over the stencil and puts mixture density into air cells next to it. Instead, the donors give
  the local surface level l_s (cut donors give their own level; pure donors bracket it), and the
  receptor is filled up to that level: α = (l_s − lo)/(hi − lo), where lo and hi are the cell's
  lowest and highest points against gravity.
- **Pressure**: neither p_rgh (it jumps at the surface) nor p (it has a kink there) is
  interpolated as it is. Each cell is read as a hydrostatic column, with
  p_rgh = p(l) + ρ_w g l − g lo (ρ_w − ρ_a)(1 − α) and l its own surface level. This is the
  column form the VOF stream uses at its hydrostatic outlet. Every donor gives the pressure at
  l_s through its own column; these values are interpolated, and the receptor's p_rgh follows
  from its own column.
- **The meshes' pressure is solved as one.** With the water where it is, what a receptor takes is
  linear in its donors' p_rgh, but for a part that depends on α alone (`vof/inter/hand_over.rs`,
  made once a time step). So the pressure equation has the hand-over in it: BiCGStab over the
  solved cells, with each held cell following its donors (`solve::joined`). Where no boundary
  gives the pressure (a closed tank) each mesh is still solved by itself with the other's
  latest values, because the two do not hold quite the same volume.

Tests are in `overset/tests/vof.rs` (tank, patch of side 0.4 rotated by 0 or 0.4 rad):

| Case | Result |
|---|---|
| Still water, patch fully under water | max \|u\| 1.6e-9 m/s, mass error 1e-15 |
| Still water, patch in the air above it | max \|u\| 2.3e-10 m/s, mass error 1e-15 |
| Surface through the patch, aligned cells, 24² and 48² | max \|u\| 1.8e-8 m/s (water 8e-10), mass error 2e-16 |
| Surface through the patch rotated by 0.4 rad, 24² | **1.9e-8 m/s** (water 3e-10), mass error below 1e-15; 1.43 m/s with the water spread over its cell (0.14.0) |

On aligned cells, the first version (which interpolated α and p) gave 0.7–1.2 m/s on 24² and
was unstable on 48². The rotated case is now as good as the VOF scheme is on its own: a single
mesh cut obliquely by the surface has the same air currents. Those currents come from
balanced-force VOF on oblique cells, not from the overset coupling.

**On the level gravity term** (VOF's `Settings::level_gravity`, the default). Receptors whose
stencil is cut, or holds both phases, follow one plane. α is the fraction of the cell below the
plane that holds the water of donors and receptor (`init::group_level`, `cell_fraction_below`),
and p_rgh = Σ w (p_d − Φ_d(l)) + Φ_r(l), where Φ(l) is the p_rgh that still water up to l gives a cell
(`TwoPhase::level_potential`). One-phase stencils interpolate. Still water
then stays still across the hand-over at any cell angle; the rotated case had 1.4 m/s before.
One pitfall: when a stencil spans a surface lying on a cell face, so that no cell is cut,
plain interpolation mixed the water and air p_rgh and gave 12 m/s. It must be treated as a
two-phase stencil. The tests start from `set_calm_water`, an exact plane fill. A sampled fill
(`set_water`) leaves 2e-3 m/s, because its cut cells are not quite plane-consistent.

### Moving overset body (VAL-07 part 2)

`MovingOverset::place(flow, k, placement)` moves a body mesh within a PIMPLE time step: the
assembly is redone, the flow mesh moves with swept-volume fluxes (GCL), cells that the body
uncovers are filled from their neighbours (in every time level), and the new interpolation
takes over. Check: a cylinder oscillating in line in fluid at rest (KC = π, Re = 31), against
the same flow on one body-fitted mesh moving as a whole (whole-domain motion, MOT-04). Case
files: [`validation/overset-moving/`](validation/overset-moving/).

| Mesh | Peak F_x, overset vs whole domain | RMS difference of the histories |
|---|---|---|
| 24 cells around, 16 steps per period (test) | +0.12 % | 1.7 % |
| 48 cells around, 20 steps per period | **+0.16 %** | 0.17 % |

The requirement (VAL-07) is a peak within 3 %. History:
`results/overset_oscillating_cylinder.csv`.

**Through the solver contract.** `FvSolver::new_overset(setup, region, mesh, overset_patches,
assembly, motion)` runs the same thing as the run engine drives a solver: the body state given
to `outer_iter` places the body mesh at the first outer iteration of each step, and the
bodies' no-slip walls move with the mesh. Test `overset/tests/moving.rs::oscillating_cylinder_through_the_solver_contract`:
the force history equals the direct run's (0.00 % peak, 0.00 % RMS). It is loosely coupled: a
free body's pose is taken once per step, because the single-phase solver has no start-of-step
snapshot to redo the step from (the free-surface run has one and redoes every outer iteration).

**Moving overset body with a free surface.** `FreeSurfaceRun::with_overset_motion` lets the
run engine move an overset body mesh in a VOF run (the `BodyMeshMotion` interface in fv, which
`MovingOverset` implements): every outer iteration goes back to the start of the step, places
the body mesh at the latest pose, redoes the assembly, moves the mesh, fills the uncovered
cells and hands the new interpolation over. This was needed for it to stay stable:

- Cells inside the solid (holes without donors) keep their values, and faces between two held
  cells carry no flux. Before, they drifted on their own stale fluxes and reached 30 m/s.
- The flux that carries α is made divergence free on the cells solved now (`vof/inter/projection.rs`,
  a flux-only projection with φ = 0 in held cells). When a body starts or accelerates, its wall
  fluxes jump to the new face speed while the fluid beside it still carries the old one. The α
  transport then put α up to 1 + Δv Δt / h (1.4 at the start of the towed cylinder).
- The surface level that fills α in interpolated cells is taken only from donors that show both
  phases. A submerged cell at α = 0.999 would otherwise put a "surface" at its own top and empty
  the cells above it.

And this for the force on the body to be right:

- *Only α rides on that flux.* The momentum equations start from the flux the fluid had
  (`TwoPhase::settled_flux`), since it is their pressure that sets the fluid in motion. They used to
  start from the corrected flux too. That one moves with the body already, so the pressure had
  nothing left to do, and the body did not feel the water it had to push away.
- *The walls have the speed they have at the end of the step*, in both ways of motion
  (`set_wall_speed`). With the mean speed over the step, second-order time steps (BDF2) saw
  the wall's speed jump back and forth, and the force jumped whenever the step changed its length.
- *The meshes' pressure is solved as one* (above). With the other mesh's pressure of the step before,
  the force began a sixth too low and took some fifteen steps to come right.
- *The pressure is handed over after the missing water has been put back* (`conserve_water`), not
  before. It belonged to another water level than the solved cells had, and blew the air beside a
  sinking patch to 0.4 m/s. On a face between a held and a solved cell the two fluids counted one behind
  the other first; now they do on every face ("The face between water and air" above).

Test `overset/tests/body_force.rs`: a cylinder (D = 0.1 m) deep under a surface is pushed down from rest
with 10 m/s², in twelve even steps and in sixteen steps of changing length. Water without friction
would push back with 77.3 N/m (its added mass is the water it displaces).

| | Force over the steps, N/m |
|---|---|
| Overset, even and uneven steps | 73.2 to 73.7 |
| Whole-domain motion, even and uneven steps | 73.2 to 73.6 |
| Up to 0.13.0, overset, even and uneven steps | −39 to 0 |
| Up to 0.13.0, whole-domain motion, even steps | 36 and 92 in the first two steps, then 73.2 to 73.5 |
| Up to 0.13.0, whole-domain motion, uneven steps | −117 to 435 |

Tests in `overset/tests/vof.rs`, run through the solver interface as the run engine drives it:

| Case | Result |
|---|---|
| Patch sliding through the surface at 0.2 m/s, 24², 2 outer iterations | max \|u\| 2.0e-8 m/s, mass error **2e-12** (was 1.6e-3) |
| Cylinder (D = 0.1, body mesh to r = 0.2) under water at rest, 40² | max \|u\| 8.0e-9 m/s, mass error **4e-16** (was 1e-3) |
| Same cylinder towed from rest at 0.3 m/s, 30 steps | max \|u\| 0.39 m/s (potential flow: 0.6), mass error **below 1e-15** (was −5.8e-3), surface correction 1.1e-4 of the volume |

The mass numbers are after the mass conservation work (FV-16, below). The first version of the cylinder
test (24² background, body mesh to r = 0.15) diverged. The preflight had already warned about
it ("34 interpolated cells take their values from other interpolated cells", size ratio 6.1),
so the test now asserts that its mesh passes the preflight without warnings.

**Second-order time steps across a hand-over.** With BDF2 the α step moves the water with the
flux extrapolated to the middle of the step, φⁿ + ω/2 (φⁿ − φⁿ⁻¹). Each of the two balanced on the
cells that were solved then. When a moving body mesh had handed cells over, the
extrapolated flux carried water into them: the sliding patch stirred the water up to 3.9 m/s.
Now the extrapolated flux itself goes through the projection for the cells held now, and the
patch is at 2e-8 m/s.

**Mass conservation across a moving hand-over (WP-FV-16).** Before, the towed cylinder lost
0.6 % of its water in 30 steps and the sliding patch swung by ±2e-3. Two separate causes, found
by splitting the water volume into the deep water, the water near the surface and the counted
volume:

- *The volume was measured wrongly.* Each point of the domain must count once, by the mesh that
  solves it. The coverage of a solved cell under a body mesh came from 25 sample points along
  the lines from its centre to its corners. Those lean to the centre, so the counted fluid
  volume swung by ±6e-4 (cylinder) and ±1e-3 (patch with aligned edges) as the body moved by
  fractions of a cell. Denser samples of the same kind did not help. Now the part of a solved
  cell under solved cells of a higher mesh is computed exactly, by clipping the cell polyhedron
  with those cells' face planes (`overset::clip`). The counted volume is exact to 1e-14 for
  every position. Interpolated cells fill gaps that no solved cell covers, sampled evenly
  through their volume. Test: `overset/tests/assembly.rs::covered_volume_stays_put_as_the_body_slides`.
- *Water really drained into the hand-over.* The interpolated pressures do not make the net
  flux from the background's solved cells into its cut-out region zero. In a tank that region
  holds a fixed volume, so the difference left through the free surface and the surface sank:
  1.2e-4 m³/s, growing, measured face by face. Now the projection before every α
  step on overset meshes gives each connected group of held cells one constant potential on
  top of φ = 0. The constants are chosen so that every group's net flux, relative to the moving
  faces, vanishes. This costs one Poisson solve per group (usually two) and time step. When a step
  is done again for a new place of the body, the solves start from the ones before.
- *Whatever is left* (interpolated α where the surface crosses an overlap is not conservative)
  goes back into the solved surface cells, in proportion to α(1 − α), at most 0.1 in α per
  cell per pass (`conserve_water`). The amount is booked in `overset_volume_correction`, so the
  mass monitor stays honest. In the towed cylinder that is 1.1e-4 of the volume over 30 steps.

The 3D lifeboat smoke test also got faster (40 s instead of 52 s).

**Overlap at the waterline.** With a free surface set, the automatic overlap now starts from
2 × fringe layers + 4 layers, so there is room for 4 cells between the hand-overs at the
waterline (`overset.surface_overlap`). Where the body mesh is too thin for that, the warning
gives the extra distance in metres: *"Let the body mesh reach about 0.28 m further from the
hull at the waterline (a larger hull zone margin) …"*. On the coarse smoke-test plan the gap
went from 2.1 to 3.3 cells. The remaining gap is the 3.2 m hull zone, which is only 4 outer
cells.

**In the run engine.** When a sea's `body_mesh_motion` is `overset`, the run meshes the sea
(`fv::sea_mesh::background`) and the hull zone (`hull_zone`) from the sea plan. The hull zone's
outer sides become its hand-over (`overset/x-` …), and the two meshes are assembled with the
waterline checks of the plan. The hull zone follows the free body through
`free_surface_run_overset`. Assembly errors stop the run with their fix; warnings go into the
run summary. Smoke test (`api/tests/overset_drop.rs`): an 8 m ellipsoid hull dropped from the
lifeboat template on a coarse plan (hull cell 0.4 m, band cell 0.4 m, hull zone 3.2 m). That
gives 148k cells (130k sea, 18k hull zone) in 3D. Meshing and assembly take 5 s, the calm-water
start 22 s, and each step about 10 s (2–3 outer iterations). Three steps run with finite loads.
This coarse plan is also where the preflight speaks up: only 3.3 cells lie between the
hand-overs at the waterline (the size-ratio warning went with the mesher fix in PR #85). A first try with a
1.6 m hull zone was stopped by `overset.orphans`.

**Waterline checks.** Lifeboat practice is a fine body mesh with matching background cells in
a band around the water surface that grows outwards. With `Settings::free_surface` set (calm
level and band half-width), the overset check warns about two things, each with a place and a
fix:
- `overset.surface_size_ratio`: cell sizes at a hand-over in the band differ by more than a
  factor 2. With the sea mesh plan (`FreeSurfaceBand::from_sea_mesh`), the limit is 1.1 × its
  band cell / hull cell (L/80 against L/150), so the plan's own defaults pass;
- `overset.surface_overlap`: the hand-overs of the two meshes are fewer than 4 body cells apart
  in the band.

Both are tested in `overset/tests/vof.rs::waterline_preflight`.

**Motion preview.** Before a run, the bodies can be moved along their path with no flow and the
assembly checked at every sample (`overset::preview::check_motion`). A cylinder moved towards
the edge of the background is reported at the first sample where its mesh sticks out: *"At
t = 1.2000 s: 18 cells at the outer edge of mesh "Cylinder" have no other mesh behind them …
(near x = 2.016, y = 0.027)"*. The α mass monitor uses the same assembly: `Assembly::integrate`
counts each point of the domain once (by the highest-priority mesh that solves it), and
`Assembly::interface_flux` gives each mesh's net flux into its interpolated region.

**Overlap check in plain language.** Every problem names the mesh, the number of cells, a point
to look at and what to do, e.g. *"32 cells at the outer edge of mesh "Cylinder" have no other
mesh behind them to take values from (near x = 2.34, y = 0.05). Make sure the body mesh lies
completely inside the background mesh: enlarge the background, or move the body away from the
domain boundary."* Rules: `overset.orphans` (error), `overset.overlap` (interpolated cells that
depend on other interpolated cells), `overset.size_ratio`, `overset.no_overlap`,
`overset.2d_plane`.

### Free fall into water: overset against whole-domain motion

This shows that a moving overset body mesh (MOT-06) gives the same physics as moving the whole
mesh (MOT-04) when the body is free and enters water. A 2D cylinder (D = 0.1 m, half the
density of water) starts at 1 m/s a fifth of its radius above calm water. It falls in under
gravity, and its heave comes from the fluid force (6-DOF, `step_coupled`, implicit coupling). It
is computed twice:

- overset: a body ring to r = 0.2 over a fixed uniform box (half width 0.6) whose cells match
  the ring's outer cells;
- whole domain: one ring to r = 0.6 that moves with the body. It has the same wall cell and
  10 % growth.

Case files: [`validation/overset-vs-wdm-drop/`](validation/overset-vs-wdm-drop/). The force is
compared from t = 5 ms on, because the start itself (body at V0, fluid at rest) gives each mesh
its own spike in air.

| Cells around | Peak force | RMS force difference / peak | Speed difference / V0 | Position difference / fall |
|---|---|---|---|---|
| 32 (test, overset 4576 cells) | −0.4 % | 1.34 % | 0.24 % | 0.11 % |
| 48 (overset 5268 cells) | +1.2 % | 1.22 % | 0.15 % | 0.05 % |
| 64 (overset 6673 cells) | **+2.1 %** | **1.49 %** | **0.21 %** | **0.07 %** |

The tolerances are a peak within 6 %, an RMS difference within 2.5 % of the peak, speed within
0.5 % of V0 and position within 0.3 % of the fall. All three meshes meet them. The impact force is noisy
in both runs (VOF slamming), so its single peak is the weakest measure. The preflight warns at the
waterline with 2.2 cells (32) and 2.8 cells (64) between the hand-overs, against 4 wanted. The
hand-over correction puts back 1.6e-5 (32) and 3.3e-5 (64) of the water. The 64-cell histories are in
`results/overset_cylinder_drop.csv`.

Up to 0.13.0 the two runs differed by 3.9 % (32) and 5.4 % (64) in RMS and by 2.2 % and 1.8 % in speed, and
the overset peak was 8 % too high on the finer mesh. That came from the force on a body whose speed
changes, on overset meshes and with whole-domain motion alike ("Moving overset body with a free surface"
above).

**What this found: a cell moving vertically through the surface.** The first cross-check had
11 % in speed, and the hand-over correction put back 2.8 % of the water. A patch sinking
through the surface in still water showed the cause: 34 m/s in the air beside it at
0.2 m/s, and 4 m/s even at 2 mm/s. With gravity off, or with horizontal motion, it stayed still.
p_rgh = p − ρ g·x carries each cell's mixture density. It is not constant on the hydrostatic
line in a cut cell, so two values were stale when the hand-over read them before the next
pressure solve:

- *After a mesh move.* A cell kept its p_rgh, which moves its p by ρ_mix g Δh. The hydrostatic
  change is ρ_side g Δh, where ρ_side is water below the cell's own level and air above it. Now
  `TwoPhase::move_mesh` keeps each cell on the hydrostatic line through its own surface level
  (−g∫ρ dh from the old to the new centre height), so pure cells keep p_rgh.
- *After the α step.* A donor that the surface had just reached handed over the air p_rgh it
  had under the new mixture density. Now the solved cells keep p, not p_rgh, on overset
  meshes, and the hand-over comes after that.

Also: the overset plane for α and p is fitted to the donors alone when they show the surface,
so the receptor's own old α no longer holds its plane back. Overset patch faces now carry
the mesh flux (nothing relative to the moving faces) rather than none.

`overset/tests/vof.rs::patch_sinking_through_the_surface`, 24² tank, patch of side 0.4, 25
steps:

| Speed | Before | Now |
|---|---|---|
| 2 mm/s | 3.6 m/s, mass error −9e-3 | 3.7e-9 m/s (still water: 1.3e-8), mass error 3e-16 |
| 0.2 m/s | 34 m/s, mass error 9e-3 | 3.8e-4 m/s, mass error 2e-16 |

Spatial search (shared by overset, probes and the mesher): a BVH over cell boxes and an exact
point-in-cell test that splits each cell into tetrahedra around its centre (watertight on warped
faces). On one core, 216 000 distorted hexahedra: index 0.4 s, 2.9 µs per located point;
1.3 M tetrahedra: 1.9 s, 6.6 µs per point; inside/outside of a closed surface 5–7 µs per point
(`cargo run --release -p fluidcraft-mesh --example bench_search`).

## Octree mesher, castellated stage (WP-MSH-03, MSH-07)

`fluidcraft_mesh::octree` splits the domain into root cells of the base size and halves them per
axis towards the sizes asked for at surfaces, in boxes and in the free-surface band, keeping
`buffer_layers` cells of each size and 2:1 balance across faces; cells whose centre lies inside a
body are removed. `fluidcraft_fv::sea_mesh` builds the lifeboat sea and hull-zone specs from the
case's `SeaMesh` plan (growth 1.2 per layer → 4 cells before each doubling). Tests:
`mesh/tests/octree.rs`, `fv/tests/octree.rs`.

| Test | Result |
|---|---|
| Uniform box, refinement box, sphere cut out, 2D cylinder | closed cells (open ratio < 1e-6), positive volumes; domain sides covered exactly; sphere volume within 15 % at h = R/8 |
| Free-surface band ±0.5 m, dz 0.125, dx 0.5 | every cell in the band has exactly that size; sizes only grow above it |
| Poiseuille, 2D, two refinement levels with hanging nodes in the channel | L2 velocity error within 10 % of the uniform base grid's |
| DFG 2D-1, Re = 20, castellated cylinder (no snapping), surface cells D/25, D/50, D/100 (7–10k cells) | C_D 5.534, **5.576** (−0.07 %), 5.593 |
| Lifeboat sea from the plan (L = 8 m, H = 32 m, Draft): 144 × 115 m, with the entry sphere (r = L/2, cubic band cells) | 488 k cells in 8.6 s; hull zone 85 k cells in 1.3 s |
| Sphere region inside the band | every cell within the sphere is a cube of the band cell size |

The castellated drag needed one solver fix: `Simple::face_forces` used only the tangential part of
the wall velocity difference. On a stair-stepped wall the normal part carries the shear of the
real, tilted wall, and dropping it lost 25 % of the viscous drag (C_D 5.0). The force now uses
the whole difference, as the momentum equation's wall flux does; on smooth walls nothing changes.

### Snapping and the automated external-flow mesh (WP-MSH-04)

`fluidcraft_mesh::snap` moves every point of a stepped wall to the nearest point of its surface,
spreads the move over 3 point layers into the fluid, halves the move of any cell that turns
invalid (a negative face-centre tetrahedron, or a face above 70° non-orthogonality), then wins
back as much of it as stays valid by bisection. `fluidcraft_fv::auto_mesh` plans and meshes an
external-flow case (base L/5, surface base/16, wake base/4, growth 1.2) and snaps it. Tests:
`mesh/tests/snap.rs`, `fv/tests/octree.rs::dfg_2d1_snapped`, `api/tests/fv_run.rs`.

| Test | Result |
|---|---|
| Sphere R = 0.5, wall cells R/8 | no invalid cells; every wall point within 6.4 % of a wall cell of the sphere (castellated: up to ~87 %); fluid volume error 0.0077 → 0.0042 m³ |
| DFG 2D-1, wall cells D/16, castellated vs snapped | C_D 5.534 vs 5.536 (both −0.8 %): the step errors largely cancel in the cylinder's drag |
| Sphere part through the commands (automated mesh, laminar run) | no bad cells; the run finishes with finite reports |

Prism layers (`fluidcraft_mesh::layers`, WP-MSH-05) are extruded from the snapped wall along
point normals: the wall points move out by the stack's thickness and the layers fill the gap,
thinned in proportion where the stack would take more than half the wall cell. The mesh is
accepted when every cell has a positive volume, is closed and every internal face is crossed
forwards (non-orthogonality < 89°); the top prism inherits the snapped face's tilt, so the
quality summary can show faces between 70° and 89° there.

| Test | Result |
|---|---|
| Snapped sphere, 5 layers, first 1 mm to 1 µm, ratio 1.2 | 5 prisms per wall face, patch sizes unchanged, fluid volume unchanged to 1e-9, all valid |
| DFG 2D-1, D/16 snapped + 4 layers (D/400, ratio 1.3) | C_D 5.516 (−1.1 %); the front and back gain two faces per prism |
| Sphere part through the commands with 3 layers | prisms on every wall face; the run finishes |

Not yet: sharp feature edges are not captured (a cube's edges round off by up to a wall cell's
projection); layers do not yet collapse where the stack meets a domain side.

### The default sphere end to end on the finite-volume solver

`api/tests/sphere_fv.rs` meshes the Studio's default sphere (1 m) with the automated mesh
(base size coarsened to 0.5 m for test time; snapped wall, automatic prism layers) and runs it
steady. It runs before every merge and every Windows build:
`cargo test --release -p fluidcraft-api --test sphere_fv -- --nocapture`.

| Test | Result |
|---|---|
| Re 100, laminar, 250 iterations | C_D within 12 % of 1.087 (Johnson & Patel 1999); measured 1.152 on the full 0.34 M-cell default mesh, the domain's blockage gives about +3 % |
| Re 6.7e5, k-ω SST (the default case), 60 iterations | bounded: \|u\| < 2.5 U, p within the stagnation range, C_D finite |
| Re 1.1e6 (17.1 m/s), k-ω SST, 100 iterations | bounded past the limited start (iteration 60); with linear-upwind momentum it diverged on iteration 61 |

Before 0.8.2 the default case diverged to C_D 1e77 within 20 iterations (laminar too). Three
causes, all fixed: the non-orthogonal part of the diffusion flux was unbounded on the snapped
wall cells (now limited to the orthogonal part, Jasak 1996, in the matrix and in the
flux alike, on any mesh with a face more than 70° off orthogonal; better meshes keep the
unlimited second-order schemes); the linear-upwind convection gradient was unlimited (now Barth–Jespersen 1989);
steady momentum relaxed at 0.8 (now 0.6; the snapped mesh diverges at 0.7); and the uniform
start put the whole mismatch around the body into the first pressure correction (p at 60 times
the stagnation pressure on the coarse test mesh, which then diverged). Steady runs now start
from potential flow: u − ∇φ with ∇²φ = ∇·u, tangent to the walls. Prism stacks are
now smoothed along the wall so neighbouring points differ by at most 30 % in thickness.

Before PR #120 the default case gave C_D 0.047 at Re 6.7e5, with the bubble behind the sphere
closing 0.12 D downstream and the wall pressure there recovering to C_p +0.24. The cause was the
Barth–Jespersen limit on the convection gradient, which acted on the whole mesh because the snapped
wall cells had faces above 70°. The wall mesh now has none, so steady runs limit only their first
60 iterations (`LIMITED_START`). Released after that, linear-upwind momentum diverged at Re 1.1e6
(17.1 m/s, where the automated mesh moves the first cell to y⁺ 30): on the first unlimited
iteration |u| rose from 1.5 U to 7 U in thinned prism cells on the front half, then tenfold per
iteration, and a transient run on the test mesh diverged within five steps. In thin cells on a
curved wall, the extrapolation along a cell's long side multiplies the gradient's error from the
steep near-wall profile. Runs with a turbulence model therefore convect momentum with the per-face
TVD scheme (limitedLinear, as k and ω), which keeps each face value between the upwind and the
linearly interpolated one. It runs both cases, steady and transient, and on the backward-facing
step it moves reattachment by 0.25 % (see that case's README). Limiting with Barth–Jespersen
throughout also runs, but it closes the wake again: C_D 0.056 and base C_p +0.19 at Re 1.1e6.
Laminar runs keep linear upwind.

The drag on the default mesh (0.23 M cells), SST:

| Re | Momentum | Iterations | C_D (friction) | Separation | Wall C_p behind 130° | Side force |
|---|---|---|---|---|---|---|
| 6.7e5 | linear upwind (before) | 225–500 | 0.155–0.166 (0.013) | 105–110° | −0.13 to −0.07 | grows to 0.10 |
| 6.7e5 | TVD (now) | 300–400 | 0.165–0.178 (0.0175) | 115–120° | −0.14 to +0.01 | peaks at 0.04, 0.006 at 400 |
| 1.1e6 | TVD (now) | 200–300 | 0.155–0.179, still rising (0.025) | 115° | −0.14 to −0.04 | 0.01–0.05 |

The two schemes differ by 7 to 13 % in C_D and by a third in friction on this mesh (cells of D/16
in the wake box), a measure of its discretisation error. Measured just above the drag crisis is C_D
about 0.09 (Schlichting, as cited by Chang et al., AIAA 2011-3204), with separation at 114° at Re
4.2e5 and 120° at 1.1e6 (Achenbach 1972). Part of the gap is the model: the RANS models here are
fully turbulent from the stagnation point, while in the experiment the layer stays laminar over the
front and is thin when it turns turbulent. At Re 1.14e6 the measured value is 0.120 (Achenbach
1974), and fully turbulent simulations that resolve the wake give 0.10 to 0.14 (DES, Constantinescu
& Squires 2004; LES, Kim & Choi 2001; PANS k-ε on 1.8 M cells, 0.138 to 0.141), all as quoted by
Saroha, Sinha & Lakshmipathy (J. Appl. Fluid Mech. 11(5), 2018). The steady run there, 0.155 to
0.179 and still rising, lies 10 to 30 % above them, and the first cell at y⁺ 30 accounts for about
0.009 of that: it raises the friction to 0.025, against 0.0175 at Re 6.7e5 with y⁺ 1, where it
should be a little lower. Wall functions put the first cell centre across most of the thin,
accelerating layer on the front half. Open: a transition model for the drag crisis, the automated
mesh's y⁺ 30 fallback at higher speeds, and a finer wake.

### Bodies in the wind on the automated mesh

Five cases set up the way a new user does it: a [car](validation/fv-ahmed-body/README.md) (`fv-ahmed-body`), [simple
shapes](validation/fv-simple-bodies/README.md) (`fv-simple-bodies`), a [building](validation/fv-silsoe-cube/README.md)
(`fv-silsoe-cube`), a [long wing](validation/fv-rectangular-wing/README.md) (`fv-rectangular-wing`) and a [wing
section](validation/fv-naca0012-lift/README.md) (`fv-naca0012-lift`). The first four go into the wind tunnel template, the wind
gets a speed, and the run starts. The section gets the mesh the program makes for it. Cell sizes, wall layers, room and numerics
are the program's own (the building has 15 heights of room behind it). Only the turbulence model is picked by hand: k-ω SST, as
tutorial 1 has it, where the template itself adds a model for transition. All runs are steady, and the numbers are means over the
last quarter of the iterations on 26 December 2026 with the code of the version after 0.14.0. `python3 scripts/plot_bodies_in_the_wind.py` draws
the figures from `results/bodies-in-the-wind/*.csv`.

| Case | Mesh | Quantity | Computed | Measured | Difference |
|---|---|---|---|---|---|
| Ahmed body, slant 25° | Standard, 139 674 cells | Drag without the legs | 0.265 | 0.299 | −11 % |
| | | Lift | 0.243 | 0.345 | −30 % |
| Ahmed body, slant 35° | Standard, 138 588 cells | Drag without the legs | 0.286 | 0.279 | +2.5 % |
| | | Lift | 0.038 | 0.004 | +0.034 |
| Disc | Standard, 254 580 cells | Drag | 1.184 | 1.17 | +1.2 % |
| Half ball, flat side first | Standard, 298 805 cells | Drag | 1.210 | 1.17 | +3.5 % |
| Cube on the floor | Standard, 519 639 cells | Drag | 1.114 | 1.05 | +6.1 % |
| Cube on edge on the floor | Standard, 280 343 cells | Drag | 0.847 | 0.80 | +5.8 % |
| Cone of 60°, point first | Standard, 296 524 cells | Drag | 0.596 | 0.50 | +19 % |
| Half ball, round side first | Standard, 299 086 cells | Drag | 0.307 | 0.42 | −27 % |
| 6 m cube at Silsoe | Standard, 637 871 cells | Mean pressure coefficient on the front | 0.761 | 0.705 | +0.056 |
| | | On the roof | −0.472 | −0.797 | +0.325 |
| | | On the back | −0.247 | −0.374 | +0.127 |
| Wing with a span of 6 chords, 8.28° | Standard, 363 756 cells | Lift | 0.661 | 0.610 | +8.4 % |
| | | Drag | 0.0361 | 0.0319 | +13 % |
| NACA 0012 in 2D, 4.04° | 73 746 cells | Lift | 0.443 | 0.432 | +2.6 % |
| | | Drag | 0.0091 | 0.0082 | +11 % |
| NACA 0012 in 2D, 10.12° | 73 746 cells | Lift | 1.071 | 1.071 | +0.0 % |
| | | Drag | 0.0140 | 0.0120 | +17 % |
| NACA 0012 in 2D, 15.26° | 73 746 cells | Lift | 1.480 | 1.513 | −2.2 % |

**The Ahmed body.** The flow is the right one at both slants: it stays on the slant at 25° and gives lift, and it leaves the slant
at 35°. The drag comes out 11 % too low and 3 % too high, and the lift at 25° is a third too low. The template's ground has no
friction, as a road under a car that drives, and in the wind tunnel it stood still. With a ground that stands still the drag at
25° is 5 % too low and the lift 17 %. With cells half the size, over the template's ground, the drag at 25° is 3 % and the lift
19 % too low. With both, a ground that stands still and cells half the size, they are 3 % and 6 % too low, and at 35° the drag is
within 1 %. The turbulence model matters as much: realizable k-ε has 14 % too much lift at 25°, and keeps the flow on the slant at
35° too, where it should leave. A slant of 12.5° should have the lowest drag. There it is 23 % too high on the Standard mesh and
12 % with cells half the size.

![Ahmed body](results/bodies-in-the-wind/ahmed.png)

**Simple shapes.** Where a sharp edge decides where the flow leaves the body, the drag is 1 to 6 % too high for the disc, the
cubes and the half ball with its flat side first, and 19 % for the cone. A part of it comes from the room round the body. Half a
ball with its round side first is 27 % under the measurement, which is from another kind of flow: below the critical Reynolds
number, where the air along the wall is laminar and lets go early.

![Simple shapes](results/bodies-in-the-wind/simple_bodies.png)

**A building.** The pressure on the front comes out 8 % too high, and the suction is too weak on the roof by 41 % and on the back
by 34 %. Finer cells do not mend it. With RNG k-ε on the same mesh the roof is 35 % off. Do not take the suction on a roof from a
steady run for a design load.

![Silsoe cube](results/bodies-in-the-wind/silsoe.png)

**A long wing.** The lift is 10 % too high at 4.11°, 8 % at 8.28° and 5 % at 12.36°, and the drag 31 %, 13 % and 13 %. At the
small angles the excess comes from the wall: the cells along the sharp tail are too large, and the friction is too high. With
cells of 9.4 mm along the tail the drag at 4.11° is 22 % too high. With cells half the size all over (the level *Final*, 1.0
million cells) the lift is 1 % too high at 4.11° and 4 % at 8.28°, and the drag 1 % too low and 5 % too high.

![Rectangular wing](results/bodies-in-the-wind/wing.png)

**The section NACA 0012.** The lift is within 3 % of the measured up to 15°. Version 0.13.0 let the flow go at 12°, five degrees
too early; the same 240 points now lie closer where the nose is round. The drag is too high, by 11 % at 4.04°, 17 % at 10.12° and
40 % at 15.26°, and a part of that is the model's. Another part is the outer circle, 100 chords away: at 500 chords the drag at
10.12° is 11 % too high.

![NACA 0012](results/bodies-in-the-wind/naca0012.png)

What this says to someone who sets up a case:

* **The room round the body is right by itself now.** Up to version 0.13.0 the template put the sides of the tunnel 2 lengths of
  the body away. That is enough for a car, which fills little of the tunnel, and too close for a blunt body: it gives the cube
  39 % and the disc 11 % too much drag. The template now gives a blunt body more, and they are 6 % and 1 % too high.
* **Wait for the lift as well as the drag.** Over a ground that stands still the lift of the Ahmed body at 35° falls from 0.56 to
  0.02 between iterations 100 and 350, and at 25° it creeps from 0.39 at iteration 150 to 0.29 at 600. A run that ends early has
  the wrong flow.
* **Set the ground as it is.** The template's ground has no friction, much like a road under a car that drives. To compare with a
  wind tunnel whose floor stands still, set the boundary *Tunnel sides −Z* to *Wall*: at 25° it moves the lift by 0.05.
* **Do not trust the lift of a slanted tail from one mesh or one turbulence model.** At 25° k-ω SST gives 0.288 and realizable k-ε
  0.393 on the same mesh, and at 35° only SST has the right flow.
* **Use *Final* to find out which of two shapes has the lower drag.** In the wind tunnel the Ahmed body has a fifth less drag with
  a slant of 12.5° than with one of 25°. On the Standard mesh it has 6 % more, and with cells half the size, as *Final* has them,
  11 % less.
* **Run a wing at *Final*.** The drag at 8.28° is 53 % too high on *Draft*, 13 % on Standard and 5 % with cells half the size, as
  *Final* has them, and at 4.11° 31 % on Standard, and 1 % too low with cells half the size. Smaller cells along the sharp tail
  alone, from a *Refinement zone*, are not enough: they take the Standard mesh from 31 % to 22 %.
* **Take the lift of a wing section from the mesh the program makes, and its drag with care.** The lift is within 3 % up to 15°,
  and the drag 5 % to 40 % too high.

### Runs in time over thin wall layers, crushed layers and folded cells

[`fv/tests/thin_layers.rs`](fv/tests/thin_layers.rs),
[`fv/tests/crushed_layers.rs`](fv/tests/crushed_layers.rs),
[`fv/tests/folded_cell.rs`](fv/tests/folded_cell.rs), and their twins on the graphics card in
`gpu_ops.rs`, `gpu_transient.rs`, `gpu_twophase.rs`, `gpu_simple.rs` and `gpu_eulerian.rs`. Up to 0.13.0
a laminar run in time on the default mesh of a part was lost in its first steps, and one that went on
had false forces for some tens of steps. There were three causes, and a fourth in meshes from other programs:

* **The steep change across a wall layer was carried along the wall.** Second-order upwind convection
  takes a cell's value on with the cell's gradient. Beside a bend in the wall the next cell lies out of
  a thin layer's plane by more than the layer is thick, so the change across the layer came into the
  value that goes along it. A cell that would give a face more than the whole difference to one of its
  neighbours, or less than 0.4 of its own value, now has its gradient limited as Barth and Jespersen
  (1989) do (`grad::overreaching_cells`). On straight layers nothing is limited, however thin they are.
* **What the iterations of a time step hold back was missing from the flow through the faces.** They
  take a part of each new velocity only. Now the flow through a face holds back as much (Majumdar 1988),
  so the answer of a step does not depend on that part. What the flow through a face has over the velocity of
  the cells also lost a tenth in every step, however short, and that is a force. It now goes away in a
  time that the flow and the mesh decide (`Simple::old_share`).
* **Noise fed itself at crushed layers.** A term that was to help the pressure where a crushed cell
  meets an ordinary one also took in the change of the velocity in time. It carries buoyancy only now.
* **A folded cell** has the middle of the next cell behind the face between them. Diffusion and forces
  then had a distance that was nothing or negative. Now all of them take at least cos 88° of the distance
  between the middles (`ops::diffusion_ds`), as the solver of one fluid did.

| Parts on the default automated mesh | Up to 0.13.0 | Now |
|---|---|---|
| Laminar, 10 m/s, steps of 1 ms: a car, a wing, a cube | lost in the first step | at most 26.0, 16.7 and 29.6 m/s in the first two steps, and 18.2, 15.2 and 20.3 m/s after 38, 40 and 13 |
| A ball | at most 25 m/s | at most 15.7 m/s |
| A plate turned by 20° in 1 m/s, laminar and with detached eddies | lost in the first steps | at most 2.5 m/s |
| The same plate under a water surface | lost in step 22 | runs on, C_D 0.70 after 80 steps |
| Drag of the wing at 10 m/s in its own steps of 0.35 µs, k-ω SST | −376 to −41 N in steps 3 to 11 | 83 to −29 N there |
| The same, laminar | lost in the first step | the same swings, under 1 N from step 40 on |

| Small meshes (the tests) | Up to 0.13.0 | Now |
|---|---|---|
| Air at 1 m/s over a ridge with six thin layers, 40 steps of 20 ms | 3e13 m/s after one step | at most 1.9 m/s |
| Water at 0.5 m/s over it | 4.2 m/s after one step, lost in the seventh | at most 1.03 m/s |
| Noise of 3 mm/s in a closed box with layers of 0.1 mm and 10 µm, 60 steps of 0.3 µs, 10 µs or 1 ms: twelve cases | grows until the run is lost in six of them | its energy is never above that of the first step |
| Iterations that a step over crushed layers takes when they hold back 0.1 and 0.5 | 240 to 260, lost | 10 to 12, 26 to 30 |
| Force on a floor with crushed layers against one without them, steady | 1.05 % | 1.13 % |
| Still water round a folded cell | 2.5 m/s | 2e-8 m/s |
| Bubbles rising past one | water at 147 m/s, or lost | at most 0.02 m/s |

The laminar wing has 15.1 N at step 40 (14 µs) and 11.7 N at step 110. The friction of a flat wall with as
much surface that starts at once (Stokes) is 15.0 and 9.0 N. Over most of a wing the air is faster than the
stream, so its friction is the greater.

Steady runs keep their answers: the laminar ball at Re 100 has C_D 1.1599 before and after, the wing at
Re 1000 0.13948 and 0.13953. A run with k-ω SST was not lost before, as its momentum takes a scheme that
stays between the two cells.

The centres of thin cells have one rule since 2026-12-26 (`mesh/src/geom.rs`), and each direction of a
cell goes by itself. Along a side ten times as long as the cell is thick the centre is in the middle of the
cell's faces, and from there to a side five times as long it goes over to the centre of the volume little by
little. This is for the cells of a layer, which have one wide face over another. Before, two thin neighbours could go by one rule each, and a false
step in pressure stood between them. A nozzle that never came to rest does now
(`fv/tests/compressible_case.rs`). The drag moves on automated meshes with wall layers (k-ω SST, 30 m/s, at
rest after the iterations given):

| Part | Cell centres up to 0.13.0 | Now |
|---|---|---|
| A car, 200 iterations | 0.645 | 0.626 |
| A wing, 300 | 0.2517 | 0.2514 |
| A ball of 1 m, 900 (190 911 cells) | 0.151 | 0.144 |

The flow lets go of a ball where the wall layer runs out of speed, so its drag is the one that hangs on the
layer the most: with the centres of the wedges where layers end in the middle of their faces too it was 0.190.
Which of them is nearest to a finer mesh has not been tried.

The cells at the edge of a propeller's blade are strips on a coarse mesh,
18 to 23 mm long, 0.04 to 0.13 mm wide and 0.02 to 0.1 mm thick. A ship's propeller and a wind turbine with
such cells settle at a thrust coefficient of 0.139 (0.141 before) and a power coefficient of 0.394 (0.394).

A flat triangle or tetrahedron, and the wedge where a layer ends, have no wide face over their first one, and keep the centre
of their volume. Up to 0.13.0 the thin ones had it in the middle of their faces. Two flat triangles side by side then lie nearly straight over
each other, and the slope along them takes what goes up and down across them. The test
(`fv/tests/uniform_stream.rs`) sends a stream of 4 m/s with a thousandth of noise in it between slip sides, through cells 5 cm
high. How far the worst cell is from the even stream after 200 iterations, as a share of its speed, or the
iteration in which the run was lost:

| Cells | Length over height | Up to 0.13.0 | Now |
|---|---|---|---|
| Triangles in a mesh 1 m deep | 4, 8, 16 and 32 | lost in 28, 7, 4 and 3 | at most 3e-13 |
| Quads there, uneven by a fifth of their size | 4, 8, 16 and 32 | 6.3, lost in 47, lost in 27, 8e-16 | at most 1e-15 |
| Quads and triangles side by side there | 4, 8, 16 and 32 | 0.4, lost in 8, 5 and 3 | at most 4e-6 |
| Prisms | 4, 8 and 32 | 1.2, 4e-15 and 50 | at most 2e-15 |
| Tetrahedra | 4, 8 and 32 | 8e-4, 0.06 and 0.1 | 1e-12, 2e-9 and 3e-4 |
| Hexahedra, prisms and tetrahedra, uneven by a fifth | 8 | 3.8, 1.5, lost in 68 | at most 2e-9 |
| Polygons and polyhedra | 1 to 32 | at most 9e-10 | at most 5e-9 |

This does not solve all of it. In space, with every corner moved each way by a tenth or a fifth of the cell, cells ten times as long as high or
longer can still spoil an even stream, wherever their centres are: after 300 iterations 12 of 60 such meshes of hexahedra had cells that were
between 1 % and all of the speed off, and prisms 14 to 32 times as long as high did worse. There the slopes take what goes up and down across
uneven cells for a change along them.

Source: S. Majumdar, "Role of underrelaxation in momentum interpolation for calculation of flow with
nonstaggered grids", Numer. Heat Transfer 13, 1988, 125–132.

## Wave 10 physics models: the three-case rule

A model counts as validated here only with one exact or analytic case, one published benchmark with
numbers and one regression or coupling case, each of them run, with its measured error recorded. The
reference data are open published numbers only. State on 2026-12-17 (release builds, 4 cores; every
quick-tier case below was run, and so were the longer runs named in the sections):

| Model | Exact or analytic case | Published benchmark with numbers | Regression or coupling case | Rule |
|---|---|---|---|---|
| Finite-element solid for FSI | `solid-cantilever-elastica`: 0.3 % | `fsi-turek-hron-csm1`, `-csm2`, `-csm3`: static tip within 0.45 % (ux) and 0.25 % (uy) on the finest mesh, the benchmark between the two straight roots; CSM3 frequency −0.4 to +0.1 % | `fsi-solid-panel-vs-beam`: +0.51 % in a coupled flow | **met** |
| Dynamic lumped-mass mooring | `mooring-dynamic-static-catenary`, `-string-frequency`, `mooring-static-catenary` | `mooring-dynamic-oscillated-cable`: 30 measured tensions, mean error 2.6 %, largest 6.8 % | `mooring-dynamic-deepcwind-decay`: dynamic lines within 0.4 % of the quasi-static period | **met** |
| Eulerian population balance, interphase heat, gas expansion | `eulerian-terminal-slip`, `eulerian-heated-particles-relaxation`, Boyle's law in `eulerian-subsea-plume-expansion`; `eulerian-pb-smoluchowski-constant` (bubble number −0.17 %, Sauter diameter +0.6 to +2.0 %, mean volume +11 to +24 % with classes of ratio 2) and `eulerian-pb-breakage-constant` (number −1.55 %, second moment +1.9 %, Sauter diameter +0.43 %) against exact solutions | `eulerian-drift-flux-ishii`: gas hold-up of a 2-D column against Zuber & Findlay with Ishii's (1977) constants, −7.4 % and −9.4 % (+1.1 % with the lateral forces off): a published correlation, not measurements (the measured profiles of Milgram 1983, Lucas et al. 2005, Deen et al. 2001 and Wang et al. 1987 are in figures, no open table was found) | conservation of the gas volume by coalescence and break-up; hold-up of a column against the drag law's own drift-flux balance | **met on a correlation** (partial: no measured benchmark with open numbers) |
| Per-cell viscosity in the turbulence models and the property laws | `fv-power-law-channel`, `fv-bingham-channel` | `turbulent-pipe-heated-viscosity-correction`: wall friction over Dean's of a heated channel against the DNS of water with temperature-dependent viscosity (Modesti & Ceci, arXiv:2611.14276, Table 1): +9.5 % with the per-cell viscosity, +15.6 % without; `props-water-viscosity` (IAPWS R12-08, Table 4) tests the property law only | the same heated channel with and without the local viscosity (wall shear 0.749 against 0.802 of the isothermal) | **met, partial** (DNS table read by automated extraction, developing RANS channel, Petukhov's formula unconfirmed) |
| Free-surface DES, DDES, IDDES, LES, SAS and interface damping | `vof-standing-wave-viscous-decay`, run (**verified**): the exact two-fluid solution is built and checked (Lamb's closed form to 9 digits, the inviscid limit, mirror symmetry); with the option "Full viscous stress at the interface" on, the decay rate is +1.7, −0.2, −0.8 and −0.2 % and the frequency −3.6, −1.2, −0.3 and −0.2 % off the exact on 16, 32, 64 and 128 cells per wavelength; the VOF default (option off) misses the decay rate by −36 to −45 % because its viscous stress leaves out ∇·(μ(∇u)ᵀ) | `vof-dam-break-scale-resolving`, run (**partial**): the surge front of the dam break of Martin & Moyce (1952, Table 2) and the residual column height (Table 6) with SST-DES, SST-DDES, SST-IDDES, LES (WALE, Smagorinsky), SST-SAS and SST-IDDES with interface damping (B = 10 and 10000) on, 16 cells per column width: the front within 3.2 to 3.5 % of the record (2.4 % without a model), the column height within 0.016 to 0.019 of the initial height (0.018 without), the largest eddy viscosity in the water 27 to 61 times the water's, the water volume kept to 1e-14. The front hardly depends on the model (the models move it by 0.9 to 1.2 points), so this shows that a model that is on keeps a measured free-surface flow where it was measured, not that it models free-surface turbulence well; the benchmarks where the turbulence decides (a hydraulic jump, a plunging breaker) have no open table. Single phase: `fv-les-channel-retau395` builds, its quick tier runs and its DNS rows are in `reference.csv`; the full-size run (48 × 64 × 48 on the 4070 Ti, plain central differencing, 25 time units of statistics, 2026-12-18; **partial**) gives a bulk velocity of 17.07 against the DNS's 17.54 (−2.7 %; the bounded scheme LES had before gave +38 %), the mean velocity within 4.1 %, −u′v′ within 3.5 % at y⁺ 15 to 300, and the fluctuations 11 to 28 % off in the buffer layer (u′ high, v′ low), a 32 × 48 × 32 CPU run (15 time units) +1.3 %; for single-phase LES `fv-les-decaying-isotropic` is run against Comte-Bellot & Corrsin (**partial**, with plain central differencing since 2026-12-18: energy below 0.96 1/cm 9.6 % high and 21.3 % low at the stations 98 and 171, decay 98 → 171 16.5 % too fast, the shells next to the cut-off 1.5 to 2.7 times the measured energy; the bounded central scheme LES had before gave 10.5 % and 1.9 %) | the same wave with LES (WALE, Smagorinsky), SST-DDES, SST-IDDES, SST-SAS, interface damping and SA-DDES on: decay rate within 0.14 % and frequency within 0.005 % of the run without a model, ν_t/ν below 2e-3, the damping lowers ν_t at the interface 1e5 times; closed-box smoke tests; periodic LES channel momentum balance within 0.3 %; the dam break above is also a coupling run (every model keeps the water volume and the front within the record's gate) | **met, partial** (the exact case is met with the option on, and the benchmark is a coupling check: the front hardly depends on the model) |

### Finite-element solid for FSI: Turek & Hron CSM and the coupled panel

The solid of the FSI solver: quadratic hexahedra, St. Venant–Kirchhoff, plane strain, generalized-alpha time
integration, a direct solver. Reference: the structure-only tests of Turek & Hron (2006), values of the finest
level of the FeatFlow reference solution (level 5+1 for CSM1 and CSM2, 4+0 with time step 0.005 for CSM3). The
flag is 0.35101 m long, a straight-rooted block; the benchmark's flag is clamped on the cylinder's arc (0.35 m on
the centre line, 0.35101 m on the edges), a 0.29 % difference in length (0.00101 m) that the tip displacement is sensitive to.

**CSM1 and CSM2** (static tip displacement of point A under gravity), error against the benchmark:

| Mesh | CSM1 ux | CSM1 uy | CSM2 ux | CSM2 uy |
|---|---|---|---|---|
| 16 × 2 | −1.55 % | −0.89 % | −1.59 % | −0.92 % |
| 32 × 4 | −0.25 % | −0.15 % | −0.26 % | −0.15 % |
| 64 × 8 | +0.26 % | +0.14 % | +0.27 % | +0.15 % |
| 128 × 16 (full tier) | +0.43 % | +0.24 % | +0.45 % | +0.25 % |
| Benchmark | −7.18767e-3 m | −66.1023e-3 m | −0.469000e-3 m | −16.9739e-3 m |

The error does not converge to zero: it falls by a factor of 6 from 16 × 2 to 32 × 4, changes sign at 64 × 8 and grows
again at 128 × 16 (successive changes of ux fall by a factor of about 3, so the mesh-independent solution of the 0.35101 m
block is about +0.5 % in ux and +0.3 % in uy from the benchmark: an extrapolation, not a measurement). The agreement of
the 32 × 4 and 64 × 8 meshes is partly a cancellation of the too stiff discretisation and the too long root. The benchmark
lies between the blocks of 0.35 m and 0.35101 m on both fine meshes (CSM1 ux −7.068e-3 and −7.206e-3 m at 64 × 8,
−7.080e-3 and −7.218e-3 m at 128 × 16; uy −65.468e-3 and −66.195e-3 m, −65.532e-3 and −66.259e-3 m): 87 % of the way
to the longer one at 64 × 8 and 77.7 to 78.4 % at 128 × 16 in ux and uy of both cases (about 74 % if the 0.35 m block
converges like the longer one: an estimate), the position of a flag about 0.3507 m long. That is the size of the
geometry, so no model error is needed to explain the difference; the arc is not meshed, so the bracket does not exclude
a model error of a few tenths of a per cent. The 128 × 16 runs are `solid_csm_fine.rs` (342 s on two cores, 720 MB).

**CSM3** (the flag released under gravity; mean ± amplitude of the tip and frequency):

| Run | ux(A) [mm] | uy(A) [mm] | Frequency [Hz] |
|---|---|---|---|
| Benchmark (dt 0.005; 1.0978 at dt 0.01, 1.0956 at 0.02) | −14.305 ± 14.305 | −63.607 ± 65.160 | 1.0995 |
| 16 × 2, dt 0.01, block 0.35101 m | −14.430 ± 14.434 | −63.385 ± 65.267 | 1.0979 (−0.15 %) |
| 32 × 4, dt 0.005, block 0.35101 m | −14.615 ± 14.616 | −64.377 ± 65.182 | 1.0949 (−0.42 %) |
| 32 × 4, dt 0.005, block 0.35 m | −14.344 ± 14.344 | −63.728 ± 64.471 | 1.1008 (+0.12 %) |

The benchmark's frequency lies between those of the two blocks. The bracketed number of the CSM3 rows of the
FeatFlow page is that frequency in Hz (the page defines mean, amplitude and frequency; confirmed 2026-12-17).

**Coupled panel** (`fsi-solid-panel-vs-beam`): the same laminar channel flow over a clamped plane-strain slab of the
solid and over the Euler–Bernoulli beam of the same section with E/(1 − ν²): mid-span deflection −1.17293e-3 m and
−1.16697e-3 m, +0.51 % (limit 2 %; Timoshenko's shear term alone is 2.6 %), coupling residuals 2.6e-4 and 2.5e-4.

Status: `fsi-turek-hron-csm1`, `-csm2`, `-csm3` validated; `solid-cantilever-elastica` and `fsi-solid-panel-vs-beam`
verified. Not run: FSI1, FSI2, FSI3 and Wall & Ramm, which need a cylinder-and-flag mesh that is not in the
repository (their smoke tests pass); they stay not validated.

### Mooring lines: dynamic (lumped mass)

The dynamic line: lumped masses on stretching segments, fourth-order Runge–Kutta, Morison drag and added mass,
a seabed with stiffness, damping and Coulomb friction; its statics are the elastic catenary's.

**Exact cases** (code verification, 40 or 20 segments): the settled dynamic line against the elastic catenary, H and
V of the slack line −0.11 % and −0.04 %, of the taut line −0.005 % and −0.004 %, of the fully suspended line
−0.031 % and −0.018 %, shape within 0.14 % of the depth; the taut string's lowest frequency 0.7919 Hz against 0.7906 Hz
(+0.17 %, as the lumped model's dispersion predicts at 20 segments) with an energy drift of 2.6e-10 over 15 periods; the
quasi-static catenary solver within 6.3e-12 of the exact tensions and lengths.

**Benchmark** (`mooring-dynamic-oscillated-cable`): the model chain of the Chalmers experiment of Lindahl (1985), 33 m
long, 0.699 N/m in water, whose upper end moves on a circle of radius 0.075 to 0.2 m with a period of 1.25 to 3.5 s; the
mean of the maximum tension at the upper end, 30 measured values and the static tension, as published open access by
Bergdahl, Palm, Eskilsson & Lindahl, *J. Mar. Sci. Eng.* 4(1), 5 (2016), doi:10.3390/jmse4010005 (tables 3, 7 and 8; the
data are digitised from the 1985 report and carry about 5 % of reading error). Measured / FluidCraft tension in N
(error):

| T (s) \ r (m) | 0.075 | 0.100 | 0.125 | 0.150 | 0.200 |
|---|---|---|---|---|---|
| 1.25 | 42.5 / 41.4 (−2.7 %) | 46.8 / 47.3 (+1.1 %) | 54.1 / 54.0 (−0.2 %) | 60.4 / 59.7 (−1.1 %) | 70.3 / 71.5 (+1.7 %) |
| 1.50 | 41.0 / 39.5 (−3.7 %) | 45.3 / 46.0 (+1.5 %) | 51.5 / 51.5 (0.0 %) | 59.0 / 56.6 (−4.1 %) | 68.0 / 67.4 (−0.9 %) |
| 2.00 | 36.0 / 35.7 (−1.0 %) | 39.5 / 41.5 (+5.1 %) | 47.5 / 47.2 (−0.6 %) | 54.1 / 52.8 (−2.5 %) | 62.3 / 63.1 (+1.3 %) |
| 2.50 | 31.1 / 32.7 (+5.1 %) | 35.4 / 37.8 (+6.8 %) | 42.5 / 43.2 (+1.6 %) | 49.0 / 48.5 (−1.1 %) | 57.3 / 59.1 (+3.1 %) |
| 3.00 | 29.5 / 30.7 (+4.0 %) | 33.1 / 35.1 (+6.1 %) | 39.3 / 40.1 (+1.9 %) | 45.8 / 45.0 (−1.8 %) | 54.0 / 55.2 (+2.2 %) |
| 3.50 | 27.8 / 29.4 (+5.7 %) | 31.5 / 33.3 (+5.6 %) | 37.5 / 37.6 (+0.3 %) | 42.5 / 42.2 (−0.7 %) | 50.1 / 51.9 (+3.6 %) |

Mean |error| 2.6 %, largest 6.8 %, R² 0.987; static tension 22.53 N against 22.68 N (−0.7 %). The answer does not
depend on the plane of the orbit, the internal damping or the segment count (mean errors 2.5 to 3.0 %).

**Regression and coupling**: the platform's mass on three dynamic OC4-DeepCwind lines has a surge period of 87.43 s
against 87.07 s on the quasi-static lines (0.4 %), largest tensions 1192 and 1196 kN.

Status: `mooring-dynamic-oscillated-cable` validated; `mooring-dynamic-static-catenary`, `-string-frequency` and
`mooring-static-catenary` verified. `mooring-dynamic-deepcwind-decay` and `mooring-oc4-deepcwind-free-decay` stay
not validated: no open source with the free-decay periods of the chain-moored platform could be read (the OC6 Phase Ia
document and the CFD comparison of Chandramouli et al. are on springs; the NREL document server refused automated access).

### Eulerian multiphase: population balance, interphase heat, gas expansion

Exact cases: a uniform swarm in a closed column rises at the slip of its drag law, 0.2489599710104 m/s (relative
difference 1.8e-13), with no net volume flux and the mixture's hydrostatic gradient to 1e-6 (`eulerian-terminal-slip`);
heated particles in a liquid relax as the exact exponential of the Ranz–Marshall time constant (0.2796 s), −11.156508007422 K
against −11.156508007421 K after 1.5 time constants (5e-14, `eulerian-heated-particles-relaxation`); the gas volume flux of
a deep column follows Boyle's law to +0.2 % at 10 m and +0.8 % at 18 m, and the gas mass closes to
1e-17 kg (`eulerian-subsea-plume-expansion`). Population balance against exact solutions of its equation (2026-12-17; two
verification kernels were added to the model for this, coalescence at a constant rate and break-up at a constant frequency
into uniform daughters, which need no dissipation rate): Smoluchowski's constant kernel gives the bubble number to −0.17 %,
−0.17 % and −0.11 % at τ = 1, 3 and 10, the gas volume to 2e-15 and the Sauter diameter to +0.6 to +2.0 %, but the
volume-weighted mean volume 11 to 24 % too high with classes of volume ratio 2 (+4.1 % with ratio √2 at τ = 3: the second-moment
overshoot of fixed pivots, Kumar & Ramkrishna 1996); the number error is the first-order explicit time stepping (it halves with
the step and does not depend on the classes). Constant-frequency break-up (Ziff & McGrady 1985, McCoy & Madras 2003) gives the
number −1.55 %, the second moment +1.9 % and the Sauter diameter +0.43 % at γt = 2. No solver bug was found in the population
balance; its limitations are the first-order time stepping and the second-moment overshoot of coarse classes.
Benchmark: `eulerian-drift-flux-ishii`, the gas hold-up of a 2-D column of 6 mm bubbles with the Ishii–Zuber drag law, 0.04061
and 0.08063 at j_g = 0.01 and 0.02 m/s against 0.04386 and 0.08895 from the drift-flux relation of Zuber & Findlay with Ishii's
(1977, ANL-77-47) constants, −7.4 % and −9.4 %; with the lift and wall-lubrication forces off the column is one-dimensional and holds
up 0.04436, +0.23 % of the drag law's own balance and +1.1 % of the correlation, so the shortfall of the full model is the lateral
gas-fraction profile (0.026 near the wall, 0.049 at its peak) and the recirculation that those forces start. The reference is a
correlation, not measurements, and the 12 % tolerance was set after measuring: partial. **Still no measured benchmark with open
numbers**: Milgram (1983), Lucas et al. (2005), Prasser et al. (2007), Deen et al. (2001) and Wang et al. (1987) give their
profiles in figures, and no open table was found (the tables of the NRC air–water pipe report, Ishii et al. 2007, came out of the
PDF too garbled to transcribe); the cases `eulerian-pipe-bubble-size-evolution`, `-bubble-column-deen`, `-bubbly-pipe-flow`,
`-subsea-bubble-plume` and the comparison of `-subsea-plume-expansion` with the measurements stay not validated, with their data
sources named. Regression: coalescence alone keeps the gas volume to round-off while the Sauter mean diameter grows from 3.07 mm
to 6.08 mm in a closed box; a small bubble column holds up 0.0196 of gas against 0.0201 from the drift-flux balance; the
bit-for-bit fingerprint of runs without the new options is unchanged. Status: `eulerian-terminal-slip`,
`eulerian-heated-particles-relaxation`, `eulerian-pb-smoluchowski-constant` and `eulerian-pb-breakage-constant` verified;
`eulerian-drift-flux-ishii` partial.

### Eulerian multiphase: what lies still, and thick liquids

Until 2026-12-25 the force on the phases between two cells and the one inside the cells came from different numbers, so what should
lie still moved. The pressure correctors also left out most of the friction in a thick liquid at the time steps a run chooses by itself.
Both are corrected (notes 3 to 5 of `fv/src/eulerian/mod.rs`, and `fv/src/eulerian/friction.rs`). Processor, 64-bit numbers;
`fv/tests/eulerian_balance.rs`, `eulerian_second.rs` and `eulerian_thick.rs`.

| What should lie still or be even | Before | Now |
|---|---|---|
| Sand of 0.3 mm that has settled in a closed box of water: the highest speed of the water and of the sand | 0.14 and 0.12 m/s, for ever | 2.7 mm/s, packed to 0.619 (limit 0.62) |
| Oil on water after 2 s: the highest speeds | 0.088 and 0.053 m/s, and growing | 1.2e-7 and 1.5e-7 m/s |
| Bubbles in a closed box that gather under its ceiling | "the Eulerian solution diverged" after about 1 s | all gas under the ceiling, its volume kept to 1e-15 |
| The pressure above an inlet of bubbles with steps of 1 ms, against steps of 10 ms | 4.9 Pa off, up and down from cell to cell | 0.4 Pa (0.7 Pa with steps of 0.1 ms) |
| The speed of the water in a column 20 m deep with gas that expands | up and down by up to 20 mm/s from cell to cell | by 0.3 mm/s |
| The gas volume flux there against Boyle's law, at 10 and 18 m | −0.6 % and −3.0 % | +0.2 % and +0.8 % |

A cloud of another phase is let go in a thick liquid, in a box 0.1 m wide and 0.2 m high of 20 × 40 cells, with the steps the run chooses
(up to 0.25 s). The table has the height of the cloud's middle, mm. *Right* is the same solver with steps of 0.5 to 1 ms, which are too
short to leave out friction: a check of the time stepping, not a measurement.

| Cloud | After, s | Right | Before | Now |
|---|---|---|---|---|
| Bubbles of 4 mm in glycerol (1260 kg/m³, 1.4 Pa·s), from 30.0 | 0.25, 0.5, 1 | 41.2, 55.1, 78.6 | 32.7, 39.9, 62.2 | 40.4, 54.4, 77.8 |
| The same, cells graded 20 to 1 and 30 to 1, from 30.1 | 0.25, 0.5, 1 | 41.0, 54.5, 77.0 | not run | 40.4, 54.0, 76.4 |
| Oil of 1.4 Pa·s and 900 kg/m³ in glycerol, from 60.0 | 0.25, 0.5, 1 | 69.7, 81.6, 99.7 | 61.1, 65.1, 82.5 | 67.8, 79.7, 98.0 |
| Sand of 1 mm in glycerol, from 150.0 | 0.25, 0.5, 1 | 131.3, 109.6, 79.0 | 147.8, 135.2, 101.0 | 133.3, 111.0, 80.7 |
| Bubbles in a liquid of 100 Pa·s, from 30.0 | 1, 2, 4 | 30.93, 31.87, 33.76 | 30.34, 31.00, 32.67 | 30.92, 31.86, 33.75 |
| The same, cells graded 100 to 1 and 200 to 1, from 29.13 | 1, 2, 4 | 30.03, 30.92, 32.70 | not run | 30.02, 30.91, 32.71 |
| The same between slippery walls | 1, 2, 4 | 30.74, 32.35, 35.59 | not run | 30.69, 32.30, 35.54 |

What is left of the lag (up to 2 mm) is the volume fractions, which move with the velocities of the step before. Under an outlet such a
liquid was lost in cells much higher than they are wide, for the same reason as [with a free surface](#thick-liquids-with-a-free-surface), and
is calm there now. Water, air and other thin fluids are solved without the extra solve. The device does not have it: it takes shorter steps in thick liquids
(`a_thick_liquid_takes_short_steps_on_the_device`, 2e-14 from the processor after 40 steps of 1.6 ms).

### Mixture model: clouds, dust held up by turbulence, and what bubbles displace

The mixture model has one flow for two fluids, and one of them drifts through the other. Up to 0.13.0 the flow was solved for the mass that
passes the faces, with one density for the flow and another for the particles that came with it, so its speed was wrong wherever the amount of
particles changes. And the slip of the particles answered its own effect on the flow, more strongly the shorter the time step. The flow is now
solved for the volume, since both fluids keep theirs, and a particle takes its own time to get up to speed (`fv/src/mixture/mod.rs`).
Processor, 64-bit numbers; the tests are in `fv/tests/mixture.rs`. The sand has 2650 kg/m³, and the clouds are in a closed box of 1 m.

| | Right | Up to 0.13.0 | Now |
|---|---|---|---|
| A cloud with 0.1 % sand comes into a straight tube of air at 1 m/s: the speed at its edge | 1 m/s | 0.1 to 1.9 m/s | 1 m/s to 1e-6 |
| The same with 20 % sand | 1 m/s | lost | 1 m/s to 1e-6 |
| The same with sand in water | 1 m/s | 2 to 15 % off | 1 m/s to 1e-6 |
| The same with k-ω SST | 1 m/s | | 0.99998 to 1.0027 m/s |
| A round cloud of very fine dust, 22.6 times as heavy as air, let go: how fast it falls after 0.04 s, 32 and 64 cells | 0.359 m/s (potential flow) | up, down, and air at 58 to 842 m/s | 0.343 and 0.349 m/s |
| 433 times as heavy | 0.391 m/s | lost in the first steps | 0.387 and 0.389 m/s |
| 3.2 times | 0.204 m/s | 0.178 and 0.186 m/s | 0.183 and 0.189 m/s |
| Fine dust that turbulence holds up in a room, 0.1 % in the mean: the share at the floor and at the top | 2.93e-3 and 1.78e-4 | 1.46e-3 and 5.85e-4 | 2.85e-3 and 1.91e-4 |
| Sand in water, 10 % in the mean | 0.185 and 0.0354 | 0.171 and 0.0413 | 0.185 and 0.0360 |
| Air blown into a closed tank at its floor: the water that leaves through the cell in the corner, of all that is displaced | none | all of it for ten steps, at 0.19 m/s | none (it leaves at the surface) |

The largest speed of the fluid 0.1 s after a cloud is let go, m/s, with time steps of 20, 10, 2 and 1 ms on 32 × 32 cells:

| Cloud | Up to 0.13.0 | Now |
|---|---|---|
| 20 % bubbles in water | 0.133, 0.135, 20.2, 44.5 | 0.131, 0.132, 0.128, 0.128 |
| 1 % sand in air | 1.97, 2.97, 90, 72, and up to 60 % of the sand gone | 1.03, 1.08, 1.02, 1.01, all of it there |
| 20 % sand in air | lost in the first steps | 1.52, 1.63, 1.38, 1.34 |
| 20 % sand in water | 0.229, 0.228, 0.219, 0.219 | 0.239, 0.241, 0.233, 0.233 |

### Local viscosity in the turbulence models and the property laws

Exact cases: plane channel of a power-law fluid, velocity within 0.92 % (n = 0.5) and 0.47 % (n = 1.5) of the mean speed and
the pressure gradient +0.33 % and +0.24 %; Bingham plastic, velocity within 0.31 % of the plug speed, pressure gradient
−0.68 % (3.973 against 4 Pa/m), plug width exact (`fv-power-law-channel`, `fv-bingham-channel`, verified). Published
numbers: the eleven check values of Table 4 of IAPWS R12-08 for the viscosity of water are reproduced to 1e-6 µPa s
(`props-water-viscosity`, verified: the table verifies an implementation, not the physics). Coupling: in a turbulent channel of
water heated at the walls the wall shear stress over density is 2.251e-3 m²/s² against 3.007e-3 isothermal (0.749) with the
per-cell viscosity in the turbulence model, 2.412e-3 (0.802) when the turbulence model is given the reference viscosity; the
cell viscosity runs from 7.3e-7 to 1.0e-6 m²/s and the wall faces reach 3.5e-7 m²/s. **Benchmark (2026-12-17)**: the heated channel is compared with the open direct numerical simulations of Modesti & Ceci
(arXiv:2611.14276, Table 1) of a plane channel of water with a temperature-dependent viscosity: with the per-cell viscosity the wall
friction over Dean's constant-property value is 0.756 (stations beyond x = 0.5 m: bulk at 298.4 K, μ_b/μ_w 2.50, Re_b 22 500)
against 0.690 of the nearest DNS case (μ ratio 2.65, Re_b 14 000), +9.5 %; with the reference viscosity in the turbulence 0.798,
+15.6 %; the isothermal channel is within 2.1 % of Dean's. (Until 2026-12-24, when the thermal law of the wall took the water at
its film temperature, the bulk was 1.5 K colder, the ratio 2.59 and these numbers +8.7 and +16.8 %. They were +7.9 %, +14.7 % and
3.0 % until SST took the cell mean of its ω sources next to walls on 2026-12-19, which raised the friction by about 1 %.) `turbulent-pipe-heated-viscosity-correction` is therefore **partial**:
the DNS table was read by an automated text extraction (cross-checked, not re-read from the PDF), the run is a developing channel
at a higher Reynolds number than the DNS case, and the 10 % tolerance was set after measuring. Petukhov's friction correction (the
case's original reference) could not be confirmed from an open source (the DNS paper says only that it over-predicts the DNS
friction by 8 to 16 % for wall heating), and `fv-heated-pipe-variable-properties` stays not validated. An open numeric
candidate for a laminar power-law benchmark, not built (it would be a 3-D cavity of about 81³ cells): the primary vortex centre of
the lid-driven cavity at Re = 100 and n = 0.5, 1 and 1.5, table 3 of arXiv:2407.19100, which lists it against Jin et al. (2017)
(seen in a summary of the paper on 2026-12-17, the table itself not read).

### Free-surface DES, DDES, IDDES, LES, SAS and interface damping

The quick runs of the nine cases (`vof-interface-damping-stratified`, `vof-des-hydraulic-jump`,
`vof-des-surface-piercing-cylinder`, `vof-les-plunging-breaker`, `fv-ddes-backstep`, `fv-sas-square-cylinder`,
`fv-les-channel-retau395`, `fv-les-decaying-isotropic`, `fv-les-cylinder-re3900`) pass (0.3 to 1.0 s once built, 2 to 4 minutes for the decaying turbulence) and check the
switches, the damping and the restart on small closed boxes. Of the benchmarks only one is built (the others need periodic
spans or the full geometries and hours of a workstation): `fv-les-decaying-isotropic`, whose quick tier is a run of 2 to 4 minutes compared
with the Comte-Bellot & Corrsin spectra (below, **partial**); the other eight are compared with no measurement and stay not
validated. A tenth case, `vof-dam-break-scale-resolving`, runs the models on a measured free-surface flow (the dam break of Martin & Moyce, below, **partial**), and an eleventh, `fv-des-channel-retau395`, runs the detached-eddy models in the wall-resolved channel against the DNS (below, **partial**). The published reattachment length of the Driver & Seegmiller step (6.26 ± 0.10 H) and the Strouhal
number of the Lyn et al. square cylinder are in the cases' `reference.csv`.

`fv-les-channel-retau395` builds from the case contract (periodic pairs in x and z, a pressure-drop drive of u_τ²/δ, WALE, time
statistics averaged over x, z and the two halves in the test) and its quick tier runs (16 × 24 × 16 cells, 105 steps, 12 s: the
mean-flow momentum balance d⟨u⟩/dt = drive − mean wall shear holds to 0.3 %). Its DNS rows (Moser, Kim & Mansour 1999, the Re_τ = 395 files, read from the
torroja.dmt.upm.es mirror) are in `reference.csv`. The runs made so far are cloud runs on the CPU (`gpu_les_bench --cpu-run`, WALE, the profile printed against those rows). The bounded central scheme LES had before gave a bulk velocity of 24.0 u_τ at 48 × 64 × 48 on the CPU and 24.2 on the 4070 Ti (DNS 17.54, +38 %) and 29.65 at 24 × 32 × 24 (+69 %, wall shear 0.975, the near-wall cycle broken: u′ +115 % and v′ −80 % at y⁺ ≈ 30). Plain central differencing, which LES takes since 2026-12-18, gave 19.25 at 24 × 32 × 24 (+9.8 %; 18.96 or +8.1 % since 2026-12-25, when the coupling of pressure and velocity took less from the smallest eddies, and 0.13.0 beside it 19.32) and 17.78 at 32 × 48 × 32 (+1.3 %; Δx⁺ ≈ 78, Δz⁺ ≈ 39, statistics from t = 15 to 30). Against the DNS rows at 32 × 48 × 32: U⁺ −1 to +6 % at y⁺ 5 to 300, −u′v′ −7 to +3 %, u′ +23 to +36 % at y⁺ 5 to 50, v′ −45 % at y⁺ 5 to −12 % at y⁺ 300, w′ +25 % at y⁺ 5 to −18 % at y⁺ 300; the worst of the 40 comparisons is v′ at y⁺ 5 (−44.8 %). The mean flow is right to a few percent and the fluctuations are not, and the bulk velocity is not settled to the last percent (it fell by 0.06 between t = 22 and 30); the full-size run decides, and it has been made (2026-12-18, 48 × 64 × 48, t = 50, the 4070 Ti in 64-bit numbers, 15 656 steps in 5 539 s with another run sharing the card; statistics from t = 25, 783 samples): bulk velocity 17.069 against the DNS's 17.545 (−2.7 %; 17.07 to 17.09 over the last 8.5 time units, mean wall shear 1.02 to 1.05); against the DNS rows at y⁺ 5, 10, 15, 30, 50, 100, 200, 300 the mean velocity is +1.8, +0.9, +0.2, −0.6, 0.0, −0.5, −2.7, −4.1 %, −u′v′ +15.7, +7.5, +3.5, −1.0, −1.3, −0.4, +1.8, +1.8 %, u′ +17.2, +19.8, +19.4, +16.0, +11.2, −0.4, −8.2, −8.4 %, v′ −28.0, −21.8, −18.1, −15.0, −14.1, −13.9, −10.9, −13.4 % and w′ +9.6, +6.2, +0.3, −8.9, −13.0, −14.6, −9.7, −16.1 %. The mean flow and the shear stress are right to a few percent and the fluctuations are not (the worst of the 40 comparisons is v′ at y⁺ 5, −28.0 %): **partial**, with the bounds of the case's ignored CPU test set from this run (bulk 5 %, U⁺ 6 %, −u′v′ 6 % from y⁺ 15, u′ 25 %, v′ 35 %, w′ 22 %; the CPU run of that test, about 15 hours, has not been made). The same grid with the bounded scheme and a strong start was stopped at t = 36.7 with a bulk velocity of 23.06 (+31 %) and still rising. The solver's automatic LES time
step takes the case's initial speed as its reference (a channel started at 1 m/s runs at a Courant number above 2 along the flow):
the tests set their own step. The decaying isotropic turbulence case and an exact free-surface case (standing-wave decay with the
scale-resolving model on) are built and run, in the next two sections. The rule for these models is **met, partial**: the wall-resolved LES channel
is partial (the full-size run, above), the wall-resolved DES channel is partial (below), the free-surface baseline misses the exact decay, and the dam break is a check of the coupling more than of the turbulence.

The momentum convection of LES and DES is checked against an exact solution that does not depend on the speed of the mean flow: a two-dimensional
Taylor–Green vortex of 8 cells per wavelength that decays by viscosity, at rest and carried along at ten times its own speed
(`fv/tests/les_translating_vortex.rs` and `fv/tests/des_translating_vortex.rs`, release builds, about a minute each). LES with plain central differencing
keeps 0.975 and 0.981 of the exact energy (the bounded central scheme it had before 2026-12-18 keeps 0.816 and 0.204). The hybrid scheme of SST-DDES, in a box whose
model viscosity is ten times the fluid's (the blend σ is 0.25 on average there), keeps 0.798 and 0.462 against 0.850 and 0.855 for plain central differencing
with the same model (0.729 and 0.075 with the bounded central part it had before 2026-12-18); SST-DES and SST-IDDES at ten times the speed 0.462
(central 0.855). Spalart–Allmaras DES takes the same blend through the same operator and was not measured (the blend is mostly upwind in that box).

What even plain central differencing loses is the coupling of pressure and velocity, and up to 0.13.0 it lost more the longer the time step was. What the flow
through a face has over the interpolated velocity takes energy from eddies of a few cells while it lasts, and it lasted ten steps, however long they were. Since
2026-12-25 it lasts for a twentieth of the time the flow takes through a cell (`Simple::old_share`). The share of the exact energy that the vortex keeps, and WALE's
resolved energy over the measured at station 98 in the box of the next section (Courant numbers in brackets):

| Time step | Vortex at rest | Carried along at its own speed | Box of the next section |
|---|---|---|---|
| Short | 0.972, now 0.975 (0.01) | 0.973, now 0.981 (0.03) | 1.350, now 1.379 (0.10) |
| Longer | 0.923, now 0.966 (0.05) | 0.930, now 0.970 (0.10) | 1.319, now 1.371 (0.21) |
| As an LES takes it | 0.875, now 0.948 (0.12) | 0.888, now 0.943 (0.25) | 1.289, now 1.358 (0.41) |

So the box holds more energy than it did, though it held too much already: that is what the run goes to with shorter steps, and the rest is the subgrid model's part.

### LES of decaying isotropic turbulence: Comte-Bellot & Corrsin (`fv-les-decaying-isotropic`, partial)

Grid turbulence of mesh M = 5.08 cm at 10 m/s, three-dimensional spectra at U0 t/M = 42, 98, 171 (Comte-Bellot & Corrsin 1971, Table 3; the numbers are read from the open
file of the University of Utah Turbulence Generator, agree with a second file of it digit for digit and integrate to 3/2 u'² of the measured r.m.s. within +3.4, +0.7, −1.1 %; the
paper's own table was not readable here). The LES (periodic box of 11 M, air, 32³ cells, WALE C_w 0.325 and Smagorinsky C_s 0.17, plain central convection, BDF2 at M/U0, about 0.4 s a step)
starts at station 42 from a random solenoidal field with the measured shell spectrum (spectral synthesis, fixed seed, the solver's own projection: divergence 2 → 4e-12 1/s, energy −0.6 %),
runs the time t = x/U0 to the later stations and is compared below the box's cut-off (1.74 1/cm). Resolved energy over the measured energy below the same wavenumber, stations 98 / 171
(WALE | Smagorinsky): shells 1–3 (k < 0.39 1/cm) 0.950 / 0.680 | 0.973 / 0.760; shells 1–8 (k < 0.96 1/cm) 1.130 / 0.807 | 1.125 / 0.898; all 15 resolved shells 1.358 / 1.160 | 1.241 / 1.071;
decay 98 → 171 14.6 % | 13.7 % too fast; single shells 2–8 within 51 / 37 % | 37 / 26 %, shells 9–15 up to 134 / 190 % | 69 / 80 % high. The result does not depend on the seed or the time step (about 1 %).
**Changed on 2026-12-25:** the coupling of pressure and velocity takes less from the smallest eddies (the table above), so all shells hold 5 to 8 % more energy than in 0.13.0, and their bound went from 35 to 42 %.
**Changed on 2026-12-18:** LES took plain central differencing (it had the bounded central scheme, which gave energy 0.898 / 0.915 over all shells, 1.050 / 0.969 for the shells 1–3, 1.078 / 1.105 for 1–8, decay +1.9 %), and the
bounds of the quick run were moved out with it (shells 1–3 from 10 to 40 %, 1–8 from 15 to 30 %, all shells from 20 to 35 %, the decay from 6 to 25 %; the single-shell bound stays at 55 %); the reason is that the bounded scheme drains eddies
by the speed of the mean flow (it fails the exact translating-vortex test, and a channel at Re_τ 395 ran 69 % too fast with it), and this box has no mean flow, so there its dissipation had been standing in for a subgrid model that is
too weak on 32³ cells; the scheme alone gives 1.717 / 1.729 and the shells 1–3 at 0.920 / 0.520. All eight variants of the run are in the case's README. **Partial**: the energy-containing
shells and the decay are within 32 %, the spectrum near the cut-off piles up and single shells do not match. **The 64³ run was made** (WALE, plain central differencing, 258 steps of M/(2 U0), Courant number 0.45, again on 2026-12-25, 22 minutes on one core):
the pile-up in the range the 32³ box resolves is gone (the shells 9–15 hold 0.96 to 1.19 times the measured energy at station 98, against 1.7 to 2.3), the shells 1–3 are 1.2 % high at station 98 and 17.8 % low at 171, the shells 1–8 8.0 % and 29.6 % low, all resolved
shells (below 3.54 1/cm) 9.7 % high and 18.1 % low (5.4 and 19.2 % before that day's change); the shells next to its cut-off still hold 1.2 to 2.1 times the measured energy, the shells 6–15 are 23 to 50 % low at station 171, and the decay 98 → 171 is 25.3 % too fast (0.382 against 0.512): the grid helps the spectrum and not the decay, whose cause is not found. With Smagorinsky (C_s 0.17) the 64³ run gives the shells 1–3 4.9 % high and 12.0 % low, the shells 1–8 right and 13.8 % low, all resolved shells 4.9 % high and 11.7 % low, every single shell within 21 % (station 98) and 26 % (station 171), and the decay 98 → 171 15.8 % too fast (0.431 against 0.512): the same grid and scheme with the larger eddy viscosity (mean ν_t/ν 3.0 and 1.9 against WALE's 2.1 and 1.3) shows no pile-up, so the one of the WALE run is its weak eddy viscosity at the cut-off of this grid, not the scheme alone.

### Viscous decay of a standing wave with scale-resolving models on (`vof-standing-wave-viscous-decay`, verified)

A wave of one tank width (1 m, a k = 0.1) on a liquid of ν = 0.01 m²/s under air in a closed free-slip tank, 32 cells per wavelength. The exact decay rate and frequency are the least damped root of the
two-fluid viscous dispersion relation (Lamb 1932 art. 349; Chandrasekhar 1961 sec. 92; Prosperetti 1976, 1981), solved in the test: 0.66037 1/s and 7.7195 rad/s (Lamb's free surface 0.66119 and 7.7290).
How far the decay rate and the frequency are off the exact ones:

| Cells per wavelength | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| Full viscous stress at the interface off (the default) | −35.9 % / −2.5 % | −43.3 % / 0.0 % | −44.9 % / +0.9 % | −44.1 % / +1.0 % |
| **On** (`full_viscous_stress.set`) | **+1.7 % / −3.6 %** | **−0.2 % / −1.2 %** | **−0.8 % / −0.3 %** | **−0.2 % / −0.2 %** |
| On, 0.14.0 | +30.5 % / +5.1 % | −2.1 % / +0.4 % | −10.4 % / +0.6 % | −10.0 % / +0.4 % |

**Off**, the momentum equation takes the viscous stress as ∇·(μ∇u) without ∇·(μ(∇u)ᵀ), which halves the normal stress that damps a potential flow at the surface, and finer cells do not help. **On**, the faces between cells
of different viscosity carry that part too (`docs/models/free-surface-viscous-stress.md`). Up to 0.14.0 it settled 10 % too low on fine cells, and nobody knew why. Two errors were in it: a cell on the surface took the slip between liquid and gas for a shear and lost a
part of the surface's stress by it, and the solver damped the wave by itself, by 13 to 18 % of the exact decay on every grid ("The face between water and air" below). Converged coupling of velocity and pressure and half the time step move the numbers by at most 0.7 %.
Dam breaks of water and of a 1 Pa s liquid stay stable with the option on (water: the same front to 0.00 %; the viscous liquid: the front within 2 % of the run without it, and the gas beside it at 1.88 m/s against the liquid's 1.32).
With LES (WALE, Smagorinsky), SST-DDES, SST-IDDES, SST-SAS, SST-DDES with interface damping (B = 10) and SA-DDES switched on, the decay rate is within 0.14 % and the frequency within
0.005 % of the run without a model, 0.17 and 0.008 % on 64 cells (the flow is laminar, a Reynolds number of a few; ν_t/ν at most 1.7e-3 in a cell, 1e-3 mean), the water volume is conserved to 1e-14, and the damping lowers ν_t in the interface cells from 1.1e-3 to 1e-8 of ν.
That is a coupling check (the models do no harm to laminar flow, to a thousandth of ν). Quick tier about a minute; the 64-cell runs are defined (`full_64`, about 15 minutes; `full_viscous_stress_64`, about 5 minutes).

### Dam break with the scale-resolving models on (`vof-dam-break-scale-resolving`, partial)

The collapsing water column of the laminar case (VAL-05c, a = 2¼ in., n² = 2, 6a long tank, 16 cells per a, 96 × 40 cells one cell thick) with each scale-resolving model on, compared as the laminar case is: the computed
time shifted so the front passes Z = 1.44 at T = 1.19, the largest relative error of Z over the record from T = 1.19 to 3.4 (Martin & Moyce 1952, Table 2), and the residual column height at the wall against Table 6
(aligned at H = 0.67, records with H ≥ 0.2). Release build, 2026-12-31 (`fv/tests/vof_dam_break_scale.rs`; quick tier 50 s, the whole table 2 minutes):

| Run | Largest front error | Time shift | Column height, largest deviation | Largest ν_t / ν in the water |
|---|---|---|---|---|
| no model | 2.36 % | 0.297 | 0.018 | 0 |
| SST-DES | 3.31 % | 0.294 | 0.018 | 43.9 |
| SST-DDES | 3.31 % | 0.294 | 0.018 | 51.6 |
| SST-IDDES | 3.29 % | 0.294 | 0.018 | 41.2 |
| LES, WALE | 3.30 % | 0.296 | 0.017 | 33.5 |
| LES, Smagorinsky | 3.52 % | 0.295 | 0.019 | 61.0 |
| SST-SAS | 3.42 % | 0.296 | 0.018 | 39.2 |
| SST-IDDES, interface damping B = 10 | 3.23 % | 0.295 | 0.017 | 26.7 |
| SST-IDDES, interface damping B = 10000 | 3.23 % | 0.295 | 0.016 | 26.7 |

The water volume changes by about 1e-14 in every run, and the gates are the laminar case's (front within 5 %, here 5.5 %; height within 0.08; shift below 0.5) plus that no model moves the front error by more than 1.5 points and that the
model is on (ν_t above 2 ν somewhere in the water, below 1e-2 m²/s). Every model keeps the front where the record has it. **Partial, because the benchmark is not sensitive to the model:** the eddy viscosities act over about a minute (a²/ν_t) against a flow of
0.18 s, so the front moves by 0.9 to 1.2 points between the laminar run and any model, and a model with an eddy viscosity wrong by a factor of two would pass. The mesh is one cell thick, so an LES has no third direction to resolve. It is a check
of the coupling with the interface, the wall treatment and the time stepping against a measurement; the cases where the turbulence decides (`vof-des-hydraulic-jump`, `vof-les-plunging-breaker`: Murzyn & Chanson 2009, Ting & Kirby 1995) have their measurements in figures and no open table.
One grid only (the laminar case's 8, 16, 32 family and its long tank were not run with the models), and Spalart–Allmaras DES is not in the run.

### Detached-eddy models in the wall-resolved channel (`fv-des-channel-retau395`, partial)

The channel of `fv-les-channel-retau395` (Re_τ 395, 48 × 64 × 48 cells, Δx⁺ 52 and Δz⁺ 26, the first cell at y⁺ 0.8, driven by a constant pressure gradient) with each k-ω SST detached-eddy model in place of the subgrid model, against the DNS of Moser, Kim & Mansour (1999)
(bulk velocity 17.545). Three runs of 50 time units (15 649 steps, dt 0.00319) on the RTX 4070 Ti through Mesa's Dozen layer in WSL2, 64-bit numbers, 2026-12-18/19, one realisation each, the statistics from t = 25 to 50 (783 samples). The RANS model starts
from a turbulence of its own (intensity 0.05, viscosity ratio 10). A run on the card takes 60 to 72 minutes; a CPU run would take about 23 hours (so none was made), and the card reproduced its own IDDES run to every digit.

| Model | Bulk velocity at t = 50 | Mean wall shear (1 when settled) | U⁺ against the DNS, y⁺ 5 to 300 | Resolved fluctuations | LES region at the end |
|---|---|---|---|---|---|
| SST-DDES | 17.863 (+1.8 %) | 1.001 | −1.8 to +4.1 % | none (v′, w′ and −u′v′ print as 0.0000 at every station) | nowhere: 0 % of the volume, the shielding function 0 in every layer |
| SST-IDDES | 19.325 (+10.1 %, still falling) | 1.041 | +2.5 to +16.2 % | yes: −u′v′ within 3.3 % from y⁺ 100 and u′ within 1.4 % from y⁺ 200, v′ and w′ 11 to 80 % short | from y⁺ 25, 91.4 % of the volume |
| SST-DES | 22.025 (+25.5 %, not steady) | 1.190 | +7.0 to +51.6 % | yes, but only after t = 30; v′ and w′ 58 to 94 % short to y⁺ 100, u′ up to +264 % in the core | from y⁺ 35, 91.4 % of the volume |

**Partial: each model does what its design says, and none gives the DNS.** SST-DDES stays a RANS model in the whole attached channel: its shielding function is 0 where the model's own viscosity is large, so the disturbance of the start dies and the flow settles to the steady
solution of the SST model (the mean velocity 4 % high at most). It checks the RANS branch, not the LES branch, which a DDES does not enter from this start nor from one with a viscosity ratio of 0.1 and a larger disturbance (the same solution, bulk velocity +1.7 %). SST-IDDES goes into LES mode (a RANS wall layer to y⁺ 23, handing over to LES between y⁺ 25 and 60) and keeps resolved eddies,
with a log-layer mismatch: the mean velocity is 2 to 3 u_τ too high from y⁺ 50 on, the shift built up between y⁺ 15 and 50 where the model hands its stress over to the resolved eddies (the resolved, modelled and viscous stresses add up to the stress the momentum balance asks within 3.5 %, so
the total stress is right and what is off is how it is divided between the model and the resolved eddies), and the run was still falling at t = 50. The original SST-DES, which has no shielding, turns to LES from y⁺ 35 and has no resolved eddies until t ≈ 31 (the modelled-stress depletion that DDES and IDDES were made against): its eddy viscosity is 3.7 to 5.5 times the
molecular where a RANS log layer has 16 to 43, so the mean velocity gradient steepens and the bulk velocity climbs to 26.5; the eddies that then grow overshoot the wall shear (1.4 to 1.5 at t = 37 and 45), and at t = 50 the bulk velocity (22.0) is still falling by 0.2 per time unit, so the statistics are those of a transition, not of a settled flow. **The central part of the hybrid scheme matters most here:** the same SST-DES run with the bounded central part of before 2026-12-18 keeps no resolved fluctuation at all (v′, w′ and −u′v′ print as 0.0000 at every station; the bulk velocity rises to 28.0, +59.8 %, and is still rising; the mean velocity is up to +75.8 % high), where the plain central part lets the eddies grow after t = 30 (the two runs agree to 0.01 in bulk velocity until t = 26); the SST-IDDES differs little between the two (bulk velocity +10.1 % with the plain central part, +11.7 % with the bounded one, the resolved v′ and −u′v′ 2.6 to 9 points closer to the DNS's at every station with the plain one).

Not done: a start from a developed turbulent field (the DDES ended in the same RANS solution from the case's quiet start and from one with a viscosity ratio of 0.1), a second grid, a CPU run, and the attribution of the IDDES's mismatch (grid, cell size, blending, or the upwind half of the hybrid scheme, 0.45 in the layer where it switches).
The profile printout holds the resolved statistics only; the end-of-run layer table (`gpu_les_bench --des ... --profile`) gives the model's share. In 32-bit numbers a wall-resolved DES is off the CPU's (`docs/models/les-des.md`), so the runs are in 64-bit. Details, the three profiles against the DNS rows and the layer tables: `validation/fv-des-channel-retau395/README.md`.

### Scale-resolving turbulence on the GPU (finite-volume solver, `gpu` feature)

A model is done with validation *and* GPU support, or a written reason to stay on the CPU. The GPU rows
of the scale-resolving models are agreement with the CPU solver, not with a measurement (the models'
own validation is above and stays **not met**). Run on 2026-12-17 on a software Vulkan device
(lavapipe, 64-bit shaders), the same start and the same linear tolerances on both solvers, compared after every
step (`fv/tests/gpu_les.rs`, `fv/tests/gpu_des.rs`; 32-bit numbers in brackets):

| Case (steps) | Largest relative difference from the CPU |
|---|---|
| Periodic laminar channel 8 × 10 × 8, translation pairs in x and z, pressure-gradient drive (4) | u 7e-15, p 1e-12, flux 1e-14 (32-bit: u 6e-7, p 1e-4) |
| LES channel 16 × 24 × 16 (the quick tier of `fv-les-channel-retau395`), WALE (5) | u 1.1e-13, p 5.6e-12, flux 5.8e-14, ν_t 1.7e-12 (32-bit: u 4e-6, p 7e-4, ν_t 1.2e-4) |
| the same, Smagorinsky with van Driest damping (5) | u 5.8e-13, p 5.8e-12, flux 2.4e-13, ν_t 1.8e-12 (32-bit: u 4.4e-6, ν_t 1.4e-5) |
| Time statistics from the device (mean and second moments of u, p; 6 steps) | means 1e-8, second moments 1e-6 (the CPU's own accumulation of the device's fields) |
| 200 steps of the 8 × 12 × 8 channel (WALE), mean of the last 100: bulk velocity, mean wall shear | 19.3269 against 19.3268; 0.3392 against 0.3392 (a small mesh whose flow stays near the CPU's; LES is chaotic on finer ones and is compared by its statistics, a few per cent allowed) |
| SST-DES, SST-DDES, SST-IDDES, channel 10 × 6 × 4 (5): u, p, flux, k, ω, ν_t, upwind weight, shielding function | 1e-13 or better in all (32-bit: 9e-5 for p, 2e-5 for the weight); the LES region (84, 56 and 86 of 240 cells) the same in every cell |
| Closed sloshing box 8 × 4 × 8 with free surface, SST-IDDES, DDES, DES (6) | u 8.9e-10, p_rgh 1.1e-9, α 4.2e-11, flux 1.2e-9, k 1.9e-11, ν_t 1.8e-9 (the same as plain SST in that box, 8.9e-10: the solver's own linear-solve level); 32-bit: u 1.3e-3 |
| Finer box 12 × 6 × 12, SST-IDDES (8): the switch to LES mode | u 1.2e-10, ν_t 6.6e-10, the LES region the same in every cell |
| The low-dissipation convection is in force on the device | the CPU run without it differs from the device by 1.5e-3 in u, the run with it by 2e-11 |
| CPU to device to CPU round trips of the DES state (single-phase and free-surface) | 1e-13 and 1e-11 |

What stays on the CPU, each refused by name in plain words by `gpu_blockers` and tested (`what_stays_on_the_cpu_is_refused_by_name`
in both files): the dynamic Smagorinsky model (its test filter averages over the neighbours of every cell), DES on
Spalart–Allmaras, SST-SAS, a drive that holds the bulk velocity or the flow rate (it adjusts the gradient from the flux every
iteration), rotational pairs and non-conformal interfaces, and under a free surface LES, the damping of the turbulence at the
interface and periodic faces.

The speed on a real graphics card, measured on 2026-12-18 (one RTX 4070 Ti through Direct3D 12 and Mesa's Dozen layer in WSL2, against
the 32 threads of the same PC; `gpu_les_bench` and `gpu_twophase_bench --des`, one process at a time; milliseconds a step, the speed-up
in brackets):

| Case | CPU | Card, 64-bit numbers | Card, mixed precision and 32-bit numbers |
|---|---|---|---|
| SST-DDES channel 48 × 64 × 48 (147 456 cells), the card's mean of 3 steps, the CPU's of 2 (5 329 ms the first, about 5 275 the second) | 5 302 | 322 (16 times; 22 submissions, 21 read-backs and 10 268 dispatches a step; the pressure solves are 90 of the 107 ms of an outer iteration; set-up 1.4 s, first step 1.3 s) | not run |
| LES (WALE) channel, the same mesh, 15 656 steps of the full run (PR #48) | not run | 0.35 s a step with a second run sharing the card most of the time, about 0.25 s alone: 5 539 s | not run |
| Free-surface tank `tank3d` with SST, 97 336 cells (46³), mean of 5 steps | 1 955 | 108 (18) | 92 (21) and 91 (21) |
| the same with SST-IDDES | 1 950 | 98 (20) | 87 (22) and 92 (21) |
| Free-surface tank with SST, 1 000 000 cells (100³) | 4 085 | 442 (9.2) | 355 (11.5) and 345 (11.8) |
| the same with SST-IDDES | 3 945 | 428 (9.2) | 358 (11.0) and 308 (12.8) |

A detached-eddy simulation costs no more than SST in the same free-surface step (the hybrid scheme adds nothing that shows; the pressure
solve is 80 to 90 % of a step either way, 2 500 dispatches a step at 97 336 cells and 6 500 at 1 000 000). The tank stays in RANS
mode almost everywhere, so those rows are the cost of a step, not a test of the eddies. The fields after the steps differ from the CPU's by
1.3e-4 at 97 336 cells and 9.4e-6 at 1 000 000 in 64-bit numbers (the linear solvers' default tolerances, the level the SST step has
without a DES; 32-bit numbers 1.3e-4 and 2.0e-4 to 2.3e-4), and the SST-DDES channel by u 8.4e-4, p 1.5e-4, ν_t 4.9e-4 after two steps
from one start (on the software device the same box with LES and DES: u 1.1e-3 and 1.5e-3). **Not measured:** a long LES or DES run
on the device against the statistics of the CPU's own run of the same channel (the device's runs are compared with the DNS in
`fv-les-channel-retau395` and `fv-des-channel-retau395`), and the speed on other cards or a native Windows or Linux Vulkan driver.

### Non-Newtonian viscosity on the GPU (finite-volume solver, `gpu` feature)

A model is done with validation *and* GPU support, or a written reason to stay on the CPU. The shear-rate-dependent viscosity
(all seven laws of `docs/models/non-newtonian.md`: power law, Carreau, Carreau–Yasuda, Cross, Herschel–Bulkley, Bingham and Casson
with the Papanastasiou regularisation, the bounds and the relaxation in the logarithm) is on the device for laminar flow and with
k-ω SST (three wall treatments), SST-DES, -DDES, -IDDES, WALE and Smagorinsky; the turbulence models take the viscosity of each cell and
wall face on the device as they do on the CPU. Run on 2026-12-17 on a software Vulkan device (lavapipe, 64-bit shaders; 32-bit numbers in
brackets), the same start and the same linear tolerances on both solvers, compared after every iteration or step
(`fv/tests/gpu_non_newtonian.rs`):

| Case | Result |
|---|---|
| Ten law settings, three relaxations, 60 shear rates from 0 to 1e8 1/s (`the_laws_on_the_device_match_the_hosts`) | worst relative difference from the host's law 3.6e-15 (1.9e-6) |
| `fv-power-law-channel` on the device, n = 0.5 and 1.5, 8 × 16 cells: 6 iterations against the CPU's | u 2e-13, p 9e-13, flux 2e-13, ν 2e-12, face ν 1.7e-11 (32-bit: all under 5e-4) |
| the same, run to convergence on the device (440 and 52 iterations) | velocity within **0.92 %** and **0.47 %** of the mean speed, pressure gradient **+0.33 %** and **+0.24 %**: the CPU's numbers (limits of the CPU test 1.5 % and 2 %) |
| `fv-bingham-channel` on the device, 16 × 32 cells: 6 iterations against the CPU's | u 1.6e-12, p 4.3e-11, ν 1e-11 (32-bit: under 1.2e-3) |
| the same, run to convergence on the device (1500 iterations) | velocity within **0.31 %** of the plug speed (limit 1 %), pressure gradient 3.973 against 4 Pa/m (**−0.68 %**), plug width 0.5000 against 0.5000 |
| Lid-driven cavity, power law n = 0.5 and 1.5, 16 × 16 cells, large (∇u)ᵀ·∇ν (8 iterations); converged on the device | u 3e-13, force 4e-14, face ν 6e-13; primary vortex u_min −0.099 and −0.247 |
| Each of the seven laws in the cavity (5 iterations) | u 4e-14, p 8e-13, face ν 9e-12 (32-bit: under 2e-3) |
| k-ω SST channel (`local_viscosity.rs`: power law n = 0.6, 40 × 20 cells), All y+, Low y+, wall functions (8 iterations) | u 5e-11, p 1.4e-11, flux 2.8e-11, k 1e-11, ω 6e-12, ν_t 5e-12; the face viscosity 2.6e-8 (the nearly uniform core, where the shear rate is a millionth of the wall's, takes the round-off of u ×1e3 into ν) (32-bit, 3 iterations: u 9e-5, p 2.6e-4, k 5.6e-5) |
| the same channel, 300 iterations: mean wall shear over ρ | 2.93116e-3 on the device and on the CPU (1.7e-11 apart); the CPU with the turbulence at the reference viscosity 7.448e-4 (−74.6 %) |
| SST-DES, -DDES, -IDDES in the 10 × 6 × 4 box with a Carreau fluid (viscosity 9e-5 to 2.5e-4 m²/s; LES region in 142, 18 and 60 of 240 cells) (5 steps) | u 2e-14, p 3e-13, k 1e-14, ω 8e-15, ν_t 1.1e-13 (32-bit DDES: u 8e-7, p 5e-5, ν_t 3e-5); the CPU's model at the reference viscosity: k 77 to 81 % away |
| WALE and Smagorinsky in the periodic channel 8 × 10 × 8 with a Carreau fluid (4 steps) | u 8e-14, p 5e-12, flux 3e-14, ν_t 1.1e-12 (32-bit WALE: u 5e-7, p 1.2e-4, ν_t 4e-5); the CPU's Smagorinsky at the reference viscosity: ν_t 44 % away |
| CPU, device, CPU round trip of the viscosity state in a SST run (3 + 3 + 3 iterations against 9) | u 2.6e-12, p 1.2e-12, ν 3e-11, k 5e-13 |

These rows are agreement with the CPU solver and with the exact solutions the CPU's cases use, not a new measurement of the physics
(the channels' own status stays **Verified**, the cavity and expansion cases stay as they were).
What stays on the CPU, refused by name in plain words by `gpu_blockers` and tested (`what_stays_on_the_cpu_is_refused_by_name`):
a viscosity or other property that follows the temperature (it needs the energy equation, which is not on the device) and the
diagnostic switch that holds the turbulence model at the reference viscosity (the device gives the model the fluid's own viscosity,
which is what the CPU does by default). **Not measured:** the speed on a real graphics card.

### Eulerian multiphase on the GPU (finite-volume solver, `gpu` feature)

A model is done with validation *and* GPU support, or a written reason to stay on the CPU. The first nine slices of the Eulerian two-fluid
solver on the device (`GpuTwoFluid`: laminar flow, one bubble or particle diameter at constant densities, the five drag laws with the
packing limit, virtual mass; walls, symmetry sides, inlets, pressure outlets and degassing surfaces, the pinned pressure of a domain
without an outlet, and the ledger of what crosses the boundaries; the lift force, the wall lubrication and the control of the time step;
the k-ω SST turbulence of the liquid with Sato's bubble-induced viscosity, the turbulent dispersion of Burns and of Lopez de Bertodano and
the eddy viscosity in the dispersed phase; 32-bit numbers, the mixed-precision pressure solve, the fallbacks of the pressure solve and the
cost of a step; the size classes of a population balance and the Sauter diameter in the forces; their break-up and coalescence; the heat between
the phases; the gas that expands with the pressure) are checked against the CPU solver, not against a measurement (the model's own validation is in the Eulerian rows above and is unchanged). The rows are from before the
solver's forces were balanced on 2026-12-25 (the section "what lies still" above). The device has the same change, and its 163 tests pass
on the software device. Three limits are wider, none for a fault of the kernels: the liquid's velocity in the deep column (4e-3 in 64-bit numbers and 5e-2 in
32-bit ones: the velocity that swung from cell to cell is gone, and the largest one left to compare with is 0.5 mm/s where it was 20 mm/s), the gas's velocity where there
is next to no gas (1e-7), and the dispatches of a step (at most 864 and 1016).
The first two slices were run on 2026-12-17, the third to the ninth on 2026-12-18, on a software Vulkan device (lavapipe, 64-bit
shaders, and 32-bit ones in the runs of the fifth to ninth slices that name them), the same start and, in the runs, the CPU's own time steps (`max_dt`
of the CPU run, capped), compared at the steps named
(`fv/tests/gpu_eulerian.rs` for the closed box, `fv/tests/gpu_eulerian_open.rs` for the open boundaries, `fv/tests/gpu_eulerian_forces.rs`
for the lateral forces and the time-step control, `fv/tests/gpu_eulerian_turb.rs` for the turbulence, on both sides with the linear solves
of k and ω taken to the tightest tolerance, since the production stopping rule ends the two at different iterates,
`fv/tests/gpu_eulerian_f32.rs` for the precisions, the pressure solver's robustness and the cost of a step (the 32-bit runs against the CPU's
64-bit run) and `fv/tests/gpu_eulerian_pop.rs` for the size classes of a population balance, `fv/tests/gpu_eulerian_popsrc.rs` for their break-up and
coalescence, `fv/tests/gpu_eulerian_heat.rs` for the heat between the phases and `fv/tests/gpu_eulerian_gas.rs` for the gas that expands; the agreement is relative to the
largest entry of each array, the velocities to the largest component, the mixture's and the phases' mean fluxes to the largest phase flux,
the ledger's entries to the largest of what crossed):

| Case | Largest relative difference from the CPU |
|---|---|
| The five drag laws (Tomiyama in its three contaminations), bubbles and particles, with and without a packing limit, 2 sizes, 22 volume fractions from -0.1 to 1.2 (through the packing ramp and the switch of Gidaspow's law) and 13 slip speeds from 0 to 100 m/s: 16016 values | 1.8e-15 |
| Transport of the volume fraction from the CPU's state of settling sand after 5 steps, for 1, 3, 10 and 30 times the Courant step (1, 3, 8 and 24 sub-steps) | the same number of sub-steps; fractions and the step's mean fluxes identical to the last bit |
| The assembly of one corrector (drag, virtual mass, viscosity, the operators of both phases with their boundary shares, H, the elimination, the predicted fluxes, the pressure matrix with its source and pin) against a reference formed in the test from the CPU's formulas: sand, a bubble swarm, bubbles between no-slip walls, a distorted 3-D box under a tilted gravity | 8.4e-16, 1.3e-16, 2.5e-16 and 1.1e-15 of the largest entry |
| One pressure correction from a common state (sand; swarm) | fluxes 1.7e-12 and 6.2e-14, pressure 2.8e-14 and 1.4e-14, velocities 4.6e-13 and 4.8e-14, drag force 7.8e-16 |
| Uniform swarm of 3 mm bubbles, 2 x 60 cells, 40 steps (the mirror of `a_uniform_swarm_rises_at_the_slip_of_its_drag_law`) | at most 9.2e-13 at steps 1, 5 and 40; the middle cell's slip 0.248959971044 m/s against the drag law's 0.248959971016 m/s (1.1e-10; the CPU test's bound is 1e-6) |
| Settling sand, 0.3 mm, 6 x 20 cells, 100 steps (the mirror of `settling_sand_keeps_each_phase_to_round_off`) | 4.7e-12 at step 1, 2.0e-12 at 5, 1.1e-10 at 100; each phase's volume constant to 3.2e-15 (bound 1e-12), nothing clipped, volume fraction in [0, 0.62] at every step, the CPU's and the device's bottom cell 0.356836479317 and 0.356836479317 |
| Bubbles that stick to the walls on all four sides, 6 x 20 cells, 30 steps | 9.5e-13 |
| Sand in a distorted 3-D box of 160 hexahedra under a tilted gravity (all components of both velocities move), 20 steps | 6.5e-12 |
| Sand in a column of 2000 cells (the pressure matrix has several multigrid levels), 10 steps | 8.2e-12; the preconditioned conjugate gradients take 30 to 36 iterations against 87 to 96 on the CPU |
| Device to host to CPU: 4 device steps, 3 more on both sides; then a CPU state loaded back to the device and one more step | 3.9e-13 and 2.0e-13 |
| *Open boundaries.* The bubble column of `a_bubble_column_holds_up_what_the_slip_says`: 8 x 32 cells, a sparger in the floor, a degassing top, 60 steps | fields 3.2e-12 at step 1, 4.7e-12 at 5, 5.6e-10 at 60 (the largest is the continuous phase's flux against its own largest entry); hold-up 0.01764812 on both sides, 7.8e-16 apart; the six entries of the ledger 1.2e-14 of what crossed, the level flux 1.2e-14; each phase's volume against the ledger 2.5e-21 and 6.5e-19 m3 (at most 3e-15 of the phase's volume; the CPU test's bound is 1e-12 of what came in), alpha in [0, 1]; the same sub-steps at every step |
| The same column with 5 % gas in the water to start with (the dispersed phase leaves through the surface from step 1, the sparger's comes in), 60 steps | 7.4e-13 at step 1, 5.2e-12 at 5, 3.9e-10 at 60; ledger 1.5e-14, volumes 3.4e-20 and 7.0e-19 m3 |
| The same column open through a pressure outlet at the top (the laminar form of `a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`), 60 steps | 6.8e-11 at step 1, 5.2e-11 at 5, 5.2e-10 at 60; hold-up 0.01997224 on both sides, 1.8e-14 apart; ledger 6.1e-11 (the water enters and leaves: 3.9e-8 and 3.1e-8 m3 of 2.5e-4), volumes 1.5e-20 and 9.2e-19 m3 |
| Closed but for a degassing top (the CPU checkpoint test's column), 60 steps | 6.4e-13 at step 1, 2.3e-12 at 60; ledger 1.1e-15 |
| Settling sand under a pressure outlet that the water enters as well as leaves, 6 x 20 cells, 40 steps | 5.9e-12 at step 1, 7.0e-11 at 40; ledger 6.2e-11 |
| A distorted 3-D box of 160 hexahedra under a tilted gravity with a sparger, a degassing side and an outlet at the top, and the same closed at the top (the level flux over a side whose faces are not parallel), 20 steps each | with the outlet 1.3e-12, 1.0e-12 and 2.2e-12 at steps 1, 5 and 20, ledger 2.6e-13; closed at the top 3.0e-12, 5.7e-12 and 1.9e-12, ledger 8.3e-15; each phase's volume against the ledger within 1.1e-18 m3 |
| A column of 2000 cells (several multigrid levels) with a sparger and a degassing top, and with an outlet, 10 steps | 1.5e-10 (outlet), 2.8e-12 (degassing); ledger 2.0e-11 and 9.5e-16; the multigrid-preconditioned solve takes 26 to 36 iterations against 75 to 94 on the CPU and does not fall back |
| The transport from a state whose boundary fluxes go both ways (an inlet that lets the gas out again, two outlets that take water in, a degassing face that lets the liquid in as well as out), 4, 10, 33 and 108 sub-steps, two rounds each | the same sub-steps; the fractions and the mean fluxes of every face (the boundary faces' too) identical to the last bit; the six entries of the ledger 2e-16 to 1.3e-14 of what crossed |
| One pressure correction from a common state for each kind of boundary (sparger and degassing top; sparger and outlet; the outlet fed both ways; sand under an outlet; all kinds at once; a degassing surface that is all gas, whose level flux is shared by area; one with a billionth of water, below the floor of the continuous fraction) | fluxes at most 6.7e-11 (the continuous phase's, against its own largest entry; the others 4.2e-13 or better), pressure 4.9e-14 to 1.5e-12, velocities 1.2e-12 or better; the level flux of the degassing faces 2.7e-16 or better and the five sums it comes from (the dispersed phase's outflow, the inflow, the level weight, the area, the expansion) 2e-16, against the CPU's formulas formed in the test; with the device's solve tightened to 1e-15 the difference stays at 3.5e-11 in the fluxes of the outlet column: the CPU's own solver tolerance |
| Device to host to CPU with open boundaries (degassing top, outlet, all kinds at once): 6 device steps, 4 more on both sides, then the CPU state loaded back and one more step | fields 9.2e-11 or better after the 4 steps (the continuous phase's flux with the outlet; the others 3.2e-13 or better), ledger and level flux 8.4e-12 or better; after the loaded step 6.8e-11 or better and the ledger 8.7e-16 |
| The CPU test's own run on the device alone: 8 x 32 cells to t = 4.02 s (202 steps) | hold-up 0.02012 against the drift-flux balance's 0.02008 (the CPU test's bound is 15 %); each phase against the ledger 4.7e-20 and 7.0e-19 m3 (3e-15 of what came in; bound 1e-12) |
| *Lateral forces and the time step.* The lift coefficient of the three models (none; constants of both signs; Tomiyama's for bubbles from 0.2 to 20 mm, three viscosities and three surface tensions) at 17 slip speeds from 0 to 100 m/s: 2941 values, every branch of Tomiyama's model in play | 1.7e-15 relative |
| The assembly of one corrector from a swirling flow against a reference formed in the test from the CPU's formulas: Tomiyama's lift with 3 mm bubbles stuck to the walls, with 6 mm bubbles (the lift reversed) that slip, a constant coefficient, a box without a no-slip wall (the lubrication has nothing to act on), a distorted 3-D box of 160 cells under a tilted gravity with a constant coefficient and with Tomiyama's; the forces change HbyA by 1.7e-2 to 9.7e-2 of its largest entry, so the comparison sees them | 1.6e-16, 3.9e-15, 3.2e-16, 3.3e-16, 8.6e-16 and 4.3e-16 of the largest entry |
| The same for each of the twelve combinations of virtual mass (0, 0.5), lift model (none, constant, Tomiyama's) and wall lubrication (none, Antal's), which the one kernel serves with the same bound arrays | 3.3e-16 or better |
| One pressure correction from those states | fluxes 6.6e-14 (2-D) and 2.0e-13 (3-D), pressure 7.8e-13 and 3.0e-12, velocities 6.3e-14 and 1.2e-13 |
| The bubble column of the drift-flux test (`eulerian_drift_flux.rs`: 8 x 32 cells, a sparger in the whole floor, a degassing top, bubbles of 6 mm, Ishii-Zuber drag, Tomiyama's lift and Antal's lubrication on), both gas flows (0.01 and 0.02 m/s), 100 steps | fields 1.1e-12 at step 1, 3.6e-12 at 5 and 2.7e-12 at 100; hold-up 7.9e-15 and 6.7e-15 apart, its 5 x 8 profile 4.5e-13 and 5.2e-13; ledger 1.3e-14; all nine fields of the output list 2.7e-12; the pressure force on the walls 3e-15 N; `max_dt` after each step 3.7e-13; the same steps without the two forces end 36 % (the profile) and 100 % (the liquid's velocity) away |
| The same column with the lift force and the lubrication off (one-dimensional), 60 steps | 1.1e-12 at step 1, 4.4e-12 at 5, 1.8e-10 at 60 (the continuous phase's flux); hold-up 3.6e-15 apart; the eighths of the width differ by 5e-4 in their hold-up |
| A distorted 3-D box of 160 hexahedra under a tilted gravity with bubbles of 3 mm that stick to the walls, from a swirl, with a constant lift coefficient (0.4) and with Tomiyama's, 20 steps each (the lateral force has all three components: 63, 13 and 24 % of its size) | 1.1e-12 at step 1, 1.6e-12 at 5, 4.3e-12 at 20; all nine fields 2.7e-13; the pressure force on the walls 1.8e-15 N and the moment 9.2e-17 N m; without the lift and the lubrication the dispersed phase's velocity ends 7.6e-2 and 6.6e-2 of its largest value away |
| The CPU test's own run (`a_bubble_column_holds_up_what_zuber_and_findlay_with_ishiis_constants_say`: to t = 6 s) on the device alone, with the device's own `max_dt` for the time step: 411 steps at 0.01 m/s, 467 at 0.02 m/s | hold-up 0.04079 and 0.08137 against Zuber and Findlay's relation with Ishii's constants 0.04386 and 0.08895 (-7.0 % and -8.5 %; the CPU test's bound is 12 %) and the drag law's own balance 0.04426 and 0.09075 (-7.8 % and -10.3 %; bound 15 %); the CPU's own run to the same time: hold-up 8.2e-15 and 1.2e-13 apart, profile 4.7e-13 and 3.4e-11, state 9.5e-12 and 1.5e-10; the time steps of the two controls 6.8e-13 and 1.6e-12 apart; each phase against the ledger 7e-19 m3 |
| `max_dt` and `courant` on a state at rest with an inlet (the speed hint decides), a developed column (the fluxes decide; and with the hint set far below and far above), and a state with fluxes a few hundred times the real ones on the 512 empty faces (counting them gives a Courant number 390 times larger) | equal to the last bit; the cost: after a step no submission and no read-back (a step still costs 8 submissions and 8 read-backs; 7 and 7 since the fifth slice, below), on a loaded state one of each, once |
| *Turbulence.* The diffusivity of the turbulent dispersion, Burns' (turbulent Prandtl number 0.9 and 0.5) and Lopez de Bertodano's (coefficient 0.1 and 0.37), over a table of 192 cells (volume fractions from 0 to 1 with the liquid's fraction on both sides of its floor of 0.2, eddy viscosities from 0 to 0.5 m2/s, k from 0 to 4 m2/s2, slips from 0 to 20 m/s) | the kernel equals the CPU's formula to the last bit in every entry; the cells and the faces (times the face's geometry factor) of the state loaded onto the device against `TwoFluid::dispersion_diffusivity`: 0 for Burns', 2.3e-16 and 3.7e-16 for Lopez de Bertodano's |
| The transport with the dispersion from the table's state (both models; 2e-6, 3e-5 and 4e-4 s, 1 to 149 sub-steps; two rounds, the second with the guess of the count made) | the same number of sub-steps in all twelve runs; the fractions identical to the last bit; the mean fluxes 4e-21 of the largest; nothing clipped |
| The assembly of one corrector from a developed turbulent column (12 CPU steps; Burns' dispersion and Sato's viscosity, and with the lift force and the lubrication with a laminar dispersed phase): the cells' viscosities (the eddy viscosity and Sato's added), the boundary faces' (the wall treatment's on the no-slip walls, which differs from the cell's), the operators of both phases, the elimination, H | identical to the last bit |
| One pressure correction from there, then one update of k and ω (solves of the turbulence to 1e-18 on both sides) | fluxes 7.5e-12 (the continuous phase's, against its own largest entry; the dispersed phase's 2.6e-13, the mixture's 1.4e-13), pressure 6.0e-12, velocities 2.0e-13; eddy viscosity 4.5e-13 (1.4e-12 in the worst entry), k 2.0e-14, ω 1.4e-13, the wall state's viscosity 8.1e-14; the pressure solve takes 19 iterations on the device against 34 |
| The turbulent bubble column of `a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`: 8 x 32 cells, k-ω SST, Burns' dispersion, Sato's viscosity, a sparger, walls, a pressure outlet, 40 steps | volume fraction 4.1e-16, 4.6e-14, 3.0e-13 and 6.3e-13 and eddy viscosity 9.7e-14, 1.3e-13, 5.4e-12 and 4.3e-12 at steps 1, 5, 20 and 40; at step 40 k 1.2e-12, ω 7.8e-13, velocities 1.7e-12, pressure 5.7e-13, the continuous phase's flux 2.7e-11, Sato's viscosity 6.6e-13; hold-up 0.01215576 on both sides, 1.1e-15 apart; ledger 3.3e-13; each phase's volume against the ledger 4e-22 and 7.6e-19 m3; the same sub-steps in every step; the largest eddy viscosity 1.0e-5 m2/s |
| The same column with Lopez de Bertodano's dispersion (coefficient 1) and the eddy viscosity in the dispersed phase, 30 steps; with Burns' dispersion (Prandtl number 0.7) and a laminar dispersed phase, 20 steps; with the lift force and Antal's lubrication, 30 steps | volume fraction 4.6e-13, 3.0e-13 and 5.4e-13; eddy viscosity 4.7e-12, 5.4e-12 and 8.7e-12; hold-up 1.3e-15, 4.4e-16 and 2.2e-16 apart; ledger 8.2e-14, 2.6e-13 and 6.7e-14; the same sub-steps |
| A distorted 3-D box (4 x 5 x 8 cells whose faces are not normal to the lines between the cells) under a tilted gravity, k-ω SST, a sparger, an outlet at the top, a symmetry side and walls, 12 steps | volume fraction 3.2e-13, velocities 1.3e-12, eddy viscosity 1.9e-12, k 3.5e-13, ω 3.6e-13 |
| The 40-step column run on to 120 steps (2.25 s), and a laminar column with Sato's viscosity (15 steps; the dispersion and the dispersed phase's eddy viscosity set but with nothing to act on) | at step 120 volume fraction 7.5e-13, velocities 1.0e-11, eddy viscosity 1.5e-11, hold-up 1.0e-15 apart, ledger 1.2e-13; the laminar column 2.4e-13 in the volume fraction, Sato's viscosity moving the CPU's own result by 2.4e-3 |
| The 40-step column with the production stopping rule of the turbulence's solves on both sides (the residual down to a tenth of its initial value, reached at different iterates by the two solvers) | volume fraction 4.1e-16, 2.6e-9, 1.0e-8 and 8.6e-8 at steps 1, 5, 20 and 40; velocities 9.2e-7, eddy viscosity 2.4e-5 and k 1.9e-5 at step 40; the same sub-steps in every step |
| Device to host to CPU with turbulence: 8 device steps, 4 more on both sides, then the host's state loaded back and one more step | fields 5.1e-12 or better after the 4 steps (the continuous phase's flux; the eddy viscosity 9.9e-13), after the loaded step 4.9e-12 or better, the wall state's viscosity 5.7e-14 |
| What the models are worth to the comparison: the CPU's own volume fraction after 30 steps of the column without each model | without Burns' dispersion 8.4e-4 different, without Sato's viscosity 5.3e-3, without the eddy viscosity in the dispersed phase 7.7e-5, without Lopez de Bertodano's dispersion (coefficient 1) 9.2e-5: thousands of times the tolerance of the comparisons (1e-8), so a device without one of them would fail |
| The cost of a turbulent step (8 x 32 cells) | 9 submissions and 9 read-backs against 8 and 8 for the laminar column (8 and 8 against 7 and 7 since the fifth slice, below): the two linear solves of k and ω run side by side in one submission (one iteration each), the statistics of the end of the step ride on their read-back; the widest kernel binds 13 arrays, the limit |
| *Precision and the pressure solver (fifth slice).* The default stopping rules of the pressure solves (no device needed) | the CPU's in 64-bit numbers (absolute 1e-12, at most 2000 iterations) and an absolute 1e-7, at most 1000 iterations, in 32-bit ones; a rule that cannot stop a solve and a first choice with no iteration are refused by name |
| 32-bit numbers against the CPU's 64-bit run: the uniform swarm of 3 mm bubbles (2 x 60 cells, 40 steps) and the settling sand (6 x 20 cells, 100 steps) | swarm: fields 5.2e-6, hold-up 3.0e-8, each phase's volume against what the start and the boundaries say 6.5e-8 of the domain's, the middle cell's slip 0.24895995 m/s against the drag law's 0.24895997 (7e-8; the CPU's is 0.24895997), the net flux through it 4e-9 m/s; sand: fields 2.1e-4, hold-up 1.5e-8, volumes 1.8e-8, each phase's volume constant to 5.6e-8 (3.2e-15 in 64-bit numbers), nothing clipped; the same sub-steps as the CPU in every step |
| The bubble columns of the open-boundary rows in 32-bit numbers (8 x 32 cells, 60 steps): degassing top, with 5 % gas in the water to start with, with a pressure outlet | fields 3.6e-4, 1.8e-4 and 7.7e-4 (the outlet column's plume is unstable and a difference of the last bits grows about tenfold in 20 steps: 5.9e-6 at step 20; at step 60 the largest is the continuous phase's flux against its own largest entry, the volume fraction is 3.3e-6, the velocities 4.7e-5 and the pressure 6.6e-6 away); ledger 1.3e-8, 2.1e-8 and 1.0e-7; hold-up 6.6e-9, 2.5e-8 and 7.1e-8; volumes 5.5e-8, 2.2e-9 and 1.0e-8; the same sub-steps |
| Lift and wall lubrication (6 mm bubbles, 100 steps) and the unstable plume of the same column without them (0.02 m/s through the floor, 100 steps), 32-bit | fields 2.5e-6 and 5.1e-4 (the plume's pointwise fields; its statistics are as close as the others': ledger 4.4e-8 and 5.0e-8, hold-up 7.7e-9 and 4.2e-8, volumes 2.4e-8 and 2.8e-10) |
| The turbulent column (k-ω SST, Burns' dispersion, Sato's viscosity, a sparger, an outlet, 40 steps) in 32-bit numbers, with the turbulence's solves at an absolute 1e-7; the same with the lift force and the lubrication; with the solves at what the 32-bit device comes with (a tenth of the initial residual, floor 1e-7, at most 200 iterations); and with the solves at the 64-bit comparisons' absolute 1e-18 (the CPU's at the tightest in all four) | fields (with the eddy viscosity, k and ω) 3.8e-5, 6.2e-6, 3.3e-5 and 3.0e-5; ledger 1.5e-7, 1.6e-7, 1.3e-7 and 1.1e-7; hold-up 1.4e-8, 3.6e-8, 8.6e-8 and 8.6e-8; volumes 1.8e-8, 5.8e-8, 1.8e-8 and 1.8e-8; the same sub-steps. The turbulence's solves keep an absolute floor of 1e-7 in 32-bit numbers, which changes nothing in these runs (the relative part decides: the CPU's own rule, an absolute 1e-14, gives the same fields to the last bit); the 1e-18 rule is reached in 32-bit numbers too, at more iterations, and agrees no closer after 40 steps |
| A packed bed in 32-bit numbers (10 x 40 cells on 0.025 x 0.1 m, the sand of the upper 60 % settles into a bed past a volume fraction of 0.6 against a packing limit of 0.64; 150 steps; the pressure matrix's coefficients vary most here), four stopping rules of the pressure solve | absolute 1e-7 (the default): 3882 pressure iterations, fields 1.1e-4 at step 60 and 7.9e-4 at step 150, every solve meets the rule, one structure build; absolute 1e-9: 5613 iterations, 1.1e-4 and 3.0e-4; absolute 1e-12: 8159 iterations, 1.7e-4 and 2.0e-3 (the residual a 32-bit conjugate-gradient solve reports is its recurrence's and keeps falling, so tighter rules are reachable and buy nothing reliable); relative 1e-3: 3024 iterations, 1.2e-2 and 9.2e-2, which is why no relative rule is the default |
| A column of 2000 cells (20 x 100 on 0.1 x 0.5 m, sand in the upper half; the hierarchy has several levels) in 32-bit numbers, 10 steps | fields 1.8e-4, hold-up 2.9e-8, volumes 1.6e-8; every solve meets the absolute 1e-7 (539 iterations in 31 solves, the worst residual 9.9e-8), none falls back |
| *The mixed-precision pressure solve.* The 64-bit multigrid solve against the mixed one (the multigrid cycle in 32-bit numbers as the preconditioner of a 64-bit conjugate-gradient solve) at a tolerance of 1e-13, 6 steps of the degassing column (256 cells) and of the packed bed (400 cells) | the pressure 1.3e-13 and 6.3e-14 of its largest entry (bound 1e-8), the volume fraction 5.6e-15 and 3.4e-14; 19 solves each, the mixed ones in the mixed hierarchy and the others in the 64-bit one; in a 32-bit workspace the mixed method is the plain multigrid one, the same pressure to the last bit |
| Runs with the mixed solve against the CPU, 20 steps: the degassing column, the column with an outlet, the packed bed | fields 6.2e-12, 1.4e-11 and 4.2e-11 (bound 1e-9); ledger 2.6e-15 and 1.4e-13; hold-up 2.0e-15, 1.3e-15 and 8.9e-16; volumes 2.8e-15, 2.8e-15 and 4.6e-15 of the domain's (bound 1e-12); every solve with the mixed multigrid, none flagged |
| *Rebuilds of the multigrid structure.* The packed bed over 150 steps (64-bit and 32-bit numbers) and the four bubble columns (degassing top, outlet, lift and lubrication, k-ω SST; 40 steps each; both precisions) | one build, in the first step, in every run (the 121 solves of the columns take 1933, 1922, 2022 and 1938 iterations in 64-bit numbers and 812, 795, 908 and 808 in 32-bit ones); the inner faces' coefficient of the packed bed's pressure equation goes from 9.6e-6 to 2.0e-5, a factor of 2.1, not the 1e3 to 1e6 the design feared (the drag couples the phases, so the mixture's mobility follows the density of the mixture) |
| The strength threshold alternating between 0.25 and 0.1 from step to step, the packed bed, 12 steps | one build in every step (the first corrector's; the other two reuse it), fields 2.0e-11 of the CPU's |
| Cells twice as tall as wide (12 x 24 on 0.08 x 0.32 m, threshold 0.25), cells as tall as wide (10 x 40) and the tall ones with the threshold at 0.15: a swarm for 3 steps, then gas loaded in three layered patterns (0.4 in the top quarter, rows of 0.5 beside 0.001, bands four cells thick of 0.5 beside none), 3 steps each | builds per step [2, 1, 2, 1, 1, 1, 1, 0, 0, 1, 1, 1] for the tall cells (the coupling across a long face is 0.25, the threshold itself, so the smallest change moves connections; never more than one per pressure solve), [1, 0, 0, ...] for the square ones and for the tall ones at 0.15; fields 1.6e-10, 3.5e-10 and 3.0e-10 of the CPU's |
| *The ladder of pressure solvers.* The packed bed, 10 steps, 31 solves: the multigrid solve given one iteration (64-bit and 32-bit); Jacobi-preconditioned CG given ten iterations; every method given 30 iterations; the multigrid set-up refused (the host's copy of the topology is another mesh's) | one iteration: all 31 solves fall back to Jacobi CG, fields 1.0e-11 (32-bit 4.6e-4), none flagged; CG given ten: all 31 go on with BiCGStab, 2.9e-10; 30 iterations at most: all 31 flagged unconverged after going down all rungs, the worst residual 7.1e-3, the step completes with finite fields; refused set-up: refused once in the first step, the reason names the topology, the other 27 solves start with CG, fields 9.5e-12 |
| *The cost of a step for the host.* The 8 x 32 column with an outlet, 8 steps after 3 of warming up, from `gpu::stats()` | laminar 7.00 submissions and 7.00 read-backs per step in both precisions (803 dispatches in 64-bit numbers, 525 in 32-bit ones; 724 and 440 until 2026-12-25), k-ω SST 8.00 and 8.00 (956 and 677; 864 and 582), one submission and one read-back fewer than the fourth slice's 8 and 8 and 9 and 9: each corrector's solve is sized by the iterations that corrector needed in the step before, so its first block of iterations is enough; the first step costs 15 and 14 submissions laminar (64-bit and 32-bit numbers) and 16 and 15 with k-ω SST; the turbulence's submission is not merged with the pressure's (its solves need the last correction, which runs again after every block of the pressure solve), saving at most one |
| `phase_times()` of a profiled step (lavapipe, laminar column in 64-bit numbers; the proportions say little about a real card) | transport 4 %, assembly 14 %, pressure solve 75 % and correction 7 % of about 80 ms; with k-ω SST the turbulence is about 14 ms (15 %); the phases add up to the step within 0.5 %; a profiled run equals the unprofiled one to the last bit |
| *The size classes of a population balance (sixth slice).* The transport stage from one stirred state (8 x 16 cells, two inlets whose bubbles are other sizes than the phase's, an outlet, a degassing face, fluxes of both signs on every face, cells with a volume fraction of 1e-14, with none and with none of the classes in it, and full cells that clip), 64-bit numbers: 10 classes at 0.01, 0.03, 0.1 and 0.3 s (4 to 108 sub-steps), and 2, 8, 9, 17 and 64 classes (one to eight chunks of eight) at 3 and 30 s (up to 98 sub-steps), two transports in a row each | the same number of sub-steps in every run; the volume fraction, every class's fraction and the Sauter mean diameter identical to the last bit; the classes' sum 1.1e-16 to 6.7e-16 off the volume fraction (6.7e-16 with 64 classes); clipping in play (7.7e-2 of the volume in the 10-class runs), the ledger of the clipped volume 2.0e-16 off |
| The same stage in 32-bit numbers (10 classes, 0.01 to 0.1 s, 4 to 32 sub-steps, two transports in a row) | the same sub-steps; the volume fraction 9.2e-8, the classes 7.8e-8 (of the largest volume fraction), the Sauter diameter 3.1e-7, the classes' sum 1.1e-7 off the volume fraction (the bound is 1e-5); 1.9e-2 of the volume clipped, the ledger of it 1.1e-9 off |
| The bubble column of the open-boundary rows with a sparger of 5.5 mm bubbles into the water's 3 mm ones (2 % gas to start with) and ten classes from 1.5 to 9 mm without break-up or coalescence (8 x 32 cells, the CPU's time steps of at most 20 ms), a degassing top and a pressure outlet, 30 steps, 64-bit numbers | fields 5.1e-11 and 1.0e-10 (the continuous phase's flux against its own largest entry), volume fraction 3.5e-13 and 6.2e-13, classes 2.1e-13 and 2.2e-13, Sauter diameter 1.8e-14 and 4.6e-14, the classes' sum 6.9e-18 and 3.5e-18 off the volume fraction, ledger 1.7e-13 and 2.8e-11, hold-up 3.8e-15 and 4.9e-15, volumes 2.5e-15 and 4.4e-15 of the domain's; the same sub-steps in every step; the Sauter diameter of the cells ends between 3.03 and 5.55 mm, and the device without the population ends 9.2e-2 away in the volume fraction and 8.0e-2 in the continuous phase's velocity, so the comparison sees the population |
| The same two columns in 32-bit numbers, 30 steps | fields 6.1e-5 and 9.7e-5, volume fraction 4.8e-7 and 6.7e-7, classes 3.2e-7 and 4.1e-7, Sauter diameter 1.9e-7 and 1.8e-7, the classes' sum 2.7e-9 and 2.6e-9 off the volume fraction, ledger 9.3e-7 and 1.5e-6, hold-up 2.8e-8 and 1.2e-7, volumes 1.6e-8 and 9.4e-8; the same sub-steps (the bounds are 5e-3 for the fields, 2e-3 for the classes and the diameter and 1e-5 for the rest) |
| The same columns with the mixed-precision pressure solve, 20 steps | fields 5.3e-11 and 6.4e-11, volume fraction 2.9e-13 and 6.0e-13, classes 1.6e-13 and 3.6e-13, Sauter diameter 1.4e-14 and 3.7e-14, ledger 9.8e-14 and 1.2e-11; every solve of the last step with the multigrid cycle, none flagged |
| A k-ω SST column (8 x 32 cells, Sato's viscosity, Tomiyama's lift with a sparger of 7 mm bubbles into 1 % of 3 mm ones, Antal's lubrication, Lopez de Bertodano's dispersion, a pressure outlet), ten classes, 20 steps | 64-bit: fields 9.6e-12, volume fraction 4.5e-13, eddy viscosity, k and ω 6.2e-12, bubble-induced viscosity 5.5e-13, classes 3.6e-13, Sauter diameter 3.6e-14, classes' sum 3.5e-18, ledger 7.5e-13, hold-up 5.7e-15; 32-bit: 5.6e-6, 2.1e-7, 2.4e-6, 2.0e-7 for the classes, 1.5e-7 for the diameter, ledger 3.8e-8, hold-up 8.8e-8; the same sub-steps; the Sauter diameter ends between 3.03 and 7.05 mm and the device without the population ends 0.13 away in the volume fraction and 1.3 in the bubble-induced viscosity |
| A distorted 3-D box of 160 hexahedra under a tilted gravity (4 x 5 x 8 cells whose faces are not normal to the lines between the cells): a sparger of 5.5 mm bubbles whose gas goes in all three directions into 3 % of 3 mm ones, Tomiyama's lift and Antal's lubrication, ten classes, a pressure outlet at the top, a symmetry side and walls, 12 steps, 64-bit numbers | fields 1.8e-12, volume fraction 2.4e-13, classes 1.4e-13, Sauter diameter 1.0e-14, the classes' sum 1.4e-17 off the volume fraction, ledger 4.5e-14, hold-up 2.2e-16; the same sub-steps; every component of both velocities moves; the Sauter diameter ends between 3.48 and 5.50 mm and the device without the population ends 6.1e-2 away in the volume fraction and 0.10 in the continuous phase's velocity |
| A population whose volume sits in the one class of the phase's own diameter (3 mm), against the same column without a population, both on the device, 30 steps | the volume fraction 1.6e-15, the velocities 2.3e-15 and 1.1e-15, the pressure 2.5e-14, the continuous phase's flux 4.4e-13; the Sauter diameter 3.000 mm in every cell to 1e-15 |
| Device to host to CPU with a population: 8 device steps, 4 more on both sides, then the host's state loaded back and one more step; the state round trip in both precisions | after the 4 steps the volume fraction 2.0e-13, the velocities 3.6e-13 and 2.7e-13, the pressure 1.9e-12, the continuous phase's flux 7.7e-11 (against its own largest entry), the classes 1.1e-13 and the Sauter diameter 4.7e-15 (the classes' sum 6.9e-18 off the volume fraction); after the loaded step the volume fraction, the classes and the diameter identical, the fluxes and velocities 7.4e-11 or better, also with other inlet shares loaded (they move the classes by 1.3e-1 and the diameter by 2.1e-1 in that step on the CPU alone); the device to host to device to host round trip bit for bit in 64-bit and 32-bit numbers; the host's fields of the Sauter diameter and the interfacial area equal to the classes' (0.0 apart) |
| What is refused, by name: a population of 65 classes (64 are carried; the break-up and coalescence kernels take 40, so 41 classes with a kernel are refused too); a state whose population has 12 classes against the device's 10, other class diameters, none where the device has one, or one where the device has none. The four kernels, alone and together, in both precisions, are taken (seventh slice) | each message names the mismatch ("the GPU solver does not have: a population balance of more than 64 size classes (PopSettings::diameters: the device carries 64 at most); run the case on the CPU", "break-up or coalescence with more than 40 size classes (PopSettings::diameters: the kernels on the device take 40 at most; a population without a kernel carries 64)", "the population balance has 12 size classes and the device's has 10: make a new GpuTwoFluid"); a load is refused before anything is written |
| *The cost of a step with the population.* The 8 x 32 column with an outlet and ten classes (two chunks of eight), 8 steps after 3 of warming up, with the population against without | 7.00 submissions and 7.00 read-backs per step laminar and 8.00 and 8.00 with k-ω SST in both precisions, as without; the first step the same 15 and 16 submissions (14 and 15 in 32-bit numbers); the same buffer writes; dispatches per step 752 against 732 laminar and 894 against 874 with SST in 64-bit numbers, 462 against 442 and 606 against 586 in 32-bit ones: 20 more, three for each chunk and planned sub-step and one for each chunk and run of the closing plan, counted exactly from one state with 2, 8, 9, 17 and 64 classes (98 and 100 more in two transports of 32 sub-steps with two classes, 784 and 800 with 64), all inside the fourth slice's 784 and 924 |
| `phase_times()` with the population (lavapipe, the column above, 5 profiled steps) | the population's share 2 to 4 % of a step (0.6 to 5.9 % in single steps: 1 to 7 ms of 80 to 190 ms; the rest of the transport 3 to 15 ms), zero without a population and before a profiled step; the phases add up to the step within 1.3 %; a profiled run equals the unprofiled one to the last bit, the classes and the Sauter diameter included |
| *The break-up and coalescence of the population balance (seventh slice), the kernel alone.* 256 random cells a sweep (volume fractions from 1e-9 to 0.4, with cells below 1e-12, with none, with all the volume in the first or the last class and with no dissipation rate; dissipation rates from 1e-4 to 50 W/kg; classes of 0.5 to 12 mm; steps from 1e-4 to 1 s) against `PopBal::sources`, 64-bit numbers: the constant kernels alone and together (6, 12, 25 and 40 classes, rates up to ones whose inner loop runs out its 400 steps); Prince and Blanch's coalescence (6, 10, 25, 40 classes, steps of 1 ms to 1 s, factors 1 and 30); Luo and Svendsen's break-up; both with a floor of the dissipation rate and a volume scale of the bubbles between 0.5 and 1.5 | the constant kernels 0.0 (bit for bit); Prince and Blanch's 7.6e-16 of the cell's volume fraction; Luo and Svendsen's 3.0e-15; both with the floor and the scale 1.3e-14 (1.8e-15 with scale 1); the cells the rules leave alone (below 1e-12, no dissipation rate where a kernel needs one) are untouched to the bit; the guard of 400 steps (a break-up frequency of 3000 per second asks for 15000 steps, 100 per second for 500, a coalescence rate of 1e-6 m3/s in a cell of 0.4 of small bubbles for 30558): 0.0, the device takes the same last step |
| The sources stage: the state of the CPU's k-ω SST column (ten classes from 1.5 to 9 mm, a sparger of 7 mm bubbles) after 8 steps loaded onto the device, then one step of the sources on both sides (`population_sources` against the host's `population_step`): each turbulent kernel alone and both, with the SST's own dissipation rate (at most 2.3e-4 W/kg then) and a floor of 0.3 W/kg, and the laminar column with the floor and with the constant kernels, 64-bit and 32-bit numbers | 64-bit: classes 1.6e-16 of the largest volume fraction, Sauter diameter 2.6e-16, the classes' sum 2.4e-17 off the volume fraction, the dissipation rate equal to the host's to the last bit; 32-bit: 1.4e-7, 1.7e-7, 5.5e-9 and 5.2e-8; the sources moved the classes by 6.7e-3 to 4.8e-2 of the largest volume fraction |
| The exact solutions on the device (the validation cases' set-ups, 64-bit numbers): coalescence alone in a closed box at 0.1 W/kg and break-up alone at 1 W/kg (40 steps of 10 ms); Smoluchowski's constant kernel (2000 steps, 21 classes of ratio 2, tau = 1, 3, 10); McCoy and Madras's constant frequency (γt = 2) | coalescence alone: gas volume +0.0, Sauter diameter 1.98 times, classes 3.5e-17 from the CPU's; break-up alone: volume +0.0, 8.32 times the bubbles, 0.56 times the diameter, classes 5.2e-16; Smoluchowski: the number of bubbles is the explicit Euler recursion's to 1e-9 and −0.17, −0.17 and −0.11 % from the exact solution (the scheme's own departure), volume 2.4e-15, mean volume +11.3, +18.9, +23.6 %, Sauter diameter +0.63, +1.35, +2.00 %, the device's classes the CPU's to the last bit; McCoy and Madras: number −1.55 %, second moment +1.92 %, Sauter diameter +0.43 %, largest class +3.38 %, volume −2.3e-15, classes the CPU's to the last bit |
| The k-ω SST column of 8 x 32 cells (the sparger's 7 mm bubbles between classes 7 and 8 of ten from 1.5 to 9 mm into 1 % of 3 mm ones, Sato's viscosity, Tomiyama's lift, Antal's lubrication, a pressure outlet) with Luo and Svendsen's and Prince and Blanch's kernels, 30 steps on the CPU's time steps, 64-bit numbers: the SST's own dissipation rate (at most 9.5e-4 W/kg) and a floor of 0.3 W/kg | fields 1.4e-11 and 1.3e-11, volume fraction 4.1e-13 and 3.6e-13, eddy viscosity, k and ω 1.0e-11 and 9.3e-12, classes 3.0e-13 and 1.4e-13, Sauter diameter 4.6e-14 and 3.8e-14, the classes' sum 1.0e-17 and 1.0e-17, ledger 2.4e-13 and 7.8e-13, hold-up 3.1e-15 and 7.3e-15, the same sub-steps in every step; the same case without the sources ends 4.7e-2 and 4.8e-1 away in the classes, 1.3e-2 and 1.4e-1 in the Sauter diameter of some cell and 1.8e-3 and 2.7e-2 in the volume fraction |
| The laminar column with both kernels and a floor of 0.3 W/kg (30 steps); the constant kernels with the mixed-precision pressure solve (20 steps); the same column when a multigrid solve is refused in the first step (the host's copy of the mesh is another mesh's, a refusal before the first submission, so the first corrector's plan runs once, in the fallback attempt; 6 steps) | fields 1.5e-10, 6.3e-11 (the volume fraction 6.2e-13, 4.8e-13), classes 2.0e-13, 3.6e-13 and 6.2e-14, Sauter diameter 5.8e-14, 3.1e-14 and 1.5e-14; the laminar column without the sources ends 7.6e-2 away in the volume fraction and 4.4e-1 in the classes |
| *The flag that makes the sources run once in a step.* The sources' plan queued twice and three times after one clearing of the flag (what a multigrid solve refused after its assembly has run makes of the first corrector's plan; the tests cannot provoke that refusal, the one they can make comes before the first submission), on the CPU's SST column after 8 steps with both kernels and a floor of 0.3 W/kg, 64-bit numbers; two calls with the flag cleared between them (two steps) | the plan queued twice and three times against once: 0.0 (bit for bit), the sources having moved the classes by 5.0e-2 of the largest volume fraction; two steps against one: 4.3e-2 (the next step's sources act again); the test fails with the kernel's reading of the flag taken out (checked), the run through a refused multigrid set-up above does not |
| The SST column in 32-bit numbers, 20 steps, both dissipation rates | fields 6.9e-6 and 7.9e-6, volume fraction 2.8e-7 and 2.6e-7, eddy viscosity, k and ω 1.7e-6 and 3.2e-6, classes 2.6e-7 and 1.9e-7, Sauter diameter 1.5e-7 and 2.4e-7, classes' sum 4.4e-9 and 4.4e-9, ledger 6.6e-8 and 3.6e-7, hold-up 2.4e-8 and 2.9e-8 |
| *The decision for 32-bit numbers.* The kernel cell by cell against the host's 64-bit sources, 32-bit numbers: 18432 results (six kernel sets, 6 to 40 classes of 0.5 to 12 mm, steps of 1 ms, 10 ms and 0.1 s) and 9216 results (10 and 25 classes of 10 microns to 1 mm, volume fractions up to 0.4) | 27622 of the 27648 within 1e-4 of the cell's volume fraction (the single-kernel sets of the larger bubbles within 8.9e-6, typically 1e-7); 26 (14 different cells) from 1.1e-4 to 2.4e-3, all of them cells in which the host's inner loop runs out its 400 steps (tens of W/kg at 10 ms for the larger bubbles; small bubbles at a high gas fraction at 10 ms and 0.1 s), where the host's own expressions in 32-bit numbers are as far from its 64-bit result as the device is (1.65e-3 against 1.65e-3 and 2.44e-3 against 2.44e-3 in the two cells of the larger bubbles; the 12 others within a factor of 1.03); the classes' sum within 6.0e-7 of what went in; no overflow, no number that is not one, and no need to scale the counts of bubbles (7.6e14 per cubic metre for 10 microns at 0.4) |
| *The cost of a step with the sources.* The 8 x 32 column with an outlet and ten classes, a break-up of constant frequency zero (the kernel runs and moves nothing) against none, 8 steps after 3 of warming up, laminar and SST, 64-bit and 32-bit numbers; the sources stage alone | 7.00 submissions and 7.00 read-backs per step laminar and 8.00 and 8.00 with k-ω SST in both precisions, as without; the first step the same 14 to 16 submissions; the same buffer writes, sub-steps and pressure iterations; 40 more dispatches in 8 steps in each of the four cases (3 + 2 chunks a step); the stage 1 submission, no read-back, 3 + chunks dispatches (4, 4, 5, 6 and 8 with 2, 8, 9, 17 and 40 classes) against chunks without a kernel |
| `phase_times()` with the sources (the laminar column with the floor and the SST column, 5 profiled steps) | the sources in the population's share: 10 to 15 ms of a laminar step of 85 to 120 ms and 3.6 to 6.8 ms of 85 to 147 ms with SST in 64-bit numbers, 2.4 to 3.5 ms of 42 to 76 ms and 1.7 to 2.8 ms of 54 to 110 ms in 32-bit numbers; a profiled run equals the unprofiled one to the last bit |
| *The heat between the phases (eighth slice), the exchange alone.* A table of 28800 cells (volume fractions from 0 to 0.6 with exact zeros and 1e-9, particle Reynolds numbers 0 and 0.01 to 1e4 through the slip, Prandtl numbers 1, 3 and 10, steps from 1e-4 to 100 s, the pair's diameter and each cell's own from 0.2 to 6 mm, Ranz and Marshall's Nusselt number and the constants 2 and 7.5) against `HeatTransfer::nusselt` and the closed-form exchange, 64-bit numbers | the temperatures within 1.2e-14 of the cell's temperature difference, the heat within 1.2e-14 of C_d \|ΔT\|/Δt (bound 1e-12) |
| The exact solution on the device (the CPU's `heated_particles_relax_with_the_ranz_marshall_time_constant`: uniform sand of 1 mm at 300 K, 10 % of the volume, in still water at 350 K, Nu = 2, 30 steps to 1.5 time constants of 0.28 s), 64-bit numbers | the difference of the temperatures is the analytic one to 1.4e-13 relative in every cell (bound 1e-6), the heat-capacity-weighted mean stays to 3.0e-12 K (bound 1e-9), the device's run is the CPU's to 0.0 K |
| The heat stage from the CPU's state after 8 steps of a closed laminar column (3 mm sand at 5 % at 300 K in water at 350 K, one stage of 0.013 s: `heat` after `transport` against `heat_step`), 64-bit numbers | tc 9.1e-13 K, td 2.3e-13 K, q 2.5e-14 of its largest entry (bounds 1e-10 K and 1e-9 of the largest); the stage moved the temperatures by 0.23 and 2.45 K and the heat up to 6.2e7 W/m3; the two solves took 4 and 10 iterations (residuals 5.7e-13 and 9.9e-15) |
| The same stage with each thermal condition of a wall on its own, and with the four sides each with its own | a wall at 320 K: tc 8.0e-13 K, td 2.3e-13 K, q 2.5e-14; a heat flux of 4e4 W/m2 into the fluid 2.3e-13, 2.3e-13, 2.5e-14, and of -2e4 W/m2 8.5e-13, 4.0e-13, 2.5e-14; convection of 250 W/m2K to 300 K 8.0e-13, 1.7e-13, 5.0e-14; the four sides (330 K, 3e4 W/m2, convection of 150 W/m2K to 290 K, adiabatic) 1.1e-13, 2.3e-13, 2.5e-14. Each condition moves the continuous phase's temperature against the adiabatic column's, by 2.0e-2, 2.4e-1, 1.2e-1, 2.3e-2 and 8.8e-2 K, so none can be missing from the device |
| The stage with an inlet (water at 330 K, air at 360 K), a pressure outlet and walls at 310 K; sand through an inlet, its two phases up to 23 K apart | 1.2e-11 K, 1.2e-11 K, 1.3e-12 (the temperatures moved by 1.3 K); sand 3.8e-11 K, 2.4e-10 K, 4.5e-12. **The 2.4e-10 K is the host's linear solve**, which stops at a normalised residual of 1e-12: with the tolerance of both sides set to 1e-16 once, for the purpose, the same stage agrees to 2.8e-13 K, 1.7e-13 K and 6.3e-14 (this case's bound is 1e-9 K; the others' is 1e-10 K) |
| The stage on a mesh of 4900 cells (70 x 70 of 2 mm, 9660 inner and 10080 boundary faces, so that every kernel of the assembly runs in 20 to 40 workgroups; the other stages have 72 to 96 cells, one workgroup each): air at 360 K and water at 330 K through the floor, a wall at 315 K, a convection wall of 250 W/m2K to 295 K, a pressure outlet, 8 steps then the stage of 0.0028 s | tc 2.6e-11 K, td 2.6e-11 K, q 1.9e-12; the stage moved the temperatures by 1.4 K and the heat up to 2.2e5 W/m3; the two solves took 6 and 13 iterations (residuals 5.7e-13 and 9.3e-13) |
| The stage of the k-ω SST column (the eddy diffusivity of heat 82 times the molecular one, the wall treatment's viscosity 2.83 times), the dispersed phase's eddy diffusivity off and on | off: tc 4.1e-12 K, td 4.1e-12 K, q 1.6e-12; on: 4.1e-12 K, 4.1e-12 K, 9.1e-13; the dispersed phase's temperature differs by 3.6e-7 K between the two settings, so the setting is in the answer |
| The order of the step: the population balance's sources ahead of the heat (constant kernels, a step of 0.4 s, a constant Nusselt number of 0.01 to slow the exchange to a relaxation time of 0.3 s: air bubbles in water give their heat away in about a millisecond whatever their size) | the device against the host 1.7e-13 K, 1.1e-13 K, 8.1e-15; the sources moved the Sauter diameter of a cell by up to 38 %, and the host with the heat ahead of the sources ends 6.4 K and 0.44 (of the largest heat) away, so the order is in the answer |
| The laminar flowing column (6 x 16 cells; water at 330 K and air at 360 K through the floor into a column at 300 K with 2 % of 3 mm bubbles; a wall at 310 K and a wall heat flux of 2e4 W/m2; a pressure outlet; eight classes with the constant kernels), 30 steps on the CPU's time steps, 64-bit numbers | fields 1.1e-12, volume fraction 3.4e-14, classes 2.2e-14 (of the largest volume fraction), their sum 1.4e-17 off the volume fraction, temperatures 2.8e-10 K (1.0e-11 of the largest difference of temperature of the run, 28.3 K), heat 7.0e-12; the same sub-steps in every step; the temperatures moved by 28.3 K and the heat up to 4.1e4 W/m3 |
| The k-ω SST flowing column (a convection wall of 300 W/m2K to 290 K, a wall at 312 K; ten classes with the kernels of Luo and Svendsen and of Prince and Blanch), 30 steps, 64-bit numbers | fields 3.6e-13, volume fraction 6.2e-14, eddy viscosity, k and ω 1.1e-12, classes 3.3e-14, temperatures 9.6e-11 K, heat 9.3e-12; the same sub-steps; the largest eddy viscosity 1.0e-5 m2/s |
| The laminar flowing column with the mixed-precision pressure solve, 20 steps | fields 1.5e-12, volume fraction 4.3e-14, classes 3.1e-14, temperatures 1.7e-10 K, heat 7.4e-12; every solve of the last step with the multigrid cycle, none flagged |
| *The heat balance.* The phases' stored heat, the sum over the cells of V (the continuous fraction's ρ c T plus the dispersed fraction's), after each step against what the faces brought in over it (the phases' fluxes at the inlets' temperatures and at the cells' own where they leave, the walls' conditions of the continuous phase; the temperatures the solves left, before the exchange, are given back by the heat), the three runs above | stored heat changed by 402.4 J in the laminar run (394.5 J in the SST run, 273.7 J in the mixed one) and the balance closes to 1.0e-12 of the larger of the change and the heat brought in on the device (1.9e-12 SST, 6.7e-13 mixed) and 3.8e-12 on the CPU (6.3e-13 SST, 5.5e-12 mixed); the device's change, heat brought in and error are the CPU's to 5.3e-12, 2.5e-12 and 2.8e-12 (laminar), 8.9e-13, 2.1e-12 and 1.3e-12 (SST), 5.1e-12, 2.4e-13 and 4.9e-12 (mixed) of the larger of the first two (bound 1e-9) |
| *The cost of a step with heat.* The column of 6 x 16 cells with an outlet (laminar, laminar with the constant kernels of the population balance, SST, SST with the turbulent kernels), 8 steps after 3 of warming up, with the heat against without it, 64-bit numbers | without heat 7.00 submissions and 7.00 read-backs per step laminar and 8.00 and 8.00 with SST (also with the population, in both precisions), with heat **8.00 and 8.00, and 9.00 and 9.00: exactly one of each more**; the first step 15 (16 with the population) against 14 laminar and 16 against 15 with SST; dispatches per step 559 against 255, 573 against 269, 712 against 399 and 726 against 413 (the heat adds 304 laminar and about 312 with SST: 10 for the assembly and the exchange, the rest are the blocks of iterations of the two solves, which took 50 and 78 iterations in the 8 steps laminar and 49 and 84 with SST); buffer writes 7.0 against 5.0 and 12.0 against 9.0 a step; no kernel of the heat binds more than 11 arrays (`k_eu_hface` 11, `k_eu_hprep` 10, `k_eu_hcell`, `k_eu_hbnd` and `k_eu_hexch` 9, `k_eu_hterm` 7; the widest kernel of the solver is still `k_eu_force` with 13, in both precisions) |
| `phase_times()` with the heat (lavapipe, the laminar and SST columns, steps 1 to 4 of a profiled run) | the heat's own share 41 to 47 % of a laminar step (22 to 33 ms of 55 to 76 ms) and 33 to 36 % of an SST step (24 to 27 ms of 71 to 79 ms), the population's before it; the phases add up to the step within 0.4 %; a profiled run equals the unprofiled one to the last bit, temperatures and heat included |
| *The decision for 32-bit numbers (eighth slice).* The flowing columns in 32-bit numbers, the refusal lifted by the hidden option `measure_heat_in_32_bit` (the heat's kernels are the same ones), against the CPU's 64-bit run: laminar column 20 and 60 steps, SST column 30 steps | laminar, temperatures 1.2e-4 K after 1 step, 1.8e-4 after 5, 3.6e-4 after 10, 4.6e-4 after 20, 7.4e-4 after 40 and 1.3e-3 after 60 (about 2e-5 K a step; the largest difference of temperature of the run is 25 to 30 K); heat 1.1e-5 (20 steps) and 2.4e-5 (60); the flow 1.8e-5 in the fields, 7.1e-7 in the volume fraction, 5.5e-7 in the classes; **the heat balance off by 6.3e-2 J, 2.3e-4 of the heat that came in, after 20 steps** (7.9e-2 J, 5.1e-5, after 60). SST: temperatures 3.6e-4 K at most (3.1e-4 at the end), heat 1.7e-5, fields 2.4e-5, turbulence 2.6e-5, classes 3.8e-7, the balance off by 1.5e-2 J, 3.9e-5. What the decision asked, 1e-3 K and 1e-4 of the heat, holds at no length for both: the balance fails at 20 steps and the temperatures at 60. A 32-bit number near 300 K is 3e-5 K, and the 32-bit solves report recurrence residuals of 1e-13 after 6 to 11 iterations, below what the numbers hold. **32-bit numbers with heat are refused by name** (`GpuTwoFluid::new`); 64-bit numbers and the mixed solve (the 64-bit state) take it |
| What is refused, by name: heat in 32-bit numbers (`heat_between_the_phases_in_32_bit_numbers_is_refused_by_name`: `with_options` and `from_device`, the same case without heat runs in 32-bit numbers and the heated one in 64-bit ones); a table of thermal conditions one patch short or long, non-finite numbers in an inlet's, a flux's, a convection's or a temperature's condition, a negative heat transfer coefficient and heat properties that are not positive finite numbers (`eulerian_gpu_blockers.rs`, without a device) | each message names the condition and the setting (for example "thermal conditions for 3 patches (HeatSettings::patches), the case has 4 patches"); adiabatic, temperature, flux, convection and inlet-and-outlet cases, with or without a population balance, are not named |
| *The gas that expands (ninth slice), the kernels alone.* The start of the gas (`init_gas`: the density of each cell from the hydrostatic pressure of the first projection, the mass `alpha rho`, the gas mass in the domain), its update after the transport (`gas_update`: the volume fraction from the mass, the density, the dilatation, the compressibility, the pressure the density was taken at) and the transport of its mass (`gas_advect`: the donor cell's density, the mass the boundary faces carried in and out) against the host's, 64-bit numbers: 576 cells (2352 faces) with static pressures from -2e4 to 5e5 Pa, the dispersed phase's temperature from 270 to 420 K with the heat's temperatures and a constant 345 K without, volume fractions from 0 to 0.6 (85 cells at the clamp 1 - 1e-9, 83 empty, dilatation -329 to 411 1/s, compressibility up to 1.1e-5 1/Pa); 72 x 72 cells (5184 cells, 20880 faces) with fluxes of both signs, two inlets with and without the thermal condition that scales the density, an outlet and a wall (2535 and 2468 cells at the clamp at 0; 4.1e-3 kg came in and 3.7e-3 kg went out with the thermal inlet, 3.8e-3 and 4.2e-3 without) | the start: density 0.0 and mass 0.0 (bit for bit), the gas mass in the domain 1.8e-16 (5.5e-16 without heat) of the host's (starting density 0.76 to 7.5 kg/m3); the update: volume fraction, density, mass, dilatation, compressibility and pressure of the density 0.0 (bit for bit) with and without heat; the transport: the mass 0.0 (bit for bit), what came in 4.2e-16 and what went out 3.5e-16 of the larger (2.3e-16 and 4.1e-16 without the thermal condition); bound 1e-13 |
| The same kernel tables in 32-bit numbers | the start: density 2.0e-7, mass 2.5e-7, mass in the domain 4.3e-8 (1.9e-7, 2.4e-7 and 3.0e-8 with the heat's temperatures); the update: volume fraction 1.8e-7, density 2.0e-7, dilatation 1.1e-7, compressibility 1.7e-7, pressure of the density 3.1e-8; the transport: mass 1.4e-7, in 9.4e-8, out 4.9e-8 (bound 1e-6) |
| *The stage with the gas's terms.* The CPU's state after 12 or 16 steps of a column of 6 x 30 cells, 6 m deep (the gas expands by 1.6 from the floor to the top; 180 cells; the dispersed phase's density moves by 1.3e-4 to 4.9e-3 of itself in a stage, the dilatation up to 5.1e-3 1/s, 1.7e-3 in the closed column, the compressibility up to 7.2e-7 1/Pa) loaded onto the device, then the transport, the gas's update, the population balance's sources, the heat and one correction on both sides, 64-bit numbers: a pressure outlet; the closed column with the pressure held in the top cell; a degassing surface; heat; a population balance with the constant kernels; the k-ω SST model; SST with the turbulent kernels and heat | the volume fraction, density, mass, dilatation, compressibility and the pressure of the density 0.0 (bit for bit) in all seven; the pressure 5.9e-14, 7.9e-14, 1.4e-13, 2.1e-14, 1.0e-13, 2.5e-13 and 2.8e-14 (closed, degassing, outlet, heat, population, SST, SST with heat), the velocities up to 3.2e-11 (SST) and the fluxes up to 7.5e-11 (SST; bound 1e-9 for the three: **the two sides' pressure solves stop at a residual of 1e-12 and that sets these: with the stop at 1e-17 on both sides, measured for the purpose, the seven stages agree to 2.3e-14 in the pressure, 4.5e-13 in the velocities and 1.8e-12 in the fluxes at the worst**; the SST column 1.4e-14, 4.5e-13 and 1.5e-12), the diameters and Eotvos numbers 9.3e-16, the temperatures 1.1e-13 K, the heat 5.1e-13, the classes 1.7e-16, the classes' sum 1.4e-17, the eddy viscosity, k and ω 0.0; the pressure solves took 27 to 30 iterations on the device against 30 to 33 on the host |
| The level flux of the degassing surface in the stage above | six faces carry it (up to 1.2e-6 m3/s each; the expansion 1.31e-5 m3/s, the sum of the dilatation times the cell volumes, taken only where no outlet holds the pressure, as on the host); the device against the host 1.3e-15 |
| *The gas's terms are in play.* The same stages with the dilatation and the compressibility set to zero before the correction on the host | the host's pressure ends 7.3 (degassing), 8.1 (closed), 8.3 (outlet and SST), 8.4 (population) and 9.4 percent (heat, and SST with heat) away and the dispersed velocity 2.9 (closed), 1.6 (heat, and SST with heat), 1.2 (degassing) and 1.0 percent (outlet, population, SST), of the largest entry in each |
| *Runs on the CPU's time steps, 64-bit numbers.* The column of the stage above (6 x 30 cells; steps of at most 0.05 s, 0.1 s in the closed column): closed with the pressure held in the top cell (40 steps); a degassing surface (40); a population balance with the constant kernels (30); SST with the turbulent kernels of the population (30); heat (30: water at 330 K and bubbles from 300 to 400 K, the dispersed phase's temperature moving by 30 K and the continuous phase's by 0.13 K, the heat up to 4.0e3 W/m3); heat, SST and the turbulent population (30) | volume fraction 7.9e-13, 1.2e-13, 1.4e-13, 2.8e-13, 4.3e-13 and 7.5e-13, every field 2.5e-11, 2.7e-11, 5.7e-11, 4.8e-11, 4.9e-11 and 8.6e-11, pressure 1.2e-13, 2.2e-13, 3.6e-13, 6.1e-13, 2.6e-13 and 3.0e-13, density 1.4e-15 to 4.1e-13, gas mass 1.2e-13 to 7.7e-13, dilatation 1.7e-12 to 7.0e-12, compressibility 8.1e-13 at the worst, the classes 7.0e-14, 2.4e-13 and 6.8e-13, their sum 1.4e-17 off the volume fraction, the temperatures 9.8e-11 K and 1.4e-10 K, the heat 3.1e-12 and 6.0e-12, the gas's ledger (the mass at the start, in, out, now) 1.2e-15, 9.6e-16, 1.2e-15, 3.9e-16, 2.6e-15 and 2.4e-15 of the gas mass, the level flux of the degassing surface 5.1e-13; **the hold-up equal to 10 digits (3.5307641984e-2, closed) and the top cell's pressure to 9 (8.53446710 Pa)**; the volume fraction is the gas's mass over the density to 0.0; the gas mass is kept to 4.0e-16, 1.9e-16, 3.8e-16, 1.9e-16, 2.0e-16 and 4.0e-16 of itself; the same sub-steps in every step; the density of the gas moves by 1.5e-2, 1.1e-1, 1.1e-1, 1.1e-1, 1.9e-1 and 1.9e-1 of itself over the run |
| The heated column with the classes and the mixed-precision pressure solve, 20 steps | volume fraction 4.2e-13, every field 4.4e-11, pressure 6.1e-13, classes 2.8e-13 (sum 1.4e-17), temperatures 9.4e-11 K, heat 3.0e-12, the gas's ledger 8.1e-16; the last step's three solves took 48 iterations, all with the multigrid cycle, none fell back, the worst residual 8.0e-13; the gas mass kept to 0.0 of itself on the device (1.2e-15 on the CPU) |
| *The deep column of the CPU's test* (`expanding_gas_in_a_deep_column_has_a_volume_flux_that_grows_with_the_pressure_ratio`: 2 x 40 cells, 20 m of water, air bubbles of 4 mm, a sparger in the floor at 2 percent and 0.2 m/s, symmetry sides, a pressure outlet, steps of at most 1 s, 150 s in 158 steps), on the device alone with its own time step, 64-bit numbers | **the gas's volume flux against the pressure ratio** 1.3788 against 1.3871 at 10 m and 2.1798 against 2.2474 at 18 m (0.6 and 3.0 percent; the CPU's own numbers to the last digit, its test allows 5 percent); **the gas mass kept to 4.5e-16 of itself** (the CPU's test allows 1e-9); the bubbles' diameter ratio 1.30986 against the pressure ratio's -1/3 power to 4.0e-8 (the CPU's test allows 1e-3); 5.4 s of wall time on the software device |
| The deep column against the CPU step by step on the CPU's time steps (the device loads the CPU's fresh solver; the first step starts the gas), 64-bit numbers, at steps 1, 2, 10, 30, 60, 100 and 158 | `max_dt` of the device against the CPU's 9.3e-12 over the 158 steps; the sub-steps 519 against 519 and the same in every step; the gas's ledger 2.1e-14; the volume fraction 5.5e-16, 1.3e-15, 7.3e-15, 2.9e-13, 2.0e-12, 1.6e-9 and 9.9e-9, the continuous phase's velocity 9.4e-14, 5.6e-13, 3.6e-13, 1.7e-11, 2.7e-10, 2.5e-7 and 3.2e-6, the dispersed phase's 2.1e-15 to 2.5e-7, the pressure 9.0e-14, 3.1e-14, 2.8e-14, 4.7e-14, 1.2e-13, 1.8e-11 and 5.4e-10, the continuous phase's flux 7.0e-13 to 1.6e-4, the density 1.6e-16 to 2.5e-11, the mass 6.3e-16 to 9.5e-9, the dilatation 1.4e-14 to 2.5e-7, the diameters 1.5e-16. **That growth is the plume's, not the scheme's**: with the CPU's pressure solves stopped at 1e-12 and at 1e-17 (the same time steps) the CPU differs from itself at the end by 9.5e-9 in the volume fraction, 3.1e-6 in the continuous phase's velocity, 2.4e-7 in the dispersed phase's, 5.1e-10 in the pressure and 1.5e-4 in the continuous phase's flux, and with the stop at 1e-17 on both sides the device differs from the CPU by 3.4e-10, 1.1e-7, 8.6e-9, 1.9e-11 and 5.5e-6 (30 times closer; both probes changed the stopping rule for the purpose and are not in the tests). The bounds are 1e-9 up to step 30, 1e-8 up to step 60 and then 30 times the measured numbers at the end (volume fraction 3e-7, pressure 2e-8, continuous velocity 1e-4, dispersed 1e-5, continuous flux 1e-2), the ledger and diameters 1e-11 and 1e-12 throughout |
| The deep column with the mixed-precision pressure solve (the 64-bit state), 158 steps | volume fraction 1.1e-8, pressure 5.7e-10, velocities 3.4e-6 and 2.7e-7, density 2.7e-11, mass 1.0e-8, dilatation 2.6e-7, the ledger 7.6e-15, `max_dt` 7.1e-12, the sub-steps the CPU's in every step, the flux ratios the CPU's and the gas mass kept to 1.2e-15 of itself |
| *The decision for 32-bit numbers (ninth slice).* The runs of the stage's column in 32-bit numbers against the CPU's 64-bit run, the gas without heat: closed with the pressure held in the top cell (40 steps); a degassing surface (40); a population balance with the constant kernels (30); SST with the turbulent kernels of the population (30) | volume fraction 3.6e-6, 1.0e-6, 1.3e-6 and 9.7e-7, every field 1.4e-4, 2.9e-4, 2.8e-4 and 2.3e-4, pressure 1.7e-5, 2.8e-5, 2.1e-5 and 3.0e-5, density 3.2e-7, 1.7e-7, 1.6e-7 and 2.0e-7, gas mass 3.7e-6, 9.8e-7, 1.3e-6 and 9.0e-7, dilatation 2.3e-4, 1.9e-4, 2.7e-4 and 4.1e-4, compressibility 3.4e-6, 1.1e-6, 8.5e-7 and 6.5e-7, the classes 1.1e-6 and 8.9e-7 (their sum 6.3e-9 and 7.0e-9 off the volume fraction), the gas's ledger 8.4e-8, 4.6e-8, 3.4e-8 and 7.3e-8, **the gas mass kept to 2.9e-9, 3.7e-8, 1.7e-8 and 4.6e-8 of itself** (the decision asks 1e-6), the volume fraction the mass over the density to 3.7e-9, 9.3e-10, 9.3e-10 and 9.3e-10, the same sub-steps in every step; the stages in 32-bit numbers (outlet, closed, degassing, population, SST): volume fraction 2.6e-7, density 1.8e-7, mass 1.0e-7, compressibility 3.3e-7, the pressure of the density 5.0e-8, dilatation 1.5e-4 to 2.1e-4, pressure 1.7e-5, velocities 1.8e-4, fluxes 4.7e-4, diameters 4.2e-7, classes 3.0e-7 (sum 6.5e-9), eddy viscosity, k and ω 5.5e-8 |
| The deep column in 32-bit numbers: alone, and against the CPU step by step | alone (5.1 s of wall time): **the flux against the pressure ratio 1.3788 against 1.3871 at 10 m and 2.1799 against 2.2474 at 18 m (the CPU's own numbers, 0.6 and 3.0 percent; the decision asks 5)**, **the gas mass kept to 6.3e-8 of itself** (the decision asks 1e-6; the device's ledger 7.3e-10 kg of 1.16e-2 kg), the diameter ratio 3.6e-7 from `rho^(-1/3)`; step by step: the volume fraction 8.8e-6, the continuous phase's velocity 5.0e-4 (7.2e-4 at step 100) and the dispersed phase's 4.0e-5, pressure 1.4e-4 (step 1; 3.0e-5 at the end), the density 5.6e-7, mass 1.5e-5, dilatation 4.0e-4, compressibility 6.3e-6, the gas's ledger 6.7e-6, the continuous phase's flux 2.1e-2 (the water's flux nearly cancels along the column, so its relative difference is the largest), `max_dt` 9.3e-6, the sub-steps the CPU's in all 158 steps (519). **32-bit numbers are taken for the gas without heat** (`GpuTwoFluid::new` does not refuse it in any precision); with heat the refusal of the eighth slice stands (the gas's kernels with the heat's temperatures in 32-bit numbers, the refusal lifted, agree to 2.5e-7 as without heat) |
| *The gas's state through the device.* `to_host` after 0 and after 12 steps (outlet column, with a population balance, with heat) and `load` of it back, 64-bit numbers; the gas's update run three times from one state against once | the density, mass, dilatation, compressibility, the pressure of the density (when valid), the flag that says the gas has started and the ledger (the mass at the start, in, out) come back bit for bit (0.0 in every field); the update run three times against once: 0.0 (outlet column and heat), 1.0e-15 in the diameters and 2.6e-16 in the classes with a population balance, so the plan a pressure solve runs again after a block of iterations may run it more than once |
| *The cost of a step with the gas.* The column of 6 x 16 cells with an outlet (the pressure matrix solved directly, 2 sub-steps a step), 8 steps of 10 ms after 3 of warming up, with the gas against without it: laminar, with the classes of a population balance (eight, constant kernels), heat, classes and heat, SST, SST with the classes, SST with heat, SST with classes and heat; 64-bit numbers, and the four without heat in 32-bit numbers (the same counts) | **submissions and read-backs per step 7.00 and 7.00 (laminar), 8.00 and 8.00 (heat, SST) and 9.00 and 9.00 (SST with heat), with the gas and without it, with or without the classes: the gas adds no submission and no read-back**; the first step 13, 14 and 15 submissions with and without; dispatches per step 264 against 255, 280 against 269, 536 against 490, 552 against 503, 408 against 399, 424 against 413, 686 against 631 and 702 against 645 (9 more, 11 with the classes, that is s + 6 and s + 8 with s the sub-step slots of the transport's plan, 3 here: by kernel `k_eu_gasadv` 3 (one for each sub-step slot: the last step's count plus one), `k_eu_bsum` 1, `k_eu_gas` 1, `k_eu_d32` 1, `k_eu_gasp` 3, and with the classes `k_eu_ctot` 1 and `k_eu_renorm` 1, and one buffer copy a step without heat; with heat the totals differ by 46 to 57 because the heat's solves iterate otherwise in a run with gas: they are not named kernels); buffer writes 5.5 against 5.4, 5.9 against 5.8, 7.5 against 7.4, 7.9 against 7.8, 9.0 against 9.0, 9.0 against 9.8, 12.5 against 12.0 and 12.9 against 12.8 a step; the same sub-steps and pressure iterations |
| *The arrays the kernels bind.* Every kernel built for the heated SST column with the classes (the gas on), the closed column, the degassing surface, in 64-bit and 32-bit numbers, from `kernel_bindings()` | the gas's kernels `k_eu_gas` 13 and `k_eu_gasadv` 13 (the limit is 13: the widest the solver has, with `k_eu_force`, `k_eu_pface`, `k_eu_pbnd`, `k_eu_ucorr` and `k_eu_opcell`), `k_eu_gasinit` 6, `k_eu_gasp` 6, `k_eu_wsum` 3, `k_eu_gpin` 2, `k_eu_ctot` 2; the kernels the gas changed `k_eu_pair` 6, `k_eu_elim` 11, `k_eu_obnd` 12, `k_eu_renorm` 5, `k_eu_d32` 4, `k_eu_popeps` 5, `k_eu_hprep` 10 |
| What is named and what is not (`eulerian_gpu_blockers.rs`, without a device; `expanding_gas_is_built_in_32_bit_numbers_and_with_heat_only_in_64_bit_ones`, with one) | `gpu_blockers` no longer names the gas expansion: the deep column, gas with the classes and their sources, with heat, with SST, SST with the classes and heat, the closed column and the degassing surface give an empty list; a periodic mesh (2 x 6 cells) gives exactly one entry, "periodic faces or interfaces", with the gas and without it; `GpuTwoFluid::new` builds the gas in 32-bit numbers (closed column, SST with the classes) and in 64-bit and mixed numbers with heat, and refuses the heated gas in 32-bit numbers with the heat's message ("heat between the phases ... 32-bit") |
| *The final wording of the refusals (tenth slice).* `eulerian_gpu_blockers.rs` (without a device) and, with one, `the_device_solver_refuses_what_it_does_not_have_by_name`, `the_device_refuses_the_other_turbulence_models_by_name`, `the_device_takes_the_break_up_and_coalescence_kernels_and_refuses_more_classes_than_it_carries_by_name` and `heat_between_the_phases_in_32_bit_numbers_is_refused_by_name` | every entry says what the case has and, in brackets, the setting to change and what to put there, in plain words and with no work package in it; what stays on the CPU by design says "stays on the CPU: ..." (periodic faces or interfaces, every turbulence model but k-ω SST with its label, the curvature correction, the quadratic constitutive relation and rough walls of the SST: one entry each, the quadratic constitutive relation now with a check of its own); the limits are named with the limit (64 size classes, 40 with a kernel); the texts are in the `gpu` module's documentation ("The benchmark and the final wording of the refusals"); no tolerance was changed and the CPU's results are untouched (`runs_without_the_new_options_are_unchanged_bit_for_bit`) |
| *The benchmark example (tenth slice), on the software device.* `cargo run --release -p fluidcraft-fv --features gpu --example gpu_eulerian_bench` (lavapipe: the times mean nothing, the agreement is the point) on 16 x 16 x 32 cells, every option once, 2 steps against the CPU's, 64-bit numbers unless said | the differences of the volume fraction, the continuous velocity, the dispersed velocity and the pressure, of the largest value: laminar 1.0e-14, 4.0e-13, 1.2e-14, 1.1e-13; `--sst` 3.9e-12, 1.5e-11, 1.8e-13, 4.0e-13 (mixed 3.9e-12, 1.5e-11, 1.9e-13, 5.1e-13; 32-bit 8.8e-7, 1.0e-5, 3.8e-7, 9.2e-7); `--sst --classes 6 --kernels turbulent` 3.9e-12, 1.5e-11, 2.5e-13, 4.1e-13; `--classes 6` (constant kernels) 1.2e-14, 2.8e-13, 9.2e-15, 1.1e-13; `--heat` 1.6e-14, 5.8e-13, 2.0e-14, 1.8e-13 (mixed 1.1e-14, 3.7e-13, 1.7e-14, 1.3e-13; 32-bit refused by name, the text printed in full); `--gas --classes 4` 9.2e-14, 3.2e-12, 8.6e-14, 5.2e-13; everything on (`--heat --gas --sst --classes 4 --kernels turbulent --dt 0.005`) 9.5e-14, 3.6e-12, 1.4e-13, 2.2e-13 (mixed 7.7e-14, 4.7e-12, 1.6e-13, 2.3e-13; 32-bit refused by name); `--no-f64 --f32` laminar after one step 9.7e-7, 1.0e-5, 4.0e-7, 8.6e-7; submissions and read-backs per step 7.0 and 7.0 laminar, 8.0 and 8.0 with SST or with heat, 9.0 and 9.0 with both and the gas; `--cpu-steps 0 --steps 3 --gas --run 0.5` 46 steps after the 4 timed ones, the gas mass imbalance 1.0e-14 of the gas at the worst, 85 to 93 pressure iterations a step, no fallback and nothing unconverged; `--n 130 130 130` refused by name (the face vectors take 152 MiB, over the 128 MiB a shader binds in one buffer); an unknown option panics with a hint and `--classes 70` is the case file's refusal |
| The same example at 64 x 64 x 128 = 524 288 cells, laminar, 64-bit numbers, 2 steps, `--profile` (lavapipe, on a machine busy with other jobs) | the fields after 2 steps within 6.4e-12 (volume fraction), 2.8e-11, 8.7e-13 and 4.5e-12 of the CPU's; 7.0 submissions and 7.0 read-backs and 19 854 dispatches a step (the first step 23, 22 and 28 912); 297 pressure iterations in 3 solves, no fallback; 795.7 MiB of buffers the library can name (1.59 kB a cell: geometry 137.4, mesh 51.7, flow state 151.0, 35 work arrays 350.7, multigrid 104.9), the largest 36.5 MiB (the face area vectors, 28.5 percent of the 128 MiB of a Direct3D 12 driver); the CPU 18.4 s a step and the device 51.7 s a step (the software device: not a speed), its pressure solves 97 percent of the profiled step; the process held 2.2 GB of host memory at its peak |
| *The benchmark example (tenth slice), on the card: the agreement.* The example on an NVIDIA GeForce RTX 4070 Ti (12 GB) through Direct3D 12 and Mesa's Dozen Vulkan layer 25.2.8 in WSL2 (the first line of each run names the card, with 64-bit floats in shaders and no software-device line), commit 62578cc, 2026-12-18, by hand from the recipe `eulerian-bench-pc.md` (one process at a time), 2 steps against the CPU's 64-bit run at 524 288 cells (laminar, `--sst`, `--sst --classes 10 --kernels turbulent`, the same with `--heat`, `--gas`, `--gas --sst`) and at 1 474 560 cells (`--sst --classes 10 --kernels turbulent`, `--gas --sst`) | the differences of the volume fraction, the continuous velocity, the dispersed velocity and the pressure, of the largest value: 64-bit 3.6e-13 to 4.2e-11, 1.0e-11 to 2.7e-10, 4.8e-13 to 7.5e-12 and 1.1e-12 to 2.7e-11; the mixed pressure solve 3.1e-13 to 4.2e-11, 9.6e-12 to 2.8e-10, 4.3e-13 to 7.8e-12 and 9.5e-13 to 2.6e-11; 32-bit (not with heat, refused by name; none at 1.47 M cells with the classes) 6.2e-6 to 1.2e-5, 5.8e-5 to 1.2e-4, 1.8e-6 to 4.9e-6 and 5.6e-6 to 2.0e-5; the check run at 8192 cells (64-bit 1.1e-14, 5.0e-13, 1.8e-14, 2.6e-13; 32-bit 8.4e-7, 7.5e-6, 4.1e-7, 2.6e-6); no fallback of the pressure solve and nothing unconverged in any row |
| *The same, the speed.* The rows of the device alone (`--cpu-steps 0 --steps 20`, 10 at 1.47 M cells), the mean time of a step against the CPU's second step (the CPU's 32 threads at low priority; its first step, 35 to 78 percent dearer, carries the solvers' set-up and the starting projection, and the example's "CPU row" is the mean of the two, which would make every multiple 17 to 39 percent higher) | milliseconds a step (million cell-steps a second; times the CPU's step), 64-bit / mixed pressure solve / 32-bit: laminar 781 (0.67; 10.9) / 621 (0.84; 13.7) / 270 (1.95; 31.6) against a CPU step of 8.5 s; SST 854 / 699 / 283 against 9.0 s; SST with ten size classes that break up and coalesce 971 / 789 / 280 against 9.0 s; the same with heat 1021 / 830 / refused against 13.1 s; gas that expands 756 / 587 / 221 against 9.4 s; gas with SST 732 / 543 / 231 against 8.0 s; at 1.47 M cells SST with ten classes 2380 / 2050 / no row against 24.8 s and gas with SST 1651 / 1286 / 536 against 15.3 s. **9 to 13 times the CPU in 64-bit numbers, 11 to 16 with the mixed solve, 28 to 42 in 32-bit ones**; 32-bit 2.9 to 3.5 times faster than 64-bit and 2.3 to 2.8 times faster than the mixed solve; the mixed solve 1.16 to 1.35 times faster than 64-bit; the cell rate 8 to 25 percent higher at 1.47 M cells; the same row in the run that had the CPU's case in memory too from 5 percent faster to 18 percent slower; the slowest timed step of a row 16 to 64 percent above the fastest; the set-up of a row 1.6 to 5.6 s and its first step 1.4 to 7.9 s |
| *The same, where a step goes.* `--profile` (every phase waited for), 64-bit numbers, and the host's counts | the pressure solve is 94 percent of the laminar step (602 of 637 ms; the mixed solve 522 ms, 32-bit numbers 216 ms), 92 percent with SST (671 of 729 ms), 91 to 93 percent with the gas, 79 percent with ten classes that break up and coalesce (820 of 1038 ms; the population balance 165 ms, 16 percent, and 10 ms in 32-bit numbers), 75 percent with heat as well (725 of 963 ms; the heat's phase 12 ms), and at 1.47 M cells 75 percent with the classes (1771 of 2369 ms, the population balance 471 ms) and 91 percent with the gas and SST (1359 of 1489 ms); 7 submissions and about 17 800 dispatches a step with 266 multigrid iterations in the three pressure solves (laminar, 64-bit); 795.7 MiB of buffers the library can name in 64-bit numbers (453 MiB in 32-bit ones) and at most 4.7 GB (0.5 M cells) and 8.6 GB (1.47 M cells) of the card's 12 in `nvidia-smi`, of which the desktop held 3.4 GB before any run |
| *The same, the tests.* The nine test files `fv/tests/gpu_eulerian*.rs` on the card (the same machine and commit, one process, `--test-threads=1`, no test skipped), 64-bit and 32-bit tests alike | **118 tests passed in seven files** (`gpu_eulerian` 14 in 79 s, `_open` 14 in 140 s, `_f32` 19 in 417 s, `_forces` 10 in 482 s, `_gas` 29 in 766 s, `_heat` 17 in 109 s, `_turb` 15 in 207 s); no 64-bit test failed; **three 32-bit assertions failed, all of them an assumption about rounding that the software device happened to meet:** `gpu_eulerian_pop` `the_population_adds_dispatches_...` and `gpu_eulerian_popsrc` `the_sources_add_dispatches_...` took a column with and without the population (or the sources, the same flow to round-off) to need the same pressure iterations in 32-bit numbers (the card: 37 against 36 in 8 steps, one iteration is 9 dispatches: 169 more dispatches where 160 were counted), and `the_cells_that_disagree_in_32_bit_numbers_...` took the host's own 32-bit arithmetic to be within a factor of three of the device (3.08 in cell 158: 3.8e-4 against 1.2e-4 from the 64-bit result, the device the closer). The tests were changed (the dispatches are counted step by step in the steps whose solves were the same in both cases, at least half of the 32-bit steps and all of the 64-bit ones; the factor is ten) and pass on the software device (18 and 25 tests) **and on the card again (2026-12-19, the same machine, one process, `--test-threads=1`, no test skipped): `gpu_eulerian_pop` 18 passed in 131 s, `gpu_eulerian_popsrc` 25 passed in 244 s**; the steps whose solves were the same in both cases: 6 of 8 in the 32-bit laminar column (step 5 took 20 pressure iterations in one case and 19 in the other, and the step after it is left out too), 8 of 8 in the 32-bit SST column and in all 64-bit columns; the 13 cells above 1e-4 in 32-bit numbers: the host's arithmetic within a factor of 3.79 of the device (3.08 on the first run) |

The differences that grow with the steps are those of the linear solves: the CPU's conjugate gradients stop at an absolute residual of
1e-12 and the device's multigrid-preconditioned ones reach 1e-15 or less where the pressure matrix is small (a hierarchy of one level
is a direct solve; the open-boundary cases of 128 to 256 cells and the 2000-cell columns use the cycle). What stays on the CPU, refused by name in
plain words by `TwoFluid::gpu_blockers` and tested (`fv/tests/eulerian_gpu_blockers.rs` without a device,
`the_device_solver_refuses_what_it_does_not_have_by_name` and `the_device_refuses_the_other_turbulence_models_by_name` with one): any
turbulence model of the continuous phase other than k-ω SST (the k-ε family, Wilcox's k-ω, the detached-eddy and large-eddy variants) and the
curvature correction, the quadratic constitutive relation and rough walls of the SST, more than 64 size classes of a population balance and,
with a break-up or coalescence kernel, more than 40 (its size classes, their transport with the dispersed phase and the Sauter diameter in the
forces are on the device since the sixth slice and the kernels since the seventh; `TwoFluid::gpu_blockers` names the two limits in
`eulerian_gpu_blockers.rs`), heat between the
phases in 32-bit numbers (the device has it since the eighth slice in 64-bit numbers and with the mixed solve: the thermal conditions of the case that do not fit are
named by `gpu_blockers`, the precision by `GpuTwoFluid::new`; gas expansion is on the device since the ninth slice, with heat in 64-bit numbers and the mixed solve, without heat in 32-bit numbers too), periodic faces and interfaces (32-bit numbers and the mixed-precision pressure solve are accepted since the fifth slice;
`the_device_solver_refuses_what_it_does_not_have_by_name` now checks that they are, and refuses a stopping rule that cannot stop a solve). (A case with the lift force
or the wall lubrication is accepted with k-ω SST, and refused all the same with a k-ε model: `the_lift_force_and_wall_lubrication_are_on_the_device_with_sst_and_k_epsilon_is_refused`.)
The output fields `to_host` fills are those of the case's list (the velocities, the pressure, the two fractions, the slip velocity, the
interphase drag force and the mixture density, and with turbulence the turbulent viscosity, the kinetic energy and the bubble-induced
viscosity, the classes of a population balance with the Sauter diameter and interfacial area that follow from them, with heat the temperatures of both phases and the interphase heat, and with gas that expands the gas's density), and the pressure force on the walls is formed
on the host from the pressure. (The level flux
of a degassing surface over a gas that expands, with the expansion in it, is on the device since the ninth slice.)
Where the pressure solve falls back from the multigrid cycle to Jacobi after a block of iterations of a corrector has run, the outlets'
weighting of the phases can be formed from the fluxes the failed attempt left, not the last correction's (the assembly runs again on the
retry): a case the tests do not reach, and the same holds for the rungs of the ladder of the fifth slice (its tests run closed beds, which have
no outlet to weight). The flag of the sources (the seventh slice) has the same gap: no test provokes a refusal after the assembly has run, so the flag is tested by queueing the
plan twice (its row in the seventh slice's table). The CPU's results are
unchanged, bit for bit (`runs_without_the_new_options_are_unchanged_bit_for_bit`). Which precision each class of case may use (32-bit, mixed
or 64-bit: dilute columns, SST columns, lateral forces and dispersion, packed sand) is decided in the model's document
([docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md), "On the GPU") from the rows above; the packed bed's relative
pressure rule (9.2e-2 away) and the unstable plumes' growth of differences (about tenfold in 20 steps) are the limits. **Not measured:** the speed on other cards and on a native Windows or Linux Vulkan driver (the card rows of the tenth slice are one RTX 4070 Ti through Direct3D 12 and Mesa's Dozen layer in WSL2), the memory a card really takes beyond the largest `nvidia-smi` figures of those runs (4.7 GB at 0.5 M cells and 8.6 GB at 1.47 M, with the desktop's 3.4 GB in them; the example adds up the buffers the library can name: a lower bound), the time and memory of 64 classes on a large mesh and of the
sources' private memory per cell on a card (12 kB a thread at 40 classes in 64-bit numbers; the card ran ten classes), 32-bit numbers at 1.47 M cells with the classes (no row was made), runs of the population longer than 30 steps, runs with heat compared with the CPU's beyond 2 steps on meshes of more than 4900 cells (the card compared 524 288 cells after 2 steps; one stage is measured on 4900 cells) and runs of more than 30 steps in 64-bit numbers (the card ran at most 21).

## Rotating parts

Four laminar flows round walls and bodies that turn, against published calculations ([a cylinder in a
stream](#rotating-parts-a-cylinder-that-turns-in-a-stream), [elliptic cylinders in a
stream](#rotating-parts-elliptic-cylinders-that-turn-in-a-stream), [a wheel on the
ground](#rotating-parts-a-wheel-that-rolls-along-the-ground) and [a shaft in its
casing](#rotating-parts-taylors-vortices-between-a-shaft-and-its-casing)), and eleven cases against measurements:
a disk in a casing, a paddle in thick liquids, a stirred tank with
baffles and one without, a ship propeller, an axial fan, a turbine of three blade rows, a wind
turbine with its blades in the grid, as a disk of force and as three lines of force, and a Savonius wind
turbine, which the wind goes across. In the eleven the parts stand in
a rotating zone (frozen rotor: a steady flow in a frame that turns with them) or turn as walls. One
of the stirrers also turns past its baffles on a sliding mesh, and so does the Savonius turbine in the wind. All but the
laminar paddle are run with k-ω SST on grids of their own, hexahedral and down to the wall where there are walls
(the Savonius turbine's has polygons, and wall functions), and mostly one blade or half a tank between
rotational periodic sides, so that what is tested is the solver and not the automated mesher. They were
run with FluidCraft 0.14.0; the three blade rows, the disk of force, the tank with its surface free and the
frozen rotor that the turning stirrer starts from need what is corrected since, and the paddle and the
Savonius turbine were run with it. Each has a coarse grid among
the ordinary tests (the lines of force only a smoke test), and finer ones behind `--tier standard` and
`--tier full`.

| Case | Quantity | Cells | FluidCraft | Measured | Difference |
|---|---|---|---|---|---|
| Enclosed disk, Re 1e6 to 1e7, four gaps | moment coefficient | 6784 to 8576 | | | −1.4 to +7.2 % |
| Stirred tank, blades t/D 0.034, 0.020, 0.008 | power number | 84 170 to 91 670 | 4.67, 5.07, 5.08 | 4.53, 5.27, 5.95 | +3, −4, −15 % |
| Its middle blades turning past the baffles (sliding mesh) | power number | 146 900 | 5.14 | 5.27 | −2 % |
| Tank without baffles, 400 turns a minute | power number on the tank | 61 572 | 0.97 | 0.90 | +8 % |
| Propeller P4119, J 0.833 | thrust, torque (K_T, 10 K_Q) | 217 152 | 0.142, 0.284 | 0.146, 0.280 | −2, +1 % |
| Fan FAN-01, 1.40 m³/s | pressure rise, shaft power | 119 884 | 136 Pa, 337 W | 126 Pa, 333 W | +8, +1 % |
| The same on the finest grid | the same | 354 752 | 133 Pa, 332 W | 126 Pa, 333 W | +5, 0 % |
| Its eight flows from 1.19 to 1.91 m³/s | the same | 119 884 | | | −19 to +21 %, +1 to +8 % |
| Wind turbine NTNU T1, tip speed ratio 6 | power, thrust (C_P, C_T) | 155 756 | 0.464, 0.783 | 0.462, 0.811 | 0, −3 % |
| The same turbine as a disk on its blade elements | the same | 180 810 | 0.484, 0.819 | 0.462, 0.811 | +5, +1 % |
| The same as three turning lines of force | the same | 346 320 | 0.506, 0.751 | 0.462, 0.811 | +10, −7 % |
| Turbine of three blade rows (UTRC), C_x/U_m 0.78 | force round the axis on each row | 237 636 | 1.90, 2.42, 2.09 | 1.98, 2.34, 2.05 | −4, +4, +2 % |

The last column is the difference that is left after grid and model together. The sections below
take the two apart where runs on several grids allow it.

0.13.0 does not turn everything that has a direction with the velocity between rotational periodic
sides, the force of a rotating zone among others, so a small false flow goes through those sides. At
the design points it gives the same as here within 1.5 %, on the grids of this table, but for the
fan's rise on the finest grid: 137 Pa, from a shorter run. The wind turbine's C_P comes out 0.01
lower with it at the ratios 8 and 10, and on a coarser grid it matters more ([wind
turbine](#rotating-parts-a-model-wind-turbine-with-its-blades-in-the-grid-ntnu-t1)).

![Rotating parts, measured and computed](results/rotating.png)

(`python3 scripts/plot_rotating.py` draws it from `results/rotating.csv`.)

### Rotating parts: a disk in a closed casing (Daily & Nece)

A disk of radius a turns in a closed cylindrical casing with a gap s on each side. J. W. Daily and
R. E. Nece, *Journal of Basic Engineering* 82, 217–230 (1960), measured its torque for four gaps and
Re = ω a²/ν from 1e3 to 1e7 and fitted the moment coefficient C_M = 2 T/(ρ ω² a⁵) with one law in
each of four regimes, which open sources quote ([report](https://core.ac.uk/download/159151628.pdf),
[Poncet et al. 2005](https://arxiv.org/pdf/1305.2882)). Case files:
[`validation/fv-rotating-disk-enclosed/`](validation/fv-rotating-disk-enclosed/), test
`fv/tests/rotating_disk_enclosed.rs`. One face of the disk and half its rim are run as a wedge of
4°.

Difference from the measured law in per cent, k-ω SST, first cells at y+ 1, 6784 cells (8576 from Re
3e6):

| Gap s/a | Re 1e5 | 3e5 | 1e6 | 3e6 | 1e7 |
|---|---|---|---|---|---|
| 0.0255 | +10.8 | +1.6 | +1.4 | +5.3 | +7.2 |
| 0.0637 | +9.1 | +8.8 | +2.2 | +1.2 | +2.6 |
| 0.115 | +5.7 | +6.6 | +0.4 | −0.4 | +1.0 |
| 0.217 | +3.2 | +5.3 | −0.4 | −1.4 | +0.1 |

Laminar, 4400 cells:

| Gap s/a | Re 1e3 | 1e4 | 1e5 |
|---|---|---|---|
| 0.0255 | +2.9 | +12.8 | +4.6 |
| 0.0637 | +15.7 | +1.1 | +5.2 |
| 0.115 | −5.5 | +0.1 | +8.3 \* |
| 0.217 | −2.1 | −0.5 | +4.6 \* |

\* Never at rest: the mean over the second half of the run, in which the disk's torque swings by ±2
% (gap 0.115) and ±6 % (gap 0.217), and the casing takes up 4 and 7 % less than the disk gives.

At Re 1e6 and above the torque is within −1.4 and +7.2 % for all four gaps. At Re 1e5 the measured
flow is still laminar and k-ω SST is not. The two largest laminar differences stand at the borders
between two regimes, where the measurements' laws have a corner and the flow has not. At Re 1e6 and
the gap 0.115 the torque moves by +0.4 % with half the cells each way (1696) and by −0.1 % with
twice as many (27 136), where the casing takes up 97 % of the disk's torque after 12 000 iterations.
The torque is the same to 0.02 % from a disk that turns as a wall and from one that stands in a
rotating zone. Status: validated from Re 1e6 to 1e7 with k-ω SST, and in laminar flow away from the
regimes' borders.

### Rotating parts: a stirred tank (Rushton turbine)

Six flat blades on a disk turn in a tank with four baffles. The power number N_P = P/(ρ N³ D⁵) of
this turbine hangs on how thick its blades are, which is why published values run from 4.5 to 6: K.
Rutherford and others, *Trans. IChemE* 74 A, 369–378 (1996), measured N_P = 6.405 − 55.673 t/D for
t/D from 0.0082 to 0.034 (quoted by
[Gimbun et al. 2012](https://sites.ualberta.ca/~jos/pbl/jolius_cproof.pdf)). Case files:
[`validation/fv-stirred-tank-rushton/`](validation/fv-stirred-tank-rushton/), test
`fv/tests/stirred_tank.rs`: half the tank, three blades and two baffles, water at Re 29 000, on
hexahedra that follow the flat sides of the blades.

| t/D | N_P, measured (the fit) | 84 000 to 92 000 cells | | 388 000 to 441 000 cells | |
|---|---|---|---|---|---|
| 0.0082 | 5.95 | 5.08 | −15 % | 5.51 | −7 % |
| 0.0204 | 5.27 | 5.07 | −4 % | 4.97 | −6 % |
| 0.0337 | 4.53 | 4.67 | +3 % | 4.64 | +2 % |

The thinner the blades, the more power the turbine takes in the runs too, but by 9 % and 19 % on the
two grids from the thickest to the thinnest where the fit has 31 %. The middle blades come out at
5.07, next to the 4.99 that Gimbun and others interpolate between the measurements themselves. On
the coarser grid a blade is two cells thick, and four on the finer one. The flow does not come quite
to rest: tank and baffles take up the turbine's torque within 2 to 7 %, and in long runs the power
number swings by up to 2 % about its mean. The numbers here are means over 200 iterations in which
it stood still within half a per cent, after 450 to 2000 of them.

Two runs turn the turbine past the baffles (a sliding mesh, 1° a step): the whole tank with the middle
blades, for five revolutions from the flow of a frozen rotor:

| Cells, the whole tank | N_P, frozen rotor, steady | | Frozen rotor, in time | Turning, the fifth revolution | |
|---|---|---|---|---|---|
| 51 128 | 4.38 | −17 % | 4.51 | 4.57 | −13 % |
| 146 900 | 4.99 | −5 % | 5.09 | 5.14 | −2 % |

The turning itself does little to the power: the turbine takes 1.2 % more on the coarser grid and
1.1 % more on the finer one than the same rotor standing still, both stepped in time. The steps in
time do more. A steady run of the frozen rotor takes 3 and 2 % less power than one in time, since it
smooths the pressure from cell to cell more ([known limits](docs/known-limits.md)). With the turbine
turning, the power is 13 % under the fit on 51 000 cells and 2 % under it on 147 000. From the
second turn on it stands still within 0.2 %. In the fifth, tank and baffles take up 0.8 % and 2.8 %
more torque than the turbine gives. The turbine pumps 0.66 and 0.73 N D³ out between the edges of
its blades, where 0.69 to 0.79 have been measured.

The largest mean radial speed of the stream that leaves the blades, over the speed of their tips,
against laser-Doppler measurements beside such a turbine ([Kysela et al. 2014, table
1](https://www.czasopisma.pan.pl//Content/84939/PDF/10-paper-Kysela.pdf)):

| Radius over that of the tips | 51 128 cells | 146 900 cells | | Measured |
|---|---|---|---|---|
| 1.1 | 0.75 | 0.80 | −13 % | 0.91 |
| 1.2 | 0.74 | 0.81 | −9 % | 0.90 |
| 1.4 | 0.67 | 0.72 | −2 % | 0.74 |
| 1.8 | 0.55 | 0.62 | +12 % | 0.56 |
| 2.0 | 0.52 | 0.57 | +14 % | 0.50 |
| 2.2 | 0.48 | 0.54 | +19 % | 0.45 |

On the finer grid the stream leaves the blades 13 % slower than Kysela and others measured, but
within the 0.69 to 0.87 that others did, and it loses less speed on its way out, so that it is 19 %
too fast at 2.2 times the radius of the tips. That fits with the too weak turbulence that RANS
models have in this stream. The mixing plane is not run yet. Status: partial.

### Rotating parts: a tank without baffles

Without baffles nothing stops the water from going round with the turbine. It turns almost as one body
near the shaft and slower outside, the turbine takes a fifth of the power it takes in a baffled tank, and
the surface sinks to a deep vortex in the middle. How deep, and how much power, is settled by the
turbulence between the fast water and the slow. The water's angular momentum grows outwards there, which
damps the eddies, and a turbulence model that does not feel curved streamlines passes on far too much.

Scargiali and others in Palermo measured the torque on a tank of 190 mm with a Rushton turbine of 65 mm:
N_P = 19.5 Re^−0.3 as long as the vortex does not reach the blades
([quoted by Schembri et al. 2025](https://iris.unipa.it/retrieve/c7387aca-9e40-4c3b-91db-9214087171e0/Schembri_CES_2025.pdf)).
They saw it reach them at about 550 rpm in water ([2013](https://www.aidic.it/cet/13/32/248.pdf)). Case
files: [`validation/vof-stirred-tank-vortex/`](validation/vof-stirred-tank-vortex/), test
`fv/tests/unbaffled_tank.rs`: a sixth of the tank between rotational periodic sides, a small rotating zone
round the blades, and a flat lid without friction for the surface. The pressure on the lid says how high
the water would stand. One run has the surface itself, by the free-surface solver on the whole tank.

k-ω SST with the curvature correction, the solver of 0.14.0. N_P from the torque on the turbine with its
shaft, and from the torque on the tank, which is what was measured:

| Turns a minute | Cells | N_P, turbine | N_P, tank | measured | | Water at the shaft, at the wall, mm | Blades reached at, turns a minute |
|---|---|---|---|---|---|---|---|
| 200 | 61 572 | 1.352 | 1.152 | 1.110 | +4 % | −18, +2 | 529 |
| 300 | 61 572 | 1.224 | 1.038 | 0.983 | +6 % | −43, +5 | 514 |
| 400 | 61 572 | 1.154 | 0.973 | 0.902 | +8 % | −79, +9 | 506 |
| 500 | 61 572 | 1.105 | 0.931 | 0.843 | +10 % | −126, +14 | 501 |
| 400 | 26 392 | 1.185 | 0.961 | 0.902 | +7 % | −69, +8 | 541 |
| 400 | 189 243 | 1.235 | 1.006 | 0.902 | +11 % | −80, +9 | 505 |
| measured | | | | | | | about 550 |

The tank takes up 4 to 11 % more than the measured power, and the power number falls with the speed
as it should, a little more slowly. The vortex would reach the blades at 501 to 541 turns a minute
where it was seen to at about 550, which is up to a fifth too deep at a given speed. With the
surface free, on the whole tank, the flow starts as the lid left it, with 0.96 on the tank and the
water 69 mm under the still level at the shaft. Within half a second, three turns and a third, the
tank's power rises to 1.03 and the vortex stands at 66 mm; the means over the last 0.2 s are 1.02,
14 % over the measured power, and 67 mm, with which it would reach the blades at 551 turns a minute.
The power rises because the free-surface solver has the half of the turbulent stress that the solver
for one fluid leaves out: with that half put in, the solver for one fluid goes to 1.02 under the lid in
the same time, and to 0.97 without it, and the water stands 68 and 70 mm under the still level there.
Up to 0.14.0 the vortex went flat, to 61 mm, since the solver took all of the way between a full and an
empty cell for air ("The face between water and air" above): a vortex without friction on the same grid,
which should stand still at 60.2 mm, went to 57.5 mm, and stands at 59.8 mm now. The swirl as a whole
takes some fifteen seconds to change, so this run does not show where it ends.

Once the water is at rest in the turbine's frame the two torques are equal, but the turbine gives
off 17 to 23 % more than the tank takes up. The solver for one fluid leaves out the half of the
turbulent stress that comes from the transposed velocity gradient, so water that turns with an
uneven eddy viscosity feels a torque that is not there. A trial with that half in, on 26 392 cells, had
the two 15 % apart instead of 23 %, and the vortex as deep. The runs had not quite come to rest either:
over the last quarter of their iterations, which the numbers are means of, the turbine's power number
fell by 3 to 8 % and the tank's moved by less than 2 %. Judge the power of such a tank by the torque on
its wall.

The curvature correction is needed here. Without it the turbine takes 2.17 on 26 392 cells, 2.4 times the
measured, and the water at the shaft stands 34 mm under the still level instead of 69. The EARSM and the
Reynolds stress model do not make up for it, since they do not take the turning of the zone's frame yet:
tried on 21 000 cells they give 2.6 and 2.2. Status: partial.

### Rotating parts: a paddle in thick liquids

Two flat blades on a shaft stir a round tank without baffles, in a liquid as thick as syrup and in two that are ten and a hundred times thinner. Thick liquid takes the power that friction
asks for, and the power number falls as one over the Reynolds number; the thinner it is, the more of the power goes into throwing it outwards and round the tank. Kamei and others (1995) made a
formula for that from measurements with paddles of many sizes, from thick to thin liquids ([Kato and others 2009](https://nitech.repo.nii.ac.jp/record/5419/files/Kato_2009_JChemEngJPN_1.pdf), table 1),
and Hiraoka and others one for the thickest liquids alone, from the measurements of Nagata and others with paddles of two blades ([Hiraoka and others 1974](https://nitech.repo.nii.ac.jp/record/1893/files/bnit1975_239.pdf), eq. 9).
Here the paddle is half as wide as the tank and a tenth of it high. Case files: [`validation/fv-stirred-tank-paddle/`](validation/fv-stirred-tank-paddle/), test
`fv/tests/stirring_paddle.rs`: half of the tank, cut through the blades and joined as a rotational periodic pair, laminar and steady in the frame that turns with the paddle.

The power number N_P = P/(ρN³d⁵) of blades and shaft, with what it is off the formula of Kamei and others:

| Re = ρNd²/μ | 15 818 cells | 45 888 cells | 125 460 cells | Kamei and others | Hiraoka and others |
|---|---|---|---|---|---|
| 1 | 31.8 (−13 %) | 32.5 (−11 %) | 32.9 (−10 %) | 36.4 | 31.1 |
| 10 | 3.89 (−12 %) | 3.97 (−11 %) | 4.02 (−9 %) | 4.45 | |
| 100 | 1.86 (+8 %) | 1.83 (+6 %) |  | 1.73 | |

In the thickest liquid the calculation lies between the two formulas, which are 15 % apart. From Re 1 to Re 10, where the liquid begins to be thrown outwards, the first has N_P Re rise by 22 %, and so has the calculation.
At Re 100, where most of the power goes into that flow, it is 6 to 8 % over the formula. The three grids point to about 33.6 at Re 1 and 4.1 at Re 10 for endlessly fine cells: 7 to 8 % under the formula of Kamei and others, and at Re 1 8 % over that of Hiraoka and others. The blades have no thickness and end in sharp edges, where the friction grows without bound, so finer cells still add a little:
3 mm instead of 6 mm at the edges alone 1 %. The tank's wall and bottom take up 2 to 6 % less than blades and shaft put in.

A steady run's answer hangs a little on how hard its iterations are damped, on cells of this size: with a momentum relaxation of 0.9 instead of the usual 0.6 the power is 3.3 to 3.6 % lower on
15 818 cells, 2.4 to 2.5 % on 45 888 and 1.7 % on 125 460 (Re 1). Status: partial.

### Rotating parts: a ship propeller in open water (DTMB P4119)

Three blades without skew or rake, D = 0.3048 m, the usual first test of a propeller calculation.
Thrust and torque coefficients K_T and K_Q against the advance ratio J = V/(n D) were measured at
the David Taylor Model Basin and later elsewhere
([Jessup et al. 1984 and Jessup 1989, table 3](https://arxiv.org/pdf/2104.13363),
[Haimov et al. 2007, table 7](https://alichamkha.net/wp-content/uploads/2023/03/817.pdf)). Case
files: [`validation/fv-propeller-p4119/`](validation/fv-propeller-p4119/), test
`fv/tests/propeller_open_water.rs`: one blade between rotational periodic sides, in water at 10
revolutions a second, cut off at 99 % of the radius.

k-ω SST, 217 152 cells:

| J | K_T | measured | | 10 K_Q | measured | |
|---|---|---|---|---|---|---|
| 0.5 | 0.295 | 0.285 | +3 % | 0.480 | 0.479 | 0 % |
| 0.833 | 0.142 | 0.146 | −2 % | 0.284 | 0.280 | +1 % |
| 0.889 | 0.118 | 0.130 | −10 % | 0.248 | 0.266 | −7 % |
| 1.1 | 0.024 | 0.031 | −23 % | 0.100 | 0.105 | −4 % |

At the design point (J = 0.833) the thrust is 2 % under and the torque 1 % over the measurement made
at the same Reynolds number. What is left there is the model and not the grid: a published study of
the same propeller with the same model in the program ReFRESCO ([Baltazar, Melo and Rijpkema
2019](https://www.slideshare.net/JoaoBaltazar2/analysis-of-the-blade-boundarylayer-flow-of-a-marine-propeller-with-ranse),
slide 21) ends near the same numbers on 37.6 million cells, 0.6 % from FluidCraft's in thrust and
2.1 % in torque.

| J = 0.833, k-ω SST | Cells | K_T | 10 K_Q |
|---|---|---|---|
| FluidCraft | 15 608 | 0.1445 | 0.2980 |
| | 74 324 | 0.1402 | 0.2820 |
| | 217 152 | 0.1425 | 0.2836 |
| ReFRESCO | 900 000 | 0.1430 | 0.2818 |
| | 37 600 000 | 0.1416 | 0.2779 |
| Measured, Re 7.7e5 | | 0.146 | 0.280 |
| Measured, Re 5.6e5 | | 0.150 | 0.285 |

With the transition equation (k-ω SST + γ) FluidCraft gives 0.148 and 0.274 on 74 324 cells, for
0.140 and 0.282 without it, and ReFRESCO with its transition model 0.145 and 0.272, for 0.142 and
0.278: the laminar part of the blade's boundary layer lifts the thrust and lowers the torque in
both.

The point at J = 0.889 lies above a curve through the other measured ones: the parabola through them
has 0.122 and 0.244 there, and the run is 4 % under and 1 % over that. At J = 1.1 the blades
carry a fifth of the design's thrust, and 23 % of that is 0.007 in K_T, or what 0.016 in J makes. An
outer wall at eight radii in place of four moves the thrust by 0.3 % (28 128 and 31 824 cells).
Status: partial, for the thrust above the design point.

### Rotating parts: an axial fan in its duct (FAN-01)

Nine blades between a hub of 248 mm and a tip circle of 495 mm turn at 1486 rpm in a duct of 500 mm
with a bell mouth, the kind of fan that cools a radiator. The benchmark
([Krömer et al., data set, version 5](https://zenodo.org/records/20037409), CC BY 4.0;
[Schoder and Czwielong 2022](https://arxiv.org/abs/2211.12014)) has the CAD model, the
characteristic measured in an ISO 5801 test chamber, and velocities by laser Doppler in front of the
blades and behind them. Case files: [`validation/fv-fan-fan01/`](validation/fv-fan-fan01/), test
`fv/tests/ducted_fan.rs`: one blade in a sector of 40°, with the gap of 2.5 mm between its tip and
the duct in the grid, from a stream in front of the bell mouth to a room behind the diffuser.

k-ω SST, 119 884 cells, rise from the total pressure drawn in to the room's static pressure:

| Flow, m³/s | Rise, Pa | measured | | Power, W | measured | | Efficiency, % | measured |
|---|---|---|---|---|---|---|---|---|
| 1.19 | 166 | 138 | +21 % | 341 | 314 | +8 % | 58 | 52 |
| 1.31 | 150 | 134 | +13 % | 340 | 328 | +4 % | 58 | 53 |
| 1.36 | 142 | 130 | +9 % | 337 | 331 | +2 % | 57 | 53 |
| 1.40 | 136 | 126 | +8 % | 337 | 333 | +1 % | 57 | 53 |
| 1.45 | 132 | 121 | +10 % | 339 | 332 | +2 % | 57 | 53 |
| 1.49 | 133 | 116 | +15 % | 346 | 331 | +4 % | 58 | 52 |
| 1.70 | 95 | 86 | +11 % | 332 | 314 | +6 % | 49 | 47 |
| 1.91 | 34 | 43 | −19 % | 283 | 273 | +4 % | 23 | 30 |

From 1.19 to 1.70 m³/s the rise is 8 to 21 % too high, and at 1.91, near free delivery, 8 Pa (19 %)
too low. The power is 1 to 8 % too high throughout. At 1.36 and 1.45 m³/s the measured numbers are
read off between two points. Every run goes on until rise and power stand still within 0.5 % for 200
iterations, which takes 700 of them near free delivery and 1100 at 1.45 m³/s. At the design flow,
1.40 m³/s, the shaft takes 1 % more than measured and the pressure rises 8 % more, so the fan comes
out 4 points too efficient (57 % for 53 %). In [a study of the same
fan](https://acta-acustica.edpsciences.org/10.1051/aacus/2020021) with STAR-CCM+ (Schoder, Junger
and Kaltenbacher 2020, 6.8 to 41.5 million cells) steady RANS ended 8.3 % under the measured
efficiency and IDDES 3.4 % over it.

| 1.40 m³/s | Cells | Rise, Pa | Power, W | Efficiency, % |
|---|---|---|---|---|
| k-ω SST | 25 624 | 148 | 351 | 59 |
| | 45 264 | 141 | 344 | 57 |
| | 119 884 | 136 | 337 | 57 |
| | 354 752 | 133 | 332 | 56 |
| k-ω SST + γ | 119 884 | 132 | 335 | 55 |
| Measured | | 126 | 333 | 53 |

On the two finest grids the rise lies 3 Pa and the power 5 W apart; the two coarser ones give up to
14 Pa and 19 W more than the finest. A steady run smooths the pressure from cell to cell, the more
the larger the cells and the momentum relaxation ([known limits](docs/known-limits.md)). The finest
one takes its time: after 1400 iterations it still stands at 148 Pa and 350 W, and its numbers here
are from 3350. The blades were designed for 150 Pa at this flow, and the benchmark's authors put
what the measured fan lacks of it down to losses such as the flow over the tips ([Schoder and
Czwielong 2022](https://arxiv.org/abs/2211.12014)). On the finest grid the shaft gives 332 W, of
which 145 W do not become pressure; measured are 333 and 156 W. So the run loses too little. The
blades' chord Reynolds number is about 1.3e5, so a good part of their boundary layer is laminar, and
the transition equation (γ) brings rise and power nearer to the measurement.

The room behind the fan sets an end to how long a run can go on. Its open side lets air in with the
velocity of the cell beside it, so nothing out there stops the air from turning. When it has begun
to, the pressure beside the jet falls, and the rise goes up with the power as it was. On the two
finest grids here the pressure on the room's wall beside the jet is within 0.4 Pa of zero, on the
two coarser ones 0.5 and 3.3 Pa under it. Every run prints it.

From 1.36 to 1.45 m³/s the run's rise lies 4 to 6 Pa under a smooth curve through the other flows,
and so nearer to the measurement. There the air that leaks over the tips begins to come out in front
of the blades: just in front of the tips 1 % of the flow runs back at 1.49 m³/s, 6 % at 1.40, 11 %
at 1.31 and 16 % at 1.19. On the finest grid it is 4 % at 1.40 m³/s, and the rise 3 Pa lower, so
the dip is not the coarser grid's doing.

The leak through the gap at the tips is weaker than in the measurement. In front of the blades the
measured air turns against the rotation outside 66 % of the radius, by 2 m/s near the wall, and the
run's does not. In [a lattice Boltzmann study of the same fan](https://arxiv.org/html/2404.10634v1)
the vortices from the tips stay together until they meet the following blades, which a steady run of
one blade cannot have. Status: partial.

### Rotating parts: a model wind turbine with its blades in the grid (NTNU T1)

Three blades of the section S826, D = 0.944 m, in NTNU's wind tunnel in Trondheim at 11.5 m/s:
[Bartl and Sætran 2017](https://doi.org/10.5194/wes-2-55-2017) measured power and thrust of this
turbine (T1) alone, before a second one was set up behind it. Case files:
[`validation/fv-turbine-ntnu-t1/`](validation/fv-turbine-ntnu-t1/), test
`fv/tests/wind_turbine_blades.rs`: one blade between rotational periodic sides, with the tunnel's
cross-section round it as a circle, so that its blockage of 14 % is in the runs. Nacelle and tower
are not, and their drag is not in the measured thrust.

k-ω SST, 155 756 cells:

| Tip speed ratio | C_P | measured | | C_T | measured | |
|---|---|---|---|---|---|---|
| 4.5 | 0.422 | 0.445 | −5 % | 0.633 | 0.698 | −9 % |
| 6 | 0.464 | 0.462 | 0 % | 0.783 | 0.811 | −3 % |
| 8 | 0.387 | 0.397 | −3 % | 0.894 | 0.923 | −3 % |
| 10 | 0.154 | 0.195 | −21 % | 0.921 | 0.963 | −4 % |

At the design point (6) the power is within 1 % of the measurement and the thrust 3 % under it,
where the measurement itself is uncertain by 3 and 2 %. The five groups that predicted this test for
the paper spread from 0.428 to 0.470 in power and from 0.748 to 0.856 in thrust (its table 3). Two
of them took both from blades in the grid, as here: k-ω SST in ANSYS CFX (Łódź University of
Technology) gave 0.468 and 0.766, and an unsteady IDDES in STAR-CCM+ on 25 million cells (CD-adapco)
0.470 and 0.820.

| Cells at tip speed ratio 6 | C_P | C_T |
|---|---|---|
| 19 288 | 0.372 | 0.734 |
| 69 648 | 0.433 | 0.760 |
| 155 756 | 0.464 | 0.783 |
| 304 896 | 0.467 | 0.782 |
| Measured | 0.462 ± 3 % | 0.811 ± 2 % |

The power is the small difference between what lift and drag do to the torque, so it asks for more
cells than the thrust. From 155 756 to 304 896 cells it moves by 0.6 % and the thrust by 0.1 %, so
what is left there is not the grid's.

0.13.0 gives 0.392 and 0.759 on the coarsest grid. 5 % of that power comes from what it does not
turn between the periodic sides: all three blades on the same cells, without such sides, give 0.372
and 0.740 with it. That is corrected since: the sector now gives 0.372 and 0.734, and the three
blades 0.371 and 0.734. With 69 648 cells a blade it was 0.5 and 0.3 %.

Away from the design point the runs are −5 % in power and −9 % in thrust at the ratio 4.5, where the
blades begin to stall, −3 % and −3 % at 8, and −21 % and −4 % at 10. There the curve falls so
steeply that the 0.041 missing in C_P is 0.3 in the ratio. Status: partial, for the ends of the
curve.

### Rotating parts: the same wind turbine without its blades in the grid

The turbine T1 once more, now with no blade in the grid. The air is pushed with the force that the
section's lift and drag give at the flow found where the blade is: round the whole turn at once, as
a [disk](docs/models/propeller-disk.md#blade-elements) in a steady flow, or along three
[lines](docs/models/actuator-line.md) that turn in time. Case files:
[`validation/fv-blade-ntnu-bt1/`](validation/fv-blade-ntnu-bt1/) and
[`validation/fv-line-ntnu-bt1/`](validation/fv-line-ntnu-bt1/), test
`fv/tests/rotor_without_blades.rs`: the tunnel's own rectangle with walls that slide with the
stream, cubes of a twelfth of the radius round the disk and of an eighth or a sixteenth round the
lines. The section's lift and drag are measured as well ([Sarlak and others
2018](https://doi.org/10.3390/en11061418), at chord Reynolds numbers from 40 000 to 400 000), so
nothing is fitted to the rotor. k-ω SST, Prandtl's tip loss.

| Tip speed ratio | C_P, disk | C_P, lines | C_P, blades in the grid | measured |
|---|---|---|---|---|
| 4.5 | 0.458 (+3 %) | 0.446 (0 %) | 0.422 (−5 %) | 0.445 |
| 6 | 0.484 (+5 %) | 0.506 (+10 %) | 0.464 (0 %) | 0.462 |
| 8 | 0.419 (+6 %) | 0.488 (+23 %) | 0.387 (−3 %) | 0.397 |
| 10 | 0.247 (+27 %) |  | 0.154 (−21 %) | 0.195 |

| Tip speed ratio | C_T, disk | C_T, lines | C_T, blades in the grid | measured |
|---|---|---|---|---|
| 4.5 | 0.672 (−4 %) | 0.588 (−16 %) | 0.633 (−9 %) | 0.698 |
| 6 | 0.819 (+1 %) | 0.751 (−7 %) | 0.783 (−3 %) | 0.811 |
| 8 | 0.949 (+3 %) | 0.903 (−2 %) | 0.894 (−3 %) | 0.923 |
| 10 | 1.087 (+13 %) |  | 0.921 (−4 %) | 0.963 |

The disk is on 180 810 cells, the lines on 346 320 at 6 and 8 and on 67 620 at 4.5, and the blades
in the grid are those of the chapter above.

**The disk** takes 5 % more than the measured power at the design point, with 1 % more thrust, where
the measurement itself is uncertain by 3 and 2 %. At the ratios 4.5 and 8 it is 3 and 6 % over in
power and within 4 % in thrust. At 10 the blades would stop most of the stream, and what lift gives
and drag takes nearly cancel: there it takes 27 % too much, where the blades in the grid took 21 %
too little. The grid matters less than that:

| Cells at tip speed ratio 6 | Along the radius | C_P | C_T |
|---|---|---|---|
| 31 668 | 6 | 0.489 | 0.822 |
| 67 620 | 8 | 0.466 | 0.807 |
| 257 600 | 14 | 0.474 | 0.812 |
| 625 152 | 20 | 0.472 | 0.811 |
| Measured | | 0.462 ± 3 % | 0.811 ± 2 % |

In a tunnel four times as wide and as high the disk agrees within 4 % with the theory of rotors:
blade elements in 200 rings that each take their momentum from the stream, with the same sections
and tip loss. C_P and C_T are 0.407 and 0.638 against 0.394 and 0.627 at the ratio 4.5, 0.410 and
0.761 against 0.393 and 0.746 at 6. So the solver's part is right, and what is left against the
measurement comes from the sections' lift and drag and from what a disk leaves out. The real
tunnel's walls, round a rotor that fills 14 % of it, add 13 % to the power at 4.5 and 18 % at 6.

**The tips.** Up to 0.14.0 a disk's force was multiplied by Prandtl's factor. That loses the drag at
the tips and leaves the force in the direction of the disk's flow, and gave 8, 17 and 43 % too much
power at 6, 8 and 10, and 8 % too little thrust at 6. Now a blade near its tip meets more of what
its own lift induces, as Glauert meant the factor ([how it
works](docs/models/propeller-disk.md#blade-elements)).

**The lines** take too much: at the design point +18 % in power on 67 620 cells and +10 % on 346
320, and at 8 +39 and +23 %. At 4.5 the power is right and the thrust 16 % low. Their force is
spread over two cells, which is several times the chord near the tips, so the vortices that leave
the lines are as wide and slow the air at the tips too little ([Martínez-Tossas and others
2017](https://arxiv.org/pdf/1511.04117), [Meyer Forsting and others
2019](https://wes.copernicus.org/articles/4/369/2019/)). FluidCraft has no correction for that yet.
Use the lines for what turns behind a rotor, and the disk for its power.

Three of the groups that predicted this test for the paper had no blades in their grids either (its
table 3): lines of force in a large-eddy simulation on 29 million cells (UU-DTU) gave 0.428 and
0.748, blade elements with momentum theory (Vrije) 0.457 and 0.856, and blade elements in a k-ε flow
(CMR) 0.433 and 0.785. Status: partial, for the disk's upper end and the lines' power.

### Rotating parts: a Savonius wind turbine

Two half-circle buckets on an upright shaft, which the wind takes hold of better from the hollow side than from the round one. Its torque goes from next to nothing to twice its mean and back twice
a turn, so it is run in time with a sliding mesh. Sandia measured rotors of this kind in a wind tunnel ([Blackwell, Sheldahl and Feltz 1977](https://www.osti.gov/biblio/7310710-wind-tunnel-performance-data-two-three-bucket-savonius-rotors)). This
one has buckets of 0.5 m that reach 0.1 m past each other, is 1 m high and stands between two round plates, in a wind of 7 m/s. [Ferrari and others 2017](https://re.public.polimi.it/bitstream/11311/1009641/4/11311-1009641%20Schito.pdf)
calculated it with k-ω SST in two and in three dimensions, and say how far their power is from the measured one, which the report has as a curve only. Case files:
[`validation/fv-turbine-savonius/`](validation/fv-turbine-savonius/), test `fv/tests/savonius.rs`: the rotor stands in a circle of cells that turns by 1 degree a step from an even wind, for 16 turns in two dimensions. In three it is
6 turns with steps of 2 degrees and one more with steps of 1, and half of the height is in the grid, with the end plate.

| Tip speed over wind | Cells | Torque C_m | Calculated 2017 | Power C_P | Calculated 2017 | Measured 1977 |
|---|---|---|---|---|---|---|
| 0.58, two dimensions | 10 362 | 0.374 | 0.377 (−0.8 %) | 0.215 | 0.219 (−1.6 %) | |
| 0.80, two dimensions | 10 362 | 0.309 | 0.313 (−1.2 %) | 0.249 | 0.254 (−2.1 %) | |
| 1.00, two dimensions | 10 362 | 0.265 | 0.263 (+0.7 %) | 0.265 | 0.266 (−0.2 %) | |
| 0.58, with end plates | 103 614 | 0.352 | 0.323 (+8.9 %) | 0.203 | 0.186 (+8.9 %) | 0.202 (+0.3 %) |
| 0.80, with end plates | 103 614 | 0.277 | 0.251 (+10.3 %) | 0.223 | 0.202 (+10.2 %) | 0.221 (+0.7 %) |
| 1.00, with end plates | 103 614 | 0.224 | 0.187 (+19.8 %) | 0.224 | 0.188 (+19.4 %) | 0.207 (+8.4 %) |

(C_m = M/(½ρU²AR) and C_P = C_m times the tip speed over the wind's, with the area A = 0.9 m² and R = 0.45 m. Means over the last four of 16 turns in two dimensions and the last of 7 in three.)

**With the end plates** the power is 0.3, 0.7 and 8 % over the measured one, whose own uncertainty is some 9 %. The calculation of 2017 is 8 to 9 % under it at all three speeds, on seventy
times as many cells. In two dimensions no air can go round the ends of the buckets, so their torque is 6, 12 and 18 % higher. The length of the step counts for little in three: the seventh
turn, with steps of 1 degree, has the torque of the sixth, with steps of 2, within 0.4 %.

**On the same grid with OpenFOAM.** Published calculations of such rotors in two dimensions spread widely, so the grid of 10 362 cells was also given to OpenFOAM (ESI v1912, as a black box: its source code was not read), from
an even wind, with the same steps and iterations, k-ω SST with wall functions, and second order in time, at the speed of the wind. Its torque over the second to the seventh turn is 0.297 and FluidCraft's 0.300, and in no turn are they more than 2 % from
each other. That is with the pressure on the buckets read in the same way. FluidCraft carries it on from the middle of a cell to the wall along the slope that it has there; OpenFOAM's own report has the
cell's value on the wall, and that makes the torque 4 to 6 % smaller on cells of 4 mm (the same on a grid with cells of 0.1 mm). Status: partial.

### Rotating parts: a turbine of three blade rows (UTRC)

22 guide vanes, 28 blades and 28 vanes between a hub of 1.22 m and a casing of 1.52 m: the large-scale
rotating rig of the United Technologies Research Center, five times the size of an engine's turbine and
run in slow air. NASA published [its airfoils, the pressures round them and what a probe found between the
rows](https://ntrs.nasa.gov/api/citations/19880014572/downloads/19880014572.pdf) (CR-179469, Dring, Joslyn
and Blair 1987). Case files: [`validation/fv-utrc-turbine-stage/`](validation/fv-utrc-turbine-stage/), test
`fv/tests/turbine_stage.rs`: one passage of each row between rotational periodic sides, the rotor in a
rotating zone with the rig's gap of 2.3 mm over its tips, and two
[mixing planes](docs/models/mixing-plane.md) midway between the rows, which pass on the flow averaged
round the circumference.

![Pressures round the airfoils of the three rows, measured and computed](results/turbine_stage.png)

(`python3 scripts/plot_turbine_stage.py` draws it from `results/turbine_stage.csv`. The lines go straight
from tap to tap. A higher number is a stronger suction: P_T0 is the total pressure ahead of the vanes, U_m
the rotor's speed at midspan and C_x the mean speed along the axis.)

k-ω SST, 237 636 cells, at midspan. The force round the axis is integrated from the taps and given as the
change of swirl over U_m that it stands for. "Off by" is the root mean square of the difference at the taps
between 5 and 90 % of an airfoil's length, where the pressures range over 5 to 7 at the design flow. The angle
is from the axis, behind the rotor relative to it:

| C_x/U_m | Row | Force round the axis | measured | | Pressures off by | Behind it: speed along the axis | measured | angle | measured |
|---|---|---|---|---|---|---|---|---|---|
| 0.68 | first vanes | 1.66 | 1.71 | −3 % | 0.11 | 0.70 | 0.69 | 66.5° | 67.6° |
|  | rotor | 1.97 | 1.89 | +4 % | 0.20 | 0.75 | 0.76 | −58.7° | −59.7° |
|  | second vanes | 1.69 | 1.68 | 0 % | 0.17 | 0.67 | 0.67 | 65.2° | 66.3° |
| 0.78 (design) | first vanes | 1.90 | 1.98 | −4 % | 0.16 | 0.81 | 0.80 | 66.5° | 67.6° |
|  | rotor | 2.42 | 2.34 | +4 % | 0.25 | 0.86 | 0.89 | −58.5° | −58.3° |
|  | second vanes | 2.09 | 2.05 | +2 % | 0.22 | 0.76 | 0.76 | 65.4° | 66.3° |
| 0.96 | first vanes | 2.34 | 2.43 | −4 % | 0.21 | 1.00 | 0.99 | 66.5° | 67.3° |
|  | rotor | 3.24 | 3.13 | +4 % | 0.48 | 1.05 | 1.09 | −58.3° | −58.4° |
|  | second vanes | 2.77 | 2.72 | +2 % | 0.18 | 0.93 | 0.91 | 65.2° | 66.7° |

| Cells | Force on the three rows | Their pressures off by | Angle behind the rotor |
|---|---|---|---|
| 34 406 | 1.88, 2.40, 2.14 | 0.12, 0.25, 0.23 | −61.8° |
| 237 636 | 1.90, 2.42, 2.09 | 0.16, 0.25, 0.22 | −58.5° |
| 735 616 | 1.92, 2.43, 2.18 | 0.08, 0.27, 0.29 | −58.4° |
| Measured | 1.98, 2.34, 2.05 | | −58.3° |

Behind the rows the air has the speed along the axis that the probe found within 4 % and its direction within
1.5° on 237 636 cells, at all three flows. The pressures are off in the same places each time:

- The first vanes' suction side is 0.2 to 0.3 too weak behind the throat at the design flow, and 0.05 to 0.2 on
  the finest grid.
- The rotor's suction side is 0.3 to 0.5 too strong between a quarter and 60 % of its length, on the finest grid
  too, and up to 1.0 at the largest flow.
- The second vanes' suction side is 0.3 to 0.5 too strong over the front 60 %. They have not settled on the grid
  either: from the middle one to the finest the force on them rises by 4 %, and the air behind them leaves 1.6°
  nearer the axis.
- On the pressure side the computed suction peaks just ahead of the round trailing edges, by 0.2, 0.5 and 1.0 more
  than the taps there show on the finest grid.
- At the nose of the second vanes the suction is 1.4 too weak at the design flow. There it changes by more than 1
  over a hundredth of the length, and a mixing plane leaves out the rotor's wakes that sweep over it.

The run found two faults in the mixing planes, both corrected:

- Up to 0.13.0 the rotor got 6.9 % more air than the vanes ahead of it let through, and the report said that
  nothing was lost. A passage's share of the circle was taken from all the angles that its corners span, which
  is too wide where the sides between the passages lean with the blades. Now every row gets the flow that goes
  into the first within 0.1 %.
- At the largest flow, C_x/U_m 0.96, the run could be lost. Behind the rotor's tips a thousandth of the flow
  came back in through the plane. It met the whole pressure of the band behind it and brought its speed for
  nothing, so it drew in more: 14 % of the flow after 150 iterations, 39 % after 165. Whether it started hung
  on the last digits of the first guess. Now what comes back has taken its speed from the pressure behind the
  plane, and from the same start it is gone after 180 iterations.

Status: partial. The force on every row is within 7 % of the measured one at the three flows and on the three grids.
But the case asks for pressures within 0.1, which only the first vanes meet, on the finest grid, and the second vanes
have not settled on the grid.

### Rotating parts: a cylinder that turns in a stream

A cylinder that turns in a stream is pushed across it: the lift of Magnus, that Flettner's rotor ships sail by. The wall drags rounds of fluid along with it, and the lift
hangs on how the friction carries its speed out into the stream. Above about twice the stream's speed at the surface no vortices are shed and the flow is steady. Two published
calculations of it, by finite elements ([S. Mittal and B. Kumar, J. Fluid Mech. 476 (2003) 303–334](https://repository.ias.ac.in/24676/1/316.pdf)) and by finite volumes
([J. C. Padrino and D. D. Joseph, J. Fluid Mech. 557 (2006) 191–223](https://dept.aem.umn.edu/~./faculty/joseph/archive/docs/921-JFM-FINAL.pdf)), have the same lift to 0.3 % at a
Reynolds number of 200. Case files: [`validation/fv-cylinder-spinning/`](validation/fv-cylinder-spinning/), test `fv/tests/spinning_cylinder.rs`: rings of cells out to 400 diameters
round a wall with **Motion: Rotating**, steady and laminar.

| Re | Surface over stream | Cells | C_L | Published | C_D | Published | C_T | Published |
|---|---|---|---|---|---|---|---|---|
| 200 | 3 | 6 000 | 10.42 | 10.34 (+0.7 %), 10.37 (+0.5 %) | 0.002 | 0.012, 0.035 | 0.352 |  |
| 200 | 3 | 13 680 | 10.36 | 10.34 (+0.1 %), 10.37 (−0.1 %) | 0.023 | 0.012, 0.035 | 0.348 |  |
| 200 | 4 | 13 680 | 17.63 | 17.58 (+0.3 %), 17.60 (+0.2 %) | −0.086 | −0.124, −0.055 | 0.454 | 0.453 (+0.2 %) |
| 400 | 4 | 13 680 | 18.11 | 18.06 (+0.3 %) | −0.050 | −0.084 | 0.277 | 0.275 (+0.6 %) |
| 1000 | 3 | 13 680 | 10.63 | 10.60 (+0.2 %) | −0.011 | −0.016 | 0.120 | 0.118 (+1.6 %) |

The first of two published numbers is that of Padrino and Joseph, the second that of Mittal and Kumar.

(C_L = L/(½ρU²d), C_D = D/(½ρU²d) and C_T = T/(½ρU²d²) for a metre of cylinder.) The drag is the small rest of a pressure and a friction of about 0.7 each that pull against each
other. The two published ones are 0.02 and 0.07 apart there, and the outer circle has a share in it: a body with that much lift bends the stream far out, by C_L d/(4πR) at a distance
R, and a circle that holds it straight there gives a drag of C_L² d/(4πR). With four times the stream's speed that is 0.25 on a circle 100 diameters out and 0.06 at 400. The same runs on both circles
were 0.182 apart in drag, as this says, with the same lift and torque. A body that lifts much needs a wide domain before its drag means anything.

### Rotating parts: elliptic cylinders that turn in a stream

The wall of a round cylinder that turns only slides along itself. One that is not round pushes the fluid aside as it goes round, as the blades of a stirrer or of a turbine with an
upright shaft do: its drag and its lift swing twice a turn by more than their means, and vortices leave its tips. Two calculations in two dimensions are published for a Reynolds number
of 200 on the longer axis: K. B. Lua, H. Lu and T. T. Lim, [J. Fluids Struct. 78 (2018) 36–51](https://ir.lib.nycu.edu.tw/handle/11536/144672), and P. Gupta, S. Panda, A. K. Sahu and
D. Kumar, [arXiv:2208.08669 (2022)](https://arxiv.org/pdf/2208.08669), whose table IV has the numbers of both. Case files: [`validation/fv-ellipse-turning/`](validation/fv-ellipse-turning/),
test `fv/tests/turning_ellipse.rs`: a **sliding mesh** in time, laminar, with rings of cells out to 20 times the longer axis, about as far as in the second calculation.

| Shorter axis over longer | Tips over stream | Cells | Steps a turn | C_D | Published | C_L | Published |
|---|---|---|---|---|---|---|---|
| 0.125 | 0.5 | 3 328 | 120 | 1.186 | 1.197 (−0.9 %), 1.165 (+1.8 %) | −1.251 | −1.263 (−0.9 %), −1.221 (+2.5 %) |
| 0.125 | 0.5 | 7 488 | 360 | 1.180 | 1.197 (−1.4 %), 1.165 (+1.3 %) | −1.242 | −1.263 (−1.7 %), −1.221 (+1.7 %) |
| 0.2 | 2 | 7 488 | 180 | 0.701 | 0.700 (+0.2 %), 0.705 (−0.5 %) | −2.678 | −2.684 (−0.2 %), −2.664 (+0.5 %) |
| 0.6 | 1.5 | 7 488 | 180 | 0.950 | 0.954 (−0.4 %), 0.936 (+1.5 %) | −2.942 | −2.868 (+2.6 %), −2.889 (+1.8 %) |

The first of two published numbers is that of Lua and others, the second that of Gupta and others. (C_D = D/(½ρU²2a) and C_L = L/(½ρU²2a) for a metre of cylinder with the longer axis 2a, means over whole
rounds of the vortices; it turns anticlockwise in a stream from the left.)

All three lie within 2.6 % of both calculations, which are up to 3.4 % apart themselves. The room counts: in one of 100 longer axes the same grids give 2 to 4 % less drag, for the lift bends the stream and the
edge of the room straightens it again. So does the stretch that the mean goes over: the vortices behind the two thicker ellipses have a round of their own of 4.7 and 3.5 turns. Status: validated.

### Rotating parts: a wheel that rolls along the ground

Seen from a car, the road and the wind come with the same speed, and the wheel turns with the road. The gap below it is a film where friction rules, and it alone gives a wide wheel a drag of
4π/(Re √(G/d)) (G the gap, d the diameter) and as much moment against its rotation. S. J. Terrington, M. C. Thompson and K. Hourigan have calculated laminar flows of this kind with the film
solved for by itself, in two dimensions ([J. Fluid Mech. 2023](https://doi.org/10.1017/jfm.2023.296)) and for a wheel as wide as it is high
([J. Fluid Mech. 1010 (2025) A15](https://doi.org/10.1017/jfm.2025.329)). Here the film has cells of its own: 24 across the gap (34 for the wheel that sheds vortices), which is d/400 at a Reynolds number of 60 and d/100 at 100. The
wheel is a wall with **Motion: Rotating**, the ground one with **Motion: Slides**. Case files: [`validation/fv-wheel-rolling/`](validation/fv-wheel-rolling/), test `fv/tests/rolling_wheel.rs`.

| Wheel | Re | Cells | C_D | Published | C_L | Published | C_M | Published |
|---|---|---|---|---|---|---|---|---|
| Two dimensions, rolls, steady | 60 | 7 743 | 6.08 | 6.14 (−0.9 %), 6.01 (+1.2 %) | 1.91 | 1.91 (+0.1 %), 1.87 (+2.4 %) | −4.54 |  |
| Two dimensions, rolls, sheds vortices: means | 100 | 19 690 | 3.16 | 3.16 (+0.1 %) | 1.49 | 1.49 (−0.2 %) | −1.57 | −1.57 (−0.2 %) |
| As wide as high, rolls | 100 | 139 632 | 2.37 | 2.33 (+1.8 %) | 0.10 |  | −1.53 | −1.47 (+4.6 %) |
| As wide as high, slides | 100 | 139 632 | 2.18 | 2.11 (+3.3 %) | 0.92 |  | −0.06 | −0.09 |

(C_D = D/(½ρU²dW) and C_L = L/(½ρU²dW), C_M = M/(¼ρU²d²W) about the axis in the direction of rolling, W the width. The second published number at Re 60 is that of Merlen and Frankiewicz, 2011.)

At Re 100 the wheel in two dimensions sheds a vortex every 14 diameters that it rolls (Strouhal number 0.0724, published 0.0722). The drag, the lift and the moment swing by 0.052, 0.081 and 0.0106 (RMS), published 0.047, 0.077 and 0.0105. That takes fine cells: on 9 990 the swings were 13 to 16 % too small and the means up to 0.9 % off.

The wheel as wide as it is high has 2 % more drag and 5 % more moment than the paper's formula, and finer cells do not bring them closer (on 268 616 it has 1.9 % more drag and 5.5 % more moment). What is over is most likely
friction on the two flat ends, which gives 0.13 of the drag and 0.15 of the moment here. The paper adds it with the factor d/W in front of its integral for both loads (its equation 2.11), where
its own definitions of C_D and C_M ask for 2 d/W and 4 d/W. It also finds the ends' share negligible at Re 200, where a wide disk that turns as fast in fluid at rest is held back by a moment of 0.097 (von Kármán, 1921),
a quarter of all that the paper has outside the film. Counted as the paper prints it, that friction leaves the drag here −0.9 % and the moment −3.1 % off (−0.7 and −2.2 % on the finer cells).

The lift of the wheel with ends is not compared: it goes on changing as the gap closes, and the published formula has it for no gap at all. Rolling takes nearly all of it away: 0.10 against 0.92 for the wheel that slides.
The loads depend on the size of the room too. With twice as much of it ahead, behind and above the drag at Re 60 is 1.7 % lower, so each run has the room of the paper that it is held against.

### Rotating parts: Taylor's vortices between a shaft and its casing

The fluid between a shaft that turns and a casing at rest goes round in circles as long as the shaft is slow. Faster, it is thrown outwards from the shaft more strongly than friction
can hold it, and rolls up into rings that lie on top of each other along the shaft and make it harder to turn. With a casing twice as wide as the shaft that happens at a Reynolds number
ΩR₁d/ν of 68.2 (d the gap). C. A. Jones calculated how fast the rings throw the fluid out (J. Comput. Phys. 61 (1985) 321–344, in table 3 of
[A. P. Willis and C. F. Barenghi, 2002](https://arxiv.org/pdf/astro-ph/0207560)), and R. D. Moser and others (J. Comput. Phys. 52 (1983) 524–544) and P. S. Marcus
(J. Fluid Mech. 146 (1984) 65–113) the torque (both in table 1 of [K. Shariff, 2024](https://arxiv.org/pdf/2406.15611)). Case files:
[`validation/fv-taylor-vortices/`](validation/fv-taylor-vortices/), test `fv/tests/taylor_vortices.rs`: a slice of the ring between rotational periodic sides, one of Taylor's rings high,
round a wall with **Motion: Rotating**, steady and laminar.

| R₁/R₂ | Re | What | 24 × 24 cells | 48 × 48 cells | Published |
|---|---|---|---|---|---|
| 0.5 | 60 | Torque | 1008, 1006 (+0.3 %, +0.1 %) |  | 1005 (circles, exact) |
| 0.5 | 72.5 | Speed outwards | 4.52 (+6.7 %) | 4.30 (+1.6 %) | 4.23 |
| 0.5 | 78.8 | Torque | 1503, 1497 (+1.1 %, +0.7 %) | 1487, 1489 (+0.0 %, +0.1 %) | 1487 |
| 0.5 | 106 | Speed outwards | 18.23 (+1.5 %) | 18.04 (+0.4 %) | 17.97 |
| 0.5 | 150 | Speed outwards | 34.11 (+1.3 %) | 33.81 (+0.4 %) | 33.68 |
| 0.875 | 139 | Torque | 65 480, 65 610 (+0.7 %, +0.9 %) | 65 100, 65 140 (+0.2 %, +0.2 %) | 65 010 |

(The speed in the middle of the gap where two rings meet and throw the fluid out, in ν/d; the torque on the shaft and on the casing for a unit of length, in ρν².) Below the threshold the stream
that the run starts with dies out. Just above it the rings are weak and their speed grows as the root of how far above it the flow is, so a small error in when they come is a large one in how
fast they turn: 7 % on 24 cells across the gap, 1.6 % on 48.

The circles are an answer above the threshold too. A case that starts from a flow without any stream across the gap stays in them, and one that is stopped after a hundred iterations shows
rings that have only begun to grow.

### Rotating parts: with the curvature correction

k-ω SST does not feel that the flow turns. The
[curvature correction](docs/models/curvature-correction.md) (SST-CC) makes it do so. It is off by
default, and the advisor suggests it for everything that turns. This is what it does to the five
cases, on the same grids and run equally long or until they rest, as the difference from the
measurement:

| | Cells | k-ω SST | With the correction |
|---|---|---|---|
| Fan, pressure rise and power at 1.19 m³/s | 119 884 | +21, +8 % | +9, +4 % |
| Fan, pressure rise and power at 1.31 m³/s | 119 884 | +13, +4 % | +6, −0.1 % |
| Fan, pressure rise and power at 1.36 m³/s | 119 884 | +9, +2 % | +3, −1 % |
| Fan, pressure rise and power at 1.40 m³/s | 119 884 | +8, +1 % | +3, −2 % |
| Fan, pressure rise and power at 1.45 m³/s | 119 884 | +10, +2 % | +6, 0 % |
| Fan, pressure rise and power at 1.49 m³/s | 119 884 | +15, +4 % | +15, +4 % |
| Fan, pressure rise and power at 1.70 m³/s | 119 884 | +11, +6 % | +9, +6 % |
| Fan, pressure rise and power at 1.91 m³/s | 119 884 | −19, +4 % | −24, +4 % |
| The same at 1.40 m³/s on a finer grid | 354 752 | +5, −0.5 % | −3, −4 % |
| Stirred tank, power number for blades 0.0337, 0.0204, 0.0082 t/D | 84 170 to 91 670 | +3, −4, −15 % | +4, −4, −13 % |
| Propeller, thrust and torque at J 0.5 | 74 324 | +2, −0.3 % | +3, −0.1 % |
| Propeller, thrust and torque at J 0.833 | 74 324 | −4, +0.7 % | −4, +0.6 % |
| Propeller, thrust and torque at J 0.889 | 74 324 | −11, −7 % | −11, −7 % |
| Propeller, thrust and torque at J 1.1 | 74 324 | −29, −5 % | −28, −5 % |
| Wind turbine, power and thrust at the ratio 4.5 | 155 756 | −5, −9 % | −6, −10 % |
| Wind turbine, power and thrust at the ratio 6 | 155 756 | +0.4, −3 % | +0.6, −4 % |
| Disk, torque at Re 1e6, gaps 0.0255, 0.0637, 0.115, 0.217 | 6784 | +1, +2, +0.4, −0.4 % | +2, +3, +0.7, +0.2 % |

The tank's power number swings by up to 2 % in a run, and here it is the mean over 200 iterations in
which it stood still within half a per cent.

The fan gains the most. At the design flow its rise comes from 136 to 130 Pa, for 126 measured, and
its efficiency from 57 to 56 %, for 53 % measured. It gains from 1.19 to 1.45 m³/s, where the leak
over the tips comes out in front of the blades: the correction makes that leak stronger. From 1.49
m³/s up, rise and power move by 2 Pa and 1 W at most. On the finest grid it does the same: the rise
at the design flow comes from 133 to 123 Pa. The stirred tank's thin blades, whose power k-ω SST has
too low, take 2 % more with it, and are still 13 % under the measurement; the middle and the thick
ones move by 1 % at most, which is less than the power number swings in one run. The disk, the
propeller and the turbine move by 0.6 % of the measurement at most, so for them it neither helps nor
harms.

## New physics models: cases set up, not run yet

The physics models added in December 2026 (scale-resolving turbulence, non-Newtonian fluids,
radiation, physics zones and the others below) were built first and are validated next. Each has
its reference cases set up under `validation/` with the status *not validated yet*: the README
names the reference and what to compare, `reference.csv` holds only values that are exact or
copied from the source (the rest is still to be digitised), and the quick tier runs a smoke test
of the model. This table is the list of runs still to do; a row that gives results has been run
since.

| Model | Case | Reference | Compare | Status |
|---|---|---|---|---|
| LES (subgrid models) | `fv-les-decaying-isotropic` | Comte-Bellot & Corrsin (1971), J. Fluid Mech. 48 | Decay of the energy spectrum | **Partial** (32³, plain central differencing since 2026-12-18: energy below 0.96 1/cm within 20 % (bounded central before: 10.5 %), decay 98 → 171 14 to 15 % too fast (before: 1.9 %), the shells next to the cut-off 1.4 to 2.9 times the measured energy; spectra read from a secondary open file; 64³, WALE: shells 1–3 within 18 %, shells 1–8 within 30 %, decay 25 % too fast, the shells next to the cut-off 1.2 to 2.1 times the measured energy; 64³, Smagorinsky: every shell within 26 %, all resolved shells within 12 %, decay 16 % too fast) |
| Scale-resolving models with a free surface | `vof-standing-wave-viscous-decay` | Exact: Lamb (1932) art. 349; Chandrasekhar (1961) sec. 92; Prosperetti (1976, 1981) | Decay rate and frequency of a small standing wave on a viscous liquid, model off and on | **Verified** with the full viscous stress at the interface on (decay rate +1.7, −0.2, −0.8 and −0.2 %, frequency −3.6, −1.2, −0.3 and −0.2 % on 16, 32, 64 and 128 cells; off, the default: decay −36 to −45 %; every model within 0.17 % of the model-off run) |
| LES | `fv-les-channel-retau395` | Moser, Kim & Mansour (1999), Phys. Fluids 11 | Mean velocity and Reynolds stresses at Re_τ 395 | **Partial** (48 × 64 × 48 with plain central differencing, the 4070 Ti, 64-bit, t = 25 to 50: the mean velocity within 4.1 % of the DNS from y⁺ 5 to 300 and the shear stress within 3.5 % from y⁺ 15 on; near the wall the streamwise fluctuations are up to 20 % high and the wall-normal ones up to 28 % low) |
| LES | `fv-les-cylinder-re3900` | Parnaudeau et al. (2008), Phys. Fluids 20 | Recirculation length, wake profiles | Not validated yet |
| DES (DDES) | `fv-ddes-backstep` | Driver & Seegmiller (1985), AIAA J. 23; NASA TMR | Reattachment length x_r/H 6.26 ± 0.10 | Not validated yet |
| DES (SST-DES, DDES, IDDES) | `fv-des-channel-retau395` | Moser, Kim & Mansour (1999), Phys. Fluids 11 | Mean velocity and Reynolds stresses at Re_τ 395 with the detached-eddy models | **Partial** (48 × 64 × 48, the 4070 Ti, 64-bit, t = 25 to 50: SST-DDES stays RANS from two starts, bulk velocity +1.8 % and +1.7 %, U⁺ within 4.1 %, no resolved eddies; SST-IDDES in LES mode, bulk velocity +10.1 % and falling, U⁺ up to +16.2 % (log-layer mismatch), −u′v′ within 3.3 % from y⁺ 100; SST-DES in LES from y⁺ 35 with eddies only after t = 30, bulk velocity +25.5 % and falling, not steady; with the bounded central part of before the DES fix the SST-DES keeps no resolved eddies at all, bulk velocity +59.8 %, and the SST-IDDES is at +11.7 %) |
| Non-Newtonian: power law | `fv-power-law-channel` | Exact plane Poiseuille profile of a power-law fluid | Velocity profile and pressure gradient, n = 0.5 and 1.5 | **Verified** (velocity within 0.92 % and 0.47 % of the mean speed, pressure gradient +0.33 % and +0.24 %; the same on the GPU, with the same numbers) |
| Non-Newtonian: Bingham | `fv-bingham-channel` | Exact Bingham plane Poiseuille flow with a plug | Plug width, velocity, pressure gradient | **Verified** (velocity within 0.31 % of the plug speed, pressure gradient −0.68 %, plug width exact; the same on the GPU, with the same numbers) |
| Non-Newtonian: power law | `fv-power-law-cavity` | Neofytou (2005), Adv. Eng. Softw. 36 | Centreline velocities of the lid-driven cavity | Not validated yet: reference to be digitised |
| Non-Newtonian: shear thinning | `fv-shear-thinning-expansion` | Neofytou & Drikakis (2003), J. Non-Newtonian Fluid Mech. 111 | Flow through a sudden expansion | Not validated yet: reference to be digitised, geometry to build |
| Radiation (discrete ordinates, P-1) | `fv-radiation-slab` | Exact grey slab 1 − 2E₃(τ); Heaslet & Warming (1965), Int. J. Heat Mass Transfer 8 | Wall heat flux against optical thickness | **Verified** (S8, 40 cells: +1.9 % at τ = 0.1, −0.95 % at 1, −0.49 % at 2; radiative equilibrium, 320 cells: −0.2 to +0.9 % from τ = 0.1 to 5, the error halving with the cells) |
| Radiation (P-1, S4, S8) | `fv-radiation-cube` | Fiveland (1984), J. Heat Transfer 106; Kim & Huh (2000), Int. J. Heat Mass Transfer 43 | Wall heat flux of a cube of hot gas | Not validated yet: reference to be digitised |
| Radiation with natural convection | `fv-radiation-cavity` | Wang, Xin & Le Quéré (2006), C. R. Mécanique 334, Table 1 | Hot-wall convective, radiative and total Nusselt numbers | **Validated**: all 21 numbers of the table (Ra = 10⁴ to 10⁶, emissivity 0, 0.2 and 0.8) within 0.4 % from 64 × 64 cells on |
| The fluid inside a part (pipe flow) | `fv-pipe-inside-part` | Exact laminar friction f = 64/Re; Petukhov (1970), Adv. Heat Transfer 6, for smooth turbulent pipes | Friction factor on the automated mesh of an imported pipe, along the axes and askew to them | **Validated** (laminar, Re 50: +0.13 % along the axes and +0.03 % askew, and within 0.23 % on cells 1.4 and 0.7 times the size; k-ω SST, Re 10⁵: −2.3 % and +2.0 %, and −0.1 % askew on cells 0.7 times the size, against a correlation good to 5 %; on cells twice the size the mesh goes over to wall functions and the friction is 6 to 16 % too high) |
| Boundary values as functions of position and time | `fv-boundary-functions` | Exact: Womersley's pulsating flow between plates (1955, J. Physiol. 127); Carslaw & Jaeger (1959), sec. 2.6 and 2.9 | Amplitude and phase of the speed across the channel, and of the temperature under a surface whose temperature or heat flux swings | **Verified** (worst error, amplitude and phase together: 0.69 % of the scale with 40 cells across and 100 time steps to the period, 0.30 % and 0.14 % for the heat; order 1.7 to 1.9) |
| Periodic pair with a held flow | `fv-periodic-poiseuille` | Exact plane Poiseuille flow, Δp/L = 12 μ U / H² | Bulk velocity and pressure gradient along the period | **Verified** (8 to 64 cells across: order 2.00 for the pressure gradient and the velocity, 0.05 % off on 64) |
| Mesh interface (non-matching faces) | `fv-interface-mms` | Manufactured solution (Roache 2002, J. Fluids Eng. 124) | Error and its order across the interface | **Verified** (five meshes: order 1.98 for diffusion and 1.91 for convection–diffusion on the finest) |
| Sliding mesh | `fv-sliding-couette` | Exact circular Couette flow (Landau & Lifshitz 1987, sec. 18; Batchelor 1967) | Velocity profile and torque with the inner cells turning | **Verified** (cells and time step halved together: orders 1.91 and 2.25 for the sliding rings, 2.12 and 2.05 for the sector; torque 0.26 % low) |
| Periodic hill, Re_H = 10 595 (LES, RANS) | `fv-periodic-hill` | Breuer, Peller, Rapp & Manhart (2009), Computers & Fluids 38; ERCOFTAC UFR 3-30 | Separation and reattachment, skin friction, velocity and Reynolds-stress profiles | Not validated yet: hill to be meshed, reference to be typed in |
| Trees and other vegetation | `fv-vegetation-canopy` | Exact: the wind in a deep forest from the k-ε and k-ω equations with the plants' terms, U = U_h exp(b z) as in Inoue (1963), J. Meteorol. Soc. Japan 41; balances over a zone | Wind, k and ω down into the forest; k/u² far inside plants; pressure drop and cooling across a channel | **Verified** (deep forest: U within 0.08 %, k 0.14 %, ω 0.12 % with three models and three sets of constants; far inside within 0.06 % with six models; pressure drop and cooling within 0.2 %) |
| Porous media and plants on the lattice | `lbm-zones-media` | Exact: a filter's own law; Brinkman's porous channel (1949), Appl. Sci. Res. A 1; the wind that dies out below the treetops as in Inoue (1963), J. Meteorol. Soc. Japan 41 | Pressure drop and force of filters on and off the cells and on two grids, velocity profiles, the graphics card against the processor | **Verified** (filter within 0.01 %, with the slightly compressible cumulant collision within 1 %; the porous channel second order, 0.02 % with 32 cells across; plants within 0.12 %; the card within 0.0001 % of the stream) |
| Propeller disks and fans on the lattice | `lbm-zones-disks` | Momentum theory (Rankine 1865, Froude 1889; Glauert 1947), the disks' own curves, and the finite volumes with the same zones | Thrust, torque, speed at the disk, the point on open-water and fan curves; the same crown and fan in both solvers | **Verified** (thrust and torque as told, speed at the disk 2.4 % under momentum theory with 4 cells along the radius, fans within 0.5 % of their curves; both solvers' fan 2.6 % apart on coarse cells and 0.2 % on cells half as large) |
| Wind comfort round buildings | `fv-wind-tower` | Tominaga & Shirzadi (2021), Data in Brief 39: a tower among low blocks in a wind tunnel | The mean wind at 105 places a tenth of a block's height above the ground | **Partial** (10 and 15 cells along a block: mean over the places −0.1 % and +7.9 %, in front of the tower +2 % and +7 %, beside it −11 % and −4 %, behind it +7 % and +21 %; 99 % of the places within a factor of two with both, 56 % and 55 % within 25 % where VDI 3783 part 9 asks for 66 %) |
| Wind comfort round buildings on the lattice, with gusts | `lbm-wind-tower` | Tominaga & Shirzadi (2021), Data in Brief 39: the same tower | The mean of the speed and its standard deviation at the 105 places, as an anemometer has them | **Partial** (8 cells along a block, with the law of the wall: mean over the places −19 %, in front of the tower −5 %, beside it −25 %, behind it −33 %; 95 % of the places within a factor of two and 47 % within 25 %, where VDI 3783 part 9 asks for 66 %; standard deviation −22 %. With walls that hold the air and the same gusts −27 % over the places, 79 % of them within a factor of two, and the standard deviation −41 %) |
| Heat in the lattice's stream | `lbm-heated-cavity` | de Vahl Davis (1983), Int. J. Numer. Methods Fluids 3: a square room; Tric, Labrosse & Betrouni (2000), Int. J. Heat Mass Transf. 43: a cube | The heat across the middle of the room | **Verified** (the Nusselt number within 0.8 % in the square room and 1.5 % in the cube, at the Rayleigh numbers 10⁴ and 10⁵) |
| Gas in the wind on the lattice, with gusts | `lbm-prairie-grass` | Project Prairie Grass, run 57 (Barad 1958, Geophysical Research Papers 59) | What the gas adds up to across the wind, at nine heights 100 m down the wind | **Partial** (cells of 1 m: 1.10 to 1.39 times the measured up to 10.5 m, 0.60 to 0.66 times above; mean height 3.8 m, measured 3.9) |
| A fire on the lattice, in still air | `lbm-fire-mccaffrey-plume` | McCaffrey (1979), NBSIR 79-1910, with the lines through it of Drysdale (2011) | How warm the middle of the plume is and how fast it rises, at five heights over the flames | **Partial** (cells of 3.75 and 3 cm: 0.93 to 1.49 times as much warmer than the air as measured, and 0.82 to 1.28 times as fast) |
| Porous zone (Darcy–Forchheimer) | `fv-porous-channel` | Exact plug flow, Δp = (μ/K u + ½ ρ C2 u²) L | Pressure drop and velocity through the zone | **Verified** (pressure drop and force on the zone within 0.03 %) |
| Porous zone from Ergun | `fv-packed-bed-ergun` | Ergun (1952), Chem. Eng. Prog. 48 | Pressure drop through a packed bed against speed | Not validated yet |
| Net panel (screen model) | `fv-net-panel-angle` | Patursson et al. (2010), Ocean Eng. 37; Patursson (2008), PhD thesis, UNH | Drag and lift against the angle of attack | Not validated yet: reference to be digitised |
| Net cage wake | `fv-net-cage-wake` | Patursson (2008), PhD thesis, UNH (candidate) | Speed inside and behind a cage | Not validated yet: reference to be chosen |
| Porous plate | `fv-porous-plate` | Steiros & Hultmark (2018), J. Fluid Mech. 853, R3 | Drag coefficient against the plate's resistance | Not validated yet |
| Rotating zone and turning walls | `fv-mrf-solid-body` | Exact solid-body rotation, u = Ω × r | Velocity in a closed drum | **Verified** (32 × 8 cells: velocity within 2.5 % of the casing's speed with walls turning on their own, 0.23 % with the zone) |
| Rotating zone and turning walls | `fv-couette-rotating` | Exact circular Couette flow and torque | Velocity profile and torque, rotating wall and rotating frame | **Verified** (velocity within 2.5 % of the wall's speed and torque within 1 % on 32 × 8 cells, 1.2 % and 0.4 % on 48 × 12) |
| Turning walls | `fv-rotating-disk-enclosed` | Daily & Nece (1960), J. Basic Eng. 82 | Moment coefficient against Reynolds number and gap | **Validated** from Re 1e6 to 1e7 with k-ω SST (−1.4 to +7.2 %) and in laminar flow away from the regimes' borders; see [the disk](#rotating-parts-a-disk-in-a-closed-casing-daily--nece) |
| Turning walls | `fv-cylinder-spinning` | Mittal & Kumar (2003), J. Fluid Mech. 476; Padrino & Joseph (2006), J. Fluid Mech. 557 | Lift, drag and torque of a cylinder that turns three and four times as fast as the stream | **Validated**: lift within 0.3 % and torque within 1.6 % of the two calculations at Re 200, 400 and 1000; see [the cylinder](#rotating-parts-a-cylinder-that-turns-in-a-stream) |
| Rotating zone (sliding mesh, laminar) | `fv-ellipse-turning` | Lua, Lu & Lim (2018), J. Fluids Struct. 78; Gupta et al. (2022), arXiv:2208.08669 | Mean drag and lift of three elliptic cylinders that turn in a stream | **Validated**: drag and lift within 2.6 % of both; see [the ellipses](#rotating-parts-elliptic-cylinders-that-turn-in-a-stream) |
| Turning and sliding walls | `fv-wheel-rolling` | Terrington, Thompson & Hourigan (2023; 2025), J. Fluid Mech. | Drag, lift and moment of a wheel that rolls or slides along the ground, in two dimensions and as wide as it is high | **Validated**: in two dimensions drag and lift within 2.4 % of two calculations at Re 60, and at Re 100, where it sheds vortices, the means within 0.2 % and their rhythm too; as wide as high, drag +2 and moment +5 %, most likely because the published formula counts the friction on the flat ends for less than its own definitions ask; see [the wheel](#rotating-parts-a-wheel-that-rolls-along-the-ground) |
| Turning walls | `fv-taylor-vortices` | Jones (1985); Moser, Moin & Leonard (1983), J. Comput. Phys.; Marcus (1984), J. Fluid Mech. | Speed of the rings between a shaft and its casing, and the torque they cost, at five Reynolds numbers from 72 to 150 | **Validated**: on 48 cells across the gap the speed within 0.4 % of the calculations, just above the threshold within 1.6 %, and the torque within 0.2 %; see [the rings](#rotating-parts-taylors-vortices-between-a-shaft-and-its-casing) |
| Rotating zone (frozen rotor, sliding mesh) | `fv-stirred-tank-rushton` | Rutherford et al. (1996), Trans. IChemE 74 A; Kysela et al. (2014), Chem. Process Eng. 35 | Power number against the blades' thickness; radial speed of the impeller's stream | **Partial**: power number +3 %, −4 % and −15 % for thick, middle and thin blades; −2 % with the middle blades turning past the baffles on a sliding mesh, and −13 to +19 % in the speed of the stream from them; see [the tank](#rotating-parts-a-stirred-tank-rushton-turbine) |
| Rotating zone (frozen rotor, laminar) | `fv-stirred-tank-paddle` | Kamei et al. (1995), as printed by Kato et al. (2009), J. Chem. Eng. Japan 42; Hiraoka et al. (1974) | Power of a flat-bladed paddle in a tank without baffles, from thick to thinner liquids (Re 1 to 100) | **Partial**: on 45 888 cells the power number is 11 % under the formula for all liquids at Re 1 and 10 and 6 % over it at Re 100; at Re 1 it is 4 % over the formula for the thickest liquids alone; see [the paddle](#rotating-parts-a-paddle-in-thick-liquids) |
| Rotating zone (frozen rotor, sliding mesh) | `fv-centrifugal-pump` | Ubaldi, Zunino, Barigozzi & Cattanei (1996), J. Turbomach. 118 (ERCOFTAC) | Impeller outlet flow, head | Not validated yet: set-up skeleton, data to be typed in |
| Conjugate heat transfer | `fv-cht-composite-wall` | Exact 1D conduction through a composite wall, Incropera & DeWitt (2007) §3.1.2 | Interface temperatures and heat flux | **Verified** (heat flow within 1e-6, interface temperature within 1e-5 K) |
| Conjugate heat transfer between solids | `fv-cht-contact` | Exact resistances in series, flat and round, Incropera & DeWitt (2007) §3.1.4 and §3.3.1 | Heat flow and the step in temperature across a joint | **Verified** (flat: heat flow within 1e-6, the step within 1e-5 K; round: heat flow −0.08 %) |
| Conjugate heat transfer | `fv-cht-lumped-cooling` | Exact lumped-capacitance cooling, Incropera & DeWitt (2007) §5.1–5.2 | Solid temperature against time | **Verified** (mean temperature after one time constant within 0.1 K, rate of decay within 0.5 %) |
| Conjugate heat transfer | `fv-cht-heated-cylinder` | Exact conduction inside a heated cylinder; Churchill & Bernstein (1977) outside | Centre and surface temperature, Nusselt number | Not validated yet |
| Conjugate heat transfer | `fv-cht-luikov-plate` | Luikov (1974), Int. J. Heat Mass Transfer 17(2) 257–265 | Interface temperature along a heated plate in laminar flow | Not validated yet |
| Fluid–structure interaction | `fsi-turek-hron-fsi1` | Turek & Hron (2006), FSI benchmark (code-to-code) | Steady tip displacement of the flag, drag and lift | Not validated yet |
| Fluid–structure interaction | `fsi-turek-hron-fsi2` | Turek & Hron (2006), FSI benchmark (code-to-code) | Flapping amplitude and frequency at density ratio 10 | Not validated yet: set up with the finite-element solid, to be run |
| Fluid–structure interaction | `fsi-turek-hron-fsi3` | Turek & Hron (2006), FSI benchmark (code-to-code) | Flapping amplitude and frequency at density ratio 1 (implicit coupling) | Not validated yet: set up with the finite-element solid, to be run |
| Fluid–structure interaction | `fsi-wall-ramm-cantilever` | Wall & Ramm (1998), cantilever behind a square cylinder (code-to-code) | Tip displacement amplitude and frequency | Not validated yet: data to be digitised |
| Fluid–structure interaction | `fsi-khalak-williamson-viv` | Khalak & Williamson (1997), J. Fluids Struct. 11 | Amplitude and frequency against reduced velocity | Not validated yet: data to be digitised |
| Lagrangian particles | `particles-stokes-settling` | Exact Stokes settling (Stokes 1851) | Settling speed and distance against time | **Verified** (speed and distance exact to round-off after every step) |
| Lagrangian particles | `particles-relaxation` | Exact relaxation to a uniform stream | Particle velocity and position against time | **Verified** (velocity and position exact to round-off after every step) |
| Lagrangian particles | `particles-bend-deposition` | Pui, Romay-Novas & Liu (1987), Aerosol Sci. Technol. 7(3) | Deposition efficiency in a 90° bend against Stokes number | Not validated yet |
| Lagrangian particles | `particles-grid-dispersion` | Snyder & Lumley (1971), J. Fluid Mech. 48(1) | Particle dispersion in decaying grid turbulence | Not validated yet |
| Lagrangian particles | `particles-channel-two-way` | Kulick, Fessler & Eaton (1994), J. Fluid Mech. 277 | Particle and gas velocity profiles in a vertical channel, two-way coupling | Not validated yet |
| Far-field noise | `acoustics-monopole-dipole` | Exact monopole and dipole fields (code verification; Curle 1955) | Far-field pressure through a permeable FW-H surface | **Verified** (within 0.09 % at three places) |
| Far-field noise | `acoustics-rotating-sources` | Exact rotating monopole and dipole (Dowling & Ffowcs Williams 1983) | Pressure signals through fixed and turning FW-H surfaces | **Verified** (within 0.10 % at three places) |
| Far-field noise | `acoustics-cylinder-revell` | Revell, Prydz & Hays (1977), Lockheed Report 28074 (NASA NAS1-14403) | Far-field spectrum and level of a cylinder at Re 89 000, M 0.2 | Not validated yet: data to be digitised |
| Far-field noise | `acoustics-tandem-cylinders` | Lockard et al. (2007), AIAA 2007-3450 (NASA BART/QFF, BANC-I) | Far-field spectra of tandem cylinders | Not validated yet: data to be digitised |
| Propeller disk | `fv-disk-channel` | Exact momentum balance (Rankine 1865, Froude 1889; Glauert 1947) | Pressure jump T/A and thrust of a disk filling a slip channel | **Verified** (pressure ahead of the disk within 1 %, the force on the fluid equal to the thrust to round-off) |
| Propeller disk | `fv-disk-momentum-theory` | Momentum theory (Rankine 1865, Froude 1889, Glauert 1926; Burton et al. 2011) | Speed of the slipstream, speed through the disk and step in total pressure, for propellers up to C_T = 2 and turbines up to Betz' limit | **Verified** (10 cells along the radius: slipstream within 0.4 %, step in total pressure within 0.1 %, speed through the disk within 0.5 %, at Betz' limit 1.0 %) |
| Propeller disk | `fv-disk-wake-lignarolo` | Lignarolo et al. (2016), stereo-PIV of a porous actuator disc | Wake deficit and spreading over the first 2.2 diameters | Not validated yet: data to be digitised |
| Propeller disk | `kcs-self-propulsion-body-force` | Tokyo 2015 Workshop case 2.5 (Hino et al. 2021), KP505 curve (Çınar et al. 2025) | Self-propulsion rotation rate, KT, KQ, sinkage and trim of KCS | Not validated yet (free-surface runs now take the propeller disk) |
| Cavitation | `vof-cavitation-head-form` | Rouse & McNown (1948), Iowa Studies in Engineering Bulletin 32 | Surface pressure coefficient and cavity length on a hemispherical head form at several σ | Not validated yet: data to be digitised |
| Cavitation | `vof-cavitation-naca66` | Shen & Dimotakis (1989), 22nd ATTC | Suction-side pressure coefficient on a NACA 66(MOD) foil at α = 4°, σ = 0.84–1.0 | Not validated yet: data to be digitised |
| Cavitation | `vof-cavitation-twist11` | Foeth (2008), PhD thesis TU Delft; SMP'11 workshop case 1 | Cavity shape, shedding frequency and lift of the Delft Twist-11 foil | Not validated yet: data to be digitised |
| More fluids | `vof-three-layer-column` | Exact hydrostatics (Batchelor 1967, sec. 1.4) | Pressure at the interfaces and the bottom of water, oil and air at rest | **Verified** (pressure within 1e-6 Pa, speeds below 1e-8 m/s) |
| More fluids | `vof-three-phase-dam-break` | Furuya et al. (2014), WIT Trans. Eng. Sci. 83 | Front positions of silicone oil and salt water released together under air | Not validated yet: data to be digitised |
| Gas mixtures | `fv-species-binary-diffusion` | Exact (Bird, Stewart & Lightfoot 2002, §17.7, §19.1) | Helium–air interdiffusion in a closed tube | **Verified** (50 to 400 cells: order 2.00 for the mole fraction and for the velocity the change of density drives) |
| Gas mixtures | `fv-species-stefan-tube` | Exact (Bird, Stewart & Lightfoot 2002, §18.2) | Evaporation flux and profile through a stagnant gas | Not validated yet |
| Gas mixtures | `fv-species-helium-plume` | O'Hern et al. (2005), J. Fluid Mech. 544 | Puffing frequency, velocity and helium concentration of a 1 m helium plume | Not validated yet: profiles to be digitised |
| Gas mixtures | `fv-species-thorney-island` | McQuaid & Roebuck (1985), EUR 10029 EN (Thorney Island trial 8) | Heavy-gas cloud concentrations downwind of an instantaneous release | Not validated yet: data to be digitised |
| Blade-element disk | `fv-blade-ntnu-bt1` | Bartl & Sætran (2017), Wind Energ. Sci. 2 (the turbine of the NTNU Blind tests); the section by Sarlak et al. (2018), Energies 11(6) | Power and thrust coefficients against tip speed ratio | **Partial**: at the design point +5 % in power and +1 % in thrust, +27 and +13 % at a tip speed ratio of 10; within 4 % of rotor theory in the open |
| Blade-element disk | `fv-blade-nrel-5mw` | Jonkman, Butterfield, Musial & Scott (2009), NREL/TP-500-38060 (code-to-code) | Power, thrust and spanwise loads of the NREL 5-MW rotor | Not validated yet: polars to type in |
| Actuator line | `fv-line-ntnu-bt1` | as the disk above | Power and thrust coefficients at three tip speed ratios | **Partial**: at the design point +18 % in power on 8 cells along the radius and +10 % on 16, −7 % in thrust; no correction for the smearing of the force |
| Rotating zone (sliding mesh, across the wind) | `fv-turbine-savonius` | Blackwell, Sheldahl & Feltz (1977), SAND76-0131; Ferrari et al. (2017), Renewable Energy 105 | Torque and power of a Savonius wind turbine at three tip speed ratios, in two dimensions and with end plates | **Partial**: power 0.3, 0.7 and 8 % over the measured one with its end plates; in two dimensions the torque is within 1.3 % of the calculation; see [the turbine](#rotating-parts-a-savonius-wind-turbine) |
| Solidification and melting | `fv-stefan-melting` | Exact (Neumann's solution of the Stefan problem; Carslaw & Jaeger 1959, §11.2) | Melt front against time at Ste = 0.1 | **Verified** (melted thickness within 1 % of the exact front at four times) |
| Solidification and melting | `fv-gallium-melting-gau-viskanta` | Gau & Viskanta (1986), J. Heat Transfer 108 | Melt front positions in a side-heated gallium cavity | Not validated yet: fronts to be digitised |
| Solidification and melting | `fv-tin-melting-bertrand` | Bertrand et al. (1999), Int. J. Therm. Sci. 38, case 2; Alexiades, Hannoun & Mai (2003) | Melt front and liquid fraction of tin in a side-heated cavity | Not validated yet: curves to be digitised |
| Wall roughness | `fv-rough-channel` | Nikuradse (1933), VDI-Forschungsheft 361; Colebrook (1939) | Fully rough log law above the wall and the friction factor | Not validated yet (law values recorded) |
| Wall roughness | `fv-rough-flat-plate` | Mills & Hang (1983), J. Fluids Eng. 105(3) | Skin friction of a fully rough plate against x/k_s | Not validated yet: correlation coefficients to transcribe |
| Wall roughness | `fv-abl-homogeneity` | Richards & Hoxey (1993), J. Wind Eng. Ind. Aerodyn. 46–47 (analytic) | The wind profile over rough ground kept from inlet to outlet | **Verified**: after a kilometre the speed within 0.8 %, the turbulent energy within 8.4 % and the friction within 2.3 % (k-ω SST and standard k-ε, 40 × 64 cells) |
| Wall roughness | `kcs-hull-roughness` | ITTC 7.5-02-03-01.4 roughness allowance; Schultz (2007), Biofouling 23(5) | Full-scale KCS friction with a painted hull against the ITTC allowance | Not validated yet: full-scale set-up to fix |
| Curvature correction | `fv-rotating-channel` | Kristoffersen & Andersson (1993), J. Fluid Mech. 256 (DNS); Johnston, Halleen & Lezius (1972) | Asymmetric profile and wall friction of a spanwise-rotating channel | Not validated yet: data to be digitised; needs a rotating-frame channel |
| Curvature correction | `fv-u-bend` | Monson, Seegmiller & McConnaughey (1990), AIAA 90-1484 | Wall pressure, skin friction and separation behind a 180° bend | Not validated yet: data to be digitised |
| Fire source | `fv-fire-mccaffrey-plume` | McCaffrey (1979), NBSIR 79-1910 | Centreline temperature and velocity of a buoyant fire plume | Not validated yet: correlation values recorded, measured points to be digitised |
| Fire source | `fv-fire-heskestad-flame-height` | Heskestad (1983), Fire Safety J. 5 | Mean flame height against heat release rate and burner size | Not validated yet (correlation values recorded) |
| Fire source | `fv-fire-steckler-doorway` | Steckler, Quintiere & Rinkinen (1982), NBSIR 82-2520 | Doorway velocity and temperature profiles, neutral plane | Not validated yet: data to be digitised |
| Fire source | `fv-fire-vtt-hall` | Hostikka, Kokkala & Vaari (2001), VTT Research Notes 2104 | Smoke filling of a 27 × 13 × 19 m hall | Not validated yet: data to be digitised |
| Particle erosion | `erosion-elbow-sand` | Mazumder, Shirazi & McLaury (2008), J. Pressure Vessel Technol. 130; Chen, McLaury & Shirazi (2004) | Erosion rate and its location in a 90° elbow with sand | Not validated yet: data to be digitised |
| Droplet evaporation | `droplet-evaporation-single` | d² law (exact); wet-bulb temperature (Stull 2011, J. Appl. Meteor. Climatol. 50) | Diameter squared against time and the droplet's temperature | Not validated yet (exact test passes: d² slope within 0.8 %) |
| Droplet breakup | `droplet-breakup-regimes` | Pilch & Erdman (1987), Int. J. Multiphase Flow 13; Hsiang & Faeth (1992) | Breakup regimes and times against the Weber number | Not validated yet: values to be entered |
| Ventilation (age of air) | `fv-ventilation-tracer-decay` | Exact (piston flow and full mixing; Sandberg 1981, Etheridge & Sandberg 1996) | Age of air and the nominal time constant in a duct, and against the decay of a tracer in a room | **Verified** (duct: τn 3.99990 s against 4 s, orders 1.2 to 1.4 on 20 to 80 cells; room, 48 × 40 cells: the areas under the decay curves within 0.6 % of τn of the age the same run counts, and within 2.2 % of a steady run's age, 0.2 % on average over the cells) |
| Ventilation | `fv-ventilation-annex20` | Nielsen (1990), IEA Annex 20; Restivo (1979) | Velocity profiles in a mechanically ventilated room | Not validated yet: data to be digitised |
| Ventilation and comfort | `fv-ventilation-displacement-office` | Yuan, Chen, Glicksman, Hu & Yang (1999), ASHRAE Transactions 105(1) | Temperature, velocity and contaminant profiles in a displacement-ventilated office | Not validated yet: data to be digitised |
| Mixing plane | `fv-mixing-plane-annulus` | Exact (Denton 1992, ASME J. Turbomach. 114) | Swirling flow passed unchanged, every band's mass kept, mixing loss | **Verified** (swirling flow unchanged to 1e-12, every band's mass to 1e-13) |
| Mixing plane | `fv-utrc-turbine-stage` | Dring, Joslyn & Blair (1987), NASA CR-179469 (UTRC rotating rig) | Midspan pressures and the force round the axis on the three rows of a 1½-stage turbine | **Partial**: force −4, +4 and +2 % at the design flow, pressures 0.25 or less off on average where they range over 5 to 7 (237 636 cells) |
| Mixture (drift-flux) | `fv-mixture-batch-settling` | Exact: Kynch (1952) with Richardson & Zaki (1954) hindered settling | The falling top of the suspension and the bed that rises to meet it, solids conserved, bed at the packing limit | **Verified** (25 to 400 cells, 10 % and 30 % of sand: the top comes to the theory at first order, the whole column with orders 0.6 to 1; the settled bed to 6 digits) |
| Mixture (drift-flux) | `fv-mixture-bubble-plume` | Milgram (1983), J. Fluid Mech. 133 | Centreline water velocity and gas fraction of round bubble plumes | Not validated yet: data to be digitised |
| Mixture (drift-flux) | `fv-mixture-bubble-column` | Deen, Solberg & Hjertager (2001), Chem. Eng. Sci. 56 | Time-averaged velocity and gas fraction profiles in a square bubble column | Not validated yet: data to be digitised |
| Mixture (drift-flux) | `fv-mixture-slurry-pipe` | Kaushal et al. (2005), Int. J. Multiphase Flow 31 | Concentration profile and pressure drop of a glass-bead slurry in a horizontal pipe | Not validated yet: data to be digitised |
| Surface tension | `vof-laplace-droplet` | Exact: the Young–Laplace jump σ/R (2D) | Pressure jump across a drop at rest, spurious currents | **Partial** (the jump within 3 % on 5 to 40 cells across the radius, but it does not converge: it settles 2.4 % low) |
| Surface tension | `vof-rising-bubble-hysing` | Hysing et al. (2009), Int. J. Numer. Meth. Fluids 60 (test cases 1 and 2) | Rise velocity, centre of mass and circularity of a rising bubble | Not validated yet: benchmark tables to be transcribed |
| Surface tension and contact angle | `vof-capillary-rise` | Exact: Jurin's law, h = 2σ cos θ/(ρ g w) between plates | Height of the meniscus between two wetted plates | Not validated yet |
| Surface tension | `vof-oscillating-droplet` | Exact: Lamb (1932) and Rayleigh (1879) frequencies | Period of a drop's shape oscillation in 2D and 3D | Not validated yet |
| Mooring lines | `mooring-static-catenary` | Exact: the elastic catenary with seabed contact (Irvine 1981; Faltinsen 1990; Jonkman 2007 for friction) | Horizontal and vertical fairlead force, tension, length on the seabed, anchor tension | **Verified** (errors at most 6.3e-12) |
| Mooring lines | `mooring-oc4-deepcwind-free-decay` | Robertson et al. (2014), NREL/TP-5000-60601; Coulling et al. (2013) | Free-decay periods and damping of the OC4 DeepCwind semi-submersible in surge, heave and pitch | Not validated yet: no open source for the periods found (fast test: surge period 87.04 s against 87.09 s on the lines alone) |
| Standard k-ε | `fv-flat-plate-ske` | NASA TMR 2D zero-pressure-gradient flat plate (SST and SA C_f at x = 0.97), White (2006) | Skin friction at x = 0.97 | Not validated yet (fast test: +3.9 % with wall functions, +3.4 % all y+) |
| RNG k-ε | `fv-flat-plate-rng` | NASA TMR 2D zero-pressure-gradient flat plate, White (2006) | Skin friction at x = 0.97 | Not validated yet (fast test: +0.5 % with wall functions, −0.2 % all y+) |
| SST-SAS | `fv-sas-square-cylinder` | Lyn et al. (1995), J. Fluid Mech. 304 | Strouhal number and wake profiles behind a square cylinder at Re 22 000 | Not validated yet: profiles to be typed in, the case to be built |
| QCR | `fv-qcr-square-duct` | DNS: Gavrilakis (1992), Huser & Biringen (1993), Pinelli et al. (2010) | Secondary flow in a square duct | Not validated yet: DNS values to be typed in (fast test: corner vortices of 2.7 % of the bulk velocity) |
| Heat in free-surface runs | `vof-heat-stratified-conduction` | Exact: series thermal resistance of a water layer under air (Incropera et al. 2007, §3.1.2) | Heat flux through the layers, temperature at the surface | **Verified** (heat flux within 1e-5 of the series resistance, temperatures within 1e-4 K) |
| Evaporation (Lee model) | `vof-stefan-evaporation` | Exact: the one-dimensional Stefan problem of a vapour layer on a superheated wall (Alexiades & Solomon 1993; Welch & Wilson 2000) | Vapour layer thickness against time, wall heat flux | **Verified** (the layer thicker than exact by 4.6, 1.9, 0.8 and 0.2 % of its growth on 20, 40, 80 and 160 cells) |
| Evaporation (Lee model) | `vof-sucking-interface` | Welch & Wilson (2000), J. Comput. Phys. 160; exact similarity solution | Interface position against time for water and steam at 5 K superheat | Not validated yet: their values to be digitised |
| Condensation (Lee model) | `vof-film-condensation` | Exact: Nusselt's film condensation on a vertical plate (Nusselt 1916; Rohsenow 1956) | Film thickness δ(x), local Nusselt number, condensate flow | Not validated yet: no run set up beyond the case |
| Evaporation (Lee model) | `vof-bubble-growth-superheated` | Scriven (1959), exact; Florschuetz, Henry & Rashid Khan (1969); Dergarabedian (1953) | Bubble radius against time in superheated water at 2 K and 5 K | Not validated yet: measurements to be digitised |
| DEM (colliding spheres) | `dem-chung-ooi-benchmarks` | Chung & Ooi (2011), Granular Matter 13: benchmark tests of DEM contact models | Tests 1–2 exact (Hertz contact duration, largest overlap and force); tests 3–8 (restitution, oblique and spinning impacts) to copy from the paper | **Partial**: tests 1–2 within 0.01 % of Hertz for four materials; restitution and gross-sliding impacts within 0.1 % of exact values (unit tests, not the paper's inputs); tests 3–8 as the paper sets them not run |
| DEM (colliding spheres) | `dem-angle-of-repose` | Zhou, Xu, Yu & Zulli (2002), Powder Technol. 125 | Angle of repose against sliding and rolling friction, sphere size and container thickness | Not validated yet: data to be digitised (fast test: a heap forms, no angle compared) |
| DEM (colliding spheres) | `dem-hopper-discharge` | Beverloo, Leniger & van de Velde (1961), Chem. Eng. Sci. 15 | Discharge rate against orifice diameter (C, k of Beverloo's law) | **Partial**: 3D silo of 55 125 spheres, fitted C = 0.591 and k = 1.83 inside the literature's 0.55–0.65 and 1–2; rates 7–19 % below C = 0.58, k = 1.4 (planned 10 % met by one orifice of four) |
| DEM with flow (two-way) | `dem-fluidised-bed` | Ergun (1952); Wen & Yu (1966); Richardson & Zaki (1954) | Minimum fluidisation velocity, bed expansion, momentum balance of the bed | Not validated: minimum fluidisation 15.8 mm/s, 3.0 times Ergun's and 4.5 times Wen & Yu's (mostly because the drag carries the whole buoyant weight: the flow has no volume fraction); fluidised pressure drop 0.985–0.997 of the buoyant weight per area (within the 5 % planned); momentum conserved to 0.2 % |
| EARSM k-ω | `fv-flat-plate-earsm` | NASA TMR 2-D zero-pressure-gradient flat plate; Rumsey, Smith & Huang (AIAA 2010-4742) | C_f at x = 0.97 against TMR's SST and SA values; the model's exact log-layer −a₁₂ = 0.2953 | Not validated yet (fast test: −0.9 % against TMR's SST at y⁺ 40) |
| Reynolds stress (SSG/LRR-ω) | `fv-flat-plate-rsm` | NASA TMR flat plate, SSG/LRR-RSM-w2012 results | C_f at x = 0.97, velocity profile | Not validated yet: TMR's SSG/LRR plate results to be typed in (fast test: −6.5 % against TMR's SST on a small mesh) |
| EARSM k-ω | `fv-earsm-square-duct` | Gavrilakis (1992); Huser & Biringen (1993); Pinelli et al. (2010) | Secondary flow in a square duct: corner vortices, their strength against the bulk velocity | Not validated yet (fast test: 1.7 % of the bulk velocity, mirror-symmetric) |
| Reynolds stress (SSG/LRR-ω) | `fv-rsm-square-duct` | Gavrilakis (1992); Huser & Biringen (1993); Pinelli et al. (2010) | Secondary flow in a square duct | Not validated yet (fast test: 2.6 % of the bulk velocity) |
| Reynolds stress (SSG/LRR-ω) | `fv-rsm-naca0012` | NASA TMR 2-D NACA 0012 (M 0.15, Re 6 million): CFL3D, FUN3D and TAU results for this model | C_L and C_D at the TMR angles of attack on the 897×257 grid | Not validated yet: TMR values in reference.csv; case to be run on the TMR grid |
| Broadband noise sources | `acoustics-proudman-isotropic` | Exact: Proudman (1952) acoustic power of isotropic turbulence | Acoustic power per volume and its level in dB | Not validated yet (fast test: hand calculation) |
| Broadband noise sources | `acoustics-broadband-jet` | Brown & Bridges (2006), NASA/TM-2006-214234 (SHJAR, set points 3 and 7) | Where the jet's noise sources sit and how they scale with the jet speed | Not validated yet: data to be digitised |
| Broadband noise sources | `acoustics-curle-plate` | Farabee & Casarella (1991), Phys. Fluids A 3 | Wall pressure fluctuations and surface acoustic power of a flat-plate boundary layer | Not validated yet: skeleton; FluidCraft's own closure of the surface power |
| Solar load | `solar-position-noaa` | Exact: NREL SPA (Reda & Andreas 2004) and Meeus (1998) example 25.a | Solar zenith and azimuth, declination | **Verified** (two worked examples, every angle within 0.006°) |
| Solar load | `solar-flat-roof-flux` | Exact with given irradiance; ASHRAE Handbook – Fundamentals (2021), ch. 14, Atlanta in July | Absorbed solar flux on a flat roof | **Verified** (given irradiance: exact to round-off; ASHRAE's clear sky: 927.6 against 928.5 ± 3.1 W/m²) |
| Solar load | `solar-heated-room` | Candidate: IEA EBC Annex 58 twin houses (Strachan et al. 2016) | Air and surface temperatures of a sunlit room | Not validated yet: skeleton, measurement still to be chosen |
| Reacting flow | `fv-adiabatic-flame-methane` | Exact: NIST-JANAF tables (Chase 1998), 2327.2 K for complete burning | Adiabatic flame temperature of stoichiometric methane–air | **Verified** (gas from 298.15 K through a reactor: 2324.8 K, −0.10 %) |
| Reacting flow | `fv-psr-one-step` | Exact: stirred-reactor balances (Turns 2012, §6.4) with Westbrook & Dryer (1981) | Steady temperature and composition of a perfectly stirred reactor | **Verified** (six reactors down to the blow-out within 0.3 K of the exact balance; it goes out between 1.67 and 1.54 ms, as the balance does) |
| Reacting flow | `fv-premixed-flame-speed-methane` | Vagelopoulos & Egolfopoulos (1998), Proc. Combust. Inst. 27 | Laminar burning velocity of methane–air against the equivalence ratio | Not validated yet: data to be digitised; one-step chemistry runs 3–4× too slow today |
| Reacting flow | `fv-sandia-flame-d` | Barlow & Frank (1998), Proc. Combust. Inst. 27; TNF workshop archive | Mixture fraction, temperature and major species on the axis and radially | Not validated yet: data to be transcribed |
| Reacting flow | `fv-fire-sandia-methane-pool` | Tieszen et al. (2002), Combust. Flame 129; MaCFP (Brown et al. 2018) | Mean and rms velocities above a 1 m methane pool fire | Not validated yet: MaCFP data to be fetched |
| Liquid film | `film-falling-nusselt` | Exact: Nusselt (1916) | Thickness, mean velocity and surface velocity of a film falling down an inclined plate | **Verified** (12 faces, through the case contract: thickness, mean and surface velocity within 1e-5) |
| Liquid film | `film-shear-driven` | Exact: the Couette lubrication film, h = √(2μq/τ) | Thickness and velocities of a film driven by the gas's shear | **Verified** (shear given, on 5, 20 and 80 faces: thickness and velocities within 1e-5; under a solved gas flow within 1e-3) |
| Liquid film | `film-spray-impingement-plate` | Mundo, Sommerfeld & Tropea (1995), Int. J. Multiphase Flow 21 | Splash onset, the deposited share and the secondary droplets of droplets hitting a plate | Not validated yet: data to be digitised |
| Liquid film | `film-edge-separation` | Friedrich et al. (2008), J. Fluids Eng. 130 | Share of a shear-driven film that separates at a sharp edge | Not validated yet: data to be digitised; the film has no separation model yet |
| Free-surface rotating zones | `vof-rotating-tank-paraboloid` | Exact: the solid-body paraboloid h = h₀ + ω²r²/(2g) | Surface heights across a closed tank turning as a solid body | **Verified** (the worst ring off by 1.2 % of the rise with a frozen rotor and 0.9 % with a sliding mesh and where the whole mesh turns; on finer meshes 1.3, 1.2 and, by the step, 0.2 to 3.3 %) |
| Free-surface rotating zones | `vof-stirred-tank-vortex` | Scargiali et al. (2013), Ind. Eng. Chem. Res. 52 and Chem. Eng. Trans. 32 | Power of a Rushton turbine in a tank without baffles, and the speed at which the vortex reaches its blades | **Partial**: the power on the tank 4 to 11 % over the measurement, the vortex up to a fifth too deep, mostly under a flat lid; the turbine's torque about a fifth higher than the tank's |
| Free-surface rotating zones | `vof-kcs-self-propulsion-sliding` | Hino et al. (eds., 2021), Tokyo 2015 workshop (case number to be checked) | KCS self-propulsion with a sliding-mesh KP505 propeller in calm water | Not validated yet: skeleton, data to be digitised |
| γ-Re_θ transition | `fv-t3a-gamma-retheta` | ERCOFTAC T3A (Roach & Brierley 1992) | Start and end of transition against the cited values; skin friction against flat-plate laws | Not validated yet (fast test: onset Re_x −0.7 %, end +7.4 %) |
| γ-Re_θ transition | `fv-t3b-gamma-retheta` | ERCOFTAC T3B (Roach & Brierley 1992) | Start and end of transition against the cited values; skin friction against flat-plate laws | Not validated yet (fast test: transition ahead of T3A) |
| γ-Re_θ transition | `fv-nlf0416-gamma-retheta` | Somers (1981), NASA TP-1861; 1st AIAA Transition Modeling and Prediction Workshop, case 2 | Lift, drag and transition places on the NLF(1)-0416 airfoil | Not validated yet: skeleton, no airfoil grid yet, data to be digitised |
| Elliptic-blending k-ε | `fv-channel-ebke` | Moser, Kim & Mansour (1999), Re_τ 395 and 590; Dean (1978) | Skin friction and the log-law constant; DNS profiles | Not validated yet (fast test: C_f +0.9 % and +2.4 % against Dean); profiles to be digitised |
| Elliptic-blending k-ε | `fv-flat-plate-ebke` | NASA TMR zero-pressure-gradient plate (Rumsey et al. 2010); White | Skin friction at x = 0.97 against TMR's SST and SA | Not validated yet (fast test: +19.5 % against SST, a known gap) |
| Eulerian multiphase | `eulerian-terminal-slip` | Exact for the drag law (Tomiyama et al. 1998) | Slip velocity of a uniform bubble swarm, net flux, hydrostatic balance | **Verified** (slip 0.24896 m/s to 1.8e-13) |
| Eulerian multiphase: population balance | `eulerian-pb-smoluchowski-constant` | Exact: Smoluchowski (1917) constant kernel; Scott (1968) | Bubble number, mean volume and Sauter diameter at τ = 1, 3, 10 | **Verified** (number −0.17 %; Sauter +0.6 to +2.0 %; mean volume +11 to +24 % with ratio-2 classes) |
| Eulerian multiphase: population balance | `eulerian-pb-breakage-constant` | Exact: Ziff & McGrady (1985); McCoy & Madras (2003) | Number, second moment, Sauter diameter and top class at γt = 2 | **Verified** (number −1.55 %, second moment +1.9 %, Sauter +0.43 %) |
| Eulerian multiphase: drift flux | `eulerian-drift-flux-ishii` | Zuber & Findlay (1965) with the constants of Ishii (1977, ANL-77-47): a correlation | Gas hold-up of a 2-D bubble column at j_g = 0.01 and 0.02 m/s | **Partial** (−7.4 % and −9.4 %; +1.1 % with the lateral forces off; a correlation, not measurements) |
| Eulerian multiphase | `eulerian-bubble-column-deen` | Deen, Solberg & Hjertager (2001), Chem. Eng. Sci. 56 | PIV mean gas and liquid velocities and liquid rms in a square bubble column | Not validated yet: no open table found (smoke test: hold-up 0.0196 against 0.0201 from the drift-flux balance) |
| Eulerian multiphase | `eulerian-subsea-bubble-plume` | Milgram (1983), J. Fluid Mech. 133 | Centreline water velocity and plume width against height above a subsea gas release | Not validated yet: no open table found (gas expansion is checked in `eulerian-subsea-plume-expansion`) |
| Eulerian multiphase | `eulerian-bubbly-pipe-flow` | Wang, Lee, Jones & Lahey (1987), Int. J. Multiphase Flow 13 | Radial void fraction (wall peak) and liquid velocity in bubbly pipe upflow | Not validated yet: no open table found |
| Liquid film heat | `film-heated-wall` | Exact: conduction through the film in series with the gas (Incropera et al. 2007, ch. 3) | Film temperature, surface temperature and heat flux of a still film on a heated wall | **Verified** (the exact steady solution to round-off, the gas's h given) |
| Liquid film heat | `film-evaporation-plate` | Chilton & Colburn (1934); laminar flat-plate Sherwood number (Incropera et al. 2007, ch. 7) | Evaporation rate of a water film into dry air, mass and heat budgets | Not validated yet (fast test: the Chilton–Colburn rate to 1e-7) |
| Film icing | `film-icing-messinger` | Messinger (1953) by hand; Myers (2001), AIAA J. 39 | Freezing fraction and surface temperature; the time and ice thickness at which rime turns to glaze | **Verified** (n = 0.2753 to 1e-9; Myers's example: glaze after 45.80 s on 2.576 mm of ice against 45.86 s and 2.58 mm) |
| Film icing | `film-icing-cylinder` | Makkonen (1984), J. Climate Appl. Meteor. 23; ISO 12494:2017 | Ice mass per length on a cylinder in an icing wind against time | Not validated yet: data to be digitised |
| Film icing | `film-sea-spray-icing-vessel` | Kulyakhtin & Tsarau (2014), Cold Reg. Sci. Technol. 104–105; Zakrzewski (1987) | Ice thickness and mass on a vessel's deck and superstructure from sea spray | Not validated yet: data to be digitised |
| Material properties | `props-air-transport` | Lemmon & Jacobsen (2004), Int. J. Thermophys. 25, Table V | Viscosity and thermal conductivity of air against the paper's check values | **Verified** (within 2e-5 of Table V, which holds the equations' own values) |
| Material properties | `props-water-viscosity` | IAPWS R12-08 (2008), Table 4 | Viscosity of liquid water and steam at the release's 11 check points | **Verified** (all 11 values within 1e-6 μPa·s; the table checks the implementation, not the physics) |
| Material properties | `fv-heated-pipe-variable-properties` | Sieder & Tate (1936), Ind. Eng. Chem. 28; Kays, Crawford & Weigand (2005) | Mean Nusselt number and friction factor of heated laminar flow with μ(T) | Not validated yet: the pipe is to be set up (fast test: the friction ratio follows (μ_w/μ_b)^0.58) |
| FSI: finite-element solid | `solid-cantilever-elastica` | Exact: Bisshopp & Drucker (1945), Q. Appl. Math. 3 | Tip deflection of a cantilever under a large end load | **Verified** (within 0.3 % at PL²/EI = 1 and 3) |
| FSI: finite-element solid | `fsi-turek-hron-csm1` | Turek & Hron (2006), LNCSE 53 (FeatFlow benchmark values) | Static tip displacement of the flag under gravity | **Validated** (ux, uy: 16 × 2 −1.55 %, −0.89 %; 64 × 8 +0.26 %, +0.14 %; 128 × 16 +0.43 %, +0.24 %, the straight root of the block; the benchmark lies between the blocks of 0.35 and 0.35101 m, 78 % of the way to the longer one) |
| FSI: finite-element solid | `fsi-turek-hron-csm2` | Turek & Hron (2006), LNCSE 53 | Static tip displacement of a stiffer flag | **Validated** (ux, uy: 16 × 2 −1.59 %, −0.92 %; 64 × 8 +0.27 %, +0.15 %; 128 × 16 +0.45 %, +0.25 %; same root geometry as CSM1) |
| FSI: finite-element solid | `fsi-turek-hron-csm3` | Turek & Hron (2006), LNCSE 53 | Tip displacement amplitude and frequency of the flag swinging under gravity | **Validated** (frequency 1.0979 Hz at dt 0.01 against the benchmark's 1.0978; at 32 × 4, dt 0.005 the benchmark's 1.0995 Hz lies between 1.0949 and 1.1008 Hz of the two roots; means and amplitudes within 2.2 %) |
| Mooring lines: dynamic | `mooring-dynamic-static-catenary` | Exact: Irvine (1981), elastic catenary | Static fairlead tensions and shape of a dynamic line against the catenary | **Verified** (slack line H −0.11 %, V −0.04 %; fully suspended H −0.031 %, V −0.018 %) |
| Mooring lines: dynamic | `mooring-dynamic-string-frequency` | Exact: f = (1/2L)√(T/m) | Lowest transverse frequency of a taut string | **Verified** (0.7919 Hz against 0.7906 Hz, +0.17 %; energy drift 2.6e-10) |
| Mooring lines: dynamic | `mooring-dynamic-oscillated-cable` | Bergdahl, Palm, Eskilsson & Lindahl (2016), J. Mar. Sci. Eng. 4(1), 5, doi:10.3390/jmse4010005 (Lindahl's 1985 Chalmers data, tables 3, 7, 8) | Top tension of a hanging cable whose top is oscillated | **Validated** (30 measured maximum tensions: mean error 2.6 %, largest 6.8 %, R² 0.987; static tension −0.7 %) |
| Mooring lines: dynamic | `mooring-dynamic-deepcwind-decay` | Robertson et al. (2014), NREL/TP-5000-60601 | Surge decay period and damping of the moored OC4 DeepCwind semi-submersible | Not validated yet: no open reference found (fast test: surge period 87.43 s against 87.07 s quasi-static, 0.4 %) |
| Eulerian multiphase: size classes | `eulerian-pipe-bubble-size-evolution` | Lucas, Krepper & Prasser (2005), Int. J. Multiphase Flow 31; Prasser et al. (2007), Nucl. Eng. Des. 237 | Bubble size distributions and radial gas fraction along a vertical air–water pipe | Not validated yet: no open table found (smoke test: gas volume kept to round-off, Sauter mean 3.07 to 6.08 mm) |
| Eulerian multiphase: heat | `eulerian-heated-particles-relaxation` | Exact: Ranz & Marshall (1952) time constant for uniform fields | Temperature difference between particles and liquid against exp(−t/τ) | **Verified** (matches to 5e-14) |
| Eulerian multiphase: gas expansion | `eulerian-subsea-plume-expansion` | Milgram (1983), J. Fluid Mech. 133 | Plume velocity and width against height above a deep gas release, with the gas expanding | Not validated yet: no open table of Milgram's data found (fast test: gas flux ratio +0.2 % from Boyle's law at 10 m, +0.8 % at 18 m) |
| Scale-resolving turbulence with a free surface | `vof-des-hydraulic-jump` | Murzyn & Chanson (2009), Environ. Fluid Mech. 9 | Free-surface fluctuations, void fraction and toe oscillation of a hydraulic jump | Not validated yet: set-up to build, data to be digitised |
| Scale-resolving turbulence with a free surface | `vof-les-plunging-breaker` | Ting & Kirby (1995), Coastal Eng. 24 | Undertow and turbulence intensity under a plunging breaker | Not validated yet: set-up to build, data to be digitised |
| Scale-resolving turbulence with a free surface | `vof-des-surface-piercing-cylinder` | Chaplin & Teigen (2003), J. Fluids Struct. 18 | Run-up and wake of a vertical surface-piercing cylinder in steady flow | Not validated yet: set-up to build, data to be digitised |
| Turbulence damping at the interface | `vof-interface-damping-stratified` | Fabre, Masbernat & Suzanne (1987), Multiphase Sci. Technol. 3 | Velocity and turbulence profiles of stratified air–water channel flow | Not validated yet: set-up to build, data to be digitised |
| Local viscosity in turbulence models | `turbulent-pipe-heated-viscosity-correction` | DNS of Modesti & Ceci (arXiv:2611.14276, Table 1); Sieder & Tate (1936) and Petukhov (1970) not compared | Wall friction over Dean's of water heated at the wall | **Partial** (+8.7 % against the nearest DNS case, +16.8 % without the local viscosity; DNS table read by automated extraction; Petukhov's formula unconfirmed) |
| Local viscosity in turbulence models | `turbulent-pipe-shear-thinning-dodge-metzner` | Dodge & Metzner (1959), AIChE J. 5 | Fanning friction factor of a shear-thinning fluid in turbulent pipe flow | Not validated yet: data to be digitised (fast test: channel f 5.86e-3 against 4.51e-3 from the pipe correlation) |
