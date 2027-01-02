<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Curvature correction

Eddy-viscosity models such as k-ω SST and Spalart–Allmaras take the production of turbulence
from the strain rate alone. They do not feel that rotation and curved streamlines change the
turbulence: where the flow's angular momentum grows away from the centre of its turn the eddies
are damped (the convex wall of a bend, the suction side of a rotating passage, a casing that
turns around fluid at rest, the core of a vortex), where it falls away from the centre they are
stirred up (a concave wall, the pressure side of a rotating passage, the gap around a rotor in
a casing at rest). The **curvature correction** (also *rotation/curvature correction*) adds that
to the model: it multiplies the production by a factor between 0 and 1.25 from the rotation of
the flow and from how fast its strain turns along the streamlines. STAR-CCM+: *Curvature
Correction* of the SST and Spalart–Allmaras models; Fluent: *Curvature Correction* in the
viscous model, with its *Curvature Correction Coefficient* (C_scale).

| You have | Curvature correction |
|---|---|
| rotating machinery: pumps, fans, compressors, turbines, stirred tanks, propellers (a rotating zone, walls that turn, a propeller disk with torque, a rotational periodic sector) | on |
| swirling flow: swirlers, burners, cyclones and vortex separators, vortex tubes | on |
| strongly curved passages: U-bends, serpentine cooling channels, sharp bends, turbine blade rows | on |
| wing-tip and other trailing vortices whose core decays too fast | on (it damps the turbulence in the vortex core) |
| a straight channel, a flat plate, a mildly curved body in a free stream | not needed (it leaves straight shear flows as they were) |

It costs little: the rate at which the strain changes along the streamlines, one more pass over
the faces per iteration. It is a setting of the physics, off by default, for k-ω SST (also with the transition model), Spalart–Allmaras and
DES on top of either, on the pressure-based finite-volume solver and on the free-surface solver.

## How it works

Spalart & Shur (1997) multiply the production of the model by

```text
f_rotation = (1 + c_r1) 2r*/(1 + r*) [1 − c_r3 atan(c_r2 r̃)] − c_r1
f_r1       = max(0, min(1.25, 1 + C_scale (f_rotation − 1)))
r*         = S / W
r̃         = 2 W_ik S_jk [DS_ij/Dt + (ε_imn S_jn + ε_jmn S_in) Ω_m] / D⁴,      D² = ½ (S² + W²)     (Spalart–Allmaras)
r̃         = 2 W_ik S_jk [DS_ij/Dt + (ε_imn S_jn + ε_jmn S_in) Ω_m] / (W D³), D² = max(S², 0.09 ω²) (SST)
```

with the strain rate S_ij and the vorticity W_ij of the velocity gradient (W_ij includes the
rotation of the frame), S = √(2 S_ij S_ij), W = √(2 W_ij W_ij), c_r1 = 1, c_r3 = 1, and c_r2 = 12
for Spalart–Allmaras (SA-RC, Shur et al. 2000) or 2 for SST (SST-CC, Smirnov & Menter 2009).
r* compares strain and vorticity: 1 in a plane shear flow, below 1 where rotation outweighs the
strain. r̃ is the rate at which the principal axes of the strain turn relative to the vorticity:
0 in a plane shear flow, the curvature of the streamlines otherwise. In a plane shear flow
f_r1 = 1 and the model is the one calibrated.

* **Which production.** SST: the production of both k and ω. Spalart–Allmaras: the production
  term c_b1 S̃ ν̃.
* **Limits.** Shur et al. (2000) leave the Spalart–Allmaras factor unlimited; FluidCraft keeps
  both models within Smirnov & Menter's 0 and 1.25, so the production is never negative and
  the eddy viscosity is not over-produced.
* **Strength.** C_scale scales the departure of the factor from 1. The automatic value, 1, is
  the published correction (and Fluent's default); a smaller value gives a milder correction.
* **Rotating zones.** FluidCraft solves for the absolute velocity in every frame (see
  [Rotating frames](rotating-frames.md)). The antisymmetric part of the absolute velocity
  gradient already is the vorticity seen from the frame plus the frame's own rotation, which is
  the W of the correction, so only the term in Ω is added in the cells of each rotating zone.
  With it the factor is the same whether a region turns with a zone or not.
* **DS/Dt**, the rate of change of the strain rate following the fluid, is carried by the face
  fluxes the turbulence equations use (relative to the zone's frame, and to the mesh where the
  mesh moves). A transient run adds the change over the time step (first order: the factor is
  evaluated from the flow as it stands, like a source). A steady run takes the convective part
  alone, which is exact for a flow that is steady in its frame.

## Setting it up in Studio

Select the physics (or its *Turbulence* model node). Under the turbulence model, tick
*Curvature correction*; it is offered for k-ω SST, SST with the transition model,
Spalart–Allmaras and DES, and greyed out (with the reason on hover) for the two-fluid solver and
for a compressible gas. While it is on, *Curvature correction strength* shows C_scale, *Auto* at
1; type another value to set it (shown as *set by you*), *Reset* hands it back. Hover a label
for the STAR-CCM+ and Fluent names.

## Commands and case file

```json
{"command": "curvature_correction.set", "physics": "Fluid", "on": true}

{"command": "curvature_correction.set", "physics": "Fluid", "scale": 0.5}

{"command": "value.reset", "node": "physics/Fluid/curvature_correction", "field": "scale"}

{"command": "curvature_correction.set", "physics": "Fluid", "on": false}
```

A strength switches the correction on; it must be a number above zero. In the case file the
physics gets one more line; files without it load as before, without the correction:

```toml
[[setup.physics]]
name = "Fluid"
turbulence = "k_omega_sst"
curvature_correction = {}                # on, automatic strength 1
# curvature_correction = { scale = 0.5 } # on, a milder correction set by you
```

## Results

* **Curvature correction factor** in every cell: the factor on the production, 1 where the
  correction changes nothing, below 1 where it damps the turbulence, up to 1.25 where it raises
  it.
* The run's end notes give the form (SST-CC or SA-RC), the range and mean of the factor, and the
  share of the cells where it damps or raises the production by more than 10 %.

## Checks

| Rule | Severity | When |
|---|---|---|
| `physics.curvature_correction_scale` | error | a strength that is not a number above zero (fix: the published strength 1) |
| `physics.curvature_correction_unused` | warning | the correction is on, but the run would go without it: another turbulence model, the two-fluid solver or a compressible gas (fix: switch it off) |
| `bp.physics.curvature_correction` | advice | something in the setup turns the flow (a rotating zone, a wall that turns on its own, a propeller disk with torque, a rotational periodic pair) and SST, Spalart–Allmaras or DES runs without the correction (fix: switch it on). Sources: Spalart & Shur (1997); Shur et al. (2000); Smirnov & Menter (2009) |

## Limitations

* The pressure-based finite-volume solver with one fluid and the free-surface (VOF) solver apply
  it, both on the processor: a run with the correction does not go to the graphics card. The
  density-based and the two-fluid solver run without it, and so do k-ε, k-ω (Wilcox), LES and
  laminar runs (the check says so). The lattice Boltzmann method has no RANS models.
* Under a free surface the factor comes from the one velocity that water and air share. At the
  surface it feels the strain between the two, whatever the water does: judge it in the water.
* The advisor sees only what the setup says turns the flow. A curved duct, a U-bend or a
  cyclone fed through a tangential inlet does not show in the setup: switch the correction on
  yourself for those.
* DS/Dt needs the gradient of the strain rate, a second derivative of the velocity. On coarse
  meshes it is noisy, and so is the factor; look at the field before trusting a strong
  correction in a few cells.
* Where the flow is nearly irrotational beside its strain (a free vortex, the core of a
  Taylor–Couette flow with nearly constant angular momentum) the factor sits at one of its
  limits. With SST it follows the sign of the small vorticity there and can jump between 0 and
  1.25 from cell to cell; this is the published form.
* In a rotating zone Spalart–Allmaras takes its vorticity (in S̃) from the absolute velocity,
  frame rotation included. Without the correction that alone makes it respond to the rotation,
  in a rotating channel the wrong way round (more eddy viscosity on the stable side); the
  correction outweighs it.
* A restart file of 0.13.0 or before does not hold the strain rate of the previous step: a
  transient run that goes on from one takes the convective part of DS/Dt alone in its first step.
* The measured rotors that are run as sectors
  ([VALIDATION.md](../../VALIDATION.md#rotating-parts-with-the-curvature-correction)) are runs with
  0.13.0, which took the strain rate across a rotational periodic pair as it stands in the other cell.
  DS/Dt and the factor were wrong in the row of cells beside each side. It is turned by the pair's
  angle now, and on those rotors that moved nothing by more than 0.5 %.
* Multiphase rotating machinery (pumps with cavitation) is not covered.

## Validation

* Tests: `cargo test -p fluidcraft-fv --lib curvature` (the factor is 1 in plane shear, below 1
  for rotation that stabilises, above 1 for rotation that destabilises, the strength scales the
  departure, a strain turning in time is felt like a frame turning);
  `cargo test --profile fast -p fluidcraft-fv --test curvature` (the discrete factor of
  circular Couette flow against its closed form, from a frame at rest and one that turns; a
  rotating channel whose stable side is damped; Taylor–Couette flow, raised with the inner
  cylinder turning and damped with the outer one; a frozen-rotor zone that sees the same factor
  as the wall that turns); `cargo test -p fluidcraft-case curvature`;
  `cargo test -p fluidcraft-advisor curvature`; `cargo test --profile fast -p fluidcraft-api
  --test curvature` (the advisor's suggestion and its fix, the commands, a run with the factor
  field, the case check's fix, the glossary). With a free surface: `cargo test --profile fast -p
  fluidcraft-fv --test vof_case_turbulence --test vof_rotation --test vof_turbulence -- curvature
  redone` (the case's correction is the run's, the factor is the same in a frame that turns, a step
  that is taken again gives the same).
* Measured rotors, k-ω SST without and with it on the same grids
  ([VALIDATION.md](../../VALIDATION.md#rotating-parts-with-the-curvature-correction)): an axial
  fan's pressure rise (`fv-fan-fan01`) comes from 8 % over the measurement at its design flow to 4 %
  over it on 120 000 cells, and from 2 % over to 7 % under it on 355 000, and hardly moves from
  1.49 m³/s up; the power number of a stirred tank's thin blades (`fv-stirred-tank-rushton`) goes
  from 8 % to 10 % under it. The torque of a disk in a casing, the thrust and torque of a ship
  propeller and the power and thrust of a wind turbine move by 1.5 % of the measurement or less.
* A tank without baffles (`vof-stirred-tank-vortex`), whose water turns fast in the middle and
  slowly outside: without the correction the turbine takes 2.6 times the measured power, with it the
  tank takes up 7 to 17 % too much and the vortex in the middle is up to 16 % too deep
  ([VALIDATION.md](../../VALIDATION.md#rotating-parts-a-tank-without-baffles)).
* A channel that turns about its span (`fv-rotating-channel`,
  [VALIDATION.md](../../VALIDATION.md#rotating-parts-a-channel-that-turns-about-its-span)), against
  the direct simulations of Brethouwer (2017): with k-ω SST and the correction the friction velocity
  on both walls is within 6.5 % for rotation numbers 2Ωh/U up to 0.65, and one wall is 12 to 13 % off
  at 0.9 and 1.2. Without it both walls get the same, as at rest.
* Not validated yet (set-up and reference recorded): `fv-u-bend` (Monson, Seegmiller &
  McConnaughey 1990).

## Sources

* P. R. Spalart and M. L. Shur, "On the sensitization of turbulence models to rotation and
  curvature", *Aerospace Science and Technology* 1(5), 297–302, 1997.
* M. L. Shur, M. K. Strelets, A. K. Travin and P. R. Spalart, "Turbulence modeling in rotating
  and curved channels: assessing the Spalart–Shur correction", *AIAA Journal* 38(5), 784–792,
  2000.
* P. E. Smirnov and F. R. Menter, "Sensitization of the SST turbulence model to rotation and
  curvature by applying the Spalart–Shur correction term", *ASME Journal of Turbomachinery*
  131(4), 041010, 2009.
* G. Brethouwer, "Statistics and structure of spanwise rotating turbulent channel flow at moderate
  Reynolds numbers", *Journal of Fluid Mechanics* 828, 424–458, 2017,
  <https://arxiv.org/pdf/1612.00254>.
* J. P. Johnston, R. M. Halleen and D. K. Lezius, "Effects of spanwise rotation on the
  structure of two-dimensional fully developed turbulent channel flow", *Journal of Fluid
  Mechanics* 56(3), 533–557, 1972.
* R. Kristoffersen and H. I. Andersson, "Direct simulations of low-Reynolds-number turbulent
  flow in a rotating channel", *Journal of Fluid Mechanics* 256, 163–197, 1993.
* D. J. Monson, H. L. Seegmiller and P. K. McConnaughey, "Comparison of experiment with
  calculations using curvature-corrected zero and two equation turbulence models for a
  two-dimensional U-duct", AIAA Paper 90-1484, 1990.
* Lord Rayleigh, "On the dynamics of revolving fluids", *Proceedings of the Royal Society of
  London A* 93, 148–154, 1917 (the stability criterion for circular flow).
* P. Bradshaw, "The analogy between streamline curvature and buoyancy in turbulent shear flow",
  *Journal of Fluid Mechanics* 36(1), 177–191, 1969.
* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967
  (motion relative to rotating axes).
