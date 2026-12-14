# Sand erosion of a 90° elbow in air (`erosion-elbow-sand`)

## Purpose
Sand carried by a gas through a pipe bend hits the outer wall of the elbow and wears it away:
the classic erosion problem of sand-producing oil and gas wells and of pneumatic conveying.
The case checks the erosion model of the particle solver (impact recording on the walls, the
DNV-RP-O501, Oka and Finnie laws, the erosion and wall thinning rates per face, Grant–Tabakoff
rebound) on the standard laboratory geometry against measurements of where and how fast the
elbow erodes.

**Status: not run yet.** The elbow needs a meshed bend with a developed inlet flow, and the
measurements are still to be digitised. Until then the quick run checks the mechanism the case
rests on: single impacts against each law's formula.

## Reference
* Mazumder, Q.H., Shirazi, S.A. and McLaury, B.S. (2008). Experimental investigation of the
  location of maximum erosive wear damage in elbows. Journal of Pressure Vessel Technology
  130(1), 011303. Experiment: erosion of elbow specimens by sand in single-phase and multiphase
  flows, measured as mass and thickness loss at locations along the elbow, for several fluid
  velocities and for horizontal and vertical flow. Use the single-phase air series.
* Chen, X., McLaury, B.S. and Shirazi, S.A. (2004). Application and experimental validation of
  a computational fluid dynamics (CFD)-based erosion prediction model in elbows and plugged
  tees. Computers & Fluids 33, 1251–1272: elbow erosion measurements compared with a
  CFD-based model (a second data set and a model-to-model check).

Data: measured points in the papers' figures and tables, to be digitised with the figure or
table numbers recorded in reference.csv. The pipe diameter, bend radius, air velocities, sand
size, sand rate and wall material are taken from the papers when the case is set up; none are
assumed here.

**What to compare:** the location (angle along the bend) of the maximum erosion, and the
maximum thickness loss per kg of sand (or penetration rate at the paper's sand rate), per air
velocity.

## Set-up (planned)
* Geometry: the paper's elbow, with a straight pipe of at least ten diameters before it (or a
  developed inlet profile) and a few diameters after it. Give the elbow its own wall boundary,
  so its erosion is reported separately from the straight pipes'.
* Mesh: polyhedral with prism layers; near-wall cells about a particle diameter high or more
  (advisor rule `bp.erosion.near_wall_cells`).
* Physics: steady finite-volume run, k-ω SST, air at the paper's conditions. Particles:
  one-way coupling (low loading; `bp.erosion.loading`), random walk on
  (`bp.erosion.dispersion`), Schiller–Naumann drag, Rebound walls with Grant–Tabakoff
  restitution (`restitution = "grant_tabakoff"`), the outlet Escape.
* Erosion: DNV-RP-O501 with the specimen's material (the steel preset or the paper's
  constants), and Oka with the specimen's Vickers hardness for comparison
  (`boundary.erosion` can give the elbow its own law and material).
* Injector: a surface injector on the inlet at the flow's velocity, sand of the paper's size
  and density 2650 kg/m³, the paper's sand rate as mass flow, and enough parcels for tens of
  impacts per face of the elbow (advisor rule `bp.erosion.impacts_per_face`).
* Read the results from `particles.fates` (the elbow's peak erosion and thinning rates) and the
  *Wall thinning rate* scene on the elbow.

## The quick run: single impacts against the formulas
One sand grain (300 µm, 2650 kg/m³) is released 20 mm above a sticky floor at 20 m/s, head on
and at 30°, in still air on a 2 × 2 × 2 mesh of a 0.1 m box; the floor erodes, stainless steel
316 (7990 kg/m³, Vickers hardness 1.83 GPa). For each law the floor's eroded mass flow must
equal the law's erosion ratio at the recorded impact speed and angle times the grain's mass
flow, the face's erosion rate that divided by the face area, and its thinning rate the rate
over the wall density in mm/year; Finnie's law gives no erosion head on.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (single impacts) | eroded mass against each law's formula, 6 impacts | equal to 1e-9 | formulas (exact) |
| elbow | location and size of the maximum erosion | not run | to be digitised |

## Tolerances
Quick run: the formulas to rounding (1e-9 relative). Elbow (planned): the angle of the maximum
erosion within 10° of the measured one; the peak thickness loss within a factor of 2, the
usual agreement of erosion models with elbow data (Parsi et al. 2014), to be set from the first
runs.

## Known limitations
Impacts are taken at the parcel's centre (no particle radius at the wall); the wall does not
change shape as it erodes; particle–particle collisions and shielding are left out (erosion
too high at high loading); the random walk is isotropic, which overpredicts the impacts of
small particles near walls. The DNV constants are those for sand; sharp and rounded sand erode
differently.

## How to run
Quick run: `cargo xtask validate erosion-elbow-sand`, or
`cargo test -p fluidcraft-particles --test spray single_impacts_erode_as_the_laws_say`.
Under a second.

## Sources (clean-room)
* DNV (2011). Managing sand production and erosion. Recommended Practice DNV-RP-O501,
  Section 7 (Eq. 7.1–7.3, Tables 7-1 and 7-2).
* Oka, Y.I., Okamura, K. and Yoshida, T. (2005). Practical estimation of erosion damage caused
  by solid particle impact. Part 1. Wear 259, 95–101; Oka, Y.I. and Yoshida, T. (2005). Part 2.
  Wear 259, 102–109.
* Finnie, I. (1960). Erosion of surfaces by solid particles. Wear 3(2), 87–103.
* Grant, G. and Tabakoff, W. (1975). Erosion prediction in turbomachinery resulting from
  environmental solid particles. Journal of Aircraft 12(5), 471–478.
* Parsi, M., Najmi, K., Najafifard, F., Hassani, S., McLaury, B.S. and Shirazi, S.A. (2014). A
  comprehensive review of solid particle erosion modeling for oil and gas wells and pipelines
  applications. Journal of Natural Gas Science and Engineering 21, 850–873.
* Mazumder, Shirazi and McLaury (2008) and Chen, McLaury and Shirazi (2004), above.
