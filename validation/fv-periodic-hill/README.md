# Periodic hill, Re_H = 10 595 (`fv-periodic-hill`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Separated turbulent flow over one hill of an endless row of hills in a channel: the flow
separates on the lee side of the hill, reattaches on the flat floor between the hills and
accelerates up the next hill. It is the standard test of RANS models and of LES on separation
from a curved surface with no fixed separation point, and it needs a streamwise periodic pair
held at a bulk velocity, the flow drive of the pressure-based finite-volume solver (`fv_rans`;
Fluent: *periodic flow with specified mass flow rate*; STAR-CCM+: *fully developed flow*).
Users rely on it to judge how far a RANS model can be trusted on separated flow.

**Not run yet.** The quick run is a smoke test of the periodic machinery only (a skewed
channel that repeats along x, see How to run); the hill itself has to be meshed and run, and
reference.csv filled in, before the case can say anything about the hill.

## Reference
* M. Breuer, N. Peller, Ch. Rapp and M. Manhart, "Flow over periodic hills – Numerical and
  experimental study in a wide range of Reynolds numbers", *Computers & Fluids* 38(2),
  433–457, 2009: LES with two independent codes at Re_H = 10 595, DNS at lower Reynolds
  numbers, and experiments. Kind: high-resolution LES (code-to-code), backed by experiment.
* ERCOFTAC Knowledge Base, Underlying Flow Regime UFR 3-30, "2D periodic hill flow": the
  geometry (the hill's contour as piecewise cubic polynomials), the flow parameters and the
  reference data files.
* J. Fröhlich, C. P. Mellen, W. Rodi, L. Temmerman and M. A. Leschziner, "Highly resolved
  large-eddy simulation of separated flow in a channel with streamwise periodic
  constrictions", *Journal of Fluid Mechanics* 526, 19–66, 2005 (the earlier LES of the same
  geometry and Reynolds number).
* Ch. Rapp and M. Manhart, "Flow over periodic hills: an experimental study", *Experiments in
  Fluids* 51(1), 247–269, 2011 (the experiments).

What to compare (from Breuer et al. 2009 or the UFR 3-30 data): the separation and the
reattachment point on the lower wall (x/h), the skin friction coefficient along the lower
wall, and the profiles of the mean streamwise and vertical velocity and of the Reynolds
stresses at the stations of the database (x/h = 0.05 to 8). No values are typed in yet:
reference.csv must get each value from the paper's tables or the database's files, with the
table or file named, and the database's terms of use must be read first (see
validation/references.md).

## Set-up
To be built from the UFR 3-30 description:

* Hill height h; one period of the row: 9h long, the channel 3.035h high above the flat
  floor, 4.5h across (LES; a RANS run can be 2D, one cell across with empty sides). Hill
  contour from the polynomials of the description.
* Re_H = U_b h / ν = 10 595, with U_b the bulk velocity through the cross-section at the hill
  crest.
* Boundaries: no-slip walls top and bottom; the inflow and outflow ends joined by a
  translational periodic pair (`periodic.add`, shift 9h along x, found from the mesh) with a
  flow drive holding the bulk velocity (`"drive": {"type": "bulk_velocity", "velocity": U_b}`,
  scaled to the crest's cross-section, or a mass flow); for LES, the two sides across the
  channel joined by a second pair without a drive.
* Turbulence: RANS (k–ω SST and the other models of `fv_rans`), wall-resolved (y+ ≈ 1 on both
  walls). Steady; converge on the bulk velocity and the wall force rather than on the
  residuals.
* Mesh: a body-fitted mesh of the period whose two ends match face by face (the pair requires
  it); refine near both walls and in the shear layer behind the crest; three meshes with a
  refinement ratio of 2 for the grid study.

## Results
None yet.

## Tolerances
None yet. When reference values are typed in, compare the separation and reattachment points
and the skin friction with the spread between the two LES of Breuer et al. (2009) as the band,
and keep the first checks informational until a grid study of the RANS runs is done.

## Known limitations
* Not run: no hill mesh in the repository yet, and no RANS results.
* The periodic pair needs both ends meshed alike, face by face (no non-conformal periodic
  pairs).
* The LES models are another agent's work; a 3D LES of the hill needs them and the spanwise
  pair.

## How to run
`cargo xtask validate fv-periodic-hill` runs the smoke test (quick tier):
`cargo test -p fluidcraft-fv --test periodic a_periodic_pair_is_an_ordinary_face_in_disguise`,
a skewed channel that repeats every length, closed by a periodic pair and held at bulk velocity
1, which must give the discrete solution of two periods. It is not the hill.

## Sources (clean-room)
* M. Breuer, N. Peller, Ch. Rapp and M. Manhart, *Computers & Fluids* 38(2), 433–457, 2009.
* ERCOFTAC Knowledge Base Wiki, UFR 3-30, "2D periodic hill flow" (public description).
* J. Fröhlich, C. P. Mellen, W. Rodi, L. Temmerman and M. A. Leschziner, *Journal of Fluid
  Mechanics* 526, 19–66, 2005.
* Ch. Rapp and M. Manhart, *Experiments in Fluids* 51(1), 247–269, 2011.
* S. V. Patankar, C. H. Liu and E. M. Sparrow, "Fully developed flow and heat transfer in ducts
  having streamwise-periodic variations of cross-sectional area", *Journal of Heat Transfer*
  99(2), 180–186, 1977 (the periodic pressure and the drive).
