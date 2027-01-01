# Actuator disk in open flow: Rankine-Froude momentum theory (`fv-disk-momentum-theory`)

## Purpose
The classic check of an actuator disk (propeller disk, "virtual disk" in STAR-CCM+, fan zone or
actuator disk in Fluent): a uniformly loaded disk in a wide stream accelerates the flow through
it to the mean of the free stream and the far wake, and its slipstream reaches √(1 + C_T) U far
behind it. A braking disk (a wind turbine or porous screen) slows its wake to √(1 − |C_T|) U.
It checks the disk's force, its pressure jump and the slipstream it makes, and with them the
momentum theory that the open-water mode uses to take off the disk's own speed.

## Reference
Momentum theory (exact within the theory: inviscid, no swirl, unbounded):
Rankine (1865), Froude (1889); textbook form in Glauert (1947) and, for braking disks, Burton,
Jenkins, Sharpe & Bossanyi (2011). With C_T = T/(½ρU²A): far wake u_w = U√(1 + C_T), at the disk
u_d = (U + u_w)/2, pressure jump Δp = T/A. A braking disk with axial induction a has
C_T = 4a(1 − a) and u_w = (1 − 2a)U; momentum theory holds up to a = ½ (C_T = 1), beyond which
the turbulent wake state sets in (Glauert 1926). reference.csv holds the theory's values for
C_T = 0.5, 1, 2 and the braking −0.5 and −8/9 (Betz optimum, a = 1/3).

## Set-up
* The disk is a zone of the case: a cylinder with diameter D = 1 m and thickness D/20, its axis
  along x, of the type *Propeller disk* with a given thrust, an even load and no torque.
* The stream has U = 1 m/s, ρ = 1000 kg/m³ and μ = 0.1 Pa·s, a Reynolds number of 10 000 on D.
  The flow is laminar and steady, second order.
* The domain reaches 40 D before, behind and beside the disk, which fills 0.01 % of it. A quarter
  is computed: two symmetry planes go through the axis, and the disk in the case has a quarter of
  the thrust. Inlet at U, outlet at 0 Pa, symmetry on the outer sides.
* The cells across the stream are squares of one size out to 0.8 D from the axis and stretch by
  at most 20 % from one to the next from there on. The size lets the cells with their centres
  inside the disk cover its area exactly (see *Known limitations*).
* Measured: the mean axial speed of the disk's cells, the speed on the axis 20 D behind it, and
  the step in total pressure on the axis from two thicknesses before the disk to two behind.
  A run ends when none of them has moved by more than 0.00005 in 50 iterations.

## Results
Speeds over the stream's, the step in total pressure over ½ρU². In brackets the distance from
momentum theory. 200 to 300 iterations each, on 2027-01-01; the two on 20 cells along the radius with main of
2026-12-26 (03de8259).

| C_T | Cells along the radius | Cells | Speed through the disk | Speed of the wake | Step in total pressure |
|---|---|---|---|---|---|
| 2 | 10 | 185 856 | 1.3717 (+0.41 %) | 1.7319 (−0.01 %) | 1.9986 (−0.07 %) |
| 2 | 20 | 450 560 | 1.3673 (+0.09 %) | 1.7320 (0.00 %) | 1.9997 (−0.01 %) |
| 1 | 5 | 94 743 | 1.2136 (+0.53 %) | 1.4144 (+0.01 %) | 1.0021 (+0.21 %) |
| 1 | 10 | 185 856 | 1.2100 (+0.24 %) | 1.4141 (0.00 %) | 0.9993 (−0.07 %) |
| 0.5 | 10 | 185 856 | 1.1139 (+0.14 %) | 1.2247 (0.00 %) | 0.4997 (−0.06 %) |
| −0.5 | 10 | 185 856 | 0.8529 (−0.07 %) | 0.7072 (+0.02 %) | −0.4997 (−0.06 %) |
| −8/9 | 10 | 185 856 | 0.6728 (+0.92 %) | 0.3342 (+0.26 %) | −0.8884 (−0.06 %) |
| −8/9 | 20 | 450 560 | 0.6751 (+1.27 %) | 0.3345 (+0.35 %) | −0.8888 (−0.01 %) |

The wake is within 0.4 % and the step in total pressure within 0.3 % of the theory in every run. The mean
speed through the disk is within 0.6 % for the propellers and the light turbine, and comes nearer as the
cells get finer. At Betz' limit it is 0.9 to 1.3 % too high, and finer cells do not help. The theory has no friction. Here the
edge of the wake takes up speed from the stream from the disk on, and so more of the stream goes through the disk. On
10 cells along the radius the speed is 0.6 % too high with a tenth of the viscosity, 1.0 % with the case's own and 2.8 %
with ten times as much. A disk half as thick gives 0.9 %.

## Tolerances
Each run asserts the theory itself (tolerances.toml): 1 % on the speed of the wake and on the step in
total pressure, 2 % on the speed through the disk, and 1 % on that too for the propeller on 5 cells.

## Known limitations
* **The disk's area on the mesh.** The thrust goes to the cells whose centres lie inside the
  disk. Square cells do not follow its edge, so these cover a little more or less than its area:
  up to 10 % off with 4 to 8 cells along the radius, 4 % with 10 to 20 and 1.3 % with 20 to 40.
  The thrust is right, but it is spread over that area. By momentum theory 1 % too much takes 0.25 %
  off the speed of a propeller's wake at C_T = 1, and adds 4 % to a turbine's at Betz' limit. This
  case chooses its cells so that the area is right.
* **Room.** With 10 D before the disk and 20 D behind and beside it, the wake of the turbine at
  Betz' limit was 2.2 % too fast 10 D behind the disk. The inlet holds the speed, and the disk's
  pressure reaches it: the stream comes in with 0.3 % too much total pressure, where the wake has
  only a ninth of the stream's left.
* No turbulence. A real wake mixes with the stream round it from a few diameters behind the disk
  on; `fv-disk-wake-lignarolo` is to check that against measurements.
* Beyond C_T = −1 momentum theory has no answer, and this case does not go there.

## How to run
`cargo xtask validate fv-disk-momentum-theory` runs a disk that fills a channel, in seconds.
`--tier standard` adds the propeller with C_T = 1 on 5 cells along the radius (a minute on four cores)
and the five loads on 10 cells (a quarter of an hour), `--tier full` two of them on 20 cells
(half an hour). The runs in open flow are in `api/tests/disk_in_open_flow.rs`.

## Sources (clean-room)
* W. J. M. Rankine, "On the mechanical principles of the action of propellers", *Transactions of
  the Institution of Naval Architects* 6, 13–39, 1865.
* R. E. Froude, "On the part played in propulsion by differences of fluid pressure",
  *Transactions of the Institution of Naval Architects* 30, 390–405, 1889.
* H. Glauert, "A general theory of the autogyro", ARC R&M 1111, 1926.
* H. Glauert, *The Elements of Aerofoil and Airscrew Theory*, 2nd ed., Cambridge University
  Press, 1947.
* T. Burton, N. Jenkins, D. Sharpe and E. Bossanyi, *Wind Energy Handbook*, 2nd ed., Wiley, 2011.
