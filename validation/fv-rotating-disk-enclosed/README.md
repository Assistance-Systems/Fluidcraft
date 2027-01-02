# Enclosed rotating disk: moment coefficient (`fv-rotating-disk-enclosed`)

Full write-up: [VALIDATION.md, a disk in a closed casing](../../VALIDATION.md#rotating-parts-a-disk-in-a-closed-casing-daily--nece).

## Purpose
A disk turning inside a closed casing (a pump's impeller shroud, a turbine disk, a viscous
coupling) is the classic check of the torque a rotating wall feels, from laminar Couette flow in
a thin gap to turbulent boundary layers on disk and casing with a core of liquid that turns at a
good third of the disk's speed. It exercises turning walls, a rotating zone round the disk, the
report of a moment and, in the turbulent regimes, k-ω SST in a strongly swirling flow.

## Reference
J. W. Daily and R. E. Nece (1960) measured the torque on disks of radius a in closed cylindrical
casings, with gaps s of 0.0255, 0.0637, 0.115 and 0.217 a on both faces and Re = ω a²/ν from 1e3
to 1e7. They found four regimes (laminar or turbulent, with the layers on disk and casing merged
or apart) and fitted a law for the moment coefficient C_M = 2 T / (ρ ω² a⁵) to the measurements in
each. reference.csv has the four laws, as open sources quote them. The torque is that of the
regime with the largest value.

## Set-up
`fv/tests/rotating_disk_enclosed.rs`: one face of the disk and half its rim as a wedge of 4° with
rotational periodic sides, on a grid of rings that gets finer towards all walls. Disk, rim and
shaft turn as walls (`rotating`), or stand in a rotating zone that holds all of the liquid
(`with_zone`); the casing is at rest. Laminar up to Re 1e5, k-ω SST with the first cells at y+ 1
from Re 1e5. The liquid starts with 0.4 of the disk's speed. The momentum is relaxed by 0.85 and
the turbulence by 0.8: the solver's own 0.6 takes four times as many iterations in the narrow gaps,
and with 0.95 the liquid in the widest one never comes to rest.

## Results
With the version after 0.14.0. The torque against the measured law, in per cent, k-ω SST, 6784 cells
(8576 from Re 3e6):

| Gap s/a | Re 1e5 | 3e5 | 1e6 | 3e6 | 1e7 |
|---|---|---|---|---|---|
| 0.0255 | +10.8 | +1.4 | +1.0 | +4.8 | +6.8 |
| 0.0637 | +9.0 | +8.6 | +2.0 | +0.9 | +2.5 |
| 0.115 | +5.3 | +6.4 | +0.2 | −0.4 | +1.1 |
| 0.217 | +3.5 | +5.3 | −0.7 | −1.7 | −0.2 |

Laminar, 4400 cells:

| Gap s/a | Re 1e3 | 1e4 | 1e5 |
|---|---|---|---|
| 0.0255 | +2.9 | +12.8 | +4.7 |
| 0.0637 | +15.7 | +1.1 | +5.3 |
| 0.115 | −5.5 | +0.1 | +7.3 \* |
| 0.217 | −2.1 | −0.5 | +5.4 \* |

\* Never at rest: the mean over the second half of the run, in which the disk's torque swings by ±3
% (gap 0.115) and ±4 % (gap 0.217), and the casing takes up 3 and 8 % less than the disk gives.

At Re 1e6 to 1e7 the torque is within −1.7 and +6.8 % of the measurements for all four gaps. The
large differences stand at the borders between two regimes (Re 1e4 with the narrowest gap, 1e3 with
the next), where the flow passes gradually from one law to the other and the laws have a corner, and
at Re 1e5, where the measured flow is still laminar and k-ω SST is not. A rotating zone and a
turning wall give the same torque to 0.02 %. At Re 1e6 and the gap 0.115 the torque moves by +0.1 %
with half the cells each way (1696) and by −0.1 % with twice as many (27 136), where the casing
takes up 99 % of the disk's torque after 3800 iterations.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* The laws are fits, with their own scatter of some per cent; the measured points are not tabled
  in an open source.
* Half the rim and one face are run, so the flow is the same on both sides of the disk.
* The turning core needs thousands of iterations with the widest gap.

## How to run
`cargo xtask validate fv-rotating-disk-enclosed` (seconds), `--tier standard` (eight turbulent
disks, about 20 minutes on four processors), `--tier full` (three grids, the whole chart and the
curvature correction, an hour and a half more).

## Sources (clean-room)
* J. W. Daily and R. E. Nece, "Chamber dimension effects on induced flow and frictional
  resistance of enclosed rotating disks", *Journal of Basic Engineering* 82(1), 217–230, 1960; the
  laws as quoted in the report <https://core.ac.uk/download/159151628.pdf>.
* S. Poncet, M. P. Chauve and R. Schiestel, "Turbulent rotating disk flow with inward
  throughflow", *Physics of Fluids* 17, 075110, 2005, <https://arxiv.org/pdf/1305.2882>.
* docs/models/rotating-frames.md.
