# Interface damping in a sheared stratified channel (Fabre, Masbernat and Suzanne) (`vof-interface-damping-stratified`)

Status: **not-validated skeleton.** The set-up below is not built yet; the quick run only
exercises the solver's turbulence with a free surface on a closed box. Re-run 2026-12-17 (release build): the quick run passes in 0.7 s (once built). reference.csv holds no published numbers yet and the channel's set-up is not built, so nothing is compared with Fabre et al.'s measurements.

## Purpose
Checks the scale-resolving (or damped RANS) turbulence of the free-surface solver against a
published experiment. Model page: docs/models/free-surface-des.md.

## Reference
J. Fabre, L. Masbernat, C. Suzanne, "Experimental data set no. 7: stratified flow, part I: local structure", Multiphase Science and Technology 3, 1987.

## What to compare
the mean velocity profile in the water and the air, the interface shear and the turbulence level near the surface, with and without interface damping, for the damping factors B = 1 and 10.

## Set-up
a long horizontal channel with air over water, co-current, the wave-free or slightly wavy interface; SST (RANS, with the free-surface turbulence block on) with the interface damping off and on; the point is to see the damping bring the eddy viscosity down in the interface cells.

## Reference data
reference.csv holds no values yet: they are still to be digitised from the paper's figures or
tables, with their uncertainty, before the case can be called anything but not-validated.
