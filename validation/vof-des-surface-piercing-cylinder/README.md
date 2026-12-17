# DES of a surface-piercing cylinder: wave run-up and wake (Chaplin and Teigen) (`vof-des-surface-piercing-cylinder`)

Status: **not-validated skeleton.** The set-up below is not built yet; the quick run only
exercises the solver's turbulence with a free surface on a closed box. Re-run 2026-12-17 (release build): the quick run passes in 0.3 s (once built). reference.csv holds no published numbers yet and the cylinder's set-up is not built, so nothing is compared with Chaplin and Teigen's measurements.

## Purpose
Checks the scale-resolving (or damped RANS) turbulence of the free-surface solver against a
published experiment. Model page: docs/models/free-surface-des.md.

## Reference
J. R. Chaplin, P. Teigen, "Steady flow past a vertical surface-piercing circular cylinder", Journal of Fluids and Structures 18(2), 271-285, 2003, doi:10.1016/j.jfluidstructs.2003.07.009. Alternative: Inoue, Baba, Himeno 1993 (details to be checked before use).

## What to compare
the free-surface elevation (run-up at the front, drawdown at the sides and behind) as a function of the Froude number, the drag, and the wake's mean velocity and fluctuations.

## Set-up
a vertical circular cylinder in a channel, uniform inflow at the paper's Froude and Reynolds numbers; SST-DDES with the free-surface solver, statistics after the wake has developed.

## Reference data
reference.csv holds no values yet: they are still to be digitised from the paper's figures or
tables, with their uncertainty, before the case can be called anything but not-validated.
