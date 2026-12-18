# LES of a plunging breaker on a slope: surface and velocity (Ting and Kirby) (`vof-les-plunging-breaker`)

Status: **not-validated skeleton.** The set-up below is not built yet; the quick run only
exercises the solver's turbulence with a free surface on a closed box. Re-run 2026-12-17 (release build): the quick run passes in 0.9 s (once built). reference.csv holds no published numbers yet and the breaker's set-up is not built, so nothing is compared with Ting and Kirby's measurements.

## Purpose
Checks the scale-resolving (or damped RANS) turbulence of the free-surface solver against a
published experiment. Model page: docs/models/free-surface-des.md.

## Reference
F. C. K. Ting, J. T. Kirby, "Dynamics of surf-zone turbulence in a strong plunging breaker", Coastal Engineering 24(3-4), 177-204, 1995.

## What to compare
the wave height decay and the breaking point, the surface elevation along the flume, and the phase-averaged velocity and turbulent kinetic energy under the breaker.

## Set-up
a wave flume with a 1:35 plane beach, a cnoidal wave of the paper's height and period; WALE LES in the free-surface solver; mesh fine enough to carry the splash-up (a quick run uses a closed box, see the test).

## Reference data
reference.csv holds no values yet: they are still to be digitised from the paper's figures or
tables, with their uncertainty, before the case can be called anything but not-validated.
