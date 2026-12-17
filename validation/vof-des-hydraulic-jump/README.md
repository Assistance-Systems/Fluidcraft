# DES of a hydraulic jump: Froude number, mean and fluctuating velocity (Murzyn and Chanson) (`vof-des-hydraulic-jump`)

Status: **not-validated skeleton.** The set-up below is not built yet; the quick run only
exercises the solver's turbulence with a free surface on a closed box. Re-run 2026-12-17 (release build): the quick run passes in 1.0 s (once built). reference.csv holds no published numbers yet and the jump's set-up is not built, so nothing is compared with Murzyn and Chanson's measurements.

## Purpose
Checks the scale-resolving (or damped RANS) turbulence of the free-surface solver against a
published experiment. Model page: docs/models/free-surface-des.md.

## Reference
F. Murzyn, H. Chanson, "Experimental investigation of bubbly flow and turbulence in hydraulic jumps", Environmental Fluid Mechanics 9(2), 143-159, 2009, doi:10.1007/s10652-008-9077-4.

## What to compare
the jump's toe position and conjugate depth ratio against the Belanger relation, the mean free-surface profile, the mean velocity profiles and the velocity fluctuations (RMS) along the jump; the time statistics of the run (mean and RMS velocity, mean water fraction) are the numbers to compare.

## Set-up
a horizontal rectangular channel with a supercritical inflow (a sluice gate) and a downstream weir setting the tailwater, inflow Froude number Fr1 as in the paper's runs; SST-IDDES with the free-surface solver, low-dissipation convection, statistics started after two flow-through times; with and without interface damping (factor B = 10) as a variant.

## Reference data
reference.csv holds no values yet: they are still to be digitised from the paper's figures or
tables, with their uncertainty, before the case can be called anything but not-validated.
