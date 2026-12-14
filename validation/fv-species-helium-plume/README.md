# Sandia 1 m helium plume (O'Hern et al. 2005) (`fv-species-helium-plume`)

## Purpose
Validation of variable-density species transport in a strongly buoyant, transient flow: a
1 m diameter helium plume rising into still air puffs (a Rayleigh–Taylor instability rolls up a
large toroidal vortex at the base, at a regular frequency). The density ratio is about 1:7, far
beyond the Boussinesq approximation. The case is the standard large-scale test of buoyant gas
releases (hydrogen and helium leaks rise and puff in the same way).

## Reference
Experiment: O'Hern, T. J., Weckman, E. J., Gerhart, A. L., Tieszen, S. R. & Schefer, R. W.
(2005), Experimental study of a turbulent buoyant helium plume, *J. Fluid Mech.* 544, 143–171,
doi:10.1017/S0022112005006567. PIV and PLIF measurements of velocity and helium concentration
at Sandia's FLAME facility.

reference.csv holds only the puffing frequency, 1.37 ± 0.1 Hz, as quoted from the paper by
later simulation studies (the band is the quoted uncertainty). The mean and fluctuating
profiles of velocity and concentration at the heights of the paper are to be added when the
paper's tables or figures are at hand (digitised, with the figure numbers).

## Set-up
From the paper as summarised by the simulation studies cited below (to be checked against the
paper itself before the first full run):
* Source: a 1 m diameter round inlet in a floor, flush with a ground plane, surrounded by an
  air co-flow ring about 0.5 m wide; the source gas mostly helium with a little acetone (the
  PLIF tracer) and oxygen, molar mass about 5.45 g/mol (96.4 % He, 1.9 % O₂, 1.7 % acetone by
  volume in the simulations); inflow about 0.325 m/s.
* The facility is at about 0.8 bar (Albuquerque's altitude): set the density model's reference
  pressure accordingly.
* Model: variable density (ideal-gas mixture), transient, LES or a RANS model with buoyancy;
  gravity on.
* Mesh: at least 20 cells across the source diameter near the base, where the puffing starts.
* Measured: the puffing frequency from the vertical velocity on the axis at 0.5 m above the
  source (spectrum peak); mean velocity and helium mass fraction profiles.

## Results
None yet. The quick run is a small 2D helium plume (`helium_plume_is_bounded_and_rises`) that
checks the plume stays between 0 and 1 in mass fraction and rises, not the experiment.

## Tolerances
None yet (status not-validated). The puffing frequency should land in the quoted band once the
full run exists.

## Known limitations
Not run at full scale yet; needs a transient 3D run of several puffing periods (several hours).

## How to run
`cargo xtask validate fv-species-helium-plume` (quick tier: the 2D smoke test, seconds).

## Sources (clean-room)
* O'Hern et al. (2005), J. Fluid Mech. 544, 143–171 (the experiment).
* Burton (2009), Center for Turbulence Research, Annual Research Briefs 2009, Stanford
  University (simulation of the plume: inflow 0.325 m/s, co-flow, puffing frequency 1.37 Hz
  quoted from O'Hern et al.).
* arXiv:1901.10554 (2019), "High-resolution numerical simulations of a large-scale helium plume
  using adaptive mesh refinement" (puffing frequency 1.37 ± 0.1 Hz quoted from O'Hern et al.;
  source composition and facility pressure used in simulations).
