# Broadband noise sources: boundary-layer (Curle) surface acoustic power of a flat plate

**Status: not validated** (skeleton: the plate runs and the digitised wall-pressure data are
still to come; the quick run is a smoke test of the walls' power in a turbulent channel).

## Reference

* Curle, N. (1955). The influence of solid boundaries upon aerodynamic sound. *Proc. R. Soc.
  Lond. A* 231(1187), 505–514: a wall under turbulence radiates as a layer of dipoles, whose
  power goes with U⁶.
* Farabee, T. M. & Casarella, M. J. (1991). Spectral features of wall pressure fluctuations
  beneath turbulent boundary layers. *Phys. Fluids A* 3(10), 2410–2420: measured wall-pressure
  spectra and p_rms/τ_w against the friction Reynolds number (to digitise).
* Willmarth, W. W. (1975). Pressure fluctuations beneath turbulent boundary layers. *Annu. Rev.
  Fluid Mech.* 7, 13–38; Bull, M. K. (1996). Wall-pressure fluctuations beneath turbulent
  boundary layers: some reflections on forty years of research. *J. Sound Vib.* 190(3),
  299–315: p_rms ≈ 2 to 3 τ_w.
* ANSYS FLUENT 12.0 Theory Guide (2009), §14.2.2: the surface acoustic power
  I = A_c ⟨(∂p/∂t)²⟩/(12π ρ₀ a₀³) from RANS quantities.

## What is compared

1. **The wall pressure the closure assumes**: p_rms = C_τ τ_e with C_τ = 2.5 against the measured
   p_rms/τ_w of Farabee & Casarella (1991) at the run's friction Reynolds number (to digitise).
2. **The closure as implemented**: the *Surface acoustic power* of every wall face against
   (C_τ τ_e)² k_w/(12π ρ₀ a₀³) evaluated by hand from the run's own wall shear stress and wall
   cell k (exact), on a low-y+ mesh and a wall-function mesh: the two should agree within the
   difference of their wall shear stress, as k_w takes the log layer's k on both.
3. **Growth with speed**: at a constant skin-friction coefficient (the same Reynolds number,
   the viscosity scaled with the speed) the total power grows by 60 log10(2) = 18.06 dB per
   doubling of the speed (`reference.csv`); at a constant viscosity by a little less, as C_f
   falls with the Reynolds number.

## Set-up

`case.toml` `[setup]`: the flat plate of `fv-flat-plate-sst` (NASA Turbulence Modeling Resource,
2D zero-pressure-gradient flat plate), k-ω SST, steady, with the broadband noise sources on
(boundary-layer power only, air at 15 °C).
