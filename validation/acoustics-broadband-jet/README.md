# Broadband noise sources: a cold subsonic round jet (NASA SHJAR)

**Status: not validated** (skeleton: the jet run and the digitised measurements are still to
come; the quick run is a smoke test of the noise sources on a turbulent channel).

## Reference

* Brown, C. & Bridges, J. (2006). *Small Hot Jet Acoustic Rig Validation*. NASA/TM-2006-214234
  (E-15481), NASA Glenn Research Center. The rig, its acoustic reference nozzles ARN1, ARN2 and
  ARN3 (1, 2 and 3 in.), the Tanna matrix of set points (temperature ratio and acoustic Mach
  number Ma = V_jet/c_amb), and far-field spectra on an arc 100 in. from the nozzle exit,
  50° to 165° from the jet axis; Figs. 17 and 18: ARN2 at set point 3 (Ma 0.5, cold) and set
  point 7 (Ma 0.9, cold), at 90° and 150°.
* Tanna, H. K. (1977). An experimental study of jet noise. Part I: Turbulent mixing noise.
  *J. Sound Vib.* 50(3), 405–428 (the set-point matrix).
* Bridges, J. & Wernet, M. P. (2011). *The NASA Subsonic Jet Particle Image Velocimetry (PIV)
  Dataset*. NASA/TM-2011-216807 (the turbulence of the same jets, to check k along the lip line
  and the centreline before judging the noise).
* Lighthill, M. J. (1952). On sound generated aerodynamically. I. General theory. *Proc. R. Soc.
  Lond. A* 211, 564–587 (the eighth-power law).
* Proudman (1952); Sarkar & Hussaini (1993); ANSYS FLUENT 12.0 Theory Guide (2009) §14.1.3 and
  §14.2.2: the source model, which ranks regions and does not predict the sound at receivers.

## What is compared

1. **Where the noise is made**: the acoustic power per length along the jet, ∫ P_A dA over each
   cross-section, against the region of strongest turbulence of the PIV dataset (the end of the
   potential core and the shear layer around it); qualitative.
2. **Total acoustic power**: the volume integral of *Acoustic power* (W, dB re 10⁻¹² W) against
   the sound power of the jet from the measured spectra: each spectrum integrated to an overall
   level, the levels taken over the arc (axisymmetric, sin θ weighted; angles below 50°
   extrapolated) as W = ∫ p²/(ρ₀ a₀) dS. RANS source estimates are known to scatter by several dB:
   reported, not judged, until the spread is known.
3. **Growth with speed**: the dB increase of the total power from set point 3 to 7 against the
   measured increase of the overall level at 90° (to digitise), and against the U⁸ law's
   80 log10(0.9/0.5) = 20.42 dB (`reference.csv`). Set point 7 needs the density-based solver or a
   compressible pressure-based one; set point 3 (Ma 0.5) is within reach of the incompressible
   solver: an unheated jet at Ma 0.5 is only about 5 % denser than the air around it (its static
   temperature about 5 % lower).

## Set-up

`case.toml` `[setup]`: the ARN2 nozzle (50.8 mm), a domain 30 D long and 10 D across, steady
k-ε and k-ω SST, inflow at the nozzle with the measured velocity, entrainment through pressure
outlets around. Noise sources with the defaults (air at the rig's ambient temperature).

## Data still to digitise

* Figs. 17 and 18 of Brown & Bridges (2006): one-third-octave or narrow-band spectra at 90° and
  150°, to overall sound pressure levels;
* the full directivity (50° to 165°) for the sound power, from the SHJAR baseline data the report
  closes with.
