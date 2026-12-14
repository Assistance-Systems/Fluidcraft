# Porous disc wake against stereo-PIV, Lignarolo et al. 2016 (`fv-disk-wake-lignarolo`)

## Purpose
A measured near wake of an actuator disc: a porous disc of the same diameter and thrust as a
two-bladed wind-turbine model, measured with stereoscopic PIV. It checks a braking propeller
disk (negative thrust; the "virtual disk" of STAR-CCM+, a porous jump or fan zone in Fluent) for
the wake deficit and its spreading over the first 2.2 diameters, where momentum theory says
nothing about the profiles.

## Reference
Lignarolo, L. E. M., Ragni, D., Ferreira, C. J. & van Bussel, G. J. W. (2016), Experimental
comparison of a wind-turbine and of an actuator-disc near wake, Journal of Renewable and
Sustainable Energy 8, 023301, doi:10.1063/1.4941926. Experiment: TU Delft Open Jet Facility,
free stream 4.7 m/s, porous disc D = 0.6 m with 32 % total porosity and drag coefficient
C_D = 0.93 (matched to the turbine's thrust coefficient), stereo-PIV of the near wake; axial
velocity profiles at x/D = 0.1, 0.7, 1.1, 1.8 and 2.2 in their Fig. 7. The same data were used
to validate four LES codes and a vortex model in Lignarolo et al. (2016), Renewable Energy 94,
510–523. reference.csv: still to be digitised from Fig. 7 (one row per point, with the tool).

## Set-up
The disc (D = 0.6 m) as a propeller disk zone: a cylinder of radius 0.3 m, 0.03 m thick
(at least 3 cells), thrust T = −C_D ½ ρ U² π D²/4 = −3.48 N in air (ρ = 1.2 kg/m³), uniform
load, torque 0. Domain: the open jet modelled as a free stream
(at least 5 D upstream, 10 D downstream, 5 D to the sides), inflow 4.7 m/s with 0.5 %
turbulence intensity, k-ω SST, steady. Mesh: at least 10 cells along the radius (ITTC
7.5-03-03-01) and refined along the wake to x/D = 3.

## Results
Not run yet. The quick tier runs the channel smoke test (`fv-disk-channel`'s flow).

## Tolerances
Target 0.05 U on the profiles (about the spread of the LES of the companion paper), outside
the shear layer at the disc's edge, where a steady RANS smears the mixing.

## Known limitations
A porous disc is not a uniformly loaded actuator disk: its load follows the local velocity
through it (a porous jump), and its edge sheds a turbulent shear layer that a steady RANS
model mixes differently. The open jet's own shear layer is not modelled. C_D = 0.93 is near
momentum theory's limit for a braking disk (C_T = 1).

## How to run
`cargo xtask validate fv-disk-wake-lignarolo` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Lignarolo, L. E. M., Ragni, D., Ferreira, C. J. & van Bussel, G. J. W. (2016), Experimental
  comparison of a wind-turbine and of an actuator-disc near wake, Journal of Renewable and
  Sustainable Energy 8, 023301, doi:10.1063/1.4941926.
* Lignarolo, L. E. M., Mehta, D., Stevens, R. J. A. M., Yilmaz, A. E., van Kuik, G., Andersen,
  S. J., Meneveau, C., Ferreira, C. J., Ragni, D., Meyers, J., van Bussel, G. J. W. &
  Holierhoek, J. (2016), Validation of four LES and a vortex model against stereo-PIV
  measurements in the near wake of an actuator disc and a wind turbine, Renewable Energy 94,
  510–523, doi:10.1016/j.renene.2016.03.070.
* ITTC (2024), Practical guidelines for ship self-propulsion CFD, Recommended procedure
  7.5-03-03-01.
