# Viscosity of water and steam (IAPWS R12-08) (`props-water-viscosity`)

**Status: verified.** All eleven check values of Table 4 of IAPWS R12-08 (viscosity of ordinary water substance, 2008) are reproduced to within 1e-6 microPa s, and liquid water at 20 C and 1 atm to 0.2 % of 1001.6 microPa s (re-run 2026-12-17). The table is the release's own set of values for checking a program, so this verifies the implementation of the correlation; a comparison with measured viscosities is not written up.


## Purpose
Water's reference correlation of the material properties (`{"method": "reference", "fluid":
"water"}` and `"water_vapour"`, and the library entries "Water (IAPWS)" and "Water vapour
(IAPWS)") gives the viscosity the pressure-based solver takes in every cell from its
temperature. Water's viscosity falls by about two thirds from 20 to 80 °C, so heated water's
friction and heat transfer depend on it. This case checks the formulation against the check
values of the IAPWS release.

## Reference
IAPWS R12-08 (2008), Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water
Substance, International Association for the Properties of Water and Steam; the formulation is
published in Huber, M. L. et al. (2009), New international formulation for the viscosity of
H₂O, *J. Phys. Chem. Ref. Data* 38, 101–125. Table 4 of the release gives eleven check values
(temperature, density, viscosity) of the formulation without the critical enhancement
(μ₂ = 1), for computer verification. The release states the formulation's uncertainty against
measurements; the check values verify an implementation, not the physics.

reference.csv holds the eleven values of Table 4, copied from the release.

## Set-up
No flow: the formulation is evaluated at the table's (T, ρ) points
(`fluidcraft_case::properties::water`). In the solver, liquid water takes it at the density of
Kell (1975) at 1 atm, steam at the ideal-gas density at 1 atm. Quantities: μ in μPa·s, T in K,
ρ in kg/m³.

## Results
The quick run (`case/tests/property_correlations.rs`, `water_viscosity_against_iapws`)
reproduces all eleven values within 10⁻⁶ μPa·s, and liquid water at 20 °C and 1 atm at
1001.6 μPa·s within 0.2 % (unchanged on 2026-12-17). The status stays verified, not validated, until the
comparison with measured viscosities (for instance the data the release was fitted to) is written up here.

## Tolerances
The test asserts itself: 10⁻⁶ μPa·s, the table's last figure.

## Known limitations
* No critical enhancement (it matters only within a few kelvin of the critical point, 647 K).
* The solver takes the liquid at 1 atm (Kell's density) and steam at 1 atm: no pressure
  dependence.

## How to run
`cargo xtask validate props-water-viscosity` (quick tier), or
`cargo test -p fluidcraft-case --test property_correlations water_viscosity`. Well under a
second after the build.

## Sources (clean-room)
IAPWS R12-08 (2008) and Huber et al. (2009), equations and Table 4; Kell (1975), Density,
thermal expansivity, and compressibility of liquid water from 0° to 150 °C, *J. Chem. Eng.
Data* 20, 97–105.
