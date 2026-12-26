# Viscosity and thermal conductivity of air (Lemmon & Jacobsen 2004) (`props-air-transport`)

## Purpose
Air's reference correlation of the material properties (`{"method": "reference", "fluid":
"air"}`, and the library entry "Air (Lemmon & Jacobsen)") gives the viscosity and the thermal
conductivity that the pressure-based solver takes in every cell from its temperature. This case
checks the correlation itself against the check values its authors publish, and at 1 atm
against tabulated air properties. Everything a heated-air run gets from its properties rests
on these numbers: the wall friction, the heat transfer and the Prandtl number.

## Reference
Lemmon, E. W. & Jacobsen, R. T. (2004), Viscosity and thermal conductivity equations for
nitrogen, oxygen, argon, and air, *Int. J. Thermophys.* 25, 21–69. Table V gives check values
for computer verification of the equations (temperature, molar density, viscosity, thermal
conductivity). The paper states the equations' uncertainty against measured data; the check
values verify an implementation, not the physics: they are the equations' own output.

reference.csv holds the five viscosity values of air in Table V and the conductivity of the
dilute gas (ρ = 0) at 100 and 300 K, copied from the table. The conductivity values of the
dense points include the critical enhancement, which FluidCraft leaves out (it vanishes in the
dilute gas and matters only near the critical point, 132.6 K and 10.4 mol/dm³); they are not in
reference.csv.

## Set-up
No flow: the correlation is evaluated at the table's (T, ρ) points, and at 1 atm as the solver
takes it (`fluidcraft_case::properties::air`). Quantities: η in μPa·s, λ in mW/(m·K), T in K,
ρ in mol/dm³ (air's molar mass 28.9586 g/mol).

## Results
The quick run (`case/tests/property_correlations.rs`, `air_transport_against_lemmon_and_jacobsen`)
reproduces all five viscosities to the six figures the table gives (within 2·10⁻⁵ relative) and
the dilute-gas conductivities to the same, and air at 300 K and 1 atm at 18.5 μPa·s. The status
is verified, not validated: the check values are the equations' own. The 1 atm comparison with an
independent table (Incropera & DeWitt, Table A.4, within 3 % from 300 to 1000 K in the case
crate's unit tests) is still to be written up here.

## Tolerances
The test asserts itself: 2·10⁻⁵ relative, the rounding of the table's six figures.

## Known limitations
* No critical enhancement of the conductivity (up to 5 % low at 200 K and 10 mol/dm³).
* The solver takes the gas at 1 atm: the density dependence of the residual part is evaluated
  at the ideal-gas density of 1 atm, not at the run's pressure.

## How to run
`cargo xtask validate props-air-transport` (quick tier), or
`cargo test -p fluidcraft-case --test property_correlations air_transport`. Well under a
second after the build.

## Sources (clean-room)
Lemmon & Jacobsen (2004), the paper's equations and tables; Lemmon, Jacobsen, Penoncello &
Friend (2000), J. Phys. Chem. Ref. Data 29, 331–385, for air's composition and critical point;
Incropera & DeWitt, *Fundamentals of Heat and Mass Transfer*, Table A.4.
