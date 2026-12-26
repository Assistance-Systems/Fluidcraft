# Adiabatic flame temperature of stoichiometric methane-air (NIST-JANAF tables) (`fv-adiabatic-flame-methane`)

## Purpose
Verification of the thermodynamics of reacting flow. The test exercises the gases' enthalpies with
their own specific heats c_p(T), the heat of reaction from the heats of formation, and the energy
equation with the mixture's c_p(T, Y). A closed volume of stoichiometric methane-air that burns
completely at constant pressure, losing no heat, ends at the temperature at which the products
have the reactants' enthalpy. That is the adiabatic flame temperature of complete burning.

## Reference
The reference is the NIST-JANAF Thermochemical Tables, 4th ed. (Chase, M. W., Jr., 1998,
*J. Phys. Chem. Ref. Data*, Monograph 9; https://janaf.nist.gov): tables C-067 (CH4), C-095
(CO2), H-064 (H2O, gas) and N-023 (N2). Air is taken as O2 + 3.76 N2 (Turns 2012, §2.4):

    CH4 + 2 (O2 + 3.76 N2) -> CO2 + 2 H2O + 7.52 N2,   reactants at 298.15 K and 1 atm

* The heats of formation give the lower heating value, 802.301 kJ per mol of CH4.
* The products' tabulated H - H(298.15) add up to that at 2327.2 K, between the 2300 K and
  2400 K rows. reference.csv shows the numbers.

This is the target of one-step chemistry, which burns to CO2 and H2O. At equilibrium the burnt
gas dissociates into CO, H2, OH and other gases, and it is about 100 K cooler (about 2225 K;
Turns 2012, ch. 2). That gap is the known overshoot of one-step mechanisms near
stoichiometric.

## Set-up
* **Quick run** (`hot_premixed_cell_burns_to_its_adiabatic_flame_temperature`,
  fv/tests/combustion.rs).
  * One cell of stoichiometric methane-air at 1500 K, with an outlet for the expansion, burns
    through time on the library's one-step methane (Westbrook & Dryer 1981).
  * Its burnt gas must reach, within 0.3 %, the adiabatic flame temperature from 1500 K that the
    stored thermodynamics give (between 3200 and 3450 K).
  * Its C, H, O and N must be kept to 1e-9.
  * The hot start lights it without an ignition zone.
* **The table value.** The unit test `adiabatic_flame_temperature_of_methane_air`
  (case/src/combustion/kinetics.rs) burns the mixture from 298.15 K with the stored NASA
  polynomials (the GRI-Mech 3.0 thermodynamic data). It checks 2327 K within 5 K.
* **From the cold** (`a_slow_reactor_reaches_the_flame_temperature_of_the_tables`,
  fv/tests/combustion.rs). The mixture at 298.15 K and 1 atm flows at 2 m/s through one adiabatic
  cell 8 m long, lit by a zone at 2000 K for the first 20 iterations, until the temperature stands.
  What leaves has burned out and is compared with reference.csv.
* **Planned run.** A short tube of the mixture at 298.15 K and 1 atm, open at one end, lit by a
  small ignition zone at the other. The burnt gas away from the zone, once the flame has passed,
  is compared with reference.csv.

## Results
| Run | FluidCraft | Reference | Difference |
|---|---|---|---|
| gas from 298.15 K through the reactor | 2324.8 K, 0.04 % of the methane left | 2327.2 K (the tables) | −0.10 % |
| hot cell from 1500 K | within 0.3 % | its own thermodynamics | – |

The methane left unburned makes up about a third of the 2.4 K; the rest is the difference between
the stored polynomials and the tables. The unit test, without any flow, gives 2327 K, the table's
value within its 5 K.

## Tolerances
0.5 %, about 10 K, on the gas from 298.15 K: the spread of the thermodynamic data sets. The tests
assert it, and the 0.3 % of the hot cell.

## Known limitations
* One-step chemistry has no dissociation, so the run is compared with complete burning, not with
  equilibrium.
* The reactor is one cell: it tests the energy balance of a flow that burns, not a flame that
  moves through the gas. The planned tube does.
* The ignition zone of the planned run holds its temperature without conserving enthalpy. The
  burnt gas must be judged away from it.

## How to run
* `cargo xtask validate fv-adiabatic-flame-methane` runs the quick tier in seconds.
* Or run `cargo test -p fluidcraft-fv --profile fast --test combustion flame_temperature`
  and `cargo test -p fluidcraft-case --lib adiabatic_flame_temperature_of_methane_air`.

## Sources (clean-room)
* Chase, M. W., Jr. (1998), *NIST-JANAF Thermochemical Tables*, 4th ed., J. Phys. Chem. Ref.
  Data, Monograph 9 (tables C-067, C-095, H-064, N-023).
* Turns, S. R. (2012), *An Introduction to Combustion*, 3rd ed., McGraw-Hill, ch. 2 (air as
  O2 + 3.76 N2, adiabatic flame temperatures).
* Smith, G. P., Golden, D. M., Frenklach, M. et al. (1999), *GRI-Mech 3.0*, Gas Research
  Institute (the thermodynamic data stored).
* Westbrook, C. K. & Dryer, F. L. (1981), Simplified reaction mechanisms for the oxidation of
  hydrocarbon fuels in flames, *Combust. Sci. Technol.* 27, 31-43.
