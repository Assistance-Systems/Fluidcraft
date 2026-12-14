# Laminar burning velocity of methane-air (Vagelopoulos & Egolfopoulos 1998) (`fv-premixed-flame-speed-methane`)

## Purpose
Validation of laminar premixed combustion on the finite rate. A 1-D flame moves into the fresh
gas at the laminar burning velocity S_L. S_L follows from the balance of the reaction rate with
the diffusion of heat and gases ahead of the front, roughly S_L ~ (α ω/ρ_u)^(1/2) (Turns 2012,
ch. 8). The case tests:

* the global rate;
* the energy equation with the mixture's c_p(T, Y);
* the transport of heat and gases;
* the time stepping of reacting runs (operator splitting, first order);
* the mesh resolution of a flame front.

## Reference
The reference is Vagelopoulos, C. M. & Egolfopoulos, F. N. (1998), Direct experimental
determination of laminar flame speeds, *Proceedings of the Combustion Institute* 27, 513-519.
They measured the burning velocities of methane-air at atmospheric pressure and room
temperature over lean to rich equivalence ratios, from counterflow flames at near-zero strain
rate. Compare S_L against the equivalence ratio. The values are still to be digitised
(reference.csv); near stoichiometric, measured values are about 0.36 m/s.

**The one-step mechanism's known deviation.**

* A single global step has no intermediate species (CO, H2, radicals). It burns straight to CO2
  and H2O and overshoots the adiabatic flame temperature by about 100 K near stoichiometric,
  and more in rich mixtures, where the real flame stops at CO and H2.
* Westbrook & Dryer (1981) fitted their one-step parameters, with their own flame calculations
  and transport, to measured burning velocities and flammability limits. Away from those
  conditions, rich flames especially, the burning velocity of a one-step flame departs from
  the measurements.
* The mechanism's S_L also depends on the transport it is used with. With other conductivity
  and diffusivities it changes, roughly as their square root.

## Set-up (planned)
* **Domain.** A tube 20 mm long, closed at one end and open (outlet at 0 Pa) at the other. It
  holds fresh gas at rest at 298 K and 1 atm, at equivalence ratios 0.6 to 1.4 in steps of 0.1.
* **Ignition.** A zone at the open end held at 2300 K for 1 ms.
* **Mesh.** 0.025 to 0.05 mm cells (10 to 20 across the flame). Time steps let the front cross
  a tenth of a cell, with 8 or more inner iterations each.
* **Measured.** The front's speed (the 1300 K point) once the ignition has decayed. The fresh
  gas is at rest, so this is S_L directly.
* **Further checks.** The burnt gas temperature against complete burning
  (`fv-adiabatic-flame-methane`), and the elements.

## Results
The quick run (`premixed_flame_runs_down_a_tube`) uses a 10 mm tube of 100 cells (0.1 mm) at
φ = 1 and 300 K, with time steps of 0.2 ms.

* With the physics' constant transport the flame runs at about 0.085 m/s; with 0.05 mm cells
  it runs at 0.12 m/s. That is about a quarter to a third of the measured value.
* With the mixture's transport (`species.transport`, mixture-averaged; test
  `premixed_flame_with_mixture_transport_burns_faster`) it runs at 0.153 m/s with 0.2 ms steps,
  0.173 m/s with 0.1 ms and 0.181 m/s with 0.05 ms steps, the same on 0.1, 0.05 and 0.025 mm
  cells (grid-converged; about 0.19 m/s as the step goes to zero): about half the measured
  value, so the case is not validated.
* Against the equivalence ratio, at 0.1 ms steps on 0.1 mm cells (constant → mixture
  transport; `burning_velocity_against_the_equivalence_ratio`, ignored by default):

  | φ   | constant transport | mixture-averaged | measured (about) |
  |-----|--------------------|------------------|------------------|
  | 0.8 | 0.072 m/s          | 0.103 m/s        | 0.26 m/s         |
  | 1.0 | 0.098 m/s          | 0.173 m/s        | 0.37 m/s         |
  | 1.2 | 0.093 m/s          | 0.182 m/s        | 0.30 m/s         |

* The burnt gas reaches 2325 K against 2327 K for complete burning (2320 K with the mixture's
  transport).
* CO2 is 0.1513 against 0.1514: the elements of the fresh gas are kept.

The likely causes of the gap that is left, largest first:

1. **Parameters.** methane_1step's parameter set is to be checked against Westbrook & Dryer's
   table; its peak lies on the rich side, where the measured one lies near φ = 1.05.
2. **Time splitting.** The chemistry is split from the transport to first order in time: the
   speed still rises by 5 % from 0.1 to 0.05 ms steps.
3. **Transport.** Now temperature-dependent and mixture-averaged; thermal diffusion (Soret)
   is left out, which matters little for methane.

## Tolerances
None yet (status not-validated). They will be set from the measurements' stated uncertainty
once the one-step rate is checked.

## Known limitations
* One-step chemistry (above).
* Constant transport properties unless the physics has `species.transport` (the quick run
  keeps the constant ones; the transport test sets it).
* First-order splitting of chemistry and transport in time.

## How to run
`cargo xtask validate fv-premixed-flame-speed-methane` runs the quick tier, the smoke test, in
seconds. To print the burning velocity, run
`cargo test -p fluidcraft-fv --profile fast --test combustion premixed_flame -- --nocapture`
(both transports); the table above with `... --test combustion -- --ignored --nocapture`.

## Sources (clean-room)
* Vagelopoulos, C. M. & Egolfopoulos, F. N. (1998), Direct experimental determination of
  laminar flame speeds, *Proc. Combust. Inst.* 27, 513-519.
* Westbrook, C. K. & Dryer, F. L. (1981), Simplified reaction mechanisms for the oxidation of
  hydrocarbon fuels in flames, *Combust. Sci. Technol.* 27, 31-43.
* Turns, S. R. (2012), *An Introduction to Combustion*, 3rd ed., McGraw-Hill, ch. 5 (global
  mechanisms) and ch. 8 (laminar premixed flames).
* Poinsot, T. & Veynante, D. (2005), *Theoretical and Numerical Combustion*, 2nd ed., Edwards,
  ch. 2 (flame thickness and resolution).
