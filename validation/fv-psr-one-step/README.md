# Perfectly stirred reactor with one-step methane chemistry (exact steady state) (`fv-psr-one-step`)

## Purpose
Verification of finite-rate chemistry coupled with transport. A single cell with an inlet and an
outlet is a perfectly stirred reactor: its gas is uniform and leaves at the cell's own state. At
steady state the cell's temperature and composition must be those of the reactor's exact mass
and energy balances. The test exercises:

* the reaction rates;
* the species and heat sources and their implicit treatment in steady runs (each cell is solved
  as a stirred reactor with its own transport);
* the energy equation with the mixture's c_p(T, Y);
* the ignition zone that puts the reactor on its burning branch.

## Reference
The reference is exact. The perfectly stirred reactor (Turns, S. R. 2012, *An Introduction to
Combustion*, 3rd ed., McGraw-Hill, §6.4) satisfies:

    mdot (Y_k - Y_k,in) = W_k sum_j nu_kj q_j(T, Y) V        for every gas k
    sum_k Y_k h_k(T) = sum_k Y_k,in h_k(T_in)                  (adiabatic)

Here q is the one-step rate of Westbrook & Dryer (1981) (methane_1step) at the reactor's
density, temperature and composition. A reactor with too short a residence time has only the
cold solution (blow-out). Above that, it has a burning branch, which the test takes. The test
solves these balances for the cell's volume and the mass flow through it (`psr` in
fv/tests/combustion.rs). reference.csv holds no tabulated values.

## Set-up
* Quick run: one cell of 20 mm x 20 mm x 100 mm. Stoichiometric methane-air at 300 K enters at 5 m/s
  through one face. An outlet at 0 Pa is on the opposite face, with walls elsewhere.
* Steady run. An ignition zone over the whole cell holds 2000 K for the first 20 iterations.
  The run takes 400 iterations.
* The residence time is about 0.4 ms. The reactor burns some 93 % of the methane, so the rate,
  not the inflow, sets the state.
* Compared: the cell's temperature (within 0.5 %) and CH4 mass fraction (within 5 %) against
  the exact solution, the elements that leave against those that come in, and the run notes.
* The burning branch: reactors 2 m, 0.2 m, 50 mm and 20 mm long fed at 5 m/s, and the 20 mm one at
  10, 12, 13, 14 and 60 m/s, each run until its temperature stands.

## Results
The quick run passes: 2233.5 K against the exact 2233.3 K, with the methane within its 5 %.

The burning branch (`a_stirred_reactor_burns_down_to_its_blow_out`), by the time the cold feed takes
to fill the reactor (its length over the inlet speed; the hot gas stays about a seventh of it):

| Filled in | T, FluidCraft | exact | CH4 left, FluidCraft | exact |
|---|---|---|---|---|
| 400 ms | 2323.4 K | 2323.4 K | 0.19 % | 0.19 % |
| 40 ms | 2310.1 K | 2310.1 K | 0.92 % | 0.92 % |
| 10 ms | 2281.7 K | 2281.6 K | 2.46 % | 2.46 % |
| 4 ms | 2233.5 K | 2233.3 K | 5.08 % | 5.08 % |
| 2 ms | 2136.4 K | 2136.2 K | 10.33 % | 10.34 % |
| 1.67 ms | 2060.4 K | 2060.1 K | 14.44 % | 14.45 % |
| 1.54, 1.43 and 0.33 ms | 300.0 K | no burning solution | 100 % | 100 % |

The run goes out where the balance does: between 1.67 and 1.54 ms.

## Tolerances
None in tolerances.toml: the tests assert their own, 0.5 % on the temperature and 5 % on the
methane left in every burning reactor.

## Known limitations
* The inlet face carries some diffusion of the gases, each at its own diffusivity, so the
  elements that leave differ from those that come in by about 1e-4.
* One cell has no spatial error to study; the case checks the chemistry and its coupling
  only.

## How to run
`cargo xtask validate fv-psr-one-step` runs the quick tier in seconds. Or run
`cargo test -p fluidcraft-fv --profile fast --test combustion stirred_reactor -- --nocapture`.

## Sources (clean-room)
* Turns, S. R. (2012), *An Introduction to Combustion*, 3rd ed., McGraw-Hill, §6.4 (the
  well-stirred reactor).
* Westbrook, C. K. & Dryer, F. L. (1981), Simplified reaction mechanisms for the oxidation of
  hydrocarbon fuels in flames, *Combust. Sci. Technol.* 27, 31-43.
* Patankar, S. V. (1980), *Numerical Heat Transfer and Fluid Flow*, Hemisphere, §7.2 (implicit
  sources that keep a quantity positive).
