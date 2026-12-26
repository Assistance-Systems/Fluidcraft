<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Reacting flow: global reactions in a gas mixture

FluidCraft's finite-volume solver can burn the gases of a mixture through global reactions. A
fuel and oxygen turn into products at a rate, the heat of reaction goes into the energy equation,
and the density follows the temperature and the composition. A premixed flame runs down a tube of
methane–air, a fuel jet burns where turbulence mixes it with the air around it, and a burner
lights from an ignition zone. The run gives the heat a flame releases, where it burns, its
temperatures and its major species: fuel, O₂, CO₂ and H₂O, and CO with the two-step methane.

This is what other programs call reacting species transport. In STAR-CCM+ it is the Reacting
Species Transport model with the Eddy Break-Up or Complex Chemistry reaction model. In Fluent it
is Species Transport with Volumetric Reactions and the Laminar Finite-Rate, Eddy-Dissipation or
Finite-Rate/Eddy-Dissipation turbulence–chemistry interaction.

What it does not have:

* detailed chemistry: no radicals, pollutants (NOx) or soot;
* other combustion models: no flamelet or presumed-PDF models, and no eddy dissipation concept
  (EDC);
* surface reactions.

Fires as design heat sources ([fire.md](fire.md)) stay what they were: they do not burn through
these reactions.

## What there is

* **Reactions** of a physics' gas mixture
  ([species-and-variable-density.md](species-and-variable-density.md)) come in two kinds.
  * **A mechanism from the library** (`reactions.preset`) brings its gases into the mixture.
    * An air carrier becomes nitrogen. The air's oxygen (0.233 by mass, O₂ : N₂ = 1 : 3.76) is
      then a gas of the mixture: at the start, and on every boundary that sets the gases. Only
      the oxygen of an O₂ gas can burn.
  * **Reactions of your own** (`reactions.set`) are written as equations, such as
    `CH4 + 2 O2 => CO2 + 2 H2O`.
    * Each has an Arrhenius rate k = A T^b exp(−E/(R T)): `pre_exponential` A in SI units with
      concentrations in mol/m³, `temperature_exponent` b and `activation_energy` E in J/mol.
    * Rate orders per gas (`orders`) default to the reactants' coefficients. A gas may speed a
      reaction it is not part of, as H₂O speeds CO's oxidation.
    * A reaction can have a reverse rate (`reverse`).
    * Coefficients you leave out are worked out from the formulas so that C, H, O and N balance:
      `CH4 + O2 => CO2 + H2O` becomes `CH4 + 2 O2 => CO2 + 2 H2O`. Coefficients you give are
      checked.
  * Either way, the heat of reaction follows from the gases' heats of formation, so there is no
    table of heats to keep.
* **Thermodynamic data** cover CH₄, C₃H₈, H₂, O₂, N₂, CO₂, H₂O and CO.
  * Each gas has NASA 7-coefficient polynomials for c_p(T), h(T) and s°(T): one set below
    1000 K and one above, up to 3500 or 5000 K. h is the absolute enthalpy, so it includes the
    heat of formation.
  * The coefficients are the GRI-Mech 3.0 thermodynamic data. The tests check them against the
    NIST-JANAF tables.
  * Molar masses come from the atoms, so a balanced reaction conserves mass to round-off.
  * A gas of the mixture without data keeps its constant specific heat. It may be carried
    along, but it may not react (the case check says so).
* **Rate models** (`rate`) decide how fast the reactions go.
  * `finite_rate`: the Arrhenius rates at the cell's temperature and composition. Use it for
    laminar flames, and for turbulent ones only on meshes that resolve the flame.
  * `eddy_dissipation` (Magnussen & Hjertager 1977) burns the reactants as fast as turbulent
    eddies mix them: A ρ (ε/k) times the scarcest reactant, or B times the products. It does
    not depend on the temperature, and it needs the k and ε of a k-ε or k-ω model. The constants
    `eddy_dissipation.a` and `.b` are 4 and 0.5 by default.
  * `finite_rate_eddy_dissipation` takes the slower of the two in each cell. The flame is then
    limited by mixing, and cold gas does not burn however turbulent it is.
  * The choice is automatic until you pick one: the finite rate in laminar flow or with a
    turbulence model without k and ε, and the slower of the two with a k-ε or k-ω model.
* **Cut-off temperature** (`cutoff_temperature`): below it the finite rates are zero. There is
  none by default.
* **Temperature limits** (`temperature_limits`, 200 and 4000 K by default): the run keeps the
  temperature within them and notes where it had to.
* **Ignition zones** (`reactions.ignition`, `reactions.ignition_remove`) light the mixture.
  * A zone is a box, ball or cylinder held at a temperature, 1800 K by default.
  * It holds from `start` for `duration` seconds in a run in time (0 and 0.02 s by default), or
    for `iterations` iterations in a steady run (30).
  * Inside it the gas burns at its finite rate, whatever the rate model.
* **What comes on with reactions** is the case's automatic values, each listed as a change.
  * Heat comes on: the energy equation, at 20 °C, unless it is on already.
  * The density becomes the ideal gas at low Mach number. Constant and Boussinesq density
    become it.

### Mechanisms

| `mechanism` | Reactions | Rate | Source |
|---|---|---|---|
| `methane_1step` | CH₄ + 2 O₂ → CO₂ + 2 H₂O | A = 6.7·10¹² (cm, mol, s), E = 48.4 kcal/mol, [CH₄]^0.7 [O₂]^0.8 | Westbrook & Dryer (1981) |
| `methane_2step` | CH₄ + 1.5 O₂ → CO + 2 H₂O; CO + 0.5 O₂ ⇌ CO₂ | 10^13.2, 48.4 kcal/mol, [CH₄]^0.7 [O₂]^0.8; forward 10^14.6, 40 kcal/mol, [CO][H₂O]^0.5[O₂]^0.25, reverse 5·10⁸, 40 kcal/mol, [CO₂] | Westbrook & Dryer (1981), after Dryer & Glassman (1973) |
| `propane_1step` | C₃H₈ + 5 O₂ → 3 CO₂ + 4 H₂O | 8.6·10¹¹, 30 kcal/mol, [C₃H₈]^0.1 [O₂]^1.65 | Westbrook & Dryer (1981), as tabulated by Turns (2012), Table 5.1 |
| `hydrogen_1step` | H₂ + 0.5 O₂ → H₂O | 1.8·10¹³, 35 kcal/mol, [H₂] [O₂]^0.5 | Marinov, Westbrook & Pitz (1996) |

Burning straight to CO₂ and H₂O, the one-step mechanisms have no dissociation. Their burnt gas is
some 100 K hotter than equilibrium near stoichiometric: 2327 K for methane–air from 298 K,
against about 2225 K at equilibrium. The two-step methane's CO–CO₂ step goes both ways, which
brings its burnt gas nearer equilibrium.

## How it is solved

The mixture's gases are transported as in any gas mixture. The reactions give them, and the
energy equation, their sources.

* **Energy with the mixture's specific heat.** The solver's temperature equation is the energy
  equation with one specific heat. A flame's gas has another: air has 1.0 kJ/(kg·K), burnt gas
  about 1.4. The equation solved is therefore that of the mixture's sensible enthalpy
  h_s(T, Y) = Σ Y_k h_s,k(T), with the heat release −Σ h°_f,k ω_k as its source.
  * It is written as the temperature equation plus the transport of Δ = h_s/c_p,ref − (T − T°).
    Δ is zero where c_p is that of the temperature equation.
  * Δ is a deferred correction from the latest state, stabilised by its diagonal. At
    convergence the energy balance is exactly the enthalpy's.
  * Conduction stays λ ∇T with the physics' conductivity.
  * Runs without reactions do not change, bit for bit.
* **Steady runs** solve every cell's reactions together with the cell's own transport, the cell
  taken as a perfectly stirred reactor.
  * The gas that transport alone would give reacts against the cell's coefficient in its
    transport equations. The rates at the state this gives are the sources: what a reaction
    makes is an explicit source, and what it uses is implicit in the gas's own fraction
    (Patankar 1980, §7.2).
  * Chemistry much faster than the flow is as stable as slow chemistry, no gas is used beyond
    what is there, and a converged run has the rates of its own state.
* **Runs in time** react after each time step's transport (operator splitting, first order).
  * Every cell reacts over the step as a closed reactor at constant pressure and enthalpy, by
    backward Euler at the end state. Its elements, and outside the ignition zones its enthalpy,
    stay exactly what the transport left.
  * The next step's continuity equation takes up the expansion. A step ends with the density
    with which the gases' last solve conserved mass.
  * The gases, the temperature and the density's rate step with backward Euler. BDF2 would
    carry the fractions out of [0, 1] after a flame crossed a cell within a step.
  * The temperature needs converged inner iterations, 8 or more per step (the default limit is
    20). With 4, the burnt gas of the tube test's premixed flame came out some 250 K too hot.
* **Eddy dissipation** takes k and ε from the turbulence model, ε = β* k ω for k-ω models.
* **Ignition zones** hold their temperature while they are active. In steady runs a strong
  implicit source holds it; in runs in time the zone's cells react at that temperature in the
  chemistry step.

## Fields

| Field | Unit | What it is |
|---|---|---|
| `Heat release rate` | W/m³ | −Σ h°_f,k ω_k: the heat the reactions give per unit volume |
| `Reaction rate` (`Reaction rate 1`, `2`, … with more than one) | mol/(m³·s) | each reaction's rate; in runs in time, the step's mean |
| `Mixture fraction` | – | Bilger's mixture fraction from the elements, between the pure fuel (1) and the gas the physics starts with (0, the surroundings) |
| `Equivalence ratio` | – | the fuel-to-oxygen ratio of the elements, against stoichiometric |
| `<gas> mass fraction`, `<gas> mole fraction`, `<gas> concentration` (ppm), `<gas> volume percent` | – | from the gas mixture, for every gas |
| `Temperature`, `Density` | K, kg/m³ | from the energy equation and the ideal gas |

## End-of-run notes

* The heat release, the mechanism and the rate model: "Reactions (methane_1step, finite rate):
  heat release 9.8 kW".
* The fuel burned against the fuel that comes in, and what leaves unburned, as a share: how far
  the run is from complete burning. Runs in time also give the fuel burned and the energy
  released so far.
* The hottest gas.
* Cells held at a temperature limit (most at once, and at the last iteration). The solution is
  not to be trusted there.

## In a case

The commands are also the API's and the MCP server's. Burn the library's one-step methane in
physics `Gas`, with the automatic rate model:

```json
{"command": "reactions.preset", "physics": "Gas", "mechanism": "methane_1step"}
```

Pick the rate model, or go back to the automatic one with `null`:

```json
{"command": "reactions.rate", "physics": "Gas", "rate": "finite_rate_eddy_dissipation"}
```

Add a spark that lights the mixture for 5 ms from the start of a run in time:

```json
{"command": "reactions.ignition", "physics": "Gas", "ignition": {"name": "Spark",
  "shape": {"type": "sphere", "centre": [0.0, 0.0, 0.05], "radius": 0.005},
  "temperature": 2000.0, "duration": 0.005}}
{"command": "reactions.ignition_remove", "physics": "Gas", "name": "Spark"}
```

Write reactions of your own. Here is the library's one-step hydrogen written out, with a
cut-off temperature and other limits:

```json
{"command": "reactions.set", "physics": "Gas", "reactions": {
  "reactions": [{"equation": "H2 + O2 => H2O",
                 "rate": {"pre_exponential": 1.8e10, "activation_energy": 146440.0},
                 "orders": {"H2": 1.0, "O2": 0.5}}],
  "cutoff_temperature": 500.0, "temperature_limits": [250.0, 3500.0]}}
```

* The coefficients of `H2 + O2 => H2O` become 1, 0.5 and 1.
* A is in SI units. The paper's 1.8·10¹³ (cm, mol, s), with rate orders that add up to 1.5,
  is 1.8·10¹³ × 10^(6 (1 − 1.5)) = 1.8·10¹⁰ m^1.5/(mol^0.5·s).
* E = 35 kcal/mol is 146 440 J/mol.

`{"reactions": null}` takes the reactions away.

Inlets set their gases' mass fractions as in any mixture. A fuel inlet sets, for example,
`"species": [{"gas": "ch4", "mass_fraction": 1.0}]`, and a hot inlet sets its temperature with
`"thermal": {"type": "temperature", "value": 1900.0}`.

In Studio, the physics' **Reactions** node switches reactions on (the one-step methane) and
shows:

* the mechanism (the library's, or "Your own"), with its short source and, on hover, the note
  and the full citation;
* each reaction's balanced equation, Arrhenius rate and the heat it releases, in kJ/mol and in
  MJ/kg of fuel;
* the rate model, automatic ("Auto") until you pick one ("set by you", with a Reset). Choices
  that need k and ε are greyed out without them;
* the eddy-dissipation constants, the cut-off temperature and the temperature limits;
* the ignition zones, each with its temperature, start and duration (or iterations in a steady
  run), shape and size, and an **Add an ignition zone** button.

Hovering over a term shows the STAR-CCM+ and Fluent names.

## Checks and advice

The case check refuses or flags:

* `reactions.settings`: settings out of range, such as no reaction, an equation that does not
  balance, a gas without thermodynamic data, a negative rate, limits in the wrong order, or a
  zone that encloses nothing;
* `reactions.missing_gas`: a gas that takes part but is not a gas of the mixture. The fix adds
  it;
* `reactions.carrier`: a gas that takes part and is the carrier;
* `reactions.air_carrier`: an air carrier, whose oxygen cannot burn. The fix uses nitrogen and
  oxygen;
* `reactions.constant_cp`: a gas without thermodynamic data (a note);
* `reactions.free_surface`: a free surface;
* `reactions.compressible`: the compressible gas of the density-based solver;
* `reactions.density`: a liquid's density polynomial;
* `reactions.edm_needs_turbulence`: eddy dissipation without k and ε;
* `reactions.no_ignition`: nothing that lights the mixture, meaning no ignition zone, no inlet
  at 1000 K or more, and no start at 1000 K or more;
* `reactions.no_opening`: no outlet for the expanding gas to leave by.

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.reactions.edm_needs_turbulence` | eddy dissipation (alone or with the finite rate) in laminar flow or with a model without k and ε | Magnussen & Hjertager (1977); Poinsot & Veynante (2005), ch. 5–6 |
| `bp.reactions.edm_ignition` | eddy dissipation alone: it cannot light, put out or lift a flame | Magnussen & Hjertager (1977); Poinsot & Veynante (2005), ch. 6; Warnatz, Maas & Dibble (2006) |
| `bp.reactions.finite_rate_turbulent` | the finite rate alone in a RANS run: the rate at the mean state is not the mean rate | Poinsot & Veynante (2005), ch. 4–6; Warnatz, Maas & Dibble (2006) |
| `bp.reactions.flame_resolution` | a laminar flame on the finite rate whose finest cells are coarser than a tenth of the flame's thickness (0.5 mm for hydrocarbons, 0.3 mm for hydrogen) | Poinsot & Veynante (2005), ch. 2; Turns (2012), ch. 8 |
| `bp.reactions.radiation` | heat on, a flame space of 1 m or more, and no P-1 or discrete-ordinates radiation | Turns (2012), ch. 13; Tewarson, SFPE Handbook |
| `bp.reactions.ignored_by_lbm` | reactions on the lattice Boltzmann method | set-up check |

## Good practice

* **Rate model.** Use the finite rate for laminar flames. For turbulent non-premixed flames on
  RANS meshes, use the finite rate / eddy dissipation: the automatic choice with k-ε or k-ω.
  Eddy dissipation alone needs hot products to burn (its B term), so give a jet flame a pilot
  or an ignition zone, and do not trust it for ignition, extinction or lift-off.
* **Mesh.**
  * A laminar flame front is about 0.5 mm thick (hydrocarbon–air, atmospheric). Resolve it
    with about 10 cells: 0.05 mm where it burns.
  * A RANS flame needs the jet's shear layers resolved, as for the flow alone.
* **Ignition.** Put the zone where fuel and air meet, at 1800 to 2300 K. Hold it until the
  flame holds on its own: a few milliseconds for a premixed flame, or a few tens of iterations
  in a steady run.
* **Time steps.**
  * In a run in time, let the flame cross a fraction of a cell per step (Δt well below
    Δx/S_L). Keep the Courant number of the burnt gas near 1: it leaves the front some seven
    times faster than the flame moves into the fresh gas.
  * Keep 8 or more inner iterations per step.
* **Openings.** The hot gas expands some seven times. Give it an outlet at 0 Pa, away from
  the flame.
* **Radiation.** Flames a metre or more across give off 10 to 40 % of their heat as radiation.
  Switch on P-1 or discrete ordinates.

## Limitations

* Global chemistry only. The one-step mechanisms burn to CO₂ and H₂O, about 100 K hotter than
  equilibrium near stoichiometric and more on the rich side. There is no CO, H₂ or radicals in
  the flame (CO only with the two-step methane), and no NOx or soot.
* **Burning velocity.** A laminar methane–air flame (one-step methane, φ = 1, 300 K, 1 atm)
  runs at about 0.085 m/s with the physics' constant conductivity and diffusivities (0.1 mm
  cells, 0.2 ms steps; 0.12 m/s with 0.05 mm cells). With the mixture's transport
  (`species.transport`: kinetic-theory conductivity, viscosity and mixture-averaged
  diffusivities at the local temperature and composition, and the enthalpy flux of the
  diffusing gases; [material-properties.md](material-properties.md)) it runs at 0.153 m/s with
  0.2 ms steps, 0.173 m/s with 0.1 ms and 0.181 m/s with 0.05 ms, the same on 0.1, 0.05 and
  0.025 mm cells: grid-converged, and about 0.19 m/s as the step goes to zero. Measured flames
  run at about 0.36–0.38 m/s near stoichiometric. At 0.1 ms steps: φ = 0.8 0.072 → 0.103 m/s,
  φ = 1 0.098 → 0.173 m/s, φ = 1.2 0.093 → 0.182 m/s (constant → mixture transport; measured
  about 0.26, 0.37 and 0.30 m/s). What is left of the gap is the one-step rate itself (its
  parameter set, to be checked against Westbrook & Dryer's table, and the peak it puts on the
  rich side) and the first-order splitting in time.
* **Transport.** Without `species.transport` there is no enthalpy flux by species diffusion,
  and the diffusivities are the gases' constant ones. With it, differential diffusion follows
  the mixture-averaged diffusivities (hydrogen's Lewis number of about 0.3 included); the
  thermal diffusion (Soret) of light gases is left out.
* **Splitting in runs in time.** Runs in time split the chemistry from the transport, to first
  order. The cell the front crosses within a step can overshoot the flame temperature for that
  step, and the burnt gas behind it relaxes to the right value.
* **Ignition zones.** A zone's held temperature does not conserve enthalpy. Its energy is the
  ignition energy.
* **Eddy dissipation.** It is the plain Magnussen–Hjertager form with fixed A and B. There is no
  EDC, and no extinction by strain.
* **Solvers.** Reactions need the pressure-based finite-volume solver with one gas phase. The
  lattice Boltzmann method ignores them, and the density-based solver and free surfaces refuse
  them.

## Tests and validation

* `cargo test -p fluidcraft-case --lib combustion` covers the case contract:
  * balancing the equations from the formulas, and the library's mechanisms;
  * the rate model following the turbulence;
  * the thermodynamic data against NIST-JANAF (c_p, h_f and s° at 298.15 K, h − h(298.15) up
    to 2400 K), and the heating values;
  * the adiabatic flame temperature of stoichiometric methane–air from 298.15 K, 2327 ± 5 K:
    the NIST-JANAF value for complete burning, as in `fv-adiabatic-flame-methane`;
  * element conservation of a reacting cell to round-off;
  * the perfectly stirred reactor and a cell solved with its own transport;
  * the cut-off and eddy dissipation.
* `cargo test -p fluidcraft-fv --profile fast --test combustion` runs in seconds:
  * one cell with an inlet and an outlet against the exact perfectly stirred reactor;
  * a hot premixed cell burning to its adiabatic flame temperature, with its elements kept;
  * an eddy-dissipation jet flame with a pilot on a tiny mesh (a smoke test);
  * a laminar flame running down a tube, which reaches the adiabatic flame temperature behind
    the front with the elements of the fresh gas, and reports its burning velocity.
* `cargo test -p fluidcraft-fv --profile fast --test reactions_unchanged`: species runs without
  reactions do not change, bit for bit.
* `cargo test -p fluidcraft-advisor --lib combustion` covers the advisor's rules, and the API's
  `a_burner_becomes_facts` covers their facts.
* Validation cases (`validation/`), each with a quick run that is one of the tests above. The first
  two are verified, the others not yet validated:
  * `fv-adiabatic-flame-methane` (NIST-JANAF; gas burnt from 298.15 K ends 0.10 % low);
  * `fv-psr-one-step` (the reactor's exact steady state, down to where it goes out);
  * `fv-premixed-flame-speed-methane` (Vagelopoulos & Egolfopoulos 1998);
  * `fv-sandia-flame-d` (Barlow & Frank 1998, TNF workshop);
  * `fv-fire-sandia-methane-pool` (Tieszen et al. 2002).

## References

* Barlow, R. S. & Frank, J. H. (1998), Effects of turbulence on species mass fractions in
  methane/air jet flames, *Proc. Combust. Inst.* 27, 1087–1095.
* Bilger, R. W., Stårner, S. H. & Kee, R. J. (1990), On reduced mechanisms for methane–air
  combustion in nonpremixed flames, *Combust. Flame* 80, 135–149 (the mixture fraction from
  the elements).
* Chase, M. W., Jr. (1998), *NIST-JANAF Thermochemical Tables*, 4th ed., J. Phys. Chem. Ref.
  Data, Monograph 9.
* Dryer, F. L. & Glassman, I. (1973), High-temperature oxidation of CO and CH4, *Proc. Combust.
  Inst.* 14, 987–1003.
* Magnussen, B. F. & Hjertager, B. H. (1977), On mathematical modeling of turbulent combustion
  with special emphasis on soot formation and combustion, *16th Symposium (International) on
  Combustion*, The Combustion Institute, 719–729.
* Marinov, N. M., Westbrook, C. K. & Pitz, W. J. (1996), Detailed and global chemical kinetics
  model for hydrogen, in *Transport Phenomena in Combustion*, vol. 1, Taylor & Francis.
* McBride, B. J., Gordon, S. & Reno, M. A. (1993), *Coefficients for calculating
  thermodynamic and transport properties of individual species*, NASA TM-4513.
* Patankar, S. V. (1980), *Numerical Heat Transfer and Fluid Flow*, Hemisphere.
* Poinsot, T. & Veynante, D. (2005), *Theoretical and Numerical Combustion*, 2nd ed., Edwards.
* Smith, G. P., Golden, D. M., Frenklach, M. et al. (1999), *GRI-Mech 3.0*, Gas Research
  Institute (thermodynamic data).
* Tewarson, A., Generation of heat and chemical compounds in fires, *SFPE Handbook of Fire
  Protection Engineering*.
* Turns, S. R. (2012), *An Introduction to Combustion*, 3rd ed., McGraw-Hill.
* Vagelopoulos, C. M. & Egolfopoulos, F. N. (1998), Direct experimental determination of
  laminar flame speeds, *Proc. Combust. Inst.* 27, 513–519.
* Warnatz, J., Maas, U. & Dibble, R. W. (2006), *Combustion*, 4th ed., Springer.
* Westbrook, C. K. & Dryer, F. L. (1981), Simplified reaction mechanisms for the oxidation of
  hydrocarbon fuels in flames, *Combust. Sci. Technol.* 27, 31–43.

Written from these papers, tables and textbooks (equations and published values), not from the
source code of any CFD or chemistry program.
