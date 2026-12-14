# Sandia piloted methane-air jet flame D (Barlow & Frank 1998, TNF workshop) (`fv-sandia-flame-d`)

## Purpose
Validation of turbulent non-premixed combustion with RANS. A methane-air jet burns in a slow
co-flow of air, held by a pilot of hot burnt gas. The flame is close to equilibrium: flame D
shows little local extinction. Mixing by turbulence sets where the flame burns and how hot it
is. The case compares the mean mixture fraction, temperature and major species along the axis
and across the flame. It tests:

* the turbulence model's mixing of a round jet;
* eddy dissipation, alone and as the finite rate / eddy dissipation;
* the energy equation with the mixture's c_p(T, Y);
* Bilger's mixture fraction.

## Reference
The reference is Barlow, R. S. & Frank, J. H. (1998), Effects of turbulence on species mass
fractions in methane/air jet flames, *Proceedings of the Combustion Institute* 27,
1087-1095. The data are those of the TNF Workshop (International Workshop on Measurement and
Computation of Turbulent Nonpremixed Flames; https://tnfworkshop.org, data archives: Sandia/TUD
piloted CH4/air jet flames).

* **Main jet.** 25 % CH4 and 75 % air by volume at 294 K, from a nozzle of D = 7.2 mm, at a bulk
  velocity of 49.6 m/s (Re = 22 400).
* **Pilot.** An annulus from 7.7 to 18.2 mm diameter at 11.4 m/s, burning a lean mixture of
  C2H2, H2, air, CO2 and N2. Its enthalpy and equilibrium composition are those of methane-air
  at an equivalence ratio of 0.77.
* **Co-flow.** Air at 0.9 m/s. The flame is unconfined.
* **Stoichiometric mixture fraction.** 0.351.
* **Measurements.** Raman/Rayleigh/LIF give the mixture fraction, temperature and the mass
  fractions of N2, O2, CH4, CO2, H2O, H2, CO, OH and NO, as means and rms. They are taken along
  the axis (x/D = 5 to 80) and radially at x/D = 1, 2, 3, 7.5, 15, 30, 45, 60 and 75. Velocities
  come from Schneider et al. (2003).
* **Configuration summary.** As given by ERCOFTAC's knowledge base (AC2-09) and the TNF
  documentation.

reference.csv holds no values yet. They are still to be transcribed from the archive's data
files, with the file and version of each.

## Set-up (planned)
* **Domain.** 3D, a quarter of the burner with symmetry planes. It runs from the nozzle exit
  (with the measured or fully developed profiles of the jet and the pilot) to x/D = 100, and
  out to 20 D radially in the co-flow.
* **Model.** Steady RANS k-ε with finite rate / eddy dissipation (the automatic choice) on
  methane_2step, so that CO appears, or methane_1step.
  * The pilot is an inlet of burnt gas at its equilibrium temperature (about 1880 K) and
    composition.
  * Radiation is by discrete ordinates in an optically thin gas.
* **Mesh.** At least 10 cells across the nozzle and 5 across the pilot annulus, and fine
  enough in the shear layers.
* **Compared.** The radial profiles at x/D = 7.5, 15, 30 and 45, and the axial profiles of
  the mixture fraction, temperature and Y of CH4, O2, CO2, H2O and CO.

## Results
None yet. The quick run is a smoke test (`eddy_dissipation_jet_flame_runs_on_a_tiny_mesh`). It
is a planar jet of flame D's fuel at 4 m/s on the symmetry plane of a 24 x 6 mesh, with a pilot
of lean burnt gas at 1880 K beside it and air co-flowing at 2 m/s, on eddy dissipation and
standard k-ε. After 80 iterations:

* the flame holds;
* the hottest gas is between 1500 and 2400 K;
* it releases more than 5 kW, and more CO2 leaves than the pilot brings;
* the mixture fraction stays within [0, 1].

It is not flame D's geometry.

## Tolerances
None yet (status not-validated). They will be set when the run exists, from the uncertainties
the measurements state and the known limits of global chemistry (below).

## Known limitations
* **Round jet.** k-ε models spread a round jet too fast (the round-jet/plane-jet anomaly;
  Pope 1978). No correction is available in FluidCraft yet, so the axial decay will be too
  fast.
* **Chemistry.** Global chemistry has no dissociation and no radicals: the peak temperature
  will be some 100 K above flame D's.
* **Eddy dissipation.** It has no local extinction, which is small in flame D but large in
  flames E and F.
* **Pilot.** It is modelled as an inlet of burnt gas, not as its own flame.

## How to run
`cargo xtask validate fv-sandia-flame-d` runs the quick tier, the smoke test, in seconds.

## Sources (clean-room)
* Barlow, R. S. & Frank, J. H. (1998), *Proc. Combust. Inst.* 27, 1087-1095.
* TNF Workshop, Sandia/TUD piloted CH4/air jet flames, data archive (https://tnfworkshop.org).
* Schneider, Ch., Dreizler, A., Janicka, J. & Hassel, E. P. (2003), Flow field measurements of
  stable and locally extinguishing hydrocarbon-fuelled jet flames, *Combust. Flame* 135,
  185-190 (velocities).
* ERCOFTAC Knowledge Base Wiki, application challenge AC2-09, Sandia flame D (configuration
  summary).
* Magnussen, B. F. & Hjertager, B. H. (1977), *16th Symposium (International) on Combustion*,
  719-729 (eddy dissipation).
* Pope, S. B. (1978), An explanation of the turbulent round-jet/plane-jet anomaly, *AIAA J.*
  16, 279-281.
