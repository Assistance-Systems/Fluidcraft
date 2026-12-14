# Sandia 1 m methane pool fire (Tieszen et al. 2002, MaCFP) (`fv-fire-sandia-methane-pool`)

## Purpose
Validation of a large buoyant fire whose gaseous fuel burns through the reactions. Methane
issues slowly from a 1 m burner and burns as the air it entrains mixes in. The heat it releases
drives a plume that puffs, shedding large toroidal eddies. This is the fire-safety case of
reacting flow. It tests:

* finite rate / eddy dissipation in a buoyancy-driven flow;
* the ideal-gas density with the mixture's c_p(T, Y);
* radiation from the flame;
* the turbulence model's treatment of the buoyant plume near the burner.

The same data can also check a fire modelled as a design heat source (docs/models/fire.md).

## Reference
* Tieszen, S. R., O'Hern, T. J., Schefer, R. W., Weckman, E. J. & Blanchat, T. K. (2002),
  Experimental study of the flow field in and around a one meter diameter methane fire,
  *Combustion and Flame* 129, 378-391.
* MaCFP target case (the IAFSS working group on Measurement and Computation of Fire Phenomena):
  Brown, A., Bruns, M., Gollner, M. et al. (2018), Proceedings of the first workshop organized
  by the IAFSS Working Group on Measurement and Computation of Fire Phenomena (MaCFP), *Fire
  Safety Journal* 101, doi:10.1016/j.firesaf.2018.08.009.

What the MaCFP summary gives:

* **Burner and facility.** A 1 m diameter round burner, in a facility approximated as a 6.1 m
  cube with an extraction hood.
* **Tests.** Methane tests no. 14, 24 and 17, with total heat release rates of 1.59, 2.07 and
  2.61 MW. A hydrogen fire, test no. 35, released 2.12 MW.
* **Measurements.** PIV starting from the burner surface, at 2 cm spacing, over a region about
  0.9 m high and 1 m wide. The data hold the first- and second-order statistics of the vertical
  and radial velocities.
* **Behaviour.** The flames puffed at 1.5 Hz.
* **Uncertainty.** Estimated errors are 13 to 23 % for mean velocities and 13 to 28 % for rms
  velocities.

The data are open, in the MaCFP repository (github.com/MaCFP/macfp-db). They are still to be
fetched into reference.csv; no values yet.

## Set-up (planned)
* **Domain.** The burner in a 6 m x 6 m x 6 m box: open (outlets at 0 Pa) at the sides and the
  top, with a floor around the burner.
* **Fire.** Methane through the burner surface as an inlet. The fuel flow comes from the paper;
  the heat release rate divided by methane's lower heating value, 50.0 MJ/kg, gives about 0.032,
  0.041 and 0.052 kg/s. An ignition zone over the burner lights it for the first 0.5 s.
* **Model.** Transient, ideal-gas density, gravity on.
  * Turbulence: k-ω SST or k-ε with buoyancy. LES needs a sub-grid combustion model, which
    FluidCraft does not have yet.
  * Combustion: finite rate / eddy dissipation (the automatic choice) on methane_1step or
    methane_2step.
  * Radiation: discrete ordinates, with the flame's radiant fraction as a check of its heat
    balance.
* **Mesh.** Cells of 2 to 5 cm over the burner, where the PIV data are. D*/δx is well above 10
  (D* = (Q/(ρ∞ c_p T∞ √g))^(2/5) is about 1.2 to 1.4 m).
* **Compared.** Time-mean and rms vertical and radial velocities on the PIV plane at the heights
  of the data, and the puffing frequency from a probe on the axis.

## Results
None yet. The quick run is a smoke test of eddy dissipation, `eddy_dissipation_jet_flame_runs_on_a_tiny_mesh`.
It is a piloted planar methane-air jet on a 24 x 6 mesh, not a pool fire.

## Tolerances
None yet (status not-validated). They will be set from the measurements' estimated errors (13
to 28 %) when the run exists.

## Known limitations
* **Puffing.** A transient RANS run of a puffing fire damps part of the puffing, which LES would
  resolve.
* **Combustion model.** Eddy dissipation has no extinction near the burner rim.
* **Soot.** There is no soot model. Radiation uses a gray gas.
* **Chemistry.** Global chemistry has no dissociation.
* **Not run yet.** The case needs a 3D mesh and some tens of seconds of simulated time for the
  statistics (full tier).

## How to run
`cargo xtask validate fv-fire-sandia-methane-pool` runs the quick tier, the smoke test, in
seconds.

## Sources (clean-room)
* Tieszen, S. R., O'Hern, T. J., Schefer, R. W., Weckman, E. J. & Blanchat, T. K. (2002),
  *Combustion and Flame* 129, 378-391.
* Brown, A. et al. (2018), *Fire Safety Journal* 101, doi:10.1016/j.firesaf.2018.08.009 (MaCFP
  target cases and data).
* Magnussen, B. F. & Hjertager, B. H. (1977), *16th Symposium (International) on Combustion*,
  719-729 (eddy dissipation).
* U.S. NRC & EPRI (2007), NUREG-1824 / EPRI 1011999, vol. 7 (D*/δx).
