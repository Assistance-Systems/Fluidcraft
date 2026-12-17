# SST-SAS in the wake of a square cylinder, Re = 22 000 (`fv-sas-square-cylinder`)

Status: **not validated; does not run yet.** The case needs a spanwise-periodic mesh around the
cylinder and a few hours of a workstation per grid. The quick tier runs an SST-SAS smoke test
instead. Re-run 2026-12-17 (release build): the quick run passes in 0.3 s (once built). reference.csv holds the published values of Lyn et al. (1995); the full run is not built, so nothing is compared with them.

## Purpose

The square cylinder at Re = 22 000 is a standard test of unsteady turbulence models for
bluff-body wakes. The flow separates at the front corners, so where it separates does not
depend on the model, and the wake sheds vortices strongly: a flow that breaks up by itself,
where the scale-adaptive simulation is meant to leave RANS and resolve the eddies. Unsteady
RANS gives the shedding but a too-regular wake with one frequency; SST-SAS should give the
three-dimensional eddies of the wake, and with them the mean recirculation, the fluctuations on
the centreline and the shedding frequency closer to the measurements. The case checks the SAS
source (`fv/src/turbulence/sas.rs`) where it should act, the bounded central convection and the
automatic time step of SAS runs, and the time statistics. Kato & Launder (1993) proposed their
production for the k-ε models on this very flow; the case can also compare standard k-ε with
and without it.

## Reference

* **Experiment:** D. A. Lyn, S. Einav, W. Rodi & J.-H. Park (1995), "A laser-Doppler velocimetry
  study of ensemble-averaged characteristics of the turbulent near wake of a square cylinder",
  J. Fluid Mech. 304, 285–319: LDV of the mean, phase-averaged and fluctuating velocity in the
  near wake, the Strouhal number 0.132.
* **LES comparison:** W. Rodi, J. H. Ferziger, M. Breuer & M. Pourquié (1997), "Status of large
  eddy simulation: results of a workshop", J. Fluids Eng. 119(2), 248–262 (the same flow
  computed by many groups, with the experimental values they compared against).
* **Provenance:** `reference.csv` has the Strouhal number from the paper's text; the profiles,
  the recirculation length and the drag are still to be typed in from the paper's figures and
  tables.

## Set-up (planned)

* Square cylinder of side D in a domain from 5 D ahead of its axis to 15 D behind, 14 D across
  (about 7 % blockage, as in the experiment), span 4 D, periodic. Uniform inflow U with 2 %
  turbulence, pressure outlet, slip sides. Re = U D / ν = 22 000.
* Grids: 24 (coarse) and 48 (medium) cells along each side, refined into the wake with cells of
  about equal sides, the first cell at y+ ≈ 1 (all y+ also takes coarser wall cells).
* Physics: transient, SST-SAS (`k_omega_sst_sas`), bounded central differencing, automatic time
  step (Courant 1 in the cells away from walls); k-ω SST (unsteady RANS) on the same grids for
  comparison.
* Statistics: automatic start after two flow-throughs; average over at least 30 shedding
  periods (about 230 D/U), spanwise averaging in post-processing.

## Results

None yet. The quick tier's smoke tests (`sst_sas_runs_transient_and_shows_its_source` and
`steady_sst_sas_is_a_plain_error` in `fv/tests/turbulence_zoo_case.rs`) run three transient
SST-SAS steps on a small block built from a case: the automatic time step keeps the Courant
number at 1 as for DES, the fields stay finite, the time statistics gather, and the run shows
the "SAS source" and "von Kármán length scale" fields; a steady SST-SAS run is refused with a
plain error. On the flat plate (`fv/tests/turbulence_zoo.rs`) SST-SAS gives SST's skin friction to
six digits, the source being active (above 1 % of β ω²) in 8 of 2280 cells.

## Tolerances

None yet (`tolerances.toml` lists the planned checks).

## Known limitations

* No spectrum (Strouhal number) post-processing of probe signals and no spanwise averaging of
  fields in FluidCraft yet: both are needed to compare with the reference.
* SST-SAS needs the flow to break up by itself; with too coarse a grid or too large a time step
  it stays unsteady SST, which is a result to report, not a failure of the set-up.

## How to run

The smoke test: `cargo test --profile fast -p fluidcraft-fv --test turbulence_zoo_case sst_sas -- --nocapture`
(seconds; the quick tier of `cargo xtask validate fv-sas-square-cylinder`).

## Sources (clean-room)

* F. R. Menter & Y. Egorov (2010), The scale-adaptive simulation method for unsteady turbulent
  flow predictions. Part 1: theory and model description, Flow Turbul. Combust. 85(1),
  113–138.
* Y. Egorov, F. R. Menter, R. Lechner & D. Cokljat (2010), Part 2: application to complex
  flows, Flow Turbul. Combust. 85(1), 139–165.
* F. R. Menter (2015), Best practice: scale-resolving simulations in ANSYS CFD, version 2.0
  (convection, time step and grids of SAS runs).
* M. Kato & B. E. Launder (1993), Proc. 9th Symposium on Turbulent Shear Flows, Kyoto, 10.4.
* The references above.
