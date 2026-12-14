# UTRC large-scale rotating rig turbine: stator, rotor and stator joined by mixing planes (`fv-utrc-turbine-stage`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
The steady run of a turbomachine stage with **mixing planes** between its rows (STAR-CCM+:
*Mixing Plane interface*; Fluent: *Mixing Plane model*; CFX: *Stage* interface): each row is
meshed as one blade passage in its own frame, the rotor in a frozen-rotor zone, and the rows,
whose blade counts differ, exchange their flow averaged round the circumference in bands from
hub to casing. This case checks the mixing plane on an axial machine with measured airfoil
pressures on all three rows: the averaged inflow each row gets (its incidence and so its
loading), mass conserved across both planes, the rotating zone and the rows' pitch ratio. It
also shows what a mixing plane leaves out: the rotor–stator interaction the experiment was
built to measure.

## Reference
The United Technologies Research Center (UTRC) Large Scale Rotating Rig turbine model, a
low-speed 1½-stage axial turbine (first stator, rotor, second stator) with airfoils about five
times engine size, measured at an exit Mach number of about 0.2 (experiment):

* R. P. Dring, H. D. Joslyn, L. W. Hardin and J. H. Wagner, "Research on Turbine Rotor-Stator
  Aerodynamic Interaction and Rotor Negative Incidence Stall", AFWAL-TR-81-2114, Air Force
  Wright Aeronautical Laboratories, 1981; and "Turbine rotor-stator interaction", *ASME Journal
  of Engineering for Power* 104(4), 729–742, 1982: first stator and rotor, steady and unsteady
  midspan pressures (22 taps per airfoil), axial gaps of 15 % and 65 % of axial chord, flow
  coefficients Cx/U = 0.68, 0.78 (design) and 0.96, rotor speed about 410 rpm, inlet axial
  velocity about 75 ft/s.
* R. P. Dring, M. F. Blair, H. D. Joslyn, G. D. Power and J. M. Verdon, "The Effects of Inlet
  Turbulence and Rotor/Stator Interactions on the Aerodynamics and Heat Transfer of a
  Large-Scale Rotating Turbine Model", Volume I, Final Report, NASA CR-4079, 1987: the 1½-stage
  model, 22 first-stator, 28 rotor and 28 second-stator airfoils, hub/tip radius ratio 0.8,
  rotor to second stator gap 63 % of axial chord.
* R. P. Dring, H. D. Joslyn and M. F. Blair, Volume IV, Aerodynamic Data Tabulation, NASA
  CR-179469, 1987: airfoil coordinates and midspan pitches (Tables 1a–3c), midspan surface
  pressure coefficients Cp = (PT0 − P)/(½ρUm²) of the three rows (Tables 7a–9b), inlet
  turbulence 0.5 % without and 9.8 % with the turbulence grid (section 3).

The NASA reports are public on the NASA Technical Reports Server; the AFWAL report is public
(DTIC ADA110341). reference.csv has no values yet: the tabulated Cp are to be copied with their
table numbers before the case is run.

## Set-up
To be set up from NASA CR-179469 (airfoil coordinates) and CR-4079 (rig and test conditions):

* Annulus of 1.524 m (5 ft) tip diameter and hub/tip radius ratio 0.8; midspan radius 0.686 m
  (27 in.); one passage per row, sectors of 360/22°, 360/28° and 360/28°, closed by rotational
  periodic pairs; the rows meshed apart.
* Two mesh interfaces of kind *Mixing plane*, discs across the axis about midway in each axial
  gap (first stator to rotor 15 % or 65 % of axial chord; rotor to second stator 63 %): radial
  bands, automatic count (at least 10 across the span), mass averaging; the upstream sides are
  found from the inlet.
* A rotating zone (frozen rotor) about the axis holding the rotor row, its blades and the hub
  under them turning with it; casing at rest.
* Air of constant density; inlet axial velocity about 22.9 m/s, turbulence intensity 0.5 % (or
  9.8 % with the turbulence grid); outlet at a fixed pressure; rotor speed from Cx/Um = 0.78 at
  midspan, about 410 rpm; also 0.68 and 0.96.
* k-ω SST on low-y+ meshes on the airfoils and end walls; steady, until the mass imbalance of
  both planes is below 0.5 % and the airfoil pressures have settled.
* Compare the midspan Cp of the three rows with Tables 7a–9b of CR-179469, and check the
  planes' notes (mass flow, mixing loss, position in the gap).

## Results
None yet. The quick tier runs the stage with a mixing plane on an annular duct
(`fv-mixing-plane-annulus`, `fv/tests/mixing_plane.rs`).

## Tolerances
See tolerances.toml (targets, not yet asserted).

## Known limitations
A mixing plane gives the circumferentially averaged, steady flow of each row: the rotor–stator
interaction the experiment measured (unsteady pressures on the airfoils at the blade-passing
frequency, at both gaps) is averaged out by design, and the time-averaged pressures
can differ from the steady mixing-plane result where the interaction is strong (the small gap).
A sliding mesh would resolve it, but needs whole rows (or blade counts in a simple ratio)
rather than one passage each. A stage of sectors closed by rotational periodic pairs on both
sides of a mixing plane is not yet run end to end in FluidCraft's tests (the pitch ratio of the
exchange is). The rig's tip clearance (about 1.4 % of span) and the rotor's hub cavity need a
mesh made elsewhere.

## How to run
`cargo xtask validate fv-utrc-turbine-stage` (quick tier: the stage with a mixing plane on an
annular duct, seconds).

## Sources (clean-room)
* R. P. Dring, H. D. Joslyn, L. W. Hardin and J. H. Wagner, AFWAL-TR-81-2114, 1981, and *ASME
  Journal of Engineering for Power* 104(4), 729–742, 1982.
* R. P. Dring, M. F. Blair, H. D. Joslyn, G. D. Power and J. M. Verdon, NASA CR-4079, 1987.
* R. P. Dring, H. D. Joslyn and M. F. Blair, NASA CR-179469, 1987.
* J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
  turbomachines", *ASME Journal of Turbomachinery* 114(1), 18–26, 1992 (the mixing plane).
* docs/models/mixing-plane.md.
