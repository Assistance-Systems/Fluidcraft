# Vapour bubble growing in superheated water (Scriven 1959; Florschuetz et al. 1969 experiment) (`vof-bubble-growth-superheated`)

## Purpose
An experimental check of evaporation with a free surface in three dimensions. A vapour bubble
in water heated a few kelvin above its boiling point grows as the superheated water around it
conducts heat to its surface and evaporates there. It checks FluidCraft's Lee model on a
curved surface in 3D, the heat drawn from the liquid's thin thermal layer around the bubble,
and the volume source that pushes the liquid away, against a measured growth.

## Reference
* Experiment: Florschuetz, L. W., Henry, C. L. & Rashid Khan, A. (1969), Growth rates of free
  vapor bubbles in liquids at uniform superheats under normal and zero gravity conditions,
  *Int. J. Heat Mass Transfer* 12, 1465–1489: photographed bubble radius against time in
  water at uniform superheat, in normal gravity and in free fall. **Data to be digitised**:
  reference.csv has no measured values yet (record the figure, the run's superheat and the
  digitising tool when they are added). Another data set of the same kind: Dergarabedian, P.
  (1953), The rate of growth of vapor bubbles in superheated water, *J. Appl. Mech.* 20,
  537–545.
* Exact (heat-diffusion-controlled growth, inertia and surface tension neglected): Scriven,
  L. E. (1959), On the dynamics of phase growth, *Chem. Eng. Sci.* 10, 1–13. R = 2β√(α_l t), with
  2β³ exp(β² + 2(1 − ε)β²) ∫_β^∞ x⁻² exp(−x² − 2(1 − ε)β³/x) dx = Ja, Ja = ρ_l c_l ΔT/(ρ_v L),
  ε = ρ_v/ρ_l. For large Ja it tends to β = √(3/π) Ja (Plesset & Zwick). reference.csv holds β
  and the radius at 1, 5 and 10 ms for ΔT = 2 K and 5 K with the built-in water and steam,
  computed by quadrature.

## Set-up
* 3D: one octant of a sphere of water 10 bubble radii across, the bubble at the corner, three
  symmetry planes; the outer surface an opening at the reference pressure and at T_sat + ΔT,
  which the pushed liquid leaves through.
* Fluids: the built-in *Water at 100 °C* and *Steam at 100 °C*; T_sat = 373.124 K and
  L = 2.2567 MJ/kg automatic. ΔT = 2 K and 5 K (the experiment's superheats to be taken from
  the paper when its data are digitised).
* No gravity (as the experiment's free-fall runs; in normal gravity the bubble rises).
* Start from Scriven's solution at R0 = 0.1 mm: steam at T_sat inside, the liquid's thermal
  layer around it. Run until the radius has grown about tenfold.
* Surface tension of water at 100 °C may be on or off: a 0.1 mm bubble's Laplace pressure
  (about 1.2 kPa) raises the saturation temperature inside by about 0.3 K, which slows the
  start; Scriven's solution neglects it.
* Meshes: cells of R0/20, R0/40 and R0/80 near the bubble, graded outward. The liquid's thermal
  layer at the start is of order 2√(α_l t0): 16 µm at 2 K and 7 µm at 5 K (t0 = 0.38 and
  0.065 ms), so the early growth needs the finest cells.
* Free-surface solver with heat and evaporation (automatic Lee coefficients for the mesh),
  adaptive time step.

## Results
Not run yet. The quick run is the Stefan problem's smoke test, which exercises the same
coupling of the Lee model in one dimension.

## Tolerances
See tolerances.toml: targets only, for when the case runs and the data are digitised.

## Known limitations
The thermal layer around a young bubble is far thinner than the bubble, so the mesh near the
surface must be very fine, and the surface temperature is that of the surface cell, not a sharp
interface condition: expect the growth to depend on the mesh more than in one dimension. The
early, inertia-controlled growth (Rayleigh–Plesset) is not in Scriven's solution, and the model
does not resolve it (the steam's density is constant); start from a bubble already in the
heat-controlled stage, as above.

## How to run
`cargo xtask validate vof-bubble-growth-superheated` (quick tier: the Stefan smoke test,
seconds).

## Sources (clean-room)
Florschuetz, L. W., Henry, C. L. & Rashid Khan, A. (1969), Int. J. Heat Mass Transfer 12,
1465–1489. Dergarabedian, P. (1953), J. Appl. Mech. 20, 537–545. Scriven, L. E. (1959), On the
dynamics of phase growth, Chem. Eng. Sci. 10, 1–13. Plesset, M. S. & Zwick, S. A. (1954), The
growth of vapor bubbles in superheated liquids, J. Appl. Phys. 25, 493–500. Lee, W. H. (1980), A
pressure iteration scheme for two-phase flow modeling, in Veziroglu, T. N. (ed.), *Multiphase
Transport: Fundamentals, Reactor Safety, Applications*, Hemisphere, 407–431. Water and steam:
Wagner, W. & Pruß, A. (1993), J. Phys. Chem. Ref. Data 22, 783–787; Huber, M. L. et al. (2012),
J. Phys. Chem. Ref. Data 41, 033102.
