# VAL-08: drop test of a 30° wedge on a moving mesh (L1 of the lifeboat ladder)

A 30° wedge, 0.5 m wide, falls into calm water at 6.15 m/s and slows down as it enters
(MARINTEK drop test of Zhao, Faltinsen & Aarsnes, 1996). The vertical force on a 0.2 m long
measuring section in the middle of the 1 m long model was measured. This is the step from the
constant-speed wedge (VAL-06, solved in the wedge's frame) to what a lifeboat does: a body that
moves through a fixed sea on a moving mesh, slows down as it enters, and whose flow leaves a
knuckle.

![Wedge drop test against the measurement](../../results/wedge-drop/wedge_drop.png)

## Reference data

- `reference.csv`: measured vertical force on the measuring section (N) against time after the
  keel touched the water, 0–25 ms.
- `velocity.csv`: measured drop speed, 6.15 m/s at entry, 4.90 m/s after 25 ms.

Both are digitised from the vector paths of the measured curves as redrawn in Rahaman, Akimoto
& Ali (2013), Figs. 5 and 21, calibrated on the axis ticks (the original paper was not
available). Their Table 1 gives the model: breadth 0.50 m, measuring section 0.20 m between two
0.40 m dummy sections, rig 241 kg. (The same table gives 0.29 m from keel to knuckle, which does
not fit a 30° wedge 0.5 m wide; their Fig. 1 shows a plain 30° wedge, and the case uses 0.144 m.)

## Set-up

Half model, 2D, earth frame: the whole mesh moves down along the measured speed (whole-domain
motion through the solver contract, a prescribed table of positions integrated from
`velocity.csv`), into water at rest. The wedge has vertical sides above the knuckle, with air
beside them up to an open top 0.6 m above the apex, so the jet leaves the knuckle into air as
in the test. Domain 0.75 m to the side and 0.75 m below the apex, slip walls at the side, the
bottom held at rest. Two structured regions share the knuckle's vertical line: under the wedge
30, 45 or 60 cells along it, beside it the same rows growing out to the side. No gravity
(V²/(gB) ≈ 8; buoyancy is under 2 % of the force). The force on the half model per unit length
is doubled and multiplied by 0.2 m.

## Results

| Cells along the wedge | Cells | Impact phase (1–10 ms), computed / measured | Peak, computed / measured | Peak time |
|---|---|---|---|---|
| 30 | 2 250 | 1.24 | 2.17 | −0.5 ms |
| 45 | 5 040 | 1.29 | 2.06 | −0.5 ms |
| 60 | 9 000 | 1.28 | 2.12 | −0.4 ms |

The force rises at the right time and with the right shape, the jet leaves the knuckle at about
14 ms, and the force falls after that as in the test. Two gaps, both independent of the mesh:

1. **Impact phase, 25 % high.** Before the flow reaches the knuckle the wedge is self-similar.
   The constant-speed run (VAL-06, whose pressure peak is within 2 % of the similarity
   solution) gives F/(ρV³t) = 15.6 for the whole wedge; the measured force corresponds to about
   12.4 at 4 ms. The measurement is on a 3D model: water escapes past the ends of the 1 m long
   rig, and Zhao et al. attribute part of the difference to 3D effects. A 2D computation is
   therefore expected to be high, but how much of the 25 % is 3D is not known from the data.
2. **Peak, twice the measurement.** From about 10 ms (when the jet tip passes the knuckle; all grids show a short dip there), while the jet root runs up the last part
   of the wedge, the computed force keeps rising (to about 10.5 kN at 14.5 ms, 0.25 ms mean) while the measured one
   levels off at 5 kN. Another 2D CFD study of the same test (Rahaman et al. 2013, Fluent)
   levels off at 5.7 kN. With the wedge line carried on as an open boundary instead of the
   knuckle and vertical sides, the peak was 8.2 kN, so the result depends on how the flow is
   allowed to leave the body. This is an open item for the lifeboat, whose hull has knuckles
   and spray rails: see VALIDATION.md.

Status: **partial**. The gates hold today's level (impact phase 1.15–1.40 × the measurement,
peak at most 2.3 ×, peak within 1.5 ms, water volume to 1e-9), so any change is noticed.

## Run

`cargo test -p fluidcraft-fv --release --test vof_wedge wedge_drop -- --nocapture` (30 cells,
about 1 minute). `VOF_SURVEY=1` runs 30, 45 and 60; `VOF_WRITE=<folder>` writes the histories;
`VOF_RASTER=1` prints the water around the knuckle at the end; `CONSTV=<m/s>` runs at a
constant speed. `python3 scripts/plot_reference_cases.py` draws the figure.

## Sources

- R. Zhao, O. M. Faltinsen and J. Aarsnes (1996), Water entry of arbitrary two-dimensional
  sections with and without flow separation, Proc. 21st Symp. on Naval Hydrodynamics,
  Trondheim, 408–423.
- M. M. Rahaman, H. Akimoto and M. A. Ali (2013), Numerical simulation of 2D hydrodynamic impact
  of wedge and ship section at variable velocity, J. Naval Architecture and Marine Engineering
  10(1), 49–58 (open access; source of the digitised curves).
- R. Zhao and O. M. Faltinsen (1993), Water entry of two-dimensional bodies, J. Fluid Mech.
  246, 593–612 (similarity solution, VAL-06).
