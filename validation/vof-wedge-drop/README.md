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
in the test. Two structured regions share the knuckle's vertical line: under the wedge
30, 45 or 60 cells along it, beside it the same rows growing out to the side. The water goes 3 m to
the side and 3 m down, twelve times the half beam: slip walls at the side, the bottom held at rest.
No gravity (V²/(gB) ≈ 8; buoyancy is under 2 % of the force). The force on the half model per unit
length is doubled and multiplied by 0.2 m.

Up to 0.14.0 the water ended 0.75 m from the wedge. What the wedge pushes away has to rise beside it, and in so
narrow a tank that takes force of its own: the peak was 15 to 20 % higher.

## Results

| Cells along the wedge | Cells | Impact phase (1–10 ms), computed / measured | 4–12 ms, computed / a wedge without ends | Peak, computed / measured | Peak time |
|---|---|---|---|---|---|
| 30 | 3 510 | 1.07 | 1.00 | 1.44 | +0.3 ms |
| 45 | 7 122 | 1.13 | 1.00 | 1.42 | +0.4 ms |
| 60 | 11 970 | 1.12 | 0.99 | 1.41 | +0.5 ms |

The force rises at the right time and with the right shape, the jet leaves the knuckle at about
14 ms, and the force falls after that as in the test. Two gaps, which no mesh takes away:

1. **Impact phase, 7 to 13 % high.** Before the flow reaches the knuckle, the force on a wedge without ends is known: 14.14 ρv²z
   per unit length at the depth z and the speed v (the similarity solution of VAL-06), and half of that coefficient times ρz² for each
   m/s² by which the wedge changes its speed. The runs are within 1 % of it. The measured force is 11 to 13 % under it, from 4 to 10 ms. The
   measurement is on a 3D model: water escapes past the ends of the 1 m long rig, and Zhao et al. attribute part of the
   difference to 3D effects. A 2D computation is therefore expected to be high, but how much of the difference is 3D is
   not known from the data.
2. **Peak, 1.4 to 1.5 times the measurement.** The measured force levels off at 5 kN from 12 ms on. That of a wedge without ends goes on
   rising until the flow comes to the knuckle, to 6.5 kN at 16 ms, and so does the computed one: its highest mean over 1 ms is 6.6 to 6.8 kN. Shorter blows,
   as the water passes from cell to cell, stand on top of it (means over 0.25 ms are up to 6.9 to 7.2 kN). So the computed peak is that of a wedge
   without ends. What it has over the measured one is due to the ends of the model, or to a flow that leaves the knuckle sooner in the test; the
   data cannot tell. Another 2D CFD study of the same test (Rahaman et al. 2013, Fluent)
   levels off at 5.7 kN. This is an open item for the lifeboat, whose hull has knuckles and spray rails: see VALIDATION.md.

Status: **partial**. The gates hold today's level (impact phase 0.97–1.20 × the measurement, 4–12 ms 0.90–1.05 × a wedge without ends,
peak at most 1.65 ×, peak within 1.5 ms, water volume to 1e-9), so any change is noticed. With the solver of 0.14.0 in this tank the impact
phase is 1.15 to 1.18 × the measurement and the peak 1.56 to 1.66 ×: the last cell of water got half of its push from the pressure, see "The face
between water and air" in VALIDATION.md.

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
