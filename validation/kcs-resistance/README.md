# KCS calm-water resistance, Tokyo 2015 Case 2.1 (`kcs-resistance`)

## Purpose
A towing-tank benchmark for the free-surface RANS solver: total resistance, sinkage and trim of
the KRISO Container Ship at model scale. It exercises IGES hull import (`fluidcraft_mesh::iges`),
the octree mesher with a free-surface band, the two-phase solver with k-ω SST, the inflow with
a water level, damping zones and the 6-DOF heave/pitch release.

## Reference
Tokyo 2015 Workshop on CFD in Ship Hydrodynamics, Case 2.1: KCS without propeller, with rudder,
Fr = 0.26, model 1:31.6. Towing-tank data by KRISO (presentation "Day2-AM2-KCS-Resistance",
Kim, on https://t2015.nmri.go.jp). C_T = 3.711e-3, sinkage -13.94 mm, trim -0.169°. The
submitted CFD results were typically within 1-2 % of C_T on 1-7 million cells.

Licence: the hull IGES and offsets carry no stated terms of use, so they are not in this
repository. Download `KCS_hull_SVA.zip` (and optionally `KCS_Rudder.zip`) from
https://t2015.nmri.go.jp/kcs_gc.html.

## Set-up
Lpp 7.2786 m, draft 0.3418 m, displacement 1.649 m³ (the imported, closed hull gives 1.6494 m³),
wetted surface 9.5531 m² incl. rudder, U = 2.196 m/s, Re = 1.26e7, ρ = 999.5 kg/m³.
Half model on the centre plane. Domain -2.5..2.5 Lpp long, 1.5 Lpp wide, 1 Lpp deep, 0.14 m of
air. Inflow with the still-water level at x+, ramped from 0 over 2 s; hydrostatic outlet at x-;
slip sides, bottom and centre plane; atmosphere at the top. Damping zones at the outlet and
the side. Grids: tiny Lpp/60, coarse Lpp/150, medium Lpp/212, fine Lpp/300 in the band and near
the hull. k-ω SST with the all-y+ wall treatment. Heave and pitch are free after the release.

## Results
None yet that we trust. The building blocks are checked:

| Check | FluidCraft | Reference | Error | Tolerance |
|---|---|---|---|---|
| Flat plate C_f, two-phase solver, low y+ | | TMR 2.717e-3 | -2.52 % | 5 % |
| Flat plate C_f, two-phase solver, all y+ at y+ ≈ 40 | | TMR 2.717e-3 | -0.60 % | 8 % |
| Closed hull displacement from IGES | 1.6494 m³ | 1.6490 m³ | +0.02 % | |

## Tolerances
See tolerances.toml. The ship target is C_T within 3 %.

## Known limitations
- Prism layers on the snapped octree mesh used to fold at the hull (faces past 90°), and the
  two-phase solver diverged in them. The hull mesh now has layers by default, sized for y+ of
  about 50 at the centre of the first layer. Wall faces whose prisms would fold or lean too far
  get none, and neither do hull faces that point mostly up or down from 8 cm below the waterline
  upward, or any hull face more than 6 cm above it. The two-phase solver limits its convection
  gradient on rough meshes. If the mesher cannot build the layers, the run goes on without them
  and y+ is far above the wall-function range on coarse grids. No KCS result is trusted yet
  (see Results).
- Run time: about 7 s per step for 0.7 M cells on a cloud CPU.
- Overset towing (the hull moving through still water) is the planned cross-check.

## How to run
```
cargo run --release -p fluidcraft-fv --example kcs -- --iges KCS_hull_SVA.igs --grid coarse --out kcs-coarse
```
Options: `--grid tiny|coarse|medium|fine`, `--t-end <s>`, `--release <s>` (6-DOF release time),
`--fixed` (no motion), `--mesh-only`, `--full` (no centre-plane symmetry). Output: `history.csv`
(C_T, C_F, sinkage, trim per step) and VTU field files every 5 s.

Restart files: the run saves its whole state (flow, turbulence, moved mesh, 6-DOF body, time
step) to `<out>/restart/` every 15 minutes of wall-clock time and at the end, keeping the newest
two (`--checkpoint-every <min>`, 0 = off; `--keep <n>`). After a crash or a restarted machine,
run the same command again with `--resume`: it continues from the newest file that reads back
whole, and `history.csv` continues from there. A finished run continues for longer with
`--resume --t-end <larger>`. The continuation is bit for bit the run that never stopped.
`cargo xtask validate kcs-resistance` runs the quick-tier flat-plate checks.

## Sources (clean-room)
- Tokyo 2015 workshop pages and the KRISO EFD presentation (above).
- Menter, Kuntz, Langtry (2003), SST; NASA Turbulence Modeling Resource, 2DZP flat plate.
- Piegl & Tiller, The NURBS Book (B-spline surface evaluation); IGES 5.3 specification.
No CFD source code or tutorial cases for this hull were used.
