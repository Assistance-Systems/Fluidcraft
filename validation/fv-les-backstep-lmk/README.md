# Wall-resolved LES of the backward-facing step (`fv-les-backstep-lmk`)

Status: **not validated; the full run has not been made.** The set-up, the mesh generator, the inflow, the
checkpointed GPU driver and the post-processing exist (`fv/examples/gpu_les_backstep.rs`); the quick tier
runs an LES smoke test instead.

## Purpose

The reference LES case for separation at a sharp edge and reattachment: the reattachment length is the
measure. Re_h = 5100 has a DNS (Le, Moin & Kim 1997) and an experiment (Jovic & Driver 1994), so a wall-resolved
LES can be held to the DNS's 6.28 h, unlike the Driver & Seegmiller case (`fv-backstep`, Re_h 36 000), which is
only reachable by RANS or DES.

## Reference

* Le, H., Moin, P. and Kim, J., "Direct numerical simulation of turbulent flow over a backward-facing step",
  J. Fluid Mech. 330, 349-374, 1997: Re_h = 5100, expansion ratio 1.2, reattachment x_r = 6.28 h.
* Jovic, S. and Driver, D. M., "Backward-facing step measurements at low Reynolds number, Re_h = 5000", NASA
  TM-108807, 1994: x_r = 6.0 +- 0.15 h. The experiment and the DNS differ by 4.5 %, more than the 1 % aim: the
  DNS is the reference, the experiment's scatter is the honest floor of what "agreement" means.
* `reference.csv` holds the two lengths. The DNS's profiles and skin friction are still to be typed in from the
  authors' published data (open data only).

## Set-up

Lengths in h, speeds in U0. Inflow plane 10 h ahead of the step, outlet 30 h behind it, roof at y = 6 h (slip),
span 4 h (periodic). A mean boundary layer (Coles' law of the wake over Reichardt's law, delta 1 h, u_tau 0.047)
with synthetic eddies scaled by a fluctuation profile (u' peak 2.7 u_tau at y+ = 15, v' and w' 0.55 and 0.7 of
it, a u'v' correlation of -0.45) is written to the inlet faces on the device before each step
(`GpuSimple::set_boundary_velocity`). Production grid 275 x 106 x 56 = 1.45 million cells: first cell 0.0045 h
(about 1 wall unit at the inflow), 0.08-0.11 h in x near the step, 0.07 h across the span. WALE, central
convection, BDF2, dt 0.02 h/U0 (Courant about 0.25 at the start).

## Results

None yet.

## Known limitations

* The inflow is synthetic: the boundary layer has to develop its own turbulence over the 10 h ahead of the step,
  so the layer at the step (Re_theta, Cf) differs from the DNS's recycled inflow; this is the main suspect for a
  reattachment error.
* A fixed-pressure outlet with central convection: backflow of eddies through the outlet is the stability risk
  (the cells grow to about 0.8 h at the outlet to damp the eddies).
* The roof is a slip wall in this set-up; check against the DNS's roof condition.
* The host memory of a GPU process grows by about 1.1 MB per step on the PC's driver
 : the driver script restarts the process every few thousand steps from
  the checkpoint (`--max-steps`, `--resume`).

## How to run

```sh
# a quick look, 90 000 cells, on any machine with a Vulkan device or `--no-gpu`
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_backstep -- --refine 0.5 --run 50 --out out/coarse
# the production run (1.45 M cells) on a card, in pieces of 8000 steps; exit code 3 means "start me again with --resume"
while true; do
  cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_backstep -- --refine 1 --run 800 --stats-from 150 --max-steps 8000 --resume --out out/prod
  [ $? -ne 3 ] && break
done
```

`out/prod/floor.csv`, `profile_x*.csv` and `summary.txt` hold the averages and the reattachment length.
