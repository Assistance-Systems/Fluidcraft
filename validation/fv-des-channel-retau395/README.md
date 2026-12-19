# Wall-resolved channel flow with the detached-eddy models, Re_τ = 395 (`fv-des-channel-retau395`)

Status: **partial.** The three detached-eddy models were run on the wall-resolved coarse channel (48 × 64 × 48 cells, 50 time units each, 64-bit numbers, on the RTX 4070 Ti), and each does what its design says, but none gives the DNS.
SST-DDES stays a RANS model from the quiet start of the case and from an LES-like one (bulk velocity +1.8 % and +1.7 %, mean velocity within 4.1 % of the DNS's, no resolved eddies at all), so it is checked in its RANS branch only; SST-IDDES goes into its LES mode with resolved eddies and a log-layer
mismatch (bulk velocity +10.1 % and still falling, mean velocity up to +16.2 % too high at y⁺ 100, resolved shear stress within 3.3 % of the DNS's from y⁺ 100); the original SST-DES goes to LES from y⁺ 35, grows resolved eddies only after t = 30 and does not settle
(bulk velocity +25.5 % and still falling by 0.2 per time unit at t = 50). The case records what the models do on this grid and checks the hybrid scheme, the switch and the card; it does not claim a wall-resolved LES. The quick tier (a small channel, about 50 s) is a test;
the three full runs are card runs and are not repeated by `cargo xtask validate`.

## Purpose

The plane turbulent channel of `fv-les-channel-retau395` with the k-ω SST detached-eddy models (SST-DDES, SST-IDDES and the original SST-DES) in place
of the subgrid model, against the same DNS. A wall-resolved channel is the case where a detached-eddy model has to do two things at once: stay a RANS model in the wall layer
(DDES keeps it there with its shielding function and IDDES with its wall-modelled branch, and the original DES does not on every grid) and turn into a large-eddy simulation in the core, where the grid is fine enough for
eddies. It checks the hybrid convection scheme (its central part is plain central differencing since 2026-12-18; the bounded central part it had before went upwind
at every local extremum of the velocity and damped the resolved eddies, as the LES scheme did, `docs/models/les-des.md`), the model's switch (how much of the channel is in LES mode),
the mean velocity in wall units and the wall friction against DNS, and that the models run on a graphics card. A known weakness of detached-eddy simulation in a channel is a mismatch of
the mean velocity in the log layer where the RANS part meets the LES part (Spalart 2009), so the profile at y⁺ 30 to 100 is the part to read.

## Reference

* **DNS:** Moser, R. D., Kim, J. and Mansour, N. N., "Direct numerical simulation of turbulent channel flow up to Re_τ = 590", Phys. Fluids 11(4), 943–945, 1999: the Re_τ = 395 case,
  the same rows as `fv-les-channel-retau395` (`reference.csv`; the authors' files have Re_τ = 392.24 where the paper's nominal value is 395). A DNS has no measurement error.

## Set-up

* The channel of the LES case: domain 2πδ × 2δ × πδ (x streamwise, y across, z spanwise), periodic in x and z, no-slip walls at y = 0 and 2δ, lengths in δ, speeds in u_τ, ν = 1/395, driven by
  a constant mean pressure gradient −dp/dx = u_τ²/δ (Re_τ = 395 by construction; the bulk velocity is the result).
* Grid: coarse 48 × 64 × 48 cells (Δx⁺ 52, Δz⁺ 26), y graded to a first cell centre at y⁺ 0.8.
* Physics: transient, `turbulence: des` with SST-DDES (the default variant), SST-IDDES and the original SST-DES, hybrid convection scheme (Travin et al. 2000: central where the model says LES, upwind-biased where it
  says RANS), BDF2 with 3 outer iterations, a fixed time step at a Courant number of 0.5 along the flow (dt 0.00319), 64-bit numbers on the card. The RANS model starts from a turbulence of its own
  (intensity 0.05, viscosity ratio 10; without it its eddy viscosity starts at 1e-8 and the run has nothing to detach from).
* Start from Reichardt's mean profile with a repeatable disturbance of the cross-stream velocity; the statistics (mean and second moments of u, averaged in time, over x and z and over the two halves
  of the channel) start at t = 25 and run to t = 50 (25 time units, 783 samples).

## Results

Three runs of 50 time units each (15 649 steps at dt 0.00319, 3 outer iterations, 64-bit numbers) on the RTX 4070 Ti, one process at a time; the statistics are taken from t = 25 to 50
(783 samples). The DNS bulk velocity is 17.545; the driving force balances at a mean wall shear of 1. Five runs more are described below: the IDDES again with the binary that prints the layer table (it reproduced the first run to every digit: the card is deterministic),
a short DDES (15 time units) for its layer table, a DDES from an LES-like start, and the SST-DES and SST-IDDES with the older bounded central part of the hybrid scheme.

| model | bulk velocity at t = 50 | against the DNS | mean wall shear at t = 50 | U⁺ against the DNS, y⁺ 5 to 300 | resolved fluctuations | the run |
|---|---|---|---|---|---|---|
| SST-DDES | 17.863 | +1.8 % | 1.001 | −1.8 % to +4.1 % | none | 4311 s, 0.275 s a step |
| SST-IDDES | 19.325 | +10.1 % | 1.041 | +2.5 % to +16.2 % | yes, below the DNS's near the wall | 4026 s, 0.257 s a step |
| SST-DES | 22.025 | +25.5 % | 1.190 | +7.0 % to +51.6 % | yes, only after t = 30; v′ and w′ far too small and u′ up to +264 % | 3567 s, 0.228 s a step |

### SST-DDES: a RANS solution

The bulk velocity settles from 18.16 at t = 1.6 through 18.49 at t = 9.6 and 17.99 at t = 25.6 to 17.86 at t = 50, the mean wall shear is 1.001 and the mean velocity is within 4.1 % of the DNS at the eight stations
(the largest at y⁺ 100). The resolved fluctuations are gone: v′, w′ and −u′v′ are 0.0000 in every layer (to the four decimals printed), and the u′ that remains (0.02 to 0.04, against the DNS's 1.0 to 2.7) is of the size of the slow fall of the bulk velocity over the window (0.7 %, which taken as a fluctuation is a ramp with
an RMS of 0.2 % of the velocity). The disturbance of the start died away and the flow went to the steady solution of the SST model.

| y⁺ | U⁺ | u′ | v′ | w′ | −u′v′ |
|---|---|---|---|---|---|
| 5 | +1.6 % | −99.1 % | −100.0 % | −100.0 % | −100.0 % |
| 10 | +0.0 % | −99.1 % | −100.0 % | −100.0 % | −100.0 % |
| 15 | −1.8 % | −99.0 % | −100.0 % | −100.0 % | −100.0 % |
| 30 | −1.5 % | −98.8 % | −100.0 % | −100.0 % | −100.0 % |
| 50 | +1.3 % | −98.4 % | −100.0 % | −100.0 % | −100.0 % |
| 100 | +4.1 % | −97.9 % | −100.0 % | −100.0 % | −100.0 % |
| 200 | +3.0 % | −97.2 % | −100.0 % | −100.0 % | −100.0 % |
| 300 | +0.9 % | −96.1 % | −100.0 % | −100.0 % | −100.0 % |

(Errors against the DNS rows of `reference.csv`; the first column is the mean velocity, which includes what the model carries, the others are the resolved statistics only.)

The end-of-run layer table of a DDES (below; from a short run of the same case, 15 time units, which reproduced the bulk velocity and the wall shear of the long run at every printed time, 18.155 at t = 1.6 and 18.494 at t = 9.6, so the card is deterministic)
shows it: the shielding function is 0.0000 in every layer and none of the volume is in the LES region, the model's eddy viscosity grows from 0.25 times the molecular at y⁺ 7 to 9.5 at y⁺ 39 and 53.9 at the centre.

That is what the shielding is for: the shielding function of the DDES, f_d = 1 − tanh((20 r_d)³) with r_d = (ν_t + ν)/(κ² d² |∇u|), is 0 where r_d is above about 0.1, and in an attached equilibrium
layer r_d is about 1 in the log layer and larger towards the centre of a channel, so the model keeps its RANS length scale there on any grid (Spalart et al. 2006). The result is the model's RANS branch, and
the run is a check of that branch (the mean velocity, the friction, the momentum balance), not a check of the LES branch of the model, which a DDES does not enter from this start (nor from the LES-like start below).

**From an LES-like start.** A DDES that starts with a low viscosity ratio is in its LES mode wherever the grid allows, so the run was repeated with the RANS model starting from a turbulence of intensity 0.01 and a viscosity ratio of 0.1 (the case's start is 0.05 and 10)
and a disturbance three times as large (`--ratio 0.1 --intensity 0.01 --amp 3`; 15 649 steps, 4263 s). It does not keep the eddies. The bulk velocity goes from 17.98 at t = 1.6 through 17.66 at t = 8 and 17.82 at t = 16 to 17.850 at t = 50 (+1.7 %), the mean wall shear
(0.96 at t = 1.6, 1.08 at t = 3.2, an undershoot to 0.93 at t = 9.6) is between 0.997 and 0.999 from t = 14 and 1.000 from t = 35, v′, w′ and −u′v′ print as 0.0000, and the u′ that is left (0.001 to 0.003) is the slow rise of the bulk velocity. The end state is the quiet start's: 0.0 % of the volume in the LES region,
the shielding function 0 in every layer, and the upwind weight and the eddy viscosity within 5 % of the short run's table below (ν_t/ν 0.24 at y⁺ 7, 9.3 at y⁺ 39, 25.2 at y⁺ 105 and 52.6 at the centre). The mean velocity against the DNS, from the two starts:

| y⁺ | 5 | 10 | 15 | 30 | 50 | 100 | 200 | 300 |
|---|---|---|---|---|---|---|---|---|
| U⁺, quiet start | +1.6 % | +0.0 % | −1.8 % | −1.5 % | +1.3 % | +4.1 % | +3.0 % | +0.9 % |
| U⁺, LES-like start | +1.0 % | −0.4 % | −2.2 % | −1.8 % | +1.0 % | +3.8 % | +2.7 % | +0.6 % |

The two runs differ by 0.6 points at a station at most: the DDES goes to its RANS solution from both starts. A start from a developed turbulent field (the end of `fv-les-channel-retau395`, say) was not tried.

### SST-IDDES: LES mode with a log-layer mismatch

From the same start the IDDES goes into its LES mode and keeps resolved eddies. The bulk velocity rises to 21.8 at t = 11 (the eddies are not in balance yet), falls to 19.83 at t = 25.6 and to 19.33 at t = 50, 10 % above the DNS,
and it is still falling at the end (by 0.5 over the averaging window): the run is not settled, and the statistics of t = 25 to 50 describe a flow on its way down. Against the DNS:

| y⁺ | U⁺ | u′ | v′ | w′ | −u′v′ |
|---|---|---|---|---|---|
| 5 | +3.3 % | −24.0 % | −80.4 % | −47.5 % | −82.9 % |
| 10 | +2.7 % | −21.5 % | −76.9 % | −43.0 % | −79.3 % |
| 15 | +2.5 % | −16.6 % | −73.6 % | −41.6 % | −73.3 % |
| 30 | +6.5 % | +4.8 % | −62.7 % | −37.4 % | −48.6 % |
| 50 | +13.5 % | +25.7 % | −48.1 % | −31.3 % | −18.5 % |
| 100 | +16.2 % | +17.0 % | −23.7 % | −21.8 % | −3.3 % |
| 200 | +11.6 % | +0.7 % | −11.2 % | −14.9 % | +1.1 % |
| 300 | +8.6 % | −1.4 % | −13.9 % | −17.3 % | −0.3 % |

(The mean velocities are 4.98, 8.66, 10.93, 14.38, 16.86, 19.21, 20.70, 21.44 against the DNS's 4.82, 8.44, 10.66, 13.49, 14.86, 16.53, 18.55, 19.74.)

The picture is the one an IDDES gives on a wall-resolved grid that is coarse along the wall: a layer next to the wall where the model is RANS and the resolved v′, w′ and −u′v′ are small (73 to 83 % short at y⁺ 5 to 15),
and eddies outside it. The mean velocity is too high through the log layer and the outer layer, by 13 to 16 % at y⁺ 50 to 100 (the log-layer mismatch, where the RANS layer and the resolved turbulence meet, Spalart 2009), the near-wall peak of u′
has moved out (2.54 at y⁺ 39 against the DNS's 2.74 near y⁺ 15), and from y⁺ 100 the resolved shear stress is within 3.3 % of the DNS's and u′ within 1.4 % from y⁺ 200. What the model carries itself is not in the resolved
statistics, so the shortfall of the shear stress next to the wall is not an error in the momentum balance by itself; the mean velocity, which has both parts, is what to read there.

The layer table of the end state (below) lets the model's part be put back: the resolved −u′v′ of the profile, the model's ν_t dU/dy (ν_t/ν of the layer table times the gradient of the mean velocity) and the viscous dU/dy add up, in every layer, to the stress
that the momentum balance asks, 1 − y⁺/395, within 3.5 % (0.866 against 0.866 at y⁺ 53, 0.660 against 0.661 at y⁺ 134; the flow is nearly steady at the end, so the end state and the average can be mixed here). The model carries 49 % of the stress at y⁺ 19,
25 % at y⁺ 39, 10 % at y⁺ 53 and at most 3.5 % from y⁺ 80. So the stress is right, and the shift of the mean velocity is built up where the model hands the stress over to the resolved eddies: U⁺ is too high by 0.27 at y⁺ 15, 0.88 at y⁺ 30, 2.0 at y⁺ 50 and 2.7 at y⁺ 100,
the mean gradient at y⁺ 39 is 0.126 (the DNS's 0.068, between y⁺ 30 and 50), and beyond y⁺ 60 the profile runs about parallel to the DNS's, 2 to 3 u_τ too high. That is a log-layer mismatch. The upwind part of the hybrid scheme is still about 0.45 there (y⁺ 39 to 53,
where the resolved eddies are small), which damps them. Whether the mismatch comes from that, from the grid (coarse along the wall, Δx⁺ 52 and Δz⁺ 26), from the cell size of the model (Gritskevich et al.'s, without the wall-normal step of Shur et al., `docs/models/les-des.md`)
or from the model's blending was not tested.

### SST-DES: LES from y⁺ 35, eddies only after t = 30, and a flow that does not settle

The original SST-DES has no shielding, so the grid alone decides where the model is LES: from y⁺ about 35 to the centre of the channel, 91.4 % of the volume (the layer table below). The flow does not settle, and the progress lines show why.
Up to about t = 30 the run is a smooth RANS-like adjustment without resolved eddies (the bulk velocity rises from 18.2 at t = 1.6 to 26.2 at t = 30.4, the mean wall shear from 0.61 at t = 5 to 0.87), and the same run with the older bounded central part,
which never gets eddies, stays within 0.04 of it in bulk velocity until then (the next section). After that the disturbance of the start grows into resolved eddies and the flow overshoots: the wall shear jumps to 1.41 at t = 36.8, the bulk velocity
peaks at 26.5 at t = 33.6 and falls, the wall shear rings (1.18 at t = 40, 1.51 at t = 44.7, 1.19 at t = 50), and at t = 50 the bulk velocity, 22.0, is still falling by about 0.2 per time unit. The statistics of t = 25 to 50 are therefore an average over
a smooth flow (the first 7 time units), a transition and the overshoot that follows, not over a flow in its own equilibrium, and the u′ of the core (3.6 at y⁺ 300 against the DNS's 1.0) includes the swing of the whole flow. Against the DNS:

| y⁺ | U⁺ | u′ | v′ | w′ | −u′v′ |
|---|---|---|---|---|---|
| 5 | +13.5 % | −12.6 % | −94.4 % | −76.1 % | −96.4 % |
| 10 | +9.5 % | −14.8 % | −93.3 % | −73.9 % | −95.8 % |
| 15 | +7.0 % | −10.1 % | −92.2 % | −73.4 % | −94.5 % |
| 30 | +8.5 % | +18.1 % | −88.3 % | −71.5 % | −87.7 % |
| 50 | +16.3 % | +52.4 % | −82.0 % | −68.1 % | −75.2 % |
| 100 | +34.0 % | +61.9 % | −65.7 % | −57.9 % | −47.1 % |
| 200 | +44.6 % | +80.3 % | −39.0 % | −36.5 % | −23.0 % |
| 300 | +51.6 % | +264.4 % | −18.2 % | −19.5 % | −0.9 % |

(The mean velocities are 5.47, 9.25, 11.41, 14.64, 17.28, 22.16, 26.83, 29.94 against the DNS's 4.82, 8.44, 10.66, 13.49, 14.86, 16.53, 18.55, 19.74.)

This is the behaviour that DDES and IDDES were made against (modelled-stress depletion, Spalart et al. 2006; the advice `bp.des.grid_induced_separation` says to use DDES). Where the model turns to LES it gives up most of its eddy viscosity (the end state has
ν_t/ν = 5.5 at y⁺ 39 and 3.7 at y⁺ 105, where a RANS log layer has about κ y⁺ = 16 and 43), and the grid, Δx⁺ 52 and Δz⁺ 26, is too coarse for eddies that make up the stress: until the eddies grow there is nothing resolved to carry it, the mean velocity gradient steepens
and the whole profile moves up (the run of the next section with the bounded central part never gets eddies and shows the limit: the model alone carries the stress, the gradient is about four times the log law's at y⁺ 100 and the bulk velocity reaches 28).
The eddies that come after t = 30 take over part of the stress: averaged over the window, the resolved −u′v′ is 75 % short at y⁺ 50 and 47 % short at y⁺ 100, v′ and w′ are 58 to 94 % short from y⁺ 5 to 100 (the window includes the first 7 time units without eddies, so the end state is better
than these averages). As a check, the model's own part, ν_t dU/dy from the end-state layer table and the mean profile, is 0.80 at y⁺ 23 (75 % of the stress there) and 0.24 at y⁺ 105 (34 %), and the resolved, modelled and viscous parts add up to 1.06 and 0.69
against the 0.94 and 0.73 that the momentum balance asks (a rough check, as the end state and the average over a flow that is not steady are mixed): the stress the printout of resolved statistics lacks is what the model carries. Whether the flow would settle at a better
state than that of t = 50 cannot be told from 50 time units, and a much longer run does not fit in one process on this machine (the host memory growth, below).

### The effect of the central part of the blend in the channel

Until 2026-12-18 the central part of the hybrid scheme was the bounded central scheme, which goes to upwind at every local extremum of the velocity (`docs/models/les-des.md`; the exact vortex of `fv/tests/des_translating_vortex.rs` keeps 0.425 of its
energy with the plain central part and 0.075 with the bounded one when carried along at ten times its speed). The runs were repeated with the older blend, the same case and the same binary except for the six source files of the change
(`fv/src/ops.rs`, `fv/src/periodic.rs`, `fv/src/vof/scale.rs`, `fv/src/scale_resolving.rs`, `fv/src/gpu/fv.wgsl`, `fv/src/gpu/fvops.rs`), on the card as well. SST-IDDES, errors against the DNS with the plain central part (new) and the bounded one (old):

| y⁺ | U⁺: new / old | u′: new / old | v′: new / old | w′: new / old | −u′v′: new / old |
|---|---|---|---|---|---|
| 5 | +3.3 % / +2.8 % | −24.0 % / −23.6 % | −80.4 % / −83.0 % | −47.5 % / −47.0 % | −82.9 % / −86.0 % |
| 10 | +2.7 % / +2.2 % | −21.5 % / −20.7 % | −76.9 % / −79.6 % | −43.0 % / −41.7 % | −79.3 % / −82.7 % |
| 15 | +2.5 % / +2.1 % | −16.6 % / −15.2 % | −73.6 % / −76.5 % | −41.6 % / −40.0 % | −73.3 % / −77.3 % |
| 30 | +6.5 % / +6.4 % | +4.8 % / +8.9 % | −62.7 % / −66.3 % | −37.4 % / −35.9 % | −48.6 % / −54.7 % |
| 50 | +13.5 % / +14.2 % | +25.7 % / +36.6 % | −48.1 % / −53.1 % | −31.3 % / −29.7 % | −18.5 % / −24.8 % |
| 100 | +16.2 % / +17.4 % | +17.0 % / +29.2 % | −23.7 % / −31.4 % | −21.8 % / −22.7 % | −3.3 % / −10.4 % |
| 200 | +11.6 % / +13.1 % | +0.7 % / +8.2 % | −11.2 % / −20.3 % | −14.9 % / −18.3 % | +1.1 % / −6.5 % |
| 300 | +8.6 % / +10.9 % | −1.4 % / +9.6 % | −13.9 % / −22.1 % | −17.3 % / −17.3 % | −0.3 % / −6.4 % |

Bulk velocity at t = 50: 19.325 (+10.1 %) new, 19.595 (+11.7 %) old; mean wall shear 1.041 and 0.957; the mean of the absolute errors of the 40 comparisons 28.2 % and 31.4 %; the share of the volume in the LES region 91.4 % and 91.5 %.
The direction is the one the exact test gives (less numerical damping, more resolved eddies): v′ and −u′v′ are closer to the DNS at every station with the new part, u′ at every station from y⁺ 30, the bulk velocity is 0.27 lower. The size is small, 3 to 12
points at a station, and what two realisations of 25 time units differ by in a chaotic flow was not estimated, so this is evidence that the change does no harm in the channel and moves the resolved stresses the right way, not that it changes the picture:
the mismatch of the IDDES is the same with either part.

The original SST-DES shows the effect much more clearly. With the bounded central part the run has no resolved fluctuation at all: v′, w′ and −u′v′ print as 0.0000 at every station, and the u′ that is left (0.19 at y⁺ 5, 1.0 at y⁺ 300)
is the slow rise of the bulk velocity during the averaging window (25.4 at t = 25.6, 28.0 at t = 50), not turbulence. The model alone carries the shear stress, with an eddy viscosity of about 5 to 6.4 times the molecular from y⁺ 33 to 200 (the DDES's RANS solution has 9.5 at y⁺ 39
and 25.9 at y⁺ 105): the gradient of the mean velocity is about four times the log law's at y⁺ 100, the mean velocity is 28 % too high there and 76 % at y⁺ 300, the bulk velocity ends at 28.03 (+59.8 %) and is still rising, and the mean wall shear is 0.947.
The share of the volume in the LES region is 92.4 % (91.4 % with the plain central part). Errors against the DNS with the plain central part (new) and the bounded one (old), the latter −100 % where nothing is resolved:

| y⁺ | U⁺: new / old | u′: new / old | v′: new / old | w′: new / old | −u′v′: new / old |
|---|---|---|---|---|---|
| 5 | +13.5 % / −9.5 % | −12.6 % / −89.6 % | −94.4 % / −100.0 % | −76.1 % / −100.0 % | −96.4 % / −100.0 % |
| 10 | +9.5 % / −9.1 % | −14.8 % / −89.2 % | −93.3 % / −100.0 % | −73.9 % / −100.0 % | −95.8 % / −100.0 % |
| 15 | +7.0 % / −9.5 % | −10.1 % / −88.6 % | −92.2 % / −100.0 % | −73.4 % / −100.0 % | −94.5 % / −100.0 % |
| 30 | +8.5 % / −6.6 % | +18.1 % / −85.0 % | −88.3 % / −100.0 % | −71.5 % / −100.0 % | −87.7 % / −100.0 % |
| 50 | +16.3 % / +2.0 % | +52.4 % / −79.3 % | −82.0 % / −100.0 % | −68.1 % / −100.0 % | −75.2 % / −100.0 % |
| 100 | +34.0 % / +27.9 % | +61.9 % / −65.0 % | −65.7 % / −100.0 % | −57.9 % / −100.0 % | −47.1 % / −100.0 % |
| 200 | +44.6 % / +56.6 % | +80.3 % / −38.6 % | −39.0 % / −100.0 % | −36.5 % / −100.0 % | −23.0 % / −100.0 % |
| 300 | +51.6 % / +75.8 % | +264.4 % / +2.4 % | −18.2 % / −100.0 % | −19.5 % / −100.0 % | −0.9 % / −100.0 % |

The progress lines (bulk velocity and mean wall shear at the printed times) show where the two runs part:

| t | bulk velocity: new / old | mean wall shear: new / old |
|---|---|---|
| 9.62 | 21.160 / 21.163 | 0.638 / 0.638 |
| 17.6 | 23.664 / 23.668 | 0.733 / 0.733 |
| 25.58 | 25.436 / 25.446 | 0.815 / 0.816 |
| 28.77 | 25.968 / 25.988 | 0.850 / 0.842 |
| 30.37 | 26.189 / 26.229 | 0.870 / 0.854 |
| 31.97 | 26.370 / 26.451 | 0.904 / 0.866 |
| 33.56 | 26.473 / 26.656 | 0.983 / 0.876 |
| 35.16 | 26.388 / 26.846 | 1.128 / 0.885 |
| 36.75 | 25.962 / 27.021 | 1.409 / 0.894 |
| 41.54 | 24.826 / 27.468 | 1.214 / 0.917 |
| 44.74 | 23.510 / 27.710 | 1.514 / 0.930 |
| 50 | 22.025 / 28.032 | 1.190 / 0.947 |

The two runs are the same through the first 20 time units (the bulk velocities differ by 0.004 at most) and agree to 0.01 at t = 25.6. After that the difference doubles about every 1.6 time units (0.020 at t = 28.8, 0.040 at 30.4, 0.081 at 32.0, 0.183 at 33.6, 0.458 at 35.2,
1.06 at 36.8), the way a disturbance grows that nothing damps. With the plain central part it becomes resolved eddies, the wall shear jumps and the bulk velocity turns down; with the bounded part the flow keeps its smooth rise. The mechanism was not isolated: the bounded central part goes
to upwind at every local extremum of the velocity, which would damp a small disturbance in the cells where it is trying to grow, and the plain central part does not. So for the original SST-DES, which has no shielding and in which the model gives up most of its viscosity where it
turns to LES, the central part of the blend decides whether resolved eddies exist in this channel at all: the plain one lets them grow, and they come late and carry only part of the stress (the section above). One realisation of each: the difference between no fluctuations and some does not
depend on the sample, the small differences of the IDDES might.

### Where the models are in LES mode

The end of a run with `--profile` prints the state of the last step by layer (half channel, averaged over x, z and the two halves): the share of the volume in the LES region (where the hybrid length is below the RANS length), the weight of the upwind part of
the hybrid scheme, the shielding function and the eddy viscosity over the molecular.

SST-DES (the original DES shows 1 as its shielding: it has none):

| y⁺ | share in LES region | upwind weight | ν_t/ν |
|---|---|---|---|
| 2.5 | 0 | 1.000 | 0.003 |
| 6.7 | 0 | 1.000 | 0.31 |
| 12.0 | 0 | 1.000 | 1.46 |
| 18.9 | 0 | 0.909 | 3.12 |
| 23.0 | 0 | 0.558 | 4.00 |
| 27.7 | 0.0004 | 0.274 | 4.78 |
| 32.9 | 0.302 | 0.146 | 5.34 |
| 38.8 | 0.9965 | 0.096 | 5.53 |
| 52.9 | 1 | 0.054 | 5.01 |
| 92.2 | 1 | 0.007 | 3.85 |
| 168.2 | 1 | 0.002 | 3.11 |
| 381.5 | 1 | 0.012 | 2.39 |

91.4 % of the volume is in the LES region. The weight of the upwind part falls from 1 at the wall to below 0.1 where the model turns to LES and to 0.002 to 0.01 in the core.

SST-IDDES (the same run again with the layer table, which reproduced the first run to every digit of the progress lines and the profile: the card is deterministic):

| y⁺ | share in LES region | upwind weight | shielding | ν_t/ν |
|---|---|---|---|---|
| 2.5 | 0 | 1.000 | 0 | 0.002 |
| 6.7 | 0 | 1.000 | 0 | 0.196 |
| 12.0 | 0 | 1.000 | 0 | 0.92 |
| 18.9 | 0 | 0.983 | 0 | 1.80 |
| 23.0 | 0 | 0.872 | 0 | 2.13 |
| 27.7 | 0.350 | 0.672 | 0.009 | 2.22 |
| 32.9 | 0.555 | 0.512 | 0.154 | 2.10 |
| 38.8 | 0.742 | 0.450 | 0.399 | 1.79 |
| 45.4 | 0.874 | 0.452 | 0.650 | 1.38 |
| 52.9 | 0.945 | 0.451 | 0.813 | 1.03 |
| 61.2 | 0.980 | 0.409 | 0.903 | 0.81 |
| 80.8 | 0.999 | 0.271 | 0.982 | 0.61 |
| 104.8 | 1 | 0.153 | 0.995 | 0.63 |
| 168.2 | 1 | 0.051 | 0.998 | 0.97 |
| 381.5 | 1 | 0.009 | 0.999 | 1.60 |

Also 91.4 % of the volume is in the LES region, but the IDDES hands over later and more gradually than the SST-DES: the layer next to the wall, to y⁺ 23, is RANS (the wall-modelled branch), the share of LES rises from 0.35 at y⁺ 28 to 0.94 at y⁺ 53, the shielding
function from 0 at y⁺ 23 to 0.9 at y⁺ 61 and 0.99 from y⁺ 92, and the eddy viscosity in the LES region is 0.6 to 2.2 times the molecular (3 to 5.5 in the SST-DES).

SST-DDES (the end state of the short run, 15 time units, 4687 steps; the long run was made with a binary that did not print this table):

| y⁺ | share in LES region | upwind weight | shielding | ν_t/ν |
|---|---|---|---|---|
| 2.5 | 0 | 1.000 | 0 | 0.002 |
| 6.7 | 0 | 1.000 | 0 | 0.25 |
| 12.0 | 0 | 1.000 | 0 | 1.42 |
| 18.9 | 0 | 0.788 | 0 | 3.37 |
| 23.0 | 0 | 0.293 | 0 | 4.64 |
| 27.7 | 0 | 0.076 | 0 | 6.10 |
| 32.9 | 0 | 0.015 | 0 | 7.74 |
| 38.8 | 0 | 0.001 | 0 | 9.54 |
| 52.9 | 0 | 0 | 0 | 13.6 |
| 104.8 | 0 | 0 | 0 | 25.9 |
| 168.2 | 0 | 0 | 0 | 37.1 |
| 253.0 | 0 | 0 | 0 | 47.0 |
| 381.5 | 0 | 0 | 0 | 53.9 |

0.0 % of the volume is in the LES region: the DDES is a RANS model in every cell, and the hybrid scheme's upwind weight is 0 beyond y⁺ 45 (plain central differencing in the whole outer region) because the model's turbulent length scale there, √((ν + ν_t)/(C_μ^{3/2} K)), is more than twice the grid's C_DES Δ_max (the blending function of Strelets 2001 is then 0, `fv/src/turbulence/des.rs`).

## Tolerances

`tolerances.toml` holds the quick-tier assertions (the test asserts them) and, for the full runs, the numbers measured on the card with the bounds they would give: each bound is above the measured error by a margin,
and none of them is asserted by anything, because no test runs the full case (a CPU run would take about 23 hours on 32 threads, the card run about 70 minutes and needs the card). They are what a later run is read against:

* SST-DDES: bulk velocity within 5 % of the DNS (measured +1.8 %); mean wall shear within 3 % of 1 (measured 1.001); U⁺ at the eight stations within 6 % (measured at most 4.1 %, y⁺ 100); v′, w′ and −u′v′ below 1e-3 at every
  station (they print as 0.0000: a run that shows resolved eddies is not in the RANS branch this case records).
* SST-IDDES: bulk velocity within 15 % (measured +10.1 %, and still falling); U⁺ within 20 % (measured at most +16.2 %, y⁺ 100); −u′v′ at y⁺ 100 to 300 within 8 % (measured at most 3.3 %); u′ at y⁺ 200 and 300 within 5 %
  (measured at most 1.4 %); v′ and w′ at y⁺ 100 to 300 within 30 % (measured at most 23.7 %). The layer below y⁺ 100, where the model carries part of the stress and the resolved statistics are short, is not gated.
* SST-DES: not gated. It is in the case to show the modelled-stress depletion that DDES and IDDES are made against (measured: bulk velocity +25.5 %, U⁺ up to +51.6 %, worst of the 40 comparisons u′ at y⁺ 300 +264.4 %, and a flow that is not steady).

## Known limitations

* **One realisation of 25 time units** per model (about 70 flow-throughs). The sampling error of the fluctuations (a few per cent) was not estimated, and the IDDES's mean was still falling when the averaging ended.
* **Resolved statistics only.** The stress the model carries is not in −u′v′ or in the RMS values, and the total stress (resolved, modelled and viscous) was not compared with the balance 1 − y/δ; the mean velocity,
  the wall shear and the bulk velocity do include the model's part.
* **Two starts for the DDES, one for the others.** The DDES stays RANS from the case's quiet start (viscosity ratio 10, a small disturbance) and from an LES-like one (viscosity ratio 0.1, a disturbance three times as large), with the same end state;
  the IDDES and the SST-DES went to LES mode from the quiet start, and were not run from the other. A start from a developed turbulent field (the end of `fv-les-channel-retau395`, say) was not tried, so whether a DDES that already has resolved eddies keeps them on this grid is not known.
* **One grid, one Courant number.** The mismatch of the IDDES is not attributed (grid, the cell size of the model, the blending); there is no grid study.
* **The IDDES uses Gritskevich et al.'s cell size without the wall-normal step of Shur et al.** (`docs/models/les-des.md`).
* **64-bit numbers only.** A wall-resolved DES in 32-bit numbers (a first cell below y⁺ of about 1) has the SST model's k off the CPU's (`docs/models/les-des.md`, cause not found), so the runs use 64-bit numbers.
* **No CPU run of the full case.** The agreement of the card with the CPU is tested on a small channel (`fv/tests/gpu_des.rs`: velocity 4e-13, pressure 3e-12, k 3e-10 in 64-bit numbers); a long LES or DES run does not follow the CPU's
  in detail, so the statistics are what would be compared.
* **Host memory.** A run on the WSL path with the dzn driver grows by about 1.2 MB of host memory per step (17 to 22 GB for one of these runs): one process at a time, and a machine with at least 32 GB.
* **The SST-DES run is not stationary** (the bulk velocity rises from 18 to 26.5 by t = 34 and falls to 22.0 at t = 50, still falling by 0.2 per time unit, and the resolved eddies grow only after t = 30), so its statistics are an average over a
  transition and its overshoot, not the mean of a settled flow. The stress budget in the SST-DES section mixes the end state of the layer table with the time average and is a rough check. The SST-IDDES run was also still falling at t = 50 (by 0.04 per time unit).

## How to run

`cargo xtask validate fv-des-channel-retau395` runs the quick tier (the small periodic channel with DES, DDES and IDDES, about 50 s; `fv/tests/des_channel_retau395.rs`). The full run is not a test: it is made on a
graphics card (a CPU run would take more than a day), one process at a time and with an eye on the host memory (`docs/models/les-des.md`, the growth of about 1.2 MB a step on the WSL path):

```
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- --des sst-ddes --cpu-steps 0 --no-f32 --steps 10 --run 50 --report 500 --stats-every 10 --stats-from 25 --profile
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- --des sst-iddes --cpu-steps 0 --no-f32 --steps 10 --run 50 --report 500 --stats-every 10 --stats-from 25 --profile
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- --des sst-des --cpu-steps 0 --no-f32 --steps 10 --run 50 --report 500 --stats-every 10 --stats-from 25 --profile
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- --des sst-ddes --ratio 0.1 --intensity 0.01 --amp 3 --cpu-steps 0 --no-f32 --steps 10 --run 50 --report 500 --stats-every 10 --stats-from 25 --profile
```

The fourth command is the DDES from the LES-like start. Each run takes 60 to 72 minutes on the RTX 4070 Ti (0.23 to 0.28 s a step, 15 649 steps). `--ratio` and `--intensity` set the turbulence the RANS model starts from (defaults 10 and 0.05; with a low ratio the model starts in its LES mode where the grid allows) and `--amp` the size of the
disturbance of the start: the options with which another start than the case's quiet one can be tried. The profile printout gives the time-averaged profile (over x, z and the two halves of the channel) and compares it with the DNS rows of `reference.csv` at the eight stations. It holds the resolved
statistics only: in the layers where the model is in its RANS mode, the stress the model carries is not in the RMS values or in −u'v', so those are expected below the DNS's there whatever the model does; the mean velocity,
the wall shear and the bulk velocity include the modelled part.

## Sources (clean-room)

* Moser, Kim & Mansour (1999), above.
* Spalart, P. R., Deck, S., Shur, M. L., Squires, K. D., Strelets, M. Kh. and Travin, A., "A new version of detached-eddy simulation, resistant to ambiguous grid densities", Theor. Comput. Fluid Dyn. 20, 181–195, 2006 (DDES).
* Shur, M. L., Spalart, P. R., Strelets, M. Kh. and Travin, A. K., "A hybrid RANS-LES approach with delayed-DES and wall-modelled LES capabilities", Int. J. Heat Fluid Flow 29, 1638–1649, 2008 (IDDES).
* Gritskevich, M. S., Garbaruk, A. V., Schütze, J. and Menter, F. R., "Development of DDES and IDDES formulations for the k-ω shear stress transport model", Flow Turbul. Combust. 88, 431–449, 2012 (SST-DDES, SST-IDDES).
* Strelets, M., "Detached eddy simulation of massively separated flows", AIAA 2001-0879, 2001 (SST-DES).
* Travin, A., Shur, M., Strelets, M. and Spalart, P. R., "Physical and numerical upgrades in the detached-eddy simulation of complex turbulent flows", in Advances in LES of Complex Flows, Kluwer, 239–254, 2002 (the hybrid scheme).
* Spalart, P. R., "Detached-eddy simulation", Annu. Rev. Fluid Mech. 41, 181–202, 2009 (the log-layer mismatch).
