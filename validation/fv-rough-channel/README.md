# Fully rough channel: Nikuradse's rough-wall law and Colebrook's friction factor (`fv-rough-channel`)

## Purpose
The basic check of rough walls: a channel whose walls are covered with sand so coarse that the
flow is fully rough (k_s+ above 90). The velocity profile above the wall then follows
Nikuradse's fully rough log law, which no longer depends on the viscosity, and the friction
factor of the duct follows Colebrook's formula. It exercises the rough law of the wall in all
four RANS models (k-ω SST, Spalart–Allmaras, Wilcox's k-ω, realizable k-ε), the virtual wall
origin the models see, the wall shear and the k_s+ field.

## Reference
* J. Nikuradse (1933), "Strömungsgesetze in rauhen Rohren", VDI-Forschungsheft 361: pipes
  roughened with sieved sand; in the fully rough regime u+ = 5.75 log10(y/k_s) + 8.5
  (Schlichting & Gersten, *Boundary-Layer Theory*, 9th ed. 2017, ch. 17). Experiment; the law is
  the fit to it.
* C. F. Colebrook (1939), "Turbulent flow in pipes, with particular reference to the transition
  region between the smooth and rough pipe laws", *J. Inst. Civil Eng.* 11(4), 133–156: the
  friction factor of commercial pipes, 1/√λ = −2 log10(k_s/(3.7 D) + 2.51/(Re √λ)).

reference.csv holds values computed from these two formulas (exact as formula values).

## Set-up
A plane channel of height H = 1 m between two no-slip walls, periodic along the flow and
driven at the bulk velocity U_b = 1 m/s; ν = 1e-5 m²/s (Re_b = 1e5, Re = 2e5 at the hydraulic
diameter 2H). Both walls rough with the sand-grain height k_s = 0.02 m (k_s/D_h = 0.01).
Uniform mesh of 20 cells across (y+ ≈ 160 in the wall cells, k_s+ ≈ 130), wall functions;
refinement 10/20/40 across. In Studio: a block mesh, a periodic pair with a bulk-velocity
drive, the walls' *Wall roughness* set to *Sand-grain height* 20 mm.

## Results
None recorded yet as a validation run. The quick tier's test asserts, for every model: the wall
shear balances the pressure drop (0.1 %); every wall face is fully rough; the wall cells follow
the solver's rough law exactly and Nikuradse's law from the virtual origin within 2 %; the
virtual origin lies at 0.03–0.1 k_s; λ within 20 % of Colebrook's. Observed (20 cells): λ =
0.0395 (SST), 0.0396 (SA), 0.0403 (k-ω), 0.0369 (realizable k-ε) against Colebrook's 0.0382.

The refinement study, run by hand on 26 December 2026 (not a part of the case yet). λ, and its
difference from Colebrook's:

| Model | 10 cells | 20 cells | 40 cells | 80 cells |
|---|---|---|---|---|
| k-ω SST | 0.0391 (+2.4 %) | 0.0395 (+3.3 %) | 0.0402 (+5.3 %) | 0.0414 (+8.4 %) |
| Spalart–Allmaras | 0.0400 (+4.8 %) | 0.0396 (+3.7 %) | 0.0395 (+3.5 %) | 0.0395 (+3.3 %) |
| k-ω | 0.0407 (+6.6 %) | 0.0403 (+5.5 %) | 0.0397 (+3.8 %) | 0.0390 (+2.0 %) |
| realizable k-ε | 0.0378 (−1.0 %) | 0.0369 (−3.4 %) | 0.0362 (−5.4 %) | 0.0360 (−5.9 %) |
| standard k-ε | 0.0386 (+0.9 %) | 0.0383 (+0.3 %) | 0.0385 (+0.8 %) | 0.0394 (+3.0 %) |

These do not say yet which model is right, because Colebrook's is a pipe's friction. A plane channel has
more than a pipe of the same hydraulic diameter: Nikuradse's law taken through the whole channel,
U_b/u_τ = (ln(H/(2 k_s)) − 1)/κ + 8.5, gives λ = 0.0413 with κ = 0.41, 8 % over Colebrook's. The case
stays *not validated* until it is compared with a reference for channels, or run in a pipe. Cells
thinner than the sand grains (40 and 80 across) no longer follow the log law near the wall: the
speed there is 1 to 3 % off on 40 cells and up to 6 % on 80.

## Tolerances
See tolerances.toml (planned, not asserted yet).

## Known limitations
A plane channel is not a pipe; Colebrook's formula is for pipes, and a channel of the same hydraulic
diameter has 5 to 8 % more friction. The wake region of the profile is the RANS
model's.

## How to run
`cargo xtask validate fv-rough-channel` (quick tier), or directly
`cargo test --profile fast -p fluidcraft-fv --test roughness a_fully_rough_channel` (about
5 s).

## Sources (clean-room)
* Nikuradse (1933); Colebrook (1939); Schlichting & Gersten (2017), ch. 17.
* T. Cebeci and P. Bradshaw, *Momentum Transfer in Boundary Layers*, Hemisphere, 1977 (the
  roughness function fit).
* docs/models/wall-roughness.md.
