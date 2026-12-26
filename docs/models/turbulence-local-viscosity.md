<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Local molecular viscosity in the turbulence models

The momentum and energy equations take a viscosity that varies from cell to cell: a law of the
temperature (see [Material properties](material-properties.md)), a non-Newtonian law (see
[Non-Newtonian fluids](non-newtonian.md)) or a gas whose density follows the temperature or
composition (μ/ρ varies). The turbulence models take the same viscosity. Each cell's molecular
kinematic viscosity ν = μ/ρ, and each wall face's, goes into the models' own equations and into
the wall treatment, where they used to take the one viscosity of the reference state. There is
nothing to switch on: it happens whenever something varies the viscosity. A run in which nothing
does is bit for bit what it was (`fv/tests/local_viscosity_unchanged.rs`).

This is what other programs do by default: STAR-CCM+ and Fluent evaluate the models' molecular
viscosity from the material's property method in each cell.

## Where ν enters

| Model | What takes the cell's ν |
|---|---|
| k-ω SST, SAS, k-ω (Wilcox), EARSM, SSG/LRR-ω | the diffusion ν + σ ν_t; F1 and F2 arguments 500ν/(y²ω); the wall value of ω, 6ν/(β d²) |
| γ and γ-Re_θ transition | Re_V = y² S/ν, R_T = k/(νω), the Re_θt time scale 500ν/U², the separation term 3 C_sep ν − ν_t, F_onset |
| Spalart–Allmaras | χ = ν̃/ν in f_v1, f_v2, f_w; the diffusion (ν + ν̃)/σ, with ν on a face from the cells; the face value of ν_t |
| Standard, RNG, realizable k-ε | the diffusion; Re_y = √k y/ν and the two-layer lengths; the realizable ε sink C₂ ε/(k + √(νε)) |
| Elliptic-blending k-ε | the time scale T = max(k/ε, C_T √(ν/ε)) and length scale L, the diffusion ν/2 + ν_t/σ, the wall value ε = ν k/y², the near-wall sink |
| LES (WALE, Smagorinsky, dynamic) | van Driest damping y⁺ = y u_τ/ν from the nearest wall face's ν |
| DES, DDES, IDDES (SST and SA bases) | f_d with ν + ν_t, the shielding r_d, the SA ψ(χ) |
| Wall treatment | friction velocity u_τ, y⁺ and the wall flux's viscosity, from the wall face's ν; the rough-wall k_s⁺ |
| Heat (and gases) through a wall | the thermal law of the wall, from the fluid between the wall and the cell: see below |
| Curvature correction, QCR | no ν in their formulas; they follow the model they act on |

The wall face's value is μ(T_wall)/ρ for a property law at a heated wall, the wall shear rate's
viscosity for a non-Newtonian fluid. The momentum flux through a wall takes the wall treatment's
value (ν where the sublayer is resolved, more with a wall function) on top of the wall face's
ν, as before.

## Heat through a wall

Where a wall treatment is in charge, the heat goes from the wall to the first cell by Kader's (1981) thermal
law of the wall, q = ρ_w c_p u_τ (T_w − T_P)/T⁺(y⁺, Pr), and never by less than the fluid's own conduction. The density,
the friction velocity and the conduction are those of the fluid at the wall. The y⁺ and the Prandtl number inside T⁺ are
those of the fluid at the mean of its state at the wall and in the cell, as the correlations of heat transfer
take a fluid at its film temperature: water at 80 °C has a third of the Prandtl number of water at
20 °C, and most of the difference in temperature lies in between, across the thin layer next to the wall. A viscosity
that follows the shear keeps the value at the wall. The same law carries a gas of a mixture to a wall that takes it up or
gives it off.

Every way of heating a wall (a temperature, a heat flux, convection to the surroundings, a solid beside it) and
every report of the heat take the law from the same place, so what a wall reports is what the fluid gets. The
reported **Wall shear stress**, **Wall y+** and the friction force take the density and the viscosity of the
gas at the wall in the same way. Until 2026-12-24 they did not; what that changed is in
[VALIDATION.md](../../VALIDATION.md#heat-heated-plane-channel-gnielinski-dittusboelter).

## Where ν comes from

First match: a non-Newtonian law (the law's viscosity of the cell), a variable density (μ/ρ of
the cell, with μ from the viscosity law of the gas or the property laws), temperature-dependent
properties (μ(T)/ρ_ref). Otherwise one value. In a free-surface run with laws on the materials
the turbulence takes the liquid's μ_l(T)/ρ_l (see
[Free-surface heat and evaporation](free-surface-heat-and-evaporation.md)).

The **Turbulent viscosity ratio** field is ν_t over the cell's own ν, and **Wall y+** takes the
wall face's ν.

## The turbulence of an inlet

The inlet turbulence (intensity and ν_t/ν, or the length scale) is sized by the inlet's own
viscosity, not the reference one:

* a viscosity law of the temperature: μ(T_in)/ρ at the temperature of the inlet's thermal
  condition, when it gives one;
* a non-Newtonian fluid: the Metzner & Reed (1955) viscosity of the inlet's speed and
  equivalent diameter (the law at the nominal wall shear rate 8V/D);
* otherwise the reference viscosity.

For Spalart–Allmaras the inlet's ν̃ follows from the inlet's own ν_t/ν.

## Checking it

* A turbulent channel of water between walls at 80 °C, inlet at 20 °C, with k-ω SST and a wall
  law (`fv/tests/local_viscosity.rs`): the wall friction is 0.75 of the isothermal run's, as heating
  a liquid lowers it. Over Dean's constant-property friction at the same bulk Reynolds number it is 0.756
  (μ_b/μ_w 2.50, Re_b 22 500), against 0.690 of the nearest case (μ ratio 2.65, Re_b 14 000) of the open
  DNS of water with a temperature-dependent viscosity (Modesti & Ceci, arXiv:2611.14276, Table 1): +9.5 %;
  a run that gives the turbulence the reference viscosity has 0.798 (+15.6 %). The run is a developing
  channel of a RANS model at a higher Reynolds number than the DNS case, the DNS table was read by an automated
  text extraction, and Petukhov's (1970) correction f/f_iso = (7 − μ_b/μ_w)/6, recalled, could not be
  confirmed from an open source (searched 2026-12-17): partial.
* The heat that water and an oil take up from a hotter or a colder wall of a channel, in cells of y⁺ from 16 to 100
  (`fv/tests/hot_walls.rs`): −12 to +9 % from Gnielinski's (1976) correlation.
* A shear-thinning power-law fluid (n = 0.6, Re_MR = 2·10⁴) in a turbulent channel: Fanning
  friction 5.9·10⁻³ with the cells' viscosity, 1.5·10⁻³ with the reference viscosity, against
  4.5·10⁻³ from Dodge & Metzner's (1959) pipe correlation at the channel's hydraulic diameter.
* The inlet's ω for water at 80 °C is 2.83 times that at 20 °C for the same intensity and
  viscosity ratio, as ν is.

Validation cases: `turbulent-pipe-heated-viscosity-correction` (partial: the DNS comparison above) and
`turbulent-pipe-shear-thinning-dodge-metzner` (not validated: no pipe is built, the solver has no
axisymmetric mode; see their READMEs). What is verified is the per-cell viscosity itself, on laminar
channels with exact solutions: `fv-power-law-channel` and `fv-bingham-channel` (on the CPU, and on the
graphics card: see On the GPU), and the water viscosity law of `props-water-viscosity` against the IAPWS check values.

## On the GPU

Built with the `gpu` feature, the finite-volume solver runs a fluid with a shear-rate law on the
graphics card, laminar and with the turbulence models that are on the card (k-ω SST with its three
wall treatments, SST-DES, -DDES and -IDDES, WALE and Smagorinsky). Every outer iteration the card
computes the strain rate from its own velocity gradients, the viscosity of each cell from the law
(all seven laws, with the yield-stress regularisation, the bounds and the relaxation in the
logarithm), the viscosity of each face the way the CPU does (from the gradients interpolated to the
face, and at a no-slip wall from the wall's own shear rate) and the force (∇u)ᵀ·∇ν of the varying
viscosity. The turbulence models then take the viscosity of each cell and of each wall face in the
places the table of where ν enters lists for them (the diffusion and the blending functions of SST, the wall
state and the wall value of ω, the shielding and the hybrid blend of the detached-eddy variants, the
van Driest damping of the large-eddy models), one iteration behind the law, as on the CPU. A case
without a law runs on the card exactly as before, and the CPU path is unchanged, bit for bit.

What stays on the CPU, refused by name by `gpu_blockers` with the words "run the case on the CPU":
a viscosity or other property that follows the temperature (it needs the energy equation, which is not
on the card), and the test switch that holds the turbulence model at the reference viscosity.

How well it agrees: the automated tests (`fv/tests/gpu_non_newtonian.rs`) run both solvers from the same
start on a software Vulkan device with 64-bit numbers, with the linear solves taken to the same tolerance, and
compare the fields after every iteration or step.

| Case | Largest relative difference from the CPU |
|---|---|
| the seven laws, every parameter set, 60 shear rates from 0 to 10⁸ 1/s, with and without relaxation | 3.6e-15 (32-bit numbers: 1.9e-6) |
| power-law channel, n = 0.5 and 1.5 (6 iterations) | u 2e-13, p 9e-13, ν 2e-12, face ν 1.7e-11 |
| Bingham channel (6 iterations) | u 1.6e-12, p 4.3e-11, ν 1e-11 |
| cavity of a power-law fluid, large (∇u)ᵀ·∇ν (8 iterations) | u 3e-13, the force 4e-14, face ν 6e-13 |
| each of the seven laws in the cavity (5 iterations) | u 4e-14, p 8e-13, face ν 9e-12 (32-bit: all under 2e-3) |
| k-ω SST channel, power law n = 0.6, three wall treatments (8 iterations) | u 5e-11, p 1.4e-11, k 1e-11, ω 6e-12, ν_t 5e-12 |
| the same, 300 iterations: mean wall shear | 2.93116e-3 on both, 1.7e-11 apart (the run that gives the model the reference viscosity: −74.6 %) |
| SST-DES, -DDES, -IDDES, Carreau fluid in the 10 × 6 × 4 box (5 steps) | u 2e-14, p 3e-13, k 1e-14, ν_t 1.1e-13 (32-bit: p 5e-5, ν_t 3e-5) |
| WALE and Smagorinsky, Carreau fluid in a periodic channel (4 steps) | u 8e-14, p 5e-12, ν_t 1.1e-12 (32-bit: u 5e-7, p 1.2e-4) |
| 3 iterations on the CPU, 3 on the card, 3 on the CPU, against 9 on the CPU | u 2.6e-12, p 1.2e-12, ν 3e-11, k 5e-13 |

The face viscosity is the least sure of the fields, 2.6e-8 in the SST channel after eight iterations: it is
largest in the nearly uniform core, where the shear rate is a millionth of the wall's, and a shear-thinning law
turns the round-off of the velocity there (1e-11) into a few parts in 10⁸ of the viscosity; 32-bit
numbers leave a few per cent of it in that core after three iterations, and the tests allow that. The tests
also show that they see the viscosity the models take: with the CPU's turbulence model held at the reference
viscosity the SST wall shear is 75 % lower, k of the detached-eddy models 77 to 81 % and the eddy viscosity of
Smagorinsky 44 % away from the card's.

## Limitations

* The Eulerian two-fluid model and the density-based solver keep one viscosity in their
  turbulence; the free-surface solver's turbulence takes the liquid's viscosity in air cells too,
  as it took the water's before.
* The turbulence models take one scalar ν; there is no turbulence model for the turbulence of
  drag-reducing (viscoelastic) fluids.
* A property law of the viscosity in a run without heat stays at the reference temperature.
* A viscosity that follows the temperature runs on the CPU only: the energy equation is not on the card.
  A viscosity that follows the shear rate is on it.
* The viscosity is the one at the start of the turbulence update; within an outer iteration it
  lags the temperature by one iteration.

## Sources

* Kader, B.A. (1981), Temperature and concentration profiles in fully turbulent boundary layers,
  *Int. J. Heat Mass Transfer* 24, 1541–1544; Kays, W.M. & Crawford, M.E., *Convective Heat and Mass
  Transfer* (the film temperature); Gnielinski, V. (1976), New equations for heat and mass transfer in
  turbulent pipe and channel flow, *Int. Chem. Eng.* 16, 359–368.
* Sieder, E.N. & Tate, G.E. (1936), Heat transfer and pressure drop of liquids in tubes,
  *Ind. Eng. Chem.* 28, 1429–1435.
* Petukhov, B.S. (1970), Heat transfer and friction in turbulent pipe flow with variable
  physical properties, *Advances in Heat Transfer* 6, 503–564.
* Dodge, D.W. & Metzner, A.B. (1959), Turbulent flow of non-Newtonian systems, *AIChE J.* 5,
  189–204.
* Metzner, A.B. & Reed, J.C. (1955), Flow of non-Newtonian fluids: correlation of the laminar,
  transition and turbulent-flow regions, *AIChE J.* 1, 434–440.
* Menter, F.R. (1994), Two-equation eddy-viscosity turbulence models for engineering
  applications, *AIAA J.* 32, 1598–1605 (the ν in the F1, F2 arguments);
  Spalart, P.R. & Allmaras, S.R. (1992), AIAA 92-0439 (χ = ν̃/ν); Billard, F. & Laurence, D.
  (2012), A robust k-ε-v²/k elliptic blending turbulence model, *Int. J. Heat Fluid Flow* 33,
  45–58; Langtry, R.B. & Menter, F.R. (2009), *AIAA J.* 47, 2894–2906 (Re_V, R_T).
