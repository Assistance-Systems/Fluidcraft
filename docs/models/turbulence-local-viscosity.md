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
| Curvature correction, QCR | no ν in their formulas; they follow the model they act on |

The wall face's value is μ(T_wall)/ρ for a property law at a heated wall, the wall shear rate's
viscosity for a non-Newtonian fluid. The momentum flux through a wall takes the wall treatment's
value (ν where the sublayer is resolved, more with a wall function) on top of the wall face's
ν, as before.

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
  a liquid lowers it. Over Dean's constant-property friction at the same bulk Reynolds number it is 0.744
  (μ_b/μ_w 2.59, Re_b 21 800), against 0.690 of the nearest case (μ ratio 2.65, Re_b 14 000) of the open
  DNS of water with a temperature-dependent viscosity (Modesti & Ceci, arXiv:2611.14276, Table 1): +7.9 %;
  a run that gives the turbulence the reference viscosity has 0.792 (+14.7 %). The run is a developing
  channel of a RANS model at a higher Reynolds number than the DNS case, the DNS table was read by an automated
  text extraction, and Petukhov's (1970) correction f/f_iso = (7 − μ_b/μ_w)/6, recalled, could not be
  confirmed from an open source (searched 2026-12-17): partial.
* A shear-thinning power-law fluid (n = 0.6, Re_MR = 2·10⁴) in a turbulent channel: Fanning
  friction 5.9·10⁻³ with the cells' viscosity, 1.5·10⁻³ with the reference viscosity, against
  4.5·10⁻³ from Dodge & Metzner's (1959) pipe correlation at the channel's hydraulic diameter.
* The inlet's ω for water at 80 °C is 2.83 times that at 20 °C for the same intensity and
  viscosity ratio, as ν is.

Validation cases: `turbulent-pipe-heated-viscosity-correction` (partial: the DNS comparison above) and
`turbulent-pipe-shear-thinning-dodge-metzner` (not validated: no pipe is built, the solver has no
axisymmetric mode; see their READMEs). What is verified is the per-cell viscosity itself, on laminar
channels with exact solutions: `fv-power-law-channel` and `fv-bingham-channel`, and the water
viscosity law of `props-water-viscosity` against the IAPWS check values.

## Limitations

* The Eulerian two-fluid model and the density-based solver keep one viscosity in their
  turbulence; the free-surface solver's turbulence takes the liquid's viscosity in air cells too,
  as it took the water's before.
* The turbulence models take one scalar ν; there is no turbulence model for the turbulence of
  drag-reducing (viscoelastic) fluids.
* A property law of the viscosity in a run without heat stays at the reference temperature.
* The viscosity is the one at the start of the turbulence update; within an outer iteration it
  lags the temperature by one iteration.

## Sources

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
