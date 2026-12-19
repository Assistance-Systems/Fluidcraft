<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Cavitation

Status: **implemented, not validated yet.** The model runs, conserves the liquid and stays
bounded on the smoke tests below; its cavity sizes have not been compared with experiments.
Treat results as qualitative until the validation cases in this page are run.

## What it does

A liquid boils where the flow drops its pressure below the **vapour pressure**, even at room
temperature, and the vapour condenses again where the pressure recovers. FluidCraft carries
the liquid and its vapour as one mixture on the volume-of-fluid (VOF) solver: α is the liquid
fraction (1 in liquid, 0 in vapour), the **vapour fraction** is 1 − α, and a **cavitation
model** turns one into the other at a mass transfer rate ṁ (kg/(m³·s), positive where liquid
evaporates).

Use it for sheet and cloud cavitation on foils, propeller sections, head forms, valves and
venturis, wherever the question is *where and how large* the cavities are and how they change
the pressure and the forces. It does **not** predict collapse pressure peaks, noise or erosion
(see [Limitations](#limitations)).

STAR-CCM+ calls this "Cavitation" under multiphase interaction (Schnerr–Sauer, full
Rayleigh–Plesset); Fluent calls it the "cavitation" mass transfer mechanism (Schnerr–Sauer,
Zwart–Gerber–Belamri). Both use "operating" or "reference" pressure for the absolute pressure
at gauge zero.

## Setting it up

Studio: **Physics → (your physics) → Cavitation**, tick *Cavitation*. The physics becomes the
liquid and *Water vapour* (a built-in material: saturated at 20 °C, ρ = 0.0173 kg/m³,
μ = 9.73·10⁻⁶ Pa·s, Çengel & Cimbala Table A-3), switches to a transient run, and needs an
outlet at a given pressure. Untick it and the physics is the liquid alone again.

Command layer and MCP (`cavitation.set`; `null` switches it off):

```json
{"physics": "Fluid",
 "cavitation": {"model": {"type": "schnerr_sauer", "bubble_density": 1e13, "nucleus_radius": 1e-6},
                "reference_pressure": 101325}}
```

Automatic values are changed and handed back with `value.set` / `value.reset` on the node
`physics/<name>/cavitation` (fields `vapour_pressure`, `reference_speed`, `reference_length`;
units are accepted: `"2.3 kPa"`). A liquid's own vapour pressure is a material property
(`material.set`, field `vapour_pressure`, Studio: the material's *Vapour pressure*).

| Setting | Meaning | Default |
|---|---|---|
| Cavitation model | `schnerr_sauer`, `zwart`, `kunz`, `merkle` | Schnerr–Sauer |
| Vapour pressure | absolute pressure the liquid boils at, Pa | **auto**: the liquid material's |
| Reference pressure | absolute pressure at gauge pressure 0, at the height of the origin (z = 0), Pa | 101 325 Pa |
| Reference speed | speed of σ and of the empirical models' time scale, m/s | **auto**: the fastest inlet |
| Reference length | length of the empirical models' time scale L/U, m | **auto**: the largest size of the parts' surfaces (the whole mesh without parts) |

Built-in vapour pressures: water 2339.2 Pa at 20 °C (IAPWS saturation line, Wagner & Pruß
1993); sea water 1674.4 Pa at 15 °C and 35 g/kg (Nayar et al. 2016, eq. 5, which lowers pure
water's 1705.8 Pa by the salinity). The case crate has both as functions of temperature
(`fluidcraft_case::cavitation::{water_vapour_pressure, sea_water_vapour_pressure}`) for
materials at other temperatures.

### Absolute pressure and gravity

Boundary pressures stay gauge pressures. The solver works with the absolute pressure

    p_abs = p_ref + p_rgh + ρ g·x

so the reference pressure holds at gauge zero at the origin's height. Without gravity every
depth sees the same reference pressure; with gravity the absolute pressure grows by ρ g per
metre below z = 0. Gravity is **not** switched on by cavitation (unlike a free surface): a
small fast foil in a tunnel does not need it, a large slow body near the surface does (the
advisor says which, rule `bp.cavitation.hydrostatics`). For a body at depth h under the sea
surface, set the reference pressure to the atmosphere plus ρ g h; for a cavitation tunnel, to
the tunnel's pressure at the body.

### Cavitation number

    σ = (p_ref − p_v) / (½ ρ_l U²)

with the reference pressure, vapour pressure, liquid density and reference speed. The liquid
boils where the pressure coefficient falls below −σ. Studio shows σ under the cavitation
settings, and the run's summary names it with the solver ("Finite volume, cavitation (VOF
with Schnerr–Sauer mass transfer, σ = …)").

Regimes, as rough guides: σ well above a body's −C_p,min: no cavity (−C_p,min ≈ 0.75 on a
hemispherical head form, Rouse & McNown 1948); σ around it: inception, small attached
cavities; σ below it: sheet cavities that grow and shed clouds (Strouhal number f L/U of
0.25–0.4 on the cavity length, Franc 2001); σ below about 0.1: supercavitation, the cavity can
be longer than the body.

## What a run gives

* Fields: **Vapour fraction** (1 − α), **Mass transfer rate** (kg/(m³·s)), **Absolute
  pressure** (Pa), besides velocity and the gauge pressure. Scenes, reports and exports
  offer them before the first run, as soon as the physics has cavitation.
* Monitor: **vapour volume** (m³), the cavity volume, every step (a residual-panel line and
  the "Vapour fraction" volume integral report, in m³).
* The checkpoint carries the model's rates and its transferred and clipped volumes, so a
  restarted run continues where it stopped.

## Equations

With constant phase densities ρ_l and ρ_v, the liquid and vapour volume equations are

    ∂α/∂t + ∇·(α u) = −ṁ/ρ_l,        ∂(1−α)/∂t + ∇·((1−α) u) = ṁ/ρ_v,

and their sum is the mixture's continuity equation with a volume source,

    ∇·u = ṁ (1/ρ_v − 1/ρ_l):

a kilogram of water that boils at 20 °C takes about 58 000 times its room. Momentum is the
usual mixture equation with ρ = α ρ_l + (1−α) ρ_v and μ likewise.

Mass transfer models (Δp = p_v − p, α_l = α, α_v = 1 − α, ṁ > 0 evaporates):

* **Schnerr–Sauer (2001)** — the vapour is n₀ bubbles per m³ of liquid that grow and collapse
  at the Rayleigh speed:
  ṁ = (ρ_v ρ_l / ρ) α_v α_l (3/R_B) √(2/3 |Δp|/ρ_l) sign(Δp), R_B = (3 α_v / (4π n₀ α_l))^⅓.
  Defaults n₀ = 10¹³ m⁻³ and a nucleus radius R₀ = 1 µm: where liquid has no vapour yet the
  nuclei count as vapour (α_v ≥ n₀ (4/3)π R₀³ / (1 + n₀ (4/3)π R₀³)), so pure liquid can start
  to boil (FluidCraft's reading of the model's initial nuclei content).
* **Zwart–Gerber–Belamri (2004)** — evaporation F_vap 3 r_nuc α_l ρ_v / R_B √(2/3 Δp/ρ_l) where
  Δp > 0, condensation F_cond 3 α_v ρ_v / R_B √(2/3 |Δp|/ρ_l) where Δp < 0. Defaults
  r_nuc = 5·10⁻⁴, R_B = 1 µm, F_vap = 50, F_cond = 0.01.
* **Kunz et al. (2000)** — evaporation C_dest ρ_v α_l Δp / (½ ρ_l U² t∞) where Δp > 0,
  condensation C_prod ρ_v α_l² α_v / t∞ where Δp < 0, t∞ = L/U.
* **Merkle et al. (1998)** — evaporation as Kunz, condensation C_prod ρ_v α_v |Δp| / (½ ρ_l U² t∞).

The Kunz and Merkle constants default to C_dest = 9·10⁵ and C_prod = 3·10⁴. The literature
quotes these constants with different density factors and normalisations, so **they must be
calibrated** against a measured case before cavity sizes are trusted (advisor rule
`bp.cavitation.empirical_constants`); Schnerr–Sauer's one constant is physical.

## Numerics

Each time step of the VOF solver ([`fv/src/vof/cavitation.rs`](../../fv/src/vof/cavitation.rs)):

1. **α step.** α is moved with the face fluxes of the last pressure solve in the form
   u·∇α (`alpha::advance_divergent`: the free-surface scheme, sub-cycled, with the term
   α ∇·u added back), which stays bounded however much the mixture expands. The compensation
   α ∇·u is then taken out again together with the evaporated liquid, −ṁΔt/ρ_l, with the ṁ of
   that same pressure solve. Together this is the conservative update of the α equation, so the
   liquid is conserved exactly. Where the flow moved the interface through a cell in the same
   step, α is clipped to [0, 1] and the liquid volume this adds or removes is booked
   (`Cavitation::clipped`; the volume monitor's error equals it).
2. **Pressure equation.** The volume source k V ṁ, k = 1/ρ_v − 1/ρ_l, goes in with ṁ
   linearised in the pressure, ṁ ≈ s₀ + a (p_v − p) with a ≥ 0: the secant through
   ṁ(p_v) = 0, for every model. The implicit part k V a sits on the diagonal (the
   implicit/explicit split that keeps the pressure bounded): where the model is fast, the
   pressure in the cavity settles at the vapour pressure instead of swinging about it. Every
   PISO corrector re-linearises about the last pressure; the last corrector's rates are the
   ones the fluxes carry and the next α step uses.
3. **Rate limit.** ṁ is replaced by ṁ / (1 + Δt |ṁ| w / α_d), the rate of a backward-Euler
   step of the transfer alone, with w = α/ρ_v + (1 − α)/ρ_l the change of α per kilogram and
   α_d the share that gives (the liquid where it evaporates, the vapour where it condenses). A
   cell can then neither evaporate more liquid in a step than it holds nor condense more vapour.
4. **Momentum.** The mixture's continuity error is corrected with the density change the
   transfer makes (limited to half of ρV/Δt), and pressure outlets let liquid, not vapour, flow
   back in.

Cavitating runs use the first-order Euler time scheme (the free-surface default otherwise) and
are always transient.

### Time step (a documented choice)

The time step comes from the solver's Courant limit of the flow, as for any VOF run. That
resolves the cavity's growth, its re-entrant jet and its shedding (about 100 steps per
shedding cycle on any mesh fine enough for the cavity). It does **not** resolve bubble
collapse — Rayleigh's collapse time 0.915 R₀ √(ρ_l/Δp) is about 0.1 ms for a 1 mm bubble under
1 bar — nor sound in the liquid (Δt ≈ Δx/c, under a microsecond on millimetre cells): both
phases are incompressible here, so pressure waves travel infinitely fast and collapse peaks
are absent. Resolving them would need a compressible liquid (Tait equation of state) and an
acoustic time step, which is outside this model.

## Checks

Set-up checks (`case.check`, Studio's tree):

| Rule | Severity | When |
|---|---|---|
| `cavitation.invalid` | error | a constant ≤ 0, nucleation fraction ≥ 1, pressures not positive |
| `cavitation.one_fluid` | error | the physics has one fluid (fix: liquid + Water vapour) |
| `cavitation.gas_not_vapour` | warning | the gas is heavier than a vapour (e.g. air; fix: Water vapour) |
| `cavitation.vapour_pressure_unknown` | error | the liquid has no vapour pressure (fix: water's 2339.2 Pa) |
| `cavitation.reference_below_vapour` | error | reference pressure ≤ vapour pressure (fix: 101 325 Pa) |
| `cavitation.no_speed` | error | Kunz/Merkle without an inlet speed (fix: Schnerr–Sauer) |
| `cavitation.waves`, `cavitation.energy` | error | waves or heat together with cavitation (not supported) |
| `cavitation.calm_water` | error | calm-water start (fix: start full of liquid) |
| `cavitation.no_outlet` | error | a region with this physics has no pressure outlet |
| `cavitation.open_sea` | error | calm-sea or wave boundaries (fix: outlet) |
| `vof.cavitation.no_outlet`, `vof.cavitation.outlet_boils` | error / warning | the solver's own pre-run check: no outlet in the mesh, an outlet whose pressure is below the vapour pressure |

Advisor rules (best practice; never block a run):

| Rule | Says | Source |
|---|---|---|
| `bp.cavitation.regime` | σ far above any suction peak (> 5): little or no cavity; σ < 0.1: supercavitation | Brennen 1995; Rouse & McNown 1948; Franc & Michel 2004 |
| `bp.cavitation.reference_pressure` | reference pressure still the standard atmosphere: set the absolute pressure at the body | Franc & Michel 2004; Carlton 2019 |
| `bp.cavitation.hydrostatics` | gravity off but 2 g h / U² over the body is > 10 % of σ (warning > 25 %); fix switches gravity on | Carlton 2019; Brennen 1995 |
| `bp.cavitation.mesh` | automated mesh without a refinement zone where the cavity forms | Franc 2001; Callenaere et al. 2001 |
| `bp.cavitation.empirical_constants` | Kunz/Merkle: calibrate, or use Schnerr–Sauer (fix) | Merkle et al. 1998; Kunz et al. 2000; Schnerr & Sauer 2001 |
| `bp.cavitation.time_scales` | what the time step resolves and what it does not | Franc 2001; Rayleigh 1917; ITTC 7.5-03-02-03; Brennen 1995 |

Mesh advice: cavities start at the suction peak (behind a foil's leading edge, at a head
form's shoulder) and sheet cavities are far thinner than long. Refine from the suction peak to
about a body length behind it (shed clouds travel there), with cells a fraction of the cavity
thickness; a grid study of the cavity length is the way to know.

## Validation

Cases (all `not-validated`; the quick tier runs the smoke tests below):

* [`vof-cavitation-head-form`](../../validation/vof-cavitation-head-form/README.md) —
  hemispherical head form, Rouse & McNown (1948): C_p along the body against s/D at σ ≈ 0.2–0.5,
  cavity length.
* [`vof-cavitation-naca66`](../../validation/vof-cavitation-naca66/README.md) — NACA 66(MOD)
  hydrofoil, Shen & Dimotakis (1989): C_p on the suction side with a sheet cavity.
* [`vof-cavitation-twist11`](../../validation/vof-cavitation-twist11/README.md) — Delft Twist-11
  hydrofoil, Foeth (2008) and the SMP'11 workshop: cavity extent, shedding frequency, lift.

Smoke tests (`cargo test -p fluidcraft-fv --test vof_cavitation`, about 3 s):

* `a_venturi_cavitates_at_the_throat_and_stays_bounded` — a 2D venturi at 20 kPa outlet
  pressure with each model: vapour at the throat only, 0 ≤ α ≤ 1, bounded speed and pressure,
  the liquid conserved to the booked clipping.
* `a_venturi_at_high_pressure_does_not_cavitate` — the same at 200 kPa: no vapour, exact
  volume.
* `a_cavitating_case_builds_from_the_setup_and_reports_its_cavity` — the case contract end to
  end: `cavitation.set` on a water tunnel, automatic vapour pressure and speed, σ in the run's
  name, fields, the vapour-volume monitor against the volume integral report.

Unit tests (`cargo test -p fluidcraft-fv --lib vof::cavitation`): each model evaporates only
below the vapour pressure and condenses only above it with the formula's magnitude, the
liquid lost equals the vapour made and the volume source matches, the rate limit, the α step
conserves the liquid; vapour pressures of water and sea water.

## Limitations

* Incompressible liquid and vapour: no collapse pressure peaks, shock waves, noise or erosion
  loads.
* Isothermal: the vapour pressure is the material's at its temperature; no thermal delay
  (fine for cold water, not for hot water or cryogenic liquids). Heat cannot be switched on
  together with cavitation.
* No non-condensable gas, no free surface and cavitation in the same physics (the gas is the
  vapour), no waves.
* The α transport uses the free-surface scheme, which sharpens the vapour fraction: a smeared
  bubbly mixture region is sharpened towards a cavity interface.
* No turbulence correction in the cavity (e.g. a reduced eddy viscosity in the mixture, which
  RANS cloud-cavitation studies often add): k-ω SST on the mixture can damp the re-entrant
  jet and shedding. The free-surface solver runs laminar flow or k-ω SST only (the wind tunnel
  template is LES, so a cavitation case needs one of the two: the test takes k-ω SST).
* The empirical constants are not calibrated.

## Sources (clean room: papers, textbooks and data only)

* G. H. Schnerr, J. Sauer, *Physical and numerical modeling of unsteady cavitation dynamics*,
  4th Int. Conf. on Multiphase Flow (ICMF 2001), New Orleans, 2001.
* P. J. Zwart, A. G. Gerber, T. Belamri, *A two-phase flow model for predicting cavitation
  dynamics*, 5th Int. Conf. on Multiphase Flow (ICMF 2004), Yokohama, 2004.
* C. L. Merkle, J. Feng, P. E. O. Buelow, *Computational modeling of the dynamics of sheet
  cavitation*, 3rd Int. Symp. on Cavitation (CAV 1998), Grenoble, 1998.
* R. F. Kunz, D. A. Boger, D. R. Stinebring, T. S. Chyczewski, J. W. Lindau, H. J. Gibeling,
  S. Venkateswaran, T. R. Govindan, *A preconditioned Navier–Stokes method for two-phase flows
  with application to cavitation prediction*, Computers & Fluids 29 (2000) 849–875.
* C. E. Brennen, *Cavitation and Bubble Dynamics*, Oxford University Press, 1995.
* J.-P. Franc, J.-M. Michel, *Fundamentals of Cavitation*, Kluwer, 2004.
* J.-P. Franc, *Partial cavity instabilities and re-entrant jet*, CAV2001 (4th Int. Symp. on
  Cavitation), Pasadena, 2001, lecture 002.
* M. Callenaere, J.-P. Franc, J.-M. Michel, M. Riondet, *The cavitation instability induced by
  the development of a re-entrant jet*, J. Fluid Mech. 444 (2001) 223–256.
* Lord Rayleigh, *On the pressure developed in a liquid during the collapse of a spherical
  cavity*, Phil. Mag. 34 (1917) 94–98.
* H. Rouse, J. S. McNown, *Cavitation and pressure distribution: head forms at zero angle of
  yaw*, Studies in Engineering Bulletin 32, State University of Iowa, 1948.
* J. Carlton, *Marine Propellers and Propulsion*, 4th ed., Butterworth-Heinemann, 2019.
* W. Wagner, A. Pruß, *International equations for the saturation properties of ordinary water
  substance. Revised according to the International Temperature Scale of 1990*, J. Phys. Chem.
  Ref. Data 22 (1993) 783–787.
* K. G. Nayar, M. H. Sharqawy, L. D. Banchik, J. H. Lienhard V, *Thermophysical properties of
  seawater: A review and new correlations that include pressure dependence*, Desalination 390
  (2016) 1–24.
* Y. A. Çengel, J. M. Cimbala, *Fluid Mechanics: Fundamentals and Applications*, McGraw-Hill
  (Table A-3, saturated water).
* ITTC Recommended Procedures and Guidelines 7.5-03-02-03, *Practical Guidelines for Ship CFD
  Applications* (time steps for periodic flows).
