<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Broadband noise sources

FluidCraft's finite-volume solver can estimate where a steady RANS flow makes its noise, with
no transient run and no microphones: **Proudman's acoustic power** of the turbulence in every
cell (W/m³) and the **boundary-layer (Curle) surface acoustic power** of every wall (W/m²), each
also as a level in dB re 10⁻¹² W. They answer the first questions of a noise study cheaply:
which part of a jet, a wake, a duct or a fan makes the most noise, and which walls radiate it;
whether a change of the design moves or lowers the sources.

These are estimates that **rank noise regions**: they "quantify the local contribution (per unit
surface area or volume) to the total acoustic power" and "do not predict the sound at receivers"
(ANSYS FLUENT 12.0 Theory Guide, §14.1.3). The sound at a listener, its spectrum and its
direction come from the [far-field noise](acoustics.md) (FW-H) of a transient run.

Fluent calls them the broadband noise source models (Proudman's formula, the boundary layer
noise source model); STAR-CCM+ the broadband noise sources (Proudman acoustic power, Curle
surface acoustic power). The glossary and the tooltips give these names next to FluidCraft's.

## What there is

* **Broadband noise sources of a physics** (`broadband_noise.set`), off until switched on. An
  empty object takes every default:
  * **Proudman acoustic power** (`proudman`, on): the acoustic power per volume of the
    turbulence, from the RANS model's k and ε, with Proudman's constant `alpha_epsilon` (0.1,
    Sarkar & Hussaini 1993) and an optional **compressibility correction**
    (`compressibility_correction`, off) for turbulent Mach numbers towards 0.3.
  * **Boundary-layer power** (`boundary_layer`, on): the acoustic power per area of every
    no-slip wall face, from its wall shear stress and the turbulence of the cell next to it, with
    the **wall pressure ratio** p_rms/τ_w (`wall_pressure_ratio`, 2.5).
  * **Reference acoustic power** (`reference_power`, 10⁻¹² W/m³ and W/m²) of the levels in dB.
  * **Density** ρ₀ (`density`) and **speed of sound** a₀ (`sound_speed`) of the fluid the sound
    travels in: automatic from the physics' fluid until set (a gas: a₀ = √(γ R T) at the
    physics' temperature, 340.3 m/s for air at 15 °C; water 1482.3 m/s, sea water 1506.7 m/s),
    each with where it came from.
* **Fields** for scenes: *Acoustic power* (W/m³) and *Acoustic power level* (dB) in the cells;
  *Surface acoustic power* (W/m²) and *Surface acoustic power level* (dB) on the wall faces and,
  for scenes that colour walls by the cells next to them, in those cells (NaN elsewhere).
* **Run notes** at the end of a run: the power the turbulence radiates in all (W and dB re
  10⁻¹² W), where it is largest per volume and how much, and what each wall radiates, loudest
  first, with its mean and largest surface power.
* **Totals** of any saved state: `broadband_noise.totals` adds up the acoustic power of the
  region and of each wall surface (W and dB), from the current run, an opened state, or a stored
  run and step. Reports that integrate the field also work: the volume integral of *Acoustic
  power* is the region's power in W, the surface average of *Surface acoustic power* a wall's
  mean in W/m², and the surface "average" of *Acoustic power* on a wall the power it radiates in W.
* **A calculator**: `broadband_noise.estimate` works the formulas out for one set of values (k,
  ε or ω, a wall shear stress), without a run.

## Equations

Proudman (1952) derived the acoustic power that isotropic turbulence of velocity scale u and
length scale ℓ radiates per volume, P_A = α ρ₀ (u³/ℓ)(u⁵/a₀⁵). With u³/ℓ ~ ε and u ~ √(2k), and
the constant recalibrated by direct numerical simulation of decaying isotropic turbulence
(Sarkar & Hussaini 1993), as the ANSYS FLUENT 12.0 Theory Guide (§14.2.2) gives it:

```text
P_A = α_ε ρ₀ ε M_t⁵,    M_t = √(2k) / a₀,    α_ε = 0.1                  (W/m³)
L_P = 10 log10(P_A / P_ref),    P_ref = 10⁻¹² W/m³                       (dB)
```

The **compressibility correction** counts the dilatational dissipation of compressible
turbulence, ε_d = α₁ M_t² ε with α₁ = 1 (Sarkar, Erlebacher, Hussaini & Kreiss 1991), in the
dissipation the power scales with: P_A = α_ε ρ₀ ε (1 + α₁ M_t²) M_t⁵. It changes the power by
M_t², 1 % at M_t = 0.1 and 9 % at 0.3. (This reading of "the compressibility correction" is
FluidCraft's; Sarkar & Hussaini's report was not at hand.)

Curle (1955) showed that a rigid wall under turbulence radiates as a layer of dipoles, the
wall's pressure fluctuations. The power per area of a wall whose pressure is correlated over an
area A_c is (ANSYS FLUENT 12.0 Theory Guide §14.2.2)

```text
I = A_c ⟨(∂p/∂t)²⟩ / (12 π ρ₀ a₀³)                                        (W/m²)
```

A steady RANS run has neither the pressure's time derivative nor its correlation area; the guide
says they are "approximated in terms of turbulent quantities like turbulent kinetic energy,
dissipation rate, and wall shear" without the formula. FluidCraft estimates them so: eddies of
size ℓ and velocity u next to the wall give ⟨(∂p/∂t)²⟩ ≈ p_rms² (u/ℓ)² and A_c ≈ ℓ², so ℓ drops
out and A_c ⟨(∂p/∂t)²⟩ ≈ p_rms² u². The wall pressure fluctuation of a turbulent boundary layer is
p_rms ≈ C_τ τ_w with C_τ about 2 to 3 (Willmarth 1975; Bull 1996; 2.5 by default), and u² is the
turbulent kinetic energy next to the wall. Both come from the larger of the wall shear stress and
the wall cell's k: k_w = max(k_P, u_τ²/√C_μ), the k of an equilibrium log layer at least
(C_μ = 0.09, Launder & Spalding 1974), and τ_e = ρ √C_μ k_w, so that a fine mesh whose first cell
lies below the peak of k, and a separated flow whose wall shear vanishes while the wall still
feels the turbulence, both get the boundary layer's level:

```text
I = (C_τ τ_e)² k_w / (12 π ρ₀ a₀³),    k_w = max(k_P, u_τ²/√C_μ),    τ_e = ρ √C_μ k_w
```

In an equilibrium boundary layer τ_e = τ_w and I grows with the sixth power of the flow speed,
as a dipole's power should. The levels are L = 10 log10(I / P_ref) with P_ref = 10⁻¹² W/m²; powers
at or below the reference show as 0 dB.

Totals are integrals: Σ P_A V over the cells, Σ I A over a wall's faces, in W, and their levels
10 log10(W / 10⁻¹² W).

## How it is computed

The estimates are worked out from the flow as it stands whenever the solver refreshes its fields
(at the end of a run, when fields are saved or shown): the RANS model's k and ε (a k-ω model's ε
is 0.09 k ω), the wall shear stress the solver already computes for its wall fields, and the
fluid's density. The flow does not feel them: a run gives the same flow, bit for bit, with them
or without (`fv/tests/broadband_noise.rs`). They need a two-equation model (k-ε or k-ω: SST,
realizable, standard or RNG k-ε, Wilcox k-ω); Spalart–Allmaras has no k.

## In a case

The setup command `broadband_noise.set` is also the API's and the MCP server's. It changes what
it is given and keeps the rest; `null` switches the estimates off:

```json
{"command": "physics.set", "name": "Air", "turbulence": "k_omega_sst", "time": "steady"}
{"command": "broadband_noise.set", "physics": "Air", "broadband_noise": {}}
{"command": "broadband_noise.set", "physics": "Air", "broadband_noise": {"compressibility_correction": true}}
```

After the run, the notes give the totals; for a saved state:

```json
{"command": "broadband_noise.totals"}
{"command": "broadband_noise.totals", "run": 3}
```

and for one set of turbulence values without a run (k = 6 m²/s², ε = 50 m²/s³ in air at
340 m/s and 1.2 kg/m³ give M_t = 0.0102, 6.587·10⁻¹⁰ W/m³ and 28.19 dB):

```json
{"command": "broadband_noise.estimate", "k": 6.0, "epsilon": 50.0, "density": 1.2, "sound_speed": 340.0}
```

In Studio, the physics' "Broadband noise sources" node has the switch, Proudman's acoustic power
with its constant and the compressibility correction, the boundary-layer power with the wall
pressure ratio, the reference power, and the density and speed of sound (automatic until set);
a last row lists the fields the run will have.

## Checks and advice

The case refuses or flags: settings out of range or both estimates off
(`broadband.settings`), the estimates with a free surface (`broadband.free_surface`) or with the
density-based solver (`broadband.density_based`), a turbulence model without k and ε (laminar,
Spalart–Allmaras or LES; `broadband.turbulence`, fix: k-ω SST), a scale-resolving run that holds
only part of k in its model (`broadband.scale_resolving`), and a transient RANS run, which gets
them at each saved moment (`broadband.transient`).

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.broadband.ranking` | always, when they are on: they rank noise regions, they are not sound levels at a listener | ANSYS FLUENT 12.0 Theory Guide (2009), §14.1.3 and §14.2.2; Proudman (1952); Curle (1955) |
| `bp.broadband.converged` | the latest run failed, ran in time, or its residuals fell less than three orders | ANSYS FLUENT 12.0 Theory Guide, §14.1.3; Casey & Wintergerste (2000), ERCOFTAC Best Practice Guidelines |
| `bp.broadband.epsilon_model` | always, naming where the model's ε comes from: compare designs with the same model, wall treatment and mesh | Sarkar & Hussaini (1993); Wilcox (2006); ANSYS FLUENT 12.0 Theory Guide §14.2.2 |
| `bp.broadband.ignored_by_lbm` | the estimates on the lattice Boltzmann method | set-up check |

## Verification and validation

Tests, each a few seconds:

* the formulas (`case/src/broadband.rs`): Proudman's power against a hand calculation
  (k = 6 m²/s², ε = 50 m²/s³: 6.58734·10⁻¹⁰ W/m³, 28.187 dB), with no power without
  turbulence, the compressibility correction's factor 1 + M_t², the levels in dB (60 dB for
  10⁻⁶ W, 3.01 dB for twice the reference, 0 dB at and below it), the boundary-layer power against
  a hand calculation and its sixth-power growth with the velocity; the settings, their checks and
  the automatic density and speed of sound;
* the solver (`fv/tests/broadband_noise.rs`): a uniform turbulence field gives the hand
  calculation in every cell and its volume integral the power times the volume; a turbulent
  channel radiates where it is turbulent and nothing where k = 0, each cell's power is Proudman's
  formula of its own k and ε, and its walls (and only they) radiate a boundary-layer power whose
  report in W and mean in W/m² agree; the run notes name both; the flow is the same, bit for bit,
  with the noise sources as without them; a laminar run has no fields and no crash;
  `fv/tests/noise_solar_unchanged.rs` keeps the fingerprints of runs taken before the noise
  sources went in;
* the commands (`api/src/broadband.rs`): the calculator, partial settings, refusals; the
  glossary words; the advisor rules; the Studio panel's settings through the commands.

Validation cases (folders under `validation/`, status not-validated until their full runs are
done):

* `acoustics-proudman-isotropic`: Proudman's formula on uniform isotropic turbulence, exact;
* `acoustics-broadband-jet`: a cold subsonic round jet of NASA's Small Hot Jet Acoustic Rig
  (Brown & Bridges 2006, NASA/TM-2006-214234): where the acoustic power is along the jet, and the
  total acoustic power against the sound power from the measured far-field directivity (values
  still to digitise);
* `acoustics-curle-plate`: the boundary-layer power of a flat plate: the wall pressure the
  closure assumes against Farabee & Casarella (1991), and the dipole's sixth-power growth with
  the speed (values still to digitise).

## Limitations

* The estimates rank regions and walls; their absolute levels carry the uncertainty of the
  formulas (isotropic turbulence without mean flow for Proudman; the wall pressure ratio and the
  correlation area for the walls) and of the RANS model's k and ε. Compare designs run with the
  same turbulence model, wall treatment and mesh.
* No spectrum and no direction: the power is broadband and in all.
* The boundary-layer closure (the correlation area from the near-wall turbulence) is
  FluidCraft's own estimate; Fluent's guide names the inputs without the formula.
* The far field's density and speed of sound are one value each (the fluid's at its starting
  temperature, or as set): a hot jet's local speed of sound does not enter.
* Not yet: Goldstein's axisymmetric jet source model and Lilley's and the linearized Euler
  equations' source terms (Fluent's other broadband source models); the density-based solver's
  runs.

## Sources

* Proudman, I. (1952). The generation of noise by isotropic turbulence. *Proc. R. Soc. Lond. A*
  214(1116), 119–132.
* Sarkar, S. & Hussaini, M. Y. (1993). Computation of the sound generated by isotropic
  turbulence. ICASE Report 93-74, NASA CR-191543.
* Sarkar, S., Erlebacher, G., Hussaini, M. Y. & Kreiss, H. O. (1991). The analysis and modelling
  of dilatational terms in compressible turbulence. *J. Fluid Mech.* 227, 473–493.
* Curle, N. (1955). The influence of solid boundaries upon aerodynamic sound. *Proc. R. Soc.
  Lond. A* 231(1187), 505–514.
* Willmarth, W. W. (1975). Pressure fluctuations beneath turbulent boundary layers. *Annu. Rev.
  Fluid Mech.* 7, 13–38.
* Bull, M. K. (1996). Wall-pressure fluctuations beneath turbulent boundary layers: some
  reflections on forty years of research. *J. Sound Vib.* 190(3), 299–315.
* Farabee, T. M. & Casarella, M. J. (1991). Spectral features of wall pressure fluctuations
  beneath turbulent boundary layers. *Phys. Fluids A* 3(10), 2410–2420.
* Launder, B. E. & Spalding, D. B. (1974). The numerical computation of turbulent flows.
  *Comput. Methods Appl. Mech. Eng.* 3(2), 269–289.
* Wilcox, D. C. (2006). *Turbulence Modeling for CFD*, 3rd ed. DCW Industries.
* ANSYS, Inc. (2009). *ANSYS FLUENT 12.0 Theory Guide*, §14.1.3 and §14.2.2, Broadband Noise
  Source Models.
* Casey, M. & Wintergerste, T. (eds.) (2000). *ERCOFTAC Special Interest Group on Quality and
  Trust in Industrial CFD: Best Practice Guidelines*. ERCOFTAC.
* Brown, C. & Bridges, J. (2006). *Small Hot Jet Acoustic Rig Validation*. NASA/TM-2006-214234.
