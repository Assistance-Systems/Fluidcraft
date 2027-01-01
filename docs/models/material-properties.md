<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Material properties that follow the temperature

A fluid's viscosity, thermal conductivity, specific heat and density change with its
temperature. Water's viscosity falls by about two thirds from 20 to 80 °C; air's viscosity and
conductivity rise by about a quarter from 15 to 115 °C. FluidCraft's materials keep one value of
each property unless you give the property a **method**: a law of the temperature. The
pressure-based finite-volume solver then works out every cell's properties from its temperature
at every outer iteration, steady or transient. A gas mixture can instead take its properties
from its gases at the local temperature and composition: **mixture transport**.

This is what other programs call temperature-dependent material properties. In STAR-CCM+ each
material property has a Property Method (Constant, Polynomial in T, Table(T), Sutherland's Law,
Power Law, …); in Fluent each property of a material has its method in the Create/Edit
Materials dialog (constant, polynomial, piecewise-linear, sutherland, power-law, kinetic-theory,
nasa-9-piecewise-polynomial). Mixture transport is the Multi-Component Gas's transport in
STAR-CCM+, and Fluent's mixing-law and ideal-gas-mixing-law properties with kinetic-theory mass
diffusivities.

What it does not have:

* pressure-dependent properties: liquids and gases are taken at about 1 atm (a gas's density
  follows its pressure through the density model, not through a property law);
* real-gas equations of state: no IAPWS-IF97 steam tables, no NIST REFPROP; water vapour's
  correlations are those of steam at 1 atm;
* the critical enhancement of the conductivity near a critical point;
* thermal diffusion (Soret effect) and full multicomponent diffusion (Stefan–Maxwell): mixture
  transport is mixture-averaged.

## The methods

Each of a material's four properties can have one method (`laws.<property>` of the material).
Without one the property is the material's constant value.

| Method | Formula | For | Source |
|---|---|---|---|
| Constant | the material's value | all | |
| Sutherland's law | v = v₀ (T/T₀)^{3/2} (T₀ + S)/(T + S) | viscosity, conductivity | Sutherland (1893); White (2006), eq. 1-36 (air: S = 110.4 K for μ, 194 K for λ) |
| Power law in T | v = v₀ (T/T₀)ⁿ | all (viscosity and conductivity offered) | White (2006), eq. 1-35, Tables 1-2 and 1-3 (air: n = 0.666 for μ, 0.81 for λ) |
| Kinetic theory | μ = 2.6693·10⁻⁶ √(M T)/(σ² Ω_μ(kT/ε)) | viscosity | Chapman–Enskog: Bird, Stewart & Lightfoot (2002), eq. 1.4-14, Table E.1; Ω_μ of Neufeld, Janzen & Aziz (1972) |
| Kinetic theory (Eucken) | λ = μ (1.32 c_v + 1.77 R/M), c_v = c_p − R/M | conductivity | modified Eucken: Poling, Prausnitz & O'Connell (2001), eq. 10-3.3 |
| Constant Prandtl number | λ = μ c_p / Pr | conductivity | |
| NASA polynomials | c_p/R = a₁ + a₂T + a₃T² + a₄T³ + a₅T⁴ | specific heat | McBride, Gordon & Reno (1993); GRI-Mech 3.0 data (N₂, O₂, H₂O, CO₂, CO, CH₄, C₃H₈, H₂) |
| Reference correlation | the fluid's published correlation | see below | see below |
| Polynomial in T | Σ aᵢ Tⁱ between a lowest and a highest temperature | all | your data |
| Table in T | points (T, v), linear between them | all | your data |

v₀ is the material's own value, which holds at T₀. Eucken's relation and the constant Prandtl
number follow the viscosity and the specific heat at the same temperature, whatever their own
methods are. A polynomial and a table hold their end values beyond their temperatures.

The **reference correlations** are those of the fluid itself:

| Fluid | Density | Viscosity | Conductivity | Specific heat | Range |
|---|---|---|---|---|---|
| Air (1 atm) | (ideal gas: the density model) | Lemmon & Jacobsen (2004) | Lemmon & Jacobsen (2004) | NASA polynomials of N₂ and O₂ with argon | 70–2000 K (c_p 200–3500 K) |
| Water (liquid) | Kell (1975) | IAPWS R12-08 (2008) at Kell's density | IAPWS R15-11 (2011) at Kell's density | Incropera & DeWitt, Table A.6 | 0–150 °C (c_p to 127 °C) |
| Water vapour (1 atm) | (ideal gas) | IAPWS R12-08 (2008) | IAPWS R15-11 (2011) | NASA polynomial of H₂O | 100–900 °C (c_p 300–3500 K) |

Every method of the specific heat has its integral, the sensible enthalpy
h(T) = ∫_{T°}^{T} c_p dT with T° = 298.15 K, worked out exactly for each (a table's
piecewise-linear c_p, a polynomial's antiderivative, the NASA polynomials' own enthalpy). The
energy equation uses it, so the heat a flow carries is ṁ (h(T_out) − h(T_in)), not
ṁ c_p ΔT at one c_p.

### The material library

Eight entries of the material library (`material.library.list`, `material.library.add`) keep
their laws: Air (Lemmon & Jacobsen), Water (IAPWS), Water vapour (IAPWS), and Nitrogen, Oxygen,
Carbon dioxide, Methane and Hydrogen by kinetic theory with Eucken's conductivity and NASA
specific heats. Their constant values are the laws' values at the entry's temperature, and
`temperature_dependent` in the list names the properties that have a law.

## Mixture transport

A gas mixture ([species-and-variable-density.md](species-and-variable-density.md)) normally
has the material's viscosity, conductivity and specific heat, and each gas its constant
diffusivity in the carrier (Fuller's correlation at the run's temperature and pressure). With
mixture transport (`species.transport`) they come from the gases at the local temperature and
composition instead:

```text
μ_k       Chapman–Enskog with Lennard-Jones parameters (a gas without them: μ ∝ T^0.7)
λ_k       modified Eucken from μ_k and c_p,k
c_p,k     NASA polynomials (helium: 5/2 R/M)
μ         = Σ_i X_i μ_i / Σ_j X_j Φ_ij                    Wilke (1950)
λ         = ½ (Σ X_k λ_k + 1 / Σ X_k/λ_k)                Mathur, Tondon & Saxena (1967)
c_p       = Σ Y_k c_p,k
D_jk      Chapman–Enskog binary diffusivities             BSL eq. 17.3-12 (Fuller's correlation
                                                          for a gas without Lennard-Jones data)
D_k       = (1 − Y_k) / Σ_{j≠k} X_j/D_jk                Hirschfelder–Curtiss mixture average
J_k       = −ρ D_k ∇Y_k, the carrier taking −Σ J_k
```

The diffusion has four choices (`diffusion.model`):

* `mixture_averaged`: each gas's own D_k as above. Hydrogen keeps its fast diffusion (Lewis
  number about 0.3 in air).
* `lewis`: D = λ/(ρ c_p Le) for every gas, with one Lewis number (1: heat and gases diffuse
  alike).
* `schmidt`: D = μ/(ρ Sc) for every gas, with one Schmidt number.
* `constant`: each gas's own constant diffusivity, the rest of the transport as above.

With `enthalpy_flux` (on by default) the gases carry their enthalpy as they diffuse:
q = −λ∇T + Σ h_s,k J_k in the energy equation (Poinsot & Veynante 2005, eq. 1.64; Kee, Coltrin &
Glarborg 2003). The Lennard-Jones parameters are those of Bird, Stewart & Lightfoot (2002),
Table E.1, and for H₂O, NH₃ and C₃H₈ those of Svehla (1962) as tabulated by Poling et al.
(2001), Appendix B.

## How it is solved

At the start of every outer iteration, steady or transient, the solver works out each cell's
and each boundary face's properties from the latest temperature (and, with mixture transport,
the latest composition):

* **Momentum:** the viscosity μ(T) on every face, with the extra force (∇u)ᵀ·∇μ that a
  varying viscosity brings, and in the wall shear. The equations stay per unit reference
  density; the reference values are the properties at the energy's reference temperature.
* **Energy:** the conductivity λ(T) on every face and in the wall laws (which take the fluid between a wall and
  the cell beside it, see [Heat through a wall](turbulence-local-viscosity.md#heat-through-a-wall)); the specific heat c_p(T)
  through a correction that makes the temperature equation conserve the enthalpy of the
  specific heat's law; the enthalpy flux of diffusing gases with mixture transport.
* **Density:** a material's law of the density acts through the variable-density model in a
  physics of constant density with heat: ρ(T) in every cell, and the buoyancy (ρ/ρ_ref − 1) g
  exactly, at any density ratio, in place of the Boussinesq term. Not with overset meshes,
  non-Newtonian or melting materials.
* **Gases:** each gas's diffusivity on every face, from the mixture transport.

Without heat the laws stay at their values at the reference temperature. The density-based
solver takes the viscosity's method (its conductivity follows the viscosity at the material's
Prandtl number, as before). The free-surface solver takes the viscosity, conductivity and
specific heat methods of its two fluids with heat (its densities stay constant, see
[Free-surface heat and evaporation](free-surface-heat-and-evaporation.md)).

Runs whose materials have no method and whose mixtures have no transport build none of this:
their results are bit-for-bit what they were (`fv/tests/properties_unchanged.rs`). A material's
older `sutherland` setting stays the density-based solver's; in the pressure-based solver
Sutherland's law acts once it is the viscosity's method.

## Fields

A run with methods or mixture transport adds the fields **Dynamic viscosity** (Pa·s),
**Thermal conductivity** (W/(m·K)), **Specific heat (local)** (J/(kg·K)) and **Prandtl number**
(the last three with heat), and with mixture transport **<gas> diffusivity** (m²/s) for every
gas but the carrier.

## In a case

A material with methods (`material.set`):

```json
{"material": {"name": "Water", "density": 998.2, "viscosity": 1.002e-3,
  "thermal": {"specific_heat": 4182.0, "conductivity": 0.598, "expansion": 2.07e-4},
  "laws": {
    "viscosity": {"method": "reference", "fluid": "water"},
    "conductivity": {"method": "reference", "fluid": "water"},
    "specific_heat": {"method": "table", "points": [[293.15, 4182.0], [353.15, 4197.0]]}
  }}}
```

The other methods: `{"method": "sutherland", "temperature": 288.15, "constant": 110.4}`,
`{"method": "power_law", "temperature": 273.15, "exponent": 0.666}`,
`{"method": "kinetic_theory", "molar_mass": 0.028014, "sigma": 3.667, "epsilon": 99.8}`,
`{"method": "eucken", "molar_mass": 0.028014}`, `{"method": "prandtl", "prandtl": 0.71}`,
`{"method": "nasa", "gas": "n2"}`, `{"method": "polynomial", "coefficients": [a0, a1, a2],
"t_min": 280.0, "t_max": 370.0}`, `{"method": "constant"}`. A method that cannot give its
property (kinetic theory for the density, NASA polynomials for the viscosity, a table whose
temperatures do not rise) is refused with the reason.

Mixture transport (`species.transport`):

```json
{"physics": "Fluid", "transport": {"diffusion": {"model": "mixture_averaged"}, "enthalpy_flux": true}}
```

`{"model": "lewis", "lewis": 1.0}`, `{"model": "schmidt", "schmidt": 0.7}` and
`{"model": "constant"}` are the other choices; `"transport": null` goes back to constant
properties.

In Studio a material's panel shows the Density, Viscosity, Conductivity and Specific heat
methods when a physics with heat uses it (or it has a method), each with its numbers and a
Source row with the publication and the temperatures it holds for. The gas mixture's panel has
the Mixture transport row, with the Lewis or molecular Schmidt number and the enthalpy flux of
diffusion. Every method's name explains itself from the glossary, with STAR-CCM+'s and
Fluent's words where they have one.

## Checks and advice

The case checks (`case.check`) say when a method does not act:

* `properties.free_surface_density`: a free-surface run keeps each fluid's density constant (its
  laws of the viscosity, conductivity and specific heat act with heat); `properties.no_energy`
  also covers a free-surface physics without heat;
* `properties.compressible`: an ideal gas takes only the viscosity's method. Its density follows
  the pressure and the temperature, its specific heat is constant and its conductivity follows
  the viscosity (fix: drop the others);
* `properties.two_fluid_unused`: two fluids mixed in each other (bubbles, drops or grains with a
  flow of their own) keep constant properties (fix: drop the methods);
* `properties.laws_left_out`: a lattice Boltzmann run has one value for each property, warm or
  cold (fix: drop the methods). With an ideal-gas density the density follows the temperature
  there too;
* `properties.mixture_overrides`: mixture transport gives the viscosity, conductivity and
  specific heat from the gases;
* `properties.no_energy`: without heat the properties stay at their reference values (fix:
  switch heat on);
* `properties.non_newtonian`, `properties.phase_change`: a non-Newtonian law gives the
  viscosity, and melting takes constant properties;
* `properties.density_model`: a Boussinesq or variable-density model gives the density;
* `species.transport`, `species.transport_fuller`, `species.transport_no_energy`: bad numbers,
  gases without Lennard-Jones parameters (their viscosity follows T^0.7 and their diffusivities
  Fuller's correlation), and transport without heat;
* `species.transport_left_out`: a lattice Boltzmann run gives each gas one diffusivity and the
  mixture the material's viscosity and conductivity (fix: use the constant diffusivities).

The advisor:

* `bp.properties.constant_over_range`: a viscosity, conductivity or specific heat kept constant
  while the case's temperatures change it (by the fluid's reference correlation or its
  Sutherland's law) by more than 10 % (a note) or 20 % (a warning); the fix gives those
  properties their reference correlation. Sieder & Tate (1936); Petukhov (1970); Kays,
  Crawford & Weigand (2005).
* `bp.properties.law_range`: a method used beyond the temperatures it holds for.
* `bp.species.single_lewis_hydrogen`: one Lewis or Schmidt number for every gas of a mixture
  with hydrogen, whose own are about 0.3 and 0.2 in air; the fix is mixture-averaged
  diffusion. Poinsot & Veynante (2005); Law (2006).
* `bp.reactions.constant_transport`: a laminar flame with constant transport burns too slowly
  (a one-step methane flame at about half its speed); the fix is mixture transport.
* Temperature differences beyond the Boussinesq approximation stay `bp.heat.boussinesq`
  (β ΔT above about 0.1) and `bp.species.boussinesq_limit`; hot compressible flow with a
  constant viscosity stays `bp.physics.constant_viscosity_compressible`.

## Good practice

* Give the properties their methods when the case's temperatures change them by more than
  about 10 %: water's viscosity changes by about 2 % per kelvin at room temperature.
* Use the fluid's reference correlation for air and water; kinetic theory with Eucken's
  conductivity and NASA specific heats for other gases; your polynomial or table for liquids,
  over the temperatures the case reaches.
* For flames use mixture transport with mixture-averaged diffusion; a single Lewis number of 1
  is acceptable for hydrocarbon flames, not with hydrogen.

## Limitations

* The turbulence models take the local molecular viscosity μ(T)/ρ of each cell and wall face
  (see [Local molecular viscosity in the turbulence models](turbulence-local-viscosity.md)). The
  Eulerian two-fluid and the density-based solvers' turbulence still take one viscosity.
* The density's method acts only in a physics of constant density with heat; with the
  Boussinesq or variable-density model the density model gives the density.
* A gas's properties do not follow its pressure.
* The overset, free-surface, lattice Boltzmann and density-based solvers take what is said
  above: overset meshes take constant density, the free surface the viscosity, conductivity and
  specific heat methods of its two fluids with heat (constant densities), the lattice
  Boltzmann method the constant values, the density-based solver the viscosity's method.

## Tests and validation

* `fv/tests/properties.rs` (`cargo test -p fluidcraft-fv --profile fast --test properties`,
  about 10 s):
  * laminar water between a wall at 20 °C and one at 80 °C, fully developed: both walls' shear
    within 1.5 % of the semi-analytic solution with μ(T(y)), τ(y) = τ₀ + G y, u = ∫ τ/μ dy;
    with constant viscosity both walls have the same shear;
  * heating water by walls at 80 °C lowers its wall friction below the friction at its bulk
    viscosity, within 0.1 of (μ_w/μ_b)^0.58 (the property-ratio method for heated liquids in
    laminar flow); heating air raises it;
  * a specific heat that doubles from 300 to 400 K: the heat put in at a wall leaves with the
    flow as its enthalpy, within 1 %;
  * hydrogen in air with mixture-averaged transport diffuses at the Chapman–Enskog 0.80 cm²/s
    (measured 0.78 cm²/s at 298 K, Marrero & Mason 1972).
* `fv/tests/properties_unchanged.rs`: five runs without methods (air and water channels, a gas
  room, a hydrogen room, a methane flame) are bit-for-bit what they were before the model.
* `fv/tests/combustion.rs`: the methane flame burns at 0.153 m/s with mixture transport against
  0.085 m/s without, grid-converged ([combustion.md](combustion.md)).
* Unit tests of the correlations (case crate): Lemmon & Jacobsen's check values for air, the
  IAPWS releases' check values for water and steam, Chapman–Enskog against Bird, Stewart &
  Lightfoot's tabulated values, Wilke's and Mathur–Saxena's mixing, and every method's
  enthalpy against a numerical integral of its specific heat.
* `case/tests/property_correlations.rs` (`cargo test -p fluidcraft-case --profile fast --test
  property_correlations`, under a second): the check values the validation cases below compare
  with, air's viscosity to 2·10⁻⁵ of Table V and water's to 10⁻⁶ μPa·s of Table 4.
* Validation cases (their quick runs are the tests above): `props-air-transport` (Lemmon &
  Jacobsen 2004, Table V; verified), and two skeletons, `props-water-viscosity` (IAPWS R12-08, Table 4) and
  `fv-heated-pipe-variable-properties` (Sieder & Tate 1936; the pipe is still to be set up,
  its quick run is the channel test of `fv/tests/properties.rs`).

## References

* Bird, R. B., Stewart, W. E. & Lightfoot, E. N. (2002). *Transport Phenomena*, 2nd ed. Wiley.
* Huber, M. L. et al. (2009). New international formulation for the viscosity of H₂O. *J. Phys.
  Chem. Ref. Data* 38, 101–125.
* Huber, M. L. et al. (2012). New international formulation for the thermal conductivity of
  H₂O. *J. Phys. Chem. Ref. Data* 41, 033102.
* IAPWS R12-08 (2008). Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary
  Water Substance.
* IAPWS R15-11 (2011). Release on the IAPWS Formulation 2011 for the Thermal Conductivity of
  Ordinary Water Substance.
* Incropera, F. P. & DeWitt, D. P. *Fundamentals of Heat and Mass Transfer*, Table A.6.
* Kays, W. M., Crawford, M. E. & Weigand, B. (2005). *Convective Heat and Mass Transfer*, 4th
  ed. McGraw-Hill.
* Kee, R. J., Coltrin, M. E. & Glarborg, P. (2003). *Chemically Reacting Flow*. Wiley.
* Kell, G. S. (1975). Density, thermal expansivity, and compressibility of liquid water from 0°
  to 150 °C. *J. Chem. Eng. Data* 20, 97–105.
* Law, C. K. (2006). *Combustion Physics*. Cambridge University Press.
* Lemmon, E. W. & Jacobsen, R. T. (2004). Viscosity and thermal conductivity equations for
  nitrogen, oxygen, argon, and air. *Int. J. Thermophys.* 25, 21–69.
* Marrero, T. R. & Mason, E. A. (1972). Gaseous diffusion coefficients. *J. Phys. Chem. Ref.
  Data* 1, 3–118.
* Mathur, S., Tondon, P. K. & Saxena, S. C. (1967). Thermal conductivity of binary, ternary
  and quaternary mixtures of rare gases. *Mol. Phys.* 12, 569–579.
* McBride, B. J., Gordon, S. & Reno, M. A. (1993). Coefficients for calculating thermodynamic
  and transport properties of individual species. NASA TM-4513.
* Neufeld, P. D., Janzen, A. R. & Aziz, R. A. (1972). Empirical equations to calculate 16 of
  the transport collision integrals Ω^(l,s)* for the Lennard-Jones (12–6) potential. *J. Chem.
  Phys.* 57, 1100–1102.
* Petukhov, B. S. (1970). Heat transfer and friction in turbulent pipe flow with variable
  physical properties. *Adv. Heat Transfer* 6, 503–564.
* Poinsot, T. & Veynante, D. (2005). *Theoretical and Numerical Combustion*, 2nd ed. R.T.
  Edwards.
* Poling, B. E., Prausnitz, J. M. & O'Connell, J. P. (2001). *The Properties of Gases and
  Liquids*, 5th ed. McGraw-Hill.
* Sieder, E. N. & Tate, G. E. (1936). Heat transfer and pressure drop of liquids in tubes.
  *Ind. Eng. Chem.* 28, 1429–1435.
* Sutherland, W. (1893). The viscosity of gases and molecular force. *Phil. Mag.* 36, 507–531.
* Svehla, R. A. (1962). Estimated viscosities and thermal conductivities of gases at high
  temperatures. NASA TR R-132.
* White, F. M. (2006). *Viscous Fluid Flow*, 3rd ed. McGraw-Hill.
* Wilke, C. R. (1950). A viscosity equation for gas mixtures. *J. Chem. Phys.* 18, 517–519.
