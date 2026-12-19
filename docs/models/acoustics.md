<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Far-field noise (aero- and hydroacoustics)

FluidCraft computes the sound a flow makes far from the body with an *acoustic analogy*:
a transient finite-volume run records the flow on **source surfaces**, and the
Ffowcs Williams–Hawkings equation (or Curle's compact dipole) carries their sound to
**receivers**. The far field can be computed after the run or while it goes on, and is
read as levels, spectra and third-octave bands. For a steady RANS run, two **broadband source
fields** (Proudman and Curle surface acoustic power) show where the noise comes from.

| FluidCraft | STAR-CCM+ | Fluent |
| --- | --- | --- |
| Far-field noise | Ffowcs Williams-Hawkings model (Aeroacoustics) | Acoustics model (Ffowcs-Williams & Hawkings) |
| Source surface: walls / permeable | FW-H impermeable / permeable surface | Source zones / permeable source surface |
| Receiver (point, line, arc, sphere) | Receivers | Receivers |
| Highest frequency of interest | Maximum frequency | Maximum frequency (source data) |
| Recording interval | Update frequency | Write frequency of source data |
| Wind tunnel stream | Convective effects (mean flow) | Far-field velocity |
| Proudman / Curle surface acoustic power | Broadband noise sources | Broadband noise source models |

## Set-up

### In Studio

Right-click **Far-field noise** in the simulation tree (wind tunnel and set-up trees alike):

* *FW-H on the part's walls*, *FW-H on a permeable surface round the part and its wake* or
  *Curle* switch it on with a source and a directivity arc of 36 microphones placed
  10 part lengths from the part (`acoustics.around_part`).
* **Source surfaces** and **Receivers** below it list what is set; right-click to add one
  (walls, permeable cylinder; arc, sphere of 100, one microphone) or delete one.
* The properties of each node edit everything: method, highest frequency of interest, start of
  the recording, spectrum blocks and time left out; a source's shape; a receiver's shape and
  count. Automatic values (speed of sound, density, reference pressure, stream, recording
  interval, panel size) show where they come from and can be overridden.
* **Far field and spectra…** opens the results under the settings: compute the far field of the
  latest run in the background (also while it runs), then per microphone the levels (OASPL,
  dB(A), loudest tone), the narrow-band spectrum or third-octave bands, with or without
  A-weighting, on a linear or logarithmic frequency axis, the pressure through time, and the
  highest frequency the run resolves drawn on the spectrum with the limit that sets it.

Settings are locked while a run goes on; the results panel is not.

### Commands (also MCP tools, `.` → `_`)

| Command | What it does |
| --- | --- |
| `acoustics.set {acoustics}` | Switch on and change the settings it is given, keeping the rest; `{"acoustics": null}` switches it off |
| `acoustics.source {name, source, panel_size?}` | Add, replace or (`source: null`) remove a source surface |
| `acoustics.receiver {name, receiver}` | Add, replace or (`receiver: null`) remove a receiver |
| `acoustics.around_part {source?, receiver?, method?, max_frequency?}` | Sources and receivers sized from the part's bounding box (one undo step) |
| `acoustics.compute {run?, from_s?, to_s?}` | Far field of a run at the case's receivers (receivers may be added after the run) |
| `acoustics.spectrum {run?, microphone?, blocks?, skip_s?, max_lines?}` | Narrow band, third octaves, dB(A), OASPL, Δf, Nyquist and the resolution limits |
| `acoustics.signal {run?, microphone?, max_points?}` | Pressure through time, with its thickness and loading parts |
| `advice.list` | The `bp.acoustics.*` rules below, each with a fix that is a command |

A typical agent session:

```text
geometry_import {path: "/abs/cylinder.stl", unit: "m"}
solver_set {method: {method: fv_rans, time: transient, turbulence: k_omega_sst}}
acoustics_around_part {source: "walls", receiver: "arc", max_frequency: 2000}
advice_list                       # time step, recording, cells, record length, compactness
run_start; run_status {wait_s: 50, until_end: true}   # again while it runs
acoustics_compute {from_s: 0.05}  # leave out the start-up
acoustics_spectrum {microphone: "Arc #10"}
```

### Case file

The settings live in `[setup.acoustics]` of the `*.fluidcraft.toml`. A bare number is a value
you set; an automatic value is a table `{value, source, locked}` that FluidCraft refreshes.

```toml
[setup.acoustics]
method = "fwh"                 # fwh | curle
max_frequency = 2000.0         # Hz, optional
start = 0.05                   # s: start recording here
spectrum = { blocks = 8, skip = 0.0 }
# speed_of_sound, density, reference_pressure, mean_flow, sample_every: automatic unless set

[[setup.acoustics.sources]]
name = "Walls"
shape = { type = "walls", surfaces = ["Cylinder/*"] }   # "<part>/<surface>" or "<part>/*"

[[setup.acoustics.sources]]
name = "Permeable surface"
shape = { type = "cylinder", base = [-0.05, 0, 0], axis = [0.4, 0, 0], radius = 0.06, caps = true }
# or { type = "sphere", center, radius } | { type = "box", min, max }; panel_size = 0.005 (m)

[[setup.acoustics.receivers]]
name = "Arc"
shape = { type = "arc", center = [0, 0, 0], normal = [0, 1, 0], start = [1, 0, 0], radius = 1.0, from_deg = 0.0, to_deg = 350.0, count = 36 }
# or { type = "point", position } | { type = "line", from, to, count } | { type = "sphere", center, radius, count }
```

### Automatic values

| Value | Rule |
| --- | --- |
| Speed of sound | Gas: √(γRT) at the physics' temperature (air at 15 °C: 340.29 m/s); fresh water 1482.3 m/s at 20 °C (Del Grosso & Mader 1972); sea water 1506.7 m/s at 15 °C, 35 g/kg (Mackenzie 1981) |
| Density | The region's fluid (an ideal gas: the free stream's) |
| Reference pressure | 20 µPa in a gas, 1 µPa in a liquid (ISO 1683:2015) |
| Wind tunnel stream | The inlet's (or free stream's) velocity; zero without an inlet |
| Recording interval | 16 samples a period of the highest frequency of interest, n = 1/(16 f Δt); else every step |
| Panel size (permeable) | 32 panels round the circumference (a box: 16 along its shortest side), and at least 8 per wavelength c/f |
| Time step (transient FV, automatic) | Also at most 1/(20 f_max) when the case has sources and a highest frequency |

## What the run records

A transient finite-volume run with sources writes `<run>/acoustics/<NN>-<name>/` per source:
`surface.json` (header), `panels.bin` (area, centre, normal per panel) and
`chunk-NNNNN.bin` files of 64 MB with one fixed-size sample per recorded step (time, then per
panel the pressure and, on a permeable surface, density and velocity; for moving walls also
centre and normal). A sample cut short by a stopped run is skipped, so the record can be read
while the run goes on.

* **Walls**: each mesh face of the named part surfaces is a panel, with the pressure of the
  cell beside it (∂p/∂n ≈ 0 across the boundary layer). Walls of a moving body record their
  faces' positions every sample.
* **Permeable surfaces** are cut into panels (sphere: latitude rings; cylinder: rings and polar
  caps; box: a grid per side; exact areas). Each panel takes its cell's values carried to its
  centre by the cell's Green–Gauss gradient. Panels outside the fluid take the nearest cell's
  values and the run reports how many.
* Pressure is stored as its departure from the first sample's mean and velocity as its
  departure from the stream, in single precision. A record is capped at 16 GB; a permeable
  surface at 200 000 panels; a receiver at 2000 microphones.

## Computing the far field

### Ffowcs Williams–Hawkings, formulation 1A

With the quadrupoles outside the surface neglected (Ffowcs Williams & Hawkings 1969;
Farassat 2007; Brentner & Farassat 2003):

```text
4π p'_T(x,t) = ∫ [ Q̇ / (r (1−M_r)²) ]_ret dS + ∫ [ Q (r Ṁ_r + c (M_r − M²)) / (r² (1−M_r)³) ]_ret dS
4π p'_L(x,t) = 1/c ∫ [ L̇_r / (r (1−M_r)²) ]_ret dS + ∫ [ (L_r − L_M) / (r² (1−M_r)²) ]_ret dS
             + 1/c ∫ [ L_r (r Ṁ_r + c (M_r − M²)) / (r² (1−M_r)³) ]_ret dS
```

On a permeable surface `Q = ρ₀ v_n + ρ (u_n − v_n)` and `L_i = p' n_i + ρ u_i (u_n − v_n)`
(Di Francescantonio 1997; Brentner & Farassat 1998); on a solid wall `Q = ρ₀ v_n` (thickness
noise only when the wall moves) and `L_i = p' n_i` (loading noise). The viscous stress is left
out. Time derivatives are fourth-order central differences in source time following the panel
(lower order at the ends of the record).

**Advanced time** (Casalino 2003): each panel's contribution at each recorded source time is
sent forward to the time it reaches the receiver, interpolated (cubic Lagrange) to one
reception-time grid and summed. No retarded-time equation is solved, so moving and rotating
surfaces cost the same as fixed ones.

**Wind tunnel.** With a stream U past a body at rest, the formulation runs in the frame of the
still fluid (a Galilean change of frame): surfaces move at v − U and the receivers, which keep
their place relative to the body as tunnel microphones do, at −U. The delay solves
`|r₀ − U Δ| = c Δ` (subsonic U). Set the stream to zero for a body and listeners at rest.

### Curle's compact dipole

The walls' total force (pressure × area × normal) radiates from their area-weighted centre:
`4π p' = [ r̂·Ḟ / (c r) + r̂·F / r² ]_ret` in still fluid (Curle 1955), with the stream handled
as for FW-H. Valid while the body is much smaller than the wavelength (k L ≪ 1); permeable
surfaces are left out (a warning says so).

### Spectra and levels

* Power spectral density by Welch's method (Welch 1967): the record, mean removed, in `blocks`
  half-overlapping blocks with a periodic Hann window, radix-2 FFT, one-sided and scaled so
  that `Σ G_k Δf` is the mean square (Bendat & Piersol 2010, §11.5). `Δf = f_s / L`.
* Levels `L = 10 log10(p²/p_ref²)` dB; narrow-band level of `G_k Δf`, spectrum level in dB/Hz;
  OASPL of the whole mean square.
* Third-octave bands of IEC 61260-1:2014 (base 10, `f_m = 1000·10^(n/10)` Hz, edges
  `f_m·10^(∓1/20)`, nominal names from ISO 266); each narrow band is shared between the bands it
  overlaps, so the bands add up to the total.
* A-weighting of IEC 61672-1:2013 (poles 20.598997, 107.65265, 737.86223, 12194.217 Hz,
  0 dB at 1 kHz).

### What is resolved

`acoustics.compute` and the spectrum report each limit and the lowest of them as the highest
resolved frequency:

| Limit | Value |
| --- | --- |
| Record (Nyquist) | 1/(2 Δt_s) with Δt_s the recording interval |
| Record (FW-H derivatives and interpolation, ~1 %) | 1/(8 Δt_s) |
| Time step (20 steps a period) | 1/(20 Δt) |
| Mesh at a permeable surface (20 cells a wavelength) | c₀/(20 Δx) |
| Mesh at walls (patterns carried at the stream's speed) | \|U\|/(20 Δx) |
| Frequency resolution | Δf = f_s / L (block length L) |

## Broadband source fields (steady RANS)

Two derived fields, offered wherever turbulent kinetic energy k and dissipation rate ε exist
(k-ε, k-ω and k-ω SST runs), estimate where the noise comes from; they give no spectrum and no
level at a listener.

| Field | Formula | Unit |
| --- | --- | --- |
| Proudman acoustic power | `P = α_ε ρ₀ ε M_t⁵`, `M_t = √(2k)/c₀`, α_ε = 0.1 (Proudman 1952; the low end of Sarkar & Hussaini's 1993 simulations, a ≈ 1.6–3.5 with M = u′/c₀, i.e. α_ε ≈ 0.1–0.22; Lilley 1994) | dB re 10⁻¹² W/m³ |
| Curle surface acoustic power | `I = ℓ² (ρ₀ε)² / (12π ρ₀ c₀³)`, `ℓ = C_μ^¾ k^{3/2}/ε` (Curle 1955 for a wall patch correlated over ℓ², ∂p/∂t ≈ ρ₀ε) | dB re 10⁻¹² W/m² |

c₀ is taken from the solution's reference density (water above 100 kg/m³, else air); ρ₀ is
the cell's density where the solver has one. Draw the Curle field on the part's surfaces.

## Advisor rules

| Rule | Warns when | Source |
| --- | --- | --- |
| `bp.acoustics.solver` | Far-field noise on the lattice Boltzmann method (nothing is recorded) | FluidCraft set-up check |
| `bp.acoustics.transient` | The run is steady | Ffowcs Williams & Hawkings 1969; Brentner & Farassat 2003 |
| `bp.acoustics.max_frequency` | No highest frequency of interest (info) | FluidCraft set-up check |
| `bp.acoustics.time_step` | Δt > 1/(20 f_max) | Tam & Webb 1993; Colonius & Lele 2004 |
| `bp.acoustics.sampling` | The recording interval gives fewer than 8 samples a period of f_max | Shannon 1949; Casalino 2003 |
| `bp.acoustics.cells_per_wavelength` | Cells at a permeable surface (from the latest run's record) larger than c₀/(20 f_max) | Tam & Webb 1993; Colonius & Lele 2004; Tam 2012 |
| `bp.acoustics.record_length` | The run ends before the record starts; the record gives fewer than 10 spectral lines below f_max; fewer than 4 blocks are averaged (info) | Bendat & Piersol 2010, §8.5; Welch 1967 |
| `bp.acoustics.compactness` | Curle with k L above about 0.6 (L ≥ λ/10) | Curle 1955; Howe 2003 |

The case itself checks names, shapes, duplicates, unknown wall surfaces, receivers inside a
permeable surface, a supersonic stream and non-positive medium values (`acoustics.*` issues).

## Verification and validation

Code verification against exact solutions (`acoustics/tests/exact.rs`, a few seconds; the
error is the largest difference from the exact pressure through time over its largest value):

| Check | Asserted | Measured |
| --- | --- | --- |
| Monopole and point force at rest through a permeable sphere off their centre | < 0.5 % | ≤ 0.09 % |
| Monopole in a Mach 0.3 stream, heard up- and downstream (Galilean frame change) | < 0.5 % | ≤ 0.08 % |
| Monopole and dipole on a rotor arm at Mach 0.3 through a fixed sphere; the monopole through a small sphere turning with it (panels up to Mach 0.45), after Brentner & Farassat's checks of formulation 1A | < 0.5 % | ≤ 0.10 % |
| Breathing walls (moving solid panels): thickness and loading noise together | < 2 % | ≤ 0.46 % |
| Compact sphere (k a = 0.04): FW-H on the walls and Curle against the exact point force | < 1 % | ≤ 0.69 % |

Unit tests cover the spectra (the FFT against the direct transform; a pure tone's level,
spectrum total and band; band sums; A-weighting against the standard's table), the panel
geometry (closed surfaces, exact areas and enclosed volumes), the record format (every kind of
record, a sample cut short), the recorder on a finite-volume mesh, a recorded monopole heard at
its level, the case file, and the commands, advisor fixes and Studio nodes.

Validation cases (`validation/`, status *not-validated*, each with a quick run on the exact
tests until the full runs are set up):

* `acoustics-monopole-dipole` – permeable FW-H against the exact monopole and dipole;
* `acoustics-rotating-sources` – rotating monopole and dipole (Brentner & Farassat 2003);
* `acoustics-cylinder-revell` – circular cylinder at Re ≈ 9×10⁴, M = 0.2 (Revell, Prydz & Hays
  1977);
* `acoustics-tandem-cylinders` – NASA tandem cylinders (Lockard et al., BANC workshops).

## Limitations

* The wall pressure is the wall cell's value (first order in the wall-normal direction).
* Permeable surfaces are at rest in the mesh's frame (walls may move); the quadrupoles
  outside the surface and the viscous stress are left out.
* The transient finite-volume solver is incompressible: the record holds the flow's own
  (hydrodynamic) pressure and, on a permeable surface, ρ' = p'/c₀². FW-H then gives the far
  field correctly for sources compact against the wavelength (walls, or a permeable surface
  close round the body). No sound crosses the mesh, so the mesh limit at a permeable surface
  (c₀/(20 Δx)) holds for a compressible transient solver; the density-based solver is steady
  today, and its density would be recorded when it runs transient.
* A restarted run starts a new record; records of earlier runs are not joined.
* The lattice Boltzmann method records nothing yet.
* The broadband fields take c₀ from the reference density, not from the case's acoustics.

## References

* Ffowcs Williams, J. E. & Hawkings, D. L. (1969). Sound generation by turbulence and surfaces
  in arbitrary motion. *Phil. Trans. R. Soc. Lond. A* 264, 321–342.
* Farassat, F. (2007). Derivation of formulations 1 and 1A of Farassat. NASA/TM-2007-214853.
* Brentner, K. S. & Farassat, F. (2003). Modeling aerodynamically generated sound of
  helicopter rotors. *Prog. Aerosp. Sci.* 39, 83–120.
* Brentner, K. S. & Farassat, F. (1998). Analytical comparison of the acoustic analogy and
  Kirchhoff formulation for moving surfaces. *AIAA J.* 36, 1379–1386.
* Di Francescantonio, P. (1997). A new boundary integral formulation for the prediction of sound
  radiation. *J. Sound Vib.* 202, 491–509.
* Casalino, D. (2003). An advanced time approach for acoustic analogy predictions.
  *J. Sound Vib.* 261, 583–612.
* Curle, N. (1955). The influence of solid boundaries upon aerodynamic sound.
  *Proc. R. Soc. Lond. A* 231, 505–514.
* Proudman, I. (1952). The generation of noise by isotropic turbulence.
  *Proc. R. Soc. Lond. A* 214, 119–132.
* Sarkar, S. & Hussaini, M. Y. (1993). Computation of the sound generated by isotropic
  turbulence. ICASE Report 93-74.
* Lilley, G. M. (1994). The radiated noise from isotropic turbulence (doi:10.1007/BF00311842).
  *Theoret. Comput. Fluid Dyn.* 6, 281–301.
* Welch, P. D. (1967). The use of fast Fourier transform for the estimation of power spectra.
  *IEEE Trans. Audio Electroacoust.* 15, 70–73.
* Bendat, J. S. & Piersol, A. G. (2010). *Random Data: Analysis and Measurement Procedures*,
  4th ed. Wiley.
* Tam, C. K. W. & Webb, J. C. (1993). Dispersion-relation-preserving finite difference schemes
  for computational acoustics. *J. Comput. Phys.* 107, 262–281.
* Colonius, T. & Lele, S. K. (2004). Computational aeroacoustics: progress on nonlinear
  problems of sound generation. *Prog. Aerosp. Sci.* 40, 345–416.
* Tam, C. K. W. (2012). *Computational Aeroacoustics: A Wave Number Approach*. Cambridge
  University Press.
* Howe, M. S. (2003). *Theory of Vortex Sound*. Cambridge University Press.
* Shannon, C. E. (1949). Communication in the presence of noise. *Proc. IRE* 37, 10–21.
* Dowling, A. P. & Ffowcs Williams, J. E. (1983). *Sound and Sources of Sound*. Ellis Horwood.
* Pierce, A. D. (2019). *Acoustics: An Introduction to Its Physical Principles and
  Applications*, 3rd ed. Springer.
* Garrick, I. E. & Watkins, C. E. (1953). A theoretical study of the effect of forward speed on
  the free-space sound-pressure field around propellers. NACA Report 1198.
* Revell, J. D., Prydz, R. A. & Hays, A. P. (1977). Experimental study of airframe noise vs.
  drag relationship for circular cylinders. Lockheed Report 28074, final report for NASA
  contract NAS1-14403.
* Cox, J. S., Rumsey, C. L., Brentner, K. S. & Younis, B. A. Computation of vortex shedding
  and radiated sound for a circular cylinder. NASA Langley (NTRS 20040110243): the Revell case
  at Re = 89 000, M = 0.2, observer 128 D away at 90°.
* Lockard, D. P., Khorrami, M. R., Choudhari, M. M., Hutcheson, F. V., Brooks, T. F. &
  Stead, D. J. (2007). Tandem cylinder noise predictions. AIAA Paper 2007-3450.
* Lockard, D. P. (2011). Summary of the tandem cylinder solutions from the Benchmark problems
  for Airframe Noise Computations-I workshop. NASA Langley (NTRS 20110005482).
* IEC 61260-1:2014 (octave-band and fractional-octave-band filters); IEC 61672-1:2013 (sound
  level meters, frequency weightings); ISO 266:1997 (preferred frequencies); ISO 1683:2015
  (reference values for acoustical levels).
* Del Grosso, V. A. & Mader, C. W. (1972). Speed of sound in pure water. *J. Acoust. Soc. Am.*
  52, 1442–1446.
* Mackenzie, K. V. (1981). Nine-term equation for sound speed in the oceans.
  *J. Acoust. Soc. Am.* 70, 807–812.
