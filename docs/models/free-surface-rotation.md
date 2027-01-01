<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Rotating zones in free-surface runs

Status: **partial.** A closed tank turning as a solid body takes the exact paraboloid free surface
within a few per cent, with a frozen rotor, with a sliding mesh and where the whole mesh turns;
through a sliding interface every fluid's volume is conserved to round-off and the fraction stays
bounded; a zone at rest is bit for bit the run without it. A tank without baffles, stirred by a
Rushton turbine, is compared with its measured power and vortex, with a frozen rotor and mostly under
a flat lid. A sliding mesh with a free surface has not been compared with an experiment yet.

## What it does

A free-surface (volume-of-fluid) run takes the rotating machinery of
[Rotating frames](rotating-frames.md): walls that turn, rotating zones solved as a **frozen
rotor** (a moving reference frame) and rotating zones solved as a **sliding mesh** (the rotor's
cells turn every time step). The forces, fluxes and reports are written for water and air:

* the frame's Coriolis and centrifugal forces take the mixture's density, so the liquid feels
  them about a thousand times more than the air;
* the centrifugal force is balanced against the pressure like gravity, so fluid turning with
  the frame stays at rest in it, and a tank turning as a whole keeps its paraboloid surface
  h(r) = h₀ + ω² r²/(2g);
* the fraction of liquid moves with the flow relative to the rotor inside a frozen-rotor zone
  and with the absolute flow outside it. Across the zone's surface one flux serves both sides,
  so every fluid's volume is conserved;
* a sliding mesh's liquid crosses the interface, glued again every step, conservatively and
  bounded, with the mesh's own motion taken out of the flux that carries it;
* the run's notes give each zone's share of liquid, and each rotor's torque and shaft power
  split into the liquid's and the gas's part.

Use it for stirred tanks with a free surface (the central vortex of an unbaffled tank, the
surface of a baffled one), a tank turning as a whole, pumps and mixers that run partly full, and
a propeller turning under a free surface. A propeller far below the surface whose blades you
need not resolve can still be a [propeller disk](propeller-disk.md#in-a-free-surface-run).

STAR-CCM+ calls these a "Moving Reference Frame" or "Rigid Body Motion" with the VOF multiphase
model; Fluent "Frame Motion" (MRF) or "Mesh Motion" (sliding mesh) with the VOF model.

| You have | Use |
|---|---|
| a rotor deep below the surface, its flow steady in the rotor's frame | a frozen rotor that only just encloses the rotor, below the surface |
| a surface round about the axis: a closed tank turning as a whole, the central vortex of an unbaffled tank | a frozen rotor (the surface may cross the zone: it is steady in both frames) |
| a rotor near the surface or a surface the blades disturb (waves, a baffled tank, a vortex that wanders) | a sliding mesh, its zone and interface clear of the surface |
| the surface reaching the rotor (air drawn down to the impeller) | a sliding mesh; expect the surface smeared where it crosses the interface |

## Setting it up

As for one fluid ([Rotating frames](rotating-frames.md)): add a rotating zone around the rotor
(Studio: **Regions → (region) → Zones → New zone → Rotating frame**; command `zone.add` with
`"model": {"type": "rotating", "rpm": 120, "mode": "frozen_rotor"}` or `"sliding_mesh"`), turn
the rotor's walls with it (`boundary.motion` with `{"type": "with_zone", "zone": "Rotor"}`), and
for a sliding mesh mesh the rotor apart and join it to the tank by a mesh interface
(`interface.add`). The physics is a free surface (water and air, gravity, transient), usually
starting from calm water.

The zone's panel in a free-surface physics has a row **With the free surface** that says how the
chosen treatment takes the surface, and warns when the still water level runs through the zone.

The time step stays automatic: the free surface's Courant number at its target (0.5) and, with a
sliding mesh, at most 1° of turn per step (0.5° to 2° recommended, ITTC 2014).

## How it works

### Frozen rotor

The zone is solved for the absolute velocity u in the rotor's frame, as for one fluid, with the
mixture's density ρ = α ρ_l + (1 − α) ρ_g:

```text
∂(ρu)/∂t + ∇·(ρ w ⊗ u) + ρ Ω × u = −∇p + ∇·τ + ρ g,   ∇·u = 0,   ∂α/∂t + ∇·(α w) = 0,
```

with w = u − Ω × r the velocity relative to the zone (Luo, Issa and Gosman 1994; Ferziger, Perić
and Street 2020; ANSYS Fluent 12.0 Theory Guide, ch. 2).

* **Fluxes.** The frame's flux (Ω × r)·S is made divergence free in every cell and zero through
  the zone's surface. The fraction, the mass flux of the momentum equation, the turbulence and
  the temperature move with the relative flux F − F_frame; the pressure equation keeps the
  absolute flux. The relative flux is divergence free in every cell, so α stays bounded, and
  what leaves a cell through the zone's surface enters its neighbour, so every fluid's volume
  is conserved.
* **Forces.** −ρ Ω × u = −ρ Ω × w + ρ ∇φ, with φ = ½ Ω² r⊥² (Greenspan 1968). The centrifugal
  part ρ∇φ enters with gravity as one potential g·x + φ, as a face force balanced against the
  pressure's own face difference (Francois et al. 2006); next to the free surface the
  level-surface form takes the paraboloid as the level surface. The Coriolis part is a face
  force too, along the path between the cell centres with each half's density and the
  relative velocity at the half's middle. The two add up to −ρ Ω × u along the path, exactly
  for a velocity that varies linearly, so fluid at rest stays at rest in a frame without
  blades and fluid turning with the frame feels no Coriolis force. The force is explicit,
  updated every pressure corrector, with a shift Ω²Δt on the diagonal that cancels as the
  correctors converge (Patankar 1980). A momentum predictor (`Settings::momentum_predictor`, for
  programs that use the library; no case switches it on) starts from both parts as well.
* **The zone's edge.** On an automatic mesh the edge goes in steps. The frame's flux has to go past
  the corners there, and it goes round slower than the frame. The Coriolis force in those cells goes
  by it (`fluidcraft_fv::mrf::rates`), so water that leaves the zone keeps its swirl.
* **Viscous stress.** While anything turns, the momentum equation takes the whole stress
  ∇·(μ(∇u + ∇uᵀ)): the transposed part, zero where μ is uniform, keeps a rigid rotation free of
  stress across a surface that is not level. Runs where nothing turns keep the solver's form,
  bit for bit.

A frozen rotor holds the free surface steady in the rotor's frame. That is right for a surface
round about the axis, which is steady in both frames; Glover and Fitzpatrick (2007) computed the
central vortex of an unbaffled tank with the volume of fluid and a multiple reference frame. A
surface the blades disturb is frozen to the rotor instead.

### Sliding mesh

The rotor's cells turn rigidly by Ω Δt every time step and the interface is glued again (Rai
1986): each of the new mesh's faces comes from a face of the old one, moved or not, or is a new
piece of the interface.

* **Mesh flux.** The volume each face swept in the turn becomes its mesh flux, so the space
  conservation law holds (Demirdžić and Perić 1988) and the fraction, the momentum and the
  temperature are carried by the flux relative to the moving faces.
* **Flux on the new faces.** Each face flux keeps its part that is not the cell velocities' and
  forms that part again on the moved face; a new piece takes the interpolated velocities'
  flux. The flux that carries the fraction is then made divergence free in every cell, so the
  fraction's step through the interface conserves every cell's volume and stays bounded, and
  what leaves one cell through a piece enters the other in full. The momentum starts from the
  fluxes as they are: water goes straight on until something turns it, and what the turned
  faces miss is what the pressure has to turn it for.

### Reports

The run's notes list, every time they are written:

* `rotating zone Rotor at 60 rpm, frozen rotor (rotating frame): 41.3 % of its volume is
  liquid`;
* `rotating zone Rotor at 60 rpm: torque of the fluid about the axis … N·m (liquid …, gas …),
  shaft power … W (liquid …, gas …), 87 % of its walls wetted`, the same for walls turning on
  their own;
* for a sliding zone, how far it turned, its degrees per time step and the Courant number at its
  interfaces, each interface's pieces, cover and flow across, and whether the free surface
  crosses it.

The field **Relative velocity** (u − Ω × r in a frozen-rotor zone) is written with the others.

## Checks

| Rule | Severity | When |
|---|---|---|
| run error | error | a rotating zone in a free-surface run whose mesh moves with a body (fix the body, or use a propeller disk); periodic pairs, or a mixing plane, in a free-surface region (mesh the whole domain; glue the interface) |
| run warning | warning | at the start, the free surface crosses a frozen-rotor zone that turns |
| run note | warning | during the run: the free surface reached a frozen-rotor zone, or a sliding zone's interfaces; the Courant number at the sliding interfaces rose above 1; a sliding zone turned more than 2° in a step |
| `zone.rotating_moving_mesh` | error | a rotating zone in a free-surface physics whose mesh moves with a body free to move (fix: hold the body fixed; or use a propeller disk) |
| `zone.actuator_line_free_surface` | error | an actuator line in a free-surface physics (still refused; fix: delete it) |
| `bp.physics.frozen_rotor_free_surface` | advice (warning) | the still water level runs through a frozen-rotor zone, or the latest run found the surface reached one (fix, in a transient region with a mesh interface: slide the rotor). Sources: Luo, Issa & Gosman (1994); Glover & Fitzpatrick (2007); ANSYS Fluent Theory Guide |
| `bp.physics.sliding_free_surface` | advice (warning) | the still water level runs through a sliding zone, or the latest run found the surface at its interfaces. Sources: Rai (1986); Ubbink & Issa (1999) |
| `bp.time.sliding_courant` | advice (warning) | the latest run found the Courant number above 1 at a sliding interface (fix, with a time step set by hand: the automatic one). Sources: Courant, Friedrichs & Lewy (1928); Ubbink & Issa (1999); ITTC 7.5-03-03-01 (2014) |
| `bp.time.sliding_step` | advice | as for one fluid, except that a short step set by hand is not questioned with a free surface: its Courant number may need it |

The rules of [Rotating frames](rotating-frames.md#checks) (the zone's shape, the walls that turn
with it, the sliding mesh's interface, revolutions and start) apply as for one fluid.

## Tests

`cargo test -p fluidcraft-fv --profile fast --test vof_rotation --test vof_unchanged --test vof_zones`
(seconds):

* `a_sloshing_tank_without_rotating_zones_is_unchanged_bit_for_bit`: a free-surface run without
  rotating zones hashes as it did before they came in;
* `a_tank_turning_as_a_frozen_rotor_takes_the_paraboloid_surface`: a closed annular tank
  (radii 0.04 m to 0.1 m, 9 rad/s, half full) as one frozen rotor: the height of each ring of
  columns within 2 % of the paraboloid's rise, the liquid turning as a solid body;
* `a_tank_with_a_sliding_inner_ring_takes_the_paraboloid_surface`: its inner ring a sliding
  mesh, the surface crossing the interface: within 2.5 %, the liquid's angular momentum within
  0.6 % of the solid body's;
* `a_full_tank_with_a_sliding_inner_ring_turns_as_one_body`: the same tank full of water, from
  the first step on: the pressure rises from ring to ring by ρ ω² r within 3 %, and the water
  keeps its speed within 0.2 %;
* `a_full_box_that_turns_with_its_whole_mesh_takes_the_water_with_it`: no zone, but a square box
  full of water whose whole mesh turns by 57° in 40 steps: the water stays within 5 mm/s of the
  box, whose corners move at 3.5 m/s;
* `a_tank_that_turns_with_its_whole_mesh_takes_the_paraboloid_surface`: the half-full tank turned
  the same way: within 2.5 % of the paraboloid's rise;
* `every_fluid_crosses_the_sliding_interface_without_loss_and_alpha_stays_bounded`;
* `still_water_stays_still_in_a_frame_that_turns`: with and without the momentum predictor;
* `a_stream_keeps_its_swirl_where_it_leaves_a_zone_whose_edge_goes_in_steps`: on square cells, with
  the frame turning either way, within 1 %;
* `the_curvature_correction_does_not_hang_on_the_frame`: the factor on the production of
  turbulence in water that swirls is the same in a frozen rotor's frame and in one at rest;
* `a_rotating_zone_at_rest_gives_the_run_without_it_bit_for_bit`;
* `a_frozen_rotor_is_built_from_the_case_with_its_walls_and_reports`;
* `rotating_frames_are_taken_and_warned_of_where_the_surface_crosses_them` (`vof_zones`).

The advisor's rules: `cargo test -p fluidcraft-advisor --profile fast --lib rotation`.

## Validation cases

| Case | Reference | Status |
|---|---|---|
| `vof-rotating-tank-paraboloid` | the exact solid-body paraboloid | verified: the worst ring off by 1.2 % of the rise with a frozen rotor, 0.9 % with a sliding mesh and where the whole mesh turns |
| `vof-stirred-tank-vortex` | power of a Rushton turbine in a tank without baffles, and the speed at which the vortex reaches its blades (Scargiali et al. 2013) | partial: the power on the tank 14 % over the measurement with the surface free, 4 to 11 % under a flat lid ([VALIDATION.md](../../VALIDATION.md#rotating-parts-a-tank-without-baffles)) |
| `vof-kcs-self-propulsion-sliding` | KCS self-propulsion at the model point, SIMMAN 2014 / Tokyo 2015 Case 2.3a | skeleton |

## Limitations

* The air has no viscosity worth the name, so air displaced across a frozen-rotor zone keeps
  a swirl the liquid would lose; judge a run by its liquid.
* Of the turbulence models, only k-ω SST has been compared with measurements in a rotating zone
  with a free surface. In a tank without baffles it needs the curvature correction: without it the
  turbine takes 2.4 times the measured power ([the page of the correction](curvature-correction.md)).
* The transposed viscous stress is added only while something turns, so runs without turning
  zones or walls stay bit for bit what they were. With the option "Full viscous stress at the
  interface" on ([the page of the option](free-surface-viscous-stress.md)) its face form takes the
  place of this cell-centred form (it cancels a rigid rotation's Laplacian just the same), so
  nothing is counted twice.
* Walls that turn are now honoured in free-surface runs (before, they stood still): a
  free-surface case with a wall motion changes its result.
* One sliding zone per region, not beside a frozen rotor; no rotating zone on a mesh that moves
  with a body, with periodic pairs or with a mixing plane; a steady rotation rate.
* Where the whole mesh turns, with a body that rolls or whose motion is given, there is no frame whose
  force holds the fluids in their turn: the pressure turns them from step to step, and beside a steep
  surface it does so less exactly. On the quick mesh (4 cells across the tank) the half-full tank's
  surface is then 1 to 3 % of its rise off, by the length of the steps, against 1 % as a frozen
  rotor; on a mesh twice as fine it is 3 % off with steps of 2.6° and 1 % with steps half as long.
  A liquid as thick as that one (2 Pa·s) also needs the option "Full viscous stress at the interface":
  without it its own surface drives it round 2 to 3 % too fast.
* A steep vortex on a coarse grid flattens a little on its own. One without friction, its surface at up to 68°, should
  stand still. On the grid of the stirred tank without baffles (84 cells round) it keeps 59.8 of its 60.2 mm at the shaft for
  0.45 s; with 36 cells round 38.1 of 39.0 mm for 0.3 s.
* Scenes of a free-surface run draw the mesh as glued, turned with the rotor.
* Actuator lines are still refused in free-surface runs.

## Sources

* J. Y. Luo, R. I. Issa and A. D. Gosman, Prediction of impeller-induced flows in mixing
  vessels using multiple frames of reference, IChemE Symposium Series 136, 549–556, 1994.
* J. H. Ferziger, M. Perić and R. L. Street, Computational Methods for Fluid Dynamics, 4th ed.,
  Springer, 2020.
* ANSYS Fluent 12.0 Theory Guide, ANSYS Inc., 2009, chapter 2 (flows with rotating reference
  frames; section 2.3.1, the multiple reference frame model).
* H. P. Greenspan, The Theory of Rotating Fluids, Cambridge University Press, 1968.
* M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian and M. W. Williams, A
  balanced-force algorithm for continuous and sharp interfacial surface tension models within a
  volume tracking framework, Journal of Computational Physics 213(1), 141–173, 2006.
* S. V. Patankar, Numerical Heat Transfer and Fluid Flow, Hemisphere, 1980.
* M. M. Rai, A conservative treatment of zonal boundaries for Euler equation calculations,
  Journal of Computational Physics 62(2), 472–503, 1986.
* I. Demirdžić and M. Perić, Space conservation law in finite volume calculations of fluid flow,
  International Journal for Numerical Methods in Fluids 8(9), 1037–1050, 1988.
* O. Ubbink and R. I. Issa, A method for capturing sharp fluid interfaces on arbitrary meshes,
  Journal of Computational Physics 153(1), 26–50, 1999.
* R. Courant, K. Friedrichs and H. Lewy, Über die partiellen Differenzengleichungen der
  mathematischen Physik, Mathematische Annalen 100, 32–74, 1928.
* ITTC, Recommended Procedures and Guidelines 7.5-03-03-01, Practical Guidelines for Ship
  Self-Propulsion CFD, 2014.
* G. M. C. Glover and J. J. Fitzpatrick, Modelling vortex formation in an unbaffled stirred
  tank reactor, Chemical Engineering Journal 127(1–3), 11–22, 2007.
* J.-P. Torré, D. F. Fletcher, T. Lasuye and C. Xuereb, Single and multiphase CFD approaches for
  modelling partially baffled stirred vessels: comparison of experimental data with numerical
  predictions, Chemical Engineering Science 62(22), 6246–6262, 2007 (sliding-mesh runs of a
  vessel with a free surface, started from a multiple-reference-frame solution).
* F. Scargiali, A. Busciglio, F. Grisafi, A. Tamburini, G. Micale and A. Brucato, Power consumption in
  uncovered-unbaffled stirred tanks: influence of viscosity and flow regime, Industrial & Engineering
  Chemistry Research 52(42), 14998–15005, 2013.
* F. Scargiali, A. Busciglio, F. Grisafi and A. Brucato, Influence of viscosity on mass transfer
  performance of unbaffled stirred vessels, Chemical Engineering Transactions 32, 2013.
