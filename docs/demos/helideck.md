<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Helideck study: hot exhaust over a platform

A demonstration, not a validation. It shows what FluidCraft can set up and answer for an
offshore helideck: wind over a platform carries a gas-turbine exhaust towards the helideck.
Is the air over the deck more than 2 K warmer than the ambient air? 2 K is the temperature-rise
limit for a helideck in CAP 437 (UK CAA) and NORSOK C-004.

Run it with `cargo run --release -p fluidcraft-api --example helideck -- [iterations] [wind m/s]`.
Set `BASE=12` for the mesh used here. The example sets up the whole case through the command
layer, as a user in Studio or an agent would.

## The case

* **Platform:** topsides of 60 × 40 × 20 m on four legs, with a 20 m air gap above the sea.
  A 4 × 4 m exhaust stack stands 12 m above the roof near the upwind edge. A 22 × 22 m
  helideck is cantilevered over the downwind edge, 1 m above the roof. The geometry is one
  STL file with three named solids: `Platform`, `Helideck` and `Exhaust`. FluidCraft keeps
  them as the part's surfaces, so the stack outlet gets its own boundary condition.
* **Wind:** along +x, an atmospheric boundary layer over open sea (`boundary.wind`: log-law
  profile with roughness length 0.0002 m, and k and ω after Richards & Hoxey 1993). The wind
  is 5, 10, 15 and 20 m/s at 10 m above the sea, which is the meteorological reference
  height. The sea surface is the domain floor: a no-slip wall that the legs stand on.
  `UNIFORM=1` runs the same case with uniform inflow, for comparison.
* **Physics:** steady k-ω SST with all-y+ wall treatment, plus the energy equation with
  Boussinesq buoyancy (gravity −9.81 m/s² in z). A passive scalar, "Exhaust gas", is the mass
  fraction of exhaust, 1 at the outlet.
* **Exhaust:** a 500 °C gas-turbine exhaust at 20 m/s, as an *equivalent source* (see
  limitations).
* **Mesh:** the automated mesh with a 12 m base size, about 112 000 cells. The surface size is
  0.75 m, and there are no bad cells.
* **Run:** 800 iterations per wind speed, about 6 minutes each on a 2-core cloud machine.

The advisor flags two points on this setup, and both are deliberate:

* The Boussinesq rule fires (β ΔT ≈ 1 at the outlet). This is why the equivalent source is
  used.
* The domain is smaller than the general rule asks for. The advisor no longer asks for room
  below a body that stands on the floor.

## Results

The tables give the air over the helideck: a box over the deck from its surface to 10 m above
it. Each value is the mean over the last 200 iterations, with the range in brackets. The flow
around a bluff platform is not fully steady, so the plume swings a little between iterations.

With the wind profile:

| Wind at 10 m | Largest ΔT over the deck | Largest exhaust fraction | Box volume above +2 K |
|---|---|---|---|
| 5 m/s | 0.07 K | 0.0003 | 0 % |
| 10 m/s | 3.8 K | 0.014 | 21 % |
| 15 m/s | 8.5 K | 0.028 | 36 % |
| 20 m/s | 9.8 K | 0.032 | 40 % |

With uniform inflow at the same speeds:

| Wind | Largest ΔT over the deck | Largest exhaust fraction | Box volume above +2 K |
|---|---|---|---|
| 5 m/s | 0.02 K | 0.0001 | 0 % |
| 10 m/s | 1.6 K (1.4–1.9) | 0.006 | 0 % |
| 15 m/s | 10.0 K (9.2–11.7) | 0.034 | 36 % (34–39) |
| 20 m/s | 10.0 K (7.7–12.7) | 0.034 | 48 % (37–58) |

At low wind the buoyant plume rises clear of the deck. As the wind strengthens it bends the
plume down over the helideck. That is the pattern helideck studies look for: the critical case
is strong wind, not calm.

The wind profile changes the answer at 10 m/s, from inside the limit to broken over a fifth of
the box. Two things cause this:

* "10 m/s" is the wind at 10 m. At the stack top (52 m) the wind is 15 % stronger, so the
  plume is bent down harder.
* The incoming air carries the turbulence of the sea's boundary layer.

The runs with the profile also settle to a steady answer. The ranges over the last 200
iterations are within 1 %, against up to ±25 % with uniform inflow. This is why helideck
studies use a profile, and why the advisor now offers one (`bp.boundary.wind_profile`) for a
body standing on the floor.

Temperature rise on the vertical plane through the stack, at 10 m/s and 20 m/s, with the
wind profile:

![10 m/s](helideck/side_10ms.png)
![20 m/s](helideck/side_20ms.png)

The +2 K surface of the plume at 10 m/s and 20 m/s. At 20 m/s it reaches down onto the deck:

![10 m/s](helideck/plume2K_10ms.png)
![20 m/s](helideck/plume2K_20ms.png)

The exhaust fraction and the temperature rise track each other: ΔT ≈ fraction × the
equivalent source's 296 K. This is a check on the scalar transport.

## Limitations

* **Equivalent source.** The solver uses Boussinesq buoyancy at constant density, so it cannot
  carry a 773 K exhaust as such. The outlet is replaced by air at ambient density with the same
  area, heat flux and momentum flux as the real exhaust: 12.2 m/s at 584 K instead of 20 m/s
  at 773 K. With β = 1/T_ambient the buoyancy flux matches too.
  * Downwind, where the plume has diluted to a few kelvin, this is the real plume. That is the
    region the 2 K criterion is about.
  * Within a few stack diameters it is not, because buoyancy there is linear in T instead of
    1 − T_a/T.
  * A variable-density solver would remove this limitation.
* **Wind profile:** the sea is a smooth no-slip wall with wall functions, not a rough wall
  with the profile's roughness length. Over open sea the difference is small, but the profile
  will drift slowly along a long domain. Rough-wall functions would remove the drift.
* **Averaging:** CAP 437 asks for a 3-second average. A steady RANS mean is close to that.
  Transient runs would give the fluctuations.
* **Mesh:** coarse. The outlet is about 20 faces. A refinement zone around the stack and over
  the deck, and a mesh study, are needed before these numbers are used for anything.
* **Plume spreading:** in the round-plume validation (VALIDATION.md, "round turbulent buoyant
  plume") k-ω SST makes a free plume 14–22 % too narrow, with too high a centreline
  temperature. The plume over the deck is therefore likely too concentrated. Buoyancy terms in
  the turbulence model would address this.
* **Wind directions:** one direction only. A real study sweeps directions as well as speeds.

## Sources

* Richards & Hoxey (1993), *Appropriate boundary conditions for computational wind
  engineering models using the k-ε turbulence model*, J. Wind Eng. Ind. Aerodyn. 46–47.
* CAP 437, *Standards for Offshore Helicopter Landing Areas*, UK Civil Aviation Authority:
  the 2 °C temperature-rise criterion.
* NORSOK C-004, *Helicopter deck on offshore installations*.
* Gray & Giorgini (1976), *The validity of the Boussinesq approximation for liquids and
  gases*, Int. J. Heat Mass Transfer 19.
