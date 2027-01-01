# VAL-05d: open sides to calm sea and damping zones (FV-15)

Verification (exact answers, no experiment) of the free-surface boundary conditions and
start-up a lifeboat domain needs:

* **Calm water start** (`TwoPhase::set_calm_water`): the water fraction of the cells the
  level cuts is computed exactly by clipping each cell's tetrahedra with the plane, so a
  tilted plane through distorted and polygonal cells gives the exact wet volume (to 1e-12).
* **Open to calm sea** (`FreeSurfaceBc::HydrostaticOutlet`): the pressure of the calm water
  outside, built like a column of cells, so calm water at the outside level stays at rest
  (below 1e-3 m/s, the brief's limit; it is 1e-7 to 1e-9 m/s), with the level on a cell face
  or inside a cell row. Started 0.2 m above or below the outside level, the basin drains or
  fills to it (within 1 cm after 8 s, the pressure on the floor and the water's volume alike) with the water volume
  balance closed to round-off. Filling mixes air into the water, and that has to come out again: up to 0.14.0
  3 cm of it stayed in the basin for good.
* **Damping zone** (`TwoPhase::add_damping_zone`): a wave pulse in a 4 m channel; with a
  1.5 m zone at the far end the wave height left in the rest of the channel after 4–5 s is
  39 % of what it is with a plain wall (gate 40 %); 37 % with cells half and a third as large.

Without a damping zone, a pressure boundary reflects surface waves, and a basin with an open
side behaves as an undamped manometer (period about 2 s). The preflight rules warn about an
open side without a damping zone, an outside level outside the side's height range, and a
damping zone thinner than 10 cells.

Run: `cargo test -p fluidcraft-fv --release --test vof_boundaries -- --nocapture`.
