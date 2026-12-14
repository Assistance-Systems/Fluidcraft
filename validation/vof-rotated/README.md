<!-- SPDX-License-Identifier: AGPL-3.0-or-later -->
# VAL-05e: still water on rotated cells, standing wave (L0)

With whole-domain motion the lifeboat's mesh pitches with the boat (about 66° at the start),
so the water around the impact lies on cells at an angle to gravity for the whole run. A level
surface through such cells must stay at rest.

* **Rotated tank.** A 1 m tank of 24 × 24 cells, rotated by 0, 0.4 and π/4 rad, calm water to
  y = 0 filled exactly, closed walls, 50 steps of 0.01 s. Exact answer: at rest.
* **Standing wave.** 2 m long, 0.5 m deep, 2 cm amplitude (wavelength 2 m), 40 × 24 cells.
  Linear theory gives T = 2π/√(g k tanh k h) = 1.182 s. The new gravity term must keep the
  period and amplitude that the face-centre mixture term gives.

Run: `cargo test -p fluidcraft-fv --release --test vof_rotated -- --nocapture`.
Results: VALIDATION.md, section "Free surface (VOF): two-phase flow".
