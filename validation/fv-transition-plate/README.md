# k-ω SST with γ transition on the ERCOFTAC T3A and T3A− plates (`fv-transition-plate`)

Full write-up: [VALIDATION.md, γ transition](../../VALIDATION.md#k-ω-sst-with-γ-transition-ercoftac-t3a-and-t3a-flat-plates).

* **Reference:** the ERCOFTAC T3 measurements (Classic Collection case 020; Roach & Brierley,
  1992): zero-pressure-gradient plates, T3A with 3 % free-stream turbulence at the leading edge
  (bypass transition), T3A− with 0.9 % (transition far down the plate). Only a few values are
  cited, in [reference.csv](reference.csv): transition from Re_x 1.35e5 (least C_f) to 2.74e5
  (C_f at 90 % of the turbulent law) on T3A, and from 1.44e6 on T3A−, where it is still under
  way at the last station (Re_x 2.0e6). The station-by-station data are not in the repository:
  the wiki that publishes them is licensed CC BY-NC-SA 4.0 (non-commercial).
* **Set-up:** as in the AIAA transition modeling workshop: the free stream is set at an inlet
  ahead of the plate and decays on its way (T3A: 5.4 m/s, Tu 3.5 %, ν_t/ν 11.9, 0.04 m ahead;
  T3A−: 19.8 m/s, Re 1.328e6 per metre, Tu 1 %, ν_t/ν 9, 0.15 m ahead), symmetry plane ahead
  of the plate and 0.5 m above it, 2 m plate, first cell 15 µm (y+ below 0.5). k-ω SST with
  Menter's one-equation γ model (2015), low-y+ wall treatment.
* **Result (test meshes):** T3A turns turbulent where the experiment does (end of transition
  −4 %, start +13 %). T3A− starts transition 7 % early. Against the station data (compared
  station by station before they were taken out, and again by whoever puts them in place, below):
  turbulent C_f on T3A within −2 to +3 %, laminar C_f 3–12 % high on T3A and 3–9 % high on T3A−,
  free-stream decay within 0.1 points of Tu.
* **Why the status is partial:** on T3A− the run turns turbulent within Re_x 1e5 of the onset,
  where the measured transition is still under way 6e5 later. The onset needs columns no wider
  than Re_x ≈ 2e4 (on 6 cm columns it comes 21 % early).

## What the tests check
The start and end of transition against the cited values, and C_f against the flat-plate
correlations: Blasius ahead of transition (with the transition model, above it: the model lets
the free-stream turbulence into the laminar layer) and 0.0592 Re_x^(−1/5) after it; the plate
without a model against Blasius. The limits are in [tolerances.toml](tolerances.toml).

`cargo test --release -p fluidcraft-fv --test transition -- --nocapture` prints the skin
friction against Blasius and the turbulent law. `T3_MESH=nx_up,nx,ny` runs geometric meshes for
a refinement study and `T3_PROFILE=x1,x2` prints the boundary layer.

## Comparing with every station
The measurements are on the ERCOFTAC Classic Collection wiki, case 020, summary files t3ay.dat
(T3A) and t3amy.dat (T3A−):
http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case020. Read its licence first; it
does not allow commercial use. Put the stations in `measurements.local.csv` in this folder
(git-ignored), one row each:

```
case,x_m,re_x,cf,tu_percent
```

with `case` T3A or T3A-, x from the leading edge (m), the local Re_x, C_f and the local
free-stream turbulence intensity (%). The two T3 tests then print every station against the run
and also assert C_f against the measurements (tolerances.toml); without the file they say that
the comparison is skipped.
