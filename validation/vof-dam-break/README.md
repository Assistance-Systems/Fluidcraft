# VAL-05c: dam break, Martin & Moyce (1952) (L0)

A water column a wide and 2a high (a = 2¼ in. = 0.05715 m, n² = 2) collapses onto a dry floor,
open at the top. This is the first rung of the lifeboat ladder: a free surface that breaks up
and moves fast, with gravity doing all the work. Two measured histories are compared:

- **Surge front** Z = x/a against T = t √(2g/a): the mean column of Martin & Moyce's Table 2,
  up to Z = 14 (`reference.csv`).
- **Residual column height** at the wall, H = h/(2a), against τ = t √(g/a): the mean of the two
  records in their Table 6 (`reference_height.csv`).

Both tables were checked row by row against page images of the paper (pp. 317 and 320).

![Dam break against Martin & Moyce](../../results/dam-break/dam_break.png)

## Time origin

The paper could not record when the column started to move. Table 2 is normalised so that
every record passes Z = 1.44 at T = 1.19; Table 6 counts τ from when the release current was
applied, and the column began to move "at or before τ = 0.16". The comparison does the same with
the computed histories: the front is shifted to pass Z = 1.44 at T = 1.19 (the shift is about
0.3, i.e. the instantaneous release in the computation starts 0.3 earlier than the experiment's
implied origin), and the column height is shifted to pass H = 0.67 at the recorded τ = 1.46.

## Set-up

Tank 2.5a high, open to the atmosphere at the top. The quick check uses a tank 6a long and stops
at T = 3.4; the grid family uses a tank 15a long and runs to T = 9.4, past the last record
(Z = 14 at T = 9.31). Uniform square cells, 8, 16 and 32 per a. Implicit Euler, PISO, flow
Courant number 0.5, interface Courant number 0.25. No surface tension, no wall friction model
(laminar).

## Acceptance (tolerances.toml)

| Metric | Gate |
|---|---|
| Front Z at the measured T, 1.19 ≤ T ≤ 3.4, after the shift | within 5 % (16 cells per a) |
| Time shift | below 0.5 |
| Column height H at the records with H ≥ 0.2, after the shift | within 0.08 of the initial height |
| Water volume balance | 1e-9 |

## Results

See VALIDATION.md (section "Dam break, Martin & Moyce (1952)") for the table per grid. In short:
the front stays within 2.4 % of the experiment on the gated grid (16 cells per a) to T = 3.4 (3.8 % on 32 cells). Then it runs
ahead, by 7 to 8 % at Z = 5 and 2 to 7 % from there to Z = 14, on 16 and 32 cells alike: the water is by then a film, and the layer
of it that the floor's friction holds back is far thinner than a cell. The column height follows the measurement to H ≈ 0.4 within
0.02 of the initial height, then falls a little more slowly than measured (0.04 to 0.05 at τ ≈ 3.4).

## Known limitations

- The release in the experiment was not instantaneous (a paper diaphragm), which shows as the
  time shift and makes the first part of each record the least reliable.
- The later column heights are thin films read off a meniscus; the comparison stops at H = 0.2.
- 2D, laminar, no surface tension: the experiment's front loses a little speed to wall friction
  and the side walls of the 2¼ in. wide channel.

## Run

`cargo test -p fluidcraft-fv --release --test vof_flow dam -- --nocapture` (16 cells per a,
about 10 s). `VOF_SURVEY=1` runs the 8, 16 and 32 family in the long tank (about 10 minutes on
4 cores); `VOF_WRITE=<folder>` writes the histories, and `python3 scripts/plot_reference_cases.py`
draws the figure.

## Sources

J. C. Martin and W. J. Moyce (1952), Part IV. An experimental study of the collapse of liquid
columns on a rigid horizontal plane, Phil. Trans. R. Soc. A 244, 312–324, Tables 2 and 6.
