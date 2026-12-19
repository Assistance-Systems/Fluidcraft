# Running the wall-resolved LES channel (Re_tau = 395) on a workstation

The full run takes hours, so it is not part of the quick tier. This page is the recipe: get the DNS reference data,
convert it, run the full test (section 2 on the CPU, section 3 on the card). The DNS rows were made on 2026-12-17 and are in `reference.csv`; section 1 is kept to redo them. Set-up first:

```
export CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_INCREMENTAL=0
# one cargo build at a time; nice -n 19 for the long runs; RAYON_NUM_THREADS=<cores> caps the threads
```

## 1. Moser-Kim-Mansour (MKM) Re_tau = 395 DNS data: download and convert (needs network)

The sandbox could not reach the hosts (the proxy answered 403 for `turbulence.oden.utexas.edu` and
`torroja.dmt.upm.es`); the rows in `validation/fv-les-channel-retau395/reference.csv` were made on the workstation on 2026-12-17 from the mirror at
torroja.dmt.upm.es (the Texas host had a certificate problem there). To redo them, on a machine with network:

```
mkdir -p ~/mkm395-data && cd ~/mkm395-data          # a new, empty directory: the files are untrusted data
curl -fLO https://turbulence.oden.utexas.edu/data/MKM/chan395/profiles/chan395.means
curl -fLO https://turbulence.oden.utexas.edu/data/MKM/chan395/profiles/chan395.reystress
# mirror if the first host is down:
#   https://torroja.dmt.upm.es/turbdata/agard/chapter5/PCH10/chan395/profiles/chan395.means (and .reystress)
head -30 chan395.means chan395.reystress             # READ THE HEADERS: they name the columns
```

The script below assumes the usual layout (columns of `chan395.means`: y, y+, Umean, dUmean/dy, Wmean,
dWmean/dy, Pmean; of `chan395.reystress`: y, y+, R_uu, R_vv, R_ww, R_uv, R_uw, R_vw, all in wall units) and
checks plausible values before writing anything. If the headers differ, change the COL_ constants. It was
written without the files at hand and has NOT been run against them.

Save as `~/mkm395-convert.py` (outside the data directory) and run `python3 -I ~/mkm395-convert.py ~/mkm395-data > rows.txt`
from any directory; then append `rows.txt` to the comment-only `reference.csv` of the case (keep its comments):

```python
import sys, math, os
d = sys.argv[1]
COL_YP, COL_U = 1, 2
COL_UU, COL_VV, COL_WW, COL_UV = 2, 3, 4, 5
def load(name):
    rows = []
    for line in open(os.path.join(d, name)):
        t = line.strip()
        if not t or t[0] in "%#":
            continue
        try:
            rows.append([float(x) for x in t.split()])
        except ValueError:
            pass
    return rows
means, rs = load("chan395.means"), load("chan395.reystress")
assert len(means) == len(rs) > 50, (len(means), len(rs))
def interp(rows, col, yp):
    for a, b in zip(rows, rows[1:]):
        if a[COL_YP] <= yp <= b[COL_YP]:
            f = (yp - a[COL_YP]) / (b[COL_YP] - a[COL_YP])
            return a[col] + f * (b[col] - a[col])
    raise SystemExit(f"y+ = {yp} is outside the file")
# sanity: the centreline mean velocity of the 395 case is about 20 u_tau, the peak u'_rms+ about 2.7 near y+ = 15,
# the peak of -u'v'+ below 1; stop loudly if the columns are not what is assumed
yp_max = max(r[COL_YP] for r in means)
assert 390 < yp_max < 400, yp_max
assert 19.0 < max(r[COL_U] for r in means) < 22.0, "mean velocity column?"
urms_peak = max(math.sqrt(r[COL_UU]) for r in rs)
assert 2.4 < urms_peak < 3.2, f"u'u' column? peak urms {urms_peak}"
assert 0.6 < max(abs(r[COL_UV]) for r in rs) < 1.0, "u'v' column?"
ub = sum(0.5 * (a[COL_U] + b[COL_U]) * (b[COL_YP] - a[COL_YP]) for a, b in zip(means, means[1:])) / yp_max
src = "Moser, Kim & Mansour (1999) Phys. Fluids 11, 943-945, Re_tau = 395, https://turbulence.oden.utexas.edu/data/MKM/chan395/profiles/"
print(f'mkm395,u_bulk_plus,{ub:.5f},,,"integral of Umean over y+ in chan395.means divided by y+_max = {yp_max}; {src}"')
for yp in (5, 10, 15, 30, 50, 100, 200, 300):
    print(f'mkm395,u_plus_yp{yp},{interp(means, COL_U, yp):.5f},,,"chan395.means, linear in y+; {src}"')
    for name, col in (("urms", COL_UU), ("vrms", COL_VV), ("wrms", COL_WW)):
        v = math.sqrt(interp(rs, col, yp))
        print(f'mkm395,{name}_plus_yp{yp},{v:.5f},,,"square root of R in chan395.reystress, linear in y+; {src}"')
    print(f'mkm395,uv_plus_yp{yp},{-interp(rs, COL_UV, yp):.5f},,,"minus R_uv in chan395.reystress, linear in y+; {src}"')
```

The full test reads the rows by metric name.

## 2. The wall-resolved LES channel, full tier (hours)

```
nice -n 19 cargo test --release -p fluidcraft-fv --test les_channel_retau395 -- --ignored --nocapture 2>&1 | tee les395-full.log
# shorter first look (time units delta/u_tau; defaults 25 and 25):
LES_T_SPIN=10 LES_T_STATS=10 nice -n 19 cargo test --release -p fluidcraft-fv --test les_channel_retau395 -- --ignored --nocapture
```

* Grid: coarse 48 x 64 x 48 = 147 456 cells (dx+ 52, dz+ 26, first cell centre y+ 0.8), WALE, 3 outer
  iterations, constant step of 3.2e-3 (Courant 0.5 along the flow at 20.5 u_tau), driven by -dp/dx = 1 (Re_tau = 395 by construction).
* Cost: **estimated about 12 hours on this 4-core box for 50 time units** (15 700 steps x 2.8 s; the 2.8 s is the
  MEASURED quick-tier rate of 1.9e-5 s per cell-step on 6 144 cells times 147 456 cells, assuming linear scaling, so
  it may be slower on the big grid). It is over the 30-minute rule, so it was not run in the sandbox. More cores
  shorten it roughly in proportion. The test prints the bulk velocity and wall shear every 500 steps: watch them.
* Watch for relaminarisation: the start is Reichardt's profile with a modest disturbance. If the mean wall shear
  (the `wall shear` column of the progress line) falls well below 1 and does not recover by t = 10, the flow has
  not become turbulent; increase the amplitudes in `start()` of `fv/tests/les_channel_retau395.rs` or start from a
  precursor (a short run on a coarser grid, interpolated). In a statistically steady run the mean wall shear
  equals the drive (1.0) to a few per cent.
* The test prints the profile errors and the worst one; it asserts only the bulk velocity within 5 % until a first run
  has fixed the other bounds. After that run write the measured errors into the case README and
  `tolerances.toml`, set the bounds just above them with the reason, and set the status (validated or partial).
* The averages are the resolved statistics only (no subgrid stress) over x, z and both halves.
* Medium grid (64 x 96 x 64) of the README: change `n` and the first cell height in the test; it costs about 2.8 times more.
* The measured cost of the cloud runs on the CPU is 2.3 to 2.6e-5 s per cell-step on two shared threads (24 x 32 x 24: 49 minutes to t = 40; 32 x 48 x 32: 1.15 s a step), so the full size
  is about 15 hours on 4 cores. The run on the card (section 3) takes about 65 minutes.

## 3. The full-size run on the card (about 65 minutes)

LES takes plain central differencing since 2026-12-18; the full-size confirmation is made on the graphics card (WSL on the workstation, the 12 GB card, one GPU run at a time; the
environment of `~/fc-gpu-les/env.sh` sets `WGPU_BACKEND=vulkan`, the dzn ICD and the libraries):

```
cd ~/fc-gpu-les/fluidcraft && git checkout <the commit to test> && . ~/fc-gpu-les/env.sh
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- --n 16 24 16 --steps 3 --cpu-steps 0 --no-f32   # the card is the one running? (no "software device" line)
mkdir -p ~/fc-gpu-les/les-runs
cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- \
  --scheme central --cpu-steps 0 --no-f32 --steps 10 --run 50 --report 500 --stats-every 10 --stats-from 25 --profile \
  2>&1 | tee ~/fc-gpu-les/les-runs/central-48x64x48.txt
```

`--run 50` is 50 time units (about 15 700 steps of 0.25 s on the card in 64-bit numbers), the statistics start at t = 25; the run prints the bulk velocity and the mean wall shear every 500 steps and, at the end,
the profiles against the DNS rows with their errors. Read the bulk velocity (DNS 17.54; the bounded scheme gave 24.0 to 24.2, the 32 x 48 x 32 cloud run with the central scheme 17.78), the mean wall shear (1 when settled) and the profile errors, and paste the file back. A full-size bulk velocity above 19 or below 16.5 would be a surprise.

**Result of 2026-12-18** (the 4070 Ti through WSL, `~/fc-gpu-les/diagA-central.log`, 64-bit, WALE, central, `--run 50 --stats-every 10 --stats-from 25 --profile`): 15 656 steps in 5 539 s (a second run, the old scheme, shared the card for the first
90 minutes: 0.4 s a step shared, about 0.25 alone); bulk velocity 17.069 against the DNS's 17.545 (-2.7 %), mean wall shear 1.02 to 1.05, profile errors in the case README (U+ within 4.1 %, -u'v' within 3.5 % from y+ 15, u' +11 to +20 %, v' -11 to -28 %, w' -9 to -16 % beyond y+ 30; worst 28.0 %, v' at y+ 5).
**Memory:** each `gpu_les_bench` process grew by about 165 MB a minute (12.2 GB resident at t = 32, 13.7 GB nine minutes later; a CPU run of the same case needs 0.3 GB, the same run on lavapipe stays flat), so two at once took the 32 GB machine to 3 GB free
and the old-scheme run was stopped at t = 36.7. Probes on the card (a small throwaway program that repeated one GPU operation 3000 times each) put the growth in the recording of dispatches: it is linear in their number, about 48 bytes for each dispatch with its set-pipeline
and set-bind-group (the first of a command buffer is free), and it is the same however they are split into passes, command buffers and submissions, so more submissions do not help. A step of the full-size channel
records about 10 000 dispatches and grows by 1.1 to 1.2 MB, about 110 bytes each (why more than the probe's 48 was not looked into). Read-backs, buffer writes, map and unmap, buffer and bind-group creation and empty submissions did not grow.
Run one full-size run at a time and expect 15 to 20 GB resident for 16 000 steps.
