# Running the wall-resolved LES channel (Re_tau = 395) on a workstation

The full run takes hours, so it is not part of the quick tier. This page is the recipe: get the DNS reference data,
convert it, run the full test. Set-up first:

```
export CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_INCREMENTAL=0
# one cargo build at a time; nice -n 19 for the long runs; RAYON_NUM_THREADS=<cores> caps the threads
```

## 1. Moser-Kim-Mansour (MKM) Re_tau = 395 DNS data: download and convert (needs network)

The sandbox could not reach the hosts (the proxy answered 403 for `turbulence.oden.utexas.edu` and
`torroja.dmt.upm.es`), so `validation/fv-les-channel-retau395/reference.csv` has no DNS rows. On a
machine with network:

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
* GPU support is the separate later task; the run is CPU.

