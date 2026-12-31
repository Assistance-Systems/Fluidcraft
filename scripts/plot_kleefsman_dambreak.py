"""Compare fv/examples/dambreak_box.rs output with the MARIN measurements (SPHERIC test 2).

    python3 scripts/plot_kleefsman_dambreak.py results/kleefsman-dambreak/history_h80.0.csv [more.csv ...]

Writes results/kleefsman-dambreak/kleefsman_dambreak.png and prints the table of arrival times and
pressure peaks. Experiment: validation/vof-kleefsman-dambreak/reference.csv (Pa, m, 1 kHz).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent.parent
exp = pd.read_csv(root / "validation/vof-kleefsman-dambreak/reference.csv")
runs = []
KINDS = {"floor_sst": ", thin cells on the floor, SST", "thin_sst": ", thin cells on floor and box, SST"}
for a in sys.argv[1:]:
    d = pd.read_csv(a, comment="#")
    # history_h80.0.csv, history_h80.0_floor_sst.csv, history_h80.0_thin_sst.csv
    size, *more = Path(a).stem.replace("history_h", "").split("_", 1)
    runs.append((f"{float(size):.0f} mm" + "".join(KINDS.get(k, k) for k in more), d))


def smooth(t, y, w):
    """The mean over w seconds around each time, by time, for the steps of a run are uneven."""
    area = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))])
    first, last = np.maximum(t - 0.5 * w, t[0]), np.minimum(t + 0.5 * w, t[-1])
    return (np.interp(last, t, area) - np.interp(first, t, area)) / (last - first)


def first_above(t, y, lim):
    i = np.argmax(y > lim)
    return t[i] if y[i] > lim else float("nan")


print(f"{'':24s}{'H2 t(0.05)':>11s}{'H4 t(0.40)':>11s}" + "".join(f"{'P%d pk' % k:>8s}" for k in range(1, 9)) + "   (kPa, 20 ms mean, t < 2 s)")
rows = [("experiment", exp.t.values, {c: exp[c].values for c in exp.columns if c != "t"}, 1.0)]
for name, d in runs:
    rows.append((name, d.t.values, {c: d[c].values for c in d.columns if c != "t"}, 1.0))
for name, t, c, _ in rows:
    kpa = 1e-3 if name == "experiment" else 1.0
    pk = []
    for k in range(1, 9):
        m = t < 2.0
        pk.append(np.max(smooth(t[m], c[f"P{k}"][m] * kpa, 0.02)))
    h4 = c["H4"]
    t4 = t[np.argmax(h4 < 0.40)] if (h4 < 0.40).any() else float("nan")
    print(f"{name:24s}{first_above(t, c['H2'], 0.05):11.3f}{t4:11.3f}" + "".join(f"{v:8.2f}" for v in pk))

panels = [("H4", "H4, reservoir (m)"), ("H2", "H2, tank x = 0.992 m (m)"), ("H3", "H3, behind the box, x = 0.496 m (m)"), ("P1-P4", "P1 less P4, up the front (kPa)"),
          ("P1", "P1, front z = 21 mm (kPa)"), ("P3", "P3, front z = 101 mm (kPa)"), ("P4", "P4, front z = 141 mm (kPa)"), ("P7", "P7, top (kPa)")]


def column(d, c, f):
    """A water height, or a pressure in kPa as its mean over 20 ms."""
    if c.startswith("H"):
        return d[c].values
    y = d["P1"] - d["P4"] if c == "P1-P4" else d[c]
    return smooth(d.t.values, y.values * f, 0.02)


fig, ax = plt.subplots(2, 4, figsize=(19, 8))
for a, (c, title) in zip(ax.flat, panels):
    a.plot(exp.t, column(exp, c, 1e-3), color="0.25", lw=1.6, label="MARIN experiment")
    for name, d in runs:
        a.plot(d.t, column(d, c, 1.0), lw=1.3, label=name)
    a.set_title(title)
    a.set_xlim(0, 3 if c.startswith("H") else 2.5)
    a.set_xlabel("t (s)")
    a.grid(alpha=0.3)
ax[0, 0].legend()
fig.suptitle("3D dam break with a box (Kleefsman et al. 2005, SPHERIC test 2) against FluidCraft")
fig.tight_layout()
out = root / "results/kleefsman-dambreak/kleefsman_dambreak.png"
fig.savefig(out, dpi=110)
print("wrote", out)
