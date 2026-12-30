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
for a in sys.argv[1:]:
    d = pd.read_csv(a, comment="#")
    runs.append((Path(a).stem.replace("history_", ""), d))


def smooth(t, y, w):
    """Running mean over w seconds on a uniform-ish series."""
    dt = np.median(np.diff(t))
    n = max(1, int(round(w / dt)))
    return np.convolve(y, np.ones(n) / n, mode="same")


def first_above(t, y, lim):
    i = np.argmax(y > lim)
    return t[i] if y[i] > lim else float("nan")


print(f"{'':14s}{'H2 t(0.05)':>11s}{'H4 t(0.40)':>11s}" + "".join(f"{'P%d pk' % k:>8s}" for k in range(1, 9)) + "   (kPa, 20 ms mean, t < 2 s)")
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
    print(f"{name:14s}{first_above(t, c['H2'], 0.05):11.3f}{t4:11.3f}" + "".join(f"{v:8.2f}" for v in pk))

fig, ax = plt.subplots(2, 3, figsize=(15, 8))
panels = [("H4", "H4, reservoir (m)", 1), ("H2", "H2, tank x = 0.992 m (m)", 1), ("H3", "H3, behind the box, x = 0.496 m (m)", 1),
          ("P1", "P1, front z = 21 mm (kPa)", 1e-3), ("P3", "P3, front z = 101 mm (kPa)", 1e-3), ("P7", "P7, top (kPa)", 1e-3)]
for a, (c, title, f) in zip(ax.flat, panels):
    a.plot(exp.t, exp[c] * f, color="0.6", lw=0.8, label="MARIN experiment")
    for name, d in runs:
        a.plot(d.t, d[c], lw=1.4, label=name)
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
