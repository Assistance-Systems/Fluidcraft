"""Plot grid-convergence charts from results/validation.jsonl.

Usage: python3 scripts/plot_validation.py   (run from the repository root)
"""
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SERIES = "#257de0"
TEXT = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"
BAND = "#ececec"

res = Path("results")
rows = [json.loads(l) for l in (res / "validation.jsonl").read_text().splitlines() if l.strip()]

# keep the last run of each configuration (τ has come as 0.574999988 and as 0.575)
latest = {}
for r in rows:
    key = (r["case"], tuple(sorted((k, round(v, 6) if isinstance(v, float) else v) for k, v in r["params"].items())))
    latest[key] = r
rows = list(latest.values())


def series(case, metric, extra=None):
    pts = []
    for r in rows:
        if r["case"] != case or metric not in r["metrics"] or r["params"].get("gpu") or r["params"].get("collision"):
            continue
        if extra and any(r["params"].get(k) != v for k, v in extra.items()):
            continue
        m = r["metrics"][metric]
        pts.append((r["params"]["cells_per_D"], m["value"], m.get("reference"), m.get("band")))
    return sorted(pts)


def panel(ax, pts, title, ylabel, ref_label):
    if not pts:
        ax.set_visible(False)
        return
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ref, band = pts[-1][2], pts[-1][3]
    lo_x, hi_x = min(xs) * 0.8, max(xs) * 1.15
    if band:
        ax.axhspan(band[0], band[1], color=BAND, zorder=0, lw=0)
    ax.axhline(ref, color=MUTED, lw=1.2, ls=(0, (4, 3)), zorder=1)
    ax.text(hi_x, ref, f" {ref_label} {ref:.4g}", color=MUTED, va="center", ha="left", fontsize=8.5)
    ax.plot(xs, ys, color=SERIES, lw=2, zorder=3)
    ax.scatter(xs, ys, s=42, color=SERIES, edgecolor="white", linewidth=2, zorder=4)
    for x, y in zip(xs, ys):
        err = (y - ref) / ref * 100
        ax.annotate(f"{err:+.2f} %", (x, y), textcoords="offset points", xytext=(0, 9), ha="center", fontsize=8.5, color=TEXT)
    ax.set_xscale("log", base=2)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(int(x)) for x in xs])
    ax.set_xlim(lo_x, hi_x)
    ax.set_title(title, loc="left", fontsize=10.5, color=TEXT)
    ax.set_xlabel("cells per diameter", fontsize=9, color=MUTED)
    ax.set_ylabel(ylabel, fontsize=9, color=MUTED)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")
    ends = ys + [ref] + (band or [])
    ymin, ymax = min(ends), max(ends)
    pad = (ymax - ymin) * 0.2 or abs(ref) * 0.01
    ax.set_ylim(ymin - pad, ymax + pad)


fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), dpi=150)
panel(axes[0], series("cylinder_2d1", "C_D"), "Cylinder, Re = 20: drag coefficient", "C_D", "ref")
panel(axes[1], series("cylinder_2d2", "C_D_max", {"u_max_lattice": 0.075}), "Cylinder, Re = 100: peak drag coefficient", "max C_D", "ref")
panel(axes[2], series("sphere_analytic", "C_D", {"half_width_D": 4.0, "upstream_D": 6.0}), "Sphere, Re = 100: drag coefficient", "C_D", "Schiller–Naumann")
fig.tight_layout(w_pad=4)
fig.savefig(res / "convergence.png", facecolor="white")

# lift history of the periodic case
csvs = sorted(res.glob("cylinder_2d2_n*_forces.csv"), key=lambda p: int(p.stem.split("_n")[1].split("_")[0]))
csvs = [p for p in csvs if "_u" not in p.stem]
if csvs:
    p = csvs[-1]
    t, cd, cl = [], [], []
    for line in p.read_text().splitlines()[1:]:
        a, b, c = map(float, line.split(","))
        t.append(a)
        cd.append(b)
        cl.append(c)
    fig, axes = plt.subplots(2, 1, figsize=(9, 4.4), dpi=150, sharex=True)
    for ax, y, name in ((axes[0], cl, "Lift coefficient C_L"), (axes[1], cd, "Drag coefficient C_D")):
        ax.plot(t, y, color=SERIES, lw=1.6)
        ax.set_title(name, loc="left", fontsize=10, color=TEXT)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(colors=MUTED, labelsize=8.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color("#bbbbbb")
    axes[1].set_xlabel("time (s)", fontsize=9, color=MUTED)
    fig.suptitle(f"Cylinder, Re = 100: periodic vortex shedding ({p.stem.split('_')[2][1:]} cells per diameter)", x=0.01, ha="left", fontsize=11, color=TEXT)
    fig.tight_layout()
    fig.savefig(res / "cylinder_2d2_forces.png", facecolor="white")
print("wrote", res / "convergence.png")
