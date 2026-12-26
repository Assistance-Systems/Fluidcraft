"""Plot the rotor cases of VALIDATION.md, "Rotating parts": FluidCraft against measurements.

Reads results/rotating.csv (what the runs gave, beside the measurement at the same point) and the measured curves in the
case folders, and writes results/rotating.png.

Usage: python3 scripts/plot_rotating.py   (run from the repository root)
"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SERIES = "#257de0"
TEXT = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"

rows = list(csv.DictReader(open("results/rotating.csv")))


def points(case, quantity, finer=False):
    """The points of one quantity: where, what FluidCraft gave, what was measured. With `finer`, those that were run on a second, finer grid."""
    at = {}
    for r in sorted(rows, key=lambda r: int(r["cells"])):
        if r["case"] == case and r["quantity"] == quantity:
            at.setdefault(float(r["at"]), []).append((float(r["at"]), float(r["fluidcraft"]), float(r["measured"])))
    return [grids[int(finer)] for grids in at.values() if len(grids) > int(finer)]


def curve(path, column):
    """A measured curve of a case folder, as (x, y)."""
    lines = [l.split(",") for l in Path(path).read_text().splitlines() if l and not l.startswith("#")][1:]
    return [float(l[0]) for l in lines], [float(l[column]) for l in lines]


def panel(ax, title, xlabel):
    ax.set_title(title, loc="left", fontsize=10, color=TEXT)
    ax.set_xlabel(xlabel, fontsize=9, color=MUTED)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=8.5, which="both")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")


def measured(ax, x, y, line=True):
    ax.plot(x, y, color=MUTED, lw=1.2 if line else 0, marker="o", ms=4.5, mfc="white", mec=MUTED, mew=1.2, zorder=2)


def computed(ax, x, y, line=False):
    ax.plot(x, y, color=SERIES, lw=1.8 if line else 0, marker="o", ms=7, mec="white", mew=1.4, zorder=4)


def on_a_finer_grid(ax, case, quantity):
    p = points(case, quantity, finer=True)
    ax.plot([q[0] for q in p], [q[1] for q in p], lw=0, marker="D", ms=6, mfc="white", mec=SERIES, mew=1.5, zorder=5)


def label(ax, x, y, text, dx=0, dy=8, ha="center"):
    ax.annotate(text, (x, y), textcoords="offset points", xytext=(dx, dy), ha=ha, fontsize=9, color=TEXT)


fig, axes = plt.subplots(3, 2, figsize=(10, 10.6), dpi=150)

# the disk: the law of Daily and Nece for one gap, and the runs, laminar and turbulent
ax = axes[0][0]
gap = "0.115"
turbulent = points("disk", f"C_M k-omega SST s/a {gap}")
laminar = points("disk", f"C_M laminar s/a {gap}")
law = sorted({(re, m) for re, _, m in laminar + turbulent})
ax.plot([p[0] for p in law], [p[1] for p in law], color=MUTED, lw=1.2, zorder=2)
for part in (laminar, turbulent):
    computed(ax, [p[0] for p in part], [p[1] for p in part])
ax.set_xscale("log")
ax.set_yscale("log")
panel(ax, f"Disk in a casing, gap {gap} a: moment coefficient", "Reynolds number ω a² / ν")
label(ax, *law[1], "Daily and Nece's laws", dx=8, dy=8, ha="left")

# the stirred tank: the line through the measurements, over the thicknesses it was fitted to
ax = axes[0][1]
p = sorted(points("tank", "power number"))
ax.plot([q[0] for q in p], [q[2] for q in p], color=MUTED, lw=1.2, zorder=2)
computed(ax, [q[0] for q in p], [q[1] for q in p])
on_a_finer_grid(ax, "tank", "power number")
label(ax, p[1][0], p[1][2], "Rutherford and others' fit", dx=0, dy=8, ha="left")
ax.set_ylim(0, 7)
panel(ax, "Stirred tank, Rushton turbine: power number", "blade thickness over the turbine's diameter")

# the propeller
ax = axes[1][0]
for quantity in ("K_T", "10 K_Q"):
    p = sorted(points("propeller", quantity))
    measured(ax, [q[0] for q in p], [q[2] for q in p])
    computed(ax, [q[0] for q in p], [q[1] for q in p])
    label(ax, p[0][0], p[0][2], quantity, dx=10, dy=6, ha="left")
ax.set_ylim(0, 0.55)
panel(ax, "Ship propeller P4119: thrust and torque coefficients", "advance ratio J")

# the fan
for ax, quantity, column, title, top in ((axes[1][1], "rise (Pa)", 1, "pressure rise, Pa", 270), (axes[2][0], "power (W)", 2, "shaft power, W", 400)):
    x, y = curve("validation/fv-fan-fan01/characteristic.csv", column)
    measured(ax, x, y)
    p = sorted(points("fan", quantity))
    computed(ax, [q[0] for q in p], [q[1] for q in p])
    on_a_finer_grid(ax, "fan", quantity)
    ax.set_ylim(0, top)
    panel(ax, f"Axial fan FAN-01: {title}", "volume flow, m³/s")

# the turbine
ax = axes[2][1]
for quantity, column in (("C_P", 1), ("C_T", 2)):
    x, y = curve("validation/fv-turbine-ntnu-t1/power-curve.csv", column)
    measured(ax, x, y)
    p = sorted(points("turbine", quantity))
    computed(ax, [q[0] for q in p], [q[1] for q in p])
    label(ax, x[0], y[0], quantity, dx=0, dy=9)
ax.set_ylim(0, 1.1)
panel(ax, "Wind turbine NTNU T1: power and thrust coefficients", "tip speed ratio")

handles = [
    plt.Line2D([], [], color=MUTED, lw=1.2, marker="o", ms=4.5, mfc="white", mec=MUTED, mew=1.2, label="Measured"),
    plt.Line2D([], [], color=SERIES, lw=0, marker="o", ms=7, mec="white", mew=1.4, label="FluidCraft 0.13.0, k-ω SST"),
    plt.Line2D([], [], color=SERIES, lw=0, marker="D", ms=6, mfc="white", mec=SERIES, mew=1.5, label="The same on a finer grid"),
]
fig.legend(handles=handles, loc="upper left", ncol=3, frameon=False, fontsize=9.5, labelcolor=TEXT, bbox_to_anchor=(0.045, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.97), w_pad=3, h_pad=2.5)
fig.savefig("results/rotating.png", facecolor="white")
print("wrote results/rotating.png")
