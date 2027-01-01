"""Plot the turbine of three blade rows of VALIDATION.md, "Rotating parts": the pressures round its airfoils at midspan, FluidCraft against
measurements.

Reads results/turbine_stage.csv (what the runs gave at the measurements' taps, beside the measured) and writes results/turbine_stage.png.

Usage: python3 scripts/plot_turbine_stage.py   (run from the repository root)
"""
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# the same blue from light to dark, for less to more flow
SERIES = {"0.68": "#86b6ef", "0.78": "#2a78d6", "0.96": "#104281"}
TEXT = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"

rows = list(csv.DictReader(open("results/turbine_stage.csv")))

fig, axes = plt.subplots(1, 3, figsize=(11, 4.7), dpi=150, sharey=True)
for ax, name, title in zip(axes, ("1", "2", "3"), ("First vanes", "Rotor", "Second vanes")):
    for flow, colour in SERIES.items():
        taps = [r for r in rows if r["row"] == name and r["flow"] == flow]
        for side in ("1", "-1"):
            p = sorted((float(r["x"]), float(r["fluidcraft"]), float(r["measured"])) for r in taps if r["side"] == side)
            if not p:
                continue
            ax.plot([q[0] for q in p], [q[1] for q in p], color=colour, lw=2, zorder=3)
            ax.plot([q[0] for q in p], [q[2] for q in p], lw=0, marker="o", ms=5, mfc="white", mec=MUTED, mew=1.2, zorder=4)
            if side == "1":
                top = max(p, key=lambda q: q[1])
                ax.annotate(flow, top[:2], textcoords="offset points", xytext=(0, 9), ha="center", fontsize=9, color=TEXT)
    ax.set_title(title, loc="left", fontsize=10, color=TEXT)
    ax.set_xlabel("distance along the axis over the airfoil's length", fontsize=9, color=MUTED)
    ax.set_xlim(-0.03, 1.03)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")
axes[0].set_ylabel("(P$_{T0}$ − P) / (½ ρ U$_m$²)", fontsize=9, color=MUTED)
axes[0].set_ylim(bottom=-0.5)

handles = [plt.Line2D([], [], lw=0, marker="o", ms=5, mfc="white", mec=MUTED, mew=1.2, label="Measured")]
handles += [plt.Line2D([], [], color=colour, lw=2, label=f"FluidCraft, C$_x$/U$_m$ {flow}") for flow, colour in SERIES.items()]
fig.legend(handles=handles, loc="upper left", ncol=4, frameon=False, fontsize=9.5, labelcolor=TEXT, bbox_to_anchor=(0.045, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.94), w_pad=2)
fig.savefig("results/turbine_stage.png", facecolor="white")
print("wrote results/turbine_stage.png")
