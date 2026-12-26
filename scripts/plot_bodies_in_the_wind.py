"""Plots of the bodies in the wind (VALIDATION.md, "Bodies in the wind"): the Ahmed body, simple shapes, the 6 m cube at
Silsoe and the section NACA 0012, computed and measured.

Usage: python3 scripts/plot_bodies_in_the_wind.py   (run from the repository root)

The computed values are in results/bodies-in-the-wind/*.csv, the measured ones in validation/<case>/reference*.csv. As in the
other comparison plots, measurements are black markers and computed values are blue.
"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

TEXT = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"
BLUE = "#1f5fb0"
LIGHT = "#84b9f3"

out = Path("results/bodies-in-the-wind")
val = Path("validation")


def read(path):
    rows = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
    return list(csv.DictReader(rows))


def style(ax, title, xlabel, ylabel=""):
    ax.set_title(title, loc="left", fontsize=10.5, color=TEXT)
    ax.set_xlabel(xlabel, fontsize=9, color=MUTED)
    ax.set_ylabel(ylabel, fontsize=9, color=MUTED)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")


def measured(case):
    return {(r["case"], r["metric"]): float(r["value"]) for r in read(val / case / "reference.csv")}


def cells(n):
    n = int(n)
    return f"{n / 1e6:.2f} million cells" if n >= 1e6 else f"{round(n, -3):,} cells".replace(",", " ")


MESHES = ["Standard", "8 mm", "6 mm", "4 mm"]


def ahmed():
    if not (out / "ahmed.csv").exists():
        return
    ref = measured("fv-ahmed-body")
    runs = [r for r in read(out / "ahmed.csv") if not r["variant"] and r["mesh"] in MESHES]
    fig, axes = plt.subplots(2, 2, figsize=(10, 4.8), dpi=150, sharex="col")
    for row, slant in zip(axes, ("25", "35")):
        mine = sorted((r for r in runs if r["slant_deg"] == slant), key=lambda r: -MESHES.index(r["mesh"]))
        names = [f"{r['mesh']}, {cells(r['cells'])}" for r in mine]
        for ax, key, metric, what in zip(row, ("drag_without_legs", "lift"), ("drag_coefficient_without_legs", "lift_coefficient"), ("drag", "lift")):
            m = ref[(f"ahmed-{slant}", metric)]
            ax.axvline(m, color=TEXT, lw=1.6)
            v = [float(r[key]) for r in mine]
            y = range(len(v))
            ax.hlines(y, [m] * len(v), v, color=LIGHT, lw=2)
            ax.scatter(v, y, s=46, color=BLUE, zorder=3)
            for a, b in zip(v, y):
                ax.annotate(f"{a:.3f}", (a, b), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8, color=TEXT,
                            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8}, zorder=4)
            ax.set_yticks(list(y), names if what == "drag" else [""] * len(v))
            ax.set_ylim(-0.6, len(v) - 0.2)
            style(ax, f"{slant}° slant, {what} (line: measured, {m:.3f})", f"{what.capitalize()} coefficient" if slant == "35" else "")
            ax.grid(axis="y", visible=False)
    axes[0][0].set_xlim(0.24, 0.34)
    axes[0][1].set_xlim(-0.05, 0.45)
    fig.tight_layout()
    fig.savefig(out / "ahmed.png")
    plt.close(fig)


BODIES = [
    ("disc", "disc", "Disc"),
    ("halfball_flat", "half-ball-flat-side-first", "Half ball, flat side first"),
    ("cube", "cube-on-the-floor", "Cube on the floor"),
    ("cube45", "cube-on-edge-on-the-floor", "Cube on edge on the floor"),
    ("cone60", "cone-60-degrees-point-first", "Cone of 60°, point first"),
    ("halfball_round", "half-ball-round-side-first", "Half ball, round side first"),
]


def simple_bodies():
    if not (out / "simple-bodies.csv").exists():
        return
    ref = measured("fv-simple-bodies")
    runs = {(r["body"], r["room_lengths"]): float(r["drag"]) for r in read(out / "simple-bodies.csv") if r["mesh"] == "standard"}
    fig, ax = plt.subplots(figsize=(8, 3.6), dpi=150)
    rows = list(reversed(BODIES))
    for y, (body, key, _) in enumerate(rows):
        m = ref[(key, "drag_coefficient")]
        near, far = runs.get((body, "2")), runs.get((body, "5"))
        ends = [v for v in (m, near, far) if v is not None]
        ax.hlines(y, min(ends), max(ends), color=GRID, lw=2, zorder=1)
        if near is not None:
            ax.scatter(near, y, s=46, color=LIGHT, zorder=3)
        if far is not None:
            ax.scatter(far, y, s=46, color=BLUE, zorder=4)
        ax.scatter(m, y, s=46, color=TEXT, marker="D", zorder=5)
    ax.scatter([], [], s=46, color=TEXT, marker="D", label="Measured (Hoerner)")
    ax.scatter([], [], s=46, color=BLUE, label="FluidCraft, 5 lengths of room to the sides")
    ax.scatter([], [], s=46, color=LIGHT, label="FluidCraft, 2 lengths, as the template has it")
    ax.set_yticks(range(len(rows)), [n for _, _, n in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    style(ax, "Drag of simple shapes", "Drag coefficient")
    ax.grid(axis="y", visible=False)
    ax.legend(frameon=False, fontsize=8.5, loc="lower right", labelcolor=TEXT)
    fig.tight_layout()
    fig.savefig(out / "simple_bodies.png")
    plt.close(fig)


def silsoe():
    if not (out / "silsoe.csv").exists():
        return
    taps = read(val / "fv-silsoe-cube" / "reference_taps.csv")
    line = read(out / "silsoe.csv")
    fig, ax = plt.subplots(figsize=(8, 3.8), dpi=150)
    for model, name, color in (("rng_k_epsilon", "FluidCraft, RNG k-ε", LIGHT), ("k_omega_sst", "FluidCraft, k-ω SST", BLUE)):
        for k in range(3):
            part = [(float(r["along"]), float(r["pressure_coefficient"])) for r in line if r["model"] == model and k <= float(r["along"]) < k + 1]
            ax.plot(*zip(*sorted(part)), color=color, lw=2, label=name if k == 0 else None)
    ax.scatter([float(r["along"]) for r in taps], [float(r["pressure_coefficient"]) for r in taps], s=30, color=TEXT, zorder=5, label="Measured in the wind (Richards et al. 2001)")
    for x in (1, 2):
        ax.axvline(x, color="#bbbbbb", lw=1)
    for x, name in ((0.5, "Front"), (1.5, "Roof"), (2.5, "Back")):
        ax.text(x, 1.12, name, ha="center", fontsize=9, color=TEXT)
    ax.set_xlim(0, 3)
    ax.set_ylim(-1.4, 1.3)
    style(ax, "Wind pressure on the 6 m cube at Silsoe", "Up the front, over the roof and down the back, in sides of the cube", "Pressure coefficient")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right", labelcolor=TEXT)
    fig.tight_layout()
    fig.savefig(out / "silsoe.png")
    plt.close(fig)


def section():
    if not (out / "naca0012.csv").exists():
        return
    ref = read(val / "fv-naca0012-lift" / "reference_ladson.csv")
    runs = read(out / "naca0012.csv")
    f = lambda rows, k: [float(r[k]) for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=150)
    ax = axes[0]
    ax.scatter(f(ref, "angle_deg"), f(ref, "lift"), s=26, color=TEXT, zorder=5, label="Measured (Ladson 1988)")
    # 240 points around the section is what the program picks; a run with more of them is there to compare
    kinds = [(p, [r for r in runs if r["points"] == p], c) for p, c in (("480", LIGHT), ("240", BLUE))]
    kinds = [(f"FluidCraft, {p} points", rows, c) for p, rows, c in kinds if rows]
    for name, rows, color in kinds:
        ax.plot(f(rows, "angle_deg"), f(rows, "lift"), color=color, lw=2, marker="o", ms=6, label=name)
        for r in rows:
            low, high = float(r["lift_low"]), float(r["lift_high"])
            if high - low > 0.05:
                ax.errorbar(float(r["angle_deg"]), float(r["lift"]), [[float(r["lift"]) - low], [high - float(r["lift"])]], color=color, lw=1.5, capsize=4)
                ax.annotate("does not settle: the bar\nis what the lift swings\nbetween at the end", (float(r["angle_deg"]) + 0.3, low), fontsize=8.5, color=TEXT, va="top")
    style(ax, "Lift", "Angle of attack [°]", "Lift coefficient")
    ax.legend(frameon=False, fontsize=8.5, labelcolor=TEXT)
    ax = axes[1]
    ax.scatter(f(ref, "lift"), f(ref, "drag"), s=26, color=TEXT, zorder=5, label="Measured (Ladson 1988)")
    # a stalled section has several times the drag of the others and would press them flat
    near = lambda r: float(r["drag"]) < 0.03
    for name, rows, color in kinds:
        ax.plot(f(filter(near, rows), "lift"), f(filter(near, rows), "drag"), color=color, lw=2, marker="o", ms=6, label=name)
    ax.set_ylim(0, 0.03)
    off = [f"{r['points']} points, {float(r['angle_deg']):g}°: lift {float(r['lift']):.2f}, drag {float(r['drag']):.3f}" for r in runs if not near(r)]
    if off:
        ax.text(0.03, 0.95, "FluidCraft, outside the figure:\n" + "\n".join(off), transform=ax.transAxes, va="top", fontsize=8.5, color=TEXT)
    style(ax, "Drag", "Lift coefficient", "Drag coefficient")
    fig.tight_layout()
    fig.savefig(out / "naca0012.png")
    plt.close(fig)


if __name__ == "__main__":
    ahmed()
    simple_bodies()
    silsoe()
    section()
