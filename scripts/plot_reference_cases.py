"""Comparison plots for the free-surface reference cases (dam break, wedge drop, TalTech wedge,
KCS in waves) from the histories the validation tests write with VOF_WRITE=results/<case>.

Usage: python3 scripts/plot_reference_cases.py   (run from the repository root)

Each plot shows the reference data as black markers and the computed grids as lines, finest
grid darkest. A case whose CSV files are missing is skipped.
"""
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

TEXT = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"
SHADES = ["#9cc3ef", "#5b9be6", "#1f5fb0", "#0b3570"]

res = Path("results")
val = Path("validation")


def read(path):
    rows = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
    head = rows[0].split(",")
    data = {h: [] for h in head}
    for r in csv.reader(rows[1:]):
        for h, v in zip(head, r):
            data[h].append(float(v))
    return data


def style(ax, title, xlabel, ylabel):
    ax.set_title(title, loc="left", fontsize=10.5, color=TEXT)
    ax.set_xlabel(xlabel, fontsize=9, color=MUTED)
    ax.set_ylabel(ylabel, fontsize=9, color=MUTED)
    ax.grid(color=GRID, lw=0.8)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")


def grids(folder, prefix):
    files = sorted(folder.glob(prefix + "*.csv"), key=lambda p: int("".join(c for c in p.stem.split("_n")[-1] if c.isdigit())))
    return [(int("".join(c for c in p.stem.split("_n")[-1] if c.isdigit())), p) for p in files]


def shade(i, n):
    return SHADES[min(len(SHADES) - 1, i + max(0, len(SHADES) - 1 - n))]


def dam_break():
    folder = res / "dam-break"
    fronts = grids(folder, "dam_break_front_n")
    heights = grids(folder, "dam_break_height_n")
    if not fronts:
        return
    ref = read(val / "vof-dam-break" / "reference.csv")
    href = read(val / "vof-dam-break" / "reference_height.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), dpi=150)
    ax = axes[0]
    for i, (n, p) in enumerate(fronts):
        d = read(p)
        ax.plot(d["T_shifted"], d["Z"], color=shade(i, len(fronts)), lw=1.8, label=f"FluidCraft, {n} cells per a")
    ax.scatter(ref["T"], ref["Z"], s=22, color=TEXT, zorder=5, label="Martin & Moyce (1952), Table 2")
    ax.set_xlim(0, max(ref["T"]) * 1.05)
    ax.set_ylim(1, max(ref["Z"]) * 1.08)
    ax.legend(frameon=False, fontsize=8.5)
    style(ax, "Surge front", "T = t √(2g/a)  (shifted to Z = 1.44 at T = 1.19)", "Z = x / a")
    ax = axes[1]
    # Align the computed start with the record at H = 0.67, as the test does.
    t67 = href["tau"][href["H"].index(0.67)]
    for i, (n, p) in enumerate(heights):
        d = read(p)
        tc = next(
            d["tau"][k] + (d["tau"][k + 1] - d["tau"][k]) * (d["H"][k] - 0.67) / (d["H"][k] - d["H"][k + 1])
            for k in range(len(d["H"]) - 1)
            if d["H"][k] >= 0.67 > d["H"][k + 1]
        )
        ax.plot([t + t67 - tc for t in d["tau"]], d["H"], color=shade(i, len(heights)), lw=1.8, label=f"FluidCraft, {n} cells per a")
    ax.scatter(href["tau"], href["H"], s=22, color=TEXT, zorder=5, label="Martin & Moyce (1952), Table 6")
    ax.set_xlim(0, 7.6)
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, fontsize=8.5)
    style(ax, "Residual column height at the wall", "τ = t √(g/a)  (aligned at H = 0.67)", "H = h / (2a)")
    fig.suptitle("Dam break, n² = 2: FluidCraft against Martin & Moyce (1952)", x=0.01, ha="left", fontsize=11.5, color=TEXT)
    fig.tight_layout()
    fig.savefig(folder / "dam_break.png", facecolor="white")
    print("wrote", folder / "dam_break.png")


def wedge_drop():
    folder = res / "wedge-drop"
    runs = grids(folder, "wedge_drop_n")
    if not runs:
        return
    ref = read(val / "vof-wedge-drop" / "reference.csv")
    vel = read(val / "vof-wedge-drop" / "velocity.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), dpi=150, gridspec_kw={"width_ratios": [2, 1]})
    ax = axes[0]
    for i, (n, p) in enumerate(runs):
        d = read(p)
        # 0.25 ms running mean, as in the comparison (VOF slamming forces carry cell noise).
        t, f = d["t"], d["force"]
        sm = []
        j0 = 0
        for k in range(len(t)):
            while t[j0] < t[k] - 1.25e-4:
                j0 += 1
            j1 = k
            while j1 + 1 < len(t) and t[j1 + 1] <= t[k] + 1.25e-4:
                j1 += 1
            sm.append(sum(f[j0 : j1 + 1]) / (j1 + 1 - j0))
        ax.plot([1e3 * x for x in t], f, color=shade(i, len(runs)), lw=0.5, alpha=0.35)
        ax.plot([1e3 * x for x in t], sm, color=shade(i, len(runs)), lw=1.8, label=f"FluidCraft, {n} cells along the wedge")
    ax.plot([1e3 * x for x in ref["t"]], ref["force"], color=TEXT, lw=0, marker="o", ms=3.5, label="Drop test, Zhao et al. (1996)")
    ax.legend(frameon=False, fontsize=8.5)
    ax.set_xlim(0, 25)
    ax.set_ylim(0, 2.25 * max(ref["force"]))
    style(ax, "Vertical force on the 0.2 m measuring section", "time after the keel touches the water (ms)", "force (N)")
    ax = axes[1]
    ax.plot([1e3 * x for x in vel["t"]], vel["velocity"], color=TEXT, lw=0, marker="o", ms=3.5)
    ax.set_xlim(0, 25)
    ax.set_ylim(4.5, 6.5)
    style(ax, "Measured drop speed (prescribed)", "time (ms)", "speed (m/s)")
    fig.suptitle("Wedge drop test, 30° deadrise, 6.15 m/s: FluidCraft (moving mesh) against MARINTEK measurements", x=0.01, ha="left", fontsize=11.5, color=TEXT)
    fig.tight_layout()
    fig.savefig(folder / "wedge_drop.png", facecolor="white")
    print("wrote", folder / "wedge_drop.png")


def smooth(t, f, h=1.25e-4):
    out = []
    j0 = j1 = 0
    total = 0.0
    for k in range(len(t)):
        while j1 < len(t) and t[j1] <= t[k] + h:
            total += f[j1]
            j1 += 1
        while t[j0] < t[k] - h:
            total -= f[j0]
            j0 += 1
        out.append(total / (j1 - j0))
    return t, out


def taltech_wedge():
    folder = res / "taltech-wedge"
    run = val / "vof-taltech-wedge" / "run_m1_H100.csv"
    if not (folder / "section_m1_H100_b270_n80.csv").exists():
        return
    m = read(run)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), dpi=150)
    colors = ["#1f5fb0", "#c2410c", "#15803d", "#7c3aed"]
    for ax, (b, first, title) in zip(axes[:2], [(270, 1, "Section A-A, 27° deadrise"), (235, 5, "Section B-B, 23.5° deadrise")]):
        c = read(folder / f"section_m1_H100_b{b}_n80.csv")
        for k in range(4):
            name = f"P{first + k}"
            tt, pp = smooth(c["t"], c[f"p{k + 1}"])
            keep = [i for i, x in enumerate(tt) if x > 1e-3]
            ax.plot([1e3 * tt[i] for i in keep], [pp[i] for i in keep], color=colors[k], lw=1.1, alpha=0.8)
            mean = [0.5 * (a + b) for a, b in zip(m[name + "_S"], m[name + "_U"])]
            ax.plot([1e3 * t for t in m["t"]], mean, color=colors[k], lw=2.2, ls="--", label=f"{name}, {83.3 * (k + 1):.0f} mm from the keel")
        ax.set_xlim(0, 50)
        ax.set_ylim(-5, 90)
        ax.legend(frameon=False, fontsize=8)
        style(ax, title, "time after impact (ms)", "pressure (kPa)")
    ax = axes[2]
    t, v = m["t"], m["speed"]
    acc = [-(v[i + 1] - v[i - 1]) / (t[i + 1] - t[i - 1]) for i in range(1, len(t) - 1)]
    ax.plot([1e3 * x for x in t[1:-1]], [55.0 * (9.81 + a) / 1e3 for a in acc], color=TEXT, lw=1.8, label="Measured, m (a + g) from the IMU")
    strip = folder / "strip_m1_H100_n60.csv"
    if strip.exists():
        st = read(strip)
        ts, fs = smooth(st["t"], st["total"])
        tt = [1e3 * x for x in ts if x > 1e-3]
        ff = [f / 1e3 for x, f in zip(ts, fs) if x > 1e-3]
        ax.plot(tt, ff, color=SHADES[2], lw=1.8, label="FluidCraft, 2D strips at 20°, 25°, 30°")
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 30)
    ax.legend(frameon=False, fontsize=8)
    style(ax, "Vertical force on the whole wedge", "time after impact (ms)", "force (kN)")
    fig.suptitle("TalTech wedge, 55 kg, 1 m drop: 2D sections (FluidCraft, 80 cells, thin, 0.25 ms mean) against the measured pressures (dashed, mean of both bottoms)", x=0.01, ha="left", fontsize=11, color=TEXT)
    fig.tight_layout()
    fig.savefig(folder / "taltech_wedge.png", facecolor="white")
    print("wrote", folder / "taltech_wedge.png")


def taltech_wedge_3d():
    folder = res / "taltech-wedge" / "3d"
    if not (folder / "prescribed_h12.5.csv").exists():
        return
    m = read(val / "vof-taltech-wedge" / "run_m1_H100.csv")
    pre = read(folder / "prescribed_h12.5.csv")
    free = read(folder / "free55_h12.5.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), dpi=150)
    colors = ["#1f5fb0", "#c2410c", "#15803d", "#7c3aed"]
    ax = axes[0]
    for k, name in enumerate(["P1", "P2", "P5", "P6"]):
        tt, pp = smooth(pre["t"], pre[name], 2.5e-4)
        keep = [i for i, x in enumerate(tt) if 1e-3 < x < 0.0299]
        ax.plot([1e3 * tt[i] for i in keep], [pp[i] for i in keep], color=colors[k], lw=1.2)
        mean = [0.5 * (a + b) for a, b in zip(m[name + "_S"], m[name + "_U"])]
        ax.plot([1e3 * t for t in m["t"]], mean, color=colors[k], lw=2.0, ls="--", label=name)
    ax.set_xlim(0, 30)
    ax.set_ylim(-5, 80)
    ax.legend(frameon=False, fontsize=8)
    style(ax, "Pressure next to the keel, measured speed", "time after impact (ms)", "pressure (kPa)")
    ax = axes[1]
    t, v = m["t"], m["speed"]
    acc = [-(v[i + 1] - v[i - 1]) / (t[i + 1] - t[i - 1]) for i in range(1, len(t) - 1)]
    tm = [1e3 * x for x in t[1:-1]]
    ax.plot(tm, [55.0 * (9.81 + a) / 1e3 for a in acc], color=TEXT, lw=1.6, label="Measured, 55 kg × (a + g)")
    ax.plot(tm, [81.6 * (9.81 + a) / 1e3 for a in acc], color=MUTED, lw=1.6, ls="--", label="Measured, 81.6 kg × (a + g)")
    for c, label, col in [(pre, "3D, measured speed", SHADES[2]), (free, "3D, free fall 55 kg", "#c2410c")]:
        tt, ff = smooth(c["t"], c["Fz"], 2.5e-4)
        keep = [i for i, x in enumerate(tt) if 1e-3 < x < 0.0299]
        ax.plot([1e3 * tt[i] for i in keep], [ff[i] / 1e3 for i in keep], color=col, lw=1.6, label=label)
    ax.set_xlim(0, 30)
    ax.set_ylim(0, 16)
    ax.legend(frameon=False, fontsize=8)
    style(ax, "Vertical force on the whole wedge", "time after impact (ms)", "force (kN)")
    ax = axes[2]
    ax.plot([1e3 * x for x in t], v, color=TEXT, lw=1.6, label="Measured (IMU)")
    keep = [i for i, x in enumerate(free["t"]) if 0 < x < 0.0299]
    ax.plot([1e3 * free["t"][i] for i in keep], [free["speed"][i] for i in keep], color="#c2410c", lw=1.6, label="3D, free fall 55 kg")
    ax.set_xlim(0, 30)
    ax.legend(frameon=False, fontsize=8)
    style(ax, "Drop speed", "time after impact (ms)", "speed (m/s)")
    fig.suptitle("TalTech wedge, 55 kg, 1 m drop: 3D on 12.5 mm cells (0.25 ms mean) against the drop test (dashed: mean of both bottoms)", x=0.01, ha="left", fontsize=11, color=TEXT)
    fig.tight_layout()
    fig.savefig(folder / "taltech_wedge_3d.png", facecolor="white")
    print("wrote", folder / "taltech_wedge_3d.png")


dam_break()
wedge_drop()
taltech_wedge()
taltech_wedge_3d()
