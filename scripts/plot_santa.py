#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Pictures of the santa example (fv/examples/santa.rs): Mach number, temperature and
numerical schlieren on the symmetry plane, and the temperature on Rudolph's head.

    python3 scripts/plot_santa.py <out folder> [mach]

Needs numpy and matplotlib. Writes PNG files next to the CSV files.
"""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

csv.field_size_limit(10**9)


def read(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            pts = np.array(r["points"].split(), dtype=float).reshape(-1, 3)
            rows.append((r["patch"], float(r["mach"]), float(r["temperature_C"]), float(r["pressure_Pa"]), float(r["schlieren"]), pts))
    return rows


def plane(rows, out, mach):
    polys = [p[:, [0, 2]] for (_, _, _, _, _, p) in rows]
    fields = {
        "mach": (np.array([r[1] for r in rows]), "Mach number", "turbo", None),
        "temperature": (np.array([r[2] for r in rows]), "Temperature (°C)", "inferno", None),
        "schlieren": (np.log10(np.maximum(np.array([r[4] for r in rows]), 1e-3)), "Numerical schlieren, log₁₀ |∇ρ| (kg/m⁴)", "Greys", None),
    }
    for key, (v, label, cmap, _) in fields.items():
        fig, ax = plt.subplots(figsize=(14, 6.2), dpi=150)
        ax.set_facecolor("#1d2433")
        lo, hi = np.percentile(v, 0.5), np.percentile(v, 99.8)
        if key == "schlieren":
            lo, hi = np.percentile(v, 30), np.percentile(v, 99.5)
        pc = PolyCollection(polys, array=v, cmap=cmap, edgecolors="face", linewidths=0.2)
        pc.set_clim(lo, hi)
        ax.add_collection(pc)
        ax.set_xlim(-7.7, 2.45)
        ax.set_ylim(-1.5, 4.2)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m), flight direction →")
        ax.set_ylabel("z (m)")
        ax.set_title(f"Santa's sleigh and Rudolph at Mach {mach}: {label.split(',')[0].lower()} on the centre plane")
        fig.colorbar(pc, ax=ax, label=label, shrink=0.8)
        fig.tight_layout()
        fig.savefig(out / f"santa_{key}.png")
        plt.close(fig)


def free_stream_t0(rows):
    """Total temperature of the free stream, °C, from the most upstream cell (air, γ = 1.4):
    the hottest the air can get anywhere in a steady flow."""
    r = max(rows, key=lambda r: r[5][:, 0].mean())
    return (r[2] + 273.15) * (1 + 0.2 * r[1] ** 2) - 273.15


def head(rows, out, mach, t0):
    # Rudolph's head and the nose, coloured by the temperature next to the wall, on a scale
    # that ends at the free stream's total temperature
    sel = [r for r in rows if r[0] in ("Rudolph", "Nose") and r[5][:, 0].mean() > 0.55]
    polys = [r[5] for r in sel]
    t = np.array([r[2] for r in sel])
    nose = max(r[2] for r in sel if r[0] == "Nose")
    fig = plt.figure(figsize=(9, 7), dpi=150)
    ax = fig.add_subplot(projection="3d")
    norm = matplotlib.colors.Normalize(vmin=np.percentile(t, 1), vmax=t0)
    cols = plt.get_cmap("inferno")(norm(t))
    pc = Poly3DCollection(polys, facecolors=cols, edgecolors="none")
    ax.add_collection3d(pc)
    ax.set_xlim(0.55, 1.3)
    ax.set_ylim(0.0, 0.4)
    ax.set_zlim(1.3, 2.4)
    ax.set_box_aspect((0.75, 0.4, 1.1))
    ax.view_init(elev=15, azim=-60)
    ax.set_axis_off()
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap="inferno")
    fig.colorbar(sm, ax=ax, label="Air temperature at the surface (°C)", shrink=0.7)
    ax.set_title(f"Rudolph at Mach {mach}: {nose:.0f} °C at the nose (red glow from 525 °C)")
    fig.savefig(out / "santa_nose.png")
    plt.close(fig)


def main():
    out = Path(sys.argv[1])
    mach = sys.argv[2] if len(sys.argv) > 2 else "3.5"
    sym = read(out / "symmetry.csv")
    plane(sym, out, mach)
    head(read(out / "surface.csv"), out, mach, free_stream_t0(sym))


if __name__ == "__main__":
    main()
