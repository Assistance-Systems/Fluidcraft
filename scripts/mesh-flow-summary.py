# SPDX-License-Identifier: AGPL-3.0-or-later
"""Summarise the sphere solver CSV files in non-overlapping iteration windows.

    python3 scripts/mesh-flow-summary.py /path/to/run/*.csv > windows.csv
"""
import argparse
import csv
import math
import statistics
import sys
from pathlib import Path


def windows(path, width):
    """Reject missing iterations and non-finite samples before comparing meshes."""
    with path.open(newline="", encoding="utf8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"{path} contains no iterations")
    for index, row in enumerate(rows, start=1):
        if int(row["iteration"]) != index or not all(math.isfinite(float(x)) for x in row.values()):
            raise ValueError(f"invalid iteration {index} in {path}")
    for start in range(0, len(rows), width):
        group = rows[start:start + width]
        cd = [float(r["cd"]) for r in group]
        last = group[-1]
        stats = [
            statistics.fmean(cd), statistics.pstdev(cd), min(cd), max(cd), cd[-1],
            max(float(r["umax_over_U"]) for r in group),
            max(float(last[k]) for k in ("Ux", "Uy", "Uz")),
            float(last["p"]), float(last["continuity"]),
        ]
        yield [path.stem, start + 1, start + len(group), *(f"{x:.9g}" for x in stats)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--window", type=int, default=100)
    parser.add_argument("runs", nargs="+", type=Path)
    args = parser.parse_args()
    if args.window < 1:
        parser.error("window must be positive")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow([
        "run", "first", "last", "mean_cd", "sd_cd", "min_cd", "max_cd", "last_cd",
        "peak_umax_over_U", "last_max_velocity_residual", "last_p_residual", "last_continuity",
    ])
    for path in args.runs:
        writer.writerows(windows(path, args.window))


if __name__ == "__main__":
    main()
