# SPDX-License-Identifier: AGPL-3.0-or-later
"""Rank cells that repeatedly contain the largest local flow defects.

Pass the hotspots-*.csv files from FC_MESH_HOTSPOTS=1. Keep the matching
transient-*.csv beside each file. Cell IDs are local to one run. A high
Courant number or large flux defect locates a symptom, not its cause.
"""
import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path


def read(path):
    with path.open(newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def rank(path, count):
    if not path.name.startswith("hotspots-"):
        raise ValueError(f"expected hotspots-*.csv, got {path}")
    history = read(path.with_name(path.name.replace("hotspots-", "transient-", 1)))
    rows = read(path)
    if not history or len(rows) != 2 * len(history):
        raise ValueError(f"unmatched run lengths for {path}")
    groups = defaultdict(list)
    quantities = ("courant", "net_flux_dt_over_volume")
    for step, sample in enumerate(history, 1):
        if int(sample["step"]) != step or sample["converged"] not in ("true", "false"):
            raise ValueError(f"invalid step {step} in history for {path}")
        for j, name in enumerate(quantities):
            row = rows[2 * (step - 1) + j]
            ratio = row["min_last_to_core"]
            score = float(row["pressure_gradient_reciprocal"])
            if (int(row["step"]) != step or row["quantity"] != name
                    or row["converged"] != sample["converged"] or int(row["cell"]) < 0
                    or not all(math.isfinite(float(row[k])) for k in ("x", "y", "z", "value"))
                    or float(row["value"]) < 0 or not 0 <= score <= 1
                    or (ratio and not 0 < float(ratio) < math.inf)):
                raise ValueError(f"invalid {name} at step {step} in {path}")
            groups[name, int(row["cell"])].append(row)
    for name in quantities:
        def key(group):
            return (-len(group), -max(float(r["value"]) for r in group), int(group[0]["cell"]))

        entries = [g for (q, _), g in groups.items() if q == name]
        for group in sorted(entries, key=key)[:count]:
            peak = max(group, key=lambda r: float(r["value"]))
            capped = sum(r["converged"] == "false" for r in group)
            ratio = peak["min_last_to_core"]
            weak = "" if not ratio else str(float(ratio) < 0.2).lower()
            yield [str(path), name, peak["cell"], len(group), len(history), capped,
                   peak["step"], peak["value"], peak["x"], peak["y"], peak["z"],
                   ratio, weak, peak["pressure_gradient_reciprocal"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument("--top", type=int, default=5)
    args = parser.parse_args()
    if args.top < 1:
        parser.error("--top must be positive")
    try:
        result = [row for path in args.runs for row in rank(path, args.top)]
    except (OSError, KeyError, TypeError, ValueError) as error:
        parser.error(str(error))
    out = csv.writer(sys.stdout)
    out.writerow(["run", "quantity", "cell", "steps_at_max", "steps", "unconverged_at_max",
                  "peak_step", "peak", "x", "y", "z", "min_last_to_core", "weak",
                  "pressure_gradient_reciprocal"])
    out.writerows(result)


if __name__ == "__main__":
    main()
