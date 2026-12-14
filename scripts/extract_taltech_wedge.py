"""Reference data for validation/vof-taltech-wedge from the TalTech wedge slamming dataset
(doi 10.48726/j0mys-2dr75, CC BY 4.0): unpack "Wedge Slamming Experiments.7z" and pass its folder.

Usage: python3 scripts/extract_taltech_wedge.py <dataset folder>   (needs: pip install mat-io)

Writes, per symmetric run (m1, m2; drop height H in cm):
  reference.csv              peak pressure per sensor (kPa) from PressurePeakData_m1/_m2
  run_<m>_H<HHH>.csv         t from impact (s), drop speed (m/s, down positive, IMU), and the
                             pressure of P1..P8 on the stiffened (S) and unstiffened (U) side (kPa),
                             every 0.1 ms from 2 ms before to 60 ms after impact
Impact: the IMU's first sample above +1 g, three samples back (1 kHz); each pressure recorder is
aligned on its own, at the first sample where P1 (S or U) exceeds 1 kPa, which is the keel
reaching the water plus the time the wetted width takes to reach P1 (Wagner, taken from the speed).
"""
import math
import sys
from pathlib import Path

import matio
import numpy as np

root = Path(sys.argv[1])
out = Path("validation/vof-taltech-wedge")
beta_p1 = math.radians(27.0)  # P1-P4 on section A-A (27 deg), P5-P8 on B-B (23.5 deg)
s_p1 = 0.0833  # first sensor, along the bottom from the keel

rows = ["mass,H_cm," + ",".join(f"P{i}_{s}" for s in "SU" for i in range(1, 9))]
for m, mass in (("m1", 55.0), ("m2", 82.5)):
    pk = matio.load_from_mat(root / "Symmetric" / m / f"PressurePeakData_{m}.mat")
    s, u = pk["Pressure_stiffened"], pk["Pressure_unstiffened"]
    for k in range(len(s)):
        vals = [s[f"P{i}_S"][k] for i in range(1, 9)] + [u[f"P{i}_U"][k] for i in range(1, 9)]
        rows.append(f"{mass},{round(100 * s.InitialHeight[k])}," + ",".join(f"{v:.2f}" for v in vals))
(out / "reference.csv").write_text("# Peak pressures (kPa), TalTech wedge slamming dataset, PressurePeakData_m1/_m2\n" + "\n".join(rows) + "\n")

grid = np.arange(-0.002, 0.0600001, 1e-4)
for f in sorted((root / "Symmetric").glob("m*/H*_m*.mat")):
    d = matio.load_from_mat(f)
    mo = d["Motion"]
    i = max(0, int(np.argmax(mo.A.values > 1.0)) - 3)
    t0 = mo.time.values[i]
    v0 = -mo.V.values[i]
    if v0 < 0.5:  # IMU did not record the fall
        print("skip", f.name, "(no free fall in the IMU record)")
        continue
    speed = -np.interp(t0 + grid, mo.time.values, mo.V.values)
    cols = {"t": grid, "speed": speed}
    # Wagner: wetted half width c = (pi/2) V t / tan(beta) reaches P1 (x = s cos beta) at
    t_p1 = 2 * s_p1 * math.cos(beta_p1) * math.tan(beta_p1) / (math.pi * v0)
    for side, key, tkey in (("S", "Pressure_S", "timeP_S"), ("U", "Pressure_U", "timeP_U")):
        p = d[key]
        t = p[tkey].values
        j = int(np.argmax(p[f"P1_{side}"].values > 1.0))
        ts = t[j] - t_p1
        for n in range(1, 9):
            cols[f"P{n}_{side}"] = np.interp(ts + grid, t, p[f"P{n}_{side}"].values)
    name = f"run_{f.stem.split('_')[1]}_{f.stem.split('_')[0]}.csv"
    head = ",".join(cols)
    data = np.column_stack(list(cols.values()))
    np.savetxt(out / name, data, delimiter=",", header=head, comments="", fmt="%.5g")
    print(name, f"V0 {v0:.3f} m/s")
