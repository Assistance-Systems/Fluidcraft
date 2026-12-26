"""Print the validation tables (markdown) from results/validation.jsonl."""
import json
from pathlib import Path

rows = [json.loads(l) for l in Path("results/validation.jsonl").read_text().splitlines() if l.strip()]
latest = {}
for r in rows:
    # τ has come as 0.574999988 and as 0.575
    latest[(r["case"], tuple(sorted((k, round(v, 6) if isinstance(v, float) else v) for k, v in r["params"].items())))] = r
rows = sorted(latest.values(), key=lambda r: (r["case"], sorted(r["params"].items())))


def err(m):
    return f"{(m['value'] - m['reference']) / m['reference'] * 100:+.2f} %"


print("### Poiseuille\n")
print("| channel width (cells) | wall offset | profile shape error | dp/dx error | raw profile error |")
print("|---|---|---|---|---|")
for r in rows:
    if r["case"] != "poiseuille" or r["params"].get("gpu"):
        continue
    p, m = r["params"], r["metrics"]
    print(
        f"| {p['h_cells']:.0f} | {p['wall_offset']} | {m['shape_max_err']['value'] * 100:.4f} % "
        f"| {m['dpdx_rel_err']['value'] * 100:+.4f} % | {m['profile_max_err']['value'] * 100:.3f} % |"
    )

print("\n### Cylinder 2D-1 (Re = 20)\n")
print("| cells per D | τ | C_D | error | C_L | error | Δp | error |")
print("|---|---|---|---|---|---|---|---|")
for r in rows:
    if r["case"] != "cylinder_2d1" or r["params"].get("gpu") or r["params"].get("collision"):
        continue
    p, m = r["params"], r["metrics"]
    print(
        f"| {p['cells_per_D']:.0f} | {p['tau']:.3f} | {m['C_D']['value']:.4f} | {err(m['C_D'])} "
        f"| {m['C_L']['value']:.5f} | {err(m['C_L'])} | {m['delta_p']['value']:.4f} | {err(m['delta_p'])} |"
    )
print("| reference | | 5.5795 | | 0.010619 | | 0.11752 | |")

print("\n### Cylinder 2D-2 (Re = 100)\n")
print("| cells per D | lattice u_max | τ | max C_D | error | max C_L | error | St | error |")
print("|---|---|---|---|---|---|---|---|---|")
for r in rows:
    if not r["case"].startswith("cylinder_2d2"):
        continue
    p, m = r["params"], r["metrics"]
    print(
        f"| {p['cells_per_D']:.0f} | {p['u_max_lattice']} | {p['tau']:.3f} | {m['C_D_max']['value']:.4f} | {err(m['C_D_max'])} "
        f"| {m['C_L_max']['value']:.4f} | {err(m['C_L_max'])} | {m['Strouhal']['value']:.4f} | {err(m['Strouhal'])} |"
    )
print("| reference | | | 3.2200 | | 0.9859 | | 0.3019 | |")

print("\n### Sphere (Re = 100)\n")
print("| geometry | cells per D | inlet distance (D) | half-width (D) | τ | C_D | vs Schiller–Naumann |")
print("|---|---|---|---|---|---|---|")
for r in rows:
    if not r["case"].startswith("sphere") or r["params"].get("gpu"):
        continue
    p, m = r["params"], r["metrics"]
    geo = "STL mesh" if r["case"].endswith("stl") else "analytic"
    print(
        f"| {geo} | {p['cells_per_D']:.0f} | {p.get('upstream_D', 3)} | {p['half_width_D']} | {p['tau']:.3f} "
        f"| {m['C_D']['value']:.4f} | {err(m['C_D'])} |"
    )

print("\n### GPU\n")
print("| case | CPU | GPU |")
print("|---|---|---|")
cpu = {}
for r in rows:
    if r["params"].get("gpu"):
        continue
    cpu[(r["case"], tuple(sorted(r["params"].items())))] = r
for r in rows:
    if not r["params"].get("gpu"):
        continue
    p = dict(r["params"]); p.pop("gpu")
    c = cpu.get((r["case"], tuple(sorted(p.items()))))
    if not c:
        continue
    for k, m in r["metrics"].items():
        if k in ("C_D", "C_L", "delta_p", "shape_max_err", "dpdx_rel_err"):
            print(f"| {r['case']} ({p.get('cells_per_D', p.get('h_cells'))} cells) {k} | {c['metrics'][k]['value']:.6g} | {m['value']:.6g} |")

print("\n### Square\n")
print("| cells per side | span (D) | C_s | τ | mean C_D | error | St | error | rms C_L |")
print("|---|---|---|---|---|---|---|---|---|")
for r in rows:
    if r["case"] != "square_cylinder":
        continue
    p, m = r["params"], r["metrics"]
    print(f"| {p['cells_per_D']:.0f} | {p['span_D']} | {p['smagorinsky']} | {p['tau']:.5f} | {m['C_D_mean']['value']:.3f} | {err(m['C_D_mean'])} "
          f"| {m['Strouhal']['value']:.3f} | {err(m['Strouhal'])} | {m['C_L_rms']['value']:.2f} |")
print("| experiment (Lyn et al.) | | | | ≈ 2.1 | | 0.133 ± 0.004 | | |")
