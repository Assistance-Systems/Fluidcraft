# Lid-driven cavity, Re = 100 (`fv-cavity-re100`)

Full write-up: [VALIDATION.md, SIMPLEC](../../VALIDATION.md#finite-volume-solver-laminar-flow-with-simplec).

* **Reference:** Ghia, Ghia & Shin (1982), Table I, u on the vertical centreline (numerical
  benchmark, quoted to about 1 %). Values in reference.csv typed in from the published table.
* **Set-up:** unit square, lid speed 1, ν = 0.01; 64 × 64 quadrilaterals, 48 × 48 polygons,
  48 × 48 triangles; pressure pinned in one cell.
* **Result:** largest deviation 0.0045 (quads), 0.0042 (polygons) and 0.0044 (triangles; 0.0199 up to
  0.14.0), within Ghia's own accuracy.

`cargo xtask validate fv-cavity-re100`.
