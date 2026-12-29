# Taxi roof light: drag with and without

A generic EV-like car (4.7 m, 1.85 m wide, 1.45 m high, no wheels, 15 cm above a moving road) at
30 m/s with a taxi roof light that fits the Norwegian limit (at most 400 x 150 x 200 mm):
across the roof, across and low, lengthwise, lengthwise as a drop. `gen.py` and `union.py`
(python3 with numpy, trimesh and manifold3d) make the STL files in `stl/`, which are kept here
gzipped; the light and the roof are one closed surface, with the light's own surface named `Light`.

`run_all.sh` runs the five cases (steady k-omega SST, wall functions) with the example
`api/examples/taxi_roof.rs`; `res.py` reads the drag from `runs/*/reports.json`.
The first, coarse round (0.5 M cells, 6 cm on the car, 3 cm on the light) gave 205 N without light,
+17 % across, +10 % low across, -8 % lengthwise, -1 % drop; differences under 4 % are noise there.
The light needs `SAFE=1` (momentum and turbulence under-relaxation 0.5, pressure 0.25, 150 first
iterations with limited convection gradient); the default settings diverged next to the small cells.
