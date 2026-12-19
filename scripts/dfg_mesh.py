"""Quadrilateral mesh for the DFG 2D-1 / 2D-2 cylinder benchmark (Schäfer & Turek 1996).

Channel 2.2 x 0.41, cylinder of diameter 0.1 centred at (0.2, 0.2). Patches: inlet, outlet,
walls, cylinder. `h` sets the target size before subdivision. The exported cylinder has
twice as many faces as the initial number of segments on the transfinite curve.
    python3 scripts/dfg_mesh.py 0.004 out.msh
"""
import sys
import gmsh

h = float(sys.argv[1]) if len(sys.argv) > 1 else 0.005
out = sys.argv[2] if len(sys.argv) > 2 else "dfg.msh"
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("dfg")
occ = gmsh.model.occ
rect = occ.addRectangle(0, 0, 0, 2.2, 0.41)
disk = occ.addDisk(0.2, 0.2, 0, 0.05, 0.05)
occ.cut([(2, rect)], [(2, disk)])
occ.synchronize()
names = {}
for dim, tag in gmsh.model.getEntities(1):
    x, y, _ = occ.getCenterOfMass(dim, tag)
    if abs(x) < 1e-9:
        names.setdefault("inlet", []).append(tag)
    elif abs(x - 2.2) < 1e-9:
        names.setdefault("outlet", []).append(tag)
    elif abs(y) < 1e-9 or abs(y - 0.41) < 1e-9:
        names.setdefault("walls", []).append(tag)
    else:
        names.setdefault("cylinder", []).append(tag)
for name, tags in names.items():
    gmsh.model.addPhysicalGroup(1, tags, name=name)
gmsh.model.addPhysicalGroup(2, [e[1] for e in gmsh.model.getEntities(2)], name="fluid")
# Size h at the cylinder, growing to 4h one diameter away and 8h far downstream.
f = gmsh.model.mesh.field
d = f.add("Distance")
f.setNumbers(d, "CurvesList", names["cylinder"])
f.setNumber(d, "Sampling", 200)
t = f.add("Threshold")
f.setNumber(t, "InField", d)
f.setNumber(t, "SizeMin", h)
f.setNumber(t, "SizeMax", 6 * h)
f.setNumber(t, "DistMin", 0.01)
f.setNumber(t, "DistMax", 0.4)
f.setAsBackgroundMesh(t)
# Structured layers of quadrilaterals on the cylinder (the 2D form of prism layers): uniform
# spacing along the surface, which keeps the surface forces free of mesh noise.
bl = f.add("BoundaryLayer")
f.setNumbers(bl, "CurvesList", names["cylinder"])
f.setNumber(bl, "Size", h / 3)
f.setNumber(bl, "Ratio", 1.2)
f.setNumber(bl, "Thickness", 4 * h)
f.setNumber(bl, "Quads", 1)
f.setAsBoundaryLayer(bl)
# Gmsh takes a node count here. With h=0.01, 31 nodes give 30 segments and 60 final faces.
gmsh.model.mesh.setTransfiniteCurve(names["cylinder"][0], int(3.14159 * 0.1 / h))
gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
gmsh.option.setNumber("Mesh.Algorithm", 8)
gmsh.option.setNumber("Mesh.RecombineAll", 1)
gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 1)
gmsh.model.mesh.generate(2)
gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
gmsh.write(out)
gmsh.finalize()
