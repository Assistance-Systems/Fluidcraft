"""Generate the small Gmsh meshes used by the fluidcraft-mesh tests.

Needs the gmsh Python module (pip install gmsh). Run from the repository root:
    python3 scripts/make_test_meshes.py
"""
import gmsh

OUT = "mesh/tests/data/"


def box_tets():
    """Unit cube, tetrahedra, named sides. Format 4.1."""
    gmsh.model.add("box")
    gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
    gmsh.model.occ.synchronize()
    names = {}
    for dim, tag in gmsh.model.getEntities(2):
        x, y, z = gmsh.model.occ.getCenterOfMass(dim, tag)
        if abs(x) < 1e-9:
            names.setdefault("inlet", []).append(tag)
        elif abs(x - 1) < 1e-9:
            names.setdefault("outlet", []).append(tag)
        else:
            names.setdefault("walls", []).append(tag)
    for name, tags in names.items():
        gmsh.model.addPhysicalGroup(2, tags, name=name)
    gmsh.model.addPhysicalGroup(3, [1], name="fluid")
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.25)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.write(OUT + "box_tets_v41.msh")
    gmsh.model.remove()


def channel_2d():
    """2D channel with a cylinder, mixed triangles and quads. Format 2.2."""
    gmsh.model.add("channel")
    occ = gmsh.model.occ
    rect = occ.addRectangle(0, 0, 0, 2.2, 0.41)
    disk = occ.addDisk(0.2, 0.2, 0, 0.05, 0.05)
    occ.cut([(2, rect)], [(2, disk)])
    occ.synchronize()
    groups = {}
    for dim, tag in gmsh.model.getEntities(1):
        x, y, z = occ.getCenterOfMass(dim, tag)
        if abs(x) < 1e-9:
            groups.setdefault("inlet", []).append(tag)
        elif abs(x - 2.2) < 1e-9:
            groups.setdefault("outlet", []).append(tag)
        elif abs(y) < 1e-9 or abs(y - 0.41) < 1e-9:
            groups.setdefault("wall", []).append(tag)
        else:
            groups.setdefault("cylinder", []).append(tag)
    for name, tags in groups.items():
        gmsh.model.addPhysicalGroup(1, tags, name=name)
    surf = [t for _, t in gmsh.model.getEntities(2)]
    gmsh.model.addPhysicalGroup(2, surf, name="fluid")
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.08)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.02)
    gmsh.option.setNumber("Mesh.RecombineAll", 1)
    gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 0)
    gmsh.model.mesh.generate(2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(OUT + "channel_2d_v22.msh")
    gmsh.model.remove()


def hybrid():
    """Prisms (extruded triangles) on top of hexahedra (extruded quads): mixed cell shapes. Format 4.1."""
    gmsh.model.add("hybrid")
    geo = gmsh.model.geo
    p = [geo.addPoint(x, y, 0, 0.25) for x, y in [(0, 0), (1, 0), (1, 1), (0, 1)]]
    l = [geo.addLine(p[i], p[(i + 1) % 4]) for i in range(4)]
    s = geo.addPlaneSurface([geo.addCurveLoop(l)])
    lower = geo.extrude([(2, s)], 0, 0, 0.5, [2], recombine=True)
    geo.synchronize()
    gmsh.model.mesh.setRecombine(2, s)
    top = lower[0][1]
    upper = geo.extrude([(2, top)], 0, 0, 0.5, [2], recombine=True)
    geo.synchronize()
    # Triangles in the upper layer -> prisms: un-recombine the shared surface's copy above.
    gmsh.model.mesh.setRecombine(2, upper[0][1], 0)
    bottom_tags = [s]
    top_tags = [upper[0][1]]
    side = [t for d, t in lower[2:] + upper[2:] if d == 2]
    gmsh.model.addPhysicalGroup(2, bottom_tags, name="floor_wall")
    gmsh.model.addPhysicalGroup(2, top_tags, name="top")
    gmsh.model.addPhysicalGroup(2, side, name="sides")
    gmsh.model.addPhysicalGroup(3, [lower[1][1], upper[1][1]], name="fluid")
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.write(OUT + "hybrid_v41.msh")
    gmsh.model.remove()


gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
box_tets()
channel_2d()
hybrid()
gmsh.finalize()
