import numpy as np, trimesh, sys, glob, os
sys.argv=['x']; import gen
C = gen.make_car()
def tm(T):
    m = trimesh.Trimesh(vertices=T.reshape(-1,3), faces=np.arange(len(T)*3).reshape(-1,3), process=False)
    m.merge_vertices(); return m
car = tm(C); print('car watertight', car.is_watertight, car.is_volume)
jobs = {'along_tear2_x245':('along_tear2',2.45),'across_box_x245':('across_box',2.45),'along_box_x245':('along_box',2.45),'across_wedge_x245':('across_wedge',2.45),
        'along_tear_x245':('along_tear',2.45),'across_tear_x245':('across_tear',2.45),'across_box_x300':('across_box',3.0),'across_box_x200':('across_box',2.0)}
for name,(kind,xc) in jobs.items():
    L = tm(gen.make_light(kind, xc)); 
    u = trimesh.boolean.union([car, L], engine='manifold')
    T = u.triangles
    cen = T.mean(1)
    zr = np.array([gen.roof_z(x) for x in cen[:,0]])
    is_light = (cen[:,2] > zr + 0.004) & (np.abs(cen[:,0]-xc) < 0.25) & (np.abs(cen[:,1]) < 0.25)
    print(name, 'watertight', u.is_watertight, 'vol', round(u.volume,4), 'light tris', int(is_light.sum()))
    gen.write(f'stl/u_{name}.stl', [('Body', T[~is_light]), ('Light', T[is_light])])
