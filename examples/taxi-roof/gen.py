"""Generic EV-like car + taxi roof lights as ASCII STL (metres; x = flow, y = side, z = up).
Everything is a loft along x: ring of a superellipse section with top(x), bottom(x), half-width(x)."""
import numpy as np, sys, os

def spow(a, p): return np.sign(a) * np.abs(a) ** p

def loft(xs, top, bot, hw, n_sec=3.0, tumble=0.0, nring=96, cap=True):
    t = np.linspace(0, 2*np.pi, nring, endpoint=False)
    c, s = np.cos(t), np.sin(t)
    V = []
    for i, x in enumerate(xs):
        zt, zb, w = top[i], bot[i], hw[i]
        zm, h = 0.5*(zt+zb), 0.5*(zt-zb)
        z = zm + h*spow(s, 2/n_sec)
        u = (z-zb)/max(zt-zb, 1e-9)
        y = w*(1 - tumble*u**2)*spow(c, 2/n_sec)
        V.append(np.stack([np.full(nring, x), y, z], 1))
    V = np.array(V)  # (nx, nring, 3)
    tris = []
    nx = len(xs)
    for i in range(nx-1):
        for j in range(nring):
            j2 = (j+1) % nring
            a, b, c2, d = V[i, j], V[i, j2], V[i+1, j2], V[i+1, j]
            tris.append((a, d, c2)); tris.append((a, c2, b))
    if cap:
        for i, rev in ((0, False), (nx-1, True)):
            ctr = V[i].mean(0)
            for j in range(nring):
                j2 = (j+1) % nring
                tris.append((ctr, V[i, j2], V[i, j]) if rev else (ctr, V[i, j], V[i, j2]))
    T = np.array(tris)
    # orient outwards: signed volume
    vol = np.einsum('ij,ij->i', T[:, 0], np.cross(T[:, 1], T[:, 2])).sum()/6
    if vol < 0: T = T[:, ::-1, :]
    return T

def car(L=4.7, W=1.85, Hroof=1.45, nx=150):
    s = 0.5 - 0.5*np.cos(np.linspace(0, np.pi, nx))        # dense at ends
    x = s*L
    kx = [0, .25, .6, 1.0, 1.5, 2.0, 2.35, 3.0, 3.5, 4.0, 4.4, 4.7]
    kz = [.50, .66, .78, .86, .95, 1.30, Hroof, Hroof, 1.33, 1.05, .92, .88]
    top = np.interp(x, kx, kz)
    k = np.ones(9)/9
    for _ in range(3):
        top = np.convolve(np.pad(top, 4, mode='edge'), k, 'valid')
    bot = np.interp(x, [0, .5, 4.0, 4.7], [.25, 0.0, 0.0, .32])
    half = W/2*np.clip(np.interp(x, [0, .3, 1.0, 3.8, 4.7], [.40, .80, 1.0, 1.0, .82]), 0, 1)
    # nose and tail slightly closed
    return x, top, bot, half

def make_car():
    x, top, bot, half = car()
    return loft(x, top, bot, half, n_sec=3.2, tumble=0.22, nring=72)

def roof_z(xc):
    x, top, bot, half = car()
    return float(np.interp(xc, x, top))

def make_light(kind, xc, sink=0.012):
    zr = roof_z(xc)
    specs = {   # L (x), half-width (y), H, profile
      'across_box':   (0.15, 0.20, 0.16, 'box'),
      'along_box':    (0.40, 0.075, 0.16, 'box'),
      'across_wedge': (0.15, 0.20, 0.10, 'wedge'),
      'along_tear':   (0.40, 0.075, 0.13, 'tear'),
      'across_tear':  (0.15, 0.20, 0.10, 'tear'),
      'along_tear2':  (0.40, 0.075, 0.14, 'tear2'),
    }
    L, hw0, H, prof = specs[kind]
    n = 60
    s = 0.5 - 0.5*np.cos(np.linspace(0, np.pi, n))
    if prof == 'box':
        top = H*np.clip(1-np.abs(2*s-1)**10, 1e-4, 1)**0.25
        w = hw0*np.clip(1-np.abs(2*s-1)**10, 1e-4, 1)**0.25
    elif prof == 'wedge':
        top = H*np.clip(np.interp(s, [0, .02, .45, .85, 1], [.15, .45, 1, 1, .7]), .05, 1)
        top = top*np.clip(1-np.abs(2*s-1)**12, 1e-3, 1)**0.2
        w = hw0*np.clip(1-np.abs(2*s-1)**10, 1e-4, 1)**0.25
    elif prof == 'tear2':  # blunter tail: stays 55 % high and 70 % wide at the end
        nose = np.sqrt(np.clip(1-((0.3-s)/0.3)**2, 0, 1))
        top = H*np.where(s < 0.3, nose, np.interp(s, [0.3, 1.0], [1.0, 0.55]))
        top = np.maximum(top, 1e-3)
        w = hw0*np.where(s < 0.3, nose**0.9, np.interp(s, [0.3, 1.0], [1.0, 0.7]))
        w = np.maximum(w, 1e-3)
    else:  # teardrop: round nose, long taper, blunt tail
        nose = np.sqrt(np.clip(1-((0.28-s)/0.28)**2, 0, 1))
        tail = np.clip((1-(s-0.28)/0.72), 0, 1)**1.4*0.78 + 0.22*(s > 0.28)
        top = H*np.where(s < 0.28, nose, np.maximum(tail, .22))
        top = np.maximum(top, 1e-3)
        w = hw0*np.where(s < 0.28, nose**0.9, np.interp(s, [.28, 1], [1, .45]))
        w = np.maximum(w, 1e-3)
    xs = xc - L/2 + s*L
    T = loft(xs, top - sink, np.full(n, -sink), w, n_sec=4.0, nring=48)
    T = T.copy(); T[:, :, 2] += zr
    return T

def write(path, solids):
    import struct
    with open(path, 'wb') as f:
        # one binary STL with several solids is not possible: write ASCII-free names via 80-byte header only
        pass
    with open(path, 'w') as f:
        for name, T in solids:
            f.write(f'solid {name}\n')
            for t in T:
                nrm = np.cross(t[1]-t[0], t[2]-t[0]); m = np.linalg.norm(nrm)
                nrm = nrm/m if m > 0 else nrm
                f.write(f' facet normal {nrm[0]:.6g} {nrm[1]:.6g} {nrm[2]:.6g}\n  outer loop\n')
                for v in t: f.write(f'   vertex {v[0]:.6g} {v[1]:.6g} {v[2]:.6g}\n')
                f.write('  endloop\n endfacet\n')
            f.write(f'endsolid {name}\n')

def check(T, name):
    from collections import Counter
    E = Counter()
    q = lambda v: tuple(np.round(v, 5))
    for t in T:
        for i in range(3):
            a, b = q(t[i]), q(t[(i+1) % 3])
            E[(a, b)] += 1
    bad = sum(1 for (a, b), n in E.items() if E.get((b, a), 0) != n)
    vol = np.einsum('ij,ij->i', T[:, 0], np.cross(T[:, 1], T[:, 2])).sum()/6
    print(f'{name}: {len(T)} tris, unmatched edges {bad}, volume {vol:.4f}')

if __name__ == '__main__':
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    C = make_car(); check(C, 'car')
    write(f'{out}/car_only.stl', [('Body', C)])
    for kind in ['across_box', 'along_box', 'across_wedge', 'along_tear', 'across_tear']:
        for xc in ([2.45] if kind != 'across_box' else [2.45, 2.0, 3.0]):
            Lt = make_light(kind, xc); check(Lt, f'{kind}@{xc}')
            write(f'{out}/car_{kind}_x{int(xc*100)}.stl', [('Body', C), ('Light', Lt)])
    xs, top, bot, hw = car()
    print('car box', C.reshape(-1, 3).min(0), C.reshape(-1, 3).max(0), 'roof at 2.45', roof_z(2.45))
