"""Capacitances between the nets of a drawn pixel, from Laplace's equation in the layer stack.

Finite volumes on the 0.5 um raster, periodic to the next pixels. Gate and active layers are
thin sheets and the stack is flat, so distances between layers are the dielectric thicknesses.
TFT channels are left out (they belong to the device model). TOP is a plane above the
planarization: the OLED anode or the neighbours' anodes. Nothing is grounded under the pixel.
Only the gate insulator is a published value (0.12 um, Electronics 2021, 10, 29); the other
thicknesses and permittivities are ASSUMED.
"""
import numba as nb
import numpy as np

import layout_geometry_7t1c as G

E0 = 8.8541878e-3  # fF/um
TOP = 'TOP'
STACK = {'gi': 0.12, 'ci': 0.15, 'ild': 0.5, 'pln': 2.0, 'sd': 0.6,
         'e_gi': 3.9, 'e_ci': 7.0, 'e_ild': 5.0, 'e_pln': 3.5, 'e_buf': 4.0}


def stack_cells(s):
    """[(thickness, permittivity, conductor layer or None, layers a contact passes)]"""
    m = 0.05
    return [(1.6, s['e_buf'], None, ()), (0.8, s['e_buf'], None, ()), (0.4, s['e_buf'], None, ()), (0.2, s['e_buf'], None, ()),
            (m, s['e_gi'], 'active', (0,)), (s['gi'], s['e_gi'], None, (0,)),
            (m, s['e_ci'], 'gate1', (0, 1)), (s['ci'], s['e_ci'], None, (0, 1)),
            (m, s['e_ild'], 'gate2', (0, 1, 2)),
            (s['ild']/2, s['e_ild'], None, (0, 1, 2)), (s['ild']/2, s['e_ild'], None, (0, 1, 2)),
            (s['sd']/2, s['e_pln'], 'sd', (0, 1, 2)), (s['sd']/2, s['e_pln'], 'sd', (0, 1, 2)),
            (0.25*s['pln'], s['e_pln'], None, ()), (0.35*s['pln'], s['e_pln'], None, ()), (0.4*s['pln'], s['e_pln'], None, ())]


@nb.njit(cache=True, fastmath=True)
def pcg(net, gx, gy, gz, d, tol):
    """Potentials with net d at 1 V (every net when d is 0) and the other nets at 0 V: conjugate gradients, with every
    vertical column solved exactly as the preconditioner. gz[k] links layer k to k+1; the last
    one goes to the TOP plane. Returns (potential, iterations)."""
    nz, ny, nx = net.shape
    v = np.zeros((nz, ny, nx))
    diag = np.zeros((nz, ny, nx))
    r = np.zeros((nz, ny, nx))
    z = np.zeros((nz, ny, nx))
    p = np.zeros((nz, ny, nx))
    w = np.zeros((nz, ny, nx))
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                diag[k, j, i] = (gx[k, j, i]+gx[k, j, i-1]+gy[k, j, i]+gy[k, j-1, i]+gz[k, j, i]
                                 + (gz[k-1, j, i] if k else 0.0))
                if net[k, j, i] and (net[k, j, i] == d or d == 0):
                    v[k, j, i] = 1.0

    def mul(u, out):
        for k in range(nz):
            for j in range(ny):
                jp = j+1 if j+1 < ny else 0
                for i in range(nx):
                    if net[k, j, i]:
                        out[k, j, i] = 0.0
                        continue
                    ip = i+1 if i+1 < nx else 0
                    s = diag[k, j, i]*u[k, j, i]-gx[k, j, i]*u[k, j, ip]-gx[k, j, i-1]*u[k, j, i-1]
                    s -= gy[k, j, i]*u[k, jp, i]+gy[k, j-1, i]*u[k, j-1, i]
                    if k+1 < nz:
                        s -= gz[k, j, i]*u[k+1, j, i]
                    if k:
                        s -= gz[k-1, j, i]*u[k-1, j, i]
                    out[k, j, i] = s

    c = np.zeros(nz)

    def precondition(r, z):
        for j in range(ny):
            for i in range(nx):
                b = 0.0
                for k in range(nz):
                    if net[k, j, i]:
                        c[k] = 0.0
                        z[k, j, i] = 0.0
                        continue
                    a = gz[k-1, j, i] if k and not net[k-1, j, i] else 0.0
                    b = diag[k, j, i]-(a*c[k-1] if k else 0.0)
                    c[k] = gz[k, j, i]/b if k+1 < nz else 0.0
                    z[k, j, i] = (r[k, j, i]+(a*z[k-1, j, i] if k else 0.0))/b
                for k in range(nz-2, -1, -1):
                    if not net[k, j, i] and not net[k+1, j, i]:
                        z[k, j, i] += c[k]*z[k+1, j, i]
    mul(v, w)
    r[:] = -w
    precondition(r, z)
    p[:] = z
    rz = (r*z).sum()
    first = rz
    n = 0
    while rz > tol*tol*first and n < 3000:
        mul(p, w)
        a = rz/(p*w).sum()
        v += a*p
        r -= a*w
        precondition(r, z)
        new = (r*z).sum()
        p[:] = z+new/rz*p
        rz = new
        n += 1
    return v, n


def solve(maps, cuts, drive, q=G.Q, stack=None):
    """maps: layer -> net number per raster cell. Returns {(i, j): fF} for i in drive, j != i, and (i, 100) from every net i to the TOP plane."""
    cells = stack_cells({**STACK, **(stack or {})})
    ny, nx = maps['active'].shape
    nz = len(cells)
    net = np.zeros((nz, ny, nx), np.int16)
    for k, (_, _, layer, passes) in enumerate(cells):
        if layer:
            net[k] = maps[layer]
        for low, x, y in cuts:
            if low in passes:
                cy, cx, h = round(y/q), round(x/q), round(G.CUT/2/q)
                net[k, cy-h:cy+h, cx-h:cx+h] = maps['sd'][cy, cx]
    eps = np.array([c[1] for c in cells])[:, None, None]*np.ones((1, ny, nx))
    dz = np.array([c[0] for c in cells])
    inv = np.where(net > 0, 1e-9, 1/eps)  # a conductor has no resistance to the field
    area = (dz*q)[:, None, None]
    h = dz[:, None, None]
    gx = E0*area/(q/2*(inv+np.roll(inv, -1, 2)))
    gy = E0*area/(q/2*(inv+np.roll(inv, -1, 1)))
    half = inv*h/2
    gz = E0*q*q/(half+np.concatenate([half[1:], np.zeros((1, ny, nx))]))
    out = {}
    nets = [int(j) for j in np.unique(net) if j]
    for d in (*drive, 0):  # 0: every net at 1 V, so that all field lines end on the plane
        v, n = pcg(net, gx, gy, gz, d, 1e-7)
        assert n < 3000, 'not converged'
        charge = gx*(v-np.roll(v, -1, 2))
        charge = np.roll(charge, 1, 2)-charge
        f = gy*(v-np.roll(v, -1, 1))
        charge += np.roll(f, 1, 1)-f
        f = gz*(v-np.concatenate([v[1:], np.zeros((1, ny, nx))]))
        charge -= f
        charge[1:] += f[:-1]
        for j in nets:
            if d == 0:
                out.setdefault((j, 100), -float(charge[net == j].sum()))
            elif j != d:
                out[d, j] = float(charge[net == j].sum())
        if d:
            out[d, 100] = float(f[-1].sum())
    return out


def extract(name, nx, ny, item, **kw):
    """{(net, net): fF} with at least one inner net or the TOP plane, plus plate data."""
    bad, info = G.check(name, nx, ny, item)
    if bad:
        raise ValueError(bad)
    ids = G.NET_IDS
    rev = {v: k for k, v in ids.items()} | {100: TOP}
    _, cuts = G.shapes(name, nx, ny, item)
    c = solve(info['maps'], cuts, [ids[n] for n in ('S', 'X', 'N', 'A', 'MX', 'MR', 'MA') if (info['maps']['active'] == ids[n]).any()], **kw)
    both = {}
    for (i, j), v in c.items():
        both.setdefault(tuple(sorted((rev[i], rev[j]))), []).append(v)
    err = max((abs(v[0]-v[1]) for v in both.values() if len(v) == 2), default=0)
    plate = ((info['maps']['gate1'] == ids['N']) & (info['maps']['gate2'] == ids['R' if name in G.L.ON_VINIT else 'VDD'])).sum()*G.Q**2
    return {k: float(np.mean(v)) for k, v in both.items()}, {'plate um2': float(plate), 'asymmetry fF': err}
