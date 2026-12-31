"""Draw the searched layouts, then check rules and connections from the drawn shapes alone.

shapes(): rectangles in um from the stored genes and routes. check(): draws the shapes on a 0.5 um
raster of 3 x 3 pixels, checks width, space and contact enclosure, rebuilds TFTs and nets from
the overlaps, and compares the result with the circuit. No net names of the router are used
except at the outside ports (VDD, data, Vinit, control lines).
"""
import itertools

import numpy as np
from scipy import ndimage as ndi

import layout_search_7t1c as L

PITCH, PAD, WIRE, CUT = 5.0, 3.0, 2.0, 2.0
Q = 0.5  # raster
BLANK = 0.0  # um, empty strip at the right edge when the cell is wider than the grid
LAYERS = ('active', 'gate1', 'gate2', 'sd')


def decode(g, ny):
    n = max(3, len(g)-L.NG)  # control lines (old results have fewer genes); the last position is the drive block
    ypos, y = [0]*(n+1), 0
    for i in range(n+1):
        y += g[L.gap(i)]
        k = L.ORDERS[n][g[0]][i]
        ypos[k] = y
        y += 3 if k == n else 1
    return ypos


def shapes(name, nx, ny, item):
    """[(layer, x0, y0, x1, y1)], contacts [(lower layer, x, y)]."""
    g = item['genes']
    ypos = decode(g, ny)
    nc = nx*ny
    mid = lambda x, y: ((x+.5)*PITCH, (y+.5)*PITCH)
    out, cuts = [], set()

    def box(layer, xa, ya, xb, yb, w):
        out.append((LAYERS[layer], min(xa, xb)-w/2, min(ya, yb)-w/2, max(xa, xb)+w/2, max(ya, yb)+w/2))
    W, H = nx*PITCH+BLANK, ny*PITCH
    for k in range(len(ypos)-1):
        y = mid(0, ypos[k])[1]
        out.append(('gate1', 0, y-PAD/2, W, y+PAD/2))  # the TFT channel is 3 um long
    bx, by = g[6], ypos[-1]
    lo, hi = mid(bx, by), mid(bx+2, by+2)
    plate = (lo[0]-PAD/2, lo[1]-PAD/2, hi[0]+PAD/2, hi[1]+PAD/2)
    out.append(('gate1', *plate))
    hx, hy = mid(bx+g[8] % 3, by+g[8]//3)
    h = PAD/2+2.0  # hole in the upper plate around the contact pad
    x0, y0, x1, y1 = plate
    for r in ((x0, y0, x1, hy-h), (x0, hy+h, x1, y1), (x0, max(y0, hy-h), hx-h, min(y1, hy+h)), (hx+h, max(y0, hy-h), x1, min(y1, hy+h))):
        if r[2]-r[0] > 1e-9 and r[3]-r[1] > 1e-9:
            out.append(('gate2', *r))
    cuts.add((1, hx, hy))
    out.append(('sd', hx-PAD/2, hy-PAD/2, hx+PAD/2, hy+PAD/2))
    for col in (g[9], g[10]):
        x = mid(col, 0)[0]
        out.append(('sd', x-WIRE/2, 0, x+WIRE/2, H))
    y = mid(0, g[11])[1]
    out.append(('gate2', 0, y-WIRE/2, W, y+WIRE/2))
    path = [(bx+p[0], by+p[1]) for p in L.PATHS[g[7]]]
    for a, b in zip(path, path[1:]):
        box(0, *mid(*a), *mid(*b), PAD)
    for i, (line, _, _) in enumerate(L.CIRCUITS[name]):
        x, y = g[12+2*i], ypos[line]
        if i in L.DUAL.get(name, ()):
            side = 1 if g[13+2*i] else -1
            box(0, *mid(x, y-1), *mid(x, y+1), PAD)
            box(0, *mid(x+1, y-1), *mid(x+1, y+1), PAD)
            box(0, *mid(x, y+side), *mid(x+1, y+side), PAD)
            (xa, ya), (xb, _) = mid(x, y), mid(x+1, y)  # shield, from the edge of the control line
            out.append(('gate2', xa-PAD/2, min(ya+side*PAD/2, ya+side*(PITCH+PAD/2)), xb+PAD/2, max(ya+side*PAD/2, ya+side*(PITCH+PAD/2))))
            continue
        box(0, *mid(x, y-1), *mid(x, y+1), PAD)
    for net, edges in item['edges'].items():
        for u, v in edges:
            (l1, c1), (l2, c2) = divmod(u, nc), divmod(v, nc)
            p, q = mid(c1 % nx, c1//nx), mid(c2 % nx, c2//nx)
            if l1 == l2:
                box(l1, *p, *q, PAD if l1 == 0 else WIRE)
            else:
                low = min(l1, l2)
                cuts.add((low, *p))
                box(low, *p, *p, PAD)
                box(3, *p, *p, PAD)
    return out, sorted(cuts)


def raster(sh, W, H, tiles=1):
    nx, ny = round(W/Q), round(H/Q)
    a = {l: np.zeros((ny*tiles, nx*tiles), bool) for l in LAYERS}
    for l, x0, y0, x1, y1 in sh:
        for i, j in itertools.product(range(tiles), repeat=2):
            a[l][round((y0+j*H)/Q):round((y1+j*H)/Q), round((x0+i*W)/Q):round((x1+i*W)/Q)] = True
    return a


def check(name, nx, ny, item, tiles=3):
    """Returns (problems, info)."""
    sh, cuts = shapes(name, nx, ny, item)
    W, H = nx*PITCH+BLANK, ny*PITCH
    a = raster(sh, W, H, tiles)
    px, py = round(W/Q), round(H/Q)
    bad = []
    # width: every shape is a union of 2 um squares
    sq = np.ones((4, 4), bool)
    for l in LAYERS:
        if (a[l] & ~ndi.binary_opening(np.pad(a[l], 4, mode='edge'), sq)[4:-4, 4:-4]).any():
            bad.append(f'width {l}')
    act, g1, g2, sd = (a[l] for l in LAYERS)
    channel = act & g1
    diff = act & ~g1
    lab = {}
    n = 0
    for l, m in (('active', diff), ('gate1', g1), ('gate2', g2), ('sd', sd)):
        q, c = ndi.label(m)
        lab[l] = np.where(q, q+n, 0)
        n += c
    # space between separate shapes, 2 um from edge to edge (checked over the pixel borders too)
    for l in LAYERS:
        q, c = ndi.label(a[l])
        d = np.where(q, q, 0)
        for dy in range(-4, 5):
            for dx in range(-4, 5):
                if (max(abs(dx)-1, 0)**2+max(abs(dy)-1, 0)**2)*Q*Q >= 4 or (dx, dy) == (0, 0):
                    continue
                s = d[max(0, dy):d.shape[0]+min(0, dy), max(0, dx):d.shape[1]+min(0, dx)]
                t = d[max(0, -dy):d.shape[0]+min(0, -dy), max(0, -dx):d.shape[1]+min(0, -dx)]
                if ((s != t) & (s > 0) & (t > 0)).any():
                    bad.append(f'space {l}')
                    break
            else:
                continue
            break
    parent = list(range(n+1))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    half = round(CUT/2/Q)
    holes = [(x+i*W, y+j*H) for _, x, y in cuts for i, j in itertools.product(range(2), repeat=2)]
    if any(max(abs(p[0]-r[0]), abs(p[1]-r[1])) < 2*CUT for p, r in itertools.combinations(holes, 2)):
        bad.append('contact space')
    for low, x, y in cuts:
        for i, j in itertools.product(range(tiles), repeat=2):
            cx, cy = round((x+i*W)/Q), round((y+j*H)/Q)
            win = lambda m, e: m[cy-half-e:cy+half+e, cx-half-e:cx+half+e]
            if not win(a[LAYERS[low]], 1).all() or not win(sd, 1).all():
                bad.append('contact enclosure')
            for k in range(low+1, 3):  # nothing else within 1 um of the hole
                if win(a[LAYERS[k]], 2).any():
                    bad.append('contact hits '+LAYERS[k])
            if low == 0 and win(g1, 2).any():
                bad.append('active contact at a gate')
            parent[find(lab[LAYERS[low]][cy, cx])] = find(lab['sd'][cy, cx])
    # TFTs of the middle pixel
    q, c = ndi.label(channel)
    tfts = []
    for k, (ys, xs) in enumerate(ndi.find_objects(q), 1):
        m = q[ys, xs] == k
        iy, ix = np.argwhere(m)[0]
        y, x = iy+ys.start, ix+xs.start
        if not (py <= y < 2*py and px <= x < 2*px):
            continue
        grow = ndi.binary_dilation(q == k)
        ends = sorted({find(v) for v in np.unique(lab['active'][grow]) if v})
        touching, pieces = ndi.label(grow & diff)
        tfts.append((find(lab['gate1'][y, x]), ends, m.sum()*Q*Q, pieces))
    g, ypos = item['genes'], decode(item['genes'], ny)
    at = lambda l, x, y: find(lab[l][round((y+H)/Q), round((x+W)/Q)])
    cen = lambda k: (k+.5)*PITCH
    ports = {at('sd', cen(g[9]), 1): 'VDD', at('sd', cen(g[10]), 1): 'D', at('gate2', 1, cen(g[11])): 'R'}
    lines = L.lines(name)
    for k, nm in enumerate(lines):
        ports[at('gate1', 1, cen(ypos[k]))] = nm
    if len(ports) != 3+len(lines):
        return bad+['ports shorted'], {}
    drive = [t for t in tfts if t[0] not in ports]
    dual = L.DUAL.get(name, ())
    if len(tfts) != 1+len(L.CIRCUITS[name])+len(dual) or len(drive) != 1 or any(len(t[1]) != 2 or t[3] != 2 for t in tfts):
        return bad+[f'TFTs: {[(ports.get(t[0]), len(t[1]), t[3]) for t in tfts]}'], {}
    nd = drive[0][0]
    rest = {v for t in tfts for v in t[1]}-set(ports)-{nd}
    if len(rest) != 3+len(dual):
        return bad+[f'{len(rest)} inner nets'], {}
    want, middle = [('N', ('S', 'X'))], []
    for i, (k, p, r) in enumerate(L.CIRCUITS[name]):
        ends = [(L.NETS[p], L.NETS[r])]
        if i in dual:
            far = ({L.NETS[p], L.NETS[r]}-{'N'}).pop()
            middle.append('M'+far)
            ends = [('N', middle[-1]), (middle[-1], far)]
        want += [(lines[k], tuple(sorted(e))) for e in ends]
    want.sort()
    names = None
    for perm in itertools.permutations(('S', 'X', 'A', *middle)):
        nm = {**ports, nd: 'N', **dict(zip(sorted(rest), perm))}
        if sorted((nm[t[0]], tuple(sorted(nm[v] for v in t[1]))) for t in tfts) == want:
            names = nm
    if names is None:
        return bad+['circuit differs'], {}
    corner = [lab['gate2'][round((cen(ypos[-1]+i)+H)/Q)+(2 if i else -3), round((cen(g[6]+j)+W)/Q)+(2 if j else -3)]
              for i in (0, 2) for j in (0, 2)]  # the contact hole can remove one of them
    if {names.get(find(v)) for v in corner if v} != {'R' if name in L.ON_VINIT else 'VDD'}:
        bad.append('Cst upper plate on the wrong line')
    shield = {}
    for v, nm in names.items():
        if nm in middle:
            m = (np.vectorize(find)(lab['active']) == v) & (lab['active'] > 0)
            up = np.vectorize(find)(lab['gate2'][m])
            shield[nm] = float(np.mean([names.get(u) == 'VDD' for u in up]))
            if shield[nm] < 0.99:
                bad.append('middle node not shielded')
    # no inner net may touch its copy in the next pixel; every anode has a metal pad
    for v, nm in names.items():
        if nm in ('N', 'S', 'X', 'A', *middle):
            own = np.isin(lab['sd'], [i for i in range(1, n+1) if find(i) == v])
            if nm == 'A' and not own.any():
                bad.append('no anode pad')
            box = np.argwhere(sum(np.isin(lab[l], [i for i in range(1, n+1) if find(i) == v]) for l in LAYERS))
            if (np.ptp(box, axis=0)*Q >= (H, W)).any():
                bad.append(f'{nm} reaches the next pixel')
    # conductors of the middle pixel as net maps
    maps = {}
    for l in LAYERS:
        m = lab[l][py:2*py, px:2*px]
        z = np.zeros(m.shape, np.int8)
        for i in np.unique(m):
            if i:
                nm = names.get(find(i))
                if nm is None:  # a neighbour's shape would mean the pixel is not closed
                    bad.append(f'unnamed {l}')
                    continue
                z[m == i] = NET_IDS[nm]
        maps[l] = z
    maps['channel'] = channel[py:2*py, px:2*px]
    wl = {'drive channel um2': float(drive[0][2]), 'switch channel um2': sorted({float(t[2]) for t in tfts if t is not drive[0]})}
    return sorted(set(bad)), {'maps': maps, 'shield cover': shield, **wl}


NET_IDS = {n: i for i, n in enumerate(('', 'VDD', 'D', 'R', 'init', 'write', 'emit', 'S', 'X', 'N', 'A', 'MX', 'MR', 'MA', 'comp', 'hold'))}
