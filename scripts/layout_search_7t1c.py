"""Search pixel layouts of the 7T1C circuits. The capacitor goes to VDD (A circuits) or Vinit (B circuits).

Every circuit gets the same rules, cell size and number of steps per search. A cell is a grid of 5 um squares
(3 um pads and TFT channels, 2 um wires, so at least 2 um of space between neighbours).
Layers: active, gate 1 (scan lines, drive gate, lower Cst plate), gate 2 (upper Cst plate, Vinit
line) and source-drain metal (VDD and data lines, jumpers). All contacts go up to source-drain.
Simulated annealing moves the lines, TFTs and the 3 x 3 square drive TFT + Cst block; each trial
is completed by a negotiated-congestion maze router.
A double-gate switch is a U: the active layer crosses its control line twice in neighbouring
columns, and its middle node is covered by gate 2 tied to VDD (the shield).
The 6T1C circuits of Fig. S1 (6t) have two more control lines: comp is on in initialization and programming,
hold in initialization and emission. With initialization at A, the switch R-A shares comp, so four lines are enough.
search_cells.py calls search().
"""
import heapq
import itertools
import json
import sys
import time
from pathlib import Path

import numba as nb
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NETS = ['', 'VDD', 'D', 'S', 'X', 'N', 'A', 'R']
VDD, D, S, X, N, A, R = range(1, 8)
INIT, WRITE, EMIT = 0, 1, 2
COMMON = [(WRITE, D, S), (WRITE, N, X), (EMIT, VDD, S), (EMIT, X, A)]
CIRCUITS = {  # (control line, terminal, terminal)
    'A-R': COMMON+[(INIT, R, N), (INIT, R, A)],
    'A-R*': COMMON+[(INIT, R, N), (WRITE, R, A)],
    'A-A': COMMON+[(INIT, A, N), (INIT, R, A)],
    'A-N': COMMON+[(INIT, R, N), (INIT, A, N)],
}
# double-gate versions: name/number of double-gate switches -> index of those switches
DUAL = {'A-R/2': (1, 4), 'A-R*/2': (1, 4), 'A-A/1': (1,), 'A-A/2': (1, 4)}
SINGLE = tuple(CIRCUITS)
CIRCUITS.update({n: CIRCUITS[n.split('/')[0]] for n in DUAL})
VINIT = ('B-R', 'B-A', 'B-N')  # the same switches with the upper Cst plate on Vinit
CIRCUITS.update({n: CIRCUITS[n.replace('B', 'A')] for n in (*VINIT, 'B-R*')})
LINES = {}  # control lines, where they differ from init, write, emit
for _n, _r in (('6A', A), ('6N', N), ('6X', X)):
    _lines = ('write', 'emit', 'comp', 'hold') + (() if _r == A else ('init',))
    for _c in 'AB':
        CIRCUITS[f'{_c}-{_n}'] = [(0, D, S), (2, N, X), (1, VDD, S), (3, X, A), (2 if _r == A else 4, R, _r)]
        LINES[f'{_c}-{_n}'] = _lines
SIX = tuple(LINES)
ON_VINIT = (*VINIT, 'B-R*')+tuple(n for n in SIX if n[0] == 'B')


def lines(name):
    return LINES.get(name, ('init', 'write', 'emit'))
ACT, G1, G2, SD = range(4)
BLOCK = 99


def channel_paths():
    """Drive TFT channels: four squares of the block, entered and left through its edge."""
    step = ((0, -1), (0, 1), (-1, 0), (1, 0))
    inside = lambda p: 0 <= p[0] < 3 and 0 <= p[1] < 3
    out = set()

    def grow(path):
        if len(path) == 4:
            ends = [[(p[0]+dx, p[1]+dy) for dx, dy in step if not inside((p[0]+dx, p[1]+dy))] for p in (path[0], path[-1])]
            for a in ends[0]:
                for b in ends[1]:
                    if a != b:
                        out.add((a, *path, b))
            return
        for dx, dy in step:
            q = (path[-1][0]+dx, path[-1][1]+dy)
            if inside(q) and q not in path:
                grow(path+[q])
    for x in range(3):
        for y in range(3):
            grow([(x, y)])
    return np.array(sorted(out), dtype=np.int64)  # [k, 6, (x, y)], first is S, last is X


PATHS = channel_paths()
# order of the control lines 0..n-1 and the drive block n, for n lines
ORDERS = {n: np.array(list(itertools.permutations(range(n+1))), dtype=np.int64) for n in (3, 4, 5)}
# genes: order, gap0..gap4, block column, channel path, contact square, VDD column, data column,
#        Vinit row, then column and orientation of the six switches, then which end of a
#        double-gate switch is on the left (its orientation is the side of the middle node),
#        then the further gaps of circuits with more than three control lines
NG = 27  # + number of control lines


@nb.njit(cache=True)
def gap(i):
    return 1+i if i < 5 else 25+i


@nb.njit(cache=True)
def rnd(st):
    x = st[0]
    x ^= (x << np.uint64(13)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    x ^= x >> np.uint64(7)
    x ^= (x << np.uint64(17)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    st[0] = x
    return (x >> np.uint64(11))/9007199254740992.0


@nb.njit(cache=True)
def rint(st, n):
    return min(n-1, int(rnd(st)*n))


@nb.njit(cache=True)
def place(g, nx, ny, sw, paths, orders, fix, fixl, line):
    """Fill the fixed shapes. Returns the number of conflicts."""
    bad = 0
    fix[:] = 0
    fixl[:] = -1
    nl = orders.shape[1]-1
    ypos = np.zeros(nl+1, np.int64)
    y = 0
    for i in range(nl+1):
        y += g[gap(i)]
        k = orders[g[0], i]
        ypos[k] = y
        y += 3 if k == nl else 1
    for k in range(nl):
        line[k] = ypos[k]
        for x in range(nx):
            fix[0, ypos[k], x] = BLOCK
    by, bx = ypos[nl], g[6]
    line[nl] = by
    hx, hy = bx+g[8] % 3, by+g[8]//3
    for yy in range(by, by+3):
        for xx in range(bx, bx+3):
            fix[0, yy, xx] = N
            fixl[0, yy, xx] = G1
            fix[1, yy, xx] = sw[0, 4]
            fixl[1, yy, xx] = G2
    fix[1, hy, hx] = BLOCK
    cv, cd, yr = g[9], g[10], g[11]
    if cv == cd:
        bad += 1
    for yy in range(ny):
        fix[2, yy, cv] = VDD
        fixl[2, yy, cv] = SD
        fix[2, yy, cd] = D
        fixl[2, yy, cd] = SD
    if hx == cv or hx == cd:
        bad += 1
    fix[2, hy, hx] = N
    fixl[2, hy, hx] = SD
    for k in range(nl):
        if yr == ypos[k]:
            bad += 1
    if by <= yr < by+3:
        bad += 1
    for xx in range(nx):
        if fix[1, yr, xx] == 0:
            fix[1, yr, xx] = R
            fixl[1, yr, xx] = G2
    p = paths[g[7]]
    for e, net in ((0, S), (5, X)):
        xx, yy = bx+p[e, 0], by+p[e, 1]
        if xx < 0 or xx >= nx or yy < 0 or yy >= ny or (fix[0, yy, xx] != 0 and fix[0, yy, xx] != net):
            bad += 1
        else:
            fix[0, yy, xx] = net
            fixl[0, yy, xx] = ACT
    for i in range(len(sw)):
        xx, yy = g[12+2*i], ypos[sw[i, 0]]
        for j in range(i):
            if sw[j, 0] == sw[i, 0] and xx <= g[12+2*j]+sw[j, 3] and g[12+2*j] <= xx+sw[i, 3]:
                bad += 1
        a, b = sw[i, 1], sw[i, 2]
        if sw[i, 3]:
            side = 1 if g[13+2*i] else -1
            if xx+1 >= nx or yy+side < 0 or yy+side >= ny or yy-side < 0 or yy-side >= ny:
                bad += 1
                continue
            if g[24+i]:
                a, b = b, a
            for x2, net in ((xx, a), (xx+1, b)):
                if fix[0, yy+side, x2] != 0 or fix[1, yy+side, x2] != 0 or fix[1, yy, x2] != 0:
                    bad += 1
                fix[1, yy, x2] = BLOCK  # the shield reaches the edge of the control line
                fix[0, yy+side, x2] = BLOCK
                fix[1, yy+side, x2] = VDD
                fixl[1, yy+side, x2] = G2
                y2 = yy-side
                if fix[0, y2, x2] != 0 and (fix[0, y2, x2] != net or fixl[0, y2, x2] != ACT):
                    bad += 1
                fix[0, y2, x2] = net
                fixl[0, y2, x2] = ACT
            continue
        if g[13+2*i]:
            a, b = b, a
        for dy, net in ((-1, a), (1, b)):
            y2 = yy+dy
            if y2 < 0 or y2 >= ny or (fix[0, y2, xx] != 0 and (fix[0, y2, xx] != net or fixl[0, y2, xx] != ACT)):
                bad += 1
            else:
                fix[0, y2, xx] = net
                fixl[0, y2, xx] = ACT
    return bad


@nb.njit(cache=True)
def route(nx, ny, g, fix, fixl, line, wn, edges, nedge):
    """Connect every net. Returns (cost, unresolved problems). edges[k] = from, to (layer*nc + cell)."""
    nc = nx*ny
    nn = 4*nc
    res = np.array([0, 0, 1, 2])
    base = np.array([1.5, 1.2, 1.2, 1.0])
    use = np.zeros((8, 3, nc), np.bool_)
    hist = np.zeros((3, nc))
    tree = np.zeros((8, nn), np.bool_)
    via = np.zeros((8, nc), np.bool_)
    netcost = np.zeros(8)
    order = np.array([N, S, X, A, R, VDD, D])
    F = fix.copy().reshape(3, nc)
    FL = fixl.copy().reshape(3, nc)
    pen = np.zeros((4, nc))  # extra cost of the storage node near switching lines
    cd = g[10]
    for y in range(ny):
        gate = (line[:-1] == y).any()
        for x in range(nx):
            c = y*nx+x
            if gate:
                pen[SD, c] += wn
                pen[G2, c] += 1.5*wn
            if (x+1) % nx == cd or (x-1) % nx == cd:
                pen[SD, c] += 1.0*wn
                pen[ACT, c] += 0.3*wn
                pen[G1, c] += 0.3*wn
                pen[G2, c] += 0.3*wn
            if x == cd:
                pen[ACT, c] += 1.0*wn
                pen[G1, c] += 1.2*wn
                pen[G2, c] += 1.5*wn
    problems = 0
    dist = np.empty(nn)
    prev = np.empty(nn, np.int64)
    for it in range(14):
        pres = 0.7*1.6**it
        problems = 0
        for k in order:
            use[k] = False
            tree[k] = False
            via[k] = False
            nedge[k] = 0
            netcost[k] = 0
            # connected starting shape, and the terminals still to be reached
            todo = np.zeros(nc, np.bool_)
            first = -1
            for r in range(3):
                for c in range(nc):
                    if F[r, c] != k:
                        continue
                    use[k, r, c] = True
                    l = FL[r, c]
                    if l == ACT:
                        todo[c] = True
                        if k == N:
                            netcost[k] += pen[ACT, c]
                        if first < 0:
                            first = c
            if k == VDD or k == D:
                for y in range(ny):
                    tree[k, SD*nc+y*nx+(g[9] if k == VDD else g[10])] = True
            elif k == R:
                for x in range(nx):
                    tree[k, G2*nc+g[11]*nx+x] = True
            elif k == N:
                for c in range(nc):
                    if F[0, c] == N and FL[0, c] == G1:
                        tree[k, G1*nc+c] = True
                    if F[2, c] == N:
                        tree[k, SD*nc+c] = True
                        via[k, c] = True
                        netcost[k] += pen[SD, c]
            else:
                tree[k, first] = True
                todo[first] = False
            # gate 2 shapes that VDD or Vinit must reach: the Cst plate and the shields, by connected group
            group = np.zeros(nc, np.int64)
            plate = 0
            if k == VDD or k == R:
                for c in range(nc):
                    if F[1, c] != k:
                        continue
                    y, x = c//nx, c % nx
                    if line[-1] <= y < line[-1]+3 and g[6] <= x < g[6]+3:
                        group[c] = 1
                    elif k == R:  # the Vinit line itself
                        continue
                    elif x and group[c-1] == 2+c-1:  # right half of a shield
                        group[c] = group[c-1]
                    else:
                        group[c] = 2+c
                for c in range(nc):
                    if group[c] and (c == 0 or (group[:c] != group[c]).all()):
                        plate += 1
            port = k == A
            while True:
                left = plate > 0 or port
                for c in range(nc):
                    if todo[c]:
                        left = True
                        break
                if not left:
                    break
                dist[:] = 1e18
                prev[:] = -1
                heap = [(0.0, 0)]
                heap.pop()
                for v in range(nn):
                    if tree[k, v]:
                        dist[v] = 0.0
                        heapq.heappush(heap, (0.0, v))
                goal = -1
                anyact = False
                for c in range(nc):
                    if todo[c]:
                        anyact = True
                while heap:
                    d0, v = heapq.heappop(heap)
                    if d0 > dist[v]:
                        continue
                    l, c = v//nc, v % nc
                    if not tree[k, v]:
                        if l == ACT and todo[c]:
                            goal = v
                            break
                        if plate > 0 and l == G2 and group[c] > 0:
                            goal = v
                            break
                        if port and not anyact and l == SD:
                            goal = v
                            break
                    elif port and not anyact and l == SD:
                        goal = v
                        break
                    y, x = c//nx, c % nx
                    for m in range(7):
                        l2, c2 = l, c
                        if m == 0:
                            if x == 0: continue
                            c2 = c-1
                        elif m == 1:
                            if x == nx-1: continue
                            c2 = c+1
                        elif m == 2:
                            if y == 0: continue
                            c2 = c-nx
                        elif m == 3:
                            if y == ny-1: continue
                            c2 = c+nx
                        else:
                            if l == SD:
                                l2 = m-4
                            elif m == 4:
                                l2 = SD
                            else:
                                continue
                        r2 = res[l2]
                        if F[r2, c2] != 0 and (F[r2, c2] != k or FL[r2, c2] != l2):
                            continue
                        v2 = l2*nc+c2
                        if l2 <= G1 and tree[k, (1-l2)*nc+c2]:
                            continue
                        if l2 == G2 and via[k, c2]:
                            continue
                        cost = 0.0
                        if not use[k, r2, c2]:
                            o = 0
                            for q in range(1, 8):
                                if q != k and use[q, r2, c2]:
                                    o += 1
                            cost += (base[l2]+hist[r2, c2])*(1+pres*o)
                        if k == N and not tree[k, v2]:
                            cost += pen[l2, c2]
                        if m >= 4:
                            cost += 1.5
                            low = min(l, l2)
                            if low <= G1:  # the hole passes gate 2
                                if F[1, c] != 0 or tree[k, G2*nc+c]:
                                    continue
                                o = 0
                                for q in range(1, 8):
                                    if q != k and use[q, 1, c]:
                                        o += 1
                                cost += (0.3+hist[1, c])*(1+pres*o)
                        if d0+cost < dist[v2]-1e-9:
                            dist[v2] = d0+cost
                            prev[v2] = v
                            heapq.heappush(heap, (d0+cost, v2))
                if goal < 0:
                    problems += 10
                    break
                netcost[k] += dist[goal]
                v = goal
                while not tree[k, v]:
                    u = prev[v]
                    tree[k, v] = True
                    l, c = v//nc, v % nc
                    use[k, res[l], c] = True
                    if u//nc != l and min(u//nc, l) <= G1:
                        via[k, c] = True
                        use[k, 1, c] = True
                    edges[k, nedge[k], 0] = u
                    edges[k, nedge[k], 1] = v
                    nedge[k] += 1
                    if l == ACT:
                        todo[c] = False
                    v = u
                l, c = goal//nc, goal % nc
                if l == ACT:
                    todo[c] = False
                elif l == G2:
                    plate -= 1
                    q = group[c]
                    for c in range(nc):
                        if group[c] == q:
                            tree[k, G2*nc+c] = True
                            group[c] = 0
                elif port and l == SD:
                    port = False
                if port:  # already on source-drain
                    for c in range(nc):
                        if tree[k, SD*nc+c]:
                            port = False
        over = 0
        for r in range(3):
            for c in range(nc):
                o = 0
                for q in range(1, 8):
                    if use[q, r, c]:
                        o += 1
                if o > 1:
                    over += o-1
                    hist[r, c] += 0.6
        # one net may not cross itself between active and gate, or put gate 2 in its own contact hole
        for k in range(1, 8):
            for c in range(nc):
                if tree[k, c] and tree[k, nc+c] or via[k, c] and tree[k, G2*nc+c]:
                    over += 1
        problems += over
        if over == 0:
            break
    return netcost.sum(), problems


@nb.njit(cache=True)
def energy(g, nx, ny, sw, paths, orders, wn, edges, nedge):
    fix = np.zeros((3, ny, nx), np.int64)
    fixl = np.zeros((3, ny, nx), np.int64)
    line = np.zeros(orders.shape[1], np.int64)
    bad = place(g, nx, ny, sw, paths, orders, fix, fixl, line)
    if bad:
        return 1000.0+100*bad, bad
    cost, problems = route(nx, ny, g, fix, fixl, line, wn, edges, nedge)
    return cost+25.0*problems, problems


@nb.njit(cache=True)
def mutate(g, st, nx, ny, npath, norder, nl, nsw):
    m = rint(st, 14)
    if m == 0:
        g[0] = rint(st, norder)
    elif m <= 2:
        a, b = rint(st, nl+2), rint(st, nl+2)
        if g[gap(a)] > 0:
            g[gap(a)] -= 1
            g[gap(b)] += 1
    elif m == 3:
        g[6] = rint(st, nx-2)
    elif m <= 5:
        g[7] = rint(st, npath)
    elif m == 6:
        g[8] = rint(st, 9)
    elif m == 7:
        g[9+rint(st, 2)] = rint(st, nx)
    elif m == 8:
        g[11] = rint(st, ny)
    elif m <= 10:
        g[12+2*rint(st, nsw)] = rint(st, nx)
    elif m == 11:
        i = rint(st, nsw)
        g[13+2*i] = 1-g[13+2*i]
    elif m == 13:
        i = rint(st, nsw)
        g[24+i] = 1-g[24+i]
    else:
        i, j = rint(st, nsw), rint(st, nsw)
        g[12+2*i], g[12+2*j] = g[12+2*j], g[12+2*i]


@nb.njit(parallel=True, cache=True)
def anneal(chains, steps, seed, nx, ny, sw, paths, orders, wn):
    nl = orders.shape[1]-1
    best = np.zeros((chains, NG+nl), np.int64)
    beste = np.full(chains, 1e9)
    prob = np.zeros(chains, np.int64)
    for c in nb.prange(chains):
        st = np.array([np.uint64(seed*1000003+c*7919+12345)], dtype=np.uint64)
        for _ in range(20):
            rnd(st)
        edges = np.zeros((8, 400, 2), np.int64)
        nedge = np.zeros(8, np.int64)
        g = np.zeros(NG+nl, np.int64)
        for _ in range(ny-nl-3):
            g[gap(rint(st, nl+2))] += 1
        for _ in range(300):
            mutate(g, st, nx, ny, len(paths), len(orders), nl, len(sw))
        e, p = energy(g, nx, ny, sw, paths, orders, wn, edges, nedge)
        for i in range(steps):
            T = 60.0*(0.6/60.0)**(i/steps)
            h = g.copy()
            for _ in range(1+rint(st, 3)):
                mutate(h, st, nx, ny, len(paths), len(orders), nl, len(sw))
            e2, p2 = energy(h, nx, ny, sw, paths, orders, wn, edges, nedge)
            if e2 <= e or rnd(st) < np.exp((e-e2)/T):
                g, e, p = h, e2, p2
                if e < beste[c]:
                    beste[c] = e
                    best[c] = g
                    prob[c] = p
    return best, beste, prob


def search(name, nx, ny, chains, steps, wn=2.0, seed=1):
    sw = np.array([(*s, int(i in DUAL.get(name, ())), R if name in ON_VINIT else VDD) for i, s in enumerate(CIRCUITS[name])], dtype=np.int64)
    orders = ORDERS[len(lines(name))]
    best, e, prob = anneal(chains, steps, seed, nx, ny, sw, PATHS, orders, wn)
    found, seen = [], set()
    for i in np.argsort(e):
        key = tuple(best[i])
        if prob[i] or key in seen:
            continue
        seen.add(key)
        edges, nedge = np.zeros((8, 400, 2), np.int64), np.zeros(8, np.int64)
        energy(best[i], nx, ny, sw, PATHS, orders, wn, edges, nedge)
        found.append({'cost': round(float(e[i]), 2), 'genes': best[i].tolist(),
                      'edges': {NETS[k]: edges[k, :nedge[k]].tolist() for k in range(1, 8)}})  # router steps
    return found
