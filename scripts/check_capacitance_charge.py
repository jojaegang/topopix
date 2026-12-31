"""Checks of the overlap capacitance at the shielded middle node and of the channel charge of the switches.

overlap: capacitance from one drawn gate edge to a node of a switch, single gate and shielded middle node, on two grids.
dual   : dual-gate circuits with 0.8 fF kept at every gate edge although the shield screens a part of the field (all layouts),
         and with channel charge in addition (three layouts).
charge : the single-gate circuits without wiring, with and without channel charge in the switches, +-0.3 V of threshold voltage.
mesh   : two layouts per circuit extracted again on a grid of 0.25 um, with the overlap of the model adjusted to the same grid.
Usage: check_capacitance_charge.py overlap|dual|charge|mesh   -> output/check_capacitance_charge.json
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from statistics import median

import numpy as np

import compare_cells as cc
import compare_layouts_7t1c as C
import compare_spice_7t1c as sp
import extract_caps_7t1c as ex
import layout_geometry_7t1c as G

OUT = C.ROOT/'output/check_capacitance_charge.json'
MAIN = cc.MAIN
P = '.param '+sp.LEAKAGE['aged60']
MIDDLE = ('MX', 'MR', 'MA')
CHANNEL = 2.59  # fF, 3 x 3 um over 0.12 um of oxide
LIB = sp.LIB


def save(key, value):
    lock = OUT.with_suffix('.lock')
    while True:
        try:
            os.close(os.open(lock, os.O_CREAT | os.O_EXCL))
            break
        except FileExistsError:
            time.sleep(.2)
    old = json.loads(OUT.read_text(encoding='utf-8')) if OUT.exists() else {}
    old[key] = value
    OUT.write_text(json.dumps(old, indent=1), encoding='utf-8')
    lock.unlink()


def with_charge(lib, cox=CHANNEL):
    """Channel charge of the switches, half to each end, following the gate voltage above threshold."""
    a, b = lib.split('* drive TFT', 1)
    new = a.replace('C2 g d {cov}', f"C2 g d {{cov}}\nCq1 s g Q='{cox/2}f*q(v(s,g)-{{vt}})'\nCq2 d g Q='{cox/2}f*q(v(d,g)-{{vt}})'")
    assert new != a
    return new+'* drive TFT'+b


def edge(double, q=0.5, ci=0.15):
    """fF per gate edge: one isolated switch, channel left out, gate line through the cell."""
    W, H = 25.0, 25.0
    m = {l: np.zeros((round(H/q), round(W/q)), np.int16) for l in G.LAYERS}

    def box(l, x0, y0, x1, y1, n):
        m[l][round(y0/q):round(y1/q), round(x0/q):round(x1/q)] = n
    box('gate1', 0, 11, W, 14, 1)
    box('active', 6, 5, 9, 11, 2)
    if double:
        box('active', 11, 5, 14, 11, 3)
        box('active', 6, 14, 9, 19, 4)
        box('active', 11, 14, 14, 19, 4)
        box('active', 6, 16, 14, 19, 4)
        box('gate2', 6, 14, 14, 19, 5)
        c = ex.solve(m, [], [4], q=q, stack={'ci': ci})
        return c[4, 1]/2
    box('active', 6, 14, 9, 20, 3)
    return ex.solve(m, [], [2], q=q, stack={'ci': ci})[2, 1]


def overlap():
    rows = [{'grid um': q, 'ci um': ci, 'single gate': round(edge(False, q, ci), 4), 'shielded middle node': round(edge(True, q, ci), 4)}
            for q in (0.5, 0.25) for ci in (0.15, 0.3, 0.45, 0.6)]
    for r in rows:
        print(r, flush=True)
    save('overlap', rows)


def named(c):
    return [tuple('A' if n == 'TOP' else n for n in k.split('-'))+(v,) for k, v in c.items()]


def measure(c, caps, cov=0.37, full=False, level=1e-7, extra='', dual=None):
    kw = {'caps': caps, 'params': f'{P} cst=50f cov={cov}f {extra}', 'dual': dual}
    v = sp.solve(c, level, None, **kw)
    b = sp.run(c, v, v, **kw)
    r = {'vdata': round(v, 4), 'reached': abs(b['iavg']/level-1) < .01, 'drift': 100*(b['ilate']/b['iearly']-1), 'spread': 100*(b['imax']-b['imin'])/b['iavg']}
    if full:
        pct = lambda **k: 100*(sp.run(c, v, v, **kw, **k)['iavg']/b['iavg']-1)
        r |= {'vth +0.3': pct(dvt=0.3), 'vth -0.3': pct(dvt=-0.3), 'VDD -0.1': pct(vdd_step=-0.1), 'data +1 V': pct(data_step=1.0)}
    return r


def all_circuits():
    return {c['name']: c for c in [*sp.circuits(), *C.six_circuits()]}


def show(label, rows, key):
    for n in dict.fromkeys(r['circuit'] for r in rows):
        v = [r[key] for r in rows if r['circuit'] == n]
        print(f'{label} {n:6} {key} {median(v):.2f} [{min(v):.2f}..{max(v):.2f}] n={len(v)} reached={all(r["reached"] for r in rows if r["circuit"] == n)}', flush=True)


def dual(grid, pool):
    data = json.loads((C.ROOT/f'output/cells_spice_{grid}.json').read_text(encoding='utf-8'))
    cs = all_circuits()
    for charge in (False, True):
        sp.LIB = with_charge(LIB) if charge else LIB
        for case in (MAIN, 'ci=0.2', 'ci=0.3', 'ci=0.45', 'ci=0.6'):
            rows = [r for r in data[case] if '/' in r['circuit']]
            if charge:
                rows = [r for n in ('A-R*/2', 'A-A/1', 'A-A/2') for r in [x for x in rows if x['circuit'] == n][:3]]

            def job(r):
                caps = {k: v for k, v in r['caps fF'].items()}
                for k in caps:
                    a, b = k.split('-')
                    if (a in MIDDLE and b in ('init', 'write')) and caps[k] > 0.2:
                        caps[k] = 2*C.COV_DRAWN
                return {'circuit': r['circuit'], 'layout': r['layout'], 'before': r['result']['spread'],
                        **measure(cs[r['circuit'].split('/')[0]], named(caps), dual=C.double(r['circuit']))}
            res = list(pool.map(job, rows))
            save(f'dual {grid} {case}'+' charge'*charge, res)
            show(f'{grid} {case}'+' charge'*charge, res, 'spread')


def charge(pool):
    cs = all_circuits()
    names = [n for n in cs if n[0] in 'AB']
    for on in (False, True):
        sp.LIB = with_charge(LIB) if on else LIB
        for level in (1e-7, 1e-9):
            res = list(pool.map(lambda n: {'circuit': n, **measure(cs[n], [], 1.2, True, level)}, names))
            save(f'no wiring {level*1e9:g} nA'+' charge'*on, res)
            for r in res:
                print(f'{level*1e9:g} nA', 'charge' if on else 'without', r['circuit'], {k: round(x, 2) for k, x in r.items() if k != 'circuit'}, flush=True)


def fine(job):
    grid, name, item = job
    G.BLANK = cc.BLANK.get(grid, 0.0)
    nx, ny = map(int, grid.split('x'))
    bad, info = G.check(name, nx, ny, item)
    assert not bad
    ids = G.NET_IDS
    rev = {v: k for k, v in ids.items()} | {100: 'TOP'}
    maps = {l: np.repeat(np.repeat(m, 2, 0), 2, 1) for l, m in info['maps'].items()}
    c = ex.solve(maps, G.shapes(name, nx, ny, item)[1], [ids[n] for n in ('S', 'X', 'N', 'A', *MIDDLE) if (maps['active'] == ids[n]).any()], q=0.25)
    out = {}
    for (i, j), v in c.items():
        out.setdefault('-'.join(sorted((rev[i], rev[j]))), []).append(v)
    out = {k: float(np.mean(v)) for k, v in out.items()}
    line = 'R' if name in G.L.ON_VINIT else 'VDD'
    plate = ((info['maps']['gate1'] == ids['N']) & (info['maps']['gate2'] == ids[line])).sum()*G.Q**2
    out['-'.join(sorted(('N', line)))] -= ex.E0*ex.STACK['e_ci']/ex.STACK['ci']*plate
    return out


def mesh(grid, pool):
    found = json.loads((C.ROOT/f'output/cells_layouts_{grid}.json').read_text(encoding='utf-8'))
    data = json.loads((C.ROOT/f'output/cells_spice_{grid}.json').read_text(encoding='utf-8'))[MAIN]
    rows = [r for n in dict.fromkeys(r['circuit'] for r in data) for r in [x for x in data if x['circuit'] == n][:2]]
    with ProcessPoolExecutor(6) as procs:
        caps = list(procs.map(fine, [(grid, r['circuit'], found[r['circuit']]['layouts'][r['layout']]) for r in rows]))
    cov = 0.8-edge(False, 0.25)
    cs = all_circuits()
    res = list(pool.map(lambda z: {'circuit': z[0]['circuit'], 'layout': z[0]['layout'], 'before': {k: z[0]['result'][k] for k in ('droop', 'spread', 'VDD -0.1')},
                                   **measure(cs[z[0]['circuit'].split('/')[0]], named(z[1]), round(cov, 4), True, dual=C.double(z[0]['circuit']))}, zip(rows, caps)))
    save(f'mesh {grid}', res)
    for r in res:
        b = r['before']
        print(r['circuit'], r['layout'], f"drift {b['droop']:.2f}->{r['drift']:.2f} spread {b['spread']:.2f}->{r['spread']:.2f} VDD {b['VDD -0.1']:.2f}->{r['VDD -0.1']:.2f}", flush=True)


if __name__ == '__main__':
    with ThreadPoolExecutor(6) as pool:
        {'mesh': lambda: mesh('5x11', pool), 'overlap': overlap, 'dual': lambda: dual('5x11', pool), 'charge': lambda: charge(pool)}[sys.argv[1]]()
