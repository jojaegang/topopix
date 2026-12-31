"""Simulate the layouts of search_cells.py with their extracted capacitances (method of compare_layouts_7t1c.py).

Every layout passes the shape check first. main: 60 C, 60 Hz, 100 nA, 12 layouts per circuit. other: the three other
conditions, 6 layouts. shield: dual-gate circuits with a thicker dielectric between the gate layers, 6 layouts.
Results: output/cells_spice_GRID.json   Usage: compare_cells.py GRID [main] [other] [shield]
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from statistics import median

import compare_layouts_7t1c as C
import compare_spice_7t1c as sp
import layout_geometry_7t1c as G
from search_cells import CELLS

BLANK = {'5x11': 2.5}  # um, empty strip beside the grid
MAIN = '60C60Hz100nA'
SHIELD = ('ci=0.2', 'ci=0.3', 'ci=0.45', 'ci=0.6')


def caps(job):
    grid, name, item, stack = job
    G.BLANK = BLANK.get(grid, 0.0)
    return C.parasitics(name, *map(int, grid.split('x')), item, stack)  # raises when the shape check fails


def distinct(grid, found, count, stack, pool):
    """[(circuit, index, caps)] of the first layouts with different capacitances; mirrored drawings count once."""
    jobs = [(n, i) for n, v in found.items() for i in range(min(len(v['layouts']), 2*count))]
    res = pool.map(caps, [(grid, n, found[n]['layouts'][i], stack) for n, i in jobs], chunksize=2)
    out, seen = {n: [] for n in found}, set()
    for (n, i), c in zip(jobs, res):
        key = (n, *sorted(round(v, 3) for v in c.values()))
        if key not in seen and len(out[n]) < count:
            seen.add(key)
            out[n].append((n, i, c))
    return [r for v in out.values() for r in v]


def main():
    grid, parts = sys.argv[1], sys.argv[2:]
    found = json.loads((C.ROOT/f'output/cells_layouts_{grid}.json').read_text(encoding='utf-8'))
    found = {n: found[n] for n in CELLS.get(grid, found)}
    circuits = {c['name']: c for c in [*sp.circuits(), *C.six_circuits()]}
    out = C.ROOT/f'output/cells_spice_{grid}.json'
    dual = {n: v for n, v in found.items() if '/' in n}
    runs = [(MAIN, found, 12, {}, ('aged60', 60, 100e-9))]*('main' in parts)
    if 'other' in parts:
        runs += [(k, found, 6, {}, v) for k, v in C.CONDITIONS.items()]
    if 'shield' in parts:
        runs += [(k, dual, 6, {'ci': float(k[3:])}, ('aged60', 60, 100e-9)) for k in SHIELD]
    with ProcessPoolExecutor(6) as procs, ThreadPoolExecutor(6) as pool:
        for label, group, count, stack, (leak, hz, level) in runs:
            t = time.time()
            sp.FRAME = 1/hz
            jobs = distinct(grid, group, count, stack, procs)
            t1 = time.time()
            res = pool.map(lambda j: C.simulate(circuits[j[0].split('/')[0]], j[2], 'A', leak, levels=(level,), dual=C.double(j[0])), jobs)
            rows = [{'circuit': n, 'layout': i, 'caps fF': {'-'.join(k): round(v, 4) for k, v in c.items()}, 'result': next(iter(r.values()))}
                    for (n, i, c), r in zip(jobs, res)]
            saved = json.loads(out.read_text(encoding='utf-8')) if out.exists() else {}
            saved[label] = rows
            out.write_text(json.dumps(saved, indent=1), encoding='utf-8')
            print(f'\n{grid} {label}: extraction {t1-t:.0f} s, simulation {time.time()-t1:.0f} s, retries {len(sp.RETRIES)}', flush=True)
            show(rows)


def show(rows):
    keys = ('droop', 'spread', 'vth +0.3', 'data +1 V', 'VDD -0.1')
    print('circuit  n | '+' | '.join(keys))
    for n in dict.fromkeys(r['circuit'] for r in rows):
        col = lambda k: (lambda s: f'{median(s):7.2f} [{s[0]:.2f}..{s[-1]:.2f}]')(sorted(r['result'][k] for r in rows if r['circuit'] == n))
        print(f'{n:6} {sum(r["circuit"] == n for r in rows):2} |', ' | '.join(col(k) for k in keys), flush=True)


if __name__ == '__main__':
    main()
