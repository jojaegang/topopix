"""Layouts of the 7T1C circuits in the cell of the paper, 27.5 x 55 um (462 ppi, two subpixels per square pixel).

The cell holds a grid of five columns and eleven rows and an empty strip (compare_cells.py).
Circuits that rarely fit get more attempts, to have at least 12 layouts (RARE).
Results: output/cells_layouts_GRID.json   Usage: search_cells.py [grid ...] [attempts=N] [steps=N] [names of circuits]
"""
import json
import sys
import time

import layout_search_7t1c as L

OUT = 'output/cells_layouts_{}.json'  # one file per cell, several cells can be searched at once
# the circuits of the paper: the anode is reset during programming with separate switches (R*), as in Fig. 2(a) and (d)
PAPER = ('A-R*', 'A-A', 'A-N', 'B-R*', 'B-A', 'B-N', 'A-R*/2', 'A-A/1', 'A-A/2')
CELLS = {'5x11': PAPER}
RARE = {'5x11': {'A-R*/2': 900, 'A-A/1': 300, 'A-A/2': 300}}
KEEP = 60  # layouts stored per circuit and cell


def main():
    opt = dict(a.split('=') for a in sys.argv[1:] if '=' in a)
    steps = int(opt.get('steps', 6000))
    for grid in [g for g in CELLS if g in sys.argv] or CELLS:
        nx, ny = map(int, grid.split('x'))
        out = L.ROOT/OUT.format(grid)
        for name in [n for n in CELLS[grid] if n in sys.argv] or CELLS[grid]:
            t = time.time()
            attempts = int(opt.get('attempts', RARE.get(grid, {}).get(name, 120)))
            runs = [[{**f, 'weight': wn} for f in L.search(name, nx, ny, attempts//3, steps, wn, seed)]
                    for seed, wn in enumerate((0.5, 2.0, 5.0), 101)]  # not the seeds of the earlier searches
            found = [f[k] for k in range(max(map(len, runs))) for f in runs if k < len(f)]  # best of each weight first
            saved = json.loads(out.read_text(encoding='utf-8')) if out.exists() else {}
            saved[name] = {'attempts': attempts, 'steps': steps, 'routed': len(found), 'layouts': found[:KEEP]}
            out.write_text(json.dumps(saved), encoding='utf-8')
            print(f'{grid} {name:6} {len(found)}/{attempts}  {time.time()-t:.0f} s', flush=True)


if __name__ == '__main__':
    main()
