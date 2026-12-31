"""Simulate a circuit with the extracted capacitances of a layout in ngspice (used by compare_cells.py).

For every distinct layout that passes the shape check, extract the capacitances, then simulate
the circuit with them. Cst itself is held at 50 fF (its dielectric would be tuned), so layouts differ
only in the parasitic part. TFT gate overlaps: 0.8 fF per side in total (Moon and Jeon 2026),
of which 0.43 fF is the field of the drawn shapes and is already extracted.
The middle nodes of dual-gate switches have only extracted capacitances.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median

import compare_spice_7t1c as sp
import extract_caps_7t1c as ex
import layout_search_7t1c as ls

ROOT = Path(__file__).resolve().parents[1]
CST, COV, COV_DRAWN = 50.0, 0.8, 0.43
CONDITIONS = {'60C20Hz': ('aged60', 20, 100e-9), '60C1nA': ('aged60', 60, 1e-9), 'room': ('agedRT', 60, 100e-9)}


def double(name):
    """dual argument of the netlist: the far ends of the double-gate switches on N."""
    ends = ''.join(ls.NETS[n] for i in ls.DUAL.get(name, ()) for n in ls.CIRCUITS[name][i][1:] if n != ls.N)
    return (0, 0, ends) if ends else None


def parasitics(name, nx, ny, item, stack):
    c, info = ex.extract(name, nx, ny, item, stack=stack)
    s = {**ex.STACK, **stack}
    c['N', 'R' if name in ls.ON_VINIT else 'VDD'] -= ex.E0*s['e_ci']/s['ci']*info['plate um2']
    return c


def simulate(circuit, c, top, leak='aged60', ideal=False, levels=(sp.WHITE,), dual=None):
    """Frame-average current changes in %, at each level."""
    caps = [] if ideal else [tuple(top if n == ex.TOP else n for n in k)+(v,) for k, v in c.items()]
    kw = {'caps': caps, 'dual': dual, 'params': f'.param {sp.LEAKAGE[leak]} cst={CST}f cov={COV if ideal else COV-COV_DRAWN:.3f}f'}
    white = sp.solve(circuit, sp.WHITE, None, **kw)
    out = {}
    for level in levels:
        v = white if level == sp.WHITE else sp.solve(circuit, level, white, **kw)
        base = sp.run(circuit, v, white, **kw)
        if abs(base['iavg']/level-1) > 0.01:
            raise ValueError(f"{circuit['name']}: target current not reached")
        pct = lambda **k: 100*(sp.run(circuit, v, white, **kw, **k)['iavg']/base['iavg']-1)
        out[f'{level*1e9:g} nA'] = {
            'vdata': v, 'droop': 100*(base['ilate']/base['iearly']-1), 'spread': 100*(base['imax']-base['imin'])/base['iavg'],
            'middle': {k[3:]: x for k, x in base.items() if k.startswith('mid')}, 'kick V': base['nemit']-base['nwrite'],
            'vth +0.3': pct(dvt=0.3), 'data +1 V': pct(data_step=1.0),
            'VDD -0.1': pct(vdd_step=-0.1)}
    return out


def six_circuits():
    import compare_spice_6t1c as six  # adds the control line that is on in initialization and programming
    out = six.circuits()
    for c in out:
        names = ls.lines(c['name'])
        c['phase'] = {frozenset((ls.NETS[a], ls.NETS[b])): names[k] for k, a, b in ls.CIRCUITS[c['name']]}
    return out
