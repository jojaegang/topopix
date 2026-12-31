"""Compare the six 6T1C circuits of Fig. S1 in ngspice under the conditions of compare_spice_7t1c.py.

Names: A or B = Cst to VDD or Vinit, then 6 and the node of the initialization TFT (A, N, X).
N-X is on in initialization and programming, X-A in initialization and emission. Their control signals are off in the gaps.
Usage: compare_spice_6t1c.py [main|joined|random|one]   -> output/spice_6t1c.json
main   : the leakage cases, refresh rates, and current levels of the 7T1C comparison
joined : 60 C, 60 Hz, with N-X kept on between initialization and programming
random, one : the draws of sensitivity_spice_7t1c.py (read from output/sensitivity_7t1c.json) for the 6T1C circuits
"""
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import compare_spice_7t1c as cs

OUT = cs.ROOT/'output/spice_6t1c.json'
JOINED = False
_netlist = cs.netlist


def netlist(c, *a, **k):
    text = _netlist(c, *a, **k)
    if not any(p == 'comp' for p in c['phase'].values()):
        return text
    both = 'Bc comp 0 V=min(v(init),v(write))'
    if JOINED:  # on from the start of initialization to the end of programming
        t = [(s+cs.T_GAP, s+3*cs.T_GAP-cs.T_GAP+2*cs.T_PHASE) for s in (5e-6, 5e-6+cs.FRAME1)]
        both = f'Vc comp 0 {cs.pulse(t, cs.VLOW, cs.VHIGH, cs.VHIGH)}'
    assert text.count('\nBh hold') == 1
    return text.replace('\nBh hold', '\n'+both+'\nBh hold')


cs.netlist = netlist


def circuits():
    rows = json.loads((cs.ROOT/'output/connections_7t1c.json').read_text(encoding='utf-8'))
    line = {('init',): 'init', ('write',): 'write', ('emit',): 'emit', ('init', 'write'): 'comp', ('init', 'emit'): 'hold'}
    out = []
    for r in rows:
        if r['mode'] == 'voltage_source' and r['anode_reset'] and r['transistors'] == 6 and r['drive'] == 'free':
            phase = {frozenset(s.split('-')): line[tuple(p for p in ('init', 'write', 'emit') if s in r['example'][p])] for s in r['switches']}
            node, = [n for s in phase if 'R' in s for n in s-{'R'}]
            out.append({'name': f"{'B' if r['wires'] == ['P=R'] else 'A'}-6{node}", 'wires': dict(w.split('=') for w in r['wires']), 'phase': phase})
    assert len(out) == 6
    return sorted(out, key=lambda c: c['name'])


def save(key, value):
    saved = json.loads(OUT.read_text(encoding='utf-8')) if OUT.exists() else {}
    saved[key] = value
    OUT.write_text(json.dumps(saved, indent=1), encoding='utf-8')


def show(label, results):
    for level in results[0]['levels']:
        print(f'\n{label} {level}\ncircuit   drift  VDDstep VDDalw Vinitstep  Vth+   Vth-  prev | N, A after init | light while off / frame [%]')
        for r in results:
            d = r['levels'][level]
            if 'unreachable' in d:
                print(f"{r['name']:6} not reachable")
                continue
            b = d['base']
            print(f"{r['name']:6}", ' '.join(f'{d[k]:7.2f}' for k in ('droop in frame', 'VDD -0.1 V after write', 'VDD -0.1 V always', 'Vinit +0.1 V after write', 'vth +0.3 V', 'vth -0.3 V', 'previous frame dark')),
                  f"| {b['ninit']:.3f} {b['ainit']:.3f} | {100*b['qoff']/(b['iavg']*cs.FRAME):.4f}")


def main():
    global JOINED
    part = next((a for a in sys.argv[1:] if a in ('main', 'joined', 'random', 'one')), 'main')
    six = circuits()
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 4)-4)) as pool:
        if part in ('main', 'joined'):
            JOINED = part == 'joined'
            for hz, leaks in ((60, ('aged60', 'agedRT', 'freshRT')), (20, ('aged60', 'agedRT'))) if part == 'main' else ((60, ('aged60',)),):
                cs.FRAME = 1/hz
                jobs = [(l, c) for l in leaks for c in six]
                res = list(pool.map(lambda j: cs.study(j[1], f'.param {cs.LEAKAGE[j[0]]} '), jobs))
                for i, l in enumerate(leaks):
                    label = f'{l} {hz} Hz'+(' joined' if JOINED else '')
                    save(label, res[6*i:6*i+6])
                    show(label, res[6*i:6*i+6])
        else:
            import sensitivity_spice_7t1c as sens  # also makes the OLED a parameter of the model
            rows = json.loads(sens.OUT.read_text(encoding='utf-8'))[part]
            jobs = [(r['params'], r['level'], r['leakage'], c) for r in rows for c in six]
            res = iter(list(pool.map(sens.one, jobs)))
            out = [{'case': r['case'], 'circuits': {c['name']: next(res) for c in six}} for r in rows]
            save(part, out)
            for r, o in zip(rows, out):
                s, d = r['circuits'], o['circuits']
                print(f"{r['case']:14} 7T sep {s['A-R*']['drift']:6.2f} anode {s['A-A']['drift']:6.2f} | 6T", ' '.join(f"{k} {v['drift']:6.2f}" if v else f'{k} none' for k, v in d.items()),
                      '| VDD', ' '.join(f"{v['vdd']:.1f}" for v in d.values() if v), '| Vth', f"{max(v['vth'] for v in d.values() if v):.2f}")


if __name__ == '__main__':
    main()
