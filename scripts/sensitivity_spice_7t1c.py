"""Do the conclusions of compare_spice_7t1c.py survive other values of the ASSUMED device parameters?

one    : one parameter at a time at both ends of its range, 100 nA
random : all parameters drawn together (Latin hypercube, fixed seed), and the current level and the leakage case too
Usage: sensitivity_spice_7t1c.py [one|random] [number of random draws]   -> output/sensitivity_7t1c.json
"""
import json
import math
import random
import sys
from concurrent.futures import ThreadPoolExecutor

import compare_spice_7t1c as cs

OUT = cs.ROOT/'output/sensitivity_7t1c.json'
# the OLED as parameters: von is its voltage at 100 nA, onn its ideality factor
cs.LIB = cs.LIB.replace('D(IS=1e-17 N=5.04)', 'D(IS={1e-7*exp(-von/(onn*0.025865))} N={onn})')+'\n.param von=3.0 onn=5.04\n'
assert '{onn}' in cs.LIB
BASE = dict(vt=2.0, kp=2.3e-6, ss=0.25, lam=0.01, cov=1.2, ctd=15, coled=200, von=3.0, onn=5.04)
RANGE = dict(vt=(1.0, 3.0), kp=(1.15e-6, 4.6e-6), ss=(0.15, 0.40), lam=(0.0, 0.05), cov=(0.4, 2.4), ctd=(5, 30), coled=(50, 400), von=(2.3, 3.7), onn=(3.0, 8.0))
LOG = {'kp', 'cov', 'coled', 'ctd'}
SIX = [c for c in cs.circuits() if c['name'] in ('A-R*', 'A-A', 'A-N', 'B-R*', 'B-A', 'B-N')]
assert len(SIX) == 6


def text(p):
    return ' '.join(f'{k}={v:.6g}'+('f' if k in ('cov', 'ctd', 'coled') else '') for k, v in p.items())


def one(job):
    p, level, leak, c = job
    kw = {'params': f'.param {cs.LEAKAGE[leak]} {text(p)}'}
    v = cs.solve(c, level, None, **kw)
    b = cs.run(c, v, v, **kw)
    if abs(b['iavg']/level-1) > 0.01:
        return None
    pct = lambda **k: 100*(cs.run(c, v, v, **kw, **k)['iavg']/b['iavg']-1)
    return {'vdata': v, 'drift': 100*(b['ilate']/b['iearly']-1), 'vdd': pct(vdd_step=-0.1), 'vth': max(abs(pct(dvt=0.3)), abs(pct(dvt=-0.3)))}


def main():
    part = next((a for a in sys.argv[1:] if a in ('one', 'random')), 'one')
    n = next((int(a) for a in sys.argv[1:] if a.isdigit()), 60)
    if part == 'one':
        cases = [('base', dict(BASE), 1e-7, 'aged60')]+[(f'{k}={v:g}', {**BASE, k: v}, 1e-7, 'aged60') for k, r in RANGE.items() for v in r]
    else:
        rng, cols = random.Random(1), {}
        for k, (a, b) in {**RANGE, 'level': (1e-8, 1e-7)}.items():
            u = [(i+rng.random())/n for i in range(n)]
            rng.shuffle(u)
            cols[k] = [a*(b/a)**x if k in LOG | {'level'} else a+(b-a)*x for x in u]
        cases = [(f'random {i}', {k: cols[k][i] for k in RANGE}, cols['level'][i], ('aged60', 'agedRT')[i % 2]) for i in range(n)]
    jobs = [(p, lv, lk, c) for _, p, lv, lk in cases for c in SIX]
    with ThreadPoolExecutor(4) as pool:
        res = iter(list(pool.map(one, jobs)))
    rows = [{'case': name, 'params': p, 'level': lv, 'leakage': lk, 'circuits': {c['name']: next(res) for c in SIX}} for name, p, lv, lk in cases]
    saved = json.loads(OUT.read_text(encoding='utf-8')) if OUT.exists() else {}
    saved[part] = rows
    OUT.write_text(json.dumps(saved, indent=1), encoding='utf-8')
    bad = 0
    print('case: drift [%] separate, anode-tied, gate-tied with Cst-VDD | VDD -0.1 V [%] worst Cst-VDD, best Cst-Vinit | worst Vth error')
    for r in rows:
        d = r['circuits']
        if None in d.values():
            print(r['case'], 'current not reachable')
            bad += 1
            continue
        order = all(d[s+'-A']['drift'] < d[s+'-R*']['drift'] < d[s+'-N']['drift'] for s in 'AB')
        a, b = max(abs(d['A-'+k]['vdd']) for k in ('R*', 'A', 'N')), min(abs(d['B-'+k]['vdd']) for k in ('R*', 'A', 'N'))
        ok = order and a < b
        bad += not ok
        print(f"{r['case']:14}", ' '.join(f"{d['A-'+k]['drift']:6.2f}" for k in ('R*', 'A', 'N')), f"ratio {d['A-R*']['drift']/d['A-A']['drift']:.2f} | {a:5.2f} {b:6.2f} | {max(x['vth'] for x in d.values()):.2f}", '' if ok else 'ORDER CHANGES')
    print(len(rows), 'cases,', bad, 'where the order changes or a current is out of reach')


if __name__ == '__main__':
    main()
