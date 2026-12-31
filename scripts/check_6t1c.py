"""Checks behind the 6T1C comparison: another Vinit, a leakage that hardly depends on the voltage, and the leakage per switch on N.

Usage: check_6t1c.py   -> output/check_6t1c.json
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import compare_spice_6t1c as six
import compare_spice_7t1c as cs

FLAT = 'ic=50f ilk=1e-21 vlk=2.32 kg=0'  # 50 fA per switch above a few tenths of a volt


def main():
    cases = {'base': (cs.LEAKAGE['aged60'], -3.0), 'Vinit -1 V': (cs.LEAKAGE['aged60'], -1.0), '50 fA': (FLAT, -3.0)}
    circuits = [c for c in cs.circuits() if c['name'] in ('A-R*', 'A-A', 'A-N')]+[c for c in six.circuits() if c['name'][0] == 'A']
    out = {}
    for name, (leak, vinit) in cases.items():
        cs.VINIT = vinit

        def job(c):
            p = f'.param {leak} '
            v = cs.solve(c, 1e-7, None, params=p)
            b = cs.run(c, v, v, params=p)
            return {'drift': 100*(b['ilate']/b['iearly']-1), 'reached': abs(b['iavg']/1e-7-1) < .01, 'N': b['nemit'], 'early spread': None}
        with ThreadPoolExecutor(6) as pool:
            out[name] = dict(zip((c['name'] for c in circuits), pool.map(job, circuits)))
        print(name, {k: (round(v['drift'], 2), v['reached']) for k, v in out[name].items()})
    for v in out.values():
        for r in v.values():
            r.pop('early spread')
    (cs.ROOT/'output/check_6t1c.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
    s = json.loads(six.OUT.read_text(encoding='utf-8'))
    t = json.loads((cs.ROOT/'output/sensitivity_7t1c.json').read_text(encoding='utf-8'))
    rat = {k: [] for k in ('A-R*', 'A-A')}
    vdd, same, vth = [], [], []
    for part in ('one', 'random'):
        for a, b in zip(t[part], s[part]):
            assert a['case'] == b['case']
            for cst in 'AB':
                for node in 'AX':
                    for k in rat:
                        rat[k].append(a['circuits'][k.replace('A', cst, 1)]['drift']/b['circuits'][f'{cst}-6{node}']['drift'])
                same.append(b['circuits'][f'{cst}-6N']['drift']/a['circuits'][f'{cst}-R*']['drift'])
            vdd.append(min(abs(b['circuits'][f'B-6{n}']['vdd']) for n in 'ANX')/max(abs(b['circuits'][f'A-6{n}']['vdd']) for n in 'ANX'))
            vth.append(max(x['vth'] for x in b['circuits'].values()))
    print(len(vdd), 'cases; drift ratio to 6T at A or X:', {k: (round(min(v), 2), round(max(v), 2)) for k, v in rat.items()},
          '| 6T at N / separate', round(min(same), 3), round(max(same), 3), '| VDD ratio', round(min(vdd), 1), '| worst Vth', round(max(vth), 2))
    m = json.loads(cs.OUT.read_text(encoding='utf-8'))
    for label in [k for k in s if k in m]:
        old, new = ({r['name']: r['levels'] for r in x[label]} for x in (m, s))
        for lv in old['A-R*']:
            f = lambda d, n: None if 'unreachable' in d[n][lv] else round(d[n][lv]['droop in frame'], 2)
            print(label, lv, 'sep', f(old, 'A-R*'), 'anode', f(old, 'A-A'), '6T A/N/X', f(new, 'A-6A'), f(new, 'A-6N'), f(new, 'A-6X'))


if __name__ == '__main__':
    main()
