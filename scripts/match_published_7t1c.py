"""Look up published one-capacitor pixels (circuits/published_1c_pixels.json) in the enumeration.

Each circuit is written with the node names of enumerate_7t1c.py. The recount of crosscheck_7t1c.py
is run once per condition below, and the first condition whose list contains the circuit is shown.
A circuit that is only found after one switch is replaced by a wire is redundant by our rule.
A circuit found nowhere means that an assumption of the enumeration excludes it.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONDITIONS = [[], ['--allow-init-current'], ['--two-rails'], ['--internal-node']]


def child():
    import crosscheck_7t1c as cc
    keep, _ = cc.recount()

    def lookup(blocks, sw):
        hit = {(c[3], c[1]) for c in keep if c[0] == blocks and c[4] == sw and c[2] != 'current_sink'}
        reset = any(r for r, _ in hit)  # a circuit able to reset the anode is listed as such
        return [d+('' if reset else ', no anode reset') for d in ('simple', 'free') if (reset, d) in hit]

    out = []
    for row in json.loads((ROOT/'circuits/published_1c_pixels.json').read_text(encoding='utf-8')):
        names = {n for item in row['switches']+row['wires'] for n in item.replace('=', '-').split('-')}
        found = []
        if all(n in cc.RAILS+cc.FREE or n == 'M' and cc.INNER for n in names):
            blocks = tuple(cc.BIT[n] for n in cc.NODES)+((cc.BIT['M'],) if 'M' in names else ())
            for a, b in (w.split('=') for w in row['wires']):
                blocks = cc.join(blocks, cc.BIT[a] | cc.BIT[b])
            net = lambda n: next(b for b in blocks if b & cc.BIT[n])
            switches = frozenset(net(a) | net(b) for a, b in (s.split('-') for s in row['switches']))
            found = lookup(frozenset(blocks), switches)
            for s, name in zip([net(a) | net(b) for a, b in (s.split('-') for s in row['switches'])], row['switches']):
                if not found and 'M' in names:
                    wired, rest = cc.contract(blocks, switches, s)
                    found = [f'{len(rest)+1}T {d} after replacing {name} by a wire' for d in lookup(wired, frozenset(rest))]
        out.append(found)
    print(json.dumps(out))


def main():
    rows = json.loads((ROOT/'circuits/published_1c_pixels.json').read_text(encoding='utf-8'))
    hits = []
    for flags in CONDITIONS:
        r = subprocess.run([sys.executable, __file__, '--child', *flags], capture_output=True, text=True,
                           env={**os.environ, 'PYTHONUTF8': '1'}, check=True)
        hits.append(json.loads(r.stdout))
    for i, row in enumerate(rows):
        where = next((f"{h[i][0]}, {' '.join(f) or 'basic'}" for f, h in zip(CONDITIONS, hits) if h[i]), 'NOT FOUND')
        print(f"{len(row['switches'])+1}T {row['id']} Fig. {row['figure']}: {where}")


if __name__ == '__main__':
    child() if '--child' in sys.argv else main()
