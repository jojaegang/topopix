"""Count which one-phase circuits drop out at each phase, and why. Data for the tree figure of the first paper.

Every switch is on in exactly one phase and up to six switches are used. A case is a set of permanent wires
plus the switches with their phase. Phases are examined in the order initialization, programming, emission,
and a case is counted at the first rule that it breaks, in the order of REASONS.
Counting works on the sets of closed switches of one phase, not on whole circuits.
Usage: sieve_7t1c.py [--check]   (--check lists every circuit with up to three switches one by one and compares)
"""
import json
import sys
from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np

import enumerate_7t1c as e

OUT = Path(__file__).resolve().parents[1]/'output/paper1_sieve.json'
REASONS = {
    'init': ('short', 'oled', 'gate', 'plate'),
    'write': ('short', 'diode', 'td', 'oled', 'data', 'current'),
    'emit': ('short', 'path', 'td', 'gate', 'data', 'plate'),
    'reset': ('anode',),
}


def why_init(g):
    r = e.check_init(g)
    if r is None:
        td_on = e.partition([(n, v) for n, v in g.items()]+[('S', 'X')])
        return 'short' if not e.rails_ok(td_on) else 'oled'
    return 'gate' if r[0] != 'R' else 'plate' if not r[2] else None


def why_write(g):
    if g['N'] != g['X']:
        return 'diode'                                   # the threshold voltage is not read
    if g['S'] == g['X'] or g['P'] == g['N']:
        return 'td'                                      # driving TFT or capacitor shorted
    if g['A'] == g['X'] or g['A'] == g['S'] or e.level(g, 'A') in ('VDD', 'D'):
        return 'oled'
    r = e.check_write(g)
    return 'data' if r is None else 'current' if r[0] == 'current_sink' else None


def why_emit(g, mode, plate):
    if g['S'] != g['VDD'] or g['X'] != g['A']:
        return 'path'
    if e.level(g, 'X'):
        return 'td'                                      # the drain and the OLED sit on a line
    if sum(v == g['N'] for v in g.values()) > 1:
        return 'gate'
    if sum(v == g['D'] for v in g.values()) > 1:
        return 'data'
    p = e.level(g, 'P')
    return None if p and e.compatible(mode, plate, p) else 'plate'


def wire_sets():
    for s, x, p in product(((), (('S', 'VDD'),)), ((), (('X', 'A'),)), ((), *((('P', v),) for v in ('VDD', 'S', 'R')))):
        if not (s and p == (('P', 'S'),)):
            yield s+x+p


def edges_of(wires):
    nodes = [n for n in e.NODES if n not in {a for a, _ in wires}]
    return [p for p in combinations(nodes, 2) if not (p[0] in e.RAILS and p[1] in e.RAILS)]


def ways(free, room, phases):
    """Circuits that can still be completed: up to `room` more switches from `free` places."""
    return sum(comb(free, k)*phases**k for k in range(room+1)) if room >= 0 else 0


def sieve(wires, kmax):
    edges, start = edges_of(wires), e.partition(wires)
    m, tally, left = len(edges), Counter(), []
    sets = [(sum(1 << i for i in idx), len(idx), g) for idx, g in e.closed_sets(edges, start, kmax)]
    mask = np.array([s[0] for s in sets], dtype=np.int64); size = np.array([s[1] for s in sets])
    W = [why_write(g) for *_, g in sets]
    write_ok = {i: e.check_write(sets[i][2])[:3] for i, w in enumerate(W) if w is None}
    codes = {r: i for i, r in enumerate(REASONS['write'])}
    wcode = np.array([codes.get(w, -1) for w in W])
    tally['all'] = ways(m, kmax, 3)
    good = Counter()
    init = []
    for mk, k, g in sets:
        r = why_init(g)
        n = ways(m-k, kmax-k, 2)
        if r:
            tally['init', r] += n
        else:
            good['init'] += n
            init.append((mk, k, e.check_init(g)[1] == 'R'))
    tally['init', 'short'] += tally['all']-good['init']-sum(tally['init', r] for r in REASONS['init'])
    for im, ik, reset in init:
        fit = ((mask & im) == 0) & (size+ik <= kmax)
        seen = 0
        for w in range(kmax-ik+1):
            n = ways(m-ik-w, kmax-ik-w, 1)
            at = fit & (size == w)
            count = np.bincount(wcode[at]+1, minlength=len(codes)+1)
            seen += int(count.sum())*n
            good['write'] += int(count[0])*n
            for r, c in codes.items():
                tally['write', r] += int(count[c+1])*n
        tally['write', 'short'] += ways(m-ik, kmax-ik, 2)-seen
        for i in np.nonzero(fit & (wcode == -1))[0]:
            used, room = im | sets[i][0], kmax-ik-sets[i][1]
            mode, plate, anode = write_ok[i]
            rest = np.nonzero(((mask & used) == 0) & (size <= room))[0]
            tally['emit', 'short'] += ways(m-ik-sets[i][1], room, 1)-len(rest)
            for j in rest:
                r = why_emit(sets[j][2], mode, plate)
                if r:
                    tally['emit', r] += 1
                elif not (anode == 'R' or anode is None and reset):
                    tally['reset', 'anode'] += 1
                else:
                    left.append({'wires': ['='.join(w) for w in wires], **{p: ['-'.join(edges[b]) for b in range(m) if v >> b & 1]
                                 for p, v in (('init', im), ('write', sets[i][0]), ('emit', sets[j][0]))}})
    return tally, left


def one_by_one(wires, kmax):
    """The same count without any shortcut."""
    edges, tally, left = edges_of(wires), Counter(), 0
    shorted = lambda g: not e.rails_ok(g)
    for k in range(kmax+1):
        for idx in combinations(range(len(edges)), k):
            for phase in product(range(3), repeat=k):
                g = [e.partition([*wires, *(edges[i] for i, p in zip(idx, phase) if p == q)]) for q in range(3)]
                tally['all'] += 1
                r = 'short' if shorted(g[0]) else why_init(g[0])
                if r:
                    tally['init', r] += 1; continue
                r = 'short' if shorted(g[1]) else why_write(g[1])
                if r:
                    tally['write', r] += 1; continue
                mode, plate, anode = e.check_write(g[1])
                r = 'short' if shorted(g[2]) else why_emit(g[2], mode, plate)
                if r:
                    tally['emit', r] += 1; continue
                if anode == 'R' or anode is None and e.level(g[0], 'A') == 'R':
                    left += 1
                else:
                    tally['reset', 'anode'] += 1
    return tally, left


def run(kmax=6):
    total, left = Counter(), []
    for w in wire_sets():
        t, l = sieve(w, kmax)
        total += t; left += l
    return total, left


if __name__ == '__main__':
    if '--check' in sys.argv:
        small = 3
        slow, n = Counter(), 0
        for w in wire_sets():
            t, l = one_by_one(w, small)
            slow += t; n += l
        fast, l = run(small)
        assert slow == fast and n == len(l), (slow-fast, fast-slow)
        print(f'up to {small} switches: {slow["all"]:,} circuits examined one by one, same counts')
    total, left = run()
    remaining, rows = total['all'], {'all': total['all']}
    for phase, reasons in REASONS.items():
        lost = {r: total[phase, r] for r in reasons}
        remaining -= sum(lost.values())
        rows[phase] = {'rejected': lost, 'left': remaining}
        print(phase, lost, '->', f'{remaining:,}')
    assert remaining == len(left)
    known = {(tuple(r['wires']), frozenset(r['switches'])) for r in json.loads(e.OUT.read_text(encoding='utf-8'))
             if r['drive'] == 'simple' and r['anode_reset'] and r['mode'].startswith('voltage')}
    found = {(tuple(c['wires']), frozenset(c['init']+c['write']+c['emit'])) for c in left}
    print('connections left:', len(found), '| same as enumerate_7t1c.py:', found == known)
    OUT.write_text(json.dumps({**rows, 'circuits': left}, indent=1)+'\n', encoding='utf-8')
