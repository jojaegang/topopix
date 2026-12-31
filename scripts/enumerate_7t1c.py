"""Count p-type nT1C pixel connections up to 7T1C in three phases: init, write, emit.

One drive TFT, up to six ideal switches, one capacitor N-P, fixed VDD, one data line D,
one reference line R (Vinit/Vref). OLED must be dark in init and write, and Vth must be
sampled by joining the gate N and drain X. A switch on in all phases is a wire, so wires
are listed separately. Only irredundant connections are kept: no switch can be
deleted or replaced by a permanent wire.
Redundancy depends on the drive, so two classes are counted separately:
  simple: every switch is on in exactly one phase (three control lines);
  free:   a switch may be on in two phases (extra or overlapping control signals).
With --two-rails there are two low DC lines, R (gate reset) and Q (anode reset), at different
voltages: N must be reset to R and the last anode reset must be to Q. Cst may refer to either.
With --internal-node there is one more node M inside the pixel, tied to nothing by name.
Necessary conditions on ideal levels only; timing, leakage and voltage range are ignored.
"""
from collections import Counter
from itertools import combinations, product
from multiprocessing import Pool
from pathlib import Path
from math import comb
import json
import sys

import numpy as np

TWO_RAILS = '--two-rails' in sys.argv
OUT = Path(__file__).resolve().parents[1]/'output'/('connections_7t1c_two_rails.json' if TWO_RAILS else 'connections_7t1c.json')  # strict rule only
INNER = '--internal-node' in sys.argv
LOW = ('R', 'Q') if TWO_RAILS else ('R',)
RAILS = ('VDD', 'D', *LOW)
NODES = (*RAILS, 'A', 'N', 'S', 'X', 'P', *(['M'] if INNER else []))  # P is the capacitor plate opposite N
ANODE_RAIL = LOW[-1]
ALLOW_INIT_CURRENT = '--allow-init-current' in sys.argv
# All rows are written first, then the whole panel emits with the data lines at Vref,
# so P may stay on D (PixelAI, SID 2024, Fig. 6b). Otherwise D serves other rows in emission.
GLOBAL_EMISSION = '--global-emission' in sys.argv
# Data on P in write and VDD on P in emission also cancels Vth, but needs a data voltage above VDD.
PLATE_VDD = '--plate-vdd' in sys.argv
NO_DATA_INIT = '--no-data-init' in sys.argv  # P may not be connected to the data line in initialization
DRIVES = ('simple', 'free')
MODES = ('voltage_source', 'voltage_capacitor', 'current_sink')


def partition(pairs):
    g = {n: n for n in NODES}
    for a, b in pairs:
        if g[a] != g[b]:
            old, new = g[a], g[b]
            g = {n: new if r == old else r for n, r in g.items()}
    return g


def level(g, node):
    found = [r for r in RAILS if g[r] == g[node]]
    return found[0] if found else None


def rails_ok(g):
    return len({g[r] for r in RAILS}) == len(RAILS)


def check_emit(g):
    """Return the level of P, or None."""
    if not rails_ok(g) or g['S'] != g['VDD'] or g['X'] != g['A'] or level(g, 'X'):
        return None
    on_data = {n for n in NODES if g[n] == g['D']}-{'D'}
    if sum(v == g['N'] for v in g.values()) > 1 or on_data-({'P'} if GLOBAL_EMISSION else set()):
        return None
    return level(g, 'P')  # a floating P would not hold N


def check_write(g):
    """Return (mode, P level, anode level), or None."""
    if not rails_ok(g) or g['N'] != g['X'] or g['S'] == g['X'] or g['A'] == g['X'] or g['P'] == g['N']:
        return None
    if level(g, 'A') in ('VDD', 'D') or g['A'] == g['S']:
        return None
    source, gate, plate = level(g, 'S'), level(g, 'N'), level(g, 'P')
    anode = level(g, 'A')
    if gate == 'D' and source == 'VDD' and plate in ('VDD', *LOW):
        return 'current_sink', plate, anode
    if gate is None and source == 'D' and plate in ('VDD', *LOW):
        return 'voltage_source', plate, anode     # overdrive = VDD-Vdata
    if gate is None and source == 'VDD' and plate == 'D':
        return 'voltage_capacitor', plate, anode  # overdrive = Vdata-Vref when P returns to R
    return None


def check_init(g):
    """Return (N level, anode level, P level), or None.

    TD is assumed on, the worst case for shorts. With ALLOW_INIT_CURRENT only switch
    shorts are rejected, so a current VDD-TD-R may flow during init (e.g. US12010873B2 Fig. 7).
    """
    td_on = g if ALLOW_INIT_CURRENT else partition([(n, r) for n, r in g.items()]+[('S', 'X')])
    if not rails_ok(td_on) or level(td_on, 'A') in ('VDD', 'D'):
        return None
    return level(g, 'N'), level(g, 'A'), level(g, 'P')


def compatible(mode, plate_write, plate_emit):
    return plate_emit in (*LOW, *(['D'] if GLOBAL_EMISSION else []), *(['VDD'] if PLATE_VDD else [])) if mode == 'voltage_capacitor' else plate_emit == plate_write


def popcount(a):
    return np.array([bin(int(v)).count('1') for v in a])


def closed_sets(edges, start, kmax):
    """Yield (indices, partition) for every set of closed switches that keeps the rails apart."""
    stack = [((), start)]
    while stack:
        idx, g = stack.pop()
        yield idx, g
        if len(idx) == kmax:
            continue
        for i in range(idx[-1]+1 if idx else 0, len(edges)):
            a, b = g[edges[i][0]], g[edges[i][1]]
            if a == b and INNER:
                continue  # a switch across nodes already joined can stay off in this phase
            new = {n: b if r == a else r for n, r in g.items()}
            if rails_ok(new):
                stack.append(((*idx, i), new))


def least(rows):
    """Keep the smallest switch sets among those with the same result.

    A larger set gives a circuit that contains the smaller one, so no minimal circuit is lost.
    """
    kept = {}
    for mask, *result in sorted(rows, key=lambda r: bin(r[0]).count('1')):
        group = kept.setdefault(tuple(result), [])
        if not any(m & mask == m for m in group):
            group.append(mask)
    return [(m, *result) for result, group in kept.items() for m in group]


def enumerate_wires(wires, kmax):
    fused = {a for a, _ in wires}
    nodes = [n for n in NODES if n not in fused]
    edges = [e for e in combinations(nodes, 2) if not (e[0] in RAILS and e[1] in RAILS)]
    emits, writes, inits = [], [], {False: [], True: []}
    for idx, g in closed_sets(edges, partition(wires), kmax):
        mask = sum(1 << i for i in idx)
        e = check_emit(g)
        if e:
            emits.append((mask, e))
        w = check_write(g)
        if w:
            writes.append((mask, *w))
        i = check_init(g)
        if i:
            for need in (False, True):
                # With P floating, pulling N down leaves the Cst voltage of the last frame,
                # and the write undoes the reset (seen in ngspice).
                if (i[0] == 'R' and i[2] and not (NO_DATA_INIT and i[2] == 'D')) or not need:
                    inits[need].append((mask, i[1] == ANODE_RAIL))
    if INNER:
        emits, writes, inits = least(emits), least(writes), {k: least(v) for k, v in inits.items()}
    init = {k: (np.array([m for m, _ in v], dtype=np.int64), np.array([r for _, r in v], dtype=bool)) for k, v in inits.items()}
    bits = np.array([bin(i).count('1') for i in range(1 << 16)], dtype=np.int8)
    count = lambda a: bits[a & 0xffff]+bits[(a >> 16) & 0xffff]+bits[(a >> 32) & 0xffff]+bits[a >> 48]  # up to 49 edges
    tally = Counter(sets=sum(comb(len(edges), k)*6**k for k in range(kmax+1)), init=len(inits[False]), write=len(writes), emit=len(emits),
                    init_voltage=len(inits[True]), write_voltage=sum(w[1] != 'current_sink' for w in writes))  # the paper gives the voltage-programmed numbers
    found = {}  # (mode, reset, drive) -> mask -> set of (init, write, emit)
    for (em, ep), (wm, mode, wp, wr) in product(emits, writes):
        if not compatible(mode, wp, ep) or bin(em | wm).count('1') > kmax:
            continue
        masks, resets = init[mode != 'current_sink']
        union = masks | em | wm
        ok = (count(union) <= kmax) & ((masks & em & wm) == 0)
        tally['joined'] += int(ok.sum())
        tally['joined_voltage'] += int(ok.sum()) if mode != 'current_sink' else 0
        disjoint = ok & ((masks & (em | wm)) == 0) & ((em & wm) == 0)
        for reset, drive in product((True,) if TWO_RAILS else (False, True), DRIVES):
            sel = disjoint if drive == 'simple' else ok
            if reset:
                sel = sel & (wr == ANODE_RAIL if wr else resets)  # the last reset counts
            bucket = found.setdefault((mode, reset, drive), {})
            for u, m in zip(union[sel].tolist(), masks[sel].tolist()):
                bucket.setdefault(u, set()).add((m, wm, em))
    names = lambda m: ['-'.join(edges[i]) for i in range(len(edges)) if m >> i & 1]
    rows = []
    for (mode, reset, drive), bucket in found.items():
        minimal = []
        for u in sorted(bucket, key=lambda v: bin(v).count('1')):
            if not any(v & u == v for v in minimal):
                minimal.append(u)
        for u in minimal:
            drives = bucket[u]
            best = min(drives, key=lambda d: (sum(bin(v).count('1') for v in d), d))
            rows.append({'transistors': bin(u).count('1')+1, 'mode': mode, 'anode_reset': reset, 'drive': drive,
                         'wires': ['='.join(w) for w in wires], 'switches': names(u),
                         'example': dict(zip(('init', 'write', 'emit'), map(names, best)))})
    return rows, tally


def wire_replaceable(row, index):
    """True if one switch can become a permanent wire and the result still works."""
    for sw in row['switches']:
        a, b = sw.split('-')
        for old, new in ((a, b), (b, a)):
            if old != 'M' and (old, new) not in (('S', 'VDD'), ('X', 'A'), ('P', 'S'), ('P', 'VDD'), ('P', 'R'), ('P', 'Q'), ('P', 'D')):
                continue
            rest = [tuple(new if n == old else n for n in e.split('-')) for e in row['switches'] if e != sw]
            have = {frozenset(e) for e in rest}
            wires = frozenset(row['wires']+([] if old == 'M' else [f'{old}={new}']))  # M just takes the other name
            if wires >= {'P=S', 'S=VDD'}:
                wires = wires-{'P=S'} | {'P=VDD'}  # the same net
            key = (row['mode'], row['anode_reset'], row['drive'], wires)
            if any(other <= have for other in index.get(key, ())):
                return True
    return False


def main(kmax=6):
    rows, total = [], Counter()
    # Emission allows no other wires: S=VDD, X=A, and P on a DC line or on S.
    plates = ['VDD', 'S', *LOW, *(['D'] if GLOBAL_EMISSION else [])]
    jobs = [(s+x+p, kmax) for s, x, p in product(((), (('S', 'VDD'),)), ((), (('X', 'A'),)), ((), *((('P', v),) for v in plates)))
            if not (s and p == (('P', 'S'),))]  # that is P=VDD
    with Pool() as pool:
        for found, tally in pool.starmap(enumerate_wires, jobs, chunksize=1):
            rows += found
            total += tally
    index = {}
    for r in rows:
        index.setdefault((r['mode'], r['anode_reset'], r['drive'], frozenset(r['wires'])), []).append({frozenset(e.split('-')) for e in r['switches']})
    rows = [r for r in rows if not wire_replaceable(r, index)]
    rows.sort(key=lambda r: (r['transistors'], r['drive'], r['mode'], r['anode_reset'], r['wires'], r['switches']))
    # one connection per line keeps the file small enough to read
    if not (ALLOW_INIT_CURRENT or GLOBAL_EMISSION or INNER or PLATE_VDD or NO_DATA_INIT):
        OUT.write_text('[\n'+',\n'.join(json.dumps(r) for r in rows)+'\n]\n', encoding='utf-8')
    print('funnel', dict(total))
    for drive, reset in product(DRIVES, (True,) if TWO_RAILS else (False, True)):
        print(drive, '/ anode reset', 'required' if reset else 'not required')
        for mode in MODES:
            c = Counter(r['transistors'] for r in rows if (r['drive'], r['mode'], r['anode_reset']) == (drive, mode, reset))
            print(f'  {mode:18}', ' '.join(f'{n}T:{c[n]}' for n in range(3, kmax+2)))
    return rows


if __name__ == '__main__':
    main()
