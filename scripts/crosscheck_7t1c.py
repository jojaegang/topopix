"""Recount the 7T1C connections with a different algorithm and compare with enumerate_7t1c.py.

enumerate_7t1c.py lists the valid connections of each phase and joins them. This script
never does that. It takes every way to wire the nodes permanently, then repeatedly picks one
required connection that is still open and tries every switch leaving that net. A valid
circuit must contain such a switch, so no irredundant circuit can be missed.
The electrical rules are rewritten here from the text, not imported. The assumptions are the
same, so agreement checks the counting, not the physics.

Flags --two-rails, --allow-init-current and --global-emission have the same meaning.
--internal-node adds one unnamed node M inside the pixel, such as the middle of a dual-gate TFT
with a third TFT on it, and lists the circuits that need it.
--seven-switches allows seven switches with single-phase switching and prints the counts only.
"""
import sys
import time
from collections import Counter
from itertools import combinations, product
from multiprocessing import Pool

TWO = '--two-rails' in sys.argv
CURRENT = '--allow-init-current' in sys.argv
GLOBAL = '--global-emission' in sys.argv
INNER = '--internal-node' in sys.argv
SEVEN = '--seven-switches' in sys.argv
KMAX = 7 if SEVEN else 6
LOW = ['R', 'Q'] if TWO else ['R']
RAILS = ['VDD', 'D', *LOW]
FREE = ['A', 'N', 'S', 'X', 'P']
NODES = RAILS+FREE
BIT = {n: 1 << i for i, n in enumerate([*NODES, 'M'])}
RAILBITS = sum(BIT[r] for r in RAILS)
I, W, E = 0, 1, 2
PHASES = {'simple': (1, 2, 4), 'free': (1, 2, 4, 3, 5, 6)}  # bit p set: on in phase p
if SEVEN:
    del PHASES['free']


def cases():
    """Yield (mode, reset, required, forbidden); each entry is (phase, node, node)."""
    dark = [(W, 'A', n) for n in ('VDD', 'D', 'S', 'X')]+[(I, 'A', n) for n in ('VDD', 'D')]
    keep = [(E, 'N', n) for n in NODES if n != 'N']+[(E, 'X', r) for r in RAILS]
    off_data = [(E, 'D', n) for n in FREE if not (GLOBAL and n == 'P')]
    sample = [(W, 'S', 'X'), (W, 'P', 'N')]
    base_req = [(E, 'S', 'VDD'), (E, 'X', 'A'), (W, 'N', 'X')]
    base_bad = dark+keep+off_data+sample
    float_n = [(W, 'N', r) for r in RAILS]
    if TWO:
        resets = [(True, [(W, 'A', 'Q')], []), (True, [(I, 'A', 'Q')], [(W, 'A', 'R')])]
    else:
        resets = [(False, [], []), (True, [(W, 'A', 'R')], []), (True, [(I, 'A', 'R')], [])]
    inputs = []
    for v in ['VDD', *LOW]:
        hold = [(W, 'P', v), (E, 'P', v)]
        inputs.append(('voltage_source', [(I, 'N', 'R'), (W, 'S', 'D'), *hold], float_n))
        inputs.append(('current_sink', [(W, 'S', 'VDD'), (W, 'N', 'D'), *hold], []))
    for v in LOW+(['D'] if GLOBAL else [])+(['VDD'] if '--plate-vdd' in sys.argv else []):  # see enumerate_7t1c.py
        inputs.append(('voltage_capacitor', [(I, 'N', 'R'), (W, 'S', 'VDD'), (W, 'P', 'D'), (E, 'P', v)], float_n))
    for (mode, req, bad), (reset, rreq, rbad) in product(inputs, resets):
        # Voltage input: Cst must be recharged in init, so P sits on some line as well.
        for held in [[]] if mode == 'current_sink' else [[(I, 'P', r)] for r in RAILS if not (r == 'D' and '--no-data-init' in sys.argv)]:
            yield mode, reset, base_req+req+rreq+held, base_bad+bad+rbad


def wirings():
    """Every partition of the nodes that keeps the rails apart."""
    def grow(blocks, rest):
        if not rest:
            yield tuple(blocks)
            return
        b = BIT[rest[0]]
        for i in range(len(blocks)):
            yield from grow(blocks[:i]+[blocks[i] | b]+blocks[i+1:], rest[1:])
        yield from grow(blocks+[b], rest[1:])
    for blocks in grow([BIT[r] for r in RAILS], FREE):
        yield blocks
        if INNER:
            yield (*blocks, BIT['M'])  # wired to anything, M is not a new node


def join(blocks, touch):
    """Merge every block that meets the mask touch."""
    merged, out = 0, []
    for b in blocks:
        if b & touch:
            merged |= b
        else:
            out.append(b)
    return (*out, merged)


def violates(nets, bad, phase):
    seen = nets
    if phase == I and not CURRENT:  # the drive TFT may be on, so S and X count as joined
        seen = join(nets, BIT['S'] | BIT['X'])
    for b in seen:
        r = b & RAILBITS
        if r & (r-1):
            return True
        for p, m in bad:
            if p == phase and b & m == m:
                return True
    return False


def merges_left(nets, need, phase):
    """Merges still required in a phase. One switch gives at most one per phase it is on."""
    n = len(nets)
    for p, a, b in need:
        if p == phase:
            nets = join(nets, a | b)
    return n-len(nets)


def search(args):
    blocks, drive = args
    pairs = [(a | b) for a, b in combinations(blocks, 2)]
    found = {}
    for mode, reset, req, bad in cases():
        need = [(p, BIT[a], BIT[b]) for p, a, b in req]
        ban = [(p, BIT[a] | BIT[b]) for p, a, b in bad]
        if any(violates(blocks, ban, p) for p in (I, W, E)):
            continue
        out = found.setdefault((mode, reset), set())
        seen = set()
        stack = [((), (blocks, blocks, blocks))]
        while stack:
            chosen, nets = stack.pop()
            best = None
            for p, a, b in need:
                net = next(n for n in nets[p] if n & a)
                if net & b:
                    continue
                used = {c[0] for c in chosen}
                options = [(i, s) for i, pair in enumerate(pairs) if i not in used and pair & net and pair & ~net
                           for s in PHASES[drive] if s >> p & 1]
                if best is None or len(options) < len(best):
                    best = options
            if best is None:
                out.add(frozenset(i for i, _ in chosen))
                continue
            left = [merges_left(nets[p], need, p) for p in (I, W, E)]
            room = KMAX-len(chosen)
            if max(left) > room or sum(left) > room*(1 if drive == 'simple' else 2):
                continue
            for i, s in best:
                new = tuple(sorted((*chosen, (i, s))))
                if new in seen:
                    continue
                seen.add(new)
                after = list(nets)
                for p in (I, W, E):
                    if s >> p & 1:
                        after[p] = join(nets[p], pairs[i])
                        if violates(after[p], ban, p):
                            break
                else:
                    stack.append((new, tuple(after)))
    result = {}
    for key, sets in found.items():
        least = []
        for u in sorted(sets, key=len):
            if not any(v <= u for v in least):
                least.append(u)
        if least:
            result[key] = {frozenset(pairs[i] for i in u) for u in least}
    return blocks, drive, result


def contract(blocks, switches, pair):
    merged = join(blocks, pair)
    rest = {m for m in (sum(b for b in merged if b & s) for s in switches) if m not in merged}
    if pair & BIT['M']:  # M became another name of an existing node
        merged = tuple(b & ~BIT['M'] for b in merged)
        rest = {s & ~BIT['M'] for s in rest}
    return frozenset(merged), rest


def recount():
    jobs = [(b, d) for b in wirings() for d in PHASES]
    with Pool() as pool:
        results = pool.map(search, jobs, chunksize=1)
    table = {(frozenset(b), d, *k): v for b, d, r in results for k, v in r.items()}
    keep = set()
    for (blocks, *key), circuits in table.items():
        for sw in circuits:
            for s in sw:
                wired, rest = contract(tuple(blocks), sw, s)
                if any(v <= rest for v in table.get((wired, *key), ())):
                    break
            else:
                keep.add((blocks, *key, sw))
    return keep, len(jobs)//2


def from_first_script():
    import enumerate_7t1c as first
    out = set()
    for r in first.main():
        used = 'M' in '-'.join(r['switches']).split('-')
        blocks = tuple(BIT[n] for n in NODES)+((BIT['M'],) if used else ())
        for w in r['wires']:
            a, b = w.split('=')
            blocks = join(blocks, BIT[a] | BIT[b])
        net = lambda n: next(b for b in blocks if b & BIT[n])
        sw = frozenset(net(a) | net(b) for a, b in (s.split('-') for s in r['switches']))
        assert len(sw) == len(r['switches'])
        out.add((frozenset(blocks), r['drive'], r['mode'], r['anode_reset'], sw))
    return out


def show(c):
    name = lambda m: '='.join(n for n in BIT if m & BIT[n])
    split = lambda s: ' - '.join(name(b) for b in c[0] if b & s)
    return f"{len(c[4])+1}T {c[1]} {c[2]} reset={c[3]}: {', '.join(split(s) for s in c[4])}"


if __name__ == '__main__':
    start = time.time()
    mine, n = recount()
    mid = time.time()
    mine = {c for c in mine if BIT['M'] not in c[0] or any(s & BIT['M'] for s in c[4])}  # no idle M
    if INNER:
        new = [c for c in mine if BIT['M'] in c[0]]
        old = [c for c in mine if BIT['M'] not in c[0]]
        print(f'wirings {n}, {mid-start:.1f} s; without M {len(old)}, using M {len(new)}')
        print(dict(sorted(Counter((c[1], c[2], c[3], f'{len(c[4])+1}T') for c in new).items())))
        for c in sorted(map(show, new)):
            print('  ', c)
    print(f'wirings {n}, recount {mid-start:.1f} s')
    print('recount', dict(sorted(Counter((c[1], c[2], c[3], f'{len(c[4])+1}T') for c in mine).items())))
    if SEVEN:
        sys.exit()
    other = from_first_script()
    print(f'recount {len(mine)}, first script {len(other)}, common {len(mine & other)}')
    for label, diff in (('only in recount', mine-other), ('only in first script', other-mine)):
        print(label, len(diff))
        for c in sorted(map(show, diff))[:20]:
            print('  ', c)
    sys.exit(mine != other)
