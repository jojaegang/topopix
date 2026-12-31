"""Compare 7T1C connections in ngspice with one assumed device model.

The circuits are the six of Fig. 2. Names: A or B = Cst to VDD or Vinit, then the initialization (R* separate-switch,
A anode-tied, N gate-tied). With R* the anode is reset during write, otherwise together with the gate.

The connections are read from output/connections_7t1c.json. Every circuit gets the same TFT
sizes, capacitor, supplies and timing. Its data voltage is first solved so that the OLED current
averaged over the emission phase equals the target, then one condition is changed at a time.
Only the off leakage is measured (published); the rest of circuits/assumed_ltps.lib is assumed,
so read differences, not absolute values.
Usage: compare_spice_7t1c.py [aged60|agedRT|freshRT] [--20hz] [name=value ...]
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
NGSPICE = os.environ.get('NGSPICE', str(Path.home()/'Spice64/bin/ngspice_con.exe'))
LIB = (ROOT/'circuits/assumed_ltps.lib').read_text(encoding='utf-8')
OUT = ROOT/'output/spice_7t1c.json'

# Supplies, scan levels, TFT sizes and Cst (in the library) follow the 7T1C baseline, Table 1, of
# Moon and Jeon, Electronics 2026, 15, 2226. The leakage cases are fits to its Fig. 1.
VDD, VSS, VINIT, VLOW, VHIGH = 4.6, -3.0, -3.0, -7.0, 8.0
T_PHASE, T_GAP, T_EDGE = 5e-6, 1e-6, 0.2e-6  # init and write pulses, gaps between them
FRAME1, FRAME = 1e-3, 1/(20 if '--20hz' in sys.argv else 60)  # a short previous frame, then the measured one
LEVELS = (100e-9, 10e-9, 1e-9)
LEAKAGE = {  # fits to Moon and Jeon 2026: bias-aged TFT at 60 C and room temperature, fresh TFT
    'aged60': 'ic=1.485f ilk=29.56f vlk=2.32 kg=0.09',
    'agedRT': 'ic=1.070f ilk=1.852f vlk=1.86 kg=0.066',
    'freshRT': 'ic=0 ilk=3.96f vlk=0.75 kg=0.58',
}
WHITE = 100e-9


def circuits():
    rows = json.loads((ROOT/'output/connections_7t1c.json').read_text(encoding='utf-8'))
    out = []
    for r in rows:
        if r['mode'] != 'voltage_source' or not r['anode_reset'] or r['transistors'] != 7 or r['drive'] != 'simple':
            continue
        sw = {frozenset(s.split('-')) for s in r['switches']}
        has = lambda a, b: frozenset((a, b)) in sw
        meet = 'R*' if not has('A', 'N') else ('N' if has('R', 'N') else 'A')
        store = 'B' if 'P=R' in r['wires'] else 'A'
        phase = {}
        for s in sw:
            if s & {'D'} or s == {'N', 'X'}:
                phase[s] = 'write'
            elif s == {'R', 'A'} and meet == 'R*':
                phase[s] = 'write'
            elif s in ({'R', 'N'}, {'A', 'N'}, {'R', 'A'}):
                phase[s] = 'init'
            else:
                phase[s] = 'emit'
        out.append({'name': f'{store}-{meet}', 'wires': dict(w.split('=') for w in r['wires']), 'phase': phase})
    return sorted(out, key=lambda c: c['name'])


def pwl(points):
    return 'PWL('+' '.join(f'{t:.9g} {v:.9g}' for t, v in points)+')'


def pulse(windows, on, off, start):
    pts = [(0, start)]
    for a, b in windows:
        pts += [(a, off), (a+T_EDGE, on), (b, on), (b+T_EDGE, off)]
    return pwl(pts)


def netlist(c, vdata, vprev, dvt=0.0, vdd=0.0, vdd_step=0.0, vinit=0.0, vinit_step=0.0, data_step=0.0,
            params='', caps=(), dual=None, tmax=100e-6):
    """*_step values are added only after the measured write has finished. caps: (net, net, fF).
    dual: None, or (cshield, cgate in fF, optional far ends): every switch on N (to those ends) becomes two TFTs in series, whose middle
    node has cshield to VDD and cgate to its control line on top of the overlaps in the model."""
    starts = (5e-6, 5e-6+FRAME1)
    ini = [(t+T_GAP, t+T_GAP+T_PHASE) for t in starts]
    wri = [(b+T_GAP, b+T_GAP+T_PHASE) for _, b in ini]
    off = [(t, b+T_GAP) for t, (_, b) in zip(starts, wri)]
    t_emit = off[1][1]
    end = t_emit+FRAME
    after = wri[1][1]+T_GAP/2
    mid = (off[0][1]+starts[1])/2
    net = {n: n for n in ('VDD', 'D', 'R', 'A', 'N', 'S', 'X', 'P')} | c['wires']
    lines = [LIB, params, f'Vdd VDD 0 {pwl([(0, VDD+vdd), (after, VDD+vdd), (after+T_EDGE, VDD+vdd+vdd_step)])}',
             f'Vr R 0 {pwl([(0, VINIT+vinit), (after, VINIT+vinit), (after+T_EDGE, VINIT+vinit+vinit_step)])}',
             f'Vss VSS 0 {VSS}', f'Vd D 0 {pwl([(0, vprev), (mid, vprev), (mid+T_EDGE, vdata), (after, vdata), (after+T_EDGE, vdata+data_step)])}',
             f'Vi init 0 {pulse(ini, VLOW, VHIGH, VHIGH)}', f'Vw write 0 {pulse(wri, VLOW, VHIGH, VHIGH)}',
             f'Ve emit 0 {pulse(off, VHIGH, VLOW, VLOW)}', 'Bh hold 0 V=min(v(emit),v(init))', f'XTD {net["X"]} N {net["S"]} ptd dvt={dvt}']
    for i, (s, ph) in enumerate(sorted(c['phase'].items(), key=lambda kv: sorted(kv[0]))):
        a, b = sorted(s)
        other = b if a == 'N' else a
        if dual and 'N' in s and (len(dual) < 3 or other in dual[2]):
            m = f'M{other}'
            lines += [f'XT{i+1}a N {ph} {m} psw', f'XT{i+1}b {m} {ph} {other} psw',
                      f'Cs{i+1} {m} VDD {dual[0]+1e-3:.4f}f', f'Cg{i+1} {m} {ph} {dual[1]+1e-3:.4f}f',
                      f'.meas tran mid{other.lower()} FIND v({m}) AT={t_emit+2e-3:.9g}']
        else:
            lines.append(f'XT{i+1} {a} {ph} {b} psw')
    fixed = {'VDD', 'D', 'R', 'VSS', 'init', 'write', 'emit'}
    lines += [f'Cp{i} {a} {b} {v:.6g}f' for i, (a, b, v) in enumerate(caps) if a != b and not {a, b} <= fixed]
    lines += [f'Cst N {net["P"]} {{cst}}', 'Vm A AO 0', 'Doled AO VSS oled', 'Coled A VSS {coled}',
              '.options gmin=1e-16 abstol=1e-16 vntol=1e-8 reltol=1e-5 chgtol=1e-19',
              '.ic v(N)=2 v(A)=0',
              f'.tran 1u {end:.9g} 0 {tmax:.9g} uic',
              f'.meas tran iavg AVG i(Vm) FROM={t_emit:.9g} TO={end:.9g}',
              f'.meas tran iearly AVG i(Vm) FROM={t_emit+2e-3:.9g} TO={t_emit+2.5e-3:.9g}',
              f'.meas tran ilate AVG i(Vm) FROM={end-0.5e-3:.9g} TO={end:.9g}',
              f'.meas tran imax MAX i(Vm) FROM={t_emit+2e-3:.9g} TO={end:.9g}',
              f'.meas tran imin MIN i(Vm) FROM={t_emit+2e-3:.9g} TO={end:.9g}',
              f'.meas tran qoff INTEG i(Vm) FROM={starts[1]+T_EDGE:.9g} TO={t_emit:.9g}',
              f'.meas tran ipeak MAX i(Vm) FROM={starts[1]+T_GAP/2:.9g} TO={t_emit:.9g}',
              f'.meas tran ninit FIND v(N) AT={ini[1][1]:.9g}', f'.meas tran ainit FIND v(A) AT={ini[1][1]:.9g}',
              f'.meas tran nwrite FIND v(N) AT={wri[1][1]:.9g}', f'.meas tran nemit FIND v(N) AT={t_emit+2e-3:.9g}',
              '.end']
    return '* '+c['name']+'\n'+'\n'.join(lines)+'\n'


RETRIES = []  # runs that needed another integration setting to converge


def run(c, vdata, vprev, **kw):
    text = netlist(c, vdata, vprev, **kw)
    for extra in ('', 'method=gear', 'method=gear trtol=1', 'trtol=1'):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp)/'p.cir'
            f.write_text(text.replace('.options ', f'.options {extra} '), encoding='utf-8')
            r = subprocess.run([NGSPICE, '-b', str(f)], capture_output=True, text=True, errors='replace', timeout=60)
        m = {k: float(v) for k, v in re.findall(r'^(\w+)\s*=\s*([-+0-9.eE]+)', r.stdout, re.M)}
        if 'iavg' in m and 'nemit' in m and 'aborted' not in r.stdout+r.stderr:
            if extra:
                RETRIES.append((c['name'], vdata, extra))
            return m
    raise RuntimeError(c['name']+'\n'+r.stdout[-1500:]+r.stderr[-1500:])


def solve(c, target, vprev, **kw):
    """Data voltage that gives the target average current; the current falls or rises monotonically."""
    up = 'S' in c['wires']  # data through the capacitor: more data voltage, more current
    lo, hi = (VINIT-1.0, VINIT+4.0) if up else (VDD-4.5, VDD+1.0)

    def error(v):
        return math.log(max(run(c, v, v if vprev is None else vprev, **kw)['iavg'], 1e-18)/target)
    if error(lo)*error(hi) > 0:  # leakage alone is above the target
        return lo if up else hi
    return brentq(error, lo, hi, xtol=1e-5, rtol=1e-6)


def study(c, params=''):
    kw = {'params': params}
    white = solve(c, WHITE, None, **kw)
    res = {'name': c['name'], 'levels': {}}
    for level in LEVELS:
        v = white if level == WHITE else solve(c, level, white, **kw)
        base = run(c, v, white, **kw)
        if abs(base['iavg']/level-1) > 0.01:  # leakage alone exceeds the target
            res['levels'][f'{level*1e9:g} nA'] = {'unreachable': True, 'base': base}
            continue
        pct = lambda **k: 100*(run(c, v, white, **kw, **k)['iavg']/base['iavg']-1)
        res['levels'][f'{level*1e9:g} nA'] = {
            'vdata': v, 'base': base,
            'vth +0.3 V': pct(dvt=0.3), 'vth -0.3 V': pct(dvt=-0.3),
            'droop in frame': 100*(base['ilate']/base['iearly']-1),
            'VDD -0.1 V always': pct(vdd=-0.1), 'VDD -0.1 V after write': pct(vdd_step=-0.1),
            'Vinit +0.1 V always': pct(vinit=0.1), 'Vinit +0.1 V after write': pct(vinit_step=0.1),
            'previous frame dark': 100*(run(c, v, VDD+0.4 if 'S' not in c['wires'] else VINIT-0.4, **kw)['iavg']/base['iavg']-1)}
    return res


def main():
    cs = circuits()
    params = ' '.join(a for a in sys.argv[1:] if '=' in a)  # e.g. cst=300f
    case = next((a for a in sys.argv[1:] if a in LEAKAGE), 'aged60')
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 4)-2)) as pool:
        results = list(pool.map(lambda c: study(c, f'.param {LEAKAGE[case]} {params}'), cs))
    label = f'{case} {1/FRAME:.0f} Hz'
    if not params:
        saved = json.loads(OUT.read_text(encoding='utf-8')) if OUT.exists() else {}
        saved = saved if isinstance(saved, dict) else {}
        saved[label] = results
        OUT.write_text(json.dumps(saved, indent=1), encoding='utf-8')
    keys = [k for k in results[0]['levels']['100 nA'] if k not in ('vdata', 'base')]
    for level in results[0]['levels']:
        print(f'\n{label} {level} {params}: change of frame-average OLED current [%]')
        print('circuit  Vdata  '+' | '.join(keys)+' | OLED charge while off / frame [%]')
        for r in results:
            d = r['levels'][level]
            if 'unreachable' in d:
                print(f"{r['name']:7} target current not reachable")
                continue
            dark = 100*d['base']['qoff']/(d['base']['iavg']*FRAME)
            print(f"{r['name']:7} {d['vdata']:6.3f}  "+' '.join(f'{d[k]:9.3f}' for k in keys)+f' {dark:9.4f}')


if __name__ == '__main__':
    main()
