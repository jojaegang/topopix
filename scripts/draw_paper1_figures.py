"""Draw the figures of the first paper from the results saved in output/.

Print width 165 mm (6.5 in, the text width of the one-column layout), Arial 8 pt, all lines 1 pt except the 0.5-pt box of Cst in the layouts. Coordinates are millimetres.
Only the listed switches are drawn, so the circuits follow the enumeration.
Scan[n−1], Scan[n], and EM are the control lines of the switches that are on during initialization, programming, and emission.
The 6T1C circuits, whose switches may be on in two phases, show the phases as 1, 2, 3 instead.
Optional arguments: folder for PNG previews, then names of single figures.
"""
import json
import math
import sys
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'manuscript/figures'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'svg.fonttype': 'none', 'svg.hashsalt': 'paper1',
                     'lines.linewidth': 1, 'patch.linewidth': 1, 'axes.linewidth': 1, 'xtick.major.width': 1, 'ytick.major.width': 1,
                     'xtick.minor.width': 1, 'ytick.minor.width': 1, 'xtick.minor.size': 0, 'ytick.minor.size': 0, 'legend.frameon': False,
                     'axes.spines.top': False, 'axes.spines.right': False})
INK, KEY, MUTE, OFF = '#000000', '#1f5f99', '#666666', '#b8b8b8'
COLOR = {'R': '#257de0', 'A': '#f47230', 'N': '#00b894'}  # initialization: separate, anode-tied, gate-tied
W, PANEL_W, PANEL_H, LEFT, TOP = 165, 53.1, 53, 5.5, 6
VDD, VSS, S, TD, NX, RX, A = 47, 6, 38.5, 34, 29.5, 21.5, 13.5  # heights
R_X, N_X, MAIN, D_X = 3.5, 21, 35, 48.2                       # horizontal positions


class Panel:
    def __init__(self, ax, x, y):
        self.ax, self.x, self.y = ax, x, y

    def line(self, *pts, c=INK):
        self.ax.plot([self.x+p[0] for p in pts], [self.y+p[1] for p in pts], color=c, lw=1,
                     solid_capstyle='round', solid_joinstyle='round')

    def text(self, x, y, s, **k):
        self.ax.text(self.x+x, self.y+y, s, **{'ha': 'center', 'va': 'center', **k})

    def dot(self, x, y):
        self.ax.add_patch(plt.Circle((self.x+x, self.y+y), .55, fc=INK, ec='none', zorder=5))

    def tft(self, x, y, label, horizontal=False, c=INK, up=False):
        """p-type TFT with terminals 3 mm from the centre. The gate is on the left, below, or above (up)."""
        d = -1 if up else 1
        at = (lambda u, v: (x+v, y+d*u)) if horizontal else (lambda u, v: (x+u, y+v))
        for s in (1, -1):
            self.line(at(0, 3*s), at(0, 1.7*s), at(-1, 1.7*s), c=c)
        self.line(at(-1, 2.1), at(-1, -2.1), c=c)
        self.line(at(-1.8, 1.7), at(-1.8, -1.7), c=c)
        cx, cy = at(-2.35, 0)
        self.ax.add_patch(plt.Circle((self.x+cx, self.y+cy), .5, fc='white', ec=c, lw=1, zorder=4))
        if label is not None:
            self.line(at(-2.9, 0), at(-3.8 if horizontal else -3.5, 0), c=c)
            if horizontal:
                self.text(x, y-4.2*d, label, va='bottom' if up else 'top', color=c)
            else:
                self.text(x-3.9, y, label, ha='right', color=c)


def panel(ax, x, y, letter, row, note, lines=('1', '2', '3')):
    """One circuit with the initialization switches in blue."""
    p = Panel(ax, x, y)
    on = {s: ','.join(k for k, phase in zip(lines, ('init', 'write', 'emit')) if s in row['example'][phase])
          for s in row['switches']}
    drawn = set()

    def switch(name, *place, **k):
        drawn.add(name)
        p.tft(*place, on[name], **k)

    # supply, driving TFT, OLED: common to all circuits
    p.line((17, VDD), (42, VDD)); p.text(MAIN, VDD+2, 'VDD')
    p.line((MAIN-6, VSS), (MAIN+4.5, VSS)); p.text(MAIN+5.5, VSS, 'VSS', ha='left')
    p.line((R_X, VSS), (R_X, VDD)); p.text(R_X, VDD+2, 'Vinit')
    p.line((D_X, VSS), (D_X, VDD)); p.text(D_X, VDD+2, 'Vdata')
    p.line((MAIN, VDD), (MAIN, VDD-1)); switch('VDD-S', MAIN, VDD-4); p.line((MAIN, VDD-7), (MAIN, TD+3))
    p.tft(MAIN, TD, None); p.text(MAIN+1.5, TD, 'TD', ha='left')
    p.line((MAIN-2.9, TD), (N_X, TD)); p.line((MAIN, TD-3), (MAIN, A+7)); switch('A-X', MAIN, A+4); p.line((MAIN, A+1), (MAIN, 11.7))
    p.ax.add_patch(plt.Polygon([(p.x+MAIN+d, p.y+h) for d, h in ((-2, 11.7), (2, 11.7), (0, 8.5))], fc='white', ec=INK, lw=1))
    p.line((MAIN-2, 8.5), (MAIN+2, 8.5)); p.line((MAIN, 8.5), (MAIN, VSS)); p.text(MAIN+3.5, 10, 'OLED', ha='left')
    p.line((MAIN, S), (MAIN+5, S)); switch('D-S', MAIN+8, S, horizontal=True, up=lines[0] != '1'); p.line((MAIN+11, S), (D_X, S))
    p.line((N_X, TD), (N_X, NX), (N_X+5, NX)); switch('N-X', N_X+8, NX, horizontal=True); p.line((N_X+11, NX), (MAIN, NX))
    for n, px, py, dx, dy in (('N', N_X, TD, 1.6, 1.8), ('S', MAIN, S, -1.8, 0), ('X', MAIN, NX, 1.8, 0), ('A', MAIN, A, 1.8, 0)):
        p.dot(px, py); p.text(px+dx, py+dy, n, weight='bold')

    # storage capacitor
    if row['wires'] == ['P=VDD']:
        p.line((N_X, TD), (N_X, 40.9)); p.line((N_X, 42.1), (N_X, VDD))
        p.line((N_X-2.2, 40.9), (N_X+2.2, 40.9)); p.line((N_X-2.2, 42.1), (N_X+2.2, 42.1)); p.text(N_X-2.8, 41.5, 'Cst', ha='right')
    else:
        assert row['wires'] == ['P=R']
        p.line((N_X, TD), (N_X, 40), (13.6, 40)); p.line((12.4, 40), (R_X, 40)); p.dot(R_X, 40)
        p.line((13.6, 37.8), (13.6, 42.2)); p.line((12.4, 37.8), (12.4, 42.2)); p.text(13, 44, 'Cst')

    # initialization switches
    low = 13
    for name, h, end in (('R-N', TD, N_X), ('R-X', RX, MAIN), ('R-A', A, MAIN)):
        if name in on:
            p.line((R_X, h), (low-3, h), c=KEY); switch(name, low, h, horizontal=True, c=KEY); p.line((low+3, h), (end, h), c=KEY)
            p.dot(R_X, h); p.dot(end, h)
    if 'A-N' in on:
        p.line((N_X, NX), (N_X, 24.5), c=KEY); switch('A-N', N_X, 21.5, c=KEY); p.line((N_X, 18.5), (N_X, A), c=KEY)
        p.dot(N_X, NX); p.dot(N_X, A) if 'R-A' in on else p.line((N_X, A), (MAIN, A), c=KEY)
    assert drawn == set(row['switches']), (drawn, row['switches'])
    p.text(.5, VDD+4.8, letter, weight='bold', ha='left')
    p.text(PANEL_W/2, 2, note, color=INK if note != NOT_FOUND else MUTE)


NOT_FOUND = 'No published example found'
SCAN = ('Scan[n−1]', 'Scan[n]', 'EM')


def load(name):
    return json.loads((ROOT/f'output/{name}.json').read_text(encoding='utf-8'))


def canvas(height, width=W):
    fig = plt.figure(figsize=(width/25.4, height/25.4))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, width); ax.set_ylim(0, height); ax.axis('off')
    return fig, ax


def figure(columns, notes, keys, drive):
    rows = load('connections_7t1c')
    count = len(keys[0])+4
    pick = {(r['wires'][0], frozenset(r['switches'])-{'VDD-S', 'D-S', 'N-X', 'A-X'}): r for r in rows
            if r['drive'] == drive and r['anode_reset'] and r['mode'] == 'voltage_source' and len(r['switches']) == count}
    assert len(pick) == 6
    height = TOP+2*PANEL_H
    fig, ax = canvas(height)
    for c, title in enumerate(columns):
        ax.text(LEFT+(c+.5)*PANEL_W, height-2.5, title, ha='center', va='center')
    for r, (wire, label) in enumerate((('P=VDD', 'Cst connected to VDD'), ('P=R', 'Cst connected to Vinit'))):
        y = (1-r)*PANEL_H
        ax.text(2.5, y+PANEL_H/2, label, rotation=90, ha='center', va='center')
        for c, key in enumerate(keys):
            panel(ax, LEFT+c*PANEL_W, y, 'abcdef'[3*r+c], pick.pop((wire, frozenset(key))), notes[r][c], *([SCAN] if drive == 'simple' else []))
    assert not pick
    return fig


PASS, FAIL = '#257de0', '#d9483b'
NODE = {'VDD': (13.7, 19.5), 'P': (7.4, 16.5), 'S': (13.7, 13.8), 'N': (7.4, 10.2), 'X': (13.7, 6.8), 'A': (13.7, 1.5), 'R': (3.2, 4.4), 'D': (21.2, 13.8)}
SIEVE = (  # phase, rule, closed switches and permanent wires of one example per card, wrong switches, missing connection
    ('init', 'Initialization', 'N and Cst are set\nand the OLED is off', (
        ('Kept', (), 'R-N R-A', 'P-VDD', '', ''),
        ('Lines shorted', ('short',), 'R-N R-X D-S', 'P-VDD', 'R-X D-S', ''),
        ('OLED may turn on', ('oled',), 'R-N VDD-S A-X', 'P-VDD', 'VDD-S A-X', ''),
        ('Gate not initialized', ('gate',), 'R-A', 'P-VDD', '', 'R-N'),
        ('Cst plate floating', ('plate',), 'R-N R-A', '', '', 'P-VDD'))),
    ('write', 'Programming', 'Cst voltage depends\non Vdata and Vth', (
        ('Kept', (), 'D-S N-X', 'P-VDD', '', ''),
        ('Vth not sensed', ('diode',), 'D-S', 'P-VDD', '', 'N-X'),
        ('Short circuit', ('short', 'td'), 'D-S N-X VDD-S', 'P-VDD', 'VDD-S', ''),
        ('Data not stored', ('data', 'current'), 'N-X', 'P-VDD', '', 'D-S'),
        ('OLED may turn on', ('oled',), 'D-S N-X A-X', 'P-VDD', 'A-X', ''))),
    ('emit', 'Emission', 'TD drives the OLED\nand N is isolated', (
        ('Kept', (), 'VDD-S A-X', 'P-VDD', '', ''),
        ('No current path', ('path',), 'A-X', 'P-VDD', '', 'VDD-S'),
        ('Short to a line', ('short', 'td'), 'VDD-S A-X R-A', 'P-VDD', 'R-A', ''),
        ('Cst plate not held', ('plate',), 'A-X', 'S-VDD', '', 'P-R'),
        ('Gate not isolated', ('gate', 'data'), 'VDD-S A-X A-N', 'P-VDD', 'A-N', ''))))


def graph(ax, x, y, edges):
    """Nodes of the pixel with the given connections: (name, color, dashed)."""
    at = lambda n: (x+NODE[n][0], y+NODE[n][1])
    (sx, sy), (dx, dy), (nx, ny), (px, py), (ax_, ay) = map(at, 'SXNPA')
    line = lambda xs, ys, c, z=1, **k: ax.plot(xs, ys, color=c, lw=1, zorder=z, solid_capstyle='round', **k)
    line([sx, dx], [sy, dy], OFF)                                     # driving TFT: channel and gate
    ax.add_patch(plt.Rectangle((sx-.9, (sy+dy)/2-1.6), 1.8, 3.2, fc='#d5dae1', ec='none', zorder=1.5))
    line([nx, sx-1.7], [ny, (sy+dy)/2], OFF); line([sx-1.7]*2, [(sy+dy)/2-1.4, (sy+dy)/2+1.4], OFF)
    mid = (ny+py)/2                                                   # storage capacitor
    for s in (-1, 1):
        line([nx-1.5, nx+1.5], [mid+.5*s]*2, OFF); line([nx, nx], [mid+.5*s, py if s > 0 else ny], OFF)
    for name, color, dashed in edges:
        (x0, y0), (x1, y1) = map(at, name.split('-'))
        line([x0, x1, x1] if name == 'P-R' else [x0, x1], [y0, y0, y1] if name == 'P-R' else [y0, y1], color, 3, **({'ls': (0, (2, 1.6))} if dashed else {}))
    for n in 'NSXAP':
        ax.add_patch(plt.Circle(at(n), 1.75, fc='white', ec='#5b6675', lw=1, zorder=4))
        ax.text(at(n)[0], at(n)[1]-.1, n, ha='center', va='center_baseline', zorder=5)
    for n, t, w in (('VDD', 'VDD', 6.6), ('R', 'Vinit', 6), ('D', 'Vdata', 7.6)):
        px_, py_ = at(n)
        ax.add_patch(FancyBboxPatch((px_-w/2+1, py_-.7), w-2, 1.4, boxstyle='round,pad=1,rounding_size=1', fc='#e6eaf0', ec='none', zorder=4))
        ax.text(px_, py_-.1, t, ha='center', va='center_baseline', zorder=5)


def rounded(ax, x, y, w, h, fc, ec='none', z=0):
    ax.add_patch(FancyBboxPatch((x+1.5, y+1.5), w-3, h-3, boxstyle='round,pad=1.5,rounding_size=1.5', fc=fc, ec=ec, lw=1, zorder=z))


def fig_tree():
    """Fig. 1: where the one-phase circuits drop out, with one example per reason."""
    data = load('paper1_sieve')
    import enumerate_7t1c as e
    import sieve_7t1c as sv
    split = lambda s: [tuple(p.split('-')) for p in s.split()]
    trunk, cw, band, last = 33, 26.4, 37, 50
    H = 6+3*band+last
    fig, ax = canvas(H)
    left = data['all']
    cx = trunk/2-1
    width = lambda n: 1.55*math.log10(n)
    ax.text(cx, H-3, f'{left:,}', ha='center', va='center', weight='bold')
    x = trunk+.6
    for text, color, style, step in (('Valid connection', PASS, '-', 34), ('Invalid connection', FAIL, '-', 36), ('Missing connection', FAIL, (0, (2, 1.6)), 37.5), ('Direct wire', INK, '-', 0)):
        ax.plot([x, x+6], [H-3]*2, color=color, lw=1, ls=style); ax.text(x+7.5, H-3, text, ha='left', va='center'); x += step
    y = H-6
    for k, (phase, title, rule, cards) in enumerate(SIEVE):
        y -= band
        if k:
            wide = left > 1e5
            ax.text(cx if wide else cx+width(left)/2+1, y+band-5.5, f'{left:,}', ha='center' if wide else 'left', va='center', weight='bold', zorder=6)
        lost, after = data[phase]['rejected'], data[phase]['left']
        ax.add_patch(plt.Polygon([(cx-width(left)/2, y+band-(0 if k == 0 else 3)), (cx+width(left)/2, y+band-(0 if k == 0 else 3)),
                                  (cx+width(after)/2, y-3), (cx-width(after)/2, y-3)], fc='#cfe2f8', ec='none', zorder=1))
        # the branch to the rejected circuits runs above the cards
        top, first = y+band-1.6, trunk+1.5*cw
        ax.plot([trunk-2, trunk-.6, trunk-.6, trunk+4.5*cw], [y+22, y+22, top, top], color=FAIL, lw=1, solid_joinstyle='round', zorder=1)
        for c in range(1, 5):
            ax.annotate('', (trunk+(c+.5)*cw, y+band-4.3), (trunk+(c+.5)*cw, top), arrowprops=dict(arrowstyle='-|>,head_width=.12,head_length=.22', lw=1, color=FAIL, shrinkA=0, shrinkB=0))
        ax.plot([trunk-2, trunk+.8], [y+14]*2, color=PASS, lw=1)
        rounded(ax, 0, y+7, trunk-2, 18, '#f4f8fd', PASS, 2)
        ax.text(cx, y+21.4, title, ha='center', va='center', weight='bold', zorder=3)
        ax.text(cx, y+13.7, rule, ha='center', va='center', linespacing=1.15, zorder=3)
        assert set(lost) == {r for c in cards for r in c[1]}
        for c, (name, why, closed, wires, wrong, missing) in enumerate(cards):
            x = trunk+c*cw
            # the drawn example must fail (or pass) for the stated reason
            g = e.partition(split(closed)+split(wires))
            got = {'init': lambda: 'short' if not e.rails_ok(g) else sv.why_init(g), 'write': lambda: 'short' if not e.rails_ok(g) else sv.why_write(g),
                   'emit': lambda: 'short' if not e.rails_ok(g) else sv.why_emit(g, 'voltage_source', 'VDD')}[phase]()
            assert (got in why) if why else got is None, (phase, name, got)
            rounded(ax, x+.6, y+.8, cw-1.2, band-5.2, '#fdf1ef' if why else '#eaf3fd')
            graph(ax, x+.7, y+6.7, [(w, INK, False) for w in wires.split()]
                  + [(s, FAIL if s in wrong.split() else PASS, False) for s in closed.split()] + ([(missing, FAIL, True)] if missing else []))
            ax.text(x+cw/2, y+band-6.6, name, ha='center', va='center', color=INK, weight='normal' if why else 'bold')
            ax.text(x+cw/2, y+2.9, f'−{sum(lost[r] for r in why):,}' if why else f'{after:,}', ha='center', va='center', weight='bold', color=FAIL if why else PASS)
        left = after
    # survivors
    n6 = {(tuple(c['wires']), frozenset(c['init']+c['write']+c['emit'])) for c in data['circuits']}
    assert len(n6) == 6
    gone = data['reset']['rejected']['anode']
    ax.add_patch(plt.Polygon([(cx-width(left)/2, y-3), (cx+width(left)/2, y-3), (cx+.7, 40), (cx-.7, 40)], fc='#cfe2f8', ec='none', zorder=1))
    ax.text(cx+2.5, y-3.5, f'{left}', ha='left', va='center', weight='bold')
    ax.plot([cx+8, trunk], [y-3.5]*2, color=FAIL, lw=1)
    ax.text(trunk+1, y-3.5, f'−{gone}', ha='left', va='center', weight='bold', color=FAIL)
    ax.text(trunk+8, y-3.5, 'without anode reset', ha='left', va='center')
    ax.text(W, y-3.5, f'{data["reset"]["left"]} cases with {len(n6)} different topologies', ha='right', va='center', weight='bold')
    rounded(ax, 0, .5, W, 40, '#f5f7fa')
    fw = W/6
    for c, (keys, name, color) in enumerate(((('R-N', 'R-A'), 'Separate-switch initialization', COLOR['R']), (('A-N', 'R-A'), 'Anode-tied initialization', COLOR['A']),
                                             (('R-N', 'A-N'), 'Gate-tied initialization', COLOR['N']))):
        ax.text((2*c+1)*fw, 37, name, ha='center', va='center', weight='bold')
        for r, (wire, label) in enumerate((('P-VDD', 'Cst to VDD'), ('P-R', 'Cst to Vinit'))):
            fixed = ('D-S', 'N-X', 'VDD-S', 'A-X')
            assert ((wire.replace('-', '='),), frozenset('-'.join(sorted(s.split('-'), key=e.NODES.index)) for s in fixed+keys)) in n6
            x = (2*c+r)*fw+.8
            rounded(ax, x+.2, 2, fw-2, 32.5, 'white')
            graph(ax, x+.6, 8.5, [(wire, INK, False)]+[(s, '#8b95a3', False) for s in fixed]+[(s, color, False) for s in keys])
            ax.text(x+fw/2-.8, 4.5, label, ha='center', va='center')
    return fig


def plot(fig, x, y, w, h, letter, dx):
    wide, H = fig.get_size_inches()*25.4
    ax = fig.add_axes([x/wide, y/H, w/wide, h/H])
    ax.annotate(letter, (0, 1), (-dx*72/25.4, 14), xycoords='axes fraction', textcoords='offset points', weight='bold', ha='left', va='center')
    return ax


def dots(ax, k, values, color, marker, fill=True, label=None, off=0):
    """Median with the range of all layouts, on row k."""
    ax.plot([min(values), max(values)], [k+off]*2, color=color, lw=1)
    ax.plot(median(values), k+off, marker, ms=5, mec=color, mfc=color if fill else 'white', mew=1, ls='none', label=label)


INIT = (('R', 'Separate-switch', 'o'), ('A', 'Anode-tied', 's'), ('N', 'Gate-tied', '^'))
NAMED = {'R': 'R*'}  # separate switches with the anode reset during programming, as in Fig. 2(a) and (d)


def fig_spice():
    """Fig. 3: ideal wiring. The anode is reset during programming with separate switches and during initialization in the other circuits."""
    s = {k: {c['name']: c['levels'] for c in v} for k, v in load('spice_7t1c').items()}
    fig, _ = canvas(69)
    base = s['aged60 60 Hz']
    for x, letter, key, title in ((11.5, 'a', 'droop in frame', 'Current drift in a frame (%)'),
                                  (58, 'b', 'VDD -0.1 V after write', 'ΔI (%) for ΔVDD = −0.1 V')):
        ax = plot(fig, x, 13, 34.5, 43, letter, 11.5)
        for i, (n, _, _) in enumerate(INIT):
            for d, cst, tint in ((-.19, 'A', 1), (.19, 'B', .4)):
                ax.bar(i+d, base[f'{cst}-{NAMED.get(n, n)}']['100 nA'][key], .34, color=COLOR[n], alpha=tint, lw=0)
        ax.set_xticks(range(3), ['Separate-\nswitch', 'Anode-\ntied', 'Gate-\ntied']); ax.set_ylabel(title, labelpad=2)
        if letter == 'a':
            ax.set_ylim(0, 15); ax.set_yticks(range(0, 16, 5))
        else:
            ax.set_ylim(-25, 0); ax.spines['bottom'].set_position(('data', -25)); ax.axhline(0, color=INK, lw=1, clip_on=False)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#555555', alpha=a, lw=0, label=text) for a, text in ((1, 'Cst to VDD'), (.4, 'Cst to Vinit'))],
               loc='lower center', bbox_to_anchor=(51/W, 1-4.2/69), ncol=2, handlelength=1, columnspacing=1.2, borderaxespad=0)
    ax = plot(fig, 130, 13, 31, 43, 'c', 34)
    cases = [('aged60 60 Hz', '100 nA', '60 °C, 60 Hz'), ('aged60 60 Hz', '1 nA', '60 °C, 60 Hz'), ('aged60 20 Hz', '100 nA', '60 °C, 20 Hz'),
             ('agedRT 60 Hz', '100 nA', 'RT, 60 Hz'), ('agedRT 60 Hz', '1 nA', 'RT, 60 Hz'), ('agedRT 20 Hz', '1 nA', 'RT, 20 Hz'),
             ('freshRT 60 Hz', '100 nA', 'Fresh, RT, 60 Hz')]
    for k, (leak, level, _) in enumerate(cases):
        for j, (n, name, m) in enumerate(INIT):
            ax.plot(s[leak][f'A-{NAMED.get(n, n)}'][level]['droop in frame'], k+.24*(j-1), m, ms=4.5, mec=COLOR[n], mew=1, mfc=COLOR[n], ls='none', label=name if k == 0 else None)
    ax.set_xscale('log'); ax.set_xlim(.1, 1000); ax.set_xticks([.1, 1, 10, 100, 1000], ['0.1', '1', '10', '100', '1000'])
    ax.set_xticks([m*10**e for e in range(-1, 3) for m in range(2, 10)], minor=True); ax.tick_params(which='minor', length=1.5, width=1)
    for k in range(1, len(cases)):
        ax.axhline(k-.5, color='#e4e4e4', lw=1, zorder=0); ax.set_ylim(len(cases)-.5, -.5)
    ax.set_yticks(range(len(cases)), [f'{t}, {level}' for _, level, t in cases]); ax.set_xlabel('Current drift (%)')
    ax.legend(loc='lower right', bbox_to_anchor=(1.09, 1.02), ncol=3, handletextpad=0, columnspacing=.8, borderaxespad=0, handlelength=1.4)
    return fig


CELL = ('5x11', 27.5, 55, .675)  # grid, width and height of the cell (um), mm per um in Fig. 4
SWEEP = ('60C60Hz100nA', 'ci=0.2', 'ci=0.3', 'ci=0.45', 'ci=0.6')


def fig_dual():
    """Fig. 5: dual-gate circuits with the wiring capacitance of generated layouts."""
    data = load(f'cells_spice_{CELL[0]}')
    get = lambda case, circuit, key: [r['result'][key] for r in data[case] if r['circuit'] == circuit]
    fig, _ = canvas(52)
    dual = (('A-R*/2', COLOR['R'], 'o', True, 'Separate-switch, two dual-gate switches'), ('A-A/1', COLOR['A'], 's', True, 'Anode-tied, one dual-gate switch'),
            ('A-A/2', COLOR['A'], 's', False, 'Anode-tied, two dual-gate switches'))
    cases = (('60C60Hz100nA', '60 °C, 60 Hz, 100 nA'), ('60C1nA', '60 °C, 60 Hz, 1 nA'), ('60C20Hz', '60 °C, 20 Hz, 100 nA'), ('room', 'RT, 60 Hz, 100 nA'))
    ax = plot(fig, 31, 9, 46, 30, 'a', 30.5)
    for k, (case, _) in enumerate(cases):
        for i, (name, color, m, fill, label) in enumerate(dual):
            dots(ax, k, get(case, name, 'spread'), color, m, fill, off=.24*(i-1))
    ax.set_xscale('log'); ax.set_xlim(.04, 15); ax.set_xticks([.1, 1, 10], ['0.1', '1', '10']); ax.set_ylim(3.5, -.5)
    ax.set_yticks(range(4), [text for _, text in cases]); ax.set_xlabel('Current spread in a frame (%)')
    ax = plot(fig, 97, 9, 66, 30, 'b', 10.5)
    for name, color, m, fill, label in dual:
        pts = []
        for case in SWEEP:
            cap = [v for r in data[case] if r['circuit'] == name for k, v in r['caps fF'].items() if k in ('MX-VDD', 'MR-VDD', 'MA-VDD')]
            pts.append((median(cap), get(case, name, 'spread')))
        pts.sort()
        ax.plot([x for x, _ in pts], [median(v) for _, v in pts], color=color, lw=1, ls='-' if fill else (0, (4, 2)))
        for x, v in pts:
            ax.plot([x, x], [min(v), max(v)], color=color, lw=1)
        ax.plot([x for x, _ in pts], [median(v) for _, v in pts], m, ms=5, mec=color, mfc=color if fill else 'white', mew=1)
        ax.plot([], [], m, ms=5, mec=color, mfc=color if fill else 'white', mew=1, color=color, lw=1, ls='-' if fill else (0, (4, 2)), label=label)
    ax.set_xlim(2.5, 6); ax.set_ylim(0, 2.5); ax.set_xticks(range(3, 7)); ax.set_yticks([0, 1, 2])
    ax.set_xlabel('Shield capacitance (fF)'); ax.set_ylabel('Current spread (%)', labelpad=2)
    fig.legend(*ax.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(.5, 1), ncol=3, handlelength=1.9, handletextpad=.4, columnspacing=.9, borderaxespad=.1)
    return fig


LAYER = {'active': ('#8fcfa3', 1, 'Active', 24), 'gate1': ('#e4726b', .75, 'Gate 1', 26), 'gate2': ('#f3b95f', .65, 'Gate 2', 27), 'sd': ('#5b93dc', .55, 'SD', 20)}

CST = '#6b2fa0'


def fig_six_layouts():
    """Fig. 4. Each column is one circuit, from the layout to the simulated changes.

    A layout is mirrored where needed so that the data line is on the left and the control line for initialization on top.
    The cells repeat vertically. Layouts with nearly the same line spacing are
    drawn, and the boundaries are placed so that both scan lines have the same height in all columns.
    """
    import layout_geometry_7t1c as G
    grid, wide, cell, um = CELL
    nx, ny = map(int, grid.split('x'))
    data, saved = load(f'cells_spice_{grid}')['60C60Hz100nA'], load(f'cells_layouts_{grid}')
    H, x0 = 105, 15
    fig, ax = canvas(H)
    col, base = (W-x0-.5)/6, H-14.5-cell*um
    value = lambda r, k: r['result'][k]
    heights = None
    axes = []
    for key, label, lim, ticks, y, h in (('droop', 'Current\ndrift (%)', (0, 15), (0, 5, 10, 15), 24, 17), ('VDD -0.1', 'ΔI (%) for\nΔVDD −0.1 V', (-27, 0), (-20, -10, 0), 1, 18.5)):
        a = fig.add_axes([x0/W, y/H, (W-x0-.5)/W, h/H])
        a.set_xlim(x0, W-.5); a.set_ylim(*lim); a.set_yticks(ticks); a.set_xticks([]); a.spines['bottom'].set_visible(False)
        a.axhline(0, color=INK, lw=1, clip_on=False, zorder=3); a.patch.set_visible(False); axes.append((a, key))
        ax.text(3.4, y+h/2, label, rotation=90, ha='center', va='center', linespacing=1.1)
    for c in range(1, 6):  # darker between the initialization types
        for ends in ([1, 42], [base-4, H-6 if c % 2 == 0 else H-10]):
            ax.plot([x0+c*col]*2, ends, color='#e4e4e4' if c % 2 else '#b4b4b4', lw=1, zorder=0)
    for c, (n, *_) in enumerate(INIT):
        ax.text(x0+(2*c+1)*col, H-2.3, {'R': 'Separate-switch initialization', 'A': 'Anode-tied initialization', 'N': 'Gate-tied initialization'}[n],
                ha='center', va='center', weight='bold')
        ax.plot([x0+2*c*col+2, x0+(2*c+2)*col-2], [H-5]*2, color=COLOR[n], lw=1)
        for r, cst in enumerate('AB'):
            circuit, x = f'{cst}-{NAMED.get(n, n)}', x0+(2*c+r)*col
            rows = [q for q in data if q['circuit'] == circuit]
            # rows from Scan[n-1] to Scan[n] and to EM: 2 and 7, or 2 and 6 when a circuit has none
            def spacing(q):
                a, b, e = G.decode(saved[circuit]['layouts'][q['layout']]['genes'], ny)[:3]
                return (b-a, e-a) if a < e else (a-b, a-e)
            shown = [q for q in rows if spacing(q) == (2, 7)] or [q for q in rows if spacing(q) == (2, 6)]
            item = saved[circuit]['layouts'][min(shown, key=lambda q: sum(abs(value(q, k)) for k in ('vth +0.3', 'data +1 V', 'VDD -0.1')))['layout']]
            G.BLANK = wide-nx*G.PITCH  # the strip beside the grid, which the lines cross
            shapes, cuts = G.shapes(circuit, nx, ny, item)
            gene, ypos = item['genes'], G.decode(item['genes'], ny)
            ox = x+(col-wide*um)/2
            X = lambda u: ox+(wide-u if (gene[10]+.5)*5 > wide/2 else u)*um
            down = lambda v: cell-v if ypos[0] > ypos[2] else v  # distance from the top
            move = 12.5-down((ypos[0]+.5)*5)
            Y = lambda v: base+(cell-down(v)-move)*um
            line = [round(down((k+.5)*5)+move, 6) for k in ypos[:3]]
            heights = heights or line
            assert line[:2] == heights[:2]
            names = range(3) if c+r == 0 else [i for i in range(3) if line[i] != heights[i]] or ([2] if r == 0 and c else [])  # EM again where its height changes
            ox += 2.3 if names and c+r else 0
            ax.text(x+col/2, H-7.8, ('Cst to VDD', 'Cst to Vinit')[r], ha='center', va='center')
            ax.add_patch(plt.Rectangle((ox, base), wide*um, cell*um, fc='#f7f8fa', ec='none'))
            for layer, (color, alpha, *_) in LAYER.items():
                path, verts = plt.matplotlib.path.Path, []
                for l, u0, v0, u1, v1 in shapes:
                    if l == layer:
                        (a0, a1), (b0, b1) = sorted((X(u0), X(u1))), sorted((Y(v0), Y(v1)))
                        if v1-v0 > cell-1e-6:  # lines along the whole column
                            b0, b1 = base, base+cell*um
                        assert b0 > base-1e-6 and b1 < base+cell*um+1e-6
                        verts += [(a0, b0), (a1, b0), (a1, b1), (a0, b1), (a0, b0)]
                codes = [path.MOVETO, path.LINETO, path.LINETO, path.LINETO, path.CLOSEPOLY]*(len(verts)//5)
                ax.add_patch(matplotlib.patches.PathPatch(path(verts, codes), fc=color, alpha=alpha, ec='none', lw=0))
            for _, u, v in cuts:
                ax.add_patch(plt.Rectangle((X(u)-.8*um, Y(v)-.8*um), 1.6*um, 1.6*um, fc='#2b3440', ec='none'))
            ax.add_patch(plt.Rectangle((ox, base), wide*um, cell*um, fc='none', ec='#9aa3ae', lw=1))
            # storage capacitor: overlap of the two gate metals above the driving TFT
            (u0, u1), (v0, v1) = [((k+.5)*5-G.PAD/2, (k+2.5)*5+G.PAD/2) for k in (gene[6], ypos[-1])]
            (a0, a1), (b0, b1) = sorted((X(u0), X(u1))), sorted((Y(v0), Y(v1)))
            ax.add_patch(plt.Rectangle((a0, b0), a1-a0, b1-b0, fc='none', ec=CST, lw=.5, zorder=5))
            near = [(X(u), Y(v)) for _, u, v in cuts if a0 <= X(u) <= a1 and b0 <= Y(v) <= b1]
            spots = [((a0+a1)/2+i*.4, (b0+b1)/2+j*.4) for i in range(-2, 3) for j in range(-4, 5)]
            ax.text(*max(spots, key=lambda q: (min(max(abs(q[0]-e)-2.4, abs(q[1]-f)-1.3) for e, f in near), -abs(q[0]-(a0+a1)/2)-abs(q[1]-(b0+b1)/2))),
                    'Cst', color=CST, ha='center', va='center_baseline', zorder=6)
            for i in names:
                ax.text(ox-.8, Y((ypos[i]+.5)*5), SCAN[i], ha='right', va='center')
            ax.text(X((gene[10]+.5)*5), base+cell*um+2, 'Vdata', ha='center', va='center')
            ax.text(X((gene[9]+.5)*5), base-2.1, 'VDD', ha='center', va='center')
            for a, key in axes:
                v = [value(q, key) for q in rows]
                m, up = median(v), median(v) > 0
                a.bar(x+col/2, m, 9, color=COLOR[n], zorder=2); a.plot([x+col/2]*2, [min(v), max(v)], color=INK, lw=1, zorder=4)
                a.annotate(f'{m:.1f}'.replace('-', '−'), (x+col/2, max(v) if up else min(v)), (0, 2 if up else -2), textcoords='offset points',
                           ha='center', va='bottom' if up else 'top')
    x, y = x0+.5, base-6.6
    for color, alpha, name, step in LAYER.values():
        ax.add_patch(plt.Rectangle((x, y-1.3), 4, 2.6, fc=color, alpha=alpha, ec='none'))
        ax.text(x+5, y, name, ha='left', va='center'); x += step
    ax.add_patch(plt.Rectangle((x, y-1), 2, 2, fc='#2b3440', ec='none')); ax.text(x+3, y, 'Contact', ha='left', va='center')
    ax.plot([W-1-10*um, W-1], [y]*2, color=INK, lw=1); ax.text(W-2-10*um, y, '10 µm', ha='right', va='center')
    return fig


def check(fig):
    """Every text is Arial 8 pt and every line 1 pt."""
    fig.canvas.draw()
    texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_text() and t.get_visible()]
    assert {t.get_fontsize() for t in texts} == {8} and {t.get_fontname() for t in texts} == {'Arial'}
    assert {v.get_linewidth() for v in fig.findobj(matplotlib.lines.Line2D) if v.get_visible() and v.get_linestyle() != 'None'} <= {1}


FIGURES = {
    'fig1_tree': fig_tree,
    'fig2_six_7t1c': (('Separate-switch initialization', 'Anode-tied initialization', 'Gate-tied initialization'),
                      (('Standard 7T1C', 'Published', NOT_FOUND), ('Published', NOT_FOUND, NOT_FOUND)),
                      (('R-A', 'R-N'), ('R-A', 'A-N'), ('R-N', 'A-N')), 'simple'),
    'figs1_six_6t1c': (('Shared-switch initialization at A', 'Shared-switch initialization at N', 'Shared-switch initialization at X'),
                      (('Published', 'Published', 'Published'), ('Published', NOT_FOUND, NOT_FOUND)),
                      (('R-A',), ('R-N',), ('R-X',)), 'free'),
    'fig3_spice': fig_spice,
    'fig4_six_layouts': fig_six_layouts,
    'fig5_dual_gate': fig_dual,
}

if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    for name, spec in FIGURES.items():
        if len(sys.argv) > 2 and name not in sys.argv[2:]:
            continue
        fig = spec() if callable(spec) else figure(*spec)
        check(fig)
        fig.savefig((ROOT/'docs' if name.startswith('figs') else OUT)/f'{name}.svg', facecolor='white', metadata={'Date': None})
        if len(sys.argv) > 1:
            fig.savefig(Path(sys.argv[1])/f'{name}.png', facecolor='white', dpi=200)
        plt.close(fig)
