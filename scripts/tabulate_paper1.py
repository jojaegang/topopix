"""Collect the counts used in the first paper into output/paper1_counts.json and print the numbers of Table S3 (Table III gives the minima).

Runs enumerate_7t1c.py once per set of assumptions (about one minute in total).
Counts are for voltage input with anode reset. 'source' means data to S, 'capacitor' data to Cst.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'output/paper1_counts.json'
CASES = {'basic': [], 'two initialization voltages': ['--two-rails'], 'initialization current allowed': ['--allow-init-current'],
         'simultaneous emission': ['--global-emission'],
         'simultaneous emission, initialization current allowed': ['--global-emission', '--allow-init-current'],
         'internal node': ['--internal-node']}


def run(flags):
    text = subprocess.run([sys.executable, ROOT/'scripts/enumerate_7t1c.py', *flags], capture_output=True, text=True, encoding='utf-8', check=True).stdout
    counts, drive = {}, None
    for line in text.splitlines():
        head = re.match(r'(simple|free) / anode reset (.*)', line)
        if head:
            drive = head[1] if head[2] == 'required' else None
        elif drive and line.startswith('  voltage'):
            mode = line.split()[0].replace('voltage_', '')
            counts.setdefault(drive, {})[mode] = {t: int(n) for t, n in re.findall(r'(\d)T:(\d+)', line)}
    funnel = {k: int(v) for k, v in re.findall(r"'(\w+)': (\d+)", text.splitlines()[0])}
    return {'counts': counts, 'funnel': funnel}


if __name__ == '__main__':
    data = {name: run(flags) for name, flags in CASES.items()}
    OUT.write_text(json.dumps(data, indent=1)+'\n', encoding='utf-8')
    print('funnel', data['basic']['funnel'])
    for name, d in data.items():
        cells = []
        for drive in ('simple', 'free'):
            for t in '4567':
                s, c = (d['counts'][drive][m][t] for m in ('source', 'capacitor'))
                cells.append(f'{t}T {s}+{c}')
        print(f'{name:55}', ' | '.join(cells))
