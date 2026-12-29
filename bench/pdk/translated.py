"""Compare isolated DC and transient circuits as their ground reference moves."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys


@dataclass(frozen=True)
class Kit:
    name: str
    lib: Path
    volts: float
    cards: tuple[str, str]
    command: list[str]


def cases(path, args):
    # Use unedited projects from pdk init --all-corners. The inverter
    # supplies each kit's supported geometry and nominal voltage.
    info = json.loads((path / 'process.json').read_text())
    name = info['kit']
    text = (path / 'inverter.mi').read_text()
    supply = re.search(r'^param supply = ([.\d]+)(m?)V', text, re.M)
    mos = re.findall(r'model=process\.(\w+),\s*l=([.\d]+[nu])m, (nfin|w)=([.\d]+[nu]?)', text)
    if not supply or len(mos) != 2 or not info.get('sections'):
        raise ValueError(f'{path}: expected a fresh all-corners inverter project')
    v = float(supply[1]) * (.001 if supply[2] else 1)
    layout = ' nf=1 ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 nrd=0 nrs=0' if 'ad=0[' in text else ''
    cards = tuple(f'{model} l={length} {key}={value}{layout}' for model, length, key, value in mos)
    command = [args.mirch]
    if name in ('asap7', 'sg13g2'):
        module = getattr(args, name + '_osdi')
        if not module:
            raise ValueError(f'{path}: supply --{name}-osdi with a trusted module')
        command.extend(['--osdi', module])
    kit = Kit(name, (path / 'process.lib').resolve(), v, cards, command)
    modes = [] if args.tran_only else ['op']
    if not args.dc_only:
        modes.append(args.method)
    offsets = [0, 1.8, 5, 12, -12, 48, -48] if args.all_offsets else [0, *(args.offset or [12])]
    yield from product([kit], info['sections'], [-40, 27, 125], ['stack', 'mux', 'level', 'mirror'],
                       modes, [offsets])


def circuit(kit, section, temp, kind, mode, offset):
    v = kit.volts
    n, p = kit.cards
    lines = [f'.lib "{kit.lib}" {section}', f'.temp {temp}', f'Vref lo 0 {offset}', f'Vdd hi lo {v}']

    def drive(node, start, end):
        a, b = v * start, v * end
        lines.append(f'V{node} {node} lo pwl(0 {a} 50p {a} 150p {b} 550p {b} 650p {a})')

    if kind == 'stack':
        drive('en', 0, 1)
        for i, (before, after) in enumerate(zip(['lo', 's1', 's2', 's3'], ['s1', 's2', 's3', 'out'])):
            lines.extend([f'Mp{i} out en hi hi {p}', f'Mn{i} {after} en {before} lo {n}'])
    elif kind == 'mux':
        drive('en', 0, 1)
        drive('eb', 1, 0)
        lines.extend([f'Va a lo {v*.1}', f'Vb b lo {v*.9}',
                      f'Mp0 out en a hi {p}', f'Mn0 out eb a lo {n}',
                      f'Mp1 out eb b hi {p}', f'Mn1 out en b lo {n}'])
    elif kind == 'level':
        drive('d', 0, .8)
        drive('db', .8, 0)
        lines.extend([f'Mp0 out qb hi hi {p}', f'Mp1 qb out hi hi {p}', 'C2 qb lo 10f'])
        for i in range(3):
            lines.extend([f'Mn{i} out d lo lo {n}', f'Mb{i} qb db lo lo {n}'])
    elif kind == 'mirror':
        drive('d', .8, .9)
        lines.extend(['Rbias d g 20k', f'Mn0 g g lo lo {n}', f'Mn1 out g lo lo {n}', 'Rload hi out 10k'])
    lines.append('C1 out lo 10f')
    if mode == 'op':
        lines.extend(['.op', '.measure y v(out,lo)', '.measure s i(Vdd)', '.measure r i(Vref)'])
        if kind == 'stack':
            lines.extend(f'.measure {tap} v({tap},lo)' for tap in ('s1', 's2', 's3'))
    else:
        lines.extend([f'.tran to=1n maxstep=5p method={mode}', '.measure y v(out,lo) at=0',
                      '.measure y1 v(out,lo) at=500p', '.measure y2 v(out,lo) at=1n',
                      '.measure s i(Vdd) integral', '.measure r i(Vref) integral'])
    return '\n'.join(lines) + '\n'


def solve(kit, deck, *, strict=False):
    r = subprocess.run([*kit.command, '-'], input=deck, capture_output=True, text=True, timeout=15)
    if not r.stdout:
        raise ValueError(f'exit {r.returncode}: {r.stderr[:500]}')
    data = json.loads(r.stdout)
    if r.returncode or data['status'] != 'ok':
        if strict and data.get('error', {}).get('code') == 'E_CONVERGENCE':
            return None
        raise ValueError(data.get('error', {}).get('message', r.stdout[:500]))
    values = {k: v['value'] for k, v in data['results'].items()}
    if not all(math.isfinite(value) for value in values.values()):
        raise ValueError('nonfinite measurement')
    stats = data['stats']
    return dict(values, newton=stats['newton'], steps=stats['steps'],
                seconds=stats['seconds'], correction=stats.get('dc_stack_update_V', 0))


def check_taps(kit, deck, result):
    # Forcing the other two weak voltages removes redistribution through
    # the rest of the stack. Test the sign of each local restoring current.
    taps = ('s1', 's2', 's3')
    for node, delta in product(taps, (-2e-6, 2e-6)):
        clamps = ''.join(f'V{t} {t} lo {result[t] + (delta if t == node else 0)}\n' for t in taps)
        forced = solve(kit, deck + clamps + f'.measure test i(V{node})\n')
        if forced['correction'] or forced['test'] * delta >= 0:
            raise ValueError(f'clamp {node} {delta:+} V drew {forced["test"]} A')
    # A high-gain readout makes even nanovolt motion observable. A strict
    # solve may fail here, but may never rely on the stack exception.
    sensed = solve(kit, deck + 'Eamp sense lo s3 s2 1e6\n', strict=True)
    if sensed and sensed['correction']:
        raise ValueError('accepted a weak update with active tap sensing')


def check(job):
    kit, section, temp, kind, mode, offsets = job
    rows = []
    dc = mode == 'op'
    ref = None
    for offset in offsets:
        row = dict(kit=kit.name, corner=section, temp=temp, circuit=kind, mode=mode, offset=offset)
        deck = circuit(kit, section, temp, kind, mode, offset)
        try:
            z = solve(kit, deck)
            row.update(z)
            if abs(z['r']) > (1e-15 if dc else 2e-18):
                raise ValueError('net current or charge at the sole reference')
            if kind == 'mirror':
                if dc and abs(z['y'] - kit.volts - 1e4*z['s']) > 1e-8:
                    raise ValueError('mirror output violates load KCL')
            elif abs(z['y']/kit.volts - (.1 if kind == 'mux' else 1)) > .01:
                raise ValueError('wrong initial rail or selected input')
            if not dc and not (z['y1'] > z['y'] if kind == 'mux' else z['y1'] < z['y']):
                raise ValueError('wrong direction at 500 ps')
            if not offset:
                ref = z
                if dc and kind == 'stack' and kit.name == 'sg13g2' and temp <= 27:
                    check_taps(kit, deck, z)
            elif ref:
                row['delta_V'] = max(abs(ref[k] - z[k]) for k in z if k.startswith('y'))
                if row['delta_V'] > (5e-9 if dc else 5e-6):
                    raise ValueError('differential output changed with reference')
                if abs(z['s'] - ref['s']) > (1e-14 if dc else 2e-18):
                    raise ValueError('supply current or charge changed with reference')
        except (ValueError, KeyError, TypeError, subprocess.TimeoutExpired) as exc:
            row['error'] = str(exc)
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('projects', nargs='+', type=Path)
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--mirch', default='out/mirch')
    parser.add_argument('--asap7-osdi', default=os.getenv('ASAP7_OSDI'))
    parser.add_argument('--sg13g2-osdi', default=os.getenv('SG13G2_OSDI'))
    refs = parser.add_mutually_exclusive_group()
    refs.add_argument('--all-offsets', action='store_true', help='standard seven offsets through ±48 V')
    refs.add_argument('--offset', type=float, action='append', help='compare to ground at this voltage, repeatable')
    analyses = parser.add_mutually_exclusive_group()
    analyses.add_argument('--dc-only', action='store_true')
    analyses.add_argument('--tran-only', action='store_true')
    parser.add_argument('--method', choices=['auto', 'bdf', 'trap', 'sdirk2'], default='auto')
    args = parser.parse_args()
    if any(not (v and math.isfinite(v)) for v in args.offset or []):
        parser.error('--offset needs a nonzero finite voltage')
    jobs = [job for path in args.projects for job in cases(path, args)]
    errors = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for rows in pool.map(check, jobs):
            for row in rows:
                print(json.dumps(row), flush=True)
                if 'error' in row:
                    if not errors:
                        print(json.dumps(row), file=sys.stderr)
                    errors += 1
    if errors:
        sys.exit(f'{errors} failed trials. See JSONL for the full list.')


if __name__ == '__main__':
    main()
