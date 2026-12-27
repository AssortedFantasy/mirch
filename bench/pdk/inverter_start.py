"""Two ideal sources with the same voltage law may be tied at the inverter pins."""

import argparse
from bisect import bisect_left
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7.check import ngspice
from bench.pdk.multiplier import CONTROLS, digest


CELL = 'rvt/schematic/INVx1_ASAP7_75t_R.inc'


def design(tied):
    drive = 'pwl(0 0 50p .7)'
    lines = [f'Vdd vdd 0 {drive}']
    if not tied:
        lines.append(f'Va a 0 {drive}')
    pin = 'vdd' if tied else 'a'
    return lines + [f'Xg {pin} vdd 0 y INVx1_ASAP7_75t_R', 'Cload y 0 2f']


def run(args, control, tied):
    kit = args.asap7
    lines = [f'.include "{kit}/process.inc"', f'.include "{kit}/{CELL}"', '.temp 25']
    lines += design(tied)
    lines += [f'.measure t{i} v(y) at={i}p' for i in range(1, 51)]
    lines += ['.measure peak v(y) max', '.tran to=50p maxsteps=2000' + CONTROLS[control], '.end']
    cmd = [args.mirch, '--osdi', kit / 'process.osdi', '-']
    proc = subprocess.run(cmd, input='\n'.join(lines) + '\n', capture_output=True,
                          text=True, timeout=30)
    if proc.returncode:
        raise ValueError(proc.stderr.strip() or proc.stdout[:500])
    reply = json.loads(proc.stdout)
    if reply['status'] != 'ok' or reply['solve'] != 'ok':
        raise ValueError(reply.get('error', reply['status']))
    values = {}
    for key in [*(f't{i}' for i in range(1, 51)), 'peak']:
        item = reply['results'][key]
        if item['status'] != 'ok' or item['unit'] != 'V' or not math.isfinite(item['value']):
            raise ValueError(f'invalid {key} measurement {item}')
        values[key] = item['value']
    return dict(steps=reply['stats']['steps'], volts=values)


def reference(args, step):
    text = (args.asap7 / CELL).read_text() + '\n' + '\n'.join(design(False)) + '\n.option klu'
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / 'model.osdi').symlink_to(args.asap7 / 'process.osdi')
        command = f'set num_threads=1\ntran {step} 50p 0 {step}'
        lines = ngspice(args, path, 'tt', 25, text, command, 'v(y)')
    if lines[0].split() != ['time', 'v(y)'] or len(lines) < 3:
        raise ValueError('missing ngspice samples')
    t, v = zip(*(map(float, line.split()) for line in lines[1:]), strict=True)
    if (t[0] != 0 or abs(t[-1] - 50e-12) > 1e-21 or any(b <= a for a, b in pairwise(t))
            or not all(map(math.isfinite, (*t, *v)))):
        raise ValueError('invalid ngspice trajectory')
    volts = {'peak': max(v)}
    for i in range(1, 51):
        x = i * 1e-12
        j = min(bisect_left(t, x), len(t)-1)
        volts[f't{i}'] = v[j-1] + (x-t[j-1]) * (v[j]-v[j-1]) / (t[j]-t[j-1])
    return dict(points=len(v), volts=volts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', type=Path, default=os.getenv('MIRCH', 'out/mirch'))
    parser.add_argument('--asap7', type=Path, default=os.getenv('ASAP7', 'out/process/fins'))
    parser.add_argument('--ngspice', type=Path, help='also run two reference grids')
    parser.add_argument('--cache', dest='root', type=Path, default='out/process/cache/asap7')
    parser.add_argument('--report', type=Path, help='new JSON file with measured voltages')
    args = parser.parse_args()
    args.asap7 = args.asap7.resolve()
    runs = {}
    report = dict(mirch_sha256=digest(args.mirch), module_sha256=digest(args.asap7 / 'process.osdi'),
                  cell_sha256=digest(args.asap7 / CELL), runs=runs)
    for control in ('trial', 'fine'):
        for mode in ('tied', 'separate'):
            key = f'{control}_{mode}'
            try:
                runs[key] = run(args, control, mode == 'tied')
            except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
                raise SystemExit(f'{key} failed: {exc}') from exc
    if args.ngspice:
        args.ngspice = args.ngspice.absolute()
        report['ngspice_sha256'] = digest(args.ngspice)
        runs['ng'] = reference(args, '.025p')
        runs['ng_fine'] = reference(args, '.0125p')
    if args.report:
        with args.report.open('x') as out:
            print(json.dumps(report, indent=2), file=out)

    # The currents of the individual sources are deliberately different.
    anchor = 'ng_fine' if args.ngspice else 'fine_tied'
    ref = runs[anchor]['volts']
    for key, data in runs.items():
        for label, volts in data['volts'].items():
            if abs(volts - ref[label]) > 1e-6:
                raise SystemExit(f'{key} {label} {volts} V vs {anchor} {ref[label]} V')


if __name__ == '__main__':
    main()
