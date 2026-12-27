"""Compare the explicit ngspice 47 conversion with that simulator reading unedited inputs."""
import argparse
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from convert import (FLAVORS, FREE, KITS, MAPPING, NOTICE, example, geometry, inputs,
                     inverter, ngspice47, require)

DTOX = 'Warning: toxe, toxp and dtox all given and toxe != toxp + dtox; dtox ignored.'


def execute(work, exe, *args):
    env = dict(os.environ, OMP_THREAD_LIMIT='1', OPENBLAS_NUM_THREADS='1')
    proc = subprocess.run([exe, *args], cwd=work, env=env, capture_output=True, text=True, timeout=30)
    log = proc.stdout + '\n' + proc.stderr
    require(proc.returncode == 0, f'{args} exit {proc.returncode} {log[:600]}')
    for line in log.splitlines():
        if re.search('warning:|error:|unrecognized|unknown parameter|aborted', line, re.I):
            require(line.strip() == DTOX, line)
    return proc.stdout, log.count(DTOX)


def check_cards(args, work, originals, inv):
    output, _ = execute(work, args.mirch, '--inspect', inv)
    models = json.loads(output)['compact_models']
    require(len(models) == 2, 'expected one active pair')
    # Independently read each literal from the original files. Compare all
    # final assignments to the linked solver's inspection, excluding dispatch.
    source = '\n'.join(path.read_text().lower() for path in originals)
    for name, model in models.items():
        body, = re.findall(r'(?ms)^\.model\s+' + name + r'\s+[np]mos\s+(.+?)(?=^\.model|\Z)', source)
        params = {k: float(v) for k, v in re.findall(r'(\w+)\s*=\s*(\S+)', body)}
        require(params.pop('level') == model['level'] == 54 and params.pop('version') == 4.0 and
                model['version'] == '4.5.0', f'{name} version mismatch')
        actual = model['parameters']
        for k in sorted(params.keys() | actual.keys()):
            require(params.get(k) == actual.get(k), f'{name} {k} {params.get(k)} vs {actual.get(k)}')
    return models


def dc(kit, flavor):
    vdd, length, width = geometry(kit, flavor)
    suffix = '_' + flavor if flavor else ''
    lines = []
    for kind, sign in [('n', 1), ('p', -1)]:
        for on in (0, 1):
            key = f'{kind}{on}'
            lines += [f'Vd{key} d{key} 0 {sign*vdd}', f'Vg{key} g{key} 0 {sign*vdd*on}',
                      f'M{key} d{key} g{key} 0 0 {kind}mos{suffix} w={width}n l={length}n']
    return lines


def reference(work, exe, kit, flavor, originals, models, mode):
    raw = [f".include '{p}'" for p in originals]
    is_dc = mode == 'dc'
    circuit = dc(kit, flavor) if is_dc else inverter(kit, flavor)
    rel = '1e-9' if is_dc else '1e-6' if mode == 'coarse' else '1e-7'
    lines = ['* Original academic model inputs', *raw, '.temp 27', *circuit,
             f'.option klu method=gear reltol={rel} abstol=1e-15 vntol=1e-10 trtol=1',
             '.control', 'set numdgt=17', 'set wr_singlescale', 'op']
    if is_dc:
        lines += ['showmod : version toxref u0 xl', 'wrdata wave i(vdn0) i(vdn1) i(vdp0) i(vdp1)']
    else:
        step = '1p' if mode == 'coarse' else '.25p'
        lines += [f'tran 1p 2n 0 {step}', 'wrdata wave v(y) i(vdd)']
    name = f'{mode}.cir'
    (work / name).write_text('\n'.join(lines + ['quit', '.endc', '.end', '']))
    output, warnings = execute(work, exe, '-n', '-b', name)
    require('ngspice-47' in output and 'Using KLU' in output, 'expected ngspice 47 with KLU')
    with (work / 'wave').open() as wave:
        data = [tuple(map(float, line.split())) for line in wave]
    (work / 'wave').unlink()
    if is_dc:
        require('BSIM4v5 models' in output, 'expected dispatch to BSIM4v5')
        fields = dict(re.findall(r'^ +(model|version|toxref|u0|xl) +(.+)$', output, re.M))
        require(set(fields['model'].split()) == models.keys(), 'reference model names differ')
        for i, name in enumerate(fields['model'].split()):
            require(fields['version'].split()[i] == '4.0', f'{name} original version missing')
            for key in ('toxref', 'u0', 'xl'):
                ref = float(fields[key].split()[i])
                require(ref == models[name]['parameters'].get(key, 0), f'{name} {key} disagrees with showmod')
        require(len(data) == 1 and len(data[0]) == 5, 'incomplete raw DC result')
        return data[0][1:], warnings
    return measure(data, geometry(kit, flavor)[0]), warnings


def measure(data, vdd):
    require(data[0][0] == 0 and abs(data[-1][0]-2e-9) < 1e-20, 'incomplete transient output')
    require(all(len(row) == 3 and all(map(math.isfinite, row)) for row in data), 'invalid transient values')
    require(abs(data[0][1]-vdd) <= .001 and abs(data[-1][1]-vdd) <= .001, 'incorrect high rails')
    require(min(abs(y) for t, y, _ in data if 900e-12 <= t <= 1e-9) <= .001, 'incorrect low rail')
    hits, charge = [], []
    for (t, a, i), (end, b, j) in zip(data, data[1:]):
        require(end > t, 'nonmonotone trace')
        if a < vdd/2 <= b or a > vdd/2 >= b:
            hits.append(t+(end-t)*(vdd/2-a)/(b-a))
        charge.append(.5*(i+j)*(end-t))
    require(len(hits) == 2 and 100e-12 < hits[0] < 1e-9 < hits[1], f'unexpected crossings {hits[:4]}')
    return dict(fall=hits[0]-125e-12, rise=hits[1]-1025e-12, energy=-vdd*math.fsum(charge))


def solve(work, exe, name, *options):
    output, warnings = execute(work, exe, *options, name)
    item = json.loads(output)
    require(item['status'] == item['solve'] == 'ok', item)
    require(all(v['status'] == 'ok' for v in item['results'].values()), item)
    return item['results'], warnings


def test(args, work, kit, flavor):
    text, info = ngspice47(args.root, kit)
    originals = [args.root / n for n in inputs(kit) if n != NOTICE]
    (work / 'process.inc').write_text(text)
    (work / 'inv.cir').write_text(example(kit, flavor))
    models = check_cards(args, work, originals, 'inv.cir')
    ref, warnings = {}, {}
    for mode in ('dc', 'coarse', 'fine'):
        ref[mode], warnings[mode] = reference(work, args.ngspice, kit, flavor, originals, models, mode)
    probes = ('n0', 'n1', 'p0', 'p1')
    lines = ['.include process.inc', '.temp 27', *dc(kit, flavor), '.op']
    lines += [f'.measure i{k} i(vd{k})' for k in probes]
    (work / 'op.cir').write_text('\n'.join(lines + ['.end', '']))
    op, warnings['op'] = solve(work, args.mirch, 'op.cir')
    currents = []
    for k, value in zip(probes, ref['dc'], strict=True):
        r = op['i'+k]
        require(r['unit'] == 'A' and abs(r['value'] - value) <= 1e-12 + abs(value)*1e-6,
                f'{k} {r} vs reference {value} A')
        currents.append(r['value'])
    readings, warnings['switch'] = solve(work, args.mirch, 'inv.cir', '--trace', 'trace.csv')
    with (work / 'trace.csv').open() as stream:
        rows = csv.DictReader(stream)
        data = [(float(r['time']), float(r['v(y)']), float(r['i(Vdd)'])) for r in rows]
    vdd, _, _ = geometry(kit, flavor)
    values = measure(data, vdd)
    for name, key, origin in [('falling', 'fall', 125e-12), ('rising', 'rise', 1025e-12)]:
        r = readings[name]
        require(r['unit'] == 's' and abs(r['value'] - origin - values[key]) < 1e-18, f'{name} trace mismatch')
    q = readings['charge']
    require(q['unit'] == 'C' and abs(q['value']*vdd + values['energy']) < 1e-20, 'charge trace mismatch')
    for key, fine in ref['fine'].items():
        budget = 1e-17+.01*abs(fine) if key == 'energy' else .2e-12+.005*abs(fine)
        require(abs(ref['coarse'][key]-fine) <= budget*.1, f'{key} reference unconverged {ref}')
        require(abs(values[key]-fine) <= budget, f'{key} {values[key]} vs reference {fine}')
    return dict(conversion=info, original=ref, mirch=dict(dc=currents, **values), dtox_warnings=warnings)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('--kit', choices=KITS)
    p.add_argument('--fetch', action='store_true')
    p.add_argument('--mirch', type=Path, required=True)
    p.add_argument('--ngspice', type=Path, required=True)
    p.add_argument('--report', type=Path, help='new output file for measurements, warnings and provenance')
    args = p.parse_args()
    args.root = args.root.resolve()
    args.mirch = args.mirch.resolve()
    args.ngspice = args.ngspice.resolve()
    if any(ch in str(args.root) for ch in "'\r\n"):
        p.error('unsupported cache path')
    binaries = {k: sha256(getattr(args, k).read_bytes()).hexdigest() for k in ('mirch', 'ngspice')}
    report = dict(mapping=MAPPING, binaries=binaries, cases={}, errors={})
    for kit in (args.kit,) if args.kit else KITS:
        try:
            ngspice47(args.root, kit, args.fetch)
        except (OSError, ValueError) as exc:
            p.error(str(exc))
        for flavor in FLAVORS if kit in FREE else ('',):
            case = (kit + '-' + flavor).rstrip('-')
            with TemporaryDirectory() as work:
                try:
                    report['cases'][case] = test(args, Path(work), kit, flavor)
                except (ValueError, OSError, KeyError, subprocess.TimeoutExpired) as exc:
                    report['errors'][case] = str(exc)
    if args.report:
        with args.report.open('x') as out:
            json.dump(report, out, allow_nan=False)
    if report['errors']:
        case, first = next(iter(report['errors'].items()))
        p.error(f"{len(report['errors'])} failures, first {case} {first}")


if __name__ == '__main__':
    main()
