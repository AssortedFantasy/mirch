"""Check GF180 MOS bins, branch currents and inverter edges against the original X wrappers."""
import argparse
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from gf180 import CORNERS, DEVICES, DIGESTS, LAYOUT, SOURCES, library, require

# Use the existing independent, accepted-point SKY130 measurements and budgets.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pdk'))
from cases import Case
from check import native_wave, raw_wave
from measure import compare, measure


def sizes():
    """All 36 bins at interior points, followed by ambiguous or nearby geometries in nm."""
    grid = (300, 800, 2000, 12000)
    yield from product(DEVICES[:2], grid, grid)
    yield 'nmos_6p0', 1200, 800
    yield 'nmos_6p0', 1200, 650
    yield 'pmos_6p0', 2400, 600
    yield 'nmos_6p0_nat', 1200, 2000
    for length in (700, 700.5, 701.01):
        yield 'nmos_6p0', 1200, length
    for device in DEVICES[:2]:
        for cut in (500, 1200, 10000):
            yield device, cut, cut
            yield device, cut - .5, cut - .5
            yield device, cut - 1.01, cut - 1.01


def transistor(raw, tag, pins, family, w, length):
    line = f'{tag} {pins} {family} w={w}n l={length}n'
    if raw:
        return 'X' + line
    return 'M' + line + ' ' + ' '.join(f'{k}={v}' for k, v in LAYOUT.items())


def label(c):
    edge = '' if c.cell == 'dc' else '-rise' if c.output_rise else '-fall'
    return f'{c.corner}_{c.temp_c}C_{c.cell}{edge}'


def deck(root, c, raw, fine=False):
    lines = [f'* GF180 {label(c)}', f'.temp {c.temp_c}']
    if raw:
        lines += [f".include '{root}/design.ngspice'",
                  '.param sw_stat_global=0 sw_stat_mismatch=0',
                  f".lib '{root}/sm141064.ngspice' {c.corner}"]
    else:
        lines.append(f'.include {c.corner}.lib')
    if c.cell == 'dc':
        signals = {}
        for i, (family, w, length) in enumerate(sizes()):
            vd = (3.3 if '3p3' in family else 6) * (1 if family.startswith('n') else -1)
            lines += [f'Vd{i} d{i} 0 {vd}', f'Vg{i} g{i} 0 {vd/2}',
                      transistor(raw, i, f'd{i} g{i} 0 0', family, w, length)]
            signals[f'd{i}'] = f'i(vd{i})'
    else:
        a, b = (0, c.vdd) if c.rising else (c.vdd, 0)
        length = 280 if c.cell == '3p3' else 700
        lines += [f'Vdd p 0 {c.vdd}', f'Vin x 0 pwl(0 {a} 1n {a} 1.1n {b} 10n {b})',
                  transistor(raw, 'n', 'y x 0 0', 'nmos_'+c.cell, 1200, length),
                  transistor(raw, 'p', 'y x p p', 'pmos_'+c.cell, 2400, length),
                  'Vload y z 0', f'Cload z 0 {c.load_ff}f']
        signals = c.signals
    if raw:
        step = '.5p' if fine else '2p'
        rel = 1e-9 if c.cell == 'dc' else 1e-7 if fine else 1e-6
        lines += [f'.option klu method=gear reltol={rel} abstol=1e-15 vntol=1e-10 trtol=1',
                  '.control', 'set numdgt=17', 'set wr_singlescale', 'op', 'show : delvto']
        if c.cell != 'dc':
            lines.append(f'tran 2p 10n 0 {step}')
        lines += ['wrdata wave ' + ' '.join(signals.values()), 'quit', '.endc']
    elif c.cell == 'dc':
        lines += ['.op'] + [f'.measure {key} {value}' for key, value in signals.items()]
    else:
        edge = 'rise' if c.output_rise else 'fall'
        lines += ['.tran to=10n maxstep=5p rtol=1e-5 atol=1e-7',
                  '.measure charge i(Vdd) integral', '.measure qload i(Vload) integral',
                  '.measure final_y v(y) at=10n']
        lines += [f'.measure t{p} v(y) {edge}=1 level={p*c.vdd/100}' for p in (20, 50, 80)]
    return '\n'.join(lines + ['.end', ''])


def bindings(log):
    """Read the original ngspice model selection and wrapper threshold offsets."""
    out = {}
    for block in re.split(r'^ BSIM4v', log, flags=re.M)[1:]:
        version = '4.' + block[0]
        for devices, models, offsets in re.findall(
                r'^ +device +(.+)\n +model +(.+)\n +delvto +(.+)', block, re.M):
            for device, model, offset in zip(devices.split(), models.split(), offsets.split(), strict=True):
                require(device.startswith('m.x') and device.endswith('.m0') and float(offset) == 0,
                        f'wrong GF180 wrapper or enabled mismatch for {device}')
                out[device[3:-3]] = (model, version)
    return out


def invoke(work, exe, *args):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1")
    run = subprocess.run([exe, *args], cwd=work, text=True, capture_output=True, timeout=20, env=env)
    log = run.stdout + '\n' + run.stderr
    require(run.returncode == 0, f'exit {run.returncode} {log[:1200]}')
    problem = re.search(r'^.*(?:warning:|error:|unrecognized|unknown parameter|aborted).*$', log, re.I | re.M)
    if problem:
        raise ValueError(problem[0])
    return log


def simulate(args, work, c, mode):
    raw = mode != 'mirch'
    source = deck(args.root, c, raw, mode == 'fine')
    name = f'{label(c)}_{mode}.cir'
    (work / name).write_text(source)
    if raw:
        wave = work / 'wave'
        wave.unlink(missing_ok=True)
        log = invoke(work, args.ngspice, '-b', '-n', name)
        require('Using KLU' in log, 'expected KLU')
        bound = bindings(log)
        if c.cell == 'dc':
            values = list(map(float, wave.read_text().split()))[1:]
            result = {f'd{i}': v for i, v in enumerate(values)}
        else:
            result, _ = measure(c, raw_wave(wave, c))
        wave.unlink()
    else:
        devices = json.loads(invoke(work, args.mirch, '--inspect', name))['devices']
        bound = {d['name'][1:]: (d['model'], d['version']) for d in devices if d.get('level') == 54}
        (work / 'trace').unlink(missing_ok=True)
        options = [] if c.cell == 'dc' else ['--trace', 'trace']
        run = json.loads(invoke(work, args.mirch, *options, name))
        require(run['status'] == run['solve'] == 'ok', run)
        readings = run['results']
        if c.cell == 'dc':
            require(all(r['unit'] == 'A' and r['status'] == 'ok' for r in readings.values()), readings)
            result = {k: v['value'] for k, v in readings.items()}
        else:
            result, _ = measure(c, native_wave(work / 'trace', c), readings)
            (work / 'trace').unlink()
    return dict(bound=bound, result=result, deck_sha256=sha256(source.encode()).hexdigest())


def validate(args, work, c):
    dc = c.cell == 'dc'
    modes = ('raw', 'mirch') if dc else ('raw', 'fine', 'mirch')
    runs = {mode: simulate(args, work, c, mode) for mode in modes}
    bound = runs['raw']['bound']
    for mode in modes[1:]:
        actual = runs[mode]['bound']
        for tag in sorted(bound.keys() | actual.keys()):
            require(bound.get(tag) == actual.get(tag),
                    f'{mode} device {tag} selected {actual.get(tag)} vs ngspice {bound.get(tag)}')
    native = runs['mirch']['result']
    ref = runs['raw' if dc else 'fine']['result']
    if dc:
        keys = {str(i) for i, _ in enumerate(sizes())}
        require(set(bound) == keys and len(set(bound.values())) == 36, 'incomplete bin coverage')
        require(native.keys() == ref.keys() == {'d'+k for k in keys}, 'missing branch current')
        for key, value in ref.items():
            error = abs(native[key] - value)
            require(error <= 1e-11 + 1e-7*abs(value),
                    f'{key} {bound[key[1:]]} native {native[key]} A vs ngspice {value} A')
    else:
        require(set(bound) == {'n', 'p'}, 'missing inverter device')
        shift = compare(runs['raw']['result'], ref)
        require(max(shift.values()) <= .1, f'reference unconverged {shift}')
        errors = compare(native, ref)
        require(max(errors.values()) <= 1, f'outside budget {errors}')
    return dict(case=label(c), runs=runs)


def cases(corners):
    for corner, temp in product(corners, [25, -40, 125]):
        yield Case('dc', corner=corner, temp_c=temp)
        for cell, vdd in (('3p3', 3.3), ('6p0', 6)):
            for up in (True, False):
                yield Case(cell, corner=corner, temp_c=temp, rising=up, vdd=vdd)


def summary(rows):
    worst = {}
    branches = edges = 0
    for row in rows:
        runs = row['runs']
        edge = 'fine' in runs
        ref = runs['fine' if edge else 'raw']['result']
        if edge:
            edges += 1
        else:
            branches += len(ref)
        for key, value in ref.items():
            metric = key if edge else 'current'
            error = abs(value - runs['mirch']['result'][key])
            if metric not in worst or error > worst[metric]['error']:
                worst[metric] = dict(error=error, case=row['case'], probe=key)
    return dict(checked_currents=branches, checked_edges=edges, worst_absolute_error=worst)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('--ngspice', type=Path, required=True)
    p.add_argument('--mirch', type=Path, required=True)
    p.add_argument('--corner', choices=CORNERS, help='default checks all corners')
    p.add_argument('--report', type=Path, help='new JSON file for the full measurements')
    p.add_argument('--emit', type=Path, help='new directory to keep decks and includes')
    args = p.parse_args()
    args.root = args.root.resolve()
    args.mirch = args.mirch.resolve()
    args.ngspice = args.ngspice.resolve()
    if any(ch in str(args.root) for ch in "'\r\n"):
        p.error('unsupported quote or newline in the model path')
    corners = [args.corner] if args.corner else CORNERS
    binaries = {exe: sha256(getattr(args, exe).read_bytes()).hexdigest() for exe in ('ngspice', 'mirch')}
    record = dict(sources=SOURCES, inputs=DIGESTS, binaries=binaries, libraries={}, cases=[], errors={})
    with TemporaryDirectory() as tmp:
        work = args.emit or Path(tmp)
        if args.emit:
            work.mkdir(parents=True)
        for corner in corners:
            content = library(args.root, corner)
            (work / f'{corner}.lib').write_text(content)
            record['libraries'][corner] = sha256(content.encode()).hexdigest()
        for c in cases(corners):
            try:
                record['cases'].append(validate(args, work, c))
            except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
                record['errors'][label(c)] = str(exc)
    record['summary'] = summary(record['cases'])
    if args.report:
        with args.report.open('x') as out:
            json.dump(record, out, allow_nan=False)
    if record['errors']:
        failed, first = next(iter(record['errors'].items()))
        p.error(f"{len(record['errors'])} failures, first {failed} {first}")


if __name__ == '__main__':
    main()
