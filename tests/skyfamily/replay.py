"""Compare named-family binding and bias with ngspice-47 on raw SKY130 wrappers."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.pdk import skyfamily

TEMP = {'tt': 25, 'ss': 85, 'ff': 0, 'sf': 40, 'fs': -20}


def grid(cache, device, corner):
    """Read the *original* bin boundaries independently of the converter."""
    prefix = 'sky130_fd_pr__' + device
    folder = cache / 'pr/cells' / device
    suffix = '' if device == 'nfet_03v3_nvt' else '__' + corner
    text = (folder / f'{prefix}{suffix}.pm3.spice').read_text()
    pattern = r'^\+ lmin = (\S+) lmax = (\S+) wmin = (\S+) wmax = (\S+)'
    boxes = [tuple(map(float, row)) for row in re.findall(pattern, text, re.M)]
    if not boxes or len(boxes) != text.count('\n.model ') or len(set(boxes)) != len(boxes):
        raise ValueError(f'{prefix} unexpected geometry grid')
    return boxes


def points(device, boxes, corner):
    # One point interior to each source bin, then shared edges, both sides
    # of the ngspice tolerance, body bias, two fingers and explicit junctions.
    for ll, lh, wl, wh in boxes:
        yield (wl + wh) * 5e5, (ll + lh) * 5e5, 1.6, 1.45, 0, False
    if device == 'nfet_03v3_nvt':
        yield 1, .5, .35, .05, -.1, False
        return
    length = min(b[0] for b in boxes) * 1e6
    for w in (.6495, .65, .6505, .6515, 1):
        yield w, length, 1.2, 1, 0, False
    if length < .16:
        for l in (.1795, .18, .1805, .1815):
            yield .65, l, 1.2, 1, 0, False
    for vg, vd in ((.1, .8), (.85, .05), (1.6, 1.4)):
        yield 2.6, .625, vg, vd, -.15, True
    if corner == 'tt':
        # Every shared length and width boundary in the continuous grids.
        for axis in (0, 2):
            cuts = {b[axis] for b in boxes} & {b[axis+1] for b in boxes}
            for cut in sorted(cuts):
                for dx in (-.5, 0, .5, 1.5):
                    probe = cut * 1e6 + dx * .001
                    w, l = (.72, probe) if axis == 0 else (probe, .715)
                    yield w, l, 1.5, 1, 0, False
    if 'g5v0d10v5' in device:
        yield 4, .8, 4.5, 5, -.2, False


def decks(cache, device, corner, cases, contacts):
    tag = 'sky130_fd_pr__' + device
    folder = cache / 'pr/cells' / device
    raw = [f'Raw {device} {corner}',
           '.option scale=1u klu reltol=1e-9 abstol=1e-15 vntol=1e-10',
           f'.include "{folder}/{tag}__{corner}.corner.spice"',
           f'.include "{folder}/{tag}__mismatch.corner.spice"']
    if device not in ('nfet_01v8', 'pfet_01v8_hvt'):
        raw.append(f'.include "{cache}/pr/models/parameters/lod.spice"')
    if device == 'nfet_03v3_nvt':
        # Extract just these two .param assignments from all.spice. The
        # remaining includes in all.spice would pull in unrelated devices.
        lines = (cache / 'pr/models/all.spice').read_text().splitlines()
        raw.extend('.param ' + line[2:] for line in lines if line.startswith(
            ('+ hv_dlc_rotweak = ', f'+ {tag}__dlc_rotweak = ')))
    native = ['.include "models.inc"']
    for lines in (raw, native):
        lines.append(f'.temp {TEMP[corner]}')
    sign = 1 if device.startswith('n') else -1
    for i, (w, l, vg, vd, vb, layout) in enumerate(cases):
        for lines in (raw, native):
            lines.extend([f'vd{i} d{i} 0 {sign * vd}', f'vg{i} g{i} 0 {sign * vg}',
                          f'vb{i} b{i} 0 {sign * vb}'])
        pins = f'{i} d{i} g{i} 0 b{i} {tag}'
        raw_params = f'nf=2 ad=.4 as=.5 pd=3 ps=4 {contacts} sa=.3 sb=.4 sd=.5' if layout else ''
        native_params = (f'nf=2 ad=.4p as=.5p pd=3u ps=4u {contacts} sa=.3u sb=.4u sd=.5u'
                         if layout else 'ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1')
        raw.append(f'X{pins} w={w:.10g} l={l:.10g} {raw_params}')
        native.append(f'M{pins} w={w:.10g}u l={l:.10g}u {native_params}')
    raw.extend(['.control', 'set numdgt=17', 'set wr_singlescale', 'op',
                'showmod : lmin lmax wmin wmax',
                'wrdata wave ' + ' '.join(f'i(vd{i})' for i in range(len(cases))),
                '.endc', '.end'])
    native.extend(['.op', '.end'])
    return '\n'.join(raw) + '\n', '\n'.join(native) + '\n'


def run(work, command):
    proc = subprocess.run(command, cwd=work, text=True, capture_output=True, timeout=90,
                          env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
    log = proc.stderr + proc.stdout
    problem = re.search(r'^.*(?:warning:|error:|unrecognized|unknown parameter|aborted).*$', log, re.I | re.M)
    if problem or proc.returncode:
        raise ValueError(problem[0] if problem else log[:1200])
    return proc.stdout


def compare(work, args, device, corner, report):
    boxes = grid(args.root, device, corner)
    cases = list(points(device, boxes, corner))
    contacts = 'nrd=.1 nrs=.2' if args.low_resistance else 'nrd=1 nrs=2'
    raw, native = decks(args.root, device, corner, cases, contacts)
    (work / 'raw.cir').write_text(raw)
    (work / 'mirch.cir').write_text(native)
    result = json.loads(run(work, [args.mirch, 'bias', 'mirch.cir', '--json']))
    if result['solve'] != 'ok':
        raise ValueError(result['solve'])
    models = result['devices']
    log = run(work, [args.ngspice, '-n', '-b', 'raw.cir'])
    if 'BSIM4v5 models' not in log:
        raise ValueError('expected BSIM4v5 dispatch')
    currents = list(map(float, (work / 'wave').read_text().split()[1:]))
    selected = {}
    for block in log.split('BSIM4v5 models')[1:]:
        names = re.findall(r'\bx(\d+):', block)
        cols = [re.search(r'^\s*' + k + r'\s+(.+)$', block, re.M)[1].split()
                for k in ('lmin', 'lmax', 'wmin', 'wmax')]
        for name, *values in zip(names, *cols, strict=True):
            selected[int(name)] = boxes.index(tuple(map(float, values)))
    if len(selected) != len(cases):
        raise ValueError('incomplete ngspice model selection report')
    for i, (point, ref) in enumerate(zip(cases, currents, strict=True)):
        model = models[f'M{i}']['model']
        actual = models[f'vd{i}']['terminals']['p']['i']
        expected = f'sky130_fd_pr__{device}.{selected[i]}'
        if report:
            report.write(json.dumps(dict(device=device, corner=corner, temp_c=TEMP[corner],
                                         point=point, contacts=contacts if point[-1] else 'nrd=0 nrs=0',
                                         model=model, raw_model=expected,
                                         current=actual, raw_current=ref), allow_nan=False) + '\n')
        if (model != expected or (i < len(boxes) and i != selected[i])
                or not math.isclose(actual, ref, rel_tol=1e-7, abs_tol=1e-14)):
            raise ValueError(f'{point} {model} got {actual:.16g} A, raw {expected} {ref:.16g} A')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--mirch', type=Path, required=True)
    parser.add_argument('--ngspice', type=Path, required=True)
    parser.add_argument('--corner', choices=skyfamily.CORNERS)
    parser.add_argument('--device', choices=skyfamily.DEVICES)
    parser.add_argument('--report', type=Path)
    parser.add_argument('--low-resistance', action='store_true',
                        help='use nrd=.1 nrs=.2 for explicit-layout probes')
    args = parser.parse_args()
    args.root, args.ngspice, args.mirch = args.root.resolve(), args.ngspice.resolve(), args.mirch.resolve()
    corners = [args.corner] if args.corner else skyfamily.CORNERS
    devices = [args.device] if args.device else skyfamily.DEVICES
    if '"' in str(args.root):
        parser.error('quote in raw ngspice include path')
    report = args.report.open('x') if args.report else None
    try:
        for corner in corners:
            with TemporaryDirectory() as tmp:
                work = Path(tmp)
                (work / 'models.inc').write_text(skyfamily.library(args.root, corner, devices))
                for device in devices:
                    case = work / device
                    case.mkdir()
                    (case / 'models.inc').hardlink_to(work / 'models.inc')
                    try:
                        compare(case, args, device, corner, report)
                    except (ValueError, OSError, KeyError) as exc:
                        parser.error(f'--corner {corner} --device {device} {exc}')
    finally:
        if report:
            report.close()


if __name__ == '__main__':
    main()
