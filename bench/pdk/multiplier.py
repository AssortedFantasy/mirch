"""Cold-start arithmetic census and sampled settling on connected ASAP7 RVT cells."""

import argparse
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.pdk import multiplier_gear as gear


CELLS = [part + '_ASAP7_75t_R' for part in ('AND2x2', 'FAx1', 'INVx1')]
CONTROLS = {
    'loose': ' maxstep=5p rtol=1e-3 atol=1e-5',
    'trial': ' maxstep=2p rtol=1e-4 atol=1e-6',
    'fine': ' maxstep=1p rtol=5e-5 atol=1e-7',
    'default': '',
}
SAMPLES = {'pre': 40, 'early': 250, 'mid': 400, 'end': 800}
# Use the ASAP7 cell agreement budgets to screen grid sensitivity here.
BUDGETS = dict(ready_s=1e-13, bit_s=1e-13, extrema_V=5e-4, sample_V=5e-4, charge_C=5e-18)


def digest(path):
    h = sha256()
    with path.open('rb') as source:
        for data in iter(lambda: source.read(1 << 20), b''):
            h.update(data)
    return h.hexdigest()


def finite(text):
    number = float(text)
    if not math.isfinite(number):
        raise ValueError(f'non-finite JSON value {text}')
    return number


def rail(word, bit):
    return 0.7 * ((word >> bit) & 1)


def includes(root, section=None):
    library = root / ('process.lib' if section else 'process.inc')
    return [library, *(root / 'rvt' / 'schematic' / (c + '.inc') for c in CELLS)]


def circuit(width, a, b, after, offset=0, bondwire=False, temperature=25):
    """Compress partial products in FIFO order, restoring both inverted FA outputs."""
    gate, adder, inverter = CELLS

    def source(v):
        return f'pwl(0 0 50p {v})' if offset else str(v)

    supply = 'source' if bondwire else 'vdd'
    lines = [f'Vdd {supply} 0 ' + source('.7')]
    if bondwire:
        lines.extend(['Rpkg source tap .1', 'Lpkg tap vdd 100p'])
    lines.append(f'.temp {temperature}')
    for i in range(width):
        x = rail(a, i)
        initial = f'0 0 50p {x}' if offset else f'0 {x}'
        drive = x if after is None else (
            f'pwl({initial} {offset+50}p {x} {offset+70}p {rail(after, i)})')
        lines += [f'Va{i} a{i} 0 {drive}', f'Vb{i} b{i} 0 {source(rail(b, i))}']

    columns = [deque() for _ in range(2 * width)]
    for i, j in product(range(width), repeat=2):
        node = f'p{i}_{j}'
        lines.append(f'X{node} a{i} b{j} vdd 0 {node} {gate}')
        columns[i + j].append(node)

    outputs = []
    k = 0
    for i, col in enumerate(columns):
        while len(col) > 1:
            k += 1
            x, y = col.popleft(), col.popleft()
            z = col.popleft() if col else '0'
            lines += [
                f'Xfa{k} {x} {y} {z} cn{k} sn{k} vdd 0 {adder}',
                f'Xci{k} cn{k} vdd 0 c{k} {inverter}',
                f'Xsi{k} sn{k} vdd 0 s{k} {inverter}',
            ]
            col.append(f's{k}')
            columns[i + 1].append(f'c{k}')
        outputs.append(col[0])
        lines.append(f'Cload{i} {col[0]} 0 2f')
    return lines, outputs


def deck(root, width, a, b, after, control, offset=0, method=None, bondwire=False,
         section=None, temperature=25):
    lines = [f'.include "{path}"' for path in includes(root, section)]
    if section:
        lines[0] = f'.lib "{root / "process.lib"}" {section}'
    design, outputs = circuit(width, a, b, after, offset, bondwire, temperature)
    lines.extend(design)
    if after is None:
        lines.append('.op')
        lines.extend(f'.measure bit{i} v({node})' for i, node in enumerate(outputs))
    else:
        window = f'from={offset+50}p to={offset+800}p'
        for i, node in enumerate(outputs):
            for key, ps in SAMPLES.items():
                lines.append(f'.measure {key}{i} v({node}) at={ps+offset}p')
            for op in ('min', 'max'):
                lines.append(f'.measure {op}{i} v({node}) {op} {window}')
            band = 'lower=.63' if rail(after * b, i) else 'upper=.07'
            lines.append(f'.measure stable{i} v({node}) settled {band} {window}')
        lines += [f'.measure charge i(Vdd) integral {window}',
                  f'.tran to={offset+800}p' + CONTROLS[control]]
        if method:
            lines[-1] += f' method={method}'
    return '\n'.join([*lines, '.end', ''])


def value(row, key, unit):
    if 'ngspice' in row:
        return row['ngspice'][key]
    item = row['reply']['results'][key]
    if (item['status'] != 'ok' or item['unit'] != unit or
            type(item['value']) not in (int, float) or not math.isfinite(item['value'])):
        raise ValueError(f'invalid {key} measurement {item}')
    return item['value']


def consume(row, width, offset=0):
    words = {'bit': row['a'] * row['b']}
    if row['after'] is not None:
        words = {'pre': row['a'] * row['b'], 'end': row['after'] * row['b']}
    row['expected'] = words
    if 'reply' in row:
        reply = row['reply']
        if reply['status'] != 'ok':
            return reply.get('error', {}).get('code', reply['status'])
        if reply['solve'] != 'ok' or row['returncode'] != 0:
            raise ValueError('unexpected exit or solve status')

    bits = range(2 * width)
    target = {f'{key}{i}': rail(word, i) for key, word in words.items() for i in bits}
    errors = {key: abs(value(row, key, 'V') - v) for key, v in target.items()}
    row.update(rail_error_V=max(errors.values()), worst_pin=max(errors, key=errors.get))
    if row['rail_error_V'] > .07:
        if any(abs(value(row, k, 'V') - (.7 - v)) <= .07 for k, v in target.items()):
            return 'wrong'
        return 'out_of_band'

    if row['after'] is not None:
        times = [value(row, f'stable{i}', 's') for i in bits]
        for i, at in enumerate(times):
            confirmed = (row['stop_s'] if 'ngspice' in row else
                         row['reply']['stats']['confirmed_at'][f'stable{i}'])
            if not (offset+50)*1e-12 <= at <= confirmed or abs(confirmed-(offset+800)*1e-12) > 1e-21:
                raise ValueError(f'invalid settlement on bit {i} at {at} confirmed through {confirmed}')
        row.update(last_bit=times.index(max(times)), ready_s=max(times),
                   charge_C=value(row, 'charge', 'C'))
        for tag in ('early', 'mid', 'min', 'max'):
            for i in bits:
                value(row, f'{tag}{i}', 'V')
    return 'ok'


def deltas(row, ref, width):
    def worst(keys, unit):
        return max(abs(value(row, f'{k}{i}', unit) - value(ref, f'{k}{i}', unit))
                   for k in keys for i in range(2 * width))

    return dict(ready_s=abs(row['ready_s'] - ref['ready_s']), bit_s=worst(['stable'], 's'),
                extrema_V=worst(['min', 'max'], 'V'), sample_V=worst(SAMPLES, 'V'),
                charge_C=abs(row['charge_C'] - ref['charge_C']))


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def mirch(args, case, row):
    a, b, _, control = case
    text = deck(args.asap7, args.width, *case, args.offset, args.method, args.bondwire,
                args.section, args.temp)
    row['deck_sha256'] = sha256(text.encode()).hexdigest()
    if args.emit:
        with (args.emit / f'u{args.width}-{a}-{b}-{control}.cir').open('x') as f:
            f.write(text)
    command = [args.mirch, '--osdi', args.osdi, '-']
    proc = subprocess.run(command, input=text, capture_output=True, text=True,
                          timeout=args.timeout, errors='replace')
    row['returncode'] = proc.returncode
    if proc.stderr:
        row['stderr'] = proc.stderr[:2048]
    try:
        row['reply'] = json.loads(proc.stdout, parse_constant=finite, parse_float=finite)
    except ValueError:
        row['stdout'] = proc.stdout[:512]
        raise


def simulate(args, case):
    start = time.perf_counter()
    cpu = child_cpu()
    a, b, after, control = case
    row = dict(a=a, b=b, after=after, control=control)
    try:
        if control in gear.PROFILES:
            design, outputs = circuit(args.width, a, b, after, args.offset, args.bondwire)
            gear.run(args, row, design, outputs, includes(args.asap7)[1:], SAMPLES)
        else:
            mirch(args, case, row)
        row['status'] = consume(row, args.width, args.offset)
        if args.method and 'reply' in row and row['status'] == 'ok':
            reported = row['reply']['stats']['method']
            if reported != args.method:
                raise ValueError(f'requested {args.method}, got {reported}')
    except subprocess.TimeoutExpired:
        row['status'] = 'timeout'
    except OSError as exc:
        row.update(status='launch_error', detail=str(exc))
    except (ValueError, TypeError, KeyError, AttributeError, OverflowError) as exc:
        row.update(status='invalid_reply', detail=str(exc))
    if args.jobs == 1:
        row['child_cpu_s'] = child_cpu() - cpu
    row['wall_s'] = time.perf_counter() - start
    return row


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('analysis', choices=['dc', 'tran'])
    p.add_argument('--mirch', type=Path, default=os.getenv('MIRCH', 'out/mirch'))
    p.add_argument('--asap7', type=Path, default=os.getenv('ASAP7', 'out/process/fins'))
    p.add_argument('--section', choices=('tt', 'ff', 'ss'), help='select a section of an all-corners library')
    p.add_argument('--temp', type=float, default=25, help='ambient temperature in Celsius')
    p.add_argument('--osdi', type=Path, help='use a trusted alternate native CMG module and record its hash')
    p.add_argument('--width', type=int, default=4, metavar='BITS',
                   help='2–8, or up to 32 for a single DC word with --a and --b')
    p.add_argument('--a', type=int, help='one DC operand or starting A for a transient')
    p.add_argument('--b', type=int, help='one DC operand or constant B for a transient')
    p.add_argument('--after', type=int, help='final A for a transient')
    p.add_argument('--controls', nargs='+', choices=CONTROLS)
    p.add_argument('--method', choices=('bdf', 'sdirk2', 'trap'),
                   help='request and check a transient method on builds that support selection')
    p.add_argument('--bondwire', action='store_true',
                   help='feed all cells through a shared 100 milliohm, 100 pH series RL')
    p.add_argument('--power-up', dest='offset', action='store_const', const=500, default=0,
                   help='ramp supplies and initial inputs, delay transient launch by 500 ps')
    p.add_argument('--ngspice', type=Path, help='also check both ngspice grids with --power-up')
    p.add_argument('--cache', type=Path, default='out/process/cache/asap7', help='ASAP7 model cache')
    p.add_argument('--jobs', type=int, default=1, help='concurrent cold starts for DC')
    p.add_argument('--timeout', type=float, default=600, help='seconds per process')
    p.add_argument('--emit', type=Path, help='save the generated Mirch decks here')
    p.add_argument('--report', type=Path, required=True, help='new JSONL report')
    args = p.parse_args()
    args.asap7 = args.asap7.resolve()
    args.mirch = args.mirch.absolute()
    if args.ngspice and (args.section or args.temp != 25 or args.osdi):
        p.error('the paired ngspice control requires the single-corner TT kit at 25 C')
    if not math.isfinite(args.temp) or args.temp <= -273.15:
        p.error('temperature must be finite and above absolute zero')
    args.external_module = args.osdi is not None
    args.osdi = args.osdi.absolute() if args.osdi else args.asap7 / 'process.osdi'
    if args.jobs < 1 or args.timeout <= 0 or not math.isfinite(args.timeout):
        p.error('jobs and timeout must be positive')
    if not 2 <= args.width <= 32:
        p.error('width must be between 2 and 32 bits')
    # A 16-bit census would launch over four billion child processes.
    # The fixed 800 ps settling window is only exercised on smaller designs.
    if args.width > 8 and (args.analysis != 'dc' or args.a is None or args.b is None):
        p.error('widths above 8 require dc with both --a and --b')
    if any(x is not None and x not in range(2**args.width) for x in (args.a, args.b, args.after)):
        p.error('operands must fit width')
    if args.analysis == 'dc':
        if args.controls or args.after is not None or args.offset or args.ngspice or args.method or args.bondwire:
            p.error('launch and reference options require tran')
    else:
        if args.ngspice and not args.offset:
            p.error('--ngspice requires --power-up for matched initialization')
        if args.jobs != 1:
            p.error('run transient controls sequentially with --jobs 1')
        half = 2**(args.width - 1)
        args.a = half - 1 if args.a is None else args.a
        args.b = 2 * half - 1 if args.b is None else args.b
        args.after = half if args.after is None else args.after
        args.controls = args.controls or ['trial', 'fine', 'default']
        if len(set(args.controls)) != len(args.controls):
            p.error('duplicate control')
    return args


def manifest(args):
    root = args.asap7
    process = json.loads((root / 'process.json').read_text())
    if process['kit'] != 'asap7' or (not args.section and process['corner'] != 'tt'):
        raise ValueError('prepare the single-corner ASAP7 TT kit')
    if args.section and args.section not in process.get('sections', []):
        raise ValueError('prepare an ASAP7 all-corners project to use --section')
    files = includes(root, args.section)
    hashes = {str(f.relative_to(root)): digest(f) for f in files}
    hashes['process.osdi'] = digest(args.osdi)
    if (hashes[files[0].name] != process['library_sha256'] or
            (not args.external_module and hashes['process.osdi'] != process['module_sha256'])):
        raise ValueError('process files differ from process.json')
    meta = dict(width=args.width, analysis=args.analysis, jobs=args.jobs, timeout_s=args.timeout,
                section=args.section, temperature_C=args.temp, external_module=args.external_module,
                mirch_sha256=digest(args.mirch), inputs_sha256=hashes,
                cpus=sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
                load_average=os.getloadavg(), argv=sys.argv, offset_ps=args.offset, method=args.method,
                bondwire=args.bondwire, controls={k: CONTROLS[k] for k in args.controls or []})
    if args.ngspice:
        meta.update(ngspice_sha256=digest(args.ngspice), ngspice_profiles=gear.PROFILES)
    return meta


def main():
    start = time.perf_counter()
    # An exec can retain the launching shell's already-reaped child usage.
    initial_cpu = child_cpu()
    initial_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    args = arguments()
    meta = manifest(args)
    if args.emit:
        args.emit.mkdir(exist_ok=True, parents=True)
    if args.analysis == 'dc':
        words = range(2**args.width)
        cases = list(product(words if args.a is None else [args.a],
                             words if args.b is None else [args.b], [None], ['dc']))
    else:
        cases = [(args.a, args.b, args.after, c) for c in args.controls]
        if args.ngspice:
            cases.extend((args.a, args.b, args.after, c) for c in gear.PROFILES)

    with args.report.open('x') as out:
        def record(**data):
            print(json.dumps(data, allow_nan=False), file=out, flush=True)

        record(meta=meta, requested=len(cases))
        counts = Counter()
        passed = {}
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for row in pool.map(lambda c: simulate(args, c), cases):
                counts[row['status']] += 1
                if args.analysis == 'tran' and row['status'] == 'ok':
                    passed[row['control']] = row
                record(case=row)
        peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        summary = dict(counts=counts, child_cpu_s=child_cpu() - initial_cpu,
                       max_child_kib=peak, peak_may_be_inherited=bool(initial_rss and peak == initial_rss))
        # A rebuild during a long census can silently mix executables.
        try:
            after = manifest(args)
            changed = [k for k in meta if k.endswith('_sha256') and meta[k] != after[k]]
        except (OSError, ValueError, KeyError) as exc:
            changed = [str(exc)]
        if changed:
            summary['invalidated'] = changed
        outside = {}
        if not changed and args.analysis == 'tran' and len(cases) > 1:
            anchor = ('ng_fine' if args.ngspice else
                      next(k for k in reversed(CONTROLS) if k in args.controls))
            summary['reference'] = anchor
            summary['budgets'] = BUDGETS
            summary['absolute_differences'] = {
                k: deltas(row, passed[anchor], args.width) for k, row in passed.items()
                if anchor in passed and k != anchor
            }
            for k, errors in summary['absolute_differences'].items():
                exceeded = [name for name, limit in BUDGETS.items() if errors[name] > limit]
                if exceeded:
                    outside[k] = exceeded
            summary['outside_budget'] = outside
        summary['wall_s'] = time.perf_counter() - start
        record(summary=summary)
        if changed:
            print(f'Inputs changed during the run {changed}, see {args.report}', file=sys.stderr)
            return 1
        if counts['ok'] != len(cases):
            print(f'{dict(counts)} of {len(cases)} requested, see {args.report}', file=sys.stderr)
            return 1
        if outside:
            print(f'Grid differences exceed budgets for {outside}, see {args.report}', file=sys.stderr)
            return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
