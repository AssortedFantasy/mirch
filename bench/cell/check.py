"""Validate level 1 cells against standalone RK4 and a scalar mirror solution."""
import argparse
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import time


@dataclass(frozen=True)
class Case:
    offset_mv: int = 0
    stages: int = 0   # zero selects the mirror
    width: float = 1.
    load: int = 10
    rise: bool = True

    def probes(self):
        if not self.stages:
            return dict(gate='V', ref='A', copy='A')
        return dict(t20='s', t50='s', t80='s', charge='C',
                    **{f'rail{i}': 'V' for i in range(1, self.stages+1)})


def cases(widths):
    out = [Case(mv) for mv in (0, -10, 10, 0)]
    for rise in (True, False):
        for change in (False, True):
            for i in range(widths):
                n = 8 if change and i % 2 else 6
                out.append(Case(0, n, .9 + .2*i/(widths-1), 10, rise))
        out.extend(Case(0, 6, 1., load, rise) for load in (10, 40, 10))
    return out


def deck(c, ng, step, rtol, atol=1e-8):
    # Set junction IS far below the current budget. Omit TOX in ngspice MOS1
    # to disable oxide capacitance. All capacitors are explicit.
    extra = ' is=1e-30' if ng else ''
    lines = [f'.model nmod nmos (level=1 vto=0.45 kp=200u lambda=0.04{extra})']
    if ng:
        rel = rtol if c.stages else 1e-9
        lines = ['level 1 validation', f'.option klu gmin=1e-20 reltol={rel} '
                 'abstol=1e-17 vntol=1e-12'] + lines
    if not c.stages:
        lines.extend(['Iref 0 g 10u', 'Vref g d 0', 'Mref d g 0 0 nmod w=1u l=180n',
                      'E1 c 0 g 0 1', f'Vcopy b c {c.offset_mv}m',
                      'Mcopy b g 0 0 nmod w=1u l=180n'])
        if ng:
            lines.extend(['.control', 'set numdgt=17', 'op', 'print v(g) i(vref) i(vcopy)'])
        else:
            lines.extend(['.op', '.measure gate v(g)', '.measure ref i(Vref)',
                          '.measure copy i(Vcopy)'])
    else:
        a, b = (0, 1.8) if c.rise else (1.8, 0)
        lines.extend([f'.model pmod pmos (level=1 vto=-0.5 kp=100u lambda=0.025{extra})',
                      'Vdd vdd 0 1.8', f'Vin x0 0 pwl(0 {a} 1n {a} 1.1n {b} 10n {b})'])
        for i in range(1, c.stages+1):
            w = c.width if i == c.stages else 1.
            load = c.load if i == c.stages else 10
            lines.extend([f'Mn{i} x{i} x{i-1} 0 0 nmod w={w}u l=180n',
                          f'Mp{i} x{i} x{i-1} vdd vdd pmod w={w*1.7}u l=180n',
                          f'C{i} x{i} 0 {load}f'])
        if ng:
            lines.append(f'.tran {step}p 10n 0 {step}p')
        else:
            lines.append(f'.tran to=10n maxstep={step}p rtol={rtol} atol={atol}')
        edge = 'rise=1' if c.rise else 'fall=1'
        for pct, voltage in [(20, .36), (50, .9), (80, 1.44)]:
            probe = f'v(x{c.stages})'
            lines.append(f'.measure tran t{pct} when {probe}={voltage} {edge}' if ng else
                         f'.measure t{pct} {probe} {edge} level={voltage}')
        lines.append('.measure tran charge integ i(vdd) from=0 to=10n' if ng else
                     '.measure charge i(Vdd) integral')
        for i in range(1, c.stages+1):
            lines.append(f'.measure tran rail{i} find v(x{i}) at=10n' if ng else
                         f'.measure rail{i} v(x{i}) at=10n')
    if ng:
        if c.stages:
            lines.extend(['.control', 'run'])
        lines.append('.endc')
    return '\n'.join(lines + ['.end', ''])


def mirror(mv):
    # Both drains remain in saturation with |offset| <= 10 mV.
    def current(v, delta):
        return .5 * 200e-6 / .18 * (v-.45)**2 * (1+.04*(v+delta))
    lo, hi = .45, 1.8
    for _ in range(60):
        v = (lo+hi)/2
        if current(v, 0) > 1e-5:
            hi = v
        else:
            lo = v
    return dict(gate=v, ref=1e-5, copy=-current(v, mv/1000))


def reference(suite, steps, binary):
    rows = ''.join(f'{c.stages} {c.width} {c.load} {int(c.rise)} {steps}\n'
                   for c in suite if c.stages)
    data = subprocess.check_output([binary], input=rows, text=True).splitlines()
    points = iter(data)
    return [dict(zip(c.probes(), map(float, next(points).split()), strict=True))
            if c.stages else mirror(c.offset_mv) for c in suite]


def metrics(c, raw):
    if not all(map(math.isfinite, raw.values())):
        raise ValueError(f'nonfinite value in {raw}')
    if not c.stages:
        return dict(gate=raw['gate'], ref=raw['ref'], copy=-raw['copy'])
    return dict(delay=raw['t50']-1.05e-9,
                slew=(raw['t80']-raw['t20']) * (1 if c.rise else -1),
                energy=-1.8*raw['charge'],
                **{k: v for k, v in raw.items() if k.startswith('rail')})


def budget(key, expected):
    if key in ('delay', 'slew'):
        return 1e-12 + .005*abs(expected)
    if key == 'energy':
        return 1e-17 + .01*abs(expected)
    if key == 'gate':
        return 1e-6
    if key in ('ref', 'copy'):
        return 1e-11
    return 1e-3


def errors(c, raw, ref):
    actual, gold = metrics(c, raw), metrics(c, ref)
    return {k: abs(actual[k]-v)/budget(k, v) for k, v in gold.items()}


def decode_ng(c, text):
    if 'Using KLU' not in text or 'Error' in text:
        raise ValueError(text[-1000:])
    pairs = re.findall(r'^(\S+)\s+=\s+(\S+)', text, re.M)
    names = {'v(g)': 'gate', 'i(vref)': 'ref', 'i(vcopy)': 'copy'}
    result = {names.get(k, k): float(v) for k, v in pairs if k in c.probes() or k in names}
    if result.keys() != c.probes().keys():
        raise ValueError(text[-1000:])
    return result


def decode_mirch(c, case_id, r):
    if r['case'] != case_id or r['status'] != 'ok' or r['solve'] != 'ok':
        raise ValueError(r)
    out = {}
    for k, unit in c.probes().items():
        item = r['results'][k]
        if item['unit'] != unit or item['status'] != 'ok':
            raise ValueError(r)
        out[k] = float(item['value'])
    return out


def settings(args, ng):
    if ng:
        return args.ng_step or args.step, args.ng_rtol or args.rtol, args.atol
    return args.step, args.rtol, args.atol


def mirch_options(args, batch):
    options = ['--generic'] if args.generic else ['--feed'] if args.feed else []
    if batch:
        options.append('--batch')
        if args.reuse:
            options.append('--reuse')
    return options


def run(args):
    # Keep request order and use in-process overrides for consecutive geometry edits.
    engine = args.worker
    ng = engine == 'ngspice'
    exe = getattr(args, engine).resolve()
    suite = cases(args.widths)
    hashes = []
    lines = ['batch', '.control'] if ng else []
    with tempfile.TemporaryDirectory() as tmp:
        for i, c in enumerate(suite):
            text = deck(c, ng, *settings(args, ng))
            path = f'c{i}.cir'
            hashes.append(hashlib.sha256(text.encode()).hexdigest())
            prev = suite[i-1] if i else None
            reuse = (prev and c.stages and c.stages == prev.stages and
                     c.rise == prev.rise and not args.reload)
            if ng:
                if i:
                    lines.append('destroy all')
                lines.append(f'echo case{i}')
                if reuse:
                    if prev.width != c.width:
                        lines.extend([f'alter @mn{c.stages}[w] = {c.width}u',
                                      f'alter @mp{c.stages}[w] = {1.7*c.width}u'])
                    if prev.load != c.load:
                        lines.append(f'alter c{c.stages} = {c.load}f')
                    lines.append('run')
                    continue
                if i:
                    lines.append('remcirc')
                lines.append(f'source {path}')
            elif reuse:
                target = '-' if args.reuse else base
                lines.append(f'case{i} {target} mn{c.stages}.w={c.width}u '
                             f'mp{c.stages}.w={1.7*c.width}u c{c.stages}.c={c.load}f')
                continue
            else:
                base = path
                lines.append(f'case{i} {path}')
            (Path(tmp) / path).write_text(text)
        script = '\n'.join(lines + (['quit', '.endc', '.end'] if ng else []) + [''])
        if ng:
            (Path(tmp) / 'batch.cir').write_text(script)
        options = ['-n', '-b', 'batch.cir'] if ng else mirch_options(args, True)
        proc = subprocess.run([exe, *options],
                              cwd=tmp, input='' if ng else script, text=True,
                              capture_output=True, timeout=120)
        if proc.returncode or 'Error' in proc.stderr:
            sys.exit(f'{engine} failed\n{proc.stderr[:1000]}\n{proc.stdout[-500:]}')
        chunks = (re.split(r'^case\d+$', proc.stdout, flags=re.M)[1:] if ng
                  else proc.stdout.splitlines())
        if not ng:
            chunks = [json.loads(row) for row in chunks]
        values = [decode_ng(c, chunk) if ng else decode_mirch(c, f'case{i}', chunk)
                  for i, (c, chunk) in enumerate(zip(suite, chunks, strict=True))]
        methods = ['klu'] * len(suite) if ng else [row['stats']['method'] for row in chunks]
        # Keep the requested strategy distinct from the solver actually used.
        # Equal replay grids at different tolerances are not refinement evidence.
        grids = None if ng else [([s['feed_ramps'], s['feed_step']] if 'feed_ramps' in s else None)
                                 for s in (r['stats'] for r in chunks)]
        print(json.dumps(dict(engine=engine, values=values, hashes=hashes, methods=methods,
                              options=options, replay_grids=grids,
                              script_hash=hashlib.sha256(script.encode()).hexdigest(),
                              peak_worker_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                              peak_child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


def audit(args, suite, record):
    """Compare a traced fresh run with each untraced batch result outside the timer."""
    engine = record['engine']
    ng = engine == 'ngspice'
    exe = getattr(args, engine).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        path, trace = Path(tmp) / 'cell.cir', Path(tmp) / 'wave'
        for i, (c, expected, method) in enumerate(zip(suite, record['values'], record['methods'], strict=True)):
            inp = deck(c, ng, *settings(args, ng))
            # --trace would silently change an automatic feed run to SDIRK2.
            save = c.stages and (ng or method == 'sdirk2')
            if ng:
                commands = (f'set wr_singlescale\nset numdgt=17\nwrdata wave v(x{c.stages}) i(vdd)\n'
                            if save else '')
                inp = inp.replace('.endc', commands+'quit\n.endc')
                options = ['-n', '-b']
            path.write_text(inp)
            # Trace requires a single deck. Check a one-row session as well
            # when the timed run requested an elaboration cache.
            one = args.reuse and not ng
            for session in ([True, False] if one and save else [one]):
                if not ng:
                    options = mirch_options(args, session)
                    if save and not session:
                        options = ['--generic', '--trace', 'wave']
                command = [exe, *options] if session else [exe, *options, path]
                proc = subprocess.run(command, input='default cell.cir\n' if session else None,
                                      cwd=tmp, text=True, timeout=15, capture_output=True,
                                      env=dict(os.environ, OMP_NUM_THREADS='1', LC_ALL='C'))
                if proc.returncode:
                    raise ValueError(f'{engine} fresh case{i} failed {proc.stderr[:200]}')
                if ng:
                    actual = decode_ng(c, proc.stdout)
                else:
                    row = json.loads(proc.stdout)
                    actual = decode_mirch(c, 'default', row)
                    if row['stats']['method'] != method:
                        raise ValueError(f"{engine} case{i} batch {method}, fresh {row['stats']['method']}")
                if expected != actual:
                    raise ValueError(f'{engine} case{i} batch {expected} differs from fresh {actual}')
            if save:
                data = trace.read_text().lower().splitlines()
                trace.unlink()
                if ng:
                    points = [(float(t), float(v)) for t, v, _ in map(str.split, data)]
                else:
                    col = data[0].split(',').index(f'v(x{c.stages})')
                    points = [(float(row[0]), float(row[col])) for row in
                              (line.split(',') for line in data[1:])]
                if points[0][0] != 0 or not math.isclose(points[-1][0], 1e-8):
                    raise ValueError(f'{engine} case{i} truncated trace')
                for pct, level in [(20, .36), (50, .9), (80, 1.44)]:
                    edges = [(b > a, t+(u-t)*(level-a)/(b-a))
                             for (t, a), (u, b) in zip(points, points[1:])
                             if a < level <= b or a > level >= b]
                    # ngspice prints six significant digits for these times.
                    if (len(edges) != 1 or edges[0][0] != c.rise or
                            abs(edges[0][1] - expected[f't{pct}']) > 6e-15):
                        raise ValueError(f'{engine} case{i} at {level} V found {edges}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mirch', type=Path)
    p.add_argument('--ngspice', type=Path)
    p.add_argument('--widths', type=int, default=3)
    p.add_argument('--step', type=float, default=50, help='maximum transient step in ps')
    p.add_argument('--rtol', type=float, default=1e-5)
    p.add_argument('--atol', type=float, default=1e-8, help='Mirch voltage tolerance')
    p.add_argument('--ng-step', type=float, help='override ngspice step in ps')
    p.add_argument('--ng-rtol', type=float, help='override ngspice reltol')
    p.add_argument('--reload', action='store_true', help='reload even for fixed topology')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--generic', action='store_true', help='require Mirch SDIRK2 transients')
    mode.add_argument('--feed', action='store_true', help='request Mirch --feed (scalar without --reuse)')
    p.add_argument('--reuse', action='store_true', help='use Mirch --batch --reuse with the chosen strategy')
    p.add_argument('--audit', action='store_true', help='compare fresh runs and count trace edges')
    p.add_argument('--repeat', type=int, default=1)
    p.add_argument('--report', type=Path)
    p.add_argument('--worker', choices=['mirch', 'ngspice'], help=argparse.SUPPRESS)
    args = p.parse_args()
    if (args.feed or args.generic or args.reuse) and not args.mirch:
        p.error('--feed, --generic and --reuse require --mirch')
    engines = [k for k in ('ngspice', 'mirch') if getattr(args, k)]
    controls = (args.step, args.rtol, args.atol, args.ng_step, args.ng_rtol)
    if (not engines or args.widths < 3 or args.repeat < 1 or
            any(x is not None and (not math.isfinite(x) or x <= 0) for x in controls)):
        p.error('specify an engine, at least 3 widths and positive controls')
    if args.worker:
        run(args)
        return
    suite = cases(args.widths)
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'reference'
        subprocess.run([os.getenv('CXX', 'c++'), '-O3', '-std=c++20',
                        Path(__file__).with_name('reference.cpp'), '-o', binary], check=True)
        coarse = reference(suite, 5, binary)
        gold = reference(suite, 10, binary)
    refinement = max(max(errors(c, a, b).values()) for c, a, b in zip(suite, coarse, gold))
    if refinement > .1:
        sys.exit(f'RK4 refinement consumed {refinement:g} budgets')
    def hashes():
        return {k: hashlib.sha256(getattr(args, k).read_bytes()).hexdigest() for k in engines}

    binaries = hashes()
    runs = []
    failures = []
    for trial in range(args.repeat):
        for engine in engines[::(-1)**trial]:
            start = time.perf_counter_ns()
            child = subprocess.run([sys.executable, *sys.argv, '--worker', engine],
                                   capture_output=True, text=True,
                                   env=dict(os.environ, OMP_NUM_THREADS='1', LC_ALL='C'))
            if child.returncode:
                failures.append(child.stderr[:1500])
                runs.append(dict(engine=engine, failure=failures[-1]))
                continue
            record = json.loads(child.stdout)
            record['wall_ns'] = time.perf_counter_ns() - start
            if engine == 'mirch' and args.generic:
                for i, (c, method) in enumerate(zip(suite, record['methods'], strict=True)):
                    if c.stages and method != 'sdirk2':
                        failures.append(f'--generic case{i} used {method}, expected sdirk2')
                        break
            record['errors'] = [errors(c, a, b) for c, a, b in zip(suite, record['values'], gold, strict=True)]
            worst, i, k = max((v, i, k) for i, row in enumerate(record['errors']) for k, v in row.items())
            record['worst'] = worst
            if worst > 1:
                actual, expected = (metrics(suite[i], row[i])[k] for row in (record['values'], gold))
                failures.append(f'{engine} case{i} {suite[i]} {k}={actual:.12g} expected '
                                f'{expected:.12g} +/- {budget(k, expected):.4g} ({worst:.3g} budgets)')
            runs.append(record)
    if args.audit and not failures:
        for record in runs[:len(engines)]:
            try:
                audit(args, suite, record)
            except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
                failures.append(str(exc))
    if binaries != hashes():
        failures.append('Executable changed during comparison')
    if args.report:
        info = dict(command=sys.argv, cases=list(map(asdict, suite)), reference=gold,
                    refinement=refinement, runs=runs, failures=failures,
                    executables=binaries)
        args.report.write_text(json.dumps(info, indent=2, allow_nan=False) + '\n')
    if failures:
        sys.exit(f'{failures[0]}\nReplay with {sys.executable} {" ".join(sys.argv)}')


if __name__ == '__main__':
    main()
