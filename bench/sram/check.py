"""Verify 6T write boundaries against direct charge integration and optionally SPICE."""
import argparse
from dataclasses import asdict, replace
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import reference_bins

from deck import Case, deck, probes, sequence


def reference(trials, binary, subdivisions):
    params = ''.join(f'{c.width} {int(c.complement)} {c.coupling} {c.access} {c.neighbor} {subdivisions}\n'
                     for c in trials)
    out = subprocess.check_output([binary], input=params, text=True)
    rows = []
    for line in out.splitlines():
        rows.append({k: float(v) for k, v in (p.split('=') for p in line.split())})
    if len(rows) != len(trials):
        raise ValueError("missing reference result")
    return rows


def build_oracle(directory):
    target = directory / 'sram-ref'
    subprocess.run([os.getenv('CXX', 'c++'), '-O3', '-std=c++20',
                    Path(__file__).with_name('reference.cpp'), '-o', target], check=True)
    return target


def states(row):
    words = []
    for j in range(3):
        bits = ''
        for r in range(2):
            for c in range(2):
                q, n = (row[f's{j}_{side}{r}_{c}'] for side in 'qn')
                def at(b):
                    return abs(q - b) <= .1 and abs(n - (1-b)) <= .1
                bits += '1' if at(1) else '0' if at(0) else 'x'
        words.append(bits)
    return words


def classify(case, row):
    words = states(row)
    expected = ''.join(str(case.initial(r, c)) for r in range(2) for c in range(2))
    if any('x' in word for word in words):
        return 'unresolved'
    if any(word[1:] != expected[1:] for word in words):
        return 'neighbor_upset'
    if words[0] != expected or words[2] != words[1]:
        return 'destructive_read'
    return 'failed_write' if words[1] == expected else 'written'


def score(case, actual, gold):
    if set(actual) != set(gold) or not all(math.isfinite(v) for v in actual.values()):
        raise ValueError(f'missing or invalid results {actual}')
    if states(actual) != states(gold) or classify(case, actual) == 'unresolved':
        raise ValueError(f'hold or readback changed {states(actual)} vs {states(gold)}')
    errors = {}
    for k, ideal in gold.items():
        if k.startswith('read'):
            limit = 2e-12
        elif k.startswith('s') and not k.startswith('sense'):
            limit = .1
        else:
            limit = .002
        errors[k] = abs(actual[k] - ideal) / limit
    return errors


def solve(directory, binary, engine, text, case, names=None, timeout=30):
    directory.joinpath('cell.cir').write_text(text)
    flags = {'mirch': [], 'generic': ['--generic'], 'memory': ['--memory'],
             'ngspice': ['-n', '-b'], 'xyce': ['-quiet']}[engine]
    run = subprocess.run([binary, *flags, 'cell.cir'], cwd=directory, text=True,
                         capture_output=True, timeout=timeout,
                         env=dict(os.environ, HOME=str(directory), OMP_NUM_THREADS='1',
                                  OPENBLAS_NUM_THREADS='1', LC_ALL='C'))
    out = run.stdout
    if run.returncode or re.search('error|aborted|fatal', run.stderr, re.I):
        raise ValueError(f'exit {run.returncode}: {run.stderr[-500:]} {out[-500:]}')
    if names is None:
        names = {k for k, *_ in probes(case, list(sequence(case)))}
    if engine in ('ngspice', 'xyce'):
        if engine == 'ngspice' and 'Using KLU' not in out:
            raise ValueError('ngspice without KLU')
        matches = re.findall(r'^([a-z0-9_]+)\s*=\s*(\S+)', out.lower(), re.M)
        row = {k: float(v) for k, v in matches if k in names}
        stats = {}
    else:
        obj = json.loads(out)
        if obj['status'] != 'ok' or obj['solve'] != 'ok':
            raise ValueError(out[-500:])
        row = {}
        for k, value in obj['results'].items():
            if value['unit'] != ('s' if k.startswith('read') else 'V') or value['status'] != 'ok':
                raise ValueError(f'bad {k}: {value}')
            row[k] = value['value']
        stats = obj['stats']
        if engine == 'memory' and stats['method'] != 'memory':
            raise ValueError(f'unexpected fallback {stats}')
    if set(row) != names:
        raise ValueError(f'missing {names - set(row)}, extra {set(row)-names}')
    return row, stats


def cases(full, oracle):
    controls = [Case(complement=inv, access=a, coupling=cc)
                for cc in (0, .2) for inv in (False, True) for a in (2, 1.5)]
    out = [*controls, Case(neighbor=.5), Case(neighbor=.6)]
    if not full:
        return out + [Case(width=w) for w in (0, 29, 30, 200)]
    # Refine every observed change on the initial 10 ps sweep to a 1 ps grid.
    for control in controls:
        trials = [replace(control, width=w) for w in range(0, 201, 10)]
        flags = [classify(c, y) for c, y in zip(trials, reference(trials, oracle, 4))]
        if flags[0] != 'failed_write' or flags[-1] != 'written':
            raise ValueError(f'unexpected boundary {control}: {flags}')
        out.extend(trials)
        for i in range(1, len(trials)):
            if flags[i] != flags[i-1]:
                out.extend(replace(control, width=w) for w in range(i*10-9, i*10))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mirch', type=Path)
    p.add_argument('--refs', type=Path, help='directory containing ngspice-47 and Xyce-7.10.0')
    p.add_argument('--engines', nargs='+', default=['mirch'],
                   choices=('mirch', 'memory', 'generic', 'ngspice', 'xyce'))
    p.add_argument('--sweep', action='store_true')
    p.add_argument('--step', type=float, default=5., help='maximum step in ps')
    p.add_argument('--rtol', type=float, default=.0001)
    p.add_argument('--atol', type=float, default=1e-6)
    p.add_argument('--report', type=Path)
    p.add_argument('--show', action='store_true')
    args = p.parse_args()
    paths = {k: args.mirch.resolve() for k in ('mirch','memory','generic')}
    paths.update(reference_bins(p, args.engines, args.refs))
    runs = []
    failures = []
    summary = {e: 0 for e in args.engines}
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        binary = build_oracle(tmp)
        trials = cases(args.sweep, binary)
        coarse = reference(trials, binary, 8)
        gold = reference(trials, binary, 16)
        refinement = max(max(score(c, a, b).values()) for c, a, b in zip(trials, coarse, gold))
        if refinement > .1:
            raise ValueError(f'oracle refinement consumed {refinement} budgets')
        for config, ref in zip(trials, gold):
            data = dict(case=asdict(config), reference=ref, status=classify(config, ref))
            for engine in args.engines:
                dialect = engine if engine in ('ngspice', 'xyce') else 'mirch'
                text = deck(config, dialect, args.step, args.rtol, args.atol)
                record = dict(sha256=hashlib.sha256(text.encode()).hexdigest())
                try:
                    y, stats = solve(tmp, paths[engine], engine, text, config)
                    record.update(values=y, stats=stats)
                    errors = score(config, y, ref)
                    record.update(errors=errors, worst=max(errors.values()))
                    summary[engine] = max(summary[engine], record['worst'])
                    if record['worst'] > 1:
                        k = max(errors, key=errors.get)
                        raise ValueError(f'{k} {y[k]} vs {ref[k]}, {errors[k]:.5g} budgets')
                except (ValueError, KeyError, subprocess.TimeoutExpired) as problem:
                    failures.append(f'{engine} {config} {problem}')
                    record['failure'] = str(problem)
                data[engine] = record
            runs.append(data)
    if args.report:
        hashes = {k: hashlib.sha256(paths[k].read_bytes()).hexdigest() for k in args.engines}
        args.report.write_text(json.dumps(dict(command=sys.argv, runs=runs, failures=failures,
                              refinement=refinement, executables=hashes), allow_nan=False, indent=2)+'\n')
    if args.show:
        print(len(trials), 'cases, refinement', refinement, 'scores', summary, 'failures', len(failures))
    if failures:
        sys.exit(f'{failures[0]}\nReplay with {sys.executable} {" ".join(sys.argv)}')


if __name__ == '__main__':
    main()
