"""Time full transistor-level banks, including generation and result checks."""
import argparse
from dataclasses import asdict
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

from check import solve
from deck import Case, Cycle, driver, render, wordline


def bank(case, writes, rotate, dense, audit, activity):
    cycles = [Cycle(2000 + j*(3220+case.width), case.width, True) for j in range(writes)]
    words = [f'wl{r}' for r in range(rotate)]
    drives = [wordline(cycles[r::rotate], name) for r, name in enumerate(words)]
    if not dense:
        drives.append(driver(cycles, 'pre', True, [False]*writes))

    # The same four commands serve every driven column. Columns of the
    # opposite parity exchange bitline and complement control signals.
    targets = [case.initial(j % rotate, 0) ^ ((1 + j//rotate) % 2) for j in range(writes)]
    for bit in (0, 1):
        drives.append(driver(cycles, f'h{bit}', True, [bit == v for v in targets]))
        drives.append(driver(cycles, f'l{bit}', False, [bit != v for v in targets]))

    def control(col, bit):
        if not dense and col:
            return 'pre', None
        k = bit ^ (col % 2)
        return f'h{k}', f'l{k}'

    probes, rails, swings = [], {}, []
    for j, a in enumerate(cycles):
        row = j % rotate

        def verify(r, c):
            # Each visit to a written row toggles a bit, starting at its IC.
            toggles = (j + rotate - r)//rotate if r < rotate and (dense or not c) else 0
            expected = case.initial(r,c) ^ (toggles % 2)
            for side in ('q','n'):
                tag, node = f's{j}_{side}{r}_{c}', f'{side}{r}_{c}'
                probes.append((tag,node,'at',a.stop))
                rails[tag] = expected ^ (side == 'n')

        # All columns >= 1 of each parity are identical by construction.
        # Audit every cell on the last hold when requested.
        if audit and j == writes-1:
            for r in range(case.rows):
                for c in range(case.columns):
                    verify(r,c)
        else:
            for c in range(3):
                verify(row,c)
            if rotate < case.rows:
                verify(rotate,0)
        if not dense:
            low = 'n' if case.initial(row,1) else 'q'
            probes.append((f'half{j}',f'{low}{row}_1','max',(a.rise,a.stop)))
        if rotate < case.rows:
            low = 'n' if case.initial(rotate,0) else 'q'
            probes.append((f'quiet{j}',f'{low}{rotate}_0','max',(a.start,a.stop)))
        if activity:
            # All grounded rows of the same parity on a given bitline
            # have identical voltages, including with symmetric coupling.
            groups = []
            for c, cols in enumerate((1, case.columns//2, (case.columns-1)//2)):
                nodes = [(f'b{c}',1), (f'z{c}',1)]
                for r in range(min(case.rows, rotate+2)):
                    count = 1 if r < rotate else (case.rows-r+1)//2
                    nodes.extend((f'{side}{r}_{c}',count) for side in ('q','n'))
                for signal, rows in nodes:
                    key = f'a{j}_{signal}'
                    for kind in ('min','max'):
                        probes.append((key+kind,signal,kind,(a.start,a.stop)))
                    groups.append((key,rows*cols))
            swings.append(groups)
    return (cycles, drives, words, control, probes), rails, swings


def worker(opt, case):
    start = time.perf_counter()
    params, rails, swings = bank(case, opt.writes, opt.rotate, opt.dense, opt.audit, opt.activity)
    engine = opt.engine
    dialect = engine if engine in ('ngspice','xyce') else 'mirch'
    text = render(case, dialect, opt.step, opt.rtol, opt.atol, *params)
    names = {p[0] for p in params[-1]}
    setup = time.perf_counter()
    with tempfile.TemporaryDirectory() as d:
        values, stats = solve(Path(d), opt.binary.resolve(), engine, text, case, names, opt.timeout)
    solved = time.perf_counter()
    for tag, expected in rails.items():
        if abs(values[tag] - expected) > .1 or not math.isfinite(values[tag]):
            raise ValueError(f'wrong rail {tag} = {values[tag]} expected {expected}')
    active = []
    total_nodes = 2*case.columns*(case.rows+1)
    for classes in swings:
        switched = 0
        for k, n in classes:
            spread = values[k+'max'] - values[k+'min']
            if not math.isfinite(spread) or spread < 0:
                raise ValueError(f'invalid swing {k} = {spread}')
            switched += n * (spread >= .1)
        active.append(switched / total_nodes)
    fraction = None
    if engine == 'memory':
        devices = 6*case.rows*case.columns + 2*case.columns + 2*(case.columns if opt.dense else 1)
        visits = 1+3*(stats['steps']+stats['rejected'])
        fraction = stats['device_evals']/(devices*visits)
    peaks = {k: v for k,v in values.items() if k not in rails and not k.startswith('a')}
    for k,v in peaks.items():
        if not math.isfinite(v) or v >= .9:
            raise ValueError(f'invalid or disturbed node {k} = {v}')
    scenario = dict(writes=opt.writes, rotate=opt.rotate, dense=opt.dense, width=case.width,
                    coupling=case.coupling, access=case.access,
                    rows=case.rows if case.coupling else min(case.rows, opt.rotate+1))
    error = None
    if opt.gold:
        gold = json.loads(opt.gold.read_text())
        if gold['scenario'] != scenario or gold['peaks'].keys() != peaks.keys():
            raise ValueError('incompatible oracle')
        errors = {k: abs(v - gold['peaks'][k]) for k,v in peaks.items()}
        if errors and max(errors.values()) > .002:
            k = max(errors, key=errors.get)
            raise ValueError(f'{k} = {peaks[k]} vs {gold["peaks"][k]}')
        error = max(errors.values(),default=0.)
    done = time.perf_counter()
    print(json.dumps(dict(case=asdict(case), scenario=scenario, engine=engine, stats=stats,
        peak_error_V=error, peaks=peaks, rails_checked=len(rails), deck_bytes=len(text),
        swinging_fraction=active, device_eval_fraction=fraction,
        generation_s=setup-start, engine_and_parse_s=solved-setup, check_s=done-solved,
        deck_sha256=hashlib.sha256(text.encode()).hexdigest(),
        engine_peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        worker_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss), allow_nan=False))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary', type=Path, help='path to simulator executable')
    p.add_argument('--engine', choices=('mirch','generic','memory','ngspice','xyce'), default='memory')
    p.add_argument('--rows', type=int, default=8)
    p.add_argument('--columns', type=int, default=8)
    p.add_argument('--writes', type=int, default=8)
    p.add_argument('--rotate', type=int, default=1, help='number of rows visited round robin')
    p.add_argument('--dense', action='store_true', help='invert the entire addressed row')
    p.add_argument('--activity', action='store_true', help='measure fraction of all dynamic nodes swinging >=0.1V')
    p.add_argument('--audit', action='store_true', help='check all storage rails at final hold')
    p.add_argument('--width', type=int, default=2000, help='wordline plateau in ps')
    p.add_argument('--coupling', type=float, default=0, help='bitline to storage capacitance in fF')
    p.add_argument('--access', type=float, default=2, help='selected Q access width in um')
    p.add_argument('--step', type=float, default=10, help='max step in ps')
    p.add_argument('--rtol', type=float, default=1e-4)
    p.add_argument('--atol', type=float, default=1e-6)
    p.add_argument('--timeout', type=float, default=90)
    p.add_argument('--report', type=Path)
    p.add_argument('--gold', type=Path, help='peak voltages from independent run')
    p.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    opt = p.parse_args()
    if (opt.rows < 2 or opt.columns < 3 or not 1 <= opt.rotate <= min(opt.rows,opt.writes)
            or opt.coupling < 0 or min(opt.width, opt.step, opt.access, opt.timeout) <= 0):
        p.error('need >=2 rows, >=3 columns and 1 <= rotate <= min(rows,writes)')
    case = Case(width=opt.width, rows=opt.rows, columns=opt.columns, coupling=opt.coupling, access=opt.access)
    if opt.worker:
        worker(opt,case)
        return
    start = time.perf_counter()
    proc = subprocess.run([sys.executable, *sys.argv, '--worker'], capture_output=True, text=True,
                          env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
    if proc.returncode:
        sys.exit(f'{proc.stderr[-650:]}\nReplay with {sys.executable} {" ".join(sys.argv)}')
    output = json.loads(proc.stdout)
    output['script_s'] = time.perf_counter() - start
    output.update(command=sys.argv, executable_sha256=hashlib.sha256(opt.binary.read_bytes()).hexdigest())
    if opt.report:
        opt.report.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    else:
        print(json.dumps(output,allow_nan=False))


if __name__ == '__main__':
    main()
