"""Compare full uninstrumented generic scripts with native and KLU backends."""
import argparse
import json
import random
import subprocess
import tempfile
import time
from pathlib import Path

from generate import deck

ROOT = Path(__file__).resolve().parents[2]


def run(binary, family, size, mode, refined=False):
    start = time.perf_counter_ns()
    lines = list(deck(family, size))
    tran = next(i for i, line in enumerate(lines) if line.startswith('.tran '))
    if refined:
        lines[tran] = '.tran to=2n maxstep=10p rtol=.00025 atol=.000025'
    if mode == 'edit':
        k = size*size//2 if family in ('mesh','clamps') else size//2
        if family == 'bus':
            k *= 8
        lines[tran:tran] = [f'Rtap y{k} probe 200', 'Ctap probe 0 5f']
    data = '\n'.join(lines)+'\n'
    command = [binary, '--generic']
    if mode == 'sweep':
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'case.cir'
            path.write_text(data)
            weak, strong = (('Rdriver.r=115', 'Rdriver.r=85') if family == 'clamps'
                            else ('Mn0.w=.85u', 'Mn0.w=1.15u'))
            batch = f'base "{path}"\nweak - {weak}\nstrong - {strong}\n'
            out = subprocess.check_output([*command, '--batch', '--reuse'], input=batch, text=True)
    else:
        out = subprocess.check_output([*command, '-'], input=data, text=True)
    cases = [json.loads(s) for s in out.splitlines()]
    if len(cases) != (3 if mode == 'sweep' else 1) or any(c['status'] != 'ok' for c in cases):
        raise RuntimeError(out)
    values = [{k: q['value'] for k, q in c['results'].items()} for c in cases]
    return dict(ns=time.perf_counter_ns()-start, values=values, stats=[c['stats'] for c in cases])


def difference(record, reference):
    return {k: max(abs(v[k]-w[k]) for v, w in zip(record['values'], reference['values']))
            for k in record['values'][0]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('family', choices=('chain', 'miller', 'mesh', 'bus', 'clamps'))
    p.add_argument('size', type=int)
    p.add_argument('--repeats', type=int, default=5)
    p.add_argument('--native', default=ROOT/'out/mirch', type=Path)
    p.add_argument('--klu', default=ROOT/'out/replay/mirch-klu', type=Path)
    p.add_argument('--old', type=Path)
    opts = p.parse_args()
    rng = random.Random(479)
    engines = [('mirch',opts.native),('klu',opts.klu)]
    if opts.old:
        engines.append(('old',opts.old))
    bad = False
    for mode in ('cold', 'sweep', 'edit'):
        spec = dict(family=opts.family, size=opts.size, mode=mode)
        full = run(opts.klu, **spec, refined=True)
        print(json.dumps(dict(**spec, engine='refined-klu', rep=-1, **full)))
        for rep in range(opts.repeats):
            rng.shuffle(engines)
            records = {name: run(path, **spec) for name, path in engines}
            for name, record in records.items():
                match = difference(record, records['klu'])
                delta = difference(record, full)
                bad |= (max(v for k, v in match.items() if k != 'charge') > 1e-7 or match['charge'] > 1e-19)
                print(json.dumps(dict(**spec, engine=name, rep=rep, **record,
                                      same_grid_settings_delta=match, refined_delta=delta)),
                      flush=True)
    if bad:
        raise SystemExit('linear backend differences exceed 100 nV or 0.1 aC')


if __name__ == '__main__':
    main()
