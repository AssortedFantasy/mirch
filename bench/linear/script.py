"""Compare full uninstrumented generic scripts with native and KLU backends."""
import argparse
import json
import math
import random
import subprocess
import tempfile
import time
from pathlib import Path

from generate import deck, planes

ROOT = Path(__file__).resolve().parents[2]


def run(binary, family, size, mode, refined=False):
    start = time.perf_counter_ns()
    strap = family == 'planes' and mode == 'edit'
    lines = list(planes(size, True) if strap else deck(family, size))
    tran = next(i for i, line in enumerate(lines) if line.startswith('.tran '))
    if refined:
        atol = '.0000025' if family == 'planes' else '.000025'
        lines[tran] = f'.tran to=2n maxstep=10p rtol=.00025 atol={atol}'
    if mode == 'edit' and not strap:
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
            if family == 'planes':
                weak, strong = 'Rdriver.r=.115', 'Rdriver.r=.085'
            elif family == 'clamps':
                weak, strong = 'Rdriver.r=115', 'Rdriver.r=85'
            else:
                weak, strong = 'Mn0.w=.85u', 'Mn0.w=1.15u'
            batch = f'base "{path}"\nweak - {weak}\nstrong - {strong}\n'
            out = subprocess.check_output([*command, '--batch', '--reuse'], input=batch, text=True)
    else:
        out = subprocess.check_output([*command, '-'], input=data, text=True)
    cases = [json.loads(s) for s in out.splitlines()]
    if len(cases) != (3 if mode == 'sweep' else 1) or any(c['status'] != 'ok' for c in cases):
        raise RuntimeError(out)
    values = [{k: q['value'] for k, q in c['results'].items()} for c in cases]
    record = dict(ns=time.perf_counter_ns()-start, values=values, stats=[c['stats'] for c in cases])
    if family == 'planes':
        for result, driver in zip(values, (.1, .115, .085)):
            check_rail(result, size, driver, strap)
    return record


def check_rail(result, n, driver, strap):
    """Independent bounds for a passive two-layer grid, derived in README.md."""
    if strap:
        # A single path bounds the driving-point resistance from above.
        lower = 1-.08*(driver+.25)
        if not result['minimum'] >= lower-1e-7:
            raise ValueError(f"strap minimum {result['minimum']} V below {lower} V")
    else:
        # Disjoint diagonal cuts and a lower bound on the slowest pole.
        cuts = 2*sum(1/k for k in range(1,n)) * (.08*.11/.19)
        longest = driver+.19*(n-1)+.16
        settled = -math.expm1(-800e-12/(40e-12*longest))
        upper = 1-.08*(driver+cuts)*settled
        if not result['sample'] <= upper+1e-7:
            raise ValueError(f"unstrapped sample {result['sample']} V above {upper} V")


def difference(record, reference):
    return {k: max(abs(v[k]-w[k]) for v, w in zip(record['values'], reference['values']))
            for k in record['values'][0]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('family', choices=('chain', 'miller', 'mesh', 'bus', 'clamps', 'planes'))
    p.add_argument('size', type=int)
    p.add_argument('--repeats', type=int, default=5)
    p.add_argument('--native', default=ROOT/'out/mirch-core', type=Path)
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
