"""Check capture anchors without KLU, or exercise both optional binaries."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from build import BUILD, ROOT, instrument
from generate import deck


def check(directory):
    env = os.environ.copy()
    env.pop('ENGINE', None)

    def replay(source, failures, *output):
        raw = subprocess.check_output([BUILD/'replay', source, '0', *output], env=env)
        rows = [json.loads(line) for line in raw.splitlines()]
        if {r['engine'] for r in rows} != {'mirch', 'fresh', 'pivot', 'klu', 'unscaled'}:
            raise SystemExit(f'{source}: missing replay engine')
        for r in rows:
            if r['wrong_status'] or r['failures'] != failures or r['factor_ns'] < 0:
                raise SystemExit(f'{source}: wrong failure count or timing: {r}')
        return rows[0]

    replay('pivot', 1)
    # A 1 S wire completely hides a 1e-20 S return after assembly. The
    # first factorization should fail. A change of coordinates recovers it.
    weak = directory/'weak.cir'
    lines = ['Iload 0 bus pwl(0 0 1n 1e-20)', 'Rwire bus p 1', 'Rreturn p 0 1e20']
    lines += [f'Rpad{i} pad{i} 0 1k' for i in range(15)]  # force sparse
    lines += ['.tran to=1n maxstep=100p', '.measure finish v(p) at=1n']
    weak.write_text('\n'.join(lines)+'\n')
    for cli in (ROOT/'out/mirch-core', BUILD/'mirch-klu'):
        record = json.loads(subprocess.check_output([cli, '--generic', weak]))
        if not math.isclose(record['results']['finish']['value'], 1., rel_tol=1e-12):
            raise SystemExit(f'{cli}: weak return did not reach 1 V')
    first = replay(weak, 1)
    if first['frames'] != 2 * first['attempts'] + 1:
        raise SystemExit('expected two stages plus the first singular factorization')

    mesh = directory/'mesh.cir'
    mesh.write_text('\n'.join(deck('mesh', 8))+'\n')
    trace = directory/'mesh.bin'
    captured = replay(mesh, 0, trace)
    loaded = replay(trace, 0)
    for key in ('trace', 'frames', 'attempts', 'rejected', 'n', 'nnz'):
        if loaded[key] != captured[key]:
            raise SystemExit(f'{key} changed on replay')
    if loaded['trace'] != 'MIRCLU02' or loaded['frames'] <= 2*loaded['attempts']:
        raise SystemExit('expected both stages and Newton iterations in an assembled trace')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--anchors', action='store_true', help='only check source instrumentation')
    with tempfile.TemporaryDirectory() as tmp:
        if parser.parse_args().anchors:
            instrument(Path(tmp))
        else:
            check(Path(tmp))
