"""Check AC slopes across edits and recovery in one Mirch process."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import subprocess


def prediction(bias=.4, initial=.2, gain=2, tilt=.2):
    omega = math.tau * 150e3
    slope = tilt + (1-tilt)/math.cosh(bias)**2
    inductive = omega * 1e-6 * slope
    integrated = -gain * 1e6 / omega
    # Current enters the voltage source at its positive pin. The square
    # law linearizes at the bias value of the integrator, even after edits.
    return dict(current=-omega*1e-9*slope, voltage=inductive,
                rate=gain*inductive, integrated=integrated,
                linearized=2*initial*integrated, identity=1.)


def requests():
    yield 'start phasors.cir', prediction()
    cases = product([0, .1, -.7, 1, 2.5, -7], [.4, -.7], [0, .2, 2], [.05, .2, .8, 1])
    for i, (b, z, k, a) in enumerate(cases, 1):
        if i % 16 == 0:
            yield f'bad{i} - bias={b} unknown=1', None
        yield (f'edit{i} - bias={b} initial={z} gain={k} tilt={a}',
               prediction(b, z, k, a))
    yield 'restore -', prediction()


def check(binary):
    cases = list(requests())
    stream = ''.join(command + '\n' for command, _ in cases)
    run = subprocess.run([binary.absolute(), '--stream', '--reuse'],
                         cwd=Path(__file__).resolve().parent, input=stream,
                         text=True, capture_output=True, timeout=30)
    rows = run.stdout.splitlines()
    # A single invalid request sets the process status even after recovery.
    if run.returncode != 1 or len(rows) != len(cases):
        raise ValueError(f'exit {run.returncode}, {len(rows)} replies. {run.stderr[:300]}')
    for (command, expected), line in zip(cases, rows):
        row = json.loads(line)
        if row['case'] != command.split()[0]:
            raise ValueError(f'{command} received another request’s reply')
        if expected is None:
            if row['status'] != 'invalid' or row['error']['code'] != 'E_OVERRIDE':
                raise ValueError(f'{command} did not reject the unknown field')
            continue
        if row['status'] != 'ok' or row['solve'] != 'ok':
            raise ValueError(f'{command} failed with {row.get("error", row["status"])}')
        for key, target in expected.items():
            item = row['results'][key]
            unit = 'A' if key == 'current' else 'V'
            if (item['unit'] != unit or item['status'] != 'ok' or
                    not math.isclose(item['value'], target, rel_tol=1e-11, abs_tol=1e-15)):
                raise ValueError(f'{command} gave {key} {item}, expected {target} {unit}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mirch', type=Path)
    try:
        check(parser.parse_args().mirch)
    except (ValueError, KeyError, subprocess.TimeoutExpired) as error:
        raise SystemExit(str(error)) from error
