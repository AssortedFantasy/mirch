"""Time fresh CLI scripts at a fixed 10 fA error limit. Use --rss separately."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import time

from regions import lobe

HERE = Path(__file__).parent


def trial(exe, case, rss):
    expected = (-lobe(0), lobe(3))
    if case == 'edit':
        # In saturation the drain current is prescribed by gate overdrive.
        # At the supply end, the AC current sees the parallel RC filter.
        expected = (expected[0], expected[1]/math.hypot(1, math.tau*3e6*100*200e-12))
    if case == 'smooth':
        expected = (-.5*(.25**2+.1**2/2), 0.)

    started = time.perf_counter()
    deck = (HERE / 'cutoff.cir').read_text()
    if case == 'edit':
        deck = deck.replace('Vd d 0 1', 'Vd in 0 1\nR1 in d 100\nC1 d 0 200p')
    if case == 'smooth':
        deck = deck.replace('.051 .4', '.70 .1')
    angles = [0, .25, 2.8125, 4.5, 5.625, 8.1, 31.4] if case == 'sweep' else [5.625]
    peak = samples = 0
    errors = []
    for angle in angles:
        command = [exe, '-']
        if rss:
            command = ['/usr/bin/time', '-f', '%M'] + command
        result = subprocess.run(command, input=deck.replace('5.625', str(angle)),
                                text=True, capture_output=True)
        if result.returncode:
            return dict(case=case, exe=exe, passed=False, failure=result.stdout[-500:])
        if rss:
            peak = max(peak, int(result.stderr.splitlines()[-1]))
        data = json.loads(result.stdout)
        samples += data['stats']['hb_samples']
        errors.extend(abs(data['results'][key]['value']-value)
                      for key, value in zip(('dc', 'third'), expected))
    elapsed = time.perf_counter() - started
    return dict(case=case, exe=exe, passed=max(errors) < 1e-14, error_A=max(errors),
                seconds=elapsed, samples=samples, child_kib=peak if rss else None)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executables', nargs='+')
    parser.add_argument('--repeat', type=int, default=1)
    parser.add_argument('--rss', action='store_true')
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error('--repeat must be positive')
    failed = False
    for i in range(args.repeat):
        for case in ('cold', 'sweep', 'edit', 'smooth'):
            for exe in args.executables[::1 if i % 2 == 0 else -1]:
                row = trial(exe, case, args.rss)
                failed |= not row['passed']
                print(json.dumps(dict(row, repeat=i), allow_nan=False))
    raise SystemExit(int(failed))
