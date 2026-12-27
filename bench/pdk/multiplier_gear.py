"""A second integrator and independent trace measurements for the powered-up multiplier."""

from bisect import bisect_left, bisect_right
from hashlib import sha256
from itertools import pairwise
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from bench.asap7 import cards


PROFILES = {
    'ng': ('.5p', 'reltol=1e-5 vntol=1e-7 chgtol=1e-19'),
    'ng_fine': ('.25p', 'reltol=1e-6 vntol=1e-8 chgtol=1e-21'),
}


def measure(path, signals, expected, offset, samples, row):
    with path.open() as trace:
        if trace.readline().lower().split() != ['time', *signals]:
            raise ValueError('wrong ngspice columns')
        data = [tuple(map(float, line.split())) for line in trace]
    if len(data) < 2 or not all(len(r) == len(signals) + 1 and all(map(math.isfinite, r))
                                for r in data):
        raise ValueError('short or invalid ngspice trace')
    t, *outputs, current = zip(*data)
    if (t[0] != 0 or abs(t[-1] - (offset+800)*1e-12) > 1e-21
            or any(b <= a for a, b in pairwise(t))):
        raise ValueError('incomplete or unordered ngspice trace')
    row.update(points=len(data), stop_s=t[-1])

    def at(values, when):
        j = min(bisect_left(t, when), len(t)-1)
        if t[j] == when or when >= t[-1]:
            return values[j]
        frac = (when-t[j-1]) / (t[j]-t[j-1])
        return values[j-1] + frac * (values[j]-values[j-1])

    # Clip the first interval at launch before integrating or testing a band.
    launch = (offset+50)*1e-12
    start = bisect_right(t, launch)
    times = (launch, *t[start:])

    def window(values):
        return (at(values, launch), *values[start:])

    result = {}
    for i, values in enumerate(outputs):
        for label, ps in samples.items():
            result[f'{label}{i}'] = at(values, (offset+ps)*1e-12)
        v = window(values)
        result[f'min{i}'], result[f'max{i}'] = min(v), max(v)
        high = (expected >> i) & 1
        level = .63 if high else .07
        j = next((j for j in reversed(range(len(v)))
                  if (v[j] < level if high else v[j] > level)), None)
        if j == len(v)-1:
            # Preserve the bad endpoint so the arithmetic check can classify it.
            continue
        result[f'stable{i}'] = launch if j is None else (
            times[j] + (times[j+1]-times[j]) * (level-v[j]) / (v[j+1]-v[j]))
    result['charge'] = math.fsum(.5*(b-a)*(x+y) for (a, b), (x, y) in
                                 zip(pairwise(times), pairwise(window(current)), strict=True))
    if not all(map(math.isfinite, result.values())):
        raise ValueError('nonfinite ngspice measurement')
    return result


def run(args, row, design, outputs, cells, samples):
    # As in bench/asap7/check.py, read the pinned TT cards separately and use
    # ngspice's OSDI device selector on the same converted cell pin lists.
    text = ['ASAP7 multiplier', '.temp 25']
    for cell in cells:
        text.append(re.sub('^M', 'N', cell.read_text(), flags=re.M))
    text.extend(line for line in design if not line.startswith('.temp'))
    for name, fields in cards.parse(cards.source(args.cache, 'tt')).items():
        params = ' '.join(f'{k}={v}' for k, v in fields.items())
        text.append(f'.model {name} bsimcmg_107 (devtype={int(name.startswith("n"))} {params})')
    signals = [f'v({node})' for node in outputs] + ['i(vdd)']
    columns = ' '.join(signals)
    step, options = PROFILES[row['control']]
    text += [f'.option klu method=gear maxord=2 abstol=1e-12 {options}',
             '.control', 'pre_osdi ./model.osdi', 'set numdgt=17', 'set num_threads=1',
             'set wr_singlescale', 'set wr_vecnames', f'save {columns}',
             f'tran {step} {args.offset+800}p 0 {step}', f'wrdata result.dat {columns}',
             '.endc', '.end', '']
    deck = '\n'.join(text)
    row['deck_sha256'] = sha256(deck.encode()).hexdigest()
    with TemporaryDirectory() as folder:
        path = Path(folder)
        (path / 'model.osdi').symlink_to(args.asap7 / 'process.osdi')
        (path / 'case.cir').write_text(deck)
        proc = subprocess.run([args.ngspice.absolute(), '-n', '-b', 'case.cir'], cwd=path,
                              capture_output=True, text=True, timeout=args.timeout)
        row['returncode'] = proc.returncode
        log = proc.stdout + proc.stderr
        problem = re.search(r'^.*(?:warning|error:|singular|unknown parameter|aborted|timestep too small).*$',
                            log, re.I | re.M)
        if proc.returncode or problem or 'Using KLU as Direct Linear Solver' not in log:
            raise ValueError(f'ngspice failed or did not use KLU: {problem[0] if problem else log[:500]}')
        row['ngspice'] = measure(path / 'result.dat', signals, row['after'] * row['b'],
                                 args.offset, samples, row)
