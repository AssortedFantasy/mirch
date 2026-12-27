"""Independent threshold timing and rail charge from ngspice accepted points."""

from bisect import bisect_left
from math import fsum, isfinite
import re

from deck import PINS


def sample(t, v, at):
    j = bisect_left(t, at)
    return v[j-1] + (v[j]-v[j-1]) * ((at-t[j-1]) / (t[j]-t[j-1]))


def measure(folder, log):
    # PTM's ngate=1e23 trips the same unit conversion on both cards.
    known = 'Warning: Ngate = 1e+17 is less than 1.E18cm^-3.'
    problem = re.search(r'(?im)^.*(?:warning:|error:|unrecognized|unknown parameter|aborted).*$',
                        log.replace(known, ''))
    if problem or 'Using KLU' not in log:
        raise ValueError(problem[0] if problem else 'ngspice KLU required')
    with (folder / 'wave').open() as stream:
        t, launch, inv, receive, current = zip(*(map(float, s.split()) for s in stream), strict=True)
    if (t[0] != 0 or abs(t[-1]-8e-9) > 1e-20 or any(x >= y for x, y in zip(t, t[1:]))
            or not all(isfinite(x) for v in [t, launch, inv, receive, current] for x in v)):
        raise ValueError('invalid or incomplete ngspice trace')
    result = dict(low=sample(t, receive, 7e-9), high=sample(t, receive, 1e-9))
    for name, v in zip(PINS, [launch, inv, receive], strict=True):
        hits = []
        for i, (x, y) in enumerate(zip(v, v[1:])):
            if x < 0.4 <= y or x > 0.4 >= y:
                edge = 'rise' if y > x else 'fall'
                hits.append(edge)
                result[f'{name}_{edge}'] = t[i] + (t[i+1]-t[i]) * ((0.4-x)/(y-x))
        if hits != (['fall', 'rise'] if name == 'inv' else ['rise', 'fall']):
            raise ValueError(f'{name} has unexpected crossings {hits}')
    n = bisect_left(t, 4e-9)
    ts = (*t[:n], 4e-9)
    amps = (*current[:n], sample(t, current, 4e-9))
    result['charge'] = fsum((y-x)*(a+b)*.5 for x, y, a, b in zip(ts, ts[1:], amps, amps[1:]))
    return result


def check(actual, reference):
    for key, target in reference.items():
        limit = (abs(target)*.01 if key == 'charge' else
                 .001 if key in ('low', 'high') else 1e-12)
        if abs(actual[key]-target) > limit:
            raise ValueError(f'{key} {actual[key]} vs ngspice {target}, budget {limit}')
