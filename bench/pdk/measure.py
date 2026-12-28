"""Measure the accepted points independently, preserving signs and SI units."""
from math import fsum, isfinite

from sky130 import require


def budget(key, ref):
    if key in ('delay', 'slew'):
        return 1e-12 + .005*abs(ref)
    if key == 'energy':
        return 1e-17 + .01*abs(ref)
    if key == 'qload':
        return 1e-17 + .01*abs(ref)
    if key == 'gate':
        return 1e-6
    if key in ('ref', 'copy'):
        return 1e-11
    raise ValueError(f'no error budget for {key}')


def compare(result, ref):
    return {key: abs(result[key]-v)/budget(key, v) for key, v in ref.items()}


def crossing(times, values, level, rising, name):
    hits = []
    for i, (a, b) in enumerate(zip(values, values[1:])):
        if a < level <= b or a > level >= b:
            hits.append((times[i]+(times[i+1]-times[i])*(level-a)/(b-a), b > a))
    require(len(hits) == 1 and hits[0][1] == rising,
            f'expected one {"rising" if rising else "falling"} {name} crossing at {level}, got {hits[:4]}')
    return hits[0][0]


def integrate(times, current):
    return fsum((b-a)*(i+j)*.5 for a, b, i, j in zip(times, times[1:], current, current[1:]))


def measure(c, w, readings=None, *, projected=False):
    if c.mirror:
        gate, ref, copy = (w[k][0] for k in c.signals)
        require(0 < gate < c.vdd and abs(ref-1e-5) <= 1e-11 and copy < 0, f'bad bias {w}')
        if c.offset_mv == 0:
            require(abs(ref+copy) <= 1e-11, f'current mismatch {w}')
        return dict(gate=gate, ref=ref, copy=-copy), {}
    t, y = w['time'], w['y']
    require(len(t) > 2 and t[0] == 0 and abs(t[-1]-10e-9) < 1e-21, f'bad interval {t[0]}..{t[-1]}')
    require(all(b > a for a, b in zip(t, t[1:])), 'nonmonotone trace')
    for key, v in w.items():
        require(len(v) == len(t) and all(map(isfinite, v)), f'invalid trace {key}')
    mid = crossing(t, w['input'], .5*c.vdd, c.rising, 'input')
    require(abs(mid-(1e-9+c.ramp_ps*.5e-12)) < 1e-18, f'wrong input midpoint {mid}')
    rails, parsed = {}, {}
    for i, node in enumerate(c.nodes):
        up = bool(i % 2) == c.rising
        v = w[node]
        rise = crossing(t, v, .5*c.vdd, up, node)
        start, end = (0, c.vdd) if up else (c.vdd, 0)
        require(abs(v[0]-start) <= .001 and abs(v[-1]-end) <= .001,
                f'{node} wrong rail {v[0]} to {v[-1]}')
        rails[node] = dict(midpoint=rise, initial=v[0], final=v[-1])
        parsed['final_'+node] = (v[-1], 'V')
    for pct in (20, 50, 80):
        edge = crossing(t, y, c.vdd*pct/100, c.output_rise, 'y')
        parsed[f't{pct}'] = (edge, 's')
    charge, load = integrate(t, w['supply']), integrate(t, w['load'])
    parsed.update(charge=(charge, 'C'), qload=(load, 'C'))
    target = c.load_ff*1e-15*(y[-1]-y[0])
    extra = {}
    if readings is not None:
        for key, (v, unit) in parsed.items():
            value = readings[key]
            require(value['unit'] == unit and value['status'] == 'ok', f'bad {key} {value}')
            err = abs(value['value']-v)
            tol = {'V': 1e-10, 's': 1e-18, 'C': 1e-20}[unit]
            if projected and unit == 'C':
                # Projected methods differentiate terminal charge. The
                # trace instead samples current at interpolation points.
                # Compare these independent integrals within a tenth of
                # the physical budget and check isolated storage exactly.
                if key == 'qload':
                    require(abs(value['value']-target) <= tol,
                            f'meter load {value["value"]} C differs from C ΔV {target} C')
                    tol = .1*budget('qload', target)
                else:
                    tol = .1*budget('energy', -c.vdd*v)/c.vdd
            require(err <= tol, f'{key} disagrees with trace by {err} {unit}')
        if projected:
            extra['meter'] = dict(energy=-c.vdd*readings['charge']['value'],
                                  qload=readings['qload']['value'])
            extra['meter_trace_C'] = {k: readings[k]['value']-parsed[k][0] for k in ('charge', 'qload')}
    require(abs(load-target) <= budget('qload', target),
            f'integrated load {load} C differs from C ΔV {target} C')
    result = dict(delay=parsed['t50'][0]-mid, slew=abs(parsed['t80'][0]-parsed['t20'][0]),
                  energy=-c.vdd*charge, qload=load)
    return result, dict(points=len(t), nodes=rails, load_residual=load-target, **extra)
