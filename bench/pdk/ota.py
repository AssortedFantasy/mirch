"""Screen and challenge a two-stage SKY130 OTA. See SKYFAMILY.md."""
import argparse
import json
import math
import os
import re
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / 'python')]
import mirch
from bench.pdk import skyfamily

CORNERS = {'tt': (27, 1.8), 'ss': (85, 1.62), 'ff': (0, 1.98)}
DEVICES = ('nfet_01v8', 'pfet_01v8')
BASE = dict(w_in=8e-6, w_load=8e-6, w_tail=8e-6, w_tail2=16e-6, w_2nd=32e-6,
            i_bias=20e-6, c_c=.8e-12, r_z=2000)
# Preserve the exact edit values at which the strict 2 ns pulse failed.
TRIM = dict(w_in=3.6547875e-6, w_load=1.9756737e-6, w_tail=2.6342315999999996e-6,
            w_2nd=1.3599999999999999e-5, i_bias=1.5199999999999998e-5,
            c_c=.43559516e-12, r_z=11000)
TRIM['w_tail2'] = 2 * TRIM['w_tail']
SIZES = {'base': BASE, 'lean': dict(TRIM, i_bias=13e-6), 'trim': TRIM,
         'wide': dict(TRIM, w_tail=3.2e-6, w_tail2=6.4e-6)}
# Number, D G S B, polarity, width parameter. M1 senses negative feedback.
MOS = [
    (1, 'left fb tail 0', 'n', 'w_in'),
    (2, 'right plus tail 0', 'n', 'w_in'),
    (3, 'left left vdd vdd', 'p', 'w_load'),
    (4, 'right left vdd vdd', 'p', 'w_load'),
    (8, 'ref ref 0 0', 'n', 'w_tail'),
    (5, 'tail ref 0 0', 'n', 'w_tail'),
    (7, 'out ref 0 0', 'n', 'w_tail2'),
    (6, 'out right vdd vdd', 'p', 'w_2nd'),
]
FREQUENCIES = [1e3 * 10**(i / 40) for i in range(241)]
OFFSETS = (-.008, 0., .008)
EDGES = {'rise': (.7, 1.1), 'fall': (1.1, .7)}


def deck(corner, analysis, *, reference=False, size=BASE, offset=0., step_ps=25,
         sweep='ac dec 40 1k 1G'):
    """Return a native deck or an independent raw-wrapper ngspice experiment."""
    temp, rail = CORNERS[corner]
    lines = [f'* {corner} Miller OTA, 2 pF load', f'.temp {temp}']
    if reference:
        lines.append('.option scale=1u klu reltol=1e-8 abstol=1e-15 vntol=1e-10 trtol=1')
        for suffix in (corner, 'mismatch'):
            for name in DEVICES:
                lines.append(f'.include "pr/cells/{name}/sky130_fd_pr__{name}__{suffix}.corner.spice"')
        lines.append('.include "pr/models/parameters/lod.spice"')
    else:
        lines.append(f'.include "{corner}/process.inc"')
    for key, value in dict(size, vos=offset).items():
        if reference and key.startswith('w_'):
            value *= 1e6  # X wrapper uses micrometres
        lines.append(f'.param {key}={value}')

    lines.extend([f'VDD vdd 0 {rail}', 'Ibias vdd ref {i_bias}'])
    if analysis in EDGES:
        start, stop = EDGES[analysis]
        # On the reference transient collapse the ideal source chain to
        # one drive. Retain the challenging algebraic currents in Mirch.
        shift = offset if reference else 0.
        lines.append(f'Vin in 0 pulse({start+shift} {stop+shift} 5n 2n 2n 200n 500n)')
        probes = [
            '.tran to=140n maxstep=.5n rtol=1e-5 atol=1e-7',
            f'.measure tset v(out) settled lower={stop-.004} upper={stop+.004} from=5n to=140n',
            f'.measure t20 v(out) {analysis}=1 level={.8*start+.2*stop} from=5n',
            f'.measure t80 v(out) {analysis}=1 level={.2*start+.8*stop} from=5n',
            '.measure vfin v(out) at=140n',
            '.measure extreme v(out) ' + ('max' if analysis == 'rise' else 'min')]
        raw = [f'tran {step_ps}p 140n 0 {step_ps}p', 'wrdata wave v(in) v(out)']
    elif analysis == 'dc':
        lines.append('Vin in 0 .9')
        probes = ['.op', '.measure vout v(out)', '.measure voff v(out,in)', '.measure idd i(VDD)']
        sat = '@m.x5.msky130_fd_pr__nfet_01v8[vdsat]'
        raw = [f'save all {sat}', 'dc Vos -8m 8m 8m', f'wrdata wave v(out) i(vdd) v(tail) {sat}']
    elif analysis in ('open', 'closed'):
        lines.append('Vin in 0 .9 ac 1')
        probes = ['.ac freq=25Meg', '.measure mag v(out) mag', '.measure ph v(out) phase']
        raw = [sweep, 'wrdata wave v(out)']
    else:
        raise ValueError(f'unknown analysis {analysis}')

    collapsed = reference and analysis in EDGES
    if analysis == 'open':
        lines.extend(['Lfb out fb 1G', 'Cfb fb acground 1G', 'Vref acground 0 .9'])
    elif not collapsed:
        lines.append('Vfb out fb 0')
    if not collapsed:
        lines.append('Vos plus in {vos}')
    length = '.5' if reference else '500n ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1'
    prefix = 'X' if reference else 'M'
    for index, pins, polarity, width in MOS:
        if collapsed:
            pins = pins.replace(' fb ', ' out ').replace(' plus ', ' in ')
        family = 'sky130_fd_pr__' + polarity + 'fet_01v8'
        lines.append(f'{prefix}{index} {pins} {family} w={{{width}}} l={length}')
    lines.extend(['Rz right zero {r_z}', 'Cc zero out {c_c}', 'CL out 0 2p'])
    if reference:
        probes = ['.control', 'set num_threads=1', 'set numdgt=17', 'set wr_singlescale', *raw, '.endc']
    return '\n'.join([*lines, *probes, '.end', ''])


def emit(work, cache):
    for corner in CORNERS:
        (work / corner).mkdir()
        (work / corner / 'process.inc').write_text(skyfamily.library(cache, corner, DEVICES))
        for analysis in ('dc', 'open', 'closed', *EDGES):
            (work / f'{corner}-{analysis}.cir').write_text(deck(corner, analysis))


def summarize_ac(analysis, samples):
    """Spot ambiguous crossings. Keep bandwidth and absolute closed-loop peak distinct."""
    gains, phases = zip(*samples, strict=True)
    if (len(gains) != len(FREQUENCIES) or min(gains) <= 0
            or not all(map(math.isfinite, gains + phases))):
        raise ValueError('incomplete or invalid AC sweep')
    if analysis == 'closed':
        return dict(peak_db=20 * math.log10(max(gains)))
    brackets = [i for i, (a, b) in enumerate(zip(gains, gains[1:])) if (a >= 1) != (b >= 1)]
    if len(brackets) != 1 or gains[0] < 1:
        raise ValueError(f'expected one downward unity crossing, got brackets {brackets}')
    i, = brackets
    fraction = math.log(gains[i]) / math.log(gains[i] / gains[i+1])
    frequency = FREQUENCIES[i] * (FREQUENCIES[i+1] / FREQUENCIES[i]) ** fraction
    phase = phases[i] + fraction * math.remainder(phases[i+1] - phases[i], 360)
    if not -180 < phase < 0:
        raise ValueError(f'unexpected phase at unity {phase}')
    return dict(gain_1khz_db=20 * math.log10(gains[0]), unity_hz=frequency, phase_deg=phase)


def transient(result):
    status = result.status('tset')
    if status not in ('ok', 'not_settled'):
        raise ValueError(status)
    return dict(settling_s=result.value('tset', 's') - 5e-9 if status == 'ok' else None,
                slew_s=result.value('t80', 's') - result.value('t20', 's'),
                final_v=result.value('vfin', 'V'), extreme_v=result.value('extreme', 'V'))


def experiments():
    for analysis in ('dc', 'open', 'closed', *EDGES):
        yield analysis, analysis, 0.
    # Stress the very same absolute band with a nonzero input offset.
    yield 'offset_rise', 'rise', .008


def cli(binary, mode, path, size, *extra):
    cmd = [binary, mode, path, '--json', *extra]
    cmd.extend(f'{k}={v}' for k, v in size.items())
    run = subprocess.run(cmd, text=True, capture_output=True, timeout=30)
    if run.returncode:
        raise ValueError(run.stderr or run.stdout or f'{mode} exited {run.returncode}')
    op = json.loads(run.stdout)
    if op['solve'] != 'ok':
        raise ValueError(str(op.get('error')))
    return op


def native(work, binary, report):
    def collect(result):
        if isinstance(result, mirch.CaseError):
            raise result
        report['solved'] += 1
        return result

    rows = {name: {corner: {} for corner in CORNERS} for name in SIZES}
    for corner, (_, rail) in CORNERS.items():
        for label, analysis, offset in experiments():
            path = work / f'{corner}-{analysis}.cir'
            if analysis == 'dc':
                for name, size in SIZES.items():
                    for vos in OFFSETS:
                        key = f'dc_{vos*1e3:+g}mV'
                        report['requested'] += 1
                        try:
                            op = cli(binary, 'bias', path, size, f'vos={vos}')
                            dev = op['devices']
                            nodes = op['nodes']
                            rows[name][corner][key] = dict(
                                offset_v=nodes['out'] - nodes['in'],
                                power_w=-rail * dev['VDD']['terminals']['p']['i'],
                                margin_v=dev['M5']['saturation_margin'])
                            report['solved'] += 1
                        except (ValueError, KeyError) as exc:
                            report['errors'].append(f'{name}/{corner}/{key} {exc}')
                continue
            with mirch.study(path, mirch=binary) as base:
                for name, size in SIZES.items():
                    dest = rows[name][corner]
                    d = base.edit('vos', offset)
                    for key, value in size.items():
                        d = d.edit(key, value)
                    try:
                        if analysis in EDGES:
                            report['requested'] += 1
                            dest[label] = transient(collect(d.ask()))
                        else:
                            report['requested'] += len(FREQUENCIES)
                            results = mirch.ask_many(d.edit('ac.freq', f) for f in FREQUENCIES)
                            samples = []
                            for f, a in zip(FREQUENCIES, results, strict=True):
                                if isinstance(a, mirch.CaseError):
                                    report['errors'].append(f'{name}/{corner}/{label}/{f} Hz {a}')
                                else:
                                    samples.append(collect(a))
                            if len(samples) != len(FREQUENCIES):
                                continue
                            dest[label] = summarize_ac(analysis, [
                                (a.value('mag', 'V'), a.value('ph', 'deg')) for a in samples])
                    except (ValueError, KeyError, mirch.CaseError) as exc:
                        report['errors'].append(f'{name}/{corner}/{label} {exc}')
    return rows


def raw_edge(analysis, wave, step_ps, offset):
    """Interpolate the last band entry on a complete, independently sampled raw trace."""
    t, vin, v = zip(*wave, strict=True)
    start, stop = EDGES[analysis]
    if (t[0] != 0 or abs(t[-1] - 140e-9) > 1e-20 or abs(vin[0] - start - offset) > 1e-9
            or abs(vin[-1] - stop - offset) > 1e-9
            or any(not 0 < b-a <= 1.001*step_ps*1e-12 for a, b in zip(t, t[1:]))):
        raise ValueError('wrong ngspice pulse or incomplete time grid')

    def at(i, level):
        return t[i] + (level - v[i]) * (t[i+1] - t[i]) / (v[i+1] - v[i])

    def first(level):
        for i, (a, b) in enumerate(zip(v, v[1:])):
            hit = a < level <= b if analysis == 'rise' else b <= level < a
            if hit:
                return at(i, level)
        raise ValueError(f'missing {level} V crossing')

    last = max(i for i, value in enumerate(v) if abs(value-stop) > .004)
    settled = None
    if last+1 < len(v):
        settled = at(last, stop + math.copysign(.004, v[last]-stop)) - 5e-9
    t0, t1 = first(.78), first(1.02)
    return dict(settling_s=settled, slew_s=abs(t1-t0), final_v=v[-1],
                extreme_v=max(v) if analysis == 'rise' else min(v))


def raw_wave(work, ngspice, circuit):
    path = work / 'raw.cir'
    path.write_text(circuit)
    wave = work / 'wave'
    wave.unlink(missing_ok=True)
    run = subprocess.run([ngspice, '-n', '-b', path], cwd=work,
                         env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'),
                         capture_output=True, text=True, timeout=30)
    log = run.stderr + run.stdout
    problem = re.search(r'^.*(?:warning:|error:|unrecognized|unknown parameter|aborted).*$', log, re.I | re.M)
    if problem or run.returncode or not wave.exists():
        raise ValueError(problem[0] if problem else log[:600])
    rows = [tuple(map(float, line.split())) for line in wave.read_text().splitlines()]
    if not rows or not all(math.isfinite(x) for row in rows for x in row):
        raise ValueError('empty or invalid ngspice output')
    return rows


def reference(work, ngspice, corner, size, analysis, offset, step_ps=25):
    circuit = deck(corner, analysis, reference=True, size=size, offset=offset, step_ps=step_ps)
    rows = raw_wave(work, ngspice, circuit)
    if analysis in EDGES:
        return raw_edge(analysis, rows, step_ps, offset)
    if analysis == 'dc':
        result = {}
        for target, (vos, out, current, tail, vdsat) in zip(OFFSETS, rows, strict=True):
            if abs(vos - target) > 1e-12:
                raise ValueError(f'incorrect ngspice offset {vos}')
            result[f'dc_{target*1e3:+g}mV'] = dict(
                offset_v=out-.9,
                power_w=-CORNERS[corner][1]*current, margin_v=tail-vdsat)
        return result
    samples = []
    for target, (hz, real, imag) in zip(FREQUENCIES, rows, strict=True):
        if not math.isclose(hz, target, rel_tol=1e-12):
            raise ValueError(f'incorrect ngspice frequency {hz}')
        samples.append((math.hypot(real, imag), math.degrees(math.atan2(imag, real))))
    return summarize_ac(analysis, samples)


BUDGET = dict(offset_v=1e-8, power_w=1e-10, margin_v=1e-8, gain_1khz_db=1e-5,
              unity_hz=10, phase_deg=1e-4, peak_db=1e-5, slew_s=20e-12,
              settling_s=50e-12, extreme_v=50e-6, final_v=20e-6)


def compare(actual, expected, errors, where, maxima, factor=1):
    for key, ref in expected.items():
        value = actual[key]
        if value is None and ref is None:
            continue
        if value is not None and ref is not None:
            delta = abs(value-ref)
            maxima[key] = max(maxima.get(key, 0), delta)
            if delta <= factor * BUDGET[key]:
                continue
        errors.append(f'{where}/{key} {value} vs ngspice {ref}')


def verify(work, args, report):
    errors = report['errors']
    maxima = report['max_abs_error'] = {}
    refinement = report['max_reference_change'] = {}
    (work / 'pr').symlink_to(args.cache.resolve() / 'pr')
    expected = {name: {corner: {} for corner in CORNERS} for name in SIZES}
    for name, size in SIZES.items():
        for corner in CORNERS:
            actual = report['results'][name][corner]
            for label, analysis, offset in experiments():
                where = f'{name}/{corner}/{label}'
                raw = reference(work, args.ngspice, corner, size, analysis, offset)
                if analysis == 'dc':
                    expected[name][corner].update(raw)
                    for k, values in raw.items():
                        compare(actual[k], values, errors, f'{name}/{corner}/{k}', maxima)
                else:
                    expected[name][corner][label] = raw
                    compare(actual[label], raw, errors, where, maxima)
                    if analysis in EDGES:
                        coarse = reference(work, args.ngspice, corner, size, analysis, offset, 50)
                        compare(coarse, raw, errors, f'50ps/{where}', refinement, .1)
    winners = decisions(expected)['winners']
    if winners != report['winners']:
        errors.append(f"winners {report['winners']} vs ngspice {winners}")
    if args.adjoint:
        verify_gradients(work, args.ngspice, report)


def gradients(work, binary, corner, report):
    """Differentiate the moving unity-gain point of the trimmed design."""
    f = report['results']['trim'][corner]['open']['unity_hz']
    for _ in range(5):
        report['requested'] += 1
        result = cli(binary, 'sensitivity', work / f'{corner}-open.cir',
                     TRIM, '--compact-geometry', f'ac.freq={f}')
        report['solved'] += 1
        mag = result['results']['mag']
        phase = result['results']['ph']
        if not f * mag['frequency_derivative'] < -.01:
            raise ValueError(f'{corner} unity crossing is not transverse')
        if abs(mag['value'] - 1) < 1e-10:
            break
        f -= (mag['value'] - 1) / mag['frequency_derivative']
    else:
        raise ValueError(f'{corner} failed to refine unity gain')

    # The circuit has two equal input widths. The adjoint reports partials
    # with the other field held fixed, so a paired edit needs both terms.
    response = dict(unity_hz=f, pm_deg=180+phase['value'])
    for name, fields in [('w_in', ('M1.w', 'M2.w')), ('c_c', ('Cc.c',))]:
        gain_x = TRIM[name] * sum(mag['derivatives'][k] for k in fields)
        fixed = TRIM[name] * sum(phase['derivatives'][k] for k in fields)
        df = -gain_x / mag['frequency_derivative']
        response[name] = dict(dln_unity=df/f, fixed_deg=fixed,
                              moving_deg=fixed + phase['frequency_derivative'] * df)
    # A finite paired edit deliberately pits the two predictions against
    # each other. A 1% wider pair comes with 0.05% extra compensation.
    response['paired_edit'] = {
        metric: .01*response['w_in'][metric] + .0005*response['c_c'][metric]
        for metric in ('fixed_deg', 'moving_deg')}
    return response


def raw_crossing(work, ngspice, corner, size, center):
    # Recompute a local Bode plot without any derivative or bias from Mirch.
    circuit = deck(corner, 'open', reference=True, size=size,
                   sweep=f'ac lin 401 {center*.995} {center*1.005}')
    wave = raw_wave(work, ngspice, circuit)
    points = [(f, math.hypot(r, i), math.degrees(math.atan2(i, r))) for f, r, i in wave]
    if (len(points) != 401 or not points[0][1] > 1 > points[-1][1]
            or not all(a[0] < b[0] and a[1] > b[1] for a, b in zip(points, points[1:]))):
        raise ValueError(f'{corner} missing or ambiguous ngspice unity crossing')
    i = next(i for i, (_, mag, _) in enumerate(points) if mag < 1)
    f, mag, phase = points[i-1]
    g, low, lag = points[i]
    fraction = (mag-1) / (mag-low)
    return f + fraction*(g-f), 180 + phase + fraction*(lag-phase)


def verify_gradients(work, ngspice, report):
    """Centered log edits refind the crossing independently at two step sizes."""
    for corner, response in report['adjoint'].items():
        center = response['unity_hz']
        f, pm = raw_crossing(work, ngspice, corner, TRIM, center)
        if abs(f - center) > 1 or abs(pm - response['pm_deg']) > 1e-5:
            report['errors'].append(f'{corner} ngspice crossing {f} Hz, PM {pm} deg')
        size = dict(TRIM, w_in=TRIM['w_in']*1.01, c_c=TRIM['c_c']*1.0005)
        _, edited = raw_crossing(work, ngspice, corner, size, center)
        paired = response['paired_edit']
        paired['actual_deg'] = edited - pm
        if (not paired['actual_deg'] < 0 < paired['fixed_deg']
                or abs(paired['actual_deg'] - paired['moving_deg']) > .001):
            report['errors'].append(f'{corner} paired phase margin prediction {paired}')
        for name in ('w_in', 'c_c'):
            predicted = response[name]
            for h in (.001, .0005):
                pairs = [raw_crossing(work, ngspice, corner,
                         dict(TRIM, **{name: TRIM[name] * math.exp(step)}), center)
                         for step in (-h, h)]
                (low, p0), (high, p1) = pairs
                df, dp = math.log(high/low)/(2*h), (p1-p0)/(2*h)
                if abs(df-predicted['dln_unity']) > 1e-5 or abs(dp-predicted['moving_deg']) > .001:
                    report['errors'].append(f'{corner}/{name} {predicted} vs ngspice {df}, {dp} at h={h}')
                predicted[f'raw_{h}'] = dict(dln_unity=df, moving_deg=dp)


def decisions(rows):
    """Rank complete designs only. Add one constraint at a time to expose reversals."""
    scores = {}
    for name, corners in rows.items():
        size = SIZES[name]
        width = sum(size[param] for *_, param in MOS)
        power = corners['tt']['dc_+0mV']['power_w']
        score = power*1e6 + 2.5*(width*500e-9*1e12) + 15*size['c_c']*1e12
        violations = []
        for corner, x in corners.items():
            dc = [x[f'dc_{v*1e3:+g}mV'] for v in OFFSETS]
            if max(abs(point['offset_v']) for point in dc) > .012:
                violations.append(f'{corner} offset')
            if x['open']['unity_hz'] < 25e6 or x['closed']['peak_db'] > .5:
                violations.append(f'{corner} AC')
            if dc[1]['margin_v'] < .005:
                violations.append(f'{corner} M5')
            for edge in EDGES:
                t = x[edge]['settling_s']
                if t is None or t > 90e-9:
                    violations.append(f'{corner} {edge}')
        check_margin = all(x[f'dc_{v*1e3:+g}mV']['margin_v'] >= .005
                           for x in corners.values() for v in OFFSETS)
        check_step = all(x['offset_rise']['settling_s'] is not None
                         and x['offset_rise']['settling_s'] <= 90e-9 for x in corners.values())
        scores[name] = dict(cost=score, violations=violations, screened=not violations,
                            margin=not violations and check_margin,
                            absolute=not violations and check_margin and check_step)
    winners = {key: min((k for k, v in scores.items() if v[key]),
                        key=lambda k: scores[k]['cost'], default=None)
               for key in ('screened', 'margin', 'absolute')}
    return dict(candidates=scores, winners=winners)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', type=Path, default=ROOT / 'out/mirch')
    parser.add_argument('--cache', type=Path, required=True, help='pinned SKY130 source cache')
    parser.add_argument('--emit', type=Path, help='only generate editable circuits in a new directory')
    parser.add_argument('--ngspice', type=Path, help='verify the results using ngspice 47')
    parser.add_argument('--adjoint', action='store_true', help='check moving unity-gain gradients')
    args = parser.parse_args()
    if args.emit:
        args.emit.mkdir()
        emit(args.emit, args.cache)
        return 0

    report = dict(requested=0, solved=0, errors=[], verified=False)
    start = perf_counter()
    try:
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            emit(work, args.cache)
            report['results'] = native(work, args.mirch, report)
            if not report['errors']:
                report.update(decisions(report['results']))
                if args.adjoint:
                    report['adjoint'] = {c: gradients(work, args.mirch, c, report) for c in CORNERS}
            report['seconds'] = perf_counter() - start
            if args.ngspice and not report['errors']:
                args.ngspice = args.ngspice.absolute()
                version = subprocess.check_output([args.ngspice, '-v'], cwd=work, text=True, timeout=10)
                if not re.search(r'\bngspice-47\b', version):
                    raise ValueError('expected ngspice 47')
                verify(work, args, report)
                report['verified'] = not report['errors']
                report['verification_seconds'] = perf_counter() - start - report['seconds']
    except (OSError, RuntimeError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        report['errors'].append(str(exc))
    report.setdefault('seconds', perf_counter() - start)
    print(json.dumps(report, allow_nan=False))
    return int(bool(report['errors']))


if __name__ == '__main__':
    sys.exit(main())
