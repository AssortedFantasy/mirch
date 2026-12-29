"""Check a multi-rail SKY130 HD cell with its original transistor wrappers."""
import argparse
from bisect import bisect_left
from itertools import pairwise
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import run
from bench.pdk import sky130, skyhd

CELL = 'lpflow_lsbuf_lh_isowell_tap_1'
DECK = Path(__file__).resolve().parents[2]/'examples/mi/sky130/shift.mi'


def reference(path, args, section, low, mode, step):
    title = 'HD level shifter'
    raw = ['.option scale=1u klu reltol=1e-7 abstol=1e-15 vntol=1e-10 trtol=1 method=gear',
           '.temp 25']
    for suffix in (section+'.corner', 'mismatch.corner'):
        for device in sky130.MODELS:
            raw.append(f'.include "{args.cache/sky130.process_file(device, suffix)}"')
    source = args.cache/'hd/cells'/CELL[:-2]/f'{skyhd.PREFIX}{CELL}.spice'
    text = source.read_text()
    if mode == 'changed':
        # Counterfactual. Force the one low-domain PMOS body onto the high supply.
        match = ' LOWLVPWR sky130_fd_pr__pfet_01v8_hvt '
        assert text.count(match) == 1
        text = text.replace(match, ' VPB sky130_fd_pr__pfet_01v8_hvt ')
    if mode == 'hint':
        # Only an initial guess in ngspice's DC Newton iteration. Seed the
        # feedback pair near Mirch's default equilibrium in the SS 0.8 V probe.
        raw.append('.nodeset v(xdut.a_714_58#)=.558 v(xdut.a_620_911#)=1.4868 v(y)=1.8')
    il, ih = (0, 0) if mode == 'ramp' else (low, 1.8)
    raw.extend([text, f'Vl vl 0 pwl(0 {il} 500p {il} 600p {low})',
                f'Vh vh 0 pwl(0 {ih} 100p 1.8)',
                f'Vdrive a 0 pulse(0 {low} 1n 100p 100p 2n 10n)',
                f'Xdut a vl 0 vh vh y {skyhd.PREFIX}{CELL}', 'Cload y 0 10f',
                '.control', 'set numdgt=17', 'set wr_singlescale',
                f'tran {step}p 6n 0 {step}p', 'wrdata wave v(y) i(vh) i(vl) v(xdut.a_714_58#)', '.endc', '.end'])
    (path/'raw.cir').write_text('\n'.join([title, *raw, '']))
    (path/'wave').unlink(missing_ok=True)
    run(path, [args.ngspice, '-n', '-b', 'raw.cir'])
    with (path/'wave').open() as wave:
        rows = [tuple(map(float, line.split())) for line in wave]
    assert rows[0][0] == 0 and abs(rows[-1][0]-6e-9) < 1e-21
    assert all(math.isfinite(x) for row in rows for x in row)
    events, high_q, low_q = [], [], []
    for (start, a, h0, l0, _), (stop, b, h1, l1, _) in pairwise(rows):
        dt = stop - start
        assert dt > 0
        if (a < .9) != (b < .9):
            crossing = start + dt*(.9-a)/(b-a)
            if crossing >= 950e-12:
                events.append(('tr' if b > a else 'tf', crossing))
        high_q.append((h0+h1)*.5*dt)
        low_q.append((l0+l1)*.5*dt)
    assert [key for key, _ in events] in ([], ['tr'], ['tr', 'tf']), events
    i = bisect_left(rows, (950e-12,))
    (s, a, _, _, f0), (e, b, _, _, f1) = rows[i-1:i+1]
    fraction = (950e-12 - s)/(e-s)
    before = a + fraction*(b-a)
    return dict(events, initial=rows[0][1], final=rows[-1][1], before=before,
                feedback=f0 + fraction*(f1-f0),
                peak=max(before, max(r[1] for r in rows[i:])), qh=math.fsum(high_q), ql=math.fsum(low_q))


def mirch(project, args, section, low, mode, refine=None):
    deck = project/'shift.mi'
    source = DECK.read_text()
    if mode == 'changed':
        source = source.replace('cells-hd/schematic.mi', 'cells-hd/changed.mi')
    if mode == 'prepared':
        # A different experiment. Temporary prebias releases its solved current
        # over the first 5 ps, long before the input changes.
        source = source.replace('start=dc', 'start=prebias(clamp(dut.a_714_58_hash, 1.8V), current_ramp=5ps)')
    deck.write_text(source)
    command = [args.mirch, deck, f'hd.process.section={section}', f'low={low}V']
    if mode == 'ramp':
        command.extend(['initial_low=0V', 'initial_high=0V'])
    if refine:
        command.extend(['t.maxstep=5ps', 't.atol=100nV', f't.rtol={refine}'])
    return measure(command)


def native(project, args, section, low, mode):
    # Include the entire pinned HD release, including unused tap and fill
    # cells. Keep the transistor calls and all four terminals as published.
    cache = args.cache/'hd'
    _, files = skyhd.sources(args.cache)
    includes = '\n'.join(f'.include "{cache/name}"' for name in sorted(files))
    (project/'hd.inc').write_text(DECK.with_name('hd.inc').read_text())
    deck = project/'shift.cir'
    source = DECK.with_suffix('.cir').read_text().replace('process.lib tt', f'process.lib {section}')
    source = '\n'.join(includes if line.startswith('.include ../skyhd-cache/') else line
                       for line in source.splitlines())
    deck.write_text(source+'\n')
    command = [args.mirch, deck, f'low={low}']
    if mode == 'ramp':
        command.extend(['initial_low=0', 'initial_high=0'])
    return measure(command)


def measure(command):
    proc = subprocess.run(command, text=True, capture_output=True, timeout=60)
    row = json.loads(proc.stdout)
    assert row['solve'] == 'ok', (command, proc.stderr[:300])
    result = {}
    for key, unit in UNITS.items():
        item = row['results'][key]
        assert item['unit'] == unit
        if item['status'] == 'ok':
            result[key] = item['value']
        else:
            assert key in ('tr', 'tf') and item['status'] == 'no_crossing_in_window'
    complete = len(result) == len(UNITS)
    assert row['status'] == ('ok' if complete else 'incomplete') and proc.returncode == int(not complete)
    return result


UNITS = dict(tr='s', tf='s', ql='C', qh='C', peak='V', initial='V', before='V', final='V', feedback='V')
BUDGET = dict(s=1e-12, C=1e-16, V=1e-3)
# Expected output edges after 950 ps within this 6 ns experiment.
TRIALS = [('tt', 1.2, 'original', 2), ('tt', 1., 'original', 2), ('tt', 1., 'changed', 1),
          ('ff', 1., 'original', 2), ('ss', 1., 'original', 0),
          ('ss', .8, 'ramp', 0), ('ss', .8, 'dc_probe', 0),
          ('ss', .8, 'hint', 0), ('ss', .8, 'prepared', 0)]


def compare(actual, reference, fraction=1):
    assert actual.keys() == reference.keys(), (actual, reference)
    for key, value in actual.items():
        assert abs(value-reference[key]) <= fraction*BUDGET[UNITS[key]], (key, value, reference[key])


def test(args, work):
    project = work/'design'
    for cmd in (['init', 'sky130', project, '--all-corners'], ['cells', project, CELL],
                ['cells', project, CELL, '--verify']):
        run(work, [args.mirch, 'pdk', *cmd, '--cache', args.cache])
    module = project/'cells-hd/schematic.mi'
    text = module.read_text()
    assert text.count('b=LOWLVPWR,') == 1
    module.with_name('changed.mi').write_text(text.replace('b=LOWLVPWR,', 'b=VPB,'))
    for section, low, mode, count in TRIALS:
        case = (section, low, mode)
        raw = [reference(work, args, *case, step) for step in (.5, .25)]
        ours = [mirch(project, args, *case, refine) for refine in (None, '5e-5')]
        result = dict(section=section, low=low, mode=mode, raw=raw, mirch=ours)
        if mode in ('original', 'ramp', 'dc_probe'):
            result['native'] = native(project, args, *case)
            compare(result['native'], ours[1])
        if args.tight and case == ('tt', 1.2, 'original'):
            # This case previously failed KCL just after the start of the
            # falling ramp, at the private body contact of X5.
            result['tight'] = mirch(project, args, *case, '2e-5')
            compare(result['tight'], ours[1], .2)
            compare(result['tight'], raw[1])
        if args.report:
            print(json.dumps(result), flush=True)
        for coarse, fine in [raw, ours]:
            compare(coarse, fine, .2)
            assert (('tr' in fine), ('tf' in fine)) == (count > 0, count > 1), (case, fine)
        if mode == 'dc_probe':
            # This case can start on different branches. Report it explicitly.
            print(f'SS 0.8 V DC probe · initial output {ours[0]["initial"]:.9g} V (Mirch), '
                  f'{raw[0]["initial"]:.9g} V (ngspice)', file=sys.stderr)
        else:
            compare(ours[0], raw[1])


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Remove -O to enable the numerical checks.')
    parser = argparse.ArgumentParser(description=__doc__)
    for item in ('cache', 'mirch', 'ngspice'):
        parser.add_argument(item, type=lambda text: Path(text).resolve())
    parser.add_argument('--report', action='store_true')
    parser.add_argument('--tight', action='store_true', help='also replay the TT 1.2 V contact regression')
    args = parser.parse_args()
    if any(ch in str(args.cache) for ch in ('"', '\n', '\r')):
        parser.error('quote or newline in raw ngspice path')
    with TemporaryDirectory() as tmp:
        test(args, Path(tmp))
