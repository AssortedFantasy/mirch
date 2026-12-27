"""Compare a two-cell .mi path with original-order CDL in two reference engines."""
import argparse
from hashlib import sha256
from itertools import pairwise
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7 import cards, cdl, check as engines
from bench.asap7.check import require


LIMITS = dict(dip=1e-13, recovery=1e-13, mux_high=5e-4, recv_low=5e-4, charge=5e-18)
# Freeze verdicts before running either external reference.
CASES = [('tt', 'schematic', 4, True), ('tt', 'extracted', 4, False),
         ('tt', 'extracted', 5, True), ('ss', 'extracted', 5, False),
         ('ff', 'extracted', 5, True)]


def original(text, plateau):
    """Wire the original formal list directly, independently of the converter."""
    circuit = [f'Vdd vdd 0 .7\nVsel sel 0 pulse(0 .7 20p 20p 20p {plateau}p 1n)\nCload recv 0 2f']
    for name, pins in [('MUX2x1', dict(A='0', B='vdd', S='sel', Y='mux_out')),
                       ('INVx1', dict(A='mux_out', Y='recv'))]:
        pins.update(VDD='vdd', VSS='0')
        cell = name + '_ASAP7_75t_R'
        blocks = re.findall(rf'^\.subckt +(?:{cell}\s|PM_{cell}%).*?^\.ends\b', text, re.I | re.M | re.S)
        main, = [b for b in blocks if b.split()[1] == cell]
        formal = main.splitlines()[0].upper().split()[2:]
        require(len(pins) == len(formal) and pins.keys() == set(formal), f'unexpected {cell} pins')
        # Remove layout annotations and redundant W only, as in the single-cell check.
        raw = re.sub(r'\$[^\n]*', '', '\n'.join(blocks).replace('\n+', ' '))
        circuit.append(re.sub(r'(?i)\s+w=\S+', '', raw))
        circuit.append(' '.join(['X'+name, *(pins[k] for k in formal), cell]))
    return '\n'.join(circuit)


def measures(lines, switches):
    require(lines[0].split() == ['time', 'v(mux_out)', 'v(recv)', 'i(vdd)'], f'bad trace {lines[0]}')
    rows = [tuple(map(float, line.split())) for line in lines[1:]]
    require(rows[0][0] == 0 and abs(rows[-1][0] - 300e-12) < 1e-21
            and all(math.isfinite(x) for row in rows for x in row), 'incomplete reference')
    require(all(abs(r[1]) < .07 and abs(r[2]-.7) < .07 for r in (rows[0], rows[-1])), 'wrong rail')
    edges, areas = [], []
    for (t0, _, v0, i0), (t, _, v, i) in pairwise(rows):
        require(t > t0, f'unordered time at {t}')
        if (v0 < .35) != (v < .35):
            edges.append(('dip' if v < v0 else 'recovery', t0 + (t-t0)*(.35-v0)/(v-v0)))
        areas.append((t-t0)*(i0+i)/2)
    require([key for key, _ in edges] == (['dip', 'recovery'] if switches else []),
            f'unexpected receiver events {edges}')
    return dict(edges, charge=math.fsum(areas), mux_high=max(r[1] for r in rows), recv_low=min(r[2] for r in rows))


def references(args, path, corner, view, plateau, switches):
    text = cdl.source(args.root/'cells', cdl.VIEWS[view].format('R'))
    data = original(text, plateau)
    sig = 'v(mux_out) v(recv) i(vdd)'
    results = {'xyce': [], 'ngspice': []}
    for cap in ('.2p', '.1p'):
        controls = f'.tran {cap} 300p 0 {cap}\n.options timeint method=gear reltol=1e-7 abstol=1e-14'
        xy = engines.xyce(args, path, corner, 25, data, controls, sig)
        ng = engines.ngspice(args, path, corner, 25, data, f'tran {cap} 300p 0 {cap}', sig)
        results['xyce'].append(measures(xy, switches))
        results['ngspice'].append(measures(ng, switches))
    return results


def mirch(args, path, corner, view, plateau, switches):
    fixture = Path(__file__).with_name('path.mi').read_text()
    deck = path/'path.mi'
    deck.write_text(fixture.replace('extracted.mi', view+'.mi'))
    command = [args.mirch, '--osdi', args.model, deck, f'plateau={plateau}ps', f'cells.process.section={corner}']
    results = []
    for options in ([], ['step.maxstep=500fs', 'step.rtol=5e-5', 'step.atol=100nV']):
        proc = subprocess.run([*command, *options], capture_output=True, text=True, timeout=60)
        require(proc.returncode == int(not switches), proc.stderr[:500] or proc.stdout[:500])
        row = json.loads(proc.stdout)
        require(row['solve'] == 'ok' and row['status'] == ('ok' if switches else 'incomplete'), proc.stdout[:500])
        result = {}
        require(row['results'].keys() == LIMITS.keys(), f'unexpected measurements {row["results"]}')
        units = dict(dip='s', recovery='s', mux_high='V', recv_low='V', charge='C')
        for key, entry in row['results'].items():
            require(entry['unit'] == units[key], f'bad unit {entry}')
            if not switches and key in ('dip', 'recovery'):
                require(entry['status'] == 'no_crossing_in_window', f'bad missing event {entry}')
            else:
                require(entry['status'] == 'ok', f'bad measurement {entry}')
                result[key] = entry['value']
        results.append(result)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('root', 'mirch', 'model', 'ngspice', 'xyce'):
        parser.add_argument(name, type=lambda arg: Path(arg).resolve())
    parser.add_argument('--report', action='store_true', help='JSON lines, full SI values for both settings')
    args = parser.parse_args()
    cards.files(args.root)
    require(sha256(args.model.read_bytes()).hexdigest() == engines.MODULE, 'unverified CMG 107 binary')
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'project'
        for cmd in (['init', 'asap7', path, '--all-corners'], ['cells', path, 'MUX2x1', 'INVx1']):
            subprocess.run([args.mirch, 'pdk', *cmd, '--cache', args.root],
                           check=True, stdout=subprocess.DEVNULL, timeout=60)
        (path/'model.osdi').symlink_to(args.model)
        for case in CASES:
            try:
                results = references(args, path, *case)
                results['mirch'] = mirch(args, path, *case)
                if args.report:
                    corner, view, plateau, switches = case
                    print(json.dumps(dict(corner=corner, view=view, plateau_ps=plateau,
                                          switches=switches, runs=results)), flush=True)
                limits = {key: LIMITS[key] for key in results['xyce'][1]}
                for name, (coarse, fine) in results.items():
                    engines.compare(name + ' refinement', coarse, fine, limits, .2)
                    engines.compare(name + ' vs Xyce', coarse, results['xyce'][1], limits)
                engines.compare('Mirch vs ngspice', results['mirch'][0], results['ngspice'][1], limits)
            except (ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
                sys.exit(f'{case} failed. {exc}')


if __name__ == '__main__':
    main()
