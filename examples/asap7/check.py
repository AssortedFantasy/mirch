"""Check the pinned ASAP7 cell views against their original port lists and two circuit engines."""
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

if __package__:
    from .cells import FLAVORS, VIEWS, files, require, source
    from .fixtures import CIRCUITS, experiments
else:
    from cells import FLAVORS, VIEWS, files, require, source
    from fixtures import CIRCUITS, experiments

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7 import cards, check as engines
from tools import pdk

LIMITS = dict(rise=1e-13, fall=1e-13, peak=5e-4, charge=5e-18)
# Freeze the expected missing edges independently of the simulator under test.
# These extracted pulses stayed below 350 mV in refined Xyce traces.
BELOW_MIDPOINT = {('ss', 4), ('ss', 5), ('tt', 4)}


def elaborate(args, path, flavor):
    outputs = dict(files(args.cache, flavor))
    for name, text in outputs.items():
        target = path / name
        target.parent.mkdir(exist_ok=True)
        target.write_text(text)
    manifest = json.loads(outputs['cells.json'])
    calls = []
    for i, (name, info) in enumerate(manifest['cells'].items()):
        pins = ' '.join(f'p{i}_{pin}' for pin in info['ports'])
        calls.append(f'Xu{i} {pins} {name}')
    # Unused subcircuits defer elaboration. Instantiate every one in both views.
    for view in VIEWS:
        deck = '\n'.join(['.include process.inc', f'.include {view}.inc', *calls, '.op', '.end', ''])
        engines.run(path, [args.mirch, '--osdi', './model.osdi', 'check'], deck)


def original(text, view, test, plateau, xyce, corner):
    """Keep source headers intact. Build the call by reading each original pin list."""
    base, _, out, stim = CIRCUITS[test]
    cell = base + '_ASAP7_75t_R'
    pattern = rf'^\.subckt +(?:{cell}\s|PM_{cell}%).*?^\.ends\b'
    blocks = re.findall(pattern, text, re.I | re.M | re.S)
    main, = [b for b in blocks if b.split()[1] == cell]
    mapping = {'VSS': '0', 'S': 'sel'}
    pins = ' '.join(mapping.get(p.upper(), p.lower()) for p in main.splitlines()[0].split()[2:])
    # Neither reference accepts the CDL W field. Its consistency with NFIN
    # was verified independently while building the Mirch libraries.
    raw = '\n'.join(blocks).replace('\n+', ' ')
    raw = re.sub(r'\$[^\n]*', '', raw)
    raw = re.sub(r'(?i)\s+w=\S+', '', raw)
    stim = stim.format(plateau=f'{plateau}p')
    lines = [raw, 'Vdd vdd 0 .7', stim, f'Cload {out} 0 2f', f'Xu {pins} {cell}']
    # Initial Newton hints only. All references solve the unconstrained
    # equilibrium under the physical reset stimulus before stepping.
    if test == 'mux' and not xyce and view == 'schematic' and corner == 'ss':
        # Without a hint ngspice reports a singular matrix at xu.y_pt.
        lines.append('.nodeset v(y)=0')
    if test == 'nand' and not xyce and view == 'extracted':
        lines.append('.nodeset v(y)=.7')
    if test == 'adder' and xyce and view == 'extracted':
        lines.append('.nodeset v(sn)=0 v(con)=.7')
    if test == 'flop':
        sep = ':' if xyce else '.'
        nodes = ('clkb clkn mh ms sh ss' if view == 'schematic'
                 else 'N_M0_s N_M1_d N_M3_d N_M8_d N_M15_g N_M11_g')
        hints = dict(zip(nodes.split(), (1, 0, 1, 0, 0, 1), strict=True))
        if view == 'schematic' and not xyce:
            hints.update(pd1=1, pu1=1, net19=1)
        lines.append('.nodeset v(qn)=.7 ' + ' '.join(
            f'v(xu{sep}{key})={.7*v}' for key, v in hints.items()))
    return '\n'.join(lines)


def measures(rows, test, missing):
    require(len(rows) > 1 and rows[0][0] == 0 and abs(rows[-1][0] - 300e-12) < 1e-21,
            'incomplete trace')
    require(all(math.isfinite(x) for row in rows for x in row), 'invalid samples')
    high = test in ('nand', 'flop')
    require(all(abs(row[1] - .7 * high) < .07 for row in (rows[0], rows[-1])), 'wrong rail')
    edges, areas = [], []
    for (t0, v0, i0), (t, v, i) in pairwise(rows):
        require(t > t0, f'unordered time at {t}')
        if (v0 < .35) != (v < .35):
            edges.append(('rise' if v > v0 else 'fall', t0 + (t-t0)*(.35-v0)/(v-v0)))
        areas.append((t-t0)*(i0+i)/2)
    expected = [] if missing else ['fall', 'rise'] if high else ['rise', 'fall']
    require([e for e, _ in edges] == expected, f'unexpected output events {edges}')
    return dict(edges, charge=math.fsum(areas), peak=max(r[1] for r in rows))


def mirch(args, path, view, test, plateau, fine, missing):
    deck = path / 'rvt' / args.corner / f'{test}-{view}.cir'
    trace = path / f'{deck.stem}-{plateau}-{int(fine)}.csv'
    cmd = [args.mirch, '--osdi', args.model, '--trace', trace, deck]
    if test == 'mux':
        cmd.append(f'plateau={plateau}p')
    if fine:
        cmd.extend(['tran.maxstep=.5p', 'tran.rtol=5e-5', 'tran.atol=1e-7'])
    run = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    require(run.returncode == int(missing), run.stderr[:500] or run.stdout[:500])
    response = json.loads(run.stdout)
    require(response['solve'] == 'ok' and response['status'] == ('incomplete' if missing else 'ok'),
            f'unexpected solve {run.stdout[:500]}')
    with trace.open() as f:
        names = f.readline().strip().lower().split(',')
        indices = [names.index(name) for name in ('time', f'v({CIRCUITS[test][2]})', 'i(vdd)')]
        rows = [tuple(float(row[i]) for i in indices) for row in (line.split(',') for line in f)]
    result = measures(rows, test, missing)
    for key, limit in LIMITS.items():
        meter = response['results'][key]
        if key in result:
            require(meter['status'] == 'ok' and abs(result[key] - meter['value']) < limit * .001,
                    f'{key} disagrees with trace {meter}, {result[key]}')
        else:
            require(meter['status'] == 'no_crossing_in_window', f'bad missing event {meter}')
    return result


def simulate(args, path, text, view, test, plateau):
    missing = (test == 'mux' and view == 'extracted'
               and (args.corner, plateau) in BELOW_MIDPOINT)
    sig = f'v({CIRCUITS[test][2]}) i(vdd)'
    runs = {}
    for name in ('mirch', 'ngspice', 'xyce'):
        results = runs[name] = []
        for fine, cap in enumerate(('.2p', '.1p')):
            if name == 'mirch':
                results.append(mirch(args, path, view, test, plateau, fine, missing))
                continue
            data = original(text, view, test, plateau, name == 'xyce', args.corner)
            if name == 'xyce':
                controls = f'.tran {cap} 300p 0 {cap}\n.options timeint method=gear reltol=1e-7 abstol=1e-14'
                lines = engines.xyce(args, path, args.corner, 25, data, controls, sig)
            else:
                lines = engines.ngspice(args, path, args.corner, 25, data, f'tran {cap} 300p 0 {cap}', sig)
            require(lines[0].split() == ['time', *sig.split()], f'bad trace header {lines[0]}')
            rows = [tuple(map(float, line.split())) for line in lines[1:]]
            results.append(measures(rows, test, missing))
    if args.report:
        print(json.dumps(dict(corner=args.corner, view=view, test=test,
                              plateau_ps=plateau, runs=runs)), flush=True)
    limits = {k: LIMITS[k] for k in runs['xyce'][1]}
    for name, (coarse, fine) in runs.items():
        engines.compare(name + ' refinement', coarse, fine, limits, .2)
        engines.compare(name + ' vs Xyce', coarse, runs['xyce'][1], limits)
    engines.compare('Mirch vs ngspice', runs['mirch'][0], runs['ngspice'][1], limits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('cache', 'root', 'mirch', 'model', 'ngspice', 'xyce'):
        parser.add_argument(name, type=lambda arg: Path(arg).resolve())
    parser.add_argument('--all-flavors', action='store_true', help='also elaborate LVT, SLVT and SRAM')
    parser.add_argument('--corner', choices=cards.CORNERS, default='tt',
                        help='ASAP7 transistor process at 700 mV and 25 C, with fixed parasitics')
    parser.add_argument('--tests', nargs='+', choices=CIRCUITS, default=list(CIRCUITS))
    parser.add_argument('--report', action='store_true', help='emit full-precision SI results as JSON lines')
    args = parser.parse_args()
    cards.files(args.root)
    require(sha256(args.model.read_bytes()).hexdigest() == engines.MODULE, 'unverified CMG 107 binary')
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / 'model.osdi').symlink_to(args.model)
        (path / 'process.inc').write_text(cards.library(args.root, args.corner))
        for flavor in FLAVORS if args.all_flavors else ('rvt',):
            subdir = path / flavor
            subdir.mkdir()
            for name in ('model.osdi', 'process.inc'):
                (subdir / name).symlink_to(path / name)
            elaborate(args, subdir, flavor)
        # Exercise the generated .lib selectors as a user would. Keep
        # the initial corner fixed even when simulating SS or FF.
        library, lock = pdk.resolve('asap7', 'tt', args.root, all_corners=True)
        (path / 'process.lib').write_bytes(library)
        for name, data in experiments(VIEWS, 'R', lock['sections']):
            target = path / 'rvt' / name
            target.parent.mkdir(exist_ok=True)
            target.write_text(data)
        failed = False
        for view, fmt in VIEWS.items():
            text = source(args.cache, fmt.format('R'))
            for test in args.tests:
                for plateau in ((100, 5, 4) if test == 'mux' else (None,)):
                    try:
                        simulate(args, path, text, view, test, plateau)
                    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
                        failed = True
                        pulse = f' {plateau} ps' if plateau is not None else ''
                        print(f'{args.corner} {view} {test}{pulse} failed. {exc}',
                              file=sys.stderr, flush=True)
        return int(failed)


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        sys.exit(str(exc))
