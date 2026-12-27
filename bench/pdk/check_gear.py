"""Cross-check a connected.py comparator reference with ngspice Gear order two."""

import argparse
import json
import sys
from hashlib import sha256
from pathlib import Path
from subprocess import TimeoutExpired

from connected import compare, execute, quantities, reference
from networks import DESIGNS
from sky130 import MANIFEST, PDK, require


def check(args):
    pdk = PDK(args.root)
    ng = args.ngspice.resolve()
    report = json.loads(args.report.read_text())
    for name, path in [('ngspice', ng), ('manifest', MANIFEST)]:
        require(sha256(path.read_bytes()).hexdigest() == report['sha256'][name], f'{name} changed')
    checked = 0
    for name, case in report['cases'].items():
        if not name.startswith('sense'):
            continue
        net = DESIGNS[name](pdk)
        saved = case['reference']
        require(len(saved) >= 2, f'{name} has no refinement pair')
        runs, _ = reference(net, pdk, ng, saved)
        trap = runs[-1]['values']
        source = net.ngspice(pdk, 0.05, 1e-9, trace=True)
        require(source.count('method=trap') == 1, 'unexpected integration controls')
        source = source.replace('method=trap', 'method=gear maxord=2')
        gear = execute(net, source, ng, True, True)['values']
        for key in ('winner', 'on_time'):
            require(quantities(net, gear)[key] == quantities(net, trap)[key], f'{name} {key}')
        delta = compare(net, gear, trap)
        for error in delta.values():
            require(error['fraction'] <= 0.1, f'{name} Gear disagreement {error}')
        if args.show:
            print(name, json.dumps(delta, allow_nan=False))
        checked += 1
    require(checked, 'report contains no comparator references')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('report', type=Path)
    parser.add_argument('--ngspice', required=True, type=Path)
    parser.add_argument('--show', action='store_true')
    try:
        check(parser.parse_args())
    except (OSError, ValueError, KeyError, IndexError, TimeoutExpired) as exc:
        sys.exit(str(exc))
