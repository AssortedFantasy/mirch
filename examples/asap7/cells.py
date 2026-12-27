"""Build two pin-compatible views of the pinned ASAP7 7.5-track standard cells."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7.cdl import (FLAVORS, HASHES, REPO, REV, VIEWS, blocks, convert, require, source)

if __package__:
    from .fixtures import experiments
else:
    from fixtures import experiments


def files(cache, flavor, fetch=False):
    suffix = FLAVORS[flavor]
    paths = {view: fmt.format(suffix) for view, fmt in VIEWS.items()}
    license_text = source(cache, 'LICENSE', fetch)
    header = ''.join('* ' + line + '\n' for line in license_text.splitlines())
    header += f'* {REPO} {REV}\n* L=20 nm, verified W=27 nm x NFIN. Ports in LVS order.\n'
    lock = dict(repo=REPO, revision=REV, flavor=flavor, files={}, cells={})
    lock['sources'] = {name: HASHES[name] for name in ('LICENSE', *paths.values())}
    order = None
    for view, path in paths.items():
        bodies, pins = convert(source(cache, path, fetch), flavor, order)
        if order is None:
            order = pins
        visited = set()
        includes = []
        for cell in order:
            names = blocks(bodies, cell)
            visited.update(names)
            lines = [row for key in names for row in bodies[key]]
            counts = Counter(row[0].lower() for row in lines if not row.startswith('.'))
            info = lock['cells'].setdefault(cell, dict(ports=order[cell]))
            info[view] = dict(source_ports=pins[cell], counts=counts)
            name = f'{view}/{cell}.inc'
            includes.append(f'.include {name}')
            data = header + '\n'.join(lines) + '\n'
            lock['files'][name] = sha256(data.encode()).hexdigest()
            yield name, data
        require(visited == bodies.keys(), f'unused definitions in {path}')
        name = f'{view}.inc'
        data = header + '\n'.join(includes) + '\n'
        lock['files'][name] = sha256(data.encode()).hexdigest()
        yield name, data
    yield 'cells.json', json.dumps(lock, indent=2, sort_keys=True) + '\n'


def process_sections(project):
    single = (project / 'process.inc').is_file()
    multi = (project / 'process.lib').is_file()
    require(single != multi, f'expected one of process.inc or process.lib in {project}')
    if single:
        return ()
    # These become directory names and section selectors. Only accept
    # the supported set regardless of what is in the editable project.
    lock = json.loads((project / 'process.json').read_bytes())
    require(isinstance(lock, dict) and lock.get('kit') == 'asap7' and
            lock.get('sections') == ['tt', 'ss', 'ff'], 'expected an ASAP7 all-corners project')
    return lock['sections']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path, help='verified public cell sources, separate from the model cache')
    parser.add_argument('project', type=Path, help='design directory prepared by mirch pdk init asap7')
    parser.add_argument('--flavor', choices=FLAVORS, default='rvt')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--fetch', action='store_true', help='download missing pinned sources')
    mode.add_argument('--verify', action='store_true', help='regenerate offline and compare')
    args = parser.parse_args()
    try:
        dest = args.project / args.flavor
        sections = process_sections(args.project)
        if not args.verify:
            require(not dest.exists(), f'{dest} exists, use --verify or a fresh project')
        outputs = dict(files(args.cache, args.flavor, args.fetch))
        if not args.verify:
            dest.mkdir()
            outputs.update(experiments(VIEWS, FLAVORS[args.flavor], sections))
        for name, data in outputs.items():
            path = dest / name
            if args.verify:
                require(path.read_bytes() == data.encode(), f'{path} differs from the pinned library')
            else:
                path.parent.mkdir(exist_ok=True)
                with path.open('xb') as f:
                    f.write(data.encode())
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
