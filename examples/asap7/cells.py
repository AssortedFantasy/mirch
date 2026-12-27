"""Build two pin-compatible views of the pinned ASAP7 7.5-track standard cells."""

import argparse
from collections import Counter
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
from urllib.request import urlopen

if __package__:
    from .fixtures import experiments
else:
    from fixtures import experiments


REPO = 'The-OpenROAD-Project/asap7sc7p5t_28'
REV = '97f13d43256d3c43e76688d90e6d4f708669351c'
FLAVORS = {'rvt': 'R', 'lvt': 'L', 'slvt': 'SL', 'sram': 'SRAM'}
MANIFEST = Path(__file__).with_name('files.sha256')
HASHES = {path: digest for digest, path in (row.split() for row in MANIFEST.read_text().splitlines())}
VIEWS = {'schematic': 'CDL/LVS/asap7sc7p5t_28_{}.cdl',
         'extracted': 'CDL/xAct3D_extracted/asap7sc7p5t_28_{}.sp'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source(cache, name, fetch=False):
    path = cache / name
    if not path.exists() and fetch:
        with urlopen(f'https://raw.githubusercontent.com/{REPO}/{REV}/{name}', timeout=60) as reply:
            data = reply.read()
        require(sha256(data).hexdigest() == HASHES[name], f'unexpected download for {name}')
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as f:
            f.write(data)
    data = path.read_bytes()
    require(sha256(data).hexdigest() == HASHES[name], f'wrong SHA256 for {path}')
    return data.decode('ascii')


def length(token):
    return Decimal(token.replace('n', 'e-9').replace('u', 'e-6'))


def transistor(words, flavor):
    """W is redundant in this library. CMG 107 takes L and NFIN."""
    require(len(words) == 9 and words[5].lower() in ('nmos_' + flavor, 'pmos_' + flavor),
            f'unexpected MOS {words}')
    fields = dict(k.lower().split('=') for k in words[6:])
    require(fields.keys() == {'l', 'w', 'nfin'}, f'unexpected geometry {words}')
    fins = int(fields['nfin'])
    require(fins > 0 and length(fields['l']) == Decimal('20e-9')
            and length(fields['w']) == fins * Decimal('27e-9'), f'inconsistent geometry {words}')
    return words[:6] + [k for k in words[6:] if not k.lower().startswith('w=')]


def convert(text, flavor, order=None):
    """Retain the hierarchy, including every extracted RC subcircuit and its own port order."""
    bodies, pins = {}, {}
    current = None
    for line in text.replace('\n+', ' ').splitlines():
        if not line.strip() or line.startswith('*'):
            continue
        # The pinned extraction has $X, $layer and other layout annotations.
        words = line.partition('$')[0].split()
        key = words[0].lower()
        if key == '.subckt':
            name, ports = words[1], words[2:]
            require(current is None and name not in bodies, f'duplicate or nested subcircuit {name}')
            current = name
            if not name.startswith('PM_'):
                require(name.endswith('_ASAP7_75t_' + FLAVORS[flavor]), name)
                pins[name] = ports
                if order is not None:
                    require(name in order and sorted(map(str.upper, ports)) ==
                            sorted(map(str.upper, order[name])), f'port mismatch {name}')
                    ports = order[name]
            bodies[name] = [' '.join(['.subckt', name, *ports])]
        elif key == '.ends':
            require(current is not None and len(words) == 1, f'unmatched .ends {line}')
            bodies[current].append('.ends')
            current = None
        else:
            require(current and key[0] in 'mrcx', f'unexpected device {line}')
            if key[0] == 'm':
                words = transistor(words, flavor)
            if key[0] in 'rc':
                require(len(words) == 4, f'unexpected parasitic {line}')
            bodies[current].append(' '.join(words))
    require(current is None and len(pins) == 273, 'incomplete cell library')
    if order is not None:
        require(pins.keys() == order.keys(), 'schematic and extracted cell sets differ')
    return bodies, pins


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
            # Preserve the call graph. No flattening or RC reduction.
            deps = [row.split()[-1] for row in bodies[cell] if row[0].lower() == 'x']
            require(all(dep.startswith('PM_' + cell + '%') for dep in deps), f'foreign call in {cell}')
            blocks = [*deps, cell]
            visited.update(blocks)
            lines = [row for key in blocks for row in bodies[key]]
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
