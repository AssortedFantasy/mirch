"""Generate a named-pin .mi library from both views of selected ASAP7 cells."""
from collections import Counter
from difflib import get_close_matches
from hashlib import sha256
import json
import re

from bench.asap7 import cdl
from bench.asap7.cdl import require


def identifier(name):
    """Preserve readable device paths. Check for collisions in each scope below."""
    text = name.replace('@', '_at_').replace('%', '_pct_')
    if text.isdigit():
        text = 'n' + text
    require(text.isascii() and text.isidentifier(), f'unsupported CDL identifier {name!r}')
    return text


def ports(rows):
    raw = rows[0].split()[2:]
    require('0' not in raw and len(set(map(str.lower, raw))) == len(raw),
            f'invalid ports in {rows[0]}')
    return raw


def component(bodies, block, name, counts):
    # Native subcircuit scopes ignore ASCII case (notably VSS vs vss).
    # .mi does not. Give each node its first spelling, preferring formals.
    nodes = {}
    devices = []
    statements = []

    def node(raw):
        if raw == '0':
            return '0'
        key = raw.lower()
        if key not in nodes:
            nodes[key] = identifier(raw)
        return nodes[key]

    rows = bodies[block]
    pins = list(map(node, ports(rows)))
    for line in rows[1:-1]:
        part, *args = line.split()
        device = identifier(part)
        devices.append(device)
        kind = part[0].lower()
        counts[kind] += 1
        if kind == 'm':
            # cdl.transistor has verified L, W, polarity, threshold and NFIN.
            d, g, s, b = map(node, args[:4])
            fields = dict(field.lower().split('=') for field in args[5:])
            call = (f'MOS(d={d}, g={g}, s={s}, b={b}, model=process.{args[4].lower()}, '
                    f'l={fields["l"]}m, nfin={fields["nfin"]})')
        elif kind in ('c', 'r'):
            p, n, literal = args
            unit = 'F' if kind == 'c' else 'Ohm'
            require(re.fullmatch(r'(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?f?', literal),
                    f'unexpected {unit} value {literal} in {block}')
            call = f'{kind.upper()}({node(p)}, {node(n)}, {literal}{unit})'
        else:
            target = args.pop()
            require(kind == 'x' and target in bodies, f'unknown device or dependency {line}')
            formals = ports(bodies[target])
            require(len(args) == len(formals), f'wrong pin count for {part}')
            bindings = [f'{identifier(k)}={node(v)}' for k, v in zip(formals, args)]
            call = f'{identifier(target)}({", ".join(bindings)})'
        statements.append(f'    {device} = {call}')

    names = [*nodes.values(), *devices]
    require(len(set(names)) == len(names), f'name collision converting {block}')
    locals_ = list(nodes.values())[len(pins):]
    yield f'component {name}({", ".join(pins)}) {{'
    for i in range(0, len(locals_), 6):
        yield '    net ' + ', '.join(locals_[i:i+6])
    yield from statements
    yield '}'


def source(cache, path, fetch):
    try:
        return cdl.source(cache, path, fetch)
    except FileNotFoundError as exc:
        raise ValueError(f'missing {cache/path}. Use pdk cells with --fetch to cache the pinned inputs.') from exc


def library(cache, flavor, selection, process, fetch=False):
    """Return an inventory or an immutable pair of views using the same pin names."""
    cache = cache / 'cells'
    suffix = cdl.FLAVORS[flavor]
    paths = {view: pattern.format(suffix) for view, pattern in cdl.VIEWS.items()}
    schematic, order = cdl.convert(source(cache, paths['schematic'], fetch), flavor)
    names = {name.removesuffix('_ASAP7_75t_' + suffix): name for name in order}
    if not selection:
        return {key: order[names[key]] for key in sorted(names)}, {}
    require(len(selection) == len(set(selection)), 'a cell was requested twice')
    for key in selection:
        if key not in names:
            near = get_close_matches(key, names)
            hint = ' Closest names: ' + ', '.join(near) if near else ''
            raise ValueError(f'unknown {flavor} cell {key!r}.{hint} Omit cell names to list the pins.')
    license_text = source(cache, 'LICENSE', fetch)
    files = {}
    manifest = dict(schema='mirch.pdk.cells.v1', kit='asap7', flavor=flavor,
                    revision=cdl.REV, repo=cdl.REPO, process_sha256=process['library_sha256'],
                    inputs_sha256={p: cdl.HASHES[p] for p in ('LICENSE', *paths.values())},
                    cells={}, files={})
    models = ('models process from "../process.lib" section ' + process['corner']
              if 'sections' in process else 'models process from "../process.inc"')
    for view, path in paths.items():
        if view == 'schematic':
            bodies, pins = schematic, order
        else:
            bodies, pins = cdl.convert(source(cache, path, fetch), flavor, order)
        lines = ['# ' + row for row in license_text.splitlines()]
        lines.extend([f'# {cdl.REPO} {cdl.REV} {view}', models])
        defined = set()
        for key in sorted(selection):
            cell = names[key]
            info = manifest['cells'].setdefault(key, dict(source=cell, ports=order[cell]))
            counts = Counter()
            for block in cdl.blocks(bodies, cell):
                name = identifier(key if block == cell else block)
                require(name not in defined, f'duplicate component {name}')
                defined.add(name)
                lines.append('')
                lines.extend(component(bodies, block, name, counts))
            info[view] = dict(source_ports=pins[cell], counts=counts)
        path = view + '.mi'
        files[path] = ('\n'.join(lines) + '\n').encode()
        manifest['files'][path] = sha256(files[path]).hexdigest()
    files['cells.json'] = (json.dumps(manifest, indent=2, sort_keys=True) + '\n').encode()
    return manifest, files


def run(args, process, cache):
    require(process['kit'] == 'asap7', 'pdk cells requires a verified ASAP7 project')
    name = args.name if args.name is not None else 'cells-' + args.flavor
    require(re.fullmatch(r'[A-Za-z0-9_-]+', name), '--name must be a single directory name (letters, digits, _ or -)')
    dest = args.directory / name
    if not args.cells:
        require(not args.verify and args.name is None, 'supply the cell names when using --verify or --name')
    elif not args.verify:
        require(not dest.exists() and not dest.is_symlink(),
                f'{dest} already exists. Use --verify to compare or --name to write another library.')
    result, files = library(cache, args.flavor, args.cells, process, args.fetch)
    if files:
        if not args.verify:
            dest.mkdir()
        for filename, data in files.items():
            path = dest / filename
            if args.verify:
                require(path.read_bytes() == data, f'{path} differs from the pinned cell library')
            else:
                with path.open('xb') as output:
                    output.write(data)
    if args.json:
        print(json.dumps(result))
        return
    if files:
        label = 'Verified' if args.verify else 'Wrote'
        print(f'{label} {dest/"schematic.mi"} and {dest/"extracted.mi"}')
        result = {key: info['ports'] for key, info in result['cells'].items()}
    for key, pins in result.items():
        print(f'{key}({", ".join(pins)})')
