"""Generate a named-pin .mi library from a verified process and cell netlists."""
from collections import Counter
from difflib import get_close_matches
from hashlib import sha256
import json
import re

from bench.asap7 import cdl
from bench.asap7.cdl import require
from bench.pdk import skyhd


def identifier(name):
    """Preserve readable device paths. Check for collisions in each scope below."""
    text = name.replace('@', '_at_').replace('%', '_pct_').replace('#', '_hash')
    if text.isdigit():
        text = 'n' + text
    require(text.isascii() and text.isidentifier(), f'unsupported CDL identifier {name!r}')
    return text


def ports(rows):
    raw = rows[0].split()[2:]
    require('0' not in raw and len(set(map(str.lower, raw))) == len(raw),
            f'invalid ports in {rows[0]}')
    return raw


def component(bodies, block, name, counts, adapter=None):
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
        if adapter and kind == adapter.mos_prefix:
            kind = 'm'
        counts[kind] += 1
        if kind == 'm':
            d, g, s, b = map(node, args[:4])
            params = adapter.geometry(args[5:])
            call = f'MOS(d={d}, g={g}, s={s}, b={b}, model=process.{args[4].lower()}, {params})'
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


# Adapters supply already checked subcircuits, pin order and device fields.
# Path encoding, named calls, interface selection and verification stay common.
class Asap7:
    repo, revision = cdl.REPO, cdl.REV
    flavors = tuple(cdl.FLAVORS)
    mos_prefix = 'm'
    blocks = staticmethod(cdl.blocks)

    def __init__(self, cache, flavor, fetch, layout):
        self.cache, self.fetch = cache/'cells', fetch
        self.flavor = flavor
        suffix = cdl.FLAVORS[flavor]
        self.paths = {view: pattern.format(suffix) for view, pattern in cdl.VIEWS.items()}
        raw = source(self.cache, self.paths['schematic'], fetch)
        self.schematic, self.order = cdl.convert(raw, flavor)
        self.names = {key.removesuffix('_ASAP7_75t_' + suffix): key for key in self.order}
        self.inputs = {p: cdl.HASHES[p] for p in ('LICENSE', *self.paths.values())}
        self.excluded = {}

    def notice(self, files):
        return source(self.cache, 'LICENSE', self.fetch)

    def views(self):
        yield 'schematic', self.schematic, self.order
        data = source(self.cache, self.paths['extracted'], self.fetch)
        yield 'extracted', *cdl.convert(data, self.flavor, self.order)

    def geometry(self, values):
        # cdl.transistor has verified L, W, polarity, threshold and NFIN.
        fields = dict(field.lower().split('=') for field in values)
        return f'l={fields["l"]}m, nfin={fields["nfin"]}'


class SkyHD:
    repo, revision = skyhd.REPO, skyhd.REV
    flavors = ('hd',)
    mos_prefix = 'x'

    def __init__(self, cache, flavor, fetch, layout):
        self.layout = layout
        self.license, files = skyhd.sources(cache, fetch)
        self.schematic, self.order, self.excluded = skyhd.parse(files)
        self.names = {key.removeprefix(skyhd.PREFIX): key for key in self.order}
        self.inputs = {'LICENSE': skyhd.LICENSE, 'cells/*/*.spice': skyhd.NETLISTS}

    def notice(self, files):
        files['LICENSE'] = self.license
        return ('Copyright 2020 The SkyWater PDK Authors\n'
                'Apache-2.0. See LICENSE. Converted to Mirch with SI geometry and explicit wrapper defaults.')

    def views(self):
        yield 'schematic', self.schematic, self.order

    def blocks(self, bodies, cell):
        return [cell]

    def geometry(self, values):
        width, length = values
        return 'w=' + skyhd.dimension(width, 'w') + ', l=' + skyhd.dimension(length, 'l') + self.layout


ADAPTERS = {'sky130': SkyHD, 'asap7': Asap7}


def library(adapter, flavor, selection, process):
    """Return an inventory or the selected components with the same pins across views."""
    names, order = adapter.names, adapter.order
    if not selection:
        return {key: order[names[key]] for key in sorted(names)}, {}
    require(len(selection) == len(set(selection)), 'a cell was requested twice')
    for key in selection:
        if key in adapter.excluded:
            raise ValueError(f'unsupported {flavor} cell {key!r} ({adapter.excluded[key]})')
        if key not in names:
            near = get_close_matches(key, names)
            hint = ' Closest names: ' + ', '.join(near) if near else ''
            raise ValueError(f'unknown {flavor} cell {key!r}.{hint} Omit cell names to list the pins.')
    files = {}
    notice = adapter.notice(files)
    manifest = dict(schema='mirch.pdk.cells.v1', kit=process['kit'], flavor=flavor,
                    revision=adapter.revision, repo=adapter.repo, process_sha256=process['library_sha256'],
                    inputs_sha256=adapter.inputs, cells={}, files={})
    models = ('models process from "../process.lib" section ' + process['corner']
              if 'sections' in process else 'models process from "../process.inc"')
    for view, bodies, pins in adapter.views():
        lines = ['# ' + row for row in notice.splitlines()]
        lines.extend([f'# {adapter.repo} {adapter.revision} {view}', models])
        defined = set()
        for key in sorted(selection):
            cell = names[key]
            info = manifest['cells'].setdefault(key, dict(source=cell, ports=order[cell]))
            counts = Counter()
            for block in adapter.blocks(bodies, cell):
                name = identifier(key if block == cell else block)
                require(name not in defined, f'duplicate component {name}')
                defined.add(name)
                lines.append('')
                lines.extend(component(bodies, block, name, counts, adapter))
            info[view] = dict(source_ports=pins[cell], counts=counts)
        path = view + '.mi'
        files[path] = ('\n'.join(lines) + '\n').encode()
    manifest['files'] = {name: sha256(data).hexdigest() for name, data in files.items()}
    files['cells.json'] = (json.dumps(manifest, indent=2, sort_keys=True) + '\n').encode()
    return manifest, files


def run(args, process, cache, layout):
    kit = process['kit']
    require(kit in ADAPTERS, f'pdk cells has no cell library for {kit}. Choose from {", ".join(ADAPTERS)}')
    factory = ADAPTERS[kit]
    flavor = args.flavor if args.flavor is not None else factory.flavors[0]
    require(flavor in factory.flavors, f'unknown {kit} flavor {flavor!r}. Choose from {", ".join(factory.flavors)}')
    name = args.name if args.name is not None else 'cells-' + flavor
    require(re.fullmatch(r'[A-Za-z0-9_-]+', name), '--name must be a single directory name (letters, digits, _ or -)')
    dest = args.directory / name
    if not args.cells:
        require(not args.verify and args.name is None, 'supply the cell names when using --verify or --name')
    elif not args.verify:
        require(not dest.exists() and not dest.is_symlink(),
                f'{dest} already exists. Use --verify to compare or --name to write another library.')
    result, files = library(factory(cache, flavor, args.fetch, layout), flavor, args.cells, process)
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
        print(label, ' and '.join(str(dest/name) for name in files if name.endswith('.mi')))
        result = {key: info['ports'] for key, info in result['cells'].items()}
    for key, pins in result.items():
        print(f'{key}({", ".join(pins)})')
