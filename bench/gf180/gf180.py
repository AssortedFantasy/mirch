"""Resolve the five deterministic MOS corners from a pinned GF180MCU primitive library."""
import argparse
import ast
from hashlib import sha256
import math
import operator
from pathlib import Path
import re

REPO = 'google/globalfoundries-pdk-libs-gf180mcu_fd_pr'
REVISION = '9f992d5a9186d1f7820c58f039c484ad35b2edea'
SOURCES = {REPO: REVISION}
DIGESTS = {
    'design.ngspice': '8d9721a5bf8f079d3fddbd03339af9a0c84d4feb06db8e06465fbd02c7500508',
    'sm141064.ngspice': '73fc67d38747d95ce03f3c2ba5f0a25c98f56a293363a9df4c971a3a28a3dcda',
}
CORNERS = ('typical', 'ff', 'ss', 'fs', 'sf')
BINS = {'nmos_3p3': 16, 'pmos_3p3': 16, 'nmos_6p0': 2, 'pmos_6p0': 1, 'nmos_6p0_nat': 1}
DEVICES = tuple(BINS)
# The deterministic X wrappers forward these values to the primitive. Width and
# length must be supplied separately. Both statistical switches are off.
LAYOUT = dict.fromkeys('ad as pd ps nrd nrs sa sb sd'.split(), 0) | {'nf': 1}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def files(root, fetch=False):
    for name, expected in DIGESTS.items():
        path = root / name
        if not path.is_file() and fetch:
            from urllib.request import urlopen
            url = f'https://raw.githubusercontent.com/{REPO}/{REVISION}/models/ngspice/{name}'
            with urlopen(url, timeout=45) as response:
                data = response.read()
            require(sha256(data).hexdigest() == expected, f'wrong SHA256 for {url}')
            root.mkdir(parents=True, exist_ok=True)
            with path.open('xb') as out:
                out.write(data)
        require(path.is_file(), f'missing {path}. Run python3 bench/gf180/gf180.py fetch "{root}"')
        actual = sha256(path.read_bytes()).hexdigest()
        require(actual == expected, f'wrong SHA256 for {path}, got {actual}, expected {expected}')
    return DIGESTS.copy()


def number(text, params):
    """Evaluate the arithmetic and corner predicates used by the pinned cards."""
    def read(node):
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in params:
            return params[node.id]
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'sqrt'
                and len(node.args) == 1 and not node.keywords):
            return math.sqrt(read(node.args[0]))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -read(node.operand)
        if isinstance(node, ast.BinOp):
            op = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul}.get(type(node.op))
            if op:
                return op(read(node.left), read(node.right))
            if isinstance(node.op, ast.Pow) and read(node.left) == 10:
                exponent = read(node.right)
                require(-300 <= exponent <= 300, 'GF180 corner exponent out of range')
                return 10.0 ** exponent
            if isinstance(node.op, ast.Div):
                denominator = read(node.right)
                require(denominator != 0, f'zero divisor in GF180 expression {text!r}')
                return read(node.left) / denominator
        if isinstance(node, ast.Compare) and len(node.ops) == 1:
            compare = {ast.Eq: operator.eq, ast.Gt: operator.gt, ast.LtE: operator.le}.get(type(node.ops[0]))
            if compare:
                return float(compare(read(node.left), read(node.comparators[0])))
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
            # Consume every operand even when the first one is true.
            predicates = [read(value) for value in node.values]
            return float(any(predicates))
        raise ValueError(f'unsupported GF180 expression {text!r}')

    try:
        value = float(text)
    except ValueError:
        expr = re.sub(r'(?<![\w.])(\d+(?:\.\d+)?)u\b', r'\1e-6', text.strip("'"))
        value = read(ast.parse(expr.replace("||", " or "), mode='eval').body)
    require(math.isfinite(value), f'nonfinite GF180 operand {text!r}')
    return value


def fields(line):
    """Consume every assignment. Quoted expressions may contain spaces."""
    out = {}
    pos = 0
    while pos < len(line):
        part = FIELD.match(line, pos)
        if not part:
            raise ValueError(f'unsupported input near {line[pos:pos+64]!r}')
        key, value = part.groups()
        require(key not in out, f'duplicate field {key}')
        out[key] = value
        pos = part.end()
    return out


FIELD = re.compile(r"(\w+)\s*=\s*('[^']+'|\S+)(?:\s+|$)")


def statements(text):
    parts = []
    for line in text.lower().splitlines():
        line = line.strip()
        if not line or line.startswith('*'):
            continue
        if line.startswith('+'):
            parts.append(line[1:].strip())
        else:
            if parts:
                yield ' '.join(parts)
            parts = [line]
    if parts:
        yield ' '.join(parts)


def wrapper(section, device):
    """Check the layout defaults and the actual D,G,S,B mapping."""
    head, = (s for s in section if s.startswith(f'.subckt {device} '))
    args = fields(head.removeprefix(f'.subckt {device} d g s b '))
    require(all(float(args[k]) == v for k, v in LAYOUT.items()) and
            args['dtemp'] == '0' and args['m'] == args['par'] == '1', f'{device} layout defaults')
    fet, = (s for s in section if s.startswith(f'm0 d g s b {device} '))
    forwarded = fields(fet.removeprefix(f'm0 d g s b {device} '))
    expected = {key: key for key in ('w', 'l', *LAYOUT)}
    if device != 'nmos_6p0_nat':
        expected['delvto'] = "'mis_vth*sw_stat_mismatch'"
    require(forwarded == expected, f'{device} unexpected primitive {fet}')


def source_sections(root):
    """Check the pinned inputs before selecting MOS or passive sections."""
    files(root)
    switches, = statements((root / 'design.ngspice').read_text())
    defaults = fields(switches.removeprefix('.param '))
    require(defaults['sw_stat_global'] == defaults['sw_stat_mismatch'] == '1' and
            defaults['fnoicor'] == '0', 'unexpected GF180 global switches')
    sections = {}
    current = None
    for line in statements((root / 'sm141064.ngspice').read_text()):
        if line.startswith('.lib ') and len(line.split()) == 2:
            current = sections[line.split()[1]] = []
        elif line.startswith('.endl'):
            current = None
        elif current is not None:
            current.append(line)

    return sections, defaults


def cards(root, corner):
    """Read the selected section, preserving declaration order for bin lookup."""
    require(corner in CORNERS, f'unknown GF180 corner {corner!r}, choose from {CORNERS}')
    sections, _ = source_sections(root)
    selected = sections[corner]
    refs = [s.split()[2] for s in selected if s.startswith(".lib 'sm141064.ngspice' ")]
    require(len(refs) == 7 and refs[-2:] == ['noise_corner', 'fets_mm'], 'unexpected library sections')
    params = {'fnoicor': 0, 'sw_stat_global': 0, 'sw_stat_mismatch': 0}
    for line in selected + sections['noise_corner']:
        if line.startswith('.param '):
            for name, expr in fields(line[7:]).items():
                params[name] = number(expr, params)

    out = {}
    for device, section in zip(DEVICES, refs):
        require(section.startswith(device + '_'), f'wrong library {section} for {device}')
        wrapper(sections[section if device == 'nmos_6p0_nat' else 'fets_mm'], device)
        for line in sections[section]:
            if line.startswith('.model') and line.split()[1].startswith(device + '.'):
                _, name, kind, body = line.split(maxsplit=3)
                card = {k: number(expr, params) for k, expr in fields(body).items()}
                require(kind == device[:4] and card['level'] == 54 and card['version'] in (4.5, 4.6),
                        f'wrong model or revision for {name}')
                require(name not in out, f'duplicate card {name}')
                out[name] = card
    expected = [f'{d}.{i}' for d, count in BINS.items() for i in range(count)]
    require(list(out) == expected, f'unexpected card count or order in {corner}')
    return out


def library(root, corner):
    lines = [f'* GF180MCU {REVISION} {corner} sw_stat_global=0 sw_stat_mismatch=0 fnoicor=0']
    lines.extend(f'.bins {device} ngspice47' for device in DEVICES)
    for name, card in cards(root, corner).items():
        body = ' '.join(f'{k}={v!r}' for k, v in card.items())
        lines.append(f'.model {name} {name[:4]} ({body})')
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('fetch', 'inspect', 'library'))
    parser.add_argument('root', type=Path, help='directory containing design.ngspice and sm141064.ngspice')
    parser.add_argument('--corner', choices=CORNERS, default='typical')
    args = parser.parse_args()
    try:
        if args.command == 'fetch':
            files(args.root, fetch=True)
        elif args.command == 'library':
            print(library(args.root, args.corner), end='')
        else:
            for name, fields_ in cards(args.root, args.corner).items():
                print(name, fields_['version'], len(fields_), 'coefficients')
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
