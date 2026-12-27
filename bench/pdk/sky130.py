"""Fetch, verify and lower two pinned SKY130 HD cell netlists.

This deliberately narrow reader consumes only the files in files.sha256.
Resolved model coefficients and third-party files stay in the chosen cache.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re

PINS = {
    'pr': ('sky130_fd_pr', 'f62031a1be9aefe902d6d54cddd6f59b57627436'),
    'hd': ('sky130_fd_sc_hd', 'ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1'),
}
MANIFEST = Path(__file__).with_name('files.sha256')
MODELS = ('nfet_01v8', 'pfet_01v8_hvt')
CELLS = ('inv', 'nand2')
CORNERS = ('tt', 'ss', 'ff')


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def files(root, fetch=False):
    def check(line):
        digest, relative = line.split()
        path = root / relative
        if not path.is_file() and fetch:
            area, name = relative.split('/', 1)
            repo, ref = PINS[area]
            url = f'https://raw.githubusercontent.com/google/skywater-pdk-libs-{repo}/{ref}/{name}'
            from urllib.request import urlopen
            with urlopen(url, timeout=45) as response:
                content = response.read()
            require(hashlib.sha256(content).hexdigest() == digest, f'unexpected SHA256 for {url}')
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open('xb') as output:
                output.write(content)
        if not path.is_file():
            raise ValueError(f'missing {path}. Run python3 bench/pdk/sky130.py fetch {root}')
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        require(actual == digest, f'wrong SHA256 for {path}: {actual}, expected {digest}')
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(check, MANIFEST.read_text().splitlines()))


def cell_file(cell, suffix='.spice'):
    return f'hd/cells/{cell}/sky130_fd_sc_hd__{cell}_1{suffix}'


def process_file(device, suffix):
    return f'pr/cells/{device}/sky130_fd_pr__{device}__{suffix}.spice'


def properties(text):
    """Parse the whitespace-separated parameter syntax of these specific cards."""
    fields = {}
    for part in text.splitlines():
        if part.startswith('*') or not part.strip():
            continue
        require(part.startswith('+'), f'unsupported model line {part!r}')
        line = part[1:].strip()
        while line:
            m = re.match(r'(\w+)\s*=\s*(\S+)(?:\s+|$)', line)
            require(m, f'invalid coefficient {line!r}')
            key, value = m.groups()
            require(key not in fields, f'duplicate coefficient {key}')
            fields[key] = value
            line = line[m.end():]
    return fields


def parse_card(text, w, length, strict):
    """Mirror ngspice 47 inpgmod.c's endpoint tolerance and model-list order."""
    def inside(x, low, high):
        if strict:
            return low <= x < high
        return low < x < high or abs(x-low) < 1e-9 or abs(x-high) < 1e-9

    matches = []
    # The pinned card files have one wrapper per file. Splitting on
    # complete directive prefixes avoids a regex lookahead at every byte.
    header, *cards = text.partition('\n.ends')[0].split('\n.model ')
    for card in cards:
        title, _, body = card.partition('\n')
        name, kind = title.split()
        sizes = re.search(r'^\+ lmin = (\S+) lmax = (\S+) wmin = (\S+) wmax = (\S+)', body, re.M)
        require(sizes, f'missing geometry for {name}')
        lmin, lmax, wmin, wmax = map(float, sizes.groups())
        if inside(length, lmin, lmax) and inside(w, wmin, wmax):
            matches.append((name, kind, body))
    require(matches, f'no matching bin for {w=} {length=}')
    name, kind, body = matches[-1]
    params = properties(body)

    # The local statistical slope variables are all explicitly zero in
    # these cards. Never evaluate a deck expression as executable code.
    zero = {key for key, v in re.findall(r'^\.param (\w+_slope_spectre)\s*=\s*(\S+)', header, re.M)
            if float(v) == 0}
    for key, value in params.items():
        if value.startswith('{'):
            m = re.fullmatch(r'\{([0-9.eE+-]+)\+(\w+_slope_spectre)\*\(([^{}]+)\)\}', value)
            require(m and m[2] in zero, f'unsupported model expression {name} {key}={value}')
            value = m[1]
        float(value)
        params[key] = value
    require(float(params['level']) == 54 and params['version'] == '4.5', f'wrong model {name}')
    params['level'] = '54'
    return Card(name, kind, params)


@dataclass(frozen=True)
class Card:
    name: str
    kind: str
    fields: dict

    def render(self, tag):
        values = ' '.join(f'{k}={v}' for k, v in self.fields.items())
        return f'.model {tag} {self.kind} ({values})'


@dataclass(frozen=True)
class Fet:
    name: str
    pins: tuple
    tag: str
    width: str
    length: str

    def render(self, nodes, scope=''):
        pins = ' '.join(nodes.get(x, scope+x) for x in self.pins)
        return (f'M{scope}{self.name} {pins} {self.tag} w={self.width} l={self.length} '
                'ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 nrd=0 nrs=0 nf=1')


class PDK:
    def __init__(self, root, strict=False):
        self.root = root.resolve()
        files(root)
        self.common = json.loads((root / 'hd/timing/sky130_fd_sc_hd__common.lib.json').read_text())
        self.verify_units()
        library = (root / 'pr/models/sky130.lib.spice').read_text()
        scale = (root / 'pr/models/all.spice').read_text()
        require('.option scale=1.0u' in scale, 'expected a 1 µm process geometry scale')
        self.cards = {}
        self.widths = {'n': '650n', 'p': '1u'}
        self.devices = {}
        for cell in CELLS:
            text = (root / cell_file(cell)).read_text()
            expected = ('A B ' if cell == 'nand2' else 'A ') + 'VGND VNB VPB VPWR Y'
            require(f'.subckt sky130_fd_sc_hd__{cell}_1 {expected}\n' in text, f'bad ports for {cell}')
            self.devices[cell] = []
            for line in text.splitlines():
                if not line.startswith('X'):
                    continue
                name, d, g, s, b, device, w, l = line.split()
                tag = 'n' if device.endswith(MODELS[0]) else 'p'
                require(device == 'sky130_fd_pr__'+MODELS[tag == 'p'], device)
                # 650000u is 0.65 before the global micrometre scale.
                require(w == ('w=650000u' if tag == 'n' else 'w=1e+06u') and l == 'l=150000u', line)
                require(b == ('VNB' if tag == 'n' else 'VPB'), line)
                self.devices[cell].append(Fet(name[1:], (d, g, s, b), tag, self.widths[tag], '150n'))
            require(len(self.devices[cell]) == (2 if cell == 'inv' else 4), cell)
        for corner in CORNERS:
            section = library.split('.lib '+corner+'\n', 1)[1].split('.endl', 1)[0]
            require('.include "all.spice"' in section, corner)
            for tag, device, width in zip('np', MODELS, (650e-9, 1e-6)):
                entry = process_file(device, corner+'.corner')
                model = process_file(device, corner+'.pm3')
                for item in (entry, process_file(device, 'mismatch.corner')):
                    require(f'.include "../{item[3:]}"' in section, f'missing include {item}')
                require(f'.include "{Path(model).name}"' in (root/entry).read_text(), model)
                self.cards[corner, tag] = parse_card((root/model).read_text(), width, 150e-9, strict)

    def verify_units(self):
        d = self.common
        require(d['time_unit'] == '1ns' and d['voltage_unit'] == '1V' and
                d['comp_attribute,capacitive_load_unit'] == [1, 'pf'], 'unexpected Liberty units')
        for edge in ('rise', 'fall'):
            for field, value in (('input_threshold_pct_', 50), ('output_threshold_pct_', 50),
                                 ('slew_lower_threshold_pct_', 20), ('slew_upper_threshold_pct_', 80)):
                require(d[field+edge] == value, f'unexpected Liberty threshold {field}{edge}')

    def arc(self, cell, pin):
        filename = cell_file(cell, '__tt_025C_1v80.lib.json')
        arcs = json.loads((self.root/filename).read_text())['pin,Y']['timing']
        if isinstance(arcs, dict):
            arcs = [arcs]
        arc, = [a for a in arcs if a['related_pin'] == pin]
        require(arc['timing_sense'] == 'negative_unate', f'wrong arc polarity {cell} {pin}')
        return arc

    def library(self, corner, tags='np'):
        return [self.cards[corner, tag].render(tag) for tag in tags]

    def raw(self, cell, corner):
        files = [process_file(d, suff) for suff in (corner+'.corner', 'mismatch.corner') for d in MODELS]
        if cell:
            files.append(cell_file(cell))
        require('"' not in str(self.root), 'raw include path contains a quote')
        return ['.option scale=1u'] + [f'.include "{self.root/p}"' for p in files]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('fetch', 'check', 'inspect'))
    parser.add_argument('root', type=Path, help='cache outside version control')
    args = parser.parse_args()
    try:
        if args.command == 'fetch':
            files(args.root, fetch=True)
        pdk = PDK(args.root)
        if args.command == 'inspect':
            for (corner, tag), card in pdk.cards.items():
                print(corner, tag, card.name, card.kind, len(card.fields), 'coefficients')
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
