"""Read the pinned ASAP7 7.5-track schematic and extracted cell libraries."""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen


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


def blocks(bodies, cell):
    """Retain every dependency of one cell in the extracted call order."""
    deps = [row.split()[-1] for row in bodies[cell] if row[0].lower() == 'x']
    require(all(dep.startswith('PM_' + cell + '%') for dep in deps), f'foreign call in {cell}')
    return [*deps, cell]
