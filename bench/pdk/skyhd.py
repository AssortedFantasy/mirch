"""Read the MOS schematics in the pinned SKY130 high-density cell library."""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import re
import tarfile
from tempfile import TemporaryDirectory

from bench.pdk.sky130 import MODELS, PINS, require

LIB, REV = PINS['hd']
REPO = 'google/skywater-pdk-libs-' + LIB
ARCHIVE = 'c613384ff89ea065c0d91e31db223471d7d70e546f6972c3b96f2abb8e7a8faf'
LICENSE = 'cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30'
# sha256sum of the sorted sha256sum listing, paths relative to the upstream root.
NETLISTS = '19a5e6349e356b1df23431556b315edbaac1302784deb58241ead05ffdde3117'
COUNT = 437
PREFIX = LIB + '__'
DEVICES = {'sky130_fd_pr__' + device for device in MODELS}
UNSUPPORTED = {'diode_2': 'diode wrapper', 'conb_1': 'short wrapper', 'macro_sparecell': 'depends on conb_1'}


def download(root):
    from tools.pdk_module import ensure
    root.mkdir(parents=True, exist_ok=True)
    url = f'https://codeload.github.com/{REPO}/tar.gz/{REV}'
    with TemporaryDirectory(dir=root) as temp:
        archive = Path(temp)/'hd.tgz'
        ensure(archive, ARCHIVE, url, True)
        # No extractall. Consume only the known regular files under cells/.
        with tarfile.open(archive, 'r:gz') as stream:
            for entry in stream:
                path = entry.name.partition('/')[2]
                if path != 'LICENSE' and not re.fullmatch(r'cells/\w+/\w+\.spice', path):
                    continue
                require(entry.isfile(), f'unexpected archive entry {entry.name}')
                dest = root/path
                if dest.exists():
                    continue
                dest.parent.mkdir(exist_ok=True, parents=True)
                with dest.open('xb') as output:
                    output.write(stream.extractfile(entry).read())


def sources(cache, fetch=False):
    root = cache/'hd'
    if fetch and (not (root/'LICENSE').is_file() or len(list(root.glob('cells/*/*.spice'))) < COUNT):
        download(root)
    paths = sorted(root.glob('cells/*/*.spice'))
    require(len(paths) == COUNT and (root/'LICENSE').is_file(),
            f'expected {COUNT} SKY130 HD schematics and LICENSE in {root}. Use pdk cells with --fetch.')
    license_bytes = (root/'LICENSE').read_bytes()
    require(sha256(license_bytes).hexdigest() == LICENSE, f'wrong SHA256 for {root/"LICENSE"}')
    files = {str(path.relative_to(root)): path.read_bytes() for path in paths}
    listing = ''.join(f'{sha256(data).hexdigest()}  {path}\n' for path, data in files.items())
    require(sha256(listing.encode()).hexdigest() == NETLISTS,
            f'expected unmodified SKY130 HD schematics from {REV} in {root}')
    return license_bytes, files


def dimension(field, key):
    # In this release 650000u is 0.65 before the 1 µm global geometry scale.
    match = re.fullmatch(key + r'=(\d+(?:\.\d+)?(?:e[+-]?\d+)?)u', field)
    require(match, f'expected {key} with u suffix, got {field}')
    nm = Decimal(match[1]) / 1000
    require(nm > 0 and nm.is_finite(), f'bad dimension {field}')
    return f'{nm:f}nm'


def parse(files):
    """Preserve D G S B orientation, including local bodies in level shifters."""
    bodies, ports, excluded = {}, {}, {}
    for path, data in files.items():
        name = path.split('/')[-1].removesuffix('.spice')
        key = name.removeprefix(PREFIX)
        lines = [line.strip() for line in data.decode('ascii').replace('\n+', ' ').splitlines()
                 if line.strip() and not line.startswith('*')]
        header = lines[0].split()
        require(header[:2] == ['.subckt', name] and key != name and name not in bodies
                and lines[-1] == '.ends', f'bad HD cell definition {name}')
        if len(lines) == 2:
            excluded[key] = 'no electrical devices'
            continue
        if key in UNSUPPORTED:
            excluded[key] = UNSUPPORTED[key]
            continue
        for line in lines[1:-1]:
            fields = line.split()
            require(len(fields) == 8 and re.fullmatch('X[0-9]+', fields[0])
                    and fields[5] in DEVICES, f'unexpected HD device {line}')
        # Keep X0 as a path back to the source, even though the exported
        # primitive is now a single MOS with its wrapper parameters bound.
        bodies[name] = lines
        ports[name] = header[2:]
    return bodies, ports, excluded
