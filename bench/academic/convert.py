"""Convert pinned FreePDK45 and PTM bulk cards to ngspice 47's BSIM4v5 interpretation."""
import argparse
from decimal import Decimal
from hashlib import sha256
import json
import re
from pathlib import Path

# Public files linked from https://mec.umn.edu/ptm/ (bulk CMOS).
PTM = {
    '22HP': '1rXi_b-YINlmufzJa-VWFiyihG41ANKYy',
    '22LP': '1YH7vUTEpGnez_R603BfGvVXIxSXaaHoI',
    '32HP': '1Wr835xhQDQwXfHIA1k1_fPD1z3af1iAr',
    '32LP': '1irl52pj95lruVrSEXkKPgQxvjTDH9uJQ',
    '45HP': '1H5eUrlxDpi2Sdmf5W9rCsjBRjttYPFZs',
    '45LP': '1l_4DKHzqwFFLugqTWzVWdWruB7eJL4mK',
    '65': '1S7-gVqEXho0P1nFpuDIlt_7ute53ijOF',
    '90': '1qkWkbQVJEHE7Pppm9Mm7QXBS85SYC8Mh',
    '130': '1y3P3xDfxtQktcMQUb23-zrh7RVxu3MAE',
}
MIRROR = 'baichen318/FreePDK45/a75cb116a3efd1d3ae05b695285452e6ffbc7ca5'
BASE = 'FreePDK45/ncsu_basekit/models/hspice/tran_models'
NOTICE = 'FreePDK45/README.txt'
FREE = ('freepdk45-nom', 'freepdk45-ff', 'freepdk45-ss')
KITS = FREE + tuple('ptm-' + name for name in PTM)
FLAVORS = ('vtg', 'vtl', 'vth', 'thkox')
HASHES = {path: digest for digest, path in
          (line.split() for line in Path(__file__).with_name('files.sha256').read_text().splitlines())}
MAPPING = 'ngspice 47 compatibility. BSIM4 version=4.0 interpreted by BSIM4v5 (4.5.0).'


def require(value, reason):
    if not value:
        raise ValueError(reason)


def inputs(kit):
    require(kit in KITS, f'unknown academic model set {kit!r}')
    key = kit.split('-')[1]
    if kit in FREE:
        return [NOTICE] + [f'{BASE}/models_{key}/{kind}_{flavor.upper()}.inc'
                           for flavor in FLAVORS for kind in ('NMOS', 'PMOS')]
    return [f'{key}.pm']


def url(name):
    if name.startswith('FreePDK45/'):
        return f'https://raw.githubusercontent.com/{MIRROR}/{name}'
    return f'https://drive.usercontent.google.com/download?id={PTM[Path(name).stem]}&export=download'


def verified(root, name, fetch):
    path = root / name
    if fetch and not path.is_file():
        from urllib.request import urlopen
        with urlopen(url(name), timeout=45) as response:
            data = response.read()
        require(sha256(data).hexdigest() == HASHES[name], f'wrong SHA256 for {url(name)}')
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as out:
            out.write(data)
    require(path.is_file(), f'missing {path}. Use --fetch or supply the unmodified source file.')
    data = path.read_bytes()
    require(sha256(data).hexdigest() == HASHES[name], f'wrong SHA256 for {path}')
    return data.decode('ascii')


def read_cards(source, cards, repeated):
    """Consume each assignment in order. Only three known repeated keys can use the last value."""
    fields = None
    for line in source.lower().splitlines():
        if line.startswith('*') or not line.strip():
            continue
        if line.startswith('.model '):
            _, name, kind, line = line.split(maxsplit=3)
            require(name not in cards and kind in ('nmos', 'pmos') and name.startswith(kind), name)
            fields = cards[name] = {}
        elif fields is not None and line.startswith('+'):
            line = line[1:]
        else:
            raise ValueError(f'unsupported academic card syntax {line!r}')
        for item in re.sub(r'\s*=\s*', '=', line).split():
            key, _, literal = item.partition('=')
            require(key.isidentifier() and re.fullmatch(r'[+-]?\d*\.?\d+(?:e[+-]?\d+)?', literal),
                    f'unsupported {name} assignment {item}')
            if key in fields:
                allowed = {'nmos_vth': 'u0', 'pmos_vtg': 'toxref', 'pmos_vtl': 'toxref'}
                require(allowed.get(name) == key and name not in repeated, f'duplicate {name} {key}')
                repeated[name] = dict(field=key, first=fields[key], last=literal)
            fields[key] = literal


def ngspice47(root, kit, fetch=False):
    names = inputs(kit)
    header = [f'* {kit}. {MAPPING}', '* Conversion for local use with Mirch.']
    cards, repeated = {}, {}
    if kit not in FREE:
        header += ['* Predictive Technology Model. https://mec.umn.edu/ptm/ (formerly http://ptm.asu.edu/)',
                   '* W. Zhao and Y. Cao, IEEE Trans. Electron Devices 53(11), 2816-2823, 2006.',
                   '* Y. Cao, Predictive Technology Model for Robust Nanoelectronic Design, 2011.']
    for name in names:
        source = verified(root, name, fetch)
        if name == NOTICE:
            header += ['* ' + line.rstrip() for line in source.splitlines()[:25]]
        else:
            read_cards(source, cards, repeated)
    expected = {Path(n).stem.lower() for n in names if n != NOTICE} if kit in FREE else {'nmos', 'pmos'}
    require(set(cards) == expected, f'unexpected models in {kit}')
    for name, record in repeated.items():
        header.append(f"* {name} {record['field']} repeated. First {record['first']}, using last {record['last']}.")
    for name, fields in cards.items():
        require(fields['level'] == '54' and fields['version'] == '4.0', f'unexpected BSIM revision for {name}')
        # ngspice compares in binary64 and may warn about redundant DTOX. Verify
        # the source decimals satisfy its equation before accepting this warning.
        require(Decimal(fields['toxe']) == Decimal(fields['toxp']) + Decimal(fields['dtox']),
                f'inconsistent oxide thickness in {name}')
        fields['version'] = '4.5'
        body = ' '.join(f'{k}={v}' for k, v in fields.items())
        header.append(f'.model {name} {name[:4]} ({body})')
    text = '\n'.join(header) + '\n'
    info = dict(kit=kit, mapping=MAPPING, repeated=repeated,
                inputs={n: dict(sha256=HASHES[n], url=url(n)) for n in names},
                models={n: len(f) for n, f in cards.items()}, library_sha256=sha256(text.encode()).hexdigest())
    return text, info


def geometry(kit, flavor):
    if kit in FREE:
        require(flavor in FLAVORS, f'unknown FreePDK45 device {flavor}')
        return (3.3, 180, 1000) if flavor == 'thkox' else (1.0, 45, 200)
    name = kit.split('-')[1]
    rails = {'22HP': .8, '22LP': .95, '32HP': .9, '32LP': 1.0, '45HP': 1.0, '45LP': 1.1,
             '65': 1.0, '90': 1.2, '130': 1.3}
    return rails[name], int(re.match(r'\d+', name)[0]), 200


class Compatible:
    """Expose one process at a time. PTM nodes have different design geometries."""
    def __init__(self, kit):
        self.free = kit in FREE
        self.variants = ({k.split('-')[1]: k for k in FREE} if self.free else {'nom': kit})
        self.CORNERS = tuple(self.variants)
        self.DEVICES = tuple(kind + prefix for kind in ('nmos', 'pmos')
                             for prefix in (['_'+f for f in FLAVORS] if self.free else ['']))
        self.SOURCES = ({'FreePDK45': MIRROR} if self.free else {kit: url(inputs(kit)[0])})

    def read(self, root, selection, fetch):
        libraries, hashes, reports = {}, {}, []
        for section in selection:
            text, report = ngspice47(root, self.variants[section], fetch)
            hashes.update({name: meta['sha256'] for name, meta in report['inputs'].items()})
            libraries[section] = text
            reports.append(report)
        return libraries, hashes, reports


def inverter(kit, flavor):
    vdd, length, width = geometry(kit, flavor)
    suffix = '_' + flavor if kit in FREE else ''
    return [f'Vdd p 0 {vdd}', f'Vin x 0 pwl(0 0 100p 0 150p {vdd} 1n {vdd} 1050p 0 2n 0)',
            f'Mn y x 0 0 nmos{suffix} w={width}n l={length}n',
            f'Mp y x p p pmos{suffix} w={width*2}n l={length}n', 'Cload y 0 5f']


def example(kit, flavor):
    vdd, _, _ = geometry(kit, flavor)
    return '\n'.join([f'* {kit}. {MAPPING}', '.include process.inc', '.temp 27', *inverter(kit, flavor),
                      '.tran to=2n maxstep=2p rtol=1e-4 atol=1e-6',
                      f'.measure falling v(y) level={vdd/2} fall=1',
                      f'.measure rising v(y) level={vdd/2} rise=1',
                      '.measure charge i(Vdd) integral', '.end', ''])


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument('kit', choices=KITS)
    p.add_argument('root', type=Path, help='cache or parent of the original FreePDK45 directory')
    p.add_argument('--fetch', action='store_true', help='download missing files from the public sources')
    p.add_argument('--ngspice47', metavar='NEW_DIR', type=Path,
                   help='explicitly reinterpret version 4.0 as BSIM4v5 and keep the last repeated value')
    args = p.parse_args()
    try:
        if args.ngspice47 is None:
            for name in inputs(args.kit):
                verified(args.root, name, args.fetch)
            return
        library, report = ngspice47(args.root, args.kit, args.fetch)
        target = args.ngspice47
        target.mkdir(parents=True)
        (target / 'process.inc').write_text(library)
        (target / 'conversion.json').write_text(json.dumps(report, indent=2) + '\n')
        for flavor in FLAVORS if args.kit in FREE else ('',):
            name = f'inverter-{flavor}.cir' if flavor else 'inverter.cir'
            (target / name).write_text(example(args.kit, flavor))
        print(f'{MAPPING} See {target}/conversion.json for sources and repeated fields.')
    except (ValueError, OSError) as e:
        p.error(str(e))


if __name__ == '__main__':
    main()
