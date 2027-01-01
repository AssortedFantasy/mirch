"""Checked SKY130 BSIM4 libraries for transistor sizing. See SKYFAMILY.md."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

if __package__:
    from . import sky130
else:
    import sky130

require = sky130.require
GROUPS = {
    '1v8': ('nfet_01v8', 'pfet_01v8', 'pfet_01v8_hvt', 'nfet_01v8_lvt', 'pfet_01v8_lvt'),
    'g5v0d10v5': ('nfet_g5v0d10v5', 'pfet_g5v0d10v5'),
    '3v3': ('nfet_03v3_nvt',),
}
DEVICES = sum(GROUPS.values(), ())
CORNERS = ('tt', 'ss', 'ff', 'sf', 'fs')
REPO, REV = sky130.PINS['pr']
SOURCES = {'google/skywater-pdk-libs-' + REPO: REV}
MANIFEST = Path(__file__).with_suffix('.sha256')
INDEX = 'pr/models/sky130.lib.spice'
ALL = 'pr/models/all.spice'
LOD = 'pr/models/parameters/lod.spice'


def _model_path(device, corner):
    if device == 'nfet_03v3_nvt':
        return f'pr/cells/{device}/sky130_fd_pr__{device}.pm3.spice'
    return sky130.process_file(device, corner + '.pm3')


def _paths(devices, corners):
    for key, names, valid in [('device', devices, DEVICES), ('corner', corners, CORNERS)]:
        require(names and len(names) == len(set(names)), f'expected one or more distinct {key}s')
        for name in names:
            require(name in valid, f'unknown SKY130 {key} {name!r}')
    paths = {INDEX, ALL}
    # The original HD pair has no LOD references and remains usable offline.
    if set(devices) - set(sky130.MODELS):
        paths.add(LOD)
    for device in devices:
        paths.add(sky130.process_file(device, 'mismatch.corner'))
        for corner in corners:
            paths.add(sky130.process_file(device, corner + '.corner'))
            paths.add(_model_path(device, corner))
    return sorted(paths)


def _verified(root, fetch, devices, corners):
    """Return only the checked bytes. Never reopen the cache during lowering."""
    return _verified_paths(root, fetch, _paths(devices, corners))


def _verified_paths(root, fetch, paths):
    pins = {}
    for manifest in (sky130.MANIFEST, MANIFEST):
        for line in manifest.read_text().splitlines():
            digest, relative = line.split()
            require(relative not in pins, f'duplicate pin for {relative}')
            pins[relative] = digest

    def verify(relative):
        path = Path(root) / relative
        require(relative in pins, f'missing SHA256 pin for {relative}')
        digest = pins[relative]
        if fetch and not path.exists():
            url = (f'https://raw.githubusercontent.com/google/skywater-pdk-libs-{REPO}/'
                   f'{REV}/{relative.removeprefix("pr/")}')
            with urlopen(url, timeout=45) as response:
                data = response.read()
            require(hashlib.sha256(data).hexdigest() == digest, f'wrong SHA256 for {url}')
            path.parent.mkdir(parents=True, exist_ok=True)
            # Publish complete downloads only. Concurrent runs may share a cache.
            with NamedTemporaryFile(dir=path.parent) as temp:
                temp.write(data)
                temp.flush()
                try:
                    path.hardlink_to(temp.name)
                except FileExistsError:
                    pass
        require(path.is_file(), f'missing {path}. Fetch the requested SKY130 models first.')
        data = path.read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        require(actual == digest, f'wrong SHA256 for {path}: {actual}, expected {digest}')
        return relative, (actual, data)

    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(verify, paths))


def files(root, fetch=False, devices=DEVICES, corners=CORNERS):
    """Verify or populate a cache, returning relative names and SHA256 digests."""
    checked = _verified(root, fetch, tuple(devices), tuple(corners))
    return {name: digest for name, (digest, _) in checked.items()}


# Only the pinned scalar forms. No interpreter and no arbitrary deck evaluation.
# NVT has one shared template with process offsets. Other cards already include
# the corner, with layout offsets read from parameters/lod.spice where present.
_NUMBER = r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?'
_FORM = re.compile(
    rf'\{{({_NUMBER})(?:\+({_NUMBER}))?'
    r'(?:\*(\w+_mult)|\+(\w+_diff(?:_\d+)?)(?:\+(\w+_rotweak))?)?'
    r'(?:\+(\w+_slope_spectre)\*\([^{}]+\))?\}'
)


def _resolve(value, constants, zero):
    if not value.startswith('{'):
        require(math.isfinite(float(value)), f'nonfinite model value {value}')
        return value
    expr = _FORM.fullmatch(value)
    require(expr, f'unsupported SKY130 expression {value}')
    base, residual, multiplier, offset, tweak, slope = expr.groups()
    require(not slope or slope in zero, f'nonzero or missing mismatch variable {slope}')
    x = float(base) + float(residual or 0)
    for key in (multiplier, offset, tweak):
        if key:
            require(key in constants, f'unresolved parameter {key} in {value}')
            x = x * constants[key] if key == multiplier else x + constants[key]
    require(math.isfinite(x), f'nonfinite model expression {value}')
    return repr(x)


def _family(tag, text, constants):
    before, end, after = text.partition('\n.ends')
    require(end and after.splitlines()[0].strip() == tag, f'expected one wrapper for {tag}')
    header, *cards = before.split('\n.model ')
    require(cards and f'.subckt  {tag} d g s b\n' in header and
            f'm{tag} d g s b {tag}__model ' in header, f'unexpected wrapper for {tag}')
    zero = {name for name, x in re.findall(r'^\.param (\w+_slope_spectre)\s*=\s*(\S+)', header, re.M)
            if float(x) == 0}
    # Keep source order. ngspice considers the last qualifying card first.
    yield f'.bins {tag} ngspice47'
    kind = tag.removeprefix('sky130_fd_pr__')[0] + 'mos'
    for index, card in enumerate(cards):
        title, _, body = card.partition('\n')
        name = f'{tag}.{index}'
        require(title.split() == [f'{tag}__model.{index}', kind], f'unexpected bin {title}')
        fields = {key: _resolve(value, constants, zero)
                  for key, value in sky130.properties(body).items()}
        require(float(fields['level']) == 54 and fields['version'] == '4.5', f'wrong model {name}')
        fields['level'] = '54'
        yield sky130.Card(name, kind, fields).render(name)


def library(root, corner, devices=DEVICES):
    """Build SI M-device families for one corner from a verified local cache."""
    devices = tuple(devices)
    checked = _verified(root, False, devices, (corner,))
    sources = {path: data.decode() for path, (_, data) in checked.items()}
    section = sources[INDEX].split('.lib ' + corner + '\n', 1)[1].split('.endl', 1)[0]
    require('.include "all.spice"' in section and '.option scale=1.0u' in sources[ALL],
            'unexpected SKY130 geometry scale')
    lod = {}
    if LOD in sources:
        require('.include "parameters/lod.spice"' in sources[ALL], 'missing LOD include')
        lod = {k: float(v) for k, v in re.findall(r'^\+ (\w+) = (\S+)', sources[LOD], re.M)}

    result = [f'* SKY130 {corner} {REV} - resolved BSIM4v5 cards for Mirch, SI geometry',
              '* Copyright 2020 The SkyWater PDK Authors. Apache-2.0',
              '* https://www.apache.org/licenses/LICENSE-2.0',
              '* Wrapper defaults: ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1']
    for device in devices:
        tag = 'sky130_fd_pr__' + device
        entry = sky130.process_file(device, corner + '.corner')
        for item in (entry, sky130.process_file(device, 'mismatch.corner')):
            require(f'.include "../{item[3:]}"' in section, f'missing include {item}')
        model = _model_path(device, corner)
        require(f'.include "{Path(model).name}"' in sources[entry], f'missing include {model}')
        constants = lod.copy()
        if device == 'nfet_03v3_nvt':
            constants.update({k: float(v) for k, v in
                              re.findall(r'^\+ (\w+) = (\S+)', sources[entry], re.M)})
            tweak = tag + '__dlc_rotweak'
            require(f'+ {tweak} = hv_dlc_rotweak\n' in sources[ALL], f'missing {tweak}')
            constants[tweak] = float(re.search(r'^\+ hv_dlc_rotweak = (\S+)', sources[ALL], re.M)[1])
        result.extend(_family(tag, sources[model], constants))
    return '\n'.join(result) + '\n'


# The distributed standalone diode cards use a numeric AREA in square
# microns and PJ in microns. Map the *whole law* to SI, including the knee,
# breakdown current and the inverse area dependence of the series contact.
JUNCTIONS = ("pw2nd_05v5", "pd2nw_05v5", "pd2nw_05v5_hvt", "pw2nd_11v0",
             "pd2nw_11v0", "pw2nd_05v5_nvt", "pw2nd_05v5_lvt", "pd2nw_05v5_lvt")
_SCALE = dict(area=1e-12, cj=1e12, cjsw=1e6, js=1e12, jsw=1e6, rs=1e-12,
              ik=1e12, ikr=1e12, ibv=1e12)


def junctions(root, corner, fetch=False, *, substrate=False):
    """Return original and SI model libraries, plus the verified input digests."""
    require(corner in CORNERS, f"unknown SKY130 junction corner {corner}")
    cards = [f"pr/cells/diode_{name}/sky130_fd_pr__diode_{name}.model.spice" for name in JUNCTIONS]
    models = ["sky130_fd_pr__diode_"+name for name in JUNCTIONS]
    if substrate:
        models.append("sky130_fd_pr__model__parasitic__diode_ps2nw")
        cards.append("pr/models/parasitics/"+models[-1]+".model.spice")
    nonfet = f"pr/models/corners/{corner}/nonfet.spice"
    entries = [sky130.process_file(name, corner+".corner") for name in
               ("nfet_05v0_nvt", "pfet_01v8", "nfet_g5v0d10v5", "pfet_g5v0d10v5",
                "nfet_01v8_lvt", "pfet_01v8_lvt")]
    checked = _verified_paths(root, fetch, [INDEX, ALL, *cards, nonfet, *entries])
    sources = {path: data.decode() for path, (_, data) in checked.items()}
    section = sources[INDEX].split(".lib "+corner+"\n", 1)[1].split(".endl", 1)[0]
    require(f'.include "{nonfet.removeprefix("pr/models/")}"' in section and '.include "all.spice"' in section,
            f"missing SKY130 {corner} corner files")
    params = {}
    for entry in [nonfet, *entries]:
        if entry != nonfet:
            require(f'.include "../{entry[3:]}"' in section, f"missing {entry}")
        for name, value in re.findall(r'^\+ (\w+_mult) = (\S+)', sources[entry], re.M):
            if name.endswith("junction_mult"):
                require(name not in params and math.isfinite(float(value)), f"invalid {name}")
                params[name] = value
    original = []
    si = [f"* SKY130 {REV} {corner} junctions converted to SI",
          "* Copyright 2020 The SkyWater PDK Authors. Apache-2.0",
          "* https://www.apache.org/licenses/LICENSE-2.0"]
    for name, path in zip(models, cards, strict=True):
        relative = path.removeprefix("pr/models/") if path.startswith("pr/models/") else "../"+path[3:]
        require(f'.include "{relative}"' in sources[ALL], f"missing {path}")
        original.append(sources[path])
        model = f".model {name} d"
        require(model in sources[path].splitlines(), f"unexpected model name in {path}")
        si.append(model)
        found = set()
        for key, expr in re.findall(r'^\+ (\w+) = ([^$\n]+)', sources[path], re.M):
            # Pinned forms are literals, quotients, and a product of two
            # constants and a corner multiplier. No deck evaluation here.
            terms = expr.strip().strip("'").split("*")
            if len(terms) == 3 and terms[2] in params:
                value = float(terms[0])*float(terms[1])*float(params[terms[2]])
            else:
                parts = terms[0].split("/")
                require(len(terms) == 1 and len(parts) <= 2, f"unknown expression {expr}")
                value = float(parts[0]) / (float(parts[1]) if len(parts)==2 else 1)
            require(key not in found and math.isfinite(value), f"invalid {key}")
            found.add(key)
            si.append(f"+ {key}={value*_SCALE.get(key, 1)}")
        require(set(_SCALE) <= found and len(found) == sources[path].count("\n+"),
                f"incomplete SKY130 junction {path}")
    raw = [f".param {k}={v}" for k, v in params.items()] + original
    return "\n".join(raw)+"\n", "\n".join(si)+"\n", {k: v[0] for k, v in checked.items()}
