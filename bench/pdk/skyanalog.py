"""Resolve the pinned SKY130 analog and interconnect devices in SI units."""
import re
from pathlib import Path

from . import skyfamily as sky

require = sky.require
RC = {
    'tt': ('typical','typical','typical'),
    'll': ('low','low','fast_70p'),
    'hh': ('high','high','slow_70p'),
    'hl': ('high','low','fast'),
    'lh': ('low','high','slow'),
}
CORNERS = (*sky.CORNERS, *(c for c in RC if c != 'tt'))
BASE = 'pr/models/'
LIBRARY = BASE+'sky130_fd_pr__model__r+c.model.spice'
POLY = BASE+'r+c.mrp1monte.spice'
MIM = BASE+'capacitors/sky130_fd_pr__model__cap_mim.model.spice'
PNP = 'sky130_fd_pr__pnp_05v5_W0p68L0p68'
BIPOLAR = f'pr/cells/pnp_05v5/{PNP}.model.spice'
MIM_CELLS = [f'pr/cells/cap_mim_m3/sky130_fd_pr__cap_mim_m3_{i}.model.spice' for i in (1,2)]
DIFF = [f'pr/cells/res_generic_{pol}/sky130_fd_pr__res_generic_{pol}.model.spice' for pol in ('nd','pd')]
SCALAR = re.compile(rf'\b(\w+)\s*=\s*({sky._NUMBER})(u)?(?=\s|$)')


def transistor_corner(section):
    require(section in CORNERS, f'unknown analog section {section}')
    return section if section in sky.CORNERS else 'tt'


def paths(section):
    active = transistor_corner(section)
    res, cap, stack = RC.get(section,RC['tt'])
    entry = BASE+f'r+c/res_{res}__cap_{cap}'
    main, linear = entry+'.spice', entry+'__lin.spice'
    table = BASE+f'parameters/{stack}.spice'
    nonfet = BASE+f'corners/{active}/nonfet.spice'
    return (nonfet,main,linear,table,sky.INDEX,sky.ALL,LIBRARY,POLY,MIM,BIPOLAR,*MIM_CELLS,*DIFF)


def sources(root, section, fetch):
    files = paths(section)
    nonfet,main,linear,table = files[:4]
    active = transistor_corner(section)
    checked = sky._verified_paths(root,fetch,files)
    text = {path: data.decode() for path, (_,data) in checked.items()}

    def includes(body):
        return re.findall(r'^\.include "([^"]+)"',body,re.M)

    def declared(key):
        return includes(text[sky.INDEX].split('.lib '+key+'\n',1)[1].split('.endl',1)[0])

    declarations = declared(section)
    # LL/HH/HL/LH are the foundry's own alternatives at TT devices.
    def fixed(paths):
        return [s for s in paths if not s.startswith('r+c/')]

    require(fixed(declarations)==fixed(declared(active)), f'{section} device includes changed')
    require(all(p.removeprefix(BASE) in declarations for p in (main,linear,nonfet,sky.ALL)),
            f'{section} missing SKY130 corner input')
    require(includes(text[main]) == ['../'+p.removeprefix(BASE) for p in (LIBRARY,table)],
            'unexpected R+C dependencies')
    require('r+c.mrp1monte.spice' in includes(text[LIBRARY]),'missing poly wrapper')
    for parent,children,prefix in ((sky.ALL,[BIPOLAR],'../'),(MIM,MIM_CELLS,'../../'),(LIBRARY,DIFF,'../')):
        require(all(prefix+p[3:] in includes(text[parent]) for p in children),f'{parent} missing cell')
    require(MIM.removeprefix(BASE) in includes(text[sky.ALL]),'missing MIM library')
    params = {}
    for path in (nonfet,main,linear,LIBRARY,table):
        for line in text[path].splitlines():
            if not line.startswith(('.param','+')):
                continue
            for key,number,suffix in SCALAR.findall(line.partition('$')[0]):
                require(key not in params, f'duplicate parameter {key}')
                params[key] = float(number)*(1e-6 if suffix else 1.)
    return text, params, {k: v[0] for k,v in checked.items()}


def interconnect(source, p):
    # Named R and C models already expect SI L and W after SPICE's
    # global geometry scale. Resolve only their literal parameter forms.
    def constant(m):
        expr = m[1].strip('"')
        if expr in p:
            return str(p[expr])
        require(re.fullmatch(r'(-\w+/2)+',expr),f'unsupported width correction {expr}')
        return str(-sum(p[key] for key in re.findall(r'-(\w+)/2',expr))/2)

    cards = [re.sub(r'\{([^{}]+)\}',constant,line)
             for line in source.splitlines() if line.startswith('.model ')]
    require(len(cards)==64 and len({s.split()[1] for s in cards})==len(cards),'unexpected R+C library')
    return cards


def pnp(source, params):
    # The mismatch corrections are proportional to zero slope on the
    # supplied card. Check both before evaluating the three corner terms.
    for key in ('bf','is'):
        require(f'.param {PNP}__{key}_slope = 0.0' in source,'nonzero PNP mismatch')
    header = f'.model {PNP}__model pnp '
    require(header in source and f'q{PNP} c b e s {PNP}__model' in source,'PNP topology')

    def product(m):
        base,scale,parameter,offset = m.groups()
        require(not offset or offset in (PNP+'__is_mm',PNP+'__bf_mm'),'unknown PNP mismatch')
        return str(float(base)*float(scale or 1)*params[parameter])

    body = source.split(header)[1].split('.ends')[0].strip()
    body,n = re.subn(rf"'({sky._NUMBER})\*(?:({sky._NUMBER})\*)?(\w+)(?:\+(\w+))?'",product,body)
    require(n==3 and "'" not in body,'unexpected PNP expression')
    return [header+body, f'.subckt {PNP} c b e s', f'Q1 c b e s {PNP}__model', f'.ends {PNP}']


def devices(text, p):
    lines = interconnect(text[LIBRARY],p)
    lines.extend(pnp(text[BIPOLAR],p))
    # With zero mismatch and no additive resistance the poly body is
    # a sheet. DW is the loss at *one* edge in the SPICE resistor law.
    name = 'sky130_fd_pr__res_generic_po'
    require(f'.param {name}__slope = 0.0' in text[POLY],'nonzero poly mismatch')
    narrow = -(p['poly_dw']+p['tol_poly'])/2
    lines.extend([f'.model {name} r rsh={p["rp1"]} dw={narrow} tnom=30 '
                  f'tc1={p["tc1rsgpu"]} tc2={p["tc2rsgpu"]}',
                  f'.subckt {name} r0 r1 w=1u l=0',
                  f'R0 r0 r1 {name} w={{w}} l={{l}}', f'.ends {name}'])
    for path in DIFF:
        # Preserve both junction orientations and half the area on each end.
        body = text[path].split('.subckt',1)[1].strip().splitlines()
        require(len(body)==6 and body[1].strip()=='+ w=1 l=1',f'{path} unexpected defaults')
        lines.extend(['.subckt '+body[0],'+ w=1u l=1u',*body[2:]])
    for index,metal in enumerate(('m3','m4'),start=1):
        name = f'sky130_fd_pr__cap_mim_m3_{index}'
        via = 'via'+metal[-1]
        source = text[MIM_CELLS[index-1]]
        spacing = re.search(rf"\.param {via}_spacing = '\(([\d.+]+)\)\*\(\1\)'",source)
        require(spacing and 'num_contacts' in source and 'dev/gauss=' in source,'MIM topology')
        via_area = (sum(map(float,spacing[1].split('+')))*1e-6)**2
        delta = p[metal+'_dw']+p['tol_'+metal]
        # Keep the plate charge, sheet and vias separate so currents,
        # temperature coefficients, and Johnson noise remain observable.
        lines.extend([
            f'.model {name}__plate c cj={p["camimc"]*1e12} cjsw={p["cpmimc"]*1e6} '
            f'narrow={-delta} short={-delta}',
            # The wrapper's two resistors use instance coefficients
            # at simulator TNOM. Using the routing models would shift
            # that reference from 27 to 30 degrees.
            f'.model {name}__metal r rsh={p["r"+metal]} dw={-delta/2} dlr={-delta/2} '
            f'tc1={p["tc1r"+metal]} tc2={p["tc2r"+metal]}',
            f'.model {name}__via r res={p["rc"+via]} tc1={p["tc1r"+via]} tc2={p["tc2r"+via]}',
            f'.subckt {name} c0 c1 w=1u l=1u',
            f'C1 c0 a {name}__plate w={{w}} l={{l}}',
            f'Rs1 a b1 {name}__metal w={{w}} l={{l}}',
            f'Rs2 b1 c1 {name}__via scale={{{via_area}/((w+({delta}))*(l+({delta})))}}',
            f'.ends {name}',
        ])
    return lines


def library(root, section, fetch=False):
    text,params,pins = sources(root,section,fetch)
    active = transistor_corner(section)
    _,junctions,digests = sky.junctions(root,active,fetch,substrate=True)
    lines = [f'* SKY130 {sky.REV} {section} deterministic analog devices in SI',
             '* Copyright 2020 The SkyWater PDK Authors. Apache-2.0',
             '* https://www.apache.org/licenses/LICENSE-2.0',junctions]
    lines.extend(devices(text,params))
    return '\n'.join(lines)+'\n', pins|digests


def starter(corner):
    """Use the same checked circuit for single and multi-section exports."""
    template = Path(__file__).with_name('settle.mi').read_text()
    line = f'"process.lib" section {corner}' if corner else '"process.inc" spice'
    return template.replace('"process.lib" section tt',line)
