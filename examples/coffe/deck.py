"""Only the two pinned COFFE switch-block test benches. No general HSPICE input."""

from hashlib import sha256
from pathlib import Path
import re


MODEL = 'spice_models/ptm_22nm_bulk_hp.l'
PTM = '732579201d33014a17b6681fcfdbdc79e2822b2fa514b17b71e890f8ad37f643'
DECKS = {
    'ptran': '3fc6fb82011564cc0a9d0f90f95cfa5f671656880b29ae1d8541037186a7cb41',
    'tgate': '724164bc4cf9acd09bdb39c22e535340c9c14b79c61f5603c41ad9c8a24f3e11',
}
TOP = 'sb_mux/sb_mux.sp'
# HSPICE probes Xsb_mux_on_out.n_in on each side. These formal ports
# connect to the following private nodes one level up.
TILE = 'xrouting_wire_load_{}.xrouting_wire_load_tile_1.'
PINS = {
    'launch': TILE.format(1) + 'n_1_2',
    'inv': TILE.format(1) + 'xsb_mux_on_out.xsb_mux_driver.n_1_1',
    'receive': TILE.format(2) + 'n_1_2',
}


def inputs(kind, root):
    model = root / MODEL
    if sha256(model.read_bytes()).hexdigest() != PTM:
        raise ValueError('expected the pinned PTM 22 nm bulk HP card')
    # Include the sweep placeholder and measurement cards in the pin. A new
    # input or directive needs review even when the converter would skip it.
    files = ['includes.l', 'process_data.l', 'basic_subcircuits.l',
             'subcircuits.l', 'sweep_data.l', TOP]
    data = {f: Path(f).read_text() for f in files}
    raw = ''.join(s.replace(str(model), '@MODEL@') + '\0' for s in data.values())
    if sha256(raw.encode()).hexdigest() != DECKS[kind]:
        raise ValueError(f'unreviewed {kind} circuit or analysis from COFFE')
    cards = '\n'.join(s.strip() for s in model.read_text().splitlines()
                      if s.startswith(('.model', '+')))
    data['model'] = re.sub(r'\s*=\s*', '=', cards.replace('\n+', ' ')).replace(
        'version=4.0', 'version=4.8.3')
    return data


def fields(line):
    words = line.split()
    split = next((i for i, word in enumerate(words) if '=' in word), len(words))
    return words[:split], dict(word.split('=') for word in words[split:])


def subcircuits(text, params, native):
    """Keep the same hierarchy. ngspice evaluates the original RC and MOS expressions."""
    for header, body in re.findall(r'^\.SUBCKT (.*)\n([\s\S]*?)^\.ENDS', text, re.M):
        pins, defaults = fields(header)
        if not re.fullmatch(r'wire|rest|ptran|tgate|inv|(?:cb|sb)_mux.*|routing_wire_load.*', pins[0]):
            continue
        # Add explicit junction geometry arguments in Mirch. Each caller
        # supplies both the width and its derived area and perimeter.
        if native:
            for width in list(defaults):
                if width in ('Wn', 'Wp'):
                    defaults['a' + width] = defaults['p' + width] = '0'
        yield ' '.join(['.subckt', *pins, *(f'{k}={v}' for k, v in defaults.items())])
        for line in body.splitlines():
            if not line or line.startswith('*'):
                continue
            call, values = fields(line)
            if line.startswith('X'):
                for key, arg in values.items():
                    expr = arg.strip("'")
                    if not native:
                        call.append(f'{key}={{{expr}}}')
                        continue
                    name, _, divisor = expr.partition('/')
                    x = params[name] / int(divisor or '1')
                    call.append(f'{key}={x}')
                    if key in ('Wn', 'Wp'):
                        d = params['trans_diffusion_length']
                        call.extend([f'a{key}={x*d}', f'p{key}={x+2*d}'])
            elif line.startswith('M'):
                if native:
                    w = values['W']
                    length = params['gate_length']
                    if line.startswith('MPREST'):
                        length *= params['rest_length_factor']
                    call.append(f'L={length}')
                    values = dict(W=w, AS='a'+w, AD='a'+w, PS='p'+w, PD='p'+w)
                call.extend(f'{k}={{{v}}}' for k, v in values.items())
            elif line.startswith(('C', 'R')):
                call[-1] = '{' + call[-1] + '}'
            else:
                raise ValueError(f'unhandled device {line}')
            yield ' '.join(call)
        yield '.ends'


def render(data, params, native, refine=False):
    process = data['process_data.l']
    params = params.copy()
    for key, x in re.findall(r'(?im)^\.param\s+(\w+)\s*=\s*(\S+)', process):
        params[key] = float(x[:-1]+'e-9' if x.endswith('n') else x)
    lines = ['* COFFE switch, PTM 22nm HP retargeted from 4.0 to 4.8.3', data['model'], '.temp 27']
    if not native:
        lines.extend(f'.param {k}={v}' for k, v in params.items())
    for file in ('basic_subcircuits.l', 'subcircuits.l'):
        lines.extend(subcircuits(data[file], params, native))
    for line in (process + '\n' + data[TOP]).splitlines():
        if line.startswith('VIN'):
            lines.append('VIN n_in 0 pulse(0 0.8 0 1p 1p 2n 8n)')
        elif line.startswith('V'):
            prefix, key = line.rsplit(maxsplit=1)
            lines.append(f'{prefix} {params[key]}')
        elif line.startswith('X'):
            lines.append(line)
    if native:
        lines.append('.tran to=8n maxstep=25p rtol=1e-4 atol=1e-6' if refine else
                     '.tran to=8n maxstep=100p rtol=0.002 atol=2e-5')
        for name, pin in PINS.items():
            for edge in ['rise', 'fall']:
                lines.append(f'.measure {name}_{edge} v({pin}) {edge}=1 level=0.4')
        lines.extend(['.measure charge i(v_sb_mux) integral from=0 to=4n',
                      f".measure low v({PINS['receive']}) at=7n",
                      f".measure high v({PINS['receive']}) at=1n"])
    else:
        probes = ' '.join(f'v({pin})' for pin in PINS.values())
        rtol, step = ('1e-7', '1p') if refine else ('1e-6', '2p')
        lines.extend([f'.options klu method=trap trtol=1 reltol={rtol} vntol=1e-10 abstol=1e-15',
                      f'.tran 1p 8n 0 {step}', '.control', 'set numdgt=17', 'set wr_singlescale',
                      'run', f'wrdata wave {probes} i(v_sb_mux)', 'quit', '.endc'])
    return '\n'.join([*lines, '.end', '']).replace(' gnd ', ' 0 ')
