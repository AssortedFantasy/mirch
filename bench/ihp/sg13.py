"""Compile one IHP SG13G2 LV schematic transistor from authenticated ngspice files.

This reader knows the structure of three specific files, including the order
of the .if branches. It is not a general SPICE interpreter.
"""

import ast
import hashlib
import operator
from pathlib import Path
import re
import struct


FILES = {
    'cornerMOSlv.lib': '03d505847c880d233b341be115a1e5460edf4d8e9b3e8a7df791a52fa4455d67',
    'sg13g2_moslv_mod.lib': '84ec57080b9dd4666417f05db6f7b34c8dd3f12118929f9b308018613bece16e',
    'sg13g2_moslv_parm.lib': 'cbf10b8453a18bb70b8ad0d6e40faa0937338e699b5460947a94900db6c92a6e',
}
CORNERS = ('tt', 'ss', 'ff', 'sf', 'fs')
_BINARY = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
           ast.Div: operator.truediv}
_FIELD = re.compile(r"(\w+)\s*=\s*('[^']+'|\S+)(?:\s+|$)")


def _read(models, name):
    path = Path(models) / name
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != FILES[name]:
        raise ValueError(f'wrong SHA256 for {path}: {digest}, expected {FILES[name]}')
    return re.sub(r'\n[ \t]*\+', ' ', data.decode('latin1').lower())


def _value(raw, scope):
    """Only numeric literals, local names, arithmetic and two-argument max."""
    try:
        return float(raw.replace('u', 'e-6') if raw.endswith('u') else raw)
    except ValueError:
        pass

    def walk(node):
        if isinstance(node, ast.Constant) and type(node.value) in (float, int):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in scope:
            return scope[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -walk(node.operand)
        if isinstance(node, ast.BinOp) and type(node.op) in _BINARY:
            return _BINARY[type(node.op)](walk(node.left), walk(node.right))
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'max' and len(node.args) == 2 and not node.keywords):
            return max(map(walk, node.args))
        raise ValueError(f'unsupported SG13G2 expression {raw!r}')

    return walk(ast.parse(raw.strip("'").strip(), mode='eval').body)


def _fields(text, scope):
    values = {}
    pos = 0
    while pos < len(text):
        item = _FIELD.match(text, pos)
        if not item or item[1] in values:
            raise ValueError(f'invalid or repeated SG13G2 field near {text[pos:pos+50]}')
        values[item[1]] = _value(item[2], scope)
        pos = item.end()
    return values


def _render(values):
    return ' '.join(f'{key}={val:+g}' if key == 'type' else f'{key}={val:.17g}'
                    for key, val in values.items())


def compile_lv(models: Path, corner: str, polarity: str, w: float, l: float,
               ng: int = 1, pre_layout: int = 1) -> tuple[str, str, str]:
    """Return a stable model name, .model line and instance arguments.

    models is the ngspice/models directory. w is total width in metres,
    l is gate length in metres, ng is finger count, polarity is 'n' or 'p'.
    Use the default generated diffusion geometry, m=1, trise=0 and rfmode=0.
    Reuse a returned name only with the corresponding instance arguments.
    """
    if corner not in CORNERS or polarity not in ('n', 'p'):
        raise ValueError(f'expected one of {CORNERS} and polarity n or p')
    if type(ng) is not int or ng < 1 or type(pre_layout) is not int or pre_layout not in (0, 1):
        raise ValueError('ng must be a positive integer and pre_layout must be 0 or 1')
    if not (130e-9 <= l <= 10e-6 and ng <= w / 150e-9 and w <= 10e-6):
        raise ValueError('SG13G2 LV needs L in 0.13–10 µm, W ≤ 10 µm and W/ng ≥ 0.15 µm')

    library = _read(models, 'cornerMOSlv.lib')
    wrapper = _read(models, 'sg13g2_moslv_mod.lib')
    cards = _read(models, 'sg13g2_moslv_parm.lib')
    section = library.split(f'.lib mos_{corner}\n', 1)[1].split('.endl', 1)[0]
    scope = _fields(' '.join(re.findall(r'^\s*\.param (.+)', section, re.M)), {})
    scope.update(_fields(wrapper.splitlines()[0].removeprefix('.param '), {}))

    # Branches in the authenticated wrapper for rfmode=0, as=0. The first
    # has odd ng, the next even. Extract the actual area and perimeter rules.
    device = f'sg13_lv_{polarity}mos'
    model = f'sg13g2_lv_{polarity}mos_psp'
    defaults = wrapper.split(f'.subckt {device} d g s b ', 1)[1].splitlines()[0]
    scope.update(_fields(defaults.strip(), {}))
    scope.update(w=w, l=l, ng=ng, pre_layout=pre_layout)
    branches = re.findall(rf'^\s*n{device} d g s b {model} +(.+)', wrapper, re.M)
    instance = _fields(branches[0 if ng % 2 else 1], scope)

    # IGINVLW depends on W and L. CFRW depends on ng. A shared corner
    # alone cannot identify the right card, even for otherwise identical FETs.
    line = cards.split(f'.model {model} psp103va', 1)[1].splitlines()[0]
    params = _fields(line.strip(), scope)
    if len(params) != 371 or len(instance) != 12 or params['dta'] != instance['dta']:
        raise ValueError(f'unexpected SG13G2 field count or DTA for {device}')
    # OpenVAF exposes DTA on instances only. ngspice 47 rounds the
    # PDK's 103.60 to 104 for the PSP103VA integer LEVEL parameter.
    del params['dta']
    params['level'] = round(params['level'])
    name = f'{device}_{corner}_{pre_layout}_{ng}_{struct.pack(">dd", w, l).hex()}'
    # Bind diffusion and process expressions to the same geometry. A later
    # bare W/L edit must fail rather than silently reusing stale card fields.
    fixed = {f'fixed_{k}': v for k, v in instance.items()}
    return (name, f'.model {name} psp103va {_render(params)} {_render(fixed)}',
            _render({'w': w, 'l': l}))
