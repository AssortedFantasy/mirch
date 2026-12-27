"""Bind deterministic GF180MCU passives and MOS X devices in a Mirch deck."""
import math
import re

if __package__:
    from . import gf180
else:
    import gf180

fields, number, require = gf180.fields, gf180.number, gf180.require
CORNERS = ('typical', 'ff', 'ss')
POLY = ('ppolyf_u_1k', 'ppolyf_u_2k')
METAL = ('rm1', 'rm2', 'rm3')
MIM = ('mim_1p5ff', 'mim_1p0ff')


def section(lines, dependencies, params):
    """Follow only the dependencies reviewed for these passive families."""
    refs = []
    for line in lines:
        if line.startswith('.param '):
            for name, expression in fields(line[7:]).items():
                params[name] = number(expression, params)
        else:
            require(line.startswith(".lib 'sm141064.ngspice' "), f'unsupported dependency {line}')
            refs.append(line.split(maxsplit=2)[2])
    require(refs == dependencies, f'unexpected GF180 passive dependencies {refs}')


def wrapper(lines, name):
    start, = (i for i, line in enumerate(lines) if line.startswith(f'.subckt {name} '))
    stop = lines.index(f'.ends {name}', start)
    return [' '.join(line.split()) for line in lines[start:stop]]


def assignments(line, prefix):
    require(line.startswith(prefix + ' '), f'expected {prefix}, found {line}')
    return fields(line[len(prefix)+1:])


def resistor(lines, p, family, substrate):
    head, params, body, terminal, fox, rt1, c1, rb, rt2, c2 = wrapper(lines, family)
    require(assignments(head, f'.subckt {family} 1 2 3') ==
            dict(r_length='l', r_width='w', dtemp='0', par='1', s='1'), 'resistor defaults')
    section([params], [], p)
    length, width = p['r_l'], p['r_w']
    require(length > 0 and width > 0, 'nonpositive effective resistor dimensions')
    require(body.startswith(f'.model {family}_body r '), 'resistor body model')
    end = assignments(terminal, f'.model {family}_t r')
    dt = p['temper'] - number(end['tnom'], p)
    correction = 1 + dt*(number(end['tc1'], p) + dt*number(end['tc2'], p))
    for line, pins in [(rt1, 'rt1 1 11'), (rt2, 'rt2 21 2')]:
        require(assignments(line, pins + f' {family}_t') ==
                dict(l="'s*1u'", w='r_w', dtemp='dtemp'), 'unexpected terminal geometry')
    contact = correction * number(end['rsh'], p) * 1e-6 / width
    for line, pins in [(c1, 'c1 1 3'), (c2, 'c2 2 3')]:
        require(assignments(line, pins + ' fox_sub') ==
                dict(l="'r_l/2'", w='r_w', dtemp='dtemp'), 'unexpected substrate geometry')
    shunt = number(assignments(fox, '.model fox_sub c')['cox'], p) * length * width / 2
    rb_fields = assignments(rb, f'rb 11 21 {family}_body')
    expr = rb_fields.pop('r')
    require(rb_fields == dict(l='r_l', w='r_w'), 'unexpected body geometry')
    require(p['r_vc1'] == p['r_vc2'] == 0, 'voltage-dependent poly resistor')
    body_ohm = number(expr.replace('abs(v(11,21))', '0'), p)
    require(contact > 0 and body_ohm > 0, 'nonpositive contact or body resistance')
    return dict(family=family, substrate=substrate, length_m=p['r_length'], width_m=p['r_width'],
                effective_length_m=length, effective_width_m=width, sheet_ohm=p['r_rsh0'],
                body_ohm=body_ohm, terminal_each_ohm=contact, total_ohm=body_ohm + 2*contact,
                substrate_each_F=shunt)


def metal(lines, p, family):
    head, body = wrapper(lines, family)
    params = assignments(head, f'.subckt {family} 1 2')
    for key, value in dict(r_length='l', r_width='w', dtemp='0', par='1', s='1').items():
        require(params.pop(key) == value, 'metal defaults')
    for key, expr in params.items():
        p[key] = number(expr, p)
    require(p['r_vc1'] == p['r_vc2'] == 0, 'voltage-dependent metal resistor')
    expr = assignments(body, 'rb 1 2')
    require(list(expr) == ['r'], 'unexpected metal resistor fields')
    value = number(expr['r'].replace('abs(v(1,2))', '0'), p)
    return dict(family=family, length_m=p['r_length'], width_m=p['r_width'],
                sheet_ohm=p['r_rsh0'], total_ohm=value)


def capacitor(lines, p, family, bias_v):
    head, params, device = wrapper(lines, family)
    require(assignments(head, f'.subckt {family} 1 2') ==
            dict(c_length='l', c_width='w', dtemp='0', par='1'), 'MIM defaults')
    section([params], [], p)
    (field, expr), = assignments(device, 'c_cap 1 2').items()
    mc = 'mc_c_cox_' + family.removeprefix('mim_')
    require(field == 'c' and expr.replace(' ', '') ==
            f"'c_c0*(1+c_vcr1*v(1,2)+c_vcr2*v(1,2)*v(1,2))*(1+{mc})'", 'MIM law')
    c0, a, b = p['c_c0']*(1+p[mc]), p['c_vcr1'], p['c_vcr2']
    value = c0*(1 + bias_v*(a + b*bias_v))
    return dict(family=family[:-1]+'F', length_m=p['c_length'], width_m=p['c_width'],
                area_F=p['c_area']*p['c_cox'], perimeter_F=p['c_peri']*p['c_capsw'],
                c0_F=c0, vc1=a, vc2=b, total_F=value)


def dimension(token):
    scale = {'m': 1e-3, 'u': 1e-6, 'n': 1e-9, 'p': 1e-12}
    if token[-1] in scale:
        return float(token[:-1])*scale[token[-1]]
    return float(token)


class Passives:
    def __init__(self, root):
        self.root = root
        self.sections, self.defaults = gf180.source_sections(root)

    def device(self, family, corner, length_m, width_m, *, temp_c=25, bias_v=0, substrate='0'):
        family = family.lower()
        require(family in POLY + METAL + MIM, f'unknown GF180 passive {family}')
        require(corner in CORNERS, f'choose passive corner from {CORNERS}')
        require(all(math.isfinite(x) and x > 0 for x in (length_m, width_m)), 'invalid passive dimensions')
        require(math.isfinite(temp_c) and temp_c > -273.15 and math.isfinite(bias_v), 'invalid conditions')
        p = dict(temper=temp_c, dtemp=0, s=1, sw_stat_global=0,
                 res_mc_skew=float(self.defaults['res_mc_skew']))
        if family in MIM:
            name = 'mimcap_' + corner
            section(self.sections[name], ['mim_cap'], p)
            p.update(c_length=length_m, c_width=width_m)
            result = capacitor(self.sections['mim_cap'], p, family, bias_v)
            values = [result['total_F'], result['c0_F']]
        else:
            name = 'res_' + corner
            section(self.sections[name], ['res', 'efuse', 'res_statistical_par'], p)
            section(self.sections['res_statistical_par'], [], p)
            p.update(r_length=length_m, r_width=width_m)
            if family in POLY:
                result = resistor(self.sections['res'], p, family, substrate)
                values = [result['total_ohm'], result['substrate_each_F']]
            else:
                result = metal(self.sections['res'], p, family)
                values = [result['total_ohm']]
        require(all(math.isfinite(x) and x > 0 for x in values), 'invalid effective passive value')
        return dict(section=name, **result)

    def bind(self, *, res, mim, r_length_m, r_width_m, c_length_m, c_width_m,
             analysis='ac', temp_c=25, bias_v=0, substrate='0'):
        """Pair used by the filter screen. total_F is the differential slope at bias_v."""
        require(analysis in ('op', 'ac', 'tran'), 'expected op, ac or tran')
        r = self.device('ppolyf_u_1k', res, r_length_m, r_width_m, temp_c=temp_c, substrate=substrate)
        c = self.device('mim_1p5ff', mim, c_length_m, c_width_m, temp_c=temp_c, bias_v=bias_v)
        return dict(analysis=analysis, temp_c=temp_c, bias_V=bias_v, resistor=r, capacitor=c)

    def circuit(self, source, *, mos='typical', res='typical', mim='typical'):
        """Resolve literal GF180 X calls. Preserve external pins, hierarchy and user analyses."""
        require(mos in gf180.CORNERS and res in CORNERS and mim in CORNERS, 'unknown corner')
        lines = source.splitlines()
        temperatures = [i for i, s in enumerate(lines) if s.lower().split()[:1] == ['.temp']]
        require(len(temperatures) == 1, 'supply one literal .temp in C')
        index = temperatures[0]
        _, literal = lines[index].split()
        temp = float(literal)
        require(math.isfinite(temp) and temp > -273.15, 'invalid .temp')
        headers = [f'* GF180MCU {gf180.REVISION} res_{res} mimcap_{mim} at {temp} C']
        used_mos = other_thermal = False
        for i, line in enumerate(lines):
            token = line.lstrip().lower()
            if not token.startswith('x'):
                # Retain .temp for all potentially temperature-dependent native models,
                # including any external or user-defined subcircuits.
                other_thermal |= token.startswith(('m', 'd', 'q', '.include', '.lib')) or (
                    token.startswith('r') and len(token.split()) > 4)
                continue
            # Xname pins family [name=value ...]. Other subcircuits remain for Mirch.
            parts = re.split(r'\s+(?=\w+\s*=)', line.strip(), maxsplit=1)
            name, *pins, family = parts[0].split()
            family = family.lower()
            if family not in POLY + METAL + MIM + gf180.DEVICES:
                other_thermal = True
                continue
            args = fields(parts[1].lower()) if len(parts) == 2 else {}
            prefix = 'c_' if family in MIM else 'r_'
            fet = family in gf180.DEVICES
            w, l = ('w', 'l') if fet else (prefix+'width', prefix+'length')
            require(set(args) == {w, l}, f'{name} requires only literal {w} and {l}')
            width, length = dimension(args[w]), dimension(args[l])
            require(all(math.isfinite(x) and x > 0 for x in (length, width)), f'{name} invalid dimensions')
            ports = 'd g s b' if fet else 'a b sub' if family in POLY else 'a b'
            require(len(pins) == len(ports.split()), f'{name} needs {ports}')
            cell = f'gf180_{family}_{i}'
            headers.append(f'.subckt {cell} {ports}')
            if fet:
                used_mos = True
                layout = ' '.join(f'{k}={v}' for k, v in gf180.LAYOUT.items())
                headers.append(f'M0 {ports} {family} w={width} l={length} {layout}')
            else:
                v = self.device(family, mim if family in MIM else res, length, width, temp_c=temp)
                if family in MIM:
                    headers.append(f"C_cap a b c0={v['c0_F']} vc1={v['vc1']} vc2={v['vc2']}")
                elif family in METAL:
                    headers.append(f"Rb a b {v['total_ohm']}")
                else:
                    rt, ce = v['terminal_each_ohm'], v['substrate_each_F']
                    headers += [f'Rt1 a left {rt}', f'C1 a sub {ce}', f"Rb left right {v['body_ohm']}",
                                f'Rt2 right b {rt}', f'C2 b sub {ce}']
            headers.append(f'.ends {cell}')
            lines[i] = ' '.join([name, *pins, cell])
        require(len(headers) > 1, 'no GF180 X devices found')
        if used_mos:
            headers.append(gf180.library(self.root, mos))
        elif not other_thermal:
            # Pure passives have already consumed .temp. No native model remains
            # to accept a second temperature application.
            lines[index] = '* evaluated ' + lines[index]
        return '\n'.join(headers + lines) + '\n'
