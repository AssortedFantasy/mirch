"""Pinned GF180MCU ppolyf_u_1k and mim_1p5fF at zero bias for small-signal AC."""
import math

if __package__:
    from .gf180 import fields, number, require, source_sections
else:
    from gf180 import fields, number, require, source_sections

CORNERS = ('typical', 'ff', 'ss')


def section(lines, dependencies, params):
    """Follow only the dependencies reviewed for these two families."""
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


def resistor(lines, p):
    head, params, body, terminal, fox, rt1, c1, rb, rt2, c2 = wrapper(lines, 'ppolyf_u_1k')
    require(assignments(head, '.subckt ppolyf_u_1k 1 2 3') ==
            dict(r_length='l', r_width='w', dtemp='0', par='1', s='1'), 'resistor defaults')
    section([params], [], p)
    length, width = p['r_l'], p['r_w']
    require(length > 0 and width > 0, 'nonpositive effective resistor dimensions')
    require(body.startswith('.model ppolyf_u_1k_body r '), 'resistor body model')
    end = assignments(terminal, '.model ppolyf_u_1k_t r')
    require(number(end['tnom'], p) == p['temper'], 'terminal temperature correction required')
    for line, pins in [(rt1, 'rt1 1 11'), (rt2, 'rt2 21 2')]:
        require(assignments(line, pins + ' ppolyf_u_1k_t') ==
                dict(l="'s*1u'", w='r_w', dtemp='dtemp'), 'unexpected terminal geometry')
    contact = number(end['rsh'], p) * 1e-6 / width
    for line, pins in [(c1, 'c1 1 3'), (c2, 'c2 2 3')]:
        require(assignments(line, pins + ' fox_sub') ==
                dict(l="'r_l/2'", w='r_w', dtemp='dtemp'), 'unexpected substrate geometry')
    shunt = number(assignments(fox, '.model fox_sub c')['cox'], p) * length * width / 2
    rb_fields = assignments(rb, 'rb 11 21 ppolyf_u_1k_body')
    expr = rb_fields.pop('r')
    require(rb_fields == dict(l='r_l', w='r_w'), 'unexpected body geometry')
    body_ohm = number(expr.replace('abs(v(11,21))', '0'), p)
    return dict(family='ppolyf_u_1k', substrate='0', length_m=p['r_length'], width_m=p['r_width'],
                effective_length_m=length, effective_width_m=width, sheet_ohm=p['r_rsh0'],
                body_ohm=body_ohm, terminal_each_ohm=contact, total_ohm=body_ohm + 2*contact,
                substrate_each_F=shunt)


def capacitor(lines, p):
    head, params, device = wrapper(lines, 'mim_1p5ff')
    require(assignments(head, '.subckt mim_1p5ff 1 2') ==
            dict(c_length='l', c_width='w', dtemp='0', par='1'), 'MIM defaults')
    section([params], [], p)
    (field, expr), = assignments(device, 'c_cap 1 2').items()
    require(field == 'c', 'expected capacitance expression')
    # The voltage-dependent factor is unity here under either a differential
    # capacitance or a Q=V*C(V) interpretation. No finite-bias extrapolation.
    value = number(expr.replace(' ', '').replace('v(1,2)', '0'), p)
    return dict(family='mim_1p5fF', length_m=p['c_length'], width_m=p['c_width'],
                area_F=p['c_area']*p['c_cox'], perimeter_F=p['c_peri']*p['c_capsw'], total_F=value)


class Passives:
    def __init__(self, root):
        self.sections, self.defaults = source_sections(root)

    def bind(self, *, res, mim, r_length_m, r_width_m, c_length_m, c_width_m,
             analysis='ac', temp_c=25, bias_v=0, substrate='0'):
        require(analysis == 'ac' and temp_c == 25 and bias_v == 0 and substrate == '0',
                'GF180 passive reduction requires AC at 25 C, zero bias and grounded substrate')
        require(res in CORNERS and mim in CORNERS, f'choose res and mim independently from {CORNERS}')
        dims = (r_length_m, r_width_m, c_length_m, c_width_m)
        require(all(math.isfinite(x) and x > 0 for x in dims), 'invalid passive dimensions')
        p = dict(temper=temp_c, dtemp=0, s=1, sw_stat_global=0,
                 res_mc_skew=float(self.defaults['res_mc_skew']), r_length=r_length_m,
                 r_width=r_width_m, c_length=c_length_m, c_width=c_width_m)
        r, c = 'res_'+res, 'mimcap_'+mim
        section(self.sections[r], ['res', 'efuse', 'res_statistical_par'], p)
        section(self.sections['res_statistical_par'], [], p)
        section(self.sections[c], ['mim_cap'], p)
        a = resistor(self.sections['res'], p)
        b = capacitor(self.sections['mim_cap'], p)
        for value in [a['total_ohm'], a['substrate_each_F'], b['total_F']]:
            require(math.isfinite(value) and value > 0, 'invalid effective passive value')
        return dict(analysis=analysis, temp_c=temp_c, bias_V=bias_v,
                    resistor=dict(section=r, **a), capacitor=dict(section=c, **b))
