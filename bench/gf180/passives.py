"""Bind deterministic GF180MCU junction, bipolar, passive and MOS devices."""
import math
import re

if __package__:
    from . import gf180
else:
    import gf180

fields, number, require = gf180.fields, gf180.number, gf180.require
CORNERS = ('typical', 'ff', 'ss')
POLY = ('ppolyf_u_1k', 'ppolyf_u_2k', 'ppolyf_u_1k_6p0', 'ppolyf_u_2k_6p0',
        'ppolyf_u_3k', 'npolyf_s', 'npolyf_u', 'ppolyf_s', 'ppolyf_u')
DIFFUSION = ('nplus_u', 'pplus_u', 'nplus_s', 'pplus_s', 'nwell')
METAL = ('rm1', 'rm2', 'rm3', 'tm6k', 'tm9k', 'tm11k', 'tm30k')
MIM = ('mim_1p5ff', 'mim_1p0ff', 'mim_2p0ff')
PNP = ('vpnp_0p42x10', 'vpnp_0p42x5', 'vpnp_10x10', 'vpnp_5x5')
NPN = ('vnpn_10x10', 'vnpn_5x5', 'vnpn_0p54x16', 'vnpn_0p54x8', 'vnpn_0p54x4', 'vnpn_0p54x2')
MOSCAP = tuple(f'{polarity}moscap_{rail}{body}' for polarity in 'np'
               for rail in ('3p3', '6p0') for body in ('', '_b'))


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


def card(line, kind, p):
    directive, name, tag, tail = line.split(maxsplit=3)
    require(directive == '.model' and tag == kind, f'expected a {kind} card')
    return name, {k: number(v, p) for k, v in fields(tail).items()}


def model(name, kind, values):
    return f'.model {name} {kind} ' + ' '.join(f'{k}={v}' for k, v in values.items())


def resistor(lines, p, family, substrate, native):
    """Keep every contact, substrate junction and noise source in the emitted deck."""
    metal, diff = family in METAL, family in DIFFUSION
    head, *body = wrapper(lines, family)
    ports = '1 2' if metal else '1 2 3'
    params = assignments(head, f'.subckt {family} {ports}')
    for key, value in dict(r_length='l', r_width='w', dtemp='0', par='1', s='1').items():
        require(params.pop(key) == value, f'{family} defaults')
    for key, expr in params.items():
        p[key] = number(expr, p)
    if body[0].startswith('.param '):
        section([body.pop(0)], [], p)
    length, width = p['r_l'], p['r_w']
    require(length > 0 and width > 0, 'nonpositive effective resistor dimensions')
    require(p['r_vc1'] == p['r_vc2'] == 0, 'voltage-dependent resistor')
    values = dict(family=family, length_m=p['r_length'], width_m=p['r_width'],
                  effective_length_m=length, effective_width_m=width, sheet_ohm=p['r_rsh0'])
    sheet = dict(rsh=p['r_rsh0'], tc1=p['r_tc1'], tc2=p['r_tc2'], tnom=p['r_tnom'])
    if metal:
        rb, = body
        args = assignments(rb, 'rb 1 2')
        pins, control = 'a b', '1,2'
    else:
        if not diff:
            name, noise = card(body.pop(0), 'r', p)
            require(noise.keys() <= {'af', 'kf', 'noise'}, 'unexpected body model')
            sheet.update(noise)
        terminal, sub, rt1, shunt1, rb, rt2, shunt2 = body
        contact_name, end = card(terminal, 'r', p)
        dt = p['temper'] + p['dtemp'] - end['tnom']
        contact = (1 + dt*(end['tc1'] + dt*end['tc2'])) * end['rsh'] * 1e-6 / width
        require(contact > 0, 'nonpositive contact resistance')
        for line, leads in [(rt1, 'rt1 1 11'), (rt2, 'rt2 21 2')]:
            require(assignments(line, leads + ' ' + contact_name) ==
                    dict(l="'s*1u'", w='r_w', dtemp='dtemp'), 'unexpected terminal geometry')
        native.extend([model('contact', 'r', end), f'Rt1 a left contact l=1u w={width}',
                       f'Rt2 right b contact l=1u w={width}'])
        values.update(substrate=substrate, terminal_each_ohm=contact)
        pins, control = 'left right', '11,21'
        if diff:
            local, junction = card(sub, 'd', p)
            native.append(model('junction', 'd', junction))
            anode = family.startswith('pplus')
            for i, pin, line in [(1, 'a', shunt1), (2, 'b', shunt2)]:
                ends = f'{i} 3' if anode else f'3 {i}'
                args = assignments(line, f'd{i} {ends} {local}')
                require(set(args) == {'area', 'pj', 'dtemp'} and args['dtemp'] == 'dtemp', 'substrate diode')
                area, pj = (number(args[k], p) for k in ('area', 'pj'))
                ends = f'{pin} sub' if anode else f'sub {pin}'
                native.append(f'D{i} {ends} junction area={area} pj={pj}')
            args = assignments(rb, 'rb 11 21')
        else:
            for line, leads in [(shunt1, 'c1 1 3'), (shunt2, 'c2 2 3')]:
                require(assignments(line, leads + ' fox_sub') ==
                        dict(l="'r_l/2'", w='r_w', dtemp='dtemp'), 'unexpected substrate geometry')
            fox = assignments(sub, '.model fox_sub c')
            require(set(fox) == {'cox'}, 'substrate model')
            cox = number(fox['cox'], p)
            values['substrate_each_F'] = cox * length * width / 2
            native.extend([f'.model fox c cox={cox}', f'C1 a sub fox l={length/2} w={width}',
                           f'C2 b sub fox l={length/2} w={width}'])
            args = assignments(rb, f'rb 11 21 {name}')
            require(args.pop('l') == 'r_l' and args.pop('w') == 'r_w', 'body geometry')
    require(set(args) == {'r'}, 'unexpected resistor fields')
    # Zero voltage coefficients are checked above. Prove that the native
    # sheet law gives the full deterministic expression at this temperature.
    body_ohm = number(args['r'].replace(f'abs(v({control}))', '0'), p)
    dt = p['temper'] + p['dtemp'] - sheet['tnom']
    predicted = sheet['rsh']*length/width*(1+dt*(sheet['tc1']+dt*sheet['tc2']))
    require(body_ohm > 0 and math.isclose(predicted,body_ohm,rel_tol=2e-14), 'unsupported body law')
    native.extend([model('strip', 'r', sheet), f'Rb {pins} strip l={length} w={width}'])
    return dict(values, body_ohm=body_ohm, total_ohm=body_ohm + 2*values.get('terminal_each_ohm',0))


def capacitor(lines, p, family, bias_v, native):
    head, *params = wrapper(lines, family)
    require(assignments(head, f'.subckt {family} 1 2') ==
            dict(c_length='l', c_width='w', dtemp='0', par='1'), 'MIM defaults')
    leak = params.pop() if params[-1].startswith('r_leak ') else None
    device = params.pop()
    section(params, [], p)
    (field, expr), = assignments(device, 'c_cap 1 2').items()
    mc = 'mc_c_cox_' + family.removeprefix('mim_')
    require(field == 'c' and expr.replace(' ', '') ==
            f"'c_c0*(1+c_vcr1*v(1,2)+c_vcr2*v(1,2)*v(1,2))*(1+{mc})'", 'MIM law')
    c0, a, b = p['c_c0']*(1+p[mc]), p['c_vcr1'], p['c_vcr2']
    value = c0*(1 + bias_v*(a + b*bias_v))
    native.append(f'C_cap a b c0={c0} vc1={a} vc2={b}')
    result = dict(family=family[:-1]+'F', length_m=p['c_length'], width_m=p['c_width'],
                  area_F=p['c_area']*p['c_cox'], perimeter_F=p['c_peri']*p['c_capsw'],
                  c0_F=c0, vc1=a, vc2=b, total_F=value)
    if leak:
        args = assignments(leak, 'r_leak 1 2')
        require(set(args) == {'r', 'tc1', 'tc2', 'dtemp'}, 'unexpected MIM leak fields')
        result['leak_nominal_ohm'] = number(args['r'],p)
        native.append('R_leak a b ' + ' '.join(f'{k}={number(v,p)}' for k,v in args.items()))
    return result


def mos_capacitor(lines, p, family, bias_v, native):
    head, *params, device = wrapper(lines, family)
    require(assignments(head, f'.subckt {family} 1 2') ==
            dict(c_length='l', c_width='w', dtemp='0'), 'MOS capacitor defaults')
    section(params, [], p)
    factor = family + '_corner'
    law = f"'{factor}*c_length*c_width*(cvar1+cvar2*tanh(cvar3*v(1,2)+cvar4))'"
    require(assignments(device, 'c_moscap 1 2') == dict(c=law, dtemp='dtemp'), 'MOS capacitor law')
    scale = p[factor] * p['c_length'] * p['c_width']
    a, b, k, shift = (p[f'cvar{i}'] for i in range(1, 5))
    require(a > abs(b) and k != 0, 'invalid MOS capacitor slope')
    # dQ/dV = scale*(a + b*tanh(k*V + shift)). Integrating from 0
    # avoids V*C(V)'s spurious V*dC/dV term. Softplus keeps both
    # tails finite even on Newton trial voltages far outside the rails.
    floor, step = scale*(a-b), scale*b/k
    q = (f'{floor}*x+({step})*(softplus(({2*k})*x+({2*shift}))'
         f'-softplus({2*shift}))')
    native.append(f'C_moscap a b Q={{{q}}}')
    return dict(family=family, length_m=p['c_length'], width_m=p['c_width'],
                total_F=scale*(a+b*math.tanh(k*bias_v+shift)))


def dimension(token):
    scale = {'m': 1e-3, 'u': 1e-6, 'n': 1e-9, 'p': 1e-12}
    if token[-1] in scale:
        return float(token[:-1])*scale[token[-1]]
    return float(token)


def declarations(lines):
    """Index explicit definitions in this file, including forward references."""
    scopes = [set()]
    visible = {}
    for i, line in enumerate(lines):
        words = line.lower().split()
        if not words:
            continue
        if words[0] in ('.subckt', '.model'):
            require(len(words) >= 2, f'missing name at line {i+1}')
            scopes[-1].add(tuple(words[:2]))
            if words[0] == '.subckt':
                scopes.append(set())
        elif words[0] == '.ends':
            require(len(scopes) > 1, f'unmatched .ends at line {i+1}')
            scopes.pop()
        elif words[0].startswith(('d', 'x')):
            visible[i] = tuple(scopes)
    require(len(scopes) == 1, 'missing .ends')
    return visible


class Passives:
    def __init__(self, root):
        self.root = root
        self.sections, self.defaults = gf180.source_sections(root)
        # The pinned file calls the closing section "diode" and its
        # opening section "dio". Use the verified section index, never
        # rewrite a cache file or relax the general library reader.
        self.junctions = {}
        for row in self.sections['dio']:
            prefix, name, kind, _ = row.split(maxsplit=3)
            require(prefix=='.model' and kind=='d' and name not in self.junctions, 'unexpected junction card')
            self.junctions[name] = row

    def diode(self, family, corner):
        """Only materialize requested cards. A defective sibling cannot change their laws."""
        require(corner in CORNERS, 'unknown diode corner')
        require(family in self.junctions, f'unknown GF180 diode {family}')
        p = {}
        section(self.sections['diode_'+corner], ['dio'], p)
        name, values = card(self.junctions[family], 'd', p)
        require(values['level']==3, f'unsupported {name} diode level')
        require(values.get('bv',values.get('vb',1))>0,
                f'{name} has nonpositive BV in diode_{corner}. Cannot apply a breakdown current at zero bias.')
        # This cache is the ngspice distribution. Its 1e-30 IKR
        # sentinel is below the 1e-28 EPSMIN in the pinned simulator.
        # Retain an audit trail instead of suppressing reverse leakage.
        notes = []
        for field in ('ik','ikf','ikr','ikp'):
            if 0 < values.get(field,0) < 1e-28:
                notes.append(f'* {name} {field}={values[field]} disabled below ngspice EPSMIN=1e-28')
                values[field] = 0
        return '\n'.join([*notes, model(name, 'd', values)])

    def bipolar(self, family, corner):
        """Resolve a fixed-layout wrapper at zero mismatch and zero global skew."""
        require(family in PNP + NPN and corner in CORNERS, 'unknown GF180 bipolar or corner')
        p = dict(sw_stat_global=0, sw_stat_mismatch=0, par=1)
        section(self.sections['bjt_'+corner], ['bjt_mc'], p)
        head, *params, device, definition = wrapper(self.sections['bjt_mc'], family)
        kind, ports = ('pnp', 'c b e') if family in PNP else ('npn', 'c b e s')
        require(assignments(head, f'.subckt {family} {ports}') == dict(par='1', dtemp='0'),
                f'{family} bipolar defaults')
        require(device == f'q0 {ports} {family} dtemp=dtemp', f'{family} unexpected terminals')
        for line in params:
            for name, expr in assignments(line, '.param').items():
                # Only the two zero-mean mismatch draws in the pinned
                # PNP wrappers. Evaluate every expression that uses them.
                if name in ('mis_is_'+family, 'mis_bf_'+family):
                    require(re.fullmatch(r'agauss\(0,[0-9.]+,1\)', expr), 'unexpected mismatch law')
                    p[name] = 0
                else:
                    p[name] = number(expr,p)
        name, values = card(definition, kind, p)
        require(name == family and values['level'] == 1, 'unexpected bipolar model')
        return model(name,kind,values)

    def device(self, family, corner, length_m, width_m, *, temp_c=25, bias_v=0, substrate='0', into=None):
        native = [] if into is None else into
        family = family.lower()
        require(family in POLY + DIFFUSION + METAL + MIM + MOSCAP, f'unknown GF180 passive {family}')
        require(corner in CORNERS, f'choose passive corner from {CORNERS}')
        require(all(math.isfinite(x) and x > 0 for x in (length_m, width_m)), 'invalid passive dimensions')
        require(math.isfinite(temp_c) and temp_c > -273.15 and math.isfinite(bias_v), 'invalid conditions')
        p = dict(temper=temp_c, dtemp=0, s=1, sw_stat_global=0, sw_stat_mismatch=0,
                 res_mc_skew=float(self.defaults['res_mc_skew']))
        if family in MOSCAP:
            name = 'moscap_' + corner
            section(self.sections[name], ['moscap'], p)
            p.update(c_length=length_m, c_width=width_m)
            result = mos_capacitor(self.sections['moscap'], p, family, bias_v, native)
            values = [result['total_F']]
        elif family in MIM:
            name = 'mimcap_' + corner
            section(self.sections[name], ['mim_cap'], p)
            p.update(c_length=length_m, c_width=width_m)
            result = capacitor(self.sections['mim_cap'], p, family, bias_v, native)
            values = [result['total_F'], result['c0_F']]
        else:
            name = 'res_' + corner
            section(self.sections[name], ['res', 'efuse', 'res_statistical_par'], p)
            section(self.sections['res_statistical_par'], [], p)
            p.update(r_length=length_m, r_width=width_m)
            result = resistor(self.sections['res'], p, family, substrate, native)
            values = [result['total_ohm'], result.get('substrate_each_F',1)]
        require(all(math.isfinite(x) and x > 0 for x in values), 'invalid effective passive value')
        return dict(section=name, **result)

    def bind(self, *, res, mim, r_length_m, r_width_m, c_length_m, c_width_m,
             analysis='ac', temp_c=25, bias_v=0, substrate='0'):
        """Pair used by the filter screen. total_F is the differential slope at bias_v."""
        require(analysis in ('op', 'ac', 'tran'), 'expected op, ac or tran')
        r = self.device('ppolyf_u_1k', res, r_length_m, r_width_m, temp_c=temp_c, substrate=substrate)
        c = self.device('mim_1p5ff', mim, c_length_m, c_width_m, temp_c=temp_c, bias_v=bias_v)
        return dict(analysis=analysis, temp_c=temp_c, bias_V=bias_v, resistor=r, capacitor=c)

    def circuit(self, source, *, mos='typical', res='typical', mim='typical', diode='typical',
                moscap='typical', bjt='typical'):
        """Resolve literal GF180 X calls. Preserve external pins, hierarchy and user analyses."""
        require(mos in gf180.CORNERS and {res,mim,diode,moscap,bjt} <= set(CORNERS), 'unknown corner')
        lines = source.splitlines()
        temperatures = [i for i, s in enumerate(lines) if s.lower().split()[:1] == ['.temp']]
        require(len(temperatures) == 1, 'supply one literal .temp in C')
        index = temperatures[0]
        _, literal = lines[index].split()
        temp = float(literal)
        require(math.isfinite(temp) and temp > -273.15, 'invalid .temp')
        headers = [f'* GF180MCU {gf180.REVISION} res_{res} mimcap_{mim} moscap_{moscap} diode_{diode} bjt_{bjt} at {temp} C']
        selected = set()
        visible = declarations(lines)
        used_mos = other_thermal = False
        for i, line in enumerate(lines):
            token = line.lstrip().lower()
            if token.startswith('d'):
                words = token.split()
                if (len(words) >= 4 and words[3] in self.junctions and words[3] not in selected
                        and not any(('.model', words[3]) in scope for scope in visible[i])):
                    headers.append(self.diode(words[3],diode))
                    selected.add(words[3])
            if not token.startswith('x'):
                # Retain .temp for all potentially temperature-dependent native models,
                # including any external or user-defined subcircuits.
                other_thermal |= token.startswith(('m','d','r','q','j','n','.include','.lib')) or (
                    token.startswith('c') and len(token.split()) > 4)
                continue
            # Xname pins family [name=value ...]. Other subcircuits remain for Mirch.
            parts = re.split(r'\s+(?=\w+\s*=)', line.strip(), maxsplit=1)
            name, *pins, family = parts[0].split()
            family = family.lower()
            if (family not in POLY + DIFFUSION + METAL + MIM + MOSCAP + PNP + NPN + gf180.DEVICES
                    or any(('.subckt', family) in scope for scope in visible[i])):
                other_thermal = True
                continue
            args = fields(parts[1].lower()) if len(parts) == 2 else {}
            if family in PNP + NPN:
                ports = 'c b e' if family in PNP else 'c b e s'
                require(len(pins) == len(ports.split()), f'{name} needs {ports}')
                require(set(args) <= {'par','dtemp'} and float(args.get('par',1)) == 1
                        and float(args.get('dtemp',0)) == 0,
                        f'{name} is fixed geometry, use wrapper defaults par=1 dtemp=0')
                # Repeated instances share a local card without exporting
                # it to the caller's namespace.
                cell = f'gf180_{family}_{bjt}'
                if family not in selected:
                    headers.extend([f'.subckt {cell} {ports}', self.bipolar(family,bjt),
                                    f'Q0 {ports} {family}', f'.ends {cell}'])
                    selected.add(family)
                lines[i] = ' '.join([name, *pins, cell])
                other_thermal = True
                continue
            prefix = 'c_' if family in MIM + MOSCAP else 'r_'
            fet = family in gf180.DEVICES
            w, l = ('w', 'l') if fet else (prefix+'width', prefix+'length')
            require(set(args) == {w, l}, f'{name} requires only literal {w} and {l}')
            width, length = dimension(args[w]), dimension(args[l])
            require(all(math.isfinite(x) and x > 0 for x in (length, width)), f'{name} invalid dimensions')
            ports = 'd g s b' if fet else 'a b sub' if family in POLY + DIFFUSION else 'a b'
            require(len(pins) == len(ports.split()), f'{name} needs {ports}')
            cell = f'gf180_{family}_{i}'
            headers.append(f'.subckt {cell} {ports}')
            if fet:
                used_mos = True
                layout = ' '.join(f'{k}={v}' for k, v in gf180.LAYOUT.items())
                headers.append(f'M0 {ports} {family} w={width} l={length} {layout}')
            else:
                corner = moscap if family in MOSCAP else mim if family in MIM else res
                v = self.device(family, corner, length, width, temp_c=temp, into=headers)
                other_thermal |= family not in MIM + MOSCAP or 'leak_nominal_ohm' in v
            headers.append(f'.ends {cell}')
            lines[i] = ' '.join([name, *pins, cell])
        require(len(headers) > 1, 'no GF180 X devices or D models found')
        if used_mos:
            headers.append(gf180.library(self.root, mos))
        elif not other_thermal:
            # Pure capacitive wrappers have already consumed .temp.
            # Leave ambient intact whenever an R or junction remains.
            lines[index] = '* evaluated ' + lines[index]
        return '\n'.join(headers + lines) + '\n'
