"""Connected designs for evaluating the ordinary transient solver on SKY130 devices."""

from dataclasses import dataclass, field
from functools import partial
from math import isfinite

from sky130 import Fet, require


@dataclass
class Network:
    name: str
    stop_ps: int
    corner: str = 'tt'
    supply: float = 1.8
    temp: int = 25
    lines: list = field(default_factory=list)
    probes: dict = field(default_factory=dict)
    edges: dict = field(default_factory=dict)
    ng_abstol: str = '1e-15'

    def add(self, *lines):
        self.lines.extend(lines)

    def meter(self, name, signal, action):
        require(name not in self.probes, name)
        self.probes[name] = (signal, action)

    def pulse(self, node, initial_high=False, count=2):
        """Observe a prescribed sequence of logic edges, including zero for a quiet node."""
        self.edges[node] = initial_high, count
        directions = ('fall', 'rise') if initial_high else ('rise', 'fall')
        for i in range(count):
            edge = directions[i % 2]
            number = i // 2 + 1
            suffix = '' if number == 1 else f'_{number}'
            self.meter(
                f'{edge}_{node}{suffix}', f'v({node})', f'{edge}={number} level={self.supply / 2}'
            )
        for tag, t in [('init', 0), ('final', self.stop_ps)]:
            self.meter(f'{tag}_{node}', f'v({node})', f'at={t}p')

    def cell(self, pdk, name, a, y, vp, b=None):
        cell = 'inv' if b is None else 'nand2'
        pins = dict(A=a, B=b, Y=y, VPWR=vp, VPB=vp, VGND='0', VNB='0')
        pins['a_113_47#'] = 'z' + name
        for fet in pdk.devices[cell]:
            self.add(fet.render(pins, name + '_'))

    def grid(self, sections):
        self.add(f'Vdd src 0 {self.supply}', 'Rpkg src vmain .38', 'Cpkg vmain 0 850f')
        prev = 'vmain'
        for i in range(sections):
            self.add(
                f'Rpd{i} {prev} vp{i} {1 + i % 5 * 0.15:.3f}', f'Cpd{i} vp{i} 0 {60 + i % 7 * 7}f'
            )
            prev = f'vp{i}'
        self.meter('qdd', 'i(Vdd)', 'integral')
        self.meter('min_rail', f'v({prev})', 'min')

    def wire(self, name, source, target, count, seed):
        prev = source
        taps = []
        for j in range(count):
            tag = f'{name}_{j}'
            node = target if j == count - 1 else f'w{tag}'
            self.add(
                f'Rw{tag} {prev} {node} {12 + (seed * 17 + j * 3) % 29}',
                f'Cw{tag} {node} 0 {0.7 + ((seed + 7 * j) % 11) * 0.09:.2f}f',
            )
            prev = node
            taps.append(node)
        return taps

    def native(self, pdk, step=100, rtol=0.002, atol=2e-5):
        data = [
            f'* SKY130 connected {self.name}',
            *self.lines,
            *pdk.library(self.corner),
            f'.temp {self.temp}',
            f'.tran to={self.stop_ps}p maxstep={step}p rtol={rtol} atol={atol}',
        ]
        data.extend(f'.measure {k} {sig} {action}' for k, (sig, action) in self.probes.items())
        return '\n'.join(data + ['.end', ''])

    def ngspice(self, pdk, step=100, rtol=1e-5, trace=False):
        # The source cards are identical to the native path. Use KLU and
        # the integral of the accepted current vector (see controls.py).
        data = [
            f'SKY130 connected {self.name}',
            *self.lines,
            *pdk.library(self.corner),
            f'.temp {self.temp}',
            f'.option klu method=trap trtol=1 reltol={rtol} vntol=1e-10 abstol={self.ng_abstol}',
            f'.tran 1p {self.stop_ps}p 0 {step}p',
        ]
        control = ['.control', 'set numdgt=17', 'set wr_singlescale', 'run']
        if trace:
            for i, signals in enumerate(self.groups()):
                control.append(f'wrdata wave{i} ' + ' '.join(signals))
        else:
            for key, (signal, action) in self.probes.items():
                if action == 'integral':
                    control.extend(
                        [
                            f'let q = integ({signal})',
                            f'let {key} = q[length(time)-1]',
                            f'print {key}',
                        ]
                    )
                elif action in ('max', 'min'):
                    data.append(f'.measure tran {key} {action} {signal}')
                elif action.startswith('at='):
                    data.append(f'.measure tran {key} find {signal} {action}')
                else:
                    nth, level = action.split(' level=')
                    data.append(f'.measure tran {key} when {signal}={level} {nth}')
        return '\n'.join(data + control + ['quit', '.endc', '.end', ''])

    def groups(self):
        signals = self.signals()
        return [signals[i : i + 24] for i in range(0, len(signals), 24)]

    def signals(self):
        return sorted({name.lower() for name, _ in self.probes.values()})


def tree(pdk, levels=5):
    """Unbalanced leaf loads, coupled sibling routes and shared resistive supply."""
    net = Network('clock', 3200)
    net.grid(levels + 1)
    net.add('Vclk clk 0 pwl(0 0 400p 0 460p 1.8 1700p 1.8 1760p 0)')
    for depth in range(levels):
        previous = None
        for i in range(2**depth):
            u = 2**depth + i
            x = 'clk' if depth == 0 else f'y{u // 2}'
            taps = net.wire(str(u), x, f'g{u}', 4, u)
            if previous:
                for j in (1, 2):
                    net.add(f'Cc{u}_{j} {taps[j]} {previous[j]} .26f')
            previous = taps
            net.cell(pdk, f't{u}', f'g{u}', f'y{u}', f'vp{depth}')
            if depth == levels - 1:
                net.wire(f'f{u}', f'y{u}', f'out{i}', 5, u + 9)
                net.add(f'Cout{i} out{i} 0 {4 + (u * 7) % 13}f')
                net.pulse(f'out{i}', bool(levels % 2))
    return net


def register(pdk, bits=4):
    """Cross-coupled NAND storage with separate distributed active-low write buses."""
    net = Network('register', 3000)
    net.grid(bits)
    net.add(
        'Vset se 0 pwl(0 0 300p 0 360p 1.8 1800p 1.8 1860p 0 2350p 0 2410p 1.8)',
        'Vrst re 0 pwl(0 1.8 800p 1.8 860p 0 1300p 0 1360p 1.8)',
    )
    s, r = 'se', 're'
    for i in range(bits):
        a, b, q, qb = (f'{v}{i}' for v in ['s', 'r', 'q', 'qb'])
        hs = net.wire(a, s, a, 4, i)
        hr = net.wire(b, r, b, 4, 2 * i + 1)
        s, r = a, b
        for j in range(4):
            net.add(f'Cc{i}_{j} {hs[j]} {hr[j]} .35f')
        net.cell(pdk, f's{i}', a, q, f'vp{i}', qb)
        net.cell(pdk, f'r{i}', b, qb, f'vp{i}', q)
        net.add(f'Cq{i} {q} 0 {2 + i % 3}f', f'Cb{i} {qb} 0 {3 + i % 5}f', f'Cfb{i} {q} {qb} .63f')
        net.cell(pdk, f'd{i}', qb, f'd{i}', f'vp{i}')
        net.wire(f'l{i}', f'd{i}', f'out{i}', 6, i)
        net.add(f'Cout{i} out{i} 0 {10 + i % 9}f')
        net.pulse(q, True)
        net.pulse(qb)
        net.pulse(f'out{i}', True)
    return net


def lane_bus(pdk, lanes=7, sections=96):
    """Distributed RC interconnect with adjacent switching and a quiet central victim."""
    net = Network('routes', 8200, 'ff', 1.75, 85)
    net.grid(lanes)
    prev = []
    victim = lanes // 2
    for i in range(lanes):
        launch = 450 + 23 * i
        ret = 3000 + 17 * i
        if i == victim:
            src = '1.75'
        else:
            a, b = ('0', '1.75') if i % 3 == 0 and abs(i - victim) > 1 else ('1.75', '0')
            src = f'pwl(0 {a} {launch}p {a} {launch + 72}p {b} {ret}p {b} {ret + 87}p {a})'
        net.add(f'Va{i} a{i} 0 {src}')
        net.cell(pdk, f'v{i}', f'a{i}', f'd{i}', f'vp{i}')
        taps = net.wire(f'v{i}', f'd{i}', f'out{i}', sections, i)
        if prev:
            for j, (n, m) in enumerate(zip(prev, taps)):
                net.add(f'Ck{i}_{j} {n} {m} {0.44 + (i + j) % 5 * 0.037:.3f}f')
        prev = taps
        net.add(f'Cr{i} out{i} 0 {5 + i % 7}f')
        if i == victim:
            net.pulse(f'out{i}', False, 0)
            net.meter('peak_victim', f'v(out{i})', 'max')
            net.meter('trough_victim', f'v(out{i})', 'min')
        else:
            net.pulse(f'out{i}', a == '0')
    return net


def ota(pdk):
    """One-stage mirror-loaded NMOS differential pair in resistive unity feedback."""
    net = Network('feedback', 8500)
    net.grid(1)
    net.add(
        'Iref 0 bias 30u',
        'Vinput vin 0 pwl(0 .99 650p .99 1100p 1.12)',
        'Rsrc vin inp 530',
        'Csrc inp 0 33f',
        'Cout out 0 190f',
        'Rfb out inn 2100',
        'Cfb inn 0 24f',
        'Ccomp inn out 7.5f',
    )
    for name, pins, tag in [
        ('ref', ('bias', 'bias', '0', '0'), 'n'),
        ('tail', ('tail', 'bias', '0', '0'), 'n'),
        ('in', ('diode', 'inp', 'tail', '0'), 'n'),
        ('fb', ('out', 'inn', 'tail', '0'), 'n'),
        ('load', ('diode', 'diode', 'vp0', 'vp0'), 'p'),
        ('mirror', ('out', 'diode', 'vp0', 'vp0'), 'p'),
    ]:
        net.add(Fet(name, pins, tag, pdk.widths[tag], '150n').render({}))
    for key, action in [
        ('initial', 'at=0'),
        ('crossing', 'rise=1 level=1.05'),
        ('overshoot', 'max'),
        ('settled', 'at=8500p'),
    ]:
        net.meter(key, 'v(out)', action)
    net.meter('bias', 'v(bias)', 'at=0')
    return net


def storage(pdk, rows=4, cols=2):
    """Write one column of a 6T array after isolating all unselected rows."""
    net = Network(f'array{rows}x{cols}', 2400)
    net.grid(cols)
    net.add('Vword wa 0 pwl(0 1.8 320p 1.8 380p 0)', 'Vsel ws 0 pwl(0 1.8 1380p 1.8 1440p 0)')
    for row in range(rows):
        wl = 'ws' if row == 0 else 'wa'
        for col in range(cols):
            tag = f'_{row}_{col}'
            net.add(f'Rw{tag} {wl} wl{tag} 9', f'Cw{tag} wl{tag} 0 1.8f')
            wl = 'wl' + tag
    for col in range(cols):
        if col == 0:
            bit = 'pwl(0 0 760p 0 840p 1.8)'
            bitb = 'pwl(0 1.8 760p 1.8 840p 0)'
        else:
            bit, bitb = '0', '1.8'
        net.add(f'Vbit{col} a{col} 0 {bit}', f'Vbitb{col} b{col} 0 {bitb}')
        a, b = f'a{col}', f'b{col}'
        for row in range(rows):
            tag = f'_{row}_{col}'
            wl, q, qb = 'wl' + tag, 'q' + tag, 'qb' + tag
            bl, blb = 'bl' + tag, 'blb' + tag
            net.add(
                f'Ra{tag} {a} {bl} {34 if not row else 4}',
                f'Rb{tag} {b} {blb} {35 if not row else 5}',
                f'Ca{tag} {bl} 0 1.2f',
                f'Cb{tag} {blb} 0 1.1f',
                f'Ck{tag} {bl} {blb} .59f',
            )
            a, b = bl, blb
            net.cell(pdk, 'x' + tag, qb, q, f'vp{col}')
            net.cell(pdk, 'y' + tag, q, qb, f'vp{col}')
            for side, bit, node in [('a', bl, q), ('b', blb, qb)]:
                net.add(
                    Fet(side + tag, (bit, wl, node, '0'), 'n', pdk.widths['n'], '150n').render({}),
                    f'Cf{side}{tag} {node} 0 .83f',
                )
            if not row and not col:
                net.pulse(q, False, 1)
                net.pulse(qb, True, 1)
            else:
                net.pulse(q, False, 0)
                net.pulse(qb, True, 0)
                if row in (0, rows - 1) and col in (0, cols - 1):
                    net.meter('peak' + tag, f'v({q})', 'max')
    return net


def oscillator(pdk):
    """Five inverting stages with reset, supply inductance and interstage feedback."""
    net = Network('ring', 4400, 'ss', 1.75, 85)
    net.grid(5)
    net.lines[1] = 'Rpkg src bond .82'
    net.add('Lbond bond vmain 230p', 'Ven en 0 pwl(0 0 300p 0 350p 1.75 3540p 1.75 3600p 0)')
    for stage in range(5):
        a, b = f'g{stage}', f'y{stage}'
        net.wire('r' + str(stage), f'y{(stage - 1) % 5}', a, 3, stage)
        net.cell(pdk, 'r' + str(stage), a, b, f'vp{stage}', 'en' if stage == 0 else None)
        net.add(f'Cfr{stage} {a} {b} .39f', f'Cload{stage} {b} 0 {2 + stage * 0.6:.1f}f')
        net.pulse(b, stage % 2 == 0, 6)
    net.meter('peak_rail', 'v(vp4)', 'max')
    return net


def sense(pdk, uv, winner):
    """StrongARM comparator with asymmetric parasitics and finite input impedance."""
    net = Network(f'sense{uv}', 2750)
    net.grid(1)
    net.add(
        'Vclk en 0 pwl(0 0 350p 0 430p 1.8)',
        'Rclk en clk 140',
        'Cclk clk 0 17f',
        'Ctail tail 0 1.5f',
        'Cdiff dp dn .23f',
        'Ccouple qp qn .36f',
        'Cextra dp 0 .12f',
    )

    def mos(tag, name, d, g, s):
        bulk = '0' if tag == 'n' else 'vp0'
        net.add(Fet(name, (d, g, s, bulk), tag, pdk.widths[tag], '150n').render({}))

    mos('n', 'tail', 'tail', 'clk', '0')
    for pin, other, sign in [('p', 'n', 1), ('n', 'p', -1)]:
        d, q, qb, y = 'd' + pin, 'q' + pin, 'q' + other, 'y' + pin
        net.add(
            f'Vin{pin} vin{pin} 0 {1.1 + sign * uv * 0.5e-6:.8f}',
            f'Rin{pin} vin{pin} g{pin} 650',
            f'Cin{pin} g{pin} 0 23f',
            f'Cd{pin} {d} 0 1.8f',
            f'Cq{pin} {q} 0 6.5f',
        )
        mos('n', 'in' + pin, d, 'g' + pin, 'tail')
        mos('n', 'fn' + pin, q, qb, d)
        mos('p', 'fp' + pin, q, qb, 'vp0')
        mos('p', 'pr' + pin, q, 'clk', 'vp0')
        mos('p', 'pd' + pin, d, 'clk', 'vp0')
        net.cell(pdk, 'b' + pin, q, y, 'vp0')
        net.add(f'Cy{pin} {y} 0 4f')
        # Both precharged nodes dip below half supply. Only the winning
        # branch stays low and raises its buffered output.
        net.pulse(q, True, 1 if pin == winner else 2)
        net.pulse(y, False, int(pin == winner))
        if pin == winner:
            net.meter('valid', f'v({y})', 'rise=1 level=1.44')
        else:
            net.meter('glitch', f'v({y})', 'max')
    return net


SELECT_LANES = {'ideal': 16, 'solo': 1, 'all': 16, **{f'n{i}': i for i in range(2, 16)}}


def select_bus(pdk, copies, activity, grouped=False, *, overrides=None):
    """A 16-bit route with one shared configuration cell and one falling data edge."""
    active = SELECT_LANES[activity]
    # At ABSTOL 1 fA ngspice 47 stalled even before the data edge.
    net = Network(f'select{copies}_{activity}', 3200, 'ss', 1.7, 85, ng_abstol='1e-13')
    net.add('Vdd vdd 0 1.7', 'Vin a 0 pwl(0 0 1000p 0 1080p 1.7)')
    net.meter('qdd', 'i(Vdd)', 'integral')
    net.meter('min_rail', 'v(vdd)', 'min')

    def mos(name, d, g, s, tag='n', count=1):
        pins = (d, g, s, '0' if tag == 'n' else 'vdd')
        net.add(Fet(name, pins, tag, pdk.widths[tag], '150n').render({}) + f' m={count}')

    if activity == 'ideal':
        net.add('Vsel sel 0 1.7', 'Voff off 0 0')
    else:
        # Establish the bit in DC and release it well before the launch.
        net.add('Vwl wl 0 pwl(0 1.7 200p 1.7 250p 0)')
        net.cell(pdk, 'q', 'off', 'sel', 'vdd')
        net.cell(pdk, 'qb', 'sel', 'off', 'vdd')
        mos('write', 'sel', 'wl', 'vdd')
        mos('writeb', 'off', 'wl', '0')
    net.add('Csel sel 0 8f', 'Coff off 0 8f')
    net.pulse('a', False, 1)
    net.pulse('sel', True, 0)
    net.pulse('off', False, 0)
    for node in ('sel', 'off'):
        net.meter('before_' + node, f'v({node})', 'at=1000p')
        net.meter('min_' + node, f'v({node})', 'min')

    # Each synchronous group has identical local equations and history.
    # Scale all its KCL rows, including the currents into the two shared gates.
    # Override individual lanes with (switch multiplicity, mux capacitance in fF).
    overrides = overrides or {}
    require(overrides.keys() <= set(range(16)), 'expected lane index 0 through 15')
    groups = {}
    for lane in range(16):
        drive = 'a' if lane < active else '0'
        size, load_ff = overrides.get(lane, (copies, 8))
        require(type(size) is int and size > 0, 'expected positive integer multiplicity')
        require(isfinite(load_ff) and load_ff > 0, 'expected positive finite load in fF')
        groups.setdefault((drive, size, load_ff, None if grouped else lane), []).append(lane)
    for (a, size, load_ff, _), lanes in groups.items():
        tag, n = str(lanes[0]), len(lanes)
        moving = a == 'a'
        d, x, z = (node + tag for node in 'dxz')
        mos('dn' + tag, d, a, '0', 'n', 2 * n)
        mos('dp' + tag, d, a, 'vdd', 'p', 2 * n)
        mos('on' + tag, d, 'sel', x, 'n', size * n)
        mos('off' + tag, 'vdd', 'off', x, 'n', size * n)
        mos('rn' + tag, z, x, '0', 'n', n)
        mos('rp' + tag, z, x, 'vdd', 'p', n)
        mos('keep' + tag, x, z, 'vdd', 'p', n)
        net.add(f'Cd{tag} {d} 0 {1.5*n}f', f'Cx{tag} {x} 0 {load_ff*n}f', f'Cz{tag} {z} 0 {4*n}f')
        net.pulse(z, False, int(moving))
        # Reuse each representative signal under every corresponding probe
        # name. The reference measures the physical lanes separately.
        for lane in lanes[1:]:
            for key in (('init_', 'final_', 'rise_') if moving else ('init_', 'final_')):
                net.meter(f'{key}z{lane}', *net.probes[key + z])
        if lanes[0] == 0:
            net.pulse(d, True, 1)
            net.pulse(x, True, 1)
    return net


DESIGNS = {
    'clock': tree,
    'ring': oscillator,
    'register': register,
    'routes': lane_bus,
    'feedback': ota,
    'array4x2': storage,
    'array8x4': lambda p: storage(p, 8, 4),
    'array16x12': lambda p: storage(p, 16, 12),
    'sense3000': lambda p: sense(p, 3000, 'n'),
    'sense3120': lambda p: sense(p, 3120, 'n'),
    'sense3124': lambda p: sense(p, 3124, 'n'),
    'sense3126': lambda p: sense(p, 3126, 'p'),
    'sense3130': lambda p: sense(p, 3130, 'p'),
    'sense3250': lambda p: sense(p, 3250, 'p'),
    **{
        f'select{m}_{activity}': partial(select_bus, copies=m, activity=activity)
        for m in (2, 5)
        for activity in SELECT_LANES
    },
}
